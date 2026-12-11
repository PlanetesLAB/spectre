use std::sync::Arc;

use num_complex::Complex64;
use planetes_ext::types::RMatrix;
use rustfft::Fft;
use rustfft::FftPlanner;

use super::PsfError;

const MIN_VALID_WEIGHT: f64 = 1e-8;

/// Boundary condition used by [`convolve_fft`].
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum BoundaryMode {
    /// Linear convolution via zero-padding to at least `(ny + ky - 1, nx + kx - 1)`.
    #[default]
    ZeroPad,
    /// Circular (wrap-around) convolution on the input image shape `(ny, nx)`.
    Periodic,
}

/// Strategy for handling non-finite (`NaN` or infinite) pixels in [`convolve_fft`].
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub enum NanTreatment {
    /// Renormalize each output pixel by the fraction of kernel weight falling on finite
    /// image pixels. Pixels whose valid kernel weight is at most $10^{-8}$ receive `NaN`.
    #[default]
    Interpolate,
    /// Replace non-finite image pixels with the given finite constant prior to convolution.
    Fill(f64),
}

/// Configuration for two-dimensional FFT convolution via [`convolve_fft`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ConvolveOptions {
    /// Boundary condition applied outside the input image.
    pub boundary: BoundaryMode,
    /// Handling of non-finite pixels in the input image.
    pub nan_treatment: NanTreatment,
    /// Divide the kernel by its sum before convolving so total flux is conserved.
    pub normalize_kernel: bool,
    /// Restore `NaN` at pixel positions that were non-finite in the input image.
    pub preserve_nan: bool,
}

impl Default for ConvolveOptions {
    fn default() -> Self {
        Self {
            boundary: BoundaryMode::ZeroPad,
            nan_treatment: NanTreatment::Interpolate,
            normalize_kernel: true,
            preserve_nan: true,
        }
    }
}

/// Convolves a 2D image with a 2D kernel using a two-dimensional Fast Fourier Transform.
///
/// Array axes follow `(ny, nx)`. The kernel center is placed at `(ky / 2, kx / 2)` so a
/// unit delta at that pixel introduces zero shift and an asymmetric kernel is preserved
/// in its original orientation when convolved with a point source.
///
/// # Errors
/// Returns [`PsfError::EmptyArray`] if either input has a zero-length axis,
/// [`PsfError::NonFiniteData`] if `kernel` contains a non-finite entry,
/// [`PsfError::InvalidOption`] if [`NanTreatment::Fill`] specifies a non-finite fill value,
/// or [`PsfError::ZeroKernelSum`] if kernel normalization or `NaN` interpolation requires
/// a nonzero kernel sum and the kernel sums to zero.
pub fn convolve_fft(
    image: &RMatrix,
    kernel: &RMatrix,
    options: ConvolveOptions,
) -> Result<RMatrix, PsfError> {
    let (ny, nx) = image.dim();
    if ny == 0 || nx == 0 {
        return Err(PsfError::EmptyArray("image"));
    }
    let (ky, kx) = kernel.dim();
    if ky == 0 || kx == 0 {
        return Err(PsfError::EmptyArray("kernel"));
    }

    if let NanTreatment::Fill(value) = options.nan_treatment
        && !value.is_finite()
    {
        return Err(PsfError::InvalidOption(
            "fill value for non-finite pixels must be finite",
        ));
    }

    let mut kernel_sum = 0.0;
    for &value in kernel {
        if !value.is_finite() {
            return Err(PsfError::NonFiniteData("kernel"));
        }
        kernel_sum += value;
    }

    let has_non_finite = image.iter().any(|value| !value.is_finite());
    let needs_nonzero_sum = options.normalize_kernel
        || (has_non_finite && matches!(options.nan_treatment, NanTreatment::Interpolate));
    if needs_nonzero_sum && kernel_sum.abs() <= f64::EPSILON {
        return Err(PsfError::ZeroKernelSum);
    }

    let (py, px) = match options.boundary {
        BoundaryMode::ZeroPad => (next_smooth_len(ny + ky - 1), next_smooth_len(nx + kx - 1)),
        BoundaryMode::Periodic => (ny, nx),
    };

    let kernel_scale = if options.normalize_kernel {
        1.0 / kernel_sum
    } else {
        1.0
    };
    let mut kernel_buf = vec![Complex64::new(0.0, 0.0); py * px];
    embed_kernel_centered(kernel, kernel_scale, py, px, &mut kernel_buf);

    let fill_value = match options.nan_treatment {
        NanTreatment::Interpolate => 0.0,
        NanTreatment::Fill(value) => value,
    };
    let mut image_buf = vec![Complex64::new(0.0, 0.0); py * px];
    for y in 0..ny {
        let row_offset = y * px;
        for x in 0..nx {
            let value = image[[y, x]];
            let clean = if value.is_finite() { value } else { fill_value };
            image_buf[row_offset + x] = Complex64::new(clean, 0.0);
        }
    }

    let mut plan = Fft2Plan::new(py, px);
    plan.forward(&mut kernel_buf);
    plan.forward(&mut image_buf);
    for (im, ker) in image_buf.iter_mut().zip(kernel_buf.iter()) {
        *im *= *ker;
    }
    plan.inverse(&mut image_buf);

    let mut out = RMatrix::zeros((ny, nx));

    if has_non_finite && matches!(options.nan_treatment, NanTreatment::Interpolate) {
        let weight_norm = if options.normalize_kernel {
            1.0
        } else {
            1.0 / kernel_sum
        };
        interpolate_nan_output(
            image,
            &image_buf,
            &kernel_buf,
            &mut plan,
            py,
            px,
            weight_norm,
            options.preserve_nan,
            &mut out,
        );
    } else {
        for y in 0..ny {
            let row_offset = y * px;
            for x in 0..nx {
                out[[y, x]] = if options.preserve_nan && !image[[y, x]].is_finite() {
                    f64::NAN
                } else {
                    image_buf[row_offset + x].re
                };
            }
        }
    }

    Ok(out)
}

#[allow(clippy::too_many_arguments)]
fn interpolate_nan_output(
    image: &RMatrix,
    convolved: &[Complex64],
    kernel_fft: &[Complex64],
    plan: &mut Fft2Plan,
    py: usize,
    px: usize,
    weight_norm: f64,
    preserve_nan: bool,
    out: &mut RMatrix,
) {
    let (ny, nx) = image.dim();
    let mut nan_buf = vec![Complex64::new(0.0, 0.0); py * px];
    for y in 0..ny {
        let row_offset = y * px;
        for x in 0..nx {
            if !image[[y, x]].is_finite() {
                nan_buf[row_offset + x] = Complex64::new(1.0, 0.0);
            }
        }
    }
    plan.forward(&mut nan_buf);
    for (nm, ker) in nan_buf.iter_mut().zip(kernel_fft.iter()) {
        *nm *= *ker * weight_norm;
    }
    plan.inverse(&mut nan_buf);

    for y in 0..ny {
        let row_offset = y * px;
        for x in 0..nx {
            if preserve_nan && !image[[y, x]].is_finite() {
                out[[y, x]] = f64::NAN;
                continue;
            }
            let valid_weight = 1.0 - nan_buf[row_offset + x].re;
            out[[y, x]] = if valid_weight > MIN_VALID_WEIGHT {
                convolved[row_offset + x].re / valid_weight
            } else {
                f64::NAN
            };
        }
    }
}

/// Reusable 2D complex-to-complex FFT plan over a row-major `(ny, nx)` buffer.
pub(crate) struct Fft2Plan {
    ny: usize,
    nx: usize,
    row_fwd: Arc<dyn Fft<f64>>,
    row_inv: Arc<dyn Fft<f64>>,
    col_fwd: Arc<dyn Fft<f64>>,
    col_inv: Arc<dyn Fft<f64>>,
    transposed: Vec<Complex64>,
    scratch: Vec<Complex64>,
}

impl Fft2Plan {
    pub(crate) fn new(ny: usize, nx: usize) -> Self {
        let mut planner = FftPlanner::<f64>::new();
        let row_fwd = planner.plan_fft_forward(nx);
        let row_inv = planner.plan_fft_inverse(nx);
        let col_fwd = planner.plan_fft_forward(ny);
        let col_inv = planner.plan_fft_inverse(ny);
        let scratch_len = row_fwd
            .get_inplace_scratch_len()
            .max(row_inv.get_inplace_scratch_len())
            .max(col_fwd.get_inplace_scratch_len())
            .max(col_inv.get_inplace_scratch_len());
        Self {
            ny,
            nx,
            row_fwd,
            row_inv,
            col_fwd,
            col_inv,
            transposed: vec![Complex64::new(0.0, 0.0); ny * nx],
            scratch: vec![Complex64::new(0.0, 0.0); scratch_len],
        }
    }

    pub(crate) fn forward(&mut self, data: &mut [Complex64]) {
        self.transform(data, true);
    }

    pub(crate) fn inverse(&mut self, data: &mut [Complex64]) {
        self.transform(data, false);
        let inv_n = 1.0 / usize_to_f64(self.ny * self.nx);
        for value in data {
            *value *= inv_n;
        }
    }

    fn transform(&mut self, data: &mut [Complex64], forward: bool) {
        let (row_fft, col_fft) = if forward {
            (&self.row_fwd, &self.col_fwd)
        } else {
            (&self.row_inv, &self.col_inv)
        };

        for row in data.chunks_exact_mut(self.nx) {
            row_fft.process_with_scratch(row, &mut self.scratch);
        }

        // Transpose to contiguous columns so column transforms stay cache-friendly.
        for y in 0..self.ny {
            let row_off = y * self.nx;
            for x in 0..self.nx {
                self.transposed[x * self.ny + y] = data[row_off + x];
            }
        }

        for col in self.transposed.chunks_exact_mut(self.ny) {
            col_fft.process_with_scratch(col, &mut self.scratch);
        }

        for x in 0..self.nx {
            let col_off = x * self.ny;
            for y in 0..self.ny {
                data[y * self.nx + x] = self.transposed[col_off + y];
            }
        }
    }
}

/// Places `kernel` into a `(py, px)` row-major FFT buffer with pixel `(ky / 2, kx / 2)`
/// mapped to `(0, 0)` modulo `(py, px)`.
pub(crate) fn embed_kernel_centered(
    kernel: &RMatrix,
    scale: f64,
    py: usize,
    px: usize,
    buf: &mut [Complex64],
) {
    let (ky, kx) = kernel.dim();
    let hy = ky / 2;
    let hx = kx / 2;
    for y in 0..ky {
        let dst_y = wrap_shifted(y, hy, py);
        let row_off = dst_y * px;
        for x in 0..kx {
            let dst_x = wrap_shifted(x, hx, px);
            buf[row_off + dst_x] += Complex64::new(kernel[[y, x]] * scale, 0.0);
        }
    }
}

pub(crate) const fn wrap_shifted(index: usize, center: usize, len: usize) -> usize {
    if index >= center {
        (index - center) % len
    } else {
        let diff = (center - index) % len;
        if diff == 0 { 0 } else { len - diff }
    }
}

/// Smallest integer $\ge n$ whose prime factors lie in $\{2, 3, 5\}$.
pub(crate) const fn next_smooth_len(n: usize) -> usize {
    if n <= 1 {
        return 1;
    }
    let mut candidate = n;
    while !is_five_smooth(candidate) {
        candidate += 1;
    }
    candidate
}

const fn is_five_smooth(mut n: usize) -> bool {
    while n.is_multiple_of(2) {
        n /= 2;
    }
    while n.is_multiple_of(3) {
        n /= 3;
    }
    while n.is_multiple_of(5) {
        n /= 5;
    }
    n == 1
}

#[expect(
    clippy::cast_precision_loss,
    reason = "bounded 2D image dimension or pixel count"
)]
const fn usize_to_f64(value: usize) -> f64 {
    value as f64
}
