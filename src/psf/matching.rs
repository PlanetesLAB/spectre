use std::f64::consts::PI;

use num_complex::Complex64;
use planetes_ext::types::RMatrix;

use super::Psf;
use super::PsfError;
use super::fft::{BoundaryMode, NanTreatment};
use super::fft::{ConvolveOptions, Fft2Plan};
use super::fft::{convolve_fft, embed_kernel_centered, wrap_shifted};
use super::usize_to_f64;

const SCALE_MATCH_RTOL: f64 = 1e-3;

/// Radially symmetric 2D low-pass Fourier window applied during PSF resolution matching
/// to suppress high-spatial-frequency noise amplification.
///
/// Normalized radial spatial frequency $r$ is measured relative to the Nyquist frequency
/// along each axis ($r = 0$ at DC, $r = 1$ at Nyquist along each axis).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub enum FourierWindow {
    /// No Fourier windowing ($W(r) = 1$ everywhere).
    #[default]
    None,
    /// Sharp circular cutoff: $W(r) = 1$ for $r \le \beta$, $0$ for $r > \beta$,
    /// with $0 \le \beta \le 1$.
    TopHat { beta: f64 },
    /// Hann (raised-cosine) taper from DC to Nyquist:
    /// $W(r) = \frac{1}{2}[1 + \cos(\pi r)]$ for $r \le 1$, $0$ for $r > 1$.
    Hanning,
    /// Flat-top Tukey taper with cosine roll-off width $\alpha \in [0, 1]$:
    /// equivalent to [`Self::SplitCosineBell`] with $\beta = 1 - \alpha$.
    Tukey { alpha: f64 },
    /// Cosine bell tapering immediately from DC to cutoff $\alpha \in [0, 1]$:
    /// equivalent to [`Self::SplitCosineBell`] with $\beta = 0$.
    CosineBell { alpha: f64 },
    /// Split cosine bell with an inner flat plateau of radius $\beta \in [0, 1]$ ($W = 1$)
    /// followed by a cosine taper of width $\alpha \in [0, 1]$ dropping to $0$ at
    /// $r = \beta + \alpha$.
    SplitCosineBell { alpha: f64, beta: f64 },
}

impl FourierWindow {
    /// Evaluates the centered 2D Fourier window of shape `(ny, nx)`, with DC ($r = 0$) at
    /// pixel `(ny / 2, nx / 2)` and Nyquist ($r = 1$) along the array edges.
    ///
    /// # Errors
    /// Returns [`PsfError::EmptyArray`] if either dimension is zero, or
    /// [`PsfError::InvalidOption`] if window parameters are non-finite or outside $[0, 1]$.
    pub fn evaluate(self, shape: (usize, usize)) -> Result<RMatrix, PsfError> {
        let (ny, nx) = shape;
        if ny == 0 || nx == 0 {
            return Err(PsfError::EmptyArray("Fourier window"));
        }
        let params = self.validated_split_params()?;
        let nyq_y = nyquist_scale(ny);
        let nyq_x = nyquist_scale(nx);
        let cy = usize_to_f64(ny / 2);
        let cx = usize_to_f64(nx / 2);

        let mut out = RMatrix::zeros((ny, nx));
        for y in 0..ny {
            let fy = (usize_to_f64(y) - cy) / nyq_y;
            for x in 0..nx {
                let fx = (usize_to_f64(x) - cx) / nyq_x;
                let r = fy.hypot(fx);
                out[[y, x]] = eval_split_cosine(r, params);
            }
        }
        Ok(out)
    }

    /// Returns `None` for [`Self::None`] or `Some((alpha, beta))` for windowed tapers.
    fn validated_split_params(self) -> Result<Option<(f64, f64)>, PsfError> {
        let (alpha, beta) = match self {
            Self::None => return Ok(None),
            Self::TopHat { beta } => (0.0, beta),
            Self::Hanning => (1.0, 0.0),
            Self::Tukey { alpha } => {
                validate_unit_interval(alpha, "Tukey alpha must be finite and in [0, 1]")?;
                (alpha, 1.0 - alpha)
            }
            Self::CosineBell { alpha } => (alpha, 0.0),
            Self::SplitCosineBell { alpha, beta } => (alpha, beta),
        };
        validate_unit_interval(alpha, "window alpha must be finite and in [0, 1]")?;
        validate_unit_interval(beta, "window beta must be finite and in [0, 1]")?;
        Ok(Some((alpha, beta)))
    }
}

/// Configuration for regularized Fourier PSF resolution matching via [`Psf::matching_kernel`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MatchingOptions {
    /// Radial low-pass Fourier window $W(\mathbf{k})$ applied to the transfer ratio.
    pub window: FourierWindow,
    /// Optional dimensionless Wiener/Tikhonov damping $\gamma \ge 0$, setting
    /// $\lambda = \gamma \max_{\mathbf{k}} |\mathcal{F}(P_{\mathrm{source}})|^2$ in
    /// $H(\mathbf{k}) = W(\mathbf{k}) \frac{\mathcal{F}(P_{\mathrm{target}}) \mathcal{F}(P_{\mathrm{source}})^*}{|\mathcal{F}(P_{\mathrm{source}})|^2 + \lambda}$.
    /// When `None`, computes the unregularized windowed ratio with a zero-division guard.
    pub wiener: Option<f64>,
    /// Rescale the output spatial kernel to unit sum ($\sum K_{y, x} = 1$).
    pub normalize: bool,
}

impl Default for MatchingOptions {
    fn default() -> Self {
        Self {
            window: FourierWindow::None,
            wiener: Some(1e-4),
            normalize: true,
        }
    }
}

/// Quality diagnostics for a PSF matching kernel following
/// [Aniano et al. (2011)](https://scixplorer.org/abs/2011PASP..123.1218A).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MatchingQuality {
    /// Total negative-lobe weight $W_- = \sum_{K_{y, x} < 0} |K_{y, x}|$.
    /// Larger values indicate stronger deconvolution ringing.
    pub negative_weight: f64,
    /// Total $L_{1}$ convolution residual
    /// $D = \sum_{y, x} |(P_{\mathrm{source}}^{\mathrm{norm}} * K)_{y, x} - P_{\mathrm{target}}^{\mathrm{norm}}{}_{y, x}|$.
    pub residual: f64,
}

impl Psf {
    /// Computes a regularized Fourier-domain convolution kernel $K$ satisfying
    /// $P_{\mathrm{source}} * K \approx P_{\mathrm{target}}$ on the shared `(ny, nx)` grid.
    ///
    /// Both PSFs are normalized to unit sum before taking their 2D optical transfer functions
    /// centered at `(ny / 2, nx / 2)`. The returned kernel is centered at `(ny / 2, nx / 2)`
    /// for direct use with [`convolve_fft`].
    ///
    /// # Errors
    /// Returns [`PsfError::InvalidShape`] if `self` and `target` have different shapes,
    /// [`PsfError::InvalidOption`] if pixel scales differ by more than $0.1\%$ or any window /
    /// Wiener parameter is invalid, [`PsfError::NonPositiveFlux`] if either PSF cannot be
    /// normalized, or [`PsfError::ZeroKernelSum`] if `options.normalize` is enabled and the
    /// resulting kernel sums to zero.
    pub fn matching_kernel(
        &self,
        target: &Self,
        options: MatchingOptions,
    ) -> Result<RMatrix, PsfError> {
        validate_matching_pair(self, target)?;
        let window_params = options.window.validated_split_params()?;
        if let Some(gamma) = options.wiener
            && (!gamma.is_finite() || gamma < 0.0)
        {
            return Err(PsfError::InvalidOption(
                "Wiener damping parameter must be finite and nonnegative",
            ));
        }

        let src_norm = self.normalized()?;
        let tgt_norm = target.normalized()?;
        let (ny, nx) = self.shape();

        let mut src_buf = vec![Complex64::new(0.0, 0.0); ny * nx];
        let mut tgt_buf = vec![Complex64::new(0.0, 0.0); ny * nx];
        embed_kernel_centered(&src_norm.data, 1.0, ny, nx, &mut src_buf);
        embed_kernel_centered(&tgt_norm.data, 1.0, ny, nx, &mut tgt_buf);

        let mut plan = Fft2Plan::new(ny, nx);
        plan.forward(&mut src_buf);
        plan.forward(&mut tgt_buf);

        let max_src_pow = src_buf
            .iter()
            .map(Complex64::norm_sqr)
            .fold(0.0_f64, f64::max);
        let lambda = options.wiener.map(|gamma| gamma * max_src_pow);

        let nyq_y = nyquist_scale(ny);
        let nyq_x = nyquist_scale(nx);

        let mut ratio_buf = vec![Complex64::new(0.0, 0.0); ny * nx];
        for j in 0..ny {
            let fy = signed_freq_index(j, ny) / nyq_y;
            let row_off = j * nx;
            for i in 0..nx {
                let fx = signed_freq_index(i, nx) / nyq_x;
                let w = eval_split_cosine(fy.hypot(fx), window_params);
                if w == 0.0 {
                    continue;
                }
                let s = src_buf[row_off + i];
                let t = tgt_buf[row_off + i];
                let s_pow = s.norm_sqr();
                let transfer = if let Some(lam) = lambda {
                    let denom = s_pow + lam;
                    if denom > f64::MIN_POSITIVE {
                        (t * s.conj()) / denom
                    } else {
                        Complex64::new(0.0, 0.0)
                    }
                } else if s_pow > f64::MIN_POSITIVE {
                    t / s
                } else {
                    Complex64::new(0.0, 0.0)
                };
                ratio_buf[row_off + i] = transfer * w;
            }
        }

        plan.inverse(&mut ratio_buf);

        let hy = ny / 2;
        let hx = nx / 2;
        let mut kernel = RMatrix::zeros((ny, nx));
        let mut sum = 0.0;
        for y in 0..ny {
            let src_y = wrap_shifted(y, hy, ny);
            let row_off = src_y * nx;
            for x in 0..nx {
                let src_x = wrap_shifted(x, hx, nx);
                let value = ratio_buf[row_off + src_x].re;
                kernel[[y, x]] = value;
                sum += value;
            }
        }

        if options.normalize {
            if !sum.is_finite() || sum.abs() <= f64::EPSILON {
                return Err(PsfError::ZeroKernelSum);
            }
            kernel.mapv_inplace(|value| value / sum);
        }

        Ok(kernel)
    }

    /// Evaluates the Aniano et al. (2011) negative-lobe weight $W_-$ and $L_{1}$ convolution
    /// residual $D$ for a candidate matching `kernel` transforming `self` into `target`.
    ///
    /// # Errors
    /// Returns [`PsfError::InvalidShape`] if `self`, `target`, and `kernel` do not share the
    /// same dimensions, or propagates normalization and convolution errors.
    pub fn evaluate_matching_quality(
        &self,
        target: &Self,
        kernel: &RMatrix,
    ) -> Result<MatchingQuality, PsfError> {
        validate_matching_pair(self, target)?;
        if kernel.dim() != self.shape() {
            return Err(PsfError::InvalidShape(
                "matching kernel must have the same shape as the source and target PSFs",
            ));
        }

        let src_norm = self.normalized()?;
        let tgt_norm = target.normalized()?;
        let matched = convolve_fft(
            &src_norm.data,
            kernel,
            ConvolveOptions {
                boundary: BoundaryMode::ZeroPad,
                nan_treatment: NanTreatment::Interpolate,
                normalize_kernel: false,
                preserve_nan: true,
            },
        )?;

        let negative_weight = kernel
            .iter()
            .filter(|&&value| value < 0.0)
            .map(|&value| -value)
            .sum();
        let residual = matched
            .iter()
            .zip(tgt_norm.data.iter())
            .map(|(&m, &t)| (m - t).abs())
            .sum();

        Ok(MatchingQuality {
            negative_weight,
            residual,
        })
    }
}

fn validate_matching_pair(source: &Psf, target: &Psf) -> Result<(), PsfError> {
    if source.shape() != target.shape() {
        return Err(PsfError::InvalidShape(
            "source and target PSFs must have the same shape",
        ));
    }
    let s1 = source.pixel_scale().as_rad();
    let s2 = target.pixel_scale().as_rad();
    let max_s = s1.max(s2);
    if (s1 - s2).abs() / max_s > SCALE_MATCH_RTOL {
        return Err(PsfError::InvalidOption(
            "source and target PSFs must have matching pixel scales",
        ));
    }
    Ok(())
}

fn validate_unit_interval(value: f64, msg: &'static str) -> Result<(), PsfError> {
    if !value.is_finite() || !(0.0..=1.0).contains(&value) {
        return Err(PsfError::InvalidOption(msg));
    }
    Ok(())
}

fn eval_split_cosine(r: f64, params: Option<(f64, f64)>) -> f64 {
    let Some((alpha, beta)) = params else {
        return 1.0;
    };
    if r <= beta {
        1.0
    } else if alpha > 0.0 && r <= beta + alpha {
        f64::midpoint(1.0, (PI * (r - beta) / alpha).cos())
    } else {
        0.0
    }
}

fn nyquist_scale(n: usize) -> f64 {
    if n <= 1 { 1.0 } else { usize_to_f64(n / 2) }
}

fn signed_freq_index(index: usize, n: usize) -> f64 {
    if index <= n / 2 {
        usize_to_f64(index)
    } else {
        -usize_to_f64(n - index)
    }
}

#[cfg(test)]
mod tests {
    use num_complex::Complex64;
    use planetes_ext::types::RMatrix;

    use super::super::fft::convolve_fft;
    use super::super::fft::{ConvolveOptions, Fft2Plan};
    use super::super::usize_to_f64;
    use super::MatchingOptions;
    use super::{FourierWindow, PsfError};
    use crate::beam::{Angle, Beam};
    use crate::psf::Psf;

    /// Generates an exact physical diffraction-limited PSF from an annular pupil aperture
    /// (representing an obscured telescope such as JWST, VLT/SPHERE, or Keck/NIRC2) via
    /// the squared modulus of the pupil 2D FFT.
    fn synthetic_diffraction_psf(
        shape: (usize, usize),
        pixel_scale: Angle,
        pupil_radius_frac: f64,
        obstruction_frac: f64,
    ) -> Psf {
        let (ny, nx) = shape;
        let cy = usize_to_f64(ny / 2);
        let cx = usize_to_f64(nx / 2);
        let r_outer = pupil_radius_frac * usize_to_f64(ny.min(nx));
        let r_inner = obstruction_frac * r_outer;

        let mut buf = vec![Complex64::new(0.0, 0.0); ny * nx];
        for y in 0..ny {
            let dy = usize_to_f64(y) - cy;
            for x in 0..nx {
                let dx = usize_to_f64(x) - cx;
                let r = dy.hypot(dx);
                if r <= r_outer && r >= r_inner {
                    buf[y * nx + x] = Complex64::new(1.0, 0.0);
                }
            }
        }

        let mut plan = Fft2Plan::new(ny, nx);
        plan.forward(&mut buf);

        // Shift DC to (ny / 2, nx / 2) and take |E|^2.
        let mut img = RMatrix::zeros((ny, nx));
        let hy = ny / 2;
        let hx = nx / 2;
        for y in 0..ny {
            let sy = (y + ny - hy) % ny;
            for x in 0..nx {
                let sx = (x + nx - hx) % nx;
                img[[y, x]] = buf[sy * nx + sx].norm_sqr();
            }
        }
        Psf::new(img, pixel_scale).unwrap().normalized().unwrap()
    }

    #[test]
    fn fourier_windows_satisfy_equivalence_relations_and_validation() {
        let shape = (33, 33);
        let hann = FourierWindow::Hanning.evaluate(shape).unwrap();
        let scb_hann = FourierWindow::SplitCosineBell {
            alpha: 1.0,
            beta: 0.0,
        }
        .evaluate(shape)
        .unwrap();
        let tukey = FourierWindow::Tukey { alpha: 0.4 }.evaluate(shape).unwrap();
        let scb_tukey = FourierWindow::SplitCosineBell {
            alpha: 0.4,
            beta: 0.6,
        }
        .evaluate(shape)
        .unwrap();
        let cosbell = FourierWindow::CosineBell { alpha: 0.5 }
            .evaluate(shape)
            .unwrap();
        let scb_cos = FourierWindow::SplitCosineBell {
            alpha: 0.5,
            beta: 0.0,
        }
        .evaluate(shape)
        .unwrap();
        let tophat = FourierWindow::TopHat { beta: 0.35 }
            .evaluate(shape)
            .unwrap();
        let scb_th = FourierWindow::SplitCosineBell {
            alpha: 0.0,
            beta: 0.35,
        }
        .evaluate(shape)
        .unwrap();

        for y in 0..33 {
            for x in 0..33 {
                assert!((hann[[y, x]] - scb_hann[[y, x]]).abs() < 1e-15);
                assert!((tukey[[y, x]] - scb_tukey[[y, x]]).abs() < 1e-15);
                assert!((cosbell[[y, x]] - scb_cos[[y, x]]).abs() < 1e-15);
                assert!((tophat[[y, x]] - scb_th[[y, x]]).abs() < 1e-15);
            }
        }

        // DC center is always 1.0; corner (r = sqrt(2) > 1) is 0.0 for all tapers.
        assert!((hann[[16, 16]] - 1.0).abs() < 1e-15);
        assert!((hann[[0, 0]]).abs() < 1e-15);
        assert!((tukey[[16, 16]] - 1.0).abs() < 1e-15);
        assert!((tukey[[0, 0]]).abs() < 1e-15);
        assert!((tophat[[16, 16]] - 1.0).abs() < 1e-15);
        assert!((tophat[[0, 0]]).abs() < 1e-15);

        assert!(matches!(
            FourierWindow::SplitCosineBell {
                alpha: 1.2,
                beta: 0.2
            }
            .evaluate(shape),
            Err(PsfError::InvalidOption(_))
        ));
        assert!(matches!(
            FourierWindow::TopHat { beta: -0.1 }.evaluate(shape),
            Err(PsfError::InvalidOption(_))
        ));
    }

    #[test]
    fn gaussian_fourier_matching_recovers_analytical_beam_matching_kernel() {
        let scale = Angle::from_arcsec(0.02);
        let shape = (65, 65);
        let src_beam = Beam::new(
            Angle::from_arcsec(0.14),
            Angle::from_arcsec(0.10),
            Angle::from_deg(20.0),
        )
        .unwrap();
        let tgt_beam = Beam::new(
            Angle::from_arcsec(0.26),
            Angle::from_arcsec(0.22),
            Angle::from_deg(-35.0),
        )
        .unwrap();

        let src_psf = Psf::from_beam(src_beam, scale, Some(shape)).unwrap();
        let tgt_psf = Psf::from_beam(tgt_beam, scale, Some(shape)).unwrap();

        let analytic = src_beam
            .matching_kernel(tgt_beam, scale, Some(shape))
            .unwrap();
        let fourier = src_psf
            .matching_kernel(
                &tgt_psf,
                MatchingOptions {
                    window: FourierWindow::SplitCosineBell {
                        alpha: 0.35,
                        beta: 0.35,
                    },
                    wiener: None,
                    normalize: true,
                },
            )
            .unwrap();

        assert!((fourier.iter().sum::<f64>() - 1.0).abs() < 1e-13);

        let max_kernel_diff = fourier
            .iter()
            .zip(analytic.iter())
            .map(|(&a, &b)| (a - b).abs())
            .fold(0.0_f64, f64::max);
        assert!(
            max_kernel_diff < 1e-4,
            "max kernel diff vs analytic Gaussian = {max_kernel_diff}"
        );

        let quality = src_psf
            .evaluate_matching_quality(&tgt_psf, &fourier)
            .unwrap();
        assert!(
            quality.negative_weight < 1e-3,
            "unexpected negative weight W_- = {}",
            quality.negative_weight
        );
        assert!(
            quality.residual < 1e-3,
            "unexpected L1 residual D = {}",
            quality.residual
        );
    }

    #[test]
    fn diffraction_psf_matching_handles_otf_nulls_with_window_and_wiener() {
        let scale = Angle::from_mas(12.25);
        let shape = (65, 65);

        // Narrower short-wavelength obstructed diffraction PSF -> broader longer-wavelength PSF.
        let src = synthetic_diffraction_psf(shape, scale, 0.24, 0.25);
        let tgt = synthetic_diffraction_psf(shape, scale, 0.14, 0.25);

        // SplitCosineBell radial low-pass windowing spanning the target OTF cutoff (~0.56)
        // while rolling off before the source OTF cutoff (~0.96).
        let k_win = src
            .matching_kernel(
                &tgt,
                MatchingOptions {
                    window: FourierWindow::SplitCosineBell {
                        alpha: 0.35,
                        beta: 0.50,
                    },
                    wiener: None,
                    normalize: true,
                },
            )
            .unwrap();
        let q_win = src.evaluate_matching_quality(&tgt, &k_win).unwrap();
        assert!(
            q_win.residual < 0.05,
            "windowed diffraction residual too high: D = {}",
            q_win.residual
        );
        assert!(
            q_win.negative_weight < 0.5,
            "windowed diffraction ringing too high: W_- = {}",
            q_win.negative_weight
        );

        // Wiener damping across OTF nulls with a gentle Tukey taper.
        let k_wiener = src
            .matching_kernel(
                &tgt,
                MatchingOptions {
                    window: FourierWindow::Tukey { alpha: 0.3 },
                    wiener: Some(1e-3),
                    normalize: true,
                },
            )
            .unwrap();
        let q_wiener = src.evaluate_matching_quality(&tgt, &k_wiener).unwrap();
        assert!(
            q_wiener.residual < 0.05,
            "Wiener diffraction residual too high: D = {}",
            q_wiener.residual
        );

        // Also match the diffraction PSF directly to a broader analytical Gaussian beam.
        let gauss_tgt = Psf::from_beam(
            Beam::circular(Angle::from_mas(110.0)).unwrap(),
            scale,
            Some(shape),
        )
        .unwrap();
        let k_to_gauss = src
            .matching_kernel(
                &gauss_tgt,
                MatchingOptions {
                    window: FourierWindow::SplitCosineBell {
                        alpha: 0.25,
                        beta: 0.25,
                    },
                    wiener: Some(1e-4),
                    normalize: true,
                },
            )
            .unwrap();
        let q_gauss = src
            .evaluate_matching_quality(&gauss_tgt, &k_to_gauss)
            .unwrap();
        assert!(
            q_gauss.residual < 0.03,
            "diffraction-to-Gaussian residual too high: D = {}",
            q_gauss.residual
        );
    }

    #[test]
    fn identical_and_shifted_psfs_recover_delta_and_exact_shift_without_flip() {
        let scale = Angle::from_mas(10.0);
        let shape = (33, 33);
        let base = Psf::from_beam(
            Beam::circular(Angle::from_mas(50.0)).unwrap(),
            scale,
            Some(shape),
        )
        .unwrap();

        // Identical PSFs -> centered unit delta kernel.
        let id_kernel = base
            .matching_kernel(
                &base,
                MatchingOptions {
                    window: FourierWindow::None,
                    wiener: None,
                    normalize: true,
                },
            )
            .unwrap();
        assert!((id_kernel[[16, 16]] - 1.0).abs() < 1e-12);
        let id_q = base.evaluate_matching_quality(&base, &id_kernel).unwrap();
        assert!(id_q.residual < 1e-11);
        assert!(id_q.negative_weight < 1e-11);

        // Shift target by (+2 rows, -3 cols) -> matching kernel must put peak at (16 + 2, 16 - 3).
        let mut shifted_arr = RMatrix::zeros(shape);
        for y in 2..33 {
            for x in 0..30 {
                shifted_arr[[y, x]] = base.data()[[y - 2, x + 3]];
            }
        }
        let shifted = Psf::new(shifted_arr, scale).unwrap().normalized().unwrap();
        let shift_kernel = base
            .matching_kernel(
                &shifted,
                MatchingOptions {
                    window: FourierWindow::SplitCosineBell {
                        alpha: 0.3,
                        beta: 0.4,
                    },
                    wiener: Some(1e-6),
                    normalize: true,
                },
            )
            .unwrap();
        let convolved =
            convolve_fft(base.data(), &shift_kernel, ConvolveOptions::default()).unwrap();
        let l1: f64 = convolved
            .iter()
            .zip(shifted.data().iter())
            .map(|(&a, &b)| (a - b).abs())
            .sum();
        assert!(l1 < 0.02, "shifted PSF match L1 = {l1}");
    }

    #[test]
    fn matching_kernel_rejects_mismatched_shapes_scales_and_bad_wiener() {
        let scale1 = Angle::from_mas(10.0);
        let scale2 = Angle::from_mas(12.0);
        let p1 = Psf::from_beam(
            Beam::circular(Angle::from_mas(40.0)).unwrap(),
            scale1,
            Some((25, 25)),
        )
        .unwrap();
        let p_shape = Psf::from_beam(
            Beam::circular(Angle::from_mas(40.0)).unwrap(),
            scale1,
            Some((31, 31)),
        )
        .unwrap();
        let p_scale = Psf::from_beam(
            Beam::circular(Angle::from_mas(40.0)).unwrap(),
            scale2,
            Some((25, 25)),
        )
        .unwrap();

        assert!(matches!(
            p1.matching_kernel(&p_shape, MatchingOptions::default()),
            Err(PsfError::InvalidShape(_))
        ));
        assert!(matches!(
            p1.matching_kernel(&p_scale, MatchingOptions::default()),
            Err(PsfError::InvalidOption(_))
        ));
        assert!(matches!(
            p1.matching_kernel(
                &p1,
                MatchingOptions {
                    wiener: Some(-1e-3),
                    ..MatchingOptions::default()
                }
            ),
            Err(PsfError::InvalidOption(_))
        ));
    }
}
