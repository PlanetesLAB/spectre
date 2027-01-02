//! Tabulated two-dimensional point-spread functions (PSFs), FITS I/O, 2D FFT convolution,
//! and regularized Fourier PSF resolution matching.

mod fft;
mod fits;
mod matching;

use fitsio::errors::Error as FitsioError;
use planetes_ext::types::RMatrix;
use thiserror::Error;

use crate::beam::BeamError;
use crate::beam::{Angle, Beam, SolidAngle};

pub use fft::ConvolveOptions;
pub use fft::convolve_fft;
pub use fft::{BoundaryMode, NanTreatment};
pub use matching::FourierWindow;
pub use matching::{MatchingOptions, MatchingQuality};

/// Errors returned when constructing or operating on a tabulated 2D [`Psf`] or running
/// 2D FFT convolution.
#[derive(Debug, Error, PartialEq)]
pub enum PsfError {
    #[error("{0} cannot have any zero-length axis")]
    EmptyArray(&'static str),

    #[error("{0} contains non-finite values")]
    NonFiniteData(&'static str),

    #[error("PSF pixel scale must be positive and finite ({scale_rad} rad)")]
    InvalidPixelScale { scale_rad: f64 },

    #[error("PSF total flux must be positive and finite ({total_flux})")]
    NonPositiveFlux { total_flux: f64 },

    #[error("convolution kernel sums to zero and cannot be normalized")]
    ZeroKernelSum,

    #[error("invalid PSF shape: {0}")]
    InvalidShape(&'static str),

    #[error("invalid PSF option: {0}")]
    InvalidOption(&'static str),

    #[error("unsupported FITS PSF layout: {0}")]
    UnsupportedFitsLayout(String),

    #[error("FITS PSF header does not specify a pixel scale")]
    MissingPixelScale,

    #[error("unsupported FITS angular unit `{0}`")]
    UnsupportedFitsUnit(String),

    #[error(transparent)]
    Beam(#[from] BeamError),

    #[error("FITS error: {0}")]
    Fits(String),
}

impl From<FitsioError> for PsfError {
    fn from(err: FitsioError) -> Self {
        Self::Fits(err.to_string())
    }
}

/// Tabulated two-dimensional empirical or simulated point-spread function (PSF)
/// on a square-pixel grid.
///
/// Array axes follow `(ny, nx)` (`row = y` increasing North, `col = x` increasing West),
/// with the PSF reference center at pixel `(ny / 2, nx / 2)`.
#[derive(Clone, Debug, PartialEq)]
pub struct Psf {
    data: RMatrix,
    pixel_scale: Angle,
}

impl Psf {
    /// Constructs a tabulated 2D PSF from its image array and square pixel scale.
    ///
    /// Preserves the raw flux normalization of `data` so finite-aperture simulated PSFs
    /// retain their aperture energy fraction; call [`Self::normalized`] to rescale to unit sum.
    ///
    /// # Errors
    /// Returns [`PsfError::EmptyArray`] if `data` has a zero-length axis,
    /// [`PsfError::NonFiniteData`] if any pixel is non-finite, or
    /// [`PsfError::InvalidPixelScale`] if `pixel_scale` is non-positive or non-finite.
    pub fn new(data: RMatrix, pixel_scale: Angle) -> Result<Self, PsfError> {
        let (ny, nx) = data.dim();
        if ny == 0 || nx == 0 {
            return Err(PsfError::EmptyArray("PSF"));
        }
        if data.iter().any(|value| !value.is_finite()) {
            return Err(PsfError::NonFiniteData("PSF"));
        }
        let scale_rad = pixel_scale.as_rad();
        if !scale_rad.is_finite() || scale_rad <= 0.0 {
            return Err(PsfError::InvalidPixelScale { scale_rad });
        }
        Ok(Self { data, pixel_scale })
    }

    /// Evaluates an analytical elliptical Gaussian [`Beam`] onto a unit-sum tabulated [`Psf`]
    /// at the given square `pixel_scale` and optional odd `shape`.
    ///
    /// # Errors
    /// Propagates [`BeamError`] from [`Beam::as_kernel`].
    pub fn from_beam(
        beam: Beam,
        pixel_scale: Angle,
        shape: Option<(usize, usize)>,
    ) -> Result<Self, PsfError> {
        let kernel = beam.as_kernel(pixel_scale, shape)?;
        Self::new(kernel, pixel_scale)
    }

    /// Underlying `(ny, nx)` PSF image array.
    #[must_use]
    pub const fn data(&self) -> &RMatrix {
        &self.data
    }

    /// Spatial dimensions `(ny, nx)`.
    #[must_use]
    pub fn shape(&self) -> (usize, usize) {
        self.data.dim()
    }

    /// Angular width of one square pixel.
    #[must_use]
    pub const fn pixel_scale(&self) -> Angle {
        self.pixel_scale
    }

    /// Solid angle of one square pixel ($\Omega_{\mathrm{pix}} = \Delta\theta^2$).
    #[must_use]
    pub const fn pixel_area(&self) -> SolidAngle {
        let d = self.pixel_scale.as_rad();
        SolidAngle::from_sr(d * d)
    }

    /// Sum of all pixels in the PSF array ($\sum_{y, x} P_{y, x}$).
    #[must_use]
    pub fn total_flux(&self) -> f64 {
        self.data.iter().sum()
    }

    /// Returns a copy of `self` rescaled to unit total flux ($\sum_{y, x} P_{y, x} = 1$).
    ///
    /// # Errors
    /// Returns [`PsfError::NonPositiveFlux`] if the total flux is non-positive or non-finite.
    pub fn normalized(&self) -> Result<Self, PsfError> {
        let total = self.total_flux();
        if !total.is_finite() || total <= 0.0 {
            return Err(PsfError::NonPositiveFlux { total_flux: total });
        }
        Ok(Self {
            data: self.data.mapv(|value| value / total),
            pixel_scale: self.pixel_scale,
        })
    }

    /// Returns the `(row, col)` index of the maximum-value pixel.
    #[must_use]
    pub fn peak_pixel(&self) -> (usize, usize) {
        let (ny, nx) = self.shape();
        let mut best = (0, 0);
        let mut best_val = f64::NEG_INFINITY;
        for y in 0..ny {
            for x in 0..nx {
                let value = self.data[[y, x]];
                if value > best_val {
                    best_val = value;
                    best = (y, x);
                }
            }
        }
        best
    }

    /// Shifts the PSF by an integer pixel offset (zero-filled at exposed edges) so its peak
    /// pixel lies at the reference center `(ny / 2, nx / 2)`.
    #[must_use]
    pub fn center_on_peak(&self) -> Self {
        let (ny, nx) = self.shape();
        let (py, px) = self.peak_pixel();
        let cy = ny / 2;
        let cx = nx / 2;
        if py == cy && px == cx {
            return self.clone();
        }
        let mut out = RMatrix::zeros((ny, nx));
        for y in 0..ny {
            let Some(sy) = (y + py).checked_sub(cy) else {
                continue;
            };
            if sy >= ny {
                continue;
            }
            for x in 0..nx {
                let Some(sx) = (x + px).checked_sub(cx) else {
                    continue;
                };
                if sx >= nx {
                    continue;
                }
                out[[y, x]] = self.data[[sy, sx]];
            }
        }
        Self {
            data: out,
            pixel_scale: self.pixel_scale,
        }
    }

    /// Zero-pads the PSF to `target_shape`, mapping `(ny / 2, nx / 2)` onto
    /// `(target_ny / 2, target_nx / 2)`.
    ///
    /// # Errors
    /// Returns [`PsfError::InvalidShape`] if either target dimension is smaller than the
    /// current PSF dimension.
    pub fn pad_to(&self, target_shape: (usize, usize)) -> Result<Self, PsfError> {
        let (ny, nx) = self.shape();
        let (ty, tx) = target_shape;
        if ty < ny || tx < nx {
            return Err(PsfError::InvalidShape(
                "target pad shape must be at least as large as the PSF in both dimensions",
            ));
        }
        let y_off = ty / 2 - ny / 2;
        let x_off = tx / 2 - nx / 2;
        let mut out = RMatrix::zeros((ty, tx));
        for y in 0..ny {
            for x in 0..nx {
                out[[y + y_off, x + x_off]] = self.data[[y, x]];
            }
        }
        Ok(Self {
            data: out,
            pixel_scale: self.pixel_scale,
        })
    }

    /// Crops the PSF around its reference center `(ny / 2, nx / 2)` to `target_shape`.
    ///
    /// # Errors
    /// Returns [`PsfError::InvalidShape`] if either target dimension is zero or exceeds
    /// the current PSF dimension.
    pub fn crop_to(&self, target_shape: (usize, usize)) -> Result<Self, PsfError> {
        let (ny, nx) = self.shape();
        let (ty, tx) = target_shape;
        if ty == 0 || tx == 0 || ty > ny || tx > nx {
            return Err(PsfError::InvalidShape(
                "target crop shape must be positive and no larger than the PSF",
            ));
        }
        let y_off = ny / 2 - ty / 2;
        let x_off = nx / 2 - tx / 2;
        let mut out = RMatrix::zeros((ty, tx));
        for y in 0..ty {
            for x in 0..tx {
                out[[y, x]] = self.data[[y + y_off, x + x_off]];
            }
        }
        Ok(Self {
            data: out,
            pixel_scale: self.pixel_scale,
        })
    }

    /// Noise-equivalent effective solid angle of the PSF:
    /// $\Omega_{\mathrm{eff}} = \Omega_{\mathrm{pix}} \frac{(\sum_{y, x} P_{y, x})^2}{\sum_{y, x} P_{y, x}^2}$.
    ///
    /// Invariant to overall PSF scaling. For a well-sampled 2D Gaussian beam,
    /// $\Omega_{\mathrm{eff}} = 4 \pi \sigma_{\mathrm{maj}} \sigma_{\mathrm{min}} = 2 \Omega_{\mathrm{beam}}$.
    ///
    /// # Errors
    /// Returns [`PsfError::NonPositiveFlux`] if the total flux is non-positive or the sum
    /// of squares is zero.
    pub fn effective_area(&self) -> Result<SolidAngle, PsfError> {
        let total = self.total_flux();
        if !total.is_finite() || total <= 0.0 {
            return Err(PsfError::NonPositiveFlux { total_flux: total });
        }
        let sum_sq: f64 = self.data.iter().map(|&value| value * value).sum();
        if sum_sq <= 0.0 {
            return Err(PsfError::NonPositiveFlux { total_flux: total });
        }
        Ok(SolidAngle::from_sr(
            self.pixel_area().as_sr() * (total * total) / sum_sq,
        ))
    }

    /// Fraction of the PSF's total flux whose pixel centers lie within angular `radius`
    /// of the reference center `(ny / 2, nx / 2)`.
    ///
    /// # Errors
    /// Returns [`PsfError::InvalidOption`] if `radius` is negative or non-finite, or
    /// [`PsfError::NonPositiveFlux`] if the PSF total flux is non-positive.
    pub fn encircled_energy(&self, radius: Angle) -> Result<f64, PsfError> {
        let r_rad = radius.as_rad();
        if !r_rad.is_finite() || r_rad < 0.0 {
            return Err(PsfError::InvalidOption(
                "encircled energy radius must be finite and nonnegative",
            ));
        }
        let total = self.total_flux();
        if !total.is_finite() || total <= 0.0 {
            return Err(PsfError::NonPositiveFlux { total_flux: total });
        }

        let r_pix = r_rad / self.pixel_scale.as_rad();
        let r2 = r_pix * r_pix;
        let (ny, nx) = self.shape();
        let cy = usize_to_f64(ny / 2);
        let cx = usize_to_f64(nx / 2);

        let mut enclosed = 0.0;
        for y in 0..ny {
            let dy = usize_to_f64(y) - cy;
            for x in 0..nx {
                let dx = usize_to_f64(x) - cx;
                if dy * dy + dx * dx <= r2 {
                    enclosed += self.data[[y, x]];
                }
            }
        }
        Ok(enclosed / total)
    }

    /// Convolves `image` with this PSF using 2D FFT convolution.
    ///
    /// # Errors
    /// Propagates [`PsfError`] from [`convolve_fft`].
    pub fn convolve(&self, image: &RMatrix, options: ConvolveOptions) -> Result<RMatrix, PsfError> {
        convolve_fft(image, &self.data, options)
    }
}

#[expect(
    clippy::cast_precision_loss,
    reason = "bounded 2D image dimension or pixel index"
)]
const fn usize_to_f64(value: usize) -> f64 {
    value as f64
}
