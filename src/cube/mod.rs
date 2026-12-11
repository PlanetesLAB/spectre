//! Three-dimensional spectral cubes, FITS cube I/O, cutouts, masking, beam matching,
//! and moment maps.

mod fits;
mod moments;

pub use moments::Map2D;

use std::ops::Range;

use fitsio::errors::Error as FitsioError;
use planetes_ext::types::{BMatrix, BTensor, BVector, RMatrix, RTensor, RVector};
use thiserror::Error;

use crate::beam::{Angle, Beam, SolidAngle, SurfaceBrightness};
use crate::beam::{BeamError, FitsBeam};
use crate::psf::PsfError;
use crate::psf::convolve_fft;
use crate::psf::{ConvolveOptions, MatchingOptions, Psf};
use crate::spectrum::{DopplerConvention, FluxUnit, SpectralUnit, SpectrumError};
use crate::spectrum::{SpectralAxis, SpectralCoord, Spectrum};

/// Errors returned when constructing or operating on a [`SpectralCube`].
#[derive(Debug, Error, PartialEq)]
pub enum CubeError {
    #[error("cube data cannot have any zero-length axis")]
    EmptyCube,

    #[error("{field} mask shape {actual} does not match expected shape {expected}")]
    MaskShapeMismatch {
        field: &'static str,
        expected: String,
        actual: String,
    },

    #[error("BEAMS table length ({actual}) does not match spectral channel count ({expected})")]
    BeamCountMismatch { expected: usize, actual: usize },

    #[error("invalid spatial cutout: {0}")]
    InvalidCutout(&'static str),

    #[error("invalid WCS metadata: {0}")]
    InvalidWcs(&'static str),

    #[error("unsupported FITS cube layout: {0}")]
    UnsupportedFitsLayout(String),

    #[error("unsupported FITS unit `{0}`")]
    UnsupportedFitsUnit(String),

    #[error("operation requires beam metadata on the cube")]
    MissingBeam,

    #[error("unsupported flux unit conversion: {0}")]
    UnsupportedFluxConversion(&'static str),

    #[error(transparent)]
    Beam(#[from] BeamError),

    #[error(transparent)]
    Psf(#[from] PsfError),

    #[error(transparent)]
    Spectrum(#[from] SpectrumError),

    #[error("FITS error: {0}")]
    Fits(String),
}

impl From<FitsioError> for CubeError {
    fn from(err: FitsioError) -> Self {
        Self::Fits(err.to_string())
    }
}

/// Physical unit of the two spatial axes in a [`SpatialWcs`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SpatialAxisUnit {
    /// Celestial degrees ($\mathrm{deg}$), standard for FITS sky images.
    Deg,
    /// Angular arcseconds ($\mathrm{arcsec}$).
    Arcsec,
    /// Physical distance in astronomical units ($\mathrm{au}$).
    Au,
}

impl SpatialAxisUnit {
    pub(crate) const fn fits_unit_str(self) -> &'static str {
        match self {
            Self::Deg => "deg",
            Self::Arcsec => "arcsec",
            Self::Au => "AU",
        }
    }
}

/// Linear two-dimensional spatial coordinate header describing FITS axes 1 ($x$) and 2 ($y$).
#[derive(Clone, Debug, PartialEq)]
pub struct SpatialWcs {
    pub ctype1: String,
    pub ctype2: String,
    /// 1-based FITS reference pixel along axis 1 ($x$).
    pub crpix1: f64,
    /// 1-based FITS reference pixel along axis 2 ($y$).
    pub crpix2: f64,
    /// World coordinate at `crpix1` in [`Self::unit`].
    pub crval1: f64,
    /// World coordinate at `crpix2` in [`Self::unit`].
    pub crval2: f64,
    /// Coordinate increment per pixel along axis 1 (typically negative for right ascension).
    pub cdelt1: f64,
    /// Coordinate increment per pixel along axis 2.
    pub cdelt2: f64,
    /// Unit shared by `crval1`, `crval2`, `cdelt1`, and `cdelt2`.
    pub unit: SpatialAxisUnit,
}

impl SpatialWcs {
    /// Constructs a centered celestial `RA---SIN` / `DEC--SIN` WCS with square pixels
    /// of angular width `pixel_scale` ($\mathrm{CDELT1} < 0$, $\mathrm{CDELT2} > 0$).
    ///
    /// # Errors
    /// Returns [`CubeError::InvalidWcs`] if `pixel_scale` is non-positive or non-finite,
    /// or if `nx == 0` or `ny == 0`.
    pub fn celestial_sin(
        ra_deg: f64,
        dec_deg: f64,
        pixel_scale: Angle,
        nx: usize,
        ny: usize,
    ) -> Result<Self, CubeError> {
        let scale_deg = pixel_scale.as_deg();
        if !ra_deg.is_finite()
            || !dec_deg.is_finite()
            || !scale_deg.is_finite()
            || scale_deg <= 0.0
            || nx == 0
            || ny == 0
        {
            return Err(CubeError::InvalidWcs(
                "celestial WCS requires finite coordinates, positive pixel scale, and nonzero dimensions",
            ));
        }
        Ok(Self {
            ctype1: "RA---SIN".to_string(),
            ctype2: "DEC--SIN".to_string(),
            crpix1: 0.5 * usize_to_f64(nx + 1),
            crpix2: 0.5 * usize_to_f64(ny + 1),
            crval1: ra_deg,
            crval2: dec_deg,
            cdelt1: -scale_deg,
            cdelt2: scale_deg,
            unit: SpatialAxisUnit::Deg,
        })
    }

    /// Constructs a physical Cartesian `(X, Y)` WCS in $\mathrm{au}$ anchored at pixel `(1, 1)`.
    ///
    /// # Errors
    /// Returns [`CubeError::InvalidWcs`] if any coordinate is non-finite or `dx == 0` / `dy == 0`.
    pub fn physical_au(xmin: f64, ymin: f64, dx: f64, dy: f64) -> Result<Self, CubeError> {
        if !xmin.is_finite()
            || !ymin.is_finite()
            || !dx.is_finite()
            || !dy.is_finite()
            || dx == 0.0
            || dy == 0.0
        {
            return Err(CubeError::InvalidWcs(
                "physical AU WCS requires finite origin and nonzero pixel spacing",
            ));
        }
        Ok(Self {
            ctype1: "X".to_string(),
            ctype2: "Y".to_string(),
            crpix1: 1.0,
            crpix2: 1.0,
            crval1: xmin,
            crval2: ymin,
            cdelt1: dx,
            cdelt2: dy,
            unit: SpatialAxisUnit::Au,
        })
    }

    /// Validates that all WCS numbers are finite and both pixel increments are nonzero.
    ///
    /// # Errors
    /// Returns [`CubeError::InvalidWcs`] if validation fails.
    pub fn validate(&self) -> Result<(), CubeError> {
        if !self.crpix1.is_finite()
            || !self.crpix2.is_finite()
            || !self.crval1.is_finite()
            || !self.crval2.is_finite()
            || !self.cdelt1.is_finite()
            || !self.cdelt2.is_finite()
            || self.cdelt1 == 0.0
            || self.cdelt2 == 0.0
        {
            return Err(CubeError::InvalidWcs(
                "WCS reference values must be finite and CDELT1/CDELT2 must be nonzero",
            ));
        }
        Ok(())
    }

    /// Returns the world coordinate along axis 1 ($x$) for 0-based pixel index `ix`.
    #[must_use]
    pub fn x_coord(&self, ix: usize) -> f64 {
        (usize_to_f64(ix + 1) - self.crpix1).mul_add(self.cdelt1, self.crval1)
    }

    /// Returns the world coordinate along axis 2 ($y$) for 0-based pixel index `iy`.
    #[must_use]
    pub fn y_coord(&self, iy: usize) -> f64 {
        (usize_to_f64(iy + 1) - self.crpix2).mul_add(self.cdelt2, self.crval2)
    }

    /// Returns the angular pixel scales `(scale_x, scale_y)` as positive [`Angle`] values.
    ///
    /// `distance_pc` is required when `self.unit == SpatialAxisUnit::Au` ($\theta[\mathrm{arcsec}] = \Delta x[\mathrm{au}] / d[\mathrm{pc}]$).
    ///
    /// # Errors
    /// Returns [`CubeError::InvalidWcs`] if `distance_pc` is missing, non-positive, or non-finite
    /// for a physical `AU` WCS.
    pub fn pixel_scales(&self, distance_pc: Option<f64>) -> Result<(Angle, Angle), CubeError> {
        match self.unit {
            SpatialAxisUnit::Deg => Ok((
                Angle::from_deg(self.cdelt1.abs()),
                Angle::from_deg(self.cdelt2.abs()),
            )),
            SpatialAxisUnit::Arcsec => Ok((
                Angle::from_arcsec(self.cdelt1.abs()),
                Angle::from_arcsec(self.cdelt2.abs()),
            )),
            SpatialAxisUnit::Au => {
                let Some(d) = distance_pc else {
                    return Err(CubeError::InvalidWcs(
                        "converting AU spatial pixel scale to angle requires distance_pc",
                    ));
                };
                if !d.is_finite() || d <= 0.0 {
                    return Err(CubeError::InvalidWcs(
                        "distance_pc must be positive and finite",
                    ));
                }
                Ok((
                    Angle::from_arcsec(self.cdelt1.abs() / d),
                    Angle::from_arcsec(self.cdelt2.abs() / d),
                ))
            }
        }
    }

    /// Returns the pixel solid angle $\Omega_{\mathrm{pix}} = |\Delta\theta_{x}| |\Delta\theta_{y}|$.
    ///
    /// # Errors
    /// Propagates errors from [`Self::pixel_scales`].
    pub fn pixel_area(&self, distance_pc: Option<f64>) -> Result<SolidAngle, CubeError> {
        let (dx, dy) = self.pixel_scales(distance_pc)?;
        Ok(SolidAngle::from_sr(dx.as_rad() * dy.as_rad()))
    }

    /// Returns a copy of `self` with reference pixels shifted for a cutout starting at
    /// 0-based pixel `(y_start, x_start)`.
    #[must_use]
    pub fn cutout(&self, y_start: usize, x_start: usize) -> Self {
        let mut out = self.clone();
        out.crpix1 -= usize_to_f64(x_start);
        out.crpix2 -= usize_to_f64(y_start);
        out
    }

    /// Converts a physical `AU` WCS into a centered celestial `RA---SIN` / `DEC--SIN` WCS
    /// projected at `distance_pc`.
    ///
    /// # Errors
    /// Returns [`CubeError::InvalidWcs`] if `distance_pc` or sky coordinates are invalid,
    /// or if pixel scales are non-square (`|cdelt1| != |cdelt2|`).
    pub fn to_celestial_sin(
        &self,
        ra_deg: f64,
        dec_deg: f64,
        distance_pc: f64,
        nx: usize,
        ny: usize,
    ) -> Result<Self, CubeError> {
        let (dx, dy) = self.pixel_scales(Some(distance_pc))?;
        let rel_diff = (dx.as_rad() - dy.as_rad()).abs() / dx.as_rad().max(dy.as_rad());
        if rel_diff > 1e-6 {
            return Err(CubeError::InvalidWcs(
                "celestial_sin conversion requires square pixels",
            ));
        }
        Self::celestial_sin(ra_deg, dec_deg, dx, nx, ny)
    }

    pub(crate) fn square_pixel_scale(&self, distance_pc: Option<f64>) -> Result<Angle, CubeError> {
        let (dx, dy) = self.pixel_scales(distance_pc)?;
        let max_d = dx.as_rad().max(dy.as_rad());
        if (dx.as_rad() - dy.as_rad()).abs() / max_d > 1e-3 {
            return Err(CubeError::InvalidWcs(
                "2D convolution requires square spatial pixels",
            ));
        }
        Ok(dx)
    }
}

/// Three-dimensional spectral cube stored in canonical `(n_spec, ny, nx)` order.
///
/// Optional `mask` uses the convention `true` = masked / excluded voxel (in addition to
/// any non-finite voxel in `data`).
#[derive(Clone, Debug, PartialEq)]
pub struct SpectralCube {
    data: RTensor,
    spectral_axis: SpectralAxis,
    spatial_wcs: SpatialWcs,
    flux_unit: FluxUnit,
    beam: Option<FitsBeam>,
    mask: Option<BTensor>,
}

impl SpectralCube {
    /// Constructs a validated [`SpectralCube`] from `(n_spec, ny, nx)` data.
    ///
    /// # Errors
    /// Returns [`CubeError::EmptyCube`] if any axis is zero, [`CubeError::InvalidWcs`] if
    /// `spatial_wcs` is invalid, or [`SpectrumError::LengthMismatch`] if `n_spec` differs
    /// from `spectral_axis.len()`.
    pub fn new(
        data: RTensor,
        spectral_axis: SpectralAxis,
        spatial_wcs: SpatialWcs,
        flux_unit: FluxUnit,
    ) -> Result<Self, CubeError> {
        let (n_spec, ny, nx) = data.dim();
        if n_spec == 0 || ny == 0 || nx == 0 {
            return Err(CubeError::EmptyCube);
        }
        if n_spec != spectral_axis.len() {
            return Err(SpectrumError::LengthMismatch {
                field: "cube spectral axis",
                expected: spectral_axis.len(),
                actual: n_spec,
            }
            .into());
        }
        spatial_wcs.validate()?;
        Ok(Self {
            data,
            spectral_axis,
            spatial_wcs,
            flux_unit,
            beam: None,
            mask: None,
        })
    }

    /// Attaches beam metadata (single beam or per-channel `BEAMS` table).
    ///
    /// # Errors
    /// Returns [`CubeError::BeamCountMismatch`] if a per-channel table length does not equal
    /// `self.n_channels()`.
    pub fn with_beam(mut self, beam: FitsBeam) -> Result<Self, CubeError> {
        if let FitsBeam::Table(ref beams) = beam
            && beams.len() != self.n_channels()
        {
            return Err(CubeError::BeamCountMismatch {
                expected: self.n_channels(),
                actual: beams.len(),
            });
        }
        self.beam = Some(beam);
        Ok(self)
    }

    /// Attaches a 3D boolean mask in `(n_spec, ny, nx)` order
    /// (`true` = masked / excluded voxel).
    ///
    /// # Errors
    /// Returns [`CubeError::MaskShapeMismatch`] if `mask.dim() != self.shape()`.
    pub fn with_mask(mut self, mask: BTensor) -> Result<Self, CubeError> {
        let expected = self.shape();
        let actual = mask.dim();
        if actual != expected {
            return Err(CubeError::MaskShapeMismatch {
                field: "3D",
                expected: format!("{expected:?}"),
                actual: format!("{actual:?}"),
            });
        }
        self.mask = Some(mask);
        Ok(self)
    }

    /// Underlying `(n_spec, ny, nx)` intensity array.
    #[must_use]
    pub const fn data(&self) -> &RTensor {
        &self.data
    }

    /// Cube dimensions `(n_spec, ny, nx)`.
    #[must_use]
    pub fn shape(&self) -> (usize, usize, usize) {
        self.data.dim()
    }

    /// Number of spectral channels (`n_spec`).
    #[must_use]
    pub fn n_channels(&self) -> usize {
        self.data.dim().0
    }

    /// Number of spatial rows (`ny`, FITS axis 2).
    #[must_use]
    pub fn ny(&self) -> usize {
        self.data.dim().1
    }

    /// Number of spatial columns (`nx`, FITS axis 1).
    #[must_use]
    pub fn nx(&self) -> usize {
        self.data.dim().2
    }

    /// Spectral axis of the cube.
    #[must_use]
    pub const fn spectral_axis(&self) -> &SpectralAxis {
        &self.spectral_axis
    }

    /// Spatial WCS header of the cube.
    #[must_use]
    pub const fn spatial_wcs(&self) -> &SpatialWcs {
        &self.spatial_wcs
    }

    /// Intensity / flux unit of the cube voxels.
    #[must_use]
    pub const fn flux_unit(&self) -> FluxUnit {
        self.flux_unit
    }

    /// Optional Gaussian beam or per-channel `BEAMS` table.
    #[must_use]
    pub const fn beam(&self) -> Option<&FitsBeam> {
        self.beam.as_ref()
    }

    /// Optional `(n_spec, ny, nx)` mask (`true` = masked / excluded).
    #[must_use]
    pub const fn mask(&self) -> Option<&BTensor> {
        self.mask.as_ref()
    }

    /// Returns whether voxel `(k, y, x)` is excluded (explicitly masked or non-finite).
    #[must_use]
    pub fn is_masked(&self, k: usize, y: usize, x: usize) -> bool {
        let explicit = self.mask.as_ref().is_some_and(|m| m[[k, y, x]]);
        explicit || !self.data[[k, y, x]].is_finite()
    }

    /// Returns a copy of the cube with its spectral axis converted to `target` unit.
    ///
    /// # Errors
    /// Propagates [`SpectrumError`] from [`SpectralAxis::to_unit`].
    pub fn with_spectral_unit(
        &self,
        target: SpectralUnit,
        rest: Option<SpectralCoord>,
        doppler: Option<DopplerConvention>,
    ) -> Result<Self, CubeError> {
        let spectral_axis = self.spectral_axis.to_unit(target, rest, doppler)?;
        Ok(Self {
            data: self.data.clone(),
            spectral_axis,
            spatial_wcs: self.spatial_wcs.clone(),
            flux_unit: self.flux_unit,
            beam: self.beam.clone(),
            mask: self.mask.clone(),
        })
    }

    /// Extracts a spatial sub-cube over 0-based pixel ranges `y_range` and `x_range`,
    /// shifting `CRPIX1` and `CRPIX2` accordingly.
    ///
    /// # Errors
    /// Returns [`CubeError::InvalidCutout`] if either range is empty or out of bounds.
    pub fn spatial_cutout(
        &self,
        y_range: Range<usize>,
        x_range: Range<usize>,
    ) -> Result<Self, CubeError> {
        let (n_spec, ny, nx) = self.shape();
        if y_range.is_empty() || x_range.is_empty() || y_range.end > ny || x_range.end > nx {
            return Err(CubeError::InvalidCutout(
                "spatial cutout ranges must be nonempty and within cube bounds",
            ));
        }

        let rows = y_range.len();
        let cols = x_range.len();
        let data = RTensor::from_shape_fn((n_spec, rows, cols), |(k, dy, dx)| {
            self.data[[k, y_range.start + dy, x_range.start + dx]]
        });
        let mask = self.mask.as_ref().map(|m| {
            BTensor::from_shape_fn((n_spec, rows, cols), |(k, dy, dx)| {
                m[[k, y_range.start + dy, x_range.start + dx]]
            })
        });

        Ok(Self {
            data,
            spectral_axis: self.spectral_axis.clone(),
            spatial_wcs: self.spatial_wcs.cutout(y_range.start, x_range.start),
            flux_unit: self.flux_unit,
            beam: self.beam.clone(),
            mask,
        })
    }

    /// Extracts all channels whose spectral coordinate lies in `[low.min(high), low.max(high)]`
    /// in the cube's current [`SpectralUnit`].
    ///
    /// Preserves channel ordering (ascending or descending), spatial WCS, mask, and slices
    /// any per-channel `BEAMS` table to match the retained channels.
    ///
    /// # Errors
    /// Returns [`SpectrumError::EmptySlab`] (wrapped in [`CubeError::Spectrum`]) if no
    /// channels fall inside the interval.
    pub fn spectral_slab(&self, low: f64, high: f64) -> Result<Self, CubeError> {
        let (lo, hi) = if low <= high {
            (low, high)
        } else {
            (high, low)
        };
        let indices: Vec<usize> = self
            .spectral_axis
            .values()
            .iter()
            .enumerate()
            .filter_map(|(k, &v)| (v >= lo && v <= hi).then_some(k))
            .collect();
        if indices.is_empty() {
            return Err(SpectrumError::EmptySlab { low: lo, high: hi }.into());
        }

        let (_, ny, nx) = self.shape();
        let new_n = indices.len();
        let data =
            RTensor::from_shape_fn((new_n, ny, nx), |(i, y, x)| self.data[[indices[i], y, x]]);

        let values = RVector::from_shape_fn(new_n, |i| self.spectral_axis.values()[indices[i]]);
        let mut spectral_axis = SpectralAxis::from_centers(values, self.spectral_axis.unit())?;
        if let (Some(r), Some(d)) = (self.spectral_axis.rest(), self.spectral_axis.doppler()) {
            spectral_axis = spectral_axis.with_rest(r, d)?;
        }

        let beam = match &self.beam {
            Some(FitsBeam::Single(b)) => Some(FitsBeam::Single(*b)),
            Some(FitsBeam::Table(beams)) => {
                Some(FitsBeam::Table(indices.iter().map(|&k| beams[k]).collect()))
            }
            None => None,
        };

        let mask = self
            .mask
            .as_ref()
            .map(|m| BTensor::from_shape_fn((new_n, ny, nx), |(i, y, x)| m[[indices[i], y, x]]));

        Ok(Self {
            data,
            spectral_axis,
            spatial_wcs: self.spatial_wcs.clone(),
            flux_unit: self.flux_unit,
            beam,
            mask,
        })
    }

    /// Combines an exclusion mask (`true` = exclude) of shape `(n_spec, ny, nx)`
    /// with any existing mask on `self`.
    ///
    /// # Errors
    /// Returns [`CubeError::MaskShapeMismatch`] if `exclude.dim() != self.shape()`.
    pub fn with_excluded_mask_3d(&self, exclude: &BTensor) -> Result<Self, CubeError> {
        let expected = self.shape();
        let actual = exclude.dim();
        if actual != expected {
            return Err(CubeError::MaskShapeMismatch {
                field: "3D",
                expected: format!("{expected:?}"),
                actual: format!("{actual:?}"),
            });
        }
        let combined = match &self.mask {
            Some(existing) => {
                BTensor::from_shape_fn(expected, |idx| existing[idx] || exclude[idx])
            }
            None => exclude.clone(),
        };
        let mut out = self.clone();
        out.mask = Some(combined);
        Ok(out)
    }

    /// Combines an inclusion mask (`true` = keep, e.g. a Keplerian emission mask) of
    /// shape `(n_spec, ny, nx)` with any existing mask.
    ///
    /// # Errors
    /// Returns [`CubeError::MaskShapeMismatch`] if `include.dim() != self.shape()`.
    pub fn with_included_mask_3d(&self, include: &BTensor) -> Result<Self, CubeError> {
        let expected = self.shape();
        let actual = include.dim();
        if actual != expected {
            return Err(CubeError::MaskShapeMismatch {
                field: "3D",
                expected: format!("{expected:?}"),
                actual: format!("{actual:?}"),
            });
        }
        let exclude = include.mapv(|keep| !keep);
        self.with_excluded_mask_3d(&exclude)
    }

    /// Combines a 2D spatial inclusion mask (`true` = keep pixel) of shape `(ny, nx)`
    /// across every channel.
    ///
    /// # Errors
    /// Returns [`CubeError::MaskShapeMismatch`] if `include_2d.dim() != (ny, nx)`.
    pub fn with_spatial_mask(&self, include_2d: &BMatrix) -> Result<Self, CubeError> {
        let shape = self.shape();
        let expected = (shape.1, shape.2);
        let actual = include_2d.dim();
        if actual != expected {
            return Err(CubeError::MaskShapeMismatch {
                field: "2D spatial",
                expected: format!("{expected:?}"),
                actual: format!("{actual:?}"),
            });
        }
        let exclude = BTensor::from_shape_fn(shape, |(_, y, x)| !include_2d[[y, x]]);
        self.with_excluded_mask_3d(&exclude)
    }

    /// Combines a 1D spectral channel inclusion mask (`true` = keep channel) of length `n_spec`
    /// across all spatial pixels.
    ///
    /// # Errors
    /// Returns [`CubeError::MaskShapeMismatch`] if `include_1d.len() != n_spec`.
    pub fn with_channel_mask(&self, include_1d: &BVector) -> Result<Self, CubeError> {
        let shape = self.shape();
        let expected = shape.0;
        let actual = include_1d.len();
        if actual != expected {
            return Err(CubeError::MaskShapeMismatch {
                field: "1D channel",
                expected: format!("{expected}"),
                actual: format!("{actual}"),
            });
        }
        let exclude = BTensor::from_shape_fn(shape, |(k, _, _)| !include_1d[k]);
        self.with_excluded_mask_3d(&exclude)
    }

    /// Excludes all voxels whose value is strictly less than `min_value` (or non-finite),
    /// combining with any existing mask on `self`.
    #[must_use]
    pub fn with_threshold_mask(&self, min_value: f64) -> Self {
        let shape = self.shape();
        let mask =
            BTensor::from_shape_fn(shape, |(k, y, x)| self.is_masked(k, y, x) || self.data[[k, y, x]] < min_value);
        let mut out = self.clone();
        out.mask = Some(mask);
        out
    }

    /// Collapses the spatial axes over all unmasked voxels to extract a 1D [`Spectrum`].
    ///
    /// Channels with zero unmasked spatial pixels receive `NaN` flux and are marked masked.
    ///
    /// # Errors
    /// Returns [`CubeError::MissingBeam`], [`CubeError::InvalidWcs`], or
    /// [`CubeError::UnsupportedFluxConversion`] if [`SpectrumAggregation::IntegratedFlux`]
    /// cannot convert the cube's flux unit to $\mathrm{Jy}$.
    pub fn extract_spectrum(&self, aggregation: SpectrumAggregation) -> Result<Spectrum, CubeError> {
        let (n_spec, ny, nx) = self.shape();
        let mut flux = RVector::zeros(n_spec);
        let mut mask = vec![false; n_spec];
        let mut any_masked = false;

        let out_unit = match aggregation {
            SpectrumAggregation::Sum | SpectrumAggregation::Mean => self.flux_unit,
            SpectrumAggregation::IntegratedFlux { .. } => FluxUnit::Jy,
        };

        let pixel_area = match aggregation {
            SpectrumAggregation::IntegratedFlux { distance_pc }
                if matches!(
                    self.flux_unit,
                    FluxUnit::JyPerBeam
                        | FluxUnit::MilliJyPerBeam
                        | FluxUnit::JyPerSr
                        | FluxUnit::MJyPerSr
                        | FluxUnit::ErgPerSPerCm2PerHzPerSr
                ) =>
            {
                Some(self.spatial_wcs.pixel_area(distance_pc)?)
            }
            _ => None,
        };

        for k in 0..n_spec {
            let mut sum = 0.0;
            let mut count = 0_usize;
            for y in 0..ny {
                for x in 0..nx {
                    if !self.is_masked(k, y, x) {
                        sum += self.data[[k, y, x]];
                        count += 1;
                    }
                }
            }

            if count == 0 {
                flux[k] = f64::NAN;
                mask[k] = true;
                any_masked = true;
                continue;
            }

            flux[k] = match aggregation {
                SpectrumAggregation::Sum => sum,
                SpectrumAggregation::Mean => sum / usize_to_f64(count),
                SpectrumAggregation::IntegratedFlux { .. } => {
                    self.scale_spatial_sum_to_jy(k, sum, pixel_area)?
                }
            };
        }

        let mut spec = Spectrum::new(self.spectral_axis.clone(), flux, out_unit)?;
        if any_masked {
            spec = spec.with_mask(BVector::from_vec(mask))?;
        }
        Ok(spec)
    }

    /// Convolves every channel of a beam-equipped cube to `target_beam`.
    ///
    /// For cubes in `Jy/beam` or `mJy/beam`, scales each channel by
    /// $\Omega_{\mathrm{target}} / \Omega_{k}$ so point-source and integrated fluxes are
    /// conserved in the new beam unit. Surface-brightness units (`K`, `Jy/sr`, `MJy/sr`,
    /// CGS specific intensity, `Jy`) retain scale factor $1$.
    ///
    /// # Errors
    /// Returns [`CubeError::MissingBeam`] if `self.beam()` is `None`,
    /// [`CubeError::InvalidWcs`] if pixels are non-square or `distance_pc` is needed for
    /// `AU` axes, or [`BeamError::UnresolvedDeconvolution`] if any channel beam cannot be
    /// smoothed to `target_beam`.
    pub fn convolve_to_beam(
        &self,
        target_beam: Beam,
        distance_pc: Option<f64>,
    ) -> Result<Self, CubeError> {
        let Some(src_beam_meta) = &self.beam else {
            return Err(CubeError::MissingBeam);
        };
        let pixel_scale = self.square_pixel_scale(distance_pc)?;
        let (n_spec, ny, nx) = self.shape();
        let scale_by_beam_area = matches!(
            self.flux_unit,
            FluxUnit::JyPerBeam | FluxUnit::MilliJyPerBeam
        );

        let mut out_data = RTensor::zeros((n_spec, ny, nx));
        match src_beam_meta {
            FitsBeam::Single(b) => {
                let kernel = b.matching_kernel(target_beam, pixel_scale, None)?;
                let area_factor = if scale_by_beam_area {
                    beam_area_ratio(target_beam, *b)?
                } else {
                    1.0
                };
                for k in 0..n_spec {
                    convolve_channel_into(self, k, &kernel, area_factor, &mut out_data);
                }
            }
            FitsBeam::Table(beams) => {
                for (k, &b) in beams.iter().enumerate() {
                    let kernel = b.matching_kernel(target_beam, pixel_scale, None)?;
                    let area_factor = if scale_by_beam_area {
                        beam_area_ratio(target_beam, b)?
                    } else {
                        1.0
                    };
                    convolve_channel_into(self, k, &kernel, area_factor, &mut out_data);
                }
            }
        }

        Ok(Self {
            data: out_data,
            spectral_axis: self.spectral_axis.clone(),
            spatial_wcs: self.spatial_wcs.clone(),
            flux_unit: self.flux_unit,
            beam: Some(FitsBeam::Single(target_beam)),
            mask: self.mask.clone(),
        })
    }

    /// Solves for the smallest enclosing common beam across all channels and convolves
    /// the cube to that common beam.
    ///
    /// If the cube already has a single beam, returns a clone.
    ///
    /// # Errors
    /// Returns [`CubeError::MissingBeam`] if `self.beam()` is `None`, or propagates errors
    /// from [`FitsBeam::common_beam`] and [`Self::convolve_to_beam`].
    pub fn convolve_to_common_beam(&self, distance_pc: Option<f64>) -> Result<Self, CubeError> {
        let Some(beam_meta) = &self.beam else {
            return Err(CubeError::MissingBeam);
        };
        if matches!(beam_meta, FitsBeam::Single(_)) {
            return Ok(self.clone());
        }
        let common = beam_meta.common_beam()?;
        self.convolve_to_beam(common, distance_pc)
    }

    /// Convolves a raw unconvolved model cube (for example in CGS specific intensity or
    /// $\mathrm{Jy\ pixel}^{-1}$) with `target_beam` and converts voxel values to `output_unit`.
    ///
    /// # Errors
    /// Returns [`CubeError::InvalidWcs`] if pixels are non-square or `distance_pc` is missing
    /// for `AU` axes, [`CubeError::UnsupportedFluxConversion`] if `(self.flux_unit, output_unit)`
    /// is not supported, or [`BeamError`] if `target_beam` cannot form a kernel.
    pub fn convolve_raw_with_beam(
        &self,
        target_beam: Beam,
        distance_pc: Option<f64>,
        output_unit: FluxUnit,
    ) -> Result<Self, CubeError> {
        let pixel_scale = self.square_pixel_scale(distance_pc)?;
        let pixel_area = self.spatial_wcs.pixel_area(distance_pc)?;
        let kernel = target_beam.as_kernel(pixel_scale, None)?;
        let scale = raw_unit_conversion_factor(self.flux_unit, output_unit, target_beam, pixel_area)?;

        let (n_spec, ny, nx) = self.shape();
        let mut out_data = RTensor::zeros((n_spec, ny, nx));
        for k in 0..n_spec {
            convolve_channel_into(self, k, &kernel, scale, &mut out_data);
        }

        Ok(Self {
            data: out_data,
            spectral_axis: self.spectral_axis.clone(),
            spatial_wcs: self.spatial_wcs.clone(),
            flux_unit: output_unit,
            beam: Some(FitsBeam::Single(target_beam)),
            mask: self.mask.clone(),
        })
    }

    /// Convolves every channel of the cube with a tabulated 2D [`Psf`] via 2D FFT convolution.
    ///
    /// Verifies that the cube's square spatial pixel scale matches `psf.pixel_scale()` within
    /// $0.1\%$. Clears any analytical Gaussian [`FitsBeam`] metadata on the returned cube.
    /// When `options.preserve_nan` is `false`, any existing cube mask is cleared because
    /// masked voxels have been interpolated or filled.
    ///
    /// # Errors
    /// Returns [`CubeError::InvalidWcs`] if pixels are non-square, `distance_pc` is missing
    /// for `AU` axes, or the WCS pixel scale does not match `psf.pixel_scale()`, or propagates
    /// [`PsfError`] from [`convolve_fft`].
    pub fn convolve_with_psf(
        &self,
        psf: &Psf,
        distance_pc: Option<f64>,
        options: ConvolveOptions,
    ) -> Result<Self, CubeError> {
        let pixel_scale = self.spatial_wcs.square_pixel_scale(distance_pc)?;
        verify_psf_scale(pixel_scale, psf)?;
        self.convolve_channels_fft(psf.data(), options)
    }

    /// Computes a regularized Fourier PSF matching kernel transforming `source` to `target`
    /// and convolves every channel of the cube with that kernel.
    ///
    /// # Errors
    /// Returns [`CubeError::InvalidWcs`] if pixels are non-square, `distance_pc` is missing
    /// for `AU` axes, or the WCS pixel scale does not match `source`/`target`, or propagates
    /// [`PsfError`] from [`Psf::matching_kernel`] and [`convolve_fft`].
    pub fn match_psf(
        &self,
        source: &Psf,
        target: &Psf,
        distance_pc: Option<f64>,
        matching: MatchingOptions,
        convolve: ConvolveOptions,
    ) -> Result<Self, CubeError> {
        let pixel_scale = self.spatial_wcs.square_pixel_scale(distance_pc)?;
        verify_psf_scale(pixel_scale, source)?;
        verify_psf_scale(pixel_scale, target)?;
        let kernel = source.matching_kernel(target, matching)?;
        self.convolve_channels_fft(&kernel, convolve)
    }

    fn convolve_channels_fft(
        &self,
        kernel: &RMatrix,
        options: ConvolveOptions,
    ) -> Result<Self, CubeError> {
        let (n_spec, ny, nx) = self.shape();
        let mut out_data = RTensor::zeros((n_spec, ny, nx));
        let mut slice = RMatrix::zeros((ny, nx));

        for k in 0..n_spec {
            for y in 0..ny {
                for x in 0..nx {
                    slice[[y, x]] = if self.is_masked(k, y, x) {
                        f64::NAN
                    } else {
                        self.data[[k, y, x]]
                    };
                }
            }
            let convolved = convolve_fft(&slice, kernel, options)?;
            for y in 0..ny {
                for x in 0..nx {
                    out_data[[k, y, x]] = convolved[[y, x]];
                }
            }
        }

        Ok(Self {
            data: out_data,
            spectral_axis: self.spectral_axis.clone(),
            spatial_wcs: self.spatial_wcs.clone(),
            flux_unit: self.flux_unit,
            beam: None,
            mask: if options.preserve_nan {
                self.mask.clone()
            } else {
                None
            },
        })
    }

    fn channel_beam(&self, channel: usize) -> Result<Beam, CubeError> {
        match &self.beam {
            Some(FitsBeam::Single(b)) => Ok(*b),
            Some(FitsBeam::Table(beams)) => Ok(beams[channel]),
            None => Err(CubeError::MissingBeam),
        }
    }

    fn scale_spatial_sum_to_jy(
        &self,
        channel: usize,
        spatial_sum: f64,
        pixel_area: Option<SolidAngle>,
    ) -> Result<f64, CubeError> {
        match self.flux_unit {
            FluxUnit::Jy => Ok(spatial_sum),
            FluxUnit::MilliJy => Ok(spatial_sum * 1e-3),
            FluxUnit::JyPerBeam => {
                let beam = self.channel_beam(channel)?;
                let pix = pixel_area.ok_or(CubeError::InvalidWcs("missing pixel area"))?;
                Ok(beam.jy_per_beam_to_jy_per_pixel(spatial_sum, pix)?)
            }
            FluxUnit::MilliJyPerBeam => {
                let beam = self.channel_beam(channel)?;
                let pix = pixel_area.ok_or(CubeError::InvalidWcs("missing pixel area"))?;
                Ok(beam.jy_per_beam_to_jy_per_pixel(spatial_sum * 1e-3, pix)?)
            }
            FluxUnit::JyPerSr => {
                let pix = pixel_area.ok_or(CubeError::InvalidWcs("missing pixel area"))?;
                Ok(SurfaceBrightness::from_jy_per_sr(spatial_sum).as_jy_per_pixel(pix))
            }
            FluxUnit::MJyPerSr => {
                let pix = pixel_area.ok_or(CubeError::InvalidWcs("missing pixel area"))?;
                Ok(SurfaceBrightness::from_mjy_per_sr(spatial_sum).as_jy_per_pixel(pix))
            }
            FluxUnit::ErgPerSPerCm2PerHzPerSr => {
                let pix = pixel_area.ok_or(CubeError::InvalidWcs("missing pixel area"))?;
                Ok(SurfaceBrightness::from_cgs(spatial_sum).as_jy_per_pixel(pix))
            }
            _ => Err(CubeError::UnsupportedFluxConversion(
                "cannot integrate this flux unit directly to Jy without frequency-dependent conversion",
            )),
        }
    }

    fn square_pixel_scale(&self, distance_pc: Option<f64>) -> Result<Angle, CubeError> {
        self.spatial_wcs.square_pixel_scale(distance_pc)
    }
}

pub(crate) fn verify_psf_scale(wcs_scale: Angle, psf: &Psf) -> Result<(), CubeError> {
    let w = wcs_scale.as_rad();
    let p = psf.pixel_scale().as_rad();
    let max_s = w.max(p);
    if (w - p).abs() / max_s > 1e-3 {
        return Err(CubeError::InvalidWcs(
            "PSF pixel scale does not match spatial WCS pixel scale",
        ));
    }
    Ok(())
}

/// Spatial collapse mode for [`SpectralCube::extract_spectrum`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum SpectrumAggregation {
    /// Sum unmasked voxel values per channel in the cube's native [`FluxUnit`].
    Sum,
    /// Mean of unmasked voxel values per channel in the cube's native [`FluxUnit`].
    Mean,
    /// Spatially integrated flux density in $\mathrm{Jy}$, dividing by pixels-per-beam for
    /// `Jy/beam` (or `mJy/beam`) cubes or multiplying by pixel solid angle for surface-brightness
    /// cubes. Supply `distance_pc` when the cube uses physical `AU` spatial axes.
    IntegratedFlux { distance_pc: Option<f64> },
}

fn beam_area_ratio(target: Beam, source: Beam) -> Result<f64, CubeError> {
    let src_sr = source.area().as_sr();
    if src_sr <= 0.0 {
        return Err(BeamError::ZeroBeamArea.into());
    }
    Ok(target.area().as_sr() / src_sr)
}

fn raw_unit_conversion_factor(
    from: FluxUnit,
    to: FluxUnit,
    beam: Beam,
    pixel_area: SolidAngle,
) -> Result<f64, CubeError> {
    if from == to {
        return Ok(1.0);
    }
    let sb_per_unit = match from {
        FluxUnit::ErgPerSPerCm2PerHzPerSr => SurfaceBrightness::from_cgs(1.0),
        FluxUnit::JyPerSr => SurfaceBrightness::from_jy_per_sr(1.0),
        FluxUnit::MJyPerSr => SurfaceBrightness::from_mjy_per_sr(1.0),
        FluxUnit::Jy => SurfaceBrightness::from_jy_per_pixel(1.0, pixel_area)?,
        FluxUnit::MilliJy => SurfaceBrightness::from_jy_per_pixel(1e-3, pixel_area)?,
        _ => {
            return Err(CubeError::UnsupportedFluxConversion(
                "unsupported source unit for raw beam convolution",
            ));
        }
    };
    let factor = match to {
        FluxUnit::JyPerBeam => sb_per_unit.as_jy_per_beam(beam),
        FluxUnit::MilliJyPerBeam => sb_per_unit.as_jy_per_beam(beam) * 1e3,
        FluxUnit::JyPerSr => sb_per_unit.as_jy_per_sr(),
        FluxUnit::MJyPerSr => sb_per_unit.as_mjy_per_sr(),
        FluxUnit::ErgPerSPerCm2PerHzPerSr => sb_per_unit.as_cgs(),
        FluxUnit::Jy => sb_per_unit.as_jy_per_pixel(pixel_area),
        FluxUnit::MilliJy => sb_per_unit.as_jy_per_pixel(pixel_area) * 1e3,
        _ => {
            return Err(CubeError::UnsupportedFluxConversion(
                "unsupported target unit for raw beam convolution",
            ));
        }
    };
    Ok(factor)
}

fn convolve_channel_into(
    cube: &SpectralCube,
    k: usize,
    kernel: &RMatrix,
    scale: f64,
    out_data: &mut RTensor,
) {
    let (_, ny, nx) = cube.shape();
    let (k_rows, k_cols) = kernel.dim();
    let hy = k_rows / 2;
    let hx = k_cols / 2;

    if k_rows == 1 && k_cols == 1 {
        let w = kernel[[0, 0]] * scale;
        for y in 0..ny {
            for x in 0..nx {
                out_data[[k, y, x]] = if cube.is_masked(k, y, x) {
                    f64::NAN
                } else {
                    cube.data[[k, y, x]] * w
                };
            }
        }
        return;
    }

    for y in 0..ny {
        let row_start = hy.saturating_sub(y);
        let row_end = k_rows.min(ny + hy - y);
        for x in 0..nx {
            if cube.is_masked(k, y, x) {
                out_data[[k, y, x]] = f64::NAN;
                continue;
            }
            let col_start = hx.saturating_sub(x);
            let col_end = k_cols.min(nx + hx - x);

            let mut acc = 0.0;
            let mut w_sum = 0.0;
            for ky in row_start..row_end {
                let sy = y + ky - hy;
                for kx in col_start..col_end {
                    let sx = x + kx - hx;
                    if cube.is_masked(k, sy, sx) {
                        continue;
                    }
                    let kw = kernel[[ky, kx]];
                    acc += kw * cube.data[[k, sy, sx]];
                    w_sum += kw;
                }
            }
            out_data[[k, y, x]] = if w_sum > 0.0 {
                (acc / w_sum) * scale
            } else {
                f64::NAN
            };
        }
    }
}

#[expect(
    clippy::cast_precision_loss,
    reason = "bounded image pixel index or dimension"
)]
pub(crate) const fn usize_to_f64(value: usize) -> f64 {
    value as f64
}

#[cfg(test)]
mod tests {
    use planetes_ext::types::{BMatrix, BTensor, BVector, RTensor, RVector};

    use super::{SpatialWcs, SpectralCube};
    use super::SpectrumAggregation;
    use crate::beam::FitsBeam;
    use crate::beam::{Angle, Beam, SurfaceBrightness};
    use crate::psf::FourierWindow;
    use crate::psf::{ConvolveOptions, MatchingOptions, Psf};
    use crate::spectrum::SpectralAxis;
    use crate::spectrum::{FluxUnit, SpectralUnit};

    #[test]
    fn composes_masks_and_extracts_sum_mean_and_integrated_flux_spectra() {
        let (n_spec, ny, nx) = (3, 4, 4);
        let pix_scale = Angle::from_arcsec(0.05);
        let wcs = SpatialWcs::celestial_sin(150.0, -30.0, pix_scale, nx, ny).unwrap();
        let axis = SpectralAxis::from_centers(
            RVector::from_vec(vec![-1.0, 0.0, 1.0]),
            SpectralUnit::KilometersPerSecond,
        )
        .unwrap();

        let beams = vec![
            Beam::circular(Angle::from_arcsec(0.20)).unwrap(),
            Beam::circular(Angle::from_arcsec(0.25)).unwrap(),
            Beam::circular(Angle::from_arcsec(0.30)).unwrap(),
        ];
        // Uniform 2.0 Jy/beam everywhere.
        let cube = SpectralCube::new(
            RTensor::from_elem((n_spec, ny, nx), 2.0),
            axis,
            wcs,
            FluxUnit::JyPerBeam,
        )
        .unwrap()
        .with_beam(FitsBeam::Table(beams.clone()))
        .unwrap();

        // Spatial mask keeps only the central 2x2 pixels (4 pixels); channel mask drops channel 2.
        let mut spatial = BMatrix::from_elem((ny, nx), false);
        for y in 1..3 {
            for x in 1..3 {
                spatial[[y, x]] = true;
            }
        }
        let channel_mask = BVector::from_vec(vec![true, true, false]);
        let masked = cube
            .with_spatial_mask(&spatial)
            .unwrap()
            .with_channel_mask(&channel_mask)
            .unwrap();

        let sum_spec = masked.extract_spectrum(SpectrumAggregation::Sum).unwrap();
        assert!((sum_spec.flux()[0] - 8.0).abs() < 1e-12);
        assert!((sum_spec.flux()[1] - 8.0).abs() < 1e-12);
        assert!(sum_spec.is_masked(2));

        let mean_spec = masked.extract_spectrum(SpectrumAggregation::Mean).unwrap();
        assert!((mean_spec.flux()[0] - 2.0).abs() < 1e-12);

        let jy_spec = masked
            .extract_spectrum(SpectrumAggregation::IntegratedFlux { distance_pc: None })
            .unwrap();
        assert_eq!(jy_spec.flux_unit(), FluxUnit::Jy);
        let pix_area = cube.spatial_wcs().pixel_area(None).unwrap();
        for (k, beam) in beams.iter().enumerate().take(2) {
            let expected_jy = 8.0 / beam.pixels_per_beam(pix_area);
            assert!((jy_spec.flux()[k] - expected_jy).abs() < 1e-12);
        }
        assert!(jy_spec.is_masked(2));

        // 3D inclusion mask (Keplerian-style) + threshold mask composition.
        let mut kep_include = BTensor::from_elem((n_spec, ny, nx), false);
        kep_include[[1, 1, 1]] = true;
        let kep_cube = cube
            .with_included_mask_3d(&kep_include)
            .unwrap()
            .with_threshold_mask(1.0);
        let kep_spec = kep_cube.extract_spectrum(SpectrumAggregation::Sum).unwrap();
        assert!(kep_spec.is_masked(0));
        assert!((kep_spec.flux()[1] - 2.0).abs() < 1e-12);
        assert!(kep_spec.is_masked(2));
    }

    #[test]
    fn convolves_varying_beams_to_common_beam_preserving_flux_in_jy_per_beam_and_kelvin() {
        let (n_spec, ny, nx) = (3, 41, 41);
        let pix_scale = Angle::from_arcsec(0.05);
        let wcs = SpatialWcs::celestial_sin(160.0, -35.0, pix_scale, nx, ny).unwrap();
        let axis = SpectralAxis::from_centers(
            RVector::from_vec(vec![230.537e9, 230.538e9, 230.539e9]),
            SpectralUnit::Hz,
        )
        .unwrap();

        let beams = vec![
            Beam::new(Angle::from_arcsec(0.22), Angle::from_arcsec(0.16), Angle::from_deg(15.0))
                .unwrap(),
            Beam::new(Angle::from_arcsec(0.24), Angle::from_arcsec(0.15), Angle::from_deg(45.0))
                .unwrap(),
            Beam::new(Angle::from_arcsec(0.20), Angle::from_arcsec(0.18), Angle::from_deg(-20.0))
                .unwrap(),
        ];

        // Place an unresolved 1.0 Jy point source at the center of each channel in Jy/beam.
        let pix_area = wcs.pixel_area(None).unwrap();
        let mut data = RTensor::zeros((n_spec, ny, nx));
        for (k, &b) in beams.iter().enumerate() {
            let kern = b.as_kernel(pix_scale, Some((ny, nx))).unwrap();
            let ppb = b.pixels_per_beam(pix_area);
            for y in 0..ny {
                for x in 0..nx {
                    data[[k, y, x]] = kern[[y, x]] * ppb;
                }
            }
        }

        let jy_cube = SpectralCube::new(data, axis.clone(), wcs.clone(), FluxUnit::JyPerBeam)
            .unwrap()
            .with_beam(FitsBeam::Table(beams.clone()))
            .unwrap();
        let matched = jy_cube.convolve_to_common_beam(None).unwrap();
        assert!(matches!(matched.beam(), Some(FitsBeam::Single(_))));

        // Integrated flux in Jy must stay 1.0 Jy in every channel after common-beam matching.
        let int_spec = matched
            .extract_spectrum(SpectrumAggregation::IntegratedFlux { distance_pc: None })
            .unwrap();
        for k in 0..n_spec {
            assert!((int_spec.flux()[k] - 1.0).abs() < 1e-3);
        }

        // Smoothing to a well-sampled larger target beam preserves both integrated flux and peak Jy/beam.
        let target_large = Beam::circular(Angle::from_arcsec(0.40)).unwrap();
        let smoothed = jy_cube.convolve_to_beam(target_large, None).unwrap();
        let smoothed_spec = smoothed
            .extract_spectrum(SpectrumAggregation::IntegratedFlux { distance_pc: None })
            .unwrap();
        for k in 0..n_spec {
            assert!((smoothed_spec.flux()[k] - 1.0).abs() < 1e-3);
            assert!((smoothed.data()[[k, ny / 2, nx / 2]] - 1.0).abs() < 1e-2);
        }

        // Uniform Kelvin cube retains exact temperature under beam convolution (scale factor = 1).
        let k_cube = SpectralCube::new(
            RTensor::from_elem((n_spec, 15, 15), 25.0),
            axis,
            SpatialWcs::celestial_sin(160.0, -35.0, pix_scale, 15, 15).unwrap(),
            FluxUnit::Kelvin,
        )
        .unwrap()
        .with_beam(FitsBeam::Table(beams))
        .unwrap();
        let k_matched = k_cube.convolve_to_common_beam(None).unwrap();
        assert!((k_matched.data()[[1, 7, 7]] - 25.0).abs() < 1e-10);
    }

    #[test]
    fn convolves_raw_cgs_au_model_cube_to_jy_per_beam_preserving_total_flux() {
        let (n_spec, ny, nx) = (2, 31, 31);
        let distance_pc = 100.0;
        // 5 AU per pixel at 100 pc -> 0.05 arcsec per pixel.
        let wcs = SpatialWcs::physical_au(-75.0, -75.0, 5.0, 5.0).unwrap();
        let axis = SpectralAxis::from_centers(
            RVector::from_vec(vec![230.538e9, 230.539e9]),
            SpectralUnit::Hz,
        )
        .unwrap();

        // Compact uniform emitting source in the central 5x5 pixels at 1e-13 cgs.
        let cgs_val = 1.0e-13;
        let mut raw = RTensor::zeros((n_spec, ny, nx));
        for k in 0..n_spec {
            for y in 13..18 {
                for x in 13..18 {
                    raw[[k, y, x]] = cgs_val;
                }
            }
        }
        let raw_cube =
            SpectralCube::new(raw, axis, wcs, FluxUnit::ErgPerSPerCm2PerHzPerSr).unwrap();

        let raw_flux = raw_cube
            .extract_spectrum(SpectrumAggregation::IntegratedFlux {
                distance_pc: Some(distance_pc),
            })
            .unwrap();
        let pix_area = raw_cube.spatial_wcs().pixel_area(Some(distance_pc)).unwrap();
        let expected_jy = 25.0 * SurfaceBrightness::from_cgs(cgs_val).as_jy_per_pixel(pix_area);
        assert!((raw_flux.flux()[0] - expected_jy).abs() / expected_jy < 1e-12);

        let beam = Beam::new(
            Angle::from_arcsec(0.25),
            Angle::from_arcsec(0.18),
            Angle::from_deg(30.0),
        )
        .unwrap();
        let obs_cube = raw_cube
            .convolve_raw_with_beam(beam, Some(distance_pc), FluxUnit::JyPerBeam)
            .unwrap();
        assert_eq!(obs_cube.flux_unit(), FluxUnit::JyPerBeam);
        assert_eq!(obs_cube.beam(), Some(&FitsBeam::Single(beam)));

        let obs_flux = obs_cube
            .extract_spectrum(SpectrumAggregation::IntegratedFlux {
                distance_pc: Some(distance_pc),
            })
            .unwrap();
        assert!((obs_flux.flux()[0] - expected_jy).abs() / expected_jy < 1e-3);
    }

    #[test]
    fn convolves_and_matches_spectral_cube_with_tabulated_psfs() {
        let (n_spec, ny, nx) = (2, 41, 41);
        let scale = Angle::from_arcsec(0.02);
        let wcs = SpatialWcs::celestial_sin(160.0, -35.0, scale, nx, ny).unwrap();
        let axis = SpectralAxis::from_centers(
            RVector::from_vec(vec![1.65, 2.15]),
            SpectralUnit::Micrometer,
        )
        .unwrap();

        let src_beam = Beam::circular(Angle::from_arcsec(0.08)).unwrap();
        let tgt_beam = Beam::circular(Angle::from_arcsec(0.16)).unwrap();
        let src_psf = Psf::from_beam(src_beam, scale, Some((31, 31))).unwrap();
        let tgt_psf = Psf::from_beam(tgt_beam, scale, Some((31, 31))).unwrap();

        // Point source in channel 0 (flux 1.0) and channel 1 (flux 2.5).
        let mut raw = RTensor::zeros((n_spec, ny, nx));
        raw[[0, 20, 20]] = 1.0;
        raw[[1, 20, 20]] = 2.5;
        let cube = SpectralCube::new(raw, axis, wcs, FluxUnit::Jy).unwrap();

        let conv = cube
            .convolve_with_psf(&src_psf, None, ConvolveOptions::default())
            .unwrap();
        assert!(conv.beam().is_none());

        let matched = conv
            .match_psf(
                &src_psf,
                &tgt_psf,
                None,
                MatchingOptions {
                    window: FourierWindow::SplitCosineBell {
                        alpha: 0.3,
                        beta: 0.35,
                    },
                    wiener: Some(1e-5),
                    normalize: true,
                },
                ConvolveOptions::default(),
            )
            .unwrap();

        let direct_tgt = cube
            .convolve_with_psf(&tgt_psf, None, ConvolveOptions::default())
            .unwrap();

        for k in 0..n_spec {
            let l1: f64 = (0..ny)
                .flat_map(|y| (0..nx).map(move |x| (y, x)))
                .map(|(y, x)| (matched.data()[[k, y, x]] - direct_tgt.data()[[k, y, x]]).abs())
                .sum();
            let total: f64 = (0..ny)
                .flat_map(|y| (0..nx).map(move |x| (y, x)))
                .map(|(y, x)| matched.data()[[k, y, x]])
                .sum();
            let expected_total = if k == 0 { 1.0 } else { 2.5 };
            assert!(
                (total - expected_total).abs() < 1e-2,
                "channel {k} flux mismatch: {total} vs {expected_total}"
            );
            assert!(l1 / expected_total < 2e-2, "channel {k} L1 mismatch: {l1}");
        }

        // Pixel-scale mismatch is rejected.
        let wrong_psf = Psf::from_beam(src_beam, Angle::from_arcsec(0.05), Some((15, 15))).unwrap();
        assert!(matches!(
            cube.convolve_with_psf(&wrong_psf, None, ConvolveOptions::default()),
            Err(super::CubeError::InvalidWcs(_))
        ));
    }
}
