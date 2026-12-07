//! Three-dimensional spectral cubes, FITS cube I/O, cutouts, masking, beam matching,
//! and moment maps.

mod fits;

use std::ops::Range;

use fitsio::errors::Error as FitsioError;
use planetes_ext::types::RTensor;
use thiserror::Error;

use crate::beam::BeamError;
use crate::beam::FitsBeam;
use crate::beam::{Angle, SolidAngle};
use crate::spectrum::SpectralAxis;
use crate::spectrum::SpectralCoord;
use crate::spectrum::{DopplerConvention, FluxUnit, SpectralUnit, SpectrumError};

/// Errors returned when constructing or operating on a [`SpectralCube`].
#[derive(Debug, Error, PartialEq)]
pub enum CubeError {
    #[error("cube data cannot have any zero-length axis")]
    EmptyCube,

    #[error("mask length ({actual}) does not match cube voxel count ({expected})")]
    MaskLengthMismatch { expected: usize, actual: usize },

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

    #[error(transparent)]
    Beam(#[from] BeamError),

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
    mask: Option<Vec<bool>>,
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

    /// Attaches a flattened 3D boolean mask in `(n_spec, ny, nx)` row-major order
    /// (`true` = masked / excluded voxel).
    ///
    /// # Errors
    /// Returns [`CubeError::MaskLengthMismatch`] if `mask.len() != n_spec * ny * nx`.
    pub fn with_mask(mut self, mask: Vec<bool>) -> Result<Self, CubeError> {
        let expected = self.data.len();
        if mask.len() != expected {
            return Err(CubeError::MaskLengthMismatch {
                expected,
                actual: mask.len(),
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

    /// Optional flattened `(n_spec, ny, nx)` mask (`true` = masked / excluded).
    #[must_use]
    pub fn mask(&self) -> Option<&[bool]> {
        self.mask.as_deref()
    }

    /// Returns whether voxel `(k, y, x)` is excluded (explicitly masked or non-finite).
    #[must_use]
    pub fn is_masked(&self, k: usize, y: usize, x: usize) -> bool {
        let (_, ny, nx) = self.shape();
        let explicit = self.mask.as_ref().is_some_and(|m| m[(k * ny + y) * nx + x]);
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
            let mut out = Vec::with_capacity(n_spec * rows * cols);
            for k in 0..n_spec {
                for dy in 0..rows {
                    let y = y_range.start + dy;
                    let row_base = (k * ny + y) * nx;
                    out.extend_from_slice(&m[(row_base + x_range.start)..(row_base + x_range.end)]);
                }
            }
            out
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

        let values = planetes_ext::types::RVector::from_shape_fn(new_n, |i| {
            self.spectral_axis.values()[indices[i]]
        });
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

        let mask = self.mask.as_ref().map(|m| {
            let plane = ny * nx;
            let mut out = Vec::with_capacity(new_n * plane);
            for &k in &indices {
                let start = k * plane;
                out.extend_from_slice(&m[start..(start + plane)]);
            }
            out
        });

        Ok(Self {
            data,
            spectral_axis,
            spatial_wcs: self.spatial_wcs.clone(),
            flux_unit: self.flux_unit,
            beam,
            mask,
        })
    }
}

#[expect(
    clippy::cast_precision_loss,
    reason = "bounded image pixel index or dimension"
)]
pub(crate) const fn usize_to_f64(value: usize) -> f64 {
    value as f64
}
