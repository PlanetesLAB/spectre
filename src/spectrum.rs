//! One-dimensional spectra, spectral axes, Doppler conversions, resampling, smoothing,
//! and line measurements.

use codata::SPEED_OF_LIGHT_IN_VACUUM;
use planetes_ext::types::RVector;
use thiserror::Error;

use crate::constants::SIGMA_TO_FWHM;

/// Errors returned when constructing or operating on a [`Spectrum`] or [`SpectralAxis`].
#[derive(Debug, Error, PartialEq)]
pub enum SpectrumError {
    #[error("spectrum cannot be empty")]
    EmptySpectrum,

    #[error("{field} length ({actual}) does not match spectral axis length ({expected})")]
    LengthMismatch {
        field: &'static str,
        expected: usize,
        actual: usize,
    },

    #[error("spectral axis must be strictly monotonic and finite")]
    NonMonotonicAxis,

    #[error("invalid spectral value: {0}")]
    InvalidSpectralValue(&'static str),

    #[error("velocity conversion requires a rest spectral value and Doppler convention")]
    MissingRestValue,

    #[error("spectral uncertainties must be finite and nonnegative")]
    InvalidUncertainty,

    #[error("bin edges must have length {expected}, got {actual}")]
    InvalidBinEdges { expected: usize, actual: usize },

    #[error("cannot infer bin edges from a single-channel spectral axis")]
    SingleChannelEdges,

    #[error("spectral slab [{low}, {high}] contains no channels")]
    EmptySlab { low: f64, high: f64 },

    #[error("incompatible units: {0}")]
    UnitMismatch(&'static str),

    #[error("invalid line-spread function: {0}")]
    InvalidLsf(&'static str),

    #[error("insufficient unmasked channels: {0}")]
    InsufficientChannels(&'static str),
}

/// Physical unit of a one-dimensional spectral axis.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SpectralUnit {
    /// Frequency in $\mathrm{Hz}$.
    Hz,
    /// Frequency in $\mathrm{kHz}$.
    KHz,
    /// Frequency in $\mathrm{MHz}$.
    MHz,
    /// Frequency in $\mathrm{GHz}$.
    GHz,
    /// Vacuum wavelength in $\mathrm{m}$.
    Meter,
    /// Vacuum wavelength in $\mathrm{mm}$.
    Millimeter,
    /// Vacuum wavelength in $\mu\mathrm{m}$.
    Micrometer,
    /// Vacuum wavelength in $\mathrm{nm}$.
    Nanometer,
    /// Vacuum wavelength in $\mathrm{\AA}$.
    Angstrom,
    /// Vacuum wavenumber in $\mathrm{cm}^{-1}$.
    InvCm,
    /// Line-of-sight velocity in $\mathrm{m\ s}^{-1}$.
    MetersPerSecond,
    /// Line-of-sight velocity in $\mathrm{km\ s}^{-1}$.
    KilometersPerSecond,
}

impl SpectralUnit {
    /// Returns whether this unit is a frequency unit.
    #[must_use]
    pub const fn is_frequency(self) -> bool {
        matches!(self, Self::Hz | Self::KHz | Self::MHz | Self::GHz)
    }

    /// Returns whether this unit is a wavelength unit.
    #[must_use]
    pub const fn is_wavelength(self) -> bool {
        matches!(
            self,
            Self::Meter | Self::Millimeter | Self::Micrometer | Self::Nanometer | Self::Angstrom
        )
    }

    /// Returns whether this unit is a wavenumber unit.
    #[must_use]
    pub const fn is_wavenumber(self) -> bool {
        matches!(self, Self::InvCm)
    }

    /// Returns whether this unit is a velocity unit.
    #[must_use]
    pub const fn is_velocity(self) -> bool {
        matches!(self, Self::MetersPerSecond | Self::KilometersPerSecond)
    }

    /// Converts a positive non-velocity coordinate value in `self` to frequency in $\mathrm{Hz}$.
    fn to_hz_direct(self, value: f64) -> Result<f64, SpectrumError> {
        if !value.is_finite() || value <= 0.0 {
            return Err(SpectrumError::InvalidSpectralValue(
                "frequency, wavelength, and wavenumber values must be positive and finite",
            ));
        }
        let hz = match self {
            Self::Hz => value,
            Self::KHz => value * 1e3,
            Self::MHz => value * 1e6,
            Self::GHz => value * 1e9,
            Self::Meter => SPEED_OF_LIGHT_IN_VACUUM / value,
            Self::Millimeter => SPEED_OF_LIGHT_IN_VACUUM / (value * 1e-3),
            Self::Micrometer => SPEED_OF_LIGHT_IN_VACUUM / (value * 1e-6),
            Self::Nanometer => SPEED_OF_LIGHT_IN_VACUUM / (value * 1e-9),
            Self::Angstrom => SPEED_OF_LIGHT_IN_VACUUM / (value * 1e-10),
            Self::InvCm => value * (SPEED_OF_LIGHT_IN_VACUUM * 100.0),
            Self::MetersPerSecond | Self::KilometersPerSecond => {
                return Err(SpectrumError::MissingRestValue);
            }
        };
        Ok(hz)
    }

    /// Converts a positive frequency in $\mathrm{Hz}$ to a non-velocity value in `self`.
    fn value_from_hz(self, freq_hz: f64) -> Result<f64, SpectrumError> {
        if !freq_hz.is_finite() || freq_hz <= 0.0 {
            return Err(SpectrumError::InvalidSpectralValue(
                "frequency must be positive and finite",
            ));
        }
        let value = match self {
            Self::Hz => freq_hz,
            Self::KHz => freq_hz * 1e-3,
            Self::MHz => freq_hz * 1e-6,
            Self::GHz => freq_hz * 1e-9,
            Self::Meter => SPEED_OF_LIGHT_IN_VACUUM / freq_hz,
            Self::Millimeter => (SPEED_OF_LIGHT_IN_VACUUM / freq_hz) * 1e3,
            Self::Micrometer => (SPEED_OF_LIGHT_IN_VACUUM / freq_hz) * 1e6,
            Self::Nanometer => (SPEED_OF_LIGHT_IN_VACUUM / freq_hz) * 1e9,
            Self::Angstrom => (SPEED_OF_LIGHT_IN_VACUUM / freq_hz) * 1e10,
            Self::InvCm => freq_hz / (SPEED_OF_LIGHT_IN_VACUUM * 100.0),
            Self::MetersPerSecond | Self::KilometersPerSecond => {
                return Err(SpectrumError::MissingRestValue);
            }
        };
        Ok(value)
    }

    fn velocity_to_mps(self, value: f64) -> Result<f64, SpectrumError> {
        if !value.is_finite() {
            return Err(SpectrumError::InvalidSpectralValue(
                "velocity values must be finite",
            ));
        }
        match self {
            Self::MetersPerSecond => Ok(value),
            Self::KilometersPerSecond => Ok(value * 1e3),
            _ => Err(SpectrumError::InvalidSpectralValue(
                "expected velocity unit",
            )),
        }
    }

    fn velocity_from_mps(self, vel_mps: f64) -> Result<f64, SpectrumError> {
        match self {
            Self::MetersPerSecond => Ok(vel_mps),
            Self::KilometersPerSecond => Ok(vel_mps * 1e-3),
            _ => Err(SpectrumError::InvalidSpectralValue(
                "expected velocity unit",
            )),
        }
    }
}

/// Doppler convention relating observed frequency $\nu$ (or wavelength $\lambda$)
/// to line-of-sight velocity $v$ relative to a rest value $\nu_{0}$.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DopplerConvention {
    /// Radio convention: $v = c (\nu_{0} - \nu) / \nu_{0}$ and $\nu = \nu_{0} (1 - v / c)$.
    Radio,
    /// Optical convention: $v = c (\nu_{0} - \nu) / \nu = c (\lambda - \lambda_{0}) / \lambda_{0}$
    /// and $\nu = \nu_{0} / (1 + v / c)$.
    Optical,
    /// Relativistic convention: $v = c (\nu_{0}^{2} - \nu^{2}) / (\nu_{0}^{2} + \nu^{2})$ and
    /// $\nu = \nu_{0} \sqrt{(1 - v / c) / (1 + v / c)}$.
    Relativistic,
}

impl DopplerConvention {
    /// Converts a frequency `freq_hz` ($\mathrm{Hz}$) to velocity in $\mathrm{m\ s}^{-1}$
    /// relative to `rest_freq_hz` ($\mathrm{Hz}$).
    ///
    /// # Errors
    /// Returns [`SpectrumError::InvalidSpectralValue`] if either frequency is non-positive
    /// or non-finite.
    pub fn freq_to_velocity_mps(
        self,
        freq_hz: f64,
        rest_freq_hz: f64,
    ) -> Result<f64, SpectrumError> {
        if !freq_hz.is_finite()
            || freq_hz <= 0.0
            || !rest_freq_hz.is_finite()
            || rest_freq_hz <= 0.0
        {
            return Err(SpectrumError::InvalidSpectralValue(
                "frequencies must be positive and finite",
            ));
        }
        let vel = match self {
            Self::Radio => SPEED_OF_LIGHT_IN_VACUUM * (rest_freq_hz - freq_hz) / rest_freq_hz,
            Self::Optical => SPEED_OF_LIGHT_IN_VACUUM * (rest_freq_hz - freq_hz) / freq_hz,
            Self::Relativistic => {
                let diff = rest_freq_hz - freq_hz;
                let sum = rest_freq_hz + freq_hz;
                SPEED_OF_LIGHT_IN_VACUUM * (diff * sum)
                    / (rest_freq_hz * rest_freq_hz + freq_hz * freq_hz)
            }
        };
        Ok(vel)
    }

    /// Converts a velocity `vel_mps` ($\mathrm{m\ s}^{-1}$) to frequency in $\mathrm{Hz}$
    /// relative to `rest_freq_hz` ($\mathrm{Hz}$).
    ///
    /// # Errors
    /// Returns [`SpectrumError::InvalidSpectralValue`] if `rest_freq_hz` is non-positive or
    /// non-finite, or if `vel_mps` lies outside the domain of the convention ($v \ge c$ for
    /// radio, $v \le -c$ for optical, $|v| \ge c$ for relativistic).
    pub fn velocity_mps_to_freq(
        self,
        vel_mps: f64,
        rest_freq_hz: f64,
    ) -> Result<f64, SpectrumError> {
        if !rest_freq_hz.is_finite() || rest_freq_hz <= 0.0 || !vel_mps.is_finite() {
            return Err(SpectrumError::InvalidSpectralValue(
                "rest frequency must be positive and velocity must be finite",
            ));
        }
        let beta = vel_mps / SPEED_OF_LIGHT_IN_VACUUM;
        let freq = match self {
            Self::Radio => {
                if beta >= 1.0 {
                    return Err(SpectrumError::InvalidSpectralValue(
                        "radio velocity must be strictly less than c",
                    ));
                }
                rest_freq_hz * (1.0 - beta)
            }
            Self::Optical => {
                if beta <= -1.0 {
                    return Err(SpectrumError::InvalidSpectralValue(
                        "optical velocity must be strictly greater than -c",
                    ));
                }
                rest_freq_hz / (1.0 + beta)
            }
            Self::Relativistic => {
                if beta.abs() >= 1.0 {
                    return Err(SpectrumError::InvalidSpectralValue(
                        "relativistic velocity magnitude must be strictly less than c",
                    ));
                }
                rest_freq_hz * ((1.0 - beta) / (1.0 + beta)).sqrt()
            }
        };
        Ok(freq)
    }
}

/// Scalar spectral coordinate paired with its [`SpectralUnit`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SpectralCoord {
    value: f64,
    unit: SpectralUnit,
}

impl SpectralCoord {
    /// Constructs a validated spectral coordinate.
    ///
    /// # Errors
    /// Returns [`SpectrumError::InvalidSpectralValue`] if `value` is non-finite, or if
    /// `value <= 0.0` for non-velocity units.
    pub fn new(value: f64, unit: SpectralUnit) -> Result<Self, SpectrumError> {
        if !value.is_finite() {
            return Err(SpectrumError::InvalidSpectralValue(
                "spectral coordinate must be finite",
            ));
        }
        if !unit.is_velocity() && value <= 0.0 {
            return Err(SpectrumError::InvalidSpectralValue(
                "frequency, wavelength, and wavenumber values must be positive",
            ));
        }
        Ok(Self { value, unit })
    }

    /// Constructs a coordinate in $\mathrm{Hz}$.
    ///
    /// # Errors
    /// Returns [`SpectrumError::InvalidSpectralValue`] if `value` is non-positive or non-finite.
    pub fn from_hz(value: f64) -> Result<Self, SpectrumError> {
        Self::new(value, SpectralUnit::Hz)
    }

    /// Constructs a coordinate in $\mathrm{MHz}$.
    ///
    /// # Errors
    /// Returns [`SpectrumError::InvalidSpectralValue`] if `value` is non-positive or non-finite.
    pub fn from_mhz(value: f64) -> Result<Self, SpectrumError> {
        Self::new(value, SpectralUnit::MHz)
    }

    /// Constructs a coordinate in $\mathrm{GHz}$.
    ///
    /// # Errors
    /// Returns [`SpectrumError::InvalidSpectralValue`] if `value` is non-positive or non-finite.
    pub fn from_ghz(value: f64) -> Result<Self, SpectrumError> {
        Self::new(value, SpectralUnit::GHz)
    }

    /// Constructs a coordinate in $\mu\mathrm{m}$.
    ///
    /// # Errors
    /// Returns [`SpectrumError::InvalidSpectralValue`] if `value` is non-positive or non-finite.
    pub fn from_um(value: f64) -> Result<Self, SpectrumError> {
        Self::new(value, SpectralUnit::Micrometer)
    }

    /// Constructs a coordinate in $\mathrm{\AA}$.
    ///
    /// # Errors
    /// Returns [`SpectrumError::InvalidSpectralValue`] if `value` is non-positive or non-finite.
    pub fn from_angstrom(value: f64) -> Result<Self, SpectrumError> {
        Self::new(value, SpectralUnit::Angstrom)
    }

    /// Constructs a coordinate in $\mathrm{cm}^{-1}$.
    ///
    /// # Errors
    /// Returns [`SpectrumError::InvalidSpectralValue`] if `value` is non-positive or non-finite.
    pub fn from_inv_cm(value: f64) -> Result<Self, SpectrumError> {
        Self::new(value, SpectralUnit::InvCm)
    }

    /// Constructs a velocity coordinate in $\mathrm{m\ s}^{-1}$.
    ///
    /// # Errors
    /// Returns [`SpectrumError::InvalidSpectralValue`] if `value` is non-finite.
    pub fn from_mps(value: f64) -> Result<Self, SpectrumError> {
        Self::new(value, SpectralUnit::MetersPerSecond)
    }

    /// Constructs a velocity coordinate in $\mathrm{km\ s}^{-1}$.
    ///
    /// # Errors
    /// Returns [`SpectrumError::InvalidSpectralValue`] if `value` is non-finite.
    pub fn from_kms(value: f64) -> Result<Self, SpectrumError> {
        Self::new(value, SpectralUnit::KilometersPerSecond)
    }

    /// Numeric coordinate value in [`Self::unit`].
    #[must_use]
    pub const fn value(self) -> f64 {
        self.value
    }

    /// Unit of this coordinate.
    #[must_use]
    pub const fn unit(self) -> SpectralUnit {
        self.unit
    }

    /// Converts this coordinate to frequency in $\mathrm{Hz}$.
    ///
    /// `rest` and `doppler` are required only when `self.unit` is a velocity unit.
    ///
    /// # Errors
    /// Returns [`SpectrumError::MissingRestValue`] or [`SpectrumError::InvalidSpectralValue`]
    /// if a velocity conversion lacks a rest value or falls outside the convention domain.
    pub fn to_hz(
        self,
        rest: Option<Self>,
        doppler: Option<DopplerConvention>,
    ) -> Result<f64, SpectrumError> {
        if self.unit.is_velocity() {
            let (Some(rest_coord), Some(conv)) = (rest, doppler) else {
                return Err(SpectrumError::MissingRestValue);
            };
            let rest_hz = rest_coord.rest_to_hz()?;
            let vel_mps = self.unit.velocity_to_mps(self.value)?;
            conv.velocity_mps_to_freq(vel_mps, rest_hz)
        } else {
            self.unit.to_hz_direct(self.value)
        }
    }

    /// Converts this coordinate to `target` unit.
    ///
    /// # Errors
    /// Returns [`SpectrumError`] if a velocity conversion lacks `rest` / `doppler` or falls
    /// outside the Doppler domain.
    pub fn to_unit(
        self,
        target: SpectralUnit,
        rest: Option<Self>,
        doppler: Option<DopplerConvention>,
    ) -> Result<Self, SpectrumError> {
        let converted = convert_scalar(self.value, self.unit, target, rest, doppler)?;
        Self::new(converted, target)
    }

    fn rest_to_hz(self) -> Result<f64, SpectrumError> {
        if self.unit.is_velocity() {
            return Err(SpectrumError::InvalidSpectralValue(
                "rest spectral value cannot be a velocity",
            ));
        }
        self.unit.to_hz_direct(self.value)
    }
}

/// Strictly monotonic one-dimensional spectral axis with explicit units and optional bin edges.
#[derive(Clone, Debug, PartialEq)]
pub struct SpectralAxis {
    values: RVector,
    unit: SpectralUnit,
    edges: Option<RVector>,
    rest: Option<SpectralCoord>,
    doppler: Option<DopplerConvention>,
}

impl SpectralAxis {
    /// Constructs a spectral axis from bin-center coordinates.
    ///
    /// # Errors
    /// Returns [`SpectrumError::EmptySpectrum`], [`SpectrumError::NonMonotonicAxis`], or
    /// [`SpectrumError::InvalidSpectralValue`] if `values` is empty, non-monotonic, non-finite,
    /// or non-positive for frequency/wavelength/wavenumber units.
    pub fn from_centers(values: RVector, unit: SpectralUnit) -> Result<Self, SpectrumError> {
        validate_axis_slice(values.as_slice().unwrap_or(&[]), unit)?;
        Ok(Self {
            values,
            unit,
            edges: None,
            rest: None,
            doppler: None,
        })
    }

    /// Constructs a spectral axis from explicit bin edges of length $N + 1$ ($N \ge 1$).
    ///
    /// Bin centers are set to the midpoints $(e_{i} + e_{i+1}) / 2$.
    ///
    /// # Errors
    /// Returns [`SpectrumError::InvalidBinEdges`] if `edges.len() < 2`, or
    /// [`SpectrumError::NonMonotonicAxis`] / [`SpectrumError::InvalidSpectralValue`] if the
    /// edges are not strictly monotonic and valid for `unit`.
    pub fn from_edges(edges: RVector, unit: SpectralUnit) -> Result<Self, SpectrumError> {
        if edges.len() < 2 {
            return Err(SpectrumError::InvalidBinEdges {
                expected: 2,
                actual: edges.len(),
            });
        }
        validate_axis_slice(edges.as_slice().unwrap_or(&[]), unit)?;
        let n = edges.len() - 1;
        let centers = RVector::from_shape_fn(n, |i| edges[i].midpoint(edges[i + 1]));
        Ok(Self {
            values: centers,
            unit,
            edges: Some(edges),
            rest: None,
            doppler: None,
        })
    }

    /// Attaches a rest spectral value and [`DopplerConvention`] for velocity conversions.
    ///
    /// # Errors
    /// Returns [`SpectrumError::InvalidSpectralValue`] if `rest` is a velocity coordinate.
    pub fn with_rest(
        mut self,
        rest: SpectralCoord,
        doppler: DopplerConvention,
    ) -> Result<Self, SpectrumError> {
        let _ = rest.rest_to_hz()?;
        self.rest = Some(rest);
        self.doppler = Some(doppler);
        Ok(self)
    }

    /// Bin-center coordinates in [`Self::unit`].
    #[must_use]
    pub const fn values(&self) -> &RVector {
        &self.values
    }

    /// Spectral unit of the axis.
    #[must_use]
    pub const fn unit(&self) -> SpectralUnit {
        self.unit
    }

    /// Rest spectral value attached to this axis, if any.
    #[must_use]
    pub const fn rest(&self) -> Option<SpectralCoord> {
        self.rest
    }

    /// Doppler convention attached to this axis, if any.
    #[must_use]
    pub const fn doppler(&self) -> Option<DopplerConvention> {
        self.doppler
    }

    /// Number of spectral channels.
    #[must_use]
    pub fn len(&self) -> usize {
        self.values.len()
    }

    /// Returns whether the axis has zero channels (always `false` for validated axes).
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.values.is_empty()
    }

    /// Returns whether the spectral axis is ascending (single-channel axes return `true`).
    #[must_use]
    pub fn is_ascending(&self) -> bool {
        self.values.len() < 2 || self.values[1] > self.values[0]
    }

    /// Returns the $N + 1$ bin edges in [`Self::unit`].
    ///
    /// If explicit edges were supplied via [`Self::from_edges`], returns a clone of those
    /// edges. Otherwise computes interior edges as midpoints of adjacent centers and
    /// extrapolates the outer two edges linearly.
    ///
    /// # Errors
    /// Returns [`SpectrumError::SingleChannelEdges`] if the axis has only one channel and
    /// no explicit edges were stored.
    pub fn bin_edges(&self) -> Result<RVector, SpectrumError> {
        if let Some(edges) = &self.edges {
            return Ok(edges.clone());
        }
        let n = self.values.len();
        if n < 2 {
            return Err(SpectrumError::SingleChannelEdges);
        }
        let mut edges = RVector::zeros(n + 1);
        edges[0] = self.values[0] - 0.5 * (self.values[1] - self.values[0]);
        for i in 1..n {
            edges[i] = self.values[i - 1].midpoint(self.values[i]);
        }
        edges[n] = self.values[n - 1] + 0.5 * (self.values[n - 1] - self.values[n - 2]);
        Ok(edges)
    }

    /// Returns the positive width $|e_{i+1} - e_{i}|$ of every spectral channel in [`Self::unit`].
    ///
    /// # Errors
    /// Returns [`SpectrumError::SingleChannelEdges`] if bin edges cannot be inferred.
    pub fn channel_widths(&self) -> Result<RVector, SpectrumError> {
        let edges = self.bin_edges()?;
        let n = self.values.len();
        Ok(RVector::from_shape_fn(n, |i| {
            (edges[i + 1] - edges[i]).abs()
        }))
    }

    /// Converts the spectral axis to `target` unit.
    ///
    /// Uses `rest` and `doppler` when supplied, falling back to the values stored on `self`.
    /// Explicit bin edges are transformed alongside bin centers.
    ///
    /// # Errors
    /// Returns [`SpectrumError`] if a velocity conversion lacks a rest value / convention or
    /// if any transformed coordinate falls outside the valid domain.
    pub fn to_unit(
        &self,
        target: SpectralUnit,
        rest: Option<SpectralCoord>,
        doppler: Option<DopplerConvention>,
    ) -> Result<Self, SpectrumError> {
        let eff_rest = rest.or(self.rest);
        let eff_doppler = doppler.or(self.doppler);
        if let Some(r) = eff_rest {
            let _ = r.rest_to_hz()?;
        }

        let values = convert_vector(&self.values, self.unit, target, eff_rest, eff_doppler)?;
        let edges = match &self.edges {
            Some(e) => Some(convert_vector(e, self.unit, target, eff_rest, eff_doppler)?),
            None => None,
        };

        Ok(Self {
            values,
            unit: target,
            edges,
            rest: eff_rest,
            doppler: eff_doppler,
        })
    }

    /// Returns a copy of this spectral axis reversed in channel order.
    #[must_use]
    pub fn reversed(&self) -> Self {
        let n = self.values.len();
        let values = RVector::from_shape_fn(n, |i| self.values[n - 1 - i]);
        let edges = self.edges.as_ref().map(|e| {
            let m = e.len();
            RVector::from_shape_fn(m, |i| e[m - 1 - i])
        });
        Self {
            values,
            unit: self.unit,
            edges,
            rest: self.rest,
            doppler: self.doppler,
        }
    }

    fn slice_indices(&self, indices: &[usize]) -> Self {
        let values = RVector::from_shape_fn(indices.len(), |k| self.values[indices[k]]);
        let edges = self.edges.as_ref().and_then(|e| {
            let contiguous = indices.windows(2).all(|w| w[1] == w[0] + 1);
            if contiguous {
                let start = indices[0];
                let count = indices.len() + 1;
                Some(RVector::from_shape_fn(count, |k| e[start + k]))
            } else {
                None
            }
        });
        Self {
            values,
            unit: self.unit,
            edges,
            rest: self.rest,
            doppler: self.doppler,
        }
    }
}

/// Physical flux or intensity unit of a one-dimensional [`Spectrum`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FluxUnit {
    /// Flux density in $\mathrm{Jy}$.
    Jy,
    /// Flux density in $\mathrm{mJy}$.
    MilliJy,
    /// Flux density per beam in $\mathrm{Jy\ beam}^{-1}$.
    JyPerBeam,
    /// Flux density per beam in $\mathrm{mJy\ beam}^{-1}$.
    MilliJyPerBeam,
    /// Surface brightness in $\mathrm{Jy\ sr}^{-1}$.
    JyPerSr,
    /// Surface brightness in $\mathrm{MJy\ sr}^{-1}$.
    MJyPerSr,
    /// Brightness temperature in $\mathrm{K}$.
    Kelvin,
    /// Brightness temperature in $\mathrm{mK}$.
    MilliKelvin,
    /// Specific flux density per unit wavelength in $\mathrm{W\ m}^{-2}\ \mu\mathrm{m}^{-1}$.
    WPerM2PerUm,
    /// Specific flux density per unit frequency in
    /// $\mathrm{erg\ s}^{-1}\ \mathrm{cm}^{-2}\ \mathrm{Hz}^{-1}$.
    ErgPerSPerCm2PerHz,
    /// Specific intensity in
    /// $\mathrm{erg\ s}^{-1}\ \mathrm{cm}^{-2}\ \mathrm{Hz}^{-1}\ \mathrm{sr}^{-1}$.
    ErgPerSPerCm2PerHzPerSr,
    /// Specific flux density per unit wavelength in
    /// $\mathrm{erg\ s}^{-1}\ \mathrm{cm}^{-2}\ \mathrm{\AA}^{-1}$.
    ErgPerSPerCm2PerAngstrom,
    /// Dimensionless quantity (normalized flux, transmission, or optical depth).
    Dimensionless,
}

/// One-dimensional spectrum with spectral axis, flux array, optional $1\sigma$ uncertainty,
/// and optional boolean mask (`true` = masked / excluded channel).
#[derive(Clone, Debug, PartialEq)]
pub struct Spectrum {
    spectral_axis: SpectralAxis,
    flux: RVector,
    flux_unit: FluxUnit,
    uncertainty: Option<RVector>,
    mask: Option<Vec<bool>>,
}

impl Spectrum {
    /// Constructs a spectrum from a validated [`SpectralAxis`], `flux` vector, and [`FluxUnit`].
    ///
    /// # Errors
    /// Returns [`SpectrumError::LengthMismatch`] if `flux.len() != spectral_axis.len()`.
    pub fn new(
        spectral_axis: SpectralAxis,
        flux: RVector,
        flux_unit: FluxUnit,
    ) -> Result<Self, SpectrumError> {
        if flux.len() != spectral_axis.len() {
            return Err(SpectrumError::LengthMismatch {
                field: "flux",
                expected: spectral_axis.len(),
                actual: flux.len(),
            });
        }
        Ok(Self {
            spectral_axis,
            flux,
            flux_unit,
            uncertainty: None,
            mask: None,
        })
    }

    /// Attaches per-channel $1\sigma$ standard-deviation uncertainties.
    ///
    /// # Errors
    /// Returns [`SpectrumError::LengthMismatch`] if the length differs from `self.len()`,
    /// or [`SpectrumError::InvalidUncertainty`] if any value is negative or non-finite.
    pub fn with_uncertainty(mut self, uncertainty: RVector) -> Result<Self, SpectrumError> {
        if uncertainty.len() != self.len() {
            return Err(SpectrumError::LengthMismatch {
                field: "uncertainty",
                expected: self.len(),
                actual: uncertainty.len(),
            });
        }
        if uncertainty
            .iter()
            .any(|&sigma| !sigma.is_finite() || sigma < 0.0)
        {
            return Err(SpectrumError::InvalidUncertainty);
        }
        self.uncertainty = Some(uncertainty);
        Ok(self)
    }

    /// Attaches a per-channel mask (`true` marks an excluded or invalid channel).
    ///
    /// # Errors
    /// Returns [`SpectrumError::LengthMismatch`] if `mask.len() != self.len()`.
    pub fn with_mask(mut self, mask: Vec<bool>) -> Result<Self, SpectrumError> {
        if mask.len() != self.len() {
            return Err(SpectrumError::LengthMismatch {
                field: "mask",
                expected: self.len(),
                actual: mask.len(),
            });
        }
        self.mask = Some(mask);
        Ok(self)
    }

    /// Spectral axis of the spectrum.
    #[must_use]
    pub const fn spectral_axis(&self) -> &SpectralAxis {
        &self.spectral_axis
    }

    /// Flux values per channel in [`Self::flux_unit`].
    #[must_use]
    pub const fn flux(&self) -> &RVector {
        &self.flux
    }

    /// Flux unit of the spectrum.
    #[must_use]
    pub const fn flux_unit(&self) -> FluxUnit {
        self.flux_unit
    }

    /// Optional $1\sigma$ uncertainty per channel in [`Self::flux_unit`].
    #[must_use]
    pub const fn uncertainty(&self) -> Option<&RVector> {
        self.uncertainty.as_ref()
    }

    /// Optional boolean mask (`true` = masked / excluded channel).
    #[must_use]
    pub fn mask(&self) -> Option<&[bool]> {
        self.mask.as_deref()
    }

    /// Returns whether channel `idx` is excluded (either explicitly masked or non-finite flux).
    #[must_use]
    pub fn is_masked(&self, idx: usize) -> bool {
        let explicit = self.mask.as_ref().is_some_and(|m| m[idx]);
        explicit || !self.flux[idx].is_finite()
    }

    /// Number of spectral channels.
    #[must_use]
    pub fn len(&self) -> usize {
        self.flux.len()
    }

    /// Returns whether the spectrum has zero channels (always `false` for validated spectra).
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.flux.is_empty()
    }

    /// Returns a copy of the spectrum with its spectral axis converted to `target` unit.
    ///
    /// # Errors
    /// Returns [`SpectrumError`] if the spectral axis conversion fails.
    pub fn with_spectral_unit(
        &self,
        target: SpectralUnit,
        rest: Option<SpectralCoord>,
        doppler: Option<DopplerConvention>,
    ) -> Result<Self, SpectrumError> {
        let spectral_axis = self.spectral_axis.to_unit(target, rest, doppler)?;
        Ok(Self {
            spectral_axis,
            flux: self.flux.clone(),
            flux_unit: self.flux_unit,
            uncertainty: self.uncertainty.clone(),
            mask: self.mask.clone(),
        })
    }

    /// Returns a copy of the spectrum ordered with an ascending spectral axis.
    #[must_use]
    pub fn ascending(&self) -> Self {
        if self.spectral_axis.is_ascending() {
            return self.clone();
        }
        let n = self.len();
        let flux = RVector::from_shape_fn(n, |i| self.flux[n - 1 - i]);
        let uncertainty = self
            .uncertainty
            .as_ref()
            .map(|u| RVector::from_shape_fn(n, |i| u[n - 1 - i]));
        let mask = self
            .mask
            .as_ref()
            .map(|m| m.iter().rev().copied().collect());
        Self {
            spectral_axis: self.spectral_axis.reversed(),
            flux,
            flux_unit: self.flux_unit,
            uncertainty,
            mask,
        }
    }

    /// Extracts all channels whose spectral coordinate lies in `[low.min(high), low.max(high)]`
    /// in the spectrum's current [`SpectralUnit`].
    ///
    /// Preserves the original channel ordering, mask, uncertainty, and contiguous bin edges.
    ///
    /// # Errors
    /// Returns [`SpectrumError::EmptySlab`] if no channels fall inside the interval.
    pub fn slab(&self, low: f64, high: f64) -> Result<Self, SpectrumError> {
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
            .filter_map(|(i, &x)| (x >= lo && x <= hi).then_some(i))
            .collect();
        if indices.is_empty() {
            return Err(SpectrumError::EmptySlab { low: lo, high: hi });
        }

        let spectral_axis = self.spectral_axis.slice_indices(&indices);
        let flux = RVector::from_shape_fn(indices.len(), |k| self.flux[indices[k]]);
        let uncertainty = self
            .uncertainty
            .as_ref()
            .map(|u| RVector::from_shape_fn(indices.len(), |k| u[indices[k]]));
        let mask = self
            .mask
            .as_ref()
            .map(|m| indices.iter().map(|&i| m[i]).collect());

        Ok(Self {
            spectral_axis,
            flux,
            flux_unit: self.flux_unit,
            uncertainty,
            mask,
        })
    }

    /// Resamples the spectrum onto `target` while conserving integrated flux over each bin.
    ///
    /// Both `self` and `target` must share the same [`SpectralUnit`]. Masked or non-finite
    /// input channels are excluded from bin overlap averages. Output bins extending outside
    /// the input bin-edge span are handled according to [`ExtrapolationMode`]. If `self` has
    /// $1\sigma$ uncertainties, variances are propagated as
    /// $\sigma_{j}^{2} = \sum_{i} p_{ij}^{2} \sigma_{i}^{2} / (\sum_{i} p_{ij})^{2}$.
    ///
    /// # Errors
    /// Returns [`SpectrumError::UnitMismatch`] if `target` has a different [`SpectralUnit`],
    /// [`SpectrumError::SingleChannelEdges`] if bin edges cannot be determined, or
    /// [`SpectrumError::EmptySpectrum`] if [`ExtrapolationMode::Truncate`] drops all bins.
    pub fn resample_flux_conserving(
        &self,
        target: &SpectralAxis,
        mode: ExtrapolationMode,
    ) -> Result<Self, SpectrumError> {
        if self.spectral_axis.unit() != target.unit() {
            return Err(SpectrumError::UnitMismatch(
                "resampling requires source and target axes to share the same spectral unit",
            ));
        }

        let src = self.ascending();
        let tgt_descending = !target.is_ascending();
        let tgt = if tgt_descending {
            target.reversed()
        } else {
            target.clone()
        };

        let in_edges = src.spectral_axis.bin_edges()?;
        let out_edges = tgt.bin_edges()?;
        let resampled = resample_ascending(&src, &tgt, &in_edges, &out_edges, mode)?;

        if tgt_descending {
            Ok(resampled.reversed())
        } else {
            Ok(resampled)
        }
    }

    /// Convolves the spectrum with a Gaussian line-spread function and evaluates the result
    /// at every coordinate of `target`.
    ///
    /// Both `self` and `target` must share the same [`SpectralUnit`]. Samples within
    /// $\pm 5\sigma$ are weighted by Gaussian amplitude times input channel width so
    /// integrated flux is conserved on both uniform and non-uniform grids. Uncertainties
    /// propagate via $\sigma_{\mathrm{out}} = \sqrt{\sum_{j} w_{j}^{2} \sigma_{j}^{2}}$.
    ///
    /// # Errors
    /// Returns [`SpectrumError::UnitMismatch`] if `target` has a different [`SpectralUnit`],
    /// or [`SpectrumError::InvalidLsf`] if the LSF width is non-positive, non-finite, or
    /// uses resolving power $R$ on a velocity axis.
    pub fn convolve_gaussian_onto(
        &self,
        target: &SpectralAxis,
        lsf: GaussianLsf<'_>,
    ) -> Result<Self, SpectrumError> {
        if self.spectral_axis.unit() != target.unit() {
            return Err(SpectrumError::UnitMismatch(
                "LSF convolution requires source and target axes to share the same spectral unit",
            ));
        }
        if target.unit().is_velocity()
            && matches!(lsf, GaussianLsf::ConstantR(_) | GaussianLsf::VariableR(_))
        {
            return Err(SpectrumError::InvalidLsf(
                "resolving power R is undefined on a velocity axis",
            ));
        }

        let src = self.ascending();
        let tgt_descending = !target.is_ascending();
        let tgt = if tgt_descending {
            target.reversed()
        } else {
            target.clone()
        };

        let convolved = convolve_gaussian_ascending(&src, &tgt, lsf)?;
        if tgt_descending {
            Ok(convolved.reversed())
        } else {
            Ok(convolved)
        }
    }

    /// Smooths the spectrum on its own spectral grid using a [`GaussianLsf`].
    ///
    /// # Errors
    /// Returns [`SpectrumError::InvalidLsf`] if the LSF specification is invalid.
    pub fn smooth_gaussian(&self, lsf: GaussianLsf<'_>) -> Result<Self, SpectrumError> {
        self.convolve_gaussian_onto(&self.spectral_axis, lsf)
    }

    /// Estimates a continuum baseline evaluated at every channel of `self`.
    ///
    /// If `windows` is `Some`, only unmasked channels falling inside at least one
    /// `(lo, hi)` interval (in the spectrum's current [`SpectralUnit`]) are used to fit
    /// the baseline. If `None`, all unmasked channels are used.
    ///
    /// # Errors
    /// Returns [`SpectrumError::InsufficientChannels`] if too few unmasked channels are
    /// selected for the chosen [`BaselineModel`].
    pub fn estimate_continuum(
        &self,
        model: BaselineModel,
        windows: Option<&[(f64, f64)]>,
    ) -> Result<RVector, SpectrumError> {
        let selected = self.select_window_indices(windows);
        if selected.is_empty() {
            return Err(SpectrumError::InsufficientChannels(
                "continuum estimation requires at least one unmasked channel",
            ));
        }

        let x = self.spectral_axis.values();
        match model {
            BaselineModel::Median => {
                let mut vals: Vec<f64> = selected.iter().map(|&i| self.flux[i]).collect();
                let med = median_in_place(&mut vals);
                Ok(RVector::from_elem(self.len(), med))
            }
            BaselineModel::LinearEndpoints => {
                let first = selected[0];
                let last = selected[selected.len() - 1];
                let x0 = x[first];
                let x1 = x[last];
                let y0 = self.flux[first];
                let y1 = self.flux[last];
                if first == last || (x1 - x0).abs() == 0.0 {
                    return Ok(RVector::from_elem(self.len(), y0));
                }
                let slope = (y1 - y0) / (x1 - x0);
                Ok(x.mapv(|xi| (xi - x0).mul_add(slope, y0)))
            }
            BaselineModel::Polynomial(degree) => {
                let n_params = degree + 1;
                if selected.len() < n_params {
                    return Err(SpectrumError::InsufficientChannels(
                        "polynomial baseline requires at least degree + 1 unmasked channels",
                    ));
                }
                fit_polynomial_baseline(self, &selected, degree)
            }
        }
    }

    /// Returns a continuum-subtracted copy of `self` using [`Self::estimate_continuum`].
    ///
    /// # Errors
    /// Returns [`SpectrumError::InsufficientChannels`] if the baseline cannot be fitted.
    pub fn subtract_continuum(
        &self,
        model: BaselineModel,
        windows: Option<&[(f64, f64)]>,
    ) -> Result<Self, SpectrumError> {
        let continuum = self.estimate_continuum(model, windows)?;
        let flux = &self.flux - &continuum;
        Ok(Self {
            spectral_axis: self.spectral_axis.clone(),
            flux,
            flux_unit: self.flux_unit,
            uncertainty: self.uncertainty.clone(),
            mask: self.mask.clone(),
        })
    }

    /// Replaces a constant traced continuum with a sloping linear continuum joining
    /// `first_continuum` at channel `0` and `last_continuum` at the final channel,
    /// preserving the signed line excess relative to `traced_continuum`.
    ///
    /// Returns the continuum-replaced spectrum together with the per-channel replacement
    /// continuum vector.
    #[must_use]
    pub fn replace_continuum(
        &self,
        traced_continuum: f64,
        first_continuum: f64,
        last_continuum: f64,
    ) -> (Self, RVector) {
        let n = self.len();
        let intervals = n.saturating_sub(1);
        let mut flux = RVector::zeros(n);
        let mut continuum = RVector::zeros(n);

        for i in 0..n {
            let from_last = intervals - i;
            let weight = usize_to_f64(i.min(from_last)) / usize_to_f64(intervals.max(1));
            let c_i = if i <= from_last {
                weight.mul_add(last_continuum - first_continuum, first_continuum)
            } else {
                weight.mul_add(first_continuum - last_continuum, last_continuum)
            };
            let total = self.flux[i];
            let excess = total - traced_continuum;
            let delta_c = c_i - traced_continuum;
            // Add the smaller change to limit floating-point cancellation.
            flux[i] = if delta_c.abs() < excess.abs() {
                total + delta_c
            } else {
                c_i + excess
            };
            continuum[i] = c_i;
        }

        let replaced = Self {
            spectral_axis: self.spectral_axis.clone(),
            flux,
            flux_unit: self.flux_unit,
            uncertainty: self.uncertainty.clone(),
            mask: self.mask.clone(),
        };
        (replaced, continuum)
    }

    /// Estimates the root-mean-square noise $\sqrt{\frac{1}{N} \sum_{i} f_{i}^{2}}$
    /// over unmasked channels (optionally restricted to line-free `windows`).
    ///
    /// # Errors
    /// Returns [`SpectrumError::InsufficientChannels`] if no unmasked channels are selected.
    pub fn estimate_rms(&self, windows: Option<&[(f64, f64)]>) -> Result<f64, SpectrumError> {
        let selected = self.select_window_indices(windows);
        if selected.is_empty() {
            return Err(SpectrumError::InsufficientChannels(
                "RMS estimation requires at least one unmasked channel",
            ));
        }
        let mut sum_sq = CompensatedSum::default();
        for &i in &selected {
            let v = self.flux[i];
            sum_sq.add(v * v);
        }
        Ok((sum_sq.total() / usize_to_f64(selected.len())).sqrt())
    }

    /// Estimates robust Gaussian-equivalent noise via the median absolute deviation:
    /// $\hat{\sigma} = 1.482602218505602 \times \operatorname{median}(|f_{i} - \operatorname{median}(f)|)$.
    ///
    /// # Errors
    /// Returns [`SpectrumError::InsufficientChannels`] if no unmasked channels are selected.
    pub fn estimate_mad_std(&self, windows: Option<&[(f64, f64)]>) -> Result<f64, SpectrumError> {
        const MAD_TO_STD: f64 = 1.482_602_218_505_602;

        let selected = self.select_window_indices(windows);
        if selected.is_empty() {
            return Err(SpectrumError::InsufficientChannels(
                "MAD noise estimation requires at least one unmasked channel",
            ));
        }
        let mut vals: Vec<f64> = selected.iter().map(|&i| self.flux[i]).collect();
        let med = median_in_place(&mut vals);
        for v in &mut vals {
            *v = (*v - med).abs();
        }
        Ok(MAD_TO_STD * median_in_place(&mut vals))
    }

    /// Computes the signed integrated flux $\sum_{i} f_{i} \Delta x_{i}$ over all unmasked
    /// channels in units of [`Self::flux_unit`] $\times$ [`SpectralAxis::unit`].
    ///
    /// Uses compensated summation to preserve accuracy when emission and absorption cancel,
    /// and propagates $1\sigma$ uncertainties as $\sqrt{\sum_{i} (\Delta x_{i} \sigma_{i})^{2}}$.
    ///
    /// # Errors
    /// Returns [`SpectrumError::SingleChannelEdges`] if channel widths cannot be inferred,
    /// or [`SpectrumError::InsufficientChannels`] if all channels are masked.
    pub fn integrated_flux(&self) -> Result<Measurement, SpectrumError> {
        let widths = self.spectral_axis.channel_widths()?;
        let mut sum = CompensatedSum::default();
        let mut var_sum = 0.0;
        let mut count = 0_usize;

        for i in 0..self.len() {
            if self.is_masked(i) {
                continue;
            }
            let w = widths[i];
            sum.add(self.flux[i] * w);
            if let Some(u) = &self.uncertainty {
                let term = w * u[i];
                var_sum += term * term;
            }
            count += 1;
        }
        if count == 0 {
            return Err(SpectrumError::InsufficientChannels(
                "integrated flux requires at least one unmasked channel",
            ));
        }
        Ok(Measurement {
            value: sum.total(),
            uncertainty: self.uncertainty.as_ref().map(|_| var_sum.sqrt()),
        })
    }

    /// Computes the trapezoidal integral $\sum \frac{1}{2} (f_{i} + f_{i+1}) |x_{i+1} - x_{i}|$
    /// across unmasked channels, with propagated $1\sigma$ uncertainty when uncertainties are set.
    ///
    /// # Errors
    /// Returns [`SpectrumError::InsufficientChannels`] if fewer than two unmasked channels exist.
    pub fn integrated_flux_trapezoidal(&self) -> Result<Measurement, SpectrumError> {
        let valid: Vec<usize> = (0..self.len()).filter(|&i| !self.is_masked(i)).collect();
        if valid.len() < 2 {
            return Err(SpectrumError::InsufficientChannels(
                "trapezoidal integration requires at least two unmasked channels",
            ));
        }

        let x = self.spectral_axis.values();
        let mut sum = CompensatedSum::default();
        let mut weights = vec![0.0; valid.len()];
        for k in 0..(valid.len() - 1) {
            let i0 = valid[k];
            let i1 = valid[k + 1];
            let dx = (x[i1] - x[i0]).abs();
            sum.add(f64::midpoint(self.flux[i0], self.flux[i1]) * dx);
            weights[k] += 0.5 * dx;
            weights[k + 1] += 0.5 * dx;
        }
        let uncertainty = self.uncertainty.as_ref().map(|u| {
            let var: f64 = valid
                .iter()
                .zip(&weights)
                .map(|(&i, &w)| (w * u[i]).powi(2))
                .sum();
            var.sqrt()
        });
        Ok(Measurement {
            value: sum.total(),
            uncertainty,
        })
    }

    /// Computes the signed channel-width-weighted spectral centroid
    /// $\mu = \frac{\sum_{i} x_{i} f_{i} \Delta x_{i}}{\sum_{i} f_{i} \Delta x_{i}}$
    /// over unmasked channels in [`SpectralAxis::unit`].
    ///
    /// Returns `Ok(None)` when the net integrated flux is zero. Propagates $1\sigma$
    /// uncertainty as $\sigma_{\mu} = \frac{\sqrt{\sum_{i} ((x_{i} - \mu) \Delta x_{i} \sigma_{i})^{2}}}{|M_{0}|}$.
    ///
    /// # Errors
    /// Returns [`SpectrumError::SingleChannelEdges`] or [`SpectrumError::InsufficientChannels`]
    /// if widths cannot be inferred or all channels are masked.
    pub fn centroid(&self) -> Result<Option<Measurement>, SpectrumError> {
        let widths = self.spectral_axis.channel_widths()?;
        let x = self.spectral_axis.values();
        let Some(first_valid) = (0..self.len()).find(|&i| !self.is_masked(i)) else {
            return Err(SpectrumError::InsufficientChannels(
                "centroid requires at least one unmasked channel",
            ));
        };
        let origin = x[first_valid];

        let mut m0 = CompensatedSum::default();
        let mut m1 = CompensatedSum::default();
        for i in 0..self.len() {
            if self.is_masked(i) {
                continue;
            }
            let contrib = self.flux[i] * widths[i];
            m0.add(contrib);
            m1.add((x[i] - origin) * contrib);
        }

        let flux_sum = m0.total();
        if flux_sum == 0.0 {
            return Ok(None);
        }
        let mu = origin + m1.total() / flux_sum;

        let uncertainty = self.uncertainty.as_ref().map(|u| {
            let mut var = 0.0;
            for i in 0..self.len() {
                if self.is_masked(i) {
                    continue;
                }
                let term = (x[i] - mu) * widths[i] * u[i];
                var += term * term;
            }
            var.sqrt() / flux_sum.abs()
        });

        Ok(Some(Measurement {
            value: mu,
            uncertainty,
        }))
    }

    /// Computes the second-moment Gaussian dispersion
    /// $\sigma = \sqrt{\frac{\sum_{i} (x_{i} - \mu)^{2} f_{i} \Delta x_{i}}{\sum_{i} f_{i} \Delta x_{i}}}$
    /// over unmasked channels in [`SpectralAxis::unit`].
    ///
    /// Returns `Ok(None)` if the net flux is zero or the flux-weighted variance is non-positive.
    ///
    /// # Errors
    /// Returns [`SpectrumError::SingleChannelEdges`] or [`SpectrumError::InsufficientChannels`]
    /// if widths cannot be inferred or all channels are masked.
    pub fn gaussian_sigma_width(&self) -> Result<Option<Measurement>, SpectrumError> {
        let Some(mu_meas) = self.centroid()? else {
            return Ok(None);
        };
        let mu = mu_meas.value;
        let widths = self.spectral_axis.channel_widths()?;
        let x = self.spectral_axis.values();

        let mut m0 = CompensatedSum::default();
        let mut m2 = CompensatedSum::default();
        for i in 0..self.len() {
            if self.is_masked(i) {
                continue;
            }
            let dx = x[i] - mu;
            let contrib = self.flux[i] * widths[i];
            m0.add(contrib);
            m2.add(dx * dx * contrib);
        }

        let flux_sum = m0.total();
        if flux_sum == 0.0 {
            return Ok(None);
        }
        let sigma2 = m2.total() / flux_sum;
        if sigma2 <= 0.0 || !sigma2.is_finite() {
            return Ok(None);
        }
        let sigma = sigma2.sqrt();

        let uncertainty = self.uncertainty.as_ref().map(|u| {
            let mut var = 0.0;
            for i in 0..self.len() {
                if self.is_masked(i) {
                    continue;
                }
                let dx = x[i] - mu;
                let deriv = (dx * dx - sigma2) * widths[i];
                let term = deriv * u[i];
                var += term * term;
            }
            var.sqrt() / (2.0 * sigma * flux_sum.abs())
        });

        Ok(Some(Measurement {
            value: sigma,
            uncertainty,
        }))
    }

    /// Computes the second-moment Gaussian $\mathrm{FWHM} = \sqrt{8 \ln 2}\,\sigma$
    /// in [`SpectralAxis::unit`].
    ///
    /// # Errors
    /// Propagates errors from [`Self::gaussian_sigma_width`].
    pub fn gaussian_fwhm(&self) -> Result<Option<Measurement>, SpectrumError> {
        Ok(self.gaussian_sigma_width()?.map(|m| Measurement {
            value: m.value * SIGMA_TO_FWHM,
            uncertainty: m.uncertainty.map(|u| u * SIGMA_TO_FWHM),
        }))
    }

    /// Measures the non-parametric full width at half maximum ($\mathrm{FWHM}$) around the
    /// peak unmasked channel using linear interpolation on both sides of the peak.
    ///
    /// Returns `Ok(None)` if the peak flux is non-positive.
    ///
    /// # Errors
    /// Returns [`SpectrumError::InsufficientChannels`] if fewer than two unmasked channels exist.
    pub fn fwhm(&self) -> Result<Option<f64>, SpectrumError> {
        let asc = self.ascending();
        let x = asc.spectral_axis.values();
        let valid: Vec<(f64, f64)> = (0..asc.len())
            .filter(|&i| !asc.is_masked(i))
            .map(|i| (x[i], asc.flux[i]))
            .collect();
        if valid.len() < 2 {
            return Err(SpectrumError::InsufficientChannels(
                "FWHM requires at least two unmasked channels",
            ));
        }

        let (peak_idx, &(_, peak_flux)) = valid
            .iter()
            .enumerate()
            .max_by(|(_, a), (_, b)| a.1.total_cmp(&b.1))
            .ok_or(SpectrumError::InsufficientChannels(
                "FWHM requires at least two unmasked channels",
            ))?;
        if peak_flux <= 0.0 {
            return Ok(None);
        }
        let half = 0.5 * peak_flux;

        let left_x = if let Some(i0) = (0..peak_idx).rev().find(|&i| valid[i].1 < half) {
            let (x0, f0) = valid[i0];
            let (x1, f1) = valid[i0 + 1];
            x0 + (half - f0) * (x1 - x0) / (f1 - f0)
        } else {
            valid[0].0
        };

        let right_x = if let Some(i1) = ((peak_idx + 1)..valid.len()).find(|&i| valid[i].1 < half) {
            let (x0, f0) = valid[i1 - 1];
            let (x1, f1) = valid[i1];
            x0 + (half - f0) * (x1 - x0) / (f1 - f0)
        } else {
            valid[valid.len() - 1].0
        };

        Ok(Some((right_x - left_x).abs()))
    }

    fn select_window_indices(&self, windows: Option<&[(f64, f64)]>) -> Vec<usize> {
        let x = self.spectral_axis.values();
        (0..self.len())
            .filter(|&i| {
                if self.is_masked(i) {
                    return false;
                }
                match windows {
                    None => true,
                    Some(ranges) => ranges.iter().any(|&(a, b)| {
                        let (lo, hi) = if a <= b { (a, b) } else { (b, a) };
                        x[i] >= lo && x[i] <= hi
                    }),
                }
            })
            .collect()
    }

    fn reversed(&self) -> Self {
        let n = self.len();
        let flux = RVector::from_shape_fn(n, |i| self.flux[n - 1 - i]);
        let uncertainty = self
            .uncertainty
            .as_ref()
            .map(|u| RVector::from_shape_fn(n, |i| u[n - 1 - i]));
        let mask = self
            .mask
            .as_ref()
            .map(|m| m.iter().rev().copied().collect());
        Self {
            spectral_axis: self.spectral_axis.reversed(),
            flux,
            flux_unit: self.flux_unit,
            uncertainty,
            mask,
        }
    }
}

/// Continuum baseline model fitted to unmasked (line-free) channels.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BaselineModel {
    /// Constant baseline equal to the median flux of the selected channels.
    Median,
    /// Linear continuum connecting the first and last selected unmasked channels.
    LinearEndpoints,
    /// Least-squares polynomial baseline of the given degree (`0` = mean, `1` = linear, etc.).
    Polynomial(usize),
}

/// Scalar line measurement paired with an optional propagated $1\sigma$ uncertainty.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Measurement {
    pub value: f64,
    pub uncertainty: Option<f64>,
}

#[derive(Default)]
struct CompensatedSum {
    sum: f64,
    correction: f64,
}

impl CompensatedSum {
    fn add(&mut self, value: f64) {
        let next = self.sum + value;
        self.correction += if self.sum.abs() >= value.abs() {
            (self.sum - next) + value
        } else {
            (value - next) + self.sum
        };
        self.sum = next;
    }

    fn total(self) -> f64 {
        self.sum + self.correction
    }
}

#[expect(
    clippy::cast_precision_loss,
    reason = "bounded channel index or spectrum length"
)]
const fn usize_to_f64(value: usize) -> f64 {
    value as f64
}

fn median_in_place(values: &mut [f64]) -> f64 {
    values.sort_by(f64::total_cmp);
    let mid = values.len() / 2;
    if values.len().is_multiple_of(2) {
        values[mid - 1].midpoint(values[mid])
    } else {
        values[mid]
    }
}

fn fit_polynomial_baseline(
    spec: &Spectrum,
    selected: &[usize],
    degree: usize,
) -> Result<RVector, SpectrumError> {
    let x = spec.spectral_axis.values();
    let mut x_min = f64::INFINITY;
    let mut x_max = f64::NEG_INFINITY;
    for &i in selected {
        x_min = x_min.min(x[i]);
        x_max = x_max.max(x[i]);
    }
    let center = x_min.midpoint(x_max);
    let half_span = (0.5 * (x_max - x_min)).max(f64::EPSILON);

    let m = degree + 1;
    let use_weights = spec
        .uncertainty
        .as_ref()
        .is_some_and(|u| selected.iter().all(|&i| u[i] > 0.0));

    let mut ata = vec![0.0; m * m];
    let mut aty = vec![0.0; m];
    let mut powers = vec![1.0; m];

    for &i in selected {
        let u = (x[i] - center) / half_span;
        powers[0] = 1.0;
        for p in 1..m {
            powers[p] = powers[p - 1] * u;
        }
        let w = if use_weights {
            let s = spec.uncertainty.as_ref().map_or(1.0, |unc| unc[i]);
            1.0 / (s * s)
        } else {
            1.0
        };
        let wy = w * spec.flux[i];
        for r in 0..m {
            aty[r] += powers[r] * wy;
            for c in r..m {
                ata[r * m + c] += w * powers[r] * powers[c];
            }
        }
    }
    for r in 0..m {
        for c in 0..r {
            ata[r * m + c] = ata[c * m + r];
        }
    }

    let coeffs = solve_small_linear_system(&mut ata, &mut aty, m).ok_or(
        SpectrumError::InsufficientChannels(
            "singular normal matrix during polynomial baseline fit",
        ),
    )?;

    Ok(x.mapv(|xi| {
        let u = (xi - center) / half_span;
        let mut acc = 0.0_f64;
        for &c in coeffs.iter().rev() {
            acc = acc.mul_add(u, c);
        }
        acc
    }))
}

fn solve_small_linear_system(a: &mut [f64], b: &mut [f64], n: usize) -> Option<Vec<f64>> {
    for col in 0..n {
        let mut pivot_row = col;
        let mut pivot_abs = a[col * n + col].abs();
        for row in (col + 1)..n {
            let cand = a[row * n + col].abs();
            if cand > pivot_abs {
                pivot_abs = cand;
                pivot_row = row;
            }
        }
        if !pivot_abs.is_finite() || pivot_abs <= 1e-15 {
            return None;
        }
        if pivot_row != col {
            for k in col..n {
                a.swap(col * n + k, pivot_row * n + k);
            }
            b.swap(col, pivot_row);
        }

        let pivot = a[col * n + col];
        for row in (col + 1)..n {
            let factor = a[row * n + col] / pivot;
            if factor == 0.0 {
                continue;
            }
            for k in (col + 1)..n {
                a[row * n + k] -= factor * a[col * n + k];
            }
            b[row] -= factor * b[col];
        }
    }

    let mut x = vec![0.0; n];
    for row in (0..n).rev() {
        let mut rhs = b[row];
        for k in (row + 1)..n {
            rhs -= a[row * n + k] * x[k];
        }
        x[row] = rhs / a[row * n + row];
    }
    Some(x)
}

/// Handling of output bins that extend beyond the input spectral coverage during resampling.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ExtrapolationMode {
    /// Set out-of-range bins to `NaN` and mark them masked.
    NanFill,
    /// Set out-of-range bins to `0.0`.
    ZeroFill,
    /// Drop out-of-range bins from the returned spectrum.
    Truncate,
}

/// Gaussian line-spread function width specification in the spectrum's current [`SpectralUnit`].
#[derive(Clone, Copy)]
pub enum GaussianLsf<'a> {
    /// Constant Gaussian standard deviation $\sigma$ in the spectrum's current unit.
    ConstantSigma(f64),
    /// Constant Gaussian $\mathrm{FWHM}$ in the spectrum's current unit.
    ConstantFwhm(f64),
    /// Constant spectral resolving power $R = |x| / \mathrm{FWHM}$ on a positive
    /// frequency, wavelength, or wavenumber axis.
    ConstantR(f64),
    /// Coordinate-dependent spectral resolving power $R(x) = |x| / \mathrm{FWHM}(x)$
    /// evaluated in the spectrum's current unit.
    VariableR(&'a dyn Fn(f64) -> f64),
}

impl GaussianLsf<'_> {
    fn sigma_at(&self, coord: f64) -> Result<f64, SpectrumError> {
        let sigma = match self {
            Self::ConstantSigma(s) => *s,
            Self::ConstantFwhm(fwhm) => *fwhm / SIGMA_TO_FWHM,
            Self::ConstantR(r) => {
                if !r.is_finite() || *r <= 0.0 {
                    return Err(SpectrumError::InvalidLsf(
                        "resolving power R must be positive and finite",
                    ));
                }
                coord.abs() / (*r * SIGMA_TO_FWHM)
            }
            Self::VariableR(r_fn) => {
                let r = r_fn(coord);
                if !r.is_finite() || r <= 0.0 {
                    return Err(SpectrumError::InvalidLsf(
                        "resolving power R(x) must be positive and finite",
                    ));
                }
                coord.abs() / (r * SIGMA_TO_FWHM)
            }
        };
        if !sigma.is_finite() || sigma <= 0.0 {
            return Err(SpectrumError::InvalidLsf(
                "Gaussian LSF width must be positive and finite",
            ));
        }
        Ok(sigma)
    }
}

/// Stitches multiple spectra into a single ascending spectrum of disjoint bins.
///
/// All input spectra must share the same [`SpectralUnit`] and [`FluxUnit`]. Where windows
/// overlap, the window extending to shorter wavelength owns the overlap (ties broken by
/// input order), while partially covered bins retain their flux over the uncovered interval.
/// Gaps between windows are preserved as masked (`NaN`) gap bins so explicit bin edges
/// remain exact.
///
/// # Errors
/// Returns [`SpectrumError::EmptySpectrum`] if `spectra` is empty,
/// [`SpectrumError::UnitMismatch`] if units differ across windows, or
/// [`SpectrumError::SingleChannelEdges`] if any window lacks inferable bin edges.
pub fn stitch_spectra(spectra: &[&Spectrum]) -> Result<Spectrum, SpectrumError> {
    let Some(&first) = spectra.first() else {
        return Err(SpectrumError::EmptySpectrum);
    };
    let unit = first.spectral_axis.unit();
    let flux_unit = first.flux_unit;
    let all_have_unc = spectra.iter().all(|s| s.uncertainty.is_some());

    let mut windows = Vec::with_capacity(spectra.len());
    for (order, &spec) in spectra.iter().enumerate() {
        if spec.spectral_axis.unit() != unit {
            return Err(SpectrumError::UnitMismatch(
                "all stitched spectra must share the same spectral unit",
            ));
        }
        if spec.flux_unit != flux_unit {
            return Err(SpectrumError::UnitMismatch(
                "all stitched spectra must share the same flux unit",
            ));
        }
        let asc = spec.ascending();
        let edges = asc.spectral_axis.bin_edges()?;
        windows.push((order, asc, edges));
    }

    let shorter_wave_is_higher = unit.is_frequency() || unit.is_wavenumber();
    let disjoint = collect_disjoint_bins(&mut windows, shorter_wave_is_higher, all_have_unc);
    if disjoint.is_empty() {
        return Err(SpectrumError::EmptySpectrum);
    }

    assemble_stitched_spectrum(
        &disjoint,
        unit,
        flux_unit,
        first.spectral_axis.rest(),
        first.spectral_axis.doppler(),
        all_have_unc,
    )
}

struct DisjointBin {
    lo: f64,
    hi: f64,
    flux: f64,
    unc: f64,
    masked: bool,
}

fn collect_disjoint_bins(
    windows: &mut [(usize, Spectrum, RVector)],
    shorter_wave_is_higher: bool,
    all_have_unc: bool,
) -> Vec<DisjointBin> {
    let mut bins = Vec::new();
    if shorter_wave_is_higher {
        windows.sort_by(|a, b| {
            let a_max = a.2[a.2.len() - 1];
            let b_max = b.2[b.2.len() - 1];
            b_max.total_cmp(&a_max).then_with(|| a.0.cmp(&b.0))
        });
        let mut upper_limit = f64::INFINITY;
        for (_, spec, edges) in windows.iter() {
            for idx in (0..spec.len()).rev() {
                let lo = edges[idx];
                let hi = edges[idx + 1].min(upper_limit);
                if lo < hi {
                    bins.push(DisjointBin {
                        lo,
                        hi,
                        flux: spec.flux[idx],
                        unc: if all_have_unc {
                            spec.uncertainty.as_ref().map_or(0.0, |u| u[idx])
                        } else {
                            0.0
                        },
                        masked: spec.is_masked(idx),
                    });
                }
            }
            upper_limit = upper_limit.min(edges[0]);
        }
        bins.reverse();
    } else {
        windows.sort_by(|a, b| {
            let a_min = a.2[0];
            let b_min = b.2[0];
            a_min.total_cmp(&b_min).then_with(|| a.0.cmp(&b.0))
        });
        let mut lower_limit = f64::NEG_INFINITY;
        for (_, spec, edges) in windows.iter() {
            for idx in 0..spec.len() {
                let lo = edges[idx].max(lower_limit);
                let hi = edges[idx + 1];
                if lo < hi {
                    bins.push(DisjointBin {
                        lo,
                        hi,
                        flux: spec.flux[idx],
                        unc: if all_have_unc {
                            spec.uncertainty.as_ref().map_or(0.0, |u| u[idx])
                        } else {
                            0.0
                        },
                        masked: spec.is_masked(idx),
                    });
                }
            }
            lower_limit = lower_limit.max(edges[edges.len() - 1]);
        }
    }
    bins
}

fn assemble_stitched_spectrum(
    bins: &[DisjointBin],
    unit: SpectralUnit,
    flux_unit: FluxUnit,
    rest: Option<SpectralCoord>,
    doppler: Option<DopplerConvention>,
    all_have_unc: bool,
) -> Result<Spectrum, SpectrumError> {
    let mut edges = Vec::with_capacity(bins.len() + 1);
    let mut fluxes = Vec::with_capacity(bins.len());
    let mut uncs = Vec::with_capacity(bins.len());
    let mut masks = Vec::with_capacity(bins.len());
    let mut any_masked = false;

    edges.push(bins[0].lo);
    let mut prev_hi = bins[0].lo;

    for bin in bins {
        if bin.lo > prev_hi {
            edges.push(bin.lo);
            fluxes.push(f64::NAN);
            uncs.push(0.0);
            masks.push(true);
            any_masked = true;
        }
        edges.push(bin.hi);
        fluxes.push(bin.flux);
        uncs.push(bin.unc);
        masks.push(bin.masked);
        any_masked |= bin.masked;
        prev_hi = bin.hi;
    }

    let mut axis = SpectralAxis::from_edges(RVector::from_vec(edges), unit)?;
    if let (Some(r), Some(d)) = (rest, doppler) {
        axis = axis.with_rest(r, d)?;
    }
    let mut spec = Spectrum::new(axis, RVector::from_vec(fluxes), flux_unit)?;
    if all_have_unc {
        spec = spec.with_uncertainty(RVector::from_vec(uncs))?;
    }
    if any_masked {
        spec = spec.with_mask(masks)?;
    }
    Ok(spec)
}

fn resample_ascending(
    src: &Spectrum,
    tgt: &SpectralAxis,
    in_edges: &RVector,
    out_edges: &RVector,
    mode: ExtrapolationMode,
) -> Result<Spectrum, SpectrumError> {
    let n_in = src.len();
    let n_out = tgt.len();
    let in_lo = in_edges[0];
    let in_hi = in_edges[n_in];
    let edge_tol = 1e-12 * (in_hi - in_lo);

    let mut out_flux = Vec::with_capacity(n_out);
    let mut out_unc = Vec::with_capacity(n_out);
    let mut out_mask = Vec::with_capacity(n_out);
    let mut kept_indices = Vec::with_capacity(n_out);
    let has_unc = src.uncertainty.is_some();
    let mut any_masked = false;
    let mut cursor = 0_usize;

    for j in 0..n_out {
        let a = out_edges[j];
        let b = out_edges[j + 1];

        if a < in_lo - edge_tol || b > in_hi + edge_tol {
            match mode {
                ExtrapolationMode::Truncate => continue,
                ExtrapolationMode::ZeroFill => {
                    kept_indices.push(j);
                    out_flux.push(0.0);
                    out_unc.push(0.0);
                    out_mask.push(false);
                }
                ExtrapolationMode::NanFill => {
                    kept_indices.push(j);
                    out_flux.push(f64::NAN);
                    out_unc.push(0.0);
                    out_mask.push(true);
                    any_masked = true;
                }
            }
            continue;
        }

        while cursor < n_in && in_edges[cursor + 1] <= a {
            cursor += 1;
        }

        let mut i = cursor;
        let mut w_sum = 0.0;
        let mut f_sum = 0.0;
        let mut var_sum = 0.0;
        while i < n_in && in_edges[i] < b {
            let overlap = in_edges[i + 1].min(b) - in_edges[i].max(a);
            if overlap > 0.0 && !src.is_masked(i) {
                w_sum += overlap;
                f_sum += overlap * src.flux[i];
                if let Some(u) = &src.uncertainty {
                    let s = overlap * u[i];
                    var_sum += s * s;
                }
            }
            i += 1;
        }

        kept_indices.push(j);
        if w_sum > 0.0 {
            out_flux.push(f_sum / w_sum);
            out_unc.push(var_sum.sqrt() / w_sum);
            out_mask.push(false);
        } else {
            out_flux.push(f64::NAN);
            out_unc.push(0.0);
            out_mask.push(true);
            any_masked = true;
        }
    }

    if kept_indices.is_empty() {
        return Err(SpectrumError::EmptySpectrum);
    }

    let axis = if kept_indices.len() == n_out {
        tgt.clone()
    } else {
        tgt.slice_indices(&kept_indices)
    };
    let mut spec = Spectrum::new(axis, RVector::from_vec(out_flux), src.flux_unit)?;
    if has_unc {
        spec = spec.with_uncertainty(RVector::from_vec(out_unc))?;
    }
    if any_masked {
        spec = spec.with_mask(out_mask)?;
    }
    Ok(spec)
}

fn convolve_gaussian_ascending(
    src: &Spectrum,
    tgt: &SpectralAxis,
    lsf: GaussianLsf<'_>,
) -> Result<Spectrum, SpectrumError> {
    const HALF_SUPPORT_SIGMA: f64 = 5.0;

    let src_x = src.spectral_axis.values();
    let src_slice = src_x.as_slice().unwrap_or(&[]);
    let widths = if src.len() >= 2 || src.spectral_axis.edges.is_some() {
        src.spectral_axis.channel_widths()?
    } else {
        RVector::from_elem(1, 1.0)
    };

    let n_out = tgt.len();
    let has_unc = src.uncertainty.is_some();
    let mut out_flux = RVector::zeros(n_out);
    let mut out_unc = RVector::zeros(n_out);
    let mut out_mask = vec![false; n_out];
    let mut any_masked = false;

    for (k, &x0) in tgt.values().iter().enumerate() {
        let sigma = lsf.sigma_at(x0)?;
        let half_span = HALF_SUPPORT_SIGMA * sigma;
        let lo = src_slice.partition_point(|&x| x < x0 - half_span);
        let hi = src_slice.partition_point(|&x| x <= x0 + half_span);

        let inv_sigma = 1.0 / sigma;
        let mut w_sum = 0.0;
        let mut f_sum = 0.0;
        let mut var_sum = 0.0;
        for j in lo..hi {
            if src.is_masked(j) {
                continue;
            }
            let z = (src_slice[j] - x0) * inv_sigma;
            let weight = (-0.5 * z * z).exp() * widths[j];
            w_sum += weight;
            f_sum += weight * src.flux[j];
            if let Some(u) = &src.uncertainty {
                let s = weight * u[j];
                var_sum += s * s;
            }
        }

        if w_sum > 0.0 {
            out_flux[k] = f_sum / w_sum;
            out_unc[k] = var_sum.sqrt() / w_sum;
        } else {
            out_flux[k] = f64::NAN;
            out_mask[k] = true;
            any_masked = true;
        }
    }

    let mut spec = Spectrum::new(tgt.clone(), out_flux, src.flux_unit)?;
    if has_unc {
        spec = spec.with_uncertainty(out_unc)?;
    }
    if any_masked {
        spec = spec.with_mask(out_mask)?;
    }
    Ok(spec)
}

fn validate_axis_slice(values: &[f64], unit: SpectralUnit) -> Result<(), SpectrumError> {
    if values.is_empty() {
        return Err(SpectrumError::EmptySpectrum);
    }
    for &x in values {
        if !x.is_finite() {
            return Err(SpectrumError::NonMonotonicAxis);
        }
        if !unit.is_velocity() && x <= 0.0 {
            return Err(SpectrumError::InvalidSpectralValue(
                "frequency, wavelength, and wavenumber values must be positive",
            ));
        }
    }
    if values.len() >= 2 {
        let ascending = values[1] > values[0];
        let descending = values[1] < values[0];
        if !ascending && !descending {
            return Err(SpectrumError::NonMonotonicAxis);
        }
        for pair in values.windows(2) {
            let ok = if ascending {
                pair[1] > pair[0]
            } else {
                pair[1] < pair[0]
            };
            if !ok {
                return Err(SpectrumError::NonMonotonicAxis);
            }
        }
    }
    Ok(())
}

fn convert_scalar(
    value: f64,
    from: SpectralUnit,
    to: SpectralUnit,
    rest: Option<SpectralCoord>,
    doppler: Option<DopplerConvention>,
) -> Result<f64, SpectrumError> {
    if from == to {
        return Ok(value);
    }
    if from.is_velocity() && to.is_velocity() {
        let mps = from.velocity_to_mps(value)?;
        return to.velocity_from_mps(mps);
    }

    let freq_hz = if from.is_velocity() {
        let (Some(rest_coord), Some(conv)) = (rest, doppler) else {
            return Err(SpectrumError::MissingRestValue);
        };
        let rest_hz = rest_coord.rest_to_hz()?;
        let mps = from.velocity_to_mps(value)?;
        conv.velocity_mps_to_freq(mps, rest_hz)?
    } else {
        from.to_hz_direct(value)?
    };

    if to.is_velocity() {
        let (Some(rest_coord), Some(conv)) = (rest, doppler) else {
            return Err(SpectrumError::MissingRestValue);
        };
        let rest_hz = rest_coord.rest_to_hz()?;
        let mps = conv.freq_to_velocity_mps(freq_hz, rest_hz)?;
        to.velocity_from_mps(mps)
    } else {
        to.value_from_hz(freq_hz)
    }
}

fn convert_vector(
    values: &RVector,
    from: SpectralUnit,
    to: SpectralUnit,
    rest: Option<SpectralCoord>,
    doppler: Option<DopplerConvention>,
) -> Result<RVector, SpectrumError> {
    let mut out = RVector::zeros(values.len());
    for (i, &x) in values.iter().enumerate() {
        out[i] = convert_scalar(x, from, to, rest, doppler)?;
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use planetes_ext::types::RVector;

    use super::stitch_spectra;
    use super::{
        BaselineModel, DopplerConvention, ExtrapolationMode, FluxUnit, GaussianLsf, SpectralUnit,
        SpectrumError,
    };
    use super::{SpectralAxis, SpectralCoord, Spectrum};

    #[test]
    fn matches_doppler_radio_optical_and_relativistic_benchmarks() {
        // 12CO J=1-0 rest frequency 115.27120 GHz, measured 115.2832 GHz.
        let rest = SpectralCoord::from_ghz(115.271_20).unwrap();
        let measured = SpectralCoord::from_ghz(115.283_2).unwrap();

        let v_radio = measured
            .to_unit(
                SpectralUnit::KilometersPerSecond,
                Some(rest),
                Some(DopplerConvention::Radio),
            )
            .unwrap();
        assert!((v_radio.value() - (-31.209_092_088_918_45)).abs() < 1e-11);

        let v_optical = measured
            .to_unit(
                SpectralUnit::KilometersPerSecond,
                Some(rest),
                Some(DopplerConvention::Optical),
            )
            .unwrap();
        assert!((v_optical.value() - (-31.205_843_488_037_6)).abs() < 1e-11);

        let v_rel = measured
            .to_unit(
                SpectralUnit::KilometersPerSecond,
                Some(rest),
                Some(DopplerConvention::Relativistic),
            )
            .unwrap();
        assert!((v_rel.value() - (-31.207_467_619_402_163)).abs() < 1e-11);

        // Velocity -> frequency and wavelength under relativistic convention (1250 km/s).
        let vel = SpectralCoord::from_kms(1250.0).unwrap();
        let f_rel = vel
            .to_unit(
                SpectralUnit::GHz,
                Some(rest),
                Some(DopplerConvention::Relativistic),
            )
            .unwrap();
        assert!((f_rel.value() - 114.791_568_669_935_88).abs() < 1e-10);

        let lam_rel = vel
            .to_unit(
                SpectralUnit::Millimeter,
                Some(rest),
                Some(DopplerConvention::Relativistic),
            )
            .unwrap();
        assert!((lam_rel.value() - 2.611_624_368_179_892_3).abs() < 1e-12);

        // Domain errors.
        assert!(
            DopplerConvention::Radio
                .velocity_mps_to_freq(3.0e8, rest.to_hz(None, None).unwrap())
                .is_err()
        );
        assert!(
            DopplerConvention::Optical
                .velocity_mps_to_freq(-3.0e8, rest.to_hz(None, None).unwrap())
                .is_err()
        );
        assert!(
            DopplerConvention::Relativistic
                .velocity_mps_to_freq(3.0e8, rest.to_hz(None, None).unwrap())
                .is_err()
        );
    }

    #[test]
    fn computes_bin_edges_widths_and_converts_frequency_wavelength_wavenumber() {
        // Non-uniform centers: [100, 102, 106] GHz -> edges [99, 101, 104, 108], widths [2, 3, 4].
        let axis = SpectralAxis::from_centers(
            RVector::from_vec(vec![100.0, 102.0, 106.0]),
            SpectralUnit::GHz,
        )
        .unwrap();
        assert!(axis.is_ascending());
        let edges = axis.bin_edges().unwrap();
        assert_eq!(edges.as_slice().unwrap(), &[99.0, 101.0, 104.0, 108.0]);
        let widths = axis.channel_widths().unwrap();
        assert_eq!(widths.as_slice().unwrap(), &[2.0, 3.0, 4.0]);

        // Converting ascending GHz to micrometer produces a strictly descending wavelength axis.
        let um_axis = axis.to_unit(SpectralUnit::Micrometer, None, None).unwrap();
        assert!(!um_axis.is_ascending());
        let wn_axis = um_axis.to_unit(SpectralUnit::InvCm, None, None).unwrap();
        assert!(wn_axis.is_ascending());
        let back_ghz = wn_axis.to_unit(SpectralUnit::GHz, None, None).unwrap();
        for (a, b) in axis.values().iter().zip(back_ghz.values().iter()) {
            assert!((a - b).abs() < 1e-11);
        }

        // Explicit bin edges are preserved and transformed cleanly.
        let edge_axis = SpectralAxis::from_edges(
            RVector::from_vec(vec![1.0, 2.0, 4.0]),
            SpectralUnit::Micrometer,
        )
        .unwrap();
        assert_eq!(edge_axis.values().as_slice().unwrap(), &[1.5, 3.0]);
        assert_eq!(
            edge_axis.bin_edges().unwrap().as_slice().unwrap(),
            &[1.0, 2.0, 4.0]
        );
        assert_eq!(
            edge_axis.channel_widths().unwrap().as_slice().unwrap(),
            &[1.0, 2.0]
        );
    }

    #[test]
    fn constructs_validates_slices_and_reorders_spectrum() {
        let rest = SpectralCoord::from_ghz(230.538).unwrap();
        let axis = SpectralAxis::from_centers(
            RVector::from_vec(vec![230.542, 230.540, 230.538, 230.536]),
            SpectralUnit::GHz,
        )
        .unwrap()
        .with_rest(rest, DopplerConvention::Radio)
        .unwrap();

        let flux = RVector::from_vec(vec![0.1, 1.5, f64::NAN, 0.2]);
        let sigma = RVector::from_vec(vec![0.02, 0.02, 0.02, 0.02]);
        let mask = vec![false, false, false, true];

        let spec = Spectrum::new(axis, flux, FluxUnit::JyPerBeam)
            .unwrap()
            .with_uncertainty(sigma)
            .unwrap()
            .with_mask(mask)
            .unwrap();

        assert!(!spec.spectral_axis().is_ascending());
        assert!(!spec.is_masked(0));
        assert!(spec.is_masked(2)); // NaN flux counts as masked.
        assert!(spec.is_masked(3)); // Explicit mask.

        // Convert to radio velocity (km/s): descending frequency becomes ascending velocity!
        let vel_spec = spec
            .with_spectral_unit(SpectralUnit::KilometersPerSecond, None, None)
            .unwrap();
        assert!(vel_spec.spectral_axis().is_ascending());
        assert!(vel_spec.spectral_axis().values()[2].abs() < 1e-12);

        // Ascending reorder on descending frequency spectrum reverses all aligned arrays.
        let asc = spec.ascending();
        assert!(asc.spectral_axis().is_ascending());
        assert!((asc.flux()[0] - 0.2).abs() < 1e-15);
        assert!(asc.is_masked(0));
        assert!(asc.is_masked(1));

        // Slab extraction preserves descending order and aligned mask/uncertainty.
        let slab = spec.slab(230.537, 230.541).unwrap();
        assert_eq!(slab.len(), 2);
        assert_eq!(
            slab.spectral_axis().values().as_slice().unwrap(),
            &[230.540, 230.538]
        );
        assert!(slab.is_masked(1));
        assert!(matches!(
            spec.slab(231.0, 232.0),
            Err(SpectrumError::EmptySlab { .. })
        ));

        // Validation errors.
        assert_eq!(
            SpectralAxis::from_centers(RVector::from_vec(vec![1.0, 3.0, 2.0]), SpectralUnit::GHz),
            Err(SpectrumError::NonMonotonicAxis)
        );
        assert!(matches!(
            spec.clone()
                .with_uncertainty(RVector::from_vec(vec![0.1, -0.1, 0.1, 0.1])),
            Err(SpectrumError::InvalidUncertainty)
        ));
    }

    #[test]
    fn resamples_flux_conservingly_with_exact_overlap_and_extrapolation_modes() {
        // Non-uniform input grid: centers [2, 4, 12, 16, 20] nm -> edges [1, 3, 8, 14, 18, 22].
        let in_axis = SpectralAxis::from_centers(
            RVector::from_vec(vec![2.0, 4.0, 12.0, 16.0, 20.0]),
            SpectralUnit::Nanometer,
        )
        .unwrap();
        let in_flux = RVector::from_vec(vec![1.0, 3.0, 7.0, 6.0, 20.0]);
        let in_unc = RVector::from_vec(vec![0.5, 0.5, 0.5, 0.5, 0.5]);
        let spec = Spectrum::new(in_axis, in_flux, FluxUnit::MilliJy)
            .unwrap()
            .with_uncertainty(in_unc)
            .unwrap();

        let target = SpectralAxis::from_centers(
            RVector::from_vec(vec![1.0, 5.0, 9.0, 13.0, 14.0, 17.0, 21.0, 22.0, 23.0]),
            SpectralUnit::Nanometer,
        )
        .unwrap();

        let nan_res = spec
            .resample_flux_conserving(&target, ExtrapolationMode::NanFill)
            .unwrap();
        assert!(nan_res.is_masked(0));
        assert!(nan_res.is_masked(7));
        assert!(nan_res.is_masked(8));
        let expected_interior = [3.0, 6.0, 7.0, 6.25, 10.0, 20.0];
        for (k, &exp) in expected_interior.iter().enumerate() {
            assert!((nan_res.flux()[k + 1] - exp).abs() < 1e-12);
        }

        // Exact flux conservation on matching outer bin edges [1, 22] with arbitrary interior edges.
        let exact_target = SpectralAxis::from_edges(
            RVector::from_vec(vec![1.0, 5.5, 11.0, 15.0, 22.0]),
            SpectralUnit::Nanometer,
        )
        .unwrap();
        let conserved = spec
            .resample_flux_conserving(&exact_target, ExtrapolationMode::Truncate)
            .unwrap();
        let in_widths = spec.spectral_axis().channel_widths().unwrap();
        let out_widths = conserved.spectral_axis().channel_widths().unwrap();
        let in_integral: f64 = spec
            .flux()
            .iter()
            .zip(in_widths.iter())
            .map(|(f, w)| f * w)
            .sum();
        let out_integral: f64 = conserved
            .flux()
            .iter()
            .zip(out_widths.iter())
            .map(|(f, w)| f * w)
            .sum();
        assert!((in_integral - out_integral).abs() < 1e-12);

        // Variance propagation: combining two equal-width bins with sigma = 0.5 yields 0.5 / sqrt(2).
        let u_axis = SpectralAxis::from_edges(
            RVector::from_vec(vec![0.0, 1.0, 2.0, 3.0, 4.0]),
            SpectralUnit::KilometersPerSecond,
        )
        .unwrap();
        let u_spec = Spectrum::new(
            u_axis,
            RVector::from_vec(vec![2.0, 4.0, 6.0, 8.0]),
            FluxUnit::Jy,
        )
        .unwrap()
        .with_uncertainty(RVector::from_vec(vec![0.5, 0.5, 0.5, 0.5]))
        .unwrap();
        let coarse = SpectralAxis::from_edges(
            RVector::from_vec(vec![0.0, 2.0, 4.0]),
            SpectralUnit::KilometersPerSecond,
        )
        .unwrap();
        let rebinned = u_spec
            .resample_flux_conserving(&coarse, ExtrapolationMode::Truncate)
            .unwrap();
        assert!((rebinned.flux()[0] - 3.0).abs() < 1e-12);
        assert!((rebinned.flux()[1] - 7.0).abs() < 1e-12);
        assert!((rebinned.uncertainty().unwrap()[0] - 0.5 / 2.0_f64.sqrt()).abs() < 1e-12);

        // ZeroFill and descending target order.
        let zero_res = spec
            .resample_flux_conserving(&target.reversed(), ExtrapolationMode::ZeroFill)
            .unwrap();
        assert!(!zero_res.spectral_axis().is_ascending());
        assert_eq!(zero_res.flux()[0], 0.0);
        assert_eq!(zero_res.flux()[8], 0.0);
        assert!((zero_res.flux()[7] - 3.0).abs() < 1e-12);
    }

    #[test]
    fn smooths_and_convolves_gaussian_lsf_with_constant_and_variable_r() {
        // Analytic Gaussian-with-Gaussian convolution: sigma_out = sqrt(sigma_line^2 + sigma_lsf^2).
        let n = 401;
        let v = RVector::linspace(-20.0, 20.0, n);
        let sigma_line = 1.5_f64;
        let sigma_lsf = 2.0_f64;
        let flux = v.mapv(|x| (-0.5 * (x / sigma_line).powi(2)).exp());
        let sigma_in = RVector::from_elem(n, 0.1);

        let axis = SpectralAxis::from_centers(v.clone(), SpectralUnit::KilometersPerSecond).unwrap();
        let spec = Spectrum::new(axis, flux, FluxUnit::Jy)
            .unwrap()
            .with_uncertainty(sigma_in)
            .unwrap();

        let smoothed = spec
            .smooth_gaussian(GaussianLsf::ConstantSigma(sigma_lsf))
            .unwrap();

        let expected_sigma = sigma_line.hypot(sigma_lsf);
        let expected_peak = sigma_line / expected_sigma;
        let mid = n / 2;
        assert!((smoothed.flux()[mid] - expected_peak).abs() < 1e-5);

        // Integrated flux conserved and noise strictly reduced by smoothing.
        let w = spec.spectral_axis().channel_widths().unwrap();
        let area_in: f64 = spec.flux().iter().zip(w.iter()).map(|(f, dw)| f * dw).sum();
        let area_out: f64 = smoothed
            .flux()
            .iter()
            .zip(w.iter())
            .map(|(f, dw)| f * dw)
            .sum();
        assert!((area_in - area_out).abs() / area_in < 1e-5);
        assert!(smoothed.uncertainty().unwrap()[mid] < 0.04);

        // Variable-R LSF on a wavelength grid: R(lambda) increases with lambda -> narrower line at redder lambda.
        let lam = RVector::linspace(10.0, 20.0, 1001);
        let lam_axis = SpectralAxis::from_centers(lam.clone(), SpectralUnit::Micrometer).unwrap();
        let lines = lam.mapv(|l| {
            let g1 = (-0.5 * ((l - 12.0) / 0.01).powi(2)).exp();
            let g2 = (-0.5 * ((l - 18.0) / 0.01).powi(2)).exp();
            g1 + g2
        });
        let ir_spec = Spectrum::new(lam_axis, lines, FluxUnit::Jy).unwrap();
        let r_fn = |l: f64| 100.0 * l;
        let conv = ir_spec
            .smooth_gaussian(GaussianLsf::VariableR(&r_fn))
            .unwrap();
        // Since R(l) = 100 * l, FWHM = l / R(l) = 0.01 um is constant across both lines!
        let peak_12 = conv.flux()[200];
        let peak_18 = conv.flux()[800];
        assert!((peak_12 - peak_18).abs() / peak_12 < 1e-4);

        // Resolving power R is rejected on velocity axes.
        assert!(matches!(
            spec.smooth_gaussian(GaussianLsf::ConstantR(1000.0)),
            Err(SpectrumError::InvalidLsf(_))
        ));
    }

    #[test]
    fn stitches_overlapping_and_gapped_spectral_windows() {
        // Two overlapping frequency windows [10, 11] and [10.5, 11.5]:
        // higher frequency (shorter wavelength) owns [10.5, 11.0], total union width = 1.5.
        let a1 = SpectralAxis::from_edges(RVector::from_vec(vec![10.0, 11.0]), SpectralUnit::GHz)
            .unwrap();
        let s1 = Spectrum::new(a1, RVector::from_vec(vec![2.0]), FluxUnit::Jy).unwrap();
        let a2 = SpectralAxis::from_edges(RVector::from_vec(vec![10.5, 11.5]), SpectralUnit::GHz)
            .unwrap();
        let s2 = Spectrum::new(a2, RVector::from_vec(vec![5.0]), FluxUnit::Jy).unwrap();

        let stitched = stitch_spectra(&[&s1, &s2]).unwrap();
        assert_eq!(
            stitched.spectral_axis().bin_edges().unwrap().as_slice().unwrap(),
            &[10.0, 10.5, 11.5]
        );
        assert_eq!(stitched.flux().as_slice().unwrap(), &[2.0, 5.0]);
        let total_width: f64 = stitched.spectral_axis().channel_widths().unwrap().sum();
        assert!((total_width - 1.5).abs() < 1e-12);

        // Gapped windows preserve the gap as a masked NaN bin.
        let a3 = SpectralAxis::from_edges(RVector::from_vec(vec![13.0, 14.0]), SpectralUnit::GHz)
            .unwrap();
        let s3 = Spectrum::new(a3, RVector::from_vec(vec![7.0]), FluxUnit::Jy).unwrap();
        let gapped = stitch_spectra(&[&s1, &s3]).unwrap();
        assert_eq!(gapped.len(), 3);
        assert_eq!(
            gapped.spectral_axis().bin_edges().unwrap().as_slice().unwrap(),
            &[10.0, 11.0, 13.0, 14.0]
        );
        assert!(!gapped.is_masked(0));
        assert!(gapped.is_masked(1));
        assert!(!gapped.is_masked(2));
        assert_eq!(gapped.flux()[0], 2.0);
        assert_eq!(gapped.flux()[2], 7.0);
    }

    #[test]
    fn estimates_continuum_baselines_replaces_continuum_and_measures_noise() {
        // Linear continuum (2.0 + 0.3 * v) plus a Gaussian emission line centered at v = 0.
        let n = 101;
        let v = RVector::linspace(-25.0, 25.0, n);
        let true_cont = v.mapv(|x| 2.0 + 0.3 * x);
        let line = v.mapv(|x| 5.0 * (-0.5 * (x / 1.5).powi(2)).exp());
        let total = &true_cont + &line;

        let axis = SpectralAxis::from_centers(v, SpectralUnit::KilometersPerSecond).unwrap();
        let spec = Spectrum::new(axis, total, FluxUnit::Jy).unwrap();

        let line_free = [(-25.0, -10.0), (10.0, 25.0)];
        let poly_cont = spec
            .estimate_continuum(BaselineModel::Polynomial(1), Some(&line_free))
            .unwrap();
        for (est, truth) in poly_cont.iter().zip(true_cont.iter()) {
            assert!((est - truth).abs() < 1e-6);
        }

        let end_cont = spec
            .estimate_continuum(BaselineModel::LinearEndpoints, None)
            .unwrap();
        for (est, truth) in end_cont.iter().zip(true_cont.iter()) {
            assert!((est - truth).abs() < 1e-6);
        }

        // Subtracted spectrum has ~0 RMS in line-free windows.
        let sub = spec
            .subtract_continuum(BaselineModel::Polynomial(1), Some(&line_free))
            .unwrap();
        assert!(sub.estimate_rms(Some(&line_free)).unwrap() < 1e-6);
        assert!(sub.estimate_mad_std(Some(&line_free)).unwrap() < 1e-6);

        // replace_continuum: constant traced continuum 5.0 replaced by linear ramp [4.0, 12.0].
        let a5 = SpectralAxis::from_centers(
            RVector::from_vec(vec![-2.0, -1.0, 0.0, 1.0, 2.0]),
            SpectralUnit::KilometersPerSecond,
        )
        .unwrap();
        let s5 = Spectrum::new(
            a5,
            RVector::from_vec(vec![5.0, 6.0, 8.0, 6.0, 5.0]),
            FluxUnit::Jy,
        )
        .unwrap();
        let (rep, cont) = s5.replace_continuum(5.0, 4.0, 12.0);
        assert_eq!(cont.as_slice().unwrap(), &[4.0, 6.0, 8.0, 10.0, 12.0]);
        assert_eq!(rep.flux().as_slice().unwrap(), &[4.0, 7.0, 11.0, 11.0, 12.0]);

        // Constant-amplitude alternating noise +/- 0.5 has exact RMS = 0.5 and MAD std ~ 0.7413.
        let noise_flux = RVector::from_vec(vec![-0.5, 0.5, -0.5, 0.5, -0.5, 0.5]);
        let noise_axis = SpectralAxis::from_centers(
            RVector::linspace(0.0, 5.0, 6),
            SpectralUnit::KilometersPerSecond,
        )
        .unwrap();
        let noise_spec = Spectrum::new(noise_axis, noise_flux, FluxUnit::Jy).unwrap();
        assert!((noise_spec.estimate_rms(None).unwrap() - 0.5).abs() < 1e-12);
        assert!((noise_spec.estimate_mad_std(None).unwrap() - 0.5 * 1.482_602_218_505_602).abs() < 1e-12);
    }

    #[test]
    fn measures_line_flux_centroid_width_fwhm_and_uncertainties() {
        let n = 401;
        let v = RVector::linspace(-20.0, 20.0, n);
        let center = 2.3_f64;
        let sigma = 1.8_f64;
        let amp = 4.0_f64;
        let flux = v.mapv(|x| amp * (-0.5 * ((x - center) / sigma).powi(2)).exp());
        let unc = RVector::from_elem(n, 0.05);

        let axis = SpectralAxis::from_centers(v, SpectralUnit::KilometersPerSecond).unwrap();
        let spec = Spectrum::new(axis, flux, FluxUnit::Jy)
            .unwrap()
            .with_uncertainty(unc)
            .unwrap();

        let expected_area = amp * sigma * (2.0 * std::f64::consts::PI).sqrt();
        let int_flux = spec.integrated_flux().unwrap();
        assert!((int_flux.value - expected_area).abs() / expected_area < 1e-6);
        let expected_area_unc = 0.05 * 0.1 * super::usize_to_f64(n).sqrt();
        assert!((int_flux.uncertainty.unwrap() - expected_area_unc).abs() < 1e-12);

        let trap = spec.integrated_flux_trapezoidal().unwrap();
        assert!((trap.value - expected_area).abs() / expected_area < 1e-6);

        let mu = spec.centroid().unwrap().unwrap();
        assert!((mu.value - center).abs() < 1e-6);
        let expected_mu_unc = {
            let s2: f64 = spec
                .spectral_axis()
                .values()
                .iter()
                .map(|&xi| ((xi - mu.value) * 0.1 * 0.05).powi(2))
                .sum();
            s2.sqrt() / int_flux.value
        };
        assert!((mu.uncertainty.unwrap() - expected_mu_unc).abs() < 1e-12);

        let width = spec.gaussian_sigma_width().unwrap().unwrap();
        assert!((width.value - sigma).abs() < 1e-5);
        let expected_w_unc = {
            let s2: f64 = spec
                .spectral_axis()
                .values()
                .iter()
                .map(|&xi| (((xi - mu.value).powi(2) - width.value.powi(2)) * 0.1 * 0.05).powi(2))
                .sum();
            s2.sqrt() / (2.0 * width.value * int_flux.value)
        };
        assert!((width.uncertainty.unwrap() - expected_w_unc).abs() < 1e-12);

        let g_fwhm = spec.gaussian_fwhm().unwrap().unwrap();
        let expected_fwhm = sigma * crate::constants::SIGMA_TO_FWHM;
        assert!((g_fwhm.value - expected_fwhm).abs() < 1e-4);

        let direct_fwhm = spec.fwhm().unwrap().unwrap();
        assert!((direct_fwhm - expected_fwhm).abs() < 5e-3);

        // Zero net flux (equal emission + absorption) returns None for centroid and sigma width.
        let z_axis = SpectralAxis::from_centers(
            RVector::from_vec(vec![-2.0, -1.0, 1.0, 2.0]),
            SpectralUnit::KilometersPerSecond,
        )
        .unwrap();
        let z_spec = Spectrum::new(
            z_axis,
            RVector::from_vec(vec![1.0, 2.0, -2.0, -1.0]),
            FluxUnit::Jy,
        )
        .unwrap();
        assert_eq!(z_spec.centroid().unwrap(), None);
        assert_eq!(z_spec.gaussian_sigma_width().unwrap(), None);
    }
}
