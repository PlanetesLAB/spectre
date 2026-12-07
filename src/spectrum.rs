//! One-dimensional spectra, spectral axes, Doppler conversions, resampling, smoothing,
//! and line measurements.

use codata::SPEED_OF_LIGHT_IN_VACUUM;
use planetes_ext::types::RVector;
use thiserror::Error;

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

    use super::{DopplerConvention, FluxUnit, SpectralUnit, SpectrumError};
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
}
