//! Elliptical Gaussian beam geometry, convolution, deconvolution, common beam, kernels,
//! photometric conversions, and FITS metadata I/O.

mod fits;

#[cfg(feature = "serde")]
use std::borrow::Cow;
use std::f64::consts::PI;
#[cfg(feature = "serde")]
use std::fmt;
use std::ops::{Add, Div, Mul, Neg, Sub};

use codata::{BOLTZMANN_CONSTANT, SPEED_OF_LIGHT_IN_VACUUM};
use fitsio::errors::Error as FitsioError;
use planetes_ext::physics::Blackbody;
use planetes_ext::types::RMatrix;
#[cfg(feature = "serde")]
use serde::de;
#[cfg(feature = "serde")]
use serde::de::{MapAccess, Visitor};
#[cfg(feature = "serde")]
use serde::ser::SerializeStruct;
#[cfg(feature = "serde")]
use serde::{Deserialize, Deserializer, Serialize, Serializer};
use thiserror::Error;

use crate::constants::{FWHM_TO_AREA, SIGMA_TO_FWHM};

pub use fits::FitsBeam;
pub use fits::{read_fits_beams_hdu, read_fits_beams_path, write_fits_beams_table};

const DEG_TO_RAD: f64 = PI / 180.0;
const ARCMIN_TO_RAD: f64 = PI / (180.0 * 60.0);
const ARCSEC_TO_RAD: f64 = PI / (180.0 * 3600.0);
const MAS_TO_RAD: f64 = ARCSEC_TO_RAD * 1e-3;
const DEG2_TO_SR: f64 = DEG_TO_RAD * DEG_TO_RAD;
const ARCSEC2_TO_SR: f64 = ARCSEC_TO_RAD * ARCSEC_TO_RAD;
const MAS2_TO_SR: f64 = MAS_TO_RAD * MAS_TO_RAD;
const JY_TO_SI: f64 = 1e-26;
const JY_TO_CGS: f64 = 1e-23;
const MJY_TO_JY: f64 = 1e6;

/// Errors returned when constructing or operating on a [`Beam`].
#[derive(Debug, Error, PartialEq)]
pub enum BeamError {
    #[error(
        "beam axes must be finite and nonnegative (major = {major_rad} rad, minor = {minor_rad} rad)"
    )]
    InvalidAxis { major_rad: f64, minor_rad: f64 },

    #[error("beam position angle must be finite ({pa_rad} rad)")]
    InvalidPositionAngle { pa_rad: f64 },

    #[error("beam solid angle must be finite and nonnegative ({area_sr} sr)")]
    InvalidArea { area_sr: f64 },

    #[error("minor axis ({} arcsec) exceeds major axis ({} arcsec)", minor.as_arcsec(), major.as_arcsec())]
    MinorGreaterThanMajor { minor: Angle, major: Angle },

    #[error("beam could not be deconvolved")]
    UnresolvedDeconvolution,

    #[error("cannot compute a common beam from an empty slice")]
    EmptyBeamSet,

    #[error("failed to solve for a common enclosing beam")]
    CommonBeamFailed,

    #[error("invalid beam kernel specification: {0}")]
    InvalidKernelSpec(&'static str),

    #[error("beam has zero solid angle")]
    ZeroBeamArea,

    #[error("frequency must be positive and finite ({freq_hz} Hz)")]
    InvalidFrequency { freq_hz: f64 },

    #[error("invalid photometric input: {0}")]
    InvalidPhotometry(&'static str),

    #[error("no BMAJ header keyword or beam HISTORY entry found in FITS HDU")]
    MissingFitsBeam,

    #[error("unsupported FITS angular unit `{0}`")]
    UnsupportedFitsUnit(String),

    #[error("FITS error: {0}")]
    Fits(String),
}

impl From<FitsioError> for BeamError {
    fn from(err: FitsioError) -> Self {
        Self::Fits(err.to_string())
    }
}

/// Plane angle stored canonically in radians.
#[derive(Clone, Copy, Debug, Default, PartialEq, PartialOrd)]
pub struct Angle(f64);

impl Angle {
    /// Constructs an angle from radians ($\mathrm{rad}$).
    #[must_use]
    pub const fn from_rad(value: f64) -> Self {
        Self(value)
    }

    /// Constructs an angle from degrees ($\mathrm{deg}$).
    #[must_use]
    pub const fn from_deg(value: f64) -> Self {
        Self(value * DEG_TO_RAD)
    }

    /// Constructs an angle from arcminutes ($\mathrm{arcmin}$).
    #[must_use]
    pub const fn from_arcmin(value: f64) -> Self {
        Self(value * ARCMIN_TO_RAD)
    }

    /// Constructs an angle from arcseconds ($\mathrm{arcsec}$).
    #[must_use]
    pub const fn from_arcsec(value: f64) -> Self {
        Self(value * ARCSEC_TO_RAD)
    }

    /// Constructs an angle from milliarcseconds ($\mathrm{mas}$).
    #[must_use]
    pub const fn from_mas(value: f64) -> Self {
        Self(value * MAS_TO_RAD)
    }

    /// Returns the angle in radians ($\mathrm{rad}$).
    #[must_use]
    pub const fn as_rad(self) -> f64 {
        self.0
    }

    /// Returns the angle in degrees ($\mathrm{deg}$).
    #[must_use]
    pub const fn as_deg(self) -> f64 {
        self.0 / DEG_TO_RAD
    }

    /// Returns the angle in arcminutes ($\mathrm{arcmin}$).
    #[must_use]
    pub const fn as_arcmin(self) -> f64 {
        self.0 / ARCMIN_TO_RAD
    }

    /// Returns the angle in arcseconds ($\mathrm{arcsec}$).
    #[must_use]
    pub const fn as_arcsec(self) -> f64 {
        self.0 / ARCSEC_TO_RAD
    }

    /// Returns the angle in milliarcseconds ($\mathrm{mas}$).
    #[must_use]
    pub const fn as_mas(self) -> f64 {
        self.0 / MAS_TO_RAD
    }

    /// Returns $\sin(\theta)$.
    #[must_use]
    pub fn sin(self) -> f64 {
        self.0.sin()
    }

    /// Returns $\cos(\theta)$.
    #[must_use]
    pub fn cos(self) -> f64 {
        self.0.cos()
    }

    /// Returns $|\theta|$.
    #[must_use]
    pub const fn abs(self) -> Self {
        Self(self.0.abs())
    }

    /// Returns whether the stored angle is finite.
    #[must_use]
    pub const fn is_finite(self) -> bool {
        self.0.is_finite()
    }

    /// Wraps an undirected orientation angle into $[0, \pi)$.
    #[must_use]
    pub fn rem_euclid_pi(self) -> Self {
        Self(self.0.rem_euclid(PI))
    }

    /// Shortest angular difference modulo $\pi$, in $[0, \pi / 2]$.
    ///
    /// Appropriate for comparing elliptical position angles, where $\phi$ and $\phi + \pi$
    /// represent the same orientation.
    #[must_use]
    pub fn pa_diff(self, other: Self) -> Self {
        let diff = (self.0 - other.0).rem_euclid(PI);
        Self(diff.min(PI - diff))
    }
}

impl Add for Angle {
    type Output = Self;

    fn add(self, rhs: Self) -> Self::Output {
        Self(self.0 + rhs.0)
    }
}

impl Sub for Angle {
    type Output = Self;

    fn sub(self, rhs: Self) -> Self::Output {
        Self(self.0 - rhs.0)
    }
}

impl Neg for Angle {
    type Output = Self;

    fn neg(self) -> Self::Output {
        Self(-self.0)
    }
}

impl Mul<f64> for Angle {
    type Output = Self;

    fn mul(self, rhs: f64) -> Self::Output {
        Self(self.0 * rhs)
    }
}

impl Mul<Angle> for f64 {
    type Output = Angle;

    fn mul(self, rhs: Angle) -> Self::Output {
        Angle(self * rhs.0)
    }
}

impl Div<f64> for Angle {
    type Output = Self;

    fn div(self, rhs: f64) -> Self::Output {
        Self(self.0 / rhs)
    }
}

/// Solid angle stored canonically in steradians ($\mathrm{sr}$).
#[derive(Clone, Copy, Debug, Default, PartialEq, PartialOrd)]
pub struct SolidAngle(f64);

impl SolidAngle {
    /// Constructs a solid angle from steradians ($\mathrm{sr}$).
    #[must_use]
    pub const fn from_sr(value: f64) -> Self {
        Self(value)
    }

    /// Constructs a solid angle from square degrees ($\mathrm{deg}^2$).
    #[must_use]
    pub const fn from_deg2(value: f64) -> Self {
        Self(value * DEG2_TO_SR)
    }

    /// Constructs a solid angle from square arcseconds ($\mathrm{arcsec}^2$).
    #[must_use]
    pub const fn from_arcsec2(value: f64) -> Self {
        Self(value * ARCSEC2_TO_SR)
    }

    /// Constructs a solid angle from square milliarcseconds ($\mathrm{mas}^2$).
    #[must_use]
    pub const fn from_mas2(value: f64) -> Self {
        Self(value * MAS2_TO_SR)
    }

    /// Returns the solid angle in steradians ($\mathrm{sr}$).
    #[must_use]
    pub const fn as_sr(self) -> f64 {
        self.0
    }

    /// Returns the solid angle in square degrees ($\mathrm{deg}^2$).
    #[must_use]
    pub const fn as_deg2(self) -> f64 {
        self.0 / DEG2_TO_SR
    }

    /// Returns the solid angle in square arcseconds ($\mathrm{arcsec}^2$).
    #[must_use]
    pub const fn as_arcsec2(self) -> f64 {
        self.0 / ARCSEC2_TO_SR
    }

    /// Returns the solid angle in square milliarcseconds ($\mathrm{mas}^2$).
    #[must_use]
    pub const fn as_mas2(self) -> f64 {
        self.0 / MAS2_TO_SR
    }

    /// Returns whether the stored solid angle is finite.
    #[must_use]
    pub const fn is_finite(self) -> bool {
        self.0.is_finite()
    }
}

/// Convention used to convert between specific intensity and brightness temperature.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BrightnessConvention {
    /// Linear Rayleigh-Jeans approximation:
    /// $T_{\mathrm{b}} = \frac{c^2}{2 k_{\mathrm{B}} \nu^2} I_\nu$.
    RayleighJeans,
    /// Full Planck inversion extended antisymmetrically around zero so noisy maps
    /// with negative intensities remain well-defined:
    /// $T_{\mathrm{b}} = \operatorname{sgn}(I_\nu) \frac{h \nu}{k_{\mathrm{B}} \ln\!\left(1 + \frac{2 h \nu^3}{c^2 |I_\nu|}\right)}$,
    /// with $0 \mapsto 0$.
    Planck,
}

/// Specific intensity (surface brightness) stored canonically in $\mathrm{Jy\ sr}^{-1}$.
#[derive(Clone, Copy, Debug, Default, PartialEq, PartialOrd)]
pub struct SurfaceBrightness(f64);

impl SurfaceBrightness {
    /// Constructs a surface brightness from $\mathrm{Jy\ sr}^{-1}$.
    #[must_use]
    pub const fn from_jy_per_sr(value: f64) -> Self {
        Self(value)
    }

    /// Constructs a surface brightness from $\mathrm{MJy\ sr}^{-1}$.
    #[must_use]
    pub const fn from_mjy_per_sr(value: f64) -> Self {
        Self(value * MJY_TO_JY)
    }

    /// Constructs a surface brightness from $\mathrm{Jy\ arcsec}^{-2}$.
    #[must_use]
    pub const fn from_jy_per_arcsec2(value: f64) -> Self {
        Self(value / ARCSEC2_TO_SR)
    }

    /// Constructs a surface brightness from CGS specific intensity
    /// ($\mathrm{erg\ s}^{-1}\ \mathrm{cm}^{-2}\ \mathrm{Hz}^{-1}\ \mathrm{sr}^{-1}$).
    #[must_use]
    pub const fn from_cgs(value: f64) -> Self {
        Self(value / JY_TO_CGS)
    }

    /// Constructs a surface brightness from a flux density per beam ($\mathrm{Jy\ beam}^{-1}$):
    /// $I_\nu = S_\nu / \Omega_{\mathrm{beam}}$.
    ///
    /// # Errors
    /// Returns [`BeamError::ZeroBeamArea`] if `beam` is pointlike.
    pub fn from_jy_per_beam(flux_jy_per_beam: f64, beam: Beam) -> Result<Self, BeamError> {
        let omega = beam.area().as_sr();
        if omega <= 0.0 {
            return Err(BeamError::ZeroBeamArea);
        }
        Ok(Self(flux_jy_per_beam / omega))
    }

    /// Constructs a surface brightness from a flux density per pixel ($\mathrm{Jy\ pixel}^{-1}$):
    /// $I_\nu = S_{\nu,\mathrm{pix}} / \Omega_{\mathrm{pix}}$.
    ///
    /// # Errors
    /// Returns [`BeamError::InvalidArea`] if `pixel_area` is non-positive or non-finite.
    pub fn from_jy_per_pixel(
        flux_jy_per_pixel: f64,
        pixel_area: SolidAngle,
    ) -> Result<Self, BeamError> {
        let omega = pixel_area.as_sr();
        if !omega.is_finite() || omega <= 0.0 {
            return Err(BeamError::InvalidArea { area_sr: omega });
        }
        Ok(Self(flux_jy_per_pixel / omega))
    }

    /// Constructs a surface brightness from a brightness temperature $T_{\mathrm{b}}$ in $\mathrm{K}$
    /// at frequency `freq_hz` ($\mathrm{Hz}$) under the specified [`BrightnessConvention`].
    ///
    /// # Errors
    /// Returns [`BeamError::InvalidFrequency`] if `freq_hz` is non-positive or non-finite.
    pub fn from_brightness_temperature(
        temp_k: f64,
        freq_hz: f64,
        convention: BrightnessConvention,
    ) -> Result<Self, BeamError> {
        validate_frequency_hz(freq_hz)?;
        let intensity_jy_per_sr = match convention {
            BrightnessConvention::RayleighJeans => {
                let c2 = SPEED_OF_LIGHT_IN_VACUUM * SPEED_OF_LIGHT_IN_VACUUM;
                (2.0 * BOLTZMANN_CONSTANT * temp_k * freq_hz * freq_hz / c2) / JY_TO_SI
            }
            BrightnessConvention::Planck => {
                let mag_cgs = Blackbody::new(temp_k.abs()).b_nu(freq_hz);
                let signed_cgs = if temp_k >= 0.0 { mag_cgs } else { -mag_cgs };
                signed_cgs / JY_TO_CGS
            }
        };
        Ok(Self(intensity_jy_per_sr))
    }

    /// Constructs a surface brightness from a dimensionless flux contrast
    /// $C = I_\nu \Omega / F_\star$, stellar flux density `star_flux_jy` ($\mathrm{Jy}$),
    /// and resolution-element or pixel solid angle `solid_angle`.
    ///
    /// # Errors
    /// Returns [`BeamError::InvalidPhotometry`] if `star_flux_jy` is non-positive or non-finite,
    /// or [`BeamError::InvalidArea`] if `solid_angle` is non-positive or non-finite.
    pub fn from_contrast(
        contrast: f64,
        star_flux_jy: f64,
        solid_angle: SolidAngle,
    ) -> Result<Self, BeamError> {
        validate_star_flux(star_flux_jy)?;
        let omega = solid_angle.as_sr();
        if !omega.is_finite() || omega <= 0.0 {
            return Err(BeamError::InvalidArea { area_sr: omega });
        }
        Ok(Self(contrast * star_flux_jy / omega))
    }

    /// Constructs a surface brightness from a scattered-light surface brightness contrast
    /// $I_\nu / F_\star$ in $\mathrm{arcsec}^{-2}$ and stellar flux density `star_flux_jy`
    /// ($\mathrm{Jy}$).
    ///
    /// # Errors
    /// Returns [`BeamError::InvalidPhotometry`] if `star_flux_jy` is non-positive or non-finite.
    pub fn from_contrast_per_arcsec2(
        contrast_per_arcsec2: f64,
        star_flux_jy: f64,
    ) -> Result<Self, BeamError> {
        validate_star_flux(star_flux_jy)?;
        Ok(Self::from_jy_per_arcsec2(
            contrast_per_arcsec2 * star_flux_jy,
        ))
    }

    /// Returns the surface brightness in $\mathrm{Jy\ sr}^{-1}$.
    #[must_use]
    pub const fn as_jy_per_sr(self) -> f64 {
        self.0
    }

    /// Returns the surface brightness in $\mathrm{MJy\ sr}^{-1}$.
    #[must_use]
    pub const fn as_mjy_per_sr(self) -> f64 {
        self.0 / MJY_TO_JY
    }

    /// Returns the surface brightness in $\mathrm{Jy\ arcsec}^{-2}$.
    #[must_use]
    pub const fn as_jy_per_arcsec2(self) -> f64 {
        self.0 * ARCSEC2_TO_SR
    }

    /// Returns the surface brightness in CGS units
    /// ($\mathrm{erg\ s}^{-1}\ \mathrm{cm}^{-2}\ \mathrm{Hz}^{-1}\ \mathrm{sr}^{-1}$).
    #[must_use]
    pub const fn as_cgs(self) -> f64 {
        self.0 * JY_TO_CGS
    }

    /// Converts the surface brightness to flux density per beam ($\mathrm{Jy\ beam}^{-1}$):
    /// $S_\nu = I_\nu \Omega_{\mathrm{beam}}$.
    #[must_use]
    pub const fn as_jy_per_beam(self, beam: Beam) -> f64 {
        self.0 * beam.area().as_sr()
    }

    /// Converts the surface brightness to flux density per pixel ($\mathrm{Jy\ pixel}^{-1}$):
    /// $S_{\nu,\mathrm{pix}} = I_\nu \Omega_{\mathrm{pix}}$.
    #[must_use]
    pub const fn as_jy_per_pixel(self, pixel_area: SolidAngle) -> f64 {
        self.0 * pixel_area.as_sr()
    }

    /// Converts the surface brightness to brightness temperature $T_{\mathrm{b}}$ in $\mathrm{K}$
    /// at frequency `freq_hz` ($\mathrm{Hz}$) under the specified [`BrightnessConvention`].
    ///
    /// # Errors
    /// Returns [`BeamError::InvalidFrequency`] if `freq_hz` is non-positive or non-finite.
    pub fn to_brightness_temperature(
        self,
        freq_hz: f64,
        convention: BrightnessConvention,
    ) -> Result<f64, BeamError> {
        validate_frequency_hz(freq_hz)?;
        let temp_k = match convention {
            BrightnessConvention::RayleighJeans => {
                let c2 = SPEED_OF_LIGHT_IN_VACUUM * SPEED_OF_LIGHT_IN_VACUUM;
                (self.0 * JY_TO_SI) * c2 / (2.0 * BOLTZMANN_CONSTANT * freq_hz * freq_hz)
            }
            BrightnessConvention::Planck => {
                let i_cgs = self.as_cgs();
                let mag = Blackbody::temperature_nu(freq_hz, i_cgs.abs());
                if i_cgs >= 0.0 { mag } else { -mag }
            }
        };
        Ok(temp_k)
    }

    /// Returns the dimensionless flux contrast $C = I_\nu \Omega / F_\star$ over `solid_angle`
    /// relative to stellar flux density `star_flux_jy` ($\mathrm{Jy}$).
    ///
    /// # Errors
    /// Returns [`BeamError::InvalidPhotometry`] if `star_flux_jy` is non-positive or non-finite,
    /// or [`BeamError::InvalidArea`] if `solid_angle` is non-positive or non-finite.
    pub fn contrast(
        self,
        star_flux_jy: f64,
        solid_angle: SolidAngle,
    ) -> Result<f64, BeamError> {
        validate_star_flux(star_flux_jy)?;
        let omega = solid_angle.as_sr();
        if !omega.is_finite() || omega <= 0.0 {
            return Err(BeamError::InvalidArea { area_sr: omega });
        }
        Ok(self.0 * omega / star_flux_jy)
    }

    /// Returns the scattered-light surface brightness contrast $I_\nu / F_\star$
    /// in $\mathrm{arcsec}^{-2}$ relative to stellar flux density `star_flux_jy` ($\mathrm{Jy}$).
    ///
    /// # Errors
    /// Returns [`BeamError::InvalidPhotometry`] if `star_flux_jy` is non-positive or non-finite.
    pub fn contrast_per_arcsec2(self, star_flux_jy: f64) -> Result<f64, BeamError> {
        validate_star_flux(star_flux_jy)?;
        Ok(self.as_jy_per_arcsec2() / star_flux_jy)
    }
}

/// Converts a positive flux contrast ratio $C = F / F_\star$ to magnitude difference
/// $\Delta m = -2.5 \log_{10}(C)$.
///
/// # Errors
/// Returns [`BeamError::InvalidPhotometry`] if `contrast` is non-positive or non-finite.
pub fn contrast_to_delta_mag(contrast: f64) -> Result<f64, BeamError> {
    if !contrast.is_finite() || contrast <= 0.0 {
        return Err(BeamError::InvalidPhotometry(
            "contrast must be positive and finite to convert to delta magnitude",
        ));
    }
    Ok(-2.5 * contrast.log10())
}

/// Converts a magnitude difference $\Delta m$ to flux contrast ratio
/// $C = 10^{-0.4 \Delta m}$.
#[must_use]
pub fn delta_mag_to_contrast(delta_mag: f64) -> f64 {
    10.0_f64.powf(-0.4 * delta_mag)
}

fn validate_frequency_hz(freq_hz: f64) -> Result<(), BeamError> {
    if !freq_hz.is_finite() || freq_hz <= 0.0 {
        return Err(BeamError::InvalidFrequency { freq_hz });
    }
    Ok(())
}

fn validate_star_flux(star_flux_jy: f64) -> Result<(), BeamError> {
    if !star_flux_jy.is_finite() || star_flux_jy <= 0.0 {
        return Err(BeamError::InvalidPhotometry(
            "stellar flux density must be positive and finite",
        ));
    }
    Ok(())
}

/// Two-dimensional elliptical Gaussian beam parameterized by its $\mathrm{FWHM}$
/// major axis, $\mathrm{FWHM}$ minor axis, and position angle (measured East of North).
///
/// With the `serde` feature enabled, serializes and deserializes as
/// `{ major_arcsec, minor_arcsec, pa_deg }` (with `pa_deg` defaulting to $0^\circ$,
/// rejecting unknown fields and validating via [`Beam::new`]).
#[derive(Clone, Copy, Debug)]
pub struct Beam {
    major: Angle,
    minor: Angle,
    pa: Angle,
}

#[cfg(feature = "serde")]
impl Serialize for Beam {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        let mut state = serializer.serialize_struct("Beam", 3)?;
        state.serialize_field("major_arcsec", &self.major.as_arcsec())?;
        state.serialize_field("minor_arcsec", &self.minor.as_arcsec())?;
        state.serialize_field("pa_deg", &self.pa.as_deg())?;
        state.end()
    }
}

#[cfg(feature = "serde")]
impl<'de> Deserialize<'de> for Beam {
    fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        struct BeamVisitor;

        impl<'de> Visitor<'de> for BeamVisitor {
            type Value = Beam;

            fn expecting(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
                formatter.write_str("a beam with major_arcsec, minor_arcsec, and optional pa_deg")
            }

            fn visit_map<A: MapAccess<'de>>(self, mut map: A) -> Result<Self::Value, A::Error> {
                const FIELDS: &[&str] = &["major_arcsec", "minor_arcsec", "pa_deg"];
                let mut major_arcsec = None;
                let mut minor_arcsec = None;
                let mut pa_deg = None;

                while let Some(key) = map.next_key::<Cow<'de, str>>()? {
                    match key.as_ref() {
                        "major_arcsec" => {
                            if major_arcsec.replace(map.next_value()?).is_some() {
                                return Err(de::Error::duplicate_field("major_arcsec"));
                            }
                        }
                        "minor_arcsec" => {
                            if minor_arcsec.replace(map.next_value()?).is_some() {
                                return Err(de::Error::duplicate_field("minor_arcsec"));
                            }
                        }
                        "pa_deg" => {
                            if pa_deg.replace(map.next_value()?).is_some() {
                                return Err(de::Error::duplicate_field("pa_deg"));
                            }
                        }
                        other => return Err(de::Error::unknown_field(other, FIELDS)),
                    }
                }

                let major = major_arcsec.ok_or_else(|| de::Error::missing_field("major_arcsec"))?;
                let minor = minor_arcsec.ok_or_else(|| de::Error::missing_field("minor_arcsec"))?;
                let pa = pa_deg.unwrap_or(0.0);

                Beam::new(
                    Angle::from_arcsec(major),
                    Angle::from_arcsec(minor),
                    Angle::from_deg(pa),
                )
                .map_err(de::Error::custom)
            }
        }

        deserializer.deserialize_struct(
            "Beam",
            &["major_arcsec", "minor_arcsec", "pa_deg"],
            BeamVisitor,
        )
    }
}

impl Beam {
    /// Constructs an elliptical Gaussian beam from its $\mathrm{FWHM}$ major axis,
    /// $\mathrm{FWHM}$ minor axis, and position angle (measured East of North).
    ///
    /// # Errors
    /// Returns [`BeamError::InvalidAxis`] if either axis is negative or non-finite,
    /// [`BeamError::InvalidPositionAngle`] if `pa` is non-finite, or
    /// [`BeamError::MinorGreaterThanMajor`] if `minor > major`.
    pub fn new(major: Angle, minor: Angle, pa: Angle) -> Result<Self, BeamError> {
        if !major.is_finite() || !minor.is_finite() || major.as_rad() < 0.0 || minor.as_rad() < 0.0
        {
            return Err(BeamError::InvalidAxis {
                major_rad: major.as_rad(),
                minor_rad: minor.as_rad(),
            });
        }
        if !pa.is_finite() {
            return Err(BeamError::InvalidPositionAngle {
                pa_rad: pa.as_rad(),
            });
        }
        if minor > major {
            return Err(BeamError::MinorGreaterThanMajor { minor, major });
        }
        Ok(Self { major, minor, pa })
    }

    /// Constructs a circular Gaussian beam with the given $\mathrm{FWHM}$ and zero position angle.
    ///
    /// # Errors
    /// Returns [`BeamError::InvalidAxis`] if `fwhm` is negative or non-finite.
    pub fn circular(fwhm: Angle) -> Result<Self, BeamError> {
        Self::new(fwhm, fwhm, Angle::from_rad(0.0))
    }

    /// Constructs a circular Gaussian beam with the given effective solid angle
    /// $\Omega = \frac{\pi}{4 \ln 2} \theta^2$.
    ///
    /// # Errors
    /// Returns [`BeamError::InvalidArea`] if `area` is negative or non-finite.
    pub fn from_area(area: SolidAngle) -> Result<Self, BeamError> {
        if !area.is_finite() || area.as_sr() < 0.0 {
            return Err(BeamError::InvalidArea {
                area_sr: area.as_sr(),
            });
        }
        let fwhm = Angle::from_rad((area.as_sr() / FWHM_TO_AREA).sqrt());
        Self::circular(fwhm)
    }

    /// $\mathrm{FWHM}$ major axis.
    #[must_use]
    pub const fn major(self) -> Angle {
        self.major
    }

    /// $\mathrm{FWHM}$ minor axis.
    #[must_use]
    pub const fn minor(self) -> Angle {
        self.minor
    }

    /// Position angle of the major axis, measured East of North.
    #[must_use]
    pub const fn pa(self) -> Angle {
        self.pa
    }

    /// Gaussian standard deviation $\sigma_{\mathrm{maj}} = \theta_{\mathrm{maj}} / \sqrt{8 \ln 2}$.
    #[must_use]
    pub const fn sigma_major(self) -> Angle {
        Angle::from_rad(self.major.as_rad() / SIGMA_TO_FWHM)
    }

    /// Gaussian standard deviation $\sigma_{\mathrm{min}} = \theta_{\mathrm{min}} / \sqrt{8 \ln 2}$.
    #[must_use]
    pub const fn sigma_minor(self) -> Angle {
        Angle::from_rad(self.minor.as_rad() / SIGMA_TO_FWHM)
    }

    /// Effective beam solid angle
    /// $\Omega = \frac{\pi}{4 \ln 2} \theta_{\mathrm{maj}} \theta_{\mathrm{min}}$.
    #[must_use]
    pub const fn area(self) -> SolidAngle {
        SolidAngle::from_sr(self.major.as_rad() * self.minor.as_rad() * FWHM_TO_AREA)
    }

    /// Number of pixels of area `pixel_area` covered by one beam solid angle:
    /// $N_{\mathrm{pix/beam}} = \Omega_{\mathrm{beam}} / \Omega_{\mathrm{pix}}$.
    #[must_use]
    pub const fn pixels_per_beam(self, pixel_area: SolidAngle) -> f64 {
        self.area().as_sr() / pixel_area.as_sr()
    }

    /// Returns whether both axes are zero (a pointlike delta beam).
    #[must_use]
    pub fn is_pointlike(self) -> bool {
        self.major.as_rad() == 0.0 && self.minor.as_rad() == 0.0
    }

    /// Returns whether the fractional difference $(\theta_{\mathrm{maj}} - \theta_{\mathrm{min}}) / \theta_{\mathrm{maj}}$
    /// is at most `rtol`. Pointlike beams are treated as circular.
    #[must_use]
    pub fn is_circular(self, rtol: f64) -> bool {
        let maj = self.major.as_rad();
        if maj == 0.0 {
            return true;
        }
        (maj - self.minor.as_rad()) / maj <= rtol
    }

    /// Compares two beams using an explicit angular tolerance `atol` on axes and
    /// position angle (modulo $\pi$). Position angle is ignored if either beam is
    /// circular within $10^{-6}$ relative axis difference.
    #[must_use]
    pub fn approx_eq(self, other: Self, atol: Angle) -> bool {
        let tol = atol.as_rad();
        let equal_major = (self.major.as_rad() - other.major.as_rad()).abs() < tol;
        let equal_minor = (self.minor.as_rad() - other.minor.as_rad()).abs() < tol;
        let equal_pa = self.is_circular(1e-6)
            || other.is_circular(1e-6)
            || self.pa.pa_diff(other.pa).as_rad() < tol;
        equal_major && equal_minor && equal_pa
    }

    /// Convolves `self` with `other`, returning the resulting elliptical Gaussian beam.
    ///
    /// Covariance matrices of two 2D Gaussians add in the sky plane; the output
    /// position angle is returned in $(-\pi / 2, \pi / 2]$ (or $0$ when circular).
    #[must_use]
    pub fn convolve(self, other: Self) -> Self {
        let (a1, b1, g1) = self.covariance_deg2();
        let (a2, b2, g2) = other.covariance_deg2();

        let alpha = a1 + a2;
        let beta = b1 + b2;
        let gamma = g1 + g2;

        let s = alpha + beta;
        let t = (alpha - beta).hypot(gamma);

        let major = Angle::from_deg(s.midpoint(t).max(0.0).sqrt());
        let minor = Angle::from_deg((0.5 * (s - t)).max(0.0).sqrt());
        let pa = position_angle_from_cov_deg2(alpha, beta, gamma);

        Self { major, minor, pa }
    }

    /// Deconvolves `other` from `self`, returning the Gaussian kernel $K$ satisfying
    /// $K * \mathrm{other} = \mathrm{self}$.
    ///
    /// # Errors
    /// Returns [`BeamError::UnresolvedDeconvolution`] if `other` is too large or
    /// oriented such that the deconvolved covariance matrix is not strictly positive definite.
    pub fn deconvolve(self, other: Self) -> Result<Self, BeamError> {
        let (a1, b1, g1) = self.covariance_deg2();
        let (a2, b2, g2) = other.covariance_deg2();

        let alpha = a1 - a2;
        let beta = b1 - b2;
        let gamma = g1 - g2;

        let s = alpha + beta;
        let t = (alpha - beta).hypot(gamma);

        let atol = f64::EPSILON;
        let atol_t = atol / (3600.0 * 3600.0);

        if (alpha + atol) < 0.0 || (beta + atol) < 0.0 || s < (t + atol_t) {
            return Err(BeamError::UnresolvedDeconvolution);
        }

        let major = Angle::from_deg(s.midpoint(t).sqrt() + f64::EPSILON);
        let minor = Angle::from_deg((0.5 * (s - t)).max(0.0).sqrt() + f64::EPSILON);
        let pa = position_angle_from_cov_deg2(alpha, beta, gamma);

        Ok(Self { major, minor, pa })
    }

    /// Deconvolves `other` from `self`, returning a pointlike zero-area beam when
    /// `other` cannot be resolved from `self`.
    #[must_use]
    pub fn deconvolve_or_pointlike(self, other: Self) -> Self {
        self.deconvolve(other).unwrap_or(Self {
            major: Angle::from_rad(0.0),
            minor: Angle::from_rad(0.0),
            pa: Angle::from_rad(0.0),
        })
    }

    /// Computes the smallest-area Gaussian beam that encloses both `self` and `other`
    /// such that each can be deconvolved from (or equals) the result.
    ///
    /// # Errors
    /// Returns [`BeamError::CommonBeamFailed`] if no enclosing beam converges.
    pub fn common_beam_with(self, other: Self) -> Result<Self, BeamError> {
        common_beam(&[self, other])
    }

    /// Evaluates a unit-sum 2D elliptical Gaussian convolution kernel on an image grid
    /// with square pixel scale `pixel_scale`.
    ///
    /// Array axes follow `(ny, nx)` (`row = y` increasing North, `col = x` increasing West),
    /// matching standard celestial FITS orientation where position angle is measured
    /// East of North (counterclockwise from $+y$ toward $-x$).
    ///
    /// If `shape` is `None`, each axis is sized to the smallest odd integer covering
    /// $\pm 4\sigma$ along that image axis. If `shape` is `Some((ny, nx))`, both dimensions
    /// must be positive and odd.
    ///
    /// # Errors
    /// Returns [`BeamError::InvalidKernelSpec`] if `pixel_scale` is non-positive or non-finite,
    /// if the beam has a zero axis, or if a supplied `shape` has an even or zero dimension.
    pub fn as_kernel(
        self,
        pixel_scale: Angle,
        shape: Option<(usize, usize)>,
    ) -> Result<RMatrix, BeamError> {
        const SUPPORT_SCALING: f64 = 8.0;

        let scale = pixel_scale.as_rad();
        if !scale.is_finite() || scale <= 0.0 {
            return Err(BeamError::InvalidKernelSpec(
                "pixel scale must be positive and finite",
            ));
        }
        let sigma_maj = self.sigma_major().as_rad() / scale;
        let sigma_min = self.sigma_minor().as_rad() / scale;
        if sigma_maj <= 0.0 || sigma_min <= 0.0 {
            return Err(BeamError::InvalidKernelSpec(
                "beam axes must be positive to evaluate a Gaussian kernel",
            ));
        }

        let (sin_pa, cos_pa) = self.pa.as_rad().sin_cos();
        let (ny, nx) = if let Some((ny, nx)) = shape {
            if ny == 0 || nx == 0 || ny.is_multiple_of(2) || nx.is_multiple_of(2) {
                return Err(BeamError::InvalidKernelSpec(
                    "kernel shape dimensions must be positive odd integers",
                ));
            }
            (ny, nx)
        } else {
            let x_ext = (sigma_maj * sin_pa).hypot(sigma_min * cos_pa);
            let y_ext = (sigma_maj * cos_pa).hypot(sigma_min * sin_pa);
            (
                round_up_to_odd(SUPPORT_SCALING * y_ext),
                round_up_to_odd(SUPPORT_SCALING * x_ext),
            )
        };

        let cy = usize_to_f64(ny / 2);
        let cx = usize_to_f64(nx / 2);
        let inv_2maj2 = 0.5 / (sigma_maj * sigma_maj);
        let inv_2min2 = 0.5 / (sigma_min * sigma_min);

        let mut kernel = RMatrix::zeros((ny, nx));
        let mut sum = 0.0;
        for row in 0..ny {
            let y = usize_to_f64(row) - cy;
            for col in 0..nx {
                let x = usize_to_f64(col) - cx;
                // Position angle is CCW from North (+y toward -x).
                let u_maj = -x * sin_pa + y * cos_pa;
                let u_min = -x * cos_pa - y * sin_pa;
                let value = (-(u_maj * u_maj * inv_2maj2 + u_min * u_min * inv_2min2)).exp();
                kernel[[row, col]] = value;
                sum += value;
            }
        }
        if sum > 0.0 {
            kernel.mapv_inplace(|value| value / sum);
        }
        Ok(kernel)
    }

    /// Evaluates the 2D Gaussian convolution kernel that smooths `self` to `target`.
    ///
    /// If `self == target`, returns a unit delta kernel (`1.0` at the center pixel,
    /// `1 x 1` when `shape` is `None`).
    ///
    /// # Errors
    /// Returns [`BeamError::UnresolvedDeconvolution`] if `self` cannot be smoothed to
    /// `target`, or [`BeamError::InvalidKernelSpec`] if `pixel_scale` or `shape` is invalid.
    pub fn matching_kernel(
        self,
        target: Self,
        pixel_scale: Angle,
        shape: Option<(usize, usize)>,
    ) -> Result<RMatrix, BeamError> {
        if self == target {
            let (ny, nx) = if let Some((ny, nx)) = shape {
                if ny == 0 || nx == 0 || ny.is_multiple_of(2) || nx.is_multiple_of(2) {
                    return Err(BeamError::InvalidKernelSpec(
                        "kernel shape dimensions must be positive odd integers",
                    ));
                }
                (ny, nx)
            } else {
                (1, 1)
            };
            let mut delta = RMatrix::zeros((ny, nx));
            delta[[ny / 2, nx / 2]] = 1.0;
            return Ok(delta);
        }
        target.deconvolve(self)?.as_kernel(pixel_scale, shape)
    }

    /// Returns the Rayleigh-Jeans conversion factor in $\mathrm{K} / (\mathrm{Jy\ beam}^{-1})$
    /// at frequency `freq_hz` ($\mathrm{Hz}$):
    /// $\frac{T_{\mathrm{b,RJ}}}{S_\nu} = \frac{10^{-26} c^2}{2 k_{\mathrm{B}} \nu^2 \Omega_{\mathrm{beam}}}$.
    ///
    /// # Errors
    /// Returns [`BeamError::ZeroBeamArea`] if `self` is pointlike, or
    /// [`BeamError::InvalidFrequency`] if `freq_hz` is non-positive or non-finite.
    pub fn jtok(self, freq_hz: f64) -> Result<f64, BeamError> {
        self.jy_per_beam_to_brightness_temperature(1.0, freq_hz, BrightnessConvention::RayleighJeans)
    }

    /// Converts a flux density per beam ($\mathrm{Jy\ beam}^{-1}$) into [`SurfaceBrightness`].
    ///
    /// # Errors
    /// Returns [`BeamError::ZeroBeamArea`] if `self` is pointlike.
    pub fn jy_per_beam_to_surface_brightness(
        self,
        flux_jy_per_beam: f64,
    ) -> Result<SurfaceBrightness, BeamError> {
        SurfaceBrightness::from_jy_per_beam(flux_jy_per_beam, self)
    }

    /// Converts a [`SurfaceBrightness`] into flux density per beam ($\mathrm{Jy\ beam}^{-1}$).
    #[must_use]
    pub const fn surface_brightness_to_jy_per_beam(self, intensity: SurfaceBrightness) -> f64 {
        intensity.as_jy_per_beam(self)
    }

    /// Converts flux density per beam ($\mathrm{Jy\ beam}^{-1}$) to flux density per pixel
    /// ($\mathrm{Jy\ pixel}^{-1}$):
    /// $S_{\nu,\mathrm{pix}} = S_\nu \frac{\Omega_{\mathrm{pix}}}{\Omega_{\mathrm{beam}}}$.
    ///
    /// # Errors
    /// Returns [`BeamError::ZeroBeamArea`] if `self` is pointlike, or
    /// [`BeamError::InvalidArea`] if `pixel_area` is non-positive or non-finite.
    pub fn jy_per_beam_to_jy_per_pixel(
        self,
        flux_jy_per_beam: f64,
        pixel_area: SolidAngle,
    ) -> Result<f64, BeamError> {
        let omega_pix = pixel_area.as_sr();
        if !omega_pix.is_finite() || omega_pix <= 0.0 {
            return Err(BeamError::InvalidArea { area_sr: omega_pix });
        }
        Ok(self
            .jy_per_beam_to_surface_brightness(flux_jy_per_beam)?
            .as_jy_per_pixel(pixel_area))
    }

    /// Converts flux density per pixel ($\mathrm{Jy\ pixel}^{-1}$) to flux density per beam
    /// ($\mathrm{Jy\ beam}^{-1}$):
    /// $S_\nu = S_{\nu,\mathrm{pix}} \frac{\Omega_{\mathrm{beam}}}{\Omega_{\mathrm{pix}}}$.
    ///
    /// # Errors
    /// Returns [`BeamError::InvalidArea`] if `pixel_area` is non-positive or non-finite.
    pub fn jy_per_pixel_to_jy_per_beam(
        self,
        flux_jy_per_pixel: f64,
        pixel_area: SolidAngle,
    ) -> Result<f64, BeamError> {
        Ok(SurfaceBrightness::from_jy_per_pixel(flux_jy_per_pixel, pixel_area)?
            .as_jy_per_beam(self))
    }

    /// Converts flux density per beam ($\mathrm{Jy\ beam}^{-1}$) to brightness temperature
    /// $T_{\mathrm{b}}$ in $\mathrm{K}$ at frequency `freq_hz` ($\mathrm{Hz}$) under the
    /// specified [`BrightnessConvention`].
    ///
    /// # Errors
    /// Returns [`BeamError::ZeroBeamArea`] if `self` is pointlike, or
    /// [`BeamError::InvalidFrequency`] if `freq_hz` is non-positive or non-finite.
    pub fn jy_per_beam_to_brightness_temperature(
        self,
        flux_jy_per_beam: f64,
        freq_hz: f64,
        convention: BrightnessConvention,
    ) -> Result<f64, BeamError> {
        SurfaceBrightness::from_jy_per_beam(flux_jy_per_beam, self)?
            .to_brightness_temperature(freq_hz, convention)
    }

    /// Converts brightness temperature $T_{\mathrm{b}}$ in $\mathrm{K}$ to flux density per beam
    /// ($\mathrm{Jy\ beam}^{-1}$) at frequency `freq_hz` ($\mathrm{Hz}$) under the specified
    /// [`BrightnessConvention`].
    ///
    /// # Errors
    /// Returns [`BeamError::InvalidFrequency`] if `freq_hz` is non-positive or non-finite.
    pub fn brightness_temperature_to_jy_per_beam(
        self,
        temp_k: f64,
        freq_hz: f64,
        convention: BrightnessConvention,
    ) -> Result<f64, BeamError> {
        Ok(
            SurfaceBrightness::from_brightness_temperature(temp_k, freq_hz, convention)?
                .as_jy_per_beam(self),
        )
    }

    fn covariance_deg2(self) -> (f64, f64, f64) {
        let maj = self.major.as_deg();
        let min = self.minor.as_deg();
        let (sin_pa, cos_pa) = self.pa.as_rad().sin_cos();

        let alpha = (maj * cos_pa).powi(2) + (min * sin_pa).powi(2);
        let beta = (maj * sin_pa).powi(2) + (min * cos_pa).powi(2);
        let gamma = 2.0 * (min * min - maj * maj) * sin_pa * cos_pa;
        (alpha, beta, gamma)
    }
}

fn position_angle_from_cov_deg2(alpha: f64, beta: f64, gamma: f64) -> Angle {
    // Tolerance of 0.1 microarcsec in degrees to avoid undefined PA for circular beams.
    const PA_TOL_DEG: f64 = 1e-7 / 3600.0;
    let anisotropy = (gamma.abs() + (alpha - beta).abs()).sqrt();
    if anisotropy < PA_TOL_DEG {
        Angle::from_rad(0.0)
    } else {
        Angle::from_rad(0.5 * (-gamma).atan2(alpha - beta))
    }
}

impl Mul for Beam {
    type Output = Self;

    fn mul(self, rhs: Self) -> Self::Output {
        self.convolve(rhs)
    }
}

impl Div for Beam {
    type Output = Result<Self, BeamError>;

    fn div(self, rhs: Self) -> Self::Output {
        self.deconvolve(rhs)
    }
}

impl PartialEq for Beam {
    fn eq(&self, other: &Self) -> bool {
        self.approx_eq(*other, Angle::from_deg(1e-10))
    }
}

/// Computes the smallest-area elliptical Gaussian beam enclosing every beam in `beams`
/// such that each input beam either equals or can be deconvolved from the result.
///
/// Uses a centered 2D Khachiyan minimum-volume enclosing ellipse algorithm over sampled
/// beam boundaries, automatically inflating by up to $10^{-3}$ relative margin if needed
/// so every input beam is strictly deconvolvable.
///
/// # Errors
/// Returns [`BeamError::EmptyBeamSet`] if `beams` is empty, or
/// [`BeamError::CommonBeamFailed`] if the solver does not converge to a valid enclosing beam.
pub fn common_beam(beams: &[Beam]) -> Result<Beam, BeamError> {
    const SAMPLES_PER_BEAM: usize = 200;
    const KHACHIYAN_TOL: f64 = 1e-5;
    const MAX_KHACHIYAN_ITERS: usize = 10_000;
    const EPSILON_STEPS: usize = 10;
    const MIN_EPSILON: f64 = 5e-4;
    const MAX_EPSILON: f64 = 1e-3;

    let Some(&first) = beams.first() else {
        return Err(BeamError::EmptyBeamSet);
    };
    if beams.len() == 1 {
        return Ok(first);
    }

    let largest = beams
        .iter()
        .copied()
        .max_by(|a, b| a.area().as_sr().total_cmp(&b.area().as_sr()))
        .unwrap_or(first);
    if encloses_all(largest, beams) {
        return Ok(largest);
    }

    for step in 0..EPSILON_STEPS {
        let frac = usize_to_f64(step) / usize_to_f64(EPSILON_STEPS - 1);
        let epsilon = MIN_EPSILON + frac * (MAX_EPSILON - MIN_EPSILON);

        let points = sample_beam_boundaries(beams, SAMPLES_PER_BEAM, epsilon);
        if let Ok(candidate) = centered_mvee_beam(&points, KHACHIYAN_TOL, MAX_KHACHIYAN_ITERS)
            && encloses_all(candidate, beams)
        {
            return Ok(candidate);
        }
    }

    Err(BeamError::CommonBeamFailed)
}

fn encloses_all(candidate: Beam, beams: &[Beam]) -> bool {
    beams
        .iter()
        .all(|&beam| beam.is_pointlike() || candidate == beam || candidate.deconvolve(beam).is_ok())
}

fn sample_beam_boundaries(beams: &[Beam], npts: usize, epsilon: f64) -> Vec<(f64, f64)> {
    // Half-circle sampling suffices by central symmetry of origin-centered ellipses.
    let half = npts / 2;
    let mut points = Vec::with_capacity(beams.len() * half);
    let scale = 1.0 + epsilon;

    for &beam in beams {
        if beam.is_pointlike() {
            continue;
        }
        let maj = beam.major().as_deg() * scale;
        let min = beam.minor().as_deg() * scale;
        let (sin_pa, cos_pa) = beam.pa().as_rad().sin_cos();

        for i in 0..half {
            let phi = PI * usize_to_f64(i) / usize_to_f64(half);
            let (sin_phi, cos_phi) = phi.sin_cos();
            let x = maj * cos_phi;
            let y = min * sin_phi;
            points.push((x * cos_pa - y * sin_pa, x * sin_pa + y * cos_pa));
        }
    }
    points
}

fn weighted_scatter(points: &[(f64, f64)], weights: &[f64]) -> (f64, f64, f64) {
    let mut x00 = 0.0;
    let mut x01 = 0.0;
    let mut x11 = 0.0;
    for (&(px, py), &w) in points.iter().zip(weights) {
        if w > 0.0 {
            x00 += w * px * px;
            x01 += w * px * py;
            x11 += w * py * py;
        }
    }
    (x00, x01, x11)
}

fn initial_extreme_pair(points: &[(f64, f64)]) -> Result<(usize, usize), BeamError> {
    if points.len() < 2 {
        return Err(BeamError::CommonBeamFailed);
    }
    let (idx_a, max_r2) =
        points
            .iter()
            .enumerate()
            .fold((0, 0.0_f64), |(best_i, best_r2), (i, &(px, py))| {
                let r2 = px * px + py * py;
                if r2 > best_r2 {
                    (i, r2)
                } else {
                    (best_i, best_r2)
                }
            });
    if max_r2 <= 0.0 {
        return Err(BeamError::CommonBeamFailed);
    }
    let (ax, ay) = points[idx_a];
    let (idx_b, max_proj) =
        points
            .iter()
            .enumerate()
            .fold((0, 0.0_f64), |(best_i, best_p), (i, &(px, py))| {
                let proj = (ax * py - ay * px).abs();
                if proj > best_p {
                    (i, proj)
                } else {
                    (best_i, best_p)
                }
            });
    if max_proj <= 0.0 {
        return Err(BeamError::CommonBeamFailed);
    }
    Ok((idx_a, idx_b))
}

fn centered_mvee_beam(
    points: &[(f64, f64)],
    tolerance: f64,
    max_iters: usize,
) -> Result<Beam, BeamError> {
    let (idx_a, idx_b) = initial_extreme_pair(points)?;

    let mut u = vec![0.0; points.len()];
    u[idx_a] = 0.5;
    u[idx_b] = 0.5;
    let (mut x00, mut x01, mut x11) = weighted_scatter(points, &u);

    let mut converged = false;
    for iter in 0..max_iters {
        let det = x00 * x11 - x01 * x01;
        if det <= 0.0 || !det.is_finite() {
            return Err(BeamError::CommonBeamFailed);
        }
        let inv00 = x11 / det;
        let inv01 = -x01 / det;
        let inv11 = x00 / det;

        let mut max_val = f64::NEG_INFINITY;
        let mut max_idx = 0;
        let mut min_val = f64::INFINITY;
        let mut min_idx = 0;
        for (idx, &(px, py)) in points.iter().enumerate() {
            let val = inv00 * px * px + 2.0 * inv01 * px * py + inv11 * py * py;
            if val > max_val {
                max_val = val;
                max_idx = idx;
            }
            if u[idx] > 0.0 && val < min_val {
                min_val = val;
                min_idx = idx;
            }
        }

        if max_val - 2.0 <= 2.0 * tolerance {
            converged = true;
            break;
        }

        // Exact pairwise step transferring weight from min_idx to max_idx.
        let (px, py) = points[max_idx];
        let (qx, qy) = points[min_idx];
        let cross = px * qy - py * qx;
        let denom = 2.0 * cross * cross;
        let u_min = u[min_idx];
        let gamma = if denom > 0.0 {
            (det * (max_val - min_val) / denom).min(u_min)
        } else {
            u_min
        };
        let delta = if gamma >= u_min * (1.0 - 1e-15) {
            u[max_idx] += u_min;
            u[min_idx] = 0.0;
            u_min
        } else {
            u[max_idx] += gamma;
            u[min_idx] -= gamma;
            gamma
        };
        x00 += delta * (px * px - qx * qx);
        x01 += delta * (px * py - qx * qy);
        x11 += delta * (py * py - qy * qy);

        if iter % 64 == 63 {
            (x00, x01, x11) = weighted_scatter(points, &u);
        }
    }

    if !converged {
        return Err(BeamError::CommonBeamFailed);
    }

    (x00, x01, x11) = weighted_scatter(points, &u);

    // Covariance of the enclosing ellipse is 2 * X(u), scaled by (1 + tol) for safety.
    let infl = 1.0 + tolerance;
    let s00 = 2.0 * x00;
    let s01 = 2.0 * x01;
    let s11 = 2.0 * x11;

    let trace = s00 + s11;
    let disc = (s00 - s11).hypot(2.0 * s01);
    let major_deg = trace.midpoint(disc).max(0.0).sqrt() * infl;
    let minor_deg = (0.5 * (trace - disc)).max(0.0).sqrt() * infl;
    let pa = position_angle_from_cov_deg2(s00, s11, -2.0 * s01);

    Beam::new(Angle::from_deg(major_deg), Angle::from_deg(minor_deg), pa)
}

#[expect(
    clippy::cast_precision_loss,
    reason = "bounded kernel index or small sample count"
)]
const fn usize_to_f64(value: usize) -> f64 {
    value as f64
}

#[expect(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    reason = "positive bounded kernel extent"
)]
fn round_up_to_odd(extent: f64) -> usize {
    let n = (extent.ceil() as usize).max(1);
    if n.is_multiple_of(2) { n + 1 } else { n }
}

#[cfg(test)]
mod tests {
    use super::{Angle, Beam, SolidAngle, SurfaceBrightness};
    use super::{BeamError, BrightnessConvention};
    use super::{common_beam, contrast_to_delta_mag, delta_mag_to_contrast};

    #[test]
    fn validates_construction_and_area_roundtrip() {
        let beam = Beam::new(
            Angle::from_arcsec(1.2),
            Angle::from_arcsec(0.8),
            Angle::from_deg(35.0),
        )
        .unwrap();
        assert!((beam.major().as_arcsec() - 1.2).abs() < 1e-12);
        assert!((beam.minor().as_arcsec() - 0.8).abs() < 1e-12);
        assert!((beam.pa().as_deg() - 35.0).abs() < 1e-12);

        let expected_arcsec2 = 1.2 * 0.8 * crate::constants::FWHM_TO_AREA;
        assert!((beam.area().as_arcsec2() - expected_arcsec2).abs() < 1e-12);

        let round = Beam::from_area(beam.area()).unwrap();
        assert!(round.is_circular(1e-12));
        assert!((round.area().as_sr() - beam.area().as_sr()).abs() / beam.area().as_sr() < 1e-12);

        let pix = SolidAngle::from_arcsec2(0.05 * 0.05);
        assert!((beam.pixels_per_beam(pix) - expected_arcsec2 / 0.0025).abs() < 1e-10);

        assert!(matches!(
            Beam::new(
                Angle::from_arcsec(0.5),
                Angle::from_arcsec(1.0),
                Angle::from_deg(0.0)
            ),
            Err(BeamError::MinorGreaterThanMajor { .. })
        ));
        assert!(matches!(
            Beam::circular(Angle::from_arcsec(-1.0)),
            Err(BeamError::InvalidAxis { .. })
        ));
        assert!(matches!(
            Beam::from_area(SolidAngle::from_sr(-1e-9)),
            Err(BeamError::InvalidArea { .. })
        ));
    }

    #[test]
    fn compares_position_angles_modulo_180_deg_including_wraparound() {
        let a = Beam::new(
            Angle::from_arcsec(2.0),
            Angle::from_arcsec(1.0),
            Angle::from_deg(-30.0),
        )
        .unwrap();
        let b = Beam::new(
            Angle::from_arcsec(2.0),
            Angle::from_arcsec(1.0),
            Angle::from_deg(150.0),
        )
        .unwrap();
        assert_eq!(a, b);

        let near_zero = Beam::new(
            Angle::from_arcsec(2.0),
            Angle::from_arcsec(1.0),
            Angle::from_deg(1e-11),
        )
        .unwrap();
        let near_180 = Beam::new(
            Angle::from_arcsec(2.0),
            Angle::from_arcsec(1.0),
            Angle::from_deg(180.0 - 1e-11),
        )
        .unwrap();
        assert_eq!(near_zero, near_180);

        let c1 = Beam::new(
            Angle::from_arcsec(1.0),
            Angle::from_arcsec(1.0),
            Angle::from_deg(0.0),
        )
        .unwrap();
        let c2 = Beam::new(
            Angle::from_arcsec(1.0),
            Angle::from_arcsec(1.0),
            Angle::from_deg(73.0),
        )
        .unwrap();
        assert_eq!(c1, c2);
    }

    #[test]
    fn convolves_and_deconvolves_elliptical_beams() {
        let b1 = Beam::new(
            Angle::from_arcsec(2.0),
            Angle::from_arcsec(1.0),
            Angle::from_deg(30.0),
        )
        .unwrap();
        let b2 = Beam::new(
            Angle::from_arcsec(1.5),
            Angle::from_arcsec(0.75),
            Angle::from_deg(-20.0),
        )
        .unwrap();

        let conv = b1 * b2;
        assert_eq!(conv, b2 * b1);

        // Analytical covariance trace invariance: maj^2 + min^2 adds under convolution.
        let trace_in = b1.major().as_arcsec().powi(2)
            + b1.minor().as_arcsec().powi(2)
            + b2.major().as_arcsec().powi(2)
            + b2.minor().as_arcsec().powi(2);
        let trace_out = conv.major().as_arcsec().powi(2) + conv.minor().as_arcsec().powi(2);
        assert!((trace_in - trace_out).abs() < 1e-12);

        // Exact recovery by deconvolution.
        let recovered = (conv / b2).unwrap();
        assert!(recovered.approx_eq(b1, Angle::from_arcsec(1e-9)));

        // Unresolved cases: larger beam or identical beam.
        assert_eq!(b2 / b1, Err(BeamError::UnresolvedDeconvolution));
        assert_eq!(b1 / b1, Err(BeamError::UnresolvedDeconvolution));
        assert!(b2.deconvolve_or_pointlike(b1).is_pointlike());
    }

    #[test]
    fn matches_orthogonal_ellipse_convolution_analytically() {
        // Convolving (4", 2", PA=0) with (4", 2", PA=90) yields a circular beam of sqrt(20)"!
        let b0 = Beam::new(
            Angle::from_arcsec(4.0),
            Angle::from_arcsec(2.0),
            Angle::from_deg(0.0),
        )
        .unwrap();
        let b90 = Beam::new(
            Angle::from_arcsec(4.0),
            Angle::from_arcsec(2.0),
            Angle::from_deg(90.0),
        )
        .unwrap();
        let combined = b0.convolve(b90);
        let expected = 20.0_f64.sqrt();
        assert!((combined.major().as_arcsec() - expected).abs() < 1e-12);
        assert!((combined.minor().as_arcsec() - expected).abs() < 1e-12);
        assert_eq!(combined.pa().as_rad(), 0.0);
    }

    #[test]
    fn solves_common_beam_for_single_nested_orthogonal_and_multi_beam_sets() {
        assert_eq!(common_beam(&[]), Err(BeamError::EmptyBeamSet));

        let small = Beam::new(
            Angle::from_arcsec(1.0),
            Angle::from_arcsec(0.8),
            Angle::from_deg(20.0),
        )
        .unwrap();
        let big = Beam::new(
            Angle::from_arcsec(2.5),
            Angle::from_arcsec(2.0),
            Angle::from_deg(-15.0),
        )
        .unwrap();

        assert_eq!(common_beam(&[small]).unwrap(), small);
        assert_eq!(common_beam(&[small, big]).unwrap(), big);

        // Two identical perpendicular beams have a circular enclosing beam with FWHM ~ 4".
        let b0 = Beam::new(
            Angle::from_arcsec(4.0),
            Angle::from_arcsec(2.0),
            Angle::from_deg(0.0),
        )
        .unwrap();
        let b90 = Beam::new(
            Angle::from_arcsec(4.0),
            Angle::from_arcsec(2.0),
            Angle::from_deg(90.0),
        )
        .unwrap();
        let cb_ortho = b0.common_beam_with(b90).unwrap();
        assert!((cb_ortho.major().as_arcsec() - 4.0).abs() < 0.01);
        assert!((cb_ortho.minor().as_arcsec() - 4.0).abs() < 0.01);
        assert!(cb_ortho.deconvolve(b0).is_ok());
        assert!(cb_ortho.deconvolve(b90).is_ok());

        // Set of tilted ALMA-like channel beams.
        let beams = [
            Beam::new(
                Angle::from_arcsec(0.18),
                Angle::from_arcsec(0.11),
                Angle::from_deg(15.0),
            )
            .unwrap(),
            Beam::new(
                Angle::from_arcsec(0.17),
                Angle::from_arcsec(0.12),
                Angle::from_deg(45.0),
            )
            .unwrap(),
            Beam::new(
                Angle::from_arcsec(0.16),
                Angle::from_arcsec(0.13),
                Angle::from_deg(-10.0),
            )
            .unwrap(),
            Beam::new(
                Angle::from_arcsec(0.19),
                Angle::from_arcsec(0.10),
                Angle::from_deg(25.0),
            )
            .unwrap(),
        ];
        let cb = common_beam(&beams).unwrap();
        for beam in beams {
            assert!(cb == beam || cb.deconvolve(beam).is_ok());
        }
        // Enclosing ellipse should be tighter than the naive 0.19" bounding circle.
        let bounding_circle = Beam::circular(Angle::from_arcsec(0.19)).unwrap();
        assert!(cb.area() < bounding_circle.area());

        // Nearly circular beams rotated by 60 deg.
        let near_circ = [
            Beam::new(Angle::from_arcsec(1.001), Angle::from_arcsec(1.0), Angle::from_deg(0.0)).unwrap(),
            Beam::new(Angle::from_arcsec(1.001), Angle::from_arcsec(1.0), Angle::from_deg(60.0)).unwrap(),
            Beam::new(Angle::from_arcsec(1.001), Angle::from_arcsec(1.0), Angle::from_deg(120.0)).unwrap(),
        ];
        let cb_nc = common_beam(&near_circ).unwrap();
        for beam in near_circ {
            assert!(cb_nc == beam || cb_nc.deconvolve(beam).is_ok());
        }
        assert!((cb_nc.major().as_arcsec() - 1.001).abs() < 0.005);
        assert!((cb_nc.minor().as_arcsec() - 1.001).abs() < 0.005);
    }

    #[test]
    fn evaluates_oriented_gaussian_and_matching_kernels() {
        let pix = Angle::from_arcsec(0.05);
        let beam = Beam::new(
            Angle::from_arcsec(0.40),
            Angle::from_arcsec(0.20),
            Angle::from_deg(0.0),
        )
        .unwrap();

        let kernel = beam.as_kernel(pix, None).unwrap();
        let (ny, nx) = kernel.dim();
        assert_eq!(ny % 2, 1);
        assert_eq!(nx % 2, 1);
        assert!(ny > nx);
        assert!((kernel.sum() - 1.0).abs() < 1e-12);

        // Verify second moments recover (sigma_maj, sigma_min) along (y, x) for PA = 0.
        let cy = super::usize_to_f64(ny / 2);
        let cx = super::usize_to_f64(nx / 2);
        let mut var_y = 0.0;
        let mut var_x = 0.0;
        for row in 0..ny {
            let y = super::usize_to_f64(row) - cy;
            for col in 0..nx {
                let x = super::usize_to_f64(col) - cx;
                let w = kernel[[row, col]];
                var_y += w * y * y;
                var_x += w * x * x;
            }
        }
        let expected_sig_y = beam.sigma_major().as_arcsec() / pix.as_arcsec();
        let expected_sig_x = beam.sigma_minor().as_arcsec() / pix.as_arcsec();
        assert!((var_y.sqrt() - expected_sig_y).abs() < 1e-3);
        assert!((var_x.sqrt() - expected_sig_x).abs() < 1e-3);

        // PA = +45 deg (East of North): major axis aligns along (-x, +y), so kernel[cy+2, cx-2] > kernel[cy+2, cx+2].
        let tilted = Beam::new(
            Angle::from_arcsec(0.40),
            Angle::from_arcsec(0.15),
            Angle::from_deg(45.0),
        )
        .unwrap();
        let k45 = tilted.as_kernel(pix, Some((15, 15))).unwrap();
        assert!(k45[[9, 5]] > k45[[9, 9]]);

        // Matching kernel: identical beams return a delta kernel; smoothing to a larger beam succeeds.
        let delta = beam.matching_kernel(beam, pix, None).unwrap();
        assert_eq!(delta.dim(), (1, 1));
        assert!((delta[[0, 0]] - 1.0).abs() < 1e-15);

        let target = Beam::circular(Angle::from_arcsec(0.50)).unwrap();
        let smooth = beam.matching_kernel(target, pix, None).unwrap();
        assert!((smooth.sum() - 1.0).abs() < 1e-12);
        assert!(target.matching_kernel(beam, pix, None).is_err());
    }

    #[test]
    fn matches_exact_si_rayleigh_jeans_benchmarks() {
        // C-band Gaussian beam (sigma = 50 arcsec, Omega = 2*pi*sigma^2) at 5 GHz.
        let sigma_rad = Angle::from_arcsec(50.0).as_rad();
        let arecibo = Beam::from_area(SolidAngle::from_sr(
            2.0 * std::f64::consts::PI * sigma_rad * sigma_rad,
        ))
        .unwrap();
        let tb_arecibo = arecibo.jtok(5.0e9).unwrap();
        assert!((tb_arecibo - 3.526_293_918_606_291_4).abs() < 1e-12);

        // 15" x 15" circular FWHM beam at 5 GHz.
        let vla = Beam::circular(Angle::from_arcsec(15.0)).unwrap();
        let tb_vla = vla.jtok(5.0e9).unwrap();
        assert!((tb_vla - 217.265_838_889_567_25).abs() < 1e-11);

        // Surface brightness: 1e6 MJy/sr at 500 GHz.
        let sb = SurfaceBrightness::from_mjy_per_sr(1.0e6);
        let tb_sb = sb
            .to_brightness_temperature(500.0e9, BrightnessConvention::RayleighJeans)
            .unwrap();
        assert!((tb_sb - 130.193_145_214_579_18).abs() < 1e-11);
    }

    #[test]
    fn converts_planck_brightness_temperature_with_odd_zero_symmetry() {
        // ALMA Band 7 (~345 GHz) cold disk: Planck differs markedly from Rayleigh-Jeans.
        let beam = Beam::new(
            Angle::from_arcsec(0.15),
            Angle::from_arcsec(0.12),
            Angle::from_deg(25.0),
        )
        .unwrap();
        let freq_hz = 345.795_989_9e9;
        let temp_k = 20.0;

        let flux_planck = beam
            .brightness_temperature_to_jy_per_beam(temp_k, freq_hz, BrightnessConvention::Planck)
            .unwrap();
        assert!((flux_planck - 0.022_607_647_960_385_69).abs() < 1e-14);
        let flux_rj = beam
            .brightness_temperature_to_jy_per_beam(
                temp_k,
                freq_hz,
                BrightnessConvention::RayleighJeans,
            )
            .unwrap();
        assert!(flux_planck < flux_rj);

        // Exact Planck roundtrip for positive, zero, and negative noise-like intensities.
        let tb_pos = beam
            .jy_per_beam_to_brightness_temperature(
                flux_planck,
                freq_hz,
                BrightnessConvention::Planck,
            )
            .unwrap();
        assert!((tb_pos - temp_k).abs() < 1e-12);

        let tb_neg = beam
            .jy_per_beam_to_brightness_temperature(
                -flux_planck,
                freq_hz,
                BrightnessConvention::Planck,
            )
            .unwrap();
        assert!((tb_neg + temp_k).abs() < 1e-12);

        let flux_neg = beam
            .brightness_temperature_to_jy_per_beam(-temp_k, freq_hz, BrightnessConvention::Planck)
            .unwrap();
        assert!((flux_neg + flux_planck).abs() < 1e-15);

        assert_eq!(
            beam.jy_per_beam_to_brightness_temperature(0.0, freq_hz, BrightnessConvention::Planck)
                .unwrap(),
            0.0
        );
        assert_eq!(
            beam.brightness_temperature_to_jy_per_beam(0.0, freq_hz, BrightnessConvention::Planck)
                .unwrap(),
            0.0
        );

        // Low-frequency Rayleigh-Jeans limit: at 1 GHz and 100 K, h*nu/(k*T) ~ 5e-4.
        let tb_rj = beam
            .jy_per_beam_to_brightness_temperature(0.01, 1.0e9, BrightnessConvention::RayleighJeans)
            .unwrap();
        let tb_pl = beam
            .jy_per_beam_to_brightness_temperature(0.01, 1.0e9, BrightnessConvention::Planck)
            .unwrap();
        assert!((tb_pl - tb_rj).abs() / tb_rj < 5e-4);
    }

    #[test]
    fn converts_surface_brightness_pixels_and_contrast() {
        let beam = Beam::new(
            Angle::from_arcsec(0.20),
            Angle::from_arcsec(0.15),
            Angle::from_deg(10.0),
        )
        .unwrap();
        let pix = SolidAngle::from_arcsec2(0.02 * 0.02);

        let flux_beam = 0.05;
        let sb = beam.jy_per_beam_to_surface_brightness(flux_beam).unwrap();
        assert!((beam.surface_brightness_to_jy_per_beam(sb) - flux_beam).abs() < 1e-15);
        assert!(
            (SurfaceBrightness::from_cgs(sb.as_cgs()).as_jy_per_sr() - sb.as_jy_per_sr()).abs()
                / sb.as_jy_per_sr()
                < 1e-14
        );
        assert!(
            (SurfaceBrightness::from_jy_per_arcsec2(sb.as_jy_per_arcsec2()).as_jy_per_sr()
                - sb.as_jy_per_sr())
            .abs()
                / sb.as_jy_per_sr()
                < 1e-14
        );

        let flux_pix = beam.jy_per_beam_to_jy_per_pixel(flux_beam, pix).unwrap();
        assert!((flux_pix - flux_beam / beam.pixels_per_beam(pix)).abs() < 1e-15);
        assert!(
            (beam.jy_per_pixel_to_jy_per_beam(flux_pix, pix).unwrap() - flux_beam).abs() < 1e-15
        );

        // Optical/IR contrast & delta mag conversions.
        let star_flux_jy = 10.0;
        let contrast = sb.contrast(star_flux_jy, beam.area()).unwrap();
        assert!((contrast - flux_beam / star_flux_jy).abs() < 1e-15);
        let sb_from_c = SurfaceBrightness::from_contrast(contrast, star_flux_jy, beam.area()).unwrap();
        assert!((sb_from_c.as_jy_per_sr() - sb.as_jy_per_sr()).abs() / sb.as_jy_per_sr() < 1e-14);

        let c_arcsec2 = sb.contrast_per_arcsec2(star_flux_jy).unwrap();
        let sb_from_ca = SurfaceBrightness::from_contrast_per_arcsec2(c_arcsec2, star_flux_jy).unwrap();
        assert!((sb_from_ca.as_jy_per_sr() - sb.as_jy_per_sr()).abs() / sb.as_jy_per_sr() < 1e-14);

        let dmag = contrast_to_delta_mag(1e-4).unwrap();
        assert!((dmag - 10.0).abs() < 1e-12);
        assert!((delta_mag_to_contrast(dmag) - 1e-4).abs() < 1e-16);

        // Error boundaries.
        let point = Beam::circular(Angle::from_rad(0.0)).unwrap();
        assert_eq!(point.jtok(230.0e9), Err(BeamError::ZeroBeamArea));
        assert!(matches!(
            beam.jtok(0.0),
            Err(BeamError::InvalidFrequency { .. })
        ));
        assert!(contrast_to_delta_mag(0.0).is_err());
        assert!(sb.contrast(-1.0, beam.area()).is_err());
    }

    #[cfg(feature = "serde")]
    #[test]
    fn serde_roundtrips_defaults_and_validates_beam() {
        // Default pa_deg = 0 when omitted.
        let beam: Beam =
            serde_json::from_str(r#"{"major_arcsec": 0.25, "minor_arcsec": 0.15}"#).unwrap();
        assert!((beam.major().as_arcsec() - 0.25).abs() < 1e-15);
        assert!((beam.minor().as_arcsec() - 0.15).abs() < 1e-15);
        assert_eq!(beam.pa().as_deg(), 0.0);

        // Full round-trip with explicit position angle.
        let explicit = Beam::new(
            Angle::from_arcsec(0.32),
            Angle::from_arcsec(0.18),
            Angle::from_deg(-42.5),
        )
        .unwrap();
        let encoded = serde_json::to_string(&explicit).unwrap();
        let decoded: Beam = serde_json::from_str(&encoded).unwrap();
        assert!(decoded.approx_eq(explicit, Angle::from_arcsec(1e-12)));

        // Validation: minor > major, negative axis, and unknown fields are rejected.
        assert!(
            serde_json::from_str::<Beam>(r#"{"major_arcsec": 0.1, "minor_arcsec": 0.2}"#).is_err()
        );
        assert!(
            serde_json::from_str::<Beam>(r#"{"major_arcsec": -0.1, "minor_arcsec": 0.1}"#).is_err()
        );
        assert!(
            serde_json::from_str::<Beam>(
                r#"{"major_arcsec": 0.2, "minor_arcsec": 0.1, "extra": 1.0}"#
            )
            .is_err()
        );
    }
}
