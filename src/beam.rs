//! Elliptical Gaussian beam geometry, convolution, and deconvolution.

use std::f64::consts::PI;
use std::ops::{Add, Div, Mul, Neg, Sub};

use thiserror::Error;

use crate::constants::{FWHM_TO_AREA, SIGMA_TO_FWHM};

const DEG_TO_RAD: f64 = PI / 180.0;
const ARCMIN_TO_RAD: f64 = PI / (180.0 * 60.0);
const ARCSEC_TO_RAD: f64 = PI / (180.0 * 3600.0);
const MAS_TO_RAD: f64 = ARCSEC_TO_RAD * 1e-3;
const DEG2_TO_SR: f64 = DEG_TO_RAD * DEG_TO_RAD;
const ARCSEC2_TO_SR: f64 = ARCSEC_TO_RAD * ARCSEC_TO_RAD;
const MAS2_TO_SR: f64 = MAS_TO_RAD * MAS_TO_RAD;

/// Errors returned when constructing or operating on a [`Beam`].
#[derive(Debug, Error, PartialEq)]
pub enum BeamError {
    #[error("beam axes must be finite and nonnegative (major = {major_rad} rad, minor = {minor_rad} rad)")]
    InvalidAxis { major_rad: f64, minor_rad: f64 },

    #[error("beam position angle must be finite ({pa_rad} rad)")]
    InvalidPositionAngle { pa_rad: f64 },

    #[error("beam solid angle must be finite and nonnegative ({area_sr} sr)")]
    InvalidArea { area_sr: f64 },

    #[error("minor axis ({} arcsec) exceeds major axis ({} arcsec)", minor.as_arcsec(), major.as_arcsec())]
    MinorGreaterThanMajor { minor: Angle, major: Angle },

    #[error("beam could not be deconvolved")]
    UnresolvedDeconvolution,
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

/// Two-dimensional elliptical Gaussian beam parameterized by its $\mathrm{FWHM}$
/// major axis, $\mathrm{FWHM}$ minor axis, and position angle (measured East of North).
#[derive(Clone, Copy, Debug)]
pub struct Beam {
    major: Angle,
    minor: Angle,
    pa: Angle,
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

#[cfg(test)]
mod tests {
    use super::BeamError;
    use super::{Angle, Beam, SolidAngle};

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
}
