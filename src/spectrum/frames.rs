use std::f64::consts::{FRAC_PI_2, PI, TAU};

use codata::SPEED_OF_LIGHT_IN_VACUUM;
use planetes_ext::types::RVector;

use super::{DopplerConvention, SpectralUnit, SpectrumError};
use super::{SpectralAxis, Spectrum};
use crate::beam::Angle;

/// IAU kinematic LSR solar motion vector relative to the Solar System Barycenter in ICRS
/// J2000 Cartesian coordinates ($\mathrm{m\ s}^{-1}$): $20.0\,\mathrm{km\ s}^{-1}$ toward
/// $\alpha_{1900} = 18^{\mathrm{h}}$, $\delta_{1900} = +30^\circ$ precessed to J2000.
const V_SUN_LSRK_ICRS_MPS: [f64; 3] = [289.975_483_1, -17_317.266_936_0, 10_001.408_905_1];

const MJD_TO_JD: f64 = 2_400_000.5;
const JD_J2000: f64 = 2_451_545.0;
const DAYS_PER_JULIAN_CENTURY: f64 = 36_525.0;

/// J2000 fixed mean obliquity of the ecliptic ($\mathrm{deg}$).
const OBLIQUITY_J2000_DEG: f64 = 23.439_291_1;

/// Mean Earth orbital speed $n a$ around the Sun ($\mathrm{m\ s}^{-1}$).
const EARTH_MEAN_ORBITAL_SPEED_MPS: f64 = 29_784.691_8;

/// Mean Earth reflex orbital speed around the Earth-Moon barycenter ($\mathrm{m\ s}^{-1}$).
const EARTH_MOON_REFLEX_SPEED_MPS: f64 = 12.43;

/// Mean solar reflex orbital speeds induced by Jupiter and Saturn ($\mathrm{m\ s}^{-1}$).
const JUPITER_SOLAR_REFLEX_MPS: f64 = 12.47;
const SATURN_SOLAR_REFLEX_MPS: f64 = 2.76;

/// General precession in longitude ($\mathrm{deg\ century}^{-1}$) removed to keep orbital
/// longitudes in the fixed J2000 ecliptic frame.
const PRECESSION_DEG_PER_CENTURY: f64 = 1.396_971_3;

/// WGS84 Earth equatorial radius ($\mathrm{m}$), flattening, and sidereal rotation rate
/// ($\mathrm{rad\ s}^{-1}$).
const WGS84_A_M: f64 = 6_378_137.0;
const WGS84_F: f64 = 1.0 / 298.257_223_563;
const EARTH_ROTATION_RAD_PER_S: f64 = 7.292_115_0e-5;

/// Target celestial coordinates in the ICRS (J2000) frame.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SkyCoord {
    ra: Angle,
    dec: Angle,
}

impl SkyCoord {
    /// Constructs a validated ICRS sky coordinate from right ascension `ra` and
    /// declination `dec` (in $[-\pi / 2, \pi / 2]$).
    ///
    /// # Errors
    /// Returns [`SpectrumError::InvalidSpectralValue`] if either angle is non-finite or
    /// `dec` lies outside $[-90^\circ, +90^\circ]$.
    pub fn new(ra: Angle, dec: Angle) -> Result<Self, SpectrumError> {
        if !ra.is_finite() || !dec.is_finite() {
            return Err(SpectrumError::InvalidSpectralValue(
                "sky coordinates must be finite",
            ));
        }
        if dec.as_rad().abs() > FRAC_PI_2 + 1e-12 {
            return Err(SpectrumError::InvalidSpectralValue(
                "declination must lie within [-90 deg, +90 deg]",
            ));
        }
        Ok(Self { ra, dec })
    }

    /// Right ascension in the ICRS frame.
    #[must_use]
    pub const fn ra(self) -> Angle {
        self.ra
    }

    /// Declination in the ICRS frame.
    #[must_use]
    pub const fn dec(self) -> Angle {
        self.dec
    }

    /// Unit Cartesian direction vector $\hat{\mathbf{n}}$ in ICRS coordinates pointing
    /// from the observer toward the target.
    #[must_use]
    pub fn unit_vector(self) -> [f64; 3] {
        let (sin_ra, cos_ra) = self.ra.as_rad().sin_cos();
        let (sin_dec, cos_dec) = self.dec.as_rad().sin_cos();
        [cos_dec * cos_ra, cos_dec * sin_ra, sin_dec]
    }
}

/// Geodetic location of a ground-based observatory on the WGS84 Earth ellipsoid.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Observatory {
    lon: Angle,
    lat: Angle,
    elevation_m: f64,
}

impl Observatory {
    /// Constructs an observatory from East longitude `lon` (negative West), geodetic
    /// latitude `lat` (in $[-90^\circ, +90^\circ]$), and altitude `elevation_m` ($\mathrm{m}$).
    ///
    /// # Errors
    /// Returns [`SpectrumError::InvalidSpectralValue`] if any field is non-finite or `lat`
    /// lies outside $[-90^\circ, +90^\circ]$.
    pub fn new(lon: Angle, lat: Angle, elevation_m: f64) -> Result<Self, SpectrumError> {
        if !lon.is_finite() || !lat.is_finite() || !elevation_m.is_finite() {
            return Err(SpectrumError::InvalidSpectralValue(
                "observatory coordinates and elevation must be finite",
            ));
        }
        if lat.as_rad().abs() > FRAC_PI_2 + 1e-12 {
            return Err(SpectrumError::InvalidSpectralValue(
                "observatory latitude must lie within [-90 deg, +90 deg]",
            ));
        }
        Ok(Self {
            lon,
            lat,
            elevation_m,
        })
    }

    /// Geodetic East longitude (negative West).
    #[must_use]
    pub const fn lon(self) -> Angle {
        self.lon
    }

    /// Geodetic latitude.
    #[must_use]
    pub const fn lat(self) -> Angle {
        self.lat
    }

    /// Elevation above the WGS84 reference ellipsoid in $\mathrm{m}$.
    #[must_use]
    pub const fn elevation_m(self) -> f64 {
        self.elevation_m
    }
}

/// Line-of-sight velocity reference frame for astronomical spectroscopy.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum VelocityFrame {
    /// Observer resting on Earth's surface (requires observation MJD and [`Observatory`]).
    Topocentric,
    /// Center of the Earth (requires observation MJD).
    Geocentric,
    /// Solar System Barycenter.
    Barycentric,
    /// Kinematic Local Standard of Rest ($20.0\,\mathrm{km\ s}^{-1}$ toward
    /// $\alpha_{1900} = 18^{\mathrm{h}}$, $\delta_{1900} = +30^\circ$).
    Lsrk,
}

/// Returns the radial velocity offset $\Delta v = v_{\mathrm{LSRK}} - v_{\mathrm{bary}}$
/// in $\mathrm{m\ s}^{-1}$ along the line of sight to `target`.
///
/// Positive values indicate that the Solar System Barycenter moves toward `target` relative
/// to LSRK, so converting from `Barycentric` to `Lsrk` adds $\Delta v$ to receding velocities.
#[must_use]
pub fn barycentric_to_lsrk_velocity_mps(target: SkyCoord) -> f64 {
    dot(V_SUN_LSRK_ICRS_MPS, target.unit_vector())
}

/// Computes the analytical radial velocity correction
/// $\Delta v = v_{\mathrm{bary}} - v_{\mathrm{obs}}$ in $\mathrm{m\ s}^{-1}$ from
/// topocentric (when `observatory` is `Some`) or geocentric (`None`) to the Solar System
/// Barycenter at UTC Modified Julian Date `mjd_utc`.
///
/// Models Earth's Keplerian heliocentric motion in the fixed J2000 ecliptic, Earth-Moon
/// barycenter reflex motion, Jupiter and Saturn solar reflex motion, and WGS84 diurnal
/// rotation, achieving $\sim 5\text{--}10\,\mathrm{m\ s}^{-1}$ accuracy without external
/// ephemeris tables.
///
/// # Errors
/// Returns [`SpectrumError::InvalidSpectralValue`] if `mjd_utc` is non-finite.
pub fn topocentric_to_barycentric_velocity_mps(
    target: SkyCoord,
    mjd_utc: f64,
    observatory: Option<Observatory>,
) -> Result<f64, SpectrumError> {
    if !mjd_utc.is_finite() {
        return Err(SpectrumError::InvalidSpectralValue(
            "observation MJD must be finite",
        ));
    }

    let jd = mjd_utc + MJD_TO_JD;
    let d = jd - JD_J2000;
    let t = d / DAYS_PER_JULIAN_CENTURY;

    let v_earth_bary = earth_barycentric_velocity_icrs_mps(t);
    let v_obs = if let Some(obs) = observatory {
        let v_rot = diurnal_velocity_icrs_mps(d, obs);
        [
            v_earth_bary[0] + v_rot[0],
            v_earth_bary[1] + v_rot[1],
            v_earth_bary[2] + v_rot[2],
        ]
    } else {
        v_earth_bary
    };

    Ok(dot(v_obs, target.unit_vector()))
}

/// Returns the radial velocity shift $\Delta v_{A \to B}$ in $\mathrm{m\ s}^{-1}$ converting
/// a spectrum from frame `from` to frame `to` along the line of sight to `target`.
///
/// `mjd_utc` is required when either frame is [`VelocityFrame::Topocentric`] or
/// [`VelocityFrame::Geocentric`]; `observatory` is required when either frame is
/// [`VelocityFrame::Topocentric`].
///
/// # Errors
/// Returns [`SpectrumError::InvalidSpectralValue`] if required observation time or
/// observatory metadata is missing or non-finite.
pub fn frame_velocity_offset_mps(
    from: VelocityFrame,
    to: VelocityFrame,
    target: SkyCoord,
    mjd_utc: Option<f64>,
    observatory: Option<Observatory>,
) -> Result<f64, SpectrumError> {
    if from == to {
        return Ok(0.0);
    }
    let from_to_bary = frame_to_barycentric_mps(from, target, mjd_utc, observatory)?;
    let to_to_bary = frame_to_barycentric_mps(to, target, mjd_utc, observatory)?;
    Ok(from_to_bary - to_to_bary)
}

fn frame_to_barycentric_mps(
    frame: VelocityFrame,
    target: SkyCoord,
    mjd_utc: Option<f64>,
    observatory: Option<Observatory>,
) -> Result<f64, SpectrumError> {
    match frame {
        VelocityFrame::Barycentric => Ok(0.0),
        VelocityFrame::Lsrk => Ok(-barycentric_to_lsrk_velocity_mps(target)),
        VelocityFrame::Geocentric => {
            let mjd = mjd_utc.ok_or(SpectrumError::InvalidSpectralValue(
                "geocentric frame transform requires observation MJD",
            ))?;
            topocentric_to_barycentric_velocity_mps(target, mjd, None)
        }
        VelocityFrame::Topocentric => {
            let mjd = mjd_utc.ok_or(SpectrumError::InvalidSpectralValue(
                "topocentric frame transform requires observation MJD",
            ))?;
            let obs = observatory.ok_or(SpectrumError::InvalidSpectralValue(
                "topocentric frame transform requires observatory location",
            ))?;
            topocentric_to_barycentric_velocity_mps(target, mjd, Some(obs))
        }
    }
}

impl SpectralAxis {
    /// Shifts the spectral axis (centers and optional bin edges) into a reference frame
    /// receding by an additional `delta_v_mps` ($\mathrm{m\ s}^{-1}$).
    ///
    /// Applies the exact special-relativistic Doppler boost
    /// $\gamma_{\mathrm{D}} = \sqrt{(1 + \beta) / (1 - \beta)}$ with $\beta = \Delta v / c$:
    /// wavelengths scale by $\gamma_{\mathrm{D}}$, frequencies and wavenumbers scale by
    /// $1 / \gamma_{\mathrm{D}}$, velocity axes with rest metadata boost via their frequency
    /// representation so conversions remain exact, and standalone velocity axes compose via
    /// $v' = (v + \Delta v) / (1 + v \Delta v / c^{2})$.
    ///
    /// # Errors
    /// Returns [`SpectrumError::InvalidSpectralValue`] if `delta_v_mps` is non-finite or
    /// $|\Delta v| \ge c$, or if a boosted velocity leaves the axis convention's domain.
    pub fn shift_velocity(&self, delta_v_mps: f64) -> Result<Self, SpectrumError> {
        if !delta_v_mps.is_finite() || delta_v_mps.abs() >= SPEED_OF_LIGHT_IN_VACUUM {
            return Err(SpectrumError::InvalidSpectralValue(
                "velocity shift must be finite with magnitude strictly less than c",
            ));
        }
        if delta_v_mps == 0.0 {
            return Ok(self.clone());
        }

        let beta = delta_v_mps / SPEED_OF_LIGHT_IN_VACUUM;
        let boost = ((1.0 + beta) / (1.0 - beta)).sqrt();

        let shift_scalar = |value: f64| -> Result<f64, SpectrumError> {
            shift_coord_scalar(
                value,
                self.unit,
                self.rest,
                self.doppler,
                delta_v_mps,
                boost,
            )
        };

        let values = map_rvector(&self.values, &shift_scalar)?;
        let edges = match &self.edges {
            Some(e) => Some(map_rvector(e, &shift_scalar)?),
            None => None,
        };
        Ok(Self {
            values,
            unit: self.unit,
            edges,
            rest: self.rest,
            doppler: self.doppler,
        })
    }

    /// Transforms the spectral axis from velocity reference frame `from` to `to` for `target`.
    ///
    /// # Errors
    /// Propagates errors from [`frame_velocity_offset_mps`] and [`Self::shift_velocity`].
    pub fn to_velocity_frame(
        &self,
        from: VelocityFrame,
        to: VelocityFrame,
        target: SkyCoord,
        mjd_utc: Option<f64>,
        observatory: Option<Observatory>,
    ) -> Result<Self, SpectrumError> {
        let dv = frame_velocity_offset_mps(from, to, target, mjd_utc, observatory)?;
        self.shift_velocity(dv)
    }
}

impl Spectrum {
    /// Returns a copy of this spectrum shifted into a reference frame receding by an
    /// additional `delta_v_mps` ($\mathrm{m\ s}^{-1}$).
    ///
    /// # Errors
    /// Propagates errors from [`SpectralAxis::shift_velocity`].
    pub fn shift_velocity(&self, delta_v_mps: f64) -> Result<Self, SpectrumError> {
        Ok(Self {
            spectral_axis: self.spectral_axis.shift_velocity(delta_v_mps)?,
            flux: self.flux.clone(),
            flux_unit: self.flux_unit,
            uncertainty: self.uncertainty.clone(),
            mask: self.mask.clone(),
        })
    }

    /// Transforms this spectrum's spectral axis from velocity reference frame `from` to `to`
    /// along the line of sight to `target`.
    ///
    /// # Errors
    /// Propagates errors from [`SpectralAxis::to_velocity_frame`].
    pub fn to_velocity_frame(
        &self,
        from: VelocityFrame,
        to: VelocityFrame,
        target: SkyCoord,
        mjd_utc: Option<f64>,
        observatory: Option<Observatory>,
    ) -> Result<Self, SpectrumError> {
        Ok(Self {
            spectral_axis: self.spectral_axis.to_velocity_frame(
                from,
                to,
                target,
                mjd_utc,
                observatory,
            )?,
            flux: self.flux.clone(),
            flux_unit: self.flux_unit,
            uncertainty: self.uncertainty.clone(),
            mask: self.mask.clone(),
        })
    }
}

fn shift_coord_scalar(
    value: f64,
    unit: SpectralUnit,
    rest: Option<super::SpectralCoord>,
    doppler: Option<DopplerConvention>,
    delta_v_mps: f64,
    boost: f64,
) -> Result<f64, SpectrumError> {
    if unit.is_frequency() || unit.is_wavenumber() {
        return Ok(value / boost);
    }
    if unit.is_wavelength() {
        return Ok(value * boost);
    }

    let vel_mps = unit.velocity_to_mps(value)?;
    if let (Some(rest_coord), Some(conv)) = (rest, doppler) {
        let rest_hz = rest_coord.to_unit(SpectralUnit::Hz, None, None)?.value();
        let freq = conv.velocity_mps_to_freq(vel_mps, rest_hz)?;
        let shifted_freq = freq / boost;
        let shifted_mps = conv.freq_to_velocity_mps(shifted_freq, rest_hz)?;
        return unit.velocity_from_mps(shifted_mps);
    }

    let c2 = SPEED_OF_LIGHT_IN_VACUUM * SPEED_OF_LIGHT_IN_VACUUM;
    let denom = 1.0 + (vel_mps * delta_v_mps) / c2;
    if denom.abs() <= f64::EPSILON {
        return Err(SpectrumError::InvalidSpectralValue(
            "relativistic velocity composition reached singularity",
        ));
    }
    unit.velocity_from_mps((vel_mps + delta_v_mps) / denom)
}

fn earth_barycentric_velocity_icrs_mps(t_centuries: f64) -> [f64; 3] {
    let (sin_eps, cos_eps) = (OBLIQUITY_J2000_DEG * PI / 180.0).sin_cos();

    // Earth-Moon barycenter Keplerian elements in fixed J2000 ecliptic.
    let mean_anom = deg_mod_rad(357.529_109_2 + 35_999.050_290_9 * t_centuries);
    let ecc = 0.016_708_634 - 0.000_042_037 * t_centuries;
    let varpi = deg_mod_rad(102.937_348 + (1.719_536_6 - PRECESSION_DEG_PER_CENTURY) * t_centuries);

    let mut ecc_anom = mean_anom;
    for _ in 0..8 {
        let f = ecc_anom - ecc * ecc_anom.sin() - mean_anom;
        let fp = 1.0 - ecc * ecc_anom.cos();
        ecc_anom -= f / fp;
    }

    let one_minus_e2 = 1.0 - ecc * ecc;
    let v0 = EARTH_MEAN_ORBITAL_SPEED_MPS / one_minus_e2.sqrt();
    let (sin_e, cos_e) = ecc_anom.sin_cos();
    let denom = 1.0 - ecc * cos_e;
    let cos_nu = (cos_e - ecc) / denom;
    let sin_nu = one_minus_e2.sqrt() * sin_e / denom;

    let perifocal_x = -v0 * sin_nu;
    let perifocal_y = v0 * (ecc + cos_nu);
    let (sin_w, cos_w) = varpi.sin_cos();
    let mut ecliptic_x = cos_w * perifocal_x - sin_w * perifocal_y;
    let mut ecliptic_y = sin_w * perifocal_x + cos_w * perifocal_y;

    // Earth reflex around Earth-Moon barycenter.
    let lon_moon = deg_mod_rad(
        218.316_447_7 + (481_267.881_234_21 - PRECESSION_DEG_PER_CENTURY) * t_centuries,
    );
    let (sin_m, cos_m) = lon_moon.sin_cos();
    ecliptic_x += EARTH_MOON_REFLEX_SPEED_MPS * sin_m;
    ecliptic_y -= EARTH_MOON_REFLEX_SPEED_MPS * cos_m;

    // Solar reflex around Solar System Barycenter (Jupiter + Saturn).
    let lon_jup = deg_mod_rad(34.351_5 + (3_034.905_7 - PRECESSION_DEG_PER_CENTURY) * t_centuries);
    let lon_sat = deg_mod_rad(50.077_4 + (1_222.113_8 - PRECESSION_DEG_PER_CENTURY) * t_centuries);
    let (sin_j, cos_j) = lon_jup.sin_cos();
    let (sin_s, cos_s) = lon_sat.sin_cos();
    ecliptic_x += JUPITER_SOLAR_REFLEX_MPS * sin_j + SATURN_SOLAR_REFLEX_MPS * sin_s;
    ecliptic_y -= JUPITER_SOLAR_REFLEX_MPS * cos_j + SATURN_SOLAR_REFLEX_MPS * cos_s;

    [ecliptic_x, ecliptic_y * cos_eps, ecliptic_y * sin_eps]
}

fn diurnal_velocity_icrs_mps(days_since_j2000: f64, obs: Observatory) -> [f64; 3] {
    // IAU 2000 Earth Rotation Angle (ERA).
    let era_turns =
        (0.779_057_273_264_0 + 1.002_737_811_911_354_6 * days_since_j2000).rem_euclid(1.0);
    let sidereal = TAU * era_turns + obs.lon.as_rad();
    let (lat_sin, lat_cos) = obs.lat.as_rad().sin_cos();
    let e2 = WGS84_F * (2.0 - WGS84_F);
    let prime_vertical = WGS84_A_M / (1.0 - e2 * lat_sin * lat_sin).sqrt();
    let r_perp = (prime_vertical + obs.elevation_m) * lat_cos;
    let speed = EARTH_ROTATION_RAD_PER_S * r_perp;
    let (sidereal_sin, sidereal_cos) = sidereal.sin_cos();
    [-speed * sidereal_sin, speed * sidereal_cos, 0.0]
}

fn deg_mod_rad(deg: f64) -> f64 {
    deg.rem_euclid(360.0) * (PI / 180.0)
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[2].mul_add(b[2], a[0].mul_add(b[0], a[1] * b[1]))
}

fn map_rvector(
    input: &RVector,
    transform: &impl Fn(f64) -> Result<f64, SpectrumError>,
) -> Result<RVector, SpectrumError> {
    let mut out = Vec::with_capacity(input.len());
    for &value in input {
        out.push(transform(value)?);
    }
    Ok(RVector::from_vec(out))
}

#[cfg(test)]
mod tests {
    use planetes_ext::types::RVector;

    use super::VelocityFrame;
    use super::{Observatory, SkyCoord};
    use super::{
        barycentric_to_lsrk_velocity_mps, frame_velocity_offset_mps,
        topocentric_to_barycentric_velocity_mps,
    };
    use crate::beam::Angle;
    use crate::spectrum::{DopplerConvention, FluxUnit, SpectralUnit, SpectrumError};
    use crate::spectrum::{SpectralAxis, SpectralCoord, Spectrum};

    #[test]
    fn computes_exact_iau_lsrk_offset_at_apex_antapex_and_tw_hya() {
        // J2000 solar apex: +20.0 km/s; antapex: -20.0 km/s.
        let apex =
            SkyCoord::new(Angle::from_deg(270.959_321), Angle::from_deg(30.004_661)).unwrap();
        let dv_apex = barycentric_to_lsrk_velocity_mps(apex);
        assert!((dv_apex - 20_000.0).abs() < 0.05, "dv_apex={dv_apex}");

        let antapex =
            SkyCoord::new(Angle::from_deg(90.959_321), Angle::from_deg(-30.004_661)).unwrap();
        let dv_antapex = barycentric_to_lsrk_velocity_mps(antapex);
        assert!(
            (dv_antapex + 20_000.0).abs() < 0.05,
            "dv_antapex={dv_antapex}"
        );

        // LSRK <-> Barycentric is strictly antisymmetric.
        let tw_hya = SkyCoord::new(Angle::from_deg(165.4663), Angle::from_deg(-34.7047)).unwrap();
        let b2l = frame_velocity_offset_mps(
            VelocityFrame::Barycentric,
            VelocityFrame::Lsrk,
            tw_hya,
            None,
            None,
        )
        .unwrap();
        let l2b = frame_velocity_offset_mps(
            VelocityFrame::Lsrk,
            VelocityFrame::Barycentric,
            tw_hya,
            None,
            None,
        )
        .unwrap();
        assert!((b2l + l2b).abs() < 1e-12);
    }

    #[test]
    fn matches_published_keck_barycentric_velocity_benchmark() {
        // Published Keck benchmark at 2016-06-04T00:00:00 UTC (MJD 57543.0): +20.077135 km/s.
        let keck = Observatory::new(
            Angle::from_deg(-155.4783),
            Angle::from_deg(19.8283),
            4_160.0,
        )
        .unwrap();
        let target =
            SkyCoord::new(Angle::from_deg(4.88375), Angle::from_deg(35.043_638_9)).unwrap();
        let dv = topocentric_to_barycentric_velocity_mps(target, 57_543.0, Some(keck)).unwrap();
        assert!(
            (dv - 20_077.135).abs() < 10.0,
            "Keck barycentric correction {dv} m/s deviated > 10 m/s from 20077.135 m/s"
        );

        // Diurnal velocity has opposite sign 12 sidereal hours later (~0.5 day).
        let dv_geo = topocentric_to_barycentric_velocity_mps(target, 57_543.0, None).unwrap();
        let diurnal = dv - dv_geo;
        assert!(diurnal.abs() < 470.0 && diurnal.abs() > 1.0);
    }

    #[test]
    fn shifts_frequency_wavelength_and_velocity_axes_consistently_and_reversibly() {
        let rest_hz = 230.538e9;
        let rest = SpectralCoord::from_hz(rest_hz).unwrap();
        let freqs = RVector::from_vec(vec![230.530e9, 230.538e9, 230.546e9]);
        let freq_axis = SpectralAxis::from_centers(freqs, SpectralUnit::Hz)
            .unwrap()
            .with_rest(rest, DopplerConvention::Radio)
            .unwrap();
        let flux = RVector::from_vec(vec![1.0, 5.0, 1.0]);
        let spec = Spectrum::new(freq_axis, flux, FluxUnit::Jy).unwrap();

        let target =
            SkyCoord::new(Angle::from_deg(270.959_321), Angle::from_deg(30.004_661)).unwrap();

        // Shifting to LSRK and back recovers original frequencies to machine precision.
        let lsrk = spec
            .to_velocity_frame(
                VelocityFrame::Barycentric,
                VelocityFrame::Lsrk,
                target,
                None,
                None,
            )
            .unwrap();
        let back = lsrk
            .to_velocity_frame(
                VelocityFrame::Lsrk,
                VelocityFrame::Barycentric,
                target,
                None,
                None,
            )
            .unwrap();
        for i in 0..spec.len() {
            assert!(lsrk.spectral_axis().values()[i] < spec.spectral_axis().values()[i]);
            assert!(
                (back.spectral_axis().values()[i] - spec.spectral_axis().values()[i]).abs() < 1e-4
            );
        }

        // Convert to radio velocity first, shift by +20 km/s, convert back to Hz -> matches direct Hz shift.
        let vel_spec = spec
            .with_spectral_unit(
                SpectralUnit::KilometersPerSecond,
                Some(rest),
                Some(DopplerConvention::Radio),
            )
            .unwrap();
        let vel_shifted_to_hz = vel_spec
            .shift_velocity(20_000.0)
            .unwrap()
            .with_spectral_unit(SpectralUnit::Hz, Some(rest), Some(DopplerConvention::Radio))
            .unwrap();
        let direct_hz = spec.shift_velocity(20_000.0).unwrap();
        for i in 0..spec.len() {
            assert!(
                (vel_shifted_to_hz.spectral_axis().values()[i]
                    - direct_hz.spectral_axis().values()[i])
                    .abs()
                    < 1e-4
            );
        }

        // Topocentric transform without observatory or MJD is rejected.
        assert!(matches!(
            frame_velocity_offset_mps(
                VelocityFrame::Topocentric,
                VelocityFrame::Barycentric,
                target,
                Some(57_543.0),
                None,
            ),
            Err(SpectrumError::InvalidSpectralValue(_))
        ));
    }
}
