use std::path::Path;

use fitsio::FitsFile;
use fitsio::errors::Error as FitsioError;
use fitsio::hdu::DescribesHdu;
use fitsio::hdu::FitsHdu;
use fitsio::hdu::HduInfo;
use fitsio::images::ImageDescription;
use fitsio::images::ImageType;
use planetes_ext::types::{RTensor, RVector};

use super::usize_to_f64;
use super::{CubeError, SpatialAxisUnit};
use super::{SpatialWcs, SpectralCube};
use crate::beam::Beam;
use crate::beam::{BeamError, FitsBeam};
use crate::beam::{read_fits_beams_hdu, write_fits_beams_table};
use crate::spectrum::{DopplerConvention, FluxUnit, SpectralUnit};
use crate::spectrum::{SpectralAxis, SpectralCoord};

const CFITSIO_KEY_NO_EXIST: i32 = 202;
const CFITSIO_BAD_HDU_NUM: i32 = 301;

impl SpectralCube {
    /// Reads a 3D (or 4D single-Stokes) spectral cube from `hdu` in an open [`FitsFile`].
    ///
    /// Supports both linear WCS (`CDELT1`/`CDELT2`/`CDELT3`) and `CD`-matrix headers
    /// (`CD1_1`..`CD2_2`, `CD3_3`), linear and logarithmic (`-LOG`) spectral axes including
    /// `WAVE` and `AWAV`, scaled `BUNIT` prefixes (e.g., `10**(-20)*erg/s/cm**2/Angstrom`),
    /// optional rest frequency/wavelength (`RESTFRQ`, `RESTFREQ`, or `RESTWAV`), and optional
    /// Gaussian beam metadata (`BEAMS` table or header `BMAJ`/`BMIN`/`BPA`).
    ///
    /// # Errors
    /// Returns [`CubeError`] if the HDU layout is not 3D (or 4D with `NAXIS4 == 1`),
    /// if WCS or unit keywords are unsupported, or if beam validation fails.
    pub fn from_fits_hdu(fits_file: &mut FitsFile, hdu: &FitsHdu) -> Result<Self, CubeError> {
        let HduInfo::ImageInfo { shape, .. } = &hdu.info else {
            return Err(CubeError::UnsupportedFitsLayout(
                "HDU is not an image".to_string(),
            ));
        };

        let (n_spec, ny, nx) = match shape.as_slice() {
            [ns, ny, nx] | [1, ns, ny, nx] => (*ns, *ny, *nx),
            other => {
                return Err(CubeError::UnsupportedFitsLayout(format!(
                    "expected 3D or single-Stokes 4D cube, got shape {other:?}"
                )));
            }
        };
        if n_spec == 0 || ny == 0 || nx == 0 {
            return Err(CubeError::EmptyCube);
        }

        let raw: Vec<f64> = hdu.read_image(fits_file)?;
        let mut data = RTensor::from_shape_vec((n_spec, ny, nx), raw)
            .map_err(|err| CubeError::Fits(err.to_string()))?;

        let spatial_wcs = read_spatial_wcs(fits_file, hdu)?;
        let spectral_axis = read_spectral_axis(fits_file, hdu, n_spec)?;
        let bunit_raw = read_optional_string(fits_file, hdu, "BUNIT")?;
        let (flux_unit, bunit_scale) = parse_bunit_with_scale(bunit_raw.as_deref())?;
        if (bunit_scale - 1.0).abs() > 0.0 {
            data.mapv_inplace(|v| v * bunit_scale);
        }

        let beam = read_cube_beam(fits_file, hdu)?;

        let mut cube = Self::new(data, spectral_axis, spatial_wcs, flux_unit)?;
        if let Some(b) = beam {
            cube = cube.with_beam(b)?;
        }
        Ok(cube)
    }

    /// Reads a 3D (or 4D single-Stokes) spectral cube from the primary HDU of an open
    /// [`FitsFile`].
    ///
    /// # Errors
    /// Propagates errors from [`Self::from_fits_hdu`].
    pub fn from_fits_file(fits_file: &mut FitsFile) -> Result<Self, CubeError> {
        let primary = fits_file.primary_hdu()?;
        Self::from_fits_hdu(fits_file, &primary)
    }

    /// Opens a FITS file at `path` and reads a [`SpectralCube`] from the primary HDU.
    ///
    /// # Errors
    /// Returns [`CubeError`] if the file cannot be opened or fails cube validation.
    pub fn from_fits_path(path: impl AsRef<Path>) -> Result<Self, CubeError> {
        let mut fits_file = FitsFile::open(path)?;
        Self::from_fits_file(&mut fits_file)
    }

    /// Opens a FITS file at `path` and reads a [`SpectralCube`] from the specified HDU
    /// (by 0-based index or extension name, e.g., `"SCI"`, `"DATA"`, or `1`).
    ///
    /// # Errors
    /// Returns [`CubeError`] if opening the file, locating the HDU, or parsing the cube fails.
    pub fn from_fits_path_hdu<T: DescribesHdu>(
        path: impl AsRef<Path>,
        hdu_description: T,
    ) -> Result<Self, CubeError> {
        let mut fits_file = FitsFile::open(path)?;
        let hdu = fits_file.hdu(hdu_description)?;
        Self::from_fits_hdu(&mut fits_file, &hdu)
    }

    /// Writes the cube to a FITS file at `path` (overwriting if it already exists).
    ///
    /// Writes a 3D `Double` primary HDU in `(n_spec, ny, nx)` order with spatial and
    /// spectral WCS keywords, `BUNIT`, optional `RESTFRQ`, `NaN`-blanked masked voxels,
    /// and beam metadata (`BMAJ`/`BMIN`/`BPA` for a single beam or a `BEAMS` binary table).
    ///
    /// # Errors
    /// Returns [`CubeError`] if FITS creation or writing fails.
    pub fn write_fits_path(&self, path: impl AsRef<Path>) -> Result<(), CubeError> {
        let (n_spec, ny, nx) = self.shape();
        let desc = ImageDescription {
            data_type: ImageType::Double,
            dimensions: &[n_spec, ny, nx],
        };
        let mut fits_file = FitsFile::create(path)
            .with_custom_primary(&desc)
            .overwrite()
            .open()?;
        let primary = fits_file.primary_hdu()?;

        let mut buffer = Vec::with_capacity(n_spec * ny * nx);
        for k in 0..n_spec {
            for y in 0..ny {
                for x in 0..nx {
                    if self.is_masked(k, y, x) {
                        buffer.push(f64::NAN);
                    } else {
                        buffer.push(self.data[[k, y, x]]);
                    }
                }
            }
        }
        primary.write_image(&mut fits_file, &buffer)?;

        write_spatial_wcs(&mut fits_file, &primary, &self.spatial_wcs)?;
        write_spectral_axis(&mut fits_file, &primary, &self.spectral_axis)?;
        primary.write_key(&mut fits_file, "BUNIT", bunit_to_fits_str(self.flux_unit))?;

        match &self.beam {
            Some(FitsBeam::Single(beam)) => beam.write_fits_hdu(&mut fits_file, &primary)?,
            Some(FitsBeam::Table(beams)) => {
                let _ = write_fits_beams_table(&mut fits_file, beams)?;
            }
            None => {}
        }

        Ok(())
    }
}

pub(crate) fn write_spatial_wcs(
    fits_file: &mut FitsFile,
    hdu: &FitsHdu,
    wcs: &SpatialWcs,
) -> Result<(), CubeError> {
    hdu.write_key(fits_file, "CTYPE1", wcs.ctype1.as_str())?;
    hdu.write_key(fits_file, "CTYPE2", wcs.ctype2.as_str())?;
    hdu.write_key(fits_file, "CUNIT1", wcs.unit.fits_unit_str())?;
    hdu.write_key(fits_file, "CUNIT2", wcs.unit.fits_unit_str())?;
    hdu.write_key(fits_file, "CRPIX1", wcs.crpix1)?;
    hdu.write_key(fits_file, "CRPIX2", wcs.crpix2)?;
    hdu.write_key(fits_file, "CRVAL1", wcs.crval1)?;
    hdu.write_key(fits_file, "CRVAL2", wcs.crval2)?;
    hdu.write_key(fits_file, "CDELT1", wcs.cdelt1)?;
    hdu.write_key(fits_file, "CDELT2", wcs.cdelt2)?;
    Ok(())
}

pub(crate) fn read_spatial_wcs(
    fits_file: &mut FitsFile,
    hdu: &FitsHdu,
) -> Result<SpatialWcs, CubeError> {
    let ctype1 = read_optional_string(fits_file, hdu, "CTYPE1")?
        .unwrap_or_else(|| "RA---SIN".to_string());
    let ctype2 = read_optional_string(fits_file, hdu, "CTYPE2")?
        .unwrap_or_else(|| "DEC--SIN".to_string());
    let cunit1 = read_optional_string(fits_file, hdu, "CUNIT1")?;
    let unit = parse_spatial_unit(cunit1.as_deref())?;

    let crpix1 = read_optional_f64(fits_file, hdu, "CRPIX1")?.unwrap_or(1.0);
    let crpix2 = read_optional_f64(fits_file, hdu, "CRPIX2")?.unwrap_or(1.0);
    let crval1 = read_optional_f64(fits_file, hdu, "CRVAL1")?.unwrap_or(0.0);
    let crval2 = read_optional_f64(fits_file, hdu, "CRVAL2")?.unwrap_or(0.0);
    let (cdelt1, cdelt2) = read_spatial_scales(fits_file, hdu)?;

    let wcs = SpatialWcs {
        ctype1,
        ctype2,
        crpix1,
        crpix2,
        crval1,
        crval2,
        cdelt1,
        cdelt2,
        unit,
    };
    wcs.validate()?;
    Ok(wcs)
}

fn read_spatial_scales(fits_file: &mut FitsFile, hdu: &FitsHdu) -> Result<(f64, f64), CubeError> {
    let cdelt1 = read_optional_f64(fits_file, hdu, "CDELT1")?;
    let cdelt2 = read_optional_f64(fits_file, hdu, "CDELT2")?;
    if let (Some(d1), Some(d2)) = (cdelt1, cdelt2) {
        return Ok((d1, d2));
    }

    let cd11 = read_optional_f64(fits_file, hdu, "CD1_1")?;
    let cd22 = read_optional_f64(fits_file, hdu, "CD2_2")?;
    if let (Some(c11), Some(c22)) = (cd11, cd22) {
        let c12 = read_optional_f64(fits_file, hdu, "CD1_2")?.unwrap_or(0.0);
        let c21 = read_optional_f64(fits_file, hdu, "CD2_1")?.unwrap_or(0.0);
        let s1 = c11.hypot(c21);
        let s2 = c12.hypot(c22);
        let signed_1 = if c11 < 0.0 { -s1 } else { s1 };
        let signed_2 = if c22 < 0.0 { -s2 } else { s2 };
        return Ok((signed_1, signed_2));
    }

    if cdelt1.is_none() {
        Err(CubeError::InvalidWcs(
            "FITS cube header is missing CDELT1 (and CD1_1)",
        ))
    } else {
        Err(CubeError::InvalidWcs(
            "FITS cube header is missing CDELT2 (and CD2_2)",
        ))
    }
}

fn read_cube_beam(fits_file: &mut FitsFile, hdu: &FitsHdu) -> Result<Option<FitsBeam>, CubeError> {
    match fits_file.hdu("BEAMS") {
        Ok(beams_hdu) => Ok(Some(FitsBeam::Table(read_fits_beams_hdu(
            fits_file, &beams_hdu,
        )?))),
        Err(FitsioError::Fits(err)) if err.status == CFITSIO_BAD_HDU_NUM => {
            match Beam::from_fits_hdu(fits_file, hdu) {
                Ok(beam) => Ok(Some(FitsBeam::Single(beam))),
                Err(BeamError::MissingFitsBeam) => Ok(None),
                Err(err) => Err(err.into()),
            }
        }
        Err(err) => Err(err.into()),
    }
}

fn read_spectral_axis(
    fits_file: &mut FitsFile,
    hdu: &FitsHdu,
    n_spec: usize,
) -> Result<SpectralAxis, CubeError> {
    let ctype3 = read_optional_string(fits_file, hdu, "CTYPE3")?
        .unwrap_or_else(|| "FREQ".to_string());
    let cunit3 = read_optional_string(fits_file, hdu, "CUNIT3")?;
    let (unit, default_doppler, is_log) = parse_spectral_ctype_unit(&ctype3, cunit3.as_deref())?;

    let crpix3 = read_optional_f64(fits_file, hdu, "CRPIX3")?.unwrap_or(1.0);
    let crval3 = read_optional_f64(fits_file, hdu, "CRVAL3")?.ok_or(CubeError::InvalidWcs(
        "FITS cube header is missing CRVAL3",
    ))?;
    let cdelt3 = read_optional_f64(fits_file, hdu, "CDELT3")?
        .or(read_optional_f64(fits_file, hdu, "CD3_3")?)
        .ok_or(CubeError::InvalidWcs(
            "FITS cube header is missing CDELT3 (and CD3_3)",
        ))?;

    let values = if is_log {
        if !crval3.is_finite() || crval3 <= 0.0 || !cdelt3.is_finite() || cdelt3 == 0.0 {
            return Err(CubeError::InvalidWcs(
                "logarithmic spectral WCS requires positive CRVAL3 and nonzero CDELT3",
            ));
        }
        let d_ln = cdelt3 / crval3;
        RVector::from_shape_fn(n_spec, |k| {
            crval3 * ((usize_to_f64(k + 1) - crpix3) * d_ln).exp()
        })
    } else {
        RVector::from_shape_fn(n_spec, |k| {
            (usize_to_f64(k + 1) - crpix3).mul_add(cdelt3, crval3)
        })
    };
    let mut axis = SpectralAxis::from_centers(values, unit)?;

    let rest = if let Some(rest_hz) = read_optional_f64(fits_file, hdu, "RESTFRQ")?
        .or(read_optional_f64(fits_file, hdu, "RESTFREQ")?)
    {
        if rest_hz > 0.0 && rest_hz.is_finite() {
            Some(SpectralCoord::from_hz(rest_hz)?)
        } else {
            None
        }
    } else if let Some(rest_m) = read_optional_f64(fits_file, hdu, "RESTWAV")? {
        if rest_m > 0.0 && rest_m.is_finite() {
            Some(SpectralCoord::new(rest_m, SpectralUnit::Meter)?)
        } else {
            None
        }
    } else {
        None
    };

    if let Some(rest_coord) = rest {
        axis = axis.with_rest(rest_coord, default_doppler)?;
    }

    Ok(axis)
}

fn write_spectral_axis(
    fits_file: &mut FitsFile,
    hdu: &FitsHdu,
    axis: &SpectralAxis,
) -> Result<(), CubeError> {
    let (base_ctype, cunit3) = spectral_unit_to_fits(axis.unit(), axis.doppler());
    let vals = axis.values();
    let n = vals.len();
    let crval3 = vals[0];
    let is_log = is_log_spaced(vals);
    let (ctype3, cdelt3) = if is_log {
        let log_ctype = match base_ctype {
            "WAVE" => "WAVE-LOG",
            "FREQ" => "FREQ-LOG",
            other => other,
        };
        let d_ln = (vals[n - 1] / vals[0]).ln() / usize_to_f64(n - 1);
        (log_ctype, crval3 * d_ln)
    } else if n >= 2 {
        (base_ctype, (vals[n - 1] - vals[0]) / usize_to_f64(n - 1))
    } else {
        (base_ctype, 1.0)
    };

    hdu.write_key(fits_file, "CTYPE3", ctype3)?;
    hdu.write_key(fits_file, "CUNIT3", cunit3)?;
    hdu.write_key(fits_file, "CRPIX3", 1.0_f64)?;
    hdu.write_key(fits_file, "CRVAL3", crval3)?;
    hdu.write_key(fits_file, "CDELT3", cdelt3)?;

    if let Some(rest) = axis.rest() {
        let rest_hz = rest.to_hz(None, None)?;
        hdu.write_key(fits_file, "RESTFRQ", rest_hz)?;
    }
    Ok(())
}

fn is_log_spaced(vals: &RVector) -> bool {
    let n = vals.len();
    if n < 3 || vals[0] <= 0.0 || vals[n - 1] <= 0.0 {
        return false;
    }
    let avg_lin = (vals[n - 1] - vals[0]) / usize_to_f64(n - 1);
    if avg_lin.abs() <= f64::EPSILON {
        return false;
    }
    let max_lin_dev = (0..(n - 1))
        .map(|i| ((vals[i + 1] - vals[i]) - avg_lin).abs() / avg_lin.abs())
        .fold(0.0_f64, f64::max);
    if max_lin_dev <= 1e-5 {
        return false;
    }
    let avg_log = (vals[n - 1] / vals[0]).ln() / usize_to_f64(n - 1);
    let max_log_dev = (0..(n - 1))
        .map(|i| ((vals[i + 1] / vals[i]).ln() - avg_log).abs() / avg_log.abs())
        .fold(0.0_f64, f64::max);
    max_log_dev <= 1e-5
}

fn parse_spatial_unit(raw: Option<&str>) -> Result<SpatialAxisUnit, CubeError> {
    let Some(s) = raw else {
        return Ok(SpatialAxisUnit::Deg);
    };
    match s.trim().to_ascii_lowercase().as_str() {
        "" | "deg" | "degree" | "degrees" => Ok(SpatialAxisUnit::Deg),
        "arcsec" | "arcsecs" | "arcsecond" | "arcseconds" => Ok(SpatialAxisUnit::Arcsec),
        "au" => Ok(SpatialAxisUnit::Au),
        _ => Err(CubeError::UnsupportedFitsUnit(s.trim().to_string())),
    }
}

fn parse_spectral_ctype_unit(
    ctype3: &str,
    cunit3: Option<&str>,
) -> Result<(SpectralUnit, DopplerConvention, bool), CubeError> {
    let ct = ctype3.trim().to_ascii_uppercase();
    let is_log = ct.ends_with("-LOG");
    let (default_unit, doppler) = if ct.starts_with("FREQ") {
        (SpectralUnit::Hz, DopplerConvention::Radio)
    } else if ct.starts_with("WAVE") || ct.starts_with("AWAV") {
        (SpectralUnit::Meter, DopplerConvention::Optical)
    } else if ct.starts_with("VRAD") {
        (SpectralUnit::MetersPerSecond, DopplerConvention::Radio)
    } else if ct.starts_with("VOPT") {
        (SpectralUnit::MetersPerSecond, DopplerConvention::Optical)
    } else if ct.starts_with("VELO") {
        (
            SpectralUnit::MetersPerSecond,
            DopplerConvention::Relativistic,
        )
    } else {
        return Err(CubeError::UnsupportedFitsLayout(format!(
            "unsupported spectral CTYPE3 `{ctype3}`"
        )));
    };

    let unit = match cunit3.map(str::trim).filter(|s| !s.is_empty()) {
        None => default_unit,
        Some(u) => match u.to_ascii_lowercase().as_str() {
            "hz" => SpectralUnit::Hz,
            "khz" => SpectralUnit::KHz,
            "mhz" => SpectralUnit::MHz,
            "ghz" => SpectralUnit::GHz,
            "m" => SpectralUnit::Meter,
            "mm" => SpectralUnit::Millimeter,
            "um" | "micron" | "microns" => SpectralUnit::Micrometer,
            "nm" => SpectralUnit::Nanometer,
            "angstrom" | "angstroms" | "a" | "aa" => SpectralUnit::Angstrom,
            "cm-1" | "cm^-1" | "1/cm" => SpectralUnit::InvCm,
            "m/s" | "m s-1" | "m s^-1" => SpectralUnit::MetersPerSecond,
            "km/s" | "km s-1" | "km s^-1" => SpectralUnit::KilometersPerSecond,
            _ => return Err(CubeError::UnsupportedFitsUnit(u.to_string())),
        },
    };
    Ok((unit, doppler, is_log))
}

fn spectral_unit_to_fits(
    unit: SpectralUnit,
    doppler: Option<DopplerConvention>,
) -> (&'static str, &'static str) {
    match unit {
        SpectralUnit::Hz => ("FREQ", "Hz"),
        SpectralUnit::KHz => ("FREQ", "kHz"),
        SpectralUnit::MHz => ("FREQ", "MHz"),
        SpectralUnit::GHz => ("FREQ", "GHz"),
        SpectralUnit::Meter => ("WAVE", "m"),
        SpectralUnit::Millimeter => ("WAVE", "mm"),
        SpectralUnit::Micrometer => ("WAVE", "um"),
        SpectralUnit::Nanometer => ("WAVE", "nm"),
        SpectralUnit::Angstrom => ("WAVE", "Angstrom"),
        SpectralUnit::InvCm => ("FREQ", "cm-1"),
        SpectralUnit::MetersPerSecond => (doppler_ctype(doppler), "m/s"),
        SpectralUnit::KilometersPerSecond => (doppler_ctype(doppler), "km/s"),
    }
}

const fn doppler_ctype(doppler: Option<DopplerConvention>) -> &'static str {
    match doppler {
        Some(DopplerConvention::Optical) => "VOPT",
        Some(DopplerConvention::Relativistic) => "VELO",
        Some(DopplerConvention::Radio) | None => "VRAD",
    }
}

pub(crate) fn parse_bunit_with_scale(raw: Option<&str>) -> Result<(FluxUnit, f64), CubeError> {
    let Some(s) = raw else {
        return Ok((FluxUnit::Dimensionless, 1.0));
    };
    let trimmed = s.trim();
    if trimmed.is_empty() {
        return Ok((FluxUnit::Dimensionless, 1.0));
    }

    let (scale, rest) = split_bunit_scale_prefix(trimmed)?;
    let collapsed: String = rest.split_whitespace().collect::<Vec<_>>().join(" ");

    // Check case-sensitive SI prefix distinctions (`mJy` vs `MJy`, `mK` vs `K`) first.
    match collapsed.as_str() {
        "mJy/beam" | "mJy beam-1" | "mJy beam^-1" | "mJy beam**-1" => {
            return Ok((FluxUnit::MilliJyPerBeam, scale));
        }
        "mJy" | "mJy/pixel" | "mJy/pix" => return Ok((FluxUnit::MilliJy, scale)),
        "MJy/sr" | "MJy sr-1" | "MJy sr^-1" | "MJy sr**-1" => {
            return Ok((FluxUnit::MJyPerSr, scale));
        }
        "mK" => return Ok((FluxUnit::MilliKelvin, scale)),
        "MJy/beam" | "MJy beam-1" | "mJy/sr" | "mJy sr-1" | "MK" => {
            return Err(CubeError::UnsupportedFitsUnit(trimmed.to_string()));
        }
        _ => {}
    }

    let lower = collapsed.to_ascii_lowercase();
    let unit = match lower.as_str() {
        "" | "dimensionless" => FluxUnit::Dimensionless,
        "jy/beam" | "jy beam-1" | "jy beam^-1" | "jy beam**-1" => FluxUnit::JyPerBeam,
        "jy" | "jy/pixel" | "jy/pix" => FluxUnit::Jy,
        "jy/sr" | "jy sr-1" | "jy sr^-1" | "jy sr**-1" => FluxUnit::JyPerSr,
        "k" | "kelvin" => FluxUnit::Kelvin,
        "millikelvin" => FluxUnit::MilliKelvin,
        "erg s-1 cm-2 hz-1 sr-1"
        | "erg/s/cm^2/hz/sr"
        | "erg/s/cm**2/hz/sr"
        | "erg/s/cm2/hz/sr"
        | "erg cm-2 s-1 hz-1 sr-1" => FluxUnit::ErgPerSPerCm2PerHzPerSr,
        "erg s-1 cm-2 hz-1" | "erg/s/cm^2/hz" | "erg/s/cm**2/hz" | "erg/s/cm2/hz"
        | "erg cm-2 s-1 hz-1" => FluxUnit::ErgPerSPerCm2PerHz,
        "erg s-1 cm-2 a-1"
        | "erg s-1 cm-2 angstrom-1"
        | "erg/s/cm^2/a"
        | "erg/s/cm**2/a"
        | "erg/s/cm2/a"
        | "erg/s/cm^2/angstrom"
        | "erg/s/cm**2/angstrom"
        | "erg/s/cm2/angstrom"
        | "erg cm-2 s-1 a-1"
        | "erg cm-2 s-1 angstrom-1" => FluxUnit::ErgPerSPerCm2PerAngstrom,
        "w m-2 um-1" | "w/m^2/um" | "w/m**2/um" | "w/m2/um" | "w/m^2/micron" | "w/m**2/micron"
        | "w/m2/micron" => FluxUnit::WPerM2PerUm,
        _ => return Err(CubeError::UnsupportedFitsUnit(trimmed.to_string())),
    };
    Ok((unit, scale))
}

fn split_bunit_scale_prefix(s: &str) -> Result<(f64, &str), CubeError> {
    if let Some(after_10) = s.strip_prefix("10**").or_else(|| s.strip_prefix("10^")) {
        let (exp_str, rem) = if let Some(inner) = after_10.strip_prefix('(') {
            let Some(close) = inner.find(')') else {
                return Err(CubeError::UnsupportedFitsUnit(s.to_string()));
            };
            (&inner[..close], &inner[(close + 1)..])
        } else {
            let end = after_10
                .find(|c: char| !(c.is_ascii_digit() || c == '+' || c == '-' || c == '.'))
                .unwrap_or(after_10.len());
            (&after_10[..end], &after_10[end..])
        };
        let exp: f64 = exp_str
            .trim()
            .parse()
            .map_err(|_| CubeError::UnsupportedFitsUnit(s.to_string()))?;
        let scale = 10.0_f64.powf(exp);
        if !scale.is_finite() || scale <= 0.0 {
            return Err(CubeError::UnsupportedFitsUnit(s.to_string()));
        }
        let unit_part = rem.trim_start().trim_start_matches('*').trim_start();
        return Ok((scale, unit_part));
    }

    let first_sep = s.find(|c: char| c == '*' || c.is_whitespace());
    if let Some(idx) = first_sep {
        let head = &s[..idx];
        if head.chars().any(|c| c.is_ascii_digit())
            && let Ok(scale) = head.parse::<f64>()
        {
            if !scale.is_finite() || scale <= 0.0 {
                return Err(CubeError::UnsupportedFitsUnit(s.to_string()));
            }
            let unit_part = s[idx..].trim_start().trim_start_matches('*').trim_start();
            return Ok((scale, unit_part));
        }
    }

    Ok((1.0, s))
}

pub(crate) const fn bunit_to_fits_str(unit: FluxUnit) -> &'static str {
    match unit {
        FluxUnit::Jy => "Jy",
        FluxUnit::MilliJy => "mJy",
        FluxUnit::JyPerBeam => "Jy/beam",
        FluxUnit::MilliJyPerBeam => "mJy/beam",
        FluxUnit::JyPerSr => "Jy/sr",
        FluxUnit::MJyPerSr => "MJy/sr",
        FluxUnit::Kelvin => "K",
        FluxUnit::MilliKelvin => "mK",
        FluxUnit::WPerM2PerUm => "W m-2 um-1",
        FluxUnit::ErgPerSPerCm2PerHz => "erg s-1 cm-2 Hz-1",
        FluxUnit::ErgPerSPerCm2PerHzPerSr => "erg s-1 cm-2 Hz-1 sr-1",
        FluxUnit::ErgPerSPerCm2PerAngstrom => "erg s-1 cm-2 A-1",
        FluxUnit::Dimensionless => "",
    }
}

fn read_optional_f64(
    fits_file: &mut FitsFile,
    hdu: &FitsHdu,
    key: &str,
) -> Result<Option<f64>, CubeError> {
    match hdu.read_key::<f64>(fits_file, key) {
        Ok(value) => Ok(Some(value)),
        Err(FitsioError::Fits(err)) if err.status == CFITSIO_KEY_NO_EXIST => Ok(None),
        Err(err) => Err(err.into()),
    }
}

pub(crate) fn read_optional_string(
    fits_file: &mut FitsFile,
    hdu: &FitsHdu,
    key: &str,
) -> Result<Option<String>, CubeError> {
    match hdu.read_key::<String>(fits_file, key) {
        Ok(value) => Ok(Some(value)),
        Err(FitsioError::Fits(err)) if err.status == CFITSIO_KEY_NO_EXIST => Ok(None),
        Err(err) => Err(err.into()),
    }
}

#[cfg(test)]
mod tests {
    use std::fs;
    use std::path::PathBuf;

    use fitsio::FitsFile;
    use fitsio::images::ImageDescription;
    use fitsio::images::ImageType;
    use planetes_ext::types::{RTensor, RVector};

    use super::SpatialAxisUnit;
    use super::{SpatialWcs, SpectralCube};
    use crate::beam::FitsBeam;
    use crate::beam::{Angle, Beam};
    use crate::spectrum::{DopplerConvention, FluxUnit, SpectralUnit};
    use crate::spectrum::{SpectralAxis, SpectralCoord};

    fn temp_fits_path(label: &str) -> PathBuf {
        std::env::temp_dir().join(format!("spectre_cube_{}_{}.fits", std::process::id(), label))
    }

    #[test]
    fn roundtrips_3d_alma_cube_with_descending_axis_beams_table_cutout_and_slab() {
        let path = temp_fits_path("alma_varying_beams");
        let n_spec = 5;
        let ny = 6;
        let nx = 8;

        let data = RTensor::from_shape_fn((n_spec, ny, nx), |(k, y, x)| {
            f64::from(u32::try_from(k * 100 + y * 10 + x).unwrap())
        });
        let rest = SpectralCoord::from_ghz(230.538).unwrap();
        // Descending frequency axis (typical of ALMA spectral windows).
        let freq_hz = RVector::from_vec(vec![
            230.542e9, 230.540e9, 230.538e9, 230.536e9, 230.534e9,
        ]);
        let axis = SpectralAxis::from_centers(freq_hz, SpectralUnit::Hz)
            .unwrap()
            .with_rest(rest, DopplerConvention::Radio)
            .unwrap();
        let wcs = SpatialWcs::celestial_sin(165.466, -34.704, Angle::from_arcsec(0.05), nx, ny)
            .unwrap();
        let beams: Vec<Beam> = (0..n_spec)
            .map(|k| {
                let delta = 0.01 * f64::from(u32::try_from(k).unwrap());
                Beam::new(
                    Angle::from_arcsec(0.18 + delta),
                    Angle::from_arcsec(0.12 + 0.5 * delta),
                    Angle::from_deg(20.0 + 5.0 * f64::from(u32::try_from(k).unwrap())),
                )
                .unwrap()
            })
            .collect();

        let cube = SpectralCube::new(data, axis, wcs, FluxUnit::JyPerBeam)
            .unwrap()
            .with_beam(FitsBeam::Table(beams.clone()))
            .unwrap();
        cube.write_fits_path(&path).unwrap();

        let loaded = SpectralCube::from_fits_path(&path).unwrap();
        assert_eq!(loaded.shape(), (n_spec, ny, nx));
        assert!(!loaded.spectral_axis().is_ascending());
        assert_eq!(loaded.flux_unit(), FluxUnit::JyPerBeam);
        assert!((loaded.data()[[2, 3, 4]] - 234.0).abs() < 1e-12);

        let Some(FitsBeam::Table(loaded_beams)) = loaded.beam() else {
            panic!("expected per-channel BEAMS table");
        };
        assert_eq!(loaded_beams.len(), n_spec);
        for (got, expected) in loaded_beams.iter().zip(&beams) {
            assert!(got.approx_eq(*expected, Angle::from_arcsec(1e-12)));
        }

        // Convert to radio velocity (km/s): descending frequency becomes ascending velocity.
        let vel_cube = loaded
            .with_spectral_unit(SpectralUnit::KilometersPerSecond, None, None)
            .unwrap();
        assert!(vel_cube.spectral_axis().is_ascending());
        assert!(vel_cube.spectral_axis().values()[2].abs() < 1e-9);

        // Spatial cutout updates CRPIX so world coordinates at the same sky pixel match.
        let cut = loaded.spatial_cutout(2..5, 3..7).unwrap();
        assert_eq!(cut.shape(), (n_spec, 3, 4));
        assert!((cut.data()[[2, 1, 1]] - loaded.data()[[2, 3, 4]]).abs() < 1e-12);
        assert!(
            (cut.spatial_wcs().x_coord(1) - loaded.spatial_wcs().x_coord(4)).abs() < 1e-12
        );
        assert!(
            (cut.spatial_wcs().y_coord(1) - loaded.spatial_wcs().y_coord(3)).abs() < 1e-12
        );

        // Spectral slab slices both data and per-channel beams table.
        let slab = loaded.spectral_slab(230.535e9, 230.541e9).unwrap();
        assert_eq!(slab.n_channels(), 3);
        let Some(FitsBeam::Table(slab_beams)) = slab.beam() else {
            panic!("expected sliced BEAMS table");
        };
        assert_eq!(slab_beams.len(), 3);
        assert!(slab_beams[0].approx_eq(beams[1], Angle::from_arcsec(1e-12)));
        assert!(slab_beams[2].approx_eq(beams[3], Angle::from_arcsec(1e-12)));

        let _ = fs::remove_file(&path);
    }

    #[test]
    fn reads_4d_single_stokes_cube_and_raw_physical_au_cgs_cube() {
        // 1. 4D single-Stokes CASA-style cube (NAXIS4 = 1) with single header beam.
        let path_4d = temp_fits_path("single_stokes_4d");
        {
            let desc = ImageDescription {
                data_type: ImageType::Float,
                dimensions: &[1, 3, 4, 5],
            };
            let mut fptr = FitsFile::create(&path_4d)
                .with_custom_primary(&desc)
                .overwrite()
                .open()
                .unwrap();
            let hdu = fptr.primary_hdu().unwrap();
            let vals: Vec<f32> = (0_u16..60).map(f32::from).collect();
            hdu.write_image(&mut fptr, &vals).unwrap();
            hdu.write_key(&mut fptr, "CTYPE1", "RA---SIN").unwrap();
            hdu.write_key(&mut fptr, "CTYPE2", "DEC--SIN").unwrap();
            hdu.write_key(&mut fptr, "CTYPE3", "VRAD").unwrap();
            hdu.write_key(&mut fptr, "CUNIT3", "km/s").unwrap();
            hdu.write_key(&mut fptr, "CRPIX1", 3.0_f64).unwrap();
            hdu.write_key(&mut fptr, "CRPIX2", 2.0_f64).unwrap();
            hdu.write_key(&mut fptr, "CRPIX3", 2.0_f64).unwrap();
            hdu.write_key(&mut fptr, "CRVAL1", 100.0_f64).unwrap();
            hdu.write_key(&mut fptr, "CRVAL2", -20.0_f64).unwrap();
            hdu.write_key(&mut fptr, "CRVAL3", 0.0_f64).unwrap();
            hdu.write_key(&mut fptr, "CDELT1", -1e-4_f64).unwrap();
            hdu.write_key(&mut fptr, "CDELT2", 1e-4_f64).unwrap();
            hdu.write_key(&mut fptr, "CDELT3", 0.5_f64).unwrap();
            hdu.write_key(&mut fptr, "RESTFRQ", 230.538e9_f64).unwrap();
            hdu.write_key(&mut fptr, "BUNIT", "K").unwrap();
            Beam::circular(Angle::from_arcsec(0.25))
                .unwrap()
                .write_fits_hdu(&mut fptr, &hdu)
                .unwrap();
        }

        let cube_4d = SpectralCube::from_fits_path(&path_4d).unwrap();
        assert_eq!(cube_4d.shape(), (3, 4, 5));
        assert_eq!(cube_4d.flux_unit(), FluxUnit::Kelvin);
        assert_eq!(
            cube_4d.spectral_axis().values().as_slice().unwrap(),
            &[-0.5, 0.0, 0.5]
        );
        assert!(matches!(cube_4d.beam(), Some(FitsBeam::Single(_))));
        let _ = fs::remove_file(&path_4d);

        // 2. Raw physical AU CGS specific-intensity cube with no beam (scorpia-style).
        let path_au = temp_fits_path("raw_au_cgs");
        let wcs_au = SpatialWcs::physical_au(-100.0, -100.0, 5.0, 5.0).unwrap();
        let axis = SpectralAxis::from_centers(
            RVector::from_vec(vec![230.537e9, 230.538e9, 230.539e9]),
            SpectralUnit::Hz,
        )
        .unwrap();
        let raw_cube = SpectralCube::new(
            RTensor::from_elem((3, 4, 4), 1.5e-14),
            axis,
            wcs_au,
            FluxUnit::ErgPerSPerCm2PerHzPerSr,
        )
        .unwrap();
        raw_cube.write_fits_path(&path_au).unwrap();

        let loaded_au = SpectralCube::from_fits_path(&path_au).unwrap();
        assert_eq!(loaded_au.spatial_wcs().unit, SpatialAxisUnit::Au);
        assert_eq!(loaded_au.flux_unit(), FluxUnit::ErgPerSPerCm2PerHzPerSr);
        assert_eq!(loaded_au.beam(), None);
        let (dx, _) = loaded_au.spatial_wcs().pixel_scales(Some(100.0)).unwrap();
        assert!((dx.as_arcsec() - 0.05).abs() < 1e-12);
        let _ = fs::remove_file(&path_au);
    }
}
