use std::path::Path;

use fitsio::FitsFile;
use fitsio::errors::Error as FitsioError;
use fitsio::hdu::DescribesHdu;
use fitsio::hdu::FitsHdu;
use fitsio::hdu::HduInfo;
use fitsio::images::ImageDescription;
use fitsio::images::ImageType;
use planetes_ext::types::RVector;

use super::usize_to_f64;
use super::{DopplerConvention, FluxUnit, SpectralUnit, SpectrumError};
use super::{SpectralAxis, SpectralCoord, Spectrum};

const CFITSIO_KEY_NO_EXIST: i32 = 202;

impl Spectrum {
    /// Reads a 1D spectrum from `hdu` in an open [`FitsFile`].
    ///
    /// Accepts 1D (`[n]`) as well as degenerate 2D (`[1, n]` or `[n, 1]`) image HDUs.
    /// Supports linear (`CDELT1`, `CD1_1`) and logarithmic (`-LOG`) spectral WCS
    /// (`FREQ`, `WAVE`, `AWAV`, `VRAD`, `VOPT`, `VELO`), scaled `BUNIT` prefixes, and
    /// optional rest frequency/wavelength (`RESTFRQ`, `RESTFREQ`, or `RESTWAV`).
    ///
    /// # Errors
    /// Returns [`SpectrumError`] if the HDU layout is not 1D (or degenerate 2D), if WCS or
    /// unit keywords are missing or unsupported, or if FITS reading fails.
    pub fn from_fits_hdu(fits_file: &mut FitsFile, hdu: &FitsHdu) -> Result<Self, SpectrumError> {
        let HduInfo::ImageInfo { shape, .. } = &hdu.info else {
            return Err(SpectrumError::UnsupportedFitsLayout(
                "HDU is not an image".to_string(),
            ));
        };

        let n_spec = match shape.as_slice() {
            [n] | [1, n] | [n, 1] => *n,
            other => {
                return Err(SpectrumError::UnsupportedFitsLayout(format!(
                    "expected 1D or degenerate 2D spectrum, got shape {other:?}"
                )));
            }
        };
        if n_spec == 0 {
            return Err(SpectrumError::EmptySpectrum);
        }

        let raw: Vec<f64> = hdu.read_image(fits_file)?;
        let mut flux = RVector::from_vec(raw);

        let spectral_axis = read_spectral_axis(fits_file, hdu, 1, n_spec)?;
        let bunit_raw = read_optional_string(fits_file, hdu, "BUNIT")?;
        let (flux_unit, bunit_scale) = parse_bunit_with_scale(bunit_raw.as_deref())?;
        if (bunit_scale - 1.0).abs() > 0.0 {
            flux.mapv_inplace(|v| v * bunit_scale);
        }

        Self::new(spectral_axis, flux, flux_unit)
    }

    /// Reads a 1D spectrum from the primary HDU of an open [`FitsFile`].
    ///
    /// # Errors
    /// Propagates errors from [`Self::from_fits_hdu`].
    pub fn from_fits_file(fits_file: &mut FitsFile) -> Result<Self, SpectrumError> {
        let primary = fits_file.primary_hdu()?;
        Self::from_fits_hdu(fits_file, &primary)
    }

    /// Opens a FITS file at `path` and reads a [`Spectrum`] from the primary HDU.
    ///
    /// # Errors
    /// Returns [`SpectrumError`] if opening or parsing the file fails.
    pub fn from_fits_path(path: impl AsRef<Path>) -> Result<Self, SpectrumError> {
        let mut fits_file = FitsFile::open(path)?;
        Self::from_fits_file(&mut fits_file)
    }

    /// Opens a FITS file at `path` and reads a [`Spectrum`] from the specified HDU
    /// (by 0-based index or extension name, e.g., `"FluxSpec"`, `"ContSpec"`, or `1`).
    ///
    /// # Errors
    /// Returns [`SpectrumError`] if opening the file, locating the HDU, or parsing fails.
    pub fn from_fits_path_hdu<T: DescribesHdu>(
        path: impl AsRef<Path>,
        hdu_description: T,
    ) -> Result<Self, SpectrumError> {
        let mut fits_file = FitsFile::open(path)?;
        let hdu = fits_file.hdu(hdu_description)?;
        Self::from_fits_hdu(&mut fits_file, &hdu)
    }

    /// Creates a FITS file at `path` (overwriting if it already exists), writes the
    /// spectrum as a 1D `Double` primary HDU with WCS (`CTYPE1`, `CUNIT1`, `CRPIX1`,
    /// `CRVAL1`, `CDELT1`), `BUNIT`, optional `RESTFRQ`, and `NaN`-blanked masked channels,
    /// and returns the open [`FitsFile`] so callers can append extra header keys or
    /// extension HDUs without reopening.
    ///
    /// # Errors
    /// Returns [`SpectrumError`] if FITS creation or writing fails.
    pub fn write_fits_create(&self, path: impl AsRef<Path>) -> Result<FitsFile, SpectrumError> {
        let desc = ImageDescription {
            data_type: ImageType::Double,
            dimensions: &[self.len()],
        };
        let mut fits_file = FitsFile::create(path)
            .with_custom_primary(&desc)
            .overwrite()
            .open()?;
        let primary = fits_file.primary_hdu()?;
        self.write_to_hdu(&mut fits_file, &primary)?;
        Ok(fits_file)
    }

    /// Writes the spectrum to a FITS file at `path` (overwriting if it already exists).
    ///
    /// # Errors
    /// Propagates errors from [`Self::write_fits_create`].
    pub fn write_fits_path(&self, path: impl AsRef<Path>) -> Result<(), SpectrumError> {
        let _ = self.write_fits_create(path)?;
        Ok(())
    }

    /// Appends the spectrum as a named 1D `Double` image extension HDU (`extname`) to an
    /// open [`FitsFile`], returning the newly created [`FitsHdu`].
    ///
    /// # Errors
    /// Returns [`SpectrumError`] if creating or writing the extension HDU fails.
    pub fn write_fits_extension(
        &self,
        fits_file: &mut FitsFile,
        extname: &str,
    ) -> Result<FitsHdu, SpectrumError> {
        let desc = ImageDescription {
            data_type: ImageType::Double,
            dimensions: &[self.len()],
        };
        let hdu = fits_file.create_image(extname, &desc)?;
        self.write_to_hdu(fits_file, &hdu)?;
        Ok(hdu)
    }

    fn write_to_hdu(&self, fits_file: &mut FitsFile, hdu: &FitsHdu) -> Result<(), SpectrumError> {
        let buffer: Vec<f64> = (0..self.len())
            .map(|k| {
                if self.is_masked(k) {
                    f64::NAN
                } else {
                    self.flux[k]
                }
            })
            .collect();
        hdu.write_image(fits_file, &buffer)?;
        write_spectral_axis(fits_file, hdu, 1, &self.spectral_axis)?;
        hdu.write_key(fits_file, "BUNIT", bunit_to_fits_str(self.flux_unit))?;
        Ok(())
    }
}

pub(crate) fn read_spectral_axis(
    fits_file: &mut FitsFile,
    hdu: &FitsHdu,
    axis_num: u8,
    n_spec: usize,
) -> Result<SpectralAxis, SpectrumError> {
    let ctype_key = format!("CTYPE{axis_num}");
    let cunit_key = format!("CUNIT{axis_num}");
    let crpix_key = format!("CRPIX{axis_num}");
    let crval_key = format!("CRVAL{axis_num}");
    let cdelt_key = format!("CDELT{axis_num}");
    let cd_key = format!("CD{axis_num}_{axis_num}");

    let ctype =
        read_optional_string(fits_file, hdu, &ctype_key)?.unwrap_or_else(|| "FREQ".to_string());
    let cunit = read_optional_string(fits_file, hdu, &cunit_key)?;
    let (unit, default_doppler, is_log) = parse_spectral_ctype_unit(&ctype, cunit.as_deref())?;

    let crpix = read_optional_f64(fits_file, hdu, &crpix_key)?.unwrap_or(1.0);
    let crval = read_optional_f64(fits_file, hdu, &crval_key)?.ok_or(SpectrumError::InvalidWcs(
        "FITS header is missing spectral CRVAL",
    ))?;
    let cdelt = read_optional_f64(fits_file, hdu, &cdelt_key)?
        .or(read_optional_f64(fits_file, hdu, &cd_key)?)
        .ok_or(SpectrumError::InvalidWcs(
            "FITS header is missing spectral CDELT (and diagonal CD)",
        ))?;

    let values = if is_log {
        if !crval.is_finite() || crval <= 0.0 || !cdelt.is_finite() || cdelt == 0.0 {
            return Err(SpectrumError::InvalidWcs(
                "logarithmic spectral WCS requires positive CRVAL and nonzero CDELT",
            ));
        }
        let d_ln = cdelt / crval;
        RVector::from_shape_fn(n_spec, |k| {
            crval * ((usize_to_f64(k + 1) - crpix) * d_ln).exp()
        })
    } else {
        RVector::from_shape_fn(n_spec, |k| {
            (usize_to_f64(k + 1) - crpix).mul_add(cdelt, crval)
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

pub(crate) fn write_spectral_axis(
    fits_file: &mut FitsFile,
    hdu: &FitsHdu,
    axis_num: u8,
    axis: &SpectralAxis,
) -> Result<(), SpectrumError> {
    let (base_ctype, cunit) = spectral_unit_to_fits(axis.unit(), axis.doppler());
    let vals = axis.values();
    let n = vals.len();
    let crval = vals[0];
    let is_log = is_log_spaced(vals);
    let (ctype, cdelt) = if is_log {
        let log_ctype = match base_ctype {
            "WAVE" => "WAVE-LOG",
            "FREQ" => "FREQ-LOG",
            other => other,
        };
        let d_ln = (vals[n - 1] / vals[0]).ln() / usize_to_f64(n - 1);
        (log_ctype, crval * d_ln)
    } else if n >= 2 {
        (base_ctype, (vals[n - 1] - vals[0]) / usize_to_f64(n - 1))
    } else {
        (base_ctype, 1.0)
    };

    hdu.write_key(fits_file, &format!("CTYPE{axis_num}"), ctype)?;
    hdu.write_key(fits_file, &format!("CUNIT{axis_num}"), cunit)?;
    hdu.write_key(fits_file, &format!("CRPIX{axis_num}"), 1.0_f64)?;
    hdu.write_key(fits_file, &format!("CRVAL{axis_num}"), crval)?;
    hdu.write_key(fits_file, &format!("CDELT{axis_num}"), cdelt)?;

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

fn parse_spectral_ctype_unit(
    ctype: &str,
    cunit: Option<&str>,
) -> Result<(SpectralUnit, DopplerConvention, bool), SpectrumError> {
    let ct = ctype.trim().to_ascii_uppercase();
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
        return Err(SpectrumError::UnsupportedFitsLayout(format!(
            "unsupported spectral CTYPE `{ctype}`"
        )));
    };

    let unit = match cunit.map(str::trim).filter(|s| !s.is_empty()) {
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
            _ => return Err(SpectrumError::UnsupportedFitsUnit(u.to_string())),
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

pub(crate) fn parse_bunit_with_scale(raw: Option<&str>) -> Result<(FluxUnit, f64), SpectrumError> {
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
            return Err(SpectrumError::UnsupportedFitsUnit(trimmed.to_string()));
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
        _ => return Err(SpectrumError::UnsupportedFitsUnit(trimmed.to_string())),
    };
    Ok((unit, scale))
}

fn split_bunit_scale_prefix(s: &str) -> Result<(f64, &str), SpectrumError> {
    if let Some(after_10) = s.strip_prefix("10**").or_else(|| s.strip_prefix("10^")) {
        let (exp_str, rem) = if let Some(inner) = after_10.strip_prefix('(') {
            let Some(close) = inner.find(')') else {
                return Err(SpectrumError::UnsupportedFitsUnit(s.to_string()));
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
            .map_err(|_| SpectrumError::UnsupportedFitsUnit(s.to_string()))?;
        let scale = 10.0_f64.powf(exp);
        if !scale.is_finite() || scale <= 0.0 {
            return Err(SpectrumError::UnsupportedFitsUnit(s.to_string()));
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
                return Err(SpectrumError::UnsupportedFitsUnit(s.to_string()));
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

pub(crate) fn read_optional_f64(
    fits_file: &mut FitsFile,
    hdu: &FitsHdu,
    key: &str,
) -> Result<Option<f64>, SpectrumError> {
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
) -> Result<Option<String>, SpectrumError> {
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
    use planetes_ext::types::{BVector, RVector};

    use super::{DopplerConvention, FluxUnit, SpectralUnit};
    use super::{SpectralAxis, SpectralCoord, Spectrum};

    fn temp_fits_path(label: &str) -> PathBuf {
        std::env::temp_dir().join(format!(
            "spectre_spectrum_{}_{}.fits",
            std::process::id(),
            label
        ))
    }

    #[test]
    fn roundtrips_primary_and_extension_spectra_with_rest_freq_and_mask() {
        let path = temp_fits_path("primary_and_ext");
        let freq_hz = RVector::linspace(230.530e9, 230.546e9, 5);
        let rest = SpectralCoord::from_hz(230.538e9).unwrap();
        let axis = SpectralAxis::from_centers(freq_hz, SpectralUnit::Hz)
            .unwrap()
            .with_rest(rest, DopplerConvention::Radio)
            .unwrap();
        let flux = RVector::from_vec(vec![0.1, 0.5, 1.2, 0.4, 0.1]);
        let mask = BVector::from_vec(vec![false, false, false, true, false]);
        let total = Spectrum::new(axis.clone(), flux, FluxUnit::Jy)
            .unwrap()
            .with_mask(mask)
            .unwrap();
        let cont = Spectrum::new(
            axis,
            RVector::from_vec(vec![0.1, 0.1, 0.1, 0.1, 0.1]),
            FluxUnit::Jy,
        )
        .unwrap();

        let mut fptr = total.write_fits_create(&path).unwrap();
        let primary = fptr.primary_hdu().unwrap();
        primary
            .write_key(&mut fptr, "DIST", (60.0_f64, "[pc]"))
            .unwrap();
        let _ = cont.write_fits_extension(&mut fptr, "ContSpec").unwrap();
        drop(fptr);

        let rt_primary = Spectrum::from_fits_path(&path).unwrap();
        assert_eq!(rt_primary.len(), 5);
        assert_eq!(rt_primary.flux_unit(), FluxUnit::Jy);
        assert_eq!(rt_primary.spectral_axis().unit(), SpectralUnit::Hz);
        assert!((rt_primary.spectral_axis().rest().unwrap().value() - 230.538e9).abs() < 1.0);
        assert!(rt_primary.is_masked(3));
        assert!(!rt_primary.is_masked(2));
        assert!((rt_primary.flux()[2] - 1.2).abs() < 1e-12);
        for k in 0..5 {
            assert!(
                (rt_primary.spectral_axis().values()[k] - total.spectral_axis().values()[k]).abs()
                    < 1e-3
            );
        }

        let rt_ext = Spectrum::from_fits_path_hdu(&path, "ContSpec").unwrap();
        assert_eq!(rt_ext.len(), 5);
        assert!((rt_ext.flux()[0] - 0.1).abs() < 1e-12);

        let _ = fs::remove_file(&path);
    }

    #[test]
    fn reads_degenerate_2d_wavelength_spectrum_and_writes_log_wave() {
        let path_2d = temp_fits_path("degenerate_2d");
        let desc = ImageDescription {
            data_type: ImageType::Double,
            dimensions: &[1, 4],
        };
        let mut fptr = FitsFile::create(&path_2d)
            .with_custom_primary(&desc)
            .overwrite()
            .open()
            .unwrap();
        let primary = fptr.primary_hdu().unwrap();
        primary
            .write_image(&mut fptr, &[1.0_f64, 2.0, 3.0, 4.0])
            .unwrap();
        primary.write_key(&mut fptr, "CTYPE1", "WAVE").unwrap();
        primary.write_key(&mut fptr, "CUNIT1", "um").unwrap();
        primary.write_key(&mut fptr, "CRPIX1", 1.0_f64).unwrap();
        primary.write_key(&mut fptr, "CRVAL1", 10.0_f64).unwrap();
        primary.write_key(&mut fptr, "CDELT1", 0.5_f64).unwrap();
        primary.write_key(&mut fptr, "BUNIT", "Jy").unwrap();
        drop(fptr);

        let spec = Spectrum::from_fits_path(&path_2d).unwrap();
        assert_eq!(spec.spectral_axis().unit(), SpectralUnit::Micrometer);
        assert!((spec.spectral_axis().values()[3] - 11.5).abs() < 1e-12);
        assert!((spec.flux()[2] - 3.0).abs() < 1e-12);
        let _ = fs::remove_file(&path_2d);

        // Log-spaced wavelength round-trip via write_fits_path.
        let path_log = temp_fits_path("log_wave");
        let lam = RVector::from_shape_fn(6, |k| {
            5.0 * (0.1 * f64::from(u32::try_from(k).unwrap())).exp()
        });
        let log_axis = SpectralAxis::from_centers(lam.clone(), SpectralUnit::Micrometer).unwrap();
        let log_spec = Spectrum::new(log_axis, RVector::from_elem(6, 2.5), FluxUnit::Jy).unwrap();
        log_spec.write_fits_path(&path_log).unwrap();
        let rt_log = Spectrum::from_fits_path(&path_log).unwrap();
        for k in 0..6 {
            assert!((rt_log.spectral_axis().values()[k] - lam[k]).abs() < 1e-12);
        }
        let _ = fs::remove_file(&path_log);
    }
}
