use std::ffi::{CStr, c_char};
use std::path::Path;

use fitsio::FitsFile;
use fitsio::errors::Error as FitsioError;
use fitsio::hdu::FitsHdu;
use fitsio::hdu::HduInfo;
use fitsio::sys;
use fitsio::tables::ColumnDataType;
use fitsio::tables::ColumnDescription;

use super::BeamError;
use super::common_beam;
use super::{Angle, Beam};

const CFITSIO_KEY_NO_EXIST: i32 = 202;
const CFITSIO_BAD_HDU_NUM: i32 = 301;

/// Beam metadata read from a FITS image or spectral cube.
#[derive(Clone, Debug, PartialEq)]
pub enum FitsBeam {
    /// Single Gaussian beam shared across the image or all channels.
    Single(Beam),
    /// Per-channel Gaussian beams read from a `BEAMS` binary table HDU.
    Table(Vec<Beam>),
}

impl FitsBeam {
    /// Reads beam metadata from an open FITS file.
    ///
    /// Checks for a `BEAMS` binary table extension first and falls back to primary-HDU
    /// `BMAJ`/`BMIN`/`BPA` keywords or `HISTORY` beam records.
    ///
    /// # Errors
    /// Returns [`BeamError::MissingFitsBeam`] if neither a `BEAMS` table nor a header beam
    /// is present, or another [`BeamError`] if FITS I/O or beam validation fails.
    pub fn from_fits_file(fits_file: &mut FitsFile) -> Result<Self, BeamError> {
        match fits_file.hdu("BEAMS") {
            Ok(hdu) => Ok(Self::Table(read_fits_beams_hdu(fits_file, &hdu)?)),
            Err(FitsioError::Fits(err)) if err.status == CFITSIO_BAD_HDU_NUM => {
                let primary = fits_file.primary_hdu()?;
                Ok(Self::Single(Beam::from_fits_hdu(fits_file, &primary)?))
            }
            Err(err) => Err(err.into()),
        }
    }

    /// Opens a FITS file at `path` and reads its beam metadata.
    ///
    /// # Errors
    /// Returns [`BeamError`] if the file cannot be opened, contains no beam metadata,
    /// or fails beam validation.
    pub fn from_fits_path(path: impl AsRef<Path>) -> Result<Self, BeamError> {
        let mut fits_file = FitsFile::open(path)?;
        Self::from_fits_file(&mut fits_file)
    }

    /// Returns the single beam directly or solves for the smallest enclosing common beam
    /// of a per-channel table.
    ///
    /// # Errors
    /// Returns [`BeamError::EmptyBeamSet`] or [`BeamError::CommonBeamFailed`] if a table
    /// is empty or cannot be enclosed.
    pub fn common_beam(&self) -> Result<Beam, BeamError> {
        match self {
            Self::Single(beam) => Ok(*beam),
            Self::Table(beams) => common_beam(beams),
        }
    }
}

impl Beam {
    /// Reads a Gaussian beam from `hdu` in `fits_file`.
    ///
    /// Reads standard FITS keywords `BMAJ` ($\mathrm{deg}$), optional `BMIN` (defaults to
    /// `BMAJ`), and optional `BPA` (defaults to $0^\circ$). If `BMAJ` is absent, scans
    /// `HISTORY` cards for CASA restoration or AIPS CLEAN beam records.
    ///
    /// # Errors
    /// Returns [`BeamError::MissingFitsBeam`] if no beam metadata is found, or another
    /// [`BeamError`] if FITS I/O or beam parameter validation fails.
    pub fn from_fits_hdu(fits_file: &mut FitsFile, hdu: &FitsHdu) -> Result<Self, BeamError> {
        if let Some(bmaj_deg) = read_optional_f64_key(fits_file, hdu, "BMAJ")? {
            let bmin_deg = read_optional_f64_key(fits_file, hdu, "BMIN")?.unwrap_or(bmaj_deg);
            let bpa_deg = read_optional_f64_key(fits_file, hdu, "BPA")?.unwrap_or(0.0);
            return Self::new(
                Angle::from_deg(bmaj_deg),
                Angle::from_deg(bmin_deg),
                Angle::from_deg(bpa_deg),
            );
        }

        let history = read_history_cards(fits_file, hdu)?;
        parse_history_beam(&history)?.ok_or(BeamError::MissingFitsBeam)
    }

    /// Opens a FITS file at `path` and reads a single Gaussian beam from the primary HDU.
    ///
    /// # Errors
    /// Returns [`BeamError`] if the file cannot be opened, lacks beam keywords/history,
    /// or fails beam validation.
    pub fn from_fits_path(path: impl AsRef<Path>) -> Result<Self, BeamError> {
        let mut fits_file = FitsFile::open(path)?;
        let primary = fits_file.primary_hdu()?;
        Self::from_fits_hdu(&mut fits_file, &primary)
    }

    /// Writes `BMAJ`, `BMIN`, and `BPA` header keywords (all in $\mathrm{deg}$) to `hdu`.
    ///
    /// # Errors
    /// Returns [`BeamError::Fits`] if writing any keyword fails.
    pub fn write_fits_hdu(self, fits_file: &mut FitsFile, hdu: &FitsHdu) -> Result<(), BeamError> {
        hdu.write_key(
            fits_file,
            "BMAJ",
            (self.major().as_deg(), "Beam major axis FWHM (deg)"),
        )?;
        hdu.write_key(
            fits_file,
            "BMIN",
            (self.minor().as_deg(), "Beam minor axis FWHM (deg)"),
        )?;
        hdu.write_key(
            fits_file,
            "BPA",
            (
                self.pa().as_deg(),
                "Beam position angle (deg, East of North)",
            ),
        )?;
        Ok(())
    }
}

/// Reads per-channel Gaussian beams from a FITS `BEAMS` binary table HDU.
///
/// Column units are read from `TUNIT*` keywords for `BMAJ` and `BMIN` (supporting `deg`,
/// `arcsec`, `arcmin`, `mas`, and `rad` variants). `BPA` uses its `TUNIT*` if present
/// and defaults to degrees otherwise.
///
/// # Errors
/// Returns [`BeamError::Fits`] if `hdu` is not a table or columns cannot be read,
/// [`BeamError::UnsupportedFitsUnit`] if an angular unit is missing or unrecognized, or
/// a validation error if any row defines an invalid beam.
pub fn read_fits_beams_hdu(
    fits_file: &mut FitsFile,
    hdu: &FitsHdu,
) -> Result<Vec<Beam>, BeamError> {
    let HduInfo::TableInfo {
        column_descriptions,
        ..
    } = &hdu.info
    else {
        return Err(BeamError::Fits(
            "expected a binary table HDU for BEAMS".to_string(),
        ));
    };

    let bmaj_unit = column_angle_unit(fits_file, hdu, column_descriptions, "BMAJ", false)?;
    let bmin_unit = column_angle_unit(fits_file, hdu, column_descriptions, "BMIN", false)?;
    let bpa_unit = column_angle_unit(fits_file, hdu, column_descriptions, "BPA", true)?;

    let bmaj_vals: Vec<f64> = hdu.read_col(fits_file, "BMAJ")?;
    let bmin_vals: Vec<f64> = hdu.read_col(fits_file, "BMIN")?;
    let bpa_vals: Vec<f64> = hdu.read_col(fits_file, "BPA")?;

    if bmaj_vals.len() != bmin_vals.len() || bmaj_vals.len() != bpa_vals.len() {
        return Err(BeamError::Fits(
            "BEAMS table columns BMAJ, BMIN, and BPA have mismatched lengths".to_string(),
        ));
    }

    let mut beams = Vec::with_capacity(bmaj_vals.len());
    for ((maj, min), pa) in bmaj_vals.into_iter().zip(bmin_vals).zip(bpa_vals) {
        beams.push(Beam::new(
            bmaj_unit.to_angle(maj),
            bmin_unit.to_angle(min),
            bpa_unit.to_angle(pa),
        )?);
    }
    Ok(beams)
}

/// Opens a FITS file at `path` and reads per-channel beams from its `BEAMS` extension HDU.
///
/// # Errors
/// Returns [`BeamError`] if the file or `BEAMS` extension cannot be opened or contains
/// invalid units or beam parameters.
pub fn read_fits_beams_path(path: impl AsRef<Path>) -> Result<Vec<Beam>, BeamError> {
    let mut fits_file = FitsFile::open(path)?;
    let hdu = fits_file.hdu("BEAMS")?;
    read_fits_beams_hdu(&mut fits_file, &hdu)
}

/// Appends a CASA-compatible `BEAMS` binary table HDU to `fits_file`.
///
/// Writes `BMAJ` and `BMIN` in $\mathrm{arcsec}$, `BPA` in $\mathrm{deg}$, 0-based `CHAN`,
/// and `POL = 0`, together with `TUNIT1`, `TUNIT2`, `TUNIT3`, `NCHAN`, and `NPOL`.
///
/// # Errors
/// Returns [`BeamError::EmptyBeamSet`] if `beams` is empty, or [`BeamError::Fits`] if
/// creating or populating the binary table fails.
pub fn write_fits_beams_table(
    fits_file: &mut FitsFile,
    beams: &[Beam],
) -> Result<FitsHdu, BeamError> {
    if beams.is_empty() {
        return Err(BeamError::EmptyBeamSet);
    }

    let descriptions = [
        ColumnDescription::new("BMAJ")
            .with_type(ColumnDataType::Double)
            .create()?,
        ColumnDescription::new("BMIN")
            .with_type(ColumnDataType::Double)
            .create()?,
        ColumnDescription::new("BPA")
            .with_type(ColumnDataType::Double)
            .create()?,
        ColumnDescription::new("CHAN")
            .with_type(ColumnDataType::Int)
            .create()?,
        ColumnDescription::new("POL")
            .with_type(ColumnDataType::Int)
            .create()?,
    ];

    let hdu = fits_file.create_table("BEAMS", &descriptions)?;

    let bmaj: Vec<f64> = beams.iter().map(|b| b.major().as_arcsec()).collect();
    let bmin: Vec<f64> = beams.iter().map(|b| b.minor().as_arcsec()).collect();
    let bpa: Vec<f64> = beams.iter().map(|b| b.pa().as_deg()).collect();
    let chans: Vec<i32> = (0..beams.len())
        .map(|i| {
            i32::try_from(i).map_err(|_| {
                BeamError::Fits("beam count exceeds 32-bit FITS channel index".to_string())
            })
        })
        .collect::<Result<Vec<_>, _>>()?;
    let pols = vec![0_i32; beams.len()];

    hdu.write_col(fits_file, "BMAJ", &bmaj)?;
    hdu.write_col(fits_file, "BMIN", &bmin)?;
    hdu.write_col(fits_file, "BPA", &bpa)?;
    hdu.write_col(fits_file, "CHAN", &chans)?;
    hdu.write_col(fits_file, "POL", &pols)?;

    hdu.write_key(fits_file, "TUNIT1", "arcsec")?;
    hdu.write_key(fits_file, "TUNIT2", "arcsec")?;
    hdu.write_key(fits_file, "TUNIT3", "deg")?;
    let nchan = i64::try_from(beams.len())
        .map_err(|_| BeamError::Fits("beam count exceeds 64-bit FITS NCHAN".to_string()))?;
    hdu.write_key(fits_file, "NCHAN", nchan)?;
    hdu.write_key(fits_file, "NPOL", 1_i64)?;

    Ok(hdu)
}

#[derive(Clone, Copy)]
enum FitsAngleUnit {
    Deg,
    Arcsec,
    Arcmin,
    Mas,
    Rad,
}

impl FitsAngleUnit {
    fn parse(raw: &str) -> Result<Self, BeamError> {
        let normalized = raw.trim().to_ascii_lowercase();
        match normalized.as_str() {
            "deg" | "degree" | "degrees" | "d" => Ok(Self::Deg),
            "arcsec" | "arcsecs" | "arcsecond" | "arcseconds" | "\"" => Ok(Self::Arcsec),
            "arcmin" | "arcmins" | "arcminute" | "arcminutes" | "'" => Ok(Self::Arcmin),
            "mas" | "milliarcsec" | "milliarcsecond" | "milliarcseconds" => Ok(Self::Mas),
            "rad" | "radian" | "radians" => Ok(Self::Rad),
            _ => Err(BeamError::UnsupportedFitsUnit(raw.trim().to_string())),
        }
    }

    const fn to_angle(self, value: f64) -> Angle {
        match self {
            Self::Deg => Angle::from_deg(value),
            Self::Arcsec => Angle::from_arcsec(value),
            Self::Arcmin => Angle::from_arcmin(value),
            Self::Mas => Angle::from_mas(value),
            Self::Rad => Angle::from_rad(value),
        }
    }
}

fn column_angle_unit(
    fits_file: &mut FitsFile,
    hdu: &FitsHdu,
    columns: &[fitsio::tables::ConcreteColumnDescription],
    col_name: &str,
    default_deg: bool,
) -> Result<FitsAngleUnit, BeamError> {
    let Some(col_idx) = columns
        .iter()
        .position(|col| col.name.eq_ignore_ascii_case(col_name))
    else {
        return Err(BeamError::Fits(format!(
            "BEAMS table is missing required column `{col_name}`"
        )));
    };
    let tunit_key = format!("TUNIT{}", col_idx + 1);
    match read_optional_string_key(fits_file, hdu, &tunit_key)? {
        Some(unit_str) => FitsAngleUnit::parse(&unit_str),
        None if default_deg => Ok(FitsAngleUnit::Deg),
        None => Err(BeamError::UnsupportedFitsUnit(format!(
            "missing {tunit_key} for {col_name}"
        ))),
    }
}

fn read_optional_f64_key(
    fits_file: &mut FitsFile,
    hdu: &FitsHdu,
    key: &str,
) -> Result<Option<f64>, BeamError> {
    match hdu.read_key::<f64>(fits_file, key) {
        Ok(value) => Ok(Some(value)),
        Err(FitsioError::Fits(err)) if err.status == CFITSIO_KEY_NO_EXIST => Ok(None),
        Err(err) => Err(err.into()),
    }
}

fn read_optional_string_key(
    fits_file: &mut FitsFile,
    hdu: &FitsHdu,
    key: &str,
) -> Result<Option<String>, BeamError> {
    match hdu.read_key::<String>(fits_file, key) {
        Ok(value) => Ok(Some(value)),
        Err(FitsioError::Fits(err)) if err.status == CFITSIO_KEY_NO_EXIST => Ok(None),
        Err(err) => Err(err.into()),
    }
}

fn read_history_cards(fits_file: &mut FitsFile, hdu: &FitsHdu) -> Result<Vec<String>, BeamError> {
    let _ = fits_file.hdu(hdu.number)?;

    let mut nkeys: i32 = 0;
    let mut morekeys: i32 = 0;
    let mut status: i32 = 0;
    // SAFETY: `fits_file` is an open FITS file positioned at `hdu.number`.
    let fptr = unsafe { fits_file.as_raw() };

    // SAFETY: `fptr` is a valid open `fitsfile` positioned at `hdu.number`.
    unsafe {
        sys::ffghsp(fptr, &raw mut nkeys, &raw mut morekeys, &raw mut status);
    }
    if status != 0 {
        return Err(BeamError::Fits(format!(
            "cfitsio ffghsp failed with status {status}"
        )));
    }

    let mut history = Vec::new();
    let mut card = [0 as c_char; 81];
    for idx in 1..=nkeys {
        status = 0;
        // SAFETY: `fptr` is valid and `card` holds the 80-byte FITS card plus NUL terminator.
        unsafe {
            sys::ffgrec(fptr, idx, card.as_mut_ptr(), &raw mut status);
        }
        if status != 0 {
            return Err(BeamError::Fits(format!(
                "cfitsio ffgrec failed at card {idx} with status {status}"
            )));
        }
        // SAFETY: `ffgrec` writes a NUL-terminated ASCII string into `card`.
        let text = unsafe { CStr::from_ptr(card.as_ptr()) }.to_string_lossy();
        if let Some(rest) = text.strip_prefix("HISTORY")
            && (rest.is_empty() || rest.starts_with(' '))
        {
            history.push(rest.trim().to_string());
        }
    }
    Ok(history)
}

fn parse_history_beam(lines: &[String]) -> Result<Option<Beam>, BeamError> {
    let mut casa_beam: Option<Beam> = None;
    let mut aips_beam: Option<Beam> = None;

    for (idx, line) in lines.iter().enumerate() {
        if line.contains("restoration") && line.contains("arcsec") {
            let combined = if line.contains("pa") {
                line.clone()
            } else if let Some(next) = lines.get(idx + 1) {
                format!("{line} {next}")
            } else {
                line.clone()
            };
            if let Some((maj, min, pa)) = parse_casa_restoration_line(&combined) {
                casa_beam = Some(Beam::new(
                    Angle::from_arcsec(maj),
                    Angle::from_arcsec(min),
                    Angle::from_deg(pa),
                )?);
            }
        }
        if line.contains("BMAJ")
            && let Some((maj, min, pa)) = parse_aips_clean_line(line)
        {
            aips_beam = Some(Beam::new(
                Angle::from_deg(maj),
                Angle::from_deg(min),
                Angle::from_deg(pa),
            )?);
        }
    }

    Ok(casa_beam.or(aips_beam))
}

fn parse_casa_restoration_line(line: &str) -> Option<(f64, f64, f64)> {
    let tokens: Vec<&str> = line.split_whitespace().collect();
    let by_idx = tokens.iter().position(|&tok| tok == "by")?;
    let pa_idx = tokens.iter().position(|&tok| tok == "pa")?;
    let maj = tokens.get(by_idx.checked_sub(1)?)?.parse::<f64>().ok()?;
    let min = tokens.get(by_idx + 1)?.parse::<f64>().ok()?;
    let pa = tokens.get(pa_idx + 1)?.parse::<f64>().ok()?;
    Some((maj, min, pa))
}

fn parse_aips_clean_line(line: &str) -> Option<(f64, f64, f64)> {
    let maj = extract_named_value(line, "BMAJ=")?;
    let min = extract_named_value(line, "BMIN=")?;
    let pa = extract_named_value(line, "BPA=")?;
    Some((maj, min, pa))
}

fn extract_named_value(line: &str, key: &str) -> Option<f64> {
    let (_, tail) = line.split_once(key)?;
    tail.split_whitespace().next()?.parse::<f64>().ok()
}

#[cfg(test)]
mod tests {
    use std::ffi::CString;
    use std::fs;
    use std::path::PathBuf;

    use fitsio::FitsFile;
    use fitsio::images::ImageDescription;
    use fitsio::images::ImageType;
    use fitsio::sys;
    use fitsio::tables::ColumnDataType;
    use fitsio::tables::ColumnDescription;

    use super::FitsBeam;
    use super::{read_fits_beams_path, write_fits_beams_table};
    use crate::beam::BeamError;
    use crate::beam::{Angle, Beam};

    fn temp_fits_path(label: &str) -> PathBuf {
        std::env::temp_dir().join(format!(
            "spectre_beam_{}_{}.fits",
            std::process::id(),
            label
        ))
    }

    fn write_history_card(fits_file: &mut FitsFile, text: &str) {
        let cstr = CString::new(text).unwrap();
        let mut status: i32 = 0;
        // SAFETY: `fits_file.as_raw()` is an open FITS file and `cstr` is NUL-terminated.
        unsafe {
            sys::ffphis(fits_file.as_raw(), cstr.as_ptr(), &raw mut status);
        }
        assert_eq!(status, 0);
    }

    #[test]
    fn roundtrips_single_beam_fits_header_and_defaults() {
        let path = temp_fits_path("single_header");
        let beam = Beam::new(
            Angle::from_arcsec(0.32),
            Angle::from_arcsec(0.21),
            Angle::from_deg(-42.5),
        )
        .unwrap();

        {
            let desc = ImageDescription {
                data_type: ImageType::Float,
                dimensions: &[4, 4],
            };
            let mut fptr = FitsFile::create(&path)
                .with_custom_primary(&desc)
                .overwrite()
                .open()
                .unwrap();
            let primary = fptr.primary_hdu().unwrap();
            beam.write_fits_hdu(&mut fptr, &primary).unwrap();
        }

        let read_back = Beam::from_fits_path(&path).unwrap();
        assert!(read_back.approx_eq(beam, Angle::from_arcsec(1e-12)));
        assert_eq!(
            FitsBeam::from_fits_path(&path).unwrap(),
            FitsBeam::Single(read_back)
        );

        // BMAJ-only header defaults to circular beam with PA = 0.
        {
            let desc = ImageDescription {
                data_type: ImageType::Float,
                dimensions: &[2, 2],
            };
            let mut fptr = FitsFile::create(&path)
                .with_custom_primary(&desc)
                .overwrite()
                .open()
                .unwrap();
            let primary = fptr.primary_hdu().unwrap();
            primary.write_key(&mut fptr, "BMAJ", 0.5 / 3600.0).unwrap();
        }
        let circular = Beam::from_fits_path(&path).unwrap();
        assert!((circular.major().as_arcsec() - 0.5).abs() < 1e-12);
        assert!((circular.minor().as_arcsec() - 0.5).abs() < 1e-12);
        assert_eq!(circular.pa().as_deg(), 0.0);

        let _ = fs::remove_file(&path);
    }

    #[test]
    fn reads_aips_and_casa_history_fallback_and_reports_missing_beam() {
        let path = temp_fits_path("history_beam");
        let desc = ImageDescription {
            data_type: ImageType::Float,
            dimensions: &[2, 2],
        };

        // Missing beam case.
        {
            let _fptr = FitsFile::create(&path)
                .with_custom_primary(&desc)
                .overwrite()
                .open()
                .unwrap();
        }
        assert_eq!(Beam::from_fits_path(&path), Err(BeamError::MissingFitsBeam));

        // AIPS CLEAN history fallback (values in degrees).
        {
            let mut fptr = FitsFile::create(&path)
                .with_custom_primary(&desc)
                .overwrite()
                .open()
                .unwrap();
            write_history_card(
                &mut fptr,
                "AIPS   CLEAN BMAJ=  1.7599E-03 BMIN=  1.5740E-03 BPA=   2.61",
            );
        }
        let aips = Beam::from_fits_path(&path).unwrap();
        assert!((aips.major().as_deg() - 1.7599e-3).abs() < 1e-12);
        assert!((aips.minor().as_deg() - 1.5740e-3).abs() < 1e-12);
        assert!((aips.pa().as_deg() - 2.61).abs() < 1e-12);

        // Wrapped CASA restoration history takes precedence over AIPS.
        {
            let mut fptr = FitsFile::create(&path)
                .with_custom_primary(&desc)
                .overwrite()
                .open()
                .unwrap();
            write_history_card(
                &mut fptr,
                "AIPS   CLEAN BMAJ=  1.7599E-03 BMIN=  1.5740E-03 BPA=   2.61",
            );
            write_history_card(&mut fptr, "> restoration: 1.34841 by 0.830715 (arcsec)");
            write_history_card(&mut fptr, "at pa 82.8827 (deg)");
        }
        let casa = Beam::from_fits_path(&path).unwrap();
        assert!((casa.major().as_arcsec() - 1.348_41).abs() < 1e-12);
        assert!((casa.minor().as_arcsec() - 0.830_715).abs() < 1e-12);
        assert!((casa.pa().as_deg() - 82.8827).abs() < 1e-12);

        let _ = fs::remove_file(&path);
    }

    #[test]
    fn roundtrips_casa_per_channel_beams_table_and_aips_degree_units() {
        let path = temp_fits_path("beams_table");
        let beams = vec![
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
                Angle::from_arcsec(0.19),
                Angle::from_arcsec(0.10),
                Angle::from_deg(-10.0),
            )
            .unwrap(),
        ];

        {
            let desc = ImageDescription {
                data_type: ImageType::Float,
                dimensions: &[3, 4, 4],
            };
            let mut fptr = FitsFile::create(&path)
                .with_custom_primary(&desc)
                .overwrite()
                .open()
                .unwrap();
            write_fits_beams_table(&mut fptr, &beams).unwrap();
        }

        let loaded = read_fits_beams_path(&path).unwrap();
        assert_eq!(loaded.len(), beams.len());
        for (got, expected) in loaded.iter().zip(&beams) {
            assert!(got.approx_eq(*expected, Angle::from_arcsec(1e-12)));
        }

        let unified = FitsBeam::from_fits_path(&path).unwrap();
        assert!(matches!(unified, FitsBeam::Table(_)));
        let cb = unified.common_beam().unwrap();
        for beam in &beams {
            assert!(cb == *beam || cb.deconvolve(*beam).is_ok());
        }

        // Non-standard AIPS TUNIT="DEGREES" and missing TUNIT for BPA (defaults to deg).
        {
            let desc = ImageDescription {
                data_type: ImageType::Float,
                dimensions: &[2, 2],
            };
            let mut fptr = FitsFile::create(&path)
                .with_custom_primary(&desc)
                .overwrite()
                .open()
                .unwrap();
            let cols = [
                ColumnDescription::new("BMAJ")
                    .with_type(ColumnDataType::Float)
                    .create()
                    .unwrap(),
                ColumnDescription::new("BMIN")
                    .with_type(ColumnDataType::Float)
                    .create()
                    .unwrap(),
                ColumnDescription::new("BPA")
                    .with_type(ColumnDataType::Float)
                    .create()
                    .unwrap(),
            ];
            let hdu = fptr.create_table("BEAMS", &cols).unwrap();
            hdu.write_col(&mut fptr, "BMAJ", &[0.001_f32]).unwrap();
            hdu.write_col(&mut fptr, "BMIN", &[0.0005_f32]).unwrap();
            hdu.write_col(&mut fptr, "BPA", &[30.0_f32]).unwrap();
            hdu.write_key(&mut fptr, "TUNIT1", "DEGREES").unwrap();
            hdu.write_key(&mut fptr, "TUNIT2", "DEGREES").unwrap();
        }
        let deg_beams = read_fits_beams_path(&path).unwrap();
        assert_eq!(deg_beams.len(), 1);
        assert!((deg_beams[0].major().as_arcsec() - 3.6).abs() < 1e-4);
        assert!((deg_beams[0].minor().as_arcsec() - 1.8).abs() < 1e-4);
        assert!((deg_beams[0].pa().as_deg() - 30.0).abs() < 1e-4);

        let _ = fs::remove_file(&path);
    }
}
