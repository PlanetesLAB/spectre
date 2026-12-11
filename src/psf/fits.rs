use std::path::Path;

use fitsio::FitsFile;
use fitsio::errors::Error as FitsioError;
use fitsio::hdu::DescribesHdu;
use fitsio::hdu::FitsHdu;
use fitsio::hdu::HduInfo;
use fitsio::images::ImageDescription;
use fitsio::images::ImageType;
use planetes_ext::types::RMatrix;

use super::Psf;
use super::PsfError;
use super::usize_to_f64;
use crate::beam::Angle;

const CFITSIO_KEY_NO_EXIST: i32 = 202;
const SQUARE_PIXEL_RTOL: f64 = 1e-3;

impl Psf {
    /// Reads a 2D (or single-slice 3D) tabulated PSF from `hdu` in `fits_file`,
    /// inferring the square pixel scale from FITS header keywords.
    ///
    /// Checks `PIXELSCL` and `PIXSCALE` (in $\mathrm{arcsec}$), then a linear `CD`
    /// matrix (`CD1_1`, `CD1_2`, `CD2_1`, `CD2_2`), then `CDELT1`/`CDELT2` (using
    /// `CUNIT1`/`CUNIT2` or defaulting to $\mathrm{deg}$).
    ///
    /// # Errors
    /// Returns [`PsfError::UnsupportedFitsLayout`] if `hdu` is not a 2D (or single-slice 3D)
    /// image, [`PsfError::MissingPixelScale`] if no supported scale keyword is present,
    /// [`PsfError::UnsupportedFitsUnit`] if an angular unit is unrecognized, or another
    /// [`PsfError`] if pixel scale or image validation fails.
    pub fn from_fits_hdu(fits_file: &mut FitsFile, hdu: &FitsHdu) -> Result<Self, PsfError> {
        let pixel_scale = read_pixel_scale(fits_file, hdu)?;
        Self::from_fits_hdu_with_scale(fits_file, hdu, pixel_scale)
    }

    /// Reads a 2D (or single-slice 3D) tabulated PSF from `hdu` in `fits_file` using an
    /// explicit square `pixel_scale`, ignoring any scale keywords in the header.
    ///
    /// # Errors
    /// Returns [`PsfError::UnsupportedFitsLayout`] if `hdu` is not a 2D (or single-slice 3D)
    /// image, or propagates FITS I/O and [`Self::new`] validation errors.
    pub fn from_fits_hdu_with_scale(
        fits_file: &mut FitsFile,
        hdu: &FitsHdu,
        pixel_scale: Angle,
    ) -> Result<Self, PsfError> {
        let HduInfo::ImageInfo { shape, .. } = &hdu.info else {
            return Err(PsfError::UnsupportedFitsLayout(
                "HDU is not an image".to_string(),
            ));
        };
        let (ny, nx) = match shape.as_slice() {
            [ny, nx] | [1, ny, nx] => (*ny, *nx),
            other => {
                return Err(PsfError::UnsupportedFitsLayout(format!(
                    "expected 2D or single-slice 3D PSF image, got shape {other:?}"
                )));
            }
        };
        if ny == 0 || nx == 0 {
            return Err(PsfError::EmptyArray("PSF"));
        }
        let raw: Vec<f64> = hdu.read_image(fits_file)?;
        let data = RMatrix::from_shape_vec((ny, nx), raw)
            .map_err(|err| PsfError::Fits(err.to_string()))?;
        Self::new(data, pixel_scale)
    }

    /// Opens a FITS file at `path` and reads a tabulated PSF from the primary HDU.
    ///
    /// # Errors
    /// Propagates FITS I/O, header scale parsing, and PSF validation errors from
    /// [`Self::from_fits_hdu`].
    pub fn from_fits_path(path: impl AsRef<Path>) -> Result<Self, PsfError> {
        let mut fits_file = FitsFile::open(path)?;
        let primary = fits_file.primary_hdu()?;
        Self::from_fits_hdu(&mut fits_file, &primary)
    }

    /// Opens a FITS file at `path` and reads a tabulated PSF from the specified HDU
    /// (by 0-based index or extension name, e.g., `"DET_SAMP"` or `"OVERSAMP"`).
    ///
    /// # Errors
    /// Propagates FITS I/O, HDU lookup, header scale parsing, and PSF validation errors.
    pub fn from_fits_path_hdu<T: DescribesHdu>(
        path: impl AsRef<Path>,
        hdu_description: T,
    ) -> Result<Self, PsfError> {
        let mut fits_file = FitsFile::open(path)?;
        let hdu = fits_file.hdu(hdu_description)?;
        Self::from_fits_hdu(&mut fits_file, &hdu)
    }

    /// Opens a FITS file at `path` and reads a tabulated PSF from the primary HDU with an
    /// explicit square `pixel_scale`.
    ///
    /// # Errors
    /// Propagates FITS I/O and [`Self::new`] validation errors.
    pub fn from_fits_path_with_scale(
        path: impl AsRef<Path>,
        pixel_scale: Angle,
    ) -> Result<Self, PsfError> {
        let mut fits_file = FitsFile::open(path)?;
        let primary = fits_file.primary_hdu()?;
        Self::from_fits_hdu_with_scale(&mut fits_file, &primary, pixel_scale)
    }

    /// Writes the PSF to a 2D `Double` FITS file at `path` (overwriting if it already exists),
    /// recording `PIXELSCL` ($\mathrm{arcsec}$) and centered linear WCS keywords
    /// (`CDELT1`, `CDELT2`, `CUNIT1`, `CUNIT2`, `CRPIX1`, `CRPIX2`).
    ///
    /// # Errors
    /// Returns [`PsfError::Fits`] if FITS creation or writing fails.
    pub fn write_fits_path(&self, path: impl AsRef<Path>) -> Result<(), PsfError> {
        let (ny, nx) = self.shape();
        let desc = ImageDescription {
            data_type: ImageType::Double,
            dimensions: &[ny, nx],
        };
        let mut fits_file = FitsFile::create(path)
            .with_custom_primary(&desc)
            .overwrite()
            .open()?;
        let primary = fits_file.primary_hdu()?;

        let mut buffer = Vec::with_capacity(ny * nx);
        for y in 0..ny {
            for x in 0..nx {
                buffer.push(self.data[[y, x]]);
            }
        }
        primary.write_image(&mut fits_file, &buffer)?;

        let scale_deg = self.pixel_scale.as_deg();
        primary.write_key(
            &mut fits_file,
            "PIXELSCL",
            (self.pixel_scale.as_arcsec(), "Pixel scale (arcsec)"),
        )?;
        primary.write_key(&mut fits_file, "CUNIT1", "deg")?;
        primary.write_key(&mut fits_file, "CUNIT2", "deg")?;
        primary.write_key(&mut fits_file, "CRPIX1", usize_to_f64(nx / 2) + 1.0)?;
        primary.write_key(&mut fits_file, "CRPIX2", usize_to_f64(ny / 2) + 1.0)?;
        primary.write_key(&mut fits_file, "CDELT1", -scale_deg)?;
        primary.write_key(&mut fits_file, "CDELT2", scale_deg)?;
        Ok(())
    }
}

fn read_pixel_scale(fits_file: &mut FitsFile, hdu: &FitsHdu) -> Result<Angle, PsfError> {
    if let Some(arcsec) = read_optional_f64(fits_file, hdu, "PIXELSCL")?
        .or(read_optional_f64(fits_file, hdu, "PIXSCALE")?)
    {
        return validate_positive_angle(Angle::from_arcsec(arcsec));
    }

    let cunit1 = read_optional_string(fits_file, hdu, "CUNIT1")?;
    let cunit2 = read_optional_string(fits_file, hdu, "CUNIT2")?;

    let cd11 = read_optional_f64(fits_file, hdu, "CD1_1")?;
    let cd22 = read_optional_f64(fits_file, hdu, "CD2_2")?;
    if let (Some(cd11), Some(cd22)) = (cd11, cd22) {
        let cd12 = read_optional_f64(fits_file, hdu, "CD1_2")?.unwrap_or(0.0);
        let cd21 = read_optional_f64(fits_file, hdu, "CD2_1")?.unwrap_or(0.0);
        let sx = parse_angular_value(cd11.hypot(cd21), cunit1.as_deref())?;
        let sy = parse_angular_value(cd12.hypot(cd22), cunit2.as_deref().or(cunit1.as_deref()))?;
        return check_square_scale(sx, sy);
    }

    let cdelt1 = read_optional_f64(fits_file, hdu, "CDELT1")?;
    let cdelt2 = read_optional_f64(fits_file, hdu, "CDELT2")?;
    if let (Some(d1), Some(d2)) = (cdelt1, cdelt2) {
        let sx = parse_angular_value(d1.abs(), cunit1.as_deref())?;
        let sy = parse_angular_value(d2.abs(), cunit2.as_deref().or(cunit1.as_deref()))?;
        return check_square_scale(sx, sy);
    }

    Err(PsfError::MissingPixelScale)
}

fn validate_positive_angle(angle: Angle) -> Result<Angle, PsfError> {
    let rad = angle.as_rad();
    if !rad.is_finite() || rad <= 0.0 {
        return Err(PsfError::InvalidPixelScale { scale_rad: rad });
    }
    Ok(angle)
}

fn check_square_scale(sx: Angle, sy: Angle) -> Result<Angle, PsfError> {
    let sx = validate_positive_angle(sx)?;
    let sy = validate_positive_angle(sy)?;
    let max_rad = sx.as_rad().max(sy.as_rad());
    if (sx.as_rad() - sy.as_rad()).abs() / max_rad > SQUARE_PIXEL_RTOL {
        return Err(PsfError::InvalidOption(
            "tabulated PSF FITS header has non-square spatial pixels",
        ));
    }
    Ok(Angle::from_rad(f64::midpoint(sx.as_rad(), sy.as_rad())))
}

fn parse_angular_value(value: f64, unit: Option<&str>) -> Result<Angle, PsfError> {
    let normalized = unit.map_or_else(|| "deg".to_string(), |u| u.trim().to_ascii_lowercase());
    match normalized.as_str() {
        "" | "deg" | "degree" | "degrees" => Ok(Angle::from_deg(value)),
        "arcmin" | "arcmins" => Ok(Angle::from_arcmin(value)),
        "arcsec" | "arcsecs" | "asec" => Ok(Angle::from_arcsec(value)),
        "mas" | "milliarcsec" => Ok(Angle::from_mas(value)),
        "rad" | "radian" | "radians" => Ok(Angle::from_rad(value)),
        other => Err(PsfError::UnsupportedFitsUnit(other.to_string())),
    }
}

fn read_optional_f64(
    fits_file: &mut FitsFile,
    hdu: &FitsHdu,
    key: &str,
) -> Result<Option<f64>, PsfError> {
    match hdu.read_key::<f64>(fits_file, key) {
        Ok(value) => Ok(Some(value)),
        Err(FitsioError::Fits(err)) if err.status == CFITSIO_KEY_NO_EXIST => Ok(None),
        Err(err) => Err(err.into()),
    }
}

fn read_optional_string(
    fits_file: &mut FitsFile,
    hdu: &FitsHdu,
    key: &str,
) -> Result<Option<String>, PsfError> {
    match hdu.read_key::<String>(fits_file, key) {
        Ok(value) => Ok(Some(value)),
        Err(FitsioError::Fits(err)) if err.status == CFITSIO_KEY_NO_EXIST => Ok(None),
        Err(err) => Err(err.into()),
    }
}

#[cfg(test)]
mod tests {
    use std::env;
    use std::fs;
    use std::path::PathBuf;
    use std::sync::atomic::AtomicUsize;
    use std::sync::atomic::Ordering;

    use fitsio::FitsFile;
    use fitsio::images::ImageDescription;
    use fitsio::images::ImageType;
    use planetes_ext::types::RMatrix;

    use super::Psf;
    use super::PsfError;
    use crate::beam::{Angle, Beam};

    static TEMP_COUNTER: AtomicUsize = AtomicUsize::new(0);

    fn temp_fits_path(stem: &str) -> PathBuf {
        let id = TEMP_COUNTER.fetch_add(1, Ordering::Relaxed);
        env::temp_dir().join(format!(
            "spectre_psf_{stem}_{}_{id}.fits",
            std::process::id()
        ))
    }

    #[test]
    fn roundtrips_psf_through_fits_primary_hdu() {
        let scale = Angle::from_mas(31.0);
        let beam = Beam::new(
            Angle::from_mas(140.0),
            Angle::from_mas(110.0),
            Angle::from_deg(30.0),
        )
        .unwrap();
        let psf = Psf::from_beam(beam, scale, Some((25, 25))).unwrap();

        let path = temp_fits_path("roundtrip");
        psf.write_fits_path(&path).unwrap();
        let loaded = Psf::from_fits_path(&path).unwrap();
        let _ = fs::remove_file(&path);

        assert_eq!(loaded.shape(), psf.shape());
        assert!((loaded.pixel_scale().as_mas() - scale.as_mas()).abs() < 1e-12);
        for y in 0..25 {
            for x in 0..25 {
                assert!((loaded.data()[[y, x]] - psf.data()[[y, x]]).abs() < 1e-15);
            }
        }
    }

    #[test]
    fn reads_multi_extension_webbpsf_style_and_rotated_cd_matrix_headers() {
        let path = temp_fits_path("multi_ext");
        let desc_primary = ImageDescription {
            data_type: ImageType::Double,
            dimensions: &[5, 5],
        };
        let mut fits_file = FitsFile::create(&path)
            .with_custom_primary(&desc_primary)
            .overwrite()
            .open()
            .unwrap();

        // Primary HDU: rotated CD matrix corresponding to 12.25 mas/pix (e.g. VLT/SPHERE).
        let primary = fits_file.primary_hdu().unwrap();
        let mut pdata = vec![0.0_f64; 25];
        pdata[12] = 1.0;
        primary.write_image(&mut fits_file, &pdata).unwrap();
        let scale_deg = Angle::from_mas(12.25).as_deg();
        let theta = 25.0_f64.to_radians();
        let (s, c) = theta.sin_cos();
        primary
            .write_key(&mut fits_file, "CD1_1", -scale_deg * c)
            .unwrap();
        primary
            .write_key(&mut fits_file, "CD1_2", scale_deg * s)
            .unwrap();
        primary
            .write_key(&mut fits_file, "CD2_1", scale_deg * s)
            .unwrap();
        primary
            .write_key(&mut fits_file, "CD2_2", scale_deg * c)
            .unwrap();

        // Extension 1 ("DET_SAMP"): WebbPSF-style PIXELSCL in arcsec/pixel.
        let desc_det = ImageDescription {
            data_type: ImageType::Double,
            dimensions: &[7, 7],
        };
        let det = fits_file.create_image("DET_SAMP", &desc_det).unwrap();
        let mut ddata = vec![0.0_f64; 49];
        ddata[24] = 0.92;
        det.write_image(&mut fits_file, &ddata).unwrap();
        det.write_key(&mut fits_file, "PIXELSCL", 0.063_f64)
            .unwrap();

        // Extension 2 ("RAW_CUTOUT"): no scale keywords at all.
        let raw_ext = fits_file.create_image("RAW_CUTOUT", &desc_primary).unwrap();
        raw_ext.write_image(&mut fits_file, &pdata).unwrap();
        drop(fits_file);

        let from_cd = Psf::from_fits_path(&path).unwrap();
        assert_eq!(from_cd.shape(), (5, 5));
        assert!((from_cd.pixel_scale().as_mas() - 12.25).abs() < 1e-9);

        let from_ext = Psf::from_fits_path_hdu(&path, "DET_SAMP").unwrap();
        assert_eq!(from_ext.shape(), (7, 7));
        assert!((from_ext.pixel_scale().as_arcsec() - 0.063).abs() < 1e-12);
        assert!((from_ext.total_flux() - 0.92).abs() < 1e-12);

        let missing = Psf::from_fits_path_hdu(&path, "RAW_CUTOUT");
        assert_eq!(missing, Err(PsfError::MissingPixelScale));

        let explicit_scale = Angle::from_mas(9.942); // Keck/NIRC2 narrow camera.
        let mut reopened = FitsFile::open(&path).unwrap();
        let raw_hdu = reopened.hdu("RAW_CUTOUT").unwrap();
        let with_override =
            Psf::from_fits_hdu_with_scale(&mut reopened, &raw_hdu, explicit_scale).unwrap();
        assert!((with_override.pixel_scale().as_mas() - 9.942).abs() < 1e-12);

        let _ = fs::remove_file(&path);
    }

    #[test]
    fn reads_single_slice_3d_psf_and_rejects_non_square_cdelt() {
        let path = temp_fits_path("3d_and_nonsquare");
        let desc_3d = ImageDescription {
            data_type: ImageType::Double,
            dimensions: &[1, 5, 5],
        };
        let mut fits_file = FitsFile::create(&path)
            .with_custom_primary(&desc_3d)
            .overwrite()
            .open()
            .unwrap();
        let primary = fits_file.primary_hdu().unwrap();
        let data = RMatrix::from_elem((5, 5), 0.04);
        primary
            .write_image(&mut fits_file, data.as_slice().unwrap())
            .unwrap();
        primary
            .write_key(&mut fits_file, "CUNIT1", "arcsec")
            .unwrap();
        primary
            .write_key(&mut fits_file, "CDELT1", -0.02_f64)
            .unwrap();
        primary
            .write_key(&mut fits_file, "CDELT2", 0.02_f64)
            .unwrap();

        let desc_ns = ImageDescription {
            data_type: ImageType::Double,
            dimensions: &[5, 5],
        };
        let nonsq = fits_file.create_image("NONSQUARE", &desc_ns).unwrap();
        nonsq
            .write_image(&mut fits_file, data.as_slice().unwrap())
            .unwrap();
        nonsq
            .write_key(&mut fits_file, "CDELT1", -0.001_f64)
            .unwrap();
        nonsq
            .write_key(&mut fits_file, "CDELT2", 0.002_f64)
            .unwrap();
        drop(fits_file);

        let psf = Psf::from_fits_path(&path).unwrap();
        assert_eq!(psf.shape(), (5, 5));
        assert!((psf.pixel_scale().as_arcsec() - 0.02).abs() < 1e-12);

        let err = Psf::from_fits_path_hdu(&path, "NONSQUARE").unwrap_err();
        assert!(matches!(err, PsfError::InvalidOption(_)));

        let _ = fs::remove_file(&path);
    }
}
