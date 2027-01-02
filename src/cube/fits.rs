use std::path::Path;

use fitsio::FitsFile;
use fitsio::errors::Error as FitsioError;
use fitsio::hdu::DescribesHdu;
use fitsio::hdu::FitsHdu;
use fitsio::hdu::HduInfo;
use fitsio::images::ImageDescription;
use fitsio::images::ImageType;
use planetes_ext::types::RTensor;

use super::{CubeError, SpatialAxisUnit};
use super::{SpatialWcs, SpectralCube};
use crate::beam::Beam;
use crate::beam::{BeamError, FitsBeam};
use crate::beam::{read_fits_beams_hdu, write_fits_beams_table};
use crate::spectrum::SpectrumError;
use crate::spectrum::{
    bunit_to_fits_str as spectrum_bunit_to_fits_str,
    parse_bunit_with_scale as spectrum_parse_bunit_with_scale,
    read_optional_f64 as spectrum_read_optional_f64,
    read_optional_string as spectrum_read_optional_string,
    read_spectral_axis as spectrum_read_spectral_axis,
    write_spectral_axis as spectrum_write_spectral_axis,
};

const CFITSIO_BAD_HDU_NUM: i32 = 301;

fn map_spectrum_fits_error(err: SpectrumError) -> CubeError {
    match err {
        SpectrumError::InvalidWcs(msg) => CubeError::InvalidWcs(msg),
        SpectrumError::UnsupportedFitsLayout(msg) => CubeError::UnsupportedFitsLayout(msg),
        SpectrumError::UnsupportedFitsUnit(unit) => CubeError::UnsupportedFitsUnit(unit),
        SpectrumError::Fits(msg) => CubeError::Fits(msg),
        other => CubeError::Spectrum(other),
    }
}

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
        let spectral_axis = spectrum_read_spectral_axis(fits_file, hdu, 3, n_spec)
            .map_err(map_spectrum_fits_error)?;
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

    /// Creates a FITS file at `path` (overwriting if it already exists), writes the cube
    /// as a 3D `Double` primary HDU in `(n_spec, ny, nx)` order with spatial and spectral
    /// WCS keywords, `BUNIT`, optional `RESTFRQ`, `NaN`-blanked masked voxels, and beam
    /// metadata (`BMAJ`/`BMIN`/`BPA` for a single beam or a `BEAMS` binary table), and
    /// returns the open [`FitsFile`] so callers can append extra header keywords or
    /// extension HDUs without reopening.
    ///
    /// # Errors
    /// Returns [`CubeError`] if FITS creation or writing fails.
    pub fn write_fits_create(&self, path: impl AsRef<Path>) -> Result<FitsFile, CubeError> {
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
        spectrum_write_spectral_axis(&mut fits_file, &primary, 3, &self.spectral_axis)
            .map_err(map_spectrum_fits_error)?;
        primary.write_key(&mut fits_file, "BUNIT", bunit_to_fits_str(self.flux_unit))?;

        match &self.beam {
            Some(FitsBeam::Single(beam)) => beam.write_fits_hdu(&mut fits_file, &primary)?,
            Some(FitsBeam::Table(beams)) => {
                let _ = write_fits_beams_table(&mut fits_file, beams)?;
            }
            None => {}
        }

        Ok(fits_file)
    }

    /// Writes the cube to a FITS file at `path` (overwriting if it already exists).
    ///
    /// # Errors
    /// Propagates errors from [`Self::write_fits_create`].
    pub fn write_fits_path(&self, path: impl AsRef<Path>) -> Result<(), CubeError> {
        let _ = self.write_fits_create(path)?;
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

pub(crate) fn parse_bunit_with_scale(
    raw: Option<&str>,
) -> Result<(crate::spectrum::FluxUnit, f64), CubeError> {
    spectrum_parse_bunit_with_scale(raw).map_err(map_spectrum_fits_error)
}

pub(crate) const fn bunit_to_fits_str(unit: crate::spectrum::FluxUnit) -> &'static str {
    spectrum_bunit_to_fits_str(unit)
}

fn read_optional_f64(
    fits_file: &mut FitsFile,
    hdu: &FitsHdu,
    key: &str,
) -> Result<Option<f64>, CubeError> {
    spectrum_read_optional_f64(fits_file, hdu, key).map_err(map_spectrum_fits_error)
}

pub(crate) fn read_optional_string(
    fits_file: &mut FitsFile,
    hdu: &FitsHdu,
    key: &str,
) -> Result<Option<String>, CubeError> {
    spectrum_read_optional_string(fits_file, hdu, key).map_err(map_spectrum_fits_error)
}
