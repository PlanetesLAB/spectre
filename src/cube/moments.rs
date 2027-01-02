use std::path::Path;

use fitsio::FitsFile;
use fitsio::hdu::DescribesHdu;
use fitsio::hdu::FitsHdu;
use fitsio::hdu::HduInfo;
use fitsio::images::ImageDescription;
use fitsio::images::ImageType;
use planetes_ext::types::RMatrix;

use super::CubeError;
use super::fits::{bunit_to_fits_str, read_optional_string, read_spatial_wcs, write_spatial_wcs};
use super::verify_psf_scale;
use super::{SpatialWcs, SpectralCube};
use crate::beam::Beam;
use crate::beam::{BeamError, FitsBeam};
use crate::constants::SIGMA_TO_FWHM;
use crate::psf::convolve_fft;
use crate::psf::{ConvolveOptions, MatchingOptions, Psf};
use crate::spectrum::{FluxUnit, SpectralUnit};

/// Two-dimensional spatial map produced by collapsing a [`SpectralCube`] along its
/// spectral axis, preserving spatial WCS, output unit string, and optional Gaussian beam.
#[derive(Clone, Debug, PartialEq)]
pub struct Map2D {
    data: RMatrix,
    spatial_wcs: SpatialWcs,
    unit: String,
    beam: Option<Beam>,
}

impl Map2D {
    /// Constructs a validated 2D spatial map with its spatial WCS, FITS `BUNIT` string,
    /// and optional Gaussian beam.
    ///
    /// # Errors
    /// Returns [`CubeError::EmptyCube`] if `data` has a zero-length axis or
    /// [`CubeError::InvalidWcs`] if `spatial_wcs` fails validation.
    pub fn new(
        data: RMatrix,
        spatial_wcs: SpatialWcs,
        unit: impl Into<String>,
        beam: Option<Beam>,
    ) -> Result<Self, CubeError> {
        let (ny, nx) = data.dim();
        if ny == 0 || nx == 0 {
            return Err(CubeError::EmptyCube);
        }
        spatial_wcs.validate()?;
        Ok(Self {
            data,
            spatial_wcs,
            unit: unit.into(),
            beam,
        })
    }

    /// Underlying `(ny, nx)` map array.
    #[must_use]
    pub const fn data(&self) -> &RMatrix {
        &self.data
    }

    /// Spatial dimensions `(ny, nx)`.
    #[must_use]
    pub fn shape(&self) -> (usize, usize) {
        self.data.dim()
    }

    /// Spatial WCS header of the map.
    #[must_use]
    pub const fn spatial_wcs(&self) -> &SpatialWcs {
        &self.spatial_wcs
    }

    /// FITS `BUNIT` string of the map pixels.
    #[must_use]
    pub fn unit(&self) -> &str {
        &self.unit
    }

    /// Optional single Gaussian beam associated with the map.
    #[must_use]
    pub const fn beam(&self) -> Option<Beam> {
        self.beam
    }

    /// Convolves the 2D map with an arbitrary 2D `kernel` via 2D FFT convolution.
    ///
    /// Clears any analytical Gaussian [`Beam`] metadata on the returned map.
    ///
    /// # Errors
    /// Propagates [`crate::psf::PsfError`] from [`convolve_fft`].
    pub fn convolve_with_kernel(
        &self,
        kernel: &RMatrix,
        options: ConvolveOptions,
    ) -> Result<Self, CubeError> {
        let data = convolve_fft(&self.data, kernel, options)?;
        Ok(Self {
            data,
            spatial_wcs: self.spatial_wcs.clone(),
            unit: self.unit.clone(),
            beam: None,
        })
    }

    /// Convolves the 2D map with a tabulated 2D [`Psf`] via 2D FFT convolution.
    ///
    /// Verifies that the map's square spatial pixel scale matches `psf.pixel_scale()` within
    /// $0.1\%$ and clears any analytical Gaussian [`Beam`] metadata.
    ///
    /// # Errors
    /// Returns [`CubeError::InvalidWcs`] if pixels are non-square, `distance_pc` is missing
    /// for `AU` axes, or pixel scales do not match, or propagates [`crate::psf::PsfError`].
    pub fn convolve_with_psf(
        &self,
        psf: &Psf,
        distance_pc: Option<f64>,
        options: ConvolveOptions,
    ) -> Result<Self, CubeError> {
        let pixel_scale = self.spatial_wcs.square_pixel_scale(distance_pc)?;
        verify_psf_scale(pixel_scale, psf)?;
        self.convolve_with_kernel(psf.data(), options)
    }

    /// Computes a regularized Fourier PSF matching kernel transforming `source` to `target`
    /// and convolves this map with that kernel.
    ///
    /// # Errors
    /// Returns [`CubeError::InvalidWcs`] if pixels are non-square, `distance_pc` is missing
    /// for `AU` axes, or pixel scales do not match, or propagates [`crate::psf::PsfError`].
    pub fn match_psf(
        &self,
        source: &Psf,
        target: &Psf,
        distance_pc: Option<f64>,
        matching: MatchingOptions,
        convolve: ConvolveOptions,
    ) -> Result<Self, CubeError> {
        let pixel_scale = self.spatial_wcs.square_pixel_scale(distance_pc)?;
        verify_psf_scale(pixel_scale, source)?;
        verify_psf_scale(pixel_scale, target)?;
        let kernel = source.matching_kernel(target, matching)?;
        self.convolve_with_kernel(&kernel, convolve)
    }

    /// Writes the 2D map to a FITS file at `path` (overwriting if it already exists)
    /// with spatial WCS, optional `BUNIT`, and optional `BMAJ`/`BMIN`/`BPA` keywords.
    ///
    /// # Errors
    /// Returns [`CubeError`] if FITS creation or writing fails.
    pub fn write_fits_path(&self, path: impl AsRef<Path>) -> Result<(), CubeError> {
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
        self.write_to_hdu(&mut fits_file, &primary)
    }

    /// Appends the 2D map as a named `Double` image extension HDU (`extname`) to an open
    /// [`FitsFile`], returning the newly created [`FitsHdu`].
    ///
    /// # Errors
    /// Returns [`CubeError`] if creating or writing the extension HDU fails.
    pub fn write_fits_extension(
        &self,
        fits_file: &mut FitsFile,
        extname: &str,
    ) -> Result<FitsHdu, CubeError> {
        let (ny, nx) = self.shape();
        let desc = ImageDescription {
            data_type: ImageType::Double,
            dimensions: &[ny, nx],
        };
        let hdu = fits_file.create_image(extname, &desc)?;
        self.write_to_hdu(fits_file, &hdu)?;
        Ok(hdu)
    }

    fn write_to_hdu(&self, fits_file: &mut FitsFile, hdu: &FitsHdu) -> Result<(), CubeError> {
        let (ny, nx) = self.shape();
        let mut buffer = Vec::with_capacity(ny * nx);
        for y in 0..ny {
            for x in 0..nx {
                buffer.push(self.data[[y, x]]);
            }
        }
        hdu.write_image(fits_file, &buffer)?;
        write_spatial_wcs(fits_file, hdu, &self.spatial_wcs)?;
        if !self.unit.is_empty() {
            hdu.write_key(fits_file, "BUNIT", self.unit.as_str())?;
        }
        if let Some(beam) = self.beam {
            beam.write_fits_hdu(fits_file, hdu)?;
        }
        Ok(())
    }

    /// Reads a 2D FITS map from `hdu` inside an open [`FitsFile`].
    ///
    /// # Errors
    /// Returns [`CubeError`] if `hdu` is not a 2D image or fails WCS/beam parsing.
    pub fn from_fits_hdu(fits_file: &mut FitsFile, hdu: &FitsHdu) -> Result<Self, CubeError> {
        let HduInfo::ImageInfo { shape, .. } = &hdu.info else {
            return Err(CubeError::UnsupportedFitsLayout(
                "HDU is not an image".to_string(),
            ));
        };
        let [ny, nx] = *shape.as_slice() else {
            return Err(CubeError::UnsupportedFitsLayout(format!(
                "expected 2D map, got shape {shape:?}"
            )));
        };
        let raw: Vec<f64> = hdu.read_image(fits_file)?;
        let data = RMatrix::from_shape_vec((ny, nx), raw)
            .map_err(|err| CubeError::Fits(err.to_string()))?;
        let spatial_wcs = read_spatial_wcs(fits_file, hdu)?;
        let unit = read_optional_string(fits_file, hdu, "BUNIT")?.unwrap_or_default();
        let beam = match Beam::from_fits_hdu(fits_file, hdu) {
            Ok(b) => Some(b),
            Err(BeamError::MissingFitsBeam) => None,
            Err(err) => return Err(err.into()),
        };
        Ok(Self {
            data,
            spatial_wcs,
            unit,
            beam,
        })
    }

    /// Reads a 2D FITS map from the primary HDU of an open [`FitsFile`].
    ///
    /// # Errors
    /// Propagates errors from [`Self::from_fits_hdu`].
    pub fn from_fits_file(fits_file: &mut FitsFile) -> Result<Self, CubeError> {
        let primary = fits_file.primary_hdu()?;
        Self::from_fits_hdu(fits_file, &primary)
    }

    /// Opens a 2D FITS map at `path` from the primary HDU.
    ///
    /// # Errors
    /// Returns [`CubeError`] if opening or parsing fails.
    pub fn from_fits_path(path: impl AsRef<Path>) -> Result<Self, CubeError> {
        let mut fits_file = FitsFile::open(path)?;
        Self::from_fits_file(&mut fits_file)
    }

    /// Opens a FITS file at `path` and reads a 2D map from the specified HDU
    /// (by 0-based index or extension name, e.g., `"IntMap"` or `"TauMap"`).
    ///
    /// # Errors
    /// Returns [`CubeError`] if opening the file, locating the HDU, or parsing fails.
    pub fn from_fits_path_hdu<T: DescribesHdu>(
        path: impl AsRef<Path>,
        hdu_description: T,
    ) -> Result<Self, CubeError> {
        let mut fits_file = FitsFile::open(path)?;
        let hdu = fits_file.hdu(hdu_description)?;
        Self::from_fits_hdu(&mut fits_file, &hdu)
    }
}

impl SpectralCube {
    /// Computes the masked Moment 0 (integrated intensity) map:
    /// $M_{0}(y, x) = \sum_{k} I_{k, y, x} \Delta x_{k}$.
    ///
    /// Pixels where every channel is masked or non-finite receive `NaN`.
    ///
    /// # Errors
    /// Returns [`CubeError::Spectrum`] if channel widths cannot be inferred.
    pub fn moment0(&self) -> Result<Map2D, CubeError> {
        let widths = self.spectral_axis().channel_widths()?;
        let (n_spec, ny, nx) = self.shape();
        let mut out = RMatrix::from_elem((ny, nx), f64::NAN);

        for y in 0..ny {
            for x in 0..nx {
                let mut sum = 0.0;
                let mut any = false;
                for k in 0..n_spec {
                    if !self.is_masked(k, y, x) {
                        sum += self.data()[[k, y, x]] * widths[k];
                        any = true;
                    }
                }
                if any {
                    out[[y, x]] = sum;
                }
            }
        }

        Ok(Map2D {
            data: out,
            spatial_wcs: self.spatial_wcs().clone(),
            unit: moment0_unit_str(self.flux_unit(), self.spectral_axis().unit()),
            beam: self.single_beam(),
        })
    }

    /// Computes the masked Moment 1 (intensity-weighted spectral coordinate) map:
    /// $M_{1}(y, x) = \frac{\sum_{k} x_{k} I_{k, y, x} \Delta x_{k}}{\sum_{k} I_{k, y, x} \Delta x_{k}}$.
    ///
    /// Pixels with no valid channels or zero integrated intensity receive `NaN`.
    ///
    /// # Errors
    /// Returns [`CubeError::Spectrum`] if channel widths cannot be inferred.
    pub fn moment1(&self) -> Result<Map2D, CubeError> {
        let widths = self.spectral_axis().channel_widths()?;
        let coords = self.spectral_axis().values();
        let origin = coords[0];
        let (n_spec, ny, nx) = self.shape();
        let mut out = RMatrix::from_elem((ny, nx), f64::NAN);

        for y in 0..ny {
            for x in 0..nx {
                let mut m0 = 0.0;
                let mut m1 = 0.0;
                for k in 0..n_spec {
                    if !self.is_masked(k, y, x) {
                        let w = self.data()[[k, y, x]] * widths[k];
                        m0 += w;
                        m1 += (coords[k] - origin) * w;
                    }
                }
                if m0 != 0.0 {
                    out[[y, x]] = origin + m1 / m0;
                }
            }
        }

        Ok(Map2D {
            data: out,
            spatial_wcs: self.spatial_wcs().clone(),
            unit: spectral_unit_str(self.spectral_axis().unit()).to_string(),
            beam: self.single_beam(),
        })
    }

    /// Computes the masked Moment 2 (intensity-weighted variance) map:
    /// $M_{2}(y, x) = \frac{\sum_{k} (x_{k} - M_{1}(y, x))^{2} I_{k, y, x} \Delta x_{k}}{\sum_{k} I_{k, y, x} \Delta x_{k}}$.
    ///
    /// Pixels with no valid channels or zero integrated intensity receive `NaN`.
    ///
    /// # Errors
    /// Returns [`CubeError::Spectrum`] if channel widths cannot be inferred.
    pub fn moment2_variance(&self) -> Result<Map2D, CubeError> {
        let mom1 = self.moment1()?;
        let widths = self.spectral_axis().channel_widths()?;
        let coords = self.spectral_axis().values();
        let (n_spec, ny, nx) = self.shape();
        let mut out = RMatrix::from_elem((ny, nx), f64::NAN);

        for y in 0..ny {
            for x in 0..nx {
                let mu = mom1.data[[y, x]];
                if !mu.is_finite() {
                    continue;
                }
                let mut m0 = 0.0;
                let mut m2 = 0.0;
                for k in 0..n_spec {
                    if !self.is_masked(k, y, x) {
                        let w = self.data()[[k, y, x]] * widths[k];
                        let dx = coords[k] - mu;
                        m0 += w;
                        m2 += dx * dx * w;
                    }
                }
                if m0 != 0.0 {
                    out[[y, x]] = m2 / m0;
                }
            }
        }

        Ok(Map2D {
            data: out,
            spatial_wcs: self.spatial_wcs().clone(),
            unit: spectral_unit_sq_str(self.spectral_axis().unit()).to_string(),
            beam: self.single_beam(),
        })
    }

    /// Computes the masked linewidth dispersion map $\sigma(y, x) = \sqrt{M_{2}(y, x)}$.
    ///
    /// Pixels with non-positive or non-finite Moment 2 receive `NaN`.
    ///
    /// # Errors
    /// Propagates errors from [`Self::moment2_variance`].
    pub fn linewidth_sigma(&self) -> Result<Map2D, CubeError> {
        let var = self.moment2_variance()?;
        let data = var
            .data
            .mapv(|v| if v.is_finite() && v >= 0.0 { v.sqrt() } else { f64::NAN });
        Ok(Map2D {
            data,
            spatial_wcs: self.spatial_wcs().clone(),
            unit: spectral_unit_str(self.spectral_axis().unit()).to_string(),
            beam: self.single_beam(),
        })
    }

    /// Computes the masked Gaussian linewidth map $\mathrm{FWHM}(y, x) = \sqrt{8 \ln 2}\,\sigma(y, x)$.
    ///
    /// # Errors
    /// Propagates errors from [`Self::linewidth_sigma`].
    pub fn linewidth_fwhm(&self) -> Result<Map2D, CubeError> {
        let mut map = self.linewidth_sigma()?;
        map.data.mapv_inplace(|v| v * SIGMA_TO_FWHM);
        Ok(map)
    }

    /// Computes the masked peak intensity map (CASA moment 8):
    /// $I_{\mathrm{peak}}(y, x) = \max_{k} I_{k, y, x}$.
    #[must_use]
    pub fn peak_intensity(&self) -> Map2D {
        let (n_spec, ny, nx) = self.shape();
        let mut out = RMatrix::from_elem((ny, nx), f64::NAN);

        for y in 0..ny {
            for x in 0..nx {
                let mut best = f64::NEG_INFINITY;
                let mut any = false;
                for k in 0..n_spec {
                    if !self.is_masked(k, y, x) {
                        let v = self.data()[[k, y, x]];
                        if !any || v > best {
                            best = v;
                            any = true;
                        }
                    }
                }
                if any {
                    out[[y, x]] = best;
                }
            }
        }

        Map2D {
            data: out,
            spatial_wcs: self.spatial_wcs().clone(),
            unit: bunit_to_fits_str(self.flux_unit()).to_string(),
            beam: self.single_beam(),
        }
    }

    /// Computes the masked spectral coordinate of peak intensity (CASA moment 9):
    /// $x_{\mathrm{peak}}(y, x) = x_{\arg\max_{k} I_{k, y, x}}$.
    #[must_use]
    pub fn peak_coordinate(&self) -> Map2D {
        let coords = self.spectral_axis().values();
        let (n_spec, ny, nx) = self.shape();
        let mut out = RMatrix::from_elem((ny, nx), f64::NAN);

        for y in 0..ny {
            for x in 0..nx {
                let mut best = f64::NEG_INFINITY;
                let mut best_k = None;
                for k in 0..n_spec {
                    if !self.is_masked(k, y, x) {
                        let v = self.data()[[k, y, x]];
                        if best_k.is_none() || v > best {
                            best = v;
                            best_k = Some(k);
                        }
                    }
                }
                if let Some(k) = best_k {
                    out[[y, x]] = coords[k];
                }
            }
        }

        Map2D {
            data: out,
            spatial_wcs: self.spatial_wcs().clone(),
            unit: spectral_unit_str(self.spectral_axis().unit()).to_string(),
            beam: self.single_beam(),
        }
    }

    const fn single_beam(&self) -> Option<Beam> {
        match self.beam() {
            Some(FitsBeam::Single(b)) => Some(*b),
            Some(FitsBeam::Table(_)) | None => None,
        }
    }
}

const fn spectral_unit_str(unit: SpectralUnit) -> &'static str {
    match unit {
        SpectralUnit::Hz => "Hz",
        SpectralUnit::KHz => "kHz",
        SpectralUnit::MHz => "MHz",
        SpectralUnit::GHz => "GHz",
        SpectralUnit::Meter => "m",
        SpectralUnit::Millimeter => "mm",
        SpectralUnit::Micrometer => "um",
        SpectralUnit::Nanometer => "nm",
        SpectralUnit::Angstrom => "Angstrom",
        SpectralUnit::InvCm => "cm-1",
        SpectralUnit::MetersPerSecond => "m/s",
        SpectralUnit::KilometersPerSecond => "km/s",
    }
}

const fn spectral_unit_sq_str(unit: SpectralUnit) -> &'static str {
    match unit {
        SpectralUnit::Hz => "Hz^2",
        SpectralUnit::KHz => "kHz^2",
        SpectralUnit::MHz => "MHz^2",
        SpectralUnit::GHz => "GHz^2",
        SpectralUnit::Meter => "m^2",
        SpectralUnit::Millimeter => "mm^2",
        SpectralUnit::Micrometer => "um^2",
        SpectralUnit::Nanometer => "nm^2",
        SpectralUnit::Angstrom => "Angstrom^2",
        SpectralUnit::InvCm => "(cm-1)^2",
        SpectralUnit::MetersPerSecond => "(m/s)^2",
        SpectralUnit::KilometersPerSecond => "(km/s)^2",
    }
}

fn moment0_unit_str(flux_unit: FluxUnit, spec_unit: SpectralUnit) -> String {
    if flux_unit == FluxUnit::ErgPerSPerCm2PerHzPerSr && spec_unit == SpectralUnit::Hz {
        return "erg s-1 cm-2 sr-1".to_string();
    }
    if flux_unit == FluxUnit::ErgPerSPerCm2PerHz && spec_unit == SpectralUnit::Hz {
        return "erg s-1 cm-2".to_string();
    }
    let f = bunit_to_fits_str(flux_unit);
    let s = spectral_unit_str(spec_unit);
    if f.is_empty() {
        s.to_string()
    } else {
        format!("{f} {s}")
    }
}
