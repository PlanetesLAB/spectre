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

#[cfg(test)]
mod tests {
    use std::fs;
    use std::path::PathBuf;

    use planetes_ext::types::{BTensor, RTensor, RVector};

    use super::Map2D;
    use crate::beam::FitsBeam;
    use crate::beam::{Angle, Beam};
    use crate::constants::SIGMA_TO_FWHM;
    use crate::cube::SpectrumAggregation;
    use crate::cube::{SpatialWcs, SpectralCube};
    use crate::spectrum::{DopplerConvention, FluxUnit, SpectralUnit};
    use crate::spectrum::{SpectralAxis, SpectralCoord};

    fn temp_fits_path(label: &str) -> PathBuf {
        std::env::temp_dir().join(format!(
            "spectre_moments_{}_{}.fits",
            std::process::id(),
            label
        ))
    }

    fn build_synthetic_alma_disk_cube() -> (SpectralCube, BTensor) {
        let (n_spec, ny, nx) = (41_usize, 25_usize, 25_usize);
        let rest_hz = 230.538e9;
        let rest = SpectralCoord::from_hz(rest_hz).unwrap();

        // Build descending frequency axis spanning radio velocity [-5, +5] km/s (dv = 0.25 km/s).
        let vel_kms = RVector::linspace(-5.0, 5.0, n_spec);
        let freq_hz = vel_kms.mapv(|v| {
            DopplerConvention::Radio
                .velocity_mps_to_freq(v * 1e3, rest_hz)
                .unwrap()
        });
        let axis = SpectralAxis::from_centers(freq_hz, SpectralUnit::Hz)
            .unwrap()
            .with_rest(rest, DopplerConvention::Radio)
            .unwrap();
        assert!(!axis.is_ascending());

        let pix_scale = Angle::from_arcsec(0.05);
        let wcs = SpatialWcs::celestial_sin(165.466, -34.704, pix_scale, nx, ny).unwrap();

        let beams: Vec<Beam> = (0..n_spec)
            .map(|k| {
                let t = f64::from(u32::try_from(k).unwrap()) / 40.0;
                Beam::new(
                    Angle::from_arcsec(0.16 + 0.02 * t),
                    Angle::from_arcsec(0.12 + 0.01 * (1.0 - t)),
                    Angle::from_deg(15.0 + 10.0 * t),
                )
                .unwrap()
            })
            .collect();

        // Rotating disk emission: dipole velocity field v0(x, y) = 2.5 * (dx / r),
        // local line dispersion sigma_v = 0.6 km/s, inside an annulus r in [2, 8] pixels.
        let cy = 12.0_f64;
        let cx = 12.0_f64;
        let sigma_v = 0.6_f64;
        let mut data = RTensor::zeros((n_spec, ny, nx));
        let mut disk_mask_3d = BTensor::from_elem((n_spec, ny, nx), false);

        for y in 0..ny {
            let dy = f64::from(u32::try_from(y).unwrap()) - cy;
            for x in 0..nx {
                let dx = f64::from(u32::try_from(x).unwrap()) - cx;
                let r = dx.hypot(dy);
                if (2.0..=8.0).contains(&r) {
                    let v0 = 2.5 * (dx / r);
                    for k in 0..n_spec {
                        let v = vel_kms[k];
                        let val = 0.1 * (-0.5 * ((v - v0) / sigma_v).powi(2)).exp();
                        data[[k, y, x]] = val;
                        if (v - v0).abs() <= 3.0 {
                            disk_mask_3d[[k, y, x]] = true;
                        }
                    }
                }
            }
        }
        // Flag channel 0 as a missing/NaN channel across the entire cube.
        for y in 0..ny {
            for x in 0..nx {
                data[[0, y, x]] = f64::NAN;
            }
        }

        let cube = SpectralCube::new(data, axis, wcs, FluxUnit::JyPerBeam)
            .unwrap()
            .with_beam(FitsBeam::Table(beams))
            .unwrap();
        (cube, disk_mask_3d)
    }

    #[test]
    fn end_to_end_alma_disk_cube_workflow_with_descending_axis_missing_channels_and_varying_beams()
    {
        let cube_path = temp_fits_path("alma_disk_cube");
        let mom0_path = temp_fits_path("alma_disk_mom0");
        let mom1_path = temp_fits_path("alma_disk_mom1");

        // 1. Build synthetic rotating disk cube, write to FITS, and reload from disk.
        let (input_cube, disk_mask_3d) = build_synthetic_alma_disk_cube();
        input_cube.write_fits_path(&cube_path).unwrap();

        let loaded = SpectralCube::from_fits_path(&cube_path).unwrap();
        assert!(!loaded.spectral_axis().is_ascending());
        assert!(loaded.is_masked(0, 12, 12));

        // 2. Convert descending frequency to ascending radio velocity (km/s).
        let vel_cube = loaded
            .with_spectral_unit(SpectralUnit::KilometersPerSecond, None, None)
            .unwrap();
        assert!(vel_cube.spectral_axis().is_ascending());

        // 3. Match varying channel beams to their common Gaussian beam.
        let matched = vel_cube.convolve_to_common_beam(None).unwrap();
        let Some(&FitsBeam::Single(common)) = matched.beam() else {
            panic!("expected single common beam after matching");
        };

        // 4. Apply Keplerian-style 3D inclusion mask and threshold mask.
        let masked = matched
            .with_included_mask_3d(&disk_mask_3d)
            .unwrap()
            .with_threshold_mask(1e-4);

        // 5. Extract integrated 1D disk spectrum (Jy) and verify line moments.
        let spec = masked
            .extract_spectrum(SpectrumAggregation::IntegratedFlux { distance_pc: None })
            .unwrap();
        assert!(spec.is_masked(0));
        let int_flux_jy_kms = spec.integrated_flux().unwrap().value;
        assert!(int_flux_jy_kms > 0.0);
        assert!(spec.centroid().unwrap().unwrap().value.abs() < 0.05);

        // 6. Compute Moment 0, Moment 1, Moment 2, linewidth_sigma, linewidth_fwhm, peak maps.
        let mom0 = masked.moment0().unwrap();
        let mom1 = masked.moment1().unwrap();
        let mom2 = masked.moment2_variance().unwrap();
        let lw_sig = masked.linewidth_sigma().unwrap();
        let lw_fwhm = masked.linewidth_fwhm().unwrap();
        let peak_i = masked.peak_intensity();
        let peak_v = masked.peak_coordinate();

        assert_eq!(mom0.unit(), "Jy/beam km/s");
        assert_eq!(mom1.unit(), "km/s");
        assert_eq!(mom2.unit(), "(km/s)^2");
        assert_eq!(lw_sig.unit(), "km/s");
        assert_eq!(peak_i.unit(), "Jy/beam");
        assert_eq!(peak_v.unit(), "km/s");
        assert_eq!(mom0.beam(), Some(common));

        // Spatial sum of Moment 0 divided by pixels-per-beam equals 1D integrated flux.
        let pix_area = masked.spatial_wcs().pixel_area(None).unwrap();
        let mom0_sum: f64 = mom0.data().iter().filter(|v| v.is_finite()).sum();
        let mom0_jy_kms = mom0_sum / common.pixels_per_beam(pix_area);
        assert!((mom0_jy_kms - int_flux_jy_kms).abs() / int_flux_jy_kms < 1e-10);

        // Opposite sides of the disk along the major axis have opposite velocities (~ +/- 2.5 km/s).
        let v_east = mom1.data()[[12, 17]];
        let v_west = mom1.data()[[12, 7]];
        assert!(v_east > 1.5 && v_west < -1.5);
        assert!((v_east + v_west).abs() < 0.15);
        assert!(mom1.data()[[17, 12]].abs() < 0.1);

        // Linewidth FWHM = sqrt(8 ln 2) * sigma everywhere finite.
        let sig_val = lw_sig.data()[[12, 17]];
        let fwhm_val = lw_fwhm.data()[[12, 17]];
        assert!(sig_val > 0.5 && sig_val < 1.2);
        assert!((fwhm_val - sig_val * SIGMA_TO_FWHM).abs() < 1e-12);
        assert!((mom2.data()[[12, 17]] - sig_val * sig_val).abs() < 1e-12);

        assert!(peak_i.data()[[12, 17]] > 0.0);
        assert!(peak_v.data()[[12, 17]] > 1.5);
        assert!(mom0.data()[[0, 0]].is_nan());
        assert!(peak_i.data()[[0, 0]].is_nan());

        // 7. Write Moment 0 and Moment 1 to 2D FITS and verify roundtrip of WCS, BUNIT, Beam, and data.
        mom0.write_fits_path(&mom0_path).unwrap();
        mom1.write_fits_path(&mom1_path).unwrap();

        let mom0_rt = Map2D::from_fits_path(&mom0_path).unwrap();
        assert_eq!(mom0_rt.unit(), "Jy/beam km/s");
        assert_eq!(mom0_rt.spatial_wcs(), mom0.spatial_wcs());
        assert!(mom0_rt.beam().unwrap().approx_eq(common, Angle::from_arcsec(1e-9)));
        assert!((mom0_rt.data()[[12, 17]] - mom0.data()[[12, 17]]).abs() < 1e-12);
        assert!(mom0_rt.data()[[0, 0]].is_nan());

        let mom1_rt = Map2D::from_fits_path(&mom1_path).unwrap();
        assert_eq!(mom1_rt.unit(), "km/s");
        assert!((mom1_rt.data()[[12, 17]] - v_east).abs() < 1e-12);

        let _ = fs::remove_file(&cube_path);
        let _ = fs::remove_file(&mom0_path);
        let _ = fs::remove_file(&mom1_path);
    }

    #[test]
    fn map2d_convolves_and_matches_tabulated_psfs_with_masked_pixels() {
        use planetes_ext::types::RMatrix;

        use crate::psf::FourierWindow;
        use crate::psf::{ConvolveOptions, MatchingOptions, Psf};

        let (ny, nx) = (41, 41);
        let scale = Angle::from_mas(12.25);
        let wcs = SpatialWcs::celestial_sin(160.0, -35.0, scale, nx, ny).unwrap();

        let src_psf = Psf::from_beam(
            Beam::circular(Angle::from_mas(45.0)).unwrap(),
            scale,
            Some((31, 31)),
        )
        .unwrap();
        let tgt_psf = Psf::from_beam(
            Beam::circular(Angle::from_mas(90.0)).unwrap(),
            scale,
            Some((31, 31)),
        )
        .unwrap();

        let mut img = RMatrix::zeros((ny, nx));
        img[[20, 28]] = 3.0; // Off-center point source (outside inner working angle).
        img[[20, 20]] = f64::NAN; // Masked coronagraphic center pixel.

        let map = Map2D::new(img, wcs, "MJy/sr", None).unwrap();
        let obs = map
            .convolve_with_psf(&src_psf, None, ConvolveOptions::default())
            .unwrap();
        assert!(obs.data()[[20, 20]].is_nan());
        assert_eq!(obs.unit(), "MJy/sr");

        let matched = obs
            .match_psf(
                &src_psf,
                &tgt_psf,
                None,
                MatchingOptions {
                    window: FourierWindow::SplitCosineBell {
                        alpha: 0.3,
                        beta: 0.35,
                    },
                    wiener: Some(1e-5),
                    normalize: true,
                },
                ConvolveOptions::default(),
            )
            .unwrap();
        assert!(matched.data()[[20, 20]].is_nan());

        let direct_tgt = map
            .convolve_with_psf(&tgt_psf, None, ConvolveOptions::default())
            .unwrap();
        let mut l1 = 0.0;
        for y in 0..ny {
            for x in 0..nx {
                if matched.data()[[y, x]].is_finite() && direct_tgt.data()[[y, x]].is_finite() {
                    l1 += (matched.data()[[y, x]] - direct_tgt.data()[[y, x]]).abs();
                }
            }
        }
        assert!(l1 / 3.0 < 2e-2, "Map2D PSF matching L1 mismatch: {l1}");
    }

    #[test]
    fn cube_write_fits_create_appends_map2d_extensions() {
        use planetes_ext::types::RMatrix;

        let path = temp_fits_path("cube_with_map_ext");
        let wcs = SpatialWcs::physical_au(-10.0, -10.0, 5.0, 5.0).unwrap();
        let freq = RVector::linspace(230.0e9, 230.2e9, 3);
        let axis = SpectralAxis::from_centers(freq, SpectralUnit::Hz).unwrap();
        let cube = SpectralCube::new(
            RTensor::from_elem((3, 5, 5), 1.5),
            axis,
            wcs.clone(),
            FluxUnit::ErgPerSPerCm2PerHzPerSr,
        )
        .unwrap();

        let int_map = Map2D::new(
            RMatrix::from_elem((5, 5), 2.25),
            wcs.clone(),
            "erg s-1 cm-2 sr-1",
            None,
        )
        .unwrap();
        let tau_map = Map2D::new(RMatrix::from_elem((5, 5), 0.75), wcs, "", None).unwrap();

        let mut fptr = cube.write_fits_create(&path).unwrap();
        let primary = fptr.primary_hdu().unwrap();
        primary
            .write_key(&mut fptr, "DIST", (100.0_f64, "[pc]"))
            .unwrap();
        let _ = int_map.write_fits_extension(&mut fptr, "IntMap").unwrap();
        let _ = tau_map.write_fits_extension(&mut fptr, "TauMap").unwrap();
        drop(fptr);

        let rt_cube = SpectralCube::from_fits_path(&path).unwrap();
        assert_eq!(rt_cube.shape(), (3, 5, 5));

        let rt_int = Map2D::from_fits_path_hdu(&path, "IntMap").unwrap();
        assert_eq!(rt_int.unit(), "erg s-1 cm-2 sr-1");
        assert!((rt_int.data()[[2, 3]] - 2.25).abs() < 1e-12);

        let rt_tau = Map2D::from_fits_path_hdu(&path, "TauMap").unwrap();
        assert_eq!(rt_tau.unit(), "");
        assert!((rt_tau.data()[[2, 3]] - 0.75).abs() < 1e-12);

        let _ = fs::remove_file(&path);
    }
}
