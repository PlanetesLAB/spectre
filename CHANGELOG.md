# Changelog

All notable changes to `spectre` are documented in this file.

## [2.1.0] - 2026-12-30

### Added

- **Optional `serde` support (`beam`):** Added standalone `serde` feature (implied by `cli`) and direct `Serialize`/`Deserialize` implementations on `Beam` (`{ major_arcsec, minor_arcsec, pa_deg }`, defaulting `pa_deg` to $0^\circ$, rejecting unknown/duplicate fields, and validating via `Beam::new`).
- **1D `Spectrum` FITS I/O (`spectrum`):** Added `Spectrum::{from_fits_hdu, from_fits_file, from_fits_path, from_fits_path_hdu, write_fits_create, write_fits_path, write_fits_extension}` and matching FITS error variants on `SpectrumError`, sharing spectral WCS and `BUNIT` helpers with `cube`.
- **Open-handle cube & 2D extension FITS I/O (`cube`):** Added `SpectralCube::write_fits_create` and `Map2D::{write_fits_extension, from_fits_hdu, from_fits_path_hdu}`.
- **LAMDA label lookup (`database::lamda`):** Added `LamdaData::{find_level_by_label, find_transition_by_labels}` and `LamdaError::{LevelNotFound, AmbiguousLevel, TransitionNotFound}`.

### Changed

- Pin `planetes-ext` to `v1.17.0`.

## [2.0.1] - 2026-12-18

### Changed

- Pin `planetes-ext` to `v1.15.2` and update yanked `pin-project-lite` (`0.2.17` to `0.2.19`).
- Added `cargo-deny` supply-chain configuration (`deny.toml`), a 28-day Cargo dependency cooldown (`.cargo/config.toml`), weekly scheduled audit workflow, `license = "MIT"`, and `publish = false`.

## [2.0.0] - 2026-12-12

Major release adding tabulated 2D PSFs and regularized Fourier resolution matching, optical/IR 1D spectroscopy extensions, multi-extension IFU cube support, local disk caching in the CLI, full mdBook user documentation, and full published CDMS snapshot verification.

### Breaking Changes

- **`cube::CubeError`:** Added the `CubeError::Psf(PsfError)` variant to the non-`#[non_exhaustive]` `CubeError` enum for tabulated PSF convolution and matching errors on `SpectralCube` and `Map2D`.

### Added

- **Tabulated 2D PSFs and Fourier matching (`psf`, `cube`):**
  - `Psf`, `PsfError`, and `Psf::from_beam` for tabulated empirical/simulated 2D PSFs with peak centering, padding/cropping, effective area, and encircled energy.
  - Multi-extension FITS PSF I/O (`from_fits_hdu`, `from_fits_path_hdu`, `from_fits_path_with_scale`, `write_fits_path`) supporting `PIXELSCL`/`PIXSCALE`, rotated `CD` matrices, and `CDELT`/`CUNIT`.
  - Pure-Rust 2D FFT convolution (`convolve_fft`, `ConvolveOptions`, `BoundaryMode::{ZeroPad, Periodic}`, `NanTreatment::{Interpolate, Fill}`).
  - Regularized Fourier PSF resolution matching (`Psf::matching_kernel`, `FourierWindow::{None, TopHat, Hanning, Tukey, CosineBell, SplitCosineBell}`, `MatchingOptions` with optional Wiener damping $\gamma$, and `Psf::evaluate_matching_quality` returning `MatchingQuality` $W_{-}$ and $D$).
  - Integrated tabulated PSF convolution and matching into `Map2D` (`Map2D::new`, `convolve_with_kernel`, `convolve_with_psf`, `match_psf`) and `SpectralCube` (`convolve_with_psf`, `match_psf`).
- **1D spectroscopy extensions (`spectrum`):**
  - Vacuum-to-air and air-to-vacuum wavelength conversions (`AirRefraction::{Ciddor1996, Morton2000}`, `air_refractive_index`, `vacuum_to_air_wavelength`, `air_to_vacuum_wavelength`, and `to_air_wavelengths`/`to_vacuum_wavelengths` on `SpectralAxis` and `Spectrum`).
  - Velocity reference frame transformations (`SkyCoord`, `Observatory`, `VelocityFrame::{Topocentric, Geocentric, Barycentric, Lsrk}`, `barycentric_to_lsrk_velocity_mps`, `topocentric_to_barycentric_velocity_mps`, `frame_velocity_offset_mps`, `shift_velocity`, and `to_velocity_frame`).
  - Tabulated empirical LSF convolution (`TabulatedLsf`, `LsfAxis::{Additive, VelocityKms}`, `convolve_tabulated_onto`, `smooth_tabulated`).
  - Echelle order blaze correction and weighted order merging (`Spectrum::correct_blaze`, `MergeWeighting::{InverseVariance, Uniform}`, `EchelleMergeOptions`, `merge_echelle_orders`).
- **Optical/IR IFU FITS cube I/O and verification (`cube`, `tests/ifu_cubes.rs`):**
  - Multi-extension HDU loading (`from_fits_hdu`, `from_fits_path_hdu`), `CD`-matrix fallback (`CD1_1`..`CD2_2`, `CD3_3`), air wavelengths (`AWAV`), logarithmic spectral axes (`WAVE-LOG`, `FREQ-LOG`) with FITS round-tripping, and case-sensitive/scaled `BUNIT` parsing (including MUSE `10**(-20)*erg/s/cm**2/Angstrom`).
  - Integration verification suite covering JWST MIRI MRS, JWST NIRSpec IFU, VLT/MUSE, VLT/ERIS, Keck/OSIRIS, Subaru/CHARIS, and case-sensitive `BUNIT` rejection.
- **CLI local disk caching (`cli` feature):**
  - Pure-`std` SHA-256 keyed local disk cache for remote HTTP GET/POST requests with 7-day default TTL, atomic writes, OS-standard cache directory resolution (`$SPECTRE_CACHE_DIR` / `--cache-dir`), and global `--cache-ttl`, `--no-cache`, and `--refresh` flags.
- **CDMS verification (`database::cdms`):**
  - Added verbatim published CDMS $\ce{H2NC}$ (`028528`, `QNFMT = 2357`) seven-quantum-number regression test and verified the parser against the full published CDMS snapshot (1,568 `.cat` files, 8,816,453 lines, 0 rejections, plus 1,389 `partition_function.html` entries).
- **Documentation (`book/src/`):**
  - Populated the mdBook user guide with KaTeX chapters covering installation, spectroscopic databases, partition functions, CLI usage and caching, Gaussian beams, tabulated 2D PSFs, 1D spectra, 3D/IFU cubes, and bibliography.

### Changed

- **Dependencies:** Added unconditional `num-complex = "0.4.6"` and `rustfft = "6.4.1"` for pure-Rust 2D FFT convolution and PSF matching.
- **Module layout:** Moved `src/spectrum.rs` to `src/spectrum/mod.rs`.

## [1.0.1] - 2026-12-11

### Changed

- Pin `planetes-ext` to `v1.15.1`.

## [1.0.0] - 2026-12-08

First stable release of `spectre`, covering spectroscopic database readers, an optional query CLI, elliptical Gaussian beam utilities, 1D spectral analysis, and 3D spectral cube analysis.

### Added

- **Spectroscopic database readers (`database`):**
  - Published CDMS and JPL `.cat` readers (`database::cdms`, `database::jpl`) with malformed-row auditing (`cdms::read_report`), JPL `catdir.cat` and CDMS `partition_function.html` directory readers, and `*dd` upper-degeneracy overflow handling.
  - HITRAN 160-column `.par` line-by-line catalog reader and TIPS partition function reader (`database::hitran`).
  - LIDA ice absorbance and optical-constants two-column text reader (`database::lida`).
  - Tabulated log-log `PartitionFunction` evaluator (`database::PartitionFunction`) and direct level-sum `LamdaData::partition_function(T)`.
  - `LamdaData::level_index(id)` for mapping 1-based LAMDA level identifiers to 0-based indices.
- **Optional CLI (`cli` feature, `spectre` binary):**
  - Query, filter, format (aligned table and TSV), and optionally save datasets from LAMDA, JPL, CDMS, HITRAN, LIDA (including catalog discovery), and Splatalogue, with fuzzy "did you mean" suggestions on lookup errors.
- **Elliptical Gaussian beams (`beam`):**
  - `Angle`, `SolidAngle`, and `Beam` geometry, analytical convolution and deconvolution, 2D minimum-volume enclosing ellipse `common_beam`, oriented 2D Gaussian kernels (`as_kernel`, `matching_kernel`), and FITS `BMAJ`/`BMIN`/`BPA`, CASA/AIPS `HISTORY`, and `BEAMS` table I/O (`FitsBeam`).
  - `SurfaceBrightness`, `BrightnessConvention::{RayleighJeans, Planck}` brightness-temperature conversions (with sign-preserving symmetry for interferometric noise), pixel/beam scaling, and contrast/magnitude conversions (`contrast_to_delta_mag`, `delta_mag_to_contrast`).
- **One-dimensional spectra (`spectrum`):**
  - `SpectralUnit`, `DopplerConvention::{Radio, Optical, Relativistic}`, `SpectralCoord`, `SpectralAxis` (centers, edges, widths, conversions), `FluxUnit`, and `Spectrum` (reordering, slabs, `BVector` masks, $1\sigma$ uncertainties).
  - Flux-conserving resampling (`resample_flux_conserving`) with `ExtrapolationMode::{NanFill, ZeroFill, Truncate}`, Gaussian LSF convolution and smoothing (`GaussianLsf::{ConstantSigma, ConstantFwhm, ConstantR, VariableR}`), and multi-window stitching (`stitch_spectra`).
  - Continuum estimation and subtraction (`BaselineModel::{Median, LinearEndpoints, Polynomial}`), linear continuum replacement (`replace_continuum`), RMS and MAD noise estimators, and line measurements (`integrated_flux`, `integrated_flux_trapezoidal`, `centroid`, `gaussian_sigma_width`, `gaussian_fwhm`, `fwhm`) with analytical first-order error propagation.
- **Three-dimensional spectral cubes (`cube`):**
  - `SpatialAxisUnit::{Deg, Arcsec, Au}`, `SpatialWcs`, and `SpectralCube` in canonical `(n_spec, ny, nx)` `RTensor` layout with 3D and single-Stokes 4D FITS I/O, spatial cutouts, and spectral slabs.
  - Typed ndarray mask composition (`BTensor` 3D inclusion/exclusion masks, `BMatrix` spatial masks, `BVector` channel masks, threshold masks), 1D spectrum extraction (`SpectrumAggregation::{Sum, Mean, IntegratedFlux}`), and 2D Gaussian beam matching (`convolve_to_beam`, `convolve_to_common_beam`, `convolve_raw_with_beam`).
  - Masked moment and peak maps (`Map2D` with 2D FITS I/O, `moment0`, `moment1`, `moment2_variance`, `linewidth_sigma`, `linewidth_fwhm`, `peak_intensity`, `peak_coordinate`).
- **Build feature (`fitsio-src`):** Enabled by default (`default = ["fitsio-src"]`) to build and statically link bundled `cfitsio` from source (use `default-features = false` to link against a system `cfitsio`).

### Changed

- **Normalized `database::lamda` API:** Renamed `LAMDAData` to `LamdaData`, `LAMDAError` to `LamdaError`, and `ColliTransition` to `CollTransition`. Replaced `CollTransition::coll_rates: Vec<CollRate>` with contiguous `rates: Vec<f64>` aligned with `CollSet::temps` (removing `CollRate`).
- **Dependencies:** Pinned `planetes-ext` to `v1.14.0` with `features = ["ndarray"]` and delegated Planck radiance/inversions, log-log interpolation, compensated summation, median/MAD statistics, linear solving, and fuzzy string matching to `planetes-ext`.
