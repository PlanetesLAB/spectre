# Changelog

All notable changes to `spectre` are documented in this file.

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
