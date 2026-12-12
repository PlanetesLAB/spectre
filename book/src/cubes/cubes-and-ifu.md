# Spectral cubes, IFU FITS I/O, and moment maps

`spectre::cube` stores three-dimensional position-position-velocity or position-position-wavelength datacubes in a canonical `(n_spec, ny, nx)` `RTensor` layout and handles both radio interferometric cubes (ALMA) and optical/infrared integral-field unit (IFU) cubes (JWST MIRI MRS and NIRSpec IFU, VLT/MUSE and ERIS, Keck/OSIRIS, Subaru/CHARIS).

## Spatial WCS and FITS cube I/O

`SpatialWcs` describes linear two-dimensional spatial headers with `SpatialAxisUnit::{Deg, Arcsec, Au}` and constructors `SpatialWcs::celestial_sin` (standard sky coordinates with $\mathrm{CDELT1} < 0$, $\mathrm{CDELT2} > 0$) and `SpatialWcs::physical_au` (synthetic model grids convertible to celestial sky coordinates at a distance via `to_celestial_sin`).

`SpectralCube::from_fits_path`, `from_fits_file`, `from_fits_hdu`, and `from_fits_path_hdu` read FITS cubes with the following capabilities:

- **Multi-extension IFU support:** `from_fits_path_hdu(path, "SCI")` or `from_fits_path_hdu(path, "DATA")` loads science cubes stored in non-primary extensions alongside 3D and single-Stokes 4D (`NAXIS4 == 1`) primary cubes.
- **Linear and `CD`-matrix WCS:** parses `CDELT1`/`CDELT2`/`CDELT3` or falls back to `CD1_1`..`CD2_2` and `CD3_3` headers.
- **Spectral axes:** supports frequency, velocity (radio, optical, relativistic), vacuum wavelength (`WAVE`), air wavelength (`AWAV`), and logarithmic FITS Paper III axes (`WAVE-LOG`, `FREQ-LOG`; [Greisen et al. 2006](https://scixplorer.org/abs/2006A&A...446..747G), Eq. 5):

$$
x_{k} = \mathrm{CRVAL3}\,\exp\!\left(\frac{\mathrm{CDELT3}}{\mathrm{CRVAL3}}\,(k + 1 - \mathrm{CRPIX3})\right).
$$

- **Case-sensitive and scaled `BUNIT`:** distinguishes `MJy/sr` from `mJy/beam`, parses scaled flux-density units such as MUSE's `10**(-20)*erg/s/cm**2/Angstrom`, and applies the numeric scale factor directly to the cube data.
- **Beam metadata:** loads either header `BMAJ`/`BMIN`/`BPA` beams or per-channel `BEAMS` binary tables.

`SpectralCube::write_fits_path` writes a 3D double-precision FITS cube with full spatial and spectral WCS (including `-LOG` round-tripping), `BUNIT`, `NaN`-blanked masked voxels, and beam metadata.

## Cutouts, masking, and spectrum extraction

`SpectralCube` provides immutable, composable slicing and masking methods:

- `spatial_cutout(y_range, x_range)` and `spectral_slab(low, high)` slice the cube while updating `SpatialWcs`, `SpectralAxis`, and any per-channel `BEAMS` table.
- `with_included_mask_3d`, `with_excluded_mask_3d`, `with_spatial_mask`, `with_channel_mask`, and `with_threshold_mask` compose 3D (`BTensor`), 2D (`BMatrix`), and 1D (`BVector`) masks with logical AND semantics.
- `extract_spectrum(aggregation)` collapses unmasked spatial pixels in each channel into a 1D `Spectrum` using `SpectrumAggregation::{Sum, Mean, IntegratedFlux}` (where `IntegratedFlux` converts $\mathrm{Jy}\,\mathrm{beam}^{-1}$ or surface brightness to spatially integrated $\mathrm{Jy}$).

## Spatial resolution matching on cubes and 2D maps

For Gaussian-beam cubes, `convolve_to_beam`, `convolve_to_common_beam`, and `convolve_raw_with_beam` convolve each channel to a uniform elliptical Gaussian beam and rescale $\mathrm{Jy}\,\mathrm{beam}^{-1}$ fluxes by the beam-area ratio $\Omega_{\mathrm{target}} / \Omega_{\mathrm{source}}$ to conserve integrated flux.

For non-Gaussian optical/infrared cubes and 2D maps, `SpectralCube::convolve_with_psf`, `SpectralCube::match_psf`, `Map2D::convolve_with_psf`, `Map2D::convolve_with_kernel`, and `Map2D::match_psf` apply tabulated `Psf` convolution and regularized Fourier PSF matching directly to every channel or image plane using `convolve_fft`.

## Moment and peak maps (`Map2D`)

`SpectralCube` computes masked 2D collapse products returned as `Map2D` (with FITS read/write support via `Map2D::from_fits_path` and `Map2D::write_fits_path`):

- `moment0`: integrated intensity $M_{0} = \sum_{k} I_{k}\,\Delta x_{k}$.
- `moment1`: intensity-weighted coordinate $M_{1} = \sum_{k} I_{k} x_{k} \Delta x_{k} / M_{0}$.
- `moment2_variance`, `linewidth_sigma`, and `linewidth_fwhm`: intensity-weighted second moment $\sigma_{v}^{2} = \sum_{k} I_{k} (x_{k} - M_{1})^{2} \Delta x_{k} / M_{0}$, velocity dispersion $\sigma_{v}$, and $\mathrm{FWHM} = \sqrt{8 \ln 2}\,\sigma_{v}$.
- `peak_intensity` and `peak_coordinate`: maximum unmasked intensity per spaxel and the spectral coordinate at which it occurs.
