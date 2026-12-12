# Elliptical Gaussian beams

Radio and submillimeter interferometric images (such as ALMA cubes and continuum maps) characterize angular resolution with an elliptical two-dimensional Gaussian restoring beam. `spectre::beam` models beam geometry, beam arithmetic, minimum enclosing common beams, discrete convolution kernels, brightness-temperature conversions, and FITS metadata I/O.

## Angles, solid angles, and beam geometry

`Angle` stores plane angles canonically in $\mathrm{rad}$ with lossless constructors and accessors for `rad`, `deg`, `arcmin`, `arcsec`, and `mas`. `SolidAngle` stores solid angles in $\mathrm{sr}$ with conversions to $\mathrm{deg}^{2}$, $\mathrm{arcsec}^{2}$, and $\mathrm{mas}^{2}$.

A `Beam` is defined by its major-axis $\mathrm{FWHM}$ ($\theta_{\mathrm{maj}}$), minor-axis $\mathrm{FWHM}$ ($\theta_{\mathrm{min}} \le \theta_{\mathrm{maj}}$), and position angle $\mathrm{PA}$ measured East of North (counterclockwise from $+y$ toward $-x$ in standard celestial FITS images), normalized modulo $\pi$. Standard deviations relate to $\mathrm{FWHM}$ by $\sigma = \mathrm{FWHM} / \sqrt{8 \ln 2}$, and the beam solid angle is:

$$
\Omega_{\mathrm{beam}} = \frac{\pi}{4 \ln 2}\,\theta_{\mathrm{maj}}\,\theta_{\mathrm{min}} = 2 \pi \sigma_{\mathrm{maj}} \sigma_{\mathrm{min}}.
$$

## Convolution, deconvolution, and common beams

In the sky plane, convolving two elliptical Gaussians adds their $2 \times 2$ covariance matrices $\boldsymbol{\Sigma}_{1} + \boldsymbol{\Sigma}_{2}$ (`Beam::convolve`). Deconvolving a beam `other` from `self` subtracts covariances $\boldsymbol{\Sigma}_{1} - \boldsymbol{\Sigma}_{2}$ (`Beam::deconvolve`), returning `BeamError::UnresolvedDeconvolution` when the difference is not strictly positive definite (or a zero-area pointlike beam via `deconvolve_or_pointlike`).

Multi-channel ALMA cubes often carry slightly different restoring beams in each channel (`BEAMS` binary table). `common_beam(&[Beam])` solves for the minimum-area elliptical Gaussian beam that encloses every input beam so that every channel can be convolved to a uniform spatial resolution (`Beam::common_beam_with` provides the two-beam shorthand).

## Discrete 2D Gaussian kernels

`Beam::as_kernel(pixel_scale, shape)` evaluates a unit-sum 2D Gaussian kernel on a square-pixel `(ny, nx)` image grid (`row = y` increasing North, `col = x` increasing West). When `shape` is `None`, each axis is sized to the smallest odd integer spanning $\pm 4\sigma$ along that image axis. Use `Beam::matching_kernel` to build the discrete deconvolution kernel that transforms one Gaussian beam into a larger target Gaussian beam.

## Surface brightness and brightness temperature

`SurfaceBrightness` stores specific intensity $I_{\nu}$ canonically in $\mathrm{Jy}\,\mathrm{sr}^{-1}$, with constructors and conversions for $\mathrm{MJy}\,\mathrm{sr}^{-1}$, $\mathrm{Jy}\,\mathrm{arcsec}^{-2}$, CGS $\mathrm{erg}\,\mathrm{s}^{-1}\,\mathrm{cm}^{-2}\,\mathrm{Hz}^{-1}\,\mathrm{sr}^{-1}$, $\mathrm{Jy}\,\mathrm{beam}^{-1}$ ($I_{\nu} = S_{\nu} / \Omega_{\mathrm{beam}}$), $\mathrm{Jy}\,\mathrm{pixel}^{-1}$, and host-star contrast ($\Delta\mathrm{mag}$ via `contrast_to_delta_mag` and `delta_mag_to_contrast`).

Conversions between specific intensity and brightness temperature $T_{\mathrm{b}}$ at frequency $\nu$ require an explicit `BrightnessConvention`:

- **`BrightnessConvention::RayleighJeans`:**

$$
T_{\mathrm{b}} = \frac{c^{2}}{2 k_{\mathrm{B}} \nu^{2}}\,I_{\nu}.
$$

- **`BrightnessConvention::Planck`:** full Planck inversion extended antisymmetrically around zero so noisy interferometric pixels with negative flux remain finite:

$$
T_{\mathrm{b}} = \operatorname{sgn}(I_{\nu})\,\frac{h \nu}{k_{\mathrm{B}} \ln\!\left(1 + \frac{2 h \nu^{3}}{c^{2} |I_{\nu}|}\right)}, \qquad 0 \mapsto 0.
$$

Convenience helpers `Beam::jy_per_beam_to_brightness_temperature` and `Beam::brightness_temperature_to_jy_per_beam` convert directly between $\mathrm{Jy}\,\mathrm{beam}^{-1}$ and $\mathrm{K}$.

## FITS beam I/O

`FitsBeam` represents either a single `Beam` (`BMAJ`/`BMIN`/`BPA` header keywords or CASA/AIPS `HISTORY` lines) or a per-channel `Vec<Beam>` from a FITS `BEAMS` binary table. Read headers and tables with `FitsBeam::from_fits_file`, `FitsBeam::from_fits_path`, `Beam::from_fits_hdu`, or `read_fits_beams_hdu`, and write them with `Beam::write_fits_hdu` and `write_fits_beams_table`.
