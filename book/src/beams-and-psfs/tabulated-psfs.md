# Tabulated 2D PSFs and resolution matching

Optical, near-infrared, and mid-infrared instruments (such as JWST NIRCam/MIRI, VLT/SPHERE, Keck/NIRC2, and Subaru/SCExAO) have diffracted, segmented-aperture, or adaptive-optics point-spread functions with Airy rings, diffraction spikes, and non-Gaussian halos that cannot be represented by an elliptical Gaussian. `spectre::psf` models tabulated two-dimensional PSFs, performs pure-Rust 2D FFT convolution, and builds regularized Fourier PSF-matching kernels.

## Tabulated PSF representation and FITS I/O

`Psf` wraps a finite `(ny, nx)` image array (`RMatrix`) and its square angular pixel scale (`Angle`), with the PSF reference center at `(ny / 2, nx / 2)`. Construction via `Psf::new` preserves the raw flux normalization so finite-aperture simulated PSFs retain their aperture energy fraction. Call `Psf::normalized` to rescale to unit sum, `Psf::center_on_peak` to recenter on the peak pixel, `Psf::pad_to` and `Psf::crop_to` to align array dimensions, `Psf::effective_area` to compute the noise-equivalent solid angle $\Omega_{\mathrm{eff}} = \Omega_{\mathrm{pix}} (\sum P)^{2} / \sum P^{2}$, and `Psf::encircled_energy(radius)` to measure the fraction of total flux inside an angular radius. An analytical Gaussian `Beam` can be sampled onto a `Psf` via `Psf::from_beam`.

`Psf::from_fits_path`, `Psf::from_fits_path_hdu`, and `Psf::from_fits_hdu` read single- or multi-extension FITS PSFs (by HDU index or extension name such as `"OVERDIST"` or `"SCI"`), inferring the square pixel scale from `PIXELSCL` or `PIXSCALE` (in $\mathrm{arcsec}\,\mathrm{pixel}^{-1}$), rotated `CD` matrices ($\sqrt{\mathrm{CD}_{1,1}^{2} + \mathrm{CD}_{2,1}^{2}}$), or `CDELT1`/`CDELT2` with `CUNIT1`/`CUNIT2`. Use `from_fits_path_with_scale` when a FITS header omits pixel-scale metadata.

## 2D FFT convolution (`convolve_fft`)

`convolve_fft(image, kernel, options)` (and `Psf::convolve`) performs 2D FFT convolution backed by `rustfft` with explicit `ConvolveOptions`:

- `boundary`: `BoundaryMode::ZeroPad` (linear convolution padded to avoid circular wrap-around) or `BoundaryMode::Periodic` (circular convolution).
- `nan_treatment`: `NanTreatment::Interpolate` (normalizes valid-pixel weights by convolving the finite-pixel mask, replacing isolated `NaN`s without biasing neighboring flux) or `NanTreatment::Fill(value)` (replaces non-finite pixels with a constant before convolution).
- `preserve_nan`: restores `NaN` at pixels that were originally `NaN`.
- `normalize_kernel`: rescales the kernel to unit sum prior to convolution.

## Regularized Fourier PSF matching

To match multi-wavelength images from a higher-resolution source PSF $P_{\mathrm{source}}$ to a broader target PSF $P_{\mathrm{target}}$ on a common pixel grid, `Psf::matching_kernel(&target, options)` solves the regularized Fourier-domain transfer relation ([Gordon et al. 2008](https://scixplorer.org/abs/2008ApJ...682..336G); [Aniano et al. 2011](https://scixplorer.org/abs/2011PASP..123.1218A)):

$$
H(\mathbf{k}) = W(\mathbf{k})\,\frac{\mathcal{F}(P_{\mathrm{target}})\,\mathcal{F}(P_{\mathrm{source}})^{*}}{\left|\mathcal{F}(P_{\mathrm{source}})\right|^{2} + \lambda}, \qquad \lambda = \gamma \max_{\mathbf{k}} \left|\mathcal{F}(P_{\mathrm{source}})\right|^{2}.
$$

Here $W(\mathbf{k})$ is a radially symmetric low-pass `FourierWindow` evaluated against normalized spatial frequency $r \in [0, 1]$ ($r = 0$ at DC, $r = 1$ at Nyquist along each axis), and $\gamma \ge 0$ is the optional dimensionless Wiener/Tikhonov damping parameter (`MatchingOptions::wiener`, default `Some(1e-4)`). Available windows are:

| `FourierWindow` variant | Behavior |
| :--- | :--- |
| `None` | $W(r) = 1$ everywhere. |
| `TopHat { beta }` | $W(r) = 1$ for $r \le \beta$, $0$ for $r > \beta$. |
| `Hanning` | $W(r) = \frac{1}{2}[1 + \cos(\pi r)]$ for $r \le 1$, $0$ for $r > 1$. |
| `Tukey { alpha }` | Flat top for $r \le 1 - \alpha$, cosine roll-off of width $\alpha$ to $0$ at $r = 1$. |
| `CosineBell { alpha }` | Cosine taper from $1$ at $r = 0$ to $0$ at $r = \alpha$. |
| `SplitCosineBell { alpha, beta }` | Flat plateau for $r \le \beta$, followed by a cosine taper of width $\alpha$ dropping to $0$ at $r = \beta + \alpha$. |

Both PSFs are normalized to unit sum before computing their optical transfer functions, and `MatchingOptions::normalize` (default `true`) rescales the resulting spatial kernel $K = \operatorname{Re}\mathcal{F}^{-1}(H)$ to unit sum.

## Kernel quality diagnostics

`Psf::evaluate_matching_quality(&target, &kernel)` computes the two standard diagnostics defined by [Aniano et al. (2011)](https://scixplorer.org/abs/2011PASP..123.1218A) in `MatchingQuality`:

- `negative_weight`: total negative-lobe weight $W_{-} = \sum_{K_{y,x} < 0} |K_{y,x}|$, measuring deconvolution ringing and noise amplification.
- `residual`: total $L_{1}$ convolution error $D = \sum_{y,x} |(P_{\mathrm{source}}^{\mathrm{norm}} * K)_{y,x} - P_{\mathrm{target}}^{\mathrm{norm}}{}_{y,x}|$.

Tuning `FourierWindow` and `wiener` trades $W_{-}$ against $D$ for the target signal-to-noise ratio of an observation.
