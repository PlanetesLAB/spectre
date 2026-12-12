# Resampling, LSF convolution, echelle orders, and measurements

A `Spectrum` pairs a `SpectralAxis`, flux array (`RVector`), `FluxUnit`, optional $1\sigma$ uncertainty vector (`with_uncertainty`), and optional boolean validity mask (`with_mask`, where `true` denotes a valid unmasked channel and non-finite fluxes are automatically treated as masked).

## Flux-conserving resampling and stitching

`Spectrum::resample_flux_conserving(target_axis, extrapolation)` integrates the piecewise-constant input flux density across the exact bin-edge overlap of each target bin ([Carnall 2017](https://scixplorer.org/abs/2017arXiv170505165C)), propagating $1\sigma$ uncertainties in quadrature across fractional overlap weights. Target bins outside the input coverage follow `ExtrapolationMode`: `NanFill` (marked masked), `ZeroFill`, or `Truncate`.

To assemble non-overlapping or partially overlapping spectral windows (such as JWST MIRI MRS sub-bands) into one ascending spectrum without altering bin fluxes, call `stitch_spectra(&[&Spectrum])`. Where windows overlap, the window extending to shorter wavelength owns the overlap, and inter-window gaps are represented as masked `NaN` gap bins so explicit bin edges remain exact.

## Gaussian and tabulated LSF convolution

`spectre` supports both analytical Gaussian and empirical tabulated line-spread functions (LSFs):

- **Gaussian LSF (`convolve_gaussian_onto`, `smooth_gaussian`):** controlled by `GaussianLsf`, which accepts `ConstantSigma(sigma)`, `ConstantFwhm(fwhm)`, `ConstantR(r)` ($R = |x| / \mathrm{FWHM}$), or `VariableR(&|x| ...)` for wavelength-dependent resolving power (such as JWST NIRSpec and MIRI).
- **Tabulated empirical LSF (`TabulatedLsf`, `convolve_tabulated_onto`, `smooth_tabulated`):** constructs a normalized empirical profile either as additive coordinate offsets (`TabulatedLsf::from_offsets`, `LsfAxis::Additive`) or as velocity offsets in $\mathrm{km\,s}^{-1}$ (`TabulatedLsf::from_velocity_kms`, `LsfAxis::VelocityKms`, automatically converted to local wavelength/frequency offsets via $\Delta x / x = \pm \Delta v / c$).

Both Gaussian and tabulated convolutions normalize weights strictly over unmasked input channels and propagate $1\sigma$ uncertainties in quadrature.

## Echelle order blaze correction and merging

High-resolution cross-dispersed echelle spectrographs (such as VLT/CRIRES+, Keck/NIRSPEC, and VLT/UVES) produce overlapping spectral orders modulated by an instrumental blaze function:

1. Call `Spectrum::correct_blaze(&blaze, min_blaze)` on each order to divide both flux and $1\sigma$ uncertainty by the blaze profile, masking low-throughput wings where `blaze <= min_blaze`. Dividing uncertainties by the blaze naturally inflates wing uncertainties.
2. Call `merge_echelle_orders(&orders, &target_axis, options)` with `EchelleMergeOptions` to resample all orders onto `target_axis` using flux-conserving resampling and combine overlapping channels with `MergeWeighting::InverseVariance` ($w_{m} = 1 / \sigma_{m}^{2}$) or `MergeWeighting::Uniform`. Enabling `match_overlap_scales` aligns residual order-to-order flux scale offsets using the median flux ratio over positive-flux overlapping channels prior to merging.

## Continuum estimation, noise, and line measurements

- **Continuum baselines:** `estimate_continuum`, `subtract_continuum`, and `replace_continuum` fit `BaselineModel::Median`, `BaselineModel::LinearEndpoints`, or weighted least-squares `BaselineModel::Polynomial(degree)` over optional line-free windows.
- **Noise:** `estimate_rms` and robust `estimate_mad_std` ($1.4826 \times \mathrm{MAD}$) evaluate channel scatter over the full spectrum or selected line-free windows.
- **Line measurements:** `integrated_flux` (bin-width Riemann sum), `integrated_flux_trapezoidal`, `centroid`, `gaussian_sigma_width`, and `gaussian_fwhm` return a `Measurement { value, uncertainty }` with first-order analytical error propagation whenever input uncertainties are present. `fwhm` measures the non-parametric full width at half maximum directly from half-maximum crossings around the line peak.
