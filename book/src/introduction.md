# `spectre`

`spectre` is the spectroscopic data, beam, PSF, 1D spectrum, and 3D spectral cube library for PlanetesLAB. It provides readers for standard astronomical line lists and ice databases, an optional command-line query tool with local disk caching, and facility-agnostic imaging and spectroscopic utilities spanning submillimeter interferometers (such as ALMA) and optical or infrared integral-field and echelle spectrographs (such as JWST, VLT, Keck, and Subaru).

## Scope

`spectre` is deliberately object-agnostic. It parses published spectroscopic catalogs in their native units, represents telescope resolution through elliptical Gaussian beams or tabulated two-dimensional PSFs, transforms and smooths one-dimensional spectra, and reads, masks, convolves, and collapses three-dimensional FITS spectral cubes. Physical level-population and radiative-transfer solvers live in `tracer`, while protoplanetary-disk geometry and kinematics (deprojection, flaring emitting surfaces, Keplerian masks, and shift-and-stack) belong in `kinema`.

## Module overview

| Module | Contents |
| :--- | :--- |
| `spectre::database` | Shared `Energy`, `Level`, and `PartitionFunction` types plus readers for LAMDA, CDMS, JPL, HITRAN, and LIDA. |
| `spectre::beam` | Elliptical Gaussian `Beam`, `Angle`, `SolidAngle`, `SurfaceBrightness`, `common_beam`, oriented 2D kernels, brightness-temperature conversions, and FITS `BMAJ`/`BMIN`/`BPA`/`BEAMS` I/O. |
| `spectre::psf` | Tabulated 2D `Psf`, multi-extension FITS I/O, 2D FFT convolution (`convolve_fft`), regularized Fourier PSF resolution matching, and quality metrics. |
| `spectre::spectrum` | `SpectralAxis`, `Spectrum`, Doppler conventions, Ciddor/Morton vacuum-to-air refraction, velocity frame transforms, flux-conserving resampling, Gaussian and tabulated LSF smoothing, echelle order merging, continuum fitting, and line measurements. |
| `spectre::cube` | Canonical `(n_spec, ny, nx)` `SpectralCube`, 3D/4D radio and multi-extension optical/IR IFU FITS I/O, typed masks, cutouts, beam and PSF matching, and `Map2D` moments. |
| `spectre::constants` | Shared conversion factors such as $\sqrt{8 \ln 2}$ and $\pi / (4 \ln 2)$. |

## Links

- [API documentation](https://docs.planeteslab.org/spectre/)
- [GitHub repository](https://github.com/PlanetesLAB/spectre/)
