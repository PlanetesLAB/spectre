# Spectral axes, refraction, and velocity frames

`spectre::spectrum` represents one-dimensional astronomical spectra with explicit spectral coordinates, flux units, optional $1\sigma$ uncertainties, and boolean validity masks.

## Spectral units and `SpectralAxis`

`SpectralUnit` spans frequency (`Hz`, `KHz`, `MHz`, `GHz`), vacuum wavelength (`Meter`, `Millimeter`, `Micrometer`, `Nanometer`, `Angstrom`), vacuum wavenumber (`InvCm`), and line-of-sight velocity (`MetersPerSecond`, `KilometersPerSecond`). A `SpectralAxis` stores strictly monotonic, finite channel centers and optionally exact channel bin edges (`from_centers` or `from_edges`), along with optional rest-coordinate and Doppler metadata attached via `with_rest(rest, convention)`.

Calling `SpectralAxis::to_unit` (or `Spectrum::with_spectral_unit`) converts seamlessly between frequency, wavelength, wavenumber, and velocity using the CODATA speed of light $c$. Channel bin edges are preserved and transformed analytically whenever present.

## Doppler conventions

Conversions between observed frequency $\nu$ (or wavelength $\lambda = c / \nu$) and line-of-sight velocity $v$ relative to a rest frequency $\nu_{0}$ (rest wavelength $\lambda_{0}$) require an explicit `DopplerConvention`:

| Convention | Forward $v(\nu)$ | Inverse $\nu(v)$ |
| :--- | :--- | :--- |
| `Radio` | $v = c\,\frac{\nu_{0} - \nu}{\nu_{0}}$ | $\nu = \nu_{0}\left(1 - \frac{v}{c}\right)$ |
| `Optical` | $v = c\,\frac{\nu_{0} - \nu}{\nu} = c\,\frac{\lambda - \lambda_{0}}{\lambda_{0}}$ | $\nu = \frac{\nu_{0}}{1 + v / c}$ |
| `Relativistic` | $v = c\,\frac{\nu_{0}^{2} - \nu^{2}}{\nu_{0}^{2} + \nu^{2}}$ | $\nu = \nu_{0}\sqrt{\frac{1 - v / c}{1 + v / c}}$ |

## Vacuum-to-air wavelength refraction

Ground-based optical and near-infrared spectrographs frequently publish wavelengths in standard dry air rather than vacuum. `spectre::spectrum` provides two standard dry-air dispersion models via `AirRefraction` for wavelengths $\lambda \ge 0.2\,\mu\mathrm{m}$ ($2000\,\mathrm{\AA}$):

- **`AirRefraction::Ciddor1996`** ([Ciddor 1996](https://scixplorer.org/abs/1996ApOpt..35.1566C); $15\,{}^{\circ}\mathrm{C}$, $101.325\,\mathrm{kPa}$, $450\,\mathrm{ppm}$ $\ce{CO2}$):

$$
n(\lambda_{\mathrm{vac}}) - 1 = \frac{0.05792105}{238.0185 - \sigma^{2}} + \frac{0.00167917}{57.362 - \sigma^{2}}, \qquad \sigma = \frac{1}{\lambda_{\mathrm{vac}}\,[\mu\mathrm{m}]}.
$$

- **`AirRefraction::Morton2000`** ([Morton 2000](https://scixplorer.org/abs/2000ApJS..130..403M), Eq. 8; IAU standard):

$$
n(\lambda_{\mathrm{vac}}) - 1 = 0.0000834254 + \frac{0.02406147}{130 - s^{2}} + \frac{0.00015998}{38.9 - s^{2}}, \qquad s = \frac{1}{\lambda_{\mathrm{vac}}\,[\mu\mathrm{m}]}.
$$

Forward conversion evaluates $\lambda_{\mathrm{air}} = \lambda_{\mathrm{vac}} / n(\lambda_{\mathrm{vac}})$ (`vacuum_to_air_wavelength`), and inverse conversion solves $\lambda_{\mathrm{vac}} = n(\lambda_{\mathrm{vac}})\,\lambda_{\mathrm{air}}$ by fixed-point iteration to machine precision (`air_to_vacuum_wavelength`). Both are exposed directly on `SpectralAxis` and `Spectrum` via `to_air_wavelengths` and `to_vacuum_wavelengths`.

## Velocity reference frames

`VelocityFrame` supports transformations among `Topocentric`, `Geocentric`, `Barycentric`, and `Lsrk` (kinematic Local Standard of Rest):

- `barycentric_to_lsrk_velocity_mps(target)` projects the IAU J2000 solar motion vector ($20.0\,\mathrm{km\,s}^{-1}$ toward $\alpha_{1900} = 18^{\mathrm{h}}$, $\delta_{1900} = +30^{\circ}$ precessed to ICRS J2000) onto the target unit vector `SkyCoord::unit_vector()`.
- `topocentric_to_barycentric_velocity_mps(target, mjd_utc, observatory)` evaluates an analytical ephemeris-free model combining Earth's Keplerian heliocentric motion in the fixed J2000 ecliptic, Earth-Moon barycenter reflex motion, Jupiter and Saturn solar reflex motion, and WGS84 diurnal rotation (`Observatory`), achieving $\sim 5\text{--}10\,\mathrm{m\,s}^{-1}$ accuracy without external ephemeris files.
- `frame_velocity_offset_mps` computes the exact signed offset $\Delta v = v_{\mathrm{to}} - v_{\mathrm{from}}$ between any two frames.

Calling `Spectrum::shift_velocity(delta_v_mps)` or `Spectrum::to_velocity_frame(...)` shifts velocity axes directly and applies the exact special-relativistic Doppler factor $\sqrt{(1 + \beta) / (1 - \beta)}$ (with $\beta = \Delta v / c$) to frequency, wavelength, and wavenumber axes.
