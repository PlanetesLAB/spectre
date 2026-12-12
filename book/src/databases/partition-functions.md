# Partition functions

Accurate LTE line-strength scaling and column-density inference depend on the molecular partition function $Q(T)$. `spectre` supports both tabulated partition functions from catalog directories and direct level sums from LAMDA files.

## Tabulated partition functions (`PartitionFunction`)

CDMS, JPL, and HITRAN/TIPS publish $Q(T)$ on discrete temperature grids:

- **JPL `catdir.cat`:** $\log_{10} Q(T)$ at $T \in \{300, 225, 150, 75, 37.5, 18.75, 9.375\}\,\mathrm{K}$.
- **CDMS `partition_function.html`:** $\log_{10} Q(T)$ at $T \in \{1000, 500, 300, 225, 150, 75, 37.5, 18.75, 9.375, 5.0, 2.725\}\,\mathrm{K}$, skipping missing `---` entries per species.
- **HITRAN/TIPS `q<id>.txt`:** linear $Q(T)$ at dense $1\,\mathrm{K}$ (or finer) temperature steps.

`PartitionFunction::new` accepts `(temperature_k, q)` samples in any order, validates that every temperature and $Q$ value is finite and strictly positive, sorts them in strictly ascending order of $T$, and rejects duplicate temperatures (`PartitionError::DuplicateTemperature`).

## Log-log interpolation without extrapolation

Calling `PartitionFunction::eval(temperature_k)` evaluates $Q(T)$ by linear interpolation in $(\ln T, \ln Q)$ between the bracketing grid temperatures $T_{0} < T < T_{1}$:

$$
\ln Q(T) = \ln Q_{0} + \frac{\ln T - \ln T_{0}}{\ln T_{1} - \ln T_{0}} \left(\ln Q_{1} - \ln Q_{0}\right).
$$

This interpolation is exact for rigid-rotor power-law scaling $Q(T) \propto T^{d / 2}$ (with $d = 2$ for linear molecules and $d = 3$ for nonlinear asymmetric tops) and reproduces tabulated grid points identically.

`PartitionFunction::eval` refuses to extrapolate outside `temperature_range()`. Temperatures below $T_{\min}$ or above $T_{\max}$ return `PartitionError::OutOfRange` so callers explicitly decide whether to switch to a direct level sum or a physical high-temperature model rather than silently extrapolating past the published domain.

## Direct level sums in LAMDA

When a complete set of rotational levels is available in a LAMDA file, `LamdaData::partition_function(temperature_k)` computes the direct Boltzmann sum over all tabulated levels:

$$
Q(T) = \sum_{i} g_{i} \exp\!\left(-\frac{E_{i}}{k_{\mathrm{B}} T}\right).
$$

Because LAMDA files truncate at a finite upper energy $E_{\max}$, direct sums remain accurate only when $k_{\mathrm{B}} T \ll E_{\max}$ and all populated vibrational or spin-isomer ladders are present in the file.
