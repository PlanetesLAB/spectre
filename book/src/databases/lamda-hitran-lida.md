# LAMDA, HITRAN, and LIDA

Beyond `SPCAT` line lists, `spectre::database` includes dedicated readers for collisional-radiative datafiles, high-resolution infrared line lists, and solid-state ice spectroscopy.

## LAMDA (`spectre::database::lamda`)

The Leiden Atomic and Molecular Database ([Schöier et al. 2005](https://scixplorer.org/abs/2005A&A...432..369S)) packages energy levels, radiative transitions, and downward collisional rate coefficients into a single text file. `LamdaData::from_reader` and `LamdaData::from_file` parse the full file into:

- `name` and `weight` (molecular mass in $\mathrm{u}$).
- `levels()` (`&[Level]`) and `level_metadata()` (`&[LevelMetadata]`), aligned in file order with 1-based-to-0-based lookup via `level_index(id)`.
- `radset` (`Vec<RadTransition>`), storing Einstein $A_{ul}$ in $\mathrm{s}^{-1}$, rest frequency in $\mathrm{GHz}$ (derived from the level-energy difference if omitted, flagged by `frequency_is_tabulated`), and upper-level energy in $\mathrm{K}$.
- `collsets` (`HashMap<String, CollSet>`), keyed by collision partner name, with tabulated kinetic temperatures `temps` in $\mathrm{K}$ and downward rate coefficients `rates` in $\mathrm{cm}^{3}\,\mathrm{s}^{-1}$.

`LamdaData::partition_function(temperature_k)` evaluates the direct level-sum partition function over all tabulated levels.

## HITRAN (`spectre::database::hitran`)

`spectre::database::hitran` reads the traditional 160-column ASCII `.par` format ([Gordon et al. 2022](https://scixplorer.org/abs/2022JQSRT.27707949G)). Use `hitran::transitions` to stream `Result<Transition, HitranError>` lazily across large line lists without loading an entire file into memory, or `hitran::read` and `hitran::read_path` to collect into a `Vec<Transition>`.

Each `Transition` retains HITRAN's native units:

- `molecule_id` ($1\text{--}99$) and `isotopologue_id` (decoding `0`, `A`, and `B` to $10$, $11$, and $12$).
- `wavenumber_cm_inv` ($\tilde{\nu}$ in $\mathrm{cm}^{-1}$), `line_strength` ($S(296\,\mathrm{K})$ in $\mathrm{cm}^{-1} / (\mathrm{molecule}\,\mathrm{cm}^{-2})$ with terrestrial isotopic weighting), and `einstein_a` ($A_{ul}$ in $\mathrm{s}^{-1}$).
- `gamma_air` and `gamma_self` ($\mathrm{cm}^{-1}\,\mathrm{atm}^{-1}$ at $296\,\mathrm{K}$), `n_air`, and `delta_air` ($\mathrm{cm}^{-1}\,\mathrm{atm}^{-1}$).
- `lower_energy` (`Energy`), statistical weights `upper_weight` and `lower_weight`, verbatim quantum-number strings (`global_upper`, `global_lower`, `local_upper`, `local_lower`), uncertainty and reference indices, and `line_mixing_flag`.

Two-column HITRAN/TIPS total internal partition sum files (`q<id>.txt`) are parsed by `hitran::read_partition_function` and `hitran::read_partition_function_path`.

## LIDA (`spectre::database::lida`)

The Leiden Ice Database for Astrochemistry ([Rocha et al. 2022](https://scixplorer.org/abs/2022A&A...668A..63R)) distributes laboratory ice spectra and optical constants as headerless two-column text exports giving wavenumber in $\mathrm{cm}^{-1}$ and a dimensionless value.

Because the file itself does not declare which physical quantity it contains, `lida::read` and `lida::read_path` require a `Quantity` tag: `Quantity::Absorbance`, `Quantity::RefractiveIndexReal` ($n$), or `Quantity::RefractiveIndexImaginary` ($k$). Blank lines and `#` comments are skipped, sample order and negative baseline-subtracted absorbances are preserved, and every sample is checked for a strictly positive finite wavenumber and finite value.
