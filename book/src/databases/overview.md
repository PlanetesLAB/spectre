# Overview and shared types

The `spectre::database` module parses five published astronomical spectroscopic formats without rewriting native catalog units or hiding upstream metadata:

- **CDMS** (`spectre::database::cdms`): fixed-width `.cat` line lists and `partition_function.html` tables from the Cologne Database for Molecular Spectroscopy ([Müller et al. 2005](https://scixplorer.org/abs/2005JMoSt.742..215M)).
- **JPL** (`spectre::database::jpl`): fixed-width `.cat` line lists and `catdir.cat` directory tables from the JPL Molecular Spectroscopy Catalog ([Pickett et al. 1998](https://scixplorer.org/abs/1998JQSRT..60..883P)).
- **LAMDA** (`spectre::database::lamda`): energy levels, radiative transitions, and collisional rate tables from the Leiden Atomic and Molecular Database ([Schöier et al. 2005](https://scixplorer.org/abs/2005A&A...432..369S)).
- **HITRAN** (`spectre::database::hitran`): traditional 160-column `.par` line-by-line transitions and TIPS partition-function files ([Gordon et al. 2022](https://scixplorer.org/abs/2022JQSRT.27707949G)).
- **LIDA** (`spectre::database::lida`): two-column laboratory ice absorbance and optical-constant exports from the Leiden Ice Database for Astrochemistry ([Rocha et al. 2022](https://scixplorer.org/abs/2022A&A...668A..63R)).

## Shared physical types

All line-list readers represent level energies with `Energy` and energy levels with `Level`.

`Energy` stores a level energy relative to the catalog's energy zero canonically as spectroscopic wavenumber $E / (h c)$ in $\mathrm{cm}^{-1}$. Conversions to and from temperature units $E / k_{\mathrm{B}}$ in $\mathrm{K}$ use the CODATA second radiation constant $c_{2} = h c / k_{\mathrm{B}}$ from the `codata` crate:

$$
\frac{E}{k_{\mathrm{B}}} = c_{2} \left(\frac{E}{h c}\right).
$$

Use `Energy::from_wavenumber_cm_inv`, `Energy::from_kelvin`, `Energy::as_wavenumber_cm_inv`, and `Energy::as_kelvin` to construct and read values without unit ambiguity. `Level` pairs an `Energy` with a floating-point statistical weight $g$.

## Design conventions

Readers accept any `std::io::BufRead` source and provide matching `*_path` helpers for local files. Errors carry the 1-based source line number and offending field name whenever a fixed-width or tabular record fails validation, and file-path wrappers attach the path context so failures remain actionable in batch pipelines.
