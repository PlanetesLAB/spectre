# CDMS and JPL catalogs

Both the Cologne Database for Molecular Spectroscopy ([Müller et al. 2005](https://scixplorer.org/abs/2005JMoSt.742..215M)) and the JPL Molecular Spectroscopy Catalog ([Pickett et al. 1998](https://scixplorer.org/abs/1998JQSRT..60..883P)) distribute transitions in the fixed-width `SPCAT` `.cat` card format. `spectre` parses both through a shared fixed-column parser exposed under `spectre::database::cdms` and `spectre::database::jpl`.

## Fixed-width record layout

Each `.cat` record packs adjacent numeric fields without guaranteed separating whitespace, so the parser slices strictly by fixed column spans rather than splitting on whitespace. Every parsed transition produces a `CatalogLine`:

| Field | Rust type | Meaning |
| :--- | :--- | :--- |
| `frequency` | `f64` | Rest frequency or vacuum wavenumber in `frequency_unit`. |
| `frequency_uncertainty` | `f64` | Estimated or experimental uncertainty in `frequency_unit`. |
| `frequency_unit` | `FrequencyUnit` | `Megahertz` (JPL and CDMS `c*.cat`) or `WavenumberCmInv` (CDMS `w*.cat`). |
| `lgint` | `f64` | Raw `LGINT` column, usually $\log_{10} I(300\,\mathrm{K})$ in $\mathrm{nm}^{2}\,\mathrm{MHz}$. |
| `degrees_of_freedom` | `u8` | Rotational degrees of freedom `DR`. |
| `lower_energy` | `Energy` | Lower-state energy $E_{\mathrm{low}} / (h c)$ in $\mathrm{cm}^{-1}$. |
| `upper_degeneracy` | `Option<u16>` | Upper-state statistical weight `GUP`, or `None` on overflow markers. |
| `signed_tag` | `i32` | Signed species tag. A negative tag marks an experimental laboratory frequency. |
| `quantum_number_format` | `u16` | `QNFMT` code describing the quantum-number packing. |
| `quantum_numbers` | `String` | Verbatim quantum-number tail, including padding and extended 7-quantum-number records. |

Because CDMS `.cat` files do not embed whether a file is tabulated in $\mathrm{MHz}$ (`c*.cat`) or $\mathrm{cm}^{-1}$ (`w*.cat`), `cdms::read` and `cdms::read_path` require an explicit `FrequencyUnit`. Call `CatalogLine::frequency_mhz` to convert either representation to $\mathrm{MHz}$ using $c$ in CGS units, and `CatalogLine::species_tag` to read the unsigned species tag independent of the experimental-frequency sign flag.

## Overflow markers and extended quantum numbers

Published JPL and CDMS files exhibit two important format extensions beyond the minimal 80-column card specification:

1. **Degeneracy overflow (`GUP`):** Values above $999$ are encoded using either standard alphanumeric base-36 leading letters or JPL's `*dd` overflow notation. When a published catalog contains an overflow marker that cannot be represented as a plain integer degeneracy, `upper_degeneracy` is stored as `None` rather than silently corrupting the weight or rejecting an otherwise valid transition.
2. **Extended quantum numbers:** Modern CDMS entries (such as $\ce{H2NC}$, tag `028528`, `QNFMT = 2357`) and wavenumber catalogs (`w*.cat`) carry up to seven quantum numbers per state past column 80. `spectre` preserves the full tail verbatim in `quantum_numbers`.

## Strict vs. audit reading

`jpl::read` and `cdms::read` fail immediately on the first malformed record, returning `CatalogError::Field { line, field, value }` with the original 1-based line number.

Some published CDMS files contain isolated upstream formatting defects. For batch ingestion or inspection, `cdms::read_report` parses every valid record into `CatalogReport::lines` and collects each malformed row into `CatalogReport::rejected` without guessing missing fields or silently dropping lines. I/O failures still propagate as `Err`.

## Directory and partition-function tables

Use `jpl::read_directory` (or `read_directory_path`) to parse JPL `catdir.cat` files, and `cdms::read_partition_functions` (or `read_partition_functions_path`) to parse CDMS `partition_function.html` tables. Both return `Vec<CatalogEntry>` containing the positive species tag, species name, published transition count, and a validated `PartitionFunction`.
