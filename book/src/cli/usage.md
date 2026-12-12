# Querying and caching

When compiled with `--features cli`, `spectre` provides a command-line interface under `spectre query <source>` for fetching, filtering, formatting, and saving spectroscopic datasets from remote catalogs or local files.

## Supported sources

Every source subcommand accepts either a remote identifier or an existing local file path. Local files take precedence when a path matches on disk, and prefixing `./` forces local resolution.

| Subcommand | Remote lookup | Key filters and options |
| :--- | :--- | :--- |
| `cdms` | Species tag (up to 6 digits, e.g., `28503`) | `--unit mhz\|cm-1`, `--min`, `--max` ($\mathrm{MHz}$), `--audit` |
| `jpl` | Species tag (up to 6 digits, e.g., `28001`) | `--min`, `--max` ($\mathrm{MHz}$) |
| `lamda` | Dataset name (e.g., `co`, `13co`, `hco+`) or HTTPS URL | `--min`, `--max` ($\mathrm{GHz}$), `--partners`, `--save` |
| `hitran` | Global isotopologue ID, `MOL:ISO`, or formula (e.g., `CO`, `H2O`) | `--min`, `--max` ($\mathrm{cm}^{-1}$), `--molecule`, `--isotopologue`, `--min-intensity`, `--save` |
| `lida` | Quantity (`absorbance`, `n`, `k`) plus filename or URL | `--catalog`, `--analogue`, `--temp`, `--min-temp`, `--max-temp`, `--min`, `--max` ($\mathrm{cm}^{-1}$), `--save` |
| `splatalogue` | Rest-frequency window `--min` / `--max` | `--unit ghz\|mhz`, `--species`, `--linelist`, `--known-only`, `--limit` |

Examples:

```sh
# Query CO transitions in CDMS between 115 and 350 GHz (bounds in MHz)
spectre query cdms 28503 --min 115000 --max 350000

# Inspect collision partners in LAMDA HCO+ and save the raw datafile
spectre query lamda hco+ --partners --save hco+.dat

# Discover water ice absorbance spectra near 15 K in LIDA
spectre query lida absorbance --analogue H2O --temp 15

# Emit tab-separated values for downstream scripts
spectre query jpl 28001 --min 110000 --max 360000 --format tsv
```

When a remote tag, LAMDA dataset name, HITRAN formula, or LIDA analogue is not found, `spectre` fetches the upstream catalog index and prints fuzzy "did you mean" suggestions.

## Output formats

Two global output formats are controlled by `--format`:

- `table` (default): human-readable aligned columns with explicit unit headers and source provenance.
- `tsv`: tab-separated values with units and a provenance header line for machine consumption.

For CDMS files that contain isolated upstream formatting defects, pass `--audit` to invoke `cdms::read_report`, printing valid lines to stdout and line-numbered diagnostics to stderr.

## Local disk caching

All remote HTTP GET and POST responses (including catalog index downloads and Splatalogue queries) pass through a local disk cache keyed by a pure-`std` SHA-256 hash of the HTTP method, normalized URL, and request body. Entries are written atomically via temporary files and renamed into place so interrupted downloads never corrupt cached data.

Global flags under `spectre query`:

| Flag | Default | Behavior |
| :--- | :--- | :--- |
| `--cache-ttl <seconds>` | `604800` ($7\,\mathrm{days}$) | Maximum age of cached entries before re-fetching. Setting `0` disables caching. |
| `--cache-dir <path>` | OS cache directory | Overrides the cache directory (also configurable via `$SPECTRE_CACHE_DIR`). |
| `--no-cache` | Off | Disables both reading from and writing to the cache (conflicts with `--refresh`). |
| `--refresh` | Off | Bypasses cached entries on read and updates the cache with fresh responses. |

When `--cache-dir` and `$SPECTRE_CACHE_DIR` are unset, `spectre` uses `$HOME/Library/Caches/spectre` on macOS, `$XDG_CACHE_HOME/spectre` (or `$HOME/.cache/spectre`) on Linux, and `%LOCALAPPDATA%\spectre\cache` on Windows.
