use std::error::Error;
use std::ffi::OsString;
use std::ops::RangeInclusive;
use std::path::PathBuf;

use clap::{Args, Parser, Subcommand, ValueEnum};

use spectre::database::cdms::FrequencyUnit;
use spectre::database::lida::Quantity;

use crate::cache::DEFAULT_CACHE_TTL_SECS;

#[derive(Debug, Parser)]
#[command(name = "spectre", version, about = "Query spectroscopic databases")]
pub struct Cli {
    #[command(subcommand)]
    pub command: Command,
}

#[derive(Debug, Subcommand)]
pub enum Command {
    /// Query a spectroscopic database or local catalog file.
    Query(QueryArgs),
}

#[derive(Debug, Args)]
pub struct QueryArgs {
    /// Output format.
    #[arg(long, value_enum, default_value_t = OutputFormat::Table, global = true)]
    pub format: OutputFormat,

    /// Disable reading from and writing to the local disk cache.
    #[arg(long = "no-cache", conflicts_with = "refresh", global = true)]
    pub no_cache: bool,

    /// Bypass cached entries on read and overwrite the cache with fresh remote responses.
    #[arg(long, conflicts_with = "no_cache", global = true)]
    pub refresh: bool,

    /// Cache entry time-to-live in seconds (default 7 days; 0 disables caching).
    #[arg(long = "cache-ttl", default_value_t = DEFAULT_CACHE_TTL_SECS, global = true)]
    pub cache_ttl: u64,

    /// Override the local disk cache directory.
    #[arg(long = "cache-dir", global = true)]
    pub cache_dir: Option<PathBuf>,

    #[command(subcommand)]
    pub source: SourceCommand,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, ValueEnum)]
pub enum OutputFormat {
    /// Human-readable aligned columns with units and source provenance.
    Table,
    /// Tab-separated values with units and a source provenance header.
    Tsv,
}

#[derive(Debug, Subcommand)]
pub enum SourceCommand {
    /// Query a CDMS `.cat` catalog by species tag or local file.
    Cdms(CdmsArgs),
    /// Query HITRAN line-by-line transitions by isotopologue/formula or local `.par` file.
    Hitran(HitranArgs),
    /// Query a JPL `.cat` catalog by species tag or local file.
    Jpl(JplArgs),
    /// Query a LAMDA molecular data file by dataset name or local path.
    Lamda(LamdaArgs),
    /// Query a LIDA ice spectrum or optical-constants export.
    Lida(LidaArgs),
    /// Query Splatalogue by rest-frequency range and optional species or line-list filters.
    Splatalogue(SplatalogueArgs),
}

#[derive(Debug, Args)]
pub struct SplatalogueArgs {
    /// Minimum rest frequency (in `--unit`, default GHz).
    #[arg(long)]
    pub min: f64,

    /// Maximum rest frequency (in `--unit`, default GHz).
    #[arg(long)]
    pub max: f64,

    /// Frequency unit for `--min` and `--max`.
    #[arg(long, value_enum, default_value_t = SplatalogueUnit::Ghz)]
    pub unit: SplatalogueUnit,

    /// Filter by species formula, chemical name, or comma-separated Splatalogue species IDs.
    #[arg(long)]
    pub species: Option<String>,

    /// Restrict to specific originating line lists (e.g. `cdms`, `jpl`, `lovas`, `slaim`).
    #[arg(long, value_delimiter = ',')]
    pub linelist: Vec<String>,

    /// Exclude potential, probable, and atmospheric-only species.
    #[arg(long = "known-only")]
    pub known_only: bool,

    /// Maximum number of lines to request.
    #[arg(long, default_value_t = 250)]
    pub limit: usize,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, ValueEnum)]
pub enum SplatalogueUnit {
    Ghz,
    Mhz,
}

impl SplatalogueUnit {
    pub const fn as_api_str(self) -> &'static str {
        match self {
            Self::Ghz => "GHz",
            Self::Mhz => "MHz",
        }
    }
}

#[derive(Debug, Args)]
pub struct HitranArgs {
    /// Global isotopologue ID (e.g. `1` or `1,2`), `MOL:ISO` pair (e.g. `5:1`),
    /// molecule/isotopologue formula (e.g. `CO`, `H2O`), or local `.par` file path.
    /// Existing local files take precedence; use `./NAME` to require a local file.
    pub source: OsString,

    /// Minimum vacuum wavenumber in cm^-1 (required for remote queries).
    #[arg(long)]
    pub min: Option<f64>,

    /// Maximum vacuum wavenumber in cm^-1 (required for remote queries).
    #[arg(long)]
    pub max: Option<f64>,

    /// Filter output rows by HITRAN molecule ID (1..=99).
    #[arg(long)]
    pub molecule: Option<u8>,

    /// Filter output rows by local isotopologue number within the molecule (1..=12).
    #[arg(long)]
    pub isotopologue: Option<u8>,

    /// Minimum line strength S(296 K) in cm^-1 / (molecule cm^-2).
    #[arg(long = "min-intensity")]
    pub min_intensity: Option<f64>,

    /// Save the downloaded HITRAN `.par` file to this path.
    #[arg(long)]
    pub save: Option<PathBuf>,
}

#[derive(Debug, Args)]
pub struct JplArgs {
    /// JPL species tag (up to 6 digits, e.g. `28001`) or local `.cat` file path.
    /// Existing local files take precedence; use `./TAG` to require a local file.
    pub source: OsString,

    /// Minimum rest frequency in MHz.
    #[arg(long)]
    pub min: Option<f64>,

    /// Maximum rest frequency in MHz.
    #[arg(long)]
    pub max: Option<f64>,
}

#[derive(Debug, Args)]
pub struct CdmsArgs {
    /// CDMS species tag (up to 6 digits, e.g. `28503`) or local `.cat` file path.
    /// Existing local files take precedence; use `./TAG` to require a local file.
    pub source: OsString,

    /// Frequency unit of the CDMS catalog (`mhz` for `c*.cat`, `cm-1` for `w*.cat`).
    #[arg(long, value_enum, default_value_t = CatFrequencyUnit::Mhz)]
    pub unit: CatFrequencyUnit,

    /// Minimum rest frequency in MHz.
    #[arg(long)]
    pub min: Option<f64>,

    /// Maximum rest frequency in MHz.
    #[arg(long)]
    pub max: Option<f64>,

    /// Recover valid records from malformed catalogs and report rejected rows on stderr.
    #[arg(long)]
    pub audit: bool,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, ValueEnum)]
pub enum CatFrequencyUnit {
    Mhz,
    #[value(name = "cm-1")]
    CmInv,
}

impl CatFrequencyUnit {
    pub const fn as_frequency_unit(self) -> FrequencyUnit {
        match self {
            Self::Mhz => FrequencyUnit::Megahertz,
            Self::CmInv => FrequencyUnit::WavenumberCmInv,
        }
    }
}

#[derive(Debug, Args)]
pub struct LamdaArgs {
    /// LAMDA dataset name (e.g. `co`, `13co`, `hco+`, `co.dat`), local path, or direct HTTPS URL.
    /// Existing local files take precedence; use `./NAME` to require a local file.
    pub source: OsString,

    /// Minimum rest frequency in GHz (for radiative transitions).
    #[arg(long)]
    pub min: Option<f64>,

    /// Maximum rest frequency in GHz (for radiative transitions).
    #[arg(long)]
    pub max: Option<f64>,

    /// List collision partners instead of radiative transitions.
    #[arg(long)]
    pub partners: bool,

    /// Save the downloaded LAMDA datafile to this path.
    #[arg(long)]
    pub save: Option<PathBuf>,
}

#[derive(Debug, Args)]
pub struct LidaArgs {
    /// Physical quantity tabulated in the second column.
    #[arg(value_enum)]
    pub quantity: LidaQuantity,

    /// Published LIDA filename (e.g. `11_15.0K.txt`), local path, or direct HTTPS URL.
    /// Existing local files take precedence; use `./FILENAME` to require a local file.
    /// Omit when using `--catalog` or `--analogue` for catalog discovery.
    pub source: Option<OsString>,

    /// Minimum wavenumber in cm^-1 (for spectrum queries).
    #[arg(long)]
    pub min: Option<f64>,

    /// Maximum wavenumber in cm^-1 (for spectrum queries).
    #[arg(long)]
    pub max: Option<f64>,

    /// List available LIDA ice analogues for the selected quantity.
    #[arg(long)]
    pub catalog: bool,

    /// Discover LIDA exports matching this ice analogue (e.g. `H2O`, `CO`, `HCOOH`)
    /// with temperatures, downloadable filenames, and paper citations.
    #[arg(long)]
    pub analogue: Option<String>,

    /// Filter discovered exports to this temperature in K (within 0.5 K).
    #[arg(long)]
    pub temp: Option<f64>,

    /// Minimum temperature in K (for `--analogue` discovery).
    #[arg(long = "min-temp")]
    pub min_temp: Option<f64>,

    /// Maximum temperature in K (for `--analogue` discovery).
    #[arg(long = "max-temp")]
    pub max_temp: Option<f64>,

    /// Save the downloaded LIDA text export to this path.
    #[arg(long)]
    pub save: Option<PathBuf>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, ValueEnum)]
pub enum LidaQuantity {
    Absorbance,
    N,
    K,
}

impl LidaQuantity {
    pub const fn as_quantity(self) -> Quantity {
        match self {
            Self::Absorbance => Quantity::Absorbance,
            Self::N => Quantity::RefractiveIndexReal,
            Self::K => Quantity::RefractiveIndexImaginary,
        }
    }

    pub const fn column_name(self) -> &'static str {
        match self {
            Self::Absorbance => "absorbance",
            Self::N => "n",
            Self::K => "k",
        }
    }
}

pub fn nonnegative_range(
    min: Option<f64>,
    max: Option<f64>,
    label: &str,
) -> Result<RangeInclusive<f64>, Box<dyn Error>> {
    let low = min.unwrap_or(0.0);
    let high = max.unwrap_or(f64::INFINITY);
    if !low.is_finite() || low < 0.0 || high.is_nan() || low > high {
        return Err(format!("expected finite, nonnegative {label} bounds with min <= max").into());
    }
    Ok(low..=high)
}

#[cfg(test)]
mod tests {
    use std::ffi::OsStr;
    use std::path::Path;

    use clap::Parser;

    use super::Cli;
    use super::nonnegative_range;
    use super::{
        CatFrequencyUnit, Command, LidaQuantity, OutputFormat, SourceCommand, SplatalogueUnit,
    };

    #[test]
    fn parses_lida_query_with_format_and_bounds() {
        let cli = Cli::try_parse_from([
            "spectre",
            "query",
            "lida",
            "absorbance",
            "11_15.0K.txt",
            "--min",
            "1000",
            "--max",
            "2000",
            "--format",
            "tsv",
        ])
        .unwrap();

        let Command::Query(query) = cli.command;
        assert_eq!(query.format, OutputFormat::Tsv);
        let SourceCommand::Lida(args) = query.source else {
            panic!("expected LIDA subcommand");
        };
        assert_eq!(args.quantity, LidaQuantity::Absorbance);
        assert_eq!(args.source.as_deref(), Some(OsStr::new("11_15.0K.txt")));
        assert_eq!(args.min, Some(1000.0));
        assert_eq!(args.max, Some(2000.0));
        assert!(!args.catalog);
        assert_eq!(args.analogue, None);
    }

    #[test]
    fn parses_lida_discovery_query() {
        let cli = Cli::try_parse_from([
            "spectre",
            "query",
            "lida",
            "n",
            "--analogue",
            "H2O",
            "--temp",
            "30",
        ])
        .unwrap();
        let Command::Query(query) = cli.command;
        let SourceCommand::Lida(args) = query.source else {
            panic!("expected LIDA subcommand");
        };
        assert_eq!(args.quantity, LidaQuantity::N);
        assert_eq!(args.source, None);
        assert_eq!(args.analogue.as_deref(), Some("H2O"));
        assert_eq!(args.temp, Some(30.0));
    }

    #[test]
    fn parses_cdms_and_jpl_queries() {
        let cli = Cli::try_parse_from([
            "spectre", "query", "jpl", "28001", "--min", "115000", "--max", "116000",
        ])
        .unwrap();
        let Command::Query(query) = cli.command;
        assert_eq!(query.format, OutputFormat::Table);
        let SourceCommand::Jpl(jpl) = query.source else {
            panic!("expected JPL subcommand");
        };
        assert_eq!(jpl.source, "28001");
        assert_eq!(jpl.min, Some(115_000.0));
        assert_eq!(jpl.max, Some(116_000.0));

        let cli = Cli::try_parse_from([
            "spectre", "query", "cdms", "28503", "--unit", "cm-1", "--audit",
        ])
        .unwrap();
        let Command::Query(query) = cli.command;
        let SourceCommand::Cdms(cdms) = query.source else {
            panic!("expected CDMS subcommand");
        };
        assert_eq!(cdms.source, "28503");
        assert_eq!(cdms.unit, CatFrequencyUnit::CmInv);
        assert!(cdms.audit);
    }

    #[test]
    fn parses_lamda_query_with_partners_and_save() {
        let cli = Cli::try_parse_from([
            "spectre",
            "query",
            "lamda",
            "co",
            "--min",
            "100",
            "--max",
            "350",
            "--partners",
            "--save",
            "co.dat",
        ])
        .unwrap();
        let Command::Query(query) = cli.command;
        let SourceCommand::Lamda(lamda) = query.source else {
            panic!("expected LAMDA subcommand");
        };
        assert_eq!(lamda.source, "co");
        assert_eq!(lamda.min, Some(100.0));
        assert_eq!(lamda.max, Some(350.0));
        assert!(lamda.partners);
        assert_eq!(lamda.save.as_deref(), Some(Path::new("co.dat")));
    }

    #[test]
    fn parses_hitran_query_with_filters_and_save() {
        let cli = Cli::try_parse_from([
            "spectre",
            "query",
            "hitran",
            "5:1",
            "--min",
            "2140",
            "--max",
            "2150",
            "--molecule",
            "5",
            "--isotopologue",
            "1",
            "--min-intensity",
            "1e-22",
            "--save",
            "co.par",
        ])
        .unwrap();
        let Command::Query(query) = cli.command;
        let SourceCommand::Hitran(hitran) = query.source else {
            panic!("expected HITRAN subcommand");
        };
        assert_eq!(hitran.source, "5:1");
        assert_eq!(hitran.min, Some(2140.0));
        assert_eq!(hitran.max, Some(2150.0));
        assert_eq!(hitran.molecule, Some(5));
        assert_eq!(hitran.isotopologue, Some(1));
        assert_eq!(hitran.min_intensity, Some(1e-22));
        assert_eq!(hitran.save.as_deref(), Some(Path::new("co.par")));
    }

    #[test]
    fn parses_splatalogue_query_with_species_and_linelists() {
        let cli = Cli::try_parse_from([
            "spectre",
            "query",
            "splatalogue",
            "--min",
            "115.2",
            "--max",
            "115.3",
            "--unit",
            "ghz",
            "--species",
            "CO",
            "--linelist",
            "cdms,jpl",
            "--known-only",
            "--limit",
            "50",
        ])
        .unwrap();
        let Command::Query(query) = cli.command;
        let SourceCommand::Splatalogue(splat) = query.source else {
            panic!("expected Splatalogue subcommand");
        };
        assert_eq!(splat.min, 115.2);
        assert_eq!(splat.max, 115.3);
        assert_eq!(splat.unit, SplatalogueUnit::Ghz);
        assert_eq!(splat.species.as_deref(), Some("CO"));
        assert_eq!(splat.linelist, vec!["cdms", "jpl"]);
        assert!(splat.known_only);
        assert_eq!(splat.limit, 50);
    }

    #[test]
    fn validates_nonnegative_ranges() {
        assert_eq!(
            nonnegative_range(None, None, "wavenumber").unwrap(),
            0.0..=f64::INFINITY
        );
        assert_eq!(
            nonnegative_range(Some(500.0), Some(1500.0), "wavenumber").unwrap(),
            500.0..=1500.0
        );
        assert!(nonnegative_range(Some(-1.0), None, "wavenumber").is_err());
        assert!(nonnegative_range(Some(2000.0), Some(1000.0), "wavenumber").is_err());
        assert!(nonnegative_range(Some(f64::NAN), None, "wavenumber").is_err());
    }

    #[test]
    fn parses_global_cache_controls_and_rejects_conflicting_flags() {
        let cli = Cli::try_parse_from([
            "spectre",
            "query",
            "lamda",
            "co",
            "--refresh",
            "--cache-ttl",
            "3600",
            "--cache-dir",
            "/tmp/spectre-cache",
        ])
        .unwrap();
        let Command::Query(query) = cli.command;
        assert!(!query.no_cache);
        assert!(query.refresh);
        assert_eq!(query.cache_ttl, 3600);
        assert_eq!(
            query.cache_dir.as_deref(),
            Some(Path::new("/tmp/spectre-cache"))
        );

        let no_cache =
            Cli::try_parse_from(["spectre", "query", "--no-cache", "jpl", "28001"]).unwrap();
        let Command::Query(query) = no_cache.command;
        assert!(query.no_cache);
        assert!(!query.refresh);

        assert!(
            Cli::try_parse_from(["spectre", "query", "--no-cache", "--refresh", "lamda", "co"])
                .is_err()
        );
    }
}
