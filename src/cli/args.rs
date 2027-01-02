use std::error::Error;
use std::ffi::OsString;
use std::ops::RangeInclusive;
use std::path::PathBuf;

use clap::{Args, Parser, Subcommand, ValueEnum};

use crate::cli::cache::DEFAULT_CACHE_TTL_SECS;
use crate::database::cdms::FrequencyUnit;
use crate::database::lida::Quantity;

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
