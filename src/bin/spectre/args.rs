use std::error::Error;
use std::ffi::OsString;
use std::ops::RangeInclusive;

use clap::{Args, Parser, Subcommand, ValueEnum};

use spectre::database::lida::Quantity;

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
    /// Query a LIDA ice spectrum or optical-constants export.
    Lida(LidaArgs),
}

#[derive(Debug, Args)]
pub struct LidaArgs {
    /// Physical quantity tabulated in the second column.
    #[arg(value_enum)]
    pub quantity: LidaQuantity,

    /// Published LIDA filename (e.g. `11_15.0K.txt`), local path, or direct HTTPS URL.
    /// Existing local files take precedence; use `./FILENAME` to require a local file.
    pub source: OsString,

    /// Minimum wavenumber in cm^-1.
    #[arg(long)]
    pub min: Option<f64>,

    /// Maximum wavenumber in cm^-1.
    #[arg(long)]
    pub max: Option<f64>,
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
    use clap::Parser;

    use super::Cli;
    use super::nonnegative_range;
    use super::{Command, LidaQuantity, OutputFormat, SourceCommand};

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
        let SourceCommand::Lida(args) = query.source;
        assert_eq!(args.quantity, LidaQuantity::Absorbance);
        assert_eq!(args.source, "11_15.0K.txt");
        assert_eq!(args.min, Some(1000.0));
        assert_eq!(args.max, Some(2000.0));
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
}
