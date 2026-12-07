use std::error::Error;
use std::ffi::OsStr;
use std::fs::File;
use std::io;
use std::io::BufReader;
use std::io::Write;
use std::ops::RangeInclusive;
use std::path::{Path, PathBuf};

use url::Url;

use spectre::database::cdms;
use spectre::database::cdms::{CatalogLine, CatalogReport};
use spectre::database::cdms::FrequencyUnit;
use spectre::database::jpl;

use crate::args::nonnegative_range;
use crate::args::{CdmsArgs, JplArgs};
use crate::args::OutputFormat;
use crate::format::{Column, Table};
use crate::http::HttpClient;

const JPL_BASE: &str = "https://spec.jpl.nasa.gov/ftp/pub/catalog/";
const CDMS_BASES: [&str; 2] = [
    "https://cdms.astro.uni-koeln.de/classic/entries/",
    "https://cdms.ph1.uni-koeln.de/classic/entries/",
];

#[derive(Debug, PartialEq, Eq)]
enum CatSource {
    Local(PathBuf),
    Tag(String),
}

pub fn run_jpl(
    args: &JplArgs,
    format: OutputFormat,
    writer: &mut impl Write,
) -> Result<(), Box<dyn Error>> {
    let range = nonnegative_range(args.min, args.max, "frequency")?;
    let (lines, provenance) = match resolve_source(&args.source)? {
        CatSource::Local(path) => {
            let provenance = format!("JPL ({})", path.display());
            let lines = jpl::read_path(&path)?;
            (lines, provenance)
        }
        CatSource::Tag(tag) => {
            let url = jpl_tag_url(&tag)?;
            let bytes = HttpClient::new()?.get_bytes(&url)?;
            let lines =
                jpl::read(bytes.as_slice()).map_err(|error| format!("{url}: {error}"))?;
            (lines, format!("JPL (tag {tag}, {url})"))
        }
    };

    build_table(provenance, FrequencyUnit::Megahertz, &lines, &range).write(format, writer)?;
    Ok(())
}

pub fn run_cdms(
    args: &CdmsArgs,
    format: OutputFormat,
    writer: &mut impl Write,
) -> Result<(), Box<dyn Error>> {
    run_cdms_with_stderr(args, format, writer, &mut io::stderr().lock())
}

fn run_cdms_with_stderr(
    args: &CdmsArgs,
    format: OutputFormat,
    writer: &mut impl Write,
    stderr: &mut impl Write,
) -> Result<(), Box<dyn Error>> {
    let unit = args.unit.as_frequency_unit();
    let range = nonnegative_range(args.min, args.max, "frequency")?;
    let (lines, provenance) = match resolve_source(&args.source)? {
        CatSource::Local(path) => {
            let provenance = format!("CDMS ({})", path.display());
            let lines = if args.audit {
                let reader = BufReader::new(File::open(&path)?);
                let report = cdms::read_report(reader, unit)?;
                report_rejections(&path.display().to_string(), &report, stderr)?;
                report.lines
            } else {
                cdms::read_path(&path, unit)?
            };
            (lines, provenance)
        }
        CatSource::Tag(tag) => {
            let (url, bytes) = download_cdms(&tag, unit)?;
            let label = url.as_str();
            let lines = if args.audit {
                let report = cdms::read_report(bytes.as_slice(), unit)
                    .map_err(|error| format!("{label}: {error}"))?;
                report_rejections(label, &report, stderr)?;
                report.lines
            } else {
                cdms::read(bytes.as_slice(), unit)
                    .map_err(|error| format!("{label}: {error}"))?
            };
            (lines, format!("CDMS (tag {tag}, {url})"))
        }
    };

    build_table(provenance, unit, &lines, &range).write(format, writer)?;
    Ok(())
}

fn report_rejections(
    source: &str,
    report: &CatalogReport,
    stderr: &mut impl Write,
) -> io::Result<()> {
    for rejection in &report.rejected {
        writeln!(stderr, "{source}: {rejection}")?;
    }
    Ok(())
}

fn resolve_source(source: &OsStr) -> Result<CatSource, Box<dyn Error>> {
    if let Some(text) = source.to_str()
        && let Some(tag) = normalize_tag(text)
        && !Path::new(source).try_exists()?
    {
        return Ok(CatSource::Tag(tag));
    }
    Ok(CatSource::Local(PathBuf::from(source)))
}

fn normalize_tag(text: &str) -> Option<String> {
    if (1..=6).contains(&text.len()) && text.bytes().all(|byte| byte.is_ascii_digit()) {
        Some(format!("{text:0>6}"))
    } else {
        None
    }
}

fn jpl_tag_url(tag: &str) -> Result<Url, Box<dyn Error>> {
    Ok(Url::parse(&format!("{JPL_BASE}c{tag}.cat"))?)
}

fn cdms_tag_urls(tag: &str, unit: FrequencyUnit) -> Result<Vec<Url>, Box<dyn Error>> {
    let prefix = match unit {
        FrequencyUnit::Megahertz => 'c',
        FrequencyUnit::WavenumberCmInv => 'w',
    };
    let filename = format!("{prefix}{tag}.cat");
    CDMS_BASES
        .iter()
        .map(|base| Url::parse(&format!("{base}{filename}")).map_err(Into::into))
        .collect()
}

fn download_cdms(tag: &str, unit: FrequencyUnit) -> Result<(Url, Vec<u8>), Box<dyn Error>> {
    let client = HttpClient::new()?;
    let mut errors = Vec::new();
    for url in cdms_tag_urls(tag, unit)? {
        match client.get_bytes(&url) {
            Ok(bytes) => return Ok((url, bytes)),
            Err(error) => errors.push(error.to_string()),
        }
    }
    Err(errors.join("; ").into())
}

fn build_table(
    source: String,
    unit: FrequencyUnit,
    lines: &[CatalogLine],
    range_mhz: &RangeInclusive<f64>,
) -> Table {
    let mut columns = match unit {
        FrequencyUnit::Megahertz => vec![
            Column {
                label: "freq (MHz)",
                tsv: "freq_mhz",
                right_align: true,
            },
            Column {
                label: "err (MHz)",
                tsv: "err_mhz",
                right_align: true,
            },
        ],
        FrequencyUnit::WavenumberCmInv => vec![
            Column {
                label: "wavenumber (cm^-1)",
                tsv: "wavenumber_cm_inv",
                right_align: true,
            },
            Column {
                label: "err (cm^-1)",
                tsv: "err_cm_inv",
                right_align: true,
            },
            Column {
                label: "freq (MHz)",
                tsv: "freq_mhz",
                right_align: true,
            },
        ],
    };

    columns.extend([
        Column {
            label: "lgint",
            tsv: "lgint",
            right_align: true,
        },
        Column {
            label: "e_low (cm^-1)",
            tsv: "e_low_cm_inv",
            right_align: true,
        },
        Column {
            label: "g_up",
            tsv: "g_up",
            right_align: true,
        },
        Column {
            label: "tag",
            tsv: "tag",
            right_align: true,
        },
        Column {
            label: "qnfmt",
            tsv: "qnfmt",
            right_align: true,
        },
        Column {
            label: "quanta",
            tsv: "quanta",
            right_align: false,
        },
    ]);

    let rows = lines
        .iter()
        .filter(|line| range_mhz.contains(&line.frequency_mhz()))
        .map(|line| {
            let mut row = Vec::with_capacity(columns.len());
            match unit {
                FrequencyUnit::Megahertz => {
                    row.push(format!("{:.4}", line.frequency));
                    row.push(format!("{:.4}", line.frequency_uncertainty));
                }
                FrequencyUnit::WavenumberCmInv => {
                    row.push(format!("{:.4}", line.frequency));
                    row.push(format!("{:.4}", line.frequency_uncertainty));
                    row.push(format!("{:.4}", line.frequency_mhz()));
                }
            }
            row.push(format!("{:.4}", line.lgint));
            row.push(format!("{:.4}", line.lower_energy.as_wavenumber_cm_inv()));
            row.push(
                line.upper_degeneracy
                    .map_or_else(|| "***".to_owned(), |value| value.to_string()),
            );
            row.push(line.signed_tag.to_string());
            row.push(line.quantum_number_format.to_string());
            row.push(line.quantum_numbers.trim_end().to_owned());
            row
        })
        .collect();

    Table {
        source,
        columns,
        rows,
    }
}

#[cfg(test)]
mod tests {
    use std::env;
    use std::ffi::OsStr;
    use std::fs;
    use std::path::PathBuf;
    use std::time::SystemTime;
    use std::time::UNIX_EPOCH;

    use spectre::database::cdms::FrequencyUnit;

    use crate::args::{CdmsArgs, JplArgs};
    use crate::args::{CatFrequencyUnit, OutputFormat};

    use super::CatSource;
    use super::{cdms_tag_urls, jpl_tag_url, normalize_tag, resolve_source, run_cdms_with_stderr, run_jpl};

    fn temp_path(name: &str) -> PathBuf {
        let unique = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        env::temp_dir().join(format!("spectre-{name}-{unique}.cat"))
    }

    #[test]
    fn normalizes_numeric_tags_and_keeps_paths_local() {
        assert_eq!(normalize_tag("28001").as_deref(), Some("028001"));
        assert_eq!(normalize_tag("028503").as_deref(), Some("028503"));
        assert_eq!(normalize_tag("1234567"), None);
        assert_eq!(normalize_tag("./28001"), None);
        assert_eq!(normalize_tag("c028001.cat"), None);

        assert_eq!(
            resolve_source(OsStr::new("28001")).unwrap(),
            CatSource::Tag("028001".to_owned())
        );
        assert_eq!(
            resolve_source(OsStr::new("./28001")).unwrap(),
            CatSource::Local(PathBuf::from("./28001"))
        );

        assert_eq!(
            jpl_tag_url("028001").unwrap().as_str(),
            "https://spec.jpl.nasa.gov/ftp/pub/catalog/c028001.cat"
        );
        let cdms_mhz = cdms_tag_urls("028503", FrequencyUnit::Megahertz).unwrap();
        assert_eq!(
            cdms_mhz[0].as_str(),
            "https://cdms.astro.uni-koeln.de/classic/entries/c028503.cat"
        );
        let cdms_cm = cdms_tag_urls("028503", FrequencyUnit::WavenumberCmInv).unwrap();
        assert_eq!(
            cdms_cm[0].as_str(),
            "https://cdms.astro.uni-koeln.de/classic/entries/w028503.cat"
        );
    }

    #[test]
    fn queries_local_jpl_fixture_with_frequency_filter() {
        let path = temp_path("jpl");
        let content = concat!(
            "              18005  H2O v2,2v2,v \n",
            "  115271.2018   .0005 -5.0105 2     .0000  3 -28001 101 1           0           \n",
            "  207335.1934  0.7176-13.9305 3 5169.0392 21  18005140410 3 8 4    10 3 7 3     \n",
        );
        fs::write(&path, content).unwrap();

        let args = JplArgs {
            source: path.as_os_str().to_owned(),
            min: Some(200_000.0),
            max: Some(210_000.0),
        };
        let mut output = Vec::new();
        run_jpl(&args, OutputFormat::Tsv, &mut output).unwrap();
        fs::remove_file(&path).unwrap();

        let text = String::from_utf8(output).unwrap();
        assert_eq!(
            text,
            format!(
                "# source: JPL ({})\n\
                 freq_mhz\terr_mhz\tlgint\te_low_cm_inv\tg_up\ttag\tqnfmt\tquanta\n\
                 207335.1934\t0.7176\t-13.9305\t5169.0392\t21\t18005\t1404\t10 3 8 4    10 3 7 3\n",
                path.display()
            )
        );
    }

    #[test]
    fn queries_local_cdms_wavenumber_fixture_with_audit() {
        let path = temp_path("cdms");
        let content = concat!(
            "       1.0000  0.0002 -5.0000 3    3.0000*** -285281407A0 1**-1 2 3 4z9   0 2 3 4 5\n",
            "short malformed row\n",
        );
        fs::write(&path, content).unwrap();

        let args = CdmsArgs {
            source: path.as_os_str().to_owned(),
            unit: CatFrequencyUnit::CmInv,
            min: Some(29_000.0),
            max: Some(30_000.0),
            audit: true,
        };
        let mut output = Vec::new();
        let mut stderr = Vec::new();
        run_cdms_with_stderr(&args, OutputFormat::Tsv, &mut output, &mut stderr).unwrap();
        fs::remove_file(&path).unwrap();

        let out_text = String::from_utf8(output).unwrap();
        assert!(out_text.contains("wavenumber_cm_inv\terr_cm_inv\tfreq_mhz\tlgint"));
        assert!(out_text.contains("1.0000\t0.0002\t29979.2458\t-5.0000\t3.0000\t***\t-28528\t1407\t"));

        let err_text = String::from_utf8(stderr).unwrap();
        assert!(err_text.contains("line 2: invalid FREQ field"));
    }
}
