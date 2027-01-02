use std::error::Error;
use std::ffi::OsStr;
use std::fs::File;
use std::io;
use std::io::BufReader;
use std::io::Write;
use std::ops::RangeInclusive;
use std::path::{Path, PathBuf};

use url::Url;

use crate::cli::args::OutputFormat;
use crate::cli::args::nonnegative_range;
use crate::cli::args::{CdmsArgs, JplArgs};
use crate::cli::cache::CacheConfig;
use crate::cli::format::{Column, Table};
use crate::cli::http::HttpClient;
use crate::cli::suggest::{closest_matches, format_did_you_mean};
use crate::database::cdms;
use crate::database::cdms::FrequencyUnit;
use crate::database::cdms::{CatalogLine, CatalogReport};
use crate::database::jpl;

const JPL_BASE: &str = "https://spec.jpl.nasa.gov/ftp/pub/catalog/";
const CDMS_BASES: [&str; 2] = [
    "https://cdms.astro.uni-koeln.de/classic/entries/",
    "https://cdms.ph1.uni-koeln.de/classic/entries/",
];

#[derive(Debug, PartialEq, Eq)]
pub enum CatSource {
    Local(PathBuf),
    Tag(String),
}

pub fn run_jpl(
    args: &JplArgs,
    format: OutputFormat,
    cache: &CacheConfig,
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
            let client = HttpClient::with_cache(cache.clone())?;
            let url = jpl_tag_url(&tag)?;
            let bytes = match client.get_bytes(&url) {
                Ok(bytes) => bytes,
                Err(error) if error.is_missing_resource() => {
                    return Err(suggest_jpl_tag(&client, &tag, &error.to_string()).into());
                }
                Err(error) => return Err(error.into()),
            };
            let lines = jpl::read(bytes.as_slice()).map_err(|error| format!("{url}: {error}"))?;
            (lines, format!("JPL (tag {tag}, {url})"))
        }
    };

    build_table(provenance, FrequencyUnit::Megahertz, &lines, &range).write(format, writer)?;
    Ok(())
}

pub fn run_cdms(
    args: &CdmsArgs,
    format: OutputFormat,
    cache: &CacheConfig,
    writer: &mut impl Write,
) -> Result<(), Box<dyn Error>> {
    run_cdms_with_stderr(args, format, cache, writer, &mut io::stderr().lock())
}

pub fn run_cdms_with_stderr(
    args: &CdmsArgs,
    format: OutputFormat,
    cache: &CacheConfig,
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
            let (url, bytes) = download_cdms(&tag, unit, cache)?;
            let label = url.as_str();
            let lines = if args.audit {
                let report = cdms::read_report(bytes.as_slice(), unit)
                    .map_err(|error| format!("{label}: {error}"))?;
                report_rejections(label, &report, stderr)?;
                report.lines
            } else {
                cdms::read(bytes.as_slice(), unit).map_err(|error| format!("{label}: {error}"))?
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

pub fn resolve_source(source: &OsStr) -> Result<CatSource, Box<dyn Error>> {
    if let Some(text) = source.to_str()
        && let Some(tag) = normalize_tag(text)
        && !Path::new(source).try_exists()?
    {
        return Ok(CatSource::Tag(tag));
    }
    Ok(CatSource::Local(PathBuf::from(source)))
}

pub fn normalize_tag(text: &str) -> Option<String> {
    if (1..=6).contains(&text.len()) && text.bytes().all(|byte| byte.is_ascii_digit()) {
        Some(format!("{text:0>6}"))
    } else {
        None
    }
}

pub fn jpl_tag_url(tag: &str) -> Result<Url, Box<dyn Error>> {
    Ok(Url::parse(&format!("{JPL_BASE}c{tag}.cat"))?)
}

pub fn cdms_tag_urls(tag: &str, unit: FrequencyUnit) -> Result<Vec<Url>, Box<dyn Error>> {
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

fn download_cdms(
    tag: &str,
    unit: FrequencyUnit,
    cache: &CacheConfig,
) -> Result<(Url, Vec<u8>), Box<dyn Error>> {
    let client = HttpClient::with_cache(cache.clone())?;
    let mut errors = Vec::new();
    let mut saw_not_found = false;
    for url in cdms_tag_urls(tag, unit)? {
        match client.get_bytes(&url) {
            Ok(bytes) => return Ok((url, bytes)),
            Err(error) => {
                saw_not_found |= error.is_not_found();
                errors.push(error.to_string());
            }
        }
    }
    let message = errors.join("; ");
    if saw_not_found {
        return Err(suggest_cdms_tag(&client, tag, &message).into());
    }
    Err(message.into())
}

fn suggest_jpl_tag(client: &HttpClient, tag: &str, base_error: &str) -> String {
    let Ok(index_url) = Url::parse(&format!("{JPL_BASE}catdir.cat")) else {
        return base_error.to_owned();
    };
    let Ok(bytes) = client.get_bytes(&index_url) else {
        return base_error.to_owned();
    };
    let text = String::from_utf8_lossy(&bytes);
    let entries = parse_jpl_catdir(&text);
    let matches = closest_matches(tag, entries.iter().map(|(id, _)| id.as_str()), 5);
    let labeled: Vec<String> = matches
        .into_iter()
        .filter_map(|id| {
            entries
                .iter()
                .find(|(entry_id, _)| entry_id == id)
                .map(|(entry_id, name)| format!("{entry_id} ({name})"))
        })
        .collect();
    let refs: Vec<&str> = labeled.iter().map(String::as_str).collect();
    match format_did_you_mean(&refs) {
        Some(hint) => format!("{base_error} ({hint})"),
        None => base_error.to_owned(),
    }
}

pub fn parse_jpl_catdir(text: &str) -> Vec<(String, String)> {
    text.lines()
        .filter_map(|line| {
            let raw_tag = line.get(..6)?.trim();
            let tag = normalize_tag(raw_tag)?;
            let name = line.get(6..20).unwrap_or_default().trim().to_owned();
            Some((tag, name))
        })
        .collect()
}

fn suggest_cdms_tag(client: &HttpClient, tag: &str, base_error: &str) -> String {
    for base in CDMS_BASES {
        let Ok(url) = Url::parse(base) else {
            continue;
        };
        let Ok(bytes) = client.get_bytes(&url) else {
            continue;
        };
        let html = String::from_utf8_lossy(&bytes);
        let tags = extract_cdms_tags(&html);
        let matches = closest_matches(tag, tags.iter().map(String::as_str), 5);
        if let Some(hint) = format_did_you_mean(&matches) {
            return format!("{base_error} ({hint})");
        }
    }
    base_error.to_owned()
}

pub fn extract_cdms_tags(html: &str) -> Vec<String> {
    let mut tags = Vec::new();
    let mut rest = html;
    while let Some(pos) = rest.find(".cat") {
        if pos >= 7 {
            let prefix = &rest[pos - 7..pos];
            let mut chars = prefix.chars();
            if matches!(chars.next(), Some('c' | 'w')) {
                let digits = chars.as_str();
                if digits.len() == 6 && digits.bytes().all(|byte| byte.is_ascii_digit()) {
                    tags.push(digits.to_owned());
                }
            }
        }
        rest = &rest[pos + 4..];
    }
    tags.sort_unstable();
    tags.dedup();
    tags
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
        note: None,
        columns,
        rows,
    }
}
