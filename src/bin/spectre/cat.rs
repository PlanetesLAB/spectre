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
use spectre::database::cdms::FrequencyUnit;
use spectre::database::cdms::{CatalogLine, CatalogReport};
use spectre::database::jpl;

use crate::args::OutputFormat;
use crate::args::nonnegative_range;
use crate::args::{CdmsArgs, JplArgs};
use crate::cache::CacheConfig;
use crate::format::{Column, Table};
use crate::http::HttpClient;
use crate::suggest::{closest_matches, format_did_you_mean};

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

fn run_cdms_with_stderr(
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

fn parse_jpl_catdir(text: &str) -> Vec<(String, String)> {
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

fn extract_cdms_tags(html: &str) -> Vec<String> {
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

#[cfg(test)]
mod tests {
    use std::env;
    use std::ffi::OsStr;
    use std::fs;
    use std::path::PathBuf;
    use std::time::SystemTime;
    use std::time::UNIX_EPOCH;

    use spectre::database::cdms::FrequencyUnit;

    use crate::args::{CatFrequencyUnit, OutputFormat};
    use crate::args::{CdmsArgs, JplArgs};
    use crate::cache::CacheConfig;

    use super::CatSource;
    use super::{
        cdms_tag_urls, extract_cdms_tags, jpl_tag_url, normalize_tag, parse_jpl_catdir,
        resolve_source, run_cdms_with_stderr, run_jpl,
    };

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
        run_jpl(
            &args,
            OutputFormat::Tsv,
            &CacheConfig::disabled(),
            &mut output,
        )
        .unwrap();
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
        run_cdms_with_stderr(
            &args,
            OutputFormat::Tsv,
            &CacheConfig::disabled(),
            &mut output,
            &mut stderr,
        )
        .unwrap();
        fs::remove_file(&path).unwrap();

        let out_text = String::from_utf8(output).unwrap();
        assert!(out_text.contains("wavenumber_cm_inv\terr_cm_inv\tfreq_mhz\tlgint"));
        assert!(
            out_text.contains("1.0000\t0.0002\t29979.2458\t-5.0000\t3.0000\t***\t-28528\t1407\t")
        );

        let err_text = String::from_utf8(stderr).unwrap();
        assert!(err_text.contains("line 2: invalid FREQ field"));
    }

    #[test]
    fn parses_jpl_catdir_and_cdms_index_tags_for_suggestions() {
        let catdir = " 28001 CO             91 1.5861\n 18003 H2O          2469 2.2528\n";
        assert_eq!(
            parse_jpl_catdir(catdir),
            vec![
                ("028001".to_owned(), "CO".to_owned()),
                ("018003".to_owned(), "H2O".to_owned()),
            ]
        );

        let html = r#"<a href="c028503.cat">CO</a> <a href="w028503.cat">CO</a> <a href="c028528.cat">H2NC</a>"#;
        assert_eq!(
            extract_cdms_tags(html),
            vec!["028503".to_owned(), "028528".to_owned()]
        );
    }
}
