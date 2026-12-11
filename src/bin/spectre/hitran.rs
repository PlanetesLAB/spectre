use std::error::Error;
use std::ffi::OsStr;
use std::fs;
use std::io::Write;
use std::ops::RangeInclusive;
use std::path::{Path, PathBuf};

use url::Url;

use spectre::database::hitran;
use spectre::database::hitran::Transition;

use crate::args::HitranArgs;
use crate::args::OutputFormat;
use crate::args::nonnegative_range;
use crate::cache::CacheConfig;
use crate::format::{Column, Table};
use crate::http::HttpClient;
use crate::suggest::{closest_matches, format_did_you_mean};

const HITRAN_LBL_API: &str = "https://hitran.org/lbl/api";
const HITRAN_ISO_META: &str = "https://hitran.org/docs/iso-meta/";

#[derive(Debug, PartialEq, Eq)]
enum HitranSource {
    Local(PathBuf),
    GlobalIds(String),
    MolIso { mol: u8, iso: u8 },
    Formula(String),
}

#[derive(Debug, Clone, PartialEq, Eq)]
struct IsoMeta {
    global_id: u32,
    molecule_id: u8,
    local_id: u8,
    molecule_formula: String,
    iso_formula: String,
}

struct LoadedHitran {
    transitions: Vec<Transition>,
    provenance: String,
    note: Option<String>,
}

pub fn run(
    args: &HitranArgs,
    format: OutputFormat,
    cache: &CacheConfig,
    writer: &mut impl Write,
) -> Result<(), Box<dyn Error>> {
    let range = nonnegative_range(args.min, args.max, "wavenumber")?;
    if let Some(min_intensity) = args.min_intensity
        && (!min_intensity.is_finite() || min_intensity < 0.0)
    {
        return Err("expected a finite, nonnegative --min-intensity value".into());
    }

    let loaded = load_source(args, cache)?;
    build_table(
        loaded.provenance,
        loaded.note,
        &loaded.transitions,
        &range,
        args.molecule,
        args.isotopologue,
        args.min_intensity,
    )
    .write(format, writer)?;
    Ok(())
}

fn resolve_source(source: &OsStr) -> Result<HitranSource, Box<dyn Error>> {
    if let Some(text) = source.to_str()
        && !Path::new(source).try_exists()?
        && !looks_like_path(text)
    {
        if is_global_id_list(text) {
            return Ok(HitranSource::GlobalIds(text.to_owned()));
        }
        if let Some((mol, iso)) = parse_mol_iso(text) {
            return Ok(HitranSource::MolIso { mol, iso });
        }
        if is_formula_query(text) {
            return Ok(HitranSource::Formula(text.to_owned()));
        }
    }
    Ok(HitranSource::Local(PathBuf::from(source)))
}

fn looks_like_path(text: &str) -> bool {
    text.is_empty()
        || text.starts_with('.')
        || text.contains('/')
        || text.contains('\\')
        || Path::new(text)
            .extension()
            .is_some_and(|ext| ext.eq_ignore_ascii_case("par") || ext.eq_ignore_ascii_case("txt"))
}

fn is_global_id_list(text: &str) -> bool {
    !text.is_empty()
        && text
            .split(',')
            .all(|part| !part.is_empty() && part.bytes().all(|byte| byte.is_ascii_digit()))
}

fn parse_mol_iso(text: &str) -> Option<(u8, u8)> {
    let (mol, iso) = text.split_once(':')?;
    let mol: u8 = mol.parse().ok()?;
    let iso: u8 = iso.parse().ok()?;
    ((1..=99).contains(&mol) && (1..=12).contains(&iso)).then_some((mol, iso))
}

fn is_formula_query(text: &str) -> bool {
    !text.is_empty()
        && text
            .bytes()
            .all(|byte| byte.is_ascii_alphanumeric() || matches!(byte, b'+' | b'-' | b'(' | b')'))
}

fn load_source(args: &HitranArgs, cache: &CacheConfig) -> Result<LoadedHitran, Box<dyn Error>> {
    match resolve_source(&args.source)? {
        HitranSource::Local(path) => {
            if args.save.is_some() {
                return Err("--save is only supported when downloading from HITRANonline".into());
            }
            let provenance = format!("HITRAN ({})", path.display());
            let transitions = hitran::read_path(&path)?;
            Ok(LoadedHitran {
                transitions,
                provenance,
                note: None,
            })
        }
        remote => {
            let (Some(min), Some(max)) = (args.min, args.max) else {
                return Err(
                    "remote HITRAN queries require both --min and --max wavenumbers in cm^-1"
                        .into(),
                );
            };
            let client = HttpClient::with_cache(cache.clone())?;
            let (iso_ids, note) = match remote {
                HitranSource::GlobalIds(ids) => (ids, None),
                HitranSource::MolIso { mol, iso } => resolve_mol_iso(&client, mol, iso)?,
                HitranSource::Formula(formula) => resolve_formula(&client, &formula)?,
                HitranSource::Local(_) => unreachable!(),
            };
            let url = hitran_query_url(&iso_ids, min, max)?;
            let bytes = match client.get_bytes_allowing_lf_deficit(&url) {
                Ok(bytes) => bytes,
                Err(error) if error.is_not_found() => {
                    return Err(suggest_global_id(&client, &iso_ids, &error.to_string()).into());
                }
                Err(error) => return Err(error.into()),
            };
            let transitions =
                hitran::read(bytes.as_slice()).map_err(|error| format!("{url}: {error}"))?;
            if let Some(path) = &args.save {
                fs::write(path, &bytes)?;
            }
            Ok(LoadedHitran {
                transitions,
                provenance: format!("HITRAN (iso_ids={iso_ids}, {url})"),
                note,
            })
        }
    }
}

fn hitran_query_url(iso_ids: &str, min: f64, max: f64) -> Result<Url, Box<dyn Error>> {
    let mut url = Url::parse(HITRAN_LBL_API)?;
    url.query_pairs_mut()
        .append_pair("iso_ids_list", iso_ids)
        .append_pair("numin", &min.to_string())
        .append_pair("numax", &max.to_string());
    Ok(url)
}

fn fetch_iso_meta(client: &HttpClient) -> Result<Vec<IsoMeta>, Box<dyn Error>> {
    let url = Url::parse(HITRAN_ISO_META)?;
    let bytes = client.get_bytes(&url)?;
    let html = String::from_utf8_lossy(&bytes);
    Ok(parse_iso_meta_html(&html))
}

fn resolve_mol_iso(
    client: &HttpClient,
    mol: u8,
    iso: u8,
) -> Result<(String, Option<String>), Box<dyn Error>> {
    let entries = fetch_iso_meta(client)?;
    if let Some(entry) = entries
        .iter()
        .find(|entry| entry.molecule_id == mol && entry.local_id == iso)
    {
        return Ok((
            entry.global_id.to_string(),
            Some(format!(
                "resolved \"{mol}:{iso}\" to global isotopologue ID {} ({})",
                entry.global_id, entry.iso_formula
            )),
        ));
    }

    let query = format!("{mol}:{iso}");
    let same_mol: Vec<String> = entries
        .iter()
        .filter(|entry| entry.molecule_id == mol)
        .map(|entry| {
            format!(
                "{}:{} ({})",
                entry.molecule_id, entry.local_id, entry.iso_formula
            )
        })
        .take(5)
        .collect();
    if !same_mol.is_empty() {
        let refs: Vec<&str> = same_mol.iter().map(String::as_str).collect();
        if let Some(hint) = format_did_you_mean(&refs) {
            return Err(format!("unknown HITRAN isotopologue \"{query}\" ({hint})").into());
        }
    }
    Err(format!("unknown HITRAN isotopologue \"{query}\"").into())
}

fn resolve_formula(
    client: &HttpClient,
    formula: &str,
) -> Result<(String, Option<String>), Box<dyn Error>> {
    let entries = fetch_iso_meta(client)?;
    if let Some(entry) = entries
        .iter()
        .find(|entry| entry.iso_formula.eq_ignore_ascii_case(formula))
    {
        return Ok((
            entry.global_id.to_string(),
            Some(format!(
                "resolved \"{formula}\" to global isotopologue ID {} ({})",
                entry.global_id, entry.iso_formula
            )),
        ));
    }
    if let Some(entry) = entries
        .iter()
        .find(|entry| entry.molecule_formula.eq_ignore_ascii_case(formula) && entry.local_id == 1)
    {
        return Ok((
            entry.global_id.to_string(),
            Some(format!(
                "resolved \"{formula}\" to main isotopologue global ID {} ({})",
                entry.global_id, entry.iso_formula
            )),
        ));
    }

    let mut candidates: Vec<&str> = entries
        .iter()
        .flat_map(|entry| [entry.molecule_formula.as_str(), entry.iso_formula.as_str()])
        .collect();
    candidates.sort_unstable();
    candidates.dedup();
    let matches = closest_matches(formula, candidates, 5);
    match format_did_you_mean(&matches) {
        Some(hint) => Err(format!("unknown HITRAN species \"{formula}\" ({hint})").into()),
        None => Err(format!("unknown HITRAN species \"{formula}\"").into()),
    }
}

fn suggest_global_id(client: &HttpClient, iso_ids: &str, base_error: &str) -> String {
    let Ok(entries) = fetch_iso_meta(client) else {
        return base_error.to_owned();
    };
    let id_strings: Vec<String> = entries
        .iter()
        .map(|entry| entry.global_id.to_string())
        .collect();
    let matches = closest_matches(iso_ids, id_strings.iter().map(String::as_str), 5);
    let labeled: Vec<String> = matches
        .into_iter()
        .filter_map(|id| {
            entries
                .iter()
                .find(|entry| entry.global_id.to_string() == id)
                .map(|entry| {
                    format!(
                        "{} ({}, {}:{})",
                        entry.global_id, entry.iso_formula, entry.molecule_id, entry.local_id
                    )
                })
        })
        .collect();
    let refs: Vec<&str> = labeled.iter().map(String::as_str).collect();
    match format_did_you_mean(&refs) {
        Some(hint) => format!("{base_error} ({hint})"),
        None => base_error.to_owned(),
    }
}

fn parse_iso_meta_html(html: &str) -> Vec<IsoMeta> {
    let mut entries = Vec::new();
    let mut sections = html.split("<h4>").skip(1);
    for section in &mut sections {
        let Some((heading, rest)) = section.split_once("</h4>") else {
            continue;
        };
        let clean_heading = strip_tags(heading);
        let Some((mol_str, mol_formula)) = clean_heading.split_once(':') else {
            continue;
        };
        let Ok(molecule_id) = mol_str.trim().parse::<u8>() else {
            continue;
        };
        let molecule_formula = mol_formula.trim().to_owned();

        let table_body = rest
            .split_once("<tbody>")
            .and_then(|(_, after)| after.split_once("</tbody>"))
            .map_or("", |(body, _)| body);

        for row in table_body.split("<tr>").skip(1) {
            let Some((row_inner, _)) = row.split_once("</tr>") else {
                continue;
            };
            let cells: Vec<String> = row_inner
                .split("<td")
                .skip(1)
                .filter_map(|cell| {
                    let (_, after_gt) = cell.split_once('>')?;
                    let (value, _) = after_gt.split_once("</td>")?;
                    Some(strip_tags(value).trim().to_owned())
                })
                .collect();
            let [global_str, local_str, iso_formula, ..] = cells.as_slice() else {
                continue;
            };
            let Ok(global_id) = global_str.parse::<u32>() else {
                continue;
            };
            let Ok(local_id) = parse_local_iso_id(local_str) else {
                continue;
            };
            entries.push(IsoMeta {
                global_id,
                molecule_id,
                local_id,
                molecule_formula: molecule_formula.clone(),
                iso_formula: iso_formula.clone(),
            });
        }
    }
    entries
}

fn parse_local_iso_id(text: &str) -> Result<u8, ()> {
    match text {
        "0" => Ok(10),
        "A" => Ok(11),
        "B" => Ok(12),
        _ => text.parse::<u8>().map_err(|_| ()),
    }
}

fn strip_tags(input: &str) -> String {
    let mut output = String::with_capacity(input.len());
    let mut in_tag = false;
    for ch in input.chars() {
        match ch {
            '<' => in_tag = true,
            '>' => in_tag = false,
            _ if !in_tag => output.push(ch),
            _ => {}
        }
    }
    output
}

fn build_table(
    source: String,
    note: Option<String>,
    transitions: &[Transition],
    range_cm_inv: &RangeInclusive<f64>,
    molecule_filter: Option<u8>,
    isotopologue_filter: Option<u8>,
    min_intensity: Option<f64>,
) -> Table {
    let columns = vec![
        Column {
            label: "mol",
            tsv: "molecule_id",
            right_align: true,
        },
        Column {
            label: "iso",
            tsv: "isotopologue_id",
            right_align: true,
        },
        Column {
            label: "wavenumber (cm^-1)",
            tsv: "wavenumber_cm_inv",
            right_align: true,
        },
        Column {
            label: "S (cm^-1/(molec cm^-2))",
            tsv: "line_strength",
            right_align: true,
        },
        Column {
            label: "A (s^-1)",
            tsv: "einstein_a_s_inv",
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
            label: "g_low",
            tsv: "g_low",
            right_align: true,
        },
        Column {
            label: "quanta",
            tsv: "quanta",
            right_align: false,
        },
    ];

    let rows = transitions
        .iter()
        .filter(|row| range_cm_inv.contains(&row.wavenumber_cm_inv))
        .filter(|row| molecule_filter.is_none_or(|mol| row.molecule_id == mol))
        .filter(|row| isotopologue_filter.is_none_or(|iso| row.isotopologue_id == iso))
        .filter(|row| min_intensity.is_none_or(|min_s| row.line_strength >= min_s))
        .map(|row| {
            let quanta = format!(
                "{} {} -> {} {}",
                row.global_upper.trim(),
                row.local_upper.trim(),
                row.global_lower.trim(),
                row.local_lower.trim(),
            );
            vec![
                row.molecule_id.to_string(),
                row.isotopologue_id.to_string(),
                format!("{:.6}", row.wavenumber_cm_inv),
                format!("{:.3e}", row.line_strength),
                format!("{:.3e}", row.einstein_a),
                format!("{:.4}", row.lower_energy.as_wavenumber_cm_inv()),
                format!("{:.1}", row.upper_weight),
                format!("{:.1}", row.lower_weight),
                quanta.trim().to_owned(),
            ]
        })
        .collect();

    Table {
        source,
        note,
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

    use crate::args::HitranArgs;
    use crate::args::OutputFormat;

    use super::HitranSource;
    use super::IsoMeta;
    use super::{hitran_query_url, parse_iso_meta_html, resolve_source, run};

    const SAMPLE_PAR: &str = concat!(
        " 11   10.714936 2.553E-24 6.177E-06.06830.295 1282.91910.68-.019000          0 0 0          0 0 0 10  2  9        9  3  6      765321837262663020    63.0   57.0\n",
        " 11   18.577385 5.236E-20 3.443E-03.11030.480   23.79440.770.006550          0 0 0          0 0 0  1  1  0        1  0  1      766426807240783049     9.0    9.0\n",
    );

    fn temp_path(name: &str) -> PathBuf {
        let unique = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        env::temp_dir().join(format!("spectre-hitran-{name}-{unique}.par"))
    }

    #[test]
    fn resolves_hitran_sources_and_query_urls() {
        assert_eq!(
            resolve_source(OsStr::new("1")).unwrap(),
            HitranSource::GlobalIds("1".to_owned())
        );
        assert_eq!(
            resolve_source(OsStr::new("1,2,3")).unwrap(),
            HitranSource::GlobalIds("1,2,3".to_owned())
        );
        assert_eq!(
            resolve_source(OsStr::new("5:1")).unwrap(),
            HitranSource::MolIso { mol: 5, iso: 1 }
        );
        assert_eq!(
            resolve_source(OsStr::new("CO")).unwrap(),
            HitranSource::Formula("CO".to_owned())
        );
        assert_eq!(
            resolve_source(OsStr::new("./1")).unwrap(),
            HitranSource::Local(PathBuf::from("./1"))
        );
        assert_eq!(
            resolve_source(OsStr::new("water.par")).unwrap(),
            HitranSource::Local(PathBuf::from("water.par"))
        );
        assert_eq!(
            hitran_query_url("1,2", 10.0, 20.0).unwrap().as_str(),
            "https://hitran.org/lbl/api?iso_ids_list=1%2C2&numin=10&numax=20"
        );
    }

    #[test]
    fn parses_iso_meta_table_rows() {
        let html = r#"
            <h4>1: H<sub>2</sub>O</h4>
            <table class="list-table"><tbody>
            <tr><td>1</td><td>1</td><td>H<sub>2</sub><sup>16</sup>O</td><td>161</td></tr>
            <tr><td>2</td><td>2</td><td>H<sub>2</sub><sup>18</sup>O</td><td>181</td></tr>
            </tbody></table>
            <h4>5: CO</h4>
            <table class="list-table"><tbody>
            <tr><td>26</td><td>1</td><td><sup>12</sup>C<sup>16</sup>O</td><td>26</td></tr>
            </tbody></table>
        "#;
        let parsed = parse_iso_meta_html(html);
        assert_eq!(
            parsed,
            vec![
                IsoMeta {
                    global_id: 1,
                    molecule_id: 1,
                    local_id: 1,
                    molecule_formula: "H2O".to_owned(),
                    iso_formula: "H216O".to_owned(),
                },
                IsoMeta {
                    global_id: 2,
                    molecule_id: 1,
                    local_id: 2,
                    molecule_formula: "H2O".to_owned(),
                    iso_formula: "H218O".to_owned(),
                },
                IsoMeta {
                    global_id: 26,
                    molecule_id: 5,
                    local_id: 1,
                    molecule_formula: "CO".to_owned(),
                    iso_formula: "12C16O".to_owned(),
                },
            ]
        );
    }

    #[test]
    fn queries_local_par_fixture_with_wavenumber_and_intensity_filters() {
        let path = temp_path("h2o");
        fs::write(&path, SAMPLE_PAR).unwrap();

        let args = HitranArgs {
            source: path.as_os_str().to_owned(),
            min: Some(10.0),
            max: Some(20.0),
            molecule: Some(1),
            isotopologue: Some(1),
            min_intensity: Some(1e-21),
            save: None,
        };
        let mut output = Vec::new();
        run(
            &args,
            OutputFormat::Tsv,
            &crate::cache::CacheConfig::disabled(),
            &mut output,
        )
        .unwrap();
        fs::remove_file(&path).unwrap();

        let text = String::from_utf8(output).unwrap();
        assert!(text.contains("molecule_id\tisotopologue_id\twavenumber_cm_inv\tline_strength"));
        assert!(!text.contains("10.714936"));
        assert!(text.contains("1\t1\t18.577385\t5.236e-20\t3.443e-3\t23.7944\t9.0\t9.0\t0 0 0 1  1  0 -> 0 0 0 1  0  1\n"));
    }
}
