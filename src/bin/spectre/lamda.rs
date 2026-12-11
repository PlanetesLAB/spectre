use std::error::Error;
use std::ffi::OsStr;
use std::fs;
use std::io::Write;
use std::ops::RangeInclusive;
use std::path::{Path, PathBuf};

use url::Url;

use spectre::database::lamda::LamdaData;

use crate::args::LamdaArgs;
use crate::args::OutputFormat;
use crate::args::nonnegative_range;
use crate::cache::CacheConfig;
use crate::format::{Column, Table};
use crate::http::HttpClient;
use crate::suggest::{closest_matches, format_did_you_mean};

const LAMDA_HOST: &str = "home.strw.leidenuniv.nl";
const LAMDA_INDEX_URL: &str = "https://home.strw.leidenuniv.nl/~moldata/";
const LAMDA_PREFIX: &str = "/~moldata/datafiles/";

#[derive(Debug, PartialEq, Eq)]
enum LamdaSource {
    Local(PathBuf),
    Dataset { input: String, stem: String },
    Url(String),
}

struct LoadedLamda {
    molecule: LamdaData,
    provenance: String,
    note: Option<String>,
}

pub fn run(
    args: &LamdaArgs,
    format: OutputFormat,
    cache: &CacheConfig,
    writer: &mut impl Write,
) -> Result<(), Box<dyn Error>> {
    let range = nonnegative_range(args.min, args.max, "frequency")?;
    let loaded = load_source(&args.source, args.save.as_deref(), cache)?;

    let mut partner_names: Vec<&str> = loaded
        .molecule
        .collsets
        .keys()
        .map(String::as_str)
        .collect();
    partner_names.sort_unstable();
    let partner_summary = if partner_names.is_empty() {
        "none".to_owned()
    } else {
        partner_names.join(", ")
    };
    let source = format!(
        "LAMDA ({}, {}; partners: {partner_summary})",
        loaded.molecule.name, loaded.provenance
    );

    let table = if args.partners {
        build_partners_table(source, loaded.note, &loaded.molecule, &partner_names)
    } else {
        build_transitions_table(source, loaded.note, &loaded.molecule, &range)
    };
    table.write(format, writer)?;
    Ok(())
}

fn resolve_source(source: &OsStr) -> Result<LamdaSource, Box<dyn Error>> {
    if let Some(text) = source.to_str() {
        if text.starts_with("https://") || text.starts_with("http://") {
            return Ok(LamdaSource::Url(text.to_owned()));
        }
        if let Some(stem) = parse_dataset_stem(text)
            && !Path::new(source).try_exists()?
        {
            return Ok(LamdaSource::Dataset {
                input: text.to_owned(),
                stem: stem.to_owned(),
            });
        }
    }
    Ok(LamdaSource::Local(PathBuf::from(source)))
}

struct DownloadedDataset {
    molecule: LamdaData,
    bytes: Vec<u8>,
    url: String,
    stem: String,
}

fn load_source(
    source: &OsStr,
    save_path: Option<&Path>,
    cache: &CacheConfig,
) -> Result<LoadedLamda, Box<dyn Error>> {
    match resolve_source(source)? {
        LamdaSource::Dataset { input, stem } => {
            let downloaded = download_dataset(&stem, cache)?;
            if let Some(path) = save_path {
                fs::write(path, &downloaded.bytes)?;
            }
            let note = (downloaded.stem != stem)
                .then(|| format!("resolved \"{input}\" to \"{}.dat\"", downloaded.stem));
            Ok(LoadedLamda {
                molecule: downloaded.molecule,
                provenance: downloaded.url,
                note,
            })
        }
        LamdaSource::Url(url) => {
            let (molecule, bytes) = download_lamda_url(&url, cache)?;
            if let Some(path) = save_path {
                fs::write(path, &bytes)?;
            }
            Ok(LoadedLamda {
                molecule,
                provenance: url,
                note: None,
            })
        }
        LamdaSource::Local(path) => {
            if save_path.is_some() {
                return Err(
                    "--save is only supported when downloading a remote LAMDA dataset".into(),
                );
            }
            let provenance = path.display().to_string();
            let molecule = LamdaData::from_path(&path)?;
            Ok(LoadedLamda {
                molecule,
                provenance,
                note: None,
            })
        }
    }
}

fn parse_dataset_stem(input: &str) -> Option<&str> {
    if input.is_empty() || input.starts_with('.') || input.contains("..") {
        return None;
    }
    let stem = input
        .strip_suffix(".dat")
        .or_else(|| input.strip_suffix(".DAT"))
        .unwrap_or(input);
    if stem.is_empty()
        || !stem
            .bytes()
            .all(|byte| byte.is_ascii_alphanumeric() || matches!(byte, b'_' | b'-' | b'+' | b'@'))
    {
        return None;
    }
    Some(stem)
}

fn dataset_url(stem: &str) -> Result<Url, Box<dyn Error>> {
    Ok(Url::parse(&format!(
        "https://{LAMDA_HOST}{LAMDA_PREFIX}{stem}.dat"
    ))?)
}

fn download_dataset(stem: &str, cache: &CacheConfig) -> Result<DownloadedDataset, Box<dyn Error>> {
    let client = HttpClient::with_cache(cache.clone())?;
    let lower = stem.to_ascii_lowercase();
    let mut candidates = vec![lower.clone()];
    if lower != stem {
        candidates.push(stem.to_owned());
    }

    let mut last_not_found = None;
    for candidate in candidates {
        let url = dataset_url(&candidate)?;
        match client.get_bytes(&url) {
            Ok(bytes) => {
                let molecule = LamdaData::from_reader(bytes.as_slice())
                    .map_err(|error| format!("{url}: {error}"))?;
                return Ok(DownloadedDataset {
                    molecule,
                    bytes,
                    url: url.to_string(),
                    stem: candidate,
                });
            }
            Err(error) if error.is_not_found() => {
                last_not_found = Some(error);
            }
            Err(error) => return Err(error.into()),
        }
    }

    if let Ok(index_url) = Url::parse(LAMDA_INDEX_URL)
        && let Ok(index_bytes) = client.get_bytes(&index_url)
    {
        let html = String::from_utf8_lossy(&index_bytes);
        let mut datasets = extract_lamda_datasets(&html);
        let species_pages = extract_lamda_species_pages(&html);

        let base_species = stem.split_once('@').map_or(stem, |(prefix, _)| prefix);
        if let Some(page) = species_pages
            .iter()
            .find(|page| page.eq_ignore_ascii_case(base_species))
            && let Ok(page_url) = Url::parse(&format!("{LAMDA_INDEX_URL}{page}.html"))
            && let Ok(page_bytes) = client.get_bytes(&page_url)
        {
            let page_html = String::from_utf8_lossy(&page_bytes);
            datasets.extend(extract_lamda_datasets(&page_html));
            datasets.sort_unstable();
            datasets.dedup();
        }

        if let Some(exact) = datasets.iter().find(|name| name.eq_ignore_ascii_case(stem)) {
            let url = dataset_url(exact)?;
            let bytes = client.get_bytes(&url)?;
            let molecule = LamdaData::from_reader(bytes.as_slice())
                .map_err(|error| format!("{url}: {error}"))?;
            return Ok(DownloadedDataset {
                molecule,
                bytes,
                url: url.to_string(),
                stem: exact.clone(),
            });
        }

        let mut suggestion_pool: Vec<String> = datasets;
        for page in &species_pages {
            let lower_page = page.to_ascii_lowercase();
            if !suggestion_pool
                .iter()
                .any(|existing| existing.eq_ignore_ascii_case(&lower_page))
            {
                suggestion_pool.push(lower_page);
            }
        }
        let matches = closest_matches(stem, suggestion_pool.iter().map(String::as_str), 5);
        if let Some(hint) = format_did_you_mean(&matches) {
            let base = last_not_found.map_or_else(
                || format!("LAMDA dataset \"{stem}\" not found"),
                |error| error.to_string(),
            );
            return Err(format!("{base} ({hint})").into());
        }
    }

    Err(last_not_found
        .map_or_else(
            || format!("LAMDA dataset \"{stem}\" not found"),
            |error| error.to_string(),
        )
        .into())
}

fn extract_lamda_species_pages(html: &str) -> Vec<String> {
    const NON_SPECIES: [&str; 4] = ["index", "radex", "molformat", "fredrik"];
    let mut pages = Vec::new();
    let mut rest = html;
    while let Some(pos) = rest.find("href=") {
        let after = &rest[pos + "href=".len()..];
        let Some(quote) = after.chars().next().filter(|&ch| ch == '"' || ch == '\'') else {
            rest = after;
            continue;
        };
        let after_quote = &after[1..];
        let Some(end) = after_quote.find(quote) else {
            break;
        };
        let href = &after_quote[..end];
        if let Some(name) = href.strip_suffix(".html")
            && !name.contains('/')
            && !name.contains(':')
            && !NON_SPECIES
                .iter()
                .any(|skip| skip.eq_ignore_ascii_case(name))
            && parse_dataset_stem(name).is_some()
        {
            pages.push(name.to_owned());
        }
        rest = &after_quote[end + 1..];
    }
    pages.sort_unstable();
    pages.dedup();
    pages
}

fn extract_lamda_datasets(html: &str) -> Vec<String> {
    let mut datasets = Vec::new();
    let mut rest = html;
    while let Some(pos) = rest.find("datafiles/") {
        let after = &rest[pos + "datafiles/".len()..];
        if let Some(end) = after.find(['"', '\'', '<', '>', ' ']) {
            let candidate = &after[..end];
            if let Some(stem) = candidate.strip_suffix(".dat")
                && parse_dataset_stem(stem).is_some()
            {
                datasets.push(stem.to_owned());
            }
            rest = &after[end..];
        } else {
            break;
        }
    }
    datasets.sort_unstable();
    datasets.dedup();
    datasets
}

fn download_lamda_url(
    source: &str,
    cache: &CacheConfig,
) -> Result<(LamdaData, Vec<u8>), Box<dyn Error>> {
    let url = Url::parse(source)?;
    let extension = url.path().rsplit_once('.').map(|(_, extension)| extension);
    if url.scheme() != "https"
        || url.host_str() != Some(LAMDA_HOST)
        || url.port().is_some()
        || !url.username().is_empty()
        || url.password().is_some()
        || !url.path().starts_with(LAMDA_PREFIX)
        || extension != Some("dat")
    {
        return Err("expected a direct HTTPS LAMDA .dat download URL".into());
    }
    let bytes = HttpClient::with_cache(cache.clone())?.get_bytes(&url)?;
    let molecule =
        LamdaData::from_reader(bytes.as_slice()).map_err(|error| format!("{url}: {error}"))?;
    Ok((molecule, bytes))
}

fn build_transitions_table(
    source: String,
    note: Option<String>,
    molecule: &LamdaData,
    range_ghz: &RangeInclusive<f64>,
) -> Table {
    let metadata = molecule.level_metadata();
    let columns = vec![
        Column {
            label: "id",
            tsv: "id",
            right_align: true,
        },
        Column {
            label: "up",
            tsv: "up",
            right_align: true,
        },
        Column {
            label: "low",
            tsv: "low",
            right_align: true,
        },
        Column {
            label: "up_label",
            tsv: "up_label",
            right_align: false,
        },
        Column {
            label: "low_label",
            tsv: "low_label",
            right_align: false,
        },
        Column {
            label: "freq (GHz)",
            tsv: "freq_ghz",
            right_align: true,
        },
        Column {
            label: "freq_src",
            tsv: "freq_source",
            right_align: false,
        },
        Column {
            label: "einst_a (s^-1)",
            tsv: "einst_a_s_inv",
            right_align: true,
        },
        Column {
            label: "e_up (K)",
            tsv: "e_up_k",
            right_align: true,
        },
    ];

    let rows = molecule
        .radset
        .iter()
        .filter(|transition| range_ghz.contains(&transition.freq))
        .map(|transition| {
            let up_label = metadata
                .get(transition.up - 1)
                .map_or("", |level| level.label.as_str());
            let low_label = metadata
                .get(transition.low - 1)
                .map_or("", |level| level.label.as_str());
            let freq_source = if transition.frequency_is_tabulated {
                "tabulated"
            } else {
                "derived"
            };
            vec![
                transition.id.to_string(),
                transition.up.to_string(),
                transition.low.to_string(),
                up_label.to_owned(),
                low_label.to_owned(),
                format!("{:.6}", transition.freq),
                freq_source.to_owned(),
                format!("{:.4e}", transition.einst_a),
                format!("{:.4}", transition.energy),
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

fn build_partners_table(
    source: String,
    note: Option<String>,
    molecule: &LamdaData,
    partner_names: &[&str],
) -> Table {
    let columns = vec![
        Column {
            label: "partner",
            tsv: "partner",
            right_align: false,
        },
        Column {
            label: "transitions",
            tsv: "transitions",
            right_align: true,
        },
        Column {
            label: "n_temps",
            tsv: "n_temps",
            right_align: true,
        },
        Column {
            label: "t_min (K)",
            tsv: "t_min_k",
            right_align: true,
        },
        Column {
            label: "t_max (K)",
            tsv: "t_max_k",
            right_align: true,
        },
    ];

    let rows = partner_names
        .iter()
        .map(|&name| {
            let coll = &molecule.collsets[name];
            let t_min = coll
                .temps
                .iter()
                .copied()
                .reduce(f64::min)
                .map_or_else(String::new, |value| format!("{value:.1}"));
            let t_max = coll
                .temps
                .iter()
                .copied()
                .reduce(f64::max)
                .map_or_else(String::new, |value| format!("{value:.1}"));
            vec![
                name.to_owned(),
                coll.coll_transitions.len().to_string(),
                coll.temps.len().to_string(),
                t_min,
                t_max,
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
    use std::fs;
    use std::path::PathBuf;
    use std::time::SystemTime;
    use std::time::UNIX_EPOCH;

    use crate::args::LamdaArgs;
    use crate::args::OutputFormat;

    use super::{
        dataset_url, extract_lamda_datasets, extract_lamda_species_pages, parse_dataset_stem, run,
    };

    const SAMPLE_LAMDA: &str = "\
!MOLECULE
CO
!MOLECULAR WEIGHT
28.0
!NUMBER OF ENERGY LEVELS
3
!LEVEL + ENERGIES(cm^-1) + WEIGHT + J
1 0.0 1.0 0
2 3.8450334 3.0 1
3 11.5349199 5.0 2
!NUMBER OF RADIATIVE TRANSITIONS
2
!TRANS + UP + LOW + EINSTEINA(s^-1) + FREQ(GHz) + E_u(K)
1 2 1 7.203e-8 115.2712018 5.53
2 3 2 6.910e-7
!NUMBER OF COLL PARTNERS
1
!COLLISIONS BETWEEN
2 CO-pH2
!NUMBER OF COLL TRANS
1
!NUMBER OF COLL TEMPS
2
!COLL TEMPS
10.0 100.0
!TRANS + UP + LOW + COLLRATES(cm^3 s^-1)
1 2 1 3.3e-11 3.9e-11
";

    fn temp_path(name: &str) -> PathBuf {
        let unique = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        env::temp_dir().join(format!("spectre-lamda-{name}-{unique}.dat"))
    }

    #[test]
    fn resolves_lamda_dataset_names_and_keeps_paths_local() {
        for (input, expected) in [
            (
                "co",
                "https://home.strw.leidenuniv.nl/~moldata/datafiles/co.dat",
            ),
            (
                "CO",
                "https://home.strw.leidenuniv.nl/~moldata/datafiles/co.dat",
            ),
            (
                "13co.dat",
                "https://home.strw.leidenuniv.nl/~moldata/datafiles/13co.dat",
            ),
            (
                "HCO+.DAT",
                "https://home.strw.leidenuniv.nl/~moldata/datafiles/hco+.dat",
            ),
            (
                "o-h2o@daniel",
                "https://home.strw.leidenuniv.nl/~moldata/datafiles/o-h2o@daniel.dat",
            ),
        ] {
            let stem = parse_dataset_stem(input).unwrap();
            assert_eq!(
                dataset_url(&stem.to_ascii_lowercase()).unwrap().as_str(),
                expected
            );
        }

        for local in ["./co.dat", "data/co.dat", "../co.dat", "molecule.inp", ""] {
            assert_eq!(parse_dataset_stem(local), None);
        }
    }

    #[test]
    fn extracts_dataset_stems_from_lamda_index_html() {
        let html = r#"
            <a href="CO.html">CO</a>
            <a href="SO2.html">SO2</a>
            <a href="radex.html">RADEX</a>
            <a href="datafiles/co.dat">CO</a>
            <a href="datafiles/so2@highT.dat">SO2</a>
            <a href="datafiles/co.dat">duplicate</a>
            <a href="datafiles/readme.txt">ignored</a>
        "#;
        assert_eq!(extract_lamda_datasets(html), vec!["co", "so2@highT"]);
        assert_eq!(extract_lamda_species_pages(html), vec!["CO", "SO2"]);
    }

    #[test]
    fn queries_local_lamda_transitions_and_partners() {
        let path = temp_path("co");
        fs::write(&path, SAMPLE_LAMDA).unwrap();

        let args = LamdaArgs {
            source: path.as_os_str().to_owned(),
            min: Some(100.0),
            max: Some(300.0),
            partners: false,
            save: None,
        };
        let cache = crate::cache::CacheConfig::disabled();
        let mut output = Vec::new();
        run(&args, OutputFormat::Tsv, &cache, &mut output).unwrap();
        let text = String::from_utf8(output).unwrap();
        assert!(text.contains("LAMDA (CO,"));
        assert!(text.contains("partners: p-H2"));
        assert!(text.contains("1\t2\t1\t1\t0\t115.271202\ttabulated\t7.2030e-8\t5.5300\n"));
        assert!(text.contains("2\t3\t2\t2\t1\t230.536998\tderived\t6.9100e-7\t"));

        let partner_args = LamdaArgs {
            source: path.as_os_str().to_owned(),
            min: None,
            max: None,
            partners: true,
            save: None,
        };
        let mut partner_output = Vec::new();
        run(
            &partner_args,
            OutputFormat::Tsv,
            &cache,
            &mut partner_output,
        )
        .unwrap();
        let partner_text = String::from_utf8(partner_output).unwrap();
        assert!(partner_text.contains("partner\ttransitions\tn_temps\tt_min_k\tt_max_k\n"));
        assert!(partner_text.contains("p-H2\t1\t2\t10.0\t100.0\n"));

        let save_args = LamdaArgs {
            source: path.as_os_str().to_owned(),
            min: None,
            max: None,
            partners: false,
            save: Some(temp_path("unused")),
        };
        let mut sink = Vec::new();
        assert!(run(&save_args, OutputFormat::Tsv, &cache, &mut sink).is_err());

        fs::remove_file(&path).unwrap();
    }
}
