use std::error::Error;
use std::ffi::OsStr;
use std::fs;
use std::io::Write;
use std::ops::RangeInclusive;
use std::path::{Path, PathBuf};

use url::Url;

use spectre::database::lamda::LAMDAData;

use crate::args::nonnegative_range;
use crate::args::LamdaArgs;
use crate::args::OutputFormat;
use crate::format::{Column, Table};
use crate::http::HttpClient;

const LAMDA_HOST: &str = "home.strw.leidenuniv.nl";
const LAMDA_PREFIX: &str = "/~moldata/datafiles/";

#[derive(Debug, PartialEq, Eq)]
enum LamdaSource {
    Local(PathBuf),
    Remote(String),
}

pub fn run(
    args: &LamdaArgs,
    format: OutputFormat,
    writer: &mut impl Write,
) -> Result<(), Box<dyn Error>> {
    let range = nonnegative_range(args.min, args.max, "frequency")?;
    let (molecule, provenance) = load_source(&args.source, args.save.as_deref())?;

    let mut partner_names: Vec<&str> = molecule.collsets.keys().map(String::as_str).collect();
    partner_names.sort_unstable();
    let partner_summary = if partner_names.is_empty() {
        "none".to_owned()
    } else {
        partner_names.join(", ")
    };
    let source = format!(
        "LAMDA ({}, {provenance}; partners: {partner_summary})",
        molecule.name
    );

    let table = if args.partners {
        build_partners_table(source, &molecule, &partner_names)
    } else {
        build_transitions_table(source, &molecule, &range)
    };
    table.write(format, writer)?;
    Ok(())
}

fn resolve_source(source: &OsStr) -> Result<LamdaSource, Box<dyn Error>> {
    if let Some(text) = source.to_str() {
        if text.starts_with("https://") || text.starts_with("http://") {
            return Ok(LamdaSource::Remote(text.to_owned()));
        }
        if let Some(url) = lamda_dataset_url(text)
            && !Path::new(source).try_exists()?
        {
            return Ok(LamdaSource::Remote(url));
        }
    }
    Ok(LamdaSource::Local(PathBuf::from(source)))
}

fn load_source(
    source: &OsStr,
    save_path: Option<&Path>,
) -> Result<(LAMDAData, String), Box<dyn Error>> {
    match resolve_source(source)? {
        LamdaSource::Remote(url) => {
            let (molecule, bytes) = download_lamda(&url)?;
            if let Some(path) = save_path {
                fs::write(path, &bytes)?;
            }
            Ok((molecule, url))
        }
        LamdaSource::Local(path) => {
            if save_path.is_some() {
                return Err("--save is only supported when downloading a remote LAMDA dataset".into());
            }
            let provenance = path.display().to_string();
            let molecule = LAMDAData::from_path(&path)?;
            Ok((molecule, provenance))
        }
    }
}

fn lamda_dataset_url(input: &str) -> Option<String> {
    if input.is_empty() || input.starts_with('.') || input.contains("..") {
        return None;
    }
    let stem = input.strip_suffix(".dat").unwrap_or(input);
    if stem.is_empty()
        || !stem
            .bytes()
            .all(|byte| byte.is_ascii_alphanumeric() || matches!(byte, b'_' | b'-' | b'+' | b'@'))
    {
        return None;
    }
    Some(format!("https://{LAMDA_HOST}{LAMDA_PREFIX}{stem}.dat"))
}

fn download_lamda(source: &str) -> Result<(LAMDAData, Vec<u8>), Box<dyn Error>> {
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
    let bytes = HttpClient::new()?.get_bytes(&url)?;
    let molecule = LAMDAData::from_reader(bytes.as_slice())
        .map_err(|error| format!("{url}: {error}"))?;
    Ok((molecule, bytes))
}

fn build_transitions_table(
    source: String,
    molecule: &LAMDAData,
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
        columns,
        rows,
    }
}

fn build_partners_table(source: String, molecule: &LAMDAData, partner_names: &[&str]) -> Table {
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

    use super::{lamda_dataset_url, run};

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
            ("co", "https://home.strw.leidenuniv.nl/~moldata/datafiles/co.dat"),
            ("13co.dat", "https://home.strw.leidenuniv.nl/~moldata/datafiles/13co.dat"),
            ("hco+", "https://home.strw.leidenuniv.nl/~moldata/datafiles/hco+.dat"),
            (
                "o-h2o@daniel",
                "https://home.strw.leidenuniv.nl/~moldata/datafiles/o-h2o@daniel.dat",
            ),
        ] {
            assert_eq!(lamda_dataset_url(input).as_deref(), Some(expected));
        }

        for local in ["./co.dat", "data/co.dat", "../co.dat", "molecule.inp", ""] {
            assert_eq!(lamda_dataset_url(local), None);
        }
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
        let mut output = Vec::new();
        run(&args, OutputFormat::Tsv, &mut output).unwrap();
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
        run(&partner_args, OutputFormat::Tsv, &mut partner_output).unwrap();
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
        assert!(run(&save_args, OutputFormat::Tsv, &mut sink).is_err());

        fs::remove_file(&path).unwrap();
    }
}
