use std::env;
use std::ffi::OsStr;
use std::fs;
use std::path::PathBuf;
use std::time::SystemTime;
use std::time::UNIX_EPOCH;

use spectre::cli::args::HitranArgs;
use spectre::cli::args::OutputFormat;
use spectre::cli::cache::CacheConfig;
use spectre::cli::hitran::HitranSource;
use spectre::cli::hitran::IsoMeta;
use spectre::cli::hitran::{hitran_query_url, parse_iso_meta_html, resolve_source, run};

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
        &CacheConfig::disabled(),
        &mut output,
    )
    .unwrap();
    fs::remove_file(&path).unwrap();

    let text = String::from_utf8(output).unwrap();
    assert!(text.contains("molecule_id\tisotopologue_id\twavenumber_cm_inv\tline_strength"));
    assert!(!text.contains("10.714936"));
    assert!(text.contains(
        "1\t1\t18.577385\t5.236e-20\t3.443e-3\t23.7944\t9.0\t9.0\t0 0 0 1  1  0 -> 0 0 0 1  0  1\n"
    ));
}
