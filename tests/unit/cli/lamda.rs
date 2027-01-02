use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::SystemTime;
use std::time::UNIX_EPOCH;

use spectre::cli::args::LamdaArgs;
use spectre::cli::args::OutputFormat;
use spectre::cli::cache::CacheConfig;
use spectre::cli::lamda::{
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
    let cache = CacheConfig::disabled();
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
