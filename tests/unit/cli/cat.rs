use std::env;
use std::ffi::OsStr;
use std::fs;
use std::path::PathBuf;
use std::time::SystemTime;
use std::time::UNIX_EPOCH;

use spectre::cli::args::{CatFrequencyUnit, OutputFormat};
use spectre::cli::args::{CdmsArgs, JplArgs};
use spectre::cli::cache::CacheConfig;
use spectre::cli::cat::CatSource;
use spectre::cli::cat::{
    cdms_tag_urls, extract_cdms_tags, jpl_tag_url, normalize_tag, parse_jpl_catdir, resolve_source,
    run_cdms_with_stderr, run_jpl,
};
use spectre::database::cdms::FrequencyUnit;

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
    assert!(out_text.contains("1.0000\t0.0002\t29979.2458\t-5.0000\t3.0000\t***\t-28528\t1407\t"));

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
