use std::env;
use std::fs;
use std::time::SystemTime;
use std::time::UNIX_EPOCH;

use spectre::cli::args::LidaArgs;
use spectre::cli::args::{LidaQuantity, OutputFormat};
use spectre::cli::cache::CacheConfig;
use spectre::cli::lida::{
    lida_filename_url, match_analogues, matches_optical_quantity, parse_catalog_html,
    parse_detail_html, run,
};
use spectre::database::lida::Quantity;

#[test]
fn resolves_published_lida_filenames() {
    for (filename, quantity, expected) in [
        (
            "11_15.0K.txt",
            Quantity::Absorbance,
            "https://icedb.strw.leidenuniv.nl/spectrum/download/11/11_15.0K.txt",
        ),
        (
            "2_30.0K.txt",
            Quantity::RefractiveIndexReal,
            "https://icedb.strw.leidenuniv.nl/spectrum_nval/download/2/2_30.0K.txt",
        ),
        (
            "15_10.0K.txt",
            Quantity::RefractiveIndexImaginary,
            "https://icedb.strw.leidenuniv.nl/spectrum_nval/download/15/15_10.0K.txt",
        ),
    ] {
        assert_eq!(
            lida_filename_url(filename, quantity).as_deref(),
            Some(expected)
        );
    }
}

#[test]
fn keeps_local_paths_and_other_names_out_of_remote_lookup() {
    for input in [
        "./11_15.0K.txt",
        "data/11_15.0K.txt",
        "11_15.0.0K.txt",
        "hcooh.txt",
        "11_15.0K.txt.gz",
    ] {
        assert_eq!(lida_filename_url(input, Quantity::Absorbance), None);
    }
}

#[test]
fn parses_lida_catalog_and_detail_metadata() {
    let catalog_html = r#"
        <tr class="analogue">
          <td class="name"><a href="/data/1" class="name">Pure $\ce{HCOOH}$</a></td>
          <td><a href="/data/1">379 - 6001 @ 0.96 cm<sup>-1</sup></a></td>
          <td><a href="/data/1">Suzanne Bisschop</a></td>
        </tr>
        <tr class="analogue">
          <td class="name"><a href="/data/5" class="name">$\ce{HCOOH}$ 20% + $\ce{H2O}$ 80%</a></td>
          <td><a href="/data/5">400 - 4000 @ 0.96 cm<sup>-1</sup></a></td>
          <td><a href="/data/5">Suzanne Bisschop</a></td>
        </tr>
    "#;
    let entries = parse_catalog_html(catalog_html, Quantity::Absorbance);
    assert_eq!(entries.len(), 2);
    assert_eq!(entries[0].analogue, "Pure HCOOH");
    assert_eq!(entries[1].analogue, "HCOOH 20% + H2O 80%");
    assert_eq!(match_analogues(&entries, "HCOOH").len(), 1);
    assert_eq!(match_analogues(&entries, "H2O").len(), 1);

    let detail_html = r#"
        <h3>Paper</h3>
        <p><By>Jiao He, DOI: 10.3847/1538-4357/ac3fbb</By></p>
        <ul>
          <li>30.0 K (Warm-up N): <a href="/spectrum_nval/download/2/2_30.0K.txt">TXT</a></li>
          <li>30.0 K (Warm-up K): <a href="/spectrum_nval/download/6/6_30.0K.txt">TXT</a></li>
        </ul>
    "#;
    let detail = parse_detail_html(detail_html, Quantity::RefractiveIndexReal);
    assert_eq!(detail.citation, "Jiao He, DOI: 10.3847/1538-4357/ac3fbb");
    assert_eq!(detail.exports.len(), 2);
    assert_eq!(detail.exports[0].temperature_k, Some(30.0));
    assert_eq!(detail.exports[0].filename, "2_30.0K.txt");
    assert!(matches_optical_quantity(
        &detail.exports[0].label,
        Quantity::RefractiveIndexReal
    ));
    assert!(!matches_optical_quantity(
        &detail.exports[1].label,
        Quantity::RefractiveIndexReal
    ));
}

#[test]
fn queries_local_lida_fixture_with_wavenumber_filter() {
    let unique = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let path = env::temp_dir().join(format!("spectre-lida-test-{unique}.txt"));
    fs::write(
        &path,
        "500.0\t0.01\n1000.0\t0.15\n1500.0\t0.25\n2500.0\t0.05\n",
    )
    .unwrap();

    let args = LidaArgs {
        quantity: LidaQuantity::Absorbance,
        source: Some(path.as_os_str().to_owned()),
        min: Some(900.0),
        max: Some(1600.0),
        catalog: false,
        analogue: None,
        temp: None,
        min_temp: None,
        max_temp: None,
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
    assert_eq!(
        text,
        format!(
            "# source: LIDA ({})\n\
             wavenumber_cm_inv\tabsorbance\n\
             1000\t0.15\n\
             1500\t0.25\n",
            path.display()
        )
    );
}
