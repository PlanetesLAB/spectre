use spectre::cli::args::OutputFormat;
use spectre::cli::splatalogue::{build_table, parse_linelists, parse_response, resolve_species};

#[test]
fn resolves_species_names_ids_and_suggests_close_matches() {
    let (ids, note) = resolve_species("204,4").unwrap();
    assert_eq!(ids, vec!["204", "4"]);
    assert_eq!(note, None);

    let (co_ids, co_note) = resolve_species("CO").unwrap();
    assert!(co_ids.contains(&"204".to_owned()));
    assert!(co_note.unwrap().contains("resolved species \"CO\""));

    let err = resolve_species("Formldehyde").unwrap_err().to_string();
    assert!(err.contains("did you mean:"));
    assert!(err.contains("Formaldehyde"));
}

#[test]
fn validates_linelist_names_with_suggestions() {
    let flags = parse_linelists(&["cdms".to_owned(), "jpl".to_owned()]).unwrap();
    assert!(flags.cdms && flags.jpl && !flags.lovas);

    let err = parse_linelists(&["cdm".to_owned()])
        .unwrap_err()
        .to_string();
    assert!(err.contains("did you mean: cdms?"));
}

#[test]
fn parses_splatalogue_json_fixture_and_formats_linelist_column() {
    let payload = br#"[
        {
            "species_id": 204,
            "name": "CO <font color=\"red\">v = 0</font>",
            "chemical_name": "Carbon Monoxide",
            "resolved_QNs": "1-0",
            "linelist": "CDMS",
            "orderedfreq": 115271.2018,
            "aij": -7.14246,
            "intintensity": "-5.0105",
            "lower_state_energy_K": 0.0,
            "upper_state_energy_K": 5.53211,
            "upperStateDegen": "3"
        },
        {
            "species_id": null,
            "name": null,
            "chemical_name": null,
            "linelist": null
        }
    ]"#;
    let rows = parse_response(payload).unwrap();
    assert_eq!(rows.len(), 1);

    let mut output = Vec::new();
    build_table("Splatalogue (fixture)".to_owned(), None, &rows)
        .write(OutputFormat::Tsv, &mut output)
        .unwrap();
    let text = String::from_utf8(output).unwrap();
    assert!(text.contains("species\tchemical_name\tfreq_mhz\tquanta\tlinelist\t"));
    assert!(text.contains(
        "CO v = 0\tCarbon Monoxide\t115271.2018\t1-0\tCDMS\t-7.14246\t-5.0105\t0.0000\t5.5321\t3\n"
    ));
}
