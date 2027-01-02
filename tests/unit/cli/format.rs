use spectre::cli::args::OutputFormat;
use spectre::cli::format::{Column, Table};

fn sample_table() -> Table {
    Table {
        source: "LIDA (11_15.0K.txt)".to_owned(),
        note: None,
        columns: vec![
            Column {
                label: "wavenumber (cm^-1)",
                tsv: "wavenumber_cm_inv",
                right_align: true,
            },
            Column {
                label: "absorbance",
                tsv: "absorbance",
                right_align: true,
            },
        ],
        rows: vec![
            vec!["400".to_owned(), "0.012".to_owned()],
            vec!["1200.5".to_owned(), "0.5".to_owned()],
        ],
    }
}

#[test]
fn writes_tsv_with_source_header_and_units() {
    let mut output = Vec::new();
    sample_table()
        .write(OutputFormat::Tsv, &mut output)
        .unwrap();
    let text = String::from_utf8(output).unwrap();
    assert_eq!(
        text,
        "# source: LIDA (11_15.0K.txt)\n\
         wavenumber_cm_inv\tabsorbance\n\
         400\t0.012\n\
         1200.5\t0.5\n"
    );
}

#[test]
fn writes_aligned_table_with_source_header_and_units() {
    let mut output = Vec::new();
    sample_table()
        .write(OutputFormat::Table, &mut output)
        .unwrap();
    let text = String::from_utf8(output).unwrap();
    assert_eq!(
        text,
        concat!(
            "Source: LIDA (11_15.0K.txt)\n",
            "wavenumber (cm^-1)  absorbance\n",
            "------------------  ----------\n",
            "               400       0.012\n",
            "            1200.5         0.5\n",
        )
    );
}

#[test]
fn writes_optional_resolution_note_in_table_and_tsv() {
    let mut table = sample_table();
    table.note = Some("resolved \"CO\" to \"co.dat\"".to_owned());

    let mut aligned = Vec::new();
    table.write(OutputFormat::Table, &mut aligned).unwrap();
    assert!(
        String::from_utf8(aligned)
            .unwrap()
            .starts_with("Note: resolved \"CO\" to \"co.dat\"\nSource: ")
    );

    let mut tsv = Vec::new();
    table.write(OutputFormat::Tsv, &mut tsv).unwrap();
    assert!(
        String::from_utf8(tsv)
            .unwrap()
            .starts_with("# note: resolved \"CO\" to \"co.dat\"\n# source: ")
    );
}
