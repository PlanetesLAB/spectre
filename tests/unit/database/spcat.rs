use spectre::database::cdms;
use spectre::database::cdms::{CatalogError, FrequencyUnit};
use spectre::database::jpl;

// First record of Scorpia's NO_v0.cat.
const CDMS_NO: &str = concat!(
    "       0.6120  0.0010-16.4162 2  124.9127  4 -30517 234",
    " 1 1 2 2     1-1 2 2     ",
);

// Title and first record of Scorpia's H2O_v_jpl.dat.
const JPL_TITLE: &str = "              18005  H2O v2,2v2,v ";
const JPL_WATER: &str = concat!(
    "  207335.1934  0.7176-13.9305 3 5169.0392 21  180051404",
    "10 3 8 4    10 3 7 3     ",
);

#[test]
fn reads_cdms_fields_without_splitting_adjacent_values() {
    let lines = cdms::read(CDMS_NO.as_bytes(), FrequencyUnit::Megahertz).unwrap();
    let record = &lines[0];
    assert_eq!(record.frequency_mhz(), 0.6120);
    assert_eq!(record.frequency_uncertainty, 0.0010);
    assert_eq!(record.lgint, -16.4162);
    assert_eq!(record.degrees_of_freedom, 2);
    assert_eq!(record.lower_energy.as_wavenumber_cm_inv(), 124.9127);
    assert_eq!(record.upper_degeneracy, Some(4));
    assert_eq!(record.signed_tag, -30_517);
    assert_eq!(record.species_tag(), 30_517);
    assert_eq!(record.quantum_number_format, 234);
    assert_eq!(record.quantum_numbers, " 1 1 2 2     1-1 2 2     ");
}

#[test]
fn reads_jpl_title_and_trimmed_card_with_crlf() {
    let catalog = format!("\r\n{JPL_TITLE}\r\n{}\r\n", JPL_WATER.trim_end());
    let lines = jpl::read(catalog.as_bytes()).unwrap();
    assert_eq!(lines.len(), 1);
    let record = &lines[0];
    assert_eq!(record.frequency_unit, FrequencyUnit::Megahertz);
    assert_eq!(record.frequency_mhz(), 207_335.193_4);
    assert_eq!(record.upper_degeneracy, Some(21));
    assert_eq!(record.species_tag(), 18_005);
    assert_eq!(record.quantum_number_format, 1404);
    assert_eq!(record.quantum_numbers, "10 3 8 4    10 3 7 3");
}

#[test]
fn preserves_extended_cdms_quantum_numbers_in_wavenumber_files() {
    // Synthetic extension with seven slots per state, including encoded numbers.
    let quanta = concat!("A0 1**-1 2 3 4", "z9   0 2 3 4 5");
    let row = format!("       1.0000  0.0002 -5.0000 3    3.0000A00 -285281407{quanta}");
    let lines = cdms::read(row.as_bytes(), FrequencyUnit::WavenumberCmInv).unwrap();
    let record = &lines[0];
    assert_eq!(record.frequency, 1.0);
    assert_eq!(record.frequency_uncertainty, 0.0002);
    assert_eq!(record.frequency_unit, FrequencyUnit::WavenumberCmInv);
    assert!((record.frequency_mhz() - 29_979.245_8).abs() < 1e-9);
    assert_eq!(record.upper_degeneracy, Some(1_000));
    assert_eq!(record.quantum_numbers, quanta);

    let overflow = row.replace("A00", "***");
    let lines = cdms::read(overflow.as_bytes(), FrequencyUnit::WavenumberCmInv).unwrap();
    assert_eq!(lines[0].upper_degeneracy, None);
}

#[test]
fn treats_jpl_asterisk_digit_degeneracy_overflow_as_none() {
    // Lines 460 and 468 of JPL c084001.cat (CH2Cl2): Z91 = 3591, *33 overflows >= 3600.
    let catalog = concat!(
        "    5640.6101  0.0142 -9.5511 3  837.7610Z91  840012305831073 385  84 976 386   \n",
        "    5640.7495  0.0142 -9.5459 3  837.7613*33  840012305831073 386  84 976 387   \n",
    );
    let lines = jpl::read(catalog.as_bytes()).unwrap();
    assert_eq!(lines.len(), 2);
    assert_eq!(lines[0].upper_degeneracy, Some(3_591));
    assert_eq!(lines[1].upper_degeneracy, None);
    assert_eq!(lines[1].species_tag(), 84_001);

    let invalid = catalog.replace("*33", "*ab");
    let error = jpl::read(invalid.as_bytes()).unwrap_err();
    assert!(matches!(
        error,
        CatalogError::Field {
            line: 2,
            field: "GUP",
            ..
        }
    ));
}

#[test]
fn reads_published_cdms_h2nc_028528_seven_quantum_number_records() {
    // Verbatim rows 1, 6, and 300 from published CDMS c028528.cat (H2NC, QNFMT=2357).
    let catalog = concat!(
        "   72188.3280  0.0100 -4.4969 3    0.0091  6 -285282357 1 0 1 2 2 1 3 0 0 0 1 1 1 2\r\n",
        "   72198.2110  0.0039 -5.0637 3    0.0004  2  285282357 1 0 1 2 2 1 1 0 0 0 1 2 1 2\r\n",
        "  518594.8061  0.6160 -2.1390 3   62.0614 14  285282357 7 1 6 7 7 0 7 6 1 5 6 6 0 6\r\n",
    );
    let lines = cdms::read(catalog.as_bytes(), FrequencyUnit::Megahertz).unwrap();
    assert_eq!(lines.len(), 3);

    assert!((lines[0].frequency - 72_188.328_0).abs() < 1e-12);
    assert!((lines[0].frequency_uncertainty - 0.0100).abs() < 1e-12);
    assert!((lines[0].lgint - (-4.4969)).abs() < 1e-12);
    assert_eq!(lines[0].degrees_of_freedom, 3);
    assert!((lines[0].lower_energy.as_wavenumber_cm_inv() - 0.0091).abs() < 1e-12);
    assert_eq!(lines[0].upper_degeneracy, Some(6));
    assert_eq!(lines[0].signed_tag, -28_528);
    assert_eq!(lines[0].species_tag(), 28_528);
    assert_eq!(lines[0].quantum_number_format, 2357);
    assert_eq!(lines[0].quantum_numbers, " 1 0 1 2 2 1 3 0 0 0 1 1 1 2");

    assert!((lines[1].frequency - 72_198.211_0).abs() < 1e-12);
    assert_eq!(lines[1].signed_tag, 28_528);
    assert_eq!(lines[1].upper_degeneracy, Some(2));
    assert_eq!(lines[1].quantum_numbers, " 1 0 1 2 2 1 1 0 0 0 1 2 1 2");

    assert!((lines[2].frequency - 518_594.806_1).abs() < 1e-12);
    assert_eq!(lines[2].upper_degeneracy, Some(14));
    assert_eq!(lines[2].quantum_numbers, " 7 1 6 7 7 0 7 6 1 5 6 6 0 6");
}

#[test]
fn reports_fields_on_their_original_line_numbers() {
    let catalog = format!("{JPL_TITLE}\n\n{JPL_WATER}\n{}", &JPL_WATER[..50]);
    let error = jpl::read(catalog.as_bytes()).unwrap_err();
    assert!(matches!(
        error,
        CatalogError::Field {
            line: 4,
            field: "TAG",
            ..
        }
    ));

    let catalog = format!("{CDMS_NO}\n{}", CDMS_NO.replacen("0.6120", "   NaN", 1));
    let error = cdms::read(catalog.as_bytes(), FrequencyUnit::Megahertz).unwrap_err();
    assert!(matches!(
        error,
        CatalogError::Field {
            line: 2,
            field: "FREQ",
            ..
        }
    ));
}

#[test]
fn cdms_audit_preserves_valid_rows_on_either_side_of_rejected_rows() {
    let mut catalog = format!("{CDMS_NO}\nshort row\n").into_bytes();
    catalog.extend_from_slice(b"\xff\n");
    catalog.extend_from_slice(CDMS_NO.as_bytes());

    let report = cdms::read_report(catalog.as_slice(), FrequencyUnit::Megahertz).unwrap();
    assert_eq!(report.lines.len(), 2);
    assert_eq!(report.lines[0], report.lines[1]);
    assert!(matches!(
        report.rejected.as_slice(),
        [
            CatalogError::Field {
                line: 2,
                field: "FREQ",
                ..
            },
            CatalogError::Field {
                line: 3,
                field: "record",
                ..
            }
        ]
    ));
    assert!(cdms::read(catalog.as_slice(), FrequencyUnit::Megahertz).is_err());
}

#[test]
fn reads_jpl_directory_and_cdms_partition_functions() {
    let jpl_dir = concat!(
        " 28001 CO               91 2.0369 1.9123 1.7370 1.4386 1.1429 0.8526 0.5733 4*\n",
        " 29001 C-13-O           60 2.0564 1.9318 1.7565 1.4579 1.1620 0.8712 0.5909 3*\n",
    );
    let jpl_entries = jpl::read_directory(jpl_dir.as_bytes()).unwrap();
    assert_eq!(jpl_entries.len(), 2);
    assert_eq!(jpl_entries[0].tag, 28_001);
    assert_eq!(jpl_entries[0].name, "CO");
    assert_eq!(jpl_entries[0].line_count, 91);
    assert_eq!(
        jpl_entries[0].partition_function.temperature_range(),
        (9.375, 300.0)
    );
    let q300 = jpl_entries[0].partition_function.eval(300.0).unwrap();
    assert!((q300 - 10.0_f64.powf(2.0369)).abs() < 1e-12);
    assert!(jpl_entries[0].partition_function.eval(500.0).is_err());

    let cdms_html = concat!(
        "<html><body><pre>\n",
        "tag    molecule                  #lines   lg(Q(1000)) ...\n",
        "028503 CO, v=0                     91     ---      2.2587   2.0369   1.9123   1.7370   1.4386   1.1429   0.8526   0.5733   0.3358   0.1476\n",
        "</pre></body></html>\n",
    );
    let cdms_entries = cdms::read_partition_functions(cdms_html.as_bytes()).unwrap();
    assert_eq!(cdms_entries.len(), 1);
    assert_eq!(cdms_entries[0].tag, 28_503);
    assert_eq!(cdms_entries[0].name, "CO, v=0");
    assert_eq!(cdms_entries[0].line_count, 91);
    assert_eq!(
        cdms_entries[0].partition_function.temperature_range(),
        (2.725, 500.0)
    );
    assert_eq!(cdms_entries[0].partition_function.samples().len(), 10);
    let q2725 = cdms_entries[0].partition_function.eval(2.725).unwrap();
    assert!((q2725 - 10.0_f64.powf(0.1476)).abs() < 1e-12);
}
