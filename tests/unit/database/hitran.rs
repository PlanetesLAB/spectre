use spectre::database::hitran::HitranError;
use spectre::database::hitran::{read, read_partition_function, transitions};

// First water line in Astroquery's HITRAN test data.
const WATER: &str = concat!(
    " 11    0.072059 2.043E-30 5.088E-12.09190.391 1922.82910.760.003700",
    "          0 1 0          0 1 0  4  2  2        5  1  5      ",
    "5545533321287120 7     9.0   11.0",
);

#[test]
fn reads_all_fields_from_a_published_record() {
    let lines = read(WATER.as_bytes()).unwrap();
    let line = &lines[0];
    assert_eq!((line.molecule_id, line.isotopologue_id), (1, 1));
    assert_eq!(
        (line.wavenumber_cm_inv, line.line_strength, line.einstein_a),
        (0.072_059, 2.043e-30, 5.088e-12)
    );
    assert_eq!(
        (line.gamma_air, line.gamma_self, line.n_air, line.delta_air),
        (0.0919, 0.391, 0.76, 0.003_700)
    );
    assert_eq!(line.lower_energy.as_wavenumber_cm_inv(), 1922.8291);
    assert_eq!(
        (&*line.global_upper, &*line.global_lower),
        ("          0 1 0", "          0 1 0")
    );
    assert_eq!(
        (&*line.local_upper, &*line.local_lower),
        ("  4  2  2      ", "  5  1  5      ")
    );
    assert_eq!(
        (&*line.uncertainty_indices, &*line.reference_indices),
        ("554553", "3321287120 7")
    );
    assert_eq!(
        (line.line_mixing_flag, line.upper_weight, line.lower_weight),
        (' ', 9.0, 11.0)
    );
}

#[test]
fn decodes_extended_isotopologues_and_reports_bad_rows() {
    let co2 = format!(
        "\r\n 20{}\r\n 2A{}\r\n 2B{}\r\nshort\r\n",
        &WATER[3..],
        &WATER[3..],
        &WATER[3..]
    );
    let mut lines = transitions(co2.as_bytes());
    for id in 10..=12 {
        let line = lines.next().unwrap().unwrap();
        assert_eq!((line.molecule_id, line.isotopologue_id), (2, id));
    }
    assert!(matches!(
        lines.next(),
        Some(Err(HitranError::Record { line: 5 }))
    ));
    assert!(lines.next().is_none());

    let invalid = WATER.replacen("0.072059", "     NaN", 1);
    assert!(matches!(
        read(invalid.as_bytes()),
        Err(HitranError::Field {
            line: 1,
            field: "wavenumber",
            ..
        })
    ));
}

#[test]
fn reads_tips_partition_function_table() {
    // Excerpt from published HITRAN q1.txt (H2^16O).
    let tips = concat!(
        "   1                       1.00000\n",
        "   5                       1.00968\n",
        "  10                       1.32837\n",
    );
    let q = read_partition_function(tips.as_bytes()).unwrap();
    assert_eq!(q.temperature_range(), (1.0, 10.0));
    assert_eq!(q.eval(5.0).unwrap(), 1.00968);
    assert!(q.eval(7.5).unwrap() > 1.00968 && q.eval(7.5).unwrap() < 1.32837);
    assert!(q.eval(11.0).is_err());

    let bad = "1 1.0\nbad 2.0\n";
    assert!(matches!(
        read_partition_function(bad.as_bytes()),
        Err(HitranError::Field {
            line: 2,
            field: "T",
            ..
        })
    ));
}
