use spectre::database::lamda::LamdaData;
use spectre::database::lamda::LamdaError;

const LEVELS: &str = "\
!MOLECULE
X
!MOLECULAR WEIGHT
28.0
!NUMBER OF ENERGY LEVELS
2
!LEVEL + ENERGIES(cm^-1) + WEIGHT + J
1 1.0 1.0 0
2 3.0 3.0 1
";

fn read_lines(rows: &str) -> Result<LamdaData, LamdaError> {
    let count = rows.lines().count();
    let file = format!("{LEVELS}!NUMBER OF RADIATIVE TRANSITIONS\n{count}\n!TRANSITIONS\n{rows}");
    LamdaData::from_reader(file.as_bytes())
}

#[test]
fn reads_radiative_rows_with_optional_columns() {
    let data =
        read_lines("1 2 1 4.251e-05! comment\n2 2 1 4.251e-05 60.0\n3 2 1 4.251e-05 60.1 4.32\n")
            .unwrap();
    let upper_energy = data.levels()[1].energy.as_kelvin();
    let [derived, frequency_only, tabulated] = data.radset.as_slice() else {
        panic!("expected three radiative transitions");
    };

    assert!(data.collsets.is_empty());
    assert_eq!(data.level_index(0), None);
    assert_eq!(data.level_index(1), Some(0));
    assert_eq!(data.level_index(2), Some(1));
    assert_eq!(data.level_index(3), None);
    assert!(!derived.frequency_is_tabulated);
    assert!((derived.freq - 59.958_491_6).abs() < 1e-9);
    assert_eq!(derived.energy, upper_energy);
    assert!(frequency_only.frequency_is_tabulated);
    assert_eq!(frequency_only.freq, 60.0);
    assert_eq!(frequency_only.energy, upper_energy);
    assert!(tabulated.frequency_is_tabulated);
    assert_eq!(tabulated.freq, 60.1);
    assert_eq!(tabulated.energy, 4.32);
}

#[test]
fn reads_collisional_rates_aligned_with_temperatures() {
    let file = format!(
        "{LEVELS}\
!NUMBER OF RADIATIVE TRANSITIONS
1
!TRANSITIONS
1 2 1 4.251e-05 60.0 4.32
!NUMBER OF COLL PARTNERS
1
!COLLISIONS BETWEEN
1 H2
!NUMBER OF COLL TRANS
1
!NUMBER OF COLL TEMPS
3
!COLL TEMPS
10.0 50.0 100.0
!TRANS + UP + LOW + COLLRATES(cm^3 s^-1)
1 2 1 1.0e-11 2.5e-11 4.0e-11
"
    );
    let data = LamdaData::from_reader(file.as_bytes()).unwrap();
    let h2 = &data.collsets["H2"];
    assert_eq!(h2.temps, [10.0, 50.0, 100.0]);
    assert_eq!(h2.coll_transitions.len(), 1);
    let tr = &h2.coll_transitions[0];
    assert_eq!(tr.up, 2);
    assert_eq!(tr.low, 1);
    assert_eq!(tr.rates, [1.0e-11, 2.5e-11, 4.0e-11]);
}

#[test]
fn rejects_invalid_level_references() {
    for row in ["1 3 1 4.251e-05\n", "1 2 0 4.251e-05\n"] {
        let error = read_lines(row).unwrap_err();
        assert!(error.to_string().contains("refers to a level outside"));
    }

    let levels = LEVELS.replace("2 3.0 3.0 1", "1 3.0 3.0 1");
    let error = LamdaData::from_reader(levels.as_bytes()).unwrap_err();
    assert!(error.to_string().contains("expected level ID 2, found 1"));
}

#[test]
fn rejects_invalid_frequency_input() {
    let error = read_lines("1 1 2 4.251e-05\n").unwrap_err();
    assert!(
        error
            .to_string()
            .contains("cannot derive a positive frequency")
    );

    let error = read_lines("1 2 1 4.251e-05 missing\n").unwrap_err();
    assert!(matches!(error, LamdaError::ParseFloat(_)));
}

#[test]
fn evaluates_direct_level_sum_partition_function() {
    let data = read_lines("1 2 1 4.251e-05 60.0\n").unwrap();
    let t = 50.0;
    let expected = data.levels()[0].weight * (-data.levels()[0].energy.as_kelvin() / t).exp()
        + data.levels()[1].weight * (-data.levels()[1].energy.as_kelvin() / t).exp();
    assert!((data.partition_function(t) - expected).abs() < 1e-12);
}

#[test]
fn finds_levels_and_transitions_by_normalized_labels() {
    let file = "\
!MOLECULE
CO
!MOLECULAR WEIGHT
28.0
!NUMBER OF ENERGY LEVELS
3
!LEVEL + ENERGIES(cm^-1) + WEIGHT + J
1 0.0 1.0 0_0
2 3.845 3.0 1_0  a
3 11.535 5.0 2_0
!NUMBER OF RADIATIVE TRANSITIONS
2
!TRANS + UP + LOW + EINSTEINA(s^-1) + FREQ(GHz) + E_u(K)
1 2 1 7.203e-8 115.2712 5.53
2 3 2 6.910e-7 230.5380 16.60
";
    let data = LamdaData::from_reader(file.as_bytes()).unwrap();
    assert_eq!(data.find_level_by_label(" 1_0   a ").unwrap(), 2);
    assert_eq!(data.find_transition_by_labels("2_0", "1_0 a").unwrap(), 1);
    assert_eq!(data.find_transition_by_labels("0_0", "1_0 a").unwrap(), 0);
    assert!(matches!(
        data.find_level_by_label("9_9"),
        Err(LamdaError::LevelNotFound(_))
    ));
    assert!(matches!(
        data.find_transition_by_labels("2_0", "0_0"),
        Err(LamdaError::TransitionNotFound { .. })
    ));

    let dup = file.replace("3 11.535 5.0 2_0", "3 11.535 5.0 0_0");
    let dup_data = LamdaData::from_reader(dup.as_bytes()).unwrap();
    assert!(matches!(
        dup_data.find_level_by_label("0_0"),
        Err(LamdaError::AmbiguousLevel(_))
    ));
}
