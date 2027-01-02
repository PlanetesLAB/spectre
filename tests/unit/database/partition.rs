use spectre::database::PartitionError;
use spectre::database::PartitionFunction;

#[test]
fn sorts_samples_and_interpolates_power_law_exactly() {
    let q = PartitionFunction::new(vec![
        (300.0, 2.0 * 300.0_f64.powf(1.5)),
        (75.0, 2.0 * 75.0_f64.powf(1.5)),
        (150.0, 2.0 * 150.0_f64.powf(1.5)),
    ])
    .unwrap();

    assert_eq!(q.temperature_range(), (75.0, 300.0));
    assert_eq!(q.eval(75.0).unwrap(), 2.0 * 75.0_f64.powf(1.5));
    assert_eq!(q.eval(300.0).unwrap(), 2.0 * 300.0_f64.powf(1.5));

    let mid = q.eval(112.5).unwrap();
    let expected = 2.0 * 112.5_f64.powf(1.5);
    assert!((mid - expected).abs() / expected < 1e-12);
}

#[test]
fn rejects_invalid_tables_and_out_of_range_temperatures() {
    assert_eq!(PartitionFunction::new(vec![]), Err(PartitionError::Empty));
    assert_eq!(
        PartitionFunction::new(vec![(0.0, 10.0)]),
        Err(PartitionError::InvalidSample {
            temperature_k: 0.0,
            q: 10.0
        })
    );
    assert_eq!(
        PartitionFunction::new(vec![(10.0, 2.0), (10.0, 3.0)]),
        Err(PartitionError::DuplicateTemperature {
            temperature_k: 10.0
        })
    );

    let q = PartitionFunction::new(vec![(9.375, 3.7), (300.0, 109.1)]).unwrap();
    assert_eq!(
        q.eval(5.0),
        Err(PartitionError::OutOfRange {
            temperature_k: 5.0,
            min_k: 9.375,
            max_k: 300.0
        })
    );
    assert_eq!(
        q.eval(500.0),
        Err(PartitionError::OutOfRange {
            temperature_k: 500.0,
            min_k: 9.375,
            max_k: 300.0
        })
    );
}
