use planetes_ext::types::RVector;

use spectre::spectrum::EchelleMergeOptions;
use spectre::spectrum::MergeWeighting;
use spectre::spectrum::merge_echelle_orders;
use spectre::spectrum::{ExtrapolationMode, FluxUnit, SpectralUnit, SpectrumError};
use spectre::spectrum::{SpectralAxis, Spectrum};

#[test]
fn blaze_correction_scales_flux_and_uncertainty_and_masks_low_throughput_wings() {
    let axis = SpectralAxis::from_centers(
        RVector::from_vec(vec![2.00, 2.01, 2.02, 2.03, 2.04]),
        SpectralUnit::Micrometer,
    )
    .unwrap();
    let blaze = RVector::from_vec(vec![0.05, 0.5, 1.0, 0.5, 0.0]);
    let true_flux = 10.0;
    let raw_flux = blaze.mapv(|b| b * true_flux);
    let raw_unc = RVector::from_elem(5, 0.2);

    let spec = Spectrum::new(axis, raw_flux, FluxUnit::Jy)
        .unwrap()
        .with_uncertainty(raw_unc)
        .unwrap();

    let corr = spec.correct_blaze(&blaze, 0.1).unwrap();
    assert!(corr.is_masked(0));
    assert!(!corr.is_masked(1));
    assert!(!corr.is_masked(2));
    assert!(!corr.is_masked(3));
    assert!(corr.is_masked(4));
    assert!((corr.flux()[1] - 10.0).abs() < 1e-12);
    assert!((corr.flux()[2] - 10.0).abs() < 1e-12);
    assert!((corr.uncertainty().unwrap()[1] - 0.4).abs() < 1e-12);
    assert!((corr.uncertainty().unwrap()[2] - 0.2).abs() < 1e-12);

    assert!(matches!(
        spec.correct_blaze(&RVector::from_vec(vec![1.0, 1.0]), 0.1),
        Err(SpectrumError::LengthMismatch { field: "blaze", .. })
    ));
}

#[test]
fn merges_overlapping_echelle_orders_with_inverse_variance_and_scale_matching() {
    // Two overlapping echelle orders on exact unit bins:
    // Order 1: edges [10, 11, 12, 13, 14] (bins 10-14), sigma = 0.1
    // Order 2: edges [12, 13, 14, 15, 16] (bins 12-16), sigma = 0.3
    let ax1 = SpectralAxis::from_edges(
        RVector::from_vec(vec![10.0, 11.0, 12.0, 13.0, 14.0]),
        SpectralUnit::Micrometer,
    )
    .unwrap();
    let ax2 = SpectralAxis::from_edges(
        RVector::from_vec(vec![12.0, 13.0, 14.0, 15.0, 16.0]),
        SpectralUnit::Micrometer,
    )
    .unwrap();
    let target = SpectralAxis::from_edges(
        RVector::from_vec(vec![10.0, 11.0, 12.0, 13.0, 14.0, 15.0, 16.0]),
        SpectralUnit::Micrometer,
    )
    .unwrap();

    let o1 = Spectrum::new(
        ax1,
        RVector::from_vec(vec![10.0, 10.0, 10.0, 10.0]),
        FluxUnit::Jy,
    )
    .unwrap()
    .with_uncertainty(RVector::from_elem(4, 0.1))
    .unwrap();
    let o2 = Spectrum::new(
        ax2.clone(),
        RVector::from_vec(vec![12.0, 12.0, 12.0, 12.0]),
        FluxUnit::Jy,
    )
    .unwrap()
    .with_uncertainty(RVector::from_elem(4, 0.3))
    .unwrap();

    // Pure inverse-variance merge without scale matching:
    // Overlap bins (indices 2, 3): w1 = 100, w2 = 1/0.09 = 11.111..., F = (1000 + 133.333)/111.111 = 10.2.
    let merged =
        merge_echelle_orders(&[&o1, &o2], &target, EchelleMergeOptions::default()).unwrap();
    assert!((merged.flux()[0] - 10.0).abs() < 1e-12);
    assert!((merged.flux()[2] - 10.2).abs() < 1e-12);
    assert!((merged.flux()[3] - 10.2).abs() < 1e-12);
    assert!((merged.flux()[5] - 12.0).abs() < 1e-12);
    let expected_unc = (1.0_f64 / (100.0 + 1.0 / 0.09)).sqrt();
    assert!((merged.uncertainty().unwrap()[2] - expected_unc).abs() < 1e-12);

    // With overlap scale matching, order 2 (offset by 0.8x) is rescaled by 1.25x to match order 1.
    let o2_scaled = Spectrum::new(
        ax2,
        RVector::from_vec(vec![8.0, 8.0, 8.0, 8.0]),
        FluxUnit::Jy,
    )
    .unwrap()
    .with_uncertainty(RVector::from_elem(4, 0.24))
    .unwrap();
    let aligned = merge_echelle_orders(
        &[&o1, &o2_scaled],
        &target,
        EchelleMergeOptions {
            weighting: MergeWeighting::InverseVariance,
            match_overlap_scales: true,
            extrapolation: ExtrapolationMode::NanFill,
        },
    )
    .unwrap();
    for i in 0..aligned.len() {
        assert!(
            (aligned.flux()[i] - 10.0).abs() < 1e-12,
            "bin {i} flux = {}",
            aligned.flux()[i]
        );
    }
    // Order 2's rescaled uncertainty is 0.24 * 1.25 = 0.3 -> same combined overlap uncertainty.
    assert!((aligned.uncertainty().unwrap()[2] - expected_unc).abs() < 1e-12);
    assert!((aligned.uncertainty().unwrap()[5] - 0.3).abs() < 1e-12);
}

#[test]
fn handles_gapped_echelle_orders_with_nan_zero_and_truncate_extrapolation() {
    let ax1 = SpectralAxis::from_edges(
        RVector::from_vec(vec![1.0, 2.0, 3.0]),
        SpectralUnit::Micrometer,
    )
    .unwrap();
    let ax2 = SpectralAxis::from_edges(
        RVector::from_vec(vec![4.0, 5.0, 6.0]),
        SpectralUnit::Micrometer,
    )
    .unwrap();
    let target = SpectralAxis::from_edges(
        RVector::from_vec(vec![1.0, 2.0, 3.0, 4.0, 5.0, 6.0]),
        SpectralUnit::Micrometer,
    )
    .unwrap();

    let o1 = Spectrum::new(ax1, RVector::from_vec(vec![2.0, 2.0]), FluxUnit::Jy).unwrap();
    let o2 = Spectrum::new(ax2, RVector::from_vec(vec![5.0, 5.0]), FluxUnit::Jy).unwrap();

    let nan_fill =
        merge_echelle_orders(&[&o1, &o2], &target, EchelleMergeOptions::default()).unwrap();
    assert_eq!(nan_fill.len(), 5);
    assert!(nan_fill.is_masked(2));

    let zero_fill = merge_echelle_orders(
        &[&o1, &o2],
        &target,
        EchelleMergeOptions {
            extrapolation: ExtrapolationMode::ZeroFill,
            ..EchelleMergeOptions::default()
        },
    )
    .unwrap();
    assert!(!zero_fill.is_masked(2));
    assert!((zero_fill.flux()[2]).abs() < 1e-15);

    let truncated = merge_echelle_orders(
        &[&o1, &o2],
        &target,
        EchelleMergeOptions {
            extrapolation: ExtrapolationMode::Truncate,
            ..EchelleMergeOptions::default()
        },
    )
    .unwrap();
    assert_eq!(truncated.len(), 4);
    assert!((truncated.flux()[0] - 2.0).abs() < 1e-15);
    assert!((truncated.flux()[3] - 5.0).abs() < 1e-15);
}
