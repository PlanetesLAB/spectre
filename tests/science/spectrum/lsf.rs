use planetes_ext::types::RVector;

use crate::usize_to_f64;
use spectre::spectrum::GaussianLsf;
use spectre::spectrum::LsfAxis;
use spectre::spectrum::TabulatedLsf;
use spectre::spectrum::{FluxUnit, SpectralUnit, SpectrumError};
use spectre::spectrum::{SpectralAxis, Spectrum};

#[test]
fn tabulated_gaussian_lsf_matches_analytic_gaussian_smoothing() {
    let n = 201;
    let x = RVector::from_shape_fn(n, |i| 2.0 + 0.001 * usize_to_f64(i));
    let sigma_line = 0.006;
    let x0 = 2.1;
    let flux = x.mapv(|lam| (-0.5 * ((lam - x0) / sigma_line).powi(2)).exp());
    let unc = RVector::from_elem(n, 0.05);
    let axis = SpectralAxis::from_centers(x, SpectralUnit::Micrometer).unwrap();
    let spec = Spectrum::new(axis, flux, FluxUnit::Jy)
        .unwrap()
        .with_uncertainty(unc)
        .unwrap();

    let sigma_lsf = 0.01;
    let lsf_n = 101;
    let lsf_x = RVector::from_shape_fn(lsf_n, |i| -0.05 + 0.001 * usize_to_f64(i));
    let lsf_p = lsf_x.mapv(|dx| (-0.5 * (dx / sigma_lsf).powi(2)).exp());
    let tab = TabulatedLsf::from_offsets(lsf_x, lsf_p).unwrap();

    let analytic = spec
        .smooth_gaussian(GaussianLsf::ConstantSigma(sigma_lsf))
        .unwrap();
    let tabulated = spec.smooth_tabulated(&tab).unwrap();

    for i in 20..(n - 20) {
        assert!(
            (tabulated.flux()[i] - analytic.flux()[i]).abs() < 1e-3,
            "flux mismatch at {i}: {} vs {}",
            tabulated.flux()[i],
            analytic.flux()[i]
        );
        let u_a = analytic.uncertainty().unwrap()[i];
        let u_t = tabulated.uncertainty().unwrap()[i];
        assert!(
            (u_t - u_a).abs() < 1e-3,
            "unc mismatch at {i}: {u_t} vs {u_a}"
        );
    }
}

#[test]
fn asymmetric_velocity_lsf_preserves_red_wing_orientation_on_wavelength_and_frequency() {
    // Asymmetric LSF with peak at 0 km/s and a red wing extending to +30 km/s (none on blue).
    let dv = RVector::from_vec(vec![-5.0, 0.0, 10.0, 20.0, 30.0]);
    let prof = RVector::from_vec(vec![0.0, 1.0, 0.6, 0.25, 0.0]);
    let lsf = TabulatedLsf::from_velocity_kms(dv, prof).unwrap();
    assert_eq!(lsf.axis(), LsfAxis::VelocityKms);

    // Wavelength axis centered at 2.0 um with a delta line at index 50.
    let n = 101;
    let lam = RVector::from_shape_fn(n, |i| {
        2.0 * (1.0 + (usize_to_f64(i) - 50.0) * 1.0 / 299_792.458)
    });
    let mut flux = RVector::zeros(n);
    flux[50] = 1.0;
    let lam_spec = Spectrum::new(
        SpectralAxis::from_centers(lam, SpectralUnit::Micrometer).unwrap(),
        flux.clone(),
        FluxUnit::Jy,
    )
    .unwrap();
    let conv_lam = lam_spec.smooth_tabulated(&lsf).unwrap();
    // Red wing (+10 km/s) must appear at longer wavelength (index > 50), not shorter (< 50).
    assert!(conv_lam.flux()[60] > conv_lam.flux()[40]);
    assert!(conv_lam.flux()[60] > 0.0);
    assert!(conv_lam.flux()[40].abs() < 1e-12);

    // Frequency axis centered at 230 GHz with a delta line at index 50.
    let freq = RVector::from_shape_fn(n, |i| {
        230.0 * (1.0 + (usize_to_f64(i) - 50.0) * 1.0 / 299_792.458)
    });
    let freq_spec = Spectrum::new(
        SpectralAxis::from_centers(freq, SpectralUnit::GHz).unwrap(),
        flux,
        FluxUnit::Jy,
    )
    .unwrap();
    let conv_freq = freq_spec.smooth_tabulated(&lsf).unwrap();
    // Red wing (+10 km/s) must appear at LOWER frequency (index < 50), not higher (> 50).
    assert!(conv_freq.flux()[40] > conv_freq.flux()[60]);
    assert!(conv_freq.flux()[40] > 0.0);
    assert!(conv_freq.flux()[60].abs() < 1e-12);
}

#[test]
fn validates_tabulated_lsf_inputs_and_accepts_descending_offsets() {
    let desc_x = RVector::from_vec(vec![2.0, 0.0, -2.0]);
    let p = RVector::from_vec(vec![0.0, 4.0, 0.0]);
    let lsf = TabulatedLsf::from_offsets(desc_x, p).unwrap();
    assert!((lsf.evaluate(0.0) - 0.5).abs() < 1e-15);
    assert!((lsf.evaluate(1.0) - 0.25).abs() < 1e-15);
    assert!(lsf.evaluate(3.0).abs() < 1e-15);

    assert!(matches!(
        TabulatedLsf::from_offsets(RVector::from_vec(vec![0.0]), RVector::from_vec(vec![1.0])),
        Err(SpectrumError::InvalidLsf(_))
    ));
    assert!(matches!(
        TabulatedLsf::from_offsets(
            RVector::from_vec(vec![-1.0, 0.0, 1.0]),
            RVector::from_vec(vec![0.0, -1.0, 0.0]),
        ),
        Err(SpectrumError::InvalidLsf(_))
    ));
}
