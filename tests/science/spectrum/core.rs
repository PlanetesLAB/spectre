use planetes_ext::types::{BVector, RVector};

use spectre::spectrum::stitch_spectra;
use spectre::spectrum::{
    BaselineModel, DopplerConvention, ExtrapolationMode, FluxUnit, GaussianLsf, SpectralUnit,
    SpectrumError,
};
use spectre::spectrum::{SpectralAxis, SpectralCoord, Spectrum};

#[test]
fn matches_doppler_radio_optical_and_relativistic_benchmarks() {
    // 12CO J=1-0 rest frequency 115.27120 GHz, measured 115.2832 GHz.
    let rest = SpectralCoord::from_ghz(115.271_20).unwrap();
    let measured = SpectralCoord::from_ghz(115.283_2).unwrap();

    let v_radio = measured
        .to_unit(
            SpectralUnit::KilometersPerSecond,
            Some(rest),
            Some(DopplerConvention::Radio),
        )
        .unwrap();
    assert!((v_radio.value() - (-31.209_092_088_918_45)).abs() < 1e-11);

    let v_optical = measured
        .to_unit(
            SpectralUnit::KilometersPerSecond,
            Some(rest),
            Some(DopplerConvention::Optical),
        )
        .unwrap();
    assert!((v_optical.value() - (-31.205_843_488_037_6)).abs() < 1e-11);

    let v_rel = measured
        .to_unit(
            SpectralUnit::KilometersPerSecond,
            Some(rest),
            Some(DopplerConvention::Relativistic),
        )
        .unwrap();
    assert!((v_rel.value() - (-31.207_467_619_402_163)).abs() < 1e-11);

    // Velocity -> frequency and wavelength under relativistic convention (1250 km/s).
    let vel = SpectralCoord::from_kms(1250.0).unwrap();
    let f_rel = vel
        .to_unit(
            SpectralUnit::GHz,
            Some(rest),
            Some(DopplerConvention::Relativistic),
        )
        .unwrap();
    assert!((f_rel.value() - 114.791_568_669_935_88).abs() < 1e-10);

    let lam_rel = vel
        .to_unit(
            SpectralUnit::Millimeter,
            Some(rest),
            Some(DopplerConvention::Relativistic),
        )
        .unwrap();
    assert!((lam_rel.value() - 2.611_624_368_179_892_3).abs() < 1e-12);

    // Domain errors.
    assert!(
        DopplerConvention::Radio
            .velocity_mps_to_freq(3.0e8, rest.to_hz(None, None).unwrap())
            .is_err()
    );
    assert!(
        DopplerConvention::Optical
            .velocity_mps_to_freq(-3.0e8, rest.to_hz(None, None).unwrap())
            .is_err()
    );
    assert!(
        DopplerConvention::Relativistic
            .velocity_mps_to_freq(3.0e8, rest.to_hz(None, None).unwrap())
            .is_err()
    );
}

#[test]
fn computes_bin_edges_widths_and_converts_frequency_wavelength_wavenumber() {
    // Non-uniform centers: [100, 102, 106] GHz -> edges [99, 101, 104, 108], widths [2, 3, 4].
    let axis = SpectralAxis::from_centers(
        RVector::from_vec(vec![100.0, 102.0, 106.0]),
        SpectralUnit::GHz,
    )
    .unwrap();
    assert!(axis.is_ascending());
    let edges = axis.bin_edges().unwrap();
    assert_eq!(edges.as_slice().unwrap(), &[99.0, 101.0, 104.0, 108.0]);
    let widths = axis.channel_widths().unwrap();
    assert_eq!(widths.as_slice().unwrap(), &[2.0, 3.0, 4.0]);

    // Converting ascending GHz to micrometer produces a strictly descending wavelength axis.
    let um_axis = axis.to_unit(SpectralUnit::Micrometer, None, None).unwrap();
    assert!(!um_axis.is_ascending());
    let wn_axis = um_axis.to_unit(SpectralUnit::InvCm, None, None).unwrap();
    assert!(wn_axis.is_ascending());
    let back_ghz = wn_axis.to_unit(SpectralUnit::GHz, None, None).unwrap();
    for (a, b) in axis.values().iter().zip(back_ghz.values().iter()) {
        assert!((a - b).abs() < 1e-11);
    }

    // Explicit bin edges are preserved and transformed cleanly.
    let edge_axis = SpectralAxis::from_edges(
        RVector::from_vec(vec![1.0, 2.0, 4.0]),
        SpectralUnit::Micrometer,
    )
    .unwrap();
    assert_eq!(edge_axis.values().as_slice().unwrap(), &[1.5, 3.0]);
    assert_eq!(
        edge_axis.bin_edges().unwrap().as_slice().unwrap(),
        &[1.0, 2.0, 4.0]
    );
    assert_eq!(
        edge_axis.channel_widths().unwrap().as_slice().unwrap(),
        &[1.0, 2.0]
    );
}

#[test]
fn constructs_validates_slices_and_reorders_spectrum() {
    let rest = SpectralCoord::from_ghz(230.538).unwrap();
    let axis = SpectralAxis::from_centers(
        RVector::from_vec(vec![230.542, 230.540, 230.538, 230.536]),
        SpectralUnit::GHz,
    )
    .unwrap()
    .with_rest(rest, DopplerConvention::Radio)
    .unwrap();

    let flux = RVector::from_vec(vec![0.1, 1.5, f64::NAN, 0.2]);
    let sigma = RVector::from_vec(vec![0.02, 0.02, 0.02, 0.02]);
    let mask = BVector::from_vec(vec![false, false, false, true]);

    let spec = Spectrum::new(axis, flux, FluxUnit::JyPerBeam)
        .unwrap()
        .with_uncertainty(sigma)
        .unwrap()
        .with_mask(mask)
        .unwrap();

    assert!(!spec.spectral_axis().is_ascending());
    assert!(!spec.is_masked(0));
    assert!(spec.is_masked(2)); // NaN flux counts as masked.
    assert!(spec.is_masked(3)); // Explicit mask.

    // Convert to radio velocity (km/s): descending frequency becomes ascending velocity!
    let vel_spec = spec
        .with_spectral_unit(SpectralUnit::KilometersPerSecond, None, None)
        .unwrap();
    assert!(vel_spec.spectral_axis().is_ascending());
    assert!(vel_spec.spectral_axis().values()[2].abs() < 1e-12);

    // Ascending reorder on descending frequency spectrum reverses all aligned arrays.
    let asc = spec.ascending();
    assert!(asc.spectral_axis().is_ascending());
    assert!((asc.flux()[0] - 0.2).abs() < 1e-15);
    assert!(asc.is_masked(0));
    assert!(asc.is_masked(1));

    // Slab extraction preserves descending order and aligned mask/uncertainty.
    let slab = spec.slab(230.537, 230.541).unwrap();
    assert_eq!(slab.len(), 2);
    assert_eq!(
        slab.spectral_axis().values().as_slice().unwrap(),
        &[230.540, 230.538]
    );
    assert!(slab.is_masked(1));
    assert!(matches!(
        spec.slab(231.0, 232.0),
        Err(SpectrumError::EmptySlab { .. })
    ));

    // Validation errors.
    assert_eq!(
        SpectralAxis::from_centers(RVector::from_vec(vec![1.0, 3.0, 2.0]), SpectralUnit::GHz),
        Err(SpectrumError::NonMonotonicAxis)
    );
    assert!(matches!(
        spec.clone()
            .with_uncertainty(RVector::from_vec(vec![0.1, -0.1, 0.1, 0.1])),
        Err(SpectrumError::InvalidUncertainty)
    ));
}

#[test]
fn resamples_flux_conservingly_with_exact_overlap_and_extrapolation_modes() {
    // Non-uniform input grid: centers [2, 4, 12, 16, 20] nm -> edges [1, 3, 8, 14, 18, 22].
    let in_axis = SpectralAxis::from_centers(
        RVector::from_vec(vec![2.0, 4.0, 12.0, 16.0, 20.0]),
        SpectralUnit::Nanometer,
    )
    .unwrap();
    let in_flux = RVector::from_vec(vec![1.0, 3.0, 7.0, 6.0, 20.0]);
    let in_unc = RVector::from_vec(vec![0.5, 0.5, 0.5, 0.5, 0.5]);
    let spec = Spectrum::new(in_axis, in_flux, FluxUnit::MilliJy)
        .unwrap()
        .with_uncertainty(in_unc)
        .unwrap();

    let target = SpectralAxis::from_centers(
        RVector::from_vec(vec![1.0, 5.0, 9.0, 13.0, 14.0, 17.0, 21.0, 22.0, 23.0]),
        SpectralUnit::Nanometer,
    )
    .unwrap();

    let nan_res = spec
        .resample_flux_conserving(&target, ExtrapolationMode::NanFill)
        .unwrap();
    assert!(nan_res.is_masked(0));
    assert!(nan_res.is_masked(7));
    assert!(nan_res.is_masked(8));
    let expected_interior = [3.0, 6.0, 7.0, 6.25, 10.0, 20.0];
    for (k, &exp) in expected_interior.iter().enumerate() {
        assert!((nan_res.flux()[k + 1] - exp).abs() < 1e-12);
    }

    // Exact flux conservation on matching outer bin edges [1, 22] with arbitrary interior edges.
    let exact_target = SpectralAxis::from_edges(
        RVector::from_vec(vec![1.0, 5.5, 11.0, 15.0, 22.0]),
        SpectralUnit::Nanometer,
    )
    .unwrap();
    let conserved = spec
        .resample_flux_conserving(&exact_target, ExtrapolationMode::Truncate)
        .unwrap();
    let in_widths = spec.spectral_axis().channel_widths().unwrap();
    let out_widths = conserved.spectral_axis().channel_widths().unwrap();
    let in_integral: f64 = spec
        .flux()
        .iter()
        .zip(in_widths.iter())
        .map(|(f, w)| f * w)
        .sum();
    let out_integral: f64 = conserved
        .flux()
        .iter()
        .zip(out_widths.iter())
        .map(|(f, w)| f * w)
        .sum();
    assert!((in_integral - out_integral).abs() < 1e-12);

    // Variance propagation: combining two equal-width bins with sigma = 0.5 yields 0.5 / sqrt(2).
    let u_axis = SpectralAxis::from_edges(
        RVector::from_vec(vec![0.0, 1.0, 2.0, 3.0, 4.0]),
        SpectralUnit::KilometersPerSecond,
    )
    .unwrap();
    let u_spec = Spectrum::new(
        u_axis,
        RVector::from_vec(vec![2.0, 4.0, 6.0, 8.0]),
        FluxUnit::Jy,
    )
    .unwrap()
    .with_uncertainty(RVector::from_vec(vec![0.5, 0.5, 0.5, 0.5]))
    .unwrap();
    let coarse = SpectralAxis::from_edges(
        RVector::from_vec(vec![0.0, 2.0, 4.0]),
        SpectralUnit::KilometersPerSecond,
    )
    .unwrap();
    let rebinned = u_spec
        .resample_flux_conserving(&coarse, ExtrapolationMode::Truncate)
        .unwrap();
    assert!((rebinned.flux()[0] - 3.0).abs() < 1e-12);
    assert!((rebinned.flux()[1] - 7.0).abs() < 1e-12);
    assert!((rebinned.uncertainty().unwrap()[0] - 0.5 / 2.0_f64.sqrt()).abs() < 1e-12);

    // ZeroFill and descending target order.
    let zero_res = spec
        .resample_flux_conserving(&target.reversed(), ExtrapolationMode::ZeroFill)
        .unwrap();
    assert!(!zero_res.spectral_axis().is_ascending());
    assert_eq!(zero_res.flux()[0], 0.0);
    assert_eq!(zero_res.flux()[8], 0.0);
    assert!((zero_res.flux()[7] - 3.0).abs() < 1e-12);
}

#[test]
fn smooths_and_convolves_gaussian_lsf_with_constant_and_variable_r() {
    // Analytic Gaussian-with-Gaussian convolution: sigma_out = sqrt(sigma_line^2 + sigma_lsf^2).
    let n = 401;
    let v = RVector::linspace(-20.0, 20.0, n);
    let sigma_line = 1.5_f64;
    let sigma_lsf = 2.0_f64;
    let flux = v.mapv(|x| (-0.5 * (x / sigma_line).powi(2)).exp());
    let sigma_in = RVector::from_elem(n, 0.1);

    let axis = SpectralAxis::from_centers(v.clone(), SpectralUnit::KilometersPerSecond).unwrap();
    let spec = Spectrum::new(axis, flux, FluxUnit::Jy)
        .unwrap()
        .with_uncertainty(sigma_in)
        .unwrap();

    let smoothed = spec
        .smooth_gaussian(GaussianLsf::ConstantSigma(sigma_lsf))
        .unwrap();

    let expected_sigma = sigma_line.hypot(sigma_lsf);
    let expected_peak = sigma_line / expected_sigma;
    let mid = n / 2;
    assert!((smoothed.flux()[mid] - expected_peak).abs() < 1e-5);

    // Integrated flux conserved and noise strictly reduced by smoothing.
    let w = spec.spectral_axis().channel_widths().unwrap();
    let area_in: f64 = spec.flux().iter().zip(w.iter()).map(|(f, dw)| f * dw).sum();
    let area_out: f64 = smoothed
        .flux()
        .iter()
        .zip(w.iter())
        .map(|(f, dw)| f * dw)
        .sum();
    assert!((area_in - area_out).abs() / area_in < 1e-5);
    assert!(smoothed.uncertainty().unwrap()[mid] < 0.04);

    // Variable-R LSF on a wavelength grid: R(lambda) increases with lambda -> narrower line at redder lambda.
    let lam = RVector::linspace(10.0, 20.0, 1001);
    let lam_axis = SpectralAxis::from_centers(lam.clone(), SpectralUnit::Micrometer).unwrap();
    let lines = lam.mapv(|l| {
        let g1 = (-0.5 * ((l - 12.0) / 0.01).powi(2)).exp();
        let g2 = (-0.5 * ((l - 18.0) / 0.01).powi(2)).exp();
        g1 + g2
    });
    let ir_spec = Spectrum::new(lam_axis, lines, FluxUnit::Jy).unwrap();
    let r_fn = |l: f64| 100.0 * l;
    let conv = ir_spec
        .smooth_gaussian(GaussianLsf::VariableR(&r_fn))
        .unwrap();
    // Since R(l) = 100 * l, FWHM = l / R(l) = 0.01 um is constant across both lines!
    let peak_12 = conv.flux()[200];
    let peak_18 = conv.flux()[800];
    assert!((peak_12 - peak_18).abs() / peak_12 < 1e-4);

    // Resolving power R is rejected on velocity axes.
    assert!(matches!(
        spec.smooth_gaussian(GaussianLsf::ConstantR(1000.0)),
        Err(SpectrumError::InvalidLsf(_))
    ));
}

#[test]
fn stitches_overlapping_and_gapped_spectral_windows() {
    // Two overlapping frequency windows [10, 11] and [10.5, 11.5]:
    // higher frequency (shorter wavelength) owns [10.5, 11.0], total union width = 1.5.
    let a1 =
        SpectralAxis::from_edges(RVector::from_vec(vec![10.0, 11.0]), SpectralUnit::GHz).unwrap();
    let s1 = Spectrum::new(a1, RVector::from_vec(vec![2.0]), FluxUnit::Jy).unwrap();
    let a2 =
        SpectralAxis::from_edges(RVector::from_vec(vec![10.5, 11.5]), SpectralUnit::GHz).unwrap();
    let s2 = Spectrum::new(a2, RVector::from_vec(vec![5.0]), FluxUnit::Jy).unwrap();

    let stitched = stitch_spectra(&[&s1, &s2]).unwrap();
    assert_eq!(
        stitched
            .spectral_axis()
            .bin_edges()
            .unwrap()
            .as_slice()
            .unwrap(),
        &[10.0, 10.5, 11.5]
    );
    assert_eq!(stitched.flux().as_slice().unwrap(), &[2.0, 5.0]);
    let total_width: f64 = stitched.spectral_axis().channel_widths().unwrap().sum();
    assert!((total_width - 1.5).abs() < 1e-12);

    // Gapped windows preserve the gap as a masked NaN bin.
    let a3 =
        SpectralAxis::from_edges(RVector::from_vec(vec![13.0, 14.0]), SpectralUnit::GHz).unwrap();
    let s3 = Spectrum::new(a3, RVector::from_vec(vec![7.0]), FluxUnit::Jy).unwrap();
    let gapped = stitch_spectra(&[&s1, &s3]).unwrap();
    assert_eq!(gapped.len(), 3);
    assert_eq!(
        gapped
            .spectral_axis()
            .bin_edges()
            .unwrap()
            .as_slice()
            .unwrap(),
        &[10.0, 11.0, 13.0, 14.0]
    );
    assert!(!gapped.is_masked(0));
    assert!(gapped.is_masked(1));
    assert!(!gapped.is_masked(2));
    assert_eq!(gapped.flux()[0], 2.0);
    assert_eq!(gapped.flux()[2], 7.0);
}

#[test]
fn estimates_continuum_baselines_replaces_continuum_and_measures_noise() {
    // Linear continuum (2.0 + 0.3 * v) plus a Gaussian emission line centered at v = 0.
    let n = 101;
    let v = RVector::linspace(-25.0, 25.0, n);
    let true_cont = v.mapv(|x| 2.0 + 0.3 * x);
    let line = v.mapv(|x| 5.0 * (-0.5 * (x / 1.5).powi(2)).exp());
    let total = &true_cont + &line;

    let axis = SpectralAxis::from_centers(v, SpectralUnit::KilometersPerSecond).unwrap();
    let spec = Spectrum::new(axis, total, FluxUnit::Jy).unwrap();

    let line_free = [(-25.0, -10.0), (10.0, 25.0)];
    let poly_cont = spec
        .estimate_continuum(BaselineModel::Polynomial(1), Some(&line_free))
        .unwrap();
    for (est, truth) in poly_cont.iter().zip(true_cont.iter()) {
        assert!((est - truth).abs() < 1e-6);
    }

    let end_cont = spec
        .estimate_continuum(BaselineModel::LinearEndpoints, None)
        .unwrap();
    for (est, truth) in end_cont.iter().zip(true_cont.iter()) {
        assert!((est - truth).abs() < 1e-6);
    }

    // Subtracted spectrum has ~0 RMS in line-free windows.
    let sub = spec
        .subtract_continuum(BaselineModel::Polynomial(1), Some(&line_free))
        .unwrap();
    assert!(sub.estimate_rms(Some(&line_free)).unwrap() < 1e-6);
    assert!(sub.estimate_mad_std(Some(&line_free)).unwrap() < 1e-6);

    // replace_continuum: constant traced continuum 5.0 replaced by linear ramp [4.0, 12.0].
    let a5 = SpectralAxis::from_centers(
        RVector::from_vec(vec![-2.0, -1.0, 0.0, 1.0, 2.0]),
        SpectralUnit::KilometersPerSecond,
    )
    .unwrap();
    let s5 = Spectrum::new(
        a5,
        RVector::from_vec(vec![5.0, 6.0, 8.0, 6.0, 5.0]),
        FluxUnit::Jy,
    )
    .unwrap();
    let (rep, cont) = s5.replace_continuum(5.0, 4.0, 12.0);
    assert_eq!(cont.as_slice().unwrap(), &[4.0, 6.0, 8.0, 10.0, 12.0]);
    assert_eq!(
        rep.flux().as_slice().unwrap(),
        &[4.0, 7.0, 11.0, 11.0, 12.0]
    );

    // Constant-amplitude alternating noise +/- 0.5 has exact RMS = 0.5 and MAD std ~ 0.7413.
    let noise_flux = RVector::from_vec(vec![-0.5, 0.5, -0.5, 0.5, -0.5, 0.5]);
    let noise_axis = SpectralAxis::from_centers(
        RVector::linspace(0.0, 5.0, 6),
        SpectralUnit::KilometersPerSecond,
    )
    .unwrap();
    let noise_spec = Spectrum::new(noise_axis, noise_flux, FluxUnit::Jy).unwrap();
    assert!((noise_spec.estimate_rms(None).unwrap() - 0.5).abs() < 1e-12);
    assert!(
        (noise_spec.estimate_mad_std(None).unwrap() - 0.5 * 1.482_602_218_505_602).abs() < 1e-12
    );
}

#[test]
fn measures_line_flux_centroid_width_fwhm_and_uncertainties() {
    let n = 401;
    let v = RVector::linspace(-20.0, 20.0, n);
    let center = 2.3_f64;
    let sigma = 1.8_f64;
    let amp = 4.0_f64;
    let flux = v.mapv(|x| amp * (-0.5 * ((x - center) / sigma).powi(2)).exp());
    let unc = RVector::from_elem(n, 0.05);

    let axis = SpectralAxis::from_centers(v, SpectralUnit::KilometersPerSecond).unwrap();
    let spec = Spectrum::new(axis, flux, FluxUnit::Jy)
        .unwrap()
        .with_uncertainty(unc)
        .unwrap();

    let expected_area = amp * sigma * (2.0 * std::f64::consts::PI).sqrt();
    let int_flux = spec.integrated_flux().unwrap();
    assert!((int_flux.value - expected_area).abs() / expected_area < 1e-6);
    let expected_area_unc = 0.05 * 0.1 * crate::usize_to_f64(n).sqrt();
    assert!((int_flux.uncertainty.unwrap() - expected_area_unc).abs() < 1e-12);

    let trap = spec.integrated_flux_trapezoidal().unwrap();
    assert!((trap.value - expected_area).abs() / expected_area < 1e-6);

    let mu = spec.centroid().unwrap().unwrap();
    assert!((mu.value - center).abs() < 1e-6);
    let expected_mu_unc = {
        let s2: f64 = spec
            .spectral_axis()
            .values()
            .iter()
            .map(|&xi| ((xi - mu.value) * 0.1 * 0.05).powi(2))
            .sum();
        s2.sqrt() / int_flux.value
    };
    assert!((mu.uncertainty.unwrap() - expected_mu_unc).abs() < 1e-12);

    let width = spec.gaussian_sigma_width().unwrap().unwrap();
    assert!((width.value - sigma).abs() < 1e-5);
    let expected_w_unc = {
        let s2: f64 = spec
            .spectral_axis()
            .values()
            .iter()
            .map(|&xi| (((xi - mu.value).powi(2) - width.value.powi(2)) * 0.1 * 0.05).powi(2))
            .sum();
        s2.sqrt() / (2.0 * width.value * int_flux.value)
    };
    assert!((width.uncertainty.unwrap() - expected_w_unc).abs() < 1e-12);

    let g_fwhm = spec.gaussian_fwhm().unwrap().unwrap();
    let expected_fwhm = sigma * spectre::constants::SIGMA_TO_FWHM;
    assert!((g_fwhm.value - expected_fwhm).abs() < 1e-4);

    let direct_fwhm = spec.fwhm().unwrap().unwrap();
    assert!((direct_fwhm - expected_fwhm).abs() < 5e-3);

    // Zero net flux (equal emission + absorption) returns None for centroid and sigma width.
    let z_axis = SpectralAxis::from_centers(
        RVector::from_vec(vec![-2.0, -1.0, 1.0, 2.0]),
        SpectralUnit::KilometersPerSecond,
    )
    .unwrap();
    let z_spec = Spectrum::new(
        z_axis,
        RVector::from_vec(vec![1.0, 2.0, -2.0, -1.0]),
        FluxUnit::Jy,
    )
    .unwrap();
    assert_eq!(z_spec.centroid().unwrap(), None);
    assert_eq!(z_spec.gaussian_sigma_width().unwrap(), None);
}
