use spectre::beam::{Angle, Beam, SolidAngle, SurfaceBrightness};
use spectre::beam::{BeamError, BrightnessConvention};
use spectre::beam::{common_beam, contrast_to_delta_mag, delta_mag_to_contrast};

#[test]
fn validates_construction_and_area_roundtrip() {
    let beam = Beam::new(
        Angle::from_arcsec(1.2),
        Angle::from_arcsec(0.8),
        Angle::from_deg(35.0),
    )
    .unwrap();
    assert!((beam.major().as_arcsec() - 1.2).abs() < 1e-12);
    assert!((beam.minor().as_arcsec() - 0.8).abs() < 1e-12);
    assert!((beam.pa().as_deg() - 35.0).abs() < 1e-12);

    let expected_arcsec2 = 1.2 * 0.8 * spectre::constants::FWHM_TO_AREA;
    assert!((beam.area().as_arcsec2() - expected_arcsec2).abs() < 1e-12);

    let round = Beam::from_area(beam.area()).unwrap();
    assert!(round.is_circular(1e-12));
    assert!((round.area().as_sr() - beam.area().as_sr()).abs() / beam.area().as_sr() < 1e-12);

    let pix = SolidAngle::from_arcsec2(0.05 * 0.05);
    assert!((beam.pixels_per_beam(pix) - expected_arcsec2 / 0.0025).abs() < 1e-10);

    assert!(matches!(
        Beam::new(
            Angle::from_arcsec(0.5),
            Angle::from_arcsec(1.0),
            Angle::from_deg(0.0)
        ),
        Err(BeamError::MinorGreaterThanMajor { .. })
    ));
    assert!(matches!(
        Beam::circular(Angle::from_arcsec(-1.0)),
        Err(BeamError::InvalidAxis { .. })
    ));
    assert!(matches!(
        Beam::from_area(SolidAngle::from_sr(-1e-9)),
        Err(BeamError::InvalidArea { .. })
    ));
}

#[test]
fn compares_position_angles_modulo_180_deg_including_wraparound() {
    let a = Beam::new(
        Angle::from_arcsec(2.0),
        Angle::from_arcsec(1.0),
        Angle::from_deg(-30.0),
    )
    .unwrap();
    let b = Beam::new(
        Angle::from_arcsec(2.0),
        Angle::from_arcsec(1.0),
        Angle::from_deg(150.0),
    )
    .unwrap();
    assert_eq!(a, b);

    let near_zero = Beam::new(
        Angle::from_arcsec(2.0),
        Angle::from_arcsec(1.0),
        Angle::from_deg(1e-11),
    )
    .unwrap();
    let near_180 = Beam::new(
        Angle::from_arcsec(2.0),
        Angle::from_arcsec(1.0),
        Angle::from_deg(180.0 - 1e-11),
    )
    .unwrap();
    assert_eq!(near_zero, near_180);

    let c1 = Beam::new(
        Angle::from_arcsec(1.0),
        Angle::from_arcsec(1.0),
        Angle::from_deg(0.0),
    )
    .unwrap();
    let c2 = Beam::new(
        Angle::from_arcsec(1.0),
        Angle::from_arcsec(1.0),
        Angle::from_deg(73.0),
    )
    .unwrap();
    assert_eq!(c1, c2);
}

#[test]
fn convolves_and_deconvolves_elliptical_beams() {
    let b1 = Beam::new(
        Angle::from_arcsec(2.0),
        Angle::from_arcsec(1.0),
        Angle::from_deg(30.0),
    )
    .unwrap();
    let b2 = Beam::new(
        Angle::from_arcsec(1.5),
        Angle::from_arcsec(0.75),
        Angle::from_deg(-20.0),
    )
    .unwrap();

    let conv = b1 * b2;
    assert_eq!(conv, b2 * b1);

    // Analytical covariance trace invariance: maj^2 + min^2 adds under convolution.
    let trace_in = b1.major().as_arcsec().powi(2)
        + b1.minor().as_arcsec().powi(2)
        + b2.major().as_arcsec().powi(2)
        + b2.minor().as_arcsec().powi(2);
    let trace_out = conv.major().as_arcsec().powi(2) + conv.minor().as_arcsec().powi(2);
    assert!((trace_in - trace_out).abs() < 1e-12);

    // Exact recovery by deconvolution.
    let recovered = (conv / b2).unwrap();
    assert!(recovered.approx_eq(b1, Angle::from_arcsec(1e-9)));

    // Unresolved cases: larger beam or identical beam.
    assert_eq!(b2 / b1, Err(BeamError::UnresolvedDeconvolution));
    assert_eq!(b1 / b1, Err(BeamError::UnresolvedDeconvolution));
    assert!(b2.deconvolve_or_pointlike(b1).is_pointlike());
}

#[test]
fn matches_orthogonal_ellipse_convolution_analytically() {
    // Convolving (4", 2", PA=0) with (4", 2", PA=90) yields a circular beam of sqrt(20)"!
    let b0 = Beam::new(
        Angle::from_arcsec(4.0),
        Angle::from_arcsec(2.0),
        Angle::from_deg(0.0),
    )
    .unwrap();
    let b90 = Beam::new(
        Angle::from_arcsec(4.0),
        Angle::from_arcsec(2.0),
        Angle::from_deg(90.0),
    )
    .unwrap();
    let combined = b0.convolve(b90);
    let expected = 20.0_f64.sqrt();
    assert!((combined.major().as_arcsec() - expected).abs() < 1e-12);
    assert!((combined.minor().as_arcsec() - expected).abs() < 1e-12);
    assert_eq!(combined.pa().as_rad(), 0.0);
}

#[test]
fn solves_common_beam_for_single_nested_orthogonal_and_multi_beam_sets() {
    assert_eq!(common_beam(&[]), Err(BeamError::EmptyBeamSet));

    let small = Beam::new(
        Angle::from_arcsec(1.0),
        Angle::from_arcsec(0.8),
        Angle::from_deg(20.0),
    )
    .unwrap();
    let big = Beam::new(
        Angle::from_arcsec(2.5),
        Angle::from_arcsec(2.0),
        Angle::from_deg(-15.0),
    )
    .unwrap();

    assert_eq!(common_beam(&[small]).unwrap(), small);
    assert_eq!(common_beam(&[small, big]).unwrap(), big);

    // Two identical perpendicular beams have a circular enclosing beam with FWHM ~ 4".
    let b0 = Beam::new(
        Angle::from_arcsec(4.0),
        Angle::from_arcsec(2.0),
        Angle::from_deg(0.0),
    )
    .unwrap();
    let b90 = Beam::new(
        Angle::from_arcsec(4.0),
        Angle::from_arcsec(2.0),
        Angle::from_deg(90.0),
    )
    .unwrap();
    let cb_ortho = b0.common_beam_with(b90).unwrap();
    assert!((cb_ortho.major().as_arcsec() - 4.0).abs() < 0.01);
    assert!((cb_ortho.minor().as_arcsec() - 4.0).abs() < 0.01);
    assert!(cb_ortho.deconvolve(b0).is_ok());
    assert!(cb_ortho.deconvolve(b90).is_ok());

    // Set of tilted ALMA-like channel beams.
    let beams = [
        Beam::new(
            Angle::from_arcsec(0.18),
            Angle::from_arcsec(0.11),
            Angle::from_deg(15.0),
        )
        .unwrap(),
        Beam::new(
            Angle::from_arcsec(0.17),
            Angle::from_arcsec(0.12),
            Angle::from_deg(45.0),
        )
        .unwrap(),
        Beam::new(
            Angle::from_arcsec(0.16),
            Angle::from_arcsec(0.13),
            Angle::from_deg(-10.0),
        )
        .unwrap(),
        Beam::new(
            Angle::from_arcsec(0.19),
            Angle::from_arcsec(0.10),
            Angle::from_deg(25.0),
        )
        .unwrap(),
    ];
    let cb = common_beam(&beams).unwrap();
    for beam in beams {
        assert!(cb == beam || cb.deconvolve(beam).is_ok());
    }
    // Enclosing ellipse should be tighter than the naive 0.19" bounding circle.
    let bounding_circle = Beam::circular(Angle::from_arcsec(0.19)).unwrap();
    assert!(cb.area() < bounding_circle.area());

    // Nearly circular beams rotated by 60 deg.
    let near_circ = [
        Beam::new(
            Angle::from_arcsec(1.001),
            Angle::from_arcsec(1.0),
            Angle::from_deg(0.0),
        )
        .unwrap(),
        Beam::new(
            Angle::from_arcsec(1.001),
            Angle::from_arcsec(1.0),
            Angle::from_deg(60.0),
        )
        .unwrap(),
        Beam::new(
            Angle::from_arcsec(1.001),
            Angle::from_arcsec(1.0),
            Angle::from_deg(120.0),
        )
        .unwrap(),
    ];
    let cb_nc = common_beam(&near_circ).unwrap();
    for beam in near_circ {
        assert!(cb_nc == beam || cb_nc.deconvolve(beam).is_ok());
    }
    assert!((cb_nc.major().as_arcsec() - 1.001).abs() < 0.005);
    assert!((cb_nc.minor().as_arcsec() - 1.001).abs() < 0.005);
}

#[test]
fn evaluates_oriented_gaussian_and_matching_kernels() {
    let pix = Angle::from_arcsec(0.05);
    let beam = Beam::new(
        Angle::from_arcsec(0.40),
        Angle::from_arcsec(0.20),
        Angle::from_deg(0.0),
    )
    .unwrap();

    let kernel = beam.as_kernel(pix, None).unwrap();
    let (ny, nx) = kernel.dim();
    assert_eq!(ny % 2, 1);
    assert_eq!(nx % 2, 1);
    assert!(ny > nx);
    assert!((kernel.sum() - 1.0).abs() < 1e-12);

    // Verify second moments recover (sigma_maj, sigma_min) along (y, x) for PA = 0.
    let cy = super::usize_to_f64(ny / 2);
    let cx = super::usize_to_f64(nx / 2);
    let mut var_y = 0.0;
    let mut var_x = 0.0;
    for row in 0..ny {
        let y = super::usize_to_f64(row) - cy;
        for col in 0..nx {
            let x = super::usize_to_f64(col) - cx;
            let w = kernel[[row, col]];
            var_y += w * y * y;
            var_x += w * x * x;
        }
    }
    let expected_sig_y = beam.sigma_major().as_arcsec() / pix.as_arcsec();
    let expected_sig_x = beam.sigma_minor().as_arcsec() / pix.as_arcsec();
    assert!((var_y.sqrt() - expected_sig_y).abs() < 1e-3);
    assert!((var_x.sqrt() - expected_sig_x).abs() < 1e-3);

    // PA = +45 deg (East of North): major axis aligns along (-x, +y), so kernel[cy+2, cx-2] > kernel[cy+2, cx+2].
    let tilted = Beam::new(
        Angle::from_arcsec(0.40),
        Angle::from_arcsec(0.15),
        Angle::from_deg(45.0),
    )
    .unwrap();
    let k45 = tilted.as_kernel(pix, Some((15, 15))).unwrap();
    assert!(k45[[9, 5]] > k45[[9, 9]]);

    // Matching kernel: identical beams return a delta kernel; smoothing to a larger beam succeeds.
    let delta = beam.matching_kernel(beam, pix, None).unwrap();
    assert_eq!(delta.dim(), (1, 1));
    assert!((delta[[0, 0]] - 1.0).abs() < 1e-15);

    let target = Beam::circular(Angle::from_arcsec(0.50)).unwrap();
    let smooth = beam.matching_kernel(target, pix, None).unwrap();
    assert!((smooth.sum() - 1.0).abs() < 1e-12);
    assert!(target.matching_kernel(beam, pix, None).is_err());
}

#[test]
fn matches_exact_si_rayleigh_jeans_benchmarks() {
    // C-band Gaussian beam (sigma = 50 arcsec, Omega = 2*pi*sigma^2) at 5 GHz.
    let sigma_rad = Angle::from_arcsec(50.0).as_rad();
    let arecibo = Beam::from_area(SolidAngle::from_sr(
        2.0 * std::f64::consts::PI * sigma_rad * sigma_rad,
    ))
    .unwrap();
    let tb_arecibo = arecibo.jtok(5.0e9).unwrap();
    assert!((tb_arecibo - 3.526_293_918_606_291_4).abs() < 1e-12);

    // 15" x 15" circular FWHM beam at 5 GHz.
    let vla = Beam::circular(Angle::from_arcsec(15.0)).unwrap();
    let tb_vla = vla.jtok(5.0e9).unwrap();
    assert!((tb_vla - 217.265_838_889_567_25).abs() < 1e-11);

    // Surface brightness: 1e6 MJy/sr at 500 GHz.
    let sb = SurfaceBrightness::from_mjy_per_sr(1.0e6);
    let tb_sb = sb
        .to_brightness_temperature(500.0e9, BrightnessConvention::RayleighJeans)
        .unwrap();
    assert!((tb_sb - 130.193_145_214_579_18).abs() < 1e-11);
}

#[test]
fn converts_planck_brightness_temperature_with_odd_zero_symmetry() {
    // ALMA Band 7 (~345 GHz) cold disk: Planck differs markedly from Rayleigh-Jeans.
    let beam = Beam::new(
        Angle::from_arcsec(0.15),
        Angle::from_arcsec(0.12),
        Angle::from_deg(25.0),
    )
    .unwrap();
    let freq_hz = 345.795_989_9e9;
    let temp_k = 20.0;

    let flux_planck = beam
        .brightness_temperature_to_jy_per_beam(temp_k, freq_hz, BrightnessConvention::Planck)
        .unwrap();
    assert!((flux_planck - 0.022_607_647_960_385_69).abs() < 1e-14);
    let flux_rj = beam
        .brightness_temperature_to_jy_per_beam(temp_k, freq_hz, BrightnessConvention::RayleighJeans)
        .unwrap();
    assert!(flux_planck < flux_rj);

    // Exact Planck roundtrip for positive, zero, and negative noise-like intensities.
    let tb_pos = beam
        .jy_per_beam_to_brightness_temperature(flux_planck, freq_hz, BrightnessConvention::Planck)
        .unwrap();
    assert!((tb_pos - temp_k).abs() < 1e-12);

    let tb_neg = beam
        .jy_per_beam_to_brightness_temperature(-flux_planck, freq_hz, BrightnessConvention::Planck)
        .unwrap();
    assert!((tb_neg + temp_k).abs() < 1e-12);

    let flux_neg = beam
        .brightness_temperature_to_jy_per_beam(-temp_k, freq_hz, BrightnessConvention::Planck)
        .unwrap();
    assert!((flux_neg + flux_planck).abs() < 1e-15);

    assert_eq!(
        beam.jy_per_beam_to_brightness_temperature(0.0, freq_hz, BrightnessConvention::Planck)
            .unwrap(),
        0.0
    );
    assert_eq!(
        beam.brightness_temperature_to_jy_per_beam(0.0, freq_hz, BrightnessConvention::Planck)
            .unwrap(),
        0.0
    );

    // Low-frequency Rayleigh-Jeans limit: at 1 GHz and 100 K, h*nu/(k*T) ~ 5e-4.
    let tb_rj = beam
        .jy_per_beam_to_brightness_temperature(0.01, 1.0e9, BrightnessConvention::RayleighJeans)
        .unwrap();
    let tb_pl = beam
        .jy_per_beam_to_brightness_temperature(0.01, 1.0e9, BrightnessConvention::Planck)
        .unwrap();
    assert!((tb_pl - tb_rj).abs() / tb_rj < 5e-4);
}

#[test]
fn converts_surface_brightness_pixels_and_contrast() {
    let beam = Beam::new(
        Angle::from_arcsec(0.20),
        Angle::from_arcsec(0.15),
        Angle::from_deg(10.0),
    )
    .unwrap();
    let pix = SolidAngle::from_arcsec2(0.02 * 0.02);

    let flux_beam = 0.05;
    let sb = beam.jy_per_beam_to_surface_brightness(flux_beam).unwrap();
    assert!((beam.surface_brightness_to_jy_per_beam(sb) - flux_beam).abs() < 1e-15);
    assert!(
        (SurfaceBrightness::from_cgs(sb.as_cgs()).as_jy_per_sr() - sb.as_jy_per_sr()).abs()
            / sb.as_jy_per_sr()
            < 1e-14
    );
    assert!(
        (SurfaceBrightness::from_jy_per_arcsec2(sb.as_jy_per_arcsec2()).as_jy_per_sr()
            - sb.as_jy_per_sr())
        .abs()
            / sb.as_jy_per_sr()
            < 1e-14
    );

    let flux_pix = beam.jy_per_beam_to_jy_per_pixel(flux_beam, pix).unwrap();
    assert!((flux_pix - flux_beam / beam.pixels_per_beam(pix)).abs() < 1e-15);
    assert!((beam.jy_per_pixel_to_jy_per_beam(flux_pix, pix).unwrap() - flux_beam).abs() < 1e-15);

    // Optical/IR contrast & delta mag conversions.
    let star_flux_jy = 10.0;
    let contrast = sb.contrast(star_flux_jy, beam.area()).unwrap();
    assert!((contrast - flux_beam / star_flux_jy).abs() < 1e-15);
    let sb_from_c = SurfaceBrightness::from_contrast(contrast, star_flux_jy, beam.area()).unwrap();
    assert!((sb_from_c.as_jy_per_sr() - sb.as_jy_per_sr()).abs() / sb.as_jy_per_sr() < 1e-14);

    let c_arcsec2 = sb.contrast_per_arcsec2(star_flux_jy).unwrap();
    let sb_from_ca = SurfaceBrightness::from_contrast_per_arcsec2(c_arcsec2, star_flux_jy).unwrap();
    assert!((sb_from_ca.as_jy_per_sr() - sb.as_jy_per_sr()).abs() / sb.as_jy_per_sr() < 1e-14);

    let dmag = contrast_to_delta_mag(1e-4).unwrap();
    assert!((dmag - 10.0).abs() < 1e-12);
    assert!((delta_mag_to_contrast(dmag) - 1e-4).abs() < 1e-16);

    // Error boundaries.
    let point = Beam::circular(Angle::from_rad(0.0)).unwrap();
    assert_eq!(point.jtok(230.0e9), Err(BeamError::ZeroBeamArea));
    assert!(matches!(
        beam.jtok(0.0),
        Err(BeamError::InvalidFrequency { .. })
    ));
    assert!(contrast_to_delta_mag(0.0).is_err());
    assert!(sb.contrast(-1.0, beam.area()).is_err());
}

#[cfg(feature = "serde")]
#[test]
fn serde_roundtrips_defaults_and_validates_beam() {
    // Default pa_deg = 0 when omitted.
    let beam: Beam =
        serde_json::from_str(r#"{"major_arcsec": 0.25, "minor_arcsec": 0.15}"#).unwrap();
    assert!((beam.major().as_arcsec() - 0.25).abs() < 1e-15);
    assert!((beam.minor().as_arcsec() - 0.15).abs() < 1e-15);
    assert_eq!(beam.pa().as_deg(), 0.0);

    // Full round-trip with explicit position angle.
    let explicit = Beam::new(
        Angle::from_arcsec(0.32),
        Angle::from_arcsec(0.18),
        Angle::from_deg(-42.5),
    )
    .unwrap();
    let encoded = serde_json::to_string(&explicit).unwrap();
    let decoded: Beam = serde_json::from_str(&encoded).unwrap();
    assert!(decoded.approx_eq(explicit, Angle::from_arcsec(1e-12)));

    // Validation: minor > major, negative axis, and unknown fields are rejected.
    assert!(serde_json::from_str::<Beam>(r#"{"major_arcsec": 0.1, "minor_arcsec": 0.2}"#).is_err());
    assert!(
        serde_json::from_str::<Beam>(r#"{"major_arcsec": -0.1, "minor_arcsec": 0.1}"#).is_err()
    );
    assert!(
        serde_json::from_str::<Beam>(r#"{"major_arcsec": 0.2, "minor_arcsec": 0.1, "extra": 1.0}"#)
            .is_err()
    );
}
