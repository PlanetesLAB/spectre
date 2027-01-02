use planetes_ext::types::{BMatrix, BTensor, BVector, RTensor, RVector};

use spectre::beam::FitsBeam;
use spectre::beam::{Angle, Beam, SurfaceBrightness};
use spectre::cube::SpectrumAggregation;
use spectre::cube::{SpatialWcs, SpectralCube};
use spectre::psf::FourierWindow;
use spectre::psf::{ConvolveOptions, MatchingOptions, Psf};
use spectre::spectrum::SpectralAxis;
use spectre::spectrum::{FluxUnit, SpectralUnit};

#[test]
fn composes_masks_and_extracts_sum_mean_and_integrated_flux_spectra() {
    let (n_spec, ny, nx) = (3, 4, 4);
    let pix_scale = Angle::from_arcsec(0.05);
    let wcs = SpatialWcs::celestial_sin(150.0, -30.0, pix_scale, nx, ny).unwrap();
    let axis = SpectralAxis::from_centers(
        RVector::from_vec(vec![-1.0, 0.0, 1.0]),
        SpectralUnit::KilometersPerSecond,
    )
    .unwrap();

    let beams = vec![
        Beam::circular(Angle::from_arcsec(0.20)).unwrap(),
        Beam::circular(Angle::from_arcsec(0.25)).unwrap(),
        Beam::circular(Angle::from_arcsec(0.30)).unwrap(),
    ];
    // Uniform 2.0 Jy/beam everywhere.
    let cube = SpectralCube::new(
        RTensor::from_elem((n_spec, ny, nx), 2.0),
        axis,
        wcs,
        FluxUnit::JyPerBeam,
    )
    .unwrap()
    .with_beam(FitsBeam::Table(beams.clone()))
    .unwrap();

    // Spatial mask keeps only the central 2x2 pixels (4 pixels); channel mask drops channel 2.
    let mut spatial = BMatrix::from_elem((ny, nx), false);
    for y in 1..3 {
        for x in 1..3 {
            spatial[[y, x]] = true;
        }
    }
    let channel_mask = BVector::from_vec(vec![true, true, false]);
    let masked = cube
        .with_spatial_mask(&spatial)
        .unwrap()
        .with_channel_mask(&channel_mask)
        .unwrap();

    let sum_spec = masked.extract_spectrum(SpectrumAggregation::Sum).unwrap();
    assert!((sum_spec.flux()[0] - 8.0).abs() < 1e-12);
    assert!((sum_spec.flux()[1] - 8.0).abs() < 1e-12);
    assert!(sum_spec.is_masked(2));

    let mean_spec = masked.extract_spectrum(SpectrumAggregation::Mean).unwrap();
    assert!((mean_spec.flux()[0] - 2.0).abs() < 1e-12);

    let jy_spec = masked
        .extract_spectrum(SpectrumAggregation::IntegratedFlux { distance_pc: None })
        .unwrap();
    assert_eq!(jy_spec.flux_unit(), FluxUnit::Jy);
    let pix_area = cube.spatial_wcs().pixel_area(None).unwrap();
    for (k, beam) in beams.iter().enumerate().take(2) {
        let expected_jy = 8.0 / beam.pixels_per_beam(pix_area);
        assert!((jy_spec.flux()[k] - expected_jy).abs() < 1e-12);
    }
    assert!(jy_spec.is_masked(2));

    // 3D inclusion mask (Keplerian-style) + threshold mask composition.
    let mut kep_include = BTensor::from_elem((n_spec, ny, nx), false);
    kep_include[[1, 1, 1]] = true;
    let kep_cube = cube
        .with_included_mask_3d(&kep_include)
        .unwrap()
        .with_threshold_mask(1.0);
    let kep_spec = kep_cube.extract_spectrum(SpectrumAggregation::Sum).unwrap();
    assert!(kep_spec.is_masked(0));
    assert!((kep_spec.flux()[1] - 2.0).abs() < 1e-12);
    assert!(kep_spec.is_masked(2));
}

#[test]
fn convolves_varying_beams_to_common_beam_preserving_flux_in_jy_per_beam_and_kelvin() {
    let (n_spec, ny, nx) = (3, 41, 41);
    let pix_scale = Angle::from_arcsec(0.05);
    let wcs = SpatialWcs::celestial_sin(160.0, -35.0, pix_scale, nx, ny).unwrap();
    let axis = SpectralAxis::from_centers(
        RVector::from_vec(vec![230.537e9, 230.538e9, 230.539e9]),
        SpectralUnit::Hz,
    )
    .unwrap();

    let beams = vec![
        Beam::new(
            Angle::from_arcsec(0.22),
            Angle::from_arcsec(0.16),
            Angle::from_deg(15.0),
        )
        .unwrap(),
        Beam::new(
            Angle::from_arcsec(0.24),
            Angle::from_arcsec(0.15),
            Angle::from_deg(45.0),
        )
        .unwrap(),
        Beam::new(
            Angle::from_arcsec(0.20),
            Angle::from_arcsec(0.18),
            Angle::from_deg(-20.0),
        )
        .unwrap(),
    ];

    // Place an unresolved 1.0 Jy point source at the center of each channel in Jy/beam.
    let pix_area = wcs.pixel_area(None).unwrap();
    let mut data = RTensor::zeros((n_spec, ny, nx));
    for (k, &b) in beams.iter().enumerate() {
        let kern = b.as_kernel(pix_scale, Some((ny, nx))).unwrap();
        let ppb = b.pixels_per_beam(pix_area);
        for y in 0..ny {
            for x in 0..nx {
                data[[k, y, x]] = kern[[y, x]] * ppb;
            }
        }
    }

    let jy_cube = SpectralCube::new(data, axis.clone(), wcs.clone(), FluxUnit::JyPerBeam)
        .unwrap()
        .with_beam(FitsBeam::Table(beams.clone()))
        .unwrap();
    let matched = jy_cube.convolve_to_common_beam(None).unwrap();
    assert!(matches!(matched.beam(), Some(FitsBeam::Single(_))));

    // Integrated flux in Jy must stay 1.0 Jy in every channel after common-beam matching.
    let int_spec = matched
        .extract_spectrum(SpectrumAggregation::IntegratedFlux { distance_pc: None })
        .unwrap();
    for k in 0..n_spec {
        assert!((int_spec.flux()[k] - 1.0).abs() < 1e-3);
    }

    // Smoothing to a well-sampled larger target beam preserves both integrated flux and peak Jy/beam.
    let target_large = Beam::circular(Angle::from_arcsec(0.40)).unwrap();
    let smoothed = jy_cube.convolve_to_beam(target_large, None).unwrap();
    let smoothed_spec = smoothed
        .extract_spectrum(SpectrumAggregation::IntegratedFlux { distance_pc: None })
        .unwrap();
    for k in 0..n_spec {
        assert!((smoothed_spec.flux()[k] - 1.0).abs() < 1e-3);
        assert!((smoothed.data()[[k, ny / 2, nx / 2]] - 1.0).abs() < 1e-2);
    }

    // Uniform Kelvin cube retains exact temperature under beam convolution (scale factor = 1).
    let k_cube = SpectralCube::new(
        RTensor::from_elem((n_spec, 15, 15), 25.0),
        axis,
        SpatialWcs::celestial_sin(160.0, -35.0, pix_scale, 15, 15).unwrap(),
        FluxUnit::Kelvin,
    )
    .unwrap()
    .with_beam(FitsBeam::Table(beams))
    .unwrap();
    let k_matched = k_cube.convolve_to_common_beam(None).unwrap();
    assert!((k_matched.data()[[1, 7, 7]] - 25.0).abs() < 1e-10);
}

#[test]
fn convolves_raw_cgs_au_model_cube_to_jy_per_beam_preserving_total_flux() {
    let (n_spec, ny, nx) = (2, 31, 31);
    let distance_pc = 100.0;
    // 5 AU per pixel at 100 pc -> 0.05 arcsec per pixel.
    let wcs = SpatialWcs::physical_au(-75.0, -75.0, 5.0, 5.0).unwrap();
    let axis = SpectralAxis::from_centers(
        RVector::from_vec(vec![230.538e9, 230.539e9]),
        SpectralUnit::Hz,
    )
    .unwrap();

    // Compact uniform emitting source in the central 5x5 pixels at 1e-13 cgs.
    let cgs_val = 1.0e-13;
    let mut raw = RTensor::zeros((n_spec, ny, nx));
    for k in 0..n_spec {
        for y in 13..18 {
            for x in 13..18 {
                raw[[k, y, x]] = cgs_val;
            }
        }
    }
    let raw_cube = SpectralCube::new(raw, axis, wcs, FluxUnit::ErgPerSPerCm2PerHzPerSr).unwrap();

    let raw_flux = raw_cube
        .extract_spectrum(SpectrumAggregation::IntegratedFlux {
            distance_pc: Some(distance_pc),
        })
        .unwrap();
    let pix_area = raw_cube
        .spatial_wcs()
        .pixel_area(Some(distance_pc))
        .unwrap();
    let expected_jy = 25.0 * SurfaceBrightness::from_cgs(cgs_val).as_jy_per_pixel(pix_area);
    assert!((raw_flux.flux()[0] - expected_jy).abs() / expected_jy < 1e-12);

    let beam = Beam::new(
        Angle::from_arcsec(0.25),
        Angle::from_arcsec(0.18),
        Angle::from_deg(30.0),
    )
    .unwrap();
    let obs_cube = raw_cube
        .convolve_raw_with_beam(beam, Some(distance_pc), FluxUnit::JyPerBeam)
        .unwrap();
    assert_eq!(obs_cube.flux_unit(), FluxUnit::JyPerBeam);
    assert_eq!(obs_cube.beam(), Some(&FitsBeam::Single(beam)));

    let obs_flux = obs_cube
        .extract_spectrum(SpectrumAggregation::IntegratedFlux {
            distance_pc: Some(distance_pc),
        })
        .unwrap();
    assert!((obs_flux.flux()[0] - expected_jy).abs() / expected_jy < 1e-3);
}

#[test]
fn convolves_and_matches_spectral_cube_with_tabulated_psfs() {
    let (n_spec, ny, nx) = (2, 41, 41);
    let scale = Angle::from_arcsec(0.02);
    let wcs = SpatialWcs::celestial_sin(160.0, -35.0, scale, nx, ny).unwrap();
    let axis = SpectralAxis::from_centers(
        RVector::from_vec(vec![1.65, 2.15]),
        SpectralUnit::Micrometer,
    )
    .unwrap();

    let src_beam = Beam::circular(Angle::from_arcsec(0.08)).unwrap();
    let tgt_beam = Beam::circular(Angle::from_arcsec(0.16)).unwrap();
    let src_psf = Psf::from_beam(src_beam, scale, Some((31, 31))).unwrap();
    let tgt_psf = Psf::from_beam(tgt_beam, scale, Some((31, 31))).unwrap();

    // Point source in channel 0 (flux 1.0) and channel 1 (flux 2.5).
    let mut raw = RTensor::zeros((n_spec, ny, nx));
    raw[[0, 20, 20]] = 1.0;
    raw[[1, 20, 20]] = 2.5;
    let cube = SpectralCube::new(raw, axis, wcs, FluxUnit::Jy).unwrap();

    let conv = cube
        .convolve_with_psf(&src_psf, None, ConvolveOptions::default())
        .unwrap();
    assert!(conv.beam().is_none());

    let matched = conv
        .match_psf(
            &src_psf,
            &tgt_psf,
            None,
            MatchingOptions {
                window: FourierWindow::SplitCosineBell {
                    alpha: 0.3,
                    beta: 0.35,
                },
                wiener: Some(1e-5),
                normalize: true,
            },
            ConvolveOptions::default(),
        )
        .unwrap();

    let direct_tgt = cube
        .convolve_with_psf(&tgt_psf, None, ConvolveOptions::default())
        .unwrap();

    for k in 0..n_spec {
        let l1: f64 = (0..ny)
            .flat_map(|y| (0..nx).map(move |x| (y, x)))
            .map(|(y, x)| (matched.data()[[k, y, x]] - direct_tgt.data()[[k, y, x]]).abs())
            .sum();
        let total: f64 = (0..ny)
            .flat_map(|y| (0..nx).map(move |x| (y, x)))
            .map(|(y, x)| matched.data()[[k, y, x]])
            .sum();
        let expected_total = if k == 0 { 1.0 } else { 2.5 };
        assert!(
            (total - expected_total).abs() < 1e-2,
            "channel {k} flux mismatch: {total} vs {expected_total}"
        );
        assert!(l1 / expected_total < 2e-2, "channel {k} L1 mismatch: {l1}");
    }

    // Pixel-scale mismatch is rejected.
    let wrong_psf = Psf::from_beam(src_beam, Angle::from_arcsec(0.05), Some((15, 15))).unwrap();
    assert!(matches!(
        cube.convolve_with_psf(&wrong_psf, None, ConvolveOptions::default()),
        Err(spectre::cube::CubeError::InvalidWcs(_))
    ));
}
