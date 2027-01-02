use std::fs;
use std::path::PathBuf;

use planetes_ext::types::{BTensor, RTensor, RVector};

use spectre::beam::FitsBeam;
use spectre::beam::{Angle, Beam};
use spectre::constants::SIGMA_TO_FWHM;
use spectre::cube::Map2D;
use spectre::cube::SpectrumAggregation;
use spectre::cube::{SpatialWcs, SpectralCube};
use spectre::spectrum::{DopplerConvention, FluxUnit, SpectralUnit};
use spectre::spectrum::{SpectralAxis, SpectralCoord};

fn temp_fits_path(label: &str) -> PathBuf {
    std::env::temp_dir().join(format!(
        "spectre_moments_{}_{}.fits",
        std::process::id(),
        label
    ))
}

fn build_synthetic_alma_disk_cube() -> (SpectralCube, BTensor) {
    let (n_spec, ny, nx) = (41_usize, 25_usize, 25_usize);
    let rest_hz = 230.538e9;
    let rest = SpectralCoord::from_hz(rest_hz).unwrap();

    // Build descending frequency axis spanning radio velocity [-5, +5] km/s (dv = 0.25 km/s).
    let vel_kms = RVector::linspace(-5.0, 5.0, n_spec);
    let freq_hz = vel_kms.mapv(|v| {
        DopplerConvention::Radio
            .velocity_mps_to_freq(v * 1e3, rest_hz)
            .unwrap()
    });
    let axis = SpectralAxis::from_centers(freq_hz, SpectralUnit::Hz)
        .unwrap()
        .with_rest(rest, DopplerConvention::Radio)
        .unwrap();
    assert!(!axis.is_ascending());

    let pix_scale = Angle::from_arcsec(0.05);
    let wcs = SpatialWcs::celestial_sin(165.466, -34.704, pix_scale, nx, ny).unwrap();

    let beams: Vec<Beam> = (0..n_spec)
        .map(|k| {
            let t = f64::from(u32::try_from(k).unwrap()) / 40.0;
            Beam::new(
                Angle::from_arcsec(0.16 + 0.02 * t),
                Angle::from_arcsec(0.12 + 0.01 * (1.0 - t)),
                Angle::from_deg(15.0 + 10.0 * t),
            )
            .unwrap()
        })
        .collect();

    // Rotating disk emission: dipole velocity field v0(x, y) = 2.5 * (dx / r),
    // local line dispersion sigma_v = 0.6 km/s, inside an annulus r in [2, 8] pixels.
    let cy = 12.0_f64;
    let cx = 12.0_f64;
    let sigma_v = 0.6_f64;
    let mut data = RTensor::zeros((n_spec, ny, nx));
    let mut disk_mask_3d = BTensor::from_elem((n_spec, ny, nx), false);

    for y in 0..ny {
        let dy = f64::from(u32::try_from(y).unwrap()) - cy;
        for x in 0..nx {
            let dx = f64::from(u32::try_from(x).unwrap()) - cx;
            let r = dx.hypot(dy);
            if (2.0..=8.0).contains(&r) {
                let v0 = 2.5 * (dx / r);
                for k in 0..n_spec {
                    let v = vel_kms[k];
                    let val = 0.1 * (-0.5 * ((v - v0) / sigma_v).powi(2)).exp();
                    data[[k, y, x]] = val;
                    if (v - v0).abs() <= 3.0 {
                        disk_mask_3d[[k, y, x]] = true;
                    }
                }
            }
        }
    }
    // Flag channel 0 as a missing/NaN channel across the entire cube.
    for y in 0..ny {
        for x in 0..nx {
            data[[0, y, x]] = f64::NAN;
        }
    }

    let cube = SpectralCube::new(data, axis, wcs, FluxUnit::JyPerBeam)
        .unwrap()
        .with_beam(FitsBeam::Table(beams))
        .unwrap();
    (cube, disk_mask_3d)
}

#[test]
fn end_to_end_alma_disk_cube_workflow_with_descending_axis_missing_channels_and_varying_beams() {
    let cube_path = temp_fits_path("alma_disk_cube");
    let mom0_path = temp_fits_path("alma_disk_mom0");
    let mom1_path = temp_fits_path("alma_disk_mom1");

    // 1. Build synthetic rotating disk cube, write to FITS, and reload from disk.
    let (input_cube, disk_mask_3d) = build_synthetic_alma_disk_cube();
    input_cube.write_fits_path(&cube_path).unwrap();

    let loaded = SpectralCube::from_fits_path(&cube_path).unwrap();
    assert!(!loaded.spectral_axis().is_ascending());
    assert!(loaded.is_masked(0, 12, 12));

    // 2. Convert descending frequency to ascending radio velocity (km/s).
    let vel_cube = loaded
        .with_spectral_unit(SpectralUnit::KilometersPerSecond, None, None)
        .unwrap();
    assert!(vel_cube.spectral_axis().is_ascending());

    // 3. Match varying channel beams to their common Gaussian beam.
    let matched = vel_cube.convolve_to_common_beam(None).unwrap();
    let Some(&FitsBeam::Single(common)) = matched.beam() else {
        panic!("expected single common beam after matching");
    };

    // 4. Apply Keplerian-style 3D inclusion mask and threshold mask.
    let masked = matched
        .with_included_mask_3d(&disk_mask_3d)
        .unwrap()
        .with_threshold_mask(1e-4);

    // 5. Extract integrated 1D disk spectrum (Jy) and verify line moments.
    let spec = masked
        .extract_spectrum(SpectrumAggregation::IntegratedFlux { distance_pc: None })
        .unwrap();
    assert!(spec.is_masked(0));
    let int_flux_jy_kms = spec.integrated_flux().unwrap().value;
    assert!(int_flux_jy_kms > 0.0);
    assert!(spec.centroid().unwrap().unwrap().value.abs() < 0.05);

    // 6. Compute Moment 0, Moment 1, Moment 2, linewidth_sigma, linewidth_fwhm, peak maps.
    let mom0 = masked.moment0().unwrap();
    let mom1 = masked.moment1().unwrap();
    let mom2 = masked.moment2_variance().unwrap();
    let lw_sig = masked.linewidth_sigma().unwrap();
    let lw_fwhm = masked.linewidth_fwhm().unwrap();
    let peak_i = masked.peak_intensity();
    let peak_v = masked.peak_coordinate();

    assert_eq!(mom0.unit(), "Jy/beam km/s");
    assert_eq!(mom1.unit(), "km/s");
    assert_eq!(mom2.unit(), "(km/s)^2");
    assert_eq!(lw_sig.unit(), "km/s");
    assert_eq!(peak_i.unit(), "Jy/beam");
    assert_eq!(peak_v.unit(), "km/s");
    assert_eq!(mom0.beam(), Some(common));

    // Spatial sum of Moment 0 divided by pixels-per-beam equals 1D integrated flux.
    let pix_area = masked.spatial_wcs().pixel_area(None).unwrap();
    let mom0_sum: f64 = mom0.data().iter().filter(|v| v.is_finite()).sum();
    let mom0_jy_kms = mom0_sum / common.pixels_per_beam(pix_area);
    assert!((mom0_jy_kms - int_flux_jy_kms).abs() / int_flux_jy_kms < 1e-10);

    // Opposite sides of the disk along the major axis have opposite velocities (~ +/- 2.5 km/s).
    let v_east = mom1.data()[[12, 17]];
    let v_west = mom1.data()[[12, 7]];
    assert!(v_east > 1.5 && v_west < -1.5);
    assert!((v_east + v_west).abs() < 0.15);
    assert!(mom1.data()[[17, 12]].abs() < 0.1);

    // Linewidth FWHM = sqrt(8 ln 2) * sigma everywhere finite.
    let sig_val = lw_sig.data()[[12, 17]];
    let fwhm_val = lw_fwhm.data()[[12, 17]];
    assert!(sig_val > 0.5 && sig_val < 1.2);
    assert!((fwhm_val - sig_val * SIGMA_TO_FWHM).abs() < 1e-12);
    assert!((mom2.data()[[12, 17]] - sig_val * sig_val).abs() < 1e-12);

    assert!(peak_i.data()[[12, 17]] > 0.0);
    assert!(peak_v.data()[[12, 17]] > 1.5);
    assert!(mom0.data()[[0, 0]].is_nan());
    assert!(peak_i.data()[[0, 0]].is_nan());

    // 7. Write Moment 0 and Moment 1 to 2D FITS and verify roundtrip of WCS, BUNIT, Beam, and data.
    mom0.write_fits_path(&mom0_path).unwrap();
    mom1.write_fits_path(&mom1_path).unwrap();

    let mom0_rt = Map2D::from_fits_path(&mom0_path).unwrap();
    assert_eq!(mom0_rt.unit(), "Jy/beam km/s");
    assert_eq!(mom0_rt.spatial_wcs(), mom0.spatial_wcs());
    assert!(
        mom0_rt
            .beam()
            .unwrap()
            .approx_eq(common, Angle::from_arcsec(1e-9))
    );
    assert!((mom0_rt.data()[[12, 17]] - mom0.data()[[12, 17]]).abs() < 1e-12);
    assert!(mom0_rt.data()[[0, 0]].is_nan());

    let mom1_rt = Map2D::from_fits_path(&mom1_path).unwrap();
    assert_eq!(mom1_rt.unit(), "km/s");
    assert!((mom1_rt.data()[[12, 17]] - v_east).abs() < 1e-12);

    let _ = fs::remove_file(&cube_path);
    let _ = fs::remove_file(&mom0_path);
    let _ = fs::remove_file(&mom1_path);
}

#[test]
fn map2d_convolves_and_matches_tabulated_psfs_with_masked_pixels() {
    use planetes_ext::types::RMatrix;

    use spectre::psf::FourierWindow;
    use spectre::psf::{ConvolveOptions, MatchingOptions, Psf};

    let (ny, nx) = (41, 41);
    let scale = Angle::from_mas(12.25);
    let wcs = SpatialWcs::celestial_sin(160.0, -35.0, scale, nx, ny).unwrap();

    let src_psf = Psf::from_beam(
        Beam::circular(Angle::from_mas(45.0)).unwrap(),
        scale,
        Some((31, 31)),
    )
    .unwrap();
    let tgt_psf = Psf::from_beam(
        Beam::circular(Angle::from_mas(90.0)).unwrap(),
        scale,
        Some((31, 31)),
    )
    .unwrap();

    let mut img = RMatrix::zeros((ny, nx));
    img[[20, 28]] = 3.0; // Off-center point source (outside inner working angle).
    img[[20, 20]] = f64::NAN; // Masked coronagraphic center pixel.

    let map = Map2D::new(img, wcs, "MJy/sr", None).unwrap();
    let obs = map
        .convolve_with_psf(&src_psf, None, ConvolveOptions::default())
        .unwrap();
    assert!(obs.data()[[20, 20]].is_nan());
    assert_eq!(obs.unit(), "MJy/sr");

    let matched = obs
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
    assert!(matched.data()[[20, 20]].is_nan());

    let direct_tgt = map
        .convolve_with_psf(&tgt_psf, None, ConvolveOptions::default())
        .unwrap();
    let mut l1 = 0.0;
    for y in 0..ny {
        for x in 0..nx {
            if matched.data()[[y, x]].is_finite() && direct_tgt.data()[[y, x]].is_finite() {
                l1 += (matched.data()[[y, x]] - direct_tgt.data()[[y, x]]).abs();
            }
        }
    }
    assert!(l1 / 3.0 < 2e-2, "Map2D PSF matching L1 mismatch: {l1}");
}

#[test]
fn cube_write_fits_create_appends_map2d_extensions() {
    use planetes_ext::types::RMatrix;

    let path = temp_fits_path("cube_with_map_ext");
    let wcs = SpatialWcs::physical_au(-10.0, -10.0, 5.0, 5.0).unwrap();
    let freq = RVector::linspace(230.0e9, 230.2e9, 3);
    let axis = SpectralAxis::from_centers(freq, SpectralUnit::Hz).unwrap();
    let cube = SpectralCube::new(
        RTensor::from_elem((3, 5, 5), 1.5),
        axis,
        wcs.clone(),
        FluxUnit::ErgPerSPerCm2PerHzPerSr,
    )
    .unwrap();

    let int_map = Map2D::new(
        RMatrix::from_elem((5, 5), 2.25),
        wcs.clone(),
        "erg s-1 cm-2 sr-1",
        None,
    )
    .unwrap();
    let tau_map = Map2D::new(RMatrix::from_elem((5, 5), 0.75), wcs, "", None).unwrap();

    let mut fptr = cube.write_fits_create(&path).unwrap();
    let primary = fptr.primary_hdu().unwrap();
    primary
        .write_key(&mut fptr, "DIST", (100.0_f64, "[pc]"))
        .unwrap();
    let _ = int_map.write_fits_extension(&mut fptr, "IntMap").unwrap();
    let _ = tau_map.write_fits_extension(&mut fptr, "TauMap").unwrap();
    drop(fptr);

    let rt_cube = SpectralCube::from_fits_path(&path).unwrap();
    assert_eq!(rt_cube.shape(), (3, 5, 5));

    let rt_int = Map2D::from_fits_path_hdu(&path, "IntMap").unwrap();
    assert_eq!(rt_int.unit(), "erg s-1 cm-2 sr-1");
    assert!((rt_int.data()[[2, 3]] - 2.25).abs() < 1e-12);

    let rt_tau = Map2D::from_fits_path_hdu(&path, "TauMap").unwrap();
    assert_eq!(rt_tau.unit(), "");
    assert!((rt_tau.data()[[2, 3]] - 0.75).abs() < 1e-12);

    let _ = fs::remove_file(&path);
}
