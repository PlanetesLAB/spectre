use std::env;
use std::fs;
use std::path::PathBuf;
use std::sync::atomic::AtomicUsize;
use std::sync::atomic::Ordering;

use fitsio::FitsFile;
use fitsio::images::ImageDescription;
use fitsio::images::ImageType;
use planetes_ext::types::{BMatrix, RVector};

use spectre::beam::{Angle, Beam, SurfaceBrightness};
use spectre::cube::CubeError;
use spectre::cube::SpectrumAggregation;
use spectre::cube::{Map2D, SpectralCube};
use spectre::psf::FourierWindow;
use spectre::psf::{ConvolveOptions, MatchingOptions, Psf};
use spectre::spectrum::{
    AirRefraction, BaselineModel, DopplerConvention, ExtrapolationMode, FluxUnit, SpectralUnit,
    VelocityFrame,
};
use spectre::spectrum::{SkyCoord, SpectralAxis, SpectralCoord};

static COUNTER: AtomicUsize = AtomicUsize::new(0);

fn temp_fits(name: &str) -> PathBuf {
    let id = COUNTER.fetch_add(1, Ordering::Relaxed);
    env::temp_dir().join(format!(
        "spectre_ifu_{name}_{}_{id}.fits",
        std::process::id()
    ))
}

#[expect(
    clippy::cast_precision_loss,
    reason = "small synthetic cube indices in tests"
)]
const fn idx_f64(i: usize) -> f64 {
    i as f64
}

#[test]
fn jwst_miri_mrs_sci_extension_flux_extraction_continuum_and_moments() {
    let path = temp_fits("jwst_miri_mrs");
    let mom0_path = temp_fits("jwst_miri_mrs_mom0");
    let (n_spec, ny, nx) = (41, 15, 15);
    let pix_arcsec = 0.13;
    let pix_deg = pix_arcsec / 3600.0;
    let lam0_um = 5.000;
    let dlam_um = 0.002;
    let line_center_um = 5.040;
    let sigma_um = 0.006;

    // Multi-extension FITS with empty primary HDU and 3D "SCI" cube in MJy/sr.
    let mut fits = FitsFile::create(&path).overwrite().open().unwrap();
    let desc = ImageDescription {
        data_type: ImageType::Double,
        dimensions: &[n_spec, ny, nx],
    };
    let sci = fits.create_image("SCI", &desc).unwrap();

    let mut buf = Vec::with_capacity(n_spec * ny * nx);
    for k in 0..n_spec {
        let lam = lam0_um + idx_f64(k) * dlam_um;
        let line = 250.0 * (-0.5 * ((lam - line_center_um) / sigma_um).powi(2)).exp();
        for y in 0..ny {
            for x in 0..nx {
                if y == 0 || x == 0 {
                    // Simulated IFU footprint NaN border.
                    buf.push(f64::NAN);
                } else if (5..10).contains(&y) && (5..10).contains(&x) {
                    buf.push(100.0 + line);
                } else {
                    buf.push(0.0);
                }
            }
        }
    }
    sci.write_image(&mut fits, &buf).unwrap();
    sci.write_key(&mut fits, "CTYPE1", "RA---TAN").unwrap();
    sci.write_key(&mut fits, "CTYPE2", "DEC--TAN").unwrap();
    sci.write_key(&mut fits, "CTYPE3", "WAVE").unwrap();
    sci.write_key(&mut fits, "CUNIT1", "deg").unwrap();
    sci.write_key(&mut fits, "CUNIT2", "deg").unwrap();
    sci.write_key(&mut fits, "CUNIT3", "um").unwrap();
    sci.write_key(&mut fits, "CRPIX1", 8.0_f64).unwrap();
    sci.write_key(&mut fits, "CRPIX2", 8.0_f64).unwrap();
    sci.write_key(&mut fits, "CRPIX3", 1.0_f64).unwrap();
    sci.write_key(&mut fits, "CRVAL1", 165.466_f64).unwrap();
    sci.write_key(&mut fits, "CRVAL2", -34.704_f64).unwrap();
    sci.write_key(&mut fits, "CRVAL3", lam0_um).unwrap();
    sci.write_key(&mut fits, "CDELT1", -pix_deg).unwrap();
    sci.write_key(&mut fits, "CDELT2", pix_deg).unwrap();
    sci.write_key(&mut fits, "CDELT3", dlam_um).unwrap();
    sci.write_key(&mut fits, "BUNIT", "MJy/sr").unwrap();
    drop(fits);

    let cube = SpectralCube::from_fits_path_hdu(&path, "SCI").unwrap();
    assert_eq!(cube.shape(), (n_spec, ny, nx));
    assert_eq!(cube.flux_unit(), FluxUnit::MJyPerSr);
    assert_eq!(cube.spectral_axis().unit(), SpectralUnit::Micrometer);
    assert!(cube.is_masked(0, 0, 0));

    let cut = cube.spatial_cutout(3..12, 3..12).unwrap();
    let slab = cut.spectral_slab(5.010, 5.070).unwrap();
    let spec = slab
        .extract_spectrum(SpectrumAggregation::IntegratedFlux { distance_pc: None })
        .unwrap();
    assert_eq!(spec.flux_unit(), FluxUnit::Jy);

    // Check flux density at first slab channel (5.010 um): 25 pixels * (100 + wing) MJy/sr * Omega_pix -> Jy.
    let pix_area = cube.spatial_wcs().pixel_area(None).unwrap();
    let line_at_first = 250.0 * (-0.5 * ((5.010 - line_center_um) / sigma_um).powi(2)).exp();
    let expected_first_jy =
        25.0 * SurfaceBrightness::from_mjy_per_sr(100.0 + line_at_first).as_jy_per_pixel(pix_area);
    let cont_sub = spec
        .subtract_continuum(
            BaselineModel::Median,
            Some(&[(5.010, 5.020), (5.060, 5.070)]),
        )
        .unwrap();
    assert!((spec.flux()[0] - expected_first_jy).abs() / expected_first_jy < 1e-12);

    let centroid = cont_sub
        .slab(5.022, 5.058)
        .unwrap()
        .centroid()
        .unwrap()
        .unwrap();
    assert!((centroid.value - line_center_um).abs() < 1e-5);

    let mom0 = slab.moment0().unwrap();
    let mom1 = slab.moment1().unwrap();
    assert_eq!(mom0.unit(), "MJy/sr um");
    assert_eq!(mom1.unit(), "um");
    assert!((mom1.data()[[4, 4]] - line_center_um).abs() < 1e-4);

    mom0.write_fits_path(&mom0_path).unwrap();
    let mom0_rt = Map2D::from_fits_path(&mom0_path).unwrap();
    assert!((mom0_rt.data()[[4, 4]] - mom0.data()[[4, 4]]).abs() < 1e-12);

    let _ = fs::remove_file(&path);
    let _ = fs::remove_file(&mom0_path);
}

#[test]
fn jwst_nirspec_ifu_psf_matching_and_optical_velocity_moments() {
    let path = temp_fits("jwst_nirspec_ifu");
    let (n_spec, ny, nx) = (25, 25, 25);
    let scale = Angle::from_arcsec(0.10);
    let rest_br_gamma_um = 2.166_12;
    let lam0_um = 2.161_32;
    let dlam_um = 0.000_40;

    let src_psf = Psf::from_beam(
        Beam::circular(Angle::from_arcsec(0.18)).unwrap(),
        scale,
        Some((19, 19)),
    )
    .unwrap();
    let tgt_psf = Psf::from_beam(
        Beam::circular(Angle::from_arcsec(0.30)).unwrap(),
        scale,
        Some((19, 19)),
    )
    .unwrap();

    // Two sources separated horizontally with opposite Br-gamma velocity offsets (+/- 150 km/s).
    let mut fits = FitsFile::create(&path).overwrite().open().unwrap();
    let desc = ImageDescription {
        data_type: ImageType::Double,
        dimensions: &[n_spec, ny, nx],
    };
    let sci = fits.create_image("SCI", &desc).unwrap();

    let c_kms = 299_792.458;
    let lam_west = rest_br_gamma_um * (1.0 - 150.0 / c_kms);
    let lam_east = rest_br_gamma_um * (1.0 + 150.0 / c_kms);
    let sig_lam = 0.000_8;

    let mut buf = Vec::with_capacity(n_spec * ny * nx);
    for k in 0..n_spec {
        let lam = lam0_um + idx_f64(k) * dlam_um;
        let f_west = 500.0 * (-0.5 * ((lam - lam_west) / sig_lam).powi(2)).exp();
        let f_east = 500.0 * (-0.5 * ((lam - lam_east) / sig_lam).powi(2)).exp();
        for y in 0..ny {
            for x in 0..nx {
                let val = if y == 12 && x == 8 {
                    f_west
                } else if y == 12 && x == 16 {
                    f_east
                } else {
                    0.0
                };
                buf.push(val);
            }
        }
    }
    sci.write_image(&mut fits, &buf).unwrap();
    sci.write_key(&mut fits, "CTYPE1", "RA---TAN").unwrap();
    sci.write_key(&mut fits, "CTYPE2", "DEC--TAN").unwrap();
    sci.write_key(&mut fits, "CTYPE3", "WAVE").unwrap();
    sci.write_key(&mut fits, "CUNIT1", "deg").unwrap();
    sci.write_key(&mut fits, "CUNIT2", "deg").unwrap();
    sci.write_key(&mut fits, "CUNIT3", "um").unwrap();
    sci.write_key(&mut fits, "CRPIX1", 13.0_f64).unwrap();
    sci.write_key(&mut fits, "CRPIX2", 13.0_f64).unwrap();
    sci.write_key(&mut fits, "CRPIX3", 1.0_f64).unwrap();
    sci.write_key(&mut fits, "CRVAL1", 240.0_f64).unwrap();
    sci.write_key(&mut fits, "CRVAL2", -20.0_f64).unwrap();
    sci.write_key(&mut fits, "CRVAL3", lam0_um).unwrap();
    sci.write_key(&mut fits, "CDELT1", -scale.as_deg()).unwrap();
    sci.write_key(&mut fits, "CDELT2", scale.as_deg()).unwrap();
    sci.write_key(&mut fits, "CDELT3", dlam_um).unwrap();
    sci.write_key(&mut fits, "RESTWAV", rest_br_gamma_um * 1e-6)
        .unwrap();
    sci.write_key(&mut fits, "BUNIT", "MJy/sr").unwrap();
    drop(fits);

    let raw = SpectralCube::from_fits_path_hdu(&path, "SCI").unwrap();
    let obs = raw
        .convolve_with_psf(&src_psf, None, ConvolveOptions::default())
        .unwrap();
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
                wiener: Some(1e-4),
                normalize: true,
            },
            ConvolveOptions::default(),
        )
        .unwrap();

    let v_west = pixel_velocity_centroid(&matched, 12, 8, rest_br_gamma_um);
    assert!((v_west + 150.0).abs() < 5.0, "v_west={v_west}");

    let v_east = pixel_velocity_centroid(&matched, 12, 16, rest_br_gamma_um);
    assert!((v_east - 150.0).abs() < 5.0, "v_east={v_east}");

    let _ = fs::remove_file(&path);
}

fn pixel_velocity_centroid(cube: &SpectralCube, py: usize, px: usize, rest_um: f64) -> f64 {
    let (_, ny, nx) = cube.shape();
    let mut mask = BMatrix::from_elem((ny, nx), false);
    mask[[py, px]] = true;
    cube.with_spatial_mask(&mask)
        .unwrap()
        .extract_spectrum(SpectrumAggregation::Sum)
        .unwrap()
        .with_spectral_unit(
            SpectralUnit::KilometersPerSecond,
            Some(SpectralCoord::new(rest_um, SpectralUnit::Micrometer).unwrap()),
            Some(DopplerConvention::Optical),
        )
        .unwrap()
        .centroid()
        .unwrap()
        .unwrap()
        .value
}

#[test]
fn vlt_muse_data_extension_cd_matrix_awav_scaled_bunit_and_air_to_vacuum() {
    let path = temp_fits("vlt_muse");
    let (n_spec, ny, nx) = (25, 9, 9);
    let pix_deg = 0.20 / 3600.0;
    let theta = 15.0_f64.to_radians();
    let (sin_t, cos_t) = theta.sin_cos();

    // MUSE H-alpha in standard air: 6562.801 A (vacuum 6564.614 A).
    let lam0_a = 6547.801;
    let dlam_a = 1.25;
    let h_alpha_air = 6562.801;
    let sigma_a = 1.5;

    let mut fits = FitsFile::create(&path).overwrite().open().unwrap();
    let desc = ImageDescription {
        data_type: ImageType::Double,
        dimensions: &[n_spec, ny, nx],
    };
    let data_hdu = fits.create_image("DATA", &desc).unwrap();

    let mut buf = Vec::with_capacity(n_spec * ny * nx);
    for k in 0..n_spec {
        let lam = lam0_a + idx_f64(k) * dlam_a;
        // Stored in 10^-20 erg/s/cm^2/Angstrom (peak 500 -> 5e-18 erg/s/cm^2/A).
        let profile = 500.0 * (-0.5 * ((lam - h_alpha_air) / sigma_a).powi(2)).exp();
        for y in 0..ny {
            for x in 0..nx {
                buf.push(if y == 4 && x == 4 { profile } else { 0.0 });
            }
        }
    }
    data_hdu.write_image(&mut fits, &buf).unwrap();
    data_hdu.write_key(&mut fits, "CTYPE1", "RA---TAN").unwrap();
    data_hdu.write_key(&mut fits, "CTYPE2", "DEC--TAN").unwrap();
    data_hdu.write_key(&mut fits, "CTYPE3", "AWAV").unwrap();
    data_hdu.write_key(&mut fits, "CUNIT1", "deg").unwrap();
    data_hdu.write_key(&mut fits, "CUNIT2", "deg").unwrap();
    data_hdu.write_key(&mut fits, "CUNIT3", "Angstrom").unwrap();
    data_hdu.write_key(&mut fits, "CRPIX1", 5.0_f64).unwrap();
    data_hdu.write_key(&mut fits, "CRPIX2", 5.0_f64).unwrap();
    data_hdu.write_key(&mut fits, "CRPIX3", 1.0_f64).unwrap();
    data_hdu
        .write_key(&mut fits, "CRVAL1", 165.466_f64)
        .unwrap();
    data_hdu
        .write_key(&mut fits, "CRVAL2", -34.704_f64)
        .unwrap();
    data_hdu.write_key(&mut fits, "CRVAL3", lam0_a).unwrap();
    data_hdu
        .write_key(&mut fits, "CD1_1", -pix_deg * cos_t)
        .unwrap();
    data_hdu
        .write_key(&mut fits, "CD1_2", pix_deg * sin_t)
        .unwrap();
    data_hdu
        .write_key(&mut fits, "CD2_1", pix_deg * sin_t)
        .unwrap();
    data_hdu
        .write_key(&mut fits, "CD2_2", pix_deg * cos_t)
        .unwrap();
    data_hdu.write_key(&mut fits, "CD3_3", dlam_a).unwrap();
    data_hdu
        .write_key(&mut fits, "BUNIT", "10**(-20)*erg/s/cm**2/Angstrom")
        .unwrap();
    drop(fits);

    let cube = SpectralCube::from_fits_path_hdu(&path, "DATA").unwrap();
    assert_eq!(cube.flux_unit(), FluxUnit::ErgPerSPerCm2PerAngstrom);
    assert_eq!(cube.spectral_axis().unit(), SpectralUnit::Angstrom);
    let (dx, dy) = cube.spatial_wcs().pixel_scales(None).unwrap();
    assert!((dx.as_arcsec() - 0.20).abs() < 1e-10);
    assert!((dy.as_arcsec() - 0.20).abs() < 1e-10);

    // Peak voxel was rescaled from 500 * 1e-20 -> 5e-18 erg/s/cm^2/A.
    let spec_air = cube.extract_spectrum(SpectrumAggregation::Sum).unwrap();
    assert!((spec_air.flux()[12] - 5.0e-18).abs() < 1e-28);
    assert!((spec_air.centroid().unwrap().unwrap().value - h_alpha_air).abs() < 1e-6);

    // Explicit air -> vacuum conversion shifts H-alpha from 6562.801 A to 6564.614 A.
    let spec_vac = spec_air
        .to_vacuum_wavelengths(AirRefraction::Morton2000)
        .unwrap();
    let vac_centroid = spec_vac.centroid().unwrap().unwrap().value;
    assert!(
        (vac_centroid - 6564.614).abs() < 1e-2,
        "vacuum H-alpha centroid = {vac_centroid}"
    );

    // Shift from Barycentric to LSRK and verify reversibility.
    let target = SkyCoord::new(Angle::from_deg(165.466), Angle::from_deg(-34.704)).unwrap();
    let spec_lsrk = spec_vac
        .to_velocity_frame(
            VelocityFrame::Barycentric,
            VelocityFrame::Lsrk,
            target,
            None,
            None,
        )
        .unwrap();
    let spec_back = spec_lsrk
        .to_velocity_frame(
            VelocityFrame::Lsrk,
            VelocityFrame::Barycentric,
            target,
            None,
            None,
        )
        .unwrap();
    assert!((spec_back.centroid().unwrap().unwrap().value - vac_centroid).abs() < 1e-10);

    let _ = fs::remove_file(&path);
}

#[test]
fn vlt_eris_spiffier_psf_convolution_and_flux_conservation() {
    let path = temp_fits("vlt_eris");
    let (n_spec, ny, nx) = (15, 25, 25);
    let scale = Angle::from_mas(25.0);
    let lam0_um = 2.150;
    let dlam_um = 0.002;

    let desc = ImageDescription {
        data_type: ImageType::Double,
        dimensions: &[n_spec, ny, nx],
    };
    let mut fits = FitsFile::create(&path)
        .with_custom_primary(&desc)
        .overwrite()
        .open()
        .unwrap();
    let primary = fits.primary_hdu().unwrap();

    let mut buf = Vec::with_capacity(n_spec * ny * nx);
    for k in 0..n_spec {
        let f_k = 1.0 + 0.1 * idx_f64(k);
        for y in 0..ny {
            for x in 0..nx {
                buf.push(if y == 12 && x == 12 { f_k } else { 0.0 });
            }
        }
    }
    primary.write_image(&mut fits, &buf).unwrap();
    primary.write_key(&mut fits, "CTYPE1", "RA---TAN").unwrap();
    primary.write_key(&mut fits, "CTYPE2", "DEC--TAN").unwrap();
    primary.write_key(&mut fits, "CTYPE3", "WAVE").unwrap();
    primary.write_key(&mut fits, "CUNIT1", "deg").unwrap();
    primary.write_key(&mut fits, "CUNIT2", "deg").unwrap();
    primary.write_key(&mut fits, "CUNIT3", "um").unwrap();
    primary.write_key(&mut fits, "CRPIX1", 13.0_f64).unwrap();
    primary.write_key(&mut fits, "CRPIX2", 13.0_f64).unwrap();
    primary.write_key(&mut fits, "CRPIX3", 1.0_f64).unwrap();
    primary.write_key(&mut fits, "CRVAL1", 240.0_f64).unwrap();
    primary.write_key(&mut fits, "CRVAL2", -25.0_f64).unwrap();
    primary.write_key(&mut fits, "CRVAL3", lam0_um).unwrap();
    primary
        .write_key(&mut fits, "CDELT1", -scale.as_deg())
        .unwrap();
    primary
        .write_key(&mut fits, "CDELT2", scale.as_deg())
        .unwrap();
    primary.write_key(&mut fits, "CDELT3", dlam_um).unwrap();
    primary.write_key(&mut fits, "BUNIT", "W/m**2/um").unwrap();
    drop(fits);

    let cube = SpectralCube::from_fits_path(&path).unwrap();
    assert_eq!(cube.flux_unit(), FluxUnit::WPerM2PerUm);

    let eris_psf = Psf::from_beam(
        Beam::circular(Angle::from_mas(65.0)).unwrap(),
        scale,
        Some((17, 17)),
    )
    .unwrap();
    let convolved = cube
        .convolve_with_psf(&eris_psf, None, ConvolveOptions::default())
        .unwrap();

    let raw_sum = cube.extract_spectrum(SpectrumAggregation::Sum).unwrap();
    let conv_sum = convolved
        .extract_spectrum(SpectrumAggregation::Sum)
        .unwrap();
    for k in 0..n_spec {
        assert!((conv_sum.flux()[k] - raw_sum.flux()[k]).abs() < 1e-6);
    }

    let _ = fs::remove_file(&path);
}

#[test]
fn keck_osiris_cd_matrix_nm_slab_moments_and_unit_conversions() {
    let path = temp_fits("keck_osiris");
    let (n_spec, ny, nx) = (21, 11, 11);
    let pix_deg = Angle::from_mas(20.0).as_deg();
    let lam0_nm = 2163.5;
    let dlam_nm = 0.25;
    let line_nm = 2166.0;

    let desc = ImageDescription {
        data_type: ImageType::Double,
        dimensions: &[n_spec, ny, nx],
    };
    let mut fits = FitsFile::create(&path)
        .with_custom_primary(&desc)
        .overwrite()
        .open()
        .unwrap();
    let primary = fits.primary_hdu().unwrap();

    let mut buf = Vec::with_capacity(n_spec * ny * nx);
    for k in 0..n_spec {
        let lam = lam0_nm + idx_f64(k) * dlam_nm;
        let val = 10.0 * (-0.5 * ((lam - line_nm) / 0.4).powi(2)).exp();
        for y in 0..ny {
            for x in 0..nx {
                buf.push(if (4..7).contains(&y) && (4..7).contains(&x) {
                    val
                } else {
                    0.0
                });
            }
        }
    }
    primary.write_image(&mut fits, &buf).unwrap();
    primary.write_key(&mut fits, "CTYPE1", "RA---TAN").unwrap();
    primary.write_key(&mut fits, "CTYPE2", "DEC--TAN").unwrap();
    primary.write_key(&mut fits, "CTYPE3", "WAVE").unwrap();
    primary.write_key(&mut fits, "CUNIT1", "deg").unwrap();
    primary.write_key(&mut fits, "CUNIT2", "deg").unwrap();
    primary.write_key(&mut fits, "CUNIT3", "nm").unwrap();
    primary.write_key(&mut fits, "CRPIX1", 6.0_f64).unwrap();
    primary.write_key(&mut fits, "CRPIX2", 6.0_f64).unwrap();
    primary.write_key(&mut fits, "CRPIX3", 1.0_f64).unwrap();
    primary.write_key(&mut fits, "CRVAL1", 65.0_f64).unwrap();
    primary.write_key(&mut fits, "CRVAL2", 26.0_f64).unwrap();
    primary.write_key(&mut fits, "CRVAL3", lam0_nm).unwrap();
    primary.write_key(&mut fits, "CD1_1", -pix_deg).unwrap();
    primary.write_key(&mut fits, "CD2_2", pix_deg).unwrap();
    primary.write_key(&mut fits, "CD3_3", dlam_nm).unwrap();
    primary
        .write_key(&mut fits, "BUNIT", "erg/s/cm**2/Angstrom")
        .unwrap();
    drop(fits);

    let cube = SpectralCube::from_fits_path(&path).unwrap();
    assert_eq!(cube.spectral_axis().unit(), SpectralUnit::Nanometer);
    assert_eq!(cube.flux_unit(), FluxUnit::ErgPerSPerCm2PerAngstrom);

    let slab = cube.spectral_slab(2164.5, 2167.5).unwrap();
    let peak_lam = slab.peak_coordinate();
    assert_eq!(peak_lam.unit(), "nm");
    assert!((peak_lam.data()[[5, 5]] - line_nm).abs() < 1e-12);

    let spec_um = slab
        .extract_spectrum(SpectrumAggregation::Sum)
        .unwrap()
        .with_spectral_unit(SpectralUnit::Micrometer, None, None)
        .unwrap();
    assert!((spec_um.centroid().unwrap().unwrap().value - 2.166).abs() < 1e-6);

    let _ = fs::remove_file(&path);
}

#[test]
fn subaru_charis_hdu1_wave_log_roundtrip_and_uniform_resampling() {
    let path = temp_fits("subaru_charis");
    let rt_path = temp_fits("subaru_charis_rt");
    let (n_spec, ny, nx) = (22, 11, 11);
    let pix_deg = Angle::from_mas(16.2).as_deg();

    // Broadband CHARIS WAVE-LOG axis from 1160 nm across 22 channels at constant R ~ 20.
    let lam0_nm = 1160.0;
    let d_ln = (2370.0_f64 / lam0_nm).ln() / idx_f64(n_spec - 1);
    let cdelt3_log = lam0_nm * d_ln;

    let mut fits = FitsFile::create(&path).overwrite().open().unwrap();
    let desc = ImageDescription {
        data_type: ImageType::Double,
        dimensions: &[n_spec, ny, nx],
    };
    let hdu1 = fits.create_image("SCI", &desc).unwrap();

    // Flat 2.0 Jy point source across all 22 channels.
    let mut buf = Vec::with_capacity(n_spec * ny * nx);
    for _k in 0..n_spec {
        for y in 0..ny {
            for x in 0..nx {
                buf.push(if y == 5 && x == 5 { 2.0 } else { 0.0 });
            }
        }
    }
    hdu1.write_image(&mut fits, &buf).unwrap();
    hdu1.write_key(&mut fits, "CTYPE1", "RA---TAN").unwrap();
    hdu1.write_key(&mut fits, "CTYPE2", "DEC--TAN").unwrap();
    hdu1.write_key(&mut fits, "CTYPE3", "WAVE-LOG").unwrap();
    hdu1.write_key(&mut fits, "CUNIT1", "deg").unwrap();
    hdu1.write_key(&mut fits, "CUNIT2", "deg").unwrap();
    hdu1.write_key(&mut fits, "CUNIT3", "nm").unwrap();
    hdu1.write_key(&mut fits, "CRPIX1", 6.0_f64).unwrap();
    hdu1.write_key(&mut fits, "CRPIX2", 6.0_f64).unwrap();
    hdu1.write_key(&mut fits, "CRPIX3", 1.0_f64).unwrap();
    hdu1.write_key(&mut fits, "CRVAL1", 150.0_f64).unwrap();
    hdu1.write_key(&mut fits, "CRVAL2", -10.0_f64).unwrap();
    hdu1.write_key(&mut fits, "CRVAL3", lam0_nm).unwrap();
    hdu1.write_key(&mut fits, "CD1_1", -pix_deg).unwrap();
    hdu1.write_key(&mut fits, "CD2_2", pix_deg).unwrap();
    hdu1.write_key(&mut fits, "CD3_3", cdelt3_log).unwrap();
    hdu1.write_key(&mut fits, "BUNIT", "Jy/pixel").unwrap();
    drop(fits);

    // Load by 0-based HDU index 1 (CHARIS multi-extension convention).
    let cube = SpectralCube::from_fits_path_hdu(&path, 1).unwrap();
    let vals = cube.spectral_axis().values();
    assert!((vals[0] - lam0_nm).abs() < 1e-10);
    assert!((vals[n_spec - 1] - 2370.0).abs() < 1e-10);
    for k in 0..(n_spec - 1) {
        let ratio = vals[k + 1] / vals[k];
        assert!((ratio - d_ln.exp()).abs() < 1e-12);
    }

    // Roundtrip through write_fits_path preserves WAVE-LOG spacing to machine precision.
    cube.write_fits_path(&rt_path).unwrap();
    let rt = SpectralCube::from_fits_path(&rt_path).unwrap();
    for k in 0..n_spec {
        assert!((rt.spectral_axis().values()[k] - vals[k]).abs() < 1e-10);
    }

    // Flux-conserving resampling of the log-spaced spectrum onto a uniform wavelength grid.
    let spec = cube
        .extract_spectrum(SpectrumAggregation::IntegratedFlux { distance_pc: None })
        .unwrap();
    let uniform = SpectralAxis::from_centers(
        RVector::from_shape_fn(10, |i| 1300.0 + 100.0 * idx_f64(i)),
        SpectralUnit::Nanometer,
    )
    .unwrap();
    let resampled = spec
        .resample_flux_conserving(&uniform, ExtrapolationMode::NanFill)
        .unwrap();
    for k in 0..resampled.len() {
        assert!((resampled.flux()[k] - 2.0).abs() < 1e-12);
    }

    let _ = fs::remove_file(&path);
    let _ = fs::remove_file(&rt_path);
}

#[test]
fn rejects_case_ambiguous_mjy_unit_mismatches() {
    let path = temp_fits("bad_bunit_case");
    let desc = ImageDescription {
        data_type: ImageType::Double,
        dimensions: &[2, 2, 2],
    };
    let mut fits = FitsFile::create(&path)
        .with_custom_primary(&desc)
        .overwrite()
        .open()
        .unwrap();
    let primary = fits.primary_hdu().unwrap();
    primary.write_image(&mut fits, &[1.0_f64; 8]).unwrap();
    primary.write_key(&mut fits, "CDELT1", -0.001_f64).unwrap();
    primary.write_key(&mut fits, "CDELT2", 0.001_f64).unwrap();
    primary.write_key(&mut fits, "CRVAL3", 1.0_f64).unwrap();
    primary.write_key(&mut fits, "CDELT3", 0.1_f64).unwrap();
    primary.write_key(&mut fits, "CTYPE3", "WAVE").unwrap();
    primary.write_key(&mut fits, "CUNIT3", "um").unwrap();
    primary.write_key(&mut fits, "BUNIT", "mJy/sr").unwrap();
    drop(fits);

    let err = SpectralCube::from_fits_path(&path).unwrap_err();
    assert!(matches!(err, CubeError::UnsupportedFitsUnit(_)));

    let _ = fs::remove_file(&path);
}
