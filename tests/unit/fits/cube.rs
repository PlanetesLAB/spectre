use std::fs;
use std::path::PathBuf;

use fitsio::FitsFile;
use fitsio::images::ImageDescription;
use fitsio::images::ImageType;
use planetes_ext::types::{RTensor, RVector};

use spectre::beam::FitsBeam;
use spectre::beam::{Angle, Beam};
use spectre::cube::SpatialAxisUnit;
use spectre::cube::{SpatialWcs, SpectralCube};
use spectre::spectrum::{DopplerConvention, FluxUnit, SpectralUnit};
use spectre::spectrum::{SpectralAxis, SpectralCoord};

fn temp_fits_path(label: &str) -> PathBuf {
    std::env::temp_dir().join(format!(
        "spectre_cube_{}_{}.fits",
        std::process::id(),
        label
    ))
}

#[test]
fn roundtrips_3d_alma_cube_with_descending_axis_beams_table_cutout_and_slab() {
    let path = temp_fits_path("alma_varying_beams");
    let n_spec = 5;
    let ny = 6;
    let nx = 8;

    let data = RTensor::from_shape_fn((n_spec, ny, nx), |(k, y, x)| {
        f64::from(u32::try_from(k * 100 + y * 10 + x).unwrap())
    });
    let rest = SpectralCoord::from_ghz(230.538).unwrap();
    // Descending frequency axis (typical of ALMA spectral windows).
    let freq_hz = RVector::from_vec(vec![230.542e9, 230.540e9, 230.538e9, 230.536e9, 230.534e9]);
    let axis = SpectralAxis::from_centers(freq_hz, SpectralUnit::Hz)
        .unwrap()
        .with_rest(rest, DopplerConvention::Radio)
        .unwrap();
    let wcs =
        SpatialWcs::celestial_sin(165.466, -34.704, Angle::from_arcsec(0.05), nx, ny).unwrap();
    let beams: Vec<Beam> = (0..n_spec)
        .map(|k| {
            let delta = 0.01 * f64::from(u32::try_from(k).unwrap());
            Beam::new(
                Angle::from_arcsec(0.18 + delta),
                Angle::from_arcsec(0.12 + 0.5 * delta),
                Angle::from_deg(20.0 + 5.0 * f64::from(u32::try_from(k).unwrap())),
            )
            .unwrap()
        })
        .collect();

    let cube = SpectralCube::new(data, axis, wcs, FluxUnit::JyPerBeam)
        .unwrap()
        .with_beam(FitsBeam::Table(beams.clone()))
        .unwrap();
    cube.write_fits_path(&path).unwrap();

    let loaded = SpectralCube::from_fits_path(&path).unwrap();
    assert_eq!(loaded.shape(), (n_spec, ny, nx));
    assert!(!loaded.spectral_axis().is_ascending());
    assert_eq!(loaded.flux_unit(), FluxUnit::JyPerBeam);
    assert!((loaded.data()[[2, 3, 4]] - 234.0).abs() < 1e-12);

    let Some(FitsBeam::Table(loaded_beams)) = loaded.beam() else {
        panic!("expected per-channel BEAMS table");
    };
    assert_eq!(loaded_beams.len(), n_spec);
    for (got, expected) in loaded_beams.iter().zip(&beams) {
        assert!(got.approx_eq(*expected, Angle::from_arcsec(1e-12)));
    }

    // Convert to radio velocity (km/s): descending frequency becomes ascending velocity.
    let vel_cube = loaded
        .with_spectral_unit(SpectralUnit::KilometersPerSecond, None, None)
        .unwrap();
    assert!(vel_cube.spectral_axis().is_ascending());
    assert!(vel_cube.spectral_axis().values()[2].abs() < 1e-9);

    // Spatial cutout updates CRPIX so world coordinates at the same sky pixel match.
    let cut = loaded.spatial_cutout(2..5, 3..7).unwrap();
    assert_eq!(cut.shape(), (n_spec, 3, 4));
    assert!((cut.data()[[2, 1, 1]] - loaded.data()[[2, 3, 4]]).abs() < 1e-12);
    assert!((cut.spatial_wcs().x_coord(1) - loaded.spatial_wcs().x_coord(4)).abs() < 1e-12);
    assert!((cut.spatial_wcs().y_coord(1) - loaded.spatial_wcs().y_coord(3)).abs() < 1e-12);

    // Spectral slab slices both data and per-channel beams table.
    let slab = loaded.spectral_slab(230.535e9, 230.541e9).unwrap();
    assert_eq!(slab.n_channels(), 3);
    let Some(FitsBeam::Table(slab_beams)) = slab.beam() else {
        panic!("expected sliced BEAMS table");
    };
    assert_eq!(slab_beams.len(), 3);
    assert!(slab_beams[0].approx_eq(beams[1], Angle::from_arcsec(1e-12)));
    assert!(slab_beams[2].approx_eq(beams[3], Angle::from_arcsec(1e-12)));

    let _ = fs::remove_file(&path);
}

#[test]
fn reads_4d_single_stokes_cube_and_raw_physical_au_cgs_cube() {
    // 1. 4D single-Stokes CASA-style cube (NAXIS4 = 1) with single header beam.
    let path_4d = temp_fits_path("single_stokes_4d");
    {
        let desc = ImageDescription {
            data_type: ImageType::Float,
            dimensions: &[1, 3, 4, 5],
        };
        let mut fptr = FitsFile::create(&path_4d)
            .with_custom_primary(&desc)
            .overwrite()
            .open()
            .unwrap();
        let hdu = fptr.primary_hdu().unwrap();
        let vals: Vec<f32> = (0_u16..60).map(f32::from).collect();
        hdu.write_image(&mut fptr, &vals).unwrap();
        hdu.write_key(&mut fptr, "CTYPE1", "RA---SIN").unwrap();
        hdu.write_key(&mut fptr, "CTYPE2", "DEC--SIN").unwrap();
        hdu.write_key(&mut fptr, "CTYPE3", "VRAD").unwrap();
        hdu.write_key(&mut fptr, "CUNIT3", "km/s").unwrap();
        hdu.write_key(&mut fptr, "CRPIX1", 3.0_f64).unwrap();
        hdu.write_key(&mut fptr, "CRPIX2", 2.0_f64).unwrap();
        hdu.write_key(&mut fptr, "CRPIX3", 2.0_f64).unwrap();
        hdu.write_key(&mut fptr, "CRVAL1", 100.0_f64).unwrap();
        hdu.write_key(&mut fptr, "CRVAL2", -20.0_f64).unwrap();
        hdu.write_key(&mut fptr, "CRVAL3", 0.0_f64).unwrap();
        hdu.write_key(&mut fptr, "CDELT1", -1e-4_f64).unwrap();
        hdu.write_key(&mut fptr, "CDELT2", 1e-4_f64).unwrap();
        hdu.write_key(&mut fptr, "CDELT3", 0.5_f64).unwrap();
        hdu.write_key(&mut fptr, "RESTFRQ", 230.538e9_f64).unwrap();
        hdu.write_key(&mut fptr, "BUNIT", "K").unwrap();
        Beam::circular(Angle::from_arcsec(0.25))
            .unwrap()
            .write_fits_hdu(&mut fptr, &hdu)
            .unwrap();
    }

    let cube_4d = SpectralCube::from_fits_path(&path_4d).unwrap();
    assert_eq!(cube_4d.shape(), (3, 4, 5));
    assert_eq!(cube_4d.flux_unit(), FluxUnit::Kelvin);
    assert_eq!(
        cube_4d.spectral_axis().values().as_slice().unwrap(),
        &[-0.5, 0.0, 0.5]
    );
    assert!(matches!(cube_4d.beam(), Some(FitsBeam::Single(_))));
    let _ = fs::remove_file(&path_4d);

    // 2. Raw physical AU CGS specific-intensity cube with no beam (scorpia-style).
    let path_au = temp_fits_path("raw_au_cgs");
    let wcs_au = SpatialWcs::physical_au(-100.0, -100.0, 5.0, 5.0).unwrap();
    let axis = SpectralAxis::from_centers(
        RVector::from_vec(vec![230.537e9, 230.538e9, 230.539e9]),
        SpectralUnit::Hz,
    )
    .unwrap();
    let raw_cube = SpectralCube::new(
        RTensor::from_elem((3, 4, 4), 1.5e-14),
        axis,
        wcs_au,
        FluxUnit::ErgPerSPerCm2PerHzPerSr,
    )
    .unwrap();
    raw_cube.write_fits_path(&path_au).unwrap();

    let loaded_au = SpectralCube::from_fits_path(&path_au).unwrap();
    assert_eq!(loaded_au.spatial_wcs().unit, SpatialAxisUnit::Au);
    assert_eq!(loaded_au.flux_unit(), FluxUnit::ErgPerSPerCm2PerHzPerSr);
    assert_eq!(loaded_au.beam(), None);
    let (dx, _) = loaded_au.spatial_wcs().pixel_scales(Some(100.0)).unwrap();
    assert!((dx.as_arcsec() - 0.05).abs() < 1e-12);
    let _ = fs::remove_file(&path_au);
}
