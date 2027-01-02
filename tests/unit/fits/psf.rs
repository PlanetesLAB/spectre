use std::env;
use std::fs;
use std::path::PathBuf;
use std::sync::atomic::AtomicUsize;
use std::sync::atomic::Ordering;

use fitsio::FitsFile;
use fitsio::images::ImageDescription;
use fitsio::images::ImageType;
use planetes_ext::types::RMatrix;

use spectre::beam::{Angle, Beam};
use spectre::psf::Psf;
use spectre::psf::PsfError;

static TEMP_COUNTER: AtomicUsize = AtomicUsize::new(0);

fn temp_fits_path(stem: &str) -> PathBuf {
    let id = TEMP_COUNTER.fetch_add(1, Ordering::Relaxed);
    env::temp_dir().join(format!(
        "spectre_psf_{stem}_{}_{id}.fits",
        std::process::id()
    ))
}

#[test]
fn roundtrips_psf_through_fits_primary_hdu() {
    let scale = Angle::from_mas(31.0);
    let beam = Beam::new(
        Angle::from_mas(140.0),
        Angle::from_mas(110.0),
        Angle::from_deg(30.0),
    )
    .unwrap();
    let psf = Psf::from_beam(beam, scale, Some((25, 25))).unwrap();

    let path = temp_fits_path("roundtrip");
    psf.write_fits_path(&path).unwrap();
    let loaded = Psf::from_fits_path(&path).unwrap();
    let _ = fs::remove_file(&path);

    assert_eq!(loaded.shape(), psf.shape());
    assert!((loaded.pixel_scale().as_mas() - scale.as_mas()).abs() < 1e-12);
    for y in 0..25 {
        for x in 0..25 {
            assert!((loaded.data()[[y, x]] - psf.data()[[y, x]]).abs() < 1e-15);
        }
    }
}

#[test]
fn reads_multi_extension_webbpsf_style_and_rotated_cd_matrix_headers() {
    let path = temp_fits_path("multi_ext");
    let desc_primary = ImageDescription {
        data_type: ImageType::Double,
        dimensions: &[5, 5],
    };
    let mut fits_file = FitsFile::create(&path)
        .with_custom_primary(&desc_primary)
        .overwrite()
        .open()
        .unwrap();

    // Primary HDU: rotated CD matrix corresponding to 12.25 mas/pix (e.g. VLT/SPHERE).
    let primary = fits_file.primary_hdu().unwrap();
    let mut pdata = vec![0.0_f64; 25];
    pdata[12] = 1.0;
    primary.write_image(&mut fits_file, &pdata).unwrap();
    let scale_deg = Angle::from_mas(12.25).as_deg();
    let theta = 25.0_f64.to_radians();
    let (s, c) = theta.sin_cos();
    primary
        .write_key(&mut fits_file, "CD1_1", -scale_deg * c)
        .unwrap();
    primary
        .write_key(&mut fits_file, "CD1_2", scale_deg * s)
        .unwrap();
    primary
        .write_key(&mut fits_file, "CD2_1", scale_deg * s)
        .unwrap();
    primary
        .write_key(&mut fits_file, "CD2_2", scale_deg * c)
        .unwrap();

    // Extension 1 ("DET_SAMP"): WebbPSF-style PIXELSCL in arcsec/pixel.
    let desc_det = ImageDescription {
        data_type: ImageType::Double,
        dimensions: &[7, 7],
    };
    let det = fits_file.create_image("DET_SAMP", &desc_det).unwrap();
    let mut ddata = vec![0.0_f64; 49];
    ddata[24] = 0.92;
    det.write_image(&mut fits_file, &ddata).unwrap();
    det.write_key(&mut fits_file, "PIXELSCL", 0.063_f64)
        .unwrap();

    // Extension 2 ("RAW_CUTOUT"): no scale keywords at all.
    let raw_ext = fits_file.create_image("RAW_CUTOUT", &desc_primary).unwrap();
    raw_ext.write_image(&mut fits_file, &pdata).unwrap();
    drop(fits_file);

    let from_cd = Psf::from_fits_path(&path).unwrap();
    assert_eq!(from_cd.shape(), (5, 5));
    assert!((from_cd.pixel_scale().as_mas() - 12.25).abs() < 1e-9);

    let from_ext = Psf::from_fits_path_hdu(&path, "DET_SAMP").unwrap();
    assert_eq!(from_ext.shape(), (7, 7));
    assert!((from_ext.pixel_scale().as_arcsec() - 0.063).abs() < 1e-12);
    assert!((from_ext.total_flux() - 0.92).abs() < 1e-12);

    let missing = Psf::from_fits_path_hdu(&path, "RAW_CUTOUT");
    assert_eq!(missing, Err(PsfError::MissingPixelScale));

    let explicit_scale = Angle::from_mas(9.942); // Keck/NIRC2 narrow camera.
    let mut reopened = FitsFile::open(&path).unwrap();
    let raw_hdu = reopened.hdu("RAW_CUTOUT").unwrap();
    let with_override =
        Psf::from_fits_hdu_with_scale(&mut reopened, &raw_hdu, explicit_scale).unwrap();
    assert!((with_override.pixel_scale().as_mas() - 9.942).abs() < 1e-12);

    let _ = fs::remove_file(&path);
}

#[test]
fn reads_single_slice_3d_psf_and_rejects_non_square_cdelt() {
    let path = temp_fits_path("3d_and_nonsquare");
    let desc_3d = ImageDescription {
        data_type: ImageType::Double,
        dimensions: &[1, 5, 5],
    };
    let mut fits_file = FitsFile::create(&path)
        .with_custom_primary(&desc_3d)
        .overwrite()
        .open()
        .unwrap();
    let primary = fits_file.primary_hdu().unwrap();
    let data = RMatrix::from_elem((5, 5), 0.04);
    primary
        .write_image(&mut fits_file, data.as_slice().unwrap())
        .unwrap();
    primary
        .write_key(&mut fits_file, "CUNIT1", "arcsec")
        .unwrap();
    primary
        .write_key(&mut fits_file, "CDELT1", -0.02_f64)
        .unwrap();
    primary
        .write_key(&mut fits_file, "CDELT2", 0.02_f64)
        .unwrap();

    let desc_ns = ImageDescription {
        data_type: ImageType::Double,
        dimensions: &[5, 5],
    };
    let nonsq = fits_file.create_image("NONSQUARE", &desc_ns).unwrap();
    nonsq
        .write_image(&mut fits_file, data.as_slice().unwrap())
        .unwrap();
    nonsq
        .write_key(&mut fits_file, "CDELT1", -0.001_f64)
        .unwrap();
    nonsq
        .write_key(&mut fits_file, "CDELT2", 0.002_f64)
        .unwrap();
    drop(fits_file);

    let psf = Psf::from_fits_path(&path).unwrap();
    assert_eq!(psf.shape(), (5, 5));
    assert!((psf.pixel_scale().as_arcsec() - 0.02).abs() < 1e-12);

    let err = Psf::from_fits_path_hdu(&path, "NONSQUARE").unwrap_err();
    assert!(matches!(err, PsfError::InvalidOption(_)));

    let _ = fs::remove_file(&path);
}
