use std::ffi::CString;
use std::fs;
use std::path::PathBuf;

use fitsio::FitsFile;
use fitsio::images::ImageDescription;
use fitsio::images::ImageType;
use fitsio::sys;
use fitsio::tables::ColumnDataType;
use fitsio::tables::ColumnDescription;

use spectre::beam::{Angle, Beam};
use spectre::beam::{BeamError, FitsBeam};
use spectre::beam::{read_fits_beams_path, write_fits_beams_table};

fn temp_fits_path(label: &str) -> PathBuf {
    std::env::temp_dir().join(format!(
        "spectre_beam_{}_{}.fits",
        std::process::id(),
        label
    ))
}

fn write_history_card(fits_file: &mut FitsFile, text: &str) {
    let cstr = CString::new(text).unwrap();
    let mut status: i32 = 0;
    // SAFETY: `fits_file.as_raw()` is an open FITS file and `cstr` is NUL-terminated.
    unsafe {
        sys::ffphis(fits_file.as_raw(), cstr.as_ptr(), &raw mut status);
    }
    assert_eq!(status, 0);
}

#[test]
fn roundtrips_single_beam_fits_header_and_defaults() {
    let path = temp_fits_path("single_header");
    let beam = Beam::new(
        Angle::from_arcsec(0.32),
        Angle::from_arcsec(0.21),
        Angle::from_deg(-42.5),
    )
    .unwrap();

    {
        let desc = ImageDescription {
            data_type: ImageType::Float,
            dimensions: &[4, 4],
        };
        let mut fptr = FitsFile::create(&path)
            .with_custom_primary(&desc)
            .overwrite()
            .open()
            .unwrap();
        let primary = fptr.primary_hdu().unwrap();
        beam.write_fits_hdu(&mut fptr, &primary).unwrap();
    }

    let read_back = Beam::from_fits_path(&path).unwrap();
    assert!(read_back.approx_eq(beam, Angle::from_arcsec(1e-12)));
    assert_eq!(
        FitsBeam::from_fits_path(&path).unwrap(),
        FitsBeam::Single(read_back)
    );

    // BMAJ-only header defaults to circular beam with PA = 0.
    {
        let desc = ImageDescription {
            data_type: ImageType::Float,
            dimensions: &[2, 2],
        };
        let mut fptr = FitsFile::create(&path)
            .with_custom_primary(&desc)
            .overwrite()
            .open()
            .unwrap();
        let primary = fptr.primary_hdu().unwrap();
        primary.write_key(&mut fptr, "BMAJ", 0.5 / 3600.0).unwrap();
    }
    let circular = Beam::from_fits_path(&path).unwrap();
    assert!((circular.major().as_arcsec() - 0.5).abs() < 1e-12);
    assert!((circular.minor().as_arcsec() - 0.5).abs() < 1e-12);
    assert_eq!(circular.pa().as_deg(), 0.0);

    let _ = fs::remove_file(&path);
}

#[test]
fn reads_aips_and_casa_history_fallback_and_reports_missing_beam() {
    let path = temp_fits_path("history_beam");
    let desc = ImageDescription {
        data_type: ImageType::Float,
        dimensions: &[2, 2],
    };

    // Missing beam case.
    {
        let _fptr = FitsFile::create(&path)
            .with_custom_primary(&desc)
            .overwrite()
            .open()
            .unwrap();
    }
    assert_eq!(Beam::from_fits_path(&path), Err(BeamError::MissingFitsBeam));

    // AIPS CLEAN history fallback (values in degrees).
    {
        let mut fptr = FitsFile::create(&path)
            .with_custom_primary(&desc)
            .overwrite()
            .open()
            .unwrap();
        write_history_card(
            &mut fptr,
            "AIPS   CLEAN BMAJ=  1.7599E-03 BMIN=  1.5740E-03 BPA=   2.61",
        );
    }
    let aips = Beam::from_fits_path(&path).unwrap();
    assert!((aips.major().as_deg() - 1.7599e-3).abs() < 1e-12);
    assert!((aips.minor().as_deg() - 1.5740e-3).abs() < 1e-12);
    assert!((aips.pa().as_deg() - 2.61).abs() < 1e-12);

    // Wrapped CASA restoration history takes precedence over AIPS.
    {
        let mut fptr = FitsFile::create(&path)
            .with_custom_primary(&desc)
            .overwrite()
            .open()
            .unwrap();
        write_history_card(
            &mut fptr,
            "AIPS   CLEAN BMAJ=  1.7599E-03 BMIN=  1.5740E-03 BPA=   2.61",
        );
        write_history_card(&mut fptr, "> restoration: 1.34841 by 0.830715 (arcsec)");
        write_history_card(&mut fptr, "at pa 82.8827 (deg)");
    }
    let casa = Beam::from_fits_path(&path).unwrap();
    assert!((casa.major().as_arcsec() - 1.348_41).abs() < 1e-12);
    assert!((casa.minor().as_arcsec() - 0.830_715).abs() < 1e-12);
    assert!((casa.pa().as_deg() - 82.8827).abs() < 1e-12);

    let _ = fs::remove_file(&path);
}

#[test]
fn roundtrips_casa_per_channel_beams_table_and_aips_degree_units() {
    let path = temp_fits_path("beams_table");
    let beams = vec![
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
            Angle::from_arcsec(0.19),
            Angle::from_arcsec(0.10),
            Angle::from_deg(-10.0),
        )
        .unwrap(),
    ];

    {
        let desc = ImageDescription {
            data_type: ImageType::Float,
            dimensions: &[3, 4, 4],
        };
        let mut fptr = FitsFile::create(&path)
            .with_custom_primary(&desc)
            .overwrite()
            .open()
            .unwrap();
        write_fits_beams_table(&mut fptr, &beams).unwrap();
    }

    let loaded = read_fits_beams_path(&path).unwrap();
    assert_eq!(loaded.len(), beams.len());
    for (got, expected) in loaded.iter().zip(&beams) {
        assert!(got.approx_eq(*expected, Angle::from_arcsec(1e-12)));
    }

    let unified = FitsBeam::from_fits_path(&path).unwrap();
    assert!(matches!(unified, FitsBeam::Table(_)));
    let cb = unified.common_beam().unwrap();
    for beam in &beams {
        assert!(cb == *beam || cb.deconvolve(*beam).is_ok());
    }

    // Non-standard AIPS TUNIT="DEGREES" and missing TUNIT for BPA (defaults to deg).
    {
        let desc = ImageDescription {
            data_type: ImageType::Float,
            dimensions: &[2, 2],
        };
        let mut fptr = FitsFile::create(&path)
            .with_custom_primary(&desc)
            .overwrite()
            .open()
            .unwrap();
        let cols = [
            ColumnDescription::new("BMAJ")
                .with_type(ColumnDataType::Float)
                .create()
                .unwrap(),
            ColumnDescription::new("BMIN")
                .with_type(ColumnDataType::Float)
                .create()
                .unwrap(),
            ColumnDescription::new("BPA")
                .with_type(ColumnDataType::Float)
                .create()
                .unwrap(),
        ];
        let hdu = fptr.create_table("BEAMS", &cols).unwrap();
        hdu.write_col(&mut fptr, "BMAJ", &[0.001_f32]).unwrap();
        hdu.write_col(&mut fptr, "BMIN", &[0.0005_f32]).unwrap();
        hdu.write_col(&mut fptr, "BPA", &[30.0_f32]).unwrap();
        hdu.write_key(&mut fptr, "TUNIT1", "DEGREES").unwrap();
        hdu.write_key(&mut fptr, "TUNIT2", "DEGREES").unwrap();
    }
    let deg_beams = read_fits_beams_path(&path).unwrap();
    assert_eq!(deg_beams.len(), 1);
    assert!((deg_beams[0].major().as_arcsec() - 3.6).abs() < 1e-4);
    assert!((deg_beams[0].minor().as_arcsec() - 1.8).abs() < 1e-4);
    assert!((deg_beams[0].pa().as_deg() - 30.0).abs() < 1e-4);

    let _ = fs::remove_file(&path);
}
