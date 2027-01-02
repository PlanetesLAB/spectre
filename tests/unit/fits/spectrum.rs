use std::fs;
use std::path::PathBuf;

use fitsio::FitsFile;
use fitsio::images::ImageDescription;
use fitsio::images::ImageType;
use planetes_ext::types::{BVector, RVector};

use spectre::spectrum::{DopplerConvention, FluxUnit, SpectralUnit};
use spectre::spectrum::{SpectralAxis, SpectralCoord, Spectrum};

fn temp_fits_path(label: &str) -> PathBuf {
    std::env::temp_dir().join(format!(
        "spectre_spectrum_{}_{}.fits",
        std::process::id(),
        label
    ))
}

#[test]
fn roundtrips_primary_and_extension_spectra_with_rest_freq_and_mask() {
    let path = temp_fits_path("primary_and_ext");
    let freq_hz = RVector::linspace(230.530e9, 230.546e9, 5);
    let rest = SpectralCoord::from_hz(230.538e9).unwrap();
    let axis = SpectralAxis::from_centers(freq_hz, SpectralUnit::Hz)
        .unwrap()
        .with_rest(rest, DopplerConvention::Radio)
        .unwrap();
    let flux = RVector::from_vec(vec![0.1, 0.5, 1.2, 0.4, 0.1]);
    let mask = BVector::from_vec(vec![false, false, false, true, false]);
    let total = Spectrum::new(axis.clone(), flux, FluxUnit::Jy)
        .unwrap()
        .with_mask(mask)
        .unwrap();
    let cont = Spectrum::new(
        axis,
        RVector::from_vec(vec![0.1, 0.1, 0.1, 0.1, 0.1]),
        FluxUnit::Jy,
    )
    .unwrap();

    let mut fptr = total.write_fits_create(&path).unwrap();
    let primary = fptr.primary_hdu().unwrap();
    primary
        .write_key(&mut fptr, "DIST", (60.0_f64, "[pc]"))
        .unwrap();
    let _ = cont.write_fits_extension(&mut fptr, "ContSpec").unwrap();
    drop(fptr);

    let rt_primary = Spectrum::from_fits_path(&path).unwrap();
    assert_eq!(rt_primary.len(), 5);
    assert_eq!(rt_primary.flux_unit(), FluxUnit::Jy);
    assert_eq!(rt_primary.spectral_axis().unit(), SpectralUnit::Hz);
    assert!((rt_primary.spectral_axis().rest().unwrap().value() - 230.538e9).abs() < 1.0);
    assert!(rt_primary.is_masked(3));
    assert!(!rt_primary.is_masked(2));
    assert!((rt_primary.flux()[2] - 1.2).abs() < 1e-12);
    for k in 0..5 {
        assert!(
            (rt_primary.spectral_axis().values()[k] - total.spectral_axis().values()[k]).abs()
                < 1e-3
        );
    }

    let rt_ext = Spectrum::from_fits_path_hdu(&path, "ContSpec").unwrap();
    assert_eq!(rt_ext.len(), 5);
    assert!((rt_ext.flux()[0] - 0.1).abs() < 1e-12);

    let _ = fs::remove_file(&path);
}

#[test]
fn reads_degenerate_2d_wavelength_spectrum_and_writes_log_wave() {
    let path_2d = temp_fits_path("degenerate_2d");
    let desc = ImageDescription {
        data_type: ImageType::Double,
        dimensions: &[1, 4],
    };
    let mut fptr = FitsFile::create(&path_2d)
        .with_custom_primary(&desc)
        .overwrite()
        .open()
        .unwrap();
    let primary = fptr.primary_hdu().unwrap();
    primary
        .write_image(&mut fptr, &[1.0_f64, 2.0, 3.0, 4.0])
        .unwrap();
    primary.write_key(&mut fptr, "CTYPE1", "WAVE").unwrap();
    primary.write_key(&mut fptr, "CUNIT1", "um").unwrap();
    primary.write_key(&mut fptr, "CRPIX1", 1.0_f64).unwrap();
    primary.write_key(&mut fptr, "CRVAL1", 10.0_f64).unwrap();
    primary.write_key(&mut fptr, "CDELT1", 0.5_f64).unwrap();
    primary.write_key(&mut fptr, "BUNIT", "Jy").unwrap();
    drop(fptr);

    let spec = Spectrum::from_fits_path(&path_2d).unwrap();
    assert_eq!(spec.spectral_axis().unit(), SpectralUnit::Micrometer);
    assert!((spec.spectral_axis().values()[3] - 11.5).abs() < 1e-12);
    assert!((spec.flux()[2] - 3.0).abs() < 1e-12);
    let _ = fs::remove_file(&path_2d);

    // Log-spaced wavelength round-trip via write_fits_path.
    let path_log = temp_fits_path("log_wave");
    let lam = RVector::from_shape_fn(6, |k| {
        5.0 * (0.1 * f64::from(u32::try_from(k).unwrap())).exp()
    });
    let log_axis = SpectralAxis::from_centers(lam.clone(), SpectralUnit::Micrometer).unwrap();
    let log_spec = Spectrum::new(log_axis, RVector::from_elem(6, 2.5), FluxUnit::Jy).unwrap();
    log_spec.write_fits_path(&path_log).unwrap();
    let rt_log = Spectrum::from_fits_path(&path_log).unwrap();
    for k in 0..6 {
        assert!((rt_log.spectral_axis().values()[k] - lam[k]).abs() < 1e-12);
    }
    let _ = fs::remove_file(&path_log);
}
