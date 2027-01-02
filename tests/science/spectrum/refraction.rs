use planetes_ext::types::RVector;

use spectre::spectrum::AirRefraction;
use spectre::spectrum::{FluxUnit, SpectralUnit, SpectrumError};
use spectre::spectrum::{SpectralAxis, Spectrum};
use spectre::spectrum::{air_refractive_index, air_to_vacuum_wavelength, vacuum_to_air_wavelength};

#[test]
fn matches_published_ciddor_and_morton_h_alpha_and_ir_values() {
    // H-alpha vacuum wavelength 6564.614 A -> standard air ~6562.801 A.
    let h_alpha_vac_a = 6564.614;
    let air_morton = vacuum_to_air_wavelength(
        h_alpha_vac_a,
        SpectralUnit::Angstrom,
        AirRefraction::Morton2000,
    )
    .unwrap();
    let air_ciddor = vacuum_to_air_wavelength(
        h_alpha_vac_a,
        SpectralUnit::Angstrom,
        AirRefraction::Ciddor1996,
    )
    .unwrap();

    assert!(
        (air_morton - 6562.801).abs() < 1e-3,
        "air_morton={air_morton}"
    );
    assert!(
        (air_ciddor - 6562.801).abs() < 1e-3,
        "air_ciddor={air_ciddor}"
    );
    assert!((air_morton - air_ciddor).abs() < 1e-4);

    // Near-IR K-band (2.16612 um Br-gamma) refractive index n - 1 ~ 2.729e-4.
    let n_ir = air_refractive_index(2.16612, AirRefraction::Ciddor1996).unwrap();
    assert!((n_ir - 1.000_272_9).abs() < 2e-7, "n_ir={n_ir}");
}

#[test]
fn roundtrips_vacuum_air_on_spectrum_axes_and_edges() {
    let edges = RVector::from_vec(vec![0.4, 0.5, 0.656_461_4, 1.0, 2.2]);
    let axis = SpectralAxis::from_edges(edges.clone(), SpectralUnit::Micrometer).unwrap();
    let flux = RVector::from_vec(vec![1.0, 2.0, 3.0, 4.0]);
    let spec = Spectrum::new(axis, flux, FluxUnit::Jy).unwrap();

    for model in [AirRefraction::Ciddor1996, AirRefraction::Morton2000] {
        let air = spec.to_air_wavelengths(model).unwrap();
        let back = air.to_vacuum_wavelengths(model).unwrap();

        for i in 0..spec.len() {
            assert!(air.spectral_axis().values()[i] < spec.spectral_axis().values()[i]);
            assert!(
                (back.spectral_axis().values()[i] - spec.spectral_axis().values()[i]).abs() < 1e-14
            );
        }
        let back_edges = back.spectral_axis().bin_edges().unwrap();
        for i in 0..edges.len() {
            assert!((back_edges[i] - edges[i]).abs() < 1e-14);
        }
    }
}

#[test]
fn rejects_non_wavelength_units_and_sub_2000_angstrom_inputs() {
    assert_eq!(
        vacuum_to_air_wavelength(100.0, SpectralUnit::GHz, AirRefraction::Ciddor1996),
        Err(SpectrumError::UnitMismatch(
            "vacuum/air conversion requires a wavelength unit"
        ))
    );
    assert!(matches!(
        vacuum_to_air_wavelength(1500.0, SpectralUnit::Angstrom, AirRefraction::Morton2000),
        Err(SpectrumError::InvalidSpectralValue(_))
    ));
    assert!(matches!(
        air_to_vacuum_wavelength(0.15, SpectralUnit::Micrometer, AirRefraction::Ciddor1996),
        Err(SpectrumError::InvalidSpectralValue(_))
    ));
}
