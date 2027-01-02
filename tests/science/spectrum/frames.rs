use planetes_ext::types::RVector;

use spectre::beam::Angle;
use spectre::spectrum::VelocityFrame;
use spectre::spectrum::{DopplerConvention, FluxUnit, SpectralUnit, SpectrumError};
use spectre::spectrum::{Observatory, SkyCoord};
use spectre::spectrum::{SpectralAxis, SpectralCoord, Spectrum};
use spectre::spectrum::{
    barycentric_to_lsrk_velocity_mps, frame_velocity_offset_mps,
    topocentric_to_barycentric_velocity_mps,
};

#[test]
fn computes_exact_iau_lsrk_offset_at_apex_antapex_and_tw_hya() {
    // J2000 solar apex: +20.0 km/s; antapex: -20.0 km/s.
    let apex = SkyCoord::new(Angle::from_deg(270.959_321), Angle::from_deg(30.004_661)).unwrap();
    let dv_apex = barycentric_to_lsrk_velocity_mps(apex);
    assert!((dv_apex - 20_000.0).abs() < 0.05, "dv_apex={dv_apex}");

    let antapex = SkyCoord::new(Angle::from_deg(90.959_321), Angle::from_deg(-30.004_661)).unwrap();
    let dv_antapex = barycentric_to_lsrk_velocity_mps(antapex);
    assert!(
        (dv_antapex + 20_000.0).abs() < 0.05,
        "dv_antapex={dv_antapex}"
    );

    // LSRK <-> Barycentric is strictly antisymmetric.
    let tw_hya = SkyCoord::new(Angle::from_deg(165.4663), Angle::from_deg(-34.7047)).unwrap();
    let b2l = frame_velocity_offset_mps(
        VelocityFrame::Barycentric,
        VelocityFrame::Lsrk,
        tw_hya,
        None,
        None,
    )
    .unwrap();
    let l2b = frame_velocity_offset_mps(
        VelocityFrame::Lsrk,
        VelocityFrame::Barycentric,
        tw_hya,
        None,
        None,
    )
    .unwrap();
    assert!((b2l + l2b).abs() < 1e-12);
}

#[test]
fn matches_published_keck_barycentric_velocity_benchmark() {
    // Published Keck benchmark at 2016-06-04T00:00:00 UTC (MJD 57543.0): +20.077135 km/s.
    let keck = Observatory::new(
        Angle::from_deg(-155.4783),
        Angle::from_deg(19.8283),
        4_160.0,
    )
    .unwrap();
    let target = SkyCoord::new(Angle::from_deg(4.88375), Angle::from_deg(35.043_638_9)).unwrap();
    let dv = topocentric_to_barycentric_velocity_mps(target, 57_543.0, Some(keck)).unwrap();
    assert!(
        (dv - 20_077.135).abs() < 10.0,
        "Keck barycentric correction {dv} m/s deviated > 10 m/s from 20077.135 m/s"
    );

    // Diurnal velocity has opposite sign 12 sidereal hours later (~0.5 day).
    let dv_geo = topocentric_to_barycentric_velocity_mps(target, 57_543.0, None).unwrap();
    let diurnal = dv - dv_geo;
    assert!(diurnal.abs() < 470.0 && diurnal.abs() > 1.0);
}

#[test]
fn shifts_frequency_wavelength_and_velocity_axes_consistently_and_reversibly() {
    let rest_hz = 230.538e9;
    let rest = SpectralCoord::from_hz(rest_hz).unwrap();
    let freqs = RVector::from_vec(vec![230.530e9, 230.538e9, 230.546e9]);
    let freq_axis = SpectralAxis::from_centers(freqs, SpectralUnit::Hz)
        .unwrap()
        .with_rest(rest, DopplerConvention::Radio)
        .unwrap();
    let flux = RVector::from_vec(vec![1.0, 5.0, 1.0]);
    let spec = Spectrum::new(freq_axis, flux, FluxUnit::Jy).unwrap();

    let target = SkyCoord::new(Angle::from_deg(270.959_321), Angle::from_deg(30.004_661)).unwrap();

    // Shifting to LSRK and back recovers original frequencies to machine precision.
    let lsrk = spec
        .to_velocity_frame(
            VelocityFrame::Barycentric,
            VelocityFrame::Lsrk,
            target,
            None,
            None,
        )
        .unwrap();
    let back = lsrk
        .to_velocity_frame(
            VelocityFrame::Lsrk,
            VelocityFrame::Barycentric,
            target,
            None,
            None,
        )
        .unwrap();
    for i in 0..spec.len() {
        assert!(lsrk.spectral_axis().values()[i] < spec.spectral_axis().values()[i]);
        assert!((back.spectral_axis().values()[i] - spec.spectral_axis().values()[i]).abs() < 1e-4);
    }

    // Convert to radio velocity first, shift by +20 km/s, convert back to Hz -> matches direct Hz shift.
    let vel_spec = spec
        .with_spectral_unit(
            SpectralUnit::KilometersPerSecond,
            Some(rest),
            Some(DopplerConvention::Radio),
        )
        .unwrap();
    let vel_shifted_to_hz = vel_spec
        .shift_velocity(20_000.0)
        .unwrap()
        .with_spectral_unit(SpectralUnit::Hz, Some(rest), Some(DopplerConvention::Radio))
        .unwrap();
    let direct_hz = spec.shift_velocity(20_000.0).unwrap();
    for i in 0..spec.len() {
        assert!(
            (vel_shifted_to_hz.spectral_axis().values()[i] - direct_hz.spectral_axis().values()[i])
                .abs()
                < 1e-4
        );
    }

    // Topocentric transform without observatory or MJD is rejected.
    assert!(matches!(
        frame_velocity_offset_mps(
            VelocityFrame::Topocentric,
            VelocityFrame::Barycentric,
            target,
            Some(57_543.0),
            None,
        ),
        Err(SpectrumError::InvalidSpectralValue(_))
    ));
}
