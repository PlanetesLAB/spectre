use spectre::database::lida::Sample;
use spectre::database::lida::read;
use spectre::database::lida::{LidaError, Quantity};

#[test]
fn preserves_negative_absorbance_and_sample_order() {
    // First sample from LIDA's pure HCOOH spectrum at 15 K.
    let rows = b"# ice spectrum\r\n\r\n3.99746E+02 -7.86261E-02\r\n390.5\t0.12\r\n";
    let spectrum = read(&rows[..], Quantity::Absorbance).unwrap();
    assert_eq!(spectrum.quantity, Quantity::Absorbance);
    assert_eq!(
        spectrum.samples,
        [
            Sample {
                wavenumber_cm_inv: 399.746,
                value: -0.078_626_1,
            },
            Sample {
                wavenumber_cm_inv: 390.5,
                value: 0.12
            },
        ]
    );
}

#[test]
fn reads_optical_constants_and_reports_invalid_samples() {
    // First real refractive-index sample for CO at 10 K.
    let spectrum = read(&b"2001.62 1.3355\n"[..], Quantity::RefractiveIndexReal).unwrap();
    assert_eq!(spectrum.quantity, Quantity::RefractiveIndexReal);
    assert_eq!(spectrum.samples[0].value, 1.3355);
    for row in ["1980", "1980 0.01 3", "1980 NaN", "0 1", "inf 1"] {
        let export = format!("# header\n{row}\n");
        assert!(matches!(
            read(export.as_bytes(), Quantity::RefractiveIndexImaginary),
            Err(LidaError::Record { line: 2 })
        ));
    }
    assert!(matches!(
        read(&b"\n"[..], Quantity::RefractiveIndexImaginary),
        Err(LidaError::Empty)
    ));
}
