use planetes_ext::types::RMatrix;

use crate::usize_to_f64;
use spectre::beam::{Angle, Beam};
use spectre::psf::convolve_fft;
use spectre::psf::{BoundaryMode, NanTreatment, PsfError};
use spectre::psf::{ConvolveOptions, Psf};

fn direct_convolve_zero_pad(image: &RMatrix, kernel: &RMatrix) -> RMatrix {
    let (ny, nx) = image.dim();
    let (ky, kx) = kernel.dim();
    let hy = ky / 2;
    let hx = kx / 2;
    let ksum: f64 = kernel.iter().sum();

    let mut out = RMatrix::zeros((ny, nx));
    for y in 0..ny {
        for x in 0..nx {
            let mut acc = 0.0;
            for j in 0..ky {
                let Some(sy) = (y + hy).checked_sub(j) else {
                    continue;
                };
                if sy >= ny {
                    continue;
                }
                for i in 0..kx {
                    let Some(sx) = (x + hx).checked_sub(i) else {
                        continue;
                    };
                    if sx >= nx {
                        continue;
                    }
                    acc += image[[sy, sx]] * (kernel[[j, i]] / ksum);
                }
            }
            out[[y, x]] = acc;
        }
    }
    out
}

fn direct_convolve_periodic(image: &RMatrix, kernel: &RMatrix) -> RMatrix {
    let (ny, nx) = image.dim();
    let (ky, kx) = kernel.dim();
    let hy = ky / 2;
    let hx = kx / 2;
    let ksum: f64 = kernel.iter().sum();

    let mut out = RMatrix::zeros((ny, nx));
    for y in 0..ny {
        for x in 0..nx {
            let mut acc = 0.0;
            for j in 0..ky {
                let sy = (y + ny + hy - j % ny) % ny;
                for i in 0..kx {
                    let sx = (x + nx + hx - i % nx) % nx;
                    acc += image[[sy, sx]] * (kernel[[j, i]] / ksum);
                }
            }
            out[[y, x]] = acc;
        }
    }
    out
}

#[test]
fn convolve_fft_matches_direct_convolution_for_asymmetric_odd_and_even_kernels() {
    let mut image = RMatrix::zeros((17, 23));
    for y in 0..17 {
        for x in 0..23 {
            image[[y, x]] = usize_to_f64((y * 7 + x * 13) % 19) - 5.0;
        }
    }

    // Asymmetric odd kernel (5x7).
    let mut odd_kernel = RMatrix::zeros((5, 7));
    for j in 0..5 {
        for i in 0..7 {
            odd_kernel[[j, i]] = usize_to_f64(j + 1) + 0.3 * usize_to_f64(i).powi(2);
        }
    }

    let fft_zero = convolve_fft(&image, &odd_kernel, ConvolveOptions::default()).unwrap();
    let ref_zero = direct_convolve_zero_pad(&image, &odd_kernel);
    for y in 0..17 {
        for x in 0..23 {
            assert!(
                (fft_zero[[y, x]] - ref_zero[[y, x]]).abs() < 1e-11,
                "odd zero-pad mismatch at ({y}, {x}): {} vs {}",
                fft_zero[[y, x]],
                ref_zero[[y, x]]
            );
        }
    }

    let periodic_opts = ConvolveOptions {
        boundary: BoundaryMode::Periodic,
        ..ConvolveOptions::default()
    };
    let fft_per = convolve_fft(&image, &odd_kernel, periodic_opts).unwrap();
    let ref_per = direct_convolve_periodic(&image, &odd_kernel);
    for y in 0..17 {
        for x in 0..23 {
            assert!(
                (fft_per[[y, x]] - ref_per[[y, x]]).abs() < 1e-11,
                "odd periodic mismatch at ({y}, {x}): {} vs {}",
                fft_per[[y, x]],
                ref_per[[y, x]]
            );
        }
    }

    // Asymmetric even kernel (4x6).
    let mut even_kernel = RMatrix::zeros((4, 6));
    for j in 0..4 {
        for i in 0..6 {
            even_kernel[[j, i]] = 1.0 + 0.5 * usize_to_f64(j) + 0.2 * usize_to_f64(i);
        }
    }
    let fft_even = convolve_fft(&image, &even_kernel, ConvolveOptions::default()).unwrap();
    let ref_even = direct_convolve_zero_pad(&image, &even_kernel);
    for y in 0..17 {
        for x in 0..23 {
            assert!(
                (fft_even[[y, x]] - ref_even[[y, x]]).abs() < 1e-11,
                "even zero-pad mismatch at ({y}, {x}): {} vs {}",
                fft_even[[y, x]],
                ref_even[[y, x]]
            );
        }
    }
}

#[test]
fn convolve_fft_preserves_asymmetric_psf_orientation_on_point_source() {
    let mut delta = RMatrix::zeros((15, 15));
    delta[[7, 7]] = 1.0;

    let mut asym = RMatrix::zeros((5, 5));
    asym[[2, 2]] = 0.6;
    asym[[1, 2]] = 0.25; // South of center (-y)
    asym[[2, 4]] = 0.15; // +2 along x

    let out = convolve_fft(&delta, &asym, ConvolveOptions::default()).unwrap();
    assert!((out[[7, 7]] - 0.6).abs() < 1e-13);
    assert!((out[[6, 7]] - 0.25).abs() < 1e-13);
    assert!((out[[7, 9]] - 0.15).abs() < 1e-13);
    assert!((out.iter().sum::<f64>() - 1.0).abs() < 1e-13);
}

#[test]
fn convolve_fft_handles_nans_with_interpolate_fill_and_preserve() {
    let mut image = RMatrix::from_elem((15, 15), 4.0);
    image[[7, 7]] = f64::NAN;

    let kernel = RMatrix::from_elem((3, 3), 1.0);

    // Interpolate with preserve_nan = false recovers 4.0 at and around the NaN pixel.
    let interp_filled = convolve_fft(
        &image,
        &kernel,
        ConvolveOptions {
            boundary: BoundaryMode::Periodic,
            nan_treatment: NanTreatment::Interpolate,
            normalize_kernel: true,
            preserve_nan: false,
        },
    )
    .unwrap();
    assert!((interp_filled[[7, 7]] - 4.0).abs() < 1e-12);
    assert!((interp_filled[[7, 6]] - 4.0).abs() < 1e-12);

    // Interpolate with preserve_nan = true keeps NaN at (7, 7) and recovers 4.0 next to it.
    let interp_preserved = convolve_fft(
        &image,
        &kernel,
        ConvolveOptions {
            boundary: BoundaryMode::Periodic,
            nan_treatment: NanTreatment::Interpolate,
            normalize_kernel: true,
            preserve_nan: true,
        },
    )
    .unwrap();
    assert!(interp_preserved[[7, 7]].is_nan());
    assert!((interp_preserved[[7, 6]] - 4.0).abs() < 1e-12);

    // Fill(0.0) reduces the adjacent pixel to 8/9 * 4.0.
    let filled = convolve_fft(
        &image,
        &kernel,
        ConvolveOptions {
            boundary: BoundaryMode::Periodic,
            nan_treatment: NanTreatment::Fill(0.0),
            normalize_kernel: true,
            preserve_nan: true,
        },
    )
    .unwrap();
    assert!(filled[[7, 7]].is_nan());
    assert!((filled[[7, 6]] - (32.0 / 9.0)).abs() < 1e-12);
}

#[test]
fn convolve_fft_validates_inputs() {
    let empty = RMatrix::zeros((0, 5));
    let ok = RMatrix::from_elem((3, 3), 1.0);
    assert_eq!(
        convolve_fft(&empty, &ok, ConvolveOptions::default()),
        Err(PsfError::EmptyArray("image"))
    );

    let mut zero_sum = RMatrix::zeros((3, 3));
    zero_sum[[1, 0]] = -1.0;
    zero_sum[[1, 2]] = 1.0;
    assert_eq!(
        convolve_fft(&ok, &zero_sum, ConvolveOptions::default()),
        Err(PsfError::ZeroKernelSum)
    );
    // Unnormalized zero-sum derivative kernel is allowed when image has no NaNs.
    let deriv = convolve_fft(
        &ok,
        &zero_sum,
        ConvolveOptions {
            normalize_kernel: false,
            ..ConvolveOptions::default()
        },
    )
    .unwrap();
    assert!((deriv[[1, 1]]).abs() < 1e-13);
}

#[test]
fn psf_from_beam_matches_analytical_effective_area_and_encircled_energy() {
    let scale = Angle::from_arcsec(0.02);
    let beam = Beam::circular(Angle::from_arcsec(0.20)).unwrap();
    let psf = Psf::from_beam(beam, scale, Some((65, 65))).unwrap();

    assert!((psf.total_flux() - 1.0).abs() < 1e-13);
    assert_eq!(psf.peak_pixel(), (32, 32));

    // Analytical effective solid angle for a 2D Gaussian is 2 * Omega_beam.
    let omega_eff = psf.effective_area().unwrap().as_arcsec2();
    let expected = 2.0 * beam.area().as_arcsec2();
    assert!(
        ((omega_eff - expected) / expected).abs() < 1e-4,
        "omega_eff={omega_eff}, expected={expected}"
    );

    // Analytical encircled energy within radius R = FWHM / 2 for a circular 2D Gaussian:
    // EE(R) = 1 - exp(-R^2 / (2 sigma^2)) = 1 - 1/2 = 0.5.
    let ee_half = psf.encircled_energy(beam.major() * 0.5).unwrap();
    assert!((ee_half - 0.5).abs() < 0.02, "ee_half={ee_half}");
}

#[test]
fn psf_centering_padding_and_cropping_preserve_peak_and_flux() {
    let scale = Angle::from_mas(12.25);
    let mut raw = RMatrix::zeros((9, 9));
    raw[[2, 6]] = 5.0;
    raw[[2, 5]] = 1.0;
    let psf = Psf::new(raw, scale).unwrap();
    assert_eq!(psf.peak_pixel(), (2, 6));

    let centered = psf.center_on_peak();
    assert_eq!(centered.peak_pixel(), (4, 4));
    assert!((centered.data()[[4, 4]] - 5.0).abs() < 1e-13);
    assert!((centered.data()[[4, 3]] - 1.0).abs() < 1e-13);

    let padded = centered.pad_to((15, 17)).unwrap();
    assert_eq!(padded.peak_pixel(), (7, 8));
    assert!((padded.total_flux() - 6.0).abs() < 1e-13);

    let cropped = padded.crop_to((9, 9)).unwrap();
    assert_eq!(cropped.peak_pixel(), (4, 4));
    assert!((cropped.total_flux() - 6.0).abs() < 1e-13);

    let norm = cropped.normalized().unwrap();
    assert!((norm.total_flux() - 1.0).abs() < 1e-13);
}
