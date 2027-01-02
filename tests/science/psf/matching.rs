use num_complex::Complex64;
use planetes_ext::types::RMatrix;
use rustfft::FftPlanner;

use crate::usize_to_f64;
use spectre::beam::{Angle, Beam};
use spectre::psf::convolve_fft;
use spectre::psf::{ConvolveOptions, MatchingOptions, Psf};
use spectre::psf::{FourierWindow, PsfError};

fn fft2_forward(buf: &mut [Complex64], ny: usize, nx: usize) {
    let mut planner = FftPlanner::new();
    let row_fft = planner.plan_fft_forward(nx);
    for row in buf.chunks_exact_mut(nx) {
        row_fft.process(row);
    }
    let col_fft = planner.plan_fft_forward(ny);
    let mut col = vec![Complex64::new(0.0, 0.0); ny];
    for x in 0..nx {
        for y in 0..ny {
            col[y] = buf[y * nx + x];
        }
        col_fft.process(&mut col);
        for y in 0..ny {
            buf[y * nx + x] = col[y];
        }
    }
}

/// Generates an exact physical diffraction-limited PSF from an annular pupil aperture
/// (representing an obscured telescope such as JWST, VLT/SPHERE, or Keck/NIRC2) via
/// the squared modulus of the pupil 2D FFT.
fn synthetic_diffraction_psf(
    shape: (usize, usize),
    pixel_scale: Angle,
    pupil_radius_frac: f64,
    obstruction_frac: f64,
) -> Psf {
    let (ny, nx) = shape;
    let cy = usize_to_f64(ny / 2);
    let cx = usize_to_f64(nx / 2);
    let r_outer = pupil_radius_frac * usize_to_f64(ny.min(nx));
    let r_inner = obstruction_frac * r_outer;

    let mut buf = vec![Complex64::new(0.0, 0.0); ny * nx];
    for y in 0..ny {
        let dy = usize_to_f64(y) - cy;
        for x in 0..nx {
            let dx = usize_to_f64(x) - cx;
            let r = dy.hypot(dx);
            if r <= r_outer && r >= r_inner {
                buf[y * nx + x] = Complex64::new(1.0, 0.0);
            }
        }
    }

    fft2_forward(&mut buf, ny, nx);

    // Shift DC to (ny / 2, nx / 2) and take |E|^2.
    let mut img = RMatrix::zeros((ny, nx));
    let hy = ny / 2;
    let hx = nx / 2;
    for y in 0..ny {
        let sy = (y + ny - hy) % ny;
        for x in 0..nx {
            let sx = (x + nx - hx) % nx;
            img[[y, x]] = buf[sy * nx + sx].norm_sqr();
        }
    }
    Psf::new(img, pixel_scale).unwrap().normalized().unwrap()
}

#[test]
fn fourier_windows_satisfy_equivalence_relations_and_validation() {
    let shape = (33, 33);
    let hann = FourierWindow::Hanning.evaluate(shape).unwrap();
    let scb_hann = FourierWindow::SplitCosineBell {
        alpha: 1.0,
        beta: 0.0,
    }
    .evaluate(shape)
    .unwrap();
    let tukey = FourierWindow::Tukey { alpha: 0.4 }.evaluate(shape).unwrap();
    let scb_tukey = FourierWindow::SplitCosineBell {
        alpha: 0.4,
        beta: 0.6,
    }
    .evaluate(shape)
    .unwrap();
    let cosbell = FourierWindow::CosineBell { alpha: 0.5 }
        .evaluate(shape)
        .unwrap();
    let scb_cos = FourierWindow::SplitCosineBell {
        alpha: 0.5,
        beta: 0.0,
    }
    .evaluate(shape)
    .unwrap();
    let tophat = FourierWindow::TopHat { beta: 0.35 }
        .evaluate(shape)
        .unwrap();
    let scb_th = FourierWindow::SplitCosineBell {
        alpha: 0.0,
        beta: 0.35,
    }
    .evaluate(shape)
    .unwrap();

    for y in 0..33 {
        for x in 0..33 {
            assert!((hann[[y, x]] - scb_hann[[y, x]]).abs() < 1e-15);
            assert!((tukey[[y, x]] - scb_tukey[[y, x]]).abs() < 1e-15);
            assert!((cosbell[[y, x]] - scb_cos[[y, x]]).abs() < 1e-15);
            assert!((tophat[[y, x]] - scb_th[[y, x]]).abs() < 1e-15);
        }
    }

    // DC center is always 1.0; corner (r = sqrt(2) > 1) is 0.0 for all tapers.
    assert!((hann[[16, 16]] - 1.0).abs() < 1e-15);
    assert!((hann[[0, 0]]).abs() < 1e-15);
    assert!((tukey[[16, 16]] - 1.0).abs() < 1e-15);
    assert!((tukey[[0, 0]]).abs() < 1e-15);
    assert!((tophat[[16, 16]] - 1.0).abs() < 1e-15);
    assert!((tophat[[0, 0]]).abs() < 1e-15);

    assert!(matches!(
        FourierWindow::SplitCosineBell {
            alpha: 1.2,
            beta: 0.2
        }
        .evaluate(shape),
        Err(PsfError::InvalidOption(_))
    ));
    assert!(matches!(
        FourierWindow::TopHat { beta: -0.1 }.evaluate(shape),
        Err(PsfError::InvalidOption(_))
    ));
}

#[test]
fn gaussian_fourier_matching_recovers_analytical_beam_matching_kernel() {
    let scale = Angle::from_arcsec(0.02);
    let shape = (65, 65);
    let src_beam = Beam::new(
        Angle::from_arcsec(0.14),
        Angle::from_arcsec(0.10),
        Angle::from_deg(20.0),
    )
    .unwrap();
    let tgt_beam = Beam::new(
        Angle::from_arcsec(0.26),
        Angle::from_arcsec(0.22),
        Angle::from_deg(-35.0),
    )
    .unwrap();

    let src_psf = Psf::from_beam(src_beam, scale, Some(shape)).unwrap();
    let tgt_psf = Psf::from_beam(tgt_beam, scale, Some(shape)).unwrap();

    let analytic = src_beam
        .matching_kernel(tgt_beam, scale, Some(shape))
        .unwrap();
    let fourier = src_psf
        .matching_kernel(
            &tgt_psf,
            MatchingOptions {
                window: FourierWindow::SplitCosineBell {
                    alpha: 0.35,
                    beta: 0.35,
                },
                wiener: None,
                normalize: true,
            },
        )
        .unwrap();

    assert!((fourier.iter().sum::<f64>() - 1.0).abs() < 1e-13);

    let max_kernel_diff = fourier
        .iter()
        .zip(analytic.iter())
        .map(|(&a, &b)| (a - b).abs())
        .fold(0.0_f64, f64::max);
    assert!(
        max_kernel_diff < 1e-4,
        "max kernel diff vs analytic Gaussian = {max_kernel_diff}"
    );

    let quality = src_psf
        .evaluate_matching_quality(&tgt_psf, &fourier)
        .unwrap();
    assert!(
        quality.negative_weight < 1e-3,
        "unexpected negative weight W_- = {}",
        quality.negative_weight
    );
    assert!(
        quality.residual < 1e-3,
        "unexpected L1 residual D = {}",
        quality.residual
    );
}

#[test]
fn diffraction_psf_matching_handles_otf_nulls_with_window_and_wiener() {
    let scale = Angle::from_mas(12.25);
    let shape = (65, 65);

    // Narrower short-wavelength obstructed diffraction PSF -> broader longer-wavelength PSF.
    let src = synthetic_diffraction_psf(shape, scale, 0.24, 0.25);
    let tgt = synthetic_diffraction_psf(shape, scale, 0.14, 0.25);

    // SplitCosineBell radial low-pass windowing spanning the target OTF cutoff (~0.56)
    // while rolling off before the source OTF cutoff (~0.96).
    let k_win = src
        .matching_kernel(
            &tgt,
            MatchingOptions {
                window: FourierWindow::SplitCosineBell {
                    alpha: 0.35,
                    beta: 0.50,
                },
                wiener: None,
                normalize: true,
            },
        )
        .unwrap();
    let q_win = src.evaluate_matching_quality(&tgt, &k_win).unwrap();
    assert!(
        q_win.residual < 0.05,
        "windowed diffraction residual too high: D = {}",
        q_win.residual
    );
    assert!(
        q_win.negative_weight < 0.5,
        "windowed diffraction ringing too high: W_- = {}",
        q_win.negative_weight
    );

    // Wiener damping across OTF nulls with a gentle Tukey taper.
    let k_wiener = src
        .matching_kernel(
            &tgt,
            MatchingOptions {
                window: FourierWindow::Tukey { alpha: 0.3 },
                wiener: Some(1e-3),
                normalize: true,
            },
        )
        .unwrap();
    let q_wiener = src.evaluate_matching_quality(&tgt, &k_wiener).unwrap();
    assert!(
        q_wiener.residual < 0.05,
        "Wiener diffraction residual too high: D = {}",
        q_wiener.residual
    );

    // Also match the diffraction PSF directly to a broader analytical Gaussian beam.
    let gauss_tgt = Psf::from_beam(
        Beam::circular(Angle::from_mas(110.0)).unwrap(),
        scale,
        Some(shape),
    )
    .unwrap();
    let k_to_gauss = src
        .matching_kernel(
            &gauss_tgt,
            MatchingOptions {
                window: FourierWindow::SplitCosineBell {
                    alpha: 0.25,
                    beta: 0.25,
                },
                wiener: Some(1e-4),
                normalize: true,
            },
        )
        .unwrap();
    let q_gauss = src
        .evaluate_matching_quality(&gauss_tgt, &k_to_gauss)
        .unwrap();
    assert!(
        q_gauss.residual < 0.03,
        "diffraction-to-Gaussian residual too high: D = {}",
        q_gauss.residual
    );
}

#[test]
fn identical_and_shifted_psfs_recover_delta_and_exact_shift_without_flip() {
    let scale = Angle::from_mas(10.0);
    let shape = (33, 33);
    let base = Psf::from_beam(
        Beam::circular(Angle::from_mas(50.0)).unwrap(),
        scale,
        Some(shape),
    )
    .unwrap();

    // Identical PSFs -> centered unit delta kernel.
    let id_kernel = base
        .matching_kernel(
            &base,
            MatchingOptions {
                window: FourierWindow::None,
                wiener: None,
                normalize: true,
            },
        )
        .unwrap();
    assert!((id_kernel[[16, 16]] - 1.0).abs() < 1e-12);
    let id_q = base.evaluate_matching_quality(&base, &id_kernel).unwrap();
    assert!(id_q.residual < 1e-11);
    assert!(id_q.negative_weight < 1e-11);

    // Shift target by (+2 rows, -3 cols) -> matching kernel must put peak at (16 + 2, 16 - 3).
    let mut shifted_arr = RMatrix::zeros(shape);
    for y in 2..33 {
        for x in 0..30 {
            shifted_arr[[y, x]] = base.data()[[y - 2, x + 3]];
        }
    }
    let shifted = Psf::new(shifted_arr, scale).unwrap().normalized().unwrap();
    let shift_kernel = base
        .matching_kernel(
            &shifted,
            MatchingOptions {
                window: FourierWindow::SplitCosineBell {
                    alpha: 0.3,
                    beta: 0.4,
                },
                wiener: Some(1e-6),
                normalize: true,
            },
        )
        .unwrap();
    let convolved = convolve_fft(base.data(), &shift_kernel, ConvolveOptions::default()).unwrap();
    let l1: f64 = convolved
        .iter()
        .zip(shifted.data().iter())
        .map(|(&a, &b)| (a - b).abs())
        .sum();
    assert!(l1 < 0.02, "shifted PSF match L1 = {l1}");
}

#[test]
fn matching_kernel_rejects_mismatched_shapes_scales_and_bad_wiener() {
    let scale1 = Angle::from_mas(10.0);
    let scale2 = Angle::from_mas(12.0);
    let p1 = Psf::from_beam(
        Beam::circular(Angle::from_mas(40.0)).unwrap(),
        scale1,
        Some((25, 25)),
    )
    .unwrap();
    let p_shape = Psf::from_beam(
        Beam::circular(Angle::from_mas(40.0)).unwrap(),
        scale1,
        Some((31, 31)),
    )
    .unwrap();
    let p_scale = Psf::from_beam(
        Beam::circular(Angle::from_mas(40.0)).unwrap(),
        scale2,
        Some((25, 25)),
    )
    .unwrap();

    assert!(matches!(
        p1.matching_kernel(&p_shape, MatchingOptions::default()),
        Err(PsfError::InvalidShape(_))
    ));
    assert!(matches!(
        p1.matching_kernel(&p_scale, MatchingOptions::default()),
        Err(PsfError::InvalidOption(_))
    ));
    assert!(matches!(
        p1.matching_kernel(
            &p1,
            MatchingOptions {
                wiener: Some(-1e-3),
                ..MatchingOptions::default()
            }
        ),
        Err(PsfError::InvalidOption(_))
    ));
}
