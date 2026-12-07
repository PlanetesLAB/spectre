use std::f64::consts::{LN_2, PI};

/// Conversion factor from 2D Gaussian $\mathrm{FWHM}^2$ to effective solid angle:
/// $\Omega = \frac{\pi}{4 \ln 2} \theta_{\mathrm{maj}} \theta_{\mathrm{min}}$.
pub const FWHM_TO_AREA: f64 = 2.0 * PI / (8.0 * LN_2);

/// Conversion factor from Gaussian standard deviation $\sigma$ to $\mathrm{FWHM}$:
/// $\sqrt{8 \ln 2}$.
pub const SIGMA_TO_FWHM: f64 = 2.354_820_045_030_949_3;
