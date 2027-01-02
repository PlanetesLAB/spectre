use codata::SPEED_OF_LIGHT_IN_VACUUM;
use planetes_ext::types::{BVector, RVector};

use super::{SpectralAxis, Spectrum};
use super::{SpectralUnit, SpectrumError};

const C_KMS: f64 = SPEED_OF_LIGHT_IN_VACUUM * 1e-3;

/// Coordinate convention of a [`TabulatedLsf`]'s offset grid.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LsfAxis {
    /// Additive offset $\Delta x = x_{\mathrm{obs}} - x_{\mathrm{line}}$ in the spectrum's
    /// current [`SpectralUnit`] (constant LSF width across the axis).
    Additive,
    /// Velocity offset $\Delta v$ in $\mathrm{km\ s}^{-1}$ (constant spectral resolving
    /// power across frequency, wavelength, or wavenumber axes, with positive $\Delta v$
    /// corresponding to longer wavelength / lower frequency / higher receding velocity).
    VelocityKms,
}

/// Tabulated one-dimensional empirical line-spread function (LSF), normalized to unit
/// trapezoidal area on a strictly ascending offset grid.
#[derive(Clone, Debug, PartialEq)]
pub struct TabulatedLsf {
    offsets: RVector,
    profile: RVector,
    axis: LsfAxis,
}

impl TabulatedLsf {
    /// Constructs a tabulated LSF in additive offset coordinates $\Delta x$ matching the
    /// target spectrum's [`SpectralUnit`].
    ///
    /// Descending monotonic offset grids are reversed automatically, and `profile` is
    /// normalized to unit trapezoidal integral.
    ///
    /// # Errors
    /// Returns [`SpectrumError::InvalidLsf`] if fewer than two samples are given, lengths
    /// differ, offsets are non-monotonic or non-finite, any profile value is negative or
    /// non-finite, or the trapezoidal integral is non-positive.
    pub fn from_offsets(offsets: RVector, profile: RVector) -> Result<Self, SpectrumError> {
        Self::build(offsets, profile, LsfAxis::Additive)
    }

    /// Constructs a tabulated LSF on a velocity offset grid $\Delta v$ in
    /// $\mathrm{km\ s}^{-1}$ (representing a constant-resolving-power empirical LSF).
    ///
    /// Positive $\Delta v$ represents redshifted offsets (longer wavelength, lower
    /// frequency, higher receding velocity).
    ///
    /// # Errors
    /// Returns [`SpectrumError::InvalidLsf`] if the grid or profile fails validation.
    pub fn from_velocity_kms(
        offsets_kms: RVector,
        profile: RVector,
    ) -> Result<Self, SpectrumError> {
        Self::build(offsets_kms, profile, LsfAxis::VelocityKms)
    }

    fn build(offsets: RVector, profile: RVector, axis: LsfAxis) -> Result<Self, SpectrumError> {
        let n = offsets.len();
        if n < 2 {
            return Err(SpectrumError::InvalidLsf(
                "tabulated LSF requires at least two offset samples",
            ));
        }
        if profile.len() != n {
            return Err(SpectrumError::InvalidLsf(
                "tabulated LSF offsets and profile must have equal length",
            ));
        }
        if offsets.iter().any(|x| !x.is_finite()) {
            return Err(SpectrumError::InvalidLsf(
                "tabulated LSF offsets must be finite",
            ));
        }
        if profile.iter().any(|&p| !p.is_finite() || p < 0.0) {
            return Err(SpectrumError::InvalidLsf(
                "tabulated LSF profile values must be finite and nonnegative",
            ));
        }

        let ascending = offsets[1] > offsets[0];
        let descending = offsets[1] < offsets[0];
        if !ascending && !descending {
            return Err(SpectrumError::InvalidLsf(
                "tabulated LSF offsets must be strictly monotonic",
            ));
        }
        for i in 1..n {
            let ok = if ascending {
                offsets[i] > offsets[i - 1]
            } else {
                offsets[i] < offsets[i - 1]
            };
            if !ok {
                return Err(SpectrumError::InvalidLsf(
                    "tabulated LSF offsets must be strictly monotonic",
                ));
            }
        }

        let (offsets, mut profile) = if ascending {
            (offsets, profile)
        } else {
            let rev_x = RVector::from_shape_fn(n, |i| offsets[n - 1 - i]);
            let rev_p = RVector::from_shape_fn(n, |i| profile[n - 1 - i]);
            (rev_x, rev_p)
        };

        let mut area = 0.0;
        for i in 0..(n - 1) {
            let dx = offsets[i + 1] - offsets[i];
            area += 0.5 * dx * (profile[i] + profile[i + 1]);
        }
        if !area.is_finite() || area <= 0.0 {
            return Err(SpectrumError::InvalidLsf(
                "tabulated LSF must have positive integrated area",
            ));
        }
        profile.mapv_inplace(|p| p / area);

        Ok(Self {
            offsets,
            profile,
            axis,
        })
    }

    /// Strictly ascending offset grid.
    #[must_use]
    pub const fn offsets(&self) -> &RVector {
        &self.offsets
    }

    /// Normalized LSF profile values aligned with [`Self::offsets`].
    #[must_use]
    pub const fn profile(&self) -> &RVector {
        &self.profile
    }

    /// Offset coordinate convention of this LSF.
    #[must_use]
    pub const fn axis(&self) -> LsfAxis {
        self.axis
    }

    /// Evaluates the normalized LSF at `offset` by linear interpolation, returning `0.0`
    /// outside the tabulated support `[offsets[0], offsets[n - 1]]`.
    #[must_use]
    pub fn evaluate(&self, offset: f64) -> f64 {
        let xs = self.offsets.as_slice().unwrap_or(&[]);
        let n = xs.len();
        if n < 2 || offset < xs[0] || offset > xs[n - 1] {
            return 0.0;
        }
        let upper = xs.partition_point(|&x| x <= offset).clamp(1, n - 1);
        let lo = upper - 1;
        let t = (offset - xs[lo]) / (xs[upper] - xs[lo]);
        t.mul_add(self.profile[upper] - self.profile[lo], self.profile[lo])
    }

    fn support(&self) -> (f64, f64) {
        (self.offsets[0], self.offsets[self.offsets.len() - 1])
    }
}

impl Spectrum {
    /// Convolves the spectrum with a tabulated empirical [`TabulatedLsf`] and evaluates the
    /// result at every coordinate of `target`.
    ///
    /// Both `self` and `target` must share the same [`SpectralUnit`]. Samples within the
    /// tabulated LSF support are weighted by $L(\Delta u)\, \Delta x_{j}$ and renormalized
    /// over unmasked samples so integrated flux is conserved on both uniform and non-uniform
    /// grids, preserving asymmetric LSF orientation. Uncertainties propagate via
    /// $\sigma_{\mathrm{out}} = \sqrt{\sum_{j} w_{j}^{2} \sigma_{j}^{2}}$.
    ///
    /// # Errors
    /// Returns [`SpectrumError::UnitMismatch`] if `target` has a different [`SpectralUnit`],
    /// or propagates channel-width errors from [`SpectralAxis::channel_widths`].
    pub fn convolve_tabulated_onto(
        &self,
        target: &SpectralAxis,
        lsf: &TabulatedLsf,
    ) -> Result<Self, SpectrumError> {
        if self.spectral_axis.unit() != target.unit() {
            return Err(SpectrumError::UnitMismatch(
                "LSF convolution requires source and target axes to share the same spectral unit",
            ));
        }

        let src = self.ascending();
        let tgt_descending = !target.is_ascending();
        let tgt = if tgt_descending {
            target.reversed()
        } else {
            target.clone()
        };

        let convolved = convolve_tabulated_ascending(&src, &tgt, lsf)?;
        if tgt_descending {
            Ok(convolved.reversed())
        } else {
            Ok(convolved)
        }
    }

    /// Smooths the spectrum on its own spectral grid using a [`TabulatedLsf`].
    ///
    /// # Errors
    /// Propagates errors from [`Self::convolve_tabulated_onto`].
    pub fn smooth_tabulated(&self, lsf: &TabulatedLsf) -> Result<Self, SpectrumError> {
        self.convolve_tabulated_onto(&self.spectral_axis, lsf)
    }
}

fn convolve_tabulated_ascending(
    src: &Spectrum,
    tgt: &SpectralAxis,
    lsf: &TabulatedLsf,
) -> Result<Spectrum, SpectrumError> {
    let unit = src.spectral_axis.unit();
    let src_x = src.spectral_axis.values();
    let src_slice = src_x.as_slice().unwrap_or(&[]);
    let widths = if src.len() >= 2 || src.spectral_axis.edges.is_some() {
        src.spectral_axis.channel_widths()?
    } else {
        RVector::from_elem(1, 1.0)
    };

    let (u_min, u_max) = lsf.support();
    let n_out = tgt.len();
    let has_unc = src.uncertainty.is_some();
    let mut out_flux = RVector::zeros(n_out);
    let mut out_unc = RVector::zeros(n_out);
    let mut out_mask = vec![false; n_out];
    let mut any_masked = false;

    for (k, &x0) in tgt.values().iter().enumerate() {
        let (x_lo, x_hi) = support_bounds(x0, u_min, u_max, lsf.axis(), unit);
        let lo = src_slice.partition_point(|&x| x < x_lo);
        let hi = src_slice.partition_point(|&x| x <= x_hi);

        let mut w_sum = 0.0;
        let mut f_sum = 0.0;
        let mut var_sum = 0.0;
        for j in lo..hi {
            if src.is_masked(j) {
                continue;
            }
            let offset = lsf_offset(x0, src_slice[j], lsf.axis(), unit);
            let amp = lsf.evaluate(offset);
            if amp <= 0.0 {
                continue;
            }
            let weight = amp * widths[j];
            w_sum += weight;
            f_sum += weight * src.flux[j];
            if let Some(u) = &src.uncertainty {
                let s = weight * u[j];
                var_sum += s * s;
            }
        }

        if w_sum > 0.0 {
            out_flux[k] = f_sum / w_sum;
            out_unc[k] = var_sum.sqrt() / w_sum;
        } else {
            out_flux[k] = f64::NAN;
            out_mask[k] = true;
            any_masked = true;
        }
    }

    let mut spec = Spectrum::new(tgt.clone(), out_flux, src.flux_unit)?;
    if has_unc {
        spec = spec.with_uncertainty(out_unc)?;
    }
    if any_masked {
        spec = spec.with_mask(BVector::from_vec(out_mask))?;
    }
    Ok(spec)
}

fn lsf_offset(x_obs: f64, x_src: f64, axis: LsfAxis, unit: SpectralUnit) -> f64 {
    match axis {
        LsfAxis::Additive => x_obs - x_src,
        LsfAxis::VelocityKms => match unit {
            SpectralUnit::KilometersPerSecond => x_obs - x_src,
            SpectralUnit::MetersPerSecond => (x_obs - x_src) * 1e-3,
            u if u.is_wavelength() => C_KMS * (x_obs - x_src) / x_obs,
            _ => C_KMS * (x_src - x_obs) / x_obs,
        },
    }
}

fn support_bounds(
    x_obs: f64,
    u_min: f64,
    u_max: f64,
    axis: LsfAxis,
    unit: SpectralUnit,
) -> (f64, f64) {
    let (a, b) = match axis {
        LsfAxis::Additive => (x_obs - u_max, x_obs - u_min),
        LsfAxis::VelocityKms => match unit {
            SpectralUnit::KilometersPerSecond => (x_obs - u_max, x_obs - u_min),
            SpectralUnit::MetersPerSecond => (x_obs - u_max * 1e3, x_obs - u_min * 1e3),
            u if u.is_wavelength() => {
                (x_obs * (1.0 - u_max / C_KMS), x_obs * (1.0 - u_min / C_KMS))
            }
            _ => (x_obs * (1.0 + u_min / C_KMS), x_obs * (1.0 + u_max / C_KMS)),
        },
    };
    if a <= b { (a, b) } else { (b, a) }
}
