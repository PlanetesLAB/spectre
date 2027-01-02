use planetes_ext::arrays::median_in_place;
use planetes_ext::types::{BVector, RVector};

use super::usize_to_f64;
use super::{ExtrapolationMode, SpectrumError};
use super::{SpectralAxis, Spectrum};

/// Weighting scheme used by [`merge_echelle_orders`] in overlapping channels.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum MergeWeighting {
    /// Inverse-variance weighting ($w_{m} = 1 / \sigma_{m}^{2}$) whenever all contributing
    /// orders in a channel carry positive $1\sigma$ uncertainties, falling back to equal
    /// weights if uncertainties are absent.
    #[default]
    InverseVariance,
    /// Equal weights across all unmasked contributing orders in each channel.
    Uniform,
}

/// Configuration for merging overlapping echelle orders via [`merge_echelle_orders`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct EchelleMergeOptions {
    /// Weighting scheme applied in channels covered by more than one order.
    pub weighting: MergeWeighting,
    /// Multiply each subsequent overlapping order (flux and uncertainty) by the median
    /// flux ratio over positive-flux overlapping channels to align order-to-order scale
    /// offsets prior to merging.
    pub match_overlap_scales: bool,
    /// Handling of target bins not covered by any unmasked input order.
    pub extrapolation: ExtrapolationMode,
}

impl Default for EchelleMergeOptions {
    fn default() -> Self {
        Self {
            weighting: MergeWeighting::InverseVariance,
            match_overlap_scales: false,
            extrapolation: ExtrapolationMode::NanFill,
        }
    }
}

impl Spectrum {
    /// Divides the spectrum's flux and optional $1\sigma$ uncertainty by an instrumental
    /// `blaze` throughput profile, masking channels where `blaze <= min_blaze` or non-finite.
    ///
    /// Dividing uncertainties by the blaze profile naturally increases noise toward the
    /// low-throughput order edges so subsequent inverse-variance [`merge_echelle_orders`]
    /// down-weights noisy order wings.
    ///
    /// # Errors
    /// Returns [`SpectrumError::LengthMismatch`] if `blaze.len() != self.len()`, or
    /// [`SpectrumError::InvalidSpectralValue`] if `min_blaze` is negative or non-finite.
    pub fn correct_blaze(&self, blaze: &RVector, min_blaze: f64) -> Result<Self, SpectrumError> {
        if blaze.len() != self.len() {
            return Err(SpectrumError::LengthMismatch {
                field: "blaze",
                expected: self.len(),
                actual: blaze.len(),
            });
        }
        if !min_blaze.is_finite() || min_blaze < 0.0 {
            return Err(SpectrumError::InvalidSpectralValue(
                "minimum blaze threshold must be finite and nonnegative",
            ));
        }

        let n = self.len();
        let mut flux = RVector::zeros(n);
        let mut unc = self.uncertainty.as_ref().map(|_| RVector::zeros(n));
        let mut mask = vec![false; n];
        let mut any_masked = false;

        for i in 0..n {
            let b = blaze[i];
            if self.is_masked(i) || !b.is_finite() || b <= min_blaze || b <= 0.0 {
                flux[i] = f64::NAN;
                mask[i] = true;
                any_masked = true;
            } else {
                flux[i] = self.flux[i] / b;
                if let (Some(out_u), Some(in_u)) = (unc.as_mut(), self.uncertainty.as_ref()) {
                    out_u[i] = in_u[i] / b;
                }
            }
        }

        let mut out = Self::new(self.spectral_axis.clone(), flux, self.flux_unit)?;
        if let Some(u) = unc {
            out = out.with_uncertainty(u)?;
        }
        if any_masked {
            out = out.with_mask(BVector::from_vec(mask))?;
        }
        Ok(out)
    }
}

/// Resamples overlapping echelle orders onto a common `target` [`SpectralAxis`] using
/// flux-conserving resampling and merges overlapping channels according to `options`.
///
/// All orders must share `target.unit()` and the same [`super::FluxUnit`]. When
/// `options.weighting` is [`MergeWeighting::InverseVariance`] and all contributing orders
/// carry positive uncertainties, merged fluxes and uncertainties satisfy
/// $F_{k} = \frac{\sum_{m} F_{m,k} / \sigma_{m,k}^{2}}{\sum_{m} 1 / \sigma_{m,k}^{2}}$
/// and $\sigma_{k} = \left(\sum_{m} 1 / \sigma_{m,k}^{2}\right)^{-1/2}$.
///
/// # Errors
/// Returns [`SpectrumError::EmptySpectrum`] if `orders` is empty or if
/// [`ExtrapolationMode::Truncate`] removes all target bins, [`SpectrumError::UnitMismatch`]
/// if spectral or flux units disagree, or propagates resampling errors.
pub fn merge_echelle_orders(
    orders: &[&Spectrum],
    target: &SpectralAxis,
    options: EchelleMergeOptions,
) -> Result<Spectrum, SpectrumError> {
    let Some(&first) = orders.first() else {
        return Err(SpectrumError::EmptySpectrum);
    };
    let target_unit = target.unit();
    let flux_unit = first.flux_unit();
    let all_have_unc = orders.iter().all(|s| s.uncertainty().is_some());

    let mut resampled = Vec::with_capacity(orders.len());
    for (idx, &order) in orders.iter().enumerate() {
        if order.spectral_axis().unit() != target_unit {
            return Err(SpectrumError::UnitMismatch(
                "all echelle orders must share the target spectral unit",
            ));
        }
        if order.flux_unit() != flux_unit {
            return Err(SpectrumError::UnitMismatch(
                "all echelle orders must share the same flux unit",
            ));
        }
        let spec = order.resample_flux_conserving(target, ExtrapolationMode::NanFill)?;
        let first_valid = (0..spec.len())
            .find(|&k| !spec.is_masked(k))
            .unwrap_or(spec.len());
        resampled.push((first_valid, idx, spec));
    }

    if options.match_overlap_scales {
        resampled.sort_by_key(|&(first_valid, idx, _)| (first_valid, idx));
        align_overlap_scales(&mut resampled, options.weighting);
    }

    let specs: Vec<&Spectrum> = resampled.iter().map(|(_, _, s)| s).collect();
    combine_resampled_orders(&specs, target, flux_unit, all_have_unc, options)
}

fn align_overlap_scales(orders: &mut [(usize, usize, Spectrum)], weighting: MergeWeighting) {
    let Some((_, _, first)) = orders.first() else {
        return;
    };
    let n = first.len();
    let mut ref_w = vec![0.0_f64; n];
    let mut ref_wf = vec![0.0_f64; n];
    accumulate_reference(first, weighting, &mut ref_w, &mut ref_wf);

    for (_, _, order) in orders.iter_mut().skip(1) {
        let mut ratios = Vec::new();
        for k in 0..n {
            if ref_w[k] > 0.0 && !order.is_masked(k) {
                let ref_flux = ref_wf[k] / ref_w[k];
                let ord_flux = order.flux[k];
                if ref_flux > 0.0 && ord_flux > 0.0 {
                    ratios.push(ref_flux / ord_flux);
                }
            }
        }
        if let Some(scale) = median_in_place(&mut ratios)
            && scale.is_finite()
            && scale > 0.0
        {
            order.flux.mapv_inplace(|f| f * scale);
            if let Some(unc) = order.uncertainty.as_mut() {
                unc.mapv_inplace(|u| u * scale);
            }
        }
        accumulate_reference(order, weighting, &mut ref_w, &mut ref_wf);
    }
}

fn accumulate_reference(
    spec: &Spectrum,
    weighting: MergeWeighting,
    ref_w: &mut [f64],
    ref_wf: &mut [f64],
) {
    for k in 0..spec.len() {
        if spec.is_masked(k) {
            continue;
        }
        let w = match weighting {
            MergeWeighting::InverseVariance => spec
                .uncertainty
                .as_ref()
                .map_or(1.0, |u| if u[k] > 0.0 { 1.0 / (u[k] * u[k]) } else { 1.0 }),
            MergeWeighting::Uniform => 1.0,
        };
        ref_w[k] += w;
        ref_wf[k] += w * spec.flux[k];
    }
}

fn combine_resampled_orders(
    specs: &[&Spectrum],
    target: &SpectralAxis,
    flux_unit: super::FluxUnit,
    all_have_unc: bool,
    options: EchelleMergeOptions,
) -> Result<Spectrum, SpectrumError> {
    let n = target.len();
    let mut kept_indices = Vec::with_capacity(n);
    let mut out_flux = Vec::with_capacity(n);
    let mut out_unc = Vec::with_capacity(n);
    let mut out_mask = Vec::with_capacity(n);
    let mut any_masked = false;

    for k in 0..n {
        let mut count = 0_usize;
        let mut can_ivar =
            matches!(options.weighting, MergeWeighting::InverseVariance) && all_have_unc;
        for &spec in specs {
            if !spec.is_masked(k) {
                count += 1;
                if can_ivar && spec.uncertainty.as_ref().is_none_or(|u| u[k] <= 0.0) {
                    can_ivar = false;
                }
            }
        }

        if count == 0 {
            match options.extrapolation {
                ExtrapolationMode::Truncate => continue,
                ExtrapolationMode::ZeroFill => {
                    kept_indices.push(k);
                    out_flux.push(0.0);
                    out_unc.push(0.0);
                    out_mask.push(false);
                }
                ExtrapolationMode::NanFill => {
                    kept_indices.push(k);
                    out_flux.push(f64::NAN);
                    out_unc.push(0.0);
                    out_mask.push(true);
                    any_masked = true;
                }
            }
            continue;
        }

        let (flux_k, unc_k) = if can_ivar {
            let mut weight_sum = 0.0;
            let mut weighted_flux = 0.0;
            for &spec in specs {
                if !spec.is_masked(k) {
                    let s = spec.uncertainty.as_ref().map_or(1.0, |u| u[k]);
                    let w = 1.0 / (s * s);
                    weight_sum += w;
                    weighted_flux += w * spec.flux[k];
                }
            }
            (weighted_flux / weight_sum, (1.0 / weight_sum).sqrt())
        } else {
            let mut f_sum = 0.0;
            let mut var_sum = 0.0;
            for &spec in specs {
                if !spec.is_masked(k) {
                    f_sum += spec.flux[k];
                    if let Some(u) = spec.uncertainty.as_ref() {
                        var_sum += u[k] * u[k];
                    }
                }
            }
            let denom = usize_to_f64(count);
            (f_sum / denom, var_sum.sqrt() / denom)
        };

        kept_indices.push(k);
        out_flux.push(flux_k);
        out_unc.push(unc_k);
        out_mask.push(false);
    }

    if kept_indices.is_empty() {
        return Err(SpectrumError::EmptySpectrum);
    }

    let axis = if kept_indices.len() == n {
        target.clone()
    } else {
        target.slice_indices(&kept_indices)
    };

    let mut merged = Spectrum::new(axis, RVector::from_vec(out_flux), flux_unit)?;
    if all_have_unc {
        merged = merged.with_uncertainty(RVector::from_vec(out_unc))?;
    }
    if any_masked {
        merged = merged.with_mask(BVector::from_vec(out_mask))?;
    }
    Ok(merged)
}
