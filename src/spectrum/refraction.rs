use planetes_ext::types::RVector;

use super::{SpectralAxis, Spectrum};
use super::{SpectralUnit, SpectrumError};

/// Minimum wavelength in $\mu\mathrm{m}$ ($2000\,\mathrm{\AA}$) where the standard dry-air
/// refractive-index formulas are valid.
const MIN_AIR_WAVELENGTH_UM: f64 = 0.2;

/// Standard dry-air refractive-index model used for vacuum-to-air and air-to-vacuum
/// wavelength conversions.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum AirRefraction {
    /// Standard dry air ($15\,^\circ\mathrm{C}$, $101.325\,\mathrm{kPa}$, $450\,\mathrm{ppm}$
    /// $\ce{CO2}$) from [Ciddor (1996)](https://scixplorer.org/abs/1996ApOpt..35.1566C):
    /// $n - 1 = \frac{0.05792105}{238.0185 - \sigma^{2}} + \frac{0.00167917}{57.362 - \sigma^{2}}$,
    /// where $\sigma = 1 / \lambda_{\mathrm{vac}}\,[\mu\mathrm{m}]$.
    #[default]
    Ciddor1996,
    /// IAU standard dry-air dispersion relation from
    /// [Morton (2000)](https://scixplorer.org/abs/2000ApJS..130..403M) (Eq. 8):
    /// $n - 1 = 0.0000834254 + \frac{0.02406147}{130 - s^{2}} + \frac{0.00015998}{38.9 - s^{2}}$,
    /// where $s = 10^{4} / \lambda_{\mathrm{vac}}\,[\mathrm{\AA}] = 1 / \lambda_{\mathrm{vac}}\,[\mu\mathrm{m}]$.
    Morton2000,
}

/// Evaluates the refractive index $n(\lambda_{\mathrm{vac}})$ of standard dry air at vacuum
/// wavelength `vacuum_wavelength_um` ($\mu\mathrm{m}$).
///
/// # Errors
/// Returns [`SpectrumError::InvalidSpectralValue`] if `vacuum_wavelength_um` is non-finite or
/// less than $0.2\,\mu\mathrm{m}$ ($2000\,\mathrm{\AA}$).
pub fn air_refractive_index(
    vacuum_wavelength_um: f64,
    model: AirRefraction,
) -> Result<f64, SpectrumError> {
    if !vacuum_wavelength_um.is_finite() || vacuum_wavelength_um < MIN_AIR_WAVELENGTH_UM {
        return Err(SpectrumError::InvalidSpectralValue(
            "air refractive index requires finite vacuum wavelengths >= 0.2 um (2000 A)",
        ));
    }
    let s = 1.0 / vacuum_wavelength_um;
    let s2 = s * s;
    let n_minus_1 = match model {
        AirRefraction::Ciddor1996 => 0.057_921_05 / (238.0185 - s2) + 0.001_679_17 / (57.362 - s2),
        AirRefraction::Morton2000 => {
            0.000_083_425_4 + 0.024_061_47 / (130.0 - s2) + 0.000_159_98 / (38.9 - s2)
        }
    };
    Ok(1.0 + n_minus_1)
}

/// Converts a vacuum wavelength in `unit` to its corresponding standard-air wavelength
/// $\lambda_{\mathrm{air}} = \lambda_{\mathrm{vac}} / n(\lambda_{\mathrm{vac}})$ in the same unit.
///
/// # Errors
/// Returns [`SpectrumError::UnitMismatch`] if `unit` is not a wavelength unit, or
/// [`SpectrumError::InvalidSpectralValue`] if the wavelength is non-finite or below
/// $0.2\,\mu\mathrm{m}$ ($2000\,\mathrm{\AA}$).
pub fn vacuum_to_air_wavelength(
    vacuum_wavelength: f64,
    unit: SpectralUnit,
    model: AirRefraction,
) -> Result<f64, SpectrumError> {
    let factor = wavelength_to_um_factor(unit)?;
    let vac_um = vacuum_wavelength * factor;
    let n = air_refractive_index(vac_um, model)?;
    Ok(vacuum_wavelength / n)
}

/// Converts a standard-air wavelength in `unit` to its corresponding vacuum wavelength
/// $\lambda_{\mathrm{vac}} = n(\lambda_{\mathrm{vac}}) \lambda_{\mathrm{air}}$ in the same unit
/// via fixed-point iteration to machine precision.
///
/// # Errors
/// Returns [`SpectrumError::UnitMismatch`] if `unit` is not a wavelength unit, or
/// [`SpectrumError::InvalidSpectralValue`] if the wavelength is non-finite or below the
/// $0.2\,\mu\mathrm{m}$ ($2000\,\mathrm{\AA}$) validity threshold.
pub fn air_to_vacuum_wavelength(
    air_wavelength: f64,
    unit: SpectralUnit,
    model: AirRefraction,
) -> Result<f64, SpectrumError> {
    let factor = wavelength_to_um_factor(unit)?;
    let air_um = air_wavelength * factor;
    if !air_um.is_finite() || air_um < MIN_AIR_WAVELENGTH_UM {
        return Err(SpectrumError::InvalidSpectralValue(
            "air-to-vacuum conversion requires finite wavelengths >= 0.2 um (2000 A)",
        ));
    }

    let mut vac_um = air_um;
    for _ in 0..8 {
        let next = air_um * air_refractive_index(vac_um, model)?;
        if (next - vac_um).abs() <= 1e-15 * next {
            vac_um = next;
            break;
        }
        vac_um = next;
    }
    Ok(vac_um / factor)
}

impl SpectralAxis {
    /// Converts a vacuum-wavelength spectral axis (centers and optional bin edges) to
    /// standard-air wavelengths using `model`.
    ///
    /// # Errors
    /// Returns [`SpectrumError::UnitMismatch`] if the axis is not in a wavelength unit, or
    /// [`SpectrumError::InvalidSpectralValue`] if any coordinate lies below $0.2\,\mu\mathrm{m}$.
    pub fn to_air_wavelengths(&self, model: AirRefraction) -> Result<Self, SpectrumError> {
        self.map_wavelengths(|w| vacuum_to_air_wavelength(w, self.unit, model))
    }

    /// Converts a standard-air wavelength spectral axis (centers and optional bin edges) to
    /// vacuum wavelengths using `model`.
    ///
    /// # Errors
    /// Returns [`SpectrumError::UnitMismatch`] if the axis is not in a wavelength unit, or
    /// [`SpectrumError::InvalidSpectralValue`] if any coordinate lies below $0.2\,\mu\mathrm{m}$.
    pub fn to_vacuum_wavelengths(&self, model: AirRefraction) -> Result<Self, SpectrumError> {
        self.map_wavelengths(|w| air_to_vacuum_wavelength(w, self.unit, model))
    }

    fn map_wavelengths(
        &self,
        transform: impl Fn(f64) -> Result<f64, SpectrumError>,
    ) -> Result<Self, SpectrumError> {
        if !self.unit.is_wavelength() {
            return Err(SpectrumError::UnitMismatch(
                "vacuum/air conversion requires a wavelength spectral axis",
            ));
        }
        let values = map_rvector(&self.values, &transform)?;
        let edges = match &self.edges {
            Some(e) => Some(map_rvector(e, &transform)?),
            None => None,
        };
        Ok(Self {
            values,
            unit: self.unit,
            edges,
            rest: self.rest,
            doppler: self.doppler,
        })
    }
}

impl Spectrum {
    /// Returns a copy of this spectrum with its vacuum-wavelength axis converted to
    /// standard-air wavelengths using `model`.
    ///
    /// # Errors
    /// Propagates errors from [`SpectralAxis::to_air_wavelengths`].
    pub fn to_air_wavelengths(&self, model: AirRefraction) -> Result<Self, SpectrumError> {
        Ok(Self {
            spectral_axis: self.spectral_axis.to_air_wavelengths(model)?,
            flux: self.flux.clone(),
            flux_unit: self.flux_unit,
            uncertainty: self.uncertainty.clone(),
            mask: self.mask.clone(),
        })
    }

    /// Returns a copy of this spectrum with its standard-air wavelength axis converted to
    /// vacuum wavelengths using `model`.
    ///
    /// # Errors
    /// Propagates errors from [`SpectralAxis::to_vacuum_wavelengths`].
    pub fn to_vacuum_wavelengths(&self, model: AirRefraction) -> Result<Self, SpectrumError> {
        Ok(Self {
            spectral_axis: self.spectral_axis.to_vacuum_wavelengths(model)?,
            flux: self.flux.clone(),
            flux_unit: self.flux_unit,
            uncertainty: self.uncertainty.clone(),
            mask: self.mask.clone(),
        })
    }
}

fn wavelength_to_um_factor(unit: SpectralUnit) -> Result<f64, SpectrumError> {
    match unit {
        SpectralUnit::Meter => Ok(1e6),
        SpectralUnit::Millimeter => Ok(1e3),
        SpectralUnit::Micrometer => Ok(1.0),
        SpectralUnit::Nanometer => Ok(1e-3),
        SpectralUnit::Angstrom => Ok(1e-4),
        _ => Err(SpectrumError::UnitMismatch(
            "vacuum/air conversion requires a wavelength unit",
        )),
    }
}

fn map_rvector(
    input: &RVector,
    transform: &impl Fn(f64) -> Result<f64, SpectrumError>,
) -> Result<RVector, SpectrumError> {
    let mut out = Vec::with_capacity(input.len());
    for &value in input {
        out.push(transform(value)?);
    }
    Ok(RVector::from_vec(out))
}

#[cfg(test)]
mod tests {
    use planetes_ext::types::RVector;

    use super::AirRefraction;
    use super::{air_refractive_index, air_to_vacuum_wavelength, vacuum_to_air_wavelength};
    use crate::spectrum::{FluxUnit, SpectralUnit, SpectrumError};
    use crate::spectrum::{SpectralAxis, Spectrum};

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
                    (back.spectral_axis().values()[i] - spec.spectral_axis().values()[i]).abs()
                        < 1e-14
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
}
