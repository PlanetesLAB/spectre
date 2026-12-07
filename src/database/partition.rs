use thiserror::Error;

/// Errors returned when constructing or evaluating a [`PartitionFunction`].
#[derive(Debug, Error, PartialEq)]
pub enum PartitionError {
    #[error("partition function table must contain at least one (T, Q) sample")]
    Empty,

    #[error("invalid partition function sample (T = {temperature_k} K, Q = {q})")]
    InvalidSample { temperature_k: f64, q: f64 },

    #[error("duplicate partition function temperature {temperature_k} K")]
    DuplicateTemperature { temperature_k: f64 },

    #[error("temperature {temperature_k} K is outside tabulated range [{min_k}, {max_k}] K")]
    OutOfRange {
        temperature_k: f64,
        min_k: f64,
        max_k: f64,
    },
}

/// Tabulated molecular partition function $Q(T)$ evaluated strictly within its
/// published temperature domain.
///
/// Samples are stored in strictly ascending order of temperature $T$ in $\mathrm{K}$.
/// In-range evaluation interpolates linearly in $(\ln T, \ln Q)$, which is exact
/// for rigid-rotor power-law scaling $Q(T) \propto T^{d/2}$.
#[derive(Debug, Clone, PartialEq)]
pub struct PartitionFunction {
    samples: Vec<(f64, f64)>,
}

impl PartitionFunction {
    /// Constructs a tabulated partition function from `(temperature_k, q)` pairs.
    ///
    /// Samples may be supplied in any temperature order and are sorted ascending
    /// by temperature in $\mathrm{K}$.
    ///
    /// # Errors
    /// Returns [`PartitionError::Empty`] if `samples` is empty,
    /// [`PartitionError::InvalidSample`] if any temperature or partition function
    /// value is non-positive or non-finite, or [`PartitionError::DuplicateTemperature`]
    /// if two samples share the same temperature.
    pub fn new(mut samples: Vec<(f64, f64)>) -> Result<Self, PartitionError> {
        if samples.is_empty() {
            return Err(PartitionError::Empty);
        }
        for &(temperature_k, q) in &samples {
            if !temperature_k.is_finite() || temperature_k <= 0.0 || !q.is_finite() || q <= 0.0 {
                return Err(PartitionError::InvalidSample { temperature_k, q });
            }
        }
        samples.sort_by(|(t_a, _), (t_b, _)| t_a.total_cmp(t_b));
        for pair in samples.windows(2) {
            if pair[0].0.total_cmp(&pair[1].0).is_eq() {
                return Err(PartitionError::DuplicateTemperature {
                    temperature_k: pair[0].0,
                });
            }
        }
        Ok(Self { samples })
    }

    /// Tabulated `(temperature_k, q)` samples in strictly ascending temperature order.
    #[must_use]
    pub fn samples(&self) -> &[(f64, f64)] {
        &self.samples
    }

    /// Inclusive tabulated temperature domain `(min_k, max_k)` in $\mathrm{K}$.
    #[must_use]
    pub fn temperature_range(&self) -> (f64, f64) {
        let min_k = self.samples[0].0;
        let max_k = self.samples[self.samples.len() - 1].0;
        (min_k, max_k)
    }

    /// Evaluates $Q(T)$ at `temperature_k` (in $\mathrm{K}$) by log-log interpolation
    /// between bracketing tabulated temperatures.
    ///
    /// Returns the exact tabulated value at grid points and never extrapolates
    /// outside [`Self::temperature_range`].
    ///
    /// # Errors
    /// Returns [`PartitionError::OutOfRange`] if `temperature_k` is non-finite or
    /// outside the tabulated `[min_k, max_k]` domain.
    pub fn eval(&self, temperature_k: f64) -> Result<f64, PartitionError> {
        let (min_k, max_k) = self.temperature_range();
        if !temperature_k.is_finite() || temperature_k < min_k || temperature_k > max_k {
            return Err(PartitionError::OutOfRange {
                temperature_k,
                min_k,
                max_k,
            });
        }

        let idx = self.samples.partition_point(|&(t, _)| t < temperature_k);
        if self.samples[idx].0.total_cmp(&temperature_k).is_eq() {
            return Ok(self.samples[idx].1);
        }

        let (t0, q0) = self.samples[idx - 1];
        let (t1, q1) = self.samples[idx];
        let weight = (temperature_k.ln() - t0.ln()) / (t1.ln() - t0.ln());
        Ok((q0.ln() + weight * (q1.ln() - q0.ln())).exp())
    }
}

#[cfg(test)]
mod tests {
    use super::PartitionError;
    use super::PartitionFunction;

    #[test]
    fn sorts_samples_and_interpolates_power_law_exactly() {
        let q = PartitionFunction::new(vec![
            (300.0, 2.0 * 300.0_f64.powf(1.5)),
            (75.0, 2.0 * 75.0_f64.powf(1.5)),
            (150.0, 2.0 * 150.0_f64.powf(1.5)),
        ])
        .unwrap();

        assert_eq!(q.temperature_range(), (75.0, 300.0));
        assert_eq!(q.eval(75.0).unwrap(), 2.0 * 75.0_f64.powf(1.5));
        assert_eq!(q.eval(300.0).unwrap(), 2.0 * 300.0_f64.powf(1.5));

        let mid = q.eval(112.5).unwrap();
        let expected = 2.0 * 112.5_f64.powf(1.5);
        assert!((mid - expected).abs() / expected < 1e-12);
    }

    #[test]
    fn rejects_invalid_tables_and_out_of_range_temperatures() {
        assert_eq!(PartitionFunction::new(vec![]), Err(PartitionError::Empty));
        assert_eq!(
            PartitionFunction::new(vec![(0.0, 10.0)]),
            Err(PartitionError::InvalidSample {
                temperature_k: 0.0,
                q: 10.0
            })
        );
        assert_eq!(
            PartitionFunction::new(vec![(10.0, 2.0), (10.0, 3.0)]),
            Err(PartitionError::DuplicateTemperature {
                temperature_k: 10.0
            })
        );

        let q = PartitionFunction::new(vec![(9.375, 3.7), (300.0, 109.1)]).unwrap();
        assert_eq!(
            q.eval(5.0),
            Err(PartitionError::OutOfRange {
                temperature_k: 5.0,
                min_k: 9.375,
                max_k: 300.0
            })
        );
        assert_eq!(
            q.eval(500.0),
            Err(PartitionError::OutOfRange {
                temperature_k: 500.0,
                min_k: 9.375,
                max_k: 300.0
            })
        );
    }
}
