//! Readers for spectroscopic databases.

pub mod cdms;
pub mod hitran;
pub mod jpl;
pub mod lamda;
pub mod lida;
mod partition;
mod spcat;

pub use partition::PartitionError;
pub use partition::PartitionFunction;

/// Level energy relative to the source's energy zero, stored as $E/(hc)$.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Energy(f64);

impl Energy {
    /// Constructs an energy from $E/(hc)$ in $\mathrm{cm^{-1}}$.
    #[must_use]
    pub const fn from_wavenumber_cm_inv(value: f64) -> Self {
        Self(value)
    }

    /// Constructs an energy from $E/k_{\mathrm B}$ in $\mathrm K$.
    #[must_use]
    pub const fn from_kelvin(value: f64) -> Self {
        Self(value / codata::SECOND_RADIATION_CONSTANT_CGS)
    }

    /// Returns $E/(hc)$ in $\mathrm{cm^{-1}}$.
    #[must_use]
    pub const fn as_wavenumber_cm_inv(self) -> f64 {
        self.0
    }

    /// Returns $E/k_{\mathrm B}$ in $\mathrm K$.
    #[must_use]
    pub const fn as_kelvin(self) -> f64 {
        self.0 * codata::SECOND_RADIATION_CONSTANT_CGS
    }
}

/// Physical properties of an atomic or molecular energy level.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Level {
    pub energy: Energy,
    /// Statistical weight (degeneracy).
    pub weight: f64,
}
