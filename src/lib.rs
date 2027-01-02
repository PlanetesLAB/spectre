//! Readers and analysis utilities for spectroscopic and disk imaging data used by `PlanetesLAB` projects.
//!
//! Enable the `cli` feature to build the `spectre` query tool.

#![doc(
    html_logo_url = "https://raw.githubusercontent.com/PlanetesLAB/release-workflows/refs/heads/main/rustdoc-logo.jpg"
)]

pub mod beam;
#[cfg(feature = "cli")]
pub mod cli;
pub mod constants;
pub mod cube;
pub mod database;
pub mod psf;
pub mod spectrum;
