//! Readers and utilities for spectroscopic data.

#![doc(
    html_logo_url = "https://raw.githubusercontent.com/PlanetesLAB/release-workflows/refs/heads/main/rustdoc-logo.jpg"
)]

pub mod constants;
pub mod database;
pub mod errors;
#[cfg(feature = "splatalogue")]
pub mod splatalogue;
