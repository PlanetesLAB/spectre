//! Reader for published JPL `.cat` line catalogs.

use std::io::BufRead;
use std::path::Path;

pub use super::spcat::{CatalogEntry, CatalogLine};
pub use super::spcat::{CatalogError, FrequencyUnit};

use super::spcat;
use super::spcat::Format;

/// Read a JPL catalog in file order. Frequencies and uncertainties are in $\mathrm{MHz}$.
///
/// # Errors
/// Returns an error on an I/O failure or a malformed catalog record.
pub fn read(reader: impl BufRead) -> Result<Vec<CatalogLine>, CatalogError> {
    spcat::read(reader, Format::Jpl)
}

/// Read a JPL catalog from a local file.
///
/// # Errors
/// Returns an error if the file cannot be opened or read, or if a record is malformed.
pub fn read_path(path: impl AsRef<Path>) -> Result<Vec<CatalogLine>, CatalogError> {
    spcat::read_path(path.as_ref(), Format::Jpl)
}

/// Read species metadata and tabulated partition functions from a JPL `catdir.cat` directory.
///
/// Each entry provides $\log_{10} Q(T)$ at $T \in \{300, 225, 150, 75, 37.5, 18.75, 9.375\}\ \mathrm{K}$.
///
/// # Errors
/// Returns an error on an I/O failure or a malformed directory record.
pub fn read_directory(reader: impl BufRead) -> Result<Vec<CatalogEntry>, CatalogError> {
    spcat::read_jpl_directory(reader)
}

/// Read species metadata and tabulated partition functions from a local JPL `catdir.cat` file.
///
/// # Errors
/// Returns an error if the file cannot be opened or read, or if a record is malformed.
pub fn read_directory_path(path: impl AsRef<Path>) -> Result<Vec<CatalogEntry>, CatalogError> {
    spcat::read_jpl_directory_path(path.as_ref())
}
