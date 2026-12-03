//! Reader for published JPL `.cat` line catalogs.

use std::io::BufRead;
use std::path::Path;

pub use super::spcat::CatalogLine;
pub use super::spcat::{CatalogError, FrequencyUnit};

use super::spcat;
use super::spcat::Format;

/// Read a JPL catalog in file order. Frequencies and uncertainties are in MHz.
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
