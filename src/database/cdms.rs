//! Reader for published CDMS `.cat` line catalogs.
//!
//! Supply the frequency unit from the catalog entry. The fixed-width record
//! does not identify the unit or the convention used for `LGINT`.

use std::io::BufRead;
use std::path::Path;

pub use super::spcat::{CatalogError, CatalogLine, FrequencyUnit};

use super::spcat::{self, Format};

/// Read a CDMS catalog in file order.
///
/// # Errors
/// Returns an error on an I/O failure or a malformed catalog record.
pub fn read(reader: impl BufRead, unit: FrequencyUnit) -> Result<Vec<CatalogLine>, CatalogError> {
    spcat::read(reader, Format::Cdms(unit))
}

/// Read a CDMS catalog from a local file.
///
/// # Errors
/// Returns an error if the file cannot be opened or read, or if a record is malformed.
pub fn read_path(
    path: impl AsRef<Path>,
    unit: FrequencyUnit,
) -> Result<Vec<CatalogLine>, CatalogError> {
    spcat::read_path(path.as_ref(), Format::Cdms(unit))
}
