//! Reader for published CDMS `.cat` line catalogs.
//!
//! Supply the frequency unit from the catalog entry. The fixed-width record
//! does not identify the unit or the convention used for `LGINT`.

use std::io::BufRead;
use std::path::Path;

pub use super::spcat::CatalogLine;
pub use super::spcat::{CatalogError, FrequencyUnit};

use super::spcat;
use super::spcat::Format;

/// Read a CDMS catalog in file order.
///
/// # Errors
/// Returns an error on an I/O failure or a malformed catalog record.
pub fn read(reader: impl BufRead, unit: FrequencyUnit) -> Result<Vec<CatalogLine>, CatalogError> {
    spcat::read(reader, Format::Cdms(unit))
}

/// Valid records and diagnostics from a CDMS catalog read.
#[derive(Debug, Default)]
pub struct CatalogReport {
    /// Valid lines in file order.
    pub lines: Vec<CatalogLine>,
    /// One diagnostic per rejected record, in file order.
    pub rejected: Vec<CatalogError>,
}

/// Read usable records from a published CDMS catalog and report rejected rows.
/// Each rejection includes the original line number and field. Records are
/// never repaired by guessing missing values or reinterpreting the format.
///
/// # Errors
/// Returns an error on an I/O failure because the input could not be read in full.
pub fn read_report(
    reader: impl BufRead,
    unit: FrequencyUnit,
) -> Result<CatalogReport, CatalogError> {
    let mut report = CatalogReport::default();
    for record in spcat::records(reader, Format::Cdms(unit)) {
        match record {
            Ok(line) => report.lines.push(line),
            Err(error @ CatalogError::Field { .. }) => report.rejected.push(error),
            Err(error) => return Err(error),
        }
    }
    Ok(report)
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
