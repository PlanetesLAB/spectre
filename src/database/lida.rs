//! Readers for text exports from the [Leiden Ice Database for Astrochemistry](https://icedb.strw.leidenuniv.nl/).

use std::fs::File;
use std::io;
use std::io::BufRead;
use std::io::BufReader;
use std::path::{Path, PathBuf};

use thiserror::Error;

/// Physical quantity tabulated in the second column of a LIDA text export.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Quantity {
    Absorbance,
    RefractiveIndexReal,
    RefractiveIndexImaginary,
}

/// One measured sample, in the published units.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Sample {
    /// Wavenumber in $\mathrm{cm}^{-1}$.
    pub wavenumber_cm_inv: f64,
    /// Dimensionless value of the spectrum's quantity.
    pub value: f64,
}

/// One LIDA text export, with samples in file order.
#[derive(Clone, Debug, PartialEq)]
pub struct Spectrum {
    pub quantity: Quantity,
    pub samples: Vec<Sample>,
}

/// Errors returned by the LIDA reader.
#[derive(Debug, Error)]
pub enum LidaError {
    #[error(transparent)]
    Io(#[from] io::Error),
    #[error("could not read line {line}: {source}")]
    Read { line: usize, source: io::Error },
    #[error("line {line}: expected a positive wavenumber and a finite value in two columns")]
    Record { line: usize },
    #[error("no spectral samples found")]
    Empty,
    #[error("{}: {source}", path.display())]
    File { path: PathBuf, source: Box<Self> },
}

/// Read the two-column wavenumber and value export. Blank lines and `#` comments
/// are skipped. Values and sample ordering are preserved.
///
/// Supply `quantity` from the download's label because the text has no header
/// identifying which quantity it contains.
///
/// # Errors
/// Returns an error on an I/O failure, a malformed sample, or an empty export.
pub fn read(reader: impl BufRead, quantity: Quantity) -> Result<Spectrum, LidaError> {
    let mut samples = Vec::new();
    for (index, row) in reader.lines().enumerate() {
        let line = index + 1;
        let row = row.map_err(|source| LidaError::Read { line, source })?;
        let row = row.trim();
        if row.is_empty() || row.starts_with('#') {
            continue;
        }
        let mut columns = row.split_ascii_whitespace();
        let (Some(wavenumber), Some(value), None) =
            (columns.next(), columns.next(), columns.next())
        else {
            return Err(LidaError::Record { line });
        };
        let (Ok(wavenumber_cm_inv), Ok(value)) = (wavenumber.parse::<f64>(), value.parse::<f64>())
        else {
            return Err(LidaError::Record { line });
        };
        if !wavenumber_cm_inv.is_finite() || wavenumber_cm_inv <= 0.0 || !value.is_finite() {
            return Err(LidaError::Record { line });
        }
        samples.push(Sample {
            wavenumber_cm_inv,
            value,
        });
    }
    if samples.is_empty() {
        return Err(LidaError::Empty);
    }
    Ok(Spectrum { quantity, samples })
}

/// Read a local two-column LIDA text export.
///
/// # Errors
/// Returns an error if the file cannot be opened or read, or the export is malformed or empty.
pub fn read_path(path: impl AsRef<Path>, quantity: Quantity) -> Result<Spectrum, LidaError> {
    let path = path.as_ref();
    File::open(path)
        .map_err(LidaError::Io)
        .and_then(|file| read(BufReader::new(file), quantity))
        .map_err(|source| LidaError::File {
            path: path.to_owned(),
            source: Box::new(source),
        })
}

#[cfg(test)]
mod tests {
    use super::Sample;
    use super::read;
    use super::{LidaError, Quantity};

    #[test]
    fn preserves_negative_absorbance_and_sample_order() {
        // First sample from LIDA's pure HCOOH spectrum at 15 K.
        let rows = b"# ice spectrum\r\n\r\n3.99746E+02 -7.86261E-02\r\n390.5\t0.12\r\n";
        let spectrum = read(&rows[..], Quantity::Absorbance).unwrap();
        assert_eq!(spectrum.quantity, Quantity::Absorbance);
        assert_eq!(
            spectrum.samples,
            [
                Sample {
                    wavenumber_cm_inv: 399.746,
                    value: -0.078_626_1,
                },
                Sample {
                    wavenumber_cm_inv: 390.5,
                    value: 0.12
                },
            ]
        );
    }

    #[test]
    fn reads_optical_constants_and_reports_invalid_samples() {
        // First real refractive-index sample for CO at 10 K.
        let spectrum = read(&b"2001.62 1.3355\n"[..], Quantity::RefractiveIndexReal).unwrap();
        assert_eq!(spectrum.quantity, Quantity::RefractiveIndexReal);
        assert_eq!(spectrum.samples[0].value, 1.3355);
        for row in ["1980", "1980 0.01 3", "1980 NaN", "0 1", "inf 1"] {
            let export = format!("# header\n{row}\n");
            assert!(matches!(
                read(export.as_bytes(), Quantity::RefractiveIndexImaginary),
                Err(LidaError::Record { line: 2 })
            ));
        }
        assert!(matches!(
            read(&b"\n"[..], Quantity::RefractiveIndexImaginary),
            Err(LidaError::Empty)
        ));
    }
}
