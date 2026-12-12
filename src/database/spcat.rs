use std::fs::File;
use std::io;
use std::io::BufRead;
use std::io::BufReader;
use std::ops::Range;
use std::path::{Path, PathBuf};
use std::str::FromStr;

use thiserror::Error;

use super::PartitionError;
use super::{Energy, PartitionFunction};

/// Standard temperatures (in $\mathrm{K}$) tabulated in JPL `catdir.cat`.
const JPL_TEMPERATURES_K: [f64; 7] = [300.0, 225.0, 150.0, 75.0, 37.5, 18.75, 9.375];

/// Standard temperatures (in $\mathrm{K}$) tabulated in CDMS `partition_function.html`.
const CDMS_TEMPERATURES_K: [f64; 11] = [
    1000.0, 500.0, 300.0, 225.0, 150.0, 75.0, 37.5, 18.75, 9.375, 5.0, 2.725,
];

/// Metadata and tabulated partition function for one species entry in a JPL or CDMS directory.
#[derive(Debug, Clone, PartialEq)]
pub struct CatalogEntry {
    /// Positive catalog species tag.
    pub tag: u32,
    /// Species name or formula as tabulated in the catalog directory.
    pub name: String,
    /// Published transition count for this entry.
    pub line_count: usize,
    /// Tabulated partition function $Q(T)$.
    pub partition_function: PartitionFunction,
}

/// Unit of the line position and its uncertainty in a catalog file.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FrequencyUnit {
    Megahertz,
    WavenumberCmInv,
}

/// A transition in a published CDMS or JPL line catalog.
#[derive(Debug, Clone, PartialEq)]
pub struct CatalogLine {
    /// Rest frequency or vacuum wavenumber, in [`Self::frequency_unit`].
    pub frequency: f64,
    /// Estimated or experimental uncertainty, in [`Self::frequency_unit`].
    pub frequency_uncertainty: f64,
    pub frequency_unit: FrequencyUnit,
    /// Raw `LGINT` field, usually $\log_{10}$ of the integrated intensity at $300\ \mathrm{K}$
    /// in $\mathrm{nm}^{2}\ \mathrm{MHz}$. Check the entry metadata for CDMS line-strength catalogs.
    pub lgint: f64,
    /// Degrees of freedom for the rotational partition function.
    pub degrees_of_freedom: u8,
    pub lower_energy: Energy,
    /// Upper-state statistical weight, or `None` for a catalog overflow marker.
    pub upper_degeneracy: Option<u16>,
    /// Catalog species tag. A negative sign marks a laboratory measurement.
    pub signed_tag: i32,
    /// `QNFMT` code describing the quantum numbers in the record.
    pub quantum_number_format: u16,
    /// The quantum-number tail exactly as supplied, including padding.
    pub quantum_numbers: String,
}

impl CatalogLine {
    /// Rest frequency in MHz.
    #[must_use]
    pub fn frequency_mhz(&self) -> f64 {
        match self.frequency_unit {
            FrequencyUnit::Megahertz => self.frequency,
            FrequencyUnit::WavenumberCmInv => {
                self.frequency * (codata::SPEED_OF_LIGHT_IN_VACUUM_CGS / 1e6)
            }
        }
    }

    /// Species identifier independent of the laboratory-measurement flag.
    #[must_use]
    pub const fn species_tag(&self) -> u32 {
        self.signed_tag.unsigned_abs()
    }
}

/// Errors returned when reading a CDMS or JPL catalog.
#[derive(Debug, Error)]
pub enum CatalogError {
    #[error(transparent)]
    Io(#[from] io::Error),
    #[error("could not read line {line}: {source}")]
    Read { line: usize, source: io::Error },
    #[error("line {line}: invalid {field} field {value:?}")]
    Field {
        line: usize,
        field: &'static str,
        value: String,
    },
    #[error("{}: {source}", path.display())]
    File { path: PathBuf, source: Box<Self> },
    #[error(transparent)]
    Partition(#[from] PartitionError),
}

#[derive(Clone, Copy)]
pub(super) enum Format {
    Cdms(FrequencyUnit),
    Jpl,
}

pub(super) fn read(reader: impl BufRead, format: Format) -> Result<Vec<CatalogLine>, CatalogError> {
    records(reader, format).collect()
}

pub(super) fn records(
    reader: impl BufRead,
    format: Format,
) -> impl Iterator<Item = Result<CatalogLine, CatalogError>> {
    let mut first_record = true;
    reader
        .split(b'\n')
        .enumerate()
        .filter_map(move |(index, result)| {
            let line = index + 1;
            let bytes = match result {
                Ok(bytes) => bytes,
                Err(source) => return Some(Err(CatalogError::Read { line, source })),
            };
            let bytes = bytes.strip_suffix(b"\r").unwrap_or(&bytes);
            let Ok(record) = std::str::from_utf8(bytes) else {
                first_record = false;
                return Some(Err(invalid_field(
                    line,
                    "record",
                    &String::from_utf8_lossy(bytes),
                )));
            };
            if record.trim().is_empty() {
                return None;
            }
            let is_title = first_record && matches!(format, Format::Jpl) && is_jpl_title(record);
            first_record = false;
            (!is_title).then(|| parse_record(record, line, format))
        })
}

pub(super) fn read_path(path: &Path, format: Format) -> Result<Vec<CatalogLine>, CatalogError> {
    File::open(path)
        .map_err(CatalogError::Io)
        .and_then(|file| read(BufReader::new(file), format))
        .map_err(|source| CatalogError::File {
            path: path.to_owned(),
            source: Box::new(source),
        })
}

pub(super) fn read_jpl_directory(reader: impl BufRead) -> Result<Vec<CatalogEntry>, CatalogError> {
    let mut entries = Vec::new();
    for (index, result) in reader.lines().enumerate() {
        let line = index + 1;
        let record = result.map_err(|source| CatalogError::Read { line, source })?;
        if record.trim().is_empty() {
            continue;
        }
        let tag: u32 = parse_field(&record, 0..6, line, "TAG")?;
        let name = record
            .get(7..20)
            .ok_or_else(|| invalid_field(line, "NAME", &record))?
            .trim()
            .to_owned();
        let line_count: usize = parse_field(&record, 20..26, line, "NLINE")?;
        let mut samples = Vec::with_capacity(JPL_TEMPERATURES_K.len());
        for (col, &temp_k) in JPL_TEMPERATURES_K.iter().enumerate() {
            let start = 26 + 7 * col;
            let qlog = parse_float(&record, start..start + 7, line, "QLOG")?;
            samples.push((temp_k, 10.0_f64.powf(qlog)));
        }
        entries.push(CatalogEntry {
            tag,
            name,
            line_count,
            partition_function: PartitionFunction::new(samples)?,
        });
    }
    Ok(entries)
}

pub(super) fn read_jpl_directory_path(path: &Path) -> Result<Vec<CatalogEntry>, CatalogError> {
    File::open(path)
        .map_err(CatalogError::Io)
        .and_then(|file| read_jpl_directory(BufReader::new(file)))
        .map_err(|source| CatalogError::File {
            path: path.to_owned(),
            source: Box::new(source),
        })
}

pub(super) fn read_cdms_partition_functions(
    reader: impl BufRead,
) -> Result<Vec<CatalogEntry>, CatalogError> {
    let mut entries = Vec::new();
    for (index, result) in reader.lines().enumerate() {
        let line = index + 1;
        let record = result.map_err(|source| CatalogError::Read { line, source })?;
        let trimmed = record.trim();
        if trimmed.is_empty() || trimmed.starts_with('<') {
            continue;
        }
        let tokens: Vec<&str> = trimmed.split_whitespace().collect();
        let Some(first) = tokens.first() else {
            continue;
        };
        if !(1..=6).contains(&first.len()) || !first.bytes().all(|byte| byte.is_ascii_digit()) {
            continue;
        }
        if tokens.len() < CDMS_TEMPERATURES_K.len() + 3 {
            return Err(invalid_field(line, "QLOG", trimmed));
        }

        let tag: u32 = first
            .parse()
            .map_err(|_| invalid_field(line, "TAG", first))?;
        let q_start = tokens.len() - CDMS_TEMPERATURES_K.len();
        let line_count: usize = tokens[q_start - 1]
            .parse()
            .map_err(|_| invalid_field(line, "NLINE", tokens[q_start - 1]))?;
        let name = tokens[1..q_start - 1].join(" ");

        let mut samples = Vec::with_capacity(CDMS_TEMPERATURES_K.len());
        for (&temp_k, &token) in CDMS_TEMPERATURES_K.iter().zip(&tokens[q_start..]) {
            if token == "---" {
                continue;
            }
            let qlog: f64 = token
                .parse()
                .map_err(|_| invalid_field(line, "QLOG", token))?;
            if !qlog.is_finite() {
                return Err(invalid_field(line, "QLOG", token));
            }
            samples.push((temp_k, 10.0_f64.powf(qlog)));
        }
        entries.push(CatalogEntry {
            tag,
            name,
            line_count,
            partition_function: PartitionFunction::new(samples)?,
        });
    }
    Ok(entries)
}

pub(super) fn read_cdms_partition_functions_path(
    path: &Path,
) -> Result<Vec<CatalogEntry>, CatalogError> {
    File::open(path)
        .map_err(CatalogError::Io)
        .and_then(|file| read_cdms_partition_functions(BufReader::new(file)))
        .map_err(|source| CatalogError::File {
            path: path.to_owned(),
            source: Box::new(source),
        })
}

fn is_jpl_title(record: &str) -> bool {
    let Some(rest) = record.strip_prefix("             ") else {
        return false;
    };
    let Some((tag, name)) = rest.trim_start().split_once(char::is_whitespace) else {
        return false;
    };
    (4..=6).contains(&tag.len())
        && tag.bytes().all(|byte| byte.is_ascii_digit())
        && name
            .trim_start()
            .starts_with(|c: char| c.is_ascii_alphabetic())
}

fn parse_record(record: &str, line: usize, format: Format) -> Result<CatalogLine, CatalogError> {
    if !record
        .bytes()
        .all(|byte| byte == b' ' || byte.is_ascii_graphic())
    {
        return Err(invalid_field(line, "record", record));
    }

    let frequency = parse_float(record, 0..13, line, "FREQ")?;
    let frequency_uncertainty = parse_float(record, 13..21, line, "ERR")?;
    let lgint = parse_float(record, 21..29, line, "LGINT")?;
    let degrees_of_freedom = parse_field(record, 29..31, line, "DR")?;
    let lower_energy = Energy::from_wavenumber_cm_inv(parse_float(record, 31..41, line, "ELO")?);
    let upper_degeneracy = parse_degeneracy(record.get(41..44).unwrap_or_default().trim(), line)?;
    let signed_tag = parse_field(record, 44..51, line, "TAG")?;
    let quantum_number_format = parse_field(record, 51..55, line, "QNFMT")?;
    let quantum_numbers = &record[55..];

    let frequency_unit = match format {
        Format::Cdms(unit) => unit,
        Format::Jpl => {
            // Standard JPL records have six two-character slots per state.
            if quantum_numbers
                .get(24..)
                .is_some_and(|tail| !tail.trim().is_empty())
            {
                return Err(invalid_field(line, "quantum numbers", quantum_numbers));
            }
            FrequencyUnit::Megahertz
        }
    };

    Ok(CatalogLine {
        frequency,
        frequency_uncertainty,
        frequency_unit,
        lgint,
        degrees_of_freedom,
        lower_energy,
        upper_degeneracy,
        signed_tag,
        quantum_number_format,
        quantum_numbers: quantum_numbers.to_owned(),
    })
}

fn parse_field<T: FromStr>(
    record: &str,
    columns: Range<usize>,
    line: usize,
    field: &'static str,
) -> Result<T, CatalogError> {
    let value = record.get(columns).unwrap_or_default().trim();
    value.parse().map_err(|_| invalid_field(line, field, value))
}

fn parse_float(
    record: &str,
    columns: Range<usize>,
    line: usize,
    field: &'static str,
) -> Result<f64, CatalogError> {
    let value: f64 = parse_field(record, columns.clone(), line, field)?;
    if !value.is_finite() {
        return Err(invalid_field(line, field, record[columns].trim()));
    }
    Ok(value)
}

fn parse_degeneracy(value: &str, line: usize) -> Result<Option<u16>, CatalogError> {
    match value.as_bytes() {
        b"***" | [b'*', b'0'..=b'9', b'0'..=b'9'] => Ok(None),
        [letter @ b'A'..=b'Z', tens @ b'0'..=b'9', ones @ b'0'..=b'9'] => {
            let hundreds = u16::from(letter - b'A') + 10;
            Ok(Some(
                100 * hundreds + 10 * u16::from(tens - b'0') + u16::from(ones - b'0'),
            ))
        }
        _ => value
            .parse()
            .map(Some)
            .map_err(|_| invalid_field(line, "GUP", value)),
    }
}

fn invalid_field(line: usize, field: &'static str, value: &str) -> CatalogError {
    CatalogError::Field {
        line,
        field,
        value: value.to_owned(),
    }
}

#[cfg(test)]
mod tests {
    use crate::database::cdms;
    use crate::database::jpl;

    use super::{CatalogError, FrequencyUnit};

    // First record of Scorpia's NO_v0.cat.
    const CDMS_NO: &str = concat!(
        "       0.6120  0.0010-16.4162 2  124.9127  4 -30517 234",
        " 1 1 2 2     1-1 2 2     ",
    );

    // Title and first record of Scorpia's H2O_v_jpl.dat.
    const JPL_TITLE: &str = "              18005  H2O v2,2v2,v ";
    const JPL_WATER: &str = concat!(
        "  207335.1934  0.7176-13.9305 3 5169.0392 21  180051404",
        "10 3 8 4    10 3 7 3     ",
    );

    #[test]
    fn reads_cdms_fields_without_splitting_adjacent_values() {
        let lines = cdms::read(CDMS_NO.as_bytes(), FrequencyUnit::Megahertz).unwrap();
        let record = &lines[0];
        assert_eq!(record.frequency_mhz(), 0.6120);
        assert_eq!(record.frequency_uncertainty, 0.0010);
        assert_eq!(record.lgint, -16.4162);
        assert_eq!(record.degrees_of_freedom, 2);
        assert_eq!(record.lower_energy.as_wavenumber_cm_inv(), 124.9127);
        assert_eq!(record.upper_degeneracy, Some(4));
        assert_eq!(record.signed_tag, -30_517);
        assert_eq!(record.species_tag(), 30_517);
        assert_eq!(record.quantum_number_format, 234);
        assert_eq!(record.quantum_numbers, " 1 1 2 2     1-1 2 2     ");
    }

    #[test]
    fn reads_jpl_title_and_trimmed_card_with_crlf() {
        let catalog = format!("\r\n{JPL_TITLE}\r\n{}\r\n", JPL_WATER.trim_end());
        let lines = jpl::read(catalog.as_bytes()).unwrap();
        assert_eq!(lines.len(), 1);
        let record = &lines[0];
        assert_eq!(record.frequency_unit, FrequencyUnit::Megahertz);
        assert_eq!(record.frequency_mhz(), 207_335.193_4);
        assert_eq!(record.upper_degeneracy, Some(21));
        assert_eq!(record.species_tag(), 18_005);
        assert_eq!(record.quantum_number_format, 1404);
        assert_eq!(record.quantum_numbers, "10 3 8 4    10 3 7 3");
    }

    #[test]
    fn preserves_extended_cdms_quantum_numbers_in_wavenumber_files() {
        // Synthetic extension with seven slots per state, including encoded numbers.
        let quanta = concat!("A0 1**-1 2 3 4", "z9   0 2 3 4 5");
        let row = format!("       1.0000  0.0002 -5.0000 3    3.0000A00 -285281407{quanta}");
        let lines = cdms::read(row.as_bytes(), FrequencyUnit::WavenumberCmInv).unwrap();
        let record = &lines[0];
        assert_eq!(record.frequency, 1.0);
        assert_eq!(record.frequency_uncertainty, 0.0002);
        assert_eq!(record.frequency_unit, FrequencyUnit::WavenumberCmInv);
        assert!((record.frequency_mhz() - 29_979.245_8).abs() < 1e-9);
        assert_eq!(record.upper_degeneracy, Some(1_000));
        assert_eq!(record.quantum_numbers, quanta);

        let overflow = row.replace("A00", "***");
        let lines = cdms::read(overflow.as_bytes(), FrequencyUnit::WavenumberCmInv).unwrap();
        assert_eq!(lines[0].upper_degeneracy, None);
    }

    #[test]
    fn treats_jpl_asterisk_digit_degeneracy_overflow_as_none() {
        // Lines 460 and 468 of JPL c084001.cat (CH2Cl2): Z91 = 3591, *33 overflows >= 3600.
        let catalog = concat!(
            "    5640.6101  0.0142 -9.5511 3  837.7610Z91  840012305831073 385  84 976 386   \n",
            "    5640.7495  0.0142 -9.5459 3  837.7613*33  840012305831073 386  84 976 387   \n",
        );
        let lines = jpl::read(catalog.as_bytes()).unwrap();
        assert_eq!(lines.len(), 2);
        assert_eq!(lines[0].upper_degeneracy, Some(3_591));
        assert_eq!(lines[1].upper_degeneracy, None);
        assert_eq!(lines[1].species_tag(), 84_001);

        let invalid = catalog.replace("*33", "*ab");
        let error = jpl::read(invalid.as_bytes()).unwrap_err();
        assert!(matches!(
            error,
            CatalogError::Field {
                line: 2,
                field: "GUP",
                ..
            }
        ));
    }

    #[test]
    fn reads_published_cdms_h2nc_028528_seven_quantum_number_records() {
        // Verbatim rows 1, 6, and 300 from published CDMS c028528.cat (H2NC, QNFMT=2357).
        let catalog = concat!(
            "   72188.3280  0.0100 -4.4969 3    0.0091  6 -285282357 1 0 1 2 2 1 3 0 0 0 1 1 1 2\r\n",
            "   72198.2110  0.0039 -5.0637 3    0.0004  2  285282357 1 0 1 2 2 1 1 0 0 0 1 2 1 2\r\n",
            "  518594.8061  0.6160 -2.1390 3   62.0614 14  285282357 7 1 6 7 7 0 7 6 1 5 6 6 0 6\r\n",
        );
        let lines = cdms::read(catalog.as_bytes(), FrequencyUnit::Megahertz).unwrap();
        assert_eq!(lines.len(), 3);

        assert!((lines[0].frequency - 72_188.328_0).abs() < 1e-12);
        assert!((lines[0].frequency_uncertainty - 0.0100).abs() < 1e-12);
        assert!((lines[0].lgint - (-4.4969)).abs() < 1e-12);
        assert_eq!(lines[0].degrees_of_freedom, 3);
        assert!((lines[0].lower_energy.as_wavenumber_cm_inv() - 0.0091).abs() < 1e-12);
        assert_eq!(lines[0].upper_degeneracy, Some(6));
        assert_eq!(lines[0].signed_tag, -28_528);
        assert_eq!(lines[0].species_tag(), 28_528);
        assert_eq!(lines[0].quantum_number_format, 2357);
        assert_eq!(lines[0].quantum_numbers, " 1 0 1 2 2 1 3 0 0 0 1 1 1 2");

        assert!((lines[1].frequency - 72_198.211_0).abs() < 1e-12);
        assert_eq!(lines[1].signed_tag, 28_528);
        assert_eq!(lines[1].upper_degeneracy, Some(2));
        assert_eq!(lines[1].quantum_numbers, " 1 0 1 2 2 1 1 0 0 0 1 2 1 2");

        assert!((lines[2].frequency - 518_594.806_1).abs() < 1e-12);
        assert_eq!(lines[2].upper_degeneracy, Some(14));
        assert_eq!(lines[2].quantum_numbers, " 7 1 6 7 7 0 7 6 1 5 6 6 0 6");
    }

    #[test]
    fn reports_fields_on_their_original_line_numbers() {
        let catalog = format!("{JPL_TITLE}\n\n{JPL_WATER}\n{}", &JPL_WATER[..50]);
        let error = jpl::read(catalog.as_bytes()).unwrap_err();
        assert!(matches!(
            error,
            CatalogError::Field {
                line: 4,
                field: "TAG",
                ..
            }
        ));

        let catalog = format!("{CDMS_NO}\n{}", CDMS_NO.replacen("0.6120", "   NaN", 1));
        let error = cdms::read(catalog.as_bytes(), FrequencyUnit::Megahertz).unwrap_err();
        assert!(matches!(
            error,
            CatalogError::Field {
                line: 2,
                field: "FREQ",
                ..
            }
        ));
    }

    #[test]
    fn cdms_audit_preserves_valid_rows_on_either_side_of_rejected_rows() {
        let mut catalog = format!("{CDMS_NO}\nshort row\n").into_bytes();
        catalog.extend_from_slice(b"\xff\n");
        catalog.extend_from_slice(CDMS_NO.as_bytes());

        let report = cdms::read_report(catalog.as_slice(), FrequencyUnit::Megahertz).unwrap();
        assert_eq!(report.lines.len(), 2);
        assert_eq!(report.lines[0], report.lines[1]);
        assert!(matches!(
            report.rejected.as_slice(),
            [
                CatalogError::Field {
                    line: 2,
                    field: "FREQ",
                    ..
                },
                CatalogError::Field {
                    line: 3,
                    field: "record",
                    ..
                }
            ]
        ));
        assert!(cdms::read(catalog.as_slice(), FrequencyUnit::Megahertz).is_err());
    }

    #[test]
    fn reads_jpl_directory_and_cdms_partition_functions() {
        let jpl_dir = concat!(
            " 28001 CO               91 2.0369 1.9123 1.7370 1.4386 1.1429 0.8526 0.5733 4*\n",
            " 29001 C-13-O           60 2.0564 1.9318 1.7565 1.4579 1.1620 0.8712 0.5909 3*\n",
        );
        let jpl_entries = jpl::read_directory(jpl_dir.as_bytes()).unwrap();
        assert_eq!(jpl_entries.len(), 2);
        assert_eq!(jpl_entries[0].tag, 28_001);
        assert_eq!(jpl_entries[0].name, "CO");
        assert_eq!(jpl_entries[0].line_count, 91);
        assert_eq!(
            jpl_entries[0].partition_function.temperature_range(),
            (9.375, 300.0)
        );
        let q300 = jpl_entries[0].partition_function.eval(300.0).unwrap();
        assert!((q300 - 10.0_f64.powf(2.0369)).abs() < 1e-12);
        assert!(jpl_entries[0].partition_function.eval(500.0).is_err());

        let cdms_html = concat!(
            "<html><body><pre>\n",
            "tag    molecule                  #lines   lg(Q(1000)) ...\n",
            "028503 CO, v=0                     91     ---      2.2587   2.0369   1.9123   1.7370   1.4386   1.1429   0.8526   0.5733   0.3358   0.1476\n",
            "</pre></body></html>\n",
        );
        let cdms_entries = cdms::read_partition_functions(cdms_html.as_bytes()).unwrap();
        assert_eq!(cdms_entries.len(), 1);
        assert_eq!(cdms_entries[0].tag, 28_503);
        assert_eq!(cdms_entries[0].name, "CO, v=0");
        assert_eq!(cdms_entries[0].line_count, 91);
        assert_eq!(
            cdms_entries[0].partition_function.temperature_range(),
            (2.725, 500.0)
        );
        assert_eq!(cdms_entries[0].partition_function.samples().len(), 10);
        let q2725 = cdms_entries[0].partition_function.eval(2.725).unwrap();
        assert!((q2725 - 10.0_f64.powf(0.1476)).abs() < 1e-12);
    }
}
