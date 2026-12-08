//! Reader for the [traditional HITRAN 160-column format](https://hitran.org/docs/definitions-and-units/).

use std::fs::File;
use std::io;
use std::io::BufRead;
use std::io::BufReader;
use std::ops::Range;
use std::path::{Path, PathBuf};

use thiserror::Error;

use super::PartitionError;
use super::{Energy, PartitionFunction};

/// One transition in a HITRAN line-by-line catalog, in HITRAN's native units.
#[derive(Debug, Clone, PartialEq)]
pub struct Transition {
    pub molecule_id: u8,
    /// Isotopologue number within this molecule (`0`, `A`, and `B` encode 10, 11, and 12).
    pub isotopologue_id: u8,
    /// Vacuum wavenumber in $\mathrm{cm}^{-1}$.
    pub wavenumber_cm_inv: f64,
    /// Integrated line strength at $296\ \mathrm{K}$ in
    /// $\mathrm{cm}^{-1} / (\mathrm{molecule}\ \mathrm{cm}^{-2})$, with HITRAN's
    /// terrestrial isotopic abundance weighting.
    pub line_strength: f64,
    /// Einstein $A$ coefficient in $\mathrm{s}^{-1}$.
    pub einstein_a: f64,
    /// Air-broadened Lorentzian half-width at $296\ \mathrm{K}$ in $\mathrm{cm}^{-1}\ \mathrm{atm}^{-1}$.
    pub gamma_air: f64,
    /// Self-broadened Lorentzian half-width at $296\ \mathrm{K}$ in $\mathrm{cm}^{-1}\ \mathrm{atm}^{-1}$.
    pub gamma_self: f64,
    pub lower_energy: Energy,
    /// Temperature exponent for air broadening.
    pub n_air: f64,
    /// Air pressure shift at $296\ \mathrm{K}$ in $\mathrm{cm}^{-1}\ \mathrm{atm}^{-1}$.
    pub delta_air: f64,
    /// Global upper-state quantum labels, including catalog padding.
    pub global_upper: String,
    /// Global lower-state quantum labels, including catalog padding.
    pub global_lower: String,
    /// Local upper-state quantum labels, including catalog padding.
    pub local_upper: String,
    /// Local lower-state quantum labels, including catalog padding.
    pub local_lower: String,
    /// Six one-column uncertainty indices, stored verbatim.
    pub uncertainty_indices: String,
    /// Six two-column reference indices, stored verbatim.
    pub reference_indices: String,
    pub line_mixing_flag: char,
    pub upper_weight: f64,
    pub lower_weight: f64,
}

/// Errors returned by the HITRAN reader.
#[derive(Debug, Error)]
pub enum HitranError {
    #[error(transparent)]
    Io(#[from] io::Error),
    #[error("could not read line {line}: {source}")]
    Read { line: usize, source: io::Error },
    #[error("line {line}: expected a 160-column ASCII HITRAN record")]
    Record { line: usize },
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

/// Iterate over transitions in file order without loading the full line list.
/// Empty lines are skipped. Record errors include the original line number.
pub fn transitions(reader: impl BufRead) -> impl Iterator<Item = Result<Transition, HitranError>> {
    reader.lines().enumerate().filter_map(|(index, result)| {
        let line = index + 1;
        let record = match result {
            Ok(record) => record,
            Err(source) => return Some(Err(HitranError::Read { line, source })),
        };
        (!record.trim().is_empty()).then(|| parse_record(&record, line))
    })
}

/// Read a HITRAN catalog in file order.
///
/// # Errors
/// Returns an error on an I/O failure or a malformed record.
pub fn read(reader: impl BufRead) -> Result<Vec<Transition>, HitranError> {
    transitions(reader).collect()
}

/// Read a HITRAN catalog from a local `.par` or HAPI `.data` file.
///
/// # Errors
/// Returns an error if the file cannot be opened or read, or a record is malformed.
pub fn read_path(path: impl AsRef<Path>) -> Result<Vec<Transition>, HitranError> {
    let path = path.as_ref();
    File::open(path)
        .map_err(HitranError::Io)
        .and_then(|file| read(BufReader::new(file)))
        .map_err(|source| HitranError::File {
            path: path.to_owned(),
            source: Box::new(source),
        })
}

/// Read a HITRAN/TIPS two-column partition-function table (`T` in $\mathrm{K}$ and linear $Q(T)$).
///
/// # Errors
/// Returns an error on an I/O failure, a malformed row, or an invalid temperature/value table.
pub fn read_partition_function(reader: impl BufRead) -> Result<PartitionFunction, HitranError> {
    let mut samples = Vec::new();
    for (index, result) in reader.lines().enumerate() {
        let line = index + 1;
        let record = result.map_err(|source| HitranError::Read { line, source })?;
        let trimmed = record.trim();
        if trimmed.is_empty() {
            continue;
        }
        let mut fields = trimmed.split_whitespace();
        let (Some(temp_str), Some(q_str), None) = (fields.next(), fields.next(), fields.next())
        else {
            return Err(HitranError::Field {
                line,
                field: "record",
                value: trimmed.to_owned(),
            });
        };
        let temperature_k: f64 = temp_str.parse().map_err(|_| HitranError::Field {
            line,
            field: "T",
            value: temp_str.to_owned(),
        })?;
        let q: f64 = q_str.parse().map_err(|_| HitranError::Field {
            line,
            field: "Q",
            value: q_str.to_owned(),
        })?;
        samples.push((temperature_k, q));
    }
    Ok(PartitionFunction::new(samples)?)
}

/// Read a HITRAN/TIPS partition-function table (`q<id>.txt`) from a local file.
///
/// # Errors
/// Returns an error if the file cannot be opened or read, or if the table is malformed.
pub fn read_partition_function_path(
    path: impl AsRef<Path>,
) -> Result<PartitionFunction, HitranError> {
    let path = path.as_ref();
    File::open(path)
        .map_err(HitranError::Io)
        .and_then(|file| read_partition_function(BufReader::new(file)))
        .map_err(|source| HitranError::File {
            path: path.to_owned(),
            source: Box::new(source),
        })
}

fn parse_record(record: &str, line: usize) -> Result<Transition, HitranError> {
    if record.len() != 160
        || !record
            .bytes()
            .all(|byte| byte == b' ' || byte.is_ascii_graphic())
    {
        return Err(HitranError::Record { line });
    }
    let invalid_field = |field, value: &str| HitranError::Field {
        line,
        field,
        value: value.to_owned(),
    };
    let number = |columns: Range<usize>, field| {
        let value = record[columns].trim();
        value
            .parse::<f64>()
            .ok()
            .filter(|value| value.is_finite())
            .ok_or_else(|| invalid_field(field, value))
    };
    let molecule = record[..2].trim();
    let molecule_id = molecule
        .parse::<u8>()
        .ok()
        .filter(|id| *id > 0)
        .ok_or_else(|| invalid_field("molecule_id", molecule))?;
    let isotopologue_id = match record.as_bytes()[2] {
        digit @ b'1'..=b'9' => digit - b'0',
        b'0' => 10,
        letter @ b'A'..=b'Z' => 11 + letter - b'A',
        _ => return Err(invalid_field("isotopologue_id", &record[2..3])),
    };

    Ok(Transition {
        molecule_id,
        isotopologue_id,
        wavenumber_cm_inv: number(3..15, "wavenumber")?,
        line_strength: number(15..25, "line_strength")?,
        einstein_a: number(25..35, "einstein_a")?,
        gamma_air: number(35..40, "gamma_air")?,
        gamma_self: number(40..45, "gamma_self")?,
        lower_energy: Energy::from_wavenumber_cm_inv(number(45..55, "lower_energy")?),
        n_air: number(55..59, "n_air")?,
        delta_air: number(59..67, "delta_air")?,
        global_upper: record[67..82].to_owned(),
        global_lower: record[82..97].to_owned(),
        local_upper: record[97..112].to_owned(),
        local_lower: record[112..127].to_owned(),
        uncertainty_indices: record[127..133].to_owned(),
        reference_indices: record[133..145].to_owned(),
        line_mixing_flag: char::from(record.as_bytes()[145]),
        upper_weight: number(146..153, "upper_weight")?,
        lower_weight: number(153..160, "lower_weight")?,
    })
}

#[cfg(test)]
mod tests {
    use super::HitranError;
    use super::{read, read_partition_function, transitions};

    // First water line in Astroquery's HITRAN test data.
    const WATER: &str = concat!(
        " 11    0.072059 2.043E-30 5.088E-12.09190.391 1922.82910.760.003700",
        "          0 1 0          0 1 0  4  2  2        5  1  5      ",
        "5545533321287120 7     9.0   11.0",
    );

    #[test]
    fn reads_all_fields_from_a_published_record() {
        let lines = read(WATER.as_bytes()).unwrap();
        let line = &lines[0];
        assert_eq!((line.molecule_id, line.isotopologue_id), (1, 1));
        assert_eq!(
            (line.wavenumber_cm_inv, line.line_strength, line.einstein_a),
            (0.072_059, 2.043e-30, 5.088e-12)
        );
        assert_eq!(
            (line.gamma_air, line.gamma_self, line.n_air, line.delta_air),
            (0.0919, 0.391, 0.76, 0.003_700)
        );
        assert_eq!(line.lower_energy.as_wavenumber_cm_inv(), 1922.8291);
        assert_eq!(
            (&*line.global_upper, &*line.global_lower),
            ("          0 1 0", "          0 1 0")
        );
        assert_eq!(
            (&*line.local_upper, &*line.local_lower),
            ("  4  2  2      ", "  5  1  5      ")
        );
        assert_eq!(
            (&*line.uncertainty_indices, &*line.reference_indices),
            ("554553", "3321287120 7")
        );
        assert_eq!(
            (line.line_mixing_flag, line.upper_weight, line.lower_weight),
            (' ', 9.0, 11.0)
        );
    }

    #[test]
    fn decodes_extended_isotopologues_and_reports_bad_rows() {
        let co2 = format!(
            "\r\n 20{}\r\n 2A{}\r\n 2B{}\r\nshort\r\n",
            &WATER[3..],
            &WATER[3..],
            &WATER[3..]
        );
        let mut lines = transitions(co2.as_bytes());
        for id in 10..=12 {
            let line = lines.next().unwrap().unwrap();
            assert_eq!((line.molecule_id, line.isotopologue_id), (2, id));
        }
        assert!(matches!(
            lines.next(),
            Some(Err(HitranError::Record { line: 5 }))
        ));
        assert!(lines.next().is_none());

        let invalid = WATER.replacen("0.072059", "     NaN", 1);
        assert!(matches!(
            read(invalid.as_bytes()),
            Err(HitranError::Field {
                line: 1,
                field: "wavenumber",
                ..
            })
        ));
    }

    #[test]
    fn reads_tips_partition_function_table() {
        // Excerpt from published HITRAN q1.txt (H2^16O).
        let tips = concat!(
            "   1                       1.00000\n",
            "   5                       1.00968\n",
            "  10                       1.32837\n",
        );
        let q = read_partition_function(tips.as_bytes()).unwrap();
        assert_eq!(q.temperature_range(), (1.0, 10.0));
        assert_eq!(q.eval(5.0).unwrap(), 1.00968);
        assert!(q.eval(7.5).unwrap() > 1.00968 && q.eval(7.5).unwrap() < 1.32837);
        assert!(q.eval(11.0).is_err());

        let bad = "1 1.0\nbad 2.0\n";
        assert!(matches!(
            read_partition_function(bad.as_bytes()),
            Err(HitranError::Field {
                line: 2,
                field: "T",
                ..
            })
        ));
    }
}
