//! Readers and writers for the Leiden Atomic and Molecular Database (LAMDA)

use std::collections::HashMap;
use std::fs::File;
use std::io;
use std::io::BufRead;
use std::io::BufReader;
use std::num::{ParseFloatError, ParseIntError};
use std::path::Path;

use planetes_ext::io::skip_line;
use thiserror::Error;

use crate::database::{Energy, Level};

/// Errors returned when reading a LAMDA file.
#[derive(Debug, Error)]
pub enum LamdaError {
    #[error("IO error: {0}")]
    Io(#[from] io::Error),

    #[error("Parse error: {0}")]
    ParseError(String),

    #[error("Integer parse error: {0}")]
    ParseInt(#[from] ParseIntError),

    #[error("Float parse error: {0}")]
    ParseFloat(#[from] ParseFloatError),

    #[error("no level with label {0:?}")]
    LevelNotFound(String),

    #[error("level label {0:?} is not unique")]
    AmbiguousLevel(String),

    #[error("no radiative transition connecting levels {upper:?} and {lower:?}")]
    TransitionNotFound { upper: String, lower: String },
}

/// Catalogue identifiers and quantum numbers for one LAMDA level.
#[derive(Debug, Clone)]
pub struct LevelMetadata {
    /// ID of the level
    pub id: usize,
    /// Total angular momentum quantum number of the level.
    pub j: usize,
    /// Quantum numbers of the level as written in the file, without quotes.
    pub label: String,
}

#[derive(Debug, Clone)]
pub struct RadTransition {
    /// ID of the transition
    pub id: usize,
    /// Upper level ID
    pub up: usize,
    /// Lower level ID
    pub low: usize,
    /// Einstein $A$ coefficient in $\mathrm{s}^{-1}$.
    pub einst_a: f64,
    /// Rest frequency in $\mathrm{GHz}$, derived from the level-energy difference if omitted.
    pub freq: f64,
    /// Whether the file supplied the frequency explicitly.
    pub frequency_is_tabulated: bool,
    /// Upper-level energy in $\mathrm{K}$, taken from the levels table if omitted.
    pub energy: f64,
}

/// One collisional de-excitation transition for a single collision partner.
///
/// Downward rate coefficients in [`Self::rates`] (in $\mathrm{cm}^{3}\,\mathrm{s}^{-1}$)
/// align element-for-element with [`CollSet::temps`].
#[derive(Debug, Clone)]
pub struct CollTransition {
    pub partner: String,
    pub id: usize,
    pub up: usize,
    pub low: usize,
    pub rates: Vec<f64>,
}

/// Tabulated collisional rate coefficients for one collision partner.
#[derive(Debug, Clone)]
pub struct CollSet {
    /// Tabulated kinetic temperatures in $\mathrm{K}$.
    pub temps: Vec<f64>,
    pub coll_transitions: Vec<CollTransition>,
}

/// Parsed molecular data from a LAMDA datafile.
#[derive(Debug, Default, Clone)]
pub struct LamdaData {
    pub name: String,
    pub weight: f64,
    levels: Vec<Level>,
    level_metadata: Vec<LevelMetadata>,
    pub radset: Vec<RadTransition>,
    pub collsets: HashMap<String, CollSet>,
}

impl LamdaData {
    /// Physical levels in file order.
    #[must_use]
    pub fn levels(&self) -> &[Level] {
        &self.levels
    }

    /// Catalogue metadata in the same order as [`Self::levels`].
    #[must_use]
    pub fn level_metadata(&self) -> &[LevelMetadata] {
        &self.level_metadata
    }

    /// Maps a 1-based LAMDA level identifier (`id`) to its 0-based index in
    /// [`Self::levels`] and [`Self::level_metadata`], or `None` if out of range.
    #[must_use]
    pub fn level_index(&self, id: usize) -> Option<usize> {
        id.checked_sub(1).filter(|&idx| idx < self.levels.len())
    }

    /// Resolves a level quantum-number label (whitespace-normalized) to its unique
    /// 1-based LAMDA level identifier (`id`).
    ///
    /// # Errors
    /// Returns [`LamdaError::LevelNotFound`] if no level matches or
    /// [`LamdaError::AmbiguousLevel`] if more than one level carries the same label.
    pub fn find_level_by_label(&self, label: &str) -> Result<usize, LamdaError> {
        let normalized = normalize_label(label);
        let mut matches = self
            .level_metadata
            .iter()
            .filter(|meta| meta.label == normalized);
        match (matches.next(), matches.next()) {
            (Some(meta), None) => Ok(meta.id),
            (Some(_), Some(_)) => Err(LamdaError::AmbiguousLevel(normalized)),
            (None, _) => Err(LamdaError::LevelNotFound(normalized)),
        }
    }

    /// Finds the 0-based index in [`Self::radset`] of the radiative transition connecting
    /// the levels named `upper_label` and `lower_label` (matching either ordering of
    /// `(up, low)` after whitespace normalization).
    ///
    /// # Errors
    /// Returns [`LamdaError::LevelNotFound`] or [`LamdaError::AmbiguousLevel`] if either
    /// level label cannot be resolved uniquely, or [`LamdaError::TransitionNotFound`] if
    /// no radiative transition links the two levels.
    pub fn find_transition_by_labels(
        &self,
        upper_label: &str,
        lower_label: &str,
    ) -> Result<usize, LamdaError> {
        let ia = self.find_level_by_label(upper_label)?;
        let ib = self.find_level_by_label(lower_label)?;
        self.radset
            .iter()
            .position(|r| (r.up, r.low) == (ia, ib) || (r.up, r.low) == (ib, ia))
            .ok_or_else(|| LamdaError::TransitionNotFound {
                upper: normalize_label(upper_label),
                lower: normalize_label(lower_label),
            })
    }

    /// Evaluates the direct level-sum partition function at `temperature_k` (in $\mathrm{K}$):
    ///
    /// $$Q(T) = \sum_i g_i \exp\!\left(-\frac{E_i}{k_{\mathrm{B}} T}\right)$$
    ///
    /// summed over all tabulated levels in [`Self::levels`].
    #[must_use]
    #[expect(clippy::doc_markdown, reason = "LaTeX math in doc comment")]
    pub fn partition_function(&self, temperature_k: f64) -> f64 {
        self.levels
            .iter()
            .map(|level| level.weight * (-level.energy.as_kelvin() / temperature_k).exp())
            .sum()
    }

    /// Parse a LAMDA database from a [`BufRead`] reader.
    ///
    /// # Errors
    /// Returns an error if the reader fails to read a line, or if the data is malformed.
    #[allow(clippy::too_many_lines)]
    pub fn from_reader<R: BufRead>(mut reader: R) -> Result<Self, LamdaError> {
        let mut buf = String::new();

        // Molecule name
        skip_line(&mut reader, &mut buf)?;
        buf.clear();
        if reader.read_line(&mut buf)? == 0 {
            return Err(LamdaError::ParseError("Missing molecule name".into()));
        }
        let molecule_name = buf.trim().to_string();

        // Molecular weight
        skip_line(&mut reader, &mut buf)?;
        buf.clear();
        if reader.read_line(&mut buf)? == 0 {
            return Err(LamdaError::ParseError("Missing molecule weight".into()));
        }
        let molecule_weight: f64 = buf.trim().parse()?;

        // Number of energy levels
        buf.clear();
        reader.read_line(&mut buf)?;
        buf.clear();
        if reader.read_line(&mut buf)? == 0 {
            return Err(LamdaError::ParseError("Missing level count".into()));
        }
        let level_count: usize = buf.trim().parse()?;

        let mut levels = Vec::with_capacity(level_count);
        let mut level_metadata = Vec::with_capacity(level_count);

        // Energy levels
        skip_line(&mut reader, &mut buf)?;
        for _ in 0..level_count {
            buf.clear();
            if reader.read_line(&mut buf)? == 0 {
                return Err(LamdaError::ParseError(
                    "Unexpected EOF in levels section".into(),
                ));
            }

            let mut fields = buf.split_whitespace();
            let id: usize = fields
                .next()
                .ok_or_else(|| LamdaError::ParseError("Missing level ID".into()))?
                .parse()?;
            let expected_id = levels.len() + 1;
            if id != expected_id {
                return Err(LamdaError::ParseError(format!(
                    "expected level ID {expected_id}, found {id}"
                )));
            }
            let energy: f64 = fields
                .next()
                .ok_or_else(|| LamdaError::ParseError("Missing level energy".into()))?
                .parse()?;
            let weight: f64 = fields
                .next()
                .ok_or_else(|| LamdaError::ParseError("Missing level weight".into()))?
                .parse()?;
            let rest: Vec<&str> = fields.take_while(|s| !s.starts_with('!')).collect();
            let j = rest.first().map_or(0, |s| s.parse().unwrap_or(0));
            let label = rest
                .join(" ")
                .replace(['\'', '"'], " ")
                .split_whitespace()
                .collect::<Vec<_>>()
                .join(" ");

            levels.push(Level {
                energy: Energy::from_wavenumber_cm_inv(energy),
                weight,
            });
            level_metadata.push(LevelMetadata { id, j, label });
        }

        // Number of radiative transitions
        skip_line(&mut reader, &mut buf)?;
        buf.clear();
        if reader.read_line(&mut buf)? == 0 {
            return Err(LamdaError::ParseError(
                "Missing radiative transition count".into(),
            ));
        }
        let rad_transition_count: usize = buf.trim().parse()?;

        let mut radset = Vec::new();

        // Radiative transitions
        skip_line(&mut reader, &mut buf)?;
        for _ in 0..rad_transition_count {
            buf.clear();
            if reader.read_line(&mut buf)? == 0 {
                return Err(LamdaError::ParseError(
                    "Unexpected EOF in radiative transitions section".into(),
                ));
            }

            let line = buf.split_once('!').map_or(buf.as_str(), |(line, _)| line);
            let mut fields = line.split_whitespace();

            let id: usize = fields
                .next()
                .ok_or_else(|| LamdaError::ParseError("Missing radiative transition ID".into()))?
                .parse()?;
            let upper_level: usize = fields
                .next()
                .ok_or_else(|| LamdaError::ParseError("Missing upper level".into()))?
                .parse()?;
            let lower_level: usize = fields
                .next()
                .ok_or_else(|| LamdaError::ParseError("Missing lower level".into()))?
                .parse()?;
            let einst_a: f64 = fields
                .next()
                .ok_or_else(|| LamdaError::ParseError("Missing Einstein A coefficient".into()))?
                .parse()?;
            let tabulated_frequency = fields.next().map(str::parse).transpose()?;
            let tabulated_upper_energy = fields.next().map(str::parse).transpose()?;

            if !(1..=level_count).contains(&upper_level)
                || !(1..=level_count).contains(&lower_level)
            {
                return Err(LamdaError::ParseError(format!(
                    "radiative transition {id} refers to a level outside 1..={level_count}"
                )));
            }

            let upper_energy = levels[upper_level - 1].energy;
            let freq = if let Some(freq) = tabulated_frequency {
                freq
            } else {
                let lower_energy = levels[lower_level - 1].energy;
                let gap = upper_energy.as_wavenumber_cm_inv() - lower_energy.as_wavenumber_cm_inv();
                let freq = gap * (codata::SPEED_OF_LIGHT_IN_VACUUM_CGS * 1e-9);
                if !freq.is_finite() || freq <= 0.0 {
                    return Err(LamdaError::ParseError(format!(
                        "cannot derive a positive frequency for radiative transition {id}"
                    )));
                }
                freq
            };

            radset.push(RadTransition {
                id,
                up: upper_level,
                low: lower_level,
                einst_a,
                freq,
                frequency_is_tabulated: tabulated_frequency.is_some(),
                energy: tabulated_upper_energy.unwrap_or_else(|| upper_energy.as_kelvin()),
            });
        }

        // Number of collisional partners; files with radiative data only end here.
        skip_line(&mut reader, &mut buf)?;
        buf.clear();
        let colli_partner_count: usize = if reader.read_line(&mut buf)? == 0 {
            0
        } else {
            buf.trim().parse()?
        };

        let mut collsets = HashMap::new();

        for _ in 0..colli_partner_count {
            // Partner ID
            skip_line(&mut reader, &mut buf)?; // skip unused line
            buf.clear();
            reader.read_line(&mut buf)?;
            let partner_id = buf
                .split_whitespace()
                .next()
                .ok_or_else(|| LamdaError::ParseError("Missing partner ID".into()))?;

            let partner_name = match partner_id {
                "1" => "H2",
                "2" => "p-H2",
                "3" => "o-H2",
                "4" => "e",
                "5" => "H",
                "6" => "He",
                "7" => "H+",
                _ => {
                    return Err(LamdaError::ParseError(
                        "Invalid partner transition ID".into(),
                    ));
                }
            };

            // Number of collisional transitions
            skip_line(&mut reader, &mut buf)?; // skip unused line
            buf.clear();
            reader.read_line(&mut buf)?;
            let colli_transition_count: usize = buf.trim().parse()?;

            // Number of collisional temperatures
            skip_line(&mut reader, &mut buf)?; // skip unused line
            buf.clear();
            reader.read_line(&mut buf)?;
            let colli_temp_count: usize = buf.trim().parse()?;

            // Collisional temperatures
            skip_line(&mut reader, &mut buf)?; // skip unused line
            buf.clear();
            reader.read_line(&mut buf)?;
            // As many temperatures and rates as declared; any further values are ignored.
            let temps: Vec<f64> = buf
                .split_whitespace()
                .take(colli_temp_count)
                .map(|x| {
                    x.parse::<f64>()
                        .map_err(|e| LamdaError::ParseError(e.to_string()))
                })
                .collect::<Result<_, _>>()?;
            if temps.len() < colli_temp_count {
                return Err(LamdaError::ParseError(format!(
                    "{partner_name}: {} temperatures listed, {colli_temp_count} declared",
                    temps.len()
                )));
            }

            let mut coll_transitions = Vec::with_capacity(colli_transition_count);

            // Collisional transitions
            skip_line(&mut reader, &mut buf)?; // skip unused line
            for _ in 0..colli_transition_count {
                buf.clear();
                reader.read_line(&mut buf)?;
                let mut fields = buf.split_whitespace();

                let id: usize = fields
                    .next()
                    .ok_or_else(|| LamdaError::ParseError("missing id".into()))?
                    .parse()?;
                let up: usize = fields
                    .next()
                    .ok_or_else(|| LamdaError::ParseError("missing up".into()))?
                    .parse()?;
                let low: usize = fields
                    .next()
                    .ok_or_else(|| LamdaError::ParseError("missing low".into()))?
                    .parse()?;

                if !(1..=level_count).contains(&up) || !(1..=level_count).contains(&low) {
                    return Err(LamdaError::ParseError(format!(
                        "{partner_name}: collisional transition {id} refers to a level outside 1..={level_count}"
                    )));
                }
                let raw_rates: Vec<&str> = fields
                    .take_while(|s| !s.starts_with('!'))
                    .take(temps.len())
                    .collect();
                if raw_rates.len() < temps.len() {
                    return Err(LamdaError::ParseError(format!(
                        "{partner_name}: collisional transition {id} has {} rates for {} temperatures",
                        raw_rates.len(),
                        temps.len()
                    )));
                }
                let rates: Vec<f64> = raw_rates
                    .into_iter()
                    .map(str::parse)
                    .collect::<Result<_, _>>()?;

                coll_transitions.push(CollTransition {
                    partner: partner_name.to_string(),
                    id,
                    up,
                    low,
                    rates,
                });
            }

            let previous = collsets.insert(
                partner_name.to_string(),
                CollSet {
                    temps,
                    coll_transitions,
                },
            );
            if previous.is_some() {
                return Err(LamdaError::ParseError(format!(
                    "collision partner {partner_name} listed twice"
                )));
            }
        }

        Ok(Self {
            name: molecule_name,
            weight: molecule_weight,
            levels,
            level_metadata,
            radset,
            collsets,
        })
    }

    /// Parse a LAMDA database from a file path.
    ///
    /// # Errors
    /// Returns an error if the file cannot be opened, or if the data is malformed.
    pub fn from_path<P: AsRef<Path>>(path: P) -> Result<Self, LamdaError> {
        let file = File::open(path)?;
        let reader = BufReader::new(file);
        Self::from_reader(reader)
    }
}

fn normalize_label(label: &str) -> String {
    label.split_whitespace().collect::<Vec<_>>().join(" ")
}

#[cfg(test)]
mod tests {
    use super::LamdaData;
    use super::LamdaError;

    const LEVELS: &str = "\
!MOLECULE
X
!MOLECULAR WEIGHT
28.0
!NUMBER OF ENERGY LEVELS
2
!LEVEL + ENERGIES(cm^-1) + WEIGHT + J
1 1.0 1.0 0
2 3.0 3.0 1
";

    fn read_lines(rows: &str) -> Result<LamdaData, LamdaError> {
        let count = rows.lines().count();
        let file =
            format!("{LEVELS}!NUMBER OF RADIATIVE TRANSITIONS\n{count}\n!TRANSITIONS\n{rows}");
        LamdaData::from_reader(file.as_bytes())
    }

    #[test]
    fn reads_radiative_rows_with_optional_columns() {
        let data = read_lines(
            "1 2 1 4.251e-05! comment\n2 2 1 4.251e-05 60.0\n3 2 1 4.251e-05 60.1 4.32\n",
        )
        .unwrap();
        let upper_energy = data.levels()[1].energy.as_kelvin();
        let [derived, frequency_only, tabulated] = data.radset.as_slice() else {
            panic!("expected three radiative transitions");
        };

        assert!(data.collsets.is_empty());
        assert_eq!(data.level_index(0), None);
        assert_eq!(data.level_index(1), Some(0));
        assert_eq!(data.level_index(2), Some(1));
        assert_eq!(data.level_index(3), None);
        assert!(!derived.frequency_is_tabulated);
        assert!((derived.freq - 59.958_491_6).abs() < 1e-9);
        assert_eq!(derived.energy, upper_energy);
        assert!(frequency_only.frequency_is_tabulated);
        assert_eq!(frequency_only.freq, 60.0);
        assert_eq!(frequency_only.energy, upper_energy);
        assert!(tabulated.frequency_is_tabulated);
        assert_eq!(tabulated.freq, 60.1);
        assert_eq!(tabulated.energy, 4.32);
    }

    #[test]
    fn reads_collisional_rates_aligned_with_temperatures() {
        let file = format!(
            "{LEVELS}\
!NUMBER OF RADIATIVE TRANSITIONS
1
!TRANSITIONS
1 2 1 4.251e-05 60.0 4.32
!NUMBER OF COLL PARTNERS
1
!COLLISIONS BETWEEN
1 H2
!NUMBER OF COLL TRANS
1
!NUMBER OF COLL TEMPS
3
!COLL TEMPS
10.0 50.0 100.0
!TRANS + UP + LOW + COLLRATES(cm^3 s^-1)
1 2 1 1.0e-11 2.5e-11 4.0e-11
"
        );
        let data = LamdaData::from_reader(file.as_bytes()).unwrap();
        let h2 = &data.collsets["H2"];
        assert_eq!(h2.temps, [10.0, 50.0, 100.0]);
        assert_eq!(h2.coll_transitions.len(), 1);
        let tr = &h2.coll_transitions[0];
        assert_eq!(tr.up, 2);
        assert_eq!(tr.low, 1);
        assert_eq!(tr.rates, [1.0e-11, 2.5e-11, 4.0e-11]);
    }

    #[test]
    fn rejects_invalid_level_references() {
        for row in ["1 3 1 4.251e-05\n", "1 2 0 4.251e-05\n"] {
            let error = read_lines(row).unwrap_err();
            assert!(error.to_string().contains("refers to a level outside"));
        }

        let levels = LEVELS.replace("2 3.0 3.0 1", "1 3.0 3.0 1");
        let error = LamdaData::from_reader(levels.as_bytes()).unwrap_err();
        assert!(error.to_string().contains("expected level ID 2, found 1"));
    }

    #[test]
    fn rejects_invalid_frequency_input() {
        let error = read_lines("1 1 2 4.251e-05\n").unwrap_err();
        assert!(
            error
                .to_string()
                .contains("cannot derive a positive frequency")
        );

        let error = read_lines("1 2 1 4.251e-05 missing\n").unwrap_err();
        assert!(matches!(error, LamdaError::ParseFloat(_)));
    }

    #[test]
    fn evaluates_direct_level_sum_partition_function() {
        let data = read_lines("1 2 1 4.251e-05 60.0\n").unwrap();
        let t = 50.0;
        let expected = data.levels()[0].weight * (-data.levels()[0].energy.as_kelvin() / t).exp()
            + data.levels()[1].weight * (-data.levels()[1].energy.as_kelvin() / t).exp();
        assert!((data.partition_function(t) - expected).abs() < 1e-12);
    }

    #[test]
    fn finds_levels_and_transitions_by_normalized_labels() {
        let file = "\
!MOLECULE
CO
!MOLECULAR WEIGHT
28.0
!NUMBER OF ENERGY LEVELS
3
!LEVEL + ENERGIES(cm^-1) + WEIGHT + J
1 0.0 1.0 0_0
2 3.845 3.0 1_0  a
3 11.535 5.0 2_0
!NUMBER OF RADIATIVE TRANSITIONS
2
!TRANS + UP + LOW + EINSTEINA(s^-1) + FREQ(GHz) + E_u(K)
1 2 1 7.203e-8 115.2712 5.53
2 3 2 6.910e-7 230.5380 16.60
";
        let data = LamdaData::from_reader(file.as_bytes()).unwrap();
        assert_eq!(data.find_level_by_label(" 1_0   a ").unwrap(), 2);
        assert_eq!(data.find_transition_by_labels("2_0", "1_0 a").unwrap(), 1);
        assert_eq!(data.find_transition_by_labels("0_0", "1_0 a").unwrap(), 0);
        assert!(matches!(
            data.find_level_by_label("9_9"),
            Err(LamdaError::LevelNotFound(_))
        ));
        assert!(matches!(
            data.find_transition_by_labels("2_0", "0_0"),
            Err(LamdaError::TransitionNotFound { .. })
        ));

        let dup = file.replace("3 11.535 5.0 2_0", "3 11.535 5.0 0_0");
        let dup_data = LamdaData::from_reader(dup.as_bytes()).unwrap();
        assert!(matches!(
            dup_data.find_level_by_label("0_0"),
            Err(LamdaError::AmbiguousLevel(_))
        ));
    }
}
