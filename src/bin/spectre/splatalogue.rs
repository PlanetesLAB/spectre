use std::collections::HashMap;
use std::error::Error;
use std::io::Write;

use serde::{Deserialize, Serialize};
use url::Url;

use crate::args::OutputFormat;
use crate::args::SplatalogueArgs;
use crate::args::nonnegative_range;
use crate::cache::CacheConfig;
use crate::format::{Column, Table};
use crate::http::HttpClient;
use crate::suggest::{closest_matches, format_did_you_mean};

const SPLATALOGUE_URL: &str = "https://splatalogue.online/splata-slap/advanceded/false";
const SPECIES_JSON: &str = include_str!("../../../resources/splat-species.json");

#[derive(Debug, Deserialize)]
struct SpeciesCatalog {
    #[serde(default, rename = "species_potential")]
    potential: HashMap<String, String>,
    #[serde(default, rename = "species_known_astronomical")]
    known_astronomical: HashMap<String, String>,
    #[serde(default, rename = "species_extragalactic")]
    extragalactic: HashMap<String, String>,
    #[serde(default, rename = "species_atmospheric")]
    atmospheric: HashMap<String, String>,
}

#[derive(Debug, Clone)]
struct SpeciesEntry {
    id: String,
    formula: String,
    chemical_name: String,
    full_label: String,
}

#[derive(Debug, Deserialize)]
struct RawSplatalogueRow {
    species_id: Option<u64>,
    #[serde(default)]
    name: Option<String>,
    #[serde(default)]
    chemical_name: Option<String>,
    #[serde(default, rename = "resolved_QNs")]
    resolved_qns: Option<String>,
    #[serde(default)]
    unres_quantum_numbers: Option<String>,
    #[serde(default)]
    linelist: Option<String>,
    orderedfreq: Option<f64>,
    aij: Option<f64>,
    #[serde(default)]
    intintensity: Option<String>,
    #[serde(rename = "lower_state_energy_K")]
    lower_state_energy_k: Option<f64>,
    #[serde(rename = "upper_state_energy_K")]
    upper_state_energy_k: Option<f64>,
    #[serde(default, rename = "upperStateDegen")]
    upper_state_degen: Option<String>,
}

#[derive(Debug, Serialize)]
struct SplatalogueEnvelope {
    body: String,
    headers: EnvelopeHeaders,
}

#[derive(Debug, Serialize)]
struct EnvelopeHeaders {
    #[serde(rename = "normalizedNames")]
    normalized_names: HashMap<String, String>,
    #[serde(rename = "lazyUpdate")]
    lazy_update: Option<String>,
}

pub fn run(
    args: &SplatalogueArgs,
    format: OutputFormat,
    cache: &CacheConfig,
    writer: &mut impl Write,
) -> Result<(), Box<dyn Error>> {
    let _range = nonnegative_range(Some(args.min), Some(args.max), "frequency")?;
    if args.limit == 0 {
        return Err("expected --limit to be positive".into());
    }

    let (species_ids, note) = match &args.species {
        Some(query) => {
            let (ids, note) = resolve_species(query)?;
            (ids, note)
        }
        None => (Vec::new(), None),
    };

    let linelists = parse_linelists(&args.linelist)?;
    let request_body = build_request_body(args, &species_ids, &linelists)?;
    let url = Url::parse(SPLATALOGUE_URL)?;
    let bytes = HttpClient::with_cache(cache.clone())?.post_json_bytes(&url, request_body)?;
    let rows = parse_response(&bytes)?;

    let provenance = format!(
        "Splatalogue ({}–{} {}, {SPLATALOGUE_URL})",
        args.min,
        args.max,
        args.unit.as_api_str()
    );
    build_table(provenance, note, &rows).write(format, writer)?;
    Ok(())
}

fn load_species_entries() -> Result<Vec<SpeciesEntry>, Box<dyn Error>> {
    let catalog: SpeciesCatalog = serde_json::from_str(SPECIES_JSON)?;
    let mut by_id: HashMap<String, String> = HashMap::new();
    for map in [
        catalog.known_astronomical,
        catalog.extragalactic,
        catalog.potential,
        catalog.atmospheric,
    ] {
        for (id, label) in map {
            by_id.entry(id).or_insert(label);
        }
    }

    let mut entries: Vec<SpeciesEntry> = by_id
        .into_iter()
        .map(|(id, full_label)| {
            let trimmed = full_label.trim();
            let without_tag = trimmed
                .split_once(' ')
                .map_or(trimmed, |(_, rest)| rest.trim());
            let (formula_part, chemical_name) = without_tag
                .split_once(" - ")
                .map_or((without_tag, ""), |(lhs, rhs)| (lhs.trim(), rhs.trim()));
            let formula = formula_part
                .split([' ', ','])
                .next()
                .unwrap_or(formula_part)
                .trim()
                .to_owned();
            SpeciesEntry {
                id,
                formula,
                chemical_name: chemical_name.to_owned(),
                full_label: without_tag.to_owned(),
            }
        })
        .collect();
    entries.sort_by(|a, b| a.id.cmp(&b.id));
    Ok(entries)
}

fn resolve_species(query: &str) -> Result<(Vec<String>, Option<String>), Box<dyn Error>> {
    let trimmed = query.trim();
    if trimmed.is_empty() {
        return Err("expected a non-empty --species filter".into());
    }
    if trimmed
        .split(',')
        .all(|part| !part.is_empty() && part.bytes().all(|byte| byte.is_ascii_digit()))
    {
        let ids: Vec<String> = trimmed.split(',').map(str::to_owned).collect();
        return Ok((ids, None));
    }

    let entries = load_species_entries()?;
    let lower = trimmed.to_ascii_lowercase();

    let mut matched: Vec<&SpeciesEntry> = entries
        .iter()
        .filter(|entry| {
            entry.formula.eq_ignore_ascii_case(trimmed)
                || entry.chemical_name.eq_ignore_ascii_case(trimmed)
        })
        .collect();

    if matched.is_empty() {
        matched = entries
            .iter()
            .filter(|entry| entry.full_label.to_ascii_lowercase().contains(&lower))
            .collect();
    }

    if !matched.is_empty() {
        let ids: Vec<String> = matched.iter().map(|entry| entry.id.clone()).collect();
        let preview: Vec<String> = matched
            .iter()
            .take(3)
            .map(|entry| format!("{} ({})", entry.id, entry.full_label))
            .collect();
        let suffix = if matched.len() > 3 {
            format!(", +{} more", matched.len() - 3)
        } else {
            String::new()
        };
        let note = Some(format!(
            "resolved species \"{trimmed}\" to {}{suffix}",
            preview.join(", ")
        ));
        return Ok((ids, note));
    }

    let mut candidates: Vec<&str> = entries
        .iter()
        .flat_map(|entry| {
            let mut items = vec![entry.formula.as_str()];
            if !entry.chemical_name.is_empty() {
                items.push(entry.chemical_name.as_str());
            }
            items
        })
        .collect();
    candidates.sort_unstable();
    candidates.dedup();
    let suggestions = closest_matches(trimmed, candidates, 5);
    match format_did_you_mean(&suggestions) {
        Some(hint) => Err(format!("unknown Splatalogue species \"{trimmed}\" ({hint})").into()),
        None => Err(format!("unknown Splatalogue species \"{trimmed}\"").into()),
    }
}

#[derive(Debug, Clone, Copy)]
#[allow(clippy::struct_excessive_bools)]
struct LineListFlags {
    jpl: bool,
    cdms: bool,
    lovas: bool,
    slaim: bool,
    toyama: bool,
    osu: bool,
    recomb: bool,
    topmodel: bool,
    rfi: bool,
}

impl LineListFlags {
    const fn all() -> Self {
        Self {
            jpl: true,
            cdms: true,
            lovas: true,
            slaim: true,
            toyama: true,
            osu: true,
            recomb: true,
            topmodel: true,
            rfi: true,
        }
    }

    const fn none() -> Self {
        Self {
            jpl: false,
            cdms: false,
            lovas: false,
            slaim: false,
            toyama: false,
            osu: false,
            recomb: false,
            topmodel: false,
            rfi: false,
        }
    }
}

const KNOWN_LINELISTS: [&str; 9] = [
    "jpl", "cdms", "lovas", "slaim", "toyama", "osu", "recomb", "topmodel", "rfi",
];

fn parse_linelists(requested: &[String]) -> Result<LineListFlags, Box<dyn Error>> {
    if requested.is_empty() {
        return Ok(LineListFlags::all());
    }
    let mut flags = LineListFlags::none();
    for item in requested {
        match item.trim().to_ascii_lowercase().as_str() {
            "jpl" => flags.jpl = true,
            "cdms" => flags.cdms = true,
            "lovas" | "nist" | "lovas/nist" => flags.lovas = true,
            "slaim" => flags.slaim = true,
            "toyama" => flags.toyama = true,
            "osu" => flags.osu = true,
            "recomb" | "recombination" => flags.recomb = true,
            "topmodel" => flags.topmodel = true,
            "rfi" => flags.rfi = true,
            other => {
                let suggestions = closest_matches(other, KNOWN_LINELISTS, 3);
                return match format_did_you_mean(&suggestions) {
                    Some(hint) => {
                        Err(format!("unknown Splatalogue line list \"{item}\" ({hint})").into())
                    }
                    None => Err(format!(
                        "unknown Splatalogue line list \"{item}\" (expected one of: {})",
                        KNOWN_LINELISTS.join(", ")
                    )
                    .into()),
                };
            }
        }
    }
    Ok(flags)
}

#[derive(Debug, Serialize)]
#[allow(clippy::struct_excessive_bools)]
#[serde(rename_all = "camelCase")]
struct SplatalogueQuery<'a> {
    search_species: &'static str,
    species_select_box: &'a [String],
    data_version: &'static str,
    user_input_frequencies_from: [f64; 1],
    user_input_frequencies_to: [f64; 1],
    user_input_frequencies_unit: &'static str,
    frequency_redshift: u8,
    energy_from: u8,
    energy_to: u8,
    energy_range_type: &'static str,
    line_intensity: &'static str,
    line_intensity_lower_limit: u8,
    exclude_atmos_species: bool,
    exclude_potential_interstellar_species: bool,
    exclude_probable_interstellar_species: bool,
    #[serde(rename = "excludeKnownASTSpecies")]
    exclude_known_ast_species: bool,
    show_only_astronomically_observed_transitions: bool,
    #[serde(rename = "showOnlyNRAORecommendedFrequencies")]
    show_only_nrao_recommended_frequencies: bool,
    #[serde(rename = "lineListDisplayJPL")]
    line_list_display_jpl: bool,
    #[serde(rename = "lineListDisplayCDMS")]
    line_list_display_cdms: bool,
    #[serde(rename = "lineListDisplayLovasNIST")]
    line_list_display_lovas_nist: bool,
    #[serde(rename = "lineListDisplaySLAIM")]
    line_list_display_slaim: bool,
    #[serde(rename = "lineListDisplayToyaMA")]
    line_list_display_toyama: bool,
    #[serde(rename = "lineListDisplayOSU")]
    line_list_display_osu: bool,
    line_list_display_recombination: bool,
    line_list_display_top_model: bool,
    #[serde(rename = "lineListDisplayRFI")]
    line_list_display_rfi: bool,
    #[serde(rename = "lineStrengthDisplayCDMSJPL")]
    line_strength_display_cdms_jpl: bool,
    line_strength_display_sij_mu2: bool,
    line_strength_display_sij: bool,
    line_strength_display_aij: bool,
    #[serde(rename = "lineStrengthDisplayLovasAST")]
    line_strength_display_lovas_ast: bool,
    energy_level_one: bool,
    energy_level_two: bool,
    energy_level_three: bool,
    energy_level_four: bool,
    display_observed_transitions: bool,
    #[serde(rename = "displayG358MaserTransitions")]
    display_g358_maser_transitions: bool,
    display_observation_reference: bool,
    display_observation_source: bool,
    #[serde(rename = "displayTelescopeLovasNIST")]
    display_telescope_lovas_nist: bool,
    frequency_error_limit: bool,
    #[serde(rename = "displayHFSIntensity")]
    display_hfs_intensity: bool,
    display_unresolved_quantum_numbers: bool,
    display_upper_state_degeneracy: bool,
    display_molecule_tag: bool,
    display_quantum_number_code: bool,
    display_lab_ref: bool,
    display_ordered_frequency_only: bool,
    #[serde(rename = "displayNRAORecommendedFrequencies")]
    display_nrao_recommended_frequencies: bool,
    display_unique_species_tag: bool,
    #[serde(rename = "displayUniqueLineIDNumber")]
    display_unique_line_id_number: bool,
    export_type: &'static str,
    export_delimiter: &'static str,
    export_limit: usize,
    export_start: usize,
    export_stop: usize,
}

fn build_request_body(
    args: &SplatalogueArgs,
    species_ids: &[String],
    lists: &LineListFlags,
) -> Result<Vec<u8>, Box<dyn Error>> {
    let inner = SplatalogueQuery {
        search_species: "",
        species_select_box: species_ids,
        data_version: "v3.0",
        user_input_frequencies_from: [args.min],
        user_input_frequencies_to: [args.max],
        user_input_frequencies_unit: args.unit.as_api_str(),
        frequency_redshift: 0,
        energy_from: 0,
        energy_to: 0,
        energy_range_type: "el_cm-1",
        line_intensity: "None",
        line_intensity_lower_limit: 0,
        exclude_atmos_species: args.known_only,
        exclude_potential_interstellar_species: args.known_only,
        exclude_probable_interstellar_species: args.known_only,
        exclude_known_ast_species: false,
        show_only_astronomically_observed_transitions: false,
        show_only_nrao_recommended_frequencies: false,
        line_list_display_jpl: lists.jpl,
        line_list_display_cdms: lists.cdms,
        line_list_display_lovas_nist: lists.lovas,
        line_list_display_slaim: lists.slaim,
        line_list_display_toyama: lists.toyama,
        line_list_display_osu: lists.osu,
        line_list_display_recombination: lists.recomb,
        line_list_display_top_model: lists.topmodel,
        line_list_display_rfi: lists.rfi,
        line_strength_display_cdms_jpl: true,
        line_strength_display_sij_mu2: false,
        line_strength_display_sij: false,
        line_strength_display_aij: true,
        line_strength_display_lovas_ast: true,
        energy_level_one: true,
        energy_level_two: false,
        energy_level_three: true,
        energy_level_four: false,
        display_observed_transitions: false,
        display_g358_maser_transitions: false,
        display_observation_reference: false,
        display_observation_source: false,
        display_telescope_lovas_nist: false,
        frequency_error_limit: false,
        display_hfs_intensity: false,
        display_unresolved_quantum_numbers: false,
        display_upper_state_degeneracy: true,
        display_molecule_tag: false,
        display_quantum_number_code: false,
        display_lab_ref: false,
        display_ordered_frequency_only: false,
        display_nrao_recommended_frequencies: false,
        display_unique_species_tag: false,
        display_unique_line_id_number: false,
        export_type: "current",
        export_delimiter: "tab",
        export_limit: args.limit,
        export_start: 1,
        export_stop: args.limit,
    };

    let envelope = SplatalogueEnvelope {
        body: serde_json::to_string(&inner)?,
        headers: EnvelopeHeaders {
            normalized_names: HashMap::new(),
            lazy_update: None,
        },
    };
    Ok(serde_json::to_vec(&envelope)?)
}

fn parse_response(bytes: &[u8]) -> Result<Vec<RawSplatalogueRow>, Box<dyn Error>> {
    let rows: Vec<RawSplatalogueRow> = serde_json::from_slice(bytes)?;
    Ok(rows
        .into_iter()
        .filter(|row| row.species_id.is_some())
        .collect())
}

fn build_table(source: String, note: Option<String>, rows: &[RawSplatalogueRow]) -> Table {
    let columns = vec![
        Column {
            label: "species",
            tsv: "species",
            right_align: false,
        },
        Column {
            label: "chemical_name",
            tsv: "chemical_name",
            right_align: false,
        },
        Column {
            label: "freq (MHz)",
            tsv: "freq_mhz",
            right_align: true,
        },
        Column {
            label: "quanta",
            tsv: "quanta",
            right_align: false,
        },
        Column {
            label: "linelist",
            tsv: "linelist",
            right_align: false,
        },
        Column {
            label: "log10(A) (s^-1)",
            tsv: "log10_aij_s_inv",
            right_align: true,
        },
        Column {
            label: "lgint",
            tsv: "lgint",
            right_align: true,
        },
        Column {
            label: "e_low (K)",
            tsv: "e_low_k",
            right_align: true,
        },
        Column {
            label: "e_up (K)",
            tsv: "e_up_k",
            right_align: true,
        },
        Column {
            label: "g_up",
            tsv: "g_up",
            right_align: true,
        },
    ];

    let formatted_rows = rows.iter().map(format_row).collect();

    Table {
        source,
        note,
        columns,
        rows: formatted_rows,
    }
}

fn format_row(row: &RawSplatalogueRow) -> Vec<String> {
    let species = strip_tags(row.name.as_deref().unwrap_or_default());
    let resolved = row.resolved_qns.as_deref().unwrap_or_default();
    let quanta = if resolved.trim().is_empty() {
        strip_tags(row.unres_quantum_numbers.as_deref().unwrap_or_default())
    } else {
        strip_tags(resolved)
    };
    let freq = row
        .orderedfreq
        .map_or_else(String::new, |value| format!("{value:.4}"));
    let aij = row
        .aij
        .map_or_else(String::new, |value| format!("{value:.5}"));
    let e_low = row
        .lower_state_energy_k
        .map_or_else(String::new, |value| format!("{value:.4}"));
    let e_up = row
        .upper_state_energy_k
        .map_or_else(String::new, |value| format!("{value:.4}"));
    vec![
        species,
        row.chemical_name
            .as_deref()
            .unwrap_or_default()
            .trim()
            .to_owned(),
        freq,
        quanta,
        row.linelist
            .as_deref()
            .unwrap_or_default()
            .trim()
            .to_owned(),
        aij,
        row.intintensity
            .as_deref()
            .unwrap_or_default()
            .trim()
            .to_owned(),
        e_low,
        e_up,
        row.upper_state_degen
            .as_deref()
            .unwrap_or_default()
            .trim()
            .to_owned(),
    ]
}

fn strip_tags(input: &str) -> String {
    let mut output = String::with_capacity(input.len());
    let mut in_tag = false;
    for ch in input.chars() {
        match ch {
            '<' => in_tag = true,
            '>' => in_tag = false,
            _ if !in_tag => output.push(ch),
            _ => {}
        }
    }
    output.split_whitespace().collect::<Vec<_>>().join(" ")
}

#[cfg(test)]
mod tests {
    use crate::args::OutputFormat;

    use super::{build_table, parse_linelists, parse_response, resolve_species};

    #[test]
    fn resolves_species_names_ids_and_suggests_close_matches() {
        let (ids, note) = resolve_species("204,4").unwrap();
        assert_eq!(ids, vec!["204", "4"]);
        assert_eq!(note, None);

        let (co_ids, co_note) = resolve_species("CO").unwrap();
        assert!(co_ids.contains(&"204".to_owned()));
        assert!(co_note.unwrap().contains("resolved species \"CO\""));

        let err = resolve_species("Formldehyde").unwrap_err().to_string();
        assert!(err.contains("did you mean:"));
        assert!(err.contains("Formaldehyde"));
    }

    #[test]
    fn validates_linelist_names_with_suggestions() {
        let flags = parse_linelists(&["cdms".to_owned(), "jpl".to_owned()]).unwrap();
        assert!(flags.cdms && flags.jpl && !flags.lovas);

        let err = parse_linelists(&["cdm".to_owned()])
            .unwrap_err()
            .to_string();
        assert!(err.contains("did you mean: cdms?"));
    }

    #[test]
    fn parses_splatalogue_json_fixture_and_formats_linelist_column() {
        let payload = br#"[
            {
                "species_id": 204,
                "name": "CO <font color=\"red\">v = 0</font>",
                "chemical_name": "Carbon Monoxide",
                "resolved_QNs": "1-0",
                "linelist": "CDMS",
                "orderedfreq": 115271.2018,
                "aij": -7.14246,
                "intintensity": "-5.0105",
                "lower_state_energy_K": 0.0,
                "upper_state_energy_K": 5.53211,
                "upperStateDegen": "3"
            },
            {
                "species_id": null,
                "name": null,
                "chemical_name": null,
                "linelist": null
            }
        ]"#;
        let rows = parse_response(payload).unwrap();
        assert_eq!(rows.len(), 1);

        let mut output = Vec::new();
        build_table("Splatalogue (fixture)".to_owned(), None, &rows)
            .write(OutputFormat::Tsv, &mut output)
            .unwrap();
        let text = String::from_utf8(output).unwrap();
        assert!(text.contains("species\tchemical_name\tfreq_mhz\tquanta\tlinelist\t"));
        assert!(text.contains(
            "CO v = 0\tCarbon Monoxide\t115271.2018\t1-0\tCDMS\t-7.14246\t-5.0105\t0.0000\t5.5321\t3\n"
        ));
    }
}
