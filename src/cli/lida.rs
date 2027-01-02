use std::error::Error;
use std::ffi::OsStr;
use std::fs;
use std::io::Write;
use std::ops::RangeInclusive;
use std::path::{Path, PathBuf};

use url::Url;

use crate::cli::args::LidaArgs;
use crate::cli::args::OutputFormat;
use crate::cli::args::nonnegative_range;
use crate::cli::cache::CacheConfig;
use crate::cli::format::{Column, Table};
use crate::cli::http::HttpClient;
use crate::cli::suggest::{closest_matches, format_did_you_mean};
use crate::database::lida;
use crate::database::lida::Quantity;
use crate::database::lida::Spectrum;

const LIDA_HOST: &str = "icedb.strw.leidenuniv.nl";
const MAX_DETAIL_FETCHES: usize = 5;

#[derive(Debug, PartialEq, Eq)]
enum LidaSource {
    Local(PathBuf),
    Remote(String),
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CatalogEntry {
    pub id: String,
    pub detail_path: String,
    pub analogue: String,
    pub spectral_range: String,
    pub author: String,
}

#[derive(Debug, Clone, PartialEq)]
pub struct ExportItem {
    pub temperature_k: Option<f64>,
    pub label: String,
    pub filename: String,
    pub url: String,
}

#[derive(Debug, Clone, PartialEq)]
pub struct EntryDetail {
    pub citation: String,
    pub exports: Vec<ExportItem>,
}

pub fn run(
    args: &LidaArgs,
    format: OutputFormat,
    cache: &CacheConfig,
    writer: &mut impl Write,
) -> Result<(), Box<dyn Error>> {
    let discovery = args.catalog || args.analogue.is_some();
    if args.source.is_some() && discovery {
        return Err(
            "pass either a LIDA spectrum source or discovery options (--catalog / --analogue)"
                .into(),
        );
    }

    if let Some(source) = &args.source {
        return run_spectrum(args, source, format, cache, writer);
    }
    if let Some(analogue) = &args.analogue {
        return run_analogue_discovery(args, analogue, format, cache, writer);
    }
    if args.catalog {
        return run_catalog_listing(args, format, cache, writer);
    }
    Err("expected a LIDA filename/path/URL, --catalog, or --analogue <NAME>".into())
}

fn run_spectrum(
    args: &LidaArgs,
    source: &OsStr,
    format: OutputFormat,
    cache: &CacheConfig,
    writer: &mut impl Write,
) -> Result<(), Box<dyn Error>> {
    let quantity = args.quantity.as_quantity();
    let range = nonnegative_range(args.min, args.max, "wavenumber")?;
    let (spectrum, provenance) = load_source(source, quantity, args.save.as_deref(), cache)?;

    let column = args.quantity.column_name();
    let rows = spectrum
        .samples
        .iter()
        .filter(|sample| range.contains(&sample.wavenumber_cm_inv))
        .map(|sample| {
            vec![
                sample.wavenumber_cm_inv.to_string(),
                sample.value.to_string(),
            ]
        })
        .collect();

    let table = Table {
        source: format!("LIDA ({provenance})"),
        note: None,
        columns: vec![
            Column {
                label: "wavenumber (cm^-1)",
                tsv: "wavenumber_cm_inv",
                right_align: true,
            },
            Column {
                label: column,
                tsv: column,
                right_align: true,
            },
        ],
        rows,
    };
    table.write(format, writer)?;
    Ok(())
}

fn run_catalog_listing(
    args: &LidaArgs,
    format: OutputFormat,
    cache: &CacheConfig,
    writer: &mut impl Write,
) -> Result<(), Box<dyn Error>> {
    let quantity = args.quantity.as_quantity();
    let index_url = lida_catalog_url(quantity);
    let client = HttpClient::with_cache(cache.clone())?;
    let entries = fetch_catalog(&client, quantity)?;

    let rows = entries
        .iter()
        .map(|entry| {
            vec![
                entry.id.clone(),
                entry.analogue.clone(),
                entry.spectral_range.clone(),
                entry.author.clone(),
                format!("https://{LIDA_HOST}{}", entry.detail_path),
            ]
        })
        .collect();

    let table = Table {
        source: format!("LIDA catalog ({index_url})"),
        note: None,
        columns: vec![
            Column {
                label: "id",
                tsv: "id",
                right_align: true,
            },
            Column {
                label: "analogue",
                tsv: "analogue",
                right_align: false,
            },
            Column {
                label: "range",
                tsv: "range",
                right_align: false,
            },
            Column {
                label: "author",
                tsv: "author",
                right_align: false,
            },
            Column {
                label: "url",
                tsv: "url",
                right_align: false,
            },
        ],
        rows,
    };
    table.write(format, writer)?;
    Ok(())
}

fn run_analogue_discovery(
    args: &LidaArgs,
    analogue_query: &str,
    format: OutputFormat,
    cache: &CacheConfig,
    writer: &mut impl Write,
) -> Result<(), Box<dyn Error>> {
    let quantity = args.quantity.as_quantity();
    let temp_range = temperature_range(args.temp, args.min_temp, args.max_temp)?;
    let client = HttpClient::with_cache(cache.clone())?;
    let entries = fetch_catalog(&client, quantity)?;

    let matched = match_analogues(&entries, analogue_query);
    if matched.is_empty() {
        return Err(no_analogue_match_error(&entries, analogue_query));
    }

    let note = (matched.len() > MAX_DETAIL_FETCHES).then(|| {
        format!(
            "showing first {MAX_DETAIL_FETCHES} of {} matching analogues; narrow --analogue to inspect others",
            matched.len()
        )
    });

    let mut rows = Vec::new();
    for entry in matched.into_iter().take(MAX_DETAIL_FETCHES) {
        let detail_url = Url::parse(&format!("https://{LIDA_HOST}{}", entry.detail_path))?;
        let bytes = client.get_bytes(&detail_url)?;
        let html = String::from_utf8_lossy(&bytes);
        let detail = parse_detail_html(&html, quantity);
        let citation = if detail.citation.is_empty() {
            entry.author.clone()
        } else {
            detail.citation
        };

        for export in detail.exports {
            if !matches_optical_quantity(&export.label, quantity) {
                continue;
            }
            if let Some(ref range) = temp_range
                && !export
                    .temperature_k
                    .is_some_and(|temp| range.contains(&temp))
            {
                continue;
            }
            let temp_str = export
                .temperature_k
                .map_or_else(String::new, |value| format!("{value:.1}"));
            rows.push(vec![
                entry.analogue.clone(),
                temp_str,
                export.label,
                export.filename,
                citation.clone(),
                export.url,
            ]);
        }
    }

    let table = Table {
        source: format!(
            "LIDA discovery ({}, analogue={analogue_query}, {})",
            args.quantity.column_name(),
            lida_catalog_url(quantity)
        ),
        note,
        columns: vec![
            Column {
                label: "analogue",
                tsv: "analogue",
                right_align: false,
            },
            Column {
                label: "temp (K)",
                tsv: "temp_k",
                right_align: true,
            },
            Column {
                label: "label",
                tsv: "label",
                right_align: false,
            },
            Column {
                label: "filename",
                tsv: "filename",
                right_align: false,
            },
            Column {
                label: "citation",
                tsv: "citation",
                right_align: false,
            },
            Column {
                label: "url",
                tsv: "url",
                right_align: false,
            },
        ],
        rows,
    };
    table.write(format, writer)?;
    Ok(())
}

fn temperature_range(
    exact: Option<f64>,
    min: Option<f64>,
    max: Option<f64>,
) -> Result<Option<RangeInclusive<f64>>, Box<dyn Error>> {
    if let Some(temp) = exact {
        if min.is_some() || max.is_some() {
            return Err("cannot combine --temp with --min-temp or --max-temp".into());
        }
        if !temp.is_finite() || temp < 0.0 {
            return Err("expected a finite, nonnegative --temp in K".into());
        }
        return Ok(Some((temp - 0.5).max(0.0)..=(temp + 0.5)));
    }
    if min.is_some() || max.is_some() {
        return Ok(Some(nonnegative_range(min, max, "temperature")?));
    }
    Ok(None)
}

fn lida_catalog_url(quantity: Quantity) -> String {
    let path = match quantity {
        Quantity::Absorbance => "/spectrum_data",
        Quantity::RefractiveIndexReal | Quantity::RefractiveIndexImaginary => "/refrac_index",
    };
    format!("https://{LIDA_HOST}{path}")
}

fn no_analogue_match_error(entries: &[CatalogEntry], analogue_query: &str) -> Box<dyn Error> {
    let candidates: Vec<&str> = entries
        .iter()
        .map(|entry| entry.analogue.as_str())
        .collect();
    let suggestions = closest_matches(analogue_query, candidates, 5);
    match format_did_you_mean(&suggestions) {
        Some(hint) => format!("no LIDA ice analogue matched \"{analogue_query}\" ({hint})").into(),
        None => format!("no LIDA ice analogue matched \"{analogue_query}\"").into(),
    }
}

fn fetch_catalog(
    client: &HttpClient,
    quantity: Quantity,
) -> Result<Vec<CatalogEntry>, Box<dyn Error>> {
    let url = Url::parse(&lida_catalog_url(quantity))?;
    let bytes = client.get_bytes(&url)?;
    let html = String::from_utf8_lossy(&bytes);
    Ok(parse_catalog_html(&html, quantity))
}

pub fn parse_catalog_html(html: &str, quantity: Quantity) -> Vec<CatalogEntry> {
    let row_marker = match quantity {
        Quantity::Absorbance => r#"<tr class="analogue">"#,
        Quantity::RefractiveIndexReal | Quantity::RefractiveIndexImaginary => {
            r#"<tr class="n_analogue">"#
        }
    };
    let mut entries = Vec::new();
    for row in html.split(row_marker).skip(1) {
        let Some((row_inner, _)) = row.split_once("</tr>") else {
            continue;
        };
        let Some(detail_path) = extract_first_href(row_inner) else {
            continue;
        };
        let id = detail_path
            .rsplit('/')
            .next()
            .unwrap_or_default()
            .to_owned();
        let cells: Vec<String> = row_inner
            .split("<td")
            .skip(1)
            .filter_map(|cell| {
                let (_, after_gt) = cell.split_once('>')?;
                let (value, _) = after_gt.split_once("</td>")?;
                Some(clean_lida_text(value))
            })
            .collect();
        let [analogue, spectral_range, author, ..] = cells.as_slice() else {
            continue;
        };
        entries.push(CatalogEntry {
            id,
            detail_path,
            analogue: analogue.clone(),
            spectral_range: spectral_range.clone(),
            author: author.clone(),
        });
    }
    entries
}

pub fn match_analogues<'a>(entries: &'a [CatalogEntry], query: &str) -> Vec<&'a CatalogEntry> {
    let trimmed = query.trim();
    let pure_query = format!("pure {trimmed}");
    let exact: Vec<&CatalogEntry> = entries
        .iter()
        .filter(|entry| {
            entry.analogue.eq_ignore_ascii_case(trimmed)
                || entry.analogue.eq_ignore_ascii_case(&pure_query)
        })
        .collect();
    if !exact.is_empty() {
        return exact;
    }
    let lower = trimmed.to_ascii_lowercase();
    entries
        .iter()
        .filter(|entry| entry.analogue.to_ascii_lowercase().contains(&lower))
        .collect()
}

pub fn parse_detail_html(html: &str, quantity: Quantity) -> EntryDetail {
    let citation = html
        .split_once("<By>")
        .and_then(|(_, after)| after.split_once("</By>"))
        .map_or_else(String::new, |(inner, _)| clean_lida_text(inner));

    let prefix = lida_download_prefix(quantity);
    let mut exports = Vec::new();
    for item in html.split("<li>").skip(1) {
        let Some((inner, _)) = item.split_once("</li>") else {
            continue;
        };
        let Some(path) = extract_href_with_prefix(inner, prefix) else {
            continue;
        };
        let filename = path.rsplit('/').next().unwrap_or_default().to_owned();
        let label = inner
            .split_once("<a")
            .map_or("", |(before, _)| before)
            .trim()
            .trim_end_matches(':')
            .trim();
        let label_clean = clean_lida_text(label);
        let temperature_k = parse_temperature_from_label(&label_clean)
            .or_else(|| parse_temperature_from_filename(&filename));
        exports.push(ExportItem {
            temperature_k,
            label: label_clean,
            filename,
            url: format!("https://{LIDA_HOST}{path}"),
        });
    }

    EntryDetail { citation, exports }
}

pub fn matches_optical_quantity(label: &str, quantity: Quantity) -> bool {
    let upper = label.to_ascii_uppercase();
    match quantity {
        Quantity::Absorbance => true,
        Quantity::RefractiveIndexReal => !(upper.contains(" K)") || upper.ends_with(" K")),
        Quantity::RefractiveIndexImaginary => !(upper.contains(" N)") || upper.ends_with(" N")),
    }
}

fn parse_temperature_from_label(label: &str) -> Option<f64> {
    let token = label.split_whitespace().next()?;
    token.trim_end_matches('K').parse::<f64>().ok()
}

fn parse_temperature_from_filename(filename: &str) -> Option<f64> {
    let (_, temp) = filename.strip_suffix("K.txt")?.split_once('_')?;
    temp.parse::<f64>().ok()
}

fn extract_first_href(html: &str) -> Option<String> {
    let (_, after) = html.split_once("href=")?;
    let quote = after.chars().next().filter(|&ch| ch == '"' || ch == '\'')?;
    let (href, _) = after[1..].split_once(quote)?;
    Some(href.to_owned())
}

fn extract_href_with_prefix(html: &str, prefix: &str) -> Option<String> {
    let mut rest = html;
    while let Some((_, after)) = rest.split_once("href=") {
        let Some(quote) = after.chars().next().filter(|&ch| ch == '"' || ch == '\'') else {
            rest = after;
            continue;
        };
        let Some((href, tail)) = after[1..].split_once(quote) else {
            break;
        };
        if href.starts_with(prefix)
            && Path::new(href)
                .extension()
                .is_some_and(|ext| ext.eq_ignore_ascii_case("txt"))
        {
            return Some(href.to_owned());
        }
        rest = tail;
    }
    None
}

fn clean_lida_text(input: &str) -> String {
    let mut stripped = String::with_capacity(input.len());
    let mut in_tag = false;
    for ch in input.chars() {
        match ch {
            '<' => in_tag = true,
            '>' => in_tag = false,
            _ if !in_tag => stripped.push(ch),
            _ => {}
        }
    }

    let mut plain = String::with_capacity(stripped.len());
    let mut rest = stripped.as_str();
    while let Some((before, after)) = rest.split_once(r"$\ce{") {
        plain.push_str(before);
        if let Some((formula, tail)) = after.split_once("}$") {
            plain.push_str(formula);
            rest = tail;
        } else {
            plain.push_str(r"$\ce{");
            rest = after;
            break;
        }
    }
    plain.push_str(rest);
    plain.split_whitespace().collect::<Vec<_>>().join(" ")
}

fn resolve_source(source: &OsStr, quantity: Quantity) -> Result<LidaSource, Box<dyn Error>> {
    if let Some(text) = source.to_str() {
        if text.starts_with("https://") || text.starts_with("http://") {
            return Ok(LidaSource::Remote(text.to_owned()));
        }
        if let Some(url) = lida_filename_url(text, quantity)
            && !Path::new(source).try_exists()?
        {
            return Ok(LidaSource::Remote(url));
        }
    }
    Ok(LidaSource::Local(PathBuf::from(source)))
}

fn load_source(
    source: &OsStr,
    quantity: Quantity,
    save_path: Option<&Path>,
    cache: &CacheConfig,
) -> Result<(Spectrum, String), Box<dyn Error>> {
    match resolve_source(source, quantity)? {
        LidaSource::Remote(url) => {
            let (spectrum, bytes) = download_lida(&url, quantity, cache)?;
            if let Some(path) = save_path {
                fs::write(path, &bytes)?;
            }
            Ok((spectrum, url))
        }
        LidaSource::Local(path) => {
            if save_path.is_some() {
                return Err(
                    "--save is only supported when downloading a remote LIDA export".into(),
                );
            }
            let provenance = path.display().to_string();
            let spectrum = lida::read_path(&path, quantity)?;
            Ok((spectrum, provenance))
        }
    }
}

pub fn lida_filename_url(filename: &str, quantity: Quantity) -> Option<String> {
    let (id, temperature) = filename.strip_suffix("K.txt")?.split_once('_')?;
    let digits = |field: &str| !field.is_empty() && field.bytes().all(|byte| byte.is_ascii_digit());
    let valid_temperature = match temperature.split_once('.') {
        Some((whole, fraction)) => digits(whole) && digits(fraction),
        None => digits(temperature),
    };
    if !digits(id) || !valid_temperature {
        return None;
    }
    let prefix = lida_download_prefix(quantity);
    Some(format!("https://{LIDA_HOST}{prefix}{id}/{filename}"))
}

const fn lida_download_prefix(quantity: Quantity) -> &'static str {
    match quantity {
        Quantity::Absorbance => "/spectrum/download/",
        Quantity::RefractiveIndexReal | Quantity::RefractiveIndexImaginary => {
            "/spectrum_nval/download/"
        }
    }
}

fn download_lida(
    source: &str,
    quantity: Quantity,
    cache: &CacheConfig,
) -> Result<(Spectrum, Vec<u8>), Box<dyn Error>> {
    let url = Url::parse(source)?;
    let extension = url.path().rsplit_once('.').map(|(_, extension)| extension);
    if url.scheme() != "https"
        || url.host_str() != Some(LIDA_HOST)
        || url.port().is_some()
        || !url.username().is_empty()
        || url.password().is_some()
        || !url.path().starts_with(lida_download_prefix(quantity))
        || extension != Some("txt")
    {
        return Err("expected a direct HTTPS LIDA text download for the selected quantity".into());
    }
    let bytes = HttpClient::with_cache(cache.clone())?.get_bytes(&url)?;
    let spectrum =
        lida::read(bytes.as_slice(), quantity).map_err(|error| format!("{url}: {error}"))?;
    Ok((spectrum, bytes))
}
