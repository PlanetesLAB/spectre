//! Command-line queries for spectroscopic data.

use std::env;
use std::error::Error;
use std::ffi::{OsStr, OsString};
use std::io;
use std::io::BufWriter;
use std::io::Write;
use std::ops::RangeInclusive;
use std::path::Path;
use std::process::ExitCode;
use std::time::Duration;

use url::Url;

use spectre::database::lida;
use spectre::database::lida::Quantity;
use spectre::database::lida::Spectrum;

const LIDA_HOST: &str = "icedb.strw.leidenuniv.nl";
const USAGE: &str = "Usage: spectre query lida <absorbance|n|k> <FILENAME|PATH|URL> [MIN_CM_INV MAX_CM_INV]\n\
                      Fetch a LIDA export by its published filename, such as 11_15.0K.txt.\n\
                      Existing local files take precedence. Use ./FILENAME to require a local file.\n\
                      Output is tab-separated.";

fn main() -> ExitCode {
    match run(&env::args_os().skip(1).collect::<Vec<_>>()) {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            if error
                .downcast_ref::<io::Error>()
                .is_some_and(|error| error.kind() == io::ErrorKind::BrokenPipe)
            {
                return ExitCode::SUCCESS;
            }
            eprintln!("spectre: {error}");
            let mut cause = error.source();
            while let Some(error) = cause {
                eprintln!("  {error}");
                cause = error.source();
            }
            ExitCode::FAILURE
        }
    }
}

fn run(args: &[OsString]) -> Result<(), Box<dyn Error>> {
    if args.is_empty() || matches!(args, [flag] if flag == "--help" || flag == "-h") {
        println!("{USAGE}");
        return Ok(());
    }
    let [query, database, quantity, source, bounds @ ..] = args else {
        return Err(USAGE.into());
    };
    if query != "query" || database != "lida" {
        return Err(USAGE.into());
    }
    let (quantity, column) = match quantity.to_str() {
        Some("absorbance") => (Quantity::Absorbance, "absorbance"),
        Some("n") => (Quantity::RefractiveIndexReal, "n"),
        Some("k") => (Quantity::RefractiveIndexImaginary, "k"),
        _ => return Err("LIDA quantity must be absorbance, n, or k".into()),
    };
    let range = wavenumber_range(bounds)?;
    let spectrum = read_lida_source(source, quantity)?;

    let mut output = BufWriter::new(io::stdout().lock());
    writeln!(output, "wavenumber_cm_inv\t{column}")?;
    for sample in spectrum
        .samples
        .iter()
        .filter(|sample| range.contains(&sample.wavenumber_cm_inv))
    {
        writeln!(output, "{}\t{}", sample.wavenumber_cm_inv, sample.value)?;
    }
    output.flush()?;
    Ok(())
}

fn wavenumber_range(bounds: &[OsString]) -> Result<RangeInclusive<f64>, Box<dyn Error>> {
    const INVALID_RANGE: &str = "expected two finite, nonnegative wavenumbers with MIN <= MAX";
    match bounds {
        [] => Ok(0.0..=f64::INFINITY),
        [min, max] => {
            let parse = |value: &OsString| {
                value
                    .to_str()
                    .and_then(|value| value.parse::<f64>().ok())
                    .ok_or(INVALID_RANGE)
            };
            let (min, max) = (parse(min)?, parse(max)?);
            if min >= 0.0 && min <= max && max.is_finite() {
                Ok(min..=max)
            } else {
                Err(INVALID_RANGE.into())
            }
        }
        _ => Err(INVALID_RANGE.into()),
    }
}

fn read_lida_source(source: &OsStr, quantity: Quantity) -> Result<Spectrum, Box<dyn Error>> {
    if let Some(text) = source.to_str() {
        if text.starts_with("https://") || text.starts_with("http://") {
            return download_lida(text, quantity);
        }
        if let Some(url) = lida_filename_url(text, quantity)
            && !Path::new(source).try_exists()?
        {
            return download_lida(&url, quantity);
        }
    }
    Ok(lida::read_path(source, quantity)?)
}

fn lida_filename_url(filename: &str, quantity: Quantity) -> Option<String> {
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

fn download_lida(source: &str, quantity: Quantity) -> Result<Spectrum, Box<dyn Error>> {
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
    tokio::runtime::Builder::new_current_thread()
        .enable_all()
        .build()?
        .block_on(async {
            let client = reqwest::Client::builder()
                .user_agent(concat!("spectre/", env!("CARGO_PKG_VERSION")))
                .connect_timeout(Duration::from_secs(10))
                .timeout(Duration::from_secs(45))
                .redirect(reqwest::redirect::Policy::none())
                .retry(reqwest::retry::never())
                .build()?;
            let response = client.get(url.clone()).send().await?;
            if !response.status().is_success() {
                return Err(format!("{url}: HTTP {}", response.status()).into());
            }
            let bytes = response.bytes().await?;
            lida::read(bytes.as_ref(), quantity).map_err(|error| format!("{url}: {error}").into())
        })
}

#[cfg(test)]
mod tests {
    use super::Quantity;
    use super::lida_filename_url;

    #[test]
    fn resolves_published_lida_filenames() {
        for (filename, quantity, expected) in [
            (
                "11_15.0K.txt",
                Quantity::Absorbance,
                "https://icedb.strw.leidenuniv.nl/spectrum/download/11/11_15.0K.txt",
            ),
            (
                "2_30.0K.txt",
                Quantity::RefractiveIndexReal,
                "https://icedb.strw.leidenuniv.nl/spectrum_nval/download/2/2_30.0K.txt",
            ),
            (
                "15_10.0K.txt",
                Quantity::RefractiveIndexImaginary,
                "https://icedb.strw.leidenuniv.nl/spectrum_nval/download/15/15_10.0K.txt",
            ),
        ] {
            assert_eq!(
                lida_filename_url(filename, quantity).as_deref(),
                Some(expected)
            );
        }
    }

    #[test]
    fn keeps_local_paths_and_other_names_out_of_remote_lookup() {
        for input in [
            "./11_15.0K.txt",
            "data/11_15.0K.txt",
            "11_15.0.0K.txt",
            "hcooh.txt",
            "11_15.0K.txt.gz",
        ] {
            assert_eq!(lida_filename_url(input, Quantity::Absorbance), None);
        }
    }
}
