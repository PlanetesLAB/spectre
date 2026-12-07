use std::error::Error;
use std::ffi::OsStr;
use std::io::Write;
use std::path::{Path, PathBuf};

use url::Url;

use spectre::database::lida;
use spectre::database::lida::Quantity;
use spectre::database::lida::Spectrum;

use crate::args::nonnegative_range;
use crate::args::LidaArgs;
use crate::args::OutputFormat;
use crate::format::{Column, Table};
use crate::http::HttpClient;

const LIDA_HOST: &str = "icedb.strw.leidenuniv.nl";

#[derive(Debug, PartialEq, Eq)]
enum LidaSource {
    Local(PathBuf),
    Remote(String),
}

pub fn run(args: &LidaArgs, format: OutputFormat, writer: &mut impl Write) -> Result<(), Box<dyn Error>> {
    let quantity = args.quantity.as_quantity();
    let range = nonnegative_range(args.min, args.max, "wavenumber")?;
    let (spectrum, provenance) = load_source(&args.source, quantity)?;

    let column = args.quantity.column_name();
    let rows = spectrum
        .samples
        .iter()
        .filter(|sample| range.contains(&sample.wavenumber_cm_inv))
        .map(|sample| vec![sample.wavenumber_cm_inv.to_string(), sample.value.to_string()])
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

fn load_source(source: &OsStr, quantity: Quantity) -> Result<(Spectrum, String), Box<dyn Error>> {
    match resolve_source(source, quantity)? {
        LidaSource::Remote(url) => {
            let spectrum = download_lida(&url, quantity)?;
            Ok((spectrum, url))
        }
        LidaSource::Local(path) => {
            let provenance = path.display().to_string();
            let spectrum = lida::read_path(&path, quantity)?;
            Ok((spectrum, provenance))
        }
    }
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
    let bytes = HttpClient::new()?.get_bytes(&url)?;
    lida::read(bytes.as_slice(), quantity).map_err(|error| format!("{url}: {error}").into())
}

#[cfg(test)]
mod tests {
    use std::env;
    use std::fs;
    use std::time::SystemTime;
    use std::time::UNIX_EPOCH;

    use spectre::database::lida::Quantity;

    use crate::args::LidaArgs;
    use crate::args::{LidaQuantity, OutputFormat};

    use super::{lida_filename_url, run};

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

    #[test]
    fn queries_local_lida_fixture_with_wavenumber_filter() {
        let unique = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let path = env::temp_dir().join(format!("spectre-lida-test-{unique}.txt"));
        fs::write(&path, "500.0\t0.01\n1000.0\t0.15\n1500.0\t0.25\n2500.0\t0.05\n").unwrap();

        let args = LidaArgs {
            quantity: LidaQuantity::Absorbance,
            source: path.as_os_str().to_owned(),
            min: Some(900.0),
            max: Some(1600.0),
        };
        let mut output = Vec::new();
        run(&args, OutputFormat::Tsv, &mut output).unwrap();
        fs::remove_file(&path).unwrap();

        let text = String::from_utf8(output).unwrap();
        assert_eq!(
            text,
            format!(
                "# source: LIDA ({})\n\
                 wavenumber_cm_inv\tabsorbance\n\
                 1000\t0.15\n\
                 1500\t0.25\n",
                path.display()
            )
        );
    }
}
