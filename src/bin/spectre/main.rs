//! Command-line queries for spectroscopic data.

mod args;
mod cache;
mod cat;
mod format;
mod hitran;
mod http;
mod lamda;
mod lida;
mod splatalogue;
mod suggest;

use std::error::Error;
use std::io;
use std::io::BufWriter;
use std::io::Write;
use std::process::ExitCode;

use clap::Parser;

use crate::args::{Cli, QueryArgs};
use crate::args::{Command, SourceCommand};
use crate::cache::CacheConfig;

fn main() -> ExitCode {
    match run() {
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

fn run() -> Result<(), Box<dyn Error>> {
    let cli = Cli::parse();
    let mut output = BufWriter::new(io::stdout().lock());
    match cli.command {
        Command::Query(QueryArgs {
            format,
            no_cache,
            refresh,
            cache_ttl,
            cache_dir,
            source,
        }) => {
            let cache = CacheConfig::from_cli(no_cache, refresh, cache_ttl, cache_dir);
            match source {
                SourceCommand::Cdms(args) => cat::run_cdms(&args, format, &cache, &mut output)?,
                SourceCommand::Hitran(args) => hitran::run(&args, format, &cache, &mut output)?,
                SourceCommand::Jpl(args) => cat::run_jpl(&args, format, &cache, &mut output)?,
                SourceCommand::Lamda(args) => lamda::run(&args, format, &cache, &mut output)?,
                SourceCommand::Lida(args) => lida::run(&args, format, &cache, &mut output)?,
                SourceCommand::Splatalogue(args) => {
                    splatalogue::run(&args, format, &cache, &mut output)?;
                }
            }
        }
    }
    output.flush()?;
    Ok(())
}
