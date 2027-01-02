//! Command-line queries for spectroscopic data.

#![allow(
    clippy::missing_errors_doc,
    clippy::missing_panics_doc,
    clippy::must_use_candidate
)]

pub mod args;
pub mod cache;
pub mod cat;
pub mod format;
pub mod hitran;
pub mod http;
pub mod lamda;
pub mod lida;
pub mod splatalogue;
pub mod suggest;

use std::error::Error;
use std::io;
use std::io::BufWriter;
use std::io::Write;

use clap::Parser;

use crate::cli::args::{Cli, QueryArgs};
use crate::cli::args::{Command, SourceCommand};
use crate::cli::cache::CacheConfig;

/// Parses command-line arguments and runs the requested spectroscopic query.
pub fn run() -> Result<(), Box<dyn Error>> {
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
