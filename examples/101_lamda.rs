//! Read a LAMDA file supplied on the command line.

use std::env;
use std::error::Error;

use spectre::database::lamda::LamdaData;

fn main() -> Result<(), Box<dyn Error>> {
    let path = env::args_os()
        .nth(1)
        .ok_or("usage: cargo run --example 101_lamda -- <LAMDA file>")?;
    let molecule = LamdaData::from_path(path)?;

    println!(
        "{}: {} levels, {} radiative transitions, {} collision partners",
        molecule.name,
        molecule.levels().len(),
        molecule.radset.len(),
        molecule.collsets.len(),
    );

    Ok(())
}
