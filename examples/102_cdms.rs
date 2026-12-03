//! Read a published CDMS catalog whose frequencies are in MHz.

use std::env;
use std::error::Error;

use spectre::database::cdms;
use spectre::database::cdms::FrequencyUnit;

fn main() -> Result<(), Box<dyn Error>> {
    let path = env::args_os()
        .nth(1)
        .ok_or("usage: cargo run --example 102_cdms -- <CDMS catalog in MHz>")?;
    let catalog = cdms::read_path(path, FrequencyUnit::Megahertz)?;

    println!("{} transitions", catalog.len());
    if let Some(line) = catalog.first() {
        println!(
            "First line: tag {:06}, {:.4} MHz, E_lower = {:.4} cm^-1",
            line.species_tag(),
            line.frequency_mhz(),
            line.lower_energy.as_wavenumber_cm_inv(),
        );
    }

    Ok(())
}
