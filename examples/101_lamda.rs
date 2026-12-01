//! Example of reading a LAMDA database

use spectre::database::lamda::LAMDAData;
use spectre::database::lamda::LAMDAError;

fn main() -> Result<(), LAMDAError> {
    let molecule = LAMDAData::from_path(
        "/Users/kmaitreys/Documents/PlanetesLAB/spectre/data/molecule_13co.inp",
    )?;

    println!("{molecule:?}");

    Ok(())
}
