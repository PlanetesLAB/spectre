use std::ffi::OsStr;
use std::path::Path;

use clap::Parser;
use spectre::cli::args::Cli;
use spectre::cli::args::nonnegative_range;
use spectre::cli::args::{
    CatFrequencyUnit, Command, LidaQuantity, OutputFormat, SourceCommand, SplatalogueUnit,
};

#[test]
fn parses_lida_query_with_format_and_bounds() {
    let cli = Cli::try_parse_from([
        "spectre",
        "query",
        "lida",
        "absorbance",
        "11_15.0K.txt",
        "--min",
        "1000",
        "--max",
        "2000",
        "--format",
        "tsv",
    ])
    .unwrap();

    let Command::Query(query) = cli.command;
    assert_eq!(query.format, OutputFormat::Tsv);
    let SourceCommand::Lida(args) = query.source else {
        panic!("expected LIDA subcommand");
    };
    assert_eq!(args.quantity, LidaQuantity::Absorbance);
    assert_eq!(args.source.as_deref(), Some(OsStr::new("11_15.0K.txt")));
    assert_eq!(args.min, Some(1000.0));
    assert_eq!(args.max, Some(2000.0));
    assert!(!args.catalog);
    assert_eq!(args.analogue, None);
}

#[test]
fn parses_lida_discovery_query() {
    let cli = Cli::try_parse_from([
        "spectre",
        "query",
        "lida",
        "n",
        "--analogue",
        "H2O",
        "--temp",
        "30",
    ])
    .unwrap();
    let Command::Query(query) = cli.command;
    let SourceCommand::Lida(args) = query.source else {
        panic!("expected LIDA subcommand");
    };
    assert_eq!(args.quantity, LidaQuantity::N);
    assert_eq!(args.source, None);
    assert_eq!(args.analogue.as_deref(), Some("H2O"));
    assert_eq!(args.temp, Some(30.0));
}

#[test]
fn parses_cdms_and_jpl_queries() {
    let cli = Cli::try_parse_from([
        "spectre", "query", "jpl", "28001", "--min", "115000", "--max", "116000",
    ])
    .unwrap();
    let Command::Query(query) = cli.command;
    assert_eq!(query.format, OutputFormat::Table);
    let SourceCommand::Jpl(jpl) = query.source else {
        panic!("expected JPL subcommand");
    };
    assert_eq!(jpl.source, "28001");
    assert_eq!(jpl.min, Some(115_000.0));
    assert_eq!(jpl.max, Some(116_000.0));

    let cli = Cli::try_parse_from([
        "spectre", "query", "cdms", "28503", "--unit", "cm-1", "--audit",
    ])
    .unwrap();
    let Command::Query(query) = cli.command;
    let SourceCommand::Cdms(cdms) = query.source else {
        panic!("expected CDMS subcommand");
    };
    assert_eq!(cdms.source, "28503");
    assert_eq!(cdms.unit, CatFrequencyUnit::CmInv);
    assert!(cdms.audit);
}

#[test]
fn parses_lamda_query_with_partners_and_save() {
    let cli = Cli::try_parse_from([
        "spectre",
        "query",
        "lamda",
        "co",
        "--min",
        "100",
        "--max",
        "350",
        "--partners",
        "--save",
        "co.dat",
    ])
    .unwrap();
    let Command::Query(query) = cli.command;
    let SourceCommand::Lamda(lamda) = query.source else {
        panic!("expected LAMDA subcommand");
    };
    assert_eq!(lamda.source, "co");
    assert_eq!(lamda.min, Some(100.0));
    assert_eq!(lamda.max, Some(350.0));
    assert!(lamda.partners);
    assert_eq!(lamda.save.as_deref(), Some(Path::new("co.dat")));
}

#[test]
fn parses_hitran_query_with_filters_and_save() {
    let cli = Cli::try_parse_from([
        "spectre",
        "query",
        "hitran",
        "5:1",
        "--min",
        "2140",
        "--max",
        "2150",
        "--molecule",
        "5",
        "--isotopologue",
        "1",
        "--min-intensity",
        "1e-22",
        "--save",
        "co.par",
    ])
    .unwrap();
    let Command::Query(query) = cli.command;
    let SourceCommand::Hitran(hitran) = query.source else {
        panic!("expected HITRAN subcommand");
    };
    assert_eq!(hitran.source, "5:1");
    assert_eq!(hitran.min, Some(2140.0));
    assert_eq!(hitran.max, Some(2150.0));
    assert_eq!(hitran.molecule, Some(5));
    assert_eq!(hitran.isotopologue, Some(1));
    assert_eq!(hitran.min_intensity, Some(1e-22));
    assert_eq!(hitran.save.as_deref(), Some(Path::new("co.par")));
}

#[test]
fn parses_splatalogue_query_with_species_and_linelists() {
    let cli = Cli::try_parse_from([
        "spectre",
        "query",
        "splatalogue",
        "--min",
        "115.2",
        "--max",
        "115.3",
        "--unit",
        "ghz",
        "--species",
        "CO",
        "--linelist",
        "cdms,jpl",
        "--known-only",
        "--limit",
        "50",
    ])
    .unwrap();
    let Command::Query(query) = cli.command;
    let SourceCommand::Splatalogue(splat) = query.source else {
        panic!("expected Splatalogue subcommand");
    };
    assert_eq!(splat.min, 115.2);
    assert_eq!(splat.max, 115.3);
    assert_eq!(splat.unit, SplatalogueUnit::Ghz);
    assert_eq!(splat.species.as_deref(), Some("CO"));
    assert_eq!(splat.linelist, vec!["cdms", "jpl"]);
    assert!(splat.known_only);
    assert_eq!(splat.limit, 50);
}

#[test]
fn validates_nonnegative_ranges() {
    assert_eq!(
        nonnegative_range(None, None, "wavenumber").unwrap(),
        0.0..=f64::INFINITY
    );
    assert_eq!(
        nonnegative_range(Some(500.0), Some(1500.0), "wavenumber").unwrap(),
        500.0..=1500.0
    );
    assert!(nonnegative_range(Some(-1.0), None, "wavenumber").is_err());
    assert!(nonnegative_range(Some(2000.0), Some(1000.0), "wavenumber").is_err());
    assert!(nonnegative_range(Some(f64::NAN), None, "wavenumber").is_err());
}

#[test]
fn parses_global_cache_controls_and_rejects_conflicting_flags() {
    let cli = Cli::try_parse_from([
        "spectre",
        "query",
        "lamda",
        "co",
        "--refresh",
        "--cache-ttl",
        "3600",
        "--cache-dir",
        "/tmp/spectre-cache",
    ])
    .unwrap();
    let Command::Query(query) = cli.command;
    assert!(!query.no_cache);
    assert!(query.refresh);
    assert_eq!(query.cache_ttl, 3600);
    assert_eq!(
        query.cache_dir.as_deref(),
        Some(Path::new("/tmp/spectre-cache"))
    );

    let no_cache = Cli::try_parse_from(["spectre", "query", "--no-cache", "jpl", "28001"]).unwrap();
    let Command::Query(query) = no_cache.command;
    assert!(query.no_cache);
    assert!(!query.refresh);

    assert!(
        Cli::try_parse_from(["spectre", "query", "--no-cache", "--refresh", "lamda", "co"])
            .is_err()
    );
}
