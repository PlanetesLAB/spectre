# Installation and features

`spectre` targets Rust edition 2024 and is distributed as a library crate with an optional command-line binary.

## Cargo features

Two Cargo features control native library linking and CLI dependencies:

| Feature | Default | Purpose |
| :--- | :--- | :--- |
| `fitsio-src` | Enabled | Compiles and statically links bundled `cfitsio` from source for self-contained builds without system C libraries. |
| `cli` | Disabled | Enables `clap`, `reqwest`, `serde`, `serde_json`, `tokio`, and `url` to build the `spectre` query binary. |

To depend on `spectre` as a library with the bundled `cfitsio` build:

```toml
[dependencies]
spectre = { git = "https://github.com/PlanetesLAB/spectre.git", tag = "v2.0.0" }
```

When a system `cfitsio` installation is already available (for example via Homebrew or an HPC module), disable default features to link dynamically and avoid rebuilding `cfitsio`:

```toml
[dependencies]
spectre = { git = "https://github.com/PlanetesLAB/spectre.git", tag = "v2.0.0", default-features = false }
```

## Building the `spectre` CLI

The `spectre` binary requires the `cli` feature:

```sh
cargo install --git https://github.com/PlanetesLAB/spectre.git --tag v2.0.0 --features cli
```

Inside a local checkout, run the CLI directly with `cargo run --features cli -- query ...`, or add `--no-default-features --features cli` to link against a system `cfitsio` library.
