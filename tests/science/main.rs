#![allow(clippy::cast_precision_loss)]
#![allow(clippy::float_cmp)]
#![allow(clippy::many_single_char_names)]
#![allow(clippy::too_many_lines)]

mod beam;
mod cube;
mod psf;
mod spectrum;

pub(crate) const fn usize_to_f64(n: usize) -> f64 {
    n as f64
}
