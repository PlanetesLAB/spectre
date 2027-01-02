pub use planetes_ext::text::closest_matches;

pub fn format_did_you_mean(matches: &[&str]) -> Option<String> {
    if matches.is_empty() {
        None
    } else {
        Some(format!("did you mean: {}?", matches.join(", ")))
    }
}
