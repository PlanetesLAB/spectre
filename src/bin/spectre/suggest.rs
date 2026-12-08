pub use planetes_ext::text::closest_matches;

pub fn format_did_you_mean(matches: &[&str]) -> Option<String> {
    if matches.is_empty() {
        None
    } else {
        Some(format!("did you mean: {}?", matches.join(", ")))
    }
}

#[cfg(test)]
mod tests {
    use super::{closest_matches, format_did_you_mean};

    #[test]
    fn ranks_closest_case_insensitive_matches() {
        let candidates = ["co", "13co", "c18o", "cs", "hco+", "so2@highT", "hcn"];
        assert_eq!(closest_matches("coo", candidates, 3), vec!["co", "c18o", "cs"]);
        assert_eq!(
            closest_matches("SO2@hight", candidates, 2),
            vec!["so2@highT"]
        );
        assert_eq!(
            format_did_you_mean(&["co", "13co"]).as_deref(),
            Some("did you mean: co, 13co?")
        );
        assert_eq!(format_did_you_mean(&[]), None);
    }

    #[test]
    fn omits_distant_unrelated_candidates() {
        let candidates = ["nh3", "h2o", "ch3oh"];
        assert_eq!(
            closest_matches("zzzzzzzz", candidates, 3),
            [] as [&str; 0]
        );
    }
}
