pub fn closest_matches<'a>(
    query: &str,
    candidates: impl IntoIterator<Item = &'a str>,
    limit: usize,
) -> Vec<&'a str> {
    if query.is_empty() || limit == 0 {
        return Vec::new();
    }
    let query_lower = query.to_ascii_lowercase();
    let max_distance = (query_lower.len() / 2).max(2);

    let mut scored: Vec<(usize, &str)> = candidates
        .into_iter()
        .filter_map(|candidate| {
            let cand_lower = candidate.to_ascii_lowercase();
            let dist = levenshtein(&query_lower, &cand_lower);
            (dist <= max_distance || cand_lower.contains(&query_lower)).then_some((dist, candidate))
        })
        .collect();

    scored.sort_by(|(dist_a, name_a), (dist_b, name_b)| {
        dist_a.cmp(dist_b).then_with(|| name_a.cmp(name_b))
    });
    scored.dedup_by(|(_, a), (_, b)| a == b);
    scored
        .into_iter()
        .take(limit)
        .map(|(_, name)| name)
        .collect()
}

pub fn format_did_you_mean(matches: &[&str]) -> Option<String> {
    if matches.is_empty() {
        None
    } else {
        Some(format!("did you mean: {}?", matches.join(", ")))
    }
}

fn levenshtein(left: &str, right: &str) -> usize {
    let left_bytes = left.as_bytes();
    let right_bytes = right.as_bytes();
    let mut prev: Vec<usize> = (0..=right_bytes.len()).collect();
    let mut curr = vec![0; right_bytes.len() + 1];

    for (i, &lb) in left_bytes.iter().enumerate() {
        curr[0] = i + 1;
        for (j, &rb) in right_bytes.iter().enumerate() {
            let cost = usize::from(lb != rb);
            curr[j + 1] = (prev[j + 1] + 1)
                .min(curr[j] + 1)
                .min(prev[j] + cost);
        }
        prev.copy_from_slice(&curr);
    }
    prev[right_bytes.len()]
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
