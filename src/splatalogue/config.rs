use std::time::Duration;

use url::Url;

pub struct Config {
    pub endpoint: Url,
    pub timeout: Duration,
    pub lines_limit: usize,
}

impl Default for Config {
    fn default() -> Self {
        Self {
            endpoint: Url::parse("https://splatalogue.online").unwrap(),
            timeout: Duration::from_mins(1),
            lines_limit: 1000,
        }
    }
}
