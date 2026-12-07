use std::error::Error;
use std::time::Duration;

use reqwest::Client;
use reqwest::redirect::Policy;
use reqwest::retry;
use tokio::runtime::{Builder, Runtime};
use url::Url;

pub struct HttpClient {
    runtime: Runtime,
    client: Client,
}

impl HttpClient {
    pub fn new() -> Result<Self, Box<dyn Error>> {
        let runtime = Builder::new_current_thread().enable_all().build()?;
        let client = Client::builder()
            .user_agent(concat!("spectre/", env!("CARGO_PKG_VERSION")))
            .connect_timeout(Duration::from_secs(10))
            .timeout(Duration::from_secs(45))
            .redirect(Policy::none())
            .retry(retry::never())
            .build()?;
        Ok(Self { runtime, client })
    }

    pub fn get_bytes(&self, url: &Url) -> Result<Vec<u8>, Box<dyn Error>> {
        self.runtime.block_on(async {
            let response = self.client.get(url.clone()).send().await?;
            if !response.status().is_success() {
                return Err(format!("{url}: HTTP {}", response.status()).into());
            }
            Ok(response.bytes().await?.to_vec())
        })
    }
}
