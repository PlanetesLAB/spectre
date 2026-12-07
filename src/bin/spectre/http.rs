use std::io;
use std::time::Duration;

use reqwest::{Client, StatusCode};
use reqwest::redirect::Policy;
use reqwest::retry;
use thiserror::Error;
use tokio::runtime::{Builder, Runtime};
use url::Url;

#[derive(Debug, Error)]
pub enum HttpError {
    #[error("{url}: HTTP {status}")]
    Status { url: Url, status: StatusCode },

    #[error(transparent)]
    Request(#[from] reqwest::Error),

    #[error(transparent)]
    Runtime(#[from] io::Error),
}

impl HttpError {
    pub const fn is_not_found(&self) -> bool {
        matches!(
            self,
            Self::Status {
                status: StatusCode::NOT_FOUND,
                ..
            }
        )
    }

    pub const fn is_missing_resource(&self) -> bool {
        matches!(
            self,
            Self::Status {
                status: StatusCode::NOT_FOUND | StatusCode::FOUND | StatusCode::MOVED_PERMANENTLY,
                ..
            }
        )
    }
}

pub struct HttpClient {
    runtime: Runtime,
    client: Client,
}

impl HttpClient {
    pub fn new() -> Result<Self, HttpError> {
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

    pub fn get_bytes(&self, url: &Url) -> Result<Vec<u8>, HttpError> {
        self.runtime.block_on(async {
            let response = self.client.get(url.clone()).send().await?;
            if !response.status().is_success() {
                return Err(HttpError::Status {
                    url: url.clone(),
                    status: response.status(),
                });
            }
            Ok(response.bytes().await?.to_vec())
        })
    }
}
