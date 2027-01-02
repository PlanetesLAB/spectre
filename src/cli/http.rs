use std::io;
use std::time::Duration;

use reqwest::redirect::Policy;
use reqwest::retry;
use reqwest::{Client, StatusCode};
use thiserror::Error;
use tokio::runtime::{Builder, Runtime};
use url::Url;

use crate::cli::cache::CacheConfig;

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
    cache: CacheConfig,
}

impl HttpClient {
    pub fn with_cache(cache: CacheConfig) -> Result<Self, HttpError> {
        let runtime = Builder::new_current_thread().enable_all().build()?;
        let client = Client::builder()
            .user_agent(concat!("spectre/", env!("CARGO_PKG_VERSION")))
            .connect_timeout(Duration::from_secs(10))
            .timeout(Duration::from_secs(45))
            .redirect(Policy::none())
            .retry(retry::never())
            .build()?;
        Ok(Self {
            runtime,
            client,
            cache,
        })
    }

    pub fn get_bytes(&self, url: &Url) -> Result<Vec<u8>, HttpError> {
        if let Some(cached) = self.cache.read("GET", url, &[]) {
            return Ok(cached);
        }
        let bytes = self.runtime.block_on(async {
            let response = self.client.get(url.clone()).send().await?;
            if !response.status().is_success() {
                return Err(HttpError::Status {
                    url: url.clone(),
                    status: response.status(),
                });
            }
            Ok(response.bytes().await?.to_vec())
        })?;
        self.cache.write("GET", url, &[], &bytes);
        Ok(bytes)
    }

    pub fn post_json_bytes(&self, url: &Url, body: Vec<u8>) -> Result<Vec<u8>, HttpError> {
        if let Some(cached) = self.cache.read("POST", url, &body) {
            return Ok(cached);
        }
        let cache_body = body.clone();
        let bytes = self.runtime.block_on(async {
            let response = self
                .client
                .post(url.clone())
                .header("Content-Type", "application/json")
                .body(body)
                .send()
                .await?;
            if !response.status().is_success() {
                return Err(HttpError::Status {
                    url: url.clone(),
                    status: response.status(),
                });
            }
            Ok(response.bytes().await?.to_vec())
        })?;
        self.cache.write("POST", url, &cache_body, &bytes);
        Ok(bytes)
    }

    /// Reads a response body while accepting the exact 1-byte-per-line EOF
    /// deficit produced when a server reports a CRLF Content-Length for an LF body.
    pub fn get_bytes_allowing_lf_deficit(&self, url: &Url) -> Result<Vec<u8>, HttpError> {
        if let Some(cached) = self.cache.read("GET", url, &[]) {
            return Ok(cached);
        }
        let bytes = self.runtime.block_on(async {
            let mut response = self.client.get(url.clone()).send().await?;
            if !response.status().is_success() {
                return Err(HttpError::Status {
                    url: url.clone(),
                    status: response.status(),
                });
            }
            let expected = response.content_length();
            let mut body = Vec::new();
            loop {
                match response.chunk().await {
                    Ok(Some(chunk)) => body.extend_from_slice(&chunk),
                    Ok(None) => return Ok(body),
                    Err(error) => {
                        let lines = body
                            .iter()
                            .fold(0_u64, |count, &byte| count + u64::from(byte == b'\n'));
                        let actual = body.len() as u64;
                        if (error.is_body() || error.is_decode())
                            && body.ends_with(b"\n")
                            && expected == Some(actual + lines)
                        {
                            return Ok(body);
                        }
                        return Err(HttpError::Request(error));
                    }
                }
            }
        })?;
        self.cache.write("GET", url, &[], &bytes);
        Ok(bytes)
    }
}
