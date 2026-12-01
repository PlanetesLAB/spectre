use reqwest::Client;
use url::UrlQuery;

use crate::splatalogue::config::Config;

pub struct SplatalogueClient {
    pub http: Client,
    pub config: Config,
}

impl SplatalogueClient {
    // pub async fn query_lines(&self, query: &UrlQuery) -> Result<Table, Error> {
    //     let url = self.config.endpoint.join(&query.to_string())?;
    //     let response = self.http.get(url).send().await?;
    //     let body = response.text().await?;
    //     todo!()
    // }
}
