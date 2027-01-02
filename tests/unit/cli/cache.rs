use std::env;
use std::fs;
use std::path::PathBuf;
use std::sync::atomic::AtomicUsize;
use std::sync::atomic::Ordering;
use std::thread;
use std::time::Duration;

use url::Url;

use spectre::cli::cache::CacheConfig;
use spectre::cli::cache::sha256_hex;

static DIR_COUNTER: AtomicUsize = AtomicUsize::new(0);

fn temp_cache_dir(label: &str) -> PathBuf {
    let id = DIR_COUNTER.fetch_add(1, Ordering::Relaxed);
    env::temp_dir().join(format!(
        "spectre_cache_test_{label}_{}_{id}",
        std::process::id()
    ))
}

#[test]
fn matches_fips_180_4_sha256_test_vectors() {
    assert_eq!(
        sha256_hex(b""),
        "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"
    );
    assert_eq!(
        sha256_hex(b"abc"),
        "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
    );
    assert_eq!(
        sha256_hex(b"abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq"),
        "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1"
    );
}

#[test]
fn caches_by_method_url_and_payload_and_respects_refresh_and_disabled() {
    let dir = temp_cache_dir("keys");
    let enabled = CacheConfig::from_cli(false, false, 600, Some(dir.clone()));
    let url = Url::parse("https://splatalogue.online/c_export.php").unwrap();

    assert_eq!(enabled.read("POST", &url, b"{\"species\":1}"), None);
    enabled.write("POST", &url, b"{\"species\":1}", b"payload-1");
    enabled.write("POST", &url, b"{\"species\":2}", b"payload-2");
    enabled.write("GET", &url, b"{\"species\":1}", b"payload-get");

    assert_eq!(
        enabled.read("POST", &url, b"{\"species\":1}").as_deref(),
        Some(b"payload-1".as_slice())
    );
    assert_eq!(
        enabled.read("POST", &url, b"{\"species\":2}").as_deref(),
        Some(b"payload-2".as_slice())
    );
    assert_eq!(
        enabled.read("GET", &url, b"{\"species\":1}").as_deref(),
        Some(b"payload-get".as_slice())
    );

    // Refresh bypasses read and overwrites stored value.
    let refresh = CacheConfig::from_cli(false, true, 600, Some(dir.clone()));
    assert_eq!(refresh.read("POST", &url, b"{\"species\":1}"), None);
    refresh.write("POST", &url, b"{\"species\":1}", b"payload-1-fresh");
    assert_eq!(
        enabled.read("POST", &url, b"{\"species\":1}").as_deref(),
        Some(b"payload-1-fresh".as_slice())
    );

    // Disabled neither reads nor writes.
    let disabled = CacheConfig::from_cli(true, false, 600, Some(dir.clone()));
    assert_eq!(disabled.read("POST", &url, b"{\"species\":1}"), None);
    disabled.write("POST", &url, b"{\"species\":3}", b"ignored");
    assert_eq!(enabled.read("POST", &url, b"{\"species\":3}"), None);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn expires_entries_past_ttl() {
    let dir = temp_cache_dir("ttl");
    let url = Url::parse("https://home.strw.leidenuniv.nl/~moldata/datafiles/co.dat").unwrap();
    let short = CacheConfig::with_ttl(dir.clone(), Duration::from_millis(20));
    short.write("GET", &url, &[], b"co-data");
    assert_eq!(
        short.read("GET", &url, &[]).as_deref(),
        Some(b"co-data".as_slice())
    );
    thread::sleep(Duration::from_millis(40));
    assert_eq!(short.read("GET", &url, &[]), None);

    let _ = fs::remove_dir_all(&dir);
}
