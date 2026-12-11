use std::env;
use std::fmt::Write as _;
use std::fs;
use std::path::PathBuf;
use std::sync::atomic::AtomicU64;
use std::sync::atomic::Ordering;
use std::time::{Duration, SystemTime};

use url::Url;

pub const DEFAULT_CACHE_TTL_SECS: u64 = 7 * 24 * 3600;

static TEMP_SEQ: AtomicU64 = AtomicU64::new(0);

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CacheMode {
    Enabled,
    Refresh,
    Disabled,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CacheConfig {
    mode: CacheMode,
    dir: Option<PathBuf>,
    ttl: Duration,
}

impl CacheConfig {
    pub fn from_cli(no_cache: bool, refresh: bool, ttl_secs: u64, dir: Option<PathBuf>) -> Self {
        let mode = if no_cache || ttl_secs == 0 {
            CacheMode::Disabled
        } else if refresh {
            CacheMode::Refresh
        } else {
            CacheMode::Enabled
        };
        let resolved_dir = if mode == CacheMode::Disabled {
            None
        } else {
            dir.or_else(default_cache_dir)
        };
        Self {
            mode: if resolved_dir.is_some() {
                mode
            } else {
                CacheMode::Disabled
            },
            dir: resolved_dir,
            ttl: Duration::from_secs(ttl_secs),
        }
    }

    #[cfg(test)]
    pub const fn disabled() -> Self {
        Self {
            mode: CacheMode::Disabled,
            dir: None,
            ttl: Duration::ZERO,
        }
    }

    pub fn read(&self, method: &str, url: &Url, body: &[u8]) -> Option<Vec<u8>> {
        if self.mode != CacheMode::Enabled || self.ttl.is_zero() {
            return None;
        }
        let path = self.entry_path(method, url, body)?;
        let metadata = fs::metadata(&path).ok()?;
        let modified = metadata.modified().ok()?;
        let age = SystemTime::now().duration_since(modified).ok()?;
        if age > self.ttl {
            return None;
        }
        fs::read(&path).ok()
    }

    pub fn write(&self, method: &str, url: &Url, body: &[u8], payload: &[u8]) {
        if self.mode == CacheMode::Disabled || self.ttl.is_zero() {
            return;
        }
        let Some(dir) = &self.dir else {
            return;
        };
        let Some(target) = self.entry_path(method, url, body) else {
            return;
        };
        if fs::create_dir_all(dir).is_err() {
            return;
        }
        let seq = TEMP_SEQ.fetch_add(1, Ordering::Relaxed);
        let tmp = dir.join(format!(".tmp.{}.{seq}", std::process::id()));
        if fs::write(&tmp, payload).is_err() {
            let _ = fs::remove_file(&tmp);
            return;
        }
        if fs::rename(&tmp, &target).is_err() {
            let _ = fs::remove_file(&tmp);
        }
    }

    fn entry_path(&self, method: &str, url: &Url, body: &[u8]) -> Option<PathBuf> {
        let dir = self.dir.as_ref()?;
        let key = cache_key(method, url, body);
        Some(dir.join(format!("{key}.bin")))
    }
}

fn default_cache_dir() -> Option<PathBuf> {
    if let Some(dir) = env::var_os("SPECTRE_CACHE_DIR")
        && !dir.is_empty()
    {
        return Some(PathBuf::from(dir));
    }
    if let Some(xdg) = env::var_os("XDG_CACHE_HOME")
        && !xdg.is_empty()
    {
        return Some(PathBuf::from(xdg).join("spectre"));
    }
    let home = env::var_os("HOME").filter(|h| !h.is_empty())?;
    let home_path = PathBuf::from(home);
    if cfg!(target_os = "macos") {
        Some(home_path.join("Library").join("Caches").join("spectre"))
    } else {
        Some(home_path.join(".cache").join("spectre"))
    }
}

fn cache_key(method: &str, url: &Url, body: &[u8]) -> String {
    let mut input = Vec::with_capacity(method.len() + url.as_str().len() + body.len() + 2);
    input.extend_from_slice(method.as_bytes());
    input.push(0);
    input.extend_from_slice(url.as_str().as_bytes());
    input.push(0);
    input.extend_from_slice(body);
    sha256_hex(&input)
}

const SHA256_K: [u32; 64] = [
    0x428a_2f98,
    0x7137_4491,
    0xb5c0_fbcf,
    0xe9b5_dba5,
    0x3956_c25b,
    0x59f1_11f1,
    0x923f_82a4,
    0xab1c_5ed5,
    0xd807_aa98,
    0x1283_5b01,
    0x2431_85be,
    0x550c_7dc3,
    0x72be_5d74,
    0x80de_b1fe,
    0x9bdc_06a7,
    0xc19b_f174,
    0xe49b_69c1,
    0xefbe_4786,
    0x0fc1_9dc6,
    0x240c_a1cc,
    0x2de9_2c6f,
    0x4a74_84aa,
    0x5cb0_a9dc,
    0x76f9_88da,
    0x983e_5152,
    0xa831_c66d,
    0xb003_27c8,
    0xbf59_7fc7,
    0xc6e0_0bf3,
    0xd5a7_9147,
    0x06ca_6351,
    0x1429_2967,
    0x27b7_0a85,
    0x2e1b_2138,
    0x4d2c_6dfc,
    0x5338_0d13,
    0x650a_7354,
    0x766a_0abb,
    0x81c2_c92e,
    0x9272_2c85,
    0xa2bf_e8a1,
    0xa81a_664b,
    0xc24b_8b70,
    0xc76c_51a3,
    0xd192_e819,
    0xd699_0624,
    0xf40e_3585,
    0x106a_a070,
    0x19a4_c116,
    0x1e37_6c08,
    0x2748_774c,
    0x34b0_bcb5,
    0x391c_0cb3,
    0x4ed8_aa4a,
    0x5b9c_ca4f,
    0x682e_6ff3,
    0x748f_82ee,
    0x78a5_636f,
    0x84c8_7814,
    0x8cc7_0208,
    0x90be_fffa,
    0xa450_6ceb,
    0xbef9_a3f7,
    0xc671_78f2,
];

/// Pure-Rust SHA-256 (FIPS 180-4) hex digest for deterministic, collision-free cache keys.
#[expect(
    clippy::many_single_char_names,
    reason = "standard FIPS 180-4 SHA-256 working variables a..h"
)]
fn sha256_hex(data: &[u8]) -> String {
    let mut state: [u32; 8] = [
        0x6a09_e667,
        0xbb67_ae85,
        0x3c6e_f372,
        0xa54f_f53a,
        0x510e_527f,
        0x9b05_688c,
        0x1f83_d9ab,
        0x5be0_cd19,
    ];

    let bit_len = (data.len() as u64).wrapping_mul(8);
    let mut padded = Vec::with_capacity((data.len() + 9).div_ceil(64) * 64);
    padded.extend_from_slice(data);
    padded.push(0x80);
    while padded.len() % 64 != 56 {
        padded.push(0);
    }
    padded.extend_from_slice(&bit_len.to_be_bytes());

    for chunk in padded.as_chunks::<64>().0 {
        let mut schedule = [0_u32; 64];
        for (i, word) in chunk.as_chunks::<4>().0.iter().enumerate() {
            schedule[i] = u32::from_be_bytes(*word);
        }
        for i in 16..64 {
            let s0 = schedule[i - 15].rotate_right(7)
                ^ schedule[i - 15].rotate_right(18)
                ^ (schedule[i - 15] >> 3);
            let s1 = schedule[i - 2].rotate_right(17)
                ^ schedule[i - 2].rotate_right(19)
                ^ (schedule[i - 2] >> 10);
            schedule[i] = schedule[i - 16]
                .wrapping_add(s0)
                .wrapping_add(schedule[i - 7])
                .wrapping_add(s1);
        }

        let [mut a, mut b, mut c, mut d, mut e, mut f, mut g, mut h] = state;
        for i in 0..64 {
            let s1 = e.rotate_right(6) ^ e.rotate_right(11) ^ e.rotate_right(25);
            let ch = (e & f) ^ ((!e) & g);
            let temp1 = h
                .wrapping_add(s1)
                .wrapping_add(ch)
                .wrapping_add(SHA256_K[i])
                .wrapping_add(schedule[i]);
            let s0 = a.rotate_right(2) ^ a.rotate_right(13) ^ a.rotate_right(22);
            let maj = (a & b) ^ (a & c) ^ (b & c);
            let temp2 = s0.wrapping_add(maj);

            h = g;
            g = f;
            f = e;
            e = d.wrapping_add(temp1);
            d = c;
            c = b;
            b = a;
            a = temp1.wrapping_add(temp2);
        }

        for (slot, delta) in state.iter_mut().zip([a, b, c, d, e, f, g, h]) {
            *slot = slot.wrapping_add(delta);
        }
    }

    let mut hex = String::with_capacity(64);
    for word in state {
        let _ = write!(&mut hex, "{word:08x}");
    }
    hex
}

#[cfg(test)]
mod tests {
    use std::env;
    use std::fs;
    use std::path::PathBuf;
    use std::sync::atomic::AtomicUsize;
    use std::sync::atomic::Ordering;
    use std::thread;
    use std::time::Duration;

    use url::Url;

    use super::CacheConfig;
    use super::sha256_hex;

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
        let short = CacheConfig {
            mode: super::CacheMode::Enabled,
            dir: Some(dir.clone()),
            ttl: Duration::from_millis(20),
        };
        short.write("GET", &url, &[], b"co-data");
        assert_eq!(
            short.read("GET", &url, &[]).as_deref(),
            Some(b"co-data".as_slice())
        );
        thread::sleep(Duration::from_millis(40));
        assert_eq!(short.read("GET", &url, &[]), None);

        let _ = fs::remove_dir_all(&dir);
    }
}
