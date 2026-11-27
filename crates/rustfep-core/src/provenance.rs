//! Split science/protocol provenance hashing (PANDAFEP Decision D9).
//!
//! Ensures two FEP results are only compared when their code hash and science config
//! hash match, while allowing protocol differences (e.g. fixed vs adaptive lambda schedule).

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use crate::error::{FepError, Result};

/// Keys that belong strictly to the sampling/estimator protocol (may vary between
/// fixed and adaptive comparisons without invalidating science comparability).
pub const PROTOCOL_KEYS: &[&str] = &[
    "lambdas",
    "coul_lambdas",
    "vdw_lambdas",
    "n_windows",
    "n_steps",
    "production_ps",
    "equilibration_ps",
    "adaptive",
    "n_bootstrap",
    "bootstrap_seed",
    "replex",
    "awh",
    "estimator",
];

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ProvenanceStamp {
    pub engine: String,
    pub engine_version: String,
    pub code_hash: String,
    pub science_config: BTreeMap<String, String>,
    pub protocol_config: BTreeMap<String, String>,
    pub science_hash: String,
    pub protocol_hash: String,
    pub platform: String,
}

impl ProvenanceStamp {
    /// Build a provenance stamp, partitioning `config` into science vs protocol keys
    /// (unknown keys default conservatively to `science`, matching D9).
    pub fn build(
        code_hash: impl Into<String>,
        science_config: BTreeMap<String, String>,
        protocol_config: BTreeMap<String, String>,
    ) -> Result<Self> {
        for k in protocol_config.keys() {
            if science_config.contains_key(k) {
                return Err(FepError::InvalidInput(format!(
                    "provenance violation: protocol key '{k}' collides with science config"
                )));
            }
            if !PROTOCOL_KEYS.contains(&k.as_str()) {
                return Err(FepError::InvalidInput(format!(
                    "provenance violation: unknown key '{k}' must live in science_config, not protocol_config"
                )));
            }
        }
        let science_hash = fnv_sha_fingerprint(&science_config);
        let protocol_hash = fnv_sha_fingerprint(&protocol_config);
        Ok(Self {
            engine: "RustFEP".to_string(),
            engine_version: env!("CARGO_PKG_VERSION").to_string(),
            code_hash: code_hash.into(),
            science_config,
            protocol_config,
            science_hash,
            protocol_hash,
            platform: format!("{}-{}", std::env::consts::OS, std::env::consts::ARCH),
        })
    }

    /// Recompute hashes from stored configs to verify the stamp was not tampered with.
    pub fn verify(&self) -> Result<()> {
        let s = fnv_sha_fingerprint(&self.science_config);
        let p = fnv_sha_fingerprint(&self.protocol_config);
        if s != self.science_hash || p != self.protocol_hash {
            return Err(FepError::InvalidInput(
                "provenance stamp verification failed: stored hash does not match config"
                    .to_string(),
            ));
        }
        Ok(())
    }

    /// Assert two results are scientifically comparable (same code + same science hash).
    pub fn assert_comparable(&self, other: &Self) -> Result<()> {
        self.verify()?;
        other.verify()?;
        if self.code_hash != other.code_hash {
            return Err(FepError::InvalidInput(format!(
                "incomparable results: code_hash mismatch ({} vs {})",
                self.code_hash, other.code_hash
            )));
        }
        if self.science_hash != other.science_hash {
            return Err(FepError::InvalidInput(format!(
                "incomparable results: science_hash mismatch ({} vs {})",
                self.science_hash, other.science_hash
            )));
        }
        Ok(())
    }
}

/// Deterministic 128-bit double-FNV1a canonical fingerprint of a sorted key-value map.
fn fnv_sha_fingerprint(map: &BTreeMap<String, String>) -> String {
    let mut h1: u64 = 0xcbf2_9ce4_8422_2325;
    let mut h2: u64 = 0x8422_2325_cbf2_9ce4;
    for (k, v) in map {
        for &b in k.as_bytes().iter().chain(b"=").chain(v.as_bytes()).chain(b"\n") {
            h1 ^= b as u64;
            h1 = h1.wrapping_mul(0x0000_0100_0000_01b3);
            h2 = h2.wrapping_mul(0x0000_0100_0000_01b3) ^ (b as u64);
        }
    }
    format!("{h1:016x}{h2:016x}")
}
