use std::fs;
use std::path::Path;
use std::str::FromStr;

use serde::{Deserialize, Serialize};

use crate::modulus::Modulus;

/// Algebraic structure of an `l_infty`-SIS / Module-SIS problem.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "kebab-case")]
pub enum LatticeKind {
    /// Unstructured `SIS_infty` over `Z_q`: `H in Z_q^{n x m}`.
    Unstructured { n: usize, m: usize },
    /// Negacyclic `Module-SIS_infty` over `R_q = Z_q[X]/(X^d + 1)`, with `[A | I_k]` in `R_q^{k x (l + k)}`.
    NegacyclicModule { ring_dim: usize, k: usize, l: usize },
}

impl LatticeKind {
    /// Number of modular parity-check equations `n`.
    #[inline]
    pub const fn n(&self) -> usize {
        match *self {
            Self::Unstructured { n, .. } => n,
            Self::NegacyclicModule { ring_dim, k, .. } => k * ring_dim,
        }
    }

    /// Ambient lattice dimension `m`.
    #[inline]
    pub const fn m(&self) -> usize {
        match *self {
            Self::Unstructured { m, .. } => m,
            Self::NegacyclicModule { ring_dim, k, l } => (k + l) * ring_dim,
        }
    }

    /// Cyclotomic ring dimension `d` (or `None` for unstructured lattices).
    #[inline]
    pub const fn ring_dim(&self) -> Option<usize> {
        match *self {
            Self::Unstructured { .. } => None,
            Self::NegacyclicModule { ring_dim, .. } => Some(ring_dim),
        }
    }
}

/// Target `l_infty` norm constraint: either uniform `[-s, s]^m` or asymmetric `([-s_z, s_z]^{m-n}, [-s_r, s_r]^n)`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "kebab-case")]
pub enum NormBound {
    Symmetric { s: i64 },
    Asymmetric { s_z: i64, s_r: i64 },
}

impl NormBound {
    #[inline]
    pub const fn bound_z(self) -> i64 {
        match self {
            Self::Symmetric { s } => s,
            Self::Asymmetric { s_z, .. } => s_z,
        }
    }

    #[inline]
    pub const fn bound_r(self) -> i64 {
        match self {
            Self::Symmetric { s } => s,
            Self::Asymmetric { s_r, .. } => s_r,
        }
    }

    /// Unified upper bound `zeta = max(s_z, s_r)` matching standard Dilithium estimator tables.
    #[inline]
    pub const fn unified(self) -> i64 {
        let sz = self.bound_z();
        let sr = self.bound_r();
        if sz >= sr {
            sz
        } else {
            sr
        }
    }

    /// Collapse an asymmetric bound to its unified `Symmetric { s: max(s_z, s_r) }` form.
    #[inline]
    pub const fn to_unified(self) -> Self {
        Self::Symmetric { s: self.unified() }
    }

    /// Diagonal rescaling weight `w_z = max(1, s_r / s_z)` for asymmetric targets.
    #[inline]
    pub fn diagonal_weight(self) -> f64 {
        (self.bound_r() as f64 / self.bound_z().max(1) as f64).max(1.0)
    }

    #[inline]
    pub const fn is_asymmetric(self) -> bool {
        self.bound_z() != self.bound_r()
    }
}

/// Sieve-sphere radius convention `R_0 = gamma_sl * l_1`.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum SieveSlack {
    /// Nominal Dilithium comparative convention (`gamma_sl = 1.0`).
    Nominal,
    /// Physical BDGL sieve sphere (`gamma_sl = sqrt(4/3) ~= 1.1547`).
    Physical,
    /// Explicit custom multiplicative slack factor.
    Custom(f64),
}

impl SieveSlack {
    pub const PHYSICAL_FACTOR: f64 = 1.154_700_538_379_251_5; // sqrt(4/3)

    #[inline]
    pub fn factor(self) -> f64 {
        match self {
            Self::Nominal => 1.0,
            Self::Physical => Self::PHYSICAL_FACTOR,
            Self::Custom(v) => v,
        }
    }

    pub fn label(self) -> String {
        match self {
            Self::Nominal => "1.0".into(),
            Self::Physical => "sqrt(4/3)".into(),
            Self::Custom(v) => format!("{v:.4}"),
        }
    }
}

impl FromStr for SieveSlack {
    type Err = String;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s.trim().to_ascii_lowercase().as_str() {
            "1" | "1.0" | "nominal" => Ok(Self::Nominal),
            "physical" | "phys" | "sqrt43" | "sqrt(4/3)" => Ok(Self::Physical),
            other => other
                .parse::<f64>()
                .ok()
                .filter(|v| v.is_finite() && *v > 0.0)
                .map(Self::Custom)
                .ok_or_else(|| {
                    format!("invalid slack '{s}'; expected 1.0, physical, or positive float")
                }),
        }
    }
}

/// Intermediate list memory cap for Split-Sieve optimization.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "kebab-case")]
pub enum RamBudget {
    /// `M_ell <= 2^{0.2075 * beta}` (at or below the leading-exponent sieve memory).
    Strict,
    /// `M_0 <= 2^{0.2075 * beta}`, `M_ell <= min(2^{max_eta * beta}, RAM_LE)` for `ell >= 1`.
    Expanded { max_eta: f64 },
    /// Bounded only by total runtime `T_tot` and the `V_beta` lattice-point cap.
    Unbounded,
}

impl RamBudget {
    pub const DEFAULT_EXPANDED: Self = Self::Expanded { max_eta: 0.240 };
}

/// Dimensions-for-free (D4f) preprocessing schedule.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum D4fModel {
    /// Zero dimensions for free (`f_BKZ = 0, f_s = 0`).
    None,
    /// Conservative sensitivity schedule (`f_BKZ ~= 0.69 * f_Ducas(beta)`, matching ZZQ26 Stage-1).
    Conservative,
    /// Standard Ducas (EUROCRYPT 2018) Stage-1 D4f (`f_BKZ = floor(ln(4/3) / (2 ln delta_beta))`).
    StandardDucas18,
}

impl FromStr for D4fModel {
    type Err = String;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s.trim().to_ascii_lowercase().as_str() {
            "none" | "0" | "off" => Ok(Self::None),
            "cons" | "conservative" | "zzq26" => Ok(Self::Conservative),
            "std" | "standard" | "ducas18" | "ducas" => Ok(Self::StandardDucas18),
            other => Err(format!(
                "invalid D4f model '{other}'; expected none, cons, or std"
            )),
        }
    }
}

/// High-level cryptographic primitive category for an `MSIS_infty` / `SIS_infty` scheme target.
#[derive(
    Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Default, Serialize, Deserialize,
)]
#[serde(rename_all = "kebab-case")]
pub enum SchemeCategory {
    /// Finalized cryptographic standard (e.g., NIST FIPS 204).
    Standard,
    /// Digital signature scheme (candidate or research).
    #[default]
    Signature,
    /// Threshold or multi-party signature profile.
    Threshold,
    /// Zero-knowledge proof system, folding scheme, or SNARK.
    ProofSystem,
    /// Commitment scheme or hash function.
    Commitment,
    /// Historical standardization parameter set retained for comparison.
    Historical,
}

impl SchemeCategory {
    #[inline]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Standard => "standard",
            Self::Signature => "signature",
            Self::Threshold => "threshold",
            Self::ProofSystem => "proof-system",
            Self::Commitment => "commitment",
            Self::Historical => "historical",
        }
    }
}

/// Canonical, TOML-serializable specification of an `SIS_infty` or `MSIS_infty` target.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ProblemSpec {
    pub id: String,
    #[serde(default = "default_suite")]
    pub suite: String,
    #[serde(default)]
    pub category: SchemeCategory,
    pub kind: LatticeKind,
    pub q: Modulus,
    pub bound: NormBound,
    #[serde(default = "default_true")]
    pub systematic: bool,
    #[serde(default = "default_seed")]
    pub seed: u64,
    #[serde(default)]
    pub source: String,
    #[serde(default)]
    pub notes: String,
}

fn default_suite() -> String {
    "custom".into()
}
fn default_true() -> bool {
    true
}
fn default_seed() -> u64 {
    42
}

impl ProblemSpec {
    #[inline]
    pub const fn n(&self) -> usize {
        self.kind.n()
    }

    #[inline]
    pub const fn m(&self) -> usize {
        self.kind.m()
    }

    #[inline]
    pub const fn a_cols(&self) -> usize {
        self.m().saturating_sub(self.n())
    }

    #[inline]
    pub const fn ring_dim(&self) -> Option<usize> {
        self.kind.ring_dim()
    }

    /// Coordinate-specific `l_infty` bound for index `j in 0..m`.
    #[inline]
    pub const fn bound_for_coord(&self, j: usize) -> i64 {
        if self.systematic && j < self.a_cols() {
            self.bound.bound_z()
        } else {
            self.bound.bound_r()
        }
    }

    /// Return a copy of this spec collapsed to its unified bound `zeta = max(s_z, s_r)`.
    pub fn with_unified_bound(&self) -> Self {
        let mut copy = self.clone();
        copy.bound = self.bound.to_unified();
        copy
    }

    /// Validate structural invariants (dimensions, positivity, systematic `m > n`).
    pub fn validate(&self) -> Result<(), String> {
        if self.n() == 0 || self.m() == 0 {
            return Err(format!("{}: dimensions must be positive", self.id));
        }
        if self.systematic && self.m() <= self.n() {
            return Err(format!(
                "{}: systematic H = [A | I_n] requires m ({}) > n ({})",
                self.id,
                self.m(),
                self.n()
            ));
        }
        if self.q.value() < 2 {
            return Err(format!("{}: modulus q must be >= 2", self.id));
        }
        if self.bound.bound_z() <= 0 || self.bound.bound_r() <= 0 {
            return Err(format!("{}: norm bounds must be positive", self.id));
        }
        Ok(())
    }

    pub fn from_toml_str(src: &str) -> Result<Self, String> {
        let spec: Self = toml::from_str(src).map_err(|e| format!("TOML parse error: {e}"))?;
        spec.validate()?;
        Ok(spec)
    }

    pub fn to_toml_string(&self) -> String {
        toml::to_string_pretty(self).expect("serialize ProblemSpec to TOML")
    }
}

/// Collection of `ProblemSpec` entries loaded from a TOML file (`[[targets]]`).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SpecBundle {
    pub targets: Vec<ProblemSpec>,
}

impl SpecBundle {
    pub fn from_toml_str(src: &str) -> Result<Self, String> {
        // Accept either a multi-target `[[targets]]` bundle or a single top-level ProblemSpec.
        if let Ok(bundle) = toml::from_str::<Self>(src) {
            for t in &bundle.targets {
                t.validate()?;
            }
            return Ok(bundle);
        }
        let single = ProblemSpec::from_toml_str(src)?;
        Ok(Self {
            targets: vec![single],
        })
    }

    pub fn from_toml_file(path: &Path) -> Result<Self, String> {
        let text = fs::read_to_string(path)
            .map_err(|e| format!("failed to read {}: {e}", path.display()))?;
        Self::from_toml_str(&text)
    }

    /// Load targets from either a single `.toml` file or a directory of `.toml` files
    /// (sorted deterministically by filename).
    pub fn from_path(path: &Path) -> Result<Self, String> {
        if path.is_file() {
            return Self::from_toml_file(path);
        }
        if !path.is_dir() {
            return Err(format!("spec path does not exist: {}", path.display()));
        }
        let mut files = Vec::new();
        let entries = fs::read_dir(path)
            .map_err(|e| format!("failed to read directory {}: {e}", path.display()))?;
        for entry in entries {
            let entry = entry.map_err(|e| format!("directory entry error: {e}"))?;
            let p = entry.path();
            if p.is_file() && p.extension().and_then(|s| s.to_str()) == Some("toml") {
                files.push(p);
            }
        }
        files.sort();
        if files.is_empty() {
            return Err(format!("no .toml spec files found in {}", path.display()));
        }
        let mut targets = Vec::new();
        let mut seen_ids = std::collections::BTreeSet::new();
        for file in files {
            let bundle =
                Self::from_toml_file(&file).map_err(|e| format!("in {}: {e}", file.display()))?;
            for t in bundle.targets {
                if !seen_ids.insert(t.id.clone()) {
                    return Err(format!(
                        "duplicate target id '{}' in {}",
                        t.id,
                        file.display()
                    ));
                }
                targets.push(t);
            }
        }
        Ok(Self { targets })
    }
}

const PRESET_FIPS204: &str = include_str!("../presets/fips204.toml");
const PRESET_THRESHOLD_MLDSA: &str = include_str!("../presets/threshold_mldsa.toml");
const PRESET_QBARRIER_HARD: &str = include_str!("../presets/qbarrier_hard.toml");
const PRESET_MLDSA_SCALED: &str = include_str!("../presets/mldsa_scaled.toml");

/// Named built-in TOML presets shipped with `msis-model`.
pub fn all_presets() -> &'static [&'static str] {
    &[
        "fips204",
        "threshold-mldsa",
        "qbarrier-hard",
        "mldsa-scaled",
    ]
}

/// Load a built-in TOML preset by name (or `"all"`).
pub fn load_preset(name: &str) -> Result<Vec<ProblemSpec>, String> {
    let parse = |raw: &str| SpecBundle::from_toml_str(raw).map(|b| b.targets);
    match name.trim() {
        "fips204" => parse(PRESET_FIPS204),
        "threshold-mldsa" | "threshold" => parse(PRESET_THRESHOLD_MLDSA),
        "qbarrier-hard" => parse(PRESET_QBARRIER_HARD),
        "mldsa-scaled" => parse(PRESET_MLDSA_SCALED),
        "all" => {
            let mut out = Vec::new();
            for p in all_presets() {
                out.extend(load_preset(p)?);
            }
            Ok(out)
        }
        other => Err(format!(
            "unknown preset '{other}'; available: {}",
            all_presets().join(", ")
        )),
    }
}
