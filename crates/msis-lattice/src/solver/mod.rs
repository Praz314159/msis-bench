mod coprime_code;
mod irls_bkz;
mod passive_split_sieve;
mod plain_bkz;
mod spherical_split_sieve;

pub use coprime_code::{
    coprime_code_sublattice_basis, count_trivial_q_basis_rows, extended_hamming_parity_check,
    random_coprime_parity_check, CoprimeCodeConfig, CoprimeCodeSolver,
};
pub use irls_bkz::IrlsBkzSolver;
pub use passive_split_sieve::{
    passive_merge_level, MergeLevelParams, PassiveSplitSieveConfig, PassiveSplitSieveSolver,
};
pub use plain_bkz::PlainBkzSolver;
pub use spherical_split_sieve::{
    spherical_merge_level, SphericalMergeLevelParams, SphericalSplitSieveConfig,
    SphericalSplitSieveSolver,
};

use msis_model::{FullVec, SisInstance, VerifiedSolution, Zone1Residue, Zone2Vec};
use serde::{Deserialize, Serialize};

/// Shared execution budget passed to every `SisSolver`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SolverConfig {
    pub time_budget_ms: u64,
    pub max_blocksize: usize,
    pub seed: u64,
    pub sub_m: Option<usize>,
}

impl Default for SolverConfig {
    fn default() -> Self {
        Self {
            time_budget_ms: 10_000,
            max_blocksize: 18,
            seed: 42,
            sub_m: None,
        }
    }
}

/// Standardized telemetry returned by every solver.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct SolveStats {
    pub wall_ms: u64,
    pub svp_calls: u64,
    pub max_blocksize_used: usize,
    pub iterations: u64,
    pub q_plateau_len: Option<usize>,
    pub notes: String,
}

/// Outcome of running a solver on an instance.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SolveOutcome {
    pub solver: String,
    /// Proof-carrying valid solution (populated iff `inst.verify` succeeded).
    pub verified: Option<VerifiedSolution>,
    /// Best (smallest `l_infty`) nonzero kernel vector encountered, even if `> s`.
    pub best_vector: Option<FullVec>,
    pub best_linf: i64,
    pub best_l2: f64,
    pub stats: SolveStats,
}

/// Core pluggable trait for concrete `MSIS_infty` / `SIS_infty` solvers.
pub trait SisSolver: Send + Sync {
    fn name(&self) -> &str;
    fn solve(&self, inst: &SisInstance, cfg: &SolverConfig) -> SolveOutcome;
}

/// Typed Zone-2 vector + Zone-1 residue entry used by Split-Sieve solvers.
#[derive(Debug, Clone)]
pub struct SplitSieveEntry {
    pub v_z2: Zone2Vec,
    pub u_z1: Zone1Residue,
    pub norm2: f64,
}

/// Build the base `L_0` entry list from an unsigned GaussSieve pool inside `Lambda_2`.
pub fn build_base_entries(
    inst: &SisInstance,
    k1: usize,
    raw_pool: Vec<Vec<i64>>,
) -> Vec<SplitSieveEntry> {
    raw_pool
        .into_iter()
        .filter_map(|coords| {
            let v_z2 = Zone2Vec::from_canonical(coords);
            let norm2 = v_z2.l2();
            if norm2 < 1e-6 {
                return None;
            }
            let u_z1 = inst.zone1_residue(&v_z2, k1);
            Some(SplitSieveEntry { v_z2, u_z1, norm2 })
        })
        .collect()
}

/// Shared tracker for the best verified/unverified kernel candidate encountered during a solve.
pub(crate) struct BestCandidate {
    pub(crate) verified: Option<VerifiedSolution>,
    pub(crate) best_vector: Option<FullVec>,
    pub(crate) best_linf: i64,
    pub(crate) best_l2: f64,
}

impl Default for BestCandidate {
    fn default() -> Self {
        Self {
            verified: None,
            best_vector: None,
            best_linf: i64::MAX,
            best_l2: f64::INFINITY,
        }
    }
}

impl BestCandidate {
    /// Inspect a full-length candidate vector, keeping the smallest `l_infty` (tie-broken by `l_2`)
    /// and optionally upgrading `verified` whenever a strictly shorter valid witness is found.
    pub(crate) fn inspect(
        &mut self,
        inst: &SisInstance,
        cand: FullVec,
        upgrade_verified: bool,
    ) -> bool {
        let (rep, sol) = inst.verify(&cand);
        if !rep.modular_ok {
            return false;
        }
        if rep.linf < self.best_linf || (rep.linf == self.best_linf && rep.l2 < self.best_l2) {
            self.best_linf = rep.linf;
            self.best_l2 = rep.l2;
            self.best_vector = Some(cand);
        }
        if let Some(vs) = sol {
            let should_store = match &self.verified {
                None => true,
                Some(prev) if upgrade_verified => {
                    rep.linf < prev.report().linf
                        || (rep.linf == prev.report().linf && rep.l2 < prev.report().l2)
                }
                Some(_) => false,
            };
            if should_store {
                self.verified = Some(vs);
            }
            return true;
        }
        false
    }

    /// Pad a `sub_m`-length candidate row to full length `m`, center modulo `q`, and inspect.
    pub(crate) fn inspect_sub_slice(
        &mut self,
        inst: &SisInstance,
        raw: &[i64],
        sub_m: usize,
        upgrade_verified: bool,
    ) -> bool {
        let q = inst.modulus();
        let mut coords = vec![0i64; inst.spec().m()];
        coords[..sub_m].copy_from_slice(raw);
        q.center_slice(&mut coords);
        if !q.is_nontrivial(&coords) {
            return false;
        }
        self.inspect(inst, FullVec::new(coords), upgrade_verified)
    }
}
