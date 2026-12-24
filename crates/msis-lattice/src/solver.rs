use std::collections::{BTreeMap, HashSet};
use std::time::Instant;

use msis_estimate::theoretical_zshape_log2_profile;
use msis_model::{
    dot_i64_f64, l2_norm, FullVec, SisInstance, VerifiedSolution, Zone1Residue, Zone2Vec,
};
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha20Rng;
use serde::{Deserialize, Serialize};

use crate::bkz::{bkz_reduce, BkzParams};
use crate::gso::GsoState;
use crate::sieve::gauss_sieve_sublattice;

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

/// Plain `l_2` BKZ-`beta` + optional GaussSieve single-vector baseline (`L = 1`).
#[derive(Debug, Clone, Copy, Default)]
pub struct PlainBkzSolver {
    pub with_sieve_pool: usize,
}

impl SisSolver for PlainBkzSolver {
    fn name(&self) -> &str {
        if self.with_sieve_pool > 0 {
            "bkz-sieve"
        } else {
            "bkz-l2"
        }
    }

    fn solve(&self, inst: &SisInstance, cfg: &SolverConfig) -> SolveOutcome {
        let t0 = Instant::now();
        let q = inst.modulus();
        let basis = inst.qary_lattice_basis(cfg.sub_m);
        let sub_m = basis.cols();
        let mut gso = GsoState::new(basis, None);

        let bkz_rep = bkz_reduce(
            &mut gso,
            &BkzParams {
                delta: 0.99,
                max_blocksize: cfg.max_blocksize,
                max_tours_per_beta: 6,
                max_enum_nodes: 2_000_000,
                time_budget_ms: cfg.time_budget_ms,
                target_s: Some(inst.spec().bound.bound_r()),
            },
        );
        let q_plat = gso.q_plateau_len(q);

        let mut best_vec: Option<FullVec> = None;
        let mut best_linf = i64::MAX;
        let mut best_l2 = f64::INFINITY;
        let mut verified: Option<VerifiedSolution> = None;

        let inspect_slice = |raw: &[i64],
                             best_vec: &mut Option<FullVec>,
                             best_linf: &mut i64,
                             best_l2: &mut f64,
                             verified: &mut Option<VerifiedSolution>| {
            let mut coords = vec![0i64; inst.spec().m()];
            coords[..sub_m].copy_from_slice(raw);
            q.center_slice(&mut coords);
            if !q.is_nontrivial(&coords) {
                return;
            }
            let cand = FullVec::new(coords);
            let (rep, sol) = inst.verify(&cand);
            if !rep.modular_ok {
                return;
            }
            if rep.linf < *best_linf || (rep.linf == *best_linf && rep.l2 < *best_l2) {
                *best_linf = rep.linf;
                *best_l2 = rep.l2;
                *best_vec = Some(cand);
            }
            if verified.is_none() && sol.is_some() {
                *verified = sol;
            }
        };

        for row in gso.basis.row_iter() {
            inspect_slice(
                row,
                &mut best_vec,
                &mut best_linf,
                &mut best_l2,
                &mut verified,
            );
        }
        if let Some(ref bv) = bkz_rep.best_vec {
            inspect_slice(
                bv,
                &mut best_vec,
                &mut best_linf,
                &mut best_l2,
                &mut verified,
            );
        }

        if self.with_sieve_pool > 0 && verified.is_none() {
            let beta_sub = (sub_m / 4).clamp(16, 36).min(sub_m);
            let start = q_plat.min(sub_m.saturating_sub(beta_sub));
            let end = (start + beta_sub).min(sub_m);
            let mut rng = ChaCha20Rng::seed_from_u64(cfg.seed ^ 0xB425_1E7E);
            let pool = gauss_sieve_sublattice(
                &gso,
                start,
                end,
                self.with_sieve_pool,
                self.with_sieve_pool * 2,
                &mut rng,
            );
            for v in &pool {
                inspect_slice(
                    v,
                    &mut best_vec,
                    &mut best_linf,
                    &mut best_l2,
                    &mut verified,
                );
            }
        }

        SolveOutcome {
            solver: self.name().into(),
            verified,
            best_vector: best_vec,
            best_linf,
            best_l2,
            stats: SolveStats {
                wall_ms: t0.elapsed().as_millis() as u64,
                svp_calls: bkz_rep.svp_calls,
                max_blocksize_used: bkz_rep.max_beta_reached,
                iterations: bkz_rep.tours,
                q_plateau_len: Some(q_plat),
                notes: format!("sub_m={sub_m}, q_plateau={q_plat}"),
            },
        }
    }
}

/// Iteratively reweighted `l_2`-BKZ baseline (`IRLS-BKZ`) that penalizes spike coordinates
/// between BKZ passes by adjusting the diagonal metric `W = diag(w_j)`.
#[derive(Debug, Clone)]
pub struct IrlsBkzSolver {
    pub rounds: usize,
    pub p_exp: f64,
}

impl Default for IrlsBkzSolver {
    fn default() -> Self {
        Self {
            rounds: 4,
            p_exp: 4.0,
        }
    }
}

impl SisSolver for IrlsBkzSolver {
    fn name(&self) -> &str {
        "irls-bkz"
    }

    fn solve(&self, inst: &SisInstance, cfg: &SolverConfig) -> SolveOutcome {
        let t0 = Instant::now();
        let q = inst.modulus();
        let basis = inst.qary_lattice_basis(cfg.sub_m);
        let sub_m = basis.cols();
        let mut gso = GsoState::new(basis, None);

        let per_round_ms = (cfg.time_budget_ms / (self.rounds.max(1) as u64)).max(200);
        let mut total_svp = 0u64;
        let mut max_beta = 0usize;
        let mut best_vec: Option<FullVec> = None;
        let mut best_linf = i64::MAX;
        let mut best_l2 = f64::INFINITY;
        let mut verified: Option<VerifiedSolution> = None;

        for round in 0..self.rounds.max(1) {
            let rep = bkz_reduce(
                &mut gso,
                &BkzParams {
                    delta: 0.99,
                    max_blocksize: cfg.max_blocksize,
                    max_tours_per_beta: 4,
                    max_enum_nodes: 1_500_000,
                    time_budget_ms: per_round_ms,
                    target_s: Some(inst.spec().bound.bound_r()),
                },
            );
            total_svp += rep.svp_calls;
            max_beta = max_beta.max(rep.max_beta_reached);

            let mut spike_acc = vec![1.0f64; sub_m];
            let mut counted = 0usize;
            for row in gso.basis.row_iter() {
                let mut coords = vec![0i64; inst.spec().m()];
                coords[..sub_m].copy_from_slice(row);
                q.center_slice(&mut coords);
                if !q.is_nontrivial(&coords) {
                    continue;
                }
                let cand = FullVec::new(coords);
                let (vrep, sol) = inst.verify(&cand);
                if vrep.modular_ok {
                    if vrep.linf < best_linf || (vrep.linf == best_linf && vrep.l2 < best_l2) {
                        best_linf = vrep.linf;
                        best_l2 = vrep.l2;
                        best_vec = Some(cand.clone());
                    }
                    if verified.is_none() && sol.is_some() {
                        verified = sol;
                    }
                    if counted < 12 {
                        let s_scale = (inst.spec().bound.bound_r().max(1)) as f64;
                        for (j, &c) in cand.as_slice()[..sub_m].iter().enumerate() {
                            spike_acc[j] += ((c.abs() as f64) / s_scale).powf(self.p_exp - 2.0);
                        }
                        counted += 1;
                    }
                }
            }
            if verified.is_some() || round + 1 >= self.rounds {
                break;
            }
            let mean_w = spike_acc.iter().sum::<f64>() / (sub_m as f64);
            let weights: Vec<f64> = spike_acc
                .into_iter()
                .map(|w| (w / mean_w.max(1e-6)).clamp(0.25, 4.0))
                .collect();
            gso.set_weights(weights);
        }

        let q_plat = gso.q_plateau_len(q);
        SolveOutcome {
            solver: self.name().into(),
            verified,
            best_vector: best_vec,
            best_linf,
            best_l2,
            stats: SolveStats {
                wall_ms: t0.elapsed().as_millis() as u64,
                svp_calls: total_svp,
                max_blocksize_used: max_beta,
                iterations: self.rounds as u64,
                q_plateau_len: Some(q_plat),
                notes: format!(
                    "rounds={}, p={:.1}, q_plateau={q_plat}",
                    self.rounds, self.p_exp
                ),
            },
        }
    }
}

/// Typed Zone-2 vector + Zone-1 residue entry used by Algorithm 2 (Passive Split-Sieve).
#[derive(Debug, Clone)]
pub struct SplitSieveEntry {
    pub v_z2: Zone2Vec,
    pub u_z1: Zone1Residue,
    pub norm2: f64,
}

/// Parameters for one level of Algorithm 2 (Passive Split-Sieve `Merge_ell`).
#[derive(Debug, Clone)]
pub struct MergeLevelParams {
    pub g_prev: usize,
    pub g_new: usize,
    pub b_cnt: i64,
    pub w_ell: i64,
    pub tau_ell: f64,
    pub shifts: usize,
    pub target_out: usize,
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

/// Execute one level of Algorithm 2 (Passive Split-Sieve `Merge_ell`) with deterministic
/// `BTreeMap` bucket traversal on the signed list `L_{ell-1}^{\pm}` and canonical pairs
/// `(v_i, sigma * v_j)` (`i < j`).
pub fn passive_merge_level(
    inst: &SisInstance,
    k1: usize,
    list_in: &[SplitSieveEntry],
    params: &MergeLevelParams,
    rng: &mut impl Rng,
) -> Vec<SplitSieveEntry> {
    let q = inst.modulus();
    let qv = q.value();
    let mut out = Vec::with_capacity(params.target_out.min(4096));
    let mut seen: HashSet<Zone2Vec> = HashSet::new();

    for _ in 0..params.shifts {
        if out.len() >= params.target_out {
            break;
        }
        let deltas: Vec<i64> = (0..params.g_new).map(|_| rng.gen_range(0..qv)).collect();
        let mut buckets: BTreeMap<u64, Vec<(usize, i8)>> = BTreeMap::new();
        for (idx, entry) in list_in.iter().enumerate() {
            let us = entry.u_z1.as_slice();
            for &sgn in &[1i8, -1i8] {
                let mut key = 0u64;
                for r in 0..params.g_new {
                    let ur = if sgn == 1 {
                        us[params.g_prev + r]
                    } else {
                        q.neg_pos(us[params.g_prev + r])
                    };
                    let shifted = (ur + deltas[r]) % qv;
                    let b = ((shifted as i128) * (params.b_cnt as i128) / q.as_i128()) as u64;
                    key = key * (params.b_cnt as u64 + 1) + b.min((params.b_cnt - 1) as u64);
                }
                buckets.entry(key).or_default().push((idx, sgn));
            }
        }

        for bvec in buckets.values() {
            if bvec.len() < 2 {
                continue;
            }
            for a in 0..bvec.len() {
                let (ia, sa) = bvec[a];
                for &(ib, sb) in &bvec[(a + 1)..] {
                    if ia == ib {
                        continue;
                    }
                    let (i, j, sigma) = if ia < ib {
                        if sa != 1 {
                            continue;
                        }
                        (ia, ib, sb as i64)
                    } else {
                        if sb != 1 {
                            continue;
                        }
                        (ib, ia, sa as i64)
                    };

                    let ei = &list_in[i];
                    let ej = &list_in[j];
                    let ui = ei.u_z1.as_slice();
                    let uj = ej.u_z1.as_slice();

                    let mut z1_ok = true;
                    for r in 0..(params.g_prev + params.g_new) {
                        let du = q.center((ui[r] - sigma * uj[r]) as i128);
                        if du.abs() > params.w_ell {
                            z1_ok = false;
                            break;
                        }
                    }
                    if !z1_ok {
                        continue;
                    }

                    if params.tau_ell > 0.0 {
                        let cos = (sigma as f64)
                            * dot_i64_f64(ei.v_z2.as_slice(), ej.v_z2.as_slice())
                            / (ei.norm2 * ej.norm2);
                        if cos < params.tau_ell {
                            continue;
                        }
                    }

                    let diff: Vec<i64> = ei
                        .v_z2
                        .as_slice()
                        .iter()
                        .zip(ej.v_z2.as_slice().iter())
                        .map(|(&x, &y)| x - sigma * y)
                        .collect();
                    let norm2 = l2_norm(&diff);
                    if norm2 < 1e-6 {
                        continue;
                    }
                    let v_z2 = Zone2Vec::from_canonical(diff);
                    if !seen.insert(v_z2.clone()) {
                        continue;
                    }
                    let u_z1 = inst.zone1_residue(&v_z2, k1);
                    out.push(SplitSieveEntry { v_z2, u_z1, norm2 });
                    if out.len() >= params.target_out {
                        return out;
                    }
                }
            }
        }
    }
    out
}

/// Configuration for the subspace-pruned Passive Split-Sieve solver (Algorithms 1 & 2).
#[derive(Debug, Clone)]
pub struct PassiveSplitSieveConfig {
    pub k1_override: Option<usize>,
    pub beta_sub_override: Option<usize>,
    pub pool_size: usize,
    pub max_collisions: usize,
    pub tau: (f64, f64),
    pub b_cnt: i64,
    pub shifts: (usize, usize),
    pub list_caps: (usize, usize),
}

impl Default for PassiveSplitSieveConfig {
    fn default() -> Self {
        Self {
            k1_override: None,
            beta_sub_override: None,
            pool_size: 1000,
            max_collisions: 1800,
            tau: (0.25, 0.25),
            b_cnt: 2,
            shifts: (24, 60),
            list_caps: (1200, 300),
        }
    }
}

/// Subspace-pruned Passive Split-Sieve solver (Algorithms 1 & 2).
#[derive(Debug, Clone, Default)]
pub struct PassiveSplitSieveSolver {
    pub cfg: PassiveSplitSieveConfig,
}

impl PassiveSplitSieveSolver {
    pub fn with_config(cfg: PassiveSplitSieveConfig) -> Self {
        Self { cfg }
    }

    /// Adaptive Zone-1 peel budget bounded by both the natural Z-shape `q`-plateau and
    /// the pair-availability capacity of the finite desktop pool `M_0`.
    fn choose_k1(&self, inst: &SisInstance, beta_bkz: usize) -> usize {
        if let Some(k1) = self.cfg.k1_override {
            return k1.min(inst.spec().n().saturating_sub(1));
        }
        let n = inst.spec().n();
        let m = inst.spec().m();
        let q = inst.modulus();
        let (_, nat_qplat, _) = theoretical_zshape_log2_profile(n, m, q.value(), beta_bkz.max(2));
        // Each Zone-1 coordinate costs ~log2(q / (2*s)) bits; cap k1 so depth-2 list L2 stays populated.
        let bits_per_coord = (q.as_f64() / (2.0 * inst.spec().bound.bound_r() as f64))
            .log2()
            .max(0.5);
        let pool_bits = (self.cfg.pool_size.max(16) as f64).log2();
        let max_tractable_k1 = ((1.6 * pool_bits) / bits_per_coord).floor() as usize;
        let desired = if nat_qplat > 0 {
            nat_qplat + (n / 12).max(2)
        } else {
            (n / 8).max(2)
        };
        desired.clamp(2, max_tractable_k1.clamp(4, n / 3))
    }

    /// Run Algorithm 2 (multi-level angularly pruned Passive Split-Sieve) directly on an
    /// externally generated Zone-2 sieve pool (`G6K`, `fpylll`, `flatter`, etc.) and verify
    /// every candidate in exact 128-bit arithmetic.
    pub fn solve_from_pool(
        &self,
        inst: &SisInstance,
        k1: usize,
        raw_pool: Vec<Vec<i64>>,
        seed: u64,
        backend_label: &str,
    ) -> Result<SolveOutcome, String> {
        let t0 = Instant::now();
        if !inst.spec().systematic {
            return Err("solve_from_pool requires a systematic H = [A | I_n] instance".into());
        }
        if k1 >= inst.spec().n() {
            return Err(format!(
                "peeled rows k1 ({k1}) must be < n ({})",
                inst.spec().n()
            ));
        }
        let expected_m2 = inst.spec().m() - k1;
        if raw_pool.is_empty() {
            return Err("external sieve pool is empty".into());
        }
        for (idx, v) in raw_pool.iter().enumerate() {
            if v.len() != expected_m2 {
                return Err(format!(
                    "pool vector {idx} has length {}, expected m - k1 = {expected_m2}",
                    v.len()
                ));
            }
        }

        let mut rng = ChaCha20Rng::seed_from_u64(seed ^ 0x5117_51E7);
        let l0 = build_base_entries(inst, k1, raw_pool);
        let (verified, best_vec, best_linf, best_l2, l1_len, l2_len, r2_ratio) =
            self.merge_and_verify(inst, k1, &l0, &mut rng);

        let solver_name = if backend_label.is_empty() {
            "passive-split-sieve-pool".into()
        } else {
            format!("passive-split-sieve({backend_label})")
        };

        Ok(SolveOutcome {
            solver: solver_name,
            verified,
            best_vector: best_vec,
            best_linf,
            best_l2,
            stats: SolveStats {
                wall_ms: t0.elapsed().as_millis() as u64,
                svp_calls: 0,
                max_blocksize_used: 0,
                iterations: (l0.len() + l1_len + l2_len) as u64,
                q_plateau_len: None,
                notes: format!(
                    "external_pool={backend_label}, k1={k1}, |L0|={}, |L1|={l1_len}, |L2|={l2_len}, R2/R0={r2_ratio:.3}",
                    l0.len()
                ),
            },
        })
    }

    #[allow(clippy::type_complexity)]
    fn merge_and_verify(
        &self,
        inst: &SisInstance,
        k1: usize,
        l0: &[SplitSieveEntry],
        rng: &mut impl Rng,
    ) -> (
        Option<VerifiedSolution>,
        Option<FullVec>,
        i64,
        f64,
        usize,
        usize,
        f64,
    ) {
        let q = inst.modulus();
        let mean_r0 = if l0.is_empty() {
            1.0
        } else {
            l0.iter().map(|e| e.norm2).sum::<f64>() / (l0.len() as f64)
        };

        let mut best_vec: Option<FullVec> = None;
        let mut best_linf = i64::MAX;
        let mut best_l2 = f64::INFINITY;
        let mut verified: Option<VerifiedSolution> = None;

        let mut check_entries = |entries: &[SplitSieveEntry]| {
            for entry in entries {
                let x = inst.lift_zone2(&entry.v_z2, &entry.u_z1);
                if !q.is_nontrivial(x.as_slice()) {
                    continue;
                }
                let (rep, sol) = inst.verify(&x);
                if !rep.modular_ok {
                    continue;
                }
                if rep.linf < best_linf || (rep.linf == best_linf && rep.l2 < best_l2) {
                    best_linf = rep.linf;
                    best_l2 = rep.l2;
                    best_vec = Some(x);
                }
                if verified.is_none() && sol.is_some() {
                    verified = sol;
                }
            }
        };

        if k1 == 0 {
            check_entries(l0);
            return (verified, best_vec, best_linf, best_l2, 0, l0.len(), 1.0);
        }

        // Check direct base lifts first in case a single sieve vector already clears Zone 1.
        check_entries(l0);

        let g1 = (k1 * 2 / 5).max(1);
        let g2 = k1 - g1;
        let w = inst.spec().bound.bound_r();

        let l1 = passive_merge_level(
            inst,
            k1,
            l0,
            &MergeLevelParams {
                g_prev: 0,
                g_new: g1,
                b_cnt: self.cfg.b_cnt,
                w_ell: w,
                tau_ell: self.cfg.tau.0,
                shifts: self.cfg.shifts.0,
                target_out: self.cfg.list_caps.0,
            },
            rng,
        );
        let l2 = if g2 > 0 {
            passive_merge_level(
                inst,
                k1,
                &l1,
                &MergeLevelParams {
                    g_prev: g1,
                    g_new: g2,
                    b_cnt: self.cfg.b_cnt,
                    w_ell: w,
                    tau_ell: self.cfg.tau.1,
                    shifts: self.cfg.shifts.1,
                    target_out: self.cfg.list_caps.1,
                },
                rng,
            )
        } else {
            l1.clone()
        };

        check_entries(&l2);

        let r2_ratio = if l2.is_empty() {
            0.0
        } else {
            (l2.iter().map(|e| e.norm2).sum::<f64>() / (l2.len() as f64)) / mean_r0
        };

        (
            verified,
            best_vec,
            best_linf,
            best_l2,
            l1.len(),
            l2.len(),
            r2_ratio,
        )
    }
}

impl SisSolver for PassiveSplitSieveSolver {
    fn name(&self) -> &str {
        "passive-split-sieve"
    }

    fn solve(&self, inst: &SisInstance, cfg: &SolverConfig) -> SolveOutcome {
        let t0 = Instant::now();
        if !inst.spec().systematic || inst.spec().n() < 4 {
            return SolveOutcome {
                solver: self.name().into(),
                verified: None,
                best_vector: None,
                best_linf: i64::MAX,
                best_l2: f64::INFINITY,
                stats: SolveStats {
                    notes: "requires systematic H = [A | I_n] with n >= 4".into(),
                    ..SolveStats::default()
                },
            };
        }

        let q = inst.modulus();
        let beta_bkz = cfg.max_blocksize.clamp(2, 40);
        let k1 = self.choose_k1(inst, beta_bkz);
        let z2_basis = inst.zone2_lattice_basis(k1);
        let m2 = z2_basis.cols();
        let beta_sub = self
            .cfg
            .beta_sub_override
            .unwrap_or_else(|| (m2 / 4).clamp(16, 40))
            .min(m2);

        let mut z2_gso = GsoState::new(z2_basis, None);
        let bkz_res = bkz_reduce(
            &mut z2_gso,
            &BkzParams {
                max_blocksize: beta_bkz,
                max_tours_per_beta: 4,
                delta: 0.99,
                time_budget_ms: cfg.time_budget_ms,
                target_s: None,
                ..BkzParams::default()
            },
        );
        let peeled_qplat = z2_gso.q_plateau_len(q);

        let mut rng = ChaCha20Rng::seed_from_u64(cfg.seed ^ 0x5117_51E7);
        let raw_pool = gauss_sieve_sublattice(
            &z2_gso,
            0,
            beta_sub,
            self.cfg.pool_size,
            self.cfg.max_collisions,
            &mut rng,
        );
        let l0 = build_base_entries(inst, k1, raw_pool);
        let (verified, best_vec, best_linf, best_l2, l1_len, l2_len, r2_ratio) =
            self.merge_and_verify(inst, k1, &l0, &mut rng);

        SolveOutcome {
            solver: self.name().into(),
            verified,
            best_vector: best_vec,
            best_linf,
            best_l2,
            stats: SolveStats {
                wall_ms: t0.elapsed().as_millis() as u64,
                svp_calls: bkz_res.svp_calls,
                max_blocksize_used: bkz_res.max_beta_reached,
                iterations: (l0.len() + l1_len + l2_len) as u64,
                q_plateau_len: Some(peeled_qplat),
                notes: format!(
                    "k1={k1}, beta_sub={beta_sub}, |L0|={}, |L1|={l1_len}, |L2|={l2_len}, R2/R0={r2_ratio:.3}",
                    l0.len(),
                ),
            },
        }
    }
}

/// Parameters for one intermediate level of Staggered Spherical Zone-1 Split-Sieve.
///
/// Filters accumulated Zone-1 residues `0..g_active` inside the Euclidean ball
/// `B_2^{g_active}(sqrt(r_sq_limit))` while pruning Zone-2 pairs by `|cos(v_i, v_j)| >= tau_ell`.
#[derive(Debug, Clone)]
pub struct SphericalMergeLevelParams {
    pub g_active: usize,
    pub r_sq_limit: f64,
    pub tau_ell: f64,
    pub target_out: usize,
}

/// Execute one intermediate level of Staggered Spherical Zone-1 merging deterministically
/// over canonical pairs `(i, j)` (`i < j`) with sign `sigma = sign(<v_i, v_j>)`.
pub fn spherical_merge_level(
    inst: &SisInstance,
    k1: usize,
    list_in: &[SplitSieveEntry],
    params: &SphericalMergeLevelParams,
) -> Vec<SplitSieveEntry> {
    let q = inst.modulus();
    let n = list_in.len();
    let mut out = Vec::with_capacity(params.target_out.min(8192));
    let mut seen: HashSet<Zone2Vec> = HashSet::new();

    'outer: for i in 0..n {
        let ei = &list_in[i];
        let ui = ei.u_z1.as_slice();
        let ni = ei.norm2;
        for ej in &list_in[(i + 1)..n] {
            let dot_v = dot_i64_f64(ei.v_z2.as_slice(), ej.v_z2.as_slice());
            let cos_abs = dot_v.abs() / (ni * ej.norm2);
            if cos_abs < params.tau_ell {
                continue;
            }
            let sigma: i64 = if dot_v >= 0.0 { 1 } else { -1 };
            let uj = ej.u_z1.as_slice();
            let mut sq = 0.0_f64;
            let mut ok = true;
            for r in 0..params.g_active {
                let d = q.center((ui[r] - sigma * uj[r]) as i128) as f64;
                sq += d * d;
                if sq > params.r_sq_limit {
                    ok = false;
                    break;
                }
            }
            if !ok {
                continue;
            }
            let diff: Vec<i64> = ei
                .v_z2
                .as_slice()
                .iter()
                .zip(ej.v_z2.as_slice().iter())
                .map(|(&x, &y)| x - sigma * y)
                .collect();
            let norm2 = l2_norm(&diff);
            if norm2 < 1e-6 {
                continue;
            }
            let v_z2 = Zone2Vec::from_canonical(diff);
            if !seen.insert(v_z2.clone()) {
                continue;
            }
            let u_z1 = inst.zone1_residue(&v_z2, k1);
            out.push(SplitSieveEntry { v_z2, u_z1, norm2 });
            if out.len() >= params.target_out {
                break 'outer;
            }
        }
    }
    out
}

/// Configuration for the concrete Staggered Spherical Zone-1 Split-Sieve solver.
#[derive(Debug, Clone)]
pub struct SphericalSplitSieveConfig {
    pub k1_override: Option<usize>,
    pub beta_sub_override: Option<usize>,
    pub pool_size: usize,
    pub max_collisions: usize,
    pub tau_z2: f64,
    pub list_cap: usize,
}

impl Default for SphericalSplitSieveConfig {
    fn default() -> Self {
        Self {
            k1_override: None,
            beta_sub_override: None,
            pool_size: 4200,
            max_collisions: 9500,
            tau_z2: 0.22,
            list_cap: 4200,
        }
    }
}

/// Concrete Staggered Spherical Zone-1 Split-Sieve solver.
///
/// Uses progressive Euclidean-ball Zone-1 filtering (`B_2^{G_l}(sigma_l sqrt(G_l))`)
/// across intermediate merge levels followed by exact hybrid final-level `l_infty` box
/// matching across all `k1` Zone-1 coordinates and exact 128-bit witness verification.
#[derive(Debug, Clone, Default)]
pub struct SphericalSplitSieveSolver {
    pub cfg: SphericalSplitSieveConfig,
}

impl SphericalSplitSieveSolver {
    pub fn with_config(cfg: SphericalSplitSieveConfig) -> Self {
        Self { cfg }
    }

    fn choose_k1(&self, inst: &SisInstance, beta_bkz: usize) -> usize {
        if let Some(k1) = self.cfg.k1_override {
            return k1.min(inst.spec().n().saturating_sub(1));
        }
        let n = inst.spec().n();
        let m = inst.spec().m();
        let q = inst.modulus();
        let (_, nat_qplat, _) = theoretical_zshape_log2_profile(n, m, q.value(), beta_bkz.max(2));
        let bits_per_coord = (q.as_f64() / (2.0 * inst.spec().bound.bound_r() as f64))
            .log2()
            .max(0.5);
        let pool_bits = (self.cfg.pool_size.max(16) as f64).log2();
        let max_tractable_k1 = ((1.5 * pool_bits) / bits_per_coord).floor() as usize;
        let desired = if nat_qplat > 0 {
            nat_qplat + 2
        } else {
            (n / 8).max(2)
        };
        desired.clamp(2, max_tractable_k1.clamp(4, n / 3))
    }

    #[allow(clippy::too_many_arguments)]
    fn final_box_scan(
        inst: &SisInstance,
        k1: usize,
        list_in: &[SplitSieveEntry],
        tau_z2: f64,
        best_vec: &mut Option<FullVec>,
        best_linf: &mut i64,
        best_l2: &mut f64,
        verified: &mut Option<VerifiedSolution>,
    ) -> (usize, usize) {
        let q = inst.modulus();
        let s_r = inst.spec().bound.bound_r();
        let n = list_in.len();
        let mut z1_hits = 0usize;
        let mut verified_hits = 0usize;

        for i in 0..n {
            let ei = &list_in[i];
            let ui = ei.u_z1.as_slice();
            let ni = ei.norm2;
            for ej in &list_in[(i + 1)..n] {
                let dot_v = dot_i64_f64(ei.v_z2.as_slice(), ej.v_z2.as_slice());
                let cos_abs = dot_v.abs() / (ni * ej.norm2);
                if cos_abs < tau_z2 {
                    continue;
                }
                let sigma: i64 = if dot_v >= 0.0 { 1 } else { -1 };
                let uj = ej.u_z1.as_slice();
                let mut z1_ok = true;
                for r in 0..k1 {
                    if q.center((ui[r] - sigma * uj[r]) as i128).abs() > s_r {
                        z1_ok = false;
                        break;
                    }
                }
                if !z1_ok {
                    continue;
                }
                z1_hits += 1;
                let diff: Vec<i64> = ei
                    .v_z2
                    .as_slice()
                    .iter()
                    .zip(ej.v_z2.as_slice().iter())
                    .map(|(&x, &y)| x - sigma * y)
                    .collect();
                let v_z2 = Zone2Vec::from_canonical(diff);
                let u_z1 = inst.zone1_residue(&v_z2, k1);
                let x = inst.lift_zone2(&v_z2, &u_z1);
                if !q.is_nontrivial(x.as_slice()) {
                    continue;
                }
                let (rep, sol) = inst.verify(&x);
                if !rep.modular_ok {
                    continue;
                }
                let better = rep.linf < *best_linf || (rep.linf == *best_linf && rep.l2 < *best_l2);
                if better {
                    *best_linf = rep.linf;
                    *best_l2 = rep.l2;
                    *best_vec = Some(x);
                }
                if let Some(vs) = sol {
                    verified_hits += 1;
                    let replace_verified = match verified {
                        None => true,
                        Some(prev) => {
                            rep.linf < prev.report().linf
                                || (rep.linf == prev.report().linf && rep.l2 < prev.report().l2)
                        }
                    };
                    if replace_verified {
                        *verified = Some(vs);
                    }
                }
            }
        }
        (z1_hits, verified_hits)
    }

    /// Run Staggered Spherical Zone-1 merging directly on an externally supplied Zone-2 sieve pool.
    pub fn solve_from_pool(
        &self,
        inst: &SisInstance,
        k1: usize,
        raw_pool: Vec<Vec<i64>>,
        backend_label: &str,
    ) -> Result<SolveOutcome, String> {
        let t0 = Instant::now();
        if !inst.spec().systematic {
            return Err("solve_from_pool requires a systematic H = [A | I_n] instance".into());
        }
        if k1 >= inst.spec().n() {
            return Err(format!(
                "peeled rows k1 ({k1}) must be < n ({})",
                inst.spec().n()
            ));
        }
        let expected_m2 = inst.spec().m() - k1;
        if raw_pool.is_empty() {
            return Err("external sieve pool is empty".into());
        }
        for (idx, v) in raw_pool.iter().enumerate() {
            if v.len() != expected_m2 {
                return Err(format!(
                    "pool vector {idx} has length {}, expected m - k1 = {expected_m2}",
                    v.len()
                ));
            }
        }
        let l0 = build_base_entries(inst, k1, raw_pool);
        let (verified, best_vec, best_linf, best_l2, notes, iters) =
            self.run_spherical_trees(inst, k1, &l0);
        let solver_name = if backend_label.is_empty() {
            "spherical-split-sieve-pool".into()
        } else {
            format!("spherical-split-sieve({backend_label})")
        };
        Ok(SolveOutcome {
            solver: solver_name,
            verified,
            best_vector: best_vec,
            best_linf,
            best_l2,
            stats: SolveStats {
                wall_ms: t0.elapsed().as_millis() as u64,
                svp_calls: 0,
                max_blocksize_used: 0,
                iterations: iters,
                q_plateau_len: None,
                notes: format!("external_pool={backend_label}, {notes}"),
            },
        })
    }

    #[allow(clippy::type_complexity)]
    fn run_spherical_trees(
        &self,
        inst: &SisInstance,
        k1: usize,
        l0: &[SplitSieveEntry],
    ) -> (
        Option<VerifiedSolution>,
        Option<FullVec>,
        i64,
        f64,
        String,
        u64,
    ) {
        let q = inst.modulus();
        let qv = q.as_f64();
        let mut best_vec: Option<FullVec> = None;
        let mut best_linf = i64::MAX;
        let mut best_l2 = f64::INFINITY;
        let mut verified: Option<VerifiedSolution> = None;

        for entry in l0 {
            let x = inst.lift_zone2(&entry.v_z2, &entry.u_z1);
            if !q.is_nontrivial(x.as_slice()) {
                continue;
            }
            let (rep, sol) = inst.verify(&x);
            if !rep.modular_ok {
                continue;
            }
            if rep.linf < best_linf || (rep.linf == best_linf && rep.l2 < best_l2) {
                best_linf = rep.linf;
                best_l2 = rep.l2;
                best_vec = Some(x);
            }
            if let Some(vs) = sol {
                let replace = verified.as_ref().is_none_or(|prev| {
                    rep.linf < prev.report().linf
                        || (rep.linf == prev.report().linf && rep.l2 < prev.report().l2)
                });
                if replace {
                    verified = Some(vs);
                }
            }
        }
        if k1 == 0 {
            return (
                verified,
                best_vec,
                best_linf,
                best_l2,
                format!("k1=0, |L0|={}", l0.len()),
                l0.len() as u64,
            );
        }

        // Depth-2 staggered spherical tree: B_2^{g1}(0.175 q sqrt(g1)) -> final exact box on all k1.
        let g1_d2 = ((k1 * 3) / 5).max(1).min(k1);
        let d2_l1 = spherical_merge_level(
            inst,
            k1,
            l0,
            &SphericalMergeLevelParams {
                g_active: g1_d2,
                r_sq_limit: (g1_d2 as f64) * (0.175 * qv).powi(2),
                tau_ell: self.cfg.tau_z2,
                target_out: self.cfg.list_cap,
            },
        );
        let (d2_z1, d2_hits) = Self::final_box_scan(
            inst,
            k1,
            &d2_l1,
            self.cfg.tau_z2,
            &mut best_vec,
            &mut best_linf,
            &mut best_l2,
            &mut verified,
        );

        // Depth-3 staggered spherical tree when k1 >= 10: B_2^{g1}(0.185q) -> B_2^{g1+g2}(0.145q) -> final exact box.
        let mut d3_l1_len = 0usize;
        let mut d3_l2_len = 0usize;
        let mut d3_hits = 0usize;
        if k1 >= 10 {
            let g1 = ((k1 * 2) / 5).max(2);
            let g2 = (((k1 - g1) * 5) / 9).max(2).min(k1 - g1);
            let d3_l1 = spherical_merge_level(
                inst,
                k1,
                l0,
                &SphericalMergeLevelParams {
                    g_active: g1,
                    r_sq_limit: (g1 as f64) * (0.185 * qv).powi(2),
                    tau_ell: self.cfg.tau_z2,
                    target_out: self.cfg.list_cap,
                },
            );
            let d3_l2 = spherical_merge_level(
                inst,
                k1,
                &d3_l1,
                &SphericalMergeLevelParams {
                    g_active: g1 + g2,
                    r_sq_limit: ((g1 + g2) as f64) * (0.145 * qv).powi(2),
                    tau_ell: self.cfg.tau_z2,
                    target_out: self.cfg.list_cap,
                },
            );
            d3_l1_len = d3_l1.len();
            d3_l2_len = d3_l2.len();
            let (_, hits) = Self::final_box_scan(
                inst,
                k1,
                &d3_l2,
                self.cfg.tau_z2,
                &mut best_vec,
                &mut best_linf,
                &mut best_l2,
                &mut verified,
            );
            d3_hits = hits;
        }

        let iters = (l0.len() + d2_l1.len() + d3_l1_len + d3_l2_len) as u64;
        let notes = format!(
            "k1={k1}, |L0|={}, d2(|L1|={}, z1_hits={d2_z1}, hits={d2_hits}), d3(|L1|={d3_l1_len}, |L2|={d3_l2_len}, hits={d3_hits})",
            l0.len(),
            d2_l1.len(),
        );
        (verified, best_vec, best_linf, best_l2, notes, iters)
    }
}

impl SisSolver for SphericalSplitSieveSolver {
    fn name(&self) -> &str {
        "spherical-split-sieve"
    }

    fn solve(&self, inst: &SisInstance, cfg: &SolverConfig) -> SolveOutcome {
        let t0 = Instant::now();
        if !inst.spec().systematic || inst.spec().n() < 4 {
            return SolveOutcome {
                solver: self.name().into(),
                verified: None,
                best_vector: None,
                best_linf: i64::MAX,
                best_l2: f64::INFINITY,
                stats: SolveStats {
                    notes: "requires systematic H = [A | I_n] with n >= 4".into(),
                    ..SolveStats::default()
                },
            };
        }

        let q = inst.modulus();
        let beta_bkz = cfg.max_blocksize.clamp(2, 48);
        let k1 = self.choose_k1(inst, beta_bkz);
        let z2_basis = inst.zone2_lattice_basis(k1);
        let m2 = z2_basis.cols();
        let beta_sub = self
            .cfg
            .beta_sub_override
            .unwrap_or_else(|| ((m2 * 11) / 40).clamp(16, 44))
            .min(m2);

        let mut z2_gso = GsoState::new(z2_basis, None);
        let bkz_res = bkz_reduce(
            &mut z2_gso,
            &BkzParams {
                max_blocksize: beta_bkz,
                max_tours_per_beta: 5,
                delta: 0.99,
                time_budget_ms: cfg.time_budget_ms,
                target_s: None,
                ..BkzParams::default()
            },
        );
        let peeled_qplat = z2_gso.q_plateau_len(q);

        let mut rng = ChaCha20Rng::seed_from_u64(cfg.seed ^ 0x5912_5F1E);
        let raw_pool = gauss_sieve_sublattice(
            &z2_gso,
            0,
            beta_sub,
            self.cfg.pool_size,
            self.cfg.max_collisions,
            &mut rng,
        );
        let l0 = build_base_entries(inst, k1, raw_pool);
        let (verified, best_vec, best_linf, best_l2, tree_notes, iters) =
            self.run_spherical_trees(inst, k1, &l0);

        SolveOutcome {
            solver: self.name().into(),
            verified,
            best_vector: best_vec,
            best_linf,
            best_l2,
            stats: SolveStats {
                wall_ms: t0.elapsed().as_millis() as u64,
                svp_calls: bkz_res.svp_calls,
                max_blocksize_used: bkz_res.max_beta_reached,
                iterations: iters,
                q_plateau_len: Some(peeled_qplat),
                notes: format!("beta_sub={beta_sub}, {tree_notes}"),
            },
        }
    }
}
