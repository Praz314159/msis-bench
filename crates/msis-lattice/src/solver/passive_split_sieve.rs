use std::collections::{BTreeMap, HashSet};
use std::time::Instant;

use msis_estimate::theoretical_zshape_log2_profile;
use msis_model::{dot_i64_f64, l2_norm, SisInstance, Zone2Vec};
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha20Rng;

use crate::bkz::{bkz_reduce, BkzParams};
use crate::gso::GsoState;
use crate::sieve::gauss_sieve_sublattice;

use super::{
    build_base_entries, BestCandidate, SisSolver, SolveOutcome, SolveStats, SolverConfig,
    SplitSieveEntry,
};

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

struct PassiveMergeSummary {
    best: BestCandidate,
    l1_len: usize,
    l2_len: usize,
    r2_ratio: f64,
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
        let res = self.merge_and_verify(inst, k1, &l0, &mut rng);

        let solver_name = if backend_label.is_empty() {
            "passive-split-sieve-pool".into()
        } else {
            format!("passive-split-sieve({backend_label})")
        };

        Ok(SolveOutcome {
            solver: solver_name,
            verified: res.best.verified,
            best_vector: res.best.best_vector,
            best_linf: res.best.best_linf,
            best_l2: res.best.best_l2,
            stats: SolveStats {
                wall_ms: t0.elapsed().as_millis() as u64,
                svp_calls: 0,
                max_blocksize_used: 0,
                iterations: (l0.len() + res.l1_len + res.l2_len) as u64,
                q_plateau_len: None,
                notes: format!(
                    "external_pool={backend_label}, k1={k1}, |L0|={}, |L1|={}, |L2|={}, R2/R0={:.3}",
                    l0.len(),
                    res.l1_len,
                    res.l2_len,
                    res.r2_ratio
                ),
            },
        })
    }

    fn merge_and_verify(
        &self,
        inst: &SisInstance,
        k1: usize,
        l0: &[SplitSieveEntry],
        rng: &mut impl Rng,
    ) -> PassiveMergeSummary {
        let q = inst.modulus();
        let mean_r0 = if l0.is_empty() {
            1.0
        } else {
            l0.iter().map(|e| e.norm2).sum::<f64>() / (l0.len() as f64)
        };

        let mut best = BestCandidate::default();
        let mut check_entries = |entries: &[SplitSieveEntry]| {
            for entry in entries {
                let x = inst.lift_zone2(&entry.v_z2, &entry.u_z1);
                if !q.is_nontrivial(x.as_slice()) {
                    continue;
                }
                best.inspect(inst, x, false);
            }
        };

        if k1 == 0 {
            check_entries(l0);
            return PassiveMergeSummary {
                best,
                l1_len: 0,
                l2_len: l0.len(),
                r2_ratio: 1.0,
            };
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

        PassiveMergeSummary {
            best,
            l1_len: l1.len(),
            l2_len: l2.len(),
            r2_ratio,
        }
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
        let res = self.merge_and_verify(inst, k1, &l0, &mut rng);

        SolveOutcome {
            solver: self.name().into(),
            verified: res.best.verified,
            best_vector: res.best.best_vector,
            best_linf: res.best.best_linf,
            best_l2: res.best.best_l2,
            stats: SolveStats {
                wall_ms: t0.elapsed().as_millis() as u64,
                svp_calls: bkz_res.svp_calls,
                max_blocksize_used: bkz_res.max_beta_reached,
                iterations: (l0.len() + res.l1_len + res.l2_len) as u64,
                q_plateau_len: Some(peeled_qplat),
                notes: format!(
                    "k1={k1}, beta_sub={beta_sub}, |L0|={}, |L1|={}, |L2|={}, R2/R0={:.3}",
                    l0.len(),
                    res.l1_len,
                    res.l2_len,
                    res.r2_ratio,
                ),
            },
        }
    }
}
