use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::OnceLock;

use msis_model::{D4fModel, ProblemSpec, RamBudget, SieveSlack};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use crate::baselines::{
    log2_sum, log2_sum3, quantum_bbht_lsh_level_log2, quantum_final_grover_log2, CostEstimator,
    CostMetric, DilithiumRandomizedModel, LatticeEstimatorModel, SecurityEstimate,
};
use crate::geometry::{
    d4f_dimensions, d4f_gh_ratio, iterated_trunc_tri_surv, l1_after_peel, p_cap_exact_log2,
    p_z2_log2, zshape_k1_l1, C_MEM_SIEVE,
};

const ALL_TAUS: [f64; 15] = [
    0.06, 0.10, 0.12, 0.14, 0.16, 0.18, 0.20, 0.22, 0.24, 0.26, 0.28, 0.30, 0.32, 0.34, 0.36,
];

/// Globally cached `log2` survival tables for `r_step in {0.85, 1.00}`.
fn cached_log_survs() -> &'static ([f64; 4], [f64; 4]) {
    static SURVS: OnceLock<([f64; 4], [f64; 4])> = OnceLock::new();
    SURVS.get_or_init(|| {
        let s85 = iterated_trunc_tri_surv(0.85, 4, 400);
        let s100 = iterated_trunc_tri_surv(1.00, 4, 400);
        (
            [s85[0].log2(), s85[1].log2(), s85[2].log2(), s85[3].log2()],
            [
                s100[0].log2(),
                s100[1].log2(),
                s100[2].log2(),
                s100[3].log2(),
            ],
        )
    })
}

type TauSchedules = (Vec<[usize; 3]>, Vec<[usize; 4]>);

/// Globally cached `(tau_idx)` schedules for depth 3 and depth 4.
fn cached_tau_schedules() -> &'static TauSchedules {
    static SCHED: OnceLock<TauSchedules> = OnceLock::new();
    SCHED.get_or_init(|| {
        let idx_of = |t: f64| -> usize {
            ALL_TAUS
                .iter()
                .position(|&x| (x - t).abs() < 1e-9)
                .expect("tau in ALL_TAUS")
        };
        let mut tau3 = Vec::new();
        for &t1 in &[0.16, 0.20, 0.24, 0.28, 0.32, 0.36] {
            for &t2 in &[0.12, 0.16, 0.20, 0.24, 0.28] {
                if t2 <= t1 + 1e-9 {
                    for &t3 in &[0.06, 0.10, 0.14, 0.18, 0.22] {
                        if t3 <= t2 + 1e-9 {
                            tau3.push([idx_of(t1), idx_of(t2), idx_of(t3)]);
                        }
                    }
                }
            }
        }
        let mut tau4 = Vec::new();
        for &t1 in &[0.18, 0.22, 0.26, 0.30, 0.34] {
            for &t2 in &[0.14, 0.18, 0.22, 0.26] {
                if t2 <= t1 + 1e-9 {
                    for &t3 in &[0.10, 0.14, 0.18, 0.22] {
                        if t3 <= t2 + 1e-9 {
                            for &t4 in &[0.06, 0.10, 0.14] {
                                if t4 <= t3 + 1e-9 {
                                    tau4.push([idx_of(t1), idx_of(t2), idx_of(t3), idx_of(t4)]);
                                }
                            }
                        }
                    }
                }
            }
        }
        (tau3, tau4)
    })
}

/// Precomputed BDGL spherical-cap `(q2_log, p2_log)` table for one `(tau_idx, beta_s)`.
#[derive(Clone, Copy)]
struct GamTable {
    entries: [(f64, f64); 28],
    len: usize,
}

impl GamTable {
    fn build(tau: f64, beta_ang: usize, passive_only: bool) -> Self {
        let mut entries = [(0.0_f64, 0.0_f64); 28];
        let mut len = 1usize;
        if !passive_only && tau > 1e-6 {
            let g_max = (0.5 * (1.0 + tau)).sqrt() * 0.995;
            let bf = beta_ang as f64;
            for idx in 1..28 {
                let gam = g_max * (idx as f64) / 28.0;
                let g2 = gam * gam;
                let one_m_g2 = 1.0 - g2;
                let num = 1.0 - 2.0 * g2 / (1.0 + tau);
                if num <= 0.0 {
                    continue;
                }
                let q2_log = 0.5 * bf * one_m_g2.log2();
                let p2_log = (0.5 * bf * (num.log2() - one_m_g2.log2())).min(0.0);
                entries[len] = (q2_log, p2_log);
                len += 1;
            }
        }
        Self { entries, len }
    }
}

/// Optimal Split-Sieve operating point and full Core-SVP cost breakdown.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SplitSieveOperatingPoint {
    pub t_tot: f64,
    pub t_bkz: f64,
    pub t_sieve: f64,
    pub t_tree: f64,
    pub ram: f64,
    pub beta: usize,
    pub beta_sieve: usize,
    pub f_bkz: usize,
    pub f_sieve: usize,
    pub k1: usize,
    pub depth: usize,
    pub r_step: f64,
    pub taus: Vec<f64>,
    pub g_sched: Vec<usize>,
    pub gh_ratio: f64,
}

/// Parameters for one Split-Sieve merge level in `level_bdgl_time_log2`.
struct LevelBdglInput<'a> {
    log_m_in: f64,
    log_m_out: f64,
    g_new: usize,
    g_prev: usize,
    rho_l: f64,
    r_step: f64,
    log_p_ex: f64,
    log_p_cap: f64,
    gam_table: &'a GamTable,
    log_rot: f64,
    is_quantum: bool,
    is_final: bool,
}

/// Exact `log2` runtime of one Split-Sieve merge level (Algorithms 2 & 3),
/// allocation-free using stack arrays and precomputed BDGL cap tables.
#[inline]
fn level_bdgl_time_log2(inp: &LevelBdglInput<'_>) -> f64 {
    let LevelBdglInput {
        log_m_in,
        log_m_out,
        g_new,
        g_prev,
        rho_l,
        r_step,
        log_p_ex,
        log_p_cap,
        gam_table,
        log_rot,
        is_quantum,
        is_final,
    } = *inp;
    let log_p_new = if g_new > 0 {
        (g_new as f64) * (2.0 * rho_l).log2()
    } else {
        0.0
    };
    let log_n_pair = 2.0 * log_m_in + log_rot;
    let log_avail = log_n_pair + log_p_new + log_p_ex + log_p_cap;
    if log_avail < log_m_out - 1e-9 {
        return 1e9;
    }
    if is_quantum && is_final {
        return quantum_final_grover_log2(log_m_in, log_rot, log_avail, log_m_out);
    }

    let mut b_cands = [1usize; 32];
    let mut b_len = 0usize;
    let mut push_b = |cand: usize| {
        if b_len < b_cands.len() && !b_cands[..b_len].contains(&cand) {
            b_cands[b_len] = cand;
            b_len += 1;
        }
    };
    if g_new == 0 {
        push_b(1);
    } else {
        let max_b = (1.0 / rho_l).floor().max(1.0) as usize;
        for cand in [
            1usize,
            max_b,
            ((0.5 / rho_l) as usize).max(1),
            ((0.75 / rho_l) as usize).max(1),
            ((0.25 / rho_l) as usize).max(1),
        ] {
            if cand <= max_b {
                push_b(cand);
            }
        }
        let mut cur = 1usize;
        while cur <= max_b {
            push_b(cur);
            cur = ((cur as f64) * 1.5) as usize + 1;
        }
    }

    let avg_log_psurv = if g_prev > 0 {
        log_p_ex / (g_prev as f64)
    } else {
        0.0
    };
    let log_phit_ex = (-1.0 - avg_log_psurv).min(0.0);

    let log_lin = log_m_in + log_rot;
    // Direct BBHT Grover over L_{l-1} x L_{l-1} without hash-table population.
    let mut best_t = if is_quantum {
        (log_m_out + log_m_in + 0.5 * log_rot - 0.5 * log_avail).max(log_m_out)
    } else {
        1e9_f64
    };

    for &b in &b_cands[..b_len] {
        let (log_q1_new, log_p1_new) = if g_new > 0 {
            let hit_1d = 1.0 - 0.5 * (b as f64) * rho_l;
            if hit_1d <= 0.0 {
                continue;
            }
            (
                -(g_new as f64) * (b as f64).log2(),
                (g_new as f64) * hit_1d.log2(),
            )
        } else {
            (0.0, 0.0)
        };

        for &(log_q2, log_p2) in &gam_table.entries[..gam_table.len] {
            let mut k_cands = [0usize; 14];
            let mut k_len = 0usize;
            let mut push_k = |k: usize| {
                if k <= g_prev && !k_cands[..k_len].contains(&k) && k_len < k_cands.len() {
                    k_cands[k_len] = k;
                    k_len += 1;
                }
            };
            push_k(0);
            if g_prev > 0 && r_step <= 1.0 + 1e-9 {
                let max_k_ex = if log_phit_ex < -1e-9 {
                    (((log_m_out - log_avail) / log_phit_ex).floor().max(0.0) as usize).min(g_prev)
                } else {
                    g_prev
                };
                push_k(max_k_ex);
                let k_bal = (log_n_pair + log_q1_new + log_q2 - log_lin).round() as isize;
                for dk in -1..=1 {
                    let kk = k_bal + dk;
                    if kk >= 0 && (kk as usize) <= max_k_ex {
                        push_k(kk as usize);
                    }
                }
                if log_phit_ex < -1e-9 {
                    let k_s0 = ((log_m_out - log_avail - log_p1_new - log_p2) / log_phit_ex).round()
                        as isize;
                    for dk in -1..=1 {
                        let kk = k_s0 + dk;
                        if kk >= 0 && (kk as usize) <= max_k_ex {
                            push_k(kk as usize);
                        }
                    }
                }
                if is_quantum {
                    let lq = log_q1_new + log_q2;
                    let lp = log_p1_new + log_p2;
                    let k_qbal_pos = ((log_n_pair + lq + log_avail + lp - 2.0 * log_lin)
                        / (1.0 - log_phit_ex))
                        .round() as isize;
                    let denom_z = 1.0 + log_phit_ex;
                    let k_qbal_zero = if denom_z > 1e-6 {
                        ((2.0 * (log_m_out - log_lin) + log_n_pair + lq - log_avail - lp) / denom_z)
                            .round() as isize
                    } else {
                        -1
                    };
                    for k_q in [k_qbal_pos, k_qbal_zero] {
                        for dk in -1..=1 {
                            let kk = k_q + dk;
                            if kk >= 0 && (kk as usize) <= max_k_ex {
                                push_k(kk as usize);
                            }
                        }
                    }
                }
            }

            for &k_ex in &k_cands[..k_len] {
                let log_avail_after_ex = log_avail + (k_ex as f64) * log_phit_ex;
                if log_avail_after_ex < log_m_out - 1e-9 {
                    continue;
                }
                let log_coll = log_n_pair + log_q1_new - (k_ex as f64) + log_q2;
                let log_p_hit_batch = log_p1_new + log_p2;
                let t = if is_quantum {
                    quantum_bbht_lsh_level_log2(
                        log_lin,
                        log_m_out,
                        log_avail_after_ex,
                        log_coll,
                        log_p_hit_batch,
                    )
                } else {
                    let log_s = (log_m_out - (log_avail_after_ex + log_p_hit_batch)).max(0.0);
                    log_s + log_lin.max(log_coll)
                };
                if t < best_t {
                    best_t = t;
                }
            }
        }
    }
    best_t
}

/// Shared operating context for evaluating one Split-Sieve tree schedule.
struct TreeEvalCtx<'a> {
    s_z: f64,
    s_r: f64,
    q: f64,
    m_z: usize,
    m_r2: usize,
    wz: f64,
    l1: f64,
    beta: usize,
    beta_s: usize,
    gh_ratio: f64,
    k1: usize,
    r_step: f64,
    log_survs: &'a [f64; 4],
    slack: f64,
    eta_max: f64,
    ram_cap: f64,
    log_rot_1: f64,
    f_bkz: usize,
    f_sieve: usize,
    t_bkz: f64,
    t_sieve: f64,
    tree_gate_offset: f64,
    separate_stage2: bool,
    is_quantum: bool,
    pcap_arr: &'a [f64; 15],
    gam_tables: &'a [GamTable; 15],
}

#[inline]
fn evaluate_tree(
    ctx: &TreeEvalCtx<'_>,
    tau_idxs: &[usize],
    cur_cut: f64,
) -> Option<SplitSieveOperatingPoint> {
    let TreeEvalCtx {
        s_z,
        s_r,
        q,
        m_z,
        m_r2,
        wz,
        l1,
        beta,
        beta_s,
        gh_ratio,
        k1,
        r_step,
        log_survs,
        slack,
        eta_max,
        ram_cap,
        log_rot_1,
        f_bkz,
        f_sieve,
        t_bkz,
        t_sieve,
        tree_gate_offset,
        separate_stage2,
        is_quantum,
        pcap_arr,
        gam_tables,
    } = *ctx;
    let depth = tau_idxs.len();
    let m2 = m_z + m_r2;

    let r0 = slack * l1 * gh_ratio;
    let mut r_list = [0.0_f64; 5];
    r_list[0] = r0;
    for (i, &ti) in tau_idxs.iter().enumerate() {
        r_list[i + 1] = r_list[i] * (2.0 * (1.0 - ALL_TAUS[ti])).sqrt();
    }
    let r_fin = r_list[depth];

    let sig_fin = r_fin / (m2 as f64).sqrt();
    let lp_z2 = p_z2_log2(sig_fin, s_z, m_z, s_r, m_r2, wz);
    if lp_z2 <= -1e8 {
        return None;
    }
    let n_req_log2 = -lp_z2;
    if !is_quantum && n_req_log2 + tree_gate_offset >= cur_cut {
        return None;
    }

    let m0_log = C_MEM_SIEVE * (beta_s as f64);
    let mut m_list = [0.0_f64; 5];
    m_list[0] = m0_log;
    for l in 1..depth {
        let mut cap_l = ram_cap.min(eta_max * (beta_s as f64));
        if r_list[l] > l1 * gh_ratio {
            let mink_l = (beta_s as f64) * (r_list[l] / (l1 * gh_ratio)).log2();
            cap_l = cap_l.min(m0_log.max(mink_l));
        }
        if cap_l + tree_gate_offset >= cur_cut {
            return None;
        }
        m_list[l] = cap_l;
    }
    m_list[depth] = n_req_log2;

    let mut log_pcaps = [0.0_f64; 4];
    let mut rhos = [0.0_f64; 4];
    let mut b_rhs = [0.0_f64; 4];
    let mut c_cost = [0.0_f64; 4];
    for j in 0..depth {
        log_pcaps[j] = pcap_arr[tau_idxs[j]];
        rhos[j] = s_r * r_step.powi((depth - 1 - j) as i32) / q;
        let rot_j = if j == 0 { log_rot_1 } else { 0.0 };
        b_rhs[j] = 2.0 * m_list[j] + rot_j + log_pcaps[j] - m_list[j + 1] - 0.05;
        c_cost[j] = -(2.0 * rhos[j]).log2();
    }

    let mut g_max = [0.0_f64; 4];
    for j in 0..depth {
        let mut used = 0.0;
        for i in 0..j {
            used += (-log_survs[j - i - 1]) * g_max[i];
        }
        let rem = b_rhs[j] - used;
        if rem < 0.0 {
            return None;
        }
        g_max[j] = rem / c_cost[j];
    }
    if g_max[..depth].iter().sum::<f64>() < k1 as f64 {
        return None;
    }

    let mut g = [0usize; 4];
    for j in 0..depth {
        let mut used = 0.0;
        for i in 0..j {
            used += (-log_survs[j - i - 1]) * (g[i] as f64);
        }
        let cap_j = ((b_rhs[j] - used) / c_cost[j]).floor();
        if cap_j < 0.0 {
            return None;
        }
        g[j] = cap_j as usize;
    }
    let g_sum: usize = g[..depth].iter().sum();
    if g_sum < k1 {
        return None;
    }
    let mut excess = g_sum - k1;
    for gj in &mut g[..depth] {
        let cut = (*gj).min(excess);
        *gj -= cut;
        excess -= cut;
        if excess == 0 {
            break;
        }
    }

    let mut t_levels = [0.0_f64; 4];
    let mut g_prev = 0usize;
    for j in 0..depth {
        let rot_j = if j == 0 { log_rot_1 } else { 0.0 };
        let mut log_pex = 0.0;
        for i in 0..j {
            log_pex += (g[i] as f64) * log_survs[j - i - 1];
        }
        let tj = level_bdgl_time_log2(&LevelBdglInput {
            log_m_in: m_list[j],
            log_m_out: m_list[j + 1],
            g_new: g[j],
            g_prev,
            rho_l: rhos[j],
            r_step,
            log_p_ex: log_pex,
            log_p_cap: log_pcaps[j],
            gam_table: &gam_tables[tau_idxs[j]],
            log_rot: rot_j,
            is_quantum,
            is_final: j + 1 == depth,
        });
        if tj >= 1e8 || tj + tree_gate_offset >= cur_cut + 0.05 {
            return None;
        }
        t_levels[j] = tj;
        g_prev += g[j];
    }

    let t_tree_max = t_levels[..depth]
        .iter()
        .copied()
        .fold(f64::NEG_INFINITY, f64::max);
    let t_tree = t_tree_max
        + t_levels[..depth]
            .iter()
            .map(|&tl| 2.0_f64.powf(tl - t_tree_max))
            .sum::<f64>()
            .log2()
        + tree_gate_offset;

    let t_tot = if !separate_stage2 && f_bkz == 0 && f_sieve == 0 {
        log2_sum(t_bkz, t_tree)
    } else {
        log2_sum3(t_bkz, t_sieve, t_tree)
    };

    if t_tot >= cur_cut {
        return None;
    }

    let ram_end = if is_quantum { depth } else { depth + 1 };
    let ram_used = m_list[..ram_end].iter().copied().fold(0.0_f64, f64::max);

    Some(SplitSieveOperatingPoint {
        t_tot,
        t_bkz,
        t_sieve,
        t_tree,
        ram: ram_used,
        beta,
        beta_sieve: beta_s,
        f_bkz,
        f_sieve,
        k1,
        depth,
        r_step,
        taus: tau_idxs.iter().map(|&i| ALL_TAUS[i]).collect(),
        g_sched: g[..depth].to_vec(),
        gh_ratio,
    })
}

/// Configurable Split-Sieve (+ optional two-stage D4f) concrete Core-SVP estimator
/// operating on any `ProblemSpec`.
#[derive(Debug, Clone, Copy)]
pub struct SplitSieveEstimator {
    pub slack: SieveSlack,
    pub ram_budget: RamBudget,
    pub d4f: D4fModel,
    pub metric: CostMetric,
    pub passive_only: bool,
    pub allow_rotations: bool,
    pub use_rescaling: bool,
    /// Optional explicit `(beta_lo, beta_hi)` search window; auto-bracketed around the
    /// Dilithium randomized baseline when `None`.
    pub beta_range: Option<(usize, usize)>,
}

impl Default for SplitSieveEstimator {
    fn default() -> Self {
        Self {
            slack: SieveSlack::Nominal,
            ram_budget: RamBudget::DEFAULT_EXPANDED,
            d4f: D4fModel::None,
            metric: CostMetric::ClassicalCoreSvp,
            passive_only: false,
            allow_rotations: false,
            use_rescaling: true,
            beta_range: None,
        }
    }
}

impl SplitSieveEstimator {
    /// Run full step-1 parallel optimization over `beta` with exact branch-and-bound pruning
    /// (`AtomicU64` shared cutoff across threads) and return the optimal operating point.
    pub fn optimize(&self, spec: &ProblemSpec) -> Option<SplitSieveOperatingPoint> {
        let le = LatticeEstimatorModel::new(self.slack, self.use_rescaling)
            .with_metric(self.metric)
            .evaluate(spec);
        let rand_base = DilithiumRandomizedModel::new(self.slack, self.use_rescaling)
            .with_metric(self.metric)
            .evaluate(spec);
        let d4f = self.metric.effective_d4f(self.d4f);
        let is_gates = self.metric.is_concrete_gates();
        let is_quantum = self.metric.is_quantum();
        let tree_gate_offset = self.metric.tree_gate_offset();

        let (beta_lo, beta_hi) = self.beta_range.unwrap_or_else(|| {
            let center = rand_base.beta.max(100);
            let lo = center.saturating_sub(80).max(80);
            let hi = (center + 60).min(spec.m().max(1300));
            (lo, hi)
        });

        let (ram_cap, eta_cands): (f64, Vec<f64>) = match self.ram_budget {
            RamBudget::Strict => (1e9, vec![C_MEM_SIEVE]),
            RamBudget::Expanded { max_eta } => {
                let mut etas = vec![C_MEM_SIEVE];
                for &e in &[0.220, 0.230, 0.238] {
                    if e <= max_eta + 1e-9 {
                        etas.push(e);
                    }
                }
                (le.ram_bits, etas)
            }
            RamBudget::Unbounded => (1e9, vec![C_MEM_SIEVE, 0.220, 0.230, 0.238, 0.250]),
        };

        let (surv_085, surv_100) = cached_log_survs();
        let (tau3_list, tau4_list) = cached_tau_schedules();

        let q = spec.q.as_f64();
        let s_z = spec.bound.bound_z() as f64;
        let s_r = spec.bound.bound_r() as f64;
        let n = spec.n();
        let m = spec.m();
        let m_z = spec.a_cols();
        let wz = if self.use_rescaling {
            spec.bound.diagonal_weight()
        } else {
            1.0
        };
        let slack = self.slack.factor();
        let ring_dim = spec.ring_dim().unwrap_or(1);
        let logq = q.log2();
        let vol_logq = n as f64 + (m_z as f64) * wz.log2() / logq;

        // Shared cross-thread branch-and-bound cutoff (monotonically decreasing upper bound).
        let global_cut = AtomicU64::new(f64::INFINITY.to_bits());

        (beta_lo..=beta_hi)
            .into_par_iter()
            .filter_map(|beta| {
                let f_bkz = d4f_dimensions(d4f, beta);
                let (k1_nat, _) = zshape_k1_l1(m, q, vol_logq, beta);
                let k1_max = (k1_nat + 120).min(n.saturating_sub(50));
                let eff_dim_floor = m.saturating_sub(k1_max);
                let fs_cands: Vec<usize> = if is_gates {
                    self.metric
                        .stage2_fs_candidates(d4f, beta, f_bkz, eff_dim_floor)
                } else {
                    match d4f {
                        D4fModel::None => vec![0],
                        D4fModel::Conservative | D4fModel::StandardDucas18 => {
                            let mut v: Vec<usize> = [-8isize, -4, 0, 4, 8]
                                .iter()
                                .map(|&df| (f_bkz as isize + df).max(0) as usize)
                                .collect();
                            v.sort_unstable();
                            v.dedup();
                            v
                        }
                    }
                };

                let t_bkz_floor = self.metric.bkz_cost_log2(beta, f_bkz, eff_dim_floor);
                let mut cur_cut = f64::from_bits(global_cut.load(Ordering::Relaxed));
                if t_bkz_floor >= cur_cut {
                    return None;
                }

                let mut k1_cands: Vec<(usize, f64)> = Vec::new();
                let mut k1_raw: Vec<usize> = (k1_nat..=k1_max).step_by(4).collect();
                if self.allow_rotations
                    && ring_dim > 1
                    && k1_nat <= ring_dim
                    && ring_dim < n
                    && !k1_raw.contains(&ring_dim)
                {
                    k1_raw.push(ring_dim);
                }
                for k1 in k1_raw {
                    if k1 < n {
                        let (k1_rem, l1) = l1_after_peel(n, m, q, k1, beta, wz, m_z);
                        if k1_rem == 0 {
                            k1_cands.push((k1, l1));
                        }
                    }
                }
                if k1_cands.is_empty() {
                    return None;
                }

                let mut best: Option<SplitSieveOperatingPoint> = None;

                for &f_sieve in &fs_cands {
                    if beta <= f_sieve + 60 {
                        continue;
                    }
                    let beta_s = beta - f_sieve;
                    let t_sieve = self.metric.single_sieve_cost_log2(beta_s);
                    let separate_stage2 = is_gates || f_bkz != 0 || f_sieve != 0;
                    let t_base_floor = if !separate_stage2 {
                        t_bkz_floor
                    } else {
                        log2_sum(t_bkz_floor, t_sieve)
                    };
                    cur_cut = cur_cut.min(f64::from_bits(global_cut.load(Ordering::Relaxed)));
                    if t_base_floor >= cur_cut {
                        continue;
                    }

                    let gh_ratio = d4f_gh_ratio(beta, f_sieve);

                    let pcap_arr: [f64; 15] =
                        std::array::from_fn(|i| p_cap_exact_log2(ALL_TAUS[i], beta_s));
                    let gam_tables: [GamTable; 15] = std::array::from_fn(|i| {
                        GamTable::build(ALL_TAUS[i], beta_s, self.passive_only)
                    });

                    for &(k1, l1) in &k1_cands {
                        let m_r2 = n - k1;
                        let t_bkz = self.metric.bkz_cost_log2(beta, f_bkz, m_z + m_r2);
                        let t_base_min = if !separate_stage2 {
                            t_bkz
                        } else {
                            log2_sum(t_bkz, t_sieve)
                        };
                        if t_base_min >= cur_cut {
                            continue;
                        }
                        let log_rot_1 = if self.allow_rotations && ring_dim > 1 && k1 == ring_dim {
                            (ring_dim as f64).log2()
                        } else {
                            0.0
                        };
                        for &(r_step, log_survs) in &[(0.85_f64, surv_085), (1.00_f64, surv_100)] {
                            for &eta_max in &eta_cands {
                                let eval_ctx = TreeEvalCtx {
                                    s_z,
                                    s_r,
                                    q,
                                    m_z,
                                    m_r2,
                                    wz,
                                    l1,
                                    beta,
                                    beta_s,
                                    gh_ratio,
                                    k1,
                                    r_step,
                                    log_survs,
                                    slack,
                                    eta_max,
                                    ram_cap,
                                    log_rot_1,
                                    f_bkz,
                                    f_sieve,
                                    t_bkz,
                                    t_sieve,
                                    tree_gate_offset,
                                    separate_stage2,
                                    is_quantum,
                                    pcap_arr: &pcap_arr,
                                    gam_tables: &gam_tables,
                                };
                                for taus in tau3_list {
                                    if let Some(res) = evaluate_tree(&eval_ctx, taus, cur_cut) {
                                        cur_cut = res.t_tot;
                                        if res.t_tot >= 0.0 {
                                            global_cut
                                                .fetch_min(res.t_tot.to_bits(), Ordering::Relaxed);
                                        }
                                        best = Some(res);
                                    }
                                }
                                for taus in tau4_list {
                                    if let Some(res) = evaluate_tree(&eval_ctx, taus, cur_cut) {
                                        cur_cut = res.t_tot;
                                        if res.t_tot >= 0.0 {
                                            global_cut
                                                .fetch_min(res.t_tot.to_bits(), Ordering::Relaxed);
                                        }
                                        best = Some(res);
                                    }
                                }
                            }
                        }
                    }
                }
                best
            })
            .reduce_with(|a, b| {
                if a.t_tot < b.t_tot - 1e-12
                    || ((a.t_tot - b.t_tot).abs() <= 1e-12 && a.beta < b.beta)
                {
                    a
                } else {
                    b
                }
            })
    }
}

impl CostEstimator for SplitSieveEstimator {
    fn model_name(&self) -> &str {
        match (self.ram_budget, self.passive_only) {
            (RamBudget::Strict, true) => "split-strict-passive",
            (RamBudget::Strict, false) => "split-strict-bdgl",
            (RamBudget::Expanded { .. }, true) => "split-expanded-passive",
            (RamBudget::Expanded { .. }, false) => "split-expanded",
            (RamBudget::Unbounded, true) => "split-unbounded-passive",
            (RamBudget::Unbounded, false) => "split-unbounded",
        }
    }

    fn display_name(&self) -> &str {
        match (self.ram_budget, self.passive_only) {
            (RamBudget::Strict, true) => "Split Strict (Pass)",
            (RamBudget::Strict, false) => "Split Strict (BDGL)",
            (RamBudget::Expanded { .. }, true) => "Split Exp. (Pass)",
            (RamBudget::Expanded { .. }, false) => "Split Exp.",
            (RamBudget::Unbounded, true) => "Split Unb. (Pass)",
            (RamBudget::Unbounded, false) => "Split Unb.",
        }
    }

    fn estimate(&self, spec: &ProblemSpec) -> Option<SecurityEstimate> {
        let op = self.optimize(spec)?;
        Some(SecurityEstimate {
            model: self.model_name().into(),
            target_id: spec.id.clone(),
            metric: self.metric,
            core_svp_bits: op.t_tot,
            ram_bits: op.ram,
            beta: op.beta,
            k1: op.k1,
            notes: format!(
                "L={}, beta_s={}, f_bkz={}, f_s={}, t_tree={:.1}",
                1usize << op.depth,
                op.beta_sieve,
                op.f_bkz,
                op.f_sieve,
                op.t_tree
            ),
        })
    }
}
