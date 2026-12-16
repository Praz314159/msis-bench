use std::collections::BTreeMap;

use msis_model::{D4fModel, ProblemSpec, RamBudget, SieveSlack};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use crate::baselines::{
    CostEstimator, CostMetric, DilithiumRandomizedModel, LatticeEstimatorModel, SecurityEstimate,
};
use crate::geometry::{
    delta_bkz, f_ducas, f_zzq_conservative, iterated_trunc_tri_surv, l1_after_peel,
    p_cap_exact_log2, p_z2_log2, zshape_k1_l1, C_MEM_SIEVE,
};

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

/// Exact `log2` runtime of one Split-Sieve merge level (Algorithms 2 & 3).
#[allow(clippy::too_many_arguments)]
fn level_bdgl_time_log2(
    log_m_in: f64,
    log_m_out: f64,
    g_new: usize,
    g_prev: usize,
    rho_l: f64,
    r_step: f64,
    log_p_ex: f64,
    tau: f64,
    beta_ang: usize,
    log_p_cap: f64,
    passive_only: bool,
    log_rot: f64,
) -> f64 {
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

    let mut b_cands = Vec::with_capacity(16);
    if g_new == 0 {
        b_cands.push(1usize);
    } else {
        let max_b = (1.0 / rho_l).floor().max(1.0) as usize;
        for &cand in &[
            1usize,
            max_b,
            ((0.5 / rho_l) as usize).max(1),
            ((0.75 / rho_l) as usize).max(1),
            ((0.25 / rho_l) as usize).max(1),
        ] {
            if cand <= max_b && !b_cands.contains(&cand) {
                b_cands.push(cand);
            }
        }
        let mut cur = 1usize;
        while cur <= max_b {
            if !b_cands.contains(&cur) {
                b_cands.push(cur);
            }
            cur = ((cur as f64) * 1.5) as usize + 1;
        }
    }

    let avg_log_psurv = if g_prev > 0 {
        log_p_ex / (g_prev as f64)
    } else {
        0.0
    };
    let log_phit_ex = (-1.0 - avg_log_psurv).min(0.0);

    let mut gam_cands = Vec::with_capacity(30);
    gam_cands.push((0.0_f64, 0.0_f64));
    if !passive_only && tau > 1e-6 {
        let g_max = (0.5 * (1.0 + tau)).sqrt() * 0.995;
        let bf = beta_ang as f64;
        for idx in 1..28 {
            let gam = g_max * (idx as f64) / 28.0;
            let q2_log = 0.5 * bf * (1.0 - gam * gam).log2();
            let num = 1.0 - 2.0 * gam * gam / (1.0 + tau);
            if num <= 0.0 {
                continue;
            }
            let p2_log = (0.5 * bf * (num.log2() - (1.0 - gam * gam).log2())).min(0.0);
            gam_cands.push((q2_log, p2_log));
        }
    }

    let log_lin = log_m_in + log_rot;
    let mut best_t = 1e9_f64;

    for &b in &b_cands {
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

        for &(log_q2, log_p2) in &gam_cands {
            let mut k_cands = [0usize; 8];
            let mut k_len = 0usize;
            let mut push_k = |k: usize| {
                if k <= g_prev && !k_cands[..k_len].contains(&k) && k_len < 8 {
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
            }

            for &k_ex in &k_cands[..k_len] {
                let log_avail_after_ex = log_avail + (k_ex as f64) * log_phit_ex;
                if log_avail_after_ex < log_m_out - 1e-9 {
                    continue;
                }
                let log_coll = log_n_pair + log_q1_new - (k_ex as f64) + log_q2;
                let log_p_hit_batch = log_p1_new + log_p2;
                let log_s = (log_m_out - (log_avail_after_ex + log_p_hit_batch)).max(0.0);
                let t = log_s + log_lin.max(log_coll);
                if t < best_t {
                    best_t = t;
                }
            }
        }
    }
    best_t
}

#[allow(clippy::too_many_arguments)]
fn evaluate_tree(
    spec: &ProblemSpec,
    use_rescaling: bool,
    beta: usize,
    k1: usize,
    taus: &[f64],
    r_step: f64,
    log_survs: &[f64],
    slack: f64,
    eta_max: f64,
    ram_cap: f64,
    passive_only: bool,
    allow_rot: bool,
    f_bkz: usize,
    f_sieve: usize,
    svp_slope: f64,
    pcap_cache: &BTreeMap<u32, f64>,
) -> Option<SplitSieveOperatingPoint> {
    let depth = taus.len();
    let n = spec.n();
    let m = spec.m();
    let m_z = spec.a_cols();
    if k1 >= n {
        return None;
    }
    let m_r2 = n - k1;
    let m2 = m_z + m_r2;
    let q = spec.q.as_f64();
    let wz = if use_rescaling {
        spec.bound.diagonal_weight()
    } else {
        1.0
    };

    let (k1_rem, l1) = l1_after_peel(n, m, q, k1, beta, wz, m_z);
    if k1_rem > 0 {
        return None;
    }
    if beta <= f_sieve + 60 {
        return None;
    }
    let beta_s = beta - f_sieve;
    let gh_ratio = if f_sieve > 0 {
        ((beta_s as f64) / (beta as f64)).sqrt() * delta_bkz(beta).powi(f_sieve as i32)
    } else {
        1.0
    };

    let r0 = slack * l1 * gh_ratio;
    let mut r_list = [0.0_f64; 5];
    r_list[0] = r0;
    for (i, &tau) in taus.iter().enumerate() {
        r_list[i + 1] = r_list[i] * (2.0 * (1.0 - tau)).sqrt();
    }
    let r_fin = r_list[depth];

    let sig_fin = r_fin / (m2 as f64).sqrt();
    let lp_z2 = p_z2_log2(
        sig_fin,
        spec.bound.bound_z() as f64,
        m_z,
        spec.bound.bound_r() as f64,
        m_r2,
        wz,
    );
    if lp_z2 <= -1e8 {
        return None;
    }
    let n_req_log2 = -lp_z2;

    let m0_log = C_MEM_SIEVE * (beta_s as f64);
    let mut m_list = [0.0_f64; 5];
    m_list[0] = m0_log;
    for l in 1..depth {
        let mut cap_l = ram_cap.min(eta_max * (beta_s as f64));
        if r_list[l] > l1 * gh_ratio {
            let mink_l = (beta_s as f64) * (r_list[l] / (l1 * gh_ratio)).log2();
            cap_l = cap_l.min(m0_log.max(mink_l));
        }
        m_list[l] = cap_l;
    }
    m_list[depth] = n_req_log2;

    let ring_dim = spec.ring_dim().unwrap_or(1);
    let log_rot_1 = if allow_rot && ring_dim > 1 && k1 == ring_dim {
        (ring_dim as f64).log2()
    } else {
        0.0
    };

    let mut log_pcaps = [0.0_f64; 4];
    for (i, &tau) in taus.iter().enumerate() {
        let key = (tau * 1000.0).round() as u32;
        log_pcaps[i] = *pcap_cache.get(&key)?;
    }

    let s_r = spec.bound.bound_r() as f64;
    let mut rhos = [0.0_f64; 4];
    for (j, slot) in rhos.iter_mut().enumerate().take(depth) {
        *slot = s_r * r_step.powi((depth - 1 - j) as i32) / q;
    }

    let mut b_rhs = [0.0_f64; 4];
    let mut c_cost = [0.0_f64; 4];
    for j in 0..depth {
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
        t_levels[j] = level_bdgl_time_log2(
            m_list[j],
            m_list[j + 1],
            g[j],
            g_prev,
            rhos[j],
            r_step,
            log_pex,
            taus[j],
            beta_s,
            log_pcaps[j],
            passive_only,
            rot_j,
        );
        if t_levels[j] >= 1e8 {
            return None;
        }
        g_prev += g[j];
    }

    let t_bkz = svp_slope * ((beta - f_bkz) as f64);
    let t_sieve = svp_slope * (beta_s as f64);

    let t_tree_max = t_levels[..depth]
        .iter()
        .copied()
        .fold(f64::NEG_INFINITY, f64::max);
    let t_tree = t_tree_max
        + t_levels[..depth]
            .iter()
            .map(|&tl| 2.0_f64.powf(tl - t_tree_max))
            .sum::<f64>()
            .log2();

    let t_tot = if f_bkz == 0 && f_sieve == 0 {
        let mx = t_bkz.max(t_tree);
        mx + (2.0_f64.powf(t_bkz - mx) + 2.0_f64.powf(t_tree - mx)).log2()
    } else {
        let mx = t_bkz.max(t_sieve).max(t_tree);
        mx + (2.0_f64.powf(t_bkz - mx) + 2.0_f64.powf(t_sieve - mx) + 2.0_f64.powf(t_tree - mx))
            .log2()
    };

    let ram_used = m_list[..=depth].iter().copied().fold(0.0_f64, f64::max);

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
        taus: taus.to_vec(),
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
    /// Run full step-1 parallel optimization over `beta` and return the optimal operating point.
    pub fn optimize(&self, spec: &ProblemSpec) -> Option<SplitSieveOperatingPoint> {
        let le = LatticeEstimatorModel::new(self.slack, self.use_rescaling)
            .with_metric(self.metric)
            .evaluate(spec);
        let rand_base = DilithiumRandomizedModel::new(self.slack, self.use_rescaling)
            .with_metric(self.metric)
            .evaluate(spec);
        let svp_slope = self.metric.svp_slope();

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

        let surv_085: Vec<f64> = iterated_trunc_tri_surv(0.85, 4, 400)
            .into_iter()
            .map(f64::log2)
            .collect();
        let surv_100: Vec<f64> = iterated_trunc_tri_surv(1.00, 4, 400)
            .into_iter()
            .map(f64::log2)
            .collect();

        let mut tau3_list = Vec::new();
        for &t1 in &[0.16, 0.20, 0.24, 0.28, 0.32, 0.36] {
            for &t2 in &[0.12, 0.16, 0.20, 0.24, 0.28] {
                if t2 <= t1 + 1e-9 {
                    for &t3 in &[0.06, 0.10, 0.14, 0.18, 0.22] {
                        if t3 <= t2 + 1e-9 {
                            tau3_list.push([t1, t2, t3]);
                        }
                    }
                }
            }
        }
        let mut tau4_list = Vec::new();
        for &t1 in &[0.18, 0.22, 0.26, 0.30, 0.34] {
            for &t2 in &[0.14, 0.18, 0.22, 0.26] {
                if t2 <= t1 + 1e-9 {
                    for &t3 in &[0.10, 0.14, 0.18, 0.22] {
                        if t3 <= t2 + 1e-9 {
                            for &t4 in &[0.06, 0.10, 0.14] {
                                if t4 <= t3 + 1e-9 {
                                    tau4_list.push([t1, t2, t3, t4]);
                                }
                            }
                        }
                    }
                }
            }
        }

        let all_taus: [f64; 15] = [
            0.06, 0.10, 0.12, 0.14, 0.16, 0.18, 0.20, 0.22, 0.24, 0.26, 0.28, 0.30, 0.32, 0.34,
            0.36,
        ];
        let q = spec.q.as_f64();
        let m_z = spec.a_cols();
        let wz = if self.use_rescaling {
            spec.bound.diagonal_weight()
        } else {
            1.0
        };
        let slack = self.slack.factor();
        let ring_dim = spec.ring_dim().unwrap_or(1);

        (beta_lo..=beta_hi)
            .into_par_iter()
            .filter_map(|beta| {
                let f_bkz = match self.d4f {
                    D4fModel::None => 0,
                    D4fModel::Conservative => f_zzq_conservative(beta),
                    D4fModel::StandardDucas18 => f_ducas(beta),
                };
                let fs_cands: Vec<usize> = match self.d4f {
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
                };

                let logq = q.log2();
                let vol_logq = spec.n() as f64 + (m_z as f64) * wz.log2() / logq;
                let (k1_nat, _) = zshape_k1_l1(spec.m(), q, vol_logq, beta);
                let k1_max = (k1_nat + 120).min(spec.n().saturating_sub(50));
                let mut k1_cands: Vec<usize> = (k1_nat..=k1_max).step_by(4).collect();
                if self.allow_rotations
                    && ring_dim > 1
                    && k1_nat <= ring_dim
                    && ring_dim < spec.n()
                    && !k1_cands.contains(&ring_dim)
                {
                    k1_cands.push(ring_dim);
                }

                let mut best: Option<SplitSieveOperatingPoint> = None;

                for &f_sieve in &fs_cands {
                    if beta <= f_sieve + 60 {
                        continue;
                    }
                    let beta_s = beta - f_sieve;
                    let mut pcap_cache = BTreeMap::new();
                    for &tau in &all_taus {
                        let key = (tau * 1000.0).round() as u32;
                        pcap_cache.insert(key, p_cap_exact_log2(tau, beta_s));
                    }

                    for &eta_max in &eta_cands {
                        for &k1 in &k1_cands {
                            for &(r_step, log_survs) in &[(0.85, &surv_085), (1.00, &surv_100)] {
                                for taus in &tau3_list {
                                    if let Some(res) = evaluate_tree(
                                        spec,
                                        self.use_rescaling,
                                        beta,
                                        k1,
                                        taus,
                                        r_step,
                                        log_survs,
                                        slack,
                                        eta_max,
                                        ram_cap,
                                        self.passive_only,
                                        self.allow_rotations,
                                        f_bkz,
                                        f_sieve,
                                        svp_slope,
                                        &pcap_cache,
                                    ) {
                                        if best.as_ref().is_none_or(|b| res.t_tot < b.t_tot) {
                                            best = Some(res);
                                        }
                                    }
                                }
                                for taus in &tau4_list {
                                    if let Some(res) = evaluate_tree(
                                        spec,
                                        self.use_rescaling,
                                        beta,
                                        k1,
                                        taus,
                                        r_step,
                                        log_survs,
                                        slack,
                                        eta_max,
                                        ram_cap,
                                        self.passive_only,
                                        self.allow_rotations,
                                        f_bkz,
                                        f_sieve,
                                        svp_slope,
                                        &pcap_cache,
                                    ) {
                                        if best.as_ref().is_none_or(|b| res.t_tot < b.t_tot) {
                                            best = Some(res);
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
                best
            })
            .reduce_with(|a, b| if a.t_tot <= b.t_tot { a } else { b })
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
