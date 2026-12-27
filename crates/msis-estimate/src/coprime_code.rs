use std::f64::consts::LN_2;
use std::sync::atomic::{AtomicU64, Ordering};

use msis_model::{D4fModel, ProblemSpec, RamBudget, SieveSlack};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use crate::baselines::{
    log2_sum, log2_sum3, CostEstimator, CostMetric, DilithiumRandomizedModel,
    LatticeEstimatorModel, SecurityEstimate,
};
use crate::geometry::{
    delta_0, f_ducas, f_zzq_conservative, l1_after_peel, p_cap_fast_log2, p_z2_log2,
    quenched_torus_kkt_curve, zshape_k1_l1, TorusBallTable, C_MEM_SIEVE,
};
use crate::spherical_split_sieve::{
    eta_profiles, kkt_product_bdgl_time_log2, precompute_z1_schedules, search_staggered_tree,
    SphericalSplitSieveEstimator, StaggeredSearchCtx, TAU_Z2_VALS,
};

/// Rankin-safe Coprime-Code sublattice parameters for
/// `Lambda' = Lambda_q^perp(H) cap Lambda_{p'}^perp(C)` with `gcd(p', q) = 1`.
#[derive(Debug, Clone, Copy, Default, Serialize, Deserialize)]
pub struct CoprimeCodeParams {
    /// Small prime `p' > target_ratio` coprime to `q` (`1` when no code is needed).
    pub p_code: usize,
    /// Number of parity-check rows `r` over `F_{p'}` (`0` when no code is needed).
    pub r_rows: usize,
    /// Total log2 sublattice index `r * log2(p')`.
    pub overhead_bits: f64,
    /// Minimum-norm Gilbert–Varshamov bit requirement `log2(2 * |B_2^m(target_ratio) cap Z^m \ {0}|)`.
    pub gv_bits: f64,
    /// Rankin sublattice-volume dominance floor `(log2(target_ratio))^2 / (4 * log2(delta_0(beta)))`.
    pub rankin_delta_area: f64,
}

/// Exact two-condition Rankin-safe Coprime-Code sublattice overhead for removing all trivial
/// `q Z^m` vectors (and dense rank-`k` trivial sublattices such as `q D_m`) up to Euclidean
/// radius `target_ratio * q` in dimension `m` under `BKZ-beta`.
///
/// Enforces:
/// 1. **Minimum Norm:** `p' > target_ratio` and `r * log2(p') >= log2(2 * N_Z(m, target_ratio))`,
///    where `N_Z` is computed exactly via integer-ball theta-polynomial exponentiation for
///    `target_ratio <= 5.0` and bounded strictly above via the Jacobi-theta Markov saddlepoint
///    for `target_ratio > 5.0`.
/// 2. **Rankin Sublattice-Volume Dominance:** `r * log2(p') >= Delta_area + 4.0`, where
///    `Delta_area = (log2(target_ratio))^2 / (4 * log2(delta_0(beta)))`, ensuring every rank-`k`
///    trivial sublattice has determinant strictly above the smooth-GSA prefix volume.
pub fn coprime_code_overhead(m: usize, target_ratio: f64, beta: usize) -> CoprimeCodeParams {
    if !target_ratio.is_finite() || target_ratio <= 1.0 || m == 0 {
        return CoprimeCodeParams {
            p_code: 1,
            r_rows: 0,
            overhead_bits: 0.0,
            gv_bits: 0.0,
            rankin_delta_area: 0.0,
        };
    }

    const SMALL_PRIMES: [usize; 25] = [
        2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89,
        97,
    ];
    let p_code = SMALL_PRIMES
        .iter()
        .copied()
        .find(|&p| (p as f64) > target_ratio)
        .unwrap_or_else(|| {
            let mut cand = (target_ratio.floor() as usize) + 1;
            if cand.is_multiple_of(2) {
                cand += 1;
            }
            while {
                let mut d = 3usize;
                let mut is_comp = false;
                while d * d <= cand {
                    if cand.is_multiple_of(d) {
                        is_comp = true;
                        break;
                    }
                    d += 2;
                }
                is_comp
            } {
                cand += 2;
            }
            cand
        });

    let log_nz = if target_ratio <= 5.0 {
        let t_max = (target_ratio * target_ratio).floor() as usize;
        let max_a = (t_max as f64).sqrt().floor() as usize;
        let mut poly = vec![0.0_f64; t_max + 1];
        poly[0] = 1.0;
        for a in 1..=max_a {
            poly[a * a] += 2.0;
        }
        let poly_mul = |p1: &[f64], p2: &[f64]| -> Vec<f64> {
            let mut out = vec![0.0_f64; t_max + 1];
            for i in 0..=t_max {
                if p1[i] == 0.0 {
                    continue;
                }
                for j in 0..=(t_max - i) {
                    out[i + j] += p1[i] * p2[j];
                }
            }
            out
        };
        let mut res = vec![0.0_f64; t_max + 1];
        res[0] = 1.0;
        let mut base = poly;
        let mut e = m;
        while e > 0 {
            if e & 1 == 1 {
                res = poly_mul(&res, &base);
            }
            base = poly_mul(&base, &base);
            e >>= 1;
        }
        res[1..].iter().sum::<f64>().max(1.0).ln()
    } else {
        // Strict Jacobi-theta Markov upper bound: inf_{t > 0} (m * ln theta_3(e^{-t}) + t * R^2).
        let r2 = target_ratio * target_ratio;
        let mf = m as f64;
        let eval_theta = |t: f64| -> f64 {
            let mut sum = 1.0_f64;
            let mut k = 1usize;
            loop {
                let term = 2.0 * (-t * ((k * k) as f64)).exp();
                sum += term;
                if term < 1e-15 * sum || k > 250 {
                    break;
                }
                k += 1;
            }
            mf * sum.ln() + t * r2
        };
        let (mut a, mut b) = (-8.0_f64, 3.0_f64);
        let gr = 0.618_033_988_749_894_9_f64;
        let (mut c, mut d) = (b - gr * (b - a), a + gr * (b - a));
        let (mut fc, mut fd) = (eval_theta(c.exp()), eval_theta(d.exp()));
        for _ in 0..48 {
            if fc < fd {
                b = d;
                d = c;
                fd = fc;
                c = b - gr * (b - a);
                fc = eval_theta(c.exp());
            } else {
                a = c;
                c = d;
                fc = fd;
                d = a + gr * (b - a);
                fd = eval_theta(d.exp());
            }
        }
        fc.min(fd)
    };

    let gv_bits = (log_nz + LN_2) / LN_2;
    let rankin_delta_area = target_ratio.log2().powi(2) / (4.0 * delta_0(beta).log2());
    let req_bits = gv_bits.max(rankin_delta_area + 4.0);
    let log2_p = (p_code as f64).log2();
    let r_rows = (req_bits / log2_p).ceil().max(1.0) as usize;
    CoprimeCodeParams {
        p_code,
        r_rows,
        overhead_bits: (r_rows as f64) * log2_p,
        gv_bits,
        rankin_delta_area,
    }
}

/// Fixed-point smooth-GSA leading norm `ell_1(Lambda_2')` and optimal effective column count
/// `(m_z_eff, m_r2_eff)` for a Rankin-safe Coprime-Code sublattice of `Lambda_2`.
pub fn smooth_l1_with_code(
    n2: usize,
    m2: usize,
    m_z: usize,
    q: f64,
    beta: usize,
    wz: f64,
) -> (f64, usize, usize, CoprimeCodeParams) {
    let logd = delta_0(beta).log2();
    let logq = q.log2();
    let log_wz = wz.log2();
    let mut code = CoprimeCodeParams::default();
    let mut m_eff = m2;
    let mut l1 = q;

    for _ in 0..6 {
        // Note: optimal column dropping reduces `m_z` while retaining all `n2` identity rows.
        let m_z_cur = m_eff.saturating_sub(n2).min(m_z);
        let vol_bits = (n2 as f64) * logq + (m_z_cur as f64) * log_wz + code.overhead_bits;
        let m_star = (vol_bits / logd).sqrt();
        let (me, log_l1) = if m_star < (m2 as f64) {
            let me_clamped = (m_star.round() as usize).clamp(n2 + 1, m2);
            let mz_new = me_clamped.saturating_sub(n2).min(m_z);
            let vol_new = (n2 as f64) * logq + (mz_new as f64) * log_wz + code.overhead_bits;
            (
                me_clamped,
                vol_new / (me_clamped as f64) + ((me_clamped - 1) as f64) * logd,
            )
        } else {
            let vol_full = (n2 as f64) * logq + (m_z as f64) * log_wz + code.overhead_bits;
            (m2, vol_full / (m2 as f64) + ((m2 - 1) as f64) * logd)
        };
        m_eff = me;
        l1 = 2.0_f64.powf(log_l1);
        if l1 <= q * (1.0 + 1e-9) {
            code = coprime_code_overhead(m_eff, 1.0, beta);
            break;
        }
        let next_code = coprime_code_overhead(m_eff, (l1 / q) * 1.02, beta);
        if (next_code.overhead_bits - code.overhead_bits).abs() < 1e-6 {
            code = next_code;
            break;
        }
        code = next_code;
    }

    let m_z_eff = m_eff.saturating_sub(n2).min(m_z);
    let m_r2_eff = m_eff.saturating_sub(m_z_eff);
    (l1, m_z_eff, m_r2_eff, code)
}

/// Operating point for constructive single-vector (`L = 1`) Coprime-Code BKZ.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CoprimeCodeSingleVectorOperatingPoint {
    pub t_tot: f64,
    pub ram: f64,
    pub beta: usize,
    pub beta_sieve: usize,
    pub f_bkz: usize,
    pub gh_ratio: f64,
    pub l1_over_q: f64,
    pub code: CoprimeCodeParams,
}

/// Constructive single-vector (`L = 1`) plain `l_2`-BKZ estimator on the Coprime-Code sublattice
/// `Lambda' = Lambda_q^perp(H) cap Lambda_{p'}^perp(C)` (`gcd(p', q) = 1`).
///
/// Constructively realizes Dilithium's hypothetical "randomized basis" assumption (`dilithium-rand`)
/// on a genuine integer sublattice with zero merge tree and zero extra RAM beyond the sieve list.
#[derive(Debug, Clone)]
pub struct CoprimeCodeSingleVectorEstimator {
    pub slack: SieveSlack,
    pub d4f: D4fModel,
    pub metric: CostMetric,
    pub use_rescaling: bool,
    pub beta_range: Option<(usize, usize)>,
}

impl Default for CoprimeCodeSingleVectorEstimator {
    fn default() -> Self {
        Self {
            slack: SieveSlack::Nominal,
            d4f: D4fModel::None,
            metric: CostMetric::ClassicalCoreSvp,
            use_rescaling: false,
            beta_range: None,
        }
    }
}

impl CoprimeCodeSingleVectorEstimator {
    pub fn optimize(&self, spec: &ProblemSpec) -> Option<CoprimeCodeSingleVectorOperatingPoint> {
        let q = spec.q.as_f64();
        let s_z = spec.bound.bound_z() as f64;
        let s_r = spec.bound.bound_r() as f64;
        if !(0.0 < s_r / q && s_r / q < 0.5) {
            return None;
        }
        let wz = if self.use_rescaling {
            spec.bound.diagonal_weight()
        } else {
            1.0
        };
        let n = spec.n();
        let m = spec.m();
        let m_z = spec.a_cols();
        let slack = self.slack.factor();
        let d4f = self.metric.effective_d4f(self.d4f);
        let is_gates = self.metric.is_concrete_gates();

        let (b_lo, b_hi) = self.beta_range.unwrap_or_else(|| {
            let rand = DilithiumRandomizedModel::new(self.slack, self.use_rescaling)
                .with_metric(self.metric)
                .evaluate(spec);
            let f_ref = match d4f {
                D4fModel::None => 0,
                D4fModel::Conservative => f_zzq_conservative(rand.beta),
                D4fModel::StandardDucas18 => f_ducas(rand.beta),
            };
            let lo = rand.beta.saturating_sub(140).max(20.min(m));
            let hi = (rand.beta + f_ref + 120).min(m);
            (lo, hi.max(lo))
        });

        let mut best: Option<CoprimeCodeSingleVectorOperatingPoint> = None;
        for beta in b_lo..=b_hi {
            let f_bkz = match d4f {
                D4fModel::None => 0,
                D4fModel::Conservative => f_zzq_conservative(beta),
                D4fModel::StandardDucas18 => f_ducas(beta),
            };
            if beta <= f_bkz + 10 {
                continue;
            }
            let (l1, mze, mr2e, code) = smooth_l1_with_code(n, m, m_z, q, beta, wz);
            let m2 = mze + mr2e;
            let t_bkz = self.metric.bkz_cost_log2(beta, f_bkz, m2);
            if let Some(ref cur) = best {
                if t_bkz >= cur.t_tot {
                    if !is_gates {
                        break;
                    }
                    continue;
                }
            }

            if !is_gates {
                let beta_s = beta - f_bkz;
                let gh_ratio = if f_bkz > 0 {
                    ((beta_s as f64) / (beta as f64)).sqrt() * delta_0(beta).powi(f_bkz as i32)
                } else {
                    1.0
                };
                let r0 = slack * l1 * gh_ratio;
                let lp_z2 = p_z2_log2(r0 / (m2 as f64).sqrt(), s_z, mze, s_r, mr2e, wz);
                if lp_z2 <= -1e8 {
                    continue;
                }
                let m0 = C_MEM_SIEVE * (beta_s as f64);
                let t_tot = t_bkz + (-lp_z2 - m0).max(0.0);
                if best.as_ref().is_none_or(|b| t_tot < b.t_tot) {
                    best = Some(CoprimeCodeSingleVectorOperatingPoint {
                        t_tot,
                        ram: m0,
                        beta,
                        beta_sieve: beta_s,
                        f_bkz,
                        gh_ratio,
                        l1_over_q: l1 / q,
                        code,
                    });
                }
            } else {
                for f_sieve in self.metric.stage2_fs_candidates(d4f, beta, f_bkz, m2) {
                    if beta <= f_sieve + 20 {
                        continue;
                    }
                    let beta_s = beta - f_sieve;
                    let gh_ratio = if f_sieve > 0 {
                        ((beta_s as f64) / (beta as f64)).sqrt()
                            * delta_0(beta).powi(f_sieve as i32)
                    } else {
                        1.0
                    };
                    let r0 = slack * l1 * gh_ratio;
                    let lp_z2 = p_z2_log2(r0 / (m2 as f64).sqrt(), s_z, mze, s_r, mr2e, wz);
                    if lp_z2 <= -1e8 {
                        continue;
                    }
                    let m0 = C_MEM_SIEVE * (beta_s as f64);
                    let t_tot = log2_sum(t_bkz, self.metric.single_sieve_cost_log2(beta_s))
                        + (-lp_z2 - m0).max(0.0);
                    if best.as_ref().is_none_or(|b| t_tot < b.t_tot) {
                        best = Some(CoprimeCodeSingleVectorOperatingPoint {
                            t_tot,
                            ram: m0,
                            beta,
                            beta_sieve: beta_s,
                            f_bkz,
                            gh_ratio,
                            l1_over_q: l1 / q,
                            code,
                        });
                    }
                }
            }
        }
        best
    }
}

impl CostEstimator for CoprimeCodeSingleVectorEstimator {
    fn model_name(&self) -> &str {
        "code-l1"
    }

    fn display_name(&self) -> &str {
        "Coprime-Code L=1"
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
            k1: 0,
            notes: format!(
                "L=1, beta_s={}, f_bkz={}, l1={:.2}q, p'={}, r={} (+{:.0}b)",
                op.beta_sieve,
                op.f_bkz,
                op.l1_over_q,
                op.code.p_code,
                op.code.r_rows,
                op.code.overhead_bits
            ),
        })
    }
}

/// Operating point for Coprime-Code Under-Peeling + Staggered Spherical Zone-1 Split-Sieve.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CoprimeCodeSplitSieveOperatingPoint {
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
    pub k1_nat: usize,
    pub depth: usize,
    pub l1_over_q: f64,
    pub code: CoprimeCodeParams,
    pub gh_ratio: f64,
}

/// Coprime-Code Under-Peeling + Staggered Spherical Zone-1 Split-Sieve estimator.
///
/// Extends `SphericalSplitSieveEstimator` by allowing partial row-peeling (`0 <= k1 < k1_nat`)
/// while eliminating the residual `q`-plateau of `Lambda_2` via a Rankin-safe coprime-prime code
/// sublattice `Lambda_2' = Lambda_2 cap Lambda_{p'}^perp(C)`. Supports tree depths `t = 0` (`L = 1`),
/// `t = 1` (`L = 2` 2-sums), and `t in 2..=7` (full Staggered Spherical Zone-1 + Product-BDGL LSH),
/// reducing strictly to `SphericalSplitSieveEstimator` whenever `k1 >= k1_no_plat`.
#[derive(Debug, Clone)]
pub struct CoprimeCodeSplitSieveEstimator {
    pub slack: SieveSlack,
    pub ram_budget: RamBudget,
    pub d4f: D4fModel,
    pub metric: CostMetric,
    pub use_rescaling: bool,
    pub beta_range: Option<(usize, usize)>,
}

impl Default for CoprimeCodeSplitSieveEstimator {
    fn default() -> Self {
        Self {
            slack: SieveSlack::Nominal,
            ram_budget: SphericalSplitSieveEstimator::DEFAULT_EXPANDED_BUDGET,
            d4f: D4fModel::None,
            metric: CostMetric::ClassicalCoreSvp,
            use_rescaling: false,
            beta_range: None,
        }
    }
}

struct K1GridCfg {
    n: usize,
    m: usize,
    m_z: usize,
    q: f64,
    wz: f64,
    beta: usize,
    k1_no_plat: usize,
    k1_hi: usize,
    step_k: usize,
    k1_center: Option<usize>,
}

/// Build the compact candidate `k1` grid for one `beta` and precompute smooth `l1` + optimal
/// Coprime-Code parameters once outside the `f_sieve` loop.
fn build_coprime_k1_precomp(cfg: &K1GridCfg) -> Vec<(usize, f64, usize, usize, CoprimeCodeParams)> {
    let mut k1_grid = Vec::with_capacity(64);
    k1_grid.push(0usize);
    if let Some(kc) = cfg.k1_center {
        if kc <= cfg.k1_hi && !k1_grid.contains(&kc) {
            k1_grid.push(kc);
        }
        if cfg.k1_no_plat <= cfg.k1_hi && !k1_grid.contains(&cfg.k1_no_plat) {
            k1_grid.push(cfg.k1_no_plat);
        }
        let mut k = cfg.step_k;
        while k <= cfg.k1_hi {
            if !k1_grid.contains(&k) {
                k1_grid.push(k);
            }
            k += cfg.step_k;
        }
        let mut k = cfg.k1_no_plat;
        while k <= cfg.k1_hi {
            if !k1_grid.contains(&k) {
                k1_grid.push(k);
            }
            k += 4;
        }
    } else {
        let mut k = cfg.step_k;
        while k <= cfg.k1_hi {
            k1_grid.push(k);
            k += cfg.step_k;
        }
        if !k1_grid.contains(&cfg.k1_no_plat) && cfg.k1_no_plat <= cfg.k1_hi {
            k1_grid.push(cfg.k1_no_plat);
        }
    }

    k1_grid
        .into_iter()
        .filter_map(|k1| {
            if k1 >= cfg.k1_no_plat {
                let (kr, ls) = l1_after_peel(cfg.n, cfg.m, cfg.q, k1, cfg.beta, cfg.wz, cfg.m_z);
                if kr > 0 {
                    return None;
                }
                Some((
                    k1,
                    ls,
                    cfg.m_z,
                    cfg.n - k1,
                    CoprimeCodeParams {
                        p_code: 1,
                        r_rows: 0,
                        overhead_bits: 0.0,
                        gv_bits: 0.0,
                        rankin_delta_area: 0.0,
                    },
                ))
            } else {
                let (l1, mze, mr2e, code) =
                    smooth_l1_with_code(cfg.n - k1, cfg.m - k1, cfg.m_z, cfg.q, cfg.beta, cfg.wz);
                Some((k1, l1, mze, mr2e, code))
            }
        })
        .collect()
}

struct CoprimeBetaSlice<'a> {
    n: usize,
    m: usize,
    m_z: usize,
    q: f64,
    s_z: f64,
    s_r: f64,
    wz: f64,
    rho_r: f64,
    c_last: f64,
    slack: f64,
    metric: CostMetric,
    separate_stage2: bool,
    beta: usize,
    beta_s: usize,
    f_bkz: usize,
    f_sieve: usize,
    k1_nat: usize,
    t_sieve: f64,
    gh_ratio: f64,
    m0: f64,
    final_box_curve: &'a [(f64, f64); 18],
}

/// Evaluate Depth-0 (`L = 1` single-vector) Coprime-Code candidates at `k1 = 0`.
fn eval_coprime_depth0(
    sl: &CoprimeBetaSlice<'_>,
    k1_0_entry: (f64, usize, usize, CoprimeCodeParams),
    cur_cut: &mut f64,
    fs_best: &mut f64,
    global_cut: &AtomicU64,
    local_best: &mut Option<CoprimeCodeSplitSieveOperatingPoint>,
) {
    let (l1_sm, mze_sm, mr2e_sm, code_sm) =
        smooth_l1_with_code(sl.n, sl.m, sl.m_z, sl.q, sl.beta, sl.wz);
    for (l1_c, mze_c, mr2e_c, code_c) in [k1_0_entry, (l1_sm, mze_sm, mr2e_sm, code_sm)] {
        let m2_c = mze_c + mr2e_c;
        let t_bkz = sl.metric.bkz_cost_log2(sl.beta, sl.f_bkz, m2_c);
        let r0_c = sl.slack * l1_c * sl.gh_ratio;
        let lp_z2 = p_z2_log2(
            r0_c / (m2_c as f64).sqrt(),
            sl.s_z,
            mze_c,
            sl.s_r,
            mr2e_c,
            sl.wz,
        );
        if lp_z2 <= -1e8 {
            continue;
        }
        let t_single = if sl.metric.is_concrete_gates() {
            log2_sum(t_bkz, sl.t_sieve) + (-lp_z2 - sl.m0).max(0.0)
        } else if !sl.separate_stage2 {
            t_bkz + (-lp_z2 - sl.m0).max(0.0)
        } else {
            sl.t_sieve.max(t_bkz) + (-lp_z2 - sl.m0).max(0.0)
        };
        if t_single < *fs_best {
            *fs_best = t_single;
        }
        if t_single < *cur_cut {
            *cur_cut = t_single;
            if t_single >= 0.0 {
                global_cut.fetch_min(t_single.to_bits(), Ordering::Relaxed);
            }
            *local_best = Some(CoprimeCodeSplitSieveOperatingPoint {
                t_tot: t_single,
                t_bkz,
                t_sieve: if !sl.separate_stage2 { 0.0 } else { sl.t_sieve },
                t_tree: 0.0,
                ram: sl.m0,
                beta: sl.beta,
                beta_sieve: sl.beta_s,
                f_bkz: sl.f_bkz,
                f_sieve: sl.f_sieve,
                k1: 0,
                k1_nat: sl.k1_nat,
                depth: 0,
                l1_over_q: l1_c / sl.q,
                code: code_c,
                gh_ratio: sl.gh_ratio,
            });
        }
    }
}

/// Evaluate Depth-1 (`L = 2` direct 2-sums with Quenched Torus-Ball Carving + Zone-2 angle).
fn eval_coprime_depth1(
    sl: &CoprimeBetaSlice<'_>,
    k1_entry: (usize, f64, usize, usize, CoprimeCodeParams),
    pcap_z2: &[f64; 12],
    cur_cut: &mut f64,
    fs_best: &mut f64,
    global_cut: &AtomicU64,
    local_best: &mut Option<CoprimeCodeSplitSieveOperatingPoint>,
) {
    let (k1, l1, mze, mr2e, code) = k1_entry;
    let m2 = mze + mr2e;
    let t_bkz = sl.metric.bkz_cost_log2(sl.beta, sl.f_bkz, m2);
    let t_base_min = if !sl.separate_stage2 {
        t_bkz
    } else {
        log2_sum(t_bkz, sl.t_sieve)
    };
    let goff = sl.metric.tree_gate_offset();
    let r0 = sl.slack * l1 * sl.gh_ratio;
    for (tidx, &tau) in TAU_Z2_VALS.iter().enumerate() {
        let r1 = r0 * (2.0 * (1.0 - tau)).sqrt();
        let lp_z2 = p_z2_log2(r1 / (m2 as f64).sqrt(), sl.s_z, mze, sl.s_r, mr2e, sl.wz);
        if lp_z2 <= -1e8 {
            continue;
        }
        let n_req_z2 = -lp_z2;
        let log_avail = 2.0 * sl.m0 - (k1 as f64) * sl.c_last + pcap_z2[tidx];
        if log_avail < n_req_z2 - 1e-9 {
            continue;
        }
        let mut facs = [(0usize, 0.0_f64); 1];
        let nf = if tau > 0.0 {
            facs[0] = (sl.beta_s, tau);
            1
        } else {
            0
        };
        let t1_raw = kkt_product_bdgl_time_log2(
            sl.m0,
            n_req_z2,
            log_avail,
            &facs[..nf],
            Some((k1, sl.final_box_curve)),
            Some((k1, sl.rho_r)),
            t_base_min - goff - 8.0,
        );
        let t1 = t1_raw + goff;
        if t1_raw >= 1e8 || t1 >= *cur_cut + 0.5 {
            continue;
        }
        let t_tot = if !sl.separate_stage2 {
            log2_sum(t_bkz, t1)
        } else {
            log2_sum3(t_bkz, sl.t_sieve, t1)
        };
        if t_tot < *fs_best {
            *fs_best = t_tot;
        }
        if t_tot < *cur_cut {
            *cur_cut = t_tot;
            if t_tot >= 0.0 {
                global_cut.fetch_min(t_tot.to_bits(), Ordering::Relaxed);
            }
            *local_best = Some(CoprimeCodeSplitSieveOperatingPoint {
                t_tot,
                t_bkz,
                t_sieve: if !sl.separate_stage2 { 0.0 } else { sl.t_sieve },
                t_tree: t1,
                ram: sl.m0.max(n_req_z2),
                beta: sl.beta,
                beta_sieve: sl.beta_s,
                f_bkz: sl.f_bkz,
                f_sieve: sl.f_sieve,
                k1,
                k1_nat: sl.k1_nat,
                depth: 1,
                l1_over_q: l1 / sl.q,
                code,
                gh_ratio: sl.gh_ratio,
            });
        }
    }
}

impl CoprimeCodeSplitSieveEstimator {
    pub const DEFAULT_EXPANDED_BUDGET: RamBudget =
        SphericalSplitSieveEstimator::DEFAULT_EXPANDED_BUDGET;

    pub fn optimize(&self, spec: &ProblemSpec) -> Option<CoprimeCodeSplitSieveOperatingPoint> {
        let q = spec.q.as_f64();
        let s_z = spec.bound.bound_z() as f64;
        let s_r = spec.bound.bound_r() as f64;
        let rho_r = s_r / q;
        if !(0.0 < rho_r && rho_r < 0.5) {
            return None;
        }

        let wz = if self.use_rescaling {
            spec.bound.diagonal_weight()
        } else {
            1.0
        };
        let n = spec.n();
        let m = spec.m();
        let m_z = spec.a_cols();
        let slack = self.slack.factor();
        let d4f = self.metric.effective_d4f(self.d4f);
        let is_gates = self.metric.is_concrete_gates();
        let separate_stage2 = d4f != D4fModel::None || is_gates;
        let tree_gate_offset = self.metric.tree_gate_offset();
        let c_last = (1.0 / (2.0 * rho_r)).log2();
        let logq = q.log2();
        let vol_logq = (n as f64) + (m_z as f64) * wz.log2() / logq;

        let le = LatticeEstimatorModel::new(self.slack, self.use_rescaling)
            .with_metric(self.metric)
            .evaluate(spec);
        let rand = DilithiumRandomizedModel::new(self.slack, self.use_rescaling)
            .with_metric(self.metric)
            .evaluate(spec);

        let ram_cap = match self.ram_budget {
            RamBudget::Strict | RamBudget::Unbounded => f64::INFINITY,
            RamBudget::Expanded { .. } => le.ram_bits,
        };
        let eta_triples = eta_profiles(self.ram_budget);

        let f_ref = match d4f {
            D4fModel::None => 0,
            D4fModel::Conservative => f_zzq_conservative(rand.beta),
            D4fModel::StandardDucas18 => f_ducas(rand.beta),
        };
        let (b_lo, b_hi) = self.beta_range.unwrap_or_else(|| {
            let floor = rand.beta.min(80).max(20.min(m));
            let lo = rand.beta.saturating_sub(340).max(floor);
            let hi = (rand.beta + f_ref + 40).min(m);
            (lo, hi.max(lo))
        });

        let torus_tab = TorusBallTable::global();
        let z1_by_depth = precompute_z1_schedules(rho_r, torus_tab);
        let final_box_curve = quenched_torus_kkt_curve(true, rho_r);
        let depths: [usize; 6] = [2, 3, 4, 5, 6, 7];

        // Exact depth-0 (L = 1) constructive Coprime-Code baseline guarantees strict
        // monotonicity `code-split-* <= code-l1` regardless of coarse beta/k1 striding.
        let l1_floor: Option<CoprimeCodeSplitSieveOperatingPoint> =
            CoprimeCodeSingleVectorEstimator {
                slack: self.slack,
                d4f,
                metric: self.metric,
                use_rescaling: self.use_rescaling,
                beta_range: self.beta_range,
            }
            .optimize(spec)
            .map(|op| {
                let (k1_nat, _) = zshape_k1_l1(m, q, vol_logq, op.beta);
                let t_bkz = self.metric.bkz_cost_log2(op.beta, op.f_bkz, m);
                let t_sieve = if !separate_stage2 {
                    0.0
                } else {
                    self.metric.single_sieve_cost_log2(op.beta_sieve)
                };
                CoprimeCodeSplitSieveOperatingPoint {
                    t_tot: op.t_tot,
                    t_bkz,
                    t_sieve,
                    t_tree: 0.0,
                    ram: op.ram,
                    beta: op.beta,
                    beta_sieve: op.beta_sieve,
                    f_bkz: op.f_bkz,
                    f_sieve: op.beta.saturating_sub(op.beta_sieve),
                    k1: 0,
                    k1_nat,
                    depth: 0,
                    l1_over_q: op.l1_over_q,
                    code: op.code,
                    gh_ratio: op.gh_ratio,
                }
            });

        let eval_betas = |betas: &[usize],
                          step_k: usize,
                          k1_center: Option<usize>,
                          extra_cut: f64,
                          is_fine: bool|
         -> Option<CoprimeCodeSplitSieveOperatingPoint> {
            let init_cut = l1_floor
                .as_ref()
                .map_or(f64::INFINITY, |p| p.t_tot)
                .min(extra_cut);
            let global_cut = AtomicU64::new(init_cut.to_bits());
            let tree_best = betas
                .par_iter()
                .filter_map(|&beta| {
                    let f_bkz = match d4f {
                        D4fModel::None => 0,
                        D4fModel::Conservative => f_zzq_conservative(beta),
                        D4fModel::StandardDucas18 => f_ducas(beta),
                    };
                    let mut local_best: Option<CoprimeCodeSplitSieveOperatingPoint> = None;
                    let mut cur_cut = f64::from_bits(global_cut.load(Ordering::Relaxed));

                    let (k1_nat, _) = zshape_k1_l1(m, q, vol_logq, beta);
                    let mut k1_no_plat = k1_nat;
                    let k1_limit = n.saturating_sub(32);
                    while k1_no_plat < k1_limit
                        && l1_after_peel(n, m, q, k1_no_plat, beta, wz, m_z).0 > 0
                    {
                        k1_no_plat += 1;
                    }
                    let k1_hi = (k1_no_plat + 40).min(k1_limit);
                    let k1_precomp = build_coprime_k1_precomp(&K1GridCfg {
                        n,
                        m,
                        m_z,
                        q,
                        wz,
                        beta,
                        k1_no_plat,
                        k1_hi,
                        step_k,
                        k1_center,
                    });
                    let min_m2 = k1_precomp
                        .iter()
                        .map(|&(_, _, mze, mr2e, _)| mze + mr2e)
                        .min()
                        .unwrap_or(m.saturating_sub(k1_hi));
                    let t_bkz_floor = self.metric.bkz_cost_log2(beta, f_bkz, min_m2);
                    let fs_cands = self.metric.stage2_fs_candidates(d4f, beta, f_bkz, min_m2);

                    for &f_sieve in &fs_cands {
                        if beta <= f_sieve + 20 {
                            continue;
                        }
                        let beta_s = beta - f_sieve;
                        let t_sieve = self.metric.single_sieve_cost_log2(beta_s);
                        let t_base_floor = if !separate_stage2 {
                            t_bkz_floor
                        } else {
                            log2_sum(t_bkz_floor, t_sieve)
                        };
                        cur_cut = cur_cut.min(f64::from_bits(global_cut.load(Ordering::Relaxed)));
                        if t_bkz_floor.max(t_sieve) > cur_cut + 1e-9 {
                            continue;
                        }
                        let mut fs_best = f64::INFINITY;
                        let gh_ratio = if f_sieve > 0 {
                            ((beta_s as f64) / (beta as f64)).sqrt()
                                * delta_0(beta).powi(f_sieve as i32)
                        } else {
                            1.0
                        };
                        let m0 = C_MEM_SIEVE * (beta_s as f64);
                        let sl = CoprimeBetaSlice {
                            n,
                            m,
                            m_z,
                            q,
                            s_z,
                            s_r,
                            wz,
                            rho_r,
                            c_last,
                            slack,
                            metric: self.metric,
                            separate_stage2,
                            beta,
                            beta_s,
                            f_bkz,
                            f_sieve,
                            k1_nat,
                            t_sieve,
                            gh_ratio,
                            m0,
                            final_box_curve: &final_box_curve,
                        };

                        if let Some(&(_, l1_0, mze_0, mr2e_0, code_0)) = k1_precomp.first() {
                            eval_coprime_depth0(
                                &sl,
                                (l1_0, mze_0, mr2e_0, code_0),
                                &mut cur_cut,
                                &mut fs_best,
                                &global_cut,
                                &mut local_best,
                            );
                        }
                        if t_base_floor > cur_cut + 1e-9 {
                            continue;
                        }

                        let pcap_z2: [f64; 12] = std::array::from_fn(|i| {
                            if TAU_Z2_VALS[i] == 0.0 {
                                0.0
                            } else {
                                p_cap_fast_log2(TAU_Z2_VALS[i], beta_s)
                            }
                        });

                        'k1_loop: for &(k1, l1, mze, mr2e, code) in &k1_precomp {
                            if k1 == 0 {
                                continue;
                            }
                            cur_cut =
                                cur_cut.min(f64::from_bits(global_cut.load(Ordering::Relaxed)));
                            let t_bkz = self.metric.bkz_cost_log2(beta, f_bkz, mze + mr2e);
                            let t_base_min = if !separate_stage2 {
                                t_bkz
                            } else {
                                log2_sum(t_bkz, t_sieve)
                            };
                            if fs_best <= t_base_floor + 0.02 {
                                break 'k1_loop;
                            }
                            if t_base_min > cur_cut + 1e-9 || fs_best <= t_base_min + 0.02 {
                                if !is_gates {
                                    break 'k1_loop;
                                }
                                continue;
                            }

                            eval_coprime_depth1(
                                &sl,
                                (k1, l1, mze, mr2e, code),
                                &pcap_z2,
                                &mut cur_cut,
                                &mut fs_best,
                                &global_cut,
                                &mut local_best,
                            );

                            let search_ctx = StaggeredSearchCtx {
                                k1,
                                l1,
                                m_z: mze,
                                m_r2: mr2e,
                                s_z,
                                s_r,
                                wz,
                                rho_r,
                                c_last,
                                r0: slack * l1 * gh_ratio,
                                gh_ratio,
                                beta_s,
                                m0,
                                ram_cap,
                                separate_stage2,
                                tree_gate_offset,
                                t_bkz,
                                t_sieve,
                                t_base_min,
                                det_cut: init_cut,
                                is_fine,
                                depths: &depths,
                                eta_triples: &eta_triples,
                                pcap_z2: &pcap_z2,
                                z1_by_depth: &z1_by_depth,
                                final_box_curve: &final_box_curve,
                            };
                            if let Some(hit) = search_staggered_tree(
                                &search_ctx,
                                &mut cur_cut,
                                &mut fs_best,
                                &global_cut,
                            ) {
                                local_best = Some(CoprimeCodeSplitSieveOperatingPoint {
                                    t_tot: hit.t_tot,
                                    t_bkz,
                                    t_sieve: if !separate_stage2 { 0.0 } else { t_sieve },
                                    t_tree: hit.t_tree,
                                    ram: hit.ram,
                                    beta,
                                    beta_sieve: beta_s,
                                    f_bkz,
                                    f_sieve,
                                    k1,
                                    k1_nat,
                                    depth: hit.depth,
                                    l1_over_q: l1 / q,
                                    code,
                                    gh_ratio,
                                });
                            }
                        }
                    }
                    local_best
                })
                .reduce_with(|a, b| {
                    if a.t_tot < b.t_tot - 1e-12
                        || ((a.t_tot - b.t_tot).abs() <= 1e-12 && a.beta < b.beta)
                    {
                        a
                    } else {
                        b
                    }
                });
            match (tree_best, l1_floor.clone()) {
                (Some(a), Some(b)) => {
                    if a.t_tot <= b.t_tot {
                        Some(a)
                    } else {
                        Some(b)
                    }
                }
                (Some(a), None) => Some(a),
                (None, Some(b)) => Some(b),
                (None, None) => None,
            }
        };

        if self.beta_range.is_some() {
            let fine: Vec<usize> = (b_lo..=b_hi).collect();
            return eval_betas(&fine, 8, None, f64::INFINITY, true);
        }

        let coarse: Vec<usize> = (b_lo..=b_hi).rev().step_by(8).collect();
        let cr = eval_betas(&coarse, 24, None, f64::INFINITY, false)?;
        let fine: Vec<usize> = (cr.beta.saturating_sub(24).max(b_lo)..=(cr.beta + 12).min(b_hi))
            .rev()
            .collect();
        let fr = eval_betas(&fine, 6, Some(cr.k1), cr.t_tot + 0.05, true);
        match fr {
            Some(f) if f.t_tot <= cr.t_tot => Some(f),
            _ => Some(cr),
        }
    }
}

impl CostEstimator for CoprimeCodeSplitSieveEstimator {
    fn model_name(&self) -> &str {
        match self.ram_budget {
            RamBudget::Strict => "code-split-strict",
            RamBudget::Expanded { .. } => "code-split-expanded",
            RamBudget::Unbounded => "code-split-unbounded",
        }
    }

    fn display_name(&self) -> &str {
        match self.ram_budget {
            RamBudget::Strict => "Code Split Strict",
            RamBudget::Expanded { .. } => "Code Split Exp.",
            RamBudget::Unbounded => "Code Split Unb.",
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
                "L={}, beta_s={}, k1={}/{} (l1={:.2}q), p'={}, r={} (+{:.0}b), t_tree={:.1}",
                1usize << op.depth,
                op.beta_sieve,
                op.k1,
                op.k1_nat,
                op.l1_over_q,
                op.code.p_code,
                op.code.r_rows,
                op.code.overhead_bits,
                op.t_tree
            ),
        })
    }
}
