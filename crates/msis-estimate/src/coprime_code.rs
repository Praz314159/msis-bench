use std::f64::consts::LN_2;
use std::sync::atomic::{AtomicU64, Ordering};

use msis_model::{D4fModel, ProblemSpec, RamBudget, SieveSlack};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use crate::baselines::{
    CostEstimator, CostMetric, DilithiumRandomizedModel, LatticeEstimatorModel, SecurityEstimate,
};
use crate::geometry::{
    delta_0, f_ducas, f_zzq_conservative, l1_after_peel, p_cap_fast_log2, p_z2_log2,
    quenched_torus_kkt_curve, zshape_k1_l1, TorusBallTable, C_MEM_SIEVE,
};
use crate::spherical_split_sieve::{
    eta_profiles, eval_tree_allocation, kkt_product_bdgl_time_log2, polish_minimax_g,
    precompute_z1_schedules, SphericalSplitSieveEstimator, TAU_Z2_VALS,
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
        let svp_slope = self.metric.svp_slope();

        let (b_lo, b_hi) = self.beta_range.unwrap_or_else(|| {
            let rand = DilithiumRandomizedModel::new(self.slack, self.use_rescaling)
                .with_metric(self.metric)
                .evaluate(spec);
            let f_ref = match self.d4f {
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
            let f_bkz = match self.d4f {
                D4fModel::None => 0,
                D4fModel::Conservative => f_zzq_conservative(beta),
                D4fModel::StandardDucas18 => f_ducas(beta),
            };
            if beta <= f_bkz + 10 {
                continue;
            }
            let beta_s = beta - f_bkz;
            let t_bkz = svp_slope * (beta_s as f64);
            if let Some(ref cur) = best {
                if t_bkz >= cur.t_tot {
                    break;
                }
            }

            let gh_ratio = if f_bkz > 0 {
                ((beta_s as f64) / (beta as f64)).sqrt() * delta_0(beta).powi(f_bkz as i32)
            } else {
                1.0
            };
            let (l1, mze, mr2e, code) = smooth_l1_with_code(n, m, m_z, q, beta, wz);
            let m2 = mze + mr2e;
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
        let svp_slope = self.metric.svp_slope();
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

        let f_ref = match self.d4f {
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
                d4f: self.d4f,
                metric: self.metric,
                use_rescaling: self.use_rescaling,
                beta_range: self.beta_range,
            }
            .optimize(spec)
            .map(|op| {
                let (k1_nat, _) = zshape_k1_l1(m, q, vol_logq, op.beta);
                let t_bkz = svp_slope * ((op.beta - op.f_bkz) as f64);
                CoprimeCodeSplitSieveOperatingPoint {
                    t_tot: op.t_tot,
                    t_bkz,
                    t_sieve: if self.d4f == D4fModel::None {
                        0.0
                    } else {
                        t_bkz
                    },
                    t_tree: 0.0,
                    ram: op.ram,
                    beta: op.beta,
                    beta_sieve: op.beta_sieve,
                    f_bkz: op.f_bkz,
                    f_sieve: op.f_bkz,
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
                    let f_bkz = match self.d4f {
                        D4fModel::None => 0,
                        D4fModel::Conservative => f_zzq_conservative(beta),
                        D4fModel::StandardDucas18 => f_ducas(beta),
                    };
                    let fs_cands: Vec<usize> = match self.d4f {
                        D4fModel::None => vec![0],
                        D4fModel::Conservative | D4fModel::StandardDucas18 => {
                            vec![f_bkz, f_bkz + 4, f_bkz + 6]
                        }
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

                    // Build compact candidate k1 grid once per beta and precompute smooth_l1_with_code
                    // outside the f_sieve loop (depends only on beta and k1).
                    let mut k1_grid = Vec::with_capacity(64);
                    k1_grid.push(0usize);
                    if let Some(kc) = k1_center {
                        // Seed incumbent `kc` and `k1_no_plat` first so early-exit triggers immediately
                        // at suboptimal betas, then sweep the full `0..=k1_hi` range so a small coarse
                        // `L=2` `cr.k1` can never blind-spot larger `L=4/8` `k1` values at lower beta.
                        if kc <= k1_hi && !k1_grid.contains(&kc) {
                            k1_grid.push(kc);
                        }
                        if k1_no_plat <= k1_hi && !k1_grid.contains(&k1_no_plat) {
                            k1_grid.push(k1_no_plat);
                        }
                        let mut k = step_k;
                        while k <= k1_hi {
                            if !k1_grid.contains(&k) {
                                k1_grid.push(k);
                            }
                            k += step_k;
                        }
                        // Also sample near k1_no_plat at step 4 to preserve exact zero-code monotonicity.
                        let mut k = k1_no_plat;
                        while k <= k1_hi {
                            if !k1_grid.contains(&k) {
                                k1_grid.push(k);
                            }
                            k += 4;
                        }
                    } else {
                        let mut k = step_k;
                        while k <= k1_hi {
                            k1_grid.push(k);
                            k += step_k;
                        }
                        if !k1_grid.contains(&k1_no_plat) && k1_no_plat <= k1_hi {
                            k1_grid.push(k1_no_plat);
                        }
                    }

                    let k1_precomp: Vec<(usize, f64, usize, usize, CoprimeCodeParams)> = k1_grid
                        .into_iter()
                        .filter_map(|k1| {
                            if k1 >= k1_no_plat {
                                let (kr, ls) = l1_after_peel(n, m, q, k1, beta, wz, m_z);
                                if kr > 0 {
                                    return None;
                                }
                                Some((
                                    k1,
                                    ls,
                                    m_z,
                                    n - k1,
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
                                    smooth_l1_with_code(n - k1, m - k1, m_z, q, beta, wz);
                                Some((k1, l1, mze, mr2e, code))
                            }
                        })
                        .collect();

                    for &f_sieve in &fs_cands {
                        if beta <= f_sieve + 20 {
                            continue;
                        }
                        let beta_s = beta - f_sieve;
                        let t_bkz = svp_slope * ((beta - f_bkz) as f64);
                        let t_sieve = svp_slope * (beta_s as f64);
                        let t_base_min = if self.d4f == D4fModel::None {
                            t_bkz
                        } else {
                            let mx = t_bkz.max(t_sieve);
                            mx + (2.0_f64.powf(t_bkz - mx) + 2.0_f64.powf(t_sieve - mx)).log2()
                        };
                        cur_cut = cur_cut.min(f64::from_bits(global_cut.load(Ordering::Relaxed)));
                        // Note: Depth 0 (L = 1 single-vector) uses `t_sieve.max(t_bkz)` (no separate
                        // Stage-2 sieve), so prune by `t_bkz.max(t_sieve)` first, check `k1 == 0`,
                        // then prune tree depths >= 1 by `t_base_min`.
                        if t_bkz.max(t_sieve) > cur_cut + 1e-9 {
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
                        if let Some(&(_, l1_0, mze_0, mr2e_0, code_0)) = k1_precomp.first() {
                            let (l1_sm, mze_sm, mr2e_sm, code_sm) =
                                smooth_l1_with_code(n, m, m_z, q, beta, wz);
                            let cands_d0 = [
                                (l1_0, mze_0, mr2e_0, code_0),
                                (l1_sm, mze_sm, mr2e_sm, code_sm),
                            ];
                            for (l1_c, mze_c, mr2e_c, code_c) in cands_d0 {
                                let m2_c = mze_c + mr2e_c;
                                let r0_c = slack * l1_c * gh_ratio;
                                let lp_z2 = p_z2_log2(
                                    r0_c / (m2_c as f64).sqrt(),
                                    s_z,
                                    mze_c,
                                    s_r,
                                    mr2e_c,
                                    wz,
                                );
                                if lp_z2 > -1e8 {
                                    let t_single = if self.d4f == D4fModel::None {
                                        t_bkz + (-lp_z2 - m0).max(0.0)
                                    } else {
                                        t_sieve.max(t_bkz) + (-lp_z2 - m0).max(0.0)
                                    };
                                    if t_single < fs_best {
                                        fs_best = t_single;
                                    }
                                    if t_single < cur_cut {
                                        cur_cut = t_single;
                                        if t_single >= 0.0 {
                                            global_cut
                                                .fetch_min(t_single.to_bits(), Ordering::Relaxed);
                                        }
                                        local_best = Some(CoprimeCodeSplitSieveOperatingPoint {
                                            t_tot: t_single,
                                            t_bkz,
                                            t_sieve: if self.d4f == D4fModel::None {
                                                0.0
                                            } else {
                                                t_sieve
                                            },
                                            t_tree: 0.0,
                                            ram: m0,
                                            beta,
                                            beta_sieve: beta_s,
                                            f_bkz,
                                            f_sieve,
                                            k1: 0,
                                            k1_nat,
                                            depth: 0,
                                            l1_over_q: l1_c / q,
                                            code: code_c,
                                            gh_ratio,
                                        });
                                    }
                                }
                            }
                        }

                        if t_base_min > cur_cut + 1e-9 {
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
                            if t_base_min > cur_cut + 1e-9 || fs_best <= t_base_min + 0.02 {
                                break 'k1_loop;
                            }
                            let m2 = mze + mr2e;
                            let r0 = slack * l1 * gh_ratio;

                            // --- Depth 1 (L = 2 direct 2-sums with Quenched Torus-Ball Carving + Z2 angle) ---
                            for (tidx, &tau) in TAU_Z2_VALS.iter().enumerate() {
                                let r1 = r0 * (2.0 * (1.0 - tau)).sqrt();
                                let lp_z2 =
                                    p_z2_log2(r1 / (m2 as f64).sqrt(), s_z, mze, s_r, mr2e, wz);
                                if lp_z2 <= -1e8 {
                                    continue;
                                }
                                let n_req_z2 = -lp_z2;
                                let log_avail = 2.0 * m0 - (k1 as f64) * c_last + pcap_z2[tidx];
                                if log_avail < n_req_z2 - 1e-9 {
                                    continue;
                                }
                                let mut facs = [(0usize, 0.0_f64); 1];
                                let nf = if tau > 0.0 {
                                    facs[0] = (beta_s, tau);
                                    1
                                } else {
                                    0
                                };
                                let t1 = kkt_product_bdgl_time_log2(
                                    m0,
                                    n_req_z2,
                                    log_avail,
                                    &facs[..nf],
                                    Some((k1, &final_box_curve)),
                                    Some((k1, rho_r)),
                                    t_base_min - 8.0,
                                );
                                if t1 >= 1e8 || t1 >= cur_cut + 0.5 {
                                    continue;
                                }
                                let t_tot = if self.d4f == D4fModel::None {
                                    let mx = t_bkz.max(t1);
                                    mx + (2.0_f64.powf(t_bkz - mx) + 2.0_f64.powf(t1 - mx)).log2()
                                } else {
                                    let mx = t_bkz.max(t_sieve).max(t1);
                                    mx + (2.0_f64.powf(t_bkz - mx)
                                        + 2.0_f64.powf(t_sieve - mx)
                                        + 2.0_f64.powf(t1 - mx))
                                    .log2()
                                };
                                if t_tot < fs_best {
                                    fs_best = t_tot;
                                }
                                if t_tot < cur_cut {
                                    cur_cut = t_tot;
                                    if t_tot >= 0.0 {
                                        global_cut.fetch_min(t_tot.to_bits(), Ordering::Relaxed);
                                    }
                                    local_best = Some(CoprimeCodeSplitSieveOperatingPoint {
                                        t_tot,
                                        t_bkz,
                                        t_sieve: if self.d4f == D4fModel::None {
                                            0.0
                                        } else {
                                            t_sieve
                                        },
                                        t_tree: t1,
                                        ram: m0.max(n_req_z2),
                                        beta,
                                        beta_sieve: beta_s,
                                        f_bkz,
                                        f_sieve,
                                        k1,
                                        k1_nat,
                                        depth: 1,
                                        l1_over_q: l1 / q,
                                        code,
                                        gh_ratio,
                                    });
                                }
                            }

                            // --- Depth 2..=7 (Staggered Spherical Zone-1 + Quenched Torus-Ball Carving) ---
                            for &depth in &depths {
                                cur_cut =
                                    cur_cut.min(f64::from_bits(global_cut.load(Ordering::Relaxed)));
                                if t_base_min > cur_cut + 1e-9 || fs_best <= t_base_min + 0.02 {
                                    break 'k1_loop;
                                }
                                let scheds = &z1_by_depth[depth];
                                if scheds.is_empty() {
                                    continue;
                                }
                                for (start_idx, &t_st) in TAU_Z2_VALS.iter().enumerate() {
                                    for (end_idx, &t_en) in TAU_Z2_VALS.iter().enumerate() {
                                        if end_idx > start_idx
                                            && !(is_fine
                                                && matches!(start_idx, 4 | 6)
                                                && matches!(end_idx, 6 | 8 | 10 | 11))
                                        {
                                            continue;
                                        }
                                        if start_idx >= end_idx
                                            && (start_idx - end_idx) % 2 == 1
                                            && depth >= 6
                                        {
                                            continue;
                                        }
                                        let mut tidxs = [0usize; 9];
                                        let mut r_list = [0.0_f64; 10];
                                        r_list[0] = r0;
                                        for i in 0..depth {
                                            let target_t = t_st
                                                + (t_en - t_st) * (i as f64) / ((depth - 1) as f64);
                                            let mut bi = 0;
                                            let mut bd = f64::INFINITY;
                                            for (idx, &v) in TAU_Z2_VALS.iter().enumerate() {
                                                let dd = (v - target_t).abs();
                                                if dd < bd {
                                                    bd = dd;
                                                    bi = idx;
                                                }
                                            }
                                            tidxs[i] = bi;
                                            r_list[i + 1] =
                                                r_list[i] * (2.0 * (1.0 - TAU_Z2_VALS[bi])).sqrt();
                                        }
                                        let r_fin = r_list[depth];
                                        let lp_z2 = p_z2_log2(
                                            r_fin / (m2 as f64).sqrt(),
                                            s_z,
                                            mze,
                                            s_r,
                                            mr2e,
                                            wz,
                                        );
                                        if lp_z2 <= -1e8 {
                                            continue;
                                        }
                                        let n_req_z2 = -lp_z2;

                                        let mut seen_m: Vec<[f64; 10]> =
                                            Vec::with_capacity(eta_triples.len());
                                        for &(eta1, eta_mid, eta_last) in &eta_triples {
                                            let mut m_list = [0.0_f64; 10];
                                            m_list[0] = m0;
                                            for l in 1..depth {
                                                let eta_l = if depth == 2 || l == 1 {
                                                    eta1
                                                } else if (eta_mid - eta_last).abs() < 1e-9
                                                    || depth == 3
                                                {
                                                    eta_last
                                                } else {
                                                    let frac =
                                                        ((l - 1) as f64) / ((depth - 2) as f64);
                                                    if frac <= 0.5 {
                                                        eta1 + (eta_mid - eta1) * 2.0 * frac
                                                    } else {
                                                        eta_mid
                                                            + (eta_last - eta_mid)
                                                                * 2.0
                                                                * (frac - 0.5)
                                                    }
                                                };
                                                let mut cap_l =
                                                    ram_cap.max(m0).min(eta_l * (beta_s as f64));
                                                if r_list[l] > l1 * gh_ratio {
                                                    let mink_l = (beta_s as f64)
                                                        * (r_list[l] / (l1 * gh_ratio)).log2();
                                                    cap_l = cap_l.min(m0.max(mink_l));
                                                } else {
                                                    cap_l = cap_l.min(m0);
                                                }
                                                m_list[l] = cap_l;
                                            }
                                            if m_list[0..depth].iter().any(|&mv| mv >= cur_cut) {
                                                continue;
                                            }
                                            if seen_m.iter().any(|prev| {
                                                (1..depth)
                                                    .all(|l| (prev[l] - m_list[l]).abs() < 0.05)
                                            }) {
                                                continue;
                                            }
                                            seen_m.push(m_list);

                                            let mut b_bud = [0.0_f64; 9];
                                            let mut b_ok = true;
                                            for j in 0..(depth - 1) {
                                                b_bud[j] = 2.0 * m_list[j] + pcap_z2[tidxs[j]]
                                                    - m_list[j + 1]
                                                    - 0.1;
                                                if b_bud[j] < 0.0 {
                                                    b_ok = false;
                                                    break;
                                                }
                                            }
                                            if !b_ok {
                                                continue;
                                            }
                                            let b_last_base = 2.0 * m_list[depth - 1]
                                                + pcap_z2[tidxs[depth - 1]]
                                                - n_req_z2
                                                - 0.1;
                                            if b_last_base < 0.0 {
                                                continue;
                                            }

                                            for sc in scheds {
                                                let mut g = [0usize; 9];
                                                let mut g_pref = 0usize;
                                                let mut feas = true;
                                                for j in 0..(depth - 1) {
                                                    let used = (g_pref as f64) * sc.c_prev[j]
                                                        + if g_pref > 0 { 2.5 } else { 0.0 };
                                                    let rem = b_bud[j] - used;
                                                    if rem < 0.0 {
                                                        feas = false;
                                                        break;
                                                    }
                                                    let cap_j = ((rem - 2.0).max(0.0) / sc.c_new[j])
                                                        .floor()
                                                        as usize;
                                                    g[j] = cap_j;
                                                    g_pref += cap_j;
                                                }
                                                if !feas {
                                                    continue;
                                                }

                                                let z1_conv = if g_pref > 0 {
                                                    -(g_pref as f64) * sc.z1_box_rate
                                                        - sc.z1_box_off
                                                } else {
                                                    0.0
                                                };
                                                let mut rem_last = b_last_base
                                                    - ((g_pref as f64) * sc.c_prev[depth - 1]
                                                        + z1_conv
                                                        + if g_pref > 0 { 2.5 } else { 0.0 });
                                                if rem_last < 0.0 {
                                                    let per_c =
                                                        sc.c_prev[depth - 1] - sc.z1_box_rate;
                                                    if per_c <= 0.0 {
                                                        continue;
                                                    }
                                                    let cut_need =
                                                        ((-rem_last) / per_c).ceil() as usize;
                                                    if cut_need > g_pref {
                                                        continue;
                                                    }
                                                    let mut tc = cut_need;
                                                    for gj in g.iter_mut().take(depth - 1) {
                                                        let cut = (*gj).min(tc);
                                                        *gj -= cut;
                                                        tc -= cut;
                                                        if tc == 0 {
                                                            break;
                                                        }
                                                    }
                                                    g_pref -= cut_need;
                                                    let z1_c2 = if g_pref > 0 {
                                                        -(g_pref as f64) * sc.z1_box_rate
                                                            - sc.z1_box_off
                                                    } else {
                                                        0.0
                                                    };
                                                    rem_last = b_last_base
                                                        - ((g_pref as f64) * sc.c_prev[depth - 1]
                                                            + z1_c2
                                                            + if g_pref > 0 { 2.5 } else { 0.0 });
                                                    if rem_last < 0.0 {
                                                        continue;
                                                    }
                                                }
                                                g[depth - 1] = (rem_last / c_last).floor() as usize;
                                                let g_sum: usize = g[..depth].iter().sum();
                                                if g_sum < k1 {
                                                    continue;
                                                }

                                                let excess0 = g_sum - k1;
                                                let n_modes = if is_fine { 3 } else { 2 };
                                                for trim_mode in 0..n_modes {
                                                    if excess0 == 0 && trim_mode == 1 {
                                                        continue;
                                                    }
                                                    let mut gt = g;
                                                    if trim_mode == 0 && excess0 > 0 {
                                                        let mut ex = excess0;
                                                        for gj in gt.iter_mut().take(depth) {
                                                            let cut = (*gj).min(ex);
                                                            *gj -= cut;
                                                            ex -= cut;
                                                            if ex == 0 {
                                                                break;
                                                            }
                                                        }
                                                    } else if trim_mode == 1 && excess0 > 0 {
                                                        let scale = (k1 as f64) / (g_sum as f64);
                                                        let mut s_now = 0usize;
                                                        for gj in gt.iter_mut().take(depth) {
                                                            *gj = ((*gj as f64) * scale).floor()
                                                                as usize;
                                                            s_now += *gj;
                                                        }
                                                        let mut rem_add = k1.saturating_sub(s_now);
                                                        for j in (0..depth).rev() {
                                                            let room = g[j].saturating_sub(gt[j]);
                                                            let add = room.min(rem_add);
                                                            gt[j] += add;
                                                            rem_add -= add;
                                                            if rem_add == 0 {
                                                                break;
                                                            }
                                                        }
                                                    } else if trim_mode == 2 {
                                                        let max_last = ((b_last_base / c_last)
                                                            .floor()
                                                            as usize)
                                                            .min(k1);
                                                        let mut lo_gl = g[depth - 1].min(k1);
                                                        let mut hi_gl = max_last;
                                                        while lo_gl < hi_gl {
                                                            let mid_gl =
                                                                (lo_gl + hi_gl).div_ceil(2);
                                                            let gpn = k1 - mid_gl;
                                                            let z1c = if gpn > 0 {
                                                                -(gpn as f64) * sc.z1_box_rate
                                                                    - sc.z1_box_off
                                                            } else {
                                                                0.0
                                                            };
                                                            let req_last = (mid_gl as f64) * c_last
                                                                + (gpn as f64)
                                                                    * sc.c_prev[depth - 1]
                                                                + z1c
                                                                + if gpn > 0 { 2.5 } else { 0.0 };
                                                            if req_last <= b_last_base {
                                                                lo_gl = mid_gl;
                                                            } else {
                                                                hi_gl = mid_gl - 1;
                                                            }
                                                        }
                                                        let rem_k = k1 - lo_gl;
                                                        let gp_sum: usize =
                                                            g[..(depth - 1)].iter().sum();
                                                        if lo_gl > g[depth - 1] && gp_sum >= rem_k {
                                                            gt[depth - 1] = lo_gl;
                                                            let mut ex = gp_sum - rem_k;
                                                            for gj in gt.iter_mut().take(depth - 1)
                                                            {
                                                                let cut = (*gj).min(ex);
                                                                *gj -= cut;
                                                                ex -= cut;
                                                                if ex == 0 {
                                                                    break;
                                                                }
                                                            }
                                                        } else {
                                                            continue;
                                                        }
                                                    }

                                                    let g_sph_tot: usize =
                                                        gt[..(depth - 1)].iter().sum();
                                                    let n_req_z1 = if g_sph_tot > 0 {
                                                        -(g_sph_tot as f64) * sc.z1_box_rate
                                                            - sc.z1_box_off
                                                    } else {
                                                        0.0
                                                    };
                                                    m_list[depth] = n_req_z2 + n_req_z1;
                                                    if m_list[depth] >= cur_cut {
                                                        continue;
                                                    }

                                                    let Some((
                                                        mut t_lvls,
                                                        mut t_tree,
                                                        mut final_m_out,
                                                    )) = eval_tree_allocation(
                                                        depth,
                                                        k1,
                                                        beta_s,
                                                        rho_r,
                                                        c_last,
                                                        n_req_z2,
                                                        &tidxs,
                                                        &pcap_z2,
                                                        &gt,
                                                        &m_list,
                                                        sc,
                                                        &final_box_curve,
                                                        t_base_min,
                                                        cur_cut,
                                                    )
                                                    else {
                                                        continue;
                                                    };

                                                    if is_fine {
                                                        polish_minimax_g(
                                                            depth,
                                                            k1,
                                                            beta_s,
                                                            rho_r,
                                                            c_last,
                                                            n_req_z2,
                                                            &tidxs,
                                                            &pcap_z2,
                                                            &mut gt,
                                                            &mut m_list,
                                                            sc,
                                                            &final_box_curve,
                                                            t_base_min,
                                                            cur_cut,
                                                            &mut t_lvls,
                                                            &mut t_tree,
                                                            &mut final_m_out,
                                                        );
                                                    }

                                                    let t_tot = if self.d4f == D4fModel::None {
                                                        let mx = t_bkz.max(t_tree);
                                                        mx + (2.0_f64.powf(t_bkz - mx)
                                                            + 2.0_f64.powf(t_tree - mx))
                                                        .log2()
                                                    } else {
                                                        let mx = t_bkz.max(t_sieve).max(t_tree);
                                                        mx + (2.0_f64.powf(t_bkz - mx)
                                                            + 2.0_f64.powf(t_sieve - mx)
                                                            + 2.0_f64.powf(t_tree - mx))
                                                        .log2()
                                                    };
                                                    if t_tot < fs_best {
                                                        fs_best = t_tot;
                                                    }
                                                    if t_tot < cur_cut {
                                                        cur_cut = t_tot;
                                                        if t_tot >= 0.0 {
                                                            global_cut.fetch_min(
                                                                t_tot.to_bits(),
                                                                Ordering::Relaxed,
                                                            );
                                                        }
                                                        let ram = m_list[..depth]
                                                            .iter()
                                                            .copied()
                                                            .fold(final_m_out, f64::max);
                                                        local_best = Some(
                                                            CoprimeCodeSplitSieveOperatingPoint {
                                                                t_tot,
                                                                t_bkz,
                                                                t_sieve: if self.d4f
                                                                    == D4fModel::None
                                                                {
                                                                    0.0
                                                                } else {
                                                                    t_sieve
                                                                },
                                                                t_tree,
                                                                ram,
                                                                beta,
                                                                beta_sieve: beta_s,
                                                                f_bkz,
                                                                f_sieve,
                                                                k1,
                                                                k1_nat,
                                                                depth,
                                                                l1_over_q: l1 / q,
                                                                code,
                                                                gh_ratio,
                                                            },
                                                        );
                                                    }
                                                }
                                            }
                                        }
                                    }
                                }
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
