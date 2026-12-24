use std::f64::consts::LN_2;
use std::sync::atomic::{AtomicU64, Ordering};

use msis_model::{D4fModel, ProblemSpec, RamBudget, SieveSlack};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use crate::baselines::{
    CostEstimator, CostMetric, DilithiumRandomizedModel, LatticeEstimatorModel, SecurityEstimate,
};
use crate::geometry::{
    delta_0, exact_sphere_box_rate, f_ducas, f_zzq_conservative, l1_after_peel, p_cap_fast_log2,
    p_z2_log2, zshape_k1_l1, TorusBallTable, C_MEM_SIEVE, KKT_LAMBDAS,
};

/// Optimal operating point for Staggered Spherical Zone-1 Split-Sieve.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SphericalSplitSieveOperatingPoint {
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
    pub g_sched: Vec<usize>,
    pub taus_z2: Vec<f64>,
    pub eta_first: f64,
    pub eta_rest: f64,
    pub sig_start_q: f64,
    pub alpha_z1: f64,
    pub gh_ratio: f64,
}

#[derive(Clone, Copy)]
pub(crate) struct Z1Schedule {
    pub(crate) sig_start: f64,
    pub(crate) alpha_z1: f64,
    pub(crate) z1_box_rate: f64,
    pub(crate) z1_box_off: f64,
    pub(crate) taus_z1: [f64; 9],
    pub(crate) c_new: [f64; 9],
    pub(crate) c_prev: [f64; 9],
    pub(crate) tr_rate: [f64; 9],
    pub(crate) tr_c0: [f64; 9],
    pub(crate) tr_fubini: [[(f64, f64); 16]; 9],
}

pub(crate) fn precompute_z1_schedules(
    rho_r: f64,
    torus_tab: &TorusBallTable,
) -> Vec<Vec<Z1Schedule>> {
    let c_last = (1.0 / (2.0 * rho_r)).log2().max(0.05);
    let alpha_cands: Vec<(f64, f64, f64)> = [1.85_f64, 2.00, 2.20]
        .iter()
        .map(|&a| {
            let (r, c) = exact_sphere_box_rate(a);
            (a, r, c)
        })
        .collect();

    let mut by_depth: Vec<Vec<Z1Schedule>> = vec![Vec::new(); 10];
    for (depth, slot) in by_depth.iter_mut().enumerate().take(8).skip(2) {
        for &(alpha_z1, z1_box_rate, z1_box_off) in &alpha_cands {
            let sig_end = rho_r / alpha_z1;
            for &sig_start in &[0.08_f64, 0.10, 0.12, 0.15, 0.18, 0.21] {
                if sig_start <= sig_end * 1.04 {
                    continue;
                }
                for &p_shape in &[0.70_f64, 1.00, 1.40] {
                    let mut sigs = [0.0_f64; 9];
                    let mut taus_z1 = [0.0_f64; 9];
                    let mut c_new = [0.0_f64; 9];
                    let mut c_prev = [0.0_f64; 9];
                    let mut tr_rate = [0.0_f64; 9];
                    let mut tr_c0 = [0.0_f64; 9];
                    let mut tr_fubini = [[(0.0_f64, 0.0_f64); 16]; 9];
                    let mut ok = true;
                    for j in 0..depth {
                        let frac = ((depth - 1 - j) as f64) / ((depth - 1) as f64);
                        sigs[j] = sig_end * (sig_start / sig_end).powf(frac.powf(p_shape));
                        if j > 0 {
                            let gam = sigs[j] / sigs[j - 1];
                            let tz1 = 1.0 - 0.5 * gam * gam;
                            if tz1 <= 0.02 || tz1 >= 0.995 {
                                ok = false;
                                break;
                            }
                            taus_z1[j] = tz1;
                            c_prev[j] = -0.5 * (1.0 - tz1 * tz1).log2();
                        }
                        if j < depth - 1 {
                            let tr = torus_tab.lookup(sigs[j]);
                            c_new[j] = (-tr.rate).max(0.05);
                            tr_rate[j] = tr.rate;
                            tr_c0[j] = tr.c0;
                            tr_fubini[j] = torus_tab.fubini_s2g_kkt(sigs[j]);
                        } else {
                            c_new[j] = c_last;
                        }
                    }
                    if ok {
                        slot.push(Z1Schedule {
                            sig_start,
                            alpha_z1,
                            z1_box_rate,
                            z1_box_off,
                            taus_z1,
                            c_new,
                            c_prev,
                            tr_rate,
                            tr_c0,
                            tr_fubini,
                        });
                    }
                }
            }
        }
    }
    by_depth
}

/// Closed-form KKT 3-factor Product-BDGL LSH runtime across
/// `(S^{G_{l-1}-1}, Phi_1(T^{g_l}) subset S^{2g_l-1}, S^{beta_s-1})` plus optional shifted `B`-bin
/// final-level box.
///
/// Full-dimensional spherical factors (`S^{G_{l-1}-1}` and `S^{beta_s-1}`) use exact spherical
/// cap BDGL, while the `g_l`-dimensional torus submanifold `Phi_1(T^{g_l}) subset S^{2g_l-1}` uses
/// the exact Fubini-corrected collision exponent `torus_s2g_fubini_lq_per_coord`.
#[inline]
pub(crate) fn kkt_product_bdgl_time_log2(
    log_m_in: f64,
    log_m_out: f64,
    log_avail: f64,
    factors: &[(usize, f64)],
    torus_factor: Option<(usize, &[(f64, f64); 16])>,
    box_last: Option<(usize, f64)>,
    skip_below: f64,
) -> f64 {
    if log_avail < log_m_out - 1e-9 {
        return 1e9;
    }
    let log_npair = 2.0 * log_m_in;
    // Fast passive short-circuit: if unindexed pairwise scan already sits far below `t_bkz`,
    // further LSH tuning cannot move `t_tot` meaningfully.
    let t_passive = log_m_in.max(log_npair);
    if t_passive <= skip_below {
        return t_passive;
    }
    let mut b_cands = [1usize; 6];
    let mut b_len = 1usize;
    if let Some((kl, rho_r)) = box_last {
        if kl > 0 {
            let max_b = (1.0 / rho_r).floor().max(1.0) as usize;
            let raw = [
                1,
                2,
                (max_b / 4).max(1),
                (max_b / 2).max(1),
                (3 * max_b / 4).max(1),
                max_b,
            ];
            b_len = 0;
            for &b in &raw {
                if !b_cands[..b_len].contains(&b) {
                    b_cands[b_len] = b;
                    b_len += 1;
                }
            }
        }
    }

    let mut best_t = 1e9_f64;

    for &b_val in &b_cands[..b_len] {
        let (lq_box, lp_box) = if let Some((kl, rho_r)) = box_last {
            if kl > 0 {
                let b = b_val as f64;
                let hit = 1.0 - 0.5 * b * rho_r;
                if hit <= 0.0 {
                    continue;
                }
                (-(kl as f64) * b.log2(), (kl as f64) * hit.log2())
            } else {
                (0.0, 0.0)
            }
        } else {
            (0.0, 0.0)
        };

        for (li, &lam) in KKT_LAMBDAS.iter().enumerate() {
            let (mut lq_sum, mut lp_sum) = (lq_box, lp_box);
            if lam > 0.0 {
                for &(dim, tau) in factors {
                    if dim <= 2 || tau <= 1e-6 {
                        continue;
                    }
                    let c = 2.0 / (1.0 + tau);
                    let thresh = c - 1.0;
                    if lam <= thresh {
                        continue;
                    }
                    let u = ((lam - thresh) / (c * lam)).min(0.995 / c);
                    let one_m_u = (1.0 - u).max(1e-12);
                    let one_m_cu = (1.0 - c * u).max(1e-12);
                    let df = dim as f64;
                    lq_sum += 0.5 * df * one_m_u.ln() / LN_2;
                    lp_sum += (0.5 * df * (one_m_cu.ln() - one_m_u.ln()) / LN_2).min(0.0);
                }
                if let Some((g_torus, curve)) = torus_factor {
                    if g_torus > 0 {
                        let (lq_t, lp_t) = curve[li];
                        lq_sum += (g_torus as f64) * lq_t;
                        lp_sum += (g_torus as f64) * lp_t;
                    }
                }
            }
            let lcoll = log_npair + lq_sum;
            let ls = (log_m_out - (log_avail + lp_sum)).max(0.0);
            let t = ls + log_m_in.max(lcoll);
            if t < best_t {
                best_t = t;
            }
        }
    }
    best_t
}

/// Staggered Spherical Zone-1 Split-Sieve Core-SVP estimator.
///
/// Replaces `l_infty`-box Zone-1 filtering with:
/// 1. Progressive Euclidean-ball contraction `B_2^{G_l}(sigma_l sqrt(G_l))` on accumulated Zone-1
///    coordinates (optimal under the Riesz-Sobolev rearrangement inequality),
/// 2. Exact Torus-to-Sphere phase embedding `Phi: (R/qZ)^g -> S^{2g-1}` for newly entered rows,
/// 3. Hybrid final-level exact box matching on `g_t` coordinates plus volume-conserving saddlepoint
///    sphere-to-box conversion on `G_{t-1}`,
/// 4. Closed-form KKT 3-factor Product-BDGL LSH with ramping intermediate RAM and decoupled
///    unprojected D4f truncation (`beta' <= beta - f_BKZ`).
#[derive(Debug, Clone)]
pub struct SphericalSplitSieveEstimator {
    pub slack: SieveSlack,
    pub ram_budget: RamBudget,
    pub d4f: D4fModel,
    pub metric: CostMetric,
    pub use_rescaling: bool,
    pub beta_range: Option<(usize, usize)>,
}

impl Default for SphericalSplitSieveEstimator {
    fn default() -> Self {
        Self {
            slack: SieveSlack::Nominal,
            ram_budget: RamBudget::Expanded { max_eta: 0.255 },
            d4f: D4fModel::None,
            metric: CostMetric::ClassicalCoreSvp,
            use_rescaling: false,
            beta_range: None,
        }
    }
}

impl SphericalSplitSieveEstimator {
    /// Default expanded-RAM preset matching the `RAM <= RAM_LE` budget with ramping `eta <= 0.255`.
    pub const DEFAULT_EXPANDED_BUDGET: RamBudget = RamBudget::Expanded { max_eta: 0.255 };

    fn eta_pairs(&self) -> Vec<(f64, f64)> {
        match self.ram_budget {
            RamBudget::Strict => vec![(C_MEM_SIEVE, C_MEM_SIEVE)],
            RamBudget::Expanded { max_eta } => {
                let raw = [
                    (C_MEM_SIEVE, C_MEM_SIEVE),
                    (C_MEM_SIEVE, 0.235),
                    (C_MEM_SIEVE, 0.250),
                    (0.222, 0.235),
                    (0.225, 0.248),
                    (0.235, 0.235),
                    (0.245, 0.245),
                    (0.255, 0.255),
                ];
                let mut pairs: Vec<(f64, f64)> = raw
                    .into_iter()
                    .filter(|&(e1, eh)| e1 <= max_eta + 1e-9 && eh <= max_eta + 1e-9)
                    .collect();
                if pairs.is_empty() {
                    pairs.push((C_MEM_SIEVE, C_MEM_SIEVE));
                }
                pairs
            }
            RamBudget::Unbounded => vec![
                (C_MEM_SIEVE, C_MEM_SIEVE),
                (C_MEM_SIEVE, 0.245),
                (C_MEM_SIEVE, 0.265),
                (0.225, 0.248),
                (0.235, 0.235),
                (0.245, 0.245),
                (0.255, 0.255),
                (0.270, 0.270),
            ],
        }
    }

    /// Optimize Staggered Spherical Zone-1 Split-Sieve over `(beta, f_sieve, k1, depth, taus, Z1 schedule, RAM)`.
    pub fn optimize(&self, spec: &ProblemSpec) -> Option<SphericalSplitSieveOperatingPoint> {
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
        let eta_pairs = self.eta_pairs();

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
        let tau_z2_vals: [f64; 10] = [0.0, 0.04, 0.08, 0.12, 0.16, 0.20, 0.24, 0.28, 0.32, 0.36];
        let depths: [usize; 6] = [2, 3, 4, 5, 6, 7];

        let eval_betas = |betas: &[usize],
                          step_k: usize|
         -> Option<SphericalSplitSieveOperatingPoint> {
            let global_cut = AtomicU64::new(f64::INFINITY.to_bits());
            betas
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

                    let mut local_best: Option<SphericalSplitSieveOperatingPoint> = None;
                    let mut cur_cut = f64::from_bits(global_cut.load(Ordering::Relaxed));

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
                        if t_base_min > cur_cut + 1e-9 {
                            continue;
                        }

                        let gh_ratio = if f_sieve > 0 {
                            ((beta_s as f64) / (beta as f64)).sqrt()
                                * delta_0(beta).powi(f_sieve as i32)
                        } else {
                            1.0
                        };

                        let (k1_nat, _) = zshape_k1_l1(m, q, vol_logq, beta);
                        let mut k1_start = k1_nat;
                        let k1_limit = n.saturating_sub(32);
                        while k1_start < k1_limit
                            && l1_after_peel(n, m, q, k1_start, beta, wz, m_z).0 > 0
                        {
                            k1_start += 1;
                        }
                        let k1_hi = (k1_start + 40).min(k1_limit);
                        let m0 = C_MEM_SIEVE * (beta_s as f64);
                        let pcap_z2: [f64; 10] = std::array::from_fn(|i| {
                            if tau_z2_vals[i] == 0.0 {
                                0.0
                            } else {
                                p_cap_fast_log2(tau_z2_vals[i], beta_s)
                            }
                        });

                        let mut k1 = k1_start;
                        while k1 <= k1_hi {
                            let (k1_rem, l1) = l1_after_peel(n, m, q, k1, beta, wz, m_z);
                            if k1_rem > 0 {
                                k1 += step_k;
                                continue;
                            }
                            let m_r2 = n - k1;
                            let m2 = m_z + m_r2;
                            let r0 = slack * l1 * gh_ratio;

                            for &depth in &depths {
                                let scheds = &z1_by_depth[depth];
                                if scheds.is_empty() {
                                    continue;
                                }
                                for hi_idx in 0..tau_z2_vals.len() {
                                    for lo_idx in 0..=hi_idx {
                                        if (hi_idx - lo_idx) % 2 == 1 && depth >= 6 {
                                            continue;
                                        }
                                        let t_hi = tau_z2_vals[hi_idx];
                                        let t_lo = tau_z2_vals[lo_idx];
                                        let mut tidxs = [0usize; 9];
                                        let mut r_list = [0.0_f64; 10];
                                        r_list[0] = r0;
                                        for i in 0..depth {
                                            let target_t = t_hi
                                                - (t_hi - t_lo) * (i as f64) / ((depth - 1) as f64);
                                            let mut bi = 0;
                                            let mut bd = f64::INFINITY;
                                            for (idx, &v) in tau_z2_vals.iter().enumerate() {
                                                let dd = (v - target_t).abs();
                                                if dd < bd {
                                                    bd = dd;
                                                    bi = idx;
                                                }
                                            }
                                            tidxs[i] = bi;
                                            r_list[i + 1] =
                                                r_list[i] * (2.0 * (1.0 - tau_z2_vals[bi])).sqrt();
                                        }
                                        let r_fin = r_list[depth];
                                        let lp_z2 = p_z2_log2(
                                            r_fin / (m2 as f64).sqrt(),
                                            s_z,
                                            m_z,
                                            s_r,
                                            m_r2,
                                            wz,
                                        );
                                        if lp_z2 <= -1e8 {
                                            continue;
                                        }
                                        let n_req_z2 = -lp_z2;

                                        for &(eta1, eta_hi) in &eta_pairs {
                                            let mut m_list = [0.0_f64; 10];
                                            m_list[0] = m0;
                                            for l in 1..depth {
                                                let eta_l = if l == 1 { eta1 } else { eta_hi };
                                                let mut cap_l =
                                                    ram_cap.min(eta_l * (beta_s as f64));
                                                if r_list[l] > l1 * gh_ratio {
                                                    let mink_l = (beta_s as f64)
                                                        * (r_list[l] / (l1 * gh_ratio)).log2();
                                                    cap_l = cap_l.min(m0.max(mink_l));
                                                }
                                                m_list[l] = cap_l;
                                            }
                                            if m_list[0..depth].iter().any(|&mv| mv >= cur_cut) {
                                                continue;
                                            }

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
                                                let n_trim_modes = if excess0 > 0 { 2 } else { 1 };
                                                for trim_mode in 0..n_trim_modes {
                                                    let mut gt = g;
                                                    if excess0 > 0 {
                                                        if trim_mode == 0 {
                                                            let mut ex = excess0;
                                                            for gj in gt.iter_mut().take(depth) {
                                                                let cut = (*gj).min(ex);
                                                                *gj -= cut;
                                                                ex -= cut;
                                                                if ex == 0 {
                                                                    break;
                                                                }
                                                            }
                                                        } else {
                                                            let scale =
                                                                (k1 as f64) / (g_sum as f64);
                                                            let mut s_now = 0usize;
                                                            for gj in gt.iter_mut().take(depth) {
                                                                *gj = ((*gj as f64) * scale).floor()
                                                                    as usize;
                                                                s_now += *gj;
                                                            }
                                                            let mut rem_add =
                                                                k1.saturating_sub(s_now);
                                                            for j in (0..depth).rev() {
                                                                let room =
                                                                    g[j].saturating_sub(gt[j]);
                                                                let add = room.min(rem_add);
                                                                gt[j] += add;
                                                                rem_add -= add;
                                                                if rem_add == 0 {
                                                                    break;
                                                                }
                                                            }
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

                                                    let mut t_levels = [0.0_f64; 9];
                                                    let mut gp = 0usize;
                                                    let mut ok_run = true;
                                                    for j in 0..depth {
                                                        let lp_prev = if gp > 0 {
                                                            p_cap_fast_log2(sc.taus_z1[j], gp)
                                                        } else {
                                                            0.0
                                                        };
                                                        let lp_new = if j < depth - 1 {
                                                            if gt[j] == 0 {
                                                                0.0
                                                            } else {
                                                                ((gt[j] as f64) * sc.tr_rate[j]
                                                                    - 0.5 * (gt[j] as f64).log2()
                                                                    - sc.tr_c0[j])
                                                                    .min(0.0)
                                                            }
                                                        } else {
                                                            -(gt[j] as f64) * c_last
                                                        };
                                                        let log_avail = 2.0 * m_list[j]
                                                            + lp_prev
                                                            + lp_new
                                                            + pcap_z2[tidxs[j]];
                                                        if log_avail < m_list[j + 1] - 1e-9 {
                                                            ok_run = false;
                                                            break;
                                                        }
                                                        let mut facs = [(0usize, 0.0_f64); 2];
                                                        let mut nf = 0usize;
                                                        if gp > 0 {
                                                            facs[nf] = (gp, sc.taus_z1[j]);
                                                            nf += 1;
                                                        }
                                                        if tau_z2_vals[tidxs[j]] > 0.0 {
                                                            facs[nf] =
                                                                (beta_s, tau_z2_vals[tidxs[j]]);
                                                            nf += 1;
                                                        }
                                                        let tf = if j < depth - 1 && gt[j] > 0 {
                                                            Some((gt[j], &sc.tr_fubini[j]))
                                                        } else {
                                                            None
                                                        };
                                                        let bl = if j == depth - 1 && gt[j] > 0 {
                                                            Some((gt[j], rho_r))
                                                        } else {
                                                            None
                                                        };
                                                        let tj = kkt_product_bdgl_time_log2(
                                                            m_list[j],
                                                            m_list[j + 1],
                                                            log_avail,
                                                            &facs[..nf],
                                                            tf,
                                                            bl,
                                                            t_base_min - 8.0,
                                                        );
                                                        if tj >= cur_cut + 0.5 || tj >= 1e8 {
                                                            ok_run = false;
                                                            break;
                                                        }
                                                        t_levels[j] = tj;
                                                        gp += gt[j];
                                                    }
                                                    if !ok_run {
                                                        continue;
                                                    }

                                                    let tmax = t_levels[..depth]
                                                        .iter()
                                                        .copied()
                                                        .fold(f64::NEG_INFINITY, f64::max);
                                                    let t_tree = tmax
                                                        + t_levels[..depth]
                                                            .iter()
                                                            .map(|&tl| 2.0_f64.powf(tl - tmax))
                                                            .sum::<f64>()
                                                            .log2();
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
                                                    if t_tot < cur_cut {
                                                        cur_cut = t_tot;
                                                        if t_tot >= 0.0 {
                                                            global_cut.fetch_min(
                                                                t_tot.to_bits(),
                                                                Ordering::Relaxed,
                                                            );
                                                        }
                                                        let ram = m_list[..=depth]
                                                            .iter()
                                                            .copied()
                                                            .fold(0.0_f64, f64::max);
                                                        local_best = Some(
                                                            SphericalSplitSieveOperatingPoint {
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
                                                                depth,
                                                                g_sched: gt[..depth].to_vec(),
                                                                taus_z2: tidxs[..depth]
                                                                    .iter()
                                                                    .map(|&i| tau_z2_vals[i])
                                                                    .collect(),
                                                                eta_first: eta1,
                                                                eta_rest: eta_hi,
                                                                sig_start_q: sc.sig_start,
                                                                alpha_z1: sc.alpha_z1,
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
                            k1 += step_k;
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
                })
        };

        if self.beta_range.is_some() {
            let fine: Vec<usize> = (b_lo..=b_hi).collect();
            return eval_betas(&fine, 4);
        }

        let coarse: Vec<usize> = (b_lo..=b_hi).rev().step_by(6).collect();
        let cr = eval_betas(&coarse, 10)?;
        let fine: Vec<usize> = (cr.beta.saturating_sub(24).max(b_lo)..=(cr.beta + 12).min(b_hi))
            .rev()
            .collect();
        eval_betas(&fine, 4)
    }
}

impl CostEstimator for SphericalSplitSieveEstimator {
    fn model_name(&self) -> &str {
        match self.ram_budget {
            RamBudget::Strict => "split-spherical-strict",
            RamBudget::Expanded { .. } => "split-spherical-expanded",
            RamBudget::Unbounded => "split-spherical-unbounded",
        }
    }

    fn display_name(&self) -> &str {
        match self.ram_budget {
            RamBudget::Strict => "Spherical Strict",
            RamBudget::Expanded { .. } => "Spherical Exp.",
            RamBudget::Unbounded => "Spherical Unb.",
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
                "L={}, beta_s={}, f_bkz={}, f_s={}, eta=({:.3}->{:.3}), aZ1={:.2}, t_tree={:.1}",
                1usize << op.depth,
                op.beta_sieve,
                op.f_bkz,
                op.f_sieve,
                op.eta_first,
                op.eta_rest,
                op.alpha_z1,
                op.t_tree
            ),
        })
    }
}
