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
    p_z2_log2, quenched_torus_kkt_curve, zshape_k1_l1, TorusBallTable, C_MEM_SIEVE, KKT_LAMBDAS,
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
    pub(crate) tr_quenched: [[(f64, f64); 18]; 9],
    pub(crate) sig_end_rate: f64,
    pub(crate) sig_end_c0: f64,
    pub(crate) sig_end_quenched: [(f64, f64); 18],
}

pub(crate) fn precompute_z1_schedules(
    rho_r: f64,
    torus_tab: &TorusBallTable,
) -> Vec<Vec<Z1Schedule>> {
    let c_last = (1.0 / (2.0 * rho_r)).log2().max(0.05);
    let alpha_cands: Vec<(f64, f64, f64)> = [1.65_f64, 1.85, 2.00, 2.20, 3.10]
        .iter()
        .map(|&a| {
            let (r, c) = exact_sphere_box_rate(a);
            (a, r, c)
        })
        .collect();

    let mut by_depth: Vec<Vec<Z1Schedule>> = vec![Vec::new(); 10];
    for (depth, slot) in by_depth.iter_mut().enumerate().take(8).skip(2) {
        let p_shapes: &[f64] = &[0.70_f64, 1.00, 1.40];
        for &(alpha_z1, z1_box_rate, z1_box_off) in &alpha_cands {
            let sig_end = rho_r / alpha_z1;
            let tr_end = torus_tab.lookup(sig_end);
            let sig_end_quenched = torus_tab.quenched_ball_kkt(sig_end);
            for &sig_start in &[0.06_f64, 0.08, 0.10, 0.12, 0.15, 0.18, 0.21] {
                if sig_start <= sig_end * 1.04 {
                    continue;
                }
                for &p_shape in p_shapes {
                    let mut sigs = [0.0_f64; 9];
                    let mut taus_z1 = [0.0_f64; 9];
                    let mut c_new = [0.0_f64; 9];
                    let mut c_prev = [0.0_f64; 9];
                    let mut tr_rate = [0.0_f64; 9];
                    let mut tr_c0 = [0.0_f64; 9];
                    let mut tr_quenched = [[(0.0_f64, 0.0_f64); 18]; 9];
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
                            tr_quenched[j] = torus_tab.quenched_ball_kkt(sigs[j]);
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
                            tr_quenched,
                            sig_end_rate: tr_end.rate,
                            sig_end_c0: tr_end.c0,
                            sig_end_quenched,
                        });
                    }
                }
            }
        }
    }
    by_depth
}

/// Closed-form KKT 3-factor Product LSH runtime across
/// `(S^{G_{l-1}-1}, T^{g_l}, S^{beta_s-1})` plus optional shifted `B`-bin final-level box fallback.
///
/// Full-dimensional spherical factors (`S^{G_{l-1}-1}` and `S^{beta_s-1}`) use exact spherical
/// cap BDGL, while the `g_l`-dimensional torus factor `T^{g_l}` uses the exact Riesz-Sobolev-optimal
/// Quenched Torus-Ball Carving curve (`quenched_torus_kkt_curve`) for both intermediate torus balls
/// and exact final-level boxes.
#[inline]
pub(crate) fn kkt_product_bdgl_time_log2(
    log_m_in: f64,
    log_m_out: f64,
    log_avail: f64,
    factors: &[(usize, f64)],
    torus_factor: Option<(usize, &[(f64, f64); 18])>,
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

    // Precompute full-dimensional spherical factor contributions once across KKT_LAMBDAS.
    let mut sph_lq = [0.0_f64; 18];
    let mut sph_lp = [0.0_f64; 18];
    for &(dim, tau) in factors {
        if dim <= 2 || tau <= 1e-6 {
            continue;
        }
        let c = 2.0 / (1.0 + tau);
        let thresh = c - 1.0;
        let half_d = 0.5 * (dim as f64) / LN_2;
        for (li, &lam) in KKT_LAMBDAS.iter().enumerate().skip(1) {
            if lam <= thresh {
                continue;
            }
            let u = ((lam - thresh) / (c * lam)).min(0.998 / c);
            let one_m_u = (1.0 - u).max(1e-12).ln();
            let one_m_cu = (1.0 - c * u).max(1e-12).ln();
            sph_lq[li] += half_d * one_m_u;
            sph_lp[li] += (half_d * (one_m_cu - one_m_u)).min(0.0);
        }
    }

    let mut best_t = 1e9_f64;

    // Mode A: Spherical BDGL + Quenched Torus-Ball / Fubini envelope across KKT_LAMBDAS,
    // plus exact kink-chord evaluation where `lcoll` crosses `log_m_in`. Because the Product-LSH
    // Pareto frontier `lp(lq)` is concave (and any chord between two valid LSH operating points is
    // explicitly achieved by splitting coordinate blocks in ratio `(1 - theta) : theta`), evaluating
    // the exact crossing `lcoll == log_m_in` removes discrete-`lambda` V-kink discretization error.
    let mut prev_a: Option<(f64, f64)> = None;
    for li in 0..18 {
        let mut lq_sum = sph_lq[li];
        let mut lp_sum = sph_lp[li];
        if let Some((g_torus, curve)) = torus_factor {
            if g_torus > 0 {
                let (lq_t, lp_t) = curve[li];
                lq_sum += (g_torus as f64) * lq_t;
                lp_sum += (g_torus as f64) * lp_t;
            }
        }
        let lcoll = log_npair + lq_sum;
        let ls = (log_m_out - (log_avail + lp_sum)).max(0.0);
        let t = ls + log_m_in.max(lcoll);
        if t < best_t {
            best_t = t;
        }
        if let Some((prev_lcoll, prev_lp)) = prev_a {
            if (prev_lcoll > log_m_in && lcoll < log_m_in)
                || (prev_lcoll < log_m_in && lcoll > log_m_in)
            {
                let theta = (prev_lcoll - log_m_in) / (prev_lcoll - lcoll);
                let lp_kink = prev_lp + theta * (lp_sum - prev_lp);
                let ls_kink = (log_m_out - (log_avail + lp_kink)).max(0.0);
                let t_kink = ls_kink + log_m_in;
                if t_kink < best_t {
                    best_t = t_kink;
                }
            }
        }
        prev_a = Some((lcoll, lp_sum));
    }

    // Mode B: Shifted 1D B-bin box fallback on the final level, including B = 1 (pure spherical
    // BDGL on S^{G_{l-1}-1} x S^{beta_s-1} with zero torus hashing when spherical filtering alone
    // already hits lcoll <= log_m_in).
    if best_t > skip_below {
        if let Some((kl, rho_r)) = box_last {
            if kl > 0 {
                let max_b = (1.0 / rho_r).floor().max(1.0) as usize;
                let raw = [
                    1,
                    2,
                    3.min(max_b),
                    (max_b / 4).max(1),
                    (max_b / 2).max(1),
                    (3 * max_b / 4).max(1),
                    max_b,
                ];
                let mut seen = [0usize; 7];
                let mut n_seen = 0usize;
                for &b_val in &raw {
                    if b_val == 0 || seen[..n_seen].contains(&b_val) {
                        continue;
                    }
                    seen[n_seen] = b_val;
                    n_seen += 1;
                    let (lq_box, lp_box) = if b_val == 1 {
                        (0.0, 0.0)
                    } else {
                        let b = b_val as f64;
                        let hit = 1.0 - 0.5 * b * rho_r;
                        if hit <= 0.0 {
                            continue;
                        }
                        (-(kl as f64) * b.log2(), (kl as f64) * hit.log2())
                    };
                    let mut prev_b: Option<(f64, f64)> = None;
                    for li in 0..18 {
                        let lcoll = log_npair + lq_box + sph_lq[li];
                        let lp_tot = lp_box + sph_lp[li];
                        let ls = (log_m_out - (log_avail + lp_tot)).max(0.0);
                        let t = ls + log_m_in.max(lcoll);
                        if t < best_t {
                            best_t = t;
                        }
                        if let Some((prev_lcoll, prev_lp)) = prev_b {
                            if (prev_lcoll > log_m_in && lcoll < log_m_in)
                                || (prev_lcoll < log_m_in && lcoll > log_m_in)
                            {
                                let theta = (prev_lcoll - log_m_in) / (prev_lcoll - lcoll);
                                let lp_kink = prev_lp + theta * (lp_tot - prev_lp);
                                let ls_kink = (log_m_out - (log_avail + lp_kink)).max(0.0);
                                let t_kink = ls_kink + log_m_in;
                                if t_kink < best_t {
                                    best_t = t_kink;
                                }
                            }
                        }
                        prev_b = Some((lcoll, lp_tot));
                    }
                }
            }
        }
    }
    best_t
}

/// Canonical `tau_z2` grid: strict superset of `[0.00..=0.36]` (step 0.04) plus `0.42, 0.48`.
pub(crate) const TAU_Z2_VALS: [f64; 12] = [
    0.0, 0.04, 0.08, 0.12, 0.16, 0.20, 0.24, 0.28, 0.32, 0.36, 0.42, 0.48,
];

/// Build `(eta_first, eta_mid, eta_last)` RAM profiles respecting `ram_budget`.
pub(crate) fn eta_profiles(ram_budget: RamBudget) -> Vec<(f64, f64, f64)> {
    match ram_budget {
        RamBudget::Strict => vec![(C_MEM_SIEVE, C_MEM_SIEVE, C_MEM_SIEVE)],
        RamBudget::Expanded { max_eta } => {
            let raw = [
                (C_MEM_SIEVE, C_MEM_SIEVE, C_MEM_SIEVE),
                (C_MEM_SIEVE, 0.235, 0.235),
                (C_MEM_SIEVE, 0.250, 0.250),
                (0.222, 0.235, 0.235),
                (0.225, 0.248, 0.248),
                (0.235, 0.235, 0.235),
                (0.245, 0.245, 0.245),
                (0.245, 0.220, 0.195),
                (0.255, 0.255, 0.255),
                (0.278, 0.278, 0.278),
                (0.285, 0.255, 0.225),
                (0.305, 0.305, 0.305),
            ];
            let mut out: Vec<(f64, f64, f64)> = raw
                .into_iter()
                .filter(|&(e1, em, el)| {
                    e1 <= max_eta + 1e-9 && em <= max_eta + 1e-9 && el <= max_eta + 1e-9
                })
                .collect();
            if out.is_empty() {
                out.push((C_MEM_SIEVE, C_MEM_SIEVE, C_MEM_SIEVE));
            }
            out
        }
        RamBudget::Unbounded => vec![
            (C_MEM_SIEVE, C_MEM_SIEVE, C_MEM_SIEVE),
            (C_MEM_SIEVE, 0.245, 0.245),
            (0.240, 0.240, 0.240),
            (0.260, 0.260, 0.260),
            (0.285, 0.285, 0.285),
            (0.310, 0.310, 0.310),
        ],
    }
}

/// Evaluate a candidate `gt[..depth]` allocation under Quenched Torus-Ball Carving LSH, including
/// optional final-level torus-ball targeting (`sig_end`), returning per-level times and total `t_tree`.
#[allow(clippy::too_many_arguments)]
#[inline]
pub(crate) fn eval_tree_allocation(
    depth: usize,
    k1: usize,
    beta_s: usize,
    rho_r: f64,
    c_last: f64,
    n_req_z2: f64,
    tidxs: &[usize; 9],
    pcap_z2: &[f64; 12],
    gt: &[usize; 9],
    ml: &[f64; 10],
    sc: &Z1Schedule,
    final_box_curve: &[(f64, f64); 18],
    t_base_min: f64,
    cur_cut: f64,
) -> Option<([f64; 9], f64, f64)> {
    let mut t_levels = [0.0_f64; 9];
    let mut gp = 0usize;
    let mut final_m_out = ml[depth];
    for j in 0..depth {
        let lp_prev = if gp > 0 {
            p_cap_fast_log2(sc.taus_z1[j], gp)
        } else {
            0.0
        };
        let mut facs = [(0usize, 0.0_f64); 2];
        let mut nf = 0usize;
        if gp > 0 {
            facs[nf] = (gp, sc.taus_z1[j]);
            nf += 1;
        }
        if TAU_Z2_VALS[tidxs[j]] > 0.0 {
            facs[nf] = (beta_s, TAU_Z2_VALS[tidxs[j]]);
            nf += 1;
        }

        let tj = if j < depth - 1 {
            let lp_new = if gt[j] == 0 {
                0.0
            } else {
                ((gt[j] as f64) * sc.tr_rate[j] - 0.5 * (gt[j] as f64).log2() - sc.tr_c0[j])
                    .min(0.0)
            };
            let log_avail = 2.0 * ml[j] + lp_prev + lp_new + pcap_z2[tidxs[j]];
            if log_avail < ml[j + 1] - 1e-9 {
                return None;
            }
            let tf = if gt[j] > 0 {
                Some((gt[j], &sc.tr_quenched[j]))
            } else {
                None
            };
            kkt_product_bdgl_time_log2(
                ml[j],
                ml[j + 1],
                log_avail,
                &facs[..nf],
                tf,
                None,
                t_base_min - 8.0,
            )
        } else {
            // Option 1: Exact final-level box on gt[depth - 1] (Quenched Torus-Ball Carving + 1D box fallback).
            let lp_box = -(gt[j] as f64) * c_last;
            let log_avail_box = 2.0 * ml[j] + lp_prev + lp_box + pcap_z2[tidxs[j]];
            let mut t_best = if log_avail_box >= ml[j + 1] - 1e-9 {
                let tf = if gt[j] > 0 {
                    Some((gt[j], final_box_curve))
                } else {
                    None
                };
                let bl = if gt[j] > 0 {
                    Some((gt[j], rho_r))
                } else {
                    None
                };
                kkt_product_bdgl_time_log2(
                    ml[j],
                    ml[j + 1],
                    log_avail_box,
                    &facs[..nf],
                    tf,
                    bl,
                    t_base_min - 8.0,
                )
            } else {
                1e9
            };

            // Option 2: Target tighter final torus ball `sig_end` on gt[depth - 1] when surplus permits.
            if gt[j] > 0 && t_best > t_base_min - 4.0 {
                let lp_ball = ((gt[j] as f64) * sc.sig_end_rate
                    - 0.5 * (gt[j] as f64).log2()
                    - sc.sig_end_c0)
                    .min(0.0);
                let m_out_all = n_req_z2 - ((k1 as f64) * sc.z1_box_rate + sc.z1_box_off);
                let log_avail_ball = 2.0 * ml[j] + lp_prev + lp_ball + pcap_z2[tidxs[j]];
                if m_out_all < cur_cut && log_avail_ball >= m_out_all - 1e-9 {
                    let t_ball = kkt_product_bdgl_time_log2(
                        ml[j],
                        m_out_all,
                        log_avail_ball,
                        &facs[..nf],
                        Some((gt[j], &sc.sig_end_quenched)),
                        None,
                        t_base_min - 8.0,
                    );
                    if t_ball < t_best {
                        t_best = t_ball;
                        final_m_out = m_out_all;
                    }
                }
            }
            t_best
        };

        if tj >= cur_cut + 0.5 || tj >= 1e8 {
            return None;
        }
        t_levels[j] = tj;
        gp += gt[j];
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
    Some((t_levels, t_tree, final_m_out))
}

/// Fast minimax `g`-rebalancing polish: transfers small batches of coordinates between the
/// slackest and tightest tree levels whenever `t_tree` is near the incumbent frontier.
#[allow(clippy::too_many_arguments)]
#[inline]
pub(crate) fn polish_minimax_g(
    depth: usize,
    k1: usize,
    beta_s: usize,
    rho_r: f64,
    c_last: f64,
    n_req_z2: f64,
    tidxs: &[usize; 9],
    pcap_z2: &[f64; 12],
    gt: &mut [usize; 9],
    ml: &mut [f64; 10],
    sc: &Z1Schedule,
    final_box_curve: &[(f64, f64); 18],
    t_base_min: f64,
    cur_cut: f64,
    t_lvls: &mut [f64; 9],
    t_tree: &mut f64,
    final_m_out: &mut f64,
) {
    if *t_tree >= cur_cut + 0.8 || *t_tree <= t_base_min - 2.0 {
        return;
    }
    for _step in 0..2 {
        let mut j_hi = 0usize;
        let mut j_lo = 0usize;
        for j in 1..depth {
            if t_lvls[j] > t_lvls[j_hi] {
                j_hi = j;
            }
            if t_lvls[j] < t_lvls[j_lo] {
                j_lo = j;
            }
        }
        if j_hi == j_lo {
            break;
        }
        let mut moved = false;
        for &dg in &[10isize, -10] {
            let from = if dg > 0 { j_lo } else { j_hi };
            let to = if dg > 0 { j_hi } else { j_lo };
            let amt = dg.unsigned_abs();
            if gt[from] < amt {
                continue;
            }
            let mut gt2 = *gt;
            gt2[from] -= amt;
            gt2[to] += amt;
            let g_sph2: usize = gt2[..(depth - 1)].iter().sum();
            let mut ml2 = *ml;
            ml2[depth] = n_req_z2
                + if g_sph2 > 0 {
                    -(g_sph2 as f64) * sc.z1_box_rate - sc.z1_box_off
                } else {
                    0.0
                };
            if ml2[depth] >= cur_cut {
                continue;
            }
            if let Some((tl2, tt2, fm2)) = eval_tree_allocation(
                depth,
                k1,
                beta_s,
                rho_r,
                c_last,
                n_req_z2,
                tidxs,
                pcap_z2,
                &gt2,
                &ml2,
                sc,
                final_box_curve,
                t_base_min,
                cur_cut,
            ) {
                if tt2 < *t_tree - 0.05 {
                    *gt = gt2;
                    ml[depth] = ml2[depth];
                    *t_lvls = tl2;
                    *t_tree = tt2;
                    *final_m_out = fm2;
                    moved = true;
                    break;
                }
            }
        }
        if !moved {
            break;
        }
    }
}

/// Staggered Spherical Zone-1 Split-Sieve Core-SVP estimator.
///
/// Replaces `l_infty`-box Zone-1 filtering with:
/// 1. Progressive Euclidean-ball contraction `B_2^{G_l}(sigma_l sqrt(G_l))` on accumulated Zone-1
///    coordinates (optimal under the Riesz-Sobolev rearrangement inequality),
/// 2. Information-theoretically optimal Quenched Torus-Ball Carving LSH (`(1/g) sum d_T(x_i, w_i)^2 <= R^2`,
///    enveloped with Circle-Cosine carving) on both intermediate torus balls and final-level boxes,
/// 3. Hybrid final-level exact box / final torus-ball matching with volume-conserving saddlepoint
///    sphere-to-box conversion, back-loaded minimax `g`-rebalancing, and `tau_z2 <= 0.48`,
/// 4. Closed-form KKT 3-factor Product LSH with ramping/tapering intermediate RAM (`M <= RAM_LE`)
///    and decoupled unprojected D4f truncation (`beta' <= beta - f_BKZ`).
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
            ram_budget: Self::DEFAULT_EXPANDED_BUDGET,
            d4f: D4fModel::None,
            metric: CostMetric::ClassicalCoreSvp,
            use_rescaling: false,
            beta_range: None,
        }
    }
}

impl SphericalSplitSieveEstimator {
    /// Default expanded-RAM preset matching the `RAM <= RAM_LE` budget (with strict Minkowski caps).
    pub const DEFAULT_EXPANDED_BUDGET: RamBudget = RamBudget::Expanded { max_eta: 0.305 };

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

        let eval_betas = |betas: &[usize],
                          step_k: usize,
                          init_cut: f64,
                          is_fine: bool|
         -> Option<SphericalSplitSieveOperatingPoint> {
            let global_cut = AtomicU64::new(init_cut.to_bits());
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
                        let mut fs_best = f64::INFINITY;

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
                        let pcap_z2: [f64; 12] = std::array::from_fn(|i| {
                            if TAU_Z2_VALS[i] == 0.0 {
                                0.0
                            } else {
                                p_cap_fast_log2(TAU_Z2_VALS[i], beta_s)
                            }
                        });

                        let mut k1 = k1_start;
                        'k1_loop: while k1 <= k1_hi {
                            cur_cut =
                                cur_cut.min(f64::from_bits(global_cut.load(Ordering::Relaxed)));
                            if t_base_min > cur_cut + 1e-9 || fs_best <= t_base_min + 0.02 {
                                break 'k1_loop;
                            }
                            let (k1_rem, l1) = l1_after_peel(n, m, q, k1, beta, wz, m_z);
                            if k1_rem > 0 {
                                k1 += step_k;
                                continue;
                            }
                            let m_r2 = n - k1;
                            let m2 = m_z + m_r2;
                            let r0 = slack * l1 * gh_ratio;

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
                                            m_z,
                                            s_r,
                                            m_r2,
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
                                                                    .map(|&i| TAU_Z2_VALS[i])
                                                                    .collect(),
                                                                eta_first: eta1,
                                                                eta_rest: eta_last,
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
            return eval_betas(&fine, 4, f64::INFINITY, true);
        }

        let coarse: Vec<usize> = (b_lo..=b_hi).rev().step_by(6).collect();
        let cr = eval_betas(&coarse, 10, f64::INFINITY, false)?;
        let fine: Vec<usize> = (cr.beta.saturating_sub(24).max(b_lo)..=(cr.beta + 12).min(b_hi))
            .rev()
            .collect();
        let fr = eval_betas(&fine, 4, cr.t_tot + 0.05, true);
        match fr {
            Some(f) if f.t_tot <= cr.t_tot => Some(f),
            _ => Some(cr),
        }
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
