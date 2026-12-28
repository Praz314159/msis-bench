use std::f64::consts::LN_2;
use std::sync::atomic::{AtomicU64, Ordering};

use msis_model::{D4fModel, ProblemSpec, RamBudget, SieveSlack};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use crate::baselines::{
    log2_sum, log2_sum3, quantum_bbht_lsh_components, quantum_final_grover_log2, CostEstimator,
    CostMetric, DilithiumRandomizedModel, LatticeEstimatorModel, SecurityEstimate,
};
use crate::geometry::{
    d4f_dimensions, d4f_gh_ratio, exact_sphere_box_rate, l1_after_peel, p_cap_fast_log2, p_z2_log2,
    quenched_torus_kkt_curve, zshape_k1_l1, TorusBallTable, C_MEM_SIEVE, KKT_LAMBDAS,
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

/// Input parameters for one level of KKT 3-factor Product LSH evaluation.
pub(crate) struct KktProductInput<'a> {
    pub(crate) log_m_in: f64,
    pub(crate) log_m_out: f64,
    pub(crate) log_avail: f64,
    pub(crate) factors: &'a [(usize, f64)],
    pub(crate) torus_factor: Option<(usize, &'a [(f64, f64); 18])>,
    pub(crate) box_last: Option<(usize, f64)>,
    pub(crate) skip_below: f64,
    pub(crate) is_quantum: bool,
    pub(crate) is_final: bool,
}

/// Closed-form KKT 3-factor Product LSH runtime across
/// `(S^{G_{l-1}-1}, T^{g_l}, S^{beta_s-1})` plus optional shifted `B`-bin final-level box fallback.
///
/// Full-dimensional spherical factors (`S^{G_{l-1}-1}` and `S^{beta_s-1}`) use exact spherical
/// cap BDGL, while the `g_l`-dimensional torus factor `T^{g_l}` uses the exact Riesz-Sobolev-optimal
/// Quenched Torus-Ball Carving curve (`quenched_torus_kkt_curve`) for both intermediate torus balls
/// and exact final-level boxes. When `is_quantum` is true, intermediate levels use Laarhoven (2015)
/// BBHT multi-solution Grover LSH and the final level uses direct 1-solution Grover over `L_{t-1}^2`.
#[inline]
pub(crate) fn kkt_product_bdgl_time_log2(inp: &KktProductInput<'_>) -> f64 {
    let KktProductInput {
        log_m_in,
        log_m_out,
        log_avail,
        factors,
        torus_factor,
        box_last,
        skip_below,
        is_quantum,
        is_final,
    } = *inp;
    if log_avail < log_m_out - 1e-9 {
        return 1e9;
    }
    if is_quantum && is_final {
        return quantum_final_grover_log2(log_m_in, 0.0, log_avail, log_m_out);
    }
    let log_npair = 2.0 * log_m_in;
    // Fast passive short-circuit: if unindexed pairwise scan (or direct BBHT Grover) already sits
    // far below `t_bkz`, further LSH tuning cannot move `t_tot` meaningfully.
    let t_passive = if is_quantum {
        (log_m_out + log_m_in - 0.5 * log_avail).max(log_m_out)
    } else {
        log_m_in.max(log_npair)
    };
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

    let mut best_t = if is_quantum { t_passive } else { 1e9_f64 };

    // Evaluate one `(lcoll, lp)` point (classical or quantum BBHT) and its exact balance kink.
    let eval_pt = |lcoll: f64, lp: f64| -> (f64, f64) {
        if is_quantum {
            let (t_pop, t_search) =
                quantum_bbht_lsh_components(log_m_in, log_m_out, log_avail, lcoll, lp);
            (t_pop.max(t_search), t_pop - t_search)
        } else {
            let ls = (log_m_out - (log_avail + lp)).max(0.0);
            (ls + log_m_in.max(lcoll), log_m_in - lcoll)
        }
    };

    // Mode A: Spherical BDGL + Quenched Torus-Ball / Fubini envelope across KKT_LAMBDAS,
    // plus exact kink-chord evaluation where population and collision/Grover costs balance.
    let mut prev_a: Option<(f64, f64, f64)> = None;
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
        let (t, gap) = eval_pt(lcoll, lp_sum);
        if t < best_t {
            best_t = t;
        }
        if let Some((prev_lcoll, prev_lp, prev_gap)) = prev_a {
            if (prev_gap < 0.0 && gap > 0.0) || (prev_gap > 0.0 && gap < 0.0) {
                let theta = (-prev_gap / (gap - prev_gap)).clamp(0.0, 1.0);
                let lcoll_k = prev_lcoll + theta * (lcoll - prev_lcoll);
                let lp_k = prev_lp + theta * (lp_sum - prev_lp);
                let (t_kink, _) = eval_pt(lcoll_k, lp_k);
                if t_kink < best_t {
                    best_t = t_kink;
                }
            }
        }
        prev_a = Some((lcoll, lp_sum, gap));
    }

    // Mode B: Shifted 1D B-bin box fallback on the final level (classical only; quantum final
    // level already returned exact direct Grover above).
    if !is_quantum && best_t > skip_below {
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
                    let mut prev_b: Option<(f64, f64, f64)> = None;
                    for li in 0..18 {
                        let lcoll = log_npair + lq_box + sph_lq[li];
                        let lp_tot = lp_box + sph_lp[li];
                        let (t, gap) = eval_pt(lcoll, lp_tot);
                        if t < best_t {
                            best_t = t;
                        }
                        if let Some((prev_lcoll, prev_lp, prev_gap)) = prev_b {
                            if (prev_gap < 0.0 && gap > 0.0) || (prev_gap > 0.0 && gap < 0.0) {
                                let theta = (-prev_gap / (gap - prev_gap)).clamp(0.0, 1.0);
                                let lcoll_k = prev_lcoll + theta * (lcoll - prev_lcoll);
                                let lp_k = prev_lp + theta * (lp_tot - prev_lp);
                                let (t_kink, _) = eval_pt(lcoll_k, lp_k);
                                if t_kink < best_t {
                                    best_t = t_kink;
                                }
                            }
                        }
                        prev_b = Some((lcoll, lp_tot, gap));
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

/// Shared per-candidate evaluation context for [`eval_tree_allocation`] and [`polish_minimax_g`].
pub(crate) struct TreeEvalCtx<'a> {
    pub(crate) depth: usize,
    pub(crate) k1: usize,
    pub(crate) beta_s: usize,
    pub(crate) rho_r: f64,
    pub(crate) c_last: f64,
    pub(crate) n_req_z2: f64,
    pub(crate) tidxs: &'a [usize; 9],
    pub(crate) pcap_z2: &'a [f64; 12],
    pub(crate) sc: &'a Z1Schedule,
    pub(crate) final_box_curve: &'a [(f64, f64); 18],
    pub(crate) t_base_min: f64,
    pub(crate) cur_cut: f64,
    pub(crate) is_quantum: bool,
}

/// Evaluate a candidate `gt[..depth]` allocation under Quenched Torus-Ball Carving LSH, including
/// optional final-level torus-ball targeting (`sig_end`), returning per-level times and total `t_tree`.
#[inline]
pub(crate) fn eval_tree_allocation(
    ctx: &TreeEvalCtx<'_>,
    gt: &[usize; 9],
    ml: &[f64; 10],
) -> Option<([f64; 9], f64, f64)> {
    let depth = ctx.depth;
    let sc = ctx.sc;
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
        if TAU_Z2_VALS[ctx.tidxs[j]] > 0.0 {
            facs[nf] = (ctx.beta_s, TAU_Z2_VALS[ctx.tidxs[j]]);
            nf += 1;
        }

        let tj = if j < depth - 1 {
            let lp_new = if gt[j] == 0 {
                0.0
            } else {
                ((gt[j] as f64) * sc.tr_rate[j] - 0.5 * (gt[j] as f64).log2() - sc.tr_c0[j])
                    .min(0.0)
            };
            let log_avail = 2.0 * ml[j] + lp_prev + lp_new + ctx.pcap_z2[ctx.tidxs[j]];
            if log_avail < ml[j + 1] - 1e-9 {
                return None;
            }
            let tf = if gt[j] > 0 {
                Some((gt[j], &sc.tr_quenched[j]))
            } else {
                None
            };
            kkt_product_bdgl_time_log2(&KktProductInput {
                log_m_in: ml[j],
                log_m_out: ml[j + 1],
                log_avail,
                factors: &facs[..nf],
                torus_factor: tf,
                box_last: None,
                skip_below: ctx.t_base_min - 8.0,
                is_quantum: ctx.is_quantum,
                is_final: false,
            })
        } else {
            // Option 1: Exact final-level box on gt[depth - 1] (Quenched Torus-Ball Carving + 1D box fallback;
            // direct 1-solution Grover when `is_quantum`).
            let lp_box = -(gt[j] as f64) * ctx.c_last;
            let log_avail_box = 2.0 * ml[j] + lp_prev + lp_box + ctx.pcap_z2[ctx.tidxs[j]];
            let mut t_best = if log_avail_box >= ml[j + 1] - 1e-9 {
                let tf = if gt[j] > 0 {
                    Some((gt[j], ctx.final_box_curve))
                } else {
                    None
                };
                let bl = if gt[j] > 0 {
                    Some((gt[j], ctx.rho_r))
                } else {
                    None
                };
                kkt_product_bdgl_time_log2(&KktProductInput {
                    log_m_in: ml[j],
                    log_m_out: ml[j + 1],
                    log_avail: log_avail_box,
                    factors: &facs[..nf],
                    torus_factor: tf,
                    box_last: bl,
                    skip_below: ctx.t_base_min - 8.0,
                    is_quantum: ctx.is_quantum,
                    is_final: true,
                })
            } else {
                1e9
            };

            // Option 2: Target tighter final torus ball `sig_end` on gt[depth - 1] when surplus permits.
            if gt[j] > 0 && t_best > ctx.t_base_min - 4.0 {
                let lp_ball = ((gt[j] as f64) * sc.sig_end_rate
                    - 0.5 * (gt[j] as f64).log2()
                    - sc.sig_end_c0)
                    .min(0.0);
                let m_out_all = ctx.n_req_z2 - ((ctx.k1 as f64) * sc.z1_box_rate + sc.z1_box_off);
                let log_avail_ball = 2.0 * ml[j] + lp_prev + lp_ball + ctx.pcap_z2[ctx.tidxs[j]];
                if (ctx.is_quantum || m_out_all < ctx.cur_cut) && log_avail_ball >= m_out_all - 1e-9
                {
                    let t_ball = kkt_product_bdgl_time_log2(&KktProductInput {
                        log_m_in: ml[j],
                        log_m_out: m_out_all,
                        log_avail: log_avail_ball,
                        factors: &facs[..nf],
                        torus_factor: Some((gt[j], &sc.sig_end_quenched)),
                        box_last: None,
                        skip_below: ctx.t_base_min - 8.0,
                        is_quantum: ctx.is_quantum,
                        is_final: true,
                    });
                    if t_ball < t_best {
                        t_best = t_ball;
                        final_m_out = m_out_all;
                    }
                }
            }
            t_best
        };

        if tj >= ctx.cur_cut + 0.5 || tj >= 1e8 {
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
#[inline]
pub(crate) fn polish_minimax_g(
    ctx: &TreeEvalCtx<'_>,
    gt: &mut [usize; 9],
    ml: &mut [f64; 10],
    t_lvls: &mut [f64; 9],
    t_tree: &mut f64,
    final_m_out: &mut f64,
) {
    let depth = ctx.depth;
    if *t_tree >= ctx.cur_cut + 0.8 || *t_tree <= ctx.t_base_min - 2.0 {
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
            ml2[depth] = ctx.n_req_z2
                + if g_sph2 > 0 {
                    -(g_sph2 as f64) * ctx.sc.z1_box_rate - ctx.sc.z1_box_off
                } else {
                    0.0
                };
            if !ctx.is_quantum && ml2[depth] >= ctx.cur_cut {
                continue;
            }
            if let Some((tl2, tt2, fm2)) = eval_tree_allocation(ctx, &gt2, &ml2) {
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

/// Shared search parameters for the staggered spherical + Quenched Torus-Ball tree engine
/// used by both [`SphericalSplitSieveEstimator`] and [`crate::CoprimeCodeSplitSieveEstimator`].
pub(crate) struct StaggeredSearchCtx<'a> {
    pub(crate) k1: usize,
    pub(crate) l1: f64,
    pub(crate) m_z: usize,
    pub(crate) m_r2: usize,
    pub(crate) s_z: f64,
    pub(crate) s_r: f64,
    pub(crate) wz: f64,
    pub(crate) rho_r: f64,
    pub(crate) c_last: f64,
    pub(crate) r0: f64,
    pub(crate) gh_ratio: f64,
    pub(crate) beta_s: usize,
    pub(crate) m0: f64,
    pub(crate) ram_cap: f64,
    pub(crate) separate_stage2: bool,
    pub(crate) tree_gate_offset: f64,
    pub(crate) is_quantum: bool,
    pub(crate) t_bkz: f64,
    pub(crate) t_sieve: f64,
    pub(crate) t_base_min: f64,
    /// Immutable deterministic ceiling (e.g. coarse `init_cut`) used to bound `polish_minimax_g`
    /// without depending on rayon thread-scheduling races on `global_cut`.
    pub(crate) det_cut: f64,
    pub(crate) is_fine: bool,
    pub(crate) depths: &'a [usize],
    pub(crate) eta_triples: &'a [(f64, f64, f64)],
    pub(crate) pcap_z2: &'a [f64; 12],
    pub(crate) z1_by_depth: &'a [Vec<Z1Schedule>],
    pub(crate) final_box_curve: &'a [(f64, f64); 18],
}

/// Best staggered-tree operating point returned when [`search_staggered_tree`] improves `cur_cut`.
pub(crate) struct StaggeredTreeHit {
    pub(crate) t_tot: f64,
    pub(crate) t_tree: f64,
    pub(crate) ram: f64,
    pub(crate) depth: usize,
    pub(crate) g_sched: Vec<usize>,
    pub(crate) taus_z2: Vec<f64>,
    pub(crate) eta_first: f64,
    pub(crate) eta_rest: f64,
    pub(crate) sig_start_q: f64,
    pub(crate) alpha_z1: f64,
}

/// Interpolate a linear `tau_Z2` schedule across `depth` merge levels and compute the
/// resulting Euclidean radius trajectory `r_list[0..=depth]`.
fn build_tau_and_radius_schedule(
    depth: usize,
    t_st: f64,
    t_en: f64,
    r0: f64,
) -> ([usize; 9], [f64; 10]) {
    let mut tidxs = [0usize; 9];
    let mut r_list = [0.0_f64; 10];
    r_list[0] = r0;
    for i in 0..depth {
        let target_t = t_st + (t_en - t_st) * (i as f64) / ((depth - 1) as f64);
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
        r_list[i + 1] = r_list[i] * (2.0 * (1.0 - TAU_Z2_VALS[bi])).sqrt();
    }
    (tidxs, r_list)
}

/// Build the ramping/tapering intermediate RAM profile `m_list[0..depth]` capped by both
/// `ram_cap` and Minkowski lattice point density inside `B_2^{beta_s}(r_list[l])`.
fn build_level_ram_profile(
    ctx: &StaggeredSearchCtx<'_>,
    depth: usize,
    r_list: &[f64; 10],
    eta1: f64,
    eta_mid: f64,
    eta_last: f64,
) -> [f64; 10] {
    let mut m_list = [0.0_f64; 10];
    m_list[0] = ctx.m0;
    for l in 1..depth {
        let eta_l = if depth == 2 || l == 1 {
            eta1
        } else if (eta_mid - eta_last).abs() < 1e-9 || depth == 3 {
            eta_last
        } else {
            let frac = ((l - 1) as f64) / ((depth - 2) as f64);
            if frac <= 0.5 {
                eta1 + (eta_mid - eta1) * 2.0 * frac
            } else {
                eta_mid + (eta_last - eta_mid) * 2.0 * (frac - 0.5)
            }
        };
        let mut cap_l = ctx.ram_cap.max(ctx.m0).min(eta_l * (ctx.beta_s as f64));
        if r_list[l] > ctx.l1 * ctx.gh_ratio {
            let mink_l = (ctx.beta_s as f64) * (r_list[l] / (ctx.l1 * ctx.gh_ratio)).log2();
            cap_l = cap_l.min(ctx.m0.max(mink_l));
        } else {
            cap_l = cap_l.min(ctx.m0);
        }
        m_list[l] = cap_l;
    }
    m_list
}

/// Compute the maximum feasible per-level Zone-1 coordinate allocation `g[0..depth]` under
/// available pair budgets `b_bud` and `b_last_base`. Returns `(g, sum(g))` if `sum(g) >= k1`.
fn compute_max_g_allocation(
    ctx: &StaggeredSearchCtx<'_>,
    depth: usize,
    b_bud: &[f64; 9],
    b_last_base: f64,
    sc: &Z1Schedule,
) -> Option<([usize; 9], usize)> {
    let mut g = [0usize; 9];
    let mut g_pref = 0usize;
    for j in 0..(depth - 1) {
        let used = (g_pref as f64) * sc.c_prev[j] + if g_pref > 0 { 2.5 } else { 0.0 };
        let rem = b_bud[j] - used;
        if rem < 0.0 {
            return None;
        }
        let cap_j = ((rem - 2.0).max(0.0) / sc.c_new[j]).floor() as usize;
        g[j] = cap_j;
        g_pref += cap_j;
    }

    let z1_conv = if g_pref > 0 {
        -(g_pref as f64) * sc.z1_box_rate - sc.z1_box_off
    } else {
        0.0
    };
    let mut rem_last = b_last_base
        - ((g_pref as f64) * sc.c_prev[depth - 1] + z1_conv + if g_pref > 0 { 2.5 } else { 0.0 });
    if rem_last < 0.0 {
        let per_c = sc.c_prev[depth - 1] - sc.z1_box_rate;
        if per_c <= 0.0 {
            return None;
        }
        let cut_need = ((-rem_last) / per_c).ceil() as usize;
        if cut_need > g_pref {
            return None;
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
            -(g_pref as f64) * sc.z1_box_rate - sc.z1_box_off
        } else {
            0.0
        };
        rem_last = b_last_base
            - ((g_pref as f64) * sc.c_prev[depth - 1] + z1_c2 + if g_pref > 0 { 2.5 } else { 0.0 });
        if rem_last < 0.0 {
            return None;
        }
    }
    g[depth - 1] = (rem_last / ctx.c_last).floor() as usize;
    let g_sum: usize = g[..depth].iter().sum();
    if g_sum < ctx.k1 {
        return None;
    }
    Some((g, g_sum))
}

/// Trim a feasible coordinate capacity vector `g[0..depth]` (`sum >= k1`) down to exact sum `k1`
/// using one of three strategies: front-trim (`0`), proportional (`1`), or back-loaded (`2`).
fn apply_g_trim_mode(
    ctx: &StaggeredSearchCtx<'_>,
    depth: usize,
    g: &[usize; 9],
    g_sum: usize,
    trim_mode: usize,
    b_last_base: f64,
    sc: &Z1Schedule,
) -> Option<[usize; 9]> {
    let k1 = ctx.k1;
    let c_last = ctx.c_last;
    let excess0 = g_sum - k1;
    if excess0 == 0 && trim_mode == 1 {
        return None;
    }
    let mut gt = *g;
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
            *gj = ((*gj as f64) * scale).floor() as usize;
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
        let max_last = ((b_last_base / c_last).floor() as usize).min(k1);
        let mut lo_gl = g[depth - 1].min(k1);
        let mut hi_gl = max_last;
        while lo_gl < hi_gl {
            let mid_gl = (lo_gl + hi_gl).div_ceil(2);
            let gpn = k1 - mid_gl;
            let z1c = if gpn > 0 {
                -(gpn as f64) * sc.z1_box_rate - sc.z1_box_off
            } else {
                0.0
            };
            let req_last = (mid_gl as f64) * c_last
                + (gpn as f64) * sc.c_prev[depth - 1]
                + z1c
                + if gpn > 0 { 2.5 } else { 0.0 };
            if req_last <= b_last_base {
                lo_gl = mid_gl;
            } else {
                hi_gl = mid_gl - 1;
            }
        }
        let rem_k = k1 - lo_gl;
        let gp_sum: usize = g[..(depth - 1)].iter().sum();
        if lo_gl > g[depth - 1] && gp_sum >= rem_k {
            gt[depth - 1] = lo_gl;
            let mut ex = gp_sum - rem_k;
            for gj in gt.iter_mut().take(depth - 1) {
                let cut = (*gj).min(ex);
                *gj -= cut;
                ex -= cut;
                if ex == 0 {
                    break;
                }
            }
        } else {
            return None;
        }
    }
    Some(gt)
}

/// Shared depth `2..=7` staggered spherical Zone-1 + Quenched Torus-Ball Carving tree search.
///
/// Updates `cur_cut`, `fs_best`, and `global_cut` in place and returns `Some(hit)` whenever a
/// strictly cheaper tree configuration is found.
pub(crate) fn search_staggered_tree(
    ctx: &StaggeredSearchCtx<'_>,
    cur_cut: &mut f64,
    fs_best: &mut f64,
    global_cut: &AtomicU64,
) -> Option<StaggeredTreeHit> {
    let m2 = ctx.m_z + ctx.m_r2;
    let mut best_hit: Option<StaggeredTreeHit> = None;

    for &depth in ctx.depths {
        *cur_cut = (*cur_cut).min(f64::from_bits(global_cut.load(Ordering::Relaxed)));
        if ctx.t_base_min > *cur_cut + 1e-9 || *fs_best <= ctx.t_base_min + 0.02 {
            break;
        }
        let scheds = &ctx.z1_by_depth[depth];
        if scheds.is_empty() {
            continue;
        }
        let fast_break = ctx.tree_gate_offset > 0.0 || ctx.is_quantum;
        for (start_idx, &t_st) in TAU_Z2_VALS.iter().enumerate() {
            if fast_break && *fs_best <= ctx.t_base_min + 0.02 {
                break;
            }
            for (end_idx, &t_en) in TAU_Z2_VALS.iter().enumerate() {
                if fast_break && *fs_best <= ctx.t_base_min + 0.02 {
                    break;
                }
                if end_idx > start_idx
                    && !(ctx.is_fine
                        && matches!(start_idx, 4 | 6)
                        && matches!(end_idx, 6 | 8 | 10 | 11))
                {
                    continue;
                }
                if start_idx >= end_idx && (start_idx - end_idx) % 2 == 1 && depth >= 6 {
                    continue;
                }
                let (tidxs, r_list) = build_tau_and_radius_schedule(depth, t_st, t_en, ctx.r0);
                let lp_z2 = p_z2_log2(
                    r_list[depth] / (m2 as f64).sqrt(),
                    ctx.s_z,
                    ctx.m_z,
                    ctx.s_r,
                    ctx.m_r2,
                    ctx.wz,
                );
                if lp_z2 <= -1e8 {
                    continue;
                }
                let n_req_z2 = -lp_z2;

                let mut seen_m: Vec<[f64; 10]> = Vec::with_capacity(ctx.eta_triples.len());
                let goff = ctx.tree_gate_offset;
                for &(eta1, eta_mid, eta_last) in ctx.eta_triples {
                    if fast_break && *fs_best <= ctx.t_base_min + 0.02 {
                        break;
                    }
                    let mut m_list =
                        build_level_ram_profile(ctx, depth, &r_list, eta1, eta_mid, eta_last);
                    if m_list[0..depth]
                        .iter()
                        .any(|&mv| mv + goff >= *cur_cut + 1e-6)
                    {
                        continue;
                    }
                    if seen_m
                        .iter()
                        .any(|prev| (1..depth).all(|l| (prev[l] - m_list[l]).abs() < 0.05))
                    {
                        continue;
                    }
                    seen_m.push(m_list);

                    let mut b_bud = [0.0_f64; 9];
                    if (0..(depth - 1)).any(|j| {
                        b_bud[j] = 2.0 * m_list[j] + ctx.pcap_z2[tidxs[j]] - m_list[j + 1] - 0.1;
                        b_bud[j] < 0.0
                    }) {
                        continue;
                    }
                    let b_last_base =
                        2.0 * m_list[depth - 1] + ctx.pcap_z2[tidxs[depth - 1]] - n_req_z2 - 0.1;
                    if b_last_base < 0.0 {
                        continue;
                    }

                    let n_modes = if ctx.is_fine { 3 } else { 2 };
                    for sc in scheds {
                        let Some((g, g_sum)) =
                            compute_max_g_allocation(ctx, depth, &b_bud, b_last_base, sc)
                        else {
                            continue;
                        };
                        for trim_mode in 0..n_modes {
                            let Some(mut gt) = apply_g_trim_mode(
                                ctx,
                                depth,
                                &g,
                                g_sum,
                                trim_mode,
                                b_last_base,
                                sc,
                            ) else {
                                continue;
                            };

                            let g_sph_tot: usize = gt[..(depth - 1)].iter().sum();
                            let n_req_z1 = if g_sph_tot > 0 {
                                -(g_sph_tot as f64) * sc.z1_box_rate - sc.z1_box_off
                            } else {
                                0.0
                            };
                            m_list[depth] = n_req_z2 + n_req_z1;
                            // In the fine pass, `polish_minimax_g` can lower both `t_tree` and
                            // `m_list[depth]` by >1 bit. Bound pre-polish evaluation by the
                            // deterministic thread-local ceiling `(fs_best, det_cut)` instead of
                            // the shared atomic `global_cut` so rayon thread scheduling order can
                            // never non-deterministically prune a polishable winner.
                            let eval_cut_gates = if ctx.is_fine {
                                let base_ceil = if ctx.det_cut.is_finite() {
                                    ctx.det_cut + 0.8
                                } else {
                                    ctx.t_base_min + 6.0
                                };
                                (*fs_best + 1.5).min(base_ceil)
                            } else {
                                *cur_cut + 1e-6
                            };
                            let eval_cut_raw = eval_cut_gates - goff;
                            if !ctx.is_quantum && m_list[depth] >= eval_cut_raw {
                                continue;
                            }

                            let eval_ctx = TreeEvalCtx {
                                depth,
                                k1: ctx.k1,
                                beta_s: ctx.beta_s,
                                rho_r: ctx.rho_r,
                                c_last: ctx.c_last,
                                n_req_z2,
                                tidxs: &tidxs,
                                pcap_z2: ctx.pcap_z2,
                                sc,
                                final_box_curve: ctx.final_box_curve,
                                t_base_min: ctx.t_base_min - goff,
                                cur_cut: eval_cut_raw,
                                is_quantum: ctx.is_quantum,
                            };

                            let Some((mut t_lvls, mut t_tree, mut final_m_out)) =
                                eval_tree_allocation(&eval_ctx, &gt, &m_list)
                            else {
                                continue;
                            };

                            if ctx.is_fine && (!fast_break || t_tree + goff > ctx.t_base_min - 6.5)
                            {
                                polish_minimax_g(
                                    &eval_ctx,
                                    &mut gt,
                                    &mut m_list,
                                    &mut t_lvls,
                                    &mut t_tree,
                                    &mut final_m_out,
                                );
                            }

                            let t_tree_eff = t_tree + goff;
                            let t_tot = if !ctx.separate_stage2 {
                                log2_sum(ctx.t_bkz, t_tree_eff)
                            } else {
                                log2_sum3(ctx.t_bkz, ctx.t_sieve, t_tree_eff)
                            };
                            if t_tot < *fs_best {
                                *fs_best = t_tot;
                            }
                            if t_tot < *cur_cut {
                                *cur_cut = t_tot;
                                if t_tot >= 0.0 {
                                    global_cut.fetch_min(t_tot.to_bits(), Ordering::Relaxed);
                                }
                                let ram_init = if ctx.is_quantum { 0.0 } else { final_m_out };
                                let ram = m_list[..depth].iter().copied().fold(ram_init, f64::max);
                                best_hit = Some(StaggeredTreeHit {
                                    t_tot,
                                    t_tree: t_tree_eff,
                                    ram,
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
                                });
                            }
                        }
                    }
                }
            }
        }
    }

    best_hit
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
        let d4f = self.metric.effective_d4f(self.d4f);
        let is_gates = self.metric.is_concrete_gates();
        let is_quantum = self.metric.is_quantum();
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

        let f_ref = d4f_dimensions(d4f, rand.beta);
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
                    let f_bkz = d4f_dimensions(d4f, beta);
                    let mut local_best: Option<SphericalSplitSieveOperatingPoint> = None;
                    let mut cur_cut = f64::from_bits(global_cut.load(Ordering::Relaxed));

                    let (k1_nat, _) = zshape_k1_l1(m, q, vol_logq, beta);
                    let mut k1_start = k1_nat;
                    let k1_limit = n.saturating_sub(32);
                    while k1_start < k1_limit
                        && l1_after_peel(n, m, q, k1_start, beta, wz, m_z).0 > 0
                    {
                        k1_start += 1;
                    }
                    let k1_hi = (k1_start + 40).min(k1_limit);
                    let eff_dim_floor = m.saturating_sub(k1_hi);
                    let t_bkz_floor = self.metric.bkz_cost_log2(beta, f_bkz, eff_dim_floor);
                    let fs_cands =
                        self.metric
                            .stage2_fs_candidates(d4f, beta, f_bkz, eff_dim_floor);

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
                        if t_base_floor > cur_cut + 1e-9 {
                            continue;
                        }
                        let mut fs_best = f64::INFINITY;

                        let gh_ratio = d4f_gh_ratio(beta, f_sieve);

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
                            let m_r2 = n - k1;
                            let t_bkz = self.metric.bkz_cost_log2(beta, f_bkz, m_z + m_r2);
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
                                k1 += step_k;
                                continue;
                            }
                            let (k1_rem, l1) = l1_after_peel(n, m, q, k1, beta, wz, m_z);
                            if k1_rem > 0 {
                                k1 += step_k;
                                continue;
                            }
                            let r0 = slack * l1 * gh_ratio;
                            let search_ctx = StaggeredSearchCtx {
                                k1,
                                l1,
                                m_z,
                                m_r2,
                                s_z,
                                s_r,
                                wz,
                                rho_r,
                                c_last,
                                r0,
                                gh_ratio,
                                beta_s,
                                m0,
                                ram_cap,
                                separate_stage2,
                                tree_gate_offset,
                                is_quantum,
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
                                local_best = Some(SphericalSplitSieveOperatingPoint {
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
                                    depth: hit.depth,
                                    g_sched: hit.g_sched,
                                    taus_z2: hit.taus_z2,
                                    eta_first: hit.eta_first,
                                    eta_rest: hit.eta_rest,
                                    sig_start_q: hit.sig_start_q,
                                    alpha_z1: hit.alpha_z1,
                                    gh_ratio,
                                });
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
