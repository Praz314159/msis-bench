use msis_estimate::{delta_0, p_cap_exact, theoretical_zshape_log2_profile};
use msis_model::{dot_i64_f64, erf_approx, l2_norm, linf_norm, ProblemSpec, SisInstance};
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha20Rng;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use crate::bkz::{bkz_reduce, BasisSource, BkzParams};
use crate::gso::GsoState;
use crate::sieve::gauss_sieve_sublattice;
use crate::solver::{build_base_entries, passive_merge_level, MergeLevelParams};

/// Empirical vs. theoretical Z-shape GSO calibration report (Figure 7a).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ZShapeAuditReport {
    pub target_id: String,
    pub beta_requested: usize,
    pub beta_reached: usize,
    pub wall_ms: u64,
    pub svp_calls: u64,
    pub empirical_q_plateau: usize,
    pub predicted_q_plateau: usize,
    pub empirical_one_plateau: usize,
    pub predicted_one_plateau: usize,
    pub empirical_slope_log2: f64,
    pub predicted_slope_log2: f64,
    pub rmse_log2_bstar: f64,
    pub empirical_sigma: f64,
    pub predicted_sigma: f64,
    pub empirical_kurtosis: f64,
    pub empirical_in_box_frac: f64,
    pub empirical_log2_bstar: Vec<f64>,
    pub predicted_log2_bstar: Vec<f64>,
}

/// Per-level angular concentration and mean-norm growth inside `V_beta`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MergeLevelMetrics {
    pub level: usize,
    pub d_eff: f64,
    pub cap_hit_rate: f64,
    pub mean_norm_ratio: f64,
}

/// Coordinatewise leverage-score dispersion and Royen anisotropy penalty on a reduced basis.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct LeverageAuditMetrics {
    pub beta_sub: usize,
    pub mean_leverage: f64,
    pub leverage_std: f64,
    pub haar_leverage_std: f64,
    /// Full-vector Royen Gaussian tail penalty in bits at `s/sigma = 3.80`.
    pub royen_anisotropy_penalty_bits: f64,
}

/// Empirical angular-concentration & multi-level pruning report directly on an imported
/// external sieve pool (`G6K`, `fpylll`, `flatter`, or precomputed `.fplll` / JSON pool).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PoolAuditReport {
    pub backend: String,
    pub dim_m2: usize,
    pub pool_size: usize,
    pub beta_ref: usize,
    pub mean_r0: f64,
    pub tau_test: f64,
    pub tau_merge: f64,
    pub base_d_eff: f64,
    pub base_cap_hit_rate: f64,
    pub theory_cap_hit_rate: f64,
    pub ambient_cap_hit_rate: f64,
    pub coord_shrinkage: f64,
    pub levels: Vec<MergeLevelMetrics>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub leverage: Option<LeverageAuditMetrics>,
}

/// Complete subspace pruning & leverage-score audit report on any reduced basis
/// (in-process BKZ or imported external `.fplll` basis from `G6K` / `flatter`).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SubspaceAuditReport {
    pub dim_m2: usize,
    pub beta_sub: usize,
    pub tau_test: f64,
    pub tau_merge: f64,
    pub base_d_eff: f64,
    pub base_cap_hit_rate: f64,
    pub theory_cap_hit_rate: f64,
    pub ambient_cap_hit_rate: f64,
    pub coord_shrinkage: f64,
    pub mean_leverage: f64,
    pub leverage_std: f64,
    pub haar_leverage_std: f64,
    /// Full-vector Royen Gaussian tail penalty in bits at `s/sigma = 3.80` (exact per-coordinate `h_j` vs balanced `h_bar`).
    pub royen_anisotropy_penalty_bits: f64,
    pub levels: Vec<MergeLevelMetrics>,
}

/// Multi-seed end-to-end Passive Split-Sieve vs. baseline report (Table 11).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct E2eAuditReport {
    pub target_id: String,
    pub seeds: usize,
    pub beta_bkz: usize,
    pub k1: usize,
    pub beta_sub: usize,
    pub s_target: i64,
    pub unpeeled_qplat_mean: f64,
    pub unpeeled_qplat_std: f64,
    pub peeled_qplat_mean: f64,
    pub sv_solved: usize,
    pub sv_best_linf_mean: f64,
    pub sv_best_linf_std: f64,
    pub unp_solved: usize,
    pub unp_best_linf_mean: f64,
    pub unp_best_linf_std: f64,
    pub unp_r2_ratio_mean: f64,
    pub unp_r2_ratio_std: f64,
    pub unp_root_hits: usize,
    pub unp_root_total: usize,
    pub passive_solved: usize,
    pub passive_best_linf_mean: f64,
    pub passive_best_linf_std: f64,
    pub passive_r2_ratio_mean: f64,
    pub passive_r2_ratio_std: f64,
    pub passive_root_hits: usize,
    pub passive_root_total: usize,
    pub royen_proxy_seed_mean: f64,
    pub royen_proxy_root_weighted: f64,
}

fn mean_std(vals: &[f64]) -> (f64, f64) {
    if vals.is_empty() {
        return (0.0, 0.0);
    }
    let n = vals.len() as f64;
    let m = vals.iter().sum::<f64>() / n;
    let v = if vals.len() > 1 {
        vals.iter().map(|x| (x - m) * (x - m)).sum::<f64>() / (n - 1.0)
    } else {
        0.0
    };
    (m, v.sqrt())
}

fn linear_slope(ys: &[f64]) -> f64 {
    let n = ys.len();
    if n < 2 {
        return 0.0;
    }
    let nf = n as f64;
    let mean_x = 0.5 * (nf - 1.0);
    let mean_y: f64 = ys.iter().sum::<f64>() / nf;
    let mut num = 0.0;
    let mut den = 0.0;
    for (i, &y) in ys.iter().enumerate() {
        let dx = (i as f64) - mean_x;
        num += dx * (y - mean_y);
        den += dx * dx;
    }
    if den > 1e-12 {
        num / den
    } else {
        0.0
    }
}

/// Audit a reduced basis's Gram-Schmidt Z-shape against piecewise-linear GSA.
pub fn audit_zshape(
    inst: &SisInstance,
    source: &BasisSource,
    beta_requested: usize,
) -> Result<ZShapeAuditReport, String> {
    let (gso, rep) = source.materialize(inst, None)?;
    let spec = inst.spec();
    let q = spec.q;
    let lq = q.as_f64().log2();
    let m = gso.b_norm_sq.len();
    let beta_reached = if rep.max_beta_reached > 0 {
        rep.max_beta_reached
    } else {
        beta_requested
    };

    let empirical_log2_bstar: Vec<f64> = gso
        .b_norm_sq
        .iter()
        .map(|&nsq| 0.5 * nsq.max(1e-12).log2())
        .collect();
    let (predicted_log2_bstar, predicted_q_plateau, predicted_one_plateau) =
        theoretical_zshape_log2_profile(spec.n(), m, q.value(), beta_reached);

    let empirical_q_plateau = empirical_log2_bstar
        .iter()
        .take_while(|&&v| v >= lq - 0.03)
        .count();
    let empirical_one_plateau = empirical_log2_bstar
        .iter()
        .rev()
        .take_while(|&&v| v <= 0.05)
        .count();

    let z2_lo = empirical_q_plateau.min(m.saturating_sub(2));
    let z2_hi = m
        .saturating_sub(empirical_one_plateau)
        .max(z2_lo + 2)
        .min(m);
    let empirical_slope_log2 = linear_slope(&empirical_log2_bstar[z2_lo..z2_hi]);
    let predicted_slope_log2 = -2.0 * delta_0(beta_reached).log2();

    let mse: f64 = empirical_log2_bstar
        .iter()
        .zip(&predicted_log2_bstar)
        .map(|(&e, &p)| (e - p) * (e - p))
        .sum::<f64>()
        / (m.max(1) as f64);

    let mut sum_x2 = 0.0;
    let mut sum_x4 = 0.0;
    let mut count = 0usize;
    let mut in_box = 0usize;
    let mut vecs_sampled = 0usize;
    let mut first_l2 = 0.0;
    let s_bound = spec.bound.bound_r();

    for row in gso.basis.row_iter().skip(empirical_q_plateau) {
        let mut v = row.to_vec();
        q.center_slice(&mut v);
        if !q.is_nontrivial(&v) {
            continue;
        }
        if vecs_sampled == 0 {
            first_l2 = l2_norm(&v);
        }
        vecs_sampled += 1;
        for &xi in &v {
            if xi.abs() <= s_bound {
                in_box += 1;
            }
            let xf = xi as f64;
            let x2 = xf * xf;
            sum_x2 += x2;
            sum_x4 += x2 * x2;
            count += 1;
        }
        if vecs_sampled >= 16 {
            break;
        }
    }

    let mean_x2 = if count > 0 {
        sum_x2 / (count as f64)
    } else {
        0.0
    };
    let mean_x4 = if count > 0 {
        sum_x4 / (count as f64)
    } else {
        0.0
    };
    let z2_dim = m.saturating_sub(empirical_q_plateau).max(1) as f64;

    Ok(ZShapeAuditReport {
        target_id: spec.id.clone(),
        beta_requested,
        beta_reached,
        wall_ms: rep.wall_ms,
        svp_calls: rep.svp_calls,
        empirical_q_plateau,
        predicted_q_plateau,
        empirical_one_plateau,
        predicted_one_plateau,
        empirical_slope_log2,
        predicted_slope_log2,
        rmse_log2_bstar: mse.sqrt(),
        empirical_sigma: mean_x2.sqrt(),
        predicted_sigma: first_l2 / z2_dim.sqrt(),
        empirical_kurtosis: if mean_x2 > 1e-12 {
            mean_x4 / (mean_x2 * mean_x2)
        } else {
            0.0
        },
        empirical_in_box_frac: if count > 0 {
            (in_box as f64) / (count as f64)
        } else {
            0.0
        },
        empirical_log2_bstar,
        predicted_log2_bstar,
    })
}

fn measure_angular_stats(
    pool: &[Vec<i64>],
    tau_test: f64,
    samples: usize,
    rng: &mut impl Rng,
) -> (f64, f64, f64) {
    let n = pool.len();
    if n < 2 {
        return (0.0, 0.0, 1.0);
    }
    let norms: Vec<f64> = pool.iter().map(|v| l2_norm(v)).collect();
    let mut sum_cos2 = 0.0;
    let mut hits = 0usize;
    let mut unp_sq = 0.0;
    let mut pr_sq = 0.0;
    let mut pr_cnt = 0usize;
    let dim = pool[0].len() as f64;

    for _ in 0..samples {
        let a = rng.gen_range(0..n);
        let mut b = rng.gen_range(0..(n - 1));
        if b >= a {
            b += 1;
        }
        let sgn: f64 = if rng.gen_bool(0.5) { 1.0 } else { -1.0 };
        let cos = sgn * dot_i64_f64(&pool[a], &pool[b]) / (norms[a] * norms[b]);
        sum_cos2 += cos * cos;

        let diff_sq = norms[a] * norms[a] + norms[b] * norms[b] - 2.0 * cos * norms[a] * norms[b];
        unp_sq += diff_sq / dim;
        if cos >= tau_test {
            hits += 1;
            pr_sq += diff_sq / dim;
            pr_cnt += 1;
        }
    }

    let d_eff = (samples as f64) / sum_cos2.max(1e-12);
    let cap_rate = (hits as f64) / (samples as f64);
    let shrink = if pr_cnt > 0 && unp_sq > 0.0 {
        ((pr_sq / pr_cnt as f64) / (unp_sq / samples as f64)).sqrt()
    } else {
        1.0
    };
    (d_eff, cap_rate, shrink)
}

fn simulate_pruned_levels(
    base_pool: Vec<Vec<i64>>,
    mean_r0: f64,
    merge_cap: usize,
    tau_test: f64,
    tau_merge: f64,
    levels: usize,
    rng: &mut impl Rng,
) -> Vec<MergeLevelMetrics> {
    let mut cur = base_pool;
    let mut lvl_metrics = Vec::with_capacity(levels);
    for lvl in 1..=levels {
        let norms: Vec<f64> = cur.iter().map(|v| l2_norm(v)).collect();
        let mut next = Vec::with_capacity(merge_cap);
        let mut tries = 0usize;
        let max_tries = (merge_cap * 120).max(40_000);
        while next.len() < merge_cap && tries < max_tries && cur.len() >= 2 {
            tries += 1;
            let a = rng.gen_range(0..cur.len());
            let mut b = rng.gen_range(0..(cur.len() - 1));
            if b >= a {
                b += 1;
            }
            let sgn: i64 = if rng.gen_bool(0.5) { 1 } else { -1 };
            let cos = (sgn as f64) * dot_i64_f64(&cur[a], &cur[b]) / (norms[a] * norms[b]);
            if cos >= tau_merge {
                let d: Vec<i64> = cur[a]
                    .iter()
                    .zip(cur[b].iter())
                    .map(|(&x, &y)| x - sgn * y)
                    .collect();
                if l2_norm(&d) > 1e-6 {
                    next.push(d);
                }
            }
        }
        let mean_rl = next.iter().map(|v| l2_norm(v)).sum::<f64>() / (next.len().max(1) as f64);
        let (de, cap, _) = measure_angular_stats(&next, tau_test, 20_000, rng);
        lvl_metrics.push(MergeLevelMetrics {
            level: lvl,
            d_eff: de,
            cap_hit_rate: cap,
            mean_norm_ratio: mean_rl / mean_r0.max(1e-9),
        });
        cur = next;
    }
    lvl_metrics
}

fn compute_leverage_metrics(gso: &GsoState, beta_sub: usize) -> LeverageAuditMetrics {
    let m2 = gso.dim;
    let beta_sub = beta_sub.min(gso.n_vecs).max(1);
    let h_scores = gso.leverage_scores(beta_sub);
    let h_bar = (beta_sub as f64) / (m2 as f64);
    let (mean_lev, lev_std) = mean_std(&h_scores);
    let haar_std = (h_bar * (1.0 - h_bar) / (0.5 * (m2 as f64) + 1.0)).sqrt();

    let s_over_sig = 3.80_f64;
    let balanced_log2 = (m2 as f64) * erf_approx(s_over_sig / std::f64::consts::SQRT_2).log2();
    let exact_log2: f64 = h_scores
        .iter()
        .map(|&hj| {
            let ratio = (hj / h_bar).max(1e-9).sqrt();
            erf_approx(s_over_sig / (std::f64::consts::SQRT_2 * ratio))
                .max(1e-300)
                .log2()
        })
        .sum();
    let royen_penalty_bits = (balanced_log2 - exact_log2).max(0.0);

    LeverageAuditMetrics {
        beta_sub,
        mean_leverage: mean_lev,
        leverage_std: lev_std,
        haar_leverage_std: haar_std,
        royen_anisotropy_penalty_bits: royen_penalty_bits,
    }
}

/// Configuration for auditing an external Zone-2 sieve pool (`audit_sieve_pool`).
#[derive(Debug, Clone, Copy)]
pub struct PoolAuditParams {
    pub tau_test: f64,
    pub tau_merge: f64,
    pub levels: usize,
    pub merge_cap: usize,
    pub seed: u64,
}

impl Default for PoolAuditParams {
    fn default() -> Self {
        Self {
            tau_test: 0.25,
            tau_merge: 0.20,
            levels: 2,
            merge_cap: 200,
            seed: 42,
        }
    }
}

/// Audit an externally supplied sieve pool (`G6K`, `fpylll`, `flatter`, or `.fplll` vector list)
/// for base angular concentration `d_eff`, spherical-cap hit rates, multi-level norm growth,
/// and optional coordinatewise leverage scores when a reduced basis is also provided.
pub fn audit_sieve_pool(
    raw_pool: &[Vec<i64>],
    backend: &str,
    beta_ref: Option<usize>,
    reduced_basis: Option<&GsoState>,
    params: &PoolAuditParams,
) -> Result<PoolAuditReport, String> {
    let base_pool: Vec<Vec<i64>> = raw_pool
        .iter()
        .filter(|v| !v.is_empty() && l2_norm(v) > 1e-6)
        .cloned()
        .collect();
    if base_pool.len() < 2 {
        return Err(format!(
            "external sieve pool needs at least 2 nonzero vectors (got {})",
            base_pool.len()
        ));
    }
    let dim_m2 = base_pool[0].len();
    if base_pool.iter().any(|v| v.len() != dim_m2) {
        return Err("ragged vector dimensions in external sieve pool".into());
    }

    let pool_size = base_pool.len();
    let mean_r0 = base_pool.iter().map(|v| l2_norm(v)).sum::<f64>() / (pool_size as f64);
    let mut rng = ChaCha20Rng::seed_from_u64(params.seed);
    let (base_d_eff, base_cap, shrink) =
        measure_angular_stats(&base_pool, params.tau_test, 25_000, &mut rng);

    let beta_ref_eff = beta_ref
        .unwrap_or_else(|| (base_d_eff.round() as usize).clamp(2, dim_m2))
        .clamp(2, dim_m2);

    let lvl_metrics = simulate_pruned_levels(
        base_pool,
        mean_r0,
        params.merge_cap.max(16),
        params.tau_test,
        params.tau_merge,
        params.levels,
        &mut rng,
    );

    let leverage = reduced_basis.map(|gso| compute_leverage_metrics(gso, beta_ref_eff));

    Ok(PoolAuditReport {
        backend: backend.to_string(),
        dim_m2,
        pool_size,
        beta_ref: beta_ref_eff,
        mean_r0,
        tau_test: params.tau_test,
        tau_merge: params.tau_merge,
        base_d_eff,
        base_cap_hit_rate: base_cap,
        theory_cap_hit_rate: p_cap_exact(params.tau_test, beta_ref_eff),
        ambient_cap_hit_rate: p_cap_exact(params.tau_test, dim_m2),
        coord_shrinkage: shrink,
        levels: lvl_metrics,
        leverage,
    })
}

/// Audit a reduced basis's leading `V_{beta_sub}` subspace geometry, multi-level angular
/// pruning invariance, and exact coordinatewise leverage-score Royen penalty.
///
/// Works seamlessly on both in-process BKZ bases and imported `.fplll` bases (`G6K`/`flatter`).
pub fn audit_subspace_basis(
    gso: &GsoState,
    beta_sub: usize,
    pool_size: usize,
    tau_test: f64,
    tau_merge: f64,
    levels: usize,
    seed: u64,
) -> SubspaceAuditReport {
    let m2 = gso.dim;
    let beta_sub = beta_sub.min(gso.n_vecs);
    let mut rng = ChaCha20Rng::seed_from_u64(seed);

    let base_pool = gauss_sieve_sublattice(gso, 0, beta_sub, pool_size, pool_size * 2, &mut rng);
    let mean_r0 =
        base_pool.iter().map(|v| l2_norm(v)).sum::<f64>() / (base_pool.len().max(1) as f64);
    let (base_d_eff, base_cap, shrink) =
        measure_angular_stats(&base_pool, tau_test, 25_000, &mut rng);

    let lvl_metrics = simulate_pruned_levels(
        base_pool, mean_r0, pool_size, tau_test, tau_merge, levels, &mut rng,
    );
    let lev = compute_leverage_metrics(gso, beta_sub);

    SubspaceAuditReport {
        dim_m2: m2,
        beta_sub,
        tau_test,
        tau_merge,
        base_d_eff,
        base_cap_hit_rate: base_cap,
        theory_cap_hit_rate: p_cap_exact(tau_test, beta_sub),
        ambient_cap_hit_rate: p_cap_exact(tau_test, m2),
        coord_shrinkage: shrink,
        mean_leverage: lev.mean_leverage,
        leverage_std: lev.leverage_std,
        haar_leverage_std: lev.haar_leverage_std,
        royen_anisotropy_penalty_bits: lev.royen_anisotropy_penalty_bits,
        levels: lvl_metrics,
    }
}

/// Multi-seed end-to-end Passive Split-Sieve vs. Single-Vector and Unpruned baselines (Table 11).
pub fn run_e2e_audit(
    base_spec: &ProblemSpec,
    beta_bkz: usize,
    k1: usize,
    beta_sub: usize,
    seeds: usize,
) -> E2eAuditReport {
    struct SeedOut {
        uq: usize,
        pq: usize,
        sv_best: i64,
        unp_best: i64,
        unp_r2: f64,
        unp_roots: usize,
        unp_hits: usize,
        pr_best: i64,
        pr_r2: f64,
        pr_roots: usize,
        pr_hits: usize,
        royen: f64,
    }

    let s_target = base_spec.bound.bound_r();
    let q = base_spec.q;
    let m = base_spec.m();
    let m2 = m - k1;
    let g1 = (k1 * 2 / 5).max(1);
    let g2 = k1 - g1;

    let rows: Vec<SeedOut> = (0..seeds)
        .into_par_iter()
        .map(|s_idx| {
            let mut sp = base_spec.clone();
            sp.seed = base_spec.seed + s_idx as u64;
            let inst = SisInstance::generate(sp);
            let mut rng = ChaCha20Rng::seed_from_u64(0xE2E0_0000 + s_idx as u64);

            // Baseline A: Single-vector BKZ + GaussSieve
            let mut full_gso = GsoState::new(inst.qary_lattice_basis(None), None);
            let _ = bkz_reduce(
                &mut full_gso,
                &BkzParams {
                    max_blocksize: beta_bkz,
                    max_tours_per_beta: 4,
                    delta: 0.99,
                    time_budget_ms: 20_000,
                    target_s: None,
                    ..BkzParams::default()
                },
            );
            let uq = full_gso.q_plateau_len(q);
            let mut sv_best = q.value();
            for row in full_gso.basis.row_iter() {
                let mut v = row.to_vec();
                q.center_slice(&mut v);
                if q.is_nontrivial(&v) {
                    let (rep, _) = inst.verify(&msis_model::FullVec::new(v));
                    if rep.modular_ok {
                        sv_best = sv_best.min(rep.linf);
                    }
                }
            }
            let act_start = uq.min(m.saturating_sub(beta_sub));
            let act_end = (act_start + beta_sub).min(m);
            for mut v in gauss_sieve_sublattice(&full_gso, act_start, act_end, 1000, 1800, &mut rng)
            {
                q.center_slice(&mut v);
                if q.is_nontrivial(&v) {
                    let (rep, _) = inst.verify(&msis_model::FullVec::new(v));
                    if rep.modular_ok {
                        sv_best = sv_best.min(rep.linf);
                    }
                }
            }

            // Peeled Zone-2 basis
            let mut z2_gso = GsoState::new(inst.zone2_lattice_basis(k1), None);
            let _ = bkz_reduce(
                &mut z2_gso,
                &BkzParams {
                    max_blocksize: beta_bkz,
                    max_tours_per_beta: 4,
                    delta: 0.99,
                    time_budget_ms: 20_000,
                    target_s: None,
                    ..BkzParams::default()
                },
            );
            let pq = z2_gso.q_plateau_len(q);
            let l0 = build_base_entries(
                &inst,
                k1,
                gauss_sieve_sublattice(&z2_gso, 0, beta_sub, 1000, 1800, &mut rng),
            );
            let mean_r0 = l0.iter().map(|e| e.norm2).sum::<f64>() / (l0.len().max(1) as f64);

            // Baseline B: Unpruned Split-Sieve
            let unp_l1 = passive_merge_level(
                &inst,
                k1,
                &l0,
                &MergeLevelParams {
                    g_prev: 0,
                    g_new: g1,
                    b_cnt: 2,
                    w_ell: s_target,
                    tau_ell: 0.0,
                    shifts: 12,
                    target_out: 1200,
                },
                &mut rng,
            );
            let unp_l2 = passive_merge_level(
                &inst,
                k1,
                &unp_l1,
                &MergeLevelParams {
                    g_prev: g1,
                    g_new: g2,
                    b_cnt: 2,
                    w_ell: s_target,
                    tau_ell: 0.0,
                    shifts: 24,
                    target_out: 300,
                },
                &mut rng,
            );
            let mut unp_best = q.value();
            let mut unp_hits = 0usize;
            for e in &unp_l2 {
                let x = inst.lift_zone2(&e.v_z2, &e.u_z1);
                if q.is_nontrivial(x.as_slice()) {
                    let (rep, _) = inst.verify(&x);
                    if rep.modular_ok {
                        let li = linf_norm(x.as_slice());
                        unp_best = unp_best.min(li);
                        if li <= s_target {
                            unp_hits += 1;
                        }
                    }
                }
            }
            let unp_r2 = if unp_l2.is_empty() {
                0.0
            } else {
                unp_l2.iter().map(|e| e.norm2).sum::<f64>() / (unp_l2.len() as f64)
            };

            // Attack C: Subspace-pruned Passive Split-Sieve (Alg. 2)
            let pr_l1 = passive_merge_level(
                &inst,
                k1,
                &l0,
                &MergeLevelParams {
                    g_prev: 0,
                    g_new: g1,
                    b_cnt: 2,
                    w_ell: s_target,
                    tau_ell: 0.25,
                    shifts: 24,
                    target_out: 1200,
                },
                &mut rng,
            );
            let pr_l2 = passive_merge_level(
                &inst,
                k1,
                &pr_l1,
                &MergeLevelParams {
                    g_prev: g1,
                    g_new: g2,
                    b_cnt: 2,
                    w_ell: s_target,
                    tau_ell: 0.25,
                    shifts: 60,
                    target_out: 300,
                },
                &mut rng,
            );
            let mut pr_best = q.value();
            let mut pr_hits = 0usize;
            for e in &pr_l2 {
                let x = inst.lift_zone2(&e.v_z2, &e.u_z1);
                if q.is_nontrivial(x.as_slice()) {
                    let (rep, _) = inst.verify(&x);
                    if rep.modular_ok {
                        let li = linf_norm(x.as_slice());
                        pr_best = pr_best.min(li);
                        if li <= s_target {
                            pr_hits += 1;
                        }
                    }
                }
            }
            let pr_r2 = if pr_l2.is_empty() {
                0.0
            } else {
                pr_l2.iter().map(|e| e.norm2).sum::<f64>() / (pr_l2.len() as f64)
            };
            let sig_pr = pr_r2 / (m2 as f64).sqrt();
            let royen = if sig_pr > 0.0 {
                erf_approx((s_target as f64) / (std::f64::consts::SQRT_2 * sig_pr)).powi(m2 as i32)
            } else {
                0.0
            };

            SeedOut {
                uq,
                pq,
                sv_best,
                unp_best,
                unp_r2: unp_r2 / mean_r0,
                unp_roots: unp_l2.len(),
                unp_hits,
                pr_best,
                pr_r2: pr_r2 / mean_r0,
                pr_roots: pr_l2.len(),
                pr_hits,
                royen,
            }
        })
        .collect();

    let (uq_m, uq_s) = mean_std(&rows.iter().map(|r| r.uq as f64).collect::<Vec<_>>());
    let (pq_m, _) = mean_std(&rows.iter().map(|r| r.pq as f64).collect::<Vec<_>>());
    let (sv_m, sv_s) = mean_std(&rows.iter().map(|r| r.sv_best as f64).collect::<Vec<_>>());
    let (unp_m, unp_s) = mean_std(&rows.iter().map(|r| r.unp_best as f64).collect::<Vec<_>>());
    let (ur2_m, ur2_s) = mean_std(&rows.iter().map(|r| r.unp_r2).collect::<Vec<_>>());
    let (pr_m, pr_s) = mean_std(&rows.iter().map(|r| r.pr_best as f64).collect::<Vec<_>>());
    let (pr2_m, pr2_s) = mean_std(&rows.iter().map(|r| r.pr_r2).collect::<Vec<_>>());
    let (roy_m, _) = mean_std(&rows.iter().map(|r| r.royen).collect::<Vec<_>>());

    let pr_root_total: usize = rows.iter().map(|r| r.pr_roots).sum();
    let roy_rw = if pr_root_total > 0 {
        rows.iter()
            .map(|r| r.royen * (r.pr_roots as f64))
            .sum::<f64>()
            / (pr_root_total as f64)
    } else {
        0.0
    };

    E2eAuditReport {
        target_id: base_spec.id.clone(),
        seeds,
        beta_bkz,
        k1,
        beta_sub,
        s_target,
        unpeeled_qplat_mean: uq_m,
        unpeeled_qplat_std: uq_s,
        peeled_qplat_mean: pq_m,
        sv_solved: rows.iter().filter(|r| r.sv_best <= s_target).count(),
        sv_best_linf_mean: sv_m,
        sv_best_linf_std: sv_s,
        unp_solved: rows.iter().filter(|r| r.unp_best <= s_target).count(),
        unp_best_linf_mean: unp_m,
        unp_best_linf_std: unp_s,
        unp_r2_ratio_mean: ur2_m,
        unp_r2_ratio_std: ur2_s,
        unp_root_hits: rows.iter().map(|r| r.unp_hits).sum(),
        unp_root_total: rows.iter().map(|r| r.unp_roots).sum(),
        passive_solved: rows.iter().filter(|r| r.pr_best <= s_target).count(),
        passive_best_linf_mean: pr_m,
        passive_best_linf_std: pr_s,
        passive_r2_ratio_mean: pr2_m,
        passive_r2_ratio_std: pr2_s,
        passive_root_hits: rows.iter().map(|r| r.pr_hits).sum(),
        passive_root_total: pr_root_total,
        royen_proxy_seed_mean: roy_m,
        royen_proxy_root_weighted: roy_rw,
    }
}
