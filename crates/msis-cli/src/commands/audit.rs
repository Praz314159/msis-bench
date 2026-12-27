use std::path::PathBuf;

use msis_lattice::{
    audit_sieve_pool, audit_subspace_basis, audit_zshape, run_e2e_audit, BasisSource, BkzParams,
    GsoState, PoolAuditParams,
};
use msis_model::{read_fplll_file, read_sieve_pool_file, Matrix, SisInstance};

use super::{die, resolve_single_spec, write_json_if_requested};
use crate::AuditCommand;

pub fn run_audit(kind: AuditCommand) {
    match kind {
        AuditCommand::Zshape {
            id,
            spec,
            beta,
            budget_ms,
            fplll,
            out,
        } => run_zshape(id, spec, beta, budget_ms, fplll, out),
        AuditCommand::Subspace {
            id,
            spec,
            fplll,
            peel_k1,
            beta,
            beta_sub,
            pool,
            levels,
            seed,
            out,
        } => run_subspace(SubspaceArgs {
            id,
            spec,
            fplll,
            peel_k1,
            beta,
            beta_sub,
            pool,
            levels,
            seed,
            out,
        }),
        AuditCommand::E2e {
            id,
            spec,
            beta,
            k1,
            beta_sub,
            seeds,
            out,
        } => run_e2e(id, spec, beta, k1, beta_sub, seeds, out),
        AuditCommand::Pool {
            pool,
            beta_ref,
            tau_test,
            tau_merge,
            levels,
            merge_cap,
            seed,
            out,
        } => run_pool(PoolArgs {
            pool,
            beta_ref,
            tau_test,
            tau_merge,
            levels,
            merge_cap,
            seed,
            out,
        }),
    }
}

struct SubspaceArgs {
    id: String,
    spec: Option<PathBuf>,
    fplll: Option<PathBuf>,
    peel_k1: usize,
    beta: usize,
    beta_sub: usize,
    pool: usize,
    levels: usize,
    seed: u64,
    out: Option<PathBuf>,
}

struct PoolArgs {
    pool: PathBuf,
    beta_ref: Option<usize>,
    tau_test: f64,
    tau_merge: f64,
    levels: usize,
    merge_cap: usize,
    seed: u64,
    out: Option<PathBuf>,
}

fn run_zshape(
    id: String,
    spec: Option<PathBuf>,
    beta: usize,
    budget_ms: u64,
    fplll: Option<PathBuf>,
    out: Option<PathBuf>,
) {
    let sp = resolve_single_spec(Some(&id), spec.as_deref());
    let inst = SisInstance::generate(sp);
    let source = match fplll {
        Some(path) => BasisSource::ExternalFplll(path),
        None => BasisSource::BkzReduce(BkzParams {
            max_blocksize: beta,
            time_budget_ms: budget_ms,
            ..BkzParams::default()
        }),
    };
    let rep = audit_zshape(&inst, &source, beta).unwrap_or_else(|e| die(&e));
    println!(
        "Z-shape audit on {} (beta_reached={}, {} ms):",
        rep.target_id, rep.beta_reached, rep.wall_ms
    );
    println!(
        "  q-plateau: empirical={} vs GSA={}  |  1-plateau: empirical={} vs GSA={}",
        rep.empirical_q_plateau,
        rep.predicted_q_plateau,
        rep.empirical_one_plateau,
        rep.predicted_one_plateau
    );
    println!(
        "  slope: empirical={:.4} vs GSA={:.4}  |  RMSE(log2 ||b_i*||)={:.4}",
        rep.empirical_slope_log2, rep.predicted_slope_log2, rep.rmse_log2_bstar
    );
    println!(
        "  Zone-2 coords: sigma={:.2} (pred {:.2}), kurtosis={:.2}, in-box={:.4}",
        rep.empirical_sigma, rep.predicted_sigma, rep.empirical_kurtosis, rep.empirical_in_box_frac
    );
    write_json_if_requested(out.as_deref(), &rep);
}

fn run_subspace(args: SubspaceArgs) {
    let gso = if let Some(path) = args.fplll {
        let mat = read_fplll_file(&path).unwrap_or_else(|e| die(&e));
        println!(
            "Auditing imported FPLLL basis {} ({}x{})",
            path.display(),
            mat.rows(),
            mat.cols()
        );
        GsoState::new(mat, None)
    } else {
        let sp = resolve_single_spec(Some(&args.id), args.spec.as_deref());
        let inst = SisInstance::generate(sp);
        let src = BasisSource::BkzReduce(BkzParams {
            max_blocksize: args.beta,
            max_tours_per_beta: 4,
            time_budget_ms: 15_000,
            ..BkzParams::default()
        });
        let (gso, _) = src
            .materialize(&inst, Some(args.peel_k1))
            .unwrap_or_else(|e| die(&e));
        gso
    };
    let rep = audit_subspace_basis(
        &gso,
        args.beta_sub,
        args.pool,
        0.25,
        0.20,
        args.levels,
        args.seed,
    );
    println!(
        "Subspace audit (m2={}, beta_sub={}):",
        rep.dim_m2, rep.beta_sub
    );
    println!(
        "  Base GaussSieve: d_eff={:.2}, cap(0.25)={:.4} (theory {:.4}, ambient {:.5}), shrink={:.4}",
        rep.base_d_eff,
        rep.base_cap_hit_rate,
        rep.theory_cap_hit_rate,
        rep.ambient_cap_hit_rate,
        rep.coord_shrinkage
    );
    println!(
        "  Leverage scores: mean={:.4}, std={:.4} (Haar={:.4}, {:.2}x), full-Royen penalty={:+.3} bits",
        rep.mean_leverage,
        rep.leverage_std,
        rep.haar_leverage_std,
        rep.leverage_std / rep.haar_leverage_std.max(1e-9),
        rep.royen_anisotropy_penalty_bits
    );
    for lv in &rep.levels {
        println!(
            "  Level {}: d_eff={:.2}, cap(0.25)={:.4}, mean R_{}/R_0={:.3}",
            lv.level, lv.d_eff, lv.cap_hit_rate, lv.level, lv.mean_norm_ratio
        );
    }
    write_json_if_requested(args.out.as_deref(), &rep);
}

fn run_e2e(
    id: String,
    spec: Option<PathBuf>,
    beta: usize,
    k1: usize,
    beta_sub: usize,
    seeds: usize,
    out: Option<PathBuf>,
) {
    let sp = resolve_single_spec(Some(&id), spec.as_deref());
    let rep = run_e2e_audit(&sp, beta, k1, beta_sub, seeds);
    println!(
        "End-to-end Passive Split-Sieve audit on {} (BKZ-{}, k1={}, beta_sub={}, {} seeds):",
        rep.target_id, rep.beta_bkz, rep.k1, rep.beta_sub, rep.seeds
    );
    println!(
        "  Unpeeled q-plateau: {:.1} +/- {:.1}  |  Peeled Zone-2 q-plateau: {:.1}",
        rep.unpeeled_qplat_mean, rep.unpeeled_qplat_std, rep.peeled_qplat_mean
    );
    println!(
        "  1. Single-vector BKZ + GaussSieve: solved={}/{}, best ||x||_inf={:.1} +/- {:.1}",
        rep.sv_solved, rep.seeds, rep.sv_best_linf_mean, rep.sv_best_linf_std
    );
    println!(
        "  2. Unpruned Split-Sieve (tau=0):   solved={}/{}, best ||x||_inf={:.1} +/- {:.1}, R2/R0={:.3}+/-{:.3}, hits={}/{}",
        rep.unp_solved,
        rep.seeds,
        rep.unp_best_linf_mean,
        rep.unp_best_linf_std,
        rep.unp_r2_ratio_mean,
        rep.unp_r2_ratio_std,
        rep.unp_root_hits,
        rep.unp_root_total
    );
    println!(
        "  3. Passive Split-Sieve (tau=0.25): solved={}/{}, best ||x||_inf={:.1} +/- {:.1}, R2/R0={:.3}+/-{:.3}, hits={}/{} ({:.4} vs Royen {:.4} seed / {:.4} weighted)",
        rep.passive_solved,
        rep.seeds,
        rep.passive_best_linf_mean,
        rep.passive_best_linf_std,
        rep.passive_r2_ratio_mean,
        rep.passive_r2_ratio_std,
        rep.passive_root_hits,
        rep.passive_root_total,
        rep.passive_root_hits as f64 / rep.passive_root_total.max(1) as f64,
        rep.royen_proxy_seed_mean,
        rep.royen_proxy_root_weighted
    );
    write_json_if_requested(out.as_deref(), &rep);
}

fn run_pool(args: PoolArgs) {
    let ext = read_sieve_pool_file(&args.pool).unwrap_or_else(|e| die(&e));
    let basis_gso = ext
        .reduced_basis
        .as_ref()
        .map(|rows| GsoState::new(Matrix::from_rows(rows), None));
    let b_ref = args.beta_ref.or(ext.beta_sub);
    let rep = audit_sieve_pool(
        &ext.vectors,
        &ext.backend,
        b_ref,
        basis_gso.as_ref(),
        &PoolAuditParams {
            tau_test: args.tau_test,
            tau_merge: args.tau_merge,
            levels: args.levels,
            merge_cap: args.merge_cap,
            seed: args.seed,
        },
    )
    .unwrap_or_else(|e| die(&e));

    println!(
        "External sieve-pool audit ({}, {} vectors, dim m2={}, beta_ref={}):",
        rep.backend, rep.pool_size, rep.dim_m2, rep.beta_ref
    );
    println!(
        "  Base pool: mean ||v||_2={:.2}, d_eff={:.2}, cap({:.2})={:.4} (theory {:.4}, ambient {:.5}), shrink={:.4}",
        rep.mean_r0,
        rep.base_d_eff,
        rep.tau_test,
        rep.base_cap_hit_rate,
        rep.theory_cap_hit_rate,
        rep.ambient_cap_hit_rate,
        rep.coord_shrinkage
    );
    if let Some(ref lev) = rep.leverage {
        println!(
            "  Leverage scores (beta_sub={}): mean={:.4}, std={:.4} (Haar={:.4}, {:.2}x), full-Royen penalty={:+.3} bits",
            lev.beta_sub,
            lev.mean_leverage,
            lev.leverage_std,
            lev.haar_leverage_std,
            lev.leverage_std / lev.haar_leverage_std.max(1e-9),
            lev.royen_anisotropy_penalty_bits
        );
    }
    for lv in &rep.levels {
        println!(
            "  Level {}: d_eff={:.2}, cap({:.2})={:.4}, mean R_{}/R_0={:.3}",
            lv.level, lv.d_eff, rep.tau_test, lv.cap_hit_rate, lv.level, lv.mean_norm_ratio
        );
    }
    write_json_if_requested(args.out.as_deref(), &rep);
}
