use std::fs;
use std::path::{Path, PathBuf};

use msis_lattice::{PassiveSplitSieveConfig, PassiveSplitSieveSolver, SolverConfig};
use msis_model::{
    export_fplll_basis, export_fplll_zone2_basis, export_json, read_sieve_pool_file, Certificate,
    SisInstance,
};

use super::{build_solver, die, load_specs, resolve_single_spec, write_json_if_requested};

pub struct ExportArgs {
    pub id: Option<String>,
    pub spec: Option<PathBuf>,
    pub seed: Option<u64>,
    pub format: String,
    pub peel_k1: Option<usize>,
    pub with_basis: bool,
    pub out: Option<PathBuf>,
}

pub struct SweepArgs {
    pub preset: String,
    pub spec: Option<PathBuf>,
    pub filter: Option<String>,
    pub solvers: String,
    pub max_n: usize,
    pub seeds: usize,
    pub beta: usize,
    pub budget_ms: u64,
    pub out: Option<PathBuf>,
}

pub struct SolvePoolArgs {
    pub pool: PathBuf,
    pub id: Option<String>,
    pub spec: Option<PathBuf>,
    pub k1: Option<usize>,
    pub tau1: f64,
    pub tau2: f64,
    pub shifts1: usize,
    pub shifts2: usize,
    pub cap1: usize,
    pub cap2: usize,
    pub seed: u64,
    pub out: Option<PathBuf>,
}

pub fn run_export(args: ExportArgs) {
    let mut sp = resolve_single_spec(args.id.as_deref(), args.spec.as_deref());
    if let Some(s) = args.seed {
        sp.seed = s;
    }
    if let Some(k1) = args.peel_k1 {
        if k1 >= sp.n() {
            die(&format!("--peel-k1 ({k1}) must be < n ({})", sp.n()));
        }
        if k1 > 0 && !sp.systematic {
            die("--peel-k1 requires a systematic parity-check instance");
        }
    }
    let inst = SisInstance::generate(sp);
    let content = match args.format.as_str() {
        "json" => export_json(&inst, args.with_basis, args.peel_k1),
        "fplll" | "fpylll" => match args.peel_k1 {
            Some(k1) if k1 > 0 => export_fplll_zone2_basis(&inst, k1),
            _ => export_fplll_basis(&inst, None),
        },
        other => die(&format!("unknown format '{other}'; expected fplll or json")),
    };
    if let Some(path) = args.out {
        if let Some(parent) = path.parent() {
            if !parent.as_os_str().is_empty() {
                let _ = fs::create_dir_all(parent);
            }
        }
        fs::write(&path, content)
            .unwrap_or_else(|e| die(&format!("failed to write {}: {e}", path.display())));
        println!(
            "Exported {} ({}) to {}",
            inst.spec().id,
            args.format,
            path.display()
        );
    } else {
        print!("{content}");
    }
}

pub fn run_sweep(args: SweepArgs) {
    let specs: Vec<_> = load_specs(&args.preset, args.spec.as_deref(), args.filter.as_deref())
        .into_iter()
        .filter(|s| s.n() <= args.max_n)
        .collect();
    if specs.is_empty() {
        die("no targets matched sweep filter / max_n");
    }
    let solver_objs: Vec<_> = args
        .solvers
        .split(',')
        .map(|name| build_solver(name).unwrap_or_else(|| die(&format!("unknown solver '{name}'"))))
        .collect();

    let seeds = args.seeds.max(1);
    let mut certs = Vec::new();
    println!(
        "{:<26} {:<20} {:>6} {:>9} {:>8} {:>7}  NOTES",
        "TARGET", "SOLVER", "OK", "linf", "linf/s", "ms"
    );
    println!("{}", "-".repeat(104));

    for base_sp in specs {
        for solver in &solver_objs {
            for s_off in 0..seeds {
                let mut sp = base_sp.clone();
                sp.seed = base_sp.seed + s_off as u64;
                let inst = SisInstance::generate(sp.clone());
                let outcome = solver.solve(
                    &inst,
                    &SolverConfig {
                        time_budget_ms: args.budget_ms,
                        max_blocksize: args.beta,
                        seed: 42 + s_off as u64,
                        sub_m: None,
                    },
                );
                let sol_vec = outcome
                    .verified
                    .as_ref()
                    .map(|v| v.vector().clone())
                    .or_else(|| outcome.best_vector.clone());
                let ver = sol_vec.as_ref().map(|v| inst.verify(v).0);
                let ok = outcome.verified.is_some();
                let ratio = if outcome.best_linf == i64::MAX {
                    f64::INFINITY
                } else {
                    outcome.best_linf as f64 / (sp.bound.bound_r() as f64)
                };
                println!(
                    "{:<26} {:<20} {:>6} {:>9} {:>8.3} {:>7}  {}",
                    sp.id,
                    solver.name(),
                    if ok { "PASS" } else { "fail" },
                    outcome.best_linf,
                    ratio,
                    outcome.stats.wall_ms,
                    outcome.stats.notes
                );
                certs.push(Certificate {
                    spec: sp,
                    solver: solver.name().into(),
                    solution: sol_vec,
                    verification: ver,
                    wall_ms: outcome.stats.wall_ms,
                    svp_calls: outcome.stats.svp_calls,
                    max_blocksize_used: outcome.stats.max_blocksize_used,
                    notes: outcome.stats.notes,
                });
            }
        }
    }
    write_json_if_requested(args.out.as_deref(), &certs);
}

pub fn run_solve_pool(args: SolvePoolArgs) {
    let ext = read_sieve_pool_file(&args.pool).unwrap_or_else(|e| die(&e));
    let sp = if args.id.is_some() || args.spec.is_some() {
        resolve_single_spec(args.id.as_deref(), args.spec.as_deref())
    } else {
        ext.spec
            .clone()
            .unwrap_or_else(|| die("pool file has no embedded `spec`; pass `--id` or `--spec`"))
    };
    let k1_eff = args.k1.unwrap_or(ext.k1);
    let inst = SisInstance::generate(sp.clone());
    let solver = PassiveSplitSieveSolver::with_config(PassiveSplitSieveConfig {
        k1_override: Some(k1_eff),
        tau: (args.tau1, args.tau2),
        shifts: (args.shifts1, args.shifts2),
        list_caps: (args.cap1, args.cap2),
        ..PassiveSplitSieveConfig::default()
    });
    let outcome = solver
        .solve_from_pool(&inst, k1_eff, ext.vectors, args.seed, &ext.backend)
        .unwrap_or_else(|e| die(&e));

    let sol_vec = outcome
        .verified
        .as_ref()
        .map(|v| v.vector().clone())
        .or_else(|| outcome.best_vector.clone());
    let ver = sol_vec.as_ref().map(|v| inst.verify(v).0);
    let ok = outcome.verified.is_some();
    let ratio = if outcome.best_linf == i64::MAX {
        f64::INFINITY
    } else {
        outcome.best_linf as f64 / (sp.bound.bound_r() as f64)
    };
    println!(
        "{:<26} {:<26} {:>6} {:>9} {:>8.3} {:>7} ms  {}",
        sp.id,
        outcome.solver,
        if ok { "PASS" } else { "fail" },
        outcome.best_linf,
        ratio,
        outcome.stats.wall_ms,
        outcome.stats.notes
    );
    let certs = vec![Certificate {
        spec: sp,
        solver: outcome.solver,
        solution: sol_vec,
        verification: ver,
        wall_ms: outcome.stats.wall_ms,
        svp_calls: outcome.stats.svp_calls,
        max_blocksize_used: ext.beta_sub.unwrap_or(0),
        notes: outcome.stats.notes,
    }];
    write_json_if_requested(args.out.as_deref(), &certs);
}

pub fn run_verify(path: &Path) {
    let text = fs::read_to_string(path)
        .unwrap_or_else(|e| die(&format!("failed to read {}: {e}", path.display())));
    let certs: Vec<Certificate> =
        serde_json::from_str(&text).unwrap_or_else(|e| die(&format!("JSON error: {e}")));
    let mut valid = 0usize;
    let mut modular_ok = 0usize;
    for c in &certs {
        let inst = SisInstance::generate(c.spec.clone());
        if let Some(ref vec) = c.solution {
            let (rep, sol) = inst.verify(vec);
            if rep.modular_ok {
                modular_ok += 1;
            }
            if sol.is_some() {
                valid += 1;
            }
        }
    }
    println!(
        "Verified {} certificates: {valid} full solutions, {modular_ok} valid kernel vectors.",
        certs.len()
    );
}
