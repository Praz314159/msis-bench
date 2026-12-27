mod standings;

use std::fs;
use std::path::{Path, PathBuf};

use clap::{Parser, Subcommand};
use msis_estimate::{
    analyze_qbarrier, CostMetric, DilithiumRandomizedModel, EstimatorRegistry,
    LatticeEstimatorModel, SplitSieveEstimator, SplitSieveOperatingPoint,
};
use msis_lattice::{
    audit_sieve_pool, audit_subspace_basis, audit_zshape, run_e2e_audit, BasisSource, BkzParams,
    CoprimeCodeConfig, CoprimeCodeSolver, GsoState, IrlsBkzSolver, PassiveSplitSieveConfig,
    PassiveSplitSieveSolver, PlainBkzSolver, PoolAuditParams, SisSolver, SolverConfig,
    SphericalSplitSieveSolver,
};
use msis_model::{
    all_presets, export_fplll_basis, export_fplll_zone2_basis, export_json, load_preset,
    read_fplll_file, read_sieve_pool_file, Certificate, D4fModel, Matrix, ProblemSpec, RamBudget,
    SieveSlack, SisInstance, SpecBundle,
};
use serde::Serialize;

#[derive(Parser)]
#[command(
    name = "msis-bench",
    version,
    about = "Standalone Rust estimator, empirical assumption auditor, and solver suite for MSIS_infty & SIS_infty"
)]
struct Cli {
    #[command(subcommand)]
    cmd: Command,
}

#[derive(Subcommand)]
enum Command {
    /// List built-in TOML presets or targets in a `.toml` file / `schemes/` directory.
    List {
        /// Preset name (`fips204`, `threshold-mldsa`, `qbarrier-hard`, `mldsa-scaled`, or `all`).
        #[arg(long, default_value = "all")]
        preset: String,
        /// Optional path to a custom `.toml` spec file or directory of `.toml` specs (overrides `--preset`).
        #[arg(long)]
        spec: Option<PathBuf>,
        /// Optional substring filter on target ID.
        #[arg(long)]
        filter: Option<String>,
    },

    /// Compute q-barrier geometry diagnostics (rho_2, rho_4, beta_q, beta_sph, solution density).
    Qbarrier {
        #[arg(long, default_value = "fips204")]
        preset: String,
        /// Optional path to a custom `.toml` spec file or directory of `.toml` specs (overrides `--preset`).
        #[arg(long)]
        spec: Option<PathBuf>,
        /// Optional substring filter on target ID.
        #[arg(long)]
        filter: Option<String>,
        /// Optional JSON output path.
        #[arg(long)]
        out: Option<PathBuf>,
    },

    /// Run side-by-side Core-SVP estimators with detailed operating points (Lattice Estimator, Dilithium Randomized, Split-Sieve + D4f).
    Estimate {
        #[arg(long, default_value = "fips204")]
        preset: String,
        /// Optional path to a custom `.toml` spec file or directory of `.toml` specs (overrides `--preset`).
        #[arg(long)]
        spec: Option<PathBuf>,
        /// Optional substring filter on target ID (e.g. `mldsa-87-suf`).
        #[arg(long)]
        filter: Option<String>,
        /// Dimensions-for-free model: `none`, `cons` (ZZQ26 Stage-1), or `std` (Ducas18).
        #[arg(long, default_value = "none")]
        d4f: String,
        /// Sieve-sphere slack: `1.0` (nominal Dilithium), `physical` (sqrt(4/3)), or positive float.
        #[arg(long, default_value = "1.0")]
        slack: String,
        /// Core-SVP cost metric: `classical` (0.292), `quantum` (0.265), `quantum-cl21` (0.257), or positive slope.
        #[arg(long, default_value = "classical")]
        metric: String,
        /// Evaluate exact asymmetric `(s_z, s_r)` bounds with diagonal rescaling instead of unified `zeta = max(s_z, s_r)`.
        #[arg(long, default_value_t = false)]
        asymmetric: bool,
        /// Optional JSON output path with full operating-point breakdowns.
        #[arg(long)]
        out: Option<PathBuf>,
    },

    /// Compare all registered estimators side by side (`table`, `markdown`, or `json`) across a preset, file, or `schemes/` directory.
    Compare {
        #[arg(long, default_value = "fips204")]
        preset: String,
        /// Optional path to a custom `.toml` spec file or directory of `.toml` specs (overrides `--preset`).
        #[arg(long)]
        spec: Option<PathBuf>,
        /// Optional substring filter on target ID.
        #[arg(long)]
        filter: Option<String>,
        /// Optional comma-separated subset of estimator IDs (`le-zgsa,dilithium-rand,code-l1,split-strict-passive,split-strict-bdgl,split-expanded,split-spherical-strict,split-spherical-expanded,code-split-strict,code-split-expanded`).
        #[arg(long)]
        models: Option<String>,
        /// Dimensions-for-free model: `none`, `cons`, or `std`.
        #[arg(long, default_value = "none")]
        d4f: String,
        /// Sieve-sphere slack: `1.0`, `physical`, or positive float.
        #[arg(long, default_value = "1.0")]
        slack: String,
        /// Core-SVP cost metric: `classical`, `quantum`, `quantum-cl21`, or positive slope.
        #[arg(long, default_value = "classical")]
        metric: String,
        /// Evaluate exact asymmetric `(s_z, s_r)` bounds with diagonal rescaling.
        #[arg(long, default_value_t = false)]
        asymmetric: bool,
        /// Output format: `table`, `markdown`, or `json`.
        #[arg(long, default_value = "table")]
        format: String,
        /// Optional JSON output path.
        #[arg(long)]
        out: Option<PathBuf>,
    },

    /// Run empirical assumption audits on real BKZ-reduced or externally imported `.fplll` bases.
    Audit {
        #[command(subcommand)]
        kind: AuditCommand,
    },

    /// Export a challenge instance (full `Lambda_q^perp(H)` or peeled Zone-2 `Lambda_2`) to FPLLL or JSON.
    Export {
        /// Built-in target ID (see `msis-bench list`).
        #[arg(long)]
        id: Option<String>,
        /// Optional path to a custom TOML spec file.
        #[arg(long)]
        spec: Option<PathBuf>,
        /// Optional seed override.
        #[arg(long)]
        seed: Option<u64>,
        /// Output format: `fplll` or `json`.
        #[arg(long, default_value = "fplll")]
        format: String,
        /// Peel `k1` Zone-1 rows to export the `(m - k1) x (m - k1)` Zone-2 sublattice `Lambda_2` (plus `A_1` in JSON).
        #[arg(long)]
        peel_k1: Option<usize>,
        /// Include full basis matrix inside JSON output.
        #[arg(long, default_value_t = false)]
        with_basis: bool,
        /// Destination file path (prints to stdout if omitted).
        #[arg(long)]
        out: Option<PathBuf>,
    },

    /// Run multi-seed head-to-head solver benchmarks and emit verifiable JSON certificates.
    Sweep {
        #[arg(long, default_value = "qbarrier-hard")]
        preset: String,
        #[arg(long)]
        spec: Option<PathBuf>,
        #[arg(long)]
        filter: Option<String>,
        /// Comma-separated solvers: `bkz-l2`, `bkz-sieve`, `irls-bkz`, `passive-split-sieve`, `spherical-split-sieve`, `coprime-code`, `coprime-code-split`.
        #[arg(long, default_value = "bkz-l2,passive-split-sieve")]
        solvers: String,
        #[arg(long, default_value_t = 96)]
        max_n: usize,
        #[arg(long, default_value_t = 1)]
        seeds: usize,
        #[arg(long, default_value_t = 14)]
        beta: usize,
        #[arg(long, default_value_t = 4000)]
        budget_ms: u64,
        #[arg(long)]
        out: Option<PathBuf>,
    },

    /// Run Passive Split-Sieve (Algorithm 2) directly on an externally generated Zone-2 sieve pool
    /// (JSON `ExternalSievePool` or `.fplll` vector list from `G6K` / `fpylll` / `flatter`) and emit a verifiable certificate.
    SolvePool {
        /// Path to external sieve pool (JSON `ExternalSievePool` or `.fplll` matrix).
        #[arg(long)]
        pool: PathBuf,
        /// Optional target ID (overrides embedded `spec` in JSON pool; required for raw `.fplll` pools).
        #[arg(long)]
        id: Option<String>,
        /// Optional TOML spec file or directory.
        #[arg(long)]
        spec: Option<PathBuf>,
        /// Optional Zone-1 peeled row count `k1` (defaults to `pool.k1`).
        #[arg(long)]
        k1: Option<usize>,
        /// Level-1 angular pruning threshold `tau_1`.
        #[arg(long, default_value_t = 0.25)]
        tau1: f64,
        /// Level-2 angular pruning threshold `tau_2`.
        #[arg(long, default_value_t = 0.25)]
        tau2: f64,
        /// Level-1 randomized bucket shifts.
        #[arg(long, default_value_t = 24)]
        shifts1: usize,
        /// Level-2 randomized bucket shifts.
        #[arg(long, default_value_t = 60)]
        shifts2: usize,
        /// Level-1 output list cap `|L_1|`.
        #[arg(long, default_value_t = 1200)]
        cap1: usize,
        /// Level-2 output list cap `|L_2|`.
        #[arg(long, default_value_t = 300)]
        cap2: usize,
        /// Deterministic RNG seed for randomized shifts.
        #[arg(long, default_value_t = 42)]
        seed: u64,
        /// Optional output path for verifiable `[Certificate]` JSON (checked with `msis-bench verify`).
        #[arg(long)]
        out: Option<PathBuf>,
    },

    /// Independently regenerate instances and verify a JSON certificate file produced by `sweep` or `solve-pool`.
    Verify { path: PathBuf },

    /// Generate or verify canonical `STANDINGS.md` and `site/data/standings.json` across `schemes/`.
    Standings {
        /// Path to a `.toml` spec file or `schemes/` directory (defaults to `schemes/`).
        #[arg(long, default_value = "schemes")]
        spec: PathBuf,
        /// Optional substring filter on target ID.
        #[arg(long)]
        filter: Option<String>,
        /// Optional path to an existing `standings.json` whose unchanged `(regime, target, model)` cells are reused.
        #[arg(long)]
        merge_from: Option<PathBuf>,
        /// Optional comma-separated model IDs to force-recompute when `--merge-from` is supplied.
        #[arg(long)]
        recompute_models: Option<String>,
        /// Optional path to write Markdown standings (e.g. `STANDINGS.md`).
        #[arg(long)]
        write_md: Option<PathBuf>,
        /// Optional path to verify that an existing Markdown standings file is up to date.
        #[arg(long)]
        check_md: Option<PathBuf>,
        /// Optional path to write structured JSON for the static web dashboard (e.g. `site/data/standings.json`).
        #[arg(long)]
        write_json: Option<PathBuf>,
    },

    /// Manage and verify the open MSIS_infty scaled challenge ladder & leaderboard.
    Challenge {
        #[command(subcommand)]
        kind: ChallengeCommand,
    },
}

#[derive(Subcommand)]
enum ChallengeCommand {
    /// Verify every submission JSON in `--submissions` against the canonical `--ladder` in exact 128-bit arithmetic.
    Verify {
        #[arg(long, default_value = "challenges/ladder.toml")]
        ladder: PathBuf,
        #[arg(long, default_value = "challenges/submissions")]
        submissions: PathBuf,
        /// Optional path to write `challenges/LEADERBOARD.md`.
        #[arg(long)]
        write_leaderboard: Option<PathBuf>,
        /// Optional path to verify that `challenges/LEADERBOARD.md` matches the verified submissions exactly.
        #[arg(long)]
        check_leaderboard: Option<PathBuf>,
        /// Optional path to write structured JSON for the static web dashboard (e.g. `site/data/challenges.json`).
        #[arg(long)]
        write_json: Option<PathBuf>,
    },
}

#[derive(Subcommand)]
enum AuditCommand {
    /// Measure empirical vs. theoretical Z-shape Gram-Schmidt profile (Figure 7a).
    Zshape {
        #[arg(long, default_value = "qbar-mod-d16-k6-l5-q257")]
        id: String,
        #[arg(long)]
        spec: Option<PathBuf>,
        #[arg(long, default_value_t = 10)]
        beta: usize,
        #[arg(long, default_value_t = 10_000)]
        budget_ms: u64,
        /// Optional external reduced `.fplll` basis (e.g. from `G6K` or `flatter`).
        #[arg(long)]
        fplll: Option<PathBuf>,
        #[arg(long)]
        out: Option<PathBuf>,
    },

    /// Measure V_beta angular concentration, multi-level pruning, and leverage-score Royen penalty
    /// on either an in-process BKZ basis or an imported external `.fplll` basis (Table 10 / Figure 8).
    Subspace {
        /// Target ID to reduce in-process (ignored if `--fplll` is provided directly).
        #[arg(long, default_value = "qbar-mod-d16-k5-l4-q257")]
        id: String,
        #[arg(long)]
        spec: Option<PathBuf>,
        /// Directly audit an externally reduced `.fplll` basis (`G6K`, `fpylll`, `flatter`).
        #[arg(long)]
        fplll: Option<PathBuf>,
        #[arg(long, default_value_t = 10)]
        peel_k1: usize,
        #[arg(long, default_value_t = 14)]
        beta: usize,
        #[arg(long, default_value_t = 30)]
        beta_sub: usize,
        #[arg(long, default_value_t = 500)]
        pool: usize,
        #[arg(long, default_value_t = 3)]
        levels: usize,
        #[arg(long, default_value_t = 42)]
        seed: u64,
        #[arg(long)]
        out: Option<PathBuf>,
    },

    /// Run the multi-seed end-to-end Passive Split-Sieve vs. baselines benchmark (Table 11).
    E2e {
        #[arg(long, default_value = "qbar-mod-d16-k5-l4-q257")]
        id: String,
        #[arg(long)]
        spec: Option<PathBuf>,
        #[arg(long, default_value_t = 10)]
        beta: usize,
        #[arg(long, default_value_t = 10)]
        k1: usize,
        #[arg(long, default_value_t = 32)]
        beta_sub: usize,
        #[arg(long, default_value_t = 25)]
        seeds: usize,
        #[arg(long)]
        out: Option<PathBuf>,
    },

    /// Audit angular concentration, cap-hit rates, multi-level norm growth, and optional leverage scores
    /// directly on an imported external sieve pool (JSON `ExternalSievePool` or `.fplll` vector list).
    Pool {
        /// Path to external sieve pool (JSON `ExternalSievePool` or `.fplll` matrix).
        #[arg(long)]
        pool: PathBuf,
        /// Reference sieve blocksize `beta_ref` (defaults to `pool.beta_sub` or empirical `d_eff`).
        #[arg(long)]
        beta_ref: Option<usize>,
        #[arg(long, default_value_t = 0.25)]
        tau_test: f64,
        #[arg(long, default_value_t = 0.20)]
        tau_merge: f64,
        #[arg(long, default_value_t = 3)]
        levels: usize,
        #[arg(long, default_value_t = 500)]
        merge_cap: usize,
        #[arg(long, default_value_t = 42)]
        seed: u64,
        #[arg(long)]
        out: Option<PathBuf>,
    },
}

#[derive(Serialize)]
struct EstimateRowJson {
    target_id: String,
    d4f: D4fModel,
    slack: SieveSlack,
    metric: CostMetric,
    asymmetric: bool,
    lattice_estimator_bits: f64,
    lattice_estimator_ram: f64,
    dilithium_rand_bits: f64,
    dilithium_rand_ram: f64,
    passive_strict: Option<SplitSieveOperatingPoint>,
    bdgl_strict: Option<SplitSieveOperatingPoint>,
    expanded_ram: Option<SplitSieveOperatingPoint>,
}

fn load_specs(preset: &str, spec_file: Option<&Path>, filter: Option<&str>) -> Vec<ProblemSpec> {
    let raw = match spec_file {
        Some(p) => SpecBundle::from_path(p)
            .map(|b| b.targets)
            .unwrap_or_else(|e| die(&e)),
        None => load_preset(preset).unwrap_or_else(|e| die(&e)),
    };
    let filtered: Vec<ProblemSpec> = raw
        .into_iter()
        .filter(|s| filter.map(|f| s.id.contains(f)).unwrap_or(true))
        .collect();
    if filtered.is_empty() {
        die("no targets matched selection");
    }
    filtered
}

fn resolve_single_spec(id: Option<&str>, spec_file: Option<&Path>) -> ProblemSpec {
    if let Some(p) = spec_file {
        let bundle = SpecBundle::from_path(p).unwrap_or_else(|e| die(&e));
        if let Some(target_id) = id {
            return bundle
                .targets
                .into_iter()
                .find(|s| s.id == target_id)
                .unwrap_or_else(|| {
                    die(&format!(
                        "target '{target_id}' not found in {}",
                        p.display()
                    ))
                });
        }
        return bundle
            .targets
            .into_iter()
            .next()
            .unwrap_or_else(|| die("empty TOML spec file"));
    }
    let target_id = id.unwrap_or_else(|| die("provide either --id or --spec"));
    load_preset("all")
        .unwrap_or_else(|e| die(&e))
        .into_iter()
        .find(|s| s.id == target_id)
        .unwrap_or_else(|| {
            die(&format!(
                "unknown target ID '{target_id}' (run `msis-bench list`)"
            ))
        })
}

fn build_solver(name: &str) -> Option<Box<dyn SisSolver>> {
    match name.trim() {
        "bkz-l2" | "bkz" => Some(Box::new(PlainBkzSolver::default())),
        "bkz-sieve" => Some(Box::new(PlainBkzSolver {
            with_sieve_pool: 1000,
        })),
        "irls-bkz" | "irls" => Some(Box::new(IrlsBkzSolver::default())),
        "passive-split-sieve" | "passive" => Some(Box::new(PassiveSplitSieveSolver::default())),
        "spherical-split-sieve" | "spherical" => {
            Some(Box::new(SphericalSplitSieveSolver::default()))
        }
        "coprime-code" | "code-l1" => Some(Box::new(CoprimeCodeSolver::default())),
        "coprime-code-split" | "code-split" => Some(Box::new(CoprimeCodeSolver::with_config(
            CoprimeCodeConfig {
                peel_k1: 6,
                ..CoprimeCodeConfig::default()
            },
        ))),
        _ => None,
    }
}

fn write_json_if_requested<T: Serialize>(out: Option<&Path>, value: &T) {
    if let Some(path) = out {
        if let Some(parent) = path.parent() {
            if !parent.as_os_str().is_empty() {
                let _ = fs::create_dir_all(parent);
            }
        }
        let json = serde_json::to_string_pretty(value).expect("serialize JSON");
        fs::write(path, json)
            .unwrap_or_else(|e| die(&format!("failed to write {}: {e}", path.display())));
        println!("Wrote JSON report to {}", path.display());
    }
}

fn die(msg: &str) -> ! {
    eprintln!("error: {msg}");
    std::process::exit(1);
}

fn main() {
    let cli = Cli::parse();

    match cli.cmd {
        Command::List {
            preset,
            spec,
            filter,
        } => {
            if spec.is_none() {
                println!("Built-in presets: {}\n", all_presets().join(", "));
            }
            let specs = load_specs(&preset, spec.as_deref(), filter.as_deref());
            println!(
                "{:<30} {:<16} {:>5} {:>5} {:>9} {:>10} {:>10}  NOTES",
                "ID", "SUITE", "n", "m", "q", "s_z", "s_r"
            );
            println!("{}", "-".repeat(118));
            for sp in &specs {
                let info = if sp.source.is_empty() {
                    sp.notes.clone()
                } else if sp.notes.is_empty() {
                    sp.source.clone()
                } else {
                    format!("{} [{}]", sp.notes, sp.source)
                };
                println!(
                    "{:<30} {:<16} {:>5} {:>5} {:>9} {:>10} {:>10}  {}",
                    sp.id,
                    sp.suite,
                    sp.n(),
                    sp.m(),
                    sp.q.value(),
                    sp.bound.bound_z(),
                    sp.bound.bound_r(),
                    info
                );
            }
        }

        Command::Qbarrier {
            preset,
            spec,
            filter,
            out,
        } => {
            let specs = load_specs(&preset, spec.as_deref(), filter.as_deref());
            let mut reports = Vec::with_capacity(specs.len());
            println!(
                "{:<28} {:>5} {:>5} {:>9} {:>7} {:>7} {:>8} {:>8} {:>10}",
                "TARGET", "n", "m", "s_unif", "rho_2", "rho_4", "beta_q", "beta_sph", "log2(#sol)"
            );
            println!("{}", "-".repeat(98));
            for sp in &specs {
                let qb = analyze_qbarrier(sp);
                println!(
                    "{:<28} {:>5} {:>5} {:>9} {:>7.2} {:>7.2} {:>8} {:>8} {:>10.1}",
                    qb.id,
                    qb.n,
                    qb.m,
                    qb.s_unified,
                    qb.rho_2,
                    qb.rho_4,
                    qb.beta_q
                        .map(|b| b.to_string())
                        .unwrap_or_else(|| "—".into()),
                    qb.beta_sph
                        .map(|b| b.to_string())
                        .unwrap_or_else(|| "—".into()),
                    qb.log2_expected_solutions
                );
                reports.push(qb);
            }
            write_json_if_requested(out.as_deref(), &reports);
        }

        Command::Estimate {
            preset,
            spec,
            filter,
            d4f,
            slack,
            metric,
            asymmetric,
            out,
        } => {
            let d4f_model: D4fModel = d4f.parse().unwrap_or_else(|e: String| die(&e));
            let slack_val: SieveSlack = slack.parse().unwrap_or_else(|e: String| die(&e));
            let metric_val: CostMetric = metric.parse().unwrap_or_else(|e: String| die(&e));
            let specs = load_specs(&preset, spec.as_deref(), filter.as_deref());

            println!(
                "MSIS_infty Core-SVP Estimator (metric={}, d4f={d4f_model:?}, slack={}, mode={})\n",
                metric_val.label(),
                slack_val.label(),
                if asymmetric { "asymmetric" } else { "unified" }
            );
            println!(
                "{:<22} {:>14} {:>14} {:>14} {:>14} {:>14} {:>8}",
                "TARGET",
                "Lattice Est.",
                "Dilithium rand",
                "Pass (strict)",
                "BDGL (strict)",
                "Expanded-RAM",
                "d_rand"
            );
            println!("{}", "-".repeat(108));

            let mut json_rows = Vec::new();
            for raw_sp in specs {
                let sp = if asymmetric {
                    raw_sp
                } else {
                    raw_sp.with_unified_bound()
                };
                let use_resc = asymmetric && sp.bound.is_asymmetric();
                let le = LatticeEstimatorModel::new(slack_val, use_resc)
                    .with_metric(metric_val)
                    .evaluate(&sp);
                let rand = DilithiumRandomizedModel::new(slack_val, use_resc)
                    .with_metric(metric_val)
                    .evaluate(&sp);

                let pass_strict = SplitSieveEstimator {
                    slack: slack_val,
                    ram_budget: RamBudget::Strict,
                    d4f: d4f_model,
                    metric: metric_val,
                    passive_only: true,
                    allow_rotations: false,
                    use_rescaling: use_resc,
                    beta_range: None,
                }
                .optimize(&sp);

                let bdgl_strict = SplitSieveEstimator {
                    slack: slack_val,
                    ram_budget: RamBudget::Strict,
                    d4f: d4f_model,
                    metric: metric_val,
                    passive_only: false,
                    allow_rotations: false,
                    use_rescaling: use_resc,
                    beta_range: None,
                }
                .optimize(&sp);

                let exp_ram = SplitSieveEstimator {
                    slack: slack_val,
                    ram_budget: RamBudget::DEFAULT_EXPANDED,
                    d4f: d4f_model,
                    metric: metric_val,
                    passive_only: false,
                    allow_rotations: false,
                    use_rescaling: use_resc,
                    beta_range: None,
                }
                .optimize(&sp);

                let fmt_op = |op: &Option<SplitSieveOperatingPoint>| match op {
                    Some(r) => format!("{:>5.1} ({:>5.1})", r.t_tot, r.ram),
                    None => format!("{:>14}", "unchanged"),
                };
                let delta_rand = exp_ram
                    .as_ref()
                    .map(|r| format!("{:>+8.1}", r.t_tot - rand.core_svp_bits))
                    .unwrap_or_else(|| format!("{:>8}", "0.0"));

                println!(
                    "{:<22} {:>5.1} ({:>5.1}) {:>5.1} ({:>5.1}) {:>14} {:>14} {:>14} {}",
                    sp.id,
                    le.core_svp_bits,
                    le.ram_bits,
                    rand.core_svp_bits,
                    rand.ram_bits,
                    fmt_op(&pass_strict),
                    fmt_op(&bdgl_strict),
                    fmt_op(&exp_ram),
                    delta_rand
                );

                json_rows.push(EstimateRowJson {
                    target_id: sp.id,
                    d4f: d4f_model,
                    slack: slack_val,
                    metric: metric_val,
                    asymmetric,
                    lattice_estimator_bits: le.core_svp_bits,
                    lattice_estimator_ram: le.ram_bits,
                    dilithium_rand_bits: rand.core_svp_bits,
                    dilithium_rand_ram: rand.ram_bits,
                    passive_strict: pass_strict,
                    bdgl_strict,
                    expanded_ram: exp_ram,
                });
            }
            write_json_if_requested(out.as_deref(), &json_rows);
        }

        Command::Compare {
            preset,
            spec,
            filter,
            models,
            d4f,
            slack,
            metric,
            asymmetric,
            format,
            out,
        } => {
            let d4f_model: D4fModel = d4f.parse().unwrap_or_else(|e: String| die(&e));
            let slack_val: SieveSlack = slack.parse().unwrap_or_else(|e: String| die(&e));
            let metric_val: CostMetric = metric.parse().unwrap_or_else(|e: String| die(&e));
            let specs = load_specs(&preset, spec.as_deref(), filter.as_deref());

            let mut registry =
                EstimatorRegistry::standard(slack_val, d4f_model, metric_val, asymmetric);
            if let Some(ref model_list) = models {
                let selected: Vec<&str> = model_list
                    .split(',')
                    .map(str::trim)
                    .filter(|s| !s.is_empty())
                    .collect();
                registry
                    .retain_models(&selected)
                    .unwrap_or_else(|e| die(&e));
            }
            let headers = registry.display_names();
            let rows = registry.evaluate_all(&specs);

            match format.trim().to_ascii_lowercase().as_str() {
                "json" => {
                    let json = serde_json::to_string_pretty(&rows).expect("serialize JSON");
                    println!("{json}");
                }
                "markdown" | "md" => {
                    print!("| Target | Metric |");
                    for h in &headers {
                        print!(" {h} |");
                    }
                    println!(" Best Δ vs Rand |");

                    print!("| :--- | :--- |");
                    for _ in &headers {
                        print!(" ---: |");
                    }
                    println!(" ---: |");

                    for row in &rows {
                        print!("| `{}` | {} |", row.target_id, row.metric.label());
                        for est in &row.estimates {
                            match est {
                                Some(e) => print!(" {:.1} |", e.core_svp_bits),
                                None => print!(" — |"),
                            }
                        }
                        match row.best_delta_vs_rand {
                            Some(d) => println!(" {d:+.1} |"),
                            None => println!(" — |"),
                        }
                    }
                }
                "table" => {
                    println!(
                        "MSIS_infty Model Comparison (metric={}, d4f={d4f_model:?}, slack={}, mode={})\n",
                        metric_val.label(),
                        slack_val.label(),
                        if asymmetric { "asymmetric" } else { "unified" }
                    );
                    print!("{:<24}", "TARGET");
                    for h in &headers {
                        print!(" {:>19}", h);
                    }
                    println!(" {:>10}", "Δ vs Rand");
                    println!("{}", "-".repeat(24 + headers.len() * 20 + 11));

                    for row in &rows {
                        print!("{:<24}", row.target_id);
                        for est in &row.estimates {
                            match est {
                                Some(e) => {
                                    print!(
                                        " {:>19}",
                                        format!("{:.1} ({:.1})", e.core_svp_bits, e.ram_bits)
                                    );
                                }
                                None => print!(" {:>19}", "—"),
                            }
                        }
                        match row.best_delta_vs_rand {
                            Some(d) => println!(" {:>+10.1}", d),
                            None => println!(" {:>10}", "—"),
                        }
                    }
                }
                other => die(&format!(
                    "unknown format '{other}'; expected table, markdown, or json"
                )),
            }

            write_json_if_requested(out.as_deref(), &rows);
        }

        Command::Audit { kind } => match kind {
            AuditCommand::Zshape {
                id,
                spec,
                beta,
                budget_ms,
                fplll,
                out,
            } => {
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
                    rep.empirical_sigma,
                    rep.predicted_sigma,
                    rep.empirical_kurtosis,
                    rep.empirical_in_box_frac
                );
                write_json_if_requested(out.as_deref(), &rep);
            }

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
            } => {
                let gso = if let Some(path) = fplll {
                    let mat = read_fplll_file(&path).unwrap_or_else(|e| die(&e));
                    println!(
                        "Auditing imported FPLLL basis {} ({}x{})",
                        path.display(),
                        mat.rows(),
                        mat.cols()
                    );
                    GsoState::new(mat, None)
                } else {
                    let sp = resolve_single_spec(Some(&id), spec.as_deref());
                    let inst = SisInstance::generate(sp);
                    let src = BasisSource::BkzReduce(BkzParams {
                        max_blocksize: beta,
                        max_tours_per_beta: 4,
                        time_budget_ms: 15_000,
                        ..BkzParams::default()
                    });
                    let (gso, _) = src
                        .materialize(&inst, Some(peel_k1))
                        .unwrap_or_else(|e| die(&e));
                    gso
                };
                let rep = audit_subspace_basis(&gso, beta_sub, pool, 0.25, 0.20, levels, seed);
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
                write_json_if_requested(out.as_deref(), &rep);
            }

            AuditCommand::E2e {
                id,
                spec,
                beta,
                k1,
                beta_sub,
                seeds,
                out,
            } => {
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

            AuditCommand::Pool {
                pool,
                beta_ref,
                tau_test,
                tau_merge,
                levels,
                merge_cap,
                seed,
                out,
            } => {
                let ext = read_sieve_pool_file(&pool).unwrap_or_else(|e| die(&e));
                let basis_gso = ext
                    .reduced_basis
                    .as_ref()
                    .map(|rows| GsoState::new(Matrix::from_rows(rows), None));
                let b_ref = beta_ref.or(ext.beta_sub);
                let rep = audit_sieve_pool(
                    &ext.vectors,
                    &ext.backend,
                    b_ref,
                    basis_gso.as_ref(),
                    &PoolAuditParams {
                        tau_test,
                        tau_merge,
                        levels,
                        merge_cap,
                        seed,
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
                        lv.level,
                        lv.d_eff,
                        rep.tau_test,
                        lv.cap_hit_rate,
                        lv.level,
                        lv.mean_norm_ratio
                    );
                }
                write_json_if_requested(out.as_deref(), &rep);
            }
        },

        Command::Export {
            id,
            spec,
            seed,
            format,
            peel_k1,
            with_basis,
            out,
        } => {
            let mut sp = resolve_single_spec(id.as_deref(), spec.as_deref());
            if let Some(s) = seed {
                sp.seed = s;
            }
            if let Some(k1) = peel_k1 {
                if k1 >= sp.n() {
                    die(&format!("--peel-k1 ({k1}) must be < n ({})", sp.n()));
                }
                if k1 > 0 && !sp.systematic {
                    die("--peel-k1 requires a systematic parity-check instance");
                }
            }
            let inst = SisInstance::generate(sp);
            let content = match format.as_str() {
                "json" => export_json(&inst, with_basis, peel_k1),
                "fplll" | "fpylll" => match peel_k1 {
                    Some(k1) if k1 > 0 => export_fplll_zone2_basis(&inst, k1),
                    _ => export_fplll_basis(&inst, None),
                },
                other => die(&format!("unknown format '{other}'; expected fplll or json")),
            };
            if let Some(path) = out {
                if let Some(parent) = path.parent() {
                    if !parent.as_os_str().is_empty() {
                        let _ = fs::create_dir_all(parent);
                    }
                }
                fs::write(&path, content)
                    .unwrap_or_else(|e| die(&format!("failed to write {}: {e}", path.display())));
                println!(
                    "Exported {} ({format}) to {}",
                    inst.spec().id,
                    path.display()
                );
            } else {
                print!("{content}");
            }
        }

        Command::Sweep {
            preset,
            spec,
            filter,
            solvers,
            max_n,
            seeds,
            beta,
            budget_ms,
            out,
        } => {
            let specs: Vec<_> = load_specs(&preset, spec.as_deref(), filter.as_deref())
                .into_iter()
                .filter(|s| s.n() <= max_n)
                .collect();
            if specs.is_empty() {
                die("no targets matched sweep filter / max_n");
            }
            let solver_objs: Vec<_> = solvers
                .split(',')
                .map(|name| {
                    build_solver(name).unwrap_or_else(|| die(&format!("unknown solver '{name}'")))
                })
                .collect();

            let seeds = seeds.max(1);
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
                                time_budget_ms: budget_ms,
                                max_blocksize: beta,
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
            write_json_if_requested(out.as_deref(), &certs);
        }

        Command::SolvePool {
            pool,
            id,
            spec,
            k1,
            tau1,
            tau2,
            shifts1,
            shifts2,
            cap1,
            cap2,
            seed,
            out,
        } => {
            let ext = read_sieve_pool_file(&pool).unwrap_or_else(|e| die(&e));
            let sp = if id.is_some() || spec.is_some() {
                resolve_single_spec(id.as_deref(), spec.as_deref())
            } else {
                ext.spec.clone().unwrap_or_else(|| {
                    die("pool file has no embedded `spec`; pass `--id` or `--spec`")
                })
            };
            let k1_eff = k1.unwrap_or(ext.k1);
            let inst = SisInstance::generate(sp.clone());
            let solver = PassiveSplitSieveSolver::with_config(PassiveSplitSieveConfig {
                k1_override: Some(k1_eff),
                tau: (tau1, tau2),
                shifts: (shifts1, shifts2),
                list_caps: (cap1, cap2),
                ..PassiveSplitSieveConfig::default()
            });
            let outcome = solver
                .solve_from_pool(&inst, k1_eff, ext.vectors, seed, &ext.backend)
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
            write_json_if_requested(out.as_deref(), &certs);
        }

        Command::Verify { path } => {
            let text = fs::read_to_string(&path)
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

        Command::Standings {
            spec,
            filter,
            merge_from,
            recompute_models,
            write_md,
            check_md,
            write_json,
        } => {
            let specs = load_specs("fips204", Some(&spec), filter.as_deref());
            let recomp: Vec<&str> = recompute_models
                .as_deref()
                .map(|s| {
                    s.split(',')
                        .map(str::trim)
                        .filter(|m| !m.is_empty())
                        .collect()
                })
                .unwrap_or_default();
            let export =
                standings::compute_standings_incremental(&specs, merge_from.as_deref(), &recomp)
                    .unwrap_or_else(|e| die(&e));
            let md = standings::render_standings_markdown(&export);

            if let Some(ref path) = write_md {
                standings::write_text_file(path, &md).unwrap_or_else(|e| die(&e));
                println!("Wrote standings Markdown to {}", path.display());
            }
            if let Some(ref path) = check_md {
                standings::check_text_file_matches(path, &md).unwrap_or_else(|e| die(&e));
                println!("Verified {} is up to date.", path.display());
            }
            write_json_if_requested(write_json.as_deref(), &export);
            if write_md.is_none() && check_md.is_none() && write_json.is_none() {
                print!("{md}");
            }
        }

        Command::Challenge { kind } => match kind {
            ChallengeCommand::Verify {
                ladder,
                submissions,
                write_leaderboard,
                check_leaderboard,
                write_json,
            } => {
                let export =
                    standings::verify_challenges(&ladder, &submissions).unwrap_or_else(|e| die(&e));
                let md = standings::render_leaderboard_markdown(&export);

                println!(
                    "Verified {} challenge submission(s) across {}/{} solved rungs.",
                    export.total_verified_submissions, export.solved_rungs, export.total_rungs
                );

                if let Some(ref path) = write_leaderboard {
                    standings::write_text_file(path, &md).unwrap_or_else(|e| die(&e));
                    println!("Wrote leaderboard Markdown to {}", path.display());
                }
                if let Some(ref path) = check_leaderboard {
                    standings::check_text_file_matches(path, &md).unwrap_or_else(|e| die(&e));
                    println!("Verified {} matches verified submissions.", path.display());
                }
                write_json_if_requested(write_json.as_deref(), &export);
            }
        },
    }
}
