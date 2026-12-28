mod commands;
mod standings;

use std::path::PathBuf;

use clap::{Parser, Subcommand};

use commands::audit::run_audit;
use commands::challenge::{run_challenge, run_standings, StandingsArgs};
use commands::estimate::{
    run_compare, run_estimate, run_list, run_qbarrier, CompareArgs, EstimateArgs,
};
use commands::solve::{
    run_export, run_solve_pool, run_sweep, run_verify, ExportArgs, SolvePoolArgs, SweepArgs,
};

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
        /// Cost metric: `classical` (0.292), `quantum` (0.265), `quantum-cl21` (0.257), `matzov22` (concrete RAM gates), or positive slope.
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
        /// Cost metric: `classical`, `quantum`, `quantum-cl21`, `matzov22` (concrete RAM gates), or positive slope.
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
pub(crate) enum ChallengeCommand {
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
pub(crate) enum AuditCommand {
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

fn main() {
    let cli = Cli::parse();

    match cli.cmd {
        Command::List {
            preset,
            spec,
            filter,
        } => run_list(&preset, spec.as_deref(), filter.as_deref()),

        Command::Qbarrier {
            preset,
            spec,
            filter,
            out,
        } => run_qbarrier(&preset, spec.as_deref(), filter.as_deref(), out.as_deref()),

        Command::Estimate {
            preset,
            spec,
            filter,
            d4f,
            slack,
            metric,
            asymmetric,
            out,
        } => run_estimate(EstimateArgs {
            preset,
            spec,
            filter,
            d4f,
            slack,
            metric,
            asymmetric,
            out,
        }),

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
        } => run_compare(CompareArgs {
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
        }),

        Command::Audit { kind } => run_audit(kind),

        Command::Export {
            id,
            spec,
            seed,
            format,
            peel_k1,
            with_basis,
            out,
        } => run_export(ExportArgs {
            id,
            spec,
            seed,
            format,
            peel_k1,
            with_basis,
            out,
        }),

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
        } => run_sweep(SweepArgs {
            preset,
            spec,
            filter,
            solvers,
            max_n,
            seeds,
            beta,
            budget_ms,
            out,
        }),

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
        } => run_solve_pool(SolvePoolArgs {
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
        }),

        Command::Verify { path } => run_verify(&path),

        Command::Standings {
            spec,
            filter,
            merge_from,
            recompute_models,
            write_md,
            check_md,
            write_json,
        } => run_standings(StandingsArgs {
            spec,
            filter,
            merge_from,
            recompute_models,
            write_md,
            check_md,
            write_json,
        }),

        Command::Challenge { kind } => run_challenge(kind),
    }
}
