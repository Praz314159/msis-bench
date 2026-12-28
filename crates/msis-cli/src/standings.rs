use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::fs;
use std::path::Path;
use std::time::Instant;

use msis_estimate::{
    analyze_qbarrier, ComparisonRow, CostMetric, EstimatorRegistry, QBarrierReport,
    SecurityEstimate,
};
use msis_model::{
    read_challenge_submissions_dir, ChallengeSubmission, D4fModel, FullVec, ProblemSpec,
    SieveSlack, SisInstance, SpecBundle,
};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct StandingsTarget {
    pub spec: ProblemSpec,
    pub qbarrier: QBarrierReport,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct StandingsRegime {
    pub id: String,
    pub label: String,
    pub metric: CostMetric,
    pub d4f: D4fModel,
    pub slack: SieveSlack,
    pub asymmetric: bool,
    pub rows: Vec<ComparisonRow>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct StandingsExport {
    pub schema_version: u32,
    pub model_ids: Vec<String>,
    pub model_labels: Vec<String>,
    pub targets: Vec<StandingsTarget>,
    pub regimes: Vec<StandingsRegime>,
}

/// Evaluate every spec in `specs` across the canonical standings regimes, optionally merging
/// cached `(regime_id, target_id, model_id)` cells from a previous `standings.json` file
/// (skipping any models listed in `recompute_models`).
pub fn compute_standings_incremental(
    specs: &[ProblemSpec],
    merge_from: Option<&Path>,
    recompute_models: &[&str],
) -> Result<StandingsExport, String> {
    let mut cached_by_regime: BTreeMap<
        String,
        BTreeMap<(String, String), Option<SecurityEstimate>>,
    > = BTreeMap::new();

    if let Some(path) = merge_from {
        let text = fs::read_to_string(path)
            .map_err(|e| format!("failed to read --merge-from {}: {e}", path.display()))?;
        let prev: StandingsExport = serde_json::from_str(&text)
            .map_err(|e| format!("invalid JSON in {}: {e}", path.display()))?;
        for regime in &prev.regimes {
            let entry = cached_by_regime.entry(regime.id.clone()).or_default();
            for row in &regime.rows {
                for (col_idx, est) in row.estimates.iter().enumerate() {
                    if let Some(model_id) = prev.model_ids.get(col_idx) {
                        if !recompute_models.contains(&model_id.as_str()) {
                            entry.insert((row.target_id.clone(), model_id.clone()), est.clone());
                        }
                    }
                }
            }
        }
    }

    let targets: Vec<StandingsTarget> = specs
        .iter()
        .map(|sp| StandingsTarget {
            spec: sp.clone(),
            qbarrier: analyze_qbarrier(&sp.with_unified_bound()),
        })
        .collect();

    let regime_defs = [
        (
            "classical-nod4f-nominal",
            "Classical Core-SVP (Zero-D4f, Nominal Slack 1.0)",
            CostMetric::ClassicalCoreSvp,
            D4fModel::None,
            SieveSlack::Nominal,
            false,
        ),
        (
            "classical-nod4f-physical",
            "Classical Core-SVP (Zero-D4f, Physical Slack √(4/3))",
            CostMetric::ClassicalCoreSvp,
            D4fModel::None,
            SieveSlack::Physical,
            false,
        ),
        (
            "classical-d4f-cons-nominal",
            "Classical Core-SVP (Conservative ZZQ26 D4f, Nominal Slack 1.0)",
            CostMetric::ClassicalCoreSvp,
            D4fModel::Conservative,
            SieveSlack::Nominal,
            false,
        ),
        (
            "classical-d4f-std-nominal",
            "Classical Core-SVP (Standard Ducas18 D4f, Nominal Slack 1.0)",
            CostMetric::ClassicalCoreSvp,
            D4fModel::StandardDucas18,
            SieveSlack::Nominal,
            false,
        ),
        (
            "quantum-nod4f-nominal",
            "Quantum Core-SVP 0.265 β (Zero-D4f, Nominal Slack 1.0)",
            CostMetric::QuantumCoreSvp,
            D4fModel::None,
            SieveSlack::Nominal,
            false,
        ),
        (
            "classical-matzov22-gates",
            "Concrete Gates (MATZOV22 RAM Model, Physical Slack √(4/3))",
            CostMetric::Matzov22Gates,
            D4fModel::StandardDucas18,
            SieveSlack::Physical,
            false,
        ),
    ];

    let sample_reg = EstimatorRegistry::standard(
        SieveSlack::Nominal,
        D4fModel::None,
        CostMetric::ClassicalCoreSvp,
        false,
    );
    let model_ids: Vec<String> = sample_reg
        .model_names()
        .into_iter()
        .map(String::from)
        .collect();
    let model_labels: Vec<String> = sample_reg
        .display_names()
        .into_iter()
        .map(String::from)
        .collect();

    let total_regimes = regime_defs.len();
    let mut regimes = Vec::with_capacity(total_regimes);
    for (idx, (id, label, metric, d4f, slack, asymmetric)) in regime_defs.into_iter().enumerate() {
        let t0 = Instant::now();
        let reg = EstimatorRegistry::standard(slack, d4f, metric, asymmetric);
        let rows = if let Some(cache) = cached_by_regime.get(id) {
            reg.evaluate_all_with_cache(specs, cache)
        } else {
            reg.evaluate_all(specs)
        };
        eprintln!(
            "[{}/{}] {} ({} targets, {:.2}s)",
            idx + 1,
            total_regimes,
            id,
            specs.len(),
            t0.elapsed().as_secs_f64()
        );
        regimes.push(StandingsRegime {
            id: id.into(),
            label: label.into(),
            metric,
            d4f,
            slack,
            asymmetric,
            rows,
        });
    }

    Ok(StandingsExport {
        schema_version: 1,
        model_ids,
        model_labels,
        targets,
        regimes,
    })
}

/// Render `STANDINGS.md` deterministically (zero inline LaTeX; pure Unicode + inline code).
pub fn render_standings_markdown(export: &StandingsExport) -> String {
    let mut md = String::new();
    md.push_str("# Canonical MSIS∞ Security Standings\n\n");
    md.push_str("Auto-generated directly from runnable `CostEstimator` implementations in [`crates/msis-estimate`](crates/msis-estimate/README.md) across every scheme in [`schemes/`](schemes/README.md).\n\n");
    md.push_str("> **Regenerate locally:** `cargo run --release -p msis-cli -- standings --spec schemes/ --write-md STANDINGS.md --write-json site/data/standings.json`\n\n");
    md.push_str("> **How to advance the standings:** Implement a new `CostEstimator` in `crates/msis-estimate`, register it in `EstimatorRegistry`, back any new heuristic with an empirical audit (`msis-bench audit`) or scaled challenge record (`challenges/`), and open a PR.\n\n");

    md.push_str("## `q`-Barrier Diagnostics Across Registered Schemes\n\n");
    md.push_str("| Target | Suite | `n` | `m` | `q` | `s_unif` | `ρ₂` | `ρ₄` | `β_q` | `q`-Barrier Regime |\n");
    md.push_str("| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |\n");
    for t in &export.targets {
        let qb = &t.qbarrier;
        let bq = qb
            .beta_q
            .map(|b| b.to_string())
            .unwrap_or_else(|| "—".into());
        let regime = if qb.in_qbarrier_regime { "yes" } else { "no" };
        let _ = writeln!(
            md,
            "| `{}` | `{}` | {} | {} | {} | {} | {:.2} | {:.2} | {} | {} |",
            t.spec.id, t.spec.suite, qb.n, qb.m, qb.q, qb.s_unified, qb.rho_2, qb.rho_4, bq, regime
        );
    }
    md.push('\n');

    for regime in &export.regimes {
        let _ = writeln!(md, "## {}\n", regime.label);
        if regime.metric.is_concrete_gates() {
            md.push_str("> **Units:** `log2` classical RAM-model logic gates (MATZOV 2022 §5.3 / `RC.MATZOV`: progressive BKZ tours with Ducas18 D4f across all 10 models, single-shot oversized Stage-2 head sieve, and full `+22.4 b` gate-priced Stage-3 merge trees). Compare against NIST classical gate ceilings: **143** (Cat 1 / AES-128), **146** (Cat 2 / SHA-256), **207** (Cat 3 / AES-192), **272** (Cat 5 / AES-256). Note: RAM-model gates exclude physical memory-access penalties (e.g., NIST 2²⁰–2³⁰ gate surcharge for 2¹⁶⁰⁺ RAM).\n\n");
        } else if regime.metric.is_quantum() {
            md.push_str("> **Quantum model:** Laarhoven (2015) `0.265 β` Grover-accelerated sieving in the qRAM model (2^(0.2075β) base qRAM), applied uniformly across all 10 estimators: Grover over rerandomization seeds for single-vector baselines, Laarhoven/BBHT multi-solution Grover LSH on intermediate Split-Sieve merge levels, and direct 1-solution Grover search over `L_(t-1) × L_(t-1)` at the final merge level (zero extra qRAM for Strict-RAM models).\n\n");
        }
        md.push_str("| Target | Suite |");
        for h in &export.model_labels {
            let _ = write!(md, " {h} |");
        }
        md.push_str(" Best Δ vs Rand |\n");

        md.push_str("| :--- | :--- |");
        for _ in &export.model_labels {
            md.push_str(" ---: |");
        }
        md.push_str(" ---: |\n");

        for row in &regime.rows {
            let _ = write!(md, "| `{}` | `{}` |", row.target_id, row.suite);
            for est in &row.estimates {
                match est {
                    Some(e) => {
                        let _ = write!(md, " {:.1} |", e.core_svp_bits);
                    }
                    None => md.push_str(" — |"),
                }
            }
            match row.best_delta_vs_rand {
                Some(d) => {
                    let _ = writeln!(md, " {d:+.1} |");
                }
                None => md.push_str(" — |\n"),
            }
        }
        md.push('\n');
    }

    md
}

#[derive(Debug, Clone, Serialize)]
pub struct VerifiedChallengeRecord {
    pub filename: String,
    pub challenge_id: String,
    pub author: String,
    pub date: String,
    pub solver: String,
    pub uses_ring_structure: bool,
    pub code_url: String,
    pub repro_command: String,
    pub blocksize_used: Option<usize>,
    pub wall_seconds: Option<f64>,
    pub hardware: String,
    pub notes: String,
    pub achieved_linf: i64,
    pub achieved_l2: f64,
    pub target_s: i64,
    pub vector_sha256: String,
}

#[derive(Debug, Clone, Serialize)]
pub struct ChallengeRungStatus {
    pub spec: ProblemSpec,
    pub qbarrier: QBarrierReport,
    pub export_command: String,
    pub solved: bool,
    pub best_record: Option<VerifiedChallengeRecord>,
    pub submission_count: usize,
}

#[derive(Debug, Clone, Serialize)]
pub struct ChallengesExport {
    pub schema_version: u32,
    pub total_rungs: usize,
    pub solved_rungs: usize,
    pub total_verified_submissions: usize,
    pub rungs: Vec<ChallengeRungStatus>,
    pub submissions: Vec<VerifiedChallengeRecord>,
}

fn sha256_vector(v: &[i64]) -> String {
    let mut hasher = Sha256::new();
    for &x in v {
        hasher.update(x.to_le_bytes());
    }
    let digest = hasher.finalize();
    let mut hex = String::with_capacity(16);
    for b in &digest[..8] {
        let _ = write!(hex, "{b:02x}");
    }
    hex
}

/// Strictly verify every submission JSON in `submissions_dir` against the canonical `ladder_path`
/// in exact 128-bit arithmetic (ignoring any non-canonical spec parameters).
pub fn verify_challenges(
    ladder_path: &Path,
    submissions_dir: &Path,
) -> Result<ChallengesExport, String> {
    let ladder = SpecBundle::from_path(ladder_path)?;
    let raw_subs = read_challenge_submissions_dir(submissions_dir)?;

    let mut spec_map: BTreeMap<String, ProblemSpec> = BTreeMap::new();
    for sp in &ladder.targets {
        spec_map.insert(sp.id.clone(), sp.clone());
    }

    let mut verified_all: Vec<VerifiedChallengeRecord> = Vec::with_capacity(raw_subs.len());
    let mut by_challenge: BTreeMap<String, Vec<VerifiedChallengeRecord>> = BTreeMap::new();

    for (fname, sub) in raw_subs {
        let official_spec = spec_map.get(&sub.challenge_id).ok_or_else(|| {
            format!(
                "{fname}: unknown challenge_id '{}' (not present in {})",
                sub.challenge_id,
                ladder_path.display()
            )
        })?;
        let rec = verify_single_submission(&fname, &sub, official_spec)?;
        by_challenge
            .entry(rec.challenge_id.clone())
            .or_default()
            .push(rec.clone());
        verified_all.push(rec);
    }

    for list in by_challenge.values_mut() {
        sort_records(list);
    }
    sort_records(&mut verified_all);

    let mut rungs = Vec::with_capacity(ladder.targets.len());
    let mut solved_rungs = 0usize;
    for sp in ladder.targets {
        let qb = analyze_qbarrier(&sp.with_unified_bound());
        let subs = by_challenge.remove(&sp.id).unwrap_or_default();
        let best = subs.first().cloned();
        let solved = best.is_some();
        if solved {
            solved_rungs += 1;
        }
        let export_command = format!(
            "msis-bench export --spec challenges/ladder.toml --id {} --format fplll --out {}.fplll",
            sp.id, sp.id
        );
        rungs.push(ChallengeRungStatus {
            spec: sp,
            qbarrier: qb,
            export_command,
            solved,
            best_record: best,
            submission_count: subs.len(),
        });
    }

    Ok(ChallengesExport {
        schema_version: 1,
        total_rungs: rungs.len(),
        solved_rungs,
        total_verified_submissions: verified_all.len(),
        rungs,
        submissions: verified_all,
    })
}

fn verify_single_submission(
    fname: &str,
    sub: &ChallengeSubmission,
    official_spec: &ProblemSpec,
) -> Result<VerifiedChallengeRecord, String> {
    if sub.vector.len() != official_spec.m() {
        return Err(format!(
            "{fname}: vector length {} != canonical m = {} for '{}'",
            sub.vector.len(),
            official_spec.m(),
            official_spec.id
        ));
    }
    let inst = SisInstance::generate(official_spec.clone());
    let full = FullVec::new(sub.vector.clone());
    let (rep, verified_sol) = inst.verify(&full);
    if verified_sol.is_none() {
        return Err(format!(
            "{fname}: FAILED exact 128-bit verification on '{}' (modular_ok={}, nonzero={}, norm_ok={}, linf={} vs bound s_z={}, s_r={})",
            official_spec.id,
            rep.modular_ok,
            rep.nonzero,
            rep.norm_ok,
            rep.linf,
            official_spec.bound.bound_z(),
            official_spec.bound.bound_r()
        ));
    }

    Ok(VerifiedChallengeRecord {
        filename: fname.to_string(),
        challenge_id: official_spec.id.clone(),
        author: sub.author.clone(),
        date: sub.date.clone(),
        solver: sub.solver.clone(),
        uses_ring_structure: sub.uses_ring_structure,
        code_url: sub.code_url.clone(),
        repro_command: sub.repro_command.clone(),
        blocksize_used: sub.blocksize_used,
        wall_seconds: sub.wall_seconds,
        hardware: sub.hardware.clone(),
        notes: sub.notes.clone(),
        achieved_linf: rep.linf,
        achieved_l2: rep.l2,
        target_s: official_spec.bound.unified(),
        vector_sha256: sha256_vector(&sub.vector),
    })
}

fn sort_records(records: &mut [VerifiedChallengeRecord]) {
    records.sort_by(|a, b| {
        a.achieved_linf
            .cmp(&b.achieved_linf)
            .then_with(|| {
                a.blocksize_used
                    .unwrap_or(usize::MAX)
                    .cmp(&b.blocksize_used.unwrap_or(usize::MAX))
            })
            .then_with(|| a.date.cmp(&b.date))
            .then_with(|| a.filename.cmp(&b.filename))
    });
}

/// Render `challenges/LEADERBOARD.md` deterministically from verified challenge results.
pub fn render_leaderboard_markdown(export: &ChallengesExport) -> String {
    let mut md = String::new();
    md.push_str("# MSIS∞ Challenge Hall of Fame\n\n");
    md.push_str("Every entry below is **independently verified in exact 128-bit arithmetic** (`H x ≡ 0 mod q`, `x != 0`, `||x||_∞ <= s`) against the canonical fixed-seed instances in [`ladder.toml`](ladder.toml), and must include a public `code_url` or `repro_command`.\n\n");
    let _ = writeln!(
        md,
        "**Progress:** {}/{} rungs solved ({} verified submissions)\n",
        export.solved_rungs, export.total_rungs, export.total_verified_submissions
    );
    md.push_str("> **Verify locally:** `cargo run --release -p msis-cli -- challenge verify --ladder challenges/ladder.toml --submissions challenges/submissions/ --check-leaderboard challenges/LEADERBOARD.md`\n\n");

    let mut tracks: Vec<String> = Vec::new();
    for r in &export.rungs {
        if !tracks.contains(&r.spec.suite) {
            tracks.push(r.spec.suite.clone());
        }
    }

    for track in tracks {
        let title = match track.as_str() {
            "challenge-q257" => {
                "Track A: Compact-Modulus `q`-Barrier Ladder (`q = 257`, `s = 56 ≈ q/4.6`)"
            }
            "challenge-mldsa-q" => {
                "Track B: Scaled FIPS 204 Modulus Ladder (`q = 8,380,417`, `s = 1,048,576 ≈ q/8`)"
            }
            other => other,
        };
        let _ = writeln!(md, "## {title}\n");
        md.push_str("| Challenge | `n` | `m` | `s` | `ρ₂` | `ρ₄` | Status | Best `||x||_∞` | `β` | Ring Struct? | Holder | Solver / Repro | Date |\n");
        md.push_str("| :--- | ---: | ---: | ---: | ---: | ---: | :---: | ---: | ---: | :---: | :--- | :--- | :--- |\n");

        for r in export.rungs.iter().filter(|r| r.spec.suite == track) {
            let qb = &r.qbarrier;
            if let Some(ref rec) = r.best_record {
                let beta_s = rec
                    .blocksize_used
                    .map(|b| b.to_string())
                    .unwrap_or_else(|| "—".into());
                let ring_s = if rec.uses_ring_structure { "yes" } else { "no" };
                let solver_cell = if !rec.code_url.is_empty() {
                    format!("[`{}`]({})", rec.solver, rec.code_url)
                } else {
                    format!("`{}`", rec.solver)
                };
                let _ = writeln!(
                    md,
                    "| `{}` | {} | {} | {} | {:.2} | {:.2} | **SOLVED** | {} | {} | {} | {} | {} | {} |",
                    r.spec.id,
                    qb.n,
                    qb.m,
                    qb.s_unified,
                    qb.rho_2,
                    qb.rho_4,
                    rec.achieved_linf,
                    beta_s,
                    ring_s,
                    rec.author,
                    solver_cell,
                    rec.date
                );
            } else {
                let _ = writeln!(
                    md,
                    "| `{}` | {} | {} | {} | {:.2} | {:.2} | OPEN | — | — | — | — | — | — |",
                    r.spec.id, qb.n, qb.m, qb.s_unified, qb.rho_2, qb.rho_4
                );
            }
        }
        md.push('\n');
    }

    if !export.submissions.is_empty() {
        md.push_str("## Verified Submissions Archive\n\n");
        md.push_str("| File | Challenge | `||x||_∞` / `s` | `||x||_2` | `β` | Ring? | Author | Solver | SHA-256 (prefix) | Date |\n");
        md.push_str("| :--- | :--- | ---: | ---: | ---: | :---: | :--- | :--- | :--- | :--- |\n");
        for rec in &export.submissions {
            let beta_s = rec
                .blocksize_used
                .map(|b| b.to_string())
                .unwrap_or_else(|| "—".into());
            let ring_s = if rec.uses_ring_structure { "yes" } else { "no" };
            let _ = writeln!(
                md,
                "| [`{}`](submissions/{}) | `{}` | {} / {} | {:.2} | {} | {} | {} | `{}` | `{}` | {} |",
                rec.filename,
                rec.filename,
                rec.challenge_id,
                rec.achieved_linf,
                rec.target_s,
                rec.achieved_l2,
                beta_s,
                ring_s,
                rec.author,
                rec.solver,
                rec.vector_sha256,
                rec.date
            );
        }
        md.push('\n');
    }

    md
}

pub fn write_text_file(path: &Path, content: &str) -> Result<(), String> {
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent)
                .map_err(|e| format!("failed to create {}: {e}", parent.display()))?;
        }
    }
    fs::write(path, content).map_err(|e| format!("failed to write {}: {e}", path.display()))
}

pub fn check_text_file_matches(path: &Path, expected: &str) -> Result<(), String> {
    let existing = fs::read_to_string(path)
        .map_err(|e| format!("failed to read {} for freshness check: {e}", path.display()))?;
    if existing != expected {
        return Err(format!(
            "{} is out of date; regenerate it with `msis-bench`",
            path.display()
        ));
    }
    Ok(())
}
