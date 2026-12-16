use std::fmt::Write as _;
use std::fs;
use std::path::Path;

use serde::{Deserialize, Serialize};

use crate::instance::SisInstance;
use crate::matrix::Matrix;
use crate::spec::ProblemSpec;
use crate::vectors::{FullVec, VerificationReport};

/// JSON-serializable export payload for external solvers (`fpylll` / `G6K` / `flatter` / Sage / C++).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ExportedChallenge {
    pub spec: ProblemSpec,
    /// Parity-check matrix `H` as `n` rows of length `m` (entries in `[0, q)`).
    pub parity_check_h: Vec<Vec<i64>>,
    /// Optional `m x m` row basis of `Lambda_q^perp(H)`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub qary_basis: Option<Vec<Vec<i64>>>,
    /// Optional Zone-1 row peel count `k1` when exporting a peeled Zone-2 sublattice.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub peel_k1: Option<usize>,
    /// Optional `k1 x (m - n)` peeled Zone-1 matrix `A_1` for lifting via `u = -A_1 z mod q`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub zone1_a1: Option<Vec<Vec<i64>>>,
    /// Optional `(m - k1) x (m - k1)` row basis of the peeled Zone-2 sublattice `Lambda_2`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub zone2_basis: Option<Vec<Vec<i64>>>,
}

/// Self-contained, independently verifiable benchmark certificate.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Certificate {
    pub spec: ProblemSpec,
    pub solver: String,
    pub solution: Option<FullVec>,
    pub verification: Option<VerificationReport>,
    pub wall_ms: u64,
    pub svp_calls: u64,
    pub max_blocksize_used: usize,
    pub notes: String,
}

/// External Zone-2 sieve pool dumped by `G6K`, `fpylll`, `flatter`, or another siever,
/// ready for direct ingestion by `msis-lattice` (`audit_sieve_pool` / `solve_from_pool`).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ExternalSievePool {
    /// Optional embedded `ProblemSpec` (allows self-contained `solve-pool` without `--id`/`--spec`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub spec: Option<ProblemSpec>,
    /// Number of Zone-1 rows peeled before sieving (`m2 = m - k1`).
    #[serde(default)]
    pub k1: usize,
    /// Sieve blocksize `beta_sub` (used as reference dimension for `p_cap(tau, beta_sub)`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub beta_sub: Option<usize>,
    /// Backend label, e.g. `"g6k-b60"`, `"fpylll-b32"`, `"fplll"`.
    #[serde(default)]
    pub backend: String,
    /// Optional reduced Zone-2 basis rows (enables leverage-score Royen diagnostics if present).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub reduced_basis: Option<Vec<Vec<i64>>>,
    /// Zone-2 lattice vectors `v in Lambda_2 subset Z^{m2}`.
    pub vectors: Vec<Vec<i64>>,
}

impl ExternalSievePool {
    /// Validate non-emptiness and uniform vector dimension `m2`.
    pub fn validate(&self) -> Result<usize, String> {
        if self.vectors.is_empty() {
            return Err("external sieve pool contains zero vectors".into());
        }
        let dim = self.vectors[0].len();
        if dim == 0 {
            return Err("external sieve pool vectors have zero dimension".into());
        }
        for (i, v) in self.vectors.iter().enumerate() {
            if v.len() != dim {
                return Err(format!(
                    "ragged sieve pool: vector {i} has length {}, expected {dim}",
                    v.len()
                ));
            }
        }
        if let Some(ref basis) = self.reduced_basis {
            for (i, row) in basis.iter().enumerate() {
                if row.len() != dim {
                    return Err(format!(
                        "ragged reduced_basis in sieve pool: row {i} has length {}, expected {dim}",
                        row.len()
                    ));
                }
            }
        }
        Ok(dim)
    }
}

/// Parse an external sieve pool from either JSON (`ExternalSievePool`) or FPLLL matrix text.
pub fn read_sieve_pool_str(text: &str) -> Result<ExternalSievePool, String> {
    let trimmed = text.trim_start();
    let pool = if trimmed.starts_with('{') {
        serde_json::from_str::<ExternalSievePool>(trimmed)
            .map_err(|e| format!("invalid ExternalSievePool JSON: {e}"))?
    } else {
        let mat = read_fplll_matrix(trimmed)?;
        ExternalSievePool {
            spec: None,
            k1: 0,
            beta_sub: None,
            backend: "fplll".into(),
            reduced_basis: None,
            vectors: mat.to_rows(),
        }
    };
    pool.validate()?;
    Ok(pool)
}

/// Read an external sieve pool (JSON or `.fplll` vector list) from disk.
pub fn read_sieve_pool_file(path: &Path) -> Result<ExternalSievePool, String> {
    let text =
        fs::read_to_string(path).map_err(|e| format!("failed to read {}: {e}", path.display()))?;
    read_sieve_pool_str(&text)
}

/// Write an `ExternalSievePool` as pretty JSON to disk.
pub fn write_sieve_pool_json(path: &Path, pool: &ExternalSievePool) -> Result<(), String> {
    pool.validate()?;
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent)
                .map_err(|e| format!("failed to create directory {}: {e}", parent.display()))?;
        }
    }
    let json = serde_json::to_string_pretty(pool)
        .map_err(|e| format!("serialize ExternalSievePool: {e}"))?;
    fs::write(path, json).map_err(|e| format!("failed to write {}: {e}", path.display()))
}

/// Canonical submission for an open `challenges/ladder.toml` rung.
///
/// Deliberately omits `spec` parameters: verification always regenerates the instance
/// strictly from the canonical `ladder.toml` using `challenge_id`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ChallengeSubmission {
    pub challenge_id: String,
    pub author: String,
    /// Submission date in `YYYY-MM-DD` format.
    pub date: String,
    /// Solver / algorithm name (e.g., `"passive-split-sieve"`, `"g6k-b64 + active-lsh"`).
    pub solver: String,
    /// Whether the attack exploited negacyclic / ring-automorphism structure (`Aut(R)`).
    #[serde(default)]
    pub uses_ring_structure: bool,
    /// Public repository, commit, or paper URL backing the implementation.
    #[serde(default)]
    pub code_url: String,
    /// Exact CLI or script command to reproduce the result.
    #[serde(default)]
    pub repro_command: String,
    /// Maximum BKZ / sieve blocksize used (optional).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub blocksize_used: Option<usize>,
    /// Reported wall-clock seconds (optional).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub wall_seconds: Option<f64>,
    /// Hardware description (optional).
    #[serde(default)]
    pub hardware: String,
    #[serde(default)]
    pub notes: String,
    /// Candidate witness vector `x in Z^m` checked in exact 128-bit arithmetic.
    pub vector: Vec<i64>,
}

impl ChallengeSubmission {
    /// Enforce required attribution and open-science reproducibility metadata.
    pub fn validate_metadata(&self) -> Result<(), String> {
        if self.challenge_id.trim().is_empty() {
            return Err("submission missing non-empty `challenge_id`".into());
        }
        if self.author.trim().is_empty() {
            return Err(format!("{}: missing non-empty `author`", self.challenge_id));
        }
        if self.date.trim().is_empty() {
            return Err(format!("{}: missing non-empty `date`", self.challenge_id));
        }
        if self.solver.trim().is_empty() {
            return Err(format!("{}: missing non-empty `solver`", self.challenge_id));
        }
        if self.code_url.trim().is_empty() && self.repro_command.trim().is_empty() {
            return Err(format!(
                "{}: open-science rule requires at least one of `code_url` or `repro_command`",
                self.challenge_id
            ));
        }
        if self.vector.is_empty() {
            return Err(format!("{}: `vector` cannot be empty", self.challenge_id));
        }
        Ok(())
    }
}

/// Read a single `ChallengeSubmission` JSON file from disk and validate its metadata.
pub fn read_challenge_submission_file(path: &Path) -> Result<ChallengeSubmission, String> {
    let text =
        fs::read_to_string(path).map_err(|e| format!("failed to read {}: {e}", path.display()))?;
    let sub: ChallengeSubmission = serde_json::from_str(&text).map_err(|e| {
        format!(
            "invalid ChallengeSubmission JSON in {}: {e}",
            path.display()
        )
    })?;
    sub.validate_metadata()?;
    Ok(sub)
}

/// Read all `*.json` challenge submissions in `dir` in deterministic filename order.
pub fn read_challenge_submissions_dir(
    dir: &Path,
) -> Result<Vec<(String, ChallengeSubmission)>, String> {
    if !dir.exists() {
        return Ok(Vec::new());
    }
    if !dir.is_dir() {
        return Err(format!(
            "submissions path is not a directory: {}",
            dir.display()
        ));
    }
    let mut files = Vec::new();
    let entries = fs::read_dir(dir)
        .map_err(|e| format!("failed to read directory {}: {e}", dir.display()))?;
    for entry in entries {
        let entry = entry.map_err(|e| format!("directory entry error: {e}"))?;
        let p = entry.path();
        if p.is_file() && p.extension().and_then(|s| s.to_str()) == Some("json") {
            files.push(p);
        }
    }
    files.sort();
    let mut out = Vec::with_capacity(files.len());
    for file in files {
        let fname = file
            .file_name()
            .and_then(|s| s.to_str())
            .unwrap_or("unknown.json")
            .to_string();
        let sub = read_challenge_submission_file(&file)?;
        out.push((fname, sub));
    }
    Ok(out)
}

/// Export an instance to pretty JSON, optionally attaching a peeled Zone-2 sublattice (`peel_k1`).
pub fn export_json(inst: &SisInstance, include_basis: bool, peel_k1: Option<usize>) -> String {
    let spec = inst.spec();
    let a_cols = spec.a_cols();
    let parity_check_h = inst.h().to_rows();
    let (qary_basis, zone1_a1, zone2_basis) = match peel_k1 {
        Some(k1) if k1 > 0 => {
            let a1: Vec<Vec<i64>> = (0..k1)
                .map(|r| inst.h().row(r)[..a_cols].to_vec())
                .collect();
            let z2 = include_basis.then(|| inst.zone2_lattice_basis(k1).to_rows());
            (None, Some(a1), z2)
        }
        _ => (
            include_basis.then(|| inst.qary_lattice_basis(None).to_rows()),
            None,
            None,
        ),
    };
    let payload = ExportedChallenge {
        spec: spec.clone(),
        parity_check_h,
        qary_basis,
        peel_k1: peel_k1.filter(|&k| k > 0),
        zone1_a1,
        zone2_basis,
    };
    serde_json::to_string_pretty(&payload).expect("serialize exported challenge")
}

/// Format a dense integer row-basis `Matrix<i64>` in standard FPLLL / `fpylll` text format
/// (`[[a11 a12 ...]\n[a21 a22 ...]\n]`), directly loadable via `IntegerMatrix.from_file(...)`.
pub fn write_fplll_matrix(basis: &Matrix<i64>) -> String {
    let mut out = String::new();
    out.push('[');
    for (i, row) in basis.row_iter().enumerate() {
        out.push('[');
        for (j, &val) in row.iter().enumerate() {
            if j > 0 {
                out.push(' ');
            }
            let _ = write!(out, "{val}");
        }
        out.push(']');
        if i + 1 < basis.rows() {
            out.push('\n');
        }
    }
    out.push_str("]\n");
    out
}

/// Parse a standard FPLLL / `fpylll` / `flatter` / G6K integer matrix text file back into `Matrix<i64>`.
///
/// Accepts `[[a11 a12 ...]\n[a21 a22 ...]\n]` with arbitrary whitespace or optional commas.
pub fn read_fplll_matrix(text: &str) -> Result<Matrix<i64>, String> {
    let mut rows: Vec<Vec<i64>> = Vec::new();
    let mut cur: Option<Vec<i64>> = None;
    let mut tok = String::new();
    let mut depth = 0usize;

    let flush_tok = |tok: &mut String, cur: &mut Option<Vec<i64>>| -> Result<(), String> {
        if tok.is_empty() {
            return Ok(());
        }
        let val: i64 = tok
            .parse()
            .map_err(|e| format!("invalid integer '{tok}' in FPLLL matrix: {e}"))?;
        tok.clear();
        cur.as_mut()
            .ok_or_else(|| "integer found outside matrix row".to_string())?
            .push(val);
        Ok(())
    };

    for ch in text.chars() {
        match ch {
            '[' => {
                depth += 1;
                if depth == 2 {
                    cur = Some(Vec::new());
                } else if depth > 2 {
                    return Err("FPLLL matrix nesting depth exceeds 2".into());
                }
            }
            ']' => {
                flush_tok(&mut tok, &mut cur)?;
                if depth == 2 {
                    if let Some(row) = cur.take() {
                        rows.push(row);
                    }
                }
                depth = depth
                    .checked_sub(1)
                    .ok_or_else(|| "unmatched ']' in FPLLL matrix".to_string())?;
            }
            c if c.is_ascii_digit() || c == '-' || c == '+' => {
                tok.push(c);
            }
            c if c.is_whitespace() || c == ',' => {
                flush_tok(&mut tok, &mut cur)?;
            }
            other => {
                return Err(format!("unexpected character '{other}' in FPLLL matrix"));
            }
        }
    }

    if depth != 0 {
        return Err("unclosed '[' in FPLLL matrix".into());
    }
    if rows.is_empty() {
        return Err("empty FPLLL matrix".into());
    }
    let cols = rows[0].len();
    if cols == 0 {
        return Err("zero-column row in FPLLL matrix".into());
    }
    for (i, r) in rows.iter().enumerate() {
        if r.len() != cols {
            return Err(format!(
                "ragged FPLLL matrix: row {i} has {} cols, expected {cols}",
                r.len()
            ));
        }
    }
    Ok(Matrix::from_rows(&rows))
}

/// Read an FPLLL basis directly from disk (e.g. output of `G6K`, `fpylll`, or `flatter`).
pub fn read_fplll_file(path: &Path) -> Result<Matrix<i64>, String> {
    let text =
        fs::read_to_string(path).map_err(|e| format!("failed to read {}: {e}", path.display()))?;
    read_fplll_matrix(&text)
}

/// Export the full `m x m` `q`-ary lattice basis `Lambda_q^perp(H)` in FPLLL format.
pub fn export_fplll_basis(inst: &SisInstance, sub_m: Option<usize>) -> String {
    let basis = inst.qary_lattice_basis(sub_m);
    write_fplll_matrix(&basis)
}

/// Export the `(m - k1) x (m - k1)` peeled Zone-2 sublattice basis `Lambda_2` in FPLLL format.
pub fn export_fplll_zone2_basis(inst: &SisInstance, k1: usize) -> String {
    let basis = inst.zone2_lattice_basis(k1);
    write_fplll_matrix(&basis)
}
