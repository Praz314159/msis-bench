use std::path::PathBuf;
use std::time::{Duration, Instant};

use msis_model::{linf_norm, read_fplll_file, Matrix, SisInstance};

use crate::flatter::flatter_bkz_reduce;
use crate::gso::GsoState;

/// Parameters controlling pure-Rust progressive `BKZ-beta` reduction.
#[derive(Debug, Clone)]
pub struct BkzParams {
    pub delta: f64,
    pub max_blocksize: usize,
    pub max_tours_per_beta: usize,
    pub max_enum_nodes: u64,
    pub time_budget_ms: u64,
    /// Optional target `l_infty` norm for early termination.
    pub target_s: Option<i64>,
    /// Optional modulus `q` so early-stop checks ignore trivial `q Z^m` basis rows.
    pub q_modulus: Option<i64>,
}

impl Default for BkzParams {
    fn default() -> Self {
        Self {
            delta: 0.99,
            max_blocksize: 20,
            max_tours_per_beta: 6,
            max_enum_nodes: 2_000_000,
            time_budget_ms: 15_000,
            target_s: None,
            q_modulus: None,
        }
    }
}

/// Telemetry returned by `bkz_reduce`.
#[derive(Debug, Clone, Default)]
pub struct BkzReport {
    pub svp_calls: u64,
    pub tours: u64,
    pub max_beta_reached: usize,
    pub best_linf: i64,
    pub best_vec: Option<Vec<i64>>,
    pub hit_target: bool,
    pub wall_ms: u64,
}

/// Pluggable source of a reduced lattice basis for the empirical audit engine:
/// either reduce in-process via pure-Rust BKZ or import an external `.fplll` basis
/// produced by `G6K`, `fpylll`, or `flatter`.
#[derive(Debug, Clone)]
pub enum BasisSource {
    BkzReduce(BkzParams),
    ExternalFplll(PathBuf),
    Precomputed(Matrix<i64>),
}

impl BasisSource {
    /// Materialize a fresh, drift-free `GsoState` from this source.
    pub fn materialize(
        &self,
        inst: &SisInstance,
        peel_k1: Option<usize>,
    ) -> Result<(GsoState, BkzReport), String> {
        match self {
            Self::BkzReduce(params) => {
                let basis = match peel_k1 {
                    Some(k1) if k1 > 0 => inst.zone2_lattice_basis(k1),
                    _ => inst.qary_lattice_basis(None),
                };
                let mut gso = GsoState::new(basis, None);
                let rep = bkz_reduce(&mut gso, params);
                gso.recompute_from(0);
                Ok((gso, rep))
            }
            Self::ExternalFplll(path) => {
                let basis = read_fplll_file(path)?;
                let expected = inst.spec().m() - peel_k1.unwrap_or(0);
                if basis.cols() != expected {
                    return Err(format!(
                        "imported FPLLL basis has {} columns, expected {expected}",
                        basis.cols()
                    ));
                }
                let gso = GsoState::new(basis, None);
                Ok((gso, BkzReport::default()))
            }
            Self::Precomputed(mat) => Ok((GsoState::new(mat.clone(), None), BkzReport::default())),
        }
    }
}

/// Standard LLL reduction on `gso`.
pub fn lll_reduce(
    gso: &mut GsoState,
    delta: f64,
    start_k: usize,
    deadline: Option<Instant>,
    target_s: Option<i64>,
    best_linf: &mut i64,
    best_vec: &mut Option<Vec<i64>>,
) -> bool {
    let n = gso.n_vecs;
    if n <= 1 {
        return false;
    }
    let mut k = start_k.max(1);
    let mut swaps = 0usize;

    for row in gso.basis.row_iter() {
        let li = linf_norm(row);
        if li > 0 && li < *best_linf {
            *best_linf = li;
            *best_vec = Some(row.to_vec());
            if let Some(s) = target_s {
                if li <= s {
                    return true;
                }
            }
        }
    }

    while k < n {
        if let Some(dl) = deadline {
            if Instant::now() >= dl {
                return false;
            }
        }
        gso.size_reduce_row(k);
        let li = linf_norm(gso.basis.row(k));
        if li > 0 && li < *best_linf {
            *best_linf = li;
            *best_vec = Some(gso.basis.row(k).to_vec());
            if let Some(s) = target_s {
                if li <= s {
                    return true;
                }
            }
        }

        let mu_k_km1 = *gso.mu.get(k, k - 1);
        let lhs = gso.b_norm_sq[k] + mu_k_km1 * mu_k_km1 * gso.b_norm_sq[k - 1];
        let rhs = delta * gso.b_norm_sq[k - 1];

        if lhs < rhs - 1e-12 {
            gso.swap_rows_fast(k);
            swaps += 1;
            if swaps.is_multiple_of(4096) {
                gso.recompute_from(0);
            }
            if k > 1 {
                k -= 1;
            }
        } else {
            k += 1;
        }
    }
    if swaps > 0 {
        gso.recompute_from(0);
    }
    false
}

/// Exact Schnorr-Euchner enumeration on projected sub-block `[block_start, block_end)`.
fn schnorr_euchner_enum(
    gso: &GsoState,
    block_start: usize,
    block_end: usize,
    max_nodes: u64,
    deadline: Option<Instant>,
) -> Option<(Vec<i64>, f64)> {
    let len = block_end - block_start;
    if len <= 1 {
        return None;
    }

    let mut b_sq = vec![0.0f64; len];
    let mut mu = Matrix::zeros(len, len);
    for i in 0..len {
        b_sq[i] = gso.b_norm_sq[block_start + i];
        let src = gso.mu.row(block_start + i);
        let dst = mu.row_mut(i);
        dst[..i].copy_from_slice(&src[block_start..(block_start + i)]);
    }

    let mut best_rho = 0.999_999 * b_sq[0];
    let mut best_x: Option<Vec<i64>> = None;

    let mut prune_bounds = vec![1.0f64; len];
    if len >= 20 {
        for (k, pb) in prune_bounds.iter_mut().enumerate() {
            let depth = (len - k) as f64 / (len as f64);
            *pb = (0.35 + 0.65 * depth.powf(0.75)).min(1.0);
        }
    }

    let mut rho = vec![0.0f64; len + 1];
    let mut v = vec![0i64; len];
    let mut c = vec![0.0f64; len];
    let mut w = vec![0i64; len];
    let mut last_nonzero = 0usize;

    v[0] = 1;
    let mut k = 0usize;
    let mut nodes = 0u64;

    loop {
        nodes += 1;
        if nodes >= max_nodes {
            break;
        }
        if nodes & 4095 == 0 {
            if let Some(dl) = deadline {
                if Instant::now() >= dl {
                    break;
                }
            }
        }

        let diff = (v[k] as f64) - c[k];
        rho[k] = rho[k + 1] + diff * diff * b_sq[k];

        if rho[k] < best_rho * prune_bounds[k] {
            if k == 0 {
                if last_nonzero > 0 || v[0].abs() > 1 {
                    best_rho = rho[0];
                    best_x = Some(v.clone());
                }
                if (v[0] as f64) > c[0] {
                    v[0] -= w[0];
                } else {
                    v[0] += w[0];
                }
                w[0] += 1;
            } else {
                k -= 1;
                let mut center = 0.0f64;
                for (i, &vi) in v.iter().enumerate().take(len).skip(k + 1) {
                    center -= (vi as f64) * (*mu.get(i, k));
                }
                c[k] = center;
                v[k] = center.round() as i64;
                w[k] = 1;
            }
        } else {
            k += 1;
            if k == len {
                break;
            }
            if k >= last_nonzero {
                last_nonzero = k;
                v[k] += 1;
            } else {
                let step = w[k];
                if (v[k] as f64) > c[k] {
                    v[k] -= step;
                } else {
                    v[k] += step;
                }
                w[k] += 1;
            }
        }
    }

    best_x.map(|x| (x, best_rho))
}

fn insert_short_vector(gso: &mut GsoState, block_start: usize, coeffs: &[i64], delta: f64) {
    let dim = gso.dim;
    let mut new_vec = vec![0i64; dim];
    for (i, &ci) in coeffs.iter().enumerate() {
        if ci != 0 {
            let row = gso.basis.row(block_start + i);
            for d in 0..dim {
                new_vec[d] = new_vec[d].saturating_add(ci.saturating_mul(row[d]));
            }
        }
    }
    if linf_norm(&new_vec) == 0 {
        return;
    }

    if let Some((pos, _)) = coeffs.iter().enumerate().rev().find(|(_, &c)| c.abs() == 1) {
        let replace_idx = block_start + pos;
        gso.basis.row_mut(replace_idx).copy_from_slice(&new_vec);
        for i in (block_start..replace_idx).rev() {
            gso.basis.swap_rows(i, i + 1);
        }
        gso.recompute_from(block_start);
        return;
    }

    let mut ext_rows = gso.basis.to_rows();
    ext_rows.insert(block_start, new_vec);
    let mut ext_gso = GsoState::new(Matrix::from_rows(&ext_rows), Some(gso.weights.clone()));
    let mut dummy_best = i64::MAX;
    let mut dummy_vec = None;
    lll_reduce(
        &mut ext_gso,
        delta,
        block_start.max(1),
        None,
        None,
        &mut dummy_best,
        &mut dummy_vec,
    );

    let mut kept = Vec::with_capacity(gso.n_vecs);
    let mut dropped = false;
    for row in ext_gso.basis.row_iter() {
        if !dropped && linf_norm(row) == 0 {
            dropped = true;
            continue;
        }
        kept.push(row.to_vec());
    }
    if kept.len() == gso.n_vecs {
        gso.basis = Matrix::from_rows(&kept);
        gso.recompute_from(0);
    }
}

/// Progressive `BKZ-beta` reduction on `gso`.
///
/// Automatically dispatches to the `R`-matrix Givens/Householder Block-LLL/BKZ engine
/// (`flatter_bkz_reduce`) on unweighted high-dimensional (`n >= 192`) or high-blocksize
/// (`max_blocksize >= 24`) lattices for 20x-40x faster, `i128` overflow-safe reduction.
pub fn bkz_reduce(gso: &mut GsoState, params: &BkzParams) -> BkzReport {
    let is_euclidean = gso.weights.iter().all(|&w| (w - 1.0).abs() <= 1e-12);
    if is_euclidean && (gso.n_vecs >= 192 || params.max_blocksize >= 24) {
        return flatter_bkz_reduce(gso, params);
    }

    let t0 = Instant::now();
    let deadline = Some(t0 + Duration::from_millis(params.time_budget_ms));
    let mut report = BkzReport {
        best_linf: i64::MAX,
        ..Default::default()
    };

    if lll_reduce(
        gso,
        params.delta,
        1,
        deadline,
        params.target_s,
        &mut report.best_linf,
        &mut report.best_vec,
    ) {
        report.hit_target = true;
        report.max_beta_reached = 2;
        report.wall_ms = t0.elapsed().as_millis() as u64;
        return report;
    }
    report.max_beta_reached = 2;

    if params.max_blocksize <= 2 {
        report.wall_ms = t0.elapsed().as_millis() as u64;
        return report;
    }

    let mut betas = Vec::new();
    let mut b = 10usize.min(params.max_blocksize);
    while b < params.max_blocksize {
        betas.push(b);
        b = (b + 4).min(params.max_blocksize);
    }
    if betas.last().copied() != Some(params.max_blocksize) {
        betas.push(params.max_blocksize);
    }

    let n = gso.n_vecs;
    for &beta in &betas {
        if let Some(dl) = deadline {
            if Instant::now() >= dl {
                break;
            }
        }
        report.max_beta_reached = beta;

        for _tour in 0..params.max_tours_per_beta {
            report.tours += 1;
            let mut tour_changed = false;

            for k in 0..(n.saturating_sub(1)) {
                if let Some(dl) = deadline {
                    if Instant::now() >= dl {
                        report.wall_ms = t0.elapsed().as_millis() as u64;
                        return report;
                    }
                }
                let block_end = (k + beta).min(n);
                if block_end - k <= 2 {
                    continue;
                }
                report.svp_calls += 1;
                if let Some((coeffs, _rho)) =
                    schnorr_euchner_enum(gso, k, block_end, params.max_enum_nodes, deadline)
                {
                    tour_changed = true;
                    insert_short_vector(gso, k, &coeffs, params.delta);
                    if lll_reduce(
                        gso,
                        params.delta,
                        k.max(1),
                        deadline,
                        params.target_s,
                        &mut report.best_linf,
                        &mut report.best_vec,
                    ) {
                        report.hit_target = true;
                        report.wall_ms = t0.elapsed().as_millis() as u64;
                        return report;
                    }
                }
            }
            if !tour_changed {
                break;
            }
        }
    }

    report.wall_ms = t0.elapsed().as_millis() as u64;
    report
}
