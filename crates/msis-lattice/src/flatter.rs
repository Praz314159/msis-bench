use std::time::{Duration, Instant};

use msis_model::Matrix;

use crate::bkz::{BkzParams, BkzReport};
use crate::enumeration::{enumerate_svp_block, SvpEnumConfig};
use crate::gso::GsoState;

/// Local LLL parameters inside a single `W x W` lower-triangular `R`-matrix window.
#[derive(Clone, Copy)]
struct LocalLllCfg {
    w: usize,
    start_k: usize,
    end_k: usize,
    delta: f64,
    u_limit: i128,
    deadline: Instant,
}

/// Configuration for reducing a single `W x W` lower-triangular `R`-matrix window.
struct WindowSpec {
    start: usize,
    end: usize,
    delta: f64,
    bkz_beta: usize,
    bkz_tours: usize,
    max_nodes: u64,
    deadline: Instant,
}

/// Configuration for one bidirectional overlapping window sweep across the full basis.
struct BidirectionalSweepCfg {
    win: usize,
    stride: usize,
    delta: f64,
    bkz_beta: usize,
    fwd_tours: usize,
    bwd_tours: usize,
    max_nodes: u64,
    refresh_qr_after_bwd: bool,
    deadline: Instant,
}

/// Flatter-inspired `R`-matrix Givens/Householder Block-LLL and Block-BKZ engine.
///
/// Works on L1-cache-resident `W x W` lower-triangular subblocks `R[a..b, a..b]` of the
/// thin QR factorization `B = R Q`, accumulating exact `i128` unimodular transformations
/// `U` (`det(U) = +-1`) and applying `B[a..b] <- U * B[a..b]` only once per window.
///
/// Compared to ambient-basis LLL/BKZ, this avoids `O(m)` integer updates on every swap,
/// keeps `2x2` orthogonal reflections backward-stable even on 23-bit FIPS 204 moduli
/// (`q = 8,380,417`), and rejects any transform that would exceed `i64` basis bounds.
pub struct FlatterBkz {
    pub n: usize,
    pub dim: usize,
    basis: Vec<i128>,
    q_mat: Vec<f64>,
    r_mat: Vec<f64>,
}

impl FlatterBkz {
    /// Initialize exact `i128` basis and thin QR factorization `B = R Q`.
    pub fn from_matrix(mat: &Matrix<i64>) -> Self {
        let n = mat.rows();
        let dim = mat.cols();
        let mut basis = vec![0i128; n * dim];
        for i in 0..n {
            let src = mat.row(i);
            let dst = &mut basis[i * dim..(i + 1) * dim];
            for (d, &s) in dst.iter_mut().zip(src.iter()) {
                *d = i128::from(s);
            }
        }
        let mut st = Self {
            n,
            dim,
            basis,
            q_mat: vec![0.0; n * dim],
            r_mat: vec![0.0; n * n],
        };
        st.recompute_qr_range(0, n);
        st
    }

    /// Leading Gram-Schmidt norm `||b_0||_2 = R[0, 0]`.
    pub fn b0_norm(&self) -> f64 {
        if self.n == 0 {
            0.0
        } else {
            self.r_mat[0]
        }
    }

    /// Recompute exact 2-pass modified Gram-Schmidt QR (`B = R Q`) for rows `start..end`.
    pub fn recompute_qr_range(&mut self, start: usize, end: usize) {
        let end = end.min(self.n);
        let dim = self.dim;
        let n = self.n;
        let mut v = vec![0.0f64; dim];
        for i in start..end {
            let bi = &self.basis[i * dim..(i + 1) * dim];
            for (vc, &bc) in v.iter_mut().zip(bi.iter()) {
                *vc = bc as f64;
            }
            let r_row = &mut self.r_mat[i * n..(i + 1) * n];
            r_row[i..n].fill(0.0);

            for (j, rj) in r_row.iter_mut().enumerate().take(i) {
                let qj = &self.q_mat[j * dim..(j + 1) * dim];
                let dot: f64 = v.iter().zip(qj.iter()).map(|(&a, &b)| a * b).sum();
                *rj = dot;
                for (vc, &qjc) in v.iter_mut().zip(qj.iter()) {
                    *vc -= dot * qjc;
                }
            }
            // Second orthogonalization pass eliminates cancellation on 23-bit moduli.
            for (j, rj) in r_row.iter_mut().enumerate().take(i) {
                let qj = &self.q_mat[j * dim..(j + 1) * dim];
                let dot: f64 = v.iter().zip(qj.iter()).map(|(&a, &b)| a * b).sum();
                if dot.abs() > 1e-13 {
                    *rj += dot;
                    for (vc, &qjc) in v.iter_mut().zip(qj.iter()) {
                        *vc -= dot * qjc;
                    }
                }
            }

            let norm = v.iter().map(|&x| x * x).sum::<f64>().sqrt();
            r_row[i] = norm;
            let qi = &mut self.q_mat[i * dim..(i + 1) * dim];
            if norm > 1e-12 {
                let inv = 1.0 / norm;
                for (qic, &vc) in qi.iter_mut().zip(v.iter()) {
                    *qic = vc * inv;
                }
            } else {
                qi.fill(0.0);
            }
        }
    }

    /// Size-reduce ambient rows `start..end` against all earlier rows `0..i` using `R`.
    /// Runs up to 2 inner passes per row when a large `i128` entry exceeds 53-bit `f64`
    /// precision, using an upfront magnitude guard to keep the common path vectorizable.
    fn size_reduce_ambient(&mut self, start: usize, end: usize) {
        const FAST_Q_LIMIT: i128 = 1_000_000_000_000_000; // 1e15
        const FAST_B_LIMIT: i128 = 100_000_000_000_000_000_000; // 1e20 (1e15 * 1e20 = 1e35 << i128::MAX)

        let end = end.min(self.n);
        let n = self.n;
        let dim = self.dim;
        let mut scratch = vec![0i128; dim];
        for i in start.max(1)..end {
            let mut modified = false;
            for j in (0..i).rev() {
                let rjj = self.r_mat[j * n + j];
                if rjj <= 1e-12 {
                    continue;
                }
                let m = self.r_mat[i * n + j] / rjj;
                if m.abs() > 0.501 {
                    let qf_raw = m.round();
                    if !qf_raw.is_finite() || qf_raw.abs() > 1e28 {
                        continue;
                    }
                    let q_int = qf_raw as i128;
                    if q_int != 0 {
                        let (lo_b, hi_b) = self.basis.split_at_mut(i * dim);
                        let bj = &lo_b[j * dim..(j + 1) * dim];
                        let bi = &mut hi_b[0..dim];
                        let max_b = bi
                            .iter()
                            .chain(bj.iter())
                            .fold(0i128, |acc, &x| acc.max(x.saturating_abs()));
                        if q_int.abs() <= FAST_Q_LIMIT && max_b <= FAST_B_LIMIT {
                            if q_int == 1 {
                                for (bc, &bjc) in bi.iter_mut().zip(bj.iter()) {
                                    *bc -= bjc;
                                }
                            } else if q_int == -1 {
                                for (bc, &bjc) in bi.iter_mut().zip(bj.iter()) {
                                    *bc += bjc;
                                }
                            } else {
                                for (bc, &bjc) in bi.iter_mut().zip(bj.iter()) {
                                    *bc -= q_int * bjc;
                                }
                            }
                        } else {
                            let mut valid = true;
                            for (sc, (&bc, &bjc)) in
                                scratch.iter_mut().zip(bi.iter().zip(bj.iter()))
                            {
                                let Some(prod) = q_int.checked_mul(bjc) else {
                                    valid = false;
                                    break;
                                };
                                let Some(val) = bc.checked_sub(prod) else {
                                    valid = false;
                                    break;
                                };
                                *sc = val;
                            }
                            if !valid {
                                continue;
                            }
                            bi.copy_from_slice(&scratch);
                        }
                        modified = true;

                        let qf = q_int as f64;
                        let (lo_r, hi_r) = self.r_mat.split_at_mut(i * n);
                        let rj = &lo_r[j * n..(j + 1) * n];
                        let ri = &mut hi_r[0..n];
                        for l in 0..=j {
                            ri[l] -= qf * rj[l];
                        }
                    }
                }
            }
            if modified {
                self.recompute_qr_range(i, i + 1);
            }
        }
    }

    /// Reduce a single L1-cached `W x W` lower-triangular `R`-matrix window and apply its
    /// exact unimodular transform `U` (`det(U) = +-1`) back to `basis[a..b]`.
    /// Returns `(swaps, svp_calls)`.
    fn reduce_window(&mut self, spec: &WindowSpec) -> (usize, u64) {
        let a = spec.start;
        let b = spec.end.min(self.n);
        if b <= a + 1 {
            return (0, 0);
        }
        let w = b - a;
        let n = self.n;
        let dim = self.dim;

        let mut r_loc = vec![0.0f64; w * w];
        for i in 0..w {
            let src = &self.r_mat[(a + i) * n + a..(a + i) * n + a + i + 1];
            r_loc[i * w..i * w + i + 1].copy_from_slice(src);
        }
        let mut u = vec![0i128; w * w];
        for i in 0..w {
            u[i * w + i] = 1;
        }
        let mut scratch_u = vec![0i128; w];

        const U_LIMIT: i128 = 1_000_000_000_000;
        let mut total_swaps = 0usize;
        let mut svp_calls = 0u64;

        let (sw0, ok) = run_local_lll(
            &mut r_loc,
            &mut u,
            &mut scratch_u,
            LocalLllCfg {
                w,
                start_k: 1,
                end_k: w,
                delta: spec.delta,
                u_limit: U_LIMIT,
                deadline: spec.deadline,
            },
        );
        total_swaps += sw0;

        if ok && spec.bkz_beta > 2 && Instant::now() < spec.deadline {
            'tours: for _tour in 0..spec.bkz_tours {
                let mut changed = false;
                for k in 0..w.saturating_sub(2) {
                    if Instant::now() >= spec.deadline {
                        break 'tours;
                    }
                    let bend = (k + spec.bkz_beta).min(w);
                    let len = bend - k;
                    if len <= 2 {
                        continue;
                    }
                    let mut b_sq = vec![0.0f64; len];
                    let mut mu = vec![0.0f64; len * len];
                    let mut max_mu = 0.0f64;
                    let mut min_bsq = f64::INFINITY;
                    for i in 0..len {
                        let diag = r_loc[(k + i) * w + (k + i)];
                        let bs = diag * diag;
                        b_sq[i] = bs;
                        if bs < min_bsq {
                            min_bsq = bs;
                        }
                        for j in 0..i {
                            let dj = r_loc[(k + j) * w + (k + j)];
                            let m = if dj > 1e-12 {
                                r_loc[(k + i) * w + (k + j)] / dj
                            } else {
                                0.0
                            };
                            mu[i * len + j] = m;
                            if m.abs() > max_mu {
                                max_mu = m.abs();
                            }
                        }
                    }
                    if max_mu < 1e-9 && min_bsq >= b_sq[0] * 0.999_999 {
                        continue;
                    }
                    svp_calls += 1;
                    let enum_cfg = SvpEnumConfig {
                        max_nodes: spec.max_nodes,
                        deadline: Some(spec.deadline),
                        init_radius_factor: 0.999_99,
                        prune_min_len: 22,
                        prune_floor: 0.30,
                        prune_exp: 0.80,
                    };
                    if let Some((coeffs, _)) = enumerate_svp_block(&b_sq, &mu, len, &enum_cfg) {
                        if let Some((pos, _)) =
                            coeffs.iter().enumerate().rev().find(|(_, &c)| c.abs() == 1)
                        {
                            scratch_u.fill(0);
                            let mut new_r = vec![0.0f64; w];
                            let mut overflow = false;
                            'acc: for (i, &ci) in coeffs.iter().enumerate() {
                                if ci != 0 {
                                    let ci128 = i128::from(ci);
                                    let cf = ci as f64;
                                    let row_u = &u[(k + i) * w..(k + i + 1) * w];
                                    let row_r = &r_loc[(k + i) * w..(k + i + 1) * w];
                                    for c in 0..w {
                                        let Some(prod) = ci128.checked_mul(row_u[c]) else {
                                            overflow = true;
                                            break 'acc;
                                        };
                                        let Some(sum) = scratch_u[c].checked_add(prod) else {
                                            overflow = true;
                                            break 'acc;
                                        };
                                        if sum.abs() > U_LIMIT {
                                            overflow = true;
                                            break 'acc;
                                        }
                                        scratch_u[c] = sum;
                                        new_r[c] += cf * row_r[c];
                                    }
                                }
                            }
                            if overflow {
                                break 'tours;
                            }
                            let rep = k + pos;
                            u[rep * w..(rep + 1) * w].copy_from_slice(&scratch_u);
                            r_loc[rep * w..(rep + 1) * w].copy_from_slice(&new_r);
                            for i in (k..rep).rev() {
                                let (lo_u, hi_u) = u.split_at_mut((i + 1) * w);
                                lo_u[i * w..(i + 1) * w].swap_with_slice(&mut hi_u[0..w]);
                                let (lo_r, hi_r) = r_loc.split_at_mut((i + 1) * w);
                                lo_r[i * w..(i + 1) * w].swap_with_slice(&mut hi_r[0..w]);
                            }
                            retriangularize_block(&mut r_loc, w, k, rep + 1);
                            changed = true;
                            total_swaps += 1;
                            let (sw_l, ok_l) = run_local_lll(
                                &mut r_loc,
                                &mut u,
                                &mut scratch_u,
                                LocalLllCfg {
                                    w,
                                    start_k: k.max(1),
                                    end_k: (bend + 1).min(w),
                                    delta: spec.delta,
                                    u_limit: U_LIMIT,
                                    deadline: spec.deadline,
                                },
                            );
                            total_swaps += sw_l;
                            if !ok_l {
                                break 'tours;
                            }
                        }
                    }
                }
                if !changed {
                    break;
                }
            }
        }

        if total_swaps == 0 {
            return (0, svp_calls);
        }

        // Apply U * B[a..b]. Since |U[i, k]| <= U_LIMIT (1e12) and w <= 128, an upfront
        // O(w * dim) max-entry bound <= 1e22 guarantees |sum U[i,k] * B[a+k, c]| <= 1.28e36 << i128::MAX,
        // preserving full SIMD speed while falling back to checked i128 if entries grow huge.
        const FAST_WIN_BASIS_LIMIT: i128 = 10_000_000_000_000_000_000_000; // 1e22
        let max_win_abs = self.basis[a * dim..b * dim]
            .iter()
            .fold(0i128, |acc, &x| acc.max(x.saturating_abs()));
        let mut new_rows = vec![0i128; w * dim];
        if max_win_abs <= FAST_WIN_BASIS_LIMIT && w <= 256 {
            for i in 0..w {
                let dst = &mut new_rows[i * dim..(i + 1) * dim];
                let ui = &u[i * w..(i + 1) * w];
                for (k, &coeff) in ui.iter().enumerate() {
                    if coeff != 0 {
                        let src = &self.basis[(a + k) * dim..(a + k + 1) * dim];
                        if coeff == 1 {
                            for (d, &s) in dst.iter_mut().zip(src.iter()) {
                                *d += s;
                            }
                        } else if coeff == -1 {
                            for (d, &s) in dst.iter_mut().zip(src.iter()) {
                                *d -= s;
                            }
                        } else {
                            for (d, &s) in dst.iter_mut().zip(src.iter()) {
                                *d += coeff * s;
                            }
                        }
                    }
                }
            }
        } else {
            for i in 0..w {
                let dst = &mut new_rows[i * dim..(i + 1) * dim];
                let ui = &u[i * w..(i + 1) * w];
                for (k, &coeff) in ui.iter().enumerate() {
                    if coeff != 0 {
                        let src = &self.basis[(a + k) * dim..(a + k + 1) * dim];
                        for (d, &s) in dst.iter_mut().zip(src.iter()) {
                            let Some(prod) = coeff.checked_mul(s) else {
                                return (0, svp_calls);
                            };
                            let Some(sum) = d.checked_add(prod) else {
                                return (0, svp_calls);
                            };
                            *d = sum;
                        }
                    }
                }
            }
        }
        self.basis[a * dim..b * dim].copy_from_slice(&new_rows);
        self.recompute_qr_range(a, b);
        self.size_reduce_ambient(a, b);
        (total_swaps, svp_calls)
    }

    /// Execute one forward + backward overlapping window sweep across the full basis.
    fn sweep_bidirectional(&mut self, cfg: &BidirectionalSweepCfg) -> (usize, u64) {
        let mut sweep_swaps = 0usize;
        let mut sweep_calls = 0u64;

        let mut a = 0usize;
        let fwd_limit = if cfg.bkz_beta > 2 {
            self.n.saturating_sub(2)
        } else {
            self.n.saturating_sub(1)
        };
        while a < fwd_limit {
            if Instant::now() >= cfg.deadline {
                break;
            }
            let b = (a + cfg.win).min(self.n);
            let (sw, calls) = self.reduce_window(&WindowSpec {
                start: a,
                end: b,
                delta: cfg.delta,
                bkz_beta: cfg.bkz_beta,
                bkz_tours: cfg.fwd_tours,
                max_nodes: cfg.max_nodes,
                deadline: cfg.deadline,
            });
            sweep_swaps += sw;
            sweep_calls += calls;
            if sw > 0 && b < self.n {
                self.recompute_qr_range(b, (b + cfg.stride).min(self.n));
            }
            if b == self.n {
                break;
            }
            a += cfg.stride;
        }
        self.recompute_qr_range(0, self.n);
        self.size_reduce_ambient(1, self.n);
        if cfg.refresh_qr_after_bwd {
            self.recompute_qr_range(0, self.n);
        }

        let mut b = self.n;
        let bwd_stop = if cfg.bkz_beta > 2 { 2 } else { 1 };
        while b > bwd_stop {
            if Instant::now() >= cfg.deadline {
                break;
            }
            let a = b.saturating_sub(cfg.win);
            let (sw, calls) = self.reduce_window(&WindowSpec {
                start: a,
                end: b,
                delta: cfg.delta,
                bkz_beta: cfg.bkz_beta,
                bkz_tours: cfg.bwd_tours,
                max_nodes: cfg.max_nodes,
                deadline: cfg.deadline,
            });
            sweep_swaps += sw;
            sweep_calls += calls;
            if a == 0 {
                break;
            }
            b = b.saturating_sub(cfg.stride);
        }
        self.recompute_qr_range(0, self.n);
        self.size_reduce_ambient(1, self.n);
        if cfg.refresh_qr_after_bwd {
            self.recompute_qr_range(0, self.n);
        }

        (sweep_swaps, sweep_calls)
    }

    /// Run overlapping forward/backward `Flatter-LLL` sweeps across the full basis.
    pub fn lll_sweeps(
        &mut self,
        win: usize,
        delta: f64,
        max_sweeps: usize,
        deadline: Instant,
    ) -> usize {
        let stride = (win / 2).max(16);
        let cfg = BidirectionalSweepCfg {
            win,
            stride,
            delta,
            bkz_beta: 2,
            fwd_tours: 0,
            bwd_tours: 0,
            max_nodes: 0,
            refresh_qr_after_bwd: true,
            deadline,
        };
        let mut total_swaps = 0usize;
        for _ in 0..max_sweeps {
            if Instant::now() >= deadline {
                break;
            }
            let (sweep_swaps, _) = self.sweep_bidirectional(&cfg);
            total_swaps += sweep_swaps;
            if sweep_swaps == 0 {
                break;
            }
        }
        total_swaps
    }

    /// Scan current basis rows for the shortest non-trivial `l_infty` vector
    /// (centering mod `q_modulus` if provided, otherwise raw Euclidean rows).
    fn best_basis_vector(&self, q_modulus: Option<i64>) -> (i64, Option<Vec<i64>>) {
        let mut best_linf = i64::MAX;
        let mut best_vec: Option<Vec<i64>> = None;
        let qv = q_modulus.map(i128::from);
        for i in 0..self.n {
            let row = &self.basis[i * self.dim..(i + 1) * self.dim];
            let mut max_a = 0i128;
            let mut nontrivial = false;
            for &x in row {
                let c = match qv {
                    Some(q) => {
                        let r = x.rem_euclid(q);
                        if r > q / 2 {
                            r - q
                        } else {
                            r
                        }
                    }
                    None => x,
                };
                if c != 0 {
                    nontrivial = true;
                }
                let a = c.abs();
                if a > max_a {
                    max_a = a;
                }
            }
            if nontrivial && max_a < i128::from(best_linf) {
                let maybe_vec: Option<Vec<i64>> = row
                    .iter()
                    .map(|&x| match qv {
                        Some(q) => {
                            let r = x.rem_euclid(q);
                            i64::try_from(if r > q / 2 { r - q } else { r }).ok()
                        }
                        None => i64::try_from(x).ok(),
                    })
                    .collect();
                if let Some(vec_i64) = maybe_vec {
                    best_linf = max_a as i64;
                    best_vec = Some(vec_i64);
                }
            }
        }
        (best_linf, best_vec)
    }

    /// Export exact basis back to `Matrix<i64>`, running up to 3 extra ambient
    /// size-reduction passes first if any transient `i128` entry still exceeds `i64`.
    pub fn try_to_matrix_i64(&mut self) -> Result<Matrix<i64>, String> {
        for _ in 0..3 {
            if self.basis.iter().all(|&s| i64::try_from(s).is_ok()) {
                break;
            }
            self.recompute_qr_range(0, self.n);
            self.size_reduce_ambient(1, self.n);
        }
        let mut mat = Matrix::zeros(self.n, self.dim);
        for i in 0..self.n {
            let src = &self.basis[i * self.dim..(i + 1) * self.dim];
            let dst = mat.row_mut(i);
            for (j, (d, &s)) in dst.iter_mut().zip(src.iter()).enumerate() {
                *d = i64::try_from(s)
                    .map_err(|_| format!("FlatterBkz basis entry ({i}, {j}) = {s} exceeds i64"))?;
            }
        }
        Ok(mat)
    }
}

/// Build a smooth progressive BKZ blocksize schedule ending at `max_blocksize`.
fn progressive_beta_ladder(max_blocksize: usize) -> Vec<usize> {
    let mut betas = Vec::new();
    let mut b = if max_blocksize >= 30 { 14 } else { 10 }.min(max_blocksize);
    while b < max_blocksize {
        betas.push(b);
        let remaining = max_blocksize - b;
        let step = if max_blocksize >= 30 && remaining > 10 {
            6
        } else if remaining > 6 {
            4
        } else {
            2
        };
        b = (b + step).min(max_blocksize);
    }
    if betas.last().copied() != Some(max_blocksize) {
        betas.push(max_blocksize);
    }
    betas
}

/// Run Flatter-style `R`-matrix Block-LLL + progressive Block-BKZ directly on `gso`.
pub fn flatter_bkz_reduce(gso: &mut GsoState, params: &BkzParams) -> BkzReport {
    let t0 = Instant::now();
    let deadline = t0 + Duration::from_millis(params.time_budget_ms);
    let mut fb = FlatterBkz::from_matrix(&gso.basis);
    let mut report = BkzReport {
        best_linf: i64::MAX,
        max_beta_reached: 2,
        ..Default::default()
    };

    // Multi-delta LLL warm-start avoids intermediate coefficient swell on large bases.
    let lll_win = (fb.n / 3).clamp(96, 128).min(fb.n);
    if fb.n >= 256 {
        let _ = fb.lll_sweeps(lll_win, params.delta.min(0.88), 3, deadline);
        let warm_delta = if params.max_blocksize > 2 {
            params.delta.min(0.96)
        } else {
            params.delta
        };
        let _ = fb.lll_sweeps(lll_win, warm_delta, 2, deadline);
    } else {
        let _ = fb.lll_sweeps(lll_win, params.delta, 12, deadline);
    }

    let (li0, bv0) = fb.best_basis_vector(params.q_modulus);
    report.best_linf = li0;
    report.best_vec = bv0;
    if let Some(target_s) = params.target_s {
        if report.best_linf <= target_s {
            report.hit_target = true;
            if let Ok(mat) = fb.try_to_matrix_i64() {
                gso.basis = mat;
                gso.recompute_from(0);
            }
            report.wall_ms = t0.elapsed().as_millis() as u64;
            return report;
        }
    }

    if params.max_blocksize <= 2 {
        if let Ok(mat) = fb.try_to_matrix_i64() {
            gso.basis = mat;
            gso.recompute_from(0);
        }
        report.wall_ms = t0.elapsed().as_millis() as u64;
        return report;
    }

    let betas = progressive_beta_ladder(params.max_blocksize);
    let bkz_delta = if fb.n >= 256 {
        params.delta.min(0.97)
    } else {
        params.delta
    };
    let top_tours = params.max_tours_per_beta;

    'outer: for (idx, &beta) in betas.iter().enumerate() {
        if Instant::now() >= deadline {
            break;
        }
        report.max_beta_reached = beta;
        let min_win = if fb.n >= 256 { (fb.n / 3).min(128) } else { 80 };
        let win = (beta * 3).clamp(min_win, 112.max(min_win)).min(fb.n);
        let stride = (win * 3 / 8).max(28);
        let nodes_cap = if beta <= 16 {
            params.max_enum_nodes.min(250_000)
        } else {
            params.max_enum_nodes
        };
        let is_top = idx + 4 >= betas.len();
        let n_tours = if is_top { top_tours } else { top_tours.min(4) };
        let sweep_cfg = BidirectionalSweepCfg {
            win,
            stride,
            delta: bkz_delta,
            bkz_beta: beta,
            fwd_tours: 2,
            bwd_tours: 1,
            max_nodes: nodes_cap,
            refresh_qr_after_bwd: false,
            deadline,
        };

        for _tour in 0..n_tours {
            if Instant::now() >= deadline {
                break 'outer;
            }
            report.tours += 1;
            let (tour_swaps, calls) = fb.sweep_bidirectional(&sweep_cfg);
            report.svp_calls += calls;

            let (li, bv) = fb.best_basis_vector(params.q_modulus);
            if li < report.best_linf {
                report.best_linf = li;
                report.best_vec = bv;
            }
            if let Some(target_s) = params.target_s {
                if report.best_linf <= target_s {
                    report.hit_target = true;
                    break 'outer;
                }
            }
            if tour_swaps == 0 {
                break;
            }
        }
    }

    if let Ok(mat) = fb.try_to_matrix_i64() {
        gso.basis = mat;
        gso.recompute_from(0);
    }
    report.wall_ms = t0.elapsed().as_millis() as u64;
    report
}

/// Atomically size-reduce row `k` of `(r_loc, u)` against rows `0..k`.
///
/// Computes each candidate integer row into `scratch_u` first and commits only if every
/// entry stays within `u_limit`, guaranteeing `det(U) = +-1` even on early abort.
fn size_reduce_local_row(
    r_loc: &mut [f64],
    u: &mut [i128],
    scratch_u: &mut [i128],
    w: usize,
    k: usize,
    u_limit: i128,
) -> bool {
    for j in (0..k).rev() {
        let rjj = r_loc[j * w + j];
        if rjj <= 1e-12 {
            continue;
        }
        let m = r_loc[k * w + j] / rjj;
        if m.abs() > 0.501 {
            let qf_raw = m.round();
            if !qf_raw.is_finite() || qf_raw.abs() > 1e11 {
                return false;
            }
            let q_int = qf_raw as i128;
            if q_int != 0 {
                let (lo_u, hi_u) = u.split_at_mut(k * w);
                let uj = &lo_u[j * w..(j + 1) * w];
                let uk = &mut hi_u[0..w];
                // |q_int| <= 1e11 and |uj[c]|, |uk[c]| <= u_limit <= 1e18 => |uk - q*uj| <= 1e29 << i128::MAX.
                if u_limit <= 1_000_000_000_000_000_000 {
                    for c in 0..w {
                        let val = uk[c] - q_int * uj[c];
                        if val.abs() > u_limit {
                            return false;
                        }
                        scratch_u[c] = val;
                    }
                } else {
                    for c in 0..w {
                        let Some(prod) = q_int.checked_mul(uj[c]) else {
                            return false;
                        };
                        let Some(val) = uk[c].checked_sub(prod) else {
                            return false;
                        };
                        if val.abs() > u_limit {
                            return false;
                        }
                        scratch_u[c] = val;
                    }
                }
                uk.copy_from_slice(&scratch_u[..w]);

                let qf = q_int as f64;
                let (lo_r, hi_r) = r_loc.split_at_mut(k * w);
                let rj = &lo_r[j * w..(j + 1) * w];
                let rk = &mut hi_r[0..w];
                for l in 0..=j {
                    rk[l] -= qf * rj[l];
                }
            }
        }
    }
    true
}

fn swap_local_rows(r_loc: &mut [f64], u: &mut [i128], w: usize, k: usize) -> bool {
    let r10 = r_loc[k * w + (k - 1)];
    let r11 = r_loc[k * w + k];
    let h = r10.hypot(r11);
    if h <= 1e-12 {
        return false;
    }
    let c = r10 / h;
    let s = r11 / h;

    let (lo_u, hi_u) = u.split_at_mut(k * w);
    lo_u[(k - 1) * w..k * w].swap_with_slice(&mut hi_u[0..w]);

    let (lo_r, hi_r) = r_loc.split_at_mut(k * w);
    lo_r[(k - 1) * w..k * w].swap_with_slice(&mut hi_r[0..w]);

    // Apply orthogonal 2x2 Householder reflection G = [[c, s], [s, -c]] on right.
    for row in (k - 1)..w {
        let x = r_loc[row * w + (k - 1)];
        let y = r_loc[row * w + k];
        r_loc[row * w + (k - 1)] = c * x + s * y;
        r_loc[row * w + k] = s * x - c * y;
    }
    r_loc[(k - 1) * w + k] = 0.0;
    if r_loc[k * w + k] < 0.0 {
        for row in k..w {
            r_loc[row * w + k] = -r_loc[row * w + k];
        }
    }
    true
}

fn run_local_lll(
    r_loc: &mut [f64],
    u: &mut [i128],
    scratch_u: &mut [i128],
    cfg: LocalLllCfg,
) -> (usize, bool) {
    let w = cfg.w;
    let mut k = cfg.start_k.max(1);
    let mut sw = 0usize;
    while k < cfg.end_k {
        if (sw & 4095) == 0 && Instant::now() >= cfg.deadline {
            return (sw, false);
        }
        if !size_reduce_local_row(r_loc, u, scratch_u, w, k, cfg.u_limit) {
            return (sw, false);
        }
        let r00 = r_loc[(k - 1) * w + (k - 1)];
        let r10 = r_loc[k * w + (k - 1)];
        let r11 = r_loc[k * w + k];
        if r10 * r10 + r11 * r11 < cfg.delta * r00 * r00 - 1e-12 {
            if !swap_local_rows(r_loc, u, w, k) {
                return (sw, false);
            }
            sw += 1;
            if k > 1 {
                k -= 1;
            }
        } else {
            k += 1;
        }
    }
    (sw, true)
}

fn retriangularize_block(r_loc: &mut [f64], w: usize, k: usize, end_row: usize) {
    let end_row = end_row.min(w);
    for i in k..end_row {
        for j in ((i + 1)..end_row).rev() {
            let x = r_loc[i * w + i];
            let y = r_loc[i * w + j];
            if y.abs() <= 1e-14 {
                continue;
            }
            let h = x.hypot(y);
            if h <= 1e-14 {
                continue;
            }
            let c = x / h;
            let s = y / h;
            for row in i..w {
                let rx = r_loc[row * w + i];
                let ry = r_loc[row * w + j];
                r_loc[row * w + i] = c * rx + s * ry;
                r_loc[row * w + j] = s * rx - c * ry;
            }
            r_loc[i * w + j] = 0.0;
        }
        if r_loc[i * w + i] < 0.0 {
            for row in i..w {
                r_loc[row * w + i] = -r_loc[row * w + i];
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Exact integer determinant for small `3 x 3` matrices.
    fn det_3x3(m: &[i128]) -> i128 {
        m[0] * (m[4] * m[8] - m[5] * m[7]) - m[1] * (m[3] * m[8] - m[5] * m[6])
            + m[2] * (m[3] * m[7] - m[4] * m[6])
    }

    #[test]
    fn size_reduce_local_row_u_limit_abort_is_atomic_and_preserves_unimodularity() {
        // Construct a 3x3 unimodular state where cols 0..2 stay within u_limit=10 while col 2 overflows.
        let w = 3usize;
        let mut r_loc = vec![1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 5.0, 1.0];
        // Unimodular U: [[1, 0, 0], [1, 1, 3], [0, 0, 1]] (det = 1).
        // Row 2 - 5 * row 1 = [-5, -5, -14]: cols 0 and 1 pass (|-5| <= 10), col 2 fails (|-14| > 10).
        let mut u = vec![1, 0, 0, 1, 1, 3, 0, 0, 1];
        assert_eq!(det_3x3(&u).abs(), 1);
        let u_before = u.clone();
        let mut scratch = vec![0i128; w];

        let ok = size_reduce_local_row(&mut r_loc, &mut u, &mut scratch, w, 2, 10);
        assert!(!ok, "expected abort when column 2 exceeds u_limit=10");
        assert_eq!(
            u, u_before,
            "aborted row reduction must not partially mutate U"
        );
        assert_eq!(det_3x3(&u).abs(), 1, "det(U) must remain strictly +-1");
    }

    #[test]
    fn progressive_beta_ladder_steps_smoothly_into_target_blocksize() {
        assert_eq!(progressive_beta_ladder(22), vec![10, 14, 18, 20, 22]);
        assert_eq!(
            progressive_beta_ladder(42),
            vec![14, 20, 26, 32, 36, 38, 40, 42]
        );
    }
}
