use std::time::{Duration, Instant};

use msis_model::Matrix;

use crate::bkz::{BkzParams, BkzReport};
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

/// Flatter-inspired `R`-matrix Givens/Householder Block-LLL and Block-BKZ engine.
///
/// Works on L1-cache-resident `W x W` lower-triangular subblocks `R[a..b, a..b]` of the
/// thin QR factorization `B = R Q`, accumulating exact `i128` unimodular transformations
/// `U` (`det(U) = +-1`) and applying `B[a..b] <- U * B[a..b]` only once per window.
///
/// Compared to ambient-basis LLL/BKZ, this avoids `O(m)` integer updates on every swap,
/// keeps `2x2` orthogonal reflections backward-stable even on 23-bit FIPS 204 moduli
/// (`q = 8,380,417`), and prevents silent `i64` saturation during large reductions.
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
                *d = s as i128;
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
    fn size_reduce_ambient(&mut self, start: usize, end: usize) {
        let end = end.min(self.n);
        let n = self.n;
        let dim = self.dim;
        for i in start.max(1)..end {
            let mut modified = false;
            for j in (0..i).rev() {
                let rjj = self.r_mat[j * n + j];
                if rjj <= 1e-12 {
                    continue;
                }
                let m = self.r_mat[i * n + j] / rjj;
                if m.abs() > 0.501 {
                    let q_int = m.round() as i128;
                    if q_int != 0 {
                        modified = true;
                        let (lo_b, hi_b) = self.basis.split_at_mut(i * dim);
                        let bj = &lo_b[j * dim..(j + 1) * dim];
                        let bi = &mut hi_b[0..dim];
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
    /// unimodular transform `U` back to `basis[a..b]`. Returns `(swaps, svp_calls)`.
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

        const U_LIMIT: i128 = 1_000_000_000_000;
        let mut total_swaps = 0usize;
        let mut svp_calls = 0u64;

        let (sw0, ok) = run_local_lll(
            &mut r_loc,
            &mut u,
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
                    if let Some(coeffs) =
                        enum_local_block(&b_sq, &mu, len, spec.max_nodes, spec.deadline)
                    {
                        if let Some((pos, _)) =
                            coeffs.iter().enumerate().rev().find(|(_, &c)| c.abs() == 1)
                        {
                            let mut new_u = vec![0i128; w];
                            let mut new_r = vec![0.0f64; w];
                            let mut overflow = false;
                            for (i, &ci) in coeffs.iter().enumerate() {
                                if ci != 0 {
                                    let ci128 = ci as i128;
                                    let cf = ci as f64;
                                    let row_u = &u[(k + i) * w..(k + i + 1) * w];
                                    let row_r = &r_loc[(k + i) * w..(k + i + 1) * w];
                                    for c in 0..w {
                                        new_u[c] += ci128 * row_u[c];
                                        if new_u[c].abs() > U_LIMIT {
                                            overflow = true;
                                        }
                                        new_r[c] += cf * row_r[c];
                                    }
                                }
                            }
                            if overflow {
                                break 'tours;
                            }
                            let rep = k + pos;
                            u[rep * w..(rep + 1) * w].copy_from_slice(&new_u);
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

        let mut new_rows = vec![0i128; w * dim];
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
        self.basis[a * dim..b * dim].copy_from_slice(&new_rows);
        self.recompute_qr_range(a, b);
        self.size_reduce_ambient(a, b);
        (total_swaps, svp_calls)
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
        let mut total_swaps = 0usize;
        for _ in 0..max_sweeps {
            if Instant::now() >= deadline {
                break;
            }
            let mut sweep_swaps = 0usize;
            let mut a = 0usize;
            while a < self.n.saturating_sub(1) {
                if Instant::now() >= deadline {
                    break;
                }
                let b = (a + win).min(self.n);
                let (sw, _) = self.reduce_window(&WindowSpec {
                    start: a,
                    end: b,
                    delta,
                    bkz_beta: 2,
                    bkz_tours: 0,
                    max_nodes: 0,
                    deadline,
                });
                sweep_swaps += sw;
                if sw > 0 && b < self.n {
                    self.recompute_qr_range(b, (b + stride).min(self.n));
                }
                if b == self.n {
                    break;
                }
                a += stride;
            }
            self.recompute_qr_range(0, self.n);
            self.size_reduce_ambient(1, self.n);
            self.recompute_qr_range(0, self.n);

            let mut b = self.n;
            while b > 1 {
                if Instant::now() >= deadline {
                    break;
                }
                let a = b.saturating_sub(win);
                let (sw, _) = self.reduce_window(&WindowSpec {
                    start: a,
                    end: b,
                    delta,
                    bkz_beta: 2,
                    bkz_tours: 0,
                    max_nodes: 0,
                    deadline,
                });
                sweep_swaps += sw;
                if a == 0 {
                    break;
                }
                b = b.saturating_sub(stride);
            }
            self.recompute_qr_range(0, self.n);
            self.size_reduce_ambient(1, self.n);
            self.recompute_qr_range(0, self.n);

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
        let qv = q_modulus.map(|q| q as i128);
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
            if nontrivial && max_a < best_linf as i128 {
                best_linf = max_a as i64;
                let vec_i64: Vec<i64> = row
                    .iter()
                    .map(|&x| match qv {
                        Some(q) => {
                            let r = x.rem_euclid(q);
                            (if r > q / 2 { r - q } else { r }) as i64
                        }
                        None => x.clamp(i64::MIN as i128, i64::MAX as i128) as i64,
                    })
                    .collect();
                best_vec = Some(vec_i64);
            }
        }
        (best_linf, best_vec)
    }

    /// Export exact basis back to `Matrix<i64>`.
    pub fn to_matrix_i64(&self) -> Matrix<i64> {
        let mut mat = Matrix::zeros(self.n, self.dim);
        for i in 0..self.n {
            let src = &self.basis[i * self.dim..(i + 1) * self.dim];
            let dst = mat.row_mut(i);
            for (d, &s) in dst.iter_mut().zip(src.iter()) {
                *d = s.clamp(i64::MIN as i128, i64::MAX as i128) as i64;
            }
        }
        mat
    }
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

    if fb.n >= 300 {
        let _ = fb.lll_sweeps(128.min(fb.n), 0.88, 3, deadline);
        let _ = fb.lll_sweeps(128.min(fb.n), 0.96, 2, deadline);
    } else {
        let _ = fb.lll_sweeps(96.min(fb.n), params.delta, 12, deadline);
    }

    let (li0, bv0) = fb.best_basis_vector(params.q_modulus);
    report.best_linf = li0;
    report.best_vec = bv0;
    if let Some(target_s) = params.target_s {
        if report.best_linf <= target_s {
            report.hit_target = true;
            gso.basis = fb.to_matrix_i64();
            gso.recompute_from(0);
            report.wall_ms = t0.elapsed().as_millis() as u64;
            return report;
        }
    }

    if params.max_blocksize <= 2 {
        gso.basis = fb.to_matrix_i64();
        gso.recompute_from(0);
        report.wall_ms = t0.elapsed().as_millis() as u64;
        return report;
    }

    // Progressive block-size ladder: step by 4 up to 18 (or 32 on smaller bases), then finer steps.
    let mut betas = Vec::new();
    if fb.n >= 300 {
        let mut b = 10usize.min(params.max_blocksize);
        while b < params.max_blocksize {
            betas.push(b);
            let step = if b < 18 { 4 } else { 2 };
            b = (b + step).min(params.max_blocksize);
        }
    } else {
        let mut b = 14usize.min(params.max_blocksize);
        while b < params.max_blocksize {
            betas.push(b);
            let step = if b < 32 {
                6
            } else if b < 36 {
                4
            } else {
                2
            };
            b = (b + step).min(params.max_blocksize);
        }
    }
    if betas.last().copied() != Some(params.max_blocksize) {
        betas.push(params.max_blocksize);
    }

    let bkz_delta = if fb.n >= 300 {
        params.delta.min(0.97)
    } else {
        params.delta
    };
    let top_tours = if fb.n >= 300 {
        params.max_tours_per_beta.max(12)
    } else {
        params.max_tours_per_beta
    };

    'outer: for (idx, &beta) in betas.iter().enumerate() {
        if Instant::now() >= deadline {
            break;
        }
        report.max_beta_reached = beta;
        let win = if fb.n >= 350 {
            128usize.min(fb.n)
        } else {
            (beta * 3).clamp(80, 112).min(fb.n)
        };
        let stride = (win * 3 / 8).max(28);
        let nodes_cap = if beta <= 16 {
            params.max_enum_nodes.min(250_000)
        } else {
            params.max_enum_nodes
        };
        let is_top = idx + 4 >= betas.len();
        let n_tours = if is_top { top_tours } else { top_tours.min(4) };

        for _tour in 0..n_tours {
            if Instant::now() >= deadline {
                break 'outer;
            }
            report.tours += 1;
            let mut tour_swaps = 0usize;

            let mut a = 0usize;
            while a < fb.n.saturating_sub(2) {
                if Instant::now() >= deadline {
                    break;
                }
                let b = (a + win).min(fb.n);
                let (sw, calls) = fb.reduce_window(&WindowSpec {
                    start: a,
                    end: b,
                    delta: bkz_delta,
                    bkz_beta: beta,
                    bkz_tours: 2,
                    max_nodes: nodes_cap,
                    deadline,
                });
                tour_swaps += sw;
                report.svp_calls += calls;
                if sw > 0 && b < fb.n {
                    fb.recompute_qr_range(b, (b + stride).min(fb.n));
                }
                if b == fb.n {
                    break;
                }
                a += stride;
            }
            fb.recompute_qr_range(0, fb.n);
            fb.size_reduce_ambient(1, fb.n);

            let mut b = fb.n;
            while b > 2 {
                if Instant::now() >= deadline {
                    break;
                }
                let a = b.saturating_sub(win);
                let (sw, calls) = fb.reduce_window(&WindowSpec {
                    start: a,
                    end: b,
                    delta: bkz_delta,
                    bkz_beta: beta,
                    bkz_tours: 1,
                    max_nodes: nodes_cap,
                    deadline,
                });
                tour_swaps += sw;
                report.svp_calls += calls;
                if a == 0 {
                    break;
                }
                b = b.saturating_sub(stride);
            }
            fb.recompute_qr_range(0, fb.n);
            fb.size_reduce_ambient(1, fb.n);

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

    gso.basis = fb.to_matrix_i64();
    gso.recompute_from(0);
    report.wall_ms = t0.elapsed().as_millis() as u64;
    report
}

fn size_reduce_local_row(
    r_loc: &mut [f64],
    u: &mut [i128],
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
                for c in 0..w {
                    let val = uk[c] - q_int * uj[c];
                    if val.abs() > u_limit {
                        return false;
                    }
                    uk[c] = val;
                }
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

fn run_local_lll(r_loc: &mut [f64], u: &mut [i128], cfg: LocalLllCfg) -> (usize, bool) {
    let w = cfg.w;
    let mut k = cfg.start_k.max(1);
    let mut sw = 0usize;
    while k < cfg.end_k {
        if (sw & 4095) == 0 && Instant::now() >= cfg.deadline {
            return (sw, false);
        }
        if !size_reduce_local_row(r_loc, u, w, k, cfg.u_limit) {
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

fn enum_local_block(
    b_sq: &[f64],
    mu: &[f64],
    len: usize,
    max_nodes: u64,
    deadline: Instant,
) -> Option<Vec<i64>> {
    let mut best_rho = 0.999_99 * b_sq[0];
    let mut best_x: Option<Vec<i64>> = None;

    let mut prune = vec![1.0f64; len];
    if len >= 22 {
        for (k, pb) in prune.iter_mut().enumerate() {
            let frac = (len - k) as f64 / (len as f64);
            *pb = (0.30 + 0.70 * frac.powf(0.80)).min(1.0);
        }
    }

    let mut rho = vec![0.0f64; len + 1];
    let mut v = vec![0i64; len];
    let mut c = vec![0.0f64; len];
    let mut w = vec![0i64; len];
    let mut last_nz = 0usize;
    v[0] = 1;
    let mut k = 0usize;
    let mut nodes = 0u64;

    loop {
        nodes += 1;
        if nodes >= max_nodes {
            break;
        }
        if (nodes & 4095) == 0 && Instant::now() >= deadline {
            break;
        }
        let diff = (v[k] as f64) - c[k];
        rho[k] = rho[k + 1] + diff * diff * b_sq[k];
        if rho[k] < best_rho * prune[k] {
            if k == 0 {
                if last_nz > 0 || v[0].abs() > 1 {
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
                for i in (k + 1)..len {
                    center -= (v[i] as f64) * mu[i * len + k];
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
            if k >= last_nz {
                last_nz = k;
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
    best_x
}
