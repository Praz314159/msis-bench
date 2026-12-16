use msis_model::{linf_norm, Matrix, Modulus};

/// Exact integer lattice basis + floating-point Gram-Schmidt orthogonalization stored in
/// contiguous row-major `Matrix` buffers under an arbitrary positive diagonal metric
/// `W = diag(weights)` (default all `1.0` = Euclidean `l_2`).
#[derive(Debug, Clone)]
pub struct GsoState {
    pub dim: usize,
    pub n_vecs: usize,
    /// Exact integer row basis (`n_vecs x dim`).
    pub basis: Matrix<i64>,
    /// Positive diagonal weights `w_j > 0` defining `<u, v>_W = sum_j w_j u_j v_j`.
    pub weights: Vec<f64>,
    /// Gram-Schmidt orthogonalized vectors `b_i^*` (`n_vecs x dim`).
    pub b_star: Matrix<f64>,
    /// Lower-triangular Gram-Schmidt coefficients `mu[i][j]` (`n_vecs x n_vecs`).
    pub mu: Matrix<f64>,
    /// Weighted squared norms `||b_i^*||_W^2`.
    pub b_norm_sq: Vec<f64>,
}

impl GsoState {
    pub fn new(basis: Matrix<i64>, weights: Option<Vec<f64>>) -> Self {
        let n_vecs = basis.rows();
        let dim = basis.cols();
        let weights = weights.unwrap_or_else(|| vec![1.0; dim]);
        assert_eq!(weights.len(), dim);
        let mut st = Self {
            dim,
            n_vecs,
            basis,
            weights,
            b_star: Matrix::zeros(n_vecs, dim),
            mu: Matrix::zeros(n_vecs, n_vecs),
            b_norm_sq: vec![0.0; n_vecs],
        };
        st.recompute_from(0);
        st
    }

    #[inline]
    pub fn dot_w(&self, a: &[f64], b: &[f64]) -> f64 {
        let mut s = 0.0f64;
        for j in 0..self.dim {
            s += self.weights[j] * a[j] * b[j];
        }
        s
    }

    /// Update the diagonal metric weights and recompute full GSO.
    pub fn set_weights(&mut self, weights: Vec<f64>) {
        assert_eq!(weights.len(), self.dim);
        self.weights = weights;
        self.recompute_from(0);
    }

    /// Recompute Gram-Schmidt orthogonalization from row `start` onwards (modified Gram-Schmidt
    /// with one re-orthogonalization pass to eliminate floating-point drift).
    pub fn recompute_from(&mut self, start: usize) {
        let start = start.min(self.n_vecs);
        let mut v = vec![0.0f64; self.dim];
        for i in start..self.n_vecs {
            let bi = self.basis.row(i);
            for c in 0..self.dim {
                v[c] = bi[c] as f64;
            }
            for j in 0..i {
                let denom = self.b_norm_sq[j];
                if denom > 1e-18 {
                    let bsj = self.b_star.row(j);
                    let m = self.dot_w(&v, bsj) / denom;
                    *self.mu.get_mut(i, j) = m;
                    for c in 0..self.dim {
                        v[c] -= m * bsj[c];
                    }
                } else {
                    *self.mu.get_mut(i, j) = 0.0;
                }
            }
            for j in 0..i {
                let denom = self.b_norm_sq[j];
                if denom > 1e-18 {
                    let bsj = self.b_star.row(j);
                    let dm = self.dot_w(&v, bsj) / denom;
                    if dm.abs() > 1e-14 {
                        *self.mu.get_mut(i, j) += dm;
                        for c in 0..self.dim {
                            v[c] -= dm * bsj[c];
                        }
                    }
                }
            }
            *self.mu.get_mut(i, i) = 1.0;
            self.b_norm_sq[i] = self.dot_w(&v, &v);
            self.b_star.row_mut(i).copy_from_slice(&v);
        }
    }

    /// Size-reduce row `k` against rows `k-1, ..., 0` with zero heap allocations.
    pub fn size_reduce_row(&mut self, k: usize) -> bool {
        let mut changed = false;
        for j in (0..k).rev() {
            let m = *self.mu.get(k, j);
            if m.abs() > 0.5 {
                let q_int = m.round() as i64;
                if q_int != 0 {
                    changed = true;
                    let (bk, bj) = self.basis.two_rows_mut(k, j);
                    for c in 0..self.dim {
                        bk[c] = bk[c].saturating_sub(q_int.saturating_mul(bj[c]));
                    }
                    let qf = q_int as f64;
                    let (mu_k, mu_j) = self.mu.two_rows_mut(k, j);
                    mu_k[j] -= qf;
                    for l in 0..j {
                        mu_k[l] -= qf * mu_j[l];
                    }
                }
            }
        }
        changed
    }

    /// `O(n)` exact Gram-Schmidt swap update when swapping `basis[k - 1]` and `basis[k]`.
    #[inline]
    pub fn swap_rows_fast(&mut self, k: usize) {
        self.basis.swap_rows(k - 1, k);
        let mu = *self.mu.get(k, k - 1);
        let b_km1 = self.b_norm_sq[k - 1];
        let b_k = self.b_norm_sq[k];
        let new_b_km1 = b_k + mu * mu * b_km1;

        if new_b_km1 <= 1e-18 {
            self.recompute_from(k - 1);
            return;
        }

        let new_mu = mu * b_km1 / new_b_km1;
        let new_b_k = b_k * (b_km1 / new_b_km1);

        self.b_norm_sq[k - 1] = new_b_km1;
        self.b_norm_sq[k] = new_b_k;
        *self.mu.get_mut(k, k - 1) = new_mu;

        if k > 1 {
            let (mu_km1, mu_k) = self.mu.two_rows_mut(k - 1, k);
            mu_km1[..(k - 1)].swap_with_slice(&mut mu_k[..(k - 1)]);
        }

        for i in (k + 1)..self.n_vecs {
            let row = self.mu.row_mut(i);
            let t1 = row[k - 1];
            let t2 = row[k];
            let new_mik = t1 - mu * t2;
            row[k] = new_mik;
            row[k - 1] = t2 + new_mu * new_mik;
        }
    }

    /// Count leading vectors whose squared norm is near `q^2` (the Z-shape `q`-plateau).
    pub fn q_plateau_len(&self, q: Modulus) -> usize {
        let qf = q.as_f64();
        let thresh = 0.98 * qf * qf;
        self.b_norm_sq
            .iter()
            .take_while(|&&nsq| nsq >= thresh)
            .count()
    }

    /// Compute the `dim` coordinatewise leverage scores `h_j(V_beta) = (P_{V_beta})_{j,j}`
    /// of the leading `beta`-dimensional subspace `V_beta = span(b_1, ..., b_beta)`.
    /// Always satisfies `0 <= h_j <= 1` and `sum_j h_j = beta`.
    pub fn leverage_scores(&self, beta: usize) -> Vec<f64> {
        let beta = beta.min(self.n_vecs);
        let mut scores = vec![0.0f64; self.dim];
        for i in 0..beta {
            let bs = self.b_star.row(i);
            let nsq: f64 = bs.iter().map(|&x| x * x).sum();
            if nsq > 1e-18 {
                let inv = 1.0 / nsq;
                for j in 0..self.dim {
                    scores[j] += bs[j] * bs[j] * inv;
                }
            }
        }
        scores
    }

    /// Find the smallest positive `l_infty` norm currently in `self.basis`.
    pub fn best_linf_vector(&self) -> (i64, usize) {
        let mut best = i64::MAX;
        let mut best_idx = 0;
        for (i, row) in self.basis.row_iter().enumerate() {
            let li = linf_norm(row);
            if li > 0 && li < best {
                best = li;
                best_idx = i;
            }
        }
        (best, best_idx)
    }
}
