use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha20Rng;
use sha2::{Digest, Sha256};

use crate::matrix::{l1_norm, l2_norm, l4_norm, Matrix};
use crate::modulus::Modulus;
use crate::spec::{LatticeKind, ProblemSpec};
use crate::vectors::{FullVec, VerificationReport, VerifiedSolution, Zone1Residue, Zone2Vec};

/// A materialized `SIS_infty` / `Module-SIS_infty` instance with contiguous row-major
/// parity-check matrix `H in [0, q)^{n x m}`.
#[derive(Debug, Clone)]
pub struct SisInstance {
    spec: ProblemSpec,
    h: Matrix<i64>,
}

impl SisInstance {
    /// Deterministically generate the canonical instance for `spec`.
    pub fn generate(spec: ProblemSpec) -> Self {
        spec.validate().expect("valid ProblemSpec");

        let mut hasher = Sha256::new();
        hasher.update(b"mldsa-linf-sis-bench-v1");
        hasher.update(spec.id.as_bytes());
        hasher.update(spec.n().to_le_bytes());
        hasher.update(spec.m().to_le_bytes());
        hasher.update(spec.q.value().to_le_bytes());
        hasher.update(spec.bound.bound_r().to_le_bytes());
        hasher.update(spec.seed.to_le_bytes());
        let digest = hasher.finalize();
        let mut seed_bytes = [0u8; 32];
        seed_bytes.copy_from_slice(&digest);
        let mut rng = ChaCha20Rng::from_seed(seed_bytes);

        let n = spec.n();
        let m = spec.m();
        let q = spec.q;
        let qv = q.value();
        let mut h = Matrix::zeros(n, m);

        match spec.kind {
            LatticeKind::Unstructured { .. } => {
                if spec.systematic {
                    let a_cols = m - n;
                    for r in 0..n {
                        let row = h.row_mut(r);
                        for cell in row.iter_mut().take(a_cols) {
                            *cell = rng.gen_range(0..qv);
                        }
                        row[a_cols + r] = 1;
                    }
                } else {
                    for val in h.as_mut_slice() {
                        *val = rng.gen_range(0..qv);
                    }
                }
            }
            LatticeKind::NegacyclicModule { ring_dim, k, l } => {
                let a_cols = l * ring_dim;
                for bi in 0..k {
                    for bj in 0..l {
                        let poly: Vec<i64> = (0..ring_dim).map(|_| rng.gen_range(0..qv)).collect();
                        for col_j in 0..ring_dim {
                            for row_i in 0..ring_dim {
                                let coeff = if row_i >= col_j {
                                    poly[row_i - col_j]
                                } else {
                                    q.neg_pos(poly[row_i + ring_dim - col_j])
                                };
                                *h.get_mut(bi * ring_dim + row_i, bj * ring_dim + col_j) = coeff;
                            }
                        }
                    }
                }
                for r in 0..n {
                    *h.get_mut(r, a_cols + r) = 1;
                }
            }
        }

        Self { spec, h }
    }

    #[inline]
    pub fn spec(&self) -> &ProblemSpec {
        &self.spec
    }

    #[inline]
    pub fn modulus(&self) -> Modulus {
        self.spec.q
    }

    #[inline]
    pub fn h(&self) -> &Matrix<i64> {
        &self.h
    }

    #[inline]
    pub fn h_at(&self, row: usize, col: usize) -> i64 {
        *self.h.get(row, col)
    }

    /// Build an `m x m` row basis of the `q`-ary kernel lattice `Lambda_q^perp(H)`
    /// (optionally truncated to the first `sub_m` variables).
    pub fn qary_lattice_basis(&self, sub_m: Option<usize>) -> Matrix<i64> {
        let n = self.spec.n();
        let m = sub_m.unwrap_or(self.spec.m()).min(self.spec.m());
        let q = self.spec.q;

        if self.spec.systematic && m == self.spec.m() {
            let a_cols = m - n;
            let mut basis = Matrix::zeros(m, m);
            for i in 0..n {
                *basis.get_mut(i, a_cols + i) = q.value();
            }
            for j in 0..a_cols {
                let row = basis.row_mut(n + j);
                row[j] = 1;
                for i in 0..n {
                    row[a_cols + i] = q.center(-(self.h_at(i, j) as i128));
                }
            }
            return basis;
        }

        // General path: RREF mod q for arbitrary H (or sub-dimension m < spec.m()).
        let mut mat: Vec<Vec<i64>> = (0..n).map(|r| self.h.row(r)[..m].to_vec()).collect();
        let mut pivots = Vec::new();
        let mut pivot_row = 0usize;
        for col in 0..m {
            if pivot_row == n {
                break;
            }
            let Some(found) = (pivot_row..n).find(|&r| mat[r][col] != 0) else {
                continue;
            };
            mat.swap(pivot_row, found);
            let inv = q
                .inv(mat[pivot_row][col])
                .expect("modulus q must be invertible for general RREF");
            for cell in mat[pivot_row][col..m].iter_mut() {
                *cell = q.pos((*cell as i128) * (inv as i128));
            }
            for r in 0..n {
                if r != pivot_row && mat[r][col] != 0 {
                    let factor = mat[r][col] as i128;
                    let pivot_slice = mat[pivot_row][col..m].to_vec();
                    for (cell, pv) in mat[r][col..m].iter_mut().zip(pivot_slice) {
                        let val = *cell as i128 - factor * (pv as i128);
                        *cell = q.pos(val);
                    }
                }
            }
            pivots.push(col);
            pivot_row += 1;
        }

        let mut is_pivot = vec![false; m];
        for &p in &pivots {
            is_pivot[p] = true;
        }
        let free_cols: Vec<usize> = (0..m).filter(|&c| !is_pivot[c]).collect();

        let mut basis = Matrix::zeros(m, m);
        for (idx, &p) in pivots.iter().enumerate() {
            *basis.get_mut(idx, p) = q.value();
        }
        let p_cnt = pivots.len();
        for (idx, &f) in free_cols.iter().enumerate() {
            let row = basis.row_mut(p_cnt + idx);
            row[f] = 1;
            for (r_idx, &p) in pivots.iter().enumerate() {
                row[p] = q.center(-(mat[r_idx][f] as i128));
            }
        }
        basis
    }

    /// Build the `(m - k1) x (m - k1)` peeled Zone-2 sublattice basis `Lambda_2 = Lambda_q^perp(H_2)`
    /// by peeling the first `k1` parity-check rows of systematic `H = [A | I_n]`.
    pub fn zone2_lattice_basis(&self, k1: usize) -> Matrix<i64> {
        if k1 == 0 {
            return self.qary_lattice_basis(None);
        }
        assert!(
            self.spec.systematic,
            "zone2_lattice_basis requires systematic H = [A | I_n]"
        );
        assert!(
            k1 < self.spec.n(),
            "peel count k1 ({k1}) must be < n ({})",
            self.spec.n()
        );
        let n = self.spec.n();
        let a_cols = self.spec.a_cols();
        let n2 = n - k1;
        let m2 = a_cols + n2;
        let q = self.spec.q;

        let mut basis = Matrix::zeros(m2, m2);
        for i in 0..n2 {
            *basis.get_mut(i, a_cols + i) = q.value();
        }
        for j in 0..a_cols {
            let row = basis.row_mut(n2 + j);
            row[j] = 1;
            for i in 0..n2 {
                row[a_cols + i] = q.center(-(self.h_at(k1 + i, j) as i128));
            }
        }
        basis
    }

    /// Compute the `k1`-coordinate Zone-1 residue `u(v) = -A_1 z mod q` in `[0, q)^{k1}`.
    pub fn zone1_residue(&self, v: &Zone2Vec, k1: usize) -> Zone1Residue {
        let a_cols = self.spec.a_cols();
        let q = self.spec.q;
        let vs = v.as_slice();
        debug_assert!(vs.len() >= a_cols);
        let mut u = vec![0i64; k1];
        for (r, slot) in u.iter_mut().enumerate() {
            let row = self.h.row(r);
            let mut acc: i128 = 0;
            for j in 0..a_cols {
                acc -= (row[j] as i128) * (vs[j] as i128);
            }
            *slot = q.pos(acc);
        }
        Zone1Residue::new(u)
    }

    /// Lift a Zone-2 vector `v = (z, r_2)` and its Zone-1 residue `u` into the full
    /// ambient kernel vector `x = (z, centered(u), r_2) in Lambda_q^perp(H)`.
    pub fn lift_zone2(&self, v: &Zone2Vec, u: &Zone1Residue) -> FullVec {
        let a_cols = self.spec.a_cols();
        let k1 = u.len();
        let q = self.spec.q;
        let vs = v.as_slice();
        let us = u.as_slice();
        debug_assert_eq!(vs.len() + k1, self.spec.m());

        let mut x = vec![0i64; self.spec.m()];
        x[..a_cols].copy_from_slice(&vs[..a_cols]);
        for r in 0..k1 {
            x[a_cols + r] = q.center(us[r] as i128);
        }
        x[a_cols + k1..].copy_from_slice(&vs[a_cols..]);
        FullVec::new(x)
    }

    /// Apply a negacyclic ring rotation `X^shift * x` across all ring blocks of a Module-SIS vector.
    pub fn negacyclic_rotate(&self, x: &FullVec, shift: usize) -> Option<FullVec> {
        let d = self.spec.ring_dim()?;
        let xs = x.as_slice();
        assert_eq!(xs.len(), self.spec.m());
        let shift = shift % (2 * d);
        let mut out = vec![0i64; xs.len()];
        for b in 0..(xs.len() / d) {
            let base = b * d;
            for i in 0..d {
                let raw = i + shift;
                let (dest, sign) = if raw < d {
                    (raw, 1i64)
                } else if raw < 2 * d {
                    (raw - d, -1i64)
                } else {
                    (raw - 2 * d, 1i64)
                };
                out[base + dest] = sign * xs[base + i];
            }
        }
        Some(FullVec::new(out))
    }

    /// Independently verify `x in Z^m` in exact `i128` arithmetic, returning a proof-carrying
    /// `VerifiedSolution` if and only if all modular, nontriviality, and norm checks pass.
    pub fn verify(&self, x: &FullVec) -> (VerificationReport, Option<VerifiedSolution>) {
        let n = self.spec.n();
        let m = self.spec.m();
        let q = self.spec.q;
        let xs = x.as_slice();

        if xs.len() != m {
            let rep = VerificationReport {
                valid: false,
                nonzero: false,
                modular_ok: false,
                norm_ok: false,
                linf: i64::MAX,
                linf_z: i64::MAX,
                linf_r: i64::MAX,
                l2: f64::INFINITY,
                l4: f64::INFINITY,
                l1: i128::MAX,
                nnz: 0,
                l2_over_q: f64::INFINITY,
                max_bound_ratio: f64::INFINITY,
            };
            return (rep, None);
        }

        let a_cols = self.spec.a_cols();
        let mut linf = 0i64;
        let mut linf_z = 0i64;
        let mut linf_r = 0i64;
        let mut norm_ok = true;
        let mut max_ratio = 0.0f64;
        let mut nnz = 0usize;

        for (j, &xi) in xs.iter().enumerate() {
            let ax = xi.abs();
            linf = linf.max(ax);
            if j < a_cols {
                linf_z = linf_z.max(ax);
            } else {
                linf_r = linf_r.max(ax);
            }
            let bj = self.spec.bound_for_coord(j);
            if ax > bj {
                norm_ok = false;
            }
            max_ratio = max_ratio.max(ax as f64 / bj.max(1) as f64);
            if ax > 0 {
                nnz += 1;
            }
        }

        let nontrivial = q.is_nontrivial(xs);
        let mut modular_ok = true;
        for r in 0..n {
            let row = self.h.row(r);
            let mut acc: i128 = 0;
            for c in 0..m {
                acc += (row[c] as i128) * (xs[c] as i128);
            }
            if acc.rem_euclid(q.as_i128()) != 0 {
                modular_ok = false;
                break;
            }
        }

        let l2 = l2_norm(xs);
        let l4 = l4_norm(xs);
        let l1 = l1_norm(xs);
        let valid = nontrivial && modular_ok && norm_ok;

        let report = VerificationReport {
            valid,
            nonzero: nnz > 0 && nontrivial,
            modular_ok,
            norm_ok,
            linf,
            linf_z,
            linf_r,
            l2,
            l4,
            l1,
            nnz,
            l2_over_q: l2 / q.as_f64(),
            max_bound_ratio: max_ratio,
        };
        let sol = valid.then(|| VerifiedSolution::new_verified(x.clone(), report.clone()));
        (report, sol)
    }
}
