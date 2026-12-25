use std::time::Instant;

use msis_model::{Matrix, SisInstance};
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha20Rng;

use crate::bkz::{bkz_reduce, BkzParams};
use crate::gso::GsoState;
use crate::sieve::gauss_sieve_sublattice;

use super::spherical_split_sieve::{SphericalSplitSieveConfig, SphericalSplitSieveSolver};
use super::{BestCandidate, SisSolver, SolveOutcome, SolveStats, SolverConfig};

fn mod_inv_i64(a: i64, m: i64) -> i64 {
    let mut t = 0i64;
    let mut newt = 1i64;
    let mut r = m;
    let mut newr = a.rem_euclid(m);
    while newr != 0 {
        let q = r / newr;
        let tmp_t = t - q * newt;
        t = newt;
        newt = tmp_t;
        let tmp_r = r - q * newr;
        r = newr;
        newr = tmp_r;
    }
    assert_eq!(r, 1, "mod_inv_i64 requires gcd(a, m) == 1");
    t.rem_euclid(m)
}

fn gcd_i64(mut a: i64, mut b: i64) -> i64 {
    a = a.abs();
    b = b.abs();
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

/// Deterministic binary Extended Hamming parity-check matrix over `F_2` (`d_min = 4`,
/// `r = ceil(log2 m) + 1`), raising `lambda_1(q Lambda_2^perp(C))` from `q` to `2q`.
pub fn extended_hamming_parity_check(m: usize) -> Vec<Vec<i64>> {
    let mut k = 1usize;
    while (1usize << k) < m.max(2) {
        k += 1;
    }
    let r = k + 1;
    let mut c = vec![vec![0i64; m]; r];
    for col in 0..m {
        c[0][col] = 1;
        for (bit, row) in c.iter_mut().skip(1).take(k).enumerate() {
            row[col] = ((col >> bit) & 1) as i64;
        }
    }
    c
}

/// Deterministic seeded parity-check matrix `C in F_{p'}^{r x m}`.
pub fn random_coprime_parity_check(
    m: usize,
    r_rows: usize,
    p_code: i64,
    seed: u64,
) -> Vec<Vec<i64>> {
    assert!(p_code >= 2);
    let mut rng = ChaCha20Rng::seed_from_u64(seed);
    (0..r_rows)
        .map(|_| (0..m).map(|_| rng.gen_range(0..p_code)).collect())
        .collect()
}

/// Construct an exact integer row basis of the Coprime-Code sublattice
/// `Lambda' = Lambda(base) cap {x in Z^m : parity_check * x == 0 mod p_code}`.
///
/// For any prime `p_code` coprime to `q`, `Lambda' subset Lambda_q^perp(H)` has exact index
/// `(p_code)^rank(parity_check)` and eliminates all trivial `q Z^m` vectors failing `C x == 0 mod p'`.
pub fn coprime_code_sublattice_basis(
    base: &Matrix<i64>,
    parity_check: &[Vec<i64>],
    p_code: i64,
) -> Matrix<i64> {
    let m = base.rows();
    assert_eq!(m, base.cols(), "base must be a square full-rank row basis");
    let r = parity_check.len();
    if r == 0 {
        return base.clone();
    }
    assert!(p_code >= 2, "p_code must be >= 2");

    let mut mat = vec![vec![0i64; m]; r];
    for (i, c_row) in parity_check.iter().enumerate() {
        assert_eq!(c_row.len(), m);
        for (k, cell) in mat[i].iter_mut().enumerate() {
            let mut acc = 0i128;
            let row_k = base.row(k);
            for (j, &cj) in c_row.iter().enumerate() {
                acc += (cj as i128) * (row_k[j] as i128);
            }
            *cell = acc.rem_euclid(p_code as i128) as i64;
        }
    }

    let mut pivots = Vec::new();
    let mut row_idx = 0usize;
    for col in 0..m {
        if row_idx >= r {
            break;
        }
        let Some(p_row) = (row_idx..r).find(|&i| mat[i][col] != 0) else {
            continue;
        };
        mat.swap(row_idx, p_row);
        let inv = mod_inv_i64(mat[row_idx][col], p_code);
        for cell in &mut mat[row_idx][col..m] {
            *cell = (*cell * inv).rem_euclid(p_code);
        }
        let piv_slice = mat[row_idx][col..m].to_vec();
        for (i, row) in mat.iter_mut().enumerate() {
            if i != row_idx && row[col] != 0 {
                let factor = row[col];
                for (cell, &pv) in row[col..m].iter_mut().zip(piv_slice.iter()) {
                    *cell = (*cell - factor * pv).rem_euclid(p_code);
                }
            }
        }
        pivots.push(col);
        row_idx += 1;
    }

    let mut is_piv = vec![false; m];
    for &p in &pivots {
        is_piv[p] = true;
    }
    let free_cols: Vec<usize> = (0..m).filter(|&c| !is_piv[c]).collect();

    let mut b_prime = Matrix::zeros(m, m);
    let mut out_row = 0usize;
    for &fcol in &free_cols {
        let mut vec_x = base.row(fcol).to_vec();
        for (t, &pcol) in pivots.iter().enumerate() {
            let coeff = mat[t][fcol];
            let c_cent = if coeff > p_code / 2 {
                coeff - p_code
            } else {
                coeff
            };
            if c_cent != 0 {
                let bp = base.row(pcol);
                for (vx, &bpj) in vec_x.iter_mut().zip(bp.iter()) {
                    *vx -= c_cent * bpj;
                }
            }
        }
        b_prime.row_mut(out_row).copy_from_slice(&vec_x);
        out_row += 1;
    }
    for &pcol in &pivots {
        let bk = base.row(pcol);
        for (dst, &src) in b_prime.row_mut(out_row).iter_mut().zip(bk.iter()) {
            *dst = p_code * src;
        }
        out_row += 1;
    }
    b_prime
}

/// Count exact trivial `q Z^m` rows in `basis` (`b_i == 0 mod q` in every coordinate).
///
/// Unlike `GsoState::q_plateau_len(q)` (which tests `||b_i^*|| >= 0.99 q`), this cleanly
/// distinguishes genuine short vectors of norm `> q` on a Coprime-Code sublattice from
/// trapped trivial `q Z^m` vectors.
pub fn count_trivial_q_basis_rows(basis: &Matrix<i64>, q: i64) -> usize {
    basis
        .row_iter()
        .filter(|row| row.iter().all(|&x| x.rem_euclid(q) == 0))
        .count()
}

/// Configuration for `CoprimeCodeSolver` (supports both `L = 1` plain `l_2`-BKZ on `Lambda'`
/// when `peel_k1 == 0` and Coprime-Code Under-Peeling + Spherical Split-Sieve when `peel_k1 > 0`).
#[derive(Debug, Clone)]
pub struct CoprimeCodeConfig {
    /// Small prime `p'` coprime to `q` (default `2`).
    pub p_code: i64,
    /// Number of parity-check rows `r`. When `None` and `p_code == 2`, uses the deterministic
    /// binary Extended Hamming code (`d_min = 4`); otherwise defaults to `r = 12`.
    pub r_rows: Option<usize>,
    /// Number of Zone-1 rows peeled before applying the Coprime-Code sublattice to `Lambda_2`
    /// (`0` = direct single-vector `L = 1` attack on `Lambda'`).
    pub peel_k1: usize,
    pub beta_sub_override: Option<usize>,
    pub pool_size: usize,
    pub max_collisions: usize,
    pub tau_z2: f64,
    pub list_cap: usize,
}

impl Default for CoprimeCodeConfig {
    fn default() -> Self {
        Self {
            p_code: 2,
            r_rows: None,
            peel_k1: 0,
            beta_sub_override: None,
            pool_size: 1600,
            max_collisions: 4000,
            tau_z2: 0.22,
            list_cap: 2400,
        }
    }
}

/// Concrete Coprime-Code Sublattice solver (`Lambda' = Lambda_q^perp(H) cap Lambda_{p'}^perp(C)`).
///
/// Algebraically removes short trivial vectors of `q Z^m` before plain `l_2`-BKZ, constructively
/// realizing a smooth random-lattice GSA profile (`peel_k1 == 0`) or enabling Coprime-Code
/// Under-Peeling combined with Staggered Spherical Zone-1 Split-Sieve (`peel_k1 > 0`).
#[derive(Debug, Clone, Default)]
pub struct CoprimeCodeSolver {
    pub cfg: CoprimeCodeConfig,
}

impl CoprimeCodeSolver {
    pub fn with_config(cfg: CoprimeCodeConfig) -> Self {
        Self { cfg }
    }
}

impl SisSolver for CoprimeCodeSolver {
    fn name(&self) -> &str {
        if self.cfg.peel_k1 == 0 {
            "coprime-code"
        } else {
            "coprime-code-split"
        }
    }

    fn solve(&self, inst: &SisInstance, cfg: &SolverConfig) -> SolveOutcome {
        let t0 = Instant::now();
        let q = inst.modulus();
        if self.cfg.p_code < 2 || gcd_i64(self.cfg.p_code, q.value()) != 1 {
            return SolveOutcome {
                solver: self.name().into(),
                verified: None,
                best_vector: None,
                best_linf: i64::MAX,
                best_l2: f64::INFINITY,
                stats: SolveStats {
                    notes: format!(
                        "p_code={} must be >= 2 and coprime to q={}",
                        self.cfg.p_code,
                        q.value()
                    ),
                    ..SolveStats::default()
                },
            };
        }

        let k1 = self.cfg.peel_k1;
        if k1 > 0 && (!inst.spec().systematic || k1 >= inst.spec().n()) {
            return SolveOutcome {
                solver: self.name().into(),
                verified: None,
                best_vector: None,
                best_linf: i64::MAX,
                best_l2: f64::INFINITY,
                stats: SolveStats {
                    notes: "peel_k1 > 0 requires systematic H = [A | I_n] with k1 < n".into(),
                    ..SolveStats::default()
                },
            };
        }

        let base = if k1 == 0 {
            inst.qary_lattice_basis(cfg.sub_m)
        } else {
            inst.zone2_lattice_basis(k1)
        };
        let sub_m = base.cols();
        let c_mat = match (self.cfg.p_code, self.cfg.r_rows) {
            (2, None) => extended_hamming_parity_check(sub_m),
            (p, Some(r)) => random_coprime_parity_check(sub_m, r, p, cfg.seed ^ 0xC0DE_5017),
            (p, None) => random_coprime_parity_check(sub_m, 12, p, cfg.seed ^ 0xC0DE_5017),
        };
        let r_used = c_mat.len();
        let b_prime = coprime_code_sublattice_basis(&base, &c_mat, self.cfg.p_code);

        let mut gso = GsoState::new(b_prime, None);
        let bkz_res = bkz_reduce(
            &mut gso,
            &BkzParams {
                delta: 0.99,
                max_blocksize: cfg.max_blocksize.clamp(2, 48),
                max_tours_per_beta: 5,
                max_enum_nodes: 2_000_000,
                time_budget_ms: cfg.time_budget_ms,
                target_s: if k1 == 0 {
                    Some(inst.spec().bound.bound_r())
                } else {
                    None
                },
                q_modulus: Some(q.value()),
            },
        );
        gso.recompute_from(0);
        let triv_q = count_trivial_q_basis_rows(&gso.basis, q.value());

        let beta_sub = self
            .cfg
            .beta_sub_override
            .unwrap_or_else(|| ((sub_m * 11) / 40).clamp(16, 48))
            .min(sub_m);
        let mut rng = ChaCha20Rng::seed_from_u64(cfg.seed ^ 0x5912_C0DE);
        // Sieve strictly from index 0: on a Coprime-Code sublattice, head vectors with ||b_i^*|| > q
        // are genuine short vectors of Lambda' rather than a trapped q-plateau.
        let raw_pool = gauss_sieve_sublattice(
            &gso,
            0,
            beta_sub,
            self.cfg.pool_size,
            self.cfg.max_collisions,
            &mut rng,
        );

        if k1 > 0 {
            let split = SphericalSplitSieveSolver::with_config(SphericalSplitSieveConfig {
                k1_override: Some(k1),
                beta_sub_override: Some(beta_sub),
                pool_size: self.cfg.pool_size,
                max_collisions: self.cfg.max_collisions,
                tau_z2: self.cfg.tau_z2,
                list_cap: self.cfg.list_cap,
            });
            let label = format!("code(p'={},r={})", self.cfg.p_code, r_used);
            let mut out = split
                .solve_from_pool(inst, k1, raw_pool, &label)
                .unwrap_or_else(|e| SolveOutcome {
                    solver: self.name().into(),
                    verified: None,
                    best_vector: None,
                    best_linf: i64::MAX,
                    best_l2: f64::INFINITY,
                    stats: SolveStats {
                        notes: e,
                        ..SolveStats::default()
                    },
                });
            out.solver = self.name().into();
            out.stats.wall_ms = t0.elapsed().as_millis() as u64;
            out.stats.svp_calls = bkz_res.svp_calls;
            out.stats.max_blocksize_used = bkz_res.max_beta_reached;
            out.stats.q_plateau_len = Some(triv_q);
            out.stats.notes = format!(
                "p'={}, r={}, triv_q={triv_q}, beta_sub={beta_sub}, {}",
                self.cfg.p_code, r_used, out.stats.notes
            );
            return out;
        }

        // Direct single-vector L = 1 scan across reduced basis + GaussSieve pool on Lambda'.
        let mut best = BestCandidate::default();
        for row in gso.basis.row_iter() {
            best.inspect_sub_slice(inst, row, sub_m, true);
        }
        for v in &raw_pool {
            best.inspect_sub_slice(inst, v, sub_m, true);
        }

        SolveOutcome {
            solver: self.name().into(),
            verified: best.verified,
            best_vector: best.best_vector,
            best_linf: best.best_linf,
            best_l2: best.best_l2,
            stats: SolveStats {
                wall_ms: t0.elapsed().as_millis() as u64,
                svp_calls: bkz_res.svp_calls,
                max_blocksize_used: bkz_res.max_beta_reached,
                iterations: (gso.n_vecs + raw_pool.len()) as u64,
                q_plateau_len: Some(triv_q),
                notes: format!(
                    "p'={}, r={}, triv_q={triv_q}, beta_sub={beta_sub}, |pool|={}",
                    self.cfg.p_code,
                    r_used,
                    raw_pool.len()
                ),
            },
        }
    }
}
