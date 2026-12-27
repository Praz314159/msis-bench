use std::time::Instant;

use msis_model::canonicalize_sign;

use crate::gso::GsoState;

/// Configuration for single-shortest-vector Schnorr-Euchner enumeration on a projected block.
#[derive(Debug, Clone, Copy)]
pub(crate) struct SvpEnumConfig {
    /// Maximum enumeration tree nodes to visit.
    pub max_nodes: u64,
    /// Optional wall-clock deadline checked every 4096 nodes.
    pub deadline: Option<Instant>,
    /// Initial squared-norm acceptance ratio relative to `b_sq[0]` (must be `< 1.0`).
    pub init_radius_factor: f64,
    /// Minimum block dimension at which conservative linear/power pruning activates.
    pub prune_min_len: usize,
    /// Lower bound of the pruning curve at the deepest level.
    pub prune_floor: f64,
    /// Exponent controlling pruning curvature (`frac.powf(prune_exp)`).
    pub prune_exp: f64,
}

/// Configuration for pruned Schnorr-Euchner bounded-radius short-vector pool enumeration.
#[derive(Debug, Clone, Copy)]
pub struct EnumPoolParams {
    /// Leading sublattice dimension `d` (`Lambda_{[start, start + d)}`).
    pub dim: usize,
    /// Euclidean norm cutoff `||v||_2 <= r_max`.
    pub r_max: f64,
    /// Maximum number of vectors collected.
    pub max_out: usize,
    /// Maximum enumeration tree nodes visited.
    pub max_nodes: u64,
    /// Modulus `q` for filtering out trivial `q Z^m` vectors.
    pub q_modulus: i64,
}

/// Input context for the shared Schnorr-Euchner depth-first search loop.
struct EnumCtx<'a> {
    b_sq: &'a [f64],
    mu: &'a [f64],
    len: usize,
    prune: &'a [f64],
    init_radius_sq: f64,
    max_nodes: u64,
    deadline: Option<Instant>,
}

/// Core zig-zag Schnorr-Euchner depth-first enumeration loop shared across BKZ SVP
/// subroutines and bounded-radius short-vector pool harvesting.
///
/// Visits leaves `(coeffs, last_nz, leaf_rho_sq)` where `rho[k] < radius_sq * prune[k]`.
/// The `on_leaf` callback may tighten `radius_sq` (SVP mode) and returns `true` to continue
/// searching or `false` to halt immediately (e.g., once `max_out` vectors are collected).
fn run_schnorr_euchner<F>(ctx: &EnumCtx<'_>, mut on_leaf: F)
where
    F: FnMut(&[i64], usize, f64, &mut f64) -> bool,
{
    let len = ctx.len;
    let mut radius_sq = ctx.init_radius_sq;
    if len <= 1 || ctx.max_nodes == 0 || radius_sq <= 0.0 {
        return;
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
        if nodes >= ctx.max_nodes {
            break;
        }
        if (nodes & 4095) == 0 {
            if let Some(dl) = ctx.deadline {
                if Instant::now() >= dl {
                    break;
                }
            }
        }

        let diff = (v[k] as f64) - c[k];
        rho[k] = rho[k + 1] + diff * diff * ctx.b_sq[k];

        if rho[k] < radius_sq * ctx.prune[k] {
            if k == 0 {
                if !on_leaf(&v, last_nz, rho[0], &mut radius_sq) {
                    break;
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
                    center -= (vi as f64) * ctx.mu[i * len + k];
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
}

/// Enumerate a projected sub-block `(b_sq, mu)` of dimension `len` for a coefficient vector
/// strictly shorter than `b_0`.
pub(crate) fn enumerate_svp_block(
    b_sq: &[f64],
    mu: &[f64],
    len: usize,
    cfg: &SvpEnumConfig,
) -> Option<(Vec<i64>, f64)> {
    if len <= 1 || b_sq.len() < len || mu.len() < len * len {
        return None;
    }

    let mut prune = vec![1.0f64; len];
    if len >= cfg.prune_min_len {
        let span = 1.0 - cfg.prune_floor;
        for (k, pb) in prune.iter_mut().enumerate() {
            let frac = (len - k) as f64 / (len as f64);
            *pb = (cfg.prune_floor + span * frac.powf(cfg.prune_exp)).min(1.0);
        }
    }

    let mut best_rho = cfg.init_radius_factor * b_sq[0];
    let mut best_x: Option<Vec<i64>> = None;

    run_schnorr_euchner(
        &EnumCtx {
            b_sq,
            mu,
            len,
            prune: &prune,
            init_radius_sq: best_rho,
            max_nodes: cfg.max_nodes,
            deadline: cfg.deadline,
        },
        |v, last_nz, leaf_rho, radius_sq| {
            if last_nz > 0 || v[0].abs() > 1 {
                best_rho = leaf_rho;
                *radius_sq = leaf_rho;
                best_x = Some(v.to_vec());
            }
            true
        },
    );

    best_x.map(|x| (x, best_rho))
}

/// Reconstruct an exact `i64` linear combination `sum_i coeffs[i] * basis[start + i]` using
/// `i128` intermediates, returning `None` if any coordinate would overflow `i64`.
pub(crate) fn combine_basis_rows_checked(
    gso: &GsoState,
    start: usize,
    coeffs: &[i64],
) -> Option<Vec<i64>> {
    let dim = gso.dim;
    let mut acc = vec![0i128; dim];
    for (i, &vi) in coeffs.iter().enumerate() {
        if vi == 0 {
            continue;
        }
        let row = gso.basis.row(start + i);
        if vi == 1 {
            for (ac, &rc) in acc.iter_mut().zip(row.iter()) {
                *ac = ac.checked_add(i128::from(rc))?;
            }
        } else if vi == -1 {
            for (ac, &rc) in acc.iter_mut().zip(row.iter()) {
                *ac = ac.checked_sub(i128::from(rc))?;
            }
        } else {
            let vi128 = i128::from(vi);
            for (ac, &rc) in acc.iter_mut().zip(row.iter()) {
                let prod = vi128.checked_mul(i128::from(rc))?;
                *ac = ac.checked_add(prod)?;
            }
        }
    }
    let mut out = Vec::with_capacity(dim);
    for val in acc {
        out.push(i64::try_from(val).ok()?);
    }
    Some(out)
}

/// Pruned Schnorr-Euchner bounded-radius enumeration of genuine `L = 1` short lattice vectors
/// `||v||_2 <= params.r_max` inside `Lambda_{[start, start + params.dim)}`.
///
/// Returns canonicalized (antipodal-deduplicated) non-trivial vectors sorted by increasing
/// Euclidean norm. On a well-reduced `BKZ-38..42` head block, this harvests tens of thousands
/// of true `L = 1` vectors near the Gaussian Heuristic in ~1-4 seconds without pairwise
/// `O(|L|^2)` GaussSieve stalls.
pub fn enumerate_short_pool(
    gso: &GsoState,
    start: usize,
    params: &EnumPoolParams,
) -> Vec<Vec<i64>> {
    let end = (start + params.dim).min(gso.n_vecs);
    let len = end.saturating_sub(start);
    if len <= 1 || params.max_out == 0 || params.r_max <= 0.0 {
        return Vec::new();
    }

    let mut b_sq = vec![0.0f64; len];
    let mut mu = vec![0.0f64; len * len];
    for i in 0..len {
        b_sq[i] = gso.b_norm_sq[start + i];
        let src = gso.mu.row(start + i);
        mu[i * len..i * len + i].copy_from_slice(&src[start..start + i]);
    }

    let mut prune = vec![0.0f64; len];
    for (k, slot) in prune.iter_mut().enumerate() {
        let frac = (len - k) as f64 / (len as f64);
        *slot = (0.15 + 0.85 * frac).min(1.0);
    }

    let r_sq = params.r_max * params.r_max * (1.0 + 1e-12);
    let q_modulus = params.q_modulus;
    let max_out = params.max_out;
    let mut out: Vec<(f64, Vec<i64>)> = Vec::with_capacity(max_out.min(100_000));

    run_schnorr_euchner(
        &EnumCtx {
            b_sq: &b_sq,
            mu: &mu,
            len,
            prune: &prune,
            init_radius_sq: r_sq,
            max_nodes: params.max_nodes,
            deadline: None,
        },
        |v, last_nz, leaf_rho, _| {
            if last_nz > 0 || v[0] > 0 {
                if let Some(mut x) = combine_basis_rows_checked(gso, start, v) {
                    if x.iter().any(|&val| val.rem_euclid(q_modulus) != 0) {
                        canonicalize_sign(&mut x);
                        out.push((leaf_rho, x));
                    }
                }
            }
            out.len() < max_out
        },
    );

    out.sort_by(|a, b| a.0.total_cmp(&b.0));
    out.into_iter().map(|(_, x)| x).collect()
}

#[cfg(test)]
mod tests {
    use msis_model::Matrix;

    use super::*;

    #[test]
    fn svp_enum_finds_shorter_combination_and_checked_combine_rejects_overflow() {
        // 2D lattice with b_0 = [10, 0], b_1 = [10, 1] -> b_1 - b_0 = [0, 1] has norm^2 = 1 << 100.
        let mat = Matrix::from_rows(&[vec![10, 0], vec![10, 1]]);
        let gso = GsoState::new(mat, None);
        let b_sq = [gso.b_norm_sq[0], gso.b_norm_sq[1]];
        let mu = [0.0, 0.0, *gso.mu.get(1, 0), 0.0];
        let (coeffs, rho) = enumerate_svp_block(
            &b_sq,
            &mu,
            2,
            &SvpEnumConfig {
                max_nodes: 10_000,
                deadline: None,
                init_radius_factor: 0.999_999,
                prune_min_len: 20,
                prune_floor: 0.35,
                prune_exp: 0.75,
            },
        )
        .expect("must find strictly shorter vector [0, 1]");
        assert!((rho - 1.0).abs() < 1e-9);
        let combined = combine_basis_rows_checked(&gso, 0, &coeffs).expect("fits in i64");
        assert_eq!(combined[0], 0);
        assert_eq!(combined[1].abs(), 1);

        // Checked combination must return None rather than saturating when i64 would overflow.
        let huge = Matrix::from_rows(&[vec![i64::MAX / 2, 0], vec![i64::MAX / 2, 1]]);
        let gso_huge = GsoState::new(huge, None);
        assert!(
            combine_basis_rows_checked(&gso_huge, 0, &[2, 2]).is_none(),
            "i64 overflow must be rejected cleanly"
        );
    }
}
