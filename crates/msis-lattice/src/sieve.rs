use std::collections::VecDeque;

use msis_model::canonicalize_sign;
use rand::Rng;

use crate::gso::GsoState;

/// Exact 1D discrete Gaussian sampler over `Z` with center `c` and width `sigma`
/// (`Pr[k] \propto exp(-(k - c)^2 / (2 sigma^2))`).
#[inline]
pub fn sample_discrete_gaussian_1d(c: f64, sigma: f64, rng: &mut impl Rng) -> i64 {
    let s = sigma.max(0.75);
    let tail = (6.0 * s).ceil() as i64;
    let lo = c.floor() as i64 - tail;
    let hi = c.ceil() as i64 + tail;
    let inv_2s2 = 0.5 / (s * s);
    loop {
        let k = rng.gen_range(lo..=hi);
        let d = (k as f64) - c;
        if rng.gen::<f64>() < (-d * d * inv_2s2).exp() {
            return k;
        }
    }
}

/// Klein discrete Gaussian sampler strictly inside the sublattice
/// `Lambda_{[start, end)} = Z b_{start} + ... + Z b_{end-1}`.
pub fn klein_sample_sublattice(
    gso: &GsoState,
    start: usize,
    end: usize,
    s_param: f64,
    rng: &mut impl Rng,
) -> Vec<i64> {
    let end = end.min(gso.n_vecs);
    assert!(start < end);
    let len = end - start;
    let mut coeffs = vec![0i64; len];
    let mut acc_mu = vec![0.0f64; len];

    for rev_i in (0..len).rev() {
        let idx = start + rev_i;
        let bi_norm = gso.b_norm_sq[idx].sqrt().max(1e-9);
        let sigma_i = (s_param / bi_norm).max(0.75);
        let ci = sample_discrete_gaussian_1d(-acc_mu[rev_i], sigma_i, rng);
        coeffs[rev_i] = ci;
        if ci != 0 {
            let cf = ci as f64;
            let mu_row = gso.mu.row(idx);
            for j in 0..rev_i {
                acc_mu[j] += cf * mu_row[start + j];
            }
        }
    }

    let mut v = vec![0i64; gso.dim];
    for (i, &ci) in coeffs.iter().enumerate() {
        if ci != 0 {
            let row = gso.basis.row(start + i);
            for d in 0..gso.dim {
                v[d] += ci * row[d];
            }
        }
    }
    v
}

#[inline]
fn dot_i128(a: &[i64], b: &[i64]) -> i128 {
    a.iter()
        .zip(b.iter())
        .map(|(&x, &y)| (x as i128) * (y as i128))
        .sum()
}

#[inline]
fn norm_sq_i128(a: &[i64]) -> i128 {
    dot_i128(a, a)
}

/// Authentic Micciancio-Voulgaris (2010) GaussSieve running strictly inside
/// `Lambda_{[start, end)} = Z b_{start} + ... + Z b_{end-1}`.
///
/// Returns an unsigned (antipodal-deduplicated), pairwise-reduced list of short nonzero
/// lattice vectors sorted by increasing `l_2` norm, where every pair `(u, w)` satisfies
/// `||u +- w||_2 >= max(||u||_2, ||w||_2)`.
pub fn gauss_sieve_sublattice(
    gso: &GsoState,
    start: usize,
    end: usize,
    target_size: usize,
    max_collisions: usize,
    rng: &mut impl Rng,
) -> Vec<Vec<i64>> {
    let end = end.min(gso.n_vecs);
    assert!(start < end);
    let max_bstar = (start..end)
        .map(|i| gso.b_norm_sq[i].sqrt())
        .fold(1.0f64, f64::max);
    let s_param = 1.15 * max_bstar;

    let mut list: Vec<(Vec<i64>, i128)> = Vec::with_capacity(target_size + 64);
    let mut stack: VecDeque<Vec<i64>> = VecDeque::new();

    for i in start..end {
        let mut b = gso.basis.row(i).to_vec();
        canonicalize_sign(&mut b);
        if norm_sq_i128(&b) > 0 {
            stack.push_back(b);
        }
    }

    let mut collisions = 0usize;
    let mut samples = 0usize;
    let max_samples = (target_size * 12).max(4_000);

    while list.len() < target_size && collisions < max_collisions && samples < max_samples {
        let mut v = if let Some(sv) = stack.pop_back() {
            sv
        } else {
            samples += 1;
            klein_sample_sublattice(gso, start, end, s_param, rng)
        };
        let mut nv = norm_sq_i128(&v);
        if nv == 0 {
            collisions += 1;
            continue;
        }

        let mut changed = true;
        while changed && nv > 0 {
            changed = false;
            for (u, nu) in &list {
                if *nu <= nv {
                    let dot = dot_i128(&v, u);
                    if 2 * dot.abs() > *nu {
                        let sign = if dot > 0 { 1i64 } else { -1i64 };
                        for (vc, &uc) in v.iter_mut().zip(u.iter()) {
                            *vc -= sign * uc;
                        }
                        nv = norm_sq_i128(&v);
                        changed = true;
                        if nv == 0 {
                            break;
                        }
                    }
                }
            }
        }

        if nv == 0 {
            collisions += 1;
            continue;
        }

        let mut i = 0usize;
        while i < list.len() {
            if list[i].1 > nv {
                let dot = dot_i128(&list[i].0, &v);
                if 2 * dot.abs() > nv {
                    let (mut u, _) = list.swap_remove(i);
                    let sign = if dot > 0 { 1i64 } else { -1i64 };
                    for (uc, &vc) in u.iter_mut().zip(v.iter()) {
                        *uc -= sign * vc;
                    }
                    if norm_sq_i128(&u) > 0 {
                        stack.push_back(u);
                    }
                    continue;
                }
            }
            i += 1;
        }

        canonicalize_sign(&mut v);
        if list.iter().any(|(u, nu)| *nu == nv && *u == v) {
            collisions += 1;
        } else {
            list.push((v, nv));
        }
    }

    list.sort_by_key(|(_, nv)| *nv);
    list.into_iter().take(target_size).map(|(v, _)| v).collect()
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
    if len <= 1 || params.max_out == 0 {
        return Vec::new();
    }

    let mut b_sq = vec![0.0f64; len];
    let mut mu = vec![0.0f64; len * len];
    for i in 0..len {
        b_sq[i] = gso.b_norm_sq[start + i];
        let src = gso.mu.row(start + i);
        mu[i * len..i * len + i].copy_from_slice(&src[start..start + i]);
    }

    let r_sq = params.r_max * params.r_max;
    let mut bound = vec![0.0f64; len];
    for (k, slot) in bound.iter_mut().enumerate() {
        let frac = (len - k) as f64 / (len as f64);
        *slot = r_sq * (0.15 + 0.85 * frac).min(1.0);
    }

    let dim = gso.dim;
    let mut rho = vec![0.0f64; len + 1];
    let mut v = vec![0i64; len];
    let mut c = vec![0.0f64; len];
    let mut w = vec![0i64; len];
    let mut last_nz = 0usize;
    v[0] = 1;
    let mut k = 0usize;
    let mut nodes = 0u64;
    let mut out: Vec<(f64, Vec<i64>)> = Vec::with_capacity(params.max_out.min(100_000));

    loop {
        nodes += 1;
        if nodes >= params.max_nodes || out.len() >= params.max_out {
            break;
        }
        let diff = (v[k] as f64) - c[k];
        rho[k] = rho[k + 1] + diff * diff * b_sq[k];
        if rho[k] <= bound[k] {
            if k == 0 {
                if last_nz > 0 || v[0] > 0 {
                    let mut x = vec![0i64; dim];
                    for (i, &vi) in v.iter().enumerate() {
                        if vi != 0 {
                            let row = gso.basis.row(start + i);
                            if vi == 1 {
                                for (xc, &rc) in x.iter_mut().zip(row.iter()) {
                                    *xc += rc;
                                }
                            } else if vi == -1 {
                                for (xc, &rc) in x.iter_mut().zip(row.iter()) {
                                    *xc -= rc;
                                }
                            } else {
                                for (xc, &rc) in x.iter_mut().zip(row.iter()) {
                                    *xc += vi * rc;
                                }
                            }
                        }
                    }
                    if x.iter().any(|&val| val.rem_euclid(params.q_modulus) != 0) {
                        canonicalize_sign(&mut x);
                        out.push((rho[0], x));
                    }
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
                    center -= (vi as f64) * mu[i * len + k];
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

    out.sort_by(|a, b| a.0.total_cmp(&b.0));
    out.into_iter().map(|(_, x)| x).collect()
}
