use std::collections::VecDeque;

use msis_model::canonicalize_sign;
use rand::Rng;

pub use crate::enumeration::{enumerate_short_pool, EnumPoolParams};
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
