use std::f64::consts::{E, PI};

use msis_model::erf_approx;

/// Classical Core-SVP exponent: `0.5 * log2(3/2) ~= 0.29248125`.
pub const C_SVP_CLASSICAL: f64 = 0.292_481_250_360_578_04;

/// Quantum Core-SVP exponent (Laarhoven 2016).
pub const C_SVP_QUANTUM: f64 = 0.265;

/// BDGL16 sieve memory exponent: `0.5 * log2(4/3) ~= 0.20751875`.
pub const C_MEM_SIEVE: f64 = 0.207_518_749_639_421_96;

/// Chen (2013) asymptotic BKZ root-Hermite factor `delta_beta` (accurate for `beta >= 50`).
#[inline]
pub fn delta_bkz(beta: usize) -> f64 {
    let b = beta.max(2) as f64;
    ((b / (2.0 * PI * E)) * (PI * b).powf(1.0 / b)).powf(1.0 / (2.0 * (b - 1.0)))
}

/// Root-Hermite factor `delta_0(beta)` supporting both small empirical blocksizes (`beta < 50`)
/// and Chen's asymptotic formula (`beta >= 50`), matching `lattice-estimator`.
#[inline]
pub fn delta_0(beta: usize) -> f64 {
    if beta <= 2 {
        return 1.02190;
    }
    if beta < 50 {
        // Standard empirical interpolation between LLL (beta=2 -> 1.0219) and BKZ-50 (1.0121)
        const TABLE: &[(usize, f64)] = &[
            (2, 1.02190),
            (10, 1.01850),
            (20, 1.01560),
            (30, 1.01380),
            (40, 1.01280),
            (50, 1.01210),
        ];
        for win in TABLE.windows(2) {
            let (b0, d0) = win[0];
            let (b1, d1) = win[1];
            if beta >= b0 && beta <= b1 {
                let t = (beta - b0) as f64 / (b1 - b0) as f64;
                return d0 + t * (d1 - d0);
            }
        }
    }
    delta_bkz(beta)
}

/// Standard Ducas (EUROCRYPT 2018) dimensions-for-free parameter: `delta_beta^{2 f} <= 4/3`.
#[inline]
pub fn f_ducas(beta: usize) -> usize {
    let d = delta_bkz(beta);
    ((4.0_f64 / 3.0).ln() / (2.0 * d.ln())).floor().max(0.0) as usize
}

/// Conservative Stage-1 D4f schedule matching `[ZZQ26]` Table 6 `f_beta`.
#[inline]
pub fn f_zzq_conservative(beta: usize) -> usize {
    (0.69 * (f_ducas(beta) as f64)).round().max(0.0) as usize
}

/// Exact Lemma 3.2 conditional bucket-pass probability `p_ok(b, rho) = Pr[|X - Y| <= s_r]`
/// for independent `X, Y ~ Unif[0, q/b]` with `rho = s_r / q`.
#[inline]
pub fn p_ok(b: usize, rho: f64) -> f64 {
    let br = (b as f64) * rho;
    if br >= 1.0 {
        1.0
    } else if br <= 0.0 {
        0.0
    } else {
        1.0 - (1.0 - br) * (1.0 - br)
    }
}

/// Lanczos approximation to `ln Gamma(z)` for `z > 0` (relative accuracy `< 1e-13`).
fn lgamma_pos(z: f64) -> f64 {
    const P: [f64; 9] = [
        0.999_999_999_999_809_9,
        676.520_368_121_885_1,
        -1_259.139_216_722_402_8,
        771.323_428_777_653_1,
        -176.615_029_162_140_6,
        12.507_343_278_686_905,
        -0.138_571_095_265_720_12,
        9.984_369_578_019_572e-6,
        1.505_632_735_149_311_6e-7,
    ];
    let z = z - 1.0;
    let mut x = P[0];
    for (i, &c) in P.iter().enumerate().skip(1) {
        x += c / (z + i as f64);
    }
    let t = z + 7.5;
    0.5 * (2.0 * PI).ln() + (z + 0.5) * t.ln() - t + x.ln()
}

/// Exact `log2` of the spherical cap measure `Pr[u . v >= tau]` on `S^{beta - 1}` (Lemma 4.1)
/// via log-shifted Simpson integration.
pub fn p_cap_exact_log2(tau: f64, beta: usize) -> f64 {
    if tau <= 0.0 {
        return -1.0;
    }
    if tau >= 1.0 {
        return -1e9;
    }
    let b = beta as f64;
    let log_c = lgamma_pos(0.5 * b) - 0.5 * PI.ln() - lgamma_pos(0.5 * (b - 1.0));
    let p = 0.5 * (b - 3.0);
    let steps = 400usize;
    let a = tau;
    let upper = (tau + 12.0 / b.sqrt()).min(1.0);
    let h = (upper - a) / (steps as f64);
    let peak = log_c + p * (1.0 - a * a).ln();
    let mut total = 0.0;
    for i in 0..=steps {
        let x = a + (i as f64) * h;
        let val = if x >= 1.0 {
            0.0
        } else {
            (log_c + p * (1.0 - x * x).ln() - peak).exp()
        };
        let w = if i == 0 || i == steps {
            1.0
        } else if i % 2 == 1 {
            4.0
        } else {
            2.0
        };
        total += w * val;
    }
    (peak + (total * h / 3.0).ln()) / std::f64::consts::LN_2
}

/// Exact spherical cap probability `Pr[u . v >= tau]` on `S^{beta - 1}`.
#[inline]
pub fn p_cap_exact(tau: f64, beta: usize) -> f64 {
    2.0_f64.powf(p_cap_exact_log2(tau, beta))
}

/// Piecewise-linear Z-shape GSA returning `(k1_nat, ell_1)` for a `q`-ary lattice
/// of dimension `m` and `log_q`-volume `logq_vol`.
pub fn zshape_k1_l1(m: usize, q: f64, logq_vol: f64, beta: usize) -> (usize, f64) {
    let logd = delta_0(beta).log2();
    let logq = q.log2();
    let slope = 2.0 * logd;
    let vol = logq_vol * logq;
    let mf = m as f64;
    let avg = vol / mf;
    let top0 = avg + (mf - 1.0) * logd;
    let bot0 = avg - (mf - 1.0) * logd;
    if top0 <= logq && bot0 >= 0.0 {
        return (0, 2.0_f64.powf(top0));
    }
    if top0 > logq {
        let rhs = (mf * logq - vol) / logd;
        let m2 = 0.5 * (1.0 + (1.0 + 4.0 * rhs).max(0.0).sqrt());
        let k1 = (mf - m2).round().max(0.0) as usize;
        let bot = logq - 2.0 * ((m.saturating_sub(k1).saturating_sub(1)) as f64) * logd;
        if bot >= 0.0 {
            (k1, q)
        } else {
            let m_sl = logq / slope;
            let k1_2 = ((vol - 0.5 * m_sl * logq) / logq).round().max(0.0) as usize;
            (k1_2, q)
        }
    } else {
        let m_sl = (vol / logd).sqrt();
        let top = 2.0 * m_sl * logd;
        (0, 2.0_f64.powf(top))
    }
}

/// Residual `q`-plateau and `ell_1(Lambda_2)` after peeling `k1` rows.
pub fn l1_after_peel(
    n: usize,
    m: usize,
    q: f64,
    k1: usize,
    beta: usize,
    wz: f64,
    mz: usize,
) -> (usize, f64) {
    let m2 = m - k1;
    let n2 = n - k1;
    let logq = q.log2();
    let vol_bits = (n2 as f64) * logq + (mz as f64) * wz.log2();
    zshape_k1_l1(m2, q, vol_bits / logq, beta)
}

/// Full piecewise-linear Z-shape `log2(||b_i^*||)` profile matching `construct_BKZ_shape` /
/// `lattice-estimator`, returning `(profile, q_plateau, one_plateau)`.
pub fn theoretical_zshape_log2_profile(
    n: usize,
    m: usize,
    q: i64,
    beta: usize,
) -> (Vec<f64>, usize, usize) {
    let lq = (q as f64).log2();
    let slope = -2.0 * delta_0(beta).log2();
    let b_len = ((lq / -slope).floor() as usize).max(1);
    let n1 = m.saturating_sub(n);

    let mut ext = Vec::with_capacity(n + b_len + n1 + 1);
    ext.extend(std::iter::repeat_n(lq, n));
    for i in 1..=b_len {
        ext.push((lq + (i as f64) * slope).max(0.0));
    }
    ext.extend(std::iter::repeat_n(0.0, n1));

    let glv = (n as f64) * lq;
    let mut x = 0usize;
    let mut lv: f64 = ext[..m].iter().sum();
    while lv > glv && x + m < ext.len() {
        lv -= ext[x];
        lv += ext[x + m];
        x += 1;
    }

    let mut prof = ext[x..(x + m)].to_vec();
    let q_plat = n.saturating_sub(x);
    let active_b = b_len.min(m.saturating_sub(q_plat)).max(1);
    let diff = glv - lv;
    for v in &mut prof[q_plat..(q_plat + active_b).min(m)] {
        *v = (*v + diff / (active_b as f64)).clamp(0.0, lq);
    }
    let one_plat = prof.iter().rev().take_while(|&&v| v <= 0.05).count();
    (prof, q_plat, one_plat)
}

/// Coordinatewise Zone-2 survival `log2` probability under the subspace Gaussian proxy
/// (Royen's Gaussian Correlation Inequality, Corollary 2.5).
#[inline]
pub fn p_z2_log2(sigma: f64, s_z: f64, m_z: usize, s_r: f64, m_r2: usize, wz: f64) -> f64 {
    let sig_z = sigma / wz;
    let pz = erf_approx(s_z / (std::f64::consts::SQRT_2 * sig_z));
    let pr = erf_approx(s_r / (std::f64::consts::SQRT_2 * sigma));
    if pz <= 0.0 || pr <= 0.0 {
        return -1e9;
    }
    (m_z as f64) * pz.log2() + (m_r2 as f64) * pr.log2()
}

/// Exact iterated truncated-triangular Zone-1 survival probabilities `p_surv(r_step, j)`
/// for re-checks `j = 1..=max_age` (Section 4.2).
pub fn iterated_trunc_tri_surv(r_step: f64, max_age: usize, n_bins: usize) -> Vec<f64> {
    let dx = 2.0 / ((n_bins - 1) as f64);
    let xs: Vec<f64> = (0..n_bins).map(|i| -1.0 + (i as f64) * dx).collect();
    let mut f = vec![0.5; n_bins];
    let s_init: f64 = f.iter().sum::<f64>() * dx;
    for v in &mut f {
        *v /= s_init;
    }
    let m_conv = 2 * n_bins - 1;
    let mut survs = Vec::with_capacity(max_age);
    for _ in 0..max_age {
        let mut conv = vec![0.0_f64; m_conv];
        for i in 0..n_bins {
            let fi = f[i];
            for j in 0..n_bins {
                conv[i + (n_bins - 1 - j)] += fi * f[j] * dx;
            }
        }
        let lim = 1.0 / r_step;
        let mut p_s = 0.0;
        for (idx, &cval) in conv.iter().enumerate() {
            let z = -2.0 + (idx as f64) * dx;
            if z.abs() <= lim {
                p_s += cval * dx;
            }
        }
        survs.push(p_s);
        let mut f_new = Vec::with_capacity(n_bins);
        for &u in &xs {
            let z = u / r_step;
            let pos = (z + 2.0) / dx;
            let k = pos.floor() as isize;
            let val = if k < 0 || (k as usize) >= m_conv - 1 {
                0.0
            } else {
                let ku = k as usize;
                let frac = pos - (k as f64);
                (1.0 - frac) * conv[ku] + frac * conv[ku + 1]
            };
            f_new.push(val / (r_step * p_s));
        }
        let s_tot: f64 = f_new.iter().sum::<f64>() * dx;
        for v in &mut f_new {
            *v /= s_tot;
        }
        f = f_new;
    }
    survs
}
