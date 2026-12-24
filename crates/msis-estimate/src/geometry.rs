use std::f64::consts::{E, LN_2, PI, SQRT_2};
use std::sync::OnceLock;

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

/// Fast, high-accuracy `log2` spherical cap measure `Pr[u . v >= tau]` on `S^{dim - 1}`
/// supporting arbitrary `dim >= 1` (exact asymptotic saddlepoint when `(dim + 1) * tau^2 >= 8`,
/// log-shifted Simpson quadrature otherwise).
#[inline]
pub fn p_cap_fast_log2(tau: f64, dim: usize) -> f64 {
    if dim == 0 {
        return 0.0;
    }
    if tau <= 0.0 {
        return -1.0;
    }
    if tau >= 1.0 {
        return -1e9;
    }
    if dim <= 2 {
        return (tau.min(1.0).acos() / PI).max(1e-300).log2();
    }
    let b = dim as f64;
    let log_b = lgamma_pos(0.5 * (b - 1.0)) + 0.5 * PI.ln() - lgamma_pos(0.5 * b);
    let upper = (0.5 * (b - 1.0) * (1.0 - tau * tau).ln() - ((b - 1.0) * tau).ln() - log_b) / LN_2;
    let corr = (1.0 - (1.0 - tau * tau) / ((b + 1.0) * tau * tau)).max(0.2);
    if (b + 1.0) * tau * tau >= 8.0 {
        return (upper + 0.5 * corr.log2()).min(-1.0);
    }
    let log_c = -log_b;
    let p = 0.5 * (b - 3.0);
    let steps = 48usize;
    let a = tau;
    let hi = (tau + 10.0 / b.sqrt()).min(1.0);
    let h = (hi - a) / (steps as f64);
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
    ((peak + (total * h / 3.0).ln()) / LN_2).min(-1.0)
}

/// Exact volume-conserving Cramér saddlepoint rate `(rate_bits_per_coord, offset_bits)` for a
/// uniform point on the fixed-radius sphere `S^{d-1}(sqrt(d))` landing in `[-alpha, alpha]^d`,
/// so `log2 Pr[X in [-alpha, alpha]^d] ~= d * rate + offset` (accurate to `< 0.01` bits at `d >= 50`).
///
/// Always satisfies the volume-conservation bound `Vol(B_2^d(sqrt(d)) cap [-alpha, alpha]^d) <= (2*alpha)^d`
/// for all `alpha > 1.0`, avoiding the Gaussian-proxy overestimate below `alpha ~= 2.05`.
pub fn exact_sphere_box_rate(alpha: f64) -> (f64, f64) {
    if alpha <= 1.001 {
        return (-1e6, 0.0);
    }
    if alpha * alpha / 3.0 <= 1.0 {
        let npts = 301usize;
        let dx = 2.0 * alpha / ((npts - 1) as f64);
        let mom = |u: f64| -> f64 {
            let mut mx = f64::NEG_INFINITY;
            for i in 0..npts {
                let x = -alpha + (i as f64) * dx;
                let lw = 0.5 * (u - 1.0) * x * x;
                if lw > mx {
                    mx = lw;
                }
            }
            let (mut sw, mut sx2) = (0.0, 0.0);
            for i in 0..npts {
                let x = -alpha + (i as f64) * dx;
                let w = (0.5 * (u - 1.0) * x * x - mx).exp();
                sw += w;
                sx2 += w * x * x;
            }
            sx2 / sw
        };
        let (mut lo, mut hi) = (0.0_f64, 200.0_f64);
        for _ in 0..45 {
            let mid = 0.5 * (lo + hi);
            if mom(mid) < 1.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let t = -0.5 * (lo + hi);
        let mut mx = f64::NEG_INFINITY;
        for i in 0..npts {
            let x = -alpha + (i as f64) * dx;
            let lw = -0.5 * (1.0 + t) * x * x;
            if lw > mx {
                mx = lw;
            }
        }
        let (mut sw, mut sx2, mut sx4) = (0.0, 0.0, 0.0);
        for i in 0..npts {
            let x = -alpha + (i as f64) * dx;
            let w = (-0.5 * (1.0 + t) * x * x - mx).exp();
            sw += w;
            let x2 = x * x;
            sx2 += w * x2;
            sx4 += w * x2 * x2;
        }
        let ln_z = mx + (sw * dx).ln() - 0.5 * (2.0 * PI).ln();
        let ex2 = sx2 / sw;
        let var_x2 = (sx4 / sw - ex2 * ex2).max(1e-12);
        return ((ln_z + 0.5 * t) / LN_2, -0.5 * (var_x2 / 2.0).ln() / LN_2);
    }

    let trunc_stats = |sig: f64| -> (f64, f64, f64) {
        let a = alpha / sig;
        let phi_a = (-0.5 * a * a).exp() / (2.0 * PI).sqrt();
        let erf_a = erf_approx(a / SQRT_2);
        let m2 = 1.0 - 2.0 * a * phi_a / erf_a;
        let m4 = 3.0 - 2.0 * a * (a * a + 3.0) * phi_a / erf_a;
        let s2 = sig * sig;
        (s2 * m2, s2 * s2 * (m4 - m2 * m2), erf_a)
    };
    let (mut lo, mut hi) = (1.0_f64, 50.0_f64);
    for _ in 0..50 {
        let mid = 0.5 * (lo + hi);
        if trunc_stats(mid).0 < 1.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let sig = 0.5 * (lo + hi);
    let (_, var_x2, erf_a) = trunc_stats(sig);
    let t = 1.0 / (sig * sig) - 1.0;
    let ln_z = sig.ln() + erf_a.ln();
    (
        (ln_z + 0.5 * t) / LN_2,
        -0.5 * (var_x2 / 2.0).max(1e-12).ln() / LN_2,
    )
}

/// Cramér saddlepoint statistics for a modular torus vector `u ~ Unif([-q/2, q/2]^g)` landing
/// inside the Euclidean ball `B_2^g(sigma * sqrt(g))`, together with the induced expected inner
/// product `tau_torus = E[cos(2 pi X / q)]` under the exact Torus-to-Sphere phase embedding
/// `Phi(u) = g^{-1/2} (cos(2 pi u_j / q), sin(2 pi u_j / q)) in S^{2g - 1}`.
#[derive(Debug, Clone, Copy)]
pub struct TorusBallRate {
    /// Exponential rate `rate <= 0` in bits/coord (`log2 Pr ~= g * rate - 0.5 log2(g) - c0`).
    pub rate: f64,
    /// Constant prefactor offset `c0` in bits.
    pub c0: f64,
    /// Expected inner product `<Phi(u), Phi(v)>` on `S^{2g - 1}` for pairs inside `B_2^g(sigma sqrt(g))`.
    pub tau_torus: f64,
}

/// Shared KKT marginal-slope grid `lambda = d(-lp)/d(-lq)` for Product-BDGL LSH optimization.
pub const KKT_LAMBDAS: [f64; 16] = [
    0.0, 0.04, 0.09, 0.16, 0.25, 0.36, 0.50, 0.68, 0.92, 1.25, 1.70, 2.35, 3.30, 4.80, 7.20, 12.0,
];

fn bessel_cos_rate_table() -> &'static [(f64, f64)] {
    static IZ_TABLE: OnceLock<Vec<(f64, f64)>> = OnceLock::new();
    IZ_TABLE.get_or_init(|| {
        let n_th = 128usize;
        let cos_t: Vec<f64> = (0..n_th)
            .map(|i| (PI * (i as f64 + 0.5) / (n_th as f64)).cos())
            .collect();
        let n_t = 240usize;
        let mut out = Vec::with_capacity(n_t + 1);
        out.push((0.0_f64, 0.0_f64));
        for i in 0..n_t {
            let t = 1e-3 * (800.0 / 1e-3_f64).powf((i as f64) / ((n_t - 1) as f64));
            let mx = t;
            let (mut m0, mut m1) = (0.0, 0.0);
            for &ct in &cos_t {
                let ew = (t * ct - mx).exp();
                m0 += ew;
                m1 += ew * ct;
            }
            let ln_i0 = (m0 / (n_th as f64)).ln() + mx;
            let z = m1 / m0;
            out.push((z, (t * z - ln_i0).max(0.0)));
        }
        out
    })
}

/// Exact Fubini-corrected `log2` collision-filtering exponent per coordinate for BDGL
/// spherical-cap LSH on the Torus-to-Sphere submanifold
/// `Phi_1(T^g) = (S^1)^g / sqrt(g) subset S^{2g - 1}` at cap squared-threshold `u = alpha^2 in [0, 1)`.
///
/// For `x, y ~ Unif(T^g)` and `K = (1 - u)^{-g}` random spherical caps on `S^{2g - 1}`,
/// Fubini's theorem gives
/// `E_u[Pr_x[u . Phi_1(x) >= alpha]^2] = E_{x,y}[(1 - 2u / (1 + Z))^g]`
/// where `Z = (1/g) sum_j cos(2 pi (x_j - y_j))` obeys the `g`-dimensional Bessel Cramér rate
/// `I_cos(z) = sup_{t >= 0} (t z - ln I_0(t))`. Thus the true collision-reduction rate per
/// coordinate is `lq_fubini(u) = sup_z (ln(1 - 2u/(1+z)) - I_cos(z)) / ln 2 - log2(1 - u)`,
/// which stays strictly `>= log2(1 - u)` and corrects the deep-`u` overcount of the naive
/// `2g`-dimensional uniform-sphere proxy.
pub fn torus_s2g_fubini_lq_per_coord(u: f64) -> f64 {
    if u <= 0.0 {
        return 0.0;
    }
    if u >= 0.999_999 {
        return f64::NEG_INFINITY;
    }
    let lq_ideal = (1.0 - u).log2();
    let mut best_true2 = f64::NEG_INFINITY;
    for &(z, iz) in bessel_cos_rate_table() {
        let arg = 1.0 - 2.0 * u / (1.0 + z);
        if arg > 1e-15 {
            let v = (arg.ln() - iz) / LN_2;
            if v > best_true2 {
                best_true2 = v;
            }
        }
    }
    (best_true2 - lq_ideal).clamp(lq_ideal, 0.0)
}

/// Precomputed lookup table for [`TorusBallRate`] over `sigma / q in [0.015, 0.295]`,
/// together with Fubini-corrected `S^{2g - 1}` BDGL KKT curves `[(lq_per_coord, lp_per_coord); 16]`.
pub struct TorusBallTable {
    entries: Vec<TorusBallRate>,
    fubini_curves: Vec<[(f64, f64); 16]>,
}

impl TorusBallTable {
    /// Return the globally cached table (computed once on first use).
    pub fn global() -> &'static Self {
        static TABLE: OnceLock<TorusBallTable> = OnceLock::new();
        TABLE.get_or_init(Self::build)
    }

    fn build() -> Self {
        let npts = 401usize;
        let dx = 1.0 / ((npts - 1) as f64);
        let mut entries = Vec::with_capacity(145);
        for i in 0..=140 {
            let sq = 0.015 + (i as f64) * 0.002;
            if sq * sq >= 1.0 / 12.0 - 1e-4 {
                entries.push(TorusBallRate {
                    rate: 0.0,
                    c0: 0.0,
                    tau_torus: 0.0,
                });
                continue;
            }
            let (mut lo, mut hi) = (1e-6_f64, 8000.0_f64);
            for _ in 0..55 {
                let mid = 0.5 * (lo + hi);
                let mut mx = f64::NEG_INFINITY;
                for k in 0..npts {
                    let x = -0.5 + (k as f64) * dx;
                    let lw = -mid * x * x;
                    if lw > mx {
                        mx = lw;
                    }
                }
                let (mut sw, mut sx2) = (0.0, 0.0);
                for k in 0..npts {
                    let x = -0.5 + (k as f64) * dx;
                    let w = (-mid * x * x - mx).exp();
                    sw += w;
                    sx2 += w * x * x;
                }
                if sx2 / sw > sq * sq {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            let t_opt = 0.5 * (lo + hi);
            let mut mx = f64::NEG_INFINITY;
            for k in 0..npts {
                let x = -0.5 + (k as f64) * dx;
                let lw = -t_opt * x * x;
                if lw > mx {
                    mx = lw;
                }
            }
            let (mut sw, mut sx2, mut sx4, mut scos) = (0.0, 0.0, 0.0, 0.0);
            for k in 0..npts {
                let x = -0.5 + (k as f64) * dx;
                let w = (-t_opt * x * x - mx).exp();
                sw += w;
                let x2 = x * x;
                sx2 += w * x2;
                sx4 += w * x2 * x2;
                scos += w * (2.0 * PI * x).cos();
            }
            let z = sw * dx * mx.exp();
            let ex2 = sx2 / sw;
            let var_u2 = (sx4 / sw - ex2 * ex2).max(1e-12);
            entries.push(TorusBallRate {
                rate: (z.ln() + t_opt * sq * sq) / LN_2,
                c0: (t_opt * (2.0 * PI * var_u2).sqrt()).ln() / LN_2,
                tau_torus: scos / sw,
            });
        }

        // Precompute exact Fubini-corrected S^{2g-1} collision exponent lq_fubini(u) once across a
        // dense grid of u = alpha^2 in [0, 0.996], then solve exact KKT points for every table entry.
        let n_u = 240usize;
        let u_lq_grid: Vec<(f64, f64)> = (1..=n_u)
            .map(|i| {
                let alpha = 0.04 + 0.956 * (i as f64) / (n_u as f64);
                let u = alpha * alpha;
                (u, torus_s2g_fubini_lq_per_coord(u))
            })
            .collect();

        let fubini_curves: Vec<[(f64, f64); 16]> = entries
            .iter()
            .map(|entry| {
                let mut by_lam = [(0.0_f64, 0.0_f64); 16];
                if entry.tau_torus <= 1e-6 {
                    return by_lam;
                }
                let c = 2.0 / (1.0 + entry.tau_torus);
                let mut pts = Vec::with_capacity(n_u + 1);
                pts.push((0.0_f64, 0.0_f64));
                for &(u, lq_fub) in &u_lq_grid {
                    if c * u >= 0.999_5 {
                        break;
                    }
                    let lp = (((1.0 - c * u) / (1.0 - u)).log2()).min(0.0);
                    if lq_fub.is_finite() && lp.is_finite() {
                        pts.push((lq_fub, lp));
                    }
                }
                for (li, &lam) in KKT_LAMBDAS.iter().enumerate() {
                    if lam <= 0.0 {
                        continue;
                    }
                    let mut best_obj = f64::INFINITY;
                    let mut best_pt = (0.0, 0.0);
                    for &(lq, lp) in &pts {
                        let obj = -lp + lam * lq;
                        if obj < best_obj {
                            best_obj = obj;
                            best_pt = (lq, lp);
                        }
                    }
                    by_lam[li] = best_pt;
                }
                by_lam
            })
            .collect();

        Self {
            entries,
            fubini_curves,
        }
    }

    /// Interpolated lookup of [`TorusBallRate`] at relative RMS `sig_q = sigma / q`.
    #[inline]
    pub fn lookup(&self, sig_q: f64) -> TorusBallRate {
        let idx_f = ((sig_q - 0.015) / 0.002).clamp(0.0, (self.entries.len() - 2) as f64);
        let idx = idx_f.floor() as usize;
        let frac = idx_f - (idx as f64);
        let a = self.entries[idx];
        let b = self.entries[idx + 1];
        TorusBallRate {
            rate: a.rate + frac * (b.rate - a.rate),
            c0: a.c0 + frac * (b.c0 - a.c0),
            tau_torus: a.tau_torus + frac * (b.tau_torus - a.tau_torus),
        }
    }

    /// Interpolated lookup of Fubini-corrected `S^{2g - 1}` BDGL `(lq_per_coord, lp_per_coord)`
    /// across [`KKT_LAMBDAS`] at relative RMS `sig_q = sigma / q`.
    #[inline]
    pub fn fubini_s2g_kkt(&self, sig_q: f64) -> [(f64, f64); 16] {
        let idx_f = ((sig_q - 0.015) / 0.002).clamp(0.0, (self.fubini_curves.len() - 2) as f64);
        let idx = idx_f.floor() as usize;
        let frac = idx_f - (idx as f64);
        let a = self.fubini_curves[idx];
        let b = self.fubini_curves[idx + 1];
        std::array::from_fn(|i| {
            (
                a[i].0 + frac * (b[i].0 - a[i].0),
                a[i].1 + frac * (b[i].1 - a[i].1),
            )
        })
    }

    /// Exact `log2` probability and induced `S^{2g - 1}` cosine for `g` newly entered torus coordinates.
    #[inline]
    pub fn prob_log2(&self, sig_q: f64, g: usize) -> (f64, f64) {
        if g == 0 {
            return (0.0, 0.0);
        }
        let tr = self.lookup(sig_q);
        (
            ((g as f64) * tr.rate - 0.5 * (g as f64).log2() - tr.c0).min(0.0),
            tr.tau_torus,
        )
    }
}
