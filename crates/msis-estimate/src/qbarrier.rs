use msis_model::ProblemSpec;
use serde::{Deserialize, Serialize};

use crate::geometry::zshape_k1_l1;

/// Structural `q`-barrier diagnostics for an `SIS_infty` / `MSIS_infty` target (Section 3.1, Table 3).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct QBarrierReport {
    pub id: String,
    pub n: usize,
    pub m: usize,
    pub q: i64,
    pub s_unified: i64,
    /// Euclidean norm inversion ratio `rho_2 = (s / q) * sqrt(m / 3)`.
    /// Values `> 1` mean typical valid solutions look longer in `l_2` than trivial `q * e_i`.
    pub rho_2: f64,
    /// `l_4` norm ratio `rho_4 = (s / q) * (m / 5)^{1/4}`.
    /// Values `< 1` mean flat cube solutions already outrank `q * e_i` in `l_4`.
    pub rho_4: f64,
    /// Expected `log2` number of valid box points under the uniform density heuristic.
    pub log2_expected_solutions: f64,
    /// Smallest blocksize `beta_q` at which the real Z-shape clears the `q`-plateau (`k1_nat == 0`).
    pub beta_q: Option<usize>,
    /// Smallest blocksize `beta_sph` at which the leading vector drops below the typical cube `l_2` norm.
    pub beta_sph: Option<usize>,
    /// True when `rho_2 > 1.0` (authentic `q`-barrier regime where Split-Sieve applies).
    pub in_qbarrier_regime: bool,
}

/// Compute `q`-barrier diagnostics (`rho_2`, `rho_4`, `beta_q`, `beta_sph`, solution density).
pub fn analyze_qbarrier(spec: &ProblemSpec) -> QBarrierReport {
    let n = spec.n();
    let m = spec.m();
    let q = spec.q.as_f64();
    let s = spec.bound.unified() as f64;
    let mf = m as f64;

    let rho_2 = (s / q) * (mf / 3.0).sqrt();
    let rho_4 = (s / q) * (mf / 5.0).powf(0.25);

    let m_z = spec.a_cols();
    let log2_box = (m_z as f64) * (2.0 * (spec.bound.bound_z() as f64) + 1.0).log2()
        + (n as f64) * (2.0 * (spec.bound.bound_r() as f64) + 1.0).log2();
    let log2_expected_solutions = log2_box - (n as f64) * q.log2();

    let target_l2 = s * (mf / 3.0).sqrt();
    let mut beta_q = None;
    let mut beta_sph = None;
    let max_b = (m + 50).min(1500);
    for beta in 2usize..=max_b {
        let (k1, l1) = zshape_k1_l1(m, q, n as f64, beta);
        if beta_q.is_none() && k1 == 0 {
            beta_q = Some(beta);
        }
        if beta_sph.is_none() && k1 == 0 && l1 <= target_l2 {
            beta_sph = Some(beta);
        }
        if beta_q.is_some() && beta_sph.is_some() {
            break;
        }
    }

    QBarrierReport {
        id: spec.id.clone(),
        n,
        m,
        q: spec.q.value(),
        s_unified: spec.bound.unified(),
        rho_2,
        rho_4,
        log2_expected_solutions,
        beta_q,
        beta_sph,
        in_qbarrier_regime: rho_2 > 1.0,
    }
}
