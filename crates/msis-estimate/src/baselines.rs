use std::str::FromStr;

use msis_model::{ProblemSpec, SieveSlack};
use serde::{Deserialize, Serialize};

use crate::geometry::{
    delta_bkz, p_z2_log2, zshape_k1_l1, C_MEM_SIEVE, C_SVP_CLASSICAL, C_SVP_QUANTUM,
};

/// Chailloux-Loyer (ASIACRYPT 2021) quantum Core-SVP exponent `0.257 * beta`.
pub const C_SVP_QUANTUM_CL21: f64 = 0.257;

/// Orthogonal Core-SVP cost metric decoupled from lattice geometry.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum CostMetric {
    /// Classical BDGL16 Core-SVP (`0.292 * beta`).
    ClassicalCoreSvp,
    /// Quantum Laarhoven15 Core-SVP (`0.265 * beta`; classical merge tree).
    QuantumCoreSvp,
    /// Quantum Chailloux-Loyer 2021 Core-SVP (`0.257 * beta`; classical merge tree).
    QuantumCl21,
    /// Explicit custom Core-SVP slope `c * beta`.
    Custom(f64),
}

impl CostMetric {
    #[inline]
    pub fn svp_slope(self) -> f64 {
        match self {
            Self::ClassicalCoreSvp => C_SVP_CLASSICAL,
            Self::QuantumCoreSvp => C_SVP_QUANTUM,
            Self::QuantumCl21 => C_SVP_QUANTUM_CL21,
            Self::Custom(c) => c,
        }
    }

    pub fn label(self) -> String {
        match self {
            Self::ClassicalCoreSvp => "classical".into(),
            Self::QuantumCoreSvp => "quantum".into(),
            Self::QuantumCl21 => "quantum-cl21".into(),
            Self::Custom(c) => format!("custom({c:.4})"),
        }
    }
}

impl FromStr for CostMetric {
    type Err = String;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s.trim().to_ascii_lowercase().as_str() {
            "classical" | "bdgl16" | "0.292" => Ok(Self::ClassicalCoreSvp),
            "quantum" | "laarhoven15" | "0.265" => Ok(Self::QuantumCoreSvp),
            "quantum-cl21" | "cl21" | "0.257" => Ok(Self::QuantumCl21),
            other => other
                .parse::<f64>()
                .ok()
                .filter(|v| v.is_finite() && *v > 0.0)
                .map(Self::Custom)
                .ok_or_else(|| {
                    format!(
                        "invalid cost metric '{s}'; expected classical, quantum, quantum-cl21, or positive slope"
                    )
                }),
        }
    }
}

/// Uniform Core-SVP security estimate returned by every `CostEstimator` implementation.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SecurityEstimate {
    pub model: String,
    pub target_id: String,
    pub metric: CostMetric,
    pub core_svp_bits: f64,
    pub ram_bits: f64,
    pub beta: usize,
    pub k1: usize,
    pub notes: String,
}

/// Uniform trait for concrete `MSIS_infty` / `SIS_infty` security estimators.
pub trait CostEstimator: Send + Sync {
    /// Stable machine identifier used in CLI `--models` filters and JSON reports.
    fn model_name(&self) -> &str;
    /// Concise human-readable column header for comparison tables.
    fn display_name(&self) -> &str {
        self.model_name()
    }
    fn estimate(&self, spec: &ProblemSpec) -> Option<SecurityEstimate>;
}

/// Individual-vector (`L = 1`) real Z-shape estimator matching `malb/lattice-estimator`.
#[derive(Debug, Clone, Copy)]
pub struct LatticeEstimatorModel {
    pub slack: SieveSlack,
    pub use_rescaling: bool,
    pub metric: CostMetric,
}

impl LatticeEstimatorModel {
    pub fn new(slack: SieveSlack, use_rescaling: bool) -> Self {
        Self {
            slack,
            use_rescaling,
            metric: CostMetric::ClassicalCoreSvp,
        }
    }

    pub fn with_metric(mut self, metric: CostMetric) -> Self {
        self.metric = metric;
        self
    }

    pub fn evaluate(&self, spec: &ProblemSpec) -> SecurityEstimate {
        let q = spec.q.as_f64();
        let s_z = spec.bound.bound_z() as f64;
        let s_r = spec.bound.bound_r() as f64;
        let wz = if self.use_rescaling {
            spec.bound.diagonal_weight()
        } else {
            1.0
        };
        let n = spec.n();
        let m = spec.m();
        let m_z = spec.a_cols();
        let slack = self.slack.factor();
        let svp_slope = self.metric.svp_slope();

        let beta_lo = 50usize.min(m);
        let beta_hi = m.clamp(1200, 2000);
        let mut best_bits = f64::INFINITY;
        let mut best_ram = f64::INFINITY;
        let mut best_beta = 0usize;
        let mut best_k1 = 0usize;

        for beta in beta_lo..=beta_hi {
            let t_bkz = svp_slope * (beta as f64);
            if t_bkz >= best_bits {
                break;
            }
            let logq = q.log2();
            let vol_logq = n as f64 + (m_z as f64) * wz.log2() / logq;
            let (k1, l1) = zshape_k1_l1(m, q, vol_logq, beta);
            let m_r2 = n.saturating_sub(k1);
            let m2 = m_z + m_r2;
            let sigma = slack * l1 / (m2 as f64).sqrt();
            let lp_z2 = p_z2_log2(sigma, s_z, m_z, s_r, m_r2, wz);
            let lp_z1 = (k1 as f64) * (2.0 * s_r / q).log2();
            let n_req = -(lp_z1 + lp_z2);
            let pool = C_MEM_SIEVE * (beta as f64);
            let cost = t_bkz + (n_req - pool).max(0.0);
            if cost < best_bits {
                best_bits = cost;
                best_ram = pool;
                best_beta = beta;
                best_k1 = k1;
            }
        }

        SecurityEstimate {
            model: self.model_name().into(),
            target_id: spec.id.clone(),
            metric: self.metric,
            core_svp_bits: best_bits,
            ram_bits: best_ram,
            beta: best_beta,
            k1: best_k1,
            notes: format!("slack={}, wz={wz:.3}", self.slack.label()),
        }
    }
}

impl CostEstimator for LatticeEstimatorModel {
    fn model_name(&self) -> &str {
        "le-zgsa"
    }

    fn display_name(&self) -> &str {
        "LE (ZGSA)"
    }

    fn estimate(&self, spec: &ProblemSpec) -> Option<SecurityEstimate> {
        let est = self.evaluate(spec);
        est.core_svp_bits.is_finite().then_some(est)
    }
}

/// Individual-vector (`L = 1`) Dilithium Appendix C.3 randomized-basis benchmark
/// (`construct_BKZ_shape_randomized`, `k_1 = 0`).
#[derive(Debug, Clone, Copy)]
pub struct DilithiumRandomizedModel {
    pub slack: SieveSlack,
    pub use_rescaling: bool,
    pub metric: CostMetric,
}

impl DilithiumRandomizedModel {
    pub fn new(slack: SieveSlack, use_rescaling: bool) -> Self {
        Self {
            slack,
            use_rescaling,
            metric: CostMetric::ClassicalCoreSvp,
        }
    }

    pub fn with_metric(mut self, metric: CostMetric) -> Self {
        self.metric = metric;
        self
    }

    pub fn evaluate(&self, spec: &ProblemSpec) -> SecurityEstimate {
        let q = spec.q.as_f64();
        let s_z = spec.bound.bound_z() as f64;
        let s_r = spec.bound.bound_r() as f64;
        let wz = if self.use_rescaling {
            spec.bound.diagonal_weight()
        } else {
            1.0
        };
        let n = spec.n();
        let m = spec.m();
        let m_z = spec.a_cols();
        let slack = self.slack.factor();
        let svp_slope = self.metric.svp_slope();

        let beta_lo = 50usize.min(m);
        let beta_hi = m.clamp(1200, 2000);
        let mut best_bits = f64::INFINITY;
        let mut best_ram = f64::INFINITY;
        let mut best_beta = 0usize;

        for beta in beta_lo..=beta_hi {
            let t_bkz = svp_slope * (beta as f64);
            if t_bkz >= best_bits {
                break;
            }
            let logd = delta_bkz(beta).log2();
            let vol = (n as f64) * q.log2() + (m_z as f64) * wz.log2();
            let m_eff = (vol / logd).sqrt().min(m as f64);
            let log_l1 = if m_eff < m as f64 {
                2.0 * m_eff * logd
            } else {
                vol / (m as f64) + ((m - 1) as f64) * logd
            };
            let l1 = 2.0_f64.powf(log_l1);
            let sigma = slack * l1 / m_eff.sqrt();
            let (m_z_eff, m_r_eff) = if (m_eff as usize) < m {
                let frac_z = (m_z as f64) / (m as f64);
                let mz_e = (m_eff * frac_z).round() as usize;
                (mz_e, (m_eff.round() as usize).saturating_sub(mz_e))
            } else {
                (m_z, n)
            };
            let lp_z2 = p_z2_log2(sigma, s_z, m_z_eff, s_r, m_r_eff, wz);
            let n_req = -lp_z2;
            let pool = C_MEM_SIEVE * (beta as f64);
            let cost = t_bkz + (n_req - pool).max(0.0);
            if cost < best_bits {
                best_bits = cost;
                best_ram = pool;
                best_beta = beta;
            }
        }

        SecurityEstimate {
            model: self.model_name().into(),
            target_id: spec.id.clone(),
            metric: self.metric,
            core_svp_bits: best_bits,
            ram_bits: best_ram,
            beta: best_beta,
            k1: 0,
            notes: format!("slack={}, wz={wz:.3}", self.slack.label()),
        }
    }
}

impl CostEstimator for DilithiumRandomizedModel {
    fn model_name(&self) -> &str {
        "dilithium-rand"
    }

    fn display_name(&self) -> &str {
        "Rand. Basis"
    }

    fn estimate(&self, spec: &ProblemSpec) -> Option<SecurityEstimate> {
        let est = self.evaluate(spec);
        est.core_svp_bits.is_finite().then_some(est)
    }
}
