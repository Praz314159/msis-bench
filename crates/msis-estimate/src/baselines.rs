use std::str::FromStr;

use msis_model::{D4fModel, ProblemSpec, SieveSlack};
use serde::{Deserialize, Serialize};

use crate::geometry::{
    d4f_gh_ratio, delta_bkz, f_ducas, p_z2_log2, zshape_k1_l1, C_MEM_SIEVE, C_SVP_CLASSICAL,
    C_SVP_QUANTUM,
};

/// Chailloux-Loyer (ASIACRYPT 2021) quantum Core-SVP exponent `0.257 * beta`.
pub const C_SVP_QUANTUM_CL21: f64 = 0.257;

/// Progressive BKZ / sieving geometric-series overhead factor
/// `1 / (1 - 2^{-c_SVP}) = 1 / (1 - sqrt(2/3)) ~= 5.4495` (MATZOV 2022, §5.3).
pub const MATZOV22_C_PROG: f64 = 1.0 / (1.0 - 0.816_496_580_927_726);

/// Concrete bit-level gate overhead for a single classical BDGL16 sieve / LSH pass in the
/// RAM model: `16.4` (ADHPS19/BDGL16 word-cycle fit) + `6.0` (64 elementary 2-input gates
/// per 64-bit SimHash/popcount/inner-product word operation; AGPS20 & MATZOV 2022 §5.3).
///
/// Cross-checked against `malb/lattice-estimator` (`RC.MATZOV`) primal uSVP gate counts on
/// ML-KEM / Kyber-512 (~143.8 b), Kyber-768 (~205.4 b), and Kyber-1024 (~276.0 b).
pub const MATZOV22_SIEVE_GATE_OFFSET: f64 = 22.4;

/// Numerically stable `log2(2^a + 2^b)`.
#[inline]
pub fn log2_sum(a: f64, b: f64) -> f64 {
    let mx = a.max(b);
    if !mx.is_finite() {
        return mx;
    }
    mx + (2.0_f64.powf(a - mx) + 2.0_f64.powf(b - mx)).log2()
}

/// Numerically stable `log2(2^a + 2^b + 2^c)`.
#[inline]
pub fn log2_sum3(a: f64, b: f64, c: f64) -> f64 {
    let mx = a.max(b).max(c);
    if !mx.is_finite() {
        return mx;
    }
    mx + (2.0_f64.powf(a - mx) + 2.0_f64.powf(b - mx) + 2.0_f64.powf(c - mx)).log2()
}

/// Components `(t_pop, t_search)` of quantum Laarhoven (2015) / BDGL16 §5.2 intermediate-level
/// BBHT multi-solution Grover LSH runtime in `log2` units.
#[inline]
pub(crate) fn quantum_bbht_lsh_components(
    log_m_in: f64,
    log_m_out: f64,
    log_avail: f64,
    lcoll: f64,
    lp: f64,
) -> (f64, f64) {
    let log_good_1 = log_avail + lp;
    let ls = (log_m_out - log_good_1).max(0.0);
    let t_pop = ls + log_m_in;
    let t_search = (log_m_out + 0.5 * (lcoll - log_good_1)).max(log_m_out);
    (t_pop, t_search)
}

/// Quantum Laarhoven (2015) / BDGL16 §5.2 intermediate-level BBHT multi-solution Grover LSH
/// runtime in `log2` units.
///
/// Given `M_in = 2^{log_m_in}` input vectors in qRAM (matching the qRAM model already required
/// by Laarhoven `0.265 * beta` sieving), `M_out = 2^{log_m_out}` target output vectors,
/// `A = 2^{log_avail}` total available good pairs (`log_avail >= log_m_out`), single-partition
/// colliding-pair count `C_1 = 2^{lcoll}`, and single-partition recall `p = 2^{lp}`:
/// - Populating `R = max(1, M_out / (A * p)) = 2^{ls}` LSH partitions costs `ls + log_m_in`.
/// - Extracting `M_out` marked pairs from `R * C_1` colliding candidates via BBHT Grover costs
///   `log_m_out + 0.5 * (lcoll - (log_avail + lp))`.
///
/// Recovers Laarhoven's exact `0.265307 * beta` exponent on standard BDGL16 sieving.
#[inline]
pub fn quantum_bbht_lsh_level_log2(
    log_m_in: f64,
    log_m_out: f64,
    log_avail: f64,
    lcoll: f64,
    lp: f64,
) -> f64 {
    let (t_pop, t_search) = quantum_bbht_lsh_components(log_m_in, log_m_out, log_avail, lcoll, lp);
    t_pop.max(t_search)
}

/// Quantum direct 1-solution Grover search over `L_{t-1} x L_{t-1}` at the final merge level
/// (requiring zero LSH tables and zero extra qRAM beyond `L_{t-1}`).
///
/// Finds a single valid `MSIS_infty` witness among `2^{2 * log_m_in + log_rot}` pairs when
/// `W = 2^{log_avail - log_m_out} >= 1` expected witnesses exist, in time `<= log_m_in + 0.5*log_rot`.
#[inline]
pub fn quantum_final_grover_log2(
    log_m_in: f64,
    log_rot: f64,
    log_avail: f64,
    log_m_out: f64,
) -> f64 {
    if log_avail < log_m_out - 1e-9 {
        return 1e9;
    }
    let log_w = (log_avail - log_m_out).max(0.0);
    (log_m_in + 0.5 * log_rot - 0.5 * log_w).max(0.0)
}

/// Orthogonal cost metric decoupled from lattice geometry.
///
/// Supports both abstract Core-SVP exponents (`ClassicalCoreSvp`, `QuantumCoreSvp`,
/// `QuantumCl21`, `Custom`) and concrete classical RAM-model logic-gate accounting
/// (`Matzov22Gates`, MATZOV 2022 §5.3).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum CostMetric {
    /// Classical BDGL16 Core-SVP (`0.2925 * beta`).
    ClassicalCoreSvp,
    /// Quantum Laarhoven15 Core-SVP (`0.265 * beta` qRAM sieving + Grover rerandomization,
    /// BBHT intermediate LSH, and direct final-level Grover over `L_{t-1}^2`).
    QuantumCoreSvp,
    /// Quantum Chailloux-Loyer 2021 Core-SVP (`0.257 * beta` sieving + Grover merge tree).
    QuantumCl21,
    /// Concrete classical logic gates in the RAM model (MATZOV 2022 §5.3 / `RC.MATZOV`):
    /// progressive tour-weighted BKZ with Ducas18 D4f + single-shot Stage-2 sieve +
    /// full gate-priced merge tree.
    Matzov22Gates,
    /// Explicit custom Core-SVP slope `c * beta`.
    Custom(f64),
}

impl CostMetric {
    /// Leading asymptotic SVP slope `c` in `2^{c * beta_s}`.
    #[inline]
    pub fn svp_slope(self) -> f64 {
        match self {
            Self::ClassicalCoreSvp | Self::Matzov22Gates => C_SVP_CLASSICAL,
            Self::QuantumCoreSvp => C_SVP_QUANTUM,
            Self::QuantumCl21 => C_SVP_QUANTUM_CL21,
            Self::Custom(c) => c,
        }
    }

    /// True iff this metric prices concrete logic gates (with BKZ tour multiplicity and
    /// single-shot Stage-2 / Stage-3 gate accounting) rather than abstract Core-SVP.
    #[inline]
    pub fn is_concrete_gates(self) -> bool {
        matches!(self, Self::Matzov22Gates)
    }

    /// True iff this metric models quantum Grover-accelerated sieving and merge search
    /// (`QuantumCoreSvp` / `QuantumCl21`) in the standard qRAM model.
    #[inline]
    pub fn is_quantum(self) -> bool {
        matches!(self, Self::QuantumCoreSvp | Self::QuantumCl21)
    }

    /// Effective Stage-1 D4f model: `Matzov22Gates` always applies `RC.MATZOV` Ducas18 D4f
    /// uniformly across all estimators (including single-vector baselines).
    #[inline]
    pub fn effective_d4f(self, requested: D4fModel) -> D4fModel {
        if self.is_concrete_gates() {
            D4fModel::StandardDucas18
        } else {
            requested
        }
    }

    /// Additive gate offset (`0.0` under Core-SVP; `MATZOV22_SIEVE_GATE_OFFSET` under concrete gates)
    /// applied identically to single-shot sieves and Stage-3 merge-tree work.
    #[inline]
    pub fn tree_gate_offset(self) -> f64 {
        match self {
            Self::Matzov22Gates => MATZOV22_SIEVE_GATE_OFFSET,
            _ => 0.0,
        }
    }

    /// Stage-1 BKZ cost in `log2` units (abstract Core-SVP bits or concrete RAM logic gates).
    ///
    /// Under `Matzov22Gates`, prices progressive BKZ across `max(eff_dim - beta + 1, 1)`
    /// nontrivial basis indices with `MATZOV22_C_PROG ~= 5.45` progressive-tour multiplicity.
    #[inline]
    pub fn bkz_cost_log2(self, beta: usize, f_bkz: usize, eff_dim: usize) -> f64 {
        let beta_eff = beta.saturating_sub(f_bkz) as f64;
        match self {
            Self::Matzov22Gates => {
                let positions = eff_dim.saturating_sub(beta).max(1) as f64;
                let tour_log2 = (MATZOV22_C_PROG * positions).log2();
                C_SVP_CLASSICAL * beta_eff + MATZOV22_SIEVE_GATE_OFFSET + tour_log2
            }
            _ => self.svp_slope() * beta_eff,
        }
    }

    /// Stage-2 single-shot head-sieve cost in `log2` units (`+0 b` tour multiplicity).
    #[inline]
    pub fn single_sieve_cost_log2(self, beta_s: usize) -> f64 {
        match self {
            Self::Matzov22Gates => C_SVP_CLASSICAL * (beta_s as f64) + MATZOV22_SIEVE_GATE_OFFSET,
            _ => self.svp_slope() * (beta_s as f64),
        }
    }

    /// Stage-3 single-shot merge-tree cost in `log2` units (conservatively charged the exact
    /// same `MATZOV22_SIEVE_GATE_OFFSET` per unit of work as a single BDGL16 sieve).
    #[inline]
    pub fn merge_tree_cost_log2(self, raw_tree_log2: f64) -> f64 {
        raw_tree_log2 + self.tree_gate_offset()
    }

    /// Total `log2` cost and sieve RAM `(cost, pool_ram)` for a single-vector (`L = 1`) attack
    /// needing `2^{n_req}` independent short vectors from a head sieve of dimension `beta_s`.
    ///
    /// Exceeding the single-sieve pool `2^{0.2075 * beta_s}` requires rerandomized Stage-1 +
    /// Stage-2 runs (matching `RC.MATZOV.short_vectors` under concrete gates and Dilithium
    /// Appendix C.3 under Core-SVP).
    #[inline]
    pub fn single_vector_cost_log2(self, t_bkz: f64, beta_s: usize, n_req: f64) -> (f64, f64) {
        let pool = C_MEM_SIEVE * (beta_s as f64);
        let shortfall = if self.is_quantum() {
            0.5 * (n_req - pool).max(0.0)
        } else {
            (n_req - pool).max(0.0)
        };
        let base = if self.is_concrete_gates() {
            log2_sum(t_bkz, self.single_sieve_cost_log2(beta_s))
        } else {
            t_bkz
        };
        (base + shortfall, pool)
    }

    /// Candidate `f_sieve` offsets for single-vector (`L = 1`) estimators.
    ///
    /// Under Core-SVP, `f_sieve` is fixed at `f_bkz`; under `Matzov22Gates`, searches around
    /// the exact Stage-1 / Stage-2 balance point to unlock oversized single-shot head sieves.
    pub fn single_vector_fs_candidates(
        self,
        d4f: D4fModel,
        beta: usize,
        f_bkz: usize,
        eff_dim: usize,
    ) -> Vec<usize> {
        if self.is_concrete_gates() {
            self.stage2_fs_candidates(d4f, beta, f_bkz, eff_dim)
        } else {
            vec![f_bkz]
        }
    }

    /// Candidate Stage-2 truncation offsets `f_sieve` (`beta_s = beta - f_sieve`) to search.
    ///
    /// Under Core-SVP, `f_sieve >= f_bkz` because any larger `beta_s` bottlenecks Stage 1.
    /// Under `Matzov22Gates`, Stage 1 pays `tour_log2 = log2(MATZOV22_C_PROG * positions)` while
    /// Stage 2 runs only once, so Stage 1 and Stage 2 balance near
    /// `f_bal = f_bkz - round(tour_log2 / c_SVP)`. Any `f_sieve >> f_bal` is strictly dominated
    /// (worse `gh_ratio` and smaller `M_0` for negligible Stage-2 savings).
    pub fn stage2_fs_candidates(
        self,
        d4f: D4fModel,
        beta: usize,
        f_bkz: usize,
        eff_dim: usize,
    ) -> Vec<usize> {
        if self.is_concrete_gates() {
            let positions = eff_dim.saturating_sub(beta).max(1) as f64;
            let tour_log2 = (MATZOV22_C_PROG * positions).log2();
            let shift = (tour_log2 / C_SVP_CLASSICAL).round() as usize;
            let f_bal = f_bkz.saturating_sub(shift);
            let mut cands = Vec::with_capacity(8);
            for &delta in &[-8isize, -4, 0, 4, 8, 14] {
                let f = ((f_bal as isize) + delta).clamp(0, f_bkz as isize) as usize;
                cands.push(f);
            }
            cands.sort_unstable();
            cands.dedup();
            return cands;
        }
        match d4f {
            D4fModel::None => vec![0],
            D4fModel::Conservative | D4fModel::StandardDucas18 => {
                vec![f_bkz, f_bkz + 4, f_bkz + 6]
            }
        }
    }

    pub fn label(self) -> String {
        match self {
            Self::ClassicalCoreSvp => "classical".into(),
            Self::QuantumCoreSvp => "quantum".into(),
            Self::QuantumCl21 => "quantum-cl21".into(),
            Self::Matzov22Gates => "matzov22".into(),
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
            "matzov22" | "matzov" | "gates" | "concrete-gates" => Ok(Self::Matzov22Gates),
            other => other
                .parse::<f64>()
                .ok()
                .filter(|v| v.is_finite() && *v > 0.0)
                .map(Self::Custom)
                .ok_or_else(|| {
                    format!(
                        "invalid cost metric '{s}'; expected classical, quantum, quantum-cl21, matzov22, or positive slope"
                    )
                }),
        }
    }
}

/// Uniform security estimate returned by every `CostEstimator` implementation.
///
/// `core_svp_bits` holds the primary `log2` cost under `metric` (Core-SVP bits for Core-SVP
/// metrics, or `log2` classical RAM logic gates when `metric == CostMetric::Matzov22Gates`).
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
        let is_gates = self.metric.is_concrete_gates();
        let logq = q.log2();
        let vol_logq = n as f64 + (m_z as f64) * wz.log2() / logq;

        let beta_lo = 50usize.min(m);
        let beta_hi = m.clamp(1200, 2000);
        let mut best_bits = f64::INFINITY;
        let mut best_ram = f64::INFINITY;
        let mut best_beta = 0usize;
        let mut best_k1 = 0usize;
        let mut best_beta_s = 0usize;

        for beta in beta_lo..=beta_hi {
            let f_bkz = if is_gates { f_ducas(beta) } else { 0 };
            let (k1, l1) = zshape_k1_l1(m, q, vol_logq, beta);
            let m_r2 = n.saturating_sub(k1);
            let m2 = m_z + m_r2;
            let t_bkz = self.metric.bkz_cost_log2(beta, f_bkz, m2);
            if t_bkz >= best_bits {
                if !is_gates {
                    break;
                }
                continue;
            }
            let lp_z1 = (k1 as f64) * (2.0 * s_r / q).log2();
            for f_sieve in
                self.metric
                    .single_vector_fs_candidates(D4fModel::StandardDucas18, beta, f_bkz, m2)
            {
                if is_gates && beta <= f_sieve + 20 {
                    continue;
                }
                let beta_s = beta - f_sieve;
                let sigma = slack * l1 * d4f_gh_ratio(beta, f_sieve) / (m2 as f64).sqrt();
                let lp_z2 = p_z2_log2(sigma, s_z, m_z, s_r, m_r2, wz);
                if is_gates && lp_z2 <= -1e8 {
                    continue;
                }
                let (cost, pool) =
                    self.metric
                        .single_vector_cost_log2(t_bkz, beta_s, -(lp_z1 + lp_z2));
                if cost < best_bits {
                    best_bits = cost;
                    best_ram = pool;
                    best_beta = beta;
                    best_k1 = k1;
                    best_beta_s = beta_s;
                }
            }
        }

        let notes = if is_gates {
            format!(
                "slack={}, wz={wz:.3}, beta_s={best_beta_s}, f_bkz={}",
                self.slack.label(),
                f_ducas(best_beta)
            )
        } else {
            format!("slack={}, wz={wz:.3}", self.slack.label())
        };

        SecurityEstimate {
            model: self.model_name().into(),
            target_id: spec.id.clone(),
            metric: self.metric,
            core_svp_bits: best_bits,
            ram_bits: best_ram,
            beta: best_beta,
            k1: best_k1,
            notes,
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
        let is_gates = self.metric.is_concrete_gates();
        let vol = (n as f64) * q.log2() + (m_z as f64) * wz.log2();

        let beta_lo = 50usize.min(m);
        let beta_hi = m.clamp(1200, 2000);
        let mut best_bits = f64::INFINITY;
        let mut best_ram = f64::INFINITY;
        let mut best_beta = 0usize;
        let mut best_beta_s = 0usize;

        for beta in beta_lo..=beta_hi {
            let f_bkz = if is_gates { f_ducas(beta) } else { 0 };
            let logd = delta_bkz(beta).log2();
            let m_eff = (vol / logd).sqrt().min(m as f64);
            let t_bkz = self
                .metric
                .bkz_cost_log2(beta, f_bkz, m_eff.round() as usize);
            if t_bkz >= best_bits {
                if !is_gates {
                    break;
                }
                continue;
            }
            let log_l1 = if m_eff < m as f64 {
                2.0 * m_eff * logd
            } else {
                vol / (m as f64) + ((m - 1) as f64) * logd
            };
            let l1 = 2.0_f64.powf(log_l1);
            let (m_z_eff, m_r_eff) = if (m_eff as usize) < m {
                let frac_z = (m_z as f64) / (m as f64);
                let mz_e = (m_eff * frac_z).round() as usize;
                (mz_e, (m_eff.round() as usize).saturating_sub(mz_e))
            } else {
                (m_z, n)
            };

            for f_sieve in self.metric.single_vector_fs_candidates(
                D4fModel::StandardDucas18,
                beta,
                f_bkz,
                m_eff.round() as usize,
            ) {
                if is_gates && beta <= f_sieve + 20 {
                    continue;
                }
                let beta_s = beta - f_sieve;
                let sigma = slack * l1 * d4f_gh_ratio(beta, f_sieve) / m_eff.sqrt();
                let lp_z2 = p_z2_log2(sigma, s_z, m_z_eff, s_r, m_r_eff, wz);
                if is_gates && lp_z2 <= -1e8 {
                    continue;
                }
                let (cost, pool) = self.metric.single_vector_cost_log2(t_bkz, beta_s, -lp_z2);
                if cost < best_bits {
                    best_bits = cost;
                    best_ram = pool;
                    best_beta = beta;
                    best_beta_s = beta_s;
                }
            }
        }

        let notes = if is_gates {
            format!(
                "slack={}, wz={wz:.3}, beta_s={best_beta_s}, f_bkz={}",
                self.slack.label(),
                f_ducas(best_beta)
            )
        } else {
            format!("slack={}, wz={wz:.3}", self.slack.label())
        };

        SecurityEstimate {
            model: self.model_name().into(),
            target_id: spec.id.clone(),
            metric: self.metric,
            core_svp_bits: best_bits,
            ram_bits: best_ram,
            beta: best_beta,
            k1: 0,
            notes,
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
