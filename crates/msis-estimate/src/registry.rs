use std::collections::BTreeMap;

use msis_model::{D4fModel, ProblemSpec, RamBudget, SieveSlack};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use crate::baselines::{
    CostEstimator, CostMetric, DilithiumRandomizedModel, LatticeEstimatorModel, SecurityEstimate,
};
use crate::coprime_code::{CoprimeCodeSingleVectorEstimator, CoprimeCodeSplitSieveEstimator};
use crate::spherical_split_sieve::SphericalSplitSieveEstimator;
use crate::split_sieve::SplitSieveEstimator;

/// Side-by-side evaluation of a single target across every estimator in an `EstimatorRegistry`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ComparisonRow {
    pub target_id: String,
    pub suite: String,
    pub source: String,
    pub metric: CostMetric,
    pub slack: SieveSlack,
    pub d4f: D4fModel,
    pub asymmetric: bool,
    pub estimates: Vec<Option<SecurityEstimate>>,
    /// Best (minimum) estimate minus `dilithium-rand` estimate, when both are present.
    pub best_delta_vs_rand: Option<f64>,
}

/// Extensible registry of `CostEstimator` implementations evaluated on a common `ProblemSpec`.
///
/// To add a new attack model, implement [`CostEstimator`] and register it via
/// [`EstimatorRegistry::register`] (or add it to [`EstimatorRegistry::standard`]).
pub struct EstimatorRegistry {
    slack: SieveSlack,
    d4f: D4fModel,
    metric: CostMetric,
    asymmetric: bool,
    estimators: Vec<Box<dyn CostEstimator>>,
}

impl EstimatorRegistry {
    /// Start an empty registry with explicit modeling axes.
    pub fn empty(slack: SieveSlack, d4f: D4fModel, metric: CostMetric, asymmetric: bool) -> Self {
        Self {
            slack,
            d4f,
            metric,
            asymmetric,
            estimators: Vec::new(),
        }
    }

    /// Build the standard 10-model comparison registry:
    /// `le-zgsa`, `dilithium-rand`, `code-l1`, `split-strict-passive`, `split-strict-bdgl`,
    /// `split-expanded`, `split-spherical-strict`, `split-spherical-expanded`,
    /// `code-split-strict`, and `code-split-expanded`.
    pub fn standard(
        slack: SieveSlack,
        d4f: D4fModel,
        metric: CostMetric,
        asymmetric: bool,
    ) -> Self {
        let mut reg = Self::empty(slack, d4f, metric, asymmetric);
        reg.register(LatticeEstimatorModel::new(slack, asymmetric).with_metric(metric))
            .register(DilithiumRandomizedModel::new(slack, asymmetric).with_metric(metric))
            .register(CoprimeCodeSingleVectorEstimator {
                slack,
                d4f,
                metric,
                use_rescaling: asymmetric,
                beta_range: None,
            })
            .register(SplitSieveEstimator {
                slack,
                ram_budget: RamBudget::Strict,
                d4f,
                metric,
                passive_only: true,
                allow_rotations: false,
                use_rescaling: asymmetric,
                beta_range: None,
            })
            .register(SplitSieveEstimator {
                slack,
                ram_budget: RamBudget::Strict,
                d4f,
                metric,
                passive_only: false,
                allow_rotations: false,
                use_rescaling: asymmetric,
                beta_range: None,
            })
            .register(SplitSieveEstimator {
                slack,
                ram_budget: RamBudget::DEFAULT_EXPANDED,
                d4f,
                metric,
                passive_only: false,
                allow_rotations: false,
                use_rescaling: asymmetric,
                beta_range: None,
            })
            .register(SphericalSplitSieveEstimator {
                slack,
                ram_budget: RamBudget::Strict,
                d4f,
                metric,
                use_rescaling: asymmetric,
                beta_range: None,
            })
            .register(SphericalSplitSieveEstimator {
                slack,
                ram_budget: SphericalSplitSieveEstimator::DEFAULT_EXPANDED_BUDGET,
                d4f,
                metric,
                use_rescaling: asymmetric,
                beta_range: None,
            })
            .register(CoprimeCodeSplitSieveEstimator {
                slack,
                ram_budget: RamBudget::Strict,
                d4f,
                metric,
                use_rescaling: asymmetric,
                beta_range: None,
            })
            .register(CoprimeCodeSplitSieveEstimator {
                slack,
                ram_budget: CoprimeCodeSplitSieveEstimator::DEFAULT_EXPANDED_BUDGET,
                d4f,
                metric,
                use_rescaling: asymmetric,
                beta_range: None,
            });
        reg
    }

    /// Register a custom `CostEstimator` implementation.
    pub fn register(&mut self, estimator: impl CostEstimator + 'static) -> &mut Self {
        self.estimators.push(Box::new(estimator));
        self
    }

    /// Retain only estimators whose `model_name()` appears in `selected`.
    /// Returns an error listing available models if any requested name is unknown.
    pub fn retain_models(&mut self, selected: &[&str]) -> Result<(), String> {
        let available: Vec<String> = self
            .estimators
            .iter()
            .map(|e| e.model_name().to_string())
            .collect();
        for &req in selected {
            if !available.iter().any(|a| a == req) {
                return Err(format!(
                    "unknown estimator model '{req}'; available: {}",
                    available.join(", ")
                ));
            }
        }
        self.estimators
            .retain(|e| selected.contains(&e.model_name()));
        Ok(())
    }

    /// Machine names of all registered estimators in column order.
    pub fn model_names(&self) -> Vec<&str> {
        self.estimators.iter().map(|e| e.model_name()).collect()
    }

    /// Human-readable column headers of all registered estimators in column order.
    pub fn display_names(&self) -> Vec<&str> {
        self.estimators.iter().map(|e| e.display_name()).collect()
    }

    /// Evaluate every registered estimator on `raw_spec`, optionally reusing precomputed
    /// `(target_id, model_name)` entries from `cached` (only computing missing entries).
    pub fn evaluate_target_with_cache(
        &self,
        raw_spec: &ProblemSpec,
        cached: Option<&BTreeMap<(String, String), Option<SecurityEstimate>>>,
    ) -> ComparisonRow {
        let spec = if self.asymmetric {
            raw_spec.clone()
        } else {
            raw_spec.with_unified_bound()
        };

        let estimates: Vec<Option<SecurityEstimate>> = self
            .estimators
            .iter()
            .map(|e| {
                if let Some(map) = cached {
                    if let Some(hit) = map.get(&(spec.id.clone(), e.model_name().to_string())) {
                        return hit.clone();
                    }
                }
                e.estimate(&spec)
            })
            .collect();

        let rand_bits = estimates
            .iter()
            .flatten()
            .find(|e| e.model == "dilithium-rand")
            .map(|e| e.core_svp_bits);

        let best_attack = estimates
            .iter()
            .flatten()
            .filter(|e| e.model != "le-zgsa" && e.model != "dilithium-rand")
            .map(|e| e.core_svp_bits)
            .fold(f64::INFINITY, f64::min);

        let best_delta_vs_rand = match (rand_bits, best_attack.is_finite()) {
            (Some(rb), true) => Some(best_attack - rb),
            _ => None,
        };

        ComparisonRow {
            target_id: spec.id,
            suite: spec.suite,
            source: spec.source,
            metric: self.metric,
            slack: self.slack,
            d4f: self.d4f,
            asymmetric: self.asymmetric,
            estimates,
            best_delta_vs_rand,
        }
    }

    /// Evaluate every registered estimator on `raw_spec` (applying unified-bound collapse when `!asymmetric`).
    pub fn evaluate_target(&self, raw_spec: &ProblemSpec) -> ComparisonRow {
        self.evaluate_target_with_cache(raw_spec, None)
    }

    /// Evaluate every registered estimator across a slice of specs in parallel (preserving spec order).
    pub fn evaluate_all(&self, specs: &[ProblemSpec]) -> Vec<ComparisonRow> {
        specs.par_iter().map(|s| self.evaluate_target(s)).collect()
    }

    /// Evaluate across specs in parallel while reusing cached `(target_id, model_name)` entries.
    pub fn evaluate_all_with_cache(
        &self,
        specs: &[ProblemSpec],
        cached: &BTreeMap<(String, String), Option<SecurityEstimate>>,
    ) -> Vec<ComparisonRow> {
        specs
            .par_iter()
            .map(|s| self.evaluate_target_with_cache(s, Some(cached)))
            .collect()
    }
}
