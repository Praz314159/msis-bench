# `msis-estimate`

Symbolic and numerical Core-SVP security estimators for SIS∞ and MSIS∞.

Depends only on `msis-model` and `rayon` (no BKZ or sieving code), making it lightweight to embed inside external parameter-selection tools or automated security estimators.

## Modules & Models

| Module | Contents |
| :--- | :--- |
| `geometry` | Core-SVP constants (`C_SVP_CLASSICAL`, `C_SVP_QUANTUM`, `C_MEM_SIEVE`), Chen's `delta_bkz` & small-β `delta_0`, Ducas D4f `f_ducas` & conservative `f_zzq_conservative`, exact Lemma 3.2 `p_ok(b, rho)`, exact Lemma 4.1 spherical cap `p_cap_exact_log2(tau, beta)` & fast `p_cap_fast_log2`, iterated truncated-triangular Zone-1 survival `iterated_trunc_tri_surv`, exact saddlepoint `exact_sphere_box_rate`, `TorusBallTable` with exact Fubini submanifold collision correction (`torus_s2g_fubini_lq_per_coord`) and Riesz–Sobolev-optimal Quenched Torus-Ball Carving (`quenched_torus_kkt_curve`, `quenched_ball_kkt`), Royen Gaussian proxy `p_z2_log2`, and piecewise-linear Z-shape profiles (`zshape_k1_l1`, `l1_after_peel`, `theoretical_zshape_log2_profile`). |
| `qbarrier` | `analyze_qbarrier(&ProblemSpec) -> QBarrierReport` — computes `ρ₂ = (s/q) √(m/3)`, `ρ₄ = (s/q) (m/5)^(1/4)`, expected box solution count `log2(#sol)`, `β_q`, and `β_sph`. |
| `baselines` | Orthogonal `CostMetric` (`ClassicalCoreSvp` `0.292 β`, `QuantumCoreSvp` `0.265 β` with BBHT LSH + final-level Grover, `QuantumCl21` `0.257 β`, `Matzov22Gates` concrete RAM-model gates, `Custom`), quantum search helpers (`quantum_bbht_lsh_level_log2`, `quantum_final_grover_log2`), uniform `CostEstimator` trait, and `SecurityEstimate` struct implemented by `LatticeEstimatorModel` (`le-zgsa`, `L = 1`) and `DilithiumRandomizedModel` (`dilithium-rand`, Dilithium Appendix C.3 `k₁ = 0`, `L = 1`). |
| `registry` | `EstimatorRegistry` and `ComparisonRow` — extensible model registry (`EstimatorRegistry::standard`, `.register(...)`, `.retain_models(...)`, `.evaluate_all(...)`) driving side-by-side comparisons across arbitrary `ProblemSpec` collections. |
| `split_sieve` | `SplitSieveEstimator` — parallel step-1 β-optimizer for `ℓ∞`-box Split-Sieve supporting Passive (Alg. 2) and BDGL-LSH (Alg. 3) filtering, `RamBudget::{Strict, Expanded, Unbounded}`, `SieveSlack::{Nominal, Physical, Custom}`, `CostMetric`, and `D4fModel::{None, Conservative, StandardDucas18}` via unprojected leading-sublattice sieving on `Λ_[1, β']`. |
| `spherical_split_sieve` | `SphericalSplitSieveEstimator` — Staggered Spherical Zone-1 Split-Sieve (`split-spherical-strict`, `split-spherical-expanded`, `split-spherical-unbounded`) combining Riesz–Sobolev progressive Euclidean-ball Zone-1 contraction (`B₂^{G_ℓ}`), exact Quenched Torus-Ball Carving / Fubini `S^{2g-1}` Product-LSH KKT envelope with kink-chord optimization on both intermediate balls and final boxes, optional final-level torus-ball targeting, back-loaded minimax `g`-rebalancing, `τ_Z2 ≤ 0.48`, ramping/tapering RAM (`M ≤ RAM_LE`), and decoupled D4f truncation (`β' <= β - f_BKZ`). |
| `coprime_code` | `CoprimeCodeSingleVectorEstimator` (`code-l1`, constructive single-vector `L = 1` realization of `dilithium-rand` via `Λ' = Λ_q^⊥(H) ∩ Λ_{p'}^⊥(C)`) and `CoprimeCodeSplitSieveEstimator` (`code-split-strict`, `code-split-expanded`, Coprime-Code Under-Peeling `0 <= k₁ <= k₁,nat` + Staggered Spherical Split-Sieve) enforcing both exact GV Minimum Norm and Rankin Sublattice-Volume Dominance (`r log₂ p' >= Δ_area + 4`). |

## Example

```rust
use msis_estimate::{
    CostEstimator, DilithiumRandomizedModel, LatticeEstimatorModel, SplitSieveEstimator,
};
use msis_model::{load_preset, D4fModel, RamBudget, SieveSlack};

let spec = load_preset("fips204")?
    .into_iter()
    .find(|s| s.id == "mldsa-87-suf")
    .unwrap()
    .with_unified_bound();

let le = LatticeEstimatorModel::new(SieveSlack::Nominal, false).evaluate(&spec);
let rand = DilithiumRandomizedModel::new(SieveSlack::Nominal, false).evaluate(&spec);
let ss = SplitSieveEstimator {
    slack: SieveSlack::Nominal,
    ram_budget: RamBudget::DEFAULT_EXPANDED,
    d4f: D4fModel::StandardDucas18,
    ..Default::default()
}
.estimate(&spec)
.unwrap();

println!(
    "LE={:.1}, Dilithium rand={:.1}, Split-Sieve+D4f={:.1}",
    le.core_svp_bits, rand.core_svp_bits, ss.core_svp_bits
);
```

## Tests

```bash
cargo test -p msis-estimate
```

Includes exact analytical checks for Lemma 3.2, Lemma 4.1 (`S^29` and `S^26`), iterated Zone-1 survival (`0.750 / 0.806 / 0.809`), Ducas D4f values (`f_ducas(619) = 49`, `f_ducas(892) = 64`), exact saddlepoint sphere-box volume conservation & Torus-to-Sphere embedding monotonicity, Table 3 `q`-barrier ratios, ML-DSA-87 Tables 5 & 7 regression locks, and Staggered Spherical Zone-1 frontier anchors.
