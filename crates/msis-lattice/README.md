# `msis-lattice`

Pure-Rust, cache-friendly lattice reduction, Klein-sampled GaussSieve, Split-Sieve solvers, and empirical assumption audit engine.

Every hot matrix structure (`basis`, `b_star`, `mu`) is stored in contiguous row-major `Matrix<T>` buffers with zero-allocation `size_reduce_row` and `O(n)` Gram–Schmidt swap updates. All randomized algorithms accept an explicit `&mut impl Rng` and use deterministic `BTreeMap` bucketing for bit-for-bit reproducible runs.

## Modules

| Module | Contents |
| :--- | :--- |
| `gso` | `GsoState` — exact integer basis + floating-point MGS with re-orthogonalization, optional positive diagonal metric `W = diag(w_j)`, `O(n)` `swap_rows_fast`, `q_plateau_len`, and exact subspace `leverage_scores(beta)` (`h_j(V_β)`). |
| `bkz` | `lll_reduce`, progressive `bkz_reduce` (Schnorr–Euchner enumeration with conservative pruning for `β >= 20`), and `BasisSource::{BkzReduce, ExternalFplll, Precomputed}` for unified in-process or external-basis workflows. |
| `sieve` | `sample_discrete_gaussian_1d`, `klein_sample_sublattice`, and authentic Micciancio–Voulgaris `gauss_sieve_sublattice` running strictly inside `Λ_[start, end)` with exact `i128` pairwise reduction. |
| `solver` | Pluggable `SisSolver` trait (`SolverConfig`, `SolveOutcome`, `SolveStats`) implemented by `PlainBkzSolver` (`bkz-l2` / `bkz-sieve`), `IrlsBkzSolver` (`irls-bkz`), `PassiveSplitSieveSolver` (Algorithm 2: `build_base_entries`, `passive_merge_level`, `MergeLevelParams`, `SplitSieveEntry`, plus `solve_from_pool`), `SphericalSplitSieveSolver` (Staggered Spherical Zone-1: `spherical_merge_level`, `SphericalMergeLevelParams`, `SphericalSplitSieveConfig`, plus `solve_from_pool`), and `CoprimeCodeSolver` (`coprime-code` / `coprime-code-split`, with `coprime_code_sublattice_basis`, `extended_hamming_parity_check`, `random_coprime_parity_check`, and `count_trivial_q_basis_rows`). |
| `audit` | Reusable empirical audit engine: `audit_zshape` (empirical vs. GSA Z-shape RMSE, `q`-plateau, slope, kurtosis), `audit_subspace_basis` (GaussSieve `d_eff`, cap hit rates, multi-level pruning invariance, leverage-score dispersion vs. Haar `Beta(β/2, (m₂ - β)/2)`, exact full-vector Royen penalty), `audit_sieve_pool` (direct angular & leverage audit on imported external sieve pools), and `run_e2e_audit` (multi-seed Table 11 benchmark). |

## Auditing External `G6K` / `flatter` Bases

Because `audit_subspace_basis` and `audit_zshape` operate directly on `GsoState` / `BasisSource::ExternalFplll`, you can reduce a peeled Zone-2 basis externally at `β = 50..80` and audit it in Rust:

```rust
use std::path::Path;
use msis_lattice::{audit_subspace_basis, GsoState};
use msis_model::read_fplll_file;

let basis = read_fplll_file(Path::new("z2_reduced.fplll"))?;
let gso = GsoState::new(basis, None);
let report = audit_subspace_basis(&gso, 48, 600, 0.25, 0.20, 3, 42);
println!("d_eff={:.2}, Royen penalty={:+.3} bits", report.base_d_eff, report.royen_anisotropy_penalty_bits);
```

## Tests

```bash
cargo test -p msis-lattice
```

Verifies the GaussSieve pairwise-reduction invariant (`|<u, v>| <= 0.5 * max(||u||², ||v||²)`), leverage-score trace (`sum h_j = β`) + FPLLL roundtrip audit, lifted kernel membership for `PassiveSplitSieveSolver`, `SphericalSplitSieveSolver`, and `CoprimeCodeSolver`, and exact `q`-plateau dissolution on FIPS 204 modulus `q = 8,380,417`.
