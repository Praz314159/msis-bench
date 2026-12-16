# `msis-model`

Core mathematical domain, typed modular vectors, TOML specifications, built-in presets, and FPLLL/JSON I/O for `msis-bench`.

This crate carries minimal dependencies (`serde`, `serde_json`, `toml`, `rand_chacha`, `sha2`) and zero lattice-reduction or estimation logic, so downstream tools can share exact parameter definitions, instances, and `i128` verification without pulling in BKZ or sieving code.

## Modules & Key Types

| Module | Contents |
| :--- | :--- |
| `modulus` | `Modulus(i64)` — overflow-safe `i128` arithmetic (`pos`, `center`, `neg_pos`, `sub_center`, `inv`, `center_slice`, `is_nontrivial`, `Modulus::MLDSA_Q`). |
| `matrix` | `Matrix<T>` — contiguous row-major dense buffer (`row`, `row_mut`, `swap_rows`, `two_rows_mut`) plus `linf_norm`, `l1_norm`, `l2_norm`, `l4_norm`, `dot_f64`, `dot_i64_f64`, and `canonicalize_sign`. |
| `vectors` | Zero-cost coordinate-space newtypes preventing silent slice/convention mixups: `FullVec` (in `ℤ^m`), `Zone2Vec` (in `Λ₂ ⊂ ℤ^(m₂)`), `Zone1Residue` (in `[0, q)^(k₁)`), `VerificationReport`, and proof-carrying `VerifiedSolution` (constructible only via `SisInstance::verify`). |
| `spec` | Algebraic enums (`LatticeKind`, `NormBound`, `SieveSlack`, `RamBudget`, `D4fModel`), `ProblemSpec` (with optional `source` citation metadata), `SpecBundle` (single `.toml` or directory loading via `from_path`), and embedded presets (`fips204`, `threshold-mldsa`, `qbarrier-hard`, `mldsa-scaled`). |
| `instance` | `SisInstance` — deterministic SHA-256/ChaCha20 parity-check generator, full `qary_lattice_basis`, peeled `zone2_lattice_basis(k1)`, `zone1_residue`, `lift_zone2`, `negacyclic_rotate`, and exact `i128` `verify`. |
| `io` | FPLLL text parser & writer (`read_fplll_matrix`, `write_fplll_matrix`, `export_fplll_basis`, `export_fplll_zone2_basis`), JSON `ExportedChallenge`, `Certificate`, `ExternalSievePool` (`read_sieve_pool_str`, `read_sieve_pool_file`, `write_sieve_pool_json`), and `ChallengeSubmission` (`read_challenge_submission_file`, `read_challenge_submissions_dir`). |

## Example

```rust
use msis_model::{load_preset, SisInstance, Zone2Vec};

let spec = load_preset("qbarrier-hard")?
    .into_iter()
    .find(|s| s.id == "qbar-mod-d16-k5-l4-q257")
    .unwrap();
let inst = SisInstance::generate(spec);

// Peel k1 = 10 parity-check rows into Zone 1 and verify lift roundtrip
let z2_basis = inst.zone2_lattice_basis(10);
let v = Zone2Vec::new(z2_basis.row(0).to_vec());
let u = inst.zone1_residue(&v, 10);
let full = inst.lift_zone2(&v, &u);
let (report, _verified) = inst.verify(&full);
assert!(report.modular_ok);
```

## Built-In TOML Presets

Embedded directly via `include_str!` from `presets/`:

- `presets/fips204.toml` — FIPS 204 ML-DSA-44/65/87 (EUF `[A|I|t]`, EUF `[A|I]`, and SUF `[A|I]`).
- `presets/threshold_mldsa.toml` — higher-slack threshold ML-DSA / multi-signature regimes (`s ∈ {⌊q/6⌋, ⌊q/4⌋}`).
- `presets/qbarrier_hard.toml` — desktop-scale unstructured and negacyclic module instances in the authentic `q`-barrier regime (`ρ₂ > 1`, `ρ₄ < 1`).
- `presets/mldsa_scaled.toml` — scaled negacyclic ladder preserving the exact FIPS 204 modulus `q = 8,380,417`.
