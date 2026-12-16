# `msis-bench`

A standalone, pure-Rust **MSIS∞ / SIS∞ security estimator, empirical assumption auditor, and solver benchmark suite**, accompanying:

> **Beyond the Randomized Basis: Split-Sieve Attacks on ML-DSA**
> Prashanth Ramakrishna (2026)

`msis-bench` is organized around the underlying lattice assumptions (SIS∞ and negacyclic MSIS∞ with arbitrary ring dimension `d >= 1`, modulus `q`, and symmetric or asymmetric bounds `(s_z, s_r)`), with **FIPS 204 ML-DSA** and **threshold ML-DSA** shipped as built-in TOML presets alongside custom user `.toml` specs and external `.fplll` basis import/export (`G6K`, `fpylll`, `flatter`).

## Headline Results (FIPS 204 ML-DSA)

Classical Core-SVP estimates (`log2(T_BKZ + sum T_l)`, zero ring rotations throughout) at nominal slack `1.0` and physical sieve slack `√(4/3)`:

| Target (slack) | Lattice Est. | Dilithium Rand. | ZZQ26 (D4f) | Split-Sieve Strict | Split-Sieve Exp. | Split-Sieve + D4f (Exp.) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| ML-DSA-65 EUF (`1.0`) | 201.8 | 186.6 | — | 187.5 | **186.0** | **176.0** |
| ML-DSA-65 SUF (`1.0`) | 200.1 | 176.4 | 171.8 | **175.8** | **173.6** | **165.3** (`-6.5` vs ZZQ26) |
| ML-DSA-87 EUF (`1.0`) | 294.5 | 265.9 | — | **265.0** | **262.2** | **249.5** |
| ML-DSA-87 SUF (`1.0`) | 291.6 | 253.9 | 247.8 | **250.7** | **247.5** | **235.2** (`-12.6` vs ZZQ26) |
| ML-DSA-65 SUF (`√(4/3)`) | 200.1 | 180.5 | — | **178.7** | **176.9** | **167.6** |
| ML-DSA-87 SUF (`√(4/3)`) | 291.6 | 259.4 | — | **254.2** | **250.7** | **239.6** |

> **Note:** NIST security categories for FIPS 204 ML-DSA remain intact once concrete gate and memory-access overheads are added.

## Community Standings & Open Challenges

- **Live Observatory:** https://msis-bench.org/ (auto-deployed from [`site/`](site/index.html) via GitHub Pages)
- **Full-Size Analytical Standings:** [`STANDINGS.md`](STANDINGS.md) — canonical concrete Core-SVP standings across every scheme in [`schemes/`](schemes/README.md) (zero-D4f, conservative/standard D4f, nominal & physical slack, classical & quantum), auto-generated from runnable `CostEstimator` implementations in `crates/msis-estimate`.
- **Scaled Concrete Challenge Hall of Fame:** [`challenges/LEADERBOARD.md`](challenges/LEADERBOARD.md) ([rules & how to submit](challenges/README.md)) — fixed-seed scaled MSIS∞ `q`-barrier instances (`q = 257` and `q = 8,380,417`) verified in exact 128-bit arithmetic by CI (`msis-bench challenge verify`).

## Workspace Architecture

Clean 4-crate acyclic dependency graph:

| Crate | Dependencies | Role |
| :--- | :--- | :--- |
| [`crates/msis-model`](crates/msis-model/README.md) | `serde`, `toml`, `rand_chacha`, `sha2` | Pure domain & math: overflow-safe `Modulus`, contiguous row-major `Matrix<T>`, typed coordinate spaces (`FullVec`, `Zone2Vec`, `Zone1Residue`, proof-carrying `VerifiedSolution`), TOML specs & embedded presets (`fips204`, `threshold-mldsa`, `qbarrier-hard`, `mldsa-scaled`), and FPLLL read/write + JSON I/O. |
| [`crates/msis-estimate`](crates/msis-estimate/README.md) | `msis-model`, `rayon` | Symbolic & numerical Core-SVP estimators: `q`-barrier diagnostics (`ρ₂`, `ρ₄`, `β_q`, `β_sph`), Z-shape & randomized GSO models, orthogonal `CostMetric` (`classical`, `quantum`, `quantum-cl21`), uniform `CostEstimator` trait, extensible `EstimatorRegistry`, `LatticeEstimatorModel`, `DilithiumRandomizedModel`, and `SplitSieveEstimator` (Passive/BDGL, Strict/Expanded RAM, two-stage D4f). |
| [`crates/msis-lattice`](crates/msis-lattice/README.md) | `msis-model`, `msis-estimate`, `rayon` | Concrete lattice algorithms & empirical audit engine: flat-buffer `GsoState`, zero-alloc LLL, progressive BKZ-β (Schnorr–Euchner), Klein-sampled Micciancio–Voulgaris GaussSieve, `PassiveSplitSieveSolver` (Algorithm 2, deterministic `BTreeMap`), `PlainBkzSolver`, `IrlsBkzSolver`, and reusable audits (`audit_zshape`, `audit_subspace_basis`, `run_e2e_audit`) accepting both in-process BKZ and external `.fplll` bases. |
| [`crates/msis-cli`](crates/msis-cli/README.md) | `msis-model`, `msis-estimate`, `msis-lattice`, `clap` | Thin `msis-bench` binary exposing `list`, `qbarrier`, `estimate`, `compare`, `standings`, `challenge`, `audit`, `export`, `sweep`, `solve-pool`, and `verify`. |

## Quick Start

Requires Rust 1.87+ (pure Rust, no C/C++ dependencies):

```bash
cargo test --workspace
```

### 1. Concrete Security Estimation (Built-In Presets or Custom TOML)

```bash
# Inspect q-barrier geometry (Table 3)
cargo run --release -p msis-cli -- qbarrier --preset fips204

# Zero-D4f Split-Sieve on FIPS 204 (Tables 1 & 5)
cargo run --release -p msis-cli -- estimate --preset fips204 --d4f none --slack 1.0
cargo run --release -p msis-cli -- estimate --preset fips204 --d4f none --slack physical

# Exact asymmetric EUF formulations (Table 6)
cargo run --release -p msis-cli -- estimate --preset fips204 --filter euf --d4f none --slack 1.0 --asymmetric

# Split-Sieve + two-stage D4f (Table 7: standard Ducas18 & conservative ZZQ26)
cargo run --release -p msis-cli -- estimate --preset fips204 --d4f std  --slack 1.0
cargo run --release -p msis-cli -- estimate --preset fips204 --d4f cons --slack 1.0

# Evaluate a custom scheme or the entire community schemes/ catalog side-by-side
cargo run --release -p msis-cli -- qbarrier --spec schemes/
cargo run --release -p msis-cli -- compare --spec schemes/fips204.toml --d4f none --slack 1.0 --format markdown
cargo run --release -p msis-cli -- compare --spec examples/custom_scheme.toml --metric quantum
```

See [`schemes/README.md`](schemes/README.md) to add your own ℓ∞-MSIS scheme to the community catalog in a single `.toml` PR.

### 2. Empirical Assumption Audits (In-Process BKZ or External G6K / `fpylll` Bases)

```bash
# Figure 7a: empirical vs. GSA Z-shape calibration
cargo run --release -p msis-cli -- audit zshape --id qbar-mod-d16-k6-l5-q257 --beta 10

# Table 10 / Figure 8: V_beta GaussSieve angular concentration, multi-level pruning & leverage scores
cargo run --release -p msis-cli -- audit subspace --id qbar-mod-d16-k5-l4-q257 --peel-k1 10 --beta 14 --beta-sub 30

# Table 11: 25-seed end-to-end Passive Split-Sieve vs. baselines on real BKZ-10 bases
cargo run --release -p msis-cli -- audit e2e --id qbar-mod-d16-k5-l4-q257 --beta 10 --k1 10 --beta-sub 32 --seeds 25

# External G6K / flatter / fpylll roundtrip: export peeled Zone-2 Lambda_2, reduce externally, audit back in Rust
cargo run --release -p msis-cli -- export --id qbar-mod-d16-k5-l4-q257 --peel-k1 10 --format fplll --out z2.fplll
# ... reduce z2.fplll with G6K / flatter -> z2_reduced.fplll ...
cargo run --release -p msis-cli -- audit subspace --fplll z2_reduced.fplll --beta-sub 32
```

### 3. Solver Sweeps & Independent Verification

```bash
cargo run --release -p msis-cli -- sweep --preset qbarrier-hard --filter qbar-mod-d16-k5-l4-q257 \
  --solvers bkz-l2,bkz-sieve,irls-bkz,passive-split-sieve --beta 10 --seeds 3 --out results/sweep.json
cargo run --release -p msis-cli -- verify results/sweep.json
```

Or reproduce all paper tables and audits with a single script: `./scripts/reproduce_paper.sh`.

## Contributing

Contributions are welcome — including new scheme `.toml` specs, attack/cost models, concrete combiners, and external toolchain adapters (`G6K`, `fpylll`, `flatter`). See [`CONTRIBUTING.md`](CONTRIBUTING.md) for guidelines and [`AGENTS.md`](AGENTS.md) for architectural invariants.

## Citation

```bibtex
@misc{Ramakrishna26,
  author       = {Prashanth Ramakrishna},
  title        = {Beyond the Randomized Basis: Split-Sieve Attacks on {ML-DSA}},
  howpublished = {Cryptology ePrint Archive},
  year         = {2026},
  note         = {Software: \url{https://github.com/Praz314159/msis-bench}}
}
```

## License

Dual-licensed under MIT or Apache-2.0 (`LICENSE`).
