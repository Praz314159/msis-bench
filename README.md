# `msis-bench`

An open, pure-Rust **benchmark suite, cost estimator, empirical assumption auditor, and scaled challenge ladder** for infinity-norm Module-SIS (`MSIS∞`) and `SIS∞` lattice assumptions — powering **[msis-bench.org](https://msis-bench.org/)**.

`msis-bench` tracks the concrete hardness of `MSIS∞` and `SIS∞` across cryptosystems whose security reduces to infinity-norm lattice assumptions — including NIST's standardized **FIPS 204 ML-DSA** digital signature, **Threshold ML-DSA**, historical **Dilithium Round 2** parameter sets, and community-submitted `.toml` specifications (signatures, threshold protocols, commitments, or proof systems). Competing Rust attack estimators are evaluated under explicit cost-model regimes alongside a scaled challenge ladder verified in exact 128-bit integer arithmetic.

- **Live Tracker:** [msis-bench.org](https://msis-bench.org/)
- **Accompanying Paper:** [Beyond the Randomized-Basis: Split-Sieve Attacks on ML-DSA (ePrint 2026/3399)](https://eprint.iacr.org/2026/3399)
- **Full-Size Standings:** [`STANDINGS.md`](STANDINGS.md) — auto-generated Core-SVP standings across [`schemes/`](schemes/README.md) (classical zero-D4f, physical slack `√(4/3)`, conservative/standard D4f for Split-Sieve against zero-D4f baselines, and quantum `0.265β`)
- **Scaled Challenge Leaderboard:** [`challenges/LEADERBOARD.md`](challenges/LEADERBOARD.md) ([rules & how to submit](challenges/README.md)) — fixed-seed `q`-barrier instances (`q = 257` and `q = 8,380,417`) verified in exact 128-bit integer arithmetic by CI

## Current FIPS 204 ML-DSA Standings (Snapshot)

Classical Core-SVP (`0.292β`, zero D4f, nominal slack `1.0`, zero ring rotations). Lower bit cost means a stronger attack; `vs. Spec` compares the leading solver against the published single-vector randomized-basis benchmark (`dilithium-rand`).

| Target | NIST Tier | Best Attack | Leading Solver | vs. Spec |
| :--- | :---: | :---: | :--- | :---: |
| `mldsa-44-euf` | L2 (128 b) | `123.1 b` | `le-zgsa` | `-0.6 b` |
| `mldsa-44-suf` | L2 (128 b) | `122.0 b` | `dilithium-rand` | `baseline` |
| `mldsa-65-euf` | L3 (192 b) | `185.2 b` | `split-spherical-expanded` | `-1.4 b` |
| `mldsa-65-suf` | L3 (192 b) | `171.3 b` | `code-split-expanded` | `-5.0 b` |
| `mldsa-87-euf` | L5 (256 b) | `259.2 b` | `code-split-expanded` | `-6.6 b` |
| `mldsa-87-suf` | L5 (256 b) | `243.0 b` | `code-split-expanded` | `-10.9 b` |

> **Note:** Core-SVP omits concrete gate counts and RAM-access overheads; NIST security categories for FIPS 204 ML-DSA remain intact. See [`STANDINGS.md`](STANDINGS.md) or [msis-bench.org](https://msis-bench.org/) for all regimes, schemes, and competing solvers.

## Quick Start

Requires Rust 1.87+ (pure Rust, no C/C++ dependencies):

```bash
cargo test --workspace
# Optional: install the `msis-bench` binary onto your PATH
cargo install --path crates/msis-cli
```

### 1. Evaluate Schemes & Compare Competing Solvers

```bash
# Compare all registered estimators across a scheme file or the entire catalog
cargo run --release -p msis-cli -- compare --spec schemes/fips204.toml --d4f none --slack 1.0 --format markdown
cargo run --release -p msis-cli -- compare --spec examples/custom_scheme.toml --metric quantum

# Inspect q-barrier geometry (ρ₂, ρ₄, β_q) across all tracked schemes
cargo run --release -p msis-cli -- qbarrier --spec schemes/

# Regenerate canonical STANDINGS.md and site/data/standings.json (supports incremental --merge-from)
cargo run --release -p msis-cli -- standings --spec schemes/ --write-md STANDINGS.md --write-json site/data/standings.json
```

### 2. Scaled Concrete Challenges & External Toolchains

Export any rung from `challenges/ladder.toml` to `.fplll` or JSON for `fpylll`, `G6K`, `flatter`, CUDA, or Rust solvers, and verify witness vectors locally in exact 128-bit integer arithmetic (`H x ≡ 0 mod q`, `x != 0`, `‖x‖∞ <= s`):

```bash
# Export an open challenge rung to FPLLL
cargo run --release -p msis-cli -- export --spec challenges/ladder.toml --id msis-q257-02 --format fplll --out rung2.fplll

# Verify a challenge submission and check leaderboard consistency
cargo run --release -p msis-cli -- challenge verify \
  --ladder challenges/ladder.toml \
  --submissions challenges/submissions/ \
  --check-leaderboard challenges/LEADERBOARD.md
```

### 3. Empirical Audits & Sieve-Pool Exchange

Run in-process BKZ/sieve audits or import external reduced bases and sieve pools from `fpylll` / `G6K` (see [`adapters/README.md`](adapters/README.md)):

```bash
# Audit Z-shape profile or peeled sublattice angular statistics
cargo run --release -p msis-cli -- audit zshape --id qbar-mod-d16-k6-l5-q257 --beta 10
cargo run --release -p msis-cli -- audit subspace --id qbar-mod-d16-k5-l4-q257 --peel-k1 10 --beta 14 --beta-sub 30

# Run a multi-solver sweep and independently verify outputs
cargo run --release -p msis-cli -- sweep --preset qbarrier-hard --filter qbar-mod-d16-k5-l4-q257 \
  --solvers bkz-l2,bkz-sieve,irls-bkz,passive-split-sieve --beta 10 --seeds 3 --out sweep.json
cargo run --release -p msis-cli -- verify sweep.json
```

## Workspace Architecture

Clean 4-crate acyclic dependency graph designed around the underlying `MSIS∞` / `SIS∞` assumptions (arbitrary ring dimension `d >= 1`, modulus `q`, symmetric or asymmetric bounds `(s_z, s_r)`):

| Crate | Dependencies | Role |
| :--- | :--- | :--- |
| [`crates/msis-model`](crates/msis-model/README.md) | `serde`, `toml`, `rand_chacha`, `sha2` | Pure domain & math: overflow-safe `Modulus`, contiguous row-major `Matrix<T>`, typed coordinate spaces (`FullVec`, `Zone2Vec`, `Zone1Residue`, proof-carrying `VerifiedSolution`), TOML specs & built-in presets, and FPLLL/JSON I/O. |
| [`crates/msis-estimate`](crates/msis-estimate/README.md) | `msis-model`, `rayon` | Symbolic & numerical Core-SVP and concrete-gate estimators: `q`-barrier diagnostics (`ρ₂`, `ρ₄`, `β_q`, `β_sph`), `CostMetric` (`classical`, `quantum`, `quantum-cl21`, `matzov22`), `CostEstimator` trait, `EstimatorRegistry`, `LatticeEstimatorModel`, `DilithiumRandomizedModel`, `SplitSieveEstimator`, `SphericalSplitSieveEstimator`, `CoprimeCodeSingleVectorEstimator`, and `CoprimeCodeSplitSieveEstimator`. |
| [`crates/msis-lattice`](crates/msis-lattice/README.md) | `msis-model`, `msis-estimate`, `rayon` | Concrete lattice algorithms & audit engine: flat-buffer `GsoState`, zero-alloc LLL, progressive BKZ-β, Klein-sampled GaussSieve, `PassiveSplitSieveSolver`, `SphericalSplitSieveSolver`, `CoprimeCodeSolver`, `PlainBkzSolver`, `IrlsBkzSolver`, and reusable audits accepting in-process BKZ or external `.fplll` bases and sieve pools. |
| [`crates/msis-cli`](crates/msis-cli/README.md) | `msis-model`, `msis-estimate`, `msis-lattice`, `clap` | Thin `msis-bench` CLI exposing `list`, `qbarrier`, `estimate`, `compare`, `standings`, `challenge`, `audit`, `export`, `sweep`, `solve-pool`, and `verify`. |

## Contributing

Contributions are welcome via pull request:

- **Add a Scheme:** Add a `.toml` spec under [`schemes/`](schemes/README.md) with its `category` (`standard`, `signature`, `threshold`, `proof-system`, `commitment`, or `historical`) and regenerate standings; every registered solver evaluates it automatically.
- **Register a Competing Solver:** Implement `CostEstimator` in `crates/msis-estimate/src/registry.rs` to enter `STANDINGS.md` and `msis-bench.org` with no frontend changes.
- **Submit a Challenge Solution:** Solve any open rung in `challenges/ladder.toml` and open a PR with your verified JSON witness under `challenges/submissions/` (see [`challenges/README.md`](challenges/README.md)).

See [`CONTRIBUTING.md`](CONTRIBUTING.md) for guidelines and [`AGENTS.md`](AGENTS.md) for technical invariants.

## Reproducing the Split-Sieve Paper Benchmarks

The initial Split-Sieve estimators and empirical assumption audits shipped in `msis-bench` originate from:

> **[Beyond the Randomized-Basis: Split-Sieve Attacks on ML-DSA](https://eprint.iacr.org/2026/3399)**
> Prashanth Ramakrishna (IACR Cryptology ePrint Archive, Paper 2026/3399, 2026)

To reproduce all tables and empirical audits reported in that paper end-to-end:

```bash
./scripts/reproduce_paper.sh
```

Or run individual paper tables directly:

```bash
cargo run --release -p msis-cli -- estimate --preset fips204 --d4f none --slack 1.0
cargo run --release -p msis-cli -- estimate --preset fips204 --d4f none --slack physical
cargo run --release -p msis-cli -- estimate --preset fips204 --filter euf --d4f none --slack 1.0 --asymmetric
cargo run --release -p msis-cli -- estimate --preset fips204 --d4f std --slack 1.0
cargo run --release -p msis-cli -- estimate --preset fips204 --d4f cons --slack 1.0
cargo run --release -p msis-cli -- audit e2e --id qbar-mod-d16-k5-l4-q257 --beta 10 --k1 10 --beta-sub 32 --seeds 25
```

```bibtex
@misc{Ramakrishna26,
  author       = {Prashanth Ramakrishna},
  title        = {Beyond the Randomized-Basis: Split-Sieve Attacks on {ML-DSA}},
  howpublished = {Cryptology {ePrint} Archive, Paper 2026/3399},
  year         = {2026},
  url          = {https://eprint.iacr.org/2026/3399},
  note         = {Software: \url{https://github.com/Praz314159/msis-bench}}
}
```

## License

Dual-licensed under MIT or Apache-2.0 (`LICENSE`).
