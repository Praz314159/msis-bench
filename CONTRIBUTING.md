# Contributing to `msis-bench`

Contributions from cryptanalysts, lattice scheme designers, and Rust/Python engineers are welcome. `msis-bench` is designed to be an open, assumption-centric workbench for **MSIS∞ / SIS∞** security estimation, multi-vector (`L > 1`) combining attacks, and empirical assumption auditing.

## Ways to Contribute

- **Add a scheme or parameter set:** Submit a `.toml` specification (e.g., FIPS 204 variants, Raccoon, HAETAE, threshold signatures, or lattice ZK/folding schemes) with exact `(d, k, l, q, s_z, s_r)` bounds and source references.
- **Add an attack or cost model:** Implement the `CostEstimator` trait in [`crates/msis-estimate`](crates/msis-estimate/README.md) (for example: active spherical LSH, ring-rotation / `Aut(R)` orbit expansion, generalized Wagner / higher-arity combiners, CN11 or probabilistic BKZ simulators, or alternative gate-count / quantum cost metrics).
- **Improve solvers & empirical audits:** Extend [`crates/msis-lattice`](crates/msis-lattice/README.md) with faster combiners, LSH indexing, new solver baselines, or additional geometric diagnostics.
- **Bridge external lattice toolchains:** Add or extend adapters in [`adapters/`](adapters/README.md) for `G6K`, `fpylll`, `flatter`, or `lattice-estimator` cross-validation.
- **Audit and reproduce:** Run scaled experiments at larger block sizes β, report estimator discrepancies, or tighten documentation and tests.

## Architecture & Layering Rules

`msis-bench` uses a strict 4-crate acyclic workspace:

```text
msis-model  <--  msis-estimate  <--  msis-lattice  <--  msis-cli
```

- **`msis-model`:** Pure domain types, exact `Modulus` arithmetic, row-major `Matrix<T>`, typed coordinate spaces (`FullVec`, `Zone2Vec`, `Zone1Residue`, `VerifiedSolution`), TOML specs, and FPLLL/JSON I/O. No lattice-reduction or estimation logic.
- **`msis-estimate`:** Analytical and numerical estimators (`qbarrier`, `geometry`, `baselines`, `split_sieve`). Depends only on `msis-model` and `rayon`.
- **`msis-lattice`:** Concrete lattice reduction (`GsoState`, LLL, BKZ-β), GaussSieve, Split-Sieve and baseline solvers, and the reusable `audit` engine.
- **`msis-cli`:** Thin `clap` interface. Keep mathematical and algorithmic logic in the library crates, not in `msis-cli`.

## Scientific & Reproducibility Standards

1. **Deterministic execution:** Use `ChaCha20Rng` seeded from explicit instance/trial seeds and deterministic collections (`BTreeMap` rather than `HashMap`) wherever iteration order can affect solver outputs or tie-breaking.
2. **Exact witness verification:** Every concrete solver output must be validated through `VerifiedSolution::verify(...)` using exact 128-bit modular arithmetic (`H x ≡ 0 mod q`, `x != 0`, and exact symmetric/asymmetric ℓ∞ bounds).
3. **Explicit modeling assumptions:** Never mix or hide modeling conventions. Keep `SieveSlack` (`1.0` nominal vs. `√(4/3)` physical), `RamBudget` (`Strict` vs. `Expanded`), and `D4fModel` (`None` / `Standard` / `Conservative`) explicit in both APIs and tables.
4. **Regression stability:** Published reference numbers (e.g., FIPS 204 `q`-barrier diagnostics `β_q = 412 / 734 / 1071` and Split-Sieve frontier tables) are guarded by unit tests in `msis-estimate`. Any PR that changes those outputs must document the exact mathematical reason and update the regression tests accordingly.

## Development Workflow

Requires Rust **1.87+**. Before opening a pull request, run the exact CI suite:

```bash
cargo fmt --all -- --check
cargo clippy --workspace --all-targets -- -D warnings
cargo test --workspace
```

And verify the CLI smoke path:

```bash
cargo run --release -p msis-cli -- list --preset fips204
cargo run --release -p msis-cli -- qbarrier --preset fips204
cargo run --release -p msis-cli -- estimate --preset fips204 --filter mldsa-87-suf --d4f none --slack 1.0
```

If you touch Python files under `adapters/`, check syntax and dry-run verification:

```bash
python3 -m py_compile adapters/run_fpylll.py
```

## Documentation Style

- Keep the per-crate `README.md` files in sync when adding public types, traits, presets, or CLI flags.
- In Markdown files (`.md`), write math using **Unicode symbols and inline code** (e.g., `MSIS∞`, `√(4/3)`, `β_q`, `Λ₂`, `k_1`) rather than inline `$...$` LaTeX, which renders inconsistently across GitHub GFM tables, bold text, crates.io, and terminal viewers.

## Licensing

All contributions are dual-licensed under **MIT OR Apache-2.0** (see [`LICENSE`](LICENSE)).
