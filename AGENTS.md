# AGENTS.md

Operational guide for AI coding agents working in `msis-bench`.

## Repository Overview

`msis-bench` is a standalone, pure-Rust workspace for **MSIS∞ / SIS∞** security estimation, empirical assumption auditing, and concrete lattice solver benchmarking. It is designed around the underlying lattice assumptions (arbitrary ring dimension `d >= 1`, modulus `q`, symmetric or asymmetric bounds `(s_z, s_r)`), with FIPS 204 ML-DSA and threshold ML-DSA shipped as TOML presets alongside user-supplied specs and external `.fplll` basis exchange.

- Keep changes tightly scoped to this workspace. Do not add unrelated paper/notes artifacts or temporary scratch files to git.

## Workspace Layout & Dependency Boundaries

Strict acyclic crate graph (never invert or add cyclic dependencies):

| Crate | Path | Allowed Internal Deps | Responsibility |
| :--- | :--- | :--- | :--- |
| `msis-model` | `crates/msis-model` | *(none)* | `Modulus`, row-major `Matrix<T>`, typed coordinate spaces (`FullVec`, `Zone2Vec`, `Zone1Residue`, `VerifiedSolution`), TOML specs & embedded presets, FPLLL/JSON I/O |
| `msis-estimate` | `crates/msis-estimate` | `msis-model` | `q`-barrier geometry (`geometry.rs`, `qbarrier.rs`), `CostEstimator` trait, `LatticeEstimatorModel`, `DilithiumRandomizedModel`, `SplitSieveEstimator` |
| `msis-lattice` | `crates/msis-lattice` | `msis-model`, `msis-estimate` | Flat-buffer `GsoState`, LLL, BKZ-β, Klein GaussSieve, `PassiveSplitSieveSolver`, `PlainBkzSolver`, `IrlsBkzSolver`, reusable `audit` engine (`BasisSource`) |
| `msis-cli` | `crates/msis-cli` | all three | Thin `clap` CLI binary (`msis-bench`); no mathematical or algorithmic logic here |

Supporting directories:
- `schemes/`: Community `.toml` MSIS∞ / SIS∞ scheme catalog validated by CI (`--spec schemes/`), feeding `STANDINGS.md` and `site/data/standings.json`.
- `challenges/`: Open scaled MSIS∞ challenge ladder (`ladder.toml`), verified JSON submissions (`submissions/`), and CI-checked `LEADERBOARD.md` + `site/data/challenges.json`.
- `adapters/`: Optional Python bridges (`run_fpylll.py`, `cross_check_le.py`, external FPLLL basis & sieve-pool exchange).
- `examples/`: Reference user TOML specs (`custom_scheme.toml`).
- `scripts/reproduce_paper.sh`: End-to-end paper table & audit reproduction script.

## Non-Negotiable Technical Invariants

1. **Exact verification (`VerifiedSolution`):** Never construct or report an unverified witness. Every concrete solver solution must pass `VerifiedSolution::verify(...)` in exact 128-bit arithmetic (`H x ≡ 0 mod q`, `x != 0`, exact ℓ∞ bounds).
2. **Typed coordinate spaces:** Preserve `FullVec`, `Zone2Vec`, and `Zone1Residue` so Zone-1 and Zone-2 vectors cannot be accidentally mixed. Do not flatten these back into untyped `Vec<i64>`.
3. **Determinism:** Use `ChaCha20Rng` with explicit seeds and deterministic map/set iteration (`BTreeMap`, `BTreeSet`) in solvers, audits, and sweeps. Never introduce `HashMap` iteration order into algorithm outputs.
4. **Finite-β BKZ geometry:** Any routine evaluated across small block sizes (including `zshape_k1_l1` and `qbarrier` sweeps) must use `delta_0(beta)` rather than the asymptotic `delta_bkz(beta)` (which is invalid for `beta < 50`).
5. **Hot-loop performance:** Keep inner loops in `crates/msis-lattice/src/{gso,bkz,sieve}.rs` allocation-free on contiguous flat buffers (`Matrix<T>`, `GsoState`). Do not introduce per-iteration `Vec` allocations in `size_reduce_row` or BKZ enumeration.
6. **Explicit modeling axes:** Keep `SieveSlack` (`Nominal` vs. `Physical`), `RamBudget` (`Strict` vs. `Expanded`), `D4fModel` (`None` / `Standard` / `Conservative`), and `NormBound` (`Symmetric` vs. `Asymmetric`) explicit everywhere. Never silently conflate nominal and physical slack or zero-D4f and D4f estimates.
7. **Paper regression anchors:** Unit tests in `msis-estimate` guard published reference outputs (including `β_q = 412 / 734 / 1071` for FIPS 204 ML-DSA-44/65/87 and Split-Sieve frontiers). Treat any drift in these numbers as a bug unless explicitly authorized.

## Verification Checklist (Run Before Completing Work)

Rust toolchain requirement: **1.87+** (uses `usize::is_multiple_of` etc.).

```bash
cargo fmt --all -- --check
cargo clippy --workspace --all-targets -- -D warnings
cargo test --workspace
```

When changing CLI commands, presets, or estimators, also run:

```bash
cargo run --release -p msis-cli -- list --preset fips204
cargo run --release -p msis-cli -- qbarrier --preset fips204
cargo run --release -p msis-cli -- estimate --preset fips204 --filter mldsa-87-suf --d4f none --slack 1.0
```

When editing `adapters/*.py`, run `python3 -m py_compile` on modified scripts.

## Documentation & Git Hygiene

- **Markdown rendering:** Never use inline `$...$` LaTeX in `.md` files (GitHub GFM breaks on `$...$` inside bold text, hyphenated tokens like `$q$-barrier`, and table cells with underscores). Use Unicode + inline code (`MSIS∞`, `√(4/3)`, `β_q`, `Λ₂`, `ρ₂`).
- **Keep crate READMEs current:** If you add or rename public structs, traits, presets, or CLI subcommands, update the relevant crate `README.md` and root `README.md`.
- **Git hygiene:** Do not commit `Cargo.lock` (gitignored), `target/`, or ad-hoc experiment dumps. Keep commits atomic and scoped to a single logical change.
