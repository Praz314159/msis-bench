# `msis-cli` (`msis-bench`)

Thin command-line interface wrapping `msis-model`, `msis-estimate`, and `msis-lattice`.

## Subcommands

| Command | Purpose |
| :--- | :--- |
| `msis-bench list` | List built-in TOML presets or targets in a `--spec <file-or-dir>` (e.g. `schemes/`). |
| `msis-bench qbarrier` | Print `q`-barrier diagnostics (`ρ₂`, `ρ₄`, `β_q`, `β_sph`, `log2(#sol)`) for any preset or `--spec <file-or-dir>`. |
| `msis-bench estimate` | Run detailed Core-SVP / concrete-gate operating-point estimators (`--d4f none\|cons\|std`, `--slack 1.0\|physical`, `--metric classical\|quantum\|quantum-cl21\|matzov22`, `--asymmetric`, `--out <json>`). |
| `msis-bench compare` | Compare all registered models in `EstimatorRegistry` side-by-side (`--models ...`, `--metric ...`, `--format table\|markdown\|json`) across any preset, `.toml` file, or `schemes/` directory. |
| `msis-bench audit zshape` | Empirical vs. GSA Z-shape calibration on an in-process BKZ basis or imported `--fplll <path>`. |
| `msis-bench audit subspace` | Measure `V_β` GaussSieve `d_eff`, cap hits, multi-level norm growth, and leverage-score Royen penalty (supports `--fplll <path>` directly). |
| `msis-bench audit pool` | Audit angular concentration `d_eff`, cap hits, multi-level norm growth, and optional leverage scores directly on an imported external sieve pool (`ExternalSievePool` JSON or `.fplll`). |
| `msis-bench audit e2e` | Multi-seed end-to-end comparison of Single-Vector BKZ+GaussSieve, Unpruned Split-Sieve, and Passive Split-Sieve (Algorithm 2). |
| `msis-bench export` | Export full `Λ_q^⊥(H)` or peeled Zone-2 `Λ₂` (`--peel-k1 <K1>`) in `fplll` or `json` format. |
| `msis-bench sweep` | Run multi-seed solver sweeps (`bkz-l2`, `bkz-sieve`, `irls-bkz`, `passive-split-sieve`, `spherical-split-sieve`, `coprime-code`, `coprime-code-split`) and emit verifiable JSON certificates. |
| `msis-bench solve-pool` | Run Rust Algorithm 2 Passive Split-Sieve directly on an imported `G6K`/`fpylll`/`flatter` Zone-2 sieve pool and emit a verifiable JSON certificate. |
| `msis-bench verify` | Independently regenerate instances and verify every solution in a JSON certificate file in exact `i128`. |
| `msis-bench standings` | Generate or check `STANDINGS.md` and `site/data/standings.json` across `schemes/` (supports incremental `--merge-from <json>` and `--recompute-models <csv>`). |
| `msis-bench challenge verify` | Verify every JSON submission in `challenges/submissions/` against canonical `challenges/ladder.toml` in exact `i128`, and generate/check `challenges/LEADERBOARD.md` + `site/data/challenges.json`. |

## Examples

```bash
# Compare all registered models on a custom scheme or schemes/ catalog (Markdown output)
cargo run --release -p msis-cli -- compare --spec schemes/fips204.toml --format markdown
cargo run --release -p msis-cli -- estimate --spec examples/custom_scheme.toml --d4f none --slack 1.0

# Export a peeled Zone-2 sublattice for G6K / flatter, then audit the reduced output
cargo run --release -p msis-cli -- export --id qbar-mod-d16-k5-l4-q257 --peel-k1 10 --format fplll --out z2.fplll
cargo run --release -p msis-cli -- audit subspace --fplll z2_reduced.fplll --beta-sub 32

# Run a solver sweep and independently verify the emitted certificates
cargo run --release -p msis-cli -- sweep --preset qbarrier-hard --filter qbar-mod-d8-k6-l5-q61 \
  --solvers bkz-l2,passive-split-sieve --beta 10 --out /tmp/certs.json
cargo run --release -p msis-cli -- verify /tmp/certs.json
```
