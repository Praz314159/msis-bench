# External Toolchain Adapters (`fpylll`, `G6K`, `flatter`, `lattice-estimator`)

While `crates/msis-lattice` provides a portable, zero-C-dependency pure-Rust engine up to moderate blocksizes (`β <= 24`), researchers running high-blocksize cryptanalysis (`β = 40..90+`) rely on **`G6K`**, **`fpylll`**, **`flatter`**, and **`lattice-estimator`**.

`msis-bench` bridges those tools cleanly without adding C/Sage dependencies to the Rust workspace:

1. **Direct FPLLL basis exchange → Rust empirical audit:**
   ```bash
   cargo run --release -p msis-cli -- export --id qbar-mod-d16-k5-l4-q257 --peel-k1 10 --format fplll --out z2.fplll
   # Reduce z2.fplll with G6K / flatter -> z2_reduced.fplll
   cargo run --release -p msis-cli -- audit subspace --fplll z2_reduced.fplll --beta-sub 32
   ```

2. **`G6K` / `fpylll` / `flatter` sieve-pool bridge (`adapters/run_fpylll.py`):**
   - Exports any built-in `--id` or custom `--spec <file.toml>` (with optional Zone-1 peeling `--row-split-k1`).
   - Dumps the real external sieve pool + reduced basis as an `ExternalSievePool` JSON (`--dump-pool`).
   - Hands the pool directly back to Rust's multi-level Passive Split-Sieve combiner (`--rust-split-sieve` → `msis-bench solve-pool`), empirical angular/leverage auditor (`--audit-pool` → `msis-bench audit pool`), and exact 128-bit verifier (`--verify` → `msis-bench verify`).

3. **`lattice-estimator` baseline cross-validation (`adapters/cross_check_le.py`):**
   - Verifies `msis-bench`'s `le-zgsa` and `dilithium-rand` baselines against published FIPS 204 / Dilithium Appendix C.3 anchors (`--mode anchors`, runs in CI with zero Sage dependency) or against a live local clone of `malb/lattice-estimator` (`--mode live --estimator-path /path/to/lattice-estimator`).

## Examples

### 1. Dependency-free full pool roundtrip (Python → `ExternalSievePool` → Rust `audit pool` + `solve-pool` + `verify`)
```bash
cargo build --release
python3 adapters/run_fpylll.py \
  --id qbar-mod-d8-k6-l5-q61 \
  --backend dry-run \
  --row-split-k1 6 \
  --dump-pool /tmp/dry_pool.json \
  --audit-pool \
  --rust-split-sieve \
  --out /tmp/dry_run_cert.json \
  --verify
```

### 2. High-blocksize `G6K` sieve pool → Rust Algorithm 2 Split-Sieve + angular/leverage audit
```bash
python3 adapters/run_fpylll.py \
  --id qbar-mod-d16-k6-l5-q257 \
  --backend g6k \
  --beta 54 \
  --row-split-k1 20 \
  --threads 8 \
  --dump-pool results/g6k_b54_pool.json \
  --audit-pool \
  --rust-split-sieve \
  --out results/g6k_b54_cert.json \
  --verify
```

Or ingest an existing `.fplll` or JSON sieve pool directly in Rust:
```bash
msis-bench audit pool --pool results/g6k_b54_pool.json --levels 3
msis-bench solve-pool --pool results/g6k_b54_pool.json --out results/g6k_b54_cert.json
msis-bench verify results/g6k_b54_cert.json
```

### 3. Cross-check `msis-bench` baselines against `lattice-estimator`
```bash
# Offline anchor check (zero external dependencies; runs in CI)
python3 adapters/cross_check_le.py --mode anchors --slack 1.0
python3 adapters/cross_check_le.py --mode anchors --slack physical

# Live cross-check against a local clone of malb/lattice-estimator (requires SageMath)
python3 adapters/cross_check_le.py --mode live --estimator-path ~/src/lattice-estimator
```
