# Open MSIS∞ Scaled Challenge Ladder

This directory hosts a reproducible, CI-verified ladder of **scaled MSIS∞ cryptanalysis challenges** in the authentic `q`-barrier regime (`ρ₂ > 1.5`, `ρ₄ < 0.7`, `β_q >= 14`).

- **Canonical challenge definitions:** [`ladder.toml`](ladder.toml) (fixed deterministic ChaCha20 seeds; do not alter existing rungs)
- **Live verified scoreboard:** [`LEADERBOARD.md`](LEADERBOARD.md)
- **Verified submissions:** [`submissions/`](submissions/)

## Why Scaled Challenges?

Full-size FIPS 204 ML-DSA targets (`STANDINGS.md`) cost `~2^165–2^250` operations and are compared via analytical `CostEstimator` models in `crates/msis-estimate`. Scaled challenges provide the **100% objective, machine-verified proving ground**: any human researcher or AI agent can implement a new solver, combiner, active LSH, G6K pipeline, or ring-rotation attack and prove it actually beats baselines on exact fixed-seed instances.

## Tracks

1. **Track A (`challenge-q257`):** Compact-modulus negacyclic `q`-barrier ladder (`d = 16`, `q = 257`, `s = 56 ≈ q/4.6`), scaling from a laptop starter rung (`msis-q257-01`, `β_q = 14`) up to cluster/GPU territory (`msis-q257-05`, `β_q = 159`).
2. **Track B (`challenge-mldsa-q`):** Scaled FIPS 204 modulus ladder preserving the exact 23-bit ML-DSA modulus `q = 8,380,417` and SUF bound `s = 1,048,576 ≈ q/8`, scaling from `d = 32` (`β_q = 20`) up to half-scale ML-DSA-65 (`d = 128`, `β_q = 272`).

## Rules & How to Submit a PR

1. **Export a challenge** (full `Λ_q^⊥(H)` or peeled Zone-2 `Λ₂`) in FPLLL or JSON format:
   ```bash
   cargo run --release -p msis-cli -- export --spec challenges/ladder.toml --id msis-q257-02 --format fplll --out msis-q257-02.fplll
   # Or peel k1 Zone-1 rows for G6K / Split-Sieve:
   cargo run --release -p msis-cli -- export --spec challenges/ladder.toml --id msis-q257-02 --peel-k1 16 --format fplll --out msis-q257-02_z2.fplll
   ```

2. **Solve it** using any solver (`msis-bench`, `G6K`, `fpylll`, `flatter`, GPU sieving, custom Rust/C++ combiner, or an AI-agent harness) to find a non-trivial integer vector `x ∈ ℤ^m` satisfying:
   - `H x ≡ 0 (mod q)` (exact)
   - `x != 0 (mod q)`
   - `||x||_∞ <= s` (full solution required)

3. **Add one JSON file** under `challenges/submissions/<challenge_id>_<handle>.json` (do **not** embed `spec`; verification always regenerates the instance strictly from `challenges/ladder.toml`):
   ```json
   {
     "challenge_id": "msis-q257-02",
     "author": "Your Name / Handle",
     "date": "2026-12-15",
     "solver": "g6k-b48 + passive-split-sieve",
     "uses_ring_structure": false,
     "code_url": "https://github.com/your/repo",
     "repro_command": "python3 adapters/run_fpylll.py --spec challenges/ladder.toml --id msis-q257-02 ...",
     "blocksize_used": 48,
     "wall_seconds": 120.5,
     "hardware": "16-core CPU",
     "notes": "k1=16 peeled Zone-2 G6K sieve pool + Rust Algorithm 2 combiner",
     "vector": [ ... ]
   }
   ```
   **Open-science requirement:** Every submission must include at least one of `code_url` or `repro_command` so records are backed by inspectable code or an exact reproduction command.

4. **Verify locally and update `LEADERBOARD.md`:**
   ```bash
   cargo run --release -p msis-cli -- challenge verify \
     --ladder challenges/ladder.toml \
     --submissions challenges/submissions/ \
     --write-leaderboard challenges/LEADERBOARD.md \
     --write-json site/data/challenges.json
   ```

5. **Open a PR.** GitHub Actions runs `msis-bench challenge verify --check-leaderboard` in exact 128-bit arithmetic automatically. For already-solved rungs, a new submission takes the leaderboard record if it achieves a strictly smaller `||x||_∞` (or equal `||x||_∞` at strictly smaller `blocksize_used`).
