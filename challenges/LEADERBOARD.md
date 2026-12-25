# MSIS∞ Challenge Hall of Fame

Every entry below is **independently verified in exact 128-bit arithmetic** (`H x ≡ 0 mod q`, `x != 0`, `||x||_∞ <= s`) against the canonical fixed-seed instances in [`ladder.toml`](ladder.toml), and must include a public `code_url` or `repro_command`.

**Progress:** 4/9 rungs solved (4 verified submissions)

> **Verify locally:** `cargo run --release -p msis-cli -- challenge verify --ladder challenges/ladder.toml --submissions challenges/submissions/ --check-leaderboard challenges/LEADERBOARD.md`

## Track A: Compact-Modulus `q`-Barrier Ladder (`q = 257`, `s = 56 ≈ q/4.6`)

| Challenge | `n` | `m` | `s` | `ρ₂` | `ρ₄` | Status | Best `||x||_∞` | `β` | Ring Struct? | Holder | Solver / Repro | Date |
| :--- | ---: | ---: | ---: | ---: | ---: | :---: | ---: | ---: | :---: | :--- | :--- | :--- |
| `msis-q257-01` | 80 | 144 | 56 | 1.51 | 0.50 | **SOLVED** | 56 | 10 | no | msis-bench (baseline) | [`passive-split-sieve`](https://github.com/Praz314159/msis-bench/blob/main/crates/msis-lattice/src/solver/passive_split_sieve.rs) | 2026-12-15 |
| `msis-q257-02` | 96 | 176 | 56 | 1.67 | 0.53 | **SOLVED** | 47 | 22 | no | msis-bench (spherical-split-sieve) | [`spherical-split-sieve`](https://github.com/Praz314159/msis-bench/blob/main/crates/msis-lattice/src/solver/spherical_split_sieve.rs) | 2026-12-23 |
| `msis-q257-03` | 128 | 240 | 56 | 1.95 | 0.57 | **SOLVED** | 55 | 42 | no | msis-bench (spherical-split-sieve) | [`spherical-split-sieve`](https://github.com/Praz314159/msis-bench/blob/main/crates/msis-lattice/src/solver/spherical_split_sieve.rs) | 2026-12-24 |
| `msis-q257-04` | 160 | 304 | 56 | 2.19 | 0.61 | OPEN | — | — | — | — | — | — |
| `msis-q257-05` | 192 | 352 | 56 | 2.36 | 0.63 | OPEN | — | — | — | — | — | — |

## Track B: Scaled FIPS 204 Modulus Ladder (`q = 8,380,417`, `s = 1,048,576 ≈ q/8`)

| Challenge | `n` | `m` | `s` | `ρ₂` | `ρ₄` | Status | Best `||x||_∞` | `β` | Ring Struct? | Holder | Solver / Repro | Date |
| :--- | ---: | ---: | ---: | ---: | ---: | :---: | ---: | ---: | :---: | :--- | :--- | :--- |
| `msis-mldsa-q-01` | 256 | 480 | 1048576 | 1.58 | 0.39 | **SOLVED** | 963419 | 20 | no | msis-bench (flatter-bkz) | [`bkz-l2`](https://github.com/Praz314159/msis-bench/blob/main/crates/msis-lattice/src/flatter.rs) | 2026-12-24 |
| `msis-mldsa-q-02` | 384 | 704 | 1048576 | 1.92 | 0.43 | OPEN | — | — | — | — | — | — |
| `msis-mldsa-q-03` | 512 | 960 | 1048576 | 2.24 | 0.47 | OPEN | — | — | — | — | — | — |
| `msis-mldsa-q-04` | 768 | 1408 | 1048576 | 2.71 | 0.51 | OPEN | — | — | — | — | — | — |

## Verified Submissions Archive

| File | Challenge | `||x||_∞` / `s` | `||x||_2` | `β` | Ring? | Author | Solver | SHA-256 (prefix) | Date |
| :--- | :--- | ---: | ---: | ---: | :---: | :--- | :--- | :--- | :--- |
| [`msis-q257-02_spherical-split-sieve.json`](submissions/msis-q257-02_spherical-split-sieve.json) | `msis-q257-02` | 47 / 56 | 269.58 | 22 | no | msis-bench (spherical-split-sieve) | `spherical-split-sieve` | `575e3a01c4d38edd` | 2026-12-23 |
| [`msis-q257-03_spherical-split-sieve.json`](submissions/msis-q257-03_spherical-split-sieve.json) | `msis-q257-03` | 55 / 56 | 368.22 | 42 | no | msis-bench (spherical-split-sieve) | `spherical-split-sieve` | `b4333481ce60cd1d` | 2026-12-24 |
| [`msis-q257-01_msis-bench-baseline.json`](submissions/msis-q257-01_msis-bench-baseline.json) | `msis-q257-01` | 56 / 56 | 269.13 | 10 | no | msis-bench (baseline) | `passive-split-sieve` | `f0b7f51a216df584` | 2026-12-15 |
| [`msis-mldsa-q-01_flatter-bkz.json`](submissions/msis-mldsa-q-01_flatter-bkz.json) | `msis-mldsa-q-01` | 963419 / 1048576 | 7496199.21 | 20 | no | msis-bench (flatter-bkz) | `bkz-l2` | `b18c9e9e6f1d50e5` | 2026-12-24 |

