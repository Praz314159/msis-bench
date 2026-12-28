# Canonical MSIS∞ Security Standings

Auto-generated directly from runnable `CostEstimator` implementations in [`crates/msis-estimate`](crates/msis-estimate/README.md) across every scheme in [`schemes/`](schemes/README.md).

> **Regenerate locally:** `cargo run --release -p msis-cli -- standings --spec schemes/ --write-md STANDINGS.md --write-json site/data/standings.json`

> **How to advance the standings:** Implement a new `CostEstimator` in `crates/msis-estimate`, register it in `EstimatorRegistry`, back any new heuristic with an empirical audit (`msis-bench audit`) or scaled challenge record (`challenges/`), and open a PR.

## `q`-Barrier Diagnostics Across Registered Schemes

| Target | Suite | `n` | `m` | `q` | `s_unif` | `ρ₂` | `ρ₄` | `β_q` | `q`-Barrier Regime |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| `dilithium-r2-ii-suf` | `dilithium-r2` | 1024 | 1792 | 8380417 | 1047553 | 3.06 | 0.54 | 424 | yes |
| `dilithium-r2-iii-euf` | `dilithium-r2` | 1280 | 2560 | 8380417 | 1015297 | 3.54 | 0.58 | 565 | yes |
| `dilithium-r2-iii-suf` | `dilithium-r2` | 1280 | 2304 | 8380417 | 1047553 | 3.46 | 0.58 | 575 | yes |
| `dilithium-r2-iv-euf` | `dilithium-r2` | 1536 | 3072 | 8380417 | 1015297 | 3.88 | 0.60 | 726 | yes |
| `dilithium-r2-iv-suf` | `dilithium-r2` | 1536 | 2816 | 8380417 | 1047553 | 3.83 | 0.61 | 734 | yes |
| `mldsa-44-euf` | `fips204` | 1024 | 2304 | 8380417 | 350209 | 1.16 | 0.19 | 412 | yes |
| `mldsa-44-suf` | `fips204` | 1024 | 2048 | 8380417 | 380929 | 1.19 | 0.20 | 412 | yes |
| `mldsa-65-euf` | `fips204` | 1536 | 3072 | 8380417 | 724481 | 2.77 | 0.43 | 726 | yes |
| `mldsa-65-euf-ai` | `fips204` | 1536 | 2816 | 8380417 | 724481 | 2.65 | 0.42 | 734 | yes |
| `mldsa-65-suf` | `fips204` | 1536 | 2816 | 8380417 | 1048576 | 3.83 | 0.61 | 734 | yes |
| `mldsa-87-euf` | `fips204` | 2048 | 4096 | 8380417 | 769537 | 3.39 | 0.49 | 1065 | yes |
| `mldsa-87-euf-ai` | `fips204` | 2048 | 3840 | 8380417 | 769537 | 3.29 | 0.48 | 1071 | yes |
| `mldsa-87-suf` | `fips204` | 2048 | 3840 | 8380417 | 1048576 | 4.48 | 0.66 | 1071 | yes |
| `thresh-mldsa-65-q6` | `threshold-mldsa` | 1536 | 2816 | 8380417 | 1396736 | 5.11 | 0.81 | 734 | yes |
| `thresh-mldsa-65-q4` | `threshold-mldsa` | 1536 | 2816 | 8380417 | 2095104 | 7.66 | 1.22 | 734 | yes |
| `thresh-mldsa-87-q6` | `threshold-mldsa` | 2048 | 3840 | 8380417 | 1396736 | 5.96 | 0.88 | 1071 | yes |
| `thresh-mldsa-87-q4` | `threshold-mldsa` | 2048 | 3840 | 8380417 | 2095104 | 8.94 | 1.32 | 1071 | yes |

## Classical Core-SVP (Zero-D4f, Nominal Slack 1.0)

| Target | Suite | LE (ZGSA) | Rand. Basis | Coprime-Code L=1 | Split Strict (Pass) | Split Strict (BDGL) | Split Exp. | Spherical Strict | Spherical Exp. | Code Split Strict | Code Split Exp. | Best Δ vs Rand |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `dilithium-r2-ii-suf` | `dilithium-r2` | 116.1 | 104.1 | 104.7 | 105.3 | 105.3 | 104.5 | 105.0 | 104.2 | 103.5 | 103.3 | -0.9 |
| `dilithium-r2-iii-euf` | `dilithium-r2` | 155.6 | 139.5 | 140.1 | 140.1 | 139.9 | 139.1 | 139.2 | 137.8 | 138.1 | 137.2 | -2.3 |
| `dilithium-r2-iii-suf` | `dilithium-r2` | 157.1 | 139.5 | 140.4 | 140.1 | 139.9 | 138.9 | 139.2 | 137.5 | 137.8 | 136.6 | -2.9 |
| `dilithium-r2-iv-euf` | `dilithium-r2` | 199.5 | 177.0 | 178.1 | 176.4 | 176.1 | 174.8 | 174.9 | 172.8 | 174.0 | 172.6 | -4.4 |
| `dilithium-r2-iv-suf` | `dilithium-r2` | 200.1 | 176.4 | 177.5 | 176.1 | 175.8 | 173.8 | 174.6 | 172.2 | 173.1 | 171.4 | -4.9 |
| `mldsa-44-euf` | `fips204` | 123.1 | 123.7 | 123.7 | 128.1 | 127.5 | 127.8 | 124.5 | 124.5 | 123.1 | 123.1 | -0.6 |
| `mldsa-44-suf` | `fips204` | 122.0 | 122.0 | 122.0 | 126.8 | 126.1 | 126.4 | 123.4 | 123.4 | 122.0 | 122.0 | +0.0 |
| `mldsa-65-euf` | `fips204` | 201.8 | 186.6 | 187.2 | 187.5 | 187.5 | 186.0 | 186.6 | 185.2 | 185.7 | 185.2 | -1.4 |
| `mldsa-65-euf-ai` | `fips204` | 203.3 | 187.3 | 188.1 | 188.4 | 188.4 | 187.0 | 187.8 | 186.1 | 186.6 | 185.7 | -1.6 |
| `mldsa-65-suf` | `fips204` | 200.1 | 176.4 | 177.5 | 176.1 | 175.8 | 173.6 | 174.6 | 172.2 | 173.1 | 171.3 | -5.0 |
| `mldsa-87-euf` | `fips204` | 294.5 | 265.9 | 267.0 | 265.3 | 265.0 | 262.2 | 262.9 | 259.3 | 262.4 | 259.2 | -6.6 |
| `mldsa-87-euf-ai` | `fips204` | 295.4 | 265.9 | 267.0 | 265.9 | 265.6 | 263.0 | 263.5 | 260.1 | 262.4 | 259.8 | -6.1 |
| `mldsa-87-suf` | `fips204` | 291.6 | 253.9 | 255.6 | 250.7 | 250.7 | 247.5 | 247.7 | 243.3 | 246.6 | 243.0 | -10.9 |
| `thresh-mldsa-65-q6` | `threshold-mldsa` | 196.8 | 168.5 | 170.2 | 165.8 | 165.7 | 163.6 | 163.8 | 160.9 | 162.0 | 159.7 | -8.7 |
| `thresh-mldsa-65-q4` | `threshold-mldsa` | 188.1 | 158.5 | 160.9 | 157.8 | 157.8 | 157.8 | 145.9 | 144.4 | 143.6 | 142.4 | -16.1 |
| `thresh-mldsa-87-q6` | `threshold-mldsa` | 286.3 | 243.3 | 246.0 | 237.4 | 237.2 | 234.4 | 231.9 | 226.9 | 230.5 | 226.4 | -16.9 |
| `thresh-mldsa-87-q4` | `threshold-mldsa` | 273.4 | 229.6 | 233.1 | 227.0 | 227.0 | 227.0 | 205.9 | 203.8 | 203.6 | 201.1 | -28.5 |

## Classical Core-SVP (Zero-D4f, Physical Slack √(4/3))

| Target | Suite | LE (ZGSA) | Rand. Basis | Coprime-Code L=1 | Split Strict (Pass) | Split Strict (BDGL) | Split Exp. | Spherical Strict | Spherical Exp. | Code Split Strict | Code Split Exp. | Best Δ vs Rand |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `dilithium-r2-ii-suf` | `dilithium-r2` | 116.1 | 107.0 | 107.3 | 107.7 | 107.4 | 106.7 | 107.1 | 106.6 | 106.2 | 105.9 | -1.2 |
| `dilithium-r2-iii-euf` | `dilithium-r2` | 155.6 | 142.7 | 143.3 | 142.0 | 141.9 | 141.0 | 141.6 | 140.1 | 141.0 | 140.1 | -2.7 |
| `dilithium-r2-iii-suf` | `dilithium-r2` | 157.1 | 143.0 | 143.6 | 142.2 | 142.1 | 140.9 | 141.6 | 140.0 | 141.0 | 139.9 | -3.1 |
| `dilithium-r2-iv-euf` | `dilithium-r2` | 199.5 | 181.0 | 181.9 | 179.3 | 179.3 | 177.7 | 177.9 | 175.6 | 177.5 | 175.6 | -5.4 |
| `dilithium-r2-iv-suf` | `dilithium-r2` | 200.1 | 180.5 | 181.3 | 179.0 | 179.0 | 177.0 | 177.5 | 175.2 | 177.0 | 175.1 | -5.4 |
| `mldsa-44-euf` | `fips204` | 126.1 | 126.9 | 126.9 | 131.3 | 130.4 | 130.7 | 127.7 | 127.7 | 126.1 | 126.1 | -0.9 |
| `mldsa-44-suf` | `fips204` | 125.2 | 125.2 | 125.2 | 130.1 | 129.3 | 129.6 | 126.5 | 126.5 | 125.2 | 125.2 | +0.0 |
| `mldsa-65-euf` | `fips204` | 201.8 | 191.0 | 191.3 | 191.3 | 190.7 | 189.6 | 190.1 | 189.0 | 189.8 | 189.0 | -2.0 |
| `mldsa-65-euf-ai` | `fips204` | 203.3 | 191.9 | 192.5 | 192.7 | 192.2 | 191.1 | 191.3 | 190.4 | 190.7 | 190.1 | -1.7 |
| `mldsa-65-suf` | `fips204` | 200.1 | 180.5 | 181.3 | 178.7 | 178.7 | 176.9 | 177.5 | 175.1 | 177.0 | 175.0 | -5.5 |
| `mldsa-87-euf` | `fips204` | 294.5 | 271.7 | 272.6 | 269.4 | 269.4 | 266.5 | 267.6 | 264.7 | 267.6 | 264.7 | -7.1 |
| `mldsa-87-euf-ai` | `fips204` | 295.4 | 271.7 | 272.9 | 270.0 | 270.0 | 267.3 | 268.2 | 265.4 | 267.6 | 265.2 | -6.6 |
| `mldsa-87-suf` | `fips204` | 291.6 | 259.4 | 260.9 | 254.2 | 254.2 | 250.7 | 251.5 | 247.4 | 251.2 | 247.4 | -12.1 |
| `thresh-mldsa-65-q6` | `threshold-mldsa` | 196.8 | 172.6 | 173.7 | 167.9 | 167.9 | 166.2 | 165.8 | 163.5 | 165.3 | 162.6 | -9.9 |
| `thresh-mldsa-65-q4` | `threshold-mldsa` | 188.1 | 162.0 | 164.1 | 157.8 | 157.8 | 157.8 | 147.7 | 146.1 | 146.2 | 144.9 | -17.2 |
| `thresh-mldsa-87-q6` | `threshold-mldsa` | 286.3 | 248.6 | 250.7 | 239.2 | 238.9 | 235.8 | 234.9 | 230.5 | 234.6 | 230.4 | -18.2 |
| `thresh-mldsa-87-q4` | `threshold-mldsa` | 273.4 | 234.3 | 237.5 | 226.8 | 226.8 | 226.8 | 208.2 | 205.4 | 207.1 | 204.3 | -30.0 |

## Classical Core-SVP (Conservative ZZQ26 D4f, Nominal Slack 1.0)

| Target | Suite | LE (ZGSA) | Rand. Basis | Coprime-Code L=1 | Split Strict (Pass) | Split Strict (BDGL) | Split Exp. | Spherical Strict | Spherical Exp. | Code Split Strict | Code Split Exp. | Best Δ vs Rand |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `dilithium-r2-ii-suf` | `dilithium-r2` | 116.1 | 104.1 | 99.4 | 101.5 | 101.4 | 100.4 | 101.2 | 100.3 | 99.4 | 99.0 | -5.1 |
| `dilithium-r2-iii-euf` | `dilithium-r2` | 155.6 | 139.5 | 133.7 | 134.8 | 134.8 | 133.7 | 134.2 | 132.5 | 132.7 | 131.7 | -7.8 |
| `dilithium-r2-iii-suf` | `dilithium-r2` | 157.1 | 139.5 | 134.0 | 135.1 | 135.1 | 133.7 | 134.5 | 132.5 | 132.7 | 131.5 | -8.0 |
| `dilithium-r2-iv-euf` | `dilithium-r2` | 199.5 | 177.0 | 170.2 | 170.5 | 170.2 | 168.9 | 169.3 | 167.0 | 168.1 | 166.4 | -10.6 |
| `dilithium-r2-iv-suf` | `dilithium-r2` | 200.1 | 176.4 | 169.9 | 170.2 | 169.9 | 168.4 | 168.9 | 166.6 | 167.4 | 165.5 | -10.9 |
| `mldsa-44-euf` | `fips204` | 123.1 | 123.7 | 117.9 | 123.2 | 122.8 | 122.5 | 118.8 | 118.8 | 117.0 | 117.0 | -6.7 |
| `mldsa-44-suf` | `fips204` | 122.0 | 122.0 | 116.1 | 122.2 | 121.6 | 121.3 | 117.9 | 117.9 | 116.1 | 116.1 | -5.8 |
| `mldsa-65-euf` | `fips204` | 201.8 | 186.6 | 179.3 | 181.1 | 180.7 | 179.4 | 180.1 | 178.6 | 178.9 | 178.4 | -8.2 |
| `mldsa-65-euf-ai` | `fips204` | 203.3 | 187.3 | 180.2 | 182.4 | 181.9 | 180.7 | 181.3 | 180.0 | 179.8 | 179.2 | -8.1 |
| `mldsa-65-suf` | `fips204` | 200.1 | 176.4 | 169.9 | 170.2 | 169.9 | 168.4 | 168.9 | 166.6 | 167.4 | 165.4 | -11.0 |
| `mldsa-87-euf` | `fips204` | 294.5 | 265.9 | 256.8 | 256.9 | 256.9 | 253.7 | 254.9 | 251.6 | 254.2 | 251.6 | -14.3 |
| `mldsa-87-euf-ai` | `fips204` | 295.4 | 265.9 | 257.1 | 257.3 | 257.3 | 254.2 | 255.4 | 252.3 | 254.4 | 252.1 | -13.8 |
| `mldsa-87-suf` | `fips204` | 291.6 | 253.9 | 245.7 | 243.2 | 243.2 | 239.3 | 240.7 | 236.3 | 239.2 | 235.8 | -18.1 |
| `thresh-mldsa-65-q6` | `threshold-mldsa` | 196.8 | 168.5 | 162.9 | 160.2 | 160.0 | 157.8 | 158.5 | 155.7 | 156.7 | 154.8 | -13.7 |
| `thresh-mldsa-65-q4` | `threshold-mldsa` | 188.1 | 158.5 | 153.6 | 151.0 | 151.0 | 151.0 | 141.5 | 139.8 | 139.3 | 137.9 | -20.7 |
| `thresh-mldsa-87-q6` | `threshold-mldsa` | 286.3 | 243.3 | 236.0 | 229.6 | 229.6 | 225.8 | 225.3 | 220.5 | 223.8 | 220.0 | -23.3 |
| `thresh-mldsa-87-q4` | `threshold-mldsa` | 273.4 | 229.6 | 223.5 | 218.1 | 218.1 | 218.1 | 200.6 | 197.4 | 198.4 | 195.5 | -34.1 |

## Classical Core-SVP (Standard Ducas18 D4f, Nominal Slack 1.0)

| Target | Suite | LE (ZGSA) | Rand. Basis | Coprime-Code L=1 | Split Strict (Pass) | Split Strict (BDGL) | Split Exp. | Spherical Strict | Spherical Exp. | Code Split Strict | Code Split Exp. | Best Δ vs Rand |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `dilithium-r2-ii-suf` | `dilithium-r2` | 116.1 | 104.1 | 97.1 | 99.3 | 99.0 | 98.2 | 98.9 | 97.8 | 97.1 | 97.0 | -7.1 |
| `dilithium-r2-iii-euf` | `dilithium-r2` | 155.6 | 139.5 | 130.7 | 132.1 | 132.1 | 130.8 | 131.6 | 129.9 | 129.9 | 129.0 | -10.5 |
| `dilithium-r2-iii-suf` | `dilithium-r2` | 157.1 | 139.5 | 131.0 | 132.4 | 132.4 | 131.0 | 131.9 | 130.1 | 129.9 | 128.9 | -10.6 |
| `dilithium-r2-iv-euf` | `dilithium-r2` | 199.5 | 177.0 | 166.7 | 167.5 | 167.4 | 165.8 | 166.1 | 164.0 | 165.0 | 163.2 | -13.8 |
| `dilithium-r2-iv-suf` | `dilithium-r2` | 200.1 | 176.4 | 166.4 | 167.2 | 167.0 | 165.4 | 165.9 | 163.5 | 164.3 | 162.5 | -13.9 |
| `mldsa-44-euf` | `fips204` | 123.1 | 123.7 | 114.9 | 120.8 | 120.0 | 119.9 | 116.2 | 116.2 | 114.7 | 114.7 | -9.1 |
| `mldsa-44-suf` | `fips204` | 122.0 | 122.0 | 113.5 | 119.6 | 119.0 | 118.7 | 115.3 | 115.3 | 113.5 | 113.5 | -8.5 |
| `mldsa-65-euf` | `fips204` | 201.8 | 186.6 | 175.5 | 178.0 | 177.5 | 176.0 | 176.9 | 175.5 | 175.4 | 175.0 | -11.6 |
| `mldsa-65-euf-ai` | `fips204` | 203.3 | 187.3 | 176.7 | 179.5 | 178.7 | 177.3 | 178.1 | 176.8 | 176.4 | 175.9 | -11.5 |
| `mldsa-65-suf` | `fips204` | 200.1 | 176.4 | 166.4 | 167.2 | 166.9 | 165.3 | 165.8 | 163.5 | 164.3 | 162.3 | -14.0 |
| `mldsa-87-euf` | `fips204` | 294.5 | 265.9 | 252.4 | 252.6 | 252.6 | 249.5 | 250.9 | 247.8 | 250.0 | 247.8 | -18.0 |
| `mldsa-87-euf-ai` | `fips204` | 295.4 | 265.9 | 252.4 | 253.2 | 253.2 | 250.1 | 251.8 | 248.3 | 250.2 | 248.0 | -17.8 |
| `mldsa-87-suf` | `fips204` | 291.6 | 253.9 | 241.3 | 238.9 | 238.9 | 235.2 | 236.7 | 233.0 | 235.2 | 232.3 | -21.6 |
| `thresh-mldsa-65-q6` | `threshold-mldsa` | 196.8 | 168.5 | 159.4 | 157.3 | 157.2 | 155.2 | 155.8 | 153.1 | 154.0 | 151.9 | -16.6 |
| `thresh-mldsa-65-q4` | `threshold-mldsa` | 188.1 | 158.5 | 150.0 | 147.7 | 147.7 | 147.7 | 139.4 | 137.6 | 137.0 | 135.5 | -23.0 |
| `thresh-mldsa-87-q6` | `threshold-mldsa` | 286.3 | 243.3 | 231.6 | 225.5 | 225.5 | 222.2 | 222.1 | 217.6 | 220.3 | 216.9 | -26.5 |
| `thresh-mldsa-87-q4` | `threshold-mldsa` | 273.4 | 229.6 | 219.1 | 214.3 | 214.2 | 214.2 | 198.1 | 194.7 | 195.2 | 192.8 | -36.8 |

## Quantum Core-SVP 0.265 β (Zero-D4f, Nominal Slack 1.0)

> **Quantum model:** Laarhoven (2015) `0.265 β` Grover-accelerated sieving in the qRAM model (2^(0.2075β) base qRAM), applied uniformly across all 10 estimators: Grover over rerandomization seeds for single-vector baselines, Laarhoven/BBHT multi-solution Grover LSH on intermediate Split-Sieve merge levels, and direct 1-solution Grover search over `L_(t-1) × L_(t-1)` at the final merge level (zero extra qRAM for Strict-RAM models).

| Target | Suite | LE (ZGSA) | Rand. Basis | Coprime-Code L=1 | Split Strict (Pass) | Split Strict (BDGL) | Split Exp. | Spherical Strict | Spherical Exp. | Code Split Strict | Code Split Exp. | Best Δ vs Rand |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `dilithium-r2-ii-suf` | `dilithium-r2` | 105.2 | 94.3 | 94.9 | 95.4 | 95.4 | 95.2 | 95.2 | 94.9 | 93.8 | 93.8 | -0.6 |
| `dilithium-r2-iii-euf` | `dilithium-r2` | 141.0 | 126.4 | 126.9 | 126.8 | 126.7 | 126.4 | 126.1 | 125.3 | 125.1 | 124.5 | -1.9 |
| `dilithium-r2-iii-suf` | `dilithium-r2` | 142.3 | 126.4 | 127.2 | 126.8 | 126.8 | 126.4 | 126.2 | 125.4 | 124.8 | 124.2 | -2.3 |
| `dilithium-r2-iv-euf` | `dilithium-r2` | 180.7 | 160.3 | 161.4 | 159.5 | 159.5 | 158.8 | 158.5 | 157.8 | 157.7 | 156.7 | -3.6 |
| `dilithium-r2-iv-suf` | `dilithium-r2` | 181.3 | 159.8 | 160.9 | 159.3 | 159.3 | 158.6 | 158.2 | 157.3 | 156.9 | 155.8 | -4.0 |
| `mldsa-44-euf` | `fips204` | 111.6 | 112.1 | 112.1 | 115.6 | 115.5 | 115.8 | 112.7 | 112.7 | 111.6 | 111.6 | -0.5 |
| `mldsa-44-suf` | `fips204` | 110.5 | 110.5 | 110.5 | 114.5 | 114.2 | 114.5 | 111.7 | 111.7 | 110.5 | 110.5 | +0.0 |
| `mldsa-65-euf` | `fips204` | 182.9 | 169.1 | 169.6 | 169.9 | 169.9 | 168.7 | 169.1 | 167.9 | 168.3 | 167.8 | -1.3 |
| `mldsa-65-euf-ai` | `fips204` | 184.1 | 169.7 | 170.4 | 170.7 | 170.7 | 169.7 | 170.1 | 168.9 | 169.1 | 168.4 | -1.3 |
| `mldsa-65-suf` | `fips204` | 181.3 | 159.8 | 160.9 | 159.3 | 159.3 | 158.6 | 158.2 | 157.3 | 156.9 | 155.8 | -4.0 |
| `mldsa-87-euf` | `fips204` | 266.9 | 240.9 | 241.9 | 240.1 | 240.1 | 238.5 | 238.2 | 236.4 | 237.7 | 236.2 | -4.7 |
| `mldsa-87-euf-ai` | `fips204` | 267.7 | 240.9 | 241.9 | 240.6 | 240.6 | 239.2 | 238.8 | 237.2 | 237.7 | 236.1 | -4.8 |
| `mldsa-87-suf` | `fips204` | 264.2 | 230.0 | 231.6 | 227.1 | 227.1 | 225.5 | 224.5 | 222.5 | 223.4 | 221.5 | -8.5 |
| `thresh-mldsa-65-q6` | `threshold-mldsa` | 178.3 | 152.6 | 154.2 | 150.0 | 150.0 | 149.3 | 148.4 | 147.4 | 146.8 | 145.7 | -6.9 |
| `thresh-mldsa-65-q4` | `threshold-mldsa` | 170.4 | 143.6 | 145.8 | 138.7 | 138.5 | 138.5 | 132.3 | 132.3 | 130.2 | 128.9 | -14.7 |
| `thresh-mldsa-87-q6` | `threshold-mldsa` | 259.4 | 220.5 | 222.9 | 214.7 | 214.7 | 213.4 | 210.1 | 208.6 | 208.8 | 206.7 | -13.8 |
| `thresh-mldsa-87-q4` | `threshold-mldsa` | 247.6 | 208.0 | 211.2 | 199.5 | 198.6 | 198.6 | 186.6 | 186.6 | 184.5 | 182.7 | -25.4 |

## Concrete Gates (MATZOV22 RAM Model, Physical Slack √(4/3))

> **Units:** `log2` classical RAM-model logic gates (MATZOV 2022 §5.3 / `RC.MATZOV`: progressive BKZ tours with Ducas18 D4f across all 10 models, single-shot oversized Stage-2 head sieve, and full `+22.4 b` gate-priced Stage-3 merge trees). Compare against NIST classical gate ceilings: **143** (Cat 1 / AES-128), **146** (Cat 2 / SHA-256), **207** (Cat 3 / AES-192), **272** (Cat 5 / AES-256). Note: RAM-model gates exclude physical memory-access penalties (e.g., NIST 2²⁰–2³⁰ gate surcharge for 2¹⁶⁰⁺ RAM).

| Target | Suite | LE (ZGSA) | Rand. Basis | Coprime-Code L=1 | Split Strict (Pass) | Split Strict (BDGL) | Split Exp. | Spherical Strict | Spherical Exp. | Code Split Strict | Code Split Exp. | Best Δ vs Rand |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `dilithium-r2-ii-suf` | `dilithium-r2` | 141.1 | 132.6 | 132.9 | 132.9 | 132.8 | 132.1 | 132.5 | 131.9 | 132.0 | 131.6 | -1.0 |
| `dilithium-r2-iii-euf` | `dilithium-r2` | 179.0 | 167.0 | 167.6 | 166.1 | 166.1 | 165.0 | 165.8 | 164.2 | 165.2 | 164.2 | -2.8 |
| `dilithium-r2-iii-suf` | `dilithium-r2` | 180.1 | 167.2 | 167.8 | 166.3 | 166.2 | 165.1 | 165.7 | 164.2 | 165.1 | 164.2 | -3.0 |
| `dilithium-r2-iv-euf` | `dilithium-r2` | 220.4 | 203.6 | 204.5 | 201.9 | 201.9 | 200.4 | 200.9 | 198.9 | 200.5 | 198.9 | -4.7 |
| `dilithium-r2-iv-suf` | `dilithium-r2` | 221.1 | 203.2 | 204.0 | 201.6 | 201.6 | 199.7 | 200.5 | 198.3 | 199.8 | 197.9 | -5.2 |
| `mldsa-44-euf` | `fips204` | 150.9 | 151.7 | 151.7 | 155.7 | 155.1 | 155.3 | 152.0 | 152.0 | 150.9 | 150.9 | -0.7 |
| `mldsa-44-suf` | `fips204` | 150.1 | 150.1 | 150.1 | 154.6 | 153.9 | 154.2 | 150.7 | 150.7 | 150.1 | 150.1 | +0.0 |
| `mldsa-65-euf` | `fips204` | 222.7 | 213.0 | 213.5 | 213.7 | 213.0 | 212.3 | 212.3 | 211.6 | 212.0 | 211.6 | -1.4 |
| `mldsa-65-euf-ai` | `fips204` | 223.7 | 214.0 | 214.6 | 215.1 | 214.5 | 213.6 | 213.5 | 212.8 | 213.1 | 212.8 | -1.2 |
| `mldsa-65-suf` | `fips204` | 221.1 | 203.2 | 204.0 | 201.3 | 201.3 | 199.6 | 200.4 | 198.2 | 199.6 | 197.9 | -5.3 |
| `mldsa-87-euf` | `fips204` | 311.1 | 290.8 | 291.4 | 288.8 | 288.8 | 286.7 | 287.3 | 285.0 | 287.3 | 284.9 | -5.9 |
| `mldsa-87-euf-ai` | `fips204` | 311.4 | 291.1 | 292.0 | 289.5 | 289.5 | 287.1 | 288.0 | 285.5 | 287.6 | 285.4 | -5.7 |
| `mldsa-87-suf` | `fips204` | 308.2 | 279.1 | 280.4 | 274.5 | 274.2 | 270.6 | 271.9 | 267.7 | 271.5 | 267.7 | -11.4 |
| `thresh-mldsa-65-q6` | `threshold-mldsa` | 218.0 | 195.6 | 196.5 | 191.0 | 190.9 | 188.5 | 189.2 | 186.6 | 188.5 | 186.0 | -9.6 |
| `thresh-mldsa-65-q4` | `threshold-mldsa` | 209.8 | 185.6 | 187.1 | 179.8 | 179.8 | 179.8 | 171.8 | 169.3 | 170.3 | 168.5 | -17.0 |
| `thresh-mldsa-87-q6` | `threshold-mldsa` | 303.5 | 268.6 | 270.3 | 259.8 | 259.8 | 255.8 | 256.1 | 251.5 | 255.5 | 251.3 | -17.2 |
| `thresh-mldsa-87-q4` | `threshold-mldsa` | 291.2 | 255.1 | 257.7 | 246.3 | 246.3 | 246.3 | 230.5 | 226.7 | 229.3 | 225.9 | -29.2 |

