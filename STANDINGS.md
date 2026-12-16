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

| Target | Suite | LE (ZGSA) | Rand. Basis | Split Strict (Pass) | Split Strict (BDGL) | Split Exp. | Best Δ vs Rand |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| `dilithium-r2-ii-suf` | `dilithium-r2` | 116.1 | 104.1 | 105.3 | 105.3 | 104.5 | +0.4 |
| `dilithium-r2-iii-euf` | `dilithium-r2` | 155.6 | 139.5 | 140.1 | 139.9 | 139.1 | -0.4 |
| `dilithium-r2-iii-suf` | `dilithium-r2` | 157.1 | 139.5 | 140.1 | 139.9 | 138.9 | -0.7 |
| `dilithium-r2-iv-euf` | `dilithium-r2` | 199.5 | 177.0 | 176.4 | 176.1 | 174.8 | -2.2 |
| `dilithium-r2-iv-suf` | `dilithium-r2` | 200.1 | 176.4 | 176.1 | 175.8 | 173.8 | -2.5 |
| `mldsa-44-euf` | `fips204` | 123.1 | 123.7 | 128.1 | 127.5 | 127.8 | +3.8 |
| `mldsa-44-suf` | `fips204` | 122.0 | 122.0 | 126.8 | 126.1 | 126.4 | +4.1 |
| `mldsa-65-euf` | `fips204` | 201.8 | 186.6 | 187.5 | 187.5 | 186.0 | -0.6 |
| `mldsa-65-euf-ai` | `fips204` | 203.3 | 187.3 | 188.4 | 188.4 | 187.0 | -0.3 |
| `mldsa-65-suf` | `fips204` | 200.1 | 176.4 | 176.1 | 175.8 | 173.6 | -2.8 |
| `mldsa-87-euf` | `fips204` | 294.5 | 265.9 | 265.3 | 265.0 | 262.2 | -3.7 |
| `mldsa-87-euf-ai` | `fips204` | 295.4 | 265.9 | 265.9 | 265.6 | 263.0 | -2.9 |
| `mldsa-87-suf` | `fips204` | 291.6 | 253.9 | 250.7 | 250.7 | 247.5 | -6.4 |
| `thresh-mldsa-65-q6` | `threshold-mldsa` | 196.8 | 168.5 | 165.8 | 165.7 | 163.6 | -4.8 |
| `thresh-mldsa-65-q4` | `threshold-mldsa` | 188.1 | 158.5 | 157.8 | 157.8 | 157.8 | -0.7 |
| `thresh-mldsa-87-q6` | `threshold-mldsa` | 286.3 | 243.3 | 237.4 | 237.2 | 234.4 | -9.0 |
| `thresh-mldsa-87-q4` | `threshold-mldsa` | 273.4 | 229.6 | 227.0 | 227.0 | 227.0 | -2.6 |

## Classical Core-SVP (Zero-D4f, Physical Slack √(4/3))

| Target | Suite | LE (ZGSA) | Rand. Basis | Split Strict (Pass) | Split Strict (BDGL) | Split Exp. | Best Δ vs Rand |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| `dilithium-r2-ii-suf` | `dilithium-r2` | 116.1 | 107.0 | 107.7 | 107.4 | 106.7 | -0.3 |
| `dilithium-r2-iii-euf` | `dilithium-r2` | 155.6 | 142.7 | 142.0 | 141.9 | 141.0 | -1.7 |
| `dilithium-r2-iii-suf` | `dilithium-r2` | 157.1 | 143.0 | 142.2 | 142.1 | 140.9 | -2.1 |
| `dilithium-r2-iv-euf` | `dilithium-r2` | 199.5 | 181.0 | 179.3 | 179.3 | 177.7 | -3.4 |
| `dilithium-r2-iv-suf` | `dilithium-r2` | 200.1 | 180.5 | 179.0 | 179.0 | 177.0 | -3.5 |
| `mldsa-44-euf` | `fips204` | 126.1 | 126.9 | 131.3 | 130.4 | 130.7 | +3.5 |
| `mldsa-44-suf` | `fips204` | 125.2 | 125.2 | 130.1 | 129.3 | 129.6 | +4.1 |
| `mldsa-65-euf` | `fips204` | 201.8 | 191.0 | 191.3 | 190.7 | 189.6 | -1.4 |
| `mldsa-65-euf-ai` | `fips204` | 203.3 | 191.9 | 192.7 | 192.2 | 191.1 | -0.8 |
| `mldsa-65-suf` | `fips204` | 200.1 | 180.5 | 178.7 | 178.7 | 176.9 | -3.5 |
| `mldsa-87-euf` | `fips204` | 294.5 | 271.7 | 269.4 | 269.4 | 266.5 | -5.3 |
| `mldsa-87-euf-ai` | `fips204` | 295.4 | 271.7 | 270.0 | 270.0 | 267.3 | -4.4 |
| `mldsa-87-suf` | `fips204` | 291.6 | 259.4 | 254.2 | 254.2 | 250.7 | -8.8 |
| `thresh-mldsa-65-q6` | `threshold-mldsa` | 196.8 | 172.6 | 167.9 | 167.9 | 166.2 | -6.4 |
| `thresh-mldsa-65-q4` | `threshold-mldsa` | 188.1 | 162.0 | 157.8 | 157.8 | 157.8 | -4.2 |
| `thresh-mldsa-87-q6` | `threshold-mldsa` | 286.3 | 248.6 | 239.2 | 238.9 | 235.8 | -12.8 |
| `thresh-mldsa-87-q4` | `threshold-mldsa` | 273.4 | 234.3 | 226.8 | 226.8 | 226.8 | -7.4 |

## Classical Core-SVP (Conservative ZZQ26 D4f, Nominal Slack 1.0)

| Target | Suite | LE (ZGSA) | Rand. Basis | Split Strict (Pass) | Split Strict (BDGL) | Split Exp. | Best Δ vs Rand |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| `dilithium-r2-ii-suf` | `dilithium-r2` | 116.1 | 104.1 | 101.5 | 101.4 | 100.4 | -3.7 |
| `dilithium-r2-iii-euf` | `dilithium-r2` | 155.6 | 139.5 | 134.8 | 134.8 | 133.7 | -5.8 |
| `dilithium-r2-iii-suf` | `dilithium-r2` | 157.1 | 139.5 | 135.1 | 135.1 | 133.7 | -5.8 |
| `dilithium-r2-iv-euf` | `dilithium-r2` | 199.5 | 177.0 | 170.5 | 170.2 | 168.9 | -8.1 |
| `dilithium-r2-iv-suf` | `dilithium-r2` | 200.1 | 176.4 | 170.2 | 169.9 | 168.4 | -8.0 |
| `mldsa-44-euf` | `fips204` | 123.1 | 123.7 | 123.2 | 122.8 | 122.5 | -1.2 |
| `mldsa-44-suf` | `fips204` | 122.0 | 122.0 | 122.2 | 121.6 | 121.3 | -0.6 |
| `mldsa-65-euf` | `fips204` | 201.8 | 186.6 | 181.1 | 180.7 | 179.4 | -7.2 |
| `mldsa-65-euf-ai` | `fips204` | 203.3 | 187.3 | 182.4 | 181.9 | 180.7 | -6.6 |
| `mldsa-65-suf` | `fips204` | 200.1 | 176.4 | 170.2 | 169.9 | 168.4 | -8.0 |
| `mldsa-87-euf` | `fips204` | 294.5 | 265.9 | 256.9 | 256.9 | 253.7 | -12.2 |
| `mldsa-87-euf-ai` | `fips204` | 295.4 | 265.9 | 257.3 | 257.3 | 254.2 | -11.7 |
| `mldsa-87-suf` | `fips204` | 291.6 | 253.9 | 243.2 | 243.2 | 239.3 | -14.6 |
| `thresh-mldsa-65-q6` | `threshold-mldsa` | 196.8 | 168.5 | 160.2 | 160.0 | 157.8 | -10.7 |
| `thresh-mldsa-65-q4` | `threshold-mldsa` | 188.1 | 158.5 | 151.0 | 151.0 | 151.0 | -7.5 |
| `thresh-mldsa-87-q6` | `threshold-mldsa` | 286.3 | 243.3 | 229.6 | 229.6 | 225.8 | -17.5 |
| `thresh-mldsa-87-q4` | `threshold-mldsa` | 273.4 | 229.6 | 218.1 | 218.1 | 218.1 | -11.5 |

## Classical Core-SVP (Standard Ducas18 D4f, Nominal Slack 1.0)

| Target | Suite | LE (ZGSA) | Rand. Basis | Split Strict (Pass) | Split Strict (BDGL) | Split Exp. | Best Δ vs Rand |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| `dilithium-r2-ii-suf` | `dilithium-r2` | 116.1 | 104.1 | 99.3 | 99.0 | 98.2 | -5.9 |
| `dilithium-r2-iii-euf` | `dilithium-r2` | 155.6 | 139.5 | 132.1 | 132.1 | 130.8 | -8.7 |
| `dilithium-r2-iii-suf` | `dilithium-r2` | 157.1 | 139.5 | 132.4 | 132.4 | 131.0 | -8.5 |
| `dilithium-r2-iv-euf` | `dilithium-r2` | 199.5 | 177.0 | 167.5 | 167.4 | 165.8 | -11.2 |
| `dilithium-r2-iv-suf` | `dilithium-r2` | 200.1 | 176.4 | 167.2 | 167.0 | 165.4 | -11.0 |
| `mldsa-44-euf` | `fips204` | 123.1 | 123.7 | 120.8 | 120.0 | 119.9 | -3.9 |
| `mldsa-44-suf` | `fips204` | 122.0 | 122.0 | 119.6 | 119.0 | 118.7 | -3.2 |
| `mldsa-65-euf` | `fips204` | 201.8 | 186.6 | 178.0 | 177.5 | 176.0 | -10.6 |
| `mldsa-65-euf-ai` | `fips204` | 203.3 | 187.3 | 179.5 | 178.7 | 177.3 | -10.0 |
| `mldsa-65-suf` | `fips204` | 200.1 | 176.4 | 167.2 | 166.9 | 165.3 | -11.1 |
| `mldsa-87-euf` | `fips204` | 294.5 | 265.9 | 252.6 | 252.6 | 249.5 | -16.4 |
| `mldsa-87-euf-ai` | `fips204` | 295.4 | 265.9 | 253.2 | 253.2 | 250.1 | -15.8 |
| `mldsa-87-suf` | `fips204` | 291.6 | 253.9 | 238.9 | 238.9 | 235.2 | -18.7 |
| `thresh-mldsa-65-q6` | `threshold-mldsa` | 196.8 | 168.5 | 157.3 | 157.2 | 155.2 | -13.3 |
| `thresh-mldsa-65-q4` | `threshold-mldsa` | 188.1 | 158.5 | 147.7 | 147.7 | 147.7 | -10.8 |
| `thresh-mldsa-87-q6` | `threshold-mldsa` | 286.3 | 243.3 | 225.5 | 225.5 | 222.2 | -21.2 |
| `thresh-mldsa-87-q4` | `threshold-mldsa` | 273.4 | 229.6 | 214.3 | 214.2 | 214.2 | -15.4 |

## Quantum Core-SVP 0.265 β (Zero-D4f, Nominal Slack 1.0)

| Target | Suite | LE (ZGSA) | Rand. Basis | Split Strict (Pass) | Split Strict (BDGL) | Split Exp. | Best Δ vs Rand |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| `dilithium-r2-ii-suf` | `dilithium-r2` | 105.2 | 94.3 | 96.5 | 96.4 | 96.4 | +2.0 |
| `dilithium-r2-iii-euf` | `dilithium-r2` | 141.0 | 126.4 | 127.9 | 127.8 | 127.8 | +1.4 |
| `dilithium-r2-iii-suf` | `dilithium-r2` | 142.3 | 126.4 | 127.4 | 127.4 | 127.4 | +0.9 |
| `dilithium-r2-iv-euf` | `dilithium-r2` | 180.7 | 160.4 | 161.6 | 161.1 | 161.1 | +0.7 |
| `dilithium-r2-iv-suf` | `dilithium-r2` | 181.3 | 159.8 | 160.4 | 160.4 | 160.4 | +0.6 |
| `mldsa-44-euf` | `fips204` | 111.6 | 112.1 | 117.3 | 116.3 | 116.3 | +4.2 |
| `mldsa-44-suf` | `fips204` | 110.5 | 110.5 | 116.3 | 115.2 | 115.2 | +4.7 |
| `mldsa-65-euf` | `fips204` | 182.9 | 169.1 | 170.7 | 170.4 | 170.4 | +1.3 |
| `mldsa-65-euf-ai` | `fips204` | 184.2 | 169.7 | 171.9 | 171.6 | 171.6 | +1.8 |
| `mldsa-65-suf` | `fips204` | 181.3 | 159.8 | 160.4 | 160.4 | 160.4 | +0.6 |
| `mldsa-87-euf` | `fips204` | 266.9 | 240.9 | 241.0 | 240.9 | 240.4 | -0.5 |
| `mldsa-87-euf-ai` | `fips204` | 267.7 | 240.9 | 241.5 | 241.2 | 240.8 | -0.1 |
| `mldsa-87-suf` | `fips204` | 264.2 | 230.0 | 228.0 | 227.7 | 227.7 | -2.3 |
| `thresh-mldsa-65-q6` | `threshold-mldsa` | 178.3 | 152.6 | 151.4 | 151.3 | 151.3 | -1.4 |
| `thresh-mldsa-65-q4` | `threshold-mldsa` | 170.4 | 143.6 | 155.0 | 149.0 | 149.0 | +5.3 |
| `thresh-mldsa-87-q6` | `threshold-mldsa` | 259.4 | 220.5 | 216.4 | 216.3 | 216.3 | -4.1 |
| `thresh-mldsa-87-q4` | `threshold-mldsa` | 247.7 | 208.0 | 223.3 | 214.6 | 214.6 | +6.6 |

