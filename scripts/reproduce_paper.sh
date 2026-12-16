#!/usr/bin/env bash
set -euo pipefail

echo "=== 1. Table 3: FIPS 204 q-barrier geometry ==="
cargo run --release -p msis-cli -- qbarrier --preset fips204

echo ""
echo "=== 2. Tables 1 & 5: Zero-D4f Split-Sieve (unified, nominal 1.0 & physical sqrt(4/3)) ==="
cargo run --release -p msis-cli -- estimate --preset fips204 --d4f none --slack 1.0
cargo run --release -p msis-cli -- estimate --preset fips204 --d4f none --slack physical

echo ""
echo "=== 3. Table 6: Exact asymmetric EUF formulations ([A|I] and [A|I|t]) ==="
cargo run --release -p msis-cli -- estimate --preset fips204 --filter euf --d4f none --slack 1.0 --asymmetric
cargo run --release -p msis-cli -- estimate --preset fips204 --filter euf --d4f none --slack physical --asymmetric

echo ""
echo "=== 4. Table 7: Split-Sieve + two-stage D4f (standard Ducas18 & conservative ZZQ26) ==="
cargo run --release -p msis-cli -- estimate --preset fips204 --d4f std  --slack 1.0
cargo run --release -p msis-cli -- estimate --preset fips204 --d4f cons --slack 1.0
cargo run --release -p msis-cli -- estimate --preset fips204 --d4f std  --slack physical

echo ""
echo "=== 5. Section 6 empirical audits (Figure 7a, Table 10/Fig 8, Table 11) ==="
cargo run --release -p msis-cli -- audit zshape --id qbar-mod-d16-k6-l5-q257 --beta 10
cargo run --release -p msis-cli -- audit subspace --id qbar-mod-d16-k5-l4-q257 --peel-k1 10 --beta 14 --beta-sub 30
cargo run --release -p msis-cli -- audit e2e --id qbar-mod-d16-k5-l4-q257 --beta 10 --k1 10 --beta-sub 32 --seeds 25
