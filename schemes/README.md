# Community MSIS∞ / SIS∞ Scheme Catalog

Each `.toml` file in this directory defines one or more **MSIS∞** or **SIS∞** cryptanalysis targets that can be evaluated directly with `msis-bench`:

```bash
# List every scheme target in the catalog
msis-bench list --spec schemes/

# Screen every target for the q-barrier regime
msis-bench qbarrier --spec schemes/

# Compare all registered attack models side by side (table, markdown, or json)
msis-bench compare --spec schemes/ --d4f none --slack 1.0
msis-bench compare --spec schemes/fips204.toml --format markdown
```

## Included Specs

| File | Category | Scheme / Regime | Primary Reference |
| :--- | :--- | :--- | :--- |
| [`fips204.toml`](fips204.toml) | `standard` | FIPS 204 ML-DSA-44 / 65 / 87 (EUF & SUF) | NIST FIPS 204 (2024), Section 4 |
| [`threshold_mldsa.toml`](threshold_mldsa.toml) | `threshold` | High-slack threshold ML-DSA (`s ∈ {⌊q/6⌋, ⌊q/4⌋}`) | Threshold / multi-signature slack regimes |
| [`dilithium_r2.toml`](dilithium_r2.toml) | `historical` | CRYSTALS-Dilithium Round 2 (II / III / IV) | Ducas et al., NIST PQC Round 2 Spec (2019), Table 1 |

## Adding Your Scheme (1-File PR)

1. Create `schemes/<your_scheme>.toml` using unique `id` strings across the catalog:

   ```toml
   [[targets]]
   id = "my-scheme-128-suf"
   suite = "my-scheme"
   category = "signature"       # standard | signature | threshold | proof-system | commitment | historical
   source = "Authors, Venue/ePrint YYYY/NNNN, Table X"
   q = 8380417
   systematic = true
   seed = 100001
   notes = "Exact norm derivation, e.g. s_z = 2*gamma_1, s_r = 4*gamma_2 + 1"

   [targets.kind]
   type = "negacyclic-module"   # or "unstructured" with n, m
   ring_dim = 256
   k = 6
   l = 5

   [targets.bound]
   type = "asymmetric"          # or "symmetric" with s = ...
   s_z = 524288
   s_r = 724481
   ```

2. Validate and inspect locally:

   ```bash
   cargo run --release -p msis-cli -- qbarrier --spec schemes/
   cargo run --release -p msis-cli -- compare --spec schemes/<your_scheme>.toml --format markdown
   ```

3. Open a pull request. CI automatically validates every `.toml` in `schemes/` for schema invariants, duplicate IDs, and `q`-barrier diagnostics.

## Scope & Wanted Contributions

`msis-bench` targets **ℓ∞-norm** MSIS / SIS assumptions (symmetric or asymmetric box bounds), where coordinate-splitting attacks apply. Pure ℓ₂-norm schemes (such as Falcon or hyperball-sampled HAETAE) are outside the Split-Sieve regime and are better evaluated in `lattice-estimator`.

High-value community TOML additions welcome via PR:
- **Raccoon** (NIST Additional Signatures, 49-bit composite modulus, exact `B_∞` verification bounds)
- **EagleSign** and other ℓ∞-bounded Fiat–Shamir with Aborts variants
- **ℓ∞-bounded lattice commitments / ZK / folding schemes** (with exact `(d, k, l, q, s_z, s_r)` from the specification)
