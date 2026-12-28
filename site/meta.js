/* Declarative scheme, target, solver, and regime metadata for msis-bench.org.
 * Loaded prior to app.js as window.MSIS_META so community contributors can update
 * catalog copy and solver descriptions without touching UI rendering logic.
 */
(function (global) {
  "use strict";

  const SUITE_ORDER = ["fips204", "threshold-mldsa", "dilithium-r2"];
  const CATEGORY_ORDER = [
    "standard",
    "signature",
    "threshold",
    "proof-system",
    "commitment",
    "historical",
  ];
  const CATEGORY_LABELS = {
    standard: "Standards",
    signature: "Signatures",
    threshold: "Threshold",
    "proof-system": "Proof Systems",
    commitment: "Commitments",
    historical: "Historical",
  };
  const HIDDEN_SECONDARY_TARGETS = new Set(["mldsa-65-euf-ai", "mldsa-87-euf-ai"]);
  const SPEC_BASELINE_MODEL = "dilithium-rand";

  const SPECTRUM_MIN = 88;
  const SPECTRUM_MAX = 304;
  const NIST_REFS = [
    { bits: 128, label: "128", tier: "L1/2" },
    { bits: 192, label: "192", tier: "L3" },
    { bits: 256, label: "256", tier: "L5" },
  ];

  const GATE_SPECTRUM_MIN = 112;
  const GATE_SPECTRUM_MAX = 336;
  const NIST_GATE_REFS = [
    { bits: 146, label: "146", tier: "L2" },
    { bits: 207, label: "207", tier: "L3" },
    { bits: 272, label: "272", tier: "L5" },
  ];

  const SCHEME_META = {
    fips204: {
      title: "FIPS 204 ML-DSA",
      status: "NIST Federal Standard (August 2024)",
      shortDesc: "NIST's standardized post-quantum signature (TLS, code signing, PKI)",
      summary:
        "ML-DSA (Module-Lattice-Based Digital Signature Algorithm, formerly CRYSTALS-Dilithium) was standardized by NIST in August 2024 as FIPS 204. It is the primary post-quantum replacement for RSA and ECDSA signatures.",
      securityNote:
        "ML-DSA defines three parameter sets targeting NIST Security Categories 2 (ML-DSA-44), 3 (ML-DSA-65), and 5 (ML-DSA-87), with forgery resistance resting on MSIS∞ over R_q = Z_q[X]/(X^256 + 1) with q = 8,380,417. Multi-vector Split-Sieve estimators lower Core-SVP bit costs below the single-vector randomized-basis spec estimate on ML-DSA-65 and ML-DSA-87, while NIST security categories remain intact once gate and RAM-access overheads are counted.",
      specFile: "schemes/fips204.toml",
      order: [
        "mldsa-44-euf",
        "mldsa-44-suf",
        "mldsa-65-euf",
        "mldsa-65-euf-ai",
        "mldsa-65-suf",
        "mldsa-87-euf",
        "mldsa-87-euf-ai",
        "mldsa-87-suf",
      ],
    },
    "threshold-mldsa": {
      title: "Threshold ML-DSA",
      status: "Research / Multi-Party Signing Profiles",
      shortDesc: "High-slack multi-party signing parameterizations (s = ⌊q/6⌋, ⌊q/4⌋)",
      summary:
        "Threshold and multi-party variants of ML-DSA split the signing key across multiple servers or hardware modules so no single compromised party can forge a signature. Combining noise shares across participants enlarges the infinity-norm acceptance bound s.",
      securityNote:
        "Wider bounds (s ≈ q/6 or q/4) push these instances deeper into the q-barrier regime (higher ρ₂), widening the gap between single-vector BKZ estimates and multi-vector Split-Sieve attacks.",
      specFile: "schemes/threshold_mldsa.toml",
      order: ["thresh-mldsa-65-q6", "thresh-mldsa-65-q4", "thresh-mldsa-87-q6", "thresh-mldsa-87-q4"],
    },
    "dilithium-r2": {
      title: "CRYSTALS-Dilithium Round 2",
      status: "Historical NIST PQC Round 2 (2019)",
      shortDesc: "Historical Round 2 Table 1 parameter sets",
      summary:
        "Before standardization as FIPS 204, CRYSTALS-Dilithium went through three NIST rounds. Round 2 used smaller module dimensions and wider rejection bounds than the finalized Round 3 / FIPS 204 parameters.",
      securityNote:
        "Retained from Table 1 of the 2019 Round 2 specification for side-by-side comparison against FIPS 204.",
      specFile: "schemes/dilithium_r2.toml",
      order: [
        "dilithium-r2-ii-suf",
        "dilithium-r2-iii-euf",
        "dilithium-r2-iii-suf",
        "dilithium-r2-iv-euf",
        "dilithium-r2-iv-suf",
      ],
    },
  };

  const TARGET_META = {
    "mldsa-44-euf": { name: "ML-DSA-44, EUF-CMA", role: "Existential forgery [A|I|t]", tier: "L2 (128 b)", tierShort: "Level 2 (128 b)", tierGates: "L2 (146 g)", tierShortGates: "Level 2 (146 gates)", isFips: true },
    "mldsa-44-suf": { name: "ML-DSA-44, SUF-CMA", role: "Strong forgery [A|I]", tier: "L2 (128 b)", tierShort: "Level 2 (128 b)", tierGates: "L2 (146 g)", tierShortGates: "Level 2 (146 gates)", isFips: true },
    "mldsa-65-euf": { name: "ML-DSA-65, EUF-CMA", role: "Existential forgery [A|I|t]", tier: "L3 (192 b)", tierShort: "Level 3 (192 b)", tierGates: "L3 (207 g)", tierShortGates: "Level 3 (207 gates)", isFips: true },
    "mldsa-65-euf-ai": { name: "ML-DSA-65, EUF [A|I]", role: "Secondary [A|I] EUF form", tier: "L3 (192 b)", tierShort: "Level 3 (192 b)", tierGates: "L3 (207 g)", tierShortGates: "Level 3 (207 gates)", isFips: true },
    "mldsa-65-suf": { name: "ML-DSA-65, SUF-CMA", role: "Strong forgery [A|I]", tier: "L3 (192 b)", tierShort: "Level 3 (192 b)", tierGates: "L3 (207 g)", tierShortGates: "Level 3 (207 gates)", isFips: true },
    "mldsa-87-euf": { name: "ML-DSA-87, EUF-CMA", role: "Existential forgery [A|I|t]", tier: "L5 (256 b)", tierShort: "Level 5 (256 b)", tierGates: "L5 (272 g)", tierShortGates: "Level 5 (272 gates)", isFips: true },
    "mldsa-87-euf-ai": { name: "ML-DSA-87, EUF [A|I]", role: "Secondary [A|I] EUF form", tier: "L5 (256 b)", tierShort: "Level 5 (256 b)", tierGates: "L5 (272 g)", tierShortGates: "Level 5 (272 gates)", isFips: true },
    "mldsa-87-suf": { name: "ML-DSA-87, SUF-CMA", role: "Strong forgery [A|I]", tier: "L5 (256 b)", tierShort: "Level 5 (256 b)", tierGates: "L5 (272 g)", tierShortGates: "Level 5 (272 gates)", isFips: true },
    "thresh-mldsa-65-q6": { name: "Threshold ML-DSA-65 (q/6)", role: "Multi-party slack s = ⌊q/6⌋", tier: "Slack L3", tierShort: "High-slack L3", isFips: false },
    "thresh-mldsa-65-q4": { name: "Threshold ML-DSA-65 (q/4)", role: "Multi-party slack s = ⌊q/4⌋", tier: "Slack L3", tierShort: "High-slack L3", isFips: false },
    "thresh-mldsa-87-q6": { name: "Threshold ML-DSA-87 (q/6)", role: "Multi-party slack s = ⌊q/6⌋", tier: "Slack L5", tierShort: "High-slack L5", isFips: false },
    "thresh-mldsa-87-q4": { name: "Threshold ML-DSA-87 (q/4)", role: "Multi-party slack s = ⌊q/4⌋", tier: "Slack L5", tierShort: "High-slack L5", isFips: false },
    "dilithium-r2-ii-suf": { name: "Dilithium-II (R2), SUF", role: "Round 2 Medium [A|I]", tier: "R2 Medium", tierShort: "Round 2 Medium", isFips: false },
    "dilithium-r2-iii-euf": { name: "Dilithium-III (R2), EUF", role: "Round 2 Recommended [A|I|t]", tier: "R2 Rec.", tierShort: "Round 2 Recommended", isFips: false },
    "dilithium-r2-iii-suf": { name: "Dilithium-III (R2), SUF", role: "Round 2 Recommended [A|I]", tier: "R2 Rec.", tierShort: "Round 2 Recommended", isFips: false },
    "dilithium-r2-iv-euf": { name: "Dilithium-IV (R2), EUF", role: "Round 2 Very High [A|I|t]", tier: "R2 High", tierShort: "Round 2 Very High", isFips: false },
    "dilithium-r2-iv-suf": { name: "Dilithium-IV (R2), SUF", role: "Round 2 Very High [A|I]", tier: "R2 High", tierShort: "Round 2 Very High", isFips: false },
  };

  const SOLVER_META = {
    "code-split-expanded": {
      name: "Coprime-Code Under-Peeling + Spherical Split-Sieve (Expanded Memory)",
      approach: "Coprime-code sublattice Λ₂' ∩ Λ_{p'}^⊥(C) + Quenched Torus-Ball Split-Sieve",
      memory: "Ramping/tapering expanded pool (M ≤ RAM_LE)",
      basis: "Under-peeled coprime-code sublattice (0 ≤ k₁ ≤ k₁,nat)",
      plainBrief:
        "Extends Staggered Spherical Split-Sieve (with Quenched Torus-Ball Carving LSH + Tree Rebalancing) by peeling fewer rows (k₁ < k₁,nat) and algebraically deleting the residual q-vector plateau via a Rankin-safe coprime-prime code sublattice Λ₂' = Λ₂ ∩ Λ_{p'}^⊥(C) (gcd(p', q) = 1). Lowers the optimal tree depth and sets new security lows across FIPS 204 ML-DSA-65/87 and all four Threshold ML-DSA targets.",
      techNotes:
        "Enforces both Minimum-Norm GV (p' > ℓ₁/q) and Rankin Sublattice-Volume Dominance (r log₂ p' ≥ Δ_area + 4), combining Quenched Torus-Ball Carving / Fubini S^{2g-1} KKT-envelope LSH with kink-chord optimization, back-loaded minimax g-rebalancing, τ_Z2 ≤ 0.48, ramping/tapering RAM (M ≤ RAM_LE), and depths t ∈ {0, 1, 2..7}. Validated via CoprimeCodeSolver.",
      citation: "Ramakrishna (2026), Coprime-Code Sublattices & Quenched Torus-Ball Split-Sieve (msis-bench)",
      citationUrl: "https://github.com/Praz314159/msis-bench",
      sourcePath: "crates/msis-estimate/src/coprime_code.rs",
    },
    "code-split-strict": {
      name: "Coprime-Code Under-Peeling + Spherical Split-Sieve (Strict Memory)",
      approach: "Coprime-code sublattice Λ₂' ∩ Λ_{p'}^⊥(C) + strict-RAM Quenched Torus-Ball merge",
      memory: "Strict sieve RAM (M ≤ 2^0.2075β)",
      basis: "Under-peeled coprime-code sublattice (0 ≤ k₁ ≤ k₁,nat)",
      plainBrief:
        "Strict-memory Coprime-Code Under-Peeling combined with Quenched Torus-Ball Carving Split-Sieve. Eliminates residual q-plateaus without expanding RAM beyond the BKZ sieve exponent, upgrading both intermediate torus balls and final-level boxes (including depth-1 2-sums) to Riesz–Sobolev-optimal Quenched Torus-Ball Carving LSH.",
      techNotes:
        "Strict memory regime (M_ℓ ≤ 2^0.2075β_s) with Rankin-safe coprime-code sublattice Λ₂', Quenched Torus-Ball / Fubini S^{2g-1} KKT-envelope LSH with kink-chord optimization, and depths t ∈ {0, 1, 2..7}. Empirically validated on real q = 257 and FIPS 204 modulus q = 8,380,417 lattices via CoprimeCodeSolver.",
      citation: "Ramakrishna (2026), Coprime-Code Sublattices & Quenched Torus-Ball Split-Sieve (msis-bench)",
      citationUrl: "https://github.com/Praz314159/msis-bench",
      sourcePath: "crates/msis-estimate/src/coprime_code.rs",
    },
    "code-l1": {
      name: "Coprime-Code Sublattice BKZ (Single-Vector L = 1)",
      approach: "Plain ℓ₂-BKZ on coprime-code sublattice Λ' = Λ_q^⊥(H) ∩ Λ_{p'}^⊥(C) (L = 1)",
      memory: "Standard sieve RAM (2^0.2075β)",
      basis: "Constructive plateau-free sublattice (k₁ = 0)",
      plainBrief:
        "Constructively realizes Dilithium's hypothetical 'randomized basis' floor on a genuine integer sublattice using plain single-vector (L = 1) ℓ₂-BKZ—no merge tree and no extra RAM. Intersecting with a small coprime-prime parity-check code (gcd(p', q) = 1) algebraically deletes short vectors of qℤ^m while preserving optimal ℓ₂ geometry.",
      techNotes:
        "Uses exact integer-ball GV counting / Jacobi-theta Markov upper bounds plus Rankin Sublattice-Volume Dominance (r log₂ p' ≥ Δ_area + 4), landing within +0.6 to +2.0 b of dilithium-rand on FIPS 204 and −14.6 to −40.3 b below le-zgsa. Validated on real q = 8,380,417 lattices via CoprimeCodeSolver.",
      citation: "Ramakrishna (2026), Coprime-Code Sublattices & Under-Peeling Split-Sieve (msis-bench)",
      citationUrl: "https://github.com/Praz314159/msis-bench",
      sourcePath: "crates/msis-estimate/src/coprime_code.rs",
    },
    "split-spherical-expanded": {
      name: "Staggered Spherical Split-Sieve (Expanded Memory)",
      approach: "Progressive ℓ₂-ball Zone-1 + Quenched Torus-Ball Carving KKT LSH",
      memory: "Ramping/tapering expanded pool (M ≤ RAM_LE)",
      basis: "Structured q-plateau (k₁ > 0)",
      plainBrief:
        "Replaces ℓ∞-box Zone-1 filtering with progressively shrinking Euclidean balls B₂^{G_ℓ} paired with Riesz–Sobolev-optimal Quenched Torus-Ball Carving LSH (enveloped with Fubini-exact S^{2g-1} BDGL past the ball-diameter limit and 1D shifted-box hashing on final levels), kink-chord Product-LSH optimization, back-loaded minimax g-rebalancing, and ramping/tapering RAM (M ≤ RAM_LE).",
      techNotes:
        "Optimizes over β, decoupled D4f truncation β' ≤ β − f_BKZ, peeled rows k₁, depth t ∈ {2..7} (L up to 128), τ_Z2 ≤ 0.48, ramping/tapering intermediate RAM (η ≤ 0.305, strictly capped by RAM_LE and Minkowski), optional final-level torus-ball targeting, and volume-conserving saddlepoint sphere-to-box conversion.",
      citation: "Ramakrishna (2026), Staggered Spherical & Quenched Torus-Ball Split-Sieve (msis-bench)",
      citationUrl: "https://github.com/Praz314159/msis-bench",
      sourcePath: "crates/msis-estimate/src/spherical_split_sieve.rs",
    },
    "split-spherical-strict": {
      name: "Staggered Spherical Split-Sieve (Strict Memory)",
      approach: "Progressive ℓ₂-ball Zone-1 + Quenched Torus-Ball Carving KKT LSH",
      memory: "Strict sieve RAM (M ≤ 2^0.2075β)",
      basis: "Structured q-plateau (k₁ > 0)",
      plainBrief:
        "Strict-memory Staggered Spherical Zone-1 Split-Sieve keeping all intermediate lists at or below the leading-exponent RAM of the BKZ sieve (no memory expansion), using Quenched Torus-Ball Carving / Fubini S^{2g-1} KKT-envelope LSH with kink-chord optimization and minimax g-rebalancing.",
      techNotes:
        "Strict memory regime (M_ℓ ≤ 2^0.2075β_s) with Riesz–Sobolev Euclidean-ball Zone-1 contraction, Quenched Torus-Ball Carving LSH on both intermediate torus balls and final boxes, and kink-chord 3-factor Product LSH. Validated end-to-end via SphericalSplitSieveSolver.",
      citation: "Ramakrishna (2026), Staggered Spherical & Quenched Torus-Ball Split-Sieve (msis-bench)",
      citationUrl: "https://github.com/Praz314159/msis-bench",
      sourcePath: "crates/msis-estimate/src/spherical_split_sieve.rs",
    },
    "split-expanded": {
      name: "Split-Sieve (Expanded Memory)",
      approach: "Multi-vector collision tree on peeled q-plateau basis",
      memory: "Expanded sieve pool (M > 2^0.2075β)",
      basis: "Structured q-plateau (k₁ > 0)",
      plainBrief:
        "Splits the parity-check matrix into peeled modular rows and a reduced sublattice, runs a BKZ sieve, and combines multiple short vectors (L > 1) in an angularly pruned collision tree to cancel large coordinates. Permits a working memory pool larger than the sieve exponent while keeping total tree time below the BKZ sieve cost.",
      techNotes:
        "Optimizes over peeled coordinates k₁, BKZ blocksize β, tree fan-in L ∈ {2, 4, 8, 16}, and working pool size M subject to t_tree ≤ t_sieve, with zero ring rotations.",
      citation: "Ramakrishna (2026), Beyond the Randomized-Basis: Split-Sieve Attacks on ML-DSA (ePrint 2026/3399)",
      citationUrl: "https://eprint.iacr.org/2026/3399",
      sourcePath: "crates/msis-estimate/src/split_sieve.rs",
    },
    "split-strict-bdgl": {
      name: "Split-Sieve (Strict BDGL)",
      approach: "Multi-vector collision tree with spherical LSH",
      memory: "Strict sieve RAM (M ≤ 2^0.2075β)",
      basis: "Structured q-plateau (k₁ > 0)",
      plainBrief:
        "Uses the same peeled-coordinate Split-Sieve framework while bounding total memory to the leading-exponent RAM of the BKZ sieve (no memory expansion). Uses BDGL spherical locality-sensitive hashing for angular pair-finding inside the merge tree.",
      techNotes:
        "Strict memory regime (M_ℓ ≤ 2^0.2075β) with BDGL spherical-cap bucketing at merge levels.",
      citation: "Ramakrishna (2026), Sections 4–5 (ePrint 2026/3399)",
      citationUrl: "https://eprint.iacr.org/2026/3399",
      sourcePath: "crates/msis-estimate/src/split_sieve.rs",
    },
    "split-strict-passive": {
      name: "Split-Sieve (Strict Passive)",
      approach: "Multi-vector collision tree, passive pair filtering",
      memory: "Strict sieve RAM (M ≤ 2^0.2075β)",
      basis: "Structured q-plateau (k₁ > 0)",
      plainBrief:
        "Strict-memory Split-Sieve using only passive angular filtering—no spherical LSH data structures and no memory expansion beyond the BKZ sieve pool.",
      techNotes:
        "Strict passive merge tree (M_ℓ ≤ 2^0.2075β). Validated end-to-end on scaled MSIS∞ challenges via PassiveSplitSieveSolver.",
      citation: "Ramakrishna (2026), Sections 4–5 (ePrint 2026/3399)",
      citationUrl: "https://eprint.iacr.org/2026/3399",
      sourcePath: "crates/msis-estimate/src/split_sieve.rs",
    },
    "dilithium-rand": {
      name: "Dilithium Randomized-Basis Baseline",
      approach: "Single-vector BKZ on rerandomized basis (L = 1)",
      memory: "Standard sieve RAM (2^0.2075β)",
      basis: "Rerandomized basis (k₁ = 0)",
      plainBrief:
        "The single-vector design benchmark from the CRYSTALS-Dilithium / ML-DSA specification. Rerandomizes the lattice basis to remove the leading q-vector plateau before BKZ, then tests each sieve output vector individually against the ℓ∞ bound.",
      techNotes:
        "Matches Dilithium Round 3 Appendix C.3 (construct_BKZ_shape_randomized, k₁ = 0, L = 1). Serves as the Spec Baseline comparator across the standings (kept at zero-D4f across all classical regimes).",
      citation: "Ducas et al., CRYSTALS-Dilithium Round 3 Specification, Appendix C.3",
      sourcePath: "crates/msis-estimate/src/baselines.rs",
    },
    "le-zgsa": {
      name: "Lattice Estimator (ZGSA)",
      approach: "Single-vector BKZ with q-plateau preserved (L = 1)",
      memory: "Standard sieve RAM (2^0.2075β)",
      basis: "Z-shaped GSA plateau (k₁ ≥ 0)",
      plainBrief:
        "Standard single-vector BKZ lattice reduction preserving the Z-shaped Gram-Schmidt profile (leading q-vectors and trailing unit vectors), cross-checked against the community Lattice Estimator.",
      techNotes:
        "Cross-checked against Albrecht et al.'s Lattice Estimator (SIS.lattice with ZGSA profile, zero-D4f). Optimal single-vector model when ρ₂ is small (such as ML-DSA-44 EUF).",
      citation: "Albrecht, Player & Scott, Lattice Estimator (SIS ZGSA)",
      citationUrl: "https://github.com/malb/lattice-estimator",
      sourcePath: "crates/msis-estimate/src/baselines.rs",
    },
  };

  const REGIME_INFO = {
    "classical-nod4f-nominal": {
      short: "Classical",
      tag: "Classical (Zero-D4f)",
      asymmetricD4f: false,
      caption:
        "Classical Core-SVP (0.292β), zero D4f, nominal slack 1.0, unified bound—matching the FIPS 204 / Dilithium specification convention.",
    },
    "classical-nod4f-physical": {
      short: "Physical Slack",
      tag: "Classical, Slack √(4/3)",
      asymmetricD4f: false,
      caption:
        "Classical Core-SVP (0.292β), zero D4f, applying the √(4/3) sieve-output norm factor over the Gaussian heuristic across all estimators.",
    },
    "classical-d4f-cons-nominal": {
      short: "ZZQ26 D4f",
      tag: "Classical, ZZQ26 D4f",
      asymmetricD4f: true,
      caption:
        "Classical Core-SVP (0.292β) crediting Split-Sieve and Coprime-Code attacks with conservative ZZQ26 D4f. Single-vector spec baselines (le-zgsa, dilithium-rand) remain at zero-D4f to match the published spec convention.",
    },
    "classical-d4f-std-nominal": {
      short: "Ducas18 D4f",
      tag: "Classical, Ducas18 D4f",
      asymmetricD4f: true,
      caption:
        "Classical Core-SVP (0.292β) crediting Split-Sieve and Coprime-Code attacks with standard Ducas18 D4f. Single-vector spec baselines (le-zgsa, dilithium-rand) remain at zero-D4f to match the published spec convention.",
    },
    "quantum-nod4f-nominal": {
      short: "Quantum",
      tag: "Quantum (0.265β)",
      asymmetricD4f: false,
      caption:
        "Quantum Core-SVP (0.265β, Laarhoven qRAM sieving), applied uniformly across all 10 estimators: Grover over rerandomization seeds for single-vector baselines, BBHT multi-solution Grover LSH on intermediate Split-Sieve merge levels, and direct 1-solution Grover search at the final level (zero extra qRAM for Strict-RAM models); zero D4f, nominal slack 1.0.",
    },
    "classical-matzov22-gates": {
      short: "Concrete Gates",
      tag: "Concrete Gates (MATZOV22 RAM)",
      asymmetricD4f: false,
      isConcreteGates: true,
      caption:
        "Concrete classical RAM-model logic gates (MATZOV 2022 §5.3 / RC.MATZOV): progressive BKZ tours with Ducas18 D4f across all 10 models, physical slack √(4/3), oversized single-shot Stage-2 sieves, and full +22.4 b gate-priced Stage-3 merge trees. Plotted against NIST AES/SHA gate ceilings (146 L2, 207 L3, 272 L5; 143 L1); excludes physical RAM-access penalties.",
    },
  };

  global.MSIS_META = {
    SUITE_ORDER,
    CATEGORY_ORDER,
    CATEGORY_LABELS,
    HIDDEN_SECONDARY_TARGETS,
    SPEC_BASELINE_MODEL,
    SPECTRUM_MIN,
    SPECTRUM_MAX,
    NIST_REFS,
    GATE_SPECTRUM_MIN,
    GATE_SPECTRUM_MAX,
    NIST_GATE_REFS,
    SCHEME_META,
    TARGET_META,
    SOLVER_META,
    REGIME_INFO,
  };
})(window);
