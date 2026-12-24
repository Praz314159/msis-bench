(function () {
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
    "mldsa-44-euf": { name: "ML-DSA-44, EUF-CMA", role: "Existential forgery [A|I|t]", tier: "L2 (128 b)", tierShort: "Level 2 (128 b)", isFips: true },
    "mldsa-44-suf": { name: "ML-DSA-44, SUF-CMA", role: "Strong forgery [A|I]", tier: "L2 (128 b)", tierShort: "Level 2 (128 b)", isFips: true },
    "mldsa-65-euf": { name: "ML-DSA-65, EUF-CMA", role: "Existential forgery [A|I|t]", tier: "L3 (192 b)", tierShort: "Level 3 (192 b)", isFips: true },
    "mldsa-65-euf-ai": { name: "ML-DSA-65, EUF [A|I]", role: "Secondary [A|I] EUF form", tier: "L3 (192 b)", tierShort: "Level 3 (192 b)", isFips: true },
    "mldsa-65-suf": { name: "ML-DSA-65, SUF-CMA", role: "Strong forgery [A|I]", tier: "L3 (192 b)", tierShort: "Level 3 (192 b)", isFips: true },
    "mldsa-87-euf": { name: "ML-DSA-87, EUF-CMA", role: "Existential forgery [A|I|t]", tier: "L5 (256 b)", tierShort: "Level 5 (256 b)", isFips: true },
    "mldsa-87-euf-ai": { name: "ML-DSA-87, EUF [A|I]", role: "Secondary [A|I] EUF form", tier: "L5 (256 b)", tierShort: "Level 5 (256 b)", isFips: true },
    "mldsa-87-suf": { name: "ML-DSA-87, SUF-CMA", role: "Strong forgery [A|I]", tier: "L5 (256 b)", tierShort: "Level 5 (256 b)", isFips: true },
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
        "Quantum Core-SVP (0.265β, Laarhoven Grover-accelerated sieving, classical merge tree), zero D4f, nominal slack 1.0.",
    },
  };

  const state = {
    standings: null,
    challenges: null,
    regimeId: "classical-nod4f-nominal",
    categoryFilter: "all",
    showAiVariants: false,
    standingsSearch: "",
    challengeTrack: "all",
    challengeStatus: "all",
    route: { view: "standings", param: null },
  };

  const $ = (sel) => document.querySelector(sel);
  const $$ = (sel) => Array.from(document.querySelectorAll(sel));

  function el(tag, attrs = {}, children = []) {
    const node = document.createElement(tag);
    for (const [k, v] of Object.entries(attrs)) {
      if (v === undefined || v === null) continue;
      if (k === "class") node.className = v;
      else if (k === "text") node.textContent = v;
      else if (k.startsWith("on") && typeof v === "function") node.addEventListener(k.slice(2), v);
      else node.setAttribute(k, String(v));
    }
    for (const child of children) {
      if (child === null || child === undefined) continue;
      node.appendChild(typeof child === "string" ? document.createTextNode(child) : child);
    }
    return node;
  }

  const MATH_TOKEN_RE =
    /(MSIS∞|SIS∞|‖x‖∞|ℓ∞|ℓ₂|ℓ₄|ρ₂|ρ₄|k₁|log₂|2\^0\.2075β|X\^\d+|X\^d|R_q|Z_q|ℤ_q|β_q|M_ℓ|s_z|s_r|t_tree|t_sieve)/g;

  function mathNodes(str) {
    if (str === null || str === undefined) return [];
    const text = String(str);
    const out = [];
    let last = 0;
    MATH_TOKEN_RE.lastIndex = 0;
    let m;
    while ((m = MATH_TOKEN_RE.exec(text)) !== null) {
      if (m.index > last) out.push(text.slice(last, m.index));
      const tok = m[0];
      if (tok === "MSIS∞") out.push("MSIS", el("sub", { text: "∞" }));
      else if (tok === "SIS∞") out.push("SIS", el("sub", { text: "∞" }));
      else if (tok === "‖x‖∞") out.push("‖x‖", el("sub", { text: "∞" }));
      else if (tok === "ℓ∞") out.push("ℓ", el("sub", { text: "∞" }));
      else if (tok === "ℓ₂") out.push("ℓ", el("sub", { text: "2" }));
      else if (tok === "ℓ₄") out.push("ℓ", el("sub", { text: "4" }));
      else if (tok === "ρ₂") out.push("ρ", el("sub", { text: "2" }));
      else if (tok === "ρ₄") out.push("ρ", el("sub", { text: "4" }));
      else if (tok === "k₁") out.push("k", el("sub", { text: "1" }));
      else if (tok === "log₂") out.push("log", el("sub", { text: "2" }));
      else if (tok === "2^0.2075β") out.push("2", el("sup", { text: "0.2075β" }));
      else if (tok.startsWith("X^")) out.push("X", el("sup", { text: tok.slice(2) }));
      else if (tok === "R_q") out.push("R", el("sub", { text: "q" }));
      else if (tok === "Z_q" || tok === "ℤ_q") out.push("ℤ", el("sub", { text: "q" }));
      else if (tok === "β_q") out.push("β", el("sub", { text: "q" }));
      else if (tok === "M_ℓ") out.push("M", el("sub", { text: "ℓ" }));
      else if (tok === "s_z") out.push("s", el("sub", { text: "z" }));
      else if (tok === "s_r") out.push("s", el("sub", { text: "r" }));
      else if (tok === "t_tree") out.push("t", el("sub", { text: "tree" }));
      else if (tok === "t_sieve") out.push("t", el("sub", { text: "sieve" }));
      else out.push(tok);
      last = m.index + tok.length;
    }
    if (last < text.length) out.push(text.slice(last));
    return out;
  }

  function renderRegimeCaption(node, regime) {
    if (!node || !regime) return;
    const info = REGIME_INFO[regime.id] || { caption: regime.label, asymmetricD4f: false };
    node.textContent = info.caption;
    node.classList.toggle("is-asymmetric", Boolean(info.asymmetricD4f));
  }

  function svgCopyIcon() {
    const ns = "http://www.w3.org/2000/svg";
    const svg = document.createElementNS(ns, "svg");
    svg.setAttribute("class", "copy-icon");
    svg.setAttribute("viewBox", "0 0 16 16");
    svg.setAttribute("fill", "none");
    svg.setAttribute("stroke", "currentColor");
    svg.setAttribute("stroke-width", "1.4");
    svg.setAttribute("aria-hidden", "true");
    const r1 = document.createElementNS(ns, "rect");
    r1.setAttribute("x", "5.5");
    r1.setAttribute("y", "5.5");
    r1.setAttribute("width", "8");
    r1.setAttribute("height", "8");
    const p1 = document.createElementNS(ns, "path");
    p1.setAttribute("d", "M3.5 10.5H2.5V2.5H10.5V3.5");
    svg.appendChild(r1);
    svg.appendChild(p1);
    return svg;
  }

  let toastTimer = null;
  function showToast(msg) {
    const t = $("#toast");
    t.textContent = msg;
    t.classList.add("visible");
    clearTimeout(toastTimer);
    toastTimer = setTimeout(() => t.classList.remove("visible"), 2200);
  }

  function copyText(text, label) {
    const done = () => showToast(label || "Copied to clipboard");
    if (navigator.clipboard && navigator.clipboard.writeText) {
      navigator.clipboard.writeText(text).then(done).catch(() => fallbackCopy(text, done));
    } else {
      fallbackCopy(text, done);
    }
  }

  function fallbackCopy(text, cb) {
    const ta = el("textarea", { style: "position:fixed;left:-9999px" });
    ta.value = text;
    document.body.appendChild(ta);
    ta.select();
    try {
      document.execCommand("copy");
    } catch (_) {}
    document.body.removeChild(ta);
    cb();
  }

  function fmtNum(v, digits = 1) {
    if (v === null || v === undefined || Number.isNaN(v)) return "—";
    return Number(v).toFixed(digits);
  }

  function fmtInt(v) {
    if (v === null || v === undefined) return "—";
    return Number(v).toLocaleString("en-US");
  }

  function fmtDelta(v) {
    if (v === null || v === undefined || Number.isNaN(v)) return "—";
    if (Math.abs(v) < 0.05) return "baseline";
    if (v < 0) return `−${Math.abs(v).toFixed(1)} b`;
    return `+${v.toFixed(1)} b`;
  }

  function pctOnSpectrum(bits) {
    const clamped = Math.max(SPECTRUM_MIN, Math.min(SPECTRUM_MAX, bits));
    return ((clamped - SPECTRUM_MIN) / (SPECTRUM_MAX - SPECTRUM_MIN)) * 100;
  }

  function activeRegime() {
    if (!state.standings) return null;
    return state.standings.regimes.find((r) => r.id === state.regimeId) || state.standings.regimes[0];
  }

  function getSchemeMeta(suiteId) {
    return (
      SCHEME_META[suiteId] || {
        title: suiteId,
        status: "Community Specification",
        shortDesc: `Tracked MSIS∞ scheme family (${suiteId})`,
        summary: `Parameter family loaded automatically from schemes/${suiteId}.toml.`,
        securityNote: "Evaluated uniformly across every registered attack solver in msis-estimate.",
        specFile: `schemes/${suiteId}.toml`,
        order: [],
      }
    );
  }

  function getTargetMeta(targetId, spec) {
    if (TARGET_META[targetId]) return TARGET_META[targetId];
    return {
      name: targetId,
      role: spec && spec.notes ? spec.notes : "MSIS∞ target",
      tier: "—",
      tierShort: "Custom parameter set",
      isFips: false,
    };
  }

  function getSolverMeta(modelId) {
    if (SOLVER_META[modelId]) return SOLVER_META[modelId];
    return {
      name: modelId,
      approach: "Registered Rust cost estimator",
      memory: "See solver implementation",
      basis: "See solver implementation",
      plainBrief: `Community-contributed attack estimator registered in msis-estimate under ID '${modelId}'.`,
      techNotes: "Evaluated automatically across every target in standings.json.",
      citation: "msis-bench EstimatorRegistry",
      sourcePath: "crates/msis-estimate/src/registry.rs",
    };
  }

  function rankRowEstimates(row) {
    const list = (row.estimates || []).filter((e) => e && typeof e.core_svp_bits === "number");
    return [...list].sort((a, b) => {
      const diff = a.core_svp_bits - b.core_svp_bits;
      if (Math.abs(diff) > 1e-6) return diff;
      if (a.model === SPEC_BASELINE_MODEL) return -1;
      if (b.model === SPEC_BASELINE_MODEL) return 1;
      return a.model.localeCompare(b.model);
    });
  }

  function analyzeRow(row) {
    const ranked = rankRowEstimates(row);
    const leader = ranked[0] || null;
    const specEst = ranked.find((e) => e.model === SPEC_BASELINE_MODEL) || null;
    const deltaVsSpec =
      leader && specEst ? leader.core_svp_bits - specEst.core_svp_bits : null;
    return { ranked, leader, specEst, deltaVsSpec };
  }

  function categoryForTarget(targetId, suiteId) {
    if (state.standings && state.standings.targets) {
      const found = state.standings.targets.find((t) => t.spec.id === targetId);
      if (found && found.spec && found.spec.category) return found.spec.category;
    }
    if (suiteId === "fips204") return "standard";
    if (suiteId === "threshold-mldsa") return "threshold";
    if (suiteId === "dilithium-r2") return "historical";
    return "signature";
  }

  function categoryLabel(cat) {
    return CATEGORY_LABELS[cat] || cat;
  }

  function categoryRank(cat) {
    const idx = CATEGORY_ORDER.indexOf(cat);
    return idx === -1 ? 99 : idx;
  }

  function orderedSuites(rows) {
    const suiteCats = new Map();
    for (const r of rows) {
      if (!suiteCats.has(r.suite)) {
        suiteCats.set(r.suite, categoryForTarget(r.target_id, r.suite));
      }
    }
    const present = Array.from(suiteCats.keys());
    return present.sort((a, b) => {
      const ca = categoryRank(suiteCats.get(a));
      const cb = categoryRank(suiteCats.get(b));
      if (ca !== cb) return ca - cb;
      const ia = SUITE_ORDER.indexOf(a);
      const ib = SUITE_ORDER.indexOf(b);
      if (ia !== -1 && ib !== -1) return ia - ib;
      if (ia !== -1) return -1;
      if (ib !== -1) return 1;
      return a.localeCompare(b);
    });
  }

  function sortRowsForSuite(suiteId, rows) {
    const order = getSchemeMeta(suiteId).order || [];
    return [...rows].sort((a, b) => {
      const ia = order.indexOf(a.target_id);
      const ib = order.indexOf(b.target_id);
      if (ia !== -1 && ib !== -1) return ia - ib;
      if (ia !== -1) return -1;
      if (ib !== -1) return 1;
      return a.target_id.localeCompare(b.target_id);
    });
  }

  function cliCommandFor(regime, targetId) {
    const d4fArg =
      regime.d4f === "standard-ducas18"
        ? "std"
        : regime.d4f === "conservative"
          ? "cons"
          : "none";
    const slackArg = regime.slack === "physical" ? "physical" : "1.0";
    const metricArg = regime.metric === "quantum-core-svp" ? " --metric quantum" : "";
    return `cargo run --release -p msis-cli -- estimate --spec schemes/ --filter ${targetId} --d4f ${d4fArg} --slack ${slackArg}${metricArg}`;
  }

  /* ---- ROUTING ---- */
  function parseHash() {
    const raw = (window.location.hash || "#standings").replace(/^#/, "");
    if (!raw || raw === "standings") return { view: "standings", param: null };
    if (raw === "schemes") return { view: "schemes", param: null };
    if (raw === "solvers") return { view: "solvers", param: null };
    if (raw === "challenges") return { view: "challenges", param: null };
    if (raw === "guide") return { view: "guide", param: null };
    if (raw.startsWith("scheme/")) return { view: "scheme", param: decodeURIComponent(raw.slice(7)) };
    if (raw.startsWith("target/")) return { view: "target", param: decodeURIComponent(raw.slice(7)) };
    if (raw.startsWith("solver/")) return { view: "solver", param: decodeURIComponent(raw.slice(7)) };
    return { view: "standings", param: null };
  }

  function navigateTo(hash) {
    if (window.location.hash !== hash) {
      window.location.hash = hash;
    } else {
      applyRoute();
    }
  }

  function applyRoute() {
    state.route = parseHash();
    const { view, param } = state.route;

    const sectionMap = {
      standings: "view-standings",
      schemes: "view-schemes",
      solvers: "view-solvers",
      challenges: "view-challenges",
      guide: "view-guide",
      scheme: "view-dossier",
      target: "view-dossier",
      solver: "view-dossier",
    };

    const navHighlight =
      view === "scheme" || view === "target"
        ? "schemes"
        : view === "solver"
          ? "solvers"
          : view;

    for (const sec of $$(".page-view")) {
      sec.classList.toggle("active", sec.id === sectionMap[view]);
    }
    for (const btn of $$(".nav-tab")) {
      const active = btn.dataset.nav === navHighlight;
      btn.classList.toggle("active", active);
      if (active) btn.setAttribute("aria-current", "page");
      else btn.removeAttribute("aria-current");
    }

    if (view === "standings") renderStandings();
    else if (view === "schemes") renderSchemesDirectory();
    else if (view === "solvers") renderSolversDirectory();
    else if (view === "challenges") renderChallenges();
    else if (view === "scheme") renderSchemeDossier(param);
    else if (view === "target") renderTargetDossier(param);
    else if (view === "solver") renderSolverDossier(param);

    window.scrollTo({ top: 0, behavior: "instant" });
  }

  /* ---- BRAUN PRECISION VERNIER DIAL ---- */
  function buildCompetitionDial(analysis, tall = false) {
    const { ranked, leader, specEst, deltaVsSpec } = analysis;
    const isShift = deltaVsSpec !== null && deltaVsSpec < -0.049;

    const tooltip = ranked
      .map((e, i) => `#${i + 1} ${e.model}: ${e.core_svp_bits.toFixed(1)} b`)
      .join(" | ");

    const track = el("div", {
      class: tall ? "dossier-track" : "dial-track",
      title: tooltip,
      role: "img",
      "aria-label": tooltip,
    });

    track.appendChild(el("span", { class: "dial-wire" }));

    for (const ref of NIST_REFS) {
      track.appendChild(
        el("span", {
          class: "dial-ref",
          style: `left:${pctOnSpectrum(ref.bits).toFixed(2)}%`,
        })
      );
    }

    if (ranked.length >= 2) {
      const minPct = pctOnSpectrum(ranked[0].core_svp_bits);
      const maxPct = pctOnSpectrum(ranked[ranked.length - 1].core_svp_bits);
      track.appendChild(
        el("span", {
          class: "dial-span",
          style: `left:${minPct.toFixed(2)}%;width:${Math.max(0, maxPct - minPct).toFixed(2)}%`,
        })
      );
    }

    if (leader && specEst && isShift) {
      const pLead = pctOnSpectrum(leader.core_svp_bits);
      const pSpec = pctOnSpectrum(specEst.core_svp_bits);
      const left = Math.min(pLead, pSpec);
      const width = Math.abs(pSpec - pLead);
      track.appendChild(
        el("span", {
          class: "dial-span is-shift",
          style: `left:${left.toFixed(2)}%;width:${width.toFixed(2)}%`,
        })
      );
    }

    for (const est of ranked) {
      if (leader && est.model === leader.model) continue;
      if (specEst && est.model === specEst.model) continue;
      track.appendChild(
        el("span", {
          class: "dial-dot-other",
          style: `left:${pctOnSpectrum(est.core_svp_bits).toFixed(2)}%`,
          title: `${est.model}: ${est.core_svp_bits.toFixed(1)} b`,
        })
      );
    }

    if (specEst) {
      track.appendChild(
        el("span", {
          class: "dial-tick-spec",
          style: `left:${pctOnSpectrum(specEst.core_svp_bits).toFixed(2)}%`,
          title: `Spec Baseline (${specEst.model}): ${specEst.core_svp_bits.toFixed(1)} b`,
        })
      );
    }

    if (leader) {
      track.appendChild(
        el("span", {
          class: isShift ? "dial-dot-leader is-shift" : "dial-dot-leader",
          style: `left:${pctOnSpectrum(leader.core_svp_bits).toFixed(2)}%`,
          title: `Leading Solver (${leader.model}): ${leader.core_svp_bits.toFixed(1)} b`,
        })
      );
    }

    return track;
  }

  function renderRegimeStrip(container, onPick) {
    if (!container || !state.standings) return;
    container.innerHTML = "";
    for (const reg of state.standings.regimes) {
      const info = REGIME_INFO[reg.id] || { short: reg.label };
      const active = reg.id === state.regimeId;
      container.appendChild(
        el("button", {
          type: "button",
          class: active ? "seg-btn active" : "seg-btn",
          "aria-pressed": active ? "true" : "false",
          text: info.short,
          title: info.caption || reg.label,
          onclick: () => {
            state.regimeId = reg.id;
            onPick();
          },
        })
      );
    }
  }

  /* ---- VIEW 1: STANDINGS ---- */
  function renderStandings() {
    if (!state.standings) return;
    const regime = activeRegime();
    const rInfo = REGIME_INFO[regime.id] || { tag: regime.label, caption: regime.label };

    renderRegimeStrip($("#regime-strip"), renderStandings);
    $("#summary-regime-tag").textContent = rInfo.tag;
    renderRegimeCaption($("#standings-regime-caption"), regime);

    const fipsRows = regime.rows.filter(
      (r) => r.suite === "fips204" && !HIDDEN_SECONDARY_TARGETS.has(r.target_id)
    );
    let bestShift = null;
    for (const r of fipsRows) {
      const a = analyzeRow(r);
      if (a.deltaVsSpec !== null && (!bestShift || a.deltaVsSpec < bestShift.delta)) {
        bestShift = { delta: a.deltaVsSpec, target: r.target_id, solver: a.leader.model };
      }
    }

    const sopShift = $("#sop-best-shift");
    sopShift.innerHTML = "";
    if (bestShift && bestShift.delta < -0.049) {
      sopShift.appendChild(el("span", { class: "val-shift", text: fmtDelta(bestShift.delta) }));
      sopShift.appendChild(document.createTextNode(" on "));
      sopShift.appendChild(
        el("a", { href: `#target/${encodeURIComponent(bestShift.target)}`, text: bestShift.target })
      );
      sopShift.appendChild(document.createTextNode(" ("));
      sopShift.appendChild(
        el("a", { href: `#solver/${encodeURIComponent(bestShift.solver)}`, text: bestShift.solver })
      );
      sopShift.appendChild(document.createTextNode(")"));
    } else {
      sopShift.textContent = "Spec baseline leads all FIPS targets";
    }

    const suitesCount = orderedSuites(regime.rows).length;
    const primaryCount = regime.rows.filter((r) => !HIDDEN_SECONDARY_TARGETS.has(r.target_id)).length;
    $("#sop-schemes").textContent = `${suitesCount} families, ${primaryCount} targets`;

    const estCount = (state.standings.model_ids || []).length;
    const solvedRungs = state.challenges ? state.challenges.solved_rungs : 1;
    const totalRungs = state.challenges ? state.challenges.total_rungs : 9;
    $("#sop-solvers").textContent = `${estCount} estimators, ${solvedRungs}/${totalRungs} challenges solved`;

    const visiblePool = regime.rows.filter(
      (r) => state.showAiVariants || !HIDDEN_SECONDARY_TARGETS.has(r.target_id)
    );
    renderCategoryStrip(visiblePool);

    const q = state.standingsSearch.trim().toLowerCase();
    const filtered = visiblePool.filter((r) => {
      if (
        state.categoryFilter !== "all" &&
        categoryForTarget(r.target_id, r.suite) !== state.categoryFilter
      ) {
        return false;
      }
      if (!q) return true;
      const a = analyzeRow(r);
      const tMeta = getTargetMeta(r.target_id);
      const hay = [
        r.target_id,
        r.suite,
        categoryForTarget(r.target_id, r.suite),
        tMeta.name,
        tMeta.role,
        tMeta.tier,
        a.leader ? a.leader.model : "",
      ]
        .join(" ")
        .toLowerCase();
      return hay.includes(q);
    });

    const tbody = $("#standings-tbody");
    tbody.innerHTML = "";
    if (!filtered.length) {
      tbody.appendChild(
        el("tr", {}, [el("td", { colspan: "6", class: "empty-cell", text: "No targets or solvers match your filter." })])
      );
      return;
    }

    const suites = orderedSuites(filtered);
    for (const suiteId of suites) {
      const sMeta = getSchemeMeta(suiteId);
      const groupRows = sortRowsForSuite(
        suiteId,
        filtered.filter((r) => r.suite === suiteId)
      );

      tbody.appendChild(
        el("tr", { class: "group-row" }, [
          el("td", { colspan: "6" }, [
            el("div", { class: "group-flex" }, [
              el("div", { class: "group-left" }, [
                el("a", {
                  class: "group-scheme-link",
                  href: `#scheme/${encodeURIComponent(suiteId)}`,
                  text: sMeta.title,
                }),
                el("span", { class: "group-desc", text: sMeta.shortDesc }),
              ]),
              el("a", {
                class: "group-action",
                href: `#scheme/${encodeURIComponent(suiteId)}`,
                text: "Details →",
              }),
            ]),
          ]),
        ])
      );

      for (const row of groupRows) {
        tbody.appendChild(buildStandingsRow(row));
      }
    }
  }

  function renderCategoryStrip(pool) {
    const strip = $("#category-strip");
    if (!strip) return;
    strip.innerHTML = "";
    const counts = new Map();
    for (const r of pool) {
      const cat = categoryForTarget(r.target_id, r.suite);
      counts.set(cat, (counts.get(cat) || 0) + 1);
    }
    const cats = Array.from(counts.keys()).sort((a, b) => categoryRank(a) - categoryRank(b));
    const buttons = [{ id: "all", label: "All", count: pool.length }].concat(
      cats.map((c) => ({ id: c, label: categoryLabel(c), count: counts.get(c) }))
    );

    if (state.categoryFilter !== "all" && !counts.has(state.categoryFilter)) {
      state.categoryFilter = "all";
    }

    for (const b of buttons) {
      const active = b.id === state.categoryFilter;
      strip.appendChild(
        el(
          "button",
          {
            type: "button",
            class: active ? "cat-btn active" : "cat-btn",
            "aria-pressed": active ? "true" : "false",
            onclick: () => {
              state.categoryFilter = b.id;
              renderStandings();
            },
          },
          [el("span", { text: b.label }), el("span", { class: "cat-count", text: String(b.count) })]
        )
      );
    }
  }

  function buildStandingsRow(row) {
    const info = state.standings.targets.find((t) => t.spec.id === row.target_id);
    const tMeta = getTargetMeta(row.target_id, info ? info.spec : null);
    const analysis = analyzeRow(row);
    const { leader, specEst, deltaVsSpec } = analysis;
    const isShift = deltaVsSpec !== null && deltaVsSpec < -0.049;

    const targetHref = `#target/${encodeURIComponent(row.target_id)}`;
    const tr = el("tr", {
      class: "data-row",
      tabindex: "0",
      onclick: (ev) => {
        if (ev.target.closest("a")) return;
        navigateTo(targetHref);
      },
      onkeydown: (ev) => {
        if (ev.key === "Enter" || ev.key === " ") {
          if (ev.target.closest("a")) return;
          ev.preventDefault();
          navigateTo(targetHref);
        }
      },
    });

    tr.appendChild(
      el("td", {}, [
        el("div", { class: "target-cell" }, [
          el("a", { class: "target-id-link", href: targetHref, text: row.target_id }),
          el("span", { class: "target-role", text: tMeta.role }),
        ]),
      ])
    );

    tr.appendChild(
      el("td", {}, [
        el("span", { class: "tier-tag", text: tMeta.tier }),
      ])
    );

    tr.appendChild(
      el("td", { class: "num" }, [
        el("span", {
          class: "best-bits",
          text: leader ? `${fmtNum(leader.core_svp_bits, 1)} b` : "—",
        }),
      ])
    );

    tr.appendChild(
      el("td", {}, [
        leader
          ? el("a", {
              class: "solver-link",
              href: `#solver/${encodeURIComponent(leader.model)}`,
              text: leader.model,
            })
          : el("span", { class: "val-muted", text: "—" }),
      ])
    );

    const deltaText = fmtDelta(deltaVsSpec);
    tr.appendChild(
      el("td", { class: "num" }, [
        el("div", { class: "delta-cell" }, [
          el("span", {
            class: isShift ? "delta-main val-shift" : "delta-main val-muted",
            text: deltaText,
          }),
          specEst
            ? el("span", { class: "delta-sub", text: `spec ${fmtNum(specEst.core_svp_bits, 1)}` })
            : null,
        ]),
      ])
    );

    tr.appendChild(
      el("td", { class: "dial-cell" }, [buildCompetitionDial(analysis, false)])
    );

    return tr;
  }

  /* ---- VIEW 2: SCHEMES DIRECTORY ---- */
  function renderSchemesDirectory() {
    if (!state.standings) return;
    const regime = activeRegime();
    const suites = orderedSuites(regime.rows);
    $("#schemes-meta").textContent = `${suites.length} scheme families, ${state.standings.targets.length} total targets`;

    const root = $("#schemes-directory");
    root.innerHTML = "";

    let lastCat = null;
    for (const suiteId of suites) {
      const sMeta = getSchemeMeta(suiteId);
      const rows = sortRowsForSuite(
        suiteId,
        regime.rows.filter((r) => r.suite === suiteId && !HIDDEN_SECONDARY_TARGETS.has(r.target_id))
      );
      const suiteCat = rows.length ? categoryForTarget(rows[0].target_id, suiteId) : "signature";
      if (suiteCat !== lastCat) {
        root.appendChild(el("div", { class: "category-section-head", text: categoryLabel(suiteCat) }));
        lastCat = suiteCat;
      }

      let strongest = null;
      for (const r of rows) {
        const a = analyzeRow(r);
        if (a.deltaVsSpec !== null && (!strongest || a.deltaVsSpec < strongest.delta)) {
          strongest = { delta: a.deltaVsSpec, target: r.target_id, solver: a.leader.model };
        }
      }

      const firstInfo = state.standings.targets.find((t) => t.spec.suite === suiteId);
      const qStr = firstInfo ? fmtInt(firstInfo.spec.q) : "—";
      const dStr = firstInfo && firstInfo.spec.kind.ring_dim ? String(firstInfo.spec.kind.ring_dim) : "—";

      const entry = el("article", { class: "scheme-entry" }, [
        el("div", { class: "scheme-entry-head" }, [
          el("h2", {}, [
            el("a", { href: `#scheme/${encodeURIComponent(suiteId)}`, text: sMeta.title }),
          ]),
          el("span", { class: "meta-inline", text: sMeta.status }),
        ]),
        el("div", { class: "scheme-entry-grid" }, [
          el("div", { class: "scheme-entry-copy" }, [
            el("p", {}, mathNodes(sMeta.summary)),
            el("p", {}, mathNodes(sMeta.securityNote)),
            el(
              "div",
              { class: "scheme-target-links" },
              rows.map((r) =>
                el("a", {
                  class: "target-chip-link",
                  href: `#target/${encodeURIComponent(r.target_id)}`,
                  text: r.target_id,
                })
              )
            ),
          ]),
          el("div", { class: "dossier-facts" }, [
            el("dl", { class: "facts-dl" }, [
              el("div", { class: "facts-row" }, [
                el("dt", { text: "Primary targets" }),
                el("dd", { text: String(rows.length) }),
              ]),
              el("div", { class: "facts-row" }, [
                el("dt", { text: "Ring and modulus" }),
                el("dd", { text: `d = ${dStr}, q = ${qStr}` }),
              ]),
              el("div", { class: "facts-row" }, [
                el("dt", { text: "Strongest shift" }),
                el("dd", {
                  class: strongest && strongest.delta < -0.049 ? "val-shift" : "val-muted",
                  text: strongest ? `${fmtDelta(strongest.delta)} (${strongest.target})` : "—",
                }),
              ]),
              el("div", { class: "facts-row" }, [
                el("dt", { text: "Specification" }),
                el("dd", {}, [el("code", { class: "code-inline", text: sMeta.specFile })]),
              ]),
            ]),
          ]),
        ]),
      ]);

      root.appendChild(entry);
    }
  }

  /* ---- VIEW 3: SOLVERS DIRECTORY ---- */
  function renderSolversDirectory() {
    if (!state.standings) return;
    const regime = activeRegime();
    renderRegimeStrip($("#solvers-regime-strip"), renderSolversDirectory);
    renderRegimeCaption($("#solvers-regime-caption"), regime);

    const primaryRows = regime.rows.filter((r) => !HIDDEN_SECONDARY_TARGETS.has(r.target_id));
    const modelIds = state.standings.model_ids || [];
    $("#solvers-meta").textContent = `${modelIds.length} registered estimators`;
    $("#solvers-regime-note").textContent = `${(REGIME_INFO[regime.id] || { tag: regime.label }).tag}, ${primaryRows.length} primary targets`;

    const stats = modelIds.map((id) => {
      let led = 0;
      let bestShift = null;
      for (const r of primaryRows) {
        const a = analyzeRow(r);
        if (a.leader && a.leader.model === id) led++;
        const est = a.ranked.find((e) => e.model === id);
        if (est && a.specEst) {
          const d = est.core_svp_bits - a.specEst.core_svp_bits;
          if (bestShift === null || d < bestShift) bestShift = d;
        }
      }
      return { id, led, bestShift, meta: getSolverMeta(id) };
    });

    stats.sort((a, b) => {
      if (b.led !== a.led) return b.led - a.led;
      const da = a.bestShift === null ? 999 : a.bestShift;
      const db = b.bestShift === null ? 999 : b.bestShift;
      return da - db;
    });

    const tbody = $("#solvers-tbody");
    tbody.innerHTML = "";
    for (const s of stats) {
      const href = `#solver/${encodeURIComponent(s.id)}`;
      const isShift = s.bestShift !== null && s.bestShift < -0.049;
      tbody.appendChild(
        el(
          "tr",
          {
            class: "data-row",
            tabindex: "0",
            onclick: (ev) => {
              if (ev.target.closest("a")) return;
              navigateTo(href);
            },
            onkeydown: (ev) => {
              if ((ev.key === "Enter" || ev.key === " ") && !ev.target.closest("a")) {
                ev.preventDefault();
                navigateTo(href);
              }
            },
          },
          [
            el("td", {}, [
              el("div", { class: "target-cell" }, [
                el("a", { class: "target-id-link", href, text: s.id }),
                el("span", { class: "target-role", text: s.meta.name }),
              ]),
            ]),
            el("td", { text: s.meta.approach }),
            el("td", {
              class: s.led > 0 ? "num val-shift" : "num val-muted",
              text: `${s.led} / ${primaryRows.length}`,
            }),
            el("td", {
              class: isShift ? "num val-shift" : "num val-muted",
              text: fmtDelta(s.bestShift),
            }),
            el("td", {}, mathNodes(s.meta.memory)),
            el("td", {}, [el("code", { class: "code-inline", text: s.meta.sourcePath.split("/").pop() })]),
          ]
        )
      );
    }
  }

  /* ---- VIEW 4A: SCHEME DETAIL ---- */
  function renderSchemeDossier(suiteId) {
    if (!state.standings) return;
    const regime = activeRegime();
    const sMeta = getSchemeMeta(suiteId);
    const rows = sortRowsForSuite(
      suiteId,
      regime.rows.filter((r) => r.suite === suiteId)
    );

    const root = $("#dossier-root");
    root.innerHTML = "";

    if (!rows.length) {
      root.appendChild(el("p", { text: `Unknown scheme '${suiteId}'.` }));
      return;
    }

    root.appendChild(
      el("nav", { class: "breadcrumb", "aria-label": "Breadcrumb" }, [
        el("a", { href: "#standings", text: "← Standings" }),
        el("span", { text: "/" }),
        el("a", { href: "#schemes", text: "Schemes" }),
        el("span", { text: "/" }),
        el("span", { text: sMeta.title }),
      ])
    );

    root.appendChild(
      el("header", { class: "dossier-header" }, [
        el("div", { class: "dossier-title-row" }, [
          el("h1", { text: sMeta.title }),
          el("span", { class: "dossier-id-stamp", text: suiteId }),
        ]),
      ])
    );

    const firstInfo = state.standings.targets.find((t) => t.spec.suite === suiteId);
    root.appendChild(
      el("div", { class: "dossier-brief-grid" }, [
        el("div", { class: "dossier-prose" }, [
          el("h2", { text: "Overview" }),
          el("p", {}, mathNodes(sMeta.summary)),
          el("p", {}, mathNodes(sMeta.securityNote)),
        ]),
        el("div", { class: "dossier-facts" }, [
          el("h2", { class: "facts-title", text: "Scheme profile" }),
          el("dl", { class: "facts-dl" }, [
            el("div", { class: "facts-row" }, [
              el("dt", { text: "Status" }),
              el("dd", { text: sMeta.status }),
            ]),
            el("div", { class: "facts-row" }, [
              el("dt", { text: "Tracked targets" }),
              el("dd", { text: String(rows.length) }),
            ]),
            el("div", { class: "facts-row" }, [
              el("dt", { text: "Modulus q" }),
              el("dd", { text: firstInfo ? fmtInt(firstInfo.spec.q) : "—" }),
            ]),
            el("div", { class: "facts-row" }, [
              el("dt", { text: "Specification" }),
              el("dd", {}, [el("code", { class: "code-inline", text: sMeta.specFile })]),
            ]),
          ]),
        ]),
      ])
    );

    const bar = el("div", { class: "control-bar" }, [
      el("div", { class: "seg-track", id: "dossier-regime-strip" }),
      el("span", { class: "meta-inline", text: (REGIME_INFO[regime.id] || { tag: regime.label }).tag }),
    ]);
    root.appendChild(bar);
    renderRegimeStrip(bar.querySelector("#dossier-regime-strip"), () => renderSchemeDossier(suiteId));

    const cap = el("p", { class: "regime-caption" });
    renderRegimeCaption(cap, regime);
    root.appendChild(cap);

    const table = el("table", { class: "data-table" }, [
      el("thead", {}, [
        el("tr", {}, [
          el("th", { text: "Target" }),
          el("th", { text: "NIST Tier" }),
          el("th", { class: "num", text: "Best Attack" }),
          el("th", { text: "Leading Solver" }),
          el("th", { class: "num", text: "vs. Spec" }),
          el("th", { class: "col-dial" }, [
            el("div", { class: "dial-head" }, [
              el("span", { text: "Core-SVP Scale (bits)" }),
              el(
                "div",
                { class: "axis-scale", "aria-hidden": "true" },
                NIST_REFS.map((r) =>
                  el("span", {
                    class: "axis-mark",
                    style: `left:${pctOnSpectrum(r.bits).toFixed(2)}%`,
                  }, [r.label + " ", el("small", { text: r.tier })])
                )
              ),
            ]),
          ]),
        ]),
      ]),
      el("tbody", {}, rows.map((r) => buildStandingsRow(r))),
    ]);

    root.appendChild(el("div", { class: "surface-panel" }, [el("div", { class: "table-scroll" }, [table])]));
  }

  /* ---- VIEW 4B: TARGET DETAIL ---- */
  function renderTargetDossier(targetId) {
    if (!state.standings) return;
    const regime = activeRegime();
    const row = regime.rows.find((r) => r.target_id === targetId);
    const info = state.standings.targets.find((t) => t.spec.id === targetId);

    const root = $("#dossier-root");
    root.innerHTML = "";

    if (!row || !info) {
      root.appendChild(el("p", { text: `Unknown target '${targetId}'.` }));
      return;
    }

    const sMeta = getSchemeMeta(row.suite);
    const tMeta = getTargetMeta(targetId, info.spec);
    const analysis = analyzeRow(row);
    const { ranked, leader, specEst, deltaVsSpec } = analysis;
    const isShift = deltaVsSpec !== null && deltaVsSpec < -0.049;

    root.appendChild(
      el("nav", { class: "breadcrumb", "aria-label": "Breadcrumb" }, [
        el("a", { href: "#standings", text: "← Standings" }),
        el("span", { text: "/" }),
        el("a", { href: `#scheme/${encodeURIComponent(row.suite)}`, text: sMeta.title }),
        el("span", { text: "/" }),
        el("span", { text: targetId }),
      ])
    );

    root.appendChild(
      el("header", { class: "dossier-header" }, [
        el("div", { class: "dossier-title-row" }, [
          el("h1", { text: tMeta.name }),
          el("span", { class: "dossier-id-stamp", text: targetId }),
        ]),
      ])
    );

    const bar = el("div", { class: "control-bar" }, [
      el("div", { class: "seg-track", id: "target-regime-strip" }),
      el("span", { class: "meta-inline", text: (REGIME_INFO[regime.id] || { tag: regime.label }).tag }),
    ]);
    root.appendChild(bar);
    renderRegimeStrip(bar.querySelector("#target-regime-strip"), () => renderTargetDossier(targetId));

    const targetCap = el("p", { class: "regime-caption" });
    renderRegimeCaption(targetCap, regime);
    root.appendChild(targetCap);

    const regTag = (REGIME_INFO[regime.id] || { tag: regime.label }).tag;
    let leadSentence;
    if (leader && specEst) {
      if (isShift) {
        leadSentence = `Under ${regTag}, ${leader.model} gives the lowest cost at ${fmtNum(leader.core_svp_bits, 1)} Core-SVP bits (${fmtDelta(deltaVsSpec)} below the ${fmtNum(specEst.core_svp_bits, 1)}-bit spec baseline).`;
      } else if (leader.model === specEst.model) {
        leadSentence = `Under ${regTag}, the published spec baseline (${specEst.model}) gives the lowest cost at ${fmtNum(specEst.core_svp_bits, 1)} Core-SVP bits; no competing solver improves on it.`;
      } else {
        leadSentence = `Under ${regTag}, ${leader.model} and the spec baseline (${specEst.model}) tie within 0.05 bits at ${fmtNum(leader.core_svp_bits, 1)} Core-SVP bits.`;
      }
      if (REGIME_INFO[regime.id] && REGIME_INFO[regime.id].asymmetricD4f) {
        leadSentence += " Note: D4f is credited to the Split-Sieve and Coprime-Code estimators; le-zgsa and dilithium-rand remain at zero-D4f.";
      }
    } else {
      leadSentence = `Evaluated across ${ranked.length} competing Rust estimators.`;
    }

    const rolePhrase = tMeta.role.charAt(0).toLowerCase() + tMeta.role.slice(1);
    const safetySentence = tMeta.isFips
      ? `This target models ${rolePhrase} for ${sMeta.title} (${tMeta.tierShort}). Because Core-SVP omits concrete gate counts and large-RAM access overheads, NIST's concrete security category remains intact.`
      : `This target models ${rolePhrase} in ${sMeta.title} (${tMeta.tierShort}), with q-barrier parameters ρ₂ = ${fmtNum(info.qbarrier.rho_2, 2)}, ρ₄ = ${fmtNum(info.qbarrier.rho_4, 2)}, β_q = ${info.qbarrier.beta_q}.`;

    root.appendChild(
      el("div", { class: "dossier-brief-grid" }, [
        el("div", { class: "dossier-prose" }, [
          el("h2", { text: "Security assessment" }),
          el("p", {}, mathNodes(leadSentence)),
          el("p", {}, mathNodes(safetySentence)),
        ]),
        el("div", { class: "dossier-facts" }, [
          el("h2", { class: "facts-title", text: "Current record" }),
          el("dl", { class: "facts-dl" }, [
            el("div", { class: "facts-row" }, [
              el("dt", { text: "Security tier" }),
              el("dd", { text: tMeta.tierShort }),
            ]),
            el("div", { class: "facts-row" }, [
              el("dt", { text: "Best known attack" }),
              el("dd", { text: leader ? `${fmtNum(leader.core_svp_bits, 1)} b` : "—" }),
            ]),
            el("div", { class: "facts-row" }, [
              el("dt", { text: "Leading solver" }),
              el("dd", {}, [
                leader
                  ? el("a", { href: `#solver/${encodeURIComponent(leader.model)}`, text: leader.model })
                  : document.createTextNode("—"),
              ]),
            ]),
            el("div", { class: "facts-row" }, [
              el("dt", { text: "vs. Spec baseline" }),
              el("dd", {
                class: isShift ? "val-shift" : "val-muted",
                text: fmtDelta(deltaVsSpec),
              }),
            ]),
          ]),
        ]),
      ])
    );

    const specBox = el("div", { class: "dossier-dial-box" }, [
      el("div", { class: "dossier-dial-head" }, [
        el("strong", { text: "Head-to-Head Core-SVP Scale (88–304 bits)" }),
        el("span", { class: "meta-inline", text: `${ranked.length} competing solvers plotted against NIST 128, 192, 256 b marks` }),
      ]),
      el(
        "div",
        { class: "dossier-axis-wrap", "aria-hidden": "true" },
        NIST_REFS.map((r) =>
          el("span", {
            class: "axis-mark",
            style: `left:${pctOnSpectrum(r.bits).toFixed(2)}%`,
          }, [r.label + " ", el("small", { text: r.tier })])
        )
      ),
      buildCompetitionDial(analysis, true),
    ]);
    root.appendChild(specBox);

    const rankRows = ranked.map((est, idx) => {
      const d = specEst ? est.core_svp_bits - specEst.core_svp_bits : null;
      const isBetter = d !== null && d < -0.049;
      return el("tr", {}, [
        el("td", {}, [
          el("span", {
            class: idx === 0 ? "rank-num is-first" : "rank-num",
            text: `#${idx + 1}`,
          }),
        ]),
        el("td", {}, [
          el("a", {
            class: "solver-link",
            href: `#solver/${encodeURIComponent(est.model)}`,
            text: est.model,
          }),
        ]),
        el("td", { class: "num", text: `${fmtNum(est.core_svp_bits, 2)} b` }),
        el("td", { class: "num", text: `${fmtNum(est.ram_bits, 1)} b` }),
        el("td", {
          class: isBetter ? "num val-shift" : "num val-muted",
          text: fmtDelta(d),
        }),
        el("td", { class: "num", text: String(est.beta) }),
        el("td", { class: "num", text: String(est.k1) }),
        el("td", { class: "val-muted", text: est.notes || "—" }),
      ]);
    });

    root.appendChild(
      el("div", { class: "dossier-section" }, [
        el("h2", { text: "Competing solvers ranked strongest to weakest" }),
        el("div", { class: "surface-panel" }, [
          el("div", { class: "table-scroll" }, [
            el("table", { class: "data-table compact-table" }, [
              el("thead", {}, [
                el("tr", {}, [
                  el("th", { text: "Rank" }),
                  el("th", { text: "Solver" }),
                  el("th", { class: "num", text: "Core-SVP" }),
                  el("th", { class: "num", text: "RAM" }),
                  el("th", { class: "num", text: "vs. Spec" }),
                  el("th", { class: "num", text: "β" }),
                  el("th", { class: "num", text: "k₁" }),
                  el("th", { text: "Operating point" }),
                ]),
              ]),
              el("tbody", {}, rankRows),
            ]),
          ]),
        ]),
      ])
    );

    const sp = info.spec;
    const qb = info.qbarrier;
    const algebra =
      sp.kind.type === "negacyclic-module"
        ? `R_q = Z_q[X]/(X^${sp.kind.ring_dim} + 1), k = ${sp.kind.k}, ℓ = ${sp.kind.l}`
        : `Z_q unstructured, n = ${sp.kind.n}, m = ${sp.kind.m}`;
    const bound =
      sp.bound.type === "symmetric"
        ? `s = ${fmtInt(sp.bound.s)}`
        : `s_z = ${fmtInt(sp.bound.s_z)}, s_r = ${fmtInt(sp.bound.s_r)}`;

    const cmd = cliCommandFor(regime, targetId);

    root.appendChild(
      el("div", { class: "dossier-section" }, [
        el("h2", { text: "Lattice specification and reproducibility" }),
        el("div", { class: "spec-grid" }, [
          el("table", { class: "kv-table" }, [
            el("tbody", {}, [
              el("tr", {}, [el("th", { text: "Algebra" }), el("td", {}, mathNodes(algebra))]),
              el("tr", {}, [el("th", { text: "Modulus q" }), el("td", { text: fmtInt(sp.q) })]),
              el("tr", {}, [el("th", {}, mathNodes("ℓ∞ bound")), el("td", {}, mathNodes(bound))]),
              el("tr", {}, [el("th", { text: "Dimensions (n, m)" }), el("td", { text: `${fmtInt(qb.n)}, ${fmtInt(qb.m)}` })]),
              el("tr", {}, [el("th", { text: "Source" }), el("td", { text: sp.source })]),
            ]),
          ]),
          el("table", { class: "kv-table" }, [
            el("tbody", {}, [
              el("tr", {}, [el("th", {}, mathNodes("q-barrier ratio ρ₂")), el("td", { text: fmtNum(qb.rho_2, 3) })]),
              el("tr", {}, [el("th", {}, mathNodes("ρ₄")), el("td", { text: fmtNum(qb.rho_4, 3) })]),
              el("tr", {}, [el("th", {}, mathNodes("q-plateau β_q")), el("td", { text: String(qb.beta_q) })]),
              el("tr", {}, [el("th", {}, mathNodes("log₂ E[solutions]")), el("td", { text: fmtNum(qb.log2_expected_solutions, 1) })]),
              el("tr", {}, [el("th", { text: "Notes" }), el("td", {}, mathNodes(sp.notes || "—"))]),
            ]),
          ]),
        ]),
        el("div", { class: "cli-box" }, [
          el("code", { text: cmd }),
          el(
            "button",
            {
              type: "button",
              class: "action-btn",
              onclick: () => copyText(cmd, `Copied CLI command for ${targetId}`),
            },
            [svgCopyIcon(), "Copy CLI"]
          ),
        ]),
      ])
    );
  }

  /* ---- VIEW 4C: SOLVER DETAIL ---- */
  function renderSolverDossier(solverId) {
    if (!state.standings) return;
    const regime = activeRegime();
    const sMeta = getSolverMeta(solverId);

    const root = $("#dossier-root");
    root.innerHTML = "";

    const primaryRows = regime.rows.filter((r) => !HIDDEN_SECONDARY_TARGETS.has(r.target_id));
    const entries = [];
    let ledCount = 0;
    let bestGain = null;

    for (const suiteId of orderedSuites(primaryRows)) {
      const group = sortRowsForSuite(
        suiteId,
        primaryRows.filter((r) => r.suite === suiteId)
      );
      for (const row of group) {
        const a = analyzeRow(row);
        const rankIdx = a.ranked.findIndex((e) => e.model === solverId);
        if (rankIdx === -1) continue;
        const est = a.ranked[rankIdx];
        if (rankIdx === 0) ledCount++;
        const delta = a.specEst ? est.core_svp_bits - a.specEst.core_svp_bits : null;
        if (delta !== null && (bestGain === null || delta < bestGain)) bestGain = delta;
        entries.push({ row, est, rank: rankIdx + 1, total: a.ranked.length, delta });
      }
    }

    root.appendChild(
      el("nav", { class: "breadcrumb", "aria-label": "Breadcrumb" }, [
        el("a", { href: "#standings", text: "← Standings" }),
        el("span", { text: "/" }),
        el("a", { href: "#solvers", text: "Solvers" }),
        el("span", { text: "/" }),
        el("span", { text: solverId }),
      ])
    );

    root.appendChild(
      el("header", { class: "dossier-header" }, [
        el("div", { class: "dossier-title-row" }, [
          el("h1", { text: sMeta.name }),
          el("span", { class: "dossier-id-stamp", text: solverId }),
        ]),
      ])
    );

    const bar = el("div", { class: "control-bar" }, [
      el("div", { class: "seg-track", id: "solver-regime-strip" }),
      el("span", { class: "meta-inline", text: (REGIME_INFO[regime.id] || { tag: regime.label }).tag }),
    ]);
    root.appendChild(bar);
    renderRegimeStrip(bar.querySelector("#solver-regime-strip"), () => renderSolverDossier(solverId));

    const solverCap = el("p", { class: "regime-caption" });
    renderRegimeCaption(solverCap, regime);
    root.appendChild(solverCap);

    root.appendChild(
      el("div", { class: "dossier-brief-grid" }, [
        el("div", { class: "dossier-prose" }, [
          el("h2", { text: "How this solver works" }),
          el("p", {}, mathNodes(sMeta.plainBrief)),
          el("p", {}, mathNodes(sMeta.techNotes)),
        ]),
        el("div", { class: "dossier-facts" }, [
          el("h2", { class: "facts-title", text: "Solver profile" }),
          el("dl", { class: "facts-dl" }, [
            el("div", { class: "facts-row" }, [
              el("dt", { text: "Targets led (#1)" }),
              el("dd", { class: ledCount > 0 ? "val-shift" : "", text: `${ledCount} / ${entries.length}` }),
            ]),
            el("div", { class: "facts-row" }, [
              el("dt", { text: "Best shift vs. spec" }),
              el("dd", {
                class: bestGain !== null && bestGain < -0.049 ? "val-shift" : "val-muted",
                text: fmtDelta(bestGain),
              }),
            ]),
            el("div", { class: "facts-row" }, [
              el("dt", { text: "Memory model" }),
              el("dd", {}, mathNodes(sMeta.memory)),
            ]),
            el("div", { class: "facts-row" }, [
              el("dt", { text: "Basis strategy" }),
              el("dd", {}, mathNodes(sMeta.basis)),
            ]),
            el("div", { class: "facts-row" }, [
              el("dt", { text: "Implementation" }),
              el("dd", {}, [el("code", { class: "code-inline", text: sMeta.sourcePath })]),
            ]),
          ]),
        ]),
      ])
    );

    const scoreRows = entries.map(({ row, est, rank, total, delta }) => {
      const tMeta = getTargetMeta(row.target_id);
      const isBetter = delta !== null && delta < -0.049;
      return el("tr", {}, [
        el("td", {}, [
          el("a", {
            class: "target-id-link",
            href: `#target/${encodeURIComponent(row.target_id)}`,
            text: row.target_id,
          }),
        ]),
        el("td", { text: tMeta.tier }),
        el("td", {}, [
          el("span", {
            class: rank === 1 ? "rank-num is-first" : "rank-num",
            text: `#${rank} / ${total}`,
          }),
        ]),
        el("td", { class: "num", text: `${fmtNum(est.core_svp_bits, 1)} b` }),
        el("td", { class: "num", text: `${fmtNum(est.ram_bits, 1)} b` }),
        el("td", {
          class: isBetter ? "num val-shift" : "num val-muted",
          text: fmtDelta(delta),
        }),
        el("td", { class: "num", text: String(est.beta) }),
        el("td", { class: "num", text: String(est.k1) }),
        el("td", { class: "val-muted", text: est.notes || "—" }),
      ]);
    });

    root.appendChild(
      el("div", { class: "dossier-section" }, [
        el("h2", { text: `Scoreboard across ${entries.length} primary targets` }),
        el("div", { class: "surface-panel" }, [
          el("div", { class: "table-scroll" }, [
            el("table", { class: "data-table compact-table" }, [
              el("thead", {}, [
                el("tr", {}, [
                  el("th", { text: "Target" }),
                  el("th", { text: "Tier" }),
                  el("th", { text: "Rank" }),
                  el("th", { class: "num", text: "Core-SVP" }),
                  el("th", { class: "num", text: "RAM" }),
                  el("th", { class: "num", text: "vs. Spec" }),
                  el("th", { class: "num", text: "β" }),
                  el("th", { class: "num", text: "k₁" }),
                  el("th", { text: "Operating point" }),
                ]),
              ]),
              el("tbody", {}, scoreRows),
            ]),
          ]),
        ]),
        el("p", { class: "table-footnote" }, [
          "Reference: ",
          sMeta.citationUrl
            ? el("a", {
                href: sMeta.citationUrl,
                target: "_blank",
                rel: "noopener",
                text: sMeta.citation,
              })
            : document.createTextNode(sMeta.citation),
          ".",
        ]),
      ])
    );
  }

  /* ---- VIEW 5: CHALLENGES ---- */
  function renderTrackStrip() {
    const strip = $("#track-strip");
    strip.innerHTML = "";
    const tracks = [
      { id: "all", label: "All Tracks (9)" },
      { id: "challenge-q257", label: "Track A, q = 257 (5)" },
      { id: "challenge-mldsa-q", label: "Track B, q = 8,380,417 (4)" },
    ];
    for (const t of tracks) {
      const active = t.id === state.challengeTrack;
      strip.appendChild(
        el("button", {
          type: "button",
          class: active ? "seg-btn active" : "seg-btn",
          "aria-pressed": active ? "true" : "false",
          text: t.label,
          onclick: () => {
            state.challengeTrack = t.id;
            renderTrackStrip();
            renderChallenges();
          },
        })
      );
    }
  }

  function renderChallenges() {
    if (!state.challenges) return;
    const ch = state.challenges;
    $("#challenges-meta").textContent = `${ch.solved_rungs}/${ch.total_rungs} solved, ${ch.total_verified_submissions} verified submission${ch.total_verified_submissions === 1 ? "" : "s"}`;
    renderTrackStrip();

    const rungs = ch.rungs.filter((r) => {
      if (state.challengeTrack !== "all" && r.spec.suite !== state.challengeTrack) return false;
      if (state.challengeStatus === "solved" && !r.solved) return false;
      if (state.challengeStatus === "open" && r.solved) return false;
      return true;
    });

    const tbody = $("#challenges-tbody");
    tbody.innerHTML = "";

    if (!rungs.length) {
      tbody.appendChild(
        el("tr", {}, [el("td", { colspan: "12", class: "empty-cell", text: "No challenge rungs match the selected filters." })])
      );
    } else {
      const tracks = ["challenge-q257", "challenge-mldsa-q"].filter((tid) =>
        rungs.some((r) => r.spec.suite === tid)
      );
      const trackInfo = {
        "challenge-q257": {
          title: "Track A (q = 257, d = 16, s = 56)",
          sub: "Compact-modulus ladder for fast solver iteration",
        },
        "challenge-mldsa-q": {
          title: "Track B (q = 8,380,417, d ∈ {32, 64, 128}, s = 1,048,576)",
          sub: "FIPS 204 modulus and SUF ratio (s ≈ q/8) at scaled ring dimensions",
        },
      };

      for (const tid of tracks) {
        const tm = trackInfo[tid];
        tbody.appendChild(
          el("tr", { class: "group-row" }, [
            el("td", { colspan: "12" }, [
              el("div", { class: "group-flex" }, [
                el("div", { class: "group-left" }, [
                  el("strong", { text: tm.title }),
                  el("span", { class: "group-desc", text: tm.sub }),
                ]),
              ]),
            ]),
          ])
        );

        for (const r of rungs.filter((x) => x.spec.suite === tid)) {
          const rec = r.best_record;
          const ringDim = r.spec.kind && r.spec.kind.ring_dim ? String(r.spec.kind.ring_dim) : "—";
          const exportCmd = r.export_command.replace(/^msis-bench\s+/, "cargo run --release -p msis-cli -- ");
          const statusCell = r.solved
            ? el("span", { class: "status-cell" }, [el("span", { class: "led-ok", "aria-hidden": "true" }), "Solved"])
            : el("span", { class: "status-cell val-muted" }, [el("span", { class: "led-open", "aria-hidden": "true" }), "Open"]);

          const solverCell = rec
            ? el("span", {}, [
                el("strong", { text: rec.solver }),
                ", ",
                el("span", { class: "val-muted", text: rec.author }),
              ])
            : el("span", { class: "val-muted", text: "Unclaimed" });

          tbody.appendChild(
            el("tr", {}, [
              el("td", {}, [el("strong", { text: r.spec.id })]),
              el("td", { class: "num", text: ringDim }),
              el("td", { class: "num", text: `${r.qbarrier.n}, ${r.qbarrier.m}` }),
              el("td", { class: "num", text: fmtInt(r.spec.q) }),
              el("td", { class: "num", text: fmtInt(r.qbarrier.s_unified) }),
              el("td", { class: "num", text: `${fmtNum(r.qbarrier.rho_2, 2)} / ${fmtNum(r.qbarrier.rho_4, 2)}` }),
              el("td", { class: "num", text: String(r.qbarrier.beta_q) }),
              el("td", {}, [statusCell]),
              el("td", { class: rec ? "num" : "num val-muted", text: rec ? fmtInt(rec.achieved_linf) : "—" }),
              el("td", { class: "num", text: rec && rec.blocksize_used !== null ? String(rec.blocksize_used) : "—" }),
              el("td", {}, [solverCell]),
              el("td", {}, [
                el(
                  "button",
                  {
                    type: "button",
                    class: "action-btn",
                    title: `Copy FPLLL export command for ${r.spec.id}`,
                    onclick: () => copyText(exportCmd, `Copied export command for ${r.spec.id}`),
                  },
                  [svgCopyIcon(), "Copy"]
                ),
              ]),
            ])
          );
        }
      }
    }

    const subsBody = $("#submissions-tbody");
    subsBody.innerHTML = "";
    if (!ch.submissions || !ch.submissions.length) {
      subsBody.appendChild(
        el("tr", {}, [el("td", { colspan: "9", class: "empty-cell", text: "No verified submissions yet." })])
      );
      return;
    }

    for (const s of ch.submissions) {
      const shortName = s.filename.length > 26 ? `${s.filename.slice(0, 23)}…` : s.filename;
      subsBody.appendChild(
        el("tr", {}, [
          el("td", {}, [el("strong", { text: s.challenge_id })]),
          el("td", { title: s.filename, text: shortName }),
          el("td", { text: s.author }),
          el("td", { text: s.solver }),
          el("td", { class: "num", text: `${fmtInt(s.achieved_linf)} / ${fmtInt(s.target_s)}` }),
          el("td", { class: "num", text: s.blocksize_used !== null ? String(s.blocksize_used) : "—" }),
          el("td", { class: "num", text: s.wall_seconds !== null ? fmtNum(s.wall_seconds, 2) : "—" }),
          el("td", { class: "val-muted", title: s.vector_sha256, text: s.vector_sha256.slice(0, 10) }),
          el("td", { text: s.date }),
        ])
      );
    }
  }

  /* ---- INIT ---- */
  function wireControls() {
    for (const btn of $$(".nav-tab")) {
      btn.addEventListener("click", () => navigateTo(`#${btn.dataset.nav}`));
    }

    $("#toggle-ai-variants").addEventListener("change", (ev) => {
      state.showAiVariants = ev.target.checked;
      renderStandings();
    });

    $("#standings-search").addEventListener("input", (ev) => {
      state.standingsSearch = ev.target.value;
      renderStandings();
    });

    for (const btn of $$("#status-strip .seg-btn")) {
      btn.addEventListener("click", () => {
        state.challengeStatus = btn.dataset.status;
        for (const b of $$("#status-strip .seg-btn")) {
          const active = b === btn;
          b.classList.toggle("active", active);
          b.setAttribute("aria-pressed", active ? "true" : "false");
        }
        renderChallenges();
      });
    }

    for (const btn of $$(".toc-link")) {
      btn.addEventListener("click", () => {
        const target = document.getElementById(btn.dataset.jump);
        if (target) target.scrollIntoView({ behavior: "smooth", block: "start" });
      });
    }

    for (const btn of $$(".copy-cmd-btn")) {
      btn.addEventListener("click", () => {
        if (btn.dataset.copy) copyText(btn.dataset.copy, "Copied command");
      });
    }

    window.addEventListener("hashchange", applyRoute);
  }

  async function init() {
    wireControls();
    try {
      const [stRes, chRes] = await Promise.all([
        fetch("data/standings.json", { cache: "no-cache" }),
        fetch("data/challenges.json", { cache: "no-cache" }),
      ]);
      if (!stRes.ok || !chRes.ok) {
        throw new Error(`HTTP ${stRes.status} / ${chRes.status}`);
      }
      state.standings = await stRes.json();
      state.challenges = await chRes.json();

      const suites = orderedSuites(state.standings.regimes[0].rows);
      $("#count-schemes").textContent = String(suites.length);
      $("#count-solvers").textContent = String((state.standings.model_ids || []).length);
      $("#count-challenges").textContent = `${state.challenges.solved_rungs}/${state.challenges.total_rungs}`;

      applyRoute();
    } catch (err) {
      console.error(err);
      $("#standings-tbody").innerHTML = "";
      $("#standings-tbody").appendChild(
        el("tr", {}, [
          el("td", {
            colspan: "6",
            class: "empty-cell",
            text: `Failed to load benchmark data (${err.message}).`,
          }),
        ])
      );
    }
  }

  init();
})();
