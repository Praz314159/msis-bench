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
      shortDesc: "NIST's primary standardized post-quantum digital signature (TLS, code signing, PKI)",
      summary:
        "ML-DSA (Module-Lattice-Based Digital Signature Algorithm, formerly CRYSTALS-Dilithium) was finalized by NIST in August 2024 as FIPS 204. It is the primary post-quantum replacement for RSA and ECDSA signatures across web certificates, software supply chains, and government infrastructure.",
      securityNote:
        "ML-DSA ships in three parameter sets targeting NIST Security Categories 2 (ML-DSA-44), 3 (ML-DSA-65), and 5 (ML-DSA-87). Forgery resistance rests on infinity-norm Module-SIS (MSIS∞) over R_q = Z_q[X]/(X^256 + 1) with q = 8,380,417. Although multi-vector Split-Sieve solvers tighten Core-SVP estimates below the original randomized-basis design benchmark on ML-DSA-65 and ML-DSA-87, NIST's concrete security categories remain intact once gate and RAM-access overheads are counted.",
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
      shortDesc: "High-slack multi-party threshold signature parameterizations (s = ⌊q/6⌋, ⌊q/4⌋)",
      summary:
        "Threshold and multi-party variants of ML-DSA distribute a signing key across multiple servers or hardware modules so no single compromised party can forge a signature. Adding noise shares across participants enlarges the infinity-norm acceptance bound s.",
      securityNote:
        "Larger bounds (s ≈ q/6 or q/4) push these instances deeper into the q-barrier regime (higher ρ₂), making them a stress test for multi-vector lattice attacks that combine short sieve vectors instead of testing single candidates.",
      specFile: "schemes/threshold_mldsa.toml",
      order: ["thresh-mldsa-65-q6", "thresh-mldsa-65-q4", "thresh-mldsa-87-q6", "thresh-mldsa-87-q4"],
    },
    "dilithium-r2": {
      title: "CRYSTALS-Dilithium Round 2",
      status: "Historical NIST PQC Round 2 (2019)",
      shortDesc: "Historical Round 2 Table 1 parameter sets retained for comparison",
      summary:
        "Prior to standardization as FIPS 204, CRYSTALS-Dilithium evolved across three NIST competition rounds. Round 2 used slightly smaller module dimensions and wider rejection bounds before the Round 3 / FIPS 204 retuning.",
      securityNote:
        "Included as a historical benchmark so researchers and implementers can compare solver performance across both legacy Round 2 parameters and the finalized FIPS 204 standard.",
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
    "split-expanded": {
      name: "Split-Sieve (Expanded Memory)",
      approach: "Multi-vector collision tree on peeled q-plateau basis",
      memory: "Expanded sieve pool (M > 2^0.2075β)",
      basis: "Structured q-plateau (k₁ > 0)",
      plainBrief:
        "Splits the parity-check matrix into peeled modular rows and a reduced sublattice, runs a BKZ sieve, and combines multiple short vectors (L > 1) in an angularly pruned collision tree to cancel large coordinates. Allows a larger working memory budget than the leading sieve exponent while bounding total tree time below the BKZ sieve cost.",
      techNotes:
        "Optimizes over peeled coordinates k₁, BKZ blocksize β, tree fan-in L ∈ {2, 4, 8, 16}, and working pool size M subject to t_tree ≤ t_sieve. Uses zero ring rotations.",
      citation: "Ramakrishna (2026), Beyond the Randomized Basis: Split-Sieve Attacks on ML-DSA",
      sourcePath: "crates/msis-estimate/src/split_sieve.rs",
    },
    "split-strict-bdgl": {
      name: "Split-Sieve (Strict BDGL)",
      approach: "Multi-vector collision tree with spherical LSH",
      memory: "Strict sieve RAM (M ≤ 2^0.2075β)",
      basis: "Structured q-plateau (k₁ > 0)",
      plainBrief:
        "Runs the same peeled-coordinate Split-Sieve framework while keeping total memory strictly within the leading-exponent RAM of the BKZ sieve itself (no memory expansion). Uses BDGL spherical locality-sensitive hashing to accelerate angular pair-finding inside the merge tree.",
      techNotes:
        "Strict memory regime (M_ℓ ≤ 2^0.2075β) with BDGL spherical-cap bucketing at merge levels. Improves on the randomized-basis spec benchmark on ML-DSA-65 SUF and both ML-DSA-87 targets.",
      citation: "Ramakrishna (2026), Section 4–5 (Strict BDGL variant)",
      sourcePath: "crates/msis-estimate/src/split_sieve.rs",
    },
    "split-strict-passive": {
      name: "Split-Sieve (Strict Passive)",
      approach: "Multi-vector collision tree, passive pair filtering",
      memory: "Strict sieve RAM (M ≤ 2^0.2075β)",
      basis: "Structured q-plateau (k₁ > 0)",
      plainBrief:
        "The most conservative Split-Sieve solver: strictly bounded to leading-exponent sieve memory and using only passive angular filtering (no spherical LSH data structures). Demonstrates that combining sieve outputs lowers Core-SVP cost even under minimal algorithmic assumptions.",
      techNotes:
        "Strict passive merge tree (no spherical LSH overhead, M_ℓ ≤ 2^0.2075β). Directly validated end-to-end on scaled MSIS∞ challenges via PassiveSplitSieveSolver.",
      citation: "Ramakrishna (2026), Section 4–5 (Strict Passive variant)",
      sourcePath: "crates/msis-estimate/src/split_sieve.rs",
    },
    "dilithium-rand": {
      name: "Dilithium Randomized-Basis Baseline",
      approach: "Single-vector BKZ on rerandomized basis (L = 1)",
      memory: "Standard sieve RAM (2^0.2075β)",
      basis: "Rerandomized basis (k₁ = 0)",
      plainBrief:
        "The historical design-specification benchmark adopted by the CRYSTALS-Dilithium / ML-DSA authors. It rerandomizes the lattice basis to remove the leading q-vector plateau before running BKZ, then tests each output vector from the final sieve individually against the infinity-norm bound.",
      techNotes:
        "Matches the reference Dilithium Round 3 Appendix C.3 estimator (construct_BKZ_shape_randomized, k₁ = 0, L = 1). Serves as the Spec Baseline comparator across this benchmark.",
      citation: "Ducas et al., CRYSTALS-Dilithium Round 3 Specification, Appendix C.3",
      sourcePath: "crates/msis-estimate/src/baselines.rs",
    },
    "le-zgsa": {
      name: "Lattice Estimator (ZGSA)",
      approach: "Single-vector BKZ with q-plateau preserved (L = 1)",
      memory: "Standard sieve RAM (2^0.2075β)",
      basis: "Z-shaped GSA plateau (k₁ ≥ 0)",
      plainBrief:
        "Models standard single-vector BKZ lattice reduction while preserving the Z-shaped Gram-Schmidt profile (including leading q-vectors and trailing unit vectors), cross-checked directly against the community Lattice Estimator.",
      techNotes:
        "Cross-checked against Albrecht et al.'s Lattice Estimator (SIS.lattice with ZGSA profile). Optimal single-vector strategy when ρ₂ is small (such as ML-DSA-44 EUF).",
      citation: "Albrecht, Player & Scott, Lattice Estimator (SIS ZGSA)",
      sourcePath: "crates/msis-estimate/src/baselines.rs",
    },
  };

  const REGIME_INFO = {
    "classical-nod4f-nominal": {
      short: "Classical",
      tag: "Classical (Zero-D4f)",
      caption:
        "Classical Core-SVP (0.292β) with zero dimensions-for-free and nominal slack 1.0, matching the Dilithium specification's concrete estimate convention.",
    },
    "classical-nod4f-physical": {
      short: "Physical Slack",
      tag: "Classical, Slack √(4/3)",
      caption:
        "Classical Core-SVP (0.292β) accounting for physical sieve ball-boundary slack √(4/3) instead of unit-sphere idealization.",
    },
    "classical-d4f-cons-nominal": {
      short: "ZZQ26 D4f",
      tag: "Classical, ZZQ26 D4f",
      caption:
        "Classical Core-SVP crediting BKZ with conservative dimensions-for-free (Zhang–Zhou–Qu 2026 D4f convention).",
    },
    "classical-d4f-std-nominal": {
      short: "Ducas18 D4f",
      tag: "Classical, Ducas18 D4f",
      caption:
        "Classical Core-SVP crediting BKZ with standard asymptotic dimensions-for-free (Ducas 2018 convention).",
    },
    "quantum-nod4f-nominal": {
      short: "Quantum",
      tag: "Quantum (0.265β)",
      caption:
        "Quantum Core-SVP (0.265β, Grover-accelerated Laarhoven sieving) with zero dimensions-for-free and nominal slack 1.0.",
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
    return `msis-bench estimate --spec schemes/ --filter ${targetId} --d4f ${d4fArg} --slack ${slackArg}${metricArg}`;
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
    const chalSolved = state.challenges ? state.challenges.total_verified_submissions : 1;
    $("#sop-solvers").textContent = `${estCount} estimators, ${chalSolved} challenge solver`;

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
            el("p", { text: sMeta.summary }),
            el("p", { text: sMeta.securityNote }),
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
            el("td", { text: s.meta.memory }),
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
          el("p", { text: sMeta.summary }),
          el("p", { text: sMeta.securityNote }),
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

    const leadSentence =
      leader && specEst
        ? isShift
          ? `Under ${(REGIME_INFO[regime.id] || { tag: regime.label }).tag}, the strongest competing solver is ${leader.model} at ${fmtNum(leader.core_svp_bits, 1)} Core-SVP bits (${fmtDelta(deltaVsSpec)} below the published ${fmtNum(specEst.core_svp_bits, 1)}-bit spec baseline).`
          : `Under ${(REGIME_INFO[regime.id] || { tag: regime.label }).tag}, the published spec baseline (${specEst.model}) remains competitive at ${fmtNum(specEst.core_svp_bits, 1)} Core-SVP bits; ${leader.model} leads at ${fmtNum(leader.core_svp_bits, 1)} bits.`
        : `Evaluated across ${ranked.length} competing Rust estimators.`;

    const rolePhrase = tMeta.role.charAt(0).toLowerCase() + tMeta.role.slice(1);
    const safetySentence = tMeta.isFips
      ? `This target models ${rolePhrase} for ${sMeta.title} (${tMeta.tierShort}). Because Core-SVP omits concrete gate counts and large-RAM access overheads, NIST's concrete security category remains intact.`
      : `This target models ${rolePhrase} in the ${sMeta.title} family (${tMeta.tierShort}), providing a benchmark point inside the q-barrier regime (ρ₂ = ${fmtNum(info.qbarrier.rho_2, 2)}).`;

    root.appendChild(
      el("div", { class: "dossier-brief-grid" }, [
        el("div", { class: "dossier-prose" }, [
          el("h2", { text: "Security assessment" }),
          el("p", { text: leadSentence }),
          el("p", { text: safetySentence }),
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
              el("tr", {}, [el("th", { text: "Algebra" }), el("td", { text: algebra })]),
              el("tr", {}, [el("th", { text: "Modulus q" }), el("td", { text: fmtInt(sp.q) })]),
              el("tr", {}, [el("th", { text: "ℓ∞ bound" }), el("td", { text: bound })]),
              el("tr", {}, [el("th", { text: "Dimensions (n, m)" }), el("td", { text: `${fmtInt(qb.n)}, ${fmtInt(qb.m)}` })]),
              el("tr", {}, [el("th", { text: "Source" }), el("td", { text: sp.source })]),
            ]),
          ]),
          el("table", { class: "kv-table" }, [
            el("tbody", {}, [
              el("tr", {}, [el("th", { text: "q-barrier ratio ρ₂" }), el("td", { text: fmtNum(qb.rho_2, 3) })]),
              el("tr", {}, [el("th", { text: "ρ₄" }), el("td", { text: fmtNum(qb.rho_4, 3) })]),
              el("tr", {}, [el("th", { text: "q-plateau β_q" }), el("td", { text: String(qb.beta_q) })]),
              el("tr", {}, [el("th", { text: "log₂ E[solutions]" }), el("td", { text: fmtNum(qb.log2_expected_solutions, 1) })]),
              el("tr", {}, [el("th", { text: "Notes" }), el("td", { text: sp.notes || "—" })]),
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

    root.appendChild(
      el("div", { class: "dossier-brief-grid" }, [
        el("div", { class: "dossier-prose" }, [
          el("h2", { text: "How this solver works" }),
          el("p", { text: sMeta.plainBrief }),
          el("p", { text: sMeta.techNotes }),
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
              el("dd", { text: sMeta.memory }),
            ]),
            el("div", { class: "facts-row" }, [
              el("dt", { text: "Basis strategy" }),
              el("dd", { text: sMeta.basis }),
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
        el("p", { class: "table-footnote", text: `Reference: ${sMeta.citation}.` }),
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
        el("tr", {}, [el("td", { colspan: "11", class: "empty-cell", text: "No challenge rungs match the selected filters." })])
      );
    } else {
      const tracks = ["challenge-q257", "challenge-mldsa-q"].filter((tid) =>
        rungs.some((r) => r.spec.suite === tid)
      );
      const trackInfo = {
        "challenge-q257": { title: "Track A (q = 257, d = 16, s = 56)", sub: "Fast experimentation and Split-Sieve scaling" },
        "challenge-mldsa-q": { title: "Track B (q = 8,380,417, d = 16, s = 1,048,576)", sub: "FIPS 204 modulus scaled ladder (s ≈ q/8)" },
      };

      for (const tid of tracks) {
        const tm = trackInfo[tid];
        tbody.appendChild(
          el("tr", { class: "group-row" }, [
            el("td", { colspan: "11" }, [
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
                    onclick: () => copyText(r.export_command, `Copied export command for ${r.spec.id}`),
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
        fetch("data/standings.json"),
        fetch("data/challenges.json"),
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
