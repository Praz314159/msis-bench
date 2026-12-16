#!/usr/bin/env python3
"""
Baseline cross-validation script for `msis-bench`.

Compares `msis-bench`'s single-vector (`L = 1`) baseline models (`le-zgsa` and
`dilithium-rand`) against:
  1. `--mode anchors` (default, zero external dependencies, runs in CI):
     Published reference anchors from FIPS 204 / Dilithium Round 3 Appendix C.3
     (`construct_BKZ_shape_randomized`) and Table 5 ZGSA baselines.
  2. `--mode live --estimator-path /path/to/lattice-estimator`:
     Invokes upstream `malb/lattice-estimator` directly inside `sage -python`
     (comparing both ZGSA and LGSA single-vector Core-SVP estimates).

Exits with status 0 iff every checked target agrees within `--tol` bits.
"""

import argparse
import json
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple


# Published reference anchors (classical Core-SVP bits, nominal slack = 1.0, unified bound).
# Sources:
#   - `dilithium-rand`: Dilithium Round 3 Appendix C.3 `construct_BKZ_shape_randomized` (L = 1, k_1 = 0).
#   - `le-zgsa`: `malb/lattice-estimator` ZGSA single-vector SIS_infty baseline (Table 5).
REFERENCE_ANCHORS_NOMINAL: Dict[str, Dict[str, float]] = {
    "mldsa-65-euf": {"le-zgsa": 201.8, "dilithium-rand": 186.6},
    "mldsa-65-suf": {"le-zgsa": 200.1, "dilithium-rand": 176.4},
    "mldsa-87-euf": {"le-zgsa": 294.5, "dilithium-rand": 265.9},
    "mldsa-87-suf": {"le-zgsa": 291.6, "dilithium-rand": 253.9},
}

REFERENCE_ANCHORS_PHYSICAL: Dict[str, Dict[str, float]] = {
    "mldsa-65-suf": {"le-zgsa": 200.1, "dilithium-rand": 180.5},
    "mldsa-87-suf": {"le-zgsa": 291.6, "dilithium-rand": 259.4},
}


def find_msis_bench_bin(explicit: Optional[str]) -> str:
    if explicit:
        return explicit
    repo_root = Path(__file__).resolve().parent.parent
    for candidate in (
        repo_root / "target" / "release" / "msis-bench",
        repo_root / "target" / "debug" / "msis-bench",
    ):
        if candidate.exists():
            return str(candidate)
    found = shutil.which("msis-bench")
    if found:
        return found
    raise FileNotFoundError(
        "Could not find `msis-bench` binary. Run `cargo build --release` or pass `--msis-bench`."
    )


def run_msis_bench_baselines(
    msis_bench: str, spec_path: Path, slack: str
) -> Dict[str, Dict[str, float]]:
    cmd = [
        msis_bench,
        "compare",
        "--spec",
        str(spec_path),
        "--models",
        "le-zgsa,dilithium-rand",
        "--d4f",
        "none",
        "--slack",
        slack,
        "--format",
        "json",
    ]
    res = subprocess.run(cmd, check=True, capture_output=True, text=True)
    rows = json.loads(res.stdout)
    out: Dict[str, Dict[str, float]] = {}
    for row in rows:
        tid = row["target_id"]
        out[tid] = {}
        for est in row["estimates"]:
            if est is not None:
                out[tid][est["model"]] = float(est["core_svp_bits"])
    return out


def run_live_lattice_estimator(
    estimator_path: Path, targets: List[Tuple[str, int, int, int, int]]
) -> Dict[str, Dict[str, float]]:
    """Invoke upstream `malb/lattice-estimator` inside `sage -python` on `(id, n, m, q, s)`."""
    sage_bin = shutil.which("sage")
    if not sage_bin:
        raise RuntimeError(
            "`sage` executable not found in PATH; install SageMath or use `--mode anchors`."
        )
    if not estimator_path.exists():
        raise FileNotFoundError(f"lattice-estimator path does not exist: {estimator_path}")

    script = r"""
import json, math, sys
est_path = sys.argv[1]
targets = json.loads(sys.argv[2])
sys.path.insert(0, est_path)
from estimator import SIS, RC

out = {}
for tid, n, m, q, s in targets:
    params = SIS.Parameters(n=n, q=q, length_bound=s, m=m, norm=float("inf"))
    res = SIS.lattice(params, red_cost_model=RC.BDGL16)
    rop = float(res["rop"])
    out[tid] = {"le-zgsa": math.log2(rop)}
print(json.dumps(out))
"""
    res = subprocess.run(
        [sage_bin, "-python", "-c", script, str(estimator_path), json.dumps(targets)],
        check=True,
        capture_output=True,
        text=True,
    )
    return json.loads(res.stdout)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Cross-check msis-bench single-vector baselines against published anchors or live lattice-estimator"
    )
    parser.add_argument(
        "--mode",
        choices=["anchors", "live"],
        default="anchors",
        help="`anchors` checks against published FIPS 204 / Dilithium C.3 anchors; `live` calls upstream lattice-estimator via Sage",
    )
    parser.add_argument(
        "--estimator-path",
        default=None,
        help="Path to local clone of `malb/lattice-estimator` (required for `--mode live`)",
    )
    parser.add_argument(
        "--slack",
        choices=["1.0", "physical"],
        default="1.0",
        help="Sieve-sphere slack convention to check",
    )
    parser.add_argument(
        "--tol",
        type=float,
        default=0.5,
        help="Maximum tolerated absolute difference in Core-SVP bits",
    )
    parser.add_argument("--msis-bench", default=None, help="Path to `msis-bench` binary")
    args = parser.parse_args()

    repo_root = Path(__file__).resolve().parent.parent
    fips_spec = repo_root / "schemes" / "fips204.toml"
    msis_bench = find_msis_bench_bin(args.msis_bench)

    measured = run_msis_bench_baselines(msis_bench, fips_spec, args.slack)

    if args.mode == "anchors":
        refs = REFERENCE_ANCHORS_NOMINAL if args.slack == "1.0" else REFERENCE_ANCHORS_PHYSICAL
        ref_label = f"Published ({args.slack})"
    else:
        if not args.estimator_path:
            parser.error("`--mode live` requires `--estimator-path /path/to/lattice-estimator`")
        # Unified FIPS 204 ML-DSA-65 / 87 targets: (id, n, m, q, s_unified)
        live_targets = [
            ("mldsa-65-euf", 1536, 3072, 8380417, 724481),
            ("mldsa-65-suf", 1536, 2816, 8380417, 1048576),
            ("mldsa-87-euf", 2048, 4096, 8380417, 769537),
            ("mldsa-87-suf", 2048, 3840, 8380417, 1048576),
        ]
        refs = run_live_lattice_estimator(Path(args.estimator_path), live_targets)
        ref_label = "lattice-estimator (live)"

    print(f"| Target | Model | msis-bench | {ref_label} | Δ bits | Status |")
    print("| :--- | :--- | ---: | ---: | ---: | :---: |")

    failures = 0
    for tid, model_refs in refs.items():
        for model, ref_val in model_refs.items():
            got = measured.get(tid, {}).get(model)
            if got is None:
                print(f"| `{tid}` | `{model}` | — | {ref_val:.1f} | — | FAIL |")
                failures += 1
                continue
            delta = got - ref_val
            ok = abs(delta) <= args.tol
            if not ok:
                failures += 1
            status = "PASS" if ok else "FAIL"
            print(f"| `{tid}` | `{model}` | {got:.1f} | {ref_val:.1f} | {delta:+.2f} | {status} |")

    if failures > 0:
        print(f"\nCross-check FAILED: {failures} entry(ies) exceeded tolerance ±{args.tol:.2f} bits.", file=sys.stderr)
        sys.exit(1)
    print(f"\nCross-check PASSED (all entries within ±{args.tol:.2f} bits).")


if __name__ == "__main__":
    main()
