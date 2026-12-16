#!/usr/bin/env python3
"""
External solver & sieve-pool bridge for `msis-bench` supporting `fpylll`, `G6K`,
`flatter`, and a dependency-free `dry-run` self-test mode.

Workflows:
  1. Direct external reduction/sieving -> verifiable `Certificate` JSON.
  2. External Zone-2 sieve pool (`--row-split-k1 K1 --dump-pool pool.json`) ->
     hand off directly to Rust's multi-level Passive Split-Sieve combiner
     (`--rust-split-sieve` -> `msis-bench solve-pool`) and empirical angular
     subspace auditor (`--audit-pool` -> `msis-bench audit pool`).

Every emitted certificate file can be independently verified in exact 128-bit arithmetic:
    cargo run --release -p msis-cli -- verify <out.json>
"""

import argparse
import json
import math
import random
import shutil
import subprocess
import time
from pathlib import Path
from typing import Dict, List, Optional, Tuple


def mod_center(val: int, q: int) -> int:
    r = val % q
    if r > q // 2:
        r -= q
    return r


def center_vec(v: List[int], q: int) -> List[int]:
    return [mod_center(x, q) for x in v]


def is_nontrivial(v: List[int], q: int) -> bool:
    return any((x % q) != 0 for x in v)


def linf_norm(v: List[int]) -> int:
    return max((abs(x) for x in v), default=0)


def l2_norm(v: List[int]) -> float:
    return math.sqrt(sum(float(x) * float(x) for x in v))


def spec_dims(spec: dict) -> Tuple[int, int]:
    kind = spec["kind"]
    if kind["type"] == "negacyclic-module":
        d = kind["ring_dim"]
        return kind["k"] * d, (kind["k"] + kind["l"]) * d
    return kind["n"], kind["m"]


def spec_bounds(spec: dict) -> Tuple[int, int]:
    b = spec["bound"]
    if b["type"] == "asymmetric":
        return b["s_z"], b["s_r"]
    return b["s"], b["s"]


def check_bounds(v: List[int], spec: dict) -> bool:
    """Check uniform or asymmetric `(s_z, s_r)` bounds cleanly."""
    s_z, s_r = spec_bounds(spec)
    n, m = spec_dims(spec)
    systematic = spec.get("systematic", True)
    if systematic and s_z != s_r:
        a_cols = m - n
        for j, x in enumerate(v):
            b = s_z if j < a_cols else s_r
            if abs(x) > b:
                return False
        return True
    return linf_norm(v) <= s_r


def find_msis_bench_bin(explicit: Optional[str]) -> str:
    if explicit:
        return explicit
    repo_root = Path(__file__).resolve().parent.parent
    rel = repo_root / "target" / "release" / "msis-bench"
    if rel.exists():
        return str(rel)
    dbg = repo_root / "target" / "debug" / "msis-bench"
    if dbg.exists():
        return str(dbg)
    found = shutil.which("msis-bench")
    if found:
        return found
    raise FileNotFoundError(
        "Could not find `msis-bench` binary. Build it first with `cargo build --release` "
        "or pass `--msis-bench /path/to/msis-bench`."
    )


def export_challenge(
    msis_bench: str,
    challenge_id: Optional[str],
    spec_path: Optional[str],
    seed: Optional[int],
    peel_k1: int = 0,
) -> dict:
    cmd = [msis_bench, "export", "--format", "json", "--with-basis"]
    if challenge_id is not None:
        cmd.extend(["--id", challenge_id])
    if spec_path is not None:
        cmd.extend(["--spec", spec_path])
    if seed is not None:
        cmd.extend(["--seed", str(seed)])
    if peel_k1 > 0:
        cmd.extend(["--peel-k1", str(peel_k1)])
    res = subprocess.run(cmd, check=True, capture_output=True, text=True)
    return json.loads(res.stdout)


def lift_zone2_to_full(payload: dict, z2: List[int], k1: int) -> Tuple[List[int], List[int]]:
    """Compute Zone-1 residue `u = -A_1 * z2[:a_cols] mod q` and assemble full m-vector."""
    spec = payload["spec"]
    H = payload["parity_check_h"]
    n, m = spec_dims(spec)
    q = spec["q"]
    a_cols = m - n
    n2 = n - k1
    u = [(-sum(H[r][j] * z2[j] for j in range(a_cols))) % q for r in range(k1)]
    full = [0] * m
    for j in range(a_cols):
        full[j] = mod_center(z2[j], q)
    for r in range(k1):
        full[a_cols + r] = mod_center(u[r], q)
    for i in range(n2):
        full[a_cols + k1 + i] = mod_center(z2[a_cols + i], q)
    return u, full


def two_sum_zone1(
    payload: dict,
    z2_vectors: List[List[int]],
    k1: int,
    shifts: int = 8,
    seed: int = 42,
) -> Tuple[Optional[List[int]], int, float]:
    """Run randomized-shift optimal-bucket 2-sum collision search over Zone-2 short vectors."""
    spec = payload["spec"]
    q = spec["q"]
    _, s = spec_bounds(spec)
    rng = random.Random(seed)

    pool: List[Tuple[List[int], List[int]]] = []
    best_linf = 10**18
    best_vec: Optional[List[int]] = None

    for raw in z2_vectors:
        v = center_vec(raw, q)
        if not is_nontrivial(v, q):
            continue
        u, full = lift_zone2_to_full(payload, v, k1)
        li = linf_norm(full)
        if li > 0 and li < best_linf:
            best_linf = li
            best_vec = full
            if check_bounds(full, spec):
                return full, li, l2_norm(full)
        if linf_norm(v) <= int(math.ceil(0.95 * s)):
            pool.append((u, v))

    if len(pool) < 2:
        return (
            (best_vec if best_vec and check_bounds(best_vec, spec) else None),
            best_linf,
            (l2_norm(best_vec) if best_vec else float("inf")),
        )

    n_pool = len(pool)
    target_buckets = max(64.0, (n_pool * n_pool) / 2000.0)
    buckets = 2
    hash_coords = k1
    for b in range(min(8, max(2, q // max(1, s))), 1, -1):
        if (b**k1) <= target_buckets * 8.0:
            buckets = b
            hash_coords = k1
            break
    else:
        buckets = 2
        hash_coords = max(1, min(k1, int(math.log2(target_buckets))))

    for _ in range(shifts):
        delta = [rng.randrange(0, q) for _ in range(k1)]
        table: Dict[tuple, List[int]] = {}
        for idx, (u, _) in enumerate(pool):
            key = tuple(((u[r] + delta[r]) % q) * buckets // q for r in range(hash_coords))
            table.setdefault(key, []).append(idx)

        for ib, (ub, vb) in enumerate(pool):
            for negate, sgn in ((False, -1), (True, 1)):
                key = tuple(
                    ((((-ub[r] if negate else ub[r]) % q) + delta[r]) % q) * buckets // q
                    for r in range(hash_coords)
                )
                for ia in table.get(key, ())[:24]:
                    if ia >= ib:
                        continue
                    ua, va = pool[ia]
                    z1_li = max(abs(mod_center(ua[r] + sgn * ub[r], q)) for r in range(k1))
                    if z1_li >= best_linf and z1_li > s:
                        continue
                    z2_sum = [mod_center(va[c] + sgn * vb[c], q) for c in range(len(va))]
                    full = lift_zone2_to_full(payload, z2_sum, k1)[1]
                    if not is_nontrivial(full, q):
                        continue
                    li = linf_norm(full)
                    if li < best_linf:
                        best_linf = li
                        best_vec = full
                        if check_bounds(full, spec):
                            return full, li, l2_norm(full)

    solved = best_vec if (best_vec is not None and check_bounds(best_vec, spec)) else None
    return solved, best_linf, (l2_norm(best_vec) if best_vec else float("inf"))


def run_fpylll(basis: List[List[int]], beta: int) -> Tuple[List[List[int]], List[List[int]]]:
    try:
        from fpylll import BKZ, IntegerMatrix, LLL
    except ImportError as exc:
        raise RuntimeError(
            "`fpylll` is not installed in this Python environment. Install `fpylll` or use `--backend dry-run`."
        ) from exc

    A = IntegerMatrix.from_matrix(basis)
    LLL.reduction(A)
    if beta > 2:
        b = min(10, beta)
        while b <= beta:
            params = BKZ.Param(block_size=b, strategies=BKZ.DEFAULT_STRATEGY, max_loops=8)
            BKZ.reduction(A, params)
            if b == beta:
                break
            b = min(beta, b + 6)
    red = [[int(A[i, j]) for j in range(A.ncols)] for i in range(A.nrows)]
    return red, red


def run_g6k(
    basis: List[List[int]], beta: int, threads: int, max_pool: int
) -> Tuple[List[List[int]], List[List[int]]]:
    try:
        from fpylll import IntegerMatrix, LLL
        from g6k import Siever, SieverParams
        from g6k.algorithms.workout import workout
    except ImportError as exc:
        raise RuntimeError(
            "`g6k` (and `fpylll`) are required for `--backend g6k`. "
            "Install G6K or run `--backend fpylll` / `--backend dry-run`."
        ) from exc

    A = IntegerMatrix.from_matrix(basis)
    LLL.reduction(A)
    params = SieverParams(threads=threads)
    g6k = Siever(A, params)
    workout(g6k, None, 0, A.nrows, dim4free_min=max(0, A.nrows - beta))

    red_basis = [[int(A[i, j]) for j in range(A.ncols)] for i in range(A.nrows)]
    sieve_vecs: List[List[int]] = []
    with g6k.temp_params(saturation_ratio=0.5):
        for db_vec in list(g6k.itervalues())[:max_pool]:
            full = [0] * A.ncols
            for idx, coeff in enumerate(db_vec):
                if coeff:
                    row_idx = g6k.l + idx
                    for c in range(A.ncols):
                        full[c] += int(coeff) * int(A[row_idx, c])
            sieve_vecs.append(full)
    if not sieve_vecs:
        sieve_vecs = red_basis
    return red_basis, sieve_vecs


def run_flatter(basis: List[List[int]]) -> Tuple[List[List[int]], List[List[int]]]:
    flatter_bin = shutil.which("flatter")
    if not flatter_bin:
        raise RuntimeError("`flatter` binary not found in PATH.")
    fplll_str = "[" + "\n".join("[" + " ".join(str(x) for x in row) + "]" for row in basis) + "]\n"
    res = subprocess.run([flatter_bin], input=fplll_str, check=True, capture_output=True, text=True)
    rows: List[List[int]] = []
    for line in res.stdout.splitlines():
        line = line.strip().lstrip("[").rstrip("]").strip()
        if line:
            rows.append([int(tok) for tok in line.split()])
    return rows, rows


def write_external_pool(
    path: Path,
    spec: dict,
    k1: int,
    beta_sub: Optional[int],
    backend: str,
    reduced_basis: Optional[List[List[int]]],
    vectors: List[List[int]],
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    payload = {
        "spec": spec,
        "k1": k1,
        "beta_sub": beta_sub,
        "backend": backend,
        "reduced_basis": reduced_basis,
        "vectors": vectors,
    }
    path.write_text(json.dumps(payload, indent=2) + "\n")


def pool_path_for_seed(base_path: Path, seed: int, total_seeds: int) -> Path:
    if total_seeds <= 1:
        return base_path
    return base_path.with_name(f"{base_path.stem}_seed{seed}{base_path.suffix}")


def run_backend(
    payload: dict,
    backend: str,
    beta: int,
    row_split_k1: int,
    threads: int,
    max_pool: int,
    msis_bench: str,
    dump_pool_path: Optional[Path],
    rust_split_sieve: bool,
    audit_pool: bool,
) -> dict:
    spec = payload["spec"]
    q = spec["q"]
    t0 = time.perf_counter()

    basis = payload["zone2_basis"] if row_split_k1 > 0 else payload["qary_basis"]
    if backend == "dry-run":
        red_basis = basis
        vecs = basis
    elif backend == "fpylll":
        red_basis, vecs = run_fpylll(basis, beta)
    elif backend == "g6k":
        red_basis, vecs = run_g6k(basis, beta, threads, max_pool)
    elif backend == "flatter":
        red_basis, vecs = run_flatter(basis)
    else:
        raise ValueError(f"Unknown backend: {backend}")

    backend_tag = f"{backend}-b{beta}" if backend in ("fpylll", "g6k") else backend
    effective_pool_path = dump_pool_path
    if effective_pool_path is not None:
        write_external_pool(
            effective_pool_path,
            spec=spec,
            k1=row_split_k1,
            beta_sub=min(beta, len(red_basis)) if backend in ("fpylll", "g6k") else None,
            backend=backend_tag,
            reduced_basis=red_basis,
            vectors=vecs,
        )
        print(f"Wrote external sieve pool ({len(vecs)} vectors) to {effective_pool_path}")

    if audit_pool:
        if effective_pool_path is None:
            raise RuntimeError("`--audit-pool` requires `--dump-pool <path>`")
        subprocess.run(
            [msis_bench, "audit", "pool", "--pool", str(effective_pool_path)],
            check=True,
        )

    if rust_split_sieve:
        if effective_pool_path is None:
            raise RuntimeError("`--rust-split-sieve` requires `--dump-pool <path>`")
        cert_tmp = effective_pool_path.with_suffix(".rust_cert.json")
        subprocess.run(
            [
                msis_bench,
                "solve-pool",
                "--pool",
                str(effective_pool_path),
                "--k1",
                str(row_split_k1),
                "--out",
                str(cert_tmp),
            ],
            check=True,
        )
        rust_certs = json.loads(cert_tmp.read_text())
        cert_tmp.unlink(missing_ok=True)
        cert = rust_certs[0]
        cert["wall_ms"] = int((time.perf_counter() - t0) * 1000)
        return cert

    if row_split_k1 > 0 and backend != "dry-run":
        sol, best_linf, _ = two_sum_zone1(payload, vecs, row_split_k1)
        solver_name = f"{backend}-rs2-k{row_split_k1}"
    else:
        best_linf = 10**18
        best_vec: Optional[List[int]] = None
        for row in vecs:
            v = center_vec(row, q)
            if not is_nontrivial(v, q):
                continue
            li = linf_norm(v)
            if li < best_linf:
                best_linf = li
                best_vec = v
                if check_bounds(v, spec):
                    break
        sol = best_vec if (best_vec is not None and check_bounds(best_vec, spec)) else None
        solver_name = f"{backend}-b{beta}"

    wall_ms = int((time.perf_counter() - t0) * 1000)
    return {
        "spec": spec,
        "solver": solver_name,
        "solution": sol,
        "verification": None,
        "wall_ms": wall_ms,
        "svp_calls": 0,
        "max_blocksize_used": beta if backend in ("fpylll", "g6k") else 0,
        "notes": f"adapter={backend}, row_split_k1={row_split_k1}, pool={len(vecs)}, best_linf={best_linf}",
    }


def main() -> None:
    parser = argparse.ArgumentParser(
        description="External fpylll / G6K / flatter adapter & sieve-pool bridge for msis-bench"
    )
    parser.add_argument("--id", default=None, help="Canonical target ID (see `msis-bench list`)")
    parser.add_argument(
        "--spec",
        default=None,
        help="Optional custom `.toml` spec file or directory (can replace or combine with `--id`)",
    )
    parser.add_argument(
        "--backend",
        choices=["fpylll", "g6k", "flatter", "dry-run"],
        default="fpylll",
        help="External lattice reduction / sieving backend",
    )
    parser.add_argument("--beta", type=int, default=30, help="Target BKZ / G6K blocksize")
    parser.add_argument("--seeds", type=int, default=1, help="Number of consecutive seeds")
    parser.add_argument(
        "--row-split-k1",
        type=int,
        default=0,
        help="If > 0, peel k1 rows into Zone 1 before reducing/sieving Zone 2",
    )
    parser.add_argument("--threads", type=int, default=4, help="Threads for G6K siever")
    parser.add_argument(
        "--max-pool", type=int, default=40_000, help="Maximum G6K database vectors to export"
    )
    parser.add_argument(
        "--dump-pool",
        default=None,
        help="Optional output path for ExternalSievePool JSON (ingestible via `msis-bench audit pool` / `solve-pool`)",
    )
    parser.add_argument(
        "--rust-split-sieve",
        action="store_true",
        help="Hand the dumped pool directly to Rust `msis-bench solve-pool` (Algorithm 2) instead of Python 2-sum",
    )
    parser.add_argument(
        "--audit-pool",
        action="store_true",
        help="Run `msis-bench audit pool` on the dumped pool to inspect d_eff, cap hits, and leverage scores",
    )
    parser.add_argument("--msis-bench", default=None, help="Path to `msis-bench` binary")
    parser.add_argument("--out", required=True, help="Destination Certificate JSON path")
    parser.add_argument(
        "--verify",
        action="store_true",
        help="Automatically run `msis-bench verify <out>` after completion",
    )
    args = parser.parse_args()

    if args.id is None and args.spec is None:
        parser.error("provide at least one of `--id` or `--spec`")

    msis_bench = find_msis_bench_bin(args.msis_bench)
    base_payload = export_challenge(
        msis_bench, args.id, args.spec, seed=None, peel_k1=args.row_split_k1
    )
    base_seed = base_payload["spec"]["seed"]

    total_seeds = max(1, args.seeds)
    dump_base = Path(args.dump_pool) if args.dump_pool else None

    certs = []
    for off in range(total_seeds):
        cur_seed = base_seed + off
        payload = (
            base_payload
            if off == 0
            else export_challenge(
                msis_bench, args.id, args.spec, seed=cur_seed, peel_k1=args.row_split_k1
            )
        )
        pool_out = (
            pool_path_for_seed(dump_base, cur_seed, total_seeds) if dump_base is not None else None
        )
        cert = run_backend(
            payload,
            args.backend,
            args.beta,
            args.row_split_k1,
            args.threads,
            args.max_pool,
            msis_bench,
            pool_out,
            args.rust_split_sieve,
            args.audit_pool,
        )
        ver = cert.get("verification")
        if ver is not None:
            is_pass = bool(ver.get("modular_ok") and ver.get("nonzero") and ver.get("norm_ok"))
        else:
            is_pass = cert["solution"] is not None
        status = "PASS" if is_pass else "fail"
        print(
            f"{cert['spec']['id']} (seed={cert['spec']['seed']}) | {cert['solver']:<24} | "
            f"{status} | {cert['wall_ms']} ms | {cert['notes']}"
        )
        certs.append(cert)

    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(certs, indent=2) + "\n")
    print(f"Wrote {len(certs)} certificate(s) to {out_path}")

    if args.verify:
        subprocess.run([msis_bench, "verify", str(out_path)], check=True)


if __name__ == "__main__":
    main()
