#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""High-beta scaling benchmark for clique-tree convexity DP v2.

Run from the project root. Each case is isolated in a fresh subprocess so
that timeout, address-space limit, and peak-RSS measurements are case-specific.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import subprocess
import sys
import time
from pathlib import Path

import networkx as nx

from verify_clique_tree_convex_dp_v2 import build_clique_tree, solve_convex_set_dp_v2

SEED = 20261130
BETAS = [6, 8, 10, 12]
SHAPES = ["path-like", "star-like", "balanced"]
DEFAULT_N = 300
DEFAULT_N_VALUES = [300, 500]
DEFAULT_BETAS = [8, 10, 12]


def build_k_tree(n: int, omega: int, shape: str) -> nx.Graph:
    if n < omega:
        raise ValueError(f"n={n} must be at least omega={omega}")
    H = nx.complete_graph(omega)
    cliques = [frozenset(range(omega))]
    introduced = [None]
    for new_vertex in range(omega, n):
        child_index = len(cliques)
        if shape == "path-like":
            parent = child_index - 1
        elif shape == "star-like":
            parent = 0
        elif shape == "balanced":
            parent = (child_index - 1) // 2
        else:
            raise ValueError(shape)
        parent_clique = set(cliques[parent])
        newest = introduced[parent]
        if newest is None:
            if shape == "star-like":
                # Rotate the omitted root-clique vertex across branches so
                # their separators jointly expose the full root clique.
                omitted = (child_index - 1) % omega
            else:
                omitted = min(parent_clique)
        else:
            omitted = min(parent_clique - {newest})
        separator = parent_clique - {omitted}
        H.add_node(new_vertex)
        H.add_edges_from((new_vertex, v) for v in separator)
        cliques.append(frozenset(separator | {new_vertex}))
        introduced.append(new_vertex)
    if not nx.is_chordal(H):
        raise AssertionError("Generated graph is not chordal")
    actual_omega = max(map(len, nx.find_cliques(H)))
    if actual_omega != omega:
        raise AssertionError(f"Expected clique number {omega}, got {actual_omega}")
    return H


def proc_rss_bytes(pid: int) -> int | None:
    p = Path(f"/proc/{pid}/status")
    if not p.exists():
        return None
    for line in p.read_text().splitlines():
        if line.startswith("VmRSS:"):
            return int(line.split()[1]) * 1024
    return None


def current_rss_bytes() -> int | None:
    return proc_rss_bytes(os.getpid())


def get_actual_beta(cliques, T) -> tuple[int, list[int]]:
    """B_u is the union of the parent and child clique separators at u."""
    root = 0
    parent = {root: None}
    order = [root]
    for u in order:
        for v in T.neighbors(u):
            if v == parent[u]:
                continue
            parent[v] = u
            order.append(v)
    sizes = []
    for u in range(len(cliques)):
        boundary = set()
        p = parent.get(u)
        if p is not None:
            boundary.update(set(cliques[u]) & set(cliques[p]))
        for c in T.neighbors(u):
            if parent.get(c) == u:
                boundary.update(set(cliques[u]) & set(cliques[c]))
        sizes.append(len(boundary))
    return max(sizes, default=0), sizes


def make_instance(n: int, beta: int, shape: str):
    H = build_k_tree(n, beta, shape)
    cliques, T = build_clique_tree(H)
    actual_beta, boundary_sizes = get_actual_beta(cliques, T)
    # Deterministic A and signed integer weights; same rule for all beta values.
    rng = __import__("random").Random(SEED + 1009 * beta + 9176 * n + SHAPES.index(shape))
    vertices = list(H.nodes())
    A = {v for v in vertices if rng.random() < 0.5}
    weights = {v: rng.randint(-3, 7) for v in vertices}
    return H, A, weights, cliques, T, actual_beta, boundary_sizes


def worker(args):
    n, beta, shape = args.n, args.beta, args.shape
    H, A, weights, cliques, T, actual_beta, boundary_sizes = make_instance(n, beta, shape)
    baseline = current_rss_bytes() or 0
    print(json.dumps({"ready": True, "baseline_rss_bytes": baseline,
                      "actual_beta": actual_beta, "clique_count": len(cliques),
                      "tree_diameter": nx.diameter(T) if len(T) > 1 else 0,
                      "max_tree_degree": max(dict(T.degree()).values(), default=0)}), flush=True)
    if sys.stdin.readline().strip() != "GO":
        raise RuntimeError("Missing GO handshake")
    stats = {}
    import tracemalloc
    tracemalloc.start()
    t0 = time.perf_counter()
    result = solve_convex_set_dp_v2(H, A, weights, stats=stats)
    elapsed = time.perf_counter() - t0
    _, peak_py = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    print(json.dumps({
        "status": "completed", "n": n, "target_beta": beta,
        "actual_beta": actual_beta, "shape": shape,
        "clique_count": len(cliques), "tree_diameter": nx.diameter(T) if len(T) > 1 else 0,
        "max_tree_degree": max(dict(T.degree()).values(), default=0),
        "A_size": len(A), "profile_coordinates": len(result),
        "runtime_s": elapsed, "peak_python_tracemalloc_mb": peak_py / (1024**2),
        "baseline_rss_mb": baseline / (1024**2),
        "dp_stats": stats,
        "boundary_size_by_clique": boundary_sizes,
    }), flush=True)


def set_child_memory_limit(memory_gb: float):
    import resource
    limit = int(memory_gb * (1024**3))
    resource.setrlimit(resource.RLIMIT_AS, (limit, limit))


def run_case(n: int, beta: int, shape: str, timeout_s: float, memory_gb: float, sample_interval: float):
    cmd = [sys.executable, str(Path(__file__).resolve()), "--worker",
           "--n", str(n), "--beta", str(beta), "--shape", shape]
    import os
    diag_path = (
        f"/tmp/child_index_diag_{os.getpid()}_{n}_{beta}_{shape}.log"
    )
    try:
        Path(diag_path).unlink()
    except FileNotFoundError:
        pass

    child_env = os.environ.copy()
    child_env["CHILD_INDEX_DIAG_FILE"] = diag_path

    proc = subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                            stderr=subprocess.PIPE, text=True, bufsize=1,
                            preexec_fn=lambda: set_child_memory_limit(memory_gb),
                            env=child_env)
    try:
        ready_line = proc.stdout.readline()
        if not ready_line:
            stderr = proc.stderr.read()
            return {"status": "startup_failed", "n": n, "target_beta": beta,
                    "shape": shape, "stderr": stderr[-4000:]}
        ready = json.loads(ready_line)
        baseline = int(ready.get("baseline_rss_bytes", 0))
        proc.stdin.write("GO\n")
        proc.stdin.flush()
        peak_rss = baseline
        t0 = time.perf_counter()
        while proc.poll() is None:
            rss = proc_rss_bytes(proc.pid)
            if rss is not None:
                peak_rss = max(peak_rss, rss)
            if time.perf_counter() - t0 > timeout_s:
                proc.kill()
                proc.wait()

                # Collect output produced before termination.
                stdout_rest = proc.stdout.read()
                stderr = proc.stderr.read()

                try:
                    with open(diag_path, encoding="utf-8") as f:
                        child_diag = f.read().splitlines()
                except FileNotFoundError:
                    child_diag = []

                stdout_lines = [
                    line for line in stdout_rest.splitlines()
                    if line.strip()
                ]
                diagnostic_lines = [
                    line for line in stdout_lines
                    if "CHILD_INDEX_PROGRESS" in line
                    or "CHILD_INDEX_DIAGNOSTIC" in line
                ]

                return {
                    "status": "timeout",
                    "n": n,
                    "target_beta": beta,
                    "actual_beta": ready.get("actual_beta"),
                    "shape": shape,
                    "timeout_limit_s": timeout_s,
                    "memory_limit_gb": memory_gb,
                    "baseline_rss_mb": baseline / (1024**2),
                    "peak_rss_mb": peak_rss / (1024**2),
                    "peak_incremental_rss_mb": max(
                        0, peak_rss - baseline
                    ) / (1024**2),
                    "stdout_tail": "\\n".join(stdout_lines[-80:]),
                    "child_index_diagnostics_file": diag_path,
                    "child_index_diagnostics": child_diag[-40:],
                    "stderr": stderr[-4000:],
                }
            time.sleep(sample_interval)
        rss = proc_rss_bytes(proc.pid)
        if rss is not None:
            peak_rss = max(peak_rss, rss)
        stdout_rest = proc.stdout.read()
        stderr = proc.stderr.read()
        if proc.returncode != 0:
            status = "memory_limit_or_runtime_error" if ("MemoryError" in stderr or proc.returncode in (-9, 137)) else "runtime_error"
            return {"status": status, "n": n, "target_beta": beta,
                    "actual_beta": ready.get("actual_beta"), "shape": shape,
                    "returncode": proc.returncode, "memory_limit_gb": memory_gb,
                    "baseline_rss_mb": baseline / (1024**2),
                    "peak_rss_mb": peak_rss / (1024**2),
                    "peak_incremental_rss_mb": max(0, peak_rss - baseline) / (1024**2),
                    "stderr": stderr[-4000:], "stdout": stdout_rest[-2000:]}
        lines = [x for x in stdout_rest.splitlines() if x.strip()]
        if not lines:
            return {"status": "missing_worker_result", "n": n, "target_beta": beta, "shape": shape,
                    "stderr": stderr[-4000:]}
        row = json.loads(lines[-1])
        row["peak_rss_mb"] = peak_rss / (1024**2)
        row["peak_incremental_rss_mb"] = max(0, peak_rss - baseline) / (1024**2)
        row["memory_limit_gb"] = memory_gb
        row["timeout_limit_s"] = timeout_s
        if row.get("actual_beta") != beta:
            row["status"] = "invalid_beta_mismatch"
        return row
    finally:
        if proc.poll() is None:
            proc.kill()
            proc.wait()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--worker", action="store_true")
    ap.add_argument("--n", type=int, default=DEFAULT_N)
    ap.add_argument("--beta", type=int, default=6)
    ap.add_argument("--shape", choices=SHAPES, default="path-like")
    ap.add_argument("--timeout", type=float, default=900.0, help="per-case wall-clock limit in seconds")
    ap.add_argument("--memory-gb", type=float, default=8.0, help="per-case RLIMIT_AS limit")
    ap.add_argument("--sample-interval", type=float, default=0.05)
    ap.add_argument("--betas", default="8,10,12")
    ap.add_argument("--n-values", default="300,500", help="comma-separated graph sizes")
    ap.add_argument("--shapes", default=",".join(SHAPES))
    ap.add_argument("--outdir", default="data/clique_tree_high_beta_scaling")
    args = ap.parse_args()
    if args.worker:
        worker(args)
        return
    betas = [int(x) for x in args.betas.split(",") if x]
    n_values = [int(x) for x in args.n_values.split(",") if x]
    shapes = [x for x in args.shapes.split(",") if x]
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    rows = []
    for n in n_values:
        for beta in betas:
            for shape in shapes:
                print(f"START n={n} beta={beta} shape={shape}", flush=True)
                row = run_case(n, beta, shape, args.timeout, args.memory_gb, args.sample_interval)
                rows.append(row)
                print(json.dumps(row, ensure_ascii=False, default=str), flush=True)
                if row.get("dp_stats"):
                    print(json.dumps({"dp_stats": row["dp_stats"]}, ensure_ascii=False), flush=True)
                (outdir / "results.json").write_text(json.dumps({
                    "configuration": {"n_values": n_values, "betas": betas, "shapes": shapes,
                                      "timeout_s_per_case": args.timeout,
                                      "address_space_limit_gb": args.memory_gb,
                                      "rss_sampling_interval_s": args.sample_interval,
                                      "python": sys.version, "networkx": nx.__version__,
                                      "seed": SEED},
                    "cases": rows,
                }, indent=2), encoding="utf-8")
    csv_path = outdir / "results.csv"
    flat_rows = []
    for r in rows:
        d = {k: v for k, v in r.items() if k != "dp_stats" and k != "boundary_size_by_clique"}
        stats = r.get("dp_stats", {})
        for k, v in stats.items():
            d[f"dp_{k}"] = v
        flat_rows.append(d)
    fields = sorted({k for r in flat_rows for k in r})
    with csv_path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(flat_rows)
    print(f"WROTE {outdir / 'results.json'}")
    print(f"WROTE {csv_path}")


if __name__ == "__main__":
    main()
