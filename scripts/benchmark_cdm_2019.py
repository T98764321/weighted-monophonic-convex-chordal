#!/usr/bin/env python3
import argparse
import csv
import gc
import sys
import time
from pathlib import Path

import networkx as nx

SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPT_DIR.parent

if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from benchmark_clique_tree_convex_dp_v2 import make_instance, SEED
from verify_clique_tree_convex_dp_v2 import (
    build_clique_tree,
    solve_convex_set_dp_v2,
)


SIZES = [120, 200, 300, 500]
OMEGAS = [3, 6]
SHAPES = ["path-like", "star-like", "balanced"]


def picard_ideal(H, weights, cliques, T, root):
    parent = {root: None}
    order = [root]

    for u in order:
        for v in T.neighbors(u):
            if v == parent[u]:
                continue
            if v in parent:
                raise AssertionError("Clique tree is not a tree")
            parent[v] = u
            order.append(v)

    if len(order) != len(cliques):
        raise AssertionError("Disconnected clique tree")

    dependencies = set()

    for v in order[1:]:
        p = parent[v]
        separator = set(cliques[v]) & set(cliques[p])
        introduced = set(cliques[v]) - set(cliques[p])

        if len(introduced) != 1:
            raise AssertionError("Input is not a k-tree")

        x = next(iter(introduced))
        for s in separator:
            dependencies.add((x, s))

    source, sink = ("source",), ("sink",)
    G = nx.DiGraph()
    G.add_nodes_from([source, sink])

    total_abs = sum(abs(int(weights[v])) for v in H)
    inf = total_abs + 1

    for v in H:
        w = int(weights[v])
        if w > 0:
            G.add_edge(source, v, capacity=w)
        elif w < 0:
            G.add_edge(v, sink, capacity=-w)

    for x, s in dependencies:
        G.add_edge(x, s, capacity=inf)

    _, (reachable, _) = nx.minimum_cut(
        G, source, sink,
        capacity="capacity",
        flow_func=nx.algorithms.flow.preflow_push,
    )

    selected = set(reachable) & set(H.nodes())
    value = sum(int(weights[v]) for v in selected)
    return value, selected


def cdm_k_tree(H, weights):
    cliques, T = build_clique_tree(H)
    best_value = 0
    best_set = set()
    flow_seconds = 0.0

    for root in range(len(cliques)):
        t0 = time.perf_counter()
        value, selected = picard_ideal(
            H, weights, cliques, T, root
        )
        flow_seconds += time.perf_counter() - t0

        if value > best_value:
            best_value = value
            best_set = selected

    return best_value, best_set, len(cliques), flow_seconds


def verify_monophonic_convexity(H, R):
    """Independent polynomial-time monophonic-convexity check."""
    outside = set(H.nodes()) - set(R)
    G_out = H.subgraph(outside)

    for component in nx.connected_components(G_out):
        boundary = set()
        for v in component:
            boundary.update(set(H.neighbors(v)) & set(R))

        boundary = list(boundary)
        for i in range(len(boundary)):
            for j in range(i + 1, len(boundary)):
                if not H.has_edge(boundary[i], boundary[j]):
                    return False

    return True


def run_benchmark(output_dir):
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    rows = []

    for omega in OMEGAS:
        for n in SIZES:
            if n < omega:
                continue

            for shape_index, shape in enumerate(SHAPES):
                seed = SEED + 100000 * omega + 1000 * n + shape_index
                H, A, weights = make_instance(n, omega, shape, seed)

                # DP: full count-indexed profile; scalar optimum is max_q F(q).
                gc.collect()
                t0 = time.perf_counter()
                profile = solve_convex_set_dp_v2(H, A, weights)
                dp_seconds = time.perf_counter() - t0
                dp_opt = max(profile.values())

                # CDM: unconstrained maximum-weight convex set.
                gc.collect()
                t0 = time.perf_counter()
                cdm_opt, cdm_set, clique_count, flow_seconds = (
                    cdm_k_tree(H, weights)
                )
                cdm_seconds = time.perf_counter() - t0

                if dp_opt != cdm_opt:
                    raise AssertionError(
                        f"OPTIMUM MISMATCH: n={n}, omega={omega}, "
                        f"shape={shape}, DP={dp_opt}, CDM={cdm_opt}"
                    )

                if not verify_monophonic_convexity(H, cdm_set):
                    raise AssertionError(
                        f"CDM SET IS NOT MONOPHONIC-CONVEX: "
                        f"n={n}, omega={omega}, shape={shape}"
                    )

                if sum(weights[v] for v in cdm_set) != cdm_opt:
                    raise AssertionError("CDM set weight mismatch")

                row = {
                    "n": n,
                    "omega": omega,
                    "shape": shape,
                    "seed": seed,
                    "clique_count": clique_count,
                    "A_size": len(A),
                    "DP_seconds": dp_seconds,
                    "CDM_seconds": cdm_seconds,
                    "CDM_flow_seconds": flow_seconds,
                    "speedup_CDM_over_DP": cdm_seconds / dp_seconds,
                    "optimal_value": cdm_opt,
                    "CDM_set_size": len(cdm_set),
                    "CDM_convexity_verified": True,
                    "profile_size": len(profile),
                    "status": "PASS",
                }
                rows.append(row)

                print(
                    f"PASS n={n:3d} omega={omega} {shape:10s} "
                    f"cliques={clique_count:3d} "
                    f"DP={dp_seconds:.5f}s "
                    f"CDM={cdm_seconds:.5f}s "
                    f"flow={flow_seconds:.5f}s "
                    f"ratio={cdm_seconds/dp_seconds:.2f}x",
                    flush=True,
                )

    # Preserve the original batch-write behavior:
    # write only after every benchmark case has passed.
    if not rows:
        raise RuntimeError("No benchmark cases were executed")

    path = output_dir / "cdm_2019_k_tree_large_comparison.csv"
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    print(f"\nALL PASS: {len(rows)} cases")
    print(f"CSV: {path}")
    return path


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Benchmark the 2019 k-tree CDM baseline against clique-tree DP."
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=PROJECT_ROOT / "data" / "cdm_2019_baseline",
        help="Directory for the benchmark CSV (default: data/cdm_2019_baseline)",
    )
    args = parser.parse_args(argv)
    run_benchmark(args.output_dir)


if __name__ == "__main__":
    main()
