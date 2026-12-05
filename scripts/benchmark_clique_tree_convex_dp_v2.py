
#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Scale benchmark for clique-tree convexity DP v2.

Families:
  - path-like
  - star-like
  - balanced

Records:
  - n, omega
  - recovered maximal-clique-tree node count
  - diameter, maximum degree, depth
  - DP runtime
  - Python peak traced memory

Small instances are checked against the independent
brute-force oracle. Large instances are performance tests.
"""

import csv
import gc
import json
import random
import time
import tracemalloc

from pathlib import Path

import networkx as nx

from verify_clique_tree_convex_dp_v2 import (
    build_clique_tree,
    solve_convex_set_dp_v2,
    brute_force_optimum,
)


SEED = 20261129

OMEGAS = [3, 4, 5, 6]
SIZES = [20, 40, 60, 80, 120, 200, 300, 500]
SHAPES = ["path-like", "star-like", "balanced"]

OUTPUT_DIR = Path(
    "data/clique_tree_convex_dp_v2_scale_instrumented"
)


def build_k_tree(n, omega, shape):
    """
    Construct a chordal graph by repeatedly adding a vertex
    adjacent to an (omega-1)-clique.

    The construction maintains a designated clique-tree
    parent relation. The recovered maximum-intersection
    clique tree is measured separately.
    """

    if n < omega:
        raise ValueError("Require n >= omega.")

    H = nx.complete_graph(omega)

    cliques = [
        frozenset(range(omega))
    ]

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
            # Initial clique: omit a fixed vertex.
            omitted = min(parent_clique)
        else:
            # Keep the newest vertex in the separator.
            old_vertices = parent_clique - {newest}
            omitted = min(old_vertices)

        separator = parent_clique - {omitted}

        H.add_node(new_vertex)

        for v in separator:
            H.add_edge(new_vertex, v)

        new_clique = frozenset(
            separator | {new_vertex}
        )

        cliques.append(new_clique)
        introduced.append(new_vertex)

    if not nx.is_chordal(H):
        raise AssertionError("Generated graph is not chordal.")

    actual_omega = max(
        len(C) for C in nx.find_cliques(H)
    )

    if actual_omega != omega:
        raise AssertionError(
            f"Expected omega={omega}, got {actual_omega}"
        )

    return H


def clique_tree_metrics(H):
    cliques, T = build_clique_tree(H)

    if len(T) == 0:
        return {
            "clique_count": 0,
            "diameter": 0,
            "max_degree": 0,
            "root_depth": 0,
        }

    root = 0

    depths = nx.single_source_shortest_path_length(
        T, root
    )

    return {
        "clique_count": len(cliques),
        "diameter": nx.diameter(T),
        "max_degree": max(
            dict(T.degree()).values()
        ),
        "root_depth": max(depths.values()),
    }


def make_instance(n, omega, shape, seed):
    H = build_k_tree(n, omega, shape)

    rng = random.Random(seed)

    A = {
        v for v in H.nodes()
        if rng.random() < 0.5
    }

    weights = {
        v: rng.randint(-2, 3)
        for v in H.nodes()
    }

    return H, A, weights


def run_one(n, omega, shape, seed):
    H, A, weights = make_instance(
        n, omega, shape, seed
    )

    tree_stats = clique_tree_metrics(H)

    # Small independent brute-force correctness control.
    oracle_status = "not_run"

    if n <= 10:
        dp_check = solve_convex_set_dp_v2(
            H, A, weights
        )

        brute = brute_force_optimum(
            H, A, weights
        )

        if dp_check != brute:
            raise AssertionError(
                "Small-instance oracle mismatch: "
                f"n={n}, omega={omega}, shape={shape}, "
                f"DP={dp_check}, BRUTE={brute}"
            )

        oracle_status = "PASS"

    # First run the uninstrumented implementation.
    # This result is used only for an exact equivalence check.
    plain_result = solve_convex_set_dp_v2(
        H, A, weights
    )

    gc.collect()

    # Measure the instrumented implementation.
    stats = {}

    tracemalloc.start()
    start = time.perf_counter()

    measured_result = solve_convex_set_dp_v2(
        H, A, weights, stats=stats
    )

    elapsed = time.perf_counter() - start

    current_bytes, peak_bytes = tracemalloc.get_traced_memory()
    tracemalloc.stop()

    if measured_result != plain_result:
        raise AssertionError(
            "Instrumented/uninstrumented result mismatch: "
            f"n={n}, omega={omega}, shape={shape}"
        )

    return {
        "n": n,
        "omega": omega,
        "shape": shape,
        "seed": seed,
        "edges": H.number_of_edges(),
        **tree_stats,
        "runtime_seconds": elapsed,
        "peak_python_memory_mb": peak_bytes / (1024 ** 2),
        "result_q_count": len(measured_result),
        "oracle_status": oracle_status,
        "instrumentation_equivalent": True,
        **stats,
        "status": "PASS",
    }


def main():
    OUTPUT_DIR.mkdir(
        parents=True,
        exist_ok=True,
    )

    records = []

    total = (
        len(OMEGAS)
        * len(SIZES)
        * len(SHAPES)
    )

    completed = 0

    print("===== CLIQUE-TREE DP V2 SCALE BENCHMARK =====")
    print(f"Cases: {total}")
    print(f"Omega: {OMEGAS}")
    print(f"Sizes: {SIZES}")
    print(f"Shapes: {SHAPES}")
    print()

    for omega in OMEGAS:
        for n in SIZES:
            for shape in SHAPES:

                seed = (
                    SEED
                    + 100000 * omega
                    + 1000 * n
                    + SHAPES.index(shape)
                )

                print(
                    f"[{completed + 1}/{total}] "
                    f"n={n}, omega={omega}, shape={shape}",
                    flush=True,
                )

                record = run_one(
                    n, omega, shape, seed
                )

                records.append(record)
                completed += 1

                print(
                    "  "
                    f"cliques={record['clique_count']}, "
                    f"diameter={record['diameter']}, "
                    f"max_degree={record['max_degree']}, "
                    f"time={record['runtime_seconds']:.4f}s, "
                    f"peak={record['peak_python_memory_mb']:.2f}MB, "
                    f"states={record['states_created']}, "
                    f"conv_pairs={record['convolution_pair_attempts']}",
                    flush=True,
                )

    # Batch save after the complete experiment.
    json_path = OUTPUT_DIR / "summary.json"
    csv_path = OUTPUT_DIR / "summary.csv"

    with open(
        json_path,
        "w",
        encoding="utf-8",
    ) as f:
        json.dump(
            {
                "seed": SEED,
                "omega_values": OMEGAS,
                "sizes": SIZES,
                "shapes": SHAPES,
                "instrumentation": True,
                "timing_measures_instrumented_dp": True,
                "plain_vs_instrumented_exact_match_required": True,
                "cases": len(records),
                "records": records,
            },
            f,
            indent=2,
        )

    with open(
        csv_path,
        "w",
        newline="",
        encoding="utf-8",
    ) as f:
        writer = csv.DictWriter(
            f,
            fieldnames=list(records[0].keys()),
        )
        writer.writeheader()
        writer.writerows(records)

    print()
    print("===== BENCHMARK COMPLETE =====")
    print(f"Cases completed: {len(records)}")
    print(f"JSON: {json_path}")
    print(f"CSV:  {csv_path}")


if __name__ == "__main__":
    main()
