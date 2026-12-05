#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Variable-separator chordal-graph benchmark for private-vertex compression.

Run from the project root:
    python scripts/benchmark_private_vertex_compression_variable_sep.py

The graph is built as a clique tree: every new maximal clique intersects its
parent in a selected subset of size 1,...,omega-1 and introduces fresh vertices.
This gives chordal graphs with genuinely variable separator sizes, not only
(omega-1)-tree instances.

The complete count-indexed profile is compared exactly against V2 on every
instance. Neither V2 nor the previous benchmark script is modified.
"""

from __future__ import annotations

import csv
import gc
import json
import random
import statistics
import time
import tracemalloc
from pathlib import Path

import networkx as nx

from verify_clique_tree_convex_dp_v2 import (
    build_clique_tree,
    solve_convex_set_dp_v2,
)
from benchmark_private_vertex_compression import solve_private_compressed


SEED = 20261201
OUT = Path("data/private_vertex_compression_variable_sep")
OMEGAS = (3, 4, 5, 6)
CLIQUE_COUNTS = (8, 16, 30)
SHAPES = ("path-like", "star-like", "balanced", "mixed")
SEPARATOR_PATTERNS = ("cyclic", "random")


def choose_parent(j, shape, rng):
    if shape == "path-like":
        return j - 1
    if shape == "star-like":
        return 0
    if shape == "balanced":
        return (j - 1) // 2
    if shape == "mixed":
        mode = j % 3
        if mode == 0:
            return j - 1
        if mode == 1:
            return 0
        return (j - 1) // 2
    raise ValueError(shape)


def choose_separator_size(j, omega, pattern, rng):
    if pattern == "cyclic":
        return 1 + ((j - 1) % (omega - 1))
    if pattern == "random":
        return rng.randint(1, omega - 1)
    raise ValueError(pattern)


def build_variable_separator_chordal(
    omega, clique_count, shape, separator_pattern, seed
):
    """
    Start with K_omega. Each later clique has size omega, intersects its
    designated parent in a nonempty proper subset, and adds omega-s fresh
    vertices. Edges are exactly the union of the clique edges.
    """
    if omega < 2 or clique_count < 1:
        raise ValueError("Require omega >= 2 and clique_count >= 1.")

    rng = random.Random(seed)
    H = nx.complete_graph(omega)
    bags = [frozenset(range(omega))]
    parent_list = [None]
    separator_sizes = []

    next_vertex = omega
    for j in range(1, clique_count):
        p = choose_parent(j, shape, rng)
        parent_bag = sorted(bags[p])
        s = choose_separator_size(j, omega, separator_pattern, rng)
        separator = set(rng.sample(parent_bag, s))

        fresh_count = omega - s
        fresh = set(range(next_vertex, next_vertex + fresh_count))
        next_vertex += fresh_count

        bag = frozenset(separator | fresh)
        H.add_nodes_from(fresh)
        H.add_edges_from(
            (u, v)
            for ix, u in enumerate(bag)
            for v in list(bag)[ix + 1:]
        )

        bags.append(bag)
        parent_list.append(p)
        separator_sizes.append(s)

    if not nx.is_chordal(H):
        raise AssertionError("Clique-tree construction was not chordal.")

    recovered_cliques, recovered_tree = build_clique_tree(H)
    recovered_sizes = sorted(len(C) for C in recovered_cliques)
    if len(recovered_cliques) != clique_count:
        raise AssertionError(
            f"Expected {clique_count} maximal cliques, "
            f"recovered {len(recovered_cliques)}."
        )
    if any(size != omega for size in recovered_sizes):
        raise AssertionError(
            f"Expected all maximal cliques to have size {omega}; "
            f"got {recovered_sizes}."
        )

    return H, separator_sizes, recovered_tree


def measure(fn):
    gc.collect()
    tracemalloc.start()
    start = time.perf_counter()
    value = fn()
    elapsed = time.perf_counter() - start
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    return value, elapsed, peak / (1024 * 1024)


def make_instance(seed, H):
    rng = random.Random(seed)
    A = {v for v in H.nodes() if rng.random() < 0.5}
    weights = {v: rng.randint(-10, 10) for v in H.nodes()}
    return A, weights


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    case_id = 0

    for omega in OMEGAS:
        for clique_count in CLIQUE_COUNTS:
            for shape in SHAPES:
                for sep_pattern in SEPARATOR_PATTERNS:
                    case_id += 1
                    seed = SEED + 1009 * case_id
                    H, sep_sizes, T = build_variable_separator_chordal(
                        omega, clique_count, shape, sep_pattern, seed
                    )
                    A, weights = make_instance(seed + 17, H)

                    old_stats = {}
                    old_profile, old_time, old_peak = measure(
                        lambda: solve_convex_set_dp_v2(
                            H, A, weights, stats=old_stats
                        )
                    )

                    new_stats = {}
                    new_profile, new_time, new_peak = measure(
                        lambda: solve_private_compressed(
                            H, A, weights, stats=new_stats
                        )
                    )

                    if old_profile != new_profile:
                        raise AssertionError(
                            "Complete-profile mismatch: "
                            f"case={case_id}, omega={omega}, "
                            f"cliques={clique_count}, shape={shape}, "
                            f"separator={sep_pattern}\n"
                            f"V2={old_profile}\n"
                            f"compressed={new_profile}"
                        )

                    n = H.number_of_nodes()
                    rows.append({
                        "case_id": case_id,
                        "seed": seed,
                        "n": n,
                        "m_edges": H.number_of_edges(),
                        "omega": omega,
                        "clique_count": new_stats["clique_count"],
                        "shape": shape,
                        "separator_pattern": sep_pattern,
                        "separator_min": min(sep_sizes) if sep_sizes else 0,
                        "separator_max": max(sep_sizes) if sep_sizes else 0,
                        "separator_mean": (
                            statistics.mean(sep_sizes) if sep_sizes else 0
                        ),
                        "separator_distinct": len(set(sep_sizes)),
                        "beta": new_stats["max_beta"],
                        "beta_over_omega": new_stats["max_beta"] / omega,
                        "sum_beta": new_stats["sum_beta"],
                        "old_states": old_stats.get("states_created", ""),
                        "new_states": new_stats["states_created"],
                        "old_time_s": old_time,
                        "new_time_s": new_time,
                        "speedup_old_over_new": old_time / new_time,
                        "old_peak_mb": old_peak,
                        "new_peak_mb": new_peak,
                        "profile_match": True,
                    })

                    print(
                        f"case={case_id:02d} n={n:3d} omega={omega} "
                        f"m={clique_count:2d} {shape:10s} "
                        f"sep={sep_pattern:6s} "
                        f"sep-range={min(sep_sizes) if sep_sizes else 0}-"
                        f"{max(sep_sizes) if sep_sizes else 0} "
                        f"beta={new_stats['max_beta']} "
                        f"old={old_time:.4f}s new={new_time:.4f}s"
                    )

    csv_path = OUT / "variable_separator_benchmark.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    ratios = [r["speedup_old_over_new"] for r in rows]
    beta_ratios = [r["beta_over_omega"] for r in rows]
    summary = {
        "seed": SEED,
        "cases": len(rows),
        "all_complete_profiles_match": all(r["profile_match"] for r in rows),
        "mean_speedup_old_over_new": statistics.mean(ratios),
        "median_speedup_old_over_new": statistics.median(ratios),
        "min_speedup_old_over_new": min(ratios),
        "max_speedup_old_over_new": max(ratios),
        "mean_beta_over_omega": statistics.mean(beta_ratios),
        "min_beta_over_omega": min(beta_ratios),
        "max_beta_over_omega": max(beta_ratios),
        "cases_with_beta_below_omega": sum(
            r["beta"] < r["omega"] for r in rows
        ),
        "cases_faster_than_v2": sum(ratio > 1 for ratio in ratios),
        "csv": str(csv_path),
    }
    json_path = OUT / "summary.json"
    json_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")

    print(f"PASS: {len(rows)} variable-separator complete-profile comparisons")
    print(
        "Speedup old/new: "
        f"median={summary['median_speedup_old_over_new']:.3f}x, "
        f"range={summary['min_speedup_old_over_new']:.3f}x-"
        f"{summary['max_speedup_old_over_new']:.3f}x"
    )
    print(
        f"beta < omega: {summary['cases_with_beta_below_omega']}/{len(rows)}"
    )
    print(f"Outputs: {OUT}")


if __name__ == "__main__":
    main()
