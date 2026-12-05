#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Controlled-boundary chordal benchmark for private-vertex compression.

Every maximal clique K_u has size omega and contains a boundary core C_u
of size beta_cap. For each parent-child edge, the child inherits a nonempty
subset S_c of C_parent and adds fresh core vertices to restore beta_cap.
All remaining vertices in K_u are private fillers.

Consequently, for every clique-tree node u, the union of its parent and child
separators is contained in C_u, so the measured signature size satisfies
|B_u| <= beta_cap. The graph is chordal by construction, and every bag is a
maximal clique (each bag has fresh filler vertices because omega > beta_cap).

Run from the project root:
    python scripts/benchmark_private_vertex_compression_controlled_beta.py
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


SEED = 20261202
OUT = Path("data/private_vertex_compression_controlled_beta")
OMEGAS = (8, 10, 12)
BETA_CAPS = (2, 3, 4, 5)
CLIQUE_COUNTS = (20, 40, 80)
SHAPES = ("path-like", "star-like", "balanced", "mixed")


def choose_parent(j, shape):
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


def build_controlled_beta_chordal(omega, beta_cap, clique_count,
                                  shape, separator_mode, seed):
    """
    Construct a clique-tree family with exact bag size omega and boundary
    core size beta_cap. Since omega > beta_cap, every bag has private fillers.
    """
    if not (2 <= beta_cap < omega):
        raise ValueError("Require 2 <= beta_cap < omega.")

    rng = random.Random(seed)
    H = nx.Graph()
    bags = []
    cores = []
    next_vertex = 0

    def fresh_vertices(k):
        nonlocal next_vertex
        result = set(range(next_vertex, next_vertex + k))
        next_vertex += k
        return result

    root_core = fresh_vertices(beta_cap)
    root_fill = fresh_vertices(omega - beta_cap)
    root_bag = root_core | root_fill
    H.add_nodes_from(root_bag)
    H.add_edges_from(
        (u, v) for ix, u in enumerate(sorted(root_bag))
        for v in sorted(root_bag)[ix + 1:]
    )
    bags.append(frozenset(root_bag))
    cores.append(frozenset(root_core))

    separator_sizes = []
    for j in range(1, clique_count):
        parent = choose_parent(j, shape)
        parent_core = sorted(cores[parent])

        if separator_mode == "cyclic":
            s = 1 + ((j - 1) % beta_cap)
        elif separator_mode == "random":
            s = rng.randint(1, beta_cap)
        else:
            raise ValueError(separator_mode)

        separator = set(rng.sample(parent_core, s))
        new_core = fresh_vertices(beta_cap - s)
        child_core = separator | new_core
        filler = fresh_vertices(omega - beta_cap)
        child_bag = child_core | filler

        H.add_nodes_from(filler)
        H.add_edges_from(
            (u, v) for ix, u in enumerate(sorted(child_bag))
            for v in sorted(child_bag)[ix + 1:]
        )

        bags.append(frozenset(child_bag))
        cores.append(frozenset(child_core))
        separator_sizes.append(s)

    if not nx.is_chordal(H):
        raise AssertionError("Construction produced a nonchordal graph.")

    cliques, _ = build_clique_tree(H)
    if len(cliques) != clique_count:
        raise AssertionError(
            f"Expected {clique_count} maximal cliques, got {len(cliques)}."
        )
    if any(len(C) != omega for C in cliques):
        raise AssertionError(
            "Recovered maximal-clique sizes differ from omega: "
            f"{sorted(len(C) for C in cliques)}"
        )

    return H, separator_sizes


def measure(fn):
    gc.collect()
    tracemalloc.start()
    start = time.perf_counter()
    result = fn()
    elapsed = time.perf_counter() - start
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    return result, elapsed, peak / (1024 * 1024)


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
        for beta_cap in BETA_CAPS:
            for clique_count in CLIQUE_COUNTS:
                for shape in SHAPES:
                    case_id += 1
                    seed = SEED + 1013 * case_id
                    separator_mode = "cyclic" if case_id % 2 else "random"

                    H, separator_sizes = build_controlled_beta_chordal(
                        omega, beta_cap, clique_count, shape,
                        separator_mode, seed
                    )
                    A, weights = make_instance(seed + 29, H)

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
                            f"beta_cap={beta_cap}, m={clique_count}, "
                            f"shape={shape}, separator_mode={separator_mode}"
                        )

                    beta = new_stats["max_beta"]
                    if beta > beta_cap:
                        raise AssertionError(
                            f"Boundary cap violated: beta={beta}, "
                            f"beta_cap={beta_cap}"
                        )

                    n = H.number_of_nodes()
                    row = {
                        "case_id": case_id,
                        "seed": seed,
                        "n": n,
                        "m_edges": H.number_of_edges(),
                        "omega": omega,
                        "clique_count": new_stats["clique_count"],
                        "beta_cap": beta_cap,
                        "beta": beta,
                        "beta_over_omega": beta / omega,
                        "shape": shape,
                        "separator_mode": separator_mode,
                        "separator_min": min(separator_sizes),
                        "separator_max": max(separator_sizes),
                        "separator_mean": statistics.mean(separator_sizes),
                        "old_states": old_stats.get("states_created", ""),
                        "new_states": new_stats["states_created"],
                        "old_time_s": old_time,
                        "new_time_s": new_time,
                        "speedup_old_over_new": old_time / new_time,
                        "old_peak_mb": old_peak,
                        "new_peak_mb": new_peak,
                        "profile_match": True,
                        "boundary_cap_respected": True,
                    }
                    rows.append(row)

                    print(
                        f"case={case_id:03d} n={n:4d} omega={omega:2d} "
                        f"beta_cap={beta_cap} beta={beta} "
                        f"m={clique_count:2d} {shape:10s} "
                        f"sep={separator_mode:6s} "
                        f"old={old_time:.4f}s new={new_time:.4f}s"
                    )

    csv_path = OUT / "controlled_beta_benchmark.csv"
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
        "all_boundary_caps_respected": all(
            r["boundary_cap_respected"] for r in rows
        ),
        "mean_speedup_old_over_new": statistics.mean(ratios),
        "median_speedup_old_over_new": statistics.median(ratios),
        "min_speedup_old_over_new": min(ratios),
        "max_speedup_old_over_new": max(ratios),
        "mean_beta_over_omega": statistics.mean(beta_ratios),
        "min_beta_over_omega": min(beta_ratios),
        "max_beta_over_omega": max(beta_ratios),
        "cases_faster_than_v2": sum(x > 1 for x in ratios),
        "csv": str(csv_path),
    }
    summary_path = OUT / "summary.json"
    summary_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")

    print(f"PASS: {len(rows)} controlled-beta complete-profile comparisons")
    print(
        f"Boundary caps: all respected; beta/omega range "
        f"{min(beta_ratios):.3f}-{max(beta_ratios):.3f}"
    )
    print(
        f"Speedup old/new: median={statistics.median(ratios):.3f}x, "
        f"range={min(ratios):.3f}x-{max(ratios):.3f}x"
    )
    print(f"Outputs: {OUT}")


if __name__ == "__main__":
    main()
