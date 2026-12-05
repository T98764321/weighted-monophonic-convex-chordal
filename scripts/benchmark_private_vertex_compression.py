#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Compressed clique-tree DP using boundary signatures B_u.

This is a separate implementation. It imports the existing V2 solver only
as a comparison oracle; it does not modify that file.

Run from the project root:
    python scripts/benchmark_private_vertex_compression.py

The first stage compares complete profiles against V2 on small chordal graphs.
The second stage benchmarks both implementations on path-like, star-like,
and balanced k-tree instances. Results are batch-written to CSV/JSON.
"""

from __future__ import annotations

import csv
import gc
import json
import random
import time
import tracemalloc
from collections import defaultdict
from pathlib import Path

import networkx as nx

from verify_clique_tree_convex_dp_v2 import (
    build_clique_tree,
    solve_convex_set_dp_v2,
)


SEED = 20261130
OUT = Path("data/private_vertex_compression")
SMALL_CASES = 90
BENCHMARK_SIZES = (30, 60, 120)
BENCHMARK_OMEGAS = (3, 4, 5, 6)
BENCHMARK_SHAPES = ("path-like", "star-like", "balanced")


def submasks(mask: int):
    sub = mask
    while True:
        yield sub
        if sub == 0:
            break
        sub = (sub - 1) & mask


def maxplus(left: dict[int, int], right: dict[int, int], stats=None):
    if stats is not None:
        stats["convolution_calls"] += 1
        stats["convolution_pair_attempts"] += len(left) * len(right)
    out = {}
    for q, x in left.items():
        for r, y in right.items():
            k = q + r
            z = x + y
            if k not in out or z > out[k]:
                out[k] = z
    if stats is not None:
        stats["convolution_output_entries"] += len(out)
    return out


def merge_into(target, profile, q_shift=0, value_shift=0, active=0, Y=0):
    for q, value in profile.items():
        key = (Y, active, q + q_shift)
        candidate = value + value_shift
        if key not in target or candidate > target[key]:
            target[key] = candidate


def make_private_profiles(P, a_mask, weights):
    """Return unrestricted Phi and nonempty Psi profiles."""
    outside = P & ~a_mask
    positive_sum = 0
    bits = outside
    while bits:
        bit = bits & -bits
        positive_sum += max(weights[bit.bit_length() - 1], 0)
        bits ^= bit

    a_weights = []
    bits = P & a_mask
    while bits:
        bit = bits & -bits
        a_weights.append(weights[bit.bit_length() - 1])
        bits ^= bit
    a_weights.sort(reverse=True)

    phi = {0: positive_sum}
    running = positive_sum
    for k, value in enumerate(a_weights, 1):
        running += value
        phi[k] = running

    psi = {k: value for k, value in phi.items() if k > 0}
    if outside:
        values = []
        bits = outside
        while bits:
            bit = bits & -bits
            values.append(weights[bit.bit_length() - 1])
            bits ^= bit
        positives = [x for x in values if x > 0]
        psi[0] = sum(positives) if positives else max(values)

    return phi, psi


def solve_private_compressed(H, A, vertex_weight=None, stats=None):
    """
    Compute the complete count-indexed profile using compressed states
    (Y, active, q), where Y is a subset of B_u.

    Integer weights are used, matching the V2 implementation.
    """
    if stats is not None:
        stats.clear()
        stats.update({
            "states_created": 0,
            "table_entries_total": 0,
            "max_table_entries": 0,
            "signature_subsets_processed": 0,
            "convolution_calls": 0,
            "convolution_pair_attempts": 0,
            "convolution_output_entries": 0,
            "max_beta": 0,
            "sum_beta": 0,
            "clique_count": 0,
        })

    vertices = list(H.nodes())
    n = len(vertices)
    if n == 0:
        return {0: 0}
    if not nx.is_chordal(H):
        raise ValueError("Input graph is not chordal.")

    vertex_index = {v: i for i, v in enumerate(vertices)}
    weights = [int((vertex_weight or {}).get(v, 0)) for v in vertices]
    a_mask = 0
    for v in set(A):
        if v not in vertex_index:
            raise ValueError("A contains a vertex outside H.")
        a_mask |= 1 << vertex_index[v]

    cliques, T = build_clique_tree(H)
    m = len(cliques)
    clique_masks = []
    for C in cliques:
        mask = 0
        for v in C:
            mask |= 1 << vertex_index[v]
        clique_masks.append(mask)

    root = 0
    parent = {root: None}
    order = [root]
    for u in order:
        for v in T.neighbors(u):
            if v == parent[u]:
                continue
            parent[v] = u
            order.append(v)

    children = {u: [] for u in range(m)}
    for v in order[1:]:
        children[parent[v]].append(v)

    S, I, J, P, B = {}, {}, {}, {}, {}
    for u in order:
        K = clique_masks[u]
        S[u] = 0 if parent[u] is None else (
            K & clique_masks[parent[u]]
        )
        I[u] = K & ~S[u]
        child_sep_union = 0
        for c in children[u]:
            child_sep_union |= K & clique_masks[c]
        J[u] = I[u] & child_sep_union
        P[u] = I[u] & ~J[u]
        B[u] = S[u] | J[u]

    if stats is not None:
        stats["clique_count"] = m
        stats["max_beta"] = max(B[u].bit_count() for u in order)
        stats["sum_beta"] = sum(B[u].bit_count() for u in order)

    dp = {}

    for u in reversed(order):
        # Project each child table onto its separator signature.
        child_info = []
        for c in children[u]:
            Si = clique_masks[u] & clique_masks[c]
            grouped = {}
            for (Yc, active_c, q), value in dp[c].items():
                Xi = Yc & Si
                if Xi not in grouped:
                    grouped[Xi] = [{}, {}]
                profile = grouped[Xi][active_c]
                if q not in profile or value > profile[q]:
                    profile[q] = value
            child_info.append((c, Si, grouped))

        phi, psi = make_private_profiles(P[u], a_mask, weights)
        table = {}
        d = len(child_info)

        for Y in submasks(B[u]):
            if stats is not None:
                stats["signature_subsets_processed"] += 1

            b = int(bool(S[u] & ~Y))
            local_selected_J = Y & J[u]
            qJ = (local_selected_J & a_mask).bit_count()
            wJ = 0
            bits = local_selected_J
            while bits:
                bit = bits & -bits
                wJ += weights[bit.bit_length() - 1]
                bits ^= bit

            inactive_tables = []
            active_tables = []
            for c, Si, grouped in child_info:
                Xi = Y & Si
                entry = grouped.get(Xi)
                if entry is None:
                    inactive_tables.append({})
                    active_tables.append({})
                else:
                    inactive_tables.append(entry[0])
                    # Active child is compatible only if X subset Si.
                    active_tables.append(entry[1] if (Y & ~Si) == 0 else {})

            # Prefix/suffix max-plus convolutions over inactive children.
            prefix = [{0: 0}]
            for profile in inactive_tables:
                prefix.append(maxplus(prefix[-1], profile, stats))
            suffix = [None] * (d + 1)
            suffix[d] = {0: 0}
            for i in range(d - 1, -1, -1):
                suffix[i] = maxplus(inactive_tables[i], suffix[i + 1], stats)

            L = prefix[d]

            # All children inactive.
            if b == 0:
                merged = maxplus(phi, L, stats)
                merge_into(table, merged, qJ, wJ, 0, Y)
            elif local_selected_J:
                # A selected J-vertex already activates the parent boundary.
                merged = maxplus(phi, L, stats)
                merge_into(table, merged, qJ, wJ, 1, Y)
            else:
                # No selected J-vertex: empty private choice is inactive;
                # every nonempty private choice activates the parent.
                merge_into(table, L, 0, 0, 0, Y)
                if psi:
                    merged = maxplus(psi, L, stats)
                    merge_into(table, merged, 0, 0, 1, Y)

            # Exactly one active child.
            for i, (c, Si, grouped) in enumerate(child_info):
                active_profile = active_tables[i]
                if not active_profile:
                    continue
                if (Y & ~Si) != 0 or (Si & ~Y) == 0:
                    continue

                other = maxplus(prefix[i], suffix[i + 1], stats)
                if not other:
                    continue
                merged = maxplus(active_profile, other, stats)
                merge_into(table, merged, qJ, wJ, b, Y)

        dp[u] = table
        if stats is not None:
            size = len(table)
            stats["table_entries_total"] += size
            stats["max_table_entries"] = max(
                stats["max_table_entries"], size
            )
            stats["states_created"] += size

        # The child's table is no longer needed after its parent is processed.
        for c in children[u]:
            dp.pop(c, None)

    result = {}
    for (Y, active, q), value in dp[root].items():
        if active == 0 and (q not in result or value > result[q]):
            result[q] = value
    return result


def build_k_tree(n, omega, shape):
    if n < omega:
        raise ValueError("Require n >= omega.")
    H = nx.complete_graph(omega)
    cliques = [frozenset(range(omega))]
    introduced = [None]
    for new_vertex in range(omega, n):
        child_index = len(cliques)
        if shape == "path-like":
            p = child_index - 1
        elif shape == "star-like":
            p = 0
        elif shape == "balanced":
            p = (child_index - 1) // 2
        else:
            raise ValueError(shape)
        parent_clique = set(cliques[p])
        newest = introduced[p]
        omitted = (
            min(parent_clique) if newest is None
            else min(parent_clique - {newest})
        )
        separator = parent_clique - {omitted}
        H.add_node(new_vertex)
        H.add_edges_from((new_vertex, v) for v in separator)
        cliques.append(frozenset(separator | {new_vertex}))
        introduced.append(new_vertex)
    return H


def random_chordal_graph(n, seed):
    rng = random.Random(seed)
    H = nx.empty_graph(n)
    for v in range(1, n):
        previous = list(range(v))
        neighborhood = {rng.choice(previous)}
        for x in previous:
            if x in neighborhood:
                continue
            if all(H.has_edge(x, y) for y in neighborhood):
                if rng.random() < 0.5:
                    neighborhood.add(x)
        H.add_edges_from((v, x) for x in neighborhood)
    return H


def run_profile_check(H, A, weights):
    old = solve_convex_set_dp_v2(H, A, weights)
    stats = {}
    new = solve_private_compressed(H, A, weights, stats)
    if old != new:
        raise AssertionError(
            "Complete-profile mismatch\n"
            f"n={H.number_of_nodes()}, m={nx.number_of_edges(H)}\n"
            f"A={sorted(A)}\nweights={weights}\n"
            f"V2={old}\ncompressed={new}"
        )
    return stats


def measure(fn):
    gc.collect()
    tracemalloc.start()
    start = time.perf_counter()
    value = fn()
    elapsed = time.perf_counter() - start
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    return value, elapsed, peak / (1024 * 1024)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rng = random.Random(SEED)

    checks = []
    # Small generated chordal graphs; compare the entire profile.
    for i in range(SMALL_CASES):
        n = 5 + (i % 7)
        H = random_chordal_graph(n, SEED + i)
        if not nx.is_connected(H):
            continue
        A = {v for v in H if rng.random() < 0.5}
        weights = {v: rng.randint(-8, 12) for v in H}
        st = run_profile_check(H, A, weights)
        checks.append({
            "case": i,
            "n": n,
            "m": H.number_of_edges(),
            "cliques": st["clique_count"],
            "beta": st["max_beta"],
            "states": st["states_created"],
        })

    # Benchmark old and compressed implementations on matched instances.
    bench_rows = []
    for omega in BENCHMARK_OMEGAS:
        for n in BENCHMARK_SIZES:
            if n < omega:
                continue
            for shape in BENCHMARK_SHAPES:
                H = build_k_tree(n, omega, shape)
                A = {v for v in H if (v * 17 + 3) % 5 < 3}
                weights = {v: ((v * 19 + 7) % 23) - 10 for v in H}

                old_stats = {}
                old_result, old_time, old_mem = measure(
                    lambda: solve_convex_set_dp_v2(H, A, weights,
                                                   stats=old_stats)
                )
                new_stats = {}
                new_result, new_time, new_mem = measure(
                    lambda: solve_private_compressed(H, A, weights,
                                                     stats=new_stats)
                )
                if old_result != new_result:
                    raise AssertionError(
                        f"Benchmark profile mismatch: n={n}, "
                        f"omega={omega}, shape={shape}"
                    )
                bench_rows.append({
                    "n": n,
                    "omega": omega,
                    "shape": shape,
                    "clique_count": new_stats["clique_count"],
                    "beta": new_stats["max_beta"],
                    "old_states": old_stats.get("states_created", ""),
                    "new_states": new_stats["states_created"],
                    "old_time_s": old_time,
                    "new_time_s": new_time,
                    "old_peak_mb": old_mem,
                    "new_peak_mb": new_mem,
                    "profile_match": True,
                })
                print(
                    f"n={n:3d} omega={omega} {shape:10s} "
                    f"beta={new_stats['max_beta']:2d} "
                    f"old={old_time:.4f}s new={new_time:.4f}s "
                    f"states={new_stats['states_created']}"
                )

    check_path = OUT / "profile_checks.csv"
    bench_path = OUT / "benchmark.csv"
    with check_path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(checks[0]))
        writer.writeheader()
        writer.writerows(checks)
    with bench_path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(bench_rows[0]))
        writer.writeheader()
        writer.writerows(bench_rows)

    summary = {
        "seed": SEED,
        "small_profile_checks_passed": len(checks),
        "benchmark_cases_passed": len(bench_rows),
        "all_complete_profiles_match": True,
        "profile_checks_csv": str(check_path),
        "benchmark_csv": str(bench_path),
    }
    (OUT / "summary.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8"
    )
    print(f"PASS: {len(checks)} small complete-profile comparisons")
    print(f"PASS: {len(bench_rows)} benchmark complete-profile comparisons")
    print(f"Outputs: {OUT}")


if __name__ == "__main__":
    main()
