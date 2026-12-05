
#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Clique-tree DP v2 for monophonic-convex vertex subsets.

New state:
    (X, active, q) -> maximum objective value

X:
    R intersect current maximal clique.

active:
    Whether the complement component touching the parent
    separator has an R-neighbor in the processed subtree.

q:
    Number of selected A-vertices in the subtree interior.

Independent verification:
    Enumerate all vertex subsets and check induced paths directly.

Dependency:
    pip install networkx
"""

from __future__ import annotations

import itertools
import json
import random
import time
from collections import defaultdict
from pathlib import Path

import networkx as nx


# ============================================================
# 1. Max-plus convolution
# ============================================================

def maxplus_convolution(
    left,
    right,
    stats=None,
    profile=None,
    profile_context=None,
):
    """C[q] = max_{i+j=q} (left[i] + right[j])."""
    if stats is not None:
        stats["convolution_calls"] += 1

    pair_product = len(left) * len(right)

    if stats is not None:
        stats["convolution_pair_attempts"] += pair_product
        stats["max_convolution_pair_product"] = max(
            stats["max_convolution_pair_product"],
            pair_product,
        )

    out = {}

    if left and right:
        for q1, v1 in left.items():
            for q2, v2 in right.items():
                q = q1 + q2
                value = v1 + v2

                if q not in out or value > out[q]:
                    out[q] = value

    if stats is not None:
        stats["convolution_output_entries"] += len(out)

    if profile is not None:
        row = dict(profile_context or {})
        row.update({
            "left_size": len(left),
            "right_size": len(right),
            "pair_product": pair_product,
            "output_size": len(out),
        })
        profile.append(row)

    return out


def update_max(table, key, value):
    old = table.get(key)

    if old is None or value > old:
        table[key] = value


def update_score(table, q, value):
    old = table.get(q)

    if old is None or value > old:
        table[q] = value


def submasks(mask):
    """Generate all submasks, including zero."""
    x = mask

    while True:
        yield x

        if x == 0:
            break

        x = (x - 1) & mask


# ============================================================
# 2. Maximum-clique tree
# ============================================================

def build_clique_tree(H):
    """
    Build a maximum-intersection spanning tree of the
    maximal-clique intersection graph.

    Zero-weight edges may connect different connected
    components of H. Such edges have empty separators.
    """

    if not nx.is_chordal(H):
        raise ValueError("Input graph is not chordal.")

    cliques = [
        frozenset(C)
        for C in nx.find_cliques(H)
    ]

    if not cliques:
        return [], nx.Graph()

    T_full = nx.Graph()
    T_full.add_nodes_from(range(len(cliques)))

    for i in range(len(cliques)):
        for j in range(i + 1, len(cliques)):
            weight = len(cliques[i] & cliques[j])
            T_full.add_edge(i, j, weight=weight)

    T = nx.maximum_spanning_tree(
        T_full,
        weight="weight",
    )

    # Verify the running-intersection property.
    for v in H.nodes():
        containing = [
            i for i, C in enumerate(cliques)
            if v in C
        ]

        if len(containing) <= 1:
            continue

        induced = T.subgraph(containing)

        if not nx.is_connected(induced):
            raise AssertionError(
                "Clique tree violates running intersection: "
                f"vertex={v}, cliques={containing}"
            )

    return cliques, T


# ============================================================
# 3. Exact DP v2
# ============================================================

def solve_convex_set_dp_v2(
    H,
    A,
    vertex_weight=None,
    stats=None,
    profile=None,
):
    """
    Return:
        result[q] = maximum sum_{v in R} weight[v]

    over all monophonic-convex R with |A intersect R| = q.

    State at clique K with parent separator S0:

        DP_K[X, active, q]

    active = 1 iff:
        (i) S0 \\ X is nonempty; and
        (ii) the complement component touching S0 has
             an R-neighbor in the processed subtree interior.

    The component-neighborhood clique condition is checked
    locally during the transitions.
    """

    if stats is not None:
        stats.update({
            "states_created": 0,
            "dp_table_entries_total": 0,
            "max_dp_table_entries": 0,
            "state_update_candidates": 0,
            "clique_tables_processed": 0,
            "clique_subsets_processed": 0,
            "convolution_calls": 0,
            "convolution_pair_attempts": 0,
            "convolution_output_entries": 0,
            "max_convolution_pair_product": 0,
        })

    vertices = list(H.nodes())
    n = len(vertices)

    if n == 0:
        return {0: 0}

    if not nx.is_chordal(H):
        raise ValueError("Input graph is not chordal.")

    vertex_set = set(vertices)
    A = set(A)

    if not A.issubset(vertex_set):
        raise ValueError("A contains vertices outside H.")

    vertex_weight = vertex_weight or {}

    index = {
        v: i for i, v in enumerate(vertices)
    }

    weights = [
        vertex_weight.get(v, 0)
        for v in vertices
    ]

    a_mask = 0

    for v in A:
        a_mask |= 1 << index[v]

    cliques, T = build_clique_tree(H)

    clique_masks = []

    for C in cliques:
        mask = 0

        for v in C:
            mask |= 1 << index[v]

        clique_masks.append(mask)

    # Root the clique tree.
    root = 0
    parent = {root: None}
    order = [root]

    for u in order:
        for v in T.neighbors(u):
            if v == parent[u]:
                continue

            parent[v] = u
            order.append(v)

    children = {
        u: [] for u in range(len(cliques))
    }

    for v in order[1:]:
        children[parent[v]].append(v)

    # Structural coordinates for node-level convolution profiling.
    depth = {root: 0}
    for u in order:
        for v in children[u]:
            depth[v] = depth[u] + 1

    subtree_clique_count = {u: 1 for u in range(len(cliques))}
    for u in reversed(order):
        for v in children[u]:
            subtree_clique_count[u] += subtree_clique_count[v]

    # dp[u][(X, active, q)] = objective optimum.
    dp = {}

    # Bottom-up processing.
    for u in reversed(order):

        K = clique_masks[u]

        if parent[u] is None:
            S0 = 0
        else:
            S0 = K & clique_masks[parent[u]]

        child_info = []

        for c in children[u]:
            Si = K & clique_masks[c]
            child_info.append((c, Si))

        # ----------------------------------------------------
        # Index each child table by its separator selection:
        #
        # child_index[c][Xi][0][q] = best inactive value
        # child_index[c][Xi][1][q] = best active value
        #
        # Xi = Xc intersect Si.
        #
        # The parent does not constrain the child's full Xc.
        # ----------------------------------------------------

        child_index = {}

        for c, Si in child_info:

            raw = {}

            for (Xc, active_c, qc), value in dp[c].items():

                Xi = Xc & Si

                if Xi not in raw:
                    raw[Xi] = [{}, {}]

                if active_c not in (0, 1):
                    raise AssertionError("Invalid active flag.")

                # An active boundary component must touch
                # the separator through at least one
                # complement vertex.
                if active_c == 1 and (Si & ~Xi) == 0:
                    raise AssertionError(
                        "Active state without complement "
                        "vertex in separator."
                    )

                update_score(
                    raw[Xi][active_c],
                    qc,
                    value,
                )

            child_index[c] = raw

        table = {}

        # Enumerate X = R intersect K.
        for X in submasks(K):

            if stats is not None:
                stats["clique_subsets_processed"] += 1

            introduced = K & ~S0
            selected_introduced = X & introduced

            q0 = (
                selected_introduced & a_mask
            ).bit_count()

            w0 = 0
            bits = selected_introduced

            while bits:
                bit = bits & -bits
                j = bit.bit_length() - 1
                w0 += weights[j]
                bits ^= bit

            empty_tables = []
            active_tables = []

            # ------------------------------------------------
            # Get child tables for Xi = X intersect Si.
            # ------------------------------------------------

            for c, Si in child_info:

                Xi = X & Si
                entry = child_index[c].get(Xi)

                if entry is None:
                    empty = {}
                    active = {}
                else:
                    empty = entry[0]
                    active = entry[1]

                # If X contains a vertex outside Si, an
                # active child component would have an
                # interior R-neighbor nonadjacent to it.
                active_allowed = (X & ~Si) == 0

                if not active_allowed:
                    active = {}

                empty_tables.append(empty)
                active_tables.append(active)

            d = len(child_info)

            # ------------------------------------------------
            # Sequential convolution:
            # Z = all children inactive;
            # O = exactly one child active.
            # ------------------------------------------------

            Z = {0: 0}
            O = {}

            for i in range(d):

                context = {
                    "clique_id": u,
                    "clique_mask": K,
                    "depth": depth[u],
                    "subtree_clique_count": subtree_clique_count[u],
                    "child_id": child_info[i][0],
                    "child_index": i,
                    "child_count": d,
                }

                # All processed children are inactive.
                new_Z = maxplus_convolution(
                    Z,
                    empty_tables[i],
                    stats=stats,
                    profile=profile,
                    profile_context={
                        **context,
                        "site": "seq_inactive",
                    },
                )

                # The unique active child is among the
                # previously processed children.
                O_old = maxplus_convolution(
                    O,
                    empty_tables[i],
                    stats=stats,
                    profile=profile,
                    profile_context={
                        **context,
                        "site": "seq_active_old",
                    },
                )

                # The current child is the unique active child.
                O_new = maxplus_convolution(
                    Z,
                    active_tables[i],
                    stats=stats,
                    profile=profile,
                    profile_context={
                        **context,
                        "site": "seq_active_new",
                    },
                )

                new_O = dict(O_old)

                for q, value in O_new.items():
                    if q not in new_O or value > new_O[q]:
                        new_O[q] = value

                Z = new_Z
                O = new_O

            parent_boundary_exists = (
                (S0 & ~X) != 0
            )

            introduced_R_exists = (
                (X & ~S0) != 0
            )

            def emit(active_used, score_table):

                if not score_table:
                    return

                # The parent boundary component exists only
                # when S0 contains a complement vertex.
                #
                # Its interior R-neighbor can come from:
                #   1. selected vertices in K \\ S0;
                #   2. the unique active child.
                parent_active = int(
                    parent_boundary_exists
                    and (
                        introduced_R_exists
                        or active_used
                    )
                )

                for q_children, value in score_table.items():

                    q = q0 + q_children
                    candidate = w0 + value

                    key = (X, parent_active, q)

                    if stats is not None:
                        stats["state_update_candidates"] += 1
                        if key not in table:
                            stats["states_created"] += 1

                    update_max(table, key, candidate)

            # Emit the two possible child configurations:
            # all inactive, or exactly one active.
            emit(False, Z)
            emit(True, O)

        dp[u] = table

        if stats is not None:
            table_size = len(table)
            stats["clique_tables_processed"] += 1
            stats["dp_table_entries_total"] += table_size
            stats["max_dp_table_entries"] = max(
                stats["max_dp_table_entries"],
                table_size,
            )

    # At the root, S0 is empty, so active must be zero.
    result = {}

    for (X, active, q), value in dp[root].items():

        if active != 0:
            continue

        update_score(result, q, value)

    return result


# ============================================================
# 4. Independent brute-force induced-path checker
# ============================================================

def is_induced_path(H, path):

    for i in range(len(path)):
        for j in range(i + 2, len(path)):

            if H.has_edge(path[i], path[j]):
                return False

    return True


def is_monophonic_convex_bruteforce(H, R):
    """
    Direct definition:
    every induced path between vertices of R
    must be entirely contained in R.
    """

    R = set(R)

    if len(R) <= 1:
        return True

    for s, t in itertools.combinations(R, 2):

        for path in nx.all_simple_paths(H, s, t):

            if not is_induced_path(H, path):
                continue

            for z in path[1:-1]:

                if z not in R:
                    return False

    return True


def brute_force_optimum(H, A, vertex_weight):

    vertices = list(H.nodes())
    n = len(vertices)

    A = set(A)
    vertex_weight = vertex_weight or {}

    result = {}

    for mask in range(1 << n):

        R = {
            vertices[i]
            for i in range(n)
            if (mask >> i) & 1
        }

        if not is_monophonic_convex_bruteforce(H, R):
            continue

        q = len(A & R)

        value = sum(
            vertex_weight.get(v, 0)
            for v in R
        )

        update_score(result, q, value)

    return result


# ============================================================
# 5. Comparison
# ============================================================

def compare_one(H, A, weights):

    dp_result = solve_convex_set_dp_v2(
        H, A, weights
    )

    brute_result = brute_force_optimum(
        H, A, weights
    )

    if dp_result != brute_result:

        raise AssertionError(
            "\nDP V2 / BRUTE FORCE MISMATCH\n"
            f"n={H.number_of_nodes()}\n"
            f"nodes={list(H.nodes())}\n"
            f"edges={sorted(tuple(sorted(e)) for e in H.edges())}\n"
            f"A={sorted(A)}\n"
            f"weights={weights}\n"
            f"DP={dp_result}\n"
            f"BRUTE={brute_result}\n"
        )

    return True


# ============================================================
# 6. Exhaustive labeled graph generator
# ============================================================

def all_labeled_graphs(n):

    possible_edges = list(
        itertools.combinations(range(n), 2)
    )

    m = len(possible_edges)

    for mask in range(1 << m):

        H = nx.Graph()
        H.add_nodes_from(range(n))

        for i, edge in enumerate(possible_edges):

            if (mask >> i) & 1:
                H.add_edge(*edge)

        yield H


# ============================================================
# 7. Random chordal graph generator
# ============================================================

def random_chordal_graph(n, rng):
    """
    Construct a chordal graph incrementally.

    Each new vertex is attached to a subset of an existing
    clique. This preserves chordality.
    """

    H = nx.Graph()
    H.add_node(0)

    for v in range(1, n):

        existing_cliques = list(nx.find_cliques(H))
        chosen_clique = rng.choice(existing_cliques)

        subset = [
            z for z in chosen_clique
            if rng.random() < 0.55
        ]

        H.add_node(v)

        for z in subset:
            H.add_edge(v, z)

    if not nx.is_chordal(H):
        raise AssertionError(
            "Random chordal generator failed."
        )

    return H


# ============================================================
# 8. Experiment
# ============================================================

def run_experiment(
    max_n=5,
    random_trials=100,
    seed=20261128,
    output_dir="data/clique_tree_convex_dp_v2",
):

    rng = random.Random(seed)

    output_path = Path(output_dir)
    output_path.mkdir(parents=True, exist_ok=True)

    summary = []

    total_graphs = 0
    total_chordal = 0
    total_comparisons = 0

    start = time.time()

    # --------------------------------------------------------
    # A. Exhaustive labeled graphs.
    # --------------------------------------------------------

    for n in range(1, max_n + 1):

        n_graphs = 0
        n_chordal = 0
        n_comparisons = 0

        print(
            f"\n===== EXHAUSTIVE n={n} =====",
            flush=True,
        )

        for H in all_labeled_graphs(n):

            n_graphs += 1
            total_graphs += 1

            if not nx.is_chordal(H):
                continue

            n_chordal += 1
            total_chordal += 1

            vertices = list(H.nodes())

            A_choices = [
                set(),
                set(vertices),
                set(vertices[::2]),
                set(vertices[1::2]),
            ]

            weight_choices = [
                {v: 1 for v in vertices},
                {
                    v: (1 if v % 2 == 0 else 0)
                    for v in vertices
                },
                {
                    v: (1 if v % 2 else -1)
                    for v in vertices
                },
            ]

            for A in A_choices:
                for weights in weight_choices:

                    compare_one(H, A, weights)

                    n_comparisons += 1
                    total_comparisons += 1

        summary.append({
            "n": n,
            "all_labeled_graphs": n_graphs,
            "chordal_graphs": n_chordal,
            "comparisons": n_comparisons,
        })

        print(
            f"n={n}: graphs={n_graphs}, "
            f"chordal={n_chordal}, "
            f"comparisons={n_comparisons}",
            flush=True,
        )

    # --------------------------------------------------------
    # B. Random chordal graphs.
    # --------------------------------------------------------

    print(
        "\n===== RANDOM CHORDAL TESTS =====",
        flush=True,
    )

    random_success = 0

    for trial in range(random_trials):

        n = rng.randint(
            max(6, max_n + 1),
            max(8, max_n + 3),
        )

        H = random_chordal_graph(n, rng)
        vertices = list(H.nodes())

        A = {
            v for v in vertices
            if rng.random() < 0.5
        }

        weights = {
            v: rng.randint(-2, 3)
            for v in vertices
        }

        compare_one(H, A, weights)

        random_success += 1
        total_comparisons += 1

        if (trial + 1) % 10 == 0:
            print(
                f"random trials completed: {trial + 1}",
                flush=True,
            )

    elapsed = time.time() - start

    final = {
        "seed": seed,
        "max_n_exhaustive": max_n,
        "random_trials_requested": random_trials,
        "random_trials_passed": random_success,
        "total_labeled_graphs": total_graphs,
        "total_chordal_graphs": total_chordal,
        "total_dp_bruteforce_comparisons": total_comparisons,
        "exhaustive_summary": summary,
        "elapsed_seconds": elapsed,
        "status": "PASS",
    }

    # Batch write once at the end.
    with open(
        output_path / "summary.json",
        "w",
        encoding="utf-8",
    ) as f:
        json.dump(final, f, indent=2)

    print("\n========================================")
    print("ALL TESTS PASSED")
    print(json.dumps(final, indent=2))
    print("========================================")


if __name__ == "__main__":
    run_experiment(
        max_n=5,
        random_trials=100,
        seed=20261128,
    )
