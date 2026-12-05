#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Independent verifier for private-vertex compression of the chordal
monophonic-convex clique-tree DP.

It does NOT import or modify the project DP.  For each rooted clique tree:
  1. Enumerate every partial selection directly and build the original
     D_u(X,a,q) tables from the manuscript's component-neighborhood definition.
  2. Aggregate those tables over private-vertex choices to obtain the
     target compressed tables.
  3. Independently compute compressed tables bottom-up using the proposed
     recurrence, including the all-inactive-child / active-parent branch.
  4. Compare every (Y,a,q) entry exactly.

Requires NetworkX.  Intended for small graphs only.
"""

from collections import defaultdict
from fractions import Fraction
import random
import networkx as nx


def maxplus(left, right):
    out = {}
    for q, x in left.items():
        for r, y in right.items():
            key = q + r
            value = x + y
            if key not in out or value > out[key]:
                out[key] = value
    return out


def is_clique(H, vertices):
    vertices = list(vertices)
    return all(
        H.has_edge(vertices[i], vertices[j])
        for i in range(len(vertices))
        for j in range(i + 1, len(vertices))
    )


def get_rooted_clique_tree(H):
    if not nx.is_connected(H):
        raise ValueError("This verifier currently uses connected graphs.")
    cliques = [frozenset(C) for C in nx.chordal_graph_cliques(H)]
    cliques.sort(key=lambda C: (len(C), tuple(sorted(C))))
    T0 = nx.Graph()
    T0.add_nodes_from(range(len(cliques)))
    for i in range(len(cliques)):
        for j in range(i):
            weight = len(cliques[i] & cliques[j])
            T0.add_edge(i, j, weight=weight)
    T = nx.maximum_spanning_tree(T0, weight="weight")

    root = 0
    parent = {root: None}
    order = [root]
    for u in order:
        for v in sorted(T.neighbors(u)):
            if v == parent[u]:
                continue
            parent[v] = u
            order.append(v)

    children = {u: [] for u in order}
    for v in order[1:]:
        children[parent[v]].append(v)

    S, I = {}, {}
    for u in order:
        S[u] = set() if parent[u] is None else (
            set(cliques[u]) & set(cliques[parent[u]])
        )
        I[u] = set(cliques[u]) - S[u]

    W = {}
    for u in reversed(order):
        W[u] = set(I[u])
        for c in children[u]:
            W[u].update(W[c])

    return cliques, T, parent, order, children, S, I, W


def direct_original_tables(H, A, weights, rooted):
    """Build D_u(X,a,q) by direct enumeration of partial selections."""
    cliques, T, parent, order, children, S, I, W = rooted
    A = set(A)
    D = {}

    for u in reversed(order):
        region = set(W[u]) | set(S[u])
        vertices = sorted(region)
        table = {}

        for mask in range(1 << len(vertices)):
            R = {
                vertices[i] for i in range(len(vertices))
                if (mask >> i) & 1
            }
            X = R & set(cliques[u])

            G0 = H.subgraph(region).copy()
            G0.remove_nodes_from(R)
            components = list(nx.connected_components(G0))

            boundary = None
            separator_complement = set(S[u]) - X
            if separator_complement:
                touching = [
                    C for C in components if C & separator_complement
                ]
                if len(touching) != 1:
                    raise AssertionError("Boundary component is not unique.")
                boundary = touching[0]

            feasible = True
            for C in components:
                is_boundary = boundary is not None and C is boundary
                neighborhood = set()
                for x in C:
                    neighborhood.update(H.neighbors(x))
                neighborhood.difference_update(C)
                if is_boundary:
                    neighborhood.intersection_update(region)
                if not is_clique(H, neighborhood):
                    feasible = False
                    break
            if not feasible:
                continue

            active = 0
            if boundary is not None:
                neighborhood = set()
                for x in boundary:
                    neighborhood.update(H.neighbors(x))
                neighborhood.difference_update(boundary)
                neighborhood.intersection_update(region)
                if neighborhood & set(W[u]):
                    active = 1

            q = len(R & A & set(W[u]))
            value = sum((weights.get(v, 0) for v in R & set(W[u])), 0)
            key = (frozenset(X), active, q)
            if key not in table or value > table[key]:
                table[key] = value

        D[u] = table

    return D


def private_profiles(P, A, weights):
    """
    Phi[k]: best weight of a private subset with exactly k A-vertices.
    Psi[k]: same, but the private subset must be nonempty.
    """
    P = set(P)
    A = set(A)
    outside = [v for v in P if v not in A]
    base = sum((max(weights.get(v, 0), 0) for v in outside), 0)
    a_weights = sorted(
        (weights.get(v, 0) for v in P if v in A),
        reverse=True,
    )

    phi = {0: base}
    running = base
    for k, value in enumerate(a_weights, 1):
        running += value
        phi[k] = running

    psi = {k: value for k, value in phi.items() if k > 0}
    if outside:
        positive = [
            weights.get(v, 0) for v in outside
            if weights.get(v, 0) > 0
        ]
        if positive:
            best_nonempty = sum(positive, 0)
        else:
            best_nonempty = max(weights.get(v, 0) for v in outside)
        psi[0] = best_nonempty

    return phi, psi


def aggregate_original_tables(rooted, D):
    """Target compressed table: max over all private-vertex choices."""
    cliques, T, parent, order, children, S, I, W = rooted
    hats = {}
    P_sets, J_sets, B_sets = {}, {}, {}

    for u in reversed(order):
        K = set(cliques[u])
        child_separator_union = set()
        for c in children[u]:
            child_separator_union.update(K & set(cliques[c]))

        J = set(I[u]) & child_separator_union
        P = set(I[u]) - J
        B = set(S[u]) | J
        P_sets[u], J_sets[u], B_sets[u] = P, J, B

        table = {}
        for (X, active, q), value in D[u].items():
            Y = frozenset(set(X) & B)
            key = (Y, active, q)
            if key not in table or value > table[key]:
                table[key] = value
        hats[u] = table

    return hats, P_sets, J_sets, B_sets


def compressed_recurrence(H, A, weights, rooted):
    """Compute compressed tables directly from compressed child profiles."""
    cliques, T, parent, order, children, S, I, W = rooted
    A = set(A)
    hats = {}
    P_sets, J_sets, B_sets = {}, {}, {}

    for u in reversed(order):
        K = set(cliques[u])
        child_separator_union = set()
        for c in children[u]:
            child_separator_union.update(K & set(cliques[c]))

        J = set(I[u]) & child_separator_union
        P = set(I[u]) - J
        B = set(S[u]) | J
        P_sets[u], J_sets[u], B_sets[u] = P, J, B

        child_info = []
        for c in children[u]:
            Si = K & set(cliques[c])
            projected = defaultdict(lambda: [{}, {}])
            for (Yc, active_c, q), value in hats[c].items():
                Xi = frozenset(set(Yc) & Si)
                profile = projected[Xi][active_c]
                if q not in profile or value > profile[q]:
                    profile[q] = value
            child_info.append((c, Si, projected))

        table = {}
        ordered_B = sorted(B)

        for mask in range(1 << len(ordered_B)):
            Y = frozenset(
                ordered_B[i] for i in range(len(ordered_B))
                if (mask >> i) & 1
            )
            b = int(bool(set(S[u]) - set(Y)))

            inactive_profiles = []
            active_profiles = []
            for c, Si, projected in child_info:
                Xi = frozenset(set(Y) & Si)
                entry = projected.get(Xi, [{}, {}])
                inactive_profiles.append(entry[0])
                # Active-child compatibility: X subset S_i.
                # Since P_u is disjoint from every child separator,
                # this branch has no selected private vertex at u.
                active_profiles.append(
                    entry[1] if set(Y) <= Si else {}
                )

            d = len(inactive_profiles)
            prefix = [{0: 0}]
            for profile in inactive_profiles:
                prefix.append(maxplus(prefix[-1], profile))

            suffix = [None] * (d + 1)
            suffix[d] = {0: 0}
            for i in range(d - 1, -1, -1):
                suffix[i] = maxplus(
                    inactive_profiles[i], suffix[i + 1]
                )

            local_q = len(set(Y) & J & A)
            local_w = sum(
                (weights.get(v, 0) for v in set(Y) & J), 0
            )
            phi, psi = private_profiles(P, A, weights)
            all_children_inactive = prefix[d]

            # Case 1: all children inactive.
            if b == 0:
                # No parent boundary: private choices do not affect activity.
                profile = maxplus(phi, all_children_inactive)
                for q, value in profile.items():
                    key = (Y, 0, q + local_q)
                    candidate = value + local_w
                    if key not in table or candidate > table[key]:
                        table[key] = candidate
            else:
                if set(Y) & J:
                    # A selected J-vertex already makes the parent active;
                    # private vertices are unrestricted.
                    profile = maxplus(phi, all_children_inactive)
                    for q, value in profile.items():
                        key = (Y, 1, q + local_q)
                        candidate = value + local_w
                        if key not in table or candidate > table[key]:
                            table[key] = candidate
                else:
                    # No selected J-vertex:
                    # Z=empty gives parent inactive; Z nonempty gives active.
                    for q, value in all_children_inactive.items():
                        key = (Y, 0, q)
                        if key not in table or value > table[key]:
                            table[key] = value

                    profile = maxplus(psi, all_children_inactive)
                    for q, value in profile.items():
                        key = (Y, 1, q)
                        if key not in table or value > table[key]:
                            table[key] = value

            # Case 2: exactly one active child.
            for i, (c, Si, projected) in enumerate(child_info):
                if not active_profiles[i]:
                    continue
                if not set(Y) <= Si or not (Si - set(Y)):
                    continue

                other_children = maxplus(prefix[i], suffix[i + 1])
                combined = maxplus(active_profiles[i], other_children)
                for q, value in combined.items():
                    key = (Y, b, q + local_q)
                    candidate = value + local_w
                    if key not in table or candidate > table[key]:
                        table[key] = candidate

        hats[u] = table

    return hats, P_sets, J_sets, B_sets


def compare_one(H, A, weights):
    if not nx.is_chordal(H):
        raise AssertionError("Generated graph is not chordal.")
    rooted = get_rooted_clique_tree(H)
    D = direct_original_tables(H, A, weights, rooted)
    target, P_sets, J_sets, B_sets = aggregate_original_tables(rooted, D)
    computed, _, _, _ = compressed_recurrence(H, A, weights, rooted)

    cliques, T, parent, order, children, S, I, W = rooted
    for u in order:
        if target[u] != computed[u]:
            keys = set(target[u]) | set(computed[u])
            differences = [
                (key, target[u].get(key), computed[u].get(key))
                for key in keys
                if target[u].get(key) != computed[u].get(key)
            ]
            raise AssertionError(
                "Compressed-table mismatch\n"
                f"node={u}, clique={sorted(cliques[u])}\n"
                f"S={sorted(S[u])}, I={sorted(I[u])}\n"
                f"J={sorted(J_sets[u])}, P={sorted(P_sets[u])}\n"
                f"differences={differences[:20]}"
            )
    return rooted, P_sets, J_sets, B_sets


def build_k_tree(n, omega, shape):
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
                if rng.random() < 0.55:
                    neighborhood.add(x)
        H.add_edges_from((v, x) for x in neighborhood)
    return H


def main():
    cases = 0
    nodes = 0
    nodes_with_J = 0
    nodes_with_P = 0
    max_beta = 0

    # Complete graphs, including the one-clique / B_u=empty case.
    for n in range(1, 9):
        H = nx.complete_graph(n)
        for seed in range(2):
            A = {v for v in H if (v + seed) % 2 == 0}
            weights = {
                v: (Fraction((3 * v + seed) % 9 - 4, v % 3 + 1)
                    if seed else (3 * v + seed) % 9 - 4)
                for v in H
            }
            rooted, P, J, B = compare_one(H, A, weights)
            cases += 1
            cliques, T, parent, order, children, S, I, W = rooted
            for u in order:
                nodes += 1
                nodes_with_J += bool(J[u])
                nodes_with_P += bool(P[u])
                max_beta = max(max_beta, len(B[u]))

    # Path-like, star-like, and balanced clique trees.
    for shape in ("path-like", "star-like", "balanced"):
        for n, omega in ((6, 3), (7, 3), (8, 4), (9, 4)):
            H = build_k_tree(n, omega, shape)
            for seed in range(3):
                A = {v for v in H if (v + seed) % 3 != 0}
                if seed == 1:
                    weights = {
                        v: Fraction((5 * v - 7), (v % 3) + 1)
                        for v in H
                    }
                else:
                    weights = {v: ((7 * v + seed) % 13) - 6 for v in H}
                rooted, P, J, B = compare_one(H, A, weights)
                cases += 1
                cliques, T, parent, order, children, S, I, W = rooted
                for u in order:
                    nodes += 1
                    nodes_with_J += bool(J[u])
                    nodes_with_P += bool(P[u])
                    max_beta = max(max_beta, len(B[u]))

    # Variable-separator chordal graphs, including non-k-tree structures.
    for seed in range(100):
        n = 4 + seed % 5
        H = random_chordal_graph(n, seed + 100)
        if not nx.is_connected(H):
            continue
        A = {v for v in H if (v + seed) % 2 == 0}
        if seed % 2 == 0:
            weights = {
                v: Fraction((3 * v + seed) % 13 - 6, (v % 3) + 1)
                for v in H
            }
        else:
            weights = {v: ((3 * v + seed) % 13) - 6 for v in H}
        rooted, P, J, B = compare_one(H, A, weights)
        cases += 1
        cliques, T, parent, order, children, S, I, W = rooted
        for u in order:
            nodes += 1
            nodes_with_J += bool(J[u])
            nodes_with_P += bool(P[u])
            max_beta = max(max_beta, len(B[u]))

    # Exhaustive connected chordal graphs from the NetworkX graph atlas, n<=5.
    atlas_cases = 0
    for G0 in nx.graph_atlas_g():
        n = G0.number_of_nodes()
        if not (1 <= n <= 5 and nx.is_connected(G0) and nx.is_chordal(G0)):
            continue
        H = nx.convert_node_labels_to_integers(G0)
        for seed in range(3):
            A = {v for v in H if (v + seed) % 2 == 0}
            if seed == 2:
                weights = {
                    v: Fraction(2 * v - 3, v + 1) for v in H
                }
            else:
                weights = {v: 2 * v - 3 + seed for v in H}
            rooted, P, J, B = compare_one(H, A, weights)
            cases += 1
            atlas_cases += 1
            cliques, T, parent, order, children, S, I, W = rooted
            for u in order:
                nodes += 1
                nodes_with_J += bool(J[u])
                nodes_with_P += bool(P[u])
                max_beta = max(max_beta, len(B[u]))

    print(f"PASS: {cases} graph/weight instances")
    print(f"  graph-atlas instances: {atlas_cases}")
    print(f"  clique-tree nodes checked: {nodes}")
    print(f"  nodes with nonempty J_u: {nodes_with_J}")
    print(f"  nodes with nonempty P_u: {nodes_with_P}")
    print(f"  maximum |B_u| encountered: {max_beta}")
    print("  integer and Fraction weights: PASS")
    print("  complete/path-like/star-like/balanced/variable-separator cases: PASS")


if __name__ == "__main__":
    main()
