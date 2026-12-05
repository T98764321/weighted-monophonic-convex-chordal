"""Candidate-level diagnosis for the six-vertex recursive CDM counterexample.

Compares each arc-label candidate's rooted poset on the induced arc region
with the restriction of the same rooted poset on the full graph. Diagnostic
only; production code is not modified.
"""
from fractions import Fraction
from pathlib import Path
import sys

import networkx as nx

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

from cdm_general_chordal import arc_region, rooted_poset_relations, picard_maximum_ideal
from cdm_general_engine import (
    CDMContext, _add_initial_dummies, _dummy_in_clique,
    _blocking_arcs_for_root, _solve_rooted,
)


def brute_force(G, weights, root, relations, forced):
    nodes = list(G)
    best_value = None
    best_set = None
    for mask in range(1 << len(nodes)):
        X = {nodes[i] for i in range(len(nodes)) if mask & (1 << i)}
        if root not in X or not forced <= X:
            continue
        if any(v in X and u not in X for u, v in relations):
            continue
        value = sum((Fraction(weights.get(v, 0)) for v in X), Fraction(0))
        if best_value is None or value > best_value:
            best_value, best_set = value, X
    return best_value, best_set


def main():
    G = nx.Graph()
    G.add_nodes_from(range(6))
    G.add_edges_from([
        (0, 4), (1, 3), (1, 4), (2, 3),
        (2, 4), (3, 4), (4, 5),
    ])
    weights = {0: -4, 1: 3, 2: 1, 3: -1, 4: -3, 5: 4}
    H, w = _add_initial_dummies(G, weights)

    root = next(
        d for d in H
        if H.nodes[d].get("cdm_dummy", False)
        and set(H.neighbors(d)) == {0, 4}
    )
    context = CDMContext()
    _, _, arcs, _ = context.get_structure(H)
    blocking = _blocking_arcs_for_root(H, root, arcs)
    blocking.sort(key=lambda a: (
        len(arc_region(H, a)), len(a[0]),
        tuple(sorted(map(repr, a[0]))),
    ))
    arc = blocking[0]
    S1 = set(arc[0])
    region = arc_region(H, arc)
    R = H.subgraph(region).copy()
    wr = {v: w.get(v, 0) for v in R}

    cliques = context.get_structure(H)[0]
    candidates = [K for K in cliques if S1 <= K and K <= region]
    print("ROOT:", root)
    print("ARC:", arc)
    print("REGION:", sorted(map(repr, region)))
    print("S1:", sorted(map(repr, S1)))
    print("CANDIDATE COUNT:", len(candidates))

    for i, K in enumerate(candidates, 1):
        d = _dummy_in_clique(H, K)
        rel_region = rooted_poset_relations(R, d)
        rel_full = rooted_poset_relations(H, d)
        rel_full_restricted = {
            (u, v) for (u, v) in rel_full if u in R and v in R
        }
        gained = rel_region - rel_full_restricted
        lost = rel_full_restricted - rel_region

        M = sum(abs(Fraction(x)) for x in wr.values()) + 1
        forced_weights = dict(wr)
        for v in S1:
            forced_weights[v] = Fraction(forced_weights.get(v, 0)) + M

        value_region, ideal_region = brute_force(
            R, forced_weights, d, rel_region, S1
        )
        value_full, ideal_full = brute_force(
            R, forced_weights, d, rel_full_restricted, S1
        )
        recursive = _solve_rooted(
            R, forced_weights, d, context=CDMContext()
        )

        print(f"\\nCANDIDATE {i}: K={sorted(map(repr, K))}, root={d}")
        print("  induced-region relation count:", len(rel_region))
        print("  full-poset restricted relation count:", len(rel_full_restricted))
        print("  relations gained by region restriction:", sorted(map(repr, gained)))
        print("  relations lost by region restriction:", sorted(map(repr, lost)))
        print("  region-poset forced optimum:", value_region)
        print("  region-poset ideal:", sorted(map(repr, ideal_region or set())))
        print("  full-poset-restricted forced optimum:", value_full)
        print("  full-poset-restricted ideal:", sorted(map(repr, ideal_full or set())))
        print("  recursive rooted result:", sorted(map(repr, recursive)))
        print("  recursive original-weight value:", sum(
            (Fraction(wr.get(v, 0)) for v in recursive), Fraction(0)
        ))
        for pair in sorted(gained, key=lambda p: (repr(p[0]), repr(p[1]))):
            if pair[0] in {1, 2, 3, 4} and pair[1] in {1, 2, 3, 4}:
                print("  gained original-vertex relation:", pair)


if __name__ == "__main__":
    main()
