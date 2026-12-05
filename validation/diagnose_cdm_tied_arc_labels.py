"""Test whether tied optimal arc labels change the recursive CDM result.

Diagnostic only. Enumerates all optimal forced labels for the reported
six-vertex counterexample, contracts with each label, and resolves the
contracted root problem exactly with the production Picard routine.
"""
from fractions import Fraction
from pathlib import Path
import sys

import networkx as nx

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

from cdm_general_chordal import (
    arc_region, rooted_poset_relations, picard_maximum_ideal,
)
from cdm_general_engine import (
    CDMContext, _add_initial_dummies, _blocking_arcs_for_root,
    _contract_arc, _dummy_in_clique,
)


def all_optimal_forced_ideals(G, weights, root, relations, forced):
    nodes = list(G)
    best = None
    ideals = []
    for mask in range(1 << len(nodes)):
        X = {nodes[i] for i in range(len(nodes)) if mask & (1 << i)}
        if root not in X or not forced <= X:
            continue
        if any(v in X and u not in X for u, v in relations):
            continue
        value = sum((Fraction(weights.get(v, 0)) for v in X), Fraction(0))
        if best is None or value > best:
            best, ideals = value, [X]
        elif value == best:
            ideals.append(X)
    return best, ideals


def main():
    G = nx.Graph()
    G.add_nodes_from(range(6))
    G.add_edges_from([
        (0, 4), (1, 3), (1, 4), (2, 3),
        (2, 4), (3, 4), (4, 5),
    ])
    weights = {
        0: Fraction(-4), 1: Fraction(3), 2: Fraction(1),
        3: Fraction(-1), 4: Fraction(-3), 5: Fraction(4),
    }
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

    candidates = [
        K for K in context.get_structure(H)[0]
        if S1 <= K and K <= region
    ]
    print("ORIGINAL ROOT:", root)
    print("ARC:", arc)
    print("ORIGINAL ROOTED OPTIMUM:", 5)

    for idx, K in enumerate(candidates, 1):
        d = _dummy_in_clique(H, K)
        rel = rooted_poset_relations(R, d)
        M = sum((abs(Fraction(x)) for x in wr.values()), Fraction(0)) + 1
        forced_weights = dict(wr)
        for v in S1:
            forced_weights[v] = Fraction(forced_weights.get(v, 0)) + M

        label_optimum, labels = all_optimal_forced_ideals(
            R, forced_weights, d, rel, S1
        )
        print(f"\nCANDIDATE {idx}: clique={sorted(map(repr, K))}")
        print("FORCED LABEL OPTIMUM:", label_optimum)
        print("NUMBER OF TIED OPTIMAL LABELS:", len(labels))

        seen = set()
        for j, label in enumerate(labels, 1):
            signature = frozenset(label)
            if signature in seen:
                continue
            seen.add(signature)
            label_value = sum(
                (Fraction(wr.get(v, 0)) for v in label), Fraction(0)
            )
            Hc, wc, z = _contract_arc(H, w, arc, label)
            relc = rooted_poset_relations(Hc, root)
            contracted_value, contracted_ideal = picard_maximum_ideal(
                Hc, wc, root, relations=relc
            )
            unrolled = set(contracted_ideal)
            if z in unrolled:
                unrolled.remove(z)
                unrolled.update(label)
            original_value = sum(
                (Fraction(w.get(v, 0)) for v in unrolled if v in G),
                Fraction(0),
            )
            print(f"  LABEL {j}: size={len(label)}, original-label-value={label_value}")
            print("    label:", sorted(map(repr, label)))
            print("    contracted optimum:", contracted_value)
            print("    unrolled original value:", original_value)
            print("    unrolled original vertices:", sorted(v for v in unrolled if v in G))
            print("    matches original optimum:", original_value == 5)


if __name__ == "__main__":
    main()
