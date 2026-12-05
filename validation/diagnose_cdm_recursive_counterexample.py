"""Reproduce and localize the six-vertex recursive CDM counterexample.

This is a diagnostic only: it does not modify production code.
"""

from fractions import Fraction
from pathlib import Path
import sys

import networkx as nx

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

from cdm_general_chordal import (
    arc_region,
    picard_maximum_ideal,
    rooted_poset_relations,
)
from cdm_general_engine import (
    CDMContext,
    _add_initial_dummies,
    _blocking_arcs_for_root,
    _compute_arc_label,
    _contract_arc,
)


def brute_force_rooted_ideal(G, weights, root, relations):
    vertices = list(G)
    best_value = None
    best_ideal = None

    for mask in range(1 << len(vertices)):
        ideal = {
            vertices[i]
            for i in range(len(vertices))
            if mask & (1 << i)
        }
        if root not in ideal:
            continue
        if any(v in ideal and u not in ideal for u, v in relations):
            continue

        value = sum(
            (Fraction(weights.get(v, 0)) for v in ideal),
            Fraction(0),
        )
        if best_value is None or value > best_value:
            best_value = value
            best_ideal = ideal

    return best_value, best_ideal


def main():
    G = nx.Graph()
    G.add_nodes_from(range(6))
    G.add_edges_from([
        (0, 4), (1, 3), (1, 4), (2, 3),
        (2, 4), (3, 4), (4, 5),
    ])
    weights = {
        0: Fraction(-4),
        1: Fraction(3),
        2: Fraction(1),
        3: Fraction(-1),
        4: Fraction(-3),
        5: Fraction(4),
    }

    H, w = _add_initial_dummies(G, weights)
    roots = [
        d for d in H
        if H.nodes[d].get("cdm_dummy", False)
        and set(H.neighbors(d)) == {0, 4}
    ]
    if len(roots) != 1:
        raise AssertionError(f"Expected one root on clique {{0,4}}, got {roots}")
    root = roots[0]

    original_relations = rooted_poset_relations(H, root)
    expected, expected_ideal = brute_force_rooted_ideal(
        H, w, root, original_relations
    )
    print("ORIGINAL ROOT:", root)
    print("ORIGINAL OPTIMUM:", expected)
    print("ORIGINAL OPTIMAL IDEAL:", expected_ideal)

    context = CDMContext()
    _, _, arcs, _ = context.get_structure(H)
    blocking = _blocking_arcs_for_root(H, root, arcs)
    blocking.sort(
        key=lambda a: (
            len(arc_region(H, a)),
            len(a[0]),
            tuple(sorted(map(repr, a[0]))),
        )
    )
    print("INITIAL BLOCKING ARCS:", blocking)

    if not blocking:
        raise AssertionError("Expected a blocking arc in the reported case.")

    arc = blocking[0]
    label, label_value = _compute_arc_label(
        H, w, arc, context=context
    )
    region = arc_region(H, arc)
    print("CHOSEN ARC:", arc)
    print("ARC REGION:", region)
    print("COMPUTED LABEL:", label)
    print("LABEL ORIGINAL-WEIGHT VALUE:", label_value)

    Hnew, wnew, z = _contract_arc(H, w, arc, label)
    print("CONTRACTED VERTEX:", z)
    print("CONTRACTED GRAPH NODES:", list(Hnew))
    print("CONTRACTED GRAPH EDGES:", sorted(
        (repr(u), repr(v)) for u, v in Hnew.edges()
    ))
    print("CONTRACTED WEIGHTS:", wnew)

    new_relations = rooted_poset_relations(Hnew, root)
    contracted_value, contracted_ideal = picard_maximum_ideal(
        Hnew, wnew, root, relations=new_relations
    )
    print("CONTRACTED PICARD VALUE:", contracted_value)
    print("CONTRACTED PICARD IDEAL:", contracted_ideal)

    unrolled = set(contracted_ideal)
    if z in unrolled:
        unrolled.remove(z)
        unrolled.update(label)
    unrolled_value = sum(
        (Fraction(w.get(v, 0)) for v in unrolled),
        Fraction(0),
    )
    print("UNROLLED IDEAL:", unrolled)
    print("UNROLLED VALUE:", unrolled_value)
    print("OPTIMUM GAP:", expected - unrolled_value)

    if unrolled_value == expected:
        print("DIAGNOSTIC: this single contraction preserves the optimum.")
    else:
        print("DIAGNOSTIC: this single contraction loses optimality.")


if __name__ == "__main__":
    main()
