"""Rooted-poset oracle restricted to the no-blocking-arcs regime.

The rooted-poset/convex-set correspondence used by this check applies
without blocking arcs. Roots with one or more blocking arcs are deliberately
excluded: comparing their recursive contraction result against the
uncontracted rooted-poset ideal optimum is not a valid oracle.
General-instance correctness is checked separately by the global
monophonic-convexity oracle.
"""
from fractions import Fraction
from pathlib import Path
import sys

import networkx as nx

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

from cdm_general_chordal import rooted_poset_relations
from cdm_general_engine import (
    CDMContext, _add_initial_dummies, _blocking_arcs_for_root, _solve_rooted,
)


def brute_force_rooted_ideal(G, weights, root, relations):
    vertices = list(G)
    best_value = None
    best_ideal = None
    for mask in range(1 << len(vertices)):
        ideal = {vertices[i] for i in range(len(vertices)) if mask & (1 << i)}
        if root not in ideal:
            continue
        if any(v in ideal and u not in ideal for u, v in relations):
            continue
        value = sum((Fraction(weights.get(v, 0)) for v in ideal), Fraction(0))
        if best_value is None or value > best_value:
            best_value, best_ideal = value, ideal
    return best_value, best_ideal


def make_weight_patterns(G, graph_index):
    originals = sorted(G.nodes())
    return [
        {v: Fraction(-1) for v in originals},
        {v: Fraction(1) for v in originals},
        {v: Fraction((7 * i + 3 * graph_index) % 9 - 4)
         for i, v in enumerate(originals)},
        {v: Fraction((i % 5) - 2, 2) for i, v in enumerate(originals)},
    ]


def main():
    graph_count = 0
    total_root_weight_instances = 0
    eligible_root_weight_instances = 0
    skipped_blocking_root_weight_instances = 0
    ideal_subsets_checked = 0

    for G0 in nx.graph_atlas_g():
        n = len(G0)
        if n < 2 or n > 7 or not nx.is_connected(G0) or not nx.is_chordal(G0):
            continue

        G = nx.convert_node_labels_to_integers(G0)
        graph_index = graph_count
        graph_count += 1

        for pattern_index, original_weights in enumerate(make_weight_patterns(G, graph_index)):
            H, weights = _add_initial_dummies(G, original_weights)
            roots = [v for v in H if H.nodes[v].get("cdm_dummy", False)]
            context = CDMContext()
            _, _, arcs, _ = context.get_structure(H)

            for root_index, root in enumerate(roots):
                total_root_weight_instances += 1
                if _blocking_arcs_for_root(H, root, arcs):
                    skipped_blocking_root_weight_instances += 1
                    continue

                relations = rooted_poset_relations(H, root)
                expected, _ = brute_force_rooted_ideal(H, weights, root, relations)
                selected = _solve_rooted(H, weights, root, context=context)
                actual = sum((Fraction(weights.get(v, 0)) for v in selected), Fraction(0))

                if root not in selected:
                    raise AssertionError(
                        f"Root omitted: graph={graph_index}, root={root_index}, "
                        f"pattern={pattern_index}"
                    )
                if any(v in selected and u not in selected for u, v in relations):
                    raise AssertionError(
                        f"Non-ideal returned: graph={graph_index}, root={root_index}, "
                        f"pattern={pattern_index}, selected={selected}"
                    )
                if actual != expected:
                    raise AssertionError(
                        "NO-BLOCKING ROOTED-POSЕT MISMATCH: "
                        f"n={n}, graph={graph_index}, edges={sorted(G.edges())}, "
                        f"root={root_index}, pattern={pattern_index}, "
                        f"expected={expected}, actual={actual}"
                    )
                if context.stats["contractions"] != 0:
                    raise AssertionError("A no-blocking root unexpectedly contracted.")

                eligible_root_weight_instances += 1
                ideal_subsets_checked += 1 << len(H)

    print("CONNECTED CHORDAL GRAPHS:", graph_count)
    print("TOTAL ROOT/WEIGHT INSTANCES:", total_root_weight_instances)
    print("NO-BLOCKING ROOT/WEIGHT INSTANCES:", eligible_root_weight_instances)
    print("SKIPPED BLOCKING ROOT/WEIGHT INSTANCES:", skipped_blocking_root_weight_instances)
    print("IDEAL SUBSETS ENUMERATED:", ideal_subsets_checked)
    print("NO-BLOCKING ROOTED-POSЕT ORACLE: PASS")


if __name__ == "__main__":
    main()
