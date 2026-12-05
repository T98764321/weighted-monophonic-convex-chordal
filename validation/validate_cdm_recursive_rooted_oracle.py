"""End-to-end oracle for recursive rooted CDM contraction and unrolling.

For each connected chordal graph with at most seven vertices in the NetworkX
graph atlas, add one marked dummy to every original maximal clique. For every
root dummy, compare the recursive solver with direct enumeration of all
root-containing ideals in the original (uncontracted) graph.
"""

from fractions import Fraction
from pathlib import Path
import sys

import networkx as nx

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

from cdm_general_chordal import rooted_poset_relations
from cdm_general_engine import (
    CDMContext,
    _add_initial_dummies,
    _solve_rooted,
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


def make_weight_patterns(G, graph_index):
    originals = sorted(G.nodes())
    patterns = [
        {v: Fraction(-1) for v in originals},
        {v: Fraction(1) for v in originals},
        {
            v: Fraction((7 * i + 3 * graph_index) % 9 - 4)
            for i, v in enumerate(originals)
        },
        {
            v: Fraction((i % 5) - 2, 2)
            for i, v in enumerate(originals)
        },
    ]
    return patterns


def main():
    graph_count = 0
    rooted_instances = 0
    recursive_cases = 0
    ideal_subsets_checked = 0
    contraction_cases = 0
    max_contractions = 0

    for G0 in nx.graph_atlas_g():
        n = len(G0)
        if n < 2 or n > 7 or not nx.is_connected(G0):
            continue
        if not nx.is_chordal(G0):
            continue

        G = nx.convert_node_labels_to_integers(G0)
        graph_index = graph_count
        graph_count += 1

        for pattern_index, original_weights in enumerate(
            make_weight_patterns(G, graph_index)
        ):
            H, weights = _add_initial_dummies(G, original_weights)
            roots = [
                v for v in H
                if H.nodes[v].get("cdm_dummy", False)
            ]

            for root_index, root in enumerate(roots):
                relations = rooted_poset_relations(H, root)
                expected, _ = brute_force_rooted_ideal(
                    H, weights, root, relations
                )

                context = CDMContext()
                selected = _solve_rooted(
                    H, weights, root, context=context
                )
                actual = sum(
                    (Fraction(weights.get(v, 0)) for v in selected),
                    Fraction(0),
                )

                if root not in selected:
                    raise AssertionError(
                        f"Root omitted: graph={graph_index}, "
                        f"root={root_index}, pattern={pattern_index}"
                    )

                if any(
                    v in selected and u not in selected
                    for u, v in relations
                ):
                    raise AssertionError(
                        "Recursive solver returned a non-ideal: "
                        f"graph={graph_index}, root={root_index}, "
                        f"pattern={pattern_index}, selected={selected}"
                    )

                if actual != expected:
                    raise AssertionError(
                        "RECURSIVE ROOTED CDM MISMATCH\n"
                        f"n={n}, graph_index={graph_index}\n"
                        f"edges={sorted(G.edges())}\n"
                        f"root_index={root_index}, root_clique="
                        f"{sorted(v for v in H.neighbors(root))}\n"
                        f"pattern={pattern_index}, weights={original_weights}\n"
                        f"expected={expected}, actual={actual}\n"
                        f"selected={selected}\n"
                        f"contractions={context.stats['contractions']}"
                    )

                rooted_instances += 1
                recursive_cases += 1
                ideal_subsets_checked += 1 << len(H)
                contraction_cases += int(context.stats["contractions"] > 0)
                max_contractions = max(
                    max_contractions,
                    context.stats["contractions"],
                )

    print("CONNECTED CHORDAL GRAPHS:", graph_count)
    print("ROOTED GRAPH/WEIGHT INSTANCES:", rooted_instances)
    print("RECURSIVE ROOTED SOLVES:", recursive_cases)
    print("IDEAL SUBSETS ENUMERATED:", ideal_subsets_checked)
    print("CASES USING CONTRACTION:", contraction_cases)
    print("MAXIMUM CONTRACTIONS IN ONE SOLVE:", max_contractions)
    print("RECURSIVE ROOTED CDM ORACLE: PASS")


if __name__ == "__main__":
    main()
