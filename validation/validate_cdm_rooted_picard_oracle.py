"""Differentially verify Picard's maximum rooted-ideal solver.

For every connected chordal graph with at most seven vertices in the NetworkX
graph atlas, add a dummy adjacent to each maximal clique. Build the production
rooted-poset relation and compare the min-cut solver's optimum against direct
enumeration of all rooted ideals. Several integer and rational weight patterns
are tested on every rooted instance.
"""

from fractions import Fraction

import networkx as nx
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

from cdm_general_chordal import (
    picard_maximum_ideal,
    rooted_poset_relations,
)


def brute_force_rooted_ideal(G, weights, root, relations):
    """Return the exact maximum over all root-containing order ideals."""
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


def weight_patterns(G, graph_index, root_index, root):
    originals = sorted(
        (v for v in G if v != root),
        key=repr,
    )
    patterns = []

    patterns.append({v: Fraction(-1) for v in G})
    patterns.append({v: Fraction(1) for v in G})

    mixed = {
        v: Fraction((7 * i + 3 * graph_index + 5 * root_index) % 9 - 4)
        for i, v in enumerate(originals)
    }
    mixed[root] = Fraction(0)
    patterns.append(mixed)

    rational = {
        v: Fraction((i % 5) - 2, 2)
        for i, v in enumerate(originals)
    }
    rational[root] = Fraction(0)
    patterns.append(rational)

    return patterns


def main():
    graph_count = 0
    rooted_instances = 0
    optimization_cases = 0
    ideal_subsets_checked = 0

    for G0 in nx.graph_atlas_g():
        n = len(G0)
        if n < 2 or n > 7 or not nx.is_connected(G0):
            continue
        if not nx.is_chordal(G0):
            continue

        G = nx.convert_node_labels_to_integers(G0)
        graph_count += 1

        for root_index, clique in enumerate(nx.find_cliques(G)):
            H = G.copy()
            root = ("PICARD_ROOT", graph_count, root_index)
            H.add_node(root)
            H.add_edges_from((root, v) for v in clique)

            relations = rooted_poset_relations(H, root)
            rooted_instances += 1

            for weights in weight_patterns(
                H, graph_count, root_index, root
            ):
                expected, _ = brute_force_rooted_ideal(
                    H, weights, root, relations
                )
                actual, ideal = picard_maximum_ideal(
                    H, weights, root, relations=relations
                )

                if root not in ideal:
                    raise AssertionError("Picard solution omits the root.")

                if any(
                    v in ideal and u not in ideal
                    for u, v in relations
                ):
                    raise AssertionError(
                        f"Picard returned a non-ideal: {ideal}"
                    )

                if actual != expected:
                    raise AssertionError(
                        "PICARD / BRUTE-FORCE MISMATCH\n"
                        f"n={n} edges={sorted(G.edges())}\n"
                        f"root_clique={sorted(clique)}\n"
                        f"weights={weights}\n"
                        f"relations={relations}\n"
                        f"Picard={actual}, ideal={ideal}\n"
                        f"brute_force={expected}"
                    )

                optimization_cases += 1
                ideal_subsets_checked += 1 << len(H)

    print("CONNECTED CHORDAL GRAPHS:", graph_count)
    print("ROOTED INSTANCES:", rooted_instances)
    print("PICARD OPTIMIZATION CASES:", optimization_cases)
    print("IDEAL SUBSETS ENUMERATED:", ideal_subsets_checked)
    print("PICARD ROOTED-IDEAL ORACLE: PASS")


if __name__ == "__main__":
    main()
