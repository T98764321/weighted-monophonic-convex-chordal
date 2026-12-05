"""Exhaustive global CDM oracle on all connected chordal atlas graphs up to 7 vertices.

For each graph, enumerate all vertex subsets and test monophonic convexity
directly from induced paths. Compare several deterministic weight functions
against solve_cdm. This is a global scalar-optimum oracle; it deliberately
does not use rooted-poset ideals as a substitute for rooted convexity when
blocking arcs are present.
"""
from fractions import Fraction
from itertools import combinations
from pathlib import Path
import random
import sys

import networkx as nx

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from cdm_general_engine import solve_cdm


def is_induced_path(G, path):
    return all(
        not G.has_edge(path[i], path[j])
        for i in range(len(path))
        for j in range(i + 2, len(path))
    )


def monophonic_convex(G, X):
    X = set(X)
    for s, t in combinations(X, 2):
        for path in nx.all_simple_paths(G, s, t):
            if is_induced_path(G, path) and not set(path) <= X:
                return False
    return True


def convex_subsets(G):
    nodes = list(G)
    result = []
    for mask in range(1 << len(nodes)):
        X = {nodes[i] for i in range(len(nodes)) if mask & (1 << i)}
        if monophonic_convex(G, X):
            result.append(X)
    return result


def weight_families(nodes, graph_index):
    nodes = list(nodes)
    yield "all_negative", {v: -1 for v in nodes}
    yield "all_positive", {v: 1 for v in nodes}
    yield "mixed_periodic", {
        v: ((i * 7 + graph_index * 3) % 9) - 4
        for i, v in enumerate(nodes)
    }
    rng = random.Random(20261205 + graph_index)
    yield "mixed_random", {v: rng.randint(-4, 5) for v in nodes}


def main():
    atlas = nx.graph_atlas_g()
    tested_graphs = 0
    tested_weightings = 0
    total_convex_subsets = 0

    for graph_index, G0 in enumerate(atlas):
        n = len(G0)
        if not (2 <= n <= 7) or not nx.is_connected(G0):
            continue
        if not nx.is_chordal(G0):
            continue

        G = nx.convert_node_labels_to_integers(G0, ordering="sorted")
        feasible = convex_subsets(G)
        tested_graphs += 1
        total_convex_subsets += len(feasible)

        for family, weights in weight_families(G.nodes(), graph_index):
            expected = max(
                sum((Fraction(weights[v]) for v in X), Fraction(0))
                for X in feasible
            )
            actual, selected, _ = solve_cdm(G, weights)
            if actual != expected or not monophonic_convex(G, selected):
                raise AssertionError(
                    "GLOBAL CDM ORACLE MISMATCH: "
                    f"atlas_index={graph_index}, n={n}, "
                    f"edges={sorted(G.edges())}, family={family}, "
                    f"expected={expected}, actual={actual}, "
                    f"selected={sorted(selected)}, "
                    f"selected_convex={monophonic_convex(G, selected)}"
                )
            tested_weightings += 1

        if tested_graphs % 50 == 0:
            print(
                f"PROGRESS: graphs={tested_graphs}, "
                f"weightings={tested_weightings}"
            )

    print("CONNECTED CHORDAL GRAPHS:", tested_graphs)
    print("GLOBAL WEIGHTED INSTANCES:", tested_weightings)
    print("MONOPHONIC-CONVEX SUBSETS ENUMERATED:", total_convex_subsets)
    print("GLOBAL CDM EXHAUSTIVE ORACLE: PASS")


if __name__ == "__main__":
    main()
