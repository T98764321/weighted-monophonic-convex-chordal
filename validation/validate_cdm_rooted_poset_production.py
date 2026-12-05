"""Compare the production rooted-poset constructor with an independent oracle.

The oracle enumerates all simple paths to the dummy root and retains exactly
the induced paths. The production routine instead uses clique-tree separators
and full components. Connected chordal graphs with at most seven vertices are
taken from NetworkX's graph atlas.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

import networkx as nx

from cdm_general_chordal import rooted_poset_relations


def is_induced_path(G, path):
    return all(
        not G.has_edge(path[i], path[j])
        for i in range(len(path))
        for j in range(i + 2, len(path))
    )


def exact_rooted_poset_relations(G, dummy):
    """Independent definition by exhaustive induced-path enumeration."""
    relations = {(v, v) for v in G}

    for v in G:
        if v == dummy:
            continue
        for path in nx.all_simple_paths(G, v, dummy):
            if is_induced_path(G, path):
                relations.update((u, v) for u in path)

    return relations


def main():
    graph_count = 0
    rooted_instances = 0
    relation_pairs = 0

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
            dummy = ("CDM_ROOT", graph_count, root_index)
            H.add_node(dummy)
            H.add_edges_from((dummy, v) for v in clique)

            expected = exact_rooted_poset_relations(H, dummy)
            actual = rooted_poset_relations(H, dummy)
            rooted_instances += 1
            relation_pairs += len(expected)

            if actual != expected:
                missing = expected - actual
                extra = actual - expected
                raise AssertionError(
                    "ROOTED-POSET MISMATCH\\n"
                    f"n={n} edges={sorted(G.edges())}\\n"
                    f"root_clique={sorted(clique)}\\n"
                    f"missing={sorted(missing, key=str)}\\n"
                    f"extra={sorted(extra, key=str)}"
                )

    print("CONNECTED CHORDAL GRAPHS:", graph_count)
    print("ROOTED INSTANCES:", rooted_instances)
    print("RELATION PAIRS CHECKED:", relation_pairs)
    print("PRODUCTION ROOTED-POSET ORACLE: PASS")


if __name__ == "__main__":
    main()
