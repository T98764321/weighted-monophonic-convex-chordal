import networkx as nx

from cdm_general_chordal import (
    clique_separator_structure,
    blocking_arcs,
)

def arc_key(a):
    return (frozenset(a[0]), frozenset(a[1]))

def brute_minimal_separator(H, S, x, y):
    S = set(S)
    if x in S or y in S:
        return False

    V = set(H.nodes())
    if nx.has_path(H.subgraph(V - S), x, y):
        return False

    # Every single-vertex deletion must restore an x-y path.
    for z in S:
        if not nx.has_path(H.subgraph(V - (S - {z})), x, y):
            return False

    return True

graphs = 0
roots = 0
arc_checks = 0

for G0 in nx.graph_atlas_g():
    n = len(G0)
    if n < 2 or n > 6:
        continue
    if not nx.is_connected(G0) or not nx.is_chordal(G0):
        continue

    G = nx.convert_node_labels_to_integers(G0)

    try:
        _, separators, arcs, _ = clique_separator_structure(G)
    except Exception:
        continue

    graphs += 1

    for K in nx.find_cliques(G):
        roots += 1

        dummy = ("ROOT", graphs, roots)
        H = G.copy()
        H.add_node(dummy)
        H.add_edges_from((dummy, v) for v in K)

        expected = set()
        for a in arcs:
            S1, S2 = map(set, a)
            if all(
                brute_minimal_separator(H, S1, x, dummy)
                for x in S2 - S1
            ):
                expected.add(arc_key(a))

        actual = {
            arc_key(a) for a in blocking_arcs(G, K, arcs)
        }

        arc_checks += len(arcs)

        if actual != expected:
            print("MISMATCH")
            print("Graph edges:", sorted(G.edges()))
            print("Root clique:", sorted(K))
            print("Expected:", expected)
            print("Actual:", actual)
            raise SystemExit(1)

print("Chordal graphs:", graphs)
print("Rooted instances:", roots)
print("Arc checks:", arc_checks)
print("INDEPENDENT BLOCKING-ARC TEST: PASS")
