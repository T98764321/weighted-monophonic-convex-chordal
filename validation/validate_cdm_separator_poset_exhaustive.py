import sys
import itertools
sys.path.insert(0, "scripts")

import networkx as nx

from cdm_general_chordal import _is_minimal_uv_separator


def induced_path_relations(H, root):
    rel = {(v, v) for v in H}
    for v in H:
        if v == root:
            continue
        for path in nx.all_simple_paths(H, v, root):
            if all(
                not H.has_edge(path[i], path[j])
                for i in range(len(path))
                for j in range(i + 2, len(path))
            ):
                rel.update((u, v) for u in path)
    return rel


def separator_relations(H, root):
    rel = {(v, v) for v in H}
    rel.update((root, v) for v in H)

    vertices = set(H) - {root}
    for v in vertices:
        candidates = vertices - {v}
        for u in candidates:
            others = candidates - {u}
            found = False
            for r in range(len(others) + 1):
                for subset in itertools.combinations(others, r):
                    S = set(subset) | {u}
                    if _is_minimal_uv_separator(H, S, v, root):
                        found = True
                        break
                if found:
                    break
            if found:
                rel.add((u, v))
    return rel


total_graphs = 0
total_roots = 0
total_pairs = 0

for G0 in nx.graph_atlas_g():
    n = len(G0)
    if n < 2 or n > 5 or not nx.is_connected(G0):
        continue
    if not nx.is_chordal(G0):
        continue

    G = nx.convert_node_labels_to_integers(G0)
    total_graphs += 1

    for K in nx.find_cliques(G):
        H = G.copy()
        root = ("ROOT", total_roots)
        H.add_node(root)
        H.add_edges_from((root, v) for v in K)

        exact = induced_path_relations(H, root)
        candidate = separator_relations(H, root)

        total_roots += 1
        total_pairs += len(exact)

        if exact != candidate:
            print("\nCOUNTEREXAMPLE")
            print("n =", n, "edges =", sorted(G.edges()))
            print("root clique =", sorted(K))
            print("missing =", exact - candidate)
            print("extra =", candidate - exact)
            raise SystemExit(1)

print("CONNECTED CHORDAL GRAPHS:", total_graphs)
print("ROOTED INSTANCES:", total_roots)
print("RELATION COMPARISONS:", total_pairs)
print("SEPARATOR CHARACTERIZATION: PASS")
