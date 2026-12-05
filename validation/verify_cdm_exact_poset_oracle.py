import sys
sys.path.insert(0, "scripts")

import networkx as nx

from cdm_general_chordal import _induced_path_vertices

cliques = [
    {1, 2},
    {2, 3, 4},
    {2, 4, 5},
    {2, 4, 6, 7},
    {2, 4, 7, 8},
]

G = nx.Graph()
G.add_nodes_from(range(1, 9))
for K in cliques:
    G.add_edges_from(
        (u, v) for u in K for v in K if u < v
    )


def is_induced_path(H, path):
    return all(
        not H.has_edge(path[i], path[j])
        for i in range(len(path))
        for j in range(i + 2, len(path))
    )


def exact_poset_by_enumeration(H, root):
    relations = {(v, v) for v in H}
    witnesses = {}

    for v in H:
        if v == root:
            continue

        for path in nx.all_simple_paths(H, v, root):
            if not is_induced_path(H, path):
                continue

            for u in path:
                relations.add((u, v))
                witnesses.setdefault((u, v), path)

    return relations, witnesses


for i, K in enumerate(cliques):
    H = G.copy()
    root = ("CDM_ROOT", i)
    H.add_node(root)
    H.add_edges_from((root, v) for v in K)

    exact, witnesses = exact_poset_by_enumeration(H, root)

    helper = {(v, v) for v in H}
    for v in H:
        if v != root:
            for u in _induced_path_vertices(H, v, root):
                helper.add((u, v))

    print("\nROOT:", sorted(K))
    print("Independent exact relations:", len(exact))
    print("Helper relations:", len(helper))
    print("Helper missing:", len(exact - helper))
    print("Helper extra:", len(helper - exact))

    for pair in sorted(
        exact ^ helper, key=lambda p: (str(p[0]), str(p[1]))
    ):
        print(
            "  DISAGREE:", pair,
            "independent witness:", witnesses.get(pair)
        )

    if i == 1:
        for pair in [(2, 5), (4, 5), (2, 1)]:
            print(
                "  CHECK", pair,
                "exact =", pair in exact,
                "witness =", witnesses.get(pair)
            )

    print("ORACLE:", "PASS" if exact == helper else "MISMATCH")
