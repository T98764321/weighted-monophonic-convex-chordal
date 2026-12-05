import sys
sys.path.insert(0, "scripts")

import itertools
import networkx as nx

from cdm_general_chordal import _is_minimal_uv_separator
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

for i, K in enumerate(cliques):
    H = G.copy()
    root = ("CDM_ROOT", i)
    H.add_node(root)
    H.add_edges_from((root, v) for v in K)

    exact = {(v, v) for v in H}
    for v in H:
        if v != root:
            for u in _induced_path_vertices(H, v, root):
                exact.add((u, v))

    separator_poset = {(v, v) for v in H}
    internal = set(H) - {root}

    for v in internal:
        candidates = internal - {v}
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
                separator_poset.add((u, v))

    missing = exact - separator_poset
    extra = separator_poset - exact

    print("\nROOT:", sorted(K))
    print("Exact:", len(exact), "Separator characterization:",
          len(separator_poset))
    print("Missing:", len(missing), "Extra:", len(extra))
    if missing:
        print("Missing examples:", list(missing)[:10])
    if extra:
        print("Extra examples:", list(extra)[:10])
    print("MATCH:", "PASS" if not missing and not extra else "FAIL")
