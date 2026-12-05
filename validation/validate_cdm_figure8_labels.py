import itertools
import networkx as nx

cliques = [
    {1, 2},
    {2, 3, 4},
    {2, 4, 5},
    {2, 4, 6, 7},
    {2, 4, 7, 8},
]

weights = {
    1: 1, 2: 0, 3: -1, 4: -4,
    5: -1, 6: 4, 7: -2, 8: 3,
}

G = nx.Graph()
G.add_nodes_from(weights)
for K in cliques:
    G.add_edges_from(
        (u, v) for u in K for v in K if u < v
)

def is_convex(H, R):
    """Independent induced-path definition."""
    for s, t in itertools.combinations(R, 2):
        for path in nx.all_simple_paths(H, s, t):
            if len(path) <= 2:
                continue
            P = H.subgraph(path)
            if P.number_of_edges() != len(path) - 1:
                continue
            if not set(path) <= R:
                return False
    return True

def compute_label(S1, S2):
    components = [
        set(C) for C in nx.connected_components(
            G.subgraph(set(G) - S1)
        )
    ]
    C = next(C for C in components if C & S2)
    region = S1 | C
    H = G.subgraph(region).copy()

    best_value = 0
    best_set = set()

    vertices = sorted(region)
    for mask in range(1 << len(vertices)):
        R = {
            vertices[i]
            for i in range(len(vertices))
            if mask & (1 << i)
        }

        if not S1 <= R:
            continue
        if not is_convex(H, R):
            continue

        value = sum(weights[v] for v in R)
        if value > best_value:
            best_value = value
            best_set = R

    return region, best_set, best_value

a2 = compute_label({2, 4}, {2, 4, 7})
a1 = compute_label({2}, {2, 4})

for name, result in [("a2", a2), ("a1", a1)]:
    region, label, value = result
    print(
        f"{name}: region={sorted(region)}, "
        f"label={sorted(label)}, weight={value}"
    )

assert a2[1] == {2, 4, 6, 7, 8}
assert a2[2] == 1
assert a1[1] == {2, 6}
assert a1[2] == 4

print("FIGURE 8 LABEL TEST: PASS")
