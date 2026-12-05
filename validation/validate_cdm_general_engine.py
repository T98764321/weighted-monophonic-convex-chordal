import itertools
import networkx as nx

from cdm_general_engine import solve_cdm


def is_monophonic_convex(G, R):
    for s, t in itertools.combinations(R, 2):
        for path in nx.all_simple_paths(G, s, t):
            if len(path) <= 2:
                continue
            P = G.subgraph(path)
            if P.number_of_edges() == len(path) - 1:
                if not set(path) <= R:
                    return False
    return True


def brute_force(G, weights):
    vertices = list(G.nodes())
    best_value = 0
    best_set = set()

    for mask in range(1 << len(vertices)):
        R = {
            vertices[i]
            for i in range(len(vertices))
            if mask & (1 << i)
        }
        if is_monophonic_convex(G, R):
            value = sum(weights[v] for v in R)
            if value > best_value:
                best_value = value
                best_set = R

    return best_value, best_set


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

assert nx.is_chordal(G)

dp_value, dp_set, diagnostics = solve_cdm(G, weights)
bf_value, bf_set = brute_force(G, weights)

print("CDM value:", dp_value)
print("CDM set:", sorted(dp_set))
print("Brute-force value:", bf_value)
print("Brute-force set:", sorted(bf_set))
print("Root count:", sum(
    len(x["root_results"]) for x in diagnostics
))

assert dp_value == bf_value == 5
assert is_monophonic_convex(G, dp_set)
assert sum(weights[v] for v in dp_set) == dp_value

print("GENERIC CDM FIGURE 8 TEST: PASS")
