import itertools
import networkx as nx

from cdm_general_engine import solve_cdm


def is_monophonic_convex(G, R):
    R = set(R)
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
    V = list(G.nodes())
    best = 0
    best_set = set()

    for mask in range(1 << len(V)):
        R = {V[i] for i in range(len(V)) if mask & (1 << i)}
        if is_monophonic_convex(G, R):
            value = sum(weights[v] for v in R)
            if value > best:
                best = value
                best_set = R

    return best, best_set


tested = 0
total_graphs = 0

for n in range(1, 6):
    V = list(range(n))
    edges = list(itertools.combinations(V, 2))

    for graph_mask in range(1 << len(edges)):
        G = nx.Graph()
        G.add_nodes_from(V)
        G.add_edges_from(
            edges[i] for i in range(len(edges))
            if graph_mask & (1 << i)
        )
        total_graphs += 1

        if not nx.is_chordal(G):
            continue

        for trial in range(2):
            weights = {
                v: ((graph_mask * 7 + v * 11 + trial * 13) % 9) - 4
                for v in V
            }
            # Keep weights in {-4,...,4}.
            expected, _ = brute_force(G, weights)

            try:
                actual, selected, _ = solve_cdm(G, weights)
            except Exception:
                print("EXCEPTION")
                print("n =", n, "mask =", graph_mask, "trial =", trial)
                print("edges =", sorted(G.edges()))
                raise

            if actual != expected:
                print("MISMATCH")
                print("n =", n, "mask =", graph_mask, "trial =", trial)
                print("edges =", sorted(G.edges()))
                print("weights =", weights)
                print("CDM =", actual, sorted(selected))
                print("brute force =", expected)
                raise SystemExit(1)

            if not is_monophonic_convex(G, selected):
                print("NONCONVEX OUTPUT")
                print("n =", n, "mask =", graph_mask, "trial =", trial)
                print("edges =", sorted(G.edges()))
                print("weights =", weights)
                print("selected =", sorted(selected))
                raise SystemExit(1)

            if sum(weights[v] for v in selected) != actual:
                raise AssertionError("Returned set weight does not match objective.")

            tested += 1

    print(f"n={n}: completed; cumulative comparisons={tested}")

print("Total labeled graphs examined:", total_graphs)
print("Chordal graph/weight comparisons:", tested)
print("EXHAUSTIVE CDM DIFFERENTIAL TEST: PASS")
