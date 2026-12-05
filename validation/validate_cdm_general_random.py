import itertools
import random
import networkx as nx

from cdm_general_engine import solve_cdm

SEED = 20261130
rng = random.Random(SEED)


def generate_chordal(n):
    k = rng.randint(2, min(4, n - 1))
    G = nx.complete_graph(k)

    for v in range(k, n):
        cliques = list(nx.find_cliques(G))
        K = rng.choice(cliques)
        size = rng.randint(1, len(K))
        N = rng.sample(list(K), size)
        G.add_node(v)
        G.add_edges_from((v, u) for u in N)

    assert nx.is_chordal(G)
    return G


def is_convex(G, R):
    R = set(R)
    for s, t in itertools.combinations(R, 2):
        for path in nx.all_simple_paths(G, s, t):
            if len(path) > 2 and G.subgraph(path).number_of_edges() == len(path) - 1:
                if not set(path) <= R:
                    return False
    return True


def brute_force(G, w):
    V = list(G)
    best = 0
    best_set = set()

    for mask in range(1 << len(V)):
        R = {V[i] for i in range(len(V)) if mask & (1 << i)}
        if is_convex(G, R):
            value = sum(w[v] for v in R)
            if value > best:
                best, best_set = value, R

    return best, best_set


tested = 0

for n in (6, 7, 8):
    for instance in range(30):
        G = generate_chordal(n)

        for trial in range(2):
            if trial == 0:
                w = {v: rng.randint(-5, 7) for v in G}
            else:
                w = {v: rng.choice([-5, -3, -1, 0, 1, 3, 5]) for v in G}

            expected, _ = brute_force(G, w)

            try:
                actual, selected, _ = solve_cdm(G, w)
            except Exception:
                print("EXCEPTION", n, instance, trial)
                print("edges =", sorted(G.edges()))
                print("weights =", w)
                raise

            if actual != expected or not is_convex(G, selected):
                print("MISMATCH", n, instance, trial)
                print("edges =", sorted(G.edges()))
                print("weights =", w)
                print("CDM =", actual, sorted(selected))
                print("brute force =", expected)
                raise SystemExit(1)

            assert sum(w[v] for v in selected) == actual
            tested += 1

    print(f"n={n}: 30 graphs completed; comparisons={tested}")

print("Random chordal graphs:", 90)
print("Comparisons:", tested)
print("RANDOM CDM DIFFERENTIAL TEST: PASS")
