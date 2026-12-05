import sys
sys.path.insert(0, "scripts")

import networkx as nx

from benchmark_clique_tree_convex_dp_v2 import make_instance
from verify_clique_tree_convex_dp_v2 import (
    build_clique_tree,
    solve_convex_set_dp_v2,
    is_monophonic_convex_bruteforce,
)


def picard_ideal(H, weights, cliques, T, root):
    """Maximum-weight ideal for a rooted k-tree clique tree."""
    m = len(cliques)
    parent = {root: None}
    order = [root]

    for u in order:
        for v in T.neighbors(u):
            if v == parent[u]:
                continue
            if v in parent:
                raise AssertionError("Clique tree is not a tree")
            parent[v] = u
            order.append(v)

    if len(order) != m:
        raise AssertionError("Disconnected clique tree")

    dependencies = set()
    for v in order[1:]:
        p = parent[v]
        separator = set(cliques[v]) & set(cliques[p])
        introduced = set(cliques[v]) - set(cliques[p])

        if len(introduced) != 1:
            raise AssertionError(
                f"Not a k-tree clique extension: {len(introduced)} new vertices"
            )

        x = next(iter(introduced))
        for s in separator:
            dependencies.add((x, s))

    source, sink = ("__source__",), ("__sink__",)
    G = nx.DiGraph()
    G.add_nodes_from([source, sink])

    total_abs = sum(abs(int(weights[v])) for v in H)
    INF = total_abs + 1

    for v in H:
        w = int(weights[v])
        if w > 0:
            G.add_edge(source, v, capacity=w)
        elif w < 0:
            G.add_edge(v, sink, capacity=-w)

    for x, s in dependencies:
        G.add_edge(x, s, capacity=INF)

    _, (reachable, _) = nx.minimum_cut(
        G, source, sink, capacity="capacity",
        flow_func=nx.algorithms.flow.preflow_push,
    )

    selected = set(reachable) & set(H.nodes())
    value = sum(int(weights[v]) for v in selected)
    return value, selected


def cdm_ktree(H, weights):
    cliques, T = build_clique_tree(H)
    best_value = 0
    best_set = set()

    for root in range(len(cliques)):
        value, selected = picard_ideal(
            H, weights, cliques, T, root
        )
        if value > best_value:
            best_value, best_set = value, selected

    return best_value, best_set


cases = 0

for omega in (3, 4):
    for n in (6, 7, 8, 9, 10):
        if n < omega:
            continue
        for shape in ("path-like", "star-like", "balanced"):
            seed = 20261129 + 100000 * omega + 1000 * n + (
                ("path-like", "star-like", "balanced").index(shape)
            )
            H, A, weights = make_instance(n, omega, shape, seed)

            dp = solve_convex_set_dp_v2(H, A, weights)
            dp_opt = max(dp.values())

            cdm_opt, cdm_set = cdm_ktree(H, weights)

            if cdm_opt != dp_opt:
                raise AssertionError(
                    f"VALUE MISMATCH: omega={omega}, n={n}, "
                    f"shape={shape}, DP={dp_opt}, CDM={cdm_opt}"
                )

            if not is_monophonic_convex_bruteforce(H, cdm_set):
                raise AssertionError(
                    f"NONCONVEX SET: omega={omega}, n={n}, shape={shape}"
                )

            cases += 1
            print(
                f"PASS omega={omega} n={n} shape={shape} "
                f"opt={cdm_opt} size={len(cdm_set)}"
            )

print(f"\nALL PASS: {cases} cases")
