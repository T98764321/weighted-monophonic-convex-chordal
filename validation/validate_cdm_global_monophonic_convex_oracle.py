"""Independent global monophonic-convexity oracle for the six-vertex case.

Enumerates every vertex subset, tests the defining induced-path convexity
condition directly, and compares the optimum with solve_cdm.
"""
from fractions import Fraction
from pathlib import Path
import sys

import networkx as nx

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from cdm_general_engine import solve_cdm


def is_induced_path(G, path):
    for i in range(len(path)):
        for j in range(i + 2, len(path)):
            if G.has_edge(path[i], path[j]):
                return False
    return True


def monophonic_convex(G, X):
    X = set(X)
    for s in X:
        for t in X:
            if s >= t:
                continue
            for path in nx.all_simple_paths(G, s, t):
                if is_induced_path(G, path) and not set(path) <= X:
                    return False
    return True


def brute_force_global(G, weights):
    nodes = list(G)
    best = None
    optima = []
    feasible_count = 0
    for mask in range(1 << len(nodes)):
        X = {nodes[i] for i in range(len(nodes)) if mask & (1 << i)}
        if not monophonic_convex(G, X):
            continue
        feasible_count += 1
        value = sum((Fraction(weights.get(v, 0)) for v in X), Fraction(0))
        if best is None or value > best:
            best, optima = value, [X]
        elif value == best:
            optima.append(X)
    return best, optima, feasible_count


def main():
    G = nx.Graph()
    G.add_nodes_from(range(6))
    G.add_edges_from([
        (0, 4), (1, 3), (1, 4), (2, 3),
        (2, 4), (3, 4), (4, 5),
    ])
    weights = {
        0: Fraction(-4), 1: Fraction(3), 2: Fraction(1),
        3: Fraction(-1), 4: Fraction(-3), 5: Fraction(4),
    }

    expected, optima, feasible = brute_force_global(G, weights)
    actual, selected, diagnostics = solve_cdm(G, weights)

    print("GRAPH CHORDAL:", nx.is_chordal(G))
    print("SUBSETS CHECKED:", 1 << len(G))
    print("MONOPHONIC-CONVEX SUBSETS:", feasible)
    print("GLOBAL BRUTE-FORCE OPTIMUM:", expected)
    print("GLOBAL OPTIMAL CONVEX SETS:", [
        sorted(X) for X in optima
    ])
    print("PRODUCTION solve_cdm VALUE:", actual)
    print("PRODUCTION solve_cdm SET:", sorted(selected))
    print("PRODUCTION SET IS MONOPHONIC-CONVEX:", monophonic_convex(G, selected))
    print("ROOT VALUES:", [
        (str(value), sorted(v for v in X if isinstance(v, int)))
        for component in diagnostics
        for _, value, X in component["root_results"]
    ])
    if actual == expected and monophonic_convex(G, selected):
        print("GLOBAL MONOPHONIC-CONVEX ORACLE: PASS")
    else:
        print("GLOBAL MONOPHONIC-CONVEX ORACLE: FAIL")


if __name__ == "__main__":
    main()
