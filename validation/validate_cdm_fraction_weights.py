import sys
from fractions import Fraction
from itertools import product

import networkx as nx

sys.path.insert(0, "scripts")

import cdm_general_engine as cdm_engine
from cdm_general_engine import solve_cdm

CONTRACTION_COUNT = 0
_original_contract_arc = cdm_engine._contract_arc

def _counted_contract_arc(*args, **kwargs):
    global CONTRACTION_COUNT
    CONTRACTION_COUNT += 1
    return _original_contract_arc(*args, **kwargs)

cdm_engine._contract_arc = _counted_contract_arc

from verify_clique_tree_convex_dp_v2 import is_monophonic_convex_bruteforce


def brute_force(G, weights):
    best = None
    best_set = None
    vertices = list(G.nodes())

    for mask in range(1 << len(vertices)):
        R = {
            vertices[i]
            for i in range(len(vertices))
            if mask & (1 << i)
        }
        if not is_monophonic_convex_bruteforce(G, R):
            continue

        value = sum(
            (weights[v] for v in R),
            Fraction(0),
        )
        if best is None or value > best:
            best = value
            best_set = R

    return best, best_set


graphs = 0
comparisons = 0

for G0 in nx.graph_atlas_g():
    n = len(G0)
    if n < 1 or n > 5:
        continue
    if not nx.is_connected(G0) or not nx.is_chordal(G0):
        continue

    G = nx.convert_node_labels_to_integers(G0)
    graphs += 1

    weight_choices = [
        [Fraction(1, 2), Fraction(-2, 3), Fraction(5, 4)],
        [Fraction(-3, 2), Fraction(2, 5), Fraction(7, 3)],
    ]

    for assignment in range(2):
        choices = weight_choices[assignment]
        weights = {
            v: choices[(v + assignment) % len(choices)]
            for v in G
        }

        expected, _ = brute_force(G, weights)
        actual, selected, _ = solve_cdm(G, weights)

        actual_weight = sum(
            (weights[v] for v in selected),
            Fraction(0),
        )

        if actual != expected or actual_weight != expected:
            print("MISMATCH")
            print("n:", n)
            print("edges:", sorted(G.edges()))
            print("weights:", weights)
            print("CDM value:", actual)
            print("CDM set:", selected)
            print("Returned-set weight:", actual_weight)
            print("Brute-force value:", expected)
            raise SystemExit(1)

        comparisons += 1

print("Chordal graphs:", graphs)
print("Fraction comparisons:", comparisons)
print("Arc contractions:", CONTRACTION_COUNT)
if CONTRACTION_COUNT == 0:
    raise SystemExit(
        "FAIL: no arc contraction was exercised by the Fraction tests."
    )

print("FRACTION-WEIGHT CDM TEST: PASS")
