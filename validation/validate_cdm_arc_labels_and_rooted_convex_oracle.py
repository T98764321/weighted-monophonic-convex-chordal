"""Direct convex-set oracle for CDM arc labels and rooted contractions.

Unlike a rooted-poset oracle, this test enumerates monophonic-convex sets
directly by the component-neighborhood characterization. It checks:
  (1) every computed arc label against the exact S1-rooted optimum on G⊖a;
  (2) every root-dummy recursive solution against the exact rooted-convex
      optimum in the original extended graph, including blocking-arc cases.
The test is intentionally bounded to small graph-atlas instances.
"""
from fractions import Fraction
from itertools import combinations
from pathlib import Path
import sys

import networkx as nx

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

from cdm_general_chordal import arc_region
from cdm_general_engine import (
    CDMContext,
    _add_initial_dummies,
    _compute_arc_label,
    _solve_rooted,
)


def is_monophonic_convex(G, X):
    X = set(X)
    outside = set(G) - X
    for component in nx.connected_components(G.subgraph(outside)):
        boundary = set()
        for v in component:
            boundary.update(set(G.neighbors(v)) & X)
        if any(
            not G.has_edge(u, v)
            for i, u in enumerate(boundary)
            for v in list(boundary)[i + 1:]
        ):
            return False
    return True


def exact_rooted_convex_optimum(G, weights, root, forced=()):
    """Enumerate all convex sets containing root and all forced vertices."""
    vertices = list(G)
    required = set(forced) | {root}
    required_mask = sum(1 << i for i, v in enumerate(vertices) if v in required)
    best_value = None
    best_set = None
    for mask in range(1 << len(vertices)):
        if mask & required_mask != required_mask:
            continue
        selected = {
            vertices[i] for i in range(len(vertices))
            if mask & (1 << i)
        }
        if not is_monophonic_convex(G, selected):
            continue
        value = sum(
            (Fraction(weights.get(v, 0)) for v in selected),
            Fraction(0),
        )
        if best_value is None or value > best_value:
            best_value, best_set = value, selected
    return best_value, best_set


def exact_forced_convex_optimum(G, weights, forced, root):
    """Enumerate convex sets containing the forced separator and root dummy."""
    vertices = list(G)
    required = set(forced) | {root}
    required_mask = sum(1 << i for i, v in enumerate(vertices) if v in required)
    best_value = None
    best_set = None
    for mask in range(1 << len(vertices)):
        if mask & required_mask != required_mask:
            continue
        selected = {
            vertices[i] for i, v in enumerate(vertices)
            if mask & (1 << i)
        }
        if not is_monophonic_convex(G, selected):
            continue
        value = sum(
            (Fraction(weights.get(v, 0)) for v in selected),
            Fraction(0),
        )
        if best_value is None or value > best_value:
            best_value, best_set = value, selected
    return best_value, best_set


def weight_patterns(G, graph_index):
    vertices = list(G)
    yield "all_negative", {v: Fraction(-1) for v in vertices}
    yield "all_positive", {v: Fraction(1) for v in vertices}
    yield "mixed", {
        v: Fraction(((7 * i + 3 * graph_index) % 9) - 4)
        for i, v in enumerate(vertices)
    }


def main():
    max_n = 6
    graph_count = 0
    weighted_graphs = 0
    root_cases = 0
    blocking_root_cases = 0
    arc_label_cases = 0
    label_subsets = 0
    rooted_subsets = 0

    for atlas_index, G0 in enumerate(nx.graph_atlas_g()):
        n = len(G0)
        if not (2 <= n <= max_n) or not nx.is_connected(G0):
            continue
        if not nx.is_chordal(G0):
            continue

        G = nx.convert_node_labels_to_integers(G0, ordering="sorted")
        graph_count += 1

        for pattern_name, original_weights in weight_patterns(G, atlas_index):
            H, weights = _add_initial_dummies(G, original_weights)
            context = CDMContext()
            _, _, arcs, _ = context.get_structure(H)
            roots = [
                v for v in H
                if H.nodes[v].get("cdm_dummy", False)
            ]

            # Directly verify every Algorithm-2 arc label.
            for arc in arcs:
                S1 = set(arc[0])
                region = arc_region(H, arc)
                subgraph = H.subgraph(region).copy()
                label, reported_value = _compute_arc_label(
                    H, weights, arc, context=context
                )
                candidate_roots = [
                    v for v in H
                    if H.nodes[v].get("cdm_dummy", False)
                    and v in next(
                        (K for K in context.get_structure(H)[0]
                         if S1 <= K <= region and v in K),
                        set(),
                    )
                ]
                # The label is the best S1-forced rooted solution over
                # all candidate maximal cliques, not a single root.
                expected_value = None
                expected_set = None
                for candidate_root in candidate_roots:
                    value, candidate_set = exact_forced_convex_optimum(
                        subgraph, weights, S1, candidate_root
                    )
                    if expected_value is None or value > expected_value:
                        expected_value, expected_set = value, candidate_set
                label_value = sum(
                    (Fraction(weights.get(v, 0)) for v in label),
                    Fraction(0),
                )
                if (
                    expected_value is None
                    or not S1 <= label
                    or not label <= region
                    or not is_monophonic_convex(subgraph, label)
                    or label_value != expected_value
                    or reported_value != expected_value
                ):
                    raise AssertionError(
                        "ARC LABEL ORACLE MISMATCH: "
                        f"n={n}, atlas_index={atlas_index}, "
                        f"weights={pattern_name}, arc={arc}, "
                        f"expected={expected_value}, "
                        f"reported={reported_value}, "
                        f"label_value={label_value}, label={label}"
                    )
                arc_label_cases += 1
                label_subsets += 1 << len(subgraph)

            # Directly verify every root, including roots with blocking arcs.
            for root in roots:
                _, _, current_arcs, _ = context.get_structure(H)
                is_blocking = bool(
                    context.get_structure(H)[2]
                    and __import__(
                        "cdm_general_engine"
                    )._blocking_arcs_for_root(H, root, current_arcs)
                )
                expected_value, _ = exact_rooted_convex_optimum(
                    H, weights, root
                )
                selected_with_auxiliaries = _solve_rooted(
                    H, weights, root, context=context
                )
                selected = selected_with_auxiliaries & set(H)
                actual_value = sum(
                    (Fraction(weights.get(v, 0)) for v in selected),
                    Fraction(0),
                )
                if root not in selected or not is_monophonic_convex(H, selected):
                    raise AssertionError(
                        "ROOTED SOLUTION INFEASIBLE: "
                        f"n={n}, atlas_index={atlas_index}, "
                        f"weights={pattern_name}, root={root}, "
                        f"selected={selected}"
                    )
                if actual_value != expected_value:
                    raise AssertionError(
                        "DIRECT ROOTED-CONVEX ORACLE MISMATCH: "
                        f"n={n}, atlas_index={atlas_index}, "
                        f"edges={sorted(G.edges())}, "
                        f"weights={pattern_name}, root={root}, "
                        f"expected={expected_value}, actual={actual_value}, "
                        f"selected={selected}"
                    )
                root_cases += 1
                rooted_subsets += 1 << len(H)
                if is_blocking:
                    blocking_root_cases += 1

            weighted_graphs += 1

        if graph_count % 25 == 0:
            print(
                f"PROGRESS: graphs={graph_count}, "
                f"weighted_graphs={weighted_graphs}, "
                f"root_cases={root_cases}, "
                f"arc_labels={arc_label_cases}"
            )

    print("MAX ORIGINAL VERTICES:", max_n)
    print("CONNECTED CHORDAL GRAPHS:", graph_count)
    print("WEIGHTED GRAPH INSTANCES:", weighted_graphs)
    print("ARC LABEL INSTANCES:", arc_label_cases)
    print("ARC-LABEL SUBSETS ENUMERATED:", label_subsets)
    print("ROOTED-CONVEX INSTANCES:", root_cases)
    print("ROOTED INSTANCES WITH BLOCKING ARCS:", blocking_root_cases)
    print("ROOTED SUBSETS ENUMERATED:", rooted_subsets)
    print("DIRECT ARC-LABEL / ROOTED-CONVEX ORACLE: PASS")


if __name__ == "__main__":
    main()
