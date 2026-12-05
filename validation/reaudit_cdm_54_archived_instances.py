"""Re-audit all 54 archived general-chordal CDM/DP instances.

Reconstructs each graph and weight function from the archived instance JSON,
reruns CDM and the clique-tree DP, and independently checks the returned CDM
set using the component-neighborhood characterization of monophonic convexity.
Also checks the archived CSV objective and contraction metadata.
"""
import csv
import json
from pathlib import Path
import sys

import networkx as nx

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

from cdm_general_engine import solve_cdm
from verify_clique_tree_convex_dp_v2 import solve_convex_set_dp_v2


def is_monophonic_convex_by_component_neighborhood(G, X):
    X = set(X)
    outside = set(G) - X
    for component in nx.connected_components(G.subgraph(outside)):
        boundary = set()
        for v in component:
            boundary.update(set(G.neighbors(v)) & X)
        if any(not G.has_edge(u, v)
               for i, u in enumerate(boundary)
               for v in list(boundary)[i + 1:]):
            return False
    return True


def main():
    instance_dir = ROOT / "data" / "general_chordal_instances"
    result_root = ROOT / "data" / "general_cdm_dp_results"
    csv_rows = []

    for result_dir in sorted(p for p in result_root.iterdir() if p.is_dir()):
        comparison_path = result_dir / "comparison.csv"
        if not comparison_path.exists():
            continue
        with comparison_path.open(newline="") as f:
            rows = list(csv.DictReader(f))
        if len(rows) != 1:
            raise AssertionError(f"Expected one comparison row: {comparison_path}")
        row = rows[0]
        stem = result_dir.name
        instance_path = instance_dir / f"{stem}.json"
        payload = json.loads(instance_path.read_text())
        meta = payload["metadata"]
        if meta["instance_count"] != 1 or len(payload["instances"]) != 1:
            raise AssertionError(f"Unexpected instance count: {instance_path}")
        item = payload["instances"][0]

        G = nx.Graph()
        weights = {v["id"]: int(v["weight"]) for v in item["vertices"]}
        G.add_nodes_from(weights)
        G.add_edges_from(tuple(e) for e in item["edges"])
        A = set(item["A"])

        if not nx.is_connected(G) or not nx.is_chordal(G):
            raise AssertionError(f"Invalid archived chordal graph: {stem}")
        if G.number_of_nodes() != int(row["n"]):
            raise AssertionError(f"n metadata mismatch: {stem}")
        if G.number_of_edges() != int(row["m"]):
            raise AssertionError(f"m metadata mismatch: {stem}")
        if len(A) != int(row["A_size"]):
            raise AssertionError(f"A size mismatch: {stem}")

        cdm_value, cdm_set, diagnostics = solve_cdm(G, weights)
        profile = solve_convex_set_dp_v2(G, A, vertex_weight=weights)
        dp_value = max(profile.values())
        contractions = sum(
            d["stats"].get("contractions", 0) for d in diagnostics
        )

        if cdm_value != dp_value:
            raise AssertionError(
                f"CDM/DP mismatch {stem}: CDM={cdm_value}, DP={dp_value}"
            )
        if cdm_value != int(row["CDM_value"]) or dp_value != int(row["DP_value"]):
            raise AssertionError(
                f"Archived objective mismatch {stem}: "
                f"rerun=({cdm_value},{dp_value}), "
                f"archive=({row['CDM_value']},{row['DP_value']})"
            )
        if sum(weights[v] for v in cdm_set) != cdm_value:
            raise AssertionError(f"Returned-set weight mismatch: {stem}")
        if not is_monophonic_convex_by_component_neighborhood(G, cdm_set):
            raise AssertionError(f"Returned set is not monophonic convex: {stem}")
        if contractions != int(row["contractions"]):
            raise AssertionError(
                f"Contraction-count mismatch {stem}: "
                f"rerun={contractions}, archive={row['contractions']}"
            )

        csv_rows.append((stem, G.number_of_nodes(), cdm_value, contractions))
        print(
            f"PASS {stem}: n={G.number_of_nodes()} "
            f"value={cdm_value} contractions={contractions}"
        )

    if len(csv_rows) != 54:
        raise AssertionError(f"Expected 54 archived instances, found {len(csv_rows)}")

    print("ARCHIVED INSTANCES RECONSTRUCTED:", len(csv_rows))
    print("CDM/DP OBJECTIVE AGREEMENTS:", len(csv_rows))
    print("INDEPENDENT CONVEXITY CHECKS:", len(csv_rows))
    print("ARCHIVED CONTRACTION COUNTS REPRODUCED:", len(csv_rows))
    print("54-INSTANCE CDM/DP RE-AUDIT: PASS")


if __name__ == "__main__":
    main()
