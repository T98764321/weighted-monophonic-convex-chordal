import argparse
import csv
import json
from fractions import Fraction
from io import StringIO
from pathlib import Path
from time import perf_counter

import networkx as nx

from cdm_general_engine import solve_cdm
from verify_clique_tree_convex_dp_v2 import solve_convex_set_dp_v2


def parse_weight(value):
    return Fraction(str(value))


def fraction_text(value):
    value = Fraction(value)
    if value.denominator == 1:
        return str(value.numerator)
    return f"{value.numerator}/{value.denominator}"


def verify_monophonic_convexity(G, R):
    """Check monophonic convexity via neighborhoods of components of G-R."""
    R = set(R)
    H = G.subgraph(set(G.nodes()) - R)

    for component in nx.connected_components(H):
        boundary = set()
        for v in component:
            boundary.update(G.neighbors(v))
        boundary.intersection_update(R)

        for u in boundary:
            for v in boundary:
                if u != v and not G.has_edge(u, v):
                    return False

    return True


def load_instance(data):
    G = nx.Graph()
    weights = {}

    for item in data["vertices"]:
        v = item["id"]
        if v in weights:
            raise ValueError(f"Duplicate vertex ID: {v}")

        G.add_node(v)
        weights[v] = parse_weight(item.get("weight", 0))

    for edge in data["edges"]:
        if len(edge) != 2:
            raise ValueError(f"Invalid edge: {edge}")

        u, v = edge

        if u not in G or v not in G:
            raise ValueError(f"Edge references unknown vertex: {edge}")
        if u == v:
            raise ValueError(f"Self-loop: {edge}")

        G.add_edge(u, v)

    if G.number_of_nodes() == 0:
        raise ValueError("Empty graph.")

    A = set(data.get("A", list(G.nodes())))

    unknown = A - set(G.nodes())
    if unknown:
        raise ValueError(f"A contains unknown vertices: {unknown}")

    if not nx.is_chordal(G):
        raise ValueError("Input graph is not chordal.")

    return G, weights, A


def aggregate_stats(stats_list):
    keys = [
        "structure_builds",
        "rooted_poset_builds",
        "label_cache_hits",
        "label_cache_misses",
        "picard_calls",
        "contractions",
    ]

    return {
        key: sum(int(item.get(key, 0)) for item in stats_list)
        for key in keys
    }


def run_instance(data):
    instance_id = str(data.get("id", "unnamed"))

    G, weights, A = load_instance(data)

    n = G.number_of_nodes()
    m = G.number_of_edges()
    components = nx.number_connected_components(G)

    maximal_cliques = list(nx.find_cliques(G))
    omega = max(len(K) for K in maximal_cliques)

    # Full CDM algorithm.
    start = perf_counter()
    cdm_value, cdm_set, diagnostics = solve_cdm(G, weights)
    cdm_time = perf_counter() - start

    cdm_set = set(cdm_set)
    component_stats = [item["stats"] for item in diagnostics]
    stats = aggregate_stats(component_stats)

    # Full count-indexed clique-tree DP profile.
    start = perf_counter()
    profile = solve_convex_set_dp_v2(
        G,
        A,
        vertex_weight=weights
    )
    dp_time = perf_counter() - start

    if not profile:
        raise RuntimeError(
            f"{instance_id}: DP returned an empty profile."
        )

    dp_value = max(profile.values())

    # Independent verification.
    returned_weight = sum(weights[v] for v in cdm_set)

    objective_verified = (cdm_value == dp_value)
    weight_verified = (returned_weight == cdm_value)
    convexity_verified = verify_monophonic_convexity(G, cdm_set)

    if not objective_verified:
        raise AssertionError(
            f"{instance_id}: CDM={cdm_value}, DP={dp_value}"
        )

    if not weight_verified:
        raise AssertionError(
            f"{instance_id}: returned-set weight mismatch."
        )

    if not convexity_verified:
        raise AssertionError(
            f"{instance_id}: CDM returned a non-convex set."
        )

    speedup = cdm_time / dp_time if dp_time > 0 else None

    profile_text = {
        str(q): fraction_text(value)
        for q, value in sorted(profile.items())
    }

    result = {
        "id": instance_id,
        "n": n,
        "m": m,
        "components": components,
        "omega": omega,
        "maximal_cliques": len(maximal_cliques),
        "A_size": len(A),
        "CDM_value": fraction_text(cdm_value),
        "DP_value": fraction_text(dp_value),
        "CDM_time": cdm_time,
        "DP_time": dp_time,
        "speedup_CDM_over_DP": speedup,
        "contractions": stats["contractions"],
        "picard_calls": stats["picard_calls"],
        "structure_builds": stats["structure_builds"],
        "rooted_poset_builds": stats["rooted_poset_builds"],
        "label_cache_hits": stats["label_cache_hits"],
        "label_cache_misses": stats["label_cache_misses"],
        "objective_verified": objective_verified,
        "weight_verified": weight_verified,
        "convexity_verified": convexity_verified,
        "CDM_solution": sorted(cdm_set, key=str),
        "DP_profile": profile_text,
        "CDM_diagnostics": repr(diagnostics),
        "component_stats": component_stats,
    }

    print(
        f"PASS {instance_id}: "
        f"n={n}, m={m}, omega={omega}, "
        f"CDM={cdm_time:.6f}s, "
        f"DP={dp_time:.6f}s, "
        f"speedup={speedup:.2f}x, "
        f"contractions={stats['contractions']}, "
        f"Picard={stats['picard_calls']}"
    )

    return result


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Run the full CDM algorithm and clique-tree DP "
            "on general chordal graph instances."
        )
    )

    parser.add_argument(
        "input",
        help="JSON file containing chordal graph instances."
    )

    parser.add_argument(
        "--outdir",
        default="data/general_cdm_dp_results",
        help="Directory for CSV and JSON results."
    )

    args = parser.parse_args()

    input_path = Path(args.input)
    output_dir = Path(args.outdir)
    output_dir.mkdir(parents=True, exist_ok=True)

    with input_path.open("r", encoding="utf-8") as f:
        payload = json.load(f)

    instances = payload.get("instances")

    if not isinstance(instances, list) or not instances:
        raise ValueError(
            "Input JSON must contain a nonempty 'instances' list."
        )

    results = []

    print("=" * 76)
    print("GENERAL CHORDAL GRAPH: CDM vs CLIQUE-TREE DP")
    print("Input:", input_path)
    print("Instances:", len(instances))
    print("=" * 76)

    for i, instance in enumerate(instances, 1):
        print(f"\n[{i}/{len(instances)}]")
        results.append(run_instance(instance))

    # Batch output after all instances have completed.
    csv_path = output_dir / "comparison.csv"
    json_path = output_dir / "comparison_details.json"

    excluded = {
        "DP_profile",
        "CDM_diagnostics",
        "component_stats",
        "CDM_solution",
    }

    csv_fields = [
        key for key in results[0]
        if key not in excluded
    ]

    with csv_path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=csv_fields)
        writer.writeheader()

        for result in results:
            writer.writerow({
                key: result[key]
                for key in csv_fields
            })

    with json_path.open("w", encoding="utf-8") as f:
        json.dump(
            results,
            f,
            indent=2,
            ensure_ascii=False
        )

    print("\n" + "=" * 76)
    print("ALL INSTANCES COMPLETED")
    print("Objective comparisons: PASS")
    print("Returned-set weight checks: PASS")
    print("Independent convexity checks: PASS")
    print("Total instances:", len(results))
    print("CSV:", csv_path)
    print("Detailed JSON:", json_path)
    print("=" * 76)


if __name__ == "__main__":
    main()
