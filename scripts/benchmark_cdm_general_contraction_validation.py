import csv
from pathlib import Path
from time import perf_counter

import networkx as nx

from cdm_general_engine import solve_cdm
from verify_clique_tree_convex_dp_v2 import solve_convex_set_dp_v2


def make_instance(extra_vertices):
    G = nx.Graph()
    G.add_edges_from([
        (1, 2),
        (2, 3), (2, 4), (2, 5),
        (2, 6), (2, 7), (2, 8),
        (3, 4), (4, 5), (4, 6),
        (4, 7), (4, 8), (6, 7), (7, 8),
    ])

    weights = {
        1: 1, 2: 0, 3: -1, 4: -4,
        5: -1, 6: 4, 7: -2, 8: 3,
    }

    K4 = {2, 4, 6, 7}
    K5 = {2, 4, 7, 8}

    added_weights = [2, -2, 1, -1, 3, -3, 2, -1, 1, -2]

    for i in range(extra_vertices):
        v = 9 + i
        K = K4 if i % 2 == 0 else K5
        G.add_node(v)
        G.add_edges_from((v, u) for u in K)
        weights[v] = added_weights[i % len(added_weights)]

    return G, weights


def verify_convexity(G, R):
    """Independent component-neighborhood characterization."""
    complement = set(G.nodes()) - set(R)
    H = G.subgraph(complement)

    for component in nx.connected_components(H):
        boundary = set()
        for v in component:
            boundary.update(G.neighbors(v))
        boundary &= set(R)

        if any(
            not G.has_edge(u, v)
            for u in boundary
            for v in boundary
            if u != v
        ):
            return False

    return True


def run_case(extra):
    G, weights = make_instance(extra)

    assert nx.is_chordal(G)
    assert nx.is_connected(G)

    # Complete CDM
    t0 = perf_counter()
    cdm_value, cdm_set, diagnostics = solve_cdm(G, weights)
    cdm_time = perf_counter() - t0

    stats = {
        key: sum(
            item["stats"].get(key, 0)
            for item in diagnostics
        )
        for key in (
            "structure_builds",
            "rooted_poset_builds",
            "label_cache_hits",
            "label_cache_misses",
            "picard_calls",
            "contractions",
        )
    }

    # Full count-indexed DP profile
    t0 = perf_counter()
    profile = solve_convex_set_dp_v2(
        G, set(G.nodes()), vertex_weight=weights
    )
    dp_time = perf_counter() - t0

    dp_value = max(profile.values())
    cdm_set = set(cdm_set)

    returned_weight = sum(weights[v] for v in cdm_set)
    convex = verify_convexity(G, cdm_set)

    assert cdm_value == dp_value, (
        f"Objective mismatch: CDM={cdm_value}, DP={dp_value}"
    )
    assert returned_weight == cdm_value
    assert convex

    ratio = cdm_time / dp_time if dp_time else float("inf")

    result = {
        "extra_vertices": extra,
        "n": G.number_of_nodes(),
        "m": G.number_of_edges(),
        "max_clique_size": max(
            len(K) for K in nx.find_cliques(G)
        ),
        "CDM_value": str(cdm_value),
        "DP_value": str(dp_value),
        "CDM_time": cdm_time,
        "DP_time": dp_time,
        "speedup": ratio,
        "contractions": stats["contractions"],
        "picard_calls": stats["picard_calls"],
        "structure_builds": stats["structure_builds"],
        "rooted_poset_builds": stats["rooted_poset_builds"],
        "label_cache_hits": stats["label_cache_hits"],
        "label_cache_misses": stats["label_cache_misses"],
        "convexity_verified": convex,
        "weight_verified": returned_weight == cdm_value,
        "contraction_case": stats["contractions"] > 0,
        "selected_set": str(sorted(cdm_set)),
    }

    print(
        f"PASS extra={extra:2d} n={result['n']:2d} "
        f"m={result['m']:2d} "
        f"CDM={cdm_time:.6f}s DP={dp_time:.6f}s "
        f"ratio={ratio:.2f}x "
        f"contracts={stats['contractions']} "
        f"Picard={stats['picard_calls']}"
    )

    return result


def main():
    extras = [0, 2, 4, 6, 8, 10]
    results = []

    print("=" * 78)
    print("GENERAL CHORDAL GRAPH: FULL CDM CONTRACTION VALIDATION")
    print("=" * 78)

    for extra in extras:
        result = run_case(extra)
        results.append(result)

    output = Path(
        "data/cdm_general_contraction_validation/"
        "contraction_validation.csv"
    )
    output.parent.mkdir(parents=True, exist_ok=True)

    with output.open("w", newline="") as f:
        writer = csv.DictWriter(
            f, fieldnames=list(results[0].keys())
        )
        writer.writeheader()
        writer.writerows(results)

    contraction_cases = [
        r for r in results if r["contraction_case"]
    ]

    print("\n========== SUMMARY ==========")
    print("Completed:", len(results), "/", len(extras))
    print("All objective comparisons: PASS")
    print("All independent convexity checks: PASS")
    print("Cases with contractions:", len(contraction_cases))
    print(
        "Contraction counts:",
        [r["contractions"] for r in results],
    )
    print("CSV:", output)

    if not contraction_cases:
        print(
            "\nWARNING: No generated instance exercised "
            "the contraction branch."
        )
    else:
        print("\nCONTRACTION VALIDATION: PASS")


if __name__ == "__main__":
    main()
