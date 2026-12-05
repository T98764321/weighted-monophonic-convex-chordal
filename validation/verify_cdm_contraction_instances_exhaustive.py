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


def exhaustive_optimum(G, weights):
    """Enumerate every subset; test convexity by component neighborhoods."""
    nodes = list(G.nodes())
    n = len(nodes)
    index = {v: i for i, v in enumerate(nodes)}

    adj = [0] * n
    w = [weights[v] for v in nodes]

    for u, v in G.edges():
        i, j = index[u], index[v]
        adj[i] |= 1 << j
        adj[j] |= 1 << i

    N = 1 << n

    # Precompute objective values for every subset.
    score = [0] * N
    for mask in range(1, N):
        bit = mask & -mask
        i = bit.bit_length() - 1
        score[mask] = score[mask ^ bit] + w[i]

    full = N - 1
    best_value = None
    best_mask = 0
    feasible_count = 0

    for R in range(N):
        complement = full ^ R
        remaining = complement
        convex = True

        while remaining:
            seed = remaining & -remaining
            remaining ^= seed
            component = seed
            stack = seed

            while stack:
                bit = stack & -stack
                stack ^= bit
                i = bit.bit_length() - 1

                new_vertices = adj[i] & remaining
                component |= new_vertices
                remaining &= ~new_vertices
                stack |= new_vertices

            # Neighborhood of this complement component in R.
            boundary = 0
            vertices = component

            while vertices:
                bit = vertices & -vertices
                vertices ^= bit
                i = bit.bit_length() - 1
                boundary |= adj[i] & R

            # The boundary must be a clique.
            b = boundary
            while b:
                bit = b & -b
                b ^= bit
                i = bit.bit_length() - 1

                if (b & ~adj[i]) != 0:
                    convex = False
                    break

            if not convex:
                break

        if convex:
            feasible_count += 1
            value = score[R]

            if best_value is None or value > best_value:
                best_value = value
                best_mask = R

    solution = {
        nodes[i]
        for i in range(n)
        if best_mask & (1 << i)
    }

    return best_value, solution, feasible_count


def main():
    extras = [0, 2, 4, 6, 8, 10]
    results = []

    print("=" * 76)
    print("EXHAUSTIVE ORACLE: CDM CONTRACTION INSTANCES")
    print("=" * 76)

    for extra in extras:
        G, weights = make_instance(extra)
        assert nx.is_chordal(G)

        # Independent exhaustive oracle.
        t0 = perf_counter()
        oracle_value, oracle_set, feasible_count = exhaustive_optimum(
            G, weights
        )
        oracle_time = perf_counter() - t0

        # DP full profile.
        t0 = perf_counter()
        profile = solve_convex_set_dp_v2(
            G, set(G.nodes()), vertex_weight=weights
        )
        dp_time = perf_counter() - t0
        dp_value = max(profile.values())

        # Complete CDM.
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

        assert oracle_value == dp_value == cdm_value, (
            f"Mismatch at extra={extra}: "
            f"oracle={oracle_value}, DP={dp_value}, CDM={cdm_value}"
        )

        assert sum(weights[v] for v in cdm_set) == cdm_value

        result = {
            "extra_vertices": extra,
            "n": G.number_of_nodes(),
            "m": G.number_of_edges(),
            "oracle_value": oracle_value,
            "DP_value": dp_value,
            "CDM_value": cdm_value,
            "oracle_feasible_sets": feasible_count,
            "oracle_time": oracle_time,
            "DP_time": dp_time,
            "CDM_time": cdm_time,
            "contractions": stats["contractions"],
            "picard_calls": stats["picard_calls"],
            "oracle_solution": str(sorted(oracle_set)),
            "CDM_solution": str(sorted(cdm_set)),
        }
        results.append(result)

        print(
            f"PASS n={result['n']:2d} "
            f"oracle={oracle_value} DP={dp_value} CDM={cdm_value} "
            f"feasible={feasible_count:6d} "
            f"oracle={oracle_time:.3f}s "
            f"contractions={stats['contractions']}"
        )

    output = Path(
        "data/cdm_general_contraction_validation/"
        "exhaustive_oracle.csv"
    )
    output.parent.mkdir(parents=True, exist_ok=True)

    with output.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(results[0]))
        writer.writeheader()
        writer.writerows(results)

    print("\nAll three methods agree on all six instances.")
    print("CSV:", output)
    print("EXHAUSTIVE CDM CONTRACTION VALIDATION: PASS")


if __name__ == "__main__":
    main()
