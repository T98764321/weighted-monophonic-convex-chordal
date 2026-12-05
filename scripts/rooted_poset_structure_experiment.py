#!/usr/bin/env python3
"""Direct verification and structural study of no-blocking rooted posets."""

import argparse
import csv
import itertools
import json
import statistics
import sys
import time
from collections import Counter
from pathlib import Path

import networkx as nx

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from cdm_general_chordal import (
    _build_clique_tree,
    _minimal_separators_from_clique_tree,
    blocking_arcs_for_dummy,
    clique_separator_structure,
    rooted_poset_relations,
)


def labelled_connected_chordal_graphs(n):
    edges = list(itertools.combinations(range(n), 2))
    for mask in range(1 << len(edges)):
        G = nx.Graph()
        G.add_nodes_from(range(n))
        G.add_edges_from(
            edges[i] for i in range(len(edges))
            if (mask >> i) & 1
        )
        if nx.is_connected(G) and nx.is_chordal(G):
            yield G


def maximal_cliques_sorted(G):
    cliques = [tuple(sorted(K)) for K in nx.find_cliques(G)]
    return sorted(cliques, key=lambda K: (len(K), K))


def make_extension(G):
    """Add one private dummy adjacent to each maximal clique."""
    H = G.copy()
    roots = []
    for i, K in enumerate(maximal_cliques_sorted(G)):
        d = ("ROOT_DUMMY", i)
        H.add_node(d)
        H.add_edges_from((d, v) for v in K)
        roots.append((K, d))
    return H, roots


def direct_path_relations(H, dummy):
    """Compute u <= v iff an induced v--dummy path contains u."""
    relations = {(v, v) for v in H.nodes()}

    for source in H.nodes():
        union = set()

        def dfs(path):
            current = path[-1]
            if current == dummy:
                union.update(path)
                return

            for nxt in H.neighbors(current):
                if nxt in path:
                    continue
                # The new vertex may only see the current endpoint
                # among the earlier vertices of the path.
                if any(H.has_edge(nxt, x) for x in path[:-1]):
                    continue
                dfs(path + [nxt])

        dfs([source])
        for u in union:
            relations.add((u, source))

    return relations


def hasse_graph_from_relations(vertices, relations):
    """Return the transitive reduction of the strict order."""
    D = nx.DiGraph()
    D.add_nodes_from(vertices)
    D.add_edges_from(
        (u, v) for u, v in relations if u != v
    )

    if not nx.is_directed_acyclic_graph(D):
        raise ValueError("The strict relation is not acyclic.")

    return nx.transitive_reduction(D)


def poset_width(D):
    """Compute width using Dilworth's theorem and bipartite matching."""
    B = nx.Graph()
    left = [("L", v) for v in D.nodes()]
    right = [("R", v) for v in D.nodes()]
    B.add_nodes_from(left, bipartite=0)
    B.add_nodes_from(right, bipartite=1)

    for u, v in D.edges():
        B.add_edge(("L", u), ("R", v))

    matching = nx.algorithms.bipartite.maximum_matching(
        B, top_nodes=set(left)
    )
    matching_size = sum(
        1 for x in left if x in matching
    )
    return len(D) - matching_size


def summarize_root(H, root, arcs, clique_data):
    blocking = blocking_arcs_for_dummy(H, root, arcs)
    if blocking:
        return None

    relations = rooted_poset_relations(
        H, root, clique_data=clique_data
    )
    direct = direct_path_relations(H, root)

    if relations != direct:
        return {
            "verification": False,
            "missing": len(direct - relations),
            "extra": len(relations - direct),
        }

    D = hasse_graph_from_relations(H.nodes(), relations)
    U = D.to_undirected()

    # NetworkX's min-fill heuristic gives an upper bound on treewidth.
    tw, _ = nx.approximation.treewidth_min_fill_in(U)

    return {
        "verification": True,
        "vertices": len(D),
        "relations": len(relations),
        "hasse_edges": D.number_of_edges(),
        "width": poset_width(D),
        "height": nx.dag_longest_path_length(D) + 1,
        "max_degree": max(dict(U.degree()).values(), default=0),
        "components": nx.number_connected_components(U),
        "is_forest": nx.is_forest(U),
        "treewidth_min_fill": tw,
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--max-n", type=int, default=5)
    parser.add_argument("--out", type=Path,
                        default=Path("data/rooted_poset_structure"))
    parser.add_argument("--graph-limit", type=int, default=0,
                        help="0 means exhaustive; otherwise stop after this many graphs per n")
    args = parser.parse_args()

    if not 2 <= args.max_n <= 6:
        parser.error("--max-n must be between 2 and 6")

    args.out.mkdir(parents=True, exist_ok=True)
    csv_path = args.out / "rooted_poset_structure.csv"
    summary_path = args.out / "rooted_poset_structure_summary.json"

    fields = [
        "n", "edges", "root_clique", "root",
        "extended_vertices", "hasse_edges", "width", "height",
        "max_degree", "components", "is_forest",
        "treewidth_min_fill", "verification",
    ]

    totals = Counter()
    values = {
        "width": [], "height": [], "max_degree": [],
        "components": [], "treewidth_min_fill": [],
    }
    by_n = {}
    started = time.time()

    with csv_path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()

        for n in range(2, args.max_n + 1):
            graph_count_n = 0
            stats_n = {
                key: [] for key in values
            }
            totals_n = Counter()

            for G in labelled_connected_chordal_graphs(n):
                graph_count_n += 1
                totals["graphs"] += 1
                totals_n["graphs"] += 1

                H, roots = make_extension(G)

                cliques = [set(K) for K in nx.find_cliques(H)]
                cliques, clique_tree = _build_clique_tree(H, cliques)
                separators = _minimal_separators_from_clique_tree(
                    H, cliques, clique_tree
                )
                clique_data = (cliques, clique_tree, separators)
                arcs = clique_separator_structure(
                    H, clique_data=clique_data
                )[2]

                for K, root in roots:
                    totals["roots"] += 1
                    totals_n["roots"] += 1

                    result = summarize_root(
                        H, root, arcs, clique_data
                    )

                    if result is None:
                        totals["blocking_roots"] += 1
                        totals_n["blocking_roots"] += 1
                        continue

                    if not result["verification"]:
                        totals["verification_failures"] += 1
                        totals_n["verification_failures"] += 1
                        print(
                            "MISMATCH:",
                            "n=", n, "K=", K,
                            "missing=", result["missing"],
                            "extra=", result["extra"],
                            flush=True,
                        )
                        continue

                    totals["no_blocking_roots"] += 1
                    totals["verified_roots"] += 1
                    totals_n["no_blocking_roots"] += 1
                    totals_n["verified_roots"] += 1

                    for key in values:
                        values[key].append(result[key])
                        stats_n[key].append(result[key])

                    writer.writerow({
                        "n": n,
                        "edges": ";".join(
                            f"{u}-{v}" for u, v in sorted(G.edges())
                        ),
                        "root_clique": ",".join(map(str, K)),
                        "root": repr(root),
                        "extended_vertices": result["vertices"],
                        "hasse_edges": result["hasse_edges"],
                        "width": result["width"],
                        "height": result["height"],
                        "max_degree": result["max_degree"],
                        "components": result["components"],
                        "is_forest": result["is_forest"],
                        "treewidth_min_fill": result["treewidth_min_fill"],
                        "verification": result["verification"],
                    })

                if args.graph_limit and graph_count_n >= args.graph_limit:
                    break

            by_n[str(n)] = {
                **dict(totals_n),
                "metrics": {
                    key: {
                        "min": min(vals) if vals else None,
                        "median": statistics.median(vals) if vals else None,
                        "max": max(vals) if vals else None,
                        "forest_count": (
                            sum(vals) if key == "is_forest" else None
                        ),
                    }
                    for key, vals in stats_n.items()
                },
            }

            print(
                f"n={n}: graphs={totals_n['graphs']}, "
                f"roots={totals_n['roots']}, "
                f"no_blocking={totals_n['no_blocking_roots']}, "
                f"verified={totals_n['verified_roots']}, "
                f"failures={totals_n['verification_failures']}",
                flush=True,
            )

    summary = {
        "max_n": args.max_n,
        "graph_limit_per_n": args.graph_limit,
        "elapsed_seconds": round(time.time() - started, 3),
        "totals": dict(totals),
        "by_n": by_n,
        "overall_metrics": {
            key: {
                "min": min(vals) if vals else None,
                "median": statistics.median(vals) if vals else None,
                "max": max(vals) if vals else None,
            }
            for key, vals in values.items()
        },
        "forest_roots": sum(
            1 for x in values["components"]
            if False
        ),
        "csv": str(csv_path),
    }

    # Forest count is recorded directly from the CSV-compatible Boolean
    # observations in the following pass.
    with csv_path.open(encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    summary["forest_count"] = sum(
        row["is_forest"] == "True" for row in rows
    )
    summary["forest_fraction"] = (
        summary["forest_count"] / len(rows) if rows else None
    )

    summary_path.write_text(
        json.dumps(summary, indent=2, ensure_ascii=False),
        encoding="utf-8",
    )

    print("\nDONE")
    print(json.dumps(summary, indent=2, ensure_ascii=False))
    print("CSV:", csv_path.resolve())
    print("Summary:", summary_path.resolve())


if __name__ == "__main__":
    main()
