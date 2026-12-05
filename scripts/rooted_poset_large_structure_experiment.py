import argparse
import csv
import json
import random
import time
from pathlib import Path
from collections import Counter

import networkx as nx

SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPT_DIR.parent

from cdm_general_chordal import (
    _build_clique_tree,
    _minimal_separators_from_clique_tree,
    blocking_arcs_for_dummy,
    clique_separator_structure,
    rooted_poset_relations,
)

SEED = 20261130
SIZES = [10, 20, 40, 80, 160]
OMEGAS = [5, 8]
SHAPES = ["path", "star", "balanced", "mixed"]


def make_tree(m, shape, rng=None):
    if rng is None:
        rng = random.Random(SEED)
    T = nx.Graph()
    T.add_nodes_from(range(m))

    for i in range(1, m):
        if shape == "path":
            p = i - 1
        elif shape == "star":
            p = 0
        elif shape == "balanced":
            p = (i - 1) // 2
        elif shape == "mixed":
            # A mixture of shallow and deep attachments.
            if rng.random() < 0.45:
                p = 0
            else:
                p = rng.randrange(i)
        else:
            raise ValueError(shape)
        T.add_edge(p, i)

    return T


def construct_chordal_graph(m, omega, shape, seed, tree_rng=None):
    local_rng = random.Random(seed)
    T = make_tree(m, shape, tree_rng)

    bags = {}
    next_vertex = 0

    # Root clique.
    bags[0] = set(range(next_vertex, next_vertex + omega))
    next_vertex += omega

    parent = nx.bfs_tree(T, 0)
    bfs_order = list(parent.nodes())

    for u in bfs_order[1:]:
        p = next(v for v in T.neighbors(u) if parent.has_edge(v, u))

        parent_bag = bags[p]
        sep_size = local_rng.randint(1, omega - 1)
        separator = set(local_rng.sample(sorted(parent_bag), sep_size))

        fresh_size = omega - sep_size
        fresh = set(range(next_vertex, next_vertex + fresh_size))
        next_vertex += fresh_size

        bags[u] = separator | fresh

    G = nx.Graph()
    for bag in bags.values():
        G.add_nodes_from(bag)
        G.add_edges_from(
            (u, v)
            for u in bag
            for v in bag
            if u < v
        )

    expected = {frozenset(B) for B in bags.values()}
    actual = {frozenset(C) for C in nx.find_cliques(G)}

    if expected != actual:
        raise RuntimeError(
            f"Maximal clique mismatch: expected={len(expected)}, "
            f"actual={len(actual)}"
        )

    if not nx.is_chordal(G):
        raise RuntimeError("Generated graph is not chordal")

    return G, T, bags


def make_extension(G):
    H = G.copy()
    roots = []

    cliques = sorted(
        [tuple(sorted(C)) for C in nx.find_cliques(G)],
        key=lambda C: (len(C), C),
    )

    for i, K in enumerate(cliques):
        d = ("ROOT_DUMMY", i)
        H.add_node(d)
        H.add_edges_from((d, v) for v in K)
        roots.append((K, d))

    return H, roots


def cover_graph_from_relations(nodes, relations):
    D = nx.DiGraph()
    D.add_nodes_from(nodes)
    D.add_edges_from(
        (u, v) for u, v in relations if u != v
    )

    if not nx.is_directed_acyclic_graph(D):
        raise RuntimeError("Rooted-poset relation is not acyclic")

    R = nx.transitive_reduction(D)
    C = nx.Graph()
    C.add_nodes_from(nodes)
    C.add_edges_from(R.edges())
    return C


def treewidth_bounds(G):
    a, _ = nx.approximation.treewidth_min_fill_in(G)
    b, _ = nx.approximation.treewidth_min_degree(G)
    return a, b




def run_experiment(output_dir):
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    rng = random.Random(SEED)
    tree_rng = rng
    fields = [
        "shape", "m", "omega", "seed", "graph_vertices",
        "root_id", "root_clique", "blocking_arcs",
        "poset_elements", "poset_cover_edges",
        "poset_cover_max_degree", "poset_cover_cycle_rank",
        "treewidth_min_fill", "treewidth_min_degree",
    ]

    rows = []
    summary = {
        "seed": SEED,
        "sizes": SIZES,
        "omegas": OMEGAS,
        "shapes": SHAPES,
        "graphs": 0,
        "roots": 0,
        "roots_without_blocking": 0,
        "roots_with_blocking": 0,
        "errors": [],
    }

    start = time.time()
    graph_no = 0

    for omega in OMEGAS:
        for shape in SHAPES:
            for m in SIZES:
                graph_no += 1
                graph_seed = SEED + graph_no * 1009

                try:
                    G, T, bags = construct_chordal_graph(
                        m, omega, shape, graph_seed,
                        tree_rng=tree_rng,
                    )
                    H, roots = make_extension(G)

                    cliques = [set(C) for C in nx.find_cliques(H)]
                    clique_data_cliques, clique_tree = _build_clique_tree(
                        H, cliques
                    )
                    separators = _minimal_separators_from_clique_tree(
                        H, clique_data_cliques, clique_tree
                    )
                    clique_data = (
                        clique_data_cliques, clique_tree, separators
                    )

                    structure = clique_separator_structure(
                        H, clique_data=clique_data
                    )
                    arcs = structure[2]

                    summary["graphs"] += 1

                    for root_id, (K, root) in enumerate(roots):
                        summary["roots"] += 1
                        blocking = blocking_arcs_for_dummy(
                            H, root, arcs
                        )

                        if blocking:
                            summary["roots_with_blocking"] += 1
                            continue

                        summary["roots_without_blocking"] += 1

                        relations = rooted_poset_relations(
                            H, root, clique_data=clique_data
                        )
                        C = cover_graph_from_relations(
                            H.nodes(), relations
                        )

                        tw_fill, tw_degree = treewidth_bounds(C)
                        cycle_rank = (
                            C.number_of_edges()
                            - C.number_of_nodes()
                            + nx.number_connected_components(C)
                        )

                        rows.append({
                            "shape": shape,
                            "m": m,
                            "omega": omega,
                            "seed": graph_seed,
                            "graph_vertices": G.number_of_nodes(),
                            "root_id": root_id,
                            "root_clique": ",".join(map(str, K)),
                            "blocking_arcs": len(blocking),
                            "poset_elements": C.number_of_nodes(),
                            "poset_cover_edges": C.number_of_edges(),
                            "poset_cover_max_degree": max(
                                dict(C.degree()).values(), default=0
                            ),
                            "poset_cover_cycle_rank": cycle_rank,
                            "treewidth_min_fill": tw_fill,
                            "treewidth_min_degree": tw_degree,
                        })

                    valid_count = sum(
                        1 for r in rows
                        if r["seed"] == graph_seed
                    )
                    elapsed = time.time() - start
                    print(
                        f"[{graph_no:02d}/40] shape={shape:8s} "
                        f"m={m:3d} omega={omega:2d} "
                        f"|V|={G.number_of_nodes():4d} "
                        f"roots={len(roots):3d} "
                        f"valid={valid_count:3d} "
                        f"elapsed={elapsed:.1f}s",
                        flush=True,
                    )

                except Exception as e:
                    summary["errors"].append({
                        "shape": shape,
                        "m": m,
                        "omega": omega,
                        "error": repr(e),
                    })
                    print(
                        f"ERROR shape={shape} m={m} omega={omega}: {e}",
                        flush=True,
                    )

    csv_path = output_dir / "large_rooted_poset_structure.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)

    summary["valid_posets_analyzed"] = len(rows)
    summary["elapsed_seconds"] = round(time.time() - start, 3)

    if rows:
        summary["max_treewidth_min_fill"] = max(
            r["treewidth_min_fill"] for r in rows
        )
        summary["max_treewidth_min_degree"] = max(
            r["treewidth_min_degree"] for r in rows
        )
        summary["max_cycle_rank"] = max(
            r["poset_cover_cycle_rank"] for r in rows
        )
        summary["by_shape"] = {}
        for shape in SHAPES:
            group = [r for r in rows if r["shape"] == shape]
            if group:
                summary["by_shape"][shape] = {
                    "roots": len(group),
                    "max_tw_fill": max(
                        r["treewidth_min_fill"] for r in group
                    ),
                    "max_tw_degree": max(
                        r["treewidth_min_degree"] for r in group
                    ),
                    "max_cycle_rank": max(
                        r["poset_cover_cycle_rank"] for r in group
                    ),
                }

        summary["by_m"] = {}
        for m in SIZES:
            group = [r for r in rows if r["m"] == m]
            if group:
                summary["by_m"][str(m)] = {
                    "roots": len(group),
                    "max_tw_fill": max(
                        r["treewidth_min_fill"] for r in group
                    ),
                    "max_tw_degree": max(
                        r["treewidth_min_degree"] for r in group
                    ),
                    "max_cycle_rank": max(
                        r["poset_cover_cycle_rank"] for r in group
                    ),
                }

    json_path = output_dir / "large_rooted_poset_structure_summary.json"
    json_path.write_text(
        json.dumps(summary, indent=2, ensure_ascii=False),
        encoding="utf-8",
    )

    print("\n========== FINAL SUMMARY ==========")
    print(json.dumps(summary, indent=2, ensure_ascii=False))
    print("\nCSV:", csv_path.resolve())
    print("JSON:", json_path.resolve())

    return csv_path, json_path


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Run the large rooted-poset structure experiment."
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=PROJECT_ROOT / "data" / "rooted_poset_large_structure",
        help="Directory for the CSV and JSON outputs.",
    )
    args = parser.parse_args(argv)
    run_experiment(args.output_dir)


if __name__ == "__main__":
    main()
