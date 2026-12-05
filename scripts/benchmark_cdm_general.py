#!/usr/bin/env python3
"""Benchmark the general-chordal CDM algorithm against clique-tree DP.

Importing this module does not run experiments or create output directories.
"""

import argparse
import csv
import gc
import sys
import time
from pathlib import Path

import networkx as nx

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from benchmark_clique_tree_convex_dp_v2 import make_instance, SEED
from verify_clique_tree_convex_dp_v2 import solve_convex_set_dp_v2
from cdm_general_engine import solve_cdm


SIZES = [120, 200, 300, 500]
OMEGAS = [3, 6]
SHAPES = ["path-like", "star-like", "balanced"]

STATS_KEYS = [
    "structure_builds",
    "rooted_poset_builds",
    "label_cache_hits",
    "label_cache_misses",
    "picard_calls",
    "contractions",
]


def verify_monophonic_convexity(H, R):
    outside = set(H.nodes()) - set(R)
    G_out = H.subgraph(outside)

    for component in nx.connected_components(G_out):
        boundary = set()
        for v in component:
            boundary.update(set(H.neighbors(v)) & set(R))

        boundary = list(boundary)
        for i in range(len(boundary)):
            for j in range(i + 1, len(boundary)):
                if not H.has_edge(boundary[i], boundary[j]):
                    return False

    return True


def run_full_cdm(H, weights):
    """Run CDM and return its value, solution, diagnostics, time and stats."""
    t0 = time.perf_counter()
    value, selected, diagnostics = solve_cdm(H, weights)
    seconds = time.perf_counter() - t0

    stats = {
        key: sum(
            item["stats"].get(key, 0)
            for item in diagnostics
        )
        for key in STATS_KEYS
    }

    return value, selected, diagnostics, seconds, stats


def write_results(rows, output_dir):
    """Rewrite the accumulated CSV after each completed stage."""
    if not rows:
        return

    path = output_dir / "cdm_general_full_comparison.csv"
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def run_benchmark(output_dir):
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    rows = []

    for omega in OMEGAS:
        for n in SIZES:
            stage_rows = []

            for shape_index, shape in enumerate(SHAPES):
                seed = SEED + 100000 * omega + 1000 * n + shape_index
                H, A, weights = make_instance(n, omega, shape, seed)

                # DP computes the complete count-indexed profile.
                gc.collect()
                t0 = time.perf_counter()
                profile = solve_convex_set_dp_v2(H, A, weights)
                dp_seconds = time.perf_counter() - t0
                dp_opt = max(profile.values())

                # Full general-chordal CDM algorithm.
                gc.collect()
                (
                    cdm_opt,
                    cdm_set,
                    diagnostics,
                    cdm_seconds,
                    stats,
                ) = run_full_cdm(H, weights)

                if dp_opt != cdm_opt:
                    raise AssertionError(
                        f"OPTIMUM MISMATCH: n={n}, omega={omega}, "
                        f"shape={shape}, DP={dp_opt}, CDM={cdm_opt}"
                    )

                if not verify_monophonic_convexity(H, cdm_set):
                    raise AssertionError(
                        f"CDM SET NOT CONVEX: n={n}, "
                        f"omega={omega}, shape={shape}"
                    )

                if sum(weights[v] for v in cdm_set) != cdm_opt:
                    raise AssertionError("CDM set weight mismatch")

                row = {
                    "n": n,
                    "omega": omega,
                    "shape": shape,
                    "seed": seed,
                    "clique_count": len(list(nx.find_cliques(H))),
                    "A_size": len(A),
                    "DP_seconds": dp_seconds,
                    "CDM_general_seconds": cdm_seconds,
                    "speedup_CDM_over_DP": cdm_seconds / dp_seconds,
                    "optimal_value": str(cdm_opt),
                    "CDM_set_size": len(cdm_set),
                    "CDM_convexity_verified": True,
                    "profile_size": len(profile),
                    **stats,
                    "status": "PASS",
                }

                stage_rows.append(row)
                rows.append(row)

                print(
                    f"PASS n={n:4d} omega={omega} {shape:10s} "
                    f"DP={dp_seconds:.5f}s "
                    f"CDM-general={cdm_seconds:.5f}s "
                    f"ratio={cdm_seconds/dp_seconds:.2f}x "
                    f"contracts={stats['contractions']} "
                    f"Picard={stats['picard_calls']}",
                    flush=True,
                )

            # Preserve the original staged-save behavior:
            # save after all three shapes for this (omega, n).
            write_results(rows, output_dir)
            print(
                f"STAGE SAVED: omega={omega}, n={n}, "
                f"completed={len(rows)} cases",
                flush=True,
            )

    output_file = output_dir / "cdm_general_full_comparison.csv"
    print(f"\nALL PASS: {len(rows)} cases")
    print(f"CSV: {output_file}")
    return rows


def main(argv=None):
    parser = argparse.ArgumentParser(
        description=(
            "Compare the general-chordal CDM algorithm "
            "with the clique-tree DP."
        )
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("data/cdm_general_full"),
        help=(
            "Directory for the staged CSV output "
            "(default: data/cdm_general_full)."
        ),
    )
    args = parser.parse_args(argv)
    run_benchmark(args.output_dir)


if __name__ == "__main__":
    main()
