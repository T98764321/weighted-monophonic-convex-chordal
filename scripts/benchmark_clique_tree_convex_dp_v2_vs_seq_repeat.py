import csv
import gc
import json
import random
import statistics
import time
import tracemalloc

from pathlib import Path

import benchmark_clique_tree_convex_dp_v2 as base
from verify_clique_tree_convex_dp_v2 import solve_convex_set_dp_v2 as solve_old
from verify_clique_tree_convex_dp_seq import solve_convex_set_dp_v2 as solve_seq


OUTPUT_DIR = Path(
    "data/clique_tree_convex_dp_v2_vs_seq_repeat"
)
REPEATS = 5


def measured_run(solver, H, A, weights):
    gc.collect()
    stats = {}

    tracemalloc.start()
    try:
        start = time.perf_counter()
        result = solver(H, A, weights, stats=stats)
        elapsed = time.perf_counter() - start
        _, peak_bytes = tracemalloc.get_traced_memory()
    finally:
        tracemalloc.stop()

    return {
        "runtime_seconds": elapsed,
        "peak_python_memory_mb": peak_bytes / (1024 ** 2),
        "result_q_count": len(result),
        "stats": stats,
        "profile": result,
    }


def median(values):
    return statistics.median(values)


def summarize_version(runs):
    return {
        "runtime_median": median(
            [x["runtime_seconds"] for x in runs]
        ),
        "runtime_mean": statistics.mean(
            [x["runtime_seconds"] for x in runs]
        ),
        "runtime_min": min(
            x["runtime_seconds"] for x in runs
        ),
        "runtime_max": max(
            x["runtime_seconds"] for x in runs
        ),
        "memory_median_mb": median(
            [x["peak_python_memory_mb"] for x in runs]
        ),
        "memory_mean_mb": statistics.mean(
            [x["peak_python_memory_mb"] for x in runs]
        ),
        "convolution_pair_attempts": runs[0]["stats"][
            "convolution_pair_attempts"
        ],
        "convolution_calls": runs[0]["stats"][
            "convolution_calls"
        ],
        "states_created": runs[0]["stats"]["states_created"],
    }


def save_results(records, config):
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    with open(
        OUTPUT_DIR / "summary.json",
        "w",
        encoding="utf-8",
    ) as f:
        json.dump(
            {
                "config": config,
                "cases_completed": len(records),
                "records": records,
            },
            f,
            indent=2,
        )

    rows = []

    for r in records:
        row = {
            k: v for k, v in r.items()
            if k not in ("v2", "seq", "raw_runs")
        }

        for version in ("v2", "seq"):
            s = r[version]
            row[f"{version}_runtime_median"] = s["runtime_median"]
            row[f"{version}_runtime_mean"] = s["runtime_mean"]
            row[f"{version}_runtime_min"] = s["runtime_min"]
            row[f"{version}_runtime_max"] = s["runtime_max"]
            row[f"{version}_memory_median_mb"] = s["memory_median_mb"]
            row[f"{version}_memory_mean_mb"] = s["memory_mean_mb"]
            row[f"{version}_convolution_pair_attempts"] = (
                s["convolution_pair_attempts"]
            )
            row[f"{version}_convolution_calls"] = s["convolution_calls"]
            row[f"{version}_states_created"] = s["states_created"]

        row["seq_over_v2_runtime_median_ratio"] = (
            r["seq"]["runtime_median"]
            / r["v2"]["runtime_median"]
        )
        row["seq_over_v2_memory_median_ratio"] = (
            r["seq"]["memory_median_mb"]
            / max(r["v2"]["memory_median_mb"], 1e-12)
        )

        rows.append(row)

    if rows:
        with open(
            OUTPUT_DIR / "summary.csv",
            "w",
            newline="",
            encoding="utf-8",
        ) as f:
            writer = csv.DictWriter(
                f, fieldnames=list(rows[0].keys())
            )
            writer.writeheader()
            writer.writerows(rows)


def main():
    config = {
        "seed": base.SEED,
        "omegas": base.OMEGAS,
        "sizes": base.SIZES,
        "shapes": base.SHAPES,
        "repeats_per_version": REPEATS,
        "total_cases": (
            len(base.OMEGAS)
            * len(base.SIZES)
            * len(base.SHAPES)
        ),
        "total_solver_measurements": (
            len(base.OMEGAS)
            * len(base.SIZES)
            * len(base.SHAPES)
            * REPEATS * 2
        ),
        "order": "alternating within each repetition",
        "timing": "instrumented solver only",
        "profile_equality_required": True,
    }

    total = config["total_cases"]
    records = []
    case_index = 0

    print("===== REPEATED V2 vs SEQ BENCHMARK =====")
    print(f"Cases: {total}")
    print(f"Repeats per version: {REPEATS}")
    print(f"Total solver measurements: "
          f"{config['total_solver_measurements']}")
    print()

    for omega in base.OMEGAS:
        for n in base.SIZES:
            for shape in base.SHAPES:
                seed = (
                    base.SEED
                    + 100000 * omega
                    + 1000 * n
                    + base.SHAPES.index(shape)
                )

                H, A, weights = base.make_instance(
                    n, omega, shape, seed
                )
                tree_stats = base.clique_tree_metrics(H)

                print(
                    f"[{case_index + 1}/{total}] "
                    f"n={n}, omega={omega}, shape={shape}",
                    flush=True,
                )

                old_runs = []
                seq_runs = []

                for rep in range(REPEATS):
                    if (case_index + rep) % 2 == 0:
                        order = [
                            ("v2", solve_old),
                            ("seq", solve_seq),
                        ]
                    else:
                        order = [
                            ("seq", solve_seq),
                            ("v2", solve_old),
                        ]

                    current = {}

                    for name, solver in order:
                        result = measured_run(
                            solver, H, A, weights
                        )
                        current[name] = result

                    if current["v2"]["profile"] != current["seq"]["profile"]:
                        raise AssertionError(
                            f"Profile mismatch: n={n}, omega={omega}, "
                            f"shape={shape}, repetition={rep}"
                        )

                    old_runs.append(current["v2"])
                    seq_runs.append(current["seq"])

                    print(
                        f"  repeat {rep + 1}/{REPEATS}: "
                        f"V2={current['v2']['runtime_seconds']:.4f}s, "
                        f"SEQ={current['seq']['runtime_seconds']:.4f}s, "
                        f"profile=IDENTICAL",
                        flush=True,
                    )

                # Preserve raw timings and memory observations.
                raw_runs = {
                    "v2": [
                        {
                            "runtime_seconds": x["runtime_seconds"],
                            "peak_python_memory_mb":
                                x["peak_python_memory_mb"],
                        }
                        for x in old_runs
                    ],
                    "seq": [
                        {
                            "runtime_seconds": x["runtime_seconds"],
                            "peak_python_memory_mb":
                                x["peak_python_memory_mb"],
                        }
                        for x in seq_runs
                    ],
                }

                record = {
                    "n": n,
                    "omega": omega,
                    "shape": shape,
                    "seed": seed,
                    "edges": H.number_of_edges(),
                    **tree_stats,
                    "profile_equal_all_repeats": True,
                    "v2": summarize_version(old_runs),
                    "seq": summarize_version(seq_runs),
                    "raw_runs": raw_runs,
                }

                records.append(record)
                case_index += 1

                save_results(records, config)

                ratio = (
                    record["seq"]["runtime_median"]
                    / record["v2"]["runtime_median"]
                )
                memory_ratio = (
                    record["seq"]["memory_median_mb"]
                    / max(record["v2"]["memory_median_mb"], 1e-12)
                )

                print(
                    f"  MEDIAN: time ratio={ratio:.4f}, "
                    f"memory ratio={memory_ratio:.4f}",
                    flush=True,
                )

    print()
    print(f"PASS: {len(records)} cases")
    print(f"PASS: {len(records) * REPEATS} profile comparisons")
    print(f"Results: {OUTPUT_DIR}")


if __name__ == "__main__":
    main()
