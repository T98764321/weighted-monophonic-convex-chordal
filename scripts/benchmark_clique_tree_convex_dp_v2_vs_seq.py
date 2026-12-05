import csv
import gc
import json
import random
import time
import tracemalloc

from pathlib import Path

import benchmark_clique_tree_convex_dp_v2 as base
from verify_clique_tree_convex_dp_v2 import solve_convex_set_dp_v2 as solve_old
from verify_clique_tree_convex_dp_seq import solve_convex_set_dp_v2 as solve_seq


OUTPUT_DIR = Path("data/clique_tree_convex_dp_v2_vs_seq")

STAT_KEYS = [
    "states_created",
    "dp_table_entries_total",
    "max_dp_table_entries",
    "state_update_candidates",
    "clique_tables_processed",
    "clique_subsets_processed",
    "convolution_calls",
    "convolution_pair_attempts",
    "convolution_output_entries",
    "max_convolution_pair_product",
]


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


def save_results(records, config):
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    with open(OUTPUT_DIR / "summary.json", "w", encoding="utf-8") as f:
        json.dump(
            {"config": config, "cases_completed": len(records),
             "records": records},
            f, indent=2
        )

    rows = []
    for record in records:
        row = {
            k: v for k, v in record.items()
            if k not in ("v2", "seq")
        }
        for version in ("v2", "seq"):
            result = record[version]
            row[f"{version}_runtime_seconds"] = result["runtime_seconds"]
            row[f"{version}_peak_python_memory_mb"] = (
                result["peak_python_memory_mb"]
            )
            row[f"{version}_result_q_count"] = result["result_q_count"]
            for key in STAT_KEYS:
                row[f"{version}_{key}"] = result["stats"][key]

        row["seq_over_v2_runtime_ratio"] = (
            record["seq"]["runtime_seconds"]
            / record["v2"]["runtime_seconds"]
        )
        row["seq_over_v2_memory_ratio"] = (
            record["seq"]["peak_python_memory_mb"]
            / record["v2"]["peak_python_memory_mb"]
        )
        rows.append(row)

    if rows:
        with open(
            OUTPUT_DIR / "summary.csv", "w",
            newline="", encoding="utf-8"
        ) as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)


def main():
    config = {
        "seed": base.SEED,
        "omegas": base.OMEGAS,
        "sizes": base.SIZES,
        "shapes": base.SHAPES,
        "order": "alternating V2-first and SEQ-first",
        "timing": "instrumented solver only; graph generation excluded",
        "profile_equality_required": True,
    }

    total = (
        len(base.OMEGAS)
        * len(base.SIZES)
        * len(base.SHAPES)
    )

    records = []
    case_index = 0

    print("===== V2 vs SEQ PAIRED BENCHMARK =====")
    print(f"Cases: {total}")
    print(f"Omega: {base.OMEGAS}")
    print(f"Sizes: {base.SIZES}")
    print(f"Shapes: {base.SHAPES}")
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

                if case_index % 2 == 0:
                    first = measured_run(solve_old, H, A, weights)
                    second = measured_run(solve_seq, H, A, weights)
                    v2_result, seq_result = first, second
                else:
                    first = measured_run(solve_seq, H, A, weights)
                    second = measured_run(solve_old, H, A, weights)
                    seq_result, v2_result = first, second

                if v2_result["profile"] != seq_result["profile"]:
                    q_values = sorted(
                        set(v2_result["profile"]) |
                        set(seq_result["profile"])
                    )
                    differences = [
                        (q, v2_result["profile"].get(q),
                         seq_result["profile"].get(q))
                        for q in q_values
                        if v2_result["profile"].get(q)
                        != seq_result["profile"].get(q)
                    ]
                    raise AssertionError(
                        f"Profile mismatch at n={n}, omega={omega}, "
                        f"shape={shape}, differences={differences}"
                    )

                # The profiles have been checked; omit their full contents
                # from the performance records.
                v2_result.pop("profile")
                seq_result.pop("profile")

                record = {
                    "n": n,
                    "omega": omega,
                    "shape": shape,
                    "seed": seed,
                    "edges": H.number_of_edges(),
                    **tree_stats,
                    "profile_equal": True,
                    "measurement_order": (
                        "V2_then_SEQ" if case_index % 2 == 0
                        else "SEQ_then_V2"
                    ),
                    "v2": v2_result,
                    "seq": seq_result,
                }

                records.append(record)
                case_index += 1

                save_results(records, config)

                t_old = v2_result["runtime_seconds"]
                t_new = seq_result["runtime_seconds"]
                m_old = v2_result["peak_python_memory_mb"]
                m_new = seq_result["peak_python_memory_mb"]
                p_old = v2_result["stats"]["convolution_pair_attempts"]
                p_new = seq_result["stats"]["convolution_pair_attempts"]

                print(
                    f"  profile=IDENTICAL | "
                    f"time V2={t_old:.4f}s SEQ={t_new:.4f}s "
                    f"ratio={t_new/t_old:.3f} | "
                    f"memory V2={m_old:.2f}MB SEQ={m_new:.2f}MB | "
                    f"conv_pairs V2={p_old} SEQ={p_new}",
                    flush=True,
                )

    print()
    print(f"PASS: {len(records)} paired cases")
    print("PASS: all V2 and SEQ profiles are identical")
    print(f"Results: {OUTPUT_DIR}")


if __name__ == "__main__":
    main()
