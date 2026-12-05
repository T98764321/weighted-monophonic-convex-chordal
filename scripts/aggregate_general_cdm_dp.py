import argparse
import csv
import json
import statistics
from collections import defaultdict
from pathlib import Path


SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPT_DIR.parent

DEFAULT_INPUT_DIR = PROJECT_ROOT / "data" / "general_cdm_dp_results"
DEFAULT_OUTPUT_DIR = PROJECT_ROOT / "data" / "general_cdm_dp_aggregate"

NUMERIC_FIELDS = [
    "n", "m", "omega", "maximal_cliques", "A_size",
    "CDM_time", "DP_time", "speedup_CDM_over_DP",
    "contractions", "picard_calls", "structure_builds",
    "rooted_poset_builds", "label_cache_hits", "label_cache_misses",
]


def pearson(x, y):
    if len(x) < 2 or len(set(x)) < 2 or len(set(y)) < 2:
        return None
    return statistics.correlation(x, y)


def summarize(group):
    result = {"cases": len(group)}

    for key in [
        "m", "omega", "maximal_cliques", "CDM_time", "DP_time",
        "speedup_CDM_over_DP", "contractions", "picard_calls",
    ]:
        values = [float(r[key]) for r in group]
        result[key] = {
            "median": statistics.median(values),
            "min": min(values),
            "max": max(values),
        }

    result["all_objectives_verified"] = all(
        r["objective_verified"].lower() == "true" for r in group
    )
    result["all_weights_verified"] = all(
        r["weight_verified"].lower() == "true" for r in group
    )
    result["all_convexity_verified"] = all(
        r["convexity_verified"].lower() == "true" for r in group
    )

    return result


def load_comparison_rows(input_dir):
    input_dir = Path(input_dir)
    rows = []

    for path in sorted(input_dir.rglob("comparison.csv")):
        with path.open(newline="", encoding="utf-8-sig") as f:
            for row in csv.DictReader(f):
                try:
                    row["source"] = str(
                        path.resolve().relative_to(PROJECT_ROOT)
                    )
                except ValueError:
                    row["source"] = str(path)

                for key in NUMERIC_FIELDS:
                    row[key] = (
                        float(row[key])
                        if "." in row[key]
                        else int(row[key])
                    )

                rows.append(row)

    if not rows:
        raise SystemExit(
            f"No comparison.csv files found under: {input_dir}"
        )

    return rows


def run_aggregation(input_dir, output_dir):
    input_dir = Path(input_dir)
    output_dir = Path(output_dir)

    rows = load_comparison_rows(input_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    # Complete instance-level table.
    all_instances_path = output_dir / "all_instances.csv"

    with all_instances_path.open(
        "w", newline="", encoding="utf-8"
    ) as f:
        fields = ["source"] + [
            key for key in rows[0] if key != "source"
        ]
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)

    # Group by n and actual clique number.
    groups = defaultdict(list)

    for row in rows:
        groups[(row["n"], row["omega"])].append(row)

    group_rows = []

    for (n, omega), group in sorted(groups.items()):
        s = summarize(group)
        group_rows.append({
            "n": n,
            "omega": omega,
            "cases": s["cases"],
            "m_median": s["m"]["median"],
            "cliques_median": s["maximal_cliques"]["median"],
            "CDM_median": s["CDM_time"]["median"],
            "DP_median": s["DP_time"]["median"],
            "speedup_median": s["speedup_CDM_over_DP"]["median"],
            "speedup_min": s["speedup_CDM_over_DP"]["min"],
            "speedup_max": s["speedup_CDM_over_DP"]["max"],
            "contractions_median": s["contractions"]["median"],
            "Picard_median": s["picard_calls"]["median"],
        })

    summary_by_n_omega_path = (
        output_dir / "summary_by_n_omega.csv"
    )

    with summary_by_n_omega_path.open(
        "w", newline="", encoding="utf-8"
    ) as f:
        writer = csv.DictWriter(
            f, fieldnames=group_rows[0].keys()
        )
        writer.writeheader()
        writer.writerows(group_rows)

    # Summary by n.
    by_n = defaultdict(list)

    for row in rows:
        by_n[row["n"]].append(row)

    summary_by_n = {
        str(n): summarize(group)
        for n, group in sorted(by_n.items())
    }

    # Descriptive Pearson correlations.
    correlations = {}

    for xkey in [
        "n", "m", "omega", "maximal_cliques",
        "contractions", "picard_calls",
    ]:
        correlations[xkey] = {
            ykey: pearson(
                [float(row[xkey]) for row in rows],
                [float(row[ykey]) for row in rows],
            )
            for ykey in [
                "CDM_time", "DP_time", "speedup_CDM_over_DP"
            ]
        }

    overall = summarize(rows)
    overall.update({
        "n_values": sorted({row["n"] for row in rows}),
        "actual_omega_values": sorted({
            row["omega"] for row in rows
        }),
        "all_objectives_verified": all(
            row["objective_verified"].lower() == "true"
            for row in rows
        ),
        "all_weights_verified": all(
            row["weight_verified"].lower() == "true"
            for row in rows
        ),
        "all_convexity_verified": all(
            row["convexity_verified"].lower() == "true"
            for row in rows
        ),
        "all_cases_exercised_contractions": all(
            row["contractions"] > 0 for row in rows
        ),
    })

    report = {
        "overall": overall,
        "by_n": summary_by_n,
        "by_n_and_actual_omega": group_rows,
        "pearson_correlations": correlations,
    }

    summary_path = output_dir / "summary.json"

    with summary_path.open("w", encoding="utf-8") as f:
        json.dump(report, f, indent=2, ensure_ascii=False)

    print(f"Cases: {len(rows)}")
    print(f"Groups (n, omega): {len(group_rows)}")
    print(
        "Verification:",
        "objectives", overall["all_objectives_verified"],
        "| weights", overall["all_weights_verified"],
        "| convexity", overall["all_convexity_verified"],
        "| contractions",
        overall["all_cases_exercised_contractions"],
    )
    print(
        "Speedup median:",
        round(overall["speedup_CDM_over_DP"]["median"], 2), "x",
        "| range:",
        round(overall["speedup_CDM_over_DP"]["min"], 2),
        "–",
        round(overall["speedup_CDM_over_DP"]["max"], 2),
        "x",
    )
    print("Output:", output_dir.resolve())

    return {
        "all_instances": all_instances_path,
        "summary_by_n_omega": summary_by_n_omega_path,
        "summary": summary_path,
        "report": report,
    }


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Aggregate general CDM-DP comparison results."
    )
    parser.add_argument(
        "--input-dir",
        type=Path,
        default=DEFAULT_INPUT_DIR,
        help="Directory containing per-instance comparison.csv files.",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=DEFAULT_OUTPUT_DIR,
        help="Directory for the aggregate CSV and JSON outputs.",
    )

    args = parser.parse_args(argv)

    run_aggregation(args.input_dir, args.output_dir)


if __name__ == "__main__":
    main()
