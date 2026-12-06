# Reproducibility

## Environment

The development environment used for this project:

- Python 3.10.12
- NetworkX 3.4.2
- pytest 9.2.0

Install dependencies from the repository root:

    python -m pip install -r requirements-dev.txt

## Automated tests

Run:

    python -m pytest -q

The current pytest suite is a core-module import smoke test. It does not execute all standalone algorithm validation programs.

## Standalone validation programs

The validation/ directory preserves the original validation programs:

- validate_cdm_figure8_labels.py
- validate_cdm_general_engine.py
- validate_cdm_fraction_weights.py
- validate_cdm_general_exhaustive.py
- validate_cdm_general_random.py
- validate_cdm_blocking_arcs_independent.py
- validate_cdm_ktree_poset.py
- validate_cdm_poset_minimal_separator.py
- validate_cdm_separator_poset_exhaustive.py
- verify_cdm_exact_poset_oracle.py
- verify_cdm_contraction_instances_exhaustive.py

Run an individual program from the repository root, for example:

    PYTHONPATH=scripts python validation/validate_cdm_figure8_labels.py

Some programs perform exhaustive enumeration and may take substantial time. Inspect their output and exit status. A printed diagnostic summary alone should not be interpreted as a passing assertion.

## CDM implementation audit

The CDM comparison uses an independent implementation of the published Cardinal--Doignon--Merckx procedure. The finite-instance audit record, including the direct convex-set oracle for arc labels and rooted instances with blocking arcs, is maintained in [the CDM algorithm audit](audits/CDM_Algorithm_Audit_2026-12-06.md).

The audit scripts added for this check can be run from the repository root:

    python validation/validate_cdm_rooted_poset_production.py
    python validation/validate_cdm_rooted_picard_oracle.py
    python validation/validate_cdm_recursive_rooted_oracle.py
    python validation/validate_cdm_global_atlas_oracle.py
    python validation/reaudit_cdm_54_archived_instances.py
    python validation/validate_cdm_arc_labels_and_rooted_convex_oracle.py

These are bounded computational checks, not a substitute for the published correctness proof on arbitrary chordal graphs. The 54 archived-instance CDM/DP agreement is a cross-implementation consistency check; direct global optimality is established by exhaustive subset enumeration only for the small structured instances described in the paper.

## Archived data

The data/ directory contains selected records for general chordal instances, CDM/DP comparisons, the 2019 baseline, clique-tree DP comparisons, private-vertex compression, high-beta scaling, and rooted-poset structural experiments.

The systematic high-beta experiments and the supplementary compact-score stress test are separate experiment groups.

Archived data should not be overwritten when running new experiments. New runs should record their parameters, software environment, and output provenance.

## Performance interpretation

Benchmark results depend on instance construction, execution order, instrumentation, hardware, and memory limits. Single-run measurements or measurements collected with memory tracing should be reported with their experimental protocol, not as universal speedup guarantees.
