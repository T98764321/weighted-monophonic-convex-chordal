# Reproducibility

## Environment

The project environment used for the experiments:

- Python 3.10.12
- NetworkX 3.4.2
- pytest 9.2.0

Install dependencies from the repository root:

    python -m pip install -r requirements-dev.txt

## Automated tests

Run:

    python -m pytest -q

The pytest suite checks core-module imports. The standalone programs in validation/ provide additional algorithm checks.

## Standalone validation programs

The validation/ directory contains:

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

Some programs perform exhaustive enumeration and may take substantial time. Review each program's reported checks and exit status.

## Archived data

The data/ directory contains selected records for general chordal instances, CDM/DP comparisons, the 2019 baseline, clique-tree DP comparisons, private-vertex compression, high-beta scaling, and rooted-poset structural experiments.

The systematic high-beta experiments and the supplementary compact-score stress test are separate experiment groups.

Preserve archived data when running new experiments. Record the parameters, software environment, and output provenance for new runs.

## Performance measurements

Benchmark results depend on instance construction, execution order, instrumentation, hardware, and memory limits. Report measurements together with the experimental protocol used to obtain them.
