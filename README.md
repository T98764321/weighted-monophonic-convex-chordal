# Weighted Monophonic-Convex Optimization on Chordal Graphs

This repository contains the algorithms, experimental scripts, validation programs, and selected computational data accompanying:

**Weighted Monophonic-Convex Optimization on Chordal Graphs via Clique-Tree Dynamic Programming**

**Paper:** [arXiv:2612.22162](https://arxiv.org/abs/2612.22162)

## Requirements

- Python 3.10 or later
- NetworkX 3.4.2
- pytest 9.2.0 for the test suite

Install dependencies with:

    python -m pip install -r requirements-dev.txt

## Repository structure

- scripts/: algorithm implementations and experiment drivers
- tests/: pytest tests
- validation/: standalone validation programs
- data/: selected input instances and experimental results
- docs/: reproducibility documentation

## Main implementations

- cdm_general_chordal.py: chordal graph and clique-tree routines
- cdm_general_engine.py: general-chordal CDM optimization engine
- verify_clique_tree_convex_dp_v2.py: compact-score clique-tree DP
- verify_clique_tree_convex_dp_seq.py: sequential clique-tree DP
- benchmark_private_vertex_compression.py: private-vertex compression experiments
- verify_private_vertex_compression.py: independent compression verifier

## Tests

Run the pytest suite from the repository root:

    python -m pytest -q

The pytest suite checks core-module imports. Additional algorithm validation programs are available in validation/. See docs/reproducibility.md for instructions.

## Experimental data

The data/ directory preserves selected records for general chordal instances, CDM/DP comparisons, clique-tree DP experiments, private-vertex compression, high-beta scaling, and rooted-poset structural experiments.

## Citation

Please cite the paper using its arXiv record:

[Weighted Monophonic-Convex Optimization on Chordal Graphs via Clique-Tree Dynamic Programming](https://arxiv.org/abs/2612.22162) (arXiv:2612.22162).
