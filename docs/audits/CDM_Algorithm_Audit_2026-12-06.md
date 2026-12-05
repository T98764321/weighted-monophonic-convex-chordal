# CDM Algorithm Audit Record

**Date:** 2026-12-06  
**Repository:** `T98764321/weighted-monophonic-convex-chordal`  
**Audit branch:** `audit/rooted-poset-oracle`  
**Production baseline:** the repository's existing implementation; no production algorithm file was changed as part of this audit record.  
**Status:** all reported validation runs passed.

## 1. Scope and interpretation

This record consolidates the finite-instance validation performed for the general-chordal CDM implementation. The checks cover (i) the production rooted-poset relation constructor, (ii) the Picard maximum rooted-ideal optimizer, (iii) rooted recursive solving in the no-blocking-arcs regime, (iv) global weighted monophonic-convex optimization on small chordal graphs by direct enumeration, and (v) the 54 archived CDM/DP experimental instances.

These are computational checks over the stated finite test families. They are evidence about the tested implementation and instances, **not a replacement for the mathematical correctness proof for arbitrary chordal graphs**.

## 2. Validation results

### 2.1 Production rooted-poset relation constructor

**Script:** `validation/validate_cdm_rooted_poset_production.py`

The oracle independently enumerates simple paths to each dummy root, retains induced paths, and compares the resulting relation pairs with `rooted_poset_relations()`.

Reported run:

- Connected chordal graphs: **353**
- Rooted instances: **1,381**
- Relation pairs checked: **30,430**
- Result: **PASS**

### 2.2 Picard maximum rooted-ideal optimizer

**Script:** `validation/validate_cdm_rooted_picard_oracle.py`

For each rooted instance, the test compares the production Picard/min-cut optimizer against direct enumeration of root-containing order ideals under four weight patterns.

Reported run:

- Connected chordal graphs: **353**
- Rooted instances: **1,381**
- Optimization cases: **5,524**
- Ideal subsets enumerated: **1,264,736**
- Result: **PASS**

This validates the rooted-ideal optimization subroutine on the tested instances. It does not by itself validate the recursive contraction procedure.

### 2.3 Global weighted monophonic-convex optimization

**Script:** `validation/validate_cdm_global_atlas_oracle.py`

For every connected chordal graph in the NetworkX graph atlas with 2–7 vertices, the oracle directly enumerates all vertex subsets, tests monophonic convexity from induced paths, and compares the exact best weight with `solve_cdm()`. Four deterministic weight families are used per graph.

Reported run:

- Connected chordal graphs: **353**
- Weighted instances: **1,412**
- Monophonic-convex subsets enumerated: **16,106**
- Result: **PASS**

For this finite family, the CDM objective value agreed with direct global enumeration, and every returned set passed the independent monophonic-convexity check.

### 2.4 Rooted recursive solver in the no-blocking-arcs regime

**Script:** `validation/validate_cdm_recursive_rooted_oracle.py`

The rooted-poset/convex-set comparison is restricted to roots with no blocking arcs, which is the regime in which this particular oracle is applicable. Roots with blocking arcs are counted and skipped rather than compared against the uncontracted rooted-poset ideal optimum.

Reported run:

- Connected chordal graphs: **353**
- Total root/weight instances: **5,524**
- No-blocking root/weight instances checked: **4,924**
- Blocking root/weight instances skipped: **600**
- Ideal subsets enumerated: **12,722,400**
- Result: **PASS**

All checked no-blocking instances agreed with direct rooted-ideal enumeration; no contraction occurred in those checked cases, as required by the test.

### 2.5 Re-audit of the 54 archived experimental instances

**Script:** `validation/reaudit_cdm_54_archived_instances.py`

The script reconstructs each archived graph and weight assignment from the instance JSON, reruns CDM and the clique-tree DP, checks the archived objective values and contraction metadata, and independently checks the CDM output's monophonic convexity using the component-neighborhood characterization.

Reported run:

- Archived instances reconstructed: **54**
- CDM/DP objective agreements: **54**
- Independent convexity checks: **54**
- Archived contraction counts reproduced: **54**
- Instance sizes: **20, 30, 40, 60, 80, and 100** vertices
- Result: **PASS**

The detailed per-instance values and contraction counts were printed by the run and supplied in the audit conversation. The aggregate checks above passed for all 54 instances.

**Interpretation limit:** CDM/DP agreement is a cross-implementation consistency check, not an independent proof that either method returns a global optimum on these 54 larger instances. The convexity checks establish feasibility of the returned CDM sets, and the contraction-count checks establish reproducibility of that metadata.

## 3. Investigation of the six-vertex diagnostic case

A six-vertex chordal graph initially produced a discrepancy between a recursively contracted rooted solve (value 4) and brute-force optimization over the uncontracted rooted-poset ideals (value 5). The graph had a root with a blocking arc.

Subsequent checks established:

1. The global monophonic-convex optimum on that graph, found by direct enumeration of all 64 vertex subsets, was **4**.
2. `solve_cdm()` returned value **4** and a monophonic-convex set.
3. The global result therefore agreed with the direct global oracle.
4. The rooted-poset ideal comparison used in the initial diagnostic was not a valid correctness oracle for this blocking-arc case. The rooted-poset/convex-set correspondence used by that test is restricted to the no-blocking-arcs regime.
5. Enumerating tied optimal arc labels did not change the diagnostic rooted contraction discrepancy; this did not establish a global CDM error.

**Disposition:** do not record this graph as a demonstrated global-algorithm counterexample. Record it as an initially over-broad rooted-poset oracle comparison, subsequently resolved by applying the correct oracle scope and checking the global objective directly.

## 4. Overall conclusion

All five validation groups reported above passed. The results provide complementary finite computational evidence:

- the rooted-poset relation constructor agrees with an independent induced-path definition on the tested rooted graphs;
- the Picard optimizer agrees with direct enumeration of rooted ideals on the tested cases;
- the rooted recursive comparison passes throughout its stated no-blocking-arcs domain;
- the global CDM solver agrees with direct enumeration on all tested connected chordal atlas graphs up to seven vertices;
- all 54 archived experimental instances reproduce their CDM/DP objective agreements, returned-set convexity checks, and contraction counts.

No production-algorithm defect was demonstrated by this audit. This conclusion is deliberately limited to the tested cases. It does not assert a new proof of the algorithm's correctness for arbitrary input size; that claim must rest on the paper's mathematical arguments.

## 5. Reproduction commands

Run from the repository root, with the project's Python environment active:

```bash
python validation/validate_cdm_rooted_poset_production.py
python validation/validate_cdm_rooted_picard_oracle.py
python validation/validate_cdm_recursive_rooted_oracle.py
python validation/validate_cdm_global_atlas_oracle.py
python validation/reaudit_cdm_54_archived_instances.py
```

The reported results in this record are the outputs supplied during the 2026-12-06 audit session. Re-running the commands is recommended when the implementation, dependencies, or archived inputs change.

## 6. Repository and branch boundary

This report is committed only to `audit/rooted-poset-oracle`. It does not modify `main`, merge the audit branch, or change the repository's visibility. The second-paper repository remains separate from the identifiability-paper repository. No manuscript TEX/PDF files are added by this report.
