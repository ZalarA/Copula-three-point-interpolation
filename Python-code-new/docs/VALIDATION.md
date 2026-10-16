# Recorded validation

A full run was completed on 16 October 2026 with Python 3.12.14.
The run used fresh double-description computations, not the quick mode.

- All five bivariate types: 83 facets, all in the baseline.
- All ten retained higher-dimensional types: 413 complete facet normals.
- Every additional table constituent: 76 exact normals.
- All six projection systems: 47 multiplier rays and 536 projected inequalities each.
- All 3,216 nonnegative rational identities checked coefficient by coefficient.
- All symbolic cancellations and numerical worked examples passed.
- Eight independent regression tests passed.

The recorded outputs are in `reference_results/`. Runtime and platform details
are in `reference_results/run_summary.json`; progress is in
`reference_results/verification.log`. A new run writes to `results/` and leaves
the recorded reference output unchanged.

The final archive was also extracted into a separate directory and its quick
verification command was run from outside that directory. This checks that
imports, companion-file paths, and all necessary input data travel with the code.
