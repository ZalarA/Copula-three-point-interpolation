# Three-point copula interpolation: exact Python computations

This repository supports the revised manuscript **Multivariate copulas with
given values at three points**. It reproduces the computational parts of the
proof and the shortened configuration tables. All mathematical arithmetic uses
integers and exact rational numbers; no numerical tolerances are used.

The manuscript order is:

- Section 2: cell-mass representation and the data polytope.
- Section 3: the interpolation criterion.
- Section 4: coordinate projection and merging (Lemma 4.1).
- Section 5: the trivariate case.
- Appendix A: configurations with distinct coordinate orders in dimensions 4–6.

## Run everything

Use **Python 3.10 or later**. No third-party packages, installation, solver,
or internet connection are needed. Extract the repository and open a terminal
in this directory:

```sh
python run_all.py
```

On systems where Python is called `python3`, substitute `python3` in these
commands. The full run performs:

1. Symmetry enumeration, including all five bivariate base types and the ten
   higher-dimensional representatives retained in the revised manuscript.
2. Fresh facet enumeration by the exact double-description algorithm.
3. Checks of every theorem inequality on every generating vertex, and checks
   that every enumerated facet occurs in the theorem's families.
4. Fresh enumeration of the projection multiplier rays and verification of
   all **3,216 nonnegative rational certificate identities**.
5. The symbolic cancellation, canonical-representative, and numerical examples.
6. Regeneration of all shortened count and additional-facet tables.

Progress is printed as computations finish. A failed check raises an error and
the process exits unsuccessfully. A successful run writes `results/`, ending
with `run_summary.json` containing `"complete": true`. Mathematical checks are
explicit and remain active even if Python is invoked with `-O`.

## Expected manuscript tables

Only configurations whose coordinate order strings are **pairwise distinct**
appear in the revised tables. Repeated order strings are handled by the
projection and gluing lemmas.

| Dimension | Types | Labelled order lists | Facets | Baseline facets | Additional facets |
| --- | ---: | ---: | ---: | ---: | ---: |
| 3 | 4 | 120 | 120 | 108 | 12 |
| 4 | 4 | 360 | 170 | 139 | 31 |
| 5 | 1 | 720 | 56 | 42 | 14 |
| 6 | 1 | 720 | 67 | 48 | 19 |

Facet counts are sums over one representative of each symmetry type; they
are not weighted by orbit size. The ten representatives have **413 facets**,
of which **76** are additional to the baseline. A minimum of several
expressions represents one linear inequality for each constituent.

The bivariate verification is separate: five types, covering 36 labelled
order lists, have 83 facets in total, all in the baseline.

For each of the six orders of the selected remaining coordinate `s`, the
projection calculation has 80 simultaneous-system rows, 67 hypotheses,
14 nonzero coefficient types, 47 multiplier rays, and 536 projected inequalities.

## Run individual parts

```sh
# Equivalence classes for the revised dimension-four table:
python generate_order_classes.py --dimension 4

# Save representatives, position matrices, and orbit sizes:
python generate_order_classes.py --dimension 6 --output results/orders_6.json

# Include repeated coordinate orders, for comparison with the earlier tables:
python generate_order_classes.py --dimension 3 --include-repeated

# Recompute only the four retained trivariate facet lists:
python compute_extreme_rays.py --dimensions 3

# Recompute all finite base cases used by the revised manuscript:
python compute_extreme_rays.py --dimensions 2 3 4 5 6

# Projection lemma, using double description for the multiplier rays:
python compute_merging_rays.py

# Worked examples:
python check_examples.py
python -m examples.canonical_example
python -m examples.criterion_example

# Regenerate tables after a facet run containing dimensions 3,4,5,6:
python generate_tables.py

# Small regression tests:
python -m unittest discover -s tests -v
```

Each computational runner accepts `--output PATH`. Results are replaced on
rerun; `data/` contains fixed reference input and is never rewritten. By default,
paths are resolved relative to the repository, even if a script is launched
from another working directory.

`python run_all.py --quick` skips fresh facet enumeration. It checks the saved
normals for validity, extremality, symmetry, and agreement with the theorem,
and still recomputes the projection. This is useful for checking an installation,
but it does **not** independently establish completeness of the facet lists.
Use the default full command to reproduce that part of the proof.

## Files and their roles

| File or directory | Purpose |
| --- | --- |
| `run_all.py` | One command for all computations, examples, and tables. |
| `copula_verification/orders.py` | Group action, `canonical`, orbit sizes, and position matrices. |
| `copula_verification/exact.py` | `basis_indices`, rational inversion, nullspaces, and `enumerate_rays`. |
| `copula_verification/polytope.py` | `vertices`, the data-polytope model, and all theorem normals. |
| `copula_verification/projection.py` | Simultaneous systems, multiplier cones, and projected inequalities. |
| `copula_verification/verification.py` | Fresh computations, complete-list comparisons, and rational identities. |
| `copula_verification/tables.py` | Validated compact minima and CSV/JSON/LaTeX table output. |
| `copula_verification/criterion.py` | Exact numerical evaluation of all interpolation conditions. |
| `copula_verification/examples.py` | Symbolic and numerical worked examples. |
| `data/facets_reference.json` | Complete normals for the five bivariate and ten retained higher-dimensional cases. |
| `data/projection_certificates.json` | All 3,216 supplied rational certificate identities. |
| `data/provenance.json` | Source hashes and the mapping from old to revised case numbers. |
| `reference_results/` | Outputs recorded from a successful full run of this package. |
| `docs/FUNCTIONS.md` | Function-by-function guide and calling signatures. |
| `docs/ALGORITHMS.md` | Mathematical meaning of the two double-description computations. |
| `docs/DATA_FORMAT.md` | Coefficient conventions and certificate formats. |
| `tests/` | Independent small mathematical regression tests. |

The output tables are `results/tables/dimension_3_tables.tex` for Section 5 and
`results/tables/appendix_tables.tex` for Appendix A. They require the LaTeX
packages `booktabs`, `longtable`, and `array`. They contain the same retained
cases and inequality constituents as the manuscript; they are table fragments,
not a replacement manuscript. No subsection page breaks are forced.

## Use the functions directly

```python
from copula_verification import canonical, order_orbits, DataPolytope, enumerate_rays

# Python point labels are 0,1,2. These rows mean 123,132,213 in the paper.
orders = ((0, 1, 2), (0, 2, 1), (1, 0, 2))
representative = canonical(orders)
classes = order_orbits(3)              # four distinct-order types
model = DataPolytope(representative)
H = model.vertices(homogeneous=True)  # 64 rows, 13 columns
normals, peak = enumerate_rays(H)      # 28 primitive facet normals
```

For exact numerical input, use integers, `fractions.Fraction`, or strings such
as `"0.2"` or `"1/5"`; binary floats are deliberately rejected by the criterion
helper. `criterion_slacks` takes a **d-by-3 list of coordinate columns** and
three prescribed values. It returns all slacks, including every constituent
of every upper minimum.

## Scope and reproducibility

The code covers the finite computations used by the proof. The analytic
selection of the most restrictive remaining column, the gluing argument,
and the induction are justified in the manuscript. In particular, this
package does not enumerate data polytopes in every dimension above six or
construct an interpolating copula for arbitrary numerical input.

The facet references are used for comparison after fresh enumeration. The
projection rays and all projected inequalities are also reconstructed from
the system. The **Farkas weights** themselves are supplied as certificate
data and checked exactly, not found by an optimization solver during a run.
Their discovery method is not needed to verify the coefficient identities.

The revised numbering is:

| Dimension | Original case numbers | Revised case numbers |
| --- | --- | --- |
| 3 | 7, 8, 9, 10 | 1, 2, 3, 4 |
| 4 | 21, 22, 23, 24 | 1, 2, 3, 4 |
| 5 | 42 | 1 |
| 6 | 83 | 1 |

For GitHub, upload the **extracted contents of this directory**, preserving
the folders. `README.md` is the repository landing page. Keep `data/` and
`reference_results/` with the code. The `.gitignore` excludes Python caches
and local reruns in `results/`. No repository URL, DOI, or software license
has been assigned by this package.
