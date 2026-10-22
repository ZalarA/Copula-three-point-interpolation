# Copula three point interpolation 

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.XXXXXXX.svg)](https://doi.org/10.5281/zenodo.XXXXXXX)
<!-- Replace XXXXXXX with the Zenodo concept DOI ("Cite all versions"), which always resolves to the latest release. -->

This repository contains the code that was used to produce results of the article MULTIVARIATE COPULAS WITH
GIVEN VALUES AT THREE ARBITRARY POINTS by MATJAŽ OMLADIČ, MARTIN VUK AND ALJAŽ ZALAR.

The computer-assisted parts of the proof are verified by two independent
implementations, one in Python and one in Julia. Both use exact rational
arithmetic only; no floating-point tolerances are involved in any accepted result.

| Directory | Contents |
| --- | --- |
| `Python-code-new/` | Python verification of all computational claims (facets, projection lemma, examples, tables) |
| `python-code/` | Stand-alone Python verifier of the projection (merging) lemma with its own certificate |
| `julia/ThreePointsCopula/` | Independent Julia re-verification, written without using the Python code or certificates |
| `TeX/` | The manuscript |

All commands below are run from the repository root.

## Python verification

Requires **Python 3.10 or later**. Verification uses only the standard library,
so no packages need to be installed. On systems where Python is called
`python3`, substitute `python3` below. Do not run with `python -O`.

### Full verification

```sh
cd Python-code-new
python run_all.py
```

This enumerates the symmetry types, recomputes all facet lists by the exact
double-description method, checks every facet against the theorem's
inequality families, reconstructs the projection multiplier rays and verifies
all 3,216 rational certificate identities, checks the worked examples and
regenerates the tables. A failed check stops the run with a nonzero exit
status. A successful run writes its output to `Python-code-new/results/`,
ending with `run_summary.json` containing `"complete": true`. The output can be
compared with `Python-code-new/reference_results/`.

For a fast installation check, `python run_all.py --quick` skips the fresh
facet enumeration and only checks the saved facet normals. It does **not**
establish completeness of the facet lists.

Individual parts can also be run separately:

```sh
cd Python-code-new
python generate_order_classes.py --dimension 4        # symmetry types
python compute_extreme_rays.py --dimensions 2 3 4 5 6 # facet enumeration
python compute_merging_rays.py                        # projection lemma
python check_examples.py                              # worked examples
python generate_tables.py                             # LaTeX/CSV tables
python -m unittest discover -s tests -v               # regression tests
```

See [`Python-code-new/README.md`](Python-code-new/README.md) and
`Python-code-new/docs/` for details.

### Projection lemma only

```sh
python python-code/verify_split.py
python -m unittest discover -s python-code -p "test_*.py" -v
```

The verifier checks the included `python-code/split_certificate.json` and ends
with `PASS: all 11358 identities verified; ...`. Regenerating the certificate
(`python python-code/generate_split_certificate.py`) additionally needs SciPy
(`python -m pip install -r python-code/requirements.txt`); the found
multipliers are always rechecked exactly. See
[`python-code/README.md`](python-code/README.md).

## Julia verification

Requires **Julia 1.11 or later**. Install the dependencies once (CDDLib,
Polyhedra, MathOptInterface and Nemo, pinned in `Manifest.toml`):

```sh
julia --project=julia/ThreePointsCopula -e "using Pkg; Pkg.instantiate()"
```

Run the test suite (about 2 minutes: dimensions 3–5, one order of `s`):

```sh
julia --project=julia/ThreePointsCopula -e "using Pkg; Pkg.test()"
```

Setting the environment variable `TPC_FULL=1` extends the tests to dimension 6
and all six orders of the selected coordinate `s`.

Run the full verification for dimensions d = 3..6 and all six orders of `s`
(about 6 minutes):

```sh
julia --project=julia/ThreePointsCopula julia/ThreePointsCopula/scripts/verify_all.jl
```

Selected dimensions can be passed as arguments, e.g. `verify_all.jl 5`. The
script compares the computed count rows, additional facet inequalities and
totals with the tables parsed from `TeX/Manuscript.tex`, and prints `PASS` or
`FAIL`.

See [`julia/README.md`](julia/README.md) for a mapping of each verified claim to
the code, and [`julia/VERIFICATION_REPORT.md`](julia/VERIFICATION_REPORT.md) for
the results of a complete run.
