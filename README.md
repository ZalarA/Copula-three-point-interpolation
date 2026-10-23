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
| `Python/` | Python verification of all computational claims (facets, projection lemma, examples, tables) |
| `julia/ThreePointsCopula/` | Independent Julia re-verification, written without using the Python code or certificates |
| `TeX/` | The manuscript |

## Python verification

See [`Python/README.md`](Python/README.md) for requirements, how to run the
verification, and a description of its output.

## Julia verification

See [`julia/README.md`](julia/README.md) for requirements, how to run the
verification, and a mapping of each verified claim to the code.
