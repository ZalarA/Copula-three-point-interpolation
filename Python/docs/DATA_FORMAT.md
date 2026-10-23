# Data and index conventions

## Indexing

- Python point labels and coordinate indices start at zero.
- Printed point labels and coordinate indices start at one.
- Ranks and grid-band numbers are 1,2,3 and 1,2,3,4, respectively.
- `orders[i]` is an ordering of point labels; `ranks[i][p]` is its inverse:
  the position of point p in coordinate i.
- A row `(0,2,1)` is printed as the order string `132`.

## Facet normals

For dimension d, the coefficient order is

    delta_11, delta_12, delta_13, ..., delta_d1, delta_d2, delta_d3,
    q_1, q_2, q_3, constant.

The corresponding data vector has last entry 1. A normal a represents the
inequality a dot data >= 0. Delta_i in the manuscript is the middle gap
`delta_i2`; a threshold t_ij is the sum of the first j widths.

Normals are primitive integer vectors. The gcd is divided out as a positive
number; their signs must not be changed. Every normal has length 3d+4.

`data/facets_reference.json` has a `dimensions` array. Each dimension has
`cases`, with these fields:

| Field | Meaning |
| --- | --- |
| `case` | Revised case number, starting at one in each dimension. |
| `original_case` | Case number before repeated order strings were removed. |
| `orders` | Coordinate rows using zero-based point labels. |
| `orbit_size` | Number of labelled coordinate-order lists in this orbit. |
| `facets` | Number of full primitive facet normals. |
| `baseline` | Facets belonging to the grid/one-point/pairwise families. |
| `upper` | Additional upper three-point facets. |
| `lower` | Additional lower sum facets. |
| `normals` | Sorted complete list of primitive normals. |

The regenerated `results/facets.json` also records `order_strings`, coefficient
names, peak intermediate ray counts, timings, and whether fresh double
description was performed. Exact normals and counts are deterministic;
timings depend on the machine.

## Projection data

The full row length is 40. The retained row length is 37:

| Python slice | Entries |
| --- | --- |
| `0:3` | First three band widths of u. |
| `3:6` | First three band widths of v. |
| `6:9` | First three band widths of s. |
| `9:33` | Four band totals for each of six aggregate order groups. |
| `33:36` | q_1,q_2,q_3. |
| `36` | Constant, evaluated at 1. |
| `37:40` | z_1,z_2,z_3, eliminated by projection. |

Aggregate groups follow `PERMS`, the lexicographically ordered permutations
of `(0,1,2)`. Each of the six cases in `projection_certificates.json` contains:

- `order`: the order of s, using zero-based labels;
- `candidates`: the sorted 67 retained hypothesis normals;
- `circuits`: the number 47 of primitive type-level multiplier rays;
- `certificates`: 536 records with `normal` and `combination`.

A `combination` entry `[k, num, den]` is the rational weight `num/den` on
`candidates[k]`. The verifier requires a valid zero-based index, a nonnegative
integer numerator, and a positive integer denominator. It sums exactly using
`fractions.Fraction` and checks all 37 coefficients.

The regenerated `results/projection.json` additionally records the 14 types,
the kernel basis, a strictly positive kernel point, all 47 multiplier rays,
all 536 projected normals, and identity counts for each order.

The reference identity file retains the original coefficient ordering
unchanged. Changing that ordering without remapping certificate indices
invalidates the identities.
