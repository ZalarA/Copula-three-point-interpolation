# Meaning of the computations

## Order configurations

A configuration is a list of `d` permutations of `(0,1,2)`. Each permutation
describes the ordering of the three prescribed points along one coordinate.
The group acts by permuting whole coordinate rows and applying a single common
permutation of point labels to every row.

`canonical(rows)` tries all six common relabelings. For each relabeling it
sorts the rows as whole objects, then chooses the lexicographically smallest
list. It never sorts the labels within a row.

The revised manuscript uses subsets of the six orders. A repeated order is
handled by merging two equally ordered coordinates. Thus the distinct-order
enumeration has 4,4,1,1 classes in dimensions 3,4,5,6. It is empty for d>6.
The optional enumeration with repetitions uses multisets and can be requested
for any positive dimension; its size grows with the dimension.

## Data-polytope facets

There are four bands per coordinate. For every cell, place unit mass in that
cell and record its first three band indicators in each coordinate and its
three prescribed lower-orthant indicators. These are the `4**d` data vertices.
The fourth width is omitted because the four widths in a coordinate sum to one.

Append the constant entry 1 to each vertex, obtaining a matrix H with 3d+4
columns. A normal a is valid precisely when H a >= 0. The data polytope is
full dimensional in its 3d+3 affine variables, so its facets correspond to
the extreme rays of this cone of normals.

The double-description algorithm starts with 3d+4 independent rows H0. The
columns of the exact inverse of H0 give the initial rays. Each remaining
constraint h is inserted in turn. Rays with h r >= 0 survive. An adjacent
positive/negative pair gives the new boundary ray

    (h r_positive) r_negative - (h r_negative) r_positive.

This is a positive combination of the two old rays and satisfies h r = 0.
Active-constraint bit masks identify adjacency: the common active face must
contain no third ray. Primitive normalization removes positive integer scale
factors without reversing the inequality.

Every final ray is checked on all vertices; its active rows must have rank
3d+3. These checks establish validity and extremality. **Completeness** comes
from the incremental enumeration through every row of H, not from counting
or checking a supplied list. The theorem's inequalities are used only after
this enumeration to classify the resulting facets.

## Projection lemma

For each fixed order of s, `projection.build` constructs the selected local
and reduced systems from Lemma 4.1. A row is

    h_k + b_k dot z >= 0.

The analytic most-restrictive-column argument explains why this selected
system is sufficient. Nonnegative multipliers cancel z if the corresponding
weighted sum of b_k is zero. Rows are grouped by their z-coefficient type.
There are 14 distinct nonzero types; put them in the columns of a matrix B.

The multiplier cone is

    {lambda >= 0 : B lambda = 0}.

An exact rational nullspace computation produces an integer basis N, with
14 rows and 11 columns. Writing lambda=N t identifies the cone with

    {t : N t >= 0}.

A strictly positive kernel point verifies full dimension in these nullspace
coordinates. N is injective, so it preserves extreme rays. Double description
returns 47 primitive multiplier rays. This code does not enumerate supports
or use the earlier cofactor algorithm to obtain those rays.

For each multiplier ray, every combination of actual input rows of the
participating types is expanded. Taking only one row per type would lose
projected inequalities. Rows with zero z-coefficients are retained directly.
Removing zero expressions and duplicate positive multiples leaves 536
projected normals for each of the six orders of s.

For every projected normal rho, the supplied certificate records an identity

    rho = sum_j weight_j * hypothesis_j,

with nonnegative rational weights. The verifier reconstructs both sides and
compares every retained coefficient, including the constant. Equality of the
entire projected set with the certificate's normal list checks coverage.
Farkas' alternative then provides feasibility as described in the manuscript.

Aggregated groups have nonnegative four-band totals. Their sums contribute
the dimension constants. An empty group has four zero totals, so the same
identities apply when d=3 and all aggregates are empty.

## Compact tables

For each facet set, the baseline facets are removed. Additional upper
facets are grouped by the omitted point label and written as a minimum of
thresholds plus the common leakage sum. The lower sum bound is kept when it
is a facet. The printed thresholds and gaps are then independently expanded
into band-width coefficients. Their set must equal the complete additional
facet set before a table is written.
