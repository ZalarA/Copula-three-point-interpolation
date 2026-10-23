# Function guide

These signatures and descriptions come from the supplied Python modules.
The code also contains comments explaining the algorithmic steps. Point and
coordinate indices are zero-based unless a function returns manuscript notation.

## `copula_verification/criterion.py`

### `rational(value)`

Accept integers, Fractions, or rational/decimal strings; reject floats.

Fraction('0.2') is exactly 1/5. Fraction(0.2) instead represents a binary
approximation, which is usually not the intended input for this code.

### `criterion_slacks(coordinates, values)`

Return all exact slacks, grouped by the six theorem families.

coordinates[i][p] is the i-th coordinate of prescribed point p. Thus
input is a d-by-3 list of coordinate triples, NOT a 3-by-d point list.
A dataset satisfies the criterion exactly when every returned slack
is nonnegative. All outer-minimum constituents are retained separately.

### `satisfies_criterion(coordinates, values)`

Return True iff every exact inequality in Theorem 3.1 is satisfied.

## `copula_verification/exact.py`

### `check(condition, message)`

Raise an error on a failed mathematical check (also under python -O).

### `dot(a, b)`

Evaluate a linear form; callers supply vectors of equal length.

### `primitive(vector)`

Divide a nonzero integer vector by its positive gcd, preserving sign.

### `basis_indices(matrix, target=None)`

Return indices of independent rows, stopping at the requested rank.

Integer cross-multiplication cancels pivots without numerical division.
Removing a common factor after each cancellation keeps integers small.
Empty input has rank zero. By default, seek the full column rank.

### `inverse(matrix)`

Invert a nonsingular square matrix by rational Gauss-Jordan elimination.

### `enumerate_rays(matrix, verbose=False)`

Enumerate primitive extreme rays of {a : matrix * a >= 0}.

This routine is intended for a full-dimensional pointed cone whose input
rows have full column rank. Both cones used in the manuscript meet these
assumptions. Return (sorted rays, largest intermediate ray count).

### `integer_kernel_columns(matrix)`

Return an integer basis of the rational nullspace, stored as columns.

This is a basis over Q, not a claim about generating the integer kernel
as a lattice. A rational basis is exactly what the cone reduction needs.

## `copula_verification/examples.py`

### `negative(x)`

Negate a full projection row.

### `difference(x, y)`

Subtract two full projection rows.

### `leakage(obj, a, b, c)`

Encode (min(x_a,x_b)-x_c)_+ after fixing the coordinate order.

### `check_cancellations()`

Verify the two-row and four-row symbolic cancellation examples.

### `check_numeric()`

Verify original, reduced, and local data in the product-copula example.

### `canonical_worked_example()`

Return every stage of the worked relabeling example, in paper notation.

### `check_trivariate_implication()`

Verify the baseline implication discussed in Section 5, retained Case 1.

### `verify_examples()`

Run the symmetry, symbolic cancellation, and numerical worked examples.

## `copula_verification/io.py`

### `load_json(path)`

Read UTF-8 JSON; malformed or missing input raises the original error.

### `save_json(path, value)`

Replace a JSON output atomically, preserving valid files on interruption.

## `copula_verification/orders.py`

### `validate_orders(rows)`

Return immutable rows, requiring each row to permute (0, 1, 2).

### `canonical(rows)`

Return the lexicographically least representative of an orbit.

For each p in S_3, replace each label v by p[v], then sort the coordinate
rows as whole objects. Taking the minimum removes the remaining label
choice. The worked example is in examples/canonical_example.py.

### `order_strings(rows)`

Convert Python rows such as (0, 2, 1) to manuscript strings '132'.

### `ranks_from_orders(rows)`

Return R[i][p], the one-based position of point p in coordinate i.

### `orbit_size(rows)`

Count labelled coordinate-order lists in the orbit, including repeats.

### `order_orbits(d, distinct=True)`

Return {canonical representative: orbit size} in sorted order.

distinct=True is the revised manuscript convention: a coordinate order
can occur only once. For d > 6 the result is empty. distinct=False also
includes repeated orders, useful for comparisons with earlier versions.
Multisets/subsets suffice because coordinate permutations are symmetries.

## `copula_verification/polytope.py`

### `DataPolytope`

One fixed coordinate-order configuration, in any dimension d >= 2.

### `DataPolytope.__init__(self, orders)`

Validate the order rows and initialize the fixed coefficient layout.

### `DataPolytope.unit(self, index)`

Select one entry of the homogeneous data vector.

### `DataPolytope.add(self, *vectors)`

Add coefficient rows; an empty sum is the zero row.

### `DataPolytope.mul(scale, vector)`

Scale an affine expression, including its constant coefficient.

### `DataPolytope.threshold(self, coordinate, rank)`

Express t_(coordinate+1,rank) as a cumulative sum of band widths.

### `DataPolytope.q(self, point)`

Select q_(point+1), using zero-based point labels.

### `DataPolytope.coefficient_names(self)`

List the entries in a facet normal, in their exact storage order.

### `DataPolytope.vertices(self, homogeneous=False)`

Construct all 4**d cell data vectors from Lemma 2.3.

Each cell puts unit mass into one band in each coordinate. Its last
three indicators record membership in the prescribed lower orthants.
The fourth band width is omitted because the four widths sum to one.

### `DataPolytope.upper_normal(self, omitted, outer)`

Expand one constituent of the upper three-point minimum.

### `DataPolytope.candidate_normals(self)`

Return sets (baseline, upper triples, lower triple) from Theorem 3.1.

Baseline includes nonnegative bands, one-point Frechet bounds, and
both directions of every pairwise bound. The fixed ranks resolve
every positive part. All minima are split into individual rows.

### `vertices(orders)`

Convenience interface returning unhomogenized Section 2 data vertices.

## `copula_verification/projection.py`

### `unit(index)`

Select one entry of the full 40-entry affine data vector.

### `add(*vectors)`

Add full coefficient rows; an empty sum returns the zero row.

### `mul(scale, vector)`

Scale all coefficients, including the affine constant.

### `coordinate(order, offset, aggregate=False)`

Encode one column, or the sum of equally ordered columns.

Individual columns have mass one and three free band widths. An
aggregate has four free totals. Only individual columns supply an
outer-minimum upper bound; aggregate sums must not be used as anchors.

### `zcoordinate()`

Encode 0 <= z_1 <= z_2 <= z_3 <= 1 by four nonnegative widths.

### `family(coords, three_point=True)`

Construct the theorem families and grid-order slacks.

With three_point=False, return only the local bivariate conditions
C1-C2 and band constraints. Otherwise include the selected R1-R6 or
original H1-H6 rows. Every returned expression is required to be >= 0.

### `build(order)`

Return (80 simultaneous-system rows, 67 original hypothesis rows).

This is the selected system justified by the most-restrictive-column
argument in Lemma 4.1. The analytic argument recovers all remaining
upper bounds. The code verifies the finite selected system for all six
orders of s; it does not replace that analytic selection argument.

### `double_description_circuits(types)`

Enumerate the nonnegative kernel rays of the 14 coefficient types.

B has the types as columns. An integer rational-nullspace basis N gives
lambda = N*t, so {lambda >= 0 : B*lambda=0} becomes {t : N*t >= 0}.
The same double-description algorithm used for facets applies here.

### `projected_from_rays(rows, types, rays)`

Expand every type-level ray into all choices of actual input rows.

Rows sharing b can have different retained expressions h. All choices
are essential. Zero-b rows already constrain only the retained data and
are kept directly. Zero projected expressions are tautologies.

## `copula_verification/tables.py`

### `additional_spec(record)`

Group additional upper facets by their omitted point label.

### `expand_printed(d, groups, has_lower)`

Convert displayed t_ij and Delta_i terms directly back to normals.

### `latex_extra(groups, has_lower)`

Print one compact inequality per upper family, followed by S >= L.

### `dimension_tables(dimension)`

Return count and extra-facet LaTeX tables for one retained dimension.

### `write_tables(facets, output)`

Write CSV/JSON tables and separate Section 5 and Appendix A LaTeX files.

## `copula_verification/verification.py`

### `verify_farkas_identity(candidates, entry)`

Verify one exact nonnegative rational combination, including constants.

Each weight is stored as [zero-based hypothesis index, numerator,
denominator]. The index refers to the lexicographically sorted list of
the 67 hypothesis coefficient rows, NOT to the manuscript family number.

### `verify_facets(dimensions=(2, 3, 4, 5, 6), output=None, recompute=True)`

Check all bivariate types and the retained higher-dimensional types.

recompute=True establishes completeness by fresh double description.
False checks saved normals for validity, extremality, symmetry, and
agreement with the theorem; it does NOT independently prove completeness.

### `verify_projection(output=None)`

Recompute all multiplier rays and verify all 6*536 Farkas identities.
