"""Section 4: simultaneous systems and exact elimination of z_1,z_2,z_3.

Full coefficient rows have 40 entries:
  0:3   first three band widths of u (order 123)
  3:6   first three band widths of v (order 123)
  6:9   first three band widths of a selected remaining coordinate s
  9:33  four aggregate band totals for each of the six orders in PERMS
  33:36 prescribed values q_1,q_2,q_3
  36    constant (evaluated at 1)
  37:40 merged-coordinate unknowns z_1,z_2,z_3

A row is h + b dot z >= 0, with h=row[:D] and b=row[D:]. Aggregates encode
sums over coordinates, so their total mass is the number of coordinates
represented. Empty groups, including all aggregates for d=3, are allowed.
"""

from itertools import product

from .exact import basis_indices, check, dot, enumerate_rays, integer_kernel_columns, primitive
from .orders import PERMS

D, Z = 37, 3
L = D + Z


def unit(index):
    """Select one entry of the full 40-entry affine data vector."""
    return tuple(int(i == index) for i in range(L))


def add(*vectors):
    """Add full coefficient rows; an empty sum returns the zero row."""
    return tuple(sum(vector[i] for vector in vectors) for i in range(L))


def mul(scale, vector):
    """Scale all coefficients, including the affine constant."""
    return tuple(scale * value for value in vector)


ONE = unit(D - 1)
Q = tuple(unit(33 + p) for p in range(3))


def coordinate(order, offset, aggregate=False):
    """Encode one column, or the sum of equally ordered columns.

    Individual columns have mass one and three free band widths. An
    aggregate has four free totals. Only individual columns supply an
    outer-minimum upper bound; aggregate sums must not be used as anchors.
    """
    order = tuple(order)
    if order not in PERMS:
        raise ValueError("A coordinate order must permute (0, 1, 2).")
    widths = [unit(offset + j) for j in range(4 if aggregate else 3)]
    if not aggregate:
        widths.append(add(ONE, mul(-1, add(*widths))))
    return {
        "order": order,
        "widths": widths,
        "mass": add(*widths),
        "x": [add(*widths[:order.index(p) + 1]) for p in range(3)],
        "anchor": not aggregate,
    }


def zcoordinate():
    """Encode 0 <= z_1 <= z_2 <= z_3 <= 1 by four nonnegative widths."""
    x = [unit(D + p) for p in range(3)]
    return {
        "order": (0, 1, 2), "mass": ONE, "x": x, "anchor": True,
        "widths": [x[0], add(x[1], mul(-1, x[0])), add(x[2], mul(-1, x[1])), add(ONE, mul(-1, x[2]))],
    }


def family(coords, three_point=True):
    """Construct the theorem families and grid-order slacks.

    With three_point=False, return only the local bivariate conditions
    C1-C2 and band constraints. Otherwise include the selected R1-R6 or
    original H1-H6 rows. Every returned expression is required to be >= 0.
    """
    rows = [width for obj in coords for width in obj["widths"]]
    for p in range(3):
        rows.append(Q[p])
        # Lower Frechet bound: q_p - 1 + sum(mass - threshold_p).
        rows.append(add(Q[p], mul(-1, ONE), *(add(obj["mass"], mul(-1, obj["x"][p])) for obj in coords)))
        for obj in coords:
            if obj["anchor"]:
                rows.append(add(obj["x"][p], mul(-1, Q[p])))
    for a in range(3):
        for b in range(3):
            if a != b:
                # Fixed orders determine the terms of each positive-part sum.
                rows.append(add(Q[b], mul(-1, Q[a]), *(
                    add(obj["x"][a], mul(-1, obj["x"][b]))
                    for obj in coords if obj["order"].index(a) > obj["order"].index(b)
                )))
    if not three_point:
        return set(rows)
    for c in range(3):
        a, b = [p for p in range(3) if p != c]
        leaks = []
        for obj in coords:
            low = min((a, b), key=obj["order"].index)
            if obj["order"].index(low) > obj["order"].index(c):
                leaks.append(add(obj["x"][low], mul(-1, obj["x"][c])))
        # Split the outer minimum into one row for each individual anchor.
        for obj in coords:
            if obj["anchor"]:
                high = max((a, b), key=obj["order"].index)
                rows.append(add(obj["x"][high], *leaks, Q[c], mul(-1, Q[a]), mul(-1, Q[b])))
    rows.append(add(*Q, mul(-2, ONE), *(
        add(mul(2, obj["mass"]), mul(-1, obj["x"][obj["order"][0]]), mul(-1, obj["x"][obj["order"][2]]))
        for obj in coords
    )))
    return set(rows)


def build(order):
    """Return (80 simultaneous-system rows, 67 original hypothesis rows).

    This is the selected system justified by the most-restrictive-column
    argument in Lemma 4.1. The analytic argument recovers all remaining
    upper bounds. The code verifies the finite selected system for all six
    orders of s; it does not replace that analytic selection argument.
    """
    u, v, s = coordinate((0, 1, 2), 0), coordinate((0, 1, 2), 3), coordinate(order, 6)
    aggregates = [coordinate(o, 9 + 4 * j, True) for j, o in enumerate(PERMS)]
    reduced = family([zcoordinate(), s] + aggregates)
    local = family([u, v], three_point=False)
    converted = []
    for row in local:
        row = list(row)
        # The prescribed values of the local bivariate problem are z, not q.
        for p in range(3):
            row[D + p], row[33 + p] = row[33 + p], 0
        converted.append(tuple(row))
    hypotheses = {row[:D] for row in family([u, v, s] + aggregates)}
    return reduced | set(converted), hypotheses


def double_description_circuits(types):
    """Enumerate the nonnegative kernel rays of the 14 coefficient types.

    B has the types as columns. An integer rational-nullspace basis N gives
    lambda = N*t, so {lambda >= 0 : B*lambda=0} becomes {t : N*t >= 0}.
    The same double-description algorithm used for facets applies here.
    """
    matrix = [[coefficient[i] for coefficient in types] for i in range(Z)]
    columns = integer_kernel_columns(matrix)
    kernel = list(map(tuple, zip(*columns)))

    # Prove full dimension in nullspace coordinates by constructing a strictly
    # positive multiplier in ker(B). Signed unit types cancel the residuals.
    interior = [1] * len(types)
    for axis in range(Z):
        residual = dot(matrix[axis], interior)
        if residual:
            sign = -1 if residual > 0 else 1
            correction = tuple(sign if j == axis else 0 for j in range(Z))
            interior[types.index(correction)] += abs(residual)
    check(all(x > 0 for x in interior), "The kernel point is not strictly positive.")
    check(all(dot(row, interior) == 0 for row in matrix), "The interior point is not in the kernel.")

    reduced_rays, peak = enumerate_rays(kernel)
    rays = sorted({primitive([dot(row, ray) for row in kernel]) for ray in reduced_rays})
    check(len(rays) == len(reduced_rays), "The nullspace map is not injective on rays.")
    for ray in rays:
        check(all(x >= 0 for x in ray), "A multiplier is negative.")
        check(all(dot(row, ray) == 0 for row in matrix), "Multiplier cancellation failed.")
        support = [i for i, value in enumerate(ray) if value]
        restricted = [[row[i] for i in support] for row in matrix]
        check(2 <= len(support) <= 4, "Unexpected multiplier support.")
        check(len(basis_indices(restricted)) == len(support) - 1, "A multiplier support is not minimal.")
    return rays, columns, interior, peak


def projected_from_rays(rows, types, rays):
    """Expand every type-level ray into all choices of actual input rows.

    Rows sharing b can have different retained expressions h. All choices
    are essential. Zero-b rows already constrain only the retained data and
    are kept directly. Zero projected expressions are tautologies.
    """
    groups = {}
    for row in rows:
        groups.setdefault(row[D:], []).append(row[:D])
    projected = {primitive(row) for row in groups.pop((0, 0, 0), []) if any(row)}
    for ray in rays:
        support = [i for i, value in enumerate(ray) if value]
        for selected in product(*(groups[types[i]] for i in support)):
            expression = tuple(sum(ray[i] * row[j] for i, row in zip(support, selected)) for j in range(D))
            if any(expression):
                projected.add(primitive(expression))
    return projected
