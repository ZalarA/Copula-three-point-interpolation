"""Exact linear algebra and the incremental double-description algorithm.

All cone rows and rays are integers. Matrix inversion uses Fraction, and
positive denominators are cleared before ray enumeration. No tolerances or
floating-point rank decisions occur. Checks remain active under python -O.
"""

from fractions import Fraction
from math import gcd, lcm


def check(condition, message):
    """Raise an error on a failed mathematical check (also under python -O)."""
    if not condition:
        raise ArithmeticError(message)


def dot(a, b):
    """Evaluate a linear form; callers supply vectors of equal length."""
    return sum(x * y for x, y in zip(a, b))


def primitive(vector):
    """Divide a nonzero integer vector by its positive gcd, preserving sign."""
    vector = tuple(vector)
    common = gcd(*vector)
    if common == 0:
        raise ValueError("The zero vector has no primitive ray representative.")
    return tuple(value // common for value in vector)


def basis_indices(matrix, target=None):
    """Return indices of independent rows, stopping at the requested rank.

    Integer cross-multiplication cancels pivots without numerical division.
    Removing a common factor after each cancellation keeps integers small.
    Empty input has rank zero. By default, seek the full column rank.
    """
    if not matrix:
        return []
    width = len(matrix[0])
    if any(len(row) != width for row in matrix):
        raise ValueError("Matrix rows must have equal length.")
    target = width if target is None else target
    if target <= 0:
        return []
    pivots, basis, indices = [], [], []
    for index, row in enumerate(matrix):
        vector = list(row)
        for pivot, old in zip(pivots, basis):
            if vector[pivot]:
                coefficient, scale = vector[pivot], old[pivot]
                vector = [scale * x - coefficient * y for x, y in zip(vector, old)]
                common = gcd(*vector)
                if common > 1:
                    vector = [x // common for x in vector]
        pivot = next((i for i, x in enumerate(vector) if x), None)
        if pivot is not None:
            if vector[pivot] < 0:
                vector = [-x for x in vector]
            pivots.append(pivot)
            basis.append(vector)
            indices.append(index)
            if len(indices) == target:
                break
    return indices


def inverse(matrix):
    """Invert a nonsingular square matrix by rational Gauss-Jordan elimination."""
    n = len(matrix)
    if not n or any(len(row) != n for row in matrix):
        raise ValueError("A nonempty square matrix is required.")
    augmented = [
        [Fraction(x) for x in row] + [Fraction(i == j) for j in range(n)]
        for i, row in enumerate(matrix)
    ]
    for column in range(n):
        pivot = next((i for i in range(column, n) if augmented[i][column]), None)
        if pivot is None:
            raise ValueError("The matrix is singular.")
        augmented[column], augmented[pivot] = augmented[pivot], augmented[column]
        scale = augmented[column][column]
        augmented[column] = [x / scale for x in augmented[column]]
        for i in range(n):
            if i != column and augmented[i][column]:
                scale = augmented[i][column]
                augmented[i] = [x - scale * y for x, y in zip(augmented[i], augmented[column])]
    return [row[n:] for row in augmented]


def enumerate_rays(matrix, verbose=False):
    """Enumerate primitive extreme rays of {a : matrix * a >= 0}.

    This routine is intended for a full-dimensional pointed cone whose input
    rows have full column rank. Both cones used in the manuscript meet these
    assumptions. Return (sorted rays, largest intermediate ray count).
    """
    if not matrix or not matrix[0]:
        raise ValueError("A nonempty integer constraint matrix is required.")
    width = len(matrix[0])
    if any(len(row) != width or any(not isinstance(x, int) for x in row) for row in matrix):
        raise ValueError("Use equal-length rows of integers.")
    initial = basis_indices(matrix)
    if len(initial) != width:
        raise ValueError("The constraint matrix must have full column rank.")
    chosen = set(initial)
    remaining = [i for i in range(len(matrix)) if i not in chosen]
    processed = [matrix[i] for i in initial]

    # A square independent subsystem defines a simplicial cone. Its rays are
    # columns of the inverse: H0 * ray_j = e_j. Clear positive denominators.
    inverted = inverse(processed)
    rays = []
    for j in range(width):
        column = [row[j] for row in inverted]
        denominator = lcm(*(x.denominator for x in column))
        rays.append(primitive([int(x * denominator) for x in column]))
    masks = [sum(1 << i for i, row in enumerate(processed) if dot(row, ray) == 0) for ray in rays]
    peak = len(rays)

    for index in remaining:
        row = matrix[index]
        values = [dot(row, ray) for ray in rays]
        positive = [i for i, value in enumerate(values) if value > 0]
        negative = [i for i, value in enumerate(values) if value < 0]
        zero = [i for i, value in enumerate(values) if value == 0]
        bit = 1 << len(processed)
        new = [(rays[i], masks[i] | bit) for i in zero]
        new += [(rays[i], masks[i]) for i in positive]

        for p in positive:
            for n in negative:
                # Adjacent rays span a two-dimensional face. Their common
                # active constraints must define a face with no third ray.
                common = masks[p] & masks[n]
                if common.bit_count() < width - 2:
                    continue
                if any(j != p and j != n and mask & common == common for j, mask in enumerate(masks)):
                    continue
                # This positive combination lies exactly on the new boundary.
                ray = primitive([values[p] * x - values[n] * y for x, y in zip(rays[n], rays[p])])
                check(dot(row, ray) == 0, "A new boundary ray failed exact cancellation.")
                new.append((ray, common | bit))

        # Primitive normalization makes positively proportional rays identical.
        unique = dict(new)
        rays, masks = list(unique), list(unique.values())
        processed.append(row)
        peak = max(peak, len(rays))
        if verbose:
            print(f"constraint {len(processed)}: {len(rays)} rays", flush=True)

    # Validity and rank check each ray separately. Completeness follows from
    # inserting EVERY input constraint above, not merely from these final tests.
    for ray in rays:
        check(all(dot(row, ray) >= 0 for row in matrix), "Invalid final ray.")
        active = [row for row in matrix if dot(row, ray) == 0]
        check(len(basis_indices(active, width - 1)) == width - 1, "A final ray is not extreme.")
    return sorted(rays), peak


def integer_kernel_columns(matrix):
    """Return an integer basis of the rational nullspace, stored as columns.

    This is a basis over Q, not a claim about generating the integer kernel
    as a lattice. A rational basis is exactly what the cone reduction needs.
    """
    reduced = [[Fraction(x) for x in row] for row in matrix]
    if not reduced or not reduced[0] or any(len(row) != len(reduced[0]) for row in reduced):
        raise ValueError("A nonempty rectangular matrix is required.")
    height, width = len(reduced), len(reduced[0])
    pivots = []
    for column in range(width):
        pivot = next((i for i in range(len(pivots), height) if reduced[i][column]), None)
        if pivot is None:
            continue
        position = len(pivots)
        reduced[position], reduced[pivot] = reduced[pivot], reduced[position]
        scale = reduced[position][column]
        reduced[position] = [x / scale for x in reduced[position]]
        for i in range(height):
            if i != position and reduced[i][column]:
                scale = reduced[i][column]
                reduced[i] = [x - scale * y for x, y in zip(reduced[i], reduced[position])]
        pivots.append(column)
        if len(pivots) == height:
            break
    basis = []
    for free in range(width):
        if free in pivots:
            continue
        vector = [Fraction(0)] * width
        vector[free] = Fraction(1)
        for i, pivot in enumerate(pivots):
            vector[pivot] = -reduced[i][free]
        denominator = lcm(*(x.denominator for x in vector))
        basis.append(primitive([int(x * denominator) for x in vector]))
    check(len(basis_indices(basis)) == width - len(pivots), "Nullspace basis has the wrong rank.")
    check(all(dot(row, col) == 0 for row in matrix for col in basis), "Nullspace cancellation failed.")
    return basis
