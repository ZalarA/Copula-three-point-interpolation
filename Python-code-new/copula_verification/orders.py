"""Coordinate-order configurations and the action of S_d x S_3.

Coordinate permutations reorder whole rows. A point permutation relabels
every row by the SAME permutation; entries within a row are never sorted.
"""

from collections import Counter
from itertools import combinations, combinations_with_replacement, permutations
from math import factorial

PERMS = tuple(permutations(range(3)))


def validate_orders(rows):
    """Return immutable rows, requiring each row to permute (0, 1, 2)."""
    rows = tuple(tuple(row) for row in rows)
    if not rows or any(row not in PERMS for row in rows):
        raise ValueError("Use a nonempty list of permutations of (0, 1, 2).")
    return rows


def canonical(rows):
    """Return the lexicographically least representative of an orbit.

    For each p in S_3, replace each label v by p[v], then sort the coordinate
    rows as whole objects. Taking the minimum removes the remaining label
    choice. The worked example is in examples/canonical_example.py.
    """
    rows = validate_orders(rows)
    return min(
        tuple(sorted(tuple(p[v] for v in row) for row in rows))
        for p in PERMS
    )


def order_strings(rows):
    """Convert Python rows such as (0, 2, 1) to manuscript strings '132'."""
    return ["".join(str(label + 1) for label in row) for row in rows]


def ranks_from_orders(rows):
    """Return R[i][p], the one-based position of point p in coordinate i."""
    rows = validate_orders(rows)
    return tuple(tuple(row.index(p) + 1 for p in range(3)) for row in rows)


def orbit_size(rows):
    """Count labelled coordinate-order lists in the orbit, including repeats."""
    rows = validate_orders(rows)
    # Several common relabelings can produce the same multiset of rows.
    images = {
        tuple(sorted(tuple(p[v] for v in row) for row in rows))
        for p in PERMS
    }
    size = 0
    for image in images:
        divisor = 1
        for multiplicity in Counter(image).values():
            divisor *= factorial(multiplicity)
        size += factorial(len(rows)) // divisor
    return size


def order_orbits(d, distinct=True):
    """Return {canonical representative: orbit size} in sorted order.

    distinct=True is the revised manuscript convention: a coordinate order
    can occur only once. For d > 6 the result is empty. distinct=False also
    includes repeated orders, useful for comparisons with earlier versions.
    Multisets/subsets suffice because coordinate permutations are symmetries.
    """
    if not isinstance(d, int) or isinstance(d, bool) or d < 1:
        raise ValueError("The dimension must be a positive integer.")
    source = combinations(PERMS, d) if distinct else combinations_with_replacement(PERMS, d)
    reps = sorted({canonical(rows) for rows in source})
    result = {rep: orbit_size(rep) for rep in reps}
    expected = (factorial(6) // factorial(6 - d) if d <= 6 else 0) if distinct else 6**d
    if sum(result.values()) != expected:
        raise ArithmeticError("The symmetry orbits do not cover the order lists.")
    return result
