"""Evaluate the complete interpolation criterion on exact numerical data."""

from fractions import Fraction
from itertools import permutations


def rational(value):
    """Accept integers, Fractions, or rational/decimal strings; reject floats.

    Fraction('0.2') is exactly 1/5. Fraction(0.2) instead represents a binary
    approximation, which is usually not the intended input for this code.
    """
    if not isinstance(value, (int, str, Fraction)) or isinstance(value, bool):
        raise TypeError("Use integers, Fraction objects, or strings such as '0.2'.")
    return Fraction(value)


def criterion_slacks(coordinates, values):
    """Return all exact slacks, grouped by the six theorem families.

    coordinates[i][p] is the i-th coordinate of prescribed point p. Thus
    input is a d-by-3 list of coordinate triples, NOT a 3-by-d point list.
    A dataset satisfies the criterion exactly when every returned slack
    is nonnegative. All outer-minimum constituents are retained separately.
    """
    coords = [tuple(rational(x) for x in row) for row in coordinates]
    q = tuple(rational(x) for x in values)
    if len(coords) < 2 or len(q) != 3 or any(len(row) != 3 for row in coords):
        raise ValueError("Supply d >= 2 coordinate triples and three prescribed values.")
    if any(x < 0 or x > 1 for row in coords for x in row):
        raise ValueError("Coordinate values must be in [0,1].")
    d = len(coords)
    result = {
        "nonnegative": list(q),
        "lower_frechet": [q[p] + d - 1 - sum(row[p] for row in coords) for p in range(3)],
        "upper_frechet": [row[p] - q[p] for p in range(3) for row in coords],
        "pairwise": [], "upper_three_point": [],
        "lower_three_point": [sum(q) + 2 * d - 2 - sum(min(row) + max(row) for row in coords)],
    }
    for a, b in permutations(range(3), 2):
        result["pairwise"].append(q[b] - q[a] + sum(max(0, row[a] - row[b]) for row in coords))
    for c in range(3):
        a, b = [p for p in range(3) if p != c]
        leak = sum(max(0, min(row[a], row[b]) - row[c]) for row in coords)
        result["upper_three_point"].extend(max(row[a], row[b]) + leak + q[c] - q[a] - q[b] for row in coords)
    return result


def satisfies_criterion(coordinates, values):
    """Return True iff every exact inequality in Theorem 3.1 is satisfied."""
    return all(value >= 0 for family in criterion_slacks(coordinates, values).values() for value in family)
