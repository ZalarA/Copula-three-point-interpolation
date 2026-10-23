#!/usr/bin/env python3
"""Check three prescribed values using the complete theorem criterion.

From the repository root: python -m examples.criterion_example
Decimal strings preserve exact rational values.
"""

from copula_verification.criterion import criterion_slacks, satisfies_criterion


if __name__ == "__main__":
    coordinates = [
        [".2", ".5", ".8"], [".3", ".6", ".9"],
        [".4", ".7", ".85"], [".9", ".6", ".4"],
    ]
    values = [".0216", ".126", ".2448"]
    print("Criterion satisfied:", satisfies_criterion(coordinates, values))
    for family, slacks in criterion_slacks(coordinates, values).items():
        print(family, "minimum slack =", min(slacks))
