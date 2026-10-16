#!/usr/bin/env python3
"""Worked example: relabel entries, sort whole rows, then choose the minimum.

From the repository root, run: python -m examples.canonical_example
All printed strings use manuscript labels 1,2,3.
"""

from copula_verification.examples import canonical_worked_example


if __name__ == "__main__":
    for step, value in canonical_worked_example().items():
        print(f"{step}: {value}")
