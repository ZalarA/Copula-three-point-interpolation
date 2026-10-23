#!/usr/bin/env python3
"""Recompute the data-polytope facets by exact double description."""

import argparse
from pathlib import Path

from copula_verification.io import RESULTS
from copula_verification.verification import verify_facets


def main():
    """Select dimensions; use all bivariate and only distinct-order higher cases."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dimensions", type=int, nargs="+", choices=range(2, 7), default=[2, 3, 4, 5, 6])
    parser.add_argument("--output", type=Path, default=RESULTS)
    args = parser.parse_args()
    verify_facets(args.dimensions, output=args.output)


if __name__ == "__main__":
    main()
