#!/usr/bin/env python3
"""Recompute the projection multiplier rays and verify all 3,216 identities."""

import argparse
from pathlib import Path

from copula_verification.io import RESULTS
from copula_verification.verification import verify_projection


def main():
    """Run all six orders of the selected remaining coordinate s."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=RESULTS)
    args = parser.parse_args()
    verify_projection(output=args.output)


if __name__ == "__main__":
    main()
