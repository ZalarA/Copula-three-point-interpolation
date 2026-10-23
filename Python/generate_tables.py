#!/usr/bin/env python3
"""Generate Section 5 and Appendix A tables from a completed facet run."""

import argparse
from pathlib import Path

from copula_verification.io import RESULTS, load_json
from copula_verification.tables import write_tables


def main():
    """Read all four retained dimensions and write validated CSV/JSON/LaTeX tables."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=RESULTS / "facets.json")
    parser.add_argument("--output", type=Path, default=RESULTS / "tables")
    args = parser.parse_args()
    write_tables(load_json(args.input), args.output)


if __name__ == "__main__":
    main()
