#!/usr/bin/env python3
"""Reproduce all computational parts of the revised manuscript in one command."""

import argparse
import platform
import sys
from pathlib import Path
from time import perf_counter

from copula_verification.examples import verify_examples
from copula_verification.io import RESULTS, save_json
from copula_verification.tables import write_tables
from copula_verification.verification import verify_facets, verify_projection


def main():
    """Run fresh exact calculations, examples, and table generation."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=RESULTS, help="Output folder (default: results beside this script).")
    parser.add_argument("--quick", action="store_true", help="Check saved facets without recomputing them; this does not independently establish completeness.")
    args = parser.parse_args()
    started = perf_counter()
    save_json(args.output / "run_summary.json", {"complete": False})
    facets = verify_facets(output=args.output, recompute=not args.quick)
    projection = verify_projection(output=args.output)
    verify_examples()
    tables = write_tables(facets, args.output / "tables")
    summary = {
        "complete": True, "fresh_facet_double_description": not args.quick,
        "python": sys.version, "platform": platform.platform(),
        "bivariate_types": 5, "retained_manuscript_types": sum(row["types"] for row in tables),
        "retained_manuscript_facets": sum(row["facets"] for row in tables),
        "displayed_additional_inequalities": sum(row["additional"] for row in tables),
        "verified_projection_identities": projection["total_verified_identities"],
        "elapsed_seconds": round(perf_counter() - started, 6),
    }
    save_json(args.output / "run_summary.json", summary)
    print(f"PASS: all computations completed; results in {args.output.resolve()}", flush=True)


if __name__ == "__main__":
    main()
