#!/usr/bin/env python3
"""Generate equivalence-class representatives and orbit sizes in dimension d."""

import argparse
from pathlib import Path

from copula_verification.io import save_json
from copula_verification.orders import order_orbits, order_strings, ranks_from_orders


def main():
    """Print class counts, optionally saving all representatives as JSON."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dimension", "-d", type=int, required=True)
    parser.add_argument("--include-repeated", action="store_true", help="Include repeated order strings as in the older tables.")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    try:
        orbits = order_orbits(args.dimension, distinct=not args.include_repeated)
    except ValueError as error:
        parser.error(str(error))
    records = []
    for index, (orders, size) in enumerate(orbits.items(), 1):
        record = {"case": index, "orders": orders, "order_strings": order_strings(orders), "position_matrix": ranks_from_orders(orders), "orbit_size": size}
        records.append(record)
        print(f"{index}: ({','.join(record['order_strings'])}), orbit size {size}")
    result = {"dimension": args.dimension, "distinct_coordinate_orders": not args.include_repeated, "types": len(records), "order_lists": sum(orbits.values()), "cases": records}
    print(f"Total: {result['types']} classes, {result['order_lists']} labelled order lists.")
    if args.output is not None:
        save_json(args.output, result)


if __name__ == "__main__":
    main()
