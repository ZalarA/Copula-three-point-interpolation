"""Reconstruct the mathematical objects, then compare exact certificates.

Facet normals are independently enumerated before comparison. Projection
multiplier rays are also independently enumerated by double description.
The supplied nonnegative rational Farkas weights are checked coefficient
by coefficient; this program does not search for new Farkas weights.
"""

from fractions import Fraction
from pathlib import Path
from time import perf_counter

from .exact import basis_indices, check, dot, enumerate_rays, primitive
from .io import DATA, load_json, save_json
from .orders import PERMS, order_orbits, order_strings
from .polytope import DataPolytope
from . import projection


def verify_farkas_identity(candidates, entry):
    """Verify one exact nonnegative rational combination, including constants.

    Each weight is stored as [zero-based hypothesis index, numerator,
    denominator]. The index refers to the lexicographically sorted list of
    the 67 hypothesis coefficient rows, NOT to the manuscript family number.
    """
    check(bool(candidates), "No hypothesis rows supplied.")
    width = len(candidates[0])
    check(len(entry["normal"]) == width, "The projected normal has the wrong length.")
    combination = [Fraction(0)] * width
    for index, numerator, denominator in entry["combination"]:
        check(type(index) is int and 0 <= index < len(candidates), "Invalid hypothesis index.")
        check(type(numerator) is int and numerator >= 0, "A Farkas numerator is not nonnegative.")
        check(type(denominator) is int and denominator > 0, "A Farkas denominator is not positive.")
        weight = Fraction(numerator, denominator)
        combination = [a + weight * b for a, b in zip(combination, candidates[index])]
    check(combination == entry["normal"], "A rational certificate identity failed.")


def verify_facets(dimensions=(2, 3, 4, 5, 6), output=None, recompute=True):
    """Check all bivariate types and the retained higher-dimensional types.

    recompute=True establishes completeness by fresh double description.
    False checks saved normals for validity, extremality, symmetry, and
    agreement with the theorem; it does NOT independently prove completeness.
    """
    reference = load_json(DATA / "facets_reference.json")
    references = {item["dimension"]: item for item in reference["dimensions"]}
    dimensions = tuple(dimensions)
    if not dimensions or len(set(dimensions)) != len(dimensions) or any(d not in references for d in dimensions):
        raise ValueError("Choose distinct dimensions from 2,3,4,5,6.")
    started = perf_counter()
    results = []
    for d in dimensions:
        # Dimension two includes all five types: this also checks the base
        # of the reduction. Dimensions 3-6 use only pairwise distinct orders.
        orbits = list(order_orbits(d, distinct=(d >= 3)).items())
        saved = references[d]["cases"]
        check(len(orbits) == len(saved), f"Dimension {d}: wrong number of symmetry types.")
        records = []
        for index, ((orders, size), expected) in enumerate(zip(orbits, saved), 1):
            check([list(row) for row in orders] == expected["orders"], "A representative changed.")
            check(size == expected["orbit_size"], "An orbit size changed.")
            model = DataPolytope(orders)
            vertices = model.vertices(homogeneous=True)
            check(len(vertices) == len(set(vertices)) == 4**d, "Missing or duplicate data vertices.")
            check(len(basis_indices(vertices)) == model.D, "The vertex matrix lacks full rank.")
            if recompute:
                normals, peak = enumerate_rays(vertices)
            else:
                normals = list(map(tuple, expected["normals"]))
                peak = None
                check(normals == sorted(set(normals)), "Saved normals are not sorted and distinct.")
                for normal in normals:
                    check(len(normal) == model.D and primitive(normal) == normal, "Malformed primitive normal.")
                    check(all(dot(row, normal) >= 0 for row in vertices), "A saved normal is invalid.")
                    active = [row for row in vertices if dot(row, normal) == 0]
                    check(len(basis_indices(active, model.D - 1)) == model.D - 1, "A saved normal is not a facet.")
            # Only now compare the full list against the supplied reference.
            check([list(row) for row in normals] == expected["normals"], "The complete facet list changed.")
            baseline, upper, lower = model.candidate_normals()
            candidates = baseline | upper | lower
            check(all(dot(row, normal) >= 0 for row in vertices for normal in candidates), "A theorem inequality is invalid.")
            facets = set(normals)
            check(facets <= candidates, "The theorem omits a facet.")
            if d == 2:
                check(facets <= baseline, "The bivariate baseline omits a facet.")
            extra = facets - baseline
            counts = {"facets": len(facets), "baseline": len(facets & baseline), "upper": len(extra & upper), "lower": len(extra & lower)}
            check(all(counts[key] == expected[key] for key in counts), "Facet-family counts changed.")
            records.append({
                "case": index, "original_case": expected["original_case"],
                "orders": [list(row) for row in orders], "order_strings": order_strings(orders),
                "orbit_size": size, **counts, "peak_intermediate_rays": peak,
                "normals": [list(row) for row in normals],
            })
            mode = "fresh DD" if recompute else "saved-normal checks"
            print(f"PASS d={d}, case {index}/{len(orbits)}: {len(facets)} facets ({mode}).", flush=True)
        results.append({
            "dimension": d, "distinct_coordinate_orders": d >= 3,
            "order_lists": sum(size for _, size in orbits),
            "coefficient_names": model.coefficient_names(), "cases": records,
        })
    result = {
        "format_version": 1, "complete": True, "fresh_double_description": recompute,
        "normal_convention": "normal dot (delta_11,...,delta_d3,q_1,q_2,q_3,1) >= 0",
        "dimensions": results, "elapsed_seconds": round(perf_counter() - started, 6),
    }
    if output is not None:
        save_json(Path(output) / "facets.json", result)
    return result


def verify_projection(output=None):
    """Recompute all multiplier rays and verify all 6*536 Farkas identities."""
    saved = load_json(DATA / "projection_certificates.json")["cases"]
    check(len(saved) == len(PERMS), "The projection certificate needs all six orders.")
    records = []
    started = perf_counter()
    for order, expected in zip(PERMS, saved):
        check(list(order) == expected["order"], "Projection case order changed.")
        rows, hypotheses = projection.build(order)
        candidates = sorted(hypotheses)
        check(len(rows) == 80 and len(candidates) == 67, "Unexpected simultaneous-system size.")
        types = sorted({row[projection.D:] for row in rows} - {(0, 0, 0)})
        check(len(types) == 14, "Unexpected coefficient-type count.")
        rays, kernel, interior, peak = projection.double_description_circuits(types)
        projected = projection.projected_from_rays(rows, types, rays)
        check(len(rays) == expected["circuits"] == 47, "Unexpected multiplier-ray count.")
        check(len(projected) == len(expected["certificates"]) == 536, "Unexpected projection count.")
        check([list(row) for row in candidates] == expected["candidates"], "Hypothesis coefficient order changed.")
        check([list(row) for row in sorted(projected)] == [entry["normal"] for entry in expected["certificates"]], "The complete projected set changed.")
        for entry in expected["certificates"]:
            verify_farkas_identity(candidates, entry)
        records.append({
            "order": list(order), "order_string": order_strings([order])[0],
            "input_rows": len(rows), "hypothesis_rows": len(candidates),
            "coefficient_types": types, "kernel_basis_columns": kernel,
            "strictly_positive_kernel_point": interior, "multiplier_rays": rays,
            "peak_intermediate_rays": peak, "projected_normals": sorted(projected),
            "verified_rational_identities": len(projected),
        })
        print(f"PASS s order {order_strings([order])[0]}: 47 DD rays and 536 exact identities.", flush=True)
    result = {
        "format_version": 1, "complete": True,
        "algorithm": "exact double description in rational nullspace coordinates",
        "cases": records, "total_verified_identities": sum(row["verified_rational_identities"] for row in records),
        "elapsed_seconds": round(perf_counter() - started, 6),
    }
    if output is not None:
        save_json(Path(output) / "projection.json", result)
    return result
