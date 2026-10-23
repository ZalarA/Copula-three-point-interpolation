"""Regenerate the shortened count tables and every additional facet inequality.

The compact minima are expanded back to integer normals and compared with
the full additional facet set before any table is written.
"""

import csv
from pathlib import Path

from .exact import check, primitive
from .io import save_json
from .polytope import DataPolytope


def additional_spec(record):
    """Group additional upper facets by their omitted point label."""
    model = DataPolytope(record["orders"])
    facets = set(map(tuple, record["normals"]))
    baseline, upper, lower = model.candidate_normals()
    check(facets <= baseline | upper | lower, "Unclassified facet in a table.")
    extra = facets - baseline
    groups = []
    for c in range(3):
        a, b = [p for p in range(3) if p != c]
        bounds = [[i + 1, max(model.ranks[i][a], model.ranks[i][b])] for i in range(model.d) if model.upper_normal(c, i) in extra]
        if bounds:
            groups.append({
                "a": a + 1, "b": b + 1, "c": c + 1, "bounds": bounds,
                "gaps": [i + 1 for i, row in enumerate(model.ranks) if row[c] == 1],
            })
    has_lower = bool(extra & lower)
    check(expand_printed(model.d, groups, has_lower) == extra, "A table omits or introduces an additional facet.")
    return groups, has_lower


def expand_printed(d, groups, has_lower):
    """Convert displayed t_ij and Delta_i terms directly back to normals."""
    normals = set()
    for group in groups:
        a, b, c = [group[key] - 1 for key in ("a", "b", "c")]
        for i, j in group["bounds"]:
            row = [0] * (3 * d + 4)
            row[3 * d + c], row[3 * d + a], row[3 * d + b] = 1, -1, -1
            for k in range(j):
                row[3 * (i - 1) + k] += 1
            for coordinate in group["gaps"]:
                row[3 * (coordinate - 1) + 1] += 1
            normals.add(primitive(row))
    if has_lower:
        normals.add(tuple([-2, -1, -1] * d + [1, 1, 1, 2 * d - 2]))
    return normals


def latex_extra(groups, has_lower):
    """Print one compact inequality per upper family, followed by S >= L."""
    lines = []
    for group in groups:
        bounds = [rf"t_{{{i}{j}}}" for i, j in group["bounds"]]
        right = bounds[0] if len(bounds) == 1 else r"\min\{" + ",".join(bounds) + r"\}"
        right += "".join(rf"+\Delta_{{{i}}}" for i in group["gaps"])
        lines.append(rf"\(q_{group['a']}+q_{group['b']}-q_{group['c']}\leq {right}\)")
    if has_lower:
        lines.append(r"\(S\geq L\)")
    return r"\newline ".join(lines) if lines else "None."


def dimension_tables(dimension):
    """Return count and extra-facet LaTeX tables for one retained dimension."""
    d, cases = dimension["dimension"], dimension["cases"]
    text = [
        r"{\small", r"\begin{longtable}{rlrrrr}",
        rf"\caption{{Dimension {d}: distinct coordinate orders and exact facet counts.}}\\",
        r"\toprule Case & Coordinate orders & Orbit & Facets & Baseline & Additional\\",
        r"\midrule",
    ]
    for record in cases:
        orders = ",".join(record["order_strings"])
        text.append(f"{record['case']} & $({orders})$ & {record['orbit_size']} & {record['facets']} & {record['baseline']} & {record['upper'] + record['lower']}" + r"\\")
    if len(cases) > 1:
        totals = [sum(record[field] for record in cases) for field in ("orbit_size", "facets", "baseline")]
        totals.append(sum(record["upper"] + record["lower"] for record in cases))
        text += [r"\midrule", " & Total & " + " & ".join(map(str, totals)) + r"\\"]
    text += [r"\bottomrule\end{longtable}", "}", r"{\small", r"\begin{longtable}{r>{\raggedright\arraybackslash}p{12.5cm}}", rf"\caption{{Dimension {d}: additional facet inequalities.}}\\", r"\toprule Case & Additional inequalities\\", r"\midrule"]
    for record in cases:
        groups, lower = additional_spec(record)
        text.append(f"{record['case']} & " + latex_extra(groups, lower) + r"\\[3pt]")
    text += [r"\bottomrule\end{longtable}", "}", ""]
    return "\n".join(text)


def write_tables(facets, output):
    """Write CSV/JSON tables and separate Section 5 and Appendix A LaTeX files."""
    check(facets.get("complete") is True, "Refusing to use an incomplete facet run.")
    dimensions = [entry for entry in facets["dimensions"] if entry["dimension"] >= 3]
    check([entry["dimension"] for entry in dimensions] == [3, 4, 5, 6], "All dimensions 3-6 are needed for the manuscript tables.")
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    summary, counts, extra = [], [], []
    for dim in dimensions:
        d, cases = dim["dimension"], dim["cases"]
        check(len(cases) == {3: 4, 4: 4, 5: 1, 6: 1}[d], "A shortened table has the wrong case count.")
        summary.append({
            "dimension": d, "order_lists": dim["order_lists"], "types": len(cases),
            "facets": sum(row["facets"] for row in cases),
            "baseline": sum(row["baseline"] for row in cases),
            "additional": sum(row["upper"] + row["lower"] for row in cases),
        })
        for row in cases:
            check(len(set(map(tuple, row["orders"]))) == d, "A table contains a repeated coordinate order.")
            counts.append({"dimension": d, "case": row["case"], "original_case": row["original_case"], "orders": ",".join(row["order_strings"]), "orbit_size": row["orbit_size"], "facets": row["facets"], "baseline": row["baseline"], "additional": row["upper"] + row["lower"]})
            groups, lower = additional_spec(row)
            extra.append({"dimension": d, "case": row["case"], "upper_groups": groups, "has_lower_sum_bound": lower})
    for name, records in (("summary.csv", summary), ("case_counts.csv", counts)):
        with (output / name).open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(records[0]))
            writer.writeheader()
            writer.writerows(records)
    save_json(output / "additional_facets.json", extra)
    preface = "% Generated by the exact Python verifier. Requires booktabs, longtable, array.\n% Delta_i=t_i2-t_i1; S=q_1+q_2+q_3; L=sum_i(t_i1+t_i3)-(2d-2).\n"
    (output / "dimension_3_tables.tex").write_text(preface + dimension_tables(dimensions[0]), encoding="utf-8")
    overview = [r"\begin{tabular}{rrrrrr}", r"\toprule $d$ & Order lists & Types & Facets & Baseline & Additional\\", r"\midrule"]
    overview += [" & ".join(str(value) for value in row.values()) + r"\\" for row in summary]
    overview += [r"\bottomrule\end{tabular}", ""]
    appendix = "\n".join(overview) + "\n".join(rf"\subsection{{Dimension {dim['dimension']}}}" + "\n" + dimension_tables(dim) for dim in dimensions[1:])
    (output / "appendix_tables.tex").write_text(preface + appendix, encoding="utf-8")
    print("PASS: shortened tables; all 76 additional constituents reproduced exactly.", flush=True)
    return summary
