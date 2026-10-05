#!/usr/bin/env python3
"""Verify and reproduce the appendix tables for dimensions 3 through 6.
Default: check orbit sizes, counts and displayed coefficients against the
complete stored facet lists. With --recompute 4 5 (or other dimensions),
enumerate complete facet lists using exact double description.
Only the Python standard library is required; run without -O.
"""
# Purpose: connect Appendix A's printed tables to the stored facet certificates.
# Inputs beside this file: appendix_certificate.json and appendix_tables.tex.
# If present, ../multivariate_copulas_three_points_v16.tex is checked as well.
# Default output: verification messages only; no files are rewritten.
#
# Commands (Python 3.10+, standard library; keep assertions enabled):
#   python3 verify_appendix_tables.py
#     Check symmetry representatives, counts, displayed normals, and LaTeX text.
#   python3 verify_appendix_tables.py --recompute 4 5
#     Also independently reconstruct all facets in the requested dimensions.
#   python3 verify_appendix_tables.py --write-tex
#     Regenerate appendix_tables.tex after checking the certificate data.
# Full dimension-six reconstruction can take several minutes. The default check
# uses stored facet lists; only --recompute independently establishes those lists.
#
# Coefficient arithmetic is delegated to verify_base. configure() keeps all its
# dimension-dependent globals consistent. Every normal represents a nonnegative
# affine slack in band widths, the three prescribed values, and the constant 1.
from pathlib import Path
from itertools import product
import argparse
import json
import verify_base as v

# Resolve companion files relative to the script, independent of the working directory.
HERE = Path(__file__).resolve().parent
# Expected (number of symmetry types, sum of facet counts) in each dimension.
# Facet totals sum over representatives, not over every labeled configuration.
EXPECTED = {3: (10, 283), 4: (24, 913),
            5: (42, 2004), 6: (83, 4781)}


# Set up the shared exact-geometry helpers for dimension n, including all 4**n cells.
def configure(n):
    v.N = n
    v.D = 3 * n + 4
    v.ONE = v.unit(v.D - 1)
    v.CELLS = tuple(product(range(1, 5), repeat=n))


# Encode one constituent of q_a+q_b-q_c <= U_(a,b),c.
# c is the omitted point label and outer selects the coordinate in the outer minimum.
# Since a,b,c are distinct, only columns with c in rank 1 contribute leakage;
# their contribution is the middle gap t_i2 - t_i1 (possibly zero at ties).
# Point labels and the outer coordinate index are zero-based; ranks are 1,2,3.
def upper_normal(ranks, c, outer):
    a, b = [p for p in range(3) if p != c]
    leak = v.add(*(
        v.add(v.threshold(i, min(row[a], row[b])),
              v.mul(-1, v.threshold(i, row[c])))
        for i, row in enumerate(ranks) if row[c] == 1
    ))
    return v.primitive(v.add(
        v.q(c), v.mul(-1, v.q(a)), v.mul(-1, v.q(b)),
        v.threshold(outer, max(ranks[outer][a], ranks[outer][b])), leak))


# Read a case's full facet list and recover the compact extra-facet table entries.
# The result consists of grouped upper bounds, a lower-bound flag, and facet counts.
def additional_spec(record):
    """Identify the linear facets represented by each displayed minimum."""
    orders = tuple(map(tuple, record['orders']))
    ranks = v.ranks(orders)
    facets = set(map(tuple, record['normals']))
    baseline, upper, lower = v.candidate_normals(orders)
    assert facets <= baseline | upper | lower
    # Keep only genuine facets outside the baseline, not every proposed theorem row.
    extra = facets - baseline
    printed, groups = set(), []
    # Group upper facets by the omitted label c so their right sides can be
    # displayed as one minimum plus the common leakage term.
    for c in range(3):
        a, b = [p for p in range(3) if p != c]
        bounds = []
        for i in range(v.N):
            normal = upper_normal(ranks, c, i)
            if normal in extra:
                # Convert to one-based coordinate/rank notation for the printed table.
                bounds.append([i + 1, max(ranks[i][a], ranks[i][b])])
                printed.add(normal)
        if bounds:
            groups.append({
                'a': a + 1, 'b': b + 1, 'c': c + 1,
                'bounds': bounds,
                'gaps': [i + 1 for i, row in enumerate(ranks) if row[c] == 1],
            })
    has_lower = bool(extra & lower)
    if has_lower:
        assert len(lower) == 1
        printed |= lower
    # Every additional facet must appear, and no displayed constituent may be spurious.
    assert printed == extra, ('Missing or spurious additional facet', record['case'])
    return groups, has_lower, {
        'facets': len(facets), 'baseline': len(facets & baseline),
        'upper': len(extra & upper), 'lower': len(extra & lower),
    }


# Reverse the compact display encoding using widths directly. Comparing this
# result with the facet set catches incorrect printed coefficients or omitted minima.
def expand_printed(groups, has_lower):
    """Recover normals directly from the printed threshold/gap entries."""
    normals = set()
    for group in groups:
        a, b, c = [group[k] - 1 for k in ('a', 'b', 'c')]
        # A minimum with several outer bounds means one linear inequality per bound.
        for i, j in group['bounds']:
            row = [0] * v.D
            row[3 * v.N + c] += 1
            row[3 * v.N + a] -= 1
            row[3 * v.N + b] -= 1
            # Expand t_ij into its first j band widths. Every listed gap Delta_i contributes
            # the second band width alone.
            for k in range(j):
                row[3 * (i - 1) + k] += 1
            for coordinate in group['gaps']:
                row[3 * (coordinate - 1) + 1] += 1
            normals.add(v.primitive(row))
    if has_lower:
        row = [0] * v.D
        for p in range(3):
            row[3 * v.N + p] = 1
        for i in range(v.N):
            # Because t_i1+t_i3 = 2*delta_i1+delta_i2+delta_i3, its negative has these
            # three coefficients in the lower sum inequality.
            row[3 * i:3 * i + 3] = [-2, -1, -1]
        row[-1] = 2 * v.N - 2
        normals.add(v.primitive(row))
    return normals


# Format the compact upper and lower inequalities for one table row.
# manuscript_notation() converts the template's short symbols to the paper's notation.
def latex_extra(groups, has_lower):
    lines = []
    for g in groups:
        bounds = [rf't_{{{i}{j}}}' for i, j in g['bounds']]
        rhs = bounds[0] if len(bounds) == 1 else r'\min\{' + ','.join(bounds) + r'\}'
        rhs += ''.join(rf'+d_{{{i}}}' for i in g['gaps'])
        lines.append(rf'\(U_{{{g["a"]}{g["b"]}\mid {g["c"]}}}\leq {rhs}\)')
    if has_lower:
        lines.append(r'\(S\geq B_n\)')
    return r'\newline '.join(lines) if lines else 'None.'


# Create a LaTeX longtable header with repeated headings and continuation footers.
# A longtable may span pages naturally; no forced subsection page break is inserted.
def table_start(caption, label, cols, header, ncols):
    return (
        r'{\small\setlength{\tabcolsep}{4.5pt}' + '\n'
        + rf'\begin{{longtable}}{{{cols}}}' + '\n'
        + rf'\caption{{{caption}}}\label{{{label}}}\\' + '\n'
        + r'\toprule' + '\n' + header + r'\\' + '\n'
        + r'\midrule\endfirsthead' + '\n'
        + rf'\multicolumn{{{ncols}}}{{l}}{{\small Table \ref{{{label}}} (continued).}}\\' + '\n'
        + r'\toprule' + '\n' + header + r'\\' + '\n'
        + r'\midrule\endhead' + '\n'
        + r'\midrule' + '\n'
        + rf'\multicolumn{{{ncols}}}{{r}}{{\small Continued on next page.}}\\' + '\n'
        + r'\endfoot\bottomrule\endlastfoot' + '\n')


# Close the longtable and its local font/spacing group.
def table_end():
    return '\\end{longtable}\n}\n\n'



# Only presentation is changed here: dimension n becomes d, gap d_i becomes
# Delta_i, B_n becomes L, and U_ab|c expands to q_a+q_b-q_c.
# None of these text substitutions changes the integer certificate calculations.
def manuscript_notation(text):
    """Apply the manuscript's notation; leave all certificate arithmetic unchanged."""
    import re
    text=text.replace(r'U_{ab\mid c}=q_a+q_b-q_c,\qquad'+'\n','')
    text=text.replace('B_n','L')
    text=re.sub(r'(?<![A-Za-z\\])n(?![A-Za-z0-9])','d',text)
    text=re.sub(r'(?<![A-Za-z\\])d_(\{[1-6i]\}|[1-6i])',r'\\Delta_\1',text)
    text=re.sub(r'x_i\^([abc])',lambda m:'x_i^{('+m[1]+')}',text)
    text=re.sub(r'U_\{([123])([123])\\mid\s*([123])\}',
                lambda m:f'q_{m[1]}+q_{m[2]}-q_{m[3]}',text)
    text=text.replace(r'An expression $U\leq\min\{f_1,\ldots,f_k\}+g$ represents $k$ separate',
                      r'An expression $q_a+q_b-q_c\leq\min\{f_1,\ldots,f_k\}+g$ represents $k$ separate')
    text=text.replace(r'linear inequalities $U\leq f_j+g$.',
                      r'linear inequalities $q_a+q_b-q_c\leq f_j+g$.')
    return text


# Generate the whole marked Appendix A block deterministically from verified cases.
# The prose template is followed by summary totals and two tables per dimension.
def generate_tables(certificate):
    text = r'''\section{Order configurations and additional facets in dimensions three to six}
\label{app:all-tables}
This appendix lists every symmetry type in dimensions $3\leq n\leq6$.
Two order lists represent the same type when they differ by a permutation
of coordinates and a common relabeling of the three points. We choose the
lexicographically least sorted representative. Case numbers start anew in
each dimension. The trivariate rows repeat Tables~\ref{tab:counts}
and~\ref{tab:extras}, so that all four dimensions can be read together.

In each coordinate write
\[
0=t_{i0}\leq t_{i1}\leq t_{i2}\leq t_{i3}\leq t_{i4}=1,
\qquad d_i=t_{i2}-t_{i1}.
\]
An order string $abc$ means
$x_i^a=t_{i1}$, $x_i^b=t_{i2}$, and $x_i^c=t_{i3}$.
As in the trivariate tables, put
\[
U_{ab\mid c}=q_a+q_b-q_c,\qquad
S=q_1+q_2+q_3,\qquad
B_n=\sum_{i=1}^n(t_{i1}+t_{i3})-(2n-2).
\]
The \emph{baseline} consists of the grid inequalities, the one-point
Fr\'echet--Hoeffding bounds, and the directed pairwise bounds. The count
tables give the number of distinct facets of each variable-data polytope,
not the number of inequalities remaining after a particular grid is fixed.
An orbit size counts labeled coordinate-order lists; its sum is $6^n$.

The companion table lists precisely the facets outside the baseline.
An expression $U\leq\min\{f_1,\ldots,f_k\}+g$ represents $k$ separate
linear inequalities $U\leq f_j+g$. Each listed constituent is a facet.
An entry of \emph{None} means that the baseline already describes the
entire polytope. Thus the baseline and the displayed additional inequalities
form a complete description for the given order configuration.
The lower-bound constants $2n-2$ are $4,6,8,10$ in the four dimensions.

\begin{table}[htbp]
\centering\small
\caption{Totals over all representatives in dimensions three to six.}
\label{tab:all-dimension-totals}
\begin{tabular}{rrrrrrr}
\toprule
$n$ & Order lists & Types & Facets & Baseline & Upper & Lower\\
\midrule
'''
    # First produce the dimension summary by adding counts over symmetry representatives.
    for dim in certificate['dimensions']:
        n = dim['dimension']
        totals = [sum(r[k] for r in dim['cases']) for k in ('facets', 'baseline', 'upper', 'lower')]
        text += f'{n} & {6**n} & {len(dim["cases"])} & ' + ' & '.join(map(str, totals)) + r'\\' + '\n'
    text += r'''\bottomrule
\end{tabular}
\end{table}
The Upper and Lower columns count additional facets of the corresponding
three-point families; their sum is the total outside the baseline.
All totals are sums over one representative per symmetry type.

'''
    text += r'''
\subsection{Verification in dimensions four to six}
\label{app:finite-bases}
The construction and exact facet computation described in
Section~\ref{sec:configurations} extend to each of the
dimensions $d=4,5,6$. By \cref{lem:data-polytope} with $k=3$, the
data polytope is the convex hull of the $4^d$ vectors
\eqref{eq:general-vertices} in $\R^{3d+3}$. The exact calculations
show that every facet is a grid inequality or a linear constituent
of \eqref{eq:FH}, \eqref{eq:pair}, \eqref{eq:triple-upper}, or
\eqref{eq:triple-lower}.

For each dimension, enumerate the coordinate-order multisets up to
a common relabeling of the three points. Their orbit sizes sum to
$6^d$. For every representative, the $4^d$ rows $h_a=(v_a,1)$ have
rank $3d+4$. The double-description procedure therefore starts with
$3d+4$ independent rows and enumerates all extreme rays of the
valid-inequality cone. Each final ray is checked on all $4^d$ input
vectors, its active rows have rank $3d+3$, and its primitive normal
agrees with one of the stated families. Removing the baseline normals
gives the additional facets listed below, with the totals in
\cref{tab:all-dimension-totals}. These checks establish the complete
half-space description of each data polytope. Hence data satisfying
the criterion lie in that polytope, and \cref{lem:grid} supplies a
checkerboard interpolant.

Together with \cite[Theorem~2.3]{Mardani2010} for $d=2$ and the proof
in Section~\ref{sec:configurations} for $d=3$, these calculations
establish the base cases $2\leq d\leq6$ used in
Section~\ref{sec:merging}. The full tables for $d=4,5,6$ appear in
Appendices~\ref{app:tables-n4}, \ref{app:tables-n5}, and
\ref{app:tables-n6}, respectively. The trivariate tables are also
retained for completeness. Appendix~\ref{app:verification} identifies
the certificates and the programs that reconstruct all facet lists,
including their completeness checks.

'''
    # For each dimension, print the orbit/count table and then the additional facets.
    # Reset the shared dimension before converting any coefficient vectors.
    for dim in certificate['dimensions']:
        n = dim['dimension']
        configure(n)
        text += rf'\subsection{{Dimension {n}}}\label{{app:tables-n{n}}}' + '\n'
        text += rf'There are $ {len(dim["cases"])}$ symmetry types, covering all $ {6**n}$ order lists.' + '\n'
        text += table_start(
            rf'Dimension $ {n}$: order configurations and exact facet counts.',
            f'tab:counts-n{n}', '@{}rlrrrr@{}',
            r'Case & Coordinate orders & Orbit & Facets & Baseline & Additional', 6)
        # Convert the certificate's zero-based labels into printed order strings such as 123.
        for r in dim['cases']:
            orders = ','.join(''.join(str(p + 1) for p in row) for row in r['orders'])
            text += (rf'{r["case"]} & $({orders})$ & {r["orbit_size"]} & {r["facets"]}'
                     rf' & {r["baseline"]} & {r["upper"]+r["lower"]}\\' + '\n')
        totals = [sum(r[k] for r in dim['cases']) for k in ('facets', 'baseline', 'upper', 'lower')]
        text += r'\midrule' + '\n'
        text += rf' & Total & {6**n} & {totals[0]} & {totals[1]} & {totals[2]+totals[3]}\\' + '\n'
        text += table_end()
        text += table_start(
            rf'Dimension $ {n}$: all additional facet inequalities beyond the baseline.',
            f'tab:extras-n{n}', r'@{}r>{\raggedright\arraybackslash}p{12.9cm}@{}',
            r'Case & Additional inequalities', 2)
        # Use exactly the same compact representation whose expansion is checked below.
        for r in dim['cases']:
            groups, lower, counts = additional_spec(r)
            spacing = r'\\' if n == 4 else r'\\[3pt]'
            text += f'{r["case"]} & ' + latex_extra(groups, lower) + spacing + '\n'
        text += table_end()
    return manuscript_notation(text)


# Check certificate structure and all printed information; optionally recompute facets.
# Return the generated LaTeX, writing it only when write_tex is explicitly requested.
def verify(recompute=(), write_tex=False):
    certificate = json.loads((HERE / 'appendix_certificate.json').read_text())
    assert [d['dimension'] for d in certificate['dimensions']] == list(range(3, 7))
    for dim in certificate['dimensions']:
        n = dim['dimension']
        configure(n)
        # Reconstruct representatives and orbit sizes instead of copying them from the JSON.
        orbits = sorted(v.order_orbits().items())
        assert len(orbits) == len(dim['cases']) == EXPECTED[n][0]
        for case, ((orders, size), record) in enumerate(zip(orbits, dim['cases']), 1):
            assert record['case'] == case
            assert tuple(map(tuple, record['orders'])) == orders
            assert record['orbit_size'] == size
            facets = set(map(tuple, record['normals']))
            # Stored normals must not contain duplicates that would inflate facet counts.
            assert len(facets) == len(record['normals'])
            groups, lower, counts = additional_spec(record)
            assert all(record[k] == value for k, value in counts.items())
            baseline, _, _ = v.candidate_normals(orders)
            # Round-trip the compact display back to normals and compare the entire extra set.
            assert expand_printed(groups, lower) == facets - baseline
            # Independent completeness check: generate vertices and run exact double description.
            # This is intentionally optional because larger dimensions take much longer.
            if n in recompute:
                H = v.homogenized_vertices(orders)
                assert len(v.basis_indices(H)) == v.D
                rays, _ = v.enumerate_rays(H)
                assert set(rays) == facets
                print(f'Dimension {n}, case {case}/{len(orbits)}: complete exact facet list verified.', flush=True)
        # Orbit sizes cover all 6**n labeled order lists; facet totals match the appendix.
        assert sum(r['orbit_size'] for r in dim['cases']) == 6**n
        assert sum(r['facets'] for r in dim['cases']) == EXPECTED[n][1]
        print(f'PASS: dimension {n}, {len(orbits)} cases; all printed inequalities and counts match the certificates.', flush=True)
    tex = generate_tables(certificate)
    dest = HERE / 'appendix_tables.tex'
    # --write-tex overwrites only the companion appendix_tables.tex, not the manuscript.
    # Without that option, compare generated text with both existing copies when available.
    if write_tex:
        dest.write_text(tex)
    else:
        assert dest.read_text() == tex, 'Generated appendix TeX differs from the verified tables.'
        article = HERE.parent / 'multivariate_copulas_three_points_v16.tex'
        if article.exists():
            source = article.read_text()
            # The markers delimit the generated appendix in the standalone manuscript.
            # Other sections and hand-written material are not part of this comparison.
            start = '% BEGIN GENERATED APPENDIX TABLES\n'
            end = '% END GENERATED APPENDIX TABLES\n'
            assert source.split(start, 1)[1].split(end, 1)[0] == tex
    print('PASS: complete appendix tables for dimensions 3 through 6.', flush=True)
    return tex


# Expose reconstruction and regeneration as explicit command-line options.
# Assertions are essential checks, so refuse optimized (-O) Python execution.
if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--recompute', type=int, nargs='*', choices=range(3, 7), default=[])
    parser.add_argument('--write-tex', action='store_true')
    args = parser.parse_args()
    verify(args.recompute, args.write_tex)
