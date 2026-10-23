# Read the tables of Section 5 of the manuscript: the per-case count rows of
# tab:counts and tab:counts-n4..n6, the totals of tab:all-dimension-totals, and the
# additional facet inequalities of tab:extras and tab:extras-n4..n6. Only the
# published numbers and formulas are read; nothing from the Python supplement.

const TEX_FILE = normpath(joinpath(@__DIR__, "..", "..", "..", "TeX", "Manuscript.tex"))

"The lines of the table environment that follows `\\label{label}` in the manuscript."
function tex_table(label, path = TEX_FILE)
    lines = readlines(path)
    first = findfirst(l -> occursin("\\label{$label}", l), lines)
    first === nothing && error("table $label not found")
    last = findnext(l -> occursin(r"\\end\{(tabular|longtable)\}", l), lines, first)
    return lines[first:last]
end

const COUNT_TABLES = Dict(3 => "tab:counts", 4 => "tab:counts-n4", 5 => "tab:counts-n5", 6 => "tab:counts-n6")
const EXTRAS_TABLES = Dict(3 => "tab:extras", 4 => "tab:extras-n4", 5 => "tab:extras-n5", 6 => "tab:extras-n6")

"""
    R = article_order_matrix(s)

Order matrix of the coordinate orders `s` in the compact notation of the article,
e.g. `"(123,132,213)"`. Only valid for single-digit labels, as in the manuscript.
"""
article_order_matrix(s) =
    order_matrix([parse.(Int, collect(w)) for w in split(strip(s, ['(', ')']), ',')])

"""
    rows = tex_count_rows(n)

Dictionary from the coordinate-order string (`order_string`, e.g.
`"[1 2 3; 1 3 2; 2 1 3]"` for the printed `(123,132,213)`) to
`(case, orbit, facets, baseline, additional)` for the rows of the count table of
dimension `n`. The printed `Total` row, if any, must equal the column sums.
"""
function tex_count_rows(n, path = TEX_FILE)
    row = r"^\s*(\d+)\s*&\s*\$(\([0-9,]+\))\$\s*&\s*(\d+)\s*&\s*(\d+)\s*&\s*(\d+)\s*&\s*(\d+)\s*\\\\"
    total = r"^\s*&\s*Total\s*&\s*(\d+)\s*&\s*(\d+)\s*&\s*(\d+)\s*&\s*(\d+)\s*\\\\"
    rows = Dict{String, NTuple{5, Int}}()
    for line in tex_table(COUNT_TABLES[n], path)
        if (m = match(row, line)) !== nothing
            R = article_order_matrix(m[2])
            size(R, 1) == n || error("row $(m[2]) in the table of dimension $n")
            rows[order_string(R)] = Tuple(parse.(Int, [m[1]; m.captures[3:6]]))
        elseif (m = match(total, line)) !== nothing
            Tuple(parse.(Int, m.captures)) == Tuple(sum(r[k] for r in values(rows)) for k in 2:5) ||
                error("printed totals of $(COUNT_TABLES[n]) differ from the column sums")
        end
    end
    return rows
end

"""
    totals = tex_totals()

Dictionary from `n` to `(order lists, types, facets, baseline, additional)`, as
printed in Table tab:all-dimension-totals.
"""
function tex_totals(path = TEX_FILE)
    re = r"^\s*(\d)\s*&\s*(\d+)\s*&\s*(\d+)\s*&\s*(\d+)\s*&\s*(\d+)\s*&\s*(\d+)\s*\\\\"
    totals = Dict{Int, NTuple{5, Int}}()
    for line in tex_table("tab:all-dimension-totals", path)
        m = match(re, line)
        m === nothing || (totals[parse(Int, m[1])] = Tuple(parse.(Int, m.captures[2:6])))
    end
    return totals
end

"""
    extras = tex_extras(n)

Dictionary from the case number to the set of primitive normals `y` (meaning
`y ⋅ (ξ, 1) ≥ 0`) of the additional facet inequalities printed for dimension `n`.
Every displayed minimum is split into one inequality per constituent. The
notation is that of the tables: `t_ij = δ_i1 + … + δ_ij`, `Δ_i = t_i2 - t_i1`,
`S = q_1 + q_2 + q_3`, and `L = Σ_i (t_i1 + t_i3) - (2n - 2)` (eq. L, since the
smallest and largest coordinate of the three points are t_i1 and t_i3).
"""
function tex_extras(n, path = TEX_FILE)
    N = 3n + 4
    e(k) = (v = zeros(Int, N); v[k] = 1; v)
    t(i, j) = sum(e(3(i - 1) + jj) for jj in 1:j)
    Δ(i) = t(i, 2) - t(i, 1)
    q(p) = e(3n + p)
    L = sum(t(i, 1) + t(i, 3) for i in 1:n) - (2n - 2) * e(N)
    upper = r"q_(\d)\+q_(\d)-q_(\d)\\leq\s*(?:\\min\s*(?:\(|\\\{)([^)\\]*)(?:\)|\\\})|(t_\{\d\d\}))((?:\+\\Delta_\{?\d\}?)*)"
    lower = r"(?:q_1\+q_2\+q_3|S)\\geq\s*L"
    tij = r"t_\{(\d)(\d)\}"
    extras = Dict{Int, Set{Vector{BigInt}}}()
    case = 0
    for line in tex_table(EXTRAS_TABLES[n], path)
        m = match(r"^\s*(\d+)\s*&", line)
        m === nothing || (case = parse(Int, m[1]))
        set = get!(extras, case, Set{Vector{BigInt}}())
        for m in eachmatch(upper, line)
            a, b, c = parse.(Int, m.captures[1:3])
            ts = something(m[4], m[5])
            leak = sum((Δ(parse(Int, d[1])) for d in eachmatch(r"\\Delta_\{?(\d)\}?", m[6])); init = zeros(Int, N))
            for tm in eachmatch(tij, ts)
                push!(set, primitive(t(parse.(Int, tm.captures)...) + leak - q(a) - q(b) + q(c)))
            end
        end
        for _ in eachmatch(lower, line)
            push!(set, primitive(q(1) + q(2) + q(3) - L))
        end
    end
    delete!(extras, 0)
    return extras
end

"Compute and check the count row `(case, orbit, facets, baseline, additional)` of the `case`-th orbit."
function count_row(o, case; method = :cdd)
    R = min_representative(o)
    r = rank_matrix(R)
    c = facet_counts(r; method)
    c.unknown == 0 || error("facet outside the theorem for $(order_string(R))")
    # the :family method has already proven P_R = P_family
    method == :family || family_equals_polytope(r) ||
        error("P_R ≠ P_family for $(order_string(R))")
    additional = Set(x.normal for x in c.classified if x.family ∉ (:grid, :frechet, :pair))
    return order_string(R), (case, length(o), c.facets, c.baseline, c.facets - c.baseline), additional
end

"""
    (rows, extras) = computed_tables(n; method = :cdd)

The same dictionaries as `tex_count_rows(n)` and `tex_extras(n)`, computed from
scratch for the orbits with pairwise distinct order strings, with facets from
`facet_counts(r; method)`.
"""
function computed_tables(n; method = :cdd)
    rows = Dict{String, NTuple{5, Int}}()
    extras = Dict{Int, Set{Vector{BigInt}}}()
    for (case, o) in enumerate(distinct_order_orbits(n))
        key, row, additional = count_row(o, case; method)
        rows[key] = row
        extras[case] = additional
    end
    return rows, extras
end
