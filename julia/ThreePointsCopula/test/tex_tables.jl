# Read the per-case count rows of the tables tab:counts and tab:counts-n2..n6 from the
# manuscript. Only the published numbers are read; nothing from the Python supplement.

const TEX_FILE = normpath(joinpath(@__DIR__, "..", "..", "..", "TeX",
                                   "multivariate_copulas_three_points_v2.tex"))

"""
    rows = tex_count_rows(path = TEX_FILE)

Dictionary mapping a dimension `n` to a dictionary from the coordinate-order string,
e.g. `"(123,132)"`, to `(orbit, facets, baseline, additional)`. Rows printed twice
(Table tab:counts and the appendix) must agree.
"""
function tex_count_rows(path = TEX_FILE)
    re = r"^\s*\d+\s*&\s*\$(\([0-9,]+\))\$\s*&\s*(\d+)\s*&\s*(\d+)\s*&\s*(\d+)\s*&\s*(\d+)\s*\\\\"
    rows = Dict{Int, Dict{String, NTuple{4, Int}}}()
    for line in eachline(path)
        m = match(re, line)
        m === nothing && continue
        key = m.captures[1]
        n = count(==(','), key) + 1
        val = Tuple(parse.(Int, m.captures[2:5]))
        tbl = get!(rows, n, Dict{String, NTuple{4, Int}}())
        haskey(tbl, key) && tbl[key] != val && error("inconsistent rows for $key")
        tbl[key] = val
    end
    return rows
end

"The orbits of order configurations in dimension `n`, sorted by representative."
sorted_types(n) = sort(order_matrix_orbits(n, 3), by = o -> vec(min_representative(o)'))

"Compute and check the count row `(orbit, facets, baseline, additional)` of one orbit."
function count_row(o; method = :cdd)
    R = min_representative(o)
    r = rank_matrix(R)
    c = facet_counts(r; method)
    c.unknown == 0 || error("facet outside the theorem for $(order_string(R))")
    # the :family method has already proven P_R = P_family
    method == :family || family_equals_polytope(r) ||
        error("P_R ≠ P_family for $(order_string(R))")
    return order_string(R), (length(o), c.facets, c.baseline, c.facets - c.baseline)
end

"""
    computed_count_rows(n; method = :cdd, batch = 0)

The same dictionary as `tex_count_rows()[n]`, computed from scratch with
facets from `facet_counts(r; method)`. With `batch > 0` the types are processed
in fresh Julia processes, `batch` types each, and a failed batch is retried once.
Long single runs in dimension six have crashed inside a garbage-collector
finalizer (an access violation), which this isolation avoids.
"""
function computed_count_rows(n; method = :cdd, batch = 0)
    tbl = Dict{String, NTuple{4, Int}}()
    if batch == 0
        for o in sorted_types(n)
            key, row = count_row(o; method)
            tbl[key] = row
        end
        return tbl
    end
    worker = joinpath(@__DIR__, "..", "scripts", "count_rows_worker.jl")
    project = dirname(Base.active_project())
    ntypes = length(sorted_types(n))
    for first in 1:batch:ntypes
        last = min(first + batch - 1, ntypes)
        cmd = `$(Base.julia_cmd()) --startup-file=no --project=$project $worker $n $first $last $method`
        out = try
            read(cmd, String)
        catch
            @warn "batch $first:$last failed, retrying once"
            read(cmd, String)
        end
        for line in split(strip(out), '\n')
            fields = split(line)
            length(fields) == 5 || continue
            tbl[fields[1]] = Tuple(parse.(Int, fields[2:5]))
        end
        println("   types $first-$last of $ntypes done")
        flush(stdout)
    end
    return tbl
end
