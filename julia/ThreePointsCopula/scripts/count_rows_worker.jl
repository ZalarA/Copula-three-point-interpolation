# Worker for `computed_count_rows(n; batch)`: compute the count rows of the order
# configuration types `first:last` (in `sorted_types(n)` order) in a fresh process and
# print them as lines `key orbit facets baseline additional`.
#
#   julia --project=... count_rows_worker.jl n first last method
using ThreePointsCopula
include(joinpath(@__DIR__, "..", "test", "tex_tables.jl"))

n, first, last = parse.(Int, ARGS[1:3])
method = Symbol(ARGS[4])
for o in sorted_types(n)[first:last]
    key, row = count_row(o; method)
    println(key, " ", join(row, " "))
    flush(stdout)
    GC.gc()
end
