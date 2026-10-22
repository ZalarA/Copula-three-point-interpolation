# Independent verification of the computational claims of the article.
#
#   julia --project=julia/ThreePointsCopula julia/ThreePointsCopula/scripts/verify_all.jl [n ...]
#
# Without dimensions, d = 3..6 are checked. For every configuration with pairwise
# distinct coordinate order strings, the facets of P_R are enumerated by cdd's exact
# vertex-to-facet conversion, checked, classified, and compared with the count rows
# and the additional facet inequalities printed in Section 5. The merging lemma
# (Lemma 4.1) is checked for all six orders of s.
using ThreePointsCopula, Printf

include(joinpath(@__DIR__, "..", "test", "tex_tables.jl"))

dims = isempty(ARGS) ? (3:6) : parse.(Int, ARGS)
totals = tex_totals()
ok = true

println("== Facets of the data polytopes P_R and P_R = P_family (Section 5)")
for n in dims
    t = @elapsed rows, extras = computed_tables(n)
    tex_rows, tex_ex = tex_count_rows(n), tex_extras(n)
    tot = Tuple(sum(r[k] for r in values(rows)) for k in 2:5)
    same_rows, same_ex = rows == tex_rows, extras == tex_ex
    same_tot = (tot[1], length(rows), tot[2:4]...) == totals[n]
    global ok &= same_rows & same_ex & same_tot
    @printf("d=%d: %3d order lists, %d types, %3d facets (%3d baseline, %2d additional); rows %s, formulas %s, totals %s TeX  [%.0f s]\n",
            n, tot[1], length(rows), tot[2], tot[3], tot[4], same_rows ? "==" : "!=",
            same_ex ? "==" : "!=", same_tot ? "==" : "!=", t)
    for k in sort(collect(union(keys(rows), keys(tex_rows))))
        get(rows, k, nothing) == get(tex_rows, k, nothing) ||
            println("   ", k, ": computed ", get(rows, k, "-"), ", TeX ", get(tex_rows, k, "-"))
    end
    for c in sort(collect(union(keys(extras), keys(tex_ex))))
        get(extras, c, nothing) == get(tex_ex, c, nothing) ||
            println("   case ", c, ": additional facets differ from the TeX formulas")
    end
    flush(stdout)
end

println("== Coordinate-merging lemma (Lemma 4.1)")
for s in ThreePointsCopula.PERMS3
    t = @elapsed res = verify_merging(s)
    good = (res.hypotheses, res.conclusion, res.projected, res.certified) == (67, 80, 536, 536)
    global ok &= good
    @printf("s order %s: %d hypotheses, %d rows, %d z-directions, %d projected, %d certified %s  [%.0f s]\n",
            join(s), res.hypotheses, res.conclusion, res.directions, res.projected, res.certified,
            good ? "" : "(expected 67, 80, 536, 536)", t)
    flush(stdout)
end

println(ok ? "PASS" : "FAIL")
exit(ok ? 0 : 1)
