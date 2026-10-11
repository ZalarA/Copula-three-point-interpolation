# Independent verification of the computational claims of the article.
#
#   julia --project=julia/ThreePointsCopula julia/ThreePointsCopula/scripts/verify_all.jl [--cdd] [n ...]
#
# Without dimensions, n = 2..6 are checked. Facets are enumerated by cdd's exact
# vertex-to-facet conversion for n ≤ 5. For n = 6 they are read off the theorem's
# inequalities after P_R = P_family has been proven (about 30 s per type); pass
# --cdd to use cdd also for n = 6 (several hours). The merging lemma is checked for
# all six orders of s.
using ThreePointsCopula, Printf

include(joinpath(@__DIR__, "..", "test", "tex_tables.jl"))

force_cdd = "--cdd" in ARGS
dimargs = filter(!=("--cdd"), ARGS)
dims = isempty(dimargs) ? (2:6) : parse.(Int, dimargs)
tex = tex_count_rows()
ok = true

println("== Facets of the data polytopes P_R and P_R = P_family (Theorem 3.1)")
for n in dims
    method = (n <= 5 || force_cdd) ? :cdd : :family
    t = @elapsed computed = computed_count_rows(n; method, batch = n == 6 ? 8 : 0)
    same = computed == tex[n]
    global ok &= same
    tot = reduce((a, b) -> a .+ b, values(computed))
    @printf("n=%d: %5d order lists, %2d types, %4d facets (%4d baseline, %3d additional); per-case rows %s TeX  [%s, %.0f s]\n",
            n, tot[1], length(computed), tot[2], tot[3], tot[4], same ? "==" : "!=", method, t)
    if !same
        for k in sort(collect(union(keys(computed), keys(tex[n]))))
            get(computed, k, nothing) == get(tex[n], k, nothing) ||
                println("   ", k, ": computed ", get(computed, k, "-"), ", TeX ", get(tex[n], k, "-"))
        end
    end
    flush(stdout)
end

println("== Selected-coordinate projection lemma (Section 4)")
for s in ThreePointsCopula.PERMS3
    t = @elapsed res = verify_merging(s)
    good = res.projected == res.certified
    global ok &= good
    @printf("s order %s: %d hypotheses, %d conclusion rows, %d z-directions, %d projected, %d certified  [%.0f s]\n",
            join(s), res.hypotheses, res.conclusion, res.directions, res.projected, res.certified, t)
    flush(stdout)
end

println(ok ? "PASS" : "FAIL")
exit(ok ? 0 : 1)
