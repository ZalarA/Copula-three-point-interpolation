using ThreePointsCopula, Test


@testset "Next permutation" begin
    @test ThreePointsCopula.next_per([1, 2, 3]) == [1, 3, 2]
    @test ThreePointsCopula.next_per([1, 5, 2, 4, 3]) == [1, 5, 3, 2, 4]
    @test ThreePointsCopula.next_per([5, 4, 3, 2, 1]) == nothing
end

@testset "Next permutation n=3" begin
    p = [1, 2, 3]
    perms = Vector{Vector{Int}}()
    while p !== nothing
        push!(perms, p)
        p = ThreePointsCopula.next_per(p)
    end
    @test perms == [[1, 2, 3], [1, 3, 2], [2, 1, 3], [2, 3, 1], [3, 1, 2], [3, 2, 1]]
end

@testset "All permutations" begin
    @test orbit([1 2 3; 1 2 3]) == Set([
        [1 2 3; 1 2 3], [1 3 2; 1 3 2], 
        [2 1 3; 2 1 3], [2 3 1; 2 3 1],
        [3 1 2; 3 1 2], [3 2 1; 3 2 1]]
    )
    @test orbit([1 2; 1 2; 2 1]) == Set(
        [
            [1 2; 1 2; 2 1], [1 2; 2 1; 1 2], [2 1; 1 2; 1 2],
            [1 2; 2 1; 2 1], [2 1; 1 2; 2 1], [2 1; 2 1; 1 2] 
        ])
end

@testset "Next order matrix 2x3" begin
    @test ThreePointsCopula.next_order_matrix([1 2 3; 1 2 3]) == [1 2 3; 1 3 2]
end

@testset "Next order matrix 3x3" begin
    R = [1 2 3; 1 2 3; 1 2 3]
    i = 0
    while R !== nothing
        i += 1
        R = ThreePointsCopula.next_order_matrix(R)
    end
    @test i == 6^3
end


@testset "Orbits d=2, k=3" begin
    orbits = ThreePointsCopula.order_matrix_orbits(2, 3)
    @test length(orbits) == 5
    @test ThreePointsCopula.orbit([1 2 3; 1 3 2]) ∈ orbits
    @test ThreePointsCopula.orbit([1 2 3; 3 2 1]) ∈ orbits
    rep = [ThreePointsCopula.min_representative(orbit) for orbit in orbits]
    rep = sort!(rep, by=R->vec(R'))
    @test rep == [
        [1 2 3; 1 2 3], [ 1 2 3; 1 3 2], [1 2 3; 2 1 3], 
        [1 2 3; 2 3 1], [1 2 3; 3 2 1]]
end

@testset "Orbit sizes d=3, k=3" begin
  orbits = collect(ThreePointsCopula.order_matrix_orbits(3, 3))
  sort!(orbits, by=orbit->vec(ThreePointsCopula.min_representative(orbit)'))
  sizes = [length(orbit) for orbit in orbits]
  @test sizes == [6, 18, 18, 18, 18, 18, 36, 36, 36, 12]
  minimals = [ThreePointsCopula.min_representative(orbit) for orbit in orbits]
  @test minimals == [
      [1 2 3; 1 2 3; 1 2 3], [1 2 3; 1 2 3; 1 3 2], [1 2 3; 1 2 3; 2 1 3],
      [1 2 3; 1 2 3; 2 3 1], [1 2 3; 1 2 3; 3 1 2], [1 2 3; 1 2 3; 3 2 1],
      [1 2 3; 1 3 2; 2 1 3], [1 2 3; 1 3 2; 2 3 1], [1 2 3; 2 1 3; 3 1 2],
      [1 2 3; 2 3 1; 3 1 2]
      ]
end

@testset "Orbits d=3, k=3" begin
    orbits = ThreePointsCopula.order_matrix_orbits(3, 3)
    @test length(orbits) == 10 
    
    rep = [ThreePointsCopula.min_representative(orbit) for orbit in orbits]
    rep = sort!(rep, by=R->vec(R'))
    @test rep[1] == [1 2 3; 1 2 3; 1 2 3]
    @test rep[end] == [1 2 3; 2 3 1; 3 1 2]
end


# ---------------------------------------------------------------------------------
# Independent verification of the computational claims of the article.
# Expected numbers are copied from TeX/multivariate_copulas_three_points_v2.tex.
# Set ENV["TPC_FULL"] = "1" to include dimensions 4-6 and all six orders of s.
# ---------------------------------------------------------------------------------

const FULL = get(ENV, "TPC_FULL", "0") == "1"

# representatives sorted as in the tables: lexicographically by their rows
sorted_reps(n) = sort([min_representative(o) for o in order_matrix_orbits(n, 3)], by = R -> vec(R'))

@testset "Rank matrix" begin
    @test rank_matrix([1 2 3; 1 3 2; 3 1 2]) == [1 2 3; 1 3 2; 2 3 1]
    @test rank_matrix(rank_matrix([2 3 1; 3 1 2])) == [2 3 1; 3 1 2]
    @test order_string([1 2 3; 1 3 2]) == "(123,132)"
end

@testset "Orbit counts n=2..$(FULL ? 6 : 4)" begin
    # Table tab:all-dimension-totals: order lists and types
    for (n, types) in zip(2:(FULL ? 6 : 4), (5, 10, 24, 42, 83))
        orbits = order_matrix_orbits(n, 3)
        @test length(orbits) == types
        @test sum(length, orbits) == 6^n
    end
end

@testset "Data polytope has affine dimension 3n+3" begin
    for n in 2:4, R in sorted_reps(n)
        H = homogenize(vertices(rank_matrix(R)))
        @test size(H) == (3n + 4, 4^n)
        @test exact_rank(H) == 3n + 4 == rank_mod_p(H)
    end
end

@testset "Exact LP" begin
    A = [1 1 0; 0 1 1]
    st, x = exact_feasibility(A, [1, 1])
    @test st == :feasible && check_feasible(A, [1, 1], x)
    st, y = exact_feasibility(A, [1, -1])
    @test st == :infeasible && check_infeasible(A, [1, -1], y)
end

@testset "Trivariate facets: Tables tab:counts and tab:extras" begin
    reps = sorted_reps(3)
    @test order_string.(reps) == ["(123,123,123)", "(123,123,132)", "(123,123,213)",
        "(123,123,231)", "(123,123,312)", "(123,123,321)", "(123,132,213)",
        "(123,132,231)", "(123,213,312)", "(123,231,312)"]
    @test [length(orbit(R)) for R in reps] == [6, 18, 18, 18, 18, 18, 36, 36, 36, 12]
    counts = [facet_counts(rank_matrix(R)) for R in reps]
    @test [c.facets for c in counts] == [24, 28, 26, 29, 28, 28, 28, 32, 29, 31]
    @test [c.baseline for c in counts] == [24, 26, 26, 27, 26, 26, 26, 28, 27, 27]
    @test all(c -> c.unknown == 0, counts)

    # Table tab:extras written out as normals of y ⋅ (ξ, 1) ≥ 0 (n = 3)
    e(k) = (v = zeros(Int, 13); v[k] = 1; v)
    t(i, j) = sum(e(3(i - 1) + jj) for jj in 1:j)
    d(i) = t(i, 2) - t(i, 1)
    U(a, b, c) = e(9 + a) + e(9 + b) - e(9 + c)
    S = e(10) + e(11) + e(12)
    B = sum(t(i, 1) + t(i, 3) for i in 1:3) - 4e(13)
    le(lhs, rhs) = primitive(rhs - lhs)
    extras = [
        [],
        [le(U(2, 3, 1), t(1, 3) + d(1) + d(2) + d(3)), le(U(2, 3, 1), t(2, 3) + d(1) + d(2) + d(3))],
        [],
        [le(U(1, 3, 2), t(1, 3) + d(3)), le(U(1, 3, 2), t(2, 3) + d(3))],
        [le(U(2, 3, 1), t(1, 3) + d(1) + d(2)), le(U(2, 3, 1), t(2, 3) + d(1) + d(2))],
        [le(U(1, 3, 2), t(1, 3)), le(U(1, 3, 2), t(2, 3))],
        [le(U(2, 3, 1), t(1, 3) + d(1) + d(2)), le(U(2, 3, 1), t(3, 3) + d(1) + d(2))],
        [le(U(1, 3, 2), t(2, 2) + d(3)), le(U(2, 3, 1), t(3, 2) + d(1) + d(2)),
         le(U(1, 2, 3), t(1, 2)), primitive(S - B)],
        [le(U(2, 3, 1), t(1, 3) + d(1)), le(U(2, 3, 1), t(2, 3) + d(1))],
        [le(U(1, 3, 2), t(3, 2) + d(2)), le(U(2, 3, 1), t(2, 2) + d(1)),
         le(U(1, 2, 3), t(1, 2) + d(3)), primitive(S - B)],
    ]
    for (c, ex) in zip(counts, extras)
        additional = [x.normal for x in c.classified if x.family ∉ (:grid, :frechet, :pair)]
        @test Set(additional) == Set(ex)
    end
end

# Table tab:all-dimension-totals: (facets, baseline, upper, lower)
const TOTALS = Dict(2 => (83, 83, 0, 0), 3 => (283, 263, 18, 2), 4 => (913, 802, 104, 7),
                    5 => (2004, 1682, 305, 17), 6 => (4781, 3865, 874, 42))

@testset "Facet totals and P_R = P_family, n=$n" for n in (FULL ? (2:5) : (2:3))
    tot = [0, 0, 0, 0]
    for R in sorted_reps(n)
        r = rank_matrix(R)
        c = facet_counts(r)
        @test c.unknown == 0
        tot .+= [c.facets, c.baseline, c.upper, c.lower]
        @test family_equals_polytope(r)
    end
    @test Tuple(tot) == TOTALS[n]
end

# --- examples of Section 6 and Appendix B (exact rational arithmetic) -------------

const TPC = ThreePointsCopula
quasi(xs, q) = all(TPC.W(xs[p]) <= q[p] <= TPC.M(xs[p]) for p in 1:3) &&
               all(q[a] - q[b] <= TPC.D(xs[a], xs[b]) for a in 1:3, b in 1:3 if a != b)

"Solve the mass problem; on success also check C(x^p) = q_p with the checkerboard formula."
function interpolable(xs, q)
    st, m = checkerboard_masses(xs, q)
    if st == :feasible
        C = checkerboard_copula(xs, m)
        @test all(C(xs[p]) == q[p] for p in 1:3)
    end
    return st == :feasible
end

@testset "Example: common upper point (Section 6.1)" begin
    xs = ([2//5, 4//5, 2//5], [3//5, 1//5, 3//5], [9//10, 9//10, 9//10])
    q = [prod(x) for x in xs]
    @test q == [16//125, 9//125, 729//1000]          # 0.128, 0.072, 0.729
    _, r = grid(xs)
    @test r == rank_matrix([1 2 3; 2 1 3; 1 2 3])    # orders (123,213,123)
    @test facet_counts(r).facets == 26
    @test facet_counts(rank_matrix([1 2 3; 1 2 3; 1 2 3])).facets == 24
    @test satisfies_criterion(xs, q) && interpolable(xs, q)
end

@testset "Example: strictly interior counterexamples (Section 6.2)" begin
    xs = ([1//2, 9//10, 11//20], [11//20, 1//2, 9//10], [9//10, 11//20, 1//2])
    _, r = grid(xs)
    @test r == rank_matrix([1 2 3; 2 3 1; 3 1 2])    # case 10
    @test all(TPC.W(x) == 0 && TPC.M(x) == 1//2 for x in xs)
    @test all(TPC.D(xs[a], xs[b]) == 2//5 for a in 1:3, b in 1:3 if a != b)
    @test all(TPC.T(xs[a], xs[b], xs[c]) == 3//5 for (a, b, c) in ((2, 3, 1), (1, 3, 2), (1, 2, 3)))
    @test TPC.lower_bound(xs) == 1//5
    for q in ([0, 0, 0], [1//2, 1//2, 1//10])
        @test quasi(xs, q)
        @test !satisfies_criterion(xs, q)
        @test !interpolable(xs, q)                   # verified Farkas certificate
    end
end

@testset "Example: eight-cell mass formula (Section 6.3)" begin
    xs = ([1, 1//2, 1//2], [1//2, 1, 1//2], [1//2, 1//2, 1])
    half(q) = all(0 .<= q .<= 1//2) && sum(q) >= 1//2 &&
              all(q[a] + q[b] - q[c] <= 1//2 for (a, b, c) in ((2, 3, 1), (1, 3, 2), (1, 2, 3)))
    masses(q, h) = Dict((1, 1, 1) => h, (1, 1, 2) => q[3] - h, (1, 2, 1) => q[2] - h,
        (2, 1, 1) => q[1] - h, (1, 2, 2) => 1//2 - q[2] - q[3] + h,
        (2, 1, 2) => 1//2 - q[1] - q[3] + h, (2, 2, 1) => 1//2 - q[1] - q[2] + h,
        (2, 2, 2) => sum(q) - 1//2 - h)
    grid_q = 0:1//12:1//2
    for q1 in grid_q, q2 in grid_q, q3 in grid_q
        q = [q1, q2, q3]
        lo = max(0, q1 + q2 - 1//2, q1 + q3 - 1//2, q2 + q3 - 1//2)
        hi = min(q1, q2, q3, sum(q) - 1//2)
        @test half(q) == satisfies_criterion(xs, q) == (lo <= hi) == interpolable(xs, q)
        if lo <= hi
            for h in (lo, hi, (lo + hi) / 2)
                m = masses(q, h)
                @test all(>=(0), values(m)) && sum(values(m)) == 1
                @test all(sum(v for (a, v) in m if a[i] == j) == 1//2 for i in 1:3, j in 1:2)
                @test (m[(1, 1, 1)] + m[(2, 1, 1)], m[(1, 1, 1)] + m[(1, 2, 1)],
                       m[(1, 1, 1)] + m[(1, 1, 2)]) == Tuple(q)
            end
        end
    end
    @test satisfies_criterion(xs, fill(1//6, 3)) && !satisfies_criterion(xs, fill(1//6 - 1//100, 3))
end

@testset "Example: numerical merging illustration (Section 4.6)" begin
    u = [2, 5, 8] .// 10; v = [3, 6, 9] .// 10; s = [40, 70, 85] .// 100; y = [9, 6, 4] .// 10
    q = u .* v .* s .* y
    z = u .* v
    @test q == [216, 1260, 2448] .// 10000 && z == [6, 30, 72] .// 100
    xs = Tuple([u[p], v[p], s[p], y[p]] for p in 1:3)
    reduced = Tuple([z[p], s[p], y[p]] for p in 1:3)
    @test satisfies_criterion(xs, q) && interpolable(xs, q)
    @test satisfies_criterion(reduced, q) && interpolable(reduced, q)
    @test satisfies_criterion(Tuple([u[p], v[p]] for p in 1:3), z)
end

@testset "Two-point checkerboards (Appendix B)" begin
    # masses m[a, b, k] from slices M_k (rows a, columns b)
    arr(Ms...) = cat(Ms...; dims = 3)
    # value at a point that lies at band edges `ranks` in each coordinate
    Cval(m, ranks) = sum(m[1:ranks[1], 1:ranks[2], 1:ranks[3]])
    margins(m) = [vec(sum(m, dims = setdiff(1:3, i))) for i in 1:3]
    function partition_masses(edges, cellcodes)
        m = zeros(Rational{Int}, 3, 3, 3)
        for (k, code) in enumerate(cellcodes)
            m[parse.(Int, collect(code))...] += edges[k+1] - edges[k]
        end
        m
    end

    # comparable points c = (.4,.5,.6), d = (.7,.8,.9)
    Mm = arr([2 0 1; 0 0 1; 2 0 0], [0 0 0; 0 2 0; 0 1 0], [1 0 0; 0 0 0; 0 0 0]) .// 10
    Mp = arr([2 1 0; 0 1 0; 0 0 2], [0 1 0; 2 0 0; 0 0 0], [0 0 0; 0 0 0; 1 0 0]) .// 10
    Mx = arr([6 1 2; 0 1 2; 4 0 2], [0 1 0; 2 4 0; 0 2 0], [2 0 0; 0 0 0; 1 0 0]) .// 30
    widths = [[4, 3, 3] .// 10, [5, 3, 2] .// 10, [6, 3, 1] .// 10]
    for m in (Mm, Mp, Mx)
        @test all(>=(0), m) && margins(m) == widths
    end
    @test (Cval(Mm, (1, 1, 1)), Cval(Mm, (2, 2, 2))) == (1//5, 2//5)
    @test (Cval(Mp, (1, 1, 1)), Cval(Mp, (2, 2, 2))) == (1//5, 7//10)
    @test Mx == 2//3 * Mm + 1//3 * Mp
    @test (Cval(Mx, (1, 1, 1)), Cval(Mx, (2, 2, 2))) == (1//5, 1//2)
    @test partition_masses([0, 1, 3, 4, 5, 6, 8, 10] .// 10,
        ["322", "311", "231", "131", "113", "222", "111"]) == Mm

    # incomparable points c = (.7,.6,.5), d = (.5,.8,.7): ranks c = (2,1,1), d = (1,2,2)
    Mm = arr([2 0 1; 2 0 0; 0 0 0], [0 0 1; 0 0 0; 1 0 0], [1 0 0; 0 0 0; 0 2 0]) .// 10
    Mp = arr([4 0 0; 0 1 0; 0 0 0], [1 0 0; 0 1 0; 0 0 0], [0 0 0; 0 0 0; 1 0 2]) .// 10
    Mx = arr([6 0 1; 2 1 0; 0 0 0], [1 0 1; 0 1 0; 1 0 0], [1 0 0; 0 0 0; 1 2 2]) .// 20
    widths = [[5, 2, 3] .// 10, [6, 2, 2] .// 10, [5, 2, 3] .// 10]
    for m in (Mm, Mp, Mx)
        @test all(>=(0), m) && margins(m) == widths
    end
    @test (Cval(Mm, (2, 1, 1)), Cval(Mm, (1, 2, 2))) == (2//5, 1//5)
    @test (Cval(Mp, (2, 1, 1)), Cval(Mp, (1, 2, 2))) == (2//5, 1//2)
    @test Mx == (Mm + Mp) / 2
    @test (Cval(Mx, (2, 1, 1)), Cval(Mx, (1, 2, 2))) == (2//5, 7//20)
    @test partition_masses([0, 2, 3, 4, 5, 6, 8, 10] .// 10,
        ["323", "312", "132", "131", "113", "211", "111"]) == Mm
end

@testset "Selected-coordinate projection lemma, s = $(join(s))" for s in
        (FULL ? ThreePointsCopula.PERMS3 : [[1, 2, 3]])
    # counts of Section 4.4: 67 hypothesis rows, 87 conclusion rows, 18 directions,
    # 1,893 projected inequalities; every one certified by an exact identity
    @test verify_merging(s) == (hypotheses = 67, conclusion = 87, directions = 18,
                                projected = 1893, certified = 1893)
end

include("tex_tables.jl")

@testset "Per-case rows of the appendix tables" begin
    tex = tex_count_rows()
    @test sort(collect(keys(tex))) == 2:6
    @test [length(tex[n]) for n in 2:6] == [5, 10, 24, 42, 83]
    for n in (FULL ? (2:6) : (2:3))
        @test computed_count_rows(n; method = n == 6 ? :family : :cdd, batch = n == 6 ? 8 : 0) == tex[n]
    end
end

using Random

@testset "Random data: criterion ⟺ checkerboard LP, n=$n" for n in 2:4
    # Not part of the proof: an end-to-end consistency check of Theorem 3.1 with
    # random rational data. Values are drawn in the quasi-copula range and near
    # the three-point bounds so that both outcomes occur.
    rng = MersenneTwister(2026 + n)
    outcomes = Bool[]
    for trial in 1:60
        xs = Tuple(rand(rng, 0:10, n) .// 10 for _ in 1:3)
        q = [rand(rng, (TPC.W(x) * 20):(TPC.M(x) * 20)) // 20 for x in xs]
        ok = satisfies_criterion(xs, q)
        @test ok == interpolable(xs, q)
        push!(outcomes, ok)
    end
    @test any(outcomes) && !all(outcomes)
end

@testset "Facets from cdd == facets from the theorem's inequalities, n=$n" for n in 2:(FULL ? 5 : 3)
    for R in sorted_reps(n)
        r = rank_matrix(R)
        @test facet_normals(r) == facet_normals_from_family(r)
    end
end

if FULL
    # dimension 6 totals of Table tab:all-dimension-totals, from the per-case rows
    @testset "Facet totals n=6" begin
        rows = values(tex_count_rows()[6])
        @test sum(r[2] for r in rows) == TOTALS[6][1]
        @test sum(r[3] for r in rows) == TOTALS[6][2]
        @test sum(r[4] for r in rows) == TOTALS[6][3] + TOTALS[6][4]
    end
end
