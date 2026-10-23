# ---------------------------------------------------------------------------------
# Independent verification of the computational claims of the article.
# Expected numbers are copied from, or parsed out of, TeX/Manuscript.tex.
# Set ENV["TPC_FULL"] = "1" to include dimension 6 and all six orders of s.
# ---------------------------------------------------------------------------------

const FULL = get(ENV, "TPC_FULL", "0") == "1"
const DIMS = FULL ? (3:6) : (3:5)
const TPC = ThreePointsCopula

include("tex_tables.jl")

@testset "Position matrix (eq. position-matrix and Remark in Section 5.1)" begin
    @test position_matrix([2 3 1]) == [3 1 2]          # order string 231 ↦ row (3,1,2)
    @test rank_matrix([1 2 3; 1 3 2; 3 1 2]) == [1 2 3; 1 3 2; 2 3 1]
    @test rank_matrix(rank_matrix([2 3 1; 3 1 2])) == [2 3 1; 3 1 2]
    @test order_string([1 2 3; 1 3 2]) == "[1 2 3; 1 3 2]"
    @test article_order_matrix("(123,132)") == [1 2 3; 1 3 2]
end

@testset "Orbits with pairwise distinct order strings (Sections 5.1-5.2)" begin
    # Example in Section 5.1: the orbit of (123,132,213)
    o = orbit([1 2 3; 1 3 2; 2 1 3])
    @test [1 2 3; 2 1 3; 1 3 2] ∈ o && [2 1 3; 2 3 1; 1 2 3] ∈ o
    @test length(o) == 36 && min_representative(o) == [1 2 3; 1 3 2; 2 1 3]
    # 6^3 = 216 triplets, 120 with pairwise distinct strings, 96 handled by Lemma 4.1
    all3 = order_matrix_orbits(3, 3)
    @test sum(length, all3) == 216
    @test sum(length, filter(o -> distinct_orders(first(o)), all3)) == 120
    # four types in dimensions 3 and 4, one in 5 and 6; orbit sizes sum to (6)_d
    for (n, types) in zip(3:6, (4, 4, 1, 1))
        orbits = distinct_order_orbits(n)
        @test length(orbits) == types
        @test sum(length, orbits) == factorial(6) ÷ factorial(6 - n)
    end
end

@testset "Data polytope has affine dimension 3d+3 (Section 5.2)" begin
    for n in 2:(FULL ? 6 : 5), o in (n == 2 ? order_matrix_orbits(2, 3) : distinct_order_orbits(n))
        H = homogenize(vertices(rank_matrix(min_representative(o))))
        @test size(H) == (3n + 4, 4^n)
        @test exact_rank(H) == 3n + 4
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
    reps = [min_representative(o) for o in distinct_order_orbits(3)]
    @test reps == article_order_matrix.(["(123,132,213)", "(123,132,231)", "(123,213,312)", "(123,231,312)"])
    @test [length(orbit(R)) for R in reps] == [36, 36, 36, 12]
    counts = [facet_counts(rank_matrix(R)) for R in reps]
    @test [c.facets for c in counts] == [28, 32, 29, 31]
    @test [c.baseline for c in counts] == [26, 28, 27, 27]
    @test all(c -> c.unknown == 0, counts)

    # Table tab:extras written out by hand as normals of y ⋅ (ξ, 1) ≥ 0 (n = 3)
    e(k) = (v = zeros(Int, 13); v[k] = 1; v)
    t(i, j) = sum(e(3(i - 1) + jj) for jj in 1:j)
    Δ(i) = t(i, 2) - t(i, 1)
    U(a, b, c) = e(9 + a) + e(9 + b) - e(9 + c)
    S = e(10) + e(11) + e(12)
    L = sum(t(i, 1) + t(i, 3) for i in 1:3) - 4e(13)
    le(lhs, rhs) = primitive(rhs - lhs)
    extras = [
        [le(U(2, 3, 1), t(1, 3) + Δ(1) + Δ(2)), le(U(2, 3, 1), t(3, 3) + Δ(1) + Δ(2))],
        [le(U(1, 3, 2), t(2, 2) + Δ(3)), le(U(2, 3, 1), t(3, 2) + Δ(1) + Δ(2)),
         le(U(1, 2, 3), t(1, 2)), primitive(S - L)],
        [le(U(2, 3, 1), t(1, 3) + Δ(1)), le(U(2, 3, 1), t(2, 3) + Δ(1))],
        [le(U(1, 3, 2), t(3, 2) + Δ(2)), le(U(2, 3, 1), t(2, 2) + Δ(1)),
         le(U(1, 2, 3), t(1, 2) + Δ(3)), primitive(S - L)],
    ]
    for (c, ex) in zip(counts, extras)
        additional = [x.normal for x in c.classified if x.family ∉ (:grid, :frechet, :pair)]
        @test Set(additional) == Set(ex)
    end
    @test Dict(k => Set(v) for (k, v) in enumerate(extras)) == tex_extras(3)

    # Case 1: the constituent of U_{(2,3),1} with t_23 is the sum of the baseline
    # inequalities q_2 - q_1 ≤ Δ_1 + t_23 - t_21 and q_3 ≤ t_22
    family = criterion_family(rank_matrix(reps[1]))
    normal(label) = only(f.normal for f in family if f.label == label)
    @test le(U(2, 3, 1), t(2, 3) + Δ(1) + Δ(2)) ==
          normal("q2 - q1 ≤ D(x^2, x^1)") + normal("q3 ≤ x[2,3]")
end

@testset "Tables of Section 5 and P_R = P_family, d=$n" for n in DIMS
    rows, extras = computed_tables(n)
    @test rows == tex_count_rows(n)
    @test extras == tex_extras(n)
    # Table tab:all-dimension-totals
    tot = Tuple(sum(r[k] for r in values(rows)) for k in 2:5)
    @test (tot[1], length(rows), tot[2:4]...) == tex_totals()[n]
end

@testset "Bivariate case: the four additional inequalities are redundant" begin
    for o in order_matrix_orbits(2, 3)
        r = rank_matrix(min_representative(o))
        c = facet_counts(r)
        @test c.facets == c.baseline && c.unknown == 0
        @test family_equals_polytope(r)
    end
end

@testset "Facets from cdd == facets from the theorem's inequalities, d=$n" for n in 2:(FULL ? 6 : 5)
    for o in (n == 2 ? order_matrix_orbits(2, 3) : distinct_order_orbits(n))
        r = rank_matrix(min_representative(o))
        @test facet_normals(r) == facet_normals_from_family(r)
    end
end

@testset "Coordinate-merging lemma (Lemma 4.1), s = $(join(s))" for s in
        (FULL ? TPC.PERMS3 : [[1, 2, 3]])
    # 67 hypotheses, 80 rows of the augmented system and 536 projected
    # inequalities per order of s, each certified by an exact identity
    res = verify_merging(s)
    @test (res.hypotheses, res.conclusion, res.projected, res.certified) == (67, 80, 536, 536)
end

# --- examples (exact rational arithmetic) -----------------------------------------

"Solve the mass problem; on success also check C(x^p) = q_p and the support bound 3d+4."
function interpolable(xs, q)
    st, m = checkerboard_masses(xs, q)
    if st == :feasible
        C = checkerboard_copula(xs, m)
        @test all(C(xs[p]) == q[p] for p in 1:3)
        @test count(!iszero, m) <= 3 * length(xs[1]) + 4
    end
    return st == :feasible
end

@testset "Example 1 (ex:numerical-merging)" begin
    u = [2, 5, 8] .// 10; v = [3, 6, 9] .// 10; s = [40, 70, 85] .// 100; y = [9, 6, 4] .// 10
    q = u .* v .* s .* y
    z = u .* v
    @test q == [216, 1260, 2448] .// 10000 && z == [6, 30, 72] .// 100
    xs = Tuple([u[p], v[p], s[p], y[p]] for p in 1:3)
    _, r = grid(xs)
    @test r == rank_matrix([1 2 3; 1 2 3; 1 2 3; 3 2 1])   # orders 123, 123, 123, 321
    reduced = Tuple([z[p], s[p], y[p]] for p in 1:3)
    @test reduced == ([6//100, 4//10, 9//10], [30//100, 7//10, 6//10], [72//100, 85//100, 4//10])
    @test satisfies_criterion(xs, q) && interpolable(xs, q)
    @test satisfies_criterion(reduced, q) && interpolable(reduced, q)
    uv = Tuple([u[p], v[p]] for p in 1:3)
    @test satisfies_criterion(uv, z) && interpolable(uv, z)
end

using Random

@testset "Random data: criterion ⟺ checkerboard LP, n=$n" for n in 2:(FULL ? 4 : 3)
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
