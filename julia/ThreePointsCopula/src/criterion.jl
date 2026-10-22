# The inequalities of Theorem 3.1 (thm:three).
#
# `criterion_family(r)` writes them as linear inequalities in ξ for a fixed position
# matrix `r`, directly from the formulas (FH), (pair), (triple-upper) with U_{(a,b),c}
# of eq. (U), and (triple-lower) with L of eq. (L):
# every coordinate is x_i^p = t_{i, r_ip} = δ_{i1} + … + δ_{i, r_ip} (eq. points-by-delta), and every
# maximum, minimum of two coordinates and positive part is resolved by the ranks.
# Ties have zero band width, so the rank order is a valid weak order of the values.
# Minima over coordinates are expanded into one inequality per coordinate.
#
# `satisfies_criterion(x, q)` evaluates the same theorem for concrete points.

"""
    Inequality(family, label, normal)

A linear inequality `normal ⋅ (ξ, 1) ≥ 0` with a primitive integer normal.
`family` is one of `:grid`, `:frechet`, `:pair`, `:upper`, `:lower`.
"""
struct Inequality
    family::Symbol
    label::String
    normal::Vector{BigInt}
end

Inequality(family, label, normal::AbstractVector) =
    Inequality(family, label, primitive(normal))

const BASELINE = (:grid, :frechet, :pair)
isbaseline(ineq::Inequality) = ineq.family in BASELINE

"""
    ineqs = criterion_family(r)

All linear constituents of the inequalities of Theorem 3.1 together with the grid
inequalities `δ_ij ≥ 0`, for the position matrix `r` (`n × 3`). Zero normals (trivial
inequalities `0 ≥ 0`) are dropped; duplicates within a family are kept once.
"""
function criterion_family(r)
    n = size(r, 1)
    N = 3n + 4
    e(k) = (v = zeros(Int, N); v[k] = 1; v)
    one_ = e(const_index(n))
    q(p) = e(value_index(n, p))
    # x_i^p as an affine form in ξ
    x(i, p) = sum(e(width_index(i, j)) for j in 1:r[i, p])
    # the label with the larger (smaller) value in coordinate i
    hi(i, a, b) = r[i, a] > r[i, b] ? a : b
    lo(i, a, b) = r[i, a] > r[i, b] ? b : a
    # (x_i^a - x_i^c)_+ resolved by the ranks
    pos(i, a, c) = r[i, a] > r[i, c] ? x(i, a) - x(i, c) : zeros(Int, N)

    ineqs = Inequality[]
    add!(fam, label, y) = any(!iszero, y) && push!(ineqs, Inequality(fam, label, y))

    # grid: δ_ij ≥ 0 for j = 1..4, with δ_i4 = 1 - δ_i1 - δ_i2 - δ_i3
    for i in 1:n
        for j in 1:3
            add!(:grid, "δ[$i,$j] ≥ 0", e(width_index(i, j)))
        end
        add!(:grid, "δ[$i,4] ≥ 0", one_ - sum(e(width_index(i, j)) for j in 1:3))
    end

    # (FH): W_n(x^p) ≤ q_p ≤ M_n(x^p)
    for p in 1:3
        add!(:frechet, "q$p ≥ 0", q(p))
        add!(:frechet, "q$p ≥ Σ x^$p - n + 1",
             q(p) - sum(x(i, p) for i in 1:n) + (n - 1) * one_)
        for i in 1:n
            add!(:frechet, "q$p ≤ x[$i,$p]", x(i, p) - q(p))
        end
    end

    # (pair): q_a - q_b ≤ D(x^a, x^b)
    for a in 1:3, b in 1:3
        a == b && continue
        add!(:pair, "q$a - q$b ≤ D(x^$a, x^$b)",
             sum(pos(i, a, b) for i in 1:n) - q(a) + q(b))
    end

    # (triple-upper): q_a + q_b - q_c ≤ U_{(a,b),c} = min_k max(x_k^a, x_k^b) + Σ_i (min(x_i^a, x_i^b) - x_i^c)_+
    for (a, b, c) in ((2, 3, 1), (1, 3, 2), (1, 2, 3))
        leak = sum(pos(i, lo(i, a, b), c) for i in 1:n)
        for k in 1:n
            add!(:upper, "U[$a$b|$c] ≤ max(x[$k,$a], x[$k,$b]) + leak",
                 x(k, hi(k, a, b)) + leak - q(a) - q(b) + q(c))
        end
    end

    # (triple-lower): q_1 + q_2 + q_3 ≥ L = Σ_i (ℓ_i + h_i) - (2n - 2)
    lowest(i) = findfirst(==(1), r[i, :])
    highest(i) = findfirst(==(3), r[i, :])
    add!(:lower, "S ≥ B",
         q(1) + q(2) + q(3) - sum(x(i, lowest(i)) + x(i, highest(i)) for i in 1:n) +
         (2n - 2) * one_)

    return unique(ineq -> (ineq.family, ineq.normal), ineqs)
end

# --- the theorem for concrete data -------------------------------------------------

W(x) = max(0, sum(x) - length(x) + 1)
M(x) = minimum(x)
D(xa, xb) = sum(max.(xa .- xb, 0))
U(xa, xb, xc) = M(max.(xa, xb)) + sum(max.(min.(xa, xb) .- xc, 0))
function L(xs)
    n = length(xs[1])
    ℓ = min.(xs...)
    h = max.(xs...)
    return sum(ℓ .+ h) - (2n - 2)
end

"""
    ok = satisfies_criterion(xs, q)

Check the inequalities of Theorem 3.1 for the three points `xs = (x¹, x², x³)`
(vectors in `[0,1]^n`) and the values `q = (q₁, q₂, q₃)`. Use exact (rational)
input for an exact answer.
"""
function satisfies_criterion(xs, q)
    for p in 1:3
        W(xs[p]) <= q[p] <= M(xs[p]) || return false
    end
    for a in 1:3, b in 1:3
        a != b && (q[a] - q[b] <= D(xs[a], xs[b]) || return false)
    end
    for (a, b, c) in ((2, 3, 1), (1, 3, 2), (1, 2, 3))
        q[a] + q[b] - q[c] <= U(xs[a], xs[b], xs[c]) || return false
    end
    return sum(q) >= L(xs)
end
