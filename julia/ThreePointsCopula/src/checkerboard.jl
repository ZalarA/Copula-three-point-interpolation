# Checkerboard interpolants for concrete data (Lemmas lem:mass-copula and
# lem:data-polytope, eq. checker-copula).

"""
    (t, r) = grid(xs)

Grid nodes `t[i, 0:4]` (eq. positions, stored as `t[i, 1:5]`) and the position
matrix `r` (`n × 3`, eq. position-matrix) of the three points `xs`, ties broken by label.
"""
function grid(xs)
    n = length(xs[1])
    T = promote_type(eltype.(xs)...)
    t = zeros(T, n, 5)
    r = zeros(Int, n, 3)
    for i in 1:n
        π = sortperm([xs[p][i] for p in 1:3])   # stable: ties keep label order
        t[i, 5] = 1
        for j in 1:3
            t[i, j+1] = xs[π[j]][i]
            r[i, π[j]] = j
        end
    end
    return t, r
end

cells(n) = [reverse(a) for a in Iterators.product(ntuple(_ -> 1:4, n)...)][:]

"""
    (status, v) = checkerboard_masses(xs, q)

Decide exactly whether `ξ = A_{ΔR} m` has a solution `m ≥ 0`, `Σ m = 1` (Lemma
lem:data-polytope). Return `(:feasible, m)` with masses `m[a]` for the cells
`cells(n)` (lexicographic), or `(:infeasible, y)` with a verified Farkas
certificate. A feasible `m` is a basic solution of the `3n+4` equations, so at
most `3n+4` cells carry positive mass (Theorem 3.1).
"""
function checkerboard_masses(xs, q)
    n = length(xs[1])
    t, r = grid(xs)
    A = homogenize(vertices(r))          # rows: 3n widths, 3 values, total mass
    b = Rational{BigInt}[[t[i, j+1] - t[i, j] for i in 1:n for j in 1:3]; q; 1]
    status, v = exact_feasibility(A, b)
    status == :feasible ? check_feasible(A, b, v) || error("invalid masses") :
                          check_infeasible(A, b, v) || error("invalid certificate")
    return status, v
end

"""
    C = checkerboard_copula(xs, m)

The checkerboard copula of eq. (checker-copula) for the grid of
`xs` and cell masses `m` (in the order `cells(n)`).
"""
function checkerboard_copula(xs, m)
    n = length(xs[1])
    t, _ = grid(xs)
    ℓ(s, e, z) = min(1, max(0, (z - s) / (e - s)))
    function C(z)
        total = zero(eltype(m))
        for (a, ma) in zip(cells(n), m)
            iszero(ma) && continue
            any(t[i, a[i]+1] == t[i, a[i]] for i in 1:n) && error("mass on a null cell")
            total += ma * prod(ℓ(t[i, a[i]], t[i, a[i]+1], z[i]) for i in 1:n)
        end
        return total
    end
    return C
end
