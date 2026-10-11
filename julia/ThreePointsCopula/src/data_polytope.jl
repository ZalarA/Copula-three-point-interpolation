# The data polytope P_R of Section 5 (eq. general-vertices).
#
# Coordinates of ξ ∈ R^{3n+3}: δ_{i1}, δ_{i2}, δ_{i3} for i = 1..n, then q_1, q_2, q_3.
# Homogenized vectors have one more entry, the constant 1, at index 3n+4.
# An inequality is stored as its normal y, meaning y ⋅ (ξ, 1) ≥ 0.

"Index of the band width δ_{ij} (j = 1, 2, 3) in ξ."
width_index(i, j) = 3 * (i - 1) + j
"Index of the value q_p in ξ for dimension `n`."
value_index(n, p) = 3n + p
"Index of the constant entry of a homogenized vector for dimension `n`."
const_index(n) = 3n + 4

"""
    V = vertices(r)

Return the `4^n` vectors `v_a ∈ ℤ^{3n+3}` of eq. (general-vertices) for the rank
matrix `r` (`n × 3`), as the columns of the matrix `V`. The cells
`a ∈ {1,2,3,4}^n` are listed in lexicographic order.
"""
function vertices(r)
    n = size(r, 1)
    V = zeros(Int, 3n + 3, 4^n)
    for (col, a) in enumerate(Iterators.product(ntuple(_ -> 1:4, n)...))
        # Iterators.product varies the first index fastest; reverse for lexicographic order
        a = reverse(a)
        for i in 1:n
            a[i] <= 3 && (V[width_index(i, a[i]), col] = 1)
        end
        for p in 1:3
            V[value_index(n, p), col] = all(a[i] <= r[i, p] for i in 1:n)
        end
    end
    return V
end

"Homogenize the columns of `V` by appending a row of ones."
homogenize(V) = vcat(V, ones(Int, 1, size(V, 2)))

"""
    k = exact_rank(A)

Rank of the integer or rational matrix `A`, computed by Gaussian elimination in
exact rational arithmetic.
"""
function exact_rank(A)
    M = Matrix{Rational{BigInt}}(A)
    m, n = size(M)
    rank = 0
    for col in 1:n
        pivot = findfirst(i -> !iszero(M[i, col]), rank+1:m)
        pivot === nothing && continue
        pivot += rank
        rank += 1
        M[rank, :], M[pivot, :] = M[pivot, :], M[rank, :]
        for i in rank+1:m
            iszero(M[i, col]) && continue
            M[i, :] .-= (M[i, col] / M[rank, col]) .* M[rank, :]
        end
        rank == m && break
    end
    return rank
end

"""
    k = rank_mod_p(A, p = 2^31 - 1)

Rank of the integer matrix `A` over the field ℤ/pℤ. It never exceeds the rank of
`A` over ℚ (a nonzero minor modulo `p` is a nonzero integer minor).
"""
function rank_mod_p(A, p = 2^31 - 1)
    M = mod.(Int.(A), p)
    m, n = size(M)
    rank = 0
    for col in 1:n
        pivot = findfirst(i -> M[i, col] != 0, rank+1:m)
        pivot === nothing && continue
        pivot += rank
        rank += 1
        for j in col:n
            M[rank, j], M[pivot, j] = M[pivot, j], M[rank, j]
        end
        inv = invmod(M[rank, col], p)
        for i in rank+1:m
            f = mul_mod(M[i, col], inv, p)
            f == 0 && continue
            for j in col:n
                M[i, j] = mod(M[i, j] - mul_mod(f, M[rank, j], p), p)
            end
        end
        rank == m && break
    end
    return rank
end

mul_mod(a, b, p) = Int(widemul(a, b) % p)

"""
    rank_at_least(A, k)

Decide exactly whether the integer matrix `A` has rank at least `k` over ℚ. The
modular rank is a lower bound and usually settles it; otherwise the rational rank
is computed.
"""
rank_at_least(A, k) = rank_mod_p(A) >= k || exact_rank(A) >= k

"""
    y = primitive(v)

Scale the rational or integer vector `v` by a positive number to a vector of
coprime integers. The sign of every entry is preserved.
"""
function primitive(v)
    v = Rational{BigInt}.(v)
    all(iszero, v) && return zeros(BigInt, length(v))
    l = lcm(denominator.(v))
    w = numerator.(v .* l)
    return w .÷ gcd(w)
end
