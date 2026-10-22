# The data polytope P_R = conv{v^(a)} of Subsection 2.3 (eqs. general-vertices and
# polytope, Lemma lem:data-polytope) for k = 3 points in dimension n (d in the article).
#
# Coordinates of ξ ∈ R^{3n+3} (eq. z): δ_{i1}, δ_{i2}, δ_{i3} for i = 1..n, then q_1, q_2, q_3.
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

Return the `4^n` vectors `v^(a) ∈ ℤ^{3n+3}` of eq. (general-vertices) for the
position matrix `r` (`n × 3`), as the columns of the matrix `V = A_{ΔR}`: rows
`(A_Δ)_{(i,j),a} = 1{a_i = j}` (j = 1, 2, 3) and `(A_R)_{p,a} = ∏_i 1{a_i ≤ r_ip}`.
The cells `a ∈ {1,2,3,4}^n` are listed in lexicographic order.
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

Rank of the integer or rational matrix `A` over ℚ, computed exactly by Nemo (FLINT).
"""
exact_rank(A::AbstractMatrix{<:Integer}) = Nemo.rank(Nemo.matrix(Nemo.ZZ, A))
exact_rank(A::AbstractMatrix) = Nemo.rank(Nemo.matrix(Nemo.QQ, Rational{BigInt}.(A)))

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
