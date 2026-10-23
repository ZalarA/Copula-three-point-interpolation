"""
    order_matrix_orbits(d, k)

Generates all possible classes/orbits of order matrices for a given dimension `d` and number of points `k`.
An order matrix is a `d x k` matrix describing order of coordinates of `k` points in `d`-dimensional Euclidian space.
If `\$x^{(r_1)}_i \\le x^{(r_2)}\\ldots \\le x^{(r_k)}\$`  then `\$ [r_1, r_2,\\ldots, r_k]\$` is the
`i-`th row of the order matrix. The orbit correspond to permutations of rows and columns of the 
the order matrix. 
"""
function order_matrix_orbits(d::Int, k::Int)
    R = zeros(Int, d, k)
    for i in 1:d
        R[i, :] = collect(1:k)
    end
    orbit_n = orbit(R)
    orbits = [orbit_n]
    all_matrices = copy(orbit_n)
    while R !== nothing
        while R ∈ all_matrices
            R = next_order_matrix(R)
            if R === nothing
                return orbits
            end
        end
        orbit_n = ThreePointsCopula.orbit(R)
        union!(all_matrices, orbit_n)
        push!(orbits, orbit_n)
    end
    return orbits
end

"""
    R = min_representative(orbit)

Find the minimal representative in the given orbit
"""
function min_representative(orbit)
    argmin(R->vec(R'), orbit)
end

"""
    list = orbit(R)

Generate the orbit of the order matrix `R` given by acting of the product of symmetric 
groups by permuting row and columns of `R`.
"""
function orbit(R)
    d, k = size(R)
    seen = Set{Matrix{Int}}()

    σ = collect(1:k)
    while σ !== nothing
        relabeled = σ[R]                  # relabel the points: entry R[i,j] -> σ[R[i,j]]
        ρ = collect(1:d)
        while ρ !== nothing
            push!(seen, relabeled[ρ, :])  # permute the rows (coordinates)
            ρ = next_per(ρ)
        end
        σ = next_per(σ)
    end

    return seen
end

"""
    R_n = next_order_matrix(R)

Find the first order matrix after `R` in lexicographic order. The order matrix has permutation vectors as rows.
Return `nothing` if it is the last matrix.
"""
function next_order_matrix(R)
    R = copy(R)
    d, k = size(R)
    for i in d:-1:1
        p = next_per(R[i, :])
        if p !== nothing
            R[i, :] = p
            return R
        else
            # reset permutations in later rows to identity
            R[i, :] = collect(1:k)
        end
    end
   return nothing 
end

"""
    p_n = next_per(p)

Finds the next permutation vector in lexicographical order. If `p` is the largest permutation Vector
returns `nothing`. Permutation vector of dimension `d` is a vector with numbers from 1 to d
in any order.
"""
function next_per(p)
     d = length(p)
     q = collect(p)  # copy, so the input is never mutated
 
     # 1. find the largest i with q[i] < q[i+1]
     i = d - 1
     while i >= 1 && q[i] >= q[i+1]
         i -= 1
     end
     i == 0 && return nothing  # q is non-increasing: the last permutation
 
     # 2. find the largest j > i with q[j] > q[i]
     j = d
     while q[j] <= q[i]
         j -= 1
     end
 
     # 3. swap, then reverse the suffix after position i
     q[i], q[j] = q[j], q[i]
     reverse!(view(q, i+1:d))
     return q
end
"""
    permutations = all_per(n)

Calculate all permutation vectors for given natural number `n`.
"""
function all_per(n)
    ps = Vector{Int}[]
    p = collect(1:n)
    while p !== nothing
        push!(ps, p)
        p = next_per(p)
    end
    ps
end

"""
    r = rank_matrix(R)

Convert the order matrix `R` (row `i` lists the point labels in nondecreasing order
of coordinate `i`) to the rank matrix `r` of the article, where `r[i, p]` is the
position of label `p` in coordinate `i`, i.e. `r[i, R[i, j]] = j`.
"""
function rank_matrix(R)
    r = similar(R)
    for i in axes(R, 1), j in axes(R, 2)
        r[i, R[i, j]] = j
    end
    return r
end

"Alias of `rank_matrix`: the position matrix `R = [r_ip]` of eq. (position-matrix)."
const position_matrix = rank_matrix

"""
    distinct_orders(R)

Whether the rows (coordinate order strings) of the order matrix `R` are pairwise
distinct. Only such configurations need a direct facet computation (Section 5).
"""
distinct_orders(R) = allunique(eachrow(R))

"""
    orbits = distinct_order_orbits(d)

The orbits of `d × 3` order matrices with pairwise distinct order strings, sorted
by their lexicographically smallest member (the canonical representative). The
case numbers of Tables tab:counts and tab:counts-n4..n6 follow this order.
"""
distinct_order_orbits(d) =
    sort!(filter(o -> distinct_orders(first(o)), order_matrix_orbits(d, 3)),
          by = o -> vec(min_representative(o)'))

"""
    s = order_string(R)

Coordinate orders of the order matrix `R` as a matrix literal, one order per
row, for example `"[1 2 3; 1 2 3; 1 3 2]"` for the article's `(123,123,132)`.
The labels are separated, so labels with several digits are unambiguous.
"""
order_string(R) = "[" * join((join(R[i, :], " ") for i in axes(R, 1)), "; ") * "]"

"Check if the string row is a permutation"
is_per(row) = sort(row) == collect(1:length(row))

"""
    rows = parse_orders(s)

Parse the coordinate orders `s` into a vector of label vectors, one per
coordinate. `s` is a string with the orders separated by `;` and the labels
within an order by spaces or commas, such as `"[1 2 3; 1 3 2; 2 1 3]"` (the
format of `order_string`) or `"1,2,3; 1,3,2; 2,1,3"`, or a vector of such orders,
such as `["1 2 3", "1 3 2", "2 1 3"]`.
"""
parse_orders(s::AbstractString) = parse_orders(split(strip(s, ['[', ']', ' ']), ';'))
parse_orders(s::AbstractVector{<:AbstractString}) =
    [parse.(Int, split(strip(w), r"[\s,]+")) for w in s]

"""
    R = order_matrix(rows)

The order matrix with the coordinate orders `rows` (vectors of labels) as its
rows. Every row must be a permutation of the same length. For a string `s`,
`order_matrix(s) = order_matrix(parse_orders(s))` is the inverse of `order_string`.
"""
function order_matrix(rows::AbstractVector{<:AbstractVector{<:Integer}})
    all(is_per, rows) || error("$rows is not a list of permutations")
    allequal(length, rows) || error("orders of different lengths in $rows")
    return permutedims(reduce(hcat, rows))
end
order_matrix(s::Union{AbstractString, AbstractVector{<:AbstractString}}) = order_matrix(parse_orders(s))
