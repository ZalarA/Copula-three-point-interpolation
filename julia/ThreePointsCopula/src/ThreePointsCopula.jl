module ThreePointsCopula

export orbit

"""
    order_matrix_orbits(d, k)

Generates all possible classes/orbits of order matrices for a given dimension `d` and number of points `k`.
An order matrix is a `d x k` matrix describing order of coordinates of `k` points in `d`-dimensional Euclidian space.
If `\$x^{(r_1)}_i \\le x^{(r_2)}\\ldots \\le x^{(r_k)}\$`  then `\$ [r_1, r_2,\\ldots, r_k]\$` is the
`i-`th row of the order matrix. The orbit correspond to permutations of rows and columns of the 
the order matrix. 
"""
function order_matrix_orbits(d, k)
    R = zeros(Int, d, k)
    for i in 1:d
        R[i, :] = 1:k
    end
    orbit_n = orbit(R)
    orbits = Set{Set{Matrix{Int}}}()
    while orbit_n !== nothing
        push!(orbits, orbit_n)
        orbit_n = next_orbit(orbit_n)
    end
    return orbits
end

"""
    orbit_n = next_orbit(orbit)

Generate orbit of order matrices that has the canonical 
"""
function next_orbit(orbit)
    mr = min_representative(orbit)
    R = mr
    while R !== nothing
        R = next_order_matrix(R)
        if R === nothing
            return nothing
        end
        if (R ∈ orbit)
            continue
        end
        orbit_n = ThreePointsCopula.orbit(R)
        mr_n = min_representative(orbit_n)
        if vec(mr_n') > vec(mr')
           return orbit_n
        end
    end
    nothing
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
end 
# module ThreePointsCopula
