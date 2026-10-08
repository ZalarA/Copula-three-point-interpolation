module ThreePointsCopula

"""
    order_orbits(d, k)

Generates all possible classes/orbits of order matrices for a given dimension `d` and number of points `k`.
An order matrix is a `d x k` matrix describing order of coordinates of `k` points in `d`-dimensional Euclidian space.
If `\$x^{(r_1)}_i \\le x^{(r_2)}\\ldots \\le x^{(r_k)}\$`  then `\$ [r_1, r_2,\\ldots, r_k]\$` is the
`i-`th row of the order matrix. The orbit correspond to permutations of rows and columns of the 
the order matrix. 
"""
function order_orbits(d, k)
end

end # module ThreePointsCopula
