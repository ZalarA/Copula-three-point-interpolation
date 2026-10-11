# A small exact phase-one simplex method in rational arithmetic.
#
# It is used only to *find* certificates; every certificate it returns is checked
# separately by `check_feasible` or `check_infeasible`, so correctness of the
# results never depends on this code.

"""
    (status, v) = exact_feasibility(A, b)

Decide whether `A x = b, x ≥ 0` has a solution, by the phase-one simplex method
with Bland's rule in exact rational arithmetic. Return `(:feasible, x)` with a
solution `x`, or `(:infeasible, y)` with a Farkas certificate `y` satisfying
`y' * A ≤ 0` and `y' * b > 0`. Computation is attempted with overflow-checked
`Rational{Int}` first and repeated with `Rational{BigInt}` on overflow.
"""
function exact_feasibility(A, b)
    status, v = try
        phase_one(Rational{Int}, A, b)
    catch err
        err isa OverflowError || rethrow()
        phase_one(Rational{BigInt}, A, b)
    end
    return status, Rational{BigInt}.(v)
end

function phase_one(::Type{R}, A, b) where {R}
    m, n = size(A)
    sgn = [b[i] < 0 ? -1 : 1 for i in 1:m]
    # tableau [A | I | b] with rows scaled so that b ≥ 0; row m+1 holds the
    # reduced costs of the phase-one objective (sum of the artificial variables)
    T = zeros(R, m + 1, n + m + 1)
    for i in 1:m
        for j in 1:n
            T[i, j] = sgn[i] * A[i, j]
        end
        T[i, n+i] = 1
        T[i, end] = sgn[i] * b[i]
    end
    for j in 1:n+m+1
        j in n+1:n+m && continue
        T[m+1, j] = -sum(T[i, j] for i in 1:m)
    end
    basis = collect(n+1:n+m)
    while true
        enter = findfirst(j -> T[m+1, j] < 0, 1:n+m)   # Bland: smallest index
        if enter === nothing
            if iszero(T[m+1, end])
                x = zeros(R, n)
                for (i, k) in enumerate(basis)
                    k <= n && (x[k] = T[i, end])
                end
                return (:feasible, x)
            end
            # simplex multipliers y_i = 1 - (reduced cost of artificial i);
            # y' * (scaled A) ≤ 0, y' * (scaled b) > 0; undo the row scaling
            return (:infeasible, [(1 - T[m+1, n+i]) * sgn[i] for i in 1:m])
        end
        leave, best = 0, zero(R)
        for i in 1:m
            T[i, enter] > 0 || continue
            ratio = T[i, end] / T[i, enter]
            # Bland: among ties leave the basic variable with the smallest index
            if leave == 0 || ratio < best || (ratio == best && basis[i] < basis[leave])
                leave, best = i, ratio
            end
        end
        pivot = T[leave, enter]
        for j in axes(T, 2)
            T[leave, j] /= pivot
        end
        for i in 1:m+1
            i == leave && continue
            f = T[i, enter]
            iszero(f) && continue
            for j in axes(T, 2)
                iszero(T[leave, j]) || (T[i, j] -= f * T[leave, j])
            end
        end
        basis[leave] = enter
    end
end

"Check exactly that `x ≥ 0` and `A x = b`."
check_feasible(A, b, x) = all(>=(0), x) && A * x == b

"Check exactly that `y' * A ≤ 0` and `y' * b > 0`, which proves `A x = b, x ≥ 0` infeasible."
check_infeasible(A, b, y) = all(<=(0), y' * A) && y' * b > 0
