# Exact linear feasibility problems, solved by cdd's LP solver in GMP rational
# arithmetic (CDDLib through MathOptInterface).
#
# cdd is used only to *find* solutions; every solution it returns is checked
# separately by `check_feasible` or `check_infeasible`, so correctness of the
# results never depends on the solver.

const QQ = Rational{BigInt}

"""
    x = cdd_point(A, b, C, d)

A point `x` of `{x : A x = b, C x ≤ d}` found by cdd's exact LP solver, or
`nothing` if cdd reports the system infeasible.
"""
function cdd_point(A, b, C, d)
    opt = CDDLib.Optimizer{QQ}()
    x = MOI.add_variables(opt, size(A, 2))
    row(M, i) = MOI.ScalarAffineFunction(
        [MOI.ScalarAffineTerm(QQ(M[i, j]), x[j]) for j in axes(M, 2) if !iszero(M[i, j])], zero(QQ))
    for i in axes(A, 1)
        MOI.add_constraint(opt, row(A, i), MOI.EqualTo(QQ(b[i])))
    end
    for i in axes(C, 1)
        MOI.add_constraint(opt, row(C, i), MOI.LessThan(QQ(d[i])))
    end
    MOI.optimize!(opt)
    status = MOI.get(opt, MOI.TerminationStatus())
    status == MOI.OPTIMAL || return nothing
    return MOI.get.(opt, MOI.VariablePrimal(), x)
end

"""
    (status, v) = exact_feasibility(A, b)

Decide whether `A x = b, x ≥ 0` has a solution. Return `(:feasible, x)` with a
solution `x`, or `(:infeasible, y)` with a Farkas certificate `y` satisfying
`y' * A ≤ 0` and `y' * b = 1`. Both are found with cdd's exact LP solver and
checked exactly.
"""
function exact_feasibility(A, b)
    m, n = size(A)
    x = cdd_point(A, b, [-Int(i == j) for i in 1:n, j in 1:n], zeros(Int, n))
    if x !== nothing
        check_feasible(A, b, x) || error("cdd returned an invalid solution")
        return :feasible, x
    end
    # Farkas alternative: y' * A ≤ 0, y' * b = 1
    y = cdd_point(reshape(b, 1, m), [1], transpose(A), zeros(Int, n))
    y === nothing && error("cdd reports both A x = b, x ≥ 0 and its Farkas alternative infeasible")
    check_infeasible(A, b, y) || error("cdd returned an invalid Farkas certificate")
    return :infeasible, y
end

"Check exactly that `x ≥ 0` and `A x = b`."
check_feasible(A, b, x) = all(>=(0), x) && A * x == b

"Check exactly that `y' * A ≤ 0` and `y' * b > 0`, which proves `A x = b, x ≥ 0` infeasible."
check_infeasible(A, b, y) = all(<=(0), y' * A) && y' * b > 0
