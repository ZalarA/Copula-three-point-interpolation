# The coordinate-merging lemma (Lemma 4.1, lem:merge), in the weighted form with
# arbitrary nonnegative aggregate band widths T_{τ,k} for the remaining columns.
#
# Variables (40 entries of every affine form):
#   1:3    widths of u (u^1 ≤ u^2 ≤ u^3);  4:6  widths of v;  7:9  widths of s
#          (in the order of s); the fourth width is one minus the first three,
#   10:33  the four aggregate band widths T_{τ,1..4} for each of the six orders τ
#          of the remaining columns y_j (orders as `PERMS3`), T[τ, j] at 9 + 4(τ - 1) + j,
#   34:36  q_1, q_2, q_3,
#   37     the constant 1,
#   38:40  z^1, z^2, z^3 (the merged column, the unknowns to eliminate).
#
# A column is described by its value at each label (an affine form), its ranks and
# its weight (1 for a single column, the sum of band totals for a group).

const PERMS3 = let ps = Vector{Int}[], p = [1, 2, 3]
    while p !== nothing
        push!(ps, p)
        p = next_per(p)
    end
    ps
end

const NMERGE = 40
const MCONST = 37
mvar(k) = (v = zeros(Int, NMERGE); v[k] = 1; v)
mq(p) = mvar(33 + p)
mz(p) = mvar(37 + p)
const MONE = mvar(MCONST)

struct Column
    value::Vector{Vector{Int}}   # value at labels 1, 2, 3
    rank::Vector{Int}            # rank of labels 1, 2, 3
    weight::Vector{Int}          # affine form of the weight
end

"A single column with order `order` whose three free widths are variables `first:first+2`."
function width_column(order, first)
    rank = rank_matrix(reshape(order, 1, 3))[1, :]
    Column([sum(mvar(first + j - 1) for j in 1:rank[p]) for p in 1:3], rank, MONE)
end

"The group I_τ of remaining columns with order `PERMS3[τ]`, given by its aggregate band widths."
function group_column(τ)
    T(j) = mvar(9 + 4 * (τ - 1) + j)
    rank = rank_matrix(reshape(PERMS3[τ], 1, 3))[1, :]
    Column([sum(T(j) for j in 1:rank[p]) for p in 1:3], rank, sum(T(j) for j in 1:4))
end

"The merged column z with order 123."
merged_column() = Column([mz(p) for p in 1:3], [1, 2, 3], MONE)

pospart(c::Column, a, b) = c.rank[a] > c.rank[b] ? c.value[a] - c.value[b] : zeros(Int, NMERGE)
higher(c::Column, a, b) = c.rank[a] > c.rank[b] ? a : b
lower_(c::Column, a, b) = c.rank[a] > c.rank[b] ? b : a

"""
    rows = three_point_rows(cols, val, selected; triple = true)

The inequalities of Theorem 3.1 as rows `y ⋅ (variables) ≥ 0` for the columns
`cols` and prescribed values `val(p)`, with one-point upper bounds and the
constituents of the outer minimum in (triple-upper) only for the columns in
`selected` (indices into `cols`). Every summed term is weighted by the column
weight. With `triple = false` only (FH) and (pair) are returned.
"""
function three_point_rows(cols, val, selected; triple = true)
    rows = Vector{Int}[]
    total = sum(c.weight for c in cols)
    for p in 1:3
        push!(rows, val(p))                                                 # (1)
        push!(rows, val(p) - MONE + total - sum(c.value[p] for c in cols))  # (2)
        for k in selected
            push!(rows, cols[k].value[p] - val(p))                          # (3)
        end
    end
    for a in 1:3, b in 1:3                                                  # (4)
        a != b && push!(rows, sum(pospart(c, a, b) for c in cols) - val(a) + val(b))
    end
    triple || return rows
    for (a, b, c) in ((2, 3, 1), (1, 3, 2), (1, 2, 3))                      # (5)
        leak = sum(pospart(col, lower_(col, a, b), c) for col in cols)
        for k in selected
            push!(rows, cols[k].value[higher(cols[k], a, b)] + leak - val(a) - val(b) + val(c))
        end
    end
    lowest(c) = findfirst(==(1), c.rank)
    highest(c) = findfirst(==(3), c.rank)
    push!(rows, sum(val(p) for p in 1:3) -                                  # (6)
                sum(c.value[lowest(c)] + c.value[highest(c)] for c in cols) +
                2 * total - 2 * MONE)
    return rows
end

"The 36 ordered-grid rows: nonnegative band widths of u, v, s and T_{τ,k} ≥ 0."
function grid_rows()
    rows = Vector{Int}[]
    for first in (1, 4, 7)
        append!(rows, [mvar(first + j) for j in 0:2])
        push!(rows, MONE - sum(mvar(first + j) for j in 0:2))
    end
    append!(rows, [mvar(k) for k in 10:33])
    return rows
end

u_column() = width_column([1, 2, 3], 1)
v_column() = width_column([1, 2, 3], 4)
s_column(sorder) = width_column(sorder, 7)

"""
    H = merge_hypotheses(sorder)

The 67 hypotheses φ_ℓ ≥ 0 of eq. (identity) for the order `sorder` of `s`: the
conditions of Theorem 3.1 for (u, v, s, y_1, …, y_r), with one-point upper bounds
and outer-minimum constituents for u, v, s only, and the ordered-grid rows.
"""
function merge_hypotheses(sorder)
    cols = [u_column(), v_column(), s_column(sorder), (group_column(τ) for τ in 1:6)...]
    unique([grid_rows(); three_point_rows(cols, mq, 1:3)])
end

"""
    C = merge_conclusion(sorder)

The augmented selected system of the proof of Lemma 4.1 for the order `sorder`
of `s`: the conditions of Theorem 3.1 for the reduced columns (z, s, y_1, …, y_r)
with one-point upper bounds and outer-minimum constituents for z and s, the
bivariate conditions (C1)–(C2) for z at (u, v), the bound `z³ ≤ 1` and the
ordered-grid rows.
"""
function merge_conclusion(sorder)
    reduced = [merged_column(), s_column(sorder), (group_column(τ) for τ in 1:6)...]
    bivariate = [u_column(), v_column()]
    rows = [grid_rows(); three_point_rows(reduced, mq, 1:2);
            three_point_rows(bivariate, mz, 1:2; triple = false); [MONE - mz(3)]]
    return unique(filter(r -> any(!iszero, r), rows))
end

"""
    ρs = project_out_z(C)

Eliminate `z` from the rows `C` by exact block elimination (cdd) and return the
projected rows as primitive integer vectors of length 37 (the last entry is the
constant).
"""
function project_out_z(C)
    # row y means y[1:36] ⋅ P + y[37] + y[38:40] ⋅ z ≥ 0, i.e. -y[[1:36; 38:40]] ⋅ x ≤ y[37]
    keep = [1:36; 38:40]
    hs = [HalfSpace(-Rational{BigInt}.(y[keep]), Rational{BigInt}(y[MCONST])) for y in C]
    Q = polyhedron(hrep(hs), EXACT)
    proj = eliminate(Q, 37:39, BlockElimination())
    ρs = Vector{BigInt}[]
    for h in halfspaces(proj)
        push!(ρs, primitive(vcat(-h.a, h.β)))
    end
    for h in hyperplanes(proj)
        push!(ρs, primitive(vcat(-h.a, h.β)), primitive(vcat(h.a, -h.β)))
    end
    return unique(filter(ρ -> any(!iszero, ρ), ρs))
end

"""
    μ = implication_certificate(ρ, H)

Find rational `μ ≥ 0` with `ρ = Σ_ℓ μ_ℓ H_ℓ + μ_0 ⋅ (constant 1)` (all 37 entries),
which proves that the hypotheses `H_ℓ ≥ 0` imply `ρ ≥ 0`. Return `nothing` if no
such identity exists. The last entry of `μ` is the multiplier `μ_0` of `1 ≥ 0`.
"""
function implication_certificate(ρ, H)
    Φ = hcat((h[1:MCONST] for h in H)..., mvar(MCONST)[1:MCONST])
    status, μ = exact_feasibility(Φ, ρ)
    status == :feasible || return nothing
    check_feasible(Φ, ρ, μ) || error("simplex returned an invalid solution")
    return μ
end

"""
    result = verify_merging(sorder)

Verify Lemma 4.1 for one order of `s`: every inequality (projected) of the
projection of the augmented selected system onto the data variables is a
nonnegative combination (identity) of the hypotheses. Each combination is
rechecked exactly. Returns the counts of hypotheses, rows of the augmented
system, distinct nonzero z-directions, projected rows, and certified rows.
"""
function verify_merging(sorder)
    H = merge_hypotheses(sorder)
    all(h -> iszero(h[38:40]), H) || error("hypotheses must not contain z")
    C = merge_conclusion(sorder)
    ρs = project_out_z(C)
    certified = count(ρ -> implication_certificate(ρ, H) !== nothing, ρs)
    directions = unique(filter(b -> any(!iszero, b), [c[38:40] for c in C]))
    return (hypotheses = length(H), conclusion = length(C),
            directions = length(directions), projected = length(ρs),
            certified = certified)
end
