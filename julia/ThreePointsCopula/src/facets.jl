# Facets of the data polytopes P_R (Section 5, Subsections sec:dimension-three to
# app:tables-n6), and the independent polytope identity P_R = {ξ : criterion_family(r)}
# (Theorem 3.1, thm:three, for the given order configuration).

const EXACT = CDDLib.Library(:exact)

"""
    Y = facet_normals(r)

Primitive integer normals `y` of all facets `y ⋅ (ξ, 1) ≥ 0` of `P_R`, computed by
the exact vertex-to-facet conversion of cdd, sorted lexicographically.
"""
function facet_normals(r)
    V = vertices(r)
    pts = [Rational{BigInt}.(V[:, k]) for k in axes(V, 2)]
    P = polyhedron(vrep(pts), EXACT)
    isempty(hyperplanes(P)) ||
        error("P_R is not full-dimensional for r = $r")
    Y = [primitive(vcat(-h.a, h.β)) for h in halfspaces(P)]
    return sort!(unique(Y))
end

"""
    check_facets(r, Y)

Verify, without trusting the conversion, that every `y ∈ Y` is valid on all
vertices of `P_R` and that the vertices where it is tight span an affine
hyperplane (rank `3n+3` of the tight homogenized vertices). Throw on failure.
"""
function check_facets(r, Y)
    n = size(r, 1)
    H = homogenize(vertices(r))
    allunique(Y) || error("duplicate facet normals")
    for y in Y
        s = y' * H
        all(>=(0), s) || error("invalid inequality $y")
        # tight vertices are orthogonal to y ≠ 0, so their rank is at most 3n+3
        exact_rank(H[:, vec(s) .== 0]) == 3n + 3 || error("$y is not a facet")
    end
    return true
end

"""
    classify(Y, family)

Assign each facet normal in `Y` to the first family among `:grid, :frechet, :pair,
:upper, :lower` that contains it. Facets not in the family are `:unknown`.
Return a vector of `(normal, family, labels)` named tuples.
"""
function classify(Y, family)
    order = (:grid, :frechet, :pair, :upper, :lower)
    map(Y) do y
        matches = [f for f in family if f.normal == y]
        fams = [f.family for f in matches]
        fam = something(findfirst(in(fams), order) |> (k -> k === nothing ? nothing : order[k]), :unknown)
        (normal = y, family = fam, labels = [f.label for f in matches])
    end
end

"""
    Y = facet_normals_from_family(r)

Facet normals of `P_R` obtained from the theorem's inequalities: once
`family_equals_polytope(r)` holds, every facet of `P_R` occurs in
`criterion_family(r)`, so the facets are exactly the family inequalities whose
tight vertices have rank `3n+3`. A second route to the facets, independent of
the vertex-to-facet conversion.
"""
function facet_normals_from_family(r)
    family_equals_polytope(r) || error("P_R ≠ P_family for r = $r")
    n = size(r, 1)
    H = homogenize(vertices(r))
    Y = unique(f.normal for f in criterion_family(r))
    return sort!(filter(y -> exact_rank(H[:, vec(y' * H) .== 0]) == 3n + 3, Y))
end

"""
    counts = facet_counts(r; method = :cdd)

Enumerate and verify the facets of `P_R` for the rank matrix `r` and count them in
the categories of Tables tab:counts and tab:counts-n4..n6: total, baseline
(δ_ij ≥ 0, (FH), (pair)) and additional facets, split into upper and lower ones, plus facets outside the theorem (`unknown`,
which must be zero). `method` is `:cdd` (vertex-to-facet conversion) or `:family`
(`facet_normals_from_family`).
"""
function facet_counts(r; method = :cdd)
    Y = method == :cdd ? facet_normals(r) : facet_normals_from_family(r)
    check_facets(r, Y)
    cls = classify(Y, criterion_family(r))
    c(f) = count(x -> x.family == f, cls)
    return (facets = length(Y),
            baseline = count(x -> x.family in BASELINE, cls),
            upper = c(:upper), lower = c(:lower), unknown = c(:unknown),
            classified = cls)
end

"""
    family_equals_polytope(r)

Prove `P_R = P_family` for the rank matrix `r` without using the facets of `P_R`:
(i) every inequality of `criterion_family(r)` is nonnegative on every vertex
`v_a`, so `P_R ⊆ P_family`; (ii) the exact vertices of the bounded polyhedron
`P_family` are all among the `v_a`, so `P_family ⊆ P_R`.
"""
function family_equals_polytope(r)
    n = size(r, 1)
    V = vertices(r)
    H = homogenize(V)
    family = criterion_family(r)
    for f in family
        all(>=(0), f.normal' * H) || return false
    end
    # y ⋅ (ξ, 1) ≥ 0  ⟺  (-y[1:end-1]) ⋅ ξ ≤ y[end]
    hs = [HalfSpace(-Rational{BigInt}.(f.normal[1:end-1]), Rational{BigInt}(f.normal[end]))
          for f in family]
    Pf = polyhedron(hrep(hs), EXACT)
    (isempty(rays(Pf)) && isempty(lines(Pf))) || return false
    vset = Set(Rational{BigInt}.(V[:, k]) for k in axes(V, 2))
    return all(p -> Rational{BigInt}.(collect(p)) in vset, points(Pf))
end

"The TeX sum of the nonzero terms `(coefficient, symbol)`; `\"0\"` if there are none."
function tex_sum(terms)
    s = ""
    for (c, x) in terms
        iszero(c) && continue
        mag = abs(c) == 1 && !isempty(x) ? "" : string(abs(c))
        s *= (c < 0 ? "-" : isempty(s) ? "" : "+") * mag * x
    end
    return isempty(s) ? "0" : s
end

"""
    s = tex_inequality(n, y)

The facet `y ⋅ (ξ, 1) ≥ 0` as a TeX inequality with the values `q_p` on the left
and the band widths `δ_ij` and the constant on the right, e.g.
`"q_2+q_3-q_1\\leq \\delta_{11}+2\\delta_{12}+…"`. Inequalities whose `q`
coefficients have a negative sum (the upper bounds) are written with `\\leq`,
the others with `\\geq`. Positive `q` terms are listed first.
"""
function tex_inequality(n, y)
    yq = [y[value_index(n, p)] for p in 1:3]
    sgn = sum(yq) < 0 ? -1 : 1
    qs = [(sgn * yq[p], "q_$p") for p in 1:3]
    qs = vcat(filter(t -> t[1] > 0, qs), filter(t -> t[1] < 0, qs))
    sub(i, j) = n < 10 ? "$i$j" : "$i,$j"
    rhs = [(-sgn * y[width_index(i, j)], "\\delta_{$(sub(i, j))}") for i in 1:n for j in 1:3]
    push!(rhs, (-sgn * y[const_index(n)], ""))
    return tex_sum(qs) * (sgn < 0 ? "\\leq " : "\\geq ") * tex_sum(rhs)
end

"""
    summary = facet_summary(s; method = :cdd)

Orbit size, facet counts and additional facets of `P_R` for the coordinate orders
`s`, given as an order string such as `"(123,132,213)"`, a vector of order strings
or an order matrix. Return a named tuple with the fields

- `orders`: the order string of `s`; `representative`: the canonical
  (lexicographically smallest) member of its orbit,
- `orbit`: the orbit size; `facets`, `baseline`, `additional`: the facet counts of
  Tables tab:counts and tab:counts-n4..n6; `unknown`: how many of the additional
  facets are not among the theorem's inequalities (zero for a correct theorem),
- `additional_facets`: the non-baseline facets as TeX inequalities in `δ_ij` and
  `q_p` (`tex_inequality`), in the labelling of `s`, not of the representative.
"""
facet_summary(s::Union{AbstractString, AbstractVector{<:AbstractString}}; method = :cdd) =
    facet_summary(order_matrix(s); method)
function facet_summary(R::AbstractMatrix{<:Integer}; method = :cdd)
    n = size(R, 1)
    o = orbit(R)
    c = facet_counts(rank_matrix(R); method)
    extras = [x.normal for x in c.classified if x.family ∉ BASELINE]
    return (orders = order_string(R), representative = order_string(min_representative(o)),
            orbit = length(o), facets = c.facets, baseline = c.baseline,
            additional = length(extras), unknown = c.unknown,
            additional_facets = [tex_inequality(n, y) for y in extras])
end
