# Independent Julia verification

`ThreePointsCopula` independently re-verifies the computer-assisted claims of the
article. The Python supplement is a separate implementation, and this package
does not read its code, certificates or logs. The inequality families are built
again from the formulas in `TeX/multivariate_copulas_three_points_v2.tex`. Results
are compared only with the numbers printed in the manuscript.

## Run

From the repository root (Julia ≥ 1.11):

```sh
julia --project=julia/ThreePointsCopula -e "using Pkg; Pkg.instantiate()"
julia --project=julia/ThreePointsCopula -e "using Pkg; Pkg.test()"                          # about 1-2 min
julia --project=julia/ThreePointsCopula julia/ThreePointsCopula/scripts/verify_all.jl       # n = 2..6, about 45 min
julia --project=julia/ThreePointsCopula julia/ThreePointsCopula/scripts/verify_all.jl 5     # selected dimensions only
```

`verify_all.jl` enumerates facets with cdd for n ≤ 5. For n = 6 it uses the
theorem's inequalities: after P_R = P_family is proven, the facets are the family
inequalities whose tight vertices have rank 3n+3. This takes about 20 s per type.
`--cdd` forces cdd for n = 6 as well (several hours). The n = 6 types run in
batches of fresh Julia processes, because long single runs crashed inside a
garbage-collector finalizer (an access violation, apparently in the cdd/GMP
bindings on Julia 1.13); a failed batch is retried once.

To include dimensions 4–6 and all six orders of `s` in the test suite, set
`TPC_FULL=1`.

## What is verified, and how

| Claim in the article | Method (`src/`) |
| --- | --- |
| 5, 10, 24, 42, 83 symmetry types with orbit sizes summing to 6ⁿ (n = 2..6) | enumeration of order matrices and their orbits (`orbits.jl`) |
| `P_R` has affine dimension 3n+3 | exact rational rank of the homogenized vertices (`data_polytope.jl`) |
| Facet counts per case, Tables `tab:counts`, `tab:counts-n2`…`n6`, totals table | exact vertex-to-facet conversion with cdd (CDDLib, GMP rationals). Every facet is rechecked (valid on all 4ⁿ vertices, tight set of rank 3n+3) and classified against the theorem's inequalities (`facets.jl`, `criterion.jl`) |
| Table `tab:extras` (trivariate additional facets) | the printed formulas are encoded in the tests and compared as primitive normals |
| Theorem 3.1 for each configuration, n = 2..6 | a second route that does not use the facets of `P_R`. Every theorem inequality is valid on all vertices, so `P_R ⊆ P_family`. All exact vertices of `P_family` are among the `v_a`, so `P_family ⊆ P_R` |
| Selected-coordinate projection lemma (67 / 87 / 18 / 1,893 for each order of s) | own encoding of (H1)–(H6), (R1)–(R6), (C1)–(C4) in grouped variables. `z` is eliminated by cdd block elimination, with no circuit enumeration. For every projected row, an exact simplex finds nonnegative multipliers. The identity ρ = Σ μ φ + μ₀ is then rechecked in exact arithmetic (`merging.jl`, `lp.jl`) |
| Examples in Sections 4.6, 6 and Appendix B | exact rational arithmetic. The mass problem of Lemma `lem:grid` is solved exactly. Feasible masses are checked through the checkerboard formula; infeasibility comes with a verified Farkas certificate (`checkerboard.jl`) |
| (sanity check, not part of the proof) | random rational data: closed-form criterion ⟺ exact LP feasibility, n = 2..4 |

Floating-point arithmetic is not used. The simplex code and cdd only *find*
solutions, multipliers and facet lists; every result is rechecked exactly.

Notation: the package's *order matrix* has as row `i` the labels sorted by
coordinate `i` (the article's order strings). `rank_matrix` converts it to the
article's rank matrix `r_{ip}`.
