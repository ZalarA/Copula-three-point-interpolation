# Independent Julia verification

`ThreePointsCopula` independently re-verifies the computer-assisted claims of the
article. The Python supplement is a separate implementation, and this package
does not read its code, certificates or logs. The inequality families are built
again from the formulas in `TeX/Manuscript.tex`. Results are compared only with
the numbers and formulas printed in the manuscript; the tables of Section 5 are
parsed directly from the `.tex` file (`test/tex_tables.jl`).

Established libraries do the numerical work: CDDLib (cdd with GMP rationals)
handles facet enumeration, vertex enumeration, block elimination and linear
programs, and Nemo (FLINT) computes exact ranks.

## Run

From the repository root (Julia ≥ 1.11):

```sh
julia --project=julia/ThreePointsCopula -e "using Pkg; Pkg.instantiate()"
julia --project=julia/ThreePointsCopula -e "using Pkg; Pkg.test()"                     # d = 3..5, one order of s
julia --project=julia/ThreePointsCopula julia/ThreePointsCopula/scripts/verify_all.jl  # d = 3..6, all six orders of s
julia --project=julia/ThreePointsCopula julia/ThreePointsCopula/scripts/verify_all.jl 4 5   # selected dimensions only
```

To include dimension 6, all six orders of `s` and the random n = 4 sanity check
in the test suite, set `TPC_FULL=1`.

## What is verified, and how

| Claim in the article | Method (`src/`) |
| --- | --- |
| Sufficiency is reduced to configurations with pairwise distinct order strings: 216 triplets in d = 3, of which 120 are distinct. There are 4, 4, 1, 1 symmetry types in d = 3..6, with orbit sizes summing to (6)_d = 120, 360, 720, 720 | enumeration of order matrices and their orbits (`orbits.jl`) |
| Canonical representatives, case numbers and orbit sizes (example `(123,132,213)` with orbit size 36) | lexicographically smallest member of each orbit (`orbits.jl`) |
| `P_R` has affine dimension 3d+3 | exact rank of the homogenized vertices `v^(a)` with Nemo (`data_polytope.jl`) |
| Count rows of Tables `tab:counts`, `tab:counts-n4`…`n6`, and the totals in `tab:all-dimension-totals` | exact vertex-to-facet conversion with cdd. Every facet is rechecked: it is valid on all 4^d vertices and its tight set has rank 3d+3. Each facet is then classified against the theorem's inequalities (`facets.jl`, `criterion.jl`) |
| Additional facet inequalities of Tables `tab:extras`, `tab:extras-n4`…`n6` | the printed formulas are parsed into primitive normals (each displayed minimum gives one inequality per constituent) and compared with the computed non-baseline facets. The trivariate table is also typed into the tests by hand |
| Theorem 3.1 for each retained configuration | a second route that does not use the facets of `P_R`. Every theorem inequality is valid on all vertices, so `P_R ⊆ P_family`. cdd's vertex enumeration of `P_family` finds only vertices among the `v^(a)`, so `P_family ⊆ P_R` |
| d = 2: the four additional inequalities are redundant | every facet of all five bivariate types is a baseline inequality |
| Lemma 4.1 (coordinate merging): 67 hypotheses, 80 rows in the augmented system, and 536 projected inequalities for each order of s, all 6 × 536 = 3,216 certified | own encoding of the augmented selected system with the aggregate band widths T_{τ,k}. `z` is eliminated by cdd block elimination. For each projected row ρ, cdd's exact LP finds μ ≥ 0, and the identity ρ = Σ μ_ℓ φ_ℓ + μ₀ is rechecked exactly (`merging.jl`, `lp.jl`) |
| Example 1 (`ex:numerical-merging`) | exact rational arithmetic. The 4-, 3- and 2-dimensional data satisfy the criterion. The mass problem of Lemma `lem:data-polytope` is solved with cdd's exact LP, and the checkerboard copula (`eq:checker-copula`) is checked to reproduce the values (`checkerboard.jl`) |
| A checkerboard interpolant with at most 3d+4 cells of positive mass | the LP returns a basic solution; its support is checked in every feasible case |
| (sanity check, not part of the proof) | random rational data: closed-form criterion ⟺ exact LP feasibility (infeasibility comes with a verified Farkas certificate), n = 2..4 |

Floating-point arithmetic is not used. cdd and Nemo only *find* solutions,
multipliers and facet lists. Every result is rechecked exactly before it is
accepted: facets, LP solutions, Farkas certificates and multiplier identities.

Notation: the package's *order matrix* has as row `i` the labels sorted by
coordinate `i` (the article's order strings). `position_matrix` (alias
`rank_matrix`) converts it to the article's position matrix `R = [r_ip]`.
