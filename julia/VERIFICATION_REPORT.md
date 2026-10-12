# Independent Julia verification: report

Report on the independent verification of the computational claims in
*Multivariate copulas with given values at three arbitrary points*
(`TeX/multivariate_copulas_three_points_v2.tex`). The verification uses the
Julia package `julia/ThreePointsCopula`, and the runs were made on 2026-10-09
with Julia 1.13.1 on Windows 11.

## Summary

Every computational claim in the article was reproduced. Exact (integer and
rational) arithmetic was used throughout, and the Python supplement's code,
certificates and logs were not used. All results agree with the numbers printed
in the manuscript.

- `Pkg.test()` (fast set, about 1 min): all tests pass.
- `scripts/verify_all.jl` (n = 2–6 and the merging lemma, about 45 min): **PASS**.

## Results

| Claim | Result |
|---|---|
| Symmetry types for n = 2–6 | 5 / 10 / 24 / 42 / 83, with orbit sizes summing to 6ⁿ |
| Affine dimension of P_R is 3n+3 | confirmed by exact rank |
| Facet totals (all / baseline / extra upper / extra lower), Table `tab:all-dimension-totals` | n=2: 83/83/0/0 · n=3: 283/263/18/2 · n=4: 913/802/104/7 · n=5: 2004/1682/305/17 · n=6: 4781/3865/874/42 |
| Every per-case row of `tab:counts` and `tab:counts-n2`…`n6` (164 types: orbit size, facets, baseline, additional) | identical to the rows parsed from the `.tex` file |
| Table `tab:extras` (trivariate extra facets), with the printed formulas typed into the tests | exact match of the primitive normals |
| Theorem 3.1 inequalities describe P_R exactly, for every type with n = 2–6 | proven |
| No facet lies outside the theorem's inequality families | 0 unclassified facets in every dimension |
| Selected-coordinate projection lemma, all 6 orders of s | 67 hypotheses, 87 conclusion rows, 18 z-directions and 1,893 projected inequalities per order; all 6 × 1,893 = 11,358 implications certified |
| Example §6.1 (common upper point) | criterion holds; checkerboard interpolant found; the pattern has 26 facets and the chain pattern 24 |
| Example §6.2 (strictly interior counterexamples) | W, M, D, T, B values confirmed; both value vectors are quasi-copula feasible but not copula feasible, each with a verified Farkas certificate |
| Example §6.3 (eight-cell mass formula) | on a grid of 343 value vectors: criterion ⇔ tetrahedron conditions ⇔ nonempty h-interval ⇔ LP feasibility; the mass formulas are checked |
| Numerical merging illustration (§4.6) | the original, reduced and bivariate data satisfy the criterion and are interpolable |
| Two-point checkerboards (Appendix B) | margins, values, mixtures and membership partitions all check |
| Random data (sanity check, not part of the proof), n = 2–4 | closed-form criterion ⇔ exact feasibility of the mass problem |

## Methods, and how they differ from the Python supplement

- **Inequality families.** They are built anew from the TeX formulas for each
  rank matrix. Every maximum, minimum and positive part is resolved by the ranks,
  and minima over coordinates are expanded into separate inequalities.
- **Facets, n ≤ 5.** The exact vertex-to-facet conversion of cdd (CDDLib, GMP
  rationals) computes the facets. Each facet is then rechecked: it is valid on
  all 4ⁿ vertices, and its tight vertices have rank 3n+3.
- **Theorem 3.1, by a second route.** This route does not use the facet list of P_R.
  1. Every theorem inequality is valid on all vertices v_a, so P_R ⊆ P_family.
  2. The exact vertices of P_family are all among the v_a, so P_family ⊆ P_R.
- **Facets, n = 6.** Once P_R = P_family is proven, the facets are exactly the
  family inequalities whose tight vertices have rank 3n+3. This takes about 20 s
  per type, compared with about 165 s per type with cdd. For n = 2–5 both routes
  give identical facet lists.
- **Rank test.** The rank modulo 2³¹−1 is a lower bound for the rational rank.
  The tight vertices of a valid inequality lie in a hyperplane, so their rank is
  at most 3n+3. A modular rank of 3n+3 therefore proves a facet, and exact
  rational elimination is used otherwise.
- **Merging lemma.** H1–H6, R1–R6 and C1–C4 are encoded independently in the 36
  grouped variables. z is eliminated by cdd block elimination, without circuit
  enumeration. For every projected inequality ρ, an exact simplex finds
  nonnegative multipliers μ, and the identity ρ = Σ μ_ℓ φ_ℓ + μ₀ is rechecked
  exactly in all 37 entries.
- **Trust.** Neither cdd nor the simplex code is trusted. Every solution, facet
  list, multiplier set and Farkas certificate they produce is rechecked in exact
  arithmetic.

## Remarks

- **Crash in long n = 6 runs.** Long single-process n = 6 runs crashed with an
  access violation inside a garbage-collector finalizer, most likely in the
  cdd/GMP bindings on Julia 1.13. No wrong result was ever produced. n = 6 now
  runs in batches of 8 types per fresh Julia process, with one retry per batch.
- **Not run end-to-end.** `TPC_FULL=1 Pkg.test()` was not run as a whole; each of
  its parts was run through `verify_all.jl` and passes.
- **Expected values.** They are hard-coded from the TeX tables, or parsed from the
  `.tex` file (`test/tex_tables.jl`).

## Timings (single machine)

| Step | Time |
|---|---|
| n = 2, 3, 4 (cdd) | 12 s, 2 s, 24 s |
| n = 5 (cdd) | about 5 min |
| n = 6 (family route, batched) | about 31 min |
| Merging lemma, per order of s | about 20 s |

## Reproduce

```sh
julia --project=julia/ThreePointsCopula -e "using Pkg; Pkg.instantiate(); Pkg.test()"
julia --project=julia/ThreePointsCopula julia/ThreePointsCopula/scripts/verify_all.jl
```

See `julia/README.md` for details and the file layout.
