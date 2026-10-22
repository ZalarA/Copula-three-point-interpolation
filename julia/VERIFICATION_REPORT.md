# Independent Julia verification: report

This report covers the independent verification of the computational claims in
*Multivariate copulas with given values at three arbitrary points*
(`TeX/Manuscript.tex`). The verification uses the Julia package
`julia/ThreePointsCopula`. The runs were made on 2026-10-20 with Julia 1.13.1
on Windows 11.

## Summary

Every computational claim in the manuscript was reproduced. All arithmetic was
exact (integer and rational), and the Python supplement's code, certificates and
logs were not used. All results agree with the numbers and formulas printed in
the manuscript.

- `Pkg.test()` (d = 3–5 and one order of s, about 2 min): all tests pass.
- `scripts/verify_all.jl` (d = 3–6 and all six orders of s, about 6 min): **PASS**.

## Results

| Claim | Result |
|---|---|
| Configurations with pairwise distinct order strings (Section 5) | d = 3: 216 triplets, 120 distinct. 4 / 4 / 1 / 1 types for d = 3..6, with orbit sizes summing to 120 / 360 / 720 / 720 |
| Example in Section 5.1, the orbit of (123,132,213) | orbit size 36, contains (123,213,132) and (213,231,123), and its canonical representative is (123,132,213) |
| Affine dimension of P_R is 3d+3 | confirmed by exact rank for every retained type and for d = 2 |
| Count rows of `tab:counts`, `tab:counts-n4`, `tab:counts-n5`, `tab:counts-n6` (case, orbit size, facets, baseline, additional) | identical to the rows parsed from the `.tex` file, including the case numbering |
| Totals of `tab:all-dimension-totals` | d=3: 120/4/120/108/12 · d=4: 360/4/170/139/31 · d=5: 720/1/56/42/14 · d=6: 720/1/67/48/19 (order lists / types / facets / baseline / additional), identical to the table |
| Additional facets of `tab:extras`, `tab:extras-n4`…`n6` | the parsed formulas give exactly the computed non-baseline facets for every case |
| Case 1 in d = 3: the t₂₃ constituent of U₍₂,₃₎,₁ is implied by the baseline | its normal equals the sum of the normals of q₂ − q₁ ≤ D(x², x¹) and q₃ ≤ t₂₂ |
| Theorem 3.1 inequalities describe P_R exactly, for every retained type | proven; no facet lies outside the theorem's inequality families |
| d = 2: the four additional inequalities are redundant | all facets of the five bivariate types are baseline inequalities |
| Lemma 4.1 (coordinate merging), all 6 orders of s | 67 hypotheses, 80 rows in the augmented system, and 536 projected inequalities per order; all 6 × 536 = 3,216 identities (eq. identity) certified |
| Example 1 (`ex:numerical-merging`) | q = (.0216, .126, .2448), z = (.06, .30, .72). The 4-dimensional, reduced 3-dimensional and bivariate data satisfy the criterion and have checkerboard interpolants |
| Checkerboard interpolant with at most 3d+4 cells of positive mass | the support bound holds for every feasible mass problem in the tests |
| Random data (sanity check, not part of the proof), n = 2–3 (n = 4 with `TPC_FULL=1`) | the closed-form criterion holds exactly when the mass problem is feasible |

## Methods

- **Libraries.** CDDLib (cdd with GMP rationals) is used for vertex-to-facet
  conversion, vertex enumeration of `P_family`, block elimination, and exact
  LPs through MathOptInterface. Nemo (FLINT) computes exact ranks. Neither is
  trusted: every result they produce is rechecked exactly.
- **Inequality families.** They are built anew from the TeX formulas (FH),
  (pair), (triple-upper) with eq. (U), and (triple-lower) with eq. (L), for each
  position matrix. Every maximum, minimum and positive part is resolved by the
  positions, and minima over coordinates are split into one inequality per
  constituent.
- **Facets.** cdd computes the facets of P_R = conv{v^(a)}. Each facet is then
  rechecked: it is valid on all 4^d vertices, and its tight vertices have rank
  3d+3.
- **Theorem 3.1, by a second route.** This route does not use the facet list.
  1. Every theorem inequality is valid on all vertices v^(a), so P_R ⊆ P_family.
  2. The vertices of P_family are all among the v^(a), so P_family ⊆ P_R.
- **Tables.** The count rows, the totals and the additional-facet formulas are
  parsed from `TeX/Manuscript.tex` (`test/tex_tables.jl`). Each printed formula
  is turned into primitive normals, using t_ij = δ_i1 + … + δ_ij,
  Δ_i = t_i2 − t_i1 and L = Σ_i (t_i1 + t_i3) − (2d − 2).
- **Merging lemma.** The augmented selected system of the proof of Lemma 4.1 is
  encoded independently in the 36 variables (u, v, s band widths and the
  aggregate band widths T_{τ,k}). It contains (C1)–(C2), the reduced criterion
  with z and s as selected columns, z₃ ≤ 1, and the ordered-grid rows. z is
  eliminated by cdd block elimination. For every projected inequality ρ, cdd's
  exact LP finds μ ≥ 0, and the identity ρ = Σ μ_ℓ φ_ℓ + μ₀ is rechecked exactly
  in all 37 entries.
- **Mass problems.** cdd's exact LP solves ξ = A_{ΔR} m, m ≥ 0. A solution is
  checked exactly, and the checkerboard copula is checked to reproduce the
  prescribed values. If the problem is infeasible, a Farkas certificate is found
  as a second LP and checked exactly.

## Timings (single machine)

| Step | Time |
|---|---|
| d = 3, 4, 5 (cdd) | 9 s, 2 s, 5 s |
| d = 6 (cdd) | 67 s |
| Merging lemma, per order of s | about 40 s |

## Reproduce

```sh
julia --project=julia/ThreePointsCopula -e "using Pkg; Pkg.instantiate(); Pkg.test()"
julia --project=julia/ThreePointsCopula julia/ThreePointsCopula/scripts/verify_all.jl
```

See `julia/README.md` for details.
