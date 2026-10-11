# Plan: independent Julia verification of the computational claims

## Context
The article *Multivariate copulas with given values at three arbitrary points*
(`TeX/multivariate_copulas_three_points_v2.tex`) rests on several computer-assisted
claims, currently verified only by the Python supplement (`Python/`, `python-code/`),
which uses a hand-written double-description code and stored certificates. The goal
is a **second, independent** verification in Julia (`julia/ThreePointsCopula`):
different algorithms where possible, inequality families re-derived from the TeX
formulas (not from the Python encoding), and certificates/tables never read as
input — only the published numbers are compared at the end. External deps are
allowed: Polyhedra.jl + CDDLib.jl (exact `Rational{BigInt}`), JuMP for the exact LP.

The package already has orbit enumeration (`order_matrix_orbits`, `orbit`,
`min_representative`, `next_per`, `next_order_matrix` in
`julia/ThreePointsCopula/src/ThreePointsCopula.jl`), tested for d=2,3 against
Table `tab:counts`. Note: its matrices are **order matrices** (row i = π_i, labels
by rank) whereas the paper's vertices use the **rank matrix** r_{ip} = π_i⁻¹(p);
a conversion `rank_matrix(R)` is needed.

## Claims to verify (and the Julia method for each)

| # | Claim (TeX) | Independent Julia method |
|---|---|---|
| A | Orbits: types/orbit sizes for n=2..6 = 5,10,24,42,83; sizes sum to 6ⁿ; d=3 reps = Table tab:counts | existing orbit code (+ test for n=4..6 counts) |
| B | P_R has affine dim 3n+3 (rank of h_a = 3n+4) | exact rational rank (own small fraction-free elimination) |
| C | Facet counts per type, totals table `tab:all-dimension-totals` (83/283/913/2004/4781; baseline/upper/lower split) and Lemma `lem:facets`, `lem:finite-bases` | CDDLib exact V→H conversion (`polyhedron(vrep(points), CDDLib.Library(:exact))`, `removevredundancy`, `hrep`); then classify each facet against the theorem family |
| D | Theorem 3.1 completeness for n=2..6: P_R = {ξ : grid ∧ FH ∧ pair ∧ triple} (and n=2: triple redundant) | **second route not using facets of P_R**: (i) every family inequality ≥ 0 on all 4ⁿ v_a ⇒ P_R ⊆ P_family; (ii) CDD H→V of P_family, every vertex is one of the v_a ⇒ P_family ⊆ P_R |
| E | Selected-coordinate projection lemma (`lem:merge-selected`), all 6 orders of s, arbitrary nonnegative band totals | own encoding of H1–H6, R1–R6, C1–C4 in the 36 grouped variables + z; eliminate z with Polyhedra `eliminate` (Fourier–Motzkin / block elimination) ; for each projected ρ prove "H ⇒ ρ ≥ 0" by exact LP (CDDLib.Optimizer{Rational{BigInt}}), extract dual multipliers and **re-check the identity ρ = Σ μ_ℓ φ_ℓ exactly** (LP not trusted). Report counts and compare to 67 / 87 / 18 directions only as sanity (circuits not needed) |
| F | Examples §6 and App. B: independence-copula example, strict-interior counterexample (case 10, eq. strict-extra), eight-cell mass formula, numerical merging illustration, two-point checkerboards | exact `Rational` evaluation of W, M, D, T, B; exact LP for checkerboard masses (Lemma `lem:grid`), check C(x^p)=q_p and margins |
| G | (sanity, not proof) Theorem for random data incl. n=7 | random rational points/values: closed-form criterion vs. LP feasibility of `lem:grid`; exact for n≤5, HiGHS float only as a smoke test for n=6,7 (optional) |

## Package layout (`julia/ThreePointsCopula/`)
- `src/ThreePointsCopula.jl` – module, `include`s, exports.
- `src/orbits.jl` – move existing orbit code here unchanged; add `rank_matrix(R)`,
  `order_string(R)` (e.g. `"123"`) for reporting.
- `src/affine.jl` – tiny `AffineForm` = `Vector{Rational{BigInt}}` over a variable
  index map; constructors for ξ-coordinates; `primitive(v)` (scale to coprime
  integers, sign kept).
- `src/data_polytope.jl` – `vertices(Rrank)` → 4ⁿ vectors v_a ∈ ℤ^{3n+3} per
  eq. `general-vertices`; `exact_rank`; `data_polytope(R)` via CDDLib.
- `src/criterion.jl` – the theorem family **symbolically** for a rank matrix:
  express x_i^p = Σ_{j≤r_ip} δ_ij (δ_i4 = 1 − δ_i1 − δ_i2 − δ_i3), resolve
  max/min/(·)_+ using ranks (ties = zero widths, so the rank order is valid),
  expand every min into its constituents; returns tagged lists
  `:grid, :frechet, :pair, :upper(a,b,c), :lower`. Same formulas also as a
  **numeric** `criterion(x, q)` for concrete data (used by F, G).
- `src/facets.jl` – `facets(R)`, validation (valid on all v_a, tight set rank
  3n+3), `classify(facet, family)`, `family_equals_polytope(R)` (claim D),
  `counts_table(n)`.
- `src/merging.jl` – variables (9 widths, 24 band totals, q, const, z), grouped
  identities from §4.4 (sums over an order group = partial sums of its band
  totals; r → Σ totals), builders `hypotheses(sorder)`, `conclusion(sorder)`,
  `project_z`, `prove_implied(ρ, H)` returning exact multipliers.
- `src/checkerboard.jl` – exact LP for masses (eq. `construction-lp`) and
  evaluation of the checkerboard copula (eq. `checker-formula`).
- `scripts/verify_all.jl` – runs A–F, prints a log and a LaTeX-free summary
  table; flag for n=6 (slow). Writes nothing into `Python/` or `TeX/`.
- `test/runtests.jl` – keep existing tests; add testsets: rank matrix, vertex
  count/rank, d=3 facet counts = tab:counts (24,28,26,29,28,28,28,32,29,31) and
  extras per tab:extras, n=2 totals, claim D for n=2,3, merging for one s-order,
  all §6 examples. n=4..6 and full merging behind `ENV["TPC_FULL"]`.
- `Project.toml` – add Polyhedra, CDDLib, JuMP, MathOptInterface (and optionally
  HiGHS as a test-only extra for G).

## Comparison with published numbers
Expected values are hard-coded in tests from the TeX (tables `tab:counts`,
`tab:all-dimension-totals`, lemma `lem:finite-bases`, counts 67/87/18 in §4.4).
Per-case appendix rows for n=4..6 are checked by parsing the counts columns of
`TeX/multivariate_copulas_three_points_v2.tex` (rows of the longtables
`tab:counts-n*`), never the Python JSON certificates.

## Implementation order
1. Restructure module into files; `rank_matrix`; extend orbit tests to n=4..6 (A).
2. Vertices, exact rank (B); CDD facets; d=3 counts (C, n=2,3).
3. Symbolic criterion family + classification; tab:extras for d=3; claim D.
4. n=4,5,6 counts and totals (gated, timed).
5. Merging lemma (E).
6. Examples + checkerboard LP (F); optional random sanity (G).
7. `scripts/verify_all.jl` + short `julia/README.md` with how-to-run.

Risk: CDD V→H on 4096 points in ℝ²¹ (n=6, 83 types) may be slow; mitigations:
exploit that claim D only needs H→V of the small family polytope; if needed try
`LRSLib.jl` for the facet counts.

## Verification
- `julia --project=julia/ThreePointsCopula -e "using Pkg; Pkg.test()"` (fast set).
- `TPC_FULL=1` same command, and
  `julia --project=julia/ThreePointsCopula julia/ThreePointsCopula/scripts/verify_all.jl`
  → must report: totals 83/283/913/2004/4781 with baseline/upper/lower split,
  P_R = P_family for every type n=2..6, all projected inequalities of the
  merging lemma certified for 6 orders of s, all examples PASS.
