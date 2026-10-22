module ThreePointsCopula

using Polyhedra
import CDDLib
import MathOptInterface as MOI
import Nemo

export orbit, order_matrix_orbits, min_representative, rank_matrix, position_matrix, order_string
export distinct_orders, distinct_order_orbits
export vertices, homogenize, exact_rank, primitive
export Inequality, criterion_family, satisfies_criterion
export facet_normals, facet_normals_from_family, check_facets, classify, facet_counts, family_equals_polytope
export exact_feasibility, check_feasible, check_infeasible
export merge_hypotheses, merge_conclusion, project_out_z, implication_certificate, verify_merging
export grid, cells, checkerboard_masses, checkerboard_copula

include("orbits.jl")
include("data_polytope.jl")
include("criterion.jl")
include("facets.jl")
include("lp.jl")
include("merging.jl")
include("checkerboard.jl")

end # module ThreePointsCopula
