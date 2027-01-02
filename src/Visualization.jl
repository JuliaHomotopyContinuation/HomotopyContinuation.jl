module Visualization

import LinearAlgebra
import Random

using ..ModelKit: ModelKit, System, Expression, Variable, differentiate,
    expressions, variables, nvariables
using ..LA: LA
using ..HCCore: LinearSubspace, ParameterHomotopy, Result, Tracker,
    dim, extrinsic, is_success, iterator, solutions, results,
    solution, solve, start_parameters!, target_parameters!, track
using ..NumericalAlgebraicGeometry: component_system, echelon_dual, functional_string,
    geometry_jacobian, require_affine, superscript,
    LinearProjection, LocalAlgebra, NumericalIrreducibleDecomposition, PolynomialMap,
    PseudoWitnessSet, WitnessSet, degree, local_algebra, membership,
    nid, pseudo_membership, reduced_support, witness_sets, EDCriticalPoints,
    ImplicitEquationsResult, Implicitization, LocalBranches, NewtonPolytopeResult,
    ProjectedDecomposition, RealPointsPerComponent
using ..Monodromy: MonodromyResult
using ..PolyhedralHomotopy: subdivision_cells
using ..Certification: CertificationResult, certificates, is_real, solution_approximation

export visualize, save_html

include("visualization/scene.jl")
include("visualization/curves.jl")
include("visualization/hypersurfaces.jl")
include("visualization/staircase.jl")
include("visualization/thicken.jl")
include("visualization/objects.jl")
include("visualization/objects2.jl")
include("visualization/combinatorics.jl")
include("visualization/visualize.jl")
include("visualization/html.jl")

end # module
