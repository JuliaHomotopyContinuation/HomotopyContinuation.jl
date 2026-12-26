module HomotopyContinuation

using DynamicPolynomials: @polyvar
export @polyvar
using Reexport: @reexport

import ModelKit
export ModelKit
using ModelKit: WASM_PROFILE, WASM_BUILD, EXTENDED_TRACKING, USE_LAPACK,
    ComplexDF64, ComplexQD, quick_evaluator, with_exact_program, variable_groups

import HomotopyContinuationCore
@reexport using HomotopyContinuationCore
using HomotopyContinuationCore:
    LA, Printing, Progress, Checkpoints, Certification, Slices,
    LinearAlgebra,
    AbstractStartSystemAlgorithm, MultiHomogeneous, ParameterHomotopy, PathKind,
    ScalingMode, TearingMode, TotalDegree,
    Tracker, real_solutions, seed, solutions, track,
    Slice, SliceSolver,
    SplitLU, factorize!, DuplicateCache, TrackState, ExtPoint,
    retarget_homotopy!, set_segment!, set_scale!,
    StartSystemInput, default_workers
const Float64x2 = HomotopyContinuationCore.Float64x2
@static if WASM_BUILD
    using HomotopyContinuationCore: ENDGAME_ROUTES
end
import HomotopyContinuationCore:
    paths_to_track, solve, Solver, solver_startsolutions

# Layer 2: Polyhedral start-system subpackage (isolates MixedSubdivisions)
import PolyhedralHomotopy
@reexport using PolyhedralHomotopy
using PolyhedralHomotopy: AutoPolyhedral, Polyhedral, ToricHomotopy, ToricStartPoint, polyhedral_start_system
include("interface.jl")

# Layer 3: Certified polydisk path tracking, monodromy groups & honest trace verification
import CertifiedPathTracking
@reexport using CertifiedPathTracking
using CertifiedPathTracking: CertifiedTrackerWorkspace, boxes_disjoint

# Layer 4: Parameterized & slice monodromy solver
import MonodromyHomotopy
@reexport using MonodromyHomotopy
const Monodromy = MonodromyHomotopy
using MonodromyHomotopy: FiberPool, monodromy_solve # FiberPool used by wasm/src/workspace.jl

# Layer 5: Numerical algebraic geometry (witness sets, NID, projections, implicitization)
import NumericalAlgebraicGeometry
@reexport using NumericalAlgebraicGeometry
using NumericalAlgebraicGeometry: index_subsets # Used by wasm/src/deflation.jl

# Layer 6: pkgimage precompilation workload
!WASM_BUILD && include("precompile.jl")

end # module
