module HomotopyContinuation

using Reexport: @reexport
import LinearAlgebra
import Random

@reexport using HomotopyContinuationCore
@reexport using PolyhedralHomotopy
@reexport using CertifiedPathTracking
@reexport using MonodromyHomotopy
@reexport using NumericalAlgebraicGeometry

import ModelKit
using ModelKit: WASM_PROFILE, WASM_BUILD, EXTENDED_TRACKING, USE_LAPACK,
    ComplexDF64, ComplexQD, Symbolic, System, variable_groups, worker_system

import HomotopyContinuationCore:
    Solver, _resolve_start_alg, paths_to_track, read_checkpoint, solve,
    solver_startsolutions, write_checkpoint!

import NumericalAlgebraicGeometry:
    numerical_irreducible_decomposition, witness_set, witness_superset

# Explicit imports for the root facade, HCCompat, precompile workload, and wasm/
using HomotopyContinuationCore:
    HomotopyContinuationCore,
    @endgame_route, AbstractStartSystemAlgorithm, DOUBLE_DOUBLE,
    DuplicateCache, ExtPoint, ExtendedLU, Float64x2, LinearSubspace,
    MultiHomogeneous,
    ParameterHomotopy, Slice, SplitLU, TotalDegree, TrackState, Tracker,
    _StartSystemInput, _chart_groups, _chart_scaling, _chart_starts,
    _default_workers,
    _generic_base_parameters, _has_charts, _homogeneous_chart,
    _least_squares_factor, _least_squares_solve, _normalize_start,
    _normalize_symmetry, _numerical_rank, _print_block, _print_header,
    _progress_option, _qd_segment!, _relative_trace_error, _slice_system,
    _solve_ab_initio_entry, _solve_options_dict, _unwrap_modelkit_system,
    _worker_count, dd_buffer, extended_newton_update!, factorize!,
    has_worker_homotopy, real_solutions, retarget_homotopy!, seed, set_scale!,
    set_segment!, solutions, taylor_coefficients!, track, track_line,
    update_weights!

using PolyhedralHomotopy:
    PolyhedralHomotopy, AutoPolyhedral, Polyhedral

using CertifiedPathTracking:
    CertifiedPathTracking

using MonodromyHomotopy:
    MonodromyHomotopy,
    FiberPool, _ChartSymmetryAction, _clear_pool!,
    _commit_numerical_candidate!, _make_petal_with_sampler,
    _monodromy_stopping, _prepare_candidate,
    _wnorm_diff, monodromy_solve

using NumericalAlgebraicGeometry:
    NumericalAlgebraicGeometry,
    _components_by_dimension, _index_subsets

# User-facing interface layer & v2 compatibility
include("interface.jl")
include("hc_compat.jl")

# Native pkgimage precompilation workload & WASM route table binding
@static if !WASM_BUILD
    include("precompile.jl")
else
    using HomotopyContinuationCore: _ENDGAME_ROUTES
end

end # module
