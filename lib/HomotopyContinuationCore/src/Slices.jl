module Slices

import LinearAlgebra
import Random

using ModelKit: ModelKit, System, InterpretedSystem, Expression, Variable,
    ComplexDF64, variables, nvariables, expressions, exponents_coefficients,
    is_homogeneous, certification_system, worker_system, quick_evaluator

using ..LA: LA, SolverDDLA, SplitDDLU, SplitDDQR, factorize!, with_single_blas_thread

using ..HomotopyContinuationCore: SquaredSystem, LinearSubspace,
    ExtrinsicDescription, IntrinsicDescription, ParameterHomotopy,
    SolveOptions, SolveTargets, SolveProfile, VerifyMode, CertifyMode,
    EndgameMode, TearingMode, as_solve_profile,
    ambient_dim, codim, is_linear, solve, is_success,
    specialize_parameters, slice_system, build_extrinsic_target_system,
    make_projective_frame

# Internal submodule: no `export`s (Documenter walks submodules).

include("homotopies/slice_trace.jl")

# Clean unexported module API (no `_` prefixes across module boundaries)
const extract_modelkit_system = _extract_modelkit_system
const chart_rng = _chart_rng
const homogeneous_chart = _homogeneous_chart
const chart = _chart
const is_charted = _is_charted
const original_system = _original_system
const charted_system = _charted_system
const replace_equations = _replace_equations
const equation_rows = _equation_rows
const projective_system = _projective_system
const projective_slice_system = _projective_slice_system
const affine_slice_error = _affine_slice_error
const chart_options = _chart_options
const on_chart = _on_chart
const check_on_chart = _check_on_chart
const slice_rows = _slice_rows
const sliced_system = _sliced_system
const subspace_to_params = _subspace_to_params
const params_to_subspace = _params_to_subspace
const evaluator = _evaluator
const shared_evaluator = _shared_evaluator
const build_slice_system = _build_slice_system
const sample_scaled_subspace = _sample_scaled_subspace
const refine_dd_batch = _refine_dd_batch
const trace_parameters = _trace_parameters
const trace_defect = _trace_defect
const trace_translate = _trace_translate
const parallel_trace_error = _parallel_trace_error
const relative_trace_error = _relative_trace_error
const slice_equations = _slice_equations
const RowScaleSpec = _RowScaleSpec
const row_scale_spec = _row_scale_spec
const row_terms = _row_terms
const row_scales_at = _row_scales_at
const dd_scaled_residual = _dd_scaled_residual

end # module Slices
