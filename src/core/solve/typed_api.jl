export AbstractAlgorithm, AbstractStartSystem, AbstractStartSystemAlgorithm,
    SolveOptions, ProfileMode, TargetMode, CertifyMode, VerifyMode,
    ScalingMode, TearingMode, ProjectiveMode, ProgressMode,
    result_iterator, solve_many

"""
    AbstractAlgorithm

An abstract type for the algorithms that can be passed to
[`solve`](@ref), [`result_iterator`](@ref) and [`solve_many`](@ref).
"""
abstract type AbstractAlgorithm end

"""
    AbstractStartSystem <: AbstractAlgorithm

An abstract type for the start systems. These are `TotalDegree`,
`MultiHomogeneous`, `Polyhedral` and `AutoStartSystem`.
"""
abstract type AbstractStartSystem <: AbstractAlgorithm end

"""The same as [`AbstractStartSystem`](@ref)."""
const AbstractStartSystemAlgorithm = AbstractStartSystem

"""
    ProfileMode

The profile of the computation. This is an option of [`SolveOptions`](@ref HomotopyContinuation.HCCore.SolveOptions). Possible values are `ProfileMode.DEFAULT`, `ProfileMode.FAST` and `ProfileMode.THOROUGH`. The last one is for difficult systems.
"""
module ProfileMode
    @enum T::UInt8 DEFAULT FAST THOROUGH
    Base.show(io::IO, v::T) = print(io, "ProfileMode.", Symbol(v))
end

"""
    TargetMode

The type of solutions that are computed. This is an option of [`SolveOptions`](@ref HomotopyContinuation.HCCore.SolveOptions). Possible values are `TargetMode.ISOLATED`, `TargetMode.REGULAR` for non-singular solutions only, and `TargetMode.ALL` for also including points on positive dimensional components.
"""
module TargetMode
    @enum T::UInt8 ISOLATED REGULAR ALL
    Base.show(io::IO, v::T) = print(io, "TargetMode.", Symbol(v))
end

"""
    CertifyMode

The level of the certification of the solutions. This is an option of [`SolveOptions`](@ref HomotopyContinuation.HCCore.SolveOptions) and [`CertifyOptions`](@ref HomotopyContinuation.HCCore.CertifyOptions). Possible values are `CertifyMode.AUTO`, `CertifyMode.NONE`, `CertifyMode.MILD` and `CertifyMode.FULL`.
"""
module CertifyMode
    @enum T::UInt8 AUTO NONE MILD FULL
    Base.show(io::IO, v::T) = print(io, "CertifyMode.", Symbol(v))
end

"""
    VerifyMode

The paths which are checked by tracking them back. This is an option of [`SolveOptions`](@ref HomotopyContinuation.HCCore.SolveOptions). Possible values are `VerifyMode.NONE`, `VerifyMode.RETRACKED` for the paths that were tracked more than once, and `VerifyMode.ALL`.
"""
module VerifyMode
    @enum T::UInt8 NONE RETRACKED ALL
    Base.show(io::IO, v::T) = print(io, "VerifyMode.", Symbol(v))
end

"""
    ScalingMode

Whether the equations are scaled. This is an option of [`SolveOptions`](@ref HomotopyContinuation.HCCore.SolveOptions). Possible values are `ScalingMode.AUTO` and `ScalingMode.NONE`.
"""
module ScalingMode
    @enum T::UInt8 AUTO NONE
    Base.show(io::IO, v::T) = print(io, "ScalingMode.", Symbol(v))
end

"""
    TearingMode

Whether variables that appear linearly are eliminated. This is an option of [`SolveOptions`](@ref HomotopyContinuation.HCCore.SolveOptions). Possible values are `TearingMode.AUTO`, `TearingMode.SAFE` (the same as `AUTO`), `TearingMode.AGGRESSIVE` and `TearingMode.NONE`.
"""
module TearingMode
    @enum T::UInt8 AUTO SAFE AGGRESSIVE NONE
    Base.show(io::IO, v::T) = print(io, "TearingMode.", Symbol(v))
end

"""
    ProjectiveMode

Whether the solutions are points in affine or in projective space. This is an option of [`SolveOptions`](@ref HomotopyContinuation.HCCore.SolveOptions) and [`CertifyOptions`](@ref HomotopyContinuation.HCCore.CertifyOptions). Possible values are `ProjectiveMode.AUTO`, `ProjectiveMode.AFFINE` and `ProjectiveMode.PROJECTIVE`. With `AUTO` the solutions of homogeneous systems are points in projective space.
"""
module ProjectiveMode
    @enum T::UInt8 AUTO AFFINE PROJECTIVE
    Base.show(io::IO, v::T) = print(io, "ProjectiveMode.", Symbol(v))
end

"""
    ProgressMode

Whether a progress bar is displayed. This is an option of [`SolveOptions`](@ref HomotopyContinuation.HCCore.SolveOptions), [`CertifyOptions`](@ref HomotopyContinuation.HCCore.CertifyOptions) and [`CertifiedTrackOptions`](@ref HomotopyContinuation.CertifiedPathTracking.CertifiedTrackOptions). Possible values are `ProgressMode.AUTO`, `ProgressMode.OFF` and `ProgressMode.ON`. With `AUTO` it is displayed on an interactive terminal.
"""
module ProgressMode
    @enum T::UInt8 AUTO OFF ON
    Base.show(io::IO, v::T) = print(io, "ProgressMode.", Symbol(v))
end

"""
    SolveOptions(; options...)

A data structure for the options of [`solve`](@ref), [`result_iterator`](@ref) and [`solve_many`](@ref). If the options are passed in this form, the type of the
result can be inferred by the compiler.

The possible options are `workers`, `threading`, `seed`, `only_torus`, `balance`, `scaling`, `tearing`, `projective`, `targets`, `profile`, `verify`, `certify`, `endgame`,
`tracker_options`, `deflation`, `detours`, `expected`, `rtol`, `show_progress`, `catch_interrupt`, `batch_size` and `checkpoint_revision`. See [`solve`](@ref) for
their meaning.
"""
struct SolveOptions{Tag}
    workers::Int
    has_seed::Bool
    seed::UInt64
    only_torus::Bool
    balance::Bool
    scaling::ScalingMode.T
    tearing::TearingMode.T
    projective::ProjectiveMode.T
    targets::TargetMode.T
    profile::ProfileMode.T
    verify::VerifyMode.T
    certify::CertifyMode.T
    use_endgame::Bool
    has_custom_endgame::Bool
    endgame_options::EndgameOptions
    has_custom_tracker::Bool
    tracker_options::TrackerOptions{Tag}
    deflation::DeflationOptions
    has_custom_deflation::Bool
    detours::DetourOptions
    has_custom_detours::Bool
    has_expected::Bool
    expected::Int
    rtol::Float64
    progress::ProgressMode.T
    catch_interrupt::Bool
    batch_size::Int
    checkpoint_revision::Int
end

@inline _as_profile_mode(v::ProfileMode.T)::ProfileMode.T = v
function _as_profile_mode(s::Symbol)::ProfileMode.T
    s === :default && return ProfileMode.DEFAULT
    s === :fast && return ProfileMode.FAST
    s === :thorough && return ProfileMode.THOROUGH
    throw(ArgumentError("profile must be :default, :fast, or :thorough, got :$s"))
end

@inline _as_target_mode(v::TargetMode.T)::TargetMode.T = v
function _as_target_mode(s::Symbol)::TargetMode.T
    s === :isolated && return TargetMode.ISOLATED
    s === :regular && return TargetMode.REGULAR
    s === :all && return TargetMode.ALL
    throw(ArgumentError("targets must be :isolated, :regular, or :all, got :$s"))
end

@inline _as_certify_mode(v::CertifyMode.T)::CertifyMode.T = v
@inline _as_certify_mode(::Nothing)::CertifyMode.T = CertifyMode.AUTO
function _as_certify_mode(s::Symbol)::CertifyMode.T
    s === :auto && return CertifyMode.AUTO
    s === :none && return CertifyMode.NONE
    s === :mild && return CertifyMode.MILD
    s === :full && return CertifyMode.FULL
    throw(ArgumentError("certify must be :auto, :none, :mild, or :full, got :$s"))
end

@inline _as_verify_mode(v::VerifyMode.T)::VerifyMode.T = v
function _as_verify_mode(s::Symbol)::VerifyMode.T
    s === :none && return VerifyMode.NONE
    s === :retracked && return VerifyMode.RETRACKED
    s === :all && return VerifyMode.ALL
    throw(ArgumentError("verify must be :none, :retracked, or :all, got :$s"))
end

@inline _as_scaling_mode(v::ScalingMode.T)::ScalingMode.T = v
function _as_scaling_mode(s::Symbol)::ScalingMode.T
    s === :auto && return ScalingMode.AUTO
    s === :none && return ScalingMode.NONE
    throw(ArgumentError("scaling must be :auto or :none, got :$s"))
end

@inline _as_tearing_mode(v::TearingMode.T)::TearingMode.T = v
function _as_tearing_mode(s::Symbol)::TearingMode.T
    s === :auto && return TearingMode.AUTO
    s === :safe && return TearingMode.SAFE
    s === :aggressive && return TearingMode.AGGRESSIVE
    s === :none && return TearingMode.NONE
    throw(ArgumentError("tearing must be :auto, :safe, :aggressive, or :none, got :$s"))
end

@inline _as_projective_mode(v::ProjectiveMode.T)::ProjectiveMode.T = v
@inline _as_projective_mode(b::Bool)::ProjectiveMode.T =
    b ? ProjectiveMode.PROJECTIVE : ProjectiveMode.AFFINE
function _as_projective_mode(s::Symbol)::ProjectiveMode.T
    s === :auto && return ProjectiveMode.AUTO
    throw(ArgumentError("projective must be :auto or a Bool, got :$s"))
end

@inline _as_progress_mode(v::ProgressMode.T)::ProgressMode.T = v
@inline _as_progress_mode(b::Bool)::ProgressMode.T = b ? ProgressMode.ON : ProgressMode.OFF
function _as_progress_mode(s::Symbol)::ProgressMode.T
    s === :auto && return ProgressMode.AUTO
    throw(ArgumentError("progress must be :auto or a Bool, got :$s"))
end

const _SOLVE_OPTIONS_KWS = (
    :workers, :threading, :seed, :only_torus, :balance, :scaling, :tearing,
    :projective, :targets, :profile, :verify, :certify, :endgame,
    :tracker_options, :options, :deflation, :detours, :expected, :rtol, :progress,
    :show_progress, :catch_interrupt, :batch_size, :checkpoint_revision,
)

@inline function _default_solve_options()::SolveOptions{Nothing}
    return SolveOptions(
        0, false, UInt64(0), false, false,
        ScalingMode.AUTO, TearingMode.AUTO, ProjectiveMode.AUTO,
        TargetMode.ISOLATED, ProfileMode.DEFAULT, VerifyMode.RETRACKED,
        CertifyMode.AUTO, true, false, EndgameOptions(),
        false, TrackerOptions(), DeflationOptions(), false, DetourOptions(), false,
        false, 0, 1.0e-6, ProgressMode.AUTO, false, 64, 1
    )
end

@inline function SolveOptions(; tracker_options = nothing, options = tracker_options, kw...)
    if options === nothing
        isempty(kw) && return _default_solve_options()
        return _build_solve_options(TrackerOptions(), false, kw)
    end
    options isa TrackerOptions || throw(ArgumentError("tracker_options must be a TrackerOptions, got $(typeof(options))"))
    return _build_solve_options(options, true, kw)
end

Base.@nospecializeinfer @noinline function _build_solve_options(
        tr_opts::TrackerOptions{Tag},
        has_custom_tr::Bool,
        @nospecialize(kw)
    )::SolveOptions{Tag} where {Tag}
    workers = nothing
    threading = nothing
    seed = nothing
    only_torus = false
    balance = false
    scaling = ScalingMode.AUTO
    tearing = TearingMode.AUTO
    projective = ProjectiveMode.AUTO
    targets = TargetMode.ISOLATED
    profile = ProfileMode.DEFAULT
    verify = VerifyMode.RETRACKED
    certify = CertifyMode.AUTO
    endgame = true
    deflation = nothing
    detours = nothing
    expected = nothing
    rtol = 1.0e-6
    progress = ProgressMode.AUTO
    show_progress = nothing
    catch_interrupt = false
    batch_size = 64
    checkpoint_revision = 1

    for (k, v) in pairs(kw)
        if k === :workers
            workers = v
        elseif k === :threading
            threading = v
        elseif k === :seed
            seed = v
        elseif k === :only_torus
            only_torus = Bool(v)
        elseif k === :balance
            balance = Bool(v)
        elseif k === :scaling
            scaling = _as_scaling_mode(v)
        elseif k === :tearing
            tearing = _as_tearing_mode(v)
        elseif k === :projective
            projective = _as_projective_mode(v)
        elseif k === :targets
            targets = _as_target_mode(v)
        elseif k === :profile
            profile = _as_profile_mode(v)
        elseif k === :verify
            verify = _as_verify_mode(v)
        elseif k === :certify
            certify = _as_certify_mode(v)
        elseif k === :endgame
            endgame = v
        elseif k === :deflation
            deflation = v
        elseif k === :detours
            detours = v
        elseif k === :expected
            expected = v
        elseif k === :rtol
            rtol = Float64(v)
        elseif k === :progress
            progress = _as_progress_mode(v)
        elseif k === :show_progress
            show_progress = v
        elseif k === :catch_interrupt
            catch_interrupt = Bool(v)
        elseif k === :batch_size
            batch_size = Int(v)
        elseif k === :checkpoint_revision
            checkpoint_revision = Int(v)
        else
            _unknown_keyword(:SolveOptions, k, _SOLVE_OPTIONS_KWS)
        end
    end

    w = if workers === nothing && threading === nothing
        0
    else
        Int(_worker_count(workers, threading))
    end
    has_seed = seed !== nothing
    if has_seed && !(seed isa Integer)
        throw(ArgumentError("seed must be nothing or an Integer, got $(typeof(seed))"))
    end
    seed_u64 = has_seed ? ((seed::Integer) % UInt64) : UInt64(0)
    if !(endgame isa Bool || endgame === nothing || endgame isa EndgameOptions || endgame === :auto)
        throw(ArgumentError("endgame must be Bool, :auto, nothing, or EndgameOptions, got $(repr(endgame))"))
    end
    use_eg = !(endgame === false || endgame === nothing)
    has_custom_eg = endgame isa EndgameOptions
    eg_opts = has_custom_eg ? endgame::EndgameOptions : EndgameOptions()
    has_custom_def = deflation !== nothing
    if has_custom_def && !(deflation isa DeflationOptions)
        throw(ArgumentError("deflation must be nothing or DeflationOptions, got $(typeof(deflation))"))
    end
    def_opts = has_custom_def ? deflation::DeflationOptions : DeflationOptions()
    has_custom_det = detours isa DetourOptions
    det_opts = if detours === nothing || detours === :default
        DetourOptions()
    elseif detours isa DetourOptions
        detours::DetourOptions
    elseif detours === :none
        DetourOptions(; enabled = false)
    else
        throw(ArgumentError("detours must be :default, :none, or DetourOptions"))
    end
    has_custom_det = has_custom_det || detours === :none
    has_exp = expected !== nothing
    exp_val = has_exp ? Int(expected) : 0
    prog = show_progress === nothing ? progress : _as_progress_mode(show_progress)
    (isfinite(rtol) && rtol >= 0.0) || throw(ArgumentError("rtol must be non-negative and finite"))
    batch_size > 0 || throw(ArgumentError("batch_size must be positive"))
    return SolveOptions{Tag}(
        w, has_seed, seed_u64, only_torus, balance,
        scaling, tearing, projective, targets, profile, verify,
        certify, use_eg, has_custom_eg, eg_opts,
        has_custom_tr, tr_opts, def_opts, has_custom_def, det_opts, has_custom_det,
        has_exp, exp_val, rtol, prog, catch_interrupt, batch_size, checkpoint_revision
    )
end

function Base.show(io::IO, opts::SolveOptions)
    print(io, "SolveOptions(workers=", opts.workers == 0 ? :auto : opts.workers, ", profile=")
    show(io, opts.profile)
    print(io, ", certify=")
    show(io, opts.certify)
    print(io, ", tearing=")
    show(io, opts.tearing)
    print(io, ")")
    return nothing
end
Base.show(io::IO, ::MIME"text/plain", opts::SolveOptions) = show(io, opts)

# Internal conversions from `SolveOptions` enums to existing core representation.
solve_options_workers(opts::SolveOptions)::Int =
    opts.workers > 0 ? opts.workers : _default_workers()
solve_options_workers(opts::SolveOptions, H::AbstractHomotopy)::Int =
    opts.workers > 0 ? opts.workers : _default_workers(H)
solve_options_seed(opts::SolveOptions)::UInt64 =
    opts.has_seed ? opts.seed : UInt64(rand(Random.RandomDevice(), UInt32))
solve_options_profile_sym(opts::SolveOptions)::Symbol =
    opts.profile === ProfileMode.FAST ? :fast :
    opts.profile === ProfileMode.THOROUGH ? :thorough : :default
solve_options_targets_sym(opts::SolveOptions)::Symbol =
    opts.targets === TargetMode.REGULAR ? :regular :
    opts.targets === TargetMode.ALL ? :all : :isolated
solve_options_certify_sym(opts::SolveOptions) =
    opts.certify === CertifyMode.AUTO ? nothing :
    opts.certify === CertifyMode.NONE ? :none :
    opts.certify === CertifyMode.MILD ? :mild : :full
solve_options_verify_sym(opts::SolveOptions)::Symbol =
    opts.verify === VerifyMode.NONE ? :none :
    opts.verify === VerifyMode.ALL ? :all : :retracked
solve_options_scaling_sym(opts::SolveOptions)::Symbol =
    opts.scaling === ScalingMode.NONE ? :none : :auto
solve_options_tearing_sym(opts::SolveOptions)::Symbol =
    opts.tearing === TearingMode.SAFE ? :safe :
    opts.tearing === TearingMode.AGGRESSIVE ? :aggressive :
    opts.tearing === TearingMode.NONE ? :none : :auto
solve_options_projective_arg(opts::SolveOptions) =
    opts.projective === ProjectiveMode.AUTO ? :auto :
    opts.projective === ProjectiveMode.PROJECTIVE
solve_options_progress_opt(opts::SolveOptions) =
    opts.progress === ProgressMode.AUTO ? :auto :
    opts.progress === ProgressMode.ON
solve_options_endgame_arg(opts::SolveOptions) =
    !opts.use_endgame ? nothing :
    opts.has_custom_endgame ? opts.endgame_options : :auto
solve_options_tracker_arg(opts::SolveOptions) =
    opts.has_custom_tracker ? opts.tracker_options : nothing
solve_options_deflation_arg(opts::SolveOptions) =
    opts.has_custom_deflation ? opts.deflation : nothing
solve_options_detours_arg(opts::SolveOptions) =
    opts.has_custom_detours ? opts.detours : :default
solve_options_expected_arg(opts::SolveOptions) =
    opts.has_expected ? opts.expected : nothing

function dispatch_solve_homotopy_typed(
        @nospecialize(H::AbstractHomotopy),
        @nospecialize(valid::AbstractVector),
        opts::SolveOptions,
    )::Result
    nw = solve_options_workers(opts, H)
    targets = solve_options_targets_sym(opts)
    profile = solve_options_profile_sym(opts)
    eg = solve_options_endgame_arg(opts)
    exp_arg = opts.has_expected ? opts.expected : (eg === nothing ? length(valid) : nothing)
    tr_arg = solve_options_tracker_arg(opts)
    def_arg = solve_options_deflation_arg(opts)
    det_arg = solve_options_detours_arg(opts)
    cert_arg = solve_options_certify_sym(opts)
    verify = solve_options_verify_sym(opts)
    if H isa ParameterHomotopy
        return _solve_homotopy_param_impl(
            H, valid, targets, profile, tr_arg, nothing, verify,
            cert_arg, eg, def_arg, det_arg, exp_arg, opts.rtol,
            1.0e6, :auto, nw, solve_options_tearing_sym(opts)
        )::Result
    end
    return _solve_homotopy_generic_impl(
        H, valid, targets, profile, tr_arg, nothing, verify,
        cert_arg, eg, def_arg, det_arg, exp_arg, opts.rtol, nw
    )::Result
end

struct _TypedHomotopyChecked{O <: SolveOptions} <: Function
    H::Any
    opts::O
end
(f::_TypedHomotopyChecked)(@nospecialize(valid))::Result =
    dispatch_solve_homotopy_typed(f.H, valid, f.opts)

struct _TypedHomotopySolveTask{O <: SolveOptions} <: Function
    H::Any
    starts::Any
    opts::O
end
(t::_TypedHomotopySolveTask)()::Result =
    _with_checked_starts(
    _TypedHomotopyChecked(t.H, t.opts), t.H, t.starts, nothing,
    max(1, solve_options_workers(t.opts, t.H))
)::Result

function _solve_homotopy_typed(
        @nospecialize(H::AbstractHomotopy),
        @nospecialize(starts::AbstractVector),
        opts::SolveOptions,
    )::Result
    targets = solve_options_targets_sym(opts)
    eg = solve_options_endgame_arg(opts)
    exp_arg = opts.has_expected ? opts.expected : (eg === nothing ? length(starts) : nothing)
    prog = solve_options_progress_opt(opts)
    task = _TypedHomotopySolveTask(H, starts, opts)
    run_inner = _InterruptTask(task, opts.catch_interrupt, targets, exp_arg)
    R = Progress.with(run_inner, prog, :solve, H, nothing, :solve)
    return R::Result
end

struct _TypedReusingChecked <: Function
    S::Any
    p::Any
    q::Any
    exp_arg::Any
    rtol::Float64
end
(f::_TypedReusingChecked)(@nospecialize(valid))::Result =
    _solve_reusing_starts_impl(f.S, valid, f.p, f.q, f.exp_arg, f.rtol)::Result

struct _TypedReusingStartsTask <: Function
    S::Any
    starts::Any
    p::Any
    q::Any
    exp_arg::Any
    rtol::Float64
end
(t::_TypedReusingStartsTask)()::Result =
    _with_checked_starts(
    _TypedReusingChecked(t.S, t.p, t.q, t.exp_arg, t.rtol), t.S.base_H, t.starts, t.p,
    max(1, t.S.workers)
)::Result

struct _TypedReusingNoParamTask <: Function
    S::Any
    path_range::Any
    q::Any
    exp_arg::Any
    rtol::Float64
end
(t::_TypedReusingNoParamTask)()::Result =
    _solve_reusing_noparam_impl(
    t.S, t.path_range, false, nothing, nothing, t.q, t.exp_arg, t.rtol
)::Result

function _solve_reusing_starts_typed(
        @nospecialize(S::Solver),
        @nospecialize(starts_in::AbstractVector),
        opts::SolveOptions,
        @nospecialize(start_parameters),
        @nospecialize(target_parameters),
    )::Result
    prog = solve_options_progress_opt(opts)
    if !isnothing(S.ab_initio)
        path_range = _start_indices(S, starts_in)
        exp_arg = solve_options_expected_arg(opts)
        task = _TypedReusingNoParamTask(S, path_range, target_parameters, exp_arg, opts.rtol)
        run_inner = _InterruptTask(task, opts.catch_interrupt, S.targets, exp_arg)
        R = Progress.with(run_inner, prog, :solve, ab_initio_system(S.ab_initio), S.construction_seed, :solve)
        return _with_solver_info(R, S, S.start_system)::Result
    end
    starts = _starts(starts_in)
    bo_chart = S.bootstrap_opts === nothing ? nothing : get(S.bootstrap_opts, :chart, nothing)
    if bo_chart !== nothing && starts !== S.base_starts
        starts = _chart_starts(bo_chart, starts)
    end
    exp_default = S.endgame === nothing ? length(starts) : nothing
    exp_arg = opts.has_expected ? opts.expected : exp_default
    own_starts = starts === S.base_starts &&
        something(start_parameters, S.base_H.p) == S.base_p0
    task = _TypedReusingStartsTask(S, starts, start_parameters, target_parameters, exp_arg, opts.rtol)
    run_inner = _InterruptTask(task, opts.catch_interrupt, S.targets, exp_arg)
    R = Progress.with(run_inner, prog, :solve, S.base_H, S.construction_seed, :solve)
    return _with_solver_info(R, S, own_starts ? S.start_system : :none)::Result
end

"""
    solve(H::AbstractHomotopy, starts, opts::SolveOptions)
    solve(F, starts, opts::SolveOptions; start_parameters, target_parameters, variable_groups = nothing)
    solve(S::Solver, opts::SolveOptions; target_parameters = nothing)
    solve(S::Solver, starts, opts::SolveOptions; start_parameters = nothing, target_parameters = nothing)

Variants of [`solve`](@ref) where the options are given by `opts`. Returns a [`Result`](@ref).
"""
function solve(
        H::AbstractHomotopy, starts::AbstractVector, opts::SolveOptions
    )::Result
    return _solve_homotopy_typed(H, _starts(starts), opts)
end

function solve(
        F::Union{System, InterpretedSystem}, starts::AbstractVector, opts::SolveOptions;
        start_parameters::AbstractVector, target_parameters::AbstractVector,
        variable_groups::Union{Nothing, AbstractVector} = nothing,
    )::Result
    seed = solve_options_seed(opts)
    patched, _, proj_groups = _projective_patch_info(
        F, variable_groups, seed, solve_options_projective_arg(opts)
    )
    if patched !== F
        starts = _chart_starts(_unwrap_modelkit_system(F), patched, starts)
        F = patched
    end
    size(F, 1) >= size(F, 2) || _throw_underdetermined(size(F)...)
    np = ModelKit.nparameters(F)
    length(start_parameters) == np || throw(DimensionMismatch("invalid start_parameters"))
    length(target_parameters) == np || throw(DimensionMismatch("invalid target_parameters"))
    H = ParameterHomotopy(_unwrap_interpreted_system(F), start_parameters, target_parameters)
    R = _solve_homotopy_typed(H, _starts(starts), opts)
    return _with_run_info(R, seed, proj_groups)::Result
end

function solve(
        S::Solver, opts::SolveOptions;
        target_parameters::Union{Nothing, AbstractVector} = nothing,
    )::Result
    exp_arg = solve_options_expected_arg(opts)
    prog = solve_options_progress_opt(opts)
    F = isnothing(S.ab_initio) ? S.base_H : ab_initio_system(S.ab_initio)
    task = _TypedReusingNoParamTask(S, nothing, target_parameters, exp_arg, opts.rtol)
    run_inner = _InterruptTask(task, opts.catch_interrupt, S.targets, exp_arg)
    R = Progress.with(run_inner, prog, :solve, F, S.construction_seed, :solve)
    return _with_solver_info(R, S, S.start_system)::Result
end

function solve(
        S::Solver, starts::AbstractVector, opts::SolveOptions;
        start_parameters::Union{Nothing, AbstractVector} = nothing,
        target_parameters::Union{Nothing, AbstractVector} = nothing,
    )::Result
    return _solve_reusing_starts_typed(S, starts, opts, start_parameters, target_parameters)
end

"""
    result_iterator(H::AbstractHomotopy, starts, opts::SolveOptions = SolveOptions(); bitmask = nothing)
    result_iterator(F, starts, opts::SolveOptions = SolveOptions(); start_parameters, target_parameters, variable_groups = nothing, bitmask = nothing)
    result_iterator(F, alg::AbstractStartSystem, opts::SolveOptions = SolveOptions(); variable_groups = nothing, target_parameters = nothing, bitmask = nothing)

Construct a [`ResultIterator`](@ref). This is similar to [`solve`](@ref) with the option `iterator_only = true`, but the options are given by `opts`.
"""
function result_iterator end

function result_iterator(
        H::AbstractHomotopy, starts::AbstractVector, opts::SolveOptions = SolveOptions();
        bitmask::Union{Nothing, AbstractVector{Bool}} = nothing,
    )::ResultIterator
    it = _stream_homotopy(
        H, _starts(starts), nothing;
        bitmask,
        targets = solve_options_targets_sym(opts),
        profile = solve_options_profile_sym(opts),
        options = solve_options_tracker_arg(opts),
        verify = solve_options_verify_sym(opts),
        certify = solve_options_certify_sym(opts),
        endgame = solve_options_endgame_arg(opts),
        deflation = solve_options_deflation_arg(opts),
        detours = solve_options_detours_arg(opts),
        expected = solve_options_expected_arg(opts),
        rtol = opts.rtol,
        workers = solve_options_workers(opts, H),
    )
    return it::ResultIterator
end

function result_iterator(
        F::Union{System, InterpretedSystem}, starts::AbstractVector,
        opts::SolveOptions = SolveOptions();
        start_parameters::AbstractVector, target_parameters::AbstractVector,
        variable_groups::Union{Nothing, AbstractVector} = nothing,
        bitmask::Union{Nothing, AbstractVector{Bool}} = nothing,
    )::ResultIterator
    seed = solve_options_seed(opts)
    patched, _, proj_groups = _projective_patch_info(
        F, variable_groups, seed, solve_options_projective_arg(opts)
    )
    if patched !== F
        starts = _chart_starts(_unwrap_modelkit_system(F), patched, starts)
        F = patched
    end
    size(F, 1) >= size(F, 2) || _throw_underdetermined(size(F)...)
    np = ModelKit.nparameters(F)
    length(start_parameters) == np || throw(DimensionMismatch("invalid start_parameters"))
    length(target_parameters) == np || throw(DimensionMismatch("invalid target_parameters"))
    H = ParameterHomotopy(_unwrap_interpreted_system(F), start_parameters, target_parameters)
    it = result_iterator(H, _starts(starts), opts; bitmask)
    return _with_run_info(it, seed, proj_groups)::ResultIterator
end

"""
    solve_many(F, starts, targets, opts::SolveOptions = SolveOptions(); start_parameters, variable_groups = nothing)
    solve_many(F, alg::AbstractStartSystem, targets, opts::SolveOptions = SolveOptions(); variable_groups = nothing)

Solve the system `F` for many target parameters. Here, `targets` is a list of target parameters. Returns a `Vector{Result}` with one [`Result`](@ref) for each of them.
"""
function solve_many end

function solve_options_for_nested_sweep(opts::SolveOptions{Tag}, seed::UInt64)::SolveOptions{Tag} where {Tag}
    prog = opts.progress === ProgressMode.ON ? ProgressMode.AUTO : opts.progress
    opts.has_seed && opts.seed == seed && opts.progress === prog && return opts
    return SolveOptions{Tag}(
        opts.workers, true, seed, opts.only_torus, opts.balance,
        opts.scaling, opts.tearing, opts.projective, opts.targets, opts.profile,
        opts.verify, opts.certify, opts.use_endgame, opts.has_custom_endgame,
        opts.endgame_options, opts.has_custom_tracker, opts.tracker_options,
        opts.deflation, opts.has_custom_deflation, opts.detours, opts.has_custom_detours,
        opts.has_expected, opts.expected, opts.rtol, prog,
        opts.catch_interrupt, opts.batch_size, opts.checkpoint_revision
    )
end

function _solve_options_with_progress_off(opts::SolveOptions{Tag})::SolveOptions{Tag} where {Tag}
    opts.progress === ProgressMode.OFF && return opts
    return SolveOptions{Tag}(
        opts.workers, opts.has_seed, opts.seed, opts.only_torus, opts.balance,
        opts.scaling, opts.tearing, opts.projective, opts.targets, opts.profile,
        opts.verify, opts.certify, opts.use_endgame, opts.has_custom_endgame,
        opts.endgame_options, opts.has_custom_tracker, opts.tracker_options,
        opts.deflation, opts.has_custom_deflation, opts.detours, opts.has_custom_detours,
        opts.has_expected, opts.expected, opts.rtol, ProgressMode.OFF,
        opts.catch_interrupt, opts.batch_size, opts.checkpoint_revision
    )
end

ModelKit.@native_nospecializeinfer @noinline function _solve_many_run(
        @nospecialize(F::Union{System, InterpretedSystem}),
        @nospecialize(pts::AbstractVector),
        @nospecialize(targets::AbstractVector),
        opts::SolveOptions,
        @nospecialize(start_parameters::AbstractVector),
        seed::UInt64,
        proj_groups::Union{Nothing, Vector{Vector{Int}}},
    )::Vector{Result}
    nw = max(1, min(solve_options_workers(opts), Threads.nthreads(:default)))
    n_targets = length(targets)
    results_out = Vector{Result}(undef, n_targets)
    n_targets == 0 && return results_out

    if Progress.observing(:solve)
        Progress.emit(
            :plan; homotopy = "Parameter Homotopy", paths = length(pts) * n_targets,
            workers = nw
        )
    end
    counter = _parameter_progress(n_targets)
    inner_opts = _solve_options_with_progress_off(opts)
    scope = get(task_local_storage(), _InterruptScope, nothing)
    if isnothing(scope) && nw > 1 && n_targets > 1 && (n_targets >= nw || length(pts) < 4 * nw)
        nt = min(nw, n_targets)
        inner_w = max(1, nw ÷ nt)
        S1 = Solver(
            F;
            start_parameters,
            only_torus = opts.only_torus,
            balance = opts.balance,
            scaling = solve_options_scaling_sym(opts),
            projective = false,
            seed,
            workers = inner_w,
            targets = solve_options_targets_sym(opts),
            profile = solve_options_profile_sym(opts),
            options = solve_options_tracker_arg(opts),
            verify = solve_options_verify_sym(opts),
            certify = solve_options_certify_sym(opts),
            endgame = solve_options_endgame_arg(opts),
            deflation = solve_options_deflation_arg(opts),
            detours = solve_options_detours_arg(opts),
            rtol = opts.rtol,
            tearing = solve_options_tearing_sym(opts),
        )
        Ss = Vector{typeof(S1)}(undef, nt)
        Ss[1] = S1
        with_single_blas_thread() do
            @sync for k in 2:nt
                Threads.@spawn :default begin
                    Ss[k] = Solver(
                        worker_system(S1.base_H.F);
                        start_parameters,
                        only_torus = opts.only_torus,
                        balance = opts.balance,
                        scaling = solve_options_scaling_sym(opts),
                        projective = false,
                        seed,
                        workers = inner_w,
                        targets = solve_options_targets_sym(opts),
                        profile = solve_options_profile_sym(opts),
                        options = solve_options_tracker_arg(opts),
                        verify = solve_options_verify_sym(opts),
                        certify = solve_options_certify_sym(opts),
                        endgame = solve_options_endgame_arg(opts),
                        deflation = solve_options_deflation_arg(opts),
                        detours = solve_options_detours_arg(opts),
                        rtol = opts.rtol,
                        tearing = solve_options_tearing_sym(opts),
                    )
                end
            end
        end
        each_path(Ss, n_targets) do Sw, idx
            R = _solve_reusing_starts_typed(Sw, pts, inner_opts, start_parameters, targets[idx])
            R_out = _with_run_info(R, seed, proj_groups)::Result
            results_out[idx] = R_out
            counter === nothing || Progress.advance_paths!(counter; _target_counts(R_out)...)
        end
        Progress.finish_paths!(counter)
        return results_out
    end

    S = Solver(
        F;
        start_parameters,
        only_torus = opts.only_torus,
        balance = opts.balance,
        scaling = solve_options_scaling_sym(opts),
        projective = false,
        seed,
        workers = nw,
        targets = solve_options_targets_sym(opts),
        profile = solve_options_profile_sym(opts),
        options = solve_options_tracker_arg(opts),
        verify = solve_options_verify_sym(opts),
        certify = solve_options_certify_sym(opts),
        endgame = solve_options_endgame_arg(opts),
        deflation = solve_options_deflation_arg(opts),
        detours = solve_options_detours_arg(opts),
        rtol = opts.rtol,
        tearing = solve_options_tearing_sym(opts),
    )
    for i in eachindex(targets)
        R = _solve_reusing_starts_typed(S, pts, inner_opts, start_parameters, targets[i])
        R_out = _with_run_info(R, seed, proj_groups)::Result
        results_out[i] = R_out
        counter === nothing || Progress.advance_paths!(counter; _target_counts(R_out)...)
    end
    Progress.finish_paths!(counter)
    return results_out
end

@inline _is_solve_from_starts_meta_key(k::Symbol)::Bool =
    k in _SOLVE_FROM_STARTS_KEYS || k === :iterator_only || k === :bitmask ||
    k === :stop_early_cb || k === :checkpoints

function _can_solve_many_from_dict(d::Dict{Symbol, Any})::Bool
    for k in keys(d)
        _is_solve_from_starts_meta_key(k) && continue
        if k === :options || k === :tracker_options || !(k in _SOLVE_OPTIONS_KWS)
            return false
        end
    end
    return true
end

function _dict_to_param_sweep_options(d::Dict{Symbol, Any})::SolveOptions{Nothing}
    has_extra = false
    for k in keys(d)
        if !_is_solve_from_starts_meta_key(k)
            has_extra = true
            break
        end
    end
    if !has_extra
        return SolveOptions(
            0, false, UInt64(0), false, false,
            ScalingMode.AUTO, TearingMode.SAFE, ProjectiveMode.AUTO,
            TargetMode.ISOLATED, ProfileMode.DEFAULT, VerifyMode.RETRACKED,
            CertifyMode.AUTO, true, false, EndgameOptions(),
            false, TrackerOptions(), DeflationOptions(), false, DetourOptions(), false,
            false, 0, 1.0e-6, ProgressMode.AUTO, false, 64, 1
        )
    end
    d_h = Dict{Symbol, Any}()
    for (k, v) in d
        _is_solve_from_starts_meta_key(k) || (d_h[k] = v)
    end
    haskey(d_h, :tearing) || (d_h[:tearing] = :safe)
    return _build_solve_options(TrackerOptions(), false, d_h)
end

function solve_many(
        F::Union{System, InterpretedSystem},
        starts::AbstractVector,
        targets::AbstractVector,
        opts::SolveOptions = SolveOptions();
        start_parameters::AbstractVector,
        variable_groups::Union{Nothing, AbstractVector} = nothing,
    )::Vector{Result}
    seed = solve_options_seed(opts)
    patched, _, proj_groups = _projective_patch_info(
        F, variable_groups, seed, solve_options_projective_arg(opts)
    )
    if patched !== F
        starts = _chart_starts(_unwrap_modelkit_system(F), patched, starts)
        F = patched
    end
    size(F, 1) >= size(F, 2) || _throw_underdetermined(size(F)...)
    np = ModelKit.nparameters(F)
    length(start_parameters) == np || throw(DimensionMismatch("invalid start_parameters"))
    for i in eachindex(targets)
        length(targets[i]) == np || throw(DimensionMismatch("invalid target_parameters"))
    end
    pts = _starts(starts)
    prog = solve_options_progress_opt(opts)
    return Progress.with(prog, :solve, F, seed, :solve) do
        _solve_many_run(F, pts, targets, opts, start_parameters, seed, proj_groups)
    end::Vector{Result}
end

function solve(
        G::Union{System, InterpretedSystem},
        F::Union{System, InterpretedSystem},
        starts::AbstractVector,
        opts::SolveOptions,
    )::Result
    seed = solve_options_seed(opts)
    rng = Random.Xoshiro(seed)
    γ = cis(2π * rand(rng))
    H = StraightLineHomotopy(_unwrap_interpreted_system(G), _unwrap_interpreted_system(F); gamma = γ)
    R = _solve_homotopy_typed(H, _starts(starts), opts)
    return _with_seed(R, seed)
end

function solve(
        H::ModelKit.Homotopy,
        starts::AbstractVector,
        opts::SolveOptions,
    )::Result
    seed = solve_options_seed(opts)
    R = _solve_homotopy_typed(InterpretedHomotopy(H), _starts(starts), opts)
    return _with_seed(R, seed)
end

function solve(
        F::Union{System, InterpretedSystem},
        L::LinearSubspace,
        opts::SolveOptions,
    )::Result
    seed = solve_options_seed(opts)
    R = solve(
        F;
        target_subspace = L,
        seed,
        only_torus = opts.only_torus,
        balance = opts.balance,
        scaling = solve_options_scaling_sym(opts),
        workers = solve_options_workers(opts),
        targets = solve_options_targets_sym(opts),
        profile = solve_options_profile_sym(opts),
        options = solve_options_tracker_arg(opts),
        verify = solve_options_verify_sym(opts),
        certify = solve_options_certify_sym(opts),
        endgame = solve_options_endgame_arg(opts),
        deflation = solve_options_deflation_arg(opts),
        detours = solve_options_detours_arg(opts),
        expected = solve_options_expected_arg(opts),
        rtol = opts.rtol,
        tearing = solve_options_tearing_sym(opts),
        projective = solve_options_projective_arg(opts),
        progress = solve_options_progress_opt(opts),
        catch_interrupt = opts.catch_interrupt,
        batch_size = opts.batch_size,
        checkpoint_revision = opts.checkpoint_revision,
    )
    return R::Result
end

function Solver(
        F::Union{System, InterpretedSystem},
        opts::SolveOptions;
        start_parameters::Union{Nothing, AbstractVector} = nothing,
        target_parameters::Union{Nothing, AbstractVector} = nothing,
        path::Symbol = :linear,
    )
    return Solver(
        F;
        start_parameters,
        target_parameters,
        path,
        only_torus = opts.only_torus,
        balance = opts.balance,
        scaling = solve_options_scaling_sym(opts),
        seed = opts.has_seed ? opts.seed : nothing,
        projective = solve_options_projective_arg(opts),
        workers = solve_options_workers(opts),
        targets = solve_options_targets_sym(opts),
        profile = solve_options_profile_sym(opts),
        options = solve_options_tracker_arg(opts),
        verify = solve_options_verify_sym(opts),
        certify = solve_options_certify_sym(opts),
        endgame = solve_options_endgame_arg(opts),
        deflation = solve_options_deflation_arg(opts),
        detours = solve_options_detours_arg(opts),
        rtol = opts.rtol,
        tearing = solve_options_tearing_sym(opts),
    )
end

export CertifyOptions, certify_summary

"""
    CertifyOptions(; level = CertifyMode.FULL, max_precision = 256, workers = 0,
        threading = nothing, batch_size = 256, refine_solution = true,
        projective = ProjectiveMode.AUTO, progress = ProgressMode.AUTO)

A data structure for the options of [`certify`](@ref) and [`certify_summary`](@ref). See [`certify`](@ref) for their meaning.
With `workers = 0` all available threads are used.
"""
struct CertifyOptions
    level::CertifyMode.T
    max_precision::Int
    workers::Int
    batch_size::Int
    refine_solution::Bool
    projective::ProjectiveMode.T
    progress::ProgressMode.T
end

function Base.show(io::IO, opts::CertifyOptions)
    print(io, "CertifyOptions(level=")
    show(io, opts.level)
    print(
        io, ", max_precision=", opts.max_precision,
        ", workers=", opts.workers, ", batch_size=", opts.batch_size, ")"
    )
    return nothing
end

const _CERTIFY_OPTIONS_KWS = (
    :level, :max_precision, :workers, :threading, :batch_size,
    :refine_solution, :projective, :progress, :show_progress,
)

@inline _default_certify_options() = CertifyOptions(
    CertifyMode.FULL, CERTIFY_MAX_PRECISION, 0, 256, true, ProjectiveMode.AUTO, ProgressMode.AUTO
)

Base.@nospecializeinfer function CertifyOptions(; kw...)::CertifyOptions
    isempty(kw) && return _default_certify_options()
    return _build_certify_options(kw)
end

Base.@nospecializeinfer @noinline function _build_certify_options(@nospecialize(kw))::CertifyOptions
    level = CertifyMode.FULL
    max_precision = CERTIFY_MAX_PRECISION
    workers = nothing
    threading = nothing
    batch_size = 256
    refine_solution = true
    projective = ProjectiveMode.AUTO
    progress = ProgressMode.AUTO
    show_progress = nothing
    for (k, v) in pairs(kw)
        if k === :level
            level = _as_certify_mode(v)
            level === CertifyMode.FULL || level === CertifyMode.MILD ||
                throw(ArgumentError("CertifyOptions level must be CertifyMode.FULL or CertifyMode.MILD"))
        elseif k === :max_precision
            max_precision = Int(v)
        elseif k === :workers
            workers = v
        elseif k === :threading
            threading = v
        elseif k === :batch_size
            batch_size = Int(v)
        elseif k === :refine_solution
            refine_solution = Bool(v)
        elseif k === :projective
            projective = _as_projective_mode(v)
        elseif k === :progress
            progress = _as_progress_mode(v)
        elseif k === :show_progress
            show_progress = v
        else
            _unknown_keyword(:CertifyOptions, k, _CERTIFY_OPTIONS_KWS)
        end
    end
    w = (workers === nothing && threading === nothing) ? 0 : Int(_worker_count(workers, threading))
    prog = show_progress === nothing ? progress : _as_progress_mode(show_progress)
    batch_size > 0 || throw(ArgumentError("batch_size must be positive"))
    max_precision > 0 || throw(ArgumentError("max_precision must be positive"))
    return CertifyOptions(level, max_precision, w, batch_size, refine_solution, projective, prog)
end

@inline _certify_level_sym(m::CertifyMode.T) = m === CertifyMode.MILD ? :mild : :full

function _certify_typed_extract(xs, variable_groups)
    if xs isa Result
        recs = results(xs)
        all(is_finite, recs) || throw(ArgumentError("only finite endpoints can be certified"))
        pts = [isnothing(r.x_ext) ? r.x : r.x_ext for r in recs]
        groups = isempty(recs) ? variable_groups :
            (isnothing(variable_groups) ? first(recs).projective_groups : variable_groups)
        isempty(recs) || all(r -> r.projective_groups == first(recs).projective_groups, recs) ||
            throw(ArgumentError("inconsistent projective variable groups"))
        return pts, groups
    elseif xs isa PathResult
        is_finite(xs) || throw(ArgumentError("only finite endpoints can be certified"))
        pt = isnothing(xs.x_ext) ? xs.x : xs.x_ext
        groups = isnothing(variable_groups) ? xs.projective_groups : variable_groups
        return [pt], groups
    elseif xs isa AbstractVector{PathResult}
        all(is_finite, xs) || throw(ArgumentError("only finite endpoints can be certified"))
        pts = [isnothing(r.x_ext) ? r.x : r.x_ext for r in xs]
        groups = isempty(xs) ? variable_groups :
            (isnothing(variable_groups) ? first(xs).projective_groups : variable_groups)
        isempty(xs) || all(r -> r.projective_groups == first(xs).projective_groups, xs) ||
            throw(ArgumentError("inconsistent projective variable groups"))
        return pts, groups
    elseif xs isa AbstractVector{<:Number}
        return [xs], variable_groups
    end
    return xs, variable_groups
end

"""
    certify(F, solutions, opts::CertifyOptions; target_parameters = nothing, cache = nothing, variable_groups = nothing)

A variant of [`certify`](@ref) where the options are given by `opts`. Returns a [`CertificationResult`](@ref).
"""
function certify(
        F::Union{System, InterpretedSystem},
        xs,
        opts::CertifyOptions;
        target_parameters::Union{Nothing, AbstractVector} = nothing,
        cache::Union{Nothing, CertifyCache} = nothing,
        variable_groups::Union{Nothing, AbstractVector} = nothing,
    )::CertificationResult
    G = F isa System ? (isnothing(cache) ? InterpretedSystem(F) : Certification.checked_cache_system(F, cache)) : F
    pts, groups = _certify_typed_extract(xs, variable_groups)
    w = opts.workers == 0 ? nothing : opts.workers
    prog = opts.progress === ProgressMode.OFF ? false :
        opts.progress === ProgressMode.ON ? true : :auto
    proj = opts.projective === ProjectiveMode.AUTO ?
        (size(G, 1) < size(G, 2) || !isnothing(groups)) :
        (opts.projective === ProjectiveMode.PROJECTIVE)
    return _certify_inputs_run(
        G, pts, target_parameters, _certify_level_sym(opts.level), opts.max_precision,
        w, nothing, prog, nothing, nothing, _default_workers(), false, opts.batch_size,
        cache, opts.refine_solution, proj, groups
    )::CertificationResult
end

"""
    certify_summary(F, solutions, opts::CertifyOptions = CertifyOptions(); target_parameters = nothing, cache = nothing, variable_groups = nothing)

Certify the given solutions and return only a [`CertificationSummary`](@ref) and not the certificates. This is useful for a large number of solutions.
See also [`certify`](@ref).
"""
function certify_summary(
        F::Union{System, InterpretedSystem},
        xs,
        opts::CertifyOptions = CertifyOptions();
        target_parameters::Union{Nothing, AbstractVector} = nothing,
        cache::Union{Nothing, CertifyCache} = nothing,
        variable_groups::Union{Nothing, AbstractVector} = nothing,
    )::CertificationSummary
    G = F isa System ? (isnothing(cache) ? InterpretedSystem(F) : Certification.checked_cache_system(F, cache)) : F
    pts, groups = _certify_typed_extract(xs, variable_groups)
    w = opts.workers == 0 ? nothing : opts.workers
    prog = opts.progress === ProgressMode.OFF ? false :
        opts.progress === ProgressMode.ON ? true : :auto
    proj = opts.projective === ProjectiveMode.AUTO ?
        (size(G, 1) < size(G, 2) || !isnothing(groups)) :
        (opts.projective === ProjectiveMode.PROJECTIVE)
    return _certify_inputs_run(
        G, pts, target_parameters, _certify_level_sym(opts.level), opts.max_precision,
        w, nothing, prog, nothing, nothing, _default_workers(), true, opts.batch_size,
        cache, opts.refine_solution, proj, groups
    )::CertificationSummary
end
