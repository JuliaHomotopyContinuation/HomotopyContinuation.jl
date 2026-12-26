export SolveTargets, SolveProfile, VerifyMode, CertifyMode,
    TearingMode, ScalingMode, NormalizePath, PathKind,
    EndgameMode, DetourMode,
    SolveOptions, StartSystemOptions

public default_solve_options

"""
    SolveTargets

Scoped enum selecting which target solutions [`solve`](@ref) seeks:
- `SolveTargets.Isolated` (default): regular and isolated singular solutions, dropping positive-dimensional components early.
- `SolveTargets.Regular`: non-singular solutions only.
- `SolveTargets.All`: all finite endpoints, retaining positive-dimensional witness clusters.
"""
@enumx SolveTargets Isolated Regular All

"""
    SolveProfile

Scoped enum selecting the accuracy/speed preset for [`solve`](@ref):
`SolveProfile.Default`, `SolveProfile.Fast`, or `SolveProfile.Thorough`.
"""
@enumx SolveProfile Default Fast Thorough

"""
    VerifyMode

Scoped enum selecting reverse-tracking verification in [`solve`](@ref):
`VerifyMode.None`, `VerifyMode.Retracked` (default), or `VerifyMode.All`.
"""
@enumx VerifyMode None Retracked All

"""
    CertifyMode

Scoped enum selecting endpoint certification level in [`solve`](@ref):
`CertifyMode.Auto` (default), `CertifyMode.None`, `CertifyMode.Mild`, or `CertifyMode.Full`.
"""
@enumx CertifyMode Auto None Mild Full

"""
    TearingMode

Scoped enum selecting pre-solve symbolic tearing in [`solve`](@ref):
`TearingMode.Safe` (default), `TearingMode.Aggressive`, `TearingMode.None`, or `TearingMode.Auto`.
"""
@enumx TearingMode Safe Aggressive None Auto

"""
    ScalingMode

Scoped enum selecting power-of-2 torus preconditioning in ab-initio [`solve`](@ref):
`ScalingMode.Auto` (default) or `ScalingMode.None`.
"""
@enumx ScalingMode Auto None

"""
    NormalizePath

Scoped enum selecting parameter-scale normalization strategy in [`solve`](@ref):
`NormalizePath.Auto` (default), `NormalizePath.TwoStage`, or `NormalizePath.Geometric`.
"""
@enumx NormalizePath Auto TwoStage Geometric

"""
    PathKind

Scoped enum selecting the parameter-space path geometry in [`Solver`](@ref):
`PathKind.Linear` (default), `PathKind.Geometric`, or `PathKind.Arc`.
"""
@enumx PathKind Linear Geometric Arc

"""
    EndgameMode

Scoped enum selecting endgame activation in [`SolveOptions`](@ref):
`EndgameMode.Auto` (default), `EndgameMode.Disabled`, or `EndgameMode.Custom`.
"""
@enumx EndgameMode Auto Disabled Custom

"""
    DetourMode

Scoped enum selecting complex detour activation in [`SolveOptions`](@ref):
`DetourMode.Default` (default), `DetourMode.Disabled`, `DetourMode.Local`, or `DetourMode.Custom`.
"""
@enumx DetourMode Default Disabled Local Custom

struct _Unset end
const _UNSET = _Unset()

const _EXPECTED_AUTO = -1
const _EXPECTED_NONE = -2

@inline _as_solve_targets(x::SolveTargets.T) = x
function _as_solve_targets(s::Symbol)::SolveTargets.T
    s === :isolated && return SolveTargets.Isolated
    s === :regular && return SolveTargets.Regular
    s === :all && return SolveTargets.All
    throw(ArgumentError("targets must be :regular, :isolated or :all, got :$s"))
end

@inline function _to_symbol(x::SolveTargets.T)::Symbol
    x === SolveTargets.Isolated && return :isolated
    x === SolveTargets.Regular && return :regular
    return :all
end

@inline _as_solve_profile(x::SolveProfile.T) = x
function _as_solve_profile(s::Symbol)::SolveProfile.T
    s === :default && return SolveProfile.Default
    s === :fast && return SolveProfile.Fast
    s === :thorough && return SolveProfile.Thorough
    throw(ArgumentError("profile must be :fast, :default or :thorough, got :$s"))
end

@inline function _to_symbol(x::SolveProfile.T)::Symbol
    x === SolveProfile.Default && return :default
    x === SolveProfile.Fast && return :fast
    return :thorough
end

@inline _as_verify_mode(x::VerifyMode.T) = x
function _as_verify_mode(s::Symbol)::VerifyMode.T
    s === :none && return VerifyMode.None
    s === :retracked && return VerifyMode.Retracked
    s === :all && return VerifyMode.All
    throw(ArgumentError("verify must be :none, :retracked or :all"))
end

@inline function _to_symbol(x::VerifyMode.T)::Symbol
    x === VerifyMode.None && return :none
    x === VerifyMode.Retracked && return :retracked
    return :all
end

@inline _as_certify_mode(x::CertifyMode.T) = x
@inline _as_certify_mode(::Nothing) = CertifyMode.Auto
function _as_certify_mode(s::Symbol)::CertifyMode.T
    s === :auto && return CertifyMode.Auto
    s === :none && return CertifyMode.None
    s === :mild && return CertifyMode.Mild
    s === :full && return CertifyMode.Full
    throw(ArgumentError("certify must be :auto, :none, :mild or :full"))
end

@inline function _to_symbol(x::CertifyMode.T)::Symbol
    x === CertifyMode.None && return :none
    x === CertifyMode.Mild && return :mild
    x === CertifyMode.Full && return :full
    return :auto
end

@inline _as_tearing_mode(x::TearingMode.T) = x
function _as_tearing_mode(s::Symbol)::TearingMode.T
    s === :safe && return TearingMode.Safe
    s === :aggressive && return TearingMode.Aggressive
    s === :none && return TearingMode.None
    s === :auto && return TearingMode.Auto
    throw(ArgumentError("tearing must be :safe, :aggressive, :none or :auto"))
end

@inline _as_scaling_mode(x::ScalingMode.T) = x
function _as_scaling_mode(s::Symbol)::ScalingMode.T
    s === :auto && return ScalingMode.Auto
    s === :none && return ScalingMode.None
    throw(ArgumentError("scaling must be :auto or :none, got :$s"))
end

@inline _as_normalize_path(x::NormalizePath.T) = x
function _as_normalize_path(s::Symbol)::NormalizePath.T
    s === :auto && return NormalizePath.Auto
    s === :two_stage && return NormalizePath.TwoStage
    s === :geometric && return NormalizePath.Geometric
    throw(ArgumentError("normalize_path must be :auto, :two_stage or :geometric"))
end

@inline _as_path_kind(x::PathKind.T) = x
function _as_path_kind(s::Symbol)::PathKind.T
    s === :linear && return PathKind.Linear
    s === :geometric && return PathKind.Geometric
    s === :arc && return PathKind.Arc
    throw(ArgumentError("invalid parameter path :$s"))
end

@inline function _to_symbol(x::PathKind.T)::Symbol
    x === PathKind.Linear && return :linear
    x === PathKind.Geometric && return :geometric
    return :arc
end

const _DEFAULT_TRACKER_OPTIONS = TrackerOptions()
const _DEFAULT_ENDGAME_OPTIONS = EndgameOptions()
const _DEFAULT_DEFLATION_OPTIONS = DeflationOptions()
const _DEFAULT_DETOUR_OPTIONS = DetourOptions()

@inline function _normalize_endgame(x::EndgameMode.T)::Tuple{EndgameMode.T, EndgameOptions}
    x === EndgameMode.Custom &&
        throw(ArgumentError("pass an EndgameOptions instance for custom endgame"))
    return (x, _DEFAULT_ENDGAME_OPTIONS)
end
@inline _normalize_endgame(::Nothing)::Tuple{EndgameMode.T, EndgameOptions} =
    (EndgameMode.Disabled, _DEFAULT_ENDGAME_OPTIONS)
@inline _normalize_endgame(flag::Bool)::Tuple{EndgameMode.T, EndgameOptions} =
    (flag ? EndgameMode.Auto : EndgameMode.Disabled, _DEFAULT_ENDGAME_OPTIONS)
@inline _normalize_endgame(eg::EndgameOptions)::Tuple{EndgameMode.T, EndgameOptions} =
    (EndgameMode.Custom, eg)
function _normalize_endgame(s::Symbol)::Tuple{EndgameMode.T, EndgameOptions}
    s === :auto && return (EndgameMode.Auto, _DEFAULT_ENDGAME_OPTIONS)
    throw(ArgumentError("endgame must be :auto, nothing, Bool, EndgameMode, or EndgameOptions"))
end

@inline function _normalize_detours(x::DetourMode.T)::Tuple{DetourMode.T, DetourOptions}
    x === DetourMode.Custom &&
        throw(ArgumentError("pass a DetourOptions instance for custom detours"))
    return (x, _DEFAULT_DETOUR_OPTIONS)
end
@inline _normalize_detours(d::DetourOptions)::Tuple{DetourMode.T, DetourOptions} =
    (DetourMode.Custom, d)
function _normalize_detours(s::Symbol)::Tuple{DetourMode.T, DetourOptions}
    s === :default && return (DetourMode.Default, _DEFAULT_DETOUR_OPTIONS)
    s === :none && return (DetourMode.Disabled, _DEFAULT_DETOUR_OPTIONS)
    s === :local && return (DetourMode.Local, _DEFAULT_DETOUR_OPTIONS)
    throw(ArgumentError("detours mode must be :default, :none, :local, or DetourOptions, got :$s"))
end

@inline _normalize_retrack(::Nothing) = (false, ())
@inline _normalize_retrack(::Tuple{}) = (true, ())
@inline _normalize_retrack(r::Tuple) = (true, r)
@inline _normalize_retrack(r::AbstractVector{TrackerOptions{T}}) where {T} =
    (true, Vector{TrackerOptions{T}}(r))
function _normalize_retrack(r)
    isempty(r) && return (true, ())
    return (true, [o for o in r])
end

@inline _normalize_expected(::_Unset)::Int = _EXPECTED_AUTO
@inline _normalize_expected(::Nothing)::Int = _EXPECTED_NONE
function _normalize_expected(expected)::Int
    n = Int(expected)
    n >= 0 || throw(ArgumentError("expected must be non-negative, got $n"))
    return n
end

# Canonical EnumX-typed preset constructors. The Symbol overloads delegate here
# so there is one implementation per preset and internal Core dispatch never
# round-trips through `Symbol`.
function EndgameOptions(targets::SolveTargets.T, profile::SolveProfile.T = SolveProfile.Default; kw...)
    prof = if profile === SolveProfile.Fast
        (
            confirm = :finite, confirm_budget = 800, max_unclosed_radii = 2, max_total_cost = 6_000,
            max_dd_steps = 300, max_qd_steps = 30, max_cost_units = 8_000,
            max_winding_search = 32,
        )
    elseif profile === SolveProfile.Default
        (
            confirm_budget = 2_000, max_unclosed_radii = 3, max_total_cost = 20_000,
            max_winding_search = 64,
        )
    else
        (
            confirm = :all, confirm_budget = 4_000, max_unclosed_radii = 8, max_total_cost = 100_000,
            max_dd_steps = 1_500, max_qd_steps = 250, max_cost_units = 150_000,
            max_qd_retries = 2, max_qd_detours = 6,
            max_winding_search = 128, allow_cauchy_qd = true, rational_recovery_budget = 2048,
        )
    end
    targ = if targets === SolveTargets.Regular
        (
            confirm = :all, run_puiseux = false, run_cauchy = false, chart_mode = :rescue_only,
            drop_positive_dim = true, check_cycles = false,
        )
    elseif targets === SolveTargets.Isolated
        (
            run_puiseux = true, run_cauchy = true, chart_mode = :fast_infinity,
            drop_positive_dim = true, check_cycles = true,
        )
    else
        (
            confirm = :all, run_puiseux = true, run_cauchy = true, chart_mode = :full,
            drop_positive_dim = false, check_cycles = true,
        )
    end
    base = merge(prof, targ)
    merged = merge(base, values(kw))
    # Keep the automatic work allowance for a larger confirmation budget.
    # Respect explicit limits for both the search and the individual attempt.
    if !haskey(kw, :max_total_cost) && merged.confirm_budget > prof.confirm_budget
        merged = merge(merged, (max_total_cost = max(merged.max_total_cost, 15 * merged.confirm_budget),))
        if !haskey(kw, :max_cost_units)
            merged = merge(
                merged, (
                    max_cost_units = max(
                        get(merged, :max_cost_units, 25_000),
                        merged.max_total_cost
                    ),
                )
            )
        end
    end
    return EndgameOptions(; merged...)
end

function DeflationOptions(targets::SolveTargets.T, profile::SolveProfile.T = SolveProfile.Default; kw...)
    prof = if profile === SolveProfile.Fast
        (max_stages = 2, max_vars = 32)
    elseif profile === SolveProfile.Default
        (max_stages = 3, max_vars = 48)
    else
        (max_stages = 4, max_vars = 64)
    end
    targ = if targets === SolveTargets.Regular
        (enabled = false, drop_positive_dim = true, polish_positive_dim = false)
    elseif targets === SolveTargets.Isolated
        (enabled = true, drop_positive_dim = true, polish_positive_dim = false)
    else
        (enabled = true, drop_positive_dim = false, polish_positive_dim = true)
    end
    return DeflationOptions(; merge(merge(prof, targ), values(kw))...)
end

function DetourOptions(profile::SolveProfile.T; mode::Union{Nothing, Symbol} = nothing, kw...)
    prof = if profile === SolveProfile.Fast
        (mode = :local, max_radii = 1, max_chords = 2)
    elseif profile === SolveProfile.Default
        (mode = :local, max_radii = 2, max_chords = 4)
    else
        (mode = :local, max_radii = 4, max_chords = 8)
    end
    m = mode === nothing ? prof.mode : mode
    m in (:none, :local) ||
        throw(ArgumentError("detours mode must be :none or :local, got :$m"))
    return DetourOptions(; merge(merge(prof, (mode = m,)), values(kw))...)
end

function resolve_detour_options(mode::DetourMode.T, custom::DetourOptions, profile::SolveProfile.T)::DetourOptions
    mode === DetourMode.Custom && return custom
    mode === DetourMode.Disabled && return DetourOptions(profile; mode = :none)
    mode === DetourMode.Local && return DetourOptions(profile; mode = :local)
    return DetourOptions(profile)
end

function first_pass_options(profile::SolveProfile.T)::TrackerOptions{Nothing}
    profile === SolveProfile.Fast && return TrackerOptions(
        :fast; β_τ = 0.8, max_steps = 2_000, max_dd_steps = 300,
        max_qd_steps = 30, regular = _REGULAR_DEFAULT
    )
    profile === SolveProfile.Default && return DEFAULT_FIRST_PASS
    return TrackerOptions(
        :thorough; β_τ = 0.6, max_steps = 5_000, max_dd_steps = 1_500,
        max_qd_steps = 250, regular = _REGULAR_DEFAULT
    )
end

function default_retrack(profile::SolveProfile.T)::Vector{TrackerOptions{Nothing}}
    profile === SolveProfile.Fast && return TrackerOptions{Nothing}[TrackerOptions(:fast)]
    profile === SolveProfile.Default && return TrackerOptions{Nothing}[DEFAULT_RETRACK...]
    return TrackerOptions{Nothing}[TrackerOptions(:thorough), TrackerOptions(:thorough; β_τ = 0.1)]
end

"""
    SolveOptions(; targets = SolveTargets.Isolated, profile = SolveProfile.Default, ...)

Concrete typed configuration for [`solve`](@ref) and [`Solver`](@ref) in
`HomotopyContinuationCore`. All mode fields use scoped `EnumX` enums
(`SolveTargets`, `SolveProfile`, `VerifyMode`, `CertifyMode`, `EndgameMode`,
`DetourMode`, `NormalizePath`, `TearingMode`) with concrete, `Union`-free fields.
"""
struct SolveOptions{Tag, R, CP}
    targets::SolveTargets.T
    profile::SolveProfile.T
    use_custom_options::Bool
    options::TrackerOptions{Tag}
    use_custom_retrack::Bool
    retrack::R
    verify::VerifyMode.T
    certify::CertifyMode.T
    endgame_mode::EndgameMode.T
    endgame::EndgameOptions
    use_custom_deflation::Bool
    deflation::DeflationOptions
    detour_mode::DetourMode.T
    detours::DetourOptions
    expected::Int
    rtol::Float64
    normalize::Float64
    normalize_path::NormalizePath.T
    workers::Int
    tearing::TearingMode.T
    checkpoints::CP
    batch_size::Int
    checkpoint_revision::Int
end

@inline _expected_or_nothing(opts::SolveOptions) = opts.expected < 0 ? nothing : opts.expected
@inline function _resolve_expected(opts::SolveOptions, default_val)
    opts.expected == _EXPECTED_AUTO && return default_val
    opts.expected == _EXPECTED_NONE && return nothing
    return opts.expected
end

function SolveOptions(;
        targets = SolveTargets.Isolated,
        profile = SolveProfile.Default,
        options = _UNSET,
        tracker_options = nothing,
        retrack = nothing,
        verify = VerifyMode.Retracked,
        certify = CertifyMode.Auto,
        endgame = _UNSET,
        endgame_options = nothing,
        deflation = nothing,
        detours = DetourMode.Default,
        expected = _UNSET,
        rtol::Real = 1.0e-6,
        normalize::Real = 1.0e6,
        normalize_path = NormalizePath.Auto,
        workers = nothing,
        threading = nothing,
        tearing = TearingMode.Safe,
        checkpoints = nothing,
        batch_size::Integer = 64,
        checkpoint_revision::Integer = 1,
        compile = nothing,
    )
    isnothing(compile) || _legacy_compile(compile, :solve)
    eff_workers = Int(_worker_count(workers, threading))
    eff_workers > 0 || throw(ArgumentError("workers must be positive"))
    bs = Int(batch_size)
    bs > 0 || throw(ArgumentError("batch_size must be positive"))
    use_custom_opts, opts_val = if !isnothing(tracker_options)
        options === _UNSET || throw(ArgumentError("use either options or tracker_options"))
        o = tracker_options isa NamedTuple ? _tracker_options(; tracker_options...) : tracker_options
        (true, o::TrackerOptions)
    elseif options === _UNSET || options === nothing
        (false, _DEFAULT_TRACKER_OPTIONS)
    else
        (true, options::TrackerOptions)
    end
    use_custom_ret, ret_val = _normalize_retrack(retrack)
    t_mode = _as_solve_targets(targets)
    p_mode = _as_solve_profile(profile)
    eg_in = if !isnothing(endgame_options)
        endgame === _UNSET || throw(ArgumentError("use either endgame or endgame_options"))
        if endgame_options isa NamedTuple
            t_sym, eg_nt = _endgame_options(_to_symbol(t_mode), _to_symbol(p_mode); endgame_options...)
            t_mode = _as_solve_targets(t_sym)
            eg_nt
        else
            endgame_options
        end
    else
        endgame === _UNSET ? EndgameMode.Auto : endgame
    end
    eg_mode, eg_val = _normalize_endgame(eg_in)
    use_custom_def = deflation !== nothing
    def_val = deflation === nothing ? _DEFAULT_DEFLATION_OPTIONS : deflation::DeflationOptions
    det_mode, det_val = _normalize_detours(detours)
    return SolveOptions(
        t_mode,
        p_mode,
        use_custom_opts,
        opts_val,
        use_custom_ret,
        ret_val,
        _as_verify_mode(verify),
        _as_certify_mode(certify),
        eg_mode,
        eg_val,
        use_custom_def,
        def_val,
        det_mode,
        det_val,
        _normalize_expected(expected),
        Float64(rtol),
        Float64(normalize),
        _as_normalize_path(normalize_path),
        eff_workers,
        _as_tearing_mode(tearing),
        checkpoints,
        bs,
        Int(checkpoint_revision),
    )
end

function _merge_solve_options(
        base::SolveOptions;
        targets = _UNSET,
        profile = _UNSET,
        options = _UNSET,
        tracker_options = nothing,
        retrack = _UNSET,
        verify = _UNSET,
        certify = _UNSET,
        endgame = _UNSET,
        endgame_options = nothing,
        deflation = _UNSET,
        detours = _UNSET,
        expected = _UNSET,
        rtol = _UNSET,
        normalize = _UNSET,
        normalize_path = _UNSET,
        workers = nothing,
        threading = nothing,
        tearing = _UNSET,
        checkpoints = _UNSET,
        batch_size = _UNSET,
        checkpoint_revision = _UNSET,
        compile = nothing,
    )
    isnothing(compile) || _legacy_compile(compile, :solve)
    eff_workers = Int(_worker_count(workers, threading, base.workers))
    eff_workers > 0 || throw(ArgumentError("workers must be positive"))
    bs = batch_size === _UNSET ? base.batch_size : Int(batch_size)
    bs > 0 || throw(ArgumentError("batch_size must be positive"))
    use_custom_opts, opts_val = if !isnothing(tracker_options)
        options === _UNSET || throw(ArgumentError("use either options or tracker_options"))
        o = tracker_options isa NamedTuple ? _tracker_options(; tracker_options...) : tracker_options
        (true, o::TrackerOptions)
    elseif options === _UNSET
        (base.use_custom_options, base.options)
    elseif options === nothing
        (false, _DEFAULT_TRACKER_OPTIONS)
    else
        (true, options::TrackerOptions)
    end
    use_custom_ret, ret_val = if retrack === _UNSET
        (base.use_custom_retrack, base.retrack)
    else
        _normalize_retrack(retrack)
    end
    t_mode = targets === _UNSET ? base.targets : _as_solve_targets(targets)
    p_mode = profile === _UNSET ? base.profile : _as_solve_profile(profile)
    eg_mode, eg_val = if !isnothing(endgame_options)
        endgame === _UNSET || throw(ArgumentError("use either endgame or endgame_options"))
        if endgame_options isa NamedTuple
            t_sym, eg_nt = _endgame_options(_to_symbol(t_mode), _to_symbol(p_mode); endgame_options...)
            t_mode = _as_solve_targets(t_sym)
            _normalize_endgame(eg_nt)
        else
            _normalize_endgame(endgame_options)
        end
    elseif endgame === _UNSET
        (base.endgame_mode, base.endgame)
    else
        _normalize_endgame(endgame)
    end
    use_custom_def, def_val = if deflation === _UNSET
        (base.use_custom_deflation, base.deflation)
    elseif deflation === nothing
        (false, _DEFAULT_DEFLATION_OPTIONS)
    else
        (true, deflation::DeflationOptions)
    end
    det_mode, det_val = if detours === _UNSET
        (base.detour_mode, base.detours)
    else
        _normalize_detours(detours)
    end
    return SolveOptions(
        t_mode,
        p_mode,
        use_custom_opts,
        opts_val,
        use_custom_ret,
        ret_val,
        verify === _UNSET ? base.verify : _as_verify_mode(verify),
        certify === _UNSET ? base.certify : _as_certify_mode(certify),
        eg_mode,
        eg_val,
        use_custom_def,
        def_val,
        det_mode,
        det_val,
        expected === _UNSET ? base.expected : _normalize_expected(expected),
        rtol === _UNSET ? base.rtol : Float64(rtol),
        normalize === _UNSET ? base.normalize : Float64(normalize),
        normalize_path === _UNSET ? base.normalize_path : _as_normalize_path(normalize_path),
        eff_workers,
        tearing === _UNSET ? base.tearing : _as_tearing_mode(tearing),
        checkpoints === _UNSET ? base.checkpoints : checkpoints,
        bs,
        checkpoint_revision === _UNSET ? base.checkpoint_revision : Int(checkpoint_revision),
    )
end

"""
    StartSystemOptions(; only_torus = false, balance = false, variable_groups = nothing,
                       scaling = ScalingMode.Auto, target_parameters = nothing,
                       seed = nothing, fixed_rows = 0)

Typed start-system and preconditioning options for ab-initio [`solve`](@ref) and [`Solver`](@ref).
"""
struct StartSystemOptions{VG, TP, SD}
    only_torus::Bool
    balance::Bool
    variable_groups::VG
    scaling::ScalingMode.T
    target_parameters::TP
    seed::SD
    fixed_rows::Int
end

function StartSystemOptions(;
        only_torus::Bool = false,
        balance::Bool = false,
        variable_groups = nothing,
        scaling = ScalingMode.Auto,
        target_parameters = nothing,
        seed = nothing,
        fixed_rows::Integer = 0,
    )
    return StartSystemOptions(
        only_torus,
        balance,
        variable_groups,
        _as_scaling_mode(scaling),
        target_parameters,
        seed,
        Int(fixed_rows),
    )
end

Base.show(io::IO, opts::SolveOptions) = print(
    io, "SolveOptions(targets = ", opts.targets, ", profile = ", opts.profile,
    ", verify = ", opts.verify, ", certify = ", opts.certify, ")"
)
Base.show(io::IO, opts::StartSystemOptions) = print(
    io, "StartSystemOptions(only_torus = ", opts.only_torus,
    ", scaling = ", opts.scaling, ")"
)

"""
    default_solve_options(H::AbstractHomotopy) -> SolveOptions

Return the default [`SolveOptions`](@ref) used by [`solve`](@ref) for homotopy `H`.
Subpackages defining custom homotopies may extend this hook to customize default
targets, verification, or endgame behavior.
"""
default_solve_options(H::AbstractHomotopy) = SolveOptions(; workers = _default_workers(H))
