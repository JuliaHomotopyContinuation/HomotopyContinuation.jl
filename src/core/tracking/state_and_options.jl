export Tracker, TrackerOptions, TrackerResult, track, is_success, AbstractPathTracker

"""Supertype for path trackers that return a [`PathResult`](@ref), such as [`EndgameTracker`](@ref)."""
abstract type AbstractPathTracker end
Base.broadcastable(T::AbstractPathTracker) = Ref(T)

# Internal switches of the step control, all on by default. They exist to measure one rule
# at a time; `_active_rules` decides where they apply
# (shared Padé denominator, early interior Newton stopping, trust-region
# expansion, dimensionless speed and forward-cone small-radius guards, fixed-t
# determinant Newton guard, Hadamard-normalized determinant slope capping, and
# event-driven nonlinear remainder W probes).
Base.@kwdef struct RegularPathOptions
    shared_predictor::Bool = false
    early_newton::Bool = false
    expand_radius::Bool = false
    limit_growth::Bool = false
    adaptive_residual::Bool = false
    first_probe::Bool = false
    triggered_probe::Bool = false
    newton_det_guard::Bool = false
    det_slope::Bool = false
    forward_small_radius::Bool = false
    dimless_speed::Bool = false
end

_regular_default(; kw...) = RegularPathOptions(;
    shared_predictor = true, early_newton = true, expand_radius = true,
    limit_growth = true, adaptive_residual = true,
    first_probe = true, triggered_probe = true, newton_det_guard = true,
    det_slope = true, forward_small_radius = true, dimless_speed = true, kw...
)

const _REGULAR_OFF = RegularPathOptions()
const _REGULAR_DEFAULT = _regular_default()
@inline _use_probe(r::RegularPathOptions) = r.first_probe || r.triggered_probe
@inline _use_det(r::RegularPathOptions) = r.newton_det_guard || r.det_slope || r.triggered_probe
@inline _check_probe(r::RegularPathOptions, st) =
    (r.first_probe && st.accepted == 0) ||
    (r.triggered_probe && st.history !== nothing && st.history.probe_armed)
@inline _use_fit(o::RegularPathOptions) =
    o.shared_predictor || o.expand_radius || o.dimless_speed || o.forward_small_radius
@inline function with_options(o::RegularPathOptions; kw...)
    fields = fieldnames(RegularPathOptions)
    values = ntuple(i -> getfield(o, i), Val(fieldcount(RegularPathOptions)))
    return RegularPathOptions(; merge(NamedTuple{fields}(values), (; kw...))...)
end

# Default TrackerOptions, retracks, reverse checks, and endgame samplers keep the
# branch guards with exact tolerances and coordinate predictors.
@inline _safety_only(o::RegularPathOptions) =
    with_options(o; shared_predictor = false, early_newton = false, expand_radius = false)
const _STRICT_RULES = _safety_only(_REGULAR_DEFAULT)
@inline _without_probe(o::RegularPathOptions) =
    with_options(o; first_probe = false, triggered_probe = false)

"""
    TrackerOptions(; options...)
    TrackerOptions(profile; options...)

The set of options for a [`Tracker`](@ref). The `profile` can be `:fast`, `:default` or `:thorough`. It determines the limits `max_steps`, `max_dd_steps`, `max_qd_steps` and `max_cost_units`.

## Options

* `max_steps = 10_000`: The maximal number of steps a tracker attempts.
* `max_dd_steps = 3_000` and `max_qd_steps = 400`: The maximal number of steps in double-double and in quad-double arithmetic.
* `max_cost_units = 60_000`: A limit for the total work. A step in `Float64` counts as 1, a step with double-double residuals as 2, a step in double-double arithmetic as 15
  and a step in quad-double arithmetic as 150.
* `initial_step = 0.05`: The maximal size of the first step.
* `min_step = 1e-48`: The minimal step size. If a smaller step size would
  be necessary, then the tracking gets terminated.
* `successes_to_grow = 3`: The step size is doubled after this number of successful steps. In some situations it is already increased earlier.
* `max_precision = :quad_double`: The highest precision that is used. Possible values are `:float64`, `:double_double` and `:quad_double`.
* `residual = :adaptive`: The precision for evaluating the homotopy in Newton's method (`:float64`, `:double_double` or `:adaptive`). For `:adaptive` double-double arithmetic is used if it is necessary.

### Predictor

* `predictor = :pade21`: The predictor. For `:pade21` every coordinate is approximated by a Padé approximant of type (2,1). If this is not possible, the Taylor polynomial is used. For `:taylor`
  the Taylor polynomial is always used.
* `predictor_order = 3`: The order of the Taylor polynomial (1, 2 or 3). The order 1 is Euler's method. The Padé approximant requires order 3.
* `trust_region = true`: Whether the step size is limited by an estimate `τ` for the distance to the nearest singularity. This requires `predictor_order = 3`.
  Here, `τ` is the minimum of ``|x₂ᵢ| / |x₃ᵢ|``, where ``x₂`` and ``x₃`` are the Taylor coefficients of order 2 and 3.
* `β_τ = 0.4`: The factor for this limit, i.e. the step size is at most `β_τ * τ`. For `:pade21` and `β_τ ≤ 0.8` it can be adjusted along the path.
  Use a smaller value for a more conservative path tracking.

### Newton's method

The size of a vector is measured in the weighted maximum norm ``‖v‖ = maxᵢ |vᵢ| / wᵢ`` with the weights ``wᵢ = max(|xᵢ|, fᵢ)``. Here, ``fᵢ`` is a lower bound, which is needed if a coordinate is close to zero.

* `max_newton = 3`: The maximal number of Newton steps.
* `newton_tol = 1e-8`: The tolerance for the norm of the Newton update.
* `max_contraction = 0.5`: A step is rejected if the quotient of the norms of two successive Newton updates is at least this number.
* `final_newton = 3`: The maximal number of additional Newton steps at the end of the path.
* `floor = :path_max`: The choice of ``fᵢ``. For `:path_max` it is `scale_floor` times the largest value of ``|xᵢ|`` along the path so far, or times the scale from [`set_scale!`](@ref) if this is larger.
  For `:start_set` only the scale from [`set_scale!`](@ref) is used.
* `scale_floor = 1e-4`: See `floor`.
* `polish_cond = Inf`: If the condition number is larger than this, there are up to three additional Newton steps.

### Custom factorizations

* `factorization = nothing`: For square systems, this can be used to define a custom factorization of the Jacobian. See [`factorization_workspace`](@ref), [`factorize_jacobian!`](@ref) and
  the file `docs/factorizations.md`.
"""
Base.@kwdef struct TrackerOptions{Tag}
    initial_step::Float64 = 0.05
    predictor::Symbol = :pade21
    predictor_order::Int = 3
    # smallest step. The tracker steps in the remaining time
    # r = 1 - t, which has full relative resolution near the target, so steps far below
    # eps are meaningful there; a step too short to change r ends the path as well.
    min_step::Float64 = 1.0e-48
    # accepted + rejected steps per path
    max_steps::Int = 10_000
    # separate step caps while running in DOUBLE_DOUBLE / QUAD_DOUBLE (~15× / ~150× cost
    # per step vs Float64), preventing a stalled path near a mid-path pole or discriminant
    # from burning 10,000 extended-precision steps before detour retracking
    max_dd_steps::Int = 3_000
    max_qd_steps::Int = 400
    max_newton::Int = 3
    newton_tol::Float64 = 1.0e-8
    floor::Symbol = :path_max
    scale_floor::Float64 = 1.0e-4
    successes_to_grow::Int = 3
    # Newton stops when the estimated remaining error Θ/(1−Θ)·‖Δxₖ‖_w ≤ newton_tol
    # (Θ = ‖Δxₖ‖/‖Δxₖ₋₁‖) and aborts (rejects the step) once Θ ≥ max_contraction
    max_contraction::Float64 = 0.5
    trust_region::Bool = true
    regular::RegularPathOptions = predictor === :pade21 ? _STRICT_RULES : _REGULAR_OFF
    β_τ::Float64 = 0.4
    # extra Newton iterations at t = 1
    final_newton::Int = 3
    # precision of the Newton residual H(x, t): :float64, :double_double, or :adaptive
    # (Float64 until Newton stalls near the tolerance, then double-double for the rest of
    # the path and always for the final refinement at t = 1). Jacobian, LU and Taylor
    # coefficients stay Float64; this is mixed-precision iterative refinement.
    residual::Symbol = :adaptive
    # :adaptive switches when a rejected attempt ended with ‖Δx‖_w ≤ stall_factor ·
    # newton_tol and contraction Θ ≥ 0.1 (rounding noise, not a too long step), or after
    # stall_rejections rejections in a row (noise far above the tolerance)
    stall_factor::Float64 = 1.0e3
    stall_rejections::Int = 3
    # Highest precision of the Newton corrector (Jacobian, residual, LU, solve) and the
    # Taylor coefficients: :float64, :double_double or :quad_double (default). A stall (as for
    # :adaptive) while the double-double residual is already on raises the precision one
    # level and retries the step, if a step was accepted since the last precision change.
    # Once at max_precision, accuracy_stalls rejections in a row (no accepted step in
    # between) that end at rounding noise (‖Δx‖_w ≤ stall_factor · newton_tol, Θ ≥ 0.1)
    # end the path with :accuracy_limit.
    max_precision::Symbol = :quad_double
    accuracy_stalls::Int = 100
    # Corrector contract on ill-conditioned paths (off by default; the endgame turns it on).
    # Newton accepts on one update ≤ newton_tol, but its contraction region has radius
    # ≈ 1/κ in the weighted norm (κ the relative condition number), so for κ·newton_tol ≳ 1e-3
    # an accepted point can sit at the edge of it, and the Taylor coefficients computed
    # there are noise: the steps then shrink like 1/κ. When the lower bound κ̂ of κ from the
    # converged update exceeds polish_cond, Newton continues (at most 3 more updates; above
    # 10·polish_cond with the double-double residual) until the update is ≤ polish_tol or
    # stops contracting. Float64 rungs only. It never rejects: an update that grows leaves
    # the point as accepted.
    polish_cond::Float64 = Inf
    polish_tol::Float64 = 1.0e-15
    # Unified per-path work budget: 1*N_f64 + 2*N_ddres + 15*N_dd + 150*N_qd
    max_cost_units::Int = 60_000
    # Explicit tracker mode (:main, :endgame_sampler, :chart), replacing segment-endpoint heuristics
    mode::Symbol = :main
    factorization::Tag = nothing
end

@inline _pade_predictor(o::TrackerOptions) = o.predictor === :pade21

# Preserve conversion of numeric keywords such as initial_step = 1. The
# generated outer constructor for a parametric struct requires exact types.
TrackerOptions(args::Vararg{Any, fieldcount(TrackerOptions)}) =
    TrackerOptions{typeof(last(args))}(args...)

# Keep positional callers from before the regular path option.
function TrackerOptions(args::Vararg{Any, fieldcount(TrackerOptions) - 1})
    i = Base.fieldindex(TrackerOptions{Nothing}, :regular)
    # Positional calls from the revision without a factorization tag.
    args[i] isa RegularPathOptions && return TrackerOptions(args..., nothing)
    regular = args[2] === :pade21 ? _STRICT_RULES : _REGULAR_OFF
    return TrackerOptions(args[1:(i - 1)]..., regular, args[i:end]...)
end

@inline function _auto_floor_cost_units(merged, base_steps::Int, base_dd::Int, base_qd::Int, kw)
    if !haskey(kw, :max_cost_units) &&
            (
            merged.max_steps > base_steps || merged.max_dd_steps > base_dd ||
                merged.max_qd_steps > base_qd
        )
        floor_cost = max(
            merged.max_cost_units,
            merged.max_steps + 15 * merged.max_dd_steps + 150 * merged.max_qd_steps
        )
        return merge(merged, (max_cost_units = floor_cost,))
    end
    return merged
end

function TrackerOptions(profile::Symbol; kw...)
    base = if profile === :fast
        (max_steps = 2_500, max_dd_steps = 400, max_qd_steps = 40, max_cost_units = 8_000)
    elseif profile === :default
        (max_steps = 10_000, max_dd_steps = 3_000, max_qd_steps = 400, max_cost_units = 60_000)
    elseif profile === :thorough
        (max_steps = 20_000, max_dd_steps = 6_000, max_qd_steps = 1_000, max_cost_units = 150_000)
    else
        throw(ArgumentError("profile must be :fast, :default or :thorough, got :$profile"))
    end
    merged = _auto_floor_cost_units(
        merge(base, values(kw)),
        base.max_steps, base.max_dd_steps, base.max_qd_steps, kw
    )
    return TrackerOptions(; merged...)
end

# a copy of options `o` with the fields in `kw` replaced.
# Auto-floors `max_cost_units` when a caller raises step sub-budgets without explicitly
# passing `max_cost_units`, so expanded recovery/user budgets are never silently capped.
function with_options(o::TrackerOptions; kw...)
    base = NamedTuple{fieldnames(typeof(o))}(ntuple(i -> getfield(o, i), Val(fieldcount(typeof(o)))))
    vals = values(kw)
    if haskey(vals, :predictor) && vals.predictor !== o.predictor && !haskey(vals, :regular)
        vals = merge(vals, (regular = vals.predictor === :pade21 ? _STRICT_RULES : _REGULAR_OFF,))
    end
    merged = _auto_floor_cost_units(
        merge(base, vals),
        o.max_steps, o.max_dd_steps, o.max_qd_steps, kw
    )
    return TrackerOptions(; merged...)
end

# Honor EndgameOptions.boundary_forcing on the boundary first pass so
# `boundary_forcing = false` also disables early interior Newton stopping.
# When `skip_boundary_polish` is true (intermediate boundary `r_e > 0` on a square
# interpreted system where `endpoint_conflicts` immediately runs double-double Newton
# refinement via `duplicates!`), set `final_newton = 0` to avoid polishing every path twice.
@inline function _first_pass_boundary_options(
        options::TrackerOptions, forcing::Bool; skip_boundary_polish::Bool = false
    )
    need_early = _pade_predictor(options) && options.regular.early_newton != forcing
    need_fn = skip_boundary_polish && options.final_newton > 0
    (need_early || need_fn) || return options
    if need_early && need_fn
        return with_options(
            options;
            regular = with_options(options.regular; early_newton = forcing),
            final_newton = 0,
        )
    elseif need_early
        return with_options(options; regular = with_options(options.regular; early_newton = forcing))
    else
        return with_options(options; final_newton = 0)
    end
end

const ExtPoint = Union{Nothing, Vector{ComplexDF64}, Vector{ComplexQD}}

@inline function _default_exit_reason(status::Symbol)
    return status === :success ? :ok :
        status === :accuracy_limit ? :accuracy_limit :
        status === :terminated_nonfinite ? :nonfinite :
        status === :terminated_off_variety ? :off_variety :
        status === :step_size_too_small ? :pinched_singularity :
        :budget_progressing
end

"""
    TrackerResult

Containing the result of tracking a path with a [`Tracker`](@ref).

## Fields

* `return_code::Symbol`: A code indicating whether the tracking was successful (`:success`).
  See [`TrackerCode`](@ref) for all possible values.
* `solution`: The solution when the tracking stopped.
* `t::Float64`: The fraction of the path that has been tracked. It is 1 if the tracking was successful. Use `state(tracker).t` for the value of ``t``.
* `accuracy::Float64`: Estimate of the relative accuracy of the `solution`.
* `accepted_steps::Int`: Number of steps that got accepted.
* `rejected_steps::Int`: Number of steps that got rejected.
* `extended_precision::Bool`: Indicate whether the `solution` is also stored in extended precision. In this case, it is given by `x_ext`.
* `extended_precision_used::Bool`: This is `true` if during the tracking at any point extended precision was used.
* `status::Symbol`: A more detailed version of the return code. Possible values are `:success`, `:max_steps`, `:accuracy_limit`, `:step_size_too_small`, `:terminated_nonfinite`, `:terminated_off_variety` (the
  endpoint does not satisfy all equations of an overdetermined system), `:terminated_invalid_startvalue` and `:terminated_invalid_startvalue_singular_jacobian`.
* `reason::Symbol`: An explanation for the status. For example, `:pinched_singularity` means that the path is close to a singularity, `:divisor_blowup` that the coordinates become very large, and
  `:budget_progressing` that the limit for the number of steps was reached although the path still made progress.
* `cost_units::Int`: The total work, see the option `max_cost_units` of [`TrackerOptions`](@ref).
* `chk_t` and `chk_x`: If the tracking was not successful, this is an earlier point on the path, if available. The value `chk_t` is also a fraction of the path.
"""
struct TrackerResult
    status::Symbol
    x::Vector{ComplexF64}
    t::Float64
    accuracy::Float64
    accepted_steps::Int
    rejected_steps::Int
    factorizations::Int
    solves::Int
    x_ext::ExtPoint
    reason::Symbol
    cost_units::Int
    chk_t::Float64
    chk_x::Union{Nothing, Vector{ComplexF64}}
    r::Float64
end
Base.show(io::IO, ::MIME"text/plain", o::TrackerOptions) =
    Printing.block(io -> Printing.fieldnames_block(io, o; title = "TrackerOptions"), io)

function Base.show(io::IO, r::TrackerResult)
    return print(io, "TrackerResult(:", r.return_code, ", fraction = ", round(r.t; sigdigits = 5), ")")
end
function _print_tracking_precision(io, r)
    Printing.fieldname(io, "extended precision during tracking", r.extended_precision_used)
    return Printing.fieldname(io, "point stored in extended precision", r.extended_precision)
end
Base.show(io::IO, ::MIME"text/plain", r::TrackerResult) = Printing.block(io) do io
    println(io, "TrackerResult:")
    println(io, " • return_code → :", r.return_code)
    is_success(r) || Printing.fieldname(io, :reason, r.reason)
    Printing.fieldname(io, "segment fraction", r.t)
    isnan(r.accuracy) || Printing.fieldname(io, "estimated accuracy", r.accuracy)
    Printing.steps(io, r.accepted_steps, r.rejected_steps)
    Printing.fieldname(io, :factorizations, r.factorizations)
    _print_tracking_precision(io, r)
    Printing.print_coordinates(io, is_success(r) ? "solution" : "last point", r.x, "solution(r)")
end
TrackerResult(status, x, t, accuracy, accepted_steps, rejected_steps, factorizations, solves) =
    TrackerResult(
    status, x, t, accuracy, accepted_steps, rejected_steps, factorizations, solves,
    nothing, _default_exit_reason(status), accepted_steps + rejected_steps, NaN, nothing, 1.0 - Float64(t)
)
TrackerResult(status, x, t, accuracy, accepted_steps, rejected_steps, factorizations, solves, x_ext) =
    TrackerResult(
    status, x, t, accuracy, accepted_steps, rejected_steps, factorizations, solves,
    x_ext, _default_exit_reason(status), accepted_steps + rejected_steps, NaN, nothing, 1.0 - Float64(t)
)
TrackerResult(
    status, x, t, accuracy, accepted_steps, rejected_steps, factorizations, solves,
    x_ext, reason, cost_units, chk_t, chk_x
) =
    TrackerResult(
    status, x, t, accuracy, accepted_steps, rejected_steps, factorizations, solves,
    x_ext, reason, cost_units, chk_t, chk_x, 1.0 - Float64(t)
)
is_success(r::TrackerResult) = r.status === :success

# Newton and Taylor buffers in element type E: accepted point, predicted/corrector point,
# Newton update, parameters, cached geometric log-ratios, H(x, t), H_x, its LU, and Taylor
# coefficients of the path and parameters.
mutable struct Extended{E, L}
    const x::Vector{E}
    const x̂::Vector{E}
    const Δx::Vector{E}
    const p::Vector{E}
    const L::Vector{E}
    const u::Vector{E}
    const U::Matrix{E}
    const LU::L
    const tx::ModelKit.TaylorVector{4, E}
    const tp::ModelKit.TaylorVector{4, E}
    const tx1::ModelKit.TaylorVector{1, E}
    const tx2::ModelKit.TaylorVector{2, E}
    const tx3::ModelKit.TaylorVector{3, E}
    const tp_lin::ModelKit.TaylorVector{2, E}
    const tp_slope_key::Base.RefValue{Tuple{ComplexF64, ComplexF64, Bool, Int}}
    const aux::Any
    at_f64::Float64
end
@noinline _make_dd_qr(m::Int, n::Int)::SolverDDLA = SolverDDLA(SplitDDQR(m, n))
# double-double uses SolverDDLA (SplitDDLU or SplitDDQR), quad-double uses SolverExtLA
extended_lu(::Type{ComplexDF64}, m::Integer, n::Integer) =
    Int(m) > Int(n) ? (@cold _make_dd_qr(Int(m), Int(n))::SolverDDLA) : SolverDDLA(SplitDDLU(n))
extended_lu(::Type{E}, m::Integer, n::Integer) where {E} =
    Int(m) > Int(n) ? SolverExtLA{E}(ExtendedQR{E}(m, n)) : SolverExtLA{E}(ExtendedLU{E}(n))
extended_lu(::Type{E}, n::Integer) where {E} = extended_lu(E, n, n)
_extended_log_ratios(::Type{E}, ::AbstractHomotopy) where {E} = E[]
_update_ext_log_ratios!(L::Vector{E}, ::AbstractHomotopy) where {E} = L
function Extended{E}(H::AbstractHomotopy, m::Integer, n::Integer) where {E}
    mi, ni = Int(m), Int(n)
    np = homotopy_param_dim(H)
    return Extended(
        zeros(E, ni), zeros(E, ni), zeros(E, ni),
        zeros(E, np), _extended_log_ratios(E, H), zeros(E, mi), zeros(E, mi, ni),
        extended_lu(E, mi, ni), ModelKit.TaylorVector{4}(E, ni), ModelKit.TaylorVector{4}(E, np),
        ModelKit.TaylorVector{1}(E, ni), ModelKit.TaylorVector{2}(E, ni),
        ModelKit.TaylorVector{3}(E, ni), ModelKit.TaylorVector{2}(E, np),
        Ref((ComplexF64(NaN, NaN), ComplexF64(NaN, NaN), false, 0)),
        make_extended_aux(E, H), 0.0
    )
end
Extended{E}(H::AbstractHomotopy, n::Integer) where {E} = Extended{E}(H, n, n)

# Hysteresis precision de-escalation parameters
const DEESC_INITIAL = 8
const DEESC_MAX = 512
const DEESC_CONTRACTION = 0.05
const DEESC_DD_COND = 1.0e8
const DEESC_QD_COND = 1.0e22
# Require DD to retain ~20 clean digits at the QD point before stepping down from QD,
# catching polynomial evaluation cancellation that leaves the Jacobian well-conditioned.
const DEESC_QD_TOL = 1.0e-20

# Rule A precision escalation thresholds (4-5 decades above DEESC_*_COND for hysteresis)
const COND_ESCALATE_DD = 1.0e12
const COND_ESCALATE_QD = 1.0e27
# Guard on DD-RHS mixed Taylor predictor in QUAD_DOUBLE: beyond κ ≈ 1e12 even κ³·ε_DD ≳ 1
const QD_MIXED_TAYLOR_COND = 1.0e12

# Per-path history for the matrix-invariant regular tracker (allocated lazily).
# Keeps determinant, Hadamard row-norm-squared, and W-probe state across retries
# and batch-to-scalar handoffs.
mutable struct _FixedProbe
    scale::Vector{Float64}
    trial::Vector{ComplexF64}
end
Base.copy(p::_FixedProbe) = _FixedProbe(copy(p.scale), copy(p.trial))

# Anchored Plücker projection P = Q_a^* D_r(t_a) for rectangular QR tracking (m > n).
# Stores Q_a^* (n × m, unit-norm rows) separately from anchor row scales D_r(t_a)
# (exact powers of 2) so 2^{±950} row-scaled systems never underflow/overflow when
# forming M = Q_a^* (D_r(t_a) J) and evaluating Δ_P(x, t) = det(P J(x, t)).
mutable struct _QRDetProj
    m::Int
    n::Int
    Qr::Matrix{Float64}
    Qi::Matrix{Float64}
    rs::Vector{Float64}
    rs_exp::Vector{Int}
    rs_exp_sum::Int
    br::Vector{Float64}
    bi::Vector{Float64}
    Mr::Matrix{Float64}
    Mi::Matrix{Float64}
    M::Matrix{ComplexF64}
    lu::SplitLU
    valid::Bool
    Vr::Matrix{Float64}
    Vi::Matrix{Float64}
    τr::Vector{Float64}
    τi::Vector{Float64}
    exp_new::Vector{Int}
end

function _QRDetProj(m::Int, n::Int)
    return _QRDetProj(
        m, n,
        Matrix{Float64}(undef, n, m), Matrix{Float64}(undef, n, m),
        ones(Float64, m), zeros(Int, m), 0,
        Vector{Float64}(undef, m), Vector{Float64}(undef, m),
        Matrix{Float64}(undef, n, n), Matrix{Float64}(undef, n, n),
        Matrix{ComplexF64}(undef, n, n), SplitLU(n), false, zeros(m, n), zeros(m, n), zeros(n), zeros(n), zeros(Int, m)
    )
end

function Base.copy(q::_QRDetProj)
    return _QRDetProj(
        q.m, q.n, copy(q.Qr), copy(q.Qi), copy(q.rs), copy(q.rs_exp), q.rs_exp_sum,
        similar(q.br), similar(q.bi), similar(q.Mr), similar(q.Mi), similar(q.M),
        SplitLU(q.n), q.valid, zeros(q.m, q.n), zeros(q.m, q.n), zeros(q.n), zeros(q.n), zeros(Int, q.m)
    )
end

mutable struct _RegularHistory
    last_h::Float64
    signature::Vector{ComplexF64}
    update::Vector{ComplexF64}
    fixed::Union{Nothing, _FixedProbe}
    # Universal matrix-invariant determinant & triggered-probe state (zero-alloc, zero-log fast path)
    det_has_curr::Bool
    det_has_past::Bool
    det_has_slope::Bool
    det_curr_r::Float64
    det_curr_i::Float64
    det_curr_a2::Float64
    det_curr_e::Int
    det_past_r::Float64
    det_past_i::Float64
    det_past_a2::Float64
    det_past_e::Int
    det_ppast_a2::Float64
    det_ppast_e::Int
    det_g_prev::Float64
    det_trial_r::Float64
    det_trial_i::Float64
    det_trial_a2::Float64
    det_trial_e::Int
    det_trial_ok::Bool
    det_iter_k::Int
    det_cap_active::Bool
    probe_armed::Bool
    probe_cool::Int
    probe_pending_arm::Bool
    probe_keep_armed::Bool
    # Hadamard row-norm-squared history (zero-alloc, zero-log on hot path; active for n >= 5)
    had_curr::Vector{Float64}
    had_past::Vector{Float64}
    had_ppast::Vector{Float64}
    had_trial::Vector{Float64}
    had_buf::Vector{Float64}
    had_has_curr::Bool
    had_has_past::Bool
    had_has_ppast::Bool
    had_has_trial::Bool
    u_probe::Vector{ComplexF64}
    qr_proj::Union{Nothing, _QRDetProj}
end

function _RegularHistory()
    return _RegularHistory(
        0.0, ComplexF64[], ComplexF64[], nothing,
        false, false, false, 1.0, 0.0, 1.0, 0, 1.0, 0.0, 1.0, 0, 1.0, 0, 0.0,
        1.0, 0.0, 1.0, 0, false, 0,
        false, false, 0, false, false,
        Float64[], Float64[], Float64[], Float64[], Float64[],
        false, false, false, false, ComplexF64[], nothing
    )
end

Base.copy(p::_RegularHistory) = _RegularHistory(
    p.last_h, copy(p.signature), copy(p.update),
    isnothing(p.fixed) ? nothing : copy(p.fixed),
    p.det_has_curr, p.det_has_past, p.det_has_slope,
    p.det_curr_r, p.det_curr_i, p.det_curr_a2, p.det_curr_e,
    p.det_past_r, p.det_past_i, p.det_past_a2, p.det_past_e,
    p.det_ppast_a2, p.det_ppast_e, p.det_g_prev,
    p.det_trial_r, p.det_trial_i, p.det_trial_a2, p.det_trial_e, p.det_trial_ok,
    p.det_iter_k,
    p.det_cap_active, p.probe_armed, p.probe_cool, p.probe_pending_arm, p.probe_keep_armed,
    copy(p.had_curr), copy(p.had_past), copy(p.had_ppast), copy(p.had_trial), copy(p.had_buf),
    p.had_has_curr, p.had_has_past, p.had_has_ppast, p.had_has_trial,
    ComplexF64[],
    isnothing(p.qr_proj) ? nothing : copy(p.qr_proj)
)

function _reset_history!(p::_RegularHistory)
    p.last_h = 0.0
    empty!(p.signature); empty!(p.update)
    p.fixed === nothing || empty!(p.fixed.scale)
    p.det_has_curr = false
    p.det_has_past = false
    p.det_has_slope = false
    p.det_curr_r = 1.0
    p.det_curr_i = 0.0
    p.det_curr_a2 = 1.0
    p.det_curr_e = 0
    p.det_past_r = 1.0
    p.det_past_i = 0.0
    p.det_past_a2 = 1.0
    p.det_past_e = 0
    p.det_ppast_a2 = 1.0
    p.det_ppast_e = 0
    p.det_g_prev = 0.0
    p.det_trial_r = 1.0
    p.det_trial_i = 0.0
    p.det_trial_a2 = 1.0
    p.det_trial_e = 0
    p.det_trial_ok = false
    p.det_iter_k = 0
    p.det_cap_active = false
    p.probe_armed = false
    p.probe_cool = 0
    p.probe_pending_arm = false
    p.probe_keep_armed = false
    p.had_has_curr = false
    p.had_has_past = false
    p.had_has_ppast = false
    p.had_has_trial = false
    p.qr_proj === nothing || (p.qr_proj.valid = false)
    return nothing
end

# Mutable tracking progress and checkpoint state for `drive_line` (replaces positional
# splats so paused chords can be resumed cleanly without mutating ParameterHomotopy).
mutable struct TrackState
    x::Vector{ComplexF64}
    r::Float64
    Δt::Float64
    last_trial_step::Float64
    last_contraction::Float64
    factorizations::Int
    solves::Int
    accepted::Int
    rejected::Int
    successes::Int
    failures::Int
    last_change::Int
    stalls::Int
    start_clock::Bool
    t::Float64
    mixed_predictor::Bool
    clean_steps::Int
    deesc_threshold::Int
    last_deesc::Int
    β_eff::Float64
    tau_refresh_skip::Int
    tau_refresh_backoff::Int
    mixed_skip::Int
    mixed_backoff::Int
    dd_steps::Int
    qd_steps::Int
    cost_units::Int
    # Keep the same progress window across pauses and changes of driver.
    step_mark::Int
    t_win_prev::Float64
    t_win_cur::Float64
    chk_t1::Float64
    chk_t2::Float64
    chk_x1::Vector{ComplexF64}
    chk_x2::Vector{ComplexF64}
    history::Union{Nothing, _RegularHistory}
end
TrackState(x::Vector{ComplexF64}, Δt::Float64, β_eff::Float64 = 0.4) =
    TrackState(
    x, 1.0, Δt, 0.0, NaN, 0, 0, 0, 0, 0, 0, -1, 0, false, 0.0, false, 0, DEESC_INITIAL, -1,
    β_eff, 0, 8, 0, 2, 0, 0, 0, 0, 0.0, 0.0, NaN, NaN, similar(x), similar(x), nothing
)

_path_steps(st::TrackState) = st.accepted + st.rejected
_path_steps(r::TrackerResult) = r.accepted_steps + r.rejected_steps

function reset_track_state!(st::TrackState, x₀::AbstractVector, opts::TrackerOptions)
    copyto!(st.x, x₀)
    st.r = 1.0
    st.Δt = opts.initial_step
    st.last_trial_step = 0.0
    st.last_contraction = NaN
    st.factorizations = 0
    st.solves = 0
    st.accepted = 0
    st.rejected = 0
    st.successes = 0
    st.failures = 0
    st.last_change = -1
    st.stalls = 0
    st.start_clock = false
    st.t = 0.0
    st.mixed_predictor = false
    st.clean_steps = 0
    st.deesc_threshold = DEESC_INITIAL
    st.last_deesc = -1
    st.β_eff = opts.β_τ
    st.tau_refresh_skip = 0
    st.tau_refresh_backoff = 8
    st.mixed_skip = 0
    st.mixed_backoff = 2
    st.dd_steps = 0
    st.qd_steps = 0
    st.cost_units = 0
    st.step_mark = 0
    st.t_win_prev = st.t_win_cur = 0.0
    st.chk_t1 = NaN
    st.chk_t2 = NaN
    p = st.history
    p !== nothing && _reset_history!(p)
    return st
end

@inline function _clear_trial_state!(st::TrackState)
    p = st.history
    p === nothing && return nothing
    p.det_trial_ok = false
    p.det_iter_k = 0
    p.had_has_trial = false
    p.probe_pending_arm = false
    p.probe_keep_armed = false
    return nothing
end

@inline function copy_track_state(st::TrackState, Δt::Float64 = st.Δt)
    return TrackState(
        copy(st.x), st.r, Δt, st.last_trial_step, st.last_contraction, st.factorizations, st.solves, st.accepted, st.rejected,
        st.successes, st.failures, st.last_change, st.stalls, st.start_clock, st.t,
        st.mixed_predictor, st.clean_steps, st.deesc_threshold, st.last_deesc, st.β_eff,
        st.tau_refresh_skip, st.tau_refresh_backoff, st.mixed_skip, st.mixed_backoff,
        st.dd_steps, st.qd_steps, st.cost_units, st.step_mark, st.t_win_prev, st.t_win_cur,
        st.chk_t1, st.chk_t2,
        copy(st.chk_x1), copy(st.chk_x2), st.history === nothing ? nothing : copy(st.history)
    )
end

@inline function step_growth_factor(iters::Int, Θ::Float64, opts::TrackerOptions)
    if iters == 1
        return (2.0, 1.15)
    elseif iters == 2 && isfinite(Θ) && Θ < 0.05
        # For 3rd-order predictor, Θ ∝ h⁴ => safe scale ~ (0.1 / Θ)^(1/4)
        return (clamp(sqrt(sqrt(0.1 / max(Θ, 1.0e-6))), 1.0, 2.0), 1.1)
    else
        return (0.0, 1.0)
    end
end

@inline function apply_f64_step_growth!(
        st::TrackState, iters::Int, Θ::Float64,
        opts::TrackerOptions
    )
    fac, β_mult = step_growth_factor(iters, Θ, opts)
    if fac > 0.0
        st.Δt = min(1.0, st.Δt * fac)
        st.successes = 0
        st.β_eff < opts.β_τ && (st.β_eff = min(opts.β_τ, st.β_eff * β_mult))
    elseif st.successes ≥ opts.successes_to_grow
        st.Δt = min(1.0, st.Δt * 2.0)
        st.successes = 0
        st.β_eff < opts.β_τ && (st.β_eff = min(opts.β_τ, st.β_eff * 1.08))
    end
    return nothing
end

# Lightweight double-double residual buffers for F64_DD_RESIDUAL (avoids allocating the
# n × n DD Jacobian/SplitDDLU matrices on solves that never escalate past F64_DD_RESIDUAL).
mutable struct DDResidualBuf
    const x::Vector{ComplexDF64}
    const p::Vector{ComplexDF64}
    const u::Vector{ComplexDF64}
    const L::Vector{ComplexDF64}
    const aux::Any
    at_f64::Float64
end
function DDResidualBuf(H::AbstractHomotopy, m::Integer, n::Integer)
    np = homotopy_param_dim(H)
    return DDResidualBuf(
        zeros(ComplexDF64, Int(n)), zeros(ComplexDF64, np), zeros(ComplexDF64, Int(m)),
        _extended_log_ratios(ComplexDF64, H), make_extended_aux(ComplexDF64, H), 0.0
    )
end
DDResidualBuf(H::AbstractHomotopy, n::Integer) = DDResidualBuf(H, n, n)

# Extended-precision & mixed-DD scalar bridges for `AbstractHomotopy` subtypes
# implementing the generic-`E` `(c, omc, dc)` chord kernels.
@inline homotopy_prepare_taylor!(::AbstractHomotopy, ::ChordSegment, at, ::Extended) = nothing
function homotopy_eval!(
        u::Vector{ComplexDF64}, H::AbstractHomotopy, S::ChordSegment,
        x::Vector{ComplexDF64}, at, B::DDResidualBuf; reuse_at::Bool = false
    )
    cE, omcE, _ = _chord_c_omc_dc(ComplexDF64, S, at)
    homotopy_eval_t!(u, H, x, cE, omcE, _as_work(ComplexDF64, H, B.aux))
    return nothing
end
function homotopy_eval_and_jac!(
        u::Vector{E}, U::Matrix{E}, H::AbstractHomotopy,
        S::ChordSegment, x::Vector{E}, at, B::Extended{E}
    ) where {E}
    cE, omcE, _ = _chord_c_omc_dc(E, S, at)
    homotopy_eval_and_jac_t!(u, U, H, x, cE, omcE, _as_work(E, H, B.aux))
    return nothing
end
function homotopy_eval!(
        u::Vector{E}, H::AbstractHomotopy, S::ChordSegment,
        x::Vector{E}, at, B::Extended{E}; reuse_at::Bool = false
    ) where {E}
    cE, omcE, _ = _chord_c_omc_dc(E, S, at)
    homotopy_eval_t!(u, H, x, cE, omcE, _as_work(E, H, B.aux))
    return nothing
end
function homotopy_taylor!(
        u::Vector{E}, ::Val{K}, H::AbstractHomotopy, S::ChordSegment,
        tx, at, B::Extended{E}, incremental::Bool
    ) where {K, E}
    cE, omcE, dcE = _chord_c_omc_dc(E, S, at)
    homotopy_taylor_t!(u, Val(K), H, tx, cE, omcE, dcE, _as_work(E, H, B.aux), incremental)
    return nothing
end
@inline homotopy_taylor!(
    u::Vector{E}, V::Val{K}, H::AbstractHomotopy, S::ChordSegment,
    tx, at, B::Extended{E}; incremental::Bool = false
) where {K, E} = homotopy_taylor!(u, V, H, S, tx, at, B, incremental)

# Rungs of the precision ladder: Float64 (Jacobian, residual, LU, Taylor coefficients);
# Float64 with the residual H(x, t) in double-double (mixed-precision iterative
# refinement); everything in double-double; everything in quad-double. Rungs escalate on
# stalls and de-escalate with hysteresis after sustained clean steps.
const F64, F64_DD_RESIDUAL, DOUBLE_DOUBLE, QUAD_DOUBLE = 0, 1, 2, 3
const _ENDGAME_RESIDUAL = F64_DD_RESIDUAL

const _PrecisionState = Base.RefValue{Int}
const _ResidualStorage = Base.RefValue{Union{Nothing, DDResidualBuf}}
const _DDBuffer = Extended{ComplexDF64, SolverDDLA}
const _DDStorage = Base.RefValue{Union{Nothing, _DDBuffer}}
const _QDBuffer = Extended{ComplexQD, SolverExtLA{ComplexQD}}
const _QDStorage = WASM_BUILD ? Base.RefValue{Union{Nothing, _QDBuffer}} : Base.RefValue{Any}
