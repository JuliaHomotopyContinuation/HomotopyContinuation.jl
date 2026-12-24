export Tracker, TrackerOptions, TrackerResult, track, is_success, AbstractPathTracker

"""Supertype for path trackers that return a path result, such as [`EndgameTracker`](@ref)."""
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
    det_slope = true, forward_small_radius = true, dimless_speed = true, kw...)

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
    RegularPathOptions(; merge(NamedTuple{fields}(values), (; kw...))...)
end

# Default TrackerOptions, retracks, reverse checks, and endgame samplers keep the
# branch guards with exact tolerances and coordinate predictors.
@inline _safety_only(o::RegularPathOptions) =
    with_options(o; shared_predictor = false, early_newton = false, expand_radius = false)
const _STRICT_RULES = _safety_only(_REGULAR_DEFAULT)
@inline _without_probe(o::RegularPathOptions) =
    with_options(o; first_probe = false, triggered_probe = false)

"""
    TrackerOptions(; kwargs...)

Options of the tracker: `predictor = :taylor` of order `predictor_order` (1 = Euler, at
most 3), or `predictor = :pade21`, the coordinate-wise Padé(2,1) approximant
`xᵢ + h x₁ᵢ + h² x₂ᵢ / (1 − h x₃ᵢ/x₂ᵢ)` (needs `predictor_order = 3`; falls back to Taylor
in coordinates where `x₂ᵢ` or `x₃ᵢ` is negligible over the step), Newton corrector with at
most `max_newton` iterations. The usual first trial uses `initial_step` (default `0.05`)
as an upper limit. The tracker can estimate a local first step on short segments.
After `successes_to_grow` consecutive successes it can double the step. On regular
Float64 paths it can grow sooner after one correction or fast Newton contraction.
If the second correction already meets the tolerance, the tracker uses its ratio
for early growth only on independent equations `aᵢ xᵢ^dᵢ = Lᵢ(p)` with affine
`Lᵢ` and a straight parameter path. The proposed doubled step must fit within
`τ / 4`. This affects only the next step. It does not relax the acceptance tests.

With `trust_region = true` (needs `predictor_order = 3`) the initial step limit is
`β_τ · τ`. Here `τ` is the minimum of `|x₂ᵢ| / |x₃ᵢ|` over significant coordinates.
With `predictor = :pade21` and `β_τ ≤ 0.8`, the tracker can use a shared Padé
denominator and adjust this limit on smooth segments. It estimates the distance
to a singularity from three Taylor coefficients. Several singularities can give
conflicting estimates. The determinant and Newton checks reduce the risk of a
branch jump. These checks do not certify path identity.

Newton converges when `‖Δx‖_w ≤ newton_tol` in the weighted norm `‖v‖_w = maxᵢ |vᵢ| / wᵢ`
with `wᵢ = max(|xᵢ|, fᵢ)`. The floor `fᵢ` handles coordinates passing through zero; it is
chosen by `floor`:

- `:path_max`: `fᵢ = scale_floor · max(Mᵢ, sᵢ)`, where `Mᵢ` is the largest `|xᵢ|` at the
  accepted points of the path so far and `sᵢ` the start-set scale from
  [`set_scale!`](@ref) (0 if not set). `sᵢ` matters for coordinates that start at a
  numerical zero, whose own size gives no scale.
- `:start_set`: `fᵢ = scale_floor · sᵢ`, where `sᵢ` is the median of `|xᵢ|` over the start
  solutions of the homotopy (set with [`set_scale!`](@ref)).
Both variants scale with the coordinate, so the test is invariant under variable scaling
`x → D x` (and Newton steps are invariant under equation scaling). There is one exception:
if `sᵢ` is only rounding noise compared with the other coordinates, then `sᵢ` is replaced by
the largest `sⱼ`.

For square systems, `factorization = tag` selects a custom ComplexF64 Jacobian
factorization. Define [`factorization_workspace`](@ref) for your tag type and
[`factorize_jacobian!`](@ref) for the corresponding workspace. See
`docs/factorizations.md` for the contract and examples.
"""
Base.@kwdef struct TrackerOptions{Tag}
    initial_step::Float64 = 0.05
    predictor::Symbol = :pade21
    predictor_order::Int = 3
    # smallest step (as v2's min_step_size). The tracker steps in the remaining time
    # r = 1 - t, which has full relative resolution near the target, so steps far below
    # eps are meaningful there; a step too short to change r ends the path as well.
    min_step::Float64 = 1e-48
    # accepted + rejected steps per path (v2: max_steps = 10_000)
    max_steps::Int = 10_000
    # separate step caps while running in DOUBLE_DOUBLE / QUAD_DOUBLE (~15× / ~150× cost
    # per step vs Float64), preventing a stalled path near a mid-path pole or discriminant
    # from burning 10,000 extended-precision steps before detour retracking
    max_dd_steps::Int = 3_000
    max_qd_steps::Int = 400
    max_newton::Int = 3
    newton_tol::Float64 = 1e-8
    floor::Symbol = :path_max
    scale_floor::Float64 = 1e-4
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
    residual::Symbol = EXTENDED_TRACKING ? :adaptive : :float64
    # :adaptive switches when a rejected attempt ended with ‖Δx‖_w ≤ stall_factor ·
    # newton_tol and contraction Θ ≥ 0.1 (rounding noise, not a too long step), or after
    # stall_rejections rejections in a row (noise far above the tolerance)
    stall_factor::Float64 = 1e3
    stall_rejections::Int = 3
    # Highest precision of the Newton corrector (Jacobian, residual, LU, solve) and the
    # Taylor coefficients: :float64, :double_double or :quad_double (default). A stall (as for
    # :adaptive) while the double-double residual is already on raises the precision one
    # level and retries the step, if a step was accepted since the last precision change.
    # Once at max_precision, accuracy_stalls rejections in a row (no accepted step in
    # between) that end at rounding noise (‖Δx‖_w ≤ stall_factor · newton_tol, Θ ≥ 0.1)
    # end the path with :accuracy_limit.
    max_precision::Symbol = EXTENDED_TRACKING ? :quad_double : :float64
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
    polish_tol::Float64 = 1e-15
    # Unified per-path work budget: 1*N_f64 + 2*N_ddres + 15*N_dd + 150*N_qd
    max_cost_units::Int = 60_000
    # Explicit tracker mode (:main, :endgame_sampler, :chart), replacing segment-endpoint heuristics
    mode::Symbol = :main
    factorization::Tag = nothing
end

@inline _pade_predictor(o::TrackerOptions) = o.predictor === :pade21

# Preserve conversion of numeric keywords such as initial_step = 1. The
# generated outer constructor for a parametric struct requires exact types.
TrackerOptions(args::Vararg{Any,fieldcount(TrackerOptions)}) =
    TrackerOptions{typeof(last(args))}(args...)

# Keep positional callers from before the regular path option.
function TrackerOptions(args::Vararg{Any,fieldcount(TrackerOptions) - 1})
    i = Base.fieldindex(TrackerOptions{Nothing}, :regular)
    # Positional calls from the revision without a factorization tag.
    args[i] isa RegularPathOptions && return TrackerOptions(args..., nothing)
    regular = args[2] === :pade21 ? _STRICT_RULES : _REGULAR_OFF
    TrackerOptions(args[1:i-1]..., regular, args[i:end]...)
end

@inline function _auto_floor_cost_units(merged, base_steps::Int, base_dd::Int, base_qd::Int, kw)
    if !haskey(kw, :max_cost_units) &&
            (merged.max_steps > base_steps || merged.max_dd_steps > base_dd ||
             merged.max_qd_steps > base_qd)
        floor_cost = max(merged.max_cost_units,
            merged.max_steps + 15 * merged.max_dd_steps + 150 * merged.max_qd_steps)
        return merge(merged, (max_cost_units = floor_cost,))
    end
    merged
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
    merged = _auto_floor_cost_units(merge(base, values(kw)),
        base.max_steps, base.max_dd_steps, base.max_qd_steps, kw)
    TrackerOptions(; merged...)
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
    merged = _auto_floor_cost_units(merge(base, vals),
        o.max_steps, o.max_dd_steps, o.max_qd_steps, kw)
    TrackerOptions(; merged...)
end

# Honor EndgameOptions.boundary_forcing on the boundary first pass so
# `boundary_forcing = false` also disables early interior Newton stopping.
@inline function _first_pass_boundary_options(options::TrackerOptions, forcing::Bool)
    _pade_predictor(options) || return options
    options.regular.early_newton == forcing && return options
    with_options(options; regular = with_options(options.regular; early_newton = forcing))
end

const ExtPoint = Union{Nothing,Vector{ComplexDF64},Vector{ComplexQD}}

@inline function _default_exit_reason(status::Symbol)
    status === :success ? :ok :
    status === :accuracy_limit ? :accuracy_limit :
    status === :terminated_nonfinite ? :nonfinite :
    status === :terminated_off_variety ? :off_variety :
    status === :step_size_too_small ? :pinched_singularity :
    :budget_progressing
end

"""
    TrackerResult

`status` is `:success`, `:step_size_too_small`, `:max_steps`, `:accuracy_limit` (Newton
stalls at `max_precision`), `:terminated_nonfinite` or an invalid start code. Use
[`is_invalid_startvalue`](@ref) to test the latter. The properties `return_code` and
`solution` give the v2 code and coordinates. The field `t` is the fraction of the
segment completed. For the actual path parameter, use `state(tracker).t`.
`reason` classifies the exit cleanly as `:ok`, `:pinched_singularity`, `:divisor_blowup`,
`:budget_progressing`, `:accuracy_limit`, `:invalid_start`, or `:nonfinite`.
`cost_units` records total weighted step work `1*N_f64 + 2*N_ddres + 15*N_dd + 150*N_qd`.
On non-`:success` exits, `(chk_t, chk_x)` holds the last clean pre-stall checkpoint (if any)
so local bypass detours can branch right ahead of the obstacle without re-tracking from `t = 0`.
`accuracy` is the last Newton update in the weighted norm: at the endpoint on success,
at the point where tracking stopped otherwise.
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
    chk_x::Union{Nothing,Vector{ComplexF64}}
    r::Float64
end
Base.show(io::IO, ::MIME"text/plain", o::TrackerOptions) =
    _print_block(io -> _print_fieldnames(io, o; title = "TrackerOptions"), io)

function Base.show(io::IO, r::TrackerResult)
    print(io, "TrackerResult(:", r.return_code, ", fraction = ", round(r.t; sigdigits = 5), ")")
end
function _print_tracking_precision(io, r)
    _print_fieldname(io, "extended precision during tracking", r.extended_precision_used)
    _print_fieldname(io, "point stored in extended precision", r.extended_precision)
end
Base.show(io::IO, ::MIME"text/plain", r::TrackerResult) = _print_block(io) do io
    println(io, "TrackerResult:")
    println(io, " • return_code → :", r.return_code)
    is_success(r) || _print_fieldname(io, :reason, r.reason)
    _print_fieldname(io, "segment fraction", r.t)
    isnan(r.accuracy) || _print_fieldname(io, "estimated accuracy", r.accuracy)
    _print_steps(io, r.accepted_steps, r.rejected_steps)
    _print_fieldname(io, :factorizations, r.factorizations)
    _print_tracking_precision(io, r)
    _print_coordinates(io, is_success(r) ? "solution" : "last point", r.x, "solution(r)")
end
TrackerResult(status, x, t, accuracy, accepted_steps, rejected_steps, factorizations, solves) =
    TrackerResult(status, x, t, accuracy, accepted_steps, rejected_steps, factorizations, solves,
        nothing, _default_exit_reason(status), accepted_steps + rejected_steps, NaN, nothing, 1.0 - Float64(t))
TrackerResult(status, x, t, accuracy, accepted_steps, rejected_steps, factorizations, solves, x_ext) =
    TrackerResult(status, x, t, accuracy, accepted_steps, rejected_steps, factorizations, solves,
        x_ext, _default_exit_reason(status), accepted_steps + rejected_steps, NaN, nothing, 1.0 - Float64(t))
TrackerResult(status, x, t, accuracy, accepted_steps, rejected_steps, factorizations, solves,
        x_ext, reason, cost_units, chk_t, chk_x) =
    TrackerResult(status, x, t, accuracy, accepted_steps, rejected_steps, factorizations, solves,
        x_ext, reason, cost_units, chk_t, chk_x, 1.0 - Float64(t))
is_success(r::TrackerResult) = r.status === :success

# Newton and Taylor buffers in element type E: accepted point, predicted/corrector point,
# Newton update, parameters, cached geometric log-ratios, H(x, t), H_x, its LU, and Taylor
# coefficients of the path and parameters.
mutable struct Extended{E,L}
    const x::Vector{E}
    const x̂::Vector{E}
    const Δx::Vector{E}
    const p::Vector{E}
    const L::Vector{E}
    const u::Vector{E}
    const U::Matrix{E}
    const LU::L
    const tx::ModelKit.TaylorVector{4,E}
    const tp::ModelKit.TaylorVector{4,E}
    const tx1::ModelKit.TaylorVector{1,E}
    const tx2::ModelKit.TaylorVector{2,E}
    const tx3::ModelKit.TaylorVector{3,E}
    const tp_lin::ModelKit.TaylorVector{2,E}
    const tp_slope_key::Base.RefValue{Tuple{ComplexF64,ComplexF64,Bool,Int}}
    const aux::Any
    at_f64::Float64
end
@noinline _make_dd_qr(m::Int, n::Int)::SolverDDLA = SolverDDLA(SplitDDQR(m, n))
# double-double uses SolverDDLA (SplitDDLU or SplitDDQR), quad-double uses SolverExtLA
extended_lu(::Type{ComplexDF64}, m::Integer, n::Integer) =
    Int(m) > Int(n) ? Base.inferencebarrier(_make_dd_qr)(Int(m), Int(n))::SolverDDLA : SolverDDLA(SplitDDLU(n))
extended_lu(::Type{E}, m::Integer, n::Integer) where {E} =
    Int(m) > Int(n) ? SolverExtLA{E}(ExtendedQR{E}(m, n)) : SolverExtLA{E}(ExtendedLU{E}(n))
extended_lu(::Type{E}, n::Integer) where {E} = extended_lu(E, n, n)
_extended_log_ratios(::Type{E}, ::AbstractSolverHomotopy) where {E} = E[]
_update_ext_log_ratios!(L::Vector{E}, ::AbstractSolverHomotopy) where {E} = L
function Extended{E}(H::AbstractSolverHomotopy, m::Integer, n::Integer) where {E}
    mi, ni = Int(m), Int(n)
    np = homotopy_param_dim(H)
    Extended(zeros(E, ni), zeros(E, ni), zeros(E, ni),
        zeros(E, np), _extended_log_ratios(E, H), zeros(E, mi), zeros(E, mi, ni),
        extended_lu(E, mi, ni), ModelKit.TaylorVector{4}(E, ni), ModelKit.TaylorVector{4}(E, np),
        ModelKit.TaylorVector{1}(E, ni), ModelKit.TaylorVector{2}(E, ni),
        ModelKit.TaylorVector{3}(E, ni), ModelKit.TaylorVector{2}(E, np),
        Ref((ComplexF64(NaN, NaN), ComplexF64(NaN, NaN), false, 0)),
        make_extended_aux(E, H), 0.0)
end
Extended{E}(H::AbstractSolverHomotopy, n::Integer) where {E} = Extended{E}(H, n, n)

# Hysteresis precision de-escalation parameters
const DEESC_INITIAL = 8
const DEESC_MAX = 512
const DEESC_CONTRACTION = 0.05
const DEESC_DD_COND = 1e8
const DEESC_QD_COND = 1e22

# Rule A precision escalation thresholds (4-5 decades above DEESC_*_COND for hysteresis)
const COND_ESCALATE_DD = 1e12
const COND_ESCALATE_QD = 1e27
# Guard on DD-RHS mixed Taylor predictor in QUAD_DOUBLE: beyond κ ≈ 1e12 even κ³·ε_DD ≳ 1
const QD_MIXED_TAYLOR_COND = 1e12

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
end

function _QRDetProj(m::Int, n::Int)
    _QRDetProj(m, n,
        Matrix{Float64}(undef, n, m), Matrix{Float64}(undef, n, m),
        ones(Float64, m), zeros(Int, m), 0,
        Vector{Float64}(undef, m), Vector{Float64}(undef, m),
        Matrix{Float64}(undef, n, n), Matrix{Float64}(undef, n, n),
        Matrix{ComplexF64}(undef, n, n), SplitLU(n), false)
end

function Base.copy(q::_QRDetProj)
    _QRDetProj(q.m, q.n, copy(q.Qr), copy(q.Qi), copy(q.rs), copy(q.rs_exp), q.rs_exp_sum,
        similar(q.br), similar(q.bi), similar(q.Mr), similar(q.Mi), similar(q.M),
        SplitLU(q.n), q.valid)
end

mutable struct _RegularHistory
    last_h::Float64
    signature::Vector{ComplexF64}
    update::Vector{ComplexF64}
    fixed::Union{Nothing,_FixedProbe}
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
    qr_proj::Union{Nothing,_QRDetProj}
end

function _RegularHistory()
    _RegularHistory(0.0, ComplexF64[], ComplexF64[], nothing,
        false, false, false, 1.0, 0.0, 1.0, 0, 1.0, 0.0, 1.0, 0, 1.0, 0, 0.0,
        1.0, 0.0, 1.0, 0, false, 0,
        false, false, 0, false, false,
        Float64[], Float64[], Float64[], Float64[], Float64[],
        false, false, false, false, ComplexF64[], nothing)
end

Base.copy(p::_RegularHistory) = _RegularHistory(p.last_h, copy(p.signature), copy(p.update),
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
    isnothing(p.qr_proj) ? nothing : copy(p.qr_proj))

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
    nothing
end

# Mutable tracking progress and checkpoint state for `drive_line` (replaces positional
# splats so paused chords can be resumed cleanly without mutating ParameterHomotopy).
mutable struct TrackState
    x::Vector{ComplexF64}
    r::Float64
    Δt::Float64
    last_trial_step::Float64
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
    history::Union{Nothing,_RegularHistory}
end
TrackState(x::Vector{ComplexF64}, Δt::Float64, β_eff::Float64 = 0.4) =
    TrackState(x, 1.0, Δt, 0.0, 0, 0, 0, 0, 0, 0, -1, 0, false, 0.0, false, 0, DEESC_INITIAL, -1,
        β_eff, 0, 8, 0, 2, 0, 0, 0, 0, 0.0, 0.0, NaN, NaN, similar(x), similar(x), nothing)

_path_steps(st::TrackState) = st.accepted + st.rejected
_path_steps(r::TrackerResult) = r.accepted_steps + r.rejected_steps

function reset_track_state!(st::TrackState, x₀::AbstractVector, opts::TrackerOptions)
    copyto!(st.x, x₀)
    st.r = 1.0
    st.Δt = opts.initial_step
    st.last_trial_step = 0.0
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
    st
end

@inline function _clear_trial_state!(st::TrackState)
    p = st.history
    p === nothing && return nothing
    p.det_trial_ok = false
    p.det_iter_k = 0
    p.had_has_trial = false
    p.probe_pending_arm = false
    p.probe_keep_armed = false
    nothing
end

@inline function copy_track_state(st::TrackState, Δt::Float64 = st.Δt)
    TrackState(copy(st.x), st.r, Δt, st.last_trial_step, st.factorizations, st.solves, st.accepted, st.rejected,
        st.successes, st.failures, st.last_change, st.stalls, st.start_clock, st.t,
        st.mixed_predictor, st.clean_steps, st.deesc_threshold, st.last_deesc, st.β_eff,
        st.tau_refresh_skip, st.tau_refresh_backoff, st.mixed_skip, st.mixed_backoff,
        st.dd_steps, st.qd_steps, st.cost_units, st.step_mark, st.t_win_prev, st.t_win_cur,
        st.chk_t1, st.chk_t2,
        copy(st.chk_x1), copy(st.chk_x2), st.history === nothing ? nothing : copy(st.history))
end

@inline function step_growth_factor(iters::Int, Θ::Float64, opts::TrackerOptions)
    if iters == 1
        return (2.0, 1.15)
    elseif iters == 2 && isfinite(Θ) && Θ < 0.05
        # For 3rd-order predictor, Θ ∝ h⁴ => safe scale ~ (0.1 / Θ)^(1/4)
        return (clamp(sqrt(sqrt(0.1 / max(Θ, 1e-6))), 1.0, 2.0), 1.1)
    else
        return (0.0, 1.0)
    end
end

@inline function apply_f64_step_growth!(st::TrackState, iters::Int, Θ::Float64,
        opts::TrackerOptions)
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
    nothing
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
function DDResidualBuf(H::AbstractSolverHomotopy, m::Integer, n::Integer)
    np = homotopy_param_dim(H)
    DDResidualBuf(zeros(ComplexDF64, Int(n)), zeros(ComplexDF64, np), zeros(ComplexDF64, Int(m)),
        _extended_log_ratios(ComplexDF64, H), make_extended_aux(ComplexDF64, H), 0.0)
end
DDResidualBuf(H::AbstractSolverHomotopy, n::Integer) = DDResidualBuf(H, n, n)

# Rungs of the precision ladder: Float64 (Jacobian, residual, LU, Taylor coefficients);
# Float64 with the residual H(x, t) in double-double (mixed-precision iterative
# refinement); everything in double-double; everything in quad-double. Rungs escalate on
# stalls and de-escalate with hysteresis after sustained clean steps.
const F64, F64_DD_RESIDUAL, DOUBLE_DOUBLE, QUAD_DOUBLE = 0, 1, 2, 3
const _ENDGAME_RESIDUAL = EXTENDED_TRACKING ? F64_DD_RESIDUAL : F64

# Specialize the precision state itself. A runtime max_precision setting
# cannot make reads from a mutable Ref constant for the compiler.
struct _FixedFloat64 end
@inline Base.getindex(::_FixedFloat64) = F64
@inline function Base.setindex!(::_FixedFloat64, level::Int)
    level == F64 || _extended_tracking_disabled()
    level
end
@noinline _extended_tracking_disabled() =
    throw(ArgumentError("Use the adaptive Wasm build for higher precision"))
const _PrecisionState = EXTENDED_TRACKING ? Base.RefValue{Int} : _FixedFloat64
const _ResidualStorage = EXTENDED_TRACKING ? Base.RefValue{Union{Nothing,DDResidualBuf}} : Nothing
const _DDStorage = EXTENDED_TRACKING ?
    Base.RefValue{Union{Nothing,Extended{ComplexDF64,SolverDDLA}}} : Nothing
const _QDBuffer = Extended{ComplexQD,SolverExtLA{ComplexQD}}
const _QDStorage = !EXTENDED_TRACKING ? Nothing :
    WASM_BUILD ? Base.RefValue{Union{Nothing,_QDBuffer}} : Base.RefValue{Any}

"""
    Tracker(H; options = TrackerOptions())

A tracker for the paths of the homotopy `H`. Use [`track`](@ref) to follow a path. See also
[`TrackerOptions`](@ref) and [`path_info`](@ref).
"""
mutable struct Tracker{H<:AbstractSolverHomotopy,Seg,L,Tag}
    const homotopy::H
    const seg::Seg
    const options::TrackerOptions{Tag}
    const boundary_forcing::Bool
    const u::Vector{ComplexF64}
    const U::Matrix{ComplexF64}
    const LU::L
    const ẋ::Vector{ComplexF64}
    const x̂::Vector{ComplexF64}
    const Δx::Vector{ComplexF64}
    # weighted norm: Mᵢ = max |xᵢ| on the path so far, weights wᵢ (see TrackerOptions)
    const M::Vector{Float64}
    const w::Vector{Float64}
    # problem scale sᵢ for `floor = :start_set`, see `set_scale!`
    const s::Vector{Float64}
    # Taylor coefficients of the path at the accepted point: row k+1 holds x_k
    const tx::ModelKit.TaylorVector{4,ComplexF64}
    const tx1::ModelKit.TaylorVector{1,ComplexF64}
    const tx2::ModelKit.TaylorVector{2,ComplexF64}
    const tx3::ModelKit.TaylorVector{3,ComplexF64}
    # trust region τ (pole distance) at the accepted point
    const τ::Base.RefValue{Float64}
    # extended-precision buffers, allocated lazily on first use of each rung.
    # Native builds normally defer quad-double compilation. AOT builds can
    # specialize the kernels while still allocating the buffer on first use.
    const dd_res::_ResidualStorage
    const dd_buf::_DDStorage
    const qd_buf::_QDStorage
    # precision of the corrector on the current path: a rung of the precision ladder
    const rung::_PrecisionState
    # reusable scratch TrackState for one-off derivative/refinement helpers
    const scratch_st::TrackState
    # Short probes and regular finishes during regeneration only.
    local_start_step::Bool
    const power_path::Bool
    # Public tracking owns the current path. Internal solver kernels use their own workspaces.
    current::Union{Nothing,TrackState,TrackerResult}
end

# A SIMD batch has its own fixed LU layout. A tag that declines a
# homotopy leaves the tracker eligible for the regular batch kernels.
can_batch_track(T::Tracker) = T.LU isa SolverLU && can_batch_track(T.homotopy, T.options)
function _can_batch_track(Ts)
    can_batch_track(first(Ts)) && all(t -> t.LU isa SolverLU, Ts)
end

function dd_res_buffer(T::Tracker)
    EXTENDED_TRACKING || _extended_tracking_disabled()
    b = T.dd_res[]
    b !== nothing && return b
    T.dd_res[] = DDResidualBuf(T.homotopy, length(T.u), length(T.x̂))
end
function dd_buffer(T::Tracker)
    EXTENDED_TRACKING || _extended_tracking_disabled()
    b = T.dd_buf[]
    b !== nothing && return b
    T.dd_buf[] = Extended{ComplexDF64}(T.homotopy, length(T.u), length(T.x̂))
end
@static if WASM_BUILD && EXTENDED_TRACKING
    @noinline _alloc_qd_buffer(H::AbstractSolverHomotopy, m::Int, n::Int)::_QDBuffer =
        Extended{ComplexQD}(H, m, n)
else
    @noinline _alloc_qd_buffer(H::AbstractSolverHomotopy, m::Int, n::Int)::Any =
        Extended{ComplexQD}(H, m, n)
end
function qd_buffer(T::Tracker)
    EXTENDED_TRACKING || _extended_tracking_disabled()
    b = T.qd_buf[]
    b !== nothing && return b
    @static if WASM_BUILD && EXTENDED_TRACKING
        T.qd_buf[] = _alloc_qd_buffer(T.homotopy, length(T.u), length(T.x̂))
    else
        T.qd_buf[] = Base.inferencebarrier(_alloc_qd_buffer)(T.homotopy, length(T.u), length(T.x̂))
    end
end
@noinline _refresh_qd_log_ratios!(Q::Extended, H::AbstractSolverHomotopy) =
    (_update_ext_log_ratios!(Q.L, H); nothing)
function _refresh_tracker_log_ratios!(T::Tracker)
    EXTENDED_TRACKING || return nothing
    H = T.homotopy
    homotopy_is_linear_t(H) && return nothing
    b_res = T.dd_res[]
    b_res !== nothing && _update_ext_log_ratios!(b_res.L, H)
    b_dd = T.dd_buf[]
    b_dd !== nothing && _update_ext_log_ratios!(b_dd.L, H)
    b_qd = T.qd_buf[]
    b_qd !== nothing && Base.inferencebarrier(_refresh_qd_log_ratios!)(b_qd, H)
    nothing
end

# the precision of Jacobian, LU and Taylor coefficients of a rung, as in `MAX_LEVEL`
precision_level(T::Tracker) = max(T.rung[] - 1, 0)
const MAX_LEVEL = (float64 = 0, double_double = 1, quad_double = 2)
# the rung a path starts on
initial_rung(o::TrackerOptions) = o.residual === :double_double ? F64_DD_RESIDUAL : F64

Tracker(H::AbstractSolverHomotopy; options = TrackerOptions()) =
    Tracker(H, options isa NamedTuple ? _tracker_options(; options...) : options, false)
function Tracker(H::AbstractSolverHomotopy, options::TrackerOptions, boundary_forcing::Bool)
    H = solver_homotopy(H)
    if !EXTENDED_TRACKING && (options.residual !== :float64 || options.max_precision !== :float64)
        _extended_tracking_disabled()
    end
    m, n = size(H)
    m ≥ n || _throw_underdetermined(m, n)
    options.trust_region && options.predictor_order != 3 &&
        throw(ArgumentError("trust_region needs predictor_order = 3"))
    1 ≤ options.predictor_order ≤ 3 ||
        throw(ArgumentError("predictor_order must be 1, 2 or 3"))
    options.regular != _REGULAR_OFF && options.predictor !== :pade21 &&
        throw(ArgumentError("use regular options with predictor = :pade21"))
    options.predictor in (:taylor, :pade21) ||
        throw(ArgumentError("predictor must be :taylor or :pade21"))
    _pade_predictor(options) && options.predictor_order != 3 &&
        throw(ArgumentError("predictor = $(options.predictor) needs predictor_order = 3"))
    options.floor in (:path_max, :start_set) ||
        throw(ArgumentError("floor must be :path_max or :start_set"))
    options.residual in (:float64, :double_double, :adaptive) ||
        throw(ArgumentError("residual must be :float64, :double_double or :adaptive"))
    options.max_precision in keys(MAX_LEVEL) ||
        throw(ArgumentError("max_precision must be :float64, :double_double or :quad_double"))
    options.max_steps ≥ 1 || throw(ArgumentError("max_steps must be ≥ 1"))
    options.max_dd_steps ≥ 1 || throw(ArgumentError("max_dd_steps must be ≥ 1"))
    options.max_qd_steps ≥ 1 || throw(ArgumentError("max_qd_steps must be ≥ 1"))
    options.max_cost_units ≥ 1 || throw(ArgumentError("max_cost_units must be ≥ 1"))
    options.mode in (:main, :endgame_sampler, :chart) ||
        throw(ArgumentError("mode must be :main, :endgame_sampler or :chart, got :$(options.mode)"))
    Tracker(H, make_segment(H), options, boundary_forcing, zeros(ComplexF64, m),
        zeros(ComplexF64, m, n), _tracker_factorization(H, m, n, options.factorization),
        zeros(ComplexF64, n), zeros(ComplexF64, n), zeros(ComplexF64, n),
        zeros(n), zeros(n), zeros(n), ModelKit.TaylorVector{4}(ComplexF64, n),
        ModelKit.TaylorVector{1}(ComplexF64, n), ModelKit.TaylorVector{2}(ComplexF64, n),
        ModelKit.TaylorVector{3}(ComplexF64, n), Ref(Inf),
        EXTENDED_TRACKING ? _ResidualStorage(nothing) : nothing,
        EXTENDED_TRACKING ? _DDStorage(nothing) : nothing,
        EXTENDED_TRACKING ? _QDStorage(nothing) : nothing,
        EXTENDED_TRACKING ? Ref(initial_rung(options)) : _FixedFloat64(),
        TrackState(zeros(ComplexF64, n), 0.0), false, _power_path(unwrap_homotopy(H)), nothing)
end

# Specialize on the collection so indexing and taking the magnitude of
# each start coordinate do not require dynamic dispatch or boxing.
function compute_scale!(s::Vector{Float64}, starts)
    k = length(starts)
    k == 0 && return s
    v = Vector{Float64}(undef, k)
    hi_idx = max(1, k - min(k ÷ 50, 3))
    @inbounds for i in eachindex(s)
        for j = 1:k
            x = starts[j]
            i == 1 && _check_start(x, length(s))
            v[j] = Float64(abs(x[i]))
        end
        sort!(v)
        v_hi = v[hi_idx]
        # Exclude numerical-zero coordinates from invariant coordinate hyperplanes (e.g.
        # z = 0 on >50% of start solutions), while staying exactly scale-invariant under
        # xᵢ ↦ dᵢ xᵢ and immune to up to 3 upper outliers when k ≥ 50.
        thr = 1e-12 * v_hi
        lo = 1
        if thr > 0.0
            while lo ≤ k && v[lo] ≤ thr
                lo += 1
            end
        end
        lo > k && (lo = 1)
        m = k - lo + 1
        mid = lo + (m - 1) ÷ 2
        s[i] = isodd(m) ? v[mid] : (v[mid] + v[mid + 1]) / 2
    end
    s
end

"""
    set_scale!(T::Tracker, starts)

Set the problem scale `sᵢ = median |xᵢ|` over the start solutions `starts`, used by
`floor = :start_set`.
"""
function set_scale!(T::Tracker, @nospecialize(starts))
    _start_scale!(T.s, T.homotopy, starts)
    T
end

# A coordinate that vanishes on all start points is only zero up to rounding errors of the size
# of the whole point. This noise is not a scale. Such a coordinate gets the scale of the whole
# point. Then its weight is at least `scale_floor` times the norm of the point, as in version 2,
# where this bound holds for all coordinates. Here coordinates may have different units.
# A moving slice mixes the coordinates, so different units are not possible there.
_noise_level(H) = unwrap_homotopy(H) isa AbstractSubspaceHomotopy ? 1e-8 : 1e-12

function _replace_noise_scales!(s::Vector{Float64}, level::Float64)
    m = maximum(s; init = 0.0)
    for i in eachindex(s)
        s[i] <= level * m && (s[i] = m)
    end
    s
end

_start_scale!(s::Vector{Float64}, H, @nospecialize(starts)) =
    _replace_noise_scales!(compute_scale!(s, starts), _noise_level(H))

# Update Mᵢ with the accepted point x and recompute the weights. A coordinate whose weight
# is zero gets the largest weight of the others (or 1).
@inline function _update_weights!(M::Vector{Float64}, w::Vector{Float64}, x::AbstractVector,
        s::Vector{Float64}, opts::TrackerOptions,
        inv_w::Union{Nothing,Vector{Float64}} = nothing)
    δ = opts.scale_floor
    use_start = opts.floor === :start_set
    wmax = 0.0
    any_zero = false
    @inbounds for i in eachindex(x)
        xi = x[i]
        a = if xi isa ComplexF64
            xr, xim = real(xi), imag(xi)
            r2 = muladd(xr, xr, xim * xim)
            (0x1p-996 <= r2 < 0x1p996) ? sqrt(r2) : abs(xi)
        else
            abs(xi)
        end
        mi = a > M[i] ? a : M[i]
        M[i] = mi
        f = use_start ? δ * s[i] : δ * (mi > s[i] ? mi : s[i])
        wi = a > f ? a : f
        w[i] = wi
        inv_w !== nothing && (inv_w[i] = 1.0 / wi)
        wi > wmax && (wmax = wi)
        any_zero |= (wi == 0.0)
    end
    if any_zero
        wmax == 0.0 && (wmax = 1.0)
        inv_wmax = 1.0 / wmax
        @inbounds for i in eachindex(w)
            if w[i] == 0.0
                w[i] = wmax
                inv_w !== nothing && (inv_w[i] = inv_wmax)
            end
        end
    end
    w
end

update_weights!(T::Tracker, x) = _update_weights!(T.M, T.w, x, T.s, T.options)

@noinline function _weighted_norm_safe(v, w)
    m = 0.0
    @inbounds for i in eachindex(v)
        a = abs(v[i]) / w[i]
        m = max(m, a)
    end
    m
end

# Branchless SIMD-friendly scaled squared-norm fast path in the normal Float64 window
# with a single post-loop range check; falls back to `_weighted_norm_safe` on overflow,
# underflow, zero, or NaN so NaN always propagates and extreme scales stay exact.
function weighted_norm(v, w)
    nrm2 = 0.0
    @inbounds for i in eachindex(v)
        vi = v[i]
        wi = w[i]
        sr, si = real(vi) / wi, imag(vi) / wi
        nrm2 = max(nrm2, muladd(sr, sr, si * si))
    end
    (0x1p-996 <= nrm2 < 0x1p996) ? sqrt(nrm2) : _weighted_norm_safe(v, w)
end

