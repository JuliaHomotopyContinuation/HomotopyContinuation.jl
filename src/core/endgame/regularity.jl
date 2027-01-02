export EndgameOptions, Endgame, EndgameResult, endgame, track_endgame

# Endgames for singular endpoints and diverging paths (measurements in
# benchmarks/log/CHANGELOG.md, E1 and S2–S10).
#
# Remaining time c = 1 - t; the endgame starts at the boundary c = r_e with a regular point
# of the path. `:auto` is a cascade:
#
# 1. finish attempt: plain tracking r_e → 0 with a step budget; the endpoint is kept if it
#    passes the regularity test (Newton converges, the column-scaled Jacobian is not
#    numerically singular, and Newton from a perturbed point contracts quadratically:
#    near a singular root it is only linear, Θ ≈ 1 - 1/μ).
# 2. power series: samples on c_k = r_e λ^k, each with dx/dc, mapped to the projective
#    point Z = (z₀, z₀ x) on a random patch z₀ (1 + a·(x ./ s)) = 1 (s the start-set scale).
#    Z has a convergent Puiseux series at c = 0 also for a diverging path, so the same fit
#    computes singular endpoints and decides divergence (ẑ₀ → 0). Winding number m by
#    trial: the smallest m whose Hermite fit through two samples predicts the next one;
#    estimate: Hermite in s = c^(1/m) through the last `n_samples` samples at s = 0.
# 3. Cauchy (if the power series gives up): loops of `cauchy_points` chords at radius ρ
#    until the path closes (winding number m); estimate = mean of Z over the loop. The
#    mean is accepted only if the Z samples have no negative Fourier modes in s (the
#    operating-zone gate; outside the zone the mean of a pole a/c + b is the junk b); a
#    pole fraction > 1 of x at two radii in a row says infinity.
#
# Divergence rule: |ẑ₀| ≤ max(1/infinity_threshold, 10 · error) · ‖Ẑ‖∞ of a converged
# estimate is at infinity.

# Thresholds of the endgame's decisions (dimensionless: relative accuracies, ratios).
# Regularity test (`check_regular`): Newton converges to REGULAR_ACCURACY within
# REGULAR_NEWTON updates, failing once an update shrinks by less than REGULAR_STAGNATION
# (from the third on); then Newton from points perturbed by PERTURBATIONS (relative per
# coordinate, floored at PERTURBATION_FLOOR times the start-set scale) contracts
# quadratically: Θ < QUADRATIC, or Θ < QUADRATIC_FALL and falling by that factor.
const REGULAR_ACCURACY = 1.0e-13
const REGULAR_NEWTON = 6
const REGULAR_STAGNATION = 0.5
const PERTURBATION_FLOOR = 1.0e-12
const PERTURBATIONS = (1.0e-6, 1.0e-9, 1.0e-12)
const QUADRATIC = 0.01
const QUADRATIC_FALL = 0.1
# a singular estimate is a zero if its residual ratio is ≤ 10 × accuracy + RESIDUAL_FLOOR
const RESIDUAL_FLOOR = 1.0e-14
# an estimate with winding number 1, agreement < FINISH_AGREEMENT and |ẑ₀| > FINISH_FINITE
# ‖Ẑ‖∞ looks regular: plain tracking may finish it (the power series at most once per
# decrease of c by FINISH_SPACING)
const FINISH_AGREEMENT = 1.0e-6
const FINISH_FINITE = 1.0e-6
const FINISH_SPACING = 1.0e-3
# best estimate of an exhausted endgame: kept if its agreement is below this
const BEST_AGREEMENT = 1.0e-8
# power series: the winding number m is the smallest whose prediction error is within
# WINDING_TRIAL × the smallest plus WINDING_NOISE ‖Z‖∞; at most MAX_SAMPLES samples. The
# valuation rule for infinity: the last three valuations of z₀ above VALUATION_MIN, spread
# below VALUATION_SPREAD of the largest, |z₀| / ‖Z‖ down to VALUATION_DECREASE of the first
const WINDING_TRIAL = 4
const WINDING_NOISE = 1.0e-13
const WINDING_BASE = 16
const MAX_SAMPLES = 60
const VALUATION_MIN = 0.02
const VALUATION_SPREAD = 0.05
const VALUATION_DECREASE = 0.05
# Cauchy: at most MAX_LOOP_RADII radii; a loop closes when it returns within
# CLOSURE_DISTANCE and CLOSURE_SEPARATION × the distance to the other sheets (weights |xᵢ|
# floored at LOOP_WEIGHT_FLOOR σᵢ); the operating zone has pole fraction < ZONE_POLE_FRACTION
# of the projective samples; POLE_NOISE is the relative noise floor of the Fourier modes
const MAX_LOOP_RADII = 40
const CLOSURE_DISTANCE = 1.0e-6
const CLOSURE_SEPARATION = 1.0e-3
const LOOP_WEIGHT_FLOOR = 1.0e-4
const ZONE_POLE_FRACTION = 1.0e-3
const POLE_NOISE = 1.0e-14
# confirmation of a winding-1 singular verdict: the path must be within relative distance
# CONFIRM_DISTANCE of it at its radius / CONFIRM_RADIUS_RATIO; `rewind` divides its radii
# by REWIND_RATIO
const CONFIRM_RADIUS_RATIO = 10
const CONFIRM_DISTANCE = 0.1
const REWIND_RATIO = 10

"""
    EndgameOptions(; options...)
    EndgameOptions(targets, profile = :default; options...)

Options controlling the behaviour of an [`EndgameTracker`](@ref). Here, `targets` is `:regular`, `:isolated` or `:all`, and the `profile` is `:fast`, `:default` or `:thorough`. They are the same as in [`solve`](@ref)
and determine the default values. The values below are those without a profile.

## Options

* `boundary = 0.1`: The point `t` in time where the endgame starts.
* `method = :auto`: The method for singular endpoints. Possible values are `:power_series`, `:cauchy` and `:auto`. For `:auto` the power series method is used first, and Cauchy's endgame is used if this is not successful.
* `max_winding = nothing`: The maximal winding number which is attempted. By default, this is 64 for the power series method (see `max_winding_search`) and 32 for Cauchy's endgame, where winding numbers larger than 16 are only
  attempted if the path looks promising.
* `tol = 1e-12`: The endgame is finished if two successive estimates of the endpoint agree up to this relative tolerance.
* `infinity_threshold = 1e10`: An endpoint is considered to be at infinity if a coordinate is larger than this relative to its scale.
* `sing_cond = 1e15`: If the condition number of the Jacobian is larger than this, a solution is only considered non-singular if it can be certified. If certificates are available, this is already the case for
  condition numbers larger than `1e12`.
* `cluster_rtol = 1e-4`: Singular endpoints with a relative distance smaller than this are considered as the same solution. This is used by [`solve`](@ref).
* `confirm = :all`: Whether doubtful results are checked by tracking the path to ``t=0``. For `:finite` paths that seem to diverge are not checked, and for `:none` there is no check. The
  profile `:fast` uses `:finite` for `targets = :isolated`. Note that a solution with very large coordinates can look like a diverging path.

### Parameters
These parameters control the behaviour during the endgame.

* `sample_ratio = 0.25`: The ratio of two successive values of `t` at which the path is sampled.
* `n_samples = 3`: The number of samples for the power series method.
* `cauchy_points = 8`: The number of line segments of a loop in Cauchy's endgame.
* `min_radius = 1e-14`: The smallest value of `t` at which the path is sampled.
* `boundary_forcing = true`: Whether [`solve`](@ref) can use a larger tolerance for Newton's method between the endpoints of a path. The endpoints and the samples are always computed with full accuracy.
* `polish_cond = 1e5`: If the condition number is larger than this, there are additional Newton steps during the endgame. See [`TrackerOptions`](@ref). Use `Inf` to disable this.

### Limits

* `finish_budget = 150`: The maximal number of steps for tracking the path directly to ``t=0``. This is attempted first.
* `segment_budget = 300`: The maximal number of steps between two samples.
* `confirm_budget = 2000`: The maximal number of steps for checking a result, see `confirm`.
* `max_dd_steps = 600`, `max_qd_steps = 100` and `max_cost_units = 25_000`: The limits for a single attempt as in [`TrackerOptions`](@ref). They do not apply before the endgame starts.
* `max_total_cost = 20_000`: The limit for the total work in the endgame of a path, in the same units as `max_cost_units`.
* `max_precision = :double_double`: The highest precision in the endgame. If a path already needs quad-double arithmetic when the endgame starts, this is still used.
* `max_qd_retries = 0`, `max_qd_detours = 0` and `allow_cauchy_qd = false`: Whether a failed endgame is repeated in quad-double arithmetic. These are the number of
  attempts on the same path, the number of attempts on a different path in the complex plane, and whether quad-double arithmetic is used in Cauchy's endgame. The profile `:thorough` uses the values `2`, `6` and `true`.
* `rational_recovery_budget = 0`: The limit for the work of an additional attempt for paths which seem to end in a pole of a rational system. The profile `:thorough` uses `2048`.
  This is only used by [`solve`](@ref) for square parameter homotopies with variables in the denominators. A solution that is found in this way is only accepted if it is certified and distinct from all other solutions.
"""
Base.@kwdef struct EndgameOptions
    boundary::Float64 = 0.1
    boundary_forcing::Bool = true
    method::Symbol = :auto
    sample_ratio::Float64 = 0.25
    n_samples::Int = 3
    max_winding::Union{Int, Nothing} = nothing
    tol::Float64 = 1.0e-12
    min_radius::Float64 = 1.0e-14
    finish_budget::Int = 150
    infinity_threshold::Float64 = 1.0e10
    cauchy_points::Int = 8
    sing_cond::Float64 = 1.0e15
    cluster_rtol::Float64 = 1.0e-4
    confirm::Symbol = :all
    confirm_budget::Int = 2000
    max_qd_retries::Int = 0
    max_qd_detours::Int = 0
    # steps per endgame segment (one sample interval or Cauchy chord): a healthy segment
    # takes 2–60; one that needs more is past the point where samples help (#414: a single
    # quad-double segment ran 10,000 steps, 3.4 s)
    segment_budget::Int = 300
    max_dd_steps::Int = 600
    max_qd_steps::Int = 100
    max_cost_units::Int = 25_000
    max_precision::Symbol = :double_double
    polish_cond::Float64 = 1.0e5
    # Concrete policy & budget fields populated by `EndgameOptions(targets, profile; overrides...)`
    run_puiseux::Bool = true
    run_cauchy::Bool = true
    chart_mode::Symbol = :full
    chart_blowup_thresh::Float64 = 1.0e3
    chart_confirm_budget::Int = 300
    drop_positive_dim::Bool = false
    check_cycles::Bool = true
    max_unclosed_radii::Int = 3
    max_total_cost::Int = 20_000
    max_winding_search::Int = 64
    allow_cauchy_qd::Bool = false
    rational_recovery_budget::Int = 0
end

function EndgameOptions(targets::Symbol, profile::Symbol = :default; kw...)
    targets in (:regular, :isolated, :all) ||
        throw(ArgumentError("targets must be :regular, :isolated or :all, got :$targets"))
    prof = if profile === :fast
        (
            confirm = :finite, confirm_budget = 800, max_unclosed_radii = 2, max_total_cost = 6_000,
            max_dd_steps = 300, max_qd_steps = 30, max_cost_units = 8_000,
            max_winding_search = 32,
        )
    elseif profile === :default
        (
            confirm_budget = 2_000, max_unclosed_radii = 3, max_total_cost = 20_000,
            max_winding_search = 64,
        )
    elseif profile === :thorough
        (
            confirm = :all, confirm_budget = 4_000, max_unclosed_radii = 8, max_total_cost = 100_000,
            max_dd_steps = 1_500, max_qd_steps = 250, max_cost_units = 150_000,
            max_qd_retries = 2, max_qd_detours = 6,
            max_winding_search = 128, allow_cauchy_qd = true, rational_recovery_budget = 2048,
        )
    else
        throw(ArgumentError("profile must be :fast, :default or :thorough, got :$profile"))
    end
    targ = if targets === :regular
        (
            confirm = :all, run_puiseux = false, run_cauchy = false, chart_mode = :rescue_only,
            drop_positive_dim = true, check_cycles = false,
        )
    elseif targets === :isolated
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

Base.show(io::IO, ::MIME"text/plain", o::EndgameOptions) =
    Printing.block(io -> Printing.fieldnames_block(io, o), io)

"""
    EndgameResult

The result of the [`endgame`](@ref) for a single path.

## Fields

* `kind`: One of `:regular`, `:singular`, `:at_infinity` and `:failed`.
* `x`: The endpoint. If `kind` is `:at_infinity` or `:failed`, this is the last point that was computed.
* `winding`: The winding number. It is 1 for regular endpoints.
* `accuracy`: The difference of the last two estimates of the endpoint. For a regular endpoint this is the size of the last Newton update.
* `cond`: The condition number of the Jacobian at `x`, or `NaN` if it was not computed.
* `radius`: The last value of `t` at which the path was sampled. It is 0 if the path was tracked to the end.
* `steps`: The number of accepted and rejected steps in the endgame.
* `confirmation`: The result of checking the endpoint by tracking the path to ``t=0``, or `:none` if this was not done. Usually, this is the status of the [`TrackerResult`](@ref). For `:max_steps`
  the number of steps was not sufficient, so that the result is not confirmed. For `:certified_infinity` it is proven that the path diverges. For `:unconfirmed_infinity` the path seems to diverge, but this was not checked. For `:rational_recovered` the
  solution was found by an additional attempt, see the option `rational_recovery_budget` of [`EndgameOptions`](@ref).
"""
struct EndgameResult
    kind::Symbol
    x::Vector{ComplexF64}
    winding::Int
    accuracy::Float64
    cond::Float64
    radius::Float64
    steps::Int
    confirmation::Symbol
    x_ext::ExtPoint
end
EndgameResult(kind, x, winding, accuracy, cond, radius, steps) =
    EndgameResult(kind, x, winding, accuracy, cond, radius, steps, :none, nothing)
EndgameResult(kind, x, winding, accuracy, cond, radius, steps, confirmation) =
    EndgameResult(kind, x, winding, accuracy, cond, radius, steps, confirmation, nothing)

"""
    Endgame(H::AbstractHomotopy, starts; options = TrackerOptions(), endgame = EndgameOptions())

Contains the necessary data structures for the [`endgame`](@ref) of the homotopy `H`. The start solutions `starts` are only used for the scale of the coordinates, see [`set_scale!`](@ref).
"""
mutable struct Endgame{H <: AbstractHomotopy, T <: Tracker, Sym}
    homotopy::H
    options::EndgameOptions
    tracker::T # to the boundary
    finish::T  # finish attempt, max_steps = finish_budget
    confirm::T # confirmation by tracking, max_steps = confirm_budget
    segment::T # endgame segments, initial step 1 (one chord)
    a::Vector{ComplexF64}
    # coordinate scales σᵢ (start-set scale, 1 where it is 0): projective samples and every
    # decision on them use u = x ./ σ, so they do not depend on the units of x
    σ::Vector{Float64}
    steps::Int
    cost_units::Int
    # the current verdict may hide a regular endpoint (see `endgame`)
    suspect::Bool
    # the system and task-private cache for certificates in `check_regular`
    certsys::Any
    cert_cache::Union{Nothing, CertifyCache}
    real_system::Bool
    cert_level::Symbol
    last_cert::Union{Nothing, SolutionCertificate}
    last_residual::Float64
    last_cond::Float64
    # preallocated scratch for zero-allocation check_regular and residual_ratio
    ybuf::Vector{ComplexF64}
    y2buf::Vector{ComplexF64}
    ubuf::Vector{ComplexF64}
    scbuf::Vector{Float64}
    phase::Vector{ComplexF64}
    Jbuf::Matrix{ComplexF64}
    cond_lu::SolverLU
    c_v::Vector{ComplexF64}
    c_ξ::Vector{ComplexF64}
    c_x::Vector{ComplexF64}
    reg_state::TrackState
    # polynomial target system (for deflation & rational-pole gating) and chart source system
    poly_sys::Union{Nothing, ModelKit.System}
    chart_sys::Union{Nothing, ModelKit.System}
    # optional column scaling `d` when target wraps F as G(y) = c .* F(d .* y) (`x = d .* y`)
    coord_scale::Union{Nothing, Vector{Float64}}
    # cached SystemGeometry, task-private rational denominator state, and shared row_ref[1:n]
    geom::Union{Nothing, SystemGeometry}
    denom_state::Union{Nothing, DenomEvalState}
    row_ref::Vector{Float64}
    charts::Dict{ChartKey, Union{Nothing, ChartBundle}}
    chart_templates::Union{Nothing, ChartTemplateDict}
    valuation::Union{Nothing, Vector{Float64}}
    @static if WASM_BUILD
        routes::Int32
    end
end

# Route evidence belongs to the individual Wasm workspace. In native Julia
# the marks expand to nothing and the struct has no trace field.
@static if WASM_BUILD
    const _ENDGAME_ROUTES = (
        :boundary, :finish, :power_series, :cauchy,
        :series_to_cauchy, :confirm, :resume, :singular_residual, :high_winding,
        :cauchy_retry, :confirm_retry, :tight_retry, :detour,
    )
end
macro endgame_route(E, name)
    WASM_BUILD || return nothing
    i = findfirst(==(name), _ENDGAME_ROUTES)
    i === nothing && error("Unknown endpoint route ", name)
    bit = Int32(1) << (i - 1)
    return :($(esc(E)).routes |= $bit)
end

# Static dispatch on `Sym` keeps non-symbolic compiled targets (e.g. `systems.wasm`)
# free of symbolic/Arena/lock paths while preserving full features for `Sym == true`.
_is_symbolic_endgame(::Endgame{H, T, Sym}) where {H, T, Sym} = Sym
_polynomial_target(::Endgame{H, T, false}) where {H, T} = true
_polynomial_target(E::Endgame) = E.poly_sys !== nothing
_has_charts(::Endgame{H, T, false}) where {H, T} = false
_has_charts(E::Endgame) = E.chart_sys !== nothing
_has_certsys(::Endgame{H, T, false}) where {H, T} = false
_has_certsys(E::Endgame) = E.certsys !== nothing
_can_extend(E::Endgame) = MAX_LEVEL[E.options.max_precision] ≥ 1

# a copy of the options `o` with the fields in `kw` replaced
with_options(o::EndgameOptions; kw...) =
    EndgameOptions(; (f => getfield(o, f) for f in fieldnames(EndgameOptions))..., kw...)

@native_nospecializeinfer function Endgame(
        @nospecialize(H::AbstractHomotopy), @nospecialize(starts);
        @nospecialize(options::TrackerOptions = TrackerOptions()),
        endgame::EndgameOptions = EndgameOptions(), certify_level::Symbol = :none,
        scale::Union{Nothing, Vector{Float64}} = nothing,
        chart_templates::Union{Nothing, ChartTemplateDict} = nothing,
        symbolic::Val{Sym} = Val(true)
    ) where {Sym}
    H_use = (!Sym || options.factorization isa _DenseLUOnly) ? H : solver_homotopy(H)
    _make_endgame_impl(
        H_use, starts, options, endgame, certify_level, scale,
        chart_templates, symbolic
    )
end

@native_nospecializeinfer @noinline function _make_endgame_impl(
        H::AbstractHomotopy,
        @nospecialize(starts), @nospecialize(options::TrackerOptions),
        endgame::EndgameOptions, certify_level::Symbol,
        @nospecialize(scale::Union{Nothing, Vector{Float64}}),
        @nospecialize(chart_templates::Union{Nothing, ChartTemplateDict}),
        ::Val{Sym}
    ) where {Sym}
    endgame.rational_recovery_budget ≥ 0 ||
        throw(ArgumentError("rational_recovery_budget must be nonnegative"))
    endgame.method in (:auto, :power_series, :cauchy) ||
        throw(ArgumentError("endgame method must be :auto, :power_series or :cauchy"))
    endgame.confirm in (:finite, :all, :none) ||
        throw(ArgumentError("confirm must be :finite, :all or :none"))
    endgame.chart_mode in (:rescue_only, :fast_infinity, :full) ||
        throw(ArgumentError("chart_mode must be :rescue_only, :fast_infinity or :full"))
    endgame.max_precision in keys(MAX_LEVEL) || throw(
        ArgumentError(
            "endgame max_precision must be :float64, :double_double or :quad_double"
        )
    )
    # A direct finish can pause and resume on the confirmation tracker.
    # Use the same guarded predictor on both sides of that pause. Newton's
    # relative stopping rule applies only to interior points.
    max_precision = MAX_LEVEL[endgame.max_precision] < MAX_LEVEL[options.max_precision] ?
        endgame.max_precision : options.max_precision
    options = with_options(options; endgame.polish_cond)
    strict = _safety_only(options.regular)
    finish = endgame.boundary_forcing ? options.regular : strict
    # Radial samples and Cauchy chords always use the conservative rules.
    sampling = with_options(options; regular = strict, β_τ = min(options.β_τ, 0.4))
    # track_endgame uses this tracker up to the boundary. Only the samplers
    # below use the endgame precision limit.
    T = Tracker(H; options = with_options(sampling; mode = :main))
    if scale === nothing
        set_scale!(T, starts)
    else
        copyto!(T.s, scale)
    end
    # Set all four limits together. Otherwise with_options can raise the
    # cost limit when it sees a larger step allowance on one of the samplers.
    sampler = (;
        mode = :endgame_sampler, max_precision, endgame.max_dd_steps,
        endgame.max_qd_steps, endgame.max_cost_units,
    )
    Tf = Tracker(H; options = with_options(options; sampler..., regular = finish, max_steps = endgame.finish_budget))
    Ts = Tracker(
        H; options = with_options(
            sampling; sampler...,
            initial_step = 1.0, max_steps = endgame.segment_budget
        )
    )
    Tc = Tracker(H; options = with_options(options; sampler..., regular = finish, max_steps = endgame.confirm_budget))
    copyto!(Tf.s, T.s)
    copyto!(Ts.s, T.s)
    copyto!(Tc.s, T.s)
    n = length(T.s)
    # fixed generic patch, divided by the start-set scale (scale invariant)
    σ = [T.s[k] > 0 ? T.s[k] : 1.0 for k in 1:n]
    a = [cis(2π * k / (n + 1) + 0.7) * (1 + k / (2n)) / n / σ[k] for k in 1:n]
    F_t, q_t = target_system_and_params(H)
    csys = Sym ? certifiable(F_t) : nothing
    cc = Sym && certify_level !== :none && csys !== nothing ? certify_cache(csys) : nothing
    real_sys = Sym && cc !== nothing && is_real_cert_system(csys, q_t)
    sc = batch_scaling(H)
    coord_scale = sc === nothing ? nothing : Float64[Float64(dj) for dj in sc[2]]
    base_csys = Sym ? (sc === nothing ? csys : certifiable(batch_eval_target(H))) : nothing
    geom = Sym && base_csys isa ModelKit.InterpretedSystem ? system_geometry(base_csys.system) : nothing
    poly_sys = (Sym && geom !== nothing && geom.is_polynomial) ? base_csys.system : nothing
    chart_sys = Sym ? chart_source_system(H) : nothing
    phase = [cis(2π * i / 7) for i in 1:n]
    denom_state = (Sym && geom !== nothing && !geom.is_polynomial && geom.n_denoms > 0) ?
        (@cold DenomEvalState(geom, σ, q_t, coord_scale, phase)::DenomEvalState) : nothing
    m_eq = length(T.u)
    ybuf = zeros(ComplexF64, n)
    ubuf = zeros(ComplexF64, m_eq)
    Jbuf = zeros(ComplexF64, m_eq, n)
    row_ref = compute_row_ref!(zeros(Float64, m_eq), F_t, q_t, σ, T.u, Jbuf, ybuf)
    charts = Dict{ChartKey, Union{Nothing, ChartBundle}}()
    trace = WASM_BUILD ? (Int32(0),) : ()
    cond_lu = m_eq == n ? (Sym ? homotopy_lu(H, m_eq, n) : SolverLU(SplitLU(n))) :
        SolverLU(SplitQR(m_eq, n; equilibrate = false))
    Endgame{typeof(H), typeof(T), Sym}(
        H, endgame, T, Tf, Tc, Ts, a, σ, 0, 0, false,
        csys, cc, real_sys, certify_level,
        nothing, NaN, NaN, ybuf, zeros(ComplexF64, n), ubuf, zeros(Float64, n), phase,
        Jbuf, cond_lu,
        zeros(ComplexF64, n),
        zeros(ComplexF64, n), zeros(ComplexF64, m_eq), TrackState(T.x̂, 0.0), poly_sys,
        chart_sys, coord_scale, geom, denom_state, row_ref, charts, chart_templates, nothing, trace...
    )
end

@native_nospecializeinfer @noinline function _refresh_endgame_charts!(Ew::Endgame, H, q_t)
    q_is_real = isnothing(q_t) || all(isreal, q_t)
    to_drop = ChartKey[]
    d_sc = Ew.coord_scale
    σ_x_pow2 = Float64[
        let s = d_sc === nothing ? Ew.σ[j] : d_sc[j] * Ew.σ[j]
            s > 0 && isfinite(s) ? exp2(round(Int, log2(Float64(s)))) : 1.0
        end for j in eachindex(Ew.σ)
    ]
    prune_stale_σ = length(Ew.charts) > 32
    H_raw = unwrap_homotopy(H)
    for (key, bundle) in Ew.charts
        bundle === nothing && continue
        Hb_raw = unwrap_homotopy(bundle.H)
        if Hb_raw isa ParameterHomotopy && H_raw isa ParameterHomotopy &&
                Hb_raw.path === H_raw.path && (!prune_stale_σ || bundle.spec.σ == σ_x_pow2)
            rs_new = (Ew.chart_sys === Ew.poly_sys && Ew.cert_cache !== nothing) ?
                Ew.real_system :
                (
                    bundle.template !== nothing ?
                    (bundle.template.real_sys && q_is_real) :
                    is_real_system(bundle.F, q_t)
                )
            if bundle.cert_cache !== nothing && rs_new
                P = _ensure_chart_cert_sys!(bundle)
                rs_new = is_real_system(P, q_t)
            end
            q_changed = Hb_raw.q != H_raw.q
            bundle.real_system = rs_new
            retarget_homotopy!(Hb_raw, H_raw.p, H_raw.q)
            Hb_raw.bend[] = H_raw.bend[]
            _refresh_tracker_log_ratios!(bundle.tracker)
            q_changed && empty!(bundle.boundary_cache)
        else
            push!(to_drop, key)
        end
    end
    for key in to_drop
        delete!(Ew.charts, key)
    end
    nothing
end

# Refresh a pooled `Endgame` worker in place for a new start-set scale and retargeted
# homotopy `Ew.homotopy` (keeping LU plans, CertifyCache, DenomEvalState, and chart caches).
@native_nospecializeinfer function _refresh_endgame_worker!(Ew::Endgame, scale::Vector{Float64}, @nospecialize(q_t))
    H = Ew.homotopy
    copyto!(Ew.tracker.s, scale)
    copyto!(Ew.finish.s, scale)
    copyto!(Ew.confirm.s, scale)
    copyto!(Ew.segment.s, scale)
    _refresh_tracker_log_ratios!(Ew.tracker)
    _refresh_tracker_log_ratios!(Ew.finish)
    _refresh_tracker_log_ratios!(Ew.confirm)
    _refresh_tracker_log_ratios!(Ew.segment)
    n = length(scale)
    @inbounds for k in 1:n
        sk = scale[k] > 0.0 ? scale[k] : 1.0
        Ew.σ[k] = sk
        Ew.a[k] = cis(2π * k / (n + 1) + 0.7) * (1 + k / (2n)) / n / sk
    end
    Ew.steps = 0
    Ew.cost_units = 0
    Ew.suspect = false
    _clear_last_cert!(Ew)
    Ew.real_system = _has_certsys(Ew) && Ew.cert_cache !== nothing &&
        is_real_cert_system(Ew.certsys, q_t)
    if _is_symbolic_endgame(Ew) && Ew.denom_state !== nothing
        @cold update_denom_sigma_ref!(Ew.denom_state, Ew.σ, q_t, Ew.coord_scale, Ew.phase)
    end
    F_t, _ = target_system_and_params(H)
    compute_row_ref!(Ew.row_ref, F_t, q_t, Ew.σ, Ew.tracker.u, Ew.Jbuf, Ew.ybuf)
    if _has_charts(Ew) && !isempty(Ew.charts)
        @cold _refresh_endgame_charts!(Ew, H, q_t)
    end
    Ew
end

function get_chart!(E::Endgame, spec::ChartSpec)
    _has_charts(E) || return nothing
    key = chart_key(spec)
    haskey(E.charts, key) && return E.charts[key]
    bundle = make_chart_bundle(
        E.chart_sys, E.homotopy, spec,
        with_options(
            E.confirm.options; regular = E.segment.options.regular,
            max_dd_steps = 500, max_qd_steps = 100
        );
        max_steps = E.options.chart_confirm_budget,
        templates = E.chart_templates,
        real_sys = (E.chart_sys === E.poly_sys && E.cert_cache !== nothing) ?
            E.real_system : nothing
    )
    E.charts[key] = bundle
    return bundle
end

@inline _seg_cost_units(r::TrackerResult, ::Int) = r.cost_units

# Pass each point to the next segment with a concrete element type. Joining
# all three vector types first can leave the static compiler with just Vector.
@inline _with_path_point(f::F, r::TrackerResult) where {F} = _with_path_point(f, r.x, r.x_ext)
@inline function _with_path_point(f::F, base, x) where {F}
    x isa Vector{ComplexQD} && return @cold f(x)
    x isa Vector{ComplexDF64} && return f(x)
    return f(base)
end

function seg!(E::Endgame, T, @nospecialize(x), ca::Number, cb::Number, x_ext)
    return _with_path_point(x, x_ext) do start
        seg!(E, T, start, ca, cb)
    end
end

function seg!(E::Endgame, T, @nospecialize(x), ca::Number, cb::Number)
    r = _track_segment(T, x; from = ca, to = cb)
    E.steps += _path_steps(r)
    E.cost_units += _seg_cost_units(r, T.rung[])
    return r
end

# Use the best available residual for Float64 Newton steps. The fixed
# tracker can still compute Taylor derivatives and accumulate them in DD.
local_derivative!(E::Endgame, x, c) =
    refine_with_derivative!(E.tracker, x, c; rung = max(_ENDGAME_RESIDUAL, E.tracker.rung[]))
local_derivative_dd!(E::Endgame, x, c; rung::Int = _ENDGAME_RESIDUAL, use_buffer::Bool = false) =
    refine_with_derivative_dd!(E.segment, x, c; rung, use_buffer)


# relative accuracy of Δx against y in the units of σ (zero allocations)
function sigma_accuracy(Δx::AbstractVector, y::AbstractVector, σ::AbstractVector)
    num = 0.0
    den = 1.0
    @inbounds for i in eachindex(y)
        s = σ[i]
        a = abs(Δx[i]) / s
        a > num && (num = a)
        b = abs(y[i]) / s
        b > den && (den = b)
    end
    return num / den
end

# (regular?, refined x, accuracy, cond) at c = 0. Regular: Newton converges to 1e-13
# (relative to the largest coordinate), the Jacobian is not numerically singular, and
# Newton from a perturbed point contracts quadratically (near a regular zero the
# contraction is Θ ≈ ω‖Δ‖ → 0 with the perturbation; near a singular one it stays at
# ≈ 1 - 1/μ). When `E.cert_level !== :none` and a certificate cache is available, a
# weighted Krawczyk certificate proves regularity directly (nonsingular C and J(X), unique
# simple root) and is saved in `E.last_cert` for reuse by `solve`.
@native_nospecializeinfer function _verify_cert_denoms!(
        E::Endgame, cert::SolutionCertificate, cc, @nospecialize(y), @nospecialize(q_t), rs::Bool,
        max_cert_precision::Int
    )
    ds = E.denom_state
    ds === nothing && return cert
    denom_enclosure_nonzero(ds, cert.enclosure, q_t, E.coord_scale) && return cert
    WASM_BUILD && return nothing
    # 53-bit enclosure overlapped a denominator hypersurface: tighten via Arb before rejecting
    cert2 = certify_endpoint!(
        cc, y, q_t, 0; level = :full,
        max_precision = max(max_cert_precision, 256), real_system = rs
    )
    if is_certified(cert2) && denom_enclosure_nonzero(ds, cert2.enclosure, q_t, E.coord_scale)
        return cert2
    end
    nothing
end

@inline function _endgame_cert_cache_and_real(E::Endgame, q_t)
    _has_certsys(E) || return (nothing, false)
    cc = E.cert_cache !== nothing ? E.cert_cache : certify_cache(E.certsys)
    rs = E.cert_cache !== nothing ? E.real_system : is_real_cert_system(E.certsys, q_t)
    return (cc, rs)
end

@inline function _clear_last_cert!(E::Endgame)
    E.last_cert = nothing
    E.last_residual = NaN
    E.last_cond = NaN
    return nothing
end

@inline function _reusable_tracker_lu(
        E::Endgame, T_src, override_lu::Union{Nothing, SolverLU} = nothing
    )::Union{Nothing, SolverLU}
    T_src === nothing && return nothing
    E.coord_scale === nothing || return nothing
    lu = override_lu === nothing ? T_src.LU : override_lu
    lu isa SolverLU || return nothing
    (T_src.rung[] == F64 || T_src.rung[] == F64_DD_RESIDUAL) || return nothing
    LinearAlgebra.issuccess(lu) || return nothing
    F_t, _ = target_system_and_params(E.homotopy)
    F_t === E.certsys || return nothing
    return lu
end

# Run Krawczyk certification + rational denominator check at `y`, storing `E.last_cert` on
# success. Returns `:certified`, `:denom_fail`, or `:unproven`.
@native_nospecializeinfer function _try_certify_regular!(
        E::Endgame, @nospecialize(y), @nospecialize(q_t);
        level::Symbol, max_precision::Int, pre_refined::Bool = false, use_cache_only::Bool = false,
        @nospecialize(reuse_lu::Union{Nothing, SolverLU} = nothing)
    )
    _has_certsys(E) || return :unproven
    cc, rs = use_cache_only ? (E.cert_cache, E.real_system) : _endgame_cert_cache_and_real(E, q_t)
    cc === nothing && return :unproven
    cert = certify_endpoint!(cc, y, q_t, 0; level, max_precision, real_system = rs, pre_refined, reuse_lu)
    is_certified(cert) || return :unproven
    cert_ok = E.denom_state === nothing ? cert :
        (@cold _verify_cert_denoms!(E, cert, cc, y, q_t, rs, max_precision)::Union{Nothing, SolutionCertificate})
    if cert_ok !== nothing
        E.last_cert = cert_ok
        if cert_ok === cert && E.coord_scale === nothing
            E.last_residual = cc.last_residual
            E.last_cond = cc.last_cond
        else
            E.last_residual = NaN
            E.last_cond = NaN
        end
        return :certified
    end
    :denom_fail
end

# Scalar and SIMD verification use the same perturbation and contraction test.
@inline _perturbation_limit(E) = (!_has_certsys(E) || WASM_BUILD) ? E.options.sing_cond :
    min(E.options.sing_cond, 1.0e12)
@inline _rescale_threshold(E) = min(0.01 * E.options.sing_cond, 1.0e8)

function _perturbation_scale!(sc, y, s)
    return @inbounds for i in eachindex(y)
        sc[i] = max(abs(y[i]), PERTURBATION_FLOOR * s[i], floatmin())
    end
end

function _perturb!(y2, y, sc, phase, δ)
    return @inbounds for i in eachindex(y)
        y2[i] = y[i] + δ * sc[i] * phase[i]
    end
end

function _first_correction!(y2, Δx, sc)
    n1 = 0.0
    @inbounds for i in eachindex(y2)
        n1 = max(n1, abs(Δx[i]) / sc[i])
        y2[i] -= Δx[i]
    end
    return n1
end

# The second update is only needed to measure the contraction and the total drift.
function _perturbation_test(y2, Δx, sc, y, n1, δ, acc, Θprev = NaN)
    n2 = drift = 0.0
    @inbounds for i in eachindex(y)
        n2 = max(n2, abs(Δx[i]) / sc[i])
        drift = max(drift, abs((y2[i] - Δx[i]) - y[i]) / sc[i])
    end
    Θ = n2 / n1
    quadratic = Θ < QUADRATIC || (Θ < QUADRATIC_FALL && Θ < QUADRATIC_FALL * Θprev)
    quadratic || return (:inconclusive, Θ)
    return (drift ≤ max(0.1 * δ, 10.0 * acc) ? :regular : :drift, Θ)
end

# Evaluate J at `y` (or `x_ext`) and reference `J_ref` at `y + 0.1 * sc * phase`, then
# column- and row-equilibrate `J` against `max(|J[i,:]| .* sc, |J_ref[i,:]| .* sc)` so
# vanishing singular rows are not artificially inflated.
function _equilibrate_jac_with_ref!(
        J::Matrix{ComplexF64}, J_ref::Matrix{ComplexF64},
        u::Vector{ComplexF64}, u_ref::Vector{ComplexF64}, F_t, y::Vector{ComplexF64}, q_t,
        sc::Vector{Float64}, y2::Vector{ComplexF64}, phase::Vector{ComplexF64};
        x_ext::ExtPoint = nothing
    )
    _with_path_point(y, x_ext) do point
        ModelKit.evaluate_and_jacobian!(u, J, F_t, point, q_t)
    end
    all(isfinite, J) || return (false, false, 0.0)
    _perturb!(y2, y, sc, phase, 0.1)
    ModelKit.evaluate_and_jacobian!(u_ref, J_ref, F_t, y2, q_t)
    ref_ok = all(isfinite, J_ref)
    @inbounds for j in axes(J, 2)
        sj = sc[j]
        for i in axes(J, 1)
            J[i, j] *= sj
        end
    end
    row_min = 1.0
    @inbounds for i in axes(J, 1)
        m = 0.0
        for j in axes(J, 2)
            a = abs(J[i, j])
            a > m && (m = a)
        end
        m_ref = m
        if ref_ok
            for j in axes(J_ref, 2)
                a = abs(J_ref[i, j]) * sc[j]
                a > m_ref && (m_ref = a)
            end
        end
        scale_i = isfinite(m_ref) ? m_ref : m
        if scale_i > 0.0 && isfinite(scale_i)
            r_ratio = m / scale_i
            r_ratio < row_min && (row_min = r_ratio)
            for j in axes(J, 2)
                J[i, j] /= scale_i
            end
        else
            row_min = 0.0
        end
    end
    return (all(isfinite, J), ref_ok, row_min)
end

@inline function _check_pre_refined(T_src, r::TrackerResult, σ::Vector{Float64})
    if T_src !== nothing && isfinite(r.accuracy) && r.accuracy < REGULAR_ACCURACY &&
            all(isfinite, r.x)
        a = sigma_accuracy(T_src.Δx, r.x, σ)
        a < REGULAR_ACCURACY && return (true, a)
    end
    return (false, Inf)
end

@native_nospecializeinfer @noinline function _check_regular_xext!(
        E::Endgame,
        @nospecialize(x_ext), y::Vector{ComplexF64}, @nospecialize(q_t), acc::Float64,
        pre_refined::Bool, max_cert_precision::Int
    )
    max_prec = max(max_cert_precision, x_ext isa Vector{ComplexQD} ? 512 : 256)
    st_c = _try_certify_regular!(E, x_ext, q_t; level = :mild, max_precision = max_prec)
    if st_c === :unproven
        if !pre_refined && !(x_ext isa Vector{ComplexQD}) &&
                _can_extend(E) && _dd_linear_singular_check!(E, x_ext)
            return (:reject, copy(y), acc, Inf)
        end
        st_c = _try_certify_regular!(E, x_ext, q_t; level = :full, max_precision = max_prec)
    end
    st_c === :certified && return (:certified, copy(E.last_cert.solution), acc, NaN)
    st_c === :denom_fail && return (:reject, copy(y), acc, Inf)
    (:continue, y, acc, Inf)
end

@native_nospecializeinfer @noinline function _check_regular_quad_cert!(
        E::Endgame,
        y::Vector{ComplexF64}, @nospecialize(q_t), max_cert_precision::Int
    )::Bool
    denom_zero = !_polynomial_target(E) && E.last_cert === nothing &&
        is_rational_denom_collapse(E, y; thresh = 1.0e-6)
    if (denom_zero || (E.cert_level !== :none && E.last_cert === nothing)) &&
            _has_certsys(E)
        _try_certify_regular!(
            E, y, q_t; level = :full,
            max_precision = min(max_cert_precision, 256)
        )
    end
    !(denom_zero && E.last_cert === nothing)
end

@native_nospecializeinfer @noinline function _check_regular_fallback!(
        E::Endgame,
        y::Vector{ComplexF64}, @nospecialize(q_t), sc::Vector{Float64},
        J::Matrix{ComplexF64}, J_ref::Matrix{ComplexF64}, ref_ok::Bool,
        acc::Float64, κ::Float64, pert_cond_limit::Float64, max_cert_precision::Int,
        allow_arb::Bool, saw_posdim_drift::Bool, flat_linear::Bool
    )
    skip_arb = !_has_certsys(E) || !allow_arb || saw_posdim_drift || flat_linear ||
        (κ > 1.0e14 && _is_positive_dim_tangent(E, y, sc, J, J_ref, ref_ok)) ||
        (
        κ ≥ pert_cond_limit && _can_extend(E) &&
            _dd_linear_singular_check!(E, y)
    )
    if !skip_arb && _has_certsys(E)
        st_c = _try_certify_regular!(E, y, q_t; level = :full, max_precision = max_cert_precision)
        st_c === :certified && return (true, copy(y), acc, κ)
        st_c === :denom_fail && return (false, copy(y), acc, Inf)
    end
    (false, copy(y), acc, κ)
end

@native_nospecializeinfer @noinline function _check_regular_numerical!(
        E::Endgame, y::Vector{ComplexF64}, @nospecialize(F_t),
        @nospecialize(q_t), acc::Float64, extended_check::Bool, pre_refined::Bool,
        check_rung::Int, max_cert_precision::Int, @nospecialize(x_ext::ExtPoint),
        allow_arb::Bool
    )::Tuple{Bool, Vector{ComplexF64}, Float64, Float64}
    H, T = E.homotopy, E.tracker
    sc = E.scbuf
    _perturbation_scale!(sc, y, T.s)
    J, J_ref, y2, phase = E.Jbuf, T.U, E.y2buf, E.phase
    eq_ok, ref_ok, row_min = _equilibrate_jac_with_ref!(
        J, J_ref, T.u, E.ubuf, F_t, y, q_t,
        sc, y2, phase; x_ext = (extended_check && pre_refined) ? x_ext : nothing
    )
    eq_ok || return (false, copy(y), acc, Inf)
    # O(n²) 1-norm condition estimate on equilibrated J; fall back to exact SVD only near
    # or above sing_cond (or if LU failed).
    factorize!(E.cond_lu, J)
    κ = condest_1norm!(E.cond_lu, J, E.c_v, E.c_ξ, E.c_x)
    if !isfinite(κ) || κ > 0.01 * E.options.sing_cond
        κ = LA.cond2(J)
    end
    # If a coordinate sits near 0 relative to T.s[i], re-check with natural scale
    # `sc_nat[i] = max(|y[i]|, T.s[i])` and adopt it whenever it strictly improves conditioning.
    if (!isfinite(κ) || κ > _rescale_threshold(E)) &&
            any(i -> abs(y[i]) < 1.0e-3 * T.s[i], eachindex(y))
        sc_nat = Float64[max(abs(y[i]), T.s[i], floatmin()) for i in eachindex(y)]
        y2_nat = similar(y2)
        u_nat = similar(T.u)
        J_nat = similar(J)
        J_ref_nat = similar(J_ref)
        eq_ok_nat, ref_ok_nat, row_min_nat = _equilibrate_jac_with_ref!(
            J_nat, J_ref_nat, u_nat, u_nat, F_t, y, q_t, sc_nat, y2_nat, phase
        )
        if eq_ok_nat
            κ_nat = LA.cond2(J_nat)
            if isfinite(κ_nat) && (!isfinite(κ) || κ_nat < κ)
                copyto!(sc, sc_nat)
                copyto!(J, J_nat)
                copyto!(J_ref, J_ref_nat)
                ref_ok = ref_ok_nat
                row_min = row_min_nat
                κ = κ_nat
            end
        end
    end
    isfinite(κ) || return (false, copy(y), acc, κ)
    Θprev = NaN
    saw_posdim_drift = false
    flat_linear = false
    # above sing_cond (or above 1e12 when a certifier is available, where Float64
    # perturbation contractions at δ = 1e-12 are swamped by κ·eps) only a certificate decides
    pert_cond_limit = _perturbation_limit(E)
    if κ < pert_cond_limit
        set_segment!(T.seg, H, 1, 0)
        T.rung[] = check_rung
        for δ in PERTURBATIONS
            _perturb!(y2, y, sc, phase, δ)
            target_newton_update!(T, y2, E.reg_state; init_segment = false) || continue
            n1 = _first_correction!(y2, T.Δx, sc)
            target_newton_update!(T, y2, E.reg_state; init_segment = false) || continue
            verdict, Θ = _perturbation_test(y2, T.Δx, sc, y, n1, δ, acc, Θprev)
            if verdict === :regular
                if (!_polynomial_target(E) || (_has_certsys(E) && E.cert_level !== :none)) && E.last_cert === nothing
                    ok_qc = @cold _check_regular_quad_cert!(E, y, q_t, max_cert_precision)::Bool
                    ok_qc || return (false, copy(y), acc, Inf)
                end
                return (true, copy(y), acc, κ)
            elseif verdict === :drift
                saw_posdim_drift = true
                break
            elseif κ < 1.0e8 && row_min > 1.0e-4 && isfinite(Θprev) &&
                    0.25 ≤ Θ ≤ 1.1 && Θ ≥ 0.7 * Θprev
                flat_linear = true
            end
            Θprev = Θ
        end
    end
    return @cold _check_regular_fallback!(
        E, y, q_t, sc, J, J_ref, ref_ok, acc, κ,
        pert_cond_limit, max_cert_precision, allow_arb, saw_posdim_drift,
        flat_linear
    )::Tuple{Bool, Vector{ComplexF64}, Float64, Float64}
end

@native_nospecializeinfer @noinline function _check_regular_impl(
        E::Endgame,
        @nospecialize(x::AbstractVector), pre_refined::Bool, pre_acc::Float64,
        max_cert_precision::Int, @nospecialize(x_ext::ExtPoint), allow_arb::Bool,
        @nospecialize(reuse_lu::Union{Nothing, SolverLU} = nothing)
    )
    H, T = E.homotopy, E.tracker
    F_t, q_t = target_system_and_params(H)
    _clear_last_cert!(E)
    y = E.ybuf
    copyto!(y, x)
    all(isfinite, y) || return (false, x, Inf, Inf)
    acc = pre_acc
    # Without Arb certification, keep the path precision for the target Jacobian
    # and Newton solves: rounding before evaluation can erase 3(y-x)^2 at large x.
    extended_check = WASM_BUILD && length(T.u) == length(y)
    check_rung = extended_check && x_ext isa Vector{ComplexQD} ? QUAD_DOUBLE :
        extended_check && x_ext isa Vector{ComplexDF64} ? DOUBLE_DOUBLE : _ENDGAME_RESIDUAL
    if x_ext !== nothing && _has_certsys(E)
        st_x, y_x, acc_x, κ_x = @cold _check_regular_xext!(
            E, x_ext, y, q_t, acc, pre_refined,
            max_cert_precision
        )::Tuple{Symbol, Vector{ComplexF64}, Float64, Float64}
        st_x === :certified && return (true, y_x, acc_x, κ_x)
        st_x === :reject && return (false, y_x, acc_x, κ_x)
    end
    if !pre_refined
        # A badly conditioned regular zero can miss the tolerance with a
        # Float64 residual. Use a double-double residual when available.
        prev_rung = T.rung[]
        set_segment!(T.seg, H, 1, 0)
        T.rung[] = check_rung
        try
            prev = acc = Inf
            for k in 1:REGULAR_NEWTON
                target_newton_update!(T, y, E.reg_state; init_segment = false) ||
                    return (false, x, Inf, Inf)
                @inbounds for i in eachindex(y)
                    y[i] -= T.Δx[i]
                end
                acc = sigma_accuracy(T.Δx, y, E.σ)
                acc < REGULAR_ACCURACY && break
                k > 2 && acc > REGULAR_STAGNATION * prev && return (false, x, acc, Inf)
                prev = acc
            end
            (acc < REGULAR_ACCURACY && all(isfinite, y)) || return (false, x, acc, Inf)
            if length(T.u) > length(y)
                sc_ov = E.scbuf
                @inbounds for i in eachindex(y)
                    sc_ov[i] = max(abs(y[i]), E.σ[i], floatmin())
                end
                LA.overdet_consistent_step(T.U, T.u, T.LU, sc_ov, acc, REGULAR_ACCURACY; endpoint = true) ||
                    return (false, x, acc, Inf)
            end
        finally
            T.rung[] = prev_rung
        end
    end
    if _has_certsys(E) && E.cert_level !== :none && E.cert_cache !== nothing
        st_c = _try_certify_regular!(
            E, y, q_t; level = :mild,
            max_precision = max_cert_precision, pre_refined, use_cache_only = true,
            reuse_lu = pre_refined ? reuse_lu : nothing
        )
        st_c === :certified && return (true, copy(y), acc, NaN)
        st_c === :denom_fail && return (false, copy(y), acc, Inf)
    end
    return @cold _check_regular_numerical!(
        E, y, F_t, q_t, acc, extended_check,
        pre_refined, check_rung, max_cert_precision, x_ext,
        allow_arb
    )::Tuple{Bool, Vector{ComplexF64}, Float64, Float64}
end

@native_nospecializeinfer function check_regular(
        E::Endgame, @nospecialize(x::AbstractVector);
        pre_refined::Bool = false, pre_acc::Float64 = Inf,
        max_cert_precision::Int = CERTIFY_MAX_PRECISION,
        @nospecialize(x_ext::ExtPoint = nothing), allow_arb::Bool = true,
        @nospecialize(reuse_lu::Union{Nothing, SolverLU} = nothing)
    )
    _check_regular_impl(E, x, pre_refined, pre_acc, max_cert_precision, x_ext, allow_arb, reuse_lu)
end

# plain tracking from x at remaining time c to the end: the regular verdict if the
# endpoint passes the regularity test, else nothing
finish_attempt(E::Endgame, x, c) = regular_finish(E, seg!(E, E.finish, x, c, 0.0), E.finish)

function regular_finish(E, r, T_src = nothing)
    is_success(r) || return nothing
    pre_refined, pre_acc = _check_pre_refined(T_src, r, E.σ)
    reuse_lu = pre_refined ? _reusable_tracker_lu(E, T_src) : nothing
    return regular_finish(E, r, pre_refined, pre_acc, reuse_lu)
end

@native_nospecializeinfer function regular_finish(
        E, r, pre_refined::Bool, pre_acc::Float64,
        @nospecialize(reuse_lu::Union{Nothing, SolverLU} = nothing)
    )
    ok, y, acc, κ = check_regular(E, r.x; pre_refined, pre_acc, x_ext = r.x_ext, reuse_lu)
    return ok ? EndgameResult(:regular, y, 1, acc, κ, 0.0, E.steps, :none, r.x_ext) : nothing
end

# |ẑ₀| below this, for a projective estimate Ẑ with agreement acc, is at infinity: |xᵢ/σᵢ|
# beyond infinity_threshold, or z₀ not distinguishable from 0 at the estimate's accuracy
infinity_bound(E::Endgame, Ẑ, acc) =
    max(1 / E.options.infinity_threshold, 10acc) * Float64(maximum(abs, Ẑ))
# the residual test of a finite estimate x with agreement acc fails: no zero
not_a_zero(E::Endgame, x, acc) = residual_ratio(E, x) > 10acc + RESIDUAL_FLOOR
# an estimate that looks regular, for a finish attempt by plain tracking
looks_regular(Ẑ, m, d) =
    m == 1 && d < FINISH_AGREEMENT && Float64(abs(Ẑ[1])) > FINISH_FINITE * Float64(maximum(abs, Ẑ))

# a copy of R with the fields in `kw` replaced
with_fields(
    R::EndgameResult; kind = R.kind, x = R.x, winding = R.winding,
    accuracy = R.accuracy, cond = R.cond, radius = R.radius, steps = R.steps,
    confirmation = R.confirmation, x_ext = R.x_ext
) =
    EndgameResult(kind, x, winding, accuracy, cond, radius, steps, confirmation, x_ext)

@noinline _is_rational_denom_collapse_thresh(E::Endgame, x::Vector{ComplexF64}, thresh::Float64)::Bool =
    is_rational_denom_collapse(E, x; thresh)

function classify(E::Endgame, Ẑ, m, acc, c, xlast)
    x = affine(E, Ẑ)
    ok, y, a2, κ = check_regular(E, x; allow_arb = (m == 1))
    if Float64(abs(Ẑ[1])) < infinity_bound(E, Ẑ, acc)
        # projectively at infinity, but a regular zero may just be large (|x| ~ 1e20 on
        # the RC circuit): confirmed by tracking if the affine point is a regular zero
        E.suspect |= ok
        conf_inf = if !_polynomial_target(E) && !ok && acc < 1.0e-10 &&
                Float64(abs(Ẑ[1])) < 1.0e-13 * Float64(maximum(abs, Ẑ)) &&
                any(j -> abs(xlast[j]) > 1.0e3 * E.σ[j], eachindex(E.σ))
            :projective_infinity
        else
            :none
        end
        return EndgameResult(:at_infinity, copy(xlast), m, acc, NaN, c, E.steps, conf_inf)
    end
    ok && m == 1 && sigma_reldist(y, x, E.σ) ≤ max(100.0 * acc, 1.0e-2) &&
        return EndgameResult(:regular, y, 1, a2, κ, c, E.steps)
    # a singular estimate from which Newton converges quadratically to a regular zero is
    # the mean of nearby regular zeros (a loop around a branch point), not a singular zero
    E.suspect |= ok
    # and it must be a zero: the residual ratio of a singular zero's estimate is at most
    # about its relative error (≤ 1.2 × `acc` on 14 stress systems, pow_*, dz*, cbms*,
    # Caprasse). Junk: (x - a)^10, one path at |x - a| = 0.29 (ratio 0.07); #414, samples
    # that predate the paths' motion at r ≈ 1e-31: pairs of paths to regular zeros at
    # 1e15 and 1e18 wind as a 2-cycle at |x| ≈ 1 (ratio 100–270 × acc)
    if not_a_zero(E, x, acc)
        if !_polynomial_target(E) && all(isfinite, x) &&
                (@cold _is_rational_denom_collapse_thresh(E, x, 1.0e-7)::Bool)
            return EndgameResult(:at_infinity, x, m, acc, NaN, c, E.steps, :rational_pole)
        end
        E.suspect = true
        return EndgameResult(:failed, x, m, acc, κ, c, E.steps)
    end
    return EndgameResult(:singular, x, m, acc, κ, c, E.steps)
end

# a projectively finite estimate Ẑ (agreement acc) that fails the residual test of `classify`
junk(E::Endgame, Ẑ, acc) =
    Float64(abs(Ẑ[1])) ≥ infinity_bound(E, Ẑ, acc) && not_a_zero(E, affine(E, Ẑ), acc)

# backward error of an estimate x: per equation, |Fᵢ(x)| against the terms that cancel in
# it to first order, Σⱼ |∂ⱼFᵢ(x)| max(|xⱼ|, sⱼ) (coordinates floored at the problem scale,
# so that x³ = 0 at x ≈ 1e-14 has ratio ≈ 1e-14 / 3, not 1 / 3); ≈ the relative error of
# x near a zero, O(1) away from one. When Float64 evaluation exceeds RESIDUAL_FLOOR,
# re-evaluate F(x) in double-double and floor vanishing Jacobian rows against a generic
# perturbation reference so vanishing-gradient singular rows (∇Fᵢ(x*) = 0) are not
# misclassified as non-zeros due to Float64 cancellation noise.
@native_nospecializeinfer function residual_ratio(E::Endgame, @nospecialize(x))
    H, T = E.homotopy, E.tracker
    F_t, q_t = target_system_and_params(H)
    u, J = T.u, E.Jbuf
    xv = if x isa Vector{ComplexF64}
        x
    else
        copyto!(E.ybuf, x)
        E.ybuf
    end
    n = length(xv)
    ModelKit.evaluate_and_jacobian!(u, J, F_t, xv, q_t)
    (all(isfinite, u) && all(isfinite, J)) || return Inf
    rmax = 0.0
    fu = 0.0
    fj = 0.0
    s = T.s
    @inbounds for i in eachindex(u)
        au = abs(u[i])
        au > fu && (fu = au)
        t = 0.0
        for j in 1:n
            a = abs(J[i, j]) * max(abs(xv[j]), s[j])
            a > fj && (fj = a)
            t += a
        end
        r = au / (t + floatmin())
        r > rmax && (rmax = r)
    end
    # On rational systems, a denominator pole D(x) → 0 has |F| ~ 1/D and |J| ~ 1/D²,
    # so |F|/(|J|‖x‖) ~ D → 0 mimics a zero; reject immediately on denominator collapse.
    if !_polynomial_target(E) && all(isfinite, xv) &&
            (@cold _is_rational_denom_collapse_thresh(E, xv, 1.0e-7)::Bool)
        return Inf
    end
    rmax ≤ RESIDUAL_FLOOR && return rmax
    all(isfinite, xv) || return rmax
    sc = E.scbuf
    y2 = E.y2buf
    phase = E.phase
    @inbounds for j in 1:n
        sj = max(abs(xv[j]), s[j], floatmin())
        sc[j] = sj
        y2[j] = xv[j] + 1.0e-2 * sj * phase[j]
    end
    J_ref = T.U
    ModelKit.evaluate_and_jacobian!(E.ubuf, J_ref, F_t, y2, q_t)
    all(isfinite, J_ref) || return rmax
    # Only re-evaluate in double-double when a row has a genuinely vanishing gradient
    # (∇Fᵢ(x) ≈ 0, i.e. t < 1e-6 * t_ref), where Float64 cancellation noise divided by
    # t ≈ 0 otherwise produces an O(1) spurious ratio on exact singular roots (e.g. torn KSS).
    m_eq = length(u)
    t_rows = Vector{Float64}(undef, m_eq)
    tref_rows = Vector{Float64}(undef, m_eq)
    has_vanishing = false
    @inbounds for i in 1:m_eq
        t = 0.0
        t_ref = 0.0
        for j in 1:n
            sj = sc[j]
            t += abs(J[i, j]) * sj
            t_ref += abs(J_ref[i, j]) * sj
        end
        t_rows[i] = t
        tref_rows[i] = t_ref
        if t_ref > 0.0 && isfinite(t_ref) && t < 1.0e-6 * t_ref
            has_vanishing = true
        end
    end
    has_vanishing || return rmax
    B = dd_res_buffer(T)
    if x isa Vector{ComplexDF64} || x isa Vector{ComplexQD}
        copyto!(B.x, x)
    else
        @inbounds for j in 1:n
            B.x[j] = ComplexDF64(xv[j])
        end
    end
    if q_t === nothing
        ModelKit.evaluate!(B.u, F_t, B.x)
    else
        p_dd = length(B.p) == length(q_t) ? B.p : Vector{ComplexDF64}(undef, length(q_t))
        @inbounds for j in eachindex(q_t)
            p_dd[j] = ComplexDF64(q_t[j])
        end
        ModelKit.evaluate!(B.u, F_t, B.x, p_dd)
    end
    rmax_dd = 0.0
    @inbounds for i in 1:m_eq
        t, t_ref = t_rows[i], tref_rows[i]
        r = if t_ref > 0.0 && isfinite(t_ref) && t < 1.0e-6 * t_ref
            Float64(abs(B.u[i])) / max(t, 1.0e-12 * t_ref, floatmin())
        else
            abs(u[i]) / (t + floatmin())
        end
        r > rmax_dd && (rmax_dd = r)
    end
    isfinite(rmax_dd) ? min(rmax, rmax_dd) : rmax
end
