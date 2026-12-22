# Core scalar path tracker (`Tracker{L, Tag}`) — compiled once against `_TrackerHomotopy`
# and `_TrackerSeg` (type-erased `OpaqueHomotopy` on native Julia, direct
# `ParameterHomotopy{InterpretedSystem}` on `WASM_BUILD`).

"""
    Tracker(H; options = TrackerOptions())

A tracker for the paths of the homotopy `H`. Use [`track`](@ref) to follow a path. See also
[`TrackerOptions`](@ref) and [`path_info`](@ref).
"""
mutable struct Tracker{L,Tag}
    const homotopy::_TrackerHomotopy
    const seg::_TrackerSeg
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
    scale_set::Bool
    spare_tx::ModelKit.TaylorVector{4,ComplexF64}
    tx::ModelKit.TaylorVector{4,ComplexF64}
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
    @noinline _alloc_qd_buffer(H::AbstractHomotopy, m::Int, n::Int)::_QDBuffer =
        Extended{ComplexQD}(H, m, n)
else
    @noinline _alloc_qd_buffer(H::AbstractHomotopy, m::Int, n::Int)::Any =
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
@noinline _refresh_qd_log_ratios!(Q::Extended, H::AbstractHomotopy) =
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

Tracker(H::AbstractHomotopy; options = TrackerOptions()) =
    Tracker(solver_homotopy(H), options isa NamedTuple ? _tracker_options(; options...) : options, false)
@static if !WASM_BUILD
    Tracker(H::AbstractHomotopy, options::TrackerOptions, boundary_forcing::Bool) =
        Tracker(solver_homotopy(H), options, boundary_forcing)
end
function Tracker(H::_TrackerHomotopy, options::TrackerOptions, boundary_forcing::Bool)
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
    options.max_newton ≥ 1 || throw(ArgumentError("max_newton must be positive"))
    0 < options.max_contraction < 1 || throw(ArgumentError("max_contraction must be in (0, 1)"))
    isfinite(options.newton_tol) && options.newton_tol > 0 ||
        throw(ArgumentError("newton_tol must be finite and positive"))
    isfinite(options.initial_step) && options.initial_step > 0 ||
        throw(ArgumentError("initial_step must be finite and positive"))
    options.mode in (:main, :endgame_sampler, :chart) ||
        throw(ArgumentError("mode must be :main, :endgame_sampler or :chart, got :$(options.mode)"))
    Tracker(H, make_segment(H), options, boundary_forcing, zeros(ComplexF64, m),
        zeros(ComplexF64, m, n), _tracker_factorization(H, m, n, options.factorization),
        zeros(ComplexF64, n), zeros(ComplexF64, n), zeros(ComplexF64, n),
        zeros(n), zeros(n), zeros(n), false, ModelKit.TaylorVector{4}(ComplexF64, n),
        ModelKit.TaylorVector{4}(ComplexF64, n),
        ModelKit.TaylorVector{1}(ComplexF64, n), ModelKit.TaylorVector{2}(ComplexF64, n),
        ModelKit.TaylorVector{3}(ComplexF64, n), Ref(Inf),
        EXTENDED_TRACKING ? _ResidualStorage(nothing) : nothing,
        EXTENDED_TRACKING ? _DDStorage(nothing) : nothing,
        EXTENDED_TRACKING ? _QDStorage(nothing) : nothing,
        EXTENDED_TRACKING ? Ref(initial_rung(options)) : _FixedFloat64(),
        TrackState(zeros(ComplexF64, n), 0.0), nothing)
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
    T.scale_set = !isempty(starts)
    T
end

function _set_tracker_scale!(T::Tracker, scale)
    copyto!(T.s, scale)
    T.scale_set = true
    T
end

@inline function _check_scale(T::Tracker)
    T.options.floor === :start_set && !T.scale_set &&
        throw(ArgumentError("floor = :start_set needs set_scale!(tracker, starts)"))
    nothing
end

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
