export parameter_homotopy
export ParameterHomotopy, LinearPath, ArcPath, GeometricPath

"""Straight parameter path from `p` to `q`."""
struct LinearPath{P<:AbstractVector,Q<:AbstractVector}
    p::P
    q::Q
end

"""Quadratic parameter path with the specified imaginary bend."""
struct ArcPath{P<:AbstractVector,Q<:AbstractVector}
    p::P
    q::Q
    bend::Float64
end
ArcPath(p, q; bend::Real = 0.0) = ArcPath(p, q, Float64(bend))
ArcPath(p::AbstractVector, q::AbstractVector, bend::Real) = ArcPath(p, q, Float64(bend))

"""Geometric interpolation for nonzero pairs, linear interpolation otherwise."""
struct GeometricPath{P<:AbstractVector,Q<:AbstractVector}
    p::P
    q::Q
end

_curve_name(::LinearPath) = :linear
_curve_name(::ArcPath) = :arc
_curve_name(::GeometricPath) = :geometric
_curve_bend(curve) = 0.0
_curve_bend(curve::ArcPath) = curve.bend

"""
    ParameterHomotopy(F, p, q; path = :linear, bend = 0.0)
    ParameterHomotopy(F, curve)

Use `LinearPath(p, q)`, `ArcPath(p, q, bend)` or `GeometricPath(p, q)`.

`H(x, t) = F(x; c(1 - t))` for `t ∈ [0, 1]`, with `F` an `InterpretedSystem`
and `c(1) = p`, `c(0) = q`.

- `path = :linear`: `c(r) = q + r (p - q)`, the straight line from `p` to `q`.
- `path = :arc` uses `pᵢ + (t + im*bend*wᵢ*t*(1-t))*(qᵢ-pᵢ)` with deterministic positive
  weights `w₁ = 1` and distinct `wᵢ ∈ [0.65, 1.35]` for `i ≥ 2`, so multi-parameter arcs
  bend out of the 1D complex line `span(p, q)`. Reverse the sign of `bend` when you
  exchange the endpoints.
- `path = :geometric`: `cᵢ(r) = qᵢ exp(r log(pᵢ/qᵢ))` for every parameter with `pᵢ` and
  `qᵢ` nonzero (straight line otherwise). Each parameter covers its range of magnitudes at
  a constant rate, so parameters that change by many orders of magnitude reach the size
  of their targets together instead of one at a time near `r ≈ |qᵢ| / |pᵢ - qᵢ|`.
"""
struct ParameterHomotopy{S} <: AbstractHomotopy
    F::S
    p::Vector{ComplexF64}
    q::Vector{ComplexF64}
    path::Symbol
    # Worker-local. Both trackers and the batch workspace see the current edge.
    bend::Base.RefValue{Float64}
    # Only the parameter index determines the weight. The bend can change on each edge.
    arc_weights::Union{Nothing,Vector{Float64}}
    # geometric path: Lᵢ = log(pᵢ/qᵢ) where geo[i] (pᵢ, qᵢ ≠ 0)
    L::Vector{ComplexF64}
    geo::BitVector
    version::Base.RefValue{Int}
end
@inline function _check_param_homotopy_count(F::ModelKit.InterpretedSystem, np::Int)
    ModelKit.nparameters(F) == np || throw(DimensionMismatch("invalid parameter count"))
    nothing
end
@inline _check_param_homotopy_count(::Any, ::Int) = nothing

function ParameterHomotopy(F, p::AbstractVector, q::AbstractVector;
        path::Symbol = :linear, bend::Real = 0.0, compile = nothing)
    isnothing(compile) || _legacy_compile(compile, :ParameterHomotopy)
    F isa ModelKit.System && return ParameterHomotopy(ModelKit.InterpretedSystem(F), p, q; path, bend)
    length(p) == length(q) || throw(DimensionMismatch("parameter vector lengths differ"))
    _check_param_homotopy_count(F, length(p))
    path in (:linear, :geometric, :arc) || throw(ArgumentError("invalid parameter path $path"))
    isfinite(Float64(bend)) && (path === :arc || iszero(bend)) ||
        throw(ArgumentError("bend must be finite and requires path = :arc"))
    p, q = Vector{ComplexF64}(p), Vector{ComplexF64}(q)
    geo = BitVector(path === :geometric && p[i] != 0 && q[i] != 0 for i in eachindex(q))
    L = [geo[i] ? log(p[i] / q[i]) : zero(ComplexF64) for i in eachindex(q)]
    weights = path === :arc ? [_arc_weight(i) for i in eachindex(q)] : nothing
    ParameterHomotopy(F, p, q, path, Ref(Float64(bend)), weights, L, geo, Ref(1))
end

ParameterHomotopy(F, curve::Union{LinearPath,ArcPath,GeometricPath}) =
    ParameterHomotopy(F, curve.p, curve.q; path = _curve_name(curve), bend = _curve_bend(curve))
_with_system(H::ParameterHomotopy, F) = ParameterHomotopy(F, H.p, H.q; path = H.path, bend = H.bend[])

# Retarget a `ParameterHomotopy` in place to new start/target parameters `(p, q)` with zero
# heap allocation (used by reusable `Solver` pools and cached chart homotopies).
function retarget_homotopy!(H::ParameterHomotopy, p::AbstractVector, q::AbstractVector)
    length(p) == length(H.p) || throw(DimensionMismatch(
        "expected $(length(H.p)) start parameters, got $(length(p))"))
    length(q) == length(H.q) || throw(DimensionMismatch(
        "expected $(length(H.q)) target parameters, got $(length(q))"))
    @inbounds for i in eachindex(H.p)
        H.p[i] = ComplexF64(p[i])
        H.q[i] = ComplexF64(q[i])
    end
    if H.path === :geometric
        @inbounds for i in eachindex(H.q)
            g = H.p[i] != 0 && H.q[i] != 0
            H.geo[i] = g
            H.L[i] = g ? log(H.p[i] / H.q[i]) : zero(ComplexF64)
        end
    end
    H.version[] += 1
    H
end

# the reverse homotopy, from q to p along the same curve
Base.size(H::ParameterHomotopy) = size(H.F)
can_reverse(::ParameterHomotopy) = true
supports_complex_detours(H::ParameterHomotopy) = H.path in (:linear, :geometric)
Base.reverse(H::ParameterHomotopy) = ParameterHomotopy(H.F, H.q, H.p; path = H.path, bend = -H.bend[])
make_segment(H::ParameterHomotopy) = SegmentState(H)
@inline _curved(H::ParameterHomotopy) = H.path === :arc && !iszero(H.bend[])
@inline _is_param_homotopy(::ParameterHomotopy) = true
_can_probe(H::ParameterHomotopy) =
    batch_eval_system(H.F) isa ModelKit.InterpretedSystem && batch_scaling(H.F) === nothing
@inline _keep_batch_tail(H::ParameterHomotopy) = _curved(H)
@inline _is_geo_param(H::ParameterHomotopy) = H.path === :geometric
@inline _is_curved_param(H::ParameterHomotopy) = _curved(H) || H.path === :geometric
@inline _has_reuse_homotopy_eval(::ParameterHomotopy) = true
@inline supports_extended_precision(::ParameterHomotopy) = true
@inline _supports_narrow_batch(::ParameterHomotopy) = true
homotopy_is_linear_t(H::ParameterHomotopy) = H.path === :linear || (H.path === :arc && iszero(H.bend[]))
homotopy_param_dim(H::ParameterHomotopy) = length(H.p)
homotopy_lu(H::ParameterHomotopy, n::Integer) = solver_lu(H.F, n)
homotopy_lu(H::ParameterHomotopy, m::Integer, n::Integer) = solver_lu(H.F, m, n)
target_system_and_params(H::ParameterHomotopy) = (H.F, H.q)
slice_system_and_params(H::ParameterHomotopy, r_e::Real) =
    (H.F, r_e == 0 ? H.q : parameters_at(H, r_e))
slice_params_ext(H::ParameterHomotopy, r_e::Real) =
    r_e == 0 ? H.q : parameters_at_ext(H, r_e)
batch_eval_target(H::ParameterHomotopy) = batch_eval_system(H.F)
batch_scaling(H::ParameterHomotopy) = batch_scaling(H.F)

# Deterministic per-coordinate arc weights: w₁ = 1.0 preserves the exact scalar quadratic
# arc for 1-parameter systems, while distinct positive weights wᵢ ∈ [0.65, 1.35] for i ≥ 2
# bend multi-parameter arcs out of the 1D complex line span(p, q). Negating `bend` still
# traces the exact reverse curve because (-α)*wᵢ == -(α*wᵢ).
@inline function _arc_weight(i::Int)
    i == 1 && return 1.0
    1.0 + 0.35 * sin(2.399963229728653 * (i - 1))
end

# the parameters at (complex) remaining time c on the whole path
# The remaining fraction on coordinate i is zᵢ(c) = c - i (α wᵢ) c (1-c).
# Use the closer endpoint to preserve small displacements near c = 0 and 1.
@inline function _arc_offset(c, α)
    fromp = abs2(c - 1) < abs2(c)
    fromp, (fromp ? c - 1 : c) - (im * α) * c * (1 - c)
end

function parameters_at(H::ParameterHomotopy, c::Number)
    if _curved(H)
        α = H.bend[]
        weights = H.arc_weights::Vector{Float64}
        return [begin
            fp, s = _arc_offset(c, α * weights[i])
            (fp ? H.p[i] : H.q[i]) + s * (H.p[i] - H.q[i])
        end for i in eachindex(H.q)]
    end
    [H.geo[i] ? H.q[i] * exp(c * H.L[i]) : H.q[i] + c * (H.p[i] - H.q[i]) for i in eachindex(H.q)]
end

function homotopy_params_and_deriv!(p_out::Vector{ComplexF64}, dp_dc::Vector{ComplexF64},
        H::ParameterHomotopy, c::Float64)
    if _curved(H)
        α = H.bend[]
        weights = H.arc_weights::Vector{Float64}
        @inbounds for i in eachindex(H.q)
            αi = α * weights[i]
            fp, s = _arc_offset(c, αi)
            dz = 1 + im * αi * (2c - 1)
            diff = H.p[i] - H.q[i]
            p_out[i] = (fp ? H.p[i] : H.q[i]) + s * diff
            dp_dc[i] = dz * diff
        end
        return nothing
    end
    @inbounds for i in eachindex(H.q)
        if H.geo[i]
            val = H.q[i] * exp(c * H.L[i])
            p_out[i] = val
            dp_dc[i] = val * H.L[i]
        else
            diff = H.p[i] - H.q[i]
            p_out[i] = H.q[i] + c * diff
            dp_dc[i] = diff
        end
    end
    nothing
end

# A restart advances one clock along the original line. Keep both distances
# so that a very short displacement near either endpoint retains its precision.
# `l` is the length left to track: `r`, or less if the segment ends at an endgame boundary.
struct _LinearRestart
    t::Float64x4
    r::Float64x4
    l::Float64x4
end
_LinearRestart(t, r) = _LinearRestart(t, r, r)

function _advance_restart(a::_LinearRestart, t::Float64, r::Float64)
    dt = t < 0.5 ? Float64x4(t) : 1 - Float64x4(r)
    dr = t < 0.5 ? 1 - dt : Float64x4(r)
    _LinearRestart(a.t + a.l * dt, (a.r - a.l) + a.l * dr, a.l * dr)
end

# Per-tracker mutable parameter and chord state (kept off ParameterHomotopy so multiple
# trackers can share one immutable ParameterHomotopy without interfering).
#
# pt = b + d with base b = p where fromp, else q (the closer end), and the displacement d
# in full relative precision. Near an end b + d rounds to b once |d| < eps |b|, so the
# extended-precision evaluators add b + d in their own precision (`extended_parameters!`).
# tp rows: p(t), dp/dt, d²p/dt² / 2, d³p/dt³ / 6 (rows 3 and 4 are zero on the linear path).
# seg = (ca, cb) is the chord of remaining time tracked by `track(T, x; from, to)`: the
# tracker's own remaining time u ∈ [0, 1] maps to c = cb + u (ca - cb); chord is false for
# the whole line (1, 0).
mutable struct SegmentState
    pt::Vector{ComplexF64}
    d::Vector{ComplexF64}
    fromp::BitVector
    tp::ModelKit.TaylorVector{4,ComplexF64}
    tp_lin::ModelKit.TaylorVector{2,ComplexF64}
    seg::Tuple{ComplexF64,ComplexF64}
    chord::Bool
    restart::Union{Nothing,_LinearRestart}
end
function SegmentState(H::ParameterHomotopy)
    p, q = H.p, H.q
    tp = ModelKit.TaylorVector{4}(Matrix(transpose(hcat(p, q .- p, zero(p), zero(p)))))
    tp_lin = ModelKit.TaylorVector{2}(Matrix(transpose(hcat(p, q .- p))))
    S = SegmentState(copy(p), zero(p), trues(length(p)), tp, tp_lin,
        (ComplexF64(1), ComplexF64(0)), false, nothing)
    !homotopy_is_linear_t(H) && set_remaining!(S, H, 1.0)
    S
end

# The tracker uses a fresh unit interval on each retry. Map its clock to the
# original interval before rounding each coordinate to the working precision.
@noinline function _restart_parameters!(v, S, H, at, a::_LinearRestart)
    pos = at isa StartTime ? _advance_restart(a, at.t, 1 - at.t) :
        _advance_restart(a, 1 - at, at)
    fromp = pos.t < pos.r
    s = fromp ? pos.t : -pos.r
    @inbounds for i in eachindex(v)
        p, q = ComplexQD(H.p[i]), ComplexQD(H.q[i])
        d = s * (q - p)
        v[i] = (fromp ? p : q) + d
        if v === S.pt
            S.fromp[i], S.d[i] = fromp, d
            S.tp.data[1, i] = S.tp_lin.data[1, i] = v[i]
        end
    end
    v
end

@noinline function _restart_slope!(D, H, a::_LinearRestart)
    @inbounds for i in axes(D, 2)
        D[2, i] = a.l * (ComplexQD(H.q[i]) - ComplexQD(H.p[i]))
    end
end

_probe_inputs(H::ParameterHomotopy, S::SegmentState) = (H.F, S.pt)

# Both endpoints use remaining time on the original line. Subtract in the
# higher precision so a short distance at either endpoint survives a restart.
function _line_segment(from::Real, to::Real)
    r = Float64x4(from)
    _LinearRestart(1 - r, r, r - Float64x4(to))
end

function _set_restart!(S::SegmentState, H::ParameterHomotopy, a::_LinearRestart)
    set_segment!(S, H, 1, 0)
    S.restart = a
    _restart_slope!(S.tp.data, H, a)
    _restart_slope!(S.tp_lin.data, H, a)
    set_remaining!(S, H, 1.0)
end

@inline _segment_ends_at_target(S::SegmentState) =
    S.restart === nothing ? S.seg[2] == 0 : S.restart.r == S.restart.l

# Parameter i at remaining time c, as the closer end plus the displacement from it:
# q + c (p - q) or p + (c - 1)(p - q) on the line, q (e^{c L} - 1) + q or p (e^{(c-1) L} - 1)
# + p on the geometric path. Exact at both ends, and the displacement has full relative
# precision (r = 1 - t would round below 1e-16; q + d rounds once |d| < eps |q|). Sets
# S.d[i] and S.fromp[i]; returns the Float64 value. On the line the closer end is the
# same for every parameter (|c| against |c - 1|), so set_remaining! does it in one pass.
@inline function _parameter_displacement(p, q, L, geo, c)
    if geo
        dq, dp = q * expm1(c * L), p * expm1((c - 1) * L)
    else
        dq, dp = c * (p - q), (c - 1) * (p - q)
    end
    fp = abs2(dp) < abs2(dq)
    d = fp ? dp : dq
    (fp ? p : q) + d, d, fp
end

@inline function displace!(S::SegmentState, H::ParameterHomotopy, i, c)
    @inbounds a, S.d[i], S.fromp[i] =
        _parameter_displacement(H.p[i], H.q[i], H.L[i], H.geo[i], c)
    a
end

@inline _segment_time(a, b, r) = r == 1 ? a : b + r * (a - b)
@inline _geometric_derivatives(a, b) = (a * b, a * b^2 / 2, a * b^3 / 6)

# Parameters at remaining time r = 1 - t (see displace!). On a chord (see set_segment!)
# r is the remaining fraction of the chord.
function set_remaining!(S::SegmentState, H::ParameterHomotopy, r::Float64)
    if S.restart !== nothing
        _restart_parameters!(S.pt, S, H, r, S.restart)
        return S
    end
    H.path === :geometric && return set_remaining_geometric!(S, H, r)
    _curved(H) && return _set_arc!(S, H, r)
    S.chord ? set_line!(S, H, _segment_time(S.seg[1], S.seg[2], r)) : set_line!(S, H, r)
end

function set_remaining!(S::SegmentState, H::ParameterHomotopy, clock::StartTime)
    if S.restart !== nothing
        _restart_parameters!(S.pt, S, H, clock, S.restart)
        return S
    end
    fill!(S.fromp, true)
    @inbounds for i in eachindex(S.pt)
        S.d[i] = clock.t * S.tp.data[2, i]
        S.pt[i] = H.p[i] + S.d[i]
        S.tp.data[1, i] = S.pt[i]
        S.tp_lin.data[1, i] = S.pt[i]
    end
    S
end

function set_line!(S::SegmentState, H::ParameterHomotopy, c::Number)
    fromp = abs2(c - 1) < abs2(c)
    s = fromp ? c - 1 : c
    fill!(S.fromp, fromp)
    @inbounds for i in eachindex(S.pt)
        S.d[i] = s * (H.p[i] - H.q[i])
        S.pt[i] = (fromp ? H.p[i] : H.q[i]) + S.d[i]
        S.tp.data[1, i] = S.pt[i]
        S.tp_lin.data[1, i] = S.pt[i]
    end
    S
end

# Coordinate-independent chord quantities for the quadratic arc in precision E.
@inline function _arc_base(S, r, ::Type{E}) where {E}
    a, b = convert(E, S.seg[1]), convert(E, S.seg[2])
    d = a - b
    c = r == 1 ? a : b + convert(real(E), r) * d
    fp = abs2(c - one(E)) < abs2(c)
    lin = fp ? c - one(E) : c
    quad = c * (one(E) - c)
    two_c_m1 = 2c - one(E)
    d2 = d * d
    fp, lin, quad, d, two_c_m1, d2
end

# On the whole real interval the complex chord is exactly 1 + 0im.
# Keep the signed zeros from the complex products at the midpoint and ends.
function _set_unit_arc!(S, H, r::Float64)
    fp = (r - 1)^2 < r^2
    lin = fp ? r - 1 : r
    quad = r * (1 - r)
    two_c_m1 = 2r - 1
    α = H.bend[]
    weights = H.arc_weights::Vector{Float64}
    fill!(S.fromp, fp)
    D = S.tp.data
    base = fp ? H.p : H.q
    @inbounds for i in eachindex(S.pt)
        j = α * weights[i]
        diff = H.p[i] - H.q[i]
        s = complex(lin, 0.0 - j * quad)
        slope = complex(-1.0, -(0.0 + j * two_c_m1))
        quadratic = complex(0.0, j + 0.0)
        S.d[i] = s * diff
        D[1, i] = S.pt[i] = base[i] + S.d[i]
        D[2, i] = slope * diff
        D[3, i] = quadratic * diff
        D[4, i] = 0
    end
    S
end

function _set_arc!(S, H, r)
    # The general formula adds the segment origin and maps -0.0 to +0.0.
    if r isa Float64 && !signbit(r) && r <= 1.0 && S.seg === (1.0 + 0.0im, 0.0 + 0.0im) &&
            abs(H.bend[]) <= floatmax(Float64) / 2
        return _set_unit_arc!(S, H, r)
    end
    fp, lin, quad, d, two_c_m1, d2 = _arc_base(S, r, ComplexF64)
    α = H.bend[]
    weights = H.arc_weights::Vector{Float64}
    fill!(S.fromp, fp)
    D = S.tp.data
    @inbounds for i in eachindex(S.pt)
        j = complex(0.0, α * weights[i])
        s = lin - j * quad
        slope = -d * (1.0 + j * two_c_m1)
        quadratic = j * d2
        diff = H.p[i] - H.q[i]
        S.d[i] = s * diff
        D[1, i] = S.pt[i] = (fp ? H.p[i] : H.q[i]) + S.d[i]
        D[2, i] = slope * diff
        D[3, i] = quadratic * diff
        D[4, i] = 0
    end
    S
end

# Geometric path at remaining chord fraction r: c = seg[2] + r (seg[1] - seg[2]) and
# dc/dt = -(seg[1] - seg[2]). With a = qᵢ e^{c Lᵢ} and b = (dc/dt) Lᵢ the Taylor rows of
# cᵢ(t) are a, a b, a b²/2, a b³/6 (a from displace!, exact at both ends).
function set_remaining_geometric!(S::SegmentState, H::ParameterHomotopy, r::Float64)
    d = S.seg[1] - S.seg[2]
    c = S.chord ? _segment_time(S.seg[1], S.seg[2], r) : complex(r)
    D = S.tp.data
    @inbounds for i in eachindex(S.pt)
        a = displace!(S, H, i, c)
        if H.geo[i]
            b = -d * H.L[i]
            D[2, i], D[3, i], D[4, i] = _geometric_derivatives(a, b)
        else
            D[2, i], D[3, i], D[4, i] = -d * (H.p[i] - H.q[i]), 0, 0
        end
        S.pt[i] = a
        D[1, i] = a
    end
    S
end

# Extended-precision parameter evaluation directly in element type E (no intermediate
# Float64 truncation of p - q, c - 1, or geometric expm1). Exact at both endpoints.
function _extended_log_ratios(::Type{E}, H::ParameterHomotopy) where {E}
    H.path === :geometric || return E[]
    [H.geo[i] ? ModelKit.op_log(convert(E, H.p[i]) / convert(E, H.q[i])) : zero(E)
        for i in eachindex(H.q)]
end

function _update_ext_log_ratios!(L::Vector{E}, H::ParameterHomotopy) where {E}
    H.path === :geometric || return L
    resize!(L, length(H.q))
    @inbounds for i in eachindex(H.q)
        L[i] = H.geo[i] ? ModelKit.op_log(convert(E, H.p[i]) / convert(E, H.q[i])) : zero(E)
    end
    L
end

function extended_parameters_at!(v::AbstractVector{E}, S::SegmentState,
        H::ParameterHomotopy, clock::StartTime, ::AbstractVector{E}) where {E}
    S.restart === nothing || return _restart_parameters!(v, S, H, clock, S.restart)
    if clock.t == 0.0
        @inbounds for i in eachindex(v)
            v[i] = convert(E, H.p[i])
        end
        return v
    end
    R = real(E)
    tR = convert(R, clock.t)
    if !S.chord
        @inbounds for i in eachindex(v)
            pE = convert(E, H.p[i])
            v[i] = pE + tR * (convert(E, H.q[i]) - pE)
        end
    else
        dcE = convert(E, S.seg[2]) - convert(E, S.seg[1])
        @inbounds for i in eachindex(v)
            pE = convert(E, H.p[i])
            v[i] = pE + (tR * dcE) * (pE - convert(E, H.q[i]))
        end
    end
    v
end

@inline function _eval_linear_params_real!(v::AbstractVector{E}, H::ParameterHomotopy, cR) where {E}
    R = real(E)
    cf = Float64(cR)
    fromp = abs(cf - 1.0) < abs(cf)
    sR = fromp ? cR - one(R) : cR
    if E === ComplexDF64
        @inbounds for i in eachindex(v)
            pi_c, qi_c = H.p[i], H.q[i]
            pr = Float64x2(real(pi_c)); pi_ = Float64x2(imag(pi_c))
            qr = Float64x2(real(qi_c)); qi_ = Float64x2(imag(qi_c))
            dr = ModelKit._dd_sum(pr, -qr)
            di = ModelKit._dd_sum(pi_, -qi_)
            br = fromp ? pr : qr
            bi = fromp ? pi_ : qi_
            v[i] = ComplexDF64(ModelKit._dd_prod_add(sR, dr, br), ModelKit._dd_prod_add(sR, di, bi))
        end
    else
        @inbounds for i in eachindex(v)
            pE, qE = convert(E, H.p[i]), convert(E, H.q[i])
            v[i] = (fromp ? pE : qE) + sR * (pE - qE)
        end
    end
    v
end

@noinline function _eval_geo_params_ext!(v::AbstractVector{E}, S::SegmentState,
        H::ParameterHomotopy, r::Float64, L::AbstractVector{E}) where {E}
    caE, cbE = convert(E, S.seg[1]), convert(E, S.seg[2])
    cE = if !S.chord
        convert(E, r)
    elseif r == 0.0
        cbE
    elseif r == 1.0
        caE
    else
        cbE + convert(real(E), r) * (caE - cbE)
    end
    cf = ComplexF64(cE)
    fromp_lin = abs2(cf - 1) < abs2(cf)
    @inbounds for i in eachindex(v)
        pE = convert(E, H.p[i])
        qE = convert(E, H.q[i])
        if H.geo[i]
            w0 = cE * L[i]
            w1 = (cE - one(E)) * L[i]
            w0f, w1f = ComplexF64(w0), ComplexF64(w1)
            if abs(real(w0f)) < 0.05 && abs(imag(w0f)) < 0.05
                v[i] = qE + qE * ModelKit.op_expm1(w0)
            elseif abs(real(w1f)) < 0.05 && abs(imag(w1f)) < 0.05
                v[i] = pE + pE * ModelKit.op_expm1(w1)
            elseif fromp_lin
                v[i] = pE * ModelKit.op_exp(w1)
            else
                v[i] = qE * ModelKit.op_exp(w0)
            end
        else
            v[i] = fromp_lin ? pE + (cE - one(E)) * (pE - qE) : qE + cE * (pE - qE)
        end
    end
    v
end

function extended_parameters_at!(v::AbstractVector{E}, S::SegmentState,
        H::ParameterHomotopy, r::Float64, L::AbstractVector{E}) where {E}
    S.restart === nothing || return _restart_parameters!(v, S, H, r, S.restart)
    # Fast exact endpoint shortcuts on the whole line (used on every refine_endpoint! / check_regular)
    if !S.chord
        if r == 0.0
            @inbounds for i in eachindex(v)
                v[i] = convert(E, H.q[i])
            end
            return v
        elseif r == 1.0
            @inbounds for i in eachindex(v)
                v[i] = convert(E, H.p[i])
            end
            return v
        end
    end
    if _curved(H)
        fp, lin, quad, _, _, _ = _arc_base(S, r, E)
        R = real(E)
        α = H.bend[]
        weights = H.arc_weights::Vector{Float64}
        @inbounds for i in eachindex(v)
            αi = convert(R, α * weights[i])
            s = lin - complex(zero(R), αi) * quad
            p, q = convert(E, H.p[i]), convert(E, H.q[i])
            v[i] = (fp ? p : q) + s * (p - q)
        end
        return v
    end
    if H.path === :geometric
        _eval_geo_params_ext!(v, S, H, r, L)
        return v
    end
    if !S.chord
        return _eval_linear_params_real!(v, H, convert(real(E), r))
    end
    ca, cb = S.seg[1], S.seg[2]
    if imag(ca) == 0.0 && imag(cb) == 0.0
        R = real(E)
        caR, cbR = convert(R, real(ca)), convert(R, real(cb))
        cR = r == 0.0 ? cbR : r == 1.0 ? caR : cbR + convert(R, r) * (caR - cbR)
        if iszero(cR)
            @inbounds for i in eachindex(v)
                v[i] = convert(E, H.q[i])
            end
            return v
        end
        return _eval_linear_params_real!(v, H, cR)
    end
    caE, cbE = convert(E, ca), convert(E, cb)
    cE = r == 0.0 ? cbE : r == 1.0 ? caE : cbE + convert(real(E), r) * (caE - cbE)
    cf = ComplexF64(cE)
    fromp = abs2(cf - 1) < abs2(cf)
    sE = fromp ? cE - one(E) : cE
    @inbounds for i in eachindex(v)
        pE, qE = convert(E, H.p[i]), convert(E, H.q[i])
        v[i] = (fromp ? pE : qE) + sE * (pE - qE)
    end
    v
end

@inline function _fill_taylor_p0!(D, B, S::SegmentState, H::ParameterHomotopy, at, reuse_at::Bool)
    if reuse_at
        bp = B.p
        @inbounds for i in axes(D, 2)
            D[1, i] = bp[i]
        end
    else
        extended_parameters_at!(view(D, 1, :), S, H, at, B.L)
    end
    nothing
end

function extended_taylor_params!(B, S::SegmentState, H::ParameterHomotopy, at;
        reuse_at::Bool = false)
    E = eltype(B.p)
    if homotopy_is_linear_t(H)
        D = B.tp_lin.data
        _fill_taylor_p0!(D, B, S, H, at, reuse_at)
        if S.restart !== nothing
            _restart_slope!(D, H, S.restart)
            # The standard chord key does not encode the restart time.
            B.tp_slope_key[] = (0, 0, false, 0)
            return B
        end
        key = (S.seg[1], S.seg[2], S.chord, H.version[])
        if B.tp_slope_key[] != key
            if !S.chord
                if E === ComplexDF64
                    @inbounds for i in axes(D, 2)
                        pi_c, qi_c = H.p[i], H.q[i]
                        D[2, i] = ComplexDF64(
                            ModelKit._dd_sum(Float64x2(real(qi_c)), -Float64x2(real(pi_c))),
                            ModelKit._dd_sum(Float64x2(imag(qi_c)), -Float64x2(imag(pi_c))))
                    end
                else
                    @inbounds for i in axes(D, 2)
                        D[2, i] = convert(E, H.q[i]) - convert(E, H.p[i])
                    end
                end
            elseif E === ComplexDF64 && imag(S.seg[1]) == 0.0 && imag(S.seg[2]) == 0.0
                dcR = Float64x2(real(S.seg[2])) - Float64x2(real(S.seg[1]))
                @inbounds for i in axes(D, 2)
                    pi_c, qi_c = H.p[i], H.q[i]
                    dr = ModelKit._dd_sum(Float64x2(real(pi_c)), -Float64x2(real(qi_c)))
                    di = ModelKit._dd_sum(Float64x2(imag(pi_c)), -Float64x2(imag(qi_c)))
                    D[2, i] = ComplexDF64(ModelKit._dd_finish(ModelKit._dd_start(dcR, dr)),
                        ModelKit._dd_finish(ModelKit._dd_start(dcR, di)))
                end
            else
                dcE = convert(E, S.seg[2]) - convert(E, S.seg[1])
                @inbounds for i in axes(D, 2)
                    D[2, i] = dcE * (convert(E, H.p[i]) - convert(E, H.q[i]))
                end
            end
            B.tp_slope_key[] = key
        end
    else
        D = B.tp.data
        _fill_taylor_p0!(D, B, S, H, at, reuse_at)
        if _curved(H)
            _, _, _, d, two_c_m1, d2 = _arc_base(S, at, E)
            R = real(E)
            α = H.bend[]
            weights = H.arc_weights::Vector{Float64}
            @inbounds for i in axes(D, 2)
                αi = convert(R, α * weights[i])
                j = complex(zero(R), αi)
                slope = -d * (one(E) + j * two_c_m1)
                quadratic = j * d2
                diff = convert(E, H.p[i]) - convert(E, H.q[i])
                D[2, i] = slope * diff
                D[3, i] = quadratic * diff
                D[4, i] = zero(E)
            end
            return B
        end
        dE = S.chord ? convert(E, S.seg[1]) - convert(E, S.seg[2]) : one(E)
        @inbounds for i in axes(D, 2)
            if H.geo[i]
                a = D[1, i]
                b = -dE * B.L[i]
                b2 = b * b
                D[2, i] = a * b
                D[3, i] = a * b2 / 2
                D[4, i] = a * (b2 * b) / 6
            else
                D[2, i] = -dE * (convert(E, H.p[i]) - convert(E, H.q[i]))
                D[3, i] = zero(E)
                D[4, i] = zero(E)
            end
        end
    end
    B
end

# Track the chord c: ca → cb of (complex) remaining time c, where the parameters are
# q + c (p - q) (on the geometric path qᵢ exp(c Lᵢ), see set_remaining_geometric!):
# dp/dt = -(ca - cb)(p - q) in the tracker's time. `set_segment!(S, H, 1, 0)`
# restores the whole line exactly.
function set_segment!(S::SegmentState, H::ParameterHomotopy, ca::Number, cb::Number)
    ca, cb = ComplexF64(ca), ComplexF64(cb)
    S.restart = nothing
    S.seg = (ca, cb)
    S.chord = !(ca == 1 && cb == 0)
    !homotopy_is_linear_t(H) && return S # rows set by set_remaining!
    @inbounds for i in eachindex(H.p)
        slope = S.chord ? -(ca - cb) * (H.p[i] - H.q[i]) : H.q[i] - H.p[i]
        S.tp.data[2, i] = slope
        S.tp_lin.data[2, i] = slope
    end
    S
end

@noinline function _parameters_at_ext_qd(H::ParameterHomotopy, rf::Float64)
    S = SegmentState(H)
    set_segment!(S, H, 1, 0)
    v = Vector{ComplexQD}(undef, length(H.q))
    extended_parameters_at!(v, S, H, rf, _extended_log_ratios(ComplexQD, H))
    v
end

function parameters_at_ext(H::ParameterHomotopy, r::Real)
    rf = Float64(r)
    rf == 0.0 && return H.q
    rf == 1.0 && return H.p
    Base.inferencebarrier(_parameters_at_ext_qd)(H, rf)
end


# ParameterHomotopy multi-precision evaluation & Taylor protocol implementations
@inline function homotopy_eval_and_jac!(u::Vector{ComplexF64}, U::Matrix{ComplexF64},
        H::ParameterHomotopy, S::SegmentState, x::AbstractVector, at, ::Nothing = nothing;
        reuse_at::Bool = false)
    reuse_at || set_remaining!(S, H, at)
    ModelKit.evaluate_and_jacobian!(u, U, H.F, x, S.pt)
    nothing
end
@inline function homotopy_eval_and_jac!(u::Vector{E}, U::Matrix{E},
        H::ParameterHomotopy, S::SegmentState, x::Vector{E}, at, B::Extended{E};
        reuse_at::Bool = false) where {E}
    reuse_at || extended_parameters_at!(B.p, S, H, at, B.L)
    ModelKit.evaluate_and_jacobian!(u, U, H.F, x, B.p)
    nothing
end
@inline function homotopy_eval!(u::Vector{ComplexF64}, H::ParameterHomotopy,
        S::SegmentState, x::AbstractVector, at, ::Nothing = nothing; reuse_at::Bool = false)
    reuse_at || set_remaining!(S, H, at)
    ModelKit.evaluate!(u, H.F, x, S.pt)
    nothing
end
@inline function homotopy_eval!(u::Vector{ComplexDF64}, H::ParameterHomotopy,
        S::SegmentState, x::Vector{ComplexDF64}, at, B::DDResidualBuf; reuse_at::Bool = false)
    reuse_at || extended_parameters_at!(B.p, S, H, at, B.L)
    ModelKit.evaluate!(u, H.F, x, B.p)
    nothing
end
@inline function homotopy_eval!(u::Vector{E}, H::ParameterHomotopy,
        S::SegmentState, x::Vector{E}, at, B::Extended{E}; reuse_at::Bool = false) where {E}
    reuse_at || extended_parameters_at!(B.p, S, H, at, B.L)
    ModelKit.evaluate!(u, H.F, x, B.p)
    nothing
end
@inline function homotopy_prepare_taylor!(H::ParameterHomotopy, S::SegmentState, at, ::Nothing;
        reuse_at::Bool = false)
    reuse_at || set_remaining!(S, H, at)
    nothing
end
@inline function homotopy_prepare_taylor!(H::ParameterHomotopy, S::SegmentState, at, B::Extended;
        reuse_at::Bool = false)
    extended_taylor_params!(B, S, H, at; reuse_at)
    nothing
end
@inline function _homotopy_eval_and_jac!(u::Vector{ComplexF64}, U::Matrix{ComplexF64},
        H::ParameterHomotopy, S::SegmentState, x::AbstractVector, at, ::Nothing, reuse_at::Bool)
    homotopy_eval_and_jac!(u, U, H, S, x, at, nothing; reuse_at)
end
@inline function _homotopy_eval_and_jac!(u::Vector{E}, U::Matrix{E},
        H::ParameterHomotopy, S::SegmentState, x::Vector{E}, at, B::Extended{E}, reuse_at::Bool) where {E}
    homotopy_eval_and_jac!(u, U, H, S, x, at, B; reuse_at)
end
@inline function _homotopy_prepare_taylor!(H::ParameterHomotopy, S::SegmentState, at, ::Nothing,
        reuse_at::Bool)
    homotopy_prepare_taylor!(H, S, at, nothing; reuse_at)
end
@inline function _homotopy_prepare_taylor!(H::ParameterHomotopy, S::SegmentState, at, B::Extended,
        reuse_at::Bool)
    homotopy_prepare_taylor!(H, S, at, B; reuse_at)
end

# Isolate curved-parameter Taylor calls behind `Base.inferencebarrier` (passing heap-ref
# matrices so curved paths stay 0 B alloc while linear homotopies never compile
# `execute_taylor_tape!` during precompilation).
@noinline function _param_taylor_curved!(u::Vector{E}, ::Val{K}, F, tx_data::Matrix{E},
        ::Val{M}, tp_data::Matrix{E}, incremental::Bool) where {K,M,E}
    ModelKit.taylor!(u, Val(K), F, ModelKit.TaylorVector{M,E}(tx_data),
        ModelKit.TaylorVector{4,E}(tp_data); incremental)
    nothing
end

@inline function _tracking_taylor!(u::Vector{ComplexF64}, order::Val{K},
        H::ParameterHomotopy{ModelKit.InterpretedSystem}, S::SegmentState, tx, at) where {K}
    if !WASM_BUILD && _is_curved_param(H) && H.F.cache.f64.eval.sequence.is_poly_ops
        ModelKit._arc_predict!(u, H.F.cache.f64, order, tx, S.tp)
    else
        homotopy_taylor!(u, order, H, S, tx, at, nothing; incremental = K > 1)
    end
    nothing
end

@inline function homotopy_taylor!(u::Vector{ComplexF64}, ::Val{K}, H::ParameterHomotopy,
        S::SegmentState, tx::ModelKit.TaylorVector{M,ComplexF64}, at, ::Nothing;
        incremental::Bool = false) where {K,M}
    if homotopy_is_linear_t(H)
        ModelKit.taylor!(u, Val(K), H.F, tx, S.tp_lin; incremental)
    else
        Base.inferencebarrier(_param_taylor_curved!)(u, Val(K), H.F, tx.data, Val(M),
            S.tp.data, incremental)
    end
    nothing
end
@inline function homotopy_taylor!(u::Vector{E}, ::Val{K}, H::ParameterHomotopy,
        S::SegmentState, tx::ModelKit.TaylorVector{M,E}, at, B::Extended{E};
        incremental::Bool = false) where {K,M,E}
    if homotopy_is_linear_t(H)
        ModelKit.taylor!(u, Val(K), H.F, tx, B.tp_lin; incremental)
    else
        Base.inferencebarrier(_param_taylor_curved!)(u, Val(K), H.F, tx.data, Val(M),
            B.tp.data, incremental)
    end
    nothing
end

"""
    parameter_homotopy(F::System; start_parameters, target_parameters)

The [`ParameterHomotopy`](@ref) from `start_parameters` to `target_parameters`.
"""
parameter_homotopy(F; start_parameters::AbstractVector, target_parameters::AbstractVector) =
    ParameterHomotopy(F, start_parameters, target_parameters)

# Near a zero of a denominator the Taylor coefficients of the solution
# can all be below roundoff. Resolve affine parameter denominators directly.
# Keep the endpoint arithmetic in extended precision for a restarted chord.
function segment_poles(H::ParameterHomotopy, S::SegmentState)
    WASM_BUILD && return nothing
    F = H.F
    homotopy_is_linear_t(H) && F isa ModelKit.InterpretedSystem &&
        F.system isa ModelKit.System && !F.cache.f64.eval.sequence.is_poly_ops || return nothing
    _parameter_poles(F.system, H.p, H.q, S)
end

@noinline function _parameter_poles(F, p, q, S)
    pars = ModelKit.parameters(F)
    den = ModelKit.solver_cache!(F, :affine_parameter_denominators) do
        filter(_extract_rational_denom_exprs(F; parameter_only = true)) do d
            ModelKit.is_polynomial(d) && ModelKit.degree(d, pars) == 1
        end
    end::Vector{ModelKit.Expression}
    isempty(den) && return nothing
    a = S.restart
    cb = a === nothing ? ComplexQD(S.seg[2]) : ComplexQD(a.r - a.l)
    dc = a === nothing ? ComplexQD(S.seg[1]) - cb : ComplexQD(a.l)
    iszero(dc) && return nothing
    dp = ModelKit.evaluate(den, pars => ComplexQD.(p))
    dq = ModelKit.evaluate(den, pars => ComplexQD.(q))
    poles = Tuple{ComplexF64,ComplexF64}[]
    for (u, v) in zip(dp, dq)
        u == v && continue
        r = (v / (v - u) - cb) / dc
        0 < real(r) < 1 && push!(poles, (ComplexF64(r), ComplexF64(1 - r)))
    end
    isempty(poles) ? nothing : poles
end
