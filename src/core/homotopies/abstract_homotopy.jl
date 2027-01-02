# Homotopy protocol on `ModelKit.AbstractHomotopy` (re-exported as `AbstractHomotopy`)
# separating solver algorithms (`Tracker`, `BatchWorkspace`, `Endgame`, `ChartBundle`,
# `solve`) from concrete homotopy representations (`ParameterHomotopy`,
# `TotalDegreeHomotopy`, `MultiHomogeneousHomotopy`, `CoefficientHomotopy`,
# `ToricHomotopy`, `ExtrinsicSubspaceHomotopy`, `IntrinsicSubspaceHomotopy`,
# `InterpretedHomotopy`, opaque runtime wrappers, or custom user homotopies).
#
# Remaining-time convention:
#   `c = 1` is the start system (where `starts` live), `c = 0` is the target system.
#   Along a chord `ca → cb`, the tracker's internal remaining fraction `r ∈ [0, 1]` maps
#   to `c(r) = cb + r * (ca - cb)` (with `t = 1 - r` elapsed fraction, `dc/dt = cb - ca`).

# Generic-`E` scalar-time chord kernel (`homotopy_eval_and_jac_t!`, optional
# `homotopy_eval_t!`, `homotopy_taylor_t!`). Any `H <: AbstractHomotopy` that implements
# `homotopy_eval_and_jac_t!` automatically inherits scalar F64/mixed-DD/DD/QD tracking,
# 2/4/8-wide SIMD batch tracking, packed SIMD chord Newton, and `HomotopySliceSystem`.
function homotopy_eval_and_jac_t! end
function homotopy_eval_t! end
function homotopy_taylor_t! end

@inline make_homotopy_work(::Type{E}, ::AbstractHomotopy) where {E} = nothing
@inline homotopy_work_type(::Type{E}, ::Type{<:AbstractHomotopy}) where {E} = Nothing
@inline _as_work(::Type{E}, ::H, w) where {E, H <: AbstractHomotopy} =
    w::homotopy_work_type(E, H)

function _has_chord_kernel(::Type{H}) where {H <: AbstractHomotopy}
    return !isempty(methods(homotopy_eval_and_jac_t!, Tuple{Any, Any, H, Any, Any, Any, Any}))
end
@inline _has_chord_kernel(H::AbstractHomotopy) = _has_chord_kernel(typeof(H))

# Unified built-in homotopy wrapper hooks (specialized in `vtable.jl` for native Julia and
# direct pass-through for `WASM_BUILD`).
function solver_homotopy end
@inline unwrap_homotopy(H::AbstractHomotopy) = H
@inline unwrap_segment(S) = S
@inline _is_param_homotopy(::AbstractHomotopy) = false
_can_probe(::AbstractHomotopy) = false
# The solver can retain partial groups on a packed backend until the queue is empty.
@inline _keep_batch_tail(::AbstractHomotopy) = false
@inline _is_geo_param(::AbstractHomotopy) = false
@inline _is_arc_param(::AbstractHomotopy) = false
@inline _is_curved_param(::AbstractHomotopy) = false
@inline _has_reuse_homotopy_eval(H::AbstractHomotopy) = _has_chord_kernel(H)
@inline supports_extended_precision(H::AbstractHomotopy) = _has_chord_kernel(H)
@inline _noise_level(::AbstractHomotopy) = 1.0e-12
@inline _supports_narrow_batch(H::AbstractHomotopy) = _has_chord_kernel(H)

# Lifecycle & concurrency
# Each thread uses its own copy. A custom type can define a cheaper copy, or set
# `has_worker_homotopy` to false if it cannot be copied.
has_worker_homotopy(::AbstractHomotopy) = true
worker_homotopy(H::AbstractHomotopy) = deepcopy(H)
can_reverse(::AbstractHomotopy) = false
supports_complex_detours(::AbstractHomotopy) = true

# Remaining-time segment state (`Seg`)
function make_segment end
function set_segment! end
function set_remaining! end
@inline segment_endpoints(seg) = seg.seg
@inline _segment_ends_at_target(seg) = segment_endpoints(seg)[2] == 0

# A time on a chord: `value` is the remaining fraction, or the elapsed fraction if
# `from_start`. Each end keeps the full relative precision of the distance to it.
struct PathTime
    value::Float64
    from_start::Bool
end
PathTime(r::Real) = PathTime(Float64(r), false)

@inline remaining_time(r::Real) = Float64(r)
@inline remaining_time(at::PathTime) = at.from_start ? 1 - at.value : at.value

# The time passed to a homotopy with segment type `S`. A homotopy that brings its own
# segment gets the plain remaining time; the segments of this package take a `PathTime`.
@inline homotopy_time(::Type, at) = remaining_time(at)

# Shared remaining-time chord state (`c: 1 -> 0`) used by all non-parameter built-in
# homotopies (total-degree, multi-homogeneous, coefficient, toric, and subspace).
mutable struct ChordSegment
    c::ComplexF64
    omc::ComplexF64
    dc::ComplexF64
    seg::Tuple{ComplexF64, ComplexF64}
    chord::Bool
    const work::Any
end
@inline homotopy_time(::Type{ChordSegment}, at::PathTime) = at

make_chord_segment(work = nothing) =
    ChordSegment(
    ComplexF64(1.0), ComplexF64(0.0), ComplexF64(-1.0),
    (ComplexF64(1.0), ComplexF64(0.0)), false, work
)

function set_segment!(S::ChordSegment, H::AbstractHomotopy, ca::Number, cb::Number)
    ca_c, cb_c = ComplexF64(ca), ComplexF64(cb)
    S.seg = (ca_c, cb_c)
    S.chord = !(ca_c == ComplexF64(1.0) && cb_c == ComplexF64(0.0))
    S.dc = cb_c - ca_c
    return set_remaining!(S, H, 1.0)
end

@inline function set_remaining!(S::ChordSegment, ::AbstractHomotopy, r::Float64)
    if S.chord
        ca, cb = S.seg
        d = ca - cb
        S.c = cb + r * d
        S.omc = (ComplexF64(1.0) - cb) - r * d
        S.dc = cb - ca
    else
        S.c = ComplexF64(r)
        S.omc = ComplexF64(1.0 - r)
        S.dc = ComplexF64(-1.0)
    end
    return S
end

@inline function set_remaining!(S::ChordSegment, H::AbstractHomotopy, at::PathTime)
    at.from_start || return set_remaining!(S, H, at.value)
    t = at.value
    if S.chord
        ca, cb = S.seg
        d = ca - cb
        S.c = ca - t * d
        S.omc = (ComplexF64(1.0) - ca) + t * d
        S.dc = cb - ca
    else
        S.c = ComplexF64(1.0 - t)
        S.omc = ComplexF64(t)
        S.dc = ComplexF64(-1.0)
    end
    return S
end

@inline function _chord_c_omc_dc(::Type{E}, S::ChordSegment, at::PathTime) where {E}
    at.from_start || return _chord_c_omc_dc(E, S, at.value)
    tR = convert(real(E), at.value)
    if !S.chord
        tR == zero(real(E)) && return (one(E), zero(E), -one(E))
        omcE = E(tR)
        return (one(E) - omcE, omcE, -one(E))
    else
        caE, cbE = convert(E, S.seg[1]), convert(E, S.seg[2])
        dE = caE - cbE
        return (caE - tR * dE, (one(E) - caE) + tR * dE, cbE - caE)
    end
end

@inline function _chord_c_omc_dc(::Type{E}, S::ChordSegment, r::Float64) where {E}
    if !S.chord
        r == 0.0 && return (zero(E), one(E), -one(E))
        r == 1.0 && return (one(E), zero(E), -one(E))
        cE = E(convert(real(E), r))
        return (cE, one(E) - cE, -one(E))
    else
        caE, cbE = convert(E, S.seg[1]), convert(E, S.seg[2])
        dE = caE - cbE
        if r == 0.0
            return (cbE, one(E) - cbE, cbE - caE)
        elseif r == 1.0
            return (caE, one(E) - caE, cbE - caE)
        else
            rR = convert(real(E), r)
            return (cbE + rR * dE, (one(E) - cbE) - rR * dE, cbE - caE)
        end
    end
end

@inline function _chord_c_omc_dc(::Type{E}, S::ChordSegment, at) where {E}
    at isa Real && return _chord_c_omc_dc(E, S, Float64(at))
    return (convert(E, S.c), convert(E, S.omc), convert(E, S.dc))
end

# Multi-precision evaluation & Taylor hooks
homotopy_is_linear_t(::AbstractHomotopy) = true
homotopy_param_dim(::AbstractHomotopy) = 0
make_segment(H::AbstractHomotopy) = make_chord_segment(make_homotopy_work(ComplexF64, H))
make_extended_aux(::Type{E}, H::AbstractHomotopy) where {E} = make_homotopy_work(E, H)
function homotopy_eval_and_jac! end
function homotopy_eval! end
function homotopy_prepare_taylor! end
function homotopy_taylor! end

@inline _tracking_taylor!(u, order::Val{K}, H, S, tx, at) where {K} =
    homotopy_taylor!(u, order, H, S, tx, at, nothing, K > 1)

# Default positional-`incremental` fallbacks for custom user `AbstractHomotopy` subtypes
# that implement only the keyword-argument form of the protocol.
@inline homotopy_taylor!(u, V::Val{K}, H::AbstractHomotopy, S, tx, at, B, incremental::Bool) where {K} =
    homotopy_taylor!(u, V, H, S, tx, at, B; incremental)
@inline homotopy_taylor_t!(
    u, V::Val{K}, H::AbstractHomotopy, tx, c0, omc0, c1, work, incremental::Bool
) where {K} = homotopy_taylor_t!(u, V, H, tx, c0, omc0, c1, work; incremental)
@inline blend_taylor!(
    u, V::Val{K}, H::AbstractHomotopy, tf, tx, c0, omc0, c1, work, incremental::Bool
) where {K} = blend_taylor!(u, V, H, tf, tx, c0, omc0, c1, work; incremental)

# Protocol-safe reuse-at wrappers (default to full evaluation for custom homotopies;
# specialized for `ParameterHomotopy` to reuse cached `B.p`/`S.pt` at unchanged `at`).
@inline _homotopy_eval_and_jac!(u, U, H::AbstractHomotopy, S, x, at, B, ::Bool) =
    homotopy_eval_and_jac!(u, U, H, S, x, at, B)
@inline _homotopy_prepare_taylor!(H::AbstractHomotopy, S, at, B, ::Bool) =
    homotopy_prepare_taylor!(H, S, at, B)

# Target (c = 0), boundary slice (c = r_e), LU & projective chart hooks
homotopy_lu(::AbstractHomotopy, n::Integer) = SolverLU(SplitLU(Int(n)))
homotopy_lu(H::AbstractHomotopy, m::Integer, n::Integer) =
    Int(m) > Int(n) ? SolverLU(SplitQR(Int(m), Int(n))) : homotopy_lu(H, n)
function target_system_and_params end
function slice_system_and_params end
slice_params_ext(H::AbstractHomotopy, r_e::Real) = last(slice_system_and_params(H, r_e))
function homotopy_params_and_deriv!(
        p_out::Vector{ComplexF64}, dp_dc::Vector{ComplexF64},
        H::AbstractHomotopy, ::Float64
    )
    _, q = target_system_and_params(H)
    q === nothing || copyto!(p_out, q)
    fill!(dp_dc, zero(ComplexF64))
    return nothing
end
# Per-path active state hooks (used by multi-cell ToricHomotopy; no-op elsewhere)
@inline set_active_path!(::AbstractHomotopy, ::Int) = nothing
@inline set_active_start!(::AbstractHomotopy, ::Any) = nothing

chart_source_system(::AbstractHomotopy) = nothing
chart_homotopy(::AbstractHomotopy, spec, F_chart) = nothing
function homotopy_chart_spec end

# SIMD batch tracking hooks
can_batch_track(::AbstractHomotopy, ::Any) = false
allow_batch_schur(::AbstractHomotopy) = true
batch_eval_target(::AbstractHomotopy) = nothing
batch_scaling(::AbstractHomotopy) = nothing
batch_param_dim(H::AbstractHomotopy) = homotopy_param_dim(H)
function init_batch_homotopy! end
function set_batch_chord! end
function pack_batch_homotopy! end
function batch_eval_and_jac! end
function batch_taylor! end
function _pack_geo_taylor_from_p8! end

@inline _supports_custom_batch(H::AbstractHomotopy) = _has_chord_kernel(H)
@inline make_batch_work(::Type{E}, H::AbstractHomotopy) where {E} = make_homotopy_work(E, H)
function batch_eval_values! end

# Default scalar F64 bridges for `AbstractHomotopy` subtypes implementing the generic-`E`
# `(c, omc, dc)` chord kernels (`homotopy_eval_and_jac_t!`, optional `homotopy_eval_t!`,
# `homotopy_taylor_t!`). Low-level homotopies using custom segments or overriding
# `homotopy_eval_and_jac!` bypass these defaults completely.
@inline homotopy_prepare_taylor!(H::AbstractHomotopy, S::ChordSegment, at, ::Nothing) =
    (set_remaining!(S, H, at); nothing)

function homotopy_eval_and_jac!(
        u::Vector{ComplexF64}, U::Matrix{ComplexF64},
        H::AbstractHomotopy, S::ChordSegment, x::AbstractVector, at, ::Nothing = nothing
    )
    set_remaining!(S, H, at)
    homotopy_eval_and_jac_t!(u, U, H, x, S.c, S.omc, _as_work(ComplexF64, H, S.work))
    return nothing
end

function homotopy_eval!(
        u::Vector{ComplexF64}, H::AbstractHomotopy, S::ChordSegment,
        x::AbstractVector, at, ::Nothing = nothing; reuse_at::Bool = false
    )
    reuse_at || set_remaining!(S, H, at)
    homotopy_eval_t!(u, H, x, S.c, S.omc, _as_work(ComplexF64, H, S.work))
    return nothing
end

function homotopy_taylor!(
        u::Vector{ComplexF64}, ::Val{K}, H::AbstractHomotopy,
        S::ChordSegment, tx, at, ::Nothing, incremental::Bool
    ) where {K}
    homotopy_taylor_t!(
        u, Val(K), H, tx, S.c, S.omc, S.dc, _as_work(ComplexF64, H, S.work), incremental
    )
    return nothing
end
@inline homotopy_taylor!(
    u::Vector{ComplexF64}, V::Val{K}, H::AbstractHomotopy,
    S::ChordSegment, tx, at, ::Nothing; incremental::Bool = false
) where {K} = homotopy_taylor!(u, V, H, S, tx, at, nothing, incremental)
