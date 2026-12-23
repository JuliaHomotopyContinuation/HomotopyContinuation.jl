export AbstractSolverHomotopy

# Homotopy abstraction protocol separating solver algorithms (`Tracker`, `BatchWorkspace`,
# `Endgame`, `ChartBundle`, `solve`) from concrete homotopy representations
# (`ParameterHomotopy`, future `TotalDegreeHomotopy`, `PolyhedralHomotopy`,
# `IntrinsicSubspaceHomotopy`, or custom user homotopies).
#
# Remaining-time convention:
#   `c = 1` is the start system (where `starts` live), `c = 0` is the target system.
#   Along a chord `ca → cb`, the tracker's internal remaining fraction `r ∈ [0, 1]` maps
#   to `c(r) = cb + r * (ca - cb)` (with `t = 1 - r` elapsed fraction, `dc/dt = cb - ca`).

abstract type AbstractSolverHomotopy end
Base.size(H::AbstractSolverHomotopy, d::Integer) = size(H)[d]

# Unified built-in homotopy wrapper hooks (specialized in `solver_homotopy.jl` after all
# built-in homotopy types are defined; custom user subtypes pass through untouched).
@inline solver_homotopy(H::AbstractSolverHomotopy) = H
@inline unwrap_homotopy(H::AbstractSolverHomotopy) = H
@inline _is_param_homotopy(::AbstractSolverHomotopy) = false
_can_probe(::AbstractSolverHomotopy) = false
# The solver can retain partial groups on a packed backend until the queue is empty.
@inline _keep_batch_tail(::AbstractSolverHomotopy) = false
@inline _is_geo_param(::AbstractSolverHomotopy) = false
@inline _is_curved_param(::AbstractSolverHomotopy) = false
@inline _is_solver_homotopy(::AbstractSolverHomotopy) = false

# Lifecycle & concurrency
# Each thread uses its own copy. A custom type can define a cheaper copy, or set
# `has_worker_homotopy` to false if it cannot be copied.
has_worker_homotopy(::AbstractSolverHomotopy) = true
worker_homotopy(H::AbstractSolverHomotopy) = deepcopy(H)
can_reverse(::AbstractSolverHomotopy) = false
supports_complex_detours(::AbstractSolverHomotopy) = true

# Remaining-time segment state (`Seg`)
function make_segment end
function set_segment! end
function set_remaining! end
@inline segment_endpoints(seg) = seg.seg
@inline _segment_ends_at_target(seg) = segment_endpoints(seg)[2] == 0

# Elapsed fraction of a linear chord starting exactly at p. The Taylor slope
# already includes the chord length. Keep the small displacement for DD/QD too.
struct StartTime
    t::Float64
end

# Shared remaining-time chord state (`c: 1 -> 0`) used by all non-parameter built-in
# homotopies (total-degree, multi-homogeneous, coefficient, toric, and subspace).
mutable struct ChordSegment
    c::ComplexF64
    omc::ComplexF64
    dc::ComplexF64
    seg::Tuple{ComplexF64, ComplexF64}
    chord::Bool
end

make_chord_segment() =
    ChordSegment(
    ComplexF64(1.0), ComplexF64(0.0), ComplexF64(-1.0),
    (ComplexF64(1.0), ComplexF64(0.0)), false
)

function set_segment!(S::ChordSegment, H::AbstractSolverHomotopy, ca::Number, cb::Number)
    ca_c, cb_c = ComplexF64(ca), ComplexF64(cb)
    S.seg = (ca_c, cb_c)
    S.chord = !(ca_c == ComplexF64(1.0) && cb_c == ComplexF64(0.0))
    S.dc = cb_c - ca_c
    return set_remaining!(S, H, 1.0)
end

@inline function set_remaining!(S::ChordSegment, ::AbstractSolverHomotopy, r::Float64)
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

@inline function set_remaining!(S::ChordSegment, ::AbstractSolverHomotopy, clock::StartTime)
    if S.chord
        ca, cb = S.seg
        d = ca - cb
        S.c = ca - clock.t * d
        S.omc = (ComplexF64(1.0) - ca) + clock.t * d
        S.dc = cb - ca
    else
        S.c = ComplexF64(1.0 - clock.t)
        S.omc = ComplexF64(clock.t)
        S.dc = ComplexF64(-1.0)
    end
    return S
end

"""Compute `(c, 1 - c, dc)` in scalar type `E` for chord segment `S` at parameter position `at`."""
@inline function chord_parameters(::Type{E}, S::ChordSegment, at::StartTime) where {E}
    tR = convert(real(E), at.t)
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

@inline function chord_parameters(::Type{E}, S::ChordSegment, r::Float64) where {E}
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

@inline function chord_parameters(::Type{E}, S::ChordSegment, at) where {E}
    at isa Real && return chord_parameters(E, S, Float64(at))
    return (convert(E, S.c), convert(E, S.omc), convert(E, S.dc))
end

# Multi-precision evaluation & Taylor hooks.
# Custom homotopies that override `make_extended_aux(::Type{E}, H)` must also
# override `extended_aux_type(::Type{E}, ::Type{typeof(H)})` to return the
# exact concrete type produced by `make_extended_aux`, because `Tracker` stores
# extended buffers parameterized by `extended_aux_type`.
homotopy_is_linear_t(::AbstractSolverHomotopy) = true
homotopy_param_dim(::AbstractSolverHomotopy) = 0
extended_aux_type(::Type{E}, ::Type{<:AbstractSolverHomotopy}) where {E} = Nothing
make_extended_aux(::Type{E}, ::AbstractSolverHomotopy) where {E} = nothing
function homotopy_eval_and_jac! end
function homotopy_eval! end
function homotopy_prepare_taylor! end
function homotopy_taylor! end

@inline _tracking_taylor!(u, order::Val{K}, H, S, tx, at) where {K} =
    homotopy_taylor!(u, order, H, S, tx, at, nothing; incremental = K > 1)

# Protocol-safe reuse-at wrappers (default to full evaluation for custom homotopies;
# specialized for `ParameterHomotopy` to reuse cached `B.p`/`S.pt` at unchanged `at`).
"""Return `true` if `H` supports reusing cached evaluations when tracking at an unchanged `at`."""
@inline has_reuse_homotopy_eval(::AbstractSolverHomotopy) = false
@inline _homotopy_eval_and_jac!(u, U, H::AbstractSolverHomotopy, S, x, at, B, ::Bool) =
    homotopy_eval_and_jac!(u, U, H, S, x, at, B)
@inline _homotopy_prepare_taylor!(H::AbstractSolverHomotopy, S, at, B, ::Bool) =
    homotopy_prepare_taylor!(H, S, at, B)

# Target (c = 0), boundary slice (c = r_e), LU & projective chart hooks
homotopy_lu(::AbstractSolverHomotopy, n::Integer) = SolverLU(SplitLU(Int(n)))
homotopy_lu(H::AbstractSolverHomotopy, m::Integer, n::Integer) =
    Int(m) > Int(n) ? SolverLU(SplitQR(Int(m), Int(n))) : homotopy_lu(H, n)
function target_system_and_params end
slice_system_and_params(H::AbstractSolverHomotopy, r_e::Real) = target_system_and_params(H)
slice_params_ext(H::AbstractSolverHomotopy, r_e::Real) = last(slice_system_and_params(H, r_e))
function homotopy_params_and_deriv!(
        p_out::Vector{ComplexF64}, dp_dc::Vector{ComplexF64},
        H::AbstractSolverHomotopy, ::Float64
    )
    _, q = target_system_and_params(H)
    q === nothing || copyto!(p_out, q)
    fill!(dp_dc, zero(ComplexF64))
    return nothing
end
# Per-path active state hooks (used by multi-cell ToricHomotopy; no-op elsewhere)
@inline set_active_path!(::AbstractSolverHomotopy, ::Int) = nothing
@inline set_active_start!(::AbstractSolverHomotopy, ::Any) = nothing

chart_source_system(::AbstractSolverHomotopy) = nothing
chart_homotopy(::AbstractSolverHomotopy, spec, F_chart) = nothing
function homotopy_chart_spec end

# 8-wide SIMD batch tracking hooks
can_batch_track(::AbstractSolverHomotopy, ::Any) = false
allow_batch_schur(::AbstractSolverHomotopy) = true
batch_eval_target(::AbstractSolverHomotopy) = nothing
batch_scaling(::AbstractSolverHomotopy) = nothing
batch_param_dim(H::AbstractSolverHomotopy) = homotopy_param_dim(H)
function init_batch_homotopy! end
function set_batch_chord! end
function pack_batch_homotopy! end
function batch_eval_and_jac! end
function batch_taylor! end
