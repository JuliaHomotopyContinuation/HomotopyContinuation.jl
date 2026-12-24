using FunctionWrappers: FunctionWrapper

"""
    AnonymousHomotopy(H::AbstractSolverHomotopy)

Use the same scalar tracker for different custom solver homotopies. Each
concrete type compiles its own evaluation callbacks, including the Taylor
coefficients. The path tracker sees one homotopy type and one segment type.
A worker owns its segment and callbacks. The extended precision callbacks
are built on first use.

Use `Tracker(AnonymousHomotopy(H))` for repeated experiments with custom
types. Built-in homotopies already share a tracker and can use SIMD batches.
"""
mutable struct AnonymousHomotopy <: AbstractSolverHomotopy
    # Keep one stable object across the unspecialized path entry points.
    # An immutable wrapper is boxed twice per path.
    const inner::AbstractSolverHomotopy
    const dims::Tuple{Int,Int}
    const linear::Bool
    const np::Int
end

AnonymousHomotopy(H::AbstractSolverHomotopy) =
    AnonymousHomotopy(H, size(H), homotopy_is_linear_t(H), homotopy_param_dim(H))
AnonymousHomotopy(H::AnonymousHomotopy) = H
Base.size(H::AnonymousHomotopy) = H.dims
Base.show(io::IO, H::AnonymousHomotopy) =
    print(io, "AnonymousHomotopy(", size(H, 1), " equations, ", size(H, 2), " variables)")
homotopy_is_linear_t(H::AnonymousHomotopy) = H.linear
homotopy_param_dim(H::AnonymousHomotopy) = H.np
has_worker_homotopy(H::AnonymousHomotopy) = has_worker_homotopy(H.inner)
worker_homotopy(H::AnonymousHomotopy) = AnonymousHomotopy(worker_homotopy(H.inner))
supports_complex_detours(H::AnonymousHomotopy) = supports_complex_detours(H.inner)
target_system_and_params(H::AnonymousHomotopy) = target_system_and_params(H.inner)
slice_system_and_params(H::AnonymousHomotopy, r::Real) = slice_system_and_params(H.inner, r)
slice_params_ext(H::AnonymousHomotopy, r::Real) = slice_params_ext(H.inner, r)
make_extended_aux(::Type{E}, H::AnonymousHomotopy) where {E} = make_extended_aux(E, H.inner)
_extended_log_ratios(::Type{E}, H::AnonymousHomotopy) where {E} = _extended_log_ratios(E, H.inner)
set_active_start!(H::AnonymousHomotopy, x) = set_active_start!(H.inner, x)
set_active_path!(H::AnonymousHomotopy, i::Int) = set_active_path!(H.inner, i)
homotopy_params_and_deriv!(p::Vector{ComplexF64}, dp::Vector{ComplexF64}, H::AnonymousHomotopy, c::Float64) =
    homotopy_params_and_deriv!(p, dp, H.inner, c)
chart_source_system(H::AnonymousHomotopy) = chart_source_system(H.inner)
function chart_homotopy(H::AnonymousHomotopy, spec, F)
    chart = chart_homotopy(H.inner, spec, F)
    isnothing(chart) ? nothing : AnonymousHomotopy(chart)
end
homotopy_chart_spec(H::AnonymousHomotopy, x::AbstractVector{ComplexF64}, σ::Vector{Float64}; kwargs...) =
    homotopy_chart_spec(H.inner, x, σ; kwargs...)

# Preserve the small displacement from the start. Converting StartTime to
# 1 - t here would lose information on the extended precision rungs.
struct _CallbackTime
    value::Float64
    start::Bool
end
_CallbackTime(t::Float64) = _CallbackTime(t, false)
_CallbackTime(t::StartTime) = _CallbackTime(t.t, true)
_clock(t::_CallbackTime) = t.start ? StartTime(t.value) : t.value

const _ResidualCall{E,B} = FunctionWrapper{Bool,Tuple{Vector{E},Vector{E},_CallbackTime,B}}
const _TaylorCall{E,B} = FunctionWrapper{Nothing,Tuple{Vector{E},Matrix{E},_CallbackTime,B,Bool}}
struct _ScalarCalls{E,B}
    jac::FunctionWrapper{Nothing,Tuple{Vector{E},Matrix{E},Vector{E},_CallbackTime,B}}
    residual::_ResidualCall{E,B}
    prepare::FunctionWrapper{Nothing,Tuple{_CallbackTime,B}}
    taylor::NTuple{3,_TaylorCall{E,B}}
end

# A custom homotopy can omit the residual-only method. In that case the
# corrector must request a full Newton step, as in the direct protocol.
function _residual_call(::Type{E}, ::Type{B}, H, S) where {E,B}
    _ResidualCall{E,B}((u, x, at, buf) -> _chord_residual!(u, H, S, x, _clock(at), buf, false))
end
function _scalar_calls(::Type{E}, ::Type{B}, H, S) where {E,B}
    jac = (u, U, x, at, buf) -> homotopy_eval_and_jac!(u, U, H, S, x, _clock(at), buf)
    prep = (at, buf) -> homotopy_prepare_taylor!(H, S, _clock(at), buf)
    taylor = ntuple(Val(3)) do k
        _taylor_call(E, B, H, S, Val(k), Val(homotopy_is_linear_t(H) ? k : 4))
    end
    _ScalarCalls{E,B}(jac, _residual_call(E, B, H, S), prep, taylor)
end
function _taylor_call(::Type{E}, ::Type{B}, H, S, order::Val, ::Val{N}) where {E,B,N}
    _TaylorCall{E,B}((u, X, at, buf, inc) -> homotopy_taylor!(u, order, H, S,
        ModelKit.TaylorVector{N,E}(X), _clock(at), buf; incremental = inc))
end

const _DDBuffer = Extended{ComplexDF64,SolverDDLA}
mutable struct _AnonymousSegment
    seg::Tuple{ComplexF64,ComplexF64}
    const inner::Any
    const reset::FunctionWrapper{Nothing,Tuple{ComplexF64,ComplexF64}}
    const f64::_ScalarCalls{ComplexF64,Nothing}
    mixed::Union{Nothing,_ResidualCall{ComplexDF64,DDResidualBuf}}
    dd::Union{Nothing,_ScalarCalls{ComplexDF64,_DDBuffer}}
    qd::Union{Nothing,_ScalarCalls{ComplexQD,_QDBuffer}}
end

make_segment(H::AnonymousHomotopy) = _anonymous_segment(H.inner)
function _anonymous_segment(H)
    S = make_segment(H)
    reset = (a, b) -> set_segment!(S, H, a, b)
    _AnonymousSegment(segment_endpoints(S), S, reset,
        _scalar_calls(ComplexF64, Nothing, H, S), nothing, nothing, nothing)
end
function set_segment!(S::_AnonymousSegment, ::AnonymousHomotopy, a::Number, b::Number)
    S.reset(ComplexF64(a), ComplexF64(b))
    S.seg = (ComplexF64(a), ComplexF64(b))
    S
end

set_remaining!(S::_AnonymousSegment, H::AnonymousHomotopy, at) =
    (set_remaining!(S.inner, H.inner, at); S)

_anon_calls(S, H, ::Nothing) = S.f64
function _anon_calls(S, H, ::_DDBuffer)
    isnothing(S.dd) && (S.dd = _scalar_calls(ComplexDF64, _DDBuffer, H.inner, S.inner))
    S.dd::_ScalarCalls{ComplexDF64,_DDBuffer}
end
function _anon_calls(S, H, ::_QDBuffer)
    isnothing(S.qd) && (S.qd = _scalar_calls(ComplexQD, _QDBuffer, H.inner, S.inner))
    S.qd::_ScalarCalls{ComplexQD,_QDBuffer}
end
_anon_residual(S, H, B) = _anon_calls(S, H, B).residual
function _anon_residual(S, H, ::DDResidualBuf)
    isnothing(S.mixed) && (S.mixed = _residual_call(ComplexDF64, DDResidualBuf, H.inner, S.inner))
    S.mixed::_ResidualCall{ComplexDF64,DDResidualBuf}
end

homotopy_eval_and_jac!(u, U, H::AnonymousHomotopy, S, x, at, B) =
    _anon_calls(S, H, B).jac(u, U, x, _CallbackTime(at), B)
_chord_residual!(u, H::AnonymousHomotopy, S, x, at, B, ::Bool) =
    _anon_residual(S, H, B)(u, x, _CallbackTime(at), B)
function homotopy_eval!(u, H::AnonymousHomotopy, S, x, at, B)
    _chord_residual!(u, H, S, x, at, B, false) ||
        throw(ArgumentError("the custom homotopy needs a residual method for this precision"))
    nothing
end
homotopy_prepare_taylor!(H::AnonymousHomotopy, S, at, B) =
    _anon_calls(S, H, B).prepare(_CallbackTime(at), B)
homotopy_taylor!(u, ::Val{K}, H::AnonymousHomotopy, S, tx, at, B; incremental = false) where {K} =
    _anon_calls(S, H, B).taylor[K](u, tx.data, _CallbackTime(at), B, incremental)
