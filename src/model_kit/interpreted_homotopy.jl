export InterpretedHomotopy

"""
    InterpretedHomotopy(H::Homotopy)

An `AbstractHomotopy` which automatically generates a program for the
fast evaluation of `H` and its Jacobian.
"""
mutable struct InterpretedHomotopy <: AbstractHomotopy
    homotopy::Homotopy
    cache::TapeCache
end

InterpretedHomotopy(H::Homotopy) = InterpretedHomotopy(
    H, TapeCache(interpreter(ComplexF64, H), jacobian_interpreter(ComplexF64, H))
)

# Shared metadata & forwarding for InterpretedSystem and InterpretedHomotopy
const _Interpreted = Union{InterpretedSystem, InterpretedHomotopy}
@inline _raw_sym(F::InterpretedSystem) = F.system
@inline _raw_sym(H::InterpretedHomotopy) = H.homotopy

function Base.getproperty(F::_Interpreted, s::Symbol)
    s === :eval_ComplexF64 && return getfield(F, :cache).f64.eval
    s === :jac_ComplexF64 && return getfield(F, :cache).f64.jac
    return getfield(F, s)
end
Base.size(F::_Interpreted) = size(_raw_sym(F))
variables(F::_Interpreted) = variables(_raw_sym(F))
parameters(F::_Interpreted) = parameters(_raw_sym(F))
variable_groups(F::_Interpreted) = variable_groups(_raw_sym(F))
Base.:(==)(F::InterpretedSystem, G::InterpretedSystem) = F.system == G.system
Base.:(==)(H::InterpretedHomotopy, G::InterpretedHomotopy) = H.homotopy == G.homotopy
Base.show(io::IO, F::_Interpreted) = (print(io, "Interpreted: "); show(io, _raw_sym(F)))
DirectionalEvaluator{T}(F::_Interpreted; kwargs...) where {T} = DirectionalEvaluator{T}(_raw_sym(F); kwargs...)

(H::InterpretedHomotopy)(x, t, p = nothing) = H.homotopy(x, t, p)
evaluate!(u, H::InterpretedHomotopy, x, t, p = nothing) =
    execute!(u, tapes(H.cache, x, t, p).eval, x, t, p)
evaluate_and_jacobian!(u, U, H::InterpretedHomotopy, x, t, p = nothing) =
    (execute!(u, U, tapes(H.cache, x, t, p).jac, x, t, p); nothing)
jacobian!(U, H::InterpretedHomotopy, x, t, p = nothing) =
    (execute!(nothing, U, tapes(H.cache, x, t, p).jac, x, t, p); U)

function jvp!(
        u::Union{Nothing, AbstractVector}, V::AbstractVecOrMat, H::InterpretedHomotopy,
        x::AbstractVector, Q::AbstractVecOrMat, t, p::Union{Nothing, AbstractVector} = nothing
    )
    tp = tapes(H.cache, x, Q, t, p)
    return execute_jvp!(u, V, tp.eval, ad_workspace(tp), x, Q, t, p)
end
function vjp!(
        u::Union{Nothing, AbstractVector}, W::AbstractVecOrMat, H::InterpretedHomotopy,
        x::AbstractVector, A::AbstractVecOrMat, t, p::Union{Nothing, AbstractVector} = nothing
    )
    tp = tapes(H.cache, x, A, t, p)
    return execute_vjp!(u, W, tp.eval, ad_workspace(tp), x, A, t, p)
end

@inline _normalize_t_jet(t::Union{Number, ComplexVec}) = (t, one(t))
@inline _normalize_t_jet(t::Tuple{T, Vararg{T, N}}) where {N, T} = t
@inline _normalize_t_jet(t::Tuple) = promote(t...)
@inline _normalize_t_jet(t::TruncatedTaylorSeries) = t

@inline _coerce_t_jet(::Type{T}, t::Tuple{A, B}) where {T <: ComplexVec, A, B} =
    (convert(T, t[1]), convert(T, t[2]))
@inline _coerce_t_jet(::Type, t) = t

function taylor!(
        u::AbstractVector, Order::Val{M}, H::InterpretedHomotopy, x, t_,
        p::Union{Nothing, AbstractVector},
        incremental::Bool, assign_highest_order_only::Bool
    ) where {M}
    tt = taylor_tape(tapes(H.cache, x, t_, p))
    execute_taylor!(
        u, Order, tt, x, _coerce_t_jet(eltype(tapes(H.cache, x, t_, p).eval.tape), _normalize_t_jet(t_)), p,
        incremental, assign_highest_order_only
    )
    return u
end
@inline function taylor!(
        u::AbstractVector, Order::Val{M}, H::InterpretedHomotopy, x, t_,
        p::Union{Nothing, AbstractVector} = nothing;
        incremental::Bool = false, assign_highest_order_only::Bool = u isa Vector
    ) where {M}
    return taylor!(u, Order, H, x, t_, p, incremental, assign_highest_order_only)
end

# Acb precision-adjusted evaluation
function evaluate!(
        u::AbstractArray{<:AcbLike}, H::InterpretedHomotopy, x::AbstractArray{<:AcbLike}, t, p = nothing;
        prec = max(precision(first(u)), precision(first(x)))
    )
    I = setprecision!(tapes(H.cache, AcbRefVector).eval, prec)
    return execute!(u, I, x, t, p)
end
function evaluate_and_jacobian!(
        u, U, H::InterpretedHomotopy, x::AbstractArray{<:AcbLike}, t, p = nothing;
        prec = max(precision(first(u)), precision(first(U)), precision(first(x)))
    )
    I = setprecision!(tapes(H.cache, AcbRefVector).jac, prec)
    execute!(u, U, I, x, t, p)
    return nothing
end
function jacobian!(
        U, H::InterpretedHomotopy, x::AbstractArray{<:AcbLike}, t, p = nothing;
        prec = max(precision(first(U)), precision(first(x)))
    )
    I = setprecision!(tapes(H.cache, AcbRefVector).jac, prec)
    execute!(nothing, U, I, x, t, p)
    return U
end
function (H::InterpretedHomotopy)(x::AbstractArray{<:AcbLike}, t, p = nothing)
    u = Arblib.AcbVector(first(size(H)); prec = precision(first(x)))
    return evaluate!(u, H, x, t, p)
end
(H::Homotopy)(x::AbstractVector{<:AcbLike}, t, p::Nothing = nothing) = InterpretedHomotopy(H)(x, t, p)
(H::Homotopy)(x::AbstractVector{<:AcbLike}, t, p::AbstractVector) = InterpretedHomotopy(H)(x, t, p)
(H::Homotopy)(x::AbstractMatrix{<:AcbLike}, t, p = nothing) = InterpretedHomotopy(H)(x, t, p)

# Route BigFloat / Complex{BigFloat} evaluation through the compiled AcbRefVector tape.
function evaluate!(
        u::AbstractArray{Complex{BigFloat}}, H::InterpretedHomotopy,
        x::AbstractArray{<:BigFloatLike}, t, p = nothing; prec = _bf_acb_prec(x)
    )
    I = setprecision!(tapes(H.cache, AcbRefVector).eval, prec)
    return execute!(u, I, x, t, p)
end
function evaluate_and_jacobian!(
        u::Union{Nothing, AbstractArray{Complex{BigFloat}}},
        U::AbstractArray{Complex{BigFloat}}, H::InterpretedHomotopy,
        x::AbstractArray{<:BigFloatLike}, t, p = nothing; prec = _bf_acb_prec(x)
    )
    I = setprecision!(tapes(H.cache, AcbRefVector).jac, prec)
    execute!(u, U, I, x, t, p)
    return nothing
end
function jacobian!(
        U::AbstractArray{Complex{BigFloat}}, H::InterpretedHomotopy,
        x::AbstractArray{<:BigFloatLike}, t, p = nothing; prec = _bf_acb_prec(x)
    )
    I = setprecision!(tapes(H.cache, AcbRefVector).jac, prec)
    execute!(nothing, U, I, x, t, p)
    return U
end
function (H::InterpretedHomotopy)(x::AbstractArray{<:BigFloatLike}, t, p = nothing)
    u = Vector{Complex{BigFloat}}(undef, first(size(H)))
    return evaluate!(u, H, x, t, p)
end
