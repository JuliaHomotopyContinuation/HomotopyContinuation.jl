# First-class `AbstractHomotopy` adapter around `ModelKit.InterpretedHomotopy`.
#
# Implements the generic-`E` chord kernels (`homotopy_eval_and_jac_t!`, `homotopy_eval_t!`,
# `homotopy_taylor_t!`, `make_homotopy_work`) once over `E ∈ {ComplexF64, ComplexDF64,
# ComplexQD, ComplexVec{2}, ComplexVec{4}, ComplexVec{8}}`, automatically inheriting
# zero-allocation scalar F64/DD/QD tracking, mixed-precision DD residual polish, 2/4/8-wide
# SIMD batch tracking with packed chord Newton, projective charts, and `:full` Krawczyk
# certification without re-interpreting the homotopy into a `ParameterHomotopy`.

"""
    InterpretedHomotopyWrapper(H::ModelKit.InterpretedHomotopy; parameters = nothing)
    InterpretedHomotopyWrapper(H::ModelKit.Homotopy; parameters = nothing)

First-class [`AbstractHomotopy`](@ref) wrapper around a symbolic `ModelKit.Homotopy`
or compiled `ModelKit.InterpretedHomotopy`. Evaluates directly on `H`'s compiled tapes
across `ComplexF64`, `ComplexDF64`, `ComplexQD`, and `ComplexVec{2,4,8}`.
"""
struct InterpretedHomotopyWrapper <: AbstractHomotopy
    H::ModelKit.InterpretedHomotopy
    p_f64::Union{Nothing, Vector{ComplexF64}}
    F_target::ModelKit.InterpretedSystem
    q_target::Vector{ComplexF64}
end

function InterpretedHomotopyWrapper(
        H::ModelKit.InterpretedHomotopy;
        parameters::Union{Nothing, AbstractVector} = nothing
    )
    h_sym = H.homotopy
    np = length(h_sym.parameters)
    p_vec = if parameters === nothing || isempty(parameters)
        np == 0 || throw(DimensionMismatch("expected $np parameters, got 0"))
        nothing
    else
        length(parameters) == np || throw(
            DimensionMismatch(
                "expected $np parameters, got $(length(parameters))"
            )
        )
        ComplexF64[ComplexF64(v) for v in parameters]
    end
    F_sys = ModelKit.System(
        h_sym.expressions, h_sym.variables,
        [h_sym.t; h_sym.parameters]; defs = h_sym.defs
    )
    F_target = ModelKit.InterpretedSystem(F_sys)
    q_target = p_vec === nothing ? ComplexF64[0.0] : ComplexF64[0.0; p_vec]
    return InterpretedHomotopyWrapper(H, p_vec, F_target, q_target)
end

InterpretedHomotopyWrapper(H::ModelKit.Homotopy; parameters = nothing) =
    InterpretedHomotopyWrapper(ModelKit.InterpretedHomotopy(H); parameters)

Base.show(io::IO, W::InterpretedHomotopyWrapper) =
    print(io, "InterpretedHomotopyWrapper(", size(W.H, 1), " equations, ", size(W.H, 2), " variables)")

Base.size(W::InterpretedHomotopyWrapper) = size(W.H)
@inline _has_chord_kernel(::Type{<:InterpretedHomotopyWrapper}) = true
@inline _static_linear_t(::Type{<:InterpretedHomotopyWrapper}) = Val(false)
@inline _static_reuse_eval(::Type{<:InterpretedHomotopyWrapper}) = Val(true)
@inline _static_has_eval_res(::Type{<:InterpretedHomotopyWrapper}) = Val(true)
@inline _static_has_batch_eval_t(::Type{<:InterpretedHomotopyWrapper}) = Val(true)
@inline _segment_type_hint(::Type{<:InterpretedHomotopyWrapper}) = ChordSegment
homotopy_is_linear_t(::InterpretedHomotopyWrapper) = false
homotopy_param_dim(::InterpretedHomotopyWrapper) = 0
can_reverse(::InterpretedHomotopyWrapper) = false
supports_complex_detours(::InterpretedHomotopyWrapper) = true
allow_batch_schur(::InterpretedHomotopyWrapper) = false
batch_eval_target(W::InterpretedHomotopyWrapper) = W.H

function worker_homotopy(W::InterpretedHomotopyWrapper)
    return InterpretedHomotopyWrapper(
        ModelKit.InterpretedHomotopy(W.H.homotopy),
        W.p_f64, worker_system(W.F_target), W.q_target
    )
end

@inline function make_homotopy_work(::Type{E}, W::InterpretedHomotopyWrapper) where {E}
    p = W.p_f64
    p === nothing && return nothing
    return E === ComplexF64 ? p : E[convert(E, v) for v in p]
end
@inline homotopy_work_type(::Type{E}, ::Type{InterpretedHomotopyWrapper}) where {E} =
    Union{Nothing, Vector{E}}

# Tier-1 generic-`E` kernels (shared across ComplexF64, ComplexDF64, ComplexQD, ComplexVec{2,4,8})
@inline function homotopy_eval_and_jac_t!(
        u::Vector{E}, U::Matrix{E},
        W::InterpretedHomotopyWrapper, x::AbstractVector, c::E, ::E, p
    ) where {E}
    ModelKit.evaluate_and_jacobian!(u, U, W.H, x, c, p)
    return nothing
end

@inline function homotopy_eval_t!(
        u::Vector{E}, W::InterpretedHomotopyWrapper,
        x::AbstractVector, c::E, ::E, p
    ) where {E}
    ModelKit.evaluate!(u, W.H, x, c, p)
    return nothing
end

@inline function homotopy_taylor_t!(
        u::Vector{E}, ::Val{K}, W::InterpretedHomotopyWrapper,
        tx, c::E, ::E, dc::E, p, incremental::Bool
    ) where {K, E}
    ModelKit.taylor!(u, Val(K), W.H, tx, (c, dc), p, incremental, true)
    return nothing
end
@inline homotopy_taylor_t!(
    u::Vector{E}, V::Val{K}, W::InterpretedHomotopyWrapper,
    tx, c::E, omc::E, dc::E, p; incremental::Bool = false
) where {K, E} = homotopy_taylor_t!(u, V, W, tx, c, omc, dc, p, incremental)

# Target system, boundary slice, and projective chart hooks
target_system_and_params(W::InterpretedHomotopyWrapper) = (W.F_target, W.q_target)
function slice_system_and_params(W::InterpretedHomotopyWrapper, r_e::Real)
    q = W.p_f64 === nothing ? ComplexF64[Float64(r_e)] : ComplexF64[Float64(r_e); W.p_f64]
    return (W.F_target, q)
end
function slice_params_ext(W::InterpretedHomotopyWrapper, r_e::Real)
    return W.p_f64 === nothing ? ComplexDF64[ComplexDF64(r_e)] :
        ComplexDF64[ComplexDF64(r_e); ComplexDF64.(W.p_f64)]
end
function chart_source_system(W::InterpretedHomotopyWrapper)
    return ModelKit.analyze_system(W.F_target.system).is_polynomial ? W.F_target.system : nothing
end
function chart_homotopy(
        W::InterpretedHomotopyWrapper, ::ChartSpec,
        F_chart::ModelKit.InterpretedSystem
    )
    csys = F_chart.system
    ps = ModelKit.parameters(csys)
    isempty(ps) && return nothing
    H_mk = ModelKit.Homotopy(
        ModelKit.expressions(csys), ModelKit.variables(csys),
        ps[1], ps[2:end]; defs = ModelKit.definitions(csys)
    )
    return InterpretedHomotopyWrapper(
        ModelKit.InterpretedHomotopy(H_mk), W.p_f64,
        F_chart, W.q_target
    )
end

@static if !WASM_BUILD
    @noinline _wrap_interpreted_homotopy(H::ModelKit.InterpretedHomotopy)::OpaqueHomotopy =
        OpaqueHomotopy(InterpretedHomotopyWrapper(H))
    @inline solver_homotopy(H::ModelKit.InterpretedHomotopy)::OpaqueHomotopy =
        @cold _wrap_interpreted_homotopy(H)::OpaqueHomotopy
end
