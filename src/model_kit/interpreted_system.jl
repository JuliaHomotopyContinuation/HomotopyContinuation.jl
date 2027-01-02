export InterpretedSystem

#################
## Tape caches ##
#################

mutable struct Tapes{V <: AbstractVector, E}
    eval::Interpreter{V}
    @static if WASM_BUILD
        jac::Union{Nothing, Interpreter{V}}
    else
        jac::Interpreter{V}
    end
    taylor::Union{Nothing, TaylorTape{E}}
    ad::Union{Nothing, DirectionalADWorkspace{E}}
    arc::Union{Nothing, ArcPredictor{E}}
end
Tapes(eval::Interpreter{V}, jac::Union{Nothing, Interpreter{V}}) where {V} =
    Tapes{V, eltype(V)}(eval, jac, nothing, nothing, nothing)

function taylor_tape(T::Tapes{V, E}) where {V, E}
    tape = T.taylor
    return tape === nothing ? (T.taylor = TaylorTape{E}(T.eval.sequence)) : tape
end
function ad_workspace(T::Tapes{V, E}) where {V, E}
    ws = T.ad
    return ws === nothing ? (T.ad = DirectionalADWorkspace{E}(T.eval.sequence)) : ws
end

# Only used for the predictor passes K = 1, 2, 3 in sequence. Full-series
# requests and non-polynomial paths keep the standard Taylor tape.
function _arc_predict!(
        u::Vector{T}, t::Tapes{Vector{T}, T}, order::Val{K},
        x::TaylorVector{L, T}, p::TaylorVector{4, T}
    ) where {T, K, L}
    1 <= K <= 3 && L >= K || throw(ArgumentError("invalid predictor order"))
    a = t.arc
    if a === nothing
        a = t.arc = ArcPredictor{T}(t.eval.sequence)
    end
    seq = a.sequence
    tape = a.tape
    _check_taylor_bounds(u, seq, x, p)
    @inbounds for (i, j) in enumerate(seq.variables_range)
        tape[K, j] = x.data[K, i]
        tape[K + 1, j] = L > K ? x.data[K + 1, i] : zero(T)
    end
    # On a curved path the parameter series stays fixed for all three
    # passes. Load it once in column order. A TaylorVector can also wrap a
    # taller matrix, in which case consecutive columns have a larger stride.
    if K == 1 && !isempty(seq.parameters_range)
        if size(p.data, 1) == 4
            copyto!(
                tape, 4 * (first(seq.parameters_range) - 1) + 1,
                p.data, 1, 4 * length(seq.parameters_range)
            )
        else
            @inbounds for (i, j) in enumerate(seq.parameters_range), l in 1:4
                tape[l, j] = p.data[l, i]
            end
        end
    end
    scalar_end = last(seq.constants_range)
    _execute_taylor_pair!(tape, a.full, order, scalar_end, false)
    _execute_taylor_pair!(tape, a.high, order, scalar_end, true)
    @inbounds for (i, j) in enumerate(a.outputs)
        u[i] = j == 0 ? zero(T) : tape[K + 1, j]
    end
    return nothing
end

mutable struct TapeCache
    f64::Tapes{Vector{ComplexF64}, ComplexF64}
    dd::Tapes{Vector{ComplexDF64}, ComplexDF64}
    qd::Union{Nothing, Tapes{Vector{ComplexQD}, ComplexQD}}
    simd2::Union{Nothing, Tapes{Vector{ComplexVec2}, ComplexVec2}}
    simd4::Union{Nothing, Tapes{Vector{ComplexVec4}, ComplexVec4}}
    simd8::Union{Nothing, Tapes{Vector{ComplexVec8}, ComplexVec8}}
    predictor_plan::Union{Nothing, _PredictorPlan}
    predictor2::Union{Nothing, TaylorTape{ComplexVec2}}
    predictor4::Union{Nothing, TaylorTape{ComplexVec4}}
    predictor::Union{Nothing, TaylorTape{ComplexVec8}}
    arc_predictor_plan::Union{Nothing, _PredictorPlan}
    arc_predictor2::Union{Nothing, TaylorTape{ComplexVec2}}
    arc_predictor4::Union{Nothing, TaylorTape{ComplexVec4}}
    arc_predictor::Union{Nothing, TaylorTape{ComplexVec8}}
    other::Dict{Type, Any}
end
_convert_tapes(V, eval, jac) =
    Tapes(interpreter(V, eval), jac === nothing ? nothing : interpreter(V, jac))
TapeCache(eval::Interpreter{Vector{ComplexF64}}, jac) = TapeCache(
    Tapes(eval, jac), _convert_tapes(ComplexDF64, eval, jac), nothing,
    nothing, nothing, nothing, nothing, nothing, nothing, nothing,
    nothing, nothing, nothing, nothing, Dict{Type, Any}(),
)

build_tapes(C::TapeCache, ::Type{V}) where {V} = _convert_tapes(V, C.f64.eval, C.f64.jac)
tapes(C::TapeCache, ::Type{Vector{ComplexF64}}) = C.f64
tapes(C::TapeCache, ::Type{Vector{ComplexDF64}}) = C.dd
tapes(C::TapeCache, ::Type{Vector{ComplexQD}}) =
    (T = C.qd; T === nothing ? (C.qd = build_tapes(C, Vector{ComplexQD})) : T)
# Allocate only the active widths. The pruned predictor must not replace the
# full Taylor tape, which needs all rows for higher derivatives.
_predictor_tape(C::TapeCache) = _predictor_tape(C, ComplexVec8)
function _new_predictor_tape(C::TapeCache, ::Type{T}) where {T <: _BatchScalar}
    seq = C.f64.eval.sequence
    (seq.is_poly_ops || seq.is_rat_ops) || return TaylorTape{T}(seq)
    plan = C.predictor_plan
    isnothing(plan) && (C.predictor_plan = plan = _predictor_plan(seq))
    return _predictor_tape(seq, T, plan)
end
_arc_predictor_tape(C::TapeCache) = _arc_predictor_tape(C, ComplexVec8)
function _new_arc_predictor_tape(C::TapeCache, ::Type{T}) where {T <: _BatchScalar}
    seq = C.f64.eval.sequence
    (seq.is_poly_ops || seq.is_rat_ops) || return TaylorTape{T}(seq)
    plan = C.arc_predictor_plan
    isnothing(plan) && (C.arc_predictor_plan = plan = _predictor_plan(seq; param_deg = 2))
    return _predictor_tape(seq, T, plan)
end
function _warm_predictor_plan!(C::TapeCache; arc::Bool = false)
    seq = C.f64.eval.sequence
    (seq.is_poly_ops || seq.is_rat_ops) || return nothing
    isnothing(C.predictor_plan) && (C.predictor_plan = _predictor_plan(seq))
    if arc && isnothing(C.arc_predictor_plan)
        C.arc_predictor_plan = _predictor_plan(seq; param_deg = 2)
    end
    return nothing
end

for (T, simd, pred, apred) in (
        (ComplexVec2, :simd2, :predictor2, :arc_predictor2),
        (ComplexVec4, :simd4, :predictor4, :arc_predictor4),
        (ComplexVec8, :simd8, :predictor, :arc_predictor),
    )
    @eval begin
        function _predictor_tape(C::TapeCache, ::Type{$T})
            t = C.$pred
            return t === nothing ? (C.$pred = _new_predictor_tape(C, $T)) : t
        end
        function _arc_predictor_tape(C::TapeCache, ::Type{$T})
            t = C.$apred
            return t === nothing ? (C.$apred = _new_arc_predictor_tape(C, $T)) : t
        end
        function tapes(C::TapeCache, ::Type{Vector{$T}})
            t = C.$simd
            return t === nothing ? (C.$simd = build_tapes(C, Vector{$T})) : t
        end
    end
end
tapes(C::TapeCache, ::Type{V}) where {V} =
    get!(() -> build_tapes(C, V), C.other, V)::Tapes{V, eltype(V)}

const AcbLike = Union{Acb, AcbRef}
const BigFloatLike = Union{BigFloat, Complex{BigFloat}}
_bf_elem_prec(x::AbstractArray{BigFloat}) = isempty(x) ? precision(BigFloat) : precision(first(x))
_bf_elem_prec(x::AbstractArray{Complex{BigFloat}}) =
    isempty(x) ? precision(BigFloat) : max(precision(real(first(x))), precision(imag(first(x))))
_bf_acb_prec(x::AbstractArray{<:BigFloatLike}) = max(precision(BigFloat), _bf_elem_prec(x)) + 64
coefficient_type(::Type{T}) where {T} = T
coefficient_type(::Type{TruncatedTaylorSeries{N, T}}) where {N, T} = T
coefficient_type(::Type{Tuple{T, Vararg{T, N}}}) where {N, T} = T
input_eltype(::Nothing) = ComplexF64
input_eltype(x::Number) = typeof(x)
input_eltype(::ComplexVec{W}) where {W} = ComplexVec{W}
input_eltype(::TruncatedTaylorSeries{N, T}) where {N, T} = T
input_eltype(::Tuple{T, Vararg{T, N}}) where {N, T} = T
@inline input_eltype(x::Tuple) = promote_type(map(input_eltype, x)...)
input_eltype(::AbstractArray{T}) where {T} = coefficient_type(T)
input_eltype(::TaylorVector{N, T}) where {N, T} = T
input_eltype(::LinearAlgebra.UniformScaling{T}) where {T} = T

has_acb() = false
has_acb(T::Type, Ts::Type...) = T <: AcbLike || has_acb(Ts...)
@inline function _tape_vec_type(::Type{T1}) where {T1}
    T1 <: AcbLike && return AcbRefVector
    E = promote_type(ComplexF64, T1)
    isconcretetype(E) || throw(ArgumentError("no evaluation with element type $E"))
    return Vector{E}
end
@inline function _tape_vec_type(::Type{T1}, ::Type{T2}) where {T1, T2}
    (T1 <: AcbLike || T2 <: AcbLike) && return AcbRefVector
    E = promote_type(ComplexF64, T1, T2)
    isconcretetype(E) || throw(ArgumentError("no evaluation with element type $E"))
    return Vector{E}
end
@inline function _tape_vec_type(::Type{T1}, ::Type{T2}, ::Type{T3}) where {T1, T2, T3}
    (T1 <: AcbLike || T2 <: AcbLike || T3 <: AcbLike) && return AcbRefVector
    E = promote_type(ComplexF64, T1, T2, T3)
    isconcretetype(E) || throw(ArgumentError("no evaluation with element type $E"))
    return Vector{E}
end
function tape_vector_type(Ts::Type...)
    has_acb(Ts...) && return AcbRefVector
    E = promote_type(ComplexF64, Ts...)
    isconcretetype(E) || throw(ArgumentError("no evaluation with element type $E"))
    return Vector{E}
end
@inline tape_vector_type(a) = _tape_vec_type(input_eltype(a))
@inline tape_vector_type(a, b) = _tape_vec_type(input_eltype(a), input_eltype(b))
@inline tape_vector_type(a, b, c) = _tape_vec_type(input_eltype(a), input_eltype(b), input_eltype(c))
tape_vector_type(args...) = tape_vector_type(map(input_eltype, args)...)
@inline tapes(C::TapeCache, a) = tapes(C, _tape_vec_type(input_eltype(a)))
@inline tapes(C::TapeCache, a, b) = tapes(C, _tape_vec_type(input_eltype(a), input_eltype(b)))
@inline tapes(C::TapeCache, a, b, c) =
    tapes(C, _tape_vec_type(input_eltype(a), input_eltype(b), input_eltype(c)))
tapes(C::TapeCache, args...) = tapes(C, tape_vector_type(args...))

#######################
## InterpretedSystem ##
#######################

"""
    InterpretedSystem(F::System)

An [`AbstractSystem`](@ref) which automatically generates a program for the
fast evaluation of `F` and its Jacobian. This is useful if `F` is evaluated many times.
Note that `solve` and the other functions construct an `InterpretedSystem` automatically.
"""
mutable struct InterpretedSystem <: AbstractSystem
    @static if WASM_BUILD
        system::Union{System, InstructionSequence}
    else
        system::System
    end
    cache::TapeCache
    certification_system::Union{Nothing, InterpretedSystem}
    InterpretedSystem(F::System, C::TapeCache) = new(F, C, nothing)
    @static if WASM_BUILD
        InterpretedSystem(C::TapeCache) = new(C.f64.eval.sequence, C, nothing)
    end
end

struct _InterpretedProgram
    eval_seq::InstructionSequence
    eval_fused::Union{Nothing, _FusedProgram}
    jac_seq::InstructionSequence
    jac_fused::Union{Nothing, _FusedProgram}
    variables::Vector{Symbol}
    parameters::Vector{Symbol}
end

function _cached_interpreted_program(F::System, optimize::Bool, exact::Bool = true)::_InterpretedProgram
    key = exact ?
        (optimize ? :_interpreted_program_opt : :_interpreted_program_raw) :
        (optimize ? :_interpreted_program_opt_inexact : :_interpreted_program_raw_inexact)
    return lock(F._cache_lock) do
        cached = get(F.solver_cache, key, nothing)
        cached isa _InterpretedProgram && return cached
        vars = Symbol.(variables(F))
        params = Symbol.(parameters(F))
        eval_seq, jac_seq = with_arena() do
            G = exact ? _exact_system_for_program(F) : F
            ev = _seq_from_ir(
                G,
                _best_ir_in_arena(
                    expressions(G), variables(G);
                    defs = definitions(G), output_dim = length(G), optimize_products = true
                )
            )
            jc = _seq_from_ir(
                G,
                _best_jacobian_ir_in_arena(
                    expressions(G), variables(G);
                    defs = definitions(G), optimize
                )
            )
            (ev, jc)
        end
        eval_fused = !WASM_BUILD ? _fused_program(eval_seq) : nothing
        jac_fused = !WASM_BUILD ? _fused_program(jac_seq) : nothing
        prog = _InterpretedProgram(eval_seq, eval_fused, jac_seq, jac_fused, vars, params)
        F.solver_cache[key] = prog
        return prog
    end
end

# `optimize = false` builds the program of the Jacobian faster. It can be slightly longer.
# `exact = false` skips upfront literal exactification for throwaway tracking-only systems
# (e.g. random polyhedral start systems); `certification_system` still exactifies on demand.
function InterpretedSystem(F::System; optimize::Bool = true, exact::Bool = true)
    prog = _cached_interpreted_program(F, optimize, exact)
    ev = _interpreter(Vector{ComplexF64}, prog.eval_seq, prog.variables, prog.parameters, prog.eval_fused)
    jac = _interpreter(Vector{ComplexF64}, prog.jac_seq, prog.variables, prog.parameters, prog.jac_fused)
    return InterpretedSystem(F, TapeCache(ev, jac))
end

@static if WASM_BUILD
    InterpretedSystem(seq::InstructionSequence) =
        InterpretedSystem(TapeCache(interpreter(ComplexF64, seq; variables = Symbol[]), nothing))
    Base.size(seq::InstructionSequence) = (seq.output_dim, length(seq.variables_range))
    variables(seq::InstructionSequence) = Base.OneTo(length(seq.variables_range))
    parameters(seq::InstructionSequence) = Base.OneTo(length(seq.parameters_range))
    variable_groups(::InstructionSequence) = nothing
end

(F::InterpretedSystem)(x, p = nothing) = F.system(x, p)
"""
    evaluate!(u, F, x, p = nothing)

Evaluate `F` for variables `x` and parameters `p` and store the result in `u`.
"""
evaluate!(u, F::InterpretedSystem, x, p = nothing) =
    execute!(u, tapes(F.cache, x, p).eval, x, p)
"""
    evaluate_and_jacobian!(u, U, F, x, p = nothing)

Evaluate `F` and its Jacobian for variables `x` and parameters `p` and
store the results in `u` and `U`.
"""
evaluate_and_jacobian!(u, U, F::InterpretedSystem, x, p = nothing) =
    evaluate_and_jacobian!(u, U, tapes(F.cache, x, p), x, p)

function evaluate_and_jacobian!(u, U, tp::Tapes, x, p)
    jac = tp.jac
    if jac === nothing
        params = tp.eval.sequence.parameters_range
        p === nothing ? (isempty(params) || throw(ArgumentError("Missing system parameters"))) :
            checkbounds(p, 1:length(params))
        execute_jvp!(u, U, tp.eval, ad_workspace(tp), x, LinearAlgebra.UniformScaling(one(eltype(tp.eval.tape))), nothing, p)
    else
        execute!(u, U, jac, x, p)
    end
    return nothing
end
"""
    jacobian!(U, F, x, p = nothing)

Evaluate the Jacobian of `F` for variables `x` and parameters `p`
and store the result in `U`.
"""
jacobian!(U, F::InterpretedSystem, x, p = nothing) = (evaluate_and_jacobian!(nothing, U, F, x, p); U)

function jvp!(
        u::Union{Nothing, AbstractVector}, V::AbstractVecOrMat, F::InterpretedSystem,
        x::AbstractVector, Q::Union{AbstractVecOrMat, LinearAlgebra.UniformScaling},
        p::Union{Nothing, AbstractVector} = nothing
    )
    tp = tapes(F.cache, x, Q, p)
    return execute_jvp!(u, V, tp.eval, ad_workspace(tp), x, Q, nothing, p)
end
function vjp!(
        u::Union{Nothing, AbstractVector}, W::AbstractVecOrMat, F::InterpretedSystem,
        x::AbstractVector, A::Union{AbstractVecOrMat, LinearAlgebra.UniformScaling},
        p::Union{Nothing, AbstractVector} = nothing
    )
    tp = tapes(F.cache, x, A, p)
    return execute_vjp!(u, W, tp.eval, ad_workspace(tp), x, A, nothing, p)
end
"""
    taylor!(u, Val(M), F::InterpretedSystem, x, p = nothing)
    taylor!(u, Val(M), H::InterpretedHomotopy, x, t, p = nothing)

Compute the Taylor series up to order `M` of ``F(x,p)`` or ``H(x,t,p)``. If `u` is a vector, only the
coefficient of order `M` is stored. To obtain all coefficients `u` has to be a [`TaylorVector`](@ref).
"""
function taylor!(
        u::Union{Vector{T}, TaylorVector{4, T}}, Order::Val{K}, F::InterpretedSystem,
        x::TaylorVector{K, T}, p::Nothing,
        incremental::Bool, assign_highest_order_only::Bool
    ) where {K, T <: _BatchScalar}
    seq = F.cache.f64.eval.sequence
    if 1 <= K <= 3 && isempty(seq.parameters_range) && (seq.is_poly_ops || seq.is_rat_ops) &&
            (u isa Vector{T} || !assign_highest_order_only)
        return execute_linear_predictor_fast!(u, Order, _predictor_tape(F.cache, T), x, incremental)
    end
    execute_taylor!(
        u, Order, taylor_tape(tapes(F.cache, Vector{T})), x, nothing, p,
        incremental, assign_highest_order_only
    )
    return u
end
function taylor!(
        u::AbstractVector, Order::Val{M}, F::InterpretedSystem, x, p,
        incremental::Bool, assign_highest_order_only::Bool
    ) where {M}
    execute_taylor!(
        u, Order, taylor_tape(tapes(F.cache, x, p)), x, nothing, p,
        incremental, assign_highest_order_only
    )
    return u
end
@inline function taylor!(
        u::AbstractVector, Order::Val{M}, F::InterpretedSystem, x, p = nothing;
        incremental::Bool = false, assign_highest_order_only::Bool = u isa Vector
    ) where {M}
    return taylor!(u, Order, F, x, p, incremental, assign_highest_order_only)
end

# Acb precision-adjusted evaluation
function evaluate!(
        u::AbstractArray{<:AcbLike}, F::InterpretedSystem, x::AbstractArray{<:AcbLike}, p = nothing;
        prec = max(precision(first(u)), precision(first(x)))
    )
    I = setprecision!(tapes(F.cache, AcbRefVector).eval, prec)
    return execute!(u, I, x, p)
end
function evaluate_and_jacobian!(
        u, U, F::InterpretedSystem, x::AbstractArray{<:AcbLike}, p = nothing;
        prec = max(precision(first(u)), precision(first(U)), precision(first(x)))
    )
    I = setprecision!(tapes(F.cache, AcbRefVector).jac, prec)
    execute!(u, U, I, x, p)
    return nothing
end
function jacobian!(
        U, F::InterpretedSystem, x::AbstractArray{<:AcbLike}, p = nothing;
        prec = max(precision(first(U)), precision(first(x)))
    )
    I = setprecision!(tapes(F.cache, AcbRefVector).jac, prec)
    execute!(nothing, U, I, x, p)
    return U
end
function (F::InterpretedSystem)(x::AbstractArray{<:AcbLike}, p = nothing)
    u = Arblib.AcbVector(first(size(F)); prec = precision(first(x)))
    return evaluate!(u, F, x, p)
end
(F::System)(x::AbstractVector{<:AcbLike}, p::Nothing = nothing) = InterpretedSystem(F)(x, p)
(F::System)(x::AbstractVector{<:AcbLike}, p::AbstractVector) = InterpretedSystem(F)(x, p)
(F::System)(x::AbstractMatrix{<:AcbLike}, p = nothing) = InterpretedSystem(F)(x, p)

# Route BigFloat / Complex{BigFloat} evaluation through the compiled AcbRefVector tape
# (+64 guard bits) so BigFloat inputs reuse Arb instead of compiling BigFloat tapes.
function evaluate!(
        u::AbstractArray{Complex{BigFloat}}, F::InterpretedSystem,
        x::AbstractArray{<:BigFloatLike}, p = nothing; prec = _bf_acb_prec(x)
    )
    I = setprecision!(tapes(F.cache, AcbRefVector).eval, prec)
    return execute!(u, I, x, p)
end
function evaluate_and_jacobian!(
        u::Union{Nothing, AbstractArray{Complex{BigFloat}}},
        U::AbstractArray{Complex{BigFloat}}, F::InterpretedSystem,
        x::AbstractArray{<:BigFloatLike}, p = nothing; prec = _bf_acb_prec(x)
    )
    I = setprecision!(tapes(F.cache, AcbRefVector).jac, prec)
    execute!(u, U, I, x, p)
    return nothing
end
function jacobian!(
        U::AbstractArray{Complex{BigFloat}}, F::InterpretedSystem,
        x::AbstractArray{<:BigFloatLike}, p = nothing; prec = _bf_acb_prec(x)
    )
    I = setprecision!(tapes(F.cache, AcbRefVector).jac, prec)
    execute!(nothing, U, I, x, p)
    return U
end
function (F::InterpretedSystem)(x::AbstractArray{<:BigFloatLike}, p = nothing)
    u = Vector{Complex{BigFloat}}(undef, first(size(F)))
    return evaluate!(u, F, x, p)
end

@inline _is_exact_atom(x) = x isa Union{Integer, Rational, AbstractIrrational} ||
    (x isa Complex && _is_exact_atom(real(x)) && _is_exact_atom(imag(x)))

function _has_exact_program(F::InterpretedSystem)::Bool
    all(_is_exact_atom, F.eval_ComplexF64.sequence.constants) || return false
    return F.jac_ComplexF64 === nothing || all(_is_exact_atom, F.jac_ComplexF64.sequence.constants)
end

# Convert every inexact binary-float atom in `F.system` (including `defs`)
# to its exact IEEE binary rational via `exact_system` so symbolic
# differentiation, Horner factoring, and disk/Arb evaluation never round literals.
# Since `InterpretedSystem(F)` compiles exact instruction sequences up front for
# finite systems, this reuses `F.cache` without recompiling Horner/Jacobian IR.
function certification_system(F::InterpretedSystem)
    cached = F.certification_system
    isnothing(cached) || return cached
    @static if WASM_BUILD
        # Wasm builds store concrete ComplexF64 constants without BigInt/Rational{BigInt}.
        return (F.certification_system = F)
    end
    exact_sys = exact_system(F.system)
    if exact_sys === F.system || exact_sys == F.system
        P = F
    elseif _has_exact_program(F)
        P = InterpretedSystem(exact_sys, F.cache)
        P.certification_system = P
    else
        P = InterpretedSystem(exact_sys)
    end
    _has_exact_program(P) || error("inexact constant in certification program")
    return F.certification_system = P
end

# An evaluator for systems that are used for a few paths only. One program with exact
# constants serves for tracking and for certification.
function _quick_evaluator(F::System)
    G = InterpretedSystem(F; optimize = false)
    certification_system(G)
    return G
end

function _with_exact_program(F::System, P::InterpretedSystem)
    P.system == F && return P
    G = InterpretedSystem(F, P.cache)
    G.certification_system = certification_system(P)
    return G
end

"""
    worker_system(F)

Returns a copy of the system `F` which can be used on another thread. The default is `deepcopy`.
For your own system type it can be necessary to define a method of this function. This is the case if the system
uses data that is not copied by `deepcopy`, for example a global buffer or the memory of a C library.
"""
worker_system(F) = deepcopy(F)

# Only the instruction sequences and read-only symbolic metadata can be shared. In
# particular, the Float64 Jacobian/residual and incremental Taylor tapes are writable.
function worker_system(F::InterpretedSystem)
    cache = TapeCache(
        interpreter(ComplexF64, F.eval_ComplexF64),
        interpreter(ComplexF64, F.jac_ComplexF64)
    )
    cache.predictor_plan = F.cache.predictor_plan
    cache.arc_predictor_plan = F.cache.arc_predictor_plan
    worker = InterpretedSystem(F.system, cache)
    # Prepare certification sequences once serially before spawning workers; CertifyCache
    # forks private evaluation tapes from these immutable sequences. Skip eager exactification
    # for throwaway `exact = false` tracking-only systems (e.g. random polyhedral start systems).
    if F.certification_system !== nothing || _has_exact_program(F)
        P = certification_system(F)
        if P === F
            worker.certification_system = worker
        elseif P.eval_ComplexF64.sequence === F.eval_ComplexF64.sequence &&
                P.jac_ComplexF64.sequence === F.jac_ComplexF64.sequence
            w_cert = InterpretedSystem(P.system, cache)
            w_cert.certification_system = w_cert
            worker.certification_system = w_cert
        else
            worker.certification_system = P
        end
    end
    return worker
end
