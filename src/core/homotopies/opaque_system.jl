# Native `@cfunction` vtable and type-erased system handle (`OpaqueSystem`).
#
# Mirrors `OpaqueHomotopy` (`src/core/homotopies/vtable.jl`) for algebraic systems:
# - Every concrete system compiles tiny stateless `@cfunction` trampolines lazily per
#   element type `E ∈ {ComplexF64, ComplexDF64, ComplexQD, ComplexVec{2}, ComplexVec{4},
#   ComplexVec{8}}`, while runtime composition wrappers (`ScaledSystem`, `FixedParamSystem`,
#   `PatchedSystem`, `ComposedSystem`, `LinearBlendHomotopy`, `ParameterHomotopy{OpaqueSystem}`)
#   are concrete, non-parametric structs that compile ONCE total regardless of nesting depth.
# - Pure C-primitive ABI (`Ptr{Cvoid}`, `UInt8`, `Bool`) with explicit `GC.@preserve` on
#   every `ccall` -> 0 B runtime allocation across all scalar and SIMD precisions.
# - Under `WASM_BUILD`, `OpaqueSystem` aliases `ModelKit.InterpretedSystem` with zero
#   `@cfunction` references.

@inline symbolic_system(S::ModelKit.System) = S

@static if WASM_BUILD

    const OpaqueSystem = ModelKit.InterpretedSystem
    @inline opaque_system(S::ModelKit.InterpretedSystem) = S
    @inline opaque_system(S::ModelKit.System) = ModelKit.InterpretedSystem(S)
    @inline unwrap_system(S) = S

else # !WASM_BUILD

    # Per-element-type vtable slot: eager `eval` & `eval_jac`, lazy Taylor tuples for
    # `(Vector{E} vs TaylorVector{4,E}) × (M == K vs M == 4)`.
    mutable struct _SysVTableSlot{E}
        const eval::Ptr{Cvoid}
        const eval_jac::Ptr{Cvoid}
        taylor_vec_lin::NTuple{3, Ptr{Cvoid}}
        taylor_vec_full::NTuple{3, Ptr{Cvoid}}
        taylor_jet_lin::NTuple{3, Ptr{Cvoid}}
        taylor_jet_full::NTuple{3, Ptr{Cvoid}}
    end

    # ---------------------------------------------------------------------------
    # Stateless singleton trampolines (pure `Ptr{Cvoid}` / `UInt8` / `Bool` ABI)
    # ---------------------------------------------------------------------------
    struct _SysEvalTramp{S, E} <: Function end
    function (::_SysEvalTramp{S, E})(
            sp::Ptr{Cvoid}, up::Ptr{Cvoid}, xp::Ptr{Cvoid},
            pp::Ptr{Cvoid}
        )::Cvoid where {S, E}
        s = _unbox_handle(S, sp)
        u = unsafe_pointer_to_objref(up)::Vector{E}
        x = unsafe_pointer_to_objref(xp)::Vector{E}
        if pp == C_NULL
            ModelKit.evaluate!(u, s, x, nothing)
        else
            p = unsafe_pointer_to_objref(pp)::Vector{E}
            ModelKit.evaluate!(u, s, x, p)
        end
        nothing
    end

    struct _SysEvalJacTramp{S, E} <: Function end
    function (::_SysEvalJacTramp{S, E})(
            sp::Ptr{Cvoid}, up::Ptr{Cvoid}, Up::Ptr{Cvoid},
            xp::Ptr{Cvoid}, pp::Ptr{Cvoid}
        )::Cvoid where {S, E}
        s = _unbox_handle(S, sp)
        u = unsafe_pointer_to_objref(up)::Vector{E}
        U = unsafe_pointer_to_objref(Up)::Matrix{E}
        x = unsafe_pointer_to_objref(xp)::Vector{E}
        if pp == C_NULL
            ModelKit.evaluate_and_jacobian!(u, U, s, x, nothing)
        else
            p = unsafe_pointer_to_objref(pp)::Vector{E}
            ModelKit.evaluate_and_jacobian!(u, U, s, x, p)
        end
        nothing
    end

    struct _SysTaylorVecTramp{S, E, K, M} <: Function end
    function (::_SysTaylorVecTramp{S, E, K, M})(
            sp::Ptr{Cvoid}, up::Ptr{Cvoid}, txp::Ptr{Cvoid},
            tpp::Ptr{Cvoid}, tp_kind::UInt8, inc::Bool, high_only::Bool
        )::Cvoid where {S, E, K, M}
        s = _unbox_handle(S, sp)
        u = unsafe_pointer_to_objref(up)::Vector{E}
        tx = ModelKit.TaylorVector{M, E}(unsafe_pointer_to_objref(txp)::Matrix{E})
        if tp_kind == UInt8(0)
            ModelKit.taylor!(u, Val(K), s, tx, nothing; incremental = inc, assign_highest_order_only = high_only)
        elseif tp_kind == UInt8(1)
            p = unsafe_pointer_to_objref(tpp)::Vector{E}
            ModelKit.taylor!(u, Val(K), s, tx, p; incremental = inc, assign_highest_order_only = high_only)
        elseif tp_kind == UInt8(2)
            tp = ModelKit.TaylorVector{2, E}(unsafe_pointer_to_objref(tpp)::Matrix{E})
            ModelKit.taylor!(u, Val(K), s, tx, tp; incremental = inc, assign_highest_order_only = high_only)
        else
            tp = ModelKit.TaylorVector{4, E}(unsafe_pointer_to_objref(tpp)::Matrix{E})
            ModelKit.taylor!(u, Val(K), s, tx, tp; incremental = inc, assign_highest_order_only = high_only)
        end
        nothing
    end

    struct _SysTaylorJetTramp{S, E, K, M} <: Function end
    function (::_SysTaylorJetTramp{S, E, K, M})(
            sp::Ptr{Cvoid}, up::Ptr{Cvoid}, txp::Ptr{Cvoid},
            tpp::Ptr{Cvoid}, tp_kind::UInt8, inc::Bool, high_only::Bool
        )::Cvoid where {S, E, K, M}
        s = _unbox_handle(S, sp)
        u = ModelKit.TaylorVector{4, E}(unsafe_pointer_to_objref(up)::Matrix{E})
        tx = ModelKit.TaylorVector{M, E}(unsafe_pointer_to_objref(txp)::Matrix{E})
        if tp_kind == UInt8(0)
            ModelKit.taylor!(u, Val(K), s, tx, nothing; incremental = inc, assign_highest_order_only = high_only)
        elseif tp_kind == UInt8(1)
            p = unsafe_pointer_to_objref(tpp)::Vector{E}
            ModelKit.taylor!(u, Val(K), s, tx, p; incremental = inc, assign_highest_order_only = high_only)
        elseif tp_kind == UInt8(2)
            tp = ModelKit.TaylorVector{2, E}(unsafe_pointer_to_objref(tpp)::Matrix{E})
            ModelKit.taylor!(u, Val(K), s, tx, tp; incremental = inc, assign_highest_order_only = high_only)
        else
            tp = ModelKit.TaylorVector{4, E}(unsafe_pointer_to_objref(tpp)::Matrix{E})
            ModelKit.taylor!(u, Val(K), s, tx, tp; incremental = inc, assign_highest_order_only = high_only)
        end
        nothing
    end

    @generated function _make_sys_eval_slot(::Type{S}, ::Type{E}) where {S, E}
        quote
            null3 = (C_NULL, C_NULL, C_NULL)
            _SysVTableSlot{E}(
                @cfunction(
                    $(_SysEvalTramp{S, E}()), Cvoid,
                    (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid})
                ),
                @cfunction(
                    $(_SysEvalJacTramp{S, E}()), Cvoid,
                    (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid})
                ),
                null3, null3, null3, null3,
            )
        end
    end

    @generated function _sys_taylor_vec_ptrs(::Type{S}, ::Type{E}, ::Val{LIN}) where {S, E, LIN}
        M1 = LIN ? 1 : 4
        M2 = LIN ? 2 : 4
        M3 = LIN ? 3 : 4
        quote
            (
                @cfunction(
                    $(_SysTaylorVecTramp{S, E, 1, M1}()), Cvoid,
                    (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, UInt8, Bool, Bool)
                ),
                @cfunction(
                    $(_SysTaylorVecTramp{S, E, 2, M2}()), Cvoid,
                    (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, UInt8, Bool, Bool)
                ),
                @cfunction(
                    $(_SysTaylorVecTramp{S, E, 3, M3}()), Cvoid,
                    (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, UInt8, Bool, Bool)
                ),
            )
        end
    end

    @generated function _sys_taylor_jet_ptrs(::Type{S}, ::Type{E}, ::Val{LIN}) where {S, E, LIN}
        M1 = LIN ? 1 : 4
        M2 = LIN ? 2 : 4
        M3 = LIN ? 3 : 4
        quote
            (
                @cfunction(
                    $(_SysTaylorJetTramp{S, E, 1, M1}()), Cvoid,
                    (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, UInt8, Bool, Bool)
                ),
                @cfunction(
                    $(_SysTaylorJetTramp{S, E, 2, M2}()), Cvoid,
                    (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, UInt8, Bool, Bool)
                ),
                @cfunction(
                    $(_SysTaylorJetTramp{S, E, 3, M3}()), Cvoid,
                    (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, UInt8, Bool, Bool)
                ),
            )
        end
    end

    @doc """
        OpaqueSystem(F)

    Type-erased wrapper around any numerical system implementing `ModelKit.evaluate!`,
    `ModelKit.evaluate_and_jacobian!`, and `ModelKit.taylor!` using native `@cfunction`
    vtables across `ComplexF64`, `ComplexDF64`, `ComplexQD`, and `ComplexVec{2,4,8}`.

    Runtime composition wrappers (`ScaledSystem`, `FixedParamSystem`, `PatchedSystem`,
    `ComposedSystem`, `LinearBlendHomotopy`, `ParameterHomotopy{OpaqueSystem}`) hold
    `OpaqueSystem` fields so arbitrary nesting combinations compile once total (~0 ms
    recompilation) with 0 B callback overhead.
    """
    mutable struct OpaqueSystem <: ModelKit.AbstractSystem
        const inner::Any
        const inner_ref::Any
        const inner_ptr::Ptr{Cvoid}
        const dims::Tuple{Int, Int}
        const np::Int
        const f64::_SysVTableSlot{ComplexF64}
        dd::Union{Nothing, _SysVTableSlot{ComplexDF64}}
        qd::Union{Nothing, _SysVTableSlot{ComplexQD}}
        v2::Union{Nothing, _SysVTableSlot{ModelKit.ComplexVec{2}}}
        v4::Union{Nothing, _SysVTableSlot{ModelKit.ComplexVec{4}}}
        v8::Union{Nothing, _SysVTableSlot{ModelKit.ComplexVec{8}}}
    end

    function OpaqueSystem(F::S) where {S}
        F isa OpaqueSystem && return F
        F isa ModelKit.System && return OpaqueSystem(ModelKit.InterpretedSystem(F))
        fref, fptr = _box_handle(F)
        dims = (Int(size(F, 1)), Int(size(F, 2)))
        np = Int(ModelKit.nparameters(F))
        f64 = _make_sys_eval_slot(S, ComplexF64)
        OpaqueSystem(F, fref, fptr, dims, np, f64, nothing, nothing, nothing, nothing, nothing)
    end

    @inline opaque_system(S::OpaqueSystem) = S
    @inline opaque_system(S::ModelKit.System) = OpaqueSystem(ModelKit.InterpretedSystem(S))
    @inline opaque_system(S) = OpaqueSystem(S)
    @inline unwrap_system(S::OpaqueSystem) = S.inner
    @inline unwrap_system(S) = S

    Base.show(io::IO, S::OpaqueSystem) = print(
        io, "OpaqueSystem(", S.dims[1], " equations, ",
        S.dims[2], " variables", S.np > 0 ? ", $(S.np) parameters" : "", ")"
    )

    @inline Base.size(S::OpaqueSystem) = S.dims
    @inline Base.size(S::OpaqueSystem, d::Integer) = S.dims[d]
    @inline ModelKit.nvariables(S::OpaqueSystem) = S.dims[2]
    @inline ModelKit.nparameters(S::OpaqueSystem) = S.np
    ModelKit.variables(S::OpaqueSystem) = ModelKit.variables(S.inner)
    ModelKit.parameters(S::OpaqueSystem) = ModelKit.parameters(S.inner)
    worker_system(S::OpaqueSystem) = OpaqueSystem(worker_system(S.inner))
    certifiable(S::OpaqueSystem) = certifiable(S.inner)
    symbolic_system(S::OpaqueSystem) = symbolic_system(S.inner)
    solver_lu(S::OpaqueSystem, n::Integer) = solver_lu(S.inner, n)
    solver_lu(S::OpaqueSystem, m::Integer, n::Integer) = solver_lu(S.inner, m, n)
    @inline batch_eval_system(S::OpaqueSystem) = S
    @inline batch_scaling(::OpaqueSystem) = nothing
    @inline function _check_param_homotopy_count(F::OpaqueSystem, np::Int)
        F.np == np || throw(DimensionMismatch("invalid parameter count"))
        nothing
    end

    # Lazy per-element-type vtable slot lookup
    @inline _sys_slot(S::OpaqueSystem, ::Type{ComplexF64}) = S.f64
    @noinline function _init_sys_slot!(S::OpaqueSystem, ::Type{E})::_SysVTableSlot{E} where {E}
        slot = _make_sys_eval_slot(typeof(S.inner), E)
        if E === ComplexDF64
            S.dd = slot
        elseif E === ComplexQD
            S.qd = slot
        elseif E === ModelKit.ComplexVec{2}
            S.v2 = slot
        elseif E === ModelKit.ComplexVec{4}
            S.v4 = slot
        elseif E === ModelKit.ComplexVec{8}
            S.v8 = slot
        end
        slot
    end
    @inline function _sys_slot(S::OpaqueSystem, ::Type{ComplexDF64})::_SysVTableSlot{ComplexDF64}
        sl = S.dd; sl === nothing ? _init_sys_slot!(S, ComplexDF64) : sl
    end
    @inline function _sys_slot(S::OpaqueSystem, ::Type{ComplexQD})::_SysVTableSlot{ComplexQD}
        sl = S.qd; sl === nothing ? _init_sys_slot!(S, ComplexQD) : sl
    end
    @inline function _sys_slot(S::OpaqueSystem, ::Type{ModelKit.ComplexVec{2}})::_SysVTableSlot{ModelKit.ComplexVec{2}}
        sl = S.v2; sl === nothing ? _init_sys_slot!(S, ModelKit.ComplexVec{2}) : sl
    end
    @inline function _sys_slot(S::OpaqueSystem, ::Type{ModelKit.ComplexVec{4}})::_SysVTableSlot{ModelKit.ComplexVec{4}}
        sl = S.v4; sl === nothing ? _init_sys_slot!(S, ModelKit.ComplexVec{4}) : sl
    end
    @inline function _sys_slot(S::OpaqueSystem, ::Type{ModelKit.ComplexVec{8}})::_SysVTableSlot{ModelKit.ComplexVec{8}}
        sl = S.v8; sl === nothing ? _init_sys_slot!(S, ModelKit.ComplexVec{8}) : sl
    end

    const _OpaqueSysElem = Union{
        ComplexF64, ComplexDF64, ComplexQD,
        ModelKit.ComplexVec{2}, ModelKit.ComplexVec{4}, ModelKit.ComplexVec{8},
    }

    @inline function ModelKit.evaluate!(
            u::Vector{E}, S::OpaqueSystem, x::Vector{E},
            p::Union{Nothing, Vector{E}} = nothing
        ) where {E <: _OpaqueSysElem}
        ptr = _sys_slot(S, E).eval
        pp = p === nothing ? C_NULL : pointer_from_objref(p)
        GC.@preserve S u x p ccall(
            ptr, Cvoid,
            (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}),
            S.inner_ptr, pointer_from_objref(u), pointer_from_objref(x), pp
        )
        u
    end
    function ModelKit.evaluate!(u::AbstractVector, S::OpaqueSystem, x::AbstractVector, p = nothing)
        ModelKit.evaluate!(u, S.inner, x, p)
        u
    end

    @inline function ModelKit.evaluate_and_jacobian!(
            u::Vector{E}, U::Matrix{E}, S::OpaqueSystem,
            x::Vector{E}, p::Union{Nothing, Vector{E}} = nothing
        ) where {E <: _OpaqueSysElem}
        ptr = _sys_slot(S, E).eval_jac
        pp = p === nothing ? C_NULL : pointer_from_objref(p)
        GC.@preserve S u U x p ccall(
            ptr, Cvoid,
            (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}),
            S.inner_ptr, pointer_from_objref(u), pointer_from_objref(U), pointer_from_objref(x), pp
        )
        nothing
    end
    function ModelKit.evaluate_and_jacobian!(
            u::AbstractVector, U::AbstractMatrix, S::OpaqueSystem,
            x::AbstractVector, p = nothing
        )
        ModelKit.evaluate_and_jacobian!(u, U, S.inner, x, p)
        nothing
    end

    function ModelKit.jacobian!(U::AbstractMatrix, S::OpaqueSystem, x::AbstractVector, p = nothing)
        u = Vector{eltype(U)}(undef, S.dims[1])
        ModelKit.evaluate_and_jacobian!(u, U, S, x, p)
        U
    end

    function ModelKit.evaluate(S::OpaqueSystem, x::AbstractVector, p = nothing)
        if eltype(x) <: ModelKit.Symbolic
            sym = symbolic_system(S)
            sym === nothing && throw(ArgumentError("symbolic evaluation requires a symbolic underlying system"))
            return sym(x, p)
        end
        E = promote_type(ComplexF64, eltype(x), p === nothing ? Float64 : eltype(p))
        xv = x isa Vector{E} ? x : E[convert(E, v) for v in x]
        pv = p === nothing ? nothing : (p isa Vector{E} ? p : E[convert(E, v) for v in p])
        u = Vector{E}(undef, S.dims[1])
        ModelKit.evaluate!(u, S, xv, pv)
        u
    end
    function ModelKit.jacobian(S::OpaqueSystem, x::AbstractVector, p = nothing)
        E = promote_type(ComplexF64, eltype(x), p === nothing ? Float64 : eltype(p))
        xv = x isa Vector{E} ? x : E[convert(E, v) for v in x]
        pv = p === nothing ? nothing : (p isa Vector{E} ? p : E[convert(E, v) for v in p])
        u = Vector{E}(undef, S.dims[1])
        U = Matrix{E}(undef, S.dims[1], S.dims[2])
        ModelKit.evaluate_and_jacobian!(u, U, S, xv, pv)
        U
    end
    (S::OpaqueSystem)(x::AbstractVector, p = nothing) = ModelKit.evaluate(S, x, p)
    function ModelKit.System(S::OpaqueSystem)
        sym = symbolic_system(S)
        sym === nothing && throw(ArgumentError("cannot materialize symbolic System from non-symbolic OpaqueSystem"))
        sym
    end

    @noinline function _init_sys_taylor!(
            S::OpaqueSystem, slot::_SysVTableSlot{E},
            ::Val{IS_JET}, ::Val{LIN}
        )::NTuple{3, Ptr{Cvoid}} where {E, IS_JET, LIN}
        ptrs = IS_JET ? _sys_taylor_jet_ptrs(typeof(S.inner), E, Val(LIN)) :
            _sys_taylor_vec_ptrs(typeof(S.inner), E, Val(LIN))
        if IS_JET
            if LIN
                slot.taylor_jet_lin = ptrs
            else
                slot.taylor_jet_full = ptrs
            end
        else
            if LIN
                slot.taylor_vec_lin = ptrs
            else
                slot.taylor_vec_full = ptrs
            end
        end
        ptrs
    end

    @inline _encode_tp(::Nothing) = (nothing, C_NULL, UInt8(0))
    @inline _encode_tp(p::Vector) = (p, pointer_from_objref(p), UInt8(1))
    @inline _encode_tp(tp::ModelKit.TaylorVector{2}) = (tp.data, pointer_from_objref(tp.data), UInt8(2))
    @inline _encode_tp(tp::ModelKit.TaylorVector{4}) = (tp.data, pointer_from_objref(tp.data), UInt8(3))

    @inline function ModelKit.taylor!(
            u::Vector{E}, ::Val{K}, S::OpaqueSystem,
            tx::ModelKit.TaylorVector{M, E},
            tp::Union{Nothing, Vector{E}, ModelKit.TaylorVector{2, E}, ModelKit.TaylorVector{4, E}} = nothing;
            incremental::Bool = false, assign_highest_order_only::Bool = true
        ) where {E <: _OpaqueSysElem, K, M}
        slot = _sys_slot(S, E)
        ptr = if 1 <= K <= 3 && M == K
            ptrs = slot.taylor_vec_lin
            ptrs[1] == C_NULL && (ptrs = _init_sys_taylor!(S, slot, Val(false), Val(true)))
            ptrs[K]
        elseif 1 <= K <= 3 && M == 4
            ptrs = slot.taylor_vec_full
            ptrs[1] == C_NULL && (ptrs = _init_sys_taylor!(S, slot, Val(false), Val(false)))
            ptrs[K]
        else
            C_NULL
        end
        if ptr == C_NULL
            ModelKit.taylor!(u, Val(K), S.inner, tx, tp; incremental, assign_highest_order_only)
            return u
        end
        tx_data = tx.data
        tp_obj, tp_ptr, tp_kind = _encode_tp(tp)
        GC.@preserve S u tx_data tp_obj ccall(
            ptr, Cvoid,
            (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, UInt8, Bool, Bool),
            S.inner_ptr, pointer_from_objref(u), pointer_from_objref(tx_data),
            tp_ptr, tp_kind, incremental, assign_highest_order_only
        )
        u
    end

    @inline function ModelKit.taylor!(
            u::ModelKit.TaylorVector{4, E}, ::Val{K}, S::OpaqueSystem,
            tx::ModelKit.TaylorVector{M, E},
            tp::Union{Nothing, Vector{E}, ModelKit.TaylorVector{2, E}, ModelKit.TaylorVector{4, E}} = nothing;
            incremental::Bool = false, assign_highest_order_only::Bool = false
        ) where {E <: _OpaqueSysElem, K, M}
        slot = _sys_slot(S, E)
        ptr = if 1 <= K <= 3 && M == K
            ptrs = slot.taylor_jet_lin
            ptrs[1] == C_NULL && (ptrs = _init_sys_taylor!(S, slot, Val(true), Val(true)))
            ptrs[K]
        elseif 1 <= K <= 3 && M == 4
            ptrs = slot.taylor_jet_full
            ptrs[1] == C_NULL && (ptrs = _init_sys_taylor!(S, slot, Val(true), Val(false)))
            ptrs[K]
        else
            C_NULL
        end
        if ptr == C_NULL
            ModelKit.taylor!(u, Val(K), S.inner, tx, tp; incremental, assign_highest_order_only)
            return u
        end
        u_data = u.data
        tx_data = tx.data
        tp_obj, tp_ptr, tp_kind = _encode_tp(tp)
        GC.@preserve S u_data tx_data tp_obj ccall(
            ptr, Cvoid,
            (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, UInt8, Bool, Bool),
            S.inner_ptr, pointer_from_objref(u_data), pointer_from_objref(tx_data),
            tp_ptr, tp_kind, incremental, assign_highest_order_only
        )
        u
    end

    function ModelKit.taylor!(
            u, ::Val{K}, S::OpaqueSystem, tx, tp = nothing;
            incremental::Bool = false, assign_highest_order_only::Bool = (u isa Vector)
        ) where {K}
        ModelKit.taylor!(u, Val(K), S.inner, tx, tp; incremental, assign_highest_order_only)
    end

end # !WASM_BUILD
