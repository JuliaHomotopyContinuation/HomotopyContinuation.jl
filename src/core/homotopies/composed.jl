# Composable runtime systems and homotopies built out of opaque handles
# (`OpaqueSystem` and `OpaqueHomotopy`).
#
# Every composition wrapper is a concrete, non-parametric struct holding `OpaqueSystem`
# and/or `OpaqueHomotopy` fields:
# - Systems: `ScaledSystem`, `FixedParamSystem`, `PatchedSystem`, `ComposedSystem`
# - Homotopies: `LinearBlendHomotopy`, `ScaledHomotopy`, `PatchedHomotopy`, `SlicedHomotopy`
#
# Because wrapper types never nest type parameters (`ScaledHomotopy(PatchedHomotopy(...))`
# is always `ScaledHomotopy`, never `ScaledHomotopy{PatchedHomotopy{...}}`), arbitrary
# runtime compositions incur ~0 ms recompilation after first warmup and 0 B callback
# allocation across scalar F64/mixed-DD/DD/QD and 2/4/8-wide SIMD batch tracking
# (including packed SIMD chord Newton).

@static if WASM_BUILD

    const _RuntimeSystem = Union{}

else # !WASM_BUILD

    abstract type AbstractRuntimeSystem <: ModelKit.AbstractSystem end
    const _RuntimeSystem = Union{OpaqueSystem, AbstractRuntimeSystem}

    # ---------------------------------------------------------------------------
    # Shared element-type conversion & 6-slot per-precision scratch cache
    # ---------------------------------------------------------------------------
    @inline _convert_const(::Type{ComplexF64}, z::ComplexF64) = z
    @inline _convert_const(::Type{ComplexDF64}, z::ComplexF64) = ComplexDF64(z)
    @inline _convert_const(::Type{ComplexQD}, z::ComplexF64) = ComplexQD(z)
    @inline _convert_const(::Type{ModelKit.ComplexVec{N}}, z::ComplexF64) where {N} =
        ModelKit.ComplexVec{N}(z)

    mutable struct _ElemSlots{F64, DD, QD, V2, V4, V8}
        f64::Union{Nothing, F64}
        dd::Union{Nothing, DD}
        qd::Union{Nothing, QD}
        v2::Union{Nothing, V2}
        v4::Union{Nothing, V4}
        v8::Union{Nothing, V8}
    end
    _ElemSlots(::Type{W}) where {W} = _ElemSlots{
        W{ComplexF64}, W{ComplexDF64}, W{ComplexQD},
        W{ModelKit.ComplexVec{2}}, W{ModelKit.ComplexVec{4}}, W{ModelKit.ComplexVec{8}},
    }(nothing, nothing, nothing, nothing, nothing, nothing)

    function _make_sys_work end

    @noinline function _init_elem_slot!(slots::_ElemSlots, S, ::Type{E}) where {E}
        v = _make_sys_work(E, S)
        if E === ComplexF64
            slots.f64 = v
        elseif E === ComplexDF64
            slots.dd = v
        elseif E === ComplexQD
            slots.qd = v
        elseif E === ModelKit.ComplexVec{2}
            slots.v2 = v
        elseif E === ModelKit.ComplexVec{4}
            slots.v4 = v
        elseif E === ModelKit.ComplexVec{8}
            slots.v8 = v
        end
        v
    end

    @inline function _elem_slot(
            S, slots::_ElemSlots{F64, DD, QD, V2, V4, V8},
            ::Type{ComplexF64}
        )::F64 where {F64, DD, QD, V2, V4, V8}
        v = slots.f64; v === nothing ? _init_elem_slot!(slots, S, ComplexF64)::F64 : v
    end
    @inline function _elem_slot(
            S, slots::_ElemSlots{F64, DD, QD, V2, V4, V8},
            ::Type{ComplexDF64}
        )::DD where {F64, DD, QD, V2, V4, V8}
        v = slots.dd; v === nothing ? @cold(_init_elem_slot!(slots, S, ComplexDF64))::DD : v
    end
    @inline function _elem_slot(
            S, slots::_ElemSlots{F64, DD, QD, V2, V4, V8},
            ::Type{ComplexQD}
        )::QD where {F64, DD, QD, V2, V4, V8}
        v = slots.qd; v === nothing ? @cold(_init_elem_slot!(slots, S, ComplexQD))::QD : v
    end
    @inline function _elem_slot(
            S, slots::_ElemSlots{F64, DD, QD, V2, V4, V8},
            ::Type{ModelKit.ComplexVec{2}}
        )::V2 where {F64, DD, QD, V2, V4, V8}
        v = slots.v2; v === nothing ? _init_elem_slot!(slots, S, ModelKit.ComplexVec{2})::V2 : v
    end
    @inline function _elem_slot(
            S, slots::_ElemSlots{F64, DD, QD, V2, V4, V8},
            ::Type{ModelKit.ComplexVec{4}}
        )::V4 where {F64, DD, QD, V2, V4, V8}
        v = slots.v4; v === nothing ? _init_elem_slot!(slots, S, ModelKit.ComplexVec{4})::V4 : v
    end
    @inline function _elem_slot(
            S, slots::_ElemSlots{F64, DD, QD, V2, V4, V8},
            ::Type{ModelKit.ComplexVec{8}}
        )::V8 where {F64, DD, QD, V2, V4, V8}
        v = slots.v8; v === nothing ? _init_elem_slot!(slots, S, ModelKit.ComplexVec{8})::V8 : v
    end

    @inline _pick_tx(w, ::Val{1}) = w.tx1
    @inline _pick_tx(w, ::Val{2}) = w.tx2
    @inline _pick_tx(w, ::Val{3}) = w.tx3
    @inline _pick_tx(w, ::Val{4}) = w.tx4

    @inline _batch_tx(W::BatchWorkspace, ::Val{1}) = W.tx1
    @inline _batch_tx(W::BatchWorkspace, ::Val{2}) = W.tx2
    @inline _batch_tx(W::BatchWorkspace, ::Val{3}) = W.tx3

    # ---------------------------------------------------------------------------
    # Shared `AbstractRuntimeSystem` protocol helpers
    # ---------------------------------------------------------------------------
    @inline batch_eval_system(S::AbstractRuntimeSystem) = opaque_system(S)
    @inline batch_scaling(::AbstractRuntimeSystem) = nothing
    solver_lu(::AbstractRuntimeSystem, n::Integer) = SolverLU(SplitLU(Int(n)))
    solver_lu(::AbstractRuntimeSystem, m::Integer, n::Integer) =
        Int(m) > Int(n) ? SolverLU(SplitQR(Int(m), Int(n))) : SolverLU(SplitLU(Int(n)))

    function certifiable(S::AbstractRuntimeSystem)
        cc = S.cert_cache
        cc !== nothing && return cc
        sym = symbolic_system(S)
        sym === nothing && return nothing
        ic = ModelKit.InterpretedSystem(sym)
        S.cert_cache = ic
        ic
    end

    function ModelKit.System(S::AbstractRuntimeSystem)
        sym = symbolic_system(S)
        sym === nothing && throw(ArgumentError("cannot materialize symbolic System from $(typeof(S))"))
        sym
    end

    @inline function _fallback_elem(::Type{T}) where {T}
        T === ComplexDF64 && return ComplexDF64
        T === ComplexQD && return ComplexQD
        ComplexF64
    end

    function ModelKit.evaluate!(u::AbstractVector, S::AbstractRuntimeSystem, x::AbstractVector, p = nothing)
        E = _fallback_elem(promote_type(ComplexF64, eltype(u), eltype(x), p === nothing ? Float64 : eltype(p)))
        xv = E[convert(E, v) for v in x]
        pv = p === nothing ? nothing : E[convert(E, v) for v in p]
        uv = Vector{E}(undef, size(S, 1))
        ModelKit.evaluate!(uv, S, xv, pv)
        copyto!(u, uv)
        u
    end

    function ModelKit.evaluate_and_jacobian!(
            u::AbstractVector, U::AbstractMatrix,
            S::AbstractRuntimeSystem, x::AbstractVector, p = nothing
        )
        E = _fallback_elem(
            promote_type(
                ComplexF64, eltype(u), eltype(U), eltype(x),
                p === nothing ? Float64 : eltype(p)
            )
        )
        xv = E[convert(E, v) for v in x]
        pv = p === nothing ? nothing : E[convert(E, v) for v in p]
        uv = Vector{E}(undef, size(S, 1))
        Uv = Matrix{E}(undef, size(S, 1), size(S, 2))
        ModelKit.evaluate_and_jacobian!(uv, Uv, S, xv, pv)
        copyto!(u, uv)
        copyto!(U, Uv)
        nothing
    end

    function ModelKit.jacobian!(U::AbstractMatrix, S::AbstractRuntimeSystem, x::AbstractVector, p = nothing)
        u = Vector{eltype(U)}(undef, size(S, 1))
        ModelKit.evaluate_and_jacobian!(u, U, S, x, p)
        U
    end

    function ModelKit.evaluate(S::AbstractRuntimeSystem, x::AbstractVector, p = nothing)
        if eltype(x) <: ModelKit.Symbolic
            sym = symbolic_system(S)
            sym === nothing && throw(ArgumentError("symbolic evaluation requires a symbolic underlying system"))
            return sym(x, p)
        end
        E = _fallback_elem(promote_type(ComplexF64, eltype(x), p === nothing ? Float64 : eltype(p)))
        xv = x isa Vector{E} ? x : E[convert(E, v) for v in x]
        pv = p === nothing ? nothing : (p isa Vector{E} ? p : E[convert(E, v) for v in p])
        u = Vector{E}(undef, size(S, 1))
        ModelKit.evaluate!(u, S, xv, pv)
        u
    end

    function ModelKit.jacobian(S::AbstractRuntimeSystem, x::AbstractVector, p = nothing)
        E = _fallback_elem(promote_type(ComplexF64, eltype(x), p === nothing ? Float64 : eltype(p)))
        xv = x isa Vector{E} ? x : E[convert(E, v) for v in x]
        pv = p === nothing ? nothing : (p isa Vector{E} ? p : E[convert(E, v) for v in p])
        u = Vector{E}(undef, size(S, 1))
        U = Matrix{E}(undef, size(S, 1), size(S, 2))
        ModelKit.evaluate_and_jacobian!(u, U, S, xv, pv)
        U
    end

    (S::AbstractRuntimeSystem)(x::AbstractVector, p = nothing) = ModelKit.evaluate(S, x, p)

    function _check_scale_vec(v::AbstractVector, expected::Int, label::String)
        length(v) == expected || throw(
            DimensionMismatch(
                "expected $label of length $expected, got $(length(v))"
            )
        )
        out = Vector{ComplexF64}(undef, expected)
        @inbounds for i in 1:expected
            z = ComplexF64(v[i])
            isfinite(z) && !iszero(z) || throw(ArgumentError("$label[$i] must be finite and nonzero"))
            out[i] = z
        end
        out
    end

    # Exact symbolic linear expression `sum_j A[r,j] * vars[j] - b[r]`
    function _symbolic_linear_row(
            vars::Vector{ModelKit.Variable}, A::Matrix{ComplexF64},
            b::Vector{ComplexF64}, r::Int
        )
        expr = ModelKit.Expression(0)
        has_term = false
        for j in eachindex(vars)
            a = A[r, j]
            iszero(a) && continue
            term = isone(a) ? ModelKit.Expression(vars[j]) : ModelKit.exactify_lit(a) * vars[j]
            expr = has_term ? (expr + term) : term
            has_term = true
        end
        br = b[r]
        if !iszero(br)
            c = ModelKit.exactify_lit(br)
            expr = has_term ? (expr - c) : -c
        end
        expr
    end

    # ---------------------------------------------------------------------------
    # 1. `ScaledSystem`: G(y; p) = c ⊙ F(d ⊙ y; p)
    # ---------------------------------------------------------------------------
    struct _ScaledSysWork{E}
        c::Vector{E}
        d::Vector{E}
        x::Vector{E}
        tx1::ModelKit.TaylorVector{1, E}
        tx2::ModelKit.TaylorVector{2, E}
        tx3::ModelKit.TaylorVector{3, E}
        tx4::ModelKit.TaylorVector{4, E}
    end

    @doc """
        ScaledSystem(F, row_scale, col_scale)
        ScaledSystem(F; row_scale = ones(size(F, 1)), col_scale = ones(size(F, 2)))

    Non-parametric runtime wrapper representing `y ↦ row_scale ⊙ F(col_scale ⊙ y; p)` around
    any [`OpaqueSystem`](@ref) or algebraic system `F`.
    """
    mutable struct ScaledSystem <: AbstractRuntimeSystem
        const F::OpaqueSystem
        const c::Vector{ComplexF64}
        const d::Vector{ComplexF64}
        const work::_ElemSlots{
            _ScaledSysWork{ComplexF64}, _ScaledSysWork{ComplexDF64}, _ScaledSysWork{ComplexQD},
            _ScaledSysWork{ModelKit.ComplexVec{2}}, _ScaledSysWork{ModelKit.ComplexVec{4}},
            _ScaledSysWork{ModelKit.ComplexVec{8}},
        }
        cert_cache::Union{Nothing, ModelKit.InterpretedSystem}
    end

    function _build_scaled_system(
            F_op::OpaqueSystem, row_scale::AbstractVector,
            col_scale::AbstractVector
        )
        m, n = size(F_op)
        c = _check_scale_vec(row_scale, m, "row_scale")
        d = _check_scale_vec(col_scale, n, "col_scale")
        ScaledSystem(F_op, c, d, _ElemSlots(_ScaledSysWork), nothing)
    end
    ScaledSystem(F, row_scale::AbstractVector, col_scale::AbstractVector) =
        _build_scaled_system(opaque_system(F), row_scale, col_scale)
    function ScaledSystem(F; row_scale = nothing, col_scale = nothing)
        F_op = opaque_system(F)
        m, n = size(F_op)
        c = row_scale === nothing ? ones(ComplexF64, m) : row_scale
        d = col_scale === nothing ? ones(ComplexF64, n) : col_scale
        _build_scaled_system(F_op, c, d)
    end

    Base.show(io::IO, S::ScaledSystem) =
        print(io, "ScaledSystem(", size(S, 1), " equations, ", size(S, 2), " variables)")

    @inline Base.size(S::ScaledSystem) = size(S.F)
    @inline ModelKit.nparameters(S::ScaledSystem) = ModelKit.nparameters(S.F)
    ModelKit.variables(S::ScaledSystem) = ModelKit.variables(S.F)
    ModelKit.parameters(S::ScaledSystem) = ModelKit.parameters(S.F)

    function worker_system(S::ScaledSystem)
        cc = S.cert_cache
        ScaledSystem(
            worker_system(S.F), copy(S.c), copy(S.d), _ElemSlots(_ScaledSysWork),
            cc === nothing ? nothing : worker_system(cc)
        )
    end

    function symbolic_system(S::ScaledSystem)
        sym = symbolic_system(S.F)
        sym === nothing && return nothing
        vars = ModelKit.variables(sym)
        n = length(vars)
        sub_dict = Dict{ModelKit.Symbolic, Any}(
            vars[j] => (
                isone(S.d[j]) ? ModelKit.Expression(vars[j]) :
                    ModelKit.exactify_lit(S.d[j]) * vars[j]
            )
                for j in 1:n
        )
        inlined = ModelKit.inline_defs(sym)
        eqs = Vector{ModelKit.Expression}(undef, length(inlined))
        for i in eachindex(inlined)
            ei = ModelKit.subs(inlined[i], sub_dict)
            eqs[i] = isone(S.c[i]) ? ei : ModelKit.exactify_lit(S.c[i]) * ei
        end
        ModelKit.System(eqs, vars, ModelKit.parameters(sym); variable_groups = ModelKit.variable_groups(sym))
    end

    function _make_sys_work(::Type{E}, S::ScaledSystem) where {E}
        m, n = size(S)
        cE = E === ComplexF64 ? S.c : E[_convert_const(E, v) for v in S.c]
        dE = E === ComplexF64 ? S.d : E[_convert_const(E, v) for v in S.d]
        _ScaledSysWork{E}(
            cE, dE, zeros(E, n),
            ModelKit.TaylorVector{1}(E, n), ModelKit.TaylorVector{2}(E, n),
            ModelKit.TaylorVector{3}(E, n), ModelKit.TaylorVector{4}(E, n)
        )
    end

    function ModelKit.evaluate!(
            u::Vector{E}, S::ScaledSystem, y::Vector{E},
            p::Union{Nothing, Vector{E}} = nothing
        ) where {E <: _OpaqueSysElem}
        w = _elem_slot(S, S.work, E)
        c, d, x = w.c, w.d, w.x
        @inbounds for j in eachindex(x)
            x[j] = d[j] * y[j]
        end
        ModelKit.evaluate!(u, S.F, x, p)
        @inbounds for i in eachindex(u)
            u[i] = c[i] * u[i]
        end
        u
    end

    function ModelKit.evaluate_and_jacobian!(
            u::Vector{E}, U::Matrix{E}, S::ScaledSystem,
            y::Vector{E}, p::Union{Nothing, Vector{E}} = nothing
        ) where {E <: _OpaqueSysElem}
        w = _elem_slot(S, S.work, E)
        c, d, x = w.c, w.d, w.x
        @inbounds for j in eachindex(x)
            x[j] = d[j] * y[j]
        end
        ModelKit.evaluate_and_jacobian!(u, U, S.F, x, p)
        m, n = size(U)
        @inbounds for j in 1:n
            dj = d[j]
            for i in 1:m
                U[i, j] = (c[i] * dj) * U[i, j]
            end
        end
        @inbounds for i in 1:m
            u[i] = c[i] * u[i]
        end
        nothing
    end

    function ModelKit.taylor!(
            u::Vector{E}, ::Val{K}, S::ScaledSystem,
            ty::ModelKit.TaylorVector{M, E},
            tp::Union{Nothing, Vector{E}, ModelKit.TaylorVector{2, E}, ModelKit.TaylorVector{4, E}} = nothing;
            incremental::Bool = false, assign_highest_order_only::Bool = true
        ) where {E <: _OpaqueSysElem, K, M}
        w = _elem_slot(S, S.work, E)
        c, d = w.c, w.d
        tx = _pick_tx(w, Val(M))
        txd, tyd = tx.data, ty.data
        n = length(d)
        @inbounds for j in 1:n
            dj = d[j]
            for r in 1:M
                txd[r, j] = dj * tyd[r, j]
            end
        end
        ModelKit.taylor!(u, Val(K), S.F, tx, tp; incremental, assign_highest_order_only)
        @inbounds for i in eachindex(u)
            u[i] = c[i] * u[i]
        end
        u
    end

    function ModelKit.taylor!(
            u::ModelKit.TaylorVector{4, E}, ::Val{K}, S::ScaledSystem,
            ty::ModelKit.TaylorVector{M, E},
            tp::Union{Nothing, Vector{E}, ModelKit.TaylorVector{2, E}, ModelKit.TaylorVector{4, E}} = nothing;
            incremental::Bool = false, assign_highest_order_only::Bool = false
        ) where {E <: _OpaqueSysElem, K, M}
        w = _elem_slot(S, S.work, E)
        c, d = w.c, w.d
        tx = _pick_tx(w, Val(M))
        txd, tyd = tx.data, ty.data
        n = length(d)
        @inbounds for j in 1:n
            dj = d[j]
            for r in 1:M
                txd[r, j] = dj * tyd[r, j]
            end
        end
        ModelKit.taylor!(u, Val(K), S.F, tx, tp; incremental, assign_highest_order_only)
        ud = u.data
        r_lo = assign_highest_order_only ? (K + 1) : 1
        @inbounds for i in eachindex(c)
            ci = c[i]
            for r in r_lo:(K + 1)
                ud[r, i] = ci * ud[r, i]
            end
        end
        u
    end

    # ---------------------------------------------------------------------------
    # 2. `FixedParamSystem`: G(x) = F(x; p) with in-place `set_parameters!`
    # ---------------------------------------------------------------------------
    mutable struct _FixedParamWork{E}
        const p::Vector{E}
        ver::Int
    end

    @doc """
        FixedParamSystem(F, p)

    Non-parametric runtime wrapper fixing parameters `p` of any [`OpaqueSystem`](@ref) or
    algebraic system `F` without rebuilding symbolic DAGs or tapes. Update parameters in place
    with `set_parameters!(S, p_new)`.
    """
    mutable struct FixedParamSystem <: AbstractRuntimeSystem
        const F::OpaqueSystem
        const p::Vector{ComplexF64}
        version::Int
        const work::_ElemSlots{
            _FixedParamWork{ComplexF64}, _FixedParamWork{ComplexDF64}, _FixedParamWork{ComplexQD},
            _FixedParamWork{ModelKit.ComplexVec{2}}, _FixedParamWork{ModelKit.ComplexVec{4}},
            _FixedParamWork{ModelKit.ComplexVec{8}},
        }
        cert_cache::Union{Nothing, ModelKit.InterpretedSystem}
    end

    function _build_fixed_param_system(F_op::OpaqueSystem, p::AbstractVector)
        np = ModelKit.nparameters(F_op)
        length(p) == np || throw(DimensionMismatch("expected $np parameters, got $(length(p))"))
        pv = ComplexF64[ComplexF64(v) for v in p]
        FixedParamSystem(F_op, pv, 1, _ElemSlots(_FixedParamWork), nothing)
    end
    FixedParamSystem(F, p::AbstractVector) = _build_fixed_param_system(opaque_system(F), p)

    function set_parameters!(S::FixedParamSystem, p_new::AbstractVector)
        length(p_new) == length(S.p) || throw(
            DimensionMismatch(
                "expected $(length(S.p)) parameters, got $(length(p_new))"
            )
        )
        @inbounds for i in eachindex(S.p)
            S.p[i] = ComplexF64(p_new[i])
        end
        S.version += 1
        S.cert_cache = nothing
        S
    end

    Base.show(io::IO, S::FixedParamSystem) =
        print(
        io, "FixedParamSystem(", size(S, 1), " equations, ", size(S, 2),
        " variables, ", length(S.p), " fixed parameters)"
    )

    @inline Base.size(S::FixedParamSystem) = size(S.F)
    @inline ModelKit.nparameters(::FixedParamSystem) = 0
    ModelKit.variables(S::FixedParamSystem) = ModelKit.variables(S.F)
    ModelKit.parameters(::FixedParamSystem) = ModelKit.Variable[]

    function worker_system(S::FixedParamSystem)
        cc = S.cert_cache
        FixedParamSystem(
            worker_system(S.F), copy(S.p), S.version, _ElemSlots(_FixedParamWork),
            cc === nothing ? nothing : worker_system(cc)
        )
    end

    function symbolic_system(S::FixedParamSystem)
        sym = symbolic_system(S.F)
        sym === nothing && return nothing
        fix_parameters(sym, S.p)
    end

    function _make_sys_work(::Type{E}, S::FixedParamSystem) where {E}
        pE = E[_convert_const(E, v) for v in S.p]
        _FixedParamWork{E}(pE, S.version)
    end

    @noinline function _sync_fixed_param!(w::_FixedParamWork{E}, S::FixedParamSystem) where {E}
        @inbounds for i in eachindex(S.p)
            w.p[i] = _convert_const(E, S.p[i])
        end
        w.ver = S.version
        w.p
    end

    @inline function _fixed_param_vec(S::FixedParamSystem, ::Type{E})::Vector{E} where {E}
        E === ComplexF64 && return S.p
        w = _elem_slot(S, S.work, E)
        w.ver == S.version ? w.p : _sync_fixed_param!(w, S)
    end

    function ModelKit.evaluate!(
            u::Vector{E}, S::FixedParamSystem, x::Vector{E},
            _::Union{Nothing, Vector{E}} = nothing
        ) where {E <: _OpaqueSysElem}
        ModelKit.evaluate!(u, S.F, x, _fixed_param_vec(S, E))
        u
    end

    function ModelKit.evaluate_and_jacobian!(
            u::Vector{E}, U::Matrix{E}, S::FixedParamSystem,
            x::Vector{E}, _::Union{Nothing, Vector{E}} = nothing
        ) where {E <: _OpaqueSysElem}
        ModelKit.evaluate_and_jacobian!(u, U, S.F, x, _fixed_param_vec(S, E))
        nothing
    end

    function ModelKit.taylor!(
            u::Vector{E}, ::Val{K}, S::FixedParamSystem,
            tx::ModelKit.TaylorVector{M, E},
            _::Union{Nothing, Vector{E}, ModelKit.TaylorVector{2, E}, ModelKit.TaylorVector{4, E}} = nothing;
            incremental::Bool = false, assign_highest_order_only::Bool = true
        ) where {E <: _OpaqueSysElem, K, M}
        ModelKit.taylor!(
            u, Val(K), S.F, tx, _fixed_param_vec(S, E);
            incremental, assign_highest_order_only
        )
        u
    end

    function ModelKit.taylor!(
            u::ModelKit.TaylorVector{4, E}, ::Val{K}, S::FixedParamSystem,
            tx::ModelKit.TaylorVector{M, E},
            _::Union{Nothing, Vector{E}, ModelKit.TaylorVector{2, E}, ModelKit.TaylorVector{4, E}} = nothing;
            incremental::Bool = false, assign_highest_order_only::Bool = false
        ) where {E <: _OpaqueSysElem, K, M}
        ModelKit.taylor!(
            u, Val(K), S.F, tx, _fixed_param_vec(S, E);
            incremental, assign_highest_order_only
        )
        u
    end

    # ---------------------------------------------------------------------------
    # 3. `PatchedSystem`: G(x; p) = [F(x; p); A x - b] with in-place `set_patches!`
    # ---------------------------------------------------------------------------
    mutable struct _PatchedSysWork{E}
        const A::Matrix{E}
        const b::Vector{E}
        const u_in::Vector{E}
        const U_in::Matrix{E}
        const tu_in::ModelKit.TaylorVector{4, E}
        ver::Int
    end

    @doc """
        PatchedSystem(F, A[, b])
        PatchedSystem(F, v::AbstractVector[, b = 1.0])
        PatchedSystem(F, patches::AbstractVector{<:AbstractVector})

    Non-parametric runtime wrapper appending linear equations `A x - b = 0` (default `b = ones`)
    to any [`OpaqueSystem`](@ref) or algebraic system `F`. Update patches in place with
    `set_patches!(S, A_new[, b_new])`.
    """
    mutable struct PatchedSystem <: AbstractRuntimeSystem
        const F::OpaqueSystem
        const A::Matrix{ComplexF64}
        const b::Vector{ComplexF64}
        const dims::Tuple{Int, Int}
        version::Int
        const work::_ElemSlots{
            _PatchedSysWork{ComplexF64}, _PatchedSysWork{ComplexDF64}, _PatchedSysWork{ComplexQD},
            _PatchedSysWork{ModelKit.ComplexVec{2}}, _PatchedSysWork{ModelKit.ComplexVec{4}},
            _PatchedSysWork{ModelKit.ComplexVec{8}},
        }
        cert_cache::Union{Nothing, ModelKit.InterpretedSystem}
    end

    function _normalize_patch_Ab(A::AbstractMatrix, b::AbstractVector, n::Int)
        k, nA = size(A)
        nA == n || throw(DimensionMismatch("patch matrix has $nA columns, expected $n"))
        length(b) == k || throw(DimensionMismatch("patch RHS length $(length(b)) != rows $k"))
        Am = Matrix{ComplexF64}(undef, k, n)
        bv = Vector{ComplexF64}(undef, k)
        @inbounds for j in 1:n, i in 1:k
            Am[i, j] = ComplexF64(A[i, j])
        end
        @inbounds for i in 1:k
            bv[i] = ComplexF64(b[i])
        end
        Am, bv
    end

    function _build_patched_system(F_op::OpaqueSystem, A::AbstractMatrix, b::AbstractVector)
        m_in, n = size(F_op)
        Am, bv = _normalize_patch_Ab(A, b, n)
        PatchedSystem(F_op, Am, bv, (m_in + size(Am, 1), n), 1, _ElemSlots(_PatchedSysWork), nothing)
    end
    PatchedSystem(F, A::AbstractMatrix, b::AbstractVector = ones(ComplexF64, size(A, 1))) =
        _build_patched_system(opaque_system(F), A, b)
    function PatchedSystem(F, v::AbstractVector{<:Number}, b::Number = 1.0)
        n = length(v)
        A = Matrix{ComplexF64}(undef, 1, n)
        @inbounds for j in 1:n
            A[1, j] = ComplexF64(v[j])
        end
        _build_patched_system(opaque_system(F), A, ComplexF64[ComplexF64(b)])
    end
    function PatchedSystem(F, patches::AbstractVector{<:AbstractVector})
        F_op = opaque_system(F)
        isempty(patches) && return _build_patched_system(F_op, zeros(ComplexF64, 0, size(F_op, 2)), ComplexF64[])
        k = length(patches)
        n = length(patches[1])
        A = Matrix{ComplexF64}(undef, k, n)
        for i in 1:k
            length(patches[i]) == n || throw(DimensionMismatch("patch $i has length $(length(patches[i])), expected $n"))
            @inbounds for j in 1:n
                A[i, j] = ComplexF64(patches[i][j])
            end
        end
        _build_patched_system(F_op, A, ones(ComplexF64, k))
    end

    function set_patches!(
            S::PatchedSystem, A_new::AbstractMatrix,
            b_new::AbstractVector = ones(ComplexF64, size(A_new, 1))
        )
        size(A_new) == size(S.A) || throw(
            DimensionMismatch(
                "expected patch matrix of size $(size(S.A)), got $(size(A_new))"
            )
        )
        length(b_new) == length(S.b) || throw(
            DimensionMismatch(
                "expected patch RHS of length $(length(S.b)), got $(length(b_new))"
            )
        )
        @inbounds for j in axes(S.A, 2), i in axes(S.A, 1)
            S.A[i, j] = ComplexF64(A_new[i, j])
        end
        @inbounds for i in eachindex(S.b)
            S.b[i] = ComplexF64(b_new[i])
        end
        S.version += 1
        S.cert_cache = nothing
        S
    end
    function set_patches!(S::PatchedSystem, v::AbstractVector{<:Number}, b::Number = 1.0)
        size(S.A) == (1, length(v)) || throw(
            DimensionMismatch(
                "expected 1×$(length(v)) patch, got $(size(S.A))"
            )
        )
        @inbounds for j in eachindex(v)
            S.A[1, j] = ComplexF64(v[j])
        end
        S.b[1] = ComplexF64(b)
        S.version += 1
        S.cert_cache = nothing
        S
    end

    Base.show(io::IO, S::PatchedSystem) =
        print(
        io, "PatchedSystem(", size(S, 1), " equations (", size(S.F, 1), " + ",
        size(S.A, 1), " patches), ", size(S, 2), " variables)"
    )

    @inline Base.size(S::PatchedSystem) = S.dims
    @inline ModelKit.nparameters(S::PatchedSystem) = ModelKit.nparameters(S.F)
    ModelKit.variables(S::PatchedSystem) = ModelKit.variables(S.F)
    ModelKit.parameters(S::PatchedSystem) = ModelKit.parameters(S.F)

    function worker_system(S::PatchedSystem)
        cc = S.cert_cache
        PatchedSystem(
            worker_system(S.F), copy(S.A), copy(S.b), S.dims, S.version,
            _ElemSlots(_PatchedSysWork), cc === nothing ? nothing : worker_system(cc)
        )
    end

    function symbolic_system(S::PatchedSystem)
        sym = symbolic_system(S.F)
        sym === nothing && return nothing
        vars = ModelKit.variables(sym)
        k = size(S.A, 1)
        patches = ModelKit.Expression[_symbolic_linear_row(vars, S.A, S.b, r) for r in 1:k]
        ModelKit.System(
            [ModelKit.inline_defs(sym); patches], vars, ModelKit.parameters(sym);
            variable_groups = ModelKit.variable_groups(sym)
        )
    end

    function _make_sys_work(::Type{E}, S::PatchedSystem) where {E}
        m_in, n = size(S.F)
        k = size(S.A, 1)
        AE = Matrix{E}(undef, k, n)
        bE = Vector{E}(undef, k)
        @inbounds for j in 1:n, i in 1:k
            AE[i, j] = _convert_const(E, S.A[i, j])
        end
        @inbounds for i in 1:k
            bE[i] = _convert_const(E, S.b[i])
        end
        _PatchedSysWork{E}(
            AE, bE, zeros(E, m_in), zeros(E, m_in, n),
            ModelKit.TaylorVector{4}(E, m_in), S.version
        )
    end

    @noinline function _sync_patched_sys!(w::_PatchedSysWork{E}, S::PatchedSystem) where {E}
        @inbounds for j in axes(S.A, 2), i in axes(S.A, 1)
            w.A[i, j] = _convert_const(E, S.A[i, j])
        end
        @inbounds for i in eachindex(S.b)
            w.b[i] = _convert_const(E, S.b[i])
        end
        w.ver = S.version
        w
    end

    @inline function _patched_sys_work(S::PatchedSystem, ::Type{E})::_PatchedSysWork{E} where {E}
        w = _elem_slot(S, S.work, E)
        w.ver == S.version ? w : _sync_patched_sys!(w, S)
    end

    function ModelKit.evaluate!(
            u::Vector{E}, S::PatchedSystem, x::Vector{E},
            p::Union{Nothing, Vector{E}} = nothing
        ) where {E <: _OpaqueSysElem}
        w = _patched_sys_work(S, E)
        m_in, n = size(S.F)
        k = size(S.A, 1)
        ModelKit.evaluate!(w.u_in, S.F, x, p)
        @inbounds for i in 1:m_in
            u[i] = w.u_in[i]
        end
        A, b = w.A, w.b
        @inbounds for r in 1:k
            s = -b[r]
            for j in 1:n
                s += A[r, j] * x[j]
            end
            u[m_in + r] = s
        end
        u
    end

    function ModelKit.evaluate_and_jacobian!(
            u::Vector{E}, U::Matrix{E}, S::PatchedSystem,
            x::Vector{E}, p::Union{Nothing, Vector{E}} = nothing
        ) where {E <: _OpaqueSysElem}
        w = _patched_sys_work(S, E)
        m_in, n = size(S.F)
        k = size(S.A, 1)
        ModelKit.evaluate_and_jacobian!(w.u_in, w.U_in, S.F, x, p)
        @inbounds for i in 1:m_in
            u[i] = w.u_in[i]
        end
        @inbounds for j in 1:n, i in 1:m_in
            U[i, j] = w.U_in[i, j]
        end
        A, b = w.A, w.b
        @inbounds for r in 1:k
            s = -b[r]
            row = m_in + r
            for j in 1:n
                a = A[r, j]
                s += a * x[j]
                U[row, j] = a
            end
            u[row] = s
        end
        nothing
    end

    function ModelKit.taylor!(
            u::Vector{E}, ::Val{K}, S::PatchedSystem,
            tx::ModelKit.TaylorVector{M, E},
            tp::Union{Nothing, Vector{E}, ModelKit.TaylorVector{2, E}, ModelKit.TaylorVector{4, E}} = nothing;
            incremental::Bool = false, assign_highest_order_only::Bool = true
        ) where {E <: _OpaqueSysElem, K, M}
        w = _patched_sys_work(S, E)
        m_in, n = size(S.F)
        k = size(S.A, 1)
        ModelKit.taylor!(w.u_in, Val(K), S.F, tx, tp; incremental, assign_highest_order_only = true)
        @inbounds for i in 1:m_in
            u[i] = w.u_in[i]
        end
        if K + 1 <= M
            A = w.A
            txd = tx.data
            @inbounds for r in 1:k
                s = zero(E)
                for j in 1:n
                    s += A[r, j] * txd[K + 1, j]
                end
                u[m_in + r] = s
            end
        else
            z = zero(E)
            @inbounds for r in 1:k
                u[m_in + r] = z
            end
        end
        u
    end

    function ModelKit.taylor!(
            u::ModelKit.TaylorVector{4, E}, ::Val{K}, S::PatchedSystem,
            tx::ModelKit.TaylorVector{M, E},
            tp::Union{Nothing, Vector{E}, ModelKit.TaylorVector{2, E}, ModelKit.TaylorVector{4, E}} = nothing;
            incremental::Bool = false, assign_highest_order_only::Bool = false
        ) where {E <: _OpaqueSysElem, K, M}
        w = _patched_sys_work(S, E)
        m_in, n = size(S.F)
        k = size(S.A, 1)
        ModelKit.taylor!(w.tu_in, Val(K), S.F, tx, tp; incremental, assign_highest_order_only)
        ud, tud, txd = u.data, w.tu_in.data, tx.data
        A, b = w.A, w.b
        r_lo = assign_highest_order_only ? (K + 1) : 1
        @inbounds for i in 1:m_in, ord in r_lo:(K + 1)
            ud[ord, i] = tud[ord, i]
        end
        z = zero(E)
        @inbounds for ord in r_lo:(K + 1)
            for r in 1:k
                if ord == 1
                    s = -b[r]
                    for j in 1:n
                        s += A[r, j] * txd[1, j]
                    end
                    ud[1, m_in + r] = s
                elseif ord <= M
                    s = zero(E)
                    for j in 1:n
                        s += A[r, j] * txd[ord, j]
                    end
                    ud[ord, m_in + r] = s
                else
                    ud[ord, m_in + r] = z
                end
            end
        end
        u
    end

    # ---------------------------------------------------------------------------
    # 4. `ComposedSystem`: H(x; p) = outer(inner(x; p_in); p_out)
    # ---------------------------------------------------------------------------
    struct _ComposedSysWork{E}
        y::Vector{E}
        J_in::Matrix{E}
        J_out::Matrix{E}
        ty::ModelKit.TaylorVector{4, E}
        p_in::Vector{E}
        p_out::Vector{E}
        tp_in2::ModelKit.TaylorVector{2, E}
        tp_out2::ModelKit.TaylorVector{2, E}
        tp_in4::ModelKit.TaylorVector{4, E}
        tp_out4::ModelKit.TaylorVector{4, E}
    end

    @doc """
        ComposedSystem(outer, inner)

    Non-parametric runtime wrapper representing `x ↦ outer(inner(x))` with exact chain-rule
    Jacobians and exact Faà di Bruno Taylor composition across `ComplexF64`, `ComplexDF64`,
    `ComplexQD`, and `ComplexVec{2,4,8}`. Arbitrary nesting depths compile once total.
    """
    mutable struct ComposedSystem <: AbstractRuntimeSystem
        const outer::OpaqueSystem
        const inner::OpaqueSystem
        const dims::Tuple{Int, Int}
        const np::Int
        const in_p_idx::Vector{Int}
        const out_p_idx::Vector{Int}
        const in_p_direct::Bool
        const out_p_direct::Bool
        const param_vars::Vector{ModelKit.Variable}
        const work::_ElemSlots{
            _ComposedSysWork{ComplexF64}, _ComposedSysWork{ComplexDF64}, _ComposedSysWork{ComplexQD},
            _ComposedSysWork{ModelKit.ComplexVec{2}}, _ComposedSysWork{ModelKit.ComplexVec{4}},
            _ComposedSysWork{ModelKit.ComplexVec{8}},
        }
        cert_cache::Union{Nothing, ModelKit.InterpretedSystem}
    end

    ComposedSystem(outer, inner) = ComposedSystem(opaque_system(outer), opaque_system(inner))
    function ComposedSystem(F_out::OpaqueSystem, F_in::OpaqueSystem)
        m_out, n_out = size(F_out)
        m_in, n_in = size(F_in)
        n_out == m_in || throw(
            DimensionMismatch(
                "outer input dimension $n_out differs from inner output dimension $m_in"
            )
        )
        np_in = ModelKit.nparameters(F_in)
        np_out = ModelKit.nparameters(F_out)
        pv_in = np_in > 0 ? try
                ModelKit.parameters(F_in)
        catch
                ModelKit.Variable[]
        end : ModelKit.Variable[]
        pv_out = np_out > 0 ? try
                ModelKit.parameters(F_out)
        catch
                ModelKit.Variable[]
        end : ModelKit.Variable[]
        if np_in == 0 && np_out == 0
            np = 0
            in_idx = Int[]; out_idx = Int[]
            pvars = ModelKit.Variable[]
        elseif np_out == 0
            np = np_in
            in_idx = collect(1:np_in); out_idx = Int[]
            pvars = pv_in
        elseif np_in == 0
            np = np_out
            in_idx = Int[]; out_idx = collect(1:np_out)
            pvars = pv_out
        elseif length(pv_in) == np_in && length(pv_out) == np_out
            pvars = union(pv_in, pv_out)
            np = length(pvars)
            pmap = Dict{ModelKit.Variable, Int}(v => i for (i, v) in enumerate(pvars))
            in_idx = Int[pmap[v] for v in pv_in]
            out_idx = Int[pmap[v] for v in pv_out]
        else
            np = np_in + np_out
            in_idx = collect(1:np_in)
            out_idx = collect((np_in + 1):np)
            pvars = ModelKit.Variable[]
        end
        in_direct = np_in > 0 && np_in == np && all(i -> in_idx[i] == i, 1:np_in)
        out_direct = np_out > 0 && np_out == np && all(i -> out_idx[i] == i, 1:np_out)
        ComposedSystem(
            F_out, F_in, (m_out, n_in), np, in_idx, out_idx, in_direct, out_direct,
            pvars, _ElemSlots(_ComposedSysWork), nothing
        )
    end

    Base.show(io::IO, S::ComposedSystem) =
        print(
        io, "ComposedSystem(", size(S, 1), " equations, ", size(S, 2), " variables",
        S.np > 0 ? ", $(S.np) parameters" : "", ")"
    )

    @inline Base.size(S::ComposedSystem) = S.dims
    @inline ModelKit.nparameters(S::ComposedSystem) = S.np
    ModelKit.variables(S::ComposedSystem) = ModelKit.variables(S.inner)
    ModelKit.parameters(S::ComposedSystem) = S.param_vars

    function worker_system(S::ComposedSystem)
        cc = S.cert_cache
        ComposedSystem(
            worker_system(S.outer), worker_system(S.inner), S.dims, S.np,
            copy(S.in_p_idx), copy(S.out_p_idx), S.in_p_direct, S.out_p_direct,
            copy(S.param_vars), _ElemSlots(_ComposedSysWork),
            cc === nothing ? nothing : worker_system(cc)
        )
    end

    function symbolic_system(S::ComposedSystem)
        sym_out = symbolic_system(S.outer)
        sym_in = symbolic_system(S.inner)
        (sym_out === nothing || sym_in === nothing) && return nothing
        compose(sym_out, sym_in)
    end

    function _make_sys_work(::Type{E}, S::ComposedSystem) where {E}
        m_out, k = size(S.outer)
        _, n_in = size(S.inner)
        np_in = length(S.in_p_idx)
        np_out = length(S.out_p_idx)
        ni_buf = (np_in > 0 && !S.in_p_direct) ? np_in : 0
        no_buf = (np_out > 0 && !S.out_p_direct) ? np_out : 0
        _ComposedSysWork{E}(
            zeros(E, k), zeros(E, k, n_in), zeros(E, m_out, k),
            ModelKit.TaylorVector{4}(E, k),
            zeros(E, ni_buf), zeros(E, no_buf),
            ModelKit.TaylorVector{2}(E, ni_buf), ModelKit.TaylorVector{2}(E, no_buf),
            ModelKit.TaylorVector{4}(E, ni_buf), ModelKit.TaylorVector{4}(E, no_buf),
        )
    end

    @inline _route_p_nonempty(::Nothing, ::Vector{Int}, ::Bool, ::Vector{E}) where {E} = nothing
    @inline function _route_p_nonempty(
            p::Vector{E}, idx::Vector{Int}, direct::Bool,
            buf::Vector{E}
        )::Vector{E} where {E}
        direct && return p
        @inbounds for i in eachindex(idx)
            buf[i] = p[idx[i]]
        end
        buf
    end

    @inline _route_tp_nonempty(
        ::Nothing, ::Vector{Int}, ::Bool, ::Vector{E},
        ::ModelKit.TaylorVector{2, E}, ::ModelKit.TaylorVector{4, E}
    ) where {E} = nothing
    @inline _route_tp_nonempty(
        p::Vector{E}, idx::Vector{Int}, direct::Bool, buf::Vector{E},
        ::ModelKit.TaylorVector{2, E}, ::ModelKit.TaylorVector{4, E}
    ) where {E} =
        _route_p_nonempty(p, idx, direct, buf)
    @inline function _route_tp_nonempty(
            tp::ModelKit.TaylorVector{2, E}, idx::Vector{Int}, direct::Bool,
            ::Vector{E}, buf2::ModelKit.TaylorVector{2, E},
            ::ModelKit.TaylorVector{4, E}
        )::ModelKit.TaylorVector{2, E} where {E}
        direct && return tp
        sd, dd = tp.data, buf2.data
        @inbounds for i in eachindex(idx)
            j = idx[i]
            dd[1, i] = sd[1, j]
            dd[2, i] = sd[2, j]
        end
        buf2
    end
    @inline function _route_tp_nonempty(
            tp::ModelKit.TaylorVector{4, E}, idx::Vector{Int}, direct::Bool,
            ::Vector{E}, ::ModelKit.TaylorVector{2, E},
            buf4::ModelKit.TaylorVector{4, E}
        )::ModelKit.TaylorVector{4, E} where {E}
        direct && return tp
        sd, dd = tp.data, buf4.data
        @inbounds for i in eachindex(idx)
            j = idx[i]
            dd[1, i] = sd[1, j]
            dd[2, i] = sd[2, j]
            dd[3, i] = sd[3, j]
            dd[4, i] = sd[4, j]
        end
        buf4
    end

    function ModelKit.evaluate!(
            u::Vector{E}, S::ComposedSystem, x::Vector{E},
            p::Union{Nothing, Vector{E}} = nothing
        ) where {E <: _OpaqueSysElem}
        w = _elem_slot(S, S.work, E)
        if isempty(S.in_p_idx)
            ModelKit.evaluate!(w.y, S.inner, x, nothing)
        else
            p_in = _route_p_nonempty(p, S.in_p_idx, S.in_p_direct, w.p_in)
            ModelKit.evaluate!(w.y, S.inner, x, p_in)
        end
        if isempty(S.out_p_idx)
            ModelKit.evaluate!(u, S.outer, w.y, nothing)
        else
            p_out = _route_p_nonempty(p, S.out_p_idx, S.out_p_direct, w.p_out)
            ModelKit.evaluate!(u, S.outer, w.y, p_out)
        end
        u
    end

    function ModelKit.evaluate_and_jacobian!(
            u::Vector{E}, U::Matrix{E}, S::ComposedSystem,
            x::Vector{E}, p::Union{Nothing, Vector{E}} = nothing
        ) where {E <: _OpaqueSysElem}
        w = _elem_slot(S, S.work, E)
        if isempty(S.in_p_idx)
            ModelKit.evaluate_and_jacobian!(w.y, w.J_in, S.inner, x, nothing)
        else
            p_in = _route_p_nonempty(p, S.in_p_idx, S.in_p_direct, w.p_in)
            ModelKit.evaluate_and_jacobian!(w.y, w.J_in, S.inner, x, p_in)
        end
        if isempty(S.out_p_idx)
            ModelKit.evaluate_and_jacobian!(u, w.J_out, S.outer, w.y, nothing)
        else
            p_out = _route_p_nonempty(p, S.out_p_idx, S.out_p_direct, w.p_out)
            ModelKit.evaluate_and_jacobian!(u, w.J_out, S.outer, w.y, p_out)
        end
        J_out, J_in = w.J_out, w.J_in
        m_out, k = size(J_out)
        n_in = size(J_in, 2)
        @inbounds for j in 1:n_in
            for i in 1:m_out
                s = zero(E)
                for l in 1:k
                    s += J_out[i, l] * J_in[l, j]
                end
                U[i, j] = s
            end
        end
        nothing
    end

    function ModelKit.taylor!(
            u::Vector{E}, ::Val{K}, S::ComposedSystem,
            tx::ModelKit.TaylorVector{M, E},
            tp::Union{Nothing, Vector{E}, ModelKit.TaylorVector{2, E}, ModelKit.TaylorVector{4, E}} = nothing;
            incremental::Bool = false, assign_highest_order_only::Bool = true
        ) where {E <: _OpaqueSysElem, K, M}
        w = _elem_slot(S, S.work, E)
        if isempty(S.in_p_idx)
            ModelKit.taylor!(
                w.ty, Val(K), S.inner, tx, nothing;
                incremental = false, assign_highest_order_only = false
            )
        else
            tp_in = _route_tp_nonempty(tp, S.in_p_idx, S.in_p_direct, w.p_in, w.tp_in2, w.tp_in4)
            ModelKit.taylor!(
                w.ty, Val(K), S.inner, tx, tp_in;
                incremental = false, assign_highest_order_only = false
            )
        end
        if isempty(S.out_p_idx)
            ModelKit.taylor!(
                u, Val(K), S.outer, w.ty, nothing;
                incremental = false, assign_highest_order_only
            )
        else
            tp_out = _route_tp_nonempty(tp, S.out_p_idx, S.out_p_direct, w.p_out, w.tp_out2, w.tp_out4)
            ModelKit.taylor!(
                u, Val(K), S.outer, w.ty, tp_out;
                incremental = false, assign_highest_order_only
            )
        end
        u
    end

    function ModelKit.taylor!(
            u::ModelKit.TaylorVector{4, E}, ::Val{K}, S::ComposedSystem,
            tx::ModelKit.TaylorVector{M, E},
            tp::Union{Nothing, Vector{E}, ModelKit.TaylorVector{2, E}, ModelKit.TaylorVector{4, E}} = nothing;
            incremental::Bool = false, assign_highest_order_only::Bool = false
        ) where {E <: _OpaqueSysElem, K, M}
        w = _elem_slot(S, S.work, E)
        if isempty(S.in_p_idx)
            ModelKit.taylor!(
                w.ty, Val(K), S.inner, tx, nothing;
                incremental = false, assign_highest_order_only = false
            )
        else
            tp_in = _route_tp_nonempty(tp, S.in_p_idx, S.in_p_direct, w.p_in, w.tp_in2, w.tp_in4)
            ModelKit.taylor!(
                w.ty, Val(K), S.inner, tx, tp_in;
                incremental = false, assign_highest_order_only = false
            )
        end
        if isempty(S.out_p_idx)
            ModelKit.taylor!(
                u, Val(K), S.outer, w.ty, nothing;
                incremental = false, assign_highest_order_only
            )
        else
            tp_out = _route_tp_nonempty(tp, S.out_p_idx, S.out_p_direct, w.p_out, w.tp_out2, w.tp_out4)
            ModelKit.taylor!(
                u, Val(K), S.outer, w.ty, tp_out;
                incremental = false, assign_highest_order_only
            )
        end
        u
    end

    # ---------------------------------------------------------------------------
    # Internal `_IntrinsicSlicedSystem`: F_slice(z; p) = F(u0 + Y z; p)
    # Used as the certifiable target/slice system for intrinsic `SlicedHomotopy`.
    # ---------------------------------------------------------------------------
    struct _IntrinsicSliceSysWork{E}
        Y::Matrix{E}
        u0::Vector{E}
        x::Vector{E}
        U_in::Matrix{E}
        tx1::ModelKit.TaylorVector{1, E}
        tx2::ModelKit.TaylorVector{2, E}
        tx3::ModelKit.TaylorVector{3, E}
        tx4::ModelKit.TaylorVector{4, E}
    end

    mutable struct _IntrinsicSlicedSystem <: AbstractRuntimeSystem
        const F::OpaqueSystem
        const Y::Matrix{ComplexF64}
        const u0::Vector{ComplexF64}
        const dims::Tuple{Int, Int}
        const work::_ElemSlots{
            _IntrinsicSliceSysWork{ComplexF64}, _IntrinsicSliceSysWork{ComplexDF64},
            _IntrinsicSliceSysWork{ComplexQD}, _IntrinsicSliceSysWork{ModelKit.ComplexVec{2}},
            _IntrinsicSliceSysWork{ModelKit.ComplexVec{4}}, _IntrinsicSliceSysWork{ModelKit.ComplexVec{8}},
        }
        cert_cache::Union{Nothing, ModelKit.InterpretedSystem}
    end

    function _IntrinsicSlicedSystem(F, Y::Matrix{ComplexF64}, u0::Vector{ComplexF64})
        F_op = opaque_system(F)
        m_in, n_in = size(F_op)
        size(Y, 1) == n_in && length(u0) == n_in || throw(
            DimensionMismatch(
                "subspace ambient dimension $(length(u0)) != system variables $n_in"
            )
        )
        _IntrinsicSlicedSystem(
            F_op, copy(Y), copy(u0), (m_in, size(Y, 2)),
            _ElemSlots(_IntrinsicSliceSysWork), nothing
        )
    end

    Base.show(io::IO, S::_IntrinsicSlicedSystem) =
        print(io, "_IntrinsicSlicedSystem(", S.dims[1], " equations, ", S.dims[2], " intrinsic variables)")

    @inline Base.size(S::_IntrinsicSlicedSystem) = S.dims
    @inline ModelKit.nparameters(S::_IntrinsicSlicedSystem) = ModelKit.nparameters(S.F)
    ModelKit.parameters(S::_IntrinsicSlicedSystem) = ModelKit.parameters(S.F)

    function worker_system(S::_IntrinsicSlicedSystem)
        cc = S.cert_cache
        _IntrinsicSlicedSystem(
            worker_system(S.F), copy(S.Y), copy(S.u0), S.dims,
            _ElemSlots(_IntrinsicSliceSysWork), cc === nothing ? nothing : worker_system(cc)
        )
    end

    function symbolic_system(S::_IntrinsicSlicedSystem)
        sym = symbolic_system(S.F)
        sym === nothing && return nothing
        vars = ModelKit.variables(sym)
        n_in, k = size(S.Y)
        zvars = ModelKit.Variable[ModelKit.unique_variable(Symbol(:_z, j)) for j in 1:k]
        sub_dict = Dict{ModelKit.Symbolic, Any}()
        for i in 1:n_in
            expr = iszero(S.u0[i]) ? ModelKit.Expression(0) : ModelKit.exactify_lit(S.u0[i])
            has_term = !iszero(S.u0[i])
            for j in 1:k
                yij = S.Y[i, j]
                iszero(yij) && continue
                t = isone(yij) ? ModelKit.Expression(zvars[j]) : ModelKit.exactify_lit(yij) * zvars[j]
                expr = has_term ? (expr + t) : t
                has_term = true
            end
            sub_dict[vars[i]] = expr
        end
        eqs = ModelKit.Expression[ModelKit.subs(e, sub_dict) for e in ModelKit.inline_defs(sym)]
        ModelKit.System(eqs, zvars, ModelKit.parameters(sym))
    end

    function _make_sys_work(::Type{E}, S::_IntrinsicSlicedSystem) where {E}
        m_in, n_in = size(S.F)
        k = size(S.Y, 2)
        YE = E === ComplexF64 ? S.Y : Matrix{E}(undef, n_in, k)
        u0E = E === ComplexF64 ? S.u0 : Vector{E}(undef, n_in)
        if E !== ComplexF64
            @inbounds for j in 1:k, i in 1:n_in
                YE[i, j] = _convert_const(E, S.Y[i, j])
            end
            @inbounds for i in 1:n_in
                u0E[i] = _convert_const(E, S.u0[i])
            end
        end
        _IntrinsicSliceSysWork{E}(
            YE, u0E, zeros(E, n_in), zeros(E, m_in, n_in),
            ModelKit.TaylorVector{1}(E, n_in), ModelKit.TaylorVector{2}(E, n_in),
            ModelKit.TaylorVector{3}(E, n_in), ModelKit.TaylorVector{4}(E, n_in)
        )
    end

    function ModelKit.evaluate!(
            u::Vector{E}, S::_IntrinsicSlicedSystem, z::Vector{E},
            p::Union{Nothing, Vector{E}} = nothing
        ) where {E <: _OpaqueSysElem}
        w = _elem_slot(S, S.work, E)
        Y, u0, x = w.Y, w.u0, w.x
        n_in, k = size(Y)
        @inbounds for i in 1:n_in
            s = u0[i]
            for j in 1:k
                s += Y[i, j] * z[j]
            end
            x[i] = s
        end
        ModelKit.evaluate!(u, S.F, x, p)
        u
    end

    function ModelKit.evaluate_and_jacobian!(
            u::Vector{E}, U::Matrix{E},
            S::_IntrinsicSlicedSystem, z::Vector{E},
            p::Union{Nothing, Vector{E}} = nothing
        ) where {E <: _OpaqueSysElem}
        w = _elem_slot(S, S.work, E)
        Y, u0, x, U_in = w.Y, w.u0, w.x, w.U_in
        n_in, k = size(Y)
        m_in = size(U_in, 1)
        @inbounds for i in 1:n_in
            s = u0[i]
            for j in 1:k
                s += Y[i, j] * z[j]
            end
            x[i] = s
        end
        ModelKit.evaluate_and_jacobian!(u, U_in, S.F, x, p)
        @inbounds for j in 1:k, r in 1:m_in
            s = zero(E)
            for i in 1:n_in
                s += U_in[r, i] * Y[i, j]
            end
            U[r, j] = s
        end
        nothing
    end

    function ModelKit.taylor!(
            u::Union{Vector{E}, ModelKit.TaylorVector{4, E}}, ::Val{K},
            S::_IntrinsicSlicedSystem, tz::ModelKit.TaylorVector{M, E},
            tp::Union{Nothing, Vector{E}, ModelKit.TaylorVector{2, E}, ModelKit.TaylorVector{4, E}} = nothing;
            incremental::Bool = false, assign_highest_order_only::Bool = (u isa Vector)
        ) where {E <: _OpaqueSysElem, K, M}
        w = _elem_slot(S, S.work, E)
        Y, u0 = w.Y, w.u0
        n_in, k = size(Y)
        tx = _pick_tx(w, Val(M))
        txd, tzd = tx.data, tz.data
        @inbounds for i in 1:n_in
            s0 = u0[i]
            for j in 1:k
                s0 += Y[i, j] * tzd[1, j]
            end
            txd[1, i] = s0
            for ord in 2:M
                s = zero(E)
                for j in 1:k
                    s += Y[i, j] * tzd[ord, j]
                end
                txd[ord, i] = s
            end
        end
        ModelKit.taylor!(u, Val(K), S.F, tx, tp; incremental, assign_highest_order_only)
        u
    end

    # ---------------------------------------------------------------------------
    # 5. `LinearBlendHomotopy`: H(x, c) = (1 - c) F(x) + γ c G(x) (`c: 1 → 0`)
    # ---------------------------------------------------------------------------
    struct _LinearBlendWork{E}
        γ::E
        uG::Vector{E}
        UG::Matrix{E}
        tf::ModelKit.TaylorVector{4, E}
        tg::ModelKit.TaylorVector{4, E}
    end

    @doc """
        LinearBlendHomotopy(G, F; gamma = 1)

    Non-parametric [`AbstractHomotopy`](@ref) representing the straight-line homotopy
    `H(x, c) = (1 - c) F(x) + γ c G(x)` from start system `G` (`c = 1`) to target system `F`
    (`c = 0`), backed by [`OpaqueSystem`](@ref). Automatically inherits zero-allocation scalar
    F64/DD/QD tracking, mixed-DD residual polish, 2/4/8-wide SIMD batch tracking, packed SIMD
    chord Newton, and Krawczyk certification when `F` has a symbolic representation.
    """
    struct LinearBlendHomotopy <: AbstractHomotopy
        G::OpaqueSystem
        F::OpaqueSystem
        γ::ComplexF64
        dims::Tuple{Int, Int}
    end

    function _build_linear_blend_homotopy(G_op::OpaqueSystem, F_op::OpaqueSystem, gamma::ComplexF64)
        size(G_op) == size(F_op) || throw(
            DimensionMismatch(
                "start system size $(size(G_op)) differs from target system size $(size(F_op))"
            )
        )
        ModelKit.nparameters(G_op) == 0 && ModelKit.nparameters(F_op) == 0 ||
            throw(ArgumentError("fix parameters before constructing LinearBlendHomotopy"))
        isfinite(gamma) && !iszero(gamma) || throw(ArgumentError("expected a finite nonzero gamma"))
        LinearBlendHomotopy(G_op, F_op, gamma, size(F_op))
    end
    LinearBlendHomotopy(G, F; gamma::Number = 1) =
        _build_linear_blend_homotopy(opaque_system(G), opaque_system(F), ComplexF64(gamma))

    Base.show(io::IO, H::LinearBlendHomotopy) =
        print(io, "LinearBlendHomotopy(", H.dims[1], " equations, ", H.dims[2], " variables)")

    @inline Base.size(H::LinearBlendHomotopy) = H.dims
    @inline homotopy_is_linear_t(::LinearBlendHomotopy) = true
    @inline homotopy_param_dim(::LinearBlendHomotopy) = 0
    @inline can_reverse(::LinearBlendHomotopy) = true
    Base.reverse(H::LinearBlendHomotopy) = LinearBlendHomotopy(H.F, H.G; gamma = inv(H.γ))
    @inline supports_complex_detours(::LinearBlendHomotopy) = true
    @inline allow_batch_schur(::LinearBlendHomotopy) = false
    @inline batch_eval_target(H::LinearBlendHomotopy) = H.F

    worker_homotopy(H::LinearBlendHomotopy) =
        LinearBlendHomotopy(worker_system(H.G), worker_system(H.F), H.γ, H.dims)

    target_system_and_params(H::LinearBlendHomotopy) = (H.F, nothing)
    slice_system_and_params(H::LinearBlendHomotopy, r_e::Real) =
        r_e == 0 ? (H.F, nothing) : (HomotopySliceSystem(H, Float64(r_e)), nothing)

    function make_homotopy_work(::Type{E}, H::LinearBlendHomotopy) where {E}
        m, n = H.dims
        _LinearBlendWork{E}(
            _convert_const(E, H.γ),
            zeros(E, m),
            zeros(E, m, n),
            ModelKit.TaylorVector{4}(E, m),
            ModelKit.TaylorVector{4}(E, m),
        )
    end
    @inline _has_chord_kernel(::Type{LinearBlendHomotopy}) = true
    @inline _static_linear_t(::Type{LinearBlendHomotopy}) = Val(true)
    @inline _static_reuse_eval(::Type{LinearBlendHomotopy}) = Val(true)
    @inline _static_has_eval_res(::Type{LinearBlendHomotopy}) = Val(true)
    @inline _static_has_batch_eval_t(::Type{LinearBlendHomotopy}) = Val(true)
    @inline _segment_type_hint(::Type{LinearBlendHomotopy}) = ChordSegment
    @inline homotopy_work_type(::Type{E}, ::Type{LinearBlendHomotopy}) where {E} = _LinearBlendWork{E}

    function homotopy_eval_and_jac_t!(
            u::Vector{E}, U::Matrix{E}, H::LinearBlendHomotopy,
            x::AbstractVector, c::E, omc::E, w::_LinearBlendWork{E}
        ) where {E}
        gc = w.γ * c
        if E <: Complex && iszero(c)
            ModelKit.evaluate_and_jacobian!(u, U, H.F, x, nothing)
            return nothing
        end
        if E <: Complex && iszero(omc)
            ModelKit.evaluate_and_jacobian!(u, U, H.G, x, nothing)
            if !isone(gc)
                @inbounds for i in eachindex(u)
                    u[i] = gc * u[i]
                end
                @inbounds for idx in eachindex(U)
                    U[idx] = gc * U[idx]
                end
            end
            return nothing
        end
        ModelKit.evaluate_and_jacobian!(u, U, H.F, x, nothing)
        ModelKit.evaluate_and_jacobian!(w.uG, w.UG, H.G, x, nothing)
        uG, UG = w.uG, w.UG
        @inbounds for i in eachindex(u)
            u[i] = omc * u[i] + gc * uG[i]
        end
        @inbounds for idx in eachindex(U)
            U[idx] = omc * U[idx] + gc * UG[idx]
        end
        nothing
    end

    function homotopy_eval_t!(
            u::Vector{E}, H::LinearBlendHomotopy,
            x::AbstractVector, c::E, omc::E, w::_LinearBlendWork{E}
        ) where {E}
        gc = w.γ * c
        if E <: Complex && iszero(c)
            ModelKit.evaluate!(u, H.F, x, nothing)
            return nothing
        end
        if E <: Complex && iszero(omc)
            ModelKit.evaluate!(u, H.G, x, nothing)
            if !isone(gc)
                @inbounds for i in eachindex(u)
                    u[i] = gc * u[i]
                end
            end
            return nothing
        end
        ModelKit.evaluate!(u, H.F, x, nothing)
        ModelKit.evaluate!(w.uG, H.G, x, nothing)
        uG = w.uG
        @inbounds for i in eachindex(u)
            u[i] = omc * u[i] + gc * uG[i]
        end
        nothing
    end

    function homotopy_taylor_t!(
            u::Vector{E}, ::Val{K}, H::LinearBlendHomotopy,
            tx, c0::E, omc0::E, c1::E, w::_LinearBlendWork{E},
            incremental::Bool
        ) where {K, E}
        ModelKit.taylor!(w.tf, Val(K), H.F, tx, nothing, incremental, false)
        ModelKit.taylor!(w.tg, Val(K), H.G, tx, nothing, incremental, false)
        gc0 = w.γ * c0
        gc1 = w.γ * c1
        tf, tg = w.tf.data, w.tg.data
        @inbounds for i in eachindex(u)
            u[i] = omc0 * tf[K + 1, i] + gc0 * tg[K + 1, i] + gc1 * tg[K, i] - c1 * tf[K, i]
        end
        nothing
    end
    @inline homotopy_taylor_t!(
        u::Vector{E}, V::Val{K}, H::LinearBlendHomotopy,
        tx, c0::E, omc0::E, c1::E, w::_LinearBlendWork{E};
        incremental::Bool = false
    ) where {K, E} = homotopy_taylor_t!(u, V, H, tx, c0, omc0, c1, w, incremental)

    # ---------------------------------------------------------------------------
    # Shared inner batch-evaluation eligibility & extended-aux helpers for
    # homotopy wrappers (`ScaledHomotopy`, `PatchedHomotopy`, `SlicedHomotopy`).
    # ---------------------------------------------------------------------------
    function _can_batch_eval_inner(H_in::OpaqueHomotopy, options::TrackerOptions)
        can_batch_track(H_in, options) && return true
        options.residual === :double_double && return false
        options.predictor_order == 3 || return false
        m_in, n_in = size(H_in)
        n_in >= 1 && m_in >= 1 && n_in <= BATCH_MAX_DENSE_N || return false
        H_raw = unwrap_homotopy(H_in)
        if _has_chord_kernel(H_raw)
            return true
        elseif H_raw isa ParameterHomotopy
            return H_raw.path in (:linear, :arc, :geometric) && batch_eval_system(H_raw.F) !== nothing
        elseif _supports_custom_batch(H_raw)
            return _can_batch_eval_inner_custom(H_raw, options)
        end
        false
    end
    _can_batch_eval_inner_custom(::AbstractHomotopy, ::TrackerOptions) = false

    @inline function _outer_batch_dims_ok(m::Int, n::Int, options::TrackerOptions)
        options.residual === :double_double && return false
        options.predictor_order == 3 || return false
        n >= 1 && m >= n || return false
        m > n ? (n <= BATCH_MAX_DENSE_N && m <= BATCH_MAX_OVERDET_M) : (n <= BATCH_MAX_DENSE_N)
    end

    @inline function _ext_buf_type(::Type{ComplexDF64})
        _DDBuffer
    end
    @inline function _ext_buf_type(::Type{ComplexQD})
        _QDBuffer
    end

    @noinline function _init_inner_dd_res!(aux, H_in::OpaqueHomotopy)::DDResidualBuf
        m_in, n_in = size(H_in)
        b = DDResidualBuf(H_in, m_in, n_in)
        aux.inner_res = b
        b
    end
    @inline function _get_inner_dd_res!(aux, H_in::OpaqueHomotopy)::DDResidualBuf
        b = aux.inner_res
        b === nothing ? _init_inner_dd_res!(aux, H_in) : b
    end

    @noinline function _init_inner_ext!(aux, H_in::OpaqueHomotopy, ::Type{E}) where {E}
        m_in, n_in = size(H_in)
        b = Extended{E}(H_in, max(1, m_in), max(1, n_in))
        aux.inner_ext = b
        b
    end
    @inline function _get_inner_ext!(aux, H_in::OpaqueHomotopy, ::Type{ComplexDF64})::_DDBuffer
        b = aux.inner_ext
        b === nothing ? _init_inner_ext!(aux, H_in, ComplexDF64)::_DDBuffer : b
    end
    @inline function _get_inner_ext!(aux, H_in::OpaqueHomotopy, ::Type{ComplexQD})::_QDBuffer
        b = aux.inner_ext
        b === nothing ? _init_inner_ext!(aux, H_in, ComplexQD)::_QDBuffer : b
    end

    # ---------------------------------------------------------------------------
    # 6. `ScaledHomotopy`: H̃(y, c) = c_row ⊙ H(d_col ⊙ y, c)
    # ---------------------------------------------------------------------------
    mutable struct _ScaledHomotopySeg
        seg::Tuple{ComplexF64, ComplexF64}
        const inner_seg::OpaqueSegment
        const x::Vector{ComplexF64}
        const tx1::ModelKit.TaylorVector{1, ComplexF64}
        const tx2::ModelKit.TaylorVector{2, ComplexF64}
        const tx3::ModelKit.TaylorVector{3, ComplexF64}
        const tx4::ModelKit.TaylorVector{4, ComplexF64}
    end

    mutable struct _ScaledHomotopyExt{E, BEXT}
        const c::Vector{E}
        const d::Vector{E}
        const x::Vector{E}
        const tx1::ModelKit.TaylorVector{1, E}
        const tx2::ModelKit.TaylorVector{2, E}
        const tx3::ModelKit.TaylorVector{3, E}
        const tx4::ModelKit.TaylorVector{4, E}
        inner_res::Union{Nothing, DDResidualBuf}
        inner_ext::Union{Nothing, BEXT}
    end

    struct _ScaledBatchWork{N}
        W_in::BatchWorkspace{N}
        c::Vector{ModelKit.ComplexVec{N}}
        d::Vector{ModelKit.ComplexVec{N}}
    end

    @doc """
        ScaledHomotopy(H, row_scale, col_scale)
        ScaledHomotopy(H; row_scale = ones(size(H, 1)), col_scale = ones(size(H, 2)))

    Non-parametric runtime homotopy wrapper `H̃(y, c) = row_scale ⊙ H(col_scale ⊙ y, c)` around
    any [`AbstractHomotopy`](@ref) `H` (stored as an [`OpaqueHomotopy`](@ref)). Supports
    scalar F64/mixed-DD/DD/QD tracking, 2/4/8-wide SIMD batch tracking, packed chord Newton,
    and Krawczyk certification. Use `scale_point(H̃, x)` and `unscale_point(H̃, y)` to map
    between original `x` and scaled `y` coordinates.
    """
    struct ScaledHomotopy <: AbstractHomotopy
        inner::OpaqueHomotopy
        c::Vector{ComplexF64}
        d::Vector{ComplexF64}
    end

    function _build_scaled_homotopy(
            H_op::OpaqueHomotopy, row_scale::AbstractVector,
            col_scale::AbstractVector
        )
        m, n = size(H_op)
        c = _check_scale_vec(row_scale, m, "row_scale")
        d = _check_scale_vec(col_scale, n, "col_scale")
        ScaledHomotopy(H_op, c, d)
    end
    ScaledHomotopy(H::AbstractHomotopy, row_scale::AbstractVector, col_scale::AbstractVector) =
        _build_scaled_homotopy(solver_homotopy(H), row_scale, col_scale)
    function ScaledHomotopy(H::AbstractHomotopy; row_scale = nothing, col_scale = nothing)
        H_op = solver_homotopy(H)
        m, n = size(H_op)
        c = row_scale === nothing ? ones(ComplexF64, m) : row_scale
        d = col_scale === nothing ? ones(ComplexF64, n) : col_scale
        _build_scaled_homotopy(H_op, c, d)
    end

    scale_point(H::ScaledHomotopy, x::AbstractVector) = ComplexF64[ComplexF64(x[j]) / H.d[j] for j in eachindex(H.d)]
    unscale_point(H::ScaledHomotopy, y::AbstractVector) = ComplexF64[H.d[j] * ComplexF64(y[j]) for j in eachindex(H.d)]

    Base.show(io::IO, H::ScaledHomotopy) =
        print(io, "ScaledHomotopy(", size(H, 1), " equations, ", size(H, 2), " variables)")

    @inline Base.size(H::ScaledHomotopy) = size(H.inner)
    @inline homotopy_is_linear_t(H::ScaledHomotopy) = homotopy_is_linear_t(H.inner)
    @inline homotopy_param_dim(::ScaledHomotopy) = 0
    @inline can_reverse(H::ScaledHomotopy) = can_reverse(H.inner)
    Base.reverse(H::ScaledHomotopy) = ScaledHomotopy(reverse(H.inner), copy(H.c), copy(H.d))
    @inline supports_complex_detours(H::ScaledHomotopy) = supports_complex_detours(H.inner)
    @inline supports_extended_precision(H::ScaledHomotopy) = supports_extended_precision(H.inner)
    @inline _has_reuse_homotopy_eval(H::ScaledHomotopy) = _has_reuse_homotopy_eval(H.inner)
    @inline _supports_narrow_batch(H::ScaledHomotopy) = _supports_narrow_batch(H.inner)
    @inline allow_batch_schur(::ScaledHomotopy) = false
    @inline _has_chord_kernel(::Type{<:ScaledHomotopy}) = false
    @inline _static_has_eval_res(::Type{<:ScaledHomotopy}) = Val(true)
    @inline _supports_custom_batch(::ScaledHomotopy) = true
    @inline _supports_batch_eval_values(::ScaledHomotopy, bw::_ScaledBatchWork) = _has_batch_eval_values(bw.W_in)

    has_worker_homotopy(H::ScaledHomotopy) = has_worker_homotopy(H.inner)
    worker_homotopy(H::ScaledHomotopy) = ScaledHomotopy(worker_homotopy(H.inner), copy(H.c), copy(H.d))
    retarget_homotopy!(H::ScaledHomotopy, p::AbstractVector, q::AbstractVector) =
        (retarget_homotopy!(H.inner, p, q); H)
    set_active_path!(H::ScaledHomotopy, i::Int) = set_active_path!(H.inner, i)
    set_active_start!(H::ScaledHomotopy, x) = set_active_start!(H.inner, x)

    function target_system_and_params(H::ScaledHomotopy)
        F_t, q_t = target_system_and_params(H.inner)
        (ScaledSystem(F_t, H.c, H.d), q_t)
    end
    function slice_system_and_params(H::ScaledHomotopy, r_e::Real)
        r_e == 0 && return target_system_and_params(H)
        F_s, q_s = slice_system_and_params(H.inner, r_e)
        (ScaledSystem(F_s, H.c, H.d), q_s)
    end
    slice_params_ext(H::ScaledHomotopy, r_e::Real) = slice_params_ext(H.inner, r_e)

    function make_segment(H::ScaledHomotopy)
        _, n = size(H)
        iseg = make_segment(H.inner)
        _ScaledHomotopySeg(
            segment_endpoints(iseg), iseg, zeros(ComplexF64, n),
            ModelKit.TaylorVector{1}(ComplexF64, n), ModelKit.TaylorVector{2}(ComplexF64, n),
            ModelKit.TaylorVector{3}(ComplexF64, n), ModelKit.TaylorVector{4}(ComplexF64, n)
        )
    end

    function set_segment!(S::_ScaledHomotopySeg, H::ScaledHomotopy, ca::Number, cb::Number)
        set_segment!(S.inner_seg, H.inner, ca, cb)
        S.seg = (ComplexF64(ca), ComplexF64(cb))
        S
    end
    function set_remaining!(S::_ScaledHomotopySeg, H::ScaledHomotopy, at)
        set_remaining!(S.inner_seg, H.inner, at)
        S
    end

    function make_extended_aux(::Type{E}, H::ScaledHomotopy) where {E}
        _, n = size(H)
        cE = E[_convert_const(E, v) for v in H.c]
        dE = E[_convert_const(E, v) for v in H.d]
        _ScaledHomotopyExt{E, _ext_buf_type(E)}(
            cE, dE, zeros(E, n),
            ModelKit.TaylorVector{1}(E, n), ModelKit.TaylorVector{2}(E, n),
            ModelKit.TaylorVector{3}(E, n), ModelKit.TaylorVector{4}(E, n),
            nothing, nothing
        )
    end

    function _homotopy_eval_and_jac!(
            u::Vector{ComplexF64}, U::Matrix{ComplexF64},
            H::ScaledHomotopy, S::_ScaledHomotopySeg, y::AbstractVector, at, ::Nothing,
            reuse_at::Bool
        )
        c, d, x = H.c, H.d, S.x
        @inbounds for j in eachindex(x)
            x[j] = d[j] * y[j]
        end
        _homotopy_eval_and_jac!(u, U, H.inner, S.inner_seg, x, at, nothing, reuse_at)
        m, n = size(U)
        @inbounds for j in 1:n
            dj = d[j]
            for i in 1:m
                U[i, j] = (c[i] * dj) * U[i, j]
            end
        end
        @inbounds for i in 1:m
            u[i] = c[i] * u[i]
        end
        nothing
    end
    @inline homotopy_eval_and_jac!(
        u::Vector{ComplexF64}, U::Matrix{ComplexF64},
        H::ScaledHomotopy, S::_ScaledHomotopySeg, y::AbstractVector, at, ::Nothing = nothing;
        reuse_at::Bool = false
    ) =
        _homotopy_eval_and_jac!(u, U, H, S, y, at, nothing, reuse_at)

    function _homotopy_eval_and_jac!(
            u::Vector{E}, U::Matrix{E}, H::ScaledHomotopy,
            S::_ScaledHomotopySeg, y::Vector{E}, at, B::Extended{E}, reuse_at::Bool
        ) where {E}
        aux = B.aux::_ScaledHomotopyExt{E, _ext_buf_type(E)}
        ib = _get_inner_ext!(aux, H.inner, E)
        c, d, x = aux.c, aux.d, aux.x
        @inbounds for j in eachindex(x)
            x[j] = d[j] * y[j]
        end
        _homotopy_eval_and_jac!(u, U, H.inner, S.inner_seg, x, at, ib, reuse_at)
        m, n = size(U)
        @inbounds for j in 1:n
            dj = d[j]
            for i in 1:m
                U[i, j] = (c[i] * dj) * U[i, j]
            end
        end
        @inbounds for i in 1:m
            u[i] = c[i] * u[i]
        end
        nothing
    end
    @inline homotopy_eval_and_jac!(
        u::Vector{E}, U::Matrix{E}, H::ScaledHomotopy,
        S::_ScaledHomotopySeg, y::Vector{E}, at, B::Extended{E};
        reuse_at::Bool = false
    ) where {E} =
        _homotopy_eval_and_jac!(u, U, H, S, y, at, B, reuse_at)

    function homotopy_eval!(
            u::Vector{ComplexF64}, H::ScaledHomotopy, S::_ScaledHomotopySeg,
            y::AbstractVector, at, ::Nothing = nothing; reuse_at::Bool = false
        )
        c, d, x = H.c, H.d, S.x
        @inbounds for j in eachindex(x)
            x[j] = d[j] * y[j]
        end
        homotopy_eval!(u, H.inner, S.inner_seg, x, at, nothing; reuse_at)
        @inbounds for i in eachindex(u)
            u[i] = c[i] * u[i]
        end
        nothing
    end

    function homotopy_eval!(
            u::Vector{ComplexDF64}, H::ScaledHomotopy, S::_ScaledHomotopySeg,
            y::Vector{ComplexDF64}, at, B::DDResidualBuf; reuse_at::Bool = false
        )
        aux = B.aux::_ScaledHomotopyExt{ComplexDF64, _DDBuffer}
        ib = _get_inner_dd_res!(aux, H.inner)
        c, d, x = aux.c, aux.d, aux.x
        @inbounds for j in eachindex(x)
            x[j] = d[j] * y[j]
        end
        homotopy_eval!(u, H.inner, S.inner_seg, x, at, ib; reuse_at)
        @inbounds for i in eachindex(u)
            u[i] = c[i] * u[i]
        end
        nothing
    end

    function homotopy_eval!(
            u::Vector{E}, H::ScaledHomotopy, S::_ScaledHomotopySeg,
            y::Vector{E}, at, B::Extended{E}; reuse_at::Bool = false
        ) where {E}
        aux = B.aux::_ScaledHomotopyExt{E, _ext_buf_type(E)}
        ib = _get_inner_ext!(aux, H.inner, E)
        c, d, x = aux.c, aux.d, aux.x
        @inbounds for j in eachindex(x)
            x[j] = d[j] * y[j]
        end
        homotopy_eval!(u, H.inner, S.inner_seg, x, at, ib; reuse_at)
        @inbounds for i in eachindex(u)
            u[i] = c[i] * u[i]
        end
        nothing
    end

    @inline _homotopy_prepare_taylor!(
        H::ScaledHomotopy, S::_ScaledHomotopySeg, at, ::Nothing,
        reuse_at::Bool
    ) =
        _homotopy_prepare_taylor!(H.inner, S.inner_seg, at, nothing, reuse_at)
    @inline homotopy_prepare_taylor!(
        H::ScaledHomotopy, S::_ScaledHomotopySeg, at, ::Nothing = nothing;
        reuse_at::Bool = false
    ) =
        _homotopy_prepare_taylor!(H, S, at, nothing, reuse_at)

    @inline function _homotopy_prepare_taylor!(
            H::ScaledHomotopy, S::_ScaledHomotopySeg, at,
            B::Extended{E}, reuse_at::Bool
        ) where {E}
        aux = B.aux::_ScaledHomotopyExt{E, _ext_buf_type(E)}
        ib = _get_inner_ext!(aux, H.inner, E)
        _homotopy_prepare_taylor!(H.inner, S.inner_seg, at, ib, reuse_at)
    end
    @inline homotopy_prepare_taylor!(
        H::ScaledHomotopy, S::_ScaledHomotopySeg, at, B::Extended;
        reuse_at::Bool = false
    ) =
        _homotopy_prepare_taylor!(H, S, at, B, reuse_at)

    function homotopy_taylor!(
            u::Vector{ComplexF64}, ::Val{K}, H::ScaledHomotopy,
            S::_ScaledHomotopySeg, ty::ModelKit.TaylorVector{M, ComplexF64}, at, ::Nothing,
            incremental::Bool
        ) where {K, M}
        c, d = H.c, H.d
        tx = _pick_tx(S, Val(M))
        txd, tyd = tx.data, ty.data
        @inbounds for j in eachindex(d)
            dj = d[j]
            for r in 1:M
                txd[r, j] = dj * tyd[r, j]
            end
        end
        homotopy_taylor!(u, Val(K), H.inner, S.inner_seg, tx, at, nothing, incremental)
        @inbounds for i in eachindex(u)
            u[i] = c[i] * u[i]
        end
        nothing
    end
    @inline homotopy_taylor!(
        u::Vector{ComplexF64}, V::Val{K}, H::ScaledHomotopy,
        S::_ScaledHomotopySeg, ty::ModelKit.TaylorVector{M, ComplexF64}, at, ::Nothing = nothing;
        incremental::Bool = false
    ) where {K, M} = homotopy_taylor!(u, V, H, S, ty, at, nothing, incremental)

    function homotopy_taylor!(
            u::Vector{E}, ::Val{K}, H::ScaledHomotopy, S::_ScaledHomotopySeg,
            ty::ModelKit.TaylorVector{M, E}, at, B::Extended{E},
            incremental::Bool
        ) where {K, M, E}
        aux = B.aux::_ScaledHomotopyExt{E, _ext_buf_type(E)}
        ib = _get_inner_ext!(aux, H.inner, E)
        c, d = aux.c, aux.d
        tx = _pick_tx(aux, Val(M))
        txd, tyd = tx.data, ty.data
        @inbounds for j in eachindex(d)
            dj = d[j]
            for r in 1:M
                txd[r, j] = dj * tyd[r, j]
            end
        end
        homotopy_taylor!(u, Val(K), H.inner, S.inner_seg, tx, at, ib, incremental)
        @inbounds for i in eachindex(u)
            u[i] = c[i] * u[i]
        end
        nothing
    end
    @inline homotopy_taylor!(
        u::Vector{E}, V::Val{K}, H::ScaledHomotopy, S::_ScaledHomotopySeg,
        ty::ModelKit.TaylorVector{M, E}, at, B::Extended{E};
        incremental::Bool = false
    ) where {K, M, E} = homotopy_taylor!(u, V, H, S, ty, at, B, incremental)

    # SIMD batch bridge for `ScaledHomotopy`
    _can_batch_eval_inner_custom(H::ScaledHomotopy, options::TrackerOptions) =
        _can_batch_eval_inner(H.inner, options)

    function can_batch_track(H::ScaledHomotopy, options::TrackerOptions)
        m, n = size(H)
        _outer_batch_dims_ok(m, n, options) && _can_batch_eval_inner(H.inner, options)
    end

    function make_batch_work(::Type{ModelKit.ComplexVec{N}}, H::ScaledHomotopy) where {N}
        T = ModelKit.ComplexVec{N}
        W_in = BatchWorkspace(H.inner, Val(N))
        c8 = T[T(v) for v in H.c]
        d8 = T[T(v) for v in H.d]
        _ScaledBatchWork{N}(W_in, c8, d8)
    end

    function init_batch_homotopy!(W::BatchWorkspace{N}, H::ScaledHomotopy) where {N}
        bw = W.batch_work::_ScaledBatchWork{N}
        init_batch_homotopy!(bw.W_in, H.inner)
        nothing
    end

    @inline function set_batch_chord!(
            W::BatchWorkspace{N}, H::ScaledHomotopy,
            ca::Float64, cb::Float64, is_chord::Bool
        ) where {N}
        bw = W.batch_work::_ScaledBatchWork{N}
        set_batch_chord!(bw.W_in, H.inner, ca, cb, is_chord)
        nothing
    end

    @inline function pack_batch_homotopy!(
            W::BatchWorkspace{N}, H::ScaledHomotopy,
            ca::Float64, cb::Float64, is_chord::Bool, for_taylor::Bool
        ) where {N}
        bw = W.batch_work::_ScaledBatchWork{N}
        W_in = bw.W_in
        r_src, r_dst = W.r_buf, W_in.r_buf
        @inbounds for w in 1:N
            r_dst[w] = r_src[w]
        end
        pack_batch_homotopy!(W_in, H.inner, ca, cb, is_chord, for_taylor)
        nothing
    end

    function batch_eval_and_jac!(W::BatchWorkspace{N}, H::ScaledHomotopy) where {N}
        bw = W.batch_work::_ScaledBatchWork{N}
        W_in, c, d = bw.W_in, bw.c, bw.d
        x_in, x_out = W_in.x8, W.x8
        @inbounds for j in eachindex(x_in)
            x_in[j] = d[j] * x_out[j]
        end
        batch_eval_and_jac!(W_in, H.inner)
        W_in.scale_c === nothing || _scale_u_and_U!(W_in)
        u_in, U_in = W_in.u8, W_in.U8
        u_out, U_out = W.u8, W.U8
        m, n = size(U_out)
        @inbounds for j in 1:n
            dj = d[j]
            for i in 1:m
                U_out[i, j] = (c[i] * dj) * U_in[i, j]
            end
        end
        @inbounds for i in 1:m
            u_out[i] = c[i] * u_in[i]
        end
        nothing
    end

    function batch_eval_values!(
            W::BatchWorkspace{N}, H::ScaledHomotopy,
            u::Vector{ModelKit.ComplexVec{N}}, x::Vector{ModelKit.ComplexVec{N}},
            first_call::Bool
        ) where {N}
        bw = W.batch_work::_ScaledBatchWork{N}
        W_in, c, d = bw.W_in, bw.c, bw.d
        x_in = W_in.x8
        @inbounds for j in eachindex(x_in)
            x_in[j] = d[j] * x[j]
        end
        _batch_values!(W_in, W_in.u8, x_in, first_call)
        W_in.scale_c === nothing || _scale_u!(W_in)
        u_in = W_in.u8
        @inbounds for i in eachindex(u)
            u[i] = c[i] * u_in[i]
        end
        nothing
    end

    function batch_taylor!(
            W::BatchWorkspace{N}, H::ScaledHomotopy, ::Val{K},
            ty::ModelKit.TaylorVector{K, ModelKit.ComplexVec{N}},
            incremental::Bool
        ) where {N, K}
        bw = W.batch_work::_ScaledBatchWork{N}
        W_in, c, d = bw.W_in, bw.c, bw.d
        tx_in = _batch_tx(W_in, Val(K))
        txd, tyd = tx_in.data, ty.data
        @inbounds for j in eachindex(d)
            dj = d[j]
            for r in 1:K
                txd[r, j] = dj * tyd[r, j]
            end
        end
        batch_taylor!(W_in, H.inner, Val(K), tx_in, incremental)
        W_in.scale_c === nothing || _scale_u!(W_in)
        u_in, u_out = W_in.u8, W.u8
        @inbounds for i in eachindex(u_out)
            u_out[i] = c[i] * u_in[i]
        end
        nothing
    end
    @inline batch_taylor!(
        W::BatchWorkspace{N}, H::ScaledHomotopy, V::Val{K},
        ty::ModelKit.TaylorVector{K, ModelKit.ComplexVec{N}};
        incremental::Bool = false
    ) where {N, K} = batch_taylor!(W, H, V, ty, incremental)

    # ---------------------------------------------------------------------------
    # 7. `PatchedHomotopy`: H̃(x, c) = [H(x, c); A x - b] with in-place `set_patches!`
    # ---------------------------------------------------------------------------
    mutable struct _PatchedHomotopySeg
        seg::Tuple{ComplexF64, ComplexF64}
        const inner_seg::OpaqueSegment
        const u_in::Vector{ComplexF64}
        const U_in::Matrix{ComplexF64}
    end

    mutable struct _PatchedHomotopyExt{E, BEXT}
        const A::Matrix{E}
        const b::Vector{E}
        const u_in::Vector{E}
        const U_in::Matrix{E}
        ver::Int
        inner_res::Union{Nothing, DDResidualBuf}
        inner_ext::Union{Nothing, BEXT}
    end

    mutable struct _PatchedBatchWork{N}
        const W_in::BatchWorkspace{N}
        const A::Matrix{ModelKit.ComplexVec{N}}
        const b::Vector{ModelKit.ComplexVec{N}}
        ver::Int
    end

    @doc """
        PatchedHomotopy(H, A[, b])
        PatchedHomotopy(H, v::AbstractVector[, b = 1.0])
        PatchedHomotopy(H, patches::AbstractVector{<:AbstractVector})

    Non-parametric runtime homotopy wrapper appending linear patch equations `A x - b = 0`
    (default `b = ones`) to any [`AbstractHomotopy`](@ref) `H` (including underdetermined
    homogeneous homotopies). Update patches in place with `set_patches!(H, A_new[, b_new])`.
    """
    mutable struct PatchedHomotopy <: AbstractHomotopy
        const inner::OpaqueHomotopy
        const A::Matrix{ComplexF64}
        const b::Vector{ComplexF64}
        const dims::Tuple{Int, Int}
        version::Int
    end

    function _build_patched_homotopy(H_op::OpaqueHomotopy, A::AbstractMatrix, b::AbstractVector)
        m_in, n = size(H_op)
        Am, bv = _normalize_patch_Ab(A, b, n)
        PatchedHomotopy(H_op, Am, bv, (m_in + size(Am, 1), n), 1)
    end
    PatchedHomotopy(
        H::AbstractHomotopy, A::AbstractMatrix,
        b::AbstractVector = ones(ComplexF64, size(A, 1))
    ) =
        _build_patched_homotopy(solver_homotopy(H), A, b)
    function PatchedHomotopy(H::AbstractHomotopy, v::AbstractVector{<:Number}, b::Number = 1.0)
        n = length(v)
        A = Matrix{ComplexF64}(undef, 1, n)
        @inbounds for j in 1:n
            A[1, j] = ComplexF64(v[j])
        end
        _build_patched_homotopy(solver_homotopy(H), A, ComplexF64[ComplexF64(b)])
    end
    function PatchedHomotopy(H::AbstractHomotopy, patches::AbstractVector{<:AbstractVector})
        H_op = solver_homotopy(H)
        isempty(patches) && return _build_patched_homotopy(H_op, zeros(ComplexF64, 0, size(H_op, 2)), ComplexF64[])
        k = length(patches)
        n = length(patches[1])
        A = Matrix{ComplexF64}(undef, k, n)
        for i in 1:k
            length(patches[i]) == n || throw(DimensionMismatch("patch $i has length $(length(patches[i])), expected $n"))
            @inbounds for j in 1:n
                A[i, j] = ComplexF64(patches[i][j])
            end
        end
        _build_patched_homotopy(H_op, A, ones(ComplexF64, k))
    end

    function set_patches!(
            H::PatchedHomotopy, A_new::AbstractMatrix,
            b_new::AbstractVector = ones(ComplexF64, size(A_new, 1))
        )
        size(A_new) == size(H.A) || throw(
            DimensionMismatch(
                "expected patch matrix of size $(size(H.A)), got $(size(A_new))"
            )
        )
        length(b_new) == length(H.b) || throw(
            DimensionMismatch(
                "expected patch RHS of length $(length(H.b)), got $(length(b_new))"
            )
        )
        @inbounds for j in axes(H.A, 2), i in axes(H.A, 1)
            H.A[i, j] = ComplexF64(A_new[i, j])
        end
        @inbounds for i in eachindex(H.b)
            H.b[i] = ComplexF64(b_new[i])
        end
        H.version += 1
        H
    end
    function set_patches!(H::PatchedHomotopy, v::AbstractVector{<:Number}, b::Number = 1.0)
        size(H.A) == (1, length(v)) || throw(
            DimensionMismatch(
                "expected 1×$(length(v)) patch, got $(size(H.A))"
            )
        )
        @inbounds for j in eachindex(v)
            H.A[1, j] = ComplexF64(v[j])
        end
        H.b[1] = ComplexF64(b)
        H.version += 1
        H
    end

    Base.show(io::IO, H::PatchedHomotopy) =
        print(
        io, "PatchedHomotopy(", H.dims[1], " equations (", size(H.inner, 1), " + ",
        size(H.A, 1), " patches), ", H.dims[2], " variables)"
    )

    @inline Base.size(H::PatchedHomotopy) = H.dims
    @inline homotopy_is_linear_t(H::PatchedHomotopy) = homotopy_is_linear_t(H.inner)
    @inline homotopy_param_dim(::PatchedHomotopy) = 0
    @inline can_reverse(H::PatchedHomotopy) = can_reverse(H.inner)
    Base.reverse(H::PatchedHomotopy) = PatchedHomotopy(reverse(H.inner), copy(H.A), copy(H.b))
    @inline supports_complex_detours(H::PatchedHomotopy) = supports_complex_detours(H.inner)
    @inline supports_extended_precision(H::PatchedHomotopy) = supports_extended_precision(H.inner)
    @inline _has_reuse_homotopy_eval(H::PatchedHomotopy) = _has_reuse_homotopy_eval(H.inner)
    @inline _supports_narrow_batch(H::PatchedHomotopy) = _supports_narrow_batch(H.inner)
    @inline allow_batch_schur(::PatchedHomotopy) = false
    @inline _has_chord_kernel(::Type{<:PatchedHomotopy}) = false
    @inline _static_has_eval_res(::Type{<:PatchedHomotopy}) = Val(true)
    @inline _supports_custom_batch(::PatchedHomotopy) = true
    @inline _supports_batch_eval_values(::PatchedHomotopy, bw::_PatchedBatchWork) = _has_batch_eval_values(bw.W_in)

    has_worker_homotopy(H::PatchedHomotopy) = has_worker_homotopy(H.inner)
    worker_homotopy(H::PatchedHomotopy) =
        PatchedHomotopy(worker_homotopy(H.inner), copy(H.A), copy(H.b), H.dims, H.version)
    retarget_homotopy!(H::PatchedHomotopy, p::AbstractVector, q::AbstractVector) =
        (retarget_homotopy!(H.inner, p, q); H)
    set_active_path!(H::PatchedHomotopy, i::Int) = set_active_path!(H.inner, i)
    set_active_start!(H::PatchedHomotopy, x) = set_active_start!(H.inner, x)

    function target_system_and_params(H::PatchedHomotopy)
        F_t, q_t = target_system_and_params(H.inner)
        (PatchedSystem(F_t, H.A, H.b), q_t)
    end
    function slice_system_and_params(H::PatchedHomotopy, r_e::Real)
        r_e == 0 && return target_system_and_params(H)
        F_s, q_s = slice_system_and_params(H.inner, r_e)
        (PatchedSystem(F_s, H.A, H.b), q_s)
    end
    slice_params_ext(H::PatchedHomotopy, r_e::Real) = slice_params_ext(H.inner, r_e)

    function make_segment(H::PatchedHomotopy)
        m_in, n = size(H.inner)
        iseg = make_segment(H.inner)
        _PatchedHomotopySeg(
            segment_endpoints(iseg), iseg,
            zeros(ComplexF64, m_in), zeros(ComplexF64, m_in, n)
        )
    end
    function set_segment!(S::_PatchedHomotopySeg, H::PatchedHomotopy, ca::Number, cb::Number)
        set_segment!(S.inner_seg, H.inner, ca, cb)
        S.seg = (ComplexF64(ca), ComplexF64(cb))
        S
    end
    function set_remaining!(S::_PatchedHomotopySeg, H::PatchedHomotopy, at)
        set_remaining!(S.inner_seg, H.inner, at)
        S
    end

    function make_extended_aux(::Type{E}, H::PatchedHomotopy) where {E}
        m_in, n = size(H.inner)
        k = size(H.A, 1)
        AE = Matrix{E}(undef, k, n)
        bE = Vector{E}(undef, k)
        @inbounds for j in 1:n, i in 1:k
            AE[i, j] = _convert_const(E, H.A[i, j])
        end
        @inbounds for i in 1:k
            bE[i] = _convert_const(E, H.b[i])
        end
        _PatchedHomotopyExt{E, _ext_buf_type(E)}(
            AE, bE, zeros(E, m_in), zeros(E, m_in, n),
            H.version, nothing, nothing
        )
    end

    @noinline function _sync_patched_Ab!(
            dst_A::Matrix{E}, dst_b::Vector{E},
            src_A::Matrix{ComplexF64}, src_b::Vector{ComplexF64}
        ) where {E}
        @inbounds for j in axes(src_A, 2), i in axes(src_A, 1)
            dst_A[i, j] = _convert_const(E, src_A[i, j])
        end
        @inbounds for i in eachindex(src_b)
            dst_b[i] = _convert_const(E, src_b[i])
        end
        nothing
    end

    @inline function _ensure_patched_synced!(aux::_PatchedHomotopyExt, H::PatchedHomotopy)
        if aux.ver != H.version
            _sync_patched_Ab!(aux.A, aux.b, H.A, H.b)
            aux.ver = H.version
        end
        aux
    end
    @inline function _ensure_patched_synced!(bw::_PatchedBatchWork, H::PatchedHomotopy)
        if bw.ver != H.version
            _sync_patched_Ab!(bw.A, bw.b, H.A, H.b)
            bw.ver = H.version
        end
        bw
    end

    @inline function _append_patch_eval!(
            u::Vector{E}, u_in::Vector{E}, A::Matrix{E},
            b::Vector{E}, x::AbstractVector, m_in::Int
        ) where {E}
        k, n = size(A)
        @inbounds for i in 1:m_in
            u[i] = u_in[i]
        end
        @inbounds for r in 1:k
            s = -b[r]
            for j in 1:n
                s += A[r, j] * x[j]
            end
            u[m_in + r] = s
        end
        nothing
    end

    @inline function _append_patch_eval_jac!(
            u::Vector{E}, U::Matrix{E}, u_in::Vector{E},
            U_in::Matrix{E}, A::Matrix{E}, b::Vector{E}, x::AbstractVector, m_in::Int
        ) where {E}
        k, n = size(A)
        @inbounds for i in 1:m_in
            u[i] = u_in[i]
        end
        @inbounds for j in 1:n, i in 1:m_in
            U[i, j] = U_in[i, j]
        end
        @inbounds for r in 1:k
            s = -b[r]
            row = m_in + r
            for j in 1:n
                a = A[r, j]
                s += a * x[j]
                U[row, j] = a
            end
            u[row] = s
        end
        nothing
    end

    @inline function _append_patch_taylor!(
            u::Vector{E}, u_in::Vector{E}, A::Matrix{E},
            tx::ModelKit.TaylorVector{M, E}, ::Val{K}, m_in::Int
        ) where {E, K, M}
        k, n = size(A)
        @inbounds for i in 1:m_in
            u[i] = u_in[i]
        end
        if K + 1 <= M
            txd = tx.data
            @inbounds for r in 1:k
                s = zero(E)
                for j in 1:n
                    s += A[r, j] * txd[K + 1, j]
                end
                u[m_in + r] = s
            end
        else
            z = zero(E)
            @inbounds for r in 1:k
                u[m_in + r] = z
            end
        end
        nothing
    end

    function _homotopy_eval_and_jac!(
            u::Vector{ComplexF64}, U::Matrix{ComplexF64},
            H::PatchedHomotopy, S::_PatchedHomotopySeg, x::AbstractVector, at, ::Nothing,
            reuse_at::Bool
        )
        _homotopy_eval_and_jac!(S.u_in, S.U_in, H.inner, S.inner_seg, x, at, nothing, reuse_at)
        _append_patch_eval_jac!(u, U, S.u_in, S.U_in, H.A, H.b, x, length(S.u_in))
    end
    @inline homotopy_eval_and_jac!(
        u::Vector{ComplexF64}, U::Matrix{ComplexF64},
        H::PatchedHomotopy, S::_PatchedHomotopySeg, x::AbstractVector, at, ::Nothing = nothing;
        reuse_at::Bool = false
    ) =
        _homotopy_eval_and_jac!(u, U, H, S, x, at, nothing, reuse_at)

    function _homotopy_eval_and_jac!(
            u::Vector{E}, U::Matrix{E}, H::PatchedHomotopy,
            S::_PatchedHomotopySeg, x::Vector{E}, at, B::Extended{E}, reuse_at::Bool
        ) where {E}
        aux = _ensure_patched_synced!(B.aux::_PatchedHomotopyExt{E, _ext_buf_type(E)}, H)
        ib = _get_inner_ext!(aux, H.inner, E)
        _homotopy_eval_and_jac!(aux.u_in, aux.U_in, H.inner, S.inner_seg, x, at, ib, reuse_at)
        _append_patch_eval_jac!(u, U, aux.u_in, aux.U_in, aux.A, aux.b, x, length(aux.u_in))
    end
    @inline homotopy_eval_and_jac!(
        u::Vector{E}, U::Matrix{E}, H::PatchedHomotopy,
        S::_PatchedHomotopySeg, x::Vector{E}, at, B::Extended{E};
        reuse_at::Bool = false
    ) where {E} =
        _homotopy_eval_and_jac!(u, U, H, S, x, at, B, reuse_at)

    function homotopy_eval!(
            u::Vector{ComplexF64}, H::PatchedHomotopy, S::_PatchedHomotopySeg,
            x::AbstractVector, at, ::Nothing = nothing; reuse_at::Bool = false
        )
        homotopy_eval!(S.u_in, H.inner, S.inner_seg, x, at, nothing; reuse_at)
        _append_patch_eval!(u, S.u_in, H.A, H.b, x, length(S.u_in))
    end

    function homotopy_eval!(
            u::Vector{ComplexDF64}, H::PatchedHomotopy, S::_PatchedHomotopySeg,
            x::Vector{ComplexDF64}, at, B::DDResidualBuf; reuse_at::Bool = false
        )
        aux = _ensure_patched_synced!(B.aux::_PatchedHomotopyExt{ComplexDF64, _DDBuffer}, H)
        ib = _get_inner_dd_res!(aux, H.inner)
        homotopy_eval!(aux.u_in, H.inner, S.inner_seg, x, at, ib; reuse_at)
        _append_patch_eval!(u, aux.u_in, aux.A, aux.b, x, length(aux.u_in))
    end

    function homotopy_eval!(
            u::Vector{E}, H::PatchedHomotopy, S::_PatchedHomotopySeg,
            x::Vector{E}, at, B::Extended{E}; reuse_at::Bool = false
        ) where {E}
        aux = _ensure_patched_synced!(B.aux::_PatchedHomotopyExt{E, _ext_buf_type(E)}, H)
        ib = _get_inner_ext!(aux, H.inner, E)
        homotopy_eval!(aux.u_in, H.inner, S.inner_seg, x, at, ib; reuse_at)
        _append_patch_eval!(u, aux.u_in, aux.A, aux.b, x, length(aux.u_in))
    end

    @inline _homotopy_prepare_taylor!(
        H::PatchedHomotopy, S::_PatchedHomotopySeg, at, ::Nothing,
        reuse_at::Bool
    ) =
        _homotopy_prepare_taylor!(H.inner, S.inner_seg, at, nothing, reuse_at)
    @inline homotopy_prepare_taylor!(
        H::PatchedHomotopy, S::_PatchedHomotopySeg, at, ::Nothing = nothing;
        reuse_at::Bool = false
    ) =
        _homotopy_prepare_taylor!(H, S, at, nothing, reuse_at)

    @inline function _homotopy_prepare_taylor!(
            H::PatchedHomotopy, S::_PatchedHomotopySeg, at,
            B::Extended{E}, reuse_at::Bool
        ) where {E}
        aux = B.aux::_PatchedHomotopyExt{E, _ext_buf_type(E)}
        ib = _get_inner_ext!(aux, H.inner, E)
        _homotopy_prepare_taylor!(H.inner, S.inner_seg, at, ib, reuse_at)
    end
    @inline homotopy_prepare_taylor!(
        H::PatchedHomotopy, S::_PatchedHomotopySeg, at, B::Extended;
        reuse_at::Bool = false
    ) =
        _homotopy_prepare_taylor!(H, S, at, B, reuse_at)

    function homotopy_taylor!(
            u::Vector{ComplexF64}, ::Val{K}, H::PatchedHomotopy,
            S::_PatchedHomotopySeg, tx::ModelKit.TaylorVector{M, ComplexF64}, at, ::Nothing,
            incremental::Bool
        ) where {K, M}
        homotopy_taylor!(S.u_in, Val(K), H.inner, S.inner_seg, tx, at, nothing, incremental)
        _append_patch_taylor!(u, S.u_in, H.A, tx, Val(K), length(S.u_in))
    end
    @inline homotopy_taylor!(
        u::Vector{ComplexF64}, V::Val{K}, H::PatchedHomotopy,
        S::_PatchedHomotopySeg, tx::ModelKit.TaylorVector{M, ComplexF64}, at, ::Nothing = nothing;
        incremental::Bool = false
    ) where {K, M} = homotopy_taylor!(u, V, H, S, tx, at, nothing, incremental)

    function homotopy_taylor!(
            u::Vector{E}, ::Val{K}, H::PatchedHomotopy, S::_PatchedHomotopySeg,
            tx::ModelKit.TaylorVector{M, E}, at, B::Extended{E},
            incremental::Bool
        ) where {K, M, E}
        aux = _ensure_patched_synced!(B.aux::_PatchedHomotopyExt{E, _ext_buf_type(E)}, H)
        ib = _get_inner_ext!(aux, H.inner, E)
        homotopy_taylor!(aux.u_in, Val(K), H.inner, S.inner_seg, tx, at, ib, incremental)
        _append_patch_taylor!(u, aux.u_in, aux.A, tx, Val(K), length(aux.u_in))
    end
    @inline homotopy_taylor!(
        u::Vector{E}, V::Val{K}, H::PatchedHomotopy, S::_PatchedHomotopySeg,
        tx::ModelKit.TaylorVector{M, E}, at, B::Extended{E};
        incremental::Bool = false
    ) where {K, M, E} = homotopy_taylor!(u, V, H, S, tx, at, B, incremental)

    # SIMD batch bridge for `PatchedHomotopy`
    _can_batch_eval_inner_custom(H::PatchedHomotopy, options::TrackerOptions) =
        _can_batch_eval_inner(H.inner, options)

    function can_batch_track(H::PatchedHomotopy, options::TrackerOptions)
        m, n = size(H)
        _outer_batch_dims_ok(m, n, options) && _can_batch_eval_inner(H.inner, options)
    end

    function make_batch_work(::Type{ModelKit.ComplexVec{N}}, H::PatchedHomotopy) where {N}
        T = ModelKit.ComplexVec{N}
        W_in = BatchWorkspace(H.inner, Val(N))
        k, n = size(H.A)
        A8 = Matrix{T}(undef, k, n)
        b8 = Vector{T}(undef, k)
        _sync_patched_Ab!(A8, b8, H.A, H.b)
        _PatchedBatchWork{N}(W_in, A8, b8, H.version)
    end

    function init_batch_homotopy!(W::BatchWorkspace{N}, H::PatchedHomotopy) where {N}
        bw = W.batch_work::_PatchedBatchWork{N}
        init_batch_homotopy!(bw.W_in, H.inner)
        nothing
    end

    @inline function set_batch_chord!(
            W::BatchWorkspace{N}, H::PatchedHomotopy,
            ca::Float64, cb::Float64, is_chord::Bool
        ) where {N}
        bw = W.batch_work::_PatchedBatchWork{N}
        set_batch_chord!(bw.W_in, H.inner, ca, cb, is_chord)
        nothing
    end

    @inline function pack_batch_homotopy!(
            W::BatchWorkspace{N}, H::PatchedHomotopy,
            ca::Float64, cb::Float64, is_chord::Bool, for_taylor::Bool
        ) where {N}
        bw = W.batch_work::_PatchedBatchWork{N}
        W_in = bw.W_in
        r_src, r_dst = W.r_buf, W_in.r_buf
        @inbounds for w in 1:N
            r_dst[w] = r_src[w]
        end
        pack_batch_homotopy!(W_in, H.inner, ca, cb, is_chord, for_taylor)
        nothing
    end

    function batch_eval_and_jac!(W::BatchWorkspace{N}, H::PatchedHomotopy) where {N}
        bw = _ensure_patched_synced!(W.batch_work::_PatchedBatchWork{N}, H)
        W_in = bw.W_in
        copyto!(W_in.x8, W.x8)
        batch_eval_and_jac!(W_in, H.inner)
        W_in.scale_c === nothing || _scale_u_and_U!(W_in)
        _append_patch_eval_jac!(W.u8, W.U8, W_in.u8, W_in.U8, bw.A, bw.b, W.x8, length(W_in.u8))
    end

    function batch_eval_values!(
            W::BatchWorkspace{N}, H::PatchedHomotopy,
            u::Vector{ModelKit.ComplexVec{N}}, x::Vector{ModelKit.ComplexVec{N}},
            first_call::Bool
        ) where {N}
        bw = _ensure_patched_synced!(W.batch_work::_PatchedBatchWork{N}, H)
        W_in = bw.W_in
        copyto!(W_in.x8, x)
        _batch_values!(W_in, W_in.u8, W_in.x8, first_call)
        W_in.scale_c === nothing || _scale_u!(W_in)
        _append_patch_eval!(u, W_in.u8, bw.A, bw.b, x, length(W_in.u8))
    end

    @inline batch_taylor!(
        W::BatchWorkspace{N}, H::PatchedHomotopy, V::Val{K},
        tx::ModelKit.TaylorVector{K, ModelKit.ComplexVec{N}};
        incremental::Bool = false
    ) where {N, K} = batch_taylor!(W, H, V, tx, incremental)

    function batch_taylor!(
            W::BatchWorkspace{N}, H::PatchedHomotopy, ::Val{K},
            tx::ModelKit.TaylorVector{K, ModelKit.ComplexVec{N}},
            incremental::Bool
        ) where {N, K}
        bw = W.batch_work::_PatchedBatchWork{N}
        W_in = bw.W_in
        tx_in = _batch_tx(W_in, Val(K))
        copyto!(tx_in.data, tx.data)
        batch_taylor!(W_in, H.inner, Val(K), tx_in, incremental)
        W_in.scale_c === nothing || _scale_u!(W_in)
        m_in = length(W_in.u8)
        u_in, u_out = W_in.u8, W.u8
        @inbounds for i in 1:m_in
            u_out[i] = u_in[i]
        end
        z = zero(ModelKit.ComplexVec{N})
        @inbounds for i in (m_in + 1):length(u_out)
            u_out[i] = z
        end
        nothing
    end

    # ---------------------------------------------------------------------------
    # 8. `SlicedHomotopy`: restrict any `AbstractHomotopy` to `LinearSubspace`
    #    Supports `:intrinsic` (x = u0 + Y z) and `:extrinsic` ([H(x, c); A x - b]).
    # ---------------------------------------------------------------------------
    mutable struct _SlicedHomotopySeg
        seg::Tuple{ComplexF64, ComplexF64}
        const inner_seg::OpaqueSegment
        const x::Vector{ComplexF64}
        const u_in::Vector{ComplexF64}
        const U_in::Matrix{ComplexF64}
        const tx1::ModelKit.TaylorVector{1, ComplexF64}
        const tx2::ModelKit.TaylorVector{2, ComplexF64}
        const tx3::ModelKit.TaylorVector{3, ComplexF64}
        const tx4::ModelKit.TaylorVector{4, ComplexF64}
    end

    mutable struct _SlicedHomotopyExt{E, BEXT}
        const Y::Matrix{E}
        const u0::Vector{E}
        const A::Matrix{E}
        const b::Vector{E}
        const x::Vector{E}
        const u_in::Vector{E}
        const U_in::Matrix{E}
        const tx1::ModelKit.TaylorVector{1, E}
        const tx2::ModelKit.TaylorVector{2, E}
        const tx3::ModelKit.TaylorVector{3, E}
        const tx4::ModelKit.TaylorVector{4, E}
        ver::Int
        inner_res::Union{Nothing, DDResidualBuf}
        inner_ext::Union{Nothing, BEXT}
    end

    mutable struct _SlicedBatchWork{N}
        const W_in::BatchWorkspace{N}
        const Y::Matrix{ModelKit.ComplexVec{N}}
        const u0::Vector{ModelKit.ComplexVec{N}}
        const A::Matrix{ModelKit.ComplexVec{N}}
        const b::Vector{ModelKit.ComplexVec{N}}
        ver::Int
    end

    @doc """
        SlicedHomotopy(H, L::LinearSubspace; mode = :auto)

    Non-parametric runtime homotopy wrapper restricting any [`AbstractHomotopy`](@ref) `H`
    to an affine [`LinearSubspace`](@ref) `L`:
    - `mode = :intrinsic`: tracks intrinsic coordinates `z ∈ ℂᵏ` with `x = u0 + Y z` (`m × k`).
    - `mode = :extrinsic`: appends extrinsic subspace equations `A x - b = 0` (`(m + c) × n`).
    - `mode = :auto`: selects `:intrinsic` when `dim(L) ≥ 1`, else `:extrinsic`.

    Use `slice_coordinates(H_s, x)` and `lift_coordinates(H_s, z)` to convert between ambient
    and sliced coordinates, and `set_subspace!(H_s, L_new)` to update `L` in place.
    """
    mutable struct SlicedHomotopy <: AbstractHomotopy
        const inner::OpaqueHomotopy
        const Y::Matrix{ComplexF64}
        const u0::Vector{ComplexF64}
        const A::Matrix{ComplexF64}
        const b::Vector{ComplexF64}
        const intrinsic::Bool
        const dims::Tuple{Int, Int}
        version::Int
    end

    function _build_sliced_homotopy(H_op::OpaqueHomotopy, L::LinearSubspace, mode::Symbol)
        mode in (:auto, :intrinsic, :extrinsic) ||
            throw(ArgumentError("mode must be :auto, :intrinsic, or :extrinsic, got :$mode"))
        m_in, n_in = size(H_op)
        ambient_dim(L) == n_in || throw(
            DimensionMismatch(
                "subspace ambient_dim $(ambient_dim(L)) != homotopy variable count $n_in"
            )
        )
        k = dim(L)
        c = codim(L)
        use_int = mode === :intrinsic ? true : mode === :extrinsic ? false : (k >= 1)
        use_int && k == 0 && throw(ArgumentError("intrinsic SlicedHomotopy requires dim(L) >= 1"))
        Y = Matrix{ComplexF64}(L.Y)
        u0 = Vector{ComplexF64}(L.u0)
        A = Matrix{ComplexF64}(L.A)
        b = Vector{ComplexF64}(L.b)
        dims = use_int ? (m_in, k) : (m_in + c, n_in)
        SlicedHomotopy(H_op, Y, u0, A, b, use_int, dims, 1)
    end
    SlicedHomotopy(H::AbstractHomotopy, L::LinearSubspace; mode::Symbol = :auto) =
        _build_sliced_homotopy(solver_homotopy(H), L, mode)

    function set_subspace!(H::SlicedHomotopy, L::LinearSubspace)
        size(H.Y) == size(L.Y) && size(H.A) == size(L.A) || throw(
            DimensionMismatch(
                "new subspace dimensions (dim=$(dim(L)), codim=$(codim(L))) differ from existing SlicedHomotopy"
            )
        )
        @inbounds for j in axes(H.Y, 2), i in axes(H.Y, 1)
            H.Y[i, j] = ComplexF64(L.Y[i, j])
        end
        @inbounds for i in eachindex(H.u0)
            H.u0[i] = ComplexF64(L.u0[i])
        end
        @inbounds for j in axes(H.A, 2), i in axes(H.A, 1)
            H.A[i, j] = ComplexF64(L.A[i, j])
        end
        @inbounds for i in eachindex(H.b)
            H.b[i] = ComplexF64(L.b[i])
        end
        H.version += 1
        H
    end

    function slice_coordinates(H::SlicedHomotopy, x::AbstractVector)
        xc = ComplexF64[ComplexF64(v) for v in x]
        H.intrinsic || return xc
        n_in, k = size(H.Y)
        length(xc) == n_in || throw(DimensionMismatch("expected ambient point of length $n_in"))
        z = Vector{ComplexF64}(undef, k)
        @inbounds for j in 1:k
            s = zero(ComplexF64)
            for i in 1:n_in
                s += conj(H.Y[i, j]) * (xc[i] - H.u0[i])
            end
            z[j] = s
        end
        z
    end

    function lift_coordinates(H::SlicedHomotopy, z::AbstractVector)
        zc = ComplexF64[ComplexF64(v) for v in z]
        H.intrinsic || return zc
        n_in, k = size(H.Y)
        length(zc) == k || throw(DimensionMismatch("expected intrinsic point of length $k"))
        x = Vector{ComplexF64}(undef, n_in)
        @inbounds for i in 1:n_in
            s = H.u0[i]
            for j in 1:k
                s += H.Y[i, j] * zc[j]
            end
            x[i] = s
        end
        x
    end

    Base.show(io::IO, H::SlicedHomotopy) =
        print(
        io, "SlicedHomotopy(", H.dims[1], " equations, ", H.dims[2], " variables, mode=:",
        H.intrinsic ? "intrinsic" : "extrinsic", ")"
    )

    @inline Base.size(H::SlicedHomotopy) = H.dims
    @inline homotopy_is_linear_t(H::SlicedHomotopy) = homotopy_is_linear_t(H.inner)
    @inline homotopy_param_dim(::SlicedHomotopy) = 0
    @inline can_reverse(H::SlicedHomotopy) = can_reverse(H.inner)
    Base.reverse(H::SlicedHomotopy) =
        SlicedHomotopy(
        reverse(H.inner), copy(H.Y), copy(H.u0), copy(H.A), copy(H.b),
        H.intrinsic, H.dims, H.version
    )
    @inline supports_complex_detours(H::SlicedHomotopy) = supports_complex_detours(H.inner)
    @inline supports_extended_precision(H::SlicedHomotopy) = supports_extended_precision(H.inner)
    @inline _has_reuse_homotopy_eval(H::SlicedHomotopy) = _has_reuse_homotopy_eval(H.inner)
    @inline _supports_narrow_batch(H::SlicedHomotopy) = _supports_narrow_batch(H.inner)
    @inline allow_batch_schur(::SlicedHomotopy) = false
    @inline _has_chord_kernel(::Type{<:SlicedHomotopy}) = false
    @inline _static_has_eval_res(::Type{<:SlicedHomotopy}) = Val(true)
    @inline _supports_custom_batch(::SlicedHomotopy) = true
    @inline _supports_batch_eval_values(::SlicedHomotopy, bw::_SlicedBatchWork) = _has_batch_eval_values(bw.W_in)

    has_worker_homotopy(H::SlicedHomotopy) = has_worker_homotopy(H.inner)
    worker_homotopy(H::SlicedHomotopy) =
        SlicedHomotopy(
        worker_homotopy(H.inner), copy(H.Y), copy(H.u0), copy(H.A), copy(H.b),
        H.intrinsic, H.dims, H.version
    )
    retarget_homotopy!(H::SlicedHomotopy, p::AbstractVector, q::AbstractVector) =
        (retarget_homotopy!(H.inner, p, q); H)
    set_active_path!(H::SlicedHomotopy, i::Int) = set_active_path!(H.inner, i)
    set_active_start!(H::SlicedHomotopy, x) = set_active_start!(H.inner, x)

    function target_system_and_params(H::SlicedHomotopy)
        F_t, q_t = target_system_and_params(H.inner)
        H.intrinsic ? (_IntrinsicSlicedSystem(F_t, H.Y, H.u0), q_t) :
            (PatchedSystem(F_t, H.A, H.b), q_t)
    end
    function slice_system_and_params(H::SlicedHomotopy, r_e::Real)
        r_e == 0 && return target_system_and_params(H)
        F_s, q_s = slice_system_and_params(H.inner, r_e)
        H.intrinsic ? (_IntrinsicSlicedSystem(F_s, H.Y, H.u0), q_s) :
            (PatchedSystem(F_s, H.A, H.b), q_s)
    end
    slice_params_ext(H::SlicedHomotopy, r_e::Real) = slice_params_ext(H.inner, r_e)

    function make_segment(H::SlicedHomotopy)
        m_in, n_in = size(H.inner)
        iseg = make_segment(H.inner)
        _SlicedHomotopySeg(
            segment_endpoints(iseg), iseg,
            zeros(ComplexF64, n_in), zeros(ComplexF64, m_in), zeros(ComplexF64, m_in, n_in),
            ModelKit.TaylorVector{1}(ComplexF64, n_in), ModelKit.TaylorVector{2}(ComplexF64, n_in),
            ModelKit.TaylorVector{3}(ComplexF64, n_in), ModelKit.TaylorVector{4}(ComplexF64, n_in)
        )
    end
    function set_segment!(S::_SlicedHomotopySeg, H::SlicedHomotopy, ca::Number, cb::Number)
        set_segment!(S.inner_seg, H.inner, ca, cb)
        S.seg = (ComplexF64(ca), ComplexF64(cb))
        S
    end
    function set_remaining!(S::_SlicedHomotopySeg, H::SlicedHomotopy, at)
        set_remaining!(S.inner_seg, H.inner, at)
        S
    end

    @noinline function _sync_sliced_mats!(
            dst_Y::Matrix{E}, dst_u0::Vector{E},
            dst_A::Matrix{E}, dst_b::Vector{E}, H::SlicedHomotopy
        ) where {E}
        if H.intrinsic
            @inbounds for j in axes(H.Y, 2), i in axes(H.Y, 1)
                dst_Y[i, j] = _convert_const(E, H.Y[i, j])
            end
            @inbounds for i in eachindex(H.u0)
                dst_u0[i] = _convert_const(E, H.u0[i])
            end
        else
            @inbounds for j in axes(H.A, 2), i in axes(H.A, 1)
                dst_A[i, j] = _convert_const(E, H.A[i, j])
            end
            @inbounds for i in eachindex(H.b)
                dst_b[i] = _convert_const(E, H.b[i])
            end
        end
        nothing
    end

    function make_extended_aux(::Type{E}, H::SlicedHomotopy) where {E}
        m_in, n_in = size(H.inner)
        YE = H.intrinsic ? Matrix{E}(undef, size(H.Y)...) : Matrix{E}(undef, 0, 0)
        u0E = H.intrinsic ? Vector{E}(undef, length(H.u0)) : Vector{E}(undef, 0)
        AE = H.intrinsic ? Matrix{E}(undef, 0, 0) : Matrix{E}(undef, size(H.A)...)
        bE = H.intrinsic ? Vector{E}(undef, 0) : Vector{E}(undef, length(H.b))
        _sync_sliced_mats!(YE, u0E, AE, bE, H)
        _SlicedHomotopyExt{E, _ext_buf_type(E)}(
            YE, u0E, AE, bE,
            zeros(E, n_in), zeros(E, m_in), zeros(E, m_in, n_in),
            ModelKit.TaylorVector{1}(E, n_in), ModelKit.TaylorVector{2}(E, n_in),
            ModelKit.TaylorVector{3}(E, n_in), ModelKit.TaylorVector{4}(E, n_in),
            H.version, nothing, nothing
        )
    end

    @inline function _ensure_sliced_synced!(aux::_SlicedHomotopyExt, H::SlicedHomotopy)
        if aux.ver != H.version
            _sync_sliced_mats!(aux.Y, aux.u0, aux.A, aux.b, H)
            aux.ver = H.version
        end
        aux
    end
    @inline function _ensure_sliced_synced!(bw::_SlicedBatchWork, H::SlicedHomotopy)
        if bw.ver != H.version
            _sync_sliced_mats!(bw.Y, bw.u0, bw.A, bw.b, H)
            bw.ver = H.version
        end
        bw
    end

    @inline function _lift_vec!(x::Vector{E}, Y::Matrix{E}, u0::Vector{E}, z::AbstractVector) where {E}
        n_in, k = size(Y)
        @inbounds for i in 1:n_in
            s = u0[i]
            for j in 1:k
                s += Y[i, j] * z[j]
            end
            x[i] = s
        end
        x
    end

    @inline function _lift_jac!(U::Matrix{E}, U_in::Matrix{E}, Y::Matrix{E}) where {E}
        m_in, n_in = size(U_in)
        k = size(Y, 2)
        @inbounds for j in 1:k, r in 1:m_in
            s = zero(E)
            for i in 1:n_in
                s += U_in[r, i] * Y[i, j]
            end
            U[r, j] = s
        end
        nothing
    end

    @inline function _lift_taylor!(
            tx::ModelKit.TaylorVector{M, E}, Y::Matrix{E}, u0::Vector{E},
            tz::ModelKit.TaylorVector{M, E}
        ) where {M, E}
        n_in, k = size(Y)
        txd, tzd = tx.data, tz.data
        @inbounds for i in 1:n_in
            s0 = u0[i]
            for j in 1:k
                s0 += Y[i, j] * tzd[1, j]
            end
            txd[1, i] = s0
            for ord in 2:M
                s = zero(E)
                for j in 1:k
                    s += Y[i, j] * tzd[ord, j]
                end
                txd[ord, i] = s
            end
        end
        tx
    end

    function _homotopy_eval_and_jac!(
            u::Vector{ComplexF64}, U::Matrix{ComplexF64},
            H::SlicedHomotopy, S::_SlicedHomotopySeg, z::AbstractVector, at, ::Nothing,
            reuse_at::Bool
        )
        if H.intrinsic
            _lift_vec!(S.x, H.Y, H.u0, z)
            _homotopy_eval_and_jac!(u, S.U_in, H.inner, S.inner_seg, S.x, at, nothing, reuse_at)
            _lift_jac!(U, S.U_in, H.Y)
        else
            _homotopy_eval_and_jac!(S.u_in, S.U_in, H.inner, S.inner_seg, z, at, nothing, reuse_at)
            _append_patch_eval_jac!(u, U, S.u_in, S.U_in, H.A, H.b, z, length(S.u_in))
        end
    end
    @inline homotopy_eval_and_jac!(
        u::Vector{ComplexF64}, U::Matrix{ComplexF64},
        H::SlicedHomotopy, S::_SlicedHomotopySeg, z::AbstractVector, at, ::Nothing = nothing;
        reuse_at::Bool = false
    ) =
        _homotopy_eval_and_jac!(u, U, H, S, z, at, nothing, reuse_at)

    function _homotopy_eval_and_jac!(
            u::Vector{E}, U::Matrix{E}, H::SlicedHomotopy,
            S::_SlicedHomotopySeg, z::Vector{E}, at, B::Extended{E}, reuse_at::Bool
        ) where {E}
        aux = _ensure_sliced_synced!(B.aux::_SlicedHomotopyExt{E, _ext_buf_type(E)}, H)
        ib = _get_inner_ext!(aux, H.inner, E)
        if H.intrinsic
            _lift_vec!(aux.x, aux.Y, aux.u0, z)
            _homotopy_eval_and_jac!(u, aux.U_in, H.inner, S.inner_seg, aux.x, at, ib, reuse_at)
            _lift_jac!(U, aux.U_in, aux.Y)
        else
            _homotopy_eval_and_jac!(aux.u_in, aux.U_in, H.inner, S.inner_seg, z, at, ib, reuse_at)
            _append_patch_eval_jac!(u, U, aux.u_in, aux.U_in, aux.A, aux.b, z, length(aux.u_in))
        end
    end
    @inline homotopy_eval_and_jac!(
        u::Vector{E}, U::Matrix{E}, H::SlicedHomotopy,
        S::_SlicedHomotopySeg, z::Vector{E}, at, B::Extended{E};
        reuse_at::Bool = false
    ) where {E} =
        _homotopy_eval_and_jac!(u, U, H, S, z, at, B, reuse_at)

    function homotopy_eval!(
            u::Vector{ComplexF64}, H::SlicedHomotopy, S::_SlicedHomotopySeg,
            z::AbstractVector, at, ::Nothing = nothing; reuse_at::Bool = false
        )
        if H.intrinsic
            _lift_vec!(S.x, H.Y, H.u0, z)
            homotopy_eval!(u, H.inner, S.inner_seg, S.x, at, nothing; reuse_at)
        else
            homotopy_eval!(S.u_in, H.inner, S.inner_seg, z, at, nothing; reuse_at)
            _append_patch_eval!(u, S.u_in, H.A, H.b, z, length(S.u_in))
        end
    end

    function homotopy_eval!(
            u::Vector{ComplexDF64}, H::SlicedHomotopy, S::_SlicedHomotopySeg,
            z::Vector{ComplexDF64}, at, B::DDResidualBuf; reuse_at::Bool = false
        )
        aux = _ensure_sliced_synced!(B.aux::_SlicedHomotopyExt{ComplexDF64, _DDBuffer}, H)
        ib = _get_inner_dd_res!(aux, H.inner)
        if H.intrinsic
            _lift_vec!(aux.x, aux.Y, aux.u0, z)
            homotopy_eval!(u, H.inner, S.inner_seg, aux.x, at, ib; reuse_at)
        else
            homotopy_eval!(aux.u_in, H.inner, S.inner_seg, z, at, ib; reuse_at)
            _append_patch_eval!(u, aux.u_in, aux.A, aux.b, z, length(aux.u_in))
        end
    end

    function homotopy_eval!(
            u::Vector{E}, H::SlicedHomotopy, S::_SlicedHomotopySeg,
            z::Vector{E}, at, B::Extended{E}; reuse_at::Bool = false
        ) where {E}
        aux = _ensure_sliced_synced!(B.aux::_SlicedHomotopyExt{E, _ext_buf_type(E)}, H)
        ib = _get_inner_ext!(aux, H.inner, E)
        if H.intrinsic
            _lift_vec!(aux.x, aux.Y, aux.u0, z)
            homotopy_eval!(u, H.inner, S.inner_seg, aux.x, at, ib; reuse_at)
        else
            homotopy_eval!(aux.u_in, H.inner, S.inner_seg, z, at, ib; reuse_at)
            _append_patch_eval!(u, aux.u_in, aux.A, aux.b, z, length(aux.u_in))
        end
    end

    @inline _homotopy_prepare_taylor!(
        H::SlicedHomotopy, S::_SlicedHomotopySeg, at, ::Nothing,
        reuse_at::Bool
    ) =
        _homotopy_prepare_taylor!(H.inner, S.inner_seg, at, nothing, reuse_at)
    @inline homotopy_prepare_taylor!(
        H::SlicedHomotopy, S::_SlicedHomotopySeg, at, ::Nothing = nothing;
        reuse_at::Bool = false
    ) =
        _homotopy_prepare_taylor!(H, S, at, nothing, reuse_at)

    @inline function _homotopy_prepare_taylor!(
            H::SlicedHomotopy, S::_SlicedHomotopySeg, at,
            B::Extended{E}, reuse_at::Bool
        ) where {E}
        aux = B.aux::_SlicedHomotopyExt{E, _ext_buf_type(E)}
        ib = _get_inner_ext!(aux, H.inner, E)
        _homotopy_prepare_taylor!(H.inner, S.inner_seg, at, ib, reuse_at)
    end
    @inline homotopy_prepare_taylor!(
        H::SlicedHomotopy, S::_SlicedHomotopySeg, at, B::Extended;
        reuse_at::Bool = false
    ) =
        _homotopy_prepare_taylor!(H, S, at, B, reuse_at)

    function homotopy_taylor!(
            u::Vector{ComplexF64}, ::Val{K}, H::SlicedHomotopy,
            S::_SlicedHomotopySeg, tz::ModelKit.TaylorVector{M, ComplexF64}, at, ::Nothing,
            incremental::Bool
        ) where {K, M}
        if H.intrinsic
            tx = _lift_taylor!(_pick_tx(S, Val(M)), H.Y, H.u0, tz)
            homotopy_taylor!(u, Val(K), H.inner, S.inner_seg, tx, at, nothing, incremental)
        else
            homotopy_taylor!(S.u_in, Val(K), H.inner, S.inner_seg, tz, at, nothing, incremental)
            _append_patch_taylor!(u, S.u_in, H.A, tz, Val(K), length(S.u_in))
        end
    end
    @inline homotopy_taylor!(
        u::Vector{ComplexF64}, V::Val{K}, H::SlicedHomotopy,
        S::_SlicedHomotopySeg, tz::ModelKit.TaylorVector{M, ComplexF64}, at, ::Nothing = nothing;
        incremental::Bool = false
    ) where {K, M} = homotopy_taylor!(u, V, H, S, tz, at, nothing, incremental)

    function homotopy_taylor!(
            u::Vector{E}, ::Val{K}, H::SlicedHomotopy, S::_SlicedHomotopySeg,
            tz::ModelKit.TaylorVector{M, E}, at, B::Extended{E},
            incremental::Bool
        ) where {K, M, E}
        aux = _ensure_sliced_synced!(B.aux::_SlicedHomotopyExt{E, _ext_buf_type(E)}, H)
        ib = _get_inner_ext!(aux, H.inner, E)
        if H.intrinsic
            tx = _lift_taylor!(_pick_tx(aux, Val(M)), aux.Y, aux.u0, tz)
            homotopy_taylor!(u, Val(K), H.inner, S.inner_seg, tx, at, ib, incremental)
        else
            homotopy_taylor!(aux.u_in, Val(K), H.inner, S.inner_seg, tz, at, ib, incremental)
            _append_patch_taylor!(u, aux.u_in, aux.A, tz, Val(K), length(aux.u_in))
        end
    end
    @inline homotopy_taylor!(
        u::Vector{E}, V::Val{K}, H::SlicedHomotopy, S::_SlicedHomotopySeg,
        tz::ModelKit.TaylorVector{M, E}, at, B::Extended{E};
        incremental::Bool = false
    ) where {K, M, E} = homotopy_taylor!(u, V, H, S, tz, at, B, incremental)

    # SIMD batch bridge for `SlicedHomotopy`
    _can_batch_eval_inner_custom(H::SlicedHomotopy, options::TrackerOptions) =
        _can_batch_eval_inner(H.inner, options)

    function can_batch_track(H::SlicedHomotopy, options::TrackerOptions)
        m, n = size(H)
        _outer_batch_dims_ok(m, n, options) && _can_batch_eval_inner(H.inner, options)
    end

    function make_batch_work(::Type{ModelKit.ComplexVec{N}}, H::SlicedHomotopy) where {N}
        T = ModelKit.ComplexVec{N}
        W_in = BatchWorkspace(H.inner, Val(N))
        Y8 = H.intrinsic ? Matrix{T}(undef, size(H.Y)...) : Matrix{T}(undef, 0, 0)
        u0_8 = H.intrinsic ? Vector{T}(undef, length(H.u0)) : Vector{T}(undef, 0)
        A8 = H.intrinsic ? Matrix{T}(undef, 0, 0) : Matrix{T}(undef, size(H.A)...)
        b8 = H.intrinsic ? Vector{T}(undef, 0) : Vector{T}(undef, length(H.b))
        _sync_sliced_mats!(Y8, u0_8, A8, b8, H)
        _SlicedBatchWork{N}(W_in, Y8, u0_8, A8, b8, H.version)
    end

    function init_batch_homotopy!(W::BatchWorkspace{N}, H::SlicedHomotopy) where {N}
        bw = W.batch_work::_SlicedBatchWork{N}
        init_batch_homotopy!(bw.W_in, H.inner)
        nothing
    end

    @inline function set_batch_chord!(
            W::BatchWorkspace{N}, H::SlicedHomotopy,
            ca::Float64, cb::Float64, is_chord::Bool
        ) where {N}
        bw = W.batch_work::_SlicedBatchWork{N}
        set_batch_chord!(bw.W_in, H.inner, ca, cb, is_chord)
        nothing
    end

    @inline function pack_batch_homotopy!(
            W::BatchWorkspace{N}, H::SlicedHomotopy,
            ca::Float64, cb::Float64, is_chord::Bool, for_taylor::Bool
        ) where {N}
        bw = W.batch_work::_SlicedBatchWork{N}
        W_in = bw.W_in
        r_src, r_dst = W.r_buf, W_in.r_buf
        @inbounds for w in 1:N
            r_dst[w] = r_src[w]
        end
        pack_batch_homotopy!(W_in, H.inner, ca, cb, is_chord, for_taylor)
        nothing
    end

    function batch_eval_and_jac!(W::BatchWorkspace{N}, H::SlicedHomotopy) where {N}
        bw = _ensure_sliced_synced!(W.batch_work::_SlicedBatchWork{N}, H)
        W_in = bw.W_in
        if H.intrinsic
            _lift_vec!(W_in.x8, bw.Y, bw.u0, W.x8)
            batch_eval_and_jac!(W_in, H.inner)
            W_in.scale_c === nothing || _scale_u_and_U!(W_in)
            copyto!(W.u8, W_in.u8)
            _lift_jac!(W.U8, W_in.U8, bw.Y)
        else
            copyto!(W_in.x8, W.x8)
            batch_eval_and_jac!(W_in, H.inner)
            W_in.scale_c === nothing || _scale_u_and_U!(W_in)
            _append_patch_eval_jac!(W.u8, W.U8, W_in.u8, W_in.U8, bw.A, bw.b, W.x8, length(W_in.u8))
        end
    end

    function batch_eval_values!(
            W::BatchWorkspace{N}, H::SlicedHomotopy,
            u::Vector{ModelKit.ComplexVec{N}}, x::Vector{ModelKit.ComplexVec{N}},
            first_call::Bool
        ) where {N}
        bw = _ensure_sliced_synced!(W.batch_work::_SlicedBatchWork{N}, H)
        W_in = bw.W_in
        if H.intrinsic
            _lift_vec!(W_in.x8, bw.Y, bw.u0, x)
            _batch_values!(W_in, W_in.u8, W_in.x8, first_call)
            W_in.scale_c === nothing || _scale_u!(W_in)
            copyto!(u, W_in.u8)
        else
            copyto!(W_in.x8, x)
            _batch_values!(W_in, W_in.u8, W_in.x8, first_call)
            W_in.scale_c === nothing || _scale_u!(W_in)
            _append_patch_eval!(u, W_in.u8, bw.A, bw.b, x, length(W_in.u8))
        end
    end

    @inline batch_taylor!(
        W::BatchWorkspace{N}, H::SlicedHomotopy, V::Val{K},
        tz::ModelKit.TaylorVector{K, ModelKit.ComplexVec{N}};
        incremental::Bool = false
    ) where {N, K} = batch_taylor!(W, H, V, tz, incremental)

    function batch_taylor!(
            W::BatchWorkspace{N}, H::SlicedHomotopy, ::Val{K},
            tz::ModelKit.TaylorVector{K, ModelKit.ComplexVec{N}},
            incremental::Bool
        ) where {N, K}
        bw = _ensure_sliced_synced!(W.batch_work::_SlicedBatchWork{N}, H)
        W_in = bw.W_in
        tx_in = _batch_tx(W_in, Val(K))
        if H.intrinsic
            _lift_taylor!(tx_in, bw.Y, bw.u0, tz)
            batch_taylor!(W_in, H.inner, Val(K), tx_in, incremental)
            W_in.scale_c === nothing || _scale_u!(W_in)
            copyto!(W.u8, W_in.u8)
        else
            copyto!(tx_in.data, tz.data)
            batch_taylor!(W_in, H.inner, Val(K), tx_in, incremental)
            W_in.scale_c === nothing || _scale_u!(W_in)
            m_in = length(W_in.u8)
            u_in, u_out = W_in.u8, W.u8
            @inbounds for i in 1:m_in
                u_out[i] = u_in[i]
            end
            z = zero(ModelKit.ComplexVec{N})
            @inbounds for i in (m_in + 1):length(u_out)
                u_out[i] = z
            end
        end
        nothing
    end

    # ---------------------------------------------------------------------------
    # 9. Seamless integration with existing v2/v3 public constructors
    # ---------------------------------------------------------------------------
    # Normalize all runtime system wrappers into `ParameterHomotopy{OpaqueSystem}` so every
    # composition shares one compiled `ParameterHomotopy` / `BatchWorkspace` specialization.
    function ParameterHomotopy(
            F::AbstractRuntimeSystem, p::AbstractVector, q::AbstractVector;
            path::Symbol = :linear, bend::Real = 0.0, compile = nothing
        )
        ParameterHomotopy(opaque_system(F), p, q; path, bend, compile)
    end

    FixedParameterSystem(F::_RuntimeSystem, p::AbstractVector) = FixedParamSystem(F, p)

    compose(outer::_RuntimeSystem, inner::_RuntimeSystem) = ComposedSystem(outer, inner)
    compose(outer::_RuntimeSystem, inner::_StartSystemInput) = ComposedSystem(outer, inner)
    compose(outer::_StartSystemInput, inner::_RuntimeSystem) = ComposedSystem(outer, inner)
    Base.:∘(outer::_RuntimeSystem, inner::Union{_RuntimeSystem, _StartSystemInput}) = ComposedSystem(outer, inner)
    Base.:∘(outer::_StartSystemInput, inner::_RuntimeSystem) = ComposedSystem(outer, inner)

    AffineChartSystem(F::_RuntimeSystem, v::AbstractVector{<:Number}, b::Number = 1.0) =
        PatchedSystem(F, v, b)
    AffineChartSystem(F::_RuntimeSystem, A::AbstractMatrix, b::AbstractVector = ones(ComplexF64, size(A, 1))) =
        PatchedSystem(F, A, b)
    AffineChartHomotopy(H::AbstractHomotopy, v::AbstractVector, b::Number = 1.0) =
        PatchedHomotopy(H, v, b)
    AffineChartHomotopy(
        H::AbstractHomotopy, A::AbstractMatrix,
        b::AbstractVector = ones(ComplexF64, size(A, 1))
    ) =
        PatchedHomotopy(H, A, b)

end # !WASM_BUILD
