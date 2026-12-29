# Native `@cfunction` vtable and opaque homotopy/segment wrappers (`OpaqueHomotopy`,
# `OpaqueSegment`).
#
# Replaces `FunctionWrappers.jl` and the closed `SolverHomotopy` union on native Julia:
# - Every concrete homotopy/segment compiles small stateless `@cfunction` trampolines
#   (fully specialized & LLVM-inlined across arbitrary runtime compositions of homotopies
#   and systems), while `Tracker`, `Endgame`, `ChartBundle`, `HomotopySliceSystem`,
#   `_SolverPool`, and `solve` compile ONCE against `_TrackerHomotopy` / `_TrackerSeg`.
# - ABI & GC safety: BOTH `@cfunction` and `ccall` use ONLY raw C primitives
#   (`Ptr{Cvoid}`, `Float64`, `Bool`) — zero `Ref{T}` and zero `Any` across the C boundary,
#   completely bypassing Julia's `jl_get_abi_converter` (0 B allocation even on the first
#   call at any new call site). Mutable objects (`Vector`, `Matrix`, `DDResidualBuf`,
#   `Extended`, mutable `H`/`S`) pass `pointer_from_objref` directly; immutable/`isbitstype`
#   `H`/`S` are boxed once at handle/segment construction in a `Base.RefValue{T}` rooted on
#   the handle (`inner_ref`). Every `ccall` roots all objects via explicit `GC.@preserve`.
# - Under `WASM_BUILD` (WasmGC, no `@cfunction`), `_TrackerHomotopy` aliases
#   `ParameterHomotopy{ModelKit.InterpretedSystem}` directly with zero indirection.

@inline _split_time(t::Float64) = (t, false)
@inline _split_time(t::Real) = (Float64(t), false)
@inline _split_time(t::StartTime) = (t.t, true)

@static if WASM_BUILD

    const _TrackerHomotopy = AbstractHomotopy
    const _TrackerSeg = Any
    struct _BatchVTable{N} end
    @inline solver_homotopy(H::AbstractHomotopy) = H
    # WasmGC has no `@cfunction` vtables; concrete `Tracker{H,Seg,L,Tag}` specializes directly.
    @inline OpaqueHomotopy(H::AbstractHomotopy) = H
    const AnonymousHomotopy = OpaqueHomotopy

else # !WASM_BUILD

    @inline function _box_handle(x::T) where {T}
        r = ismutabletype(T) ? x : Ref{T}(x)
        (r, pointer_from_objref(r))
    end
    @inline _unbox_handle(::Type{T}, p::Ptr{Cvoid}) where {T} =
        ismutabletype(T) ? (unsafe_pointer_to_objref(p)::T) :
        (unsafe_pointer_to_objref(p)::Base.RefValue{T})[]

    # Immutable `isbits` scalar vtable for one precision rung `(E, B)`.
    struct _ScalarVTable{E, B}
        eval_jac::Ptr{Cvoid}
        eval_res::Ptr{Cvoid}
        prepare_taylor::Ptr{Cvoid}
        taylor::NTuple{3, Ptr{Cvoid}}
    end

    struct _SegmentOps
        set_segment::Ptr{Cvoid}
        set_remaining::Ptr{Cvoid}
    end

    # Immutable `isbits` SIMD batch vtable for lane width `N ∈ {2, 4, 8}`.
    struct _BatchVTable{N}
        set_chord::Ptr{Cvoid}
        pack::Ptr{Cvoid}
        eval_jac::Ptr{Cvoid}
        taylor::NTuple{3, Ptr{Cvoid}}
        pack_geo_taylor::Ptr{Cvoid}
        eval_values::Ptr{Cvoid}
    end

    # ---------------------------------------------------------------------------
    # Stateless singleton trampolines (pure `Ptr{Cvoid}` / `Float64` / `Bool` ABI)
    # ---------------------------------------------------------------------------
    struct _SetSegmentTramp{H, S} <: Function end
    function (::_SetSegmentTramp{H, S})(
            hp::Ptr{Cvoid}, sp::Ptr{Cvoid}, ca_re::Float64,
            ca_im::Float64, cb_re::Float64, cb_im::Float64
        )::Cvoid where {H, S}
        set_segment!(
            _unbox_handle(S, sp), _unbox_handle(H, hp),
            ComplexF64(ca_re, ca_im), ComplexF64(cb_re, cb_im)
        )
        nothing
    end

    struct _SetRemainingTramp{H, S} <: Function end
    function (::_SetRemainingTramp{H, S})(
            hp::Ptr{Cvoid}, sp::Ptr{Cvoid},
            at_val::Float64, at_start::Bool
        )::Cvoid where {H, S}
        h = _unbox_handle(H, hp)
        s = _unbox_handle(S, sp)
        if at_start
            set_remaining!(s, h, StartTime(at_val))
        else
            set_remaining!(s, h, at_val)
        end
        nothing
    end

    struct _EvalJacTramp0{H, S, E} <: Function end
    function (::_EvalJacTramp0{H, S, E})(
            hp::Ptr{Cvoid}, sp::Ptr{Cvoid}, up::Ptr{Cvoid},
            Up::Ptr{Cvoid}, xp::Ptr{Cvoid}, at_val::Float64, at_start::Bool,
            reuse::Bool
        )::Cvoid where {H, S, E}
        h = _unbox_handle(H, hp)
        s = _unbox_handle(S, sp)
        u = unsafe_pointer_to_objref(up)::Vector{E}
        U = unsafe_pointer_to_objref(Up)::Matrix{E}
        x = unsafe_pointer_to_objref(xp)::Vector{E}
        if at_start
            _homotopy_eval_and_jac!(u, U, h, s, x, StartTime(at_val), nothing, reuse)
        else
            _homotopy_eval_and_jac!(u, U, h, s, x, at_val, nothing, reuse)
        end
        nothing
    end

    struct _EvalJacTramp{H, S, E, B} <: Function end
    function (::_EvalJacTramp{H, S, E, B})(
            hp::Ptr{Cvoid}, sp::Ptr{Cvoid}, up::Ptr{Cvoid},
            Up::Ptr{Cvoid}, xp::Ptr{Cvoid}, at_val::Float64, at_start::Bool,
            bp::Ptr{Cvoid}, reuse::Bool
        )::Cvoid where {H, S, E, B}
        h = _unbox_handle(H, hp)
        s = _unbox_handle(S, sp)
        u = unsafe_pointer_to_objref(up)::Vector{E}
        U = unsafe_pointer_to_objref(Up)::Matrix{E}
        x = unsafe_pointer_to_objref(xp)::Vector{E}
        b = unsafe_pointer_to_objref(bp)::B
        if at_start
            _homotopy_eval_and_jac!(u, U, h, s, x, StartTime(at_val), b, reuse)
        else
            _homotopy_eval_and_jac!(u, U, h, s, x, at_val, b, reuse)
        end
        nothing
    end

    struct _EvalResTramp0{H, S, E, REUSE} <: Function end
    function (::_EvalResTramp0{H, S, E, REUSE})(
            hp::Ptr{Cvoid}, sp::Ptr{Cvoid}, up::Ptr{Cvoid},
            xp::Ptr{Cvoid}, at_val::Float64, at_start::Bool, reuse::Bool
        )::Cvoid where {H, S, E, REUSE}
        h = _unbox_handle(H, hp)
        s = _unbox_handle(S, sp)
        u = unsafe_pointer_to_objref(up)::Vector{E}
        x = unsafe_pointer_to_objref(xp)::Vector{E}
        if at_start
            clk = StartTime(at_val)
            if REUSE
                homotopy_eval!(u, h, s, x, clk, nothing; reuse_at = reuse)
            else
                homotopy_eval!(u, h, s, x, clk, nothing)
            end
        else
            if REUSE
                homotopy_eval!(u, h, s, x, at_val, nothing; reuse_at = reuse)
            else
                homotopy_eval!(u, h, s, x, at_val, nothing)
            end
        end
        nothing
    end

    struct _EvalResTramp{H, S, E, B, REUSE} <: Function end
    function (::_EvalResTramp{H, S, E, B, REUSE})(
            hp::Ptr{Cvoid}, sp::Ptr{Cvoid}, up::Ptr{Cvoid},
            xp::Ptr{Cvoid}, at_val::Float64, at_start::Bool, bp::Ptr{Cvoid},
            reuse::Bool
        )::Cvoid where {H, S, E, B, REUSE}
        h = _unbox_handle(H, hp)
        s = _unbox_handle(S, sp)
        u = unsafe_pointer_to_objref(up)::Vector{E}
        x = unsafe_pointer_to_objref(xp)::Vector{E}
        b = unsafe_pointer_to_objref(bp)::B
        if at_start
            clk = StartTime(at_val)
            if REUSE
                homotopy_eval!(u, h, s, x, clk, b; reuse_at = reuse)
            else
                homotopy_eval!(u, h, s, x, clk, b)
            end
        else
            if REUSE
                homotopy_eval!(u, h, s, x, at_val, b; reuse_at = reuse)
            else
                homotopy_eval!(u, h, s, x, at_val, b)
            end
        end
        nothing
    end

    struct _PrepTaylorTramp0{H, S} <: Function end
    function (::_PrepTaylorTramp0{H, S})(
            hp::Ptr{Cvoid}, sp::Ptr{Cvoid},
            at_val::Float64, at_start::Bool, reuse::Bool
        )::Cvoid where {H, S}
        h = _unbox_handle(H, hp)
        s = _unbox_handle(S, sp)
        if at_start
            _homotopy_prepare_taylor!(h, s, StartTime(at_val), nothing, reuse)
        else
            _homotopy_prepare_taylor!(h, s, at_val, nothing, reuse)
        end
        nothing
    end

    struct _PrepTaylorTramp{H, S, B} <: Function end
    function (::_PrepTaylorTramp{H, S, B})(
            hp::Ptr{Cvoid}, sp::Ptr{Cvoid},
            at_val::Float64, at_start::Bool, bp::Ptr{Cvoid}, reuse::Bool
        )::Cvoid where {H, S, B}
        h = _unbox_handle(H, hp)
        s = _unbox_handle(S, sp)
        b = unsafe_pointer_to_objref(bp)::B
        if at_start
            _homotopy_prepare_taylor!(h, s, StartTime(at_val), b, reuse)
        else
            _homotopy_prepare_taylor!(h, s, at_val, b, reuse)
        end
        nothing
    end

    @noinline function _arc_predict_data!(
            u::Vector{ComplexF64}, t::ModelKit.Tapes{Vector{ComplexF64}, ComplexF64},
            order::Val{K}, tx_data::Matrix{ComplexF64}, ::Val{M}, tp_data::Matrix{ComplexF64}
        ) where {K, M}
        ModelKit.arc_predict!(
            u, t, order, ModelKit.TaylorVector{M, ComplexF64}(tx_data),
            ModelKit.TaylorVector{4, ComplexF64}(tp_data)
        )
        return nothing
    end

    struct _TaylorTramp0{H, S, K, M} <: Function end
    function (::_TaylorTramp0{H, S, K, M})(
            hp::Ptr{Cvoid}, sp::Ptr{Cvoid}, up::Ptr{Cvoid},
            txp::Ptr{Cvoid}, at_val::Float64, at_start::Bool, inc::Bool
        )::Cvoid where {H, S, K, M}
        h = _unbox_handle(H, hp)
        s = _unbox_handle(S, sp)
        u = unsafe_pointer_to_objref(up)::Vector{ComplexF64}
        tx_data = unsafe_pointer_to_objref(txp)::Matrix{ComplexF64}
        tx = ModelKit.TaylorVector{M, ComplexF64}(tx_data)
        if inc == (K > 1) && H <: ParameterHomotopy{ModelKit.InterpretedSystem} && M == 4 &&
                _is_curved_param(h) && h.F.cache.f64.eval.sequence.is_poly_ops
            @cold _arc_predict_data!(u, h.F.cache.f64, Val(K), tx_data, Val(M), s.tp.data)::Nothing
        elseif at_start
            homotopy_taylor!(u, Val(K), h, s, tx, StartTime(at_val), nothing, inc)
        else
            homotopy_taylor!(u, Val(K), h, s, tx, at_val, nothing, inc)
        end
        nothing
    end

    struct _TaylorTramp{H, S, E, B, K, M} <: Function end
    function (::_TaylorTramp{H, S, E, B, K, M})(
            hp::Ptr{Cvoid}, sp::Ptr{Cvoid}, up::Ptr{Cvoid},
            txp::Ptr{Cvoid}, at_val::Float64, at_start::Bool, bp::Ptr{Cvoid},
            inc::Bool
        )::Cvoid where {H, S, E, B, K, M}
        h = _unbox_handle(H, hp)
        s = _unbox_handle(S, sp)
        u = unsafe_pointer_to_objref(up)::Vector{E}
        tx = ModelKit.TaylorVector{M, E}(unsafe_pointer_to_objref(txp)::Matrix{E})
        b = unsafe_pointer_to_objref(bp)::B
        if at_start
            homotopy_taylor!(u, Val(K), h, s, tx, StartTime(at_val), b, inc)
        else
            homotopy_taylor!(u, Val(K), h, s, tx, at_val, b, inc)
        end
        nothing
    end

    # ---------------------------------------------------------------------------
    # `@generated` `@cfunction` pointer builders (pkgimage-relocatable, 0 B runtime)
    # ---------------------------------------------------------------------------
    @generated function _make_segment_ops(::Type{H}, ::Type{S}) where {H, S}
        quote
            _SegmentOps(
                @cfunction(
                    $(_SetSegmentTramp{H, S}()), Cvoid,
                    (Ptr{Cvoid}, Ptr{Cvoid}, Float64, Float64, Float64, Float64)
                ),
                @cfunction(
                    $(_SetRemainingTramp{H, S}()), Cvoid,
                    (Ptr{Cvoid}, Ptr{Cvoid}, Float64, Bool)
                ),
            )
        end
    end

    @generated function _eval_jac_ptr(::Type{H}, ::Type{S}, ::Type{E}, ::Type{Nothing}) where {H, S, E}
        quote
            @cfunction(
                $(_EvalJacTramp0{H, S, E}()), Cvoid,
                (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Float64, Bool, Bool)
            )
        end
    end
    @generated function _eval_jac_ptr(::Type{H}, ::Type{S}, ::Type{E}, ::Type{B}) where {H, S, E, B}
        quote
            @cfunction(
                $(_EvalJacTramp{H, S, E, B}()), Cvoid,
                (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Float64, Bool, Ptr{Cvoid}, Bool)
            )
        end
    end

    @generated function _eval_res_ptr(
            ::Type{H}, ::Type{S}, ::Type{E}, ::Type{Nothing},
            ::Val{REUSE}
        ) where {H, S, E, REUSE}
        quote
            @cfunction(
                $(_EvalResTramp0{H, S, E, REUSE}()), Cvoid,
                (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Float64, Bool, Bool)
            )
        end
    end
    @generated function _eval_res_ptr(
            ::Type{H}, ::Type{S}, ::Type{E}, ::Type{B},
            ::Val{REUSE}
        ) where {H, S, E, B, REUSE}
        quote
            @cfunction(
                $(_EvalResTramp{H, S, E, B, REUSE}()), Cvoid,
                (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Float64, Bool, Ptr{Cvoid}, Bool)
            )
        end
    end

    @generated function _prep_taylor_ptr(::Type{H}, ::Type{S}, ::Type{Nothing}) where {H, S}
        quote
            @cfunction($(_PrepTaylorTramp0{H, S}()), Cvoid, (Ptr{Cvoid}, Ptr{Cvoid}, Float64, Bool, Bool))
        end
    end
    @generated function _prep_taylor_ptr(::Type{H}, ::Type{S}, ::Type{B}) where {H, S, B}
        quote
            @cfunction(
                $(_PrepTaylorTramp{H, S, B}()), Cvoid,
                (Ptr{Cvoid}, Ptr{Cvoid}, Float64, Bool, Ptr{Cvoid}, Bool)
            )
        end
    end

    @generated function _taylor_ptrs(
            ::Type{H}, ::Type{S}, ::Type{ComplexF64}, ::Type{Nothing},
            ::Val{LIN}
        ) where {H, S, LIN}
        M1 = LIN ? 1 : 4
        M2 = LIN ? 2 : 4
        M3 = LIN ? 3 : 4
        quote
            (
                @cfunction(
                    $(_TaylorTramp0{H, S, 1, M1}()), Cvoid,
                    (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Float64, Bool, Bool)
                ),
                @cfunction(
                    $(_TaylorTramp0{H, S, 2, M2}()), Cvoid,
                    (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Float64, Bool, Bool)
                ),
                @cfunction(
                    $(_TaylorTramp0{H, S, 3, M3}()), Cvoid,
                    (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Float64, Bool, Bool)
                ),
            )
        end
    end
    @generated function _taylor_ptrs(
            ::Type{H}, ::Type{S}, ::Type{E}, ::Type{B},
            ::Val{LIN}
        ) where {H, S, E, B, LIN}
        M1 = LIN ? 1 : 4
        M2 = LIN ? 2 : 4
        M3 = LIN ? 3 : 4
        quote
            (
                @cfunction(
                    $(_TaylorTramp{H, S, E, B, 1, M1}()), Cvoid,
                    (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Float64, Bool, Ptr{Cvoid}, Bool)
                ),
                @cfunction(
                    $(_TaylorTramp{H, S, E, B, 2, M2}()), Cvoid,
                    (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Float64, Bool, Ptr{Cvoid}, Bool)
                ),
                @cfunction(
                    $(_TaylorTramp{H, S, E, B, 3, M3}()), Cvoid,
                    (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Float64, Bool, Ptr{Cvoid}, Bool)
                ),
            )
        end
    end

    function _is_default_chord_eval(m::Method)
        u = Base.unwrap_unionall(m.sig)
        length(u.parameters) >= 4 && u.parameters[3] === AbstractHomotopy && u.parameters[4] === ChordSegment
    end

    # Runtime method-availability check (called once per `(H, S, E, B)` rung, never in hot loops)
    function _has_eval_res_method(
            ::Type{H}, ::Type{S}, ::Type{E}, ::Type{B},
            ::Type{WK} = Any
        ) where {H, S, E, B, WK}
        if _has_chord_kernel(H)
            return hasmethod(homotopy_eval_t!, Tuple{Vector{E}, H, Vector{E}, E, E, WK})
        end
        ms = methods(homotopy_eval!, Tuple{Vector{E}, H, S, Vector{E}, Float64, B})
        S === ChordSegment ? any(!_is_default_chord_eval, ms) : !isempty(ms)
    end

    @inline _val_bool(::Val{X}) where {X} = X

    function _build_scalar_vtable(
            ::Type{H}, ::Type{S}, ::Type{E}, ::Type{B}, linear::Bool,
            reuse::Bool, ::Type{WK} = Any
        ) where {H, S, E, B, WK}
        sh = _static_has_eval_res(H)
        has_res = sh isa Val ? _val_bool(sh) : _has_eval_res_method(H, S, E, B, WK)
        res_ptr = if has_res
            sr = _static_reuse_eval(H)
            if sr isa Val
                _eval_res_ptr(H, S, E, B, sr)
            elseif reuse
                _eval_res_ptr(H, S, E, B, Val(true))
            else
                _eval_res_ptr(H, S, E, B, Val(false))
            end
        else
            C_NULL
        end
        sl = _static_linear_t(H)
        tptrs = if sl isa Val
            _taylor_ptrs(H, S, E, B, sl)
        elseif linear
            _taylor_ptrs(H, S, E, B, Val(true))
        else
            @cold _taylor_ptrs(H, S, E, B, Val(false))::NTuple{3, Ptr{Cvoid}}
        end
        _ScalarVTable{E, B}(_eval_jac_ptr(H, S, E, B), res_ptr, _prep_taylor_ptr(H, S, B), tptrs)
    end

    function _build_mixed_res_ptr(::Type{H}, ::Type{S}, reuse::Bool, ::Type{WK} = Any) where {H, S, WK}
        sh = _static_has_eval_res(H)
        has_res = sh isa Val ? _val_bool(sh) : _has_eval_res_method(H, S, ComplexDF64, DDResidualBuf, WK)
        has_res || return C_NULL
        sr = _static_reuse_eval(H)
        if sr isa Val
            return _eval_res_ptr(H, S, ComplexDF64, DDResidualBuf, sr)
        end
        reuse ? _eval_res_ptr(H, S, ComplexDF64, DDResidualBuf, Val(true)) :
            _eval_res_ptr(H, S, ComplexDF64, DDResidualBuf, Val(false))
    end

    function _has_custom_active_path(::Type{H}) where {H}
        any(
            m -> m.sig != Tuple{typeof(set_active_path!), AbstractHomotopy, Int},
            methods(set_active_path!, Tuple{H, Int})
        )
    end
    function _has_custom_active_start(::Type{H}) where {H}
        any(
            m -> m.sig != Tuple{typeof(set_active_start!), AbstractHomotopy, Any},
            methods(set_active_start!, Tuple{H, Any})
        )
    end

    # ---------------------------------------------------------------------------
    # OpaqueHomotopy & OpaqueSegment
    # ---------------------------------------------------------------------------
    @doc """
        OpaqueHomotopy(H::AbstractHomotopy)

    Type-erased wrapper around any [`AbstractHomotopy`](@ref) using native `@cfunction`
    vtables. Every concrete homotopy compiles its own specialized, zero-allocation evaluation
    and Taylor callbacks while `Tracker`, `Endgame`, `ChartBundle`, `HomotopySliceSystem`,
    `_SolverPool`, and `solve` compile once and never recompile for new or composed homotopies.
    """
    mutable struct OpaqueHomotopy <: AbstractHomotopy
        const inner::AbstractHomotopy
        const inner_ref::Any
        const inner_ptr::Ptr{Cvoid}
        const dims::Tuple{Int, Int}
        const np::Int
        const noise_level::Float64
        # Dynamic arc-bend pointer for `ParameterHomotopy(..., path = :arc)` whose `bend[]`
        # can toggle between 0 (linear edge) and nonzero (curved edge) between monodromy edges.
        const bend_ref::Union{Nothing, Base.RefValue{Float64}}
        # Cached O(1) capability flags (zero dynamic dispatch in tracking hot loops)
        const base_linear_t::Bool
        const can_reverse::Bool
        const can_probe::Bool
        const supports_detours::Bool
        const supports_extended::Bool
        const has_reuse::Bool
        const base_keep_batch_tail::Bool
        const is_param::Bool
        const base_is_curved_param::Bool
        const is_geo_param::Bool
        const has_active_path::Bool
        const has_active_start::Bool
        const allow_batch_schur::Bool
        const supports_narrow_batch::Bool
        const has_eager_vtable::Bool
        const ops::_SegmentOps
        const f64::_ScalarVTable{ComplexF64, Nothing}
    end

    function OpaqueHomotopy(H::T) where {T <: AbstractHomotopy}
        H isa OpaqueHomotopy && return H
        href, hptr = _box_handle(H)
        bend_ref = (H isa ParameterHomotopy && H.path === :arc) ? H.bend : nothing
        # For `path = :arc`, base linear/curved flags reflect the `bend[] == 0` state;
        # live `bend_ref[]` overrides them dynamically in `homotopy_is_linear_t`,
        # `_keep_batch_tail`, and `_is_curved_param`.
        base_lin = bend_ref !== nothing ? true : homotopy_is_linear_t(H)
        base_keep = bend_ref !== nothing ? false : _keep_batch_tail(H)
        base_curved = bend_ref !== nothing ? false : _is_curved_param(H)
        has_reuse = _has_reuse_homotopy_eval(H)
        ST = _segment_type_hint(T)
        has_eager = ST !== Nothing
        ops = has_eager ? _make_segment_ops(T, ST) : _SegmentOps(C_NULL, C_NULL)
        wk_type = has_eager ? homotopy_work_type(ComplexF64, T) : Nothing
        f64 = has_eager ?
            _build_scalar_vtable(T, ST, ComplexF64, Nothing, base_lin, has_reuse, wk_type) :
            _ScalarVTable{ComplexF64, Nothing}(C_NULL, C_NULL, C_NULL, (C_NULL, C_NULL, C_NULL))
        OpaqueHomotopy(
            H, href, hptr,
            size(H),
            homotopy_param_dim(H),
            Float64(_noise_level(H)),
            bend_ref,
            base_lin,
            can_reverse(H),
            _can_probe(H),
            supports_complex_detours(H),
            supports_extended_precision(H),
            has_reuse,
            base_keep,
            _is_param_homotopy(H),
            base_curved,
            _is_geo_param(H),
            _has_custom_active_path(T),
            _has_custom_active_start(T),
            allow_batch_schur(H),
            _supports_narrow_batch(H),
            has_eager,
            ops,
            f64,
        )
    end

    # Backward-compatibility alias for docs and user code calling `AnonymousHomotopy(H)`
    const AnonymousHomotopy = OpaqueHomotopy

    const _TrackerHomotopy = OpaqueHomotopy

    @inline solver_homotopy(H::OpaqueHomotopy) = H
    @inline solver_homotopy(H::AbstractHomotopy) = OpaqueHomotopy(H)
    @inline unwrap_homotopy(H::OpaqueHomotopy) = H.inner

    Base.show(io::IO, H::OpaqueHomotopy) =
        print(io, "OpaqueHomotopy(", size(H, 1), " equations, ", size(H, 2), " variables)")

    @inline _is_arc_curved(H::OpaqueHomotopy) = (b = H.bend_ref; b !== nothing && !iszero(b[]))
    @inline Base.size(H::OpaqueHomotopy) = H.dims
    @inline homotopy_is_linear_t(H::OpaqueHomotopy) = H.base_linear_t && !_is_arc_curved(H)
    @inline homotopy_param_dim(H::OpaqueHomotopy) = H.np
    @inline can_reverse(H::OpaqueHomotopy) = H.can_reverse
    @inline _can_probe(H::OpaqueHomotopy) = H.can_probe
    @inline supports_complex_detours(H::OpaqueHomotopy) = H.supports_detours
    @inline supports_extended_precision(H::OpaqueHomotopy) = H.supports_extended
    @inline _has_reuse_homotopy_eval(H::OpaqueHomotopy) = H.has_reuse
    @inline _keep_batch_tail(H::OpaqueHomotopy) = H.base_keep_batch_tail || _is_arc_curved(H)
    @inline _is_param_homotopy(H::OpaqueHomotopy) = H.is_param
    @inline _is_curved_param(H::OpaqueHomotopy) = H.base_is_curved_param || _is_arc_curved(H)
    @inline _is_geo_param(H::OpaqueHomotopy) = H.is_geo_param
    @inline allow_batch_schur(H::OpaqueHomotopy) = H.allow_batch_schur
    @inline _noise_level(H::OpaqueHomotopy) = H.noise_level
    @inline _supports_narrow_batch(H::OpaqueHomotopy) = H.supports_narrow_batch

    # Cold-path lifecycle, algebraic, and metadata forwarders
    has_worker_homotopy(H::OpaqueHomotopy) = has_worker_homotopy(H.inner)
    function worker_homotopy(H::OpaqueHomotopy)::OpaqueHomotopy
        Hw = worker_homotopy(H.inner)
        OpaqueHomotopy(Hw)
    end
    Base.reverse(H::OpaqueHomotopy)::OpaqueHomotopy = OpaqueHomotopy(reverse(H.inner))
    function retarget_homotopy!(H::OpaqueHomotopy, p::AbstractVector, q::AbstractVector)
        retarget_homotopy!(H.inner, p, q)
        H
    end
    parameters_at(H::OpaqueHomotopy, r) = parameters_at(H.inner, r)
    parameters_at_ext(H::OpaqueHomotopy, r::Real) = parameters_at_ext(H.inner, r)
    homotopy_lu(H::OpaqueHomotopy, n::Integer)::SolverLU = homotopy_lu(H.inner, n)
    homotopy_lu(H::OpaqueHomotopy, m::Integer, n::Integer)::SolverLU = homotopy_lu(H.inner, m, n)
    target_system_and_params(H::OpaqueHomotopy) = target_system_and_params(H.inner)
    slice_system_and_params(H::OpaqueHomotopy, r_e::Real) = slice_system_and_params(H.inner, r_e)
    slice_params_ext(H::OpaqueHomotopy, r_e::Real) = slice_params_ext(H.inner, r_e)
    make_extended_aux(::Type{E}, H::OpaqueHomotopy) where {E} = make_extended_aux(E, H.inner)
    _extended_log_ratios(::Type{E}, H::OpaqueHomotopy) where {E} = _extended_log_ratios(E, H.inner)
    _update_ext_log_ratios!(L::Vector{E}, H::OpaqueHomotopy) where {E} =
        _update_ext_log_ratios!(L, H.inner)
    @inline function set_active_start!(H::OpaqueHomotopy, x)
        H.has_active_start && set_active_start!(H.inner, x)
        nothing
    end
    @inline function set_active_path!(H::OpaqueHomotopy, i::Int)
        H.has_active_path && set_active_path!(H.inner, i)
        nothing
    end
    homotopy_params_and_deriv!(
        p::Vector{ComplexF64}, dp::Vector{ComplexF64},
        H::OpaqueHomotopy, c::Float64
    ) =
        homotopy_params_and_deriv!(p, dp, H.inner, c)
    chart_source_system(H::OpaqueHomotopy) = chart_source_system(H.inner)
    function chart_homotopy(H::OpaqueHomotopy, spec, F)
        Hc = chart_homotopy(H.inner, spec, F)
        Hc === nothing ? nothing : solver_homotopy(Hc)
    end
    homotopy_chart_spec(H::OpaqueHomotopy, x::AbstractVector{ComplexF64}, σ::Vector{Float64}; kwargs...) =
        homotopy_chart_spec(H.inner, x, σ; kwargs...)
    can_batch_track(H::OpaqueHomotopy, opts::TrackerOptions) = can_batch_track(H.inner, opts)
    batch_eval_target(H::OpaqueHomotopy) = batch_eval_target(H.inner)
    batch_scaling(H::OpaqueHomotopy) = batch_scaling(H.inner)
    batch_param_dim(H::OpaqueHomotopy) = batch_param_dim(H.inner)

    # ---------------------------------------------------------------------------
    # OpaqueSegment
    # ---------------------------------------------------------------------------
    mutable struct OpaqueSegment
        seg::Tuple{ComplexF64, ComplexF64}
        const inner::Any
        const inner_ref::Any
        const inner_ptr::Ptr{Cvoid}
        const is_param_seg::Bool
        const f64_taylor_is_linear::Bool
        const ops::_SegmentOps
        const f64::_ScalarVTable{ComplexF64, Nothing}
        # Lazy curved-arc M=4 Taylor pointers (only populated if `bend_ref[] != 0`)
        f64_taylor_full::NTuple{3, Ptr{Cvoid}}
        # Lazy extended-precision vtables (built only if a path escalates)
        mixed_init::Bool
        mixed_res::Ptr{Cvoid}
        dd::Union{Nothing, _ScalarVTable{ComplexDF64, _DDBuffer}}
        dd_taylor_full::NTuple{3, Ptr{Cvoid}}
        qd::Union{Nothing, _ScalarVTable{ComplexQD, _QDBuffer}}
        qd_taylor_full::NTuple{3, Ptr{Cvoid}}
    end

    const _TrackerSeg = OpaqueSegment

    @inline unwrap_segment(S::OpaqueSegment) = S.inner
    @inline _segment_ends_at_target(S::OpaqueSegment) =
        S.is_param_seg ? _segment_ends_at_target(S.inner::SegmentState) : S.seg[2] == 0
    @inline _set_restart!(S::OpaqueSegment, H::ParameterHomotopy, anchor) =
        _set_restart!(S.inner::SegmentState, H, anchor)
    @inline _set_restart!(S::OpaqueSegment, H::OpaqueHomotopy, anchor) =
        _set_restart!(S.inner::SegmentState, H.inner::ParameterHomotopy, anchor)
    _probe_inputs(H::OpaqueHomotopy, S::OpaqueSegment) = _probe_inputs(H.inner, S.inner)

    function make_segment(H::OpaqueHomotopy)::OpaqueSegment
        if H.has_eager_vtable
            S = make_segment(H.inner)
            sref, sptr = ismutable(S) ? (S, pointer_from_objref(S)) : _box_handle(S)
            null3 = (C_NULL, C_NULL, C_NULL)
            return OpaqueSegment(
                segment_endpoints(S), S, sref, sptr, S isa SegmentState,
                H.base_linear_t, H.ops, H.f64, null3, false, C_NULL, nothing, null3, nothing, null3
            )
        end
        return @cold _make_opaque_segment(H.inner, H.base_linear_t, H.has_reuse)::OpaqueSegment
    end
    function _make_opaque_segment(H::HT, linear::Bool, reuse::Bool) where {HT <: AbstractHomotopy}
        S = make_segment(H)
        ST = typeof(S)
        sref, sptr = _box_handle(S)
        ops = _make_segment_ops(HT, ST)
        wk_type = S isa ChordSegment ? typeof(S.work) : Nothing
        f64 = _build_scalar_vtable(HT, ST, ComplexF64, Nothing, linear, reuse, wk_type)
        null3 = (C_NULL, C_NULL, C_NULL)
        OpaqueSegment(
            segment_endpoints(S), S, sref, sptr, S isa SegmentState, linear,
            ops, f64, null3, false, C_NULL, nothing, null3, nothing, null3
        )
    end

    # ---------------------------------------------------------------------------
    # Zero-allocation pure-primitive `ccall` dispatchers with explicit `GC.@preserve`
    # ---------------------------------------------------------------------------
    @inline function set_segment!(S::OpaqueSegment, H::OpaqueHomotopy, ca::Number, cb::Number)
        ca_c, cb_c = ComplexF64(ca), ComplexF64(cb)
        GC.@preserve H S ccall(
            S.ops.set_segment, Cvoid,
            (Ptr{Cvoid}, Ptr{Cvoid}, Float64, Float64, Float64, Float64),
            H.inner_ptr, S.inner_ptr, real(ca_c), imag(ca_c), real(cb_c), imag(cb_c)
        )
        S.seg = (ca_c, cb_c)
        S
    end
    @inline function set_segment!(S::OpaqueSegment, H::AbstractHomotopy, ca::Number, cb::Number)
        set_segment!(S.inner, H, ca, cb)
        S.seg = (ComplexF64(ca), ComplexF64(cb))
        S
    end

    @inline function set_remaining!(S::OpaqueSegment, H::OpaqueHomotopy, at)
        at_val, at_start = _split_time(at)
        GC.@preserve H S ccall(
            S.ops.set_remaining, Cvoid,
            (Ptr{Cvoid}, Ptr{Cvoid}, Float64, Bool),
            H.inner_ptr, S.inner_ptr, at_val, at_start
        )
        S
    end
    @inline function set_remaining!(S::OpaqueSegment, H::AbstractHomotopy, at)
        set_remaining!(S.inner, H, at)
        S
    end

    # Lazy rung vtable getters
    @inline _vtable(S::OpaqueSegment, ::OpaqueHomotopy, ::Nothing) = S.f64
    @noinline function _init_dd_vtable!(S::OpaqueSegment, H::OpaqueHomotopy, B::_DDBuffer)::_ScalarVTable{ComplexDF64, _DDBuffer}
        vt = _build_scalar_vtable(
            typeof(H.inner), typeof(S.inner), ComplexDF64, _DDBuffer,
            S.f64_taylor_is_linear, H.has_reuse, typeof(B.aux)
        )
        S.dd = vt
        vt
    end
    @inline function _vtable(S::OpaqueSegment, H::OpaqueHomotopy, B::_DDBuffer)::_ScalarVTable{ComplexDF64, _DDBuffer}
        vt = S.dd
        vt === nothing ? @cold(_init_dd_vtable!(S, H, B))::_ScalarVTable{ComplexDF64, _DDBuffer} : vt
    end
    @noinline function _init_qd_vtable!(S::OpaqueSegment, H::OpaqueHomotopy, B::_QDBuffer)::_ScalarVTable{ComplexQD, _QDBuffer}
        vt = _build_scalar_vtable(
            typeof(H.inner), typeof(S.inner), ComplexQD, _QDBuffer,
            S.f64_taylor_is_linear, H.has_reuse, typeof(B.aux)
        )
        S.qd = vt
        vt
    end
    @inline function _vtable(S::OpaqueSegment, H::OpaqueHomotopy, B::_QDBuffer)::_ScalarVTable{ComplexQD, _QDBuffer}
        vt = S.qd
        vt === nothing ? @cold(_init_qd_vtable!(S, H, B))::_ScalarVTable{ComplexQD, _QDBuffer} : vt
    end

    @noinline function _init_mixed_res!(S::OpaqueSegment, H::OpaqueHomotopy, B::DDResidualBuf)::Ptr{Cvoid}
        ptr = _build_mixed_res_ptr(typeof(H.inner), typeof(S.inner), H.has_reuse, typeof(B.aux))
        S.mixed_res = ptr
        S.mixed_init = true
        ptr
    end
    @inline function _mixed_res_ptr(S::OpaqueSegment, H::OpaqueHomotopy, B::DDResidualBuf)::Ptr{Cvoid}
        S.mixed_init ? S.mixed_res : @cold(_init_mixed_res!(S, H, B))::Ptr{Cvoid}
    end

    @noinline function _init_taylor_full!(
            S::OpaqueSegment, H::OpaqueHomotopy, ::Type{E},
            ::Type{B}
        )::NTuple{3, Ptr{Cvoid}} where {E, B}
        ptrs = _taylor_ptrs(typeof(H.inner), typeof(S.inner), E, B, Val(false))
        if B === Nothing
            S.f64_taylor_full = ptrs
        elseif B === _DDBuffer
            S.dd_taylor_full = ptrs
        else
            S.qd_taylor_full = ptrs
        end
        ptrs
    end

    # Eval + Jacobian
    @inline function _homotopy_eval_and_jac!(
            u::Vector{ComplexF64}, U::Matrix{ComplexF64},
            H::OpaqueHomotopy, S::OpaqueSegment, x::Vector{ComplexF64}, at, ::Nothing, reuse_at::Bool
        )
        ptr = S.f64.eval_jac
        at_val, at_start = _split_time(at)
        GC.@preserve H S u U x ccall(
            ptr, Cvoid,
            (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Float64, Bool, Bool),
            H.inner_ptr, S.inner_ptr, pointer_from_objref(u), pointer_from_objref(U),
            pointer_from_objref(x), at_val, at_start, reuse_at
        )
        nothing
    end
    @inline function _homotopy_eval_and_jac!(
            u::Vector{ComplexF64}, U::Matrix{ComplexF64},
            H::OpaqueHomotopy, S::OpaqueSegment, x::AbstractVector, at, ::Nothing, reuse_at::Bool
        )
        @cold _homotopy_eval_and_jac!(u, U, H.inner, S.inner, x, at, nothing, reuse_at)
        nothing
    end
    @inline function _homotopy_eval_and_jac!(
            u::Vector{E}, U::Matrix{E},
            H::OpaqueHomotopy, S::OpaqueSegment, x::Vector{E}, at, B::Extended{E}, reuse_at::Bool
        ) where {E}
        ptr = _vtable(S, H, B).eval_jac
        at_val, at_start = _split_time(at)
        GC.@preserve H S u U x B ccall(
            ptr, Cvoid,
            (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Float64, Bool, Ptr{Cvoid}, Bool),
            H.inner_ptr, S.inner_ptr, pointer_from_objref(u), pointer_from_objref(U),
            pointer_from_objref(x), at_val, at_start, pointer_from_objref(B), reuse_at
        )
        nothing
    end

    @inline homotopy_eval_and_jac!(
        u::Vector{ComplexF64}, U::Matrix{ComplexF64},
        H::OpaqueHomotopy, S::OpaqueSegment, x::AbstractVector, at, ::Nothing = nothing;
        reuse_at::Bool = false
    ) =
        _homotopy_eval_and_jac!(u, U, H, S, x, at, nothing, reuse_at)
    @inline homotopy_eval_and_jac!(
        u::Vector{E}, U::Matrix{E},
        H::OpaqueHomotopy, S::OpaqueSegment, x::Vector{E}, at, B::Extended{E};
        reuse_at::Bool = false
    ) where {E} =
        _homotopy_eval_and_jac!(u, U, H, S, x, at, B, reuse_at)

    # Residual-only evaluation (returns Bool in `_chord_residual!`, throws in `homotopy_eval!` if absent)
    @inline function _chord_residual!(
            u::Vector{ComplexF64}, H::OpaqueHomotopy, S::OpaqueSegment,
            x::Vector{ComplexF64}, at, ::Nothing, reuse_at::Bool
        )
        ptr = S.f64.eval_res
        ptr == C_NULL && return false
        at_val, at_start = _split_time(at)
        GC.@preserve H S u x ccall(
            ptr, Cvoid,
            (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Float64, Bool, Bool),
            H.inner_ptr, S.inner_ptr, pointer_from_objref(u), pointer_from_objref(x),
            at_val, at_start, reuse_at
        )
        true
    end
    @inline function _chord_residual!(
            u::Vector{ComplexF64}, H::OpaqueHomotopy, S::OpaqueSegment,
            x::AbstractVector, at, ::Nothing, reuse_at::Bool
        )
        S.f64.eval_res == C_NULL && return false
        if H.has_reuse
            @cold homotopy_eval!(u, H.inner, S.inner, x, at, nothing; reuse_at)
        else
            @cold homotopy_eval!(u, H.inner, S.inner, x, at, nothing)
        end
        true
    end
    @inline function _chord_residual!(
            u::Vector{ComplexDF64}, H::OpaqueHomotopy, S::OpaqueSegment,
            x::Vector{ComplexDF64}, at, B::DDResidualBuf, reuse_at::Bool
        )
        ptr = _mixed_res_ptr(S, H, B)
        ptr == C_NULL && return false
        at_val, at_start = _split_time(at)
        GC.@preserve H S u x B ccall(
            ptr, Cvoid,
            (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Float64, Bool, Ptr{Cvoid}, Bool),
            H.inner_ptr, S.inner_ptr, pointer_from_objref(u), pointer_from_objref(x),
            at_val, at_start, pointer_from_objref(B), reuse_at
        )
        true
    end
    @inline function _chord_residual!(
            u::Vector{E}, H::OpaqueHomotopy, S::OpaqueSegment,
            x::Vector{E}, at, B::Extended{E}, reuse_at::Bool
        ) where {E}
        ptr = _vtable(S, H, B).eval_res
        ptr == C_NULL && return false
        at_val, at_start = _split_time(at)
        GC.@preserve H S u x B ccall(
            ptr, Cvoid,
            (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Float64, Bool, Ptr{Cvoid}, Bool),
            H.inner_ptr, S.inner_ptr, pointer_from_objref(u), pointer_from_objref(x),
            at_val, at_start, pointer_from_objref(B), reuse_at
        )
        true
    end

    function homotopy_eval!(
            u::Vector{ComplexF64}, H::OpaqueHomotopy, S::OpaqueSegment,
            x::AbstractVector, at, ::Nothing = nothing; reuse_at::Bool = false
        )
        _chord_residual!(u, H, S, x, at, nothing, reuse_at) ||
            throw(ArgumentError("the custom homotopy needs a residual method for this precision"))
        nothing
    end
    function homotopy_eval!(
            u::Vector{ComplexDF64}, H::OpaqueHomotopy, S::OpaqueSegment,
            x::Vector{ComplexDF64}, at, B::DDResidualBuf; reuse_at::Bool = false
        )
        _chord_residual!(u, H, S, x, at, B, reuse_at) ||
            throw(ArgumentError("the custom homotopy needs a residual method for this precision"))
        nothing
    end
    function homotopy_eval!(
            u::Vector{E}, H::OpaqueHomotopy, S::OpaqueSegment,
            x::Vector{E}, at, B::Extended{E}; reuse_at::Bool = false
        ) where {E}
        _chord_residual!(u, H, S, x, at, B, reuse_at) ||
            throw(ArgumentError("the custom homotopy needs a residual method for this precision"))
        nothing
    end

    # Prepare Taylor
    @inline function _homotopy_prepare_taylor!(
            H::OpaqueHomotopy, S::OpaqueSegment, at, ::Nothing,
            reuse_at::Bool
        )
        ptr = S.f64.prepare_taylor
        at_val, at_start = _split_time(at)
        GC.@preserve H S ccall(
            ptr, Cvoid,
            (Ptr{Cvoid}, Ptr{Cvoid}, Float64, Bool, Bool),
            H.inner_ptr, S.inner_ptr, at_val, at_start, reuse_at
        )
        nothing
    end
    @inline function _homotopy_prepare_taylor!(
            H::OpaqueHomotopy, S::OpaqueSegment, at, B::Extended,
            reuse_at::Bool
        )
        ptr = _vtable(S, H, B).prepare_taylor
        at_val, at_start = _split_time(at)
        GC.@preserve H S B ccall(
            ptr, Cvoid,
            (Ptr{Cvoid}, Ptr{Cvoid}, Float64, Bool, Ptr{Cvoid}, Bool),
            H.inner_ptr, S.inner_ptr, at_val, at_start, pointer_from_objref(B), reuse_at
        )
        nothing
    end

    @inline homotopy_prepare_taylor!(
        H::OpaqueHomotopy, S::OpaqueSegment, at, ::Nothing = nothing;
        reuse_at::Bool = false
    ) =
        _homotopy_prepare_taylor!(H, S, at, nothing, reuse_at)
    @inline homotopy_prepare_taylor!(
        H::OpaqueHomotopy, S::OpaqueSegment, at, B::Extended;
        reuse_at::Bool = false
    ) =
        _homotopy_prepare_taylor!(H, S, at, B, reuse_at)

    # Taylor evaluation
    @inline function homotopy_taylor!(
            u::Vector{ComplexF64}, ::Val{K}, H::OpaqueHomotopy,
            S::OpaqueSegment, tx::ModelKit.TaylorVector{M, ComplexF64}, at, ::Nothing,
            incremental::Bool
        ) where {K, M}
        ptr = if S.f64_taylor_is_linear
            if M == K
                S.f64.taylor[K]
            elseif M == 4
                ptrs = S.f64_taylor_full
                ptrs[1] == C_NULL && (ptrs = @cold(_init_taylor_full!(S, H, ComplexF64, Nothing))::NTuple{3, Ptr{Cvoid}})
                ptrs[K]
            else
                C_NULL
            end
        else
            M == 4 ? S.f64.taylor[K] : C_NULL
        end
        if ptr == C_NULL
            @cold homotopy_taylor!(u, Val(K), H.inner, S.inner, tx, at, nothing, incremental)
            return nothing
        end
        tx_data = tx.data
        at_val, at_start = _split_time(at)
        GC.@preserve H S u tx_data ccall(
            ptr, Cvoid,
            (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Float64, Bool, Bool),
            H.inner_ptr, S.inner_ptr, pointer_from_objref(u), pointer_from_objref(tx_data),
            at_val, at_start, incremental
        )
        nothing
    end
    @inline homotopy_taylor!(
        u::Vector{ComplexF64}, V::Val{K}, H::OpaqueHomotopy,
        S::OpaqueSegment, tx::ModelKit.TaylorVector{M, ComplexF64}, at, ::Nothing = nothing;
        incremental::Bool = false
    ) where {K, M} = homotopy_taylor!(u, V, H, S, tx, at, nothing, incremental)

    @inline function homotopy_taylor!(
            u::Vector{E}, ::Val{K}, H::OpaqueHomotopy,
            S::OpaqueSegment, tx::ModelKit.TaylorVector{M, E}, at, B::Extended{E},
            incremental::Bool
        ) where {K, M, E}
        vt = _vtable(S, H, B)
        ptr = if S.f64_taylor_is_linear
            if M == K
                vt.taylor[K]
            elseif M == 4
                ptrs = B isa _DDBuffer ? S.dd_taylor_full : S.qd_taylor_full
                ptrs[1] == C_NULL && (ptrs = @cold(_init_taylor_full!(S, H, E, typeof(B)))::NTuple{3, Ptr{Cvoid}})
                ptrs[K]
            else
                C_NULL
            end
        else
            M == 4 ? vt.taylor[K] : C_NULL
        end
        if ptr == C_NULL
            @cold homotopy_taylor!(u, Val(K), H.inner, S.inner, tx, at, B, incremental)
            return nothing
        end
        tx_data = tx.data
        at_val, at_start = _split_time(at)
        GC.@preserve H S u tx_data B ccall(
            ptr, Cvoid,
            (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Float64, Bool, Ptr{Cvoid}, Bool),
            H.inner_ptr, S.inner_ptr, pointer_from_objref(u), pointer_from_objref(tx_data),
            at_val, at_start, pointer_from_objref(B), incremental
        )
        nothing
    end
    @inline homotopy_taylor!(
        u::Vector{E}, V::Val{K}, H::OpaqueHomotopy,
        S::OpaqueSegment, tx::ModelKit.TaylorVector{M, E}, at, B::Extended{E};
        incremental::Bool = false
    ) where {K, M, E} = homotopy_taylor!(u, V, H, S, tx, at, B, incremental)

end # !WASM_BUILD
