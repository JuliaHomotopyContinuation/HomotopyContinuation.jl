# Variable-width decoupled active-lane-refill SIMD batch tracker (`src/batch_tracker.jl`).
#
# The four queues keep polynomial, Jacobian and Taylor evaluation up to eight lanes
# wide. Larger square systems use scalar LU factors that stay with each slot.
#
# Architecture notes (keeping compile times < 1s globally):
# - Flat top-level functions (zero nested closures, zero closure-type specialization).
# - Cold handoff/retirement helpers are `@noinline` so hot loops stay tiny in LLVM.
# - Fixed start-index chunks (`BATCH_CHUNK`) ensure 100% bitwise determinism across
#   `workers = 1, 2, 4, ...`.

using .ModelKit: ComplexVec, TaylorVector

const BATCH_W = 8
const BATCH_POOL = 32
const BATCH_CHUNK = 48
const BATCH_MIN_PATHS = 2

# Always use 8-wide SIMD batches (`BATCH_W = 8`) with lane masking for smaller groups,
# avoiding triple compilation of W = 2, 4, 8 batch-tracker and SIMD LA kernels.
@inline _batch_width(::Int) = BATCH_W
@inline _batch_width(H, ::Int) = BATCH_W
@inline _batch_group(H, n::Int) = n >= BATCH_W ||
    (n >= BATCH_MIN_PATHS && _supports_narrow_batch(H))

const BATCH_MAX_DENSE_N = 56
const BATCH_MAX_BLOCK_SCHUR_G = 80
# Bound the memory for 32 independent factorizations and the packed Jacobian.
const BATCH_MAX_SLOT_N = 96
const BATCH_MAX_OVERDET_M = 128

mutable struct BatchSlot
    path_idx::Int
    st::TrackState
    x̂::Vector{ComplexF64}
    Δx::Vector{ComplexF64}
    u::Vector{ComplexF64}
    ẋ::Vector{ComplexF64}
    M::Vector{Float64}
    w::Vector{Float64}
    inv_w::Vector{Float64}
    tx::Matrix{ComplexF64}     # (4, n)
    τ::Float64
    τ_fwd::Float64
    lu::SolverLU
    # Active Newton-step state
    r′::Float64
    h::Float64
    iters::Int
    prev_nrm::Float64
    last_nrm::Float64
    last_Θ::Float64
    conv_iters::Int
    conv_Θ::Float64
end

function BatchSlot(m::Int, n::Int, lu)
    return BatchSlot(
        0,
        TrackState(Vector{ComplexF64}(undef, n), 0.05),
        Vector{ComplexF64}(undef, n),
        Vector{ComplexF64}(undef, n),
        Vector{ComplexF64}(undef, m),
        Vector{ComplexF64}(undef, n),
        zeros(Float64, n),
        ones(Float64, n),
        ones(Float64, n),
        zeros(ComplexF64, 4, n),
        NO_POLE,
        Inf,
        SolverLU(lu),
        1.0, 0.0, 0, Inf, NaN, NaN, 0, NaN,
    )
end
BatchSlot(n::Int, lu) = BatchSlot(n, n, lu)

# When an arc drains, the Newton and Taylor queues can have very few
# live lanes. Keep the same slots and queue order but evaluate a narrower
# polynomial tape and solve the corresponding dense systems together.
mutable struct _ArcBatch{N}
    homotopy::ParameterHomotopy{ModelKit.InterpretedSystem}
    m::Int
    n::Int
    F_int::ModelKit.InterpretedSystem
    lu8::BatchSplitLU{N}
    x8::Vector{ComplexVec{N}}
    p8::Vector{ComplexVec{N}}
    u8::Vector{ComplexVec{N}}
    Δx8::Vector{ComplexVec{N}}
    dy1::Vector{ComplexVec{N}}
    dy2::Vector{ComplexVec{N}}
    tx1::TaylorVector{1, ComplexVec{N}}
    tx2::TaylorVector{2, ComplexVec{N}}
    tx3::TaylorVector{3, ComplexVec{N}}
    tp_arc::TaylorVector{4, ComplexVec{N}}
    scale_c::Nothing
    scale_d::Nothing
    pH::Vector{ComplexF64}
    qH::Vector{ComplexF64}
    pq::Vector{ComplexF64}
    slots::Vector{BatchSlot}
    batch_ids::Vector{Int}
    conv_lanes::Vector{Int}
    r_buf::Vector{Float64}
    fp_buf::Vector{Bool}
    s_buf::Vector{Float64}
    tapes::ModelKit.Tapes{Vector{ComplexVec{N}}, ComplexVec{N}}
end

mutable struct BatchWorkspace{N}
    homotopy::_TrackerHomotopy
    m::Int
    n::Int
    np::Int
    F_int::Any
    F_sys::Union{Nothing, ModelKit.InterpretedSystem}
    has_direct_param_tape::Bool
    vtable::_BatchVTable{N}
    lu8::BatchSolverLU{N}
    schur_input::Union{Nothing, SchurTapePlan}
    block_schur_input::Union{Nothing, BlockSchurTapePlan}
    tri_schur_input::Union{Nothing, TriSchurTapePlan}
    banded_input::Union{Nothing, BandedTapePlan}
    direct_jac::Bool
    p_in_jac::Bool
    immediate_thresh::Int
    slope_gen::Int
    # Preallocated SIMD evaluation buffers
    x8::Vector{ComplexVec{N}}
    p8::Vector{ComplexVec{N}}
    t8::Base.RefValue{ComplexVec{N}}
    omc8::Base.RefValue{ComplexVec{N}}
    dt8::Base.RefValue{ComplexVec{N}}
    batch_work::Any
    batch_work_ref::Any
    batch_work_ptr::Ptr{Cvoid}
    u8::Vector{ComplexVec{N}}
    U8::Matrix{ComplexVec{N}}
    Δx8::Vector{ComplexVec{N}}
    dy1::Vector{ComplexVec{N}}
    dy2::Vector{ComplexVec{N}}
    tx1::TaylorVector{1, ComplexVec{N}}
    tx2::TaylorVector{2, ComplexVec{N}}
    tx3::TaylorVector{3, ComplexVec{N}}
    tp_lin::TaylorVector{2, ComplexVec{N}}
    tp_arc::TaylorVector{4, ComplexVec{N}}
    # Optional row/column scaling for G(y) = c .* F(d .* y)
    scale_c::Union{Nothing, Vector{Float64}}
    scale_d::Union{Nothing, Vector{Float64}}
    # Precomputed chord parameter vectors (avoid touching ParameterHomotopy in hot loops)
    pH::Vector{ComplexF64}
    qH::Vector{ComplexF64}
    pq::Vector{ComplexF64}
    p_slope_sc::Vector{ComplexF64}
    # Active slot pool + queues
    slots::Vector{BatchSlot}
    free_slots::Vector{Int}
    q_init::Vector{Int}
    q_iter1::Vector{Int}
    q_iter2::Vector{Int}
    q_taylor::Vector{Int}
    batch_ids::Vector{Int}
    conv_lanes::Vector{Int}
    r_buf::Vector{Float64}
    fp_buf::Vector{Bool}
    s_buf::Vector{Float64}
    jac_row_ptr::Vector{Int32}
    jac_col_idx::Vector{Int32}
    jac_slot_idx::Vector{Int32}
    jac_tape::Union{Nothing, Vector{ComplexVec{N}}}
    jac_p_offset::Int
    probe_x::Vector{ComplexF64}
    probe_p::Vector{ComplexF64}
    active::Int
    pair::Union{Nothing, _ArcBatch{2}}
    quad::Union{Nothing, _ArcBatch{4}}
    qr_det_lu::Union{Nothing, BatchSplitLU{N}}
end

const _BatchBuffers = Union{BatchWorkspace, _ArcBatch}
@inline _width(::BatchWorkspace{N}) where {N} = N
@inline _width(::_ArcBatch{N}) where {N} = N

function _ArcBatch(W::BatchWorkspace, ::Val{N}) where {N}
    T = ComplexVec{N}
    n, np = W.n, W.np
    H_param = unwrap_homotopy(W.homotopy)::ParameterHomotopy{ModelKit.InterpretedSystem}
    F_sys = W.F_sys::ModelKit.InterpretedSystem
    return _ArcBatch{N}(
        H_param, n, n, F_sys, BatchSplitLU{N}(n),
        zeros(T, n), zeros(T, np), zeros(T, n), zeros(T, n), zeros(T, n), zeros(T, n),
        TaylorVector{1}(T, n), TaylorVector{2}(T, n), TaylorVector{3}(T, n),
        TaylorVector{4}(T, np), nothing, nothing, W.pH, W.qH, W.pq,
        W.slots, W.batch_ids, W.conv_lanes, W.r_buf, W.fp_buf, W.s_buf,
        ModelKit.tapes(F_sys.cache, Vector{T})
    )
end

@inline _batch_buffers(W::BatchWorkspace, m, opts) = W

function _evaluate_factor!(A::_ArcBatch, opts::TrackerOptions)
    ModelKit.execute!(A.u8, A.lu8.M, A.tapes.jac, A.x8, A.p8)
    LA.factor_batch_split!(A.lu8)
    return nothing
end
@inline _evaluate_factor!(A::_ArcBatch, opts::TrackerOptions, ::Bool) = _evaluate_factor!(A, opts)

@inline extract_lane!(slot::SolverLU, lu::BatchSplitLU, w::Int) =
    extract_lane!(slot.split::SplitLU, lu, w)

init_batch_homotopy!(::BatchWorkspace, ::AbstractHomotopy) = nothing

# Automatic 2/4/8-wide SIMD batch bridge for any `AbstractHomotopy` implementing the
# generic-`E` `(c, omc, dc)` chord kernels (`_has_chord_kernel(H) == true`).
function can_batch_track(H::AbstractHomotopy, options::TrackerOptions)
    _has_chord_kernel(H) || return false
    options.residual === :double_double && return false
    options.predictor_order == 3 || return false
    m, n = size(H)
    n >= 1 && m >= n || return false
    if m > n
        return n <= BATCH_MAX_DENSE_N && m <= BATCH_MAX_OVERDET_M
    end
    F_int = batch_eval_target(H)
    return n <= BATCH_MAX_DENSE_N ||
        (F_int isa ModelKit.InterpretedSystem && allow_batch_schur(H) && schur_layout(F_int) !== nothing)
end

@inline function set_batch_chord!(
        W::BatchWorkspace{N}, ::AbstractHomotopy,
        ca::Float64, cb::Float64, ::Bool
    ) where {N}
    W.dt8[] = ComplexVec{N}(ComplexF64(cb - ca))
    return nothing
end

@inline function pack_batch_homotopy!(
        W::BatchWorkspace{N}, ::AbstractHomotopy,
        ca::Float64, cb::Float64, is_chord::Bool, ::Bool
    ) where {N}
    r_buf = W.r_buf
    d = ca - cb
    om_cb = 1.0 - cb
    cr = ntuple(w -> @inbounds(is_chord ? (cb + r_buf[w] * d) : r_buf[w]), Val(N))
    omr = ntuple(w -> @inbounds(is_chord ? (om_cb - r_buf[w] * d) : (1.0 - r_buf[w])), Val(N))
    zi = ntuple(_ -> 0.0, Val(N))
    W.t8[] = ComplexVec(cr, zi)
    W.omc8[] = ComplexVec(omr, zi)
    return nothing
end

@inline function batch_eval_and_jac!(W::BatchWorkspace{N}, H::AbstractHomotopy) where {N}
    homotopy_eval_and_jac_t!(
        W.u8, W.U8, H, W.x8, W.t8[], W.omc8[],
        _as_work(ComplexVec{N}, H, W.batch_work)
    )
    return nothing
end

@inline function batch_taylor!(
        W::BatchWorkspace{N}, H::AbstractHomotopy, ::Val{K}, tx,
        incremental::Bool
    ) where {N, K}
    batch_taylor!(W, H, Val(K), tx; incremental)
    return nothing
end
@inline function batch_taylor!(
        W::BatchWorkspace{N}, H::AbstractHomotopy, ::Val{K}, tx;
        incremental::Bool = false
    ) where {N, K}
    homotopy_taylor_t!(
        W.u8, Val(K), H, tx, W.t8[], W.omc8[], W.dt8[],
        _as_work(ComplexVec{N}, H, W.batch_work), incremental
    )
    return nothing
end

@static if WASM_BUILD

    @inline _has_batch_eval_values(W::BatchWorkspace) =
        (_is_param_homotopy(W.homotopy) && W.F_sys !== nothing) || W.F_int !== nothing
    @inline _make_batch_vtable(::AbstractHomotopy, ::Any, ::Val{N}) where {N} = _BatchVTable{N}()

else # !WASM_BUILD

    struct _BatchSetChordTramp{H, N} <: Function end
    function (::_BatchSetChordTramp{H, N})(
            wp::Ptr{Cvoid}, hp::Ptr{Cvoid},
            ca::Float64, cb::Float64, is_chord::Bool
        )::Cvoid where {H, N}
        set_batch_chord!(
            unsafe_pointer_to_objref(wp)::BatchWorkspace{N},
            _unbox_handle(H, hp), ca, cb, is_chord
        )
        nothing
    end

    struct _BatchPackTramp{H, N} <: Function end
    function (::_BatchPackTramp{H, N})(
            wp::Ptr{Cvoid}, hp::Ptr{Cvoid},
            ca::Float64, cb::Float64, is_chord::Bool, for_taylor::Bool
        )::Cvoid where {H, N}
        pack_batch_homotopy!(
            unsafe_pointer_to_objref(wp)::BatchWorkspace{N},
            _unbox_handle(H, hp), ca, cb, is_chord, for_taylor
        )
        nothing
    end

    struct _BatchEvalJacTramp{H, N} <: Function end
    function (::_BatchEvalJacTramp{H, N})(wp::Ptr{Cvoid}, hp::Ptr{Cvoid})::Cvoid where {H, N}
        batch_eval_and_jac!(
            unsafe_pointer_to_objref(wp)::BatchWorkspace{N},
            _unbox_handle(H, hp)
        )
        nothing
    end

    struct _BatchChordEvalJacTramp{H, WK, N} <: Function end
    function (::_BatchChordEvalJacTramp{H, WK, N})(wp::Ptr{Cvoid}, hp::Ptr{Cvoid})::Cvoid where {H, WK, N}
        W = unsafe_pointer_to_objref(wp)::BatchWorkspace{N}
        H_inner = _unbox_handle(H, hp)
        wk = WK === Nothing ? nothing : _unbox_handle(WK, W.batch_work_ptr)
        homotopy_eval_and_jac_t!(W.u8, W.U8, H_inner, W.x8, W.t8[], W.omc8[], wk)
        nothing
    end

    struct _BatchTaylorTramp{H, N, K} <: Function end
    function (::_BatchTaylorTramp{H, N, K})(
            wp::Ptr{Cvoid}, hp::Ptr{Cvoid},
            txp::Ptr{Cvoid}, inc::Bool
        )::Cvoid where {H, N, K}
        W = unsafe_pointer_to_objref(wp)::BatchWorkspace{N}
        H_inner = _unbox_handle(H, hp)
        tx = TaylorVector{K, ComplexVec{N}}(unsafe_pointer_to_objref(txp)::Matrix{ComplexVec{N}})
        batch_taylor!(W, H_inner, Val(K), tx, inc)
        nothing
    end

    struct _BatchChordTaylorTramp{H, WK, N, K} <: Function end
    function (::_BatchChordTaylorTramp{H, WK, N, K})(
            wp::Ptr{Cvoid}, hp::Ptr{Cvoid},
            txp::Ptr{Cvoid}, inc::Bool
        )::Cvoid where {H, WK, N, K}
        W = unsafe_pointer_to_objref(wp)::BatchWorkspace{N}
        H_inner = _unbox_handle(H, hp)
        wk = WK === Nothing ? nothing : _unbox_handle(WK, W.batch_work_ptr)
        tx = TaylorVector{K, ComplexVec{N}}(unsafe_pointer_to_objref(txp)::Matrix{ComplexVec{N}})
        homotopy_taylor_t!(W.u8, Val(K), H_inner, tx, W.t8[], W.omc8[], W.dt8[], wk, inc)
        nothing
    end

    struct _BatchGeoTaylorTramp{H, N} <: Function end
    function (::_BatchGeoTaylorTramp{H, N})(
            wp::Ptr{Cvoid}, hp::Ptr{Cvoid},
            ca::Float64, cb::Float64
        )::Cvoid where {H, N}
        _pack_geo_taylor_from_p8!(
            unsafe_pointer_to_objref(wp)::BatchWorkspace{N},
            _unbox_handle(H, hp), ca, cb
        )
        nothing
    end

    struct _BatchEvalValuesTramp{H, N} <: Function end
    function (::_BatchEvalValuesTramp{H, N})(
            wp::Ptr{Cvoid}, hp::Ptr{Cvoid},
            up::Ptr{Cvoid}, xp::Ptr{Cvoid}, ::Bool
        )::Cvoid where {H, N}
        W = unsafe_pointer_to_objref(wp)::BatchWorkspace{N}
        H_inner = _unbox_handle(H, hp)
        u = unsafe_pointer_to_objref(up)::Vector{ComplexVec{N}}
        x = unsafe_pointer_to_objref(xp)::Vector{ComplexVec{N}}
        ModelKit.evaluate!(u, batch_eval_target(H_inner), x, W.p8)
        nothing
    end

    struct _BatchChordEvalTramp{H, WK, N} <: Function end
    function (::_BatchChordEvalTramp{H, WK, N})(
            wp::Ptr{Cvoid}, hp::Ptr{Cvoid},
            up::Ptr{Cvoid}, xp::Ptr{Cvoid}, ::Bool
        )::Cvoid where {H, WK, N}
        W = unsafe_pointer_to_objref(wp)::BatchWorkspace{N}
        H_inner = _unbox_handle(H, hp)
        wk = WK === Nothing ? nothing : _unbox_handle(WK, W.batch_work_ptr)
        u = unsafe_pointer_to_objref(up)::Vector{ComplexVec{N}}
        x = unsafe_pointer_to_objref(xp)::Vector{ComplexVec{N}}
        homotopy_eval_t!(u, H_inner, x, W.t8[], W.omc8[], wk)
        nothing
    end

    struct _BatchCustomEvalValuesTramp{H, N} <: Function end
    function (::_BatchCustomEvalValuesTramp{H, N})(
            wp::Ptr{Cvoid}, hp::Ptr{Cvoid},
            up::Ptr{Cvoid}, xp::Ptr{Cvoid}, first_call::Bool
        )::Cvoid where {H, N}
        W = unsafe_pointer_to_objref(wp)::BatchWorkspace{N}
        H_inner = _unbox_handle(H, hp)
        u = unsafe_pointer_to_objref(up)::Vector{ComplexVec{N}}
        x = unsafe_pointer_to_objref(xp)::Vector{ComplexVec{N}}
        batch_eval_values!(W, H_inner, u, x, first_call)
        nothing
    end

    @generated function _batch_vtable_ptrs(
            ::Type{H}, ::Val{N}, ::Val{GEO}, ::Val{EV},
            ::Val{CUST_EV} = Val(false)
        ) where {H, N, GEO, EV, CUST_EV}
        geo_ex = GEO ? :(
                @cfunction(
                    $(_BatchGeoTaylorTramp{H, N}()), Cvoid,
                    (Ptr{Cvoid}, Ptr{Cvoid}, Float64, Float64)
                )
            ) : :C_NULL
        ev_ex = CUST_EV ? :(
                @cfunction(
                    $(_BatchCustomEvalValuesTramp{H, N}()), Cvoid,
                    (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Bool)
                )
            ) :
            EV ? :(
                @cfunction(
                    $(_BatchEvalValuesTramp{H, N}()), Cvoid,
                    (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Bool)
                )
            ) : :C_NULL
        quote
            _BatchVTable{N}(
                @cfunction(
                    $(_BatchSetChordTramp{H, N}()), Cvoid,
                    (Ptr{Cvoid}, Ptr{Cvoid}, Float64, Float64, Bool)
                ),
                @cfunction(
                    $(_BatchPackTramp{H, N}()), Cvoid,
                    (Ptr{Cvoid}, Ptr{Cvoid}, Float64, Float64, Bool, Bool)
                ),
                @cfunction(
                    $(_BatchEvalJacTramp{H, N}()), Cvoid,
                    (Ptr{Cvoid}, Ptr{Cvoid})
                ),
                (
                    @cfunction(
                        $(_BatchTaylorTramp{H, N, 1}()), Cvoid,
                        (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Bool)
                    ),
                    @cfunction(
                        $(_BatchTaylorTramp{H, N, 2}()), Cvoid,
                        (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Bool)
                    ),
                    @cfunction(
                        $(_BatchTaylorTramp{H, N, 3}()), Cvoid,
                        (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Bool)
                    ),
                ),
                $geo_ex,
                $ev_ex,
            )
        end
    end

    @generated function _batch_chord_vtable_ptrs(::Type{H}, ::Type{WK}, ::Val{N}, ::Val{HAS_EV}) where {H, WK, N, HAS_EV}
        ev_ex = HAS_EV ? :(
                @cfunction(
                    $(_BatchChordEvalTramp{H, WK, N}()), Cvoid,
                    (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Bool)
                )
            ) : :C_NULL
        quote
            _BatchVTable{N}(
                @cfunction(
                    $(_BatchSetChordTramp{H, N}()), Cvoid,
                    (Ptr{Cvoid}, Ptr{Cvoid}, Float64, Float64, Bool)
                ),
                @cfunction(
                    $(_BatchPackTramp{H, N}()), Cvoid,
                    (Ptr{Cvoid}, Ptr{Cvoid}, Float64, Float64, Bool, Bool)
                ),
                @cfunction(
                    $(_BatchChordEvalJacTramp{H, WK, N}()), Cvoid,
                    (Ptr{Cvoid}, Ptr{Cvoid})
                ),
                (
                    @cfunction(
                        $(_BatchChordTaylorTramp{H, WK, N, 1}()), Cvoid,
                        (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Bool)
                    ),
                    @cfunction(
                        $(_BatchChordTaylorTramp{H, WK, N, 2}()), Cvoid,
                        (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Bool)
                    ),
                    @cfunction(
                        $(_BatchChordTaylorTramp{H, WK, N, 3}()), Cvoid,
                        (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Bool)
                    ),
                ),
                C_NULL,
                $ev_ex,
            )
        end
    end

    @inline _has_batch_eval_values(W::BatchWorkspace) =
        (_is_param_homotopy(W.homotopy) && W.F_sys !== nothing) ||
        (!WASM_BUILD && W.vtable.eval_values != C_NULL) ||
        W.F_int !== nothing
    @inline _supports_batch_eval_values(::AbstractHomotopy, ::Any) = true

    @noinline function _make_batch_vtable(H::HT, batch_work::WK, ::Val{N})::_BatchVTable{N} where {HT <: AbstractHomotopy, WK, N}
        if _has_chord_kernel(HT)
            sh = _static_has_batch_eval_t(HT)
            if sh isa Val
                return _batch_chord_vtable_ptrs(HT, WK, Val(N), sh)
            end
            has_ev = hasmethod(
                homotopy_eval_t!,
                Tuple{Vector{ComplexVec{N}}, HT, Vector{ComplexVec{N}}, ComplexVec{N}, ComplexVec{N}, WK}
            )
            return has_ev ? _batch_chord_vtable_ptrs(HT, WK, Val(N), Val(true)) :
                _batch_chord_vtable_ptrs(HT, WK, Val(N), Val(false))
        end
        if _supports_custom_batch(H)
            if _supports_batch_eval_values(H, batch_work) && hasmethod(
                    batch_eval_values!,
                    Tuple{BatchWorkspace{N}, HT, Vector{ComplexVec{N}}, Vector{ComplexVec{N}}, Bool}
                )
                return _batch_vtable_ptrs(HT, Val(N), Val(false), Val(false), Val(true))
            end
            return _batch_vtable_ptrs(HT, Val(N), Val(false), Val(false))
        end
        is_geo = _is_geo_param(H)
        need_ev = HT <: ParameterHomotopy &&
            !(HT <: ParameterHomotopy{ModelKit.InterpretedSystem}) &&
            !(batch_eval_target(H) isa ModelKit.InterpretedSystem)
        if is_geo
            return need_ev ?
                (@cold _batch_vtable_ptrs(HT, Val(N), Val(true), Val(true))::_BatchVTable{N}) :
                (@cold _batch_vtable_ptrs(HT, Val(N), Val(true), Val(false))::_BatchVTable{N})
        end
        return need_ev ?
            (@cold _batch_vtable_ptrs(HT, Val(N), Val(false), Val(true))::_BatchVTable{N}) :
            _batch_vtable_ptrs(HT, Val(N), Val(false), Val(false))
    end

    init_batch_homotopy!(W::BatchWorkspace, H::OpaqueHomotopy) = init_batch_homotopy!(W, H.inner)

    @inline function set_batch_chord!(
            W::BatchWorkspace{N}, H::OpaqueHomotopy,
            ca::Float64, cb::Float64, is_chord::Bool
        ) where {N}
        GC.@preserve W H ccall(
            W.vtable.set_chord, Cvoid,
            (Ptr{Cvoid}, Ptr{Cvoid}, Float64, Float64, Bool),
            pointer_from_objref(W), H.inner_ptr, ca, cb, is_chord
        )
        nothing
    end

    @inline function pack_batch_homotopy!(
            W::BatchWorkspace{N}, H::OpaqueHomotopy,
            ca::Float64, cb::Float64, is_chord::Bool, for_taylor::Bool
        ) where {N}
        GC.@preserve W H ccall(
            W.vtable.pack, Cvoid,
            (Ptr{Cvoid}, Ptr{Cvoid}, Float64, Float64, Bool, Bool),
            pointer_from_objref(W), H.inner_ptr, ca, cb, is_chord, for_taylor
        )
        nothing
    end

    @inline function batch_eval_and_jac!(W::BatchWorkspace{N}, H::OpaqueHomotopy) where {N}
        GC.@preserve W H ccall(
            W.vtable.eval_jac, Cvoid,
            (Ptr{Cvoid}, Ptr{Cvoid}), pointer_from_objref(W), H.inner_ptr
        )
        nothing
    end

    @inline function batch_taylor!(
            W::BatchWorkspace{N}, H::OpaqueHomotopy, ::Val{K},
            tx::TaylorVector{K, ComplexVec{N}}, incremental::Bool
        ) where {N, K}
        tx_data = tx.data
        GC.@preserve W H tx_data ccall(
            W.vtable.taylor[K], Cvoid,
            (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Bool),
            pointer_from_objref(W), H.inner_ptr, pointer_from_objref(tx_data), incremental
        )
        nothing
    end
    @inline function batch_taylor!(
            W::BatchWorkspace{N}, H::OpaqueHomotopy, ::Val{K}, tx,
            incremental::Bool
        ) where {N, K}
        batch_taylor!(W, H.inner, Val(K), tx, incremental)
        nothing
    end
    @inline batch_taylor!(
        W::BatchWorkspace{N}, H::OpaqueHomotopy, V::Val{K}, tx;
        incremental::Bool = false
    ) where {N, K} = batch_taylor!(W, H, V, tx, incremental)

    @inline function _pack_geo_taylor_from_p8!(
            W::BatchWorkspace{N}, H::OpaqueHomotopy,
            ca::Float64, cb::Float64
        ) where {N}
        ptr = W.vtable.pack_geo_taylor
        GC.@preserve W H ccall(
            ptr, Cvoid,
            (Ptr{Cvoid}, Ptr{Cvoid}, Float64, Float64),
            pointer_from_objref(W), H.inner_ptr, ca, cb
        )
        nothing
    end

end # !WASM_BUILD

BatchWorkspace(H::AbstractHomotopy) = BatchWorkspace(H, Val(BATCH_W))

const _BatchWorkspaceHomotopy = WASM_BUILD ? AbstractHomotopy : _TrackerHomotopy

@static if !WASM_BUILD
    BatchWorkspace(H::AbstractHomotopy, ::Val{N}) where {N} =
        BatchWorkspace(solver_homotopy(H), Val(N))
end

@noinline function _make_cold_batch_lu(
        ::Val{N}, layout, blayout, crlayout, trlayout, bandlayout,
        m::Int, n::Int, pool::Int
    )::Tuple{BatchSolverLU{N}, Vector{BatchSlot}} where {N}
    if m > n
        return (
            BatchSolverLU(BatchQR{N}(m, n)),
            [BatchSlot(m, n, SplitQR(m, n)) for _ in 1:pool],
        )
    elseif layout !== nothing
        return (
            BatchSolverLU(BatchSchurLU{N}(layout)),
            [BatchSlot(n, n, SchurLU(layout)) for _ in 1:pool],
        )
    elseif blayout !== nothing
        return (
            BatchSolverLU(BatchBlockSchurLU{N}(blayout, n)),
            [BatchSlot(n, n, BlockSchurLU(blayout, n)) for _ in 1:pool],
        )
    elseif crlayout !== nothing
        return (
            BatchSolverLU(BatchConstRowSchurLU{N}(crlayout)),
            [BatchSlot(n, n, ConstRowSchurLU(crlayout)) for _ in 1:pool],
        )
    elseif trlayout !== nothing
        return (
            BatchSolverLU(BatchTriSchurLU{N}(trlayout)),
            [BatchSlot(n, n, TriSchurLU(trlayout)) for _ in 1:pool],
        )
    else
        return (
            BatchSolverLU(BatchBandedLU{N}(bandlayout, n)),
            [BatchSlot(n, n, BandedLU(bandlayout, n)) for _ in 1:pool],
        )
    end
end

@noinline function _make_cold_tape_plans(
        layout, blayout, trlayout, bandlayout, n::Int,
        F_sys::ModelKit.InterpretedSystem
    )
    seq = F_sys.cache.f64.jac.sequence
    tape_len = length(F_sys.cache.f64.jac.tape) + 1
    s_in = layout === nothing ? nothing : SchurTapePlan(layout, seq)
    b_in = blayout === nothing ? nothing : BlockSchurTapePlan(blayout, n, seq, tape_len)
    t_in = trlayout === nothing ? nothing : TriSchurTapePlan(trlayout, seq, tape_len)
    bd_in = bandlayout === nothing ? nothing : BandedTapePlan(bandlayout, n, seq)
    return (s_in, b_in, t_in, bd_in)
end

@noinline function _evaluate_factor_cold!(W::BatchWorkspace{N}, jac, preloaded::Bool)::Bool where {N}
    lu8 = W.lu8
    plan = W.schur_input
    if plan !== nothing
        F = lu8.schur::BatchSchurLU{N}
        if preloaded
            ModelKit.execute_preloaded_p!(W.u8, nothing, jac, W.x8)
        else
            ModelKit.execute!(W.u8, jac, W.x8, W.p8)
        end
        if LA.factor_schur_tape!(F, SchurTape(jac.tape, plan))
            W.direct_jac = true
            return true
        end
        # Reconstruct the original matrix for the existing per-lane fallback.
        # The tape is intact even if a local pivot or the Schur core failed.
        fill!(W.U8, zero(eltype(W.x8)))
        ModelKit.extract_jacobian!(W.U8, jac.sequence, jac.tape)
        W.direct_jac = false
        batch_factorize!(F, W.U8)
        return true
    end
    if lu8.tag == BLU_QR
        F = lu8.qr::BatchQR{N}
        if preloaded
            ModelKit.execute_preloaded_p!(W.u8, F.M, jac, W.x8)
        else
            ModelKit.execute!(W.u8, F.M, jac, W.x8, W.p8)
        end
        LA.factorize_batch_qr_inplace!(F)
        W.direct_jac = true
        return true
    end
    bplan = W.block_schur_input
    if bplan !== nothing
        F = lu8.block_schur::BatchBlockSchurLU{N}
        if preloaded
            ModelKit.execute_preloaded_p!(W.u8, nothing, jac, W.x8)
        else
            ModelKit.execute!(W.u8, jac, W.x8, W.p8)
        end
        if LA.factor_block_schur_tape!(F, jac.tape, bplan)
            W.direct_jac = true
            return true
        end
        fill!(W.U8, zero(eltype(W.x8)))
        ModelKit.extract_jacobian!(W.U8, jac.sequence, jac.tape)
        W.direct_jac = false
        batch_factorize!(F, W.U8)
        return true
    end
    if lu8.tag == BLU_CONST_ROW
        F = lu8.const_row::BatchConstRowSchurLU{N}
        if preloaded
            ModelKit.execute_preloaded_p!(W.u8, nothing, jac, W.x8)
        else
            ModelKit.execute!(W.u8, jac, W.x8, W.p8)
        end
        LA.factor_const_row_tape!(F, jac.tape)
        W.direct_jac = true
        return true
    end
    tplan = W.tri_schur_input
    if tplan !== nothing
        F = lu8.tri_schur::BatchTriSchurLU{N}
        if preloaded
            ModelKit.execute_preloaded_p!(W.u8, nothing, jac, W.x8)
        else
            ModelKit.execute!(W.u8, jac, W.x8, W.p8)
        end
        if LA.factor_tri_schur_tape!(F, jac.tape, tplan)
            W.direct_jac = true
            return true
        end
        fill!(W.U8, zero(eltype(W.x8)))
        ModelKit.extract_jacobian!(W.U8, jac.sequence, jac.tape)
        W.direct_jac = false
        batch_factorize!(F, W.U8)
        return true
    end
    bandplan = W.banded_input
    if bandplan !== nothing
        F = lu8.banded::BatchBandedLU{N}
        if preloaded
            ModelKit.execute_preloaded_p!(W.u8, nothing, jac, W.x8)
        else
            ModelKit.execute!(W.u8, jac, W.x8, W.p8)
        end
        LA.factor_banded_tape!(F, jac.tape, bandplan)
        W.direct_jac = true
        return true
    end
    return false
end

@noinline function _make_slot_batch_lu(::Val{N}, H_op, m::Int, n::Int, pool::Int) where {N}
    lu8 = BatchSolverLU(Val(:slot), Val(N))
    slots = [BatchSlot(n, homotopy_lu(H_op, m, n)) for _ in 1:pool]
    return lu8, slots
end

function BatchWorkspace(H_op::_BatchWorkspaceHomotopy, ::Val{N}) where {N}
    N isa Int && N in (2, 4, 8) || throw(ArgumentError("SIMD width must be 2, 4 or 8"))
    # Groups of 2–3 and 4–7 paths fit in one pool. Larger groups use
    # the full pool and refill slots as paths finish.
    pool = N == BATCH_W ? BATCH_POOL : 2N - 1
    H_raw = unwrap_homotopy(H_op)
    F_int = batch_eval_target(H_op)
    (F_int === nothing && !_supports_custom_batch(H_raw)) &&
        throw(ArgumentError("homotopy $(typeof(H_raw)) does not support batch tracking"))
    F_sys = F_int isa ModelKit.InterpretedSystem ? F_int : nothing
    m, n = size(H_op)
    np = batch_param_dim(H_op)
    allow_schur = allow_batch_schur(H_op)
    layout = (m == n && allow_schur && F_sys !== nothing && size(F_sys) == (m, n)) ?
        schur_layout(F_sys) : nothing
    blayout = let b = (
                layout === nothing && m == n && allow_schur &&
                F_sys !== nothing && size(F_sys) == (m, n)
            ) ?
            block_schur_layout(F_sys) : nothing
        (b !== nothing && length(b.globals) <= BATCH_MAX_BLOCK_SCHUR_G) ? b : nothing
    end
    sc = batch_scaling(H_op)
    crlayout = let cr = (
                layout === nothing && blayout === nothing && sc === nothing && m == n &&
                allow_schur && F_sys !== nothing && size(F_sys) == (m, n)
            ) ?
            const_row_layout(F_sys) : nothing
        (cr !== nothing && cr.m <= BATCH_MAX_DENSE_N) ? cr : nothing
    end
    trlayout = let tr = (
                layout === nothing && blayout === nothing && crlayout === nothing && m == n &&
                allow_schur && F_sys !== nothing && size(F_sys) == (m, n)
            ) ?
            tri_schur_layout(F_sys) : nothing
        (tr !== nothing && tr.g <= BATCH_MAX_DENSE_N) ? tr : nothing
    end
    bandlayout = let bd = (
                layout === nothing && blayout === nothing && crlayout === nothing &&
                trlayout === nothing && m == n && allow_schur &&
                F_sys !== nothing && size(F_sys) == (m, n)
            ) ?
            banded_layout(F_sys) : nothing
        (bd !== nothing && (bd.kl + bd.ku) <= BATCH_MAX_DENSE_N) ? bd : nothing
    end
    if m > n || layout !== nothing || blayout !== nothing || crlayout !== nothing || trlayout !== nothing || bandlayout !== nothing
        lu8, slots = @cold _make_cold_batch_lu(
            Val(N), layout, blayout, crlayout, trlayout, bandlayout, m, n, pool
        )::Tuple{BatchSolverLU{N}, Vector{BatchSlot}}
        immediate_thresh = m > n ? N : min(5, N)
        qr_det_lu = m > n ? BatchSplitLU{N}(n) : nothing
    elseif _is_param_homotopy(H_op) && BATCH_MAX_DENSE_N < n ≤ BATCH_MAX_SLOT_N &&
            !WASM_BUILD && F_sys !== nothing
        lu8, slots = @cold _make_slot_batch_lu(Val(N), H_op, m, n, pool)::Tuple{BatchSolverLU{N}, Vector{BatchSlot}}
        immediate_thresh = N
        qr_det_lu = nothing
    else
        lu8 = BatchSolverLU(BatchSplitLU{N}(n))
        slots = [BatchSlot(n, n, SplitLU(n)) for _ in 1:pool]
        immediate_thresh = n >= 12 ? min(5, N) : N
        qr_det_lu = nothing
    end
    z = zero(ComplexVec{N})
    scale_c = sc === nothing ? nothing : Vector{Float64}(sc[1])
    scale_d = sc === nothing ? nothing : Vector{Float64}(sc[2])
    has_direct_param_tape = !WASM_BUILD && _is_param_homotopy(H_op) && F_sys !== nothing && sc === nothing
    schur_input, block_schur_input, tri_schur_input, banded_input = if has_direct_param_tape &&
            (layout !== nothing || blayout !== nothing || trlayout !== nothing || bandlayout !== nothing) &&
            F_sys.cache.f64.jac !== nothing
        @cold _make_cold_tape_plans(layout, blayout, trlayout, bandlayout, n, F_sys)
    else
        (nothing, nothing, nothing, nothing)
    end
    jac_row_ptr = Int32[]
    jac_col_idx = Int32[]
    jac_slot_idx = Int32[]
    jac_tape = nothing
    jac_p_offset = 0
    if F_sys !== nothing && F_sys.cache.f64.jac !== nothing
        u_rc = F_sys.cache.f64.jac.sequence.U_rc_assignments
        cnts = zeros(Int32, m)
        @inbounds for (r32, _, _) in u_rc
            cnts[Int(r32)] += Int32(1)
        end
        jac_row_ptr = Vector{Int32}(undef, m + 1)
        jac_row_ptr[1] = Int32(1)
        @inbounds for i in 1:m
            jac_row_ptr[i + 1] = jac_row_ptr[i] + cnts[i]
        end
        nnz = length(u_rc)
        jac_col_idx = Vector{Int32}(undef, nnz)
        jac_slot_idx = Vector{Int32}(undef, nnz)
        fill_pos = copy(jac_row_ptr)
        @inbounds for (r32, c32, k32) in u_rc
            r = Int(r32)
            p = Int(fill_pos[r])
            jac_col_idx[p] = c32
            jac_slot_idx[p] = k32
            fill_pos[r] = Int32(p + 1)
        end
        jac8 = ModelKit.tapes(F_sys.cache, Vector{ComplexVec{N}}).jac
        jac_tape = jac8.tape
        jac_p_offset = first(jac8.sequence.parameters_range) - 1
    end
    batch_work = _supports_custom_batch(H_raw) ? (@cold make_batch_work(ComplexVec{N}, H_raw)) : nothing
    @static if WASM_BUILD
        bw_ref, bw_ptr = nothing, C_NULL
    else
        bw_ref, bw_ptr = batch_work === nothing ? (nothing, C_NULL) : _box_handle(batch_work)
    end
    vtable = _make_batch_vtable(H_raw, batch_work, Val(N))
    W = BatchWorkspace{N}(
        H_op, m, n, np, F_int, F_sys, has_direct_param_tape, vtable,
        lu8, schur_input, block_schur_input, tri_schur_input, banded_input, false, false,
        immediate_thresh, 0,
        fill(z, n), fill(z, np), Ref(z), Ref(z), Ref(z), batch_work, bw_ref, bw_ptr,
        fill(z, m), fill(z, m, n), fill(z, n),
        fill(z, n), fill(z, m),
        TaylorVector{1}(ComplexVec{N}, n),
        TaylorVector{2}(ComplexVec{N}, n),
        TaylorVector{3}(ComplexVec{N}, n),
        TaylorVector{2}(ComplexVec{N}, np),
        TaylorVector{4}(ComplexVec{N}, np),
        scale_c, scale_d,
        ComplexF64[], ComplexF64[], ComplexF64[], ComplexF64[],
        slots,
        collect(pool:-1:1),
        sizehint!(Int[], pool),
        sizehint!(Int[], pool),
        sizehint!(Int[], pool),
        sizehint!(Int[], pool),
        zeros(Int, N),
        sizehint!(Int[], N),
        zeros(Float64, N),
        fill(false, N),
        zeros(Float64, N),
        jac_row_ptr, jac_col_idx, jac_slot_idx,
        jac_tape, jac_p_offset,
        zeros(ComplexF64, n), zeros(ComplexF64, np),
        0, nothing, nothing, qr_det_lu,
    )
    init_batch_homotopy!(W, H_op)
    return W
end

struct BatchCfg{Tag}
    opts::TrackerOptions{Tag}
    forcing::Bool
    regular::RegularPathOptions
    s::Vector{Float64}
    ca::Float64
    cb::Float64
    is_chord::Bool
    limit::Int
    pause::Bool
    max_level::Int
    blowup_σ::Union{Nothing, Vector{Float64}}
    blowup_thresh::Float64
    dd_limit::Int
end

@inline function _batch_hit_diverging_blowup(
        slot::BatchSlot, x::Vector{ComplexF64},
        r::Float64, σ::Vector{Float64}, thresh::Float64
    )
    @inbounds for j in eachindex(x)
        _is_diverging_coord(x[j], slot.tx[2, j], r, σ[j], thresh) && return true
    end
    return false
end

@inline _batch_update_weights!(slot::BatchSlot, opts::TrackerOptions, s::Vector{Float64}) =
    _update_weights!(slot.M, slot.w, slot.st.x, s, opts, slot.inv_w)

@inline _batch_predict!(slot::BatchSlot, opts::TrackerOptions, h::Float64) =
    _predict_vec!(slot.x̂, nothing, slot.tx, 3, _pade_predictor(opts), h)

# The unscaled parameter system owns the tape and its Jacobian output map.
# Polishing can read the unfactored Jacobian straight from the interpreter tape
# when callers pass `need_U8 = false`; the 2-arg entrypoint keeps `W.U8` populated
# whenever `opts.polish_cond < Inf`.
@inline _evaluate_factor!(W::BatchWorkspace, opts::TrackerOptions) =
    _evaluate_factor!(W, opts, opts.polish_cond < Inf)

@noinline function _evaluate_factor!(W::BatchWorkspace, opts::TrackerOptions, need_U8::Bool)
    lu8 = W.lu8
    if !WASM_BUILD && !need_U8 && W.has_direct_param_tape
        jac = ModelKit.tapes((W.F_sys::ModelKit.InterpretedSystem).cache, typeof(W.x8)).jac
        preloaded = W.p_in_jac
        if lu8.tag == BLU_SPLIT
            # Write directly into the LU workspace. The interpreter clears
            # old multipliers first if the Jacobian has structural zeros.
            F = lu8.split::BatchSplitLU{_width(W)}
            if preloaded
                ModelKit.execute_preloaded_p!(W.u8, F.M, jac, W.x8)
            else
                ModelKit.execute!(W.u8, F.M, jac, W.x8, W.p8)
            end
            LA.factor_batch_split!(F)
            W.direct_jac = true
            return nothing
        elseif lu8.tag != BLU_SLOT
            _evaluate_factor_cold!(W, jac, preloaded) && return nothing
        end
    end
    W.direct_jac = false
    batch_eval_and_jac!(W, W.homotopy)
    _scale_u_and_U!(W)
    batch_factorize!(lu8, W.U8)
    return nothing
end

function _pack_batch_x!(W::_BatchBuffers, m::Int, use_xhat::Bool)
    raw_x = reinterpret(reshape, Float64, W.x8)
    slots = W.slots
    batch_ids = W.batch_ids
    n = W.n
    d = W.scale_d
    if d === nothing
        @inbounds for w in 1:_width(W)
            slot = slots[batch_ids[w ≤ m ? w : 1]]
            src = use_xhat ? slot.x̂ : slot.st.x
            wi = _width(W) + w
            for i in 1:n
                zi = src[i]
                raw_x[w, i] = real(zi)
                raw_x[wi, i] = imag(zi)
            end
        end
    else
        @inbounds for w in 1:_width(W)
            slot = slots[batch_ids[w ≤ m ? w : 1]]
            src = use_xhat ? slot.x̂ : slot.st.x
            wi = _width(W) + w
            for i in 1:n
                di = d[i]
                zi = src[i]
                raw_x[w, i] = di * real(zi)
                raw_x[wi, i] = di * imag(zi)
            end
        end
    end
    return W.x8
end

@inline function _scale_u_and_U!(W::BatchWorkspace)
    c = W.scale_c
    c === nothing && return nothing
    d = W.scale_d::Vector{Float64}
    u8, U8 = W.u8, W.U8
    m, n = W.m, W.n
    @inbounds for j in 1:n
        dj = d[j]
        for i in 1:m
            U8[i, j] = (c[i] * dj) * U8[i, j]
        end
    end
    @inbounds for i in 1:m
        u8[i] = c[i] * u8[i]
    end
    return nothing
end

@inline function _scale_u!(W::_BatchBuffers)
    c = W.scale_c
    c === nothing && return nothing
    u8 = W.u8
    @inbounds for i in 1:W.m
        u8[i] = c[i] * u8[i]
    end
    return nothing
end

function _batch_needs_polish_tape(
        W::BatchWorkspace, w::Int, wt::Vector{Float64},
        nrm::Float64, threshold::Float64
    )
    jac = ModelKit.tapes((W.F_sys::ModelKit.InterpretedSystem).cache, typeof(W.x8)).jac
    raw_t = reinterpret(reshape, Float64, jac.tape)
    raw_u = reinterpret(reshape, Float64, W.u8)
    row_ptr, col_idx, slot_idx = W.jac_row_ptr, W.jac_col_idx, W.jac_slot_idx
    wi = _width(W) + w
    nrm2 = nrm * nrm
    thr2 = threshold * threshold
    use_sq = isfinite(nrm2) && isfinite(thr2) && nrm2 > 0x1p-900 && nrm2 < 0x1p900 && thr2 < 0x1p900
    den2 = 0.0
    @inbounds for i in 1:W.m
        p1 = Int(row_ptr[i])
        p2 = Int(row_ptr[i + 1]) - 1
        p1 > p2 && continue
        s = 0.0
        for p in p1:p2
            k = Int(slot_idx[p])
            ur = raw_t[w, k]
            ui = raw_t[wi, k]
            wc = wt[Int(col_idx[p])]
            s = muladd(muladd(ur, ur, ui * ui), wc * wc, s)
        end
        if s > 0.0
            vr = raw_u[w, i]
            vi = raw_u[wi, i]
            r2 = muladd(vr, vr, vi * vi) / s
            if r2 > den2
                den2 = r2
                if use_sq ? (nrm2 <= thr2 * den2) : (nrm / sqrt(den2) <= threshold)
                    return false
                end
            end
        end
    end
    return (den2 > 0.0 ? nrm / sqrt(den2) : 0.0) > threshold
end

function _batch_needs_polish(
        U8::Matrix{ComplexVec{N}}, u8::Vector{ComplexVec{N}},
        w::Int, wt::Vector{Float64}, nrm::Float64, threshold::Float64
    ) where {N}
    raw_U = reinterpret(reshape, Float64, U8)
    raw_u = reinterpret(reshape, Float64, u8)
    m, n = size(U8)
    wi = N + w
    den2 = 0.0
    @inbounds for i in 1:m
        s = 0.0
        for j in 1:n
            ur = raw_U[w, i, j]
            ui = raw_U[wi, i, j]
            wj = wt[j]
            s = muladd(muladd(ur, ur, ui * ui), wj * wj, s)
        end
        if s > 0.0
            vr = raw_u[w, i]
            vi = raw_u[wi, i]
            r2 = muladd(vr, vr, vi * vi) / s
            if r2 > den2
                den2 = r2
                # The denominator can only increase as we inspect more rows.
                nrm / sqrt(den2) <= threshold && return false
            end
        end
    end
    return (den2 > 0.0 ? nrm / sqrt(den2) : 0.0) > threshold
end

# Abstract sink interface implemented by callers (`solve.jl`) to receive completed or
# paused paths from `batch_track_chunk!` without creating a dependency on `solve` or `endgame`.
abstract type AbstractBatchSink end
function _emit_done! end
