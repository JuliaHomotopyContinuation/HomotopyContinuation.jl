# Parameter storage, evaluation and Taylor coefficients for packed paths.
# The workspace owns the buffers. The homotopy determines their contents.

const _SLOPE_GEN_COUNTER = Threads.Atomic{Int}(0)

# A homotopy worker can alternate between widths. Allocate each buffer
# only when that width is first used, and keep it private to the worker.
mutable struct _HomotopyBatch{B}
    two::Union{Nothing,B}
    four::Union{Nothing,B}
    eight::Union{Nothing,B}
end
@inline _batch_field(::Type{ComplexVec{2}}) = :two
@inline _batch_field(::Type{ComplexVec{4}}) = :four
@inline _batch_field(::Type{ComplexVec{8}}) = :eight

function _init_batch_work!(build, W, H, ::Type{B}) where {B}
    H.batch === nothing && (H.batch = _HomotopyBatch{B}(nothing, nothing, nothing))
    T = eltype(W.x8)
    key = _batch_field(T)
    getfield(H.batch, key) === nothing && setfield!(H.batch, key, build(T))
    nothing
end
@inline _batch_work(W, H) = _batch_work(H.batch, eltype(W.x8))
@inline _batch_work(cache::_HomotopyBatch{B}, ::Type{T}) where {B,T} =
    getfield(cache, _batch_field(T))::B{T}

function can_batch_track(H::ParameterHomotopy, options::TrackerOptions)
    H.path in (:linear, :arc, :geometric) || return false
    F_int = batch_eval_system(H.F)
    F_int === nothing && return false
    options.residual === :double_double && return false
    options.predictor_order == 3 || return false
    m, n = size(F_int)
    n ≥ 1 && m ≥ n || return false
    if m > n
        return n ≤ BATCH_MAX_DENSE_N && m ≤ BATCH_MAX_OVERDET_M
    end
    if n ≤ BATCH_MAX_DENSE_N
        return true
    end
    F_int isa ModelKit.InterpretedSystem || return false
    schur_layout(F_int) !== nothing && return true
    bsl = block_schur_layout(F_int)
    bsl !== nothing && length(bsl.globals) ≤ BATCH_MAX_BLOCK_SCHUR_G && return true
    crl = const_row_layout(F_int)
    crl !== nothing && crl.m ≤ BATCH_MAX_DENSE_N && return true
    trl = tri_schur_layout(F_int)
    trl !== nothing && trl.g ≤ BATCH_MAX_DENSE_N && return true
    bl = banded_layout(F_int)
    bl !== nothing && (bl.kl + bl.ku) ≤ BATCH_MAX_DENSE_N && return true
    !WASM_BUILD && n ≤ BATCH_MAX_SLOT_N && H.F isa ModelKit.InterpretedSystem
end

function init_batch_homotopy!(W::BatchWorkspace, H::ParameterHomotopy)
    np = length(H.p)
    resize!(W.pH, np); copyto!(W.pH, H.p)
    resize!(W.qH, np); copyto!(W.qH, H.q)
    resize!(W.pq, np)
    resize!(W.p_slope_sc, np)
    @inbounds for j = 1:np
        W.pq[j] = H.p[j] - H.q[j]
    end
    W.slope_gen = 0
    nothing
end

function batch_taylor!(A::_ArcBatch, H::ParameterHomotopy, order::Val, tx;
        incremental::Bool = false)
    ModelKit._arc_predict!(A.u8, A.tapes, order, tx, A.tp_arc)
    nothing
end

@inline function pack_batch_homotopy!(A::_ArcBatch, H::ParameterHomotopy,
        ca::Float64, cb::Float64, is_chord::Bool, for_taylor::Bool)
    _pack_arc_params!(A, ca, cb, H.bend[], H.arc_weights::Vector{Float64}, for_taylor)
    nothing
end

# Fill chord parameters at the remaining chord fractions, matching `set_line!`
# directly into `dest[offset + j]`.
function _pack_batch_params_into!(dest::Vector{ComplexVec{N}}, offset::Int,
        W::BatchWorkspace, ca::Float64, cb::Float64, is_chord::Bool) where {N}
    N == _width(W) || throw(DimensionMismatch("invalid parameter batch width"))
    lanes = Val(N)
    c = ntuple(w -> @inbounds(_segment_time(ca, cb, W.r_buf[w])), lanes)
    fp = ntuple(w -> (c[w] - 1)^2 < c[w]^2, lanes)
    s = ntuple(w -> fp[w] ? c[w] - 1 : c[w], lanes)
    @inbounds for j in eachindex(W.pq)
        pr, pi = reim(W.pH[j])
        qr, qi = reim(W.qH[j])
        dr, di = reim(W.pq[j])
        vr = ntuple(w -> ifelse(fp[w], pr, qr) + s[w] * dr, lanes)
        vi = ntuple(w -> ifelse(fp[w], pi, qi) + s[w] * di, lanes)
        dest[offset + j] = ComplexVec{N}(vr, vi)
    end
    dest
end

@inline function _pack_batch_params!(W::BatchWorkspace,
        ca::Float64, cb::Float64, is_chord::Bool)
    W.p_in_jac = false
    _pack_batch_params_into!(W.p8, 0, W, ca, cb, is_chord)
end

function _set_chord_slopes!(W::BatchWorkspace,
        ca::Float64, cb::Float64, is_chord::Bool)
    p_sc = W.p_slope_sc
    d = ca - cb
    pH, qH = W.pH, W.qH
    @inbounds for j = 1:W.np
        sl = is_chord ? (-d * W.pq[j]) : (qH[j] - pH[j])
        p_sc[j] = sl
        W.tp_lin.data[2, j] = eltype(W.p8)(sl)
    end
    W.slope_gen = Threads.atomic_add!(_SLOPE_GEN_COUNTER, 1) + 1
    nothing
end

@inline set_batch_chord!(W::BatchWorkspace, ::ParameterHomotopy,
        ca::Float64, cb::Float64, is_chord::Bool) =
    _set_chord_slopes!(W, ca, cb, is_chord)

# Curved edges carry per-coordinate quadratic arc weights `_arc_weight(j)`.
# Compute the arc scalars once per path. The width is known at compile time.
function _pack_arc_params!(W, ca, cb, α, weights::Vector{Float64}, for_taylor::Bool = false)
    d = ca - cb
    d2 = d * d
    r = W.r_buf
    lanes = Val(_width(W))
    c = ntuple(w -> @inbounds(_segment_time(ca, cb, r[w])), lanes)
    fp = ntuple(w -> c[w] > 0.5, lanes)
    s = ntuple(w -> ifelse(fp[w], c[w] - 1, c[w]), lanes)
    v = ntuple(w -> 1 - c[w], lanes)
    z = ntuple(w -> 2c[w] - 1, lanes)
    tp = W.tp_arc.data
    @inbounds for j in eachindex(W.pq)
        αj = α * weights[j]
        pr, pi = reim(W.pH[j])
        qr, qi = reim(W.qH[j])
        dr, di = reim(W.pq[j])
        y = ntuple(w -> αj * (c[w] * v[w]), lanes)
        vr = ntuple(w -> ifelse(fp[w], pr, qr) + (s[w] * dr + y[w] * di), lanes)
        vi = ntuple(w -> ifelse(fp[w], pi, qi) + (s[w] * di - y[w] * dr), lanes)
        W.p8[j] = ComplexVec(vr, vi)
        if for_taylor
            sli = ntuple(w -> -d * (αj * z[w]), lanes)
            sr = ntuple(w -> -d * dr - sli[w] * di, lanes)
            si = ntuple(w -> -d * di + sli[w] * dr, lanes)
            qval = αj * d2
            tp[1, j] = W.p8[j]
            tp[2, j] = ComplexVec(sr, si)
            tp[3, j] = ComplexVec{_width(W)}(ComplexF64(-qval * di, qval * dr))
            tp[4, j] = zero(eltype(tp))
        end
    end
    W.p8
end

function _pack_geo_taylor_from_p8!(W::BatchWorkspace, H::ParameterHomotopy, ca, cb)
    d = complex(ca - cb)
    tp = W.tp_arc.data
    @inbounds for j in eachindex(W.pq)
        a = tp[1, j] = W.p8[j]
        if H.geo[j]
            b = -d * H.L[j]
            jets = ntuple(w -> _geometric_derivatives(ModelKit.lane(a, w), b), Val(_width(W)))
            for k in 1:3
                tp[k+1, j] = ModelKit._pack_cvec(ntuple(w -> jets[w][k], Val(_width(W))))
            end
        else
            tp[2, j] = eltype(W.p8)(-d * W.pq[j])
            tp[3, j] = tp[4, j] = zero(eltype(W.p8))
        end
    end
    nothing
end

function _pack_geo_params!(W::BatchWorkspace, H::ParameterHomotopy,
        ca::Float64, cb::Float64, is_chord::Bool, for_taylor::Bool)
    lanes = Val(_width(W))
    c = ntuple(w -> @inbounds(complex(_segment_time(ca, cb, W.r_buf[w]))), lanes)
    same = all(==(c[1]), c)
    @inbounds for j in eachindex(W.pq)
        p, q, L, geo = W.pH[j], W.qH[j], H.L[j], H.geo[j]
        W.p8[j] = same ? eltype(W.p8)(first(_parameter_displacement(p, q, L, geo, c[1]))) :
            ModelKit._pack_cvec(ntuple(w -> first(_parameter_displacement(p, q, L, geo, c[w])), lanes))
    end
    for_taylor && _pack_geo_taylor_from_p8!(W, H, ca, cb)
    W.p8
end

@inline function pack_batch_homotopy!(W::BatchWorkspace, H::ParameterHomotopy,
        ca::Float64, cb::Float64, is_chord::Bool, for_taylor::Bool)
    W.p_in_jac = false
    if _curved(H)
        _pack_arc_params!(W, ca, cb, H.bend[], H.arc_weights::Vector{Float64}, for_taylor)
        return nothing
    elseif H.path === :geometric
        _pack_geo_params!(W, H, ca, cb, is_chord, for_taylor)
        return nothing
    end
    _pack_batch_params!(W, ca, cb, is_chord)
    F_sys = W.F_sys
    if for_taylor && !(F_sys !== nothing &&
            (F_sys.cache.f64.eval.sequence.is_poly_ops || F_sys.cache.f64.eval.sequence.is_rat_ops))
        @inbounds for j = 1:W.np
            W.tp_lin.data[1, j] = W.p8[j]
        end
    end
    nothing
end

@inline function batch_eval_and_jac!(W::BatchWorkspace, H::ParameterHomotopy)
    F_sys = W.F_sys
    if F_sys !== nothing && W.scale_c === nothing
        jac = ModelKit.tapes(F_sys.cache, typeof(W.p8)).jac
        ModelKit.execute!(W.u8, W.U8, jac, W.x8, W.p8; structural_zeros_clean = true)
    elseif F_sys !== nothing
        ModelKit.evaluate_and_jacobian!(W.u8, W.U8, F_sys, W.x8, W.p8)
    else
        ModelKit.evaluate_and_jacobian!(W.u8, W.U8, batch_eval_system(H.F), W.x8, W.p8)
    end
    nothing
end

# Separate curved-arc SIMD Taylor evaluation behind a runtime barrier so straight-line
# parameter batch tracking does not eagerly compile generic `execute_taylor_tape!` for
# each SIMD width during precompilation (compiled lazily on first curved-arc track).
@noinline function _batch_taylor_arc!(W::BatchWorkspace, K::Int, incremental::Bool)
    F_sys = W.F_sys
    if F_sys !== nothing && F_sys.cache.f64.eval.sequence.is_poly_ops
        t = ModelKit.tapes(F_sys.cache, typeof(W.p8))
        if K == 1
            ModelKit._arc_predict!(W.u8, t, Val(1), W.tx1, W.tp_arc)
        elseif K == 2
            ModelKit._arc_predict!(W.u8, t, Val(2), W.tx2, W.tp_arc)
        else
            ModelKit._arc_predict!(W.u8, t, Val(3), W.tx3, W.tp_arc)
        end
    elseif F_sys !== nothing
        if K == 1
            ModelKit.taylor!(W.u8, Val(1), F_sys, W.tx1, W.tp_arc; incremental)
        elseif K == 2
            ModelKit.taylor!(W.u8, Val(2), F_sys, W.tx2, W.tp_arc; incremental)
        else
            ModelKit.taylor!(W.u8, Val(3), F_sys, W.tx3, W.tp_arc; incremental)
        end
    elseif !WASM_BUILD && W.F_int isa OpaqueSystem
        F_op = W.F_int::OpaqueSystem
        if K == 1
            ModelKit.taylor!(W.u8, Val(1), F_op, W.tx1, W.tp_arc; incremental)
        elseif K == 2
            ModelKit.taylor!(W.u8, Val(2), F_op, W.tx2, W.tp_arc; incremental)
        else
            ModelKit.taylor!(W.u8, Val(3), F_op, W.tx3, W.tp_arc; incremental)
        end
    else
        F_ev = W.F_int
        if K == 1
            ModelKit.taylor!(W.u8, Val(1), F_ev, W.tx1, W.tp_arc; incremental)
        elseif K == 2
            ModelKit.taylor!(W.u8, Val(2), F_ev, W.tx2, W.tp_arc; incremental)
        else
            ModelKit.taylor!(W.u8, Val(3), F_ev, W.tx3, W.tp_arc; incremental)
        end
    end
    nothing
end

@inline function batch_taylor!(W::BatchWorkspace, H::ParameterHomotopy, ::Val{K}, tx;
        incremental::Bool = false) where {K}
    F_sys = W.F_sys
    if _curved(H) || H.path === :geometric
        Base.inferencebarrier(_batch_taylor_arc!)(W, K, incremental)
    elseif F_sys !== nothing
        tape = ModelKit._predictor_tape(F_sys.cache, eltype(W.p8))
        if W.slope_gen > 0 && (tape.sequence.is_poly_ops || tape.sequence.is_rat_ops)
            if W.p_in_jac
                jac = ModelKit.tapes(F_sys.cache, typeof(W.p8)).jac
                p0_off = first(jac.sequence.parameters_range) - 1
                ModelKit.execute_linear_predictor_fast!(W.u8, Val(K), tape, tx, jac.tape,
                    W.p_slope_sc, (objectid(W), W.slope_gen), incremental, p0_off)
            else
                ModelKit.execute_linear_predictor_fast!(W.u8, Val(K), tape, tx, W.p8,
                    W.p_slope_sc, (objectid(W), W.slope_gen), incremental, 0)
            end
        else
            ModelKit.taylor!(W.u8, Val(K), F_sys, tx, W.tp_lin; incremental)
        end
    else
        ModelKit.taylor!(W.u8, Val(K), batch_eval_system(H.F), tx, W.tp_lin; incremental)
    end
    nothing
end

# The Jacobian tape can own the only copy of the current parameters.
# Repeated chord corrections may reuse the previous transfer to the value tape.
@inline function _batch_values!(A::_ArcBatch, u, x, first_call)
    ModelKit.execute!(u, A.tapes.eval, x, A.p8)
    nothing
end

@inline function _batch_values!(W::BatchWorkspace, u, x, first_call)
    F_sys = W.F_sys
    if !(_is_param_homotopy(W.homotopy) && F_sys !== nothing)
        @static if !WASM_BUILD
            ptr = W.vtable.eval_values
            if ptr != C_NULL
                H = W.homotopy
                GC.@preserve W H u x ccall(ptr, Cvoid,
                    (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Bool),
                    pointer_from_objref(W), H.inner_ptr,
                    pointer_from_objref(u), pointer_from_objref(x), first_call)
                return nothing
            end
        end
        ModelKit.evaluate!(u, W.F_int, x, W.p8)
        return nothing
    end
    t8 = ModelKit.tapes(F_sys.cache, typeof(W.p8))
    ev = t8.eval
    if W.p_in_jac
        jac = t8.jac
        pr_j = jac.sequence.parameters_range
        if !WASM_BUILD && ev.fused !== nothing && !ev.sequence.has_param_stage && !ev.sequence.has_t_stage
            if first_call
                pr_e = ev.sequence.parameters_range
                copyto!(ev.tape, first(pr_e), jac.tape, first(pr_j), length(pr_e))
            end
            ModelKit.execute_preloaded_p!(u, nothing, ev, x)
            return nothing
        end
        copyto!(W.p8, 1, jac.tape, first(pr_j), length(pr_j))
        W.p_in_jac = false
    end
    ModelKit.execute!(u, ev, x, W.p8)
    nothing
end

@inline function batch_eval_chord!(W::_BatchBuffers, first_call::Bool = true)
    _batch_values!(W, W.u8, W.x8, first_call)
    W isa BatchWorkspace && _scale_u!(W)
    nothing
end

@inline batch_eval_probe!(W::_BatchBuffers, u, x) = _batch_values!(W, u, x, true)

@inline _incremental_batch_rows(W::BatchWorkspace) =
    _is_param_homotopy(W.homotopy) && W.F_sys !== nothing
@inline _incremental_batch_rows(::_ArcBatch) = true

@inline function _prepare_batch_taylor!(W, ca, cb, is_chord, is_init, first_slot)
    H, r_buf = W.homotopy, W.r_buf
    slots, batch_ids, lanes = W.slots, W.batch_ids, W.conv_lanes
    # The linear parameter interpreter reads only row k on incremental pass k.
    # Curved parameter homotopies fill all four rows of W.tp_arc.
    incremental_rows = _incremental_batch_rows(W)
    if incremental_rows && !_is_curved_param(H)
        # `_fire_newton!` / `_fire_init!` already packed valid parameters for every
        # lane in `W.p8` (or `jac.tape` when `W.p_in_jac`). Only non-polynomial tapes
        # read `W.tp_lin.data[1, :]`.
        F_sys = W isa BatchWorkspace ? (W.F_sys::ModelKit.InterpretedSystem) : W.F_int
        if !(F_sys.cache.f64.eval.sequence.is_poly_ops || F_sys.cache.f64.eval.sequence.is_rat_ops)
            @inbounds for j in eachindex(W.p8)
                W.tp_lin.data[1, j] = W.p8[j]
            end
        end
    elseif incremental_rows && W isa BatchWorkspace && _is_geo_param(H)
        # Reuse the exponential values from the Jacobian evaluation.
        _pack_geo_taylor_from_p8!(W, H, ca, cb)
    else
        fill!(r_buf, is_init ? 1.0 : first_slot.r′)
        @inbounds for w in lanes
            r_buf[w] = is_init ? 1.0 : slots[batch_ids[w]].r′
        end
        pack_batch_homotopy!(W, H, ca, cb, is_chord, true)
    end
    incremental_rows
end

# Large linear parameter vectors can go straight into a fused Jacobian tape.
@inline function _prepare_batch_jacobian!(A, cfg)
    lu8 = A.lu8
    direct_p = !WASM_BUILD && A isa BatchWorkspace && A.np >= 32 &&
        A.has_direct_param_tape && !_is_curved_param(A.homotopy) &&
        let F_sys = A.F_sys::ModelKit.InterpretedSystem
            F_sys.cache.f64.eval.sequence.is_poly_ops || F_sys.cache.f64.eval.sequence.is_rat_ops
        end &&
        (lu8.tag == BLU_SPLIT || lu8.tag == BLU_QR || lu8.tag == BLU_CONST_ROW ||
         A.tri_schur_input !== nothing || A.block_schur_input !== nothing ||
         A.schur_input !== nothing || A.banded_input !== nothing)
    if direct_p
        jac = ModelKit.tapes((A.F_sys::ModelKit.InterpretedSystem).cache, typeof(A.p8)).jac
        if jac.fused !== nothing && !jac.sequence.has_param_stage && !jac.sequence.has_t_stage
            _pack_batch_params_into!(jac.tape, first(jac.sequence.parameters_range) - 1,
                A, cfg.ca, cfg.cb, cfg.is_chord)
            A.p_in_jac = true
            return nothing
        end
    end
    pack_batch_homotopy!(A, A.homotopy, cfg.ca, cfg.cb, cfg.is_chord, false)
end
