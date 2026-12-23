# 8-wide decoupled active-lane-refill SIMD batch tracker (`src/batch_tracker.jl`).
#
# The four queues keep polynomial, Jacobian and Taylor evaluation eight lanes
# wide. Larger square systems use scalar LU factors that stay with each slot.
#
# Architecture notes (keeping compile times < 1s globally):
# - Flat top-level functions (zero nested closures, zero closure-type specialization).
# - Cold handoff/retirement helpers are `@noinline` so hot loops stay tiny in LLVM.
# - Fixed start-index chunks (`BATCH_CHUNK`) ensure 100% bitwise determinism across
#   `workers = 1, 2, 4, ...`.

using ModelKit: ComplexVec, ComplexVec8, TaylorVector

const BATCH_W = 8
const BATCH_POOL = 32
const BATCH_CHUNK = 48
const BATCH_MIN_PATHS = 8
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

mutable struct BatchWorkspace{H <: AbstractSolverHomotopy, E8}
    homotopy::H
    m::Int
    n::Int
    np::Int
    F_int::E8
    lu8::BatchSolverLU
    schur_input::Union{Nothing, SchurTapePlan}
    block_schur_input::Union{Nothing, BlockSchurTapePlan}
    tri_schur_input::Union{Nothing, TriSchurTapePlan}
    banded_input::Union{Nothing, BandedTapePlan}
    direct_jac::Bool
    p_in_jac::Bool
    immediate_thresh::Int
    slope_gen::Int
    # Preallocated 8-wide SIMD evaluation buffers
    x8::Vector{ComplexVec8}
    p8::Vector{ComplexVec8}
    t8::Base.RefValue{ComplexVec8}
    dt8::Base.RefValue{ComplexVec8}
    u8::Vector{ComplexVec8}
    U8::Matrix{ComplexVec8}
    Δx8::Vector{ComplexVec8}
    dy1::Vector{ComplexVec8}
    dy2::Vector{ComplexVec8}
    tx1::TaylorVector{1, ComplexVec8}
    tx2::TaylorVector{2, ComplexVec8}
    tx3::TaylorVector{3, ComplexVec8}
    tp_lin::TaylorVector{2, ComplexVec8}
    tp_arc::TaylorVector{4, ComplexVec8}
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
    jac_tape::Union{Nothing, Vector{ComplexVec8}}
    jac_p_offset::Int
    probe_x::Vector{ComplexF64}
    probe_p::Vector{ComplexF64}
    active::Int
    pair::Union{Nothing, _ArcBatch{2}}
    quad::Union{Nothing, _ArcBatch{4}}
    qr_det_lu::Union{Nothing, BatchSplitLU{8}}
end

const _BatchBuffers = Union{BatchWorkspace, _ArcBatch}
@inline _width(::BatchWorkspace) = BATCH_W
@inline _width(::_ArcBatch{N}) where {N} = N

function _ArcBatch(W::BatchWorkspace, ::Val{N}) where {N}
    T = ComplexVec{N}
    n, np = W.n, W.np
    return _ArcBatch{N}(
        W.homotopy.param, n, n, W.F_int, BatchSplitLU{N}(n),
        zeros(T, n), zeros(T, np), zeros(T, n), zeros(T, n), zeros(T, n), zeros(T, n),
        TaylorVector{1}(T, n), TaylorVector{2}(T, n), TaylorVector{3}(T, n),
        TaylorVector{4}(T, np), nothing, nothing, W.pH, W.qH, W.pq,
        W.slots, W.batch_ids, W.conv_lanes, W.r_buf, W.fp_buf, W.s_buf,
        ModelKit.tapes(W.F_int.cache, Vector{T})
    )
end

@inline function _batch_buffers(W::BatchWorkspace, m, opts)
    if !WASM_BUILD && 1 <= m <= 4 && W.lu8.tag == BLU_SPLIT && opts.polish_cond == Inf &&
            _is_solver_homotopy(W.homotopy) && _keep_batch_tail(W.homotopy) &&
            W.scale_c === nothing && W.F_int isa ModelKit.InterpretedSystem &&
            W.F_int.cache.f64.jac.sequence.is_poly_ops && W.F_int.cache.f64.eval.sequence.is_poly_ops
        if m <= 2
            A = W.pair
            return A === nothing ? (W.pair = _ArcBatch(W, Val(2))) : A
        end
        A = W.quad
        return A === nothing ? (W.quad = _ArcBatch(W, Val(4))) : A
    end
    return W
end

function _evaluate_factor!(A::_ArcBatch, opts::TrackerOptions)
    ModelKit.execute!(A.u8, A.lu8.M, A.tapes.jac, A.x8, A.p8)
    _factor_batch_split!(A.lu8)
    return nothing
end
@inline _evaluate_factor!(A::_ArcBatch, opts::TrackerOptions, ::Bool) = _evaluate_factor!(A, opts)

@inline extract_lane!(slot::SolverLU, lu::BatchSplitLU, w::Int) =
    extract_lane!(slot.split::SplitLU, lu, w)

init_batch_homotopy!(::BatchWorkspace, ::AbstractSolverHomotopy) = nothing

function BatchWorkspace(H::AbstractSolverHomotopy)
    H = solver_homotopy(H)
    F_int = batch_eval_target(H)
    F_int === nothing &&
        throw(ArgumentError("homotopy $(typeof(H)) does not support batch tracking"))
    m, n = size(H)
    np = batch_param_dim(H)
    layout = (
            m == n && allow_batch_schur(H) && F_int isa ModelKit.InterpretedSystem &&
            size(F_int) == (m, n)
        ) ? schur_layout(F_int) : nothing
    blayout = (
            layout === nothing && m == n && allow_batch_schur(H) &&
            F_int isa ModelKit.InterpretedSystem && size(F_int) == (m, n)
        ) ?
        block_schur_layout(F_int) : nothing
    if blayout !== nothing && length(blayout.globals) > BATCH_MAX_BLOCK_SCHUR_G
        blayout = nothing
    end
    sc = batch_scaling(H)
    crlayout = (
            layout === nothing && blayout === nothing && sc === nothing && m == n &&
            allow_batch_schur(H) && F_int isa ModelKit.InterpretedSystem && size(F_int) == (m, n)
        ) ?
        const_row_layout(F_int) : nothing
    if crlayout !== nothing && crlayout.m > BATCH_MAX_DENSE_N
        crlayout = nothing
    end
    trlayout = (
            layout === nothing && blayout === nothing && crlayout === nothing && m == n &&
            allow_batch_schur(H) && F_int isa ModelKit.InterpretedSystem && size(F_int) == (m, n)
        ) ?
        tri_schur_layout(F_int) : nothing
    if trlayout !== nothing && trlayout.g > BATCH_MAX_DENSE_N
        trlayout = nothing
    end
    bandlayout = (
            layout === nothing && blayout === nothing && crlayout === nothing &&
            trlayout === nothing && m == n && allow_batch_schur(H) &&
            F_int isa ModelKit.InterpretedSystem && size(F_int) == (m, n)
        ) ?
        banded_layout(F_int) : nothing
    if bandlayout !== nothing && (bandlayout.kl + bandlayout.ku) > BATCH_MAX_DENSE_N
        bandlayout = nothing
    end
    if m > n
        lu8 = BatchSolverLU(BatchQR{BATCH_W}(m, n))
        slots = [BatchSlot(m, n, SplitQR(m, n)) for _ in 1:BATCH_POOL]
        immediate_thresh = 8
        qr_det_lu = BatchSplitLU{BATCH_W}(n)
    elseif layout !== nothing
        lu8 = BatchSolverLU(BatchSchurLU{BATCH_W}(layout))
        slots = [BatchSlot(n, n, SchurLU(layout)) for _ in 1:BATCH_POOL]
        immediate_thresh = 5
        qr_det_lu = nothing
    elseif blayout !== nothing
        lu8 = BatchSolverLU(BatchBlockSchurLU{BATCH_W}(blayout, n))
        slots = [BatchSlot(n, n, BlockSchurLU(blayout, n)) for _ in 1:BATCH_POOL]
        immediate_thresh = 5
        qr_det_lu = nothing
    elseif crlayout !== nothing
        lu8 = BatchSolverLU(BatchConstRowSchurLU{BATCH_W}(crlayout))
        slots = [BatchSlot(n, n, ConstRowSchurLU(crlayout)) for _ in 1:BATCH_POOL]
        immediate_thresh = 5
        qr_det_lu = nothing
    elseif trlayout !== nothing
        lu8 = BatchSolverLU(BatchTriSchurLU{BATCH_W}(trlayout))
        slots = [BatchSlot(n, n, TriSchurLU(trlayout)) for _ in 1:BATCH_POOL]
        immediate_thresh = 5
        qr_det_lu = nothing
    elseif bandlayout !== nothing
        lu8 = BatchSolverLU(BatchBandedLU{BATCH_W}(bandlayout, n))
        slots = [BatchSlot(n, n, BandedLU(bandlayout, n)) for _ in 1:BATCH_POOL]
        immediate_thresh = 5
        qr_det_lu = nothing
    elseif _is_param_homotopy(H) && BATCH_MAX_DENSE_N < n ≤ BATCH_MAX_SLOT_N &&
            !WASM_BUILD && F_int isa ModelKit.InterpretedSystem
        lu8 = BatchSolverLU(Val(:slot))
        slots = [BatchSlot(n, homotopy_lu(H, m, n)) for _ in 1:BATCH_POOL]
        immediate_thresh = 8
        qr_det_lu = nothing
    else
        lu8 = BatchSolverLU(BatchSplitLU{BATCH_W}(n))
        slots = [BatchSlot(n, n, SplitLU(n)) for _ in 1:BATCH_POOL]
        immediate_thresh = n >= 12 ? 5 : 8
        qr_det_lu = nothing
    end
    z = zero(ComplexVec8)
    scale_c = sc === nothing ? nothing : Vector{Float64}(sc[1])
    scale_d = sc === nothing ? nothing : Vector{Float64}(sc[2])
    schur_input = if !WASM_BUILD && layout !== nothing && sc === nothing &&
            _is_solver_homotopy(H) && _is_param_homotopy(H) && F_int.cache.f64.jac !== nothing
        SchurTapePlan(layout, F_int.cache.f64.jac.sequence)
    end
    block_schur_input = if !WASM_BUILD && blayout !== nothing && sc === nothing &&
            _is_solver_homotopy(H) && _is_param_homotopy(H) && F_int.cache.f64.jac !== nothing
        BlockSchurTapePlan(
            blayout, n, F_int.cache.f64.jac.sequence,
            length(F_int.cache.f64.jac.tape) + 1
        )
    end
    tri_schur_input = if !WASM_BUILD && trlayout !== nothing && sc === nothing &&
            _is_solver_homotopy(H) && _is_param_homotopy(H) && F_int.cache.f64.jac !== nothing
        TriSchurTapePlan(
            trlayout, F_int.cache.f64.jac.sequence,
            length(F_int.cache.f64.jac.tape) + 1
        )
    end
    banded_input = if !WASM_BUILD && bandlayout !== nothing && sc === nothing &&
            _is_solver_homotopy(H) && _is_param_homotopy(H) && F_int.cache.f64.jac !== nothing
        BandedTapePlan(bandlayout, n, F_int.cache.f64.jac.sequence)
    end
    jac_row_ptr = Int32[]
    jac_col_idx = Int32[]
    jac_slot_idx = Int32[]
    jac_tape = nothing
    jac_p_offset = 0
    if F_int isa ModelKit.InterpretedSystem && F_int.cache.f64.jac !== nothing
        u_rc = F_int.cache.f64.jac.sequence.U_rc_assignments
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
        jac8 = ModelKit.tapes(F_int.cache, Vector{ComplexVec8}).jac
        jac_tape = jac8.tape
        jac_p_offset = first(jac8.sequence.parameters_range) - 1
    end
    W = BatchWorkspace(
        H, m, n, np, F_int, lu8, schur_input, block_schur_input, tri_schur_input, banded_input, false, false,
        immediate_thresh, 0,
        fill(z, n), fill(z, np), Ref(z), Ref(z), fill(z, m), fill(z, m, n), fill(z, n),
        fill(z, n), fill(z, m),
        TaylorVector{1}(ComplexVec8, n),
        TaylorVector{2}(ComplexVec8, n),
        TaylorVector{3}(ComplexVec8, n),
        TaylorVector{2}(ComplexVec8, np),
        TaylorVector{4}(ComplexVec8, np),
        scale_c, scale_d,
        ComplexF64[], ComplexF64[], ComplexF64[], ComplexF64[],
        slots,
        collect(BATCH_POOL:-1:1),
        sizehint!(Int[], BATCH_POOL),
        sizehint!(Int[], BATCH_POOL),
        sizehint!(Int[], BATCH_POOL),
        sizehint!(Int[], BATCH_POOL),
        zeros(Int, BATCH_W),
        sizehint!(Int[], BATCH_W),
        zeros(Float64, BATCH_W),
        fill(false, BATCH_W),
        zeros(Float64, BATCH_W),
        jac_row_ptr, jac_col_idx, jac_slot_idx,
        jac_tape, jac_p_offset,
        zeros(ComplexF64, n), zeros(ComplexF64, np),
        0, nothing, nothing, qr_det_lu,
    )
    init_batch_homotopy!(W, H)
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
    if !WASM_BUILD && !need_U8 && _is_solver_homotopy(W.homotopy) &&
            _is_param_homotopy(W.homotopy) && W.F_int isa ModelKit.InterpretedSystem &&
            W.scale_c === nothing
        jac = ModelKit.tapes(W.F_int.cache, Vector{ComplexVec8}).jac
        preloaded = W.p_in_jac
        plan = W.schur_input
        if plan !== nothing
            F = lu8.schur::BatchSchurLU{BATCH_W}
            if preloaded
                ModelKit.execute_preloaded_p!(W.u8, nothing, jac, W.x8)
            else
                ModelKit.execute!(W.u8, jac, W.x8, W.p8)
            end
            if _factor_schur_tape!(F, SchurTape(jac.tape, plan))
                W.direct_jac = true
                return nothing
            end
            # Reconstruct the original matrix for the existing per-lane fallback.
            # The tape is intact even if a local pivot or the Schur core failed.
            fill!(W.U8, zero(ComplexVec8))
            ModelKit._extract_jacobian!(W.U8, jac.sequence, jac.tape)
            W.direct_jac = false
            batch_factorize!(F, W.U8)
            return nothing
        end
        bplan = W.block_schur_input
        if bplan !== nothing
            F = lu8.block_schur::BatchBlockSchurLU{BATCH_W}
            if preloaded
                ModelKit.execute_preloaded_p!(W.u8, nothing, jac, W.x8)
            else
                ModelKit.execute!(W.u8, jac, W.x8, W.p8)
            end
            if _factor_block_schur_tape!(F, jac.tape, bplan)
                W.direct_jac = true
                return nothing
            end
            fill!(W.U8, zero(ComplexVec8))
            ModelKit._extract_jacobian!(W.U8, jac.sequence, jac.tape)
            W.direct_jac = false
            batch_factorize!(F, W.U8)
            return nothing
        end
        if lu8.tag == BLU_CONST_ROW
            F = lu8.const_row::BatchConstRowSchurLU{BATCH_W}
            if preloaded
                ModelKit.execute_preloaded_p!(W.u8, nothing, jac, W.x8)
            else
                ModelKit.execute!(W.u8, jac, W.x8, W.p8)
            end
            _factor_const_row_tape!(F, jac.tape)
            W.direct_jac = true
            return nothing
        end
        tplan = W.tri_schur_input
        if tplan !== nothing
            F = lu8.tri_schur::BatchTriSchurLU{BATCH_W}
            if preloaded
                ModelKit.execute_preloaded_p!(W.u8, nothing, jac, W.x8)
            else
                ModelKit.execute!(W.u8, jac, W.x8, W.p8)
            end
            if _factor_tri_schur_tape!(F, jac.tape, tplan)
                W.direct_jac = true
                return nothing
            end
            fill!(W.U8, zero(ComplexVec8))
            ModelKit._extract_jacobian!(W.U8, jac.sequence, jac.tape)
            W.direct_jac = false
            batch_factorize!(F, W.U8)
            return nothing
        end
        bandplan = W.banded_input
        if bandplan !== nothing
            F = lu8.banded::BatchBandedLU{BATCH_W}
            if preloaded
                ModelKit.execute_preloaded_p!(W.u8, nothing, jac, W.x8)
            else
                ModelKit.execute!(W.u8, jac, W.x8, W.p8)
            end
            _factor_banded_tape!(F, jac.tape, bandplan)
            W.direct_jac = true
            return nothing
        end
        if lu8.tag == BLU_SPLIT
            # Write directly into the LU workspace. The interpreter clears
            # old multipliers first if the Jacobian has structural zeros.
            F = lu8.split::BatchSplitLU{BATCH_W}
            if preloaded
                ModelKit.execute_preloaded_p!(W.u8, F.M, jac, W.x8)
            else
                ModelKit.execute!(W.u8, F.M, jac, W.x8, W.p8)
            end
            _factor_batch_split!(F)
            W.direct_jac = true
            return nothing
        end
        if lu8.tag == BLU_QR
            F = lu8.qr::BatchQR{BATCH_W}
            if preloaded
                ModelKit.execute_preloaded_p!(W.u8, F.M, jac, W.x8)
            else
                ModelKit.execute!(W.u8, F.M, jac, W.x8, W.p8)
            end
            _factorize_batch_qr_inplace!(F)
            W.direct_jac = true
            return nothing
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
    jac = ModelKit.tapes((W.F_int::ModelKit.InterpretedSystem).cache, Vector{ComplexVec8}).jac
    raw_t = reinterpret(reshape, Float64, jac.tape)
    raw_u = reinterpret(reshape, Float64, W.u8)
    row_ptr, col_idx, slot_idx = W.jac_row_ptr, W.jac_col_idx, W.jac_slot_idx
    wi = BATCH_W + w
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
        U8::Matrix{ComplexVec8}, u8::Vector{ComplexVec8},
        w::Int, wt::Vector{Float64}, nrm::Float64, threshold::Float64
    )
    raw_U = reinterpret(reshape, Float64, U8)
    raw_u = reinterpret(reshape, Float64, u8)
    m, n = size(U8)
    wi = BATCH_W + w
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

"""Abstract sink interface implemented by callers to receive completed paths from `batch_track_chunk!`."""
abstract type AbstractBatchSink end
"""Deliver a completed or paused path result `r` at index `k` to a batch sink."""
function emit_done! end
