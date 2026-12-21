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

using .ModelKit: ComplexVec, ComplexVec8, TaylorVector

const BATCH_W = 8
const BATCH_POOL = 32
const BATCH_CHUNK = 48
const BATCH_MIN_PATHS = 8
const BATCH_MAX_DENSE_N = 56
const BATCH_MAX_BLOCK_SCHUR_G = 80
# Bound the memory for 32 independent factorizations and the packed Jacobian.
const BATCH_MAX_SLOT_N = 96
const BATCH_MAX_OVERDET_M = 128
const _SLOPE_GEN_COUNTER = Threads.Atomic{Int}(0)

# `batch_eval_system` and `batch_scaling` are defined in `src/schur.jl`.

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
    if n ≤ BATCH_MAX_DENSE_N || schur_layout(F_int) !== nothing
        return true
    end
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
    BatchSlot(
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
    tx1::TaylorVector{1,ComplexVec{N}}
    tx2::TaylorVector{2,ComplexVec{N}}
    tx3::TaylorVector{3,ComplexVec{N}}
    tp_arc::TaylorVector{4,ComplexVec{N}}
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
    tapes::ModelKit.Tapes{Vector{ComplexVec{N}},ComplexVec{N}}
end

mutable struct BatchWorkspace{H<:AbstractSolverHomotopy,E8}
    homotopy::H
    m::Int
    n::Int
    np::Int
    F_int::E8
    lu8::BatchSolverLU
    schur_input::Union{Nothing,SchurTapePlan}
    block_schur_input::Union{Nothing,BlockSchurTapePlan}
    tri_schur_input::Union{Nothing,TriSchurTapePlan}
    banded_input::Union{Nothing,BandedTapePlan}
    direct_jac::Bool
    p_in_jac::Bool
    immediate_thresh::Int
    min_chord_lanes::Int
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
    tx1::TaylorVector{1,ComplexVec8}
    tx2::TaylorVector{2,ComplexVec8}
    tx3::TaylorVector{3,ComplexVec8}
    tp_lin::TaylorVector{2,ComplexVec8}
    tp_arc::TaylorVector{4,ComplexVec8}
    # Optional row/column scaling for G(y) = c .* F(d .* y)
    scale_c::Union{Nothing,Vector{Float64}}
    scale_d::Union{Nothing,Vector{Float64}}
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
    jac_tape::Union{Nothing,Vector{ComplexVec8}}
    jac_p_offset::Int
    probe_x::Vector{ComplexF64}
    probe_p::Vector{ComplexF64}
    active::Int
    pair::Union{Nothing,_ArcBatch{2}}
    quad::Union{Nothing,_ArcBatch{4}}
    qr_det_lu::Union{Nothing,BatchSplitLU{8}}
end

const _BatchBuffers = Union{BatchWorkspace,_ArcBatch}
@inline _width(::BatchWorkspace) = BATCH_W
@inline _width(::_ArcBatch{N}) where {N} = N

function _ArcBatch(W::BatchWorkspace, ::Val{N}) where {N}
    T = ComplexVec{N}
    n, np = W.n, W.np
    _ArcBatch{N}(W.homotopy.param, n, n, W.F_int, BatchSplitLU{N}(n),
        zeros(T, n), zeros(T, np), zeros(T, n), zeros(T, n), zeros(T, n), zeros(T, n),
        TaylorVector{1}(T, n), TaylorVector{2}(T, n), TaylorVector{3}(T, n),
        TaylorVector{4}(T, np), nothing, nothing, W.pH, W.qH, W.pq,
        W.slots, W.batch_ids, W.conv_lanes, W.r_buf, W.fp_buf, W.s_buf,
        ModelKit.tapes(W.F_int.cache, Vector{T}))
end

@inline function _batch_buffers(W::BatchWorkspace, m, opts)
    if !WASM_BUILD && 1 <= m <= 4 && W.lu8.tag == BLU_SPLIT && opts.polish_cond == Inf &&
            _is_solver_homotopy(W.homotopy) && _is_arc_param(W.homotopy) &&
            W.scale_c === nothing && W.F_int isa ModelKit.InterpretedSystem &&
            W.F_int.cache.f64.jac.sequence.is_poly_ops && W.F_int.cache.f64.eval.sequence.is_poly_ops
        if m <= 2
            A = W.pair
            return A === nothing ? (W.pair = _ArcBatch(W, Val(2))) : A
        end
        A = W.quad
        return A === nothing ? (W.quad = _ArcBatch(W, Val(4))) : A
    end
    W
end

function _evaluate_factor!(A::_ArcBatch, opts::TrackerOptions)
    ModelKit.execute!(A.u8, A.lu8.M, A.tapes.jac, A.x8, A.p8)
    _factor_batch_split!(A.lu8)
    nothing
end
@inline _evaluate_factor!(A::_ArcBatch, opts::TrackerOptions, ::Bool) = _evaluate_factor!(A, opts)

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

@inline extract_lane!(slot::SolverLU, lu::BatchSplitLU, w::Int) =
    extract_lane!(slot.split::SplitLU, lu, w)

init_batch_homotopy!(::BatchWorkspace, ::AbstractSolverHomotopy) = nothing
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

function BatchWorkspace(H::AbstractSolverHomotopy)
    H = solver_homotopy(H)
    F_int = batch_eval_target(H)
    F_int === nothing &&
        throw(ArgumentError("homotopy $(typeof(H)) does not support batch tracking"))
    m, n = size(H)
    np = batch_param_dim(H)
    layout = (m == n && allow_batch_schur(H) && F_int isa ModelKit.InterpretedSystem &&
        size(F_int) == (m, n)) ? schur_layout(F_int) : nothing
    blayout = (layout === nothing && m == n && allow_batch_schur(H) &&
        F_int isa ModelKit.InterpretedSystem && size(F_int) == (m, n)) ?
        block_schur_layout(F_int) : nothing
    if blayout !== nothing && length(blayout.globals) > BATCH_MAX_BLOCK_SCHUR_G
        blayout = nothing
    end
    sc = batch_scaling(H)
    crlayout = (layout === nothing && blayout === nothing && sc === nothing && m == n &&
        allow_batch_schur(H) && F_int isa ModelKit.InterpretedSystem && size(F_int) == (m, n)) ?
        const_row_layout(F_int) : nothing
    if crlayout !== nothing && crlayout.m > BATCH_MAX_DENSE_N
        crlayout = nothing
    end
    trlayout = (layout === nothing && blayout === nothing && crlayout === nothing && m == n &&
        allow_batch_schur(H) && F_int isa ModelKit.InterpretedSystem && size(F_int) == (m, n)) ?
        tri_schur_layout(F_int) : nothing
    if trlayout !== nothing && trlayout.g > BATCH_MAX_DENSE_N
        trlayout = nothing
    end
    bandlayout = (layout === nothing && blayout === nothing && crlayout === nothing &&
        trlayout === nothing && m == n && allow_batch_schur(H) &&
        F_int isa ModelKit.InterpretedSystem && size(F_int) == (m, n)) ?
        banded_layout(F_int) : nothing
    if bandlayout !== nothing && (bandlayout.kl + bandlayout.ku) > BATCH_MAX_DENSE_N
        bandlayout = nothing
    end
    if m > n
        lu8 = BatchSolverLU(BatchQR{BATCH_W}(m, n))
        slots = [BatchSlot(m, n, SplitQR(m, n)) for _ = 1:BATCH_POOL]
        immediate_thresh = 8
        qr_det_lu = BatchSplitLU{BATCH_W}(n)
    elseif layout !== nothing
        lu8 = BatchSolverLU(BatchSchurLU{BATCH_W}(layout))
        slots = [BatchSlot(n, n, SchurLU(layout)) for _ = 1:BATCH_POOL]
        immediate_thresh = 5
        qr_det_lu = nothing
    elseif blayout !== nothing
        lu8 = BatchSolverLU(BatchBlockSchurLU{BATCH_W}(blayout, n))
        slots = [BatchSlot(n, n, BlockSchurLU(blayout, n)) for _ = 1:BATCH_POOL]
        immediate_thresh = 5
        qr_det_lu = nothing
    elseif crlayout !== nothing
        lu8 = BatchSolverLU(BatchConstRowSchurLU{BATCH_W}(crlayout))
        slots = [BatchSlot(n, n, ConstRowSchurLU(crlayout)) for _ = 1:BATCH_POOL]
        immediate_thresh = 5
        qr_det_lu = nothing
    elseif trlayout !== nothing
        lu8 = BatchSolverLU(BatchTriSchurLU{BATCH_W}(trlayout))
        slots = [BatchSlot(n, n, TriSchurLU(trlayout)) for _ = 1:BATCH_POOL]
        immediate_thresh = 5
        qr_det_lu = nothing
    elseif bandlayout !== nothing
        lu8 = BatchSolverLU(BatchBandedLU{BATCH_W}(bandlayout, n))
        slots = [BatchSlot(n, n, BandedLU(bandlayout, n)) for _ = 1:BATCH_POOL]
        immediate_thresh = 5
        qr_det_lu = nothing
    elseif _is_param_homotopy(H) && BATCH_MAX_DENSE_N < n ≤ BATCH_MAX_SLOT_N &&
            !WASM_BUILD && F_int isa ModelKit.InterpretedSystem
        lu8 = BatchSolverLU(Val(:slot))
        slots = [BatchSlot(n, homotopy_lu(H, m, n)) for _ = 1:BATCH_POOL]
        immediate_thresh = 8
        qr_det_lu = nothing
    else
        lu8 = BatchSolverLU(BatchSplitLU{BATCH_W}(n))
        slots = [BatchSlot(n, n, SplitLU(n)) for _ = 1:BATCH_POOL]
        immediate_thresh = n >= 12 ? 5 : 8
        qr_det_lu = nothing
    end
    min_chord_lanes = if F_int isa ModelKit.InterpretedSystem && F_int.cache.f64.jac !== nothing
        ev_ops = Float64(length(F_int.cache.f64.eval.sequence.instructions))
        jc_ops = Float64(length(F_int.cache.f64.jac.sequence.instructions))
        lu_work = if layout !== nothing
            K = length(layout[1]); 0.35 * K^3 + 3.0 * K^2
        elseif blayout !== nothing
            g = length(blayout.globals)
            0.35 * g^3 + sum(((rs, ls),) -> 2.0 * length(ls) * (length(rs) - 0.5 * length(ls)) * g,
                blayout.blocks; init = 0.0)
        elseif crlayout !== nothing
            0.35 * crlayout.m^3 + 0.25 * length(crlayout.j11_col_idx) * crlayout.m
        elseif trlayout !== nothing
            0.35 * trlayout.g^3 + 0.5 * trlayout.g^2 * trlayout.k
        elseif bandlayout !== nothing
            1.5 * n * (bandlayout.kl + 1) * (bandlayout.kl + bandlayout.ku + 1)
        else
            0.35 * n^3
        end
        ev_cost = ev_ops + 0.5 * n^2
        jc_cost = jc_ops + lu_work + 0.5 * n^2
        clamp(ceil(Int, BATCH_W * (ev_cost / max(jc_cost, 1.0)) + 0.5), 2, 5)
    else
        3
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
        BlockSchurTapePlan(blayout, n, F_int.cache.f64.jac.sequence,
            length(F_int.cache.f64.jac.tape) + 1)
    end
    tri_schur_input = if !WASM_BUILD && trlayout !== nothing && sc === nothing &&
            _is_solver_homotopy(H) && _is_param_homotopy(H) && F_int.cache.f64.jac !== nothing
        TriSchurTapePlan(trlayout, F_int.cache.f64.jac.sequence,
            length(F_int.cache.f64.jac.tape) + 1)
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
        @inbounds for i = 1:m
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
        immediate_thresh, min_chord_lanes, 0,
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
    W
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
    blowup_σ::Union{Nothing,Vector{Float64}}
    blowup_thresh::Float64
    dd_limit::Int
end

@inline function _batch_hit_diverging_blowup(slot::BatchSlot, x::Vector{ComplexF64},
        r::Float64, σ::Vector{Float64}, thresh::Float64)
    @inbounds for j in eachindex(x)
        _is_diverging_coord(x[j], slot.tx[2, j], r, σ[j], thresh) && return true
    end
    false
end

@inline _batch_update_weights!(slot::BatchSlot, opts::TrackerOptions, s::Vector{Float64}) =
    _update_weights!(slot.M, slot.w, slot.st.x, s, opts, slot.inv_w)

@inline _batch_predict!(slot::BatchSlot, opts::TrackerOptions, h::Float64) =
    _predict_vec!(slot.x̂, nothing, slot.tx, 3, _pade_predictor(opts), h)

# Fill 8-wide chord parameters at remaining chord fractions `r_buf[1..8]` matching `set_line!`
# directly into `dest[offset + j]`.
function _pack_batch_params_into!(dest::Vector{ComplexVec8}, offset::Int,
        W::BatchWorkspace, ca::Float64, cb::Float64, is_chord::Bool)
    r_buf = W.r_buf
    pq = W.pq
    pH, qH = W.pH, W.qH
    d = ca - cb
    lanes = Val(BATCH_W)
    @inbounds begin
        c_tup = ntuple(w -> is_chord ? (cb + r_buf[w] * d) : r_buf[w], lanes)
        fp_tup = ntuple(w -> (c_tup[w] - 1.0)^2 < c_tup[w] * c_tup[w], lanes)
        s_tup = ntuple(w -> ifelse(fp_tup[w], c_tup[w] - 1.0, c_tup[w]), lanes)
        all_fp = fp_tup[1] & fp_tup[2] & fp_tup[3] & fp_tup[4] &
                 fp_tup[5] & fp_tup[6] & fp_tup[7] & fp_tup[8]
        any_fp = fp_tup[1] | fp_tup[2] | fp_tup[3] | fp_tup[4] |
                 fp_tup[5] | fp_tup[6] | fp_tup[7] | fp_tup[8]
        if all_fp
            for j in eachindex(pq)
                pj = pH[j]; dq = pq[j]
                pjr, pji = real(pj), imag(pj)
                dqr, dqi = real(dq), imag(dq)
                dest[offset + j] = ComplexVec8(
                    ntuple(w -> muladd(s_tup[w], dqr, pjr), lanes),
                    ntuple(w -> muladd(s_tup[w], dqi, pji), lanes),
                )
            end
        elseif !any_fp
            for j in eachindex(pq)
                qj = qH[j]; dq = pq[j]
                qjr, qji = real(qj), imag(qj)
                dqr, dqi = real(dq), imag(dq)
                dest[offset + j] = ComplexVec8(
                    ntuple(w -> muladd(s_tup[w], dqr, qjr), lanes),
                    ntuple(w -> muladd(s_tup[w], dqi, qji), lanes),
                )
            end
        else
            m_tup = ntuple(w -> fp_tup[w] ? ~UInt64(0) : UInt64(0), lanes)
            for j in eachindex(pq)
                pj = pH[j]; qj = qH[j]; dq = pq[j]
                pjr_u = reinterpret(UInt64, real(pj)); qjr_u = reinterpret(UInt64, real(qj))
                pji_u = reinterpret(UInt64, imag(pj)); qji_u = reinterpret(UInt64, imag(qj))
                xr = pjr_u ⊻ qjr_u; xi = pji_u ⊻ qji_u
                dqr, dqi = real(dq), imag(dq)
                dest[offset + j] = ComplexVec8(
                    ntuple(w -> muladd(s_tup[w], dqr, reinterpret(Float64, qjr_u ⊻ (xr & m_tup[w]))), lanes),
                    ntuple(w -> muladd(s_tup[w], dqi, reinterpret(Float64, qji_u ⊻ (xi & m_tup[w]))), lanes),
                )
            end
        end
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
    raw_D = reinterpret(reshape, Float64, W.tp_lin.data) # (16, 2, np)
    p_sc = W.p_slope_sc
    d = ca - cb
    pH, qH = W.pH, W.qH
    @inbounds for j = 1:W.np
        sl = is_chord ? (-d * W.pq[j]) : (qH[j] - pH[j])
        p_sc[j] = sl
        sr, si = real(sl), imag(sl)
        @simd ivdep for w = 1:BATCH_W
            raw_D[w, 2, j]           = sr
            raw_D[BATCH_W + w, 2, j] = si
        end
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
    c = ntuple(w -> @inbounds(r[w] == 1.0 ? ca : muladd(r[w], d, cb)), lanes)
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
        y = ntuple(w -> αj * c[w] * v[w], lanes)
        vr = ntuple(w -> ifelse(fp[w], pr, qr) + (s[w] * dr + y[w] * di), lanes)
        vi = ntuple(w -> ifelse(fp[w], pi, qi) + (s[w] * di - y[w] * dr), lanes)
        W.p8[j] = ComplexVec(vr, vi)
        if for_taylor
            sli = ntuple(w -> -d * αj * z[w], lanes)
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

@inline function _geo_param_lane(pj::ComplexF64, qj::ComplexF64, Lj::ComplexF64, cw::Float64)
    cw == 1.0 && return pj
    cw == 0.0 && return qj
    if cw <= 0.5
        z = cw * Lj
        return abs2(z) < 0.01 ? (qj + qj * expm1(z)) : (qj * exp(z))
    else
        z = (cw - 1.0) * Lj
        return abs2(z) < 0.01 ? (pj + pj * expm1(z)) : (pj * exp(z))
    end
end

function _pack_geo_taylor_from_p8!(W::BatchWorkspace, H::ParameterHomotopy,
        ca::Float64, cb::Float64)
    d = ca - cb
    p8 = W.p8
    tp = W.tp_arc.data
    geo, L, pq = H.geo, H.L, W.pq
    z = zero(ComplexVec8)
    @inbounds for j in eachindex(pq)
        a8 = p8[j]
        tp[1, j] = a8
        if geo[j]
            b = -d * L[j]
            b2 = 0.5 * (b * b)
            b3 = (1.0 / 6.0) * (b * (b * b))
            tp[2, j] = ModelKit.op_mul(b, a8)
            tp[3, j] = ModelKit.op_mul(b2, a8)
            tp[4, j] = ModelKit.op_mul(b3, a8)
        else
            tp[2, j] = ComplexVec8(-d * pq[j])
            tp[3, j] = z
            tp[4, j] = z
        end
    end
    nothing
end

function _pack_geo_params!(W::BatchWorkspace, H::ParameterHomotopy,
        ca::Float64, cb::Float64, is_chord::Bool, for_taylor::Bool)
    d = ca - cb
    r = W.r_buf
    lanes = Val(BATCH_W)
    c = ntuple(w -> @inbounds(is_chord ? (r[w] == 1.0 ? ca : muladd(r[w], d, cb)) : r[w]), lanes)
    c1 = c[1]
    all_same = (c[2] == c1) & (c[3] == c1) & (c[4] == c1) &
               (c[5] == c1) & (c[6] == c1) & (c[7] == c1) & (c[8] == c1)
    pH, qH, pq = W.pH, W.qH, W.pq
    geo, L = H.geo, H.L
    p8 = W.p8
    tp = W.tp_arc.data
    z = zero(ComplexVec8)
    @inbounds for j in eachindex(pq)
        pj = pH[j]; qj = qH[j]
        if geo[j]
            Lj = L[j]
            a8 = if all_same
                ComplexVec8(_geo_param_lane(pj, qj, Lj, c1))
            else
                a1 = _geo_param_lane(pj, qj, Lj, c[1])
                a2 = _geo_param_lane(pj, qj, Lj, c[2])
                a3 = _geo_param_lane(pj, qj, Lj, c[3])
                a4 = _geo_param_lane(pj, qj, Lj, c[4])
                a5 = _geo_param_lane(pj, qj, Lj, c[5])
                a6 = _geo_param_lane(pj, qj, Lj, c[6])
                a7 = _geo_param_lane(pj, qj, Lj, c[7])
                a8v = _geo_param_lane(pj, qj, Lj, c[8])
                ComplexVec8(
                    (real(a1), real(a2), real(a3), real(a4), real(a5), real(a6), real(a7), real(a8v)),
                    (imag(a1), imag(a2), imag(a3), imag(a4), imag(a5), imag(a6), imag(a7), imag(a8v)),
                )
            end
            p8[j] = a8
            if for_taylor
                b = -d * Lj
                b2 = 0.5 * (b * b)
                b3 = (1.0 / 6.0) * (b * (b * b))
                tp[1, j] = a8
                tp[2, j] = ModelKit.op_mul(b, a8)
                tp[3, j] = ModelKit.op_mul(b2, a8)
                tp[4, j] = ModelKit.op_mul(b3, a8)
            end
        else
            dq = pq[j]
            a8 = if all_same
                fp = (c1 - 1.0)^2 < c1 * c1
                ComplexVec8((fp ? pj : qj) + (fp ? c1 - 1.0 : c1) * dq)
            else
                pjr, pji = reim(pj); qjr, qji = reim(qj); dqr, dqi = reim(dq)
                ComplexVec8(
                    ntuple(w -> begin
                        cw = c[w]; fp = (cw - 1.0)^2 < cw * cw
                        muladd(ifelse(fp, cw - 1.0, cw), dqr, ifelse(fp, pjr, qjr))
                    end, lanes),
                    ntuple(w -> begin
                        cw = c[w]; fp = (cw - 1.0)^2 < cw * cw
                        muladd(ifelse(fp, cw - 1.0, cw), dqi, ifelse(fp, pji, qji))
                    end, lanes),
                )
            end
            p8[j] = a8
            if for_taylor
                tp[1, j] = a8
                tp[2, j] = ComplexVec8(-d * dq)
                tp[3, j] = z
                tp[4, j] = z
            end
        end
    end
    p8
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
    if for_taylor && !(W.F_int isa ModelKit.InterpretedSystem &&
            (W.F_int.cache.f64.eval.sequence.is_poly_ops || W.F_int.cache.f64.eval.sequence.is_rat_ops))
        raw_tp = reinterpret(reshape, Float64, W.tp_lin.data)
        raw_p = reinterpret(reshape, Float64, W.p8)
        @inbounds for j = 1:W.np
            @simd ivdep for w = 1:BATCH_W
                raw_tp[w, 1, j]           = raw_p[w, j]
                raw_tp[BATCH_W + w, 1, j] = raw_p[BATCH_W + w, j]
            end
        end
    end
    nothing
end

@inline function batch_eval_and_jac!(W::BatchWorkspace, ::ParameterHomotopy)
    if W.F_int isa ModelKit.InterpretedSystem && W.scale_c === nothing
        jac = ModelKit.tapes(W.F_int.cache, Vector{ComplexVec8}).jac
        ModelKit.execute!(W.u8, W.U8, jac, W.x8, W.p8; structural_zeros_clean = true)
    else
        ModelKit.evaluate_and_jacobian!(W.u8, W.U8, W.F_int, W.x8, W.p8)
    end
    nothing
end

@inline function batch_eval_chord!(A::_ArcBatch, first_call::Bool = true)
    ModelKit.execute!(A.u8, A.tapes.eval, A.x8, A.p8)
    nothing
end

@inline function batch_eval_chord!(W::BatchWorkspace, first_call::Bool = true)
    t8 = ModelKit.tapes((W.F_int::ModelKit.InterpretedSystem).cache, Vector{ComplexVec8})
    ev = t8.eval
    if W.p_in_jac
        jac = t8.jac
        if !WASM_BUILD && ev.fused !== nothing && !ev.sequence.has_param_stage && !ev.sequence.has_t_stage
            if first_call
                pr_j = jac.sequence.parameters_range
                pr_e = ev.sequence.parameters_range
                copyto!(ev.tape, first(pr_e), jac.tape, first(pr_j), length(pr_e))
            end
            ModelKit.execute_preloaded_p!(W.u8, nothing, ev, W.x8)
            _scale_u!(W)
            return nothing
        end
        pr_j = jac.sequence.parameters_range
        copyto!(W.p8, 1, jac.tape, first(pr_j), length(pr_j))
        W.p_in_jac = false
    end
    ModelKit.execute!(W.u8, ev, W.x8, W.p8)
    _scale_u!(W)
    nothing
end

@inline function batch_eval_probe!(A::_ArcBatch, u_out, x_in)
    ModelKit.execute!(u_out, A.tapes.eval, x_in, A.p8)
    nothing
end

@inline function batch_eval_probe!(W::BatchWorkspace, u_out, x_in)
    if W.F_int isa ModelKit.InterpretedSystem
        t8 = ModelKit.tapes(W.F_int.cache, Vector{ComplexVec8})
        ev = t8.eval
        if W.p_in_jac
            jac = t8.jac
            if !WASM_BUILD && ev.fused !== nothing && !ev.sequence.has_param_stage && !ev.sequence.has_t_stage
                pr_j = jac.sequence.parameters_range
                pr_e = ev.sequence.parameters_range
                copyto!(ev.tape, first(pr_e), jac.tape, first(pr_j), length(pr_e))
                ModelKit.execute_preloaded_p!(u_out, nothing, ev, x_in)
                return nothing
            end
            pr_j = jac.sequence.parameters_range
            copyto!(W.p8, 1, jac.tape, first(pr_j), length(pr_j))
            W.p_in_jac = false
        end
        ModelKit.execute!(u_out, ev, x_in, W.p8)
    else
        ModelKit.evaluate!(u_out, W.F_int, x_in, W.p8)
    end
    nothing
end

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
    nothing
end

# Separate curved-arc SIMD Taylor evaluation behind a runtime barrier so straight-line
# parameter batch tracking does not eagerly compile generic `execute_taylor_tape!` for
# `Matrix{ComplexVec8}` during precompilation (compiled lazily on first curved-arc track).
@noinline function _batch_taylor_arc!(W::BatchWorkspace, K::Int, incremental::Bool)
    if W.F_int isa ModelKit.InterpretedSystem && W.F_int.cache.f64.eval.sequence.is_poly_ops
        t = ModelKit.tapes(W.F_int.cache, Vector{ComplexVec8})
        if K == 1
            ModelKit._arc_predict!(W.u8, t, Val(1), W.tx1, W.tp_arc)
        elseif K == 2
            ModelKit._arc_predict!(W.u8, t, Val(2), W.tx2, W.tp_arc)
        else
            ModelKit._arc_predict!(W.u8, t, Val(3), W.tx3, W.tp_arc)
        end
    elseif K == 1
        ModelKit.taylor!(W.u8, Val(1), W.F_int, W.tx1, W.tp_arc; incremental)
    elseif K == 2
        ModelKit.taylor!(W.u8, Val(2), W.F_int, W.tx2, W.tp_arc; incremental)
    else
        ModelKit.taylor!(W.u8, Val(3), W.F_int, W.tx3, W.tp_arc; incremental)
    end
    nothing
end

@inline function batch_taylor!(W::BatchWorkspace, H::ParameterHomotopy, ::Val{K}, tx;
        incremental::Bool = false) where {K}
    if _curved(H) || H.path === :geometric
        Base.inferencebarrier(_batch_taylor_arc!)(W, K, incremental)
    elseif W.F_int isa ModelKit.InterpretedSystem
        tape = ModelKit._predictor_tape(W.F_int.cache)
        if W.slope_gen > 0 && (tape.sequence.is_poly_ops || tape.sequence.is_rat_ops)
            if W.p_in_jac
                jac = ModelKit.tapes(W.F_int.cache, Vector{ComplexVec8}).jac
                p0_off = first(jac.sequence.parameters_range) - 1
                ModelKit.execute_linear_predictor_fast!(W.u8, Val(K), tape, tx, jac.tape,
                    W.p_slope_sc, (objectid(W), W.slope_gen), incremental, p0_off)
            else
                ModelKit.execute_linear_predictor_fast!(W.u8, Val(K), tape, tx, W.p8,
                    W.p_slope_sc, (objectid(W), W.slope_gen), incremental, 0)
            end
        else
            ModelKit.taylor!(W.u8, Val(K), W.F_int, tx, W.tp_lin; incremental)
        end
    else
        ModelKit.taylor!(W.u8, Val(K), W.F_int, tx, W.tp_lin; incremental)
    end
    nothing
end

function _pack_batch_x!(W::_BatchBuffers, m::Int, use_xhat::Bool)
    raw_x = reinterpret(reshape, Float64, W.x8)
    slots = W.slots
    batch_ids = W.batch_ids
    n = W.n
    d = W.scale_d
    if d === nothing
        @inbounds for w = 1:_width(W)
            slot = slots[batch_ids[w ≤ m ? w : 1]]
            src = use_xhat ? slot.x̂ : slot.st.x
            wi = _width(W) + w
            for i = 1:n
                zi = src[i]
                raw_x[w, i]  = real(zi)
                raw_x[wi, i] = imag(zi)
            end
        end
    else
        @inbounds for w = 1:_width(W)
            slot = slots[batch_ids[w ≤ m ? w : 1]]
            src = use_xhat ? slot.x̂ : slot.st.x
            wi = _width(W) + w
            for i = 1:n
                di = d[i]
                zi = src[i]
                raw_x[w, i]  = di * real(zi)
                raw_x[wi, i] = di * imag(zi)
            end
        end
    end
    W.x8
end

@inline function _scale_u_and_U!(W::BatchWorkspace)
    c = W.scale_c
    c === nothing && return nothing
    d = W.scale_d::Vector{Float64}
    u8, U8 = W.u8, W.U8
    m, n = W.m, W.n
    @inbounds for j = 1:n
        dj = d[j]
        for i = 1:m
            U8[i, j] = (c[i] * dj) * U8[i, j]
        end
    end
    @inbounds for i = 1:m
        u8[i] = c[i] * u8[i]
    end
    nothing
end

@inline function _scale_u!(W::_BatchBuffers)
    c = W.scale_c
    c === nothing && return nothing
    u8 = W.u8
    @inbounds for i = 1:W.m
        u8[i] = c[i] * u8[i]
    end
    nothing
end

function _batch_needs_polish_tape(W::BatchWorkspace, w::Int, wt::Vector{Float64},
        nrm::Float64, threshold::Float64)
    jac = ModelKit.tapes((W.F_int::ModelKit.InterpretedSystem).cache, Vector{ComplexVec8}).jac
    raw_t = reinterpret(reshape, Float64, jac.tape)
    raw_u = reinterpret(reshape, Float64, W.u8)
    row_ptr, col_idx, slot_idx = W.jac_row_ptr, W.jac_col_idx, W.jac_slot_idx
    wi = BATCH_W + w
    nrm2 = nrm * nrm
    thr2 = threshold * threshold
    use_sq = isfinite(nrm2) && isfinite(thr2) && nrm2 > 0x1p-900 && nrm2 < 0x1p900 && thr2 < 0x1p900
    den2 = 0.0
    @inbounds for i = 1:W.m
        p1 = Int(row_ptr[i])
        p2 = Int(row_ptr[i + 1]) - 1
        p1 > p2 && continue
        s = 0.0
        for p = p1:p2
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
    (den2 > 0.0 ? nrm / sqrt(den2) : 0.0) > threshold
end

function _batch_needs_polish(U8::Matrix{ComplexVec8}, u8::Vector{ComplexVec8},
        w::Int, wt::Vector{Float64}, nrm::Float64, threshold::Float64)
    raw_U = reinterpret(reshape, Float64, U8)
    raw_u = reinterpret(reshape, Float64, u8)
    m, n = size(U8)
    wi = BATCH_W + w
    den2 = 0.0
    @inbounds for i = 1:m
        s = 0.0
        for j = 1:n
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
    (den2 > 0.0 ? nrm / sqrt(den2) : 0.0) > threshold
end

# Abstract sink interface implemented by callers (`solve.jl`) to receive completed or
# paused paths from `batch_track_chunk!` without creating a dependency on `solve` or `endgame`.
abstract type AbstractBatchSink end
function _emit_done! end
