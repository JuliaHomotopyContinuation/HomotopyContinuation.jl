# 8-wide decoupled active-lane-refill SIMD batch tracker (`src/batch_tracker.jl`).
#
# Drives up to `BATCH_POOL = 32` independent paths simultaneously across 4 queues
# (`q_init`, `q_iter1`, `q_iter2`, `q_taylor`) so that every Float64 evaluation,
# Jacobian, LU factorization, triangular solve, and incremental Taylor pass executes
# at full 8-wide SIMD lane utilization (`ComplexVec8` + `BatchSchurLU`/`BatchSplitLU`).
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
const BATCH_MAX_DENSE_N = 36
const BATCH_MAX_OVERDET_M = 128

# `batch_eval_system` and `batch_scaling` are defined in `src/schur.jl`.

function can_batch_track(H::ParameterHomotopy, options::TrackerOptions)
    H.path in (:linear, :arc) || return false
    F_int = batch_eval_system(H.F)
    F_int === nothing && return false
    options.residual === :double_double && return false
    options.predictor_order == 3 || return false
    m, n = size(F_int)
    n ≥ 1 && m ≥ n || return false
    if m > n
        return n ≤ BATCH_MAX_DENSE_N && m ≤ BATCH_MAX_OVERDET_M
    end
    n ≤ BATCH_MAX_DENSE_N || schur_layout(F_int) !== nothing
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
    tx::Matrix{ComplexF64}     # (4, n)
    τ::Float64
    lu::SlotSolverLU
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
        zeros(ComplexF64, 4, n),
        NO_POLE,
        SlotSolverLU(lu),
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
    immediate_thresh::Int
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
    active::Int
    pair::Union{Nothing,_ArcBatch{2}}
    quad::Union{Nothing,_ArcBatch{4}}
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
            _is_solver_homotopy(W.homotopy) && _is_curved_param(W.homotopy) &&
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

@inline extract_lane!(slot::SlotSolverLU, lu::BatchSplitLU, w::Int) =
    extract_lane!(slot.split::SplitLU, lu, w)

init_batch_homotopy!(::BatchWorkspace, ::AbstractSolverHomotopy) = nothing
function init_batch_homotopy!(W::BatchWorkspace, H::ParameterHomotopy)
    np = length(H.p)
    resize!(W.pH, np); copyto!(W.pH, H.p)
    resize!(W.qH, np); copyto!(W.qH, H.q)
    resize!(W.pq, np)
    @inbounds for j = 1:np
        W.pq[j] = H.p[j] - H.q[j]
    end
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
    if m > n
        lu8 = BatchSolverLU(BatchQR{BATCH_W}(m, n))
        slots = [BatchSlot(m, n, SplitQR(m, n)) for _ = 1:BATCH_POOL]
        immediate_thresh = 8
    elseif layout !== nothing
        lu8 = BatchSolverLU(BatchSchurLU{BATCH_W}(layout))
        slots = [BatchSlot(n, n, SchurLU(layout)) for _ = 1:BATCH_POOL]
        immediate_thresh = 6
    else
        lu8 = BatchSolverLU(BatchSplitLU{BATCH_W}(n))
        slots = [BatchSlot(n, n, SplitLU(n)) for _ = 1:BATCH_POOL]
        immediate_thresh = 8
    end
    z = zero(ComplexVec8)
    sc = batch_scaling(H)
    scale_c = sc === nothing ? nothing : Vector{Float64}(sc[1])
    scale_d = sc === nothing ? nothing : Vector{Float64}(sc[2])
    schur_input = if !WASM_BUILD && layout !== nothing && sc === nothing &&
            _is_solver_homotopy(H) && _is_param_homotopy(H) && F_int.cache.f64.jac !== nothing
        SchurTapePlan(layout, F_int.cache.f64.jac.sequence)
    end
    W = BatchWorkspace(
        H, m, n, np, F_int, lu8, schur_input, immediate_thresh,
        fill(z, n), fill(z, np), Ref(z), Ref(z), fill(z, m), fill(z, m, n), fill(z, n),
        fill(z, n), fill(z, n),
        TaylorVector{1}(ComplexVec8, n),
        TaylorVector{2}(ComplexVec8, n),
        TaylorVector{3}(ComplexVec8, n),
        TaylorVector{2}(ComplexVec8, np),
        TaylorVector{4}(ComplexVec8, np),
        scale_c, scale_d,
        ComplexF64[], ComplexF64[], ComplexF64[],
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
        0, nothing, nothing,
    )
    init_batch_homotopy!(W, H)
    W
end

struct BatchCfg{Tag}
    opts::TrackerOptions{Tag}
    forcing::Bool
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
    _update_weights!(slot.M, slot.w, slot.st.x, s, opts)

@inline _batch_predict!(slot::BatchSlot, opts::TrackerOptions, h::Float64) =
    _predict_vec!(slot.x̂, nothing, slot.tx, 3, opts.predictor === :pade21, h)

# Fill 8-wide chord parameters at remaining chord fractions `r_buf[1..8]` matching `set_line!`.
function _pack_batch_params!(W::BatchWorkspace,
        ca::Float64, cb::Float64, is_chord::Bool)
    raw_p = reinterpret(reshape, Float64, W.p8)
    r_buf, fp_buf, s_buf = W.r_buf, W.fp_buf, W.s_buf
    pq = W.pq
    pH, qH = W.pH, W.qH
    d = ca - cb
    @inbounds begin
        for w = 1:BATCH_W
            cw = is_chord ? (cb + r_buf[w] * d) : r_buf[w]
            fp = (cw - 1.0)^2 < cw * cw
            fp_buf[w] = fp
            s_buf[w] = fp ? (cw - 1.0) : cw
        end
        for j in eachindex(pq)
            pj = pH[j]; qj = qH[j]; dq = pq[j]
            pjr, pji = real(pj), imag(pj)
            qjr, qji = real(qj), imag(qj)
            dqr, dqi = real(dq), imag(dq)
            @simd ivdep for w = 1:BATCH_W
                fp = fp_buf[w]
                sw = s_buf[w]
                br = ifelse(fp, pjr, qjr)
                bi = ifelse(fp, pji, qji)
                raw_p[w, j]           = muladd(sw, dqr, br)
                raw_p[BATCH_W + w, j] = muladd(sw, dqi, bi)
            end
        end
    end
    W.p8
end

function _set_chord_slopes!(W::BatchWorkspace,
        ca::Float64, cb::Float64, is_chord::Bool)
    raw_D = reinterpret(reshape, Float64, W.tp_lin.data) # (16, 2, np)
    d = ca - cb
    pH, qH = W.pH, W.qH
    @inbounds for j = 1:W.np
        sl = is_chord ? (-d * W.pq[j]) : (qH[j] - pH[j])
        sr, si = real(sl), imag(sl)
        @simd ivdep for w = 1:BATCH_W
            raw_D[w, 2, j]           = sr
            raw_D[BATCH_W + w, 2, j] = si
        end
    end
    nothing
end

@inline set_batch_chord!(W::BatchWorkspace, ::ParameterHomotopy,
        ca::Float64, cb::Float64, is_chord::Bool) =
    _set_chord_slopes!(W, ca, cb, is_chord)

# Curved edges carry per-coordinate quadratic arc weights `_arc_weight(j)`.
# Pack 8-wide parameter values into `W.p8`, and when `for_taylor` is set fill all 4 rows
# of `W.tp_arc` directly so multi-parameter arcs get exact order-3 Taylor jets without
# assuming a shared scalar reparameterization.
function _pack_arc_params!(W, ca, cb, α, weights::Vector{Float64}, for_taylor::Bool = false)
    raw = reinterpret(reshape, Float64, W.p8)
    raw_tp = reinterpret(reshape, Float64, W.tp_arc.data)
    d = ca - cb
    d2 = d * d
    @inbounds for w in 1:_width(W)
        rw = W.r_buf[w]
        c = rw == 1.0 ? ca : muladd(rw, d, cb)
        W.fp_buf[w] = c > 0.5
        W.s_buf[w] = W.fp_buf[w] ? c - 1 : c
    end
    @inbounds for j in eachindex(W.pq)
        αj = α * weights[j]
        pr, pi = reim(W.pH[j])
        qr, qi = reim(W.qH[j])
        dr, di = reim(W.pq[j])
        qval = αj * d2
        qre = -qval * di
        qim =  qval * dr
        @simd ivdep for w in 1:_width(W)
            rw = W.r_buf[w]
            c = rw == 1.0 ? ca : muladd(rw, d, cb)
            y = αj * c * (1 - c)
            vr = ifelse(W.fp_buf[w], pr, qr) + (W.s_buf[w] * dr + y * di)
            vi = ifelse(W.fp_buf[w], pi, qi) + (W.s_buf[w] * di - y * dr)
            raw[w, j] = vr
            raw[_width(W) + w, j] = vi
            if for_taylor
                slr = -d
                sli = -d * αj * (2 * c - 1)
                raw_tp[w, 1, j]           = vr
                raw_tp[_width(W) + w, 1, j] = vi
                raw_tp[w, 2, j]           = slr * dr - sli * di
                raw_tp[_width(W) + w, 2, j] = slr * di + sli * dr
                raw_tp[w, 3, j]           = qre
                raw_tp[_width(W) + w, 3, j] = qim
                raw_tp[w, 4, j]           = 0.0
                raw_tp[_width(W) + w, 4, j] = 0.0
            end
        end
    end
    W.p8
end

@inline function pack_batch_homotopy!(W::BatchWorkspace, H::ParameterHomotopy,
        ca::Float64, cb::Float64, is_chord::Bool, for_taylor::Bool)
    if _curved(H)
        _pack_arc_params!(W, ca, cb, H.bend[], H.arc_weights::Vector{Float64}, for_taylor)
        return nothing
    end
    _pack_batch_params!(W, ca, cb, is_chord)
    if for_taylor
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

# The unscaled parameter system owns the tape and its Jacobian output map.
# Polishing, overdetermined solves and wrappers still need the full matrix.
@noinline function _evaluate_factor!(W::BatchWorkspace, opts::TrackerOptions)
    lu8 = W.lu8
    if !WASM_BUILD && opts.polish_cond == Inf && _is_solver_homotopy(W.homotopy) &&
            _is_param_homotopy(W.homotopy) && W.F_int isa ModelKit.InterpretedSystem &&
            W.scale_c === nothing
        jac = ModelKit.tapes(W.F_int.cache, Vector{ComplexVec8}).jac
        plan = W.schur_input
        if plan !== nothing
            F = lu8.schur::BatchSchurLU{BATCH_W}
            ModelKit.execute!(W.u8, jac, W.x8, W.p8)
            _factor_schur_tape!(F, SchurTape(jac.tape, plan)) && return nothing
            # Reconstruct the original matrix for the existing per-lane fallback.
            # The tape is intact even if a local pivot or the Schur core failed.
            fill!(W.U8, zero(ComplexVec8))
            ModelKit._extract_jacobian!(W.U8, jac.sequence, jac.tape)
            batch_factorize!(F, W.U8)
            return nothing
        elseif lu8.tag == BLU_SPLIT
            # Write directly into the LU workspace. The interpreter clears
            # old multipliers first if the Jacobian has structural zeros.
            F = lu8.split::BatchSplitLU{BATCH_W}
            ModelKit.execute!(W.u8, F.M, jac, W.x8, W.p8)
            _factor_batch_split!(F)
            return nothing
        end
    end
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
    if _curved(H)
        Base.inferencebarrier(_batch_taylor_arc!)(W, K, incremental)
    elseif W.F_int isa ModelKit.InterpretedSystem
        tape = ModelKit._predictor_tape(W.F_int.cache)
        ModelKit.execute_taylor!(W.u8, Val(K), tape, tx, nothing, W.tp_lin; incremental)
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
