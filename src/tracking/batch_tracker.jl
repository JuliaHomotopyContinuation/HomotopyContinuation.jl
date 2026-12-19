@noinline function _restore_scalar_tracker!(T_sc::Tracker, slot::BatchSlot,
        H::AbstractSolverHomotopy, ca::Float64, cb::Float64; rung::Int = F64)
    set_active_path!(H, slot.path_idx)
    set_segment!(T_sc.seg, H, ca, cb)
    T_sc.rung[] = rung
    copyto!(T_sc.M, slot.M)
    copyto!(T_sc.w, slot.w)
    copyto!(T_sc.tx.data, slot.tx)
    T_sc.τ[] = slot.τ
    copyto!(T_sc.Δx, slot.Δx)
    T_sc
end

@noinline function _resume_drive!(T_sc::Tracker, st::TrackState, limit::Int, pause::Bool,
        blowup_σ::Union{Nothing,Vector{Float64}} = nothing, blowup_thresh::Float64 = Inf,
        dd_limit::Int = T_sc.options.max_dd_steps)
    drive_line(T_sc, st, limit, pause, blowup_σ, blowup_thresh, dd_limit)
end

@inline function _release_batch_slot!(W::BatchWorkspace, sid::Int)
    push!(W.free_slots, sid)
    W.active -= 1
    W.slots[sid].path_idx
end

Base.@nospecializeinfer @noinline function _retire_result!(W::BatchWorkspace, @nospecialize(sink), sid::Int, @nospecialize(res))
    k = _release_batch_slot!(W, sid)
    _emit_done!(sink, k, res)
    nothing
end

# Ordinary solves keep their results. A sink with a shorter lifetime can
# supply its own endpoint storage, indexed by path (slots are recycled).
_endpoint_copy!(sink, k, x) = copy(x)

@inline function _batch_record_init_chk!(slot::BatchSlot, opts::TrackerOptions)
    st = slot.st
    if isnan(st.chk_t1) && all(isfinite, st.x) && (!opts.trust_region || slot.τ ≥ 1e-3)
        st.chk_t1 = 1.0 - st.r
        copyto!(st.chk_x1, st.x)
    end
    nothing
end

@inline function _batch_record_step_chk!(slot::BatchSlot, opts::TrackerOptions)
    st = slot.st
    t_now = 1.0 - st.r
    if st.r > 0.0 && slot.conv_iters ≤ 2 && slot.last_nrm ≤ opts.newton_tol &&
            (!opts.trust_region || slot.τ ≥ 1e-3) &&
            (isnan(st.chk_t1) || t_now - st.chk_t1 ≥ 0.02)
        if !isnan(st.chk_t1)
            st.chk_t2 = st.chk_t1
            copyto!(st.chk_x2, st.chk_x1)
        end
        st.chk_t1 = t_now
        copyto!(st.chk_x1, st.x)
    end
    nothing
end

@noinline function _batch_path_result(st::TrackState, status::Symbol, x::Vector{ComplexF64},
        accuracy::Float64, s::Vector{Float64}, opts::TrackerOptions, τ::Float64)
    t_end = 1.0 - st.r
    stalled_now = status === :max_steps && ((opts.trust_region && τ < 1e-4) || st.Δt < 1e-4)
    reason = _classify_exit_reason(status, x, s, stalled_now)
    chk_t, chk_x = _pick_checkpoint(st, status, t_end)
    PathResult(status, x, t_end, accuracy, st.accepted, st.rejected, st.factorizations,
        st.solves, nothing, reason, st.accepted + st.rejected, chk_t, chk_x)
end

Base.@nospecializeinfer function _emit_endpoint!(@nospecialize(sink), k::Int, st::TrackState, status::Symbol, accuracy::Float64,
        @nospecialize(s::Union{Nothing,Vector{Float64}} = nothing),
        @nospecialize(opts::Union{Nothing,TrackerOptions} = nothing),
        τ::Float64 = NO_POLE)
    x = _endpoint_copy!(sink, k, st.x)
    res = if status === :success || s === nothing || opts === nothing
        PathResult(status, x, 1.0, accuracy, st.accepted, st.rejected, st.factorizations,
            st.solves, nothing, _default_exit_reason(status), st.accepted + st.rejected, NaN, nothing)
    else
        _batch_path_result(st, status, x, accuracy, s::Vector{Float64}, opts::TrackerOptions, τ)
    end
    _emit_done!(sink, k, res)
end

# Only pass the two chord bounds through the dynamic tracker dispatch.
Base.@nospecializeinfer @noinline function _retire_at_end!(W::BatchWorkspace, @nospecialize(T_sc::Tracker), @nospecialize(sink),
        ca::Float64, cb::Float64, sid::Int)
    slot = W.slots[sid]
    st = slot.st
    set_active_path!(T_sc.homotopy, slot.path_idx)
    set_segment!(T_sc.seg, T_sc.homotopy, ca, cb)
    T_sc.rung[] = F64
    copyto!(T_sc.M, slot.M)
    copyto!(T_sc.w, slot.w)
    status, accuracy = refine_endpoint!(T_sc, st.x, st)
    τ = slot.τ
    k = _release_batch_slot!(W, sid)
    _emit_endpoint!(sink, k, st, status, accuracy, T_sc.s, T_sc.options, τ)
    nothing
end

Base.@nospecializeinfer @noinline function _retire_early!(W::BatchWorkspace, @nospecialize(T_sc::Tracker), @nospecialize(sink),
        cfg::BatchCfg, sid::Int, tag::Symbol)
    slot = W.slots[sid]
    st = slot.st
    H = T_sc.homotopy
    if tag === :pause
        _restore_scalar_tracker!(T_sc, slot, H, cfg.ca, cfg.cb; rung = F64)
        _retire_result!(W, sink, sid, copy_track_state(st))
    elseif tag === :handoff_start_clock
        _restore_scalar_tracker!(T_sc, slot, H, cfg.ca, cfg.cb; rung = F64)
        res = _resume_drive!(T_sc, copy_track_state(st), cfg.limit, cfg.pause,
            cfg.blowup_σ, cfg.blowup_thresh, cfg.dd_limit)
        _retire_result!(W, sink, sid, res)
    else
        copyto!(T_sc.Δx, slot.Δx)
        res = _batch_path_result(st, tag, copy(st.x), weighted_norm(slot.Δx, slot.w),
            cfg.s, cfg.opts, slot.τ)
        _retire_result!(W, sink, sid, res)
    end
end

Base.@nospecializeinfer @noinline function _handoff_init_failed!(W::BatchWorkspace, @nospecialize(T_sc::Tracker), @nospecialize(sink),
        cfg::BatchCfg, sid::Int)
    slot = W.slots[sid]
    set_active_path!(T_sc.homotopy, slot.path_idx)
    set_segment!(T_sc.seg, T_sc.homotopy, cfg.ca, cfg.cb)
    res = track_line(T_sc, slot.st.x, cfg.limit, cfg.pause, cfg.blowup_σ, cfg.blowup_thresh, cfg.dd_limit)
    _retire_result!(W, sink, sid, res)
end

Base.@nospecializeinfer @noinline function _handoff_stalled!(W::BatchWorkspace, @nospecialize(T_sc::Tracker), @nospecialize(sink),
        cfg::BatchCfg, sid::Int, escalate_to_dd_res::Bool)
    slot = W.slots[sid]
    st = slot.st
    H = T_sc.homotopy
    _restore_scalar_tracker!(T_sc, slot, H, cfg.ca, cfg.cb; rung = F64)
    st_copy = copy_track_state(st, slot.h)
    st_copy.β_eff = cfg.opts.β_τ
    if escalate_to_dd_res
        T_sc.rung[] = F64_DD_RESIDUAL
        st_copy.last_change = st_copy.accepted
        st_copy.clean_steps = 0
        st_copy.rejected += 1
        st_copy.successes = 0
        st_copy.failures = 0
    else
        st_copy.rejected += 1
        st_copy.successes = 0
        st_copy.failures = 0
        st_copy.last_change = st_copy.accepted
        st_copy.clean_steps = 0
        T_sc.rung[] = DOUBLE_DOUBLE
        D = dd_buffer(T_sc)
        D.x .= st_copy.x
        if !(extended_newton_update!(T_sc, D, D.x, st_copy.r, st_copy) &&
                taylor_coefficients!(T_sc, D.x, st_copy.r, st_copy))
            res = _batch_path_result(st_copy, :terminated_nonfinite, st_copy.x,
                weighted_norm(T_sc.Δx, T_sc.w), cfg.s, cfg.opts, slot.τ)
            _retire_result!(W, sink, sid, res)
            return
        end
    end
    res = _resume_drive!(T_sc, st_copy, cfg.limit, cfg.pause, cfg.blowup_σ, cfg.blowup_thresh, cfg.dd_limit)
    _retire_result!(W, sink, sid, res)
end

Base.@nospecializeinfer @noinline function _handoff_tau_collapse!(W::BatchWorkspace, @nospecialize(T_sc::Tracker), @nospecialize(sink),
        cfg::BatchCfg, sid::Int)
    slot = W.slots[sid]
    st = slot.st
    H = T_sc.homotopy
    _restore_scalar_tracker!(T_sc, slot, H, cfg.ca, cfg.cb; rung = F64)
    st_copy = copy_track_state(st)
    if _probe_tau_dd!(T_sc, st_copy.x, st_copy.r, st_copy)
        res = _resume_drive!(T_sc, st_copy, cfg.limit, cfg.pause, cfg.blowup_σ, cfg.blowup_thresh, cfg.dd_limit)
        _retire_result!(W, sink, sid, res)
        return true
    end
    st.tau_refresh_skip = st_copy.tau_refresh_skip
    st.tau_refresh_backoff = st_copy.tau_refresh_backoff
    false
end

Base.@nospecializeinfer @noinline function _handoff_polish!(W::BatchWorkspace, @nospecialize(T_sc::Tracker), @nospecialize(sink),
        cfg::BatchCfg, sid::Int, w::Int, nrm::Float64, iters::Int, Θ::Float64)
    slot = W.slots[sid]
    st = slot.st
    H = T_sc.homotopy
    opts = cfg.opts
    n = W.n
    m_eq = W.m
    _restore_scalar_tracker!(T_sc, slot, H, cfg.ca, cfg.cb; rung = F64)
    copyto!(T_sc.x̂, slot.x̂)
    raw_U = reinterpret(reshape, Float64, W.U8)
    raw_u = reinterpret(reshape, Float64, W.u8)
    wi = BATCH_W + w
    @inbounds for j = 1:n, i = 1:m_eq
        T_sc.U[i, j] = ComplexF64(raw_U[w, i, j], raw_U[wi, i, j])
    end
    @inbounds for i = 1:m_eq
        T_sc.u[i] = ComplexF64(raw_u[w, i], raw_u[wi, i])
    end
    if T_sc.LU.tag == LU_SPLIT && W.lu8.tag == BLU_SPLIT
        extract_lane!(T_sc.LU.split::SplitLU, W.lu8.split::BatchSplitLU{8}, w)
    elseif T_sc.LU.tag == LU_SCHUR && W.lu8.tag == BLU_SCHUR
        extract_lane!(T_sc.LU.schur::SchurLU, W.lu8.schur::BatchSchurLU{8}, w)
    elseif T_sc.LU.tag == LU_QR && W.lu8.tag == BLU_QR
        extract_lane!(T_sc.LU.qr::SplitQR, W.lu8.qr::BatchQR{8}, w)
    else
        factorize!(T_sc.LU, T_sc.U)
    end
    st_copy = copy_track_state(st)
    polish!(T_sc, slot.r′, nrm, st_copy; reuse_at = false)
    if slot.r′ == 0.0
        copyto!(st_copy.x, T_sc.x̂)
        st_copy.r = 0.0
        update_weights!(T_sc, st_copy.x)
        st_copy.accepted += 1
        status, accuracy = refine_endpoint!(T_sc, st_copy.x, st_copy)
        res = _batch_path_result(st_copy, status, st_copy.x, accuracy, cfg.s, cfg.opts, slot.τ)
        _retire_result!(W, sink, sid, res)
        return
    end
    if taylor_coefficients!(T_sc, T_sc.x̂, slot.r′, st_copy)
        copyto!(st_copy.x, T_sc.x̂)
        st_copy.r = slot.r′
        update_weights!(T_sc, st_copy.x)
        st_copy.accepted += 1
        st_copy.successes += 1
        st_copy.stalls = 0
        st_copy.failures = 0
        apply_f64_step_growth!(st_copy, iters, Θ, opts)
    else
        st_copy.rejected += 1
        st_copy.failures += 1
        st_copy.successes = 0
        st_copy.Δt = slot.h * 0.5
    end
    res = _resume_drive!(T_sc, st_copy, cfg.limit, cfg.pause, cfg.blowup_σ, cfg.blowup_thresh, cfg.dd_limit)
    _retire_result!(W, sink, sid, res)
end

Base.@nospecializeinfer function _enqueue_or_retire!(W::BatchWorkspace, @nospecialize(T_sc), @nospecialize(sink),
        cfg::BatchCfg, sid::Int)
    slot = W.slots[sid]
    st = slot.st
    opts = cfg.opts
    if cfg.blowup_σ !== nothing && st.r > 0.0 &&
            _batch_hit_diverging_blowup(slot, st.x, st.r, cfg.blowup_σ, cfg.blowup_thresh)
        Base.inferencebarrier(_retire_early!)(W, T_sc, sink, cfg, sid, :pause)
        return
    end
    # A batch lane is still on Float64. Each attempt costs one unit. Match
    # drive_line's exception for a paused endgame close to the target.
    steps = st.accepted + st.rejected
    if steps ≥ cfg.limit || (steps ≥ opts.max_cost_units &&
            (cfg.dd_limit ≥ opts.max_dd_steps || st.r > 1e-12))
        Base.inferencebarrier(_retire_early!)(W, T_sc, sink, cfg, sid, cfg.pause ? :pause : :max_steps)
        return
    end
    Δs = opts.trust_region ? min(st.Δt, st.β_eff * slot.τ) : st.Δt
    if Δs < 4.0 * eps() * st.r && st.r > 0.5 && cfg.ca == 1.0 &&
            homotopy_is_linear_t(T_sc.homotopy)
        Base.inferencebarrier(_retire_early!)(W, T_sc, sink, cfg, sid, :handoff_start_clock)
        return
    end
    if !(Δs >= max(opts.min_step, 4.0 * eps() * st.r))
        Base.inferencebarrier(_retire_early!)(W, T_sc, sink, cfg, sid, :step_size_too_small)
        return
    end
    r′ = max(0.0, st.r - Δs)
    h = st.r - r′
    slot.r′ = r′
    slot.h = h
    slot.iters = 0
    slot.prev_nrm = Inf
    slot.last_nrm = NaN
    slot.last_Θ = NaN
    _batch_predict!(slot, opts, h)
    push!(W.q_iter1, sid)
    nothing
end

function _accept_slot!(slot::BatchSlot, opts::TrackerOptions, s::Vector{Float64})
    st = slot.st
    copyto!(st.x, slot.x̂)
    st.r = slot.r′
    _batch_update_weights!(slot, opts, s)
    st.accepted += 1
    st.successes += 1
    st.stalls = 0
    st.failures = 0
    apply_f64_step_growth!(st, slot.conv_iters, slot.conv_Θ, opts)
    nothing
end

Base.@nospecializeinfer function _handle_rejected!(W::BatchWorkspace, @nospecialize(T_sc), @nospecialize(sink),
        cfg::BatchCfg, sid::Int, nrm::Float64, Θ::Float64, singular::Bool = false)
    slot = W.slots[sid]
    st = slot.st
    opts = cfg.opts
    noise = nrm ≤ opts.stall_factor * opts.newton_tol && Θ ≥ NOISE_CONTRACTION
    stalled = noise || st.failures + 1 ≥ opts.stall_rejections
    if stalled && opts.residual === :adaptive
        Base.inferencebarrier(_handoff_stalled!)(W, T_sc, sink, cfg, sid, !(singular && cfg.max_level > 0))
    elseif stalled && cfg.max_level > 0 && (st.accepted > st.last_change || singular)
        Base.inferencebarrier(_handoff_stalled!)(W, T_sc, sink, cfg, sid, false)
    elseif noise && cfg.max_level == 0 && (st.stalls += 1) ≥ opts.accuracy_stalls
        st.clean_steps = 0
        st.rejected += 1
        Base.inferencebarrier(_retire_early!)(W, T_sc, sink, cfg, sid, :accuracy_limit)
    else
        pole_capped = opts.trust_region && st.β_eff * slot.τ ≤ st.Δt * 1.01
        st.clean_steps = 0
        st.rejected += 1
        st.failures += 1
        st.successes = 0
        if pole_capped
            st.β_eff = max(0.5 * opts.β_τ, st.β_eff * 0.8)
        end
        st.Δt = slot.h * 0.5
        _enqueue_or_retire!(W, T_sc, sink, cfg, sid)
    end
    nothing
end

# Run the Taylor passes (k=1,2,3) + 3× `batch_ldiv!` directly on `W.lu8`.
function _run_immediate_taylor!(W::_BatchBuffers,
        ca::Float64, cb::Float64, is_chord::Bool, is_init::Bool)
    n = W.n
    H = W.homotopy
    lu8 = W.lu8
    u8, Δx8 = W.u8, W.Δx8
    tx1_d, tx2_d, tx3_d = W.tx1.data, W.tx2.data, W.tx3.data
    raw_tx1 = reinterpret(reshape, Float64, tx1_d)
    raw_tx2 = reinterpret(reshape, Float64, tx2_d)
    raw_tx3 = reinterpret(reshape, Float64, tx3_d)
    raw_dx  = reinterpret(reshape, Float64, Δx8)
    slots = W.slots
    batch_ids = W.batch_ids
    lanes = W.conv_lanes
    r_buf = W.r_buf

    # The linear parameter interpreter reads only row k on incremental pass k.
    # Curved parameter homotopies populate all 4 rows of `W.tp_arc` per lane directly.
    is_curved_param = _is_curved_param(H)
    incremental_rows = _is_param_homotopy(H) && W.F_int isa ModelKit.InterpretedSystem
    first_slot = slots[batch_ids[lanes[1]]]
    if incremental_rows && !is_curved_param && length(lanes) == _width(W)
        # The Newton evaluation already packed the same parameters for all lanes.
        @inbounds for j in eachindex(W.p8)
            W.tp_lin.data[1, j] = W.p8[j]
        end
    else
        fill!(r_buf, is_init ? 1.0 : first_slot.r′)
        @inbounds for w in lanes
            r_buf[w] = is_init ? 1.0 : slots[batch_ids[w]].r′
        end
        pack_batch_homotopy!(W, H, ca, cb, is_chord, true)
    end

    # Lanes are sorted. Pad only missing lanes with the first valid point.
    d = W.scale_d
    next = 1
    @inbounds for w = 1:_width(W)
        active = next <= length(lanes) && lanes[next] == w
        slot = active ? slots[batch_ids[w]] : first_slot
        next += active
        src0 = is_init ? slot.st.x : slot.x̂
        wi = _width(W) + w
        for i = 1:n
            z = src0[i]
            di = d === nothing ? 1.0 : d[i]
            zr, zi = di * real(z), di * imag(z)
            raw_tx1[w, 1, i] = zr; raw_tx1[wi, 1, i] = zi
            if !incremental_rows
                raw_tx2[w, 1, i] = zr; raw_tx2[wi, 1, i] = zi
                raw_tx3[w, 1, i] = zr; raw_tx3[wi, 1, i] = zi
            end
        end
    end

    dy1, dy2 = W.dy1, W.dy2
    # k = 1
    batch_taylor!(W, H, Val(1), W.tx1)
    _scale_u!(W)
    batch_ldiv!(Δx8, lu8, u8)
    @inbounds for i = 1:n
        v = -Δx8[i]
        dy1[i] = v
        vs = d === nothing ? v : d[i] * v
        tx2_d[2, i] = vs
        incremental_rows || (tx3_d[2, i] = vs)
    end
    # k = 2
    batch_taylor!(W, H, Val(2), W.tx2; incremental = true)
    _scale_u!(W)
    batch_ldiv!(Δx8, lu8, u8)
    @inbounds for i = 1:n
        v = -Δx8[i]
        dy2[i] = v
        tx3_d[3, i] = d === nothing ? v : d[i] * v
    end
    # k = 3
    batch_taylor!(W, H, Val(3), W.tx3; incremental = true)
    _scale_u!(W)
    batch_ldiv!(Δx8, lu8, u8)

    raw_dy1 = reinterpret(reshape, Float64, dy1)
    raw_dy2 = reinterpret(reshape, Float64, dy2)
    ok_mask = 0
    @inbounds for (idx, w) in enumerate(lanes)
        slot = slots[batch_ids[w]]
        slot.st.solves += 3
        wi = _width(W) + w
        fin = true
        for i = 1:n
            if !(isfinite(raw_dy1[w, i]) && isfinite(raw_dy1[wi, i]) &&
                 isfinite(raw_dy2[w, i]) && isfinite(raw_dy2[wi, i]) &&
                 isfinite(raw_dx[w, i])  && isfinite(raw_dx[wi, i]))
                fin = false
                break
            end
        end
        if fin
            src0 = is_init ? slot.st.x : slot.x̂
            tx = slot.tx
            for i = 1:n
                tx[1, i] = src0[i]
                tx[2, i] = ComplexF64(raw_dy1[w, i], raw_dy1[wi, i])
                tx[3, i] = ComplexF64(raw_dy2[w, i], raw_dy2[wi, i])
                tx[4, i] = ComplexF64(-raw_dx[w, i], -raw_dx[wi, i])
            end
            ok_mask |= 1 << (idx - 1)
        end
    end
    ok_mask
end

@inline function _decoupled_solve_lane!(slot::BatchSlot, raw_u, w::Int, m_eq::Int)
    wi = size(raw_u, 1) ÷ 2 + w
    su, sx = slot.u, slot.ẋ
    # A queued dense lane already has split real and imaginary values.
    # Load them straight into the scalar solve workspace.
    F = slot.lu.split
    if F !== nothing && !F.use_lapack
        @inbounds for i = 1:m_eq
            F.xre[i] = raw_u[w, i]
            F.xim[i] = raw_u[wi, i]
        end
        _ldiv_split_in_place!(F)
        @inbounds for i = 1:m_eq
            sx[i] = ComplexF64(F.xre[i], F.xim[i])
        end
    else
        @inbounds for i = 1:m_eq
            su[i] = ComplexF64(raw_u[w, i], raw_u[wi, i])
        end
        LinearAlgebra.ldiv!(sx, slot.lu, su)
    end
    slot.st.solves += 1
    sx
end

@inline function _decoupled_taylor_step!(W::_BatchBuffers, ::Val{K}, tx_k,
        raw_dy, raw_dst, raw_dst2, m::Int, copy_dst2::Bool) where {K}
    batch_taylor!(W, W.homotopy, Val(K), tx_k; incremental = (K > 1))
    _scale_u!(W)
    raw_u = reinterpret(reshape, Float64, W.u8)
    slots, batch_ids, d = W.slots, W.batch_ids, W.scale_d
    m_eq, n = W.m, W.n
    row = K + 1
    @inbounds for w = 1:m
        sx = _decoupled_solve_lane!(slots[batch_ids[w]], raw_u, w, m_eq)
        wi = _width(W) + w
        for i = 1:n
            v = -sx[i]
            vr, vi = real(v), imag(v)
            raw_dy[w, i] = vr; raw_dy[wi, i] = vi
            di = d === nothing ? 1.0 : d[i]
            vsr, vsi = di * vr, di * vi
            raw_dst[w, row, i] = vsr; raw_dst[wi, row, i] = vsi
            if copy_dst2
                raw_dst2[w, row, i] = vsr; raw_dst2[wi, row, i] = vsi
            end
        end
    end
    @inbounds for w = (m + 1):_width(W)
        wi = _width(W) + w
        for i = 1:n
            raw_dst[w, row, i] = raw_dst[1, row, i]
            raw_dst[wi, row, i] = raw_dst[_width(W) + 1, row, i]
            if copy_dst2
                raw_dst2[w, row, i] = raw_dst2[1, row, i]
                raw_dst2[wi, row, i] = raw_dst2[_width(W) + 1, row, i]
            end
        end
    end
    nothing
end

# Run decoupled Taylor passes with scalar solves on each slot.
function _run_decoupled_taylor!(W::_BatchBuffers,
        m::Int, ca::Float64, cb::Float64, is_chord::Bool)
    m_eq, n = W.m, W.n
    H = W.homotopy
    raw_u = reinterpret(reshape, Float64, W.u8)
    raw_tx1 = reinterpret(reshape, Float64, W.tx1.data)
    raw_tx2 = reinterpret(reshape, Float64, W.tx2.data)
    raw_tx3 = reinterpret(reshape, Float64, W.tx3.data)
    raw_dy1 = reinterpret(reshape, Float64, W.dy1)
    raw_dy2 = reinterpret(reshape, Float64, W.dy2)
    slots, batch_ids, r_buf, d = W.slots, W.batch_ids, W.r_buf, W.scale_d
    incremental_rows = _is_param_homotopy(H) && W.F_int isa ModelKit.InterpretedSystem

    @inbounds for w = 1:_width(W)
        r_buf[w] = slots[batch_ids[w ≤ m ? w : 1]].r′
    end
    pack_batch_homotopy!(W, H, ca, cb, is_chord, true)

    @inbounds for w = 1:_width(W)
        src = slots[batch_ids[w ≤ m ? w : 1]].x̂
        wi = _width(W) + w
        for i = 1:n
            z = src[i]
            di = d === nothing ? 1.0 : d[i]
            zr, zi = di * real(z), di * imag(z)
            raw_tx1[w, 1, i] = zr; raw_tx1[wi, 1, i] = zi
            if !incremental_rows
                raw_tx2[w, 1, i] = zr; raw_tx2[wi, 1, i] = zi
                raw_tx3[w, 1, i] = zr; raw_tx3[wi, 1, i] = zi
            end
        end
    end

    _decoupled_taylor_step!(W, Val(1), W.tx1, raw_dy1, raw_tx2, raw_tx3, m, !incremental_rows)
    _decoupled_taylor_step!(W, Val(2), W.tx2, raw_dy2, raw_tx3, raw_tx3, m, false)

    batch_taylor!(W, H, Val(3), W.tx3; incremental = true)
    _scale_u!(W)
    ok_mask = 0
    @inbounds for w = 1:m
        slot = slots[batch_ids[w]]
        sx = _decoupled_solve_lane!(slot, raw_u, w, m_eq)
        wi = _width(W) + w
        fin = true
        for i = 1:n
            if !(isfinite(raw_dy1[w, i]) && isfinite(raw_dy1[wi, i]) &&
                 isfinite(raw_dy2[w, i]) && isfinite(raw_dy2[wi, i]) &&
                 isfinite(sx[i]))
                fin = false
                break
            end
        end
        if fin
            tx = slot.tx
            x̂ = slot.x̂
            for i = 1:n
                tx[1, i] = x̂[i]
                tx[2, i] = ComplexF64(raw_dy1[w, i], raw_dy1[wi, i])
                tx[3, i] = ComplexF64(raw_dy2[w, i], raw_dy2[wi, i])
                tx[4, i] = -sx[i]
            end
            ok_mask |= 1 << (w - 1)
        end
    end
    ok_mask
end

Base.@nospecializeinfer @inline function _batch_check_tau_collapse!(W::BatchWorkspace, @nospecialize(T_sc),
        @nospecialize(sink), cfg::BatchCfg, sid::Int)::Bool
    opts = cfg.opts
    slot = W.slots[sid]
    st = slot.st
    if opts.trust_region && cfg.max_level ≥ 1 && st.r > 0.0
        t_prog = 1.0 - st.r
        t_end_min = t_prog > 0.0 ? min(t_prog, st.r) : st.r
        if slot.τ < 1e-6 * min(st.Δt, st.r) || slot.τ < 1e-6 * t_end_min
            if st.tau_refresh_skip > 0
                st.tau_refresh_skip -= 1
            elseif Base.inferencebarrier(_handoff_tau_collapse!)(W, T_sc, sink, cfg, sid)::Bool
                return true
            end
        end
    end
    false
end

Base.@nospecializeinfer @inline function _batch_accept_and_advance!(W::BatchWorkspace, @nospecialize(T_sc),
        @nospecialize(sink), cfg::BatchCfg, sid::Int)
    opts = cfg.opts
    slot = W.slots[sid]
    _accept_slot!(slot, opts, cfg.s)
    slot.τ = opts.trust_region ? pole_distance(slot.tx, slot.w) : NO_POLE
    _batch_record_step_chk!(slot, opts)
    _batch_check_tau_collapse!(W, T_sc, sink, cfg, sid) ||
        _enqueue_or_retire!(W, T_sc, sink, cfg, sid)
    nothing
end

# Read one lane directly into the scalar factorization. The block solver
# reads its blocks directly and can still access the full matrix on fallback.
struct _JacobianLane{T} <: AbstractMatrix{ComplexF64}
    data::T
    lane::Int
end
Base.size(A::_JacobianLane) = (size(A.data, 2), size(A.data, 3))
Base.@propagate_inbounds function Base.getindex(A::_JacobianLane, i::Int, j::Int)
    ComplexF64(A.data[A.lane, i, j], A.data[A.lane + BATCH_W, i, j])
end

@inline _slot_factors(W::BatchWorkspace) = W.lu8.tag == BLU_SLOT
@inline _slot_factors(::_ArcBatch) = false

# The first Newton iteration always refreshes a slot's factors. A second
# iteration may reuse them even if the scheduler moved the slot to another lane.
@noinline function _slot_newton!(W::BatchWorkspace, opts::TrackerOptions, m::Int, init::Bool)
    slots, ids, ok = W.slots, W.batch_ids, W.lu8.nonsingular
    chord = 0
    if !init && opts.polish_cond == Inf
        @inbounds for w = 1:m
            slot = slots[ids[w]]
            if _try_chord(opts, W.n, slot.iters, slot.prev_nrm)
                chord |= 1 << (w - 1)
            end
        end
    end

    # Mixed batches need the Jacobian anyway. If all lanes can reuse LU,
    # delay Jacobian evaluation until a correction fails the contraction test.
    have_jac = chord != (1 << m) - 1
    if have_jac
        batch_eval_and_jac!(W, W.homotopy)
        _scale_u_and_U!(W)
    else
        ModelKit.evaluate!(W.u8, W.F_int, W.x8, W.p8)
        _scale_u!(W)
    end
    raw_u = reinterpret(reshape, Float64, W.u8)
    raw_U = reinterpret(reshape, Float64, W.U8)
    raw_dx = reinterpret(reshape, Float64, W.Δx8)
    @inbounds for w = 1:m
        slot = slots[ids[w]]
        reuse = !iszero(chord & (1 << (w - 1)))
        if reuse
            dx = _decoupled_solve_lane!(slot, raw_u, w, W.m)
            reuse = _accept_chord(opts, weighted_norm(dx, slot.w), slot.prev_nrm)
        end
        if !reuse
            if !have_jac
                batch_eval_and_jac!(W, W.homotopy)
                _scale_u_and_U!(W)
                have_jac = true
            end
            factorize!(slot.lu, _JacobianLane(raw_U, w))
            slot.st.factorizations += 1
            ok[w] = LinearAlgebra.issuccess(slot.lu)
            ok[w] || continue
            _decoupled_solve_lane!(slot, raw_u, w, W.m)
        else
            ok[w] = true
        end
        for i = 1:W.n
            raw_dx[w, i], raw_dx[w + BATCH_W, i] = reim(slot.ẋ[i])
        end
    end
    nothing
end

@inline function _batch_newton_solve!(A::_BatchBuffers, opts, m, init)
    _slot_factors(A) && return _slot_newton!(A, opts, m, init)
    _evaluate_factor!(A, opts)
    batch_ldiv!(A.Δx8, A.lu8, A.u8)
    nothing
end

Base.@nospecializeinfer function _fire_init!(W::BatchWorkspace, @nospecialize(T_sc), @nospecialize(sink),
        cfg::BatchCfg, m::Int)
    opts = cfg.opts
    slots = W.slots
    batch_ids = W.batch_ids
    conv_lanes = W.conv_lanes
    lu8 = W.lu8
    n = W.n

    @inbounds for w = 1:m
        batch_ids[w] = pop!(W.q_init)
    end
    fill!(W.r_buf, 1.0)
    _pack_batch_x!(W, m, false)
    pack_batch_homotopy!(W, W.homotopy, cfg.ca, cfg.cb, cfg.is_chord, false)
    _batch_newton_solve!(W, opts, m, true)

    raw_dx = reinterpret(reshape, Float64, W.Δx8)
    empty!(conv_lanes)
    @inbounds for w = 1:m
        sid = batch_ids[w]
        slot = slots[sid]
        _slot_factors(W) || (slot.st.factorizations += 1)
        ok = lu8.nonsingular[w]
        if ok
            _slot_factors(W) || (slot.st.solves += 1)
            wi = BATCH_W + w
            for i = 1:n
                dr, di = raw_dx[w, i], raw_dx[wi, i]
                if !(isfinite(dr) && isfinite(di))
                    ok = false
                    break
                end
            end
        end
        if ok
            push!(conv_lanes, w)
        elseif cfg.max_level > 0 && all(isfinite, slot.st.x)
            Base.inferencebarrier(_handoff_init_failed!)(W, T_sc, sink, cfg, sid)
        else
            res = PathResult(:terminated_nonfinite, copy(slot.st.x), 0.0, NaN,
                0, 0, slot.st.factorizations, slot.st.solves)
            _retire_result!(W, sink, sid, res)
        end
    end
    isempty(conv_lanes) && return
    ok_mask = if _slot_factors(W)
        # Compact successful lanes before Taylor evaluation. A failed
        # initialization must never supply a factor to a predictor solve.
        for (idx, w) in enumerate(conv_lanes)
            batch_ids[idx] = batch_ids[w]
            conv_lanes[idx] = idx
            slot = slots[batch_ids[idx]]
            copyto!(slot.x̂, slot.st.x)
            slot.r′ = 1.0
        end
        _run_decoupled_taylor!(W, length(conv_lanes), cfg.ca, cfg.cb, cfg.is_chord)
    else
        _run_immediate_taylor!(W, cfg.ca, cfg.cb, cfg.is_chord, true)
    end
    for (idx, w) in enumerate(conv_lanes)
        sid = batch_ids[w]
        slot = slots[sid]
        if (ok_mask & (1 << (idx - 1))) != 0
            _batch_update_weights!(slot, opts, cfg.s)
            slot.τ = opts.trust_region ? pole_distance(slot.tx, slot.w) : NO_POLE
            _batch_record_init_chk!(slot, opts)
            _batch_check_tau_collapse!(W, T_sc, sink, cfg, sid) ||
                _enqueue_or_retire!(W, T_sc, sink, cfg, sid)
        elseif cfg.max_level > 0 && all(isfinite, slot.st.x)
            Base.inferencebarrier(_handoff_init_failed!)(W, T_sc, sink, cfg, sid)
        else
            res = PathResult(:terminated_nonfinite, copy(slot.st.x), 0.0, NaN,
                0, 0, slot.st.factorizations, slot.st.solves)
            _retire_result!(W, sink, sid, res)
        end
    end
    nothing
end

@inline function _batch_overdet_consistent(W::BatchWorkspace, w::Int,
        wt::Vector{Float64}, nrm::Float64, tol::Float64)
    W.m == W.n && return true
    lu8 = W.lu8
    lu8.tag == BLU_QR || return true
    ores = (lu8.qr::BatchQR{8}).orth_res[w]
    ores == 0.0 && return true
    min_w = Inf
    @inbounds for j = 1:W.n
        wj = wt[j]
        wj < min_w && (min_w = wj)
    end
    ores ≤ 1e-12 * min_w && return true
    raw_U = reinterpret(reshape, Float64, W.U8)
    raw_u = reinterpret(reshape, Float64, W.u8)
    wi = BATCH_W + w
    r_eq = 0.0
    @inbounds for i = 1:W.m
        ai = hypot(raw_u[w, i], raw_u[wi, i])
        ai == 0.0 && continue
        s = 0.0
        for j = 1:W.n
            s += hypot(raw_U[w, i, j], raw_U[wi, i, j]) * wt[j]
        end
        if s > 0.0
            ri = ai / s
            ri > r_eq && (r_eq = ri)
        else
            return false
        end
    end
    r_eq ≤ max(1e-4, 64.0 * max(nrm, tol))
end

Base.@nospecializeinfer function _fire_newton!(A::_BatchBuffers, W::BatchWorkspace,
        @nospecialize(T_sc), @nospecialize(sink), cfg::BatchCfg, m::Int, is_draining::Bool)
    opts = cfg.opts
    slots = W.slots
    batch_ids = W.batch_ids
    conv_lanes = W.conv_lanes
    lu8 = A.lu8
    n = W.n

    @inbounds for w = 1:_width(A)
        W.r_buf[w] = slots[batch_ids[w ≤ m ? w : 1]].r′
    end
    _pack_batch_x!(A, m, true)
    pack_batch_homotopy!(A, A.homotopy, cfg.ca, cfg.cb, cfg.is_chord, false)
    _batch_newton_solve!(A, opts, m, false)

    raw_dx = reinterpret(reshape, Float64, A.Δx8)
    empty!(conv_lanes)
    ntol = opts.newton_tol
    sqrt_ntol = sqrt(ntol)
    max_c = opts.max_contraction
    max_k = opts.max_newton
    check_polish = opts.polish_cond < Inf
    forcing = cfg.forcing

    for w = 1:m
        sid = batch_ids[w]
        slot = slots[sid]
        st = slot.st
        _slot_factors(A) || (st.factorizations += 1)
        k = slot.iters + 1
        slot.iters = k

        if !lu8.nonsingular[w]
            _handle_rejected!(W, T_sc, sink, cfg, sid, slot.last_nrm, slot.last_Θ, true)
            continue
        end
        _slot_factors(A) || (st.solves += 1)

        wi = _width(A) + w
        x̂, Δx, wt = slot.x̂, slot.Δx, slot.w
        nrm2 = 0.0
        fin = true
        @inbounds for i = 1:n
            dr, di = raw_dx[w, i], raw_dx[wi, i]
            if !(isfinite(dr) && isfinite(di))
                fin = false
                break
            end
            dz = ComplexF64(dr, di)
            Δx[i] = dz
            x̂[i] -= dz
            wti = wt[i]
            sr, si = dr / wti, di / wti
            nrm2 = max(nrm2, muladd(sr, sr, si * si))
        end
        if !fin
            _handle_rejected!(W, T_sc, sink, cfg, sid, slot.last_nrm, slot.last_Θ)
            continue
        end
        nrm = (0x1p-996 <= nrm2 < 0x1p996) ? sqrt(nrm2) : _weighted_norm_safe(Δx, wt)
        if !isfinite(nrm)
            _handle_rejected!(W, T_sc, sink, cfg, sid, nrm, NaN)
            continue
        end
        Θ = NaN
        conv = nrm ≤ ntol
        rejected = false
        if !conv && k > 1
            Θ = nrm / slot.prev_nrm
            if !(Θ < max_c)
                rejected = true
            elseif Θ / (1.0 - Θ) * nrm ≤ ntol
                conv = true
            elseif forcing && k == 2 && slot.r′ > 0.0 && Θ ≤ 0.03125 &&
                    Θ / (1.0 - Θ) * nrm ≤ min(slot.prev_nrm * 1e-3, sqrt_ntol)
                conv = true
            end
        end

        if conv && !_batch_overdet_consistent(W, w, wt, nrm, ntol)
            conv = false
            rejected = true
        end

        if conv
            if check_polish
                if _batch_needs_polish(W.U8, W.u8, w, wt, nrm, opts.polish_cond)
                    Base.inferencebarrier(_handoff_polish!)(W, T_sc, sink, cfg, sid, w, nrm, k, Θ)
                    continue
                end
            end
            if slot.r′ == 0.0
                copyto!(st.x, x̂)
                st.r = 0.0
                st.accepted += 1
                _batch_update_weights!(slot, opts, cfg.s)
                _retire_at_end!(W, T_sc, sink, cfg.ca, cfg.cb, sid)
            else
                slot.last_nrm = nrm
                slot.conv_iters = k
                slot.conv_Θ = Θ
                push!(conv_lanes, w)
            end
        elseif rejected || k ≥ max_k
            _handle_rejected!(W, T_sc, sink, cfg, sid, nrm, Θ)
        else
            slot.prev_nrm = nrm
            slot.last_nrm = nrm
            slot.last_Θ = Θ
            push!(W.q_iter2, sid)
        end
    end

    isempty(conv_lanes) && return
    use_immediate = length(conv_lanes) ≥ W.immediate_thresh ||
        (is_draining && isempty(W.q_taylor) && length(conv_lanes) == m)
    if _slot_factors(A)
        for w in conv_lanes
            push!(W.q_taylor, batch_ids[w])
        end
    elseif use_immediate
        ok_mask = _run_immediate_taylor!(A, cfg.ca, cfg.cb, cfg.is_chord, false)
        for (idx, w) in enumerate(conv_lanes)
            sid = batch_ids[w]
            slot = slots[sid]
            if (ok_mask & (1 << (idx - 1))) != 0
                _batch_accept_and_advance!(W, T_sc, sink, cfg, sid)
            else
                _handle_rejected!(W, T_sc, sink, cfg, sid, slot.last_nrm, slot.last_Θ)
            end
        end
    else
        for w in conv_lanes
            sid = batch_ids[w]
            extract_lane!(slots[sid].lu, lu8, w)
            push!(W.q_taylor, sid)
        end
    end
    nothing
end

Base.@nospecializeinfer function _fire_taylor!(W::BatchWorkspace, @nospecialize(T_sc), @nospecialize(sink),
        cfg::BatchCfg, m::Int)
    slots = W.slots
    batch_ids = W.batch_ids
    @inbounds for w = 1:m
        batch_ids[w] = pop!(W.q_taylor)
    end
    ok_mask = _run_decoupled_taylor!(_batch_buffers(W, m, cfg.opts), m, cfg.ca, cfg.cb, cfg.is_chord)
    for w = 1:m
        sid = batch_ids[w]
        slot = slots[sid]
        if (ok_mask & (1 << (w - 1))) != 0
            _batch_accept_and_advance!(W, T_sc, sink, cfg, sid)
        else
            _handle_rejected!(W, T_sc, sink, cfg, sid, slot.last_nrm, slot.last_Θ)
        end
    end
    nothing
end

# Core unified 8-wide batch driver over a chunk of start vectors `starts[idx_range[p]]`.
Base.@nospecializeinfer function batch_track_chunk!(W::BatchWorkspace, @nospecialize(T_sc), @nospecialize(sink),
        @nospecialize(starts::AbstractVector), @nospecialize(idx_range::AbstractVector{Int}),
        from::Float64, to::Float64, limit::Int, pause::Bool,
        @nospecialize(blowup_σ::Union{Nothing,Vector{Float64}} = nothing),
        blowup_thresh::Float64 = Inf,
        dd_limit::Int = T_sc.options.max_dd_steps)
    opts = T_sc.options::TrackerOptions
    s = T_sc.s::Vector{Float64}
    forcing = T_sc.boundary_forcing::Bool
    opts.floor === :start_set && all(iszero, s) &&
        throw(ArgumentError("floor = :start_set needs set_scale!(tracker, starts)"))

    is_chord = !(from == 1.0 && to == 0.0)
    set_batch_chord!(W, W.homotopy, from, to, is_chord)
    # The unscaled parameter Jacobian has fixed sparsity. All batch factorizations
    # read U8 without modifying it. Clear unassigned entries once per chunk.
    if _is_param_homotopy(W.homotopy) && W.F_int isa ModelKit.InterpretedSystem && W.scale_c === nothing
        fill!(W.U8, zero(ComplexVec8))
    end
    cfg = BatchCfg(opts, forcing, s, from, to, is_chord, limit,
        pause, MAX_LEVEL[opts.max_precision], blowup_σ, blowup_thresh, dd_limit)

    free_slots = W.free_slots
    q_init, q_iter1, q_iter2, q_taylor = W.q_init, W.q_iter1, W.q_iter2, W.q_taylor
    slots = W.slots
    batch_ids = W.batch_ids

    empty!(free_slots)
    for sid = BATCH_POOL:-1:1
        push!(free_slots, sid)
    end
    empty!(q_init); empty!(q_iter1); empty!(q_iter2); empty!(q_taylor)
    W.active = 0

    next_pos = 1
    total = length(idx_range)

    while true
        while !isempty(free_slots) && next_pos ≤ total
            sid = pop!(free_slots)
            k = idx_range[next_pos]
            next_pos += 1
            slot = slots[sid]
            slot.path_idx = k
            reset_track_state!(slot.st, starts[k], opts)
            fill!(slot.M, 0.0)
            fill!(slot.w, 1.0)
            slot.τ = NO_POLE
            push!(q_init, sid)
            W.active += 1
        end
        W.active == 0 && break
        draining = next_pos > total

        if length(q_init) ≥ BATCH_W
            _fire_init!(W, T_sc, sink, cfg, BATCH_W)
        elseif length(q_iter2) ≥ BATCH_W
            @inbounds for w = 1:BATCH_W; batch_ids[w] = pop!(q_iter2); end
            _fire_newton!(W, W, T_sc, sink, cfg, BATCH_W, draining)
        elseif length(q_iter1) ≥ BATCH_W
            @inbounds for w = 1:BATCH_W; batch_ids[w] = pop!(q_iter1); end
            _fire_newton!(W, W, T_sc, sink, cfg, BATCH_W, draining)
        elseif length(q_taylor) ≥ BATCH_W
            _fire_taylor!(W, T_sc, sink, cfg, BATCH_W)
        elseif !isempty(q_init)
            _fire_init!(W, T_sc, sink, cfg, length(q_init))
        elseif !isempty(q_iter2) || !isempty(q_iter1)
            m = 0
            while m < BATCH_W && !isempty(q_iter2)
                m += 1; batch_ids[m] = pop!(q_iter2)
            end
            while m < BATCH_W && !isempty(q_iter1)
                m += 1; batch_ids[m] = pop!(q_iter1)
            end
            _fire_newton!(_batch_buffers(W, m, opts), W, T_sc, sink, cfg, m, draining)
        else
            _fire_taylor!(W, T_sc, sink, cfg, length(q_taylor))
        end
    end
    nothing
end
