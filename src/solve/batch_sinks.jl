# Only the instruction sequences and read-only symbolic metadata can be shared. In
# particular, the Float64 Jacobian/residual and incremental Taylor tapes are writable.
function worker_system(F::InterpretedSystem)
    cache = ModelKit.TapeCache(ModelKit.interpreter(ComplexF64, F.eval_ComplexF64),
        ModelKit.interpreter(ComplexF64, F.jac_ComplexF64))
    worker = InterpretedSystem(F.system, cache)
    # Prepare certification sequences once serially before spawning workers; CertifyCache
    # forks private evaluation tapes from these immutable sequences.
    P = certification_system(F)
    worker.certification_system = P === F ? worker : P
    worker
end
worker_system(S::SquaredSystem) =
    SquaredSystem(worker_system(S.squared), worker_system(S.original), S.A, S.mode, S.basis)
has_worker_homotopy(H::ParameterHomotopy) = applicable(worker_system, H.F)
worker_homotopy(H::ParameterHomotopy) =
    ParameterHomotopy(worker_system(H.F), H.p, H.q; path = H.path, bend = H.bend[])

# One workspace per task, never indexed by threadid(). The join also propagates errors.
# Dynamic atomic work-stealing balances uneven path costs (singular / ill-conditioned /
# high-curvature paths) while each index writes strictly to its own output slot.
Base.@nospecializeinfer function each_path(@nospecialize(f), @nospecialize(work), n::Int)
    _blas_guard_enter!()
    try
        if length(work) == 1
            for i = 1:n
                f(work[1], i)
            end
            return nothing
        end
        next = Threads.Atomic{Int}(1)
        jobs = Task[]
        try
            for w in work
                task = Threads.@spawn :default begin
                    try
                        while true
                            i = Threads.atomic_add!(next, 1)
                            i > n && break
                            f(w, i)
                        end
                    catch
                        next[] = n + 1
                        rethrow()
                    end
                end
                push!(jobs, task)
            end
            foreach(wait, jobs)
        catch
            # An interrupt can land either on a worker or on the waiting task.
            # Stop assigning work and join every writer before reading its slots.
            next[] = n + 1
            failures = Any[]
            for job in jobs
                try
                    wait(job)
                catch err
                    err isa TaskFailedException || rethrow()
                    push!(failures, err)
                end
            end
            isempty(failures) || throw(CompositeException(failures))
            rethrow()
        end
    finally
        _blas_guard_exit!()
    end
    nothing
end

# Keep fixed SIMD chunk boundaries independent of the worker count.
Base.@nospecializeinfer each_chunk(@nospecialize(f), @nospecialize(work), nchunks::Int) = each_path(f, work, nchunks)

# Large chunks amortize the cost of draining the SIMD lanes. Split the
# last 16 chunks into smaller jobs so workers can share the remaining
# paths. Keep the boundaries independent of the number of workers.
@inline function _first_pass_chunks(n::Int)
    width = BATCH_CHUNK * clamp(n ÷ (16 * BATCH_CHUNK), 1, 6)
    large = max(0, n ÷ width - 16)
    tail = min(width, 2 * BATCH_CHUNK)
    count = large + cld(n - large * width, tail)
    (; n, width, large, tail, count)
end

@inline function _first_pass_range(chunks, c::Int)
    if c <= chunks.large
        return ((c - 1) * chunks.width + 1):(c * chunks.width)
    end
    offset = chunks.large * chunks.width + (c - chunks.large - 1) * chunks.tail
    (offset + 1):min(offset + chunks.tail, chunks.n)
end

# Concrete result sinks for `batch_track_chunk!` (avoid closure-type specialization)
struct FirstPassSink <: AbstractBatchSink
    records::Vector{PathRecord}
end

struct RetrackSink <: AbstractBatchSink
    records::Vector{PathRecord}
    stage::Int
end

struct ReverseCheckSink <: AbstractBatchSink
    check::Vector{PathRecord}
    starts::Any
    rtol::Float64
    σ::Vector{Float64}
    pinched::Union{Nothing,Vector{Union{Nothing,PathResult}}}
end
ReverseCheckSink(check, starts, rtol, σ) = ReverseCheckSink(check, starts, rtol, σ, nothing)

# Lossless snapshot of a paused `Tracker` state so non-regular endgame paths paused at
# `finish_budget` can be deferred out of `BATCH_CHUNK` and stolen 1-by-1 across workers
# with bit-for-bit identical resumption.
struct PausedTrackerState
    st::TrackState
    rung::Int
    M::Vector{Float64}
    w::Vector{Float64}
    tx::Matrix{ComplexF64}
    τ::Float64
    Δx::Vector{ComplexF64}
    dd_x::Union{Nothing,Vector{ComplexDF64}}
    dd_tx::Union{Nothing,Matrix{ComplexDF64}}
    qd_x::Union{Nothing,Vector{ComplexQD}}
    qd_tx::Union{Nothing,Matrix{ComplexQD}}
end

@noinline function _snapshot_qd(T::Tracker)
    Q = qd_buffer(T)::Extended{ComplexQD,SolverExtLA{ComplexQD}}
    (copy(Q.x), copy(Q.tx.data))
end

@noinline function _restore_qd!(T::Tracker, p::PausedTrackerState)
    Q = qd_buffer(T)::Extended{ComplexQD,SolverExtLA{ComplexQD}}
    copyto!(Q.x, p.qd_x::Vector{ComplexQD})
    copyto!(Q.tx.data, p.qd_tx::Matrix{ComplexQD})
    nothing
end

Base.@nospecializeinfer @noinline function snapshot_paused_tracker(st::TrackState, T::Tracker)
    rung = T.rung[]
    dd_x = dd_tx = nothing
    qd_x = qd_tx = nothing
    if rung == DOUBLE_DOUBLE
        D = dd_buffer(T)
        dd_x = copy(D.x)
        dd_tx = copy(D.tx.data)
    elseif rung == QUAD_DOUBLE
        qd_x, qd_tx = Base.inferencebarrier(_snapshot_qd)(T)::Tuple{Vector{ComplexQD},Matrix{ComplexQD}}
    end
    PausedTrackerState(st, rung, copy(T.M), copy(T.w), copy(T.tx.data), T.τ[],
        copy(T.Δx), dd_x, dd_tx, qd_x, qd_tx)
end

Base.@nospecializeinfer @noinline function restore_paused_tracker!(T::Tracker, p::PausedTrackerState,
        H::AbstractSolverHomotopy, r_e::Float64)
    set_segment!(T.seg, H, r_e, 0.0)
    T.rung[] = p.rung
    copyto!(T.M, p.M)
    copyto!(T.w, p.w)
    copyto!(T.tx.data, p.tx)
    T.τ[] = p.τ
    copyto!(T.Δx, p.Δx)
    if p.rung == DOUBLE_DOUBLE
        D = dd_buffer(T)
        copyto!(D.x, p.dd_x::Vector{ComplexDF64})
        copyto!(D.tx.data, p.dd_tx::Matrix{ComplexDF64})
    elseif p.rung == QUAD_DOUBLE
        Base.inferencebarrier(_restore_qd!)(T, p)
    end
    T
end

struct EndgameFinishSink{E} <: AbstractBatchSink
    records::Vector{PathRecord}
    E::E
    boundary::Vector{Vector{ComplexF64}}
    r_e::Float64
    certs::Union{Nothing,Vector{Union{Nothing,Certificate}}}
    deferred::Vector{Any}
    pending_reg::Vector{Tuple{Int,PathResult,Float64}}
    batch_regular::Bool
end
EndgameFinishSink(records, E, boundary, r_e, certs, deferred, batch_regular::Bool = false) =
    EndgameFinishSink(records, E, boundary, r_e, certs, deferred,
        sizehint!(Tuple{Int,PathResult,Float64}[], batch_regular ? BATCH_CHUNK : 0), batch_regular)

@noinline function _emit_done!(sink::FirstPassSink, k::Int, r::PathResult)
    sink.records[k] = PathRecord(k, r.status, copy(r.x), 0, [r], :none, :none, 0, 0, nothing, r.x_ext)
    nothing
end

@inline function _apply_retrack_result!(rec::PathRecord, r::PathResult, stage::Int;
        overwrite_on_fail::Bool = true)
    push!(rec.attempts, r)
    if is_success(r)
        rec.status, rec.x, rec.x_ext, rec.stage = :success, copy(r.x), r.x_ext, stage
    elseif overwrite_on_fail && !is_success(rec)
        rec.status, rec.x, rec.x_ext, rec.stage = r.status, copy(r.x), r.x_ext, stage
    end
    nothing
end

@noinline function _emit_done!(sink::RetrackSink, k::Int, r::PathResult)
    _apply_retrack_result!(sink.records[k], r, sink.stage)
end

@noinline function _emit_done!(sink::ReverseCheckSink, j::Int, r::PathResult)
    rec = sink.check[j]
    if !is_success(r)
        rec.reverse = :failed
        if sink.pinched !== nothing && r.status === :step_size_too_small &&
                r.reason === :pinched_singularity && r.accepted_steps > 0 &&
                r.r > 0.0 && r.t > 0.0 && all(isfinite, r.x)
            sink.pinched[j] = r
        end
    else
        rec.reverse = sigma_reldist(r.x, sink.starts[rec.start], sink.σ) < sink.rtol ? :ok : :mismatch
    end
    nothing
end

@noinline function _emit_done!(sink::EndgameFinishSink, i::Int, prefix)
    Ew = sink.E
    if prefix isa PathResult
        if sink.batch_regular && is_success(prefix) && prefix.x_ext === nothing
            pre_refined, pre_acc = _check_pre_refined(Ew.confirm, prefix, Ew.σ)
            if pre_refined && all(isfinite, prefix.x)
                push!(sink.pending_reg, (i, prefix, pre_acc))
                return nothing
            end
        end
        Ew.steps = prefix.accepted_steps + prefix.rejected_steps
        Ew.suspect = false
        Ew.last_cert = nothing
        f = regular_finish(Ew, prefix, Ew.confirm)
        if f !== nothing
            rec = sink.records[i]
            set_verdict!(rec, f)
            certs = sink.certs
            certs === nothing || (certs[rec.start] = Ew.last_cert)
            return nothing
        end
        sink.deferred[i] = prefix
    else
        sink.deferred[i] = snapshot_paused_tracker(prefix::TrackState, Ew.confirm)
    end
    nothing
end

# 8-wide SIMD regular-endpoint verification for `EndgameFinishSink`: batches the three
# per-endpoint Jacobian + LU stages (equilibrated `J`/`J_ref` + `condest_1norm!`, and the
# two `δ = PERTURBATIONS[1]` perturbation Newton updates) across up to 8 finished paths at
# once using the idle `BatchWorkspace`. Any lane that is singular, ill-conditioned, or fails
# first-perturbation quadratic contraction falls back identically to scalar `check_regular`.
@inline function _can_batch_regular(Ew::Endgame, W::BatchWorkspace)
    !WASM_BUILD && Ew.cert_level === :none && _polynomial_target(Ew) &&
        W.m == W.n && W.scale_c === nothing &&
        _is_solver_homotopy(W.homotopy) && _is_param_homotopy(W.homotopy) &&
        W.F_int isa ModelKit.InterpretedSystem && !isempty(W.jac_row_ptr)
end

@noinline function _batch_check_regular_group!(Ew::Endgame, W::BatchWorkspace,
        pending::Vector{Tuple{Int,PathResult,Float64}}, lo::Int, m::Int,
        records::Vector{PathRecord}, certs, deferred::Vector{Any})
    n = W.n
    F_int = W.F_int::ModelKit.InterpretedSystem
    _, q_t = target_system_and_params(Ew.homotopy)
    jac8 = ModelKit.tapes(F_int.cache, Vector{ModelKit.ComplexVec8}).jac
    T = Ew.tracker
    phase = Ew.phase
    sing_cond = Ew.options.sing_cond
    pert_cond_limit = Ew.certsys !== nothing ? min(sing_cond, 1e12) : sing_cond
    cond_thresh = min(0.01 * sing_cond, 1e8)
    slots = W.slots
    row_ptr, col_idx, slot_idx = W.jac_row_ptr, W.jac_col_idx, W.jac_slot_idx

    @inbounds for j in eachindex(W.p8)
        W.p8[j] = ModelKit.ComplexVec8(ComplexF64(q_t[j]))
    end

    # Stage 1a: evaluate J_ref at y + 0.1 * sc * phase in 8-wide SIMD (read directly from tape).
    raw_x = reinterpret(reshape, Float64, W.x8)
    @inbounds for w = 1:m
        y = pending[lo + w - 1][2].x
        sc = slots[w].M
        wi = BATCH_W + w
        for j = 1:n
            yj = y[j]
            sj = max(abs(yj), PERTURBATION_FLOOR * T.s[j], floatmin())
            sc[j] = sj
            yr = yj + 0.1 * sj * phase[j]
            raw_x[w, j]  = real(yr)
            raw_x[wi, j] = imag(yr)
        end
    end
    if m < BATCH_W
        @inbounds for w = (m + 1):BATCH_W
            wi = BATCH_W + w
            for j = 1:n
                raw_x[w, j]  = raw_x[1, j]
                raw_x[wi, j] = raw_x[BATCH_W + 1, j]
            end
        end
    end
    ModelKit.execute!(W.u8, jac8, W.x8, W.p8)
    raw_t = reinterpret(reshape, Float64, jac8.tape)
    ref_ok_mask = 0
    @inbounds for w = 1:m
        sc = slots[w].M
        mref = slots[w].w
        wi = BATCH_W + w
        ok_r = true
        for i = 1:n
            mx = 0.0
            for p = Int(row_ptr[i]):(Int(row_ptr[i + 1]) - 1)
                k = Int(slot_idx[p])
                jr, ji = raw_t[w, k], raw_t[wi, k]
                if !(isfinite(jr) && isfinite(ji))
                    ok_r = false
                end
                r2 = muladd(jr, jr, ji * ji)
                a = ((0x1p-996 <= r2 < 0x1p996) ? sqrt(r2) : hypot(jr, ji)) * sc[Int(col_idx[p])]
                a > mx && (mx = a)
            end
            mref[i] = mx
        end
        ok_r && (ref_ok_mask |= 1 << (w - 1))
    end

    # Stage 1b: evaluate J(y) in 8-wide SIMD, equilibrate in-place in W.U8, compute 1-norms.
    @inbounds for w = 1:m
        y = pending[lo + w - 1][2].x
        wi = BATCH_W + w
        for j = 1:n
            yj = y[j]
            raw_x[w, j]  = real(yj)
            raw_x[wi, j] = imag(yj)
        end
    end
    if m < BATCH_W
        @inbounds for w = (m + 1):BATCH_W
            wi = BATCH_W + w
            for j = 1:n
                raw_x[w, j]  = raw_x[1, j]
                raw_x[wi, j] = raw_x[BATCH_W + 1, j]
            end
        end
    end
    ModelKit.execute!(W.u8, W.U8, jac8, W.x8, W.p8)
    raw_U = reinterpret(reshape, Float64, W.U8)
    eq_ok_mask = 0
    @inbounds for w = 1:m
        sc = slots[w].M
        mref = slots[w].w
        inv_row = slots[w].inv_w
        wi = BATCH_W + w
        ref_ok = ((ref_ok_mask >> (w - 1)) & 1) != 0
        ok_eq = true
        for i = 1:n
            my = 0.0
            for p = Int(row_ptr[i]):(Int(row_ptr[i + 1]) - 1)
                k = Int(slot_idx[p])
                jr, ji = raw_t[w, k], raw_t[wi, k]
                if !(isfinite(jr) && isfinite(ji))
                    ok_eq = false
                end
                r2 = muladd(jr, jr, ji * ji)
                a = ((0x1p-996 <= r2 < 0x1p996) ? sqrt(r2) : hypot(jr, ji)) * sc[Int(col_idx[p])]
                a > my && (my = a)
            end
            sc_i = (ref_ok && isfinite(mref[i])) ? max(my, mref[i]) : my
            if sc_i > 0.0 && isfinite(sc_i)
                inv_row[i] = 1.0 / sc_i
            else
                inv_row[i] = 0.0
                ok_eq = false
            end
        end
        col_sum = slots[w].w
        fill!(col_sum, 0.0)
        for i = 1:n
            ir = inv_row[i]
            for p = Int(row_ptr[i]):(Int(row_ptr[i + 1]) - 1)
                c = Int(col_idx[p])
                f = sc[c] * ir
                ur = raw_U[w, i, c] * f
                ui = raw_U[wi, i, c] * f
                raw_U[w, i, c]  = ur
                raw_U[wi, i, c] = ui
                if !(isfinite(ur) && isfinite(ui))
                    ok_eq = false
                end
                r2 = muladd(ur, ur, ui * ui)
                col_sum[c] += (0x1p-996 <= r2 < 0x1p996) ? sqrt(r2) : hypot(ur, ui)
            end
        end
        anorm = 0.0
        for c = 1:n
            cs = col_sum[c]
            cs > anorm && (anorm = cs)
        end
        W.s_buf[w] = anorm
        ok_eq && (eq_ok_mask |= 1 << (w - 1))
    end
    if m < BATCH_W
        @inbounds for w = (m + 1):BATCH_W
            wi = BATCH_W + w
            for i = 1:n
                for p = Int(row_ptr[i]):(Int(row_ptr[i + 1]) - 1)
                    c = Int(col_idx[p])
                    raw_U[w, i, c]  = raw_U[1, i, c]
                    raw_U[wi, i, c] = raw_U[BATCH_W + 1, i, c]
                end
            end
        end
    end

    # Stage 1c: 8-wide SIMD LU factorization + per-lane 1-norm condition estimate.
    batch_factorize!(W.lu8, W.U8)
    active_mask = 0
    @inbounds for w = 1:m
        ((eq_ok_mask >> (w - 1)) & 1) == 0 && continue
        W.lu8.nonsingular[w] || continue
        try_extract_lane!(Ew.cond_lu, W.lu8, w) || continue
        κ = _condest_1norm_with_anorm!(Ew.cond_lu, W.s_buf[w], n, n, Ew.c_v, Ew.c_ξ, Ew.c_x)
        W.r_buf[w] = κ
        if isfinite(κ) && κ < cond_thresh && κ < pert_cond_limit
            active_mask |= 1 << (w - 1)
        end
    end

    # Stage 2 & 3: 8-wide SIMD perturbation Newton steps #1 & #2 at δ = PERTURBATIONS[1].
    pass_mask = 0
    if active_mask != 0
        δ = PERTURBATIONS[1]
        first_w = trailing_zeros(active_mask) + 1
        @inbounds for w = 1:m
            ((active_mask >> (w - 1)) & 1) == 0 && continue
            y = pending[lo + w - 1][2].x
            sc = slots[w].M
            y2 = slots[w].x̂
            wi = BATCH_W + w
            for j = 1:n
                v = y[j] + δ * sc[j] * phase[j]
                y2[j] = v
                raw_x[w, j]  = real(v)
                raw_x[wi, j] = imag(v)
            end
        end
        @inbounds for w = 1:BATCH_W
            ((active_mask >> (w - 1)) & 1) != 0 && continue
            wi = BATCH_W + w
            w1i = BATCH_W + first_w
            for j = 1:n
                raw_x[w, j]  = raw_x[first_w, j]
                raw_x[wi, j] = raw_x[w1i, j]
            end
        end
        _evaluate_factor!(W, T.options, false)
        raw_u = reinterpret(reshape, Float64, W.u8)
        raw_dx = reinterpret(reshape, Float64, W.Δx8)
        B = EXTENDED_TRACKING ? dd_res_buffer(T) : nothing
        if B !== nothing
            @inbounds for j in eachindex(B.p)
                B.p[j] = ComplexDF64(q_t[j])
            end
            @inbounds for w = 1:m
                ((active_mask >> (w - 1)) & 1) == 0 && continue
                if !W.lu8.nonsingular[w]
                    active_mask &= ~(1 << (w - 1))
                    continue
                end
                y2 = slots[w].x̂
                for j = 1:n
                    B.x[j] = ComplexDF64(y2[j])
                end
                ModelKit.evaluate!(B.u, F_int, B.x, B.p)
                wi = BATCH_W + w
                for i = 1:n
                    ui = ComplexF64(B.u[i])
                    raw_u[w, i]  = real(ui)
                    raw_u[wi, i] = imag(ui)
                end
            end
        else
            @inbounds for w = 1:m
                if ((active_mask >> (w - 1)) & 1) != 0 && !W.lu8.nonsingular[w]
                    active_mask &= ~(1 << (w - 1))
                end
            end
        end
        if active_mask != 0
            batch_ldiv!(W.Δx8, W.lu8, W.u8)
            @inbounds for w = 1:m
                ((active_mask >> (w - 1)) & 1) == 0 && continue
                sc = slots[w].M
                y2 = slots[w].x̂
                wi = BATCH_W + w
                n1 = 0.0
                fin = true
                for j = 1:n
                    dr, di = raw_dx[w, j], raw_dx[wi, j]
                    if !(isfinite(dr) && isfinite(di))
                        fin = false; break
                    end
                    a = hypot(dr, di) / sc[j]
                    a > n1 && (n1 = a)
                    y2[j] -= ComplexF64(dr, di)
                end
                if fin && isfinite(n1) && n1 > 0.0
                    W.s_buf[w] = n1
                else
                    active_mask &= ~(1 << (w - 1))
                end
            end
        end

        if active_mask != 0
            first_w = trailing_zeros(active_mask) + 1
            @inbounds for w = 1:m
                ((active_mask >> (w - 1)) & 1) == 0 && continue
                y2 = slots[w].x̂
                wi = BATCH_W + w
                for j = 1:n
                    v = y2[j]
                    raw_x[w, j]  = real(v)
                    raw_x[wi, j] = imag(v)
                end
            end
            @inbounds for w = 1:BATCH_W
                ((active_mask >> (w - 1)) & 1) != 0 && continue
                wi = BATCH_W + w
                w1i = BATCH_W + first_w
                for j = 1:n
                    raw_x[w, j]  = raw_x[first_w, j]
                    raw_x[wi, j] = raw_x[w1i, j]
                end
            end
            _evaluate_factor!(W, T.options, false)
            if B !== nothing
                @inbounds for w = 1:m
                    ((active_mask >> (w - 1)) & 1) == 0 && continue
                    if !W.lu8.nonsingular[w]
                        active_mask &= ~(1 << (w - 1))
                        continue
                    end
                    y2 = slots[w].x̂
                    for j = 1:n
                        B.x[j] = ComplexDF64(y2[j])
                    end
                    ModelKit.evaluate!(B.u, F_int, B.x, B.p)
                    wi = BATCH_W + w
                    for i = 1:n
                        ui = ComplexF64(B.u[i])
                        raw_u[w, i]  = real(ui)
                        raw_u[wi, i] = imag(ui)
                    end
                end
            else
                @inbounds for w = 1:m
                    if ((active_mask >> (w - 1)) & 1) != 0 && !W.lu8.nonsingular[w]
                        active_mask &= ~(1 << (w - 1))
                    end
                end
            end
            if active_mask != 0
                batch_ldiv!(W.Δx8, W.lu8, W.u8)
                @inbounds for w = 1:m
                    ((active_mask >> (w - 1)) & 1) == 0 && continue
                    y = pending[lo + w - 1][2].x
                    pre_acc = pending[lo + w - 1][3]
                    sc = slots[w].M
                    y2 = slots[w].x̂
                    wi = BATCH_W + w
                    n2 = 0.0
                    drift = 0.0
                    fin = true
                    for j = 1:n
                        dr, di = raw_dx[w, j], raw_dx[wi, j]
                        if !(isfinite(dr) && isfinite(di))
                            fin = false; break
                        end
                        a = hypot(dr, di) / sc[j]
                        a > n2 && (n2 = a)
                        d_j = abs((y2[j] - ComplexF64(dr, di)) - y[j]) / sc[j]
                        d_j > drift && (drift = d_j)
                    end
                    if fin
                        Θ = n2 / W.s_buf[w]
                        if isfinite(Θ) && Θ < QUADRATIC && drift ≤ max(0.1 * δ, 10.0 * pre_acc)
                            pass_mask |= 1 << (w - 1)
                        end
                    end
                end
            end
        end
    end

    @inbounds for w = 1:m
        idx, prefix, pre_acc = pending[lo + w - 1]
        if ((pass_mask >> (w - 1)) & 1) != 0
            steps = prefix.accepted_steps + prefix.rejected_steps
            rec = records[idx]
            set_verdict!(rec, EndgameResult(:regular, copy(prefix.x), 1, pre_acc, W.r_buf[w], 0.0, steps, :none, nothing))
            certs === nothing || (certs[rec.start] = nothing)
        else
            Ew.steps = prefix.accepted_steps + prefix.rejected_steps
            Ew.suspect = false
            Ew.last_cert = nothing
            ok, y_sc, acc_sc, κ_sc = check_regular(Ew, prefix.x; pre_refined = true, pre_acc, x_ext = nothing)
            if ok
                rec = records[idx]
                set_verdict!(rec, EndgameResult(:regular, y_sc, 1, acc_sc, κ_sc, 0.0, Ew.steps, :none, nothing))
                certs === nothing || (certs[rec.start] = Ew.last_cert)
            else
                deferred[idx] = prefix
            end
        end
    end
    nothing
end

@noinline function _flush_endgame_sink!(sink::EndgameFinishSink, W::BatchWorkspace)
    pending = sink.pending_reg
    n_tot = length(pending)
    n_tot == 0 && return nothing
    Ew = sink.E
    lo = 1
    while lo <= n_tot
        m = min(BATCH_W, n_tot - lo + 1)
        if m >= 2
            _batch_check_regular_group!(Ew, W, pending, lo, m, sink.records, sink.certs, sink.deferred)
        else
            idx, prefix, pre_acc = pending[lo]
            Ew.steps = prefix.accepted_steps + prefix.rejected_steps
            Ew.suspect = false
            Ew.last_cert = nothing
            ok, y_sc, acc_sc, κ_sc = check_regular(Ew, prefix.x; pre_refined = true, pre_acc, x_ext = nothing)
            if ok
                rec = sink.records[idx]
                set_verdict!(rec, EndgameResult(:regular, y_sc, 1, acc_sc, κ_sc, 0.0, Ew.steps, :none, nothing))
                certs = sink.certs
                certs === nothing || (certs[rec.start] = Ew.last_cert)
            else
                sink.deferred[idx] = prefix
            end
        end
        lo += m
    end
    empty!(pending)
    nothing
end

function _make_batch_workspaces(Hs)
    nw = length(Hs)
    W1 = BatchWorkspace(Hs[1])
    Ws = Vector{typeof(W1)}(undef, nw)
    Ws[1] = W1
    if nw > 1
        with_single_blas_thread() do
            @sync for k = 2:nw
                Threads.@spawn :default begin
                    Ws[k] = BatchWorkspace(Hs[k])
                end
            end
        end
    end
    Ws
end

function _get_batch_workspaces(Hs, Ws_ref::Union{Nothing,Base.RefValue{Any}})
    if Ws_ref !== nothing
        cached = Ws_ref[]
        cached === nothing || return cached
        Ws = _make_batch_workspaces(Hs)
        Ws_ref[] = Ws
        return Ws
    end
    _make_batch_workspaces(Hs)
end

Base.@nospecializeinfer @noinline function _make_scaled_trackers(@nospecialize(Hs),
        @nospecialize(options::TrackerOptions), @nospecialize(starts),
        @nospecialize(scale), nw::Int = length(Hs);
        forcing::Bool = false, @nospecialize(Ts_pool = nothing))
    Ts = if Ts_pool !== nothing && length(Ts_pool) ≥ nw
        nw == length(Ts_pool) ? Ts_pool : view(Ts_pool, 1:nw)
    else
        [Tracker(Hs[w], options, forcing) for w = 1:nw]
    end
    if scale === nothing
        set_scale!(Ts[1], starts)
    else
        copyto!(Ts[1].s, scale)
    end
    _refresh_tracker_log_ratios!(Ts[1])
    for w = 2:nw
        copyto!(Ts[w].s, Ts[1].s)
        _refresh_tracker_log_ratios!(Ts[w])
    end
    Ts
end

