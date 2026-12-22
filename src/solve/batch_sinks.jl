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

@inline _reverse_status(x, start, σ, rtol) =
    sigma_reldist(x, start, σ) < rtol ? :ok : :mismatch

@noinline function _emit_done!(sink::ReverseCheckSink, j::Int, r::PathResult)
    rec = sink.check[j]
    if !is_success(r)
        rec.reverse = :failed
        if sink.pinched !== nothing && _is_straight_reanchor_candidate(r)
            sink.pinched[j] = r
        end
    else
        rec.reverse = _reverse_status(r.x, sink.starts[rec.start], sink.σ, sink.rtol)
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

# The last group can contain a single path. It uses the same scalar check
# as any lane that the SIMD kernel could not confirm.
@noinline function _flush_endgame_sink!(sink::EndgameFinishSink, W::BatchWorkspace)
    pending = sink.pending_reg
    Ew, certs = sink.E, sink.certs
    for lo in 1:BATCH_W:length(pending)
        m = min(BATCH_W, length(pending) - lo + 1)
        mask = m == 1 ? 0 : _batch_regular_mask!(Ew, W, pending, lo, m)
        @inbounds for w in 1:m
            idx, prefix, pre_acc = pending[lo + w - 1]
            steps = prefix.accepted_steps + prefix.rejected_steps
            if ((mask >> (w - 1)) & 1) != 0
                y, acc, κ, cert = copy(prefix.x), pre_acc, W.r_buf[w], nothing
            else
                Ew.steps = steps
                Ew.suspect = false
                Ew.last_cert = nothing
                ok, y, acc, κ = check_regular(Ew, prefix.x; pre_refined = true, pre_acc, x_ext = nothing)
                if !ok
                    sink.deferred[idx] = prefix
                    continue
                end
                cert = Ew.last_cert
                steps = Ew.steps
            end
            rec = sink.records[idx]
            set_verdict!(rec, EndgameResult(:regular, y, 1, acc, κ, 0.0, steps, :none, nothing))
            certs === nothing || (certs[rec.start] = cert)
        end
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
