worker_homotopy(H::ParameterHomotopy) =
    ParameterHomotopy(worker_system(H.F), H.p, H.q; path = H.path, bend = H.bend[])

# One workspace per task, never indexed by threadid(). The join also propagates errors.
# Dynamic atomic work-stealing balances uneven path costs (singular / ill-conditioned /
# high-curvature paths) while each index writes strictly to its own output slot.
Base.@nospecializeinfer function each_path(@nospecialize(f), @nospecialize(work), n::Int)
    if length(work) == 1
        w1 = work[1]
        for i in 1:n
            f(w1, i)
        end
        return nothing
    end
    LA.blas_guard_enter!()
    try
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
        LA.blas_guard_exit!()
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
    return (; n, width, large, tail, count)
end

@inline function _first_pass_range(chunks, c::Int)
    if c <= chunks.large
        return ((c - 1) * chunks.width + 1):(c * chunks.width)
    end
    offset = chunks.large * chunks.width + (c - chunks.large - 1) * chunks.tail
    return (offset + 1):min(offset + chunks.tail, chunks.n)
end

# Concrete result sinks for `batch_track_chunk!` (avoid closure-type specialization)
struct FirstPassSink <: AbstractBatchSink
    records::Vector{PathResult}
end

struct RetrackSink <: AbstractBatchSink
    records::Vector{PathResult}
    stage::Int
end

struct ReverseCheckSink <: AbstractBatchSink
    check::Vector{PathResult}
    starts::Any
    rtol::Float64
    σ::Vector{Float64}
    pinched::Union{Nothing, Vector{Union{Nothing, TrackerResult}}}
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
    dd_x::Union{Nothing, Vector{ComplexDF64}}
    dd_tx::Union{Nothing, Matrix{ComplexDF64}}
    qd_x::Union{Nothing, Vector{ComplexQD}}
    qd_tx::Union{Nothing, Matrix{ComplexQD}}
end

@noinline function _snapshot_qd(T::Tracker)
    Q = qd_buffer(T)::Extended{ComplexQD, SolverExtLA{ComplexQD}}
    return (copy(Q.x), copy(Q.tx.data))
end

@noinline function _restore_qd!(T::Tracker, p::PausedTrackerState)
    Q = qd_buffer(T)::Extended{ComplexQD, SolverExtLA{ComplexQD}}
    copyto!(Q.x, p.qd_x::Vector{ComplexQD})
    copyto!(Q.tx.data, p.qd_tx::Matrix{ComplexQD})
    return nothing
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
        qd_x, qd_tx = Base.inferencebarrier(_snapshot_qd)(T)::Tuple{Vector{ComplexQD}, Matrix{ComplexQD}}
    end
    PausedTrackerState(
        st, rung, copy(T.M), copy(T.w), copy(T.tx.data), T.τ[],
        copy(T.Δx), dd_x, dd_tx, qd_x, qd_tx
    )
end

Base.@nospecializeinfer @noinline function restore_paused_tracker!(
        T::Tracker, p::PausedTrackerState,
        H::AbstractHomotopy, r_e::Float64
    )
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

mutable struct EndgameFinishSink{E} <: AbstractBatchSink
    const records::Vector{PathResult}
    const E::E
    const certs::Union{Nothing, Vector{Union{Nothing, SolutionCertificate}}}
    const deferred::Vector{Any}
    const pending_reg::Vector{Tuple{Int, TrackerResult, Float64}}
    const batch_regular::Bool
    last_lu::Union{Nothing, SolverLU}
end
EndgameFinishSink(records, E, certs, deferred, batch_regular::Bool = false) =
    EndgameFinishSink(
    records, E, certs, deferred,
    sizehint!(Tuple{Int, TrackerResult, Float64}[], batch_regular ? BATCH_CHUNK : 8),
    batch_regular, nothing
)

@noinline function _emit_done!(sink::FirstPassSink, k::Int, r::TrackerResult)
    sink.records[k] = PathResult(k, r.status, copy(r.x), 0, [r], :none, :none, 0, 0, nothing, r.x_ext)
    return nothing
end

@inline function _apply_retrack_result!(
        rec::PathResult, r::TrackerResult, stage::Int;
        overwrite_on_fail::Bool = true
    )
    push!(rec.attempts, r)
    if is_success(r)
        rec.status, rec.x, rec.x_ext, rec.stage = :success, copy(r.x), r.x_ext, stage
    elseif overwrite_on_fail && !is_success(rec)
        rec.status, rec.x, rec.x_ext, rec.stage = r.status, copy(r.x), r.x_ext, stage
    end
    return nothing
end

@noinline function _emit_done!(sink::RetrackSink, k::Int, r::TrackerResult)
    return _apply_retrack_result!(sink.records[k], r, sink.stage)
end

@inline _reverse_status(x, start, σ, rtol) =
    sigma_reldist(x, start, σ) < rtol ? :ok : :mismatch

@noinline function _emit_done!(sink::ReverseCheckSink, j::Int, r::TrackerResult)
    rec = sink.check[j]
    if !is_success(r)
        rec.reverse = :failed
        if sink.pinched !== nothing && _is_straight_reanchor_candidate(r)
            sink.pinched[j] = r
        end
    else
        rec.reverse = _reverse_status(r.x, sink.starts[rec.start], sink.σ, sink.rtol)
    end
    return nothing
end

function _emit_done!(sink::EndgameFinishSink, i::Int, st::TrackState)
    sink.deferred[i] = snapshot_paused_tracker(st, sink.E.confirm)
    return nothing
end

@noinline function _emit_done!(sink::EndgameFinishSink, i::Int, prefix::TrackerResult)
    if !is_success(prefix)
        sink.last_lu = nothing
        sink.deferred[i] = prefix
        return nothing
    end
    # Capture the correction before the next lane overwrites confirm.Δx.
    pre_refined, acc = _check_pre_refined(sink.E.confirm, prefix, sink.E.σ)
    if sink.batch_regular && pre_refined && prefix.x_ext === nothing
        sink.last_lu = nothing
        push!(sink.pending_reg, (i, prefix, acc))
        return nothing
    end
    if !sink.batch_regular && pre_refined && prefix.x_ext === nothing &&
            _try_stage_batch_cert!(sink, i, prefix, acc)
        return nothing
    end
    _finish_or_defer!(sink, i, prefix, pre_refined, acc)
    return nothing
end

const _BATCH_CERT_MIN_PATHS = 64

@noinline function _stage_batch_cert_lane!(
        cc::CertifyCache, w::Int, x::Vector{ComplexF64}, reuse_lu::SolverLU
    )::Bool
    bc = Certification.batch_cert_state!(cc)
    bc === nothing && return false
    return Certification.batch_cert_stage!(bc, cc, w, x, reuse_lu)
end

@inline function _try_stage_batch_cert!(
        sink::EndgameFinishSink, i::Int, prefix::TrackerResult, acc::Float64
    )::Bool
    E = sink.E
    (
        !WASM_BUILD && length(sink.records) >= _BATCH_CERT_MIN_PATHS &&
            E.cert_level !== :none && E.cert_cache !== nothing &&
            E.coord_scale === nothing && E.denom_state === nothing
    ) || return false
    F_t, q_t = target_system_and_params(E.homotopy)
    (F_t === E.certsys && (q_t === nothing || q_t isa Vector{ComplexF64})) || return false
    cc = E.cert_cache::CertifyCache
    reuse_lu = _reusable_tracker_lu(E, E.confirm, sink.last_lu)
    reuse_lu === nothing && return false
    w = length(sink.pending_reg) + 1
    (@cold _stage_batch_cert_lane!(cc, w, prefix.x, reuse_lu)::Bool) || return false
    sink.last_lu = nothing
    push!(sink.pending_reg, (i, prefix, acc))
    if w == 8
        @cold _flush_batch_cert!(sink)::Nothing
    end
    return true
end

@noinline function _flush_batch_cert!(sink::EndgameFinishSink)
    pending = sink.pending_reg
    m = length(pending)
    m == 0 && return nothing
    E = sink.E
    cc = E.cert_cache::CertifyCache
    bc = Certification.batch_cert_state!(cc)::Certification.BatchCertState
    _, q_t = target_system_and_params(E.homotopy)
    p_eval = q_t === nothing ? nothing : (q_t::Vector{ComplexF64})
    Certification.batch_cert_eval!(bc, cc, m, p_eval, E.real_system)
    # Copy pending references locally before clearing so fallback `_finish_or_defer!` cannot alias.
    @inbounds for w in 1:m
        i, prefix, acc = pending[w]
        cert = bc.lane_certs[w]
        if cert !== nothing
            rec = sink.records[i]
            set_verdict!(
                rec, EndgameResult(
                    :regular, copy(prefix.x), 1, acc, NaN,
                    0.0, _path_steps(prefix), :none, nothing
                )
            )
            res = bc.lane_res[w]
            cond = bc.lane_cond[w]
            if !isnan(res) && !isnan(cond)
                rec.residual = res
                rec.cond = cond
            end
            sink.certs === nothing || (sink.certs[rec.start] = cert)
        else
            _finish_or_defer!(sink, i, prefix, true, acc; allow_reuse = false)
        end
    end
    empty!(pending)
    return nothing
end

function _finish_or_defer!(sink, i, prefix, pre_refined, acc; allow_reuse::Bool = true)
    E = sink.E
    E.steps = _path_steps(prefix)
    E.suspect = false
    _clear_last_cert!(E)
    override_lu = sink.last_lu
    sink.last_lu = nothing
    reuse_lu = allow_reuse && pre_refined && prefix.x_ext === nothing ?
        _reusable_tracker_lu(E, E.confirm, override_lu) : nothing
    result = regular_finish(E, prefix, pre_refined, acc, reuse_lu)
    if result === nothing
        sink.deferred[i] = prefix
    else
        rec = sink.records[i]
        set_verdict!(rec, result)
        if E.coord_scale === nothing && rec.x_ext === nothing &&
                !isnan(E.last_residual) && !isnan(E.last_cond)
            rec.residual = E.last_residual
            rec.cond = E.last_cond
        end
        sink.certs === nothing || (sink.certs[rec.start] = E.last_cert)
    end
    return nothing
end

# A single remaining path uses the same scalar test as any unconfirmed lane.
@noinline function _flush_endgame_sink!(sink::EndgameFinishSink, W::BatchWorkspace)
    pending = sink.pending_reg
    if !sink.batch_regular
        isempty(pending) || (@cold _flush_batch_cert!(sink)::Nothing)
        return nothing
    end
    for lo in 1:_width(W):length(pending)
        m = min(_width(W), length(pending) - lo + 1)
        mask = m == 1 ? 0 : _batch_regular_mask!(sink.E, W, pending, lo, m)
        @inbounds for w in 1:m
            i, prefix, acc = pending[lo + w - 1]
            if isodd(mask >> (w - 1))
                rec = sink.records[i]
                set_verdict!(
                    rec, EndgameResult(
                        :regular, copy(prefix.x), 1, acc, W.r_buf[w],
                        0.0, _path_steps(prefix), :none, nothing
                    )
                )
                sink.certs === nothing || (sink.certs[rec.start] = nothing)
            else
                _finish_or_defer!(sink, i, prefix, true, acc)
            end
        end
    end
    empty!(pending)
    return nothing
end

function _make_batch_workspaces(Hs, width::Int = BATCH_W)
    nw = length(Hs)
    W1 = BatchWorkspace(Hs[1], Val(width))
    Ws = Vector{typeof(W1)}(undef, nw)
    Ws[1] = W1
    if nw > 1
        with_single_blas_thread() do
            @sync for k in 2:nw
                Threads.@spawn :default begin
                    Ws[k] = BatchWorkspace(Hs[k], Val(width))
                end
            end
        end
    end
    return Ws
end

function _get_batch_workspaces(Hs, Ws_ref::Union{Nothing, Base.RefValue{Any}}, n::Int = BATCH_W)
    width = _batch_width(first(Hs), n)
    if Ws_ref !== nothing
        cached = Ws_ref[]
        if cached !== nothing && length(cached) >= length(Hs) && _width(first(cached)) == width
            return cached
        end
    end
    Ws = _make_batch_workspaces(Hs, width)
    Ws_ref === nothing || (Ws_ref[] = Ws)
    return Ws
end

Base.@nospecializeinfer @noinline function _make_scaled_trackers(
        @nospecialize(Hs),
        @nospecialize(options::TrackerOptions), @nospecialize(starts),
        @nospecialize(scale), nw::Int = length(Hs);
        forcing::Bool = false, @nospecialize(Ts_pool = nothing)
    )
    Ts = if Ts_pool !== nothing && length(Ts_pool) ≥ nw
        nw == length(Ts_pool) ? Ts_pool : view(Ts_pool, 1:nw)
    else
        [Tracker(Hs[w], options, forcing) for w in 1:nw]
    end
    if scale === nothing
        set_scale!(Ts[1], starts)
    else
        copyto!(Ts[1].s, scale)
    end
    _refresh_tracker_log_ratios!(Ts[1])
    for w in 2:nw
        copyto!(Ts[w].s, Ts[1].s)
        _refresh_tracker_log_ratios!(Ts[w])
    end
    Ts
end
