# Failure rows are independent of rolling checkpoints. Only the worker that
# still owns the segment can read its scale, start point and tracker result.
const _FAILURE_LOG_HEADER = join(
    (
        "unix_time", "seed", "worker", "route", "loop_or_edge", "leg", "repair",
        "start_orbit", "batch_size", "batch_index", "stage", "status", "reason",
        "t", "accepted", "rejected", "cost_units", "accuracy", "residual_inf",
        "jacobian_cond_2", "checkpoint_t", "p_start", "p_target", "p_stop",
        "x_start", "x_stop", "scale", "checkpoint_x",
    ), '\t'
)
const _FAILURE_LOG_LOCK = ReentrantLock()

function _init_failure_log(path::String; arc::Bool = false)
    header = arc ? _FAILURE_LOG_HEADER * "\tbend" : _FAILURE_LOG_HEADER
    lock(_FAILURE_LOG_LOCK) do
        mkpath(dirname(path))
        open(path, "a+") do io
            if iszero(filesize(io))
                println(io, header)
            else
                seekstart(io)
                readline(io) == header ||
                    throw(ArgumentError("unexpected failure log header in $path"))
                seekend(io)
                skip(io, -1)
                read(io, UInt8) == 0x0a ||
                    throw(ArgumentError("incomplete final failure record in $path"))
            end
        end
    end
    return nothing
end

# Re-evaluate the reported point, since a batch shares its Jacobian workspace
# between lanes. Use a separate segment so diagnostics cannot change the path.
function _failure_diagnostics(H, r)
    m, n = size(H)
    # A successful intrinsic slice endpoint has already been lifted to the
    # ambient space. It cannot be evaluated as an intrinsic point.
    length(r.x) == n && isfinite(r.t) || return (NaN, NaN, nothing)
    seg = make_segment(H)
    set_segment!(seg, H, 1.0, 0.0)
    u = Vector{ComplexF64}(undef, m)
    J = Matrix{ComplexF64}(undef, m, n)
    homotopy_eval_and_jac!(u, J, H, seg, r.x, 1.0 - r.t, nothing)
    H_raw = unwrap_homotopy(H)
    p = H_raw isa ParameterHomotopy ? (seg isa SolverSeg ? (seg.param::SegmentState).pt : seg.pt) : nothing
    κ = if all(isfinite, J)
        _cond2(J)
    else
        NaN
    end
    return LinearAlgebra.norm(u, Inf), κ, p
end

function _failure_vector(io, v)
    print(io, '\t')
    isnothing(v) && return
    for (i, z) in enumerate(v)
        i > 1 && print(io, ';')
        print(io, real(z), ',', imag(z))
    end
    return
end

@noinline function _log_failure(
        path, seed, w, route, id, leg, repair, oids, starts,
        p_src, p_dst, k, stage
    )
    r = w.sink.results[k]
    residual, κ, p = _failure_diagnostics(w.H, r)
    buf = IOBuffer()
    join(
        buf, (
            time(), seed, w.id, route, id, leg, repair, oids[k], length(starts),
            k, stage, r.status, r.reason, r.t, r.accepted_steps, r.rejected_steps,
            r.cost_units, r.accuracy, residual, κ, r.chk_t,
        ), '\t'
    )
    for v in (p_src, p_dst, p, starts[k], r.x)
        _failure_vector(buf, v)
    end
    print(buf, '\t')
    join(buf, w.scale_buf, ';')
    _failure_vector(buf, r.chk_x)
    wH = unwrap_homotopy(w.H)
    if wH isa ParameterHomotopy && wH.path === :arc
        print(buf, '\t', wH.bend[])
    end
    println(buf)
    # Close after each append. There is no queue of points to keep in memory.
    lock(_FAILURE_LOG_LOCK) do
        open(path, "a") do io
            write(io, take!(buf))
        end
    end
    return nothing
end

_failure_stage(prep, r) = prep.krawczyk_calls > 0 ? :certification :
    all(isfinite, r.x) ? :newton : :nonfinite_endpoint
