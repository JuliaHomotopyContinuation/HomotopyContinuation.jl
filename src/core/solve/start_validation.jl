# A first-order correction bounded by ε max(1, |xⱼ|) must satisfy this
# row-wise residual bound. Allow approximate starts for solve, which
# refines them during tracking. This test only rejects gross errors.
function _valid_start_rows!(u, J, F, x, p)
    all(isfinite, x) || return false
    ModelKit.evaluate_and_jacobian!(u, J, F, x, p)
    for i in eachindex(u)
        scale = 0.0
        for j in eachindex(x)
            scale += abs(J[i, j]) * max(1.0, abs(x[j]))
        end
        isfinite(u[i]) && abs(u[i]) <= 1.0e-3 * scale || return false
    end
    return true
end

struct _StartCheckWorker
    F::ModelKit.InterpretedSystem
    u::Vector{ComplexF64}
    J::Matrix{ComplexF64}
    bad::Vector{Int}
end

const _START_CHECK_CHUNK = 64

function _invalid_starts(H, starts, parameters, workers::Int = 1)
    if H isa ParameterHomotopy
        F, p = H.F, something(parameters, H.p)
        length(p) == length(H.p) || throw(DimensionMismatch("invalid start_parameters"))
    elseif H isa CoefficientHomotopy
        F, p = H.G, nothing
    else
        return Int[]
    end
    # All roots of the square system are valid starts. Check for excess
    # solutions in the original equations only at the target.
    F isa SquaredSystem && (F = F.squared)
    F isa InterpretedSystem || return Int[]
    m, n = size(F)
    N = length(starts)
    nw = min(max(1, workers), Threads.nthreads(:default), cld(N, _START_CHECK_CHUNK))
    if nw <= 1 || N < _START_CHECK_CHUNK || Base.has_offset_axes(starts)
        invalid = Int[]
        u, J = Vector{ComplexF64}(undef, m), Matrix{ComplexF64}(undef, m, n)
        for i in eachindex(starts)
            x = _check_start(starts[i], n)
            y = x isa Vector{ComplexF64} ? x : Vector{ComplexF64}(x)
            _valid_start_rows!(u, J, F, y, p) || push!(invalid, i)
        end
        return invalid
    end
    # Validate start dimensions synchronously so DimensionMismatch is never wrapped in TaskFailedException.
    for i in 1:N
        _check_start(starts[i], n)
    end
    work = _StartCheckWorker[
        _StartCheckWorker(
            w == 1 ? F : worker_system(F),
            Vector{ComplexF64}(undef, m),
            Matrix{ComplexF64}(undef, m, n),
            Int[],
        ) for w in 1:nw
    ]
    nchunks = cld(N, _START_CHECK_CHUNK)
    each_chunk(work, nchunks) do wk, ch
        lo = (ch - 1) * _START_CHECK_CHUNK + 1
        hi = min(N, ch * _START_CHECK_CHUNK)
        for i in lo:hi
            x = starts[i]
            y = x isa Vector{ComplexF64} ? x : Vector{ComplexF64}(x)
            _valid_start_rows!(wk.u, wk.J, wk.F, y, p) || push!(wk.bad, i)
        end
    end
    n_bad = sum(wk -> length(wk.bad), work)
    n_bad == 0 && return Int[]
    invalid = Vector{Int}(undef, 0)
    sizehint!(invalid, n_bad)
    for wk in work
        append!(invalid, wk.bad)
    end
    return sort!(invalid)
end

# Exclude invalid starts from tracking, duplicate detection and certification.
# Restore input positions for all path-indexed metadata. Certificates are
# indexed by successful endpoints and stay in the same order.
Base.@nospecializeinfer function _with_checked_starts(
        @nospecialize(run), @nospecialize(H),
        @nospecialize(starts), @nospecialize(parameters = nothing),
        workers::Int = 1
    )
    bad = _invalid_starts(H, starts, parameters, workers)
    if isempty(bad)
        R = run(starts)
        for r in R.records
            if isnothing(r.start_solution) || length(r.start_solution) != length(starts[r.start]) ||
                    R.normalized !== :none
                r.start_solution = Vector{ComplexF64}(starts[r.start])
            end
        end
        return R
    end
    good = setdiff(eachindex(starts), bad)
    R = run(starts[good])
    records = Vector{PathResult}(undef, length(starts))
    for i in bad
        x = Vector{ComplexF64}(starts[i])
        r = PathResult(i, :invalid_start, copy(x), 0, TrackerResult[], :none)
        r.start_solution = x
        records[i] = r
    end
    for r in R.records
        i = good[r.start]
        r.start = i
        r.start_solution = Vector{ComplexF64}(starts[i])
        records[i] = r
    end
    clusters = [
        SingularCluster(
            good[c.members], c.point, c.multiplicity, c.windings,
            c.consistent, c.dim, c.isolated
        ) for c in R.clusters
    ]
    return with_fields(R; records, conflicts = [good[c] for c in R.conflicts], unsure = good[R.unsure], clusters)
end
