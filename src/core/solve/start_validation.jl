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
    x8::Vector{ModelKit.ComplexVec8}
    u8::Vector{ModelKit.ComplexVec8}
    p8::Union{Nothing, Vector{ModelKit.ComplexVec8}}
    x_scale::Matrix{Float64}
    row_scale::Matrix{Float64}
    bad::Vector{Int}
end

const _START_CHECK_CHUNK = 64

@inline function _pack_start_p8(p)
    p === nothing && return nothing
    pv = Vector{ModelKit.ComplexVec8}(undef, length(p))
    @inbounds for k in eachindex(p)
        pv[k] = ModelKit.ComplexVec8(ComplexF64(p[k]))
    end
    return pv
end

@inline function _fast_cabs(re::Float64, im::Float64)
    r2 = muladd(re, re, im * im)
    return 0x1p-996 <= r2 < 0x1p996 ? sqrt(r2) : (r2 == 0.0 ? 0.0 : hypot(re, im))
end

# 8-wide SIMD start validation over `starts[lo:hi]` using `F`'s sparse Jacobian tape.
# Any non-finite, invalid, or near-boundary lane (`|u| > 5e-4 * scale`) falls back to
# scalar `_valid_start_rows!` so the invalid-start decision matches scalar bit-for-bit.
@noinline function _check_starts_range!(
        wk::_StartCheckWorker, starts, p, lo::Int, hi::Int, m::Int, n::Int
    )
    bad, F, u, J = wk.bad, wk.F, wk.u, wk.J
    if WASM_BUILD || (hi - lo + 1) < 8
        for i in lo:hi
            x = starts[i]
            y = x isa Vector{ComplexF64} ? x : Vector{ComplexF64}(x)
            _valid_start_rows!(u, J, F, y, p) || push!(bad, i)
        end
        return nothing
    end
    x8, u8, p8 = wk.x8, wk.u8, wk.p8
    tp = ModelKit.tapes(F.cache, x8, p8)
    jac = tp.jac
    if jac === nothing || isempty(jac.sequence.U_rc_assignments)
        for i in lo:hi
            x = starts[i]
            y = x isa Vector{ComplexF64} ? x : Vector{ComplexF64}(x)
            _valid_start_rows!(u, J, F, y, p) || push!(bad, i)
        end
        return nothing
    end
    U_rc = jac.sequence.U_rc_assignments
    raw_x = reinterpret(reshape, Float64, x8)
    raw_u = reinterpret(reshape, Float64, u8)
    raw_t = reinterpret(reshape, Float64, jac.tape)
    x_scale = wk.x_scale
    row_scale = wk.row_scale
    i = lo
    while i + 7 <= hi
        fallback_mask = UInt8(0)
        @inbounds for w in 1:8
            xi = starts[i + w - 1]
            fin = true
            wi = 8 + w
            for j in 1:n
                z = ComplexF64(xi[j])
                re, im = real(z), imag(z)
                if !(isfinite(re) && isfinite(im))
                    fin = false
                    break
                end
                raw_x[w, j] = re
                raw_x[wi, j] = im
                x_scale[w, j] = max(1.0, _fast_cabs(re, im))
            end
            if !fin
                fallback_mask |= UInt8(1) << (w - 1)
                for j in 1:n
                    raw_x[w, j] = 0.0
                    raw_x[wi, j] = 0.0
                    x_scale[w, j] = 1.0
                end
            end
        end
        if fallback_mask != 0xff
            ModelKit.execute!(u8, jac, x8, p8)
            fill!(row_scale, 0.0)
            @inbounds for (r, c, s) in U_rc
                ri = Int(r); ci = Int(c); si = Int(s)
                for w in 1:8
                    a = _fast_cabs(raw_t[w, si], raw_t[8 + w, si])
                    row_scale[w, ri] = muladd(a, x_scale[w, ci], row_scale[w, ri])
                end
            end
            @inbounds for w in 1:8
                ((fallback_mask >> (w - 1)) & 0x01) != 0 && continue
                wi = 8 + w
                for r in 1:m
                    au = _fast_cabs(raw_u[w, r], raw_u[wi, r])
                    if !(isfinite(au) && au <= 5.0e-4 * row_scale[w, r])
                        fallback_mask |= UInt8(1) << (w - 1)
                        break
                    end
                end
            end
        end
        if fallback_mask != 0x00
            for w in 1:8
                ((fallback_mask >> (w - 1)) & 0x01) == 0 && continue
                idx = i + w - 1
                x = starts[idx]
                y = x isa Vector{ComplexF64} ? x : Vector{ComplexF64}(x)
                _valid_start_rows!(u, J, F, y, p) || push!(bad, idx)
            end
        end
        i += 8
    end
    while i <= hi
        x = starts[i]
        y = x isa Vector{ComplexF64} ? x : Vector{ComplexF64}(x)
        _valid_start_rows!(u, J, F, y, p) || push!(bad, i)
        i += 1
    end
    return nothing
end

function _make_start_check_worker(F::ModelKit.InterpretedSystem, m::Int, n::Int, p8)
    return _StartCheckWorker(
        F,
        Vector{ComplexF64}(undef, m),
        Matrix{ComplexF64}(undef, m, n),
        WASM_BUILD ? ModelKit.ComplexVec8[] : Vector{ModelKit.ComplexVec8}(undef, n),
        WASM_BUILD ? ModelKit.ComplexVec8[] : Vector{ModelKit.ComplexVec8}(undef, m),
        p8,
        WASM_BUILD ? Matrix{Float64}(undef, 0, 0) : Matrix{Float64}(undef, 8, n),
        WASM_BUILD ? Matrix{Float64}(undef, 0, 0) : Matrix{Float64}(undef, 8, m),
        Int[],
    )
end

@noinline function _invalid_starts_batch(
        F::ModelKit.InterpretedSystem, starts, p, m::Int, n::Int, N::Int, workers::Int
    )::Vector{Int}
    nw = min(max(1, workers), Threads.nthreads(:default), cld(N, _START_CHECK_CHUNK))
    p8 = _pack_start_p8(p)
    if nw <= 1 || N < _START_CHECK_CHUNK
        wk = _make_start_check_worker(F, m, n, p8)
        _check_starts_range!(wk, starts, p, 1, N, m, n)
        return wk.bad
    end
    work = _StartCheckWorker[
        _make_start_check_worker(w == 1 ? F : worker_system(F), m, n, p8) for w in 1:nw
    ]
    nchunks = cld(N, _START_CHECK_CHUNK)
    each_chunk(work, nchunks) do wk, ch
        lo = (ch - 1) * _START_CHECK_CHUNK + 1
        hi = min(N, ch * _START_CHECK_CHUNK)
        _check_starts_range!(wk, starts, p, lo, hi, m, n)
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
    # Validate start dimensions synchronously so DimensionMismatch is never wrapped in TaskFailedException.
    for i in eachindex(starts)
        _check_start(starts[i], n)
    end
    if WASM_BUILD || N < 32 || Base.has_offset_axes(starts)
        invalid = Int[]
        u, J = Vector{ComplexF64}(undef, m), Matrix{ComplexF64}(undef, m, n)
        p_c = p === nothing ? nothing : (p isa Vector{ComplexF64} ? p : Vector{ComplexF64}(p))
        for i in eachindex(starts)
            x = starts[i]
            y = x isa Vector{ComplexF64} ? x : Vector{ComplexF64}(x)
            _valid_start_rows!(u, J, F, y, p_c) || push!(invalid, i)
        end
        return invalid
    end
    return @cold _invalid_starts_batch(F, starts, p, m, n, N, workers)::Vector{Int}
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
