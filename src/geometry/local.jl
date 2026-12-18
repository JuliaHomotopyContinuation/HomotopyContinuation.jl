# Graded indices for the truncated Taylor ring. Generate only terms of total
# degree <= d. A Cartesian product of n copies of 0:d grows too quickly.
function _jet_indices(n, d)
    out = Tuple[]
    a = zeros(Int, n)
    function add!(i, k)
        if i == n
            a[i] = k
            push!(out, Tuple(a))
            return
        end
        for e in 0:k
            a[i] = e
            add!(i+1, k-e)
        end
    end
    for k in 0:d
        add!(1, k)
    end
    out
end

function _jet_shape(m, n, d)
    cols = binomial(big(n+d), d)
    rows = binomial(big(n+d-1), d-1)*m
    rows, cols
end

_to_macaulay_scalar(::Type{ComplexF64}, c) = ComplexF64(c)
function _to_macaulay_scalar(::Type{ComplexDF64}, c)
    if c isa ModelKit.Symbolic
        v = ModelKit.to_number(c)
        return (isnothing(v) || v isa ModelKit.Symbolic) ?
            ComplexDF64(ComplexF64(c)) : _to_macaulay_scalar(ComplexDF64, v)
    elseif c isa Complex
        return ComplexDF64(Float64x2(real(c)), Float64x2(imag(c)))
    elseif c isa Real
        return ComplexDF64(Float64x2(c), zero(Float64x2))
    else
        return ComplexDF64(ComplexF64(c))
    end
end

# Exact truncated Taylor shift of a polynomial `f(x)` around `a` in precision `T`
# (`ComplexF64` or `ComplexDF64`) keeping only terms of total degree `1 <= |α| <= max_order`.
# Avoids Float64 cancellation when shifting around large or high-multiplicity points.
function _shifted_poly_terms(f::Expression, vars::Vector{Variable}, a::AbstractVector{T},
        max_order::Int, rtol::Float64) where {T}
    E, C = exponents_coefficients(f, vars)
    n = length(vars)
    acc = Dict{NTuple{n,Int},T}()
    for j in eachindex(C)
        coeff = _to_macaulay_scalar(T, C[j])
        iszero(coeff) && continue
        # Multiply univariate expansions (a_k + x_k)^{e_k} truncated to total degree <= max_order.
        cur = Dict{NTuple{n,Int},T}(ntuple(_ -> 0, n) => coeff)
        for k in 1:n
            ek = Int(E[k, j])
            ek == 0 && continue
            ak = a[k]
            pmax = min(ek, max_order)
            bterms = Vector{Tuple{Int,T}}()
            for p in 0:pmax
                bcoef = ek <= 62 ? _to_macaulay_scalar(T, binomial(ek, p)) :
                    _to_macaulay_scalar(T, binomial(big(ek), p))
                val = bcoef * (ek == p ? one(T) : ak^(ek - p))
                iszero(val) || push!(bterms, (p, val))
            end
            nxt = Dict{NTuple{n,Int},T}()
            for (deg_tup, c0) in cur
                s0 = sum(deg_tup)
                for (p, bp) in bterms
                    s0 + p > max_order && continue
                    nt = Base.setindex(deg_tup, deg_tup[k] + p, k)
                    nxt[nt] = get(nxt, nt, zero(T)) + c0 * bp
                end
            end
            cur = nxt
            isempty(cur) && break
        end
        for (deg_tup, val) in cur
            sum(deg_tup) == 0 && continue
            acc[deg_tup] = get(acc, deg_tup, zero(T)) + val
        end
    end
    scale = maximum(v -> Float64(abs(v)), values(acc); init = 0.0)
    scale == 0.0 && return Tuple{NTuple{n,Int},T}[]
    inv_scale = inv(T(scale))
    out = Tuple{NTuple{n,Int},T}[]
    for (e, c) in acc
        if Float64(abs(c)) > rtol * scale
            push!(out, (e, c * inv_scale))
        end
    end
    out
end

function _build_macaulay_matrix(::Type{T}, coeffs, indices, pos, rows::Int, cols::Int, d::Int) where {T}
    M = zeros(T, rows, cols)
    row = 0
    for a in indices
        sum(a) == d && break
        for terms in coeffs
            row += 1
            for (e, c) in terms
                j = get(pos, a .+ e, 0)
                j == 0 || (M[row, j] = c)
            end
        end
    end
    M
end

"""
    local_algebra(F, point; max_order=6, rtol=1e-10, max_entries=10^7,
                  mult_bound=nothing, precision=:f64, second_point=nothing, ratio_tol=0.99)
    local_algebra(W, i=1; ...)

Estimate the local Hilbert function from truncated Macaulay matrices.
The kernel gives the corresponding differential functionals in the
divided-power basis. A stable numerical dimension estimates the isolated
multiplicity. Return `nothing` if the dimension has not stabilized.
Pass `mult_bound` to enable Bertini-style early-cutout non-isolation detection
(returns `isolated = false, status = :non_isolated_early` as soon as the
cumulative Hilbert dimension exceeds `mult_bound` or `mult_bound < 1 + corank`).
Pass `precision = :dd` for `ComplexDF64` Taylor shifts and rank-revealing QR,
and optionally `second_point` for a two-approximation singular-value ratio test.
"""
function local_algebra(F, point::AbstractVector; max_order::Int = 6,
    rtol::Union{Nothing,Real} = nothing, max_entries::Int = 10^7,
    mult_bound::Union{Nothing,Int} = nothing, precision::Symbol = :f64,
    second_point::Union{Nothing,AbstractVector} = nothing, ratio_tol::Real = 0.99)
    sys = _geometry_system(F)
    vars = variables(sys)
    n = length(vars)
    length(point) == n || throw(DimensionMismatch("invalid point"))
    user_rtol = isnothing(rtol) ? 1e-10 : Float64(rtol)
    max_order >= 1 && 0 < user_rtol < 1 || throw(ArgumentError("invalid order or tolerance"))
    precision in (:f64, :dd) || throw(ArgumentError("precision must be :f64 or :dd"))
    !isnothing(second_point) && length(second_point) != n &&
        throw(DimensionMismatch("invalid second_point"))
    _on_system(sys, point; tol = user_rtol) ||
        throw(ArgumentError("point is off the equations"))

    use_dd = precision === :dd
    T = use_dd ? ComplexDF64 : ComplexF64
    a1 = T[T(z) for z in point]
    a2 = isnothing(second_point) ? nothing : T[T(z) for z in second_point]
    # Honor any caller-supplied `rtol` strictly. When `rtol === nothing` in `:dd` mode,
    # tighten to `1e-18` only if the point is exact/DD-accurate (`r_pt <= 1e-55`, safely
    # below even 4th-order vanishing of a Float64 ~1e-12 endgame approximation).
    eff_rtol = if use_dd && isnothing(rtol)
        spec_chk = _row_scale_spec(sys)
        r_pt = _dd_scaled_residual(spec_chk, ComplexDF64.(point),
            Vector{ComplexDF64}(undef, size(sys, 1)))
        r_pt <= 1e-55 ? 1e-18 : 1e-10
    else
        user_rtol
    end
    exprs = ModelKit.inline_defs(sys)
    coeffs1 = [_shifted_poly_terms(f, vars, a1, max_order, eff_rtol) for f in exprs]
    coeffs2 = isnothing(a2) ? nothing :
        [_shifted_poly_terms(f, vars, a2, max_order, eff_rtol) for f in exprs]

    dimensions = [1]
    last_sv_gap = Inf
    for d in 1:max_order
        rows, cols = _jet_shape(length(coeffs1), n, d)
        max(rows, cols) * cols <= max_entries ||
            throw(ArgumentError("local algebra exceeds max_entries at order $d"))
        indices = _jet_indices(n, d)
        pos = Dict(a => i for (i, a) in enumerate(indices))
        M1 = _build_macaulay_matrix(T, coeffs1, indices, pos, Int(rows), Int(cols), d)
        M2 = isnothing(coeffs2) ? nothing :
            _build_macaulay_matrix(T, coeffs2, indices, pos, Int(rows), Int(cols), d)
        if use_dd
            rr = _dd_rrqr_nullspace(M1; rtol = eff_rtol, second_M = M2,
                ratio_tol = Float64(ratio_tol))
            dual = ComplexF64.(rr.nullspace)
            last_sv_gap = rr.sv_gap
        else
            if isnothing(M2)
                F_svd = _svd(M1; full = size(M1, 1) < size(M1, 2))
                s1 = F_svd.S
                rk = isempty(s1) || s1[1] == 0.0 ? 0 : count(v -> v > eff_rtol * s1[1], s1)
                last_sv_gap = (0 < rk < length(s1)) ? (s1[rk] / max(s1[rk + 1], 1e-300)) :
                    (rk == 0 ? 1.0 : Inf)
                dual = Matrix(F_svd.V[:, (rk + 1):end])
            else
                F_svd1 = _svd(M1; full = size(M1, 1) < size(M1, 2))
                s1 = F_svd1.S
                s2 = _svdvals(M2)
                scale = max(isempty(s1) ? 0.0 : s1[1], isempty(s2) ? 0.0 : s2[1])
                klen = min(length(s1), length(s2))
                rk = 0
                if scale > 0.0
                    for k in 1:klen
                        hi, lo = max(s1[k], s2[k]), min(s1[k], s2[k])
                        if hi > eff_rtol * scale && (lo / hi) > Float64(ratio_tol)
                            rk = k
                        else
                            break
                        end
                    end
                end
                last_sv_gap = (0 < rk < length(s1)) ? (s1[rk] / max(s1[rk + 1], 1e-300)) :
                    (rk == 0 ? 1.0 : Inf)
                dual = Matrix(F_svd1.V[:, (rk + 1):end])
            end
        end
        push!(dimensions, size(dual, 2))
        hilbert = [1; diff(dimensions)]
        stable = dimensions[end] == dimensions[end - 1]
        # Bertini early-cutout LDT: prove non-isolation as soon as multiplicity exceeds mult_bound
        # (including fast order-1 check `mult_bound < 1 + corank`), without waiting for stabilization.
        if !isnothing(mult_bound) && !stable && dimensions[end] > mult_bound
            return (; dimensions, hilbert, indices, dual,
                multiplicity = nothing, isolated = false, sv_gap = last_sv_gap,
                status = :non_isolated_early)
        end
        if stable || d == max_order
            return (; dimensions, hilbert, indices, dual,
                multiplicity = stable ? last(dimensions) : nothing,
                isolated = stable ? true : nothing,
                sv_gap = last_sv_gap,
                status = stable ? :numerically_stable : :truncated)
        end
    end
end

local_algebra(W::WitnessSet, i::Int = 1; kwargs...) =
    local_algebra(_sliced_system(W.system, W.slice), W.points[i]; kwargs...)

export local_branches

"""
    local_branches(F, point; radius, neighborhood, steps=16, seed=0, ...)

Track a local generic linear projection around a circle for an affine curve.
The neighborhood selects the local fiber. The output cycles estimate local
branches. Check stability with smaller radii. A sampled neighborhood alone
cannot certify that the circle encloses only one critical value.
"""
function local_branches(F, point::AbstractVector; radius::Real, neighborhood::Real,
    steps::Int = 16, seed::Integer = 0, workers::Int = 1,
    checkpoints = nothing, checkpoint_revision::Int = 1, batch_size::Int = 64)
    sys = reduced_support(_geometry_system(F))
    m, n = size(sys)
    m == n-1 || throw(ArgumentError("expected a complete intersection curve"))
    _on_system(sys, point) || throw(ArgumentError("point is off the curve"))
    steps >= 3 && radius > 0 && neighborhood > 0 || throw(ArgumentError("invalid loop"))
    rng = Random.Xoshiro(seed)
    a = randn(rng, ComplexF64, n)
    a ./= LinearAlgebra.norm(a)
    offset = sum(a .* point)
    L = LinearSubspace(reshape(a,1,n), [offset + radius])
    W, report = _direct_slice(sys, sys, L, rng; start_system = :total_degree, seed,
        workers, checkpoints, checkpoint_revision, batch_size, max_paths = typemax(Int))
    xs = filter(x -> LinearAlgebra.norm(x - point) < neighborhood, W.points)
    isempty(xs) && throw(ArgumentError("no regular witnesses inside the neighborhood"))
    p = _aux(:projection_parameter, variables(sys))
    family = System([expressions(sys); sum(a .* variables(sys)) - p], variables(sys), [p])
    path = ComplexF64[offset + radius*cispi(2j/steps) for j in 0:(steps-1)]
    push!(path, first(path))
    opts = (; workers, batch_size, revision = checkpoint_revision)
    store = isnothing(checkpoints) ? MemoryCheckpoints() : checkpoints
    run = checkpointed_certify_paths(store, family, xs, path; opts...)
    prob = _prepare_certified_problem(family)
    ok, _, base = _certify_disjoint_base_fiber(prob, xs, Any[first(path)]; workers)
    ok || throw(ArgumentError("cannot separate local witnesses"))
    ws = CertifiedTrackerWorkspace(prob)
    perm = [_match_end_box_to_base(ws, b, base, Any[first(path)], 1024) for b in run.boxes]
    sort(perm) == collect(eachindex(xs)) || throw(ArgumentError("the local fiber did not close"))
    cycles = Vector{Int}[]
    seen = falses(length(xs))
    for j in eachindex(xs)
        seen[j] && continue
        cycle = Int[]
        k = j
        while !seen[k]
            push!(cycle, k)
            seen[k] = true
            k = perm[k]
        end
        push!(cycles, cycle)
    end
    (; points = xs, permutation = perm, cycles, history = run.history, report)
end
