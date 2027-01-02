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
            add!(i + 1, k - e)
        end
        return
    end
    for k in 0:d
        add!(1, k)
    end
    return out
end

function _jet_shape(m, n, d)
    cols = binomial(big(n + d), d)
    rows = binomial(big(n + d - 1), d - 1) * m
    return rows, cols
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
function _shifted_poly_terms(
        f::Expression, vars::Vector{Variable}, a::AbstractVector{T},
        max_order::Int, rtol::Float64
    ) where {T}
    E, C = exponents_coefficients(f, vars)
    n = length(vars)
    acc = Dict{NTuple{n, Int}, T}()
    for j in eachindex(C)
        coeff = _to_macaulay_scalar(T, C[j])
        iszero(coeff) && continue
        # Multiply univariate expansions (a_k + x_k)^{e_k} truncated to total degree <= max_order.
        cur = Dict{NTuple{n, Int}, T}(ntuple(_ -> 0, n) => coeff)
        for k in 1:n
            ek = Int(E[k, j])
            ek == 0 && continue
            ak = a[k]
            pmax = min(ek, max_order)
            bterms = Vector{Tuple{Int, T}}()
            for p in 0:pmax
                bcoef = ek <= 62 ? _to_macaulay_scalar(T, binomial(ek, p)) :
                    _to_macaulay_scalar(T, binomial(big(ek), p))
                val = bcoef * (ek == p ? one(T) : ak^(ek - p))
                iszero(val) || push!(bterms, (p, val))
            end
            nxt = Dict{NTuple{n, Int}, T}()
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
    scale == 0.0 && return Tuple{NTuple{n, Int}, T}[]
    inv_scale = inv(T(scale))
    out = Tuple{NTuple{n, Int}, T}[]
    for (e, c) in acc
        if Float64(abs(c)) > rtol * scale
            push!(out, (e, c * inv_scale))
        end
    end
    return out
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
    return M
end

function _local_algebra(
        F, point::AbstractVector; max_order::Int = 6,
        rtol::Union{Nothing, Real} = nothing, max_entries::Int = 10^7,
        mult_bound::Union{Nothing, Int} = nothing, precision::Symbol = :f64,
        second_point::Union{Nothing, AbstractVector} = nothing, ratio_tol::Real = 0.99
    )
    sys = _geometry_system(F)
    vars = variables(sys)
    n = length(vars)
    length(point) == n || throw(DimensionMismatch("invalid point"))
    user_rtol = isnothing(rtol) ? 1.0e-10 : Float64(rtol)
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
        spec_chk = Certification.row_scale_spec(sys)
        r_pt = Certification.dd_scaled_residual(
            spec_chk, ComplexDF64.(point),
            Vector{ComplexDF64}(undef, size(sys, 1))
        )
        r_pt <= 1.0e-55 ? 1.0e-18 : 1.0e-10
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
            rr = _dd_rrqr_nullspace(
                M1; rtol = eff_rtol, second_M = M2,
                ratio_tol = Float64(ratio_tol)
            )
            dual = ComplexF64.(rr.nullspace)
            last_sv_gap = rr.sv_gap
        else
            if isnothing(M2)
                F_svd = LA.svd(M1; full = size(M1, 1) < size(M1, 2))
                s1 = F_svd.S
                rk = isempty(s1) || s1[1] == 0.0 ? 0 : count(v -> v > eff_rtol * s1[1], s1)
                last_sv_gap = (0 < rk < length(s1)) ? (s1[rk] / max(s1[rk + 1], 1.0e-300)) :
                    (rk == 0 ? 1.0 : Inf)
                dual = Matrix(F_svd.V[:, (rk + 1):end])
            else
                F_svd1 = LA.svd(M1; full = size(M1, 1) < size(M1, 2))
                s1 = F_svd1.S
                s2 = LA.svdvals(M2)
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
                last_sv_gap = (0 < rk < length(s1)) ? (s1[rk] / max(s1[rk + 1], 1.0e-300)) :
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
            return (;
                dimensions, hilbert, indices, dual,
                multiplicity = nothing, isolated = false, sv_gap = last_sv_gap,
                status = :non_isolated_early,
            )
        end
        if stable || d == max_order
            return (;
                dimensions, hilbert, indices, dual,
                multiplicity = stable ? last(dimensions) : nothing,
                isolated = stable ? true : nothing,
                sv_gap = last_sv_gap,
                status = stable ? :numerically_stable : :truncated,
            )
        end
    end
    return
end

local_algebra(W::WitnessSet, i::Int = 1; kwargs...) =
    local_algebra(HCCore.sliced_system(W.system, W.slice), W.points[i]; kwargs...)

"""
    LocalAlgebra

The result of [`local_algebra`](@ref). It contains the following fields:

* `multiplicity`: the multiplicity of the point, or `nothing` if it could not be determined.
* `isolated`: whether the point is isolated, or `nothing` if this is not known.
* `status`: one of `:numerically_stable`, `:truncated` or `:non_isolated_early`.
* `dimensions`: the dimension of the dual space up to each order.
* `hilbert`: the local Hilbert function.
* `dual`: a basis of the dual space. The columns are the coefficients with respect to the differential operators `∂ᵃ/a!`.
* `indices`: the exponents `a`.
* `sv_gap`: the gap between the singular values that determines the rank.
* `point` and `variables`.
"""
@named_result LocalAlgebra
export LocalAlgebra

"""
    local_algebra(F, point; options...)
    local_algebra(W::WitnessSet, i = 1; options...)

Computes the local Hilbert function of `F` at `point` from the kernels of Macaulay matrices. If the dimension of the kernel does not increase from one order
to the next, the point is isolated and the dimension is its multiplicity. If this does not happen up to order `max_order`,
the multiplicity is `nothing`. Note that the ranks are computed numerically. Returns a [`LocalAlgebra`](@ref).

For a witness set `W` the system is intersected with the linear subspace of `W`, and the `i`-th witness point is used. If `W` is irreducible, the multiplicity is the same
at every witness point, and `local_algebra(W)` gives the multiplicity of the component. Otherwise, it is the multiplicity of the component that contains the point.

### Options

* `max_order = 6`: the maximal order of the Macaulay matrices.
* `rtol = 1e-10`: the relative tolerance for the numerical rank.
* `max_entries = 10^7`: the maximal number of entries of a Macaulay matrix.
* `mult_bound = nothing`: an upper bound for the multiplicity of an isolated point. If the dimension exceeds this bound, the computation stops with `isolated = false` and `status = :non_isolated_early`.
* `precision = :f64`: if `:dd`, double-double arithmetic is used.
* `second_point = nothing`: a second approximation of the same point. The singular values at both points are compared to determine the rank.
* `ratio_tol = 0.99`: the tolerance for this comparison.

### Example
```julia
@var x y
W = witness_set(System([(y - x^2)^2], [x, y]); dim = 1)
local_algebra(W).multiplicity # 2
```
"""
function local_algebra(W::WitnessSet, point::AbstractVector; seed::Integer = 0, kwargs...)
    point in W || throw(ArgumentError("the point is not on the variety of the witness set"))
    point = HCCore.on_chart(W, point)
    L = rand_subspace(_Point(point); codim = dim(W), real = false, rng = Random.Xoshiro(UInt64(seed)))
    return local_algebra(HCCore.sliced_system(W.system, L), point; kwargs...)
end
function local_algebra(F, point::AbstractVector; kwargs...)
    r = _local_algebra(F, point; kwargs...)
    return LocalAlgebra(
        merge(
            r, (;
                point = collect(point),
                variables = string.(variables(_geometry_system(F))),
            )
        )
    )
end

# Reduced echelon form of the functionals (rows), pivoting on the monomials of
# highest order first. Each functional then has its own leading monomial.
function _echelon_dual(dual::AbstractMatrix, tol = 1.0e-8)
    B = Matrix{ComplexF64}(transpose(dual))
    k, N = size(B)
    scale = maximum(abs, B; init = 0.0)
    row = 1
    for col in N:-1:1
        row > k && break
        piv = argmax(abs.(view(B, row:k, col))) + row - 1
        abs(B[piv, col]) <= tol * scale && continue
        B[row, :], B[piv, :] = B[piv, :], B[row, :]
        B[row, :] ./= B[row, col]
        for i in 1:k
            i == row && continue
            B[i, :] .-= B[i, col] .* B[row, :]
        end
        row += 1
    end
    B[abs.(B) .<= tol * max(scale, 1.0)] .= 0
    return B
end

function _monomial_string(a, vars)
    s = join(("∂" * vars[i] * (e > 1 ? _superscript(e) : "") for (i, e) in enumerate(a) if e > 0), "")
    return isempty(s) ? "1" : s
end
_superscript(e::Integer) = map(c -> "⁰¹²³⁴⁵⁶⁷⁸⁹"[nextind("⁰¹²³⁴⁵⁶⁷⁸⁹", 0, c - '0' + 1)], string(e))

function _coefficient_string(c::Complex)
    c ≈ 1 && return ""
    c ≈ -1 && return "-"
    r = abs(imag(c)) <= 1.0e-8 * abs(c) ? Printing.num(real(c)) :
        "(" * Printing.num(real(c)) * (imag(c) < 0 ? " - " : " + ") * Printing.num(abs(imag(c))) * "im)"
    return r * "·"
end

function _functional_string(b::AbstractVector, indices, vars; maxterms::Int = 4)
    nz = [j for j in eachindex(b) if !iszero(b[j])]
    sort!(nz; by = j -> (sum(indices[j]), j))
    terms = String[]
    for j in Iterators.take(nz, maxterms)
        t = _coefficient_string(b[j]) * _monomial_string(indices[j], vars)
        isempty(terms) || (t = startswith(t, "-") ? "- " * t[nextind(t, 1):end] : "+ " * t)
        push!(terms, t)
    end
    length(nz) > maxterms && push!(terms, "+ …")
    return join(terms, " ")
end

Base.show(io::IO, A::LocalAlgebra) = print(
    io, "LocalAlgebra(",
    isnothing(A.multiplicity) ? "multiplicity unknown" : "multiplicity $(A.multiplicity)",
    ", :", A.status, ")"
)

function Base.show(io::IO, ::MIME"text/plain", A::LocalAlgebra)
    return Printing.block(io) do io
        Printing.header(io, "Local algebra at " * Printing.point_string(A.point))
        if A.status === :numerically_stable
            println(io, "• multiplicity: ", A.multiplicity, " (isolated)")
        elseif A.status === :non_isolated_early
            Printing.warnln(io, "• not isolated: the dual space exceeds mult_bound")
        else
            Printing.warnln(
                io, "• truncated: the dimensions did not stabilize up to order " *
                    string(length(A.dimensions) - 1)
            )
        end
        println(io, "• Hilbert function: ", join(A.hilbert, ", "))
        println(io, "• dual space dimension by order: ", join(A.dimensions, ", "))
        isfinite(A.sv_gap) && println(
            io, "• singular value gap: ",
            A.sv_gap >= 1.0e200 ? "exact" : Printing.num(A.sv_gap)
        )
        k = size(A.dual, 2)
        println(io, "• dual basis (∂ᵃ/a!), ", Printing.count_string(k, "functional"), ":")
        B = _echelon_dual(A.dual)
        rows = sort(
            collect(1:size(B, 1)); by = i -> begin
                nz = findall(!iszero, B[i, :])
                isempty(nz) ? 0 : maximum(j -> sum(A.indices[j]), nz)
            end
        )
        # Keep the block short: at most 6 functionals, each clipped to the terminal width.
        width = displaysize(io)[2] - 4
        for i in Iterators.take(rows, 6)
            f = _functional_string(view(B, i, :), A.indices, A.variables; maxterms = 4)
            if textwidth(f) > width
                f = first(f, max(width - 1, 10)) * "…"
            end
            println(io, "   ", f)
        end
        k > 6 && println(io, "   ⋮ (", k - 6, " more, see `.dual` and `.indices`)")
    end
end

export local_branches

"""
    local_branches(F, point; radius, neighborhood, options...)

Computes the local branches of an affine curve at `point`. For this, we consider a random linear projection of the curve to a line. The points of a fiber close to `point` are tracked
along a circle around the image of `point`. Each cycle of the resulting permutation corresponds to a local branch. The curve must be a complete intersection. Returns a [`LocalBranches`](@ref).

The radius should be so small that the circle does not enclose further critical values. This is not checked, so the result should be compared with the result for a smaller radius.

### Options

* `radius`: the radius of the circle.
* `neighborhood`: only points of the fiber whose distance to `point` is smaller than this value are used.
* `steps = 16`: the number of line segments which approximate the circle.
* `seed = 0`: the random seed.
"""
function local_branches(
        F, point::AbstractVector; radius::Real, neighborhood::Real,
        steps::Int = 16, seed::Integer = 0,
        threading::Bool = true, workers::Int = default_workers(threading),
        checkpoints = nothing, checkpoint_revision::Int = 1, batch_size::Int = 64
    )
    sys = reduced_support(_geometry_system(F))
    m, n = size(sys)
    m == n - 1 || throw(ArgumentError("expected a complete intersection curve"))
    _on_system(sys, point) || throw(ArgumentError("point is off the curve"))
    steps >= 3 && radius > 0 && neighborhood > 0 || throw(ArgumentError("invalid loop"))
    rng = Random.Xoshiro(seed)
    a = randn(rng, ComplexF64, n)
    a ./= LinearAlgebra.norm(a)
    offset = sum(a .* point)
    L = LinearSubspace(reshape(a, 1, n), [offset + radius])
    W, report = _direct_slice(
        sys, sys, L, rng; start_system = :total_degree, seed,
        workers, checkpoints, checkpoint_revision, batch_size, max_paths = typemax(Int)
    )
    xs = filter(x -> LinearAlgebra.norm(x - point) < neighborhood, W.points)
    isempty(xs) && throw(ArgumentError("no regular witnesses inside the neighborhood"))
    p = _aux(:projection_parameter, variables(sys))
    family = System([expressions(sys); sum(a .* variables(sys)) - p], variables(sys), [p])
    path = ComplexF64[offset + radius * cispi(2j / steps) for j in 0:(steps - 1)]
    push!(path, first(path))
    opts = (; workers, batch_size, revision = checkpoint_revision)
    store = isnothing(checkpoints) ? MemoryCheckpoints() : checkpoints
    run = checkpointed_certify_paths(store, family, xs, path; opts...)
    prob = CertifiedPathTracking.prepare_certified_problem(family)
    ok, _, base = CertifiedPathTracking.certify_disjoint_base_fiber(prob, xs, Any[first(path)]; workers)
    ok || throw(ArgumentError("cannot separate local witnesses"))
    ws = CertifiedTrackerWorkspace(prob)
    perm = [CertifiedPathTracking.match_end_box_to_base(ws, b, base, Any[first(path)], 1024) for b in run.boxes]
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
    return LocalBranches(
        (;
            points = xs, permutation = perm, cycles, history = run.history, report,
            family, projection = a,
            point = collect(point), radius = Float64(radius), neighborhood = Float64(neighborhood),
        )
    )
end

"""
    LocalBranches

The result of [`local_branches`](@ref). The fields are `points` (the points of the fiber close to `point`), `permutation`
(the permutation given by the loop), `cycles` (one cycle for every local branch), `history`, `report`,
`point`, `radius`, `neighborhood`, `family` and `projection` (the curve intersected with `projection ⋅ x = s`).
"""
@named_result LocalBranches
export LocalBranches

Base.show(io::IO, B::LocalBranches) = print(
    io, "LocalBranches(",
    Printing.count_string(length(B.cycles), "branch"), ")"
)

function Base.show(io::IO, ::MIME"text/plain", B::LocalBranches)
    return Printing.block(io) do io
        Printing.header(io, "Local branches at " * Printing.point_string(B.point))
        println(
            io, "• ", Printing.count_string(length(B.cycles), "local branch"), " through ",
            Printing.count_string(length(B.points), "local fiber point")
        )
        lens = sort(length.(B.cycles); rev = true)
        println(io, "• cycle lengths (winding numbers): ", join(lens, ", "))
        println(io, "• loop of radius ", B.radius, ", fiber within distance ", B.neighborhood)
        print(io, "• monodromy permutation: ", Printing.short_list(B.permutation; max = 20))
    end
end
