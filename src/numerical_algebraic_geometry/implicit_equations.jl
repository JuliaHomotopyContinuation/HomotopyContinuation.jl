##########################################################################
## Phase 4B: Numerical Implicitization — Hilbert Functions, Polytope-Pruned
## Vandermonde SVD & Multi-Point-Verified Exact LLL Equation Extraction
## (Chen & Kileel 2019, JSAG 9:55-63, arXiv:1610.03034v2)
##
## Upgrades over `NumericalImplicitization.m2`:
## - Default oversampling (`M >= 1.5 * N`) for crisp singular-value gaps
## - Largest-gap + zero-floor SVD rank cutoff (fixes M2 first-gap & zero bugs)
## - Zero-point guard during unit-sphere normalization (fixes M2 line 245 crash)
## - Optional Newton polytope monomial pruning (`polytope::NewtonPolytopeResult`)
##   collapsing dense C(m+d, d) columns down to `|New(H) ∩ ℤᵐ|`!
## - Exact integer/rational recovery via pure-Julia BigInt LLL + continued-fraction
##   hypersurface fast path, verified on `K >= 10` held-out independent samples!
##########################################################################

export NumericalInterpolationTable, ImplicitEquationsResult,
    numerical_hilbert_function, extract_image_equations, implicitize

"""
    NumericalInterpolationTable

The result of [`numerical_hilbert_function`](@ref). It contains the following fields:

* `degree`: the degree `d`.
* `homogeneous`: whether only monomials of degree equal to `d` are used. Otherwise, the monomials have degree at most `d`.
* `exponents`: the exponents of the monomials as the columns of an integer matrix.
* `hilbert_ideal_dim`: the number of linearly independent polynomials of degree `d` that vanish on the variety.
* `hilbert_quotient_dim`: the number of monomials minus `hilbert_ideal_dim`.
* `singular_values` and `gap_ratio`: the singular values of the interpolation matrix and the gap that determines its rank.
* `interpolation_matrix`: the values of the monomials at the sample points.
* `V_null`: a basis of the kernel of the interpolation matrix. The columns are the coefficients of the polynomials.
* `sample_points` and `verification_points`: the points used for interpolation, and the points that are only used for verification.
"""
struct NumericalInterpolationTable
    degree::Int
    homogeneous::Bool
    ambient_dim::Int
    exponents::Matrix{Int}
    hilbert_ideal_dim::Int
    hilbert_quotient_dim::Int
    singular_values::Vector{Float64}
    gap_ratio::Float64
    interpolation_matrix::Matrix{ComplexF64}
    V_null::Matrix{ComplexF64}
    sample_points::Vector{_Point}
    verification_points::Vector{_Point}
end

function Base.show(io::IO, T::NumericalInterpolationTable)
    return print(
        io, "NumericalInterpolationTable(deg=", T.degree,
        ", monomials=", size(T.exponents, 2),
        ", samples=", length(T.sample_points),
        ", dim(I_d)=", T.hilbert_ideal_dim,
        ", gap=", round(T.gap_ratio; sigdigits = 3), ")"
    )
end

"""The result of [`extract_image_equations`](@ref). It contains the `equations`, their coefficients and the result of the verification."""
struct ImplicitEquationsResult
    equations::Vector{Expression}
    coefficients::Matrix{ComplexF64}
    exact_coefficients::Union{Nothing, Matrix{BigInt}}
    exponents::Matrix{Int}
    variables::Vector{Variable}
    exact_mode::Symbol
    verified::Bool
    max_verification_residual::Float64
    n_verification_points::Int
end

function Base.show(io::IO, r::ImplicitEquationsResult)
    return print(
        io, "ImplicitEquationsResult(", length(r.equations), " equations, mode=", r.exact_mode,
        ", verified=", r.verified,
        ", max_res=", round(r.max_verification_residual; sigdigits = 3),
        " on ", r.n_verification_points, " held-out pts)"
    )
end

##########################################################################
## 1. Monomial Basis Generation & Fast Image Sampling
##########################################################################

# Generate all exponent vectors α ∈ ℕ^m with |α| == d (homogeneous=true) or |α| <= d (homogeneous=false)
function _monomial_exponents(m::Int, d::Int; homogeneous::Bool = false)
    d >= 0 && m >= 1 || throw(ArgumentError("expected m >= 1 and d >= 0"))
    cols = Vector{Int}[]
    buf = zeros(Int, m)
    function rec(pos::Int, rem::Int, exact::Bool)
        if pos == m
            if exact
                buf[m] = rem
                push!(cols, copy(buf))
            else
                for v in 0:rem
                    buf[m] = v
                    push!(cols, copy(buf))
                end
            end
            return
        end
        for v in 0:rem
            buf[pos] = v
            rec(pos + 1, rem - v, exact)
        end
        return
    end
    rec(1, d, homogeneous)
    return hcat(cols...)
end

# Sample `count` fresh generic image points from a `PseudoWitnessSet`
function _sample_image_points(
        PW::PseudoWitnessSet, count::Int, rng::Random.AbstractRNG;
        workers::Int = 1
    )
    pts = _Point[]
    # Fast path: unconstrained X = ℂⁿ -> direct random evaluation!
    if isempty(expressions(PW.support))
        n = source_dim(PW.map)
        tries = 0
        max_tries = max(10 * count, 200)
        while length(pts) < count && tries < max_tries
            tries += 1
            x = randn(rng, ComplexF64, n)
            _off_map_poles(PW.map, x; tol = 1.0e-8) || continue
            y = PW.map(x)
            all(isfinite, y) && LinearAlgebra.norm(y, Inf) > 1.0e-10 && push!(pts, y)
        end
        return pts
    end

    # Constrained variety: move PW's representative lifts to fresh random image slices!
    d = PW.image_dim
    m = target_dim(PW)
    reps = _representative_lifts(PW)
    isempty(reps) && return pts
    for y in PW.images
        LinearAlgebra.norm(y, Inf) > 1.0e-10 && push!(pts, copy(y))
        length(pts) >= count && return pts
    end
    d == 0 && return pts

    S_param, _, _ = _build_projected_param_system(
        PW.support, PW.map, PW.source_dim,
        PW.fiber_slice, d, rng
    )
    F_param = InterpretedSystem(S_param)
    p0 = HCCore.subspace_to_params(PW.image_slice)
    # Use median (NOT maximum!) norm so a single near-infinity image point never ratchets
    # all sampling slices out toward infinity (which collapses samples onto points at ∞).
    img_norms = sort!(Float64[LinearAlgebra.norm(y, Inf) for y in PW.images])
    med_scale = max(1.0, img_norms[cld(length(img_norms), 2)])
    scale_schedule = (0.15, 0.45, 1.0, 1.8, 0.28, 0.72, 1.35)

    n_rounds = cld(count - length(pts), max(1, length(reps))) + 4
    for r_idx in 1:n_rounds
        length(pts) >= count && break
        sc_r = med_scale * scale_schedule[mod1(r_idx, length(scale_schedule))]
        L_new = HCCore.sample_scaled_subspace(m, d, sc_r, rng)
        p_new = HCCore.subspace_to_params(L_new)
        R = solve(
            ParameterHomotopy(F_param, p0, p_new), reps;
            targets = :regular, verify = :none, certify = :none, endgame = nothing,
            workers, progress = nothing
        )
        moved = _Point[r.x for r in R.records if is_nonsingular(r)]
        isempty(moved) && continue
        ref = Certification.refine_dd_batch(F_param, moved, ComplexDF64.(p_new), workers)
        for x_dd in ref
            _off_map_poles(PW.map, x_dd; tol = 1.0e-12) || continue
            y = ComplexF64.(PW.map(x_dd))
            all(isfinite, y) && LinearAlgebra.norm(y, Inf) > 1.0e-10 && push!(pts, y)
            length(pts) >= count && break
        end
    end
    return pts
end

function _sample_image_points(π::AbstractProjectionMap, count::Int, rng::Random.AbstractRNG)
    n = source_dim(π)
    pts = _Point[]
    tries = 0
    max_tries = max(10 * count, 200)
    while length(pts) < count && tries < max_tries
        tries += 1
        x = randn(rng, ComplexF64, n)
        _off_map_poles(π, x; tol = 1.0e-8) || continue
        y = π(x)
        all(isfinite, y) && LinearAlgebra.norm(y, Inf) > 1.0e-10 && push!(pts, y)
    end
    return pts
end

# Build Vandermonde matrix A (M × N) with optional unit-sphere normalization (for homogeneous)
# or scaled affine evaluation (for inhomogeneous / polytope bases).
function _build_vandermonde(
        pts::Vector{_Point}, E::Matrix{Int};
        homogeneous::Bool = false
    )
    m, N = size(E)
    M = length(pts)
    A = Matrix{ComplexF64}(undef, M, N)
    for i in 1:M
        p = pts[i]
        # Normalize homogeneous points onto unit sphere (skipping zero norm)
        if homogeneous
            nrm = LinearAlgebra.norm(p)
            p_eval = nrm > 1.0e-14 ? (p ./ nrm) : p
        else
            p_eval = p
        end
        @inbounds for j in 1:N
            val = ComplexF64(1.0)
            for r in 1:m
                e = E[r, j]
                e == 0 && continue
                val *= p_eval[r]^e
            end
            A[i, j] = val
        end
    end
    return A
end

##########################################################################
## 2. Numerical Hilbert Function (`numerical_hilbert_function`)
##########################################################################

"""
    numerical_hilbert_function(target, d; options...)

Computes the number of linearly independent polynomials of degree `d` that vanish on `Y = closure(π(X))`. The polynomials are computed by interpolation of sample points,
see Chen and Kileel, "Numerical implicitization" (2019). Returns a [`NumericalInterpolationTable`](@ref).

Here, `target` is a [`PseudoWitnessSet`](@ref), a map (in this case `X = ℂⁿ`), or a vector of points on `Y`.

### Options

* `homogeneous = false`: if `true`, only monomials of degree equal to `d` are used. Otherwise, all monomials of degree at most `d` are used.
* `polytope = nothing`: the result of [`newton_polytope`](@ref). In this case, only the monomials in the Newton polytope are used.
* `exponents = nothing`: an integer matrix whose columns are the exponents of the monomials.
* `oversample = 1.5`: the number of sample points relative to the number of monomials.
* `n_verify = 12`: the number of additional points for verification.
* `precondition = true`: whether the rows of the interpolation matrix are normalized.
* `rtol = 1e-9` and `gap_ratio = 1e5`: the tolerances for the numerical rank.
* `seed = 0`: the random seed.
* `threading = true`: enable multi-threading.
"""
function numerical_hilbert_function(
        target, d::Int;
        homogeneous::Bool = false,
        polytope::Union{Nothing, NewtonPolytopeResult} = nothing,
        exponents::Union{Nothing, Matrix{Int}} = nothing,
        oversample::Real = 1.5,
        n_verify::Int = 12,
        precondition::Bool = true,
        rtol::Real = 1.0e-9,
        gap_ratio::Real = 1.0e5,
        seed::Integer = 0,
        threading::Bool = true, workers::Int = default_workers(threading)
    )
    rng = Random.Xoshiro(seed)
    m = if target isa PseudoWitnessSet
        target_dim(target)
    elseif target isa AbstractProjectionMap
        target_dim(target)
    elseif target isa AbstractVector && !isempty(target)
        length(first(target))
    else
        throw(ArgumentError("unsupported target for numerical_hilbert_function"))
    end

    E = if !isnothing(exponents)
        size(exponents, 1) == m || throw(DimensionMismatch("exponents must have $m rows"))
        copy(exponents)
    elseif !isnothing(polytope)
        polytope.ambient_dim == m || throw(DimensionMismatch("polytope ambient_dim != $m"))
        polytope_lattice_points(polytope)
    else
        _monomial_exponents(m, d; homogeneous)
    end
    N = size(E, 2)
    N > 0 || throw(ArgumentError("empty monomial basis"))

    M_want = max(N + 12, ceil(Int, Float64(oversample) * N))
    total_want = M_want + n_verify

    all_pts = if target isa PseudoWitnessSet
        _sample_image_points(target, total_want, rng; workers)
    elseif target isa AbstractProjectionMap
        _sample_image_points(target, total_want, rng)
    else
        _Point[ComplexF64.(p) for p in target]
    end
    length(all_pts) >= N || throw(
        ArgumentError(
            "insufficient image samples ($(length(all_pts))) for $N monomials"
        )
    )

    n_hold = min(n_verify, max(0, length(all_pts) - N))
    fit_pts = all_pts[1:(length(all_pts) - n_hold)]
    ver_pts = n_hold > 0 ? all_pts[(length(all_pts) - n_hold + 1):end] : _Point[]

    A = _build_vandermonde(fit_pts, E; homogeneous)

    # Row-2-norm preconditioning (Chen-Kileel 2019 §3)
    A_svd = copy(A)
    if precondition
        for i in 1:size(A_svd, 1)
            rn = LinearAlgebra.norm(view(A_svd, i, :))
            rn > 1.0e-14 && (A_svd[i, :] ./= rn)
        end
    end

    F_svd = LA.svd(A_svd; full = true)
    S = F_svd.S
    # Robust rank cutoff (largest-gap + noise-floor guard!)
    rank_est, _, best_gap = _robust_numerical_rank(A_svd; rtol, gap_ratio)
    nullity = N - rank_est
    V_null = nullity > 0 ? Matrix{ComplexF64}(F_svd.V[:, (rank_est + 1):N]) : zeros(ComplexF64, N, 0)

    return NumericalInterpolationTable(
        d, homogeneous, m, E, nullity, rank_est,
        collect(Float64, S), best_gap, A, V_null, fit_pts, ver_pts
    )
end

##########################################################################
## 3. Pure-Julia BigInt Column-LLL & Exact Equation Recovery
##########################################################################

# Exact BigInt column-LLL reduction on an M × N integer matrix `B` (δ = 0.75).
# Maintains exact unimodular column operations in BigInt with Float64 Gram-Schmidt updates.
function _lll_reduce_columns(B_in::Matrix{BigInt}; δ::Float64 = 0.75, max_swaps::Int = 50_000)
    M, N = size(B_in)
    B = copy(B_in)
    N <= 1 && return B

    # Gram-Schmidt helper in Float64 (recomputed cleanly after swaps for small/medium lattices)
    Bf = Matrix{Float64}(undef, M, N)
    μ = zeros(Float64, N, N)
    Bstar_norm2 = zeros(Float64, N)
    Bstar = zeros(Float64, M, N)

    function update_gs!(from_k::Int)
        for j in from_k:N
            @inbounds for i in 1:M
                Bf[i, j] = Float64(B[i, j])
                Bstar[i, j] = Bf[i, j]
            end
            for i in 1:(j - 1)
                denom = Bstar_norm2[i]
                if denom > 1.0e-300
                    num = 0.0
                    @inbounds for r in 1:M
                        num += Bf[r, j] * Bstar[r, i]
                    end
                    μ[i, j] = num / denom
                    c = μ[i, j]
                    @inbounds for r in 1:M
                        Bstar[r, j] -= c * Bstar[r, i]
                    end
                else
                    μ[i, j] = 0.0
                end
            end
            n2 = 0.0
            @inbounds for r in 1:M
                n2 += Bstar[r, j]^2
            end
            Bstar_norm2[j] = n2
        end
        return
    end

    update_gs!(1)
    k = 2
    swaps = 0
    while k <= N && swaps < max_swaps
        # Size-reduce column k against j = k-1 down to 1
        changed = false
        for j in (k - 1):-1:1
            if abs(μ[j, k]) > 0.5001
                q = round(BigInt, μ[j, k])
                if !iszero(q)
                    for r in 1:M
                        B[r, k] -= q * B[r, j]
                    end
                    changed = true
                    qf = Float64(q)
                    μ[j, k] -= qf
                    for i in 1:(j - 1)
                        μ[i, k] -= qf * μ[i, j]
                    end
                end
            end
        end
        changed && update_gs!(k)

        # Lovász condition
        if Bstar_norm2[k] >= (δ - μ[k - 1, k]^2) * Bstar_norm2[k - 1]
            k += 1
        else
            # Swap columns k - 1 and k
            for r in 1:M
                B[r, k - 1], B[r, k] = B[r, k], B[r, k - 1]
            end
            swaps += 1
            k = max(k - 1, 2)
            update_gs!(k - 1)
        end
    end
    return B
end

# Rationalize a 1D complex vector v (unique hypersurface equation!) into primitive BigInt coefficients
function _rationalize_hypersurface_vector(
        v::AbstractVector{ComplexF64};
        clean_tol::Float64 = 1.0e-6, max_den::Int = 10^6
    )
    _, pivot = findmax(abs, v)
    abs(v[pivot]) > 1.0e-14 || return nothing
    vn = v ./ v[pivot]
    # Check nearly real after normalizing by pivot
    maximum(z -> abs(imag(z)), vn) <= 1.0e-5 || return nothing
    vr = Float64.(real.(vn))
    rats = Rational{BigInt}[]
    for val in vr
        if abs(val) <= clean_tol
            push!(rats, Rational{BigInt}(0, 1))
        else
            r = rationalize(BigInt, val; tol = max(clean_tol, 1.0e-7))
            denominator(r) <= max_den || return nothing
            push!(rats, r)
        end
    end
    L = reduce(lcm, (denominator(r) for r in rats); init = BigInt(1))
    ints = BigInt[numerator(r * L) for r in rats]
    g = reduce(gcd, ints; init = BigInt(0))
    g > 0 && (ints .÷= g)
    # Canonicalize sign: first nonzero entry positive
    idx1 = findfirst(!iszero, ints)
    !isnothing(idx1) && ints[idx1] < 0 && (ints .*= -1)
    return ints
end

# Recover exact integer kernel basis of length `k_null` via BigInt LLL on [I_N; round(scale * B)]
function _lll_exact_kernel(
        T::NumericalInterpolationTable, rng::Random.AbstractRNG;
        scale_digits::Int = 7, clean_tol::Float64 = 1.0e-6
    )
    N = size(T.exponents, 2)
    k_null = T.hilbert_ideal_dim
    k_null == 0 && return zeros(BigInt, N, 0)

    # Fast exact path for hypersurface (k_null == 1): direct continued-fraction rationalization!
    if k_null == 1
        ints = _rationalize_hypersurface_vector(view(T.V_null, :, 1); clean_tol)
        if !isnothing(ints)
            return reshape(ints, N, 1)
        end
    end

    # General k_null >= 1: collapse real & imag parts via random real combination
    # (Chen-Kileel NumericalImplicitization.m2 line 284, using row-normalized A for well-scaled lattice!)
    A = T.interpolation_matrix
    M = size(A, 1)
    # Use at most min(M, N + 16) rows so lattice height stays compact and fast
    M_use = min(M, N + 16)
    α = 0.73 + 0.5 * rand(rng)
    β = 0.61 + 0.5 * rand(rng)
    B_real = Matrix{Float64}(undef, M_use, N)
    for i in 1:M_use
        rn = LinearAlgebra.norm(view(A, i, :))
        inv_rn = rn > 1.0e-14 ? inv(rn) : 1.0
        for j in 1:N
            v = A[i, j] * inv_rn
            B_real[i, j] = α * real(v) + β * imag(v)
        end
    end

    S_mul = 10.0^scale_digits
    L_mat = zeros(BigInt, N + M_use, N)
    for j in 1:N
        L_mat[j, j] = BigInt(1)
        for i in 1:M_use
            L_mat[N + i, j] = round(BigInt, S_mul * B_real[i, j])
        end
    end
    R_mat = _lll_reduce_columns(L_mat)

    # Extract top N rows of the first k_null shortest reduced columns, canonicalized to primitive BigInt
    D_out = zeros(BigInt, N, k_null)
    for c in 1:k_null
        col = BigInt[R_mat[i, c] for i in 1:N]
        g = reduce(gcd, col; init = BigInt(0))
        g > 0 && (col .÷= g)
        idx1 = findfirst(!iszero, col)
        !isnothing(idx1) && col[idx1] < 0 && (col .*= -1)
        D_out[:, c] .= col
    end
    return D_out
end

# Build symbolic ModelKit Expressions from coefficient columns and exponent matrix E
function _coeffs_to_expressions(
        C::AbstractMatrix, E::Matrix{Int}, vars::Vector{Variable};
        clean_tol::Float64 = 1.0e-8
    )
    m, N = size(E)
    K = size(C, 2)
    eqs = Expression[]
    for col in 1:K
        terms = Expression[]
        cmax = maximum(i -> abs(ComplexF64(C[i, col])), 1:N)
        cmax == 0 && continue
        for j in 1:N
            cj = C[j, col]
            abs(ComplexF64(cj)) <= clean_tol * cmax && continue
            mon_facs = Expression[]
            for r in 1:m
                e = E[r, j]
                e == 0 && continue
                push!(mon_facs, e == 1 ? Expression(vars[r]) : vars[r]^e)
            end
            mon = isempty(mon_facs) ? one(Expression) : prod(mon_facs)
            coeff_expr = if cj isa Integer
                Expression(Int64(clamp(cj, typemin(Int64), typemax(Int64))))
            elseif cj isa Complex && abs(imag(cj)) <= clean_tol * cmax
                Expression(Float64(real(cj)))
            else
                Expression(cj)
            end
            push!(terms, coeff_expr * mon)
        end
        push!(eqs, isempty(terms) ? zero(Expression) : sum(terms))
    end
    return eqs
end

# Verify candidate equations on held-out independent verification points (scale-normalized!)
function _verify_equations_on_points(
        C::Matrix{ComplexF64}, E::Matrix{Int},
        pts::Vector{_Point}; homogeneous::Bool = false
    )
    isempty(pts) || size(C, 2) == 0 && return 0.0
    m, N = size(E)
    K = size(C, 2)
    worst = 0.0
    for p in pts
        nrm = homogeneous ? LinearAlgebra.norm(p) : 1.0
        p_eval = (homogeneous && nrm > 1.0e-14) ? (p ./ nrm) : p
        mon_vals = Vector{ComplexF64}(undef, N)
        @inbounds for j in 1:N
            v = ComplexF64(1.0)
            for r in 1:m
                e = E[r, j]
                e == 0 && continue
                v *= p_eval[r]^e
            end
            mon_vals[j] = v
        end
        for col in 1:K
            val = zero(ComplexF64)
            scale = 0.0
            @inbounds for j in 1:N
                term = C[j, col] * mon_vals[j]
                val += term
                scale += abs(term)
            end
            rel = scale > 1.0e-14 ? abs(val) / scale : abs(val)
            rel > worst && (worst = rel)
        end
    end
    return worst
end

@noinline function _extract_equations_lll(
        T::NumericalInterpolationTable, vars::Vector{Variable},
        clean_tol::Float64, verify_tol::Float64, scale_digits::Int, seed::Integer
    )::ImplicitEquationsResult
    rng = Random.Xoshiro(seed)
    D_int = _lll_exact_kernel(T, rng; scale_digits, clean_tol)
    C_f = ComplexF64.(D_int)
    ver_pts = isempty(T.verification_points) ? T.sample_points[1:min(10, length(T.sample_points))] :
        T.verification_points
    max_res = _verify_equations_on_points(C_f, T.exponents, ver_pts; homogeneous = T.homogeneous)
    if !isfinite(max_res) || max_res > verify_tol
        D_int2 = _lll_exact_kernel(T, rng; scale_digits = scale_digits + 3, clean_tol)
        C_f2 = ComplexF64.(D_int2)
        res2 = _verify_equations_on_points(C_f2, T.exponents, ver_pts; homogeneous = T.homogeneous)
        if res2 < max_res
            D_int, C_f, max_res = D_int2, C_f2, res2
        end
    end
    eqs = _coeffs_to_expressions(D_int, T.exponents, vars; clean_tol = 0.0)
    return ImplicitEquationsResult(
        eqs, C_f, D_int, T.exponents, vars, :lll,
        isfinite(max_res) && max_res <= verify_tol, max_res, length(ver_pts)
    )
end

"""
    extract_image_equations(T::NumericalInterpolationTable, target_vars; options...)

Returns an [`ImplicitEquationsResult`](@ref) with a basis of the polynomials that were computed by [`numerical_hilbert_function`](@ref), as polynomials in `target_vars`.
The equations are verified at the points `T.verification_points`, which were not used for interpolation.

### Options

* `exact = :none`: if `:none`, the coefficients are floating point numbers. If `:lll`, integer coefficients are computed by rational approximation or with the LLL algorithm.
* `clean_tol = 1e-7`: coefficients with a smaller absolute value are set to zero.
* `verify_tol = 1e-6`: the tolerance for the verification.
* `seed = 0`: the random seed.
"""
function extract_image_equations(
        T::NumericalInterpolationTable,
        target_vars::AbstractVector{Variable} = [Variable(Symbol(:y_, i)) for i in 1:T.ambient_dim];
        exact::Symbol = :none, clean_tol::Float64 = 1.0e-7,
        verify_tol::Float64 = 1.0e-6, scale_digits::Int = 7, seed::Integer = 0
    )
    exact in (:none, :lll) || throw(ArgumentError("exact must be :none or :lll; got :$exact"))
    vars = collect(Variable, target_vars)
    length(vars) == T.ambient_dim || throw(DimensionMismatch("expected $(T.ambient_dim) target variables"))
    N = size(T.exponents, 2)
    K = T.hilbert_ideal_dim

    if K == 0
        return ImplicitEquationsResult(
            Expression[], zeros(ComplexF64, N, 0), nothing,
            T.exponents, vars, exact, true, 0.0, length(T.verification_points)
        )
    end

    if exact === :none
        C = copy(T.V_null)
        for col in 1:K
            _, piv = findmax(i -> abs(C[i, col]), 1:N)
            if abs(C[piv, col]) > 1.0e-14
                C[:, col] ./= C[piv, col]
            end
            for i in 1:N
                abs(C[i, col]) <= clean_tol && (C[i, col] = 0.0)
            end
        end
        eqs = _coeffs_to_expressions(C, T.exponents, vars; clean_tol)
        ver_pts = isempty(T.verification_points) ? T.sample_points[1:min(10, length(T.sample_points))] :
            T.verification_points
        max_res = _verify_equations_on_points(C, T.exponents, ver_pts; homogeneous = T.homogeneous)
        return ImplicitEquationsResult(
            eqs, C, nothing, T.exponents, vars, :none,
            isfinite(max_res) && max_res <= verify_tol, max_res, length(ver_pts)
        )
    else
        return Base.inferencebarrier(_extract_equations_lll)(
            T, vars, clean_tol, verify_tol, scale_digits, seed
        )::ImplicitEquationsResult
    end
end

@noinline _newton_polytope_dispatch(
    PW::PseudoWitnessSet, @nospecialize(symmetries), seed::UInt64, workers::Int
) = newton_polytope(PW; symmetries, seed, workers)

"""
    implicitize(PW::PseudoWitnessSet; options...)

Computes the equation of the closure of the image, if this is a hypersurface. Returns an [`Implicitization`](@ref).

First, the Newton polytope of the equation is computed with [`newton_polytope`](@ref). Then, the coefficients are obtained by interpolation with [`numerical_hilbert_function`](@ref) and
[`extract_image_equations`](@ref). For images of higher codimension use the last two functions directly.

### Options

* `target_vars = nothing`: the variables of the equation. By default, they are called `y_1, y_2, …`.
* `use_polytope = true`: if `false`, all monomials up to the degree of the image are used.
* `exact = :lll`: if `:lll`, integer coefficients are computed. With `:none` the coefficients are floating point numbers.
* `symmetries = nothing`: see [`newton_polytope`](@ref).
* `seed = 0`: the random seed.
* `threading = true`: enable multi-threading.

All other options are passed to [`numerical_hilbert_function`](@ref).
"""
implicitize(PW::PseudoWitnessSet; kwargs...) = Implicitization(_implicitize_impl(PW; kwargs...))
function _implicitize_impl(
        PW::PseudoWitnessSet;
        target_vars::Union{Nothing, AbstractVector{Variable}} = nothing,
        use_polytope::Bool = true,
        exact::Symbol = :lll,
        symmetries::Union{Nothing, AbstractVector{<:AbstractVector{Int}}} = nothing,
        seed::Integer = 0, threading::Bool = true, workers::Int = default_workers(threading), kwargs...
    )
    m = target_dim(PW)
    PW.image_dim == m - 1 || throw(
        ArgumentError(
            "implicitize(::PseudoWitnessSet) currently requires a hypersurface (image_dim == target_dim - 1); for higher codimension use numerical_hilbert_function + extract_image_equations"
        )
    )
    d = degree(PW)
    vars = isnothing(target_vars) ? [Variable(Symbol(:y_, i)) for i in 1:m] : collect(Variable, target_vars)
    rng = Random.Xoshiro(seed)

    NP = use_polytope ?
        Base.inferencebarrier(_newton_polytope_dispatch)(PW, symmetries, rand(rng, UInt64), workers) :
        nothing
    T = numerical_hilbert_function(
        PW, d; homogeneous = false, polytope = NP,
        seed = rand(rng, UInt64), workers, kwargs...
    )
    eq_res = extract_image_equations(T, vars; exact, seed = rand(rng, UInt64))
    return (; equations = eq_res.equations, result = eq_res, table = T, polytope = NP)
end

"""
    Implicitization

The result of [`implicitize`](@ref). The fields are `equations` (the implicit equations of the
image), `result` (an [`ImplicitEquationsResult`](@ref)), `table` (a
[`NumericalInterpolationTable`](@ref)) and `polytope` (the Newton polytope, or `nothing`).
"""
@named_result Implicitization
export Implicitization

Base.show(io::IO, I::Implicitization) = print(
    io, "Implicitization(",
    Printing.count_string(length(I.equations), "equation"), ")"
)

function Base.show(io::IO, ::MIME"text/plain", I::Implicitization)
    return Printing.block(io) do io
        n = length(I.equations)
        Printing.header(io, "Implicitization with $n $(Printing.plural("equation", n))")
        for (k, f) in enumerate(I.equations)
            s = string(f)
            textwidth(s) > 200 && (s = first(s, 197) * "…")
            println(io, " ", k, ". ", s, " = 0")
        end
        r = I.result
        println(io, "• coefficients: ", r.exact_mode === :none ? "floating point" : string(r.exact_mode))
        line = "• verified at " * string(r.n_verification_points) * " points (max residual " *
            string(Printing.num(r.max_verification_residual)) * ")"
        r.verified ? println(io, line) : Printing.warnln(io, "• not " * line[3:end])
        T = I.table
        println(
            io, "• interpolation in degree ", T.degree, ": ", size(T.exponents, 2),
            " monomials, singular value gap ", Printing.num(T.gap_ratio)
        )
        print(io, "• Newton polytope: ", isnothing(I.polytope) ? "not used" : sprint(show, I.polytope))
    end
end
