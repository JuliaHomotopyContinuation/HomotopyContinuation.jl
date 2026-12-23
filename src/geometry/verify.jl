# Shared verification primitives for Phase 1 & Phase 2 NAG reliability:
# - 3-tier point-on-equations classification (Arb interval refutation, DD polish,
#   and grey-zone perturbed-slice resampling)
# - Overdetermined root confirmation via DD QR polish + squaring-perturbation invariance
# - Exact DD affine-plane check for degree-1 linear components
# - Cached parallel trace helper for intermediate subset checks

struct _RowScaleSpec
    sys::System
    interp::InterpretedSystem
    terms::Union{Nothing,Vector{Tuple{Matrix{Int},Vector{Float64}}}}
end

function _row_scale_spec(sys::System)
    interp = InterpretedSystem(sys)
    terms = if ModelKit.is_polynomial(sys) && _estimate_expanded_terms(sys, 20_000) <= 20_000
        vars = variables(sys)
        try
            Tuple{Matrix{Int},Vector{Float64}}[
                let (E, C) = exponents_coefficients(f, vars)
                    (E, Float64[abs(ComplexF64(c)) for c in C])
                end for f in expressions(sys)
            ]
        catch err
            err isa ModelKit.PolynomialError || rethrow()
            nothing
        end
    else
        nothing
    end
    _RowScaleSpec(sys, interp, terms)
end

function _row_scales_at(spec::_RowScaleSpec, x::AbstractVector)
    m, n = size(spec.sys)
    scales = Vector{Float64}(undef, m)
    if spec.terms !== nothing
        ax = Float64[max(1.0, Float64(abs(x[i]))) for i in 1:n]
        @inbounds for r in 1:m
            E, C = spec.terms[r]
            s = 0.0
            for j in eachindex(C)
                t = C[j]
                for i in 1:n
                    e = E[i, j]
                    e == 0 || (t *= ax[i]^e)
                end
                s += t
            end
            scales[r] = s
        end
        return scales
    end
    # Fallback for huge DAGs: scale by Jacobian row norm * max(1, ‖x‖_∞).
    u = Vector{ComplexF64}(undef, m)
    U = Matrix{ComplexF64}(undef, m, n)
    xf = ComplexF64[ComplexF64(z) for z in x]
    ModelKit.evaluate_and_jacobian!(u, U, spec.interp, xf, nothing)
    xnorm = max(1.0, LinearAlgebra.norm(xf, Inf))
    @inbounds for r in 1:m
        rn = 0.0
        for c in 1:n
            rn += abs2(U[r, c])
        end
        scales[r] = max(1.0, sqrt(rn) * xnorm, abs(u[r]))
    end
    scales
end

function _dd_scaled_residual(spec::_RowScaleSpec, x_dd::Vector{ComplexDF64},
        u_dd::Vector{ComplexDF64} = Vector{ComplexDF64}(undef, size(spec.sys, 1)))
    all(z -> isfinite(Float64(real(z))) && isfinite(Float64(imag(z))), x_dd) || return Inf
    ModelKit.evaluate!(u_dd, spec.interp, x_dd, nothing)
    scales = _row_scales_at(spec, x_dd)
    worst = 0.0
    @inbounds for i in eachindex(u_dd)
        v = Float64(abs(u_dd[i]))
        iszero(v) && continue
        s = scales[i]
        isfinite(v) && isfinite(s) && s > 0.0 || return Inf
        r = v / s
        r > worst && (worst = r)
    end
    worst
end

# Polish parameterless sliced points in ComplexDF64 using LU (square) or QR (overdetermined).
function _refine_dd_system(F_interp::InterpretedSystem, xs::Vector{_Point};
        workers::Int = 1, max_iters::Int = 6, max_drift::Float64 = 1e-4)
    D = length(xs)
    m, n = size(F_interp)
    out = Vector{Vector{ComplexDF64}}(undef, D)
    step_rels = fill(Inf, D)
    # Not a BitVector: workers write neighboring entries at the same time.
    converged = fill(false, D)
    (D == 0 || m < n) && begin
        for k in 1:D
            out[k] = ComplexDF64.(xs[k])
        end
        return (; points = out, step_rels, converged)
    end
    nw = max(1, min(workers, Threads.nthreads(:default), D))

    function refine_range!(F_w, lo::Int, hi::Int)
        la = m > n ? SolverDDLA(SplitDDQR(m, n)) : SolverDDLA(SplitDDLU(n))
        u_dd = Vector{ComplexDF64}(undef, m)
        U_dd = Matrix{ComplexDF64}(undef, m, n)
        Δ_dd = Vector{ComplexDF64}(undef, n)
        for k in lo:hi
            x0 = xs[k]
            if !all(isfinite, x0)
                out[k] = ComplexDF64.(x0)
                continue
            end
            x0_scale = max(1.0, LinearAlgebra.norm(x0, Inf))
            x_dd = ComplexDF64.(x0)
            last_rel = Inf
            ok = true
            for _ in 1:max_iters
                ModelKit.evaluate_and_jacobian!(u_dd, U_dd, F_w, x_dd, nothing)
                factorize!(la, U_dd)
                if !LinearAlgebra.issuccess(la)
                    ok = false
                    break
                end
                LinearAlgebra.ldiv!(Δ_dd, la, u_dd)
                max_rel = 0.0
                @inbounds for i in 1:n
                    d = Δ_dd[i]
                    if !isfinite(Float64(real(d))) || !isfinite(Float64(imag(d)))
                        ok = false
                        break
                    end
                    x_dd[i] -= d
                    s = max(1.0, Float64(abs(x_dd[i])))
                    r = Float64(abs(d)) / s
                    r > max_rel && (max_rel = r)
                end
                ok || break
                last_rel = max_rel
                max_rel <= 1e-29 && break
            end
            drift = 0.0
            if ok
                @inbounds for i in 1:n
                    di = Float64(abs(x_dd[i] - ComplexDF64(x0[i])))
                    di > drift && (drift = di)
                end
            end
            if ok && drift <= max_drift * x0_scale && last_rel <= 1e-12
                out[k] = x_dd
                step_rels[k] = last_rel
                converged[k] = last_rel <= 1e-22
            else
                out[k] = ComplexDF64.(x0)
                step_rels[k] = Inf
                converged[k] = false
            end
        end
        nothing
    end

    if nw == 1
        refine_range!(F_interp, 1, D)
    else
        F_ws = [worker_system(F_interp) for _ in 1:nw]
        chunk = cld(D, nw)
        with_single_blas_thread() do
            @sync for w in 1:nw
                lo = (w - 1) * chunk + 1
                hi = min(D, w * chunk)
                lo > hi && continue
                Fw = F_ws[w]
                Threads.@spawn :default refine_range!(Fw, lo, hi)
            end
        end
    end
    (; points = out, step_rels, converged)
end

# Rigorously prove H(x) != 0 on certified enclosures using exact Arb interval arithmetic.
# Works for any number of equations m >= 1 (including single-equation containment checks).
function _interval_excludes_zero(H::System, certs::AbstractVector)
    D = length(certs)
    excluded = falses(D)
    m, n = size(H)
    (D == 0 || m == 0) && return excluded
    H_exact = ModelKit.exact_system(H)
    I_acb = ModelKit.interpreter(AcbRefVector, H_exact)
    mag = Arblib.Mag()
    for (j, c) in enumerate(certs)
        c isa Certificate && is_certified(c) || continue
        X = if !isnothing(c.arb_enclosure)
            c.arb_enclosure
        else
            _cball_to_acb!(AcbRefVector(n; prec = 192), c.enclosure, mag)
        end
        prec = precision(first(X))
        ModelKit.setprecision!(I_acb, prec)
        out = AcbRefVector(m; prec)
        ModelKit.execute!(out, I_acb, X, nothing)
        for i in 1:m
            v = out[i]
            if isfinite(v) && !Bool(Arblib.contains_zero(v))
                excluded[j] = true
                break
            end
        end
    end
    excluded
end

# 3-tier point-on-equations classifier:
#   Tier 1: Arb interval exclusion on certified root boxes -> :off_proved
#   Tier 2: DD polish on (support, L) + scaled DD residual on H -> :on_dd / :off_dd / :grey
#   Tier 3: Perturbed-slice resampling for grey-zone points (when dim(L_slice) > 0)
#           -> :on_resampled / :off_resampled / :on_grey / :off_grey
# Note: `H` must contain ONLY the unsliced test equations (never `L`) so Tier 3 can move `L`.
function _classify_on_equations(support::System, L::LinearSubspace, H::System,
        points::Vector{_Point}; certs = nothing, tol::Real = 1e-8,
        dd_on_tol::Real = 1e-22, dd_off_tol::Real = 1e-6,
        resample::Bool = true, rng = Random.Xoshiro(0), workers::Int = 1)
    D = length(points)
    verdicts = Vector{Symbol}(undef, D)
    residuals = fill(NaN, D)
    on = Int[]
    off = Int[]
    grey_zone = Int[]
    resampled = Int[]
    D == 0 && return (; on, off, verdicts, residuals, grey_zone, resampled)

    proved_off = isnothing(certs) ? falses(D) : _interval_excludes_zero(H, certs)
    check_ids = Int[j for j in 1:D if !proved_off[j]]
    for j in 1:D
        if proved_off[j]
            verdicts[j] = :off_proved
            push!(off, j)
        end
    end
    isempty(check_ids) && return (; on, off, verdicts, residuals, grey_zone, resampled)

    H_spec = _row_scale_spec(H)
    u_dd = Vector{ComplexDF64}(undef, size(H, 1))
    S_known = _sliced_system(support, L)
    refined = if size(S_known, 1) >= size(S_known, 2)
        _refine_dd_system(InterpretedSystem(S_known), points[check_ids]; workers)
    else
        (; points = [ComplexDF64.(points[j]) for j in check_ids],
           step_rels = fill(Inf, length(check_ids)), converged = falses(length(check_ids)))
    end

    grey = Int[]
    for (pos, j) in enumerate(check_ids)
        r_dd = _dd_scaled_residual(H_spec, refined.points[pos], u_dd)
        residuals[j] = r_dd
        if refined.converged[pos]
            on_thresh = max(Float64(dd_on_tol), 1e3 * refined.step_rels[pos])
            if r_dd <= min(on_thresh, 1e-14)
                verdicts[j] = :on_dd
            elseif r_dd >= dd_off_tol
                verdicts[j] = :off_dd
            else
                verdicts[j] = :grey
                push!(grey, j)
            end
        else
            if r_dd <= min(Float64(tol), 1e-14)
                verdicts[j] = :on_dd
            elseif r_dd >= max(Float64(dd_off_tol), 1e2 * Float64(tol))
                verdicts[j] = :off_dd
            else
                verdicts[j] = :grey
                push!(grey, j)
            end
        end
    end

    # Tier 3: move ONLY grey-zone points to a slightly perturbed slice L' and re-check in DD.
    c = codim(L)
    n = ambient_dim(L)
    if !isempty(grey) && resample && 0 < c < n && size(support, 1) >= n - c
        ε = 1e-2
        a_scale = max(1.0, LinearAlgebra.norm(L.A))
        b_scale = max(1.0, LinearAlgebra.norm(L.b))
        A_p = L.A .+ (ε * a_scale / sqrt(length(L.A))) .* randn(rng, ComplexF64, size(L.A))
        b_p = L.b .+ (ε * b_scale / sqrt(length(L.b))) .* randn(rng, ComplexF64, length(L.b))
        L_p = LinearSubspace(A_p, b_p)
        R_p = try
            solve(support, points[grey]; start_subspace = L, target_subspace = L_p,
                rng, workers, verify = :all, targets = :regular, certify = :none,
                progress = nothing)
        catch
            nothing
        end
        if !isnothing(R_p)
            S_p = InterpretedSystem(_sliced_system(support, L_p))
            moved_pos = Int[]
            moved_pts = _Point[]
            for (k, r) in enumerate(R_p.records)
                if is_success(r) && r.reverse ∉ (:mismatch, :failed)
                    push!(moved_pos, k)
                    push!(moved_pts, r.x)
                end
            end
            if !isempty(moved_pts)
                ref_p = _refine_dd_system(S_p, moved_pts; workers)
                for (m_idx, k) in enumerate(moved_pos)
                    j = grey[k]
                    r_p = _dd_scaled_residual(H_spec, ref_p.points[m_idx], u_dd)
                    if ref_p.converged[m_idx] && r_p <= 1e-20
                        verdicts[j] = :on_resampled
                        residuals[j] = r_p
                        push!(resampled, j)
                    elseif r_p >= dd_off_tol
                        verdicts[j] = :off_resampled
                        residuals[j] = r_p
                        push!(resampled, j)
                    end
                end
            end
        end
    end

    for j in check_ids
        v = verdicts[j]
        if v === :on_dd || v === :on_resampled
            push!(on, j)
        elseif v === :off_dd || v === :off_resampled
            push!(off, j)
        else
            push!(grey_zone, j)
            if isfinite(residuals[j]) && residuals[j] <= tol
                verdicts[j] = :on_grey
                push!(on, j)
            else
                verdicts[j] = :off_grey
                push!(off, j)
            end
        end
    end
    sort!(on)
    sort!(off)
    (; on, off, verdicts, residuals, grey_zone, resampled)
end

# Confirm overdetermined witnesses without symbolic syzygies by:
# 1. Polishing on ALL rows of `_sliced_system(support, L)` via DD QR (`SplitDDQR`)
# 2. Checking invariance under a second independent random squaring `S₂` via DD LU step `Δ₂`
# Returns per-point verdicts in (:confirmed_dd, :excess_dd, :undecided_dd).
function _confirm_overdetermined_roots(support::System, L::LinearSubspace,
        points::Vector{_Point}; seed::UInt64 = UInt64(0), workers::Int = 1,
        fixed_rows::Int = 0)
    D = length(points)
    k = dim(L)
    verdicts = Vector{Symbol}(undef, D)
    residuals = fill(Inf, D)
    steps = fill(Inf, D)
    refined = Vector{Vector{ComplexDF64}}(undef, D)
    D == 0 && return (; verdicts, residuals, steps, refined)
    if length(support) <= k || k == 0
        for j in 1:D
            verdicts[j] = :confirmed_dd
            residuals[j] = 0.0
            steps[j] = 0.0
            refined[j] = ComplexDF64.(points[j])
        end
        return (; verdicts, residuals, steps, refined)
    end

    S_full = _sliced_system(support, L)
    full_spec = _row_scale_spec(S_full)
    ref = _refine_dd_system(full_spec.interp, points; workers)
    refined .= ref.points

    # Build an independent second random squaring S₂ on the same slice L.
    rng2 = Random.Xoshiro(xor(seed, 0x51a7e9b3c4d2f019))
    vars = variables(support)
    rows2 = _square_rows(support, k, rng2; fixed = fixed_rows)
    S2 = InterpretedSystem(System([rows2; _slice_rows(L, vars)], vars))
    n = length(vars)
    la2 = SolverDDLA(SplitDDLU(n))
    u2 = Vector{ComplexDF64}(undef, n)
    U2 = Matrix{ComplexDF64}(undef, n, n)
    Δ2 = Vector{ComplexDF64}(undef, n)
    u_full = Vector{ComplexDF64}(undef, size(S_full, 1))

    for j in 1:D
        x_pre = ComplexDF64.(points[j])
        r_pre = _dd_scaled_residual(full_spec, x_pre, u_full)
        x_dd = ref.points[j]
        r_full = _dd_scaled_residual(full_spec, x_dd, u_full)
        residuals[j] = r_full
        ModelKit.evaluate_and_jacobian!(u2, U2, S2, x_dd, nothing)
        factorize!(la2, U2)
        s2_rel = Inf
        if LinearAlgebra.issuccess(la2)
            LinearAlgebra.ldiv!(Δ2, la2, u2)
            x_scale = max(1.0, maximum(z -> Float64(abs(z)), x_dd))
            s2_rel = maximum(z -> Float64(abs(z)), Δ2) / x_scale
        end
        steps[j] = s2_rel
        # Bertini-style two-approximation residual ratio: a genuine slow-converging
        # singular root shrinks its residual cleanly across iterates, whereas an excess
        # root stagnates at |f_i(x*)| > 0 with min/max > 0.99.
        shrinking = !ref.converged[j] && isfinite(r_full) && isfinite(r_pre) &&
            r_pre > 0.0 && r_full < 0.5 * r_pre
        ratio_chk = _two_approx_excess_check(full_spec, x_dd, x_pre;
            zero_tol = 1e-14, max_ratio = 0.99)
        if ref.converged[j] && r_full <= 1e-20 && s2_rel <= 1e-20
            verdicts[j] = :confirmed_dd
        elseif !shrinking && (!isfinite(r_full) || r_full > 1e-6 ||
                (ref.converged[j] && r_full > 1e-14 && (!isfinite(s2_rel) || s2_rel > 1e-14)) ||
                (ratio_chk.is_excess && (!isfinite(s2_rel) || s2_rel > 1e-14)) ||
                (r_full > 1e-12 && isfinite(s2_rel) && s2_rel > 1e-12))
            verdicts[j] = :excess_dd
        else
            verdicts[j] = :undecided_dd
        end
    end
    (; verdicts, residuals, steps, refined)
end

# Exact DD affine-plane check for degree-1 components:
# Test whether `x0 + T_{x0} V` is contained in `V(F_orig)` by refining `x0` and its tangent
# basis `T` in ComplexDF64 and evaluating `F_orig` at `deg_max + 1` roots of unity along
# generic directions in `T`. Returns `true` only when every evaluation vanishes to ~1e-22.
function _is_linear_component(F_orig::InterpretedSystem, F_slice::InterpretedSystem,
        p0::Vector{ComplexF64}, x0::Vector{ComplexF64}, d::Int; seed::UInt64 = UInt64(0))
    m, n = size(F_orig)
    (1 <= d < n && m > 0) || return false
    ModelKit.is_polynomial(F_orig.system) || return false
    deg_max = maximum(degrees(F_orig.system); init = 0)
    (1 <= deg_max <= 64) || return false

    p0_dd = ComplexDF64.(p0)
    x0_dd = only(_refine_dd_batch(F_slice, [x0], p0_dd, 1))
    all(z -> isfinite(Float64(real(z))) && isfinite(Float64(imag(z))), x0_dd) || return false

    u_dd = Vector{ComplexDF64}(undef, m)
    J_dd = Matrix{ComplexDF64}(undef, m, n)
    ModelKit.evaluate_and_jacobian!(u_dd, J_dd, F_orig, x0_dd, nothing)
    J_f64 = ComplexF64.(J_dd)
    all(isfinite, J_f64) || return false
    T_f64 = _nullspace(J_f64; rtol = 1e-10)
    size(T_f64, 2) == d || return false

    # Refine each tangent basis vector to DD precision via constrained DD QR least squares.
    T_dd = Matrix{ComplexDF64}(undef, n, d)
    A_aug = Matrix{ComplexDF64}(undef, m + d, n)
    A_aug[1:m, :] .= J_dd
    for q in 1:d, c in 1:n
        A_aug[m + q, c] = ComplexDF64(conj(T_f64[c, q]))
    end
    la = SolverDDLA(SplitDDQR(m + d, n))
    factorize!(la, A_aug)
    LinearAlgebra.issuccess(la) || return false
    rhs = Vector{ComplexDF64}(undef, m + d)
    Δ = Vector{ComplexDF64}(undef, n)
    j_norm = max(1.0, LinearAlgebra.norm(J_f64))
    for q in 1:d
        v = ComplexDF64.(T_f64[:, q])
        for _ in 1:3
            for r in 1:m
                s = zero(ComplexDF64)
                for c in 1:n
                    s += J_dd[r, c] * v[c]
                end
                rhs[r] = s
            end
            for k in 1:d
                s = zero(ComplexDF64)
                for c in 1:n
                    s += A_aug[m + k, c] * v[c]
                end
                rhs[m + k] = k == q ? s - one(ComplexDF64) : s
            end
            LinearAlgebra.ldiv!(Δ, la, rhs)
            v .-= Δ
            maximum(z -> Float64(abs(z)), Δ) <= 1e-29 && break
        end
        # Confirm refined tangent vector lies accurately in ker(J_dd).
        err_j = 0.0
        for r in 1:m
            s = zero(ComplexDF64)
            for c in 1:n
                s += J_dd[r, c] * v[c]
            end
            err_j = max(err_j, Float64(abs(s)))
        end
        err_j <= 1e-24 * j_norm || return false
        T_dd[:, q] .= v
    end

    spec = _row_scale_spec(F_orig.system)
    rng = Random.Xoshiro(xor(seed, 0x3b7a19e42d85c601))
    n_lines = d == 1 ? 1 : min(d + 1, 3)
    n_pts = deg_max + 1
    x_scale = max(1.0, Float64(LinearAlgebra.norm(x0, Inf)))
    probe = Vector{ComplexDF64}(undef, n)
    dir = Vector{ComplexDF64}(undef, n)
    for _ in 1:n_lines
        coeffs = ComplexDF64[ComplexDF64(randn(rng, ComplexF64)) for _ in 1:d]
        fill!(dir, zero(ComplexDF64))
        for q in 1:d, i in 1:n
            dir[i] += T_dd[i, q] * coeffs[q]
        end
        dnorm = maximum(z -> Float64(abs(z)), dir)
        dnorm > 0.0 || return false
        scale_fac = ComplexDF64(x_scale / dnorm)
        dir .*= scale_fac
        for j in 0:(n_pts - 1)
            ω = ComplexDF64(cispi(2 * j / n_pts))
            @inbounds for i in 1:n
                probe[i] = x0_dd[i] + ω * dir[i]
            end
            _dd_scaled_residual(spec, probe, u_dd) <= 1e-22 || return false
        end
    end
    true
end

# Compute ONE pair of parallel translations on (support, L) and return `_PartitionTraces`
# so multiple subsets (`all`, `keep`, `cut`, `hits`, `remaining`) can be trace-checked
# in O(|subset| * n) without extra tracking.
function _parallel_trace_cache(support::System, points::Vector{_Point}, L::LinearSubspace;
        seed::Integer = 0, workers::Int = 1)
    c, n = codim(L), ambient_dim(L)
    isempty(points) && return nothing
    (0 < c < n) || return nothing
    rng = Random.Xoshiro(UInt64(seed))
    F_slice = _build_slice_system(support, c, rng)
    p0 = _subspace_to_params(L)
    b_indices = (c * n + 1):(c * (n + 1))
    base, p1, p2, ρ = _trace_parameters(p0, b_indices, rng, 0.2)
    r1 = _partition_translate(F_slice, points, p0, p1, workers)
    r2 = _partition_translate(F_slice, points, p0, p2, workers)
    _partition_traces(F_slice, points, base, p1, p2, ρ, r1, r2, workers)
end

# Check trace on BOTH the base slice orientation AND a second tilted orientation
# (with round-trip verification) to prevent symmetric false passes during layer recovery.
function _two_orientation_trace_error(support::System, points::Vector{_Point}, L::LinearSubspace;
        seed::Integer = 0, workers::Int = 1, trace_tol::Real = 1e-6)
    c, n = codim(L), ambient_dim(L)
    (isempty(points) || c == 0 || c == n) && return NaN
    rng = Random.Xoshiro(UInt64(seed))
    F_slice = _build_slice_system(support, c, rng)
    p0 = _subspace_to_params(L)
    b_indices = (c * n + 1):(c * (n + 1))
    base, p1, p2, ρ = _trace_parameters(p0, b_indices, rng, 0.2)
    r1 = _partition_translate(F_slice, points, p0, p1, workers)
    r2 = _partition_translate(F_slice, points, p0, p2, workers)
    primary = _partition_traces(F_slice, points, base, p1, p2, ρ, r1, r2, workers)
    idx = collect(eachindex(points))
    err1 = _partition_trace_error(primary, idx)
    (isfinite(err1) && err1 < trace_tol) || return err1
    tilted = _tilted_traces(F_slice, points, p0, b_indices, UInt64(seed), workers)
    err2 = _partition_trace_error(tilted, idx)
    isfinite(err2) ? max(err1, err2) : err2
end

# Bertini-style two-approximation residual ratio test in ComplexDF64:
# Compare per-row scaled residuals at two approximations `x1` and `x2`.
# Excess roots stagnate with min(r1, r2) >= zero_tol and min/max > max_ratio (0.99),
# whereas slow-converging singular common roots decay (min/max << 0.99).
function _two_approx_excess_check(spec::_RowScaleSpec, x1::AbstractVector{ComplexDF64},
        x2::AbstractVector{ComplexDF64}; zero_tol::Float64 = 1e-15, max_ratio::Float64 = 0.99)
    m = size(spec.sys, 1)
    m == 0 && return (; is_excess = false, worst_ratio = 0.0, min_res = 0.0, max_res = 0.0)
    u1 = Vector{ComplexDF64}(undef, m)
    u2 = Vector{ComplexDF64}(undef, m)
    ModelKit.evaluate!(u1, spec.interp, x1, nothing)
    ModelKit.evaluate!(u2, spec.interp, x2, nothing)
    s1 = _row_scales_at(spec, x1)
    s2 = _row_scales_at(spec, x2)
    is_excess = false
    worst_ratio = 0.0
    worst_min = 0.0
    worst_max = 0.0
    for i in 1:m
        r1 = s1[i] > 0.0 ? Float64(abs(u1[i])) / s1[i] : Float64(abs(u1[i]))
        r2 = s2[i] > 0.0 ? Float64(abs(u2[i])) / s2[i] : Float64(abs(u2[i]))
        if !isfinite(r1) || !isfinite(r2)
            return (; is_excess = true, worst_ratio = 1.0, min_res = Inf, max_res = Inf)
        end
        lo, hi = minmax(r1, r2)
        if lo >= zero_tol && hi > 0.0
            ratio = lo / hi
            if ratio > worst_ratio
                worst_ratio = ratio
                worst_min = lo
                worst_max = hi
            end
            ratio > max_ratio && (is_excess = true)
        end
    end
    (; is_excess, worst_ratio, min_res = worst_min, max_res = worst_max)
end

# Column-pivoted Householder QR in ComplexDF64 for arbitrary m × n matrices.
# Returns `(; R, perm, diag)` where `|diag[1]| >= |diag[2]| >= ...` tracks singular values.
function _dd_colpiv_qr(A::AbstractMatrix{ComplexDF64})
    m, n = size(A)
    R = Matrix{ComplexDF64}(A)
    perm = collect(1:n)
    kmax = min(m, n)
    col_norms2 = Float64[sum(i -> Float64(abs2(R[i, j])), 1:m; init = 0.0) for j in 1:n]
    for k in 1:kmax
        # Pick pivot column with largest remaining norm in rows k:m
        piv = k
        best = col_norms2[k]
        for j in (k + 1):n
            if col_norms2[j] > best
                best = col_norms2[j]
                piv = j
            end
        end
        if piv != k
            perm[k], perm[piv] = perm[piv], perm[k]
            col_norms2[k], col_norms2[piv] = col_norms2[piv], col_norms2[k]
            @inbounds for i in 1:m
                R[i, k], R[i, piv] = R[i, piv], R[i, k]
            end
        end
        # Recompute exact norm of column k in rows k:m
        norm2 = zero(Float64x2)
        @inbounds for i in k:m
            z = R[i, k]
            norm2 += real(z) * real(z) + imag(z) * imag(z)
        end
        σ = sqrt(norm2)
        Float64(σ) == 0.0 && break
        # Householder reflection mapping R[k:m, k] -> -phase * σ * e_1
        α = R[k, k]
        aabs = abs(α)
        phase = Float64(aabs) == 0.0 ? one(ComplexDF64) : α / ComplexDF64(aabs)
        u1 = α + phase * ComplexDF64(σ)
        R[k, k] = -phase * ComplexDF64(σ)
        v = Vector{ComplexDF64}(undef, m - k + 1)
        v[1] = one(ComplexDF64)
        inv_u1 = inv(u1)
        vnorm2 = one(Float64x2)
        @inbounds for i in (k + 1):m
            vi = R[i, k] * inv_u1
            v[i - k + 1] = vi
            vnorm2 += real(vi) * real(vi) + imag(vi) * imag(vi)
            R[i, k] = zero(ComplexDF64)
        end
        β = ComplexDF64(Float64x2(2.0) / vnorm2)
        @inbounds for j in (k + 1):n
            dotv = zero(ComplexDF64)
            for i in k:m
                dotv += conj(v[i - k + 1]) * R[i, j]
            end
            s = β * dotv
            for i in k:m
                R[i, j] -= v[i - k + 1] * s
            end
            # Refresh column norm estimate in rows (k+1):m
            cn = 0.0
            for i in (k + 1):m
                cn += Float64(abs2(R[i, j]))
            end
            col_norms2[j] = cn
        end
    end
    diag = Float64[Float64(abs(R[k, k])) for k in 1:kmax]
    (; R, perm, diag)
end

# Rank-revealing ComplexDF64 nullspace via column-pivoted QR, with optional
# Bertini-style two-approximation ratio test (`second_M`) separating decaying zero
# singular values from stable nonzero ones.
function _dd_rrqr_nullspace(M::AbstractMatrix{ComplexDF64}; rtol::Float64 = 1e-18,
        second_M::Union{Nothing,AbstractMatrix{ComplexDF64}} = nothing,
        ratio_tol::Float64 = 0.99)
    m, n = size(M)
    if n == 0
        return (; nullspace = zeros(ComplexDF64, 0, 0), rank = 0, diag = Float64[], sv_gap = Inf)
    end
    if m == 0
        return (; nullspace = Matrix{ComplexDF64}(LinearAlgebra.I, n, n),
            rank = 0, diag = Float64[], sv_gap = Inf)
    end
    qr1 = _dd_colpiv_qr(M)
    d1 = qr1.diag
    scale = isempty(d1) ? 0.0 : d1[1]
    if scale == 0.0 || !isfinite(scale)
        return (; nullspace = Matrix{ComplexDF64}(LinearAlgebra.I, n, n),
            rank = 0, diag = d1, sv_gap = 1.0)
    end
    r = if isnothing(second_M)
        count(v -> v > rtol * scale, d1)
    else
        d2 = _dd_colpiv_qr(second_M).diag
        scale2 = max(scale, isempty(d2) ? 0.0 : d2[1])
        klen = min(length(d1), length(d2))
        rk = 0
        for k in 1:klen
            hi = max(d1[k], d2[k])
            lo = min(d1[k], d2[k])
            # Zero if below absolute threshold OR shrinking significantly between iterates.
            if hi > rtol * scale2 && (lo / hi) > ratio_tol
                rk = k
            else
                break
            end
        end
        rk
    end
    sv_gap = (0 < r < length(d1)) ? (d1[r] / max(d1[r + 1], 1e-300)) :
        (r == 0 ? 1.0 : Inf)
    nulldim = n - r
    nulldim == 0 && return (; nullspace = zeros(ComplexDF64, n, 0), rank = r, diag = d1, sv_gap)

    # Back-substitute R[1:r, 1:r] * Z = -R[1:r, r+1:n] in ComplexDF64
    R = qr1.R
    Z = zeros(ComplexDF64, r, nulldim)
    for col in 1:nulldim
        j = r + col
        for i in r:-1:1
            s = -R[i, j]
            for l in (i + 1):r
                s -= R[i, l] * Z[l, col]
            end
            Z[i, col] = s / R[i, i]
        end
    end
    V = zeros(ComplexDF64, n, nulldim)
    for col in 1:nulldim
        for i in 1:r
            V[qr1.perm[i], col] = Z[i, col]
        end
        V[qr1.perm[r + col], col] = one(ComplexDF64)
    end
    # Modified Gram-Schmidt orthonormalization in ComplexDF64
    for col in 1:nulldim
        for prev in 1:(col - 1)
            dotp = zero(ComplexDF64)
            @inbounds for i in 1:n
                dotp += conj(V[i, prev]) * V[i, col]
            end
            @inbounds for i in 1:n
                V[i, col] -= dotp * V[i, prev]
            end
        end
        nrm = sqrt(sum(i -> real(V[i, col])^2 + imag(V[i, col])^2, 1:n; init = zero(Float64x2)))
        if Float64(nrm) > 0.0
            inv_nrm = inv(ComplexDF64(nrm))
            @inbounds for i in 1:n
                V[i, col] *= inv_nrm
            end
        end
    end
    (; nullspace = V, rank = r, diag = d1, sv_gap)
end

# Two-approximation Jacobian corank test (Bertini `corank_d/mp` upgraded to Float64 ratio_tol
# without Bertini's int truncation bug, using ComplexDF64 Jacobian evaluation).
function _two_approx_corank(F_interp::InterpretedSystem, x1::AbstractVector, x2::AbstractVector;
        sv_tol::Float64 = 1e-12, ratio_tol::Float64 = 0.99)
    m, n = size(F_interp)
    u = Vector{ComplexDF64}(undef, m)
    J1 = Matrix{ComplexDF64}(undef, m, n)
    J2 = Matrix{ComplexDF64}(undef, m, n)
    ModelKit.evaluate_and_jacobian!(u, J1, F_interp, ComplexDF64.(x1), nothing)
    ModelKit.evaluate_and_jacobian!(u, J2, F_interp, ComplexDF64.(x2), nothing)
    s1 = _svdvals(ComplexF64.(J1))
    s2 = _svdvals(ComplexF64.(J2))
    scale = max(isempty(s1) ? 0.0 : s1[1], isempty(s2) ? 0.0 : s2[1])
    if scale == 0.0 || !isfinite(scale)
        return (; corank = n, rank = 0, sv_gap = 1.0, s1, s2)
    end
    klen = min(length(s1), length(s2))
    rank = 0
    for k in 1:klen
        hi = max(s1[k], s2[k])
        lo = min(s1[k], s2[k])
        if hi > sv_tol * scale && (lo / hi) > ratio_tol
            rank = k
        else
            break
        end
    end
    sv_gap = (0 < rank < length(s1)) ? (s1[rank] / max(s1[rank + 1], 1e-300)) :
        (rank == 0 ? 1.0 : Inf)
    (; corank = n - rank, rank, sv_gap, s1, s2)
end
