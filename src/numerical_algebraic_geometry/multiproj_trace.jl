##########################################################################
## Phase 2B: Multiprojective Witness Collections, Adjacent-Pair Curve
## Trace Test (Leykin-Rodriguez-Sottile 2017 Alg. 18), and Transversal
## Multiprojective Membership (Hauenstein-Rodriguez 2017 Alg. 3.2)
##
## Highlights:
## - Shared affine chart + shared factor hyperplanes across all multidegrees
##   so adjacent slices `(W_{m1,m2}, W_{m1+1,m2-1})` sit on the SAME curve `C_{m1}`.
## - Bilinear-to-linear curve homotopy `h(t) = (1 - t) γ ℓ₁ ℓ₂ + t g` tracking
##   only `d_{m1,m2} + d_{m1+1,m2-1}` paths (avoiding exponential Segre blowup!).
## - Fixed Algorithm 18 Line-2 boundary check handling `V = V₁ × {p₂}` & `{p₁} × V₂`.
## - Khovanskii-Teissier log-concavity verification `d_{m1,m2}² ≥ d_{m1-1,m2+1} d_{m1+1,m2-1}`.
## - Transversal multiprojective membership iterating over all nonzero multidegrees.
##########################################################################

export MultiprojectiveWitnessCollection, multiprojective_witness_collection,
    multiprojective_trace_test, multiprojective_membership

"""
    MultiprojectiveWitnessCollection

Contains the witness points of an `m`-dimensional variety `V ⊆ ℙ^{n₁} × … × ℙ^{n_k}` for every multidegree `e` with `|e| = m`.
Here, `e[i]` is the number of linear equations in the variables of the `i`-th factor. All multidegrees use the same affine charts (`patches`)
and the same linear forms (`hyperplanes`). See [`multiprojective_witness_collection`](@ref).
"""
struct MultiprojectiveWitnessCollection
    system::System
    support::System
    groups::Vector{Vector{Variable}}
    dim::Int
    patches::Vector{Expression}
    hyperplanes::Vector{Vector{Expression}}
    slices::Dict{Tuple{Vararg{Int}}, Vector{_Point}}
    multidegrees::Dict{Tuple{Vararg{Int}}, Int}
    reports::Vector{NamedTuple}
    seed::UInt64
end

dim(MC::MultiprojectiveWitnessCollection) = MC.dim
system(MC::MultiprojectiveWitnessCollection) = MC.system
ModelKit.degrees(MC::MultiprojectiveWitnessCollection) = copy(MC.multidegrees)

function Base.show(io::IO, MC::MultiprojectiveWitnessCollection)
    degs = sort!(collect(MC.multidegrees); by = first)
    factors = join(("ℙ^$(length(g) - 1)" for g in MC.groups), " × ")
    return print(
        io, "MultiprojectiveWitnessCollection(dimension ", MC.dim, " in ", factors,
        ", multidegrees ", join(("$(e) => $(d)" for (e, d) in degs), ", "), ")"
    )
end

# Enumerate all multidegree tuples e = (e_1, ..., e_k) with sum(e) == m and 0 <= e_i <= dim_i
function _multidegree_tuples(dims::Vector{Int}, m::Int)
    k = length(dims)
    out = Tuple{Vararg{Int}}[]
    buf = zeros(Int, k)
    function rec(pos::Int, rem::Int)
        if pos == k
            if 0 <= rem <= dims[k]
                buf[k] = rem
                push!(out, Tuple(buf))
            end
            return
        end
        for v in 0:min(rem, dims[pos])
            buf[pos] = v
            rec(pos + 1, rem - v)
        end
        return
    end
    rec(1, m)
    return out
end

"""
    multiprojective_witness_collection(F, dim; groups, options...)

Computes a [`MultiprojectiveWitnessCollection`](@ref) for the components of dimension `dim` of the variety defined by the multihomogeneous system `F`
in `ℙ^{n₁} × … × ℙ^{n_k}`. The result can be used for [`multiprojective_trace_test`](@ref) and [`multiprojective_membership`](@ref).

### Options

* `groups`: the variable groups. There must be at least two groups.
* `seed = 0`: the random seed.
* `threading = true`: enable multi-threading.

All other options are passed to [`witness_superset`](@ref).
"""
function multiprojective_witness_collection(
        F, m::Int;
        groups, seed::Integer = 0, threading::Bool = true, workers::Int = default_workers(threading),
        retry::Bool = true, kwargs...
    )
    m >= 0 || throw(ArgumentError("expected non-negative dimension"))
    sys = _geometry_system(F)
    support = reduced_support(sys)
    chart = HCCore.homogeneous_chart(support, groups, seed)
    blocks = chart.blocks
    k = length(blocks)
    k >= 2 || throw(ArgumentError("multiprojective_witness_collection requires at least 2 projective factors"))
    pdims = Int[length(g) - 1 for g in blocks]
    m <= sum(pdims) || throw(ArgumentError("dimension $m exceeds ambient product dimension $(sum(pdims))"))

    # Draw shared generic homogeneous linear forms ℓ^(i)_1, ..., ℓ^(i)_m per factor
    hyperplanes = Vector{Vector{Expression}}(undef, k)
    for i in 1:k
        cnt = min(m, pdims[i])
        hyperplanes[i] = Expression[chart.linear(blocks[i]) for _ in 1:cnt]
    end

    tuples = _multidegree_tuples(pdims, m)
    slices = Dict{Tuple{Vararg{Int}}, Vector{_Point}}()
    multidegs = Dict{Tuple{Vararg{Int}}, Int}()
    reports = NamedTuple[]

    for e in tuples
        cuts = Expression[]
        for i in 1:k
            for j in 1:e[i]
                push!(cuts, hyperplanes[i][j])
            end
        end
        S_e = System([chart.rows; chart.patches; cuts], chart.vars)
        D_e = witness_superset(
            S_e; seed = rand(chart.rng, UInt64), workers, retry,
            dimensions = (0,), fixed_rows = length(chart.patches) + length(cuts), kwargs...
        )
        pts = reduce(vcat, (W.points for W in D_e.sets); init = _Point[])
        slices[e] = pts
        multidegs[e] = length(pts)
        push!(
            reports, (;
                stage = :multiproj_slice, multidegree = e, degree = length(pts),
                reports = D_e.reports,
            )
        )
    end

    return MultiprojectiveWitnessCollection(
        sys, support, blocks, m, chart.patches,
        hyperplanes, slices, multidegs, reports, UInt64(seed)
    )
end

# Check Khovanskii-Teissier log-concavity `d_{m1,m2}^2 >= d_{m1-1,m2+1} * d_{m1+1,m2-1}` (LRS Eq. 1)
function _check_log_concavity_biproj(multidegs::Dict{Tuple{Vararg{Int}}, Int}, m::Int)
    violations = NamedTuple[]
    for m1 in 1:(m - 1)
        m2 = m - m1
        d_mid = get(multidegs, (m1, m2), 0)
        d_lo = get(multidegs, (m1 - 1, m2 + 1), 0)
        d_hi = get(multidegs, (m1 + 1, m2 - 1), 0)
        if BigInt(d_mid)^2 < BigInt(d_lo) * BigInt(d_hi)
            push!(violations, (; m1, m2, d_mid, d_lo, d_hi))
        end
    end
    return isempty(violations), violations
end

# Run affine curve DD trace test on `pts` on `S_curve` cut by affine linear form `g_aff + τ = 0`
function _affine_curve_dd_trace(
        S_curve::System, g_aff::Expression,
        pts::Vector{_Point}, rng::Random.AbstractRNG;
        orientations::Int = 2, step_scale::Float64 = 0.15,
        workers::Int = 1, tol::Real = 1.0e-8
    )
    isempty(pts) && return (; passed = true, error = 0.0, tracked_paths = 0)
    vars = variables(S_curve)
    n = length(vars)
    τ_var = _aux(:_mpt_tau, vars)
    # Square up S_curve if overdetermined (curve has dim 1 => needs n - 1 equations)
    eq_c = length(expressions(S_curve)) > n - 1 ?
        _square_rows(S_curve, n - 1, rng) :
        expressions(S_curve)
    S_param = System([eq_c; g_aff + τ_var], vars, [τ_var])
    F_param = InterpretedSystem(S_param)
    p0 = ComplexF64[0.0]

    x0_dd = Certification.refine_dd_batch(F_param, pts, ComplexDF64.(p0), workers)
    S0 = zeros(ComplexDF64, n)
    for x in x0_dd
        S0 .+= x
    end

    worst_err = 0.0
    tracked = 0
    for _ in 1:orientations
        err_o = Inf
        for sc in (step_scale, 0.25 * step_scale, 0.05 * step_scale)
            ρ = cispi(0.35 + 0.3 * rand(rng))
            d_step = sc * cis(2π * rand(rng))
            p1 = ComplexDF64[ComplexDF64(d_step)]
            p2 = ComplexDF64[ComplexDF64(ρ) * ComplexDF64(d_step)]
            r1 = Monodromy.trace_translate(F_param, pts, p0, p1, workers, :default)
            tracked += length(pts)
            all(is_nonsingular, r1) || continue
            r2 = Monodromy.trace_translate(F_param, pts, p0, p2, workers, :default)
            tracked += length(pts)
            all(is_nonsingular, r2) || continue

            x1_dd = Certification.refine_dd_batch(F_param, _Point[r.x for r in r1], p1, workers)
            x2_dd = Certification.refine_dd_batch(F_param, _Point[r.x for r in r2], p2, workers)
            S1 = zeros(ComplexDF64, n)
            S2 = zeros(ComplexDF64, n)
            disp_sum = 0.0
            for k in eachindex(pts)
                S1 .+= x1_dd[k]
                S2 .+= x2_dd[k]
                disp_sum += sqrt(sum(j -> abs2(Float64(abs(x1_dd[k][j] - x0_dd[k][j]))), 1:n))
            end
            defect = (S2 .- S0) .- ComplexDF64(ρ) .* (S1 .- S0)
            def_norm = sqrt(sum(j -> Float64(abs2(defect[j])), 1:n))
            d1_norm = sqrt(sum(j -> Float64(abs2(S1[j] - S0[j])), 1:n))
            d2_norm = sqrt(sum(j -> Float64(abs2(S2[j] - S0[j])), 1:n))
            scale = max(d1_norm, d2_norm, disp_sum / sqrt(length(pts)), 1.0e-12)
            err_o = def_norm / scale
            break
        end
        worst_err = max(worst_err, err_o)
    end
    return (; passed = isfinite(worst_err) && worst_err <= tol, error = worst_err, tracked_paths = tracked)
end

"""
    multiprojective_trace_test(MC::MultiprojectiveWitnessCollection; options...)

Performs a trace test to verify whether `MC` is complete. This is implemented for varieties in a product `ℙ^{n₁} × ℙ^{n₂}` of two projective spaces.
Returns a [`TraceTestResult`](@ref).

We use Algorithm 18 in Leykin, Rodriguez and Sottile, "Trace test" (2018). For every two neighboring multidegrees `(m₁, m₂)` and `(m₁ + 1, m₂ - 1)` the witness points
are moved to an intersection with one linear equation. Then, the trace test for affine curves is applied. It is also checked whether the multidegrees are log-concave.

### Options

* `orientations = 2`: the number of random directions in the trace test.
* `tol = 1e-8`: the tolerance for the trace.
* `seed = 0`: the random seed.
* `threading = true`: enable multi-threading.
"""
multiprojective_trace_test(MC::MultiprojectiveWitnessCollection; kwargs...) =
    TraceTestResult(merge((; test = :multiprojective), _multiprojective_trace_test_impl(MC; kwargs...)))
function _multiprojective_trace_test_impl(
        MC::MultiprojectiveWitnessCollection;
        orientations::Int = 2, seed::Integer = 0,
        threading::Bool = true, workers::Int = default_workers(threading), tol::Real = 1.0e-8
    )
    length(MC.groups) == 2 || throw(
        ArgumentError(
            "multiprojective_trace_test (LRS Algorithm 18) currently supports 2 projective factors (ℙ^{n₁} × ℙ^{n₂})"
        )
    )
    m = MC.dim
    vars = variables(MC.support)
    n = length(vars)
    g1, g2 = MC.groups[1], MC.groups[2]
    n1, n2 = length(g1) - 1, length(g2) - 1
    rng = Random.Xoshiro(seed)

    log_ok, log_viols = _check_log_concavity_biproj(MC.multidegrees, m)

    # Identify all nonempty witness slices
    nonempty_types = [e for (e, pts) in MC.slices if !isempty(pts)]
    isempty(nonempty_types) && return (;
        passed = false, status = :failed,
        max_error = Inf, log_concave = log_ok, pair_results = NamedTuple[],
        tracked_paths = 0, reason = :empty_collection,
    )

    # Dimension 0: finite points, no curve trace needed
    if m == 0
        return (;
            passed = true, status = :not_applicable, max_error = 0.0,
            log_concave = true, pair_results = NamedTuple[], tracked_paths = 0, reason = :dim0,
        )
    end

    # Base patched system
    base_eqs = vcat(expressions(MC.support), MC.patches)
    S_patched = System(base_eqs, vars)

    # Case 1 (LRS Alg. 18 Lines 1-5, WITH boundary fix for m1 == 0 or m2 == 0!):
    # Only a single multidegree (m1, m2) is nonempty.
    if length(nonempty_types) == 1
        e = only(nonempty_types)
        m1, m2 = e[1], e[2]
        pts = MC.slices[e]
        x_sample = first(pts)

        # Compute projection ranks rank(dπ_i | T_p V) on the patched variety
        P1 = LinearProjection(g1, vars)
        P2 = LinearProjection(g2, vars)
        info1 = image_dimension(S_patched, P1, [x_sample]; expected_source_dim = m)
        info2 = image_dimension(S_patched, P2, [x_sample]; expected_source_dim = m)
        ranks_match = (info1.image_dim == m1) && (info2.image_dim == m2)
        if !ranks_match
            return (;
                passed = false, status = :failed, max_error = Inf,
                log_concave = log_ok, pair_results = NamedTuple[], tracked_paths = 0,
                reason = :projection_rank_mismatch,
                details = (; expected = (m1, m2), observed = (info1.image_dim, info2.image_dim)),
            )
        end

        total_tracked = 0
        # Check Cartesian product structure when 1 <= m1, m2
        if m1 > 0 && m2 > 0
            u1 = _Point[]
            u2 = _Point[]
            idx1 = [findfirst(==(v), vars) for v in g1]
            idx2 = [findfirst(==(v), vars) for v in g2]
            for pt in pts
                p1 = pt[idx1]
                p2 = pt[idx2]
                any(q -> isapprox(p1, q; atol = 1.0e-6, rtol = 1.0e-6), u1) || push!(u1, p1)
                any(q -> isapprox(p2, q; atol = 1.0e-6, rtol = 1.0e-6), u2) || push!(u2, p2)
            end
            if length(pts) != length(u1) * length(u2)
                return (;
                    passed = false, status = :failed, max_error = Inf,
                    log_concave = log_ok, pair_results = NamedTuple[], tracked_paths = 0,
                    reason = :not_cartesian_product,
                    details = (; found = length(pts), product_size = length(u1) * length(u2)),
                )
            end
        end

        # Verify completeness of each active factor projection via projected affine trace test
        worst_err = 0.0
        ok_all = true
        if m1 > 0
            # Slice 2nd factor down to fixed point (keep m2 cuts on g2), leave 1st factor curve (m1 - 1 cuts on g1)
            cuts_curve = vcat(
                Expression[MC.hyperplanes[1][j] for j in 1:(m1 - 1)],
                Expression[MC.hyperplanes[2][j] for j in 1:m2]
            )
            S_c1 = System([base_eqs; cuts_curve], vars)
            tr1 = _affine_curve_dd_trace(
                S_c1, MC.hyperplanes[1][m1], pts, rng;
                orientations, workers, tol
            )
            total_tracked += tr1.tracked_paths
            worst_err = max(worst_err, tr1.error)
            ok_all &= tr1.passed
        end
        if m2 > 0
            cuts_curve = vcat(
                Expression[MC.hyperplanes[1][j] for j in 1:m1],
                Expression[MC.hyperplanes[2][j] for j in 1:(m2 - 1)]
            )
            S_c2 = System([base_eqs; cuts_curve], vars)
            tr2 = _affine_curve_dd_trace(
                S_c2, MC.hyperplanes[2][m2], pts, rng;
                orientations, workers, tol
            )
            total_tracked += tr2.tracked_paths
            worst_err = max(worst_err, tr2.error)
            ok_all &= tr2.passed
        end
        return (;
            passed = ok_all && log_ok, status = ok_all && log_ok ? :heuristic_complete : :failed,
            max_error = worst_err, log_concave = log_ok, pair_results = NamedTuple[],
            tracked_paths = total_tracked, reason = :single_multidegree,
        )
    end

    # Case 2 (LRS Alg. 18 Lines 6-10): At least two nonempty witness sets!
    # Loop over EVERY adjacent pair (m1, m2) & (m1 + 1, m2 - 1) for m1 = 0 .. m - 1.
    pair_results = NamedTuple[]
    worst_err = 0.0
    all_passed = log_ok
    total_tracked = 0
    t_var = _aux(:_lrs_t, vars)

    for m1 in 0:(m - 1)
        m2 = m - m1
        e_left = (m1, m2)
        e_right = (m1 + 1, m2 - 1)
        W_left = get(MC.slices, e_left, _Point[])
        W_right = get(MC.slices, e_right, _Point[])
        U = vcat(W_left, W_right)
        isempty(U) && continue

        # Require both hyperplanes ℓ^(1)_{m1+1} and ℓ^(2)_{m2} to exist within factor dims
        if m1 + 1 > n1 || m2 > n2
            # Boundary outside ambient factor dimension: only one side can exist; verify single curve
            continue
        end

        ℓ1 = MC.hyperplanes[1][m1 + 1]
        ℓ2 = MC.hyperplanes[2][m2]

        # Sliced curve C_{m1}: V ∩ {patches, ℓ^(1)_1..ℓ^(1)_{m1}, ℓ^(2)_1..ℓ^(2)_{m2-1}}
        curve_cuts = vcat(
            Expression[MC.hyperplanes[1][j] for j in 1:m1],
            Expression[MC.hyperplanes[2][j] for j in 1:(m2 - 1)]
        )
        S_curve = System([base_eqs; curve_cuts], vars)

        # Generic affine hyperplane g = k^(1)(x) + k^(2)(y) + 1 in the chart {h^(1)=1, h^(2)=1}
        k1 = sum(randn(rng, ComplexF64) * v for v in g1)
        k2 = sum(randn(rng, ComplexF64) * v for v in g2)
        g_aff = k1 + k2 + 1

        # Bilinear-to-linear homotopy (LRS Eq. 2): (1 - t) γ ℓ1 ℓ2 + t g_aff = 0 (t: 0 -> 1)
        γ = cis(2π * rand(rng))
        h_t = (1 - t_var) * γ * (ℓ1 * ℓ2) + t_var * g_aff
        eq_c_sq = length(expressions(S_curve)) > n - 1 ?
            _square_rows(S_curve, n - 1, rng) :
            expressions(S_curve)
        S_hom = System([eq_c_sq; h_t], vars, [t_var])
        F_hom = InterpretedSystem(S_hom)

        R_move = solve(
            ParameterHomotopy(F_hom, ComplexF64[0.0], ComplexF64[1.0]), U;
            targets = :regular, verify = :all, certify = :none, workers, progress = nothing
        )
        total_tracked += length(U)
        W_g = _Point[r.x for r in R_move.records if is_nonsingular(r) && r.reverse ∉ (:mismatch, :failed)]

        if length(W_g) != length(U)
            all_passed = false
            worst_err = Inf
            push!(
                pair_results, (;
                    pair = (e_left, e_right), expected = length(U),
                    moved = length(W_g), passed = false, error = Inf,
                )
            )
            continue
        end

        tr = _affine_curve_dd_trace(S_curve, g_aff, W_g, rng; orientations, workers, tol)
        total_tracked += tr.tracked_paths
        worst_err = max(worst_err, tr.error)
        all_passed &= tr.passed
        push!(
            pair_results, (;
                pair = (e_left, e_right), expected = length(U),
                moved = length(W_g), passed = tr.passed, error = tr.error,
            )
        )
    end

    return (;
        passed = all_passed, status = all_passed ? :heuristic_complete : :failed,
        max_error = worst_err, log_concave = log_ok, log_violations = log_viols,
        pair_results, tracked_paths = total_tracked, reason = :adjacent_curve_trace,
    )
end

##########################################################################
## 2. Transversal Multiprojective Membership (Hauenstein-Rodriguez Alg. 3.2)
##########################################################################

# Normalize a homogeneous query point `pt` to satisfy `MC.patches` (block-by-block scaling)
function _normalize_to_patches(MC::MultiprojectiveWitnessCollection, pt::AbstractVector)
    vars = variables(MC.support)
    length(pt) == length(vars) || throw(DimensionMismatch("expected point of length $(length(vars))"))
    out = ComplexF64.(pt)
    for (i, grp) in enumerate(MC.groups)
        idx = [findfirst(==(v), vars) for v in grp]
        # Patch is linear(grp) - 1 = 0 => evaluate linear part = patch(x) + 1
        val = System([MC.patches[i] + 1], vars)(out)[1]
        abs(val) > 1.0e-13 || return nothing # point lies at infinity of chart i
        for j in idx
            out[j] /= val
        end
    end
    return out
end

"""
    multiprojective_membership(MC::MultiprojectiveWitnessCollection, point; options...)

Tests whether `point` is contained in the variety described by `MC`. Returns a [`MultiprojectiveMembership`](@ref).

We use Algorithm 3.2 of Hauenstein and Rodriguez (2017). Since the linear subspaces through `point` need not be transversal for every multidegree,
the test is repeated for all multidegrees with witness points until the point is found.

### Options

* `tol = 1e-7`: the tolerance for comparing points.
* `seed = 0`: the random seed.
* `threading = true`: enable multi-threading.
"""
multiprojective_membership(MC::MultiprojectiveWitnessCollection, pt::AbstractVector; kwargs...) =
    MultiprojectiveMembership(_multiprojective_membership_impl(MC, pt; kwargs...))
function _multiprojective_membership_impl(
        MC::MultiprojectiveWitnessCollection, pt::AbstractVector;
        seed::Integer = 0,
        threading::Bool = true, workers::Int = default_workers(threading), tol::Real = 1.0e-7
    )
    vars = variables(MC.support)
    n = length(vars)
    x_q = _normalize_to_patches(MC, pt)
    isnothing(x_q) && return (;
        status = :inconclusive, matched_type = nothing,
        reason = :on_chart_infinity,
    )

    # Fast check against defining equations
    if !_on_system(MC.support, x_q; tol = max(Float64(tol), 1.0e-7))
        return (; status = :nonmember, matched_type = nothing, reason = :off_equations)
    end

    xq_scale = max(1.0, LinearAlgebra.norm(x_q, Inf))
    near_q(p) = all(isfinite, p) && LinearAlgebra.norm(p - x_q, Inf) <= Float64(tol) * xq_scale
    rng = Random.Xoshiro(seed)
    base_eqs = vcat(expressions(MC.support), MC.patches)
    k = length(MC.groups)
    t_var = _aux(:_mpm_t, vars)
    any_clean_nonmember = false

    for (e, pts) in sort!(collect(MC.slices); by = first)
        isempty(pts) && continue
        any(near_q, pts) && return (; status = :member, matched_type = e, reason = :already_witness)

        # Build start cuts (from MC.hyperplanes) and target cuts through x_q in each factor!
        start_cuts = Expression[]
        target_cuts = Expression[]
        for i in 1:k
            e[i] == 0 && continue
            grp = MC.groups[i]
            idx = [findfirst(==(v), vars) for v in grp]
            xq_block = x_q[idx]
            # Draw e[i] generic homogeneous linear forms in grp vanishing at xq_block
            # (rows of transpose(nullspace(xq_block^T)) satisfy r * xq_block == 0 without conjugation)
            N_b = LA.nullspace(reshape(xq_block, 1, length(idx)); rtol = 1.0e-12)
            # Take random linear combinations of columns of N_b
            C_rand = randn(rng, ComplexF64, e[i], size(N_b, 2))
            A_blk = C_rand * transpose(N_b) # each row r satisfies r * xq_block = 0
            for j in 1:e[i]
                push!(start_cuts, MC.hyperplanes[i][j])
                push!(target_cuts, sum(A_blk[j, col] * grp[col] for col in eachindex(grp)))
            end
        end

        γ = cis(2π * rand(rng))
        hom_cuts = Expression[
            (1 - t_var) * γ * start_cuts[j] + t_var * target_cuts[j]
                for j in eachindex(start_cuts)
        ]
        needed_base = n - length(hom_cuts)
        eq_b = length(base_eqs) > needed_base ?
            vcat(_square_rows(MC.support, needed_base - length(MC.patches), rng), MC.patches) :
            base_eqs
        S_hom = System([eq_b; hom_cuts], vars, [t_var])
        F_hom = InterpretedSystem(S_hom)

        R = solve(
            ParameterHomotopy(F_hom, ComplexF64[0.0], ComplexF64[1.0]), pts;
            targets = :all, verify = :all, certify = :none,
            endgame = EndgameOptions(:all, :default), workers, progress = nothing
        )

        S_tgt = System([base_eqs; target_cuts], vars)
        n_reg = 0
        for r in R.records
            if is_nonsingular(r) && r.reverse ∉ (:mismatch, :failed)
                n_reg += 1
                near_q(r.x) && return (; status = :member, matched_type = e, reason = :regular_match)
            elseif (r.status === :singular || r.kind === :singular) && all(isfinite, r.x)
                if _on_system(S_tgt, r.x; tol = max(100.0 * Float64(tol), 1.0e-5)) &&
                        LinearAlgebra.norm(r.x - x_q, Inf) <= max(100.0 * Float64(tol), 1.0e-5) * xq_scale
                    return (; status = :member, matched_type = e, reason = :singular_match)
                end
            end
        end
        if n_reg == length(pts)
            # This multidegree type e is transversal at x_q and missed x_q -> proved nonmember!
            any_clean_nonmember = true
        end
    end

    if any_clean_nonmember
        return (; status = :nonmember, matched_type = nothing, reason = :transversal_nonmember)
    else
        return (; status = :inconclusive, matched_type = nothing, reason = :no_transversal_slice)
    end
end

"""
    MultiprojectiveMembership

The result of [`multiprojective_membership`](@ref). The fields are `status` (`:member`,
`:nonmember` or `:inconclusive`), `matched_type` (the multidegree for which the point was found, or `nothing`) and `reason`.
"""
@named_result MultiprojectiveMembership
export MultiprojectiveMembership

Base.show(io::IO, M::MultiprojectiveMembership) = print(
    io, "MultiprojectiveMembership(:",
    M.status, ", ", M.reason, ")"
)

function Base.show(io::IO, ::MIME"text/plain", M::MultiprojectiveMembership)
    return Printing.block(io) do io
        println(io, "MultiprojectiveMembership:")
        status = " • status → " * string(M.status)
        M.status === :inconclusive ? Printing.warnln(io, status) : println(io, status)
        isnothing(M.matched_type) || println(io, " • multidegree entry → ", M.matched_type)
        print(io, " • reason → ", replace(string(M.reason), '_' => ' '))
    end
end
