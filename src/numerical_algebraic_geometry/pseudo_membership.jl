##########################################################################
## Phase 2A: Closure & Constructible Membership, Codimension-1 Boundaries,
## Containment Pruning, and Intersections / Slicing Without Eliminating
##
## Implements:
## - `PseudoMembershipResult`, `pseudo_membership`, `membership(::PseudoWitnessSet, y)`
##   * Tier 1: Hauenstein-Sommese (2013) Lem. 1 & Rem. 2 Basic Membership (deg Y paths),
##             with singular-endpoint retention, projected Cauchy endgame on `π(x(t))`,
##             and automatic fiber-homogenized `ℙ^{n_fib} × ℂᵐ` escalation for `P_y`.
##   * Tier 2: Hauenstein-Sommese (2013) Lem. 4 Advanced Membership regenerative
##             slice cascade `M_0 → … → M_d` for excess-dimensional special fibers
##             when `y ∈ P_y \ C_y` and `dim(Y) > 1`.
## - `_prune_projected_components` upgrade using full closure membership
## - `projection_boundary` (Hauenstein-Sommese 2013 §3.1 codim-1 boundary via `V_P ∩ {s_0=0}`)
## - `slice_pseudo_witness` (cut `closure(π(X))` by explicit target equations)
## - `intersect_pseudo_witness_sets` (Hauenstein-Wampler 2017 diagonal & fiber-product)
##########################################################################

export PseudoMembershipResult, pseudo_membership, projection_boundary,
    intersect_pseudo_witness_sets, slice_pseudo_witness

"""
    PseudoMembershipResult

The result of [`pseudo_membership`](@ref) for a point `y ∈ ℂᵐ`. The fields `in_closure` and `in_image` are `true`, `false` or `missing`.

The `status` is one of the following:

* `:in_image`: a point `x` in `X` with `π(x) = y` was found.
* `:in_closure_only`: `y` is contained in the closure of `π(X)`, but not in `π(X)`.
* `:in_closure`: `y` is contained in the closure of `π(X)`. It was not tested or could not be decided whether `y` is contained in `π(X)`.
* `:nonmember`: `y` is not contained in the closure of `π(X)`.
* `:inconclusive`: the test could not be decided.
"""
struct PseudoMembershipResult
    status::Symbol
    in_closure::Union{Bool, Missing}
    in_image::Union{Bool, Missing}
    query::Vector{ComplexF64}
    lifts::Vector{_Point}
    projected_limits::Vector{_Point}
    accounting::Union{Nothing, PathAccounting}
    used_projected_endgame::Bool
    used_fiber_homogenization::Bool
    used_advanced_cascade::Bool
    details::NamedTuple
end

function Base.show(io::IO, r::PseudoMembershipResult)
    return print(
        io, "PseudoMembershipResult(", r.status,
        ", in_closure=", r.in_closure, ", in_image=", r.in_image,
        ", lifts=", length(r.lifts), ")"
    )
end

##########################################################################
## 1. Fiber-Only Homogenization in `ℙ^{n_fib} × ℂᵐ` (Hauenstein-Sommese §3.1)
##########################################################################

# Build coordinate splitting `x = M_pinv * u + N_fib * s` for a full-row-rank
# `LinearProjection` π(x) = M * x (with exact coordinate indexing fast path).
function _linear_fiber_split(π::LinearProjection, vars::Vector{Variable})
    m, n = size(π.matrix)
    m < n || return nothing
    if !isnothing(π.coordinate_indices)
        u_idx = π.coordinate_indices
        s_idx = Int[j for j in 1:n if !(j in u_idx)]
        M_pinv = zeros(ComplexF64, n, m)
        for (i, j) in enumerate(u_idx)
            M_pinv[j, i] = 1.0 + 0.0im
        end
        N_fib = zeros(ComplexF64, n, length(s_idx))
        for (i, j) in enumerate(s_idx)
            N_fib[j, i] = 1.0 + 0.0im
        end
        return (; u_idx, s_idx, M_pinv, N_fib, is_coord = true)
    end
    # General full-row-rank linear projection: SVD/QR split
    M = π.matrix
    r, _, _ = _robust_numerical_rank(M)
    r == m || return nothing
    M_pinv = M' * inv(M * M')
    N_fib = LA.nullspace(M; rtol = 1.0e-10)
    size(N_fib, 2) == n - m || return nothing
    return (; u_idx = nothing, s_idx = nothing, M_pinv, N_fib, is_coord = false)
end

# Homogenize a polynomial system `sys` ONLY in the fiber coordinates `s` using `s0`,
# producing a system in variables `[u_1..u_m, s0, s_1..s_{n-m}]` with a generic fiber patch
# `P(s0, s) = c0 * s0 + ∑ c_j * s_j - 1 = 0`.
function _fiber_homogenize_linear(sys::System, π::LinearProjection, rng::Random.AbstractRNG)
    vars = variables(sys)
    n = length(vars)
    m = target_dim(π)
    split = _linear_fiber_split(π, vars)
    isnothing(split) && return nothing
    k = n - m

    u_vars = [_aux(Symbol(:_fh_u_, i), vars) for i in 1:m]
    s0 = _aux(:_fh_s0, vars)
    s_vars = [_aux(Symbol(:_fh_s_, j), vars) for j in 1:k]
    hom_vars = vcat(u_vars, [s0], s_vars)

    # Express each original variable x_j as affine linear combination of u and (s / s0)
    x_subs = Dict{Variable, Expression}()
    if split.is_coord
        for (i, j) in enumerate(split.u_idx)
            x_subs[vars[j]] = Expression(u_vars[i])
        end
        for (i, j) in enumerate(split.s_idx)
            x_subs[vars[j]] = Expression(s_vars[i]) / Expression(s0)
        end
    else
        for j in 1:n
            terms = Expression[]
            for i in 1:m
                c = split.M_pinv[j, i]
                abs(c) > 1.0e-14 && push!(terms, c * u_vars[i])
            end
            for i in 1:k
                c = split.N_fib[j, i]
                abs(c) > 1.0e-14 && push!(terms, c * (Expression(s_vars[i]) / Expression(s0)))
            end
            x_subs[vars[j]] = isempty(terms) ? zero(Expression) : sum(terms)
        end
    end

    hom_eqs = Expression[]
    for f in expressions(sys)
        num, _ = ModelKit.get_num_den(ModelKit.subs(f, x_subs))
        iszero(num) || push!(hom_eqs, num)
    end

    # Generic affine patch on fiber projective coordinates [s0 : s1 : ... : sk]
    patch_coeffs = randn(rng, ComplexF64, k + 1)
    patch = patch_coeffs[1] * s0 + sum(patch_coeffs[j + 1] * s_vars[j] for j in 1:k) - 1

    # Helper to lift a finite point x ∈ ℂⁿ to [u; s0; s] on the patch
    function lift_point(x::AbstractVector{<:Number})
        xc = ComplexF64.(x)
        u = π(xc)
        s_aff = if split.is_coord
            ComplexF64[xc[j] for j in split.s_idx]
        else
            ComplexF64.(split.N_fib' * (xc - split.M_pinv * u))
        end
        denom = patch_coeffs[1] + sum(patch_coeffs[j + 1] * s_aff[j] for j in 1:k)
        s0_val = inv(denom)
        return vcat(u, [s0_val], s0_val .* s_aff)
    end

    # Helper to homogenize an extra linear fiber slice L_fib(x) = 0 into the same coordinates
    function hom_slice_rows(L_fib::LinearSubspace)
        codim(L_fib) == 0 && return Expression[]
        raw = HCCore.slice_rows(L_fib, vars)
        return Expression[first(ModelKit.get_num_den(ModelKit.subs(r, x_subs))) for r in raw]
    end

    return (;
        system = System(hom_eqs, hom_vars),
        patched_system = System([hom_eqs; patch], hom_vars),
        patch, patch_coeffs, vars = hom_vars, u_vars, s0, s_vars,
        x_subs, split, lift_point, hom_slice_rows,
    )
end

# Lift a nonlinear PolynomialMap or RationalMap to a graph system with LinearProjection onto u
function _graph_lift_map(support::System, π::Union{PolynomialMap, RationalMap})
    vars = variables(support)
    m = target_dim(π)
    u_vars = [_aux(Symbol(:_gr_u_, i), vars) for i in 1:m]
    if π isa PolynomialMap
        g = expressions(π.system)
        g_eqs = Expression[u_vars[i] - g[i] for i in 1:m]
        all_vars = vcat(vars, u_vars)
        S = System([expressions(support); g_eqs], all_vars)
        P_lin = LinearProjection(u_vars, all_vars)
        return S, P_lin, x -> vcat(ComplexF64.(x), π(x))
    else
        # RationalMap: q_i(x) * u_i - p_i(x) = 0 + saturation 1 - w * prod(unique_dens) = 0
        p_e = expressions(π.numerators)
        q_e = expressions(π.denominators)
        g_eqs = Expression[q_e[i] * u_vars[i] - p_e[i] for i in 1:m]
        if isempty(π.unique_denominators)
            all_vars = vcat(vars, u_vars)
            S = System([expressions(support); g_eqs], all_vars)
            P_lin = LinearProjection(u_vars, all_vars)
            return S, P_lin, x -> vcat(ComplexF64.(x), π(x))
        else
            w_sat = _aux(:_gr_w, vars)
            Q_prod = prod(π.unique_denominators)
            sat_eq = 1 - w_sat * Q_prod
            all_vars = vcat(vars, [w_sat], u_vars)
            S = System([expressions(support); g_eqs; sat_eq], all_vars)
            P_lin = LinearProjection(u_vars, all_vars)
            Q_interp = InterpretedSystem(System([Q_prod], vars))
            lift_fn = function (x)
                xc = ComplexF64.(x)
                qv = Q_interp(xc)[1]
                return vcat(xc, [inv(qv)], π(xc))
            end
            return S, P_lin, lift_fn
        end
    end
end

##########################################################################
## 2. Projected Cauchy Endgame for Divergent Upstairs Paths (`P_y` Detector)
##########################################################################

# Track a single divergent path `x_start` along `H(x, t)` (`t: 1 -> 0`) down to small
# radii `ρ`, evaluating a Cauchy loop average of `π(x(t))` around `t = 0`.
# Returns `(; converged::Bool, limit::Union{Nothing,_Point}, err::Float64, winding::Int, best_rho::Float64)`.
function _projected_cauchy_limit(
        H::ParameterHomotopy, proj::AbstractProjectionMap,
        x_start::Vector{ComplexF64};
        radii::Tuple = (1.0e-2, 1.0e-3, 1.0e-4, 1.0e-5),
        loop_points::Int = 8, max_winding::Int = 8, tol::Real = 1.0e-5
    )
    opts = TrackerOptions(; max_steps = 5_000, max_precision = :double_double)
    T = Tracker(H; options = opts)
    t_cur = ComplexF64(1.0)
    x_cur = copy(x_start)
    prev_mean = nothing
    best_limit = nothing
    best_err = Inf
    best_w = 0
    best_rho = NaN

    for ρ in radii
        r_step = track_segment(T, x_cur; from = t_cur, to = ComplexF64(ρ))
        is_success(r_step) || break
        x_cur = copy(r_step.x)
        t_cur = ComplexF64(ρ)

        # Evaluate direct sample and run a Cauchy loop around |t| = ρ
        y_direct = proj(x_cur)
        all(isfinite, y_direct) || continue

        # Track around circle t_k = ρ * cis(2 * pi * k / loop_points)
        y_sum = zeros(ComplexF64, target_dim(proj))
        x_loop = copy(x_cur)
        closed_w = 0
        ok_loop = true
        x0_scale = max(1.0, LinearAlgebra.norm(x_cur, Inf))
        y0_scale = max(1.0, LinearAlgebra.norm(y_direct, Inf))
        for w in 1:max_winding
            for k in 1:loop_points
                c_prev = ρ * cis(2 * Base.pi * (k - 1) / loop_points)
                c_next = ρ * cis(2 * Base.pi * k / loop_points)
                rl = track_segment(T, x_loop; from = c_prev, to = c_next)
                if !is_success(rl)
                    ok_loop = false
                    break
                end
                x_loop = rl.x
                yk = proj(x_loop)
                if !all(isfinite, yk)
                    ok_loop = false
                    break
                end
                y_sum .+= yk
            end
            ok_loop || break
            # Check closure either upstairs (scaled) or downstairs
            dx = LinearAlgebra.norm(x_loop - x_cur, Inf) / x0_scale
            dy = LinearAlgebra.norm(proj(x_loop) - y_direct, Inf) / y0_scale
            if dx < 1.0e-5 || (w >= 1 && dy < 1.0e-6 && dx < 1.0e-2)
                closed_w = w
                break
            end
        end

        y_est = if ok_loop && closed_w > 0
            y_sum ./ (closed_w * loop_points)
        else
            y_direct
        end
        best_rho = ρ
        if !isnothing(prev_mean)
            sc = max(1.0, LinearAlgebra.norm(y_est, Inf))
            err = LinearAlgebra.norm(y_est - prev_mean, Inf) / sc
            if err < best_err
                best_err = err
                best_limit = copy(y_est)
                best_w = closed_w
            end
            if err <= tol
                return (; converged = true, limit = copy(y_est), err, winding = closed_w, best_rho = ρ)
            end
        else
            best_limit = copy(y_est)
            best_w = closed_w
        end
        prev_mean = copy(y_est)
    end
    conv = !isnothing(best_limit) && best_err <= max(10.0 * Float64(tol), 1.0e-4)
    return (; converged = conv, limit = best_limit, err = best_err, winding = best_w, best_rho)
end

# Fiber-homogenized P_y check on a subset of divergent start representatives
function _fiber_homogenized_closure_check(
        PW::PseudoWitnessSet, y::Vector{ComplexF64},
        L_y::LinearSubspace, div_reps::Vector{_Point}, rng::Random.AbstractRNG;
        workers::Int = 1, tol::Real = 1.0e-6
    )
    isempty(div_reps) && return (; matched = false, limits = _Point[], used = false, all_resolved = true)
    # Build linear projection (either directly or via graph lift for nonlinear/rational maps)
    S_lin, P_lin, lift_map = if PW.map isa LinearProjection
        PW.support, PW.map, identity
    else
        _graph_lift_map(PW.support, PW.map)
    end
    fh = _fiber_homogenize_linear(S_lin, P_lin, rng)
    isnothing(fh) && return (; matched = false, limits = _Point[], used = false, all_resolved = false)

    m = target_dim(PW)
    d = PW.image_dim
    # Homogenize fixed fiber slice if present (on linear projection only; for graph lift, lift L_fib in original vars)
    hom_fib_eqs = if PW.map isa LinearProjection
        fh.hom_slice_rows(PW.fiber_slice)
    else
        # Lift original fiber slice rows into graph variables then fiber-homogenize
        if codim(PW.fiber_slice) == 0
            Expression[]
        else
            raw = HCCore.slice_rows(PW.fiber_slice, variables(PW.support))
            Expression[first(ModelKit.get_num_den(ModelKit.subs(r, fh.x_subs))) for r in raw]
        end
    end

    # Parameterized image slice directly in target coordinates u_vars
    a_params = [_aux(Symbol(:_fh_a_, i, :_, j), fh.vars) for j in 1:m for i in 1:d]
    b_params = [_aux(Symbol(:_fh_b_, i), fh.vars) for i in 1:d]
    params = vcat(a_params, b_params)
    im_eqs = Expression[
        sum(a_params[(j - 1) * d + i] * fh.u_vars[j] for j in 1:m) - b_params[i]
            for i in 1:d
    ]

    # Square up if overdetermined in homogeneous coordinates
    n_hom = length(fh.vars)
    needed_src = n_hom - 1 - length(hom_fib_eqs) - d # -1 for the patch equation
    base_eqs = expressions(fh.system)
    src_eqs = if length(base_eqs) > needed_src && needed_src > 0
        _square_rows(fh.system, needed_src, rng)
    else
        base_eqs
    end
    S_hom_param = System([src_eqs; fh.patch; hom_fib_eqs; im_eqs], fh.vars, params)
    F_hom = InterpretedSystem(S_hom_param)

    starts_hom = _Point[fh.lift_point(lift_map(x)) for x in div_reps]
    p0 = HCCore.subspace_to_params(PW.image_slice)
    py = HCCore.subspace_to_params(L_y)
    H = ParameterHomotopy(F_hom, p0, py)
    R = solve(
        H, starts_hom; targets = :all, verify = :none, certify = :none,
        endgame = EndgameOptions(:all, :default), workers, progress = nothing
    )

    y_scale = max(1.0, LinearAlgebra.norm(y, Inf))
    matched = false
    limits = _Point[]
    all_res = true
    for r in R.records
        if is_nonsingular(r) || ((r.status === :singular || r.kind === :singular) && all(isfinite, r.x))
            u_end = r.x[1:m]
            push!(limits, copy(u_end))
            if LinearAlgebra.norm(u_end - y, Inf) <= max(Float64(tol), 1.0e-5) * y_scale
                matched = true
            end
        elseif r.kind !== :at_infinity
            all_res = false
        end
    end
    return (; matched, limits, used = true, all_resolved = all_res)
end

##########################################################################
## 3. Tier 2: Hauenstein-Sommese Lemma 4 Advanced Constructible Membership
##########################################################################

# Decide `y ∈ π(X)` when `y ∈ P_y \ C_y` and `dim(Y) > 1` (handles excess-dim special fibers).
# For constrained X = V(F), implements the exact HS 2013 Lemma 4 regenerative slice cascade
# M_0 → M_1 → … → M_d starting from a witness set W_0 of the irreducible component X.
# For unconstrained X = ℂⁿ, checks directly whether the fiber π⁻¹(y) ∩ (domain of π) is nonempty.
function _advanced_constructible_membership(
        PW::PseudoWitnessSet, y::Vector{ComplexF64},
        rng::Random.AbstractRNG;
        source_witness::Union{Nothing, WitnessSet} = nothing,
        workers::Int = 1, tol::Real = 1.0e-7
    )
    vars = variables(PW.support)
    n = length(vars)
    m = target_dim(PW)
    d = PW.image_dim
    ℓ = PW.source_dim
    y_scale = max(1.0, LinearAlgebra.norm(y, Inf))
    near_y(q) = all(isfinite, q) && LinearAlgebra.norm(q - y, Inf) <= max(10.0 * Float64(tol), 1.0e-5) * y_scale

    # Fast exact path for unconstrained X = ℂⁿ: solve π(x) = y directly!
    if isempty(expressions(PW.support))
        fiber_eqs = if PW.map isa RationalMap
            p_e = expressions(PW.map.numerators)
            q_e = expressions(PW.map.denominators)
            Expression[p_e[i] - y[i] * q_e[i] for i in 1:m]
        else
            g = _map_expressions(PW.map, vars)
            Expression[g[i] - y[i] for i in 1:m]
        end
        D_fib = nid(System(fiber_eqs, vars); projective = false, seed = rand(rng, UInt64), workers)
        found_lifts = _Point[]
        for Wc in components(D_fib)
            for x in Wc.points
                _off_map_poles(PW.map, x; tol = 1.0e-10) || continue
                near_y(PW.map(x)) && push!(found_lifts, copy(x))
            end
        end
        if !isempty(found_lifts)
            return (;
                in_image = true, lifts = found_lifts, steps = 1,
                method = :direct_unconstrained_fiber,
            )
        end
        # Check whether D_fib had any unresolved loss
        aud = audit(D_fib)
        verdict = aud.status === :clean ? false : missing
        return (;
            in_image = verdict, lifts = _Point[], steps = 1,
            method = :direct_unconstrained_fiber,
        )
    end

    # Constrained variety X ⊆ V(F):
    # Obtain generic witness set W_0 for the specific irreducible component X containing PW's lifts.
    W0 = source_witness
    if isnothing(W0)
        D_src = nid(PW.support; projective = false, dimensions = (ℓ,), seed = rand(rng, UInt64), workers)
        comps = components(D_src, ℓ)
        if length(comps) == 1
            W0 = only(comps)
        elseif !isempty(comps) && !isempty(PW.lifts)
            x_ref = first(PW.lifts[1])
            for Wc in comps
                if membership(Wc, x_ref; seed = rand(rng, UInt64), workers) === :member
                    W0 = Wc
                    break
                end
            end
        end
    end

    # If LinearProjection and we have W0, run the EXACT HS 2013 Lemma 4 linear slice cascade!
    if !isnothing(W0) && PW.map isa LinearProjection
        M = PW.map.matrix
        # Build d generic target hyperplanes through y: Lhat_i(π(x)) = (a_i' * M) * x - a_i' * y = 0
        L_y = _slice_through_point(y, d, rng)
        A_hat = L_y.A * M        # d × n
        b_hat = L_y.b            # d

        # Current slice rows: start with W0.slice (ℓ rows)
        cur_A = copy(W0.slice.A)
        cur_b = copy(W0.slice.b)
        cur_pts = copy.(W0.points)
        found_lifts = _Point[]
        all_clean = true

        # Guard against divergent paths (e.g. s ~ 1e16) masquerading as finite lifts
        lift_norm_cap = 1.0e7 * max(1.0, y_scale, maximum(x -> LinearAlgebra.norm(x, Inf), W0.points))
        # Cascade i = 1 .. d: replace row i of (cur_A, cur_b) with (A_hat[i,:], b_hat[i])
        for step in 1:d
            isempty(cur_pts) && break
            next_A = copy(cur_A)
            next_b = copy(cur_b)
            next_A[step, :] .= A_hat[step, :]
            next_b[step] = b_hat[step]
            L_cur = LinearSubspace(cur_A, cur_b)
            L_next = LinearSubspace(next_A, next_b)

            R = solve(
                W0.support, cur_pts;
                start_subspace = L_cur, target_subspace = L_next,
                rng = Random.Xoshiro(rand(rng, UInt64)), workers,
                targets = :all, verify = :none, certify = :none,
                endgame = EndgameOptions(:all, :default), progress = nothing
            )

            S_next = HCCore.sliced_system(W0.support, L_next)
            F_next = InterpretedSystem(S_next)
            next_spec = Certification.row_scale_spec(S_next)
            next_pts = _Point[]
            for r in R.records
                if is_nonsingular(r) && all(isfinite, r.x)
                    ref_r = _refine_dd_system(F_next, [r.x]; workers = 1)
                    x_dd = ref_r.points[1]
                    x_f = ComplexF64.(x_dd)
                    r_dd = Certification.dd_scaled_residual(next_spec, x_dd)
                    if all(isfinite, x_f) && LinearAlgebra.norm(x_f, Inf) <= lift_norm_cap &&
                            isfinite(r_dd) && r_dd <= max(1.0e-8, 100.0 * Float64(tol))
                        q = PW.map(x_f)
                        if near_y(q) && _on_system(PW.support, x_f; tol = max(10.0 * Float64(tol), 1.0e-8))
                            push!(found_lifts, x_f)
                        else
                            push!(next_pts, x_f)
                        end
                    end
                elseif (r.status === :singular || r.kind === :singular) && all(isfinite, r.x)
                    eg_ok = isnothing(r.endgame) || (
                        r.endgame.confirmation !== :max_steps &&
                            (!isfinite(r.endgame.accuracy) || r.endgame.accuracy <= max(100.0 * Float64(tol), 1.0e-4))
                    )
                    if eg_ok && LinearAlgebra.norm(r.x, Inf) <= lift_norm_cap &&
                            _on_system(S_next, r.x; tol = max(10.0 * Float64(tol), 1.0e-6)) &&
                            _on_system(PW.support, r.x; tol = max(10.0 * Float64(tol), 1.0e-6))
                        q = PW.map(r.x)
                        if near_y(q)
                            push!(found_lifts, copy(r.x))
                        end
                    end
                elseif r.kind !== :at_infinity
                    all_clean = false
                end
            end
            if !isempty(found_lifts)
                return (;
                    in_image = true, lifts = found_lifts, steps = step,
                    method = :hs_lemma4_cascade,
                )
            end
            cur_A = next_A
            cur_b = next_b
            cur_pts = next_pts
        end
        verdict = all_clean ? false : missing
        return (;
            in_image = verdict, lifts = _Point[], steps = d,
            method = :hs_lemma4_cascade,
        )
    end

    # General nonlinear/rational constrained fallback: solve fiber X ∩ π⁻¹(y) directly via NID
    # and confirm any candidate lift belongs to the component X (via W0 membership if available).
    fiber_eqs = if PW.map isa RationalMap
        p_e = expressions(PW.map.numerators)
        q_e = expressions(PW.map.denominators)
        Expression[p_e[i] - y[i] * q_e[i] for i in 1:m]
    else
        g = _map_expressions(PW.map, vars)
        Expression[g[i] - y[i] for i in 1:m]
    end
    S_fib = System([expressions(PW.support); fiber_eqs], vars)
    D_fib = nid(S_fib; projective = false, seed = rand(rng, UInt64), workers)
    found_lifts = _Point[]
    for Wc in components(D_fib)
        for x in Wc.points
            _off_map_poles(PW.map, x; tol = 1.0e-10) || continue
            near_y(PW.map(x)) || continue
            if isnothing(W0) || membership(W0, x; seed = rand(rng, UInt64), workers) === :member
                push!(found_lifts, copy(x))
            end
        end
    end
    if !isempty(found_lifts)
        return (; in_image = true, lifts = found_lifts, steps = 1, method = :direct_fiber_nid)
    end
    aud = audit(D_fib)
    verdict = aud.status === :clean ? false : missing
    return (; in_image = verdict, lifts = _Point[], steps = 1, method = :direct_fiber_nid)
end

##########################################################################
## 4. Main Entry Points: `pseudo_membership` & `membership`
##########################################################################

# Local to one ordered batch. The system can contain random row combinations,
# so each query needs its own copy of the RNG just after construction.
struct _PseudoMembershipSetup
    F::InterpretedSystem
    p0::Vector{ComplexF64}
    rng::Random.Xoshiro
end

"""
    pseudo_membership(PW::PseudoWitnessSet, y; options...)

Tests whether the point `y ∈ ℂᵐ` is contained in the image `π(X)` or in its closure. Returns a [`PseudoMembershipResult`](@ref). See also [`membership`](@ref).

The linear subspace of the image is moved to a subspace through `y`. If one of the image points moves to `y`, then `y` is in the closure. If the corresponding
preimage also converges, `y` is in the image. Otherwise, the fiber over `y` has to be computed, if the dimension of the image is larger than one.
See Hauenstein and Sommese, "Membership tests for images of algebraic sets by linear projections" (2013).

### Options

* `mode = :auto`: if `:closure`, it is only tested whether `y` is contained in the closure of the image. For `:image` and `:auto` it is also tested whether `y` is contained in the image.
* `tol = 1e-7`: the tolerance for comparing points.
* `seed = 0`: the random seed.
* `threading = true`: enable multi-threading.
"""
pseudo_membership(PW::PseudoWitnessSet, y::AbstractVector; kwargs...) =
    _pseudo_membership(PW, y, nothing; kwargs...)

Base.@nospecializeinfer function _pseudo_membership(
        PW::PseudoWitnessSet,
        @nospecialize(y_in::AbstractVector), cache;
        mode::Symbol = :auto, seed::Integer = 0,
        threading::Bool = true, workers::Int = default_workers(threading),
        tol::Real = 1.0e-7, assume_complete::Bool = false,
        @nospecialize(source_witness::Union{Nothing, WitnessSet} = nothing)
    )
    mode in (:auto, :closure, :image) ||
        throw(ArgumentError("mode must be :auto, :closure, or :image; got :$mode"))
    m = target_dim(PW)
    length(y_in) == m || throw(DimensionMismatch("expected query point of length $m, got $(length(y_in))"))
    tol_f = Float64(tol)
    tol_f > 0 && all(isfinite, y_in) || throw(ArgumentError("expected finite query point and positive tol"))
    _pseudo_membership_impl(
        PW, ComplexF64[ComplexF64(z) for z in y_in], mode, UInt64(seed),
        workers, tol_f, assume_complete, source_witness, cache
    )
end

Base.@nospecializeinfer @noinline function _pseudo_membership_impl(
        PW::PseudoWitnessSet,
        y::Vector{ComplexF64}, mode::Symbol, seed::UInt64, workers::Int, tol::Float64,
        assume_complete::Bool, @nospecialize(source_witness::Union{Nothing, WitnessSet}), cache
    )
    m = target_dim(PW)
    y_scale = max(1.0, LinearAlgebra.norm(y, Inf))
    near_y(q) = all(isfinite, q) && LinearAlgebra.norm(q - y, Inf) <= tol * y_scale
    near_y_loose(q) = all(isfinite, q) && LinearAlgebra.norm(q - y, Inf) <= max(100.0 * tol, 1.0e-5) * y_scale

    # Fast check: already matches one of the stored image points
    for (idx, q) in enumerate(PW.images)
        if near_y(q)
            return PseudoMembershipResult(
                :in_image, true, true, y,
                [copy(first(PW.lifts[idx]))], [copy(q)], nothing, false, false, false,
                (; matched_existing = idx)
            )
        end
    end

    d = PW.image_dim
    # 0-dimensional image
    if d == 0
        is_complete_pw = assume_complete || PW.coverage in (:degree_bound, :numerical)
        if is_complete_pw
            return PseudoMembershipResult(
                :nonmember, false, false, y,
                _Point[], copy.(PW.images), nothing, false, false, false, (;)
            )
        else
            return PseudoMembershipResult(
                :inconclusive, missing, missing, y,
                _Point[], copy.(PW.images), nothing, false, false, false, (; reason = :partial_pw)
            )
        end
    end

    # Dominant map (image_dim == target_dim): closure(π(X)) == ℂᵐ!
    if d == m && mode === :closure
        return PseudoMembershipResult(
            :in_closure, true, missing, y,
            _Point[], [copy(y)], nothing, false, false, false, (; dominant = true)
        )
    end

    reps = _representative_lifts(PW)
    isempty(reps) && return PseudoMembershipResult(
        :inconclusive, missing, missing, y,
        _Point[], _Point[], nothing, false, false, false, (; reason = :empty_pw)
    )

    # Tier 1: Basic Membership Test (HS 2013 Lem. 1 & Rem. 2) — deg(Y) paths!
    setup = isnothing(cache) ? nothing : cache[]
    if isnothing(setup)
        rng = Random.Xoshiro(seed)
        S_param, _, _ = _build_projected_param_system(
            PW.support, PW.map, PW.source_dim,
            PW.fiber_slice, d, rng
        )
        F_param = InterpretedSystem(S_param)
        p0 = HCCore.subspace_to_params(PW.image_slice)
        isnothing(cache) || (cache[] = _PseudoMembershipSetup(F_param, p0, copy(rng)))
    else
        F_param, p0, rng = setup.F, setup.p0, copy(setup.rng)
    end
    L_y = _slice_through_point(y, d, rng)
    p_y = HCCore.subspace_to_params(L_y)

    H_basic = ParameterHomotopy(F_param, p0, p_y)
    R = solve(
        H_basic, reps;
        targets = :all, verify = :all, certify = :none,
        endgame = EndgameOptions(:all, :default),
        workers, progress = nothing
    )

    S_target_full = _build_upstairs_sliced_system(PW.support, PW.map, L_y, PW.fiber_slice)
    full_spec = Certification.row_scale_spec(S_target_full)
    p_y_dd = ComplexDF64.(p_y)

    finite_lifts = _Point[]
    proj_limits = _Point[]
    div_indices = Int[]
    matched_Cy = false
    matched_Py = false

    n_starts = length(reps)
    n_reg = n_exc = n_hdim = n_defl = n_inf = n_susp = n_fail = 0

    # Guard against divergent paths (e.g. s ~ t^{-2} ~ 1e16) masquerading as finite singular lifts
    lift_norm_cap = 1.0e7 * max(1.0, y_scale, maximum(x -> LinearAlgebra.norm(x, Inf), reps))
    for (i, r) in enumerate(R.records)
        if is_nonsingular(r) && r.reverse ∉ (:mismatch, :failed)
            x_dd = only(Certification.refine_dd_batch(F_param, [r.x], p_y_dd, 1))
            x_f = ComplexF64.(x_dd)
            r_dd = Certification.dd_scaled_residual(full_spec, x_dd)
            if all(isfinite, x_f) && LinearAlgebra.norm(x_f, Inf) <= lift_norm_cap &&
                    isfinite(r_dd) && r_dd <= max(1.0e-8, 100.0 * Float64(tol)) &&
                    _off_map_poles(PW.map, x_dd; tol = 1.0e-12)
                n_reg += 1
                q = ComplexF64.(PW.map(x_dd))
                push!(proj_limits, q)
                if near_y(q) && LinearAlgebra.norm(L_y.A * q - L_y.b, Inf) <= max(1.0e-8, 100.0 * Float64(tol)) * y_scale
                    matched_Cy = true
                    matched_Py = true
                    push!(finite_lifts, x_f)
                end
            elseif !all(isfinite, x_f) || LinearAlgebra.norm(x_f, Inf) > lift_norm_cap
                n_inf += 1
                push!(div_indices, i)
            else
                n_exc += 1
            end
        elseif (r.status === :singular || r.kind === :singular) && all(isfinite, r.x)
            # Retain genuine finite singular endpoints (cusps, branch points, singular points of Y),
            # but route huge-norm or unconverged singular endpoints to the divergent P_y detector!
            x_norm = LinearAlgebra.norm(r.x, Inf)
            eg_ok = isnothing(r.endgame) || (
                r.endgame.confirmation !== :max_steps &&
                    (!isfinite(r.endgame.accuracy) || r.endgame.accuracy <= max(100.0 * Float64(tol), 1.0e-4))
            )
            if x_norm <= lift_norm_cap && eg_ok &&
                    _on_system(S_target_full, r.x; tol = max(10.0 * Float64(tol), 1.0e-6)) &&
                    _off_map_poles(PW.map, r.x; tol = 1.0e-10)
                q = PW.map(r.x)
                slice_err = LinearAlgebra.norm(L_y.A * q - L_y.b, Inf)
                push!(proj_limits, q)
                if near_y_loose(q) && slice_err <= max(100.0 * Float64(tol), 1.0e-5) * y_scale
                    matched_Cy = true
                    matched_Py = true
                    push!(finite_lifts, copy(r.x))
                    n_reg += 1
                else
                    n_susp += 1
                end
            else
                n_susp += 1
                push!(div_indices, i)
            end
        elseif r.kind === :at_infinity
            n_inf += 1
            push!(div_indices, i)
        else
            n_fail += 1
            push!(div_indices, i)
        end
    end

    acct = PathAccounting(n_starts, n_reg, n_exc, n_hdim, n_defl, n_inf, n_susp, n_fail)

    # If y ∈ C_y already found -> immediately `:in_image`!
    if matched_Cy
        return PseudoMembershipResult(
            :in_image, true, true, y,
            finite_lifts, proj_limits, acct, false, false, false,
            (; in_Cy = true, in_Py = true, diverged = length(div_indices))
        )
    end

    # Check divergent paths for P_y via Projected Cauchy Endgame, then Fiber Homogenization if ambiguous
    used_proj_eg = false
    used_fib_hom = false
    ambiguous_div = Int[]

    if !isempty(div_indices)
        used_proj_eg = true
        for idx in div_indices
            res_c = _projected_cauchy_limit(H_basic, PW.map, reps[idx]; tol = max(10.0 * Float64(tol), 1.0e-5))
            if !isnothing(res_c.limit)
                push!(proj_limits, res_c.limit)
                if near_y_loose(res_c.limit)
                    matched_Py = true
                elseif !res_c.converged
                    push!(ambiguous_div, idx)
                end
            else
                push!(ambiguous_div, idx)
            end
        end
    end

    # Escalate unresolved divergent paths (or any divergent path on dominant map where P_y must be true)
    # to exact fiber homogenization in `ℙ^{n_fib} × ℂᵐ`!
    if !matched_Py && !isempty(ambiguous_div)
        fh_res = _fiber_homogenized_closure_check(
            PW, y, L_y, reps[ambiguous_div], rng;
            workers, tol = max(10.0 * Float64(tol), 1.0e-5)
        )
        used_fib_hom = fh_res.used
        append!(proj_limits, fh_res.limits)
        if fh_res.matched
            matched_Py = true
            empty!(ambiguous_div)
        elseif fh_res.all_resolved
            empty!(ambiguous_div)
        end
    end

    # For a dominant map (d == m), every point is algebraically in closure(π(X)) == ℂᵐ
    if d == m
        matched_Py = true
    end

    # Decision tree (HS 2013 Lemma 1 & Lemma 4)
    if !matched_Py
        is_complete_pw = assume_complete ||
            (PW.coverage in (:degree_bound, :numerical) && PW.trace_status in (:heuristic_complete, :not_applicable))
        if is_complete_pw && isempty(ambiguous_div) && n_fail == 0 && n_susp == 0
            return PseudoMembershipResult(
                :nonmember, false, false, y,
                _Point[], proj_limits, acct, used_proj_eg, used_fib_hom, false,
                (; in_Cy = false, in_Py = false)
            )
        else
            return PseudoMembershipResult(
                :inconclusive, missing, missing, y,
                _Point[], proj_limits, acct, used_proj_eg, used_fib_hom, false,
                (;
                    in_Cy = false, in_Py = false, ambiguous_diverged = length(ambiguous_div),
                    complete_pw = is_complete_pw,
                )
            )
        end
    end

    # Here: y ∈ P_y \ C_y (confirmed in closure, no finite lift found in Basic Test!)
    if mode === :closure
        return PseudoMembershipResult(
            :in_closure, true, missing, y,
            _Point[], proj_limits, acct, used_proj_eg, used_fib_hom, false,
            (; in_Cy = false, in_Py = true)
        )
    end

    # HS 2013 Lemma 1(3): when dim(Y) == 1, y ∈ C_y ⟺ y ∈ π(X) -> immediately `:in_closure_only`!
    if d == 1 && n_fail == 0 && n_susp == 0
        return PseudoMembershipResult(
            :in_closure_only, true, false, y,
            _Point[], proj_limits, acct, used_proj_eg, used_fib_hom, false,
            (; in_Cy = false, in_Py = true, lemma1_dim1 = true)
        )
    end

    # Tier 2: HS 2013 Lemma 4 Advanced Membership Test (when dim(Y) > 1 or suspicious basic path)
    adv = _advanced_constructible_membership(PW, y, rng; source_witness, workers, tol)
    if adv.in_image === true
        return PseudoMembershipResult(
            :in_image, true, true, y,
            adv.lifts, proj_limits, acct, used_proj_eg, used_fib_hom, true,
            (; in_Cy = false, in_Py = true, advanced = adv)
        )
    elseif adv.in_image === false
        return PseudoMembershipResult(
            :in_closure_only, true, false, y,
            _Point[], proj_limits, acct, used_proj_eg, used_fib_hom, true,
            (; in_Cy = false, in_Py = true, advanced = adv)
        )
    else
        return PseudoMembershipResult(
            :in_closure, true, missing, y,
            _Point[], proj_limits, acct, used_proj_eg, used_fib_hom, true,
            (; in_Cy = false, in_Py = true, advanced = adv)
        )
    end
end

function membership(PW::PseudoWitnessSet, y::AbstractVector; kwargs...)
    return pseudo_membership(PW, y; kwargs...).status
end

function _pseudo_membership_value(
        y::AbstractVector{<:Number}, PW::PseudoWitnessSet, cache;
        mode::Symbol = :closure, kwargs...
    )
    res = _pseudo_membership(PW, y, cache; mode, kwargs...)
    return mode === :image ? res.in_image : res.in_closure
end

membership(y::AbstractVector{<:Number}, PW::PseudoWitnessSet; kwargs...) =
    _pseudo_membership_value(y, PW, nothing; kwargs...)

function membership(ys::AbstractVector{<:AbstractVector}, PW::PseudoWitnessSet; kwargs...)
    length(ys) <= 1 && return [membership(y, PW; kwargs...) for y in ys]
    cache = Ref{Union{Nothing, _PseudoMembershipSetup}}(nothing)
    # Stored points, finite images and dominant closures need no solver.
    # Start the outer BLAS guard only after the first actual transport.
    guarded::Bool = false
    return try
        map(ys) do y
            if !guarded && !isnothing(cache[]) && isnothing(Progress.observer())
                LA.blas_guard_enter!()
                guarded = true
            end
            _pseudo_membership_value(y, PW, cache; kwargs...)
        end
    finally
        guarded && LA.blas_guard_exit!()
    end
end

function membership(
        PD::ProjectedDecomposition, y::AbstractVector;
        mode::Symbol = :auto, kwargs...
    )
    best = :nonmember
    any_inconc = false
    for PW in PD.components
        s = membership(PW, y; mode, kwargs...)
        s === :in_image && return :in_image
        if s === :in_closure_only || s === :in_closure
            best = s
        elseif s === :inconclusive
            any_inconc = true
        end
    end
    return best !== :nonmember ? best : (any_inconc ? :inconclusive : :nonmember)
end

##########################################################################
## 5. Phase 2 Containment Pruning Upgrade for `project_decomposition`
##########################################################################

function _prune_projected_components(
        pws::Vector{PseudoWitnessSet};
        seed::Integer = 0, workers::Int = 1, tol::Real = 1.0e-7
    )
    # Sort descending by (image_dim, degree) so maximal components are kept first
    order = sortperm(eachindex(pws); by = i -> (image_dim(pws[i]), degree(pws[i])), rev = true)
    rng = Random.Xoshiro(seed)
    kept = PseudoWitnessSet[]
    kept_orig = Int[]
    pruned = NamedTuple[]

    for idx in order
        pw = pws[idx]
        isempty(pw.images) && (push!(pruned, (; component = idx, reason = :empty, kept = 0)); continue)
        y_probe = pw.images[1]
        contained_in = 0
        reason = :none
        for (kj, kw) in enumerate(kept)
            image_dim(kw) < image_dim(pw) && continue
            res = pseudo_membership(
                kw, y_probe; mode = :closure,
                seed = rand(rng, UInt64), workers, tol
            )
            if res.in_closure === true
                if image_dim(kw) > image_dim(pw)
                    contained_in = kept_orig[kj]
                    reason = :contained_in_higher_dim
                    break
                elseif degree(kw) == degree(pw)
                    # Check reverse inclusion to confirm identical irreducible closure
                    rev = pseudo_membership(
                        pw, kw.images[1]; mode = :closure,
                        seed = rand(rng, UInt64), workers, tol
                    )
                    if rev.in_closure === true
                        contained_in = kept_orig[kj]
                        reason = :duplicate_image
                        break
                    end
                end
            end
        end
        if contained_in > 0
            push!(pruned, (; component = idx, reason, kept = contained_in))
        else
            push!(kept, pw)
            push!(kept_orig, idx)
        end
    end
    return kept, pruned
end

##########################################################################
## 6. Codimension-1 Boundary `closure(closure(π(X)) \ π(X))` (HS 2013 §3.1)
##########################################################################

"""
    projection_boundary(PW::PseudoWitnessSet; seed = 0, threading = true, tol = 1e-7)

Computes the components of codimension one in the closure of `closure(π(X)) \\ π(X)`. These are the points which are contained in the closure of the image, but not in the image itself.
Returns a [`PseudoWitnessCollection`](@ref). The components are in the field `boundary_components`.

For this, we homogenize the equations of `X` in the variables of the fiber and intersect with the hyperplane at infinity. The components of the intersection are projected
to `ℂᵐ`. Then, we test with [`pseudo_membership`](@ref) which of the images are not contained in `π(X)`. See Hauenstein and Sommese (2013), Section 3.1.
"""
projection_boundary(PW::PseudoWitnessSet; kwargs...) =
    PseudoWitnessCollection(merge((; operation = :projection_boundary), _projection_boundary_impl(PW; kwargs...)))
function _projection_boundary_impl(
        PW::PseudoWitnessSet;
        seed::Integer = 0,
        threading::Bool = true, workers::Int = default_workers(threading), tol::Real = 1.0e-7
    )
    PW.image_dim >= 1 || return (;
        boundary_components = PseudoWitnessSet[],
        candidates = PseudoWitnessSet[], decomposition = nothing,
    )
    rng = Random.Xoshiro(seed)

    # Lift nonlinear/rational maps to their graph with linear projection onto target coords
    S_lin, P_lin, _ = if PW.map isa LinearProjection
        PW.support, PW.map, identity
    else
        _graph_lift_map(PW.support, PW.map)
    end
    fh = _fiber_homogenize_linear(S_lin, P_lin, rng)
    isnothing(fh) && throw(
        ArgumentError(
            "projection_boundary requires a fiber dimension or non-injective ambient coordinates (n > m)"
        )
    )

    # Intersect V_P (on random fiber patch) with fiber infinity {s_0 = 0}
    S_inf = System([expressions(fh.patched_system); Expression(fh.s0)], fh.vars)
    target_src_dim = PW.source_dim - 1
    target_src_dim >= 0 || return (;
        boundary_components = PseudoWitnessSet[],
        candidates = PseudoWitnessSet[], decomposition = nothing,
    )

    D_inf = nid(S_inf; projective = false, dimensions = (target_src_dim,), seed = rand(rng, UInt64), workers)
    P_u = LinearProjection(fh.u_vars, fh.vars)

    candidates = PseudoWitnessSet[]
    boundary_comps = PseudoWitnessSet[]
    for Wc in components(D_inf, target_src_dim)
        isempty(Wc.points) && continue
        dinfo = image_dimension(Wc.support, P_u, Wc.points; expected_source_dim = target_src_dim)
        dinfo.consistent_image || continue
        dinfo.image_dim == PW.image_dim - 1 || continue
        pw_c = pseudo_witness_set(
            Wc, P_u; method = :specialization,
            seed = rand(rng, UInt64), workers, tol, do_trace = (dinfo.image_dim > 0)
        )
        isempty(pw_c.images) && continue
        push!(candidates, pw_c)
        # Test whether generic point of this infinity projection lies in closure(π(X)) \ π(X)
        y_test = pw_c.images[1]
        mres = pseudo_membership(
            PW, y_test; mode = :image,
            seed = rand(rng, UInt64), workers, tol
        )
        if mres.status === :in_closure_only
            push!(boundary_comps, pw_c)
        end
    end

    if length(boundary_comps) > 1
        boundary_comps, _ = _prune_projected_components(
            boundary_comps;
            seed = rand(rng, UInt64), workers, tol
        )
    end
    return (; boundary_components = boundary_comps, candidates, decomposition = D_inf)
end

##########################################################################
## 7. Slicing & Intersections of Pseudo-Witness Sets Without Eliminating
##########################################################################

"""
    slice_pseudo_witness(PW::PseudoWitnessSet, eqs, target_vars; seed = 0, threading = true, tol = 1e-7)

Intersects the closure of the image described by `PW` with the variety defined by the polynomials `eqs` in the variables `target_vars`. For this, the polynomials are pulled back to `X`, and
the components of the resulting variety are projected. Equations for the image are not needed. Returns a [`PseudoWitnessCollection`](@ref).

Note that the system of `PW` can define more than `X`, for example if `PW` was computed from a component of
[`decompose`](@ref). Therefore, every component is tested with [`pseudo_membership`](@ref), and only those contained in the closure of the image are
returned in `components`. If the test is inconclusive, the component is returned in `unresolved`.
"""
slice_pseudo_witness(PW::PseudoWitnessSet, eqs, target_vars::AbstractVector{Variable}; kwargs...) =
    PseudoWitnessCollection(merge((; operation = :slice), _slice_pseudo_witness_impl(PW, eqs, target_vars; kwargs...)))
function _slice_pseudo_witness_impl(
        PW::PseudoWitnessSet, eqs, target_vars::AbstractVector{Variable};
        seed::Integer = 0,
        threading::Bool = true, workers::Int = default_workers(threading),
        tol::Real = 1.0e-7, prune::Bool = true
    )
    m = target_dim(PW)
    length(target_vars) == m || throw(DimensionMismatch("expected $m target variables"))
    exprs_in = eqs isa ModelKit.Symbolic ? Expression[Expression(eqs)] :
        eqs isa System ? expressions(eqs) :
        Expression.(eqs)
    vars = variables(PW.support)
    # Substitute target_vars => π(x) and clear denominators if RationalMap
    sub_dict = if PW.map isa RationalMap
        p_e = expressions(PW.map.numerators)
        q_e = expressions(PW.map.denominators)
        Dict(target_vars[i] => p_e[i] / q_e[i] for i in 1:m)
    else
        g = _map_expressions(PW.map, vars)
        Dict(target_vars[i] => g[i] for i in 1:m)
    end
    pulled = Expression[]
    for e in exprs_in
        num, _ = ModelKit.get_num_den(ModelKit.subs(e, sub_dict))
        iszero(num) || push!(pulled, num)
    end
    S_cut = System([expressions(PW.support); pulled], vars)
    D_cut = nid(S_cut; projective = false, seed, workers)
    # Filter to components lying off RationalMap poles, then project
    rng = Random.Xoshiro(seed)
    pws, unresolved = PseudoWitnessSet[], PseudoWitnessSet[]
    for Wc in components(D_cut)
        isempty(Wc.points) && continue
        all(x -> _off_map_poles(PW.map, x; tol = 1.0e-10), Wc.points) || continue
        pw_c = pseudo_witness_set(Wc, PW.map; seed = rand(rng, UInt64), workers, tol)
        isempty(pw_c.images) && continue
        inside = pseudo_membership(
            PW, first(pw_c.images); mode = :closure,
            seed = rand(rng, UInt64), workers, tol
        ).in_closure
        ismissing(inside) ? push!(unresolved, pw_c) : inside && push!(pws, pw_c)
    end
    if prune && length(pws) > 1
        pws, _ = _prune_projected_components(pws; seed = rand(rng, UInt64), workers, tol)
    end
    return (; components = pws, unresolved, decomposition = D_cut)
end

"""
    intersect_pseudo_witness_sets(PW1::PseudoWitnessSet, PW2::PseudoWitnessSet; options...)

Computes the intersection of `closure(π₁(X₁))` and `closure(π₂(X₂))` in `ℂᵐ`. Returns a [`PseudoWitnessCollection`](@ref).
See Hauenstein and Wampler (2017).

### Options

* `method = :auto`: Possible values are
  - `:diagonal`: intersect the product of the two images with the diagonal by a homotopy. The number of paths is the product of the two degrees. This only computes the components of the expected dimension `d₁ + d₂ - m`, where `d₁` and `d₂` are the dimensions of the images. It is the default if this number is nonnegative.
  - `:product_nid`: compute the numerical irreducible decomposition of the fiber product `π₁(x) = π₂(z)`. This also computes components of larger dimension.
* `tol = 1e-7`: the tolerance for comparing points.
* `seed = 0`: the random seed.
* `threading = true`: enable multi-threading.
"""
intersect_pseudo_witness_sets(PW1::PseudoWitnessSet, PW2::PseudoWitnessSet; kwargs...) =
    PseudoWitnessCollection(merge((; operation = :intersection), _intersect_pseudo_witness_sets_impl(PW1, PW2; kwargs...)))
Base.@nospecializeinfer function _intersect_pseudo_witness_sets_impl(
        PW1::PseudoWitnessSet,
        PW2::PseudoWitnessSet; method::Symbol = :auto, seed::Integer = 0,
        threading::Bool = true, workers::Int = default_workers(threading),
        tol::Real = 1.0e-7, do_trace::Bool = true
    )
    _intersect_pseudo_witness_sets_impl(
        PW1, PW2, method, UInt64(seed), workers, Float64(tol),
        do_trace
    )
end

Base.@nospecializeinfer @noinline function _intersect_pseudo_witness_sets_impl(
        PW1::PseudoWitnessSet, PW2::PseudoWitnessSet, method::Symbol, seed::UInt64,
        workers::Int, tol::Float64, do_trace::Bool
    )
    m = target_dim(PW1)
    m == target_dim(PW2) || throw(DimensionMismatch("target dimensions $(m) and $(target_dim(PW2)) do not match"))
    d1, d2 = image_dim(PW1), image_dim(PW2)
    d_exp = d1 + d2 - m
    eff_method = method === :auto ? (d_exp >= 0 ? :diagonal : :product_nid) : method

    rng = Random.Xoshiro(seed)
    v1 = variables(PW1.support)
    v2_orig = variables(PW2.support)
    n1, n2 = length(v1), length(v2_orig)
    v2 = [_aux(Symbol(:_ipw_z_, i), v1) for i in 1:n2]
    all_vars = vcat(v1, v2)
    sub2 = Dict(v2_orig[i] => Expression(v2[i]) for i in 1:n2)

    # Rebind PW2 equations and map into v2 variables
    eq2_all = Expression[ModelKit.subs(e, sub2) for e in expressions(PW2.support)]
    sys2_all = Expression[ModelKit.subs(e, sub2) for e in expressions(PW2.system)]
    S2_v2 = System(eq2_all, v2)
    π2_v2 = if PW2.map isa LinearProjection
        LinearProjection(PW2.map.matrix; variables = v2)
    elseif PW2.map isa PolynomialMap
        PolynomialMap(Expression[ModelKit.subs(e, sub2) for e in expressions(PW2.map.system)], v2)
    else
        RationalMap(
            Expression[ModelKit.subs(e, sub2) for e in expressions(PW2.map.numerators)],
            Expression[ModelKit.subs(e, sub2) for e in expressions(PW2.map.denominators)],
            v2
        )
    end

    # Combined projection map π_prod(x, z) = π1(x)
    π_prod = if PW1.map isa LinearProjection
        M_ext = hcat(PW1.map.matrix, zeros(ComplexF64, m, n2))
        LinearProjection(M_ext; variables = all_vars)
    elseif PW1.map isa PolynomialMap
        PolynomialMap(expressions(PW1.map.system), all_vars)
    else
        RationalMap(expressions(PW1.map.numerators), expressions(PW1.map.denominators), all_vars)
    end

    if eff_method === :diagonal
        d_exp >= 0 || throw(
            ArgumentError(
                "expected intersection dimension d1 + d2 - m = $d_exp < 0; use method = :product_nid"
            )
        )

        # Run the diagonal homotopy in graph coordinates (x, u1, z, u2) so BOTH start slices
        # {L_im1(u1) = 0, L_im2(u2) = 0} and target slices {u1 - u2 = 0, L_common(u1) = 0}
        # are strictly LINEAR (degree 1) with zero degree jumps even for nonlinear/rational maps!
        u1 = [_aux(Symbol(:_ipw_u1_, i), all_vars) for i in 1:m]
        u2 = [_aux(Symbol(:_ipw_u2_, i), all_vars) for i in 1:m]
        graph_vars = vcat(v1, u1, v2, u2)

        # Square up each source factor if overdetermined
        cod1 = n1 - PW1.source_dim
        src1 = cod1 == 0 ? Expression[] :
            length(expressions(PW1.support)) == cod1 ? expressions(PW1.support) :
            _square_rows(PW1.support, cod1, rng)
        cod2 = n2 - PW2.source_dim
        src2 = cod2 == 0 ? Expression[] :
            length(eq2_all) == cod2 ? eq2_all :
            _square_rows(S2_v2, cod2, rng)

        fib1 = codim(PW1.fiber_slice) == 0 ? Expression[] : HCCore.slice_rows(PW1.fiber_slice, v1)
        fib2 = codim(PW2.fiber_slice) == 0 ? Expression[] : HCCore.slice_rows(PW2.fiber_slice, v2)

        # Graph defining equations: q1_i(x) * u1_i - p1_i(x) = 0 (or u1_i - g1_i(x) = 0)
        gr1 = if PW1.map isa RationalMap
            p1 = expressions(PW1.map.numerators)
            q1 = expressions(PW1.map.denominators)
            Expression[q1[i] * u1[i] - p1[i] for i in 1:m]
        else
            g1 = _map_expressions(PW1.map, v1)
            Expression[u1[i] - g1[i] for i in 1:m]
        end
        gr2 = if π2_v2 isa RationalMap
            p2 = expressions(π2_v2.numerators)
            q2 = expressions(π2_v2.denominators)
            Expression[q2[i] * u2[i] - p2[i] for i in 1:m]
        else
            g2 = _map_expressions(π2_v2, v2)
            Expression[u2[i] - g2[i] for i in 1:m]
        end

        # Purely linear start slices in (u1, u2)
        im_start = vcat(
            HCCore.slice_rows(PW1.image_slice, u1),
            HCCore.slice_rows(PW2.image_slice, u2)
        )

        # Purely linear target slices in (u1, u2): diagonal u1 - u2 = 0 + L_common(u1) = 0
        L_common = d_exp == 0 ? LinearSubspace(zeros(ComplexF64, 0, m), ComplexF64[]) :
            rand_subspace(m; codim = d_exp, rng)
        diag_u = Expression[u1[i] - u2[i] for i in 1:m]
        common_u = d_exp == 0 ? Expression[] : HCCore.slice_rows(L_common, u1)
        im_target = vcat(diag_u, common_u)

        # 1-parameter linear slice homotopy (1 - t) * γ * im_start + t * im_target = 0 (t: 0 -> 1)
        t_param = _aux(:_ipw_t, graph_vars)
        γ = cis(2 * Base.pi * rand(rng))
        hom_im = Expression[(1 - t_param) * γ * im_start[i] + t_param * im_target[i] for i in 1:(m + d_exp)]
        S_hom = System([src1; gr1; fib1; src2; gr2; fib2; hom_im], graph_vars, [t_param])
        F_hom = InterpretedSystem(S_hom)

        reps1 = _representative_lifts(PW1)
        reps2 = _representative_lifts(PW2)
        starts = _Point[vcat(x1, PW1.map(x1), x2, π2_v2(x2)) for x1 in reps1 for x2 in reps2]

        H = ParameterHomotopy(F_hom, ComplexF64[0.0], ComplexF64[1.0])
        R = solve(
            H, starts; targets = :all, verify = :all, certify = :none,
            endgame = EndgameOptions(:all, :default), workers, progress = nothing
        )

        # Build diagonal equations in (v1, v2) for the returned PseudoWitnessSet
        diag_eqs = Expression[]
        if PW1.map isa RationalMap || π2_v2 isa RationalMap
            e1 = PW1.map isa RationalMap ?
                Expression[expressions(PW1.map.numerators)[i] / expressions(PW1.map.denominators)[i] for i in 1:m] :
                _map_expressions(PW1.map, v1)
            e2 = π2_v2 isa RationalMap ?
                Expression[expressions(π2_v2.numerators)[i] / expressions(π2_v2.denominators)[i] for i in 1:m] :
                _map_expressions(π2_v2, v2)
            for i in 1:m
                push!(diag_eqs, first(ModelKit.get_num_den(e1[i] - e2[i])))
            end
        else
            g1 = _map_expressions(PW1.map, v1)
            g2 = _map_expressions(π2_v2, v2)
            for i in 1:m
                push!(diag_eqs, g1[i] - g2[i])
            end
        end

        S_prod_supp = System([expressions(PW1.support); eq2_all; diag_eqs], all_vars)
        S_prod_sys = System([expressions(PW1.system); sys2_all; diag_eqs], all_vars)
        A_fib_prod = vcat(
            codim(PW1.fiber_slice) == 0 ? zeros(ComplexF64, 0, n1 + n2) :
                hcat(PW1.fiber_slice.A, zeros(ComplexF64, codim(PW1.fiber_slice), n2)),
            codim(PW2.fiber_slice) == 0 ? zeros(ComplexF64, 0, n1 + n2) :
                hcat(zeros(ComplexF64, codim(PW2.fiber_slice), n1), PW2.fiber_slice.A)
        )
        b_fib_prod = vcat(PW1.fiber_slice.b, PW2.fiber_slice.b)
        L_fib_prod = LinearSubspace(A_fib_prod, b_fib_prod)

        S_target_full = _build_upstairs_sliced_system(S_prod_supp, π_prod, L_common, L_fib_prod)
        full_spec = Certification.row_scale_spec(S_target_full)

        # Extract (x1, x2) coordinates from graph endpoints [x1; u1; x2; u2]
        raw_pts = _Point[]
        n_reg = n_exc = n_inf = n_susp = n_fail = 0
        for r in R.records
            if is_nonsingular(r) && r.reverse ∉ (:mismatch, :failed)
                x1_e = r.x[1:n1]
                x2_e = r.x[(n1 + m + 1):(n1 + m + n2)]
                push!(raw_pts, vcat(x1_e, x2_e))
            elseif r.kind === :at_infinity
                n_inf += 1
            elseif r.status === :singular || r.kind === :singular
                n_susp += 1
            else
                n_fail += 1
            end
        end

        ref = _refine_dd_system(InterpretedSystem(S_target_full), raw_pts; workers)
        kept = _Point[]
        kept_dd = Vector{ComplexDF64}[]
        kept_conv = Bool[]
        for k in eachindex(raw_pts)
            x_dd = ref.points[k]
            r_dd = Certification.dd_scaled_residual(full_spec, x_dd)
            if isfinite(r_dd) && r_dd <= max(1.0e-8, 100.0 * Float64(tol)) &&
                    _off_map_poles(PW1.map, x_dd[1:n1]) && _off_map_poles(π2_v2, x_dd[(n1 + 1):end])
                y1 = PW1.map(x_dd[1:n1])
                y2 = π2_v2(x_dd[(n1 + 1):end])
                if maximum(i -> Float64(abs(y1[i] - y2[i])), 1:m) <=
                        max(1.0e-8, 100.0 * Float64(tol)) * max(1.0, LinearAlgebra.norm(ComplexF64.(y1), Inf))
                    push!(kept, ComplexF64.(x_dd))
                    push!(kept_dd, x_dd)
                    push!(kept_conv, ref.converged[k])
                else
                    n_exc += 1
                end
            else
                n_exc += 1
            end
        end

        S_sq_target, _ = _build_upstairs_square_system(
            S_prod_supp, π_prod, d_exp + PW1.fiber_dim + PW2.fiber_dim,
            L_common, L_fib_prod, rng
        )
        C_up = isempty(kept) ? CertificationResult(SolutionCertificate[], Int[], Tuple{Int, Int}[]) :
            certify(S_sq_target, kept; workers)
        keep_ids, unres_ids, dup_ids = _dedup_certified_indices(C_up)
        n_susp += length(unres_ids) + length(dup_ids)
        final_pts = kept[keep_ids]
        final_dd = kept_dd[keep_ids]
        final_conv = kept_conv[keep_ids]
        final_certs = [reindex_certificate(C_up.certificates[j], k) for (k, j) in enumerate(keep_ids)]
        C_clean = CertificationResult(final_certs, collect(1:length(final_certs)), Tuple{Int, Int}[])
        n_reg = length(final_pts)
        acct = PathAccounting(length(starts), n_reg, n_exc, 0, 0, n_inf, n_susp, n_fail)

        imgs, glifts, _, img_boxes, boxes_ok, ambig, _ =
            _group_projected_points(π_prod, final_pts, final_dd, final_conv, final_certs; tol)
        single_lifts = Vector{_Point}[[first(g)] for g in glifts]
        f_prod = PW1.fiber_dim + PW2.fiber_dim
        src_dim_prod = d_exp + f_prod
        cov = acct.status === :clean && !ambig ? :numerical : :partial

        rep = (;
            stage = :pseudo_diagonal_intersect, image_dim = d_exp, fiber_dim = f_prod,
            accounting = acct, boxes_disjoint = boxes_ok, ambiguous_grouping = ambig,
        )
        pw_int = PseudoWitnessSet(
            S_prod_sys, S_prod_supp, π_prod, src_dim_prod, d_exp, f_prod,
            L_common, L_fib_prod, imgs, single_lifts, :single_per_image, nothing,
            nothing, img_boxes, cov, d_exp == 0 ? :not_applicable : :untested,
            d_exp == 0 ? 0.0 : NaN, (; system = S_sq_target, certification = C_clean),
            NamedTuple[rep]
        )
        if do_trace && d_exp > 0 && !isempty(imgs)
            tr = projected_trace_test(pw_int; seed = rand(rng, UInt64), workers, tol)
            pw_int = PseudoWitnessSet(
                pw_int.system, pw_int.support, pw_int.map, pw_int.source_dim,
                pw_int.image_dim, pw_int.fiber_dim, pw_int.image_slice, pw_int.fiber_slice,
                pw_int.images, pw_int.lifts, pw_int.lift_mode, pw_int.fiber_degree,
                pw_int.certification, pw_int.image_boxes, pw_int.coverage,
                tr.status, tr.error, pw_int.square,
                vcat(pw_int.reports, [(; stage = :projected_trace, tr...)])
            )
        end
        return (;
            components = isempty(imgs) ? PseudoWitnessSet[] : [pw_int],
            accounting = acct, method = :diagonal,
        )
    elseif eff_method === :product_nid
        # Full fiber product NID for excess/mixed-dimension intersections
        diag_eqs = Expression[]
        if PW1.map isa RationalMap || π2_v2 isa RationalMap
            e1 = PW1.map isa RationalMap ?
                Expression[expressions(PW1.map.numerators)[i] / expressions(PW1.map.denominators)[i] for i in 1:m] :
                _map_expressions(PW1.map, v1)
            e2 = π2_v2 isa RationalMap ?
                Expression[expressions(π2_v2.numerators)[i] / expressions(π2_v2.denominators)[i] for i in 1:m] :
                _map_expressions(π2_v2, v2)
            for i in 1:m
                push!(diag_eqs, first(ModelKit.get_num_den(e1[i] - e2[i])))
            end
        else
            g1 = _map_expressions(PW1.map, v1)
            g2 = _map_expressions(π2_v2, v2)
            for i in 1:m
                push!(diag_eqs, g1[i] - g2[i])
            end
        end
        S_prod = System([expressions(PW1.support); eq2_all; diag_eqs], all_vars)
        D_prod = nid(S_prod; projective = false, seed = rand(rng, UInt64), workers)
        accepted = PseudoWitnessSet[]
        for Wc in components(D_prod)
            isempty(Wc.points) && continue
            all(pt -> _off_map_poles(PW1.map, pt[1:n1]) && _off_map_poles(π2_v2, pt[(n1 + 1):end]), Wc.points) || continue
            pw_c = pseudo_witness_set(Wc, π_prod; seed = rand(rng, UInt64), workers, tol)
            isempty(pw_c.images) && continue
            y_test = pw_c.images[1]
            in1 = pseudo_membership(PW1, y_test; mode = :closure, seed = rand(rng, UInt64), workers, tol).in_closure
            in2 = pseudo_membership(PW2, y_test; mode = :closure, seed = rand(rng, UInt64), workers, tol).in_closure
            (in1 === true && in2 === true) && push!(accepted, pw_c)
        end
        if length(accepted) > 1
            accepted, _ = _prune_projected_components(accepted; seed = rand(rng, UInt64), workers, tol)
        end
        return (; components = accepted, decomposition = D_prod, method = :product_nid)
    else
        throw(ArgumentError("unknown intersect_pseudo_witness_sets method :$eff_method"))
    end
end

"""
    PseudoWitnessCollection

The result of [`projection_boundary`](@ref), [`slice_pseudo_witness`](@ref) and
[`intersect_pseudo_witness_sets`](@ref). The field `components` (for `projection_boundary` the field
`boundary_components`) contains the pseudo-witness sets and `operation` is the name of the operation.
Depending on the operation there are also the fields `candidates`, `unresolved`, `decomposition`, `accounting` and `method`.
"""
@named_result PseudoWitnessCollection
export PseudoWitnessCollection

_pw_components(C::PseudoWitnessCollection) =
    haskey(C, :components) ? C.components : C.boundary_components

Base.show(io::IO, C::PseudoWitnessCollection) = print(
    io, "PseudoWitnessCollection(:",
    C.operation, ", ", Printing.count_string(length(_pw_components(C)), "component"), ")"
)

function Base.show(io::IO, ::MIME"text/plain", C::PseudoWitnessCollection)
    return Printing.block(io) do io
        comps = _pw_components(C)
        n = length(comps)
        title = C.operation === :projection_boundary ? "Projection boundary" :
            C.operation === :slice ? "Sliced pseudo-witness set" : "Intersection of images"
        Printing.header(io, "$title with $n $(Printing.plural("component", n))")
        haskey(C, :method) && println(io, "• method: ", C.method)
        if n > 0
            rows = [
                [
                    image_dim(PW), degree(PW), PW.fiber_dim, PW.fiber_degree, PW.coverage,
                    PW.trace_status,
                ] for PW in comps
            ]
            Printing.box_table(io, ["image dim", "degree", "fiber dim", "fiber degree", "coverage", "trace"], rows)
            println(io)
        end
        haskey(C, :candidates) && println(io, "• candidates: ", length(C.candidates))
        haskey(C, :accounting) && println(io, "• path accounting: ", sprint(show, C.accounting))
        if haskey(C, :decomposition) && !isnothing(C.decomposition)
            println(io, "• decomposition: ", sprint(show, C.decomposition))
        end
    end
end
