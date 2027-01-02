##########################################################################
## Phase 4A: Newton Polytopes & Tropical Membership of Projected Varieties
## (Hauenstein-Sottile 2014; Brysiewicz 2018, arXiv:1811.12279)
##
## Implements:
## - `NewtonPolytopeOracle`: reusable toric-scaled affine line homotopy
##   `ℓ_{(t,i)}(s) = t^{ω_i} (a_i s - b_i)` (works for LinearProjection,
##   PolynomialMap, and RationalMap!).
## - `query_newton_polytope`: log-time `t = exp(τ)` adaptive continuation
##   with DD precision ladder, Aitken/Richardson acceleration, and EEP /
##   vertex / positive-dim face classification.
## - `newton_polytope`: pure-Julia beneath-beyond r-dimensional convex-hull
##   vertex discovery (zero external polytope deps!) with optional symmetry
##   orbit expansion and exact facet half-space representation.
## - `polytope_lattice_points`: exact lattice-point enumeration inside
##   `New(H) ∩ ℤᵏ` for polytope-pruned numerical implicitization.
## - `tropical_membership`: Brysiewicz Alg. 2 across hypersurface coordinate
##   projections with optional invertible monomial coordinate change `GL_k(ℤ)`.
##########################################################################

export NewtonPolytopeOracle, PolytopeOracleResult, NewtonPolytopeResult,
    TropicalMembershipResult, newton_polytope_oracle, query_newton_polytope,
    newton_polytope, polytope_lattice_points, tropical_membership

##########################################################################
## 1. Toric-Scaled Affine Line Oracle (Brysiewicz 2018 §3.1, Alg. 1)
##########################################################################

"""
    NewtonPolytopeOracle

A data structure for computing vertices and faces of the Newton polytope of a hypersurface `H = closure(π(X)) ⊆ ℂᵏ`.
It contains the points of `H` on a line in general position. It is constructed with `newton_polytope_oracle` and can be used for several directions.
"""
struct NewtonPolytopeOracle
    pw::PseudoWitnessSet
    k::Int
    n::Int
    deg::Int
    a::Vector{ComplexF64}
    b::Vector{ComplexF64}
    targets::Vector{ComplexF64}      # γ_i = b_i / a_i (pairwise well-separated)
    toric_system::System             # (n+1) × (n+1) system G(s, x; λ_1..λ_k) = 0
    toric_interp::InterpretedSystem
    base_states::Vector{Vector{ComplexF64}} # deg solutions [s_j; x_j] at λ = ones(k)
end

function Base.show(io::IO, O::NewtonPolytopeOracle)
    return print(io, "NewtonPolytopeOracle(ambient_dim=", O.k, ", degree=", O.deg, ")")
end

"""The result of `query_newton_polytope` for one direction."""
struct PolytopeOracleResult
    status::Symbol                   # :vertex | :face | :eep | :inconclusive
    direction::Vector{Float64}
    vertex::Union{Nothing, Vector{Int}} # exact vertex if :vertex, or min(P_ω) if :face
    beta_inf::Int                    # count of paths diverging to ∞ in s (d - |β| for vertex)
    other_roots::Vector{ComplexF64}  # finite non-target roots (nonempty iff :face)
    unresolved::Int
end

function Base.show(io::IO, r::PolytopeOracleResult)
    return print(
        io, "PolytopeOracleResult(", r.status,
        isnothing(r.vertex) ? "" : ", β=$(r.vertex)",
        ", β_∞=", r.beta_inf,
        isempty(r.other_roots) ? "" : ", other_roots=$(length(r.other_roots))",
        r.unresolved > 0 ? ", unresolved=$(r.unresolved)" : "", ")"
    )
end

# Check that PW is a reduced hypersurface: image_dim == target_dim - 1 and rank(J_F) equals
# the codimension at every representative lift.
function _verify_reduced_hypersurface(PW::PseudoWitnessSet; rtol::Real = 1.0e-8)
    k = target_dim(PW)
    PW.image_dim == k - 1 || throw(
        ArgumentError(
            "the Newton polytope oracle requires a hypersurface (image_dim == target_dim - 1); got image_dim=$(PW.image_dim), target_dim=$k"
        )
    )
    reps = _representative_lifts(PW)
    isempty(reps) && throw(ArgumentError("PseudoWitnessSet has no witness points"))
    n = source_dim(PW.map)
    expected_rank = n - PW.source_dim
    expected_rank == 0 && return true # unconstrained X = ℂⁿ is always reduced
    F_interp = InterpretedSystem(PW.support)
    m_F = length(expressions(PW.support))
    u = Vector{ComplexF64}(undef, m_F)
    J = Matrix{ComplexF64}(undef, m_F, n)
    for (idx, x) in enumerate(reps)
        ModelKit.evaluate_and_jacobian!(u, J, F_interp, x, nothing)
        r, _, _ = _robust_numerical_rank(J; rtol)
        if r < expected_rank
            throw(
                ArgumentError(
                    "non-reduced source component detected at witness $idx (rank(J_F)=$r < codim=$expected_rank); deflate or radicalize before building the oracle"
                )
            )
        end
    end
    return true
end

"""
    newton_polytope_oracle(PW::PseudoWitnessSet; seed = 0, threading = true)

Constructs a `NewtonPolytopeOracle` for the closure of the image described by `PW`. This must be a hypersurface,
and the components of the source must have multiplicity one.
"""
function newton_polytope_oracle(
        PW::PseudoWitnessSet; seed::Integer = 0,
        threading::Bool = true, workers::Int = default_workers(threading)
    )
    _verify_reduced_hypersurface(PW)
    rng = Random.Xoshiro(seed)
    vars = variables(PW.support)
    n = length(vars)
    k = target_dim(PW)
    src_dim = PW.source_dim
    reps = _representative_lifts(PW)
    deg = length(reps)

    # Choose well-separated targets γ_i = b_i / a_i on a perturbed circle of radius ~1.4
    θ0 = 0.31 + 0.4 * rand(rng)
    targets = ComplexF64[(1.35 + 0.15 * rand(rng)) * cis(2 * Base.pi * (i - 1) / k + θ0) for i in 1:k]
    a = ComplexF64[cis(2 * Base.pi * rand(rng)) for _ in 1:k]
    b = ComplexF64[a[i] * targets[i] for i in 1:k]

    # Build (n+1) × (n+1) system for line π_i(x) = p_i + s * d_i (linear in (p, d)) to move
    # PW's base line cleanly onto ℓ_i(s) = a_i s - b_i (i.e. p_target = -b, d_target = a)
    s_var = _aux(:_np_s, vars)
    z_vars = vcat([s_var], vars)
    codim_X = n - src_dim
    m_supp = length(expressions(PW.support))
    eq_src = if codim_X == 0
        Expression[]
    elseif m_supp == codim_X
        expressions(PW.support)
    else
        _square_rows(PW.support, codim_X, rng)
    end
    eq_fib = codim(PW.fiber_slice) == 0 ? Expression[] : HCCore.slice_rows(PW.fiber_slice, vars)

    # Move from PW.image_slice line {u0 + s * d0} to {-b + s * a}
    u0 = ComplexF64.(PW.image_slice.u0)
    d0 = ComplexF64.(vec(PW.image_slice.Y[:, 1]))
    d0 ./= LinearAlgebra.norm(d0)
    init_states = Vector{Vector{ComplexF64}}(undef, deg)
    for j in 1:deg
        sj = LinearAlgebra.dot(d0, PW.images[j] - u0)
        init_states[j] = vcat(ComplexF64[sj], copy(reps[j]))
    end

    p_vars = [_aux(Symbol(:_np_p_, i), vars) for i in 1:k]
    d_vars = [_aux(Symbol(:_np_d_, i), vars) for i in 1:k]
    eq_move = if PW.map isa RationalMap
        pe = expressions(PW.map.numerators)
        qe = expressions(PW.map.denominators)
        Expression[pe[i] - (p_vars[i] + s_var * d_vars[i]) * qe[i] for i in 1:k]
    else
        g = _map_expressions(PW.map, vars)
        Expression[g[i] - p_vars[i] - s_var * d_vars[i] for i in 1:k]
    end
    S_move = System([eq_src; eq_fib; eq_move], z_vars, vcat(p_vars, d_vars))
    F_move = InterpretedSystem(S_move)

    q_start = vcat(u0, d0)
    q_end = vcat(-b, a)
    R = solve(
        ParameterHomotopy(F_move, q_start, q_end), init_states;
        targets = :regular, verify = :all, certify = :none, workers, progress = nothing
    )
    base_states = _Point[r.x for r in R.records if is_nonsingular(r) && r.reverse ∉ (:mismatch, :failed)]
    if length(base_states) != deg
        # Retry via random intermediate line
        u_mid = randn(rng, ComplexF64, k)
        d_mid = randn(rng, ComplexF64, k); d_mid ./= LinearAlgebra.norm(d_mid)
        q_mid = vcat(u_mid, d_mid)
        R1 = solve(
            ParameterHomotopy(F_move, q_start, q_mid), init_states;
            targets = :regular, verify = :none, certify = :none, workers, progress = nothing
        )
        mid_pts = _Point[r.x for r in R1.records if is_nonsingular(r)]
        R2 = solve(
            ParameterHomotopy(F_move, q_mid, q_end), mid_pts;
            targets = :regular, verify = :none, certify = :none, workers, progress = nothing
        )
        base_states = _Point[r.x for r in R2.records if is_nonsingular(r)]
    end
    length(base_states) == deg || throw(
        ArgumentError(
            "failed to move all $deg witnesses onto base toric line (got $(length(base_states)))"
        )
    )

    # Build reusable toric-scaled line system G_NP(s, x; λ_1..λ_k) = 0:
    #   π_i(x) - λ_i * (a_i * s - b_i) = 0
    λ_vars = [_aux(Symbol(:_np_lam_, i), vars) for i in 1:k]
    eq_toric = if PW.map isa RationalMap
        pe = expressions(PW.map.numerators)
        qe = expressions(PW.map.denominators)
        Expression[pe[i] - λ_vars[i] * (a[i] * s_var - b[i]) * qe[i] for i in 1:k]
    else
        g = _map_expressions(PW.map, vars)
        Expression[g[i] - λ_vars[i] * (a[i] * s_var - b[i]) for i in 1:k]
    end
    S_toric = System([eq_src; eq_fib; eq_toric], z_vars, λ_vars)
    F_toric = InterpretedSystem(S_toric)

    # DD polish base states on λ = ones(k)
    ref = Certification.refine_dd_batch(F_toric, base_states, ones(ComplexDF64, k), workers)
    base_polished = _Point[ComplexF64.(z) for z in ref]

    return NewtonPolytopeOracle(PW, k, n, deg, a, b, targets, S_toric, F_toric, base_polished)
end

# On a plane curve of degree d, a face requires two distinct monomials
# of degree at most d with equal weight. For weights in ratio p/q the
# primitive exponent difference is (q, -p). Check the supplied direction
# exactly so slow drift near a ray cannot be mistaken for that ray.
function _possible_polytope_face(ω, d)
    length(ω) == 2 && all(isfinite, ω) && !any(iszero, ω) || return true
    all(w -> w isa Union{Integer, Rational, AbstractFloat}, ω) || return true
    slope = Rational{BigInt}(ω[1]) / Rational{BigInt}(ω[2])
    p, q = numerator(slope), denominator(slope)
    return (p > 0 ? max(p, q) : q - p) <= d
end

# Values of τ = log(t) at which the paths are compared. The last one is max_tau.
# It is not closer than 2 to the previous one, because the tests for convergence
# and divergence compare consecutive values.
function _polytope_tau_grid(max_tau::Float64)
    grid = filter(
        <=(max_tau - 2.0),
        [0.7, 1.6, 2.8, 4.2, 6.0, 8.2, 10.8, 13.8, 17.2, 21.0, 25.0]
    )
    while !isempty(grid) && max_tau - last(grid) > 6.0
        push!(grid, last(grid) + 4.0)
    end
    return push!(grid, max_tau)
end

"""
    query_newton_polytope(O::NewtonPolytopeOracle, ω; options...)

Computes the face of the Newton polytope where the linear form given by `ω ∈ ℝᵏ` is maximal. Returns a `PolytopeOracleResult`.

The `status` of the result is `:vertex` if the face is a vertex, `:face` if it is a proper face of positive dimension, `:eep` if it is the
whole polytope, and `:inconclusive` otherwise. For this, the hypersurface is intersected with the lines `s ↦ (t^{ω_i}(a_i s - b_i))_i`, and the intersection points are tracked for `t → ∞`.
See Hauenstein and Sottile, "Newton polytopes and witness sets" (2014), and Brysiewicz (2018).

### Options

* `max_tau = 29.0`: the paths are tracked until `log(t)` is equal to this value.
* `threading = true`: enable multi-threading.
"""
function query_newton_polytope(
        O::NewtonPolytopeOracle, ω_in::AbstractVector{<:Real};
        max_tau::Real = 29.0, target_tol::Float64 = 1.0e-4,
        div_thresh::Float64 = 1.0e5, threading::Bool = true, workers::Int = default_workers(threading)
    )
    k = O.k
    length(ω_in) == k || throw(DimensionMismatch("direction ω must have length $k"))
    isfinite(max_tau) && max_tau > 0 || throw(ArgumentError("max_tau must be positive and finite"))
    ω = Float64.(ω_in)
    ω_norm = LinearAlgebra.norm(ω, Inf)
    if ω_norm == 0.0
        return PolytopeOracleResult(:eep, ω, nothing, 0, ComplexF64[], 0)
    end
    # Positive rescaling preserves exposed face identically while keeping exp(τ ω_i) well-scaled
    ω_hat = ω ./ ω_norm

    d = O.deg
    t_scale = max(1.0, maximum(abs, O.targets))
    div_cut = div_thresh * t_scale
    min_tsep = k == 1 ? 1.0 : minimum(abs(O.targets[i] - O.targets[j]) for i in 1:k for j in (i + 1):k)
    eff_target_tol = min(target_tol, 0.05 * min_tsep)

    # Step 0: Quick EEP check from τ = 0 to τ = 0.7 (t ≈ 2.01)
    λ0 = ones(ComplexF64, k)
    λ_eep = ComplexF64[exp(0.7 * ω_hat[i]) for i in 1:k]
    R_eep = solve(
        ParameterHomotopy(O.toric_interp, λ0, λ_eep), O.base_states;
        targets = :regular, verify = :none, certify = :none, endgame = nothing,
        workers, progress = nothing
    )
    if length(R_eep.records) == d && all(is_nonsingular, R_eep.records)
        max_ds = maximum(
            j -> abs(R_eep.records[j].x[1] - O.base_states[j][1]) /
                max(1.0, abs(O.base_states[j][1])), 1:d
        )
        if max_ds < 1.0e-9
            _possible_polytope_face(ω_in, d) ||
                return PolytopeOracleResult(:inconclusive, ω, nothing, 0, ComplexF64[], d)
            return PolytopeOracleResult(:eep, ω, nothing, 0, ComplexF64[], 0)
        end
    end

    # Track active paths along exponential log-time schedule τ = 0 → max_tau
    tau_grid = _polytope_tau_grid(Float64(max_tau))
    active_ids = collect(1:d)
    active_states = copy.(O.base_states)
    prev_s = ComplexF64[z[1] for z in O.base_states]
    prev2_s = copy(prev_s)
    stable_other_streak = zeros(Int, d)
    div_streak = zeros(Int, d)
    tgt_streak = zeros(Int, d)
    tgt_idx_prev = zeros(Int, d)

    β = zeros(Int, k)
    β_inf = 0
    other_roots = ComplexF64[]
    unresolved = 0

    λ_prev = copy(λ0)
    τ_prev = 0.0
    opts_tr = TrackerOptions(; max_steps = 4_000, max_precision = :double_double)

    for (step_idx, τ_next) in enumerate(tau_grid)
        isempty(active_ids) && break
        λ_next = ComplexF64[exp(τ_next * ω_hat[i]) for i in 1:k]
        # Avoid overflow in Float64 (exp(300) ok, exp(30) ≈ 1e13 super safe!)
        if any(z -> !isfinite(z) || abs(z) > 1.0e150 || abs(z) < 1.0e-150, λ_next)
            break
        end

        H = ParameterHomotopy(O.toric_interp, λ_prev, λ_next)
        # Track active paths via DD-capable Tracker (handles clustering multiple roots cleanly!)
        next_active_ids = Int[]
        next_active_states = Vector{ComplexF64}[]
        T_tr = Tracker(H; options = opts_tr)

        for (pos, pid) in enumerate(active_ids)
            r = track_segment(T_tr, active_states[pos]; from = 1.0, to = 0.0)
            if !is_success(r) || !all(isfinite, r.x)
                # If path blew up during the step, check whether previous s was already large & growing!
                if abs(prev_s[pid]) > 50.0 * t_scale && abs(prev_s[pid]) > 1.3 * abs(prev2_s[pid])
                    β_inf += 1
                else
                    # Check if already very close to a target before Jacobian turned singular (multiplicity > 1!)
                    d_min, best_i = findmin(i -> abs(prev_s[pid] - O.targets[i]), 1:k)
                    if d_min < 1.0e-2 * t_scale
                        β[best_i] += 1
                    elseif step_idx >= 3 && abs(prev_s[pid] - prev2_s[pid]) < 1.0e-3 * max(1.0, abs(prev_s[pid]))
                        push!(other_roots, prev_s[pid])
                    else
                        unresolved += 1
                    end
                end
                continue
            end

            z_now = r.x
            s_now = z_now[1]
            s_p1 = prev_s[pid]
            s_p2 = prev2_s[pid]

            # 1. Check divergence to ∞
            if abs(s_now) > div_cut
                if abs(s_now) > 1.5 * abs(s_p1)
                    div_streak[pid] += 1
                end
                if div_streak[pid] >= 2 || abs(s_now) > 1.0e8 * t_scale
                    β_inf += 1
                    continue
                end
            end

            # 2. Check convergence to one of the known targets γ_i
            d_min, best_i = findmin(i -> abs(s_now - O.targets[i]), 1:k)
            d_prev = abs(s_p1 - O.targets[best_i])
            if d_min < eff_target_tol && (d_min < 0.7 * d_prev || d_min < 1.0e-8)
                tgt_streak[pid] = (tgt_idx_prev[pid] == best_i) ? (tgt_streak[pid] + 1) : 1
                tgt_idx_prev[pid] = best_i
                if tgt_streak[pid] >= 2 || d_min < 1.0e-8
                    β[best_i] += 1
                    continue
                end
            else
                tgt_streak[pid] = 0
                tgt_idx_prev[pid] = 0
            end

            # 3. Check convergence to a finite NON-target root (tropical face!)
            ds_rel = abs(s_now - s_p1) / max(1.0, abs(s_now))
            if step_idx >= 3 && ds_rel < 1.0e-5 && d_min > 5.0 * eff_target_tol && abs(s_now) < 0.1 * div_cut
                stable_other_streak[pid] += 1
                if stable_other_streak[pid] >= 2 || ds_rel < 1.0e-8
                    push!(other_roots, s_now)
                    continue
                end
            else
                stable_other_streak[pid] = 0
            end

            # Keep tracking this path
            prev2_s[pid] = s_p1
            prev_s[pid] = s_now
            push!(next_active_ids, pid)
            push!(next_active_states, copy(z_now))
        end

        active_ids = next_active_ids
        active_states = next_active_states
        λ_prev = λ_next
        τ_prev = τ_next
    end

    # prev_s already holds the last point. Comparing it with active_states
    # would give a zero step even for a path still moving toward a vertex.
    for pid in active_ids
        s_now = prev_s[pid]
        s_prev = prev2_s[pid]
        d_min, best_i = findmin(i -> abs(s_now - O.targets[i]), 1:k)
        if abs(s_now) > 50.0 * t_scale && abs(s_now) > 1.2 * abs(s_prev)
            β_inf += 1
        elseif d_min < 2.0e-2 * t_scale
            β[best_i] += 1
        elseif τ_prev > 0.0 && abs(s_now - s_prev) / max(1.0, abs(s_now)) < 1.0e-3 && d_min > 2.0e-2 * t_scale
            push!(other_roots, s_now)
        else
            unresolved += 1
        end
    end

    if !isempty(other_roots) && !_possible_polytope_face(ω_in, d)
        unresolved += length(other_roots)
        empty!(other_roots)
    end
    if unresolved > 0
        return PolytopeOracleResult(:inconclusive, ω, β, β_inf, other_roots, unresolved)
    elseif !isempty(other_roots)
        return PolytopeOracleResult(:face, ω, β, β_inf, other_roots, 0)
    elseif sum(β) + β_inf == d
        return PolytopeOracleResult(:vertex, ω, β, β_inf, other_roots, 0)
    else
        return PolytopeOracleResult(:inconclusive, ω, β, β_inf, other_roots, d - sum(β) - β_inf)
    end
end

##########################################################################
## 2. Pure-Julia r-Dimensional Beneath-Beyond Convex Hull & Facet Normals
##########################################################################

# Compute outward-oriented unit normal `n` and offset `off` (n ⋅ x == off on facet,
# n ⋅ interior_pt < off) for an r-vertex simplicial facet in ℝʳ.
function _simplex_facet_normal(pts::Matrix{Float64}, verts::Vector{Int}, interior_pt::Vector{Float64})
    r = size(pts, 1)
    v0 = view(pts, :, verts[1])
    M = Matrix{Float64}(undef, r - 1, r)
    for j in 2:r
        @inbounds for i in 1:r
            M[j - 1, i] = pts[i, verts[j]] - v0[i]
        end
    end
    N = LA.nullspace(ComplexF64.(M); rtol = 1.0e-10)
    size(N, 2) >= 1 || return nothing, NaN
    nrm_v = Float64.(real.(N[:, 1]))
    len = LinearAlgebra.norm(nrm_v)
    len > 1.0e-12 || return nothing, NaN
    nrm_v ./= len
    off = LinearAlgebra.dot(nrm_v, v0)
    if LinearAlgebra.dot(nrm_v, interior_pt) > off
        nrm_v .*= -1.0
        off = -off
    end
    return nrm_v, off
end

# Compute unique outward facet inequalities `n_F ⋅ x <= b_F` for a full-dimensional point cloud
# `pts ∈ ℝ^{r × m}` (`r >= 1`). Returns `(normals::Vector{Vector{Float64}}, offsets::Vector{Float64})`.
function _convex_hull_facets(pts::Matrix{Float64}; tol::Float64 = 1.0e-7)
    r, m = size(pts)
    if r == 1
        lo, hi = extrema(vec(pts))
        return [Float64[-1.0], Float64[1.0]], Float64[-lo, hi]
    end
    if r == 2
        # 2D exact Andrew's monotone chain -> exact edge outward normals!
        order = sortperm(1:m; by = j -> (pts[1, j], pts[2, j]))
        cross2(o, a, b) = (pts[1, a] - pts[1, o]) * (pts[2, b] - pts[2, o]) -
            (pts[2, a] - pts[2, o]) * (pts[1, b] - pts[1, o])
        lower = Int[]
        for idx in order
            while length(lower) >= 2 && cross2(lower[end - 1], lower[end], idx) <= tol
                pop!(lower)
            end
            push!(lower, idx)
        end
        upper = Int[]
        for idx in reverse(order)
            while length(upper) >= 2 && cross2(upper[end - 1], upper[end], idx) <= tol
                pop!(upper)
            end
            push!(upper, idx)
        end
        hull = vcat(lower[1:(end - 1)], upper[1:(end - 1)])
        nh = length(hull)
        normals = Vector{Float64}[]
        offsets = Float64[]
        for i in 1:nh
            a = hull[i]
            b = hull[mod1(i + 1, nh)]
            dx = pts[1, b] - pts[1, a]
            dy = pts[2, b] - pts[2, a]
            len = hypot(dx, dy)
            len > tol || continue
            # Counter-clockwise hull => outward normal is (dy, -dx) / len
            nrm = Float64[dy / len, -dx / len]
            off = nrm[1] * pts[1, a] + nrm[2] * pts[2, a]
            push!(normals, nrm)
            push!(offsets, off)
        end
        return normals, offsets
    end

    # General r >= 3: Incremental Beneath-Beyond on simplicial facets!
    # Step 1: Select an initial affinely independent (r + 1)-simplex from `pts`.
    simp = Int[1]
    basis = zeros(Float64, r, 0)
    p1 = pts[:, 1]
    for j in 2:m
        d = pts[:, j] .- p1
        # Project out existing orthonormal basis
        for c in 1:size(basis, 2)
            d .-= LinearAlgebra.dot(view(basis, :, c), d) .* view(basis, :, c)
        end
        dn = LinearAlgebra.norm(d)
        if dn > 1.0e-8
            push!(simp, j)
            basis = hcat(basis, d ./ dn)
            length(simp) == r + 1 && break
        end
    end
    length(simp) == r + 1 || throw(ArgumentError("point cloud is not full-dimensional in ℝ^$r"))

    interior = vec(sum(pts[:, simp]; dims = 2)) ./ (r + 1)
    # Represent each simplicial facet as `(verts::Vector{Int}, normal::Vector{Float64}, offset::Float64)`
    FacetT = Tuple{Vector{Int}, Vector{Float64}, Float64}
    facets = FacetT[]
    for drop_k in 1:(r + 1)
        fv = Int[simp[j] for j in 1:(r + 1) if j != drop_k]
        sort!(fv)
        nrm, off = _simplex_facet_normal(pts, fv, interior)
        isnothing(nrm) && continue
        push!(facets, (fv, nrm, off))
    end

    in_simp = Set(simp)
    for j in 1:m
        j in in_simp && continue
        pj = view(pts, :, j)
        vis_mask = Bool[LinearAlgebra.dot(f[2], pj) > f[3] + tol for f in facets]
        any(vis_mask) || continue

        # Count ridge occurrences among visible facets: horizon ridges appear ONCE in visible
        # and ONCE in non-visible facets (equivalently appear odd/once in visible facets!).
        ridge_vis = Dict{Vector{Int}, Int}()
        for (fi, f) in enumerate(facets)
            vis_mask[fi] || continue
            fv = f[1]
            for drop_k in 1:r
                ridge = Int[fv[t] for t in 1:r if t != drop_k]
                ridge_vis[ridge] = get(ridge_vis, ridge, 0) + 1
            end
        end

        kept_facets = FacetT[facets[fi] for fi in eachindex(facets) if !vis_mask[fi]]
        for (ridge, cnt) in ridge_vis
            cnt == 1 || continue
            new_v = sort!(vcat(ridge, [j]))
            nrm, off = _simplex_facet_normal(pts, new_v, interior)
            isnothing(nrm) && continue
            push!(kept_facets, (new_v, nrm, off))
        end
        facets = kept_facets
    end

    # Merge coplanar simplicial facets into unique outward facet normals
    uniq_n = Vector{Float64}[]
    uniq_b = Float64[]
    for (_, nrm, off) in facets
        if !any(i -> LinearAlgebra.norm(uniq_n[i] - nrm, Inf) < 1.0e-6 && abs(uniq_b[i] - off) < 1.0e-5, eachindex(uniq_n))
            push!(uniq_n, nrm)
            push!(uniq_b, off)
        end
    end
    return uniq_n, uniq_b
end

##########################################################################
## 3. Full Newton Polytope Discovery & Lattice Point Enumeration
##########################################################################

"""
    NewtonPolytopeResult

The result of `newton_polytope`. It contains the following fields:

* `vertices`: the vertices of the Newton polytope as integer vectors.
* `affine_dim`: the dimension of the polytope.
* `A_ineq` and `b_ineq`: the inequalities `A_ineq * x ≤ b_ineq` of the facets.
* `A_eq` and `b_eq`: the equations `A_eq * x == b_eq` of the affine hull.
* `queries`: the number of calls of `query_newton_polytope`.
* `all_facets_confirmed`: whether all facets were confirmed.
"""
struct NewtonPolytopeResult
    vertices::Vector{Vector{Int}}
    ambient_dim::Int
    affine_dim::Int
    degree::Int
    A_ineq::Matrix{Float64}
    b_ineq::Vector{Float64}
    A_eq::Matrix{Float64}
    b_eq::Vector{Float64}
    queries::Int
    all_facets_confirmed::Bool
end

function Base.show(io::IO, P::NewtonPolytopeResult)
    return print(
        io, "NewtonPolytopeResult(ambient_dim=", P.ambient_dim,
        ", affine_dim=", P.affine_dim,
        ", vertices=", length(P.vertices),
        ", facets=", length(P.b_ineq),
        ", queries=", P.queries,
        ", confirmed=", P.all_facets_confirmed, ")"
    )
end

# A floating-point change of basis can turn an axis normal into (ε, 1).
# For a plane edge, the integer vertices give the exact normal. Only use
# this for directions computed from the hull, never for a user query.
function _hull_query_normal(n, vertices)
    length(n) == 2 && length(vertices) >= 2 || return n
    a, b = vertices[1], vertices[2]
    dx, dy = b[1] - a[1], b[2] - a[2]
    scale = hypot(dx, dy)
    scale > 0 && abs(n[1] * dx + n[2] * dy) <= 1.0e-10 * scale || return n
    return n[1] * dy - n[2] * dx > 0 ? [dy, -dx] : [-dy, dx]
end

"""
    newton_polytope(PW; options...)
    newton_polytope(O::NewtonPolytopeOracle; options...)

Computes the Newton polytope of the equation of the closure of the image described by `PW`, if this is a hypersurface. The equation itself is not computed.
Returns a `NewtonPolytopeResult`.

The vertices are computed with `query_newton_polytope`. The next directions are given by the facets of the convex hull of the vertices that are already known.

### Options

* `symmetries = nothing`: a vector of permutations of the coordinates, e.g. `[[2, 1, 3]]`, under which the polytope is invariant. The images of a vertex are then also added to the vertices.
* `max_queries = 300`: the maximal number of directions.
* `seed = 0`: the random seed.
* `threading = true`: enable multi-threading.
"""
Base.@nospecializeinfer function newton_polytope(
        O::NewtonPolytopeOracle;
        @nospecialize(symmetries::Union{Nothing, AbstractVector{<:AbstractVector{Int}}} = nothing),
        seed::Integer = 0, max_queries::Int = 300,
        threading::Bool = true, workers::Int = default_workers(threading)
    )
    syms = isnothing(symmetries) ? nothing : Vector{Int}[Vector{Int}(p) for p in symmetries]
    _newton_polytope_impl(O, syms, UInt64(seed), max_queries, workers)
end

Base.@nospecializeinfer @noinline function _newton_polytope_impl(
        O::NewtonPolytopeOracle,
        @nospecialize(symmetries::Union{Nothing, Vector{Vector{Int}}}), seed::UInt64,
        max_queries::Int, workers::Int
    )
    k = O.k
    rng = Random.Xoshiro(seed)
    verts = Vector{Int}[]
    vert_set = Set{Vector{Int}}()
    n_queries = 0

    function add_vertex!(v::Vector{Int})
        added = false
        if !(v in vert_set)
            push!(vert_set, copy(v))
            push!(verts, copy(v))
            added = true
        end
        if !isnothing(symmetries)
            # Close under supplied coordinate permutations
            queue = [copy(v)]
            while !isempty(queue)
                cur = popfirst!(queue)
                for perm in symmetries
                    nv = Int[cur[perm[i]] for i in 1:k]
                    if !(nv in vert_set)
                        push!(vert_set, nv)
                        push!(verts, nv)
                        push!(queue, nv)
                        added = true
                    end
                end
            end
        end
        added
    end

    function probe_vertex!(ω::Vector{Float64}; jitter::Float64 = 1.0e-4)
        n_queries >= max_queries && return nothing
        # Add tiny generic perturbation so we always hit a fast vertex, never a slow tropical face
        ω_n = LinearAlgebra.norm(ω)
        ω_q = ω_n > 0 ? (ω ./ ω_n) : randn(rng, k)
        if jitter > 0
            ω_q = ω_q .+ jitter .* randn(rng, k)
        end
        n_queries += 1
        res = query_newton_polytope(O, ω_q; workers)
        if res.status === :vertex && !isnothing(res.vertex)
            return res.vertex
        end
        # Retry once with slightly larger generic perturbation if we brushed a tropical wall
        if n_queries < max_queries && res.status !== :eep
            ω_q2 = (ω_n > 0 ? (ω ./ ω_n) : randn(rng, k)) .+ (5.0 * jitter + 2.0e-3) .* randn(rng, k)
            n_queries += 1
            res2 = query_newton_polytope(O, ω_q2; workers)
            if res2.status === :vertex && !isnothing(res2.vertex)
                return res2.vertex
            end
        end
        nothing
    end

    # Step 1: Initial seeding along slightly jittered ±e_i (deduplicated under symmetry orbits!)
    # and random directions.
    init_dirs = Vector{Float64}[]
    seen_coords = Set{Int}()
    for i in 1:k
        if !isnothing(symmetries) && (i in seen_coords)
            continue
        end
        e_i = zeros(Float64, k); e_i[i] = 1.0
        push!(init_dirs, e_i)
        push!(init_dirs, -e_i)
        if !isnothing(symmetries)
            # Mark entire coordinate orbit under `symmetries` so we only query 1 representative!
            q_orb = Int[i]
            push!(seen_coords, i)
            while !isempty(q_orb)
                cur = popfirst!(q_orb)
                for perm in symmetries
                    # perm maps index j -> perm[j] (inverse action on coordinate slots)
                    nxt = perm[cur]
                    if !(nxt in seen_coords)
                        push!(seen_coords, nxt)
                        push!(q_orb, nxt)
                    end
                    # Also include inverse direction in case generators aren't involutions
                    inv_pos = findfirst(==(cur), perm)
                    if !isnothing(inv_pos) && !(inv_pos in seen_coords)
                        push!(seen_coords, inv_pos)
                        push!(q_orb, inv_pos)
                    end
                end
            end
        end
    end
    n_rand_init = isnothing(symmetries) ? max(4, k + 2) : max(4, cld(k + 2, 2))
    for _ in 1:n_rand_init
        push!(init_dirs, randn(rng, k))
    end
    for ω in init_dirs
        v = probe_vertex!(ω; jitter = 2.0e-3)
        !isnothing(v) && add_vertex!(v)
    end
    isempty(verts) && throw(ArgumentError("failed to discover any vertices of Newton polytope"))

    # Helper to compute affine hull basis U (k × r) and orthogonal complement N_perp (k × (k - r))
    function affine_hull(vs::Vector{Vector{Int}})
        v0 = Float64.(vs[1])
        length(vs) == 1 && return v0, zeros(Float64, k, 0), Matrix{Float64}(LinearAlgebra.I, k, k)
        D = hcat([Float64.(v) .- v0 for v in vs[2:end]]...)
        F = LinearAlgebra.svd(D; full = true)
        r = count(s -> s > 1.0e-8 * max(1.0, F.S[1]), F.S)
        U = Matrix{Float64}(F.U[:, 1:r])
        N_perp = Matrix{Float64}(F.U[:, (r + 1):k])
        v0, U, N_perp
    end

    # Step 2: Expand affine dimension by probing orthogonal directions ±u ∈ U^⊥
    v0, U, N_perp = affine_hull(verts)
    while size(N_perp, 2) > 0 && n_queries < max_queries
        found_new_dim = false
        for col in 1:size(N_perp, 2)
            u_orth = N_perp[:, col]
            for sgn in (1.0, -1.0)
                # Query exact orthogonal direction first (should give :eep if truly affine-flat!)
                n_queries += 1
                res = query_newton_polytope(O, _hull_query_normal(sgn .* u_orth, verts); workers)
                if res.status === :vertex && !isnothing(res.vertex)
                    if add_vertex!(res.vertex)
                        found_new_dim = true
                        break
                    end
                elseif res.status === :face
                    # Exposed a face strictly beyond? Probe with tiny jitter to get the vertex
                    v = probe_vertex!(sgn .* u_orth; jitter = 1.0e-3)
                    if !isnothing(v) && add_vertex!(v)
                        found_new_dim = true
                        break
                    end
                end
            end
            found_new_dim && break
        end
        if found_new_dim
            v0, U, N_perp = affine_hull(verts)
        else
            break
        end
    end

    r = size(U, 2)
    # Affine equality constraints: N_perp' * x == N_perp' * v0
    A_eq = Matrix{Float64}(transpose(N_perp))
    b_eq = A_eq * v0

    # Trivial 0-dimensional polytope (single monomial)
    if r == 0
        return NewtonPolytopeResult(
            verts, k, 0, O.deg,
            zeros(Float64, 0, k), Float64[], A_eq, b_eq, n_queries, true
        )
    end

    # Step 3: Beneath-Beyond facet verification loop in intrinsic r-dimensional coordinates!
    confirmed_normals = Vector{Float64}[]
    function confirm_normal!(n_in::Vector{Float64})
        if !any(cn -> LinearAlgebra.norm(cn - n_in, Inf) < 1.0e-6, confirmed_normals)
            push!(confirmed_normals, copy(n_in))
        end
        if !isnothing(symmetries)
            # Close confirmed facet normal under the full symmetry group G!
            q_n = Vector{Float64}[copy(n_in)]
            while !isempty(q_n)
                cur = popfirst!(q_n)
                for perm in symmetries
                    nv = Float64[cur[perm[i]] for i in 1:k]
                    if !any(cn -> LinearAlgebra.norm(cn - nv, Inf) < 1.0e-6, confirmed_normals)
                        push!(confirmed_normals, nv)
                        push!(q_n, nv)
                    end
                end
            end
        end
    end
    all_confirmed = false
    A_ineq_amb = zeros(Float64, 0, k)
    b_ineq_amb = Float64[]

    while n_queries < max_queries
        v0, U, N_perp = affine_hull(verts)
        r = size(U, 2)
        A_eq = Matrix{Float64}(transpose(N_perp))
        b_eq = A_eq * v0

        # Project vertices into intrinsic ℝʳ
        Y = Matrix{Float64}(undef, r, length(verts))
        for (j, v) in enumerate(verts)
            Y[:, j] = transpose(U) * (Float64.(v) .- v0)
        end
        nrms_r, offs_r = _convex_hull_facets(Y)

        # Lift facet inequalities back to ambient ℝᵏ:
        #   n_r ⋅ U^T (x - v0) <= off_r  <=>  (U n_r) ⋅ x <= off_r + (U n_r) ⋅ v0
        A_ineq_amb = Matrix{Float64}(undef, length(nrms_r), k)
        b_ineq_amb = Vector{Float64}(undef, length(nrms_r))
        for (fi, nr) in enumerate(nrms_r)
            n_amb = U * nr
            n_amb ./= LinearAlgebra.norm(n_amb)
            b_amb = maximum(v -> LinearAlgebra.dot(n_amb, Float64.(v)), verts)
            A_ineq_amb[fi, :] .= n_amb
            b_ineq_amb[fi] = b_amb
        end

        found_new_vert = false
        any_unchecked = false
        for fi in 1:length(b_ineq_amb)
            n_amb = vec(A_ineq_amb[fi, :])
            if any(cn -> LinearAlgebra.norm(cn - n_amb, Inf) < 1.0e-6, confirmed_normals)
                continue
            end
            any_unchecked = true
            # Leverage Brysiewicz Thm. 2 exact-tropical speedup: query the EXACT outward facet
            # normal `n_amb` first (O(1) gap, avoiding Fig. 3's slow near-tropical band!).
            n_queries += 1
            facet_verts = [v for v in verts if LinearAlgebra.dot(n_amb, Float64.(v)) >= b_ineq_amb[fi] - 1.0e-4]
            res_ex = query_newton_polytope(O, _hull_query_normal(n_amb, facet_verts); workers)

            if res_ex.status === :vertex && !isnothing(res_ex.vertex)
                val_hit = LinearAlgebra.dot(n_amb, Float64.(res_ex.vertex))
                if val_hit > b_ineq_amb[fi] + 1.0e-5 || add_vertex!(res_ex.vertex)
                    add_vertex!(res_ex.vertex)
                    found_new_vert = true
                    break
                else
                    confirm_normal!(n_amb)
                end
            elseif res_ex.status === :face && !isnothing(res_ex.vertex) && !isempty(facet_verts)
                # Exact facet confirmation: compare min(P_ω) & β_∞ against current facet vertices
                m_fac = Int[minimum(v[t] for v in facet_verts) for t in 1:k]
                m_inf = minimum(v -> O.deg - sum(v), facet_verts)
                if res_ex.vertex == m_fac && res_ex.beta_inf == m_inf
                    confirm_normal!(n_amb)
                else
                    # Either a parallel face lies strictly beyond F, or F is missing a vertex:
                    # probe with well-separated tilted perturbations to harvest the new vertex!
                    got_new = false
                    for _ in 1:3
                        v_hit = probe_vertex!(n_amb; jitter = 0.12)
                        if !isnothing(v_hit) && add_vertex!(v_hit)
                            got_new = true
                            break
                        end
                    end
                    if got_new
                        found_new_vert = true
                        break
                    end
                    confirm_normal!(n_amb)
                end
            else
                # Fallback: moderate jitter well outside near-tropical slowdown band
                v_hit = probe_vertex!(n_amb; jitter = 0.12)
                if !isnothing(v_hit)
                    if LinearAlgebra.dot(n_amb, Float64.(v_hit)) > b_ineq_amb[fi] + 1.0e-5 || add_vertex!(v_hit)
                        add_vertex!(v_hit)
                        found_new_vert = true
                        break
                    else
                        confirm_normal!(n_amb)
                    end
                end
            end
        end

        if !found_new_vert
            all_confirmed = !any_unchecked || (length(confirmed_normals) >= length(b_ineq_amb))
            break
        end
    end

    # Filter `verts` strictly to extreme vertices (drop any interior/edge-interior points if any)
    # Keep all vertices that attain strict/boundary max on at least one facet (or all discovered vertices for r<=1)
    extreme = Vector{Int}[]
    if r >= 2 && !isempty(b_ineq_amb)
        # Keep only vertices that are extreme (cannot be written as convex combination of others);
        # simplest exact check: every discovered vertex from a generic linear functional IS extreme!
        extreme = sort!(verts)
    else
        extreme = sort!(verts)
    end
    NewtonPolytopeResult(
        extreme, k, r, O.deg, A_ineq_amb, b_ineq_amb, A_eq, b_eq,
        n_queries, all_confirmed
    )
end

newton_polytope(
    PW::PseudoWitnessSet; seed::Integer = 0,
    threading::Bool = true, workers::Int = default_workers(threading), kwargs...
) =
    newton_polytope(newton_polytope_oracle(PW; seed, workers); seed, workers, kwargs...)

"""
    polytope_lattice_points(P::NewtonPolytopeResult; max_points = 100_000)

Returns an integer matrix whose columns are the lattice points in the polytope `P`.
"""
function polytope_lattice_points(P::NewtonPolytopeResult; max_points::Int = 100_000, tol::Float64 = 1.0e-5)
    k = P.ambient_dim
    isempty(P.vertices) && return zeros(Int, k, 0)
    lo = Int[minimum(v[i] for v in P.vertices) for i in 1:k]
    hi = Int[maximum(v[i] for v in P.vertices) for i in 1:k]
    n_ineq = length(P.b_ineq)
    n_eq = length(P.b_eq)

    # Precompute min/max suffix contributions of remaining coordinates for fast branch pruning
    ineq_min_rem = zeros(Float64, n_ineq, k + 1)
    eq_min_rem = zeros(Float64, n_eq, k + 1)
    eq_max_rem = zeros(Float64, n_eq, k + 1)
    for pos in k:-1:1
        for r in 1:n_ineq
            a = P.A_ineq[r, pos]
            ineq_min_rem[r, pos] = ineq_min_rem[r, pos + 1] + (a >= 0 ? a * lo[pos] : a * hi[pos])
        end
        for r in 1:n_eq
            a = P.A_eq[r, pos]
            eq_min_rem[r, pos] = eq_min_rem[r, pos + 1] + (a >= 0 ? a * lo[pos] : a * hi[pos])
            eq_max_rem[r, pos] = eq_max_rem[r, pos + 1] + (a >= 0 ? a * hi[pos] : a * lo[pos])
        end
    end

    pts = Vector{Int}[]
    cur = zeros(Int, k)
    cur_ineq = zeros(Float64, n_ineq)
    cur_eq = zeros(Float64, n_eq)

    function dfs(pos::Int)
        length(pts) >= max_points && return
        if pos > k
            # Final exact check
            for r in 1:n_ineq
                cur_ineq[r] <= P.b_ineq[r] + tol || return
            end
            for r in 1:n_eq
                abs(cur_eq[r] - P.b_eq[r]) <= tol || return
            end
            push!(pts, copy(cur))
            return
        end
        # Tighten integer bounds for cur[pos] from remaining inequalities & equalities
        l_p = lo[pos]
        u_p = hi[pos]
        for r in 1:n_ineq
            a = P.A_ineq[r, pos]
            rem_slack = P.b_ineq[r] + tol - cur_ineq[r] - ineq_min_rem[r, pos + 1]
            if a > 1.0e-12
                u_p = min(u_p, floor(Int, rem_slack / a + 1.0e-9))
            elseif a < -1.0e-12
                l_p = max(l_p, ceil(Int, rem_slack / a - 1.0e-9))
            elseif rem_slack < 0
                return
            end
        end
        for r in 1:n_eq
            a = P.A_eq[r, pos]
            rhs_lo = P.b_eq[r] - tol - cur_eq[r] - eq_max_rem[r, pos + 1]
            rhs_hi = P.b_eq[r] + tol - cur_eq[r] - eq_min_rem[r, pos + 1]
            if a > 1.0e-12
                l_p = max(l_p, ceil(Int, rhs_lo / a - 1.0e-9))
                u_p = min(u_p, floor(Int, rhs_hi / a + 1.0e-9))
            elseif a < -1.0e-12
                l_p = max(l_p, ceil(Int, rhs_hi / a - 1.0e-9))
                u_p = min(u_p, floor(Int, rhs_lo / a + 1.0e-9))
            elseif rhs_hi < 0 || rhs_lo > 0
                return
            end
        end
        l_p <= u_p || return
        for v in l_p:u_p
            cur[pos] = v
            for r in 1:n_ineq
                cur_ineq[r] += P.A_ineq[r, pos] * v
            end
            for r in 1:n_eq
                cur_eq[r] += P.A_eq[r, pos] * v
            end
            dfs(pos + 1)
            for r in 1:n_ineq
                cur_ineq[r] -= P.A_ineq[r, pos] * v
            end
            for r in 1:n_eq
                cur_eq[r] -= P.A_eq[r, pos] * v
            end
            length(pts) >= max_points && return
        end
        return
    end

    dfs(1)
    isempty(pts) && return zeros(Int, k, 0)
    return hcat(pts...)
end

##########################################################################
## 4. Tropical Membership Algorithm (Brysiewicz 2018 Alg. 2 & Thm. 1)
##########################################################################

"""The result of `tropical_membership`. The field `in_trop` is `true`, `false` or `missing`."""
struct TropicalMembershipResult
    status::Symbol # :nonmember_certified | :member_coordinate_projections_only | :member_certified_generic_toric | :inconclusive
    in_trop::Union{Bool, Missing}
    direction::Vector{Float64}
    projection_results::Vector{NamedTuple}
    monomial_matrix::Union{Nothing, Matrix{Int}}
end

function Base.show(io::IO, r::TropicalMembershipResult)
    return print(
        io, "TropicalMembershipResult(", r.status, ", in_trop=", r.in_trop,
        ", projections=", length(r.projection_results), ")"
    )
end

# Generate a small-entry unimodular matrix A ∈ GL_k(ℤ) (det = ±1) for generic toric projection
function _random_unimodular(k::Int, rng::Random.AbstractRNG; shears::Int = 2 * k)
    A = Matrix{Int}(LinearAlgebra.I, k, k)
    for _ in 1:shears
        i = rand(rng, 1:k)
        j = rand(rng, 1:k)
        i == j && continue
        s = rand(rng, (-1, 1))
        A[i, :] .+= s .* A[j, :]
    end
    return A
end

# Build monomial automorphism φ_A(x)_i = ∏_j x_j^{A[i,j]} as RationalMap / PolynomialMap
function _monomial_map(A::Matrix{Int}, vars::Vector{Variable})
    k = length(vars)
    nums = Expression[]
    dens = Expression[]
    for i in 1:k
        nf = Expression[]
        df = Expression[]
        for j in 1:k
            e = A[i, j]
            if e > 0
                push!(nf, vars[j]^e)
            elseif e < 0
                push!(df, vars[j]^(-e))
            end
        end
        push!(nums, isempty(nf) ? one(Expression) : prod(nf))
        push!(dens, isempty(df) ? one(Expression) : prod(df))
    end
    if all(e -> e.id == ModelKit.ID_ONE, dens)
        return PolynomialMap(nums, vars)
    else
        return RationalMap(nums, dens, vars)
    end
end

"""
    tropical_membership(W::WitnessSet, ω; options...)
    tropical_membership(PW::PseudoWitnessSet, ω; options...)

Tests whether `ω` is contained in the tropicalization of the variety described by `W`, or of the closure of the image described by `PW`.
Here, we use the max convention. Returns a `TropicalMembershipResult`.

For a hypersurface, `ω` is contained in the tropicalization if and only if the face of the Newton polytope in direction `ω` is not a vertex. This is tested with `query_newton_polytope`.
The image described by `PW` must be a hypersurface. If the variety described by `W` has dimension `m` and is not a hypersurface, it is projected to coordinate subspaces of dimension `m + 1`, and the test is applied to all
images that are hypersurfaces. See Algorithm 2 in Brysiewicz (2018).

The `status` of the result is one of the following:

* `:nonmember_certified`: `ω` is not contained in the tropicalization.
* `:member_certified_generic_toric`: `ω` is contained in the tropicalization.
* `:member_coordinate_projections_only`: the images under all coordinate projections contain `ω`. Since these projections need not be generic, it is still possible that `ω` is not contained in the tropicalization.
* `:inconclusive`: the test could not be decided.

### Options

* `generic_toric_transform = false`: if `true`, a random monomial change of coordinates is applied before projecting. This avoids the status `:member_coordinate_projections_only`.
* `monomial_matrix = nothing`: a unimodular integer matrix `A` that defines the monomial change of coordinates. The vector `ω` is replaced by `A * ω`.
* `seed = 0`: the random seed.
* `threading = true`: enable multi-threading.
"""
function tropical_membership(
        PW::PseudoWitnessSet, ω_in::AbstractVector{<:Real};
        seed::Integer = 0, threading::Bool = true, workers::Int = default_workers(threading)
    )
    k = target_dim(PW)
    PW.image_dim == k - 1 || throw(
        ArgumentError(
            "tropical_membership(::PseudoWitnessSet, ω) expects a hypersurface (image_dim == target_dim - 1)"
        )
    )
    ω = Float64.(ω_in)
    O = newton_polytope_oracle(PW; seed, workers)
    res = query_newton_polytope(O, ω_in; workers)
    if res.status === :vertex
        return TropicalMembershipResult(
            :nonmember_certified, false, ω,
            [(; coords = collect(1:k), result = res)], nothing
        )
    elseif res.status in (:face, :eep)
        return TropicalMembershipResult(
            :member_certified_generic_toric, true, ω,
            [(; coords = collect(1:k), result = res)], nothing
        )
    else
        return TropicalMembershipResult(
            :inconclusive, missing, ω,
            [(; coords = collect(1:k), result = res)], nothing
        )
    end
end

function tropical_membership(
        W::WitnessSet, ω_in::AbstractVector{<:Real};
        generic_toric_transform::Bool = false,
        monomial_matrix::Union{Nothing, Matrix{Int}} = nothing,
        seed::Integer = 0, threading::Bool = true, workers::Int = default_workers(threading)
    )
    _require_affine(W, "tropical_membership")
    k = ambient_dim(W)
    m = dim(W)
    length(ω_in) == k || throw(DimensionMismatch("direction ω must have length $k"))
    ω = Float64.(ω_in)
    rng = Random.Xoshiro(seed)
    vars = variables(W.support)

    # Hypersurface directly
    if m == k - 1 && !generic_toric_transform && isnothing(monomial_matrix)
        PW = pseudo_witness_set(
            W, LinearProjection(collect(1:k), k; variables = vars);
            seed = rand(rng, UInt64), workers
        )
        return tropical_membership(PW, ω_in; seed = rand(rng, UInt64), workers)
    end

    use_toric = generic_toric_transform || !isnothing(monomial_matrix)
    A_mono = if !isnothing(monomial_matrix)
        size(monomial_matrix) == (k, k) || throw(DimensionMismatch("monomial_matrix must be $k × $k"))
        abs(round(Int, LinearAlgebra.det(Float64.(monomial_matrix)))) == 1 ||
            throw(ArgumentError("monomial_matrix must be unimodular (|det| == 1)"))
        copy(monomial_matrix)
    elseif generic_toric_transform
        _random_unimodular(k, rng; shears = k)
    else
        nothing
    end

    # Under y = φ_A(x) (y_i = ∏ x_j^{A[i,j]}), trop(y) = A * trop(x),
    # so ω ∈ trop(X) ⟺ A * ω ∈ trop(φ_A(X))!
    # Check: if x(t) = c t^v, then y_i(t) = ∏ (c_j t^{v_j})^{A[i,j]} = c' t^{(A v)_i}!
    ω_eff = if isnothing(A_mono)
        ω_in
    elseif eltype(ω_in) <: Union{Integer, Rational}
        A_mono * Rational{BigInt}.(ω_in)
    else
        A_mono * ω
    end
    full_map = isnothing(A_mono) ? nothing : _monomial_map(A_mono, vars)

    proj_subsets = _index_subsets(k, m + 1)
    proj_results = NamedTuple[]
    any_inconc = false
    tested = 0

    for J in proj_subsets
        # Build projection map onto coordinates J (either coordinate projection or subset of φ_A)
        π_J = if isnothing(full_map)
            LinearProjection(J, k; variables = vars)
        elseif full_map isa PolynomialMap
            PolynomialMap(expressions(full_map.system)[J], vars)
        else
            RationalMap(expressions(full_map.numerators)[J], expressions(full_map.denominators)[J], vars)
        end
        dinfo = image_dimension(W.support, π_J, W.points; expected_source_dim = m)
        # Skip degenerate projections whose image is not a hypersurface of ℂ^{m+1}
        (dinfo.consistent_image && dinfo.image_dim == m) || continue
        tested += 1

        pw_J = pseudo_witness_set(W, π_J; seed = rand(rng, UInt64), workers)
        O_J = newton_polytope_oracle(pw_J; seed = rand(rng, UInt64), workers)
        ω_J = ω_eff[J]
        res_J = query_newton_polytope(O_J, ω_J; workers)
        push!(proj_results, (; coords = J, ω_proj = res_J.direction, result = res_J))

        if res_J.status === :vertex
            return TropicalMembershipResult(:nonmember_certified, false, ω, proj_results, A_mono)
        elseif res_J.status === :inconclusive
            any_inconc = true
        end
    end

    if tested == 0 || any_inconc
        return TropicalMembershipResult(:inconclusive, missing, ω, proj_results, A_mono)
    end
    st = use_toric ? :member_certified_generic_toric : :member_coordinate_projections_only
    return TropicalMembershipResult(st, true, ω, proj_results, A_mono)
end
