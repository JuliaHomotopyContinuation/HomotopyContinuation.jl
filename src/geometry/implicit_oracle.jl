##########################################################################
## Phase 3: Elimination Without Eliminating — Implicit Hypersurface
## Oracles, Single-Line Gradient & Hessian (Breiding et al. 2026 Thm. 3.9),
## Coordinate-Reduced Incremental Continuation (`OracleStepper`),
## Multi-Threaded Graph Monodromy, and Real Hypersurface Complements
## (Breiding et al. 2026 Algs. 1 & 4)
##
## Works uniformly for reduced hypersurface `PseudoWitnessSet`s arising from
## `LinearProjection`, `PolynomialMap`, or `RationalMap`, including reducible
## unions (Rem. 3.1) and explicit polynomial barriers (Rem. 3.2).
##########################################################################

export ImplicitHypersurfaceOracle, OracleStepper, RoutingPoint, HypersurfaceComplement,
    implicit_oracle, oracle_stepper, log_abs_eval, log_grad_hess, routing_field,
    routing_points, hypersurface_complement, nregions, region_samples,
    region_membership, euler_characteristic

##########################################################################
## 0. Fast In-Place Adjoint Solve for `SplitLU`: A^T * λ = e_1
##########################################################################

# `SplitLU` stores P * A = L * U with P = P_n * ... * P_1 (row swaps k <-> ipiv[k]).
# Thus A^T = U^T * L^T * P, so A^T * λ = e_1 is solved by:
#   1) U^T w = e_1 (forward substitution)
#   2) L^T z = w   (back substitution, unit diagonal)
#   3) λ = P^T z   (apply swaps k = n:-1:1)
function _ldiv_transpose_e1!(λ::Vector{ComplexF64}, F::SplitLU)
    if F.use_lapack
        fill!(λ, zero(ComplexF64))
        λ[1] = one(ComplexF64)
        LinearAlgebra.LAPACK.getrs!('T', F.lapack_A, F.lapack_ipiv, λ)
        return λ
    end
    R, I, ipiv, inv_re, inv_im = F.re, F.im, F.ipiv, F.inv_re, F.inv_im
    n = size(R, 1)
    xr, xi = F.xre, F.xim
    @inbounds begin
        for j in 1:n
            sr = j == 1 ? 1.0 : 0.0
            si = 0.0
            for i in 1:(j - 1)
                ur, ui = R[i, j], I[i, j]
                wr, wi = xr[i], xi[i]
                sr = muladd(-ur, wr, muladd(ui, wi, sr))
                si = muladd(-ur, wi, muladd(-ui, wr, si))
            end
            xr[j], xi[j] = _cdiv_cached(sr, si, inv_re[j], inv_im[j], R[j, j], I[j, j])
        end
        for j in n:-1:1
            sr, si = xr[j], xi[j]
            for i in (j + 1):n
                lr, li = R[i, j], I[i, j]
                zr, zi = xr[i], xi[i]
                sr = muladd(-lr, zr, muladd(li, zi, sr))
                si = muladd(-lr, zi, muladd(-li, zr, si))
            end
            xr[j], xi[j] = sr, si
        end
        for k in n:-1:1
            kp = ipiv[k]
            if kp != k
                xr[k], xr[kp] = xr[kp], xr[k]
                xi[k], xi[kp] = xi[kp], xi[k]
            end
        end
        for i in 1:n
            λ[i] = complex(xr[i], xi[i])
        end
    end
    λ
end

##########################################################################
## 1. Single-Component Hypersurface Line System & Reducedness Verification
##########################################################################

struct _SingleComponentOracle
    pw::PseudoWitnessSet
    k::Int                           # ambient target dimension (hypersurface has dim k - 1)
    n::Int                           # source variable count
    deg::Int                         # deg(h) == length(pw.images)
    coord_reduced::Bool              # true => (t, z_other) size M = n-k+1; false => (s, x) size n+1
    state_dim::Int                   # M = n-k+1 if coord_reduced else n+1
    coord_idx::Vector{Int}           # projected coordinate indices (if coord_reduced)
    other_idx::Vector{Int}           # non-projected source coordinate indices (if coord_reduced)
    src_system::Union{Nothing,System} # M equations in n source vars (if coord_reduced)
    line_system::System              # state_dim × state_dim parametric system G(w; p, b) = 0
    den_system::Union{Nothing,System} # denominators (only for RationalMap)
    p_base::Vector{ComplexF64}       # base point p_0 ∉ H on PW.image_slice
    b_base::Vector{ComplexF64}       # base line direction b_0
    base_states::Vector{Vector{ComplexF64}} # deg vectors: [t_j; z_j] (coord_reduced) or [s_j; x_j]
end

# Verify that PW is a reduced hypersurface pseudo-witness set:
#   rank(J_F(x_j)) == n - source_dim at every representative lift x_j.
function _verify_reduced_hypersurface(PW::PseudoWitnessSet; rtol::Real = 1e-8)
    k = target_dim(PW)
    PW.image_dim == k - 1 || throw(ArgumentError(
        "ImplicitHypersurfaceOracle requires a hypersurface (image_dim == target_dim - 1); got image_dim=$(PW.image_dim), target_dim=$k"))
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
            throw(ArgumentError(
                "non-reduced source component detected at witness $idx (rank(J_F)=$r < codim=$expected_rank); deflate or radicalize before building ImplicitHypersurfaceOracle so hypersurface walls are not silently dropped"))
        end
    end
    true
end

function _build_single_component_oracle(PW::PseudoWitnessSet, rng::Random.AbstractRNG;
        check_reduced::Bool = true)
    check_reduced && _verify_reduced_hypersurface(PW)
    vars = variables(PW.support)
    n = length(vars)
    k = target_dim(PW)
    src_dim = PW.source_dim
    reps = _representative_lifts(PW)
    deg = length(reps)

    # Extract line parameterization L_base = {u0 + t * b_base} directly from PW.image_slice
    # (codim = k - 1 => dim = 1 => Y is k × 1 unit direction vector!)
    u0 = ComplexF64.(PW.image_slice.u0)
    b_base = ComplexF64.(vec(PW.image_slice.Y[:, 1]))
    b_norm = LinearAlgebra.norm(b_base)
    b_norm > 0 || throw(ArgumentError("degenerate image_slice line direction"))
    b_base ./= b_norm

    # Choose p_base = u0 + α * b_base strictly away from every intersection point y_j
    t_raw = ComplexF64[LinearAlgebra.dot(b_base, PW.images[j] - u0) for j in 1:deg]
    img_scale = max(1.0, maximum(abs, t_raw))
    α = ComplexF64(0.0)
    for _ in 1:64
        cand = (0.7 + 0.6 * rand(rng)) * img_scale * cis(2 * Base.pi * rand(rng))
        if minimum(tj -> abs(tj - cand), t_raw) > 0.25 * img_scale
            α = cand
            break
        end
    end
    p_base = u0 .+ α .* b_base

    codim_X = n - src_dim
    m_supp = length(expressions(PW.support))
    eq_src = if codim_X == 0
        Expression[]
    elseif m_supp == codim_X
        expressions(PW.support)
    else
        _square_rows(PW.support, codim_X, rng)
    end
    eq_fib = codim(PW.fiber_slice) == 0 ? Expression[] : _slice_rows(PW.fiber_slice, vars)

    p_vars = [_aux(Symbol(:_io_p_, i), vars) for i in 1:k]
    b_vars = [_aux(Symbol(:_io_b_, i), vars) for i in 1:k]
    params = vcat(p_vars, b_vars)

    # Fast coordinate-reduced (t, z_other) formulation for coordinate LinearProjections:
    #   F_src(p + t * b, z_other) = 0   of size M = n - k + 1  (eliminating k variables,
    #   preserving polynomial degree, and keeping t_j -> 0 bounded near H!).
    can_reduce = PW.map isa LinearProjection && !isnothing(PW.map.coordinate_indices) &&
                 (length(eq_src) + length(eq_fib) == n - k + 1)

    if can_reduce
        coord_idx = collect(Int, PW.map.coordinate_indices)
        in_coord = falses(n)
        for idx in coord_idx
            in_coord[idx] = true
        end
        other_idx = Int[i for i in 1:n if !in_coord[i]]
        M = n - k + 1
        src_exprs = vcat(eq_src, eq_fib)
        S_src = System(src_exprs, vars)

        t_var = _aux(:_io_t, vars)
        w_vars = vcat([t_var], vars[other_idx])
        sub_pairs = [vars[coord_idx[r]] => (p_vars[r] + t_var * b_vars[r]) for r in 1:k]
        line_exprs = Expression[subs(e, sub_pairs...) for e in src_exprs]
        S_line = System(line_exprs, w_vars, params)
        F_line = InterpretedSystem(S_line)

        base_states = Vector{Vector{ComplexF64}}(undef, deg)
        for j in 1:deg
            tj = LinearAlgebra.dot(b_base, PW.images[j] - p_base)
            abs(tj) > 1e-10 || throw(ArgumentError("base point landed on hypersurface"))
            w = Vector{ComplexF64}(undef, M)
            w[1] = tj
            @inbounds for (oi, src_i) in enumerate(other_idx)
                w[1 + oi] = reps[j][src_i]
            end
            base_states[j] = w
        end

        pb_vec = vcat(p_base, b_base)
        ref = _refine_dd_batch(F_line, base_states, ComplexDF64.(pb_vec), 1)
        for j in 1:deg
            base_states[j] = ComplexF64.(ref[j])
        end

        return _SingleComponentOracle(PW, k, n, deg, true, M, coord_idx, other_idx,
            S_src, S_line, nothing, p_base, b_base, base_states)
    end

    # General (s, x) formulation for non-coordinate LinearProjection, PolynomialMap, RationalMap
    s_var = _aux(:_io_s, vars)
    z_vars = vcat([s_var], vars)
    den_sys = nothing
    eq_line = if PW.map isa RationalMap
        p_e = expressions(PW.map.numerators)
        q_e = expressions(PW.map.denominators)
        den_sys = PW.map.denominators
        Expression[s_var * p_e[i] - (s_var * p_vars[i] + b_vars[i]) * q_e[i] for i in 1:k]
    else
        g = _map_expressions(PW.map, vars)
        Expression[s_var * g[i] - s_var * p_vars[i] - b_vars[i] for i in 1:k]
    end

    S_line = System([eq_src; eq_fib; eq_line], z_vars, params)
    F_line = InterpretedSystem(S_line)

    base_states = Vector{Vector{ComplexF64}}(undef, deg)
    for j in 1:deg
        tj = LinearAlgebra.dot(b_base, PW.images[j] - p_base)
        abs(tj) > 1e-10 || throw(ArgumentError("base point landed on hypersurface"))
        base_states[j] = vcat(ComplexF64[inv(tj)], copy(reps[j]))
    end

    pb_vec = vcat(p_base, b_base)
    ref = _refine_dd_batch(F_line, base_states, ComplexDF64.(pb_vec), 1)
    for j in 1:deg
        base_states[j] = ComplexF64.(ref[j])
    end

    _SingleComponentOracle(PW, k, n, deg, false, n + 1, Int[], Int[],
        nothing, S_line, den_sys, p_base, b_base, base_states)
end

##########################################################################
## 2. Explicit Polynomial Barrier Helper (Breiding et al. Remark 3.2)
##########################################################################

struct _BarrierOracle
    exprs::Vector{Expression}
    vars::Vector{Variable}
    degrees::Vector{Int}
    system::System
end

mutable struct _BarrierWorkspace
    interp::InterpretedSystem
    vals::Vector{ComplexF64}
    J::Matrix{ComplexF64}
    tx::ModelKit.TaylorVector{3,ComplexF64}
    t2_diag::Vector{Vector{ComplexF64}}
    u_sum::Vector{ComplexF64}
end

function _build_barrier_oracle(barriers::AbstractVector{<:ModelKit.Symbolic},
        vars::AbstractVector{Variable})
    isempty(barriers) && return nothing
    vs = collect(Variable, vars)
    ex = Expression.(barriers)
    all(ModelKit.is_polynomial, ex) || throw(ArgumentError("barriers must be polynomials"))
    degs = Int[ModelKit.degree(e, vs) for e in ex]
    S = System(ex, vs)
    _BarrierOracle(ex, vs, degs, S)
end

function _barrier_workspace(B::_BarrierOracle)
    m = length(B.exprs)
    k = length(B.vars)
    _BarrierWorkspace(
        InterpretedSystem(B.system),
        Vector{ComplexF64}(undef, m),
        Matrix{ComplexF64}(undef, m, k),
        ModelKit.TaylorVector{3}(zeros(ComplexF64, 3, k)),
        [Vector{ComplexF64}(undef, m) for _ in 1:k],
        Vector{ComplexF64}(undef, m),
    )
end

# Exact value, ∇ log|g|, and Hess(log|g|) for explicit polynomial barriers via ModelKit.taylor!
function _eval_barriers_grad_hess!(ws::_BarrierWorkspace, B::_BarrierOracle, p::Vector{ComplexF64})
    m = length(B.exprs)
    k = length(B.vars)
    vals = ws.vals
    J = ws.J
    ModelKit.evaluate_and_jacobian!(vals, J, ws.interp, p, nothing)
    if any(v -> !isfinite(v) || abs(v) <= 1e-14, vals)
        return (; log_abs = -Inf, prod_val = ComplexF64(0.0),
            grad = fill(ComplexF64(NaN), k), hess = fill(ComplexF64(NaN), k, k), ok = false)
    end
    log_abs = 0.0
    prod_val = ComplexF64(1.0)
    @inbounds for r in 1:m
        log_abs += log(abs(vals[r]))
        prod_val *= vals[r]
    end
    grad = zeros(ComplexF64, k)
    @inbounds for r in 1:m
        inv_g = inv(vals[r])
        for c in 1:k
            grad[c] += J[r, c] * inv_g
        end
    end

    tx = ws.tx
    @inbounds for a in 1:k
        tx.data[1, a] = p[a]
        tx.data[3, a] = 0.0
    end
    for a in 1:k
        @inbounds for j in 1:k
            tx.data[2, j] = j == a ? 1.0 : 0.0
        end
        ModelKit.taylor!(ws.t2_diag[a], Val(2), ws.interp, tx, nothing)
    end

    hess = zeros(ComplexF64, k, k)
    u_sum = ws.u_sum
    for a in 1:k
        for b in a:k
            if a == b
                @inbounds for r in 1:m
                    inv_g = inv(vals[r])
                    hess[a, a] += 2.0 * ws.t2_diag[a][r] * inv_g - (J[r, a] * inv_g)^2
                end
            else
                @inbounds for j in 1:k
                    tx.data[2, j] = (j == a || j == b) ? 1.0 : 0.0
                end
                ModelKit.taylor!(u_sum, Val(2), ws.interp, tx, nothing)
                @inbounds for r in 1:m
                    inv_g = inv(vals[r])
                    d2 = u_sum[r] - ws.t2_diag[a][r] - ws.t2_diag[b][r]
                    h_ab = d2 * inv_g - (J[r, a] * inv_g) * (J[r, b] * inv_g)
                    hess[a, b] += h_ab
                    hess[b, a] += h_ab
                end
            end
        end
    end
    (; log_abs, prod_val, grad, hess, ok = true)
end

##########################################################################
## 3. `ImplicitHypersurfaceOracle`, Thread-Safe Workspaces & `OracleStepper`
##########################################################################

"""
    ImplicitHypersurfaceOracle

Oracle for evaluating `log|h(p)|`, `∇ log|h(p)| = ∇h(p)/h(p)`, and
`Hess(log|h(p)|) = J_p(∇h(p)/h(p))` from a **single** general line through `p`
(Breiding et al. 2026, Theorem 3.9 & Algorithm 3), without ever eliminating to
compute `h`. Supports reducible hypersurface unions (Remark 3.1) and explicit
polynomial barriers `g(p) = 0` (Remark 3.2).
"""
struct ImplicitHypersurfaceOracle
    components::Vector{_SingleComponentOracle}
    barriers::Union{Nothing,_BarrierOracle}
    ambient_dim::Int
    total_degree::Int
    default_b::Vector{ComplexF64}
end

ambient_dim(O::ImplicitHypersurfaceOracle) = O.ambient_dim
ModelKit.degree(O::ImplicitHypersurfaceOracle) = O.total_degree

function Base.show(io::IO, O::ImplicitHypersurfaceOracle)
    nb = isnothing(O.barriers) ? 0 : length(O.barriers.exprs)
    print(io, "ImplicitHypersurfaceOracle(ambient_dim=", O.ambient_dim,
        ", components=", length(O.components),
        nb > 0 ? ", barriers=$nb" : "",
        ", total_degree=", O.total_degree, ")")
end

function implicit_oracle(pws::AbstractVector{PseudoWitnessSet};
        barriers::AbstractVector{<:ModelKit.Symbolic} = Expression[],
        barrier_vars::AbstractVector{Variable} = Variable[],
        check_reduced::Bool = true, seed::Integer = 0)
    isempty(pws) && throw(ArgumentError("implicit_oracle requires at least one PseudoWitnessSet"))
    rng = Random.Xoshiro(seed)
    k = target_dim(first(pws))
    all(pw -> target_dim(pw) == k, pws) ||
        throw(DimensionMismatch("all PseudoWitnessSets must share the same target dimension"))
    comps = _SingleComponentOracle[_build_single_component_oracle(pw, rng; check_reduced) for pw in pws]
    bar = if isempty(barriers)
        nothing
    else
        length(barrier_vars) == k || throw(DimensionMismatch("barrier_vars must have length $k"))
        _build_barrier_oracle(barriers, barrier_vars)
    end
    tot_deg = sum(c -> c.deg, comps; init = 0) + (isnothing(bar) ? 0 : sum(bar.degrees; init = 0))
    b_def = randn(rng, ComplexF64, k)
    b_def ./= LinearAlgebra.norm(b_def)
    ImplicitHypersurfaceOracle(comps, bar, k, tot_deg, b_def)
end

implicit_oracle(PW::PseudoWitnessSet; kwargs...) = implicit_oracle(PseudoWitnessSet[PW]; kwargs...)

function implicit_oracle(PD::ProjectedDecomposition; kwargs...)
    k = target_dim(PD.map)
    hyp = filter(pw -> image_dim(pw) == k - 1, components(PD))
    isempty(hyp) && throw(ArgumentError("ProjectedDecomposition has no hypersurface components of dim $(k - 1)"))
    implicit_oracle(hyp; kwargs...)
end

# Private, thread-local workspace for a single component — owns private InterpretedSystem
# instances (never shared across threads) and zero-allocation SplitLU/Taylor scratch buffers.
mutable struct _ComponentWorkspace
    src_interp::Union{Nothing,InterpretedSystem}
    line_interp::InterpretedSystem
    line_hom::ParameterHomotopy{InterpretedSystem}
    line_tracker::Tracker
    den_interp::Union{Nothing,InterpretedSystem}
    lu_ws::SplitLU
    u_vec::Vector{ComplexF64}          # length n (coord_reduced)
    val_vec::Vector{ComplexF64}        # length state_dim
    J_u::Matrix{ComplexF64}            # state_dim × n (coord_reduced)
    J_w::Matrix{ComplexF64}            # state_dim × state_dim
    rhs_col::Vector{ComplexF64}        # length state_dim
    Z_mat::Matrix{ComplexF64}          # state_dim × k (Z_p if coord_reduced else Z_b)
    λ::Vector{ComplexF64}              # length state_dim
    tx::ModelKit.TaylorVector{3,ComplexF64} # 3 × (n if coord_reduced else state_dim)
    v_tangents::Matrix{ComplexF64}     # n × k (coord_reduced)
    t2_cols::Vector{Vector{ComplexF64}}# k vectors of length state_dim
    t2_sum::Vector{ComplexF64}         # length state_dim
    R_vec::Vector{ComplexF64}          # length state_dim
    Δw::Vector{ComplexF64}             # length state_dim
    w_pred::Vector{ComplexF64}         # length state_dim
    q_buf::Vector{ComplexF64}          # length 2k
    q0_buf::Vector{ComplexF64}         # length 2k (start params for retarget_homotopy!)
    q_den::Union{Nothing,Vector{ComplexF64}}
    Jq_den::Union{Nothing,Matrix{ComplexF64}}
    # Tangent predictor cache: Z_p[j] = ∂w_j / ∂p at stepper.p_cur (state_dim × k per root)
    last_Z_p::Vector{Matrix{ComplexF64}}
    has_Z_p::Bool
end

function _component_workspace(C::_SingleComponentOracle)
    M = C.state_dim
    k = C.k
    n = C.n
    tx_dim = C.coord_reduced ? n : M
    li = InterpretedSystem(C.line_system)
    q_init = vcat(C.p_base, C.b_base)
    lhom = ParameterHomotopy(li, copy(q_init), copy(q_init))
    ltrk = Tracker(lhom; options = TrackerOptions(max_steps = 1_500))
    _ComponentWorkspace(
        isnothing(C.src_system) ? nothing : InterpretedSystem(C.src_system),
        li,
        lhom,
        ltrk,
        isnothing(C.den_system) ? nothing : InterpretedSystem(C.den_system),
        SplitLU(M),
        Vector{ComplexF64}(undef, n),
        Vector{ComplexF64}(undef, M),
        Matrix{ComplexF64}(undef, M, n),
        Matrix{ComplexF64}(undef, M, M),
        Vector{ComplexF64}(undef, M),
        Matrix{ComplexF64}(undef, M, k),
        Vector{ComplexF64}(undef, M),
        ModelKit.TaylorVector{3}(zeros(ComplexF64, 3, tx_dim)),
        Matrix{ComplexF64}(undef, n, k),
        [Vector{ComplexF64}(undef, M) for _ in 1:k],
        Vector{ComplexF64}(undef, M),
        Vector{ComplexF64}(undef, M),
        Vector{ComplexF64}(undef, M),
        Vector{ComplexF64}(undef, M),
        Vector{ComplexF64}(undef, 2 * k),
        Vector{ComplexF64}(undef, 2 * k),
        isnothing(C.den_system) ? nothing : Vector{ComplexF64}(undef, k),
        isnothing(C.den_system) ? nothing : Matrix{ComplexF64}(undef, k, n),
        [zeros(ComplexF64, M, k) for _ in 1:C.deg],
        false,
    )
end

"""
    OracleStepper

Thread-local stateful incremental continuation cache for an `ImplicitHypersurfaceOracle`.
When advancing `p` smoothly along an outer homotopy path or gradient-flow trajectory,
`OracleStepper` uses exact first-order tangent prediction `w_j + Z_{p,j} Δp` followed by
1–2 zero-allocation `SplitLU` Newton steps instead of re-tracking from the base slice,
falling back to base-slice homotopy tracking only near `H` or on large jumps.
"""
mutable struct OracleStepper
    oracle::ImplicitHypersurfaceOracle
    workspaces::Vector{_ComponentWorkspace}
    barrier_ws::Union{Nothing,_BarrierWorkspace}
    lu_k::SplitLU
    vec_k::Vector{ComplexF64}
    p_cur::Union{Nothing,Vector{ComplexF64}}
    b_cur::Vector{ComplexF64}
    states::Vector{Vector{Vector{ComplexF64}}}
    newton_hits::Int
    homotopy_fallbacks::Int
    rng::Random.Xoshiro
end

function oracle_stepper(O::ImplicitHypersurfaceOracle; b = nothing, seed::Integer = 0)
    b_use = isnothing(b) ? copy(O.default_b) : ComplexF64.(b)
    b_use ./= LinearAlgebra.norm(b_use)
    wss = _ComponentWorkspace[_component_workspace(C) for C in O.components]
    bws = isnothing(O.barriers) ? nothing : _barrier_workspace(O.barriers)
    empty_states = [Vector{ComplexF64}[] for _ in O.components]
    OracleStepper(O, wss, bws, SplitLU(O.ambient_dim), Vector{ComplexF64}(undef, O.ambient_dim),
        nothing, b_use, empty_states, 0, 0, Random.Xoshiro(seed))
end

# Pure-Julia zero-BLAS k × k complex linear solve using stepper's private `SplitLU(k)`
# (avoids OpenBLAS thread-pool contention / crashes under multi-threaded Julia workers!).
@inline function _solve_k!(out::Vector{ComplexF64}, lu_k::SplitLU,
        A::Matrix{ComplexF64}, rhs::Vector{ComplexF64})
    factorize!(lu_k, A)
    LinearAlgebra.issuccess(lu_k) || return false
    LinearAlgebra.ldiv!(out, lu_k, rhs)
    all(isfinite, out)
end

struct _StepperSnapshot
    p::Union{Nothing,Vector{ComplexF64}}
    b::Vector{ComplexF64}
    states::Vector{Vector{Vector{ComplexF64}}}
    has_Z_p::Vector{Bool}
    Z_p::Vector{Vector{Matrix{ComplexF64}}}
end

function _save_stepper_snapshot(st::OracleStepper)
    p_copy = isnothing(st.p_cur) ? nothing : copy(st.p_cur)
    st_copy = [[copy(z) for z in comp_st] for comp_st in st.states]
    hz = Bool[ws.has_Z_p for ws in st.workspaces]
    zp = [[copy(M) for M in ws.last_Z_p] for ws in st.workspaces]
    _StepperSnapshot(p_copy, copy(st.b_cur), st_copy, hz, zp)
end

function _restore_stepper_snapshot!(st::OracleStepper, snap::_StepperSnapshot)
    st.p_cur = isnothing(snap.p) ? nothing : copy(snap.p)
    copyto!(st.b_cur, snap.b)
    for r in eachindex(st.states)
        st.states[r] = [copy(z) for z in snap.states[r]]
        ws = st.workspaces[r]
        ws.has_Z_p = snap.has_Z_p[r]
        for j in eachindex(ws.last_Z_p)
            copyto!(ws.last_Z_p[j], snap.Z_p[r][j])
        end
    end
    st
end

function _load_stepper_state!(st::OracleStepper, p::Vector{ComplexF64},
        states::Vector{Vector{Vector{ComplexF64}}}, b::Vector{ComplexF64})
    st.p_cur = copy(p)
    copyto!(st.b_cur, b)
    for r in eachindex(st.states)
        st.states[r] = [copy(z) for z in states[r]]
        st.workspaces[r].has_Z_p = false
    end
    st
end

@inline function _copy_states(states::Vector{Vector{Vector{ComplexF64}}})
    [[copy(z) for z in comp_st] for comp_st in states]
end

# Track all deg(h) states of component `C` from `(p_from, b_from)` to `(p_to, b_to)` directly via
# the thread-local reusable `ws.line_hom` + `ws.line_tracker` (zero tearing, zero Arblib, zero locks!).
function _track_component_line!(ws::_ComponentWorkspace, C::_SingleComponentOracle,
        starts::Vector{Vector{ComplexF64}},
        p_from::Vector{ComplexF64}, b_from::Vector{ComplexF64},
        p_to::Vector{ComplexF64}, b_to::Vector{ComplexF64})
    k = C.k
    @inbounds for r in 1:k
        ws.q0_buf[r] = p_from[r]
        ws.q0_buf[k + r] = b_from[r]
        ws.q_buf[r] = p_to[r]
        ws.q_buf[k + r] = b_to[r]
    end
    retarget_homotopy!(ws.line_hom, ws.q0_buf, ws.q_buf)
    trk = ws.line_tracker
    out = Vector{Vector{ComplexF64}}(undef, C.deg)
    for j in 1:C.deg
        pr = track(trk, starts[j])
        is_success(pr) || return nothing
        z = pr.x
        if C.coord_reduced
            all(isfinite, z) && abs(z[1]) > 1e-11 && abs(z[1]) < 1e9 || return nothing
        else
            all(isfinite, z) && abs(z[1]) > 1e-12 && abs(z[1]) < 1e10 || return nothing
        end
        out[j] = copy(z)
    end
    # Verify pairwise distinct roots (guards against degenerate direction b or branch collision)
    @inbounds for i in 1:C.deg, j in (i + 1):C.deg
        if abs(out[i][1] - out[j][1]) <= 1e-8 * max(1.0, abs(out[i][1]), abs(out[j][1]))
            return nothing
        end
    end
    out
end

# Evaluate F_src(p + t*b, z_other) and assemble M × M Jacobian J_w in-place (coord_reduced == true)
@inline function _eval_coord_reduced!(ws::_ComponentWorkspace, C::_SingleComponentOracle,
        w::Vector{ComplexF64}, p::Vector{ComplexF64}, b::Vector{ComplexF64})
    t = w[1]
    u = ws.u_vec
    k = C.k
    M = C.state_dim
    coord_idx = C.coord_idx
    other_idx = C.other_idx
    @inbounds begin
        for r in 1:k
            u[coord_idx[r]] = p[r] + t * b[r]
        end
        for oi in 1:(M - 1)
            u[other_idx[oi]] = w[1 + oi]
        end
    end
    ModelKit.evaluate_and_jacobian!(ws.val_vec, ws.J_u, ws.src_interp, u, nothing)
    J_u = ws.J_u
    J_w = ws.J_w
    @inbounds begin
        for row in 1:M
            acc = zero(ComplexF64)
            for r in 1:k
                acc += J_u[row, coord_idx[r]] * b[r]
            end
            J_w[row, 1] = acc
        end
        for oi in 1:(M - 1)
            src_col = other_idx[oi]
            dst_col = 1 + oi
            for row in 1:M
                J_w[row, dst_col] = J_u[row, src_col]
            end
        end
    end
    nothing
end

# Fast tangent-predicted zero-alloc local Newton update of `states` from `(p_cur, b_cur)` to `(p_new, b_cur)`
function _newton_advance_component!(ws::_ComponentWorkspace, C::_SingleComponentOracle,
        cur_states::Vector{Vector{ComplexF64}},
        p_cur::Vector{ComplexF64}, p_new::Vector{ComplexF64}, b_cur::Vector{ComplexF64};
        max_iters::Int = 6, tol::Float64 = 1e-11)
    length(cur_states) == C.deg || return nothing
    M = C.state_dim
    k = C.k
    use_tangent = ws.has_Z_p
    Δp = p_new .- p_cur

    if !C.coord_reduced
        @inbounds for r in 1:k
            ws.q_buf[r] = p_new[r]
            ws.q_buf[k + r] = b_cur[r]
        end
    end

    out = Vector{Vector{ComplexF64}}(undef, C.deg)
    val = ws.val_vec
    J_w = ws.J_w
    lu_ws = ws.lu_ws
    Δw = ws.Δw
    w_pred = ws.w_pred

    for j in 1:C.deg
        w0 = cur_states[j]
        w = copy(w0)
        if use_tangent
            Zp = ws.last_Z_p[j]
            @inbounds for i in 1:M
                acc = w0[i]
                for c in 1:k
                    acc += Zp[i, c] * Δp[c]
                end
                w[i] = acc
                w_pred[i] = acc
            end
        else
            copyto!(w_pred, w0)
        end
        w_scale = max(1.0, LinearAlgebra.norm(w_pred, Inf))
        converged = false
        for it in 1:max_iters
            if C.coord_reduced
                _eval_coord_reduced!(ws, C, w, p_new, b_cur)
            else
                ModelKit.evaluate_and_jacobian!(val, J_w, ws.line_interp, w, ws.q_buf)
            end
            res = LinearAlgebra.norm(val, Inf)
            isfinite(res) || break
            if it > 1 && res <= 1e-12 * w_scale
                converged = true
                break
            end
            factorize!(lu_ws, J_w)
            LinearAlgebra.issuccess(lu_ws) || break
            LinearAlgebra.ldiv!(Δw, lu_ws, val)
            step = LinearAlgebra.norm(Δw, Inf)
            isfinite(step) || break
            @inbounds for i in 1:M
                w[i] -= Δw[i]
            end
            # Guard against wild jump onto another branch
            jump = 0.0
            ok_fin = true
            @inbounds for i in 1:M
                wi = w[i]
                if !isfinite(wi)
                    ok_fin = false
                    break
                end
                d = abs(wi - w_pred[i])
                d > jump && (jump = d)
            end
            if !ok_fin || jump > 0.6 * w_scale + 1.0
                break
            end
            if step <= tol * max(1.0, LinearAlgebra.norm(w, Inf))
                if C.coord_reduced
                    t = w[1]
                    u = ws.u_vec
                    @inbounds begin
                        for r in 1:k
                            u[C.coord_idx[r]] = p_new[r] + t * b_cur[r]
                        end
                        for oi in 1:(M - 1)
                            u[C.other_idx[oi]] = w[1 + oi]
                        end
                    end
                    ModelKit.evaluate!(val, ws.src_interp, u, nothing)
                else
                    ModelKit.evaluate!(val, ws.line_interp, w, ws.q_buf)
                end
                if LinearAlgebra.norm(val, Inf) <= 1e-9 * w_scale
                    converged = true
                end
                break
            end
        end
        if C.coord_reduced
            converged && abs(w[1]) > 1e-11 && abs(w[1]) < 1e9 || return nothing
        else
            converged && abs(w[1]) > 1e-12 && abs(w[1]) < 1e10 || return nothing
        end
        out[j] = w
    end
    # Verify pairwise distinct roots (ensures no branch merging!)
    @inbounds for i in 1:C.deg, j in (i + 1):C.deg
        if abs(out[i][1] - out[j][1]) <= 1e-8 * max(1.0, abs(out[i][1]), abs(out[j][1]))
            return nothing
        end
    end
    out
end

# Obtain line states for every component at `(p, b)` — using `stepper` incrementally when provided!
# When `fixed_b = true`, the stepper NEVER changes `stepper.b_cur`, guaranteeing consistent `log|C(b)|`.
function _resolve_oracle_states(O::ImplicitHypersurfaceOracle, p::Vector{ComplexF64};
        b::Union{Nothing,Vector{ComplexF64}} = nothing,
        stepper::Union{Nothing,OracleStepper} = nothing,
        fixed_b::Bool = false,
        allow_fallback::Bool = true,
        workers::Int = 1)
    k = O.ambient_dim
    nc = length(O.components)

    if !isnothing(stepper) && isnothing(b)
        b_use = stepper.b_cur
        # Try fast incremental tangent-predicted Newton advance from current cached state
        if !isnothing(stepper.p_cur)
            p_diff = LinearAlgebra.norm(p - stepper.p_cur, Inf)
            p_scale = max(1.0, LinearAlgebra.norm(p, Inf))
            if p_diff <= 0.5 * p_scale
                new_states = Vector{Vector{Vector{ComplexF64}}}(undef, nc)
                all_ok = true
                for r in 1:nc
                    st = _newton_advance_component!(stepper.workspaces[r], O.components[r],
                        stepper.states[r], stepper.p_cur, p, b_use)
                    if isnothing(st)
                        all_ok = false
                        break
                    end
                    new_states[r] = st
                end
                if all_ok
                    stepper.p_cur = copy(p)
                    stepper.states = new_states
                    for r in 1:nc
                        stepper.workspaces[r].has_Z_p = false
                    end
                    stepper.newton_hits += 1
                    return new_states, b_use, true
                end
            end
            # During trial steps along a smooth path, let the outer step-halver shrink h in µs
            # rather than paying a 3-attempt homotopy fallback on a bad trial point!
            allow_fallback || return nothing, b_use, false
        end
        # Fallback: smooth homotopy from stepper.p_cur (if initialized), else from base_states
        stepper.homotopy_fallbacks += 1
        for attempt in 1:3
            b_try = (fixed_b || attempt == 1) ? b_use : begin
                bt = randn(stepper.rng, ComplexF64, k)
                bt ./ LinearAlgebra.norm(bt)
            end
            new_states = Vector{Vector{Vector{ComplexF64}}}(undef, nc)
            all_ok = true
            for r in 1:nc
                C = O.components[r]
                ws = stepper.workspaces[r]
                st = if attempt == 1 && !isnothing(stepper.p_cur) && !isempty(stepper.states[r])
                    _track_component_line!(ws, C, stepper.states[r], stepper.p_cur, b_use, p, b_try)
                else
                    nothing
                end
                if isnothing(st)
                    if fixed_b && attempt >= 2
                        p_mid = p .+ (0.3 * max(1.0, LinearAlgebra.norm(p, Inf))) .* randn(stepper.rng, ComplexF64, k)
                        b_mid = randn(stepper.rng, ComplexF64, k); b_mid ./= LinearAlgebra.norm(b_mid)
                        st_m = _track_component_line!(ws, C, C.base_states, C.p_base, C.b_base, p_mid, b_mid)
                        st = isnothing(st_m) ? nothing :
                             _track_component_line!(ws, C, st_m, p_mid, b_mid, p, b_use)
                    else
                        st = _track_component_line!(ws, C, C.base_states, C.p_base, C.b_base, p, b_try)
                    end
                end
                if isnothing(st)
                    all_ok = false
                    break
                end
                new_states[r] = st
            end
            if all_ok
                stepper.p_cur = copy(p)
                stepper.b_cur = b_try
                stepper.states = new_states
                for r in 1:nc
                    stepper.workspaces[r].has_Z_p = false
                end
                return new_states, b_try, true
            end
        end
        return nothing, b_use, false
    end

    # Stateless evaluation (or explicit b supplied): allocate fresh thread-safe workspace
    b_try = isnothing(b) ? copy(O.default_b) : ComplexF64.(b)
    b_try ./= LinearAlgebra.norm(b_try)
    rng_tmp = Random.Xoshiro(hash(p))
    for attempt in 1:3
        b_cur = attempt == 1 ? b_try : begin
            !isnothing(b) && break
            bt = randn(rng_tmp, ComplexF64, k)
            bt ./ LinearAlgebra.norm(bt)
        end
        new_states = Vector{Vector{Vector{ComplexF64}}}(undef, nc)
        all_ok = true
        for r in 1:nc
            C = O.components[r]
            ws = isnothing(stepper) ? _component_workspace(C) : stepper.workspaces[r]
            st = _track_component_line!(ws, C, C.base_states, C.p_base, C.b_base, p, b_cur)
            if isnothing(st)
                all_ok = false
                break
            end
            new_states[r] = st
        end
        if all_ok
            return new_states, b_cur, true
        end
    end
    nothing, b_try, false
end

##########################################################################
## 4. Exact Single-Line Evaluation, Gradient & Hessian (Breiding et al. Thm. 3.9)
##########################################################################

"""
    log_abs_eval(O::ImplicitHypersurfaceOracle, p; b=nothing, stepper=nothing)

Evaluate `log|h(p)|` up to the fixed additive constant `log|C(b)|` (Breiding et al. Eq. 3.4)
and relative signed `h(p) / C(b) = ∏ (-t_j) * ∏ g(p)` using a single line `{p + t b}`.
"""
function log_abs_eval(O::ImplicitHypersurfaceOracle, p_in::AbstractVector;
        b = nothing, stepper::Union{Nothing,OracleStepper} = nothing, workers::Int = 1)
    p = ComplexF64.(p_in)
    length(p) == O.ambient_dim || throw(DimensionMismatch("expected point of length $(O.ambient_dim)"))
    states, b_used, ok = _resolve_oracle_states(O, p; b, stepper, workers)
    if !ok
        return (; log_abs_h = -Inf, h_rel = ComplexF64(0.0), roots_t = ComplexF64[], b = b_used, ok = false)
    end
    log_sum = 0.0
    h_prod = ComplexF64(1.0)
    roots_t = ComplexF64[]
    for (r, st_c) in enumerate(states)
        red = O.components[r].coord_reduced
        for z in st_c
            tj = red ? z[1] : inv(z[1])
            push!(roots_t, tj)
            log_sum += log(abs(tj))
            h_prod *= (-tj)
        end
    end
    if !isnothing(O.barriers)
        bws = isnothing(stepper) ? _barrier_workspace(O.barriers) : stepper.barrier_ws
        ModelKit.evaluate!(bws.vals, bws.interp, p, nothing)
        if any(v -> !isfinite(v) || abs(v) <= 1e-14, bws.vals)
            return (; log_abs_h = -Inf, h_rel = ComplexF64(0.0), roots_t, b = b_used, ok = false)
        end
        for v in bws.vals
            log_sum += log(abs(v))
            h_prod *= v
        end
    end
    (; log_abs_h = log_sum, h_rel = h_prod, roots_t, b = b_used, ok = true)
end

# Single-component contribution to ∇h/h and J_p(∇h/h):
# - For coordinate-reduced (t, z): direct holomorphic differentiation of log|h(p)| = log|C(b)| + ∑ log|t_j(p,b)|
#     ∇h/h = ∑ (∇_p t_j) / t_j,   J_p(∇h/h) = ∑ (Hess_p t_j / t_j - (∇_p t_j)(∇_p t_j)^T / t_j^2),
#     with ∂²t_j/(∂p_r ∂p_c) = -λ^T D²F_src(u)[v_r, v_c],  λ = J_w^{-T} e_1 (zero parameter cross-terms!).
# - For general (s, x): Breiding et al. Thm. 3.9 via λ = J_z^{-T} e_1 + ModelKit.taylor! polarization.
function _component_grad_hess!(ws::_ComponentWorkspace, C::_SingleComponentOracle,
        states::Vector{Vector{ComplexF64}}, p::Vector{ComplexF64}, b::Vector{ComplexF64};
        dd::Bool = false, record_tangent::Bool = true)
    k = C.k
    M = C.state_dim

    if dd
        @inbounds for r in 1:k
            ws.q_buf[r] = p[r]
            ws.q_buf[k + r] = b[r]
        end
        states = _refine_dd_batch(ws.line_interp, states, ComplexDF64.(ws.q_buf), 1)
        states = [ComplexF64.(z) for z in states]
    end

    grad = zeros(ComplexF64, k)
    hess = zeros(ComplexF64, k, k)
    roots_s = Vector{ComplexF64}(undef, C.deg)
    roots_t = Vector{ComplexF64}(undef, C.deg)

    lu_ws = ws.lu_ws
    rhs_col = ws.rhs_col
    Z_mat = ws.Z_mat
    λ = ws.λ
    tx = ws.tx
    t2_cols = ws.t2_cols
    t2_sum = ws.t2_sum

    if C.coord_reduced
        n = C.n
        coord_idx = C.coord_idx
        other_idx = C.other_idx
        J_u = ws.J_u
        J_w = ws.J_w
        u_vec = ws.u_vec
        v_mat = ws.v_tangents

        for j in 1:C.deg
            w = states[j]
            tj = w[1]
            inv_t = inv(tj)
            inv_t2 = inv_t * inv_t
            roots_t[j] = tj
            roots_s[j] = inv_t

            _eval_coord_reduced!(ws, C, w, p, b)
            factorize!(lu_ws, J_w)
            LinearAlgebra.issuccess(lu_ws) || return grad, hess, roots_s, roots_t, false

            # First-order solve: J_w * Z_p[:, c] = -J_u[:, coord_idx[c]]
            for c in 1:k
                src_col = coord_idx[c]
                @inbounds for row in 1:M
                    rhs_col[row] = -J_u[row, src_col]
                end
                LinearAlgebra.ldiv!(ws.Δw, lu_ws, rhs_col)
                @inbounds for row in 1:M
                    Z_mat[row, c] = ws.Δw[row]
                end
            end
            if record_tangent
                copyto!(ws.last_Z_p[j], Z_mat)
            end

            # Accumulate gradient: ∇h/h += (∇_p t_j) / t_j
            @inbounds for c in 1:k
                grad[c] += Z_mat[1, c] * inv_t
            end

            # Adjoint solve ONCE per root: J_w^T * λ = e_1
            _ldiv_transpose_e1!(λ, lu_ws)

            # Build source-space tangent vectors v_c = ∂u/∂p_c ∈ ℂⁿ (b held fixed!)
            @inbounds for c in 1:k
                dt_c = Z_mat[1, c]
                for r in 1:k
                    v_mat[coord_idx[r], c] = (r == c ? 1.0 : 0.0) + dt_c * b[r]
                end
                for oi in 1:(M - 1)
                    v_mat[other_idx[oi], c] = Z_mat[1 + oi, c]
                end
            end

            # Exact 2nd-order Taylor coefficients t2(v_c) = 1/2 D²_{uu} F_src(u)[v_c, v_c]
            @inbounds for i in 1:n
                tx.data[1, i] = u_vec[i]
                tx.data[3, i] = 0.0
            end
            for c in 1:k
                @inbounds for i in 1:n
                    tx.data[2, i] = v_mat[i, c]
                end
                ModelKit.taylor!(t2_cols[c], Val(2), ws.src_interp, tx, nothing)
            end

            # Symmetric Hessian accumulation (guaranteed symmetric by construction!)
            for r in 1:k
                dt_r = Z_mat[1, r]
                for c in r:k
                    dt_c = Z_mat[1, c]
                    d2_dot = zero(ComplexF64)
                    if r == c
                        tc = t2_cols[r]
                        @inbounds for row in 1:M
                            d2_dot += λ[row] * (2.0 * tc[row])
                        end
                    else
                        @inbounds for i in 1:n
                            tx.data[2, i] = v_mat[i, r] + v_mat[i, c]
                        end
                        ModelKit.taylor!(t2_sum, Val(2), ws.src_interp, tx, nothing)
                        tr_v = t2_cols[r]
                        tc_v = t2_cols[c]
                        @inbounds for row in 1:M
                            d2_dot += λ[row] * (t2_sum[row] - tr_v[row] - tc_v[row])
                        end
                    end
                    # ∂²t_j/(∂p_r ∂p_c) = -λ^T D²F_src[v_r, v_c] = -d2_dot
                    h_rc = (-d2_dot) * inv_t - (dt_r * dt_c) * inv_t2
                    @inbounds begin
                        hess[r, c] += h_rc
                        if r != c
                            hess[c, r] += h_rc
                        end
                    end
                end
            end
        end
        ws.has_Z_p = record_tangent
        return grad, hess, roots_s, roots_t, true
    end

    # General (s, x) path: Breiding et al. Thm. 3.9 with SplitLU + zero-alloc scratch
    N = M
    row_off = N - k
    @inbounds for r in 1:k
        ws.q_buf[r] = p[r]
        ws.q_buf[k + r] = b[r]
    end
    q_buf = ws.q_buf
    J_w = ws.J_w
    R_vec = ws.R_vec
    q_den = ws.q_den
    Jq_den = ws.Jq_den

    for j in 1:C.deg
        z = states[j]
        sj = z[1]
        roots_s[j] = sj
        roots_t[j] = inv(sj)
        ModelKit.evaluate_and_jacobian!(ws.val_vec, J_w, ws.line_interp, z, q_buf)
        factorize!(lu_ws, J_w)
        LinearAlgebra.issuccess(lu_ws) || return grad, hess, roots_s, roots_t, false

        if !isnothing(ws.den_interp)
            ModelKit.evaluate_and_jacobian!(q_den, Jq_den, ws.den_interp, @view(z[2:N]), nothing)
        end

        # First-order solve: Z_b = J_z \ (-J_b G)  (and Z_p = s_j * Z_b)
        for c in 1:k
            fill!(rhs_col, 0.0)
            rhs_col[row_off + c] = isnothing(ws.den_interp) ? 1.0 : q_den[c]
            LinearAlgebra.ldiv!(ws.Δw, lu_ws, rhs_col)
            @inbounds for row in 1:N
                Z_mat[row, c] = ws.Δw[row]
            end
        end
        if record_tangent
            Zp_j = ws.last_Z_p[j]
            @inbounds for c in 1:k, row in 1:N
                Zp_j[row, c] = sj * Z_mat[row, c]
            end
        end

        @inbounds for r in 1:k
            grad[r] -= Z_mat[1, r]
        end

        _ldiv_transpose_e1!(λ, lu_ws)

        @inbounds for i in 1:N
            tx.data[1, i] = z[i]
            tx.data[3, i] = 0.0
        end
        for c in 1:k
            @inbounds for i in 1:N
                tx.data[2, i] = Z_mat[i, c]
            end
            ModelKit.taylor!(t2_cols[c], Val(2), ws.line_interp, tx, q_buf)
        end

        for r in 1:k
            for c in r:k
                if r == c
                    @inbounds for i in 1:N
                        R_vec[i] = 2.0 * sj * t2_cols[r][i]
                    end
                else
                    @inbounds for i in 1:N
                        tx.data[2, i] = Z_mat[i, r] + Z_mat[i, c]
                    end
                    ModelKit.taylor!(t2_sum, Val(2), ws.line_interp, tx, q_buf)
                    @inbounds for i in 1:N
                        R_vec[i] = sj * (t2_sum[i] - t2_cols[r][i] - t2_cols[c][i])
                    end
                end

                base_val = zero(ComplexF64)
                @inbounds for i in 1:N
                    base_val += λ[i] * R_vec[i]
                end

                extra_rc = zero(ComplexF64)
                if isnothing(ws.den_interp)
                    extra_rc += λ[row_off + c] * (-Z_mat[1, r])
                else
                    dot_br = zero(ComplexF64)
                    dot_pc = zero(ComplexF64)
                    @inbounds for t in 1:C.n
                        dot_br += Jq_den[r, t] * (sj * Z_mat[t + 1, c])
                        dot_pc += Jq_den[c, t] * Z_mat[t + 1, r]
                    end
                    extra_rc += λ[row_off + r] * (-dot_br)
                    extra_rc += λ[row_off + c] * (-q_den[c] * Z_mat[1, r] - sj * dot_pc)
                end
                @inbounds hess[r, c] += base_val + extra_rc

                if r != c
                    extra_cr = zero(ComplexF64)
                    if isnothing(ws.den_interp)
                        extra_cr += λ[row_off + r] * (-Z_mat[1, c])
                    else
                        dot_bc = zero(ComplexF64)
                        dot_pr = zero(ComplexF64)
                        @inbounds for t in 1:C.n
                            dot_bc += Jq_den[c, t] * (sj * Z_mat[t + 1, r])
                            dot_pr += Jq_den[r, t] * Z_mat[t + 1, c]
                        end
                        extra_cr += λ[row_off + c] * (-dot_bc)
                        extra_cr += λ[row_off + r] * (-q_den[r] * Z_mat[1, c] - sj * dot_pr)
                    end
                    @inbounds hess[c, r] += base_val + extra_cr
                end
            end
        end
    end
    ws.has_Z_p = record_tangent
    grad, hess, roots_s, roots_t, true
end

"""
    log_grad_hess(O::ImplicitHypersurfaceOracle, p; b=nothing, stepper=nothing, dd=false)

Compute exact `∇ log|h(p)| = ∇h(p)/h(p)` and `Hess(log|h(p)|) = J_p(∇h(p)/h(p))` from a
**single** line `{p + t b}` through `p` (Breiding et al. 2026, Theorem 3.9 & Algorithm 3).
"""
function log_grad_hess(O::ImplicitHypersurfaceOracle, p_in::AbstractVector;
        b = nothing, stepper::Union{Nothing,OracleStepper} = nothing,
        fixed_b::Bool = false, allow_fallback::Bool = true, dd::Bool = false, workers::Int = 1)
    p = ComplexF64.(p_in)
    k = O.ambient_dim
    length(p) == k || throw(DimensionMismatch("expected point of length $k"))
    states, b_used, ok = _resolve_oracle_states(O, p; b, stepper, fixed_b, allow_fallback, workers)
    if !ok
        return (; grad = fill(ComplexF64(NaN), k), hess = fill(ComplexF64(NaN), k, k),
            roots_s = ComplexF64[], roots_t = ComplexF64[], b = b_used,
            barrier_prod = ComplexF64(1.0), ok = false)
    end
    grad = zeros(ComplexF64, k)
    hess = zeros(ComplexF64, k, k)
    all_s = ComplexF64[]
    all_t = ComplexF64[]
    record_tangent = !isnothing(stepper) && isnothing(b)
    for (r, C) in enumerate(O.components)
        ws = isnothing(stepper) ? _component_workspace(C) : stepper.workspaces[r]
        gc, hc, sc, tc, cok = _component_grad_hess!(ws, C, states[r], p, b_used; dd, record_tangent)
        if !cok
            return (; grad = fill(ComplexF64(NaN), k), hess = fill(ComplexF64(NaN), k, k),
                roots_s = all_s, roots_t = all_t, b = b_used,
                barrier_prod = ComplexF64(1.0), ok = false)
        end
        grad .+= gc
        hess .+= hc
        append!(all_s, sc)
        append!(all_t, tc)
    end
    barrier_prod = ComplexF64(1.0)
    if !isnothing(O.barriers)
        bws = isnothing(stepper) ? _barrier_workspace(O.barriers) : stepper.barrier_ws
        br = _eval_barriers_grad_hess!(bws, O.barriers, p)
        if !br.ok
            return (; grad = fill(ComplexF64(NaN), k), hess = fill(ComplexF64(NaN), k, k),
                roots_s = all_s, roots_t = all_t, b = b_used,
                barrier_prod = ComplexF64(0.0), ok = false)
        end
        grad .+= br.grad
        hess .+= br.hess
        barrier_prod = br.prod_val
    end
    (; grad, hess, roots_s = all_s, roots_t = all_t, b = b_used, barrier_prod, ok = true)
end

"""
    routing_field(O::ImplicitHypersurfaceOracle, p, c, e; stepper=nothing, b=nothing, dd=false)

Evaluate the Morse routing vector field `Φ(p) = ∇h(p)/h(p) - 2e (p - c) / (1 + ‖p - c‖²)`
and its Jacobian `J_p Φ(p)` (Breiding et al. 2026, Corollary 3.11), along with `log_r`,
relative signed hypersurface value `h_rel = ∏(-t_j) ∏g(p)`, and `min_t = min_j |t_j|`.
"""
function routing_field(O::ImplicitHypersurfaceOracle, p_in::AbstractVector,
        c::Vector{Float64}, e::Int;
        stepper::Union{Nothing,OracleStepper} = nothing, b = nothing,
        fixed_b::Bool = false, allow_fallback::Bool = true, dd::Bool = false)
    p = ComplexF64.(p_in)
    k = O.ambient_dim
    gh = log_grad_hess(O, p; b, stepper, fixed_b, allow_fallback, dd)
    gh.ok || return (; Φ = fill(ComplexF64(NaN), k), JΦ = fill(ComplexF64(NaN), k, k),
        log_r = -Inf, h_rel = ComplexF64(0.0), min_t = 0.0, ok = false)
    diff = ComplexF64[p[i] - c[i] for i in 1:k]
    q_val = ComplexF64(1.0) + sum(d -> d * d, diff) # algebraic sum (p_i - c_i)^2 (holomorphic!)
    abs(q_val) > 1e-12 || return (; Φ = fill(ComplexF64(NaN), k), JΦ = fill(ComplexF64(NaN), k, k),
        log_r = -Inf, h_rel = ComplexF64(0.0), min_t = 0.0, ok = false)
    inv_q = inv(q_val)
    inv_q2 = inv_q * inv_q

    Φ = copy(gh.grad)
    JΦ = copy(gh.hess)
    c2e = 2.0 * e
    c4e = 4.0 * e
    @inbounds for i in 1:k
        Φ[i] -= c2e * diff[i] * inv_q
        JΦ[i, i] -= c2e * inv_q
        for j in 1:k
            JΦ[i, j] += c4e * diff[i] * diff[j] * inv_q2
        end
    end

    # Compute log r(p) = log|h(p)| - e log(1 + ||p - c||^2) (up to fixed constant log|C(b)|),
    # relative signed value h_rel = h(p)/C(b), and min_t = min_j |t_j|
    log_r = -e * log(abs(q_val))
    h_rel = gh.barrier_prod
    min_t = Inf
    @inbounds for tj in gh.roots_t
        at = abs(tj)
        log_r += log(at)
        h_rel *= (-tj)
        at < min_t && (min_t = at)
    end
    if !isnothing(O.barriers)
        log_r += log(abs(gh.barrier_prod))
    end
    (; Φ, JΦ, log_r, h_rel, min_t, ok = true)
end

##########################################################################
## 5. Finding Routing Points via Multi-Threaded Graph Monodromy
##########################################################################

"""One nondegenerate real critical point (routing point) of the Morse routing function `r(p)`."""
struct RoutingPoint
    point::Vector{Float64}
    index::Int                       # number of positive eigenvalues of Hess(log r) (0 = local max)
    eigenvalues::Vector{Float64}
    eigenvectors::Matrix{Float64}
    log_r::Float64
    residual::Float64
end

function Base.show(io::IO, rp::RoutingPoint)
    print(io, "RoutingPoint(index=", rp.index, ", log_r=", round(rp.log_r; sigdigits = 4),
        ", p=", round.(rp.point; sigdigits = 4), ")")
end

# Cached complex critical point at a monodromy node, storing its line states for
# zero-fallback O(1) stepper initialization!
struct _CachedNodeSolution
    p::Vector{ComplexF64}
    states::Vector{Vector{Vector{ComplexF64}}}
    b::Vector{ComplexF64}
end

# Adaptive Davidenko predictor-corrector tracking
#   Φ(p(τ)) - η(τ) = 0,  η(τ) = (1 - τ) η0 + τ η1 + 4τ(1-τ) w_mid + 4τ(1-τ)(1-2τ) w_odd   (τ: 0 -> 1)
# Note: the odd cubic term `4τ(1-τ)(1-2τ) w_odd` gives every large-scale edge genuine O(|w|²)
# complex loop area (instead of a collapsed out-and-back hairpin), while preserving exact
# curve reversibility under `(η0, η1, w_mid, w_odd) -> (η1, η0, w_mid, -w_odd)`!
function _track_routing_path(O::ImplicitHypersurfaceOracle, stepper::OracleStepper,
        c::Vector{Float64}, e::Int, p_start::Vector{ComplexF64},
        η0::Vector{ComplexF64}, η1::Vector{ComplexF64};
        w_mid::Union{Nothing,Vector{ComplexF64}} = nothing,
        w_odd::Union{Nothing,Vector{ComplexF64}} = nothing,
        max_steps::Int = 800, track_tol::Float64 = 1e-7, polish_tol::Float64 = 1e-11,
        return_diverged::Bool = false)
    k = O.ambient_dim
    δη = η1 .- η0
    has_w = !isnothing(w_mid)
    has_odd = !isnothing(w_odd)
    t = 0.0
    h = 0.1
    h_min = 1e-8
    h_max = 0.25
    p = copy(p_start)

    @inline function eval_η(τ::Float64)
        if has_w && has_odd
            s4 = 4.0 * τ * (1.0 - τ)
            so = s4 * (1.0 - 2.0 * τ)
            ComplexF64[η0[i] + τ * δη[i] + s4 * w_mid[i] + so * w_odd[i] for i in 1:k]
        elseif has_w
            s4 = 4.0 * τ * (1.0 - τ)
            ComplexF64[η0[i] + τ * δη[i] + s4 * w_mid[i] for i in 1:k]
        else
            ComplexF64[η0[i] + τ * δη[i] for i in 1:k]
        end
    end
    @inline function eval_dη(τ::Float64)
        if has_w && has_odd
            s4 = 4.0 * (1.0 - 2.0 * τ)
            so = 4.0 * (1.0 - 6.0 * τ + 6.0 * τ * τ)
            ComplexF64[δη[i] + s4 * w_mid[i] + so * w_odd[i] for i in 1:k]
        elseif has_w
            s4 = 4.0 * (1.0 - 2.0 * τ)
            ComplexF64[δη[i] + s4 * w_mid[i] for i in 1:k]
        else
            δη
        end
    end

    rf = routing_field(O, p, c, e; stepper)
    rf.ok || return nothing

    has_prev = false
    t_prev = 0.0
    p_prev = copy(p)
    dp_prev = zeros(ComplexF64, k)
    dp1 = Vector{ComplexF64}(undef, k)
    dp2 = Vector{ComplexF64}(undef, k)
    Δ_buf = Vector{ComplexF64}(undef, k)
    lu_k = stepper.lu_k

    for _ in 1:max_steps
        t >= 1.0 - 1e-14 && break
        h = min(h, 1.0 - t)
        t_next = t + h
        η_next = eval_η(t_next)
        dη_cur = eval_dη(t)
        allow_fb = h < 2e-3

        # Save stepper snapshot at the accepted point `p` so any rejection rolls back cleanly!
        snap = _save_stepper_snapshot(stepper)

        if !_solve_k!(dp1, lu_k, rf.JΦ, dη_cur)
            h *= 0.5
            h < h_min && return nothing
            continue
        end

        # Predictor: Cubic Hermite from previous accepted step (O(h⁴), 0 extra evals!)
        # or RK2 midpoint on step 1 / right after a large shrink.
        p_pred = if has_prev && (t - t_prev) > 1e-12
            h_old = t - t_prev
            ξ = h / h_old
            ξ2 = ξ * ξ
            ξ3 = ξ2 * ξ
            if ξ <= 1.5
                ComplexF64[
                    p[i] + ξ * (h_old * dp1[i]) +
                    ξ2 * (3.0 * (p_prev[i] - p[i]) + h_old * (dp_prev[i] + 2.0 * dp1[i])) +
                    ξ3 * (2.0 * (p_prev[i] - p[i]) + h_old * (dp_prev[i] + dp1[i]))
                    for i in 1:k
                ]
            else
                p .+ h .* dp1
            end
        else
            p_mid = p .+ (0.5 * h) .* dp1
            rf_mid = routing_field(O, p_mid, c, e; stepper, allow_fallback = allow_fb)
            if rf_mid.ok && _solve_k!(dp2, lu_k, rf_mid.JΦ, eval_dη(t + 0.5 * h))
                p .+ h .* dp2
            else
                _restore_stepper_snapshot!(stepper, snap)
                p .+ h .* dp1
            end
        end

        # Newton corrector at t_next (fast pure-Newton on trial steps; homotopy fallback only when h < 2e-3)
        p_try = copy(p_pred)
        accepted = false
        rf_try = rf
        n_iters = 0
        η_norm = max(1.0, LinearAlgebra.norm(η_next, Inf))
        for it in 1:5
            n_iters = it
            rf_try = routing_field(O, p_try, c, e; stepper, allow_fallback = allow_fb)
            rf_try.ok || break
            res_vec = rf_try.Φ .- η_next
            scale = max(1.0, LinearAlgebra.norm(p_try, Inf))
            if LinearAlgebra.norm(res_vec, Inf) <= track_tol * η_norm
                accepted = true
                break
            end
            _solve_k!(Δ_buf, lu_k, rf_try.JΦ, res_vec) || break
            p_try .-= Δ_buf
            if LinearAlgebra.norm(Δ_buf, Inf) <= track_tol * scale
                rf_try = routing_field(O, p_try, c, e; stepper, allow_fallback = allow_fb)
                if rf_try.ok && LinearAlgebra.norm(rf_try.Φ .- η_next, Inf) <= 20.0 * track_tol * η_norm
                    accepted = true
                end
                break
            end
        end

        if accepted
            p_inf = LinearAlgebra.norm(p_try, Inf)
            # Cleanly detect branches diverging to infinity (e.g. as η -> 0 where Φ(p) = O(1/||p||))
            # WITHOUT shrinking h down to h_min and burning homotopy fallbacks!
            if p_inf >= 1e7 || (return_diverged && t_next > 0.7 && p_inf > 5e4)
                return return_diverged ? :diverged : nothing
            end
            t_prev = t
            copyto!(p_prev, p)
            copyto!(dp_prev, dp1)
            has_prev = true
            p = p_try
            rf = rf_try
            t = t_next
            if n_iters <= 2
                h = min(h_max, 1.5 * h)
            elseif n_iters >= 4
                h = max(h_min, 0.7 * h)
            end
        else
            _restore_stepper_snapshot!(stepper, snap)
            has_prev = false
            h *= 0.4
            h < h_min && return nothing
        end
    end

    t >= 1.0 - 1e-12 || return nothing
    # Final polish at η1
    η1_norm = max(1.0, LinearAlgebra.norm(η1, Inf))
    for _ in 1:5
        rf = routing_field(O, p, c, e; stepper)
        rf.ok || return nothing
        res_vec = rf.Φ .- η1
        LinearAlgebra.norm(res_vec, Inf) <= polish_tol * η1_norm && break
        _solve_k!(Δ_buf, lu_k, rf.JΦ, res_vec) || return nothing
        p .-= Δ_buf
    end
    rf = routing_field(O, p, c, e; stepper)
    if rf.ok && LinearAlgebra.norm(rf.Φ .- η1, Inf) <= 1e-7 * max(η1_norm, 1e-4 * LinearAlgebra.norm(rf.JΦ, Inf))
        return (; p, states = _copy_states(stepper.states), b = copy(stepper.b_cur))
    end
    nothing
end

@inline function _find_complex_match(pts::Vector{Vector{ComplexF64}}, q::Vector{ComplexF64}, dedup_tol::Float64)
    q_sc = max(1.0, LinearAlgebra.norm(q, Inf))
    @inbounds for i in eachindex(pts)
        pi = pts[i]
        tol = dedup_tol * max(q_sc, LinearAlgebra.norm(pi, Inf))
        if LinearAlgebra.norm(q - pi, Inf) <= tol
            return i
        end
    end
    0
end

@inline function _find_cached_match(sols::Vector{_CachedNodeSolution}, q::Vector{ComplexF64}, dedup_tol::Float64)
    q_sc = max(1.0, LinearAlgebra.norm(q, Inf))
    @inbounds for i in eachindex(sols)
        pi = sols[i].p
        tol = dedup_tol * max(q_sc, LinearAlgebra.norm(pi, Inf))
        if LinearAlgebra.norm(q - pi, Inf) <= tol
            return i
        end
    end
    0
end

# Execute a batch of independent jobs across `nworkers` threads using pre-built thread-local steppers.
function _run_parallel_jobs(f, n_jobs::Int, steppers::Vector{OracleStepper})
    n_jobs == 0 && return Any[]
    nw = min(length(steppers), n_jobs)
    results = Vector{Any}(undef, n_jobs)
    with_single_blas_thread() do
        if nw <= 1
            st1 = steppers[1]
            for idx in 1:n_jobs
                results[idx] = f(idx, st1)
            end
        else
            next_idx = Threads.Atomic{Int}(1)
            Threads.@sync for w in 1:nw
                let st_w = steppers[w]
                    Threads.@spawn :default begin
                        while true
                            idx = Threads.atomic_add!(next_idx, 1)
                            idx > n_jobs && break
                            results[idx] = f(idx, st_w)
                        end
                    end
                end
            end
        end
    end
    results
end

"""
    routing_points(O::ImplicitHypersurfaceOracle; c=nothing, e=nothing, seed=0,
        workers=Threads.nthreads(), progress=:auto, max_time=Inf, ...)

Compute all real critical points (routing points) `Z(r) = {p ∈ ℝᵏ \\ H : Φ(p) = 0}`
of the Morse routing function `r(p) = |h(p)| / (1 + ‖p - c‖²)^e` (Breiding et al. 2026,
Algorithm 4 Step 3) via multi-threaded 2-node curved-edge graph monodromy on
`Φ(p) - η = 0` powered by tangent-predicted `OracleStepper`s.
"""
function routing_points(O::ImplicitHypersurfaceOracle;
        c::Union{Nothing,AbstractVector{<:Real}} = nothing,
        e::Union{Nothing,Int} = nothing,
        seed::Integer = 0,
        max_loops_no_progress::Int = 6,
        max_loops::Int = 80,
        max_points::Int = 2_000,
        max_time::Real = Inf,
        seed_harvest::Union{Nothing,Int} = nothing,
        real_tol::Float64 = 1e-6,
        dedup_tol::Float64 = 1e-5,
        workers::Int = Threads.nthreads(),
        progress = :auto,
        extra_seeds::AbstractVector{<:AbstractVector} = Vector{ComplexF64}[])
    nw = max(1, workers)
    meta = (; ambient_dim = O.ambient_dim, degree = O.total_degree,
        components = length(O.components), workers = nw)
    _with_progress(progress, :routing_points, meta, seed; mode = :complement) do
        _routing_points_impl(O; c, e, seed, max_loops_no_progress, max_loops,
            max_points, max_time = Float64(max_time), seed_harvest, real_tol,
            dedup_tol, workers = nw, extra_seeds)
    end
end

Base.@nospecializeinfer @noinline function _routing_points_impl(O::ImplicitHypersurfaceOracle;
        @nospecialize(c::Union{Nothing,AbstractVector{<:Real}}),
        @nospecialize(e::Union{Nothing,Int}),
        seed::Integer,
        max_loops_no_progress::Int,
        max_loops::Int,
        max_points::Int,
        max_time::Float64,
        @nospecialize(seed_harvest::Union{Nothing,Int}),
        real_tol::Float64,
        dedup_tol::Float64,
        workers::Int,
        @nospecialize(extra_seeds::AbstractVector{<:AbstractVector}))
    t_start = time()
    k = O.ambient_dim
    rng = Random.Xoshiro(seed)
    c_vec = isnothing(c) ? Float64[0.13 * i + 0.37 * randn(rng) for i in 1:k] : Float64.(c)
    length(c_vec) == k || throw(DimensionMismatch("center c must have length $k"))
    e_val = isnothing(e) ? (div(O.total_degree, 2) + 1) : e
    2 * e_val > O.total_degree || throw(ArgumentError(
        "routing exponent e=$e_val must satisfy 2e > total_degree ($(O.total_degree))"))

    # Create independent thread-local steppers (RNG sequence independent of `workers`!)
    stepper_seed_base = rand(rng, UInt64)
    steppers = OracleStepper[
        oracle_stepper(O; seed = xor(stepper_seed_base, UInt64(w) * 0x9e3779b97f4a7c15))
        for w in 1:workers
    ]
    st0 = steppers[1]

    # Pick generic complex seed p0 ∉ H ∪ V(q) with moderate well-conditioned |Φ(p0)| ∈ (0.15, 2.0)
    # so small monodromy loops weave tightly around η = 0 while large loops sweep narrow slivers!
    p0 = zeros(ComplexF64, k)
    η0 = zeros(ComplexF64, k)
    states0 = Vector{Vector{ComplexF64}}[]
    b0 = copy(O.default_b)
    found_seed = false
    for pass in 1:2
        lo_nrm = pass == 1 ? 0.15 : 1e-4
        hi_nrm = pass == 1 ? 2.0 : 1e4
        n_tries = pass == 1 ? 64 : 48
        for tr in 1:n_tries
            rad = pass == 1 ? (1.2 + 2.5 * rand(rng)) : (0.6 + 1.2 * rand(rng))
            cand = ComplexF64[c_vec[i] + rad * cis(2 * Base.pi * rand(rng)) for i in 1:k]
            rf0 = routing_field(O, cand, c_vec, e_val; stepper = st0)
            if rf0.ok && all(isfinite, rf0.Φ)
                nrm = LinearAlgebra.norm(rf0.Φ, Inf)
                if lo_nrm < nrm < hi_nrm
                    p0 = cand
                    η0 = rf0.Φ
                    states0 = _copy_states(st0.states)
                    b0 = copy(st0.b_cur)
                    found_seed = true
                    break
                end
            end
        end
        found_seed && break
    end
    found_seed || throw(ArgumentError("failed to find a generic seed point off H"))

    η_scale = clamp(LinearAlgebra.norm(η0, Inf), 0.5, 2.0)
    # Position η1 on the opposite side of η = 0 from η0 so small curved edges weave cleanly around η = 0!
    η1 = (-0.5 .* η0) .+ (0.8 * η_scale) .* randn(rng, ComplexF64, k)

    S0 = _CachedNodeSolution[_CachedNodeSolution(p0, states0, b0)]
    S1 = _CachedNodeSolution[]
    tracked_paths = 0

    # Stage 1: Parallel multi-radius seed harvesting around origin, c_vec, and their midpoint!
    n_harvest = isnothing(seed_harvest) ? clamp(4 * O.total_degree, 16, 48) : seed_harvest
    c_scale = max(1.0, LinearAlgebra.norm(c_vec, Inf))
    harvest_radii = (0.12, 0.35, 0.9, 2.2, 5.5, 14.0)
    mid_pt = 0.5 .* c_vec
    harvest_cands = Vector{Vector{ComplexF64}}(undef, n_harvest)
    for h_idx in 1:n_harvest
        rad = harvest_radii[mod1(h_idx, length(harvest_radii))]
        m3 = mod(h_idx, 3)
        base_pt = m3 == 1 ? zeros(Float64, k) : (m3 == 2 ? c_vec : mid_pt)
        r_eff = m3 == 1 ? rad : rad * (0.5 + 0.5 * min(c_scale, 3.0))
        harvest_cands[h_idx] = ComplexF64[
            base_pt[i] + r_eff * (0.6 + 0.8 * rand(rng)) * cis(2 * Base.pi * rand(rng)) for i in 1:k
        ]
    end

    _progress(:complement_batch; stage = :seed_harvest, done = 0, total = n_harvest, found = length(S0))
    done_h = Threads.Atomic{Int}(0)
    obs = _observer()
    harvest_res = _run_parallel_jobs(n_harvest, steppers) do idx, st
        cand = harvest_cands[idx]
        rf_c = routing_field(O, cand, c_vec, e_val; stepper = st)
        res = if rf_c.ok && all(isfinite, rf_c.Φ) && LinearAlgebra.norm(rf_c.Φ, Inf) < 1e3
            _track_routing_path(O, st, c_vec, e_val, cand, rf_c.Φ, η0)
        else
            nothing
        end
        d = Threads.atomic_add!(done_h, 1) + 1
        !isnothing(obs) && d < n_harvest && _emit_progress(obs, :complement_batch;
            stage = :seed_harvest, done = d, total = n_harvest, found = length(S0))
        res
    end
    for res in harvest_res
        isnothing(res) && continue
        tracked_paths += 1
        if _find_cached_match(S0, res.p, dedup_tol) == 0
            push!(S0, _CachedNodeSolution(res.p, res.states, res.b))
        end
    end
    _progress(:complement_batch; stage = :seed_harvest, done = n_harvest, total = n_harvest, found = length(S0))

    # Stage 2: Parallel 2-node cubic-loop graph monodromy between η0 and η1!
    # Each edge e is a fat smooth complex loop:
    #   η_e(τ) = (1-τ)η0 + τ η1 + 4τ(1-τ) w_mid + 4τ(1-τ)(1-2τ) w_odd
    # Reversing τ -> 1-τ maps (w_mid, w_odd) -> (w_mid, -w_odd), preserving exact
    # bijection tables `fwd[e]` (S0_idx -> S1_idx) and `bwd[e]` (S1_idx -> S0_idx)!
    edge_w = Vector{ComplexF64}[]
    edge_wo = Vector{ComplexF64}[]
    fwd = Vector{Int}[] # fwd[e][i0] = i1 (0 = untracked, -1 = failed)
    bwd = Vector{Int}[] # bwd[e][i1] = i0 (0 = untracked, -1 = failed)

    # Log-uniform multi-scale edge schedule spanning ~3.5 orders of magnitude in η-space:
    # - Small scales (0.2, 1.0) encircle far-field / near-infinity branch points (small ||JΦ||)
    # - Medium scales (5.0, 25.0) mix generic interior sheets
    # - Large scales (120.0, 600.0) encircle branch points of tight slivers / cusps (||JΦ|| ~ 10^4)!
    # Length 6 ensures every `max_loops_no_progress = 6` window sweeps ALL scales before stopping.
    scales = (0.2, 1.0, 5.0, 25.0, 120.0, 600.0)
    no_prog = 0
    loops = 0
    max_active_edges = 10 # reuse recent multi-scale edges for backward/forward discovery waves

    @inline function total_stepper_counts()
        nh = 0; hf = 0
        for st in steppers
            nh += st.newton_hits
            hf += st.homotopy_fallbacks
        end
        nh, hf
    end

    @inline function ensure_edge_tables!()
        n0 = length(S0)
        n1 = length(S1)
        for e_id in eachindex(fwd)
            while length(fwd[e_id]) < n0
                push!(fwd[e_id], 0)
            end
            while length(bwd[e_id]) < n1
                push!(bwd[e_id], 0)
            end
        end
    end

    function run_edge_wave!(jobs::Vector{Tuple{Int,Int,Bool}})
        isempty(jobs) && return 0, 0
        n_jobs = length(jobs)
        # Snapshot inputs before parallel launch
        job_inputs = Vector{Tuple{Int,Int,Bool,_CachedNodeSolution,Vector{ComplexF64},Vector{ComplexF64}}}(undef, n_jobs)
        for (ji, (e_id, s_idx, is_fwd)) in enumerate(jobs)
            sol = is_fwd ? S0[s_idx] : S1[s_idx]
            job_inputs[ji] = (e_id, s_idx, is_fwd, sol, edge_w[e_id], edge_wo[e_id])
        end

        done_w = Threads.Atomic{Int}(0)
        n0_snap = length(S0); n1_snap = length(S1)
        paths_base = tracked_paths
        live_wave = !isnothing(obs) && n_jobs >= 24

        res_list = _run_parallel_jobs(n_jobs, steppers) do ji, st
            _, _, is_fwd, sol, w_e, wo_e = job_inputs[ji]
            _load_stepper_state!(st, sol.p, sol.states, sol.b)
            res = if is_fwd
                _track_routing_path(O, st, c_vec, e_val, sol.p, η0, η1; w_mid = w_e, w_odd = wo_e)
            else
                _track_routing_path(O, st, c_vec, e_val, sol.p, η1, η0; w_mid = w_e, w_odd = -wo_e)
            end
            if live_wave
                d = Threads.atomic_add!(done_w, 1) + 1
                if d < n_jobs
                    _emit_progress(obs, :complement_wave; loops, n0 = n0_snap, n1 = n1_snap,
                        wave_done = d, wave_total = n_jobs, paths = paths_base + d,
                        stagnant = no_prog, limit = max_loops_no_progress)
                end
            end
            res
        end

        tracked_paths += length(jobs)
        added_total = 0
        succeeded = 0
        for (ji, res) in enumerate(res_list)
            e_id, s_idx, is_fwd = jobs[ji]
            if isnothing(res)
                if is_fwd
                    fwd[e_id][s_idx] == 0 && (fwd[e_id][s_idx] = -1)
                else
                    bwd[e_id][s_idx] == 0 && (bwd[e_id][s_idx] = -1)
                end
                continue
            end
            succeeded += 1
            if is_fwd
                j1 = _find_cached_match(S1, res.p, dedup_tol)
                if j1 == 0
                    if length(S1) < max_points
                        push!(S1, _CachedNodeSolution(res.p, res.states, res.b))
                        j1 = length(S1)
                        ensure_edge_tables!()
                        added_total += 1
                    else
                        continue
                    end
                end
                fwd[e_id][s_idx] = j1
                bwd[e_id][j1] == 0 && (bwd[e_id][j1] = s_idx)
            else
                j0 = _find_cached_match(S0, res.p, dedup_tol)
                if j0 == 0
                    if length(S0) < max_points
                        push!(S0, _CachedNodeSolution(res.p, res.states, res.b))
                        j0 = length(S0)
                        ensure_edge_tables!()
                        added_total += 1
                    else
                        continue
                    end
                end
                bwd[e_id][s_idx] = j0
                fwd[e_id][j0] == 0 && (fwd[e_id][j0] = s_idx)
            end
        end
        added_total, succeeded
    end

    while no_prog < max_loops_no_progress && loops < max_loops &&
            max(length(S0), length(S1)) < max_points && (time() - t_start) < max_time
        loops += 1
        sc = scales[mod1(loops, length(scales))]
        # Alternate edge curves sweeping around origin η = 0 (odd) and around midpoint of η0, η1 (even)
        w_shift = isodd(loops) ? (-0.5 .* (η0 .+ η1)) : zeros(ComplexF64, k)
        w_new = w_shift .+ (η_scale * sc) .* randn(rng, ComplexF64, k)
        wo_new = (η_scale * sc) .* randn(rng, ComplexF64, k)
        push!(edge_w, w_new)
        push!(edge_wo, wo_new)
        push!(fwd, zeros(Int, length(S0)))
        push!(bwd, zeros(Int, length(S1)))
        e_new = length(edge_w)

        n0_before = length(S0)
        n1_before = length(S1)
        round_succ = 0

        # Wave A: Track all untracked S0 forward along the new edge e_new -> S1
        jobs_f = Tuple{Int,Int,Bool}[(e_new, i0, true) for i0 in 1:length(S0) if fwd[e_new][i0] == 0]
        _, sA = run_edge_wave!(jobs_f)
        round_succ += sA

        # Wave B: Propagate any untracked S1 backward along recent edges (and any newly added S0 forward!)
        # up to 3 sub-waves per added edge (exact Duff et al. graph monodromy amplification!)
        if e_new >= 2
            recent_start = max(1, e_new - max_active_edges + 1)
            for _ in 1:3
                (time() - t_start) >= max_time && break
                max(length(S0), length(S1)) >= max_points && break

                # Pick up to 1 untracked backward edge per S1 point (round-robin across recent edges)
                jobs_b = Tuple{Int,Int,Bool}[]
                for i1 in 1:length(S1)
                    for e_id in e_new:-1:recent_start
                        if bwd[e_id][i1] == 0
                            push!(jobs_b, (e_id, i1, false))
                            break
                        end
                    end
                end
                added_b, sB = run_edge_wave!(jobs_b)
                round_succ += sB

                # Propagate newly discovered S0 points forward along recent edges
                jobs_f2 = Tuple{Int,Int,Bool}[]
                for i0 in 1:length(S0)
                    for e_id in e_new:-1:recent_start
                        if fwd[e_id][i0] == 0
                            push!(jobs_f2, (e_id, i0, true))
                            break
                        end
                    end
                end
                added_f, sF = run_edge_wave!(jobs_f2)
                round_succ += sF

                (added_b + added_f) == 0 && break
            end
        end

        gained = (length(S0) - n0_before) + (length(S1) - n1_before)
        if gained > 0
            no_prog = 0
        elseif e_new >= 2 && (round_succ > 0 || loops >= 10)
            no_prog += 1
        end

        nh, hf = total_stepper_counts()
        _progress(:complement_monodromy; loops, n0 = length(S0), n1 = length(S1),
            paths = tracked_paths, stagnant = no_prog, limit = max_loops_no_progress,
            newton_hits = nh, fallbacks = hf)
    end

    # Stage 3: Parallel target tracking from best node -> η = 0!
    # Also include any point in the secondary node that never got matched into the primary node.
    η_zero = zeros(ComplexF64, k)
    primary_is_0 = length(S0) >= length(S1)
    target_jobs = Tuple{_CachedNodeSolution,Vector{ComplexF64}}[]
    if primary_is_0
        for sol in S0
            push!(target_jobs, (sol, η0))
        end
        # Check for any S1 point with no known S0 partner across all edges
        for i1 in eachindex(S1)
            if !any(e_id -> bwd[e_id][i1] > 0, eachindex(bwd))
                push!(target_jobs, (S1[i1], η1))
            end
        end
    else
        for sol in S1
            push!(target_jobs, (sol, η1))
        end
        for i0 in eachindex(S0)
            if !any(e_id -> fwd[e_id][i0] > 0, eachindex(fwd))
                push!(target_jobs, (S0[i0], η0))
            end
        end
    end

    n_target = length(target_jobs)
    detour_seeds = [rand(rng, UInt64) for _ in 1:n_target]
    _progress(:complement_batch; stage = :target_tracking, done = 0, total = n_target, found = 0)
    done_t = Threads.Atomic{Int}(0)
    found_t = Threads.Atomic{Int}(0)

    target_res = _run_parallel_jobs(n_target, steppers) do idx, st
        sol, η_src = target_jobs[idx]
        _load_stepper_state!(st, sol.p, sol.states, sol.b)
        res = _track_routing_path(O, st, c_vec, e_val, sol.p, η_src, η_zero; return_diverged = true)
        local_paths = 1
        if isnothing(res)
            # Only retry genuine tracking failures (NOT branches that cleanly diverged to ∞!)
            rng_d = Random.Xoshiro(detour_seeds[idx])
            det_scales = (0.3, 0.8, 1.8, 3.5)
            for ds in det_scales
                _load_stepper_state!(st, sol.p, sol.states, sol.b)
                w_det = (η_scale * ds) .* randn(rng_d, ComplexF64, k)
                res = _track_routing_path(O, st, c_vec, e_val, sol.p, η_src, η_zero;
                    w_mid = w_det, return_diverged = true)
                local_paths += 1
                (res isa NamedTuple || res === :diverged) && break
            end
        end
        ok_res = res isa NamedTuple ? res : nothing
        d = Threads.atomic_add!(done_t, 1) + 1
        f = !isnothing(ok_res) ? (Threads.atomic_add!(found_t, 1) + 1) : found_t[]
        !isnothing(obs) && d < n_target && _emit_progress(obs, :complement_batch;
            stage = :target_tracking, done = d, total = n_target, found = f)
        (ok_res, local_paths)
    end

    complex_crit = Vector{ComplexF64}[]
    for (res, lp) in target_res
        tracked_paths += lp
        isnothing(res) && continue
        if _find_complex_match(complex_crit, res.p, dedup_tol) == 0
            push!(complex_crit, res.p)
        end
    end

    # Conjugate-pair recovery check: since h ∈ ℝ[p] and c ∈ ℝᵏ, Φ(conj(p)) = conj(Φ(p))!
    # Polish any missing complex conjugate twin to keep complex_crit complete.
    conj_missing = Vector{ComplexF64}[]
    for pc in complex_crit
        p_sc = max(1.0, LinearAlgebra.norm(pc, Inf))
        maximum(z -> abs(imag(z)), pc) > real_tol * p_sc || continue
        pc_bar = conj.(pc)
        if _find_complex_match(complex_crit, pc_bar, dedup_tol) == 0
            push!(conj_missing, pc_bar)
        end
    end
    for pc_bar in conj_missing
        rf_b = routing_field(O, pc_bar, c_vec, e_val; stepper = st0)
        if rf_b.ok && LinearAlgebra.norm(rf_b.Φ, Inf) <= 1e-6 * max(1.0, 1e-4 * LinearAlgebra.norm(rf_b.JΦ, Inf))
            _find_complex_match(complex_crit, pc_bar, dedup_tol) == 0 && push!(complex_crit, pc_bar)
        end
    end

    # Optionally include extra user seeds polished to Φ(p) = 0
    for ps in extra_seeds
        rf_e = routing_field(O, ps, c_vec, e_val; stepper = st0)
        rf_e.ok || continue
        res_e = _track_routing_path(O, st0, c_vec, e_val, ComplexF64.(ps), rf_e.Φ, η_zero)
        isnothing(res_e) && continue
        _find_complex_match(complex_crit, res_e.p, dedup_tol) == 0 && push!(complex_crit, res_e.p)
    end
    _progress(:complement_batch; stage = :target_tracking, done = n_target, total = n_target,
        found = length(complex_crit))

    # Stage 4: Parallel real Newton polishing at fixed consistent `b_ref`!
    b_ref = copy(O.default_b)
    real_cands = Vector{Float64}[]
    for pc in complex_crit
        p_sc = max(1.0, LinearAlgebra.norm(pc, Inf))
        maximum(z -> abs(imag(z)), pc) <= real_tol * p_sc || continue
        push!(real_cands, Float64.(real.(pc)))
    end

    # Reset all steppers to `b_ref` for consistent `log_r` evaluation
    for st in steppers
        st.p_cur = nothing
        copyto!(st.b_cur, b_ref)
        for ws in st.workspaces
            ws.has_Z_p = false
        end
    end

    n_rc = length(real_cands)
    _progress(:complement_batch; stage = :real_polishing, done = 0, total = n_rc, found = 0)
    done_p = Threads.Atomic{Int}(0)
    pol_res = _run_parallel_jobs(n_rc, steppers) do idx, st
        pr = copy(real_cands[idx])
        ok_pol = true
        rf_r = routing_field(O, ComplexF64.(pr), c_vec, e_val; stepper = st, fixed_b = true)
        H_c = Matrix{ComplexF64}(undef, k, k)
        res_c = Vector{ComplexF64}(undef, k)
        Δ_c = Vector{ComplexF64}(undef, k)
        for _ in 1:10
            if !rf_r.ok
                ok_pol = false
                break
            end
            @inbounds for i in 1:k
                res_c[i] = ComplexF64(real(rf_r.Φ[i]), 0.0)
            end
            LinearAlgebra.norm(res_c, Inf) <= 1e-12 && break
            @inbounds for j in 1:k, i in 1:k
                H_c[i, j] = ComplexF64(real(rf_r.JΦ[i, j]), 0.0)
            end
            if !_solve_k!(Δ_c, st.lu_k, H_c, res_c)
                ok_pol = false
                break
            end
            Δ = Float64.(real.(Δ_c))
            # Damped step if huge jump near cusp
            nΔ = LinearAlgebra.norm(Δ, Inf)
            if nΔ > 0.5 * max(1.0, LinearAlgebra.norm(pr, Inf))
                Δ .*= (0.5 * max(1.0, LinearAlgebra.norm(pr, Inf))) / nΔ
            end
            pr .-= Δ
            rf_r = routing_field(O, ComplexF64.(pr), c_vec, e_val; stepper = st, fixed_b = true)
        end
        d = Threads.atomic_add!(done_p, 1) + 1
        !isnothing(obs) && d < n_rc && _emit_progress(obs, :complement_batch;
            stage = :real_polishing, done = d, total = n_rc, found = d)
        ok_pol && rf_r.ok || return nothing
        res_norm = LinearAlgebra.norm(rf_r.Φ, Inf)
        j_scale = max(1.0, 1e-4 * LinearAlgebra.norm(rf_r.JΦ, Inf))
        res_norm <= 1e-6 * j_scale || return nothing
        H_real = Float64.(real.(rf_r.JΦ))
        (; pr, H_real, log_r = rf_r.log_r, res_norm)
    end

    # Compute symmetric eigendecompositions serially on main thread (avoids LAPACK/OpenBLAS thread races!)
    real_rps = RoutingPoint[]
    for item in pol_res
        isnothing(item) && continue
        pr = item.pr
        if any(q -> LinearAlgebra.norm(q.point - pr, Inf) <= dedup_tol * max(1.0, LinearAlgebra.norm(pr, Inf)), real_rps)
            continue
        end
        H_sym = LinearAlgebra.Symmetric(0.5 .* (item.H_real .+ transpose(item.H_real)))
        eig = LinearAlgebra.eigen(H_sym)
        # Breiding et al. Def. 2.1: index = number of POSITIVE eigenvalues of Hess(log r)
        morse_idx = count(λ -> λ > 1e-9, eig.values)
        push!(real_rps, RoutingPoint(pr, morse_idx, collect(Float64, eig.values),
            Matrix{Float64}(eig.vectors), item.log_r, item.res_norm))
    end
    _progress(:complement_batch; stage = :real_polishing, done = n_rc, total = n_rc, found = length(real_rps))

    nh, hf = total_stepper_counts()
    (; routing_points = real_rps, complex_critical_points = complex_crit,
        c = c_vec, e = e_val, b_ref, loops, tracked_paths,
        newton_hits = nh, homotopy_fallbacks = hf)
end

##########################################################################
## 6. Wall-Safe Parallel Ascending Gradient Flow & Complements (Alg. 1 & 4)
##########################################################################

"""
    HypersurfaceComplement

Topological region decomposition of `ℝᵏ \\ H` computed via Morse routing points
and ascending gradient flow (Breiding et al. 2026, Algorithms 1 & 4).
Supports `nregions`, `region_samples`, `region_membership`, and `euler_characteristic`.
"""
struct HypersurfaceComplement
    oracle::ImplicitHypersurfaceOracle
    c::Vector{Float64}
    e::Int
    b_ref::Vector{ComplexF64}
    routing_points::Vector{RoutingPoint}
    edges::Vector{Tuple{Int,Int}}
    regions::Vector{Vector{Int}}     # indices into routing_points per connected component
    samples::Vector{Vector{Float64}} # one real sample (highest index-0 max) per region
    euler_characteristics::Vector{Int}
    stats::NamedTuple
end

nregions(C::HypersurfaceComplement) = length(C.regions)
region_samples(C::HypersurfaceComplement) = C.samples
euler_characteristic(C::HypersurfaceComplement, i::Int) = C.euler_characteristics[i]
euler_characteristic(C::HypersurfaceComplement) = C.euler_characteristics

function Base.show(io::IO, C::HypersurfaceComplement)
    print(io, "HypersurfaceComplement(ambient_dim=", C.oracle.ambient_dim,
        ", regions=", nregions(C),
        ", routing_points=", length(C.routing_points),
        ", euler_chars=", C.euler_characteristics, ")")
end

# Sign-consistency check along fixed-b line: for real p on the same connected component of ℝᵏ \ H,
# h(p)/C(b) keeps a constant phase modulo 2π, so Re(h_rel(p) / h_rel(p0)) > 0!
@inline function _same_hypersurface_side(h_rel_new::ComplexF64, h_rel_0::ComplexF64)
    ratio = h_rel_new / h_rel_0
    isfinite(ratio) && real(ratio) > 0.0
end

# Integrate normalized ascending gradient flow dp/dτ = Φ(p) / max(1, ||Φ(p)||_2) from `p_init`
# until converging to a routing point in `rps`, with:
# - fixed-b sign-consistency guard (blocks tunneling across any sheet of H!)
# - local min_t wall-distance step clamping (blocks double-wall tunneling across thin slivers!)
# - stepper rollback on rejected RK4 steps
function _ascend_to_routing_point(O::ImplicitHypersurfaceOracle, stepper::OracleStepper,
        c::Vector{Float64}, e::Int, p_init::Vector{Float64},
        rps::Vector{RoutingPoint};
        exclude_idx::Int = 0,
        max_steps::Int = 3_000, snap_tol::Float64 = 8e-2, match_tol::Float64 = 1e-4)
    p = copy(p_init)
    rf = routing_field(O, ComplexF64.(p), c, e; stepper, fixed_b = true)
    rf.ok || return 0, p
    h_rel_0 = rf.h_rel
    dt = min(0.05, 0.25 * max(1e-6, rf.min_t))
    dt_min = 1e-7
    dt_max = 1.0

    function match_rp(pt::Vector{Float64})
        sc = max(1.0, LinearAlgebra.norm(pt, Inf))
        best_j = 0
        best_d = Inf
        for (j, rp) in enumerate(rps)
            j == exclude_idx && continue
            d = LinearAlgebra.norm(pt - rp.point, Inf) / max(sc, LinearAlgebra.norm(rp.point, Inf))
            if d < best_d
                best_d = d
                best_j = j
            end
        end
        best_d <= match_tol ? best_j : 0
    end

    function eval_dir(pt::Vector{Float64}, allow_fb::Bool)
        r = routing_field(O, ComplexF64.(pt), c, e; stepper, fixed_b = true, allow_fallback = allow_fb)
        (r.ok && _same_hypersurface_side(r.h_rel, h_rel_0)) || return nothing, r
        g = Float64.(real.(r.Φ))
        nrm = LinearAlgebra.norm(g)
        isfinite(nrm) || return nothing, r
        v = nrm > 1.0 ? (g ./ nrm) : g
        v, r
    end

    k = O.ambient_dim
    H_c = Matrix{ComplexF64}(undef, k, k)
    res_c = Vector{ComplexF64}(undef, k)
    Δ_c = Vector{ComplexF64}(undef, k)

    for step in 1:max_steps
        g_cur = Float64.(real.(rf.Φ))
        gnorm = LinearAlgebra.norm(g_cur)
        # Scale-invariant proximity check: solve local Newton step Δ = JΦ \ Φ (20ns via SplitLU).
        # At stiff maxima inside thin slivers (||JΦ|| ~ 10^4), ||Φ|| can still be > 1.0 even
        # at distance 1e-4 from the exact routing point, while ||Δ|| is 1e-4!
        can_snap = (exclude_idx == 0 || step >= 4)
        near_newton = false
        if can_snap
            if gnorm < snap_tol || match_rp(p) > 0
                near_newton = true
            else
                @inbounds for j in 1:k, i in 1:k
                    H_c[i, j] = ComplexF64(real(rf.JΦ[i, j]), 0.0)
                end
                @inbounds for i in 1:k
                    res_c[i] = ComplexF64(g_cur[i], 0.0)
                end
                if _solve_k!(Δ_c, stepper.lu_k, H_c, res_c)
                    n_del = LinearAlgebra.norm(Float64.(real.(Δ_c)))
                    if isfinite(n_del) && n_del < min(0.12, 0.35 * max(1e-6, rf.min_t))
                        near_newton = true
                    end
                end
            end
        end

        if near_newton
            j0 = match_rp(p)
            j0 > 0 && return j0, copy(rps[j0].point)
            snap_n = _save_stepper_snapshot(stepper)
            p_n = copy(p)
            ok_n = true
            rf_n = rf
            for _ in 1:8
                @inbounds for j in 1:k, i in 1:k
                    H_c[i, j] = ComplexF64(real(rf_n.JΦ[i, j]), 0.0)
                end
                @inbounds for i in 1:k
                    res_c[i] = ComplexF64(real(rf_n.Φ[i]), 0.0)
                end
                if !_solve_k!(Δ_c, stepper.lu_k, H_c, res_c)
                    ok_n = false; break
                end
                Δ = Float64.(real.(Δ_c))
                nΔ = LinearAlgebra.norm(Δ)
                max_step = min(0.5, 0.45 * max(1e-5, rf_n.min_t))
                if !isfinite(nΔ) || nΔ > 2.0 * max_step
                    ok_n = false; break
                end
                if nΔ > max_step
                    Δ .*= max_step / nΔ
                end
                p_n .-= Δ
                rf_n = routing_field(O, ComplexF64.(p_n), c, e; stepper, fixed_b = true, allow_fallback = false)
                if !rf_n.ok || !_same_hypersurface_side(rf_n.h_rel, h_rel_0)
                    ok_n = false; break
                end
                j_scale_n = max(1.0, 1e-4 * LinearAlgebra.norm(rf_n.JΦ, Inf))
                if LinearAlgebra.norm(rf_n.Φ) < 1e-9 * j_scale_n || nΔ < 1e-11 * max(1.0, LinearAlgebra.norm(p_n, Inf))
                    break
                end
            end
            if ok_n && LinearAlgebra.norm(rf_n.Φ) < 1e-6 * max(1.0, 1e-4 * LinearAlgebra.norm(rf_n.JΦ, Inf))
                jm = match_rp(p_n)
                if jm > 0 && rf_n.log_r >= rf.log_r - 1e-4
                    return jm, copy(rps[jm].point)
                end
            end
            _restore_stepper_snapshot!(stepper, snap_n)
        end

        # Clamp step size locally by BOTH wall distance `min_t` AND local Jacobian stiffness
        # so RK4 stays stable inside narrow valleys (||JΦ|| ~ 10^4) without tunneling slivers!
        L_stiff = LinearAlgebra.norm(rf.JΦ, Inf)
        dt_stiff = isfinite(L_stiff) && L_stiff > 1.0 ? (1.8 * max(1.0, gnorm) / L_stiff) : dt_max
        dt_safe = min(dt, max(dt_min, 0.35 * rf.min_t), max(dt_min, dt_stiff))
        allow_fb = dt_safe < 1e-3
        snap = _save_stepper_snapshot(stepper)

        # RK4 step with automatic step-halving ensuring ascent and strict side preservation
        k1 = gnorm > 1.0 ? (g_cur ./ gnorm) : g_cur
        k2, _ = eval_dir(p .+ (0.5 * dt_safe) .* k1, allow_fb)
        k3 = isnothing(k2) ? nothing : eval_dir(p .+ (0.5 * dt_safe) .* k2, allow_fb)[1]
        k4 = isnothing(k3) ? nothing : eval_dir(p .+ dt_safe .* k3, allow_fb)[1]
        if !isnothing(k4)
            p_next = p .+ (dt_safe / 6.0) .* (k1 .+ 2.0 .* k2 .+ 2.0 .* k3 .+ k4)
            rf_next = routing_field(O, ComplexF64.(p_next), c, e; stepper, fixed_b = true, allow_fallback = allow_fb)
            if rf_next.ok && _same_hypersurface_side(rf_next.h_rel, h_rel_0) && rf_next.log_r >= rf.log_r - 1e-9
                p = p_next
                rf = rf_next
                if LinearAlgebra.norm(k4 - k1) < 0.12 * max(1.0, LinearAlgebra.norm(k1))
                    dt = min(dt_max, 1.3 * dt_safe)
                else
                    dt = dt_safe
                end
                continue
            end
        end
        _restore_stepper_snapshot!(stepper, snap)
        # Implicit Levenberg-Marquardt ascent fallback `(μ I - H) Δp = g` for stiff narrow valleys
        # where explicit RK4 oscillates across steep walls: always ascends `log_r` and aligns along ridges!
        if dt_safe < 1e-3 && isfinite(L_stiff) && L_stiff > 20.0
            lm_ok = false
            for damp in (0.1, 1.0, 10.0)
                μ = damp * L_stiff
                @inbounds for j in 1:k, i in 1:k
                    H_c[i, j] = ComplexF64((i == j ? μ : 0.0) - real(rf.JΦ[i, j]), 0.0)
                end
                @inbounds for i in 1:k
                    res_c[i] = ComplexF64(g_cur[i], 0.0)
                end
                _solve_k!(Δ_c, stepper.lu_k, H_c, res_c) || continue
                Δ_lm = Float64.(real.(Δ_c))
                nΔ = LinearAlgebra.norm(Δ_lm)
                (isfinite(nΔ) && nΔ > 1e-13 && LinearAlgebra.dot(g_cur, Δ_lm) > 0.0) || continue
                max_lm = 0.25 * max(1e-6, rf.min_t)
                nΔ > max_lm && (Δ_lm .*= max_lm / nΔ)
                p_lm = p .+ Δ_lm
                rf_lm = routing_field(O, ComplexF64.(p_lm), c, e; stepper, fixed_b = true, allow_fallback = true)
                if rf_lm.ok && _same_hypersurface_side(rf_lm.h_rel, h_rel_0) && rf_lm.log_r > rf.log_r - 1e-9
                    p = p_lm
                    rf = rf_lm
                    dt = max(dt_safe, min(0.05, 0.2 * rf.min_t))
                    lm_ok = true
                    break
                end
                _restore_stepper_snapshot!(stepper, snap)
            end
            lm_ok && continue
        end
        # If dt shrank far away from H (min_t large), we likely grazed an apparent-contour
        # tangency of fixed `b_ref` (a coordinate artifact, NOT a wall of H). Hop cleanly across
        # it with full homotopy fallback and verify strict side preservation + ascent!
        if dt_safe < 2e-4 && rf.min_t > 2e-3
            hopped = false
            for step_j in (min(2e-2, 0.15 * rf.min_t), min(5e-3, 0.05 * rf.min_t))
                p_hop = p .+ step_j .* k1
                rf_hop = routing_field(O, ComplexF64.(p_hop), c, e; stepper, fixed_b = true, allow_fallback = true)
                if rf_hop.ok && _same_hypersurface_side(rf_hop.h_rel, h_rel_0) && rf_hop.log_r >= rf.log_r - 1e-7
                    p = p_hop
                    rf = rf_hop
                    dt = max(dt_safe, 0.01)
                    hopped = true
                    break
                end
                _restore_stepper_snapshot!(stepper, snap)
            end
            hopped && continue
        end
        dt = 0.4 * dt_safe
        dt < dt_min && break
    end
    match_rp(p), p
end

"""
    hypersurface_complement(O::ImplicitHypersurfaceOracle; c=nothing, e=nothing, seed=0,
        workers=Threads.nthreads(), progress=:auto, max_time=Inf, ...)
    hypersurface_complement(PW::PseudoWitnessSet; ...)

Compute all connected components (regions) of the real hypersurface complement `ℝᵏ \\ H`
via Morse routing points and Mountain Pass ascending gradient flow (Breiding et al. 2026,
Algorithms 1 & 4), accelerated across multiple threads with live progress reporting.
"""
Base.@nospecializeinfer function hypersurface_complement(O::ImplicitHypersurfaceOracle;
        @nospecialize(c::Union{Nothing,AbstractVector{<:Real}} = nothing),
        @nospecialize(e::Union{Nothing,Int} = nothing),
        seed::Integer = 0,
        max_loops_no_progress::Int = 6,
        max_loops::Int = 80,
        max_points::Int = 2_000,
        max_time::Real = Inf,
        @nospecialize(seed_harvest::Union{Nothing,Int} = nothing),
        workers::Int = Threads.nthreads(),
        @nospecialize(progress = :auto))
    c_norm = isnothing(c) ? nothing : Float64[Float64(v) for v in c]
    _hypersurface_complement_entry(O, c_norm, e, UInt64(seed), max_loops_no_progress,
        max_loops, max_points, Float64(max_time), seed_harvest, max(1, workers), progress)
end

Base.@nospecializeinfer @noinline function _hypersurface_complement_entry(
        O::ImplicitHypersurfaceOracle, @nospecialize(c::Union{Nothing,Vector{Float64}}),
        @nospecialize(e::Union{Nothing,Int}), seed::UInt64, max_loops_no_progress::Int,
        max_loops::Int, max_points::Int, max_time::Float64,
        @nospecialize(seed_harvest::Union{Nothing,Int}), nw::Int, @nospecialize(progress))
    meta = (; ambient_dim = O.ambient_dim, degree = O.total_degree,
        components = length(O.components), workers = nw)
    _with_progress(progress, :hypersurface_complement, meta, seed; mode = :complement) do
        rp_res = _routing_points_impl(O; c, e, seed, max_loops_no_progress, max_loops,
            max_points, max_time, seed_harvest, real_tol = 1e-6,
            dedup_tol = 1e-5, workers = nw, extra_seeds = Vector{ComplexF64}[])
        rps = rp_res.routing_points
        c_vec = rp_res.c
        e_val = rp_res.e
        b_ref = rp_res.b_ref
        N = length(rps)

        # Build parallel saddle ascent jobs: for every saddle (index > 0) and each unstable
        # eigenvector (λ > 0), ascend along both +v and -v.
        ascent_jobs = Tuple{Int,Int,Float64}[]
        for (j, rp) in enumerate(rps)
            rp.index > 0 || continue
            for (ei, λ) in enumerate(rp.eigenvalues)
                λ > 1e-9 || continue
                push!(ascent_jobs, (j, ei, 1.0))
                push!(ascent_jobs, (j, ei, -1.0))
            end
        end

        n_asc = length(ascent_jobs)
        _progress(:complement_batch; stage = :gradient_flow, done = 0, total = n_asc, found = 0)
        steppers = OracleStepper[
            oracle_stepper(O; b = b_ref, seed = xor(UInt64(seed), UInt64(0x3b4d2a19 + w)))
            for w in 1:nw
        ]
        obs = _observer()
        done_a = Threads.Atomic{Int}(0)
        found_e = Threads.Atomic{Int}(0)

        asc_res = _run_parallel_jobs(n_asc, steppers) do idx, st
            j, ei, sgn = ascent_jobs[idx]
            rp = rps[j]
            λ = rp.eigenvalues[ei]
            v = rp.eigenvectors[:, ei]
            v ./= LinearAlgebra.norm(v)
            w_target = 0
            # Try primary `b_ref` first; if an apparent-contour tangency blocks convergence,
            # retry once with a fresh fixed `b_alt` (Φ(p) is independent of b, and
            # fixed-b sign preservation & `rf_n.log_r >= rf.log_r` are gauge-invariant!).
            for b_try_idx in 1:2
                if b_try_idx > 1
                    b_alt = randn(st.rng, ComplexF64, O.ambient_dim)
                    b_alt ./= LinearAlgebra.norm(b_alt)
                    st.p_cur = nothing
                    copyto!(st.b_cur, b_alt)
                    for ws in st.workspaces
                        ws.has_Z_p = false
                    end
                end
                rf_s = routing_field(O, ComplexF64.(rp.point), c_vec, e_val; stepper = st, fixed_b = true)
                if rf_s.ok
                    h_rel_s = rf_s.h_rel
                    ε0 = min(1e-4, 0.05 / sqrt(max(1.0, λ)), 0.05 * max(1e-6, rf_s.min_t))
                    eps_list = b_try_idx == 1 ? (ε0, 0.1 * ε0, 0.01 * ε0, min(1e-2, 5.0 * ε0)) : (ε0, 0.1 * ε0)
                    for ε in eps_list
                        p_pert = rp.point .+ (sgn * ε) .* v
                        rf_p = routing_field(O, ComplexF64.(p_pert), c_vec, e_val; stepper = st, fixed_b = true)
                        if rf_p.ok && _same_hypersurface_side(rf_p.h_rel, h_rel_s) &&
                                (rf_p.log_r > rf_s.log_r ||
                                 (rf_p.log_r >= rf_s.log_r - 1e-11 && LinearAlgebra.dot(Float64.(real.(rf_p.Φ)), sgn .* v) > 0.0))
                            w_target, _ = _ascend_to_routing_point(O, st, c_vec, e_val, p_pert, rps;
                                exclude_idx = j)
                            w_target > 0 && w_target != j && break
                        end
                    end
                end
                w_target > 0 && w_target != j && break
            end
            # Restore stepper to `b_ref` if a retry switched `b_cur`
            if st.b_cur != b_ref
                st.p_cur = nothing
                copyto!(st.b_cur, b_ref)
                for ws in st.workspaces
                    ws.has_Z_p = false
                end
            end
            d = Threads.atomic_add!(done_a, 1) + 1
            fe = (w_target > 0 && w_target != j) ? (Threads.atomic_add!(found_e, 1) + 1) : found_e[]
            !isnothing(obs) && d < n_asc && _emit_progress(obs, :complement_batch;
                stage = :gradient_flow, done = d, total = n_asc, found = fe)
            (j, w_target)
        end

        adj = [Set{Int}() for _ in 1:N]
        edges = Tuple{Int,Int}[]
        for (j, w_target) in asc_res
            if w_target > 0 && w_target != j
                a, b = minmax(j, w_target)
                if !(w_target in adj[j])
                    push!(adj[j], w_target)
                    push!(adj[w_target], j)
                    push!(edges, (a, b))
                end
            end
        end
        _progress(:complement_batch; stage = :gradient_flow, done = n_asc, total = n_asc,
            found = length(edges))

        # Connected components of the routing graph via BFS
        visited = falses(N)
        regions = Vector{Int}[]
        samples = Vector{Float64}[]
        eulers = Int[]

        for i in 1:N
            visited[i] && continue
            comp = Int[]
            queue = Int[i]
            visited[i] = true
            while !isempty(queue)
                u = popfirst!(queue)
                push!(comp, u)
                for nb in adj[u]
                    if !visited[nb]
                        visited[nb] = true
                        push!(queue, nb)
                    end
                end
            end
            sort!(comp)
            push!(regions, comp)

            # Canonical sample: highest log_r index-0 maximum in this region (fallback: highest log_r)
            idx0 = filter(u -> rps[u].index == 0, comp)
            best_u = isempty(idx0) ? comp[argmax([rps[u].log_r for u in comp])] :
                     idx0[argmax([rps[u].log_r for u in idx0])]
            push!(samples, copy(rps[best_u].point))

            # Euler characteristic χ(C_i) = ∑ (-1)^j μ_j (Breiding et al. p. 6 / [16, Thm. 3.8])
            χ = sum(u -> iseven(rps[u].index) ? 1 : -1, comp; init = 0)
            push!(eulers, χ)
        end

        nh_flow = sum(st -> st.newton_hits, steppers; init = 0)
        hf_flow = sum(st -> st.homotopy_fallbacks, steppers; init = 0)
        stats = (; loops = rp_res.loops, tracked_paths = rp_res.tracked_paths,
            complex_critical = length(rp_res.complex_critical_points),
            newton_hits = rp_res.newton_hits + nh_flow,
            homotopy_fallbacks = rp_res.homotopy_fallbacks + hf_flow)
        HypersurfaceComplement(O, c_vec, e_val, b_ref, rps, edges, regions, samples, eulers, stats)
    end
end

hypersurface_complement(PW::PseudoWitnessSet; kwargs...) =
    hypersurface_complement(implicit_oracle(PW); kwargs...)

"""
    region_membership(C::HypersurfaceComplement, z::AbstractVector{<:Real}) -> Int

Determine which connected component (1..`nregions(C)`) of `ℝᵏ \\ H` contains `z`
by integrating the ascending gradient flow of `log r` from `z` until it converges to
a routing point (Breiding et al. p. 6). Returns `0` if `z` lies on `H` or flow fails.
"""
function region_membership(C::HypersurfaceComplement, z::AbstractVector{<:Real})
    length(z) == C.oracle.ambient_dim || throw(DimensionMismatch("expected point of length $(C.oracle.ambient_dim)"))
    stepper = oracle_stepper(C.oracle; b = C.b_ref)
    w, _ = _ascend_to_routing_point(C.oracle, stepper, C.c, C.e, Float64.(z), C.routing_points)
    w == 0 && return 0
    for (r_idx, comp) in enumerate(C.regions)
        w in comp && return r_idx
    end
    0
end

##########################################################################
## 7. Native `TerminalProgress` Rendering for `:complement` Mode
##########################################################################

function _finish_complement_progress(C::HypersurfaceComplement)
    n0 = count(rp -> rp.index == 0, C.routing_points)
    _progress(:finish; kind_res = :complement, regions = nregions(C),
        routing_points = length(C.routing_points), index0 = n0,
        complex_critical = C.stats.complex_critical,
        paths = C.stats.tracked_paths, loops = C.stats.loops,
        newton_hits = C.stats.newton_hits, fallbacks = C.stats.homotopy_fallbacks)
    C
end

function _finish_complement_progress(R::NamedTuple)
    n0 = count(rp -> rp.index == 0, R.routing_points)
    _progress(:finish; kind_res = :routing,
        routing_points = length(R.routing_points), index0 = n0,
        complex_critical = length(R.complex_critical_points),
        paths = R.tracked_paths, loops = R.loops,
        newton_hits = R.newton_hits, fallbacks = R.homotopy_fallbacks)
    R
end

function _update_complement_panel!(p::_ProgressPanel, e, width::Int)
    k = e.kind
    if k === :complement_batch
        stage_lbl = uppercase(_label(e.stage))
        if p.stage != stage_lbl
            p.stage = stage_lbl
            p.phase_start = e.elapsed
            p.layer = ""
        end
        p.activity = _meter(e.done, e.total, width - 26)
        if e.total > 0 && width >= 45
            p.activity *= "   $(_progress_units(e.done, e.total, 100))%"
        end
        unit = e.stage === :seed_harvest ? "seeds" :
               e.stage === :target_tracking ? "paths" :
               e.stage === :gradient_flow ? "flows" : "points"
        found_lbl = e.stage === :gradient_flow ? "$(e.found) edges" : "$(e.found) found"
        tp = _throughput(e.done, e.elapsed - p.phase_start, unit)
        p.detail = isempty(tp) ? found_lbl : "$found_lbl   $tp"
        p.preview = ""
        if e.done == e.total && e.total > 0
            row = rpad(_label(e.stage), 18) * "$(e.done)/$(e.total)   $found_lbl"
            _remember_row!(p, row)
            return row
        end
        return ""
    elseif k === :complement_wave
        if p.stage != "ROUTING MONODROMY"
            p.stage = "ROUTING MONODROMY"
            p.phase_start = e.elapsed
            p.phase_paths = e.paths
        end
        best_n = max(e.n0, e.n1)
        p.layer = "Complex critical points   $best_n   (η₀: $(e.n0), η₁: $(e.n1))"
        p.activity = "Edge $(e.loops)   " * _meter(e.wave_done, e.wave_total, width - 30) *
            "   $(e.wave_done)/$(e.wave_total)"
        p.detail = "No growth $(e.stagnant)/$(e.limit)   " * _quantity(e.paths, "path")
        p.preview = _throughput(e.paths - p.phase_paths, e.elapsed - p.phase_start, "paths")
        return ""
    elseif k === :complement_monodromy
        if p.stage != "ROUTING MONODROMY"
            p.stage = "ROUTING MONODROMY"
            p.phase_start = e.elapsed
            p.phase_paths = e.paths
        end
        best_n = max(e.n0, e.n1)
        tot_evals = e.newton_hits + e.fallbacks
        hit_pct = tot_evals > 0 ? round(100.0 * e.newton_hits / tot_evals; digits = 1) : 100.0
        p.layer = "Complex critical points   $best_n   (η₀: $(e.n0), η₁: $(e.n1))"
        p.activity = "Edge $(e.loops)   no growth $(e.stagnant)/$(e.limit)   " *
            _quantity(e.paths, "path")
        p.detail = "Newton hit rate $(hit_pct)%   $(e.fallbacks) fallbacks"
        p.preview = _throughput(e.paths - p.phase_paths, e.elapsed - p.phase_start, "paths")
        return "Monodromy edge $(e.loops)   $(best_n) complex pts   $(e.paths) paths   " *
            "no growth $(e.stagnant)/$(e.limit)   Newton $(hit_pct)%"
    elseif k === :finish
        p.stage = "RESULT"
        p.layer = p.activity = p.detail = p.preview = ""
        tot_evals = e.newton_hits + e.fallbacks
        hit_pct = tot_evals > 0 ? round(100.0 * e.newton_hits / tot_evals; digits = 1) : 100.0
        empty!(p.completed)
        push!(p.completed, "$(e.complex_critical) complex critical   $(e.routing_points) real routing ($(e.index0) index-0)")
        push!(p.completed, "$(e.paths) paths   $(e.loops) edges   Newton $(hit_pct)% ($(e.fallbacks) fallbacks)")
        if e.kind_res === :complement
            p.summary = "COMPLETE   " * _quantity(e.regions, "region") * "   " *
                _quantity(e.routing_points, "routing point")
        else
            p.summary = "COMPLETE   " * _quantity(e.routing_points, "routing point") *
                "   $(e.complex_critical) complex"
        end
        return join([p.completed; p.summary], "   ")
    end
    ""
end
