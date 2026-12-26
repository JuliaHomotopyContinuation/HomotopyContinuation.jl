# Large-Scale Monodromy Benchmark Suite (`benchmarks/large_scale/suite.jl`)
#
# Separate bucket from the smaller robustness suite (`benchmarks/systems/`), targeting
# 90,000 – 1,850,000+ isolated complex solutions across two difficulty tiers:
#   - `:tier_a` (16 systems): ~96k – 363k solutions (reachable stress-test tier)
#   - `:tier_b` (10 systems): ~460k – 1.85M solutions (hero-scale tier)
#
# Every formulation, parameter space, symmetry group, and exact generic seed pair
# `(x0, p0)` is extracted directly from the arXiv corpus.
#
# CRITICAL DESIGN INVARIANT:
#   Every m × m determinant with m >= 3 uses first-class symbolic determinants
#   (`HomotopyContinuation.ModelKit.symbolic_det` by default via `_sym_det`, expanding via singleton
#   peeling and bitmask-memoized sparse-ordered Laplace into shared `DAGArena` nodes) — NEVER naive m! expansion!
#
# Solver-agnostic API:
#   Every entry in `LARGE_SCALE_SUITE` is a NamedTuple with:
#     name                  :: String
#     tier                  :: Symbol   (:tier_a or :tier_b)
#     arxiv                 :: String
#     citation              :: String
#     domain                :: String
#     expected_roots        :: Int      (total complex isolated roots on target component,
#                                        or expected_orbits when total exceeds Int/unexpanded)
#     expected_orbits       :: Int      (symmetry-reduced orbit count; == expected_roots if |G|=1)
#     is_lower_bound        :: Bool     (true for interrupted-monodromy literature lower bounds)
#     symmetry_order        :: Int      (|G|; -1 for nonlinear positive-dim quotient fiber)
#     needs_quotient_dedup  :: Bool     (true iff solver needs custom invariant/fiber dedup)
#     uses_symbolic_det     :: Bool     (true iff formulation uses m >= 3 `symbolic_det` nodes)
#     is_overdetermined     :: Bool     (true iff m > n)
#     notes                 :: String
#     build(Variable, System; det_fn=nothing, rng=MersenneTwister(1), kwargs...) -> NamedTuple
#         returns (; F, m, n, k, x0, p0, p1, expected_roots, expected_orbits,
#                    is_lower_bound, symmetry_spec, needs_quotient_dedup, extra)

module LargeScaleSuite

using LinearAlgebra
using Random

export LARGE_SCALE_SUITE, TIER_A_BENCHMARKS, TIER_B_BENCHMARKS,
    get_benchmark, list_benchmarks

# ---------------------------------------------------------------------------
# Non-conjugating algebraic & symbolic helpers (safe on Expressions & ComplexF64)
# ---------------------------------------------------------------------------

_dot(u, v) = sum(u[i] * v[i] for i in eachindex(u, v))

function _cross(u, v)
    return [
        u[2] * v[3] - u[3] * v[2],
        u[3] * v[1] - u[1] * v[3],
        u[1] * v[2] - u[2] * v[1],
    ]
end

_det2(A) = A[1, 1] * A[2, 2] - A[1, 2] * A[2, 1]

function _mat_mul(A, B)
    m, r = size(A)
    r2, n = size(B)
    r == r2 || throw(DimensionMismatch("($m,$r) * ($r2,$n)"))
    return [sum(A[i, k] * B[k, j] for k in 1:r) for i in 1:m, j in 1:n]
end

function _mat_vec(A, v)
    m, r = size(A)
    r == length(v) || throw(DimensionMismatch("($m,$r) * $(length(v))"))
    return [sum(A[i, k] * v[k] for k in 1:r) for i in 1:m]
end

_mat_T(A) = [A[j, i] for i in 1:size(A, 2), j in 1:size(A, 1)]
_tr_prod(C, P) = sum(C[i, j] * P[j, i] for i in 1:size(C, 1), j in 1:size(C, 2))

_rc(rng) = randn(rng, ComplexF64)
_rc(rng, dims...) = randn(rng, ComplexF64, dims...)

function _rand_so(rng, d::Int)
    A = _rc(rng, d, d)
    S = A - transpose(A)
    Im = Matrix{ComplexF64}(I, d, d)
    return (Im + S) \ (Im - S)
end

# Resolve first-class symbolic determinant function (HomotopyContinuation.ModelKit.symbolic_det when using HomotopyContinuation)
function _resolve_det_fn(Variable, det_fn)
    det_fn !== nothing && return det_fn
    mod = parentmodule(Variable)
    if isdefined(mod, :symbolic_det)
        return getfield(mod, :symbolic_det)
    end
    return LinearAlgebra.det
end

function _sym_det(M::AbstractMatrix, dfn)
    return dfn(M)
end

_to_vars(Variable, xs) = Variable[x for x in xs]

function _make_sys(eqs, vars, params, Variable, System)
    v = _to_vars(Variable, vars)
    if params === nothing || isempty(params)
        return System(eqs; variables = v)
    end
    return System(eqs; variables = v, parameters = _to_vars(Variable, params))
end

# Lexicographically sorted k-combinations of 1:n (pure Julia, no external deps)
function _combinations(n::Int, k::Int)
    out = Vector{Vector{Int}}()
    k == 0 && return [Int[]]
    k > n && return out
    buf = Vector{Int}(undef, k)
    function rec(start::Int, depth::Int)
        if depth > k
            push!(out, copy(buf))
            return
        end
        for v in start:(n - (k - depth))
            buf[depth] = v
            rec(v + 1, depth + 1)
        end
        return
    end
    rec(1, 1)
    return out
end

# Parity of permutation sending sorted I -> (sorted A, sorted B) with A ⊔ B = I
function _split_sign(A::AbstractVector{Int}, B::AbstractVector{Int})
    inv_cnt = 0
    for a in A, b in B
        a > b && (inv_cnt += 1)
    end
    return iseven(inv_cnt) ? 1 : -1
end

# Exact rank-2 complex-symmetric projection onto {H ∈ Sym^2(C^N) : M^T (H v - λ v) = 0}
# Uses strictly non-conjugating algebraic transpose!
function _rayleigh_ritz_seed_H(rng, v::Vector{ComplexF64}, J::Matrix{ComplexF64}, λ0::ComplexF64)
    N = length(v)
    M = hcat(v, J)                       # N × (d + 1)
    A = _rc(rng, N, N)
    H_rand = A + transpose(A)
    r = transpose(M) * (H_rand * v - λ0 * v)
    MtM = transpose(M) * M
    y = -M * (MtM \ r)
    vv = _dot(v, v)
    yv = _dot(y, v)
    H0 = H_rand + (1 / vv) * (y * transpose(v) + v * transpose(y) - (yv / vv) * (v * transpose(v)))
    return 0.5 * (H0 + transpose(H0))
end

function _pack_sym_upper(H::AbstractMatrix)
    N = size(H, 1)
    out = Vector{eltype(H)}(undef, N * (N + 1) ÷ 2)
    idx = 0
    for i in 1:N, j in i:N
        idx += 1
        out[idx] = H[i, j]
    end
    return out
end

# Symmetric-Hamiltonian diagonal seed for Coupled Cluster systems:
# Given active row indices `active_idx` (subset of 1:N), vector `v0 ∈ C^N`, and eigenvalue `λ0`,
# draws a random complex symmetric `H0 ∈ Sym^2(C^N)` and solves uniquely for diagonals `H0[i,i]`
# (`i ∈ active_idx`) so that `(H0 * v0)[i] == λ0 * v0[i]` for all `i ∈ active_idx`.
function _cc_symmetric_H_seed(rng, N::Int, active_idx::Vector{Int}, v0::Vector{ComplexF64}, λ0::ComplexF64)
    A = _rc(rng, N, N)
    H0 = A + transpose(A)
    for i in active_idx
        s = zero(ComplexF64)
        for j in 1:N
            j == i && continue
            s += H0[i, j] * v0[j]
        end
        H0[i, i] = λ0 - s / v0[i]
    end
    return H0
end

# Extract the exact active independent upper-triangular entries of symmetric H ∈ Sym^2(C^N)
# that appear in rows `active_idx` (zero unused parameters!).
function _cc_active_sym_pairs(N::Int, active_idx::Vector{Int})
    active_set = Set(active_idx)
    pairs = Tuple{Int, Int}[]
    for i in active_idx
        for j in 1:N
            if j in active_set
                i <= j && push!(pairs, (i, j))
            else
                push!(pairs, (i, j))
            end
        end
    end
    return pairs
end

# ===========================================================================
# TIER A BUILDERS (16 Systems: 96k – 363k isolated complex solutions)
# ===========================================================================

# ---------------------------------------------------------------------------
# A1. cubic_surface_pgl4_orbit (1909.06620, 16×16, k=45, 96,120 roots)
# ---------------------------------------------------------------------------
function build_cubic_surface_pgl4_orbit(Variable, System; det_fn = nothing, rng = MersenneTwister(1))
    # Fixed generic homogeneous cubic f(x1,x2,x3,x4) (20 monomials) & fixed linear chart Γ
    fix_rng = MersenneTwister(190906620)
    monoms = NTuple{4, Int}[]
    for e1 in 0:3, e2 in 0:(3 - e1), e3 in 0:(3 - e1 - e2)
        push!(monoms, (e1, e2, e3, 3 - e1 - e2 - e3))
    end
    coeffs = _rc(fix_rng, length(monoms))
    Γ = _rc(fix_rng, 4, 4)

    eval_f(x) = sum(
        coeffs[t] * x[1]^monoms[t][1] * x[2]^monoms[t][2] *
            x[3]^monoms[t][3] * x[4]^monoms[t][4] for t in eachindex(monoms)
    )

    A = [Variable(Symbol("a_", i, "_", j)) for i in 1:4, j in 1:4]
    vars = vec(A)
    P = [Variable(Symbol("p_", k, "_", c)) for c in 2:4, k in 1:15]
    params = vec(P)

    eqs = Any[]
    for k in 1:15
        pk = Any[1, P[1, k], P[2, k], P[3, k]]
        Apk = _mat_vec(A, pk)
        push!(eqs, eval_f(Apk))
    end
    push!(eqs, sum(Γ[i, j] * A[i, j] for i in 1:4, j in 1:4) - 1)

    F = _make_sys(eqs, vars, params, Variable, System)

    # Seed via variable-parameter exchange (Sec. 4, p. 9)
    A0 = _rc(rng, 4, 4)
    A0 ./= sum(Γ[i, j] * A0[i, j] for i in 1:4, j in 1:4)
    p0 = ComplexF64[]
    # 4-point Vandermonde for univariate cubic g(t) = d0 + d1*t + d2*t^2 + d3*t^3
    ts = ComplexF64[0, 1, -1, 2]
    V_inv = inv(ComplexF64[ts[r]^(c - 1) for r in 1:4, c in 1:4])
    for _ in 1:15
        p2, p3 = _rc(rng), _rc(rng)
        u = A0 * ComplexF64[1, p2, p3, 0]
        v = A0[:, 4]
        vals = ComplexF64[eval_f(u + t * v) for t in ts]
        d = V_inv * vals # [d0, d1, d2, d3]
        C_comp = ComplexF64[
            -d[3] / d[4]  -d[2] / d[4]  -d[1] / d[4];
            1.0           0.0           0.0;
            0.0           1.0           0.0
        ]
        p4 = eigvals(C_comp)[1]
        append!(p0, (p2, p3, p4))
    end
    p1 = _rc(rng, 45)
    return (;
        F, m = 16, n = 16, k = 45,
        x0 = vec(A0), p0, p1,
        expected_roots = 96_120, expected_orbits = 96_120,
        is_lower_bound = false,
        symmetry_spec = nothing,
        needs_quotient_dedup = false,
        extra = Dict{Symbol, Any}(:coeffs => coeffs, :Gamma => Γ),
    )
end

# ---------------------------------------------------------------------------
# A2. so7_orthogonal_group (1609.08722, 49×49, k=21 [or k=1050], 111,616 roots)
# ---------------------------------------------------------------------------
function build_so7_orthogonal_group(
        Variable, System; det_fn = nothing,
        rng = MersenneTwister(1), full_slice::Bool = false
    )
    X = [Variable(Symbol("x_", i, "_", j)) for i in 1:7, j in 1:7]
    vars = vec(X) # length 49

    eqs = Any[]
    # 28 quadratic orthogonality equations (X^T X - I_7)_{i,j} = 0 (NO det(X)=1!)
    for i in 1:7, j in i:7
        s = sum(X[r, i] * X[r, j] for r in 1:7)
        push!(eqs, i == j ? s - 1 : s)
    end

    # Cayley seed strictly on the SO(7) component (det X0 == +1)
    X0 = _rand_so(rng, 7)
    x0 = vec(X0)

    if full_slice
        C = [Variable(Symbol("c_", s, "_", j)) for s in 1:21, j in 1:49]
        d = [Variable(Symbol("d_", s)) for s in 1:21]
        for s in 1:21
            push!(eqs, sum(C[s, j] * vars[j] for j in 1:49) + d[s])
        end
        params = vcat(vec(C), d)
        C0 = _rc(rng, 21, 49)
        d0 = -(C0 * x0)
        p0 = vcat(vec(C0), d0)
        p1 = _rc(rng, length(params))
    else
        # Parallel linear slice (fixed generic C, 21 offset params d):
        # SO(7) -> C^21 is finite dominant of exact degree 111,616 with transitive monodromy.
        fix_rng = MersenneTwister(160908722)
        C_fix = _rc(fix_rng, 21, 49)
        d = [Variable(Symbol("d_", s)) for s in 1:21]
        for s in 1:21
            push!(eqs, sum(C_fix[s, j] * vars[j] for j in 1:49) + d[s])
        end
        params = d
        p0 = -(C_fix * x0)
        p1 = _rc(rng, 21)
    end

    F = _make_sys(eqs, vars, params, Variable, System)
    return (;
        F, m = 49, n = 49, k = length(params),
        x0, p0, p1,
        expected_roots = 111_616, expected_orbits = 111_616,
        is_lower_bound = false,
        symmetry_spec = nothing,
        needs_quotient_dedup = false,
        extra = Dict{Symbol, Any}(:full_slice => full_slice, :det_X0 => det(X0)),
    )
end

# ---------------------------------------------------------------------------
# A3. cc_li_ccsd_3_8 (2308.05258, 46×46, k=1541, 145,608 roots)
# ---------------------------------------------------------------------------
function build_cc_li_ccsd_3_8(Variable, System; det_fn = nothing, rng = MersenneTwister(1))
    d_e, n_orb = 3, 8
    basis = _combinations(n_orb, d_e) # 56 sorted 3-subsets; basis[1] == [1,2,3]
    N = length(basis)
    idx_of = Dict{Vector{Int}, Int}(basis[i] => i for i in 1:N)

    # Levels: 0 (1), 1 (15), 2 (30), 3 (10)
    sigma_idx = [i for i in 2:N if count(>(d_e), basis[i]) <= 2] # 45 amps
    active_idx = vcat([1], sigma_idx)                            # 46 eqs
    sigma_pos = Dict{Int, Int}(sigma_idx[k] => k for k in eachindex(sigma_idx))

    z_vars = [Variable(Symbol("z_", join(basis[i]))) for i in sigma_idx]
    λ = Variable(:lambda)
    vars = vcat(z_vars, [λ])

    # Build strictly lower-triangular 56×56 cluster operator entries (j, i, sgn, z_pos)
    T_entries = Tuple{Int, Int, Int, Int}[]
    for i in 1:N
        I_set = basis[i]
        for j in 1:N
            i == j && continue
            J_set = basis[j]
            I_minus_J = [x for x in I_set if !(x in J_set)]
            J_minus_I = [x for x in J_set if !(x in I_set)]
            lvl = length(I_minus_J)
            (lvl == 1 || lvl == 2) || continue
            all(<=(d_e), I_minus_J) || continue
            all(>(d_e), J_minus_I) || continue
            I_cap_J = [x for x in I_set if x in J_set]
            K_set = sort!(vcat([x for x in 1:d_e if !(x in I_minus_J)], J_minus_I))
            k_pos = sigma_pos[idx_of[K_set]]
            sgn = _split_sign(I_cap_J, I_minus_J) * _split_sign(I_cap_J, J_minus_I)
            push!(T_entries, (j, i, sgn, k_pos))
        end
    end

    function apply_T(vec_in, z_vals)
        out = Any[0 for _ in 1:N]
        for (j, i, sgn, k_pos) in T_entries
            v = vec_in[i]
            v === 0 && continue
            term = sgn == 1 ? z_vals[k_pos] * v : -(z_vals[k_pos] * v)
            out[j] = out[j] === 0 ? term : out[j] + term
        end
        return out
    end

    # ψ(z) = e_1 + T e_1 + (1/2) T^2 e_1 + (1/6) T^3 e_1
    e0 = Any[i == 1 ? 1 : 0 for i in 1:N]
    t1 = apply_T(e0, z_vars)
    t2 = apply_T(t1, z_vars)
    t3 = apply_T(t2, z_vars)
    ψ = Vector{Any}(undef, N)
    for i in 1:N
        acc = e0[i]
        if t1[i] !== 0
            acc = acc === 0 ? t1[i] : acc + t1[i]
        end
        if t2[i] !== 0
            term2 = (1 // 2) * t2[i]
            acc = acc === 0 ? term2 : acc + term2
        end
        if t3[i] !== 0
            term3 = (1 // 6) * t3[i]
            acc = acc === 0 ? term3 : acc + term3
        end
        ψ[i] = acc
    end

    # Symmetric Hamiltonian parameters (1,541 active entries)
    pairs = _cc_active_sym_pairs(N, active_idx)
    H_map = Dict{Tuple{Int, Int}, Any}()
    params = Any[]
    for (i, j) in pairs
        hv = Variable(Symbol("h_", i, "_", j))
        push!(params, hv)
        H_map[(i, j)] = hv
        H_map[(j, i)] = hv
    end

    eqs = Any[]
    for i in active_idx
        row_sum = sum(H_map[(i, j)] * ψ[j] for j in 1:N)
        push!(eqs, row_sum - λ * ψ[i])
    end
    F = _make_sys(eqs, vars, params, Variable, System)

    # Numeric seed evaluation
    z0 = _rc(rng, length(z_vars))
    λ0 = _rc(rng)
    e0_n = zeros(ComplexF64, N); e0_n[1] = 1.0
    function apply_T_num(vin)
        out = zeros(ComplexF64, N)
        for (j, i, sgn, k_pos) in T_entries
            out[j] += sgn * z0[k_pos] * vin[i]
        end
        return out
    end
    n1 = apply_T_num(e0_n)
    n2 = apply_T_num(n1)
    n3 = apply_T_num(n2)
    v0 = e0_n .+ n1 .+ 0.5 .* n2 .+ (1.0 / 6.0) .* n3

    H0 = _cc_symmetric_H_seed(rng, N, active_idx, v0, λ0)
    p0 = ComplexF64[H0[i, j] for (i, j) in pairs]
    p1 = _rc(rng, length(pairs))

    return (;
        F, m = 46, n = 46, k = length(pairs),
        x0 = vcat(z0, [λ0]), p0, p1,
        expected_roots = 145_608, expected_orbits = 145_608,
        is_lower_bound = false,
        symmetry_spec = nothing,
        needs_quotient_dedup = false,
        extra = Dict{Symbol, Any}(:n_T_entries => length(T_entries)),
    )
end

# ---------------------------------------------------------------------------
# A4. cc_lih_ccs_4_8 (2308.05258, 17×17, k=1054, 154,441 roots) — USES symbolic_det!
# ---------------------------------------------------------------------------
function build_cc_lih_ccs_4_8(Variable, System; det_fn = nothing, rng = MersenneTwister(1))
    dfn = _resolve_det_fn(Variable, det_fn)
    basis = _combinations(8, 4) # 70 sorted 4-subsets; basis[1] == [1,2,3,4]
    N = length(basis)
    active_idx = [i for i in 1:N if count(>(4), basis[i]) <= 1] # 1 + 16 = 17

    T_tilde = [Variable(Symbol("t_", i, "_", j)) for i in 1:4, j in 5:8]
    λ = Variable(:lambda)
    vars = vcat(vec(T_tilde), [λ])

    # 4 × 8 matrix M(t) = [I_4  T_tilde]
    M = Matrix{Any}(undef, 4, 8)
    for i in 1:4, j in 1:4
        M[i, j] = i == j ? 1 : 0
    end
    for i in 1:4, j in 1:4
        M[i, 4 + j] = T_tilde[i, j]
    end

    # All 70 maximal 4 × 4 Plücker minors via `symbolic_det` (peeled & memoized in DAGArena)
    ψ = Any[_sym_det(M[:, I], dfn) for I in basis]

    pairs = _cc_active_sym_pairs(N, active_idx) # 1054 params
    H_map = Dict{Tuple{Int, Int}, Any}()
    params = Any[]
    for (i, j) in pairs
        hv = Variable(Symbol("h_", i, "_", j))
        push!(params, hv)
        H_map[(i, j)] = hv
        H_map[(j, i)] = hv
    end

    eqs = Any[sum(H_map[(i, j)] * ψ[j] for j in 1:N) - λ * ψ[i] for i in active_idx]
    F = _make_sys(eqs, vars, params, Variable, System)

    # Exact symmetric-H diagonal seed
    T0 = _rc(rng, 4, 4)
    λ0 = _rc(rng)
    M0 = hcat(Matrix{ComplexF64}(I, 4, 4), T0)
    v0 = ComplexF64[det(M0[:, I]) for I in basis]
    H0 = _cc_symmetric_H_seed(rng, N, active_idx, v0, λ0)
    p0 = ComplexF64[H0[i, j] for (i, j) in pairs]
    p1 = _rc(rng, length(pairs))

    return (;
        F, m = 17, n = 17, k = length(pairs),
        x0 = vcat(vec(T0), [λ0]), p0, p1,
        expected_roots = 154_441, expected_orbits = 154_441,
        is_lower_bound = false,
        symmetry_spec = nothing,
        needs_quotient_dedup = false,
        extra = Dict{Symbol, Any}(),
    )
end

# ---------------------------------------------------------------------------
# A5. positive_gr29_ml (2401.03684, 14×14, k=36, 177,840 roots)
# ---------------------------------------------------------------------------
function build_positive_gr29_ml(Variable, System; det_fn = nothing, rng = MersenneTwister(1))
    a = [Variable(Symbol("a_", r)) for r in 1:7]
    b = [Variable(Symbol("b_", r)) for r in 1:7]
    vars = vcat(a, b)

    # 36 parameters u_{i,j} (1 <= i < j <= 9)
    u_map = Dict{Tuple{Int, Int}, Any}()
    params = Any[]
    u_pairs = Tuple{Int, Int}[]
    for i in 1:9, j in (i + 1):9
        uv = Variable(Symbol("u_", i, "_", j))
        push!(params, uv)
        push!(u_pairs, (i, j))
        u_map[(i, j)] = uv
    end

    u_plus = sum(params)
    S = 1 + sum(b) - sum(a) + sum(a[j] * b[k] - a[k] * b[j] for j in 1:7 for k in (j + 1):7)

    eqs = Any[]
    for r in 1:7
        dS_da = -1 - sum((b[j] for j in 1:(r - 1)); init = 0) + sum((b[k] for k in (r + 1):7); init = 0)
        term_q = sum(
            b[k] * u_map[(2 + min(r, k), 2 + max(r, k))] / (a[r] * b[k] - a[k] * b[r])
                for k in 1:7 if k != r
        )
        push!(eqs, u_map[(2, 2 + r)] / a[r] + term_q - u_plus * dS_da / S)
    end
    for r in 1:7
        dS_db = 1 + sum((a[j] for j in 1:(r - 1)); init = 0) - sum((a[k] for k in (r + 1):7); init = 0)
        term_q = sum(
            a[k] * u_map[(2 + min(r, k), 2 + max(r, k))] / (a[r] * b[k] - a[k] * b[r])
                for k in 1:7 if k != r
        )
        push!(eqs, u_map[(1, 2 + r)] / b[r] - term_q - u_plus * dS_db / S)
    end

    F = _make_sys(eqs, vars, params, Variable, System)

    # Closed-form seed solving for linear-minor weights u_{2,2+r}, u_{1,2+r}, u_{1,2}
    a0 = _rc(rng, 7)
    b0 = _rc(rng, 7)
    S0 = 1 + sum(b0) - sum(a0) + sum(a0[j] * b0[k] - a0[k] * b0[j] for j in 1:7 for k in (j + 1):7)
    u0_map = Dict{Tuple{Int, Int}, ComplexF64}()
    for j in 1:7, k in (j + 1):7
        u0_map[(2 + j, 2 + k)] = _rc(rng)
    end
    u_plus0 = _rc(rng)
    for r in 1:7
        dS_da0 = -1 - sum((b0[j] for j in 1:(r - 1)); init = 0.0im) + sum((b0[k] for k in (r + 1):7); init = 0.0im)
        dS_db0 = 1 + sum((a0[j] for j in 1:(r - 1)); init = 0.0im) - sum((a0[k] for k in (r + 1):7); init = 0.0im)
        qa = sum(
            b0[k] * u0_map[(2 + min(r, k), 2 + max(r, k))] / (a0[r] * b0[k] - a0[k] * b0[r])
                for k in 1:7 if k != r
        )
        qb = sum(
            a0[k] * u0_map[(2 + min(r, k), 2 + max(r, k))] / (a0[r] * b0[k] - a0[k] * b0[r])
                for k in 1:7 if k != r
        )
        u0_map[(2, 2 + r)] = a0[r] * (u_plus0 * dS_da0 / S0 - qa)
        u0_map[(1, 2 + r)] = b0[r] * (u_plus0 * dS_db0 / S0 + qb)
    end
    u0_map[(1, 2)] = u_plus0 - sum(values(u0_map))
    p0 = ComplexF64[u0_map[pr] for pr in u_pairs]
    p1 = _rc(rng, 36)

    return (;
        F, m = 14, n = 14, k = 36,
        x0 = vcat(a0, b0), p0, p1,
        expected_roots = 177_840, expected_orbits = 177_840,
        is_lower_bound = false,
        symmetry_spec = nothing,
        needs_quotient_dedup = false,
        extra = Dict{Symbol, Any}(),
    )
end

# ---------------------------------------------------------------------------
# A6. cluster_scattering_d7 (2109.13900, 7×7, k=49, 183,256 roots)
# ---------------------------------------------------------------------------
function build_cluster_scattering_d7(Variable, System; det_fn = nothing, rng = MersenneTwister(1))
    # Vars: [z3, z4, z5, z6, z7, zm, zp] -> indices 1..7
    z = [
        Variable(:z3), Variable(:z4), Variable(:z5), Variable(:z6), Variable(:z7),
        Variable(:zm), Variable(:zp),
    ]
    zm, zp = z[6], z[7]
    c = [Variable(Symbol("c_", α)) for α in 1:49]

    # Exact 49 polynomial letters Φ_{D_7} (Eq. 2.9: 34 linear + 15 quadratic; NO zp - zm!)
    # Each entry stores (expr, dict of nonzero partial derivatives var_idx => dexpr)
    function build_letters(zv)
        zmv, zpv = zv[6], zv[7]
        L = Any[]
        dL = Vector{Vector{Tuple{Int, Any}}}()
        # 1. z_r (7)
        for r in 1:7
            push!(L, zv[r]); push!(dL, [(r, 1)])
        end
        # 2. 1 + z_r (7)
        for r in 1:7
            push!(L, 1 + zv[r]); push!(dL, [(r, 1)])
        end
        # 3. z_j - z_i for 1 <= i < j <= 5 (10)
        for i in 1:5, j in (i + 1):5
            push!(L, zv[j] - zv[i]); push!(dL, [(i, -1), (j, 1)])
        end
        # 4. zm - z_i for 1 <= i <= 5 (5)
        for i in 1:5
            push!(L, zmv - zv[i]); push!(dL, [(i, -1), (6, 1)])
        end
        # 5. zp - z_i for 1 <= i <= 5 (5)
        for i in 1:5
            push!(L, zpv - zv[i]); push!(dL, [(i, -1), (7, 1)])
        end
        # 6. z_i + zm * zp for 1 <= i <= 5 (5)
        for i in 1:5
            push!(L, zv[i] + zmv * zpv)
            push!(dL, [(i, 1), (6, zpv), (7, zmv)])
        end
        # 7. -z_i + z_j + z_i*z_j - z_i*zm - z_i*zp + zm*zp for 1 <= i < j <= 5 (10)
        for i in 1:5, j in (i + 1):5
            push!(L, -zv[i] + zv[j] + zv[i] * zv[j] - zv[i] * zmv - zv[i] * zpv + zmv * zpv)
            push!(
                dL, [
                    (i, -1 + zv[j] - zmv - zpv), (j, 1 + zv[i]),
                    (6, zpv - zv[i]), (7, zmv - zv[i]),
                ]
            )
        end
        return L, dL
    end

    L_sym, dL_sym = build_letters(z)
    @assert length(L_sym) == 49
    eqs = Any[]
    for r in 1:7
        terms = Any[]
        for α in 1:49
            for (vidx, dval) in dL_sym[α]
                vidx == r && push!(terms, c[α] * dval / L_sym[α])
            end
        end
        push!(eqs, sum(terms))
    end
    F = _make_sys(eqs, z, c, Variable, System)

    # Closed-form seed solving for pivot exponents c1..c7 (letters l_r = z_r)
    z0 = _rc(rng, 7)
    L0, dL0 = build_letters(z0)
    c0 = zeros(ComplexF64, 49)
    c0[8:49] = _rc(rng, 42)
    for r in 1:7
        s = zero(ComplexF64)
        for α in 8:49
            for (vidx, dval) in dL0[α]
                vidx == r && (s += c0[α] * dval / L0[α])
            end
        end
        c0[r] = -z0[r] * s
    end
    p1 = _rc(rng, 49)

    return (;
        F, m = 7, n = 7, k = 49,
        x0 = z0, p0 = c0, p1,
        expected_roots = 183_256, expected_orbits = 183_256,
        is_lower_bound = false,
        symmetry_spec = nothing,
        needs_quotient_dedup = false,
        extra = Dict{Symbol, Any}(),
    )
end

# ---------------------------------------------------------------------------
# A7. cyclic11 (1609.08722, 11×11, k=112, 184,756 roots = 16,796 Z_11 orbits)
# ---------------------------------------------------------------------------
function build_cyclic11(Variable, System; det_fn = nothing, rng = MersenneTwister(1))
    N = 11
    x = [Variable(Symbol("x_", k)) for k in 0:(N - 1)]
    c_mat = [Variable(Symbol("c_", i, "_", j)) for i in 1:(N - 1), j in 0:(N - 1)]
    c11_0 = Variable(:c_11_0)
    c11_1 = Variable(:c_11_1)
    params = vcat(vec(c_mat), [c11_0, c11_1])

    eqs = Any[]
    for i in 1:(N - 1)
        s = sum(c_mat[i, j + 1] * prod(x[mod(j + r, N) + 1] for r in 0:(i - 1)) for j in 0:(N - 1))
        push!(eqs, s)
    end
    push!(eqs, c11_0 * prod(x) + c11_1)
    F = _make_sys(eqs, x, params, Variable, System)

    # Unit-circle seed for ideal conditioning
    x0 = ComplexF64[cis(2π * rand(rng)) for _ in 1:N]
    c0_mat = zeros(ComplexF64, N - 1, N)
    for i in 1:(N - 1)
        ms = ComplexF64[prod(x0[mod(j + r, N) + 1] for r in 0:(i - 1)) for j in 0:(N - 1)]
        c0_mat[i, 1:(N - 1)] = _rc(rng, N - 1)
        c0_mat[i, N] = -sum(c0_mat[i, j] * ms[j] for j in 1:(N - 1)) / ms[N]
    end
    c11_0_val = _rc(rng)
    c11_1_val = -c11_0_val * prod(x0)
    p0 = vcat(vec(c0_mat), [c11_0_val, c11_1_val])
    p1 = _rc(rng, length(params))
    p_exact = vcat(ones(ComplexF64, (N - 1) * N), ComplexF64[1.0, -1.0])

    ζ11 = cis(2π / 11)
    g_z11(v) = ζ11 .* v
    return (;
        F, m = 11, n = 11, k = 112,
        x0, p0, p1,
        expected_roots = 184_756, expected_orbits = 16_796,
        is_lower_bound = false,
        symmetry_spec = (
            kind = :generators, generators = Function[g_z11],
            max_orbit = 11, expand_orbits = true,
        ),
        needs_quotient_dedup = false,
        extra = Dict{Symbol, Any}(:p_cyclic11_exact => p_exact),
    )
end

# ---------------------------------------------------------------------------
# A8. line_multiview_m11_ed (2203.01694, 15×15, k=33, >= 187,406 roots)
# ---------------------------------------------------------------------------
function build_line_multiview_m11_ed(Variable, System; det_fn = nothing, rng = MersenneTwister(1))
    m_cam = 11
    fix_rng = MersenneTwister(220301694)
    cams = [rand(fix_rng, -3:3, 3, 4) for _ in 1:m_cam]
    # Ensure every camera has full row rank 3
    for i in 1:m_cam
        while rank(Float64.(cams[i])) < 3
            cams[i] = rand(fix_rng, -3:3, 3, 4)
        end
    end

    v11, v12, v21, v22 = Variable(:v11), Variable(:v12), Variable(:v21), Variable(:v22)
    ts = [Variable(Symbol("t_", i)) for i in 1:m_cam]
    vars = vcat([v11, v12, v21, v22], ts)
    u = [Variable(Symbol("u_", j)) for j in 1:(3 * m_cam)]

    x1 = Any[1, 0, v11, v12]
    x2 = Any[0, 1, v21, v22]
    κ = Vector{Vector{Any}}(undef, m_cam)
    dκ = [Vector{Vector{Any}}(undef, 4) for _ in 1:m_cam]
    for i in 1:m_cam
        Ci = cams[i]
        c1 = _mat_vec(Ci, x1)
        c2 = _mat_vec(Ci, x2)
        e3 = Ci[:, 3]
        e4 = Ci[:, 4]
        κ[i] = _cross(c1, c2)
        dκ[i][1] = _cross(e3, c2) # ∂κ_i / ∂v11
        dκ[i][2] = _cross(e4, c2) # ∂κ_i / ∂v12
        dκ[i][3] = _cross(c1, e3) # ∂κ_i / ∂v21
        dκ[i][4] = _cross(c1, e4) # ∂κ_i / ∂v22
    end

    eqs = Any[]
    for a in 1:4
        s = sum(
            2 * ts[i] * _dot([ts[i] * κ[i][r] - u[3 * (i - 1) + r] for r in 1:3], dκ[i][a])
                for i in 1:m_cam
        )
        push!(eqs, s)
    end
    for i in 1:m_cam
        push!(eqs, 2 * _dot([ts[i] * κ[i][r] - u[3 * (i - 1) + r] for r in 1:3], κ[i]))
    end
    F = _make_sys(eqs, vars, u, Variable, System)

    # Exact generic normal-space seed p0 = Φ(x0) + η (non-conjugating!)
    x0 = _rc(rng, 4 + m_cam)
    x1_0 = ComplexF64[1, 0, x0[1], x0[2]]
    x2_0 = ComplexF64[0, 1, x0[3], x0[4]]
    Φ0 = zeros(ComplexF64, 3 * m_cam)
    JΦ = zeros(ComplexF64, 3 * m_cam, 4 + m_cam)
    for i in 1:m_cam
        Ci = ComplexF64.(cams[i])
        c1 = Ci * x1_0
        c2 = Ci * x2_0
        e3 = Ci[:, 3]
        e4 = Ci[:, 4]
        ki = _cross(c1, c2)
        ti = x0[4 + i]
        rows = (3 * (i - 1) + 1):(3 * i)
        Φ0[rows] = ti .* ki
        JΦ[rows, 1] = ti .* _cross(e3, c2)
        JΦ[rows, 2] = ti .* _cross(e4, c2)
        JΦ[rows, 3] = ti .* _cross(c1, e3)
        JΦ[rows, 4] = ti .* _cross(c1, e4)
        JΦ[rows, 4 + i] = ki
    end
    w = _rc(rng, 3 * m_cam)
    η = w - JΦ * ((transpose(JΦ) * JΦ) \ (transpose(JΦ) * w))
    p0 = Φ0 + η
    p1 = _rc(rng, 3 * m_cam)

    return (;
        F, m = 15, n = 15, k = 33,
        x0, p0, p1,
        expected_roots = 187_406, expected_orbits = 187_406,
        is_lower_bound = true,
        symmetry_spec = nothing,
        needs_quotient_dedup = false,
        extra = Dict{Symbol, Any}(:cameras => cams),
    )
end

# ---------------------------------------------------------------------------
# A9. cegm_gr38_scattering (2012.05041, 8×8, k=48, 188,112 roots) — USES symbolic_det!
# ---------------------------------------------------------------------------
const _CEGM_GR38_EQ14 = Dict{NTuple{3, Int}, Int}(
    (1, 3, 5) => 632, (2, 3, 5) => 5076, (1, 4, 5) => 6368, (2, 4, 5) => 619, (3, 4, 5) => 8083,
    (1, 3, 6) => 5762, (2, 3, 6) => 2099, (1, 4, 6) => 7767, (2, 4, 6) => 9208, (3, 4, 6) => 4889,
    (1, 5, 6) => 4412, (2, 5, 6) => 1024, (3, 5, 6) => 5988, (4, 5, 6) => 924,
    (1, 3, 7) => 3430, (2, 3, 7) => 1017, (1, 4, 7) => 6235, (2, 4, 7) => 8010, (3, 4, 7) => 9867,
    (1, 5, 7) => 2364, (2, 5, 7) => 9661, (3, 5, 7) => 7008, (4, 5, 7) => 4706, (1, 6, 7) => 2892,
    (2, 6, 7) => 7670, (3, 6, 7) => 5769, (4, 6, 7) => 3188, (5, 6, 7) => 9696,
    (1, 3, 8) => 6264, (2, 3, 8) => 5878, (1, 4, 8) => 1442, (2, 4, 8) => 1501, (3, 4, 8) => 4225,
    (1, 5, 8) => 579, (2, 5, 8) => 7524, (3, 5, 8) => 394, (4, 5, 8) => 878, (1, 6, 8) => 7684,
    (2, 6, 8) => 5985, (3, 6, 8) => 9306, (4, 6, 8) => 8429, (5, 6, 8) => 648, (1, 7, 8) => 697,
    (2, 7, 8) => 8414, (3, 7, 8) => 3151, (4, 7, 8) => 369, (5, 7, 8) => 3176, (6, 7, 8) => 8649,
)

function build_cegm_gr38_scattering(Variable, System; det_fn = nothing, rng = MersenneTwister(1))
    dfn = _resolve_det_fn(Variable, det_fn)
    xs = [Variable(Symbol("x_", a)) for a in 1:4]
    ys = [Variable(Symbol("y_", a)) for a in 1:4]
    vars = vcat(xs, ys)

    # Eq. (11) gauge-fixed 3 × 8 matrix M(x, y)
    M = Any[
        0   0  1  1   1     1     1     1;
        0  -1  0  1  xs[1] xs[2] xs[3] xs[4];
        1   0  0  1  ys[1] ys[2] ys[3] ys[4]
    ]

    const_triples = Set([(1, 2, 3), (1, 2, 4), (1, 2, 5), (1, 2, 6), (1, 2, 7), (1, 2, 8), (1, 3, 4), (2, 3, 4)])
    triples = NTuple{3, Int}[]
    for comb in _combinations(8, 3)
        t = (comb[1], comb[2], comb[3])
        t in const_triples || push!(triples, t)
    end
    @assert length(triples) == 48

    s_params = [Variable(Symbol("s_", t[1], t[2], t[3])) for t in triples]
    # 48 first-class 3 × 3 `symbolic_det` Plücker minors!
    p_minors = Any[_sym_det(M[:, collect(t)], dfn) for t in triples]

    # Exact cofactors for ∂p_I/∂x_a (entry (2, 4+a)) and ∂p_I/∂y_a (entry (3, 4+a))
    eqs = Any[]
    for a in 1:4
        col = 4 + a
        terms = Any[]
        for (idx, t) in enumerate(triples)
            pos = findfirst(==(col), t)
            pos === nothing && continue
            other_cols = [t[r] for r in 1:3 if r != pos]
            cof = _det2(M[[1, 3], other_cols])
            if isodd(2 + pos)
                cof = -cof
            end
            push!(terms, s_params[idx] * cof / p_minors[idx])
        end
        push!(eqs, sum(terms))
    end
    for a in 1:4
        col = 4 + a
        terms = Any[]
        for (idx, t) in enumerate(triples)
            pos = findfirst(==(col), t)
            pos === nothing && continue
            other_cols = [t[r] for r in 1:3 if r != pos]
            cof = _det2(M[[1, 2], other_cols])
            if isodd(3 + pos)
                cof = -cof
            end
            push!(terms, s_params[idx] * cof / p_minors[idx])
        end
        push!(eqs, sum(terms))
    end
    F = _make_sys(eqs, vars, s_params, Variable, System)

    # Exact closed-form seed solving for pivot weights s_{1,3,4+a} and s_{2,3,4+a}
    x0 = _rc(rng, 4)
    y0 = _rc(rng, 4)
    M0 = ComplexF64[
        0   0  1  1   1     1     1     1;
        0  -1  0  1  x0[1] x0[2] x0[3] x0[4];
        1   0  0  1  y0[1] y0[2] y0[3] y0[4]
    ]
    p0_vals = ComplexF64[det(M0[:, collect(t)]) for t in triples]
    t_idx = Dict{NTuple{3, Int}, Int}(triples[i] => i for i in eachindex(triples))
    pivots = Set(vcat([(1, 3, 4 + a) for a in 1:4], [(2, 3, 4 + a) for a in 1:4]))
    s0 = zeros(ComplexF64, 48)
    for (idx, t) in enumerate(triples)
        t in pivots || (s0[idx] = _rc(rng))
    end
    for a in 1:4
        col = 4 + a
        sx = zero(ComplexF64)
        sy = zero(ComplexF64)
        for (idx, t) in enumerate(triples)
            t in pivots && continue
            pos = findfirst(==(col), t)
            pos === nothing && continue
            other_cols = [t[r] for r in 1:3 if r != pos]
            cof_x = (isodd(2 + pos) ? -1 : 1) * _det2(M0[[1, 3], other_cols])
            cof_y = (isodd(3 + pos) ? -1 : 1) * _det2(M0[[1, 2], other_cols])
            sx += s0[idx] * cof_x / p0_vals[idx]
            sy += s0[idx] * cof_y / p0_vals[idx]
        end
        s0[t_idx[(1, 3, col)]] = -x0[a] * sx
        s0[t_idx[(2, 3, col)]] = -y0[a] * sy
    end
    p1 = _rc(rng, 48)
    p_eq14 = ComplexF64[_CEGM_GR38_EQ14[t] for t in triples]

    return (;
        F, m = 8, n = 8, k = 48,
        x0 = vcat(x0, y0), p0 = s0, p1,
        expected_roots = 188_112, expected_orbits = 188_112,
        is_lower_bound = false,
        symmetry_spec = nothing,
        needs_quotient_dedup = false,
        extra = Dict{Symbol, Any}(:p_real_eq14 => p_eq14, :triples => triples),
    )
end

# ---------------------------------------------------------------------------
# A10. watt1_sixbar_n7 (2005.00327, 60×60, k=20, 198,614 roots)
# ---------------------------------------------------------------------------
function _solve_circle_pair(u, ub, v, vb, w, wb)
    a = wb * u
    b = vb * v - ub * u - wb * w
    c = ub * w
    disc = sqrt(b^2 - 4 * a * c)
    t = (-b + disc) / (2 * a)
    s = (w - u * t) / v
    return (t, 1 / t, s, 1 / s)
end

function build_watt1_sixbar_n7(
        Variable, System; det_fn = nothing,
        rng = MersenneTwister(1), fixed::Symbol = :A, N::Int = 7
    )
    M = N - 1 # 6 displacements for N=7
    A, Ab = Variable(:A), Variable(:Ab)
    B, Bb = Variable(:B), Variable(:Bb)
    C, Cb = Variable(:C), Variable(:Cb)
    D, Db = Variable(:D), Variable(:Db)
    Fv, Fb = Variable(:F), Variable(:Fb)
    G, Gb = Variable(:G), Variable(:Gb)
    H, Hb = Variable(:H), Variable(:Hb)

    Th = [Variable(Symbol("Th_", j)) for j in 1:M]
    Thb = [Variable(Symbol("Thb_", j)) for j in 1:M]
    Ph = [Variable(Symbol("Ph_", j)) for j in 1:M]
    Phb = [Variable(Symbol("Phb_", j)) for j in 1:M]
    Ps = [Variable(Symbol("Ps_", j)) for j in 1:M]
    Psb = [Variable(Symbol("Psb_", j)) for j in 1:M]
    Om = [Variable(Symbol("Om_", j)) for j in 1:M]
    Omb = [Variable(Symbol("Omb_", j)) for j in 1:M]

    q = [Variable(Symbol("q_", j)) for j in 1:M]
    p = [Variable(Symbol("p_", j)) for j in 1:M]
    pb = [Variable(Symbol("pb_", j)) for j in 1:M]

    eqs = Any[]
    for j in 1:M
        # Loop 1: A -> C -> D -> B -> A
        push!(eqs, A + Th[j] * (C - A) - B - Ph[j] * (D - B) - Ps[j] * (C - D))
        push!(eqs, Ab + Thb[j] * (Cb - Ab) - Bb - Phb[j] * (Db - Bb) - Psb[j] * (Cb - Db))
        # Loop 2: B -> D -> G_j = q_j*G + p_j
        push!(eqs, B + Ph[j] * (D - B) + Ps[j] * (G - D) - q[j] * G - p[j])
        push!(eqs, q[j] * (Bb + Phb[j] * (Db - Bb) + Psb[j] * (Gb - Db) - pb[j]) - Gb)
        # Loop 3: B -> F -> H_j = q_j*H + p_j
        push!(eqs, B + Ph[j] * (Fv - B) + Om[j] * (H - Fv) - q[j] * H - p[j])
        push!(eqs, q[j] * (Bb + Phb[j] * (Fb - Bb) + Omb[j] * (Hb - Fb) - pb[j]) - Hb)
        # Unit circles
        push!(eqs, Th[j] * Thb[j] - 1)
        push!(eqs, Ph[j] * Phb[j] - 1)
        push!(eqs, Ps[j] * Psb[j] - 1)
        push!(eqs, Om[j] * Omb[j] - 1)
    end

    A0, Ab0 = _rc(rng), _rc(rng)
    B0, Bb0 = _rc(rng), _rc(rng)
    C0, Cb0 = _rc(rng), _rc(rng)
    D0, Db0 = _rc(rng), _rc(rng)
    F0, Fb0 = _rc(rng), _rc(rng)
    G0, Gb0 = _rc(rng), _rc(rng)
    H0, Hb0 = _rc(rng), _rc(rng)

    Th0 = ComplexF64[]; Thb0 = ComplexF64[]
    Ph0 = ComplexF64[]; Phb0 = ComplexF64[]
    Ps0 = ComplexF64[]; Psb0 = ComplexF64[]
    Om0 = ComplexF64[]; Omb0 = ComplexF64[]
    q0 = ComplexF64[]; p0_t = ComplexF64[]; pb0_t = ComplexF64[]

    for _ in 1:M
        ph = _rc(rng); phb = 1 / ph
        w1 = B0 - A0 + ph * (D0 - B0)
        wb1 = Bb0 - Ab0 + phb * (Db0 - Bb0)
        th, thb, ps, psb = _solve_circle_pair(C0 - A0, Cb0 - Ab0, D0 - C0, Db0 - Cb0, w1, wb1)
        Gj = B0 + ph * (D0 - B0) + ps * (G0 - D0)
        Gjb = Bb0 + phb * (Db0 - Bb0) + psb * (Gb0 - Db0)
        Fj = B0 + ph * (F0 - B0)
        Fjb = Bb0 + phb * (Fb0 - Bb0)
        om, omb, qj, qjb = _solve_circle_pair(H0 - F0, Hb0 - Fb0, G0 - H0, Gb0 - Hb0, Gj - Fj, Gjb - Fjb)
        pj = Gj - qj * G0
        pbj = Gjb - qjb * Gb0
        push!(Th0, th); push!(Thb0, thb)
        push!(Ph0, ph); push!(Phb0, phb)
        push!(Ps0, ps); push!(Psb0, psb)
        push!(Om0, om); push!(Omb0, omb)
        push!(q0, qj); push!(p0_t, pj); push!(pb0_t, pbj)
    end

    rot_vars = vcat(Th, Thb, Ph, Phb, Ps, Psb, Om, Omb)
    rot_vals = vcat(Th0, Thb0, Ph0, Phb0, Ps0, Psb0, Om0, Omb0)
    pose_params = vcat(q, p, pb)
    pose_vals = vcat(q0, p0_t, pb0_t)

    if fixed === :A
        vars = vcat([B, Bb, C, Cb, D, Db, Fv, Fb, G, Gb, H, Hb], rot_vars)
        params = vcat([A, Ab], pose_params)
        x0 = vcat([B0, Bb0, C0, Cb0, D0, Db0, F0, Fb0, G0, Gb0, H0, Hb0], rot_vals)
        p0 = vcat([A0, Ab0], pose_vals)
    elseif fixed === :B
        vars = vcat([A, Ab, C, Cb, D, Db, Fv, Fb, G, Gb, H, Hb], rot_vars)
        params = vcat([B, Bb], pose_params)
        x0 = vcat([A0, Ab0, C0, Cb0, D0, Db0, F0, Fb0, G0, Gb0, H0, Hb0], rot_vals)
        p0 = vcat([B0, Bb0], pose_vals)
    elseif fixed === :AB
        vars = vcat([C, Cb, D, Db, Fv, Fb, G, Gb, H, Hb], rot_vars)
        params = vcat([A, Ab, B, Bb], pose_params)
        x0 = vcat([C0, Cb0, D0, Db0, F0, Fb0, G0, Gb0, H0, Hb0], rot_vals)
        p0 = vcat([A0, Ab0, B0, Bb0], pose_vals)
    else
        throw(ArgumentError("fixed must be :A, :B, or :AB, got :$fixed"))
    end

    F_sys = _make_sys(eqs, vars, params, Variable, System)
    p1 = _rc(rng, length(params))
    exp_cnt = (N == 7 && fixed === :A) ? 198_614 : (N == 6 && fixed === :AB ? 5_754 : 198_614)

    return (;
        F = F_sys, m = length(eqs), n = length(vars), k = length(params),
        x0, p0, p1,
        expected_roots = exp_cnt, expected_orbits = exp_cnt,
        is_lower_bound = false,
        symmetry_spec = nothing,
        needs_quotient_dedup = false,
        extra = Dict{Symbol, Any}(:fixed => fixed, :N => N),
    )
end

# ---------------------------------------------------------------------------
# A11. tensor_singular_tuples_6_8_13 (2206.08606, 27×27, k=624, 201,536 roots)
# ---------------------------------------------------------------------------
function build_tensor_singular_tuples_6_8_13(Variable, System; det_fn = nothing, rng = MersenneTwister(1))
    n1, n2, n3 = 6, 8, 13
    x1_free = [Variable(Symbol("x1_", j)) for j in 2:n1]
    x2_free = [Variable(Symbol("x2_", j)) for j in 2:n2]
    x3_free = [Variable(Symbol("x3_", j)) for j in 2:n3]
    λ1, λ2, λ3 = Variable(:lambda_1), Variable(:lambda_2), Variable(:lambda_3)
    vars = vcat(x1_free, x2_free, x3_free, [λ1, λ2, λ3])

    x1 = Any[1, x1_free...]
    x2 = Any[1, x2_free...]
    x3 = Any[1, x3_free...]

    U = [Variable(Symbol("u_", i, "_", j, "_", k)) for i in 1:n1, j in 1:n2, k in 1:n3]
    params = vec(U)

    eqs = Any[]
    for j1 in 1:n1
        s = sum(U[j1, j2, j3] * x2[j2] * x3[j3] for j2 in 1:n2, j3 in 1:n3)
        push!(eqs, s - λ1 * x1[j1])
    end
    for j2 in 1:n2
        s = sum(U[j1, j2, j3] * x1[j1] * x3[j3] for j1 in 1:n1, j3 in 1:n3)
        push!(eqs, s - λ2 * x2[j2])
    end
    for j3 in 1:n3
        s = sum(U[j1, j2, j3] * x1[j1] * x2[j2] for j1 in 1:n1, j2 in 1:n2)
        push!(eqs, s - λ3 * x3[j3])
    end
    F = _make_sys(eqs, vars, params, Variable, System)

    # Closed-form generic tensor projection seed (non-conjugating!)
    x1_0 = vcat(ComplexF64[1.0], _rc(rng, n1 - 1))
    x2_0 = vcat(ComplexF64[1.0], _rc(rng, n2 - 1))
    x3_0 = vcat(ComplexF64[1.0], _rc(rng, n3 - 1))
    R = _rc(rng, n1, n2, n3)
    q1 = _dot(x1_0, x1_0)
    q2 = _dot(x2_0, x2_0)
    q3 = _dot(x3_0, x3_0)
    v1 = [sum(R[j1, j2, j3] * x2_0[j2] * x3_0[j3] for j2 in 1:n2, j3 in 1:n3) for j1 in 1:n1]
    v2 = [sum(R[j1, j2, j3] * x1_0[j1] * x3_0[j3] for j1 in 1:n1, j3 in 1:n3) for j2 in 1:n2]
    v3 = [sum(R[j1, j2, j3] * x1_0[j1] * x2_0[j2] for j1 in 1:n1, j2 in 1:n2) for j3 in 1:n3]
    μ = _dot(x1_0, v1)
    λ1_0, λ2_0, λ3_0 = μ / q1, μ / q2, μ / q3
    w1 = v1 .- λ1_0 .* x1_0
    w2 = v2 .- λ2_0 .* x2_0
    w3 = v3 .- λ3_0 .* x3_0
    U0 = Array{ComplexF64, 3}(undef, n1, n2, n3)
    for j1 in 1:n1, j2 in 1:n2, j3 in 1:n3
        U0[j1, j2, j3] = R[j1, j2, j3] -
            w1[j1] * x2_0[j2] * x3_0[j3] / (q2 * q3) -
            x1_0[j1] * w2[j2] * x3_0[j3] / (q1 * q3) -
            x1_0[j1] * x2_0[j2] * w3[j3] / (q1 * q2)
    end
    x0 = vcat(x1_0[2:end], x2_0[2:end], x3_0[2:end], ComplexF64[λ1_0, λ2_0, λ3_0])
    p0 = vec(U0)
    p1 = _rc(rng, length(params))

    return (;
        F, m = 27, n = 27, k = 624,
        x0, p0, p1,
        expected_roots = 201_536, expected_orbits = 201_536,
        is_lower_bound = false,
        symmetry_spec = nothing,
        needs_quotient_dedup = false,
        extra = Dict{Symbol, Any}(),
    )
end

# Helper for identifiable secant varieties σ_{r; n1, n2, n3}
function _build_tensor_secant(
        Variable, System, r::Int, n1::Int, n2::Int, n3::Int,
        fix_seed::Int, exp_orbits::Int; rng = MersenneTwister(1)
    )
    dim_T = n1 * n2 * n3
    blk_len = (n1 - 1) + (n2 - 1) + n3
    n_vars = r * blk_len
    codim = dim_T - n_vars
    @assert codim > 0

    fix_rng = MersenneTwister(fix_seed)
    A_fix = _rc(fix_rng, n_vars, codim) # L = [I_{n_vars}  -A_fix]

    vars = Any[]
    blocks = Vector{Vector{Int}}()
    a_vecs = Vector{Vector{Any}}(undef, r)
    b_vecs = Vector{Vector{Any}}(undef, r)
    c_vecs = Vector{Vector{Any}}(undef, r)
    for t in 1:r
        start_i = length(vars) + 1
        av = Any[1, (Variable(Symbol("a_", t, "_", j)) for j in 2:n1)...]
        bv = Any[1, (Variable(Symbol("b_", t, "_", j)) for j in 2:n2)...]
        cv = Any[(Variable(Symbol("c_", t, "_", j)) for j in 1:n3)...]
        append!(vars, av[2:end]); append!(vars, bv[2:end]); append!(vars, cv)
        push!(blocks, collect(start_i:length(vars)))
        a_vecs[t] = av; b_vecs[t] = bv; c_vecs[t] = cv
    end

    T_flat = Any[]
    for j3 in 1:n3, j2 in 1:n2, j1 in 1:n1
        push!(T_flat, sum(a_vecs[t][j1] * b_vecs[t][j2] * c_vecs[t][j3] for t in 1:r))
    end
    rhs = [Variable(Symbol("rhs_", i)) for i in 1:n_vars]
    eqs = Any[
        T_flat[i] - sum(A_fix[i, q] * T_flat[n_vars + q] for q in 1:codim) - rhs[i]
            for i in 1:n_vars
    ]
    F = _make_sys(eqs, vars, rhs, Variable, System)

    function eval_T_flat(xv::AbstractVector{ComplexF64})
        T = zeros(ComplexF64, n1, n2, n3)
        for t in 1:r
            off = (t - 1) * blk_len
            av = vcat(ComplexF64[1.0], xv[(off + 1):(off + n1 - 1)])
            bv = vcat(ComplexF64[1.0], xv[(off + n1):(off + n1 + n2 - 2)])
            cv = xv[(off + n1 + n2 - 1):(off + blk_len)]
            for j3 in 1:n3, j2 in 1:n2, j1 in 1:n1
                T[j1, j2, j3] += av[j1] * bv[j2] * cv[j3]
            end
        end
        return vec(T)
    end

    x0 = _rc(rng, n_vars)
    T0_flat = eval_T_flat(x0)
    p0 = T0_flat[1:n_vars] .- A_fix * T0_flat[(n_vars + 1):end]
    p1 = _rc(rng, n_vars)
    # O(1) S_r-invariant fingerprint (last `codim` tensor entries uniquely identify orbit!)
    orbit_fp = xv -> eval_T_flat(xv)[(n_vars + 1):end]
    ord = factorial(r)
    return (;
        F, m = n_vars, n = n_vars, k = n_vars,
        x0, p0, p1,
        expected_roots = exp_orbits * ord,
        expected_orbits = exp_orbits,
        is_lower_bound = false,
        symmetry_spec = (kind = :blocks, blocks = blocks, max_orbit = ord, expand_orbits = false),
        needs_quotient_dedup = false,
        extra = Dict{Symbol, Any}(:A_fix => A_fix, :orbit_fingerprint => orbit_fp),
    )
end

# ---------------------------------------------------------------------------
# A12. secant_sigma6_3_4_6 (1305.0779, 66×66, k=66, 206,472 S_6 orbits)
# ---------------------------------------------------------------------------
function build_secant_sigma6_3_4_6(Variable, System; det_fn = nothing, rng = MersenneTwister(1))
    return _build_tensor_secant(Variable, System, 6, 3, 4, 6, 13050779, 206_472; rng)
end

# ---------------------------------------------------------------------------
# A13. tensor_decomp_4_5_7 (1501.00090, 140×140, k=140, >= 222,556 S_10 orbits)
# ---------------------------------------------------------------------------
function build_tensor_decomp_4_5_7(Variable, System; det_fn = nothing, rng = MersenneTwister(1))
    r, n1, n2, n3 = 10, 4, 5, 7
    blk_len = (n1 - 1) + (n2 - 1) + n3 # 14
    n_vars = r * blk_len               # 140

    vars = Any[]
    a_vecs = Vector{Vector{Any}}(undef, r)
    b_vecs = Vector{Vector{Any}}(undef, r)
    c_vecs = Vector{Vector{Any}}(undef, r)
    for t in 1:r
        av = Any[1, (Variable(Symbol("a_", t, "_", j)) for j in 2:n1)...]
        bv = Any[1, (Variable(Symbol("b_", t, "_", j)) for j in 2:n2)...]
        cv = Any[(Variable(Symbol("c_", t, "_", j)) for j in 1:n3)...]
        append!(vars, av[2:end]); append!(vars, bv[2:end]); append!(vars, cv)
        a_vecs[t] = av; b_vecs[t] = bv; c_vecs[t] = cv
    end

    T_params = [Variable(Symbol("T_", p, "_", q, "_", s)) for p in 1:n1, q in 1:n2, s in 1:n3]
    params = vec(T_params)
    eqs = Any[]
    for s in 1:n3, q in 1:n2, p in 1:n1
        push!(eqs, sum(a_vecs[t][p] * b_vecs[t][q] * c_vecs[t][s] for t in 1:r) - T_params[p, q, s])
    end
    F = _make_sys(eqs, vars, params, Variable, System)

    x0 = _rc(rng, n_vars)
    T0 = zeros(ComplexF64, n1, n2, n3)
    for t in 1:r
        off = (t - 1) * blk_len
        av = vcat(ComplexF64[1.0], x0[(off + 1):(off + 3)])
        bv = vcat(ComplexF64[1.0], x0[(off + 4):(off + 7)])
        cv = x0[(off + 8):(off + 14)]
        for s in 1:n3, q in 1:n2, p in 1:n1
            T0[p, q, s] += av[p] * bv[q] * cv[s]
        end
    end
    p0 = vec(T0)
    p1 = _rc(rng, n_vars)

    # O(10) S_10-invariant power-sum fingerprint (NEVER enumerate 10! = 3,628,800 orbits!)
    w_fp = _rc(MersenneTwister(150100090), blk_len)
    orbit_fp = function (xv::AbstractVector{ComplexF64})
        ss = ComplexF64[_dot(w_fp, @view xv[((t - 1) * blk_len + 1):(t * blk_len)]) for t in 1:r]
        return ComplexF64[sum(ss), sum(s -> s^2, ss), sum(s -> s^3, ss)]
    end

    return (;
        F, m = 140, n = 140, k = 140,
        x0, p0, p1,
        expected_roots = 222_556,  # lower bound on S_10 orbits (total ordered >= 8.076e11)
        expected_orbits = 222_556,
        is_lower_bound = true,
        symmetry_spec = nothing,   # 10! too large for explicit BFS; requires quotient dedup
        needs_quotient_dedup = true,
        extra = Dict{Symbol, Any}(
            :symmetry_order => factorial(10),
            :blocks => [collect(((t - 1) * blk_len + 1):(t * blk_len)) for t in 1:r],
            :orbit_fingerprint => orbit_fp,
        ),
    )
end

# ---------------------------------------------------------------------------
# A14. gaussian_mixture_4_moments (1612.08807, 12×12, k=12, 248,400 roots = 10,350 S_4 orbits)
# ---------------------------------------------------------------------------
function build_gaussian_mixture_4_moments(Variable, System; det_fn = nothing, rng = MersenneTwister(1))
    # 4 blocks (w_i, mu_i, v_i) where v_i = sigma_i^2 (variance, avoiding 2^4 sign flips!)
    vars = Any[]
    ws = Any[]; μs = Any[]; vs = Any[]
    blocks = Vector{Vector{Int}}()
    for i in 1:4
        wi = Variable(Symbol("w_", i))
        μi = Variable(Symbol("mu_", i))
        vi = Variable(Symbol("v_", i))
        push!(ws, wi); push!(μs, μi); push!(vs, vi)
        start_i = length(vars) + 1
        append!(vars, (wi, μi, vi))
        push!(blocks, collect(start_i:(start_i + 2)))
    end
    m_params = [Variable(Symbol("m_", ℓ)) for ℓ in 0:11]

    # Univariate Gaussian raw moment recurrence M_0=1, M_1=μ, M_ℓ = μ*M_{ℓ-1} + (ℓ-1)*v*M_{ℓ-2}
    function gauss_moments(μ, v)
        M = Vector{Any}(undef, 12)
        M[1] = 1
        M[2] = μ
        for ℓ in 2:11
            M[ℓ + 1] = μ * M[ℓ] + (ℓ - 1) * v * M[ℓ - 1]
        end
        return M
    end

    M_sym = [gauss_moments(μs[i], vs[i]) for i in 1:4]
    eqs = Any[sum(ws[i] * M_sym[i][ℓ + 1] for i in 1:4) - m_params[ℓ + 1] for ℓ in 0:11]
    F = _make_sys(eqs, vars, m_params, Variable, System)

    x0 = _rc(rng, 12)
    p0 = zeros(ComplexF64, 12)
    for i in 1:4
        wi, μi, vi = x0[3 * (i - 1) + 1], x0[3 * (i - 1) + 2], x0[3 * (i - 1) + 3]
        Mi = gauss_moments(μi, vi)
        for ℓ in 0:11
            p0[ℓ + 1] += wi * Mi[ℓ + 1]
        end
    end
    p1 = _rc(rng, 12)

    return (;
        F, m = 12, n = 12, k = 12,
        x0, p0, p1,
        expected_roots = 248_400, expected_orbits = 10_350,
        is_lower_bound = false,
        symmetry_spec = (kind = :blocks, blocks = blocks, max_orbit = 24, expand_orbits = true),
        needs_quotient_dedup = false,
        extra = Dict{Symbol, Any}(),
    )
end

# ---------------------------------------------------------------------------
# A15. cc_spinor_splus_n7 (2505.17276, 22×22, k=1177, 318,118 roots)
# ---------------------------------------------------------------------------
function build_cc_spinor_splus_n7(Variable, System; det_fn = nothing, rng = MersenneTwister(1))
    # Even-parity Fock subspace of C^7: |I| ∈ {0, 2, 4, 6} -> 1 + 21 + 35 + 7 = 64 coords
    sub0 = _combinations(7, 0) # 1
    sub2 = _combinations(7, 2) # 21
    sub4 = _combinations(7, 4) # 35
    sub6 = _combinations(7, 6) # 7
    even_basis = vcat(sub0, sub2, sub4, sub6)
    N = length(even_basis) # 64
    active_idx = collect(1:22) # ∅ and all 21 pairs

    t_vars = [Variable(Symbol("t_", p[1], "_", p[2])) for p in sub2]
    λ = Variable(:lambda)
    vars = vcat(t_vars, [λ])
    pair_map = Dict{Tuple{Int, Int}, Any}((sub2[k][1], sub2[k][2]) => t_vars[k] for k in eachindex(sub2))

    function build_pfaffians(pmap)
        pf = Any[]
        push!(pf, 1) # |I| = 0
        for I in sub2
            push!(pf, pmap[(I[1], I[2])])
        end
        pf4_map = Dict{NTuple{4, Int}, Any}()
        for I in sub4
            i, j, k, l = I[1], I[2], I[3], I[4]
            val = pmap[(i, j)] * pmap[(k, l)] - pmap[(i, k)] * pmap[(j, l)] + pmap[(i, l)] * pmap[(j, k)]
            pf4_map[(i, j, k, l)] = val
            push!(pf, val)
        end
        for I in sub6
            acc = nothing
            for r in 2:6
                rem = Tuple(I[s] for s in 2:6 if s != r)
                term = pmap[(I[1], I[r])] * pf4_map[rem]
                if isodd(r)
                    term = -term
                end
                acc = acc === nothing ? term : acc + term
            end
            push!(pf, acc)
        end
        return pf
    end

    ψ = build_pfaffians(pair_map)
    pairs = _cc_active_sym_pairs(N, active_idx) # 1177 params
    H_map = Dict{Tuple{Int, Int}, Any}()
    params = Any[]
    for (i, j) in pairs
        hv = Variable(Symbol("h_", i, "_", j))
        push!(params, hv)
        H_map[(i, j)] = hv
        H_map[(j, i)] = hv
    end
    eqs = Any[sum(H_map[(i, j)] * ψ[j] for j in 1:N) - λ * ψ[i] for i in active_idx]
    F = _make_sys(eqs, vars, params, Variable, System)

    t0 = _rc(rng, 21)
    λ0 = _rc(rng)
    pmap0 = Dict{Tuple{Int, Int}, ComplexF64}((sub2[k][1], sub2[k][2]) => t0[k] for k in eachindex(sub2))
    v0 = ComplexF64[ComplexF64(v) for v in build_pfaffians(pmap0)]
    H0 = _cc_symmetric_H_seed(rng, N, active_idx, v0, λ0)
    p0 = ComplexF64[H0[i, j] for (i, j) in pairs]
    p1 = _rc(rng, length(pairs))

    return (;
        F, m = 22, n = 22, k = length(pairs),
        x0 = vcat(t0, [λ0]), p0, p1,
        expected_roots = 318_118, expected_orbits = 318_118,
        is_lower_bound = false,
        symmetry_spec = nothing,
        needs_quotient_dedup = false,
        extra = Dict{Symbol, Any}(),
    )
end

# ---------------------------------------------------------------------------
# A16. chy_scattering_m012 (2012.05041, 9×9, k=54, 362,880 = 9! roots)
# ---------------------------------------------------------------------------
function build_chy_scattering_m012(Variable, System; det_fn = nothing, rng = MersenneTwister(1))
    n = 9
    x = [Variable(Symbol("x_", a)) for a in 1:n]
    s0 = [Variable(Symbol("s0_", a)) for a in 1:n]
    s1 = [Variable(Symbol("s1_", a)) for a in 1:n]
    sab_map = Dict{Tuple{Int, Int}, Any}()
    sab_list = Any[]
    sab_pairs = Tuple{Int, Int}[]
    for a in 1:n, b in (a + 1):n
        sv = Variable(Symbol("s_", a, "_", b))
        sab_map[(a, b)] = sv
        push!(sab_list, sv)
        push!(sab_pairs, (a, b))
    end
    params = vcat(s0, s1, sab_list) # 9 + 9 + 36 = 54

    eqs = Any[]
    for a in 1:n
        s = s0[a] / x[a] + s1[a] / (x[a] - 1) +
            sum(sab_map[(min(a, b), max(a, b))] / (x[a] - x[b]) for b in 1:n if b != a)
        push!(eqs, s)
    end
    F = _make_sys(eqs, x, params, Variable, System)

    x0 = _rc(rng, n)
    s1_0 = _rc(rng, n)
    sab_0 = Dict{Tuple{Int, Int}, ComplexF64}(pr => _rc(rng) for pr in sab_pairs)
    s0_0 = ComplexF64[
        -x0[a] * (
            s1_0[a] / (x0[a] - 1) +
                sum(sab_0[(min(a, b), max(a, b))] / (x0[a] - x0[b]) for b in 1:n if b != a)
        )
            for a in 1:n
    ]
    p0 = vcat(s0_0, s1_0, ComplexF64[sab_0[pr] for pr in sab_pairs])
    p1 = _rc(rng, 54)
    p_all_real = ones(ComplexF64, 54) # Varchenko: all 362,880 roots real for any s > 0!

    return (;
        F, m = 9, n = 9, k = 54,
        x0, p0, p1,
        expected_roots = 362_880, expected_orbits = 362_880,
        is_lower_bound = false,
        symmetry_spec = nothing,
        needs_quotient_dedup = false,
        extra = Dict{Symbol, Any}(:p_all_real => p_all_real),
    )
end

# ===========================================================================
# TIER B BUILDERS (10 Systems: 460k – 1.85M isolated complex solutions)
# ===========================================================================

# ---------------------------------------------------------------------------
# B1. rayleigh_ritz_determinantal (2512.06939, 21×21, k=325, 460,351 roots)
# ---------------------------------------------------------------------------
function build_rayleigh_ritz_determinantal(Variable, System; det_fn = nothing, rng = MersenneTwister(1))
    # Rank <= 3 in 5 × 5 matrices: Ψ(B, C) = [I_3; B] * C, C[1,1] = 1 -> 20 chart vars + λ
    B = [Variable(Symbol("b_", i, "_", j)) for i in 1:2, j in 1:3]
    C_free = Any[]
    C = Matrix{Any}(undef, 3, 5)
    for j in 1:5, i in 1:3
        if i == 1 && j == 1
            C[i, j] = 1
        else
            cv = Variable(Symbol("c_", i, "_", j))
            C[i, j] = cv
            push!(C_free, cv)
        end
    end
    λ = Variable(:lambda)
    x_vars = vcat(vec(B), C_free) # 6 + 14 = 20
    vars = vcat(x_vars, [λ])

    function build_psi_and_jac(Bmat, Cmat)
        # Rows 1..3 = Cmat, rows 4..5 = Bmat * Cmat (column-major vec of 5 × 5 -> length 25)
        BC = _mat_mul(Bmat, Cmat)
        Ψ = Matrix{Any}(undef, 5, 5)
        for j in 1:5
            for i in 1:3
                Ψ[i, j] = Cmat[i, j]
            end
            for i in 1:2
                Ψ[3 + i, j] = BC[i, j]
            end
        end
        ψ = vec(Ψ)
        # Exact sparse analytical derivatives ∂ψ/∂x_k (length 20, each column as Vector{Any})
        dψ = Vector{Vector{Any}}()
        # 1..6: vec(B) in column-major order (r in 1:2, c in 1:3)
        for c in 1:3, r in 1:2
            col = Any[0 for _ in 1:25]
            for j in 1:5
                col[(j - 1) * 5 + (3 + r)] = Cmat[c, j]
            end
            push!(dψ, col)
        end
        # 7..20: C_free in column-major order skipping (1,1)
        for j in 1:5, i in 1:3
            (i == 1 && j == 1) && continue
            col = Any[0 for _ in 1:25]
            col[(j - 1) * 5 + i] = 1
            col[(j - 1) * 5 + 4] = Bmat[1, i]
            col[(j - 1) * 5 + 5] = Bmat[2, i]
            push!(dψ, col)
        end
        return ψ, dψ
    end

    ψ, dψ = build_psi_and_jac(B, C)
    N = 25
    H = Matrix{Any}(undef, N, N)
    params = Any[]
    for i in 1:N, j in i:N
        hv = Variable(Symbol("h_", i, "_", j))
        H[i, j] = hv
        H[j, i] = hv
        push!(params, hv)
    end
    # w = (H - λ I) ψ
    w = Any[sum(H[i, j] * ψ[j] for j in 1:N) - λ * ψ[i] for i in 1:N]

    eqs = Any[_dot(ψ, w)]
    for k in 1:20
        terms = Any[w[i] * dψ[k][i] for i in 1:N if dψ[k][i] !== 0]
        push!(eqs, sum(terms))
    end
    F = _make_sys(eqs, vars, params, Variable, System)

    # Exact rank-2 complex-symmetric projection seed
    B0 = _rc(rng, 2, 3)
    C0_free = _rc(rng, 14)
    C0 = Matrix{ComplexF64}(undef, 3, 5)
    idx_c = 0
    for j in 1:5, i in 1:3
        if i == 1 && j == 1
            C0[i, j] = 1.0
        else
            idx_c += 1
            C0[i, j] = C0_free[idx_c]
        end
    end
    λ0 = _rc(rng)
    ψ0_any, dψ0_any = build_psi_and_jac(B0, C0)
    v0 = ComplexF64[ComplexF64(val) for val in ψ0_any]
    J0 = Matrix{ComplexF64}(undef, N, 20)
    for k in 1:20, i in 1:N
        J0[i, k] = ComplexF64(dψ0_any[k][i])
    end
    H0 = _rayleigh_ritz_seed_H(rng, v0, J0, λ0)
    p0 = _pack_sym_upper(H0)
    p1 = _rc(rng, length(params))

    return (;
        F, m = 21, n = 21, k = 325,
        x0 = vcat(vec(B0), C0_free, [λ0]), p0, p1,
        expected_roots = 460_351, expected_orbits = 460_351,
        is_lower_bound = false,
        symmetry_spec = nothing,
        needs_quotient_dedup = false,
        extra = Dict{Symbol, Any}(),
    )
end

# ---------------------------------------------------------------------------
# B2. rolling_shutter_scanline_532k (2506.22069, 89×89, k=105, 532,000+ roots)
# ---------------------------------------------------------------------------
function build_rolling_shutter_scanline_532k(Variable, System; det_fn = nothing, rng = MersenneTwister(1))
    m_cam, n_lines = 15, 5
    # Rotations R_{y,i} for i=2..15 (28 vars)
    cs = [Variable(Symbol("c_", i)) for i in 2:m_cam]
    ss = [Variable(Symbol("s_", i)) for i in 2:m_cam]
    # Camera centers: C1 = [0,0,0], C2 = [1, C22, C23], C_i = [Ci1,Ci2,Ci3] (41 vars)
    C2_vars = [Variable(:C_2_2), Variable(:C_2_3)]
    C_rest = [Variable(Symbol("C_", i, "_", r)) for r in 1:3, i in 3:m_cam]
    # 5 generic 3D lines: L0_j = [a_j, b_j, 0], Ld_j = [u_j, v_j, 1] (20 vars)
    La = [Variable(Symbol("La_", j)) for j in 1:n_lines]
    Lb = [Variable(Symbol("Lb_", j)) for j in 1:n_lines]
    Lu = [Variable(Symbol("Lu_", j)) for j in 1:n_lines]
    Lv = [Variable(Symbol("Lv_", j)) for j in 1:n_lines]
    vars = vcat(cs, ss, C2_vars, vec(C_rest), La, Lb, Lu, Lv) # 28 + 2 + 39 + 20 = 89

    # 105 unconstrained collinear scanline parameters: α_i (15), β_i (15), x̃_{i,j} (75)
    α = [Variable(Symbol("alpha_", i)) for i in 1:m_cam]
    β = [Variable(Symbol("beta_", i)) for i in 1:m_cam]
    xt = [Variable(Symbol("xt_", i, "_", j)) for i in 1:m_cam, j in 1:n_lines]
    params = vcat(α, β, vec(xt))

    eqs = Any[]
    for idx in 1:(m_cam - 1)
        push!(eqs, cs[idx]^2 + ss[idx]^2 - 1)
    end
    for i in 1:m_cam
        Ri = if i == 1
            Any[1 0 0; 0 1 0; 0 0 1]
        else
            ci, si = cs[i - 1], ss[i - 1]
            Any[ci 0 si; 0 1 0; -si 0 ci]
        end
        Ci = if i == 1
            Any[0, 0, 0]
        elseif i == 2
            Any[1, C2_vars[1], C2_vars[2]]
        else
            Any[C_rest[1, i - 2], C_rest[2, i - 2], C_rest[3, i - 2]]
        end
        for j in 1:n_lines
            L0j = Any[La[j], Lb[j], 0]
            Ldj = Any[Lu[j], Lv[j], 1]
            diff = Any[L0j[r] - Ci[r] for r in 1:3]
            h = _mat_vec(Ri, _cross(Ldj, diff))
            pij = Any[xt[i, j], α[i] * xt[i, j] + β[i], 1]
            push!(eqs, _dot(pij, h))
        end
    end
    F = _make_sys(eqs, vars, params, Variable, System)

    # Exact closed-form seed
    ts0 = _rc(rng, m_cam - 1)
    cs0 = ComplexF64[(1 - t^2) / (1 + t^2) for t in ts0]
    ss0 = ComplexF64[2 * t / (1 + t^2) for t in ts0]
    C2_0 = _rc(rng, 2)
    C_rest0 = _rc(rng, 3, m_cam - 2)
    La0 = _rc(rng, n_lines); Lb0 = _rc(rng, n_lines)
    Lu0 = _rc(rng, n_lines); Lv0 = _rc(rng, n_lines)
    x0 = vcat(cs0, ss0, C2_0, vec(C_rest0), La0, Lb0, Lu0, Lv0)

    α0 = _rc(rng, m_cam)
    β0 = _rc(rng, m_cam)
    xt0 = Matrix{ComplexF64}(undef, m_cam, n_lines)
    for i in 1:m_cam
        Ri = if i == 1
            Matrix{ComplexF64}(I, 3, 3)
        else
            ci, si = cs0[i - 1], ss0[i - 1]
            ComplexF64[ci 0 si; 0 1 0; -si 0 ci]
        end
        Ci = if i == 1
            zeros(ComplexF64, 3)
        elseif i == 2
            ComplexF64[1.0, C2_0[1], C2_0[2]]
        else
            C_rest0[:, i - 2]
        end
        for j in 1:n_lines
            L0j = ComplexF64[La0[j], Lb0[j], 0.0]
            Ldj = ComplexF64[Lu0[j], Lv0[j], 1.0]
            h = Ri * _cross(Ldj, L0j - Ci)
            xt0[i, j] = -(β0[i] * h[2] + h[3]) / (h[1] + α0[i] * h[2])
        end
    end
    p0 = vcat(α0, β0, vec(xt0))
    p1 = _rc(rng, 105)

    return (;
        F, m = 89, n = 89, k = 105,
        x0, p0, p1,
        expected_roots = 532_000, expected_orbits = 532_000,
        is_lower_bound = true,
        symmetry_spec = nothing,
        needs_quotient_dedup = false,
        extra = Dict{Symbol, Any}(),
    )
end

# ---------------------------------------------------------------------------
# B3. matmul_secant_sigma5 (1512.04312, 50×50, k=50, 581,584 S_5 orbits)
# ---------------------------------------------------------------------------
function build_matmul_secant_sigma5(Variable, System; det_fn = nothing, rng = MersenneTwister(1))
    res = _build_tensor_secant(Variable, System, 5, 3, 4, 5, 151204312, 581_584; rng)
    # Also attach the motivating matrix multiplication tensor M_3 ∈ C^{3×4×5}
    M3 = zeros(Int, 3, 4, 5)
    M3[1, 1, 1] = 1; M3[2, 3, 1] = 1; M3[2, 4, 2] = 1
    M3[1, 2, 3] = 1; M3[3, 1, 4] = 1; M3[3, 2, 5] = 1
    res.extra[:M3_tensor] = M3
    return res
end

# ---------------------------------------------------------------------------
# B4. projection_gr_d10 (2401.03684, 45×45, k=25, 672,288 roots)
# ---------------------------------------------------------------------------
function build_projection_gr_d10(Variable, System; det_fn = nothing, rng = MersenneTwister(1))
    # Compact Lemma 6.7 square cubic formulation for pGr(5, 10):
    # n = 45 (Y ∈ C^{5×5} + 20 off-diag W_{ij}), k = 25 (z1..z9 + b1..b16)
    fix_rng = MersenneTwister(240103684)
    # 16 fixed generic zero-diagonal symmetric 10 × 10 matrices C_1..C_16
    C_mats = Matrix{ComplexF64}[]
    for _ in 1:16
        A = _rc(fix_rng, 10, 10)
        Cs = A + transpose(A)
        for i in 1:10
            Cs[i, i] = 0.0
        end
        push!(C_mats, Cs)
    end

    Y = [Variable(Symbol("y_", i, "_", j)) for i in 1:5, j in 1:5]
    z = [Variable(Symbol("z_", i)) for i in 1:9]
    b = [Variable(Symbol("b_", r)) for r in 1:16]
    params = vcat(z, b)

    W_off = Any[]
    W = Matrix{Any}(undef, 5, 5)
    for j in 1:5, i in 1:5
        if i == j
            W[i, j] = z[i]
        else
            wv = Variable(Symbol("w_", i, "_", j))
            W[i, j] = wv
            push!(W_off, wv)
        end
    end
    vars = vcat(vec(Y), W_off) # 25 + 20 = 45

    Yt = _mat_T(Y)
    YYt = _mat_mul(Y, Yt)
    I_plus_YYt = [i == j ? 1 + YYt[i, j] : YYt[i, j] for i in 1:5, j in 1:5]
    W_prod = _mat_mul(W, I_plus_YYt)
    WY = _mat_mul(W, Y)
    YtW = _mat_mul(Yt, W)
    YtWY = _mat_mul(Yt, WY)

    # Assemble 10 × 10 projection matrix P(Y, W)
    P = Matrix{Any}(undef, 10, 10)
    for i in 1:5, j in 1:5
        P[i, j] = W[i, j]
        P[i, 5 + j] = WY[i, j]
        P[5 + i, j] = YtW[i, j]
        P[5 + i, 5 + j] = YtWY[i, j]
    end

    eqs = Any[]
    # 25 cubic equations: W(I_5 + Y Y^T) - I_5 = 0
    for i in 1:5, j in 1:5
        push!(eqs, i == j ? W_prod[i, j] - 1 : W_prod[i, j])
    end
    # 4 diagonal equations: (Y^T W Y)_{jj} - z_{5+j} = 0 (j = 1..4)
    for j in 1:4
        push!(eqs, YtWY[j, j] - z[5 + j])
    end
    # 16 slice equations: tr(C_r * P) - b_r = 0 (note C_r has zero diagonal!)
    for r in 1:16
        push!(eqs, _tr_prod(C_mats[r], P) - b[r])
    end
    F = _make_sys(eqs, vars, params, Variable, System)

    # Exact seed (strictly non-conjugating Y0 * transpose(Y0)!)
    Y0 = _rc(rng, 5, 5)
    W0 = inv(Matrix{ComplexF64}(I, 5, 5) + Y0 * transpose(Y0))
    WY0 = W0 * Y0
    YtW0 = transpose(Y0) * W0
    YtWY0 = transpose(Y0) * WY0
    P0 = [W0 WY0; YtW0 YtWY0]
    W0_off = ComplexF64[W0[i, j] for j in 1:5 for i in 1:5 if i != j]
    x0 = vcat(vec(Y0), W0_off)
    z0 = vcat(ComplexF64[W0[i, i] for i in 1:5], ComplexF64[YtWY0[j, j] for j in 1:4])
    b0 = ComplexF64[tr(C_mats[r] * P0) for r in 1:16]
    p0 = vcat(z0, b0)
    p1 = _rc(rng, 25)

    return (;
        F, m = 45, n = 45, k = 25,
        x0, p0, p1,
        expected_roots = 672_288, expected_orbits = 672_288,
        is_lower_bound = false,
        symmetry_spec = nothing,
        needs_quotient_dedup = false,
        extra = Dict{Symbol, Any}(:C_mats => C_mats),
    )
end

# ---------------------------------------------------------------------------
# B5. rayleigh_ritz_binary_tt6 (2512.06939, 14×14, k=2080, 691,127+ roots)
# ---------------------------------------------------------------------------
function build_rayleigh_ritz_binary_tt6(Variable, System; det_fn = nothing, rng = MersenneTwister(1))
    # Direct factorized deg-4 birational chart for V_{(2)_6, (1,2,2,2,1)} ≅ P^1 × M_{4×4}^{<=2} × P^1
    x = [Variable(Symbol("x_", i)) for i in 1:13]
    λ = Variable(:lambda)
    vars = vcat(x, [λ])

    function build_psi_and_jac(xv)
        u = Any[1, xv[1]]
        L = Any[1 0; 0 1; xv[2] xv[4]; xv[3] xv[5]]
        R = Any[1 xv[7] xv[9] xv[11]; xv[6] xv[8] xv[10] xv[12]]
        v = Any[1, xv[13]]
        W = _mat_mul(L, R)

        # Pack 64-vector indexed by (j0, r_idx, c_idx, j5) where
        # r_idx = j1 + 2*(j2-1) ∈ 1:4, c_idx = j3 + 2*(j4-1) ∈ 1:4
        function pack_tensor(u_v, W_m, v_v)
            out = Vector{Any}(undef, 64)
            idx = 0
            for j5 in 1:2, j4 in 1:2, j3 in 1:2, j2 in 1:2, j1 in 1:2, j0 in 1:2
                idx += 1
                ri = j1 + 2 * (j2 - 1)
                ci = j3 + 2 * (j4 - 1)
                val = u_v[j0] * W_m[ri, ci] * v_v[j5]
                out[idx] = val
            end
            return out
        end

        ψ = pack_tensor(u, W, v)
        dψ = Vector{Vector{Any}}(undef, 13)
        # dx1: du = [0, 1]
        dψ[1] = pack_tensor(Any[0, 1], W, v)
        # dx2..dx5: L entries (3,1), (4,1), (3,2), (4,2)
        L_pos = ((3, 1), (4, 1), (3, 2), (4, 2))
        for (idx_L, (lr, lc)) in enumerate(L_pos)
            dW = Any[r == lr ? R[lc, c] : 0 for r in 1:4, c in 1:4]
            dψ[1 + idx_L] = pack_tensor(u, dW, v)
        end
        # dx6..dx12: R entries (2,1),(1,2),(2,2),(1,3),(2,3),(1,4),(2,4)
        R_pos = ((2, 1), (1, 2), (2, 2), (1, 3), (2, 3), (1, 4), (2, 4))
        for (idx_R, (rr, rc)) in enumerate(R_pos)
            dW = Any[c == rc ? L[r, rr] : 0 for r in 1:4, c in 1:4]
            dψ[5 + idx_R] = pack_tensor(u, dW, v)
        end
        # dx13: dv = [0, 1]
        dψ[13] = pack_tensor(u, W, Any[0, 1])
        return ψ, dψ
    end

    ψ, dψ = build_psi_and_jac(x)
    N = 64
    H = Matrix{Any}(undef, N, N)
    params = Any[]
    for i in 1:N, j in i:N
        hv = Variable(Symbol("h_", i, "_", j))
        H[i, j] = hv
        H[j, i] = hv
        push!(params, hv)
    end
    w = Any[sum(H[i, j] * ψ[j] for j in 1:N) - λ * ψ[i] for i in 1:N]

    eqs = Any[_dot(ψ, w)]
    for k in 1:13
        terms = Any[w[i] * dψ[k][i] for i in 1:N if dψ[k][i] !== 0]
        push!(eqs, sum(terms))
    end
    F = _make_sys(eqs, vars, params, Variable, System)

    x0_c = _rc(rng, 13)
    λ0 = _rc(rng)
    ψ0_any, dψ0_any = build_psi_and_jac(x0_c)
    v0 = ComplexF64[ComplexF64(val) for val in ψ0_any]
    J0 = Matrix{ComplexF64}(undef, N, 13)
    for k in 1:13, i in 1:N
        J0[i, k] = ComplexF64(dψ0_any[k][i])
    end
    H0 = _rayleigh_ritz_seed_H(rng, v0, J0, λ0)
    p0 = _pack_sym_upper(H0)
    p1 = _rc(rng, length(params))

    return (;
        F, m = 14, n = 14, k = 2080,
        x0 = vcat(x0_c, [λ0]), p0, p1,
        expected_roots = 691_127, expected_orbits = 691_127,
        is_lower_bound = true,
        symmetry_spec = nothing,
        needs_quotient_dedup = false,
        extra = Dict{Symbol, Any}(),
    )
end

# ---------------------------------------------------------------------------
# B6. quartic_symmetroid_q4 (2110.06608, 25×25, k=900, 849,998+ distinct in Q_4)
#     — SHOWCASE FOR `symbolic_det` (35 4×4 determinants via 18-mul (2,2) block split)
# ---------------------------------------------------------------------------
function build_quartic_symmetroid_q4(Variable, System; det_fn = nothing, rng = MersenneTwister(1))
    dfn = _resolve_det_fn(Variable, det_fn)
    fix_rng = MersenneTwister(211006608)
    S_fix = _rc(fix_rng, 34, 25)
    s_fix = _rc(fix_rng, 34)

    # 35 deterministic fixed well-conditioned evaluation nodes in C^4 (unit-sphere complex)
    # whose 35 × 35 degree-4 monomial Vandermonde matrix is invertible (verified cond ~ 10-30).
    X_nodes = _rc(fix_rng, 4, 35)
    for q in 1:35
        X_nodes[:, q] ./= norm(X_nodes[:, q])
    end

    b = [Variable(Symbol("b_", j)) for j in 1:25]
    a_expr = Any[sum(S_fix[i, j] * b[j] for j in 1:25) + s_fix[i] for i in 1:34]

    # Build 4×4 symmetric matrices A0 = diag(a1..a4), A1, A2, A3 ∈ Sym^2(C^4)
    function unpack_sym4(avec)
        A0 = Matrix{Any}(undef, 4, 4)
        for i in 1:4, j in 1:4
            A0[i, j] = i == j ? avec[i] : 0
        end
        As = Matrix{Any}[A0]
        off = 4
        for _ in 1:3
            Ak = Matrix{Any}(undef, 4, 4)
            for i in 1:4, j in i:4
                off += 1
                Ak[i, j] = avec[off]
                Ak[j, i] = avec[off]
            end
            push!(As, Ak)
        end
        return As
    end

    As_sym = unpack_sym4(a_expr)
    # 35 first-class 4 × 4 `symbolic_det` nodes (NEVER expand the quartic form!)
    w_sym = Vector{Any}(undef, 35)
    for q in 1:35
        xq = @view X_nodes[:, q]
        Mq = Matrix{Any}(undef, 4, 4)
        for i in 1:4, j in 1:4
            # Note A0 is diagonal so off-diagonal terms only sum over k = 2..4
            val = i == j ? xq[1] * As_sym[1][i, j] : 0
            for k in 2:4
                term = xq[k] * As_sym[k][i, j]
                val = val === 0 ? term : val + term
            end
            Mq[i, j] = val
        end
        w_sym[q] = _sym_det(Mq, dfn)
    end

    R = [Variable(Symbol("R_", i, "_", q)) for i in 1:25, q in 1:35]
    r = [Variable(Symbol("r_", i)) for i in 1:25]
    params = vcat(vec(R), r) # 875 + 25 = 900
    eqs = Any[sum(R[i, q] * w_sym[q] for q in 1:35) - r[i] for i in 1:25]
    F = _make_sys(eqs, b, params, Variable, System)

    function eval_w_num(bv::AbstractVector{ComplexF64})
        av = S_fix * bv + s_fix
        A0 = Diagonal(av[1:4])
        As = [Matrix{ComplexF64}(A0)]
        off = 4
        for _ in 1:3
            Ak = Matrix{ComplexF64}(undef, 4, 4)
            for i in 1:4, j in i:4
                off += 1
                Ak[i, j] = av[off]
                Ak[j, i] = av[off]
            end
            push!(As, Ak)
        end
        w = Vector{ComplexF64}(undef, 35)
        for q in 1:35
            xq = @view X_nodes[:, q]
            Mq = xq[1] .* As[1] .+ xq[2] .* As[2] .+ xq[3] .* As[3] .+ xq[4] .* As[4]
            w[q] = det(Mq)
        end
        return w
    end

    b0 = _rc(rng, 25)
    w0 = eval_w_num(b0)
    R0 = _rc(rng, 25, 35)
    r0 = R0 * w0
    p0 = vcat(vec(R0), r0)
    p1 = _rc(rng, 900)

    return (;
        F, m = 25, n = 25, k = 900,
        x0 = b0, p0, p1,
        expected_roots = 849_998, expected_orbits = 849_998,
        is_lower_bound = true,
        symmetry_spec = nothing,
        needs_quotient_dedup = true, # 9D nonlinear fiber: deduplicate modulo w(b) ∈ C^35!
        extra = Dict{Symbol, Any}(
            :S_fix => S_fix, :s_fix => s_fix, :X_nodes => X_nodes,
            :orbit_fingerprint => eval_w_num,
        ),
    )
end

# ---------------------------------------------------------------------------
# B7. resonance_arrangement_r6 (2412.20869, 6×6, k=64, 1,066,044 all-real roots)
# ---------------------------------------------------------------------------
function build_resonance_arrangement_r6(
        Variable, System; det_fn = nothing,
        rng = MersenneTwister(1), centered::Bool = false
    )
    d = 6
    fix_rng = MersenneTwister(241220869)
    a_fix = centered ? zeros(Float64, d) : randn(fix_rng, d)
    b_fix = randn(fix_rng, d)

    x = [Variable(Symbol("x_", i)) for i in 1:d]
    u = [Variable(Symbol("u_", mask)) for mask in 1:63]
    v = Variable(:v)
    params = vcat(u, [v]) # 64

    bx = sum(b_fix[j] * x[j] for j in 1:d)
    g_sym = sum((x[j] - a_fix[j])^2 for j in 1:d) + bx^2 + 1

    # Cache the 63 linear forms f_S(x) = sum_{i ∈ S} x_i
    f_forms = Any[sum(x[i] for i in 1:d if (mask >> (i - 1)) & 1 == 1) for mask in 1:63]

    eqs = Any[]
    for i in 1:d
        bit = 1 << (i - 1)
        hyp_sum = sum(u[mask] / f_forms[mask] for mask in 1:63 if (mask & bit) != 0)
        dg_dxi = 2 * (x[i] - a_fix[i]) + 2 * b_fix[i] * bx
        push!(eqs, hyp_sum - v * dg_dxi / g_sym)
    end
    F = _make_sys(eqs, x, params, Variable, System)

    # Closed-form seed solving for the 6 singleton weights u_{2^(i-1)}
    x0 = _rc(rng, d)
    bx0 = _dot(b_fix, x0)
    g0 = sum((x0[j] - a_fix[j])^2 for j in 1:d) + bx0^2 + 1
    f0 = ComplexF64[sum(x0[i] for i in 1:d if (mask >> (i - 1)) & 1 == 1) for mask in 1:63]
    u0 = zeros(ComplexF64, 63)
    singletons = Set(1 << (i - 1) for i in 1:d)
    for mask in 1:63
        mask in singletons || (u0[mask] = _rc(rng))
    end
    v0 = _rc(rng)
    for i in 1:d
        bit = 1 << (i - 1)
        dg0 = 2 * (x0[i] - a_fix[i]) + 2 * b_fix[i] * bx0
        s = sum(u0[mask] / f0[mask] for mask in 1:63 if (mask & bit) != 0 && mask != bit)
        u0[bit] = x0[i] * (v0 * dg0 / g0 - s)
    end
    p0 = vcat(u0, [v0])
    p1 = _rc(rng, 64)
    p_all_real = vcat(ones(ComplexF64, 63), ComplexF64[32.0]) # 2*32 = 64 > 63 -> ALL real!

    sym_spec = centered ?
        (kind = :generators, generators = Function[xv -> -xv], max_orbit = 2, expand_orbits = false) :
        nothing

    return (;
        F, m = 6, n = 6, k = 64,
        x0, p0, p1,
        expected_roots = 1_066_044,
        expected_orbits = centered ? 533_022 : 1_066_044,
        is_lower_bound = false,
        symmetry_spec = sym_spec,
        needs_quotient_dedup = false,
        extra = Dict{Symbol, Any}(:p_all_real => p_all_real, :a_fix => a_fix, :b_fix => b_fix, :centered => centered),
    )
end

# ---------------------------------------------------------------------------
# B8. rolling_shutter_rs1_1628k (2403.11295, OVERDETERMINED 45×42, k=36, >= 1,627,967 roots)
#     — USES first-class `symbolic_det(R_i) - 1 = 0`!
# ---------------------------------------------------------------------------
function build_rolling_shutter_rs1_1628k(Variable, System; det_fn = nothing, rng = MersenneTwister(1))
    dfn = _resolve_det_fn(Variable, det_fn)

    # Variables (n = 42): for i=2..4: R_i (9), T_i (3), s_i (1); scene: z, mu1, mu2
    Rs = [[Variable(Symbol("R", i, "_", r, c)) for r in 1:3, c in 1:3] for i in 2:4]
    Ts = [[Variable(Symbol("T", i, "_", r)) for r in 1:3] for i in 2:4]
    ss = [Variable(Symbol("s_", i)) for i in 2:4]
    z = Variable(:z)
    μ = [Variable(:mu_1), Variable(:mu_2)]
    vars = Any[]
    for idx in 1:3
        append!(vars, vec(Rs[idx]))
        append!(vars, Ts[idx])
        push!(vars, ss[idx])
    end
    append!(vars, (z, μ[1], μ[2]))
    @assert length(vars) == 42

    # Parameters (k = 36 = 4 × 9): β_i (4), (v_i, u_i) (8), γ_{1..3}^{(i,j)} (24)
    β = [Variable(Symbol("beta_", i)) for i in 1:4]
    vp = [Variable(Symbol("v_", i)) for i in 1:4]
    up = [Variable(Symbol("u_", i)) for i in 1:4]
    γ = [[[Variable(Symbol("g_", i, "_", j, "_", c)) for c in 1:3] for j in 1:2] for i in 1:4]
    params = Any[]
    for i in 1:4
        push!(params, β[i], vp[i], up[i])
        for j in 1:2
            append!(params, γ[i][j])
        end
    end
    @assert length(params) == 36

    # Camera 1 exact elimination: X(z) and (d_j(μ_j), m_j(μ_j))
    Xz = Any[vp[1] * (z + 1), up[1] * z + β[1] * vp[1], z]
    dj = Vector{Vector{Any}}(undef, 2)
    mj = Vector{Vector{Any}}(undef, 2)
    for j in 1:2
        g1, g2, g3 = γ[1][j][1], γ[1][j][2], γ[1][j][3]
        μj = μ[j]
        dj[j] = Any[
            μj * (μj + 1),
            β[1] * (μj + 1)^2 + g3 * (μj + 1) + g1 * g2,
            g1 * μj,
        ]
        mj[j] = Any[
            β[1] * (μj + 1) + g3 + g1 * g2,
            -μj,
            -g2 * μj,
        ]
    end

    eqs = Any[]
    for idx in 1:3
        i = idx + 1
        Ri, Ti, si = Rs[idx], Ts[idx], ss[idx]
        # 6 orthogonality eqs: (R_i R_i^T - I_3)_{r,c} = 0
        RRt = _mat_mul(Ri, _mat_T(Ri))
        for r in 1:3, c in r:3
            push!(eqs, r == c ? RRt[r, c] - 1 : RRt[r, c])
        end
        # First-class 3 × 3 symbolic determinant: det(R_i) - 1 = 0!
        push!(eqs, _sym_det(Ri, dfn) - 1)
        # 2 point projection eqs (Eq. 33)
        Zi = _mat_vec(Ri, Xz) .+ Ti
        push!(eqs, Zi[1] - vp[i] * (Zi[3] + si))
        push!(eqs, Zi[2] - up[i] * Zi[3] - β[i] * si * vp[i])
        # 6 conic proportionality eqs (Lemma 41, j = 1, 2)
        for j in 1:2
            Dij = _mat_vec(Ri, dj[j])
            Mij = _mat_vec(Ri, mj[j]) .+ _cross(Ti, Dij)
            c1 = si * Dij[3]
            c2 = -Mij[3]
            c3 = si * Dij[2] - β[i] * si * Dij[1] - Mij[1]
            c4 = -Mij[2]
            push!(eqs, c1 - γ[i][j][1] * c4)
            push!(eqs, c2 - γ[i][j][2] * c4)
            push!(eqs, c3 - γ[i][j][3] * c4)
        end
    end
    @assert length(eqs) == 45
    F = _make_sys(eqs, vars, params, Variable, System)

    # Exact forward-projection seed
    R0s = [Matrix{ComplexF64}(I, 3, 3), _rand_so(rng, 3), _rand_so(rng, 3), _rand_so(rng, 3)]
    T0s = [zeros(ComplexF64, 3), _rc(rng, 3), _rc(rng, 3), _rc(rng, 3)]
    s0s = ComplexF64[1.0, _rc(rng), _rc(rng), _rc(rng)]
    β0 = _rc(rng, 4)
    X0 = _rc(rng, 3)
    d0s = [_rc(rng, 3), _rc(rng, 3)]
    m0s = [_cross(_rc(rng, 3), d0s[1]), _cross(_rc(rng, 3), d0s[2])]

    p0 = ComplexF64[]
    for i in 1:4
        Zi = R0s[i] * X0 + T0s[i]
        vi = Zi[1] / (Zi[3] + s0s[i])
        ui = (Zi[2] - β0[i] * s0s[i] * vi) / Zi[3]
        push!(p0, β0[i], vi, ui)
        for j in 1:2
            Dij = R0s[i] * d0s[j]
            Mij = R0s[i] * m0s[j] + _cross(T0s[i], Dij)
            cvec = ComplexF64[
                s0s[i] * Dij[3],
                -Mij[3],
                s0s[i] * Dij[2] - β0[i] * s0s[i] * Dij[1] - Mij[1],
                -Mij[2],
            ]
            append!(p0, cvec[1:3] ./ cvec[4])
        end
    end
    z0 = X0[3]
    μ0 = ComplexF64[d0s[j][1] / (-m0s[j][2]) - 1.0 for j in 1:2]
    x0 = ComplexF64[]
    for i in 2:4
        append!(x0, vec(R0s[i]))
        append!(x0, T0s[i])
        push!(x0, s0s[i])
    end
    append!(x0, (z0, μ0[1], μ0[2]))
    p1 = _rc(rng, 36)

    return (;
        F, m = 45, n = 42, k = 36,
        x0, p0, p1,
        expected_roots = 1_627_967, expected_orbits = 1_627_967,
        is_lower_bound = true,
        symmetry_spec = nothing,
        needs_quotient_dedup = false,
        extra = Dict{Symbol, Any}(:excess => 3),
    )
end

# ---------------------------------------------------------------------------
# B9. cc_flag_fl234_7 (2505.17276, 20×20, k=1630, 1,821,528 roots) — USES symbolic_det!
# ---------------------------------------------------------------------------
function build_cc_flag_fl234_7(Variable, System; det_fn = nothing, rng = MersenneTwister(1))
    dfn = _resolve_det_fn(Variable, det_fn)
    sub2 = _combinations(7, 2) # 21
    sub3 = _combinations(7, 3) # 35
    sub4 = _combinations(7, 4) # 35
    active_basis = vcat(sub2, sub3, sub4) # 91
    N = length(active_basis)

    # Active truncation set I_σ (20): {1,2,3}, 3 lvl-(1,0), 12 lvl-(1,1), 4 lvl-(0,1)
    active_idx = Int[]
    for (idx, J) in enumerate(active_basis)
        if J == [1, 2, 3] ||
                (length(J) == 2 && all(<=(3), J)) ||
                (length(J) == 3 && count(>(3), J) == 1) ||
                (length(J) == 4 && all(in(J), (1, 2, 3)))
            push!(active_idx, idx)
        end
    end
    @assert length(active_idx) == 20

    # 19 flag coordinates + λ
    t_i0 = [Variable(Symbol("t_", i, "_0")) for i in 1:3]
    t_ib = [Variable(Symbol("t_", i, "_", b)) for i in 1:3, b in 4:7]
    t_0b = [Variable(Symbol("t_0_", b)) for b in 4:7]
    λ = Variable(:lambda)
    vars = vcat(t_i0, vec(t_ib), t_0b, [λ]) # 3 + 12 + 4 + 1 = 20

    # 4 × 8 matrix M(t) (1-based rows 1..4 = 0-based rows 0..3; cols 1..8 = 0-based cols 0..7)
    M = Matrix{Any}(undef, 4, 8)
    for r in 1:4, c in 1:8
        M[r, c] = 0
    end
    for b in 1:4
        M[1, 4 + b] = t_0b[b]
    end
    for i in 1:3
        M[i + 1, 1] = t_i0[i]
        M[i + 1, i + 1] = 1
        for b in 1:4
            M[i + 1, 4 + b] = t_ib[i, b]
        end
    end

    # All 91 subdeterminants via `symbolic_det` (3×3 and 4×4 minors, peeled & shared in DAGArena)
    ψ = Vector{Any}(undef, N)
    for (idx, J) in enumerate(active_basis)
        if length(J) == 2
            ψ[idx] = _sym_det(M[2:4, [1, J[1] + 1, J[2] + 1]], dfn)
        elseif length(J) == 3
            ψ[idx] = _sym_det(M[2:4, [J[1] + 1, J[2] + 1, J[3] + 1]], dfn)
        else
            ψ[idx] = _sym_det(M[1:4, [J[1] + 1, J[2] + 1, J[3] + 1, J[4] + 1]], dfn)
        end
    end

    pairs = _cc_active_sym_pairs(N, active_idx) # 1630 params
    H_map = Dict{Tuple{Int, Int}, Any}()
    params = Any[]
    for (i, j) in pairs
        hv = Variable(Symbol("h_", i, "_", j))
        push!(params, hv)
        H_map[(i, j)] = hv
        H_map[(j, i)] = hv
    end
    eqs = Any[sum(H_map[(i, j)] * ψ[j] for j in 1:N) - λ * ψ[i] for i in active_idx]
    F = _make_sys(eqs, vars, params, Variable, System)

    # Exact symmetric-H diagonal seed
    t_i0_0 = _rc(rng, 3)
    t_ib_0 = _rc(rng, 3, 4)
    t_0b_0 = _rc(rng, 4)
    λ0 = _rc(rng)
    M0 = zeros(ComplexF64, 4, 8)
    M0[1, 5:8] = t_0b_0
    for i in 1:3
        M0[i + 1, 1] = t_i0_0[i]
        M0[i + 1, i + 1] = 1.0
        M0[i + 1, 5:8] = t_ib_0[i, :]
    end
    v0 = Vector{ComplexF64}(undef, N)
    for (idx, J) in enumerate(active_basis)
        if length(J) == 2
            v0[idx] = det(M0[2:4, [1, J[1] + 1, J[2] + 1]])
        elseif length(J) == 3
            v0[idx] = det(M0[2:4, [J[1] + 1, J[2] + 1, J[3] + 1]])
        else
            v0[idx] = det(M0[1:4, [J[1] + 1, J[2] + 1, J[3] + 1, J[4] + 1]])
        end
    end
    H0 = _cc_symmetric_H_seed(rng, N, active_idx, v0, λ0)
    p0 = ComplexF64[H0[i, j] for (i, j) in pairs]
    p1 = _rc(rng, length(pairs))

    return (;
        F, m = 20, n = 20, k = length(pairs),
        x0 = vcat(t_i0_0, vec(t_ib_0), t_0b_0, [λ0]), p0, p1,
        expected_roots = 1_821_528, expected_orbits = 1_821_528,
        is_lower_bound = false,
        symmetry_spec = nothing,
        needs_quotient_dedup = false,
        extra = Dict{Symbol, Any}(),
    )
end

# ---------------------------------------------------------------------------
# B10. pv_powerflow_c20 (2011.14977, 38×38, k=20, 1,323,272 nontriv = 330,818 Z2×Z2 orbits)
# ---------------------------------------------------------------------------
function build_pv_powerflow_c20(Variable, System; det_fn = nothing, rng = MersenneTwister(1))
    N = 20 # cycle C_20, bus 0 fixed at (1, 0), buses 1..19 free
    xs = [Variable(Symbol("x_", k)) for k in 1:(N - 1)]
    ys = [Variable(Symbol("y_", k)) for k in 1:(N - 1)]
    vars = vcat(xs, ys) # 38
    bs = [Variable(Symbol("b_", k)) for k in 0:(N - 1)] # 20 susceptances

    eqs = Any[]
    for k in 1:(N - 1)
        push!(eqs, xs[k]^2 + ys[k]^2 - 1)
    end
    # k = 1: -b0*y1 + b1*(x1*y2 - x2*y1) = 0
    push!(eqs, -bs[1] * ys[1] + bs[2] * (xs[1] * ys[2] - xs[2] * ys[1]))
    # 2 <= k <= 18
    for k in 2:(N - 2)
        push!(
            eqs, bs[k] * (xs[k] * ys[k - 1] - xs[k - 1] * ys[k]) +
                bs[k + 1] * (xs[k] * ys[k + 1] - xs[k + 1] * ys[k])
        )
    end
    # k = 19: b18*(x19*y18 - x18*y19) - b19*y19 = 0
    push!(eqs, bs[N - 1] * (xs[N - 1] * ys[N - 2] - xs[N - 2] * ys[N - 1]) - bs[N] * ys[N - 1])
    F = _make_sys(eqs, vars, bs, Variable, System)

    # Exact nontrivial seed (constant nonzero cycle edge flow c_flow != 0)
    ts0 = _rc(rng, N - 1)
    x0_v = ComplexF64[(1 - t^2) / (1 + t^2) for t in ts0]
    y0_v = ComplexF64[2 * t / (1 + t^2) for t in ts0]
    x_full = vcat(ComplexF64[1.0], x0_v)
    y_full = vcat(ComplexF64[0.0], y0_v)
    c_flow = _rc(rng)
    b0 = ComplexF64[
        c_flow / (x_full[k] * y_full[mod1(k + 1, N)] - x_full[mod1(k + 1, N)] * y_full[k])
            for k in 1:N
    ]
    p1 = _rc(rng, N)

    # Exact Klein-4 symmetry G = Z_2 × Z_2 (Lemma 3.3) acting freely on 1,323,272 nontrivial roots
    g1(v) = vcat(v[1:19], -v[20:38])
    g3(v) = begin
        w = copy(v)
        for k in 1:2:19
            w[k] = -w[k]
            w[19 + k] = -w[19 + k]
        end
        w
    end

    return (;
        F, m = 38, n = 38, k = 20,
        x0 = vcat(x0_v, y0_v), p0 = b0, p1,
        expected_roots = 1_323_272,   # irreducible nontrivial component (+ 524,288 trivial = 1,847,560)
        expected_orbits = 330_818,    # 1,323,272 / 4 under Z_2 × Z_2
        is_lower_bound = false,
        symmetry_spec = (
            kind = :generators, generators = Function[g1, g3],
            max_orbit = 4, expand_orbits = false,
        ),
        needs_quotient_dedup = false,
        extra = Dict{Symbol, Any}(:total_with_trivial => 1_847_560, :trivial_roots => 524_288),
    )
end

# ===========================================================================
# Benchmark Registry (`LARGE_SCALE_SUITE`, `TIER_A_BENCHMARKS`, `TIER_B_BENCHMARKS`)
# ===========================================================================

const LARGE_SCALE_SUITE = [
    # --- TIER A (16 systems: 96k – 363k solutions) ---
    (
        name = "cubic_surface_pgl4_orbit",
        tier = :tier_a,
        arxiv = "1909.06620",
        citation = "Brustenga i Moncusí, Timme, Weinstein (2019), §2 & §4",
        domain = "algebraic_geometry",
        expected_roots = 96_120,
        expected_orbits = 96_120,
        is_lower_bound = false,
        symmetry_order = 1,
        needs_quotient_dedup = false,
        uses_symbolic_det = false,
        is_overdetermined = false,
        notes = "16×16 (k=45) PGL(4)-orbit degree of a generic cubic surface; domain linear chart on P^15.",
        build = build_cubic_surface_pgl4_orbit,
    ),
    (
        name = "so7_orthogonal_group",
        tier = :tier_a,
        arxiv = "1609.08722",
        citation = "Duff, Hill, Jensen, Lee, Leykin, Sommars (2016), Rem. 5.1 & Tab. 7",
        domain = "algebraic_geometry",
        expected_roots = 111_616,
        expected_orbits = 111_616,
        is_lower_bound = false,
        symmetry_order = 1,
        needs_quotient_dedup = false,
        uses_symbolic_det = false,
        is_overdetermined = false,
        notes = "49×49 (k=21 parallel slice, or full_slice=true for k=1050); Cayley seed stays on SO(7) component without det(X)=1.",
        build = build_so7_orthogonal_group,
    ),
    (
        name = "cc_li_ccsd_3_8",
        tier = :tier_a,
        arxiv = "2308.05258",
        citation = "Faulstich, Sturmfels, Sverrisdóttir (2023), Eq. (31), Ex. 6.1 & 6.5",
        domain = "quantum_chemistry",
        expected_roots = 145_608,
        expected_orbits = 145_608,
        is_lower_bound = false,
        symmetry_order = 1,
        needs_quotient_dedup = false,
        uses_symbolic_det = false,
        is_overdetermined = false,
        notes = "46×46 (k=1541 sym H) first-quantized CCSD for Lithium (3 electrons, 8 spin-orbitals, deg 3).",
        build = build_cc_li_ccsd_3_8,
    ),
    (
        name = "cc_lih_ccs_4_8",
        tier = :tier_a,
        arxiv = "2308.05258",
        citation = "Faulstich, Sturmfels, Sverrisdóttir (2023), Thm. 3.5, Ex. 3.9 & 6.4",
        domain = "quantum_chemistry",
        expected_roots = 154_441,
        expected_orbits = 154_441,
        is_lower_bound = false,
        symmetry_order = 1,
        needs_quotient_dedup = false,
        uses_symbolic_det = true,
        is_overdetermined = false,
        notes = "17×17 (k=1054 sym H) CCS on Gr(4,8) for LiH; uses 69 first-class 4×4 symbolic_det Plücker minors.",
        build = build_cc_lih_ccs_4_8,
    ),
    (
        name = "positive_gr29_ml",
        tier = :tier_a,
        arxiv = "2401.03684",
        citation = "Devriendt, Friedman, Reinke, Sturmfels (2024), Thm. 4.1 Eq. (11)",
        domain = "statistics",
        expected_roots = 177_840,
        expected_orbits = 177_840,
        is_lower_bound = false,
        symmetry_order = 1,
        needs_quotient_dedup = false,
        uses_symbolic_det = false,
        is_overdetermined = false,
        notes = "14×14 (k=36) rational d-log ML equations on positive Grassmannian Gr(2,9); MLdeg = (2^8 - 9)*6! = 177,840.",
        build = build_positive_gr29_ml,
    ),
    (
        name = "cluster_scattering_d7",
        tier = :tier_a,
        arxiv = "2109.13900",
        citation = "He, Wang, Zhang, Zhao (2021), Eqs. (2.9) & (3.4)",
        domain = "scattering",
        expected_roots = 183_256,
        expected_orbits = 183_256,
        is_lower_bound = false,
        symmetry_order = 1,
        needs_quotient_dedup = false,
        uses_symbolic_det = false,
        is_overdetermined = false,
        notes = "7×7 (k=49) rational d-log scattering equations on D_7 cluster configuration space (49 alphabet letters).",
        build = build_cluster_scattering_d7,
    ),
    (
        name = "cyclic11",
        tier = :tier_a,
        arxiv = "1609.08722",
        citation = "Duff, Hill, Jensen, Lee, Leykin, Sommars (2016), §6.1.1 & Tab. 8",
        domain = "algebraic_geometry",
        expected_roots = 184_756,
        expected_orbits = 16_796,
        is_lower_bound = false,
        symmetry_order = 11,
        needs_quotient_dedup = false,
        uses_symbolic_det = false,
        is_overdetermined = false,
        notes = "11×11 (k=112) sparse coefficient cyclic-11 family; free Z_11 scaling symmetry gives 16,796 orbits of 11.",
        build = build_cyclic11,
    ),
    (
        name = "line_multiview_m11_ed",
        tier = :tier_a,
        arxiv = "2203.01694",
        citation = "Breiding, Fabbri, Kahle, Kileel, Ponce (2022), Eq. (28) & Thm. 5.3",
        domain = "vision",
        expected_roots = 187_406,
        expected_orbits = 187_406,
        is_lower_bound = true,
        symmetry_order = 1,
        needs_quotient_dedup = false,
        uses_symbolic_det = false,
        is_overdetermined = false,
        notes = "15×15 (k=33) deg-5 Euclidean distance critical points of the 11-view line multiview variety (certified >= 187,406).",
        build = build_line_multiview_m11_ed,
    ),
    (
        name = "cegm_gr38_scattering",
        tier = :tier_a,
        arxiv = "2012.05041",
        citation = "Sturmfels & Telen (2020), Eqs. (11)–(12), (14) & Tab. 3",
        domain = "scattering",
        expected_roots = 188_112,
        expected_orbits = 188_112,
        is_lower_bound = false,
        symmetry_order = 1,
        needs_quotient_dedup = false,
        uses_symbolic_det = true,
        is_overdetermined = false,
        notes = "8×8 (k=48) rational CEGM X(3,8) scattering equations using 48 first-class 3×3 symbolic_det Plücker minors.",
        build = build_cegm_gr38_scattering,
    ),
    (
        name = "watt1_sixbar_n7",
        tier = :tier_a,
        arxiv = "2005.00327",
        citation = "Brake, Hauenstein, Murray, Plecnik, Wampler (2020), Fig. 1(b) & Tab. 1",
        domain = "kinematics",
        expected_roots = 198_614,
        expected_orbits = 198_614,
        is_lower_bound = false,
        symmetry_order = 1,
        needs_quotient_dedup = false,
        uses_symbolic_det = false,
        is_overdetermined = false,
        notes = "60×60 (k=20) pure-quadratic Watt I six-bar 7-position body-guidance synthesis (fixed=:A per Table 1; pass fixed=:B for text variant).",
        build = build_watt1_sixbar_n7,
    ),
    (
        name = "tensor_singular_tuples_6_8_13",
        tier = :tier_a,
        arxiv = "2206.08606",
        citation = "Sodomaco & Teixeira Turatti (2022), Eq. (7.1) & Tab. 1",
        domain = "tensors",
        expected_roots = 201_536,
        expected_orbits = 201_536,
        is_lower_bound = false,
        symmetry_order = 1,
        needs_quotient_dedup = false,
        uses_symbolic_det = false,
        is_overdetermined = false,
        notes = "27×27 (k=624) pure-quadratic singular vector tuples of boundary-format 6×8×13 tensor (3 distinct λ_i).",
        build = build_tensor_singular_tuples_6_8_13,
    ),
    (
        name = "secant_sigma6_3_4_6",
        tier = :tier_a,
        arxiv = "1305.0779",
        citation = "Hauenstein, Ikenmeyer, Landsberg (2013), §3.4",
        domain = "tensors",
        expected_roots = 206_472 * 720,
        expected_orbits = 206_472,
        is_lower_bound = false,
        symmetry_order = 720,
        needs_quotient_dedup = false,
        uses_symbolic_det = false,
        is_overdetermined = false,
        notes = "66×66 (k=66) degree of 6th secant variety σ_6(P^2 × P^3 × P^5); S_6 symmetry (|G|=720, expand_orbits=false).",
        build = build_secant_sigma6_3_4_6,
    ),
    (
        name = "tensor_decomp_4_5_7",
        tier = :tier_a,
        arxiv = "1501.00090",
        citation = "Hauenstein, Oeding, Ottaviani, Sommese (2015), §3.1 & Tab. 3",
        domain = "tensors",
        expected_roots = 222_556,
        expected_orbits = 222_556,
        is_lower_bound = true,
        symmetry_order = 3_628_800,
        needs_quotient_dedup = true,
        uses_symbolic_det = false,
        is_overdetermined = false,
        notes = "140×140 (k=140) rank-10 decomposition of 4×5×7 tensors; S_10 (10!=3.6M) requires quotient fingerprint dedup (extra[:orbit_fingerprint]).",
        build = build_tensor_decomp_4_5_7,
    ),
    (
        name = "gaussian_mixture_4_moments",
        tier = :tier_a,
        arxiv = "1612.08807",
        citation = "Améndola, Lindberg, Rodriguez (2016), §4.1 Eq. (4.2) & Tab. 1",
        domain = "statistics",
        expected_roots = 248_400,
        expected_orbits = 10_350,
        is_lower_bound = false,
        symmetry_order = 24,
        needs_quotient_dedup = false,
        uses_symbolic_det = false,
        is_overdetermined = false,
        notes = "12×12 (k=12) 4-component univariate Gaussian mixture moments (variance v_i=σ_i^2); S_4 symmetry gives 10,350 orbits.",
        build = build_gaussian_mixture_4_moments,
    ),
    (
        name = "cc_spinor_splus_n7",
        tier = :tier_a,
        arxiv = "2505.17276",
        citation = "Sverrisdóttir (2025), Thm. 5.7, Eq. (7.1) & Tab. 2",
        domain = "quantum_chemistry",
        expected_roots = 318_118,
        expected_orbits = 318_118,
        is_lower_bound = false,
        symmetry_order = 1,
        needs_quotient_dedup = false,
        uses_symbolic_det = false,
        is_overdetermined = false,
        notes = "22×22 (k=1177 sym H) Fock-space coupled cluster on spinor variety S^+_7 (64 even-parity sub-Pfaffians, deg 3).",
        build = build_cc_spinor_splus_n7,
    ),
    (
        name = "chy_scattering_m012",
        tier = :tier_a,
        arxiv = "2012.05041",
        citation = "Sturmfels & Telen (2020), Eqs. (2)–(5) & Tab. 1",
        domain = "scattering",
        expected_roots = 362_880,
        expected_orbits = 362_880,
        is_lower_bound = false,
        symmetry_order = 1,
        needs_quotient_dedup = false,
        uses_symbolic_det = false,
        is_overdetermined = false,
        notes = "9×9 (k=54) rational CHY M_{0,12} scattering equations; exact 9! = 362,880 roots (all real for positive s).",
        build = build_chy_scattering_m012,
    ),

    # --- TIER B (10 systems: 460k – 1.85M solutions) ---
    (
        name = "rayleigh_ritz_determinantal",
        tier = :tier_b,
        arxiv = "2512.06939",
        citation = "Borovik, Friedman, Hoşten, Pfeffer (2025), §6 Alg. 2 & Tab. 1",
        domain = "quantum_chemistry",
        expected_roots = 460_351,
        expected_orbits = 460_351,
        is_lower_bound = false,
        symmetry_order = 1,
        needs_quotient_dedup = false,
        uses_symbolic_det = false,
        is_overdetermined = false,
        notes = "21×21 (k=325 sym H) projective Lagrange Rayleigh–Ritz critical points on rank <= 3 5×5 matrices (no Z_2 doubling).",
        build = build_rayleigh_ritz_determinantal,
    ),
    (
        name = "rolling_shutter_scanline_532k",
        tier = :tier_b,
        arxiv = "2506.22069",
        citation = "Hruby, Duff, Pajdla et al. (2025), Setting C (C, 15, 5) Tab. 1",
        domain = "vision",
        expected_roots = 532_000,
        expected_orbits = 532_000,
        is_lower_bound = true,
        symmetry_order = 1,
        needs_quotient_dedup = false,
        uses_symbolic_det = false,
        is_overdetermined = false,
        notes = "89×89 (k=105) square gravity-prior rolling-shutter 15-scanline / 5-line minimal problem (532k+ lower bound).",
        build = build_rolling_shutter_scanline_532k,
    ),
    (
        name = "matmul_secant_sigma5",
        tier = :tier_b,
        arxiv = "1512.04312",
        citation = "Bernardi, Daleo, Hauenstein, Mourrain (2015), §5.9 #3",
        domain = "tensors",
        expected_roots = 581_584 * 120,
        expected_orbits = 581_584,
        is_lower_bound = false,
        symmetry_order = 120,
        needs_quotient_dedup = false,
        uses_symbolic_det = false,
        is_overdetermined = false,
        notes = "50×50 (k=50) degree of 5th secant variety σ_5(P^2 × P^3 × P^4) for matrix multiplication border rank; S_5 (|G|=120, expand_orbits=false).",
        build = build_matmul_secant_sigma5,
    ),
    (
        name = "projection_gr_d10",
        tier = :tier_b,
        arxiv = "2401.03684",
        citation = "Devriendt, Friedman, Reinke, Sturmfels (2024), Prop. 5.6 & Lem. 6.7",
        domain = "algebraic_geometry",
        expected_roots = 672_288,
        expected_orbits = 672_288,
        is_lower_bound = false,
        symmetry_order = 1,
        needs_quotient_dedup = false,
        uses_symbolic_det = false,
        is_overdetermined = false,
        notes = "45×45 (k=25) Lemma 6.7 square cubic witness system for projection Grassmannian pGr(5,10) of degree 672,288.",
        build = build_projection_gr_d10,
    ),
    (
        name = "rayleigh_ritz_binary_tt6",
        tier = :tier_b,
        arxiv = "2512.06939",
        citation = "Borovik, Friedman, Hoşten, Pfeffer (2025), Ex. 7.2 & Prop. 7.3",
        domain = "quantum_chemistry",
        expected_roots = 691_127,
        expected_orbits = 691_127,
        is_lower_bound = true,
        symmetry_order = 1,
        needs_quotient_dedup = false,
        uses_symbolic_det = false,
        is_overdetermined = false,
        notes = "14×14 (k=2080 sym H) Rayleigh–Ritz critical points on order-6 binary tensor train V_{(2)_6,(1,2,2,2,1)} (direct deg-4 chart).",
        build = build_rayleigh_ritz_binary_tt6,
    ),
    (
        name = "quartic_symmetroid_q4",
        tier = :tier_b,
        arxiv = "2110.06608",
        citation = "Breiding, Ikenmeyer, Michałek, Hodges (2021), §5.C Eq. (5.1)",
        domain = "algebraic_geometry",
        expected_roots = 849_998,
        expected_orbits = 849_998,
        is_lower_bound = true,
        symmetry_order = -1,
        needs_quotient_dedup = true,
        uses_symbolic_det = true,
        is_overdetermined = false,
        notes = "25×25 (k=900) quartic symmetroid Q_4 via 35 first-class 4×4 symbolic_det evaluations (no quartic expansion); deduplicate modulo w(b) ∈ C^35!",
        build = build_quartic_symmetroid_q4,
    ),
    (
        name = "resonance_arrangement_r6",
        tier = :tier_b,
        arxiv = "2412.20869",
        citation = "Reinke & Wang (2024), Alg. 1 & Tab. 2 (d=6)",
        domain = "hyperplane_arrangements",
        expected_roots = 1_066_044,
        expected_orbits = 1_066_044,
        is_lower_bound = false,
        symmetry_order = 1,
        needs_quotient_dedup = false,
        uses_symbolic_det = false,
        is_overdetermined = false,
        notes = "6×6 (k=64) rational Morse critical points for 63 hyperplanes of R_6 + positive quadric; 1,066,044 all-real roots (centered=true gives Z_2 533,022 orbits).",
        build = build_resonance_arrangement_r6,
    ),
    (
        name = "rolling_shutter_rs1_1628k",
        tier = :tier_b,
        arxiv = "2403.11295",
        citation = "Duff, Hruby, Pajdla et al. (2024), Fig. 4 (410020001), Eq. (33) & Lem. 41",
        domain = "vision",
        expected_roots = 1_627_967,
        expected_orbits = 1_627_967,
        is_lower_bound = true,
        symmetry_order = 1,
        needs_quotient_dedup = false,
        uses_symbolic_det = true,
        is_overdetermined = true,
        notes = "Overdetermined 45×42 (excess 3, k=36) 4 linear RS_1 cameras + 1 point + 2 lines; uses 3 first-class 3×3 symbolic_det(R_i)-1 eqs.",
        build = build_rolling_shutter_rs1_1628k,
    ),
    (
        name = "cc_flag_fl234_7",
        tier = :tier_b,
        arxiv = "2505.17276",
        citation = "Sverrisdóttir (2025), Thm. 5.3, Eq. (7.1) & Tab. 1",
        domain = "quantum_chemistry",
        expected_roots = 1_821_528,
        expected_orbits = 1_821_528,
        is_lower_bound = false,
        symmetry_order = 1,
        needs_quotient_dedup = false,
        uses_symbolic_det = true,
        is_overdetermined = false,
        notes = "20×20 (k=1630 sym H) Fock-space coupled cluster on flag variety Fl(2,3,4;7); uses 90 first-class 3×3 & 4×4 symbolic_det subminors.",
        build = build_cc_flag_fl234_7,
    ),
    (
        name = "pv_powerflow_c20",
        tier = :tier_b,
        arxiv = "2011.14977",
        citation = "Lindberg, Boston, Lesieutre (2020), Eq. (2.1), Lem. 3.1–3.3 & Ex. 4.2",
        domain = "power_systems",
        expected_roots = 1_323_272,
        expected_orbits = 330_818,
        is_lower_bound = false,
        symmetry_order = 4,
        needs_quotient_dedup = false,
        uses_symbolic_det = false,
        is_overdetermined = false,
        notes = "38×38 (k=20) pure-quadratic lossless C_20 cycle power flow; 1,847,560 total = 524,288 trivial + 1,323,272 nontrivial = 330,818 Z_2×Z_2 orbits.",
        build = build_pv_powerflow_c20,
    ),
]

const TIER_A_BENCHMARKS = [b for b in LARGE_SCALE_SUITE if b.tier === :tier_a]
const TIER_B_BENCHMARKS = [b for b in LARGE_SCALE_SUITE if b.tier === :tier_b]

function get_benchmark(name::AbstractString)
    idx = findfirst(b -> b.name == name, LARGE_SCALE_SUITE)
    idx === nothing && throw(KeyError("Unknown large-scale benchmark: $name"))
    return LARGE_SCALE_SUITE[idx]
end

function list_benchmarks(; tier::Union{Nothing, Symbol} = nothing)
    tier === nothing && return [b.name for b in LARGE_SCALE_SUITE]
    return [b.name for b in LARGE_SCALE_SUITE if b.tier === tier]
end

end # module LargeScaleSuite
