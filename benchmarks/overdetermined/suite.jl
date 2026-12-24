# Overdetermined (m > n) polynomial benchmark suite from the arXiv corpus,
# designed specifically to test overdetermined path tracking and overdetermined
# monodromy solvers in both HomotopyContinuation.jl v3 and v2.
#
# Solver-agnostic API: every entry in `OVERDETERMINED_SUITE` is a NamedTuple with:
#   - `name::String`
#   - `tier::Symbol` (:smoke, :vision, :high_excess, :physics, :edge_cases)
#   - `arxiv::String`
#   - `citation::String`
#   - `expected_roots::Union{Int,Nothing}`   (generic isolated complex root count;
#                                             or Dict/Int for special slices)
#   - `supports_monodromy::Bool`
#   - `notes::String`
#   - `build(Variable, System; rng=MersenneTwister(1)) -> NamedTuple`
#       returns:
#         F                 :: System (m > n equations in n variables)
#         m, n, k           :: Int (equations, variables, parameters)
#         x0                :: Union{Vector{ComplexF64}, Nothing}
#         p0                :: Union{Vector{ComplexF64}, Nothing}
#         p1                :: Union{Vector{ComplexF64}, Nothing} (generic consistent target)
#         p_inconsistent    :: Union{Vector{ComplexF64}, Nothing} (generic inconsistent target)
#         expected_roots    :: Int
#         group_action      :: Union{Function, Nothing}
#         extra             :: Dict{Symbol,Any}
#
# Both HomotopyContinuation v3 and v2 export `Variable` and `System` with
# `System(exprs; variables=vars, parameters=params)`.

module OverdeterminedSuite

using LinearAlgebra
using Random
using TOML

export OVERDETERMINED_SUITE, get_benchmark, list_benchmarks

const DECOMP_ROOT = normpath(joinpath(@__DIR__, "..", "decomposition"))
const SYS_ROOT = normpath(joinpath(@__DIR__, "..", "systems"))

# ---------------------------------------------------------------------------
# Non-conjugating algebraic helpers (safe on symbolic Expressions & ComplexF64)
# ---------------------------------------------------------------------------

_dot(u, v) = sum(u[i] * v[i] for i in eachindex(u, v))
_cross(u, v) = [
    u[2] * v[3] - u[3] * v[2],
    u[3] * v[1] - u[1] * v[3],
    u[1] * v[2] - u[2] * v[1],
]
_skew(t) = [
    0     -t[3]  t[2];
    t[3]   0    -t[1];
    -t[2]  t[1]   0
]
_tr(M) = sum(M[i, i] for i in 1:size(M, 1))
_det2(A, r1, r2, c1, c2) = A[r1, c1] * A[r2, c2] - A[r1, c2] * A[r2, c1]
function _det3(M)
    return M[1, 1] * (M[2, 2] * M[3, 3] - M[2, 3] * M[3, 2]) -
        M[1, 2] * (M[2, 1] * M[3, 3] - M[2, 3] * M[3, 1]) +
        M[1, 3] * (M[2, 1] * M[3, 2] - M[2, 2] * M[3, 1])
end
function _det_laplace(M)
    k = size(M, 1)
    k == 1 && return M[1, 1]
    k == 2 && return M[1, 1] * M[2, 2] - M[1, 2] * M[2, 1]
    k == 3 && return _det3(M)
    acc = nothing
    for j in 1:k
        cols = [c for c in 1:k if c != j]
        sub = _det_laplace(M[2:k, cols])
        term = isodd(j) ? M[1, j] * sub : -(M[1, j] * sub)
        acc = acc === nothing ? term : acc + term
    end
    return acc
end
function _mat_mul(A, B)
    m, r = size(A)
    r2, n = size(B)
    @assert r == r2
    return [sum(A[i, k] * B[k, j] for k in 1:r) for i in 1:m, j in 1:n]
end
function _mat_vec(A, v)
    m, r = size(A)
    return [sum(A[i, k] * v[k] for k in 1:r) for i in 1:m]
end
_mat_T(A) = [A[j, i] for i in 1:size(A, 2), j in 1:size(A, 1)]

_rc(rng) = randn(rng, ComplexF64)
_rc(rng, dims...) = randn(rng, ComplexF64, dims...)

function _rand_so3(rng)
    A = _rc(rng, 3, 3)
    S = A - transpose(A)
    return (Matrix{ComplexF64}(I, 3, 3) - S) \ (Matrix{ComplexF64}(I, 3, 3) + S)
end

function _cayley_R_tilde(a, b, c)
    return [
        1 + a^2 - b^2 - c^2   2 * (a * b - c)       2 * (a * c + b);
        2 * (a * b + c)       1 - a^2 + b^2 - c^2   2 * (b * c - a);
        2 * (a * c - b)       2 * (b * c + a)       1 - a^2 - b^2 + c^2
    ]
end

# Non-conjugating nullspace via transpose SVD (A * N == 0, A ∈ C^{r × n})
function _alg_nullspace(A::AbstractMatrix{ComplexF64})
    # Solve A * v = 0 using standard complex SVD of A (note: V in svd(A) gives A*V = U*S,
    # Wait: svd(A) returns A = U * Diagonal(S) * Vt where Vt = V', so columns of V are
    # right singular vectors: A * v = 0 <=> conj(row of Vt) = v! Yes! A * V[:, k] == 0!)
    F = svd(A; full = true)
    r = count(s -> s > 1.0e-10 * max(1.0, F.S[1]), F.S)
    return Matrix{ComplexF64}(F.V[:, (r + 1):end])
end

# Minimal TOML AST evaluator (compatible with both HomotopyContinuation v3 and v2)
function _eval_ast(ex, env)
    ex isa Number && return ex
    ex isa Symbol && return ex === :im ? im : env[ex]
    ex isa Expr && ex.head == :call || error("Unsupported expr: $ex")
    op = ex.args[1]
    args = [_eval_ast(a, env) for a in ex.args[2:end]]
    op === :^ && return args[1]^Int(args[2])
    op === :+ && return reduce(+, args)
    op === :* && return reduce(*, args)
    op === :- && return length(args) == 1 ? -args[1] : args[1] - args[2]
    op === :/ && return args[1] / args[2]
    op === :sqrt && return sqrt(args[1])
    error("Unsupported op: $op")
end

function _load_toml_equations(relpath::String, Variable; root = DECOMP_ROOT)
    d = TOML.parsefile(joinpath(root, relpath))
    vnames = Symbol.(d["variables"])
    vars = [Variable(v) for v in vnames]
    env = Dict{Symbol, Any}(vnames[i] => vars[i] for i in eachindex(vars))
    eqs = [_eval_ast(Meta.parse(s), env) for s in d["equations"]]
    return (; d, vars, eqs)
end

_to_vars(Variable, xs) = Variable[x for x in xs]
function _make_sys(eqs, vars, params, Variable, System)
    v = _to_vars(Variable, vars)
    if params === nothing || isempty(params)
        return System(eqs; variables = v)
    end
    return System(eqs; variables = v, parameters = _to_vars(Variable, params))
end

# Append d parameterized affine linear slices (+ optional 1 projective chart) to a variety V
# Parameter layout: for each slice j = 1..d, (a_{j,1},...,a_{j,n}, b_j);
# if projective=true, chart c_1*x_1 + ... + c_n*x_n - 1 = 0 with fixed generic c_0 (or parameterized)
function _slice_variety(
        eqs, vars, d::Int, x0::Vector{ComplexF64}, Variable, System;
        projective::Bool = false, rng = MersenneTwister(1)
    )
    n = length(vars)
    params = Any[]
    slice_eqs = Any[]
    p0 = ComplexF64[]
    p1 = ComplexF64[]
    for j in 1:d
        aj = [Variable(Symbol("a_$(j)_$i")) for i in 1:n]
        bj = Variable(Symbol("b_$j"))
        append!(params, aj); push!(params, bj)
        push!(slice_eqs, _dot(aj, vars) + bj)
        a0 = _rc(rng, n)
        b0 = -_dot(a0, x0)
        append!(p0, a0); push!(p0, b0)
        append!(p1, _rc(rng, n + 1))
    end
    if projective
        c = [Variable(Symbol("c_$i")) for i in 1:n]
        append!(params, c)
        push!(slice_eqs, _dot(c, vars) - 1)
        c0 = _rc(rng, n)
        c0 ./= _dot(c0, x0)
        append!(p0, c0)
        append!(p1, _rc(rng, n))
    end
    all_eqs = vcat(eqs, slice_eqs)
    F = _make_sys(all_eqs, vars, params, Variable, System)
    return (; F, m = length(all_eqs), n, k = length(params), x0, p0, p1)
end

# ---------------------------------------------------------------------------
# TIER 1: Tiny Smoke & Unit Tests (m <= 16, 3-10 roots)
# ---------------------------------------------------------------------------

function build_twisted_cubic_slice(Variable, System; rng = MersenneTwister(1))
    # arXiv:1710.06362 Ex. 3.1 / arXiv:1912.04394 Sec. 1.2: 3 quadrics + 1 slice + 1 chart = 5x4, 3 roots
    vars = [Variable(Symbol("x$i")) for i in 0:3]
    eqs = [
        vars[1] * vars[3] - vars[2]^2,
        vars[2] * vars[3] - vars[1] * vars[4],
        vars[2] * vars[4] - vars[3]^2,
    ]
    t0 = _rc(rng)
    x0 = ComplexF64[1, t0, t0^2, t0^3]
    res = _slice_variety(eqs, vars, 1, x0, Variable, System; projective = true, rng)
    return (;
        res..., p_inconsistent = nothing, expected_roots = 3, group_action = nothing,
        extra = Dict{Symbol, Any}(:degrees => [2, 2, 2, 1, 1]),
    )
end

function build_seiler_prime_curve_slice(Variable, System; rng = MersenneTwister(2))
    # arXiv:1602.00700 Sec. 8.4: 3 quadrics + 1 slice = 4x3, 3 roots
    loaded = _load_toml_equations("surfaces_curves/seiler_prime_curve.toml", Variable)
    t0 = _rc(rng)
    x0 = ComplexF64[t0^2, t0 - t0^3, t0^3]
    res = _slice_variety(loaded.eqs, loaded.vars, 1, x0, Variable, System; projective = false, rng)
    return (;
        res..., p_inconsistent = nothing, expected_roots = 3, group_action = nothing,
        extra = Dict{Symbol, Any}(:degrees => [2, 2, 2, 1]),
    )
end

function build_eigenvector_pencil_n4_slice(Variable, System; rng = MersenneTwister(3))
    # arXiv:2606.20432 Prop. 2.2: 4 cubics (3x3 minors of [H1*x | H2*x | x]) + 1 slice + 1 chart = 6x4, 6 roots
    # Exact matrices from benchmarks/decomposition/surfaces_curves/eigenvector_pencil_n4_sextic.toml
    H1 = ComplexF64[
        1  2 -1  0;
        0 -2  1  3;
        2  0  1 -1;
        -1  1  2  2
    ]
    H2 = ComplexF64[
        0 -1  2  1;
        3  1  0 -2;
        -1  2 -1  1;
        1  0 -2  3
    ]
    loaded = _load_toml_equations("surfaces_curves/eigenvector_pencil_n4_sextic.toml", Variable)
    mu0 = _rc(rng)
    ev = eigen(H1 + mu0 * H2)
    x0 = ComplexF64.(ev.vectors[:, 1])
    res = _slice_variety(loaded.eqs, loaded.vars, 1, x0, Variable, System; projective = true, rng)
    return (;
        res..., p_inconsistent = nothing, expected_roots = 6, group_action = nothing,
        extra = Dict{Symbol, Any}(:degrees => [3, 3, 3, 3, 1, 1]),
    )
end

function build_minors_3x5_linear(Variable, System; rng = MersenneTwister(4))
    # Parameterized 3x5 linear-entry maximal minors: 10 cubics in 3 vars (excess 7), 10 roots
    # (Squared-up 3x3 Bezout = 27 -> 17 excess roots). Companion to fixed benchmarks/systems/hcjl/minors_3x5.toml.
    x = [Variable(Symbol("x$i")) for i in 1:3]
    A0 = [Variable(Symbol("a0_$(i)_$j")) for i in 1:3, j in 1:5]
    A1 = [Variable(Symbol("a1_$(i)_$j")) for i in 1:3, j in 1:5]
    A2 = [Variable(Symbol("a2_$(i)_$j")) for i in 1:3, j in 1:5]
    A3 = [Variable(Symbol("a3_$(i)_$j")) for i in 1:3, j in 1:5]
    M = A0 .+ x[1] .* A1 .+ x[2] .* A2 .+ x[3] .* A3
    eqs = Any[]
    for c1 in 1:5, c2 in (c1 + 1):5, c3 in (c2 + 1):5
        push!(eqs, _det3(M[:, [c1, c2, c3]]))
    end
    params = vcat(vec(A0), vec(A1), vec(A2), vec(A3))
    F = _make_sys(eqs, x, params, Variable, System)
    # Seed fabrication: M(x0) = U*V (rank 2)
    x0 = _rc(rng, 3)
    A1_0, A2_0, A3_0 = _rc(rng, 3, 5), _rc(rng, 3, 5), _rc(rng, 3, 5)
    R2 = _rc(rng, 3, 2) * _rc(rng, 2, 5)
    A0_0 = R2 - x0[1] * A1_0 - x0[2] * A2_0 - x0[3] * A3_0
    p0 = vcat(vec(A0_0), vec(A1_0), vec(A2_0), vec(A3_0))
    p1 = _rc(rng, length(params))
    return (;
        F, m = 10, n = 3, k = length(params), x0, p0, p1, p_inconsistent = nothing,
        expected_roots = 10, group_action = nothing,
        extra = Dict{Symbol, Any}(:degrees => fill(3, 10), :squared_bezout => 27),
    )
end

function build_five_point_demazure_reduced(Variable, System; rng = MersenneTwister(5))
    # arXiv:2112.03444 Sec. 4 Eqs. (8)-(10): nullspace-reduced 5-pt essential matrix
    # 9 Demazure cubics (+ optional det(E)=0) in 3 vars (excess 6), 10 roots (vs 27 Bezout)
    a = [Variable(Symbol("a$i")) for i in 1:3]
    E1 = [Variable(Symbol("e1_$(i)_$j")) for i in 1:3, j in 1:3]
    E2 = [Variable(Symbol("e2_$(i)_$j")) for i in 1:3, j in 1:3]
    E3 = [Variable(Symbol("e3_$(i)_$j")) for i in 1:3, j in 1:3]
    E4 = [Variable(Symbol("e4_$(i)_$j")) for i in 1:3, j in 1:3]
    E = a[1] .* E1 .+ a[2] .* E2 .+ a[3] .* E3 .+ E4
    EEt = _mat_mul(E, _mat_T(E))
    trEEt = _tr(EEt)
    D = 2 .* _mat_mul(EEt, E) .- trEEt .* E
    eqs = vec(D) # 9 Demazure cubics (already full column rank 3 on essential variety!)
    params = vcat(vec(E1), vec(E2), vec(E3), vec(E4))
    F = _make_sys(eqs, a, params, Variable, System)
    # Seed fabrication
    R0 = _rand_so3(rng)
    t0 = _rc(rng, 3)
    E0 = _skew(t0) * R0
    x0 = _rc(rng, 3)
    E1_0, E2_0, E3_0 = _rc(rng, 3, 3), _rc(rng, 3, 3), _rc(rng, 3, 3)
    E4_0 = E0 - x0[1] * E1_0 - x0[2] * E2_0 - x0[3] * E3_0
    p0 = vcat(vec(E1_0), vec(E2_0), vec(E3_0), vec(E4_0))
    p1 = _rc(rng, length(params))
    return (;
        F, m = 9, n = 3, k = length(params), x0, p0, p1, p_inconsistent = nothing,
        expected_roots = 10, group_action = nothing,
        extra = Dict{Symbol, Any}(:degrees => fill(3, 9), :squared_bezout => 27),
    )
end

function build_five_point_demazure_full(Variable, System; rng = MersenneTwister(6))
    # arXiv:1710.06362 Sec. 7.1 / arXiv:2212.01596 Sec. 1: full E-matrix 5-pt Demazure
    # 9 Demazure cubics + det(E) + 5 epipolar linear eqs + 1 affine chart = 16x9 (excess 7), 10 roots
    E = [Variable(Symbol("e_$(i)_$j")) for i in 1:3, j in 1:3]
    vars = vec(E)
    u = [[Variable(Symbol("u_$(i)_$k")) for k in 1:3] for i in 1:5]
    v = [[Variable(Symbol("v_$(i)_$k")) for k in 1:3] for i in 1:5]
    c = [Variable(Symbol("c_$k")) for k in 1:9]
    EEt = _mat_mul(E, _mat_T(E))
    D = 2 .* _mat_mul(EEt, E) .- _tr(EEt) .* E
    eqs = Any[vec(D)...; _det3(E)]
    for i in 1:5
        push!(eqs, _dot(u[i], _mat_vec(E, v[i])))
    end
    push!(eqs, _dot(c, vars) - 1)
    params = vcat(vcat(u...), vcat(v...), c)
    F = _make_sys(eqs, vars, params, Variable, System)
    # Seed: E0 = [t0]_x * R0; u_i = R0 * v_i + t0 => u_i^T [t0]_x R0 v_i = 0
    R0 = _rand_so3(rng)
    t0 = _rc(rng, 3)
    E0 = _skew(t0) * R0
    c0 = _rc(rng, 9)
    E0 ./= _dot(c0, vec(E0))
    v0 = [_rc(rng, 3) for _ in 1:5]
    u0 = [R0 * v0[i] + t0 for i in 1:5]
    p0 = vcat(vcat(u0...), vcat(v0...), c0)
    p1 = _rc(rng, length(params))
    return (;
        F, m = 16, n = 9, k = length(params), x0 = vec(E0), p0, p1, p_inconsistent = nothing,
        expected_roots = 10, group_action = nothing,
        extra = Dict{Symbol, Any}(:degrees => vcat(fill(3, 10), fill(1, 6))),
    )
end

# ---------------------------------------------------------------------------
# TIER 2: Computer Vision Minimal Problems (7 - 312 roots, natively m > n)
# ---------------------------------------------------------------------------

function _build_five_point_Rt_impl(Variable, System; redundant::Bool = false, rng = MersenneTwister(7))
    # arXiv:2507.10407 Sec. 2.3 & Sec. 5 (verbatim M2 code): 5-pt pose in (t, R)
    # 6 distinct (or 9 verbatim) orthogonality + det(R)-1 + 5 epipolar = 12x11 (or 15x11), 20 roots
    t1, t2 = Variable(:t1), Variable(:t2)
    R = [Variable(Symbol("r_$(i)_$j")) for i in 1:3, j in 1:3]
    vars = vcat([t1, t2], vec(R))
    p1v = [[Variable(Symbol("p1_$(i)_$k")) for k in 1:3] for i in 1:5]
    p2v = [[Variable(Symbol("p2_$(i)_$k")) for k in 1:3] for i in 1:5]
    params = vcat(vcat(p1v...), vcat(p2v...))

    RRt = _mat_mul(R, _mat_T(R))
    eqs = Any[]
    for i in 1:3, j in (redundant ? (1:3) : (i:3))
        push!(eqs, RRt[i, j] - (i == j ? 1 : 0))
    end
    push!(eqs, _det3(R) - 1)
    E = _mat_mul(_skew(Any[t1, t2, 1]), R)
    for i in 1:5
        push!(eqs, _dot(p2v[i], _mat_vec(E, p1v[i])))
    end
    F = _make_sys(eqs, vars, params, Variable, System)

    R0 = _rand_so3(rng)
    t1_0, t2_0 = _rc(rng), _rc(rng)
    t0 = ComplexF64[t1_0, t2_0, 1.0]
    p1_0 = [_rc(rng, 3) for _ in 1:5]
    p2_0 = [R0 * p1_0[i] + t0 for i in 1:5]
    x0 = vcat(ComplexF64[t1_0, t2_0], vec(R0))
    p0 = vcat(vcat(p1_0...), vcat(p2_0...))
    p1 = _rc(rng, length(params))

    # Z2 twisted-pair deck symmetry: (t, R) -> (t, (2/(t^T t) * t*t^T - I) * R)
    twisted_pair = function (x)
        tv = [x[1], x[2], one(x[1])]
        Rm = reshape(x[3:11], 3, 3)
        H = (2 / _dot(tv, tv)) * (tv * transpose(tv)) - Matrix{eltype(x)}(I, 3, 3)
        return vcat(x[1:2], vec(H * Rm))
    end
    return (;
        F, m = length(eqs), n = 11, k = length(params), x0, p0, p1, p_inconsistent = nothing,
        expected_roots = 20, group_action = twisted_pair,
        extra = Dict{Symbol, Any}(:galois_group => "C_2^9 ⋊ S_10", :orbits => 10),
    )
end

build_five_point_Rt(Variable, System; rng = MersenneTwister(7)) =
    _build_five_point_Rt_impl(Variable, System; redundant = false, rng)
build_five_point_Rt_redundant(Variable, System; rng = MersenneTwister(8)) =
    _build_five_point_Rt_impl(Variable, System; redundant = true, rng)

function build_six_point_radial_distortion(Variable, System; rng = MersenneTwister(9))
    # arXiv:1710.06362 Sec. 7.2 Eq. (12): 6-pt radial distortion relative pose in P^8 x C
    # 9 Demazure cubics + 6 quartic radial-epipolar + 1 affine chart = 16x10 (excess 6), 52 roots
    E = [Variable(Symbol("e_$(i)_$j")) for i in 1:3, j in 1:3]
    lam = Variable(:lam)
    vars = vcat(vec(E), [lam])
    xp = [[Variable(Symbol("x_$(i)_$k")) for k in 1:2] for i in 1:6]
    yp = [[Variable(Symbol("y_$(i)_$k")) for k in 1:2] for i in 1:6]
    c = [Variable(Symbol("c_$k")) for k in 1:9]
    params = vcat(vcat(xp...), vcat(yp...), c)

    EEt = _mat_mul(E, _mat_T(E))
    D = 2 .* _mat_mul(EEt, E) .- _tr(EEt) .* E
    eqs = Any[vec(D)...]
    for i in 1:6
        qi = Any[xp[i][1], xp[i][2], 1 + lam * (xp[i][1]^2 + xp[i][2]^2)]
        pi = Any[yp[i][1], yp[i][2], 1 + lam * (yp[i][1]^2 + yp[i][2]^2)]
        push!(eqs, _dot(pi, _mat_vec(E, qi)))
    end
    push!(eqs, _dot(c, vec(E)) - 1)
    F = _make_sys(eqs, vars, params, Variable, System)

    # Seed fabrication: solve quadratic for y_{i,2} given random x_i, y_{i,1}
    R0 = _rand_so3(rng)
    t0 = _rc(rng, 3)
    E0 = _skew(t0) * R0
    c0 = _rc(rng, 9)
    E0 ./= _dot(c0, vec(E0))
    lam0 = _rc(rng)
    xp0 = [_rc(rng, 2) for _ in 1:6]
    yp0 = Vector{Vector{ComplexF64}}(undef, 6)
    for i in 1:6
        q0 = ComplexF64[xp0[i][1], xp0[i][2], 1 + lam0 * (xp0[i][1]^2 + xp0[i][2]^2)]
        ell = E0 * q0
        y1 = _rc(rng)
        qa = ell[3] * lam0
        qb = ell[2]
        qc = ell[1] * y1 + ell[3] * (1 + lam0 * y1^2)
        y2 = (-qb + sqrt(qb^2 - 4 * qa * qc)) / (2 * qa)
        yp0[i] = ComplexF64[y1, y2]
    end
    x0 = vcat(vec(E0), [lam0])
    p0 = vcat(vcat(xp0...), vcat(yp0...), c0)
    p1 = _rc(rng, length(params))
    return (;
        F, m = 16, n = 10, k = length(params), x0, p0, p1, p_inconsistent = nothing,
        expected_roots = 52, group_action = nothing,
        extra = Dict{Symbol, Any}(:degrees => vcat(fill(3, 9), fill(4, 6), [1])),
    )
end

function _projective_3view_cameras(Variable)
    a = [Variable(Symbol("a$i")) for i in 1:7]
    b = [Variable(Symbol("b$i")) for i in 1:11]
    vars = vcat(a, b)
    P1 = Any[1 0 0 0; 0 1 0 0; 0 0 1 0]
    P2 = Any[0 0 0 1; a[1] a[2] a[3] a[4]; a[5] a[6] 1 a[7]]
    P3 = Any[b[1] b[2] b[3] b[4]; b[5] b[6] b[7] b[8]; b[9] b[10] b[11] 1]
    return vars, P1, P2, P3
end

function _projective_3view_cameras_num(a0, b0)
    P1 = ComplexF64[1 0 0 0; 0 1 0 0; 0 0 1 0]
    P2 = ComplexF64[0 0 0 1; a0[1] a0[2] a0[3] a0[4]; a0[5] a0[6] 1 a0[7]]
    P3 = ComplexF64[b0[1] b0[2] b0[3] b0[4]; b0[5] b0[6] b0[7] b0[8]; b0[9] b0[10] b0[11] 1]
    return P1, P2, P3
end

function _point_red_2x4(Q2, t2, Q3, t3, x1, u2, w2, u3, w3)
    # Ideal-preserving 2x4 reduction of 4x6 CP matrix (1903.10008 Eq. (7) + fn. 7)
    r21, r22, r23 = Q2[1, :], Q2[2, :], Q2[3, :]
    r31, r32, r33 = Q3[1, :], Q3[2, :], Q3[3, :]
    return Any[
        _dot(r21 .- u2 .* r23, x1)   _dot(r22 .- w2 .* r23, x1)   _dot(r31 .- u3 .* r33, x1)   _dot(r32 .- w3 .* r33, x1);
        t2[1] - u2 * t2[3]           t2[2] - w2 * t2[3]           t3[1] - u3 * t3[3]           t3[2] - w3 * t3[3]
    ]
end

function _all_2x2_minors(M)
    eqs = Any[]
    nc = size(M, 2)
    for c1 in 1:nc, c2 in (c1 + 1):nc
        push!(eqs, _det2(M, 1, 2, c1, c2))
    end
    return eqs
end

function _all_3x3_minors_4x3(M)
    return [_det3(M[[r for r in 1:4 if r != drop], :]) for drop in 1:4]
end

function build_projective_2pt_6line(Variable, System; rng = MersenneTwister(10))
    # arXiv:2503.04351 Table 9 (2,0,6,0): 2 free pts + 6 free lines in 3 projective views
    # 12 point quadrics + 24 bilinear line quadrics = 36x18 (excess 18, m = 2n!), 7 roots!
    vars, P1, P2, P3 = _projective_3view_cameras(Variable)
    P1T, P2T, P3T = _mat_T(P1), _mat_T(P2), _mat_T(P3)
    Q2, t2 = P2[:, 1:3], P2[:, 4]
    Q3, t3 = P3[:, 1:3], P3[:, 4]
    params = Any[]
    eqs = Any[]
    # 2 free points
    for i in 1:2
        u1, w1 = Variable(Symbol("pu1_$i")), Variable(Symbol("pw1_$i"))
        u2, w2 = Variable(Symbol("pu2_$i")), Variable(Symbol("pw2_$i"))
        u3, w3 = Variable(Symbol("pu3_$i")), Variable(Symbol("pw3_$i"))
        append!(params, [u1, w1, u2, w2, u3, w3])
        M = _point_red_2x4(Q2, t2, Q3, t3, Any[u1, w1, 1], u2, w2, u3, w3)
        append!(eqs, _all_2x2_minors(M))
    end
    # 6 free lines
    for j in 1:6
        ls = Any[]
        for v in 1:3
            lu, lw = Variable(Symbol("lu_$(v)_$j")), Variable(Symbol("lw_$(v)_$j"))
            append!(params, [lu, lw])
            push!(ls, Any[lu, lw, 1])
        end
        Mj = hcat(_mat_vec(P1T, ls[1]), _mat_vec(P2T, ls[2]), _mat_vec(P3T, ls[3]))
        append!(eqs, _all_3x3_minors_4x3(Mj))
    end
    F = _make_sys(eqs, vars, params, Variable, System)

    # Seed fabrication
    a0, b0 = _rc(rng, 7), _rc(rng, 11)
    P1n, P2n, P3n = _projective_3view_cameras_num(a0, b0)
    Ps = (P1n, P2n, P3n)
    p0 = ComplexF64[]
    for _ in 1:2
        X = _rc(rng, 4)
        for v in 1:3
            y = Ps[v] * X
            push!(p0, y[1] / y[3], y[2] / y[3])
        end
    end
    for _ in 1:6
        A, B = _rc(rng, 4), _rc(rng, 4)
        for v in 1:3
            lv = _cross(Ps[v] * A, Ps[v] * B)
            push!(p0, lv[1] / lv[3], lv[2] / lv[3])
        end
    end
    p1 = _rc(rng, length(params))
    return (;
        F, m = 36, n = 18, k = length(params), x0 = vcat(a0, b0), p0, p1,
        p_inconsistent = nothing, expected_roots = 7, group_action = nothing,
        extra = Dict{Symbol, Any}(:squared_bezout => 2^18),
    )
end

function build_projective_9line_3view(Variable, System; rng = MersenneTwister(11))
    # arXiv:2503.04351 Table 9 (0,0,9,0): 9 free lines in 3 projective views
    # 36 bilinear quadrics in 18 vars (excess 18, m = 2n!), 36 roots
    vars, P1, P2, P3 = _projective_3view_cameras(Variable)
    P1T, P2T, P3T = _mat_T(P1), _mat_T(P2), _mat_T(P3)
    params = Any[]
    eqs = Any[]
    for j in 1:9
        ls = Any[]
        for v in 1:3
            lu, lw = Variable(Symbol("lu_$(v)_$j")), Variable(Symbol("lw_$(v)_$j"))
            append!(params, [lu, lw])
            push!(ls, Any[lu, lw, 1])
        end
        Mj = hcat(_mat_vec(P1T, ls[1]), _mat_vec(P2T, ls[2]), _mat_vec(P3T, ls[3]))
        append!(eqs, _all_3x3_minors_4x3(Mj))
    end
    F = _make_sys(eqs, vars, params, Variable, System)

    a0, b0 = _rc(rng, 7), _rc(rng, 11)
    Ps = _projective_3view_cameras_num(a0, b0)
    p0 = ComplexF64[]
    for _ in 1:9
        A, B = _rc(rng, 4), _rc(rng, 4)
        for v in 1:3
            lv = _cross(Ps[v] * A, Ps[v] * B)
            push!(p0, lv[1] / lv[3], lv[2] / lv[3])
        end
    end
    p1 = _rc(rng, length(params))
    return (;
        F, m = 36, n = 18, k = length(params), x0 = vcat(a0, b0), p0, p1,
        p_inconsistent = nothing, expected_roots = 36, group_action = nothing,
        extra = Dict{Symbol, Any}(:squared_bezout => 2^18),
    )
end

function _calibrated_3view_setup(Variable)
    a2, b2, c2, t22, t23 = Variable(:a2), Variable(:b2), Variable(:c2), Variable(:t22), Variable(:t23)
    a3, b3, c3, t31, t32, t33 = Variable(:a3), Variable(:b3), Variable(:c3), Variable(:t31), Variable(:t32), Variable(:t33)
    vars = [a2, b2, c2, t22, t23, a3, b3, c3, t31, t32, t33]
    R2 = _cayley_R_tilde(a2, b2, c2)
    R3 = _cayley_R_tilde(a3, b3, c3)
    t2 = Any[1, t22, t23]
    t3 = Any[t31, t32, t33]
    return vars, R2, t2, R3, t3
end

function _calibrated_3view_num(x0)
    P1 = ComplexF64[1 0 0 0; 0 1 0 0; 0 0 1 0]
    R2 = ComplexF64.(_cayley_R_tilde(x0[1], x0[2], x0[3]))
    t2 = ComplexF64[1.0, x0[4], x0[5]]
    R3 = ComplexF64.(_cayley_R_tilde(x0[6], x0[7], x0[8]))
    t3 = ComplexF64[x0[9], x0[10], x0[11]]
    return (P1, hcat(R2, t2), hcat(R3, t3))
end

function build_calibrated_3collinear_1pt(Variable, System; rng = MersenneTwister(12))
    # arXiv:1903.10008 Table 1 (3100_0): 3 collinear pts + 1 free pt in 3 calibrated views
    # 24 cubics in 11 vars (excess 13), 64 roots
    vars, R2, t2, R3, t3 = _calibrated_3view_setup(Variable)
    params = Any[]
    u = [Any[Variable(Symbol("u_$(v)_$i")) for i in (1, 2, 4)] for v in 1:3]
    w = [Any[Variable(Symbol("w_$(v)_$i")) for i in (1, 2, 4)] for v in 1:3]
    sv = [Variable(Symbol("s_$v")) for v in 1:3]
    for v in 1:3
        for idx in 1:3
            push!(params, u[v][idx], w[v][idx])
        end
        push!(params, sv[v])
    end
    # 4 points: idx 1, 2, collinear 3 = (1-s)*p1 + s*p2, idx 4
    pts_u = [[u[v][1], u[v][2], (1 - sv[v]) * u[v][1] + sv[v] * u[v][2], u[v][3]] for v in 1:3]
    pts_w = [[w[v][1], w[v][2], (1 - sv[v]) * w[v][1] + sv[v] * w[v][2], w[v][3]] for v in 1:3]
    eqs = Any[]
    for i in 1:4
        M = _point_red_2x4(
            R2, t2, R3, t3, Any[pts_u[1][i], pts_w[1][i], 1],
            pts_u[2][i], pts_w[2][i], pts_u[3][i], pts_w[3][i]
        )
        append!(eqs, _all_2x2_minors(M))
    end
    F = _make_sys(eqs, vars, params, Variable, System)

    x0 = _rc(rng, 11)
    Ps = _calibrated_3view_num(x0)
    X1, X2, X4 = _rc(rng, 4), _rc(rng, 4), _rc(rng, 4)
    mu = _rc(rng)
    X3 = X1 + mu * X2
    p0 = ComplexF64[]
    for v in 1:3
        y1, y2, y3, y4 = Ps[v] * X1, Ps[v] * X2, Ps[v] * X3, Ps[v] * X4
        u1, w1 = y1[1] / y1[3], y1[2] / y1[3]
        u2, w2 = y2[1] / y2[3], y2[2] / y2[3]
        u4, w4 = y4[1] / y4[3], y4[2] / y4[3]
        s0 = (mu * y2[3]) / (y1[3] + mu * y2[3])
        append!(p0, [u1, w1, u2, w2, u4, w4, s0])
    end
    p1 = _rc(rng, length(params))
    return (;
        F, m = 24, n = 11, k = length(params), x0, p0, p1, p_inconsistent = nothing,
        expected_roots = 64, group_action = nothing,
        extra = Dict{Symbol, Any}(:degrees => fill(3, 24)),
    )
end

function build_rolling_shutter_7pt_linear(Variable, System; rng = MersenneTwister(13))
    # arXiv:2403.11295 Fig. 4 & App. A.6 (270000001): 7-pt linear RS1 relative pose
    # 6 orthogonality + det(R2)-1 + 7 RS1 epipolar = 14x13 (excess 1), 140 roots (no twisted pair!)
    R = [Variable(Symbol("r_$(i)_$j")) for i in 1:3, j in 1:3]
    t21, t22, s1, s2 = Variable(:t21), Variable(:t22), Variable(:s1), Variable(:s2)
    vars = vcat(vec(R), [t21, t22, s1, s2])
    beta1, beta2 = Variable(:beta1), Variable(:beta2)
    v1 = [Variable(Symbol("v1_$j")) for j in 1:7]
    u1 = [Variable(Symbol("u1_$j")) for j in 1:7]
    v2 = [Variable(Symbol("v2_$j")) for j in 1:7]
    u2 = [Variable(Symbol("u2_$j")) for j in 1:7]
    params = vcat([beta1, beta2], v1, u1, v2, u2)

    RRt = _mat_mul(R, _mat_T(R))
    eqs = Any[]
    for i in 1:3, j in i:3
        push!(eqs, RRt[i, j] - (i == j ? 1 : 0))
    end
    push!(eqs, _det3(R) - 1)
    t_sk = _skew(Any[t21, t22, 1])
    d1_sk = _skew(Any[1, beta1, 0])
    d2_sk = _skew(Any[1, beta2, 0])
    E0m = _mat_mul(t_sk, R)
    Rd1 = _mat_mul(R, d1_sk)
    d2R = _mat_mul(d2_sk, R)
    for j in 1:7
        y1 = Any[v1[j], u1[j], 1]
        y2 = Any[v2[j], u2[j], 1]
        Ej = E0m .+ (s1 * v1[j]) .* Rd1 .- (s2 * v2[j]) .* d2R
        push!(eqs, _dot(y2, _mat_vec(Ej, y1)))
    end
    F = _make_sys(eqs, vars, params, Variable, System)

    # Seed fabrication (Eq. (33) of 2403.11295)
    R0 = _rand_so3(rng)
    t21_0, t22_0, s1_0, s2_0 = _rc(rng), _rc(rng), _rc(rng), _rc(rng)
    b1_0, b2_0 = _rc(rng), _rc(rng)
    t2_0 = ComplexF64[t21_0, t22_0, 1.0]
    d1_0 = ComplexF64[s1_0, s1_0 * b1_0, 0.0]
    d2_0 = ComplexF64[s2_0, s2_0 * b2_0, 0.0]
    v1_0, u1_0, v2_0, u2_0 = ComplexF64[], ComplexF64[], ComplexF64[], ComplexF64[]
    for _ in 1:7
        X = _rc(rng, 3)
        Z1 = X
        Z2 = R0 * X + t2_0
        v1j = Z1[1] / (Z1[3] + d1_0[1])
        u1j = (Z1[2] - d1_0[2] * v1j) / Z1[3]
        v2j = Z2[1] / (Z2[3] + d2_0[1])
        u2j = (Z2[2] - d2_0[2] * v2j) / Z2[3]
        push!(v1_0, v1j); push!(u1_0, u1j); push!(v2_0, v2j); push!(u2_0, u2j)
    end
    x0 = vcat(vec(R0), ComplexF64[t21_0, t22_0, s1_0, s2_0])
    p0 = vcat(ComplexF64[b1_0, b2_0], v1_0, u1_0, v2_0, u2_0)
    p1 = _rc(rng, length(params))
    return (;
        F, m = 14, n = 13, k = length(params), x0, p0, p1, p_inconsistent = nothing,
        expected_roots = 140, group_action = nothing,
        extra = Dict{Symbol, Any}(:degrees => vcat(fill(2, 6), [3], fill(2, 7))),
    )
end

function build_cleveland_3pt_1line(Variable, System; rng = MersenneTwister(14))
    # arXiv:1903.10008 Table 1 (3010_0 "Cleveland"): 3 free pts + 1 free line in 3 calib. views
    # 18 point cubics + 4 line LC minors (3 cubics + 1 quartic) = 22x11 (excess 11), 216 roots
    vars, R2, t2, R3, t3 = _calibrated_3view_setup(Variable)
    R2T, R3T = _mat_T(R2), _mat_T(R3)
    params = Any[]
    eqs = Any[]
    for i in 1:3
        u1, w1 = Variable(Symbol("u1_$i")), Variable(Symbol("w1_$i"))
        u2, w2 = Variable(Symbol("u2_$i")), Variable(Symbol("w2_$i"))
        u3, w3 = Variable(Symbol("u3_$i")), Variable(Symbol("w3_$i"))
        append!(params, [u1, w1, u2, w2, u3, w3])
        M = _point_red_2x4(R2, t2, R3, t3, Any[u1, w1, 1], u2, w2, u3, w3)
        append!(eqs, _all_2x2_minors(M))
    end
    ls = Any[]
    for v in 1:3
        c1, c2 = Variable(Symbol("lc1_$v")), Variable(Symbol("lc2_$v"))
        append!(params, [c1, c2])
        push!(ls, Any[c1, c2, 1])
    end
    L0 = Any[
        _mat_vec(Any[1 0 0; 0 1 0; 0 0 1], ls[1])[1]  _mat_vec(R2T, ls[2])[1]  _mat_vec(R3T, ls[3])[1];
        _mat_vec(Any[1 0 0; 0 1 0; 0 0 1], ls[1])[2]  _mat_vec(R2T, ls[2])[2]  _mat_vec(R3T, ls[3])[2];
        _mat_vec(Any[1 0 0; 0 1 0; 0 0 1], ls[1])[3]  _mat_vec(R2T, ls[2])[3]  _mat_vec(R3T, ls[3])[3];
        0                                             _dot(t2, ls[2])          _dot(t3, ls[3])
    ]
    append!(eqs, _all_3x3_minors_4x3(L0))
    F = _make_sys(eqs, vars, params, Variable, System)

    x0 = _rc(rng, 11)
    Ps = _calibrated_3view_num(x0)
    p0 = ComplexF64[]
    for _ in 1:3
        X = _rc(rng, 4)
        for v in 1:3
            y = Ps[v] * X
            push!(p0, y[1] / y[3], y[2] / y[3])
        end
    end
    A, B = _rc(rng, 4), _rc(rng, 4)
    for v in 1:3
        lv = _cross(Ps[v] * A, Ps[v] * B)
        push!(p0, lv[1] / lv[3], lv[2] / lv[3])
    end
    p1 = _rc(rng, length(params))
    return (;
        F, m = 22, n = 11, k = length(params), x0, p0, p1, p_inconsistent = nothing,
        expected_roots = 216, group_action = nothing,
        extra = Dict{Symbol, Any}(:degrees => vcat(fill(3, 21), [4])),
    )
end

function build_chicago_3pt_2line(Variable, System; rng = MersenneTwister(15))
    # arXiv:1903.10008 Table 1 (3002_1 "Chicago"): 3 free pts + 2 incident lines in 3 calib. views
    # 18 point cubics + 2 rotation-only adjacent-line quartics = 20x11 (excess 9), 312 roots
    vars, R2, t2, R3, t3 = _calibrated_3view_setup(Variable)
    R2T, R3T = _mat_T(R2), _mat_T(R3)
    params = Any[]
    eqs = Any[]
    us = [Any[] for _ in 1:3]
    ws = [Any[] for _ in 1:3]
    for i in 1:3
        for v in 1:3
            uv, wv = Variable(Symbol("u$(v)_$i")), Variable(Symbol("w$(v)_$i"))
            push!(us[v], uv); push!(ws[v], wv)
            push!(params, uv, wv)
        end
        M = _point_red_2x4(
            R2, t2, R3, t3, Any[us[1][i], ws[1][i], 1],
            us[2][i], ws[2][i], us[3][i], ws[3][i]
        )
        append!(eqs, _all_2x2_minors(M))
    end
    alphas = [Variable(Symbol("al_$v")) for v in 1:3]
    betas = [Variable(Symbol("be_$v")) for v in 1:3]
    append!(params, alphas); append!(params, betas)
    for (j, slopes) in ((1, alphas), (2, betas))
        l1 = Any[1, slopes[1], -(us[1][j] + slopes[1] * ws[1][j])]
        l2 = Any[1, slopes[2], -(us[2][j] + slopes[2] * ws[2][j])]
        l3 = Any[1, slopes[3], -(us[3][j] + slopes[3] * ws[3][j])]
        Lrot = hcat(l1, _mat_vec(R2T, l2), _mat_vec(R3T, l3))
        push!(eqs, _det3(Lrot))
    end
    F = _make_sys(eqs, vars, params, Variable, System)

    x0 = _rc(rng, 11)
    Ps = _calibrated_3view_num(x0)
    Xs = [_rc(rng, 4) for _ in 1:3]
    Ys = [_rc(rng, 4) for _ in 1:2]
    p0 = ComplexF64[]
    for i in 1:3, v in 1:3
        y = Ps[v] * Xs[i]
        push!(p0, y[1] / y[3], y[2] / y[3])
    end
    al0, be0 = ComplexF64[], ComplexF64[]
    for v in 1:3
        l1 = _cross(Ps[v] * Xs[1], Ps[v] * Ys[1])
        l2 = _cross(Ps[v] * Xs[2], Ps[v] * Ys[2])
        push!(al0, l1[2] / l1[1])
        push!(be0, l2[2] / l2[1])
    end
    append!(p0, al0); append!(p0, be0)
    p1 = _rc(rng, length(params))
    return (;
        F, m = 20, n = 11, k = length(params), x0, p0, p1, p_inconsistent = nothing,
        expected_roots = 312, group_action = nothing,
        extra = Dict{Symbol, Any}(:degrees => vcat(fill(3, 18), [4, 4])),
    )
end

# ---------------------------------------------------------------------------
# TIER 3: High-Excess Varieties & Determinantal ED Monodromy (excess 3 to 35!)
# ---------------------------------------------------------------------------

function build_c3z3_quiver_moduli_slice(Variable, System; rng = MersenneTwister(16))
    # arXiv:1210.6038 Sec. 4.1.1: 9 quadrics + 5 affine slices = 14x9 (excess 5), 6 roots
    loaded = _load_toml_equations("high_dim_varieties/c3z3_quiver_moduli_canonical.toml", Variable)
    v = _rc(rng, 3)
    x0 = vcat(v, _rc(rng) .* v, _rc(rng) .* v) # collinear triple (v, αv, βv)
    res = _slice_variety(loaded.eqs, loaded.vars, 5, x0, Variable, System; projective = false, rng)
    return (;
        res..., p_inconsistent = nothing, expected_roots = 6, group_action = nothing,
        extra = Dict{Symbol, Any}(:degrees => vcat(fill(2, 9), fill(1, 5))),
    )
end

function build_grassmann_gr24_ed_11(Variable, System; rng = MersenneTwister(17))
    # arXiv:2601.22843 Thm. 5.1: ED critical system on generic CI surface (d1=1, d2=1) in Gr(2,4)
    # Plucker quadric + 2 linear forms + 6 cubic 5x5 minors of 5x6 Jacobian + 1 chart = 10x6 (excess 4), 12 roots
    x = [Variable(Symbol("x$i")) for i in 1:6] # (x12, x13, x14, x23, x24, x34)
    # Parameterize symmetric 4x4 matrix Q (10 entries)
    qvars = [Variable(Symbol("q_$(i)_$j")) for i in 1:4 for j in i:4]
    Q = Matrix{Any}(undef, 4, 4)
    idx = 0
    for i in 1:4, j in i:4
        idx += 1
        Q[i, j] = qvars[idx]
        Q[j, i] = qvars[idx]
    end
    X = Any[
        0     x[1]  x[2]  x[3];
        -x[1]  0     x[4]  x[5];
        -x[2] -x[4]  0     x[6];
        -x[3] -x[5] -x[6]  0
    ]
    # Note: X*Q + Q*X is skew-symmetric since X^T = -X, Q^T = Q: (XQ+QX)^T = -QX - XQ = -(XQ+QX)
    S = _mat_mul(X, Q) .+ _mat_mul(Q, X)
    # Wait: Euclidean inner product on skew-symmetric matrices uses tr(X^T Y) = 2 * sum_{i<j} x_{ij} y_{ij},
    # so d/dx_{ij} (tr(X^T Q X)) = 2 * (XQ + QX)_{ij} (up to uniform factor 2).
    row1 = Any[S[1, 2], S[1, 3], S[1, 4], S[2, 3], S[2, 4], S[3, 4]]
    row2 = copy(x)
    # Plucker quadric: x1*x6 - x2*x5 + x3*x4 = 0
    pl = x[1] * x[6] - x[2] * x[5] + x[3] * x[4]
    row3 = Any[x[6], -x[5], x[4], x[3], -x[2], x[1]]

    # Fabricate generic point x0 ∈ Gr(2, 4), then choose fixed generic linear forms f1, f2 vanishing at x0
    u, v = _rc(rng, 4), _rc(rng, 4)
    pairs = ((1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4))
    x0 = ComplexF64[u[i] * v[j] - u[j] * v[i] for (i, j) in pairs]
    c_chart = _rc(rng, 6)
    x0 ./= _dot(c_chart, x0)
    # Fixed generic f1 = h1^T x, f2 = h2^T x vanishing at x0
    h1 = _rc(rng, 6); h1 .-= (_dot(h1, x0) / _dot(x0, x0)) .* x0
    h2 = _rc(rng, 6); h2 .-= (_dot(h2, x0) / _dot(x0, x0)) .* x0
    f1 = _dot(h1, x)
    f2 = _dot(h2, x)

    # Augmented 5x6 Jacobian
    J = [
        row1[1] row1[2] row1[3] row1[4] row1[5] row1[6];
        row2[1] row2[2] row2[3] row2[4] row2[5] row2[6];
        row3[1] row3[2] row3[3] row3[4] row3[5] row3[6];
        h1[1]   h1[2]   h1[3]   h1[4]   h1[5]   h1[6];
        h2[1]   h2[2]   h2[3]   h2[4]   h2[5]   h2[6]
    ]
    eqs = Any[pl, f1, f2]
    for drop in 1:6
        cols = [c for c in 1:6 if c != drop]
        push!(eqs, _det_laplace(J[:, cols]))
    end
    push!(eqs, _dot(c_chart, x) - 1)
    F = System(eqs; variables = x, parameters = qvars)

    # Fabricate Q0 so row1(x0, Q0) ∈ span{row2(x0), row3(x0), h1, h2}
    # Build linear map L: q (10) -> upper-tri(X0*Q + Q*X0) (6)
    X0 = ComplexF64[
        0     x0[1]  x0[2]  x0[3];
        -x0[1]  0     x0[4]  x0[5];
        -x0[2] -x0[4]  0     x0[6];
        -x0[3] -x0[5] -x0[6]  0
    ]
    L = zeros(ComplexF64, 6, 10)
    idx = 0
    for i in 1:4, j in i:4
        idx += 1
        Eij = zeros(ComplexF64, 4, 4); Eij[i, j] = 1; Eij[j, i] = 1
        Sij = X0 * Eij + Eij * X0
        for (r, (a, b)) in enumerate(pairs)
            L[r, idx] = Sij[a, b]
        end
    end
    r3_0 = ComplexF64[x0[6], -x0[5], x0[4], x0[3], -x0[2], x0[1]]
    # Exact nullspace of [L  -x0  -r3_0  -h1  -h2] guarantees row1(x0, Q0) ∈ span{x0, r3_0, h1, h2}
    # even though im(L) ⊂ (r3_0)^⊥ has rank 5.
    Aug = hcat(L, -x0, -r3_0, -h1, -h2)
    N_aug = _alg_nullspace(Aug)
    sol_aug = N_aug * _rc(rng, size(N_aug, 2))
    p0 = sol_aug[1:10]
    p1 = _rc(rng, 10)
    return (;
        F, m = 10, n = 6, k = 10, x0, p0, p1, p_inconsistent = nothing,
        expected_roots = 12, group_action = nothing,
        extra = Dict{Symbol, Any}(:formula => "2*d1*d2*(d1^2+d2^2+d1*d2+3) = 12"),
    )
end

function build_hilbert_gr26_slice(Variable, System; rng = MersenneTwister(18))
    # arXiv:2103.16363 Prop. 1.2 (I_8): 15 Plucker quadrics + 8 slices + 1 chart = 24x15 (excess 9), 14 roots
    loaded = _load_toml_equations("high_dim_varieties/hilbert_scheme_gr26_p14.toml", Variable)
    u, v = _rc(rng, 6), _rc(rng, 6)
    x0 = ComplexF64[u[i] * v[j] - u[j] * v[i] for i in 1:6 for j in (i + 1):6]
    res = _slice_variety(loaded.eqs, loaded.vars, 8, x0, Variable, System; projective = true, rng)
    return (;
        res..., p_inconsistent = nothing, expected_roots = 14, group_action = nothing,
        extra = Dict{Symbol, Any}(:variety => "Gr(2,6) in P^14"),
    )
end

function build_hilbert_hilb2_p2_slice(Variable, System; rng = MersenneTwister(19))
    # arXiv:2103.16363 Prop. 1.2 (I_4): 45 quadrics + 4 slices + 1 chart = 50x15 (excess 35!), 21 roots
    # Exact analytical seed: chord v2(p) ^ v2(q) in Gr(2,6) with Veronese basis (x^2,xy,xz,y^2,yz,z^2)
    loaded = _load_toml_equations("high_dim_varieties/hilbert_scheme_hilb2_p2.toml", Variable)
    p, q = _rc(rng, 3), _rc(rng, 3)
    v2(z) = ComplexF64[z[1]^2, z[1] * z[2], z[1] * z[3], z[2]^2, z[2] * z[3], z[3]^2]
    u, v = v2(p), v2(q)
    x0 = ComplexF64[u[i] * v[j] - u[j] * v[i] for i in 1:6 for j in (i + 1):6]
    res = _slice_variety(loaded.eqs, loaded.vars, 4, x0, Variable, System; projective = true, rng)
    return (;
        res..., p_inconsistent = nothing, expected_roots = 21, group_action = nothing,
        extra = Dict{Symbol, Any}(:variety => "Hilb^2(P^2) in P^14", :squared_bezout => 1024, :excess_roots => 1003),
    )
end

function _build_lowrank_ed_impl(
        p::Int, q::Int, r::Int, s::Int, expected_ed::Int, Variable, System;
        rng = MersenneTwister(20)
    )
    # arXiv:2010.15636 Tables 2-6: ED critical points on rank <= r matrices with diagonal zeros S = {(1,1)..(s,s)}
    # Normal-space bilinear + (r+1)x(r+1) minors: n = p*q, m = C(p,r+1)*C(q,r+1) + p^2 + q^2, k = p*q - s linear params
    Sset = Set((i, i) for i in 1:s)
    vars = Any[]
    params = Any[]
    X = Matrix{Any}(undef, p, q)
    W = Matrix{Any}(undef, p, q)
    for i in 1:p, j in 1:q
        if (i, j) in Sset
            mu = Variable(Symbol("mu_$i"))
            push!(vars, mu)
            X[i, j] = 0
            W[i, j] = -mu
        else
            xij = Variable(Symbol("x_$(i)_$j"))
            uij = Variable(Symbol("u_$(i)_$j"))
            push!(vars, xij)
            push!(params, uij)
            X[i, j] = xij
            W[i, j] = uij - xij
        end
    end
    eqs = Any[]
    # All (r+1)x(r+1) minors of X
    function _combos(n_tot, k_sel)
        k_sel == 0 && return [Int[]]
        k_sel > n_tot && return Vector{Int}[]
        res = Vector{Int}[]
        for c in _combos(n_tot - 1, k_sel - 1)
            push!(res, vcat(c, [n_tot]))
        end
        append!(res, _combos(n_tot - 1, k_sel))
        return res
    end
    rsets = _combos(p, r + 1)
    csets = _combos(q, r + 1)
    for rs in rsets, cs in csets
        push!(eqs, _det_laplace(X[rs, cs]))
    end
    append!(eqs, vec(_mat_mul(_mat_T(W), X)))
    append!(eqs, vec(_mat_mul(W, _mat_T(X))))
    F = _make_sys(eqs, vars, params, Variable, System)

    # Exact seed fabrication (non-Hermitian orthogonalization on diagonal zeros)
    A = _rc(rng, p, r)
    B = _rc(rng, r, q)
    for i in 1:s
        ai = vec(A[i, :])
        bi = vec(B[:, i])
        B[:, i] = bi - (_dot(ai, bi) / _dot(ai, ai)) * ai
    end
    X0 = A * B
    Aperp = _alg_nullspace(Matrix{ComplexF64}(transpose(A))) # A^T * Aperp = 0
    Bperp = _alg_nullspace(B)                                # B * Bperp = 0
    C0 = _rc(rng, p - r, q - r)
    W0 = Aperp * C0 * transpose(Bperp)
    M0 = zeros(ComplexF64, p, q)
    for i in 1:s
        M0[i, i] = -W0[i, i] # ensures U0[i,i] = X0[i,i] + W0[i,i] + M0[i,i] = 0!
    end
    U0 = X0 + W0 + M0
    x0 = ComplexF64[]
    p0 = ComplexF64[]
    for i in 1:p, j in 1:q
        if (i, j) in Sset
            push!(x0, M0[i, j]) # W[i,i] = -mu_i = W0[i,i]
        else
            push!(x0, X0[i, j])
            push!(p0, U0[i, j])
        end
    end
    p1 = _rc(rng, length(params))
    return (;
        F, m = length(eqs), n = length(vars), k = length(params), x0, p0, p1,
        p_inconsistent = nothing, expected_roots = expected_ed, group_action = nothing,
        extra = Dict{Symbol, Any}(:matrix_size => (p, q), :rank => r, :zeros => s),
    )
end

build_lowrank_ed_3x3_r2_s2(Variable, System; rng = MersenneTwister(20)) =
    _build_lowrank_ed_impl(3, 3, 2, 2, 25, Variable, System; rng)
build_lowrank_ed_4x4_r2_s1(Variable, System; rng = MersenneTwister(21)) =
    _build_lowrank_ed_impl(4, 4, 2, 1, 21, Variable, System; rng)

function build_skew6_rank4_slice(Variable, System; rng = MersenneTwister(22))
    # arXiv:1507.07069 Sec. 5.3 Table 4: 12 bilinear eqs + 3 affine slices = 15x12 (excess 3), 45 roots
    loaded = _load_toml_equations("high_dim_varieties/skew6_rank4_locus.toml", Variable)
    # Reconstruct the 6x6 skew matrix S(y) = S0 + y1*S1 + y2*S2 + y3*S3 + y4*S4 from TOML eqs
    # Read off upper-triangular linear forms from eqs 1..5 in skew6_rank4_locus.toml:
    # S[1,2] = -4y1 -4y2 -4y3 -4y4 -4
    # S[1,3] =  1y1 +4y2 -4y3 -1y4 +3
    # S[1,4] = -5y1 +1y2 -4y3 +2y4 -3
    # S[1,5] =  4y1 -2y2 -4y3 +5y4 +4
    # S[1,6] =  5y1 -5y2 -4y3 -3y4 -2
    # S[2,3] = -1y1 +3y2 -4y3 +1y4 +5
    # S[2,4] =  4y1 +4y2 -4y3 +3y4 -1
    # S[2,5] = -2y1 -3y2 -4y3 -5y4 +6
    # S[2,6] =  3y1 +5y2 -4y3 -2y4 +3
    # S[3,4] = -3y1 +2y2 -4y3 +1y4 -6
    # S[3,5] =  2y1 -1y2 -4y3 +4y4 +1
    # S[3,6] = -4y1 -4y2 -4y3 -4y4 -5
    # S[4,5] =  1y1 +4y2 -4y3 -1y4 +2
    # S[4,6] = -5y1 +1y2 -4y3 +2y4 -4
    # S[5,6] =  3y1 -2y2 -4y3 +5y4 +3
    coeffs = Dict(
        (1, 2) => [-4, -4, -4, -4, -4],
        (1, 3) => [1, 4, -4, -1, 3],
        (1, 4) => [-5, 1, -4, 2, -3],
        (1, 5) => [4, -2, -4, 5, 4],
        (1, 6) => [5, -5, -4, -3, -2],
        (2, 3) => [-1, 3, -4, 1, 5],
        (2, 4) => [4, 4, -4, 3, -1],
        (2, 5) => [-2, -3, -4, -5, 6],
        (2, 6) => [3, 5, -4, -2, 3],
        (3, 4) => [-3, 2, -4, 1, -6],
        (3, 5) => [2, -1, -4, 4, 1],
        (3, 6) => [-4, -4, -4, -4, -5],
        (4, 5) => [1, 4, -4, -1, 2],
        (4, 6) => [-5, 1, -4, 2, -4],
        (5, 6) => [3, -2, -4, 5, 3],
    )
    function _Smat(y)
        M = zeros(ComplexF64, 6, 6)
        yv = ComplexF64[y[1], y[2], y[3], y[4], 1.0]
        for ((i, j), c) in coeffs
            val = sum(c[k] * yv[k] for k in 1:5)
            M[i, j] = val; M[j, i] = -val
        end
        return M
    end
    # Fix random y1, y2, y3 and find exact y4 where det(S(y)) = 0 via generalized eigenvalues
    y1, y2, y3 = _rc(rng), _rc(rng), _rc(rng)
    A = _Smat([y1, y2, y3, 0.0])
    B = _Smat([0.0, 0.0, 0.0, 1.0]) - _Smat([0.0, 0.0, 0.0, 0.0])
    vals = eigen(A, -B).values
    y4 = first(v for v in vals if isfinite(v))
    Sy = _Smat([y1, y2, y3, y4])
    N = _alg_nullspace(Sy) # 6x2 nullspace of rank-4 skew-symmetric matrix!
    # Normalize top 2x2 block of N to I_2 so columns match [1,0,l1..l4] and [0,1,l5..l8]
    K = N / N[1:2, :]
    x0 = vcat(ComplexF64[y1, y2, y3, y4], K[3:6, 1], K[3:6, 2])
    res = _slice_variety(loaded.eqs, loaded.vars, 3, x0, Variable, System; projective = false, rng)
    return (;
        res..., p_inconsistent = nothing, expected_roots = 45, group_action = nothing,
        extra = Dict{Symbol, Any}(:bidegrees => (3, 6, 12, 24)),
    )
end

# ---------------------------------------------------------------------------
# TIER 4: Physics & Exact-Syzygy Systems (arXiv:1408.4412)
# ---------------------------------------------------------------------------

function _build_dipole_cluster_impl(N::Int, expected_generic::Int, Variable, System; rng = MersenneTwister(23))
    # arXiv:1408.4412 SI Eqs. (1)-(3): 4N quadrics in 3N vars (excess N), exact cross-product syzygy per dipole
    # Parameterized by off-diagonal symmetric 3x3 blocks W_{ij} (W_{ji} = W_{ij}^T, W_{ii} = 0), k = 9*C(N,2)
    vars = [Variable(Symbol("$(c)_$i")) for i in 1:N for c in (:x, :y, :z)]
    params = Any[]
    W = Matrix{Any}(fill(0, 3 * N, 3 * N))
    for i in 1:N, j in (i + 1):N
        for a in 1:3, b in 1:3
            w = Variable(Symbol("w_$(i)_$(j)_$(a)_$b"))
            push!(params, w)
            W[3 * (i - 1) + a, 3 * (j - 1) + b] = w
            W[3 * (j - 1) + b, 3 * (i - 1) + a] = w
        end
    end
    L = _mat_vec(W, vars)
    eqs = Any[]
    for i in 1:N
        xi, yi, zi = vars[3 * (i - 1) + 1], vars[3 * (i - 1) + 2], vars[3 * (i - 1) + 3]
        Li1, Li2, Li3 = L[3 * (i - 1) + 1], L[3 * (i - 1) + 2], L[3 * (i - 1) + 3]
        push!(eqs, Li1 * yi - Li2 * xi)
        push!(eqs, Li2 * zi - Li3 * yi)
        push!(eqs, Li3 * xi - Li1 * zi)
        push!(eqs, xi^2 + yi^2 + zi^2 - 1)
    end
    F = _make_sys(eqs, vars, params, Variable, System)

    # Seed fabrication: random complex unit vectors m_i, solve linear system (W * x0)_i = lam_i * m_i
    ms = Vector{Vector{ComplexF64}}(undef, N)
    for i in 1:N
        v = _rc(rng, 3)
        ms[i] = v ./ sqrt(_dot(v, v))
    end
    x0 = vcat(ms...)
    k = length(params)
    # Build linear map A_w * w = W(w) * x0 (size 3N x k)
    Aw = zeros(ComplexF64, 3 * N, k)
    col = 0
    for i in 1:N, j in (i + 1):N
        for a in 1:3, b in 1:3
            col += 1
            Aw[3 * (i - 1) + a, col] += ms[j][b]
            Aw[3 * (j - 1) + b, col] += ms[i][a]
        end
    end
    # For N=2, m1^T W12 m2 = m2^T W12^T m1 forces lam1 == lam2!
    lams = N == 2 ? fill(_rc(rng), 2) : _rc(rng, N)
    rhs = vcat([lams[i] .* ms[i] for i in 1:N]...)
    Nw = _alg_nullspace(Aw)
    p0 = Aw \ rhs + (size(Nw, 2) > 0 ? Nw * _rc(rng, size(Nw, 2)) : zeros(ComplexF64, k))
    p1 = _rc(rng, k)
    return (;
        F, m = 4 * N, n = 3 * N, k, x0, p0, p1, p_inconsistent = nothing,
        expected_roots = expected_generic, group_action = x -> -x,
        extra = Dict{Symbol, Any}(:N => N, :syzygies => N, :symmetry => "Z2 polarity x -> -x"),
    )
end

build_dipole_cluster_n2(Variable, System; rng = MersenneTwister(23)) =
    _build_dipole_cluster_impl(2, 12, Variable, System; rng) # 12 generic symmetric W12 (specializes to 8 for physical dipole-dipole)
build_dipole_cluster_n3(Variable, System; rng = MersenneTwister(24)) =
    _build_dipole_cluster_impl(3, 120, Variable, System; rng) # 120 generic symmetric W (verified via 12x12 Lagrange; specializes to 96 for equilateral triangle)

# ---------------------------------------------------------------------------
# TIER 5: Adversarial & Edge-Case Torture Tests (Bug Hunters!)
# ---------------------------------------------------------------------------

function build_wampler_sommese_3lines(Variable, System; rng = MersenneTwister(25))
    # arXiv:2609.28909 Ex. 1.3: F = (ab, ac, bc), 3x2 (excess 1), 3 simple roots (1,1),(1,2),(2,1)
    # EVERY 2-equation subset drops into a 1D line through 2 of the roots!
    x, y = Variable(:x), Variable(:y)
    a, b, c = x - 1, y - 1, x + y - 3
    F = System([a * b, a * c, b * c]; variables = [x, y])
    return (;
        F, m = 3, n = 2, k = 0, x0 = nothing, p0 = nothing, p1 = nothing,
        p_inconsistent = nothing, expected_roots = 3, group_action = nothing,
        extra = Dict{Symbol, Any}(:exact_roots => [[1.0, 1.0], [1.0, 2.0], [2.0, 1.0]]),
    )
end

function build_bassik_3dm_no_instance(Variable, System; rng = MersenneTwister(26))
    # arXiv:2609.28909 Thm. 4.1 (q=2): 4 cubics in 3 vars (excess 1), radical ideal,
    # 3 simple rational roots (1,1,1), (1,1,2), (1,1,3); NO 3-eq subset keeps all 3 isolated!
    x1, x2, s = Variable(:x1), Variable(:x2), Variable(:s)
    L1 = (s - 2) * (s - 3) # scaled by 2 to keep integer coeffs
    L2 = -2 * (s - 1) * (s - 3)
    L3 = (s - 1) * (s - 2)
    eqs = [
        (s - 1) * (s - 2) * (s - 3),
        L1 * (x1 - 1) + L2 * (x1 - 1) + L3 * (x1 - 1), # triple (1,1,1)
        L1 * (x2 - 1) + L2 * (x2 - 1) + L3 * (x1 - 1), # triple (2,2,1)
        L1 * (x2 - 1) + L2 * (x1 - 1) + L3 * (x2 - 1), # triple (2,1,2)
    ]
    F = System(eqs; variables = [x1, x2, s])
    return (;
        F, m = 4, n = 3, k = 0, x0 = nothing, p0 = nothing, p1 = nothing,
        p_inconsistent = nothing, expected_roots = 3, group_action = nothing,
        extra = Dict{Symbol, Any}(:exact_roots => [[1.0, 1.0, 1.0], [1.0, 1.0, 2.0], [1.0, 1.0, 3.0]]),
    )
end

function build_unlabeled_sensing_q4(Variable, System; rng = MersenneTwister(27))
    # arXiv:2405.16407 Thm. 1: power-sum system Q_{n+1} for n=3, r_rows=6 (4 eqs in 3 vars, degs 1,2,3,4)
    # Consistent p0: UNIQUE root (1 root, vs 3!=6 for square Q_3).
    # Inconsistent p_inconsistent (noisy y): 0 roots (MUST reject nonzero-residual GN stationary points!).
    x = [Variable(Symbol("x$i")) for i in 1:3]
    z = [Variable(Symbol("z$k")) for k in 1:4]
    A = Float64[
        1  2 -1;
        3 -1  2;
        -2  1  3;
        2  3  1;
        -1 -2  2;
        1 -3 -1
    ]
    Ax = _mat_vec(A, x)
    eqs = [sum(Ax[i]^k for i in 1:6) - z[k] for k in 1:4]
    F = System(eqs; variables = x, parameters = z)

    x0 = ComplexF64[1.2 - 0.3im, -0.7 + 0.5im, 0.4 + 0.9im]
    y0 = A * x0
    p0 = ComplexF64[sum(y0[i]^k for i in 1:6) for k in 1:4]
    # Second consistent target (different exact root x1)
    x1_true = ComplexF64[-0.5 + 0.8im, 1.1 + 0.2im, -0.9 - 0.4im]
    y1 = A * x1_true
    p1 = ComplexF64[sum(y1[i]^k for i in 1:6) for k in 1:4]
    # Generic inconsistent noisy target (off resultant hypersurface R(A, z) = 0)
    p_inc = p0 .+ ComplexF64[0.0, 0.0, 0.0, 0.5 + 0.3im]
    return (;
        F, m = 4, n = 3, k = 4, x0, p0, p1, p_inconsistent = p_inc,
        expected_roots = 1, group_action = nothing,
        extra = Dict{Symbol, Any}(
            :square_roots => 6, :x1_true => x1_true,
            :note => "Straight line p0->p1 leaves consistent hypersurface!"
        ),
    )
end

function build_two_4simplex_gravity(Variable, System; rng = MersenneTwister(28))
    # arXiv:2402.17080 Sec. VI.A Eq. (19): Two 4-simplices glued along tetrahedron {1,2,3,4}
    # 16 Heron quadrics in 14 squared edge lengths (excess 2), Z2 symmetry x -> -x.
    # Generic v ∈ C^16: INCONSISTENT (0 roots out of 2^14 = 16,384 Bezout paths!).
    # Equi-area slice v = (1,...,1): EXACTLY 176 isolated nonsingular roots (88 ±-pairs)!
    edges = [
        (1, 2), (1, 3), (1, 4), (1, 5), (2, 3), (2, 4), (2, 5), (3, 4), (3, 5), (4, 5),
        (1, 6), (2, 6), (3, 6), (4, 6),
    ]
    eidx = Dict(e => i for (i, e) in enumerate(edges))
    x = [Variable(Symbol("x_$(i)_$j")) for (i, j) in edges]
    tris = [
        (1, 2, 3), (1, 2, 4), (1, 2, 5), (1, 3, 4), (1, 3, 5),
        (1, 4, 5), (2, 3, 4), (2, 3, 5), (2, 4, 5), (3, 4, 5),
        (1, 2, 6), (1, 3, 6), (1, 4, 6), (2, 3, 6), (2, 4, 6), (3, 4, 6),
    ]
    v = [Variable(Symbol("v_$(i)_$(j)_$k")) for (i, j, k) in tris]
    eqs = Any[]
    for (t, (i, j, k)) in enumerate(tris)
        xij, xik, xjk = x[eidx[(i, j)]], x[eidx[(i, k)]], x[eidx[(j, k)]]
        push!(eqs, 4 * xij * xik - (xij + xik - xjk)^2 - 16 * v[t])
    end
    F = System(eqs; variables = x, parameters = v)

    # Consistent equi-area seed (Type I): x0 = (4/sqrt(3), ..., 4/sqrt(3)), v0 = (1,...,1)
    beta = ComplexF64(4 / sqrt(3))
    x0 = fill(beta, 14)
    p0 = ones(ComplexF64, 16)
    p_inc = _rc(rng, 16) # generic v is INCONSISTENT (0 roots!)
    return (;
        F, m = 16, n = 14, k = 16, x0, p0, p1 = nothing, p_inconsistent = p_inc,
        expected_roots = 176, group_action = x -> -x,
        extra = Dict{Symbol, Any}(:equiarea_roots => 176, :generic_roots => 0, :squared_bezout => 16384),
    )
end

function build_c3z3_quiver_reducible_slice(Variable, System; rng = MersenneTwister(29))
    # arXiv:1210.6038 Sec. 4.1.2: 9 quadrics + 3 affine slices = 12x9 (excess 3)
    # REDUCIBLE: 6 irreducible 3-folds of degrees [6, 6, 6, 1, 1, 1] (total 21).
    # Seed x0 lies on the degree-6 component {x=0, F_{1..3}(y,z)=0} -> monodromy MUST find 6 roots!
    # Also provides `extra[:x0_deg1]` on {y=z=0} -> monodromy MUST stay at 1 root!
    loaded = _load_toml_equations("high_dim_varieties/c3z3_quiver_moduli_generic.toml", Variable)
    # Build coefficient tensor for eqs 1..3: sum_{a,b} C[r,a,b] * y_a * z_b = 0 (r=1..3)
    C = zeros(ComplexF64, 3, 3, 3)
    C[1, :, :] = [-9 1 -8; 4 6 -4; -2 -1 4]
    C[2, :, :] = [-2 5 2; -5 3 -8; -8 6 1]
    C[3, :, :] = [5 -1 -7; 5 6 7; 5 -6 2]
    # Find (y, z) with M(z)*y = 0 by picking random z1, z2 and solving generalized eigen for z3
    z1, z2 = _rc(rng), _rc(rng)
    A = z1 .* C[:, :, 1] .+ z2 .* C[:, :, 2]
    B = C[:, :, 3]
    z3 = first(v for v in eigen(A, -B).values if isfinite(v))
    Mz = A + z3 * B
    y0 = vec(_alg_nullspace(Mz)[:, 1])
    x0_deg6 = vcat(zeros(ComplexF64, 3), y0, ComplexF64[z1, z2, z3])
    res = _slice_variety(loaded.eqs, loaded.vars, 3, x0_deg6, Variable, System; projective = false, rng)
    # Also build a separate seed pair for the linear component {y=z=0}
    x0_deg1 = vcat(_rc(rng, 3), zeros(ComplexF64, 6))
    p0_deg1 = copy(res.p0)
    for j in 1:3
        off = (j - 1) * 10
        aj = p0_deg1[(off + 1):(off + 9)]
        p0_deg1[off + 10] = -_dot(aj, x0_deg1)
    end
    return (;
        res..., p_inconsistent = nothing, expected_roots = 6, group_action = nothing,
        extra = Dict{Symbol, Any}(
            :total_degree_all_components => 21,
            :component_degrees => [6, 6, 6, 1, 1, 1],
            :x0_deg1 => x0_deg1, :p0_deg1 => p0_deg1, :expected_deg1 => 1
        ),
    )
end

function build_cyclic9_sliced_singular(Variable, System; rng = MersenneTwister(30))
    # arXiv:1408.2721 Sec. 4.3: [cyclic9(x), x1 - x4, x1 - x7] = 11x9 (excess 2), fixed
    # Has 54 nonsingular isolated roots + 54 multiplicity-2 singular isolated roots (108 total)!
    x = [Variable(Symbol("x$i")) for i in 1:9]
    eqs = Any[]
    for d in 1:8
        s = sum(prod(x[mod1(i + k, 9)] for k in 0:(d - 1)) for i in 1:9)
        push!(eqs, s)
    end
    push!(eqs, prod(x) - 1)
    push!(eqs, x[1] - x[4])
    push!(eqs, x[1] - x[7])
    F = System(eqs; variables = x)
    return (;
        F, m = 11, n = 9, k = 0, x0 = nothing, p0 = nothing, p1 = nothing,
        p_inconsistent = nothing, expected_roots = 108, group_action = nothing,
        extra = Dict{Symbol, Any}(:regular_roots => 54, :mult2_singular_roots => 54),
    )
end

# ---------------------------------------------------------------------------
# Master Registry (30 Overdetermined Benchmarks)
# ---------------------------------------------------------------------------

const OVERDETERMINED_SUITE = [
    # Tier 1: Tiny Smoke & Unit Tests
    (
        name = "twisted_cubic_slice", tier = :smoke, arxiv = "1710.06362",
        citation = "Hauenstein & Regan (2017) Ex. 3.1 / Crowley et al. (2019) arXiv:1912.04394 Sec. 1.2",
        supports_monodromy = true, build = build_twisted_cubic_slice,
        notes = "5x4 (ex=1), 3 roots; simplest non-CI curve linear-slice monodromy smoke test.",
    ),
    (
        name = "seiler_prime_curve_slice", tier = :smoke, arxiv = "1602.00700",
        citation = "Brake, Hauenstein & Liddell (2016) arXiv:1602.00700 Sec. 8.4",
        supports_monodromy = true, build = build_seiler_prime_curve_slice,
        notes = "4x3 (ex=1), 3 roots; affine rational cubic curve cut out by 3 quadrics + 1 slice.",
    ),
    (
        name = "eigenvector_pencil_n4_slice", tier = :smoke, arxiv = "2606.20432",
        citation = "Di Rocco, Sturmfels & Sverrisdottir (2026) arXiv:2606.20432 Prop. 2.2",
        supports_monodromy = true, build = build_eigenvector_pencil_n4_slice,
        notes = "6x4 (ex=2), 6 roots; 4 determinantal cubics + slice + chart (genus-3 sextic curve).",
    ),
    (
        name = "minors_3x5_linear", tier = :smoke, arxiv = "hcjl-minors",
        citation = "Linear-entry parameterized companion to v2 minors_3x5 (benchmarks/systems/hcjl/minors_3x5.toml)",
        supports_monodromy = true, build = build_minors_3x5_linear,
        notes = "10x3 (ex=7), 10 roots (vs 27 squared Bezout); pure cubic determinantal minors.",
    ),
    (
        name = "five_point_demazure_reduced", tier = :smoke, arxiv = "2112.03444",
        citation = "Chien et al. (2022) arXiv:2112.03444 Sec. 4 Eqs. (8)-(10)",
        supports_monodromy = true, build = build_five_point_demazure_reduced,
        notes = "9x3 (ex=6), 10 roots (vs 27 Bezout); nullspace-reduced 5-pt Demazure cubics.",
    ),
    (
        name = "five_point_demazure_full", tier = :smoke, arxiv = "1710.06362",
        citation = "Hauenstein & Regan (2017) arXiv:1710.06362 Sec. 7.1 / Breiding et al. (2022) arXiv:2212.01596",
        supports_monodromy = true, build = build_five_point_demazure_full,
        notes = "16x9 (ex=7), 10 roots; full E-matrix Demazure + det(E) + 5 epipolar + chart (mixed deg 1, 3).",
    ),

    # Tier 2: Computer Vision Minimal Problems
    (
        name = "five_point_Rt", tier = :vision, arxiv = "2507.10407",
        citation = "Duff (ISSAC 2025) arXiv:2507.10407 Sec. 2.3 & Sec. 5",
        supports_monodromy = true, build = build_five_point_Rt,
        notes = "12x11 (ex=1), 20 roots (10 twisted pairs); det(R)-1 is locally dependent on O(3) yet globally halves 40->20!",
    ),
    (
        name = "five_point_Rt_redundant", tier = :vision, arxiv = "2507.10407",
        citation = "Duff (ISSAC 2025) arXiv:2507.10407 Sec. 5 (verbatim 15-eq M2 formulation)",
        supports_monodromy = true, build = build_five_point_Rt_redundant,
        notes = "15x11 (ex=4), 20 roots; keeps 3 symmetric duplicate rows of RR^T-I (tests redundant row handling).",
    ),
    (
        name = "six_point_radial_distortion", tier = :vision, arxiv = "1710.06362",
        citation = "Hauenstein & Regan (2017) arXiv:1710.06362 Sec. 7.2 Eq. (12)",
        supports_monodromy = true, build = build_six_point_radial_distortion,
        notes = "16x10 (ex=6), 52 roots; P^8 x C radial-distortion pose, mixed degrees (1, 3, 4), nonlinear params.",
    ),
    (
        name = "projective_2pt_6line", tier = :vision, arxiv = "2503.04351",
        citation = "Kiehn, Ahlback & Kohn (ICCV 2025) arXiv:2503.04351 Table 9 (2,0,6,0)",
        supports_monodromy = true, build = build_projective_2pt_6line,
        notes = "36x18 (ex=18, m=2n!), 7 roots (vs 2^18 = 262,144 Bezout!); pure quadrics.",
    ),
    (
        name = "projective_9line_3view", tier = :vision, arxiv = "2503.04351",
        citation = "Kiehn, Ahlback & Kohn (ICCV 2025) arXiv:2503.04351 Table 9 (0,0,9,0)",
        supports_monodromy = true, build = build_projective_9line_3view,
        notes = "36x18 (ex=18, m=2n!), 36 roots (vs 262,144 Bezout); pure bilinear quadrics, unconstrained params.",
    ),
    (
        name = "calibrated_3collinear_1pt", tier = :vision, arxiv = "1903.10008",
        citation = "Duff, Kohn, Leykin & Pajdla (2019) arXiv:1903.10008 Table 1 (3100_0)",
        supports_monodromy = true, build = build_calibrated_3collinear_1pt,
        notes = "24x11 (ex=13), 64 roots; pure cubics, spurious d_v=0 components avoided by seeded monodromy.",
    ),
    (
        name = "rolling_shutter_7pt_linear", tier = :vision, arxiv = "2403.11295",
        citation = "Hahn, Kohn, Marigliano & Pajdla (CVPR 2025) arXiv:2403.11295 Fig. 4 & App. A.6 (270000001)",
        supports_monodromy = true, build = build_rolling_shutter_7pt_linear,
        notes = "14x13 (ex=1), 140 roots; mixed deg 2 & 3, breaks twisted-pair symmetry; det(R)-1 halves 280->140.",
    ),
    (
        name = "cleveland_3pt_1line", tier = :vision, arxiv = "1903.10008",
        citation = "Duff, Kohn, Leykin & Pajdla (2019) arXiv:1903.10008 Table 1 (3010_0 Cleveland)",
        supports_monodromy = true, build = build_cleveland_3pt_1line,
        notes = "22x11 (ex=11), 216 roots; mixed deg 3 & 4, completely unconstrained 24D parameter space.",
    ),
    (
        name = "chicago_3pt_2line", tier = :vision, arxiv = "1903.10008",
        citation = "Duff, Kohn, Leykin & Pajdla (2019) arXiv:1903.10008 Table 1 (3002_1 Chicago)",
        supports_monodromy = true, build = build_chicago_3pt_2line,
        notes = "20x11 (ex=9), 312 roots; mixed deg 3 & 4, landmark calibrated trifocal minimal problem.",
    ),

    # Tier 3: High-Excess Varieties & Determinantal ED Monodromy
    (
        name = "c3z3_quiver_moduli_slice", tier = :high_excess, arxiv = "1210.6038",
        citation = "Hauenstein, He & Mehta (2013) arXiv:1210.6038 Sec. 4.1.1",
        supports_monodromy = true, build = build_c3z3_quiver_moduli_slice,
        notes = "14x9 (ex=5), 6 roots; 9 Levi-Civita F-term quadrics + 5 slices.",
    ),
    (
        name = "grassmann_gr24_ed_11", tier = :high_excess, arxiv = "2601.22843",
        citation = "Friedman, Rosana & Sturmfels (2026) arXiv:2601.22843 Thm. 5.1",
        supports_monodromy = true, build = build_grassmann_gr24_ed_11,
        notes = "10x6 (ex=4), 12 roots; ED-general surface (1,1) in Gr(2,4), 5x5 Jacobian minors, linear params.",
    ),
    (
        name = "hilbert_gr26_slice", tier = :high_excess, arxiv = "2103.16363",
        citation = "Hauenstein, Manivel & Szendroi (2021) arXiv:2103.16363 Prop. 1.2 (I_8)",
        supports_monodromy = true, build = build_hilbert_gr26_slice,
        notes = "24x15 (ex=9), 14 roots; 15 Plucker quadrics of Gr(2,6) + 8 slices + chart.",
    ),
    (
        name = "hilbert_hilb2_p2_slice", tier = :high_excess, arxiv = "2103.16363",
        citation = "Hauenstein, Manivel & Szendroi (2021) arXiv:2103.16363 Prop. 1.2 (I_4)",
        supports_monodromy = true, build = build_hilbert_hilb2_p2_slice,
        notes = "50x15 (ex=35!), 21 roots (1,003 excess roots in 10-eq squaring!); extreme-excess monodromy stress test.",
    ),
    (
        name = "lowrank_ed_3x3_r2_s2", tier = :high_excess, arxiv = "2010.15636",
        citation = "Kubjas, Sodomaco & Tsigaridas (2020) arXiv:2010.15636 Table 3",
        supports_monodromy = true, build = build_lowrank_ed_3x3_r2_s2,
        notes = "19x9 (ex=10), 25 roots; rank<=2 3x3 ED with 2 diagonal zeros, linear params, lower-rank spurious loci.",
    ),
    (
        name = "lowrank_ed_4x4_r2_s1", tier = :high_excess, arxiv = "2010.15636",
        citation = "Kubjas, Sodomaco & Tsigaridas (2020) arXiv:2010.15636 Table 3",
        supports_monodromy = true, build = build_lowrank_ed_4x4_r2_s1,
        notes = "48x16 (ex=32!), 21 roots; rank<=2 4x4 ED with 1 zero, 16 cubic minors + 32 quadrics, linear params.",
    ),
    (
        name = "skew6_rank4_slice", tier = :high_excess, arxiv = "1507.07069",
        citation = "Hauenstein & Rodriguez (2020) arXiv:1507.07069 Sec. 5.3 Table 4",
        supports_monodromy = true, build = build_skew6_rank4_slice,
        notes = "15x12 (ex=3), 45 roots; kernel-parameterized rank-4 skew-symmetric 6x6 variety + 3 slices.",
    ),

    # Tier 4: Physics & Syzygy Systems
    (
        name = "dipole_cluster_n2", tier = :physics, arxiv = "1408.4412",
        citation = "Schonke, Schneider & Rehberg (2014) arXiv:1408.4412 SI Eqs. (1)-(3) (N=2)",
        supports_monodromy = true, build = build_dipole_cluster_n2,
        notes = "8x6 (ex=2), 12 generic roots (8 for physical traceless dipole-dipole); 2 exact cross-product syzygies, Z2 polarity x -> -x.",
    ),
    (
        name = "dipole_cluster_n3", tier = :physics, arxiv = "1408.4412",
        citation = "Schonke, Schneider & Rehberg (2014) arXiv:1408.4412 SI Eqs. (1)-(3) (N=3)",
        supports_monodromy = true, build = build_dipole_cluster_n3,
        notes = "12x9 (ex=3), 120 generic roots (96 for equilateral triangle); 3 exact polynomial syzygies, Z2 polarity; dropping 1 eq/dipole creates 1D spurious loci.",
    ),

    # Tier 5: Adversarial & Edge-Case Torture Tests
    (
        name = "wampler_sommese_3lines", tier = :edge_cases, arxiv = "2609.28909",
        citation = "Bassik (2026) arXiv:2609.28909 Ex. 1.3 (Wampler-Sommese)",
        supports_monodromy = false, build = build_wampler_sommese_3lines,
        notes = "3x2 (ex=1), 3 simple roots; EVERY 2-eq subset has a 1D line (proves subset selection fails).",
    ),
    (
        name = "bassik_3dm_no_instance", tier = :edge_cases, arxiv = "2609.28909",
        citation = "Bassik (2026) arXiv:2609.28909 Thm. 4.1 (q=2)",
        supports_monodromy = false, build = build_bassik_3dm_no_instance,
        notes = "4x3 (ex=1), 3 simple rational roots, radical ideal; NO 3-eq subset keeps all 3 roots isolated!",
    ),
    (
        name = "unlabeled_sensing_q4", tier = :edge_cases, arxiv = "2405.16407",
        citation = "Liang, Lu, Tsakiris & Zhi (2024) arXiv:2405.16407 Thm. 1",
        supports_monodromy = false, build = build_unlabeled_sensing_q4,
        notes = "4x3 (ex=1), degs [1,2,3,4]: 1 unique root at consistent p0, 0 roots (INCONSISTENT!) at p_inconsistent (vs 6 for Q_3).",
    ),
    (
        name = "two_4simplex_gravity", tier = :edge_cases, arxiv = "2402.17080",
        citation = "Asante & Brysiewicz (2024) arXiv:2402.17080 Sec. VI.A Eq. (19)",
        supports_monodromy = false, build = build_two_4simplex_gravity,
        notes = "16x14 (ex=2): INCONSISTENT (0 roots) for generic v, vs 176 exact isolated nonsingular roots on equi-area v=(1..1)!",
    ),
    (
        name = "c3z3_quiver_reducible_slice", tier = :edge_cases, arxiv = "1210.6038",
        citation = "Hauenstein, He & Mehta (2013) arXiv:1210.6038 Sec. 4.1.2",
        supports_monodromy = true, build = build_c3z3_quiver_reducible_slice,
        notes = "12x9 (ex=3), REDUCIBLE 6 components [6,6,6,1,1,1]: monodromy from x0 finds 6, from x0_deg1 finds 1 (no component jumping).",
    ),
    (
        name = "cyclic9_sliced_singular", tier = :edge_cases, arxiv = "1408.2721",
        citation = "Hauenstein, Mourrain & Szanto (2014) arXiv:1408.2721 Sec. 4.3",
        supports_monodromy = false, build = build_cyclic9_sliced_singular,
        notes = "11x9 (ex=2), fixed: 54 nonsingular + 54 multiplicity-2 singular roots (overdetermined singular endgame test!).",
    ),
]

function get_benchmark(name::AbstractString)
    for b in OVERDETERMINED_SUITE
        b.name == name && return b
    end
    error("Unknown overdetermined benchmark: $name")
end

list_benchmarks(; tier = nothing) =
    tier === nothing ? [b.name for b in OVERDETERMINED_SUITE] :
    [b.name for b in OVERDETERMINED_SUITE if b.tier == tier]

end # module OverdeterminedSuite
