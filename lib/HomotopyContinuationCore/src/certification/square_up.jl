export square_up, excess_solution_check, is_excess_solution

"""
    SquaredSystem

An overdetermined system `original` (`m × n`, `m ≥ n`) squared up to `squared = A * original`
via [`square_up`](@ref).

When tracked through [`ParameterHomotopy`](@ref HomotopyContinuationCore.HCCore.ParameterHomotopy) and [`solve`](@ref HomotopyContinuationCore.HCCore.solve) / [`Solver`](@ref HomotopyContinuationCore.HCCore.Solver),
endpoints are tracked on `squared`, then filtered against `original` via
[`excess_solution_check`](@ref): spurious roots of `A * F = 0` that do not satisfy `F = 0`
are tagged `status === :excess_solution` (counted by [`nexcess_solutions`](@ref HomotopyContinuationCore.HCCore.nexcess_solutions) and
excluded from [`solutions`](@ref)). Use `certify = :full` to require a proof
that a regular endpoint satisfies all original equations.
"""
struct SquaredSystem
    squared::ModelKit.InterpretedSystem
    original::ModelKit.InterpretedSystem
    A::Matrix{ComplexF64}
    mode::Symbol
    basis::Vector{Int}
end

Base.size(S::SquaredSystem) = size(S.squared)
Base.size(S::SquaredSystem, d::Int) = size(S.squared, d)
ModelKit.variables(S::SquaredSystem) = ModelKit.variables(S.squared)
ModelKit.parameters(S::SquaredSystem) = ModelKit.parameters(S.squared)
ModelKit.nvariables(S::SquaredSystem) = ModelKit.nvariables(S.squared)
ModelKit.nparameters(S::SquaredSystem) = ModelKit.nparameters(S.squared)
ModelKit.evaluate!(u, S::SquaredSystem, x, p = nothing) =
    ModelKit.evaluate!(u, S.squared, x, p)
ModelKit.evaluate_and_jacobian!(u, U, S::SquaredSystem, x, p = nothing) =
    ModelKit.evaluate_and_jacobian!(u, U, S.squared, x, p)
ModelKit.taylor!(
    u, ::Val{K}, S::SquaredSystem, tx, tp,
    incremental::Bool, assign_highest_order_only::Bool
) where {K} = ModelKit.taylor!(u, Val(K), S.squared, tx, tp, incremental, assign_highest_order_only)
ModelKit.taylor!(u, ::Val{K}, S::SquaredSystem, tx, tp = nothing; kwargs...) where {K} =
    ModelKit.taylor!(u, Val(K), S.squared, tx, tp; kwargs...)

@inline batch_eval_system(S::SquaredSystem) = S.squared
@inline batch_scaling(::SquaredSystem) = nothing
solver_lu(S::SquaredSystem, n::Integer) = solver_lu(S.squared, n)
solver_lu(S::SquaredSystem, m::Integer, n::Integer) = solver_lu(S.squared, m, n)
certifiable(S::SquaredSystem) = S.squared
symbolic_system(S::SquaredSystem) = S.squared.system
worker_system(S::SquaredSystem) =
    SquaredSystem(worker_system(S.squared), worker_system(S.original), S.A, S.mode, S.basis)

function Base.show(io::IO, S::SquaredSystem)
    m, n = size(S.original)
    r = size(S.squared, 1)
    return print(io, "SquaredSystem(", m, "×", n, " → ", r, "×", n, ", mode=:", S.mode, ")")
end

function _dense_squaring_matrix(sys::ModelKit.System, seed_u64::UInt64)
    m, n = size(sys)
    np = ModelKit.nparameters(sys)
    FI = ModelKit.InterpretedSystem(sys)
    rng = Random.Xoshiro(seed_u64)
    x_rand = ComplexF64[complex(randn(rng), randn(rng)) / sqrt(2.0) for _ in 1:n]
    p_rand = np == 0 ? nothing :
        ComplexF64[complex(randn(rng), randn(rng)) / sqrt(2.0) for _ in 1:np]
    u_buf = zeros(ComplexF64, m)
    J = zeros(ComplexF64, m, n)
    ModelKit.evaluate_and_jacobian!(u_buf, J, FI, x_rand, p_rand)

    row_norms = Float64[LinearAlgebra.norm(@view J[i, :]) for i in 1:m]
    # Equilibrated column-pivoted Gram–Schmidt on J' to pick full-rank row basis B
    JT = zeros(ComplexF64, n, m)
    cn = zeros(Float64, m)
    piv = collect(1:m)
    for i in 1:m
        if row_norms[i] > 0.0 && isfinite(row_norms[i])
            inv_rn = inv(row_norms[i])
            for j in 1:n
                JT[j, i] = conj(J[i, j]) * inv_rn
            end
            cn[i] = 1.0
        end
    end
    r = 0
    for k in 1:min(m, n)
        best_l = k
        best_n = cn[piv[k]]
        for l in (k + 1):m
            if cn[piv[l]] > best_n
                best_n = cn[piv[l]]
                best_l = l
            end
        end
        best_n > 100 * eps(Float64) * sqrt(n) || break
        piv[k], piv[best_l] = piv[best_l], piv[k]
        ck = piv[k]
        nv = LinearAlgebra.norm(@view JT[:, ck])
        nv > 100 * eps(Float64) * sqrt(n) || break
        JT[:, ck] ./= nv
        r = k
        for l in (k + 1):m
            cl = piv[l]
            dot = LinearAlgebra.dot(@view(JT[:, ck]), @view(JT[:, cl]))
            JT[:, cl] .-= dot .* @view(JT[:, ck])
            cn[cl] = LinearAlgebra.norm(@view JT[:, cl])
        end
    end
    basis = sort!(piv[1:r])
    in_basis = falses(m)
    for b in basis
        in_basis[b] = true
    end
    A = zeros(ComplexF64, r, m)
    for (k, b) in enumerate(basis)
        A[k, b] = one(ComplexF64)
    end
    for j in 1:m
        in_basis[j] && continue
        sj = row_norms[j] > 0.0 ? row_norms[j] : 1.0
        for (k, b) in enumerate(basis)
            sb = row_norms[b] > 0.0 ? row_norms[b] : 1.0
            γ = complex(randn(rng), randn(rng)) / sqrt(2.0)
            A[k, j] = γ * (sb / sj)
        end
    end
    return (A, basis)
end

"""
    square_up(F; mode::Symbol = :matroid, seed = nothing, fixed = 0) -> SquaredSystem

Square up an overdetermined system `F` (`m ≥ n`) into a square `n × n` (or rank `r × n`)
[`SquaredSystem`](@ref) `A * F` preserving `F.defs` without DAG expansion.

- `mode = :matroid` (default): circuit-localized sparse squaring via
  `ModelKit.matroid_circuit_squaring`, keeping block-local redundant constraints confined to
  their own variable blocks.
- `mode = :dense`: equilibrated `[I_n R] P F` dense random squaring.
- `mode = :degree` keeps the highest-degree equations. It adds random
  multiples of the remaining equations to them. Set `fixed` to retain
  that many final equations without change, for example chart equations.
"""
function square_up(
        F::Union{ModelKit.System, ModelKit.InterpretedSystem};
        mode::Symbol = :matroid, seed = nothing, fixed::Integer = 0
    )
    mode in (:matroid, :dense, :degree) || throw(ArgumentError("unknown squaring mode $mode"))
    sys = F isa ModelKit.System ? F : F.system
    m, n = size(sys)
    0 <= fixed <= n && (fixed == 0 || mode === :degree) ||
        throw(ArgumentError("fixed rows require degree squaring and at most $n rows"))
    m >= n || throw(ArgumentError("cannot square up an underdetermined system ($m × $n)"))
    F_orig = F isa ModelKit.InterpretedSystem ? F : ModelKit.InterpretedSystem(sys)
    if m == n
        A = Matrix{ComplexF64}(LinearAlgebra.I, n, n)
        return SquaredSystem(F_orig, F_orig, A, mode, collect(1:n))
    end
    seed_u64 = seed === nothing ? 0x5eedcafe12345678 : UInt64(hash(seed))
    A, basis = if mode === :matroid
        ms = ModelKit.matroid_circuit_squaring(sys; seed = seed_u64)
        (ms.A, ms.basis)
    elseif mode === :degree
        # Mix the unused rows into rows of equal or higher degree.
        k = n - fixed
        perm = sortperm(degrees(sys)[1:(m - fixed)]; rev = true)
        basis = [perm[1:k]; collect((m - fixed + 1):m)]
        A = zeros(ComplexF64, n, m)
        for (i, j) in enumerate(basis)
            A[i, j] = 1
        end
        A[1:k, perm[(k + 1):end]] = randn(Random.Xoshiro(seed_u64), ComplexF64, k, m - n)
        (A, basis)
    else
        _dense_squaring_matrix(sys, seed_u64)
    end
    return _squared_system(sys, F_orig, A, mode, basis)
end

function _squared_system(sys, F_orig, A, mode, basis)
    m = length(sys)
    r = size(A, 1)
    squared_exprs = Vector{ModelKit.Expression}(undef, r)
    for k in 1:r
        terms = ModelKit.Expression[]
        for j in 1:m
            c = A[k, j]
            iszero(c) && continue
            if c == one(ComplexF64)
                push!(terms, sys.expressions[j])
            else
                push!(terms, ModelKit.Expression(c) * sys.expressions[j])
            end
        end
        squared_exprs[k] = isempty(terms) ? ModelKit.Expression(0) : sum(terms)
    end
    sq_sys = ModelKit.System(
        squared_exprs, sys.variables, sys.parameters,
        sys.variable_groups, sys.defs
    )
    F_sq = ModelKit.InterpretedSystem(sq_sys)
    return SquaredSystem(F_sq, F_orig, A, mode, basis)
end

"""
    excess_solution_check(F_orig, x, p = nothing; cert = nothing, tol = 1e-6) -> Symbol

Test whether a solution `x` (typically of a squared-up system `A * F_orig = 0`) is a genuine
solution of the original overdetermined system `F_orig(x; p) = 0` or an excess solution.

Returns `:excess`, `:true_solution`, or `:undecided`:
- When a certified [`SolutionCertificate`](@ref) `cert` (enclosing `x` on the squared-up system) is
  provided, evaluates the exact rationalized `F_orig` on `cert.enclosure` /
  `cert.arb_enclosure` in `DDDisk` and `Arb`: any row with `0 ∉ F_orig,i(K; p)` rigorously
  proves `:excess`. Overlap alone is `:undecided`.
- Otherwise (singular or uncertified endpoints), checks the row-scale-normalized double-double
  residual `max_i |F_orig,i(x; p)| / row_scale_i` against `tol`. A small residual
  can give `:true_solution` only after a common root proof.
"""
function excess_solution_check(F_orig::ModelKit.System, x::AbstractVector, p = nothing; kw...)
    return excess_solution_check(ModelKit.InterpretedSystem(F_orig), x, p; kw...)
end
function excess_solution_check(S::SquaredSystem, x::AbstractVector, p = nothing; kw...)
    return excess_solution_check(S.original, x, p; kw...)
end
function excess_solution_check(
        F_orig::ModelKit.InterpretedSystem, x::AbstractVector,
        p = nothing; cert::Union{Nothing, SolutionCertificate} = nothing,
        tol::Float64 = 1.0e-6, max_precision::Int = CERTIFY_MAX_PRECISION
    )
    size(F_orig, 1) == size(F_orig, 2) && return :true_solution
    return _excess_solution_check(certify_cache(F_orig), F_orig, x, p; cert, tol, max_precision, prove = true)
end

# A filter only needs to reject excess roots. Keep a small residual undecided
# unless the caller explicitly requests a common-zero proof.
function _excess_solution_check(
        cc, F_orig, x, p; prove, cert = nothing,
        tol = 1.0e-6, max_precision = CERTIFY_MAX_PRECISION
    )
    all(isfinite, x) || return :undecided
    m = size(F_orig, 1)
    od = cc.overdet::_OverdetCertState
    p_is_ext = p isa AbstractVector{ComplexDF64} || p isa AbstractVector{ComplexQD}
    p_f64 = p === nothing ? nothing : (p_is_ext ? ComplexF64.(p) : p)
    x_f64 = cert !== nothing && is_certified(cert) ? cert.solution : Vector{ComplexF64}(x)
    ModelKit.evaluate_and_jacobian!(cc.u, cc.U, F_orig, x_f64, p_f64)
    _fill_row_scale!(od.row_scale, cc.U, x_f64)

    if cert !== nothing && is_certified(cert)
        if cert.arb_enclosure !== nothing
            ex = _check_excess_arb!(od, cert.arb_enclosure, p, cert.precision, nothing)
            ex === :rejected && return :excess
            ex === :ok && return :undecided
            return :undecided
        end
        if !p_is_ext
            ex = _check_excess_dd!(od, cert.enclosure, p, nothing; tol)
            ex === :rejected && return :excess
            ex === :ok && return :undecided
        end
        # Tighten wrapping error on CDisk enclosure via Arb at 128 bits
        ex_a = _check_excess_arb!(od, cert.enclosure, p, min(max(128, cert.precision), max_precision), nothing)
        ex_a === :rejected && return :excess
        return :undecided
    end

    # Uncertified or singular endpoint: check row-normalized double-double residual
    # For rows whose Jacobian vanishes identically at x̃ (order >= 2 redundant equations),
    # probe F_orig at a small offset so the row scale reflects the equation's true magnitude
    # rather than falling back to 1.0.
    n = size(F_orig, 2)
    zero_jac_rows = Int[]
    @inbounds for i in 1:m
        has_nz = false
        for j in 1:n
            if !iszero(cc.U[i, j])
                has_nz = true
                break
            end
        end
        has_nz || push!(zero_jac_rows, i)
    end
    if !isempty(zero_jac_rows)
        nx = maximum(abs, x_f64; init = 0.0)
        h = 0.05 * max(1.0, nx) / sqrt(Float64(max(1, n)))
        x_probe = Vector{ComplexF64}(undef, n)
        @inbounds for j in 1:n
            x_probe[j] = x_f64[j] + h * cis(1.37 * j + 0.41)
        end
        u_probe = Vector{ComplexF64}(undef, m)
        ModelKit.evaluate!(u_probe, F_orig, x_probe, p_f64)
        @inbounds for i in zero_jac_rows
            du = abs(u_probe[i] - cc.u[i])
            if isfinite(du) && du > 0.0
                od.row_scale[i] = du
            end
        end
    end
    isnothing(p) || (cc.pd .= p)
    cc.xd .= x
    ModelKit.evaluate!(cc.ud, F_orig, cc.xd, isnothing(p) ? nothing : cc.pd)
    r_max = 0.0
    @inbounds for i in 1:m
        ri = abs(ComplexF64(cc.ud[i])) / od.row_scale[i]
        isfinite(ri) || return :undecided
        ri > r_max && (r_max = ri)
    end
    r_max ≤ tol || return :excess
    prove || return :undecided
    return is_certified(certify_endpoint!(cc, x, p, 0; max_precision)) ? :true_solution : :undecided
end

"""
    is_excess_solution(F_orig, x, p = nothing; kwargs...) -> Bool

Convenience predicate returning `excess_solution_check(F_orig, x, p; kwargs...) === :excess`.
"""
is_excess_solution(F_orig, x::AbstractVector, p = nothing; kw...) =
    excess_solution_check(F_orig, x, p; kw...) === :excess
