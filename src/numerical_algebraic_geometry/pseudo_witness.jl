##########################################################################
## Phase 1: First-Class Pseudo-Witness Sets, Maps, Construction & Verification
##
## Implements:
## - `AbstractProjectionMap` (`LinearProjection`, `PolynomialMap`, `RationalMap`)
## - `PseudoWitnessSet`, `ProjectedDecomposition`, `PseudoVerificationReport`
## - Robust `image_dimension` (stacked Jacobian SVD with largest-gap + zero guard)
## - Constructor A: Verified specialization from `WitnessSet` (Hauenstein-Sommese)
## - Constructor B: Single-seed monodromy construction (Chen-Kileel + DD/Arb upgrades)
## - Reducible / mixed-dimension `project_decomposition`
## - Scale-normalized DD `projected_trace_test`, `fiber_trace_test`, `audit`,
##   `cross_check`, and `verify_pseudo_witness`
##########################################################################

export AbstractProjectionMap, LinearProjection, PolynomialMap, RationalMap,
    PseudoWitnessSet, ProjectedDecomposition, PseudoVerificationReport,
    source_dim, target_dim, image_dim, fiber_dim, fiber_degree,
    image_points, lifts, projection_map, image_slice, fiber_slice,
    image_dimension, pseudo_witness_set, project_decomposition,
    projected_trace_test, fiber_trace_test, verify_pseudo_witness

##########################################################################
## 1. Projection / Map Abstraction
##########################################################################

"""
    AbstractProjectionMap

An abstract type for maps `π` from a variety to `ℂᵐ`. This can be a [`LinearProjection`](@ref), a
[`PolynomialMap`](@ref) or a [`RationalMap`](@ref).
"""
abstract type AbstractProjectionMap end

"""
    LinearProjection(A; variables = Variable[])
    LinearProjection(indices::AbstractVector{Int}, n::Int; variables = Variable[])
    LinearProjection(proj_vars::AbstractVector{Variable}, all_vars::AbstractVector{Variable})

The linear map `π(x) = A * x` from `ℂⁿ` to `ℂᵐ`. It is also possible to define a projection to some of the coordinates, either by their `indices` or by the variables `proj_vars`.
"""
struct LinearProjection <: AbstractProjectionMap
    matrix::Matrix{ComplexF64}
    variables::Vector{Variable}
    coordinate_indices::Union{Nothing, Vector{Int}}
end

function _detect_coordinate_indices(M::Matrix{ComplexF64})
    m, n = size(M)
    idx = Int[]
    for i in 1:m
        nz = Int[]
        for j in 1:n
            M[i, j] == 0 && continue
            push!(nz, j)
        end
        length(nz) == 1 && M[i, nz[1]] == 1.0 + 0.0im || return nothing
        push!(idx, nz[1])
    end
    return length(unique(idx)) == m ? idx : nothing
end

function LinearProjection(A::AbstractMatrix; variables::AbstractVector{Variable} = Variable[])
    m, n = size(A)
    m > 0 && n > 0 || throw(ArgumentError("projection matrix must be non-empty"))
    isempty(variables) || length(variables) == n ||
        throw(DimensionMismatch("expected $n variables, got $(length(variables))"))
    M = Matrix{ComplexF64}(A)
    return LinearProjection(M, collect(Variable, variables), _detect_coordinate_indices(M))
end

function LinearProjection(
        indices::AbstractVector{<:Integer}, n::Int;
        variables::AbstractVector{Variable} = Variable[]
    )
    m = length(indices)
    m > 0 && n > 0 || throw(ArgumentError("expected non-empty projection indices and n > 0"))
    all(i -> 1 <= i <= n, indices) || throw(BoundsError("projection indices out of 1:$n"))
    length(unique(indices)) == m || throw(ArgumentError("duplicate projection indices"))
    isempty(variables) || length(variables) == n ||
        throw(DimensionMismatch("expected $n variables, got $(length(variables))"))
    M = zeros(ComplexF64, m, n)
    for (row, col) in enumerate(indices)
        M[row, col] = 1.0 + 0.0im
    end
    return LinearProjection(M, collect(Variable, variables), Int.(indices))
end

function LinearProjection(proj_vars::AbstractVector{Variable}, all_vars::AbstractVector{Variable})
    idx = Int[]
    for v in proj_vars
        j = findfirst(==(v), all_vars)
        isnothing(j) && throw(ArgumentError("variable $v not found in source variables"))
        push!(idx, j)
    end
    return LinearProjection(idx, length(all_vars); variables = all_vars)
end

"""
    PolynomialMap(G::System)
    PolynomialMap(exprs::AbstractVector{<:Expression}, vars::AbstractVector{Variable})

The polynomial map `π: ℂⁿ → ℂᵐ`, `x ↦ (g₁(x), …, gₘ(x))`.
"""
struct PolynomialMap <: AbstractProjectionMap
    system::System
    interpreted::InterpretedSystem
end

function PolynomialMap(F::System)
    nparameters(F) == 0 || throw(ArgumentError("PolynomialMap cannot have free parameters"))
    length(F) > 0 && nvariables(F) > 0 ||
        throw(ArgumentError("PolynomialMap requires at least one expression and variable"))
    ModelKit.is_polynomial(F) || throw(ArgumentError("expected polynomial expressions; use RationalMap for rational maps"))
    sys = System(ModelKit.inline_defs(F), variables(F))
    return PolynomialMap(sys, InterpretedSystem(sys))
end

PolynomialMap(exprs::AbstractVector{<:ModelKit.Symbolic}, vars::AbstractVector{Variable}) =
    PolynomialMap(System(Expression.(exprs), collect(Variable, vars)))

"""
    RationalMap(nums, dens, vars)
    RationalMap(exprs, vars)
    RationalMap(F::System)

The rational map `π: ℂⁿ ⇢ ℂᵐ`, `x ↦ (p₁(x)/q₁(x), …, pₘ(x)/qₘ(x))`.
Points where one of the denominators is zero are removed in all computations.
"""
struct RationalMap <: AbstractProjectionMap
    numerators::System
    denominators::System
    unique_denominators::Vector{Expression}
    den_factor_indices::Vector{Int} # 0 for constant denominator, else index in unique_denominators
    num_interp::InterpretedSystem
    den_interp::InterpretedSystem
end

function _is_const_expr(e::Expression, vars::Vector{Variable})
    return isempty(ModelKit.variables(e)) || ModelKit.degree(e, vars) == 0
end

function RationalMap(
        nums::AbstractVector{<:ModelKit.Symbolic},
        dens::AbstractVector{<:ModelKit.Symbolic},
        vars::AbstractVector{Variable}
    )
    m = length(nums)
    m > 0 && m == length(dens) || throw(DimensionMismatch("numerators and denominators must match"))
    n = length(vars)
    n > 0 || throw(ArgumentError("expected at least one source variable"))
    vs = collect(Variable, vars)
    p_exprs = Expression.(nums)
    q_exprs = Expression.(dens)
    all(ModelKit.is_polynomial, p_exprs) && all(ModelKit.is_polynomial, q_exprs) ||
        throw(ArgumentError("numerators and denominators must be polynomials"))
    any(iszero, q_exprs) && throw(ArgumentError("zero denominator in RationalMap"))
    uniq = Expression[]
    den_idx = zeros(Int, m)
    for j in 1:m
        q = q_exprs[j]
        if _is_const_expr(q, vs)
            den_idx[j] = 0
        else
            k = findfirst(u -> u.id == q.id, uniq)
            if isnothing(k)
                push!(uniq, q)
                den_idx[j] = length(uniq)
            else
                den_idx[j] = k
            end
        end
    end
    S_num = System(p_exprs, vs)
    S_den = System(q_exprs, vs)
    return RationalMap(S_num, S_den, uniq, den_idx, InterpretedSystem(S_num), InterpretedSystem(S_den))
end

function RationalMap(exprs::AbstractVector{<:ModelKit.Symbolic}, vars::AbstractVector{Variable})
    fracs = ModelKit.get_num_den.(Expression.(exprs))
    return RationalMap(first.(fracs), last.(fracs), vars)
end

function RationalMap(F::System)
    nparameters(F) == 0 || throw(ArgumentError("RationalMap cannot have free parameters"))
    rows = ModelKit.inline_defs(ModelKit.exact_system(F))
    return RationalMap(rows, variables(F))
end

source_dim(π::LinearProjection) = size(π.matrix, 2)
target_dim(π::LinearProjection) = size(π.matrix, 1)
source_dim(π::PolynomialMap) = nvariables(π.system)
target_dim(π::PolynomialMap) = length(π.system)
source_dim(π::RationalMap) = nvariables(π.numerators)
target_dim(π::RationalMap) = length(π.numerators)

_map_variables(π::LinearProjection) = π.variables
_map_variables(π::PolynomialMap) = variables(π.system)
_map_variables(π::RationalMap) = variables(π.numerators)

function Base.show(io::IO, π::LinearProjection)
    return print(
        io, "LinearProjection(ℂ^", source_dim(π), " → ℂ^", target_dim(π),
        isnothing(π.coordinate_indices) ? "" : ", coords=$(π.coordinate_indices)", ")"
    )
end
function Base.show(io::IO, π::PolynomialMap)
    return print(io, "PolynomialMap(ℂ^", source_dim(π), " → ℂ^", target_dim(π), ")")
end
function Base.show(io::IO, π::RationalMap)
    return print(io, "RationalMap(ℂ^", source_dim(π), " ⇢ ℂ^", target_dim(π), ")")
end

function _bind_map_vars(π::LinearProjection, vars::Vector{Variable})
    length(vars) == source_dim(π) ||
        throw(DimensionMismatch("map expects $(source_dim(π)) variables, got $(length(vars))"))
    isempty(π.variables) && return LinearProjection(π.matrix, copy(vars), π.coordinate_indices)
    π.variables == vars || throw(ArgumentError("map variables $(π.variables) do not match system variables $vars"))
    return π
end
function _bind_map_vars(π::PolynomialMap, vars::Vector{Variable})
    _map_variables(π) == vars && return π
    length(vars) == source_dim(π) ||
        throw(DimensionMismatch("map expects $(source_dim(π)) variables, got $(length(vars))"))
    # Reorder if same variable set in different order
    Set(_map_variables(π)) == Set(vars) ||
        throw(ArgumentError("map variables $(_map_variables(π)) do not match system variables $vars"))
    return PolynomialMap(System(expressions(π.system), vars))
end
function _bind_map_vars(π::RationalMap, vars::Vector{Variable})
    _map_variables(π) == vars && return π
    length(vars) == source_dim(π) ||
        throw(DimensionMismatch("map expects $(source_dim(π)) variables, got $(length(vars))"))
    Set(_map_variables(π)) == Set(vars) ||
        throw(ArgumentError("map variables $(_map_variables(π)) do not match system variables $vars"))
    return RationalMap(expressions(π.numerators), expressions(π.denominators), vars)
end

function _as_projection_map(map, vars::Vector{Variable})
    if map isa AbstractProjectionMap
        return _bind_map_vars(map, vars)
    elseif map isa AbstractMatrix
        return LinearProjection(map; variables = vars)
    elseif map isa AbstractVector{<:Integer}
        return LinearProjection(map, length(vars); variables = vars)
    elseif map isa AbstractVector{Variable}
        return LinearProjection(map, vars)
    elseif map isa System
        if ModelKit.is_polynomial(map)
            return _bind_map_vars(PolynomialMap(map), vars)
        else
            return _bind_map_vars(RationalMap(map), vars)
        end
    elseif map isa AbstractVector{<:ModelKit.Symbolic}
        exprs = Expression.(map)
        if all(ModelKit.is_polynomial, exprs)
            return PolynomialMap(exprs, vars)
        else
            return RationalMap(exprs, vars)
        end
    else
        throw(ArgumentError("unsupported projection map of type $(typeof(map))"))
    end
end

# Evaluation in ComplexF64 / ComplexDF64
function (π::LinearProjection)(x::AbstractVector{ComplexF64})
    return π.matrix * x
end
function (π::LinearProjection)(x::AbstractVector{ComplexDF64})
    m, n = size(π.matrix)
    out = Vector{ComplexDF64}(undef, m)
    @inbounds for i in 1:m
        s = zero(ComplexDF64)
        for j in 1:n
            c = π.matrix[i, j]
            iszero(c) || (s += ComplexDF64(c) * x[j])
        end
        out[i] = s
    end
    return out
end
(π::LinearProjection)(x::AbstractVector{<:Number}) = π(ComplexF64.(x))

function (π::PolynomialMap)(x::AbstractVector{ComplexF64})
    u = Vector{ComplexF64}(undef, target_dim(π))
    ModelKit.evaluate!(u, π.interpreted, x, nothing)
    return u
end
function (π::PolynomialMap)(x::AbstractVector{ComplexDF64})
    u = Vector{ComplexDF64}(undef, target_dim(π))
    ModelKit.evaluate!(u, π.interpreted, x, nothing)
    return u
end
(π::PolynomialMap)(x::AbstractVector{<:Number}) = π(ComplexF64.(x))

function (π::RationalMap)(x::AbstractVector{T}) where {T <: Union{ComplexF64, ComplexDF64}}
    m = target_dim(π)
    num = Vector{T}(undef, m)
    den = Vector{T}(undef, m)
    ModelKit.evaluate!(num, π.num_interp, x, nothing)
    ModelKit.evaluate!(den, π.den_interp, x, nothing)
    out = Vector{T}(undef, m)
    @inbounds for i in 1:m
        out[i] = num[i] / den[i]
    end
    return out
end
(π::RationalMap)(x::AbstractVector{<:Number}) = π(ComplexF64.(x))

# Check whether x is off all denominator zeros of a map
_off_map_poles(::Union{LinearProjection, PolynomialMap}, x; tol::Float64 = 1.0e-10) = true
function _off_map_poles(π::RationalMap, x::AbstractVector{T}; tol::Float64 = 1.0e-10) where {T <: Union{ComplexF64, ComplexDF64}}
    m = target_dim(π)
    den = Vector{T}(undef, m)
    ModelKit.evaluate!(den, π.den_interp, x, nothing)
    xnorm = max(1.0, Float64(LinearAlgebra.norm(ComplexF64.(x), Inf)))
    for i in 1:m
        v = Float64(abs(den[i]))
        isfinite(v) && v > tol * xnorm || return false
    end
    return true
end

# Jacobian J_π(x) ∈ ℂ^{m × n}
function _map_jacobian(π::LinearProjection, x::AbstractVector{ComplexF64})
    return copy(π.matrix)
end
function _map_jacobian(π::PolynomialMap, x::AbstractVector{ComplexF64})
    m, n = target_dim(π), source_dim(π)
    u = Vector{ComplexF64}(undef, m)
    J = Matrix{ComplexF64}(undef, m, n)
    ModelKit.evaluate_and_jacobian!(u, J, π.interpreted, x, nothing)
    return J
end
function _map_jacobian(π::RationalMap, x::AbstractVector{ComplexF64})
    m, n = target_dim(π), source_dim(π)
    p = Vector{ComplexF64}(undef, m)
    q = Vector{ComplexF64}(undef, m)
    Jp = Matrix{ComplexF64}(undef, m, n)
    Jq = Matrix{ComplexF64}(undef, m, n)
    ModelKit.evaluate_and_jacobian!(p, Jp, π.num_interp, x, nothing)
    ModelKit.evaluate_and_jacobian!(q, Jq, π.den_interp, x, nothing)
    J = Matrix{ComplexF64}(undef, m, n)
    @inbounds for i in 1:m
        qi = q[i]
        invq = inv(qi)
        invq2 = invq * invq
        pi = p[i]
        for j in 1:n
            J[i, j] = Jp[i, j] * invq - pi * Jq[i, j] * invq2
        end
    end
    return J
end

# Symbolic expressions of the map & cleared-denominator pullback rows
function _map_expressions(π::LinearProjection, vars::Vector{Variable})
    m, n = size(π.matrix)
    return Expression[
        let terms = Expression[]
            for j in 1:n
                c = π.matrix[i, j]
                iszero(c) || push!(terms, c * vars[j])
            end
            isempty(terms) ? zero(Expression) : sum(terms)
        end for i in 1:m
    ]
end
_map_expressions(π::PolynomialMap, vars::Vector{Variable}) = expressions(π.system)

# For RationalMap: return `(common_Q, cofactors, scaled_nums)` so that
# `scaled_nums[j] / common_Q == p_j / q_j`, allowing exact polynomial pullback
# `sum_j A[i,j] * scaled_nums[j] - b[i] * common_Q == 0`.
function _rational_common_numerators(π::RationalMap)
    m = target_dim(π)
    p_exprs = expressions(π.numerators)
    q_exprs = expressions(π.denominators)
    uniq = π.unique_denominators
    r = length(uniq)
    if r == 0
        # All denominators are nonzero constants
        return one(Expression), Expression[p_exprs[j] / q_exprs[j] for j in 1:m]
    elseif r == 1
        Q = uniq[1]
        scaled = Expression[
            π.den_factor_indices[j] == 1 ? p_exprs[j] : (p_exprs[j] / q_exprs[j]) * Q
                for j in 1:m
        ]
        return Q, scaled
    else
        Q = prod(uniq)
        scaled = Vector{Expression}(undef, m)
        for j in 1:m
            k = π.den_factor_indices[j]
            if k == 0
                scaled[j] = (p_exprs[j] / q_exprs[j]) * Q
            else
                cof = prod(uniq[t] for t in 1:r if t != k)
                scaled[j] = p_exprs[j] * cof
            end
        end
        return Q, scaled
    end
end

function _pullback_slice_rows(π::LinearProjection, L_im::LinearSubspace, vars::Vector{Variable})
    d = codim(L_im)
    d == 0 && return Expression[]
    AM = L_im.A * π.matrix
    n = length(vars)
    return Expression[sum(AM[i, j] * vars[j] for j in 1:n) - L_im.b[i] for i in 1:d]
end

function _pullback_slice_rows(π::PolynomialMap, L_im::LinearSubspace, vars::Vector{Variable})
    d = codim(L_im)
    d == 0 && return Expression[]
    g = expressions(π.system)
    m = length(g)
    return Expression[sum(L_im.A[i, j] * g[j] for j in 1:m) - L_im.b[i] for i in 1:d]
end

function _pullback_slice_rows(π::RationalMap, L_im::LinearSubspace, vars::Vector{Variable})
    d = codim(L_im)
    d == 0 && return Expression[]
    Q, scaled = _rational_common_numerators(π)
    m = length(scaled)
    return Expression[sum(L_im.A[i, j] * scaled[j] for j in 1:m) - L_im.b[i] * Q for i in 1:d]
end

# Parameterized image slice rows `A_im * π(x) - b_im = 0` with parameter vector `[vec(A_im); b_im]`
function _param_pullback_slice_rows(π::AbstractProjectionMap, d::Int, vars::Vector{Variable})
    m = target_dim(π)
    a_params = [_aux(Symbol(:_pw_a_, i, :_, j), vars) for j in 1:m for i in 1:d] # col-major vec(A_im)
    b_params = [_aux(Symbol(:_pw_b_, i), vars) for i in 1:d]
    params = vcat(a_params, b_params)
    if π isa RationalMap
        Q, scaled = _rational_common_numerators(π)
        rows = Expression[
            sum(a_params[(j - 1) * d + i] * scaled[j] for j in 1:m) - b_params[i] * Q
                for i in 1:d
        ]
        return rows, params
    else
        g = _map_expressions(π, vars)
        rows = Expression[
            sum(a_params[(j - 1) * d + i] * g[j] for j in 1:m) - b_params[i]
                for i in 1:d
        ]
        return rows, params
    end
end

# Interval-arithmetic projection of an upstairs certified box `c::SolutionCertificate` -> `(box::Vector{CDisk}, ok::Bool)`.
# For `RationalMap`, `ok == false` if any denominator enclosure contains 0 (potential pole).
function _acb_vec_to_cballs(V::AcbRefVector)
    m = length(V)
    out = Vector{CDisk}(undef, m)
    @inbounds for i in 1:m
        v = V[i]
        re = Arblib.realref(v)
        im = Arblib.imagref(v)
        rmid = Float64(Arblib.midpoint(Arblib.Arf, re))
        imid = Float64(Arblib.midpoint(Arblib.Arf, im))
        rrad = Float64(Arblib.radius(Arblib.Mag, re))
        irad = Float64(Arblib.radius(Arblib.Mag, im))
        # Inflate radius slightly to account for Float64 rounding of midpoint & L2 vs Linf
        r_total = hypot(rrad, irad) + 4.0 * eps(Float64) * max(1.0, abs(rmid), abs(imid))
        out[i] = CDisk(ComplexF64(rmid, imid), isfinite(r_total) ? r_total : Inf)
    end
    return out
end

function _project_cert_box(π::LinearProjection, c::SolutionCertificate; prec::Int = 192)
    is_certified(c) || return nothing, false
    n = source_dim(π)
    m = target_dim(π)
    X = isnothing(c.arb_enclosure) ?
        cball_to_acb!(AcbRefVector(n; prec), c.enclosure, Arblib.Mag()) :
        c.arb_enclosure
    p = precision(first(X))
    Y = AcbRefVector(m; prec = p)
    tmp = Acb(0; prec = p)
    coeff = Acb(0; prec = p)
    for i in 1:m
        Arblib.zero!(Y[i])
        for j in 1:n
            a = π.matrix[i, j]
            iszero(a) && continue
            Arblib.set!(coeff, a)
            Arblib.mul!(tmp, coeff, X[j])
            Arblib.add!(Y[i], Y[i], tmp)
        end
    end
    all(isfinite, Y) || return nothing, false
    return _acb_vec_to_cballs(Y), true
end

function _project_cert_box(
        π::PolynomialMap, c::SolutionCertificate;
        interp_acb = nothing, prec::Int = 192
    )
    is_certified(c) || return nothing, false
    n = source_dim(π)
    m = target_dim(π)
    X = isnothing(c.arb_enclosure) ?
        cball_to_acb!(AcbRefVector(n; prec), c.enclosure, Arblib.Mag()) :
        c.arb_enclosure
    p = precision(first(X))
    I_acb = isnothing(interp_acb) ? ModelKit.interpreter(AcbRefVector, ModelKit.exact_system(π.system)) : interp_acb
    ModelKit.setprecision!(I_acb, p)
    Y = AcbRefVector(m; prec = p)
    ModelKit.execute!(Y, I_acb, X, nothing)
    all(isfinite, Y) || return nothing, false
    return _acb_vec_to_cballs(Y), true
end

function _project_cert_box(
        π::RationalMap, c::SolutionCertificate;
        num_acb = nothing, den_acb = nothing, prec::Int = 192
    )
    is_certified(c) || return nothing, false
    n = source_dim(π)
    m = target_dim(π)
    X = isnothing(c.arb_enclosure) ?
        cball_to_acb!(AcbRefVector(n; prec), c.enclosure, Arblib.Mag()) :
        c.arb_enclosure
    p = precision(first(X))
    In = isnothing(num_acb) ? ModelKit.interpreter(AcbRefVector, ModelKit.exact_system(π.numerators)) : num_acb
    Id = isnothing(den_acb) ? ModelKit.interpreter(AcbRefVector, ModelKit.exact_system(π.denominators)) : den_acb
    ModelKit.setprecision!(In, p)
    ModelKit.setprecision!(Id, p)
    N_out = AcbRefVector(m; prec = p)
    D_out = AcbRefVector(m; prec = p)
    ModelKit.execute!(N_out, In, X, nothing)
    ModelKit.execute!(D_out, Id, X, nothing)
    Y = AcbRefVector(m; prec = p)
    for i in 1:m
        (!isfinite(D_out[i]) || Bool(Arblib.contains_zero(D_out[i]))) && return nothing, false
        Arblib.div!(Y[i], N_out[i], D_out[i])
        isfinite(Y[i]) || return nothing, false
    end
    return _acb_vec_to_cballs(Y), true
end

function _project_cert_boxes(
        π::AbstractProjectionMap, certs::AbstractVector{SolutionCertificate};
        prec::Int = 192, workers::Int = 1
    )
    K = length(certs)
    boxes = Vector{Union{Nothing, Vector{CDisk}}}(undef, K)
    # Not a BitVector: workers write neighboring entries at the same time.
    ok = fill(true, K)
    K == 0 && return boxes, ok
    nw = max(1, min(workers, Threads.nthreads(:default), K))
    if nw <= 1 || K < 32
        if π isa PolynomialMap
            I_acb = ModelKit.interpreter(AcbRefVector, ModelKit.exact_system(π.system))
            for k in 1:K
                boxes[k], ok[k] = _project_cert_box(π, certs[k]; interp_acb = I_acb, prec)
            end
        elseif π isa RationalMap
            In = ModelKit.interpreter(AcbRefVector, ModelKit.exact_system(π.numerators))
            Id = ModelKit.interpreter(AcbRefVector, ModelKit.exact_system(π.denominators))
            for k in 1:K
                boxes[k], ok[k] = _project_cert_box(π, certs[k]; num_acb = In, den_acb = Id, prec)
            end
        else
            for k in 1:K
                boxes[k], ok[k] = _project_cert_box(π, certs[k]; prec)
            end
        end
        return boxes, ok
    end
    # Parallel Arblib box projection: precompile InstructionSequence ONCE on the main thread
    # to avoid redundant compilation work, then give each worker a private AcbRefVector interpreter.
    interps_p = if π isa PolynomialMap
        ep = ModelKit.exact_system(π.system)
        seq_p = ModelKit.instruction_sequence(ep; output_dim = length(ep))
        vars_p = Symbol.(variables(ep))
        [ModelKit.interpreter(AcbRefVector, seq_p; variables = vars_p) for _ in 1:nw]
    else
        nothing
    end
    interps_n = if π isa RationalMap
        en = ModelKit.exact_system(π.numerators)
        seq_n = ModelKit.instruction_sequence(en; output_dim = length(en))
        vars_n = Symbol.(variables(en))
        [ModelKit.interpreter(AcbRefVector, seq_n; variables = vars_n) for _ in 1:nw]
    else
        nothing
    end
    interps_d = if π isa RationalMap
        ed = ModelKit.exact_system(π.denominators)
        seq_d = ModelKit.instruction_sequence(ed; output_dim = length(ed))
        vars_d = Symbol.(variables(ed))
        [ModelKit.interpreter(AcbRefVector, seq_d; variables = vars_d) for _ in 1:nw]
    else
        nothing
    end
    next_k = Threads.Atomic{Int}(1)
    with_single_blas_thread() do
        @sync for w in 1:nw
            let I_acb = isnothing(interps_p) ? nothing : interps_p[w],
                    In = isnothing(interps_n) ? nothing : interps_n[w],
                    Id = isnothing(interps_d) ? nothing : interps_d[w]
                Threads.@spawn :default begin
                    while true
                        k = Threads.atomic_add!(next_k, 1)
                        k > K && break
                        if π isa PolynomialMap
                            boxes[k], ok[k] = _project_cert_box(π, certs[k]; interp_acb = I_acb, prec)
                        elseif π isa RationalMap
                            boxes[k], ok[k] = _project_cert_box(π, certs[k]; num_acb = In, den_acb = Id, prec)
                        else
                            boxes[k], ok[k] = _project_cert_box(π, certs[k]; prec)
                        end
                    end
                end
            end
        end
    end
    return boxes, ok
end

# O(1) spatial hash bucket for fast projected image deduplication in ℂᵐ.
# Two points within relative Inf-distance <= 5e-4 are guaranteed to land in adjacent buckets (k-1, k, k+1).
struct _ProjectedBucket
    imgs_f::Vector{_Point}
    scales::Vector{Float64}
    proj_dir::Vector{ComplexF64}
    buckets::Dict{Int64, Vector{Int}}
    inv_width::Float64
end

function _projected_bucket(m::Int; seed::UInt64 = 0x9e3779b97f4a7c15)
    rng = Random.Xoshiro(seed)
    u = randn(rng, ComplexF64, max(1, m))
    u ./= LinearAlgebra.norm(u)
    w = 1.0e-3 * max(1.0, sqrt(Float64(max(1, m))))
    return _ProjectedBucket(_Point[], Float64[], u, Dict{Int64, Vector{Int}}(), inv(w))
end

@inline function _bucket_key(B::_ProjectedBucket, y::Vector{ComplexF64}, sc::Float64)
    s = 0.0
    u = B.proj_dir
    @inbounds for i in eachindex(y)
        yi = y[i]
        ui = u[i]
        s += real(ui) * real(yi) + imag(ui) * imag(yi)
    end
    return floor(Int64, (s / sc) * B.inv_width)
end

function _bucket_find(B::_ProjectedBucket, y::Vector{ComplexF64}, tol_rel::Float64)
    sc = max(1.0, LinearAlgebra.norm(y, Inf))
    bk = _bucket_key(B, y, sc)
    @inbounds for dk in -1:1
        lst = get(B.buckets, bk + dk, nothing)
        isnothing(lst) && continue
        for idx in lst
            g_sc = max(sc, B.scales[idx])
            yg = B.imgs_f[idx]
            d = 0.0
            for i in eachindex(y)
                di = abs(y[i] - yg[i])
                di > d && (d = di)
            end
            if d <= tol_rel * g_sc
                return idx
            end
        end
    end
    return 0
end

function _bucket_push!(B::_ProjectedBucket, y::Vector{ComplexF64})
    sc = max(1.0, LinearAlgebra.norm(y, Inf))
    push!(B.imgs_f, y)
    push!(B.scales, sc)
    idx = length(B.imgs_f)
    bk = _bucket_key(B, y, sc)
    lst = get(B.buckets, bk, nothing)
    if isnothing(lst)
        B.buckets[bk] = Int[idx]
    else
        push!(lst, idx)
    end
    return idx
end

function _cball_vecs_disjoint(a::Vector{CDisk}, b::Vector{CDisk})
    length(a) == length(b) || return true
    return disjoint(a, b)
end

##########################################################################
## 2. Core Data Structures
##########################################################################

"""
    PseudoWitnessSet

A data structure for the closure `Y = closure(π(X)) ⊆ ℂᵐ` of the image of a variety `X ⊆ ℂⁿ` under a linear, polynomial or rational
map `π`. It contains the intersection of `Y` with a linear subspace of complementary dimension. The intersection points are represented by their preimages in `X`.
Equations for `Y` are not needed. See [`pseudo_witness_set`](@ref).

The following fields are of interest:

* `images`: the points of `Y` on the linear subspace. Their number is the degree of `Y`.
* `lifts`: for every point in `images` a vector of preimages.
* `lift_mode`: whether there is one preimage for every point (`:single_per_image`) or all preimages on the linear subspace of the fiber (`:all_lifts`).
* `image_slice` and `fiber_slice`: the linear subspaces that are intersected with the image and with the fiber.
* `source_dim`, `image_dim` and `fiber_dim`: the dimensions of `X`, of `Y` and of a general fiber.
* `fiber_degree`: see [`fiber_degree`](@ref).
* `system`, `support` and `map`: the system that defines `X`, the reduced equations, and the map `π`.
* `coverage`, `trace_status` and `trace_error`: whether all points were found, and the result of the trace test.
* `certification`, `image_boxes`, `square` and `reports`.
"""
struct PseudoWitnessSet
    system::System
    support::System
    map::AbstractProjectionMap
    source_dim::Int
    image_dim::Int
    fiber_dim::Int
    image_slice::LinearSubspace
    fiber_slice::LinearSubspace
    images::Vector{_Point}
    lifts::Vector{Vector{_Point}}
    lift_mode::Symbol
    fiber_degree::Union{Nothing, Int}
    certification::Union{Nothing, CertificationResult}
    image_boxes::Union{Nothing, Vector{Vector{CDisk}}}
    coverage::Symbol
    trace_status::Symbol
    trace_error::Float64
    square::Union{Nothing, @NamedTuple{system::System, certification::CertificationResult}}
    reports::Vector{NamedTuple}
end

"""
    source_dim(PW::PseudoWitnessSet)

Returns the dimension of the variety `X` that is mapped.
"""
source_dim(PW::PseudoWitnessSet) = PW.source_dim
"""
    target_dim(PW::PseudoWitnessSet)

Returns the dimension `m` of the space `ℂᵐ` that contains the image. This is the same as `ambient_dim(PW)`.
"""
target_dim(PW::PseudoWitnessSet) = target_dim(PW.map)
"""
    image_dim(PW::PseudoWitnessSet)

Returns the dimension of the image. This is the same as `dim(PW)`.
"""
image_dim(PW::PseudoWitnessSet) = PW.image_dim
"""
    fiber_dim(PW::PseudoWitnessSet)

Returns the dimension of a general fiber. This is `source_dim(PW) - image_dim(PW)`.
"""
fiber_dim(PW::PseudoWitnessSet) = PW.fiber_dim
"""
    fiber_degree(PW::PseudoWitnessSet)

Returns the number of points in the intersection of a general fiber with the linear subspace `fiber_slice(PW)`. If this number was not computed, the value is `nothing`.
"""
fiber_degree(PW::PseudoWitnessSet) = PW.fiber_degree
"""
    image_points(PW::PseudoWitnessSet)

Returns the points of the image on the linear subspace `image_slice(PW)`. This is the same as `solutions(PW)`.
"""
image_points(PW::PseudoWitnessSet) = PW.images
"""
    lifts(PW::PseudoWitnessSet)

Returns for every point in `image_points(PW)` a vector of preimages in `X`.
"""
lifts(PW::PseudoWitnessSet) = PW.lifts
"""
    projection_map(PW::PseudoWitnessSet)

Returns the map `π`. See [`AbstractProjectionMap`](@ref).
"""
projection_map(PW::PseudoWitnessSet) = PW.map
"""
    image_slice(PW::PseudoWitnessSet)

Returns the (affine) linear subspace of `ℂᵐ` that is intersected with the image.
"""
image_slice(PW::PseudoWitnessSet) = PW.image_slice
"""
    fiber_slice(PW::PseudoWitnessSet)

Returns the (affine) linear subspace of `ℂⁿ` that is intersected with the fibers.
"""
fiber_slice(PW::PseudoWitnessSet) = PW.fiber_slice

dim(PW::PseudoWitnessSet) = PW.image_dim
codim(PW::PseudoWitnessSet) = target_dim(PW) - PW.image_dim
ambient_dim(PW::PseudoWitnessSet) = target_dim(PW)
ModelKit.degree(PW::PseudoWitnessSet) = length(PW.images)
solutions(PW::PseudoWitnessSet) = PW.images
system(PW::PseudoWitnessSet) = PW.system
certification(PW::PseudoWitnessSet) = PW.certification

function _representative_lifts(PW::PseudoWitnessSet)
    return _Point[first(g) for g in PW.lifts if !isempty(g)]
end

function _all_lifts_flat(PW::PseudoWitnessSet)
    out = _Point[]
    for g in PW.lifts
        append!(out, g)
    end
    return out
end

function Base.show(io::IO, PW::PseudoWitnessSet)
    return print(
        io, "PseudoWitnessSet(image_dim=", PW.image_dim,
        ", degree=", degree(PW),
        ", fiber_dim=", PW.fiber_dim,
        isnothing(PW.fiber_degree) ? "" : ", fiber_degree=$(PW.fiber_degree)",
        ", mode=", PW.lift_mode,
        ", coverage=", PW.coverage,
        ", trace=", PW.trace_status, ")"
    )
end

"""
    ProjectedDecomposition

The result of [`project_decomposition`](@ref). Contains a [`PseudoWitnessSet`](@ref) for the image of every component of a numerical irreducible decomposition.
"""
struct ProjectedDecomposition
    source::NumericalIrreducibleDecomposition
    map::AbstractProjectionMap
    components::Vector{PseudoWitnessSet}
    pruned::Vector{NamedTuple}
    reports::Vector{NamedTuple}
    seed::UInt64
end

components(PD::ProjectedDecomposition) = PD.components
components(PD::ProjectedDecomposition, d::Int) = filter(PW -> image_dim(PW) == d, PD.components)
ncomponents(PD::ProjectedDecomposition) = length(PD.components)
ncomponents(PD::ProjectedDecomposition, d::Int) = count(PW -> image_dim(PW) == d, PD.components)
projection_map(PD::ProjectedDecomposition) = PD.map

function ModelKit.degrees(PD::ProjectedDecomposition)
    groups = Dict{Int, Vector{Int}}()
    for PW in PD.components
        push!(get!(Vector{Int}, groups, image_dim(PW)), degree(PW))
    end
    return groups
end

function Base.show(io::IO, PD::ProjectedDecomposition)
    return print(
        io, "ProjectedDecomposition(", length(PD.components), " projected components, ",
        length(PD.pruned), " pruned)"
    )
end

"""The result of [`verify_pseudo_witness`](@ref). The `status` is `:verified`, `:needs_resolution` or `:contradiction`."""
struct PseudoVerificationReport
    status::Symbol
    evidence_level::Symbol
    level::Symbol
    pseudo_witness::PseudoWitnessSet
    audit::AuditReport
    cross_checks::Vector{CrossCheckResult}
    extra_paths::Int
end

function Base.show(io::IO, r::PseudoVerificationReport)
    n_pass = count(c -> c.passed && c.severity !== :skipped, r.cross_checks)
    n_tot = count(c -> c.severity !== :skipped, r.cross_checks)
    return print(
        io, "PseudoVerificationReport(", r.status, ", level=", r.level,
        ", evidence=", r.evidence_level, ", checks=", n_pass, "/", n_tot,
        ", extra_paths=", r.extra_paths, ")"
    )
end

##########################################################################
## 3. Robust Image & Fiber Dimension Analysis (Fixes M2 Unit-Norm & First-Gap Bugs)
##########################################################################

# Largest-gap + zero-floor numerical rank estimator.
# Unlike a naive "first gap > 1e5" rule (which breaks on multi-scale full-rank matrices
# and on numerically-zero matrices with σ_i ≈ 1e-16), this checks the zero floor first
# and selects the *largest* singular-value drop below the noise transition.
function _robust_numerical_rank(
        A::AbstractMatrix;
        rtol::Real = 1.0e-9, gap_ratio::Real = 1.0e5, zero_tol::Real = 1.0e-13
    )
    isempty(A) && return 0, Float64[], 1.0
    S = LA.svdvals(Matrix{ComplexF64}(A))
    isempty(S) && return 0, Float64[], 1.0
    s1 = S[1]
    (!isfinite(s1) || s1 <= zero_tol) && return 0, S, 1.0
    r_tol = count(s -> s > rtol * s1, S)
    # Search for the largest drop among entries where the trailing value is near the noise floor
    noise_cut = max(100.0 * Float64(rtol) * s1, 1.0e-11 * s1, Float64(zero_tol))
    best_gap = 1.0
    best_idx = r_tol
    k = length(S)
    for i in 1:(k - 1)
        si = S[i]
        sn = S[i + 1]
        si <= zero_tol && break
        ratio = sn == 0.0 ? Inf : si / sn
        if ratio > best_gap && (sn <= noise_cut)
            best_gap = ratio
            best_idx = i
        end
    end
    rank_est = best_gap >= gap_ratio ? best_idx : r_tol
    return rank_est, S, best_gap
end

"""
    image_dimension(F, map, points; options...)

Computes the dimension of the variety `X` defined by `F`, of its image under `map` and of a general fiber. Returns an [`ImageDimension`](@ref).

The dimensions are computed from the ranks of the Jacobian matrices at the given `points`, which should be general points of `X`:

    dim(X) = nullity(J_F(x)),
    dim(closure(π(X))) = nullity(J_F(x)) - nullity([J_F(x); J_π(x)]),
    fiber_dim = nullity([J_F(x); J_π(x)]).

If there are several points, it is also checked whether the dimensions are the same at all points.

### Options

* `expected_source_dim = nothing`: the dimension of `X`, if it is known. If the nullity of `J_F(x)` is larger, the field `non_reduced` of the result is `true`.
* `rtol = 1e-9` and `gap_ratio = 1e5`: the tolerances for the numerical rank.
"""
image_dimension(F, map, points::AbstractVector; kwargs...) =
    ImageDimension(_image_dimension_impl(F, map, points; kwargs...))
function _image_dimension_impl(
        F, map, points::AbstractVector;
        expected_source_dim::Union{Nothing, Int} = nothing,
        rtol::Real = 1.0e-9, gap_ratio::Real = 1.0e5,
        check_on_system::Bool = true, tol::Real = 1.0e-7
    )
    sys = F isa System ? F : _geometry_system(F)
    vars = variables(sys)
    n = length(vars)
    π = _as_projection_map(map, vars)
    isempty(points) && throw(ArgumentError("image_dimension requires at least one point"))
    has_eqs = !isempty(expressions(sys))
    F_interp = has_eqs ? InterpretedSystem(sys) : nothing
    m_F = length(expressions(sys))
    u_buf = Vector{ComplexF64}(undef, m_F)
    JF = Matrix{ComplexF64}(undef, m_F, n)

    src_dims = Int[]
    img_dims = Int[]
    fib_dims = Int[]
    min_gap = Inf

    for pt in points
        x = ComplexF64.(pt)
        length(x) == n || throw(DimensionMismatch("expected point of length $n, got $(length(x))"))
        all(isfinite, x) || throw(ArgumentError("non-finite point passed to image_dimension"))
        if check_on_system && has_eqs && !_on_system(sys, x; tol)
            throw(ArgumentError("point is not on the source system V(F)"))
        end
        _off_map_poles(π, x; tol = 1.0e-12) || throw(ArgumentError("point lies on a pole of RationalMap"))
        J_map = _map_jacobian(π, x)
        if has_eqs
            ModelKit.evaluate_and_jacobian!(u_buf, JF, F_interp, x, nothing)
            rF, _, gF = _robust_numerical_rank(JF; rtol, gap_ratio)
            dX = n - rF
            stacked = vcat(JF, J_map)
            rS, _, gS = _robust_numerical_rank(stacked; rtol, gap_ratio)
            d_ker = n - rS
            dY = dX - d_ker
            min_gap = min(min_gap, gF, gS)
        else
            dX = n
            rM, _, gM = _robust_numerical_rank(J_map; rtol, gap_ratio)
            dY = rM
            d_ker = n - rM
            min_gap = min(min_gap, gM)
        end
        dY = clamp(dY, 0, min(dX, target_dim(π)))
        d_ker = dX - dY
        push!(src_dims, dX)
        push!(img_dims, dY)
        push!(fib_dims, d_ker)
    end

    consistent_source = all(==(first(src_dims)), src_dims)
    consistent_image = all(==(first(img_dims)), img_dims)
    non_reduced = !isnothing(expected_source_dim) && any(>(expected_source_dim), src_dims)
    # When expected_source_dim is supplied and Jacobian rank matches it, use it;
    # if non_reduced, tangent space overestimates dim(X).
    eff_source_dim = first(src_dims)
    eff_image_dim = first(img_dims)
    eff_fiber_dim = first(fib_dims)
    return (;
        source_dim = eff_source_dim, image_dim = eff_image_dim, fiber_dim = eff_fiber_dim,
        source_dims = src_dims, image_dims = img_dims, fiber_dims = fib_dims,
        consistent = consistent_source && consistent_image,
        consistent_image, non_reduced, min_gap,
    )
end

function image_dimension(W::WitnessSet, map; kwargs...)
    _require_affine(W, "image_dimension")
    return image_dimension(W.support, map, W.points; expected_source_dim = dim(W), kwargs...)
end

##########################################################################
## 4. Certified Image Clustering & Box Deduplication
##########################################################################

# Group upstairs lifts by their projected images using DD polish + Arblib projected boxes.
# Never uses decimal-rounding string hashes.
function _group_projected_points(
        π::AbstractProjectionMap,
        upstairs::Vector{_Point},
        upstairs_dd::Vector{Vector{ComplexDF64}},
        dd_converged::AbstractVector{Bool},
        certs::Union{Nothing, Vector{SolutionCertificate}};
        tol::Real = 1.0e-8, workers::Int = 1
    )
    K = length(upstairs)
    K == 0 && return _Point[], Vector{_Point}[], Vector{Int}[],
        Vector{CDisk}[], true, false, Int[]

    # Evaluate projected boxes for certified upstairs points (parallelized across workers)
    raw_boxes, box_ok = isnothing(certs) ?
        (fill(nothing, K), falses(K)) :
        _project_cert_boxes(π, certs; workers)

    # Evaluate DD images
    dd_imgs = Vector{Vector{ComplexDF64}}(undef, K)
    f64_imgs = Vector{_Point}(undef, K)
    pole_rejected = Int[]
    valid_mask = trues(K)
    for k in 1:K
        if !isnothing(certs) && !box_ok[k] && π isa RationalMap
            # Certified box may contain a pole -> reject
            valid_mask[k] = false
            push!(pole_rejected, k)
            continue
        end
        if !_off_map_poles(π, upstairs_dd[k]; tol = 1.0e-12)
            valid_mask[k] = false
            push!(pole_rejected, k)
            continue
        end
        y_dd = π(upstairs_dd[k])
        y_f = ComplexF64.(y_dd)
        if !all(isfinite, y_f)
            valid_mask[k] = false
            push!(pole_rejected, k)
            continue
        end
        dd_imgs[k] = y_dd
        f64_imgs[k] = y_f
    end

    images = _Point[]
    img_dd_reps = Vector{ComplexDF64}[]
    img_boxes = Vector{Union{Nothing, Vector{CDisk}}}()
    groups = Vector{Int}[]
    ambiguous = false
    m_im = target_dim(π)
    bucket = _projected_bucket(m_im)

    for k in 1:K
        valid_mask[k] || continue
        yk_dd = dd_imgs[k]
        yk_f = f64_imgs[k]
        bk = raw_boxes[k]
        yk_scale = max(1.0, LinearAlgebra.norm(yk_f, Inf))
        matched_g = 0
        bkey = _bucket_key(bucket, yk_f, yk_scale)
        for dk in -1:1
            lst = get(bucket.buckets, bkey + dk, nothing)
            isnothing(lst) && continue
            for g in lst
                yg_dd = img_dd_reps[g]
                bg = img_boxes[g]
                # Fast certified separation: disjoint projected boxes prove distinct images
                if !isnothing(bk) && !isnothing(bg) && _cball_vecs_disjoint(bk, bg)
                    continue
                end
                # Check DD distance (or Float64 fallback)
                d_dd = maximum(i -> Float64(abs(yk_dd[i] - yg_dd[i])), eachindex(yk_dd))
                g_scale = max(yk_scale, bucket.scales[g])
                same_thresh = dd_converged[k] ? max(1.0e-18, 1.0e-10 * Float64(tol)) * g_scale : Float64(tol) * g_scale
                if d_dd <= same_thresh
                    matched_g = g
                    break
                elseif d_dd <= 1.0e-4 * g_scale && (!isnothing(bk) && !isnothing(bg))
                    # Overlapping boxes but non-negligible DD gap -> flag ambiguity
                    ambiguous = true
                end
            end
            matched_g != 0 && break
        end
        if matched_g == 0
            push!(images, yk_f)
            push!(img_dd_reps, yk_dd)
            push!(img_boxes, bk)
            push!(groups, [k])
            _bucket_push!(bucket, yk_f)
        else
            push!(groups[matched_g], k)
        end
    end

    # Rigorous O(G log G) pairwise certified box disjointness via outward-rounded 1D interval sweep-line!
    all_have_boxes = !isempty(img_boxes) && all(!isnothing, img_boxes)
    boxes_disjoint = all_have_boxes
    final_boxes = all_have_boxes ? Vector{CDisk}[b for b in img_boxes] : nothing
    if all_have_boxes && length(final_boxes) > 1
        G = length(final_boxes)
        if G <= 64
            for i in 1:G, j in (i + 1):G
                if !_cball_vecs_disjoint(final_boxes[i], final_boxes[j])
                    boxes_disjoint = false
                    ambiguous = true
                    break
                end
            end
        else
            a_proj, b_proj = projection_coefficients(m_im)
            s_proj = Vector{Float64}(undef, m_im)
            col_buf = Vector{Float64}(undef, G)
            for r in 1:m_im
                for g in 1:G
                    col_buf[g] = abs(images[g][r])
                end
                sort!(col_buf)
                med = col_buf[(G + 1) ÷ 2]
                s_proj[r] = med > 0 ? med : (col_buf[end] > 0 ? col_buf[end] : 1.0)
            end
            lo = Vector{Float64}(undef, G)
            hi = Vector{Float64}(undef, G)
            for g in 1:G
                lo[g], hi[g] = projection_interval(final_boxes[g], a_proj, b_proj, s_proj)
            end
            overlapping_pairs(collect(1:G), lo, hi) do i, j
                if boxes_disjoint && !_cball_vecs_disjoint(final_boxes[i], final_boxes[j])
                    boxes_disjoint = false
                    ambiguous = true
                end
            end
        end
    end

    grouped_lifts = Vector{_Point}[[copy(upstairs[k]) for k in g] for g in groups]
    return images, grouped_lifts, groups, final_boxes, boxes_disjoint, ambiguous, pole_rejected
end

##########################################################################
## 5. Projected & Fiber Trace Tests (DD, Multi-Orientation, Scale-Normalized)
##########################################################################

# Build the n × n parameterized slice system `[squared_source; fixed_fiber_slice; param_image_slice]`
function _build_projected_param_system(
        support::System, π::AbstractProjectionMap,
        source_dim::Int, L_fib::LinearSubspace, d_im::Int, rng::Random.AbstractRNG
    )
    vars = variables(support)
    n = length(vars)
    codim_X = n - source_dim
    m_supp = length(expressions(support))
    eq_src = if codim_X == 0
        Expression[]
    elseif m_supp == codim_X
        expressions(support)
    else
        _square_rows(support, codim_X, rng)
    end
    eq_fib = codim(L_fib) == 0 ? Expression[] : HCCore.slice_rows(L_fib, vars)
    eq_im, params = _param_pullback_slice_rows(π, d_im, vars)
    S = System([eq_src; eq_fib; eq_im], vars, params)
    return S, length(eq_src), length(eq_fib)
end

# Build the n × n parameterized system holding `L_im` fixed and moving `L_fib`
function _build_fiber_param_system(
        support::System, π::AbstractProjectionMap,
        source_dim::Int, L_im::LinearSubspace, f_dim::Int, rng::Random.AbstractRNG
    )
    vars = variables(support)
    n = length(vars)
    codim_X = n - source_dim
    m_supp = length(expressions(support))
    eq_src = if codim_X == 0
        Expression[]
    elseif m_supp == codim_X
        expressions(support)
    else
        _square_rows(support, codim_X, rng)
    end
    eq_im = _pullback_slice_rows(π, L_im, vars)
    a_params = [_aux(Symbol(:_pw_fa_, i, :_, j), vars) for j in 1:n for i in 1:f_dim]
    b_params = [_aux(Symbol(:_pw_fb_, i), vars) for i in 1:f_dim]
    params = vcat(a_params, b_params)
    eq_fib = Expression[
        sum(a_params[(j - 1) * f_dim + i] * vars[j] for j in 1:n) - b_params[i]
            for i in 1:f_dim
    ]
    S = System([eq_src; eq_im; eq_fib], vars, params)
    return S, params
end

function _projected_trace_on_param_system(
        F_param::InterpretedSystem, π::AbstractProjectionMap,
        reps::Vector{_Point}, p0::Vector{ComplexF64}, b_indices::UnitRange{Int},
        rng::Random.AbstractRNG;
        orientations::Int = 2, step_scale::Float64 = 0.15,
        workers::Int = 1, polish_dd::Bool = true, tol::Real = 1.0e-8
    )
    isempty(reps) && return (;
        status = :failed, error = Inf, errors = Float64[],
        orientations = 0, tracked_paths = 0,
    )
    errors = Float64[]
    tracked = 0
    N = length(reps)
    m = target_dim(π)
    x0_dd = polish_dd ? Certification.refine_dd_batch(F_param, reps, ComplexDF64.(p0), workers) :
        [ComplexDF64.(x) for x in reps]
    y0_dd = [π(x) for x in x0_dd]
    S0 = zeros(ComplexDF64, m)
    for y in y0_dd
        S0 .+= y
    end

    for _ in 1:orientations
        # Try primary step_scale, falling back to smaller step if a track fails
        err_orient = Inf
        for sc in (step_scale, 0.25 * step_scale, 0.05 * step_scale)
            base, p1, p2, ρ = Monodromy.trace_parameters(p0, b_indices, rng, sc)
            r1 = Monodromy.trace_translate(F_param, reps, p0, p1, workers, :default)
            tracked += N
            all(is_nonsingular, r1) || continue
            r2 = Monodromy.trace_translate(F_param, reps, p0, p2, workers, :default)
            tracked += N
            all(is_nonsingular, r2) || continue

            x1_raw = _Point[r.x for r in r1]
            x2_raw = _Point[r.x for r in r2]
            x1_dd = polish_dd ? Certification.refine_dd_batch(F_param, x1_raw, p1, workers) :
                [ComplexDF64.(x) for x in x1_raw]
            x2_dd = polish_dd ? Certification.refine_dd_batch(F_param, x2_raw, p2, workers) :
                [ComplexDF64.(x) for x in x2_raw]

            y1_dd = [π(x) for x in x1_dd]
            y2_dd = [π(x) for x in x2_dd]
            if any(y -> !all(z -> isfinite(Float64(real(z))) && isfinite(Float64(imag(z))), y), y1_dd) ||
                    any(y -> !all(z -> isfinite(Float64(real(z))) && isfinite(Float64(imag(z))), y), y2_dd)
                continue
            end

            S1 = zeros(ComplexDF64, m)
            S2 = zeros(ComplexDF64, m)
            disp_sum = 0.0
            for k in 1:N
                S1 .+= y1_dd[k]
                S2 .+= y2_dd[k]
                dk = sqrt(sum(j -> abs2(Float64(abs(y1_dd[k][j] - y0_dd[k][j]))), 1:m))
                disp_sum += dk
            end
            ρ_dd = ComplexDF64(ρ)
            defect = (S2 .- S0) .- ρ_dd .* (S1 .- S0)
            def_norm = sqrt(sum(j -> Float64(abs2(defect[j])), 1:m))
            d1_norm = sqrt(sum(j -> Float64(abs2(S1[j] - S0[j])), 1:m))
            d2_norm = sqrt(sum(j -> Float64(abs2(S2[j] - S0[j])), 1:m))
            scale = max(d1_norm, d2_norm, disp_sum / sqrt(N), 1.0e-12)
            err_orient = def_norm / scale
            break
        end
        push!(errors, err_orient)
    end

    max_err = isempty(errors) ? Inf : maximum(errors)
    status = isfinite(max_err) && max_err <= tol ? :heuristic_complete : :failed
    return (; status, error = max_err, errors, orientations, tracked_paths = tracked)
end

"""
    projected_trace_test(PW::PseudoWitnessSet; options...)

Performs a trace test for the image points of `PW` to verify whether the pseudo-witness set is complete. Returns a [`TraceTestResult`](@ref).

The linear subspace `image_slice(PW)` is moved parallel to itself, while `fiber_slice(PW)` is fixed. It is checked whether the sum of the image points moves linearly. For this, one preimage
for every image point is tracked. See Leykin, Rodriguez and Sottile, "Trace test" (2018), Remarks 7 and 8.

### Options

* `orientations = 2`: the number of random directions.
* `polish_dd = true`: if `true`, the points are refined in double-double arithmetic.
* `tol = 1e-8`: the tolerance for the trace.
* `seed = 0`: the random seed.
* `threading = true`: enable multi-threading.
"""
projected_trace_test(PW::PseudoWitnessSet; kwargs...) =
    TraceTestResult(merge((; test = :projected), _projected_trace_test_impl(PW; kwargs...)))
function _projected_trace_test_impl(
        PW::PseudoWitnessSet;
        orientations::Int = 2, seed::Integer = 0,
        threading::Bool = true, workers::Int = default_workers(threading),
        step_scale::Float64 = 0.15, polish_dd::Bool = true, tol::Real = 1.0e-8
    )
    d = PW.image_dim
    if d == 0
        return (;
            status = :not_applicable, error = 0.0, errors = Float64[],
            orientations = 0, tracked_paths = 0,
        )
    end
    reps = _representative_lifts(PW)
    isempty(reps) && return (;
        status = :failed, error = Inf, errors = Float64[],
        orientations = 0, tracked_paths = 0,
    )
    rng = Random.Xoshiro(seed)
    S_param, _, _ = _build_projected_param_system(
        PW.support, PW.map, PW.source_dim,
        PW.fiber_slice, d, rng
    )
    F_param = InterpretedSystem(S_param)
    m = target_dim(PW)
    p0 = HCCore.subspace_to_params(PW.image_slice)
    b_indices = (d * m + 1):(d * (m + 1))
    return _projected_trace_on_param_system(
        F_param, PW.map, reps, p0, b_indices, rng;
        orientations, step_scale, workers, polish_dd, tol
    )
end

"""
    fiber_trace_test(PW::PseudoWitnessSet; options...)

Performs a trace test for the fibers to verify whether all preimages on the linear subspace `fiber_slice(PW)` were found. Returns a [`TraceTestResult`](@ref).

Here, `fiber_slice(PW)` is moved parallel to itself, while `image_slice(PW)` is fixed. The test is only applicable if the fibers have positive dimension and
if `PW` contains all preimages, i.e., `PW.lift_mode === :all_lifts`. Otherwise, the status is `:not_applicable`.

### Options

* `max_fibers = 3`: the maximal number of fibers that are tested.
* `orientations = 2`: the number of random directions.
* `tol = 1e-8`: the tolerance for the trace.
* `seed = 0`: the random seed.
* `threading = true`: enable multi-threading.
"""
fiber_trace_test(PW::PseudoWitnessSet; kwargs...) =
    TraceTestResult(merge((; test = :fiber), _fiber_trace_test_impl(PW; kwargs...)))
function _fiber_trace_test_impl(
        PW::PseudoWitnessSet;
        max_fibers::Int = 3, orientations::Int = 2, seed::Integer = 0,
        threading::Bool = true, workers::Int = default_workers(threading),
        step_scale::Float64 = 0.15, polish_dd::Bool = true, tol::Real = 1.0e-8
    )
    f = PW.fiber_dim
    if f == 0 || PW.lift_mode !== :all_lifts || isempty(PW.lifts)
        return (;
            status = :not_applicable, error = 0.0, fiber_errors = Float64[],
            tested_fibers = 0, tracked_paths = 0,
        )
    end
    rng = Random.Xoshiro(seed)
    S_param, _ = _build_fiber_param_system(
        PW.support, PW.map, PW.source_dim,
        PW.image_slice, f, rng
    )
    F_param = InterpretedSystem(S_param)
    n = source_dim(PW.map)
    p0 = HCCore.subspace_to_params(PW.fiber_slice)
    b_indices = (f * n + 1):(f * (n + 1))

    n_test = min(max_fibers, length(PW.lifts))
    fiber_errors = Float64[]
    tracked = 0
    for k in 1:n_test
        pts = PW.lifts[k]
        isempty(pts) && (push!(fiber_errors, Inf); continue)
        x0_dd = polish_dd ? Certification.refine_dd_batch(F_param, pts, ComplexDF64.(p0), workers) :
            [ComplexDF64.(x) for x in pts]
        S0 = zeros(ComplexDF64, n)
        for x in x0_dd
            S0 .+= x
        end
        worst_f = 0.0
        for _ in 1:orientations
            err_o = Inf
            for sc in (step_scale, 0.25 * step_scale)
                _, p1, p2, ρ = Monodromy.trace_parameters(p0, b_indices, rng, sc)
                r1 = Monodromy.trace_translate(F_param, pts, p0, p1, workers, :default)
                tracked += length(pts)
                all(is_nonsingular, r1) || continue
                r2 = Monodromy.trace_translate(F_param, pts, p0, p2, workers, :default)
                tracked += length(pts)
                all(is_nonsingular, r2) || continue
                x1_dd = polish_dd ? Certification.refine_dd_batch(F_param, _Point[r.x for r in r1], p1, workers) :
                    [ComplexDF64.(r.x) for r in r1]
                x2_dd = polish_dd ? Certification.refine_dd_batch(F_param, _Point[r.x for r in r2], p2, workers) :
                    [ComplexDF64.(r.x) for r in r2]
                S1 = zeros(ComplexDF64, n)
                S2 = zeros(ComplexDF64, n)
                disp_sum = 0.0
                for j in eachindex(pts)
                    S1 .+= x1_dd[j]
                    S2 .+= x2_dd[j]
                    disp_sum += sqrt(sum(t -> abs2(Float64(abs(x1_dd[j][t] - x0_dd[j][t]))), 1:n))
                end
                defect = (S2 .- S0) .- ComplexDF64(ρ) .* (S1 .- S0)
                def_norm = sqrt(sum(t -> Float64(abs2(defect[t])), 1:n))
                d1_norm = sqrt(sum(t -> Float64(abs2(S1[t] - S0[t])), 1:n))
                d2_norm = sqrt(sum(t -> Float64(abs2(S2[t] - S0[t])), 1:n))
                scale = max(d1_norm, d2_norm, disp_sum / sqrt(length(pts)), 1.0e-12)
                err_o = def_norm / scale
                break
            end
            worst_f = max(worst_f, err_o)
        end
        push!(fiber_errors, worst_f)
    end
    max_err = isempty(fiber_errors) ? Inf : maximum(fiber_errors)
    status = isfinite(max_err) && max_err <= tol ? :heuristic_complete : :failed
    return (; status, error = max_err, fiber_errors, tested_fibers = n_test, tracked_paths = tracked)
end

##########################################################################
## 6. Constructor A: Verified Specialization from `WitnessSet`
##########################################################################

function _build_upstairs_sliced_system(
        support::System, π::AbstractProjectionMap,
        L_im::LinearSubspace, L_fib::LinearSubspace
    )
    vars = variables(support)
    rows = Expression[
        expressions(support);
        (codim(L_fib) == 0 ? Expression[] : HCCore.slice_rows(L_fib, vars));
        _pullback_slice_rows(π, L_im, vars)
    ]
    return System(rows, vars)
end

function _build_upstairs_square_system(
        support::System, π::AbstractProjectionMap,
        source_dim::Int, L_im::LinearSubspace, L_fib::LinearSubspace, rng::Random.AbstractRNG
    )
    vars = variables(support)
    n = length(vars)
    codim_X = n - source_dim
    m_supp = length(expressions(support))
    eq_src = if codim_X == 0
        Expression[]
    elseif m_supp <= codim_X
        expressions(support)
    else
        _square_rows(support, codim_X, rng)
    end
    rows = Expression[
        eq_src;
        (codim(L_fib) == 0 ? Expression[] : HCCore.slice_rows(L_fib, vars));
        _pullback_slice_rows(π, L_im, vars)
    ]
    return System(rows, vars), m_supp > codim_X
end

Base.@nospecializeinfer function _specialize_linear_projection(
        W::WitnessSet, π::LinearProjection;
        seed::Integer = 0, tol::Real = 1.0e-8, workers::Int = 1,
        do_trace::Bool = true, trace_orientations::Int = 2,
        trace_tol::Real = 1.0e-8, retry::Bool = true,
        certify_overdetermined::Bool = false,
        @nospecialize(checkpoints = nothing), checkpoint_revision::Int = 1
    )
    _specialize_linear_projection_impl(
        W, π, UInt64(seed), Float64(tol), workers, do_trace,
        trace_orientations, Float64(trace_tol), retry, certify_overdetermined, checkpoints,
        checkpoint_revision
    )
end

Base.@nospecializeinfer @noinline function _specialize_linear_projection_impl(
        W::WitnessSet,
        π::LinearProjection, seed::UInt64, tol::Float64, workers::Int, do_trace::Bool,
        trace_orientations::Int, trace_tol::Float64, retry::Bool, certify_overdetermined::Bool,
        @nospecialize(checkpoints), checkpoint_revision::Int
    )
    n = ambient_dim(W)
    m = target_dim(π)
    ℓ = dim(W)
    isempty(W.points) && throw(ArgumentError("pseudo_witness_set requires non-empty witness points"))

    info = image_dimension(W.support, π, W.points; expected_source_dim = ℓ)
    info.consistent_image || throw(
        ArgumentError(
            "witness set mixes components with different image dimensions $(unique(info.image_dims)); decompose first or call project_decomposition"
        )
    )
    d = info.image_dim
    f = ℓ - d
    f >= 0 || throw(ArgumentError("inconsistent image dimension $d > source dimension $ℓ"))

    rng = Random.Xoshiro(seed)
    reports = NamedTuple[]

    # Special case: 0-dimensional source (isolated points)
    if ℓ == 0
        L_im = LinearSubspace(zeros(ComplexF64, 0, m), ComplexF64[])
        L_fib = LinearSubspace(zeros(ComplexF64, 0, n), ComplexF64[])
        S_full = _build_upstairs_sliced_system(W.support, π, L_im, L_fib)
        ref = _refine_dd_system(InterpretedSystem(S_full), W.points; workers)
        C = _witness_certificates(W)
        certs = isnothing(C) ? nothing : certificates(C)
        imgs, glifts, _, img_boxes, boxes_ok, ambig, _ =
            _group_projected_points(π, W.points, ref.points, ref.converged, certs; tol)
        cnts = length.(glifts)
        fdeg = (!isempty(cnts) && all(==(first(cnts)), cnts)) ? first(cnts) : nothing
        push!(
            reports, (;
                stage = :pseudo_specialize, image_dim = 0, fiber_dim = 0,
                total_starts = length(W.points), boxes_disjoint = boxes_ok, ambiguous = ambig,
            )
        )
        return PseudoWitnessSet(
            W.system, W.support, π, 0, 0, 0, L_im, L_fib,
            imgs, glifts, :all_lifts, fdeg, W.certification, img_boxes,
            W.coverage, :not_applicable, NaN, W.square, reports
        )
    end

    # If all rows of W.support share an explicit common factor (codim >= 2 component),
    # tracking on the cofactor system avoids artificial pinch singularities where the
    # common factor intersects the component, while endpoints are still verified on full W.support.
    track_support = W.support
    if n - ℓ > 1
        cof = _cofactor_system(W.support)
        if !isnothing(cof) && all(x -> _on_system(cof, x; tol = max(Float64(tol), 1.0e-8)), W.points)
            track_support = cof
        end
    end

    # Attempt specialization on a generic slice (with 1 automatic retry on suspicious/inconsistent fiber degree)
    max_tries = retry ? 2 : 1
    best_pw = nothing
    prior_attempts = NamedTuple[]
    for attempt in 1:max_tries
        attempt_seed = attempt == 1 ? UInt64(seed) : xor(UInt64(seed), 0x8f3a9d21c4b76e55 * UInt64(attempt))
        rng_a = Random.Xoshiro(attempt_seed)
        L_im = rand_subspace(m; codim = d, rng = rng_a)
        L_fib = rand_subspace(n; codim = f, rng = rng_a)
        A_comb = vcat(
            d == 0 ? zeros(ComplexF64, 0, n) : (L_im.A * π.matrix),
            f == 0 ? zeros(ComplexF64, 0, n) : L_fib.A
        )
        b_comb = vcat(
            d == 0 ? ComplexF64[] : L_im.b,
            f == 0 ? ComplexF64[] : L_fib.b
        )
        # Verify full rank of [L_im.A * M; L_fib.A]
        L_target = LinearSubspace(A_comb, b_comb)

        profile = attempt == 1 ? :default : :thorough
        intrinsic = attempt == 1 ? :auto : false
        R = solve(
            track_support, W.points;
            start_subspace = W.slice, target_subspace = L_target,
            rng = rng_a, workers, profile, intrinsic,
            targets = :all, certify = :none, verify = :all,
            progress = nothing
        )

        S_full = _build_upstairs_sliced_system(W.support, π, L_im, L_fib)
        S_track = track_support === W.support ? S_full : _build_upstairs_sliced_system(track_support, π, L_im, L_fib)
        S_sq, was_overdet = _build_upstairs_square_system(track_support, π, ℓ, L_im, L_fib, rng_a)
        full_spec = Certification.row_scale_spec(S_full)

        # Classify every path rigorously for PathAccounting
        n_starts = length(W.points)
        n_reg = 0
        n_excess = 0
        n_higher = 0
        n_deflated = 0
        n_inf = 0
        n_susp = 0
        n_fail = 0
        handles = PathReplayHandle[]
        raw_pts = _Point[]
        raw_indices = Int[]

        F_full_interp = InterpretedSystem(S_full)
        F_track_interp = track_support === W.support ? F_full_interp : InterpretedSystem(S_track)
        for (i, r) in enumerate(R.records)
            if is_nonsingular(r) && r.reverse ∉ (:mismatch, :failed)
                push!(raw_pts, r.x)
                push!(raw_indices, i)
            elseif is_nonsingular(r)
                # Forward track succeeded, but reverse check failed or mismatched -> suspicious
                n_susp += 1
                push!(
                    handles, _record_replay_handle(
                        attempt, :pseudo_specialize, d, nothing, i,
                        r, :reverse_mismatch, r.reverse;
                        x_start = W.points[i], eval_sys = F_full_interp
                    )
                )
            elseif r.kind === :at_infinity
                if is_unconfirmed_infinity(r)
                    n_susp += 1
                    push!(
                        handles, _record_replay_handle(
                            attempt, :pseudo_specialize, d, nothing, i,
                            r, :unconfirmed_infinity, r.endgame.confirmation === :max_steps ?
                                :infinity_max_steps : :unconfirmed_infinity;
                            x_start = W.points[i], eval_sys = F_full_interp
                        )
                    )
                else
                    n_inf += 1
                end
            elseif r.status === :singular || r.kind === :singular
                n_susp += 1
                push!(
                    handles, _record_replay_handle(
                        attempt, :pseudo_specialize, d, nothing, i,
                        r, :singular, :singular_endpoint;
                        x_start = W.points[i], eval_sys = F_full_interp
                    )
                )
            else
                n_fail += 1
                push!(
                    handles, _record_replay_handle(
                        attempt, :pseudo_specialize, d, nothing, i,
                        r, r.status, r.kind === :none ? r.status : r.kind;
                        x_start = W.points[i], eval_sys = F_full_interp
                    )
                )
            end
        end

        # DD polish on track system & verify residuals on FULL W.support
        ref = _refine_dd_system(F_track_interp, raw_pts; workers)
        kept_pts = _Point[]
        kept_dd = Vector{ComplexDF64}[]
        kept_conv = Bool[]
        kept_idx = Int[]
        for (j, x_raw) in enumerate(raw_pts)
            r_dd = Certification.dd_scaled_residual(full_spec, ref.points[j])
            if isfinite(r_dd) && r_dd <= max(1.0e-10, 10.0 * Float64(tol))
                push!(kept_pts, ComplexF64.(ref.points[j]))
                push!(kept_dd, ref.points[j])
                push!(kept_conv, ref.converged[j])
                push!(kept_idx, raw_indices[j])
            else
                n_excess += 1
            end
        end

        cert_sys = (was_overdet && !certify_overdetermined) ? S_sq : S_track
        C_up = isempty(kept_pts) ?
            CertificationResult(SolutionCertificate[], Int[], Tuple{Int, Int}[]) :
            certify(cert_sys, kept_pts; workers)
        keep_ids, unres_ids, dup_ids = _dedup_certified_indices(C_up)
        n_susp += length(unres_ids) + length(dup_ids)
        for u in unres_ids
            idx_orig = kept_idx[u]
            r = R.records[idx_orig]
            push!(
                handles, _record_replay_handle(
                    attempt, :pseudo_specialize, d, nothing, idx_orig,
                    r, :unresolved, :certification_failed;
                    x_start = W.points[idx_orig], eval_sys = F_full_interp
                )
            )
        end
        for u in dup_ids
            idx_orig = kept_idx[u]
            r = R.records[idx_orig]
            push!(
                handles, _record_replay_handle(
                    attempt, :pseudo_specialize, d, nothing, idx_orig,
                    r, :duplicate, :duplicate_lift;
                    x_start = W.points[idx_orig], eval_sys = F_full_interp
                )
            )
        end

        final_pts = kept_pts[keep_ids]
        final_dd = kept_dd[keep_ids]
        final_conv = kept_conv[keep_ids]
        final_certs = [C_up.certificates[j] for j in keep_ids]
        n_reg = length(final_pts)

        # Build clean reindexed CertificationResult for final_pts
        reidx_certs = [reindex_certificate(final_certs[k], k) for k in eachindex(final_certs)]
        C_clean = CertificationResult(reidx_certs, collect(1:length(reidx_certs)), Tuple{Int, Int}[])

        acct = PathAccounting(n_starts, n_reg, n_excess, n_higher, n_deflated, n_inf, n_susp, n_fail)

        imgs, glifts, _, img_boxes, boxes_ok, ambig, pole_rej =
            _group_projected_points(π, final_pts, final_dd, final_conv, reidx_certs; tol, workers)

        cnts = length.(glifts)
        fiber_consistent = !isempty(cnts) && all(==(first(cnts)), cnts)
        fdeg = fiber_consistent ? first(cnts) : nothing

        cov = if W.coverage === :partial || acct.status !== :clean || !fiber_consistent || ambig
            :partial
        elseif W.coverage === :degree_bound && n_inf == 0
            :degree_bound
        else
            :numerical
        end

        sq_meta = (was_overdet && !certify_overdetermined) ? (; system = S_sq, certification = C_clean) : nothing
        pw_cert = isnothing(sq_meta) ? C_clean : nothing

        rep = (;
            stage = :pseudo_specialize, attempt, image_dim = d, fiber_dim = f,
            accounting = acct, handles, fiber_counts = cnts, fiber_consistent,
            boxes_disjoint = boxes_ok, ambiguous_grouping = ambig,
            non_reduced_warning = info.non_reduced, pole_rejected = pole_rej,
            used_cofactors = track_support !== W.support,
            prior_attempts = copy(prior_attempts),
        )
        attempt_reports = NamedTuple[rep]

        pw = PseudoWitnessSet(
            W.system, track_support, π, ℓ, d, f, L_im, L_fib,
            imgs, glifts, :all_lifts, fdeg, pw_cert, img_boxes,
            cov, :untested, NaN, sq_meta, attempt_reports
        )

        if do_trace && d > 0 && !isempty(imgs)
            tr = projected_trace_test(
                pw; orientations = trace_orientations,
                seed = xor(attempt_seed, 0x2c1b3c6d), workers, tol = trace_tol
            )
            push!(attempt_reports, (; stage = :projected_trace, attempt, tr...))
            pw = PseudoWitnessSet(
                pw.system, pw.support, pw.map, pw.source_dim, pw.image_dim,
                pw.fiber_dim, pw.image_slice, pw.fiber_slice, pw.images, pw.lifts,
                pw.lift_mode, pw.fiber_degree, pw.certification, pw.image_boxes,
                pw.coverage, tr.status, tr.error, pw.square, attempt_reports
            )
        elseif d == 0
            pw = PseudoWitnessSet(
                pw.system, pw.support, pw.map, pw.source_dim, pw.image_dim,
                pw.fiber_dim, pw.image_slice, pw.fiber_slice, pw.images, pw.lifts,
                pw.lift_mode, pw.fiber_degree, pw.certification, pw.image_boxes,
                pw.coverage, :not_applicable, 0.0, pw.square, attempt_reports
            )
        end

        best_pw = pw
        # Stop early if clean, consistent fiber degree, and trace passed (or not applicable)
        if acct.status === :clean && fiber_consistent && !ambig &&
                pw.trace_status in (:heuristic_complete, :not_applicable, :untested)
            return pw
        end
        push!(prior_attempts, rep)
    end
    best_pw
end

##########################################################################
## 7. Constructor B: Single-Seed Monodromy Construction (Chen-Kileel + Upgrades)
##########################################################################

# Sample an orthonormal slice `L` in `ℂᵐ` of codimension `d` passing through point `y0`.
function _slice_through_point(y0::Vector{ComplexF64}, d::Int, rng::Random.AbstractRNG)
    m = length(y0)
    d == 0 && return LinearSubspace(zeros(ComplexF64, 0, m), ComplexF64[])
    return rand_subspace(y0; codim = d, real = false, rng)
end

# Align additional seed points onto a shared `L_fib` by tracking within each point's fiber
# (holding the image point `q_i = π(p_i)` fixed via `d` target slices through `q_i`).
function _align_seeds_to_fiber_slice(
        support::System, π::AbstractProjectionMap,
        source_dim::Int, L_fib::LinearSubspace, d_im::Int,
        extra_seeds::Vector{_Point}, rng::Random.AbstractRNG; workers::Int = 1
    )
    f = codim(L_fib)
    f == 0 && return copy.(extra_seeds)
    aligned = _Point[]
    n = nvariables(support)
    for x in extra_seeds
        q = π(x)
        all(isfinite, q) || continue
        L_im_q = _slice_through_point(q, d_im, rng)
        L_fib_x = _slice_through_point(x, f, rng)
        S_f, _ = _build_fiber_param_system(support, π, source_dim, L_im_q, f, rng)
        F_f = InterpretedSystem(S_f)
        p_start = HCCore.subspace_to_params(L_fib_x)
        p_end = HCCore.subspace_to_params(L_fib)
        H = ParameterHomotopy(F_f, p_start, p_end)
        R = solve(
            H, [x]; targets = :regular, certify = :none, verify = :none,
            workers, progress = nothing
        )
        if length(R.records) == 1 && is_nonsingular(R.records[1])
            push!(aligned, R.records[1].x)
        end
    end
    return aligned
end

# Generate a scaled unitary row transformation of `L = (A, b)` leaving V(L) = {Ay - b = 0}
# identically unchanged while defining a distinct 1-leg homotopy edge in slice space!
function _scaled_unitary_slice_params(L::LinearSubspace, scale_r::Float64, rng::Random.AbstractRNG)
    d = size(L.A, 1)
    if d == 1
        γ = scale_r * cis(2 * Base.pi * rand(rng))
        return HCCore.subspace_to_params(LinearSubspace(γ .* L.A, γ .* L.b))
    end
    Q = Matrix{ComplexF64}(LinearAlgebra.qr(randn(rng, ComplexF64, d, d)).Q)
    row_w = Float64[scale_r * exp(0.4 * randn(rng)) for _ in 1:d]
    A_rot = similar(L.A)
    b_rot = similar(L.b)
    LinearAlgebra.mul!(A_rot, Q, L.A)
    LinearAlgebra.mul!(b_rot, Q, L.b)
    @inbounds for r in 1:d
        wr = row_w[r]
        b_rot[r] *= wr
        for c in axes(A_rot, 2)
            A_rot[r, c] *= wr
        end
    end
    return HCCore.subspace_to_params(LinearSubspace(A_rot, b_rot))
end

function _median_image_scale(scales::Vector{Float64})
    isempty(scales) && return 1.0
    s = sort(scales)
    return max(1.0, s[cld(length(s), 2)])
end

Base.@nospecializeinfer function _monodromy_pseudo_witness(
        sys::System, support::System,
        @nospecialize(π::AbstractProjectionMap), seed_points::Vector{_Point};
        expected_source_dim::Union{Nothing, Int} = nothing,
        seed::Integer = 0, workers::Int = 1,
        max_loops_no_progress::Int = 4, max_loops::Int = 200,
        max_points::Int = 100_000, max_attempts::Int = 4,
        do_trace::Bool = true, trace_orientations::Int = 2,
        trace_tol::Real = 1.0e-8, tol::Real = 1.0e-8,
        certify_overdetermined::Bool = false
    )
    esd = isnothing(expected_source_dim) ? -1 : expected_source_dim
    _monodromy_pseudo_witness_impl(
        sys, support, π, seed_points, esd, UInt64(seed), workers,
        max_loops_no_progress, max_loops, max_points, max_attempts, do_trace,
        trace_orientations, Float64(trace_tol), Float64(tol), certify_overdetermined
    )
end

Base.@nospecializeinfer @noinline function _monodromy_pseudo_witness_impl(
        sys::System,
        support::System, @nospecialize(π::AbstractProjectionMap), seed_points::Vector{_Point},
        expected_source_dim_raw::Int, seed::UInt64, workers::Int, max_loops_no_progress::Int,
        max_loops::Int, max_points::Int, max_attempts::Int, do_trace::Bool,
        trace_orientations::Int, trace_tol::Float64, tol::Float64,
        certify_overdetermined::Bool
    )
    expected_source_dim = expected_source_dim_raw < 0 ? nothing : expected_source_dim_raw
    vars = variables(support)
    n = length(vars)
    m = target_dim(π)
    isempty(seed_points) && throw(ArgumentError("monodromy pseudo_witness_set requires at least one seed point"))

    # Polish seed points on support if there are equations
    if !isempty(expressions(support))
        ref_s = _refine_dd_system(InterpretedSystem(support), seed_points; workers)
        seed_points = _Point[
            ref_s.converged[i] ? ComplexF64.(ref_s.points[i]) : seed_points[i]
                for i in eachindex(seed_points)
        ]
    end

    info = image_dimension(support, π, seed_points; expected_source_dim)
    info.consistent_image || throw(
        ArgumentError(
            "seed points have inconsistent image dimensions $(unique(info.image_dims))"
        )
    )
    src_dim = info.source_dim
    d = info.image_dim
    f = info.fiber_dim
    codim_X = n - src_dim
    was_overdet = length(expressions(support)) > codim_X
    supp_spec = !isempty(expressions(support)) ? Certification.row_scale_spec(support) : nothing
    reports = NamedTuple[]

    # 0-dimensional image (constant map on component)
    if d == 0
        rng0 = Random.Xoshiro(seed)
        L_im = LinearSubspace(zeros(ComplexF64, 0, m), ComplexF64[])
        L_fib = _slice_through_point(seed_points[1], f, rng0)
        y0 = π(seed_points[1])
        S_full = _build_upstairs_sliced_system(support, π, L_im, L_fib)
        S_sq, _ = _build_upstairs_square_system(support, π, src_dim, L_im, L_fib, rng0)
        cert_sys = (was_overdet && !certify_overdetermined) ? S_sq : S_full
        C_up = certify(cert_sys, [seed_points[1]]; workers)
        boxes, bok = _project_cert_boxes(π, certificates(C_up); workers)
        img_boxes = (length(bok) == 1 && bok[1]) ? Vector{CDisk}[boxes[1]] : nothing
        sq_meta = (was_overdet && !certify_overdetermined) ? (; system = S_sq, certification = C_up) : nothing
        push!(
            reports, (;
                stage = :pseudo_monodromy, attempt = 1, image_dim = 0, fiber_dim = f,
                loops = 0, tracked_paths = 0, found = 1,
            )
        )
        return PseudoWitnessSet(
            sys, support, π, src_dim, 0, f, L_im, L_fib,
            [y0], [[copy(seed_points[1])]], :single_per_image, nothing,
            isnothing(sq_meta) ? C_up : nothing, img_boxes,
            :numerical, :not_applicable, 0.0, sq_meta, reports
        )
    end

    rng = Random.Xoshiro(seed)
    x0 = copy(seed_points[1])
    y0 = π(x0)

    # Initial fiber slice through x0, and image slice through y0
    L_fib = _slice_through_point(x0, f, rng)
    L_im = _slice_through_point(y0, d, rng)

    # Collect initial representatives (aligning any extra seed points to L_fib)
    cur_reps = _Point[x0]
    if length(seed_points) > 1
        extras = _align_seeds_to_fiber_slice(support, π, src_dim, L_fib, d, seed_points[2:end], rng; workers)
        for xe in extras
            ye = π(xe)
            if LinearAlgebra.norm(L_im.A * ye - L_im.b, Inf) <= 1.0e-6 * max(1.0, LinearAlgebra.norm(ye, Inf))
                push!(cur_reps, xe)
            end
        end
    end

    S_param, _, _ = _build_projected_param_system(support, π, src_dim, L_fib, d, rng)
    F_param = InterpretedSystem(S_param)
    p0 = HCCore.subspace_to_params(L_im)
    b_indices = (d * m + 1):(d * (m + 1))

    best_pw = nothing
    total_tracked_all = 0

    for attempt in 1:max_attempts
        attempt_seed = attempt == 1 ? UInt64(seed) : xor(UInt64(seed), 0x517cc1b727220a95 * UInt64(attempt))
        rng_a = Random.Xoshiro(attempt_seed)

        if attempt > 1
            med_sc = _median_image_scale(Float64[max(1.0, LinearAlgebra.norm(π(x), Inf)) for x in cur_reps])
            L_im_new = HCCore.sample_scaled_subspace(m, d, med_sc, rng_a)
            p_new = HCCore.subspace_to_params(L_im_new)
            R_move = solve(
                ParameterHomotopy(F_param, p0, p_new), cur_reps;
                targets = :regular, certify = :none, verify = :none, endgame = nothing,
                workers, progress = nothing
            )
            total_tracked_all += length(cur_reps)
            moved = _Point[r.x for r in R_move.records if is_nonsingular(r)]
            if !isempty(moved)
                L_im = L_im_new
                p0 = p_new
                cur_reps = moved
            end
        end

        # Polish current reps in DD and index in O(1) spatial bucket B0
        p0_dd = ComplexDF64.(p0)
        ref0 = Certification.refine_dd_batch(F_param, cur_reps, p0_dd, workers)
        S0 = _Point[]
        B0 = _projected_bucket(m; seed = xor(attempt_seed, 0x1111222233334444))
        for x_dd in ref0
            if !isnothing(supp_spec) && Certification.dd_scaled_residual(supp_spec, x_dd) > 1.0e-10
                continue
            end
            _off_map_poles(π, x_dd; tol = 1.0e-12) || continue
            y_dd = π(x_dd)
            y_f = ComplexF64.(y_dd)
            all(isfinite, y_f) || continue
            if _bucket_find(B0, y_f, 1.0e-6) == 0
                push!(S0, ComplexF64.(x_dd))
                _bucket_push!(B0, y_f)
            end
        end
        isempty(S0) && throw(ArgumentError("no valid seed points survived DD refinement on attempt $attempt"))

        # 2-node unitary-phase graph monodromy between L_im (S0) and L_im1 (S1):
        # Each edge e applies a multi-scale unitary row rotation to L_im & L_im1, keeping
        # V(L_im) and V(L_im1) identically fixed so EVERY edge is just 1 homotopy leg!
        med_scale = _median_image_scale(B0.scales)
        L_im1 = HCCore.sample_scaled_subspace(m, d, med_scale, rng_a)
        p1 = HCCore.subspace_to_params(L_im1)
        p1_dd = ComplexDF64.(p1)
        S1 = _Point[]
        B1 = _projected_bucket(m; seed = xor(attempt_seed, 0x5555666677778888))

        edge_p0 = Vector{ComplexF64}[]
        edge_p1 = Vector{ComplexF64}[]
        fwd = Vector{Int}[] # fwd[e][i0] = i1 (0 = untracked, -1 = failed)
        bwd = Vector{Int}[] # bwd[e][i1] = i0 (0 = untracked, -1 = failed)

        @inline function ensure_tables!()
            n0 = length(S0); n1 = length(S1)
            for e_id in eachindex(fwd)
                while length(fwd[e_id]) < n0
                    push!(fwd[e_id], 0)
                end
                while length(bwd[e_id]) < n1
                    push!(bwd[e_id], 0)
                end
            end
        end

        no_prog = 0
        loops = 0
        tracked_attempt = 0
        rejected_overdet = 0
        rejected_poles = 0
        loop_failures = 0
        max_active_edges = 6
        edge_r_sched = (1.0, 0.35, 2.5, 0.65, 1.6, 0.2, 4.0)

        # Track a batch of points along a single edge `e_id` in one direction, matching known
        # points in O(1) Float64 and DD-polishing ONLY genuinely new candidates!
        function track_edge_batch!(e_id::Int, src_indices::Vector{Int}, is_fwd::Bool)
            isempty(src_indices) && return 0, 0
            S_src = is_fwd ? S0 : S1
            S_dst = is_fwd ? S1 : S0
            B_dst = is_fwd ? B1 : B0
            p_src = is_fwd ? edge_p0[e_id] : edge_p1[e_id]
            p_dst = is_fwd ? edge_p1[e_id] : edge_p0[e_id]
            p_dst_dd = is_fwd ? p1_dd : p0_dd
            fwd_tab = is_fwd ? fwd[e_id] : bwd[e_id]
            bwd_tab = is_fwd ? bwd[e_id] : fwd[e_id]

            starts = _Point[S_src[idx] for idx in src_indices]
            R = solve(
                ParameterHomotopy(F_param, p_src, p_dst), starts;
                targets = :regular, certify = :none, verify = :none, endgame = nothing,
                workers, progress = nothing
            )
            tracked_attempt += length(starts)

            new_raw = _Point[]
            new_src_idx = Int[]
            succeeded = 0
            for (k, r) in enumerate(R.records)
                s_idx = src_indices[k]
                if !is_nonsingular(r)
                    loop_failures += 1
                    fwd_tab[s_idx] == 0 && (fwd_tab[s_idx] = -1)
                    continue
                end
                x_end = r.x
                if !_off_map_poles(π, x_end; tol = 1.0e-10)
                    rejected_poles += 1
                    fwd_tab[s_idx] == 0 && (fwd_tab[s_idx] = -1)
                    continue
                end
                y_end = π(x_end)
                if !all(isfinite, y_end)
                    fwd_tab[s_idx] == 0 && (fwd_tab[s_idx] = -1)
                    continue
                end
                succeeded += 1
                # Fast O(1) Float64 bucket match -> zero DD polish for already-known points!
                j_match = _bucket_find(B_dst, y_end, 1.0e-5)
                if j_match > 0
                    fwd_tab[s_idx] = j_match
                    bwd_tab[j_match] == 0 && (bwd_tab[j_match] = s_idx)
                else
                    push!(new_raw, x_end)
                    push!(new_src_idx, s_idx)
                end
            end

            # DD-polish and verify ONLY genuinely new candidate endpoints!
            added = 0
            if !isempty(new_raw)
                ref_new = Certification.refine_dd_batch(F_param, new_raw, p_dst_dd, workers)
                for (k, x_dd) in enumerate(ref_new)
                    s_idx = new_src_idx[k]
                    if !isnothing(supp_spec) && Certification.dd_scaled_residual(supp_spec, x_dd) > 1.0e-10
                        rejected_overdet += 1
                        fwd_tab[s_idx] == 0 && (fwd_tab[s_idx] = -1)
                        continue
                    end
                    if !_off_map_poles(π, x_dd; tol = 1.0e-12)
                        rejected_poles += 1
                        fwd_tab[s_idx] == 0 && (fwd_tab[s_idx] = -1)
                        continue
                    end
                    y_dd = π(x_dd)
                    y_f = ComplexF64.(y_dd)
                    if !all(isfinite, y_f)
                        fwd_tab[s_idx] == 0 && (fwd_tab[s_idx] = -1)
                        continue
                    end
                    j_match = _bucket_find(B_dst, y_f, 1.0e-6)
                    if j_match == 0
                        if length(S_dst) < max_points
                            push!(S_dst, ComplexF64.(x_dd))
                            j_match = _bucket_push!(B_dst, y_f)
                            ensure_tables!()
                            added += 1
                        else
                            continue
                        end
                    end
                    fwd_tab[s_idx] = j_match
                    bwd_tab[j_match] == 0 && (bwd_tab[j_match] = s_idx)
                end
            end
            added, succeeded
        end

        early_trace = nothing
        early_trace_node = 0
        early_trace_n = 0
        last_trace_tested_n = -1

        while no_prog < max_loops_no_progress && loops < max_loops &&
                max(length(S0), length(S1)) < max_points
            loops += 1
            r0 = edge_r_sched[mod1(loops, length(edge_r_sched))]
            r1 = edge_r_sched[mod1(loops + 2, length(edge_r_sched))]
            p0_e = _scaled_unitary_slice_params(L_im, r0, rng_a)
            p1_e = _scaled_unitary_slice_params(L_im1, r1, rng_a)
            push!(edge_p0, p0_e)
            push!(edge_p1, p1_e)
            push!(fwd, zeros(Int, length(S0)))
            push!(bwd, zeros(Int, length(S1)))
            e_new = length(edge_p0)

            n0_before = length(S0)
            n1_before = length(S1)
            round_succ = 0

            # Wave A: Track all S0 forward along new edge e_new -> S1 (1 single leg!)
            src_f = Int[i0 for i0 in 1:length(S0) if fwd[e_new][i0] == 0]
            _, sA = track_edge_batch!(e_new, src_f, true)
            round_succ += sA

            # If S1 is still empty on edge 1, resample L_im1 with a different scale
            if isempty(S1) && e_new <= 4
                sc_alt = med_scale * (isodd(e_new) ? 0.5 : 1.8)
                L_im1 = HCCore.sample_scaled_subspace(m, d, sc_alt, rng_a)
                p1 = HCCore.subspace_to_params(L_im1)
                p1_dd = ComplexDF64.(p1)
                continue
            end

            # Wave B: Propagate untracked S1 backward and newly added S0 forward across recent edges!
            if e_new >= 2 && !isempty(S1)
                recent_start = max(1, e_new - max_active_edges + 1)
                for _ in 1:3
                    max(length(S0), length(S1)) >= max_points && break
                    b_groups = Dict{Int, Vector{Int}}()
                    for i1 in 1:length(S1)
                        for e_id in e_new:-1:recent_start
                            if bwd[e_id][i1] == 0
                                push!(get!(b_groups, e_id, Int[]), i1)
                                break
                            end
                        end
                    end
                    added_b = 0
                    for e_id in sort!(collect(keys(b_groups)); rev = true)
                        a_b, s_b = track_edge_batch!(e_id, b_groups[e_id], false)
                        added_b += a_b
                        round_succ += s_b
                    end

                    f_groups = Dict{Int, Vector{Int}}()
                    for i0 in 1:length(S0)
                        for e_id in e_new:-1:recent_start
                            if fwd[e_id][i0] == 0
                                push!(get!(f_groups, e_id, Int[]), i0)
                                break
                            end
                        end
                    end
                    added_f = 0
                    for e_id in sort!(collect(keys(f_groups)); rev = true)
                        a_f, s_f = track_edge_batch!(e_id, f_groups[e_id], true)
                        added_f += a_f
                        round_succ += s_f
                    end

                    (added_b + added_f) == 0 && break
                end
            end

            gained = (length(S0) - n0_before) + (length(S1) - n1_before)
            if gained > 0
                no_prog = 0
            elseif e_new >= 2 && (round_succ > 0 || loops >= 6)
                no_prog += 1
            end

            best_n = max(length(S0), length(S1))
            Progress.emit(
                :pw_monodromy; attempt, loops, n0 = length(S0), n1 = length(S1),
                paths = total_tracked_all + tracked_attempt, stagnant = no_prog,
                limit = max_loops_no_progress
            )

            # Fast 1-orientation early trace stopping as soon as 2 edges show no growth!
            if do_trace && no_prog >= 2 && best_n >= 1 && best_n != last_trace_tested_n
                last_trace_tested_n = best_n
                use_s1 = length(S1) > length(S0)
                node_pts = use_s1 ? S1 : S0
                node_p = use_s1 ? p1 : p0
                tr_fast = _projected_trace_on_param_system(
                    F_param, π, node_pts, node_p, b_indices, rng_a;
                    orientations = 1, workers, tol = trace_tol
                )
                tracked_attempt += tr_fast.tracked_paths
                if tr_fast.status === :heuristic_complete
                    early_trace = tr_fast
                    early_trace_node = use_s1 ? 1 : 0
                    early_trace_n = length(node_pts)
                    break
                else
                    no_prog = 0
                end
            end
        end

        total_tracked_all += tracked_attempt
        if length(S1) > length(S0)
            L_im = L_im1
            p0 = p1
            p0_dd = p1_dd
            reps = S1
            chosen_node = 1
        else
            reps = S0
            chosen_node = 0
        end
        cur_reps = reps

        # Certify upstairs representatives and project boxes downstairs!
        Progress.emit(:pw_stage; stage = :certify, count = length(reps), paths = total_tracked_all)
        S_full = _build_upstairs_sliced_system(support, π, L_im, L_fib)
        S_sq_eval = specialize_parameters(S_param, p0)
        cert_sys = (was_overdet && !certify_overdetermined) ? S_sq_eval : S_full
        C_up = certify(cert_sys, reps; workers)
        keep_ids, unres_ids, dup_ids = _dedup_certified_indices(C_up)

        final_reps = reps[keep_ids]
        final_dd = Certification.refine_dd_batch(F_param, final_reps, p0_dd, workers)
        final_conv = trues(length(final_reps))
        final_certs = [reindex_certificate(C_up.certificates[j], k) for (k, j) in enumerate(keep_ids)]
        C_clean = CertificationResult(final_certs, collect(1:length(final_certs)), Tuple{Int, Int}[])

        imgs, glifts, _, img_boxes, boxes_ok, ambig, pole_rej =
            _group_projected_points(π, final_reps, final_dd, final_conv, final_certs; tol, workers)
        single_lifts = Vector{_Point}[[first(g)] for g in glifts]
        rep_pts = _Point[first(g) for g in single_lifts]

        # Run remaining DD projected trace orientation(s)
        tr = if do_trace && !isempty(rep_pts)
            Progress.emit(:pw_stage; stage = :trace, count = length(rep_pts), paths = total_tracked_all)
            if !isnothing(early_trace) && early_trace_node == chosen_node && length(rep_pts) == early_trace_n
                rem_orient = max(0, trace_orientations - 1)
                if rem_orient == 0
                    early_trace
                else
                    tr_more = _projected_trace_on_param_system(
                        F_param, π, rep_pts, p0, b_indices, rng_a;
                        orientations = rem_orient, workers, tol = trace_tol
                    )
                    all_errs = vcat(early_trace.errors, tr_more.errors)
                    max_e = maximum(all_errs)
                    st_e = isfinite(max_e) && max_e <= trace_tol ? :heuristic_complete : :failed
                    (;
                        status = st_e, error = max_e, errors = all_errs,
                        orientations = length(all_errs),
                        tracked_paths = early_trace.tracked_paths + tr_more.tracked_paths,
                    )
                end
            else
                _projected_trace_on_param_system(
                    F_param, π, rep_pts, p0, b_indices, rng_a;
                    orientations = trace_orientations, workers, tol = trace_tol
                )
            end
        else
            (;
                status = :untested, error = NaN, errors = Float64[],
                orientations = 0, tracked_paths = 0,
            )
        end
        total_tracked_all += tr.tracked_paths

        cov = if !isempty(unres_ids) || ambig || (do_trace && tr.status !== :heuristic_complete)
            :partial
        else
            :numerical
        end
        sq_meta = (was_overdet && !certify_overdetermined) ? (; system = S_sq_eval, certification = C_clean) : nothing

        attempt_rep = (;
            stage = :pseudo_monodromy, attempt, image_dim = d, fiber_dim = f,
            loops, tracked_paths = tracked_attempt, found = length(imgs),
            rejected_overdet, rejected_poles, loop_failures,
            unresolved_certs = length(unres_ids), duplicate_certs = length(dup_ids),
            boxes_disjoint = boxes_ok, ambiguous_grouping = ambig,
            non_reduced_warning = info.non_reduced, pole_rejected = pole_rej,
            trace = tr, prior_attempts = copy(reports),
        )

        pw = PseudoWitnessSet(
            sys, support, π, src_dim, d, f, L_im, L_fib,
            imgs, single_lifts, :single_per_image, nothing,
            isnothing(sq_meta) ? C_clean : nothing, img_boxes,
            cov, tr.status, tr.error, sq_meta, NamedTuple[attempt_rep]
        )
        best_pw = pw

        if (!do_trace || tr.status === :heuristic_complete) && isempty(unres_ids) && !ambig
            return pw
        end
        push!(reports, attempt_rep)
        max_loops_no_progress = min(max_loops_no_progress + 2, 10)
    end
    best_pw
end

##########################################################################
## 8. Unified Public Entry Points (`pseudo_witness_set`, `project_decomposition`)
##########################################################################

"""
    pseudo_witness_set(W::WitnessSet, map; options...)
    pseudo_witness_set(F, map; options...)
    pseudo_witness_set(map::AbstractProjectionMap; options...)

Computes a [`PseudoWitnessSet`](@ref) for the closure of the image of a variety `X` under `map`. The variety is given by a witness set `W` or by a system `F`. If only the map is given, we have `X = ℂⁿ`.

If `F` defines more than one component, one has to pass a `seed_point` on one of them, or use [`project_decomposition`](@ref).
Note that monodromy can't leave the component it starts on. If `W` is not irreducible, the result can therefore describe the image of only one component. In this case, use [`decompose`](@ref) first.

### Options

* `method = :auto`: the method for a witness set `W`. Possible values are
  - `:specialization`: move the linear subspace of `W` to a subspace that is compatible with the map. All points of `W` are tracked and all preimages are stored. This is the default for a [`LinearProjection`](@ref), and it is not possible for other maps.
  - `:monodromy`: compute the image points by monodromy and store one preimage for every image point. This is the default for a [`PolynomialMap`](@ref) and a [`RationalMap`](@ref). It is useful if the degree of `X` is much larger than the degree of the image.
* `seed_point = nothing`: a point on `X` where the monodromy starts. Only for a system `F` or for a map.
* `do_trace = true`: if `true`, a [`projected_trace_test`](@ref) is performed.
* `trace_tol = 1e-8`: the tolerance for the trace test.
* `tol = 1e-8`: the tolerance for comparing points.
* `max_loops_no_progress = 4`: the maximal number of monodromy loops without progress.
* `certify_overdetermined = false`: if `true`, it is required that all equations are certified when there are more equations than variables. Otherwise, only a square subsystem is certified.
* `show_progress`: indicate whether a progress bar should be displayed.
* `seed = 0`: the random seed.
* `threading = true`: enable multi-threading.
"""
Base.@nospecializeinfer function pseudo_witness_set(
        W::WitnessSet, @nospecialize(map);
        method::Symbol = :auto, seed::Integer = 0, tol::Real = 1.0e-8,
        threading::Bool = true, workers::Int = default_workers(threading),
        do_trace::Bool = true, trace_orientations::Int = 2,
        trace_tol::Real = 1.0e-8, retry::Bool = true,
        certify_overdetermined::Bool = false,
        max_loops_no_progress::Int = 4, max_loops::Int = 200,
        max_points::Int = 100_000, max_attempts::Int = 4,
        @nospecialize(progress = nothing), @nospecialize(show_progress = nothing),
        @nospecialize(checkpoints = nothing), checkpoint_revision::Int = 1
    )
    progress = Progress.option(progress, show_progress)
    _require_affine(W, "pseudo_witness_set")
    _pseudo_witness_from_witness_entry(
        W, map, method, UInt64(seed), Float64(tol), workers,
        do_trace, trace_orientations, Float64(trace_tol), retry, certify_overdetermined,
        max_loops_no_progress, max_loops, max_points, max_attempts, progress, checkpoints,
        checkpoint_revision
    )
end

Base.@nospecializeinfer @noinline function _pseudo_witness_from_witness_entry(
        W::WitnessSet,
        @nospecialize(map), method::Symbol, seed::UInt64, tol::Float64, workers::Int,
        do_trace::Bool, trace_orientations::Int, trace_tol::Float64, retry::Bool,
        certify_overdetermined::Bool, max_loops_no_progress::Int, max_loops::Int,
        max_points::Int, max_attempts::Int, @nospecialize(progress),
        @nospecialize(checkpoints), checkpoint_revision::Int
    )
    π = _as_projection_map(map, variables(W.support))
    eff_method = if method === :auto
        π isa LinearProjection ? :specialization : :monodromy
    else
        method
    end
    meta = (; source_dim = source_dim(π), target_dim = target_dim(π), workers = max(1, workers))
    Progress.with(progress, :pseudo_witness_set, meta, seed, :pseudo_witness) do
        if eff_method === :specialization
            π isa LinearProjection || throw(
                ArgumentError(
                    "method = :specialization requires a LinearProjection (use :monodromy for nonlinear/rational maps)"
                )
            )
            return _specialize_linear_projection_impl(
                W, π, seed, tol, workers, do_trace,
                trace_orientations, trace_tol, retry, certify_overdetermined, checkpoints,
                checkpoint_revision
            )
        elseif eff_method === :monodromy
            isempty(W.points) && throw(ArgumentError("witness set has no points to seed monodromy"))
            return _monodromy_pseudo_witness_impl(
                W.system, W.support, π, W.points, dim(W),
                seed, workers, max_loops_no_progress, max_loops, max_points, max_attempts,
                do_trace, trace_orientations, trace_tol, tol, certify_overdetermined
            )
        else
            throw(ArgumentError("unknown pseudo_witness_set method :$method (expected :auto, :specialization, or :monodromy)"))
        end
    end
end

Base.@nospecializeinfer function pseudo_witness_set(
        @nospecialize(F::Union{Nothing, System}),
        @nospecialize(map);
        @nospecialize(seed_point = nothing), @nospecialize(seed_points = nothing),
        @nospecialize(target_parameters = nothing), seed::Integer = 0,
        threading::Bool = true, workers::Int = default_workers(threading),
        max_loops_no_progress::Int = 4,
        max_loops::Int = 200, max_points::Int = 100_000,
        max_attempts::Int = 4, do_trace::Bool = true,
        trace_orientations::Int = 2, trace_tol::Real = 1.0e-8,
        tol::Real = 1.0e-8, certify_overdetermined::Bool = false,
        @nospecialize(progress = nothing), @nospecialize(show_progress = nothing)
    )
    progress = Progress.option(progress, show_progress)
    _pseudo_witness_from_system_entry(
        F, map, seed_point, seed_points, target_parameters,
        UInt64(seed), workers, max_loops_no_progress, max_loops, max_points, max_attempts,
        do_trace, trace_orientations, Float64(trace_tol), Float64(tol),
        certify_overdetermined, progress
    )
end

@noinline function _pseudo_witness_from_nid_fallback(
        sys::System, π, rng, seed::UInt64, tol::Float64, workers::Int,
        do_trace::Bool, trace_orientations::Int, trace_tol::Float64,
        certify_overdetermined::Bool, max_loops_no_progress::Int, max_loops::Int,
        max_points::Int, max_attempts::Int
    )
    D = nid(sys; projective = false, seed = rand(rng, UInt64), workers)
    comps = components(D)
    isempty(comps) && throw(ArgumentError("source variety V(F) is empty"))
    length(comps) == 1 || throw(
        ArgumentError(
            "source variety V(F) has $(length(comps)) components; supply `seed_point` for one component or call `project_decomposition(nid(F), map)`"
        )
    )
    return _pseudo_witness_from_witness_entry(
        only(comps), π, :auto, seed, tol, workers,
        do_trace, trace_orientations, trace_tol, true, certify_overdetermined,
        max_loops_no_progress, max_loops, max_points, max_attempts, nothing, nothing, 1
    )
end

Base.@nospecializeinfer @noinline function _pseudo_witness_from_system_entry(
        @nospecialize(F::Union{Nothing, System}), @nospecialize(map),
        @nospecialize(seed_point), @nospecialize(seed_points), @nospecialize(target_parameters),
        seed::UInt64, workers::Int, max_loops_no_progress::Int, max_loops::Int, max_points::Int,
        max_attempts::Int, do_trace::Bool, trace_orientations::Int, trace_tol::Float64,
        tol::Float64, certify_overdetermined::Bool, @nospecialize(progress)
    )::PseudoWitnessSet
    rng = Random.Xoshiro(seed)
    if isnothing(F)
        # Unconstrained X = ℂⁿ: infer variables from `map`
        map isa AbstractProjectionMap || map isa System ||
            throw(ArgumentError("when F === nothing, map must be an AbstractProjectionMap or System carrying source variables"))
        vars = map isa System ? variables(map) : _map_variables(map)
        isempty(vars) && throw(ArgumentError("map must carry source variables when F === nothing"))
        sys = System(Expression[], vars)
        support = sys
        π = _as_projection_map(map, vars)
    else
        sys = _geometry_system(F, target_parameters)
        support = reduced_support(sys)
        π = _as_projection_map(map, variables(support))
    end
    n = source_dim(π)
    meta = (; source_dim = n, target_dim = target_dim(π), workers = max(1, workers))
    return Progress.with(progress, :pseudo_witness_set, meta, seed, :pseudo_witness) do
        seeds = if !isnothing(seed_points)
            _Point[_Point(p) for p in seed_points]
        elseif !isnothing(seed_point)
            _Point[_Point(seed_point)]
        elseif isempty(expressions(support))
            # Unconstrained X = ℂⁿ: sample generic off-pole point immediately!
            x0 = randn(rng, ComplexF64, n)
            for _ in 1:16
                _off_map_poles(π, x0; tol = 1.0e-6) && break
                x0 = randn(rng, ComplexF64, n)
            end
            _Point[x0]
        else
            return Base.inferencebarrier(_pseudo_witness_from_nid_fallback)(
                sys, π, rng, seed, tol, workers, do_trace, trace_orientations, trace_tol,
                certify_overdetermined, max_loops_no_progress, max_loops, max_points, max_attempts
            )::PseudoWitnessSet
        end
        _monodromy_pseudo_witness_impl(
            sys, support, π, seeds, -1, seed, workers,
            max_loops_no_progress, max_loops, max_points, max_attempts, do_trace,
            trace_orientations, trace_tol, tol, certify_overdetermined
        )
    end::PseudoWitnessSet
end

# Convenience overload for unconstrained parametric map `pseudo_witness_set(π::AbstractProjectionMap; ...)`
Base.@nospecializeinfer function pseudo_witness_set(
        @nospecialize(π::AbstractProjectionMap);
        @nospecialize(seed_point = nothing), @nospecialize(seed_points = nothing),
        @nospecialize(target_parameters = nothing), seed::Integer = 0,
        threading::Bool = true, workers::Int = default_workers(threading),
        max_loops_no_progress::Int = 4,
        max_loops::Int = 200, max_points::Int = 100_000,
        max_attempts::Int = 4, do_trace::Bool = true,
        trace_orientations::Int = 2, trace_tol::Real = 1.0e-8,
        tol::Real = 1.0e-8, certify_overdetermined::Bool = false,
        @nospecialize(progress = nothing), @nospecialize(show_progress = nothing)
    )
    progress = Progress.option(progress, show_progress)
    _pseudo_witness_from_system_entry(
        nothing, π, seed_point, seed_points, target_parameters,
        UInt64(seed), workers, max_loops_no_progress, max_loops, max_points, max_attempts,
        do_trace, trace_orientations, Float64(trace_tol), Float64(tol),
        certify_overdetermined, progress
    )
end

"""
    project_decomposition(D::NumericalIrreducibleDecomposition, map; options...)

Computes a [`PseudoWitnessSet`](@ref) for the image of every component of `D` under `map`. The images can have different dimensions. Returns a [`ProjectedDecomposition`](@ref).

### Options

* `prune = false`: if `true`, images that are contained in the image of another component are removed.
* `method = :auto`: see [`pseudo_witness_set`](@ref).
* `seed = 0`: the random seed.
* `threading = true`: enable multi-threading.

The other options are the same as for [`pseudo_witness_set`](@ref).
"""
Base.@nospecializeinfer function project_decomposition(
        D::NumericalIrreducibleDecomposition,
        @nospecialize(map); seed::Integer = 0,
        threading::Bool = true, workers::Int = default_workers(threading), method::Symbol = :auto,
        do_trace::Bool = true, trace_orientations::Int = 2,
        trace_tol::Real = 1.0e-8, tol::Real = 1.0e-8, retry::Bool = true,
        prune::Bool = false, certify_overdetermined::Bool = false,
        max_loops_no_progress::Int = 4, max_loops::Int = 200,
        max_points::Int = 100_000, max_attempts::Int = 4,
        @nospecialize(progress = nothing), @nospecialize(show_progress = nothing),
        @nospecialize(checkpoints = nothing), checkpoint_revision::Int = 1
    )
    progress = Progress.option(progress, show_progress)
    _require_affine(D, "project_decomposition")
    _project_decomposition_impl(
        D, map, UInt64(seed), workers, method, do_trace,
        trace_orientations, Float64(trace_tol), Float64(tol), retry, prune,
        certify_overdetermined, max_loops_no_progress, max_loops, max_points, max_attempts,
        progress, checkpoints, checkpoint_revision
    )
end

Base.@nospecializeinfer @noinline function _project_decomposition_impl(
        D::NumericalIrreducibleDecomposition,
        @nospecialize(map), seed::UInt64, workers::Int, method::Symbol, do_trace::Bool,
        trace_orientations::Int, trace_tol::Float64, tol::Float64, retry::Bool, prune::Bool,
        certify_overdetermined::Bool, max_loops_no_progress::Int, max_loops::Int,
        max_points::Int, max_attempts::Int, @nospecialize(progress),
        @nospecialize(checkpoints), checkpoint_revision::Int
    )
    vars = variables(D.system)
    π = _as_projection_map(map, vars)
    comps = components(D)
    rng = Random.Xoshiro(seed)
    projected = PseudoWitnessSet[]
    reports = NamedTuple[]
    for (idx, W) in enumerate(comps)
        local_seed = rand(rng, UInt64)
        PW = _pseudo_witness_from_witness_entry(
            W, π, method, local_seed, tol, workers,
            do_trace, trace_orientations, trace_tol, retry, certify_overdetermined,
            max_loops_no_progress, max_loops, max_points, max_attempts, progress, checkpoints,
            checkpoint_revision
        )
        push!(projected, PW)
        push!(
            reports, (;
                stage = :project_component, source_component = idx,
                source_dim = dim(W), source_degree = degree(W),
                image_dim = image_dim(PW), image_degree = degree(PW),
                coverage = PW.coverage, trace_status = PW.trace_status,
            )
        )
    end
    pruned = NamedTuple[]
    if prune && length(projected) > 1
        # Hook filled by Phase 2 closure membership (`_prune_projected_components!`)
        projected, pruned = _prune_projected_components(projected; seed = rand(rng, UInt64), workers, tol)
    end
    ProjectedDecomposition(D, π, projected, pruned, reports, seed)
end

# `_prune_projected_components` is defined in `pseudo_membership.jl` using full closure membership.

##########################################################################
## 9. Phase 1 Verification Integration (`audit`, `cross_check`, `verify_pseudo_witness`)
##########################################################################

function audit(
        PW::PseudoWitnessSet;
        threading::Bool = true, workers::Int = default_workers(threading), dd_tol::Real = 1.0e-10
    )
    accounting = Pair{Int, PathAccounting}[]
    findings = AuditFinding[]
    handles = PathReplayHandle[]

    for (idx, rep) in enumerate(PW.reports)
        if haskey(rep, :accounting) && rep.accounting isa PathAccounting
            acct = rep.accounting
            push!(accounting, idx => acct)
            rep_handles = get(rep, :handles, PathReplayHandle[])
            append!(handles, rep_handles)
            if acct.status !== :clean
                sev = acct.status === :loss ? :error : :warning
                push!(
                    findings, AuditFinding(
                        :pseudo_path_accounting, sev, idx, rep.stage,
                        PW.image_dim, 1, [h.path_index for h in rep_handles], rep_handles,
                        (; accounting = acct),
                        [
                            RepairAction(
                                :reproject, "Re-run projection with :thorough profile or fresh slice",
                                (; retry = true)
                            ),
                        ]
                    )
                )
            end
        end
        if get(rep, :non_reduced_warning, false)
            push!(
                findings, AuditFinding(
                    :non_reduced_source, :warning, idx, rep.stage,
                    PW.image_dim, 1, Int[], PathReplayHandle[],
                    (; source_dim = PW.source_dim),
                    [RepairAction(:deflate_source, "Deflate non-reduced source component before projecting", (;))]
                )
            )
        end
        if get(rep, :ambiguous_grouping, false)
            push!(
                findings, AuditFinding(
                    :ambiguous_image_grouping, :warning, idx, rep.stage,
                    PW.image_dim, 1, Int[], PathReplayHandle[],
                    (; degree = degree(PW)),
                    [RepairAction(:fresh_slice, "Move pseudo-witness set to a fresh generic image slice", (;))]
                )
            )
        end
        if haskey(rep, :fiber_consistent) && !rep.fiber_consistent
            push!(
                findings, AuditFinding(
                    :inconsistent_fiber_degree, :error, idx, rep.stage,
                    PW.image_dim, 1, Int[], PathReplayHandle[],
                    (; fiber_counts = rep.fiber_counts),
                    [
                        RepairAction(
                            :fresh_slice, "Re-specialize on a fresh slice or switch to monodromy",
                            (; method = :monodromy)
                        ),
                    ]
                )
            )
        end
        if haskey(rep, :pole_rejected) && !isempty(rep.pole_rejected)
            push!(
                findings, AuditFinding(
                    :rational_map_pole, :warning, idx, rep.stage,
                    PW.image_dim, 1, collect(Int, rep.pole_rejected), PathReplayHandle[],
                    (; rejected = length(rep.pole_rejected)), RepairAction[]
                )
            )
        end
    end

    # Check DD residuals on ALL original source equations
    all_lifts = _all_lifts_flat(PW)
    worst_dd = 0.0
    eq_status = :certified
    if !isempty(expressions(PW.system)) && !isempty(all_lifts)
        sys_spec = Certification.row_scale_spec(PW.system)
        S_full = _build_upstairs_sliced_system(PW.support, PW.map, PW.image_slice, PW.fiber_slice)
        ref = _refine_dd_system(InterpretedSystem(S_full), all_lifts; workers)
        for k in eachindex(all_lifts)
            r = Certification.dd_scaled_residual(sys_spec, ref.points[k])
            worst_dd = max(worst_dd, r)
        end
        if !isfinite(worst_dd) || worst_dd > dd_tol
            eq_status = :failed
            push!(
                findings, AuditFinding(
                    :overdetermined_residual, :error, nothing, :audit,
                    PW.image_dim, 1, Int[], PathReplayHandle[],
                    (; worst_dd_residual = worst_dd),
                    [RepairAction(:polish_and_filter, "Filter off-variety lifts using full source equations", (;))]
                )
            )
        elseif isnothing(PW.certification)
            eq_status = :dd_confirmed
        end
    elseif isnothing(PW.certification) && isnothing(PW.square)
        eq_status = :numerical
    end

    # Check projected trace status
    if PW.trace_status === :failed
        push!(
            findings, AuditFinding(
                :pseudo_trace_defect, :error, nothing, :projected_trace,
                PW.image_dim, 1, Int[], PathReplayHandle[],
                (; trace_error = PW.trace_error, degree = degree(PW)),
                [RepairAction(:monodromy_extend, "Run additional projected monodromy loops to recover missing image points", (;))]
            )
        )
    elseif PW.trace_status === :untested && PW.image_dim > 0
        push!(
            findings, AuditFinding(
                :pseudo_trace_untested, :warning, nothing, :projected_trace,
                PW.image_dim, 1, Int[], PathReplayHandle[],
                (; degree = degree(PW)),
                [RepairAction(:run_trace, "Run projected_trace_test(PW)", (;))]
            )
        )
    end

    distinct_status = !isnothing(PW.image_boxes) ? :certified : :numerical
    ev_level = if any(f -> f.severity === :error, findings)
        :partial
    elseif distinct_status === :certified &&
            PW.trace_status in (:heuristic_complete, :not_applicable) &&
            eq_status in (:certified, :dd_confirmed)
        :high
    else
        :moderate
    end
    card = EvidenceCard(
        1, 1, PW.image_dim, degree(PW), eq_status, worst_dd,
        distinct_status, PW.lift_mode === :single_per_image ? :monodromy : :specialization,
        0, PW.trace_status, PW.trace_error, PW.fiber_degree, ev_level, Symbol[]
    )

    status = if any(f -> f.severity === :error, findings)
        :loss
    elseif any(f -> f.severity === :warning, findings)
        :needs_resolution
    else
        :clean
    end
    return AuditReport(status, ev_level, accounting, findings, [card], handles)
end

function audit(
        PD::ProjectedDecomposition;
        threading::Bool = true, workers::Int = default_workers(threading), dd_tol::Real = 1.0e-10
    )
    accounting = Pair{Int, PathAccounting}[]
    findings = AuditFinding[]
    cards = EvidenceCard[]
    handles = PathReplayHandle[]
    for (idx, PW) in enumerate(PD.components)
        r = audit(PW; workers, dd_tol)
        for (k, a) in r.accounting
            push!(accounting, (1000 * idx + k) => a)
        end
        for f in r.findings
            push!(
                findings, AuditFinding(
                    f.kind, f.severity, f.stage_id, f.stage,
                    f.dimension, idx, f.path_indices, f.handles, f.details, f.actions
                )
            )
        end
        for c in r.cards
            push!(
                cards, EvidenceCard(
                    idx, idx, c.dimension, c.degree, c.equations,
                    c.worst_dd_residual, c.distinctness, c.merges, c.merge_loop_count,
                    c.trace_status, c.trace_error, c.multiplicity, c.evidence_level, c.cross_checks
                )
            )
        end
        append!(handles, r.handles)
    end
    status = if any(f -> f.severity === :error, findings)
        :loss
    elseif any(f -> f.severity === :warning, findings)
        :needs_resolution
    else
        :clean
    end
    ev = isempty(cards) ? :high :
        all(c -> c.evidence_level === :high, cards) ? :high :
        any(c -> c.evidence_level === :partial, cards) ? :partial : :moderate
    return AuditReport(status, ev, accounting, findings, cards, handles)
end

"""
    cross_check(PW::PseudoWitnessSet; options...)

Performs further tests for the pseudo-witness set `PW`. Returns a vector of [`CrossCheckResult`](@ref)s.

### Options

* `checks = :auto`: the tests. By default, these are all tests in the following list except for the last one.
  - `:projected_trace`: repeat the [`projected_trace_test`](@ref).
  - `:fiber_trace`: repeat the [`fiber_trace_test`](@ref), if it is applicable.
  - `:fresh_image_slice`: move the image points to a new random linear subspace and check whether they are still distinct.
  - `:overdetermined_dd`: check in double-double arithmetic whether all preimages satisfy the original equations.
  - `:monodromy_vs_specialization`: compute the degree of the image again by monodromy, starting from one point.
* `tol = 1e-8`: the tolerance for the tests.
* `seed = 0`: the random seed.
* `threading = true`: enable multi-threading.
"""
Base.@nospecializeinfer function cross_check(
        PW::PseudoWitnessSet;
        @nospecialize(checks = :auto), seed::Integer = 0,
        threading::Bool = true, workers::Int = default_workers(threading),
        tol::Real = 1.0e-8, trace_orientations::Int = 3
    )
    requested = if checks === :auto
        Symbol[:projected_trace, :fiber_trace, :fresh_image_slice, :overdetermined_dd]
    elseif checks isa Symbol
        Symbol[checks]
    else
        Symbol[checks...]
    end
    _cross_check_pw_impl(PW, requested, UInt64(seed), workers, Float64(tol), trace_orientations)
end

Base.@nospecializeinfer @noinline function _cross_check_pw_impl(
        PW::PseudoWitnessSet,
        requested::Vector{Symbol}, seed::UInt64, workers::Int, tol::Float64,
        trace_orientations::Int
    )
    rng = Random.Xoshiro(seed)
    results = CrossCheckResult[]

    for kind in requested
        if kind === :projected_trace
            if PW.image_dim == 0
                push!(
                    results, CrossCheckResult(
                        kind, 0, true, :skipped,
                        "0-dimensional image (trace not applicable)", (;), 0
                    )
                )
            else
                tr = projected_trace_test(
                    PW; orientations = trace_orientations,
                    seed = rand(rng, UInt64), workers, tol
                )
                ok = tr.status === :heuristic_complete
                push!(
                    results, CrossCheckResult(
                        kind, PW.image_dim, ok,
                        ok ? :ok : :contradiction,
                        ok ? "DD projected trace passed across $(tr.orientations) directions (err=$(round(tr.error; sigdigits = 3)))" :
                            "DD projected trace FAILED (err=$(tr.error))",
                        (; tr.error, tr.errors, tr.orientations), tr.tracked_paths
                    )
                )
            end
        elseif kind === :fiber_trace
            if PW.fiber_dim == 0 || PW.lift_mode !== :all_lifts
                push!(
                    results, CrossCheckResult(
                        kind, PW.image_dim, true, :skipped,
                        "fiber trace skipped (fiber_dim=$(PW.fiber_dim), mode=$(PW.lift_mode))", (;), 0
                    )
                )
            else
                ft = fiber_trace_test(PW; orientations = 2, seed = rand(rng, UInt64), workers, tol)
                ok = ft.status === :heuristic_complete
                push!(
                    results, CrossCheckResult(
                        kind, PW.image_dim, ok,
                        ok ? :ok : :contradiction,
                        ok ? "DD fiber trace passed on $(ft.tested_fibers) fibers (err=$(round(ft.error; sigdigits = 3)))" :
                            "DD fiber trace FAILED (err=$(ft.error))",
                        (; ft.error, ft.fiber_errors, ft.tested_fibers), ft.tracked_paths
                    )
                )
            end
        elseif kind === :fresh_image_slice
            if PW.image_dim == 0 || isempty(PW.images)
                push!(
                    results, CrossCheckResult(
                        kind, PW.image_dim, true, :skipped,
                        "0-dimensional or empty image", (;), 0
                    )
                )
            else
                reps = _representative_lifts(PW)
                d = PW.image_dim
                m = target_dim(PW)
                S_param, _, _ = _build_projected_param_system(
                    PW.support, PW.map,
                    PW.source_dim, PW.fiber_slice, d, rng
                )
                F_param = InterpretedSystem(S_param)
                p0 = HCCore.subspace_to_params(PW.image_slice)
                img_scale = max(1.0, maximum(y -> LinearAlgebra.norm(y, Inf), PW.images))
                L_new = HCCore.sample_scaled_subspace(m, d, img_scale, rng)
                p1 = HCCore.subspace_to_params(L_new)
                R = solve(
                    ParameterHomotopy(F_param, p0, p1), reps;
                    targets = :regular, certify = :none, verify = :all,
                    workers, progress = nothing
                )
                moved = _Point[r.x for r in R.records if is_nonsingular(r) && r.reverse ∉ (:mismatch, :failed)]
                S_new = specialize_parameters(S_param, p1)
                C_new = isempty(moved) ? CertificationResult(SolutionCertificate[], Int[], Tuple{Int, Int}[]) :
                    certify(S_new, moved; workers)
                keep_ids, _, _ = _dedup_certified_indices(C_new)
                ref_new = Certification.refine_dd_batch(F_param, moved[keep_ids], ComplexDF64.(p1), workers)
                new_certs = [C_new.certificates[j] for j in keep_ids]
                imgs_new, _, _, _, boxes_ok, ambig, _ =
                    _group_projected_points(PW.map, moved[keep_ids], ref_new, trues(length(keep_ids)), new_certs; tol)
                ok = length(imgs_new) == degree(PW) && boxes_ok && !ambig
                push!(
                    results, CrossCheckResult(
                        kind, PW.image_dim, ok,
                        ok ? :ok : :inconclusive,
                        ok ? "fresh image slice certified $(length(imgs_new))/$(degree(PW)) distinct images" :
                            "fresh image slice retained $(length(imgs_new))/$(degree(PW)) distinct images (boxes_ok=$boxes_ok)",
                        (; retained = length(imgs_new), expected = degree(PW), boxes_disjoint = boxes_ok),
                        length(reps)
                    )
                )
            end
        elseif kind === :overdetermined_dd
            all_lifts = _all_lifts_flat(PW)
            if isempty(expressions(PW.system)) || isempty(all_lifts)
                push!(
                    results, CrossCheckResult(
                        kind, PW.image_dim, true, :skipped,
                        "no source equations to check", (;), 0
                    )
                )
            else
                sys_spec = Certification.row_scale_spec(PW.system)
                S_full = _build_upstairs_sliced_system(PW.support, PW.map, PW.image_slice, PW.fiber_slice)
                ref = _refine_dd_system(InterpretedSystem(S_full), all_lifts; workers)
                worst = maximum(k -> Certification.dd_scaled_residual(sys_spec, ref.points[k]), eachindex(all_lifts))
                ok = isfinite(worst) && worst <= 1.0e-12
                push!(
                    results, CrossCheckResult(
                        kind, PW.image_dim, ok,
                        ok ? :ok : :contradiction,
                        ok ? "all $(length(all_lifts)) lifts confirmed in DD on full system (worst=$(round(worst; sigdigits = 3)))" :
                            "full-system DD residual exceeded tolerance (worst=$worst)",
                        (; worst_dd_residual = worst, n_lifts = length(all_lifts)), 0
                    )
                )
            end
        elseif kind === :monodromy_vs_specialization
            if PW.image_dim == 0 || isempty(PW.lifts)
                push!(
                    results, CrossCheckResult(
                        kind, PW.image_dim, true, :skipped,
                        "0-dimensional or empty image", (;), 0
                    )
                )
            else
                x_seed = first(PW.lifts[1])
                pw_m = _monodromy_pseudo_witness(
                    PW.system, PW.support, PW.map, [x_seed];
                    expected_source_dim = PW.source_dim, seed = rand(rng, UInt64),
                    workers, do_trace = true, trace_orientations = 2, trace_tol = tol, tol
                )
                extra = sum(
                    r -> get(r, :tracked_paths, 0) +
                        (haskey(r, :trace) ? get(r.trace, :tracked_paths, 0) : 0), pw_m.reports; init = 0
                )
                if pw_m.trace_status === :heuristic_complete && degree(pw_m) == degree(PW)
                    push!(
                        results, CrossCheckResult(
                            kind, PW.image_dim, true, :ok,
                            "independent monodromy confirmed degree $(degree(pw_m)) == $(degree(PW))",
                            (; monodromy_degree = degree(pw_m), expected_degree = degree(PW)), extra
                        )
                    )
                elseif degree(pw_m) > degree(PW)
                    push!(
                        results, CrossCheckResult(
                            kind, PW.image_dim, false, :contradiction,
                            "independent monodromy found MORE image points ($(degree(pw_m)) > $(degree(PW)))!",
                            (; monodromy_degree = degree(pw_m), expected_degree = degree(PW)), extra
                        )
                    )
                else
                    push!(
                        results, CrossCheckResult(
                            kind, PW.image_dim, false, :inconclusive,
                            "independent monodromy found $(degree(pw_m)) vs $(degree(PW)) (trace=$(pw_m.trace_status))",
                            (;
                                monodromy_degree = degree(pw_m), expected_degree = degree(PW),
                                trace_status = pw_m.trace_status,
                            ), extra
                        )
                    )
                end
            end
        else
            throw(ArgumentError("unknown cross_check kind :$kind"))
        end
    end
    results
end

"""
    verify_pseudo_witness(PW::PseudoWitnessSet; options...)

Checks the pseudo-witness set `PW` with [`audit`](@ref) and [`cross_check`](@ref). Returns a [`PseudoVerificationReport`](@ref).

### Options

* `level = :standard`: determines which tests are performed. Possible values are
  - `:standard`: the tests `:projected_trace` and `:overdetermined_dd`.
  - `:thorough`: also the tests `:fiber_trace` and `:fresh_image_slice`.
  - `:paranoid`: also the test `:monodromy_vs_specialization`.
* `tol = 1e-8`: the tolerance for the tests.
* `seed = 0`: the random seed.
* `threading = true`: enable multi-threading.
"""
Base.@nospecializeinfer function verify_pseudo_witness(
        PW::PseudoWitnessSet;
        level::Symbol = :standard, seed::Integer = 0,
        threading::Bool = true, workers::Int = default_workers(threading), tol::Real = 1.0e-8
    )
    _verify_pseudo_witness_impl(PW, level, UInt64(seed), workers, Float64(tol))
end

Base.@nospecializeinfer @noinline function _verify_pseudo_witness_impl(
        PW::PseudoWitnessSet,
        level::Symbol, seed::UInt64, workers::Int, tol::Float64
    )
    checks = if level === :standard
        [:projected_trace, :overdetermined_dd]
    elseif level === :thorough
        [:projected_trace, :fiber_trace, :fresh_image_slice, :overdetermined_dd]
    elseif level === :paranoid
        [:projected_trace, :fiber_trace, :fresh_image_slice, :overdetermined_dd, :monodromy_vs_specialization]
    else
        throw(ArgumentError("unknown verification level :$level (expected :standard, :thorough, or :paranoid)"))
    end
    aud = audit(PW; workers)
    ccs = cross_check(PW; checks, seed, workers, tol)
    extra = sum(c -> c.extra_paths, ccs; init = 0)
    has_contra = any(c -> c.severity === :contradiction, ccs)
    has_inconc = any(c -> c.severity === :inconclusive, ccs)
    status = if has_contra
        :contradiction
    elseif aud.status === :clean && !has_inconc
        :verified
    else
        :needs_resolution
    end
    PseudoVerificationReport(status, aud.evidence_level, level, PW, aud, ccs, extra)
end

##########################################################################
## 10. Native `TerminalProgress` Rendering for `:pseudo_witness` Mode
##########################################################################

function _fmt_sci(x::Float64)
    (!isfinite(x) || x == 0.0) && return string(x)
    e = floor(Int, log10(abs(x)))
    m = round(x / exp10(e); digits = 1)
    if abs(m) >= 10.0
        m /= 10.0
        e += 1
    end
    return "$(m)e$(e)"
end

function _finish_pseudo_witness_progress(PW::PseudoWitnessSet)
    tr_str = PW.trace_status === :heuristic_complete ? "passed (numerical)" :
        PW.trace_status === :untested ? "not run" : Progress.label(PW.trace_status)
    if PW.trace_status in (:heuristic_complete, :failed) && isfinite(PW.trace_error)
        tr_str *= "   error $(_fmt_sci(PW.trace_error))"
    end
    C = _witness_certificates(PW)
    Progress.emit(
        :finish; degree = degree(PW), image_dim = image_dim(PW),
        fiber_dim = fiber_dim(PW), trace_status = PW.trace_status,
        trace_error = PW.trace_error, trace_label = "Trace test: " * tr_str,
        certified_lifts = isnothing(C) ? nothing : ncertified(C),
        lift_count = isnothing(C) ? nothing : length(certificates(C)),
        square_subsystem = !isnothing(PW.square),
        coverage = PW.coverage
    )
    return PW
end

function _update_pseudo_witness_panel!(p::Progress.Panel, e, width::Int)
    k = e.kind
    if k === :pw_monodromy
        if p.stage != "finding projected points"
            p.stage = "finding projected points"
            p.phase_start = e.elapsed
            p.phase_paths = 0
        end
        best_n = max(e.n0, e.n1)
        p.layer = "Projected points   $best_n   (L₀: $(e.n0), L₁: $(e.n1))"
        p.activity = "Edge $(e.loops)   no growth $(e.stagnant)/$(e.limit)   " *
            Progress.quantity(e.paths, "path")
        p.detail = e.attempt > 1 ? "Attempt $(e.attempt)" : ""
        p.preview = Progress.throughput(e.paths - p.phase_paths, e.elapsed - p.phase_start, "paths")
        return "Edge $(e.loops)   $(best_n) pts   $(e.paths) paths   no growth $(e.stagnant)/$(e.limit)"
    elseif k === :pw_stage
        p.stage = e.stage === :certify ? "certifying" : "projected trace test"
        p.activity = "$(Progress.label(e.stage))   " * Progress.quantity(e.count, "point")
        p.detail = Progress.quantity(e.paths, "total path")
        p.preview = ""
        return p.activity
    elseif k === :finish
        p.stage = "done"
        p.layer = p.activity = p.detail = p.preview = ""
        p.warning = e.coverage === :partial || e.trace_status in (:failed, :untested)
        empty!(p.completed)
        push!(p.completed, "Image dimension: $(e.image_dim)   Fiber dimension: $(e.fiber_dim)")
        push!(p.completed, "Degree found: $(e.degree)" * (e.coverage === :partial ? " (partial)" : ""))
        if !isnothing(e.certified_lifts)
            scope = e.square_subsystem ? " (square subsystem)" : ""
            push!(p.completed, "Certified lifts$scope: $(e.certified_lifts) of $(e.lift_count)")
        end
        p.summary = e.trace_label
        return join([p.completed; p.summary], "   ")
    end
    return ""
end

struct _PseudoWitnessProgress <: Progress.Mode end
Progress.register_mode!(:pseudo_witness, _PseudoWitnessProgress())

function Progress.start_event(::_PseudoWitnessProgress, mode::Symbol, method::Symbol, F, seed)
    return Progress.emit(
        :start; mode, method, source_dim = F.source_dim, target_dim = F.target_dim,
        workers = F.workers, seed
    )
end
Progress.finish(::_PseudoWitnessProgress, ::Symbol, D) = _finish_pseudo_witness_progress(D)
Progress.on_start!(::_PseudoWitnessProgress, p, e) = (p.stage = "preparing"; nothing)
Progress.stage(::_PseudoWitnessProgress, p) = p.finished ? "done" : p.stage
Progress.update_panel!(::_PseudoWitnessProgress, p, e, width::Int) = _update_pseudo_witness_panel!(p, e, width)

"""
    ImageDimension

The result of [`image_dimension`](@ref). The fields are `source_dim`, `image_dim` and `fiber_dim`, the vectors `source_dims`, `image_dims` and `fiber_dims`
with the dimensions at every point, `consistent` and `consistent_image` (whether these are the same at all points), `non_reduced` and `min_gap` (the smallest gap between singular values).
"""
@named_result ImageDimension
export ImageDimension

Base.show(io::IO, I::ImageDimension) = print(
    io, "ImageDimension(source ", I.source_dim,
    ", image ", I.image_dim, ", fiber ", I.fiber_dim, ")"
)

function Base.show(io::IO, ::MIME"text/plain", I::ImageDimension)
    return Printing.block(io) do io
        println(io, "ImageDimension:")
        println(io, " • source dimension → ", I.source_dim)
        println(io, " • image dimension → ", I.image_dim)
        println(io, " • fiber dimension → ", I.fiber_dim)
        println(io, " • points → ", length(I.image_dims))
        line = " • consistent → " * string(I.consistent)
        I.consistent ? println(io, line) : Printing.warnln(
                io, line *
                " (image dimensions " * Printing.short_list(unique(I.image_dims)) * ")"
            )
        I.non_reduced && Printing.warnln(io, " • non-reduced: the tangent space exceeds the expected dimension")
        print(io, " • smallest singular value gap → ", Printing.num(I.min_gap))
    end
end

"""
    TraceTestResult

The result of [`projected_trace_test`](@ref), [`fiber_trace_test`](@ref) and
[`multiprojective_trace_test`](@ref). The field `test` is the name of the test. The `status` is `:heuristic_complete` if the test was passed,
`:failed` if not, and `:not_applicable` if there is nothing to test. The other fields depend on the test, e.g. `error`, `errors`,
`fiber_errors`, `pair_results`, `orientations` and `tracked_paths`.
"""
@named_result TraceTestResult
export TraceTestResult

_trace_error(T::TraceTestResult) = get(T, :error, get(T, :max_error, NaN))

Base.show(io::IO, T::TraceTestResult) = print(
    io, "TraceTestResult(:", T.status,
    ", error = ", Printing.num(_trace_error(T)), ")"
)

function Base.show(io::IO, ::MIME"text/plain", T::TraceTestResult)
    return Printing.block(io) do io
        println(io, uppercasefirst(string(T.test)), " trace test:")
        status = " • status → " * string(T.status)
        T.status in (:failed,) ? Printing.warnln(io, status) : println(io, status)
        println(io, " • error → ", Printing.num(_trace_error(T)))
        for (k, label) in ((:errors, "error per orientation"), (:fiber_errors, "error per fiber"))
            haskey(T, k) && !isempty(T[k]) &&
                println(io, " • ", label, " → ", Printing.short_list(Printing.num.(T[k])))
        end
        haskey(T, :orientations) && println(io, " • orientations → ", T.orientations)
        haskey(T, :tested_fibers) && println(io, " • tested fibers → ", T.tested_fibers)
        haskey(T, :log_concave) && println(io, " • log-concave multidegree → ", T.log_concave)
        if haskey(T, :pair_results) && !isempty(T.pair_results)
            println(io, " • pairs of multidegree entries:")
            rows = [
                [string(r.pair), r.passed ? "✓" : "✗", Printing.num(r.error)]
                    for r in T.pair_results
            ]
            Printing.box_table(io, ["pair", "passed", "error"], rows)
            println(io)
        end
        haskey(T, :reason) && !isnothing(T.reason) && println(io, " • reason → ", T.reason)
        print(io, " • tracked paths → ", T.tracked_paths)
    end
end
