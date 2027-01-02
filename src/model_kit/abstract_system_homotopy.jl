export AbstractSystem, AbstractHomotopy, jacobian, is_real

"""
    AbstractSystem

An abstract type representing a polynomial system ``F(x, p)`` where ``x`` are variables
and ``p`` are possible parameters.
"""
abstract type AbstractSystem end

# Base.size(F::AbstractSystem)
Base.size(F::AbstractSystem, i::Integer) = size(F)[i]
Base.length(F::AbstractSystem) = size(F, 1)

"""
    parameters(F::AbstractSystem)

Returns the parameters of the given system `F`.
"""
parameters(F::AbstractSystem) = Variable[]

"""
    variable_groups(F::AbstractSystem)

Returns the variable groups of the given system `F`.
"""
variable_groups(::AbstractSystem) = nothing

"""
    nvariables(F::AbstractSystem)

Returns the number of variables of the given system `F`.
"""
nvariables(F::AbstractSystem) = size(F, 2)

"""
    nparameters(F::AbstractSystem)

Returns the number of parameters of the given system `F`.
"""
nparameters(F::AbstractSystem) = length(parameters(F))

"""
    System(F::AbstractSystem)

Construct a (symbolic) [`System`](@ref) from `F`.
"""
function System(F::AbstractSystem)
    x, p = variables(F), parameters(F)
    return System(F(x, p), x, p, variable_groups(F))
end

(F::AbstractSystem)(x, p = nothing) = evaluate(F, x, p)

"""
    evaluate(F::AbstractSystem, x, p = nothing)

Evaluates the system `F` at `(x, p)`.
"""
function evaluate(F::AbstractSystem, x, p = nothing)
    u = Vector{Any}(undef, size(F, 1))
    evaluate!(u, F, x, p)
    return to_smallest_eltype(u)
end

@inline taylor!(
    u, Order::Val{K}, F, x, p,
    incremental::Bool, assign_highest_order_only::Bool
) where {K} = taylor!(u, Order, F, x, p; incremental, assign_highest_order_only)

"""
    jacobian(F::AbstractSystem, x, p = nothing)

Evaluates the Jacobian of the system `F` at `(x, p)`.
"""
function jacobian(F::AbstractSystem, x, p = nothing)
    u = Vector{Any}(undef, size(F, 1))
    U = Matrix{Any}(undef, size(F))
    evaluate_and_jacobian!(u, U, F, x, p)
    return to_smallest_eltype(U)
end

"""
    is_real(F::AbstractSystem)

Checks whether `F(ℝⁿ) ⊂ ℝᵐ`, where `(m,n) = size(F)`.
This is an algorithm that works with probability one:
It randomly samples `x ∈ ℝⁿ` and checks if `F(x) ∈ ℝᵐ`.
"""
function is_real(F::T) where {T <: AbstractSystem}
    x = randn(Float64, size(F, 2))
    u = F(x)
    return all(ui -> imag(ui) == 0, u)
end
function is_real(F::System)
    x = randn(Float64, nvariables(F))
    u = isempty(F.parameters) ? F(x) : F(x, randn(Float64, nparameters(F)))
    return all(ui -> imag(ui) == 0, u)
end


##############
## Homotopy ##
##############

"""
    AbstractHomotopy

An abstract type representing a homotopy ``H(x, t)`` where ``x`` are variables
and ``t`` is space / time.
"""
abstract type AbstractHomotopy end

Base.size(H::AbstractHomotopy, i::Integer) = i == 1 ? first(size(H)) : last(size(H))
Base.length(H::AbstractHomotopy) = size(H, 1)
nvariables(F::AbstractHomotopy) = size(F, 2)

(H::AbstractHomotopy)(x, t, p = nothing) = evaluate(H, x, t, p)
function evaluate(H::AbstractHomotopy, x, t, p = nothing)
    U = Vector{Any}(undef, first(size(H)))
    return to_smallest_eltype(evaluate!(U, H, x, t, p))
end

function jacobian(H::AbstractHomotopy, x, t, p = nothing)
    n, m = size(H)
    u = Vector{Any}(undef, size(H, 1))
    U = Matrix{Any}(undef, size(H))
    evaluate_and_jacobian!(u, U, H, x, t, p)
    return to_smallest_eltype(U)
end
