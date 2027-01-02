"""
    factorization_workspace(tag, H, default)

Construct a [`FactorizationWorkspace`](@ref) for tracking paths of the homotopy `H`. Define this method for your own type of `tag` in order to use a custom factorization of the Jacobian.
Here, `default` is the solver that is used by default for `H`. The method is called once for each [`Tracker`](@ref). It can also return `nothing`, and then `default` is used. This is only available for square systems.
"""
function factorization_workspace end

"""
    FactorizationWorkspace(tag, default, factors, data = nothing)

A data structure for a custom factorization of the Jacobian. Here, `default` is the default solver, `factors` is the custom factorization, and `data` can be used to store additional data.
The method [`factorize_jacobian!`](@ref) has to be defined for `FactorizationWorkspace{MyTag}`, where `MyTag` is the type of `tag`.
Note that every tracker needs its own workspace.
"""
mutable struct FactorizationWorkspace{Tag, F, D}
    const tag::Tag
    const default::SolverLU
    factors::F
    const data::D
    use_default::Bool
end
FactorizationWorkspace(tag, default, factors, data = nothing) =
    FactorizationWorkspace(tag, default, factors, data, false)

"""
    factorize_jacobian!(workspace, J)

Compute the factorization of the Jacobian `J`, which is a `Matrix{ComplexF64}` and must not be changed. Returns factors of the
same type as `workspace.factors`, or `nothing` if the default solver should be used
for this matrix. See `docs/factorizations.md` for the functions that the factors have to support.
"""
factorize_jacobian!(w::FactorizationWorkspace, J) = factorize!(w.factors, J)

struct _DenseLUOnly end

_tracker_factorization(H, m, n, ::Nothing) = homotopy_lu(H, m, n)
_tracker_factorization(H, m, n, ::_DenseLUOnly) =
    m > n ? SolverLU(SplitQR(m, n)) : SolverLU(SplitLU(n))

function _tracker_factorization(H, m, n, tag)
    default = homotopy_lu(H, m, n)
    # Rectangular tracking needs the orthogonal residual from the QR solver.
    m == n || return default
    # Some precompiled solve methods see only an abstract TrackerOptions.
    # Keep them independent of the set of extension methods. This lookup runs
    # once at construction. The tracker stores the concrete workspace type.
    w = @cold factorization_workspace(tag, H, default)
    w === nothing && return default
    return w::FactorizationWorkspace{typeof(tag)}
end

Base.size(w::FactorizationWorkspace) = size(w.default)
@inline LinearAlgebra.issuccess(w::FactorizationWorkspace) =
    w.use_default ? LinearAlgebra.issuccess(w.default) : LinearAlgebra.issuccess(w.factors)

@inline function factorize!(w::FactorizationWorkspace, J::Matrix{ComplexF64})
    factors = factorize_jacobian!(w, J)
    if factors !== nothing && size(factors) != size(J)
        throw(DimensionMismatch("custom factorization has size $(size(factors)), expected $(size(J))"))
    end
    w.use_default = factors === nothing || !LinearAlgebra.issuccess(factors)
    if w.use_default
        factorize!(w.default, J)
    else
        w.factors = factors
    end
    return w
end

@inline function LinearAlgebra.ldiv!(x::AbstractVector{<:Complex}, w::FactorizationWorkspace, b::AbstractVector)
    w.use_default && return LinearAlgebra.ldiv!(x, w.default, b)
    return LinearAlgebra.ldiv!(x, w.factors, b)
end

function ldiv_adjoint!(x::AbstractVector{<:Complex}, w::FactorizationWorkspace, b::AbstractVector)
    w.use_default && return ldiv_adjoint!(x, w.default, b)
    F = w.factors
    return if applicable(ldiv_adjoint!, x, F, b)
        ldiv_adjoint!(x, F, b)
    else
        LinearAlgebra.ldiv!(x, adjoint(F), b)
    end
end
