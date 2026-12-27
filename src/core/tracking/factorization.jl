"""
    factorization_workspace(tag, H, default)

Construct a private Jacobian workspace for one square tracker. Define this
method for your tag type. Return a [`FactorizationWorkspace`](@ref) or
`nothing` to keep the standard solver for this homotopy.
"""
function factorization_workspace end

"""
    FactorizationWorkspace(tag, default, factors, data = nothing)

Store the tag, standard solver, custom factors and optional scratch data.
Define [`factorize_jacobian!`](@ref) for `FactorizationWorkspace{MyTag}`.
Keep mutable data private to this tracker.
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

Factor the read-only `Matrix{ComplexF64}` Jacobian. Return factors of the
same type as `workspace.factors`, or `nothing` to use the standard solver
for this matrix. See `docs/factorizations.md` for the solve interface.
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
