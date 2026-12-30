export LinearSubspace, ExtrinsicDescription, IntrinsicDescription,
    Coordinates, Intrinsic, Extrinsic,
    dim, codim, ambient_dim, is_linear, extrinsic, intrinsic, coord_change,
    rand_subspace, translate, geodesic_distance, geodesic,
    intrinsic_subspace, ×
using LinearAlgebra: ×

##########################################################################
## First-Class `LinearSubspace`, Stiefel Frames & `atan`-Stabilized
## Grassmannian Geodesics (Lim–Wong–Ye 2019, Corollary 4.3)
##########################################################################

"""
    Coordinates

The coordinates of a point on a linear subspace, either [`Intrinsic`](@ref) or
[`Extrinsic`](@ref).
"""
abstract type Coordinates end
"""
    Intrinsic <: Coordinates

The coordinates `v` of the point `x = u0 + Y v`. See also [`Extrinsic`](@ref).
"""
struct Intrinsic <: Coordinates end
"""
    Extrinsic <: Coordinates

The coordinates `x` of a point in the ambient space. See also [`Intrinsic`](@ref).
"""
struct Extrinsic <: Coordinates end

"""
    ExtrinsicDescription{T}

Orthonormal extrinsic representation `{x ∈ ℂⁿ : A x = b}` of an affine subspace with
`A ∈ T^(c × n)`, `A Aᴴ = I_c`, and `b ∈ T^c`. Iterates as `(A, b)`.
"""
struct ExtrinsicDescription{T <: Union{Float64, ComplexF64}}
    A::Matrix{T}
    b::Vector{T}
end
Base.length(::ExtrinsicDescription) = 2
Base.iterate(d::ExtrinsicDescription, s::Int = 1) =
    s == 1 ? (d.A, 2) : s == 2 ? (d.b, 3) : nothing
Base.getindex(d::ExtrinsicDescription, i::Int) =
    i == 1 ? d.A : i == 2 ? d.b : throw(BoundsError(d, i))

"""
    IntrinsicDescription{T}

Orthonormal intrinsic representation `{u0 + Y v : v ∈ ℂᵏ}` of an affine subspace with
`Y ∈ T^(n × k)`, `Yᴴ Y = I_k`, and minimum-norm offset `u0 ∈ T^n` (`Yᴴ u0 = 0`).
Iterates as `(Y, u0)`.
"""
struct IntrinsicDescription{T <: Union{Float64, ComplexF64}}
    Y::Matrix{T}
    u0::Vector{T}
end
Base.length(::IntrinsicDescription) = 2
Base.iterate(d::IntrinsicDescription, s::Int = 1) =
    s == 1 ? (d.Y, 2) : s == 2 ? (d.u0, 3) : nothing
Base.getindex(d::IntrinsicDescription, i::Int) =
    i == 1 ? d.Y : i == 2 ? d.u0 : throw(BoundsError(d, i))

# Orthonormal projective Stiefel frame Y_proj ∈ St(k+1, n+1) spanning colspan([Y u0; 0 1]).
# Because Yᴴ Y = I_k and Yᴴ u0 = 0, the columns of [Y u0; 0 1] are already orthogonal.
function _make_projective_frame(Y::Matrix{T}, u0::Vector{T}) where {T <: Union{Float64, ComplexF64}}
    n, k = size(Y)
    Yp = zeros(T, n + 1, k + 1)
    @inbounds for j in 1:k, i in 1:n
        Yp[i, j] = Y[i, j]
    end
    ν = hypot(one(Float64), LinearAlgebra.norm(u0))
    inv_ν = inv(ν)
    @inbounds for i in 1:n
        Yp[i, k + 1] = u0[i] * inv_ν
    end
    @inbounds Yp[n + 1, k + 1] = T(inv_ν)
    return Yp
end

"""
    LinearSubspace{T}

First-class affine linear subspace `L ⊂ ℂⁿ` of dimension `k = n - c` and codimension `c`,
holding orthonormal extrinsic equations (`A x = b`, `A Aᴴ = I_c`), orthonormal intrinsic
parametrization (`x = u0 + Y v`, `Yᴴ Y = I_k`, `Yᴴ u0 = 0`), and the projective Stiefel
frame `Y_proj ∈ St(k+1, n+1)` for `colspan([Y u0; 0 1])`.

Fields `L.A`, `L.b`, `L.Y`, `L.u0` are directly accessible, and `extrinsic(L)` /
`intrinsic(L)` return [`ExtrinsicDescription`](@ref) / [`IntrinsicDescription`](@ref).

    LinearSubspace(A, b = zeros(size(A, 1)))

Construct the subspace `{x | A x = b}`. The rows of `A` must be linearly independent.

```julia-repl
julia> L = LinearSubspace([1 0 3; 2 1 3], [5, -2])
LinearSubspace{Float64}(dim=1, codim=2, ambient=3)

julia> dim(L), codim(L), ambient_dim(L)
(1, 2, 3)

julia> x = coord_change(L, Intrinsic, Extrinsic, [0.5]);

julia> [1 0 3; 2 1 3] * x ≈ [5, -2]
true
```

Use [`×`](@ref LinearAlgebra.cross) for the product of two subspaces and [`intersect`](@ref) for their
intersection.
"""
struct LinearSubspace{T <: Union{Float64, ComplexF64}}
    extrinsic::ExtrinsicDescription{T}
    intrinsic::IntrinsicDescription{T}
    Y_proj::Matrix{T}
end

function Base.getproperty(L::LinearSubspace, s::Symbol)
    if s === :A
        return getfield(L, :extrinsic).A
    elseif s === :b
        return getfield(L, :extrinsic).b
    elseif s === :Y
        return getfield(L, :intrinsic).Y
    elseif s === :u0
        return getfield(L, :intrinsic).u0
    else
        return getfield(L, s)
    end
end

@noinline function _upper_tri_cond1_ok(R::Matrix{T}) where {T <: Union{Float64, ComplexF64}}
    c = size(R, 1)
    anorm = 0.0
    @inbounds for j in 1:c
        col = 0.0
        for i in 1:j
            col += abs(R[i, j])
        end
        col > anorm && (anorm = col)
    end
    (anorm > 0.0 && isfinite(anorm)) || return false
    # Solve R * v = x and R' * y = sign(v) (Hager-Higham 1-norm condition estimate)
    x = fill(T(1 / c), c)
    v = Vector{T}(undef, c)
    ξ = Vector{T}(undef, c)
    _solve_upper_inplace!(v, R, x)
    all(isfinite, v) || return false
    est = sum(abs, v)
    for _ in 1:4
        @inbounds for i in 1:c
            a = abs(v[i])
            ξ[i] = a > 0 ? v[i] / a : one(T)
        end
        _solve_adjoint_upper_inplace!(x, R, ξ)
        all(isfinite, x) || return false
        jmax = 1
        xmax = abs(x[1])
        @inbounds for i in 2:c
            a = abs(x[i])
            if a > xmax
                xmax = a
                jmax = i
            end
        end
        fill!(x, zero(T))
        x[jmax] = one(T)
        _solve_upper_inplace!(v, R, x)
        all(isfinite, v) || return false
        est_new = sum(abs, v)
        est_new <= est && break
        est = est_new
    end
    return anorm * est < 1.0e13
end

function _solve_upper_inplace!(v::Vector{T}, R::Matrix{T}, b::Vector{T}) where {T}
    c = size(R, 1)
    @inbounds for i in c:-1:1
        s = b[i]
        for j in (i + 1):c
            s -= R[i, j] * v[j]
        end
        v[i] = s / R[i, i]
    end
    return v
end

function _solve_adjoint_upper_inplace!(v::Vector{T}, R::Matrix{T}, b::Vector{T}) where {T}
    c = size(R, 1)
    @inbounds for i in 1:c
        s = b[i]
        for j in 1:(i - 1)
            s -= conj(R[j, i]) * v[j]
        end
        v[i] = s / conj(R[i, i])
    end
    return v
end

@noinline function _subspace_svd_rank_ok(Ac::Matrix{T})::Bool where {T}
    sv = LinearAlgebra.svdvals(Ac)
    return !isempty(sv) && isfinite(sv[1]) && sv[1] > 0.0 && sv[end] > 1.0e-13 * sv[1]
end

function LinearSubspace(A::AbstractMatrix{<:Number}, b::AbstractVector{<:Number})
    c, n = size(A)
    length(b) == c || throw(
        DimensionMismatch(
            "expected b of length $c matching rows of A, got $(length(b))"
        )
    )
    (0 <= c <= n) || throw(
        ArgumentError(
            "codimension c = $c must satisfy 0 <= c <= n = $n"
        )
    )
    T = (eltype(A) <: Real && eltype(b) <: Real) ? Float64 : ComplexF64
    if c == 0
        A_orth = zeros(T, 0, n)
        b_orth = zeros(T, 0)
        Y = Matrix{T}(LinearAlgebra.I, n, n)
        u0 = zeros(T, n)
        return LinearSubspace{T}(
            ExtrinsicDescription{T}(A_orth, b_orth),
            IntrinsicDescription{T}(Y, u0),
            _make_projective_frame(Y, u0),
        )
    end
    Ac = Matrix{T}(A)
    bc = Vector{T}(b)
    # Full QR of A' (n × c): Q_full[:, 1:c] spans range(A'), Q_full[:, (c+1):n] spans ker(A)
    Fqr = LA.dense_qr(Matrix{T}(Ac'))
    R = Fqr.R
    rmin = minimum(i -> abs(R[i, i]), 1:c)
    rmax = maximum(i -> abs(R[i, i]), 1:c)
    rank_ok = isfinite(rmax) && rmax > 0.0 && rmin > 1.0e-13 * rmax
    # Unpivoted QR diagonal can look benign on ill-conditioned Kahan-like matrices:
    # check 1-norm condition of R and verify via SVD only if R appears near-singular.
    if rank_ok && c >= 2
        if !_upper_tri_cond1_ok(R)
            rank_ok = Base.inferencebarrier(_subspace_svd_rank_ok)(Ac)::Bool
        end
    end
    rank_ok || throw(ArgumentError("LinearSubspace matrix A is rank-deficient"))
    Q_full = Fqr.Q * Matrix{T}(LinearAlgebra.I, n, n)
    Q1 = Q_full[:, 1:c]
    Y = Q_full[:, (c + 1):n]
    A_orth = Matrix{T}(Q1')
    b_orth = Vector{T}(LA.solve_adjoint_upper(R, bc))
    u0 = Q1 * b_orth
    return LinearSubspace{T}(
        ExtrinsicDescription{T}(A_orth, b_orth),
        IntrinsicDescription{T}(Y, u0),
        _make_projective_frame(Y, u0),
    )
end

LinearSubspace(A::AbstractMatrix{<:Number}) =
    LinearSubspace(A, zeros(eltype(A) <: Real ? Float64 : ComplexF64, size(A, 1)))
LinearSubspace(d::ExtrinsicDescription) = LinearSubspace(d.A, d.b)
LinearSubspace(d::IntrinsicDescription) = intrinsic_subspace(d.Y, d.u0)

"""
    intrinsic_subspace(Y::AbstractMatrix, u0::AbstractVector = zeros(size(Y, 1))) -> LinearSubspace

Construct a [`LinearSubspace`](@ref) from an intrinsic basis matrix `Y ∈ ℂ^(n × k)`
and base point `u0 ∈ ℂⁿ` (`L = {u0 + Y v : v ∈ ℂᵏ}`).
"""
function intrinsic_subspace(
        Y::AbstractMatrix{<:Number},
        u0::AbstractVector{<:Number} = zeros(eltype(Y) <: Real ? Float64 : ComplexF64, size(Y, 1)),
    )
    n, k = size(Y)
    length(u0) == n || throw(
        DimensionMismatch(
            "expected u0 of length $n matching rows of Y, got $(length(u0))"
        )
    )
    (0 <= k <= n) || throw(
        ArgumentError(
            "subspace dimension k = $k must satisfy 0 <= k <= n = $n"
        )
    )
    T = (eltype(Y) <: Real && eltype(u0) <: Real) ? Float64 : ComplexF64
    u0c = Vector{T}(u0)
    if k == 0
        A_orth = Matrix{T}(LinearAlgebra.I, n, n)
        Y_empty = zeros(T, n, 0)
        return LinearSubspace{T}(
            ExtrinsicDescription{T}(A_orth, copy(u0c)),
            IntrinsicDescription{T}(Y_empty, copy(u0c)),
            _make_projective_frame(Y_empty, u0c),
        )
    end
    Yc = Matrix{T}(Y)
    Fqr = LA.dense_qr(Yc)
    R = Fqr.R
    rmin = minimum(i -> abs(R[i, i]), 1:k)
    rmax = maximum(i -> abs(R[i, i]), 1:k)
    (isfinite(rmax) && rmax > 0.0 && rmin > 1.0e-13 * rmax) ||
        throw(ArgumentError("intrinsic_subspace basis matrix Y is rank-deficient"))
    Q_full = Fqr.Q * Matrix{T}(LinearAlgebra.I, n, n)
    Y_orth = Q_full[:, 1:k]
    Q_perp = Q_full[:, (k + 1):n]
    A_orth = Matrix{T}(Q_perp')
    b_orth = A_orth * u0c
    u0_min = Q_perp * b_orth
    return LinearSubspace{T}(
        ExtrinsicDescription{T}(A_orth, b_orth),
        IntrinsicDescription{T}(Y_orth, u0_min),
        _make_projective_frame(Y_orth, u0_min),
    )
end

ExtrinsicDescription(d::IntrinsicDescription) = extrinsic(LinearSubspace(d))
IntrinsicDescription(d::ExtrinsicDescription) = intrinsic(LinearSubspace(d))

# The data of a subspace or of one description. The other fields are computed from it.
_data(d::ExtrinsicDescription) = (d.A, d.b)
_data(d::IntrinsicDescription) = (d.Y, d.u0)
_data(L::LinearSubspace) = (L.A, L.b, L.Y, L.u0, L.Y_proj)
const _SubspaceData = Union{LinearSubspace, ExtrinsicDescription, IntrinsicDescription}

"""
    L == K

Return `true` if `L` and `K` store the same equations and the same basis. Different equations
can describe the same subspace. For a geometric comparison use [`geodesic_distance`](@ref).
"""
Base.:(==)(L::LinearSubspace, K::LinearSubspace) = _data(L) == _data(K)
Base.:(==)(d::ExtrinsicDescription, e::ExtrinsicDescription) = _data(d) == _data(e)
Base.:(==)(d::IntrinsicDescription, e::IntrinsicDescription) = _data(d) == _data(e)
Base.isequal(L::T, K::S) where {T <: _SubspaceData, S <: _SubspaceData} =
    nameof(T) === nameof(S) && isequal(_data(L), _data(K))
Base.hash(L::_SubspaceData, h::UInt) = hash(_data(L), hash(nameof(typeof(L)), h))

Base.copy(d::ExtrinsicDescription) = ExtrinsicDescription(copy(d.A), copy(d.b))
Base.copy(d::IntrinsicDescription) = IntrinsicDescription(copy(d.Y), copy(d.u0))
Base.copy(L::LinearSubspace{T}) where {T} =
    LinearSubspace{T}(copy(extrinsic(L)), copy(intrinsic(L)), copy(L.Y_proj))
function Base.copy!(L::LinearSubspace, K::LinearSubspace)
    size(L.A) == size(K.A) || throw(DimensionMismatch("subspaces of different dimensions"))
    foreach(copyto!, _data(L), _data(K))
    return L
end
Base.broadcastable(L::_SubspaceData) = Ref(L)

"""
    ambient_dim(L::LinearSubspace)

Dimension of the ambient space of `L`.
"""
ambient_dim(L::LinearSubspace) = size(L.A, 2)
"""
    codim(L::LinearSubspace)

Codimension of `L`.
"""
codim(L::LinearSubspace) = size(L.A, 1)
codim(d::ExtrinsicDescription) = size(d.A, 1)
codim(d::IntrinsicDescription) = size(d.Y, 1) - size(d.Y, 2)
"""
    dim(L::LinearSubspace)

Dimension of `L`.
"""
dim(L::LinearSubspace) = size(L.Y, 2)
dim(d::ExtrinsicDescription) = size(d.A, 2) - size(d.A, 1)
dim(d::IntrinsicDescription) = size(d.Y, 2)
"""
    extrinsic(L::LinearSubspace)

Return the [`ExtrinsicDescription`](@ref) of `L`.
"""
extrinsic(L::LinearSubspace) = getfield(L, :extrinsic)
"""
    intrinsic(L::LinearSubspace)

Return the [`IntrinsicDescription`](@ref) of `L`.
"""
intrinsic(L::LinearSubspace) = getfield(L, :intrinsic)
"""
    is_linear(L::LinearSubspace)

Return `true` if `L` contains the origin.
"""
is_linear(L::LinearSubspace) = all(z -> abs(z) <= 1.0e-14, L.b)
Base.eltype(::Type{LinearSubspace{T}}) where {T} = T
Base.eltype(L::LinearSubspace) = eltype(typeof(L))

function Base.show(io::IO, L::LinearSubspace{T}) where {T}
    return print(
        io, "LinearSubspace{", T, "}(dim=", dim(L), ", codim=", codim(L),
        ", ambient=", ambient_dim(L), is_linear(L) ? ", linear" : "", ")"
    )
end
Base.show(io::IO, ::MIME"text/plain", L::LinearSubspace) = Printing.block(io) do io
    k = dim(L)
    println(
        io, k, "-dimensional ", is_linear(L) ? "linear" : "affine", " subspace {x | A x = b} of ",
        eltype(L) <: Real ? "ℝ" : "ℂ", "^", ambient_dim(L), ":"
    )
    _show_named_arrays(io, :A => L.A, :b => L.b)
end
Base.show(io::IO, d::ExtrinsicDescription) =
    print(io, "ExtrinsicDescription(", size(d.A, 1), " equations in ", size(d.A, 2), " variables)")
Base.show(io::IO, ::MIME"text/plain", d::ExtrinsicDescription) = Printing.block(io) do io
    println(io, "ExtrinsicDescription {x | A x = b}:")
    _show_named_arrays(io, :A => d.A, :b => d.b)
end
Base.show(io::IO, d::IntrinsicDescription) =
    print(io, "IntrinsicDescription(dimension ", size(d.Y, 2), " in ", size(d.Y, 1), " variables)")
Base.show(io::IO, ::MIME"text/plain", d::IntrinsicDescription) = Printing.block(io) do io
    println(io, "IntrinsicDescription {Y v + u0}:")
    _show_named_arrays(io, :Y => d.Y, :u0 => d.u0)
end
function _show_named_arrays(io::IO, arrays::Pair...)
    ctx = IOContext(io, :limit => true, :compact => true)
    for (name, M) in arrays
        print(io, name, ": ")
        show(ctx, MIME"text/plain"(), M)
        println(io)
    end
    return
end

"""
    coord_change(L::LinearSubspace, from, to, v)

Convert a point between [`Extrinsic`](@ref) ambient coordinates `x ∈ L ⊂ ℂⁿ` and
[`Intrinsic`](@ref) coordinates `v ∈ ℂᵏ` (`x = L.u0 + L.Y * v`, `v = L.Yᴴ * (x - L.u0)`).
"""
function coord_change(
        L::LinearSubspace, ::Union{Type{Extrinsic}, Extrinsic},
        ::Union{Type{Intrinsic}, Intrinsic}, x::AbstractVector
    )
    length(x) == ambient_dim(L) || throw(
        DimensionMismatch(
            "expected extrinsic vector of length $(ambient_dim(L)), got $(length(x))"
        )
    )
    return L.Y' * (x .- L.u0)
end
function coord_change(
        L::LinearSubspace, ::Union{Type{Intrinsic}, Intrinsic},
        ::Union{Type{Extrinsic}, Extrinsic}, v::AbstractVector
    )
    length(v) == dim(L) || throw(
        DimensionMismatch(
            "expected intrinsic vector of length $(dim(L)), got $(length(v))"
        )
    )
    return L.u0 .+ L.Y * v
end
coord_change(L::LinearSubspace, ::Union{Type{Intrinsic}, Intrinsic}, x::AbstractVector) =
    coord_change(L, Extrinsic, Intrinsic, x)
coord_change(L::LinearSubspace, ::Union{Type{Extrinsic}, Extrinsic}, v::AbstractVector) =
    coord_change(L, Intrinsic, Extrinsic, v)

"""
    rand_subspace(n::Int; dim = nothing, codim = nothing, affine = true, real = false,
                  rng = Random.Xoshiro()) -> LinearSubspace
    rand_subspace(x::AbstractVector; dim = nothing, codim = nothing, affine = true,
                  real = eltype(x) <: Real, rng = Random.Xoshiro()) -> LinearSubspace

Sample a Haar-random orthonormal affine (or linear when `affine = false`) subspace of
`ℂⁿ` (or `ℝⁿ` when `real = true`). When a point `x` is given, the sampled subspace passes
through `x` (`A x = b`).
"""
@noinline function _rand_subspace_typed(
        ::Type{T}, n::Int, c::Int, affine::Bool, rng::Random.AbstractRNG
    )::LinearSubspace{T} where {T <: Union{Float64, ComplexF64}}
    c == 0 && return LinearSubspace(zeros(T, 0, n), zeros(T, 0))
    A = randn(rng, T, c, n)
    b = affine ? randn(rng, T, c) : zeros(T, c)
    return LinearSubspace(A, b)
end

@noinline function _rand_subspace_through_point_typed(
        ::Type{T}, xv::Vector{T}, n::Int, c::Int, affine::Bool, rng::Random.AbstractRNG
    )::LinearSubspace{T} where {T <: Union{Float64, ComplexF64}}
    c == 0 && return LinearSubspace(zeros(T, 0, n), zeros(T, 0))
    if affine
        Fqr = LA.dense_qr(randn(rng, T, n, c))
        Q1 = Fqr.Q * Matrix{T}(LinearAlgebra.I, n, c)
        A = Matrix{T}(Q1')
        b = A * xv
        return LinearSubspace(A, b)
    end
    # Linear subspace through x and 0: normals must lie in {x}⊥
    nx = LinearAlgebra.norm(xv)
    if nx == 0.0
        return _rand_subspace_typed(T, n, c, false, rng)
    end
    c < n || throw(ArgumentError("linear subspace through nonzero x requires codim < n = $n"))
    M = Matrix{T}(undef, n, n)
    M[:, 1] .= xv ./ nx
    M[:, 2:n] .= randn(rng, T, n, n - 1)
    Fqr = LA.dense_qr(M)
    Q_full = Fqr.Q * Matrix{T}(LinearAlgebra.I, n, n)
    A = Matrix{T}(Q_full[:, (n - c + 1):n]')
    return LinearSubspace(A, zeros(T, c))
end

function rand_subspace(
        n::Int;
        dim::Union{Nothing, Int} = nothing,
        codim::Union{Nothing, Int} = nothing,
        affine::Bool = true,
        real::Bool = false,
        rng::Random.AbstractRNG = Random.Xoshiro(),
    )
    (dim === nothing) ⊻ (codim === nothing) ||
        throw(ArgumentError("specify exactly one of `dim` or `codim`"))
    c = codim !== nothing ? codim : (n - dim::Int)
    (0 <= c <= n) || throw(ArgumentError("codim = $c must satisfy 0 <= codim <= n = $n"))
    if real
        return ModelKit.@cold(_rand_subspace_typed(Float64, n, c, affine, rng))::LinearSubspace{Float64}
    end
    return _rand_subspace_typed(ComplexF64, n, c, affine, rng)
end

function rand_subspace(
        x::AbstractVector{<:Number};
        dim::Union{Nothing, Int} = nothing,
        codim::Union{Nothing, Int} = nothing,
        affine::Bool = true,
        real::Bool = (eltype(x) <: Real),
        rng::Random.AbstractRNG = Random.Xoshiro(),
    )
    n = length(x)
    (dim === nothing) ⊻ (codim === nothing) ||
        throw(ArgumentError("specify exactly one of `dim` or `codim`"))
    c = codim !== nothing ? codim : (n - dim::Int)
    (0 <= c <= n) || throw(ArgumentError("codim = $c must satisfy 0 <= codim <= n = $n"))
    if real && eltype(x) <: Real
        return ModelKit.@cold(
            _rand_subspace_through_point_typed(Float64, Vector{Float64}(x), n, c, affine, rng)
        )::LinearSubspace{Float64}
    end
    return _rand_subspace_through_point_typed(ComplexF64, Vector{ComplexF64}(x), n, c, affine, rng)
end

# Sample an orthonormal `LinearSubspace` of codimension `c` in `ℂⁿ` whose offset vector `b`
# has scale `b_scale` (so slices sweep through varieties far from the origin).
function _sample_scaled_subspace(
        n::Int,
        c::Int,
        b_scale::Float64,
        rng::Random.AbstractRNG,
    )
    A_raw = randn(rng, ComplexF64, c, n)
    Fqr = LA.dense_qr(Matrix(A_raw'))
    Q_full = Fqr.Q * Matrix{ComplexF64}(LinearAlgebra.I, n, n)
    Q1 = Q_full[:, 1:c]
    Y = Q_full[:, (c + 1):n]
    A_orth = Matrix{ComplexF64}(Q1')
    b_orth = b_scale .* randn(rng, ComplexF64, c)
    u0 = Q1 * b_orth
    return LinearSubspace{ComplexF64}(
        ExtrinsicDescription{ComplexF64}(A_orth, b_orth),
        IntrinsicDescription{ComplexF64}(Y, u0),
        _make_projective_frame(Y, u0),
    )
end

"""
    translate(L::LinearSubspace, δb::AbstractVector; ambient = false) -> LinearSubspace
    translate(L::LinearSubspace, δb::AbstractVector, Extrinsic) -> LinearSubspace

Return the parallel translate of `L` preserving its exact normal matrix `A` and tangent
basis `Y`. By default (`ambient = false`), `δb` has length `codim(L)` and shifts `b → b + δb`;
when `ambient = true`, `δb` has length `ambient_dim(L)` and shifts `L → L + δb`
(`b → b + A * δb`).
"""
function translate(
        L::LinearSubspace{T}, δ::AbstractVector{<:Number};
        ambient::Bool = false
    ) where {T}
    Tnew = (T === Float64 && eltype(δ) <: Real) ? Float64 : ComplexF64
    A_new = Tnew === T ? L.A : Matrix{Tnew}(L.A)
    Y_new = Tnew === T ? L.Y : Matrix{Tnew}(L.Y)
    b_new = if ambient
        length(δ) == ambient_dim(L) || throw(
            DimensionMismatch(
                "expected ambient shift of length $(ambient_dim(L)), got $(length(δ))"
            )
        )
        Vector{Tnew}(L.b) .+ A_new * Vector{Tnew}(δ)
    else
        length(δ) == codim(L) || throw(
            DimensionMismatch(
                "expected translation vector of length $(codim(L)), got $(length(δ))"
            )
        )
        Vector{Tnew}(L.b) .+ Vector{Tnew}(δ)
    end
    u0_new = A_new' * b_new
    return LinearSubspace{Tnew}(
        ExtrinsicDescription{Tnew}(A_new, b_new),
        IntrinsicDescription{Tnew}(Y_new, u0_new),
        _make_projective_frame(Y_new, u0_new),
    )
end

translate(L::LinearSubspace, δ::AbstractVector{<:Number}, ::Union{Type{Extrinsic}, Extrinsic}) =
    translate(L, δ)

"""
    intersect(L1::LinearSubspace, L2::LinearSubspace; tol = 1e-12) -> Union{LinearSubspace,Nothing}

Return the affine intersection `L1 ∩ L2`, or `nothing` if the subspaces are disjoint.
"""
function Base.intersect(
        L1::LinearSubspace{T1}, L2::LinearSubspace{T2};
        tol::Float64 = 1.0e-12
    ) where {T1, T2}
    n = ambient_dim(L1)
    ambient_dim(L2) == n || throw(
        DimensionMismatch(
            "cannot intersect subspaces in ambient dims $n and $(ambient_dim(L2))"
        )
    )
    T = (T1 === Float64 && T2 === Float64) ? Float64 : ComplexF64
    A_st = vcat(Matrix{T}(L1.A), Matrix{T}(L2.A))
    b_st = vcat(Vector{T}(L1.b), Vector{T}(L2.b))
    isempty(b_st) && return LinearSubspace(zeros(T, 0, n), zeros(T, 0))
    sv = LA.svd(A_st; full = true)
    σmax = isempty(sv.S) ? 0.0 : sv.S[1]
    r = count(s -> s > tol * max(σmax, 1.0), sv.S)
    # Check consistency on left-nullspace rows U[:, (r+1):end]
    if r < size(A_st, 1)
        res = LinearAlgebra.norm(sv.U[:, (r + 1):end]' * b_st)
        res <= 100.0 * tol * max(1.0, LinearAlgebra.norm(b_st)) || return nothing
    end
    r == 0 && return LinearSubspace(zeros(T, 0, n), zeros(T, 0))
    A_int = Matrix{T}(sv.V[:, 1:r]')
    b_int = Vector{T}((sv.U[:, 1:r]' * b_st) ./ sv.S[1:r])
    return LinearSubspace(A_int, b_int)
end

"""
    L × K

Return the product `{(x, y) | x ∈ L, y ∈ K}` of two linear subspaces `L ⊂ ℂⁿ` and `K ⊂ ℂᵐ`.
This is a linear subspace of `ℂⁿ⁺ᵐ`. Its dimension is `dim(L) + dim(K)`. The first `n`
coordinates belong to `L`. Type `×` as `\\times` followed by the tab key.

```julia-repl
julia> L = LinearSubspace([1 1], [2]);

julia> K = LinearSubspace([1 0 0; 0 1 1], [3, 4]);

julia> M = L × K
LinearSubspace{Float64}(dim=2, codim=3, ambient=5)

julia> all(isapprox.(M([1, 1, 3, 2, 2]), 0; atol = 1e-12))
true
```

The product can have more than two factors, `L₁ × L₂ × L₃`.
"""
function LinearAlgebra.cross(L::LinearSubspace{T1}, K::LinearSubspace{T2}) where {T1, T2}
    T = promote_type(T1, T2)
    A, Y = Matrix{T}(cat(L.A, K.A; dims = (1, 2))), Matrix{T}(cat(L.Y, K.Y; dims = (1, 2)))
    b, u0 = T[L.b; K.b], T[L.u0; K.u0]
    return LinearSubspace{T}(
        ExtrinsicDescription{T}(A, b), IntrinsicDescription{T}(Y, u0),
        _make_projective_frame(Y, u0)
    )
end

##########################################################################
## `atan`-Stabilized Grassmannian SVD (Lim–Wong–Ye 2019, Corollary 4.3)
##########################################################################

struct GrassmannSVD{T <: Union{Float64, ComplexF64}}
    Q_cos::Matrix{T}     # N × p, orthonormal: γ(0) = Q_cos = A * U
    Q::Matrix{T}         # N × p, orthogonal to Q_cos, unit cols for θ_j > 0
    Θ::Vector{Float64}   # p principal angles in [0, π/2]
    U::Matrix{T}         # p × p unitary
    V::Matrix{T}         # p × p unitary: γ(1) = B * V
end

# Cosines of different small principal angles can round to the same value.
# Resolve their directions from the projected frame, whose singular values
# are the sines. Reverse the order to match the descending cosines and
# apply the same change of basis to both endpoints and their coordinates.
function _resolve_small_angles!(Σ, MV, Q_cos, BV, U, V)
    k = searchsortedlast(Σ, 1 - sqrt(eps()); rev = true)
    k < 2 && return
    block = @view MV[:, 1:k]
    maximum(abs, block) <= 8eps() && return
    R = LA.svd(block).V[:, k:-1:1]
    for X in (Q_cos, BV, MV, U, V)
        isnothing(X) && continue
        cols = @view X[:, 1:k]
        cols .= cols * R
    end
    return nothing
end

"""
    grassmannian_svd(A, B) -> GrassmannSVD

Compute the principal-angle decomposition of two orthonormal Stiefel frames
`A, B ∈ St(p, N)` (`Aᴴ A = Bᴴ B = I_p`) defining the unit-speed geodesic

    γ(t) = Q_cos * cos(t Θ) + Q * sin(t Θ),   t ∈ [0, 1]

with `γ(0) = A * U` and `γ(1) = B * V`. Principal angles are recovered via
`θ_j = atan(‖(I - A Aᴴ) (B V)_{:, j}‖₂, Σ_j)`, maintaining full 16-digit accuracy down to
`θ_j = 0` and preserving exact angle-to-column pairing without column-pivoted QR swaps.
"""
function grassmannian_svd(A::AbstractMatrix{T1}, B::AbstractMatrix{T2}) where {T1 <: Number, T2 <: Number}
    N, p = size(A)
    size(B) == (N, p) || throw(
        DimensionMismatch(
            "Stiefel frames must have identical size, got $(size(A)) and $(size(B))"
        )
    )
    T = (T1 <: Real && T2 <: Real) ? Float64 : ComplexF64
    Ac = Matrix{T}(A)
    Bc = Matrix{T}(B)
    if p == 0
        return GrassmannSVD{T}(
            zeros(T, N, 0), zeros(T, N, 0), Float64[],
            zeros(T, 0, 0), zeros(T, 0, 0)
        )
    end
    F_svd = LA.svd(Ac' * Bc)
    U = Matrix{T}(F_svd.U)
    Σ = Vector{Float64}(F_svd.S)
    V = Matrix{T}(F_svd.V)
    Q_cos = Ac * U
    BV = Bc * V
    # Double projection onto ker(Q_cosᴴ) for full machine accuracy down to θ_j ~ 1e-15
    MV = BV - Q_cos * (Q_cos' * BV)
    MV .-= Q_cos * (Q_cos' * MV)
    _resolve_small_angles!(Σ, MV, Q_cos, BV, U, V)

    Θ = Vector{Float64}(undef, p)
    s_norms = Vector{Float64}(undef, p)
    @inbounds for j in 1:p
        sj = LinearAlgebra.norm(@view MV[:, j])
        s_norms[j] = sj
        Θ[j] = atan(sj, Σ[j])
    end

    # Build orthonormal Q preserving exact column pairing with Θ[j] (largest angle first)
    Q = zeros(T, N, p)
    col_active = falses(p)
    q_work = Vector{T}(undef, N)
    for j in p:-1:1
        sj = s_norms[j]
        sj > 0.0 || continue
        copyto!(q_work, @view MV[:, j])
        # Re-orthogonalize against Q_cos and previously built Q columns (2 passes for small angles)
        npasses = sj < 0.1 ? 2 : 1
        for _ in 1:npasses
            for i in 1:p
                d = LinearAlgebra.dot(@view(Q_cos[:, i]), q_work)
                LinearAlgebra.axpy!(-d, @view(Q_cos[:, i]), q_work)
            end
            for l in (j + 1):p
                col_active[l] || continue
                d = LinearAlgebra.dot(@view(Q[:, l]), q_work)
                LinearAlgebra.axpy!(-d, @view(Q[:, l]), q_work)
            end
        end
        nq = LinearAlgebra.norm(q_work)
        if nq > 0.0
            inv_nq = inv(nq)
            @inbounds for i in 1:N
                Q[i, j] = q_work[i] * inv_nq
            end
            col_active[j] = true
        end
    end
    return GrassmannSVD{T}(Q_cos, Q, Θ, U, V)
end

struct _GrassmannScratch
    Ac::Matrix{ComplexF64}
    Bc::Matrix{ComplexF64}
    Q_cos::Matrix{ComplexF64}
    Q::Matrix{ComplexF64}
    M_pp::Matrix{ComplexF64}
    BV::Matrix{ComplexF64}
    MV::Matrix{ComplexF64}
    C_pp::Matrix{ComplexF64}
    q_work::Vector{ComplexF64}
    s_norms::Vector{Float64}
    col_active::BitVector
    b_tmp::Vector{ComplexF64}
end

function _GrassmannScratch(N::Int, p::Int)
    return _GrassmannScratch(
        Matrix{ComplexF64}(undef, N, p),
        Matrix{ComplexF64}(undef, N, p),
        Matrix{ComplexF64}(undef, N, p),
        Matrix{ComplexF64}(undef, N, p),
        Matrix{ComplexF64}(undef, p, p),
        Matrix{ComplexF64}(undef, N, p),
        Matrix{ComplexF64}(undef, N, p),
        Matrix{ComplexF64}(undef, p, p),
        Vector{ComplexF64}(undef, N),
        Vector{Float64}(undef, p),
        falses(p),
        Vector{ComplexF64}(undef, p),
    )
end

# Zero-matrix-allocation in-place Grassmannian SVD into preallocated output/scratch buffers.
function _grassmannian_svd!(
        Q_cos::Matrix{ComplexF64},
        Q::Matrix{ComplexF64},
        Θ::Vector{Float64},
        U_out::Union{Nothing, Matrix{ComplexF64}},
        V_out::Union{Nothing, Matrix{ComplexF64}},
        Ac::Matrix{ComplexF64},
        Bc::Matrix{ComplexF64},
        sc::_GrassmannScratch,
    )
    N, p = size(Ac)
    if p == 0
        return nothing
    end
    M_pp = sc.M_pp
    LinearAlgebra.mul!(M_pp, Ac', Bc)
    F_svd = @static if USE_LAPACK
        try
            LinearAlgebra.svd!(M_pp)
        catch
            LA.svd(Ac' * Bc)
        end
    else
        LA.svd(M_pp)
    end
    U = F_svd.U
    Σ = F_svd.S
    V = F_svd.V
    U_out !== nothing && copyto!(U_out, U)
    V_out !== nothing && copyto!(V_out, V)
    LinearAlgebra.mul!(Q_cos, Ac, U)
    BV = sc.BV
    MV = sc.MV
    C_pp = sc.C_pp
    LinearAlgebra.mul!(BV, Bc, V)
    # Double projection onto ker(Q_cosᴴ) for full machine accuracy down to θ_j ~ 1e-15
    copyto!(MV, BV)
    LinearAlgebra.mul!(C_pp, Q_cos', BV)
    LinearAlgebra.mul!(MV, Q_cos, C_pp, -one(ComplexF64), one(ComplexF64))
    LinearAlgebra.mul!(C_pp, Q_cos', MV)
    LinearAlgebra.mul!(MV, Q_cos, C_pp, -one(ComplexF64), one(ComplexF64))
    _resolve_small_angles!(Σ, MV, Q_cos, BV, U_out, V_out)

    s_norms = sc.s_norms
    @inbounds for j in 1:p
        sj = LinearAlgebra.norm(@view MV[:, j])
        s_norms[j] = sj
        Θ[j] = atan(sj, Σ[j])
    end

    fill!(Q, zero(ComplexF64))
    col_active = sc.col_active
    fill!(col_active, false)
    q_work = sc.q_work
    for j in p:-1:1
        sj = s_norms[j]
        sj > 0.0 || continue
        copyto!(q_work, @view MV[:, j])
        npasses = sj < 0.1 ? 2 : 1
        for _ in 1:npasses
            for i in 1:p
                d = LinearAlgebra.dot(@view(Q_cos[:, i]), q_work)
                LinearAlgebra.axpy!(-d, @view(Q_cos[:, i]), q_work)
            end
            for l in (j + 1):p
                col_active[l] || continue
                d = LinearAlgebra.dot(@view(Q[:, l]), q_work)
                LinearAlgebra.axpy!(-d, @view(Q[:, l]), q_work)
            end
        end
        nq = LinearAlgebra.norm(q_work)
        if nq > 0.0
            inv_nq = inv(nq)
            @inbounds for i in 1:N
                Q[i, j] = q_work[i] * inv_nq
            end
            col_active[j] = true
        end
    end
    return nothing
end

function _is_effectively_real(M::AbstractMatrix)
    @inbounds for z in M
        abs(imag(z)) > 1.0e-13 * max(1.0, abs(real(z))) && return false
    end
    return true
end

# Zero-allocation check for whether a geodesic needs a complex parameter arc `z(c) = c + iα c(1-c)`.
@inline function _need_complex_arc(
        A_ref::AbstractMatrix, B_src::AbstractMatrix,
        complex_twist::Symbol, p::Int
    )
    complex_twist in (:auto, :always, :none) ||
        throw(ArgumentError("complex_twist must be :auto, :always or :none, got :$complex_twist"))
    p > 0 || return false
    complex_twist === :always && return true
    complex_twist === :none && return false
    return _is_effectively_real(A_ref) && _is_effectively_real(B_src)
end

# Determine whether a real-endpoint geodesic needs a complex parameter arc `z(c) = c + iα c(1-c)`
# to lift the Grassmannian path off `Gr_ℝ(p, N)` into `Gr_ℂ(p, N)` for ALL `p >= 1`.
# (A right unitary frame twist `B -> B U_γ` preserves `Gr_ℝ(p, N)` because `Gr_ℝ` is totally
# geodesic in `Gr_ℂ`, so the complex parameter arc is required for every `p >= 1`.)
function _complex_frame_twist(
        A_ref::AbstractMatrix, B_src::AbstractMatrix,
        complex_twist::Symbol, rng::Random.AbstractRNG
    )
    complex_twist in (:auto, :always, :none) ||
        throw(ArgumentError("complex_twist must be :auto, :always or :none, got :$complex_twist"))
    p = size(B_src, 2)
    both_real = _is_effectively_real(A_ref) && _is_effectively_real(B_src)
    need = (complex_twist === :always) || (complex_twist === :auto && both_real)
    return (ComplexF64.(B_src), Matrix{ComplexF64}(LinearAlgebra.I, p, p), need && p > 0)
end

"""
    geodesic_distance(V::LinearSubspace, W::LinearSubspace) -> Float64

Riemannian geodesic distance `‖Θ‖₂` between `V` and `W` in the projective Grassmannian
`Gr(k+1, n+1)` (coincides with the linear Grassmannian distance on `Gr(k, n)` when both
`V` and `W` are linear).
"""
function geodesic_distance(V::LinearSubspace, W::LinearSubspace)
    ambient_dim(V) == ambient_dim(W) || throw(
        DimensionMismatch(
            "subspaces live in different ambient dimensions $(ambient_dim(V)) vs $(ambient_dim(W))"
        )
    )
    dim(V) == dim(W) || throw(
        DimensionMismatch(
            "subspaces have different dimensions $(dim(V)) vs $(dim(W))"
        )
    )
    g = grassmannian_svd(V.Y_proj, W.Y_proj)
    return LinearAlgebra.norm(g.Θ)
end

struct SubspaceGeodesic{T <: Union{Float64, ComplexF64}}
    V::LinearSubspace
    W::LinearSubspace
    svd::GrassmannSVD{T}
    u0_V::Vector{T}
    u0_W::Vector{T}
    projective::Bool
    arc_alpha::Float64
end

"""
    geodesic(V::LinearSubspace, W::LinearSubspace; projective = false,
             complex_twist = :none, rng = Random.Xoshiro()) -> SubspaceGeodesic

Construct the Grassmannian geodesic `γ` with `γ(0) ≡ V` and `γ(1) ≡ W`. Calling `γ(t)`
for `t ∈ [0, 1]` returns the intermediate [`LinearSubspace`](@ref).
"""
function geodesic(
        V::LinearSubspace,
        W::LinearSubspace;
        projective::Bool = false,
        complex_twist::Symbol = :none,
        rng::Random.AbstractRNG = Random.Xoshiro(),
    )
    ambient_dim(V) == ambient_dim(W) || throw(
        DimensionMismatch(
            "subspaces live in different ambient dimensions $(ambient_dim(V)) vs $(ambient_dim(W))"
        )
    )
    dim(V) == dim(W) || throw(
        DimensionMismatch(
            "subspaces have different dimensions $(dim(V)) vs $(dim(W))"
        )
    )
    A0 = projective ? V.Y_proj : V.Y
    B0 = projective ? W.Y_proj : W.Y
    if complex_twist === :none
        g = grassmannian_svd(A0, B0)
        T = eltype(g.Q_cos)
        return SubspaceGeodesic{T}(V, W, g, Vector{T}(V.u0), Vector{T}(W.u0), projective, 0.0)
    end
    B_tw, _, need_arc = _complex_frame_twist(A0, B0, complex_twist, rng)
    g = grassmannian_svd(ComplexF64.(A0), B_tw)
    max_θ = isempty(g.Θ) ? 0.0 : maximum(g.Θ)
    has_shift = LinearAlgebra.norm(ComplexF64.(V.u0) .- ComplexF64.(W.u0)) > 1.0e-13
    α = (need_arc && (max_θ > 1.0e-13 || has_shift)) ? (rand(rng, Bool) ? 0.17 : -0.17) : 0.0
    return SubspaceGeodesic{ComplexF64}(V, W, g, ComplexF64.(V.u0), ComplexF64.(W.u0), projective, α)
end

geodesic_distance(g::SubspaceGeodesic) = LinearAlgebra.norm(g.svd.Θ)

function (g::SubspaceGeodesic{T})(t::Real) where {T}
    tf = Float64(t)
    zt = g.arc_alpha == 0.0 ? T(tf) : ComplexF64(tf, g.arc_alpha * tf * (1.0 - tf))
    N, p = size(g.svd.Q_cos)
    Γ = Matrix{T}(undef, N, p)
    @inbounds for j in 1:p
        sj, cj = sincos(zt * g.svd.Θ[j])
        for i in 1:N
            Γ[i, j] = g.svd.Q_cos[i, j] * cj + g.svd.Q[i, j] * sj
        end
    end
    if !g.projective
        u0 = (one(T) - zt) .* g.u0_V .+ zt .* g.u0_W
        return intrinsic_subspace(Γ, u0)
    end
    # Projective geodesic in St(k+1, n+1): recover affine subspace {x : [x; 1] ∈ colspan(Γ)}
    n = N - 1
    k = p - 1
    row_bot = vec(@view Γ[N, :])
    nb = LinearAlgebra.norm(row_bot)
    nb > 1.0e-14 || throw(ArgumentError("projective geodesic hit the hyperplane at infinity at t = $t"))
    # Rotate columns of Γ by unitary Householder/QR so last row is [0, ..., 0, nb]
    # Equivalently, find unit vector e_bot = row_bot' / nb; its orthogonal complement gives Y!
    e_bot = conj.(row_bot) ./ nb
    M = Matrix{T}(undef, p, p)
    M[:, p] .= e_bot
    # Complete orthonormal basis of ℂ^p with e_bot in column p
    col = 1
    for j in 1:p
        col == p && break
        v = zeros(T, p); v[j] = one(T)
        v .-= LinearAlgebra.dot(e_bot, v) .* e_bot
        for l in 1:(col - 1)
            v .-= LinearAlgebra.dot(@view(M[:, l]), v) .* @view(M[:, l])
        end
        nv = LinearAlgebra.norm(v)
        if nv > 1.0e-10
            M[:, col] .= v ./ nv
            col += 1
        end
    end
    Γ_aff = Γ * M
    Y_t = Γ_aff[1:n, 1:k]
    u0_t = Γ_aff[1:n, p] ./ Γ_aff[N, p]
    return intrinsic_subspace(Y_t, u0_t)
end

"""
    L(x)
    L(x, Extrinsic)

Return `A * x - b` for the equations `A * x = b` of `L`. This is zero if `x` is a point of `L`.

    L(v, Intrinsic)

Return the point `u0 + Y * v` of `L`.
"""
(L::LinearSubspace)(x::AbstractVector) = L.A * x - L.b
(L::LinearSubspace)(x::AbstractVector, ::Union{Type{Extrinsic}, Extrinsic}) = L(x)
(L::LinearSubspace)(v::AbstractVector, ::Union{Type{Intrinsic}, Intrinsic}) =
    coord_change(L, Intrinsic, Extrinsic, v)
(d::ExtrinsicDescription)(x::AbstractVector) = d.A * x - d.b
(d::IntrinsicDescription)(v::AbstractVector, ::Union{Type{Intrinsic}, Intrinsic} = Intrinsic) =
    d.Y * v + d.u0
rand_subspace(vars::AbstractVector{<:Variable}; kwargs...) = rand_subspace(length(vars); kwargs...)

export rand_subspace!

"""
    rand_subspace!(A, b, [x]; affine = true, rng = Random.default_rng())

Fill `A` and `b` with equations for a random subspace. If supplied, the point
`x` lies in the subspace. Set `affine = false` for a subspace through the origin.
"""
function rand_subspace!(
        A::AbstractMatrix, b::AbstractVector, x = nothing;
        affine::Bool = true, rng = Random.default_rng()
    )
    size(A, 1) == length(b) || throw(ArgumentError("incompatible sizes of A and b"))
    isnothing(x) || size(A, 2) == length(x) || throw(ArgumentError("incompatible sizes of A and x"))
    Random.randn!(rng, A)
    if affine
        isnothing(x) ? Random.randn!(rng, b) : LinearAlgebra.mul!(b, A, x)
    else
        fill!(b, zero(eltype(b)))
        if !isnothing(x) && !all(iszero, x)
            u = LinearAlgebra.normalize(x)
            A .-= (A * u) * u'
        end
    end
    return LinearSubspace(Matrix(A), Vector(b))
end
