# Copied from https://github.com/saschatimme/MixedSubdivisions.jl at commit ea93b81, trimmed to
# what this package uses and changed so that less code is compiled.
module MixedSubdivisions

import LinearAlgebra
import MultivariatePolynomials as MP
import Random

_noprogress(args...; kwargs...) = nothing

⊙(x::Integer, y::Integer) = Base.checked_mul(x, y)
⊕(x::Integer, y::Integer) = Base.checked_add(x, y)
⊖(x::Integer, y::Integer) = Base.checked_sub(x, y)

"""
    MultiplicativeInverse(a::Signed)

Computes a multiplicative inverse of a signed integer `a`.
Currently the only supported function `div`.
"""
struct MultiplicativeInverse{T <: Signed}
    a::T # a = p * 2^k
    p::T
    p_inv::T # multiplicative inverse of p
    shift::UInt8
end
function MultiplicativeInverse(a)
    k = convert(UInt8, trailing_zeros(a))
    p = a >> k
    p_inv = multiplicative_inverse_odd(p)
    return MultiplicativeInverse(a, p, p_inv, k)
end

shift!(x::T, inv::MultiplicativeInverse{T}) where {T} = x >> inv.shift
needs_shift(inv::MultiplicativeInverse) = inv.shift != 0

"""
    multiplicative_inverse_odd(x)

Every odd integer has a multiplicative inverse in ℤ / mod 2^M.
We can find this by using Newton's method.
See this blogpost for more details:
https://lemire.me/blog/2017/09/18/computing-the-inverse-of-odd-integers/
"""
function multiplicative_inverse_odd(x::Int32)
    y = xor(Int32(3) * x, Int32(2)) # this gives an accuracy of 5 bits
    return Base.Cartesian.@nexprs 3 _ -> y = newton_step(x, y)
end
function multiplicative_inverse_odd(x::Int64)
    y = xor(Int64(3) * x, Int64(2)) # this gives an accuracy of 5 bits
    return Base.Cartesian.@nexprs 4 _ -> y = newton_step(x, y)
end
function multiplicative_inverse_odd(x::Int128)
    y = xor(Int128(3) * x, Int128(2)) # this gives an accuracy of 5 bits
    return Base.Cartesian.@nexprs 6 _ -> y = newton_step(x, y)
end
newton_step(x, y) = y * (oftype(x, 2) - y * x)


"""
    cayley(Aᵢ...)

Construct the cayley matrix of the given point configurations.
"""
cayley(A::AbstractMatrix...) = cayley(A)
function cayley(A)
    n = size(A[1], 1)
    I = eltype(A[1])
    # make sure that all matrices have the same number of rows
    m = size(A[1], 2)
    for i in 2:length(A)
        size(A[i], 1) == n || error("Matrices do not have the same number of rows.")
        m += size(A[i], 2)
    end
    C = zeros(I, 2n, m)
    j = 1
    for (i, Aᵢ) in enumerate(A), k in 1:size(Aᵢ, 2)
        for l in 1:n
            C[l, j] = Aᵢ[l, k]
        end
        C[n + i, j] = one(I)
        j += 1
    end
    return C
end

################
# Term Ordering
################
abstract type TermOrdering end
struct LexicographicOrdering <: TermOrdering end

"""
    DotOrdering(w, tiebreaker=LexicographicOrdering())

The term ordering represented by
```math
c₁ < c₂ ⟺ (⟨w,c₁⟩ < ⟨w,c₂⟩) ∨ (⟨w,c₁⟩ = ⟨w,c₂⟩ ∧ c₁ ≺ c₂)
```
where ``≺`` is the term ordering represented by `tiebreaker`.
"""
struct DotOrdering{T <: Number, Ord <: TermOrdering} <: TermOrdering
    w::Vector{T}
    tiebraker::Ord
end
DotOrdering(w::Vector; tiebraker = LexicographicOrdering()) = DotOrdering(w, tiebraker)

"""
    RefinedTarget(r, tiebreaker=LexicographicOrdering())

Used in place of a term ordering, it refines the target `τ` of a traversal by `r`:
the traversal follows the path to `M * τ + r` for `M → ∞` symbolically.
The resulting cells are the cells of `τ` where ties are broken by `r` and then by `tiebreaker`.
"""
struct RefinedTarget{Ord <: TermOrdering} <: TermOrdering
    r::Vector{Int64}
    r_bound::Int64
    tiebreaker::Ord
end
function RefinedTarget(r::Vector{Int64}, tiebreaker::Ord = LexicographicOrdering()) where {Ord <: TermOrdering}
    r_bound = isempty(r) ? zero(Int64) : Int64(maximum(x -> abs(Int128(x)), r))
    return RefinedTarget{Ord}(r, r_bound, tiebreaker)
end
RefinedTarget(r::Vector) = RefinedTarget(Vector{Int64}(r), LexicographicOrdering())


#######################
# CayleyIndexing
#######################

"""
    CayleyIndex(i, j, offset)

Fields:

* `config_index::Int`
* `col_index::Int`
* `offset::Int`
* `cayley_index::Int`
"""
struct CayleyIndex
    config_index::Int
    col_index::Int
    offset::Int
    cayley_index::Int
end
CayleyIndex(i, j, offset) = CayleyIndex(i, j, offset, offset + j)

function Base.show(io::IO, CI::CayleyIndex)
    return print(io, "(", CI.config_index, ",", CI.col_index, ")::", CI.cayley_index)
end

"""
    CayleyIndexing

Utility to match the index of the `j`-th column in the `i`-th configuration to its index
in the cayley configuration.

Supports indexing with a configuration and column index.
"""
struct CayleyIndexing
    configuration_sizes::Vector{Int}
    ncolumns::Int # = sum(configuration_sizes)
    nconfigurations::Int
    offsets::Vector{Int}
end
function CayleyIndexing(configuration_sizes::Vector{<:Integer})
    return CayleyIndexing(convert(Vector{Int}, configuration_sizes))
end
function CayleyIndexing(configuration_sizes::Vector{Int})
    ncolumns = sum(configuration_sizes)
    nconfigurations = length(configuration_sizes)
    offsets = [0]
    for i in 1:(nconfigurations - 1)
        push!(offsets, offsets[i] + configuration_sizes[i])
    end
    return CayleyIndexing(configuration_sizes, ncolumns, nconfigurations, offsets)
end
CayleyIndexing(config_sizes) = CayleyIndexing(collect(config_sizes))

function Base.copy(CI::CayleyIndexing)
    return CayleyIndexing(CI.configuration_sizes, CI.ncolumns, CI.nconfigurations, CI.offsets)
end

"""
    offsets(cayley_indexing)

Precomputed offsets of the configuration.
"""
offsets(CI::CayleyIndexing) = CI.offsets

"""
    offset(cayley_indexing, i)

Indexing offset of the `i`-th configuration.
"""
Base.@propagate_inbounds offset(CI::CayleyIndexing, i) = CI.offsets[i]

"""
    nconfigurations(cayley_indexing)

The number of point configurations.
"""
nconfigurations(CI::CayleyIndexing) = CI.nconfigurations

"""
    ncolumns(cayley_indexing)

The number of columns of the cayley matrix
"""
ncolumns(CI::CayleyIndexing) = CI.ncolumns

"""
    ncolumns(cayley_indexing, i)

The number of columns of the i-th configuration of the cayley matrix
"""
Base.@propagate_inbounds ncolumns(CI::CayleyIndexing, i) = CI.configuration_sizes[i]

"""
    configuration(cayley_indexing, i)

Returns an range indexing the columns of the cayley matrix corresponding to the
`i`-th configuration.
"""
Base.@propagate_inbounds function configuration(CI::CayleyIndexing, i)
    off = offset(CI, i)
    return (off + 1):(off + CI.configuration_sizes[i])
end

Base.@propagate_inbounds Base.getindex(CI::CayleyIndexing, i, j) = CI.offsets[i] + j

# iteration protocol
Base.length(C::CayleyIndexing) = C.ncolumns
Base.eltype(C::Type{CayleyIndexing}) = CayleyIndex
function Base.iterate(CI::CayleyIndexing)
    i = j = 1
    @inbounds mᵢ = CI.configuration_sizes[i]
    @inbounds offset = CI.offsets[i]
    return CayleyIndex(i, j, offset), (i, j, mᵢ, offset)
end
function Base.iterate(CI::CayleyIndexing, state)
    i, j, mᵢ, offset = state
    if j == mᵢ
        i == CI.nconfigurations && return nothing
        j = 1
        i += 1
        @inbounds offset = CI.offsets[i]
        @inbounds mᵢ = CI.configuration_sizes[i]
    else
        j += 1
    end
    return CayleyIndex(i, j, offset), (i, j, mᵢ, offset)
end


"""
    table_limit(T)

Bound on the absolute value of the volume and the circuit table entries of a
[`MixedCellTable`](@ref) with element type `T`. It leaves one bit of headroom so that
sums of two entries, such as `volume - c`, cannot overflow `T`.
"""
table_limit(::Type{T}) where {T <: Signed} = typemax(T) >> 1

# The circuit table is stored in T = Int32 or T = Int64.
# Intermediate results and dot products are computed in D = widen(T).
mutable struct MixedCellTable{T <: Signed, D <: Signed}
    # A mixed cell is defined by two vectors our of each configuration.
    # We assume that each point is in ℤⁿ and the i-th configuration has mᵢ points.
    # Therefore, the Cayley configuration has ∑ mᵢ =: m columns and 2n rows.
    # We store the indices of the columns.
    indices::Vector{NTuple{2, Int}}

    # The mixed cell cone of a mixed cell is the set of all weight vectors ω such that
    # this mixed cell is a mixed cell of the induced subdivision.
    # The facets of the mixed cell cone can be described by inequalities of the form c⋅ω ≥ 0.
    # The cone is described by m - 2n facets, one for each column of the Cayley matrix
    # which is not part of the mixed cell.
    # The `c`s are sparse, they only have 2n+1 non-zero entries.
    # The entries of the support of the `c`s are the 1-dimensional kernel of the 2n × 2n+1 matrix
    # obtained by picking the 2n columns from the mixed cell and one additional column.
    # We can scale the `c`s such that the entry corresponding
    # to the additional column has the value -volume(mixed cell).
    # Then the other entries of `c` are also integers.
    # To compactly store the `c`s we only need to store n entries.
    # There are two entries associated to each configuration but three entries to the
    # configuration where we picked the additional column from.
    # If we only have two entries, these have the same absolute value and just different signs.
    # If we have 3 values, then one value (the one corresponding to the additional column)
    # has as value -volume(mixed cell) and the sum of all three needs to add to 0.
    # So if we store the volume, we only need to store on other entry.
    # So as a result it is sufficient to everything in a m × n matrix
    circuit_table::Matrix{T}
    volume::T

    indexing::CayleyIndexing # we store these duplicates

    # overflow checks
    table_col_bound::Vector{T}
    max_col_bound::T # = maximum(table_col_bound)

    # caches
    rotated_column::Vector{T}
    rotated_in_ineq::Vector{T}
    # dot products, computed in T if dot_bound allows it and in D otherwise
    dot_bound::Int128
    dot::Vector{D}
    dot_low::Vector{T}
end

function MixedCellTable(indices, cayley::Matrix, indexing::CayleyIndexing; kwargs...)
    return MixedCellTable{Int32}(indices, cayley, indexing; kwargs...)
end
function MixedCellTable{T}(
        indices,
        cayley::Matrix,
        indexing::CayleyIndexing;
        fill_circuit_table::Bool = true,
    ) where {T <: Signed}
    m, n = ncolumns(indexing), nconfigurations(indexing)
    circuits = zeros(Int64, m, n)
    volume = T(fill_circuit_table ? fill_circuit_table!(circuits, indices, cayley, indexing, Int64(table_limit(T))) : 0)
    M = MixedCellTable{T, widen(T)}(
        collect(NTuple{2, Int}, indices),
        convert(Matrix{T}, circuits),
        volume,
        indexing,
        zeros(T, n),
        zero(T),
        zeros(T, m),
        zeros(T, n),
        zero(Int128),
        zeros(widen(T), m),
        zeros(T, m),
    )
    compute_table_col_bound!(M)
    M.max_col_bound = maximum(M.table_col_bound; init = zero(T))
    return M
end

function Base.copy(M::MixedCellTable{T, D}) where {T, D}
    return MixedCellTable{T, D}(
        copy(M.indices),
        copy(M.circuit_table),
        M.volume,
        copy(M.indexing),
        copy(M.table_col_bound),
        M.max_col_bound,
        copy(M.rotated_column),
        copy(M.rotated_in_ineq),
        M.dot_bound,
        copy(M.dot),
        copy(M.dot_low),
    )
end

# Lightweight copy for SharedWork handoff: regeneration_stage_carry_over! only reads
# indices, circuit_table, volume, indexing, table_col_bound, and max_col_bound.
function share_copy(M::MixedCellTable{T, D}) where {T, D}
    return MixedCellTable{T, D}(
        copy(M.indices),
        copy(M.circuit_table),
        M.volume,
        M.indexing,
        copy(M.table_col_bound),
        M.max_col_bound,
        T[],
        T[],
        M.dot_bound,
        D[],
        T[],
    )
end

function Base.:(==)(M₁::MixedCellTable, M₂::MixedCellTable)
    return M₁.volume == M₂.volume &&
        M₁.indices == M₂.indices && M₁.circuit_table == M₂.circuit_table
end

function fill_circuit_table!(
        table::Matrix{Int64},
        mixed_cell_indices,
        cayley::Matrix,
        indexing::CayleyIndexing,
        lim::Int64,
    )
    D = mixed_cell_submatrix(cayley, indexing, mixed_cell_indices)
    volume = fill_circuit_table_float!(table, D, cayley, indexing, lim)
    # Float64 is not precise enough, compute the circuits exactly
    return volume === nothing ? fill_circuit_table_exact!(table, D, cayley, indexing, lim) : volume
end

# Returns nothing if the circuits cannot be computed exactly with Float64 or exceed `lim`.
function fill_circuit_table_float!(table::Matrix{Int64}, D, cayley, indexing, lim::Int64)
    n = nconfigurations(indexing)
    lu = LinearAlgebra.lu(D; check = false)
    LinearAlgebra.issuccess(lu) || return nothing
    v = abs(LinearAlgebra.det(lu))
    (v < maxintfloat() && v ≤ lim) || return nothing
    volume = round(Int64, v)
    volume > 0 || return nothing
    x = zeros(2n)
    y, b = zeros(Int64, 2n), zeros(Int64, 2n)
    # We need to compute the initial circuits from scratch
    for ind in indexing
        # compute a circuit
        for i in 1:2n
            b[i] = cayley[i, ind.cayley_index]
            x[i] = b[i]
        end
        LinearAlgebra.ldiv!(lu, x)
        for i in 1:2n
            x[i] *= volume
            (abs(x[i]) < maxintfloat() && abs(x[i]) ≤ lim) || return nothing
            y[i] = round(Int64, x[i])
        end
        # verify in Int128 that we have a correct circuit, i.e., D * y == volume * b
        for i in 1:2n
            Dy_i = zero(Int128)
            for j in 1:2n
                Dy_i = Dy_i ⊕ (Int128(D[i, j]) ⊙ Int128(y[j]))
            end
            Dy_i == Int128(volume) ⊙ Int128(b[i]) || return nothing
        end

        # we pick every second entry of x
        for (k, l) in enumerate(1:2:2n)
            table[ind.cayley_index, k] = y[l]
        end
    end

    return volume
end

# Fraction-free Gauss-Jordan elimination. Returns `det(A)` and leaves `det(A) * (A \\ B)`,
# which is integral, in `B`. Destroys `A`.
function exact_solve!(A::Matrix{BigInt}, B::Matrix{BigInt})
    n = size(A, 1)
    previous = BigInt(1)
    sign = 1
    for k in 1:n
        p = k
        while p <= n && iszero(A[p, k])
            p += 1
        end
        p > n && throw(LinearAlgebra.SingularException(k))
        if p != k
            sign = -sign
            for j in 1:n
                A[p, j], A[k, j] = A[k, j], A[p, j]
            end
            for j in 1:size(B, 2)
                B[p, j], B[k, j] = B[k, j], B[p, j]
            end
        end
        pivot = A[k, k]
        for i in 1:n
            i == k && continue
            factor = A[i, k]
            for j in 1:n
                j == k || (A[i, j] = div(pivot * A[i, j] - factor * A[k, j], previous))
            end
            for j in 1:size(B, 2)
                B[i, j] = div(pivot * B[i, j] - factor * B[k, j], previous)
            end
            A[i, k] = BigInt(0)
        end
        previous = pivot
    end
    if sign < 0
        previous = -previous
        for i in eachindex(B)
            B[i] = -B[i]
        end
    end
    return previous
end

function fill_circuit_table_exact!(table::Matrix{Int64}, D, cayley, indexing, lim::Int64)
    n = nconfigurations(indexing)
    A = Matrix{BigInt}(undef, 2n, 2n)
    B = Matrix{BigInt}(undef, 2n, size(cayley, 2))
    for i in eachindex(A)
        A[i] = BigInt(D[i])
    end
    for i in eachindex(B)
        B[i] = BigInt(cayley[i])
    end
    determinant = exact_solve!(A, B)
    abs(determinant) ≤ lim || throw(OverflowError("Circuit table entries exceed the limit $lim."))
    for ind in indexing
        # we pick every second entry of the circuit
        for (k, l) in enumerate(1:2:2n)
            y = B[l, ind.cayley_index]
            abs(y) ≤ lim || throw(OverflowError("Circuit table entries exceed the limit $lim."))
            table[ind.cayley_index, k] = Int64(determinant < 0 ? -y : y)
        end
    end
    return Int64(abs(determinant))
end

function mixed_cell_submatrix(C::Matrix, indexing::CayleyIndexing, mixed_cell_indices)
    return mixed_cell_submatrix!(
        similar(C, size(C, 1), size(C, 1)),
        C,
        indexing,
        mixed_cell_indices,
    )
end
function mixed_cell_submatrix!(D, C::Matrix, indexing::CayleyIndexing, mixed_cell_indices)
    j = 1
    for i in 1:nconfigurations(indexing)
        aᵢ, bᵢ = mixed_cell_indices[i]
        for k in 1:size(C, 1)
            D[k, j] = C[k, indexing[i, aᵢ]]
            D[k, j + 1] = C[k, indexing[i, bᵢ]]
        end
        j += 2
    end
    return D
end

Base.@propagate_inbounds function is_valid_inquality(M::MixedCellTable, I::CayleyIndex)
    aᵢ, bᵢ = M.indices[I.config_index]
    return aᵢ != I.col_index && bᵢ != I.col_index
end

"""
    circuit_first(cell::MixedCellTable, ineq::CayleyIndex, configuration::Integer)

Return the first entry of the circuit corresponding to the given configuration.
"""
Base.@propagate_inbounds function circuit_first(
        cell::MixedCellTable,
        ineq::CayleyIndex,
        i::Integer,
    )
    return cell.circuit_table[ineq.cayley_index, i]
end

"""
    circuit_second(cell::MixedCellTable, ineq::CayleyIndex, configuration::Integer)

Return the second entry of the circuit corresponding to the given configuration.
"""
Base.@propagate_inbounds function circuit_second(
        cell::MixedCellTable,
        ineq::CayleyIndex,
        i::Integer,
    )
    return if i == ineq.config_index
        cell.volume - cell.circuit_table[ineq.cayley_index, i]
    else
        -cell.circuit_table[ineq.cayley_index, i]
    end
end

"""
    inequality_coordinate(cell::MixedCellTable, ineq::CayleyIndex, coord::CayleyIndex)
    inequality_coordinate(cell::MixedCellTable, ineq::CayleyIndex, i, j)

Get the coordinate given by `coord` of the mixed cell cone inequality given by `ineq`.
"""
Base.@propagate_inbounds function inequality_coordinate(
        cell::MixedCellTable,
        ineq::CayleyIndex,
        coord::CayleyIndex,
    )
    return inequality_coordinate(cell, ineq, coord.config_index, coord.col_index)
end
Base.@propagate_inbounds function inequality_coordinate(
        cell::MixedCellTable,
        ineq::CayleyIndex,
        i::Integer,
        j::Integer,
    )
    aᵢ, bᵢ = cell.indices[i]
    return if i == ineq.config_index && j == ineq.col_index
        -cell.volume
    elseif j == aᵢ
        circuit_first(cell, ineq, i)
    elseif j == bᵢ
        circuit_second(cell, ineq, i)
    else
        zero(cell.volume)
    end
end

Base.@propagate_inbounds function inequality_coordinates(
        cell::MixedCellTable,
        ineq1,
        ineq2,
        coord...,
    )
    return inequality_coordinate(cell, ineq1, coord...),
        inequality_coordinate(cell, ineq2, coord...)
end

function inequality(cell::MixedCellTable, ineq::CayleyIndex)
    return [inequality_coordinate(cell, ineq, coord.config_index, coord.col_index) for coord in cell.indexing]
end

"""
    compute_inequality_dots!(cell::MixedCellTable, τ)

Compute the dot product of all inequalities with `τ` and store in `result`.
"""
function compute_inequality_dots!(
        cell::MixedCellTable{T, D},
        τ,
        τ_bound = typemax(Int64),
    ) where {T, D}
    # Traversers only use a table type for which the dot products fit D
    cell.dot_bound < typemax(D) || throw_dot_overflow()
    if cell.dot_bound < typemax(T) && τ_bound ≤ typemax(T)
        _compute_dot!(cell.dot_low, cell, τ, T)
        @inbounds for k in eachindex(cell.dot)
            cell.dot[k] = cell.dot_low[k]
        end
    else
        _compute_dot!(cell.dot, cell, τ, D)
    end
    return cell
end

@noinline throw_dot_overflow() =
    throw(OverflowError("Dot products of the mixed cell cone inequalities overflow."))

function _compute_dot!(result, cell, τ, ::Type{T}) where {T <: Integer}
    n, m = nconfigurations(cell.indexing), ncolumns(cell.indexing)
    # We do the accumulation in a higher precision in order to catch overflows.
    @inbounds for k in 1:m
        result[k] = -cell.volume * T(τ[k])
    end

    @inbounds for i in 1:n
        aᵢ, bᵢ = cell.indices[i]
        τ_aᵢ = τ[cell.indexing[i, aᵢ]]
        τ_bᵢ = τ[cell.indexing[i, bᵢ]]
        τᵢ = T(τ_aᵢ) - T(τ_bᵢ)

        if !iszero(τᵢ)
            for k in 1:m
                result[k] += cell.circuit_table[k, i] * τᵢ
            end
        end

        v_τ_bᵢ = cell.volume * T(τ_bᵢ)
        if !iszero(v_τ_bᵢ)
            for k in configuration(cell.indexing, i)
                result[k] += v_τ_bᵢ
            end
        end
    end

    # Correct our result for the bad indices
    @inbounds for i in 1:n
        aᵢ, bᵢ = cell.indices[i]
        result[cell.indexing[i, aᵢ]] = zero(T)
        result[cell.indexing[i, bᵢ]] = zero(T)
    end
    return result
end

"""
    inequality_dot(cell::MixedCellTable, ineq::CayleyIndex, τ)

Compute the dot product of the given inequality with `τ` in `Int128`.
"""
@inline function _inequality_dot_unchecked(cell::MixedCellTable, ineq::CayleyIndex, τ, ::Type{D}) where {D <: Signed}
    vol = D(cell.volume)
    dot = -vol * D(τ[ineq.cayley_index])
    @inbounds for i in 1:length(cell.indices)
        aᵢ, bᵢ = cell.indices[i]
        τ_aᵢ, τ_bᵢ = D(τ[cell.indexing[i, aᵢ]]), D(τ[cell.indexing[i, bᵢ]])
        dot += D(cell.circuit_table[ineq.cayley_index, i]) * (τ_aᵢ - τ_bᵢ)
        if i == ineq.config_index
            dot += vol * τ_bᵢ
        end
    end
    return dot
end

# For MixedCellTable{Int32} with Int32/Int64 weights: |vol|, |c| < 2^30 and |τ| < 2^63,
# so each term is < 2^94 ≪ 2^127 and Int128 cannot overflow.
function inequality_dot(cell::MixedCellTable{Int32}, ineq::CayleyIndex, τ::Union{Vector{Int32}, Vector{Int64}})
    return _inequality_dot_unchecked(cell, ineq, τ, Int128)
end
function inequality_dot(cell::MixedCellTable, ineq::CayleyIndex, τ)
    vol = Int128(cell.volume)
    dot = (-vol) ⊙ Int128(τ[ineq.cayley_index])
    @inbounds for i in 1:length(cell.indices)
        aᵢ, bᵢ = cell.indices[i]
        τ_aᵢ, τ_bᵢ = Int128(τ[cell.indexing[i, aᵢ]]), Int128(τ[cell.indexing[i, bᵢ]])
        Δτ = τ_aᵢ ⊖ τ_bᵢ
        dot = dot ⊕ (Int128(cell.circuit_table[ineq.cayley_index, i]) ⊙ Δτ)
        if i == ineq.config_index
            dot = dot ⊕ (vol ⊙ τ_bᵢ)
        end
    end
    return dot
end

"""
    first_violated_inequality(mixed_cell::MixedCellTable, τ::Vector, ord::TermOrdering)

Compute the first violated inequality in the given mixed cell with respect to the given
term ordering and the target weight vector `τ`.
"""
function first_violated_inequality(
        mixed_cell::MixedCellTable{T, D},
        τ::Vector,
        ord::TermOrdering,
        τ_bound::Integer,
    ) where {T, D}
    empty = true
    best_index = first(mixed_cell.indexing)
    best_dot = zero(D)

    compute_inequality_dots!(mixed_cell, τ, τ_bound)
    @inbounds for I in mixed_cell.indexing
        dot_I = mixed_cell.dot[I.cayley_index]
        if dot_I < 0 # && is_valid_inquality(mixed_cell, I)
            # TODO: Can we avoid this check sometimes? Yes if we have lex order
            if empty || circuit_less(mixed_cell, best_index, dot_I, I, best_dot, ord)
                empty = false
                best_index = I
                best_dot = dot_I
            end
        end
    end

    empty && return nothing

    return best_index
end

# An inequality c is violated if ⟨c,τ⟩ < 0, or ⟨c,τ⟩ = 0 and ⟨c,r⟩ < 0.
function first_violated_inequality(
        cell::MixedCellTable{T, D},
        τ::Vector,
        ord::RefinedTarget,
        τ_bound::Integer,
    ) where {T, D}
    compute_inequality_dots!(cell, τ, τ_bound)
    r_dot_bound = _dot_bound_i128(cell, ord.r_bound)
    use_r64 = r_dot_bound < typemax(Int64)
    use_r128_fast = !use_r64 && r_dot_bound < typemax(Int128)
    found = false
    best = first(cell.indexing)
    best_τ, best_r = zero(D), zero(Int128)
    @inbounds for I in cell.indexing
        dot_τ = cell.dot[I.cayley_index]
        dot_τ > 0 && continue
        if iszero(dot_τ)
            # only here r decides, so only here its dot product is needed
            is_valid_inquality(cell, I) || continue
            dot_r = if use_r64
                Int128(_inequality_dot_unchecked(cell, I, ord.r, Int64))
            elseif use_r128_fast
                _inequality_dot_unchecked(cell, I, ord.r, Int128)
            else
                inequality_dot(cell, I, ord.r)
            end
            dot_r < 0 || continue
        else
            dot_r = zero(Int128)
        end
        # The inequality is scaled by λ = M * dot_τ + dot_r. Unless both τ parts are zero
        # they decide since two different scaled circuits are never equal.
        better = if !found
            true
        elseif !iszero(dot_τ) || !iszero(best_τ)
            circuit_less(cell, best, dot_τ, I, best_τ, ord.tiebreaker)
        else
            circuit_less(cell, best, dot_r, I, best_r, ord.tiebreaker)
        end
        if better
            found = true
            best, best_τ, best_r = I, dot_τ, dot_r
        end
    end
    return found ? best : nothing
end

"""
    exact_mul(λ, c)

Compute `λ * c` without overflow.
"""
@inline exact_mul(λ::Int64, c::Int32) = widemul(λ, Int64(c))
@inline function exact_mul(λ::Integer, c::Integer)
    p, overflow = Base.Checked.mul_with_overflow(Int128(λ), Int128(c))
    return overflow ? big(λ) * big(c) : p
end

"""
    circuit_less(cell::MixedCellTable, ind₁::CayleyIndex, λ₁, ind₂::CayleyIndex, λ₂, ord::DotOrdering)

Decicdes whether `λ₁c[ind₁] ≺ λ₂c[ind₂]` where ≺ is the ordering given by `ord`.
"""
@inline function circuit_less(
        cell::MixedCellTable,
        ind₁::CayleyIndex,
        λ₁::Integer,
        ind₂::CayleyIndex,
        λ₂::Integer,
        ord::DotOrdering,
    )
    a = exact_mul(λ₁, inequality_dot(cell, ind₁, ord.w))
    b = exact_mul(λ₂, inequality_dot(cell, ind₂, ord.w))
    return a == b ? circuit_less(cell, ind₁, λ₁, ind₂, λ₂, ord.tiebraker) : a < b
end

@inline function circuit_less(
        cell::MixedCellTable,
        ind₁::CayleyIndex,
        λ₁::Integer,
        ind₂::CayleyIndex,
        λ₂::Integer,
        ord::LexicographicOrdering,
    )
    @inbounds for i in 1:length(cell.indices)
        aᵢ, bᵢ = cell.indices[i]
        # Optimize for the common case
        if i ≠ ind₁.config_index && i ≠ ind₂.config_index
            c₁_aᵢ = cell.circuit_table[ind₁.cayley_index, i]
            c₂_aᵢ = cell.circuit_table[ind₂.cayley_index, i]
            λc₁, λc₂ = exact_mul(λ₁, c₁_aᵢ), exact_mul(λ₂, c₂_aᵢ)
            if λc₁ ≠ λc₂
                # we have c₁_aᵢ=-c₁_bᵢ and c₂_aᵢ =-c₂_bᵢ
                if aᵢ < bᵢ
                    return λc₁ < λc₂
                else
                    return λc₁ > λc₂
                end
            else
                continue
            end
        end

        sorted, n = begin
            if ind₁.config_index == ind₂.config_index == i
                swapsort4(aᵢ, bᵢ, ind₁.col_index, ind₂.col_index), 4
            elseif ind₁.config_index == i
                swapsort4(aᵢ, bᵢ, ind₁.col_index), 3
            elseif ind₂.config_index == i
                swapsort4(aᵢ, bᵢ, ind₂.col_index), 3
            else # Don't remove this branch there is a compiler
                # bug which would result in a wrong behaviour
                swapsort4(aᵢ, bᵢ), 2
            end
        end
        for k in 1:n
            j = sorted[k]
            c₁, c₂ = inequality_coordinates(cell, ind₁, ind₂, i, j)
            λc₁, λc₂ = exact_mul(λ₁, c₁), exact_mul(λ₂, c₂)

            if λc₁ < λc₂
                return true
            elseif λc₁ > λc₂
                return false
            end
        end
    end
    return false
end

"""
    swapsort4(a, b)
    swapsort4(a, b, c)
    swapsort4(a, b, c, d)

Sorting networks to sort 2, 3, and 4 elements. Always returns a tuple with 4 elements,
where if necessary the tuple is padded with zeros.
"""
@inline function swapsort4(a, b)
    a, b = minmax(a, b)
    return (a, b, zero(a), zero(a))
end
@inline function swapsort4(a, b, c)
    b, c = minmax(b, c)
    a, c = minmax(a, c)
    a, b = minmax(a, b)
    return (a, b, c, zero(a))
end
@inline function swapsort4(a, b, c, d)
    a, b = minmax(a, b)
    c, d = minmax(c, d)
    a, c = minmax(a, c)
    b, d = minmax(b, d)
    b, c = minmax(b, c)
    return (a, b, c, d)
end


@enum Exchange begin
    exchange_first
    exchange_second
end

"""
    exchange_column!(cell::MixedCellTable, exchange::Exchange, ineq::CayleyIndex, τ_bound::Integer)

Exchange either the first or second column (depending on `exchange`) in the
configuration defined by `ineq` with the column defined in `ineq`.
Returns `false` without changing the cell if the new entries would exceed
[`table_limit`](@ref).
"""
function exchange_column!(
        cell::MixedCellTable{T},
        exchange::Exchange,
        ineq::CayleyIndex,
        τ_bound,
        limit::T = table_limit(T),
    ) where {T}
    U = unsigned(widen(T))
    rotated_column, rotated_in_ineq = cell.rotated_column, cell.rotated_in_ineq
    table, table_col_bound = cell.circuit_table, cell.table_col_bound
    i = ineq.config_index
    n, m = nconfigurations(cell.indexing), ncolumns(cell.indexing)

    @inbounds begin
        d = circuit(cell, exchange, ineq, i)
        # |d| is the new volume
        abs(d) ≤ limit || return false
        # Read out the inequality associated to the column we want to rotate in
        r_bound = zero(T)
        for k in 1:n
            rotated_in_ineq[k] = flipsign(cell.circuit_table[ineq.cayley_index, k], d)
            r_bound = max(r_bound, abs(rotated_in_ineq[k]))
        end
        if exchange == exchange_first
            rotated_in_ineq[i] = rotated_in_ineq[i] ⊖ flipsign(cell.volume, d)
            r_bound = max(r_bound, abs(rotated_in_ineq[i]))
        end

        if exchange == exchange_first
            # equivalent to
            #  for ind in cell.indexing
            #    rotated_column[ind.cayley_index] = -circuit_first(ind, i)
            #  end
            for k in 1:m
                rotated_column[k] = -cell.circuit_table[k, i]
            end
        else # exchange == exchange_second
            # equivalent to
            #  for ind in cell.indexing
            #    rotated_column[ind.cayley_index] = -circuit_second(ind, i)
            #  end
            for k in 1:m
                rotated_column[k] = cell.circuit_table[k, i]
            end
            for k in configuration(cell.indexing, i)
                rotated_column[k] = rotated_column[k] ⊖ cell.volume
            end
        end

        # bound on |rotated_column|: for exchange_second it is c - volume in configuration i
        rc_bound = U(table_col_bound[i])
        if exchange == exchange_second
            rc_bound += U(abs(cell.volume))
        end
        table_update_fits(cell, d, r_bound, rc_bound, limit) || return false
        table_update!(cell, d, rc_bound)

        #  the violated ineq is now an ineq at the old index
        if exchange == exchange_first
            rotated_out = CayleyIndex(i, first(cell.indices[i]), ineq.offset)
        else
            rotated_out = CayleyIndex(i, last(cell.indices[i]), ineq.offset)
        end

        for k in 1:n
            v = -flipsign(rotated_in_ineq[k], d)
            if exchange == exchange_first && k == i
                v += d
            end
            table[rotated_out.cayley_index, k] = v
            table_col_bound[k] = max(table_col_bound[k], abs(v))
        end

        cell.volume = abs(d)
        cell.indices[i] = begin
            if exchange == exchange_first
                (ineq.col_index, last(cell.indices[i]))
            else # exchange == exchange_second
                (first(cell.indices[i]), ineq.col_index)
            end
        end

    end # end inbounds

    # update dot bound since table_col_bound changed
    compute_dot_bound!(cell, τ_bound)

    return true
end
function exchange_column(
        cell::MixedCellTable,
        exchange::Exchange,
        ineq::CayleyIndex,
        τ_bound,
    )
    new_cell = copy(cell)
    exchange_column!(new_cell, exchange, ineq, τ_bound) ||
        throw(OverflowError("Circuit table entries exceed $(eltype(cell.circuit_table))."))
    return new_cell
end

function reverse_index(ineq::CayleyIndex, cell::MixedCellTable, exchange::Exchange)
    if exchange == exchange_first
        j = first(cell.indices[ineq.config_index])
    else # exchange == exchange_second
        j = last(cell.indices[ineq.config_index])
    end
    return CayleyIndex(ineq.config_index, j, ineq.offset)
end

Base.@propagate_inbounds function circuit(
        cell::MixedCellTable,
        exchange::Exchange,
        ineq::CayleyIndex,
        i,
    )
    return if exchange == exchange_first
        circuit_first(cell, ineq, i)
    else # exchange == exchange_second
        circuit_second(cell, ineq, i)
    end
end

"""
    table_update_fits(cell::MixedCellTable, d, r_bound, rc_bound)

Checks whether all entries computed by `table_update!` are bounded by [`table_limit`](@ref).
`r_bound` and `rc_bound` bound the absolute values of `rotated_in_ineq` and `rotated_column`.
"""
function table_update_fits(cell::MixedCellTable{T}, d, r_bound, rc_bound, limit::T = table_limit(T)) where {T}
    W = widen(T)
    U = unsigned(W)
    rotated_column, rotated_in_ineq = cell.rotated_column, cell.rotated_in_ineq
    table, table_col_bound = cell.circuit_table, cell.table_col_bound
    vol = flipsign(cell.volume, d)
    # each new entry is (d * table[k, i] + rotated_in_ineq[i] * rotated_column[k]) / vol
    safe_bound = U(limit) * U(abs(vol))
    d_bound = U(abs(d))
    # common case: a bound for all columns at once suffices
    d_bound * U(cell.max_col_bound) + U(r_bound) * rc_bound ≤ safe_bound && return true
    m, n = size(table)
    @inbounds for i in Base.OneTo(n)
        rᵢ = rotated_in_ineq[i]
        upper_bound = d_bound * U(table_col_bound[i]) + U(abs(rᵢ)) * rc_bound
        upper_bound ≤ safe_bound && continue
        # The bound is too pessimistic, check the actual entries.
        # The computation in W is exact since upper_bound < typemax(W).
        vol⁻¹ = MultiplicativeInverse(W(vol))
        r̂ᵢ = W(rᵢ) * vol⁻¹.p_inv
        d̂ = W(d) * vol⁻¹.p_inv
        max_el = zero(W)
        for k in Base.OneTo(m)
            v = shift!(d̂ * W(table[k, i]) + r̂ᵢ * W(rotated_column[k]), vol⁻¹)
            max_el = max(max_el, abs(v))
        end
        max_el ≤ limit || return false
    end
    return true
end

@inline function table_update!(cell::MixedCellTable{T}, d, rc_bound) where {T}
    W = widen(T)
    U = unsigned(W)
    rotated_column, rotated_in_ineq = cell.rotated_column, cell.rotated_in_ineq
    table, table_col_bound = cell.circuit_table, cell.table_col_bound

    d_bound = U(abs(d))

    m, n = size(table)

    vol⁻¹ = MultiplicativeInverse(flipsign(cell.volume, d))
    @inbounds for i in Base.OneTo(n)
        rᵢ = rotated_in_ineq[i] # we need to manual hoist this out of the loop
        # computation in U -> no overflow possible
        upper_bound = d_bound * U(table_col_bound[i]) + U(abs(rᵢ)) * rc_bound
        # Can compute everything in T since we divide early
        if upper_bound < U(typemax(T)) * U(abs(vol⁻¹.p))
            min_el = max_el = zero(T)
            r̂ᵢ = rᵢ * vol⁻¹.p_inv
            d̂ = d * vol⁻¹.p_inv
            # avoid shift
            if needs_shift(vol⁻¹)
                for k in Base.OneTo(m)
                    v = shift!(d̂ * table[k, i] + r̂ᵢ * rotated_column[k], vol⁻¹)
                    table[k, i] = v
                    min_el, max_el = min(min_el, v), max(max_el, v)
                end
            else
                for k in Base.OneTo(m)
                    v = (d̂ * table[k, i] + r̂ᵢ * rotated_column[k])
                    table[k, i] = v
                    min_el, max_el = min(min_el, v), max(max_el, v)
                end
            end
            table_col_bound[i] = max(-min_el, max_el)
        else
            min_el_W = max_el_W = zero(W)
            vol⁻¹_W = MultiplicativeInverse(W(flipsign(cell.volume, d)))
            r̂ᵢ_W = W(rᵢ) * vol⁻¹_W.p_inv
            d̂_W = W(d) * vol⁻¹_W.p_inv
            # avoid shift
            if needs_shift(vol⁻¹)
                for k in Base.OneTo(m)
                    v = shift!(d̂_W * W(table[k, i]) + r̂ᵢ_W * W(rotated_column[k]), vol⁻¹_W)
                    # truncating to not loose vectorization, table_update_fits checked that v fits
                    table[k, i] = v % T
                    min_el_W, max_el_W = min(min_el_W, v), max(max_el_W, v)
                end
            else
                for k in Base.OneTo(m)
                    v = (d̂_W * W(table[k, i]) + r̂ᵢ_W * W(rotated_column[k]))
                    table[k, i] = v % T
                    min_el_W, max_el_W = min(min_el_W, v), max(max_el_W, v)
                end
            end
            table_col_bound[i] = T(max(-min_el_W, max_el_W))
        end
    end
    return table
end

##############
# TRAVERSERS #
##############
abstract type AbstractTraverser end

#######################
# Mixed Cell Table Traverser
#######################

@enum MixedCellTableUpdates begin
    update_first
    update_second
    update_first_and_second
    no_update
end

"""
    cell_updates(cell::MixedCellTable, violated_ineq::CayleyIndex)

Compute the updates to the given mixed cell for the first violated inequality.
This doesn't update anything yet but gives a plan what needs to be changed.
This follows the reverse search rule outlined in section 6.2.
"""
function cell_updates(cell::MixedCellTable, index::CayleyIndex)
    i = index.config_index
    @inbounds aᵢ, bᵢ = cell.indices[i]
    γᵢ = index.col_index

    @inbounds c_aᵢ = inequality_coordinate(cell, index, index.config_index, aᵢ)
    @inbounds c_bᵢ = inequality_coordinate(cell, index, index.config_index, bᵢ)
    @inbounds c_γᵢ = inequality_coordinate(cell, index, index.config_index, γᵢ)

    return if c_aᵢ > 0 && c_bᵢ > 0
        update_first_and_second
    elseif c_aᵢ > 0 && c_bᵢ == 0
        update_first
    elseif c_aᵢ == 0 && c_bᵢ > 0
        update_second
    elseif c_aᵢ > 0 && c_bᵢ < 0 && bᵢ < γᵢ
        update_first
    elseif c_aᵢ < 0 && c_bᵢ > 0 && aᵢ < γᵢ
        update_second
    else
        no_update
    end
end

struct SearchTreeVertex
    index::CayleyIndex
    reverse_index::CayleyIndex
    exchange::Exchange
    update::MixedCellTableUpdates
    back::Bool
end

function SearchTreeVertex(
        cell::MixedCellTable,
        index::CayleyIndex,
        exchange::Exchange,
        update,
        back = false,
    )
    return SearchTreeVertex(index, reverse_index(index, cell, exchange), exchange, update, back)
end

function Base.show(io::IO, v::SearchTreeVertex)
    return print(
        io,
        "SearchTreeVertex(index=$(v.index), reverse_index=$(v.reverse_index), $(v.exchange), $(v.update), back=$(v.back))",
    )
end

function back(v::SearchTreeVertex)
    return SearchTreeVertex(v.index, v.reverse_index, v.exchange, v.update, true)
end

function exchange_column!(cell::MixedCellTable{T}, v::SearchTreeVertex, τ_bound, limit::T = table_limit(T)) where {T}
    return exchange_column!(cell, v.exchange, v.index, τ_bound, limit)
end

function reverse_exchange_column!(cell::MixedCellTable{T}, v::SearchTreeVertex, τ_bound, limit::T = table_limit(T)) where {T}
    return exchange_column!(cell, v.exchange, v.reverse_index, τ_bound, limit)
end

"""
    MixedCellTableTraverser

Traverses the mixed cells reachable from a start cell. The current mixed cell is stored with an
`Int32` circuit table (`cell32`) or an `Int64` circuit table (`cell64`). The traverser switches
to `Int64` when an exchange would exceed `limit32` (guaranteeing both `Int32` circuit entries
and `Int64` dot products) and back to `Int32` once all entries are small again.
"""
mutable struct MixedCellTableTraverser{Ord <: TermOrdering} <: AbstractTraverser
    # allocated on first use, see cell32! and cell64!
    cell32::Union{Nothing, MixedCellTable{Int32, Int64}}
    cell64::Union{Nothing, MixedCellTable{Int64, Int128}}
    # true if cell64 holds the current mixed cell
    use64::Bool
    # Int32 tables are used while entries stay ≤ limit32 (so dot products fit Int64)
    allow32::Bool
    limit32::Int32
    # don't switch back to Int32 before an exchange in Int64 succeeded
    just_upgraded::Bool
    cayley::Matrix{Int32}
    target::Vector{Int64}
    target_bound::Int64
    ord::Ord
    search_tree::Vector{SearchTreeVertex}
    started::Bool
end

function MixedCellTableTraverser(
        mixed_cell::MixedCellTable,
        cayley::Matrix,
        target,
        ord = LexicographicOrdering(),
    )
    τ = convert(Vector{Int64}, target)
    τ_bound = isempty(τ) ? zero(Int64) : Int64(maximum(x -> abs(Int128(x)), τ))
    A = convert(Matrix{Int32}, cayley)
    # see compute_dot_bound!: need 2 * τ_bound * (n + 1) * limit32 < typemax(Int64)
    n = Int128(nconfigurations(mixed_cell.indexing))
    limit32_i128 = if iszero(τ_bound)
        Int128(table_limit(Int32))
    else
        min(Int128(table_limit(Int32)), fld(Int128(typemax(Int64)) - 1, 2 * Int128(τ_bound) * (n + 1)))
    end
    limit32 = Int32(limit32_i128)
    allow32 = limit32 > 0
    use64 = mixed_cell isa MixedCellTable{Int64}
    traverser = MixedCellTableTraverser{typeof(ord)}(
        use64 ? nothing : mixed_cell,
        use64 ? mixed_cell : nothing,
        use64,
        allow32,
        limit32,
        false,
        A,
        τ,
        τ_bound,
        ord,
        SearchTreeVertex[],
        false,
    )
    compute_bounds!(mixed_cell, τ_bound)
    tb = table_bound(mixed_cell)
    tb ≤ table_limit(Int64) ||
        throw(OverflowError("Circuit table entries exceed the supported range of Int64."))
    if !use64 && (!allow32 || tb > limit32)
        upgrade!(traverser)
        traverser.just_upgraded = false
    elseif use64 && allow32 && tb ≤ limit32
        downgrade!(traverser)
    end
    return traverser
end

function cell32!(T::MixedCellTableTraverser)
    if T.cell32 === nothing
        C = T.cell64::MixedCellTable{Int64, Int128}
        T.cell32 = MixedCellTable{Int32}(C.indices, T.cayley, C.indexing; fill_circuit_table = false)
    end
    return T.cell32::MixedCellTable{Int32, Int64}
end
function cell64!(T::MixedCellTableTraverser)
    if T.cell64 === nothing
        C = T.cell32::MixedCellTable{Int32, Int64}
        T.cell64 = MixedCellTable{Int64}(C.indices, T.cayley, C.indexing; fill_circuit_table = false)
    end
    return T.cell64::MixedCellTable{Int64, Int128}
end

mixed_cell(T::MixedCellTableTraverser) =
    T.use64 ? T.cell64::MixedCellTable{Int64, Int128} : T.cell32::MixedCellTable{Int32, Int64}

# The only conversion between the two table types. All other functions with two tables
# work on tables of the same type.
function copy_cell!(B::MixedCellTable, A::MixedCellTable, τ_bound)
    copyto!(B.indices, A.indices)
    B.volume = A.volume
    copyto!(B.circuit_table, A.circuit_table)
    copyto!(B.table_col_bound, A.table_col_bound)
    compute_dot_bound!(B, τ_bound)
    return B
end

function upgrade!(T::MixedCellTableTraverser)
    T.use64 && throw(OverflowError("Circuit table entries exceed the supported range of Int64."))
    current_cell64!(T)
    T.use64 = T.just_upgraded = true
    return T
end

function downgrade!(T::MixedCellTableTraverser)
    current_cell32!(T)
    T.use64 = false
    return T
end

# The current mixed cell as Int32 or Int64 table. The table which is not in use serves as buffer.
function current_cell32!(T::MixedCellTableTraverser)
    cell = cell32!(T)
    T.use64 && copy_cell!(cell, T.cell64::MixedCellTable{Int64, Int128}, T.target_bound)
    return cell
end
function current_cell64!(T::MixedCellTableTraverser)
    cell = cell64!(T)
    T.use64 || copy_cell!(cell, T.cell32::MixedCellTable{Int32, Int64}, T.target_bound)
    return cell
end

fits32(T::MixedCellTableTraverser) = table_bound(mixed_cell(T)) ≤ table_limit(Int32)

# Switch back to Int32 only with some headroom to avoid switching back and forth
function can_downgrade(T::MixedCellTableTraverser)
    return T.allow32 && !T.just_upgraded && table_bound(mixed_cell(T)) ≤ (T.limit32 >> 3)
end

function add_vertex!(search_tree, cell, ineq)
    updates = cell_updates(cell, ineq)

    if updates == update_first_and_second
        push!(search_tree, SearchTreeVertex(cell, ineq, exchange_first, updates))
    elseif updates == update_first
        push!(search_tree, SearchTreeVertex(cell, ineq, exchange_first, updates))
    elseif updates == update_second
        push!(search_tree, SearchTreeVertex(cell, ineq, exchange_second, updates))
    else # no_update
        return false
    end
    return true
end

@enum TraversalStep begin
    step_cell
    step_complete
    step_upgrade
    step_downgrade
end

function next_cell!(traverser::MixedCellTableTraverser)
    while true
        step = if traverser.use64
            next_cell!(traverser, traverser.cell64::MixedCellTable{Int64, Int128})
        else
            next_cell!(traverser, traverser.cell32::MixedCellTable{Int32, Int64})
        end
        if step == step_upgrade
            upgrade!(traverser)
        elseif step == step_downgrade
            downgrade!(traverser)
        else
            return step == step_complete
        end
    end
    return
end

# Returns step_upgrade or step_downgrade before an exchange to continue with the other cell.
function next_cell!(traverser::MixedCellTableTraverser, cell::MixedCellTable{T}) where {T}
    search_tree = traverser.search_tree
    τ, τ_bound, ord = traverser.target, traverser.target_bound, traverser.ord
    limit = T === Int32 ? traverser.limit32 : table_limit(T)

    if !traverser.started
        traverser.started = true
        ineq = first_violated_inequality(cell, τ, ord, τ_bound)
        # Handle case that we have nothing to do
        if ineq === nothing
            return step_cell
        else
            add_vertex!(search_tree, cell, ineq)
        end
    end

    while !isempty(search_tree)
        T == Int64 && can_downgrade(traverser) && return step_downgrade
        v = search_tree[end]
        if v.back
            reverse_exchange_column!(cell, v, τ_bound, limit) || return step_upgrade
            traverser.just_upgraded = false
            pop!(search_tree)

            if v.update == update_first_and_second && v.exchange == exchange_first
                push!(
                    search_tree,
                    SearchTreeVertex(cell, v.index, exchange_second, v.update),
                )
            elseif !isempty(search_tree)
                search_tree[end] = back(search_tree[end])
            end
        else
            exchange_column!(cell, v, τ_bound, limit) || return step_upgrade
            traverser.just_upgraded = false

            ineq = first_violated_inequality(cell, τ, ord, τ_bound)
            if ineq === nothing
                search_tree[end] = back(search_tree[end])
                return step_cell
            else
                vertex_added = add_vertex!(search_tree, cell, ineq)
                if !vertex_added
                    search_tree[end] = back(search_tree[end])
                end
            end
        end
    end
    traverser.started = false
    return step_complete
end

#########################
# Total Degree Homotopy #
#########################

# The support `A` with n + 1 additional columns in front, 0 and scale * eᵢ.
function pad_support(A::Matrix{T}, scale) where {T}
    n, m = size(A)
    padded = zeros(T, n, n + 1 + m)
    for i in 1:n
        padded[i, i + 1] = scale
    end
    copyto!(padded, n * (n + 1) + 1, A, 1, length(A))
    return padded
end

# The lifting of `ncolumns` columns, -1 for the n + 1 columns starting at each of `starts`.
function padding_lifting(::Type{T}, n, ncolumns, starts) where {T}
    τ = zeros(T, ncolumns)
    for start in starts, j in start:(start + n)
        τ[j] = -one(T)
    end
    return τ
end

struct TotalDegreeTraverser <: AbstractTraverser
    traverser::Union{Nothing, MixedCellTableTraverser{LexicographicOrdering}}
end

TotalDegreeTraverser(As::Vector{<:AbstractMatrix{<:Integer}}) =
    TotalDegreeTraverser(convert(Vector{Matrix{Int32}}, As))
function TotalDegreeTraverser(As::Vector{Matrix{Int32}})
    _has_zero_dimensional_support(As) && return TotalDegreeTraverser(nothing)
    n = size(As[1], 1)
    # construct padded cayley matrix
    A = cayley(Matrix{Int32}[pad_support(Aᵢ, degree(Aᵢ)) for Aᵢ in As])

    # τ is the vector with an entry of each column in A having entries
    # indexed by one of the additional columns equal to -1 and 0 otherwise
    starts, column_counts = Int[], Int[]
    for Aᵢ in As
        push!(starts, sum(column_counts) + 1)
        push!(column_counts, n + 1 + size(Aᵢ, 2))
    end
    τ = padding_lifting(eltype(A), n, size(A, 2), starts)

    # We start with only one mixed cell
    # In the paper it's stated to use [(i, i+1) for i in 1:n]
    # But this seems to be wrong.
    # Instead if I use the same starting mixed cell as for the regeneration homotopy,
    # [(i, i+1) for i in 1:n]
    # things seem to work.
    cell_indices = NTuple{2, Int}[(i, i + 1) for i in 1:n]
    indexing = CayleyIndexing(column_counts)
    mixed_cell = MixedCellTable{Int64}(cell_indices, A, indexing)
    compute_bounds!(mixed_cell, 1)
    traverser = MixedCellTableTraverser(mixed_cell, A, τ, LexicographicOrdering())
    return TotalDegreeTraverser(traverser)
end

function next_cell!(T::TotalDegreeTraverser)
    tr = T.traverser
    tr === nothing && return true
    complete = next_cell!(tr)
    cell = mixed_cell(tr)
    n = length(cell.indices)
    while !complete
        # ignore all cells where one of the artificial columns is part
        valid_cell = true
        for (aᵢ, bᵢ) in mixed_cell(tr).indices
            if (aᵢ ≤ n + 1 || bᵢ ≤ n + 1)
                valid_cell = false
                break
            end
        end
        if !valid_cell
            complete = next_cell!(tr)
            continue
        end
        return false
    end
    return true
end

function degree(A::Matrix)
    T = eltype(A)
    d = zero(T)
    isempty(A) && return d
    for j in 1:size(A, 2)
        c = A[1, j]
        for i in 2:size(A, 1)
            c = Base.checked_add(c, A[i, j])
        end
        d = max(d, c)
    end
    return d
end

mixed_cell(T::TotalDegreeTraverser) = mixed_cell(T.traverser::MixedCellTableTraverser{LexicographicOrdering})

##########################
# Regeneration Traverser #
##########################

mutable struct RegenerationTraverser <: AbstractTraverser
    traversers::Vector{MixedCellTableTraverser{LexicographicOrdering}}
    stage::Int
end

const MixedCellTableUnion = Union{MixedCellTable{Int32, Int64}, MixedCellTable{Int64, Int128}}

"""
    SharedWork

Valid cells of some stage whose subtrees still need to be traversed,
shared between the tasks of [`parallel_traverse`](@ref).
"""
struct SharedWork
    cells::Vector{Tuple{MixedCellTableUnion, Int}}
    lock::Threads.SpinLock
    queued::Threads.Atomic{Int} # = length(cells)
    idle::Threads.Atomic{Int} # tasks waiting for work
    active::Threads.Atomic{Int} # queued cells and cells in progress
    failed::Threads.Atomic{Bool} # a task threw an exception or requested an early stop
end
SharedWork() = SharedWork(
    Tuple{MixedCellTableUnion, Int}[],
    Threads.SpinLock(),
    Threads.Atomic{Int}(0),
    Threads.Atomic{Int}(0),
    Threads.Atomic{Int}(0),
    Threads.Atomic{Bool}(false),
)

function share!(work::SharedWork, cell::MixedCellTableUnion, stage::Int)
    Threads.atomic_add!(work.active, 1)
    lock(work.lock) do
        push!(work.cells, (cell, stage))
        Threads.atomic_add!(work.queued, 1)
    end
    return nothing
end

function take_work!(work::SharedWork)
    return lock(work.lock) do
        isempty(work.cells) && return nothing
        Threads.atomic_sub!(work.queued, 1)
        pop!(work.cells)
    end
end

RegenerationTraverser(As::Vector{<:AbstractMatrix{<:Integer}}) =
    RegenerationTraverser(convert(Vector{Matrix{Int32}}, As))
function RegenerationTraverser(As::Vector{Matrix{Int32}})
    _has_zero_dimensional_support(As) &&
        return RegenerationTraverser(MixedCellTableTraverser{LexicographicOrdering}[], 0)
    n = size(As[1], 1)
    T = eltype(As[1])
    L = pad_support(zeros(T, n, 0), one(T))

    traversers = map(1:n) do k
        # construct padded cayley matrix
        systems = As[1:(k - 1)]
        push!(systems, pad_support(As[k], degree(As[k])))
        for i in (k + 1):n
            push!(systems, L)
        end

        A = cayley(systems)

        # τ is the vector with an entry of each column in A having entries
        # indexed by one of the additional columns equal to -1 and 0 otherwise
        column_counts = Int[size(system, 2) for system in systems]
        τ = padding_lifting(eltype(A), n, size(A, 2), [sum(column_counts[1:(k - 1)]) + 1])

        # this is only a valid mixed cell of the first mixed cell
        cell_indices = NTuple{2, Int}[(i, i + 1) for i in 1:n]
        indexing = CayleyIndexing(column_counts)
        mixed_cell = MixedCellTable{k == 1 ? Int64 : Int32}(
            cell_indices,
            A,
            indexing;
            # only need to fill circuit table for first
            fill_circuit_table = (k == 1),
        )
        if k == 1
            compute_bounds!(mixed_cell, 1)
        end
        MixedCellTableTraverser(mixed_cell, A, τ)
    end

    return RegenerationTraverser(traversers, 1)
end

# Emits the cells of the last stage reachable from the current cell of stage
# `first_stage - 1` (or from scratch for `first_stage = 1`).
# With `work`, subtrees are handed over to idle tasks, see `parallel_traverse`.
function next_cell!(
        T::RegenerationTraverser,
        first_stage::Int = 1,
        work::Union{Nothing, SharedWork} = nothing,
    )
    isempty(T.traversers) && return true
    @inbounds while T.stage ≥ first_stage
        if work !== nothing && work.failed[]
            T.stage = first_stage
            return true
        end
        complete = next_cell!(T.traversers[T.stage])
        if complete
            T.stage -= 1
            continue
        end

        cell = mixed_cell(T.traversers[T.stage])
        n = length(cell.indices)
        aᵢ, bᵢ = cell.indices[T.stage]
        (aᵢ > n + 1 && bᵢ > n + 1) || continue

        # If last stage then we emit the cell
        if T.stage == n
            return false
        end

        # Another task waits for work, hand over this subtree
        if work !== nothing && !work.failed[] && work.idle[] > work.queued[]
            share!(work, share_copy(cell), T.stage)
            continue
        end

        # Move to the next stage
        regeneration_stage_carry_over!(
            T.traversers[T.stage + 1],
            T.traversers[T.stage],
            T.stage,
        )
        T.stage += 1
    end

    # reset stage
    T.stage = first_stage
    return true
end

"""
    start_subtree!(T::RegenerationTraverser, A::MixedCellTable, stage)

Prepare `T` to traverse the cells of the later stages reachable from the cell `A` of `stage`.
Afterwards call `next_cell!(T, stage + 1)`.
"""
function start_subtree!(T::RegenerationTraverser, A::MixedCellTable, stage::Integer)
    # `A` can be a `share_copy` without buffers, so fill the tables of this traverser
    T_A = T.traversers[stage]
    if A isa MixedCellTable{Int32, Int64}
        copy_cell!(cell32!(T_A), A, T_A.target_bound)
        T_A.use64 = false
    else
        copy_cell!(cell64!(T_A), A::MixedCellTable{Int64, Int128}, T_A.target_bound)
        T_A.use64 = true
    end
    regeneration_stage_carry_over!(T.traversers[stage + 1], T_A, stage)
    T.stage = stage + 1
    return T
end

function regeneration_stage_carry_over!(
        T_B::MixedCellTableTraverser,
        T_A::MixedCellTableTraverser,
        stage::Integer,
    )
    cayley, τ_bound = T_B.cayley, T_B.target_bound
    if T_B.allow32 &&
            fits32(T_A) &&
            regeneration_stage_carry_over!(cell32!(T_B), current_cell32!(T_A), cayley, stage, τ_bound)
        T_B.use64 = false
    elseif regeneration_stage_carry_over!(cell64!(T_B), current_cell64!(T_A), cayley, stage, τ_bound)
        T_B.use64 = true
    else
        throw(OverflowError("Circuit table entries exceed the supported range of Int64."))
    end
    T_B.just_upgraded = false
    return nothing
end

# Returns false if the entries of B would exceed table_limit.
function regeneration_stage_carry_over!(
        B::MixedCellTable{S, D},
        A::MixedCellTable{S, D},
        cayley::Matrix,
        stage::Integer,
        τ_bound,
    ) where {S, D}
    W = widen(S)
    limit = table_limit(S)
    # A is a mixed cell at stage i
    # B will be the mixed cell at stage i + 1
    # A has a linear polynomial (L), i.e., n + 1 columns in the current configuration
    # B has the scaled simplex (d * L) + config matrix
    n = nconfigurations(A.indexing)

    @inbounds d = W(cayley[1, offset(B.indexing, stage + 1) + 2])

    # Make sure that all intermediate results below fit W.
    # The new circuits are sums of n + 1 products of entries of the cayley matrix
    # with entries of A scaled by d.
    κ = 0
    @inbounds for j in configuration(B.indexing, stage + 1)
        κⱼ = 0
        for i in 1:n
            κⱼ += abs(Int(cayley[i, j]))
        end
        κ = max(κ, κⱼ)
    end
    Float64(table_bound(A)) * d * (d + 2κ) < 0.5 * typemax(W) || return false

    vol = W(A.volume) * d
    abs(vol) ≤ limit || return false
    copyto!(B.indices, A.indices)
    shift_indices!(B.indices, n + 1, stage)
    B.volume = vol

    # The circuit tables are nearly identical, A just has for each configuration n+1 rows too much.
    @inbounds for config in 1:n
        B_off = offset(B.indexing, config)
        A_off = offset(A.indexing, config)
        config_cols = ncolumns(B.indexing, config)

        if config == stage + 1
            for k in 1:n
                # We can carry over the circuits for the first part, scaled by d
                # since we scale the volume (except for this configuration)
                s = k == config ? one(W) : d
                c_0k = W(A.circuit_table[A_off + 1, k]) * s
                # We need to compute the circuits for the new config matrix part.
                # We can compute them by using the fact that the first n+1 columns
                # are an affine basis of R^n.
                for j in (n + 2):config_cols
                    b_jk = d * c_0k
                    for i in 1:n
                        b_jk += cayley[i, B_off + j] * (W(A.circuit_table[A_off + i + 1, k]) * s - c_0k)
                    end
                    abs(b_jk) ≤ limit || return false
                    B.circuit_table[B_off + j, k] = b_jk % S
                end
                # we have to multiply by d since we change the system from L to (d * L)
                for j in 1:(n + 1)
                    v = W(A.circuit_table[A_off + j, k]) * s * d
                    abs(v) ≤ limit || return false
                    B.circuit_table[B_off + j, k] = v % S
                end
            end
        else
            # We can simply carry over things
            if config == stage
                A_off += n + 1
            end
            for k in 1:n
                s = k == stage + 1 ? one(W) : d
                if W(A.table_col_bound[k]) * s ≤ limit
                    for j in 1:config_cols
                        B.circuit_table[B_off + j, k] = (W(A.circuit_table[A_off + j, k]) * s) % S
                    end
                else
                    for j in 1:config_cols
                        v = W(A.circuit_table[A_off + j, k]) * s
                        abs(v) ≤ limit || return false
                        B.circuit_table[B_off + j, k] = v % S
                    end
                end
            end
        end
    end
    compute_bounds!(B, τ_bound)
    return true
end

function compute_table_col_bound!(M::MixedCellTable)
    m, n = size(M.circuit_table)
    @inbounds for j in 1:n
        max_el = min_el = zero(eltype(M.circuit_table))
        for i in 1:m
            v = M.circuit_table[i, j]
            max_el = max(max_el, v)
            min_el = min(min_el, v)
        end
        M.table_col_bound[j] = max(-min_el, max_el)
    end
    return M
end

@inline function _dot_bound_i128(M::MixedCellTable, target_bound::Integer)
    n = Int128(nconfigurations(M.indexing))
    # |dot| ≤ |τ|·vol + Σᵢ |cᵢ|·|τ_aᵢ - τ_bᵢ| + vol·|τ_bᵢ| ≤ 2|τ|·(vol + n·max|c|)
    # Saturate to typemax(Int128) on overflow so `dot_bound < typemax(D)` reliably catches it.
    term1, ov1 = Base.Checked.mul_with_overflow(n, Int128(M.max_col_bound))
    term2, ov2 = Base.Checked.add_with_overflow(abs(Int128(M.volume)), term1)
    factor, ov3 = Base.Checked.mul_with_overflow(Int128(2), Int128(target_bound))
    bound, ov4 = Base.Checked.mul_with_overflow(factor, term2)
    return (ov1 || ov2 || ov3 || ov4) ? typemax(Int128) : bound
end

function compute_dot_bound!(M::MixedCellTable, target_bound)
    M.max_col_bound = isempty(M.table_col_bound) ? zero(eltype(M.table_col_bound)) : maximum(M.table_col_bound)
    M.dot_bound = _dot_bound_i128(M, target_bound)
    return M
end

table_bound(M::MixedCellTable) = max(abs(Int128(M.volume)), Int128(M.max_col_bound))

function compute_bounds!(M::MixedCellTable, target_bound)
    compute_table_col_bound!(M)
    return compute_dot_bound!(M, target_bound)
end

mixed_cell(T::RegenerationTraverser) = mixed_cell(T.traversers[end])

################
# Mixed Volume #
################

function _validate_supports(As::Vector{<:Matrix})
    isempty(As) && throw(ArgumentError("Support list cannot be empty."))
    n = length(As)
    for A in As
        size(A, 1) == n ||
            throw(ArgumentError("Number of supports and number of variables doesn't match."))
    end
    return nothing
end

function _validate_lifting(support::Vector{<:Matrix}, lifting::Vector{<:AbstractVector})
    length(lifting) == length(support) ||
        throw(ArgumentError("Number of lifting vectors ($(length(lifting))) does not match number of supports ($(length(support)))."))
    for i in eachindex(support)
        length(lifting[i]) == size(support[i], 2) ||
            throw(ArgumentError("Length of lifting[$i] ($(length(lifting[i]))) does not match number of columns in support[$i] ($(size(support[i], 2)))."))
    end
    return nothing
end

function _has_zero_dimensional_support(As::Vector{<:Matrix})
    for A in As
        m = size(A, 2)
        m < 2 && return true
        all_same = true
        @inbounds for j in 2:m, i in 1:size(A, 1)
            if A[i, j] != A[i, 1]
                all_same = false
                break
            end
        end
        all_same && return true
    end
    return false
end

"""
    normalize_supports(As::Vector{<:AbstractMatrix})

For each support matrix `A` in `As`, translate the columns so that all coordinates are nonnegative.
"""
function normalize_supports(As::Vector{<:AbstractMatrix})
    return map(As) do A
        shifted = Matrix(A)
        for i in axes(shifted, 1)
            shift = zero(eltype(A))
            for j in axes(shifted, 2)
                shift = min(shift, shifted[i, j])
            end
            for j in axes(shifted, 2)
                shifted[i, j] = Base.checked_sub(shifted[i, j], shift)
            end
        end
        shifted
    end
end

traverser(A₁::Matrix, A_rest::Matrix...; kwargs...) = traverser([A₁, A_rest...]; kwargs...)
function traverser(As::Vector{<:Matrix}; algorithm = :regeneration)
    _validate_supports(As)
    As32 = convert(Vector{Matrix{Int32}}, normalize_supports(As))
    return if algorithm == :regeneration
        RegenerationTraverser(As32)
    elseif algorithm == :total_degree
        TotalDegreeTraverser(As32)
    else
        throw(ArgumentError("Unknown `algorithm=$algorithm`. Possible choices are `:regeneration` and `:total_degree`."))
    end
end
traverser(f₁::MP.AbstractPolynomialLike, f_rest::MP.AbstractPolynomialLike...; kwargs...) =
    traverser([f₁, f_rest...]; kwargs...)
function traverser(F::Vector{<:MP.AbstractPolynomialLike}; kwargs...)
    return traverser(support(F); kwargs...)
end

"""
    support(F::Vector{<:MP.AbstractPolynomialLike}, vars=MP.variables(F), T::Type{<:Integer}=Int64)

Compute the support of the polynomial system `F` with the given variables `vars`.
The returned matrices have element type `T` (default `Int64`).
"""
function support(
        F::Vector{<:MP.AbstractPolynomialLike},
        vars = MP.variables(F),
        T::Type{<:Integer} = Int64,
    )
    return map(f -> [convert(T, MP.degree(t, v)) for v in vars, t in MP.terms(f)], F)
end

function _mixed_volume_serial(
        T::AbstractTraverser,
        show_progress::Bool,
        ::Nothing,
    )::Int
    mv = 0
    complete = next_cell!(T)
    p = nothing
    while !complete
        vol = Int(mixed_cell(T).volume)
        mv = Base.checked_add(mv, vol)
        p !== nothing && _noprogress(p, mv)
        complete = next_cell!(T)
    end
    p !== nothing && _noprogress(p)
    return mv
end
function _mixed_volume_serial(
        T::AbstractTraverser,
        show_progress::Bool,
        max_volume::Integer,
    )::Union{Nothing, Int}
    if max_volume < 0
        return nothing
    end
    cap = max_volume > typemax(Int) ? nothing : Int(max_volume)
    mv = 0
    complete = next_cell!(T)
    p = nothing
    while !complete
        vol = Int(mixed_cell(T).volume)
        if cap !== nothing
            new_mv, ov = Base.Checked.add_with_overflow(mv, vol)
            if ov || new_mv > cap
                return nothing
            end
            mv = new_mv
        else
            mv = Base.checked_add(mv, vol)
        end
        p !== nothing && _noprogress(p, mv)
        complete = next_cell!(T)
    end
    p !== nothing && _noprogress(p)
    return mv
end

function _mixed_volume_dispatch(
        As::Vector{<:Matrix},
        algorithm,
        show_progress::Bool,
        threads::Union{Bool, Integer},
        ::Nothing,
    )::Int
    try
        if _use_threads(threads)
            return parallel_mixed_volume(
                As;
                algorithm = algorithm,
                ntasks = _ntasks(threads),
                max_volume = nothing,
            )::Int
        end
        T = traverser(As; algorithm = algorithm)
        return _mixed_volume_serial(T, show_progress, nothing)
    catch e
        if e isa InexactError || e isa OverflowError
            throw(OverflowError("Mixed volume cannot be computed since an integer overflow occurred."))
        else
            rethrow(e)
        end
    end
end
function _mixed_volume_dispatch(
        As::Vector{<:Matrix},
        algorithm,
        show_progress::Bool,
        threads::Union{Bool, Integer},
        max_volume::Integer,
    )::Union{Nothing, Int}
    try
        if _use_threads(threads)
            return parallel_mixed_volume(
                As;
                algorithm = algorithm,
                ntasks = _ntasks(threads),
                max_volume = max_volume,
            )
        end
        T = traverser(As; algorithm = algorithm)
        return _mixed_volume_serial(T, show_progress, max_volume)
    catch e
        if e isa InexactError || e isa OverflowError
            throw(OverflowError("Mixed volume cannot be computed since an integer overflow occurred."))
        else
            rethrow(e)
        end
    end
end

"""
    mixed_volume(F::Vector{<:MP.AbstractPolynomialLike}; show_progress=true, algorithm=:regeneration, threads=false, max_volume=nothing)
    mixed_volume(f₁, f₂, ...; show_progress=true, algorithm=:regeneration, threads=false, max_volume=nothing)
    mixed_volume(𝑨::Vector{<:Matrix}; show_progress=true, algorithm=:regeneration, threads=false, max_volume=nothing)
    mixed_volume(A₁, A₂, ...; show_progress=true, algorithm=:regeneration, threads=false, max_volume=nothing)

Compute the mixed volume of the given polynomial system `F` (or `f₁, f₂, ...`) or support
matrices `𝑨` (or `A₁, A₂, ...`).
There are two possible values for `algorithm` (referring to Jensen,
[arXiv:1601.02818](https://arxiv.org/abs/1601.02818)):
* `:total_degree`: Use the total degree homotopy algorithm described in Section 7.1.
* `:regeneration`: Use the tropical regeneration algorithm described in Section 7.2.

With `threads = true` the mixed cells are computed in parallel on `Threads.nthreads()`
threads; passing a positive integer `threads = n` uses up to `min(n, Threads.nthreads())`
tasks (`threads = 1` runs sequentially). Parallel traversal is only supported for
`algorithm = :regeneration` and shows no progress. It pays off for problems which take more
than a few milliseconds.

Returns the mixed volume as an `Int`. If `max_volume` is set to an integer, traversal aborts
early and returns `nothing` as soon as the accumulated mixed volume exceeds `max_volume`.
"""
function mixed_volume(
        As::Vector{<:Matrix};
        show_progress = true,
        algorithm = :regeneration,
        threads::Union{Bool, Integer} = false,
        max_volume::Union{Nothing, Integer} = nothing,
    )
    return _mixed_volume_dispatch(As, algorithm, Bool(show_progress), threads, max_volume)
end
function mixed_volume(
        F::Vector{<:MP.AbstractPolynomialLike};
        show_progress = true,
        algorithm = :regeneration,
        threads::Union{Bool, Integer} = false,
        max_volume::Union{Nothing, Integer} = nothing,
    )
    return _mixed_volume_dispatch(support(F), algorithm, Bool(show_progress), threads, max_volume)
end
mixed_volume(A₁::Matrix, A_rest::Matrix...; kwargs...) =
    mixed_volume([A₁, A_rest...]; kwargs...)
mixed_volume(f₁::MP.AbstractPolynomialLike, f_rest::MP.AbstractPolynomialLike...; kwargs...) =
    mixed_volume([f₁, f_rest...]; kwargs...)

#################
# Multithreading #
#################

@inline _use_threads(threads::Bool) = threads
@inline function _use_threads(threads::Integer)
    threads ≥ 1 || throw(ArgumentError("`threads` must be a `Bool` or an integer ≥ 1, got $threads."))
    return threads > 1
end

@inline _ntasks(threads::Bool) = threads ? Threads.nthreads() : 1
@inline function _ntasks(threads::Integer)
    threads ≥ 1 || throw(ArgumentError("`threads` must be a `Bool` or an integer ≥ 1, got $threads."))
    return min(Int(threads), Threads.nthreads())
end

# Atomically adds `v` to `total_vol` unless the new sum would overflow `Int` or exceed `cap`.
# Returns `true` if `cap` was exceeded, `false` otherwise.
@inline function _add_volume_exceeds!(total_vol::Threads.Atomic{Int}, v::Int, cap::Int)
    v > cap && return true
    old = total_vol[]
    while true
        new, ov = Base.Checked.add_with_overflow(old, v)
        if ov || new > cap
            return true
        end
        prev = Threads.atomic_cas!(total_vol, old, new)
        prev == old && return false
        old = prev
    end
    return
end

"""
    parallel_traverse(emit, init, finish, ntasks, ::Type{R} = Any; delay = 5e-4, work = SharedWork())

Traverses all mixed cells of a regeneration homotopy on up to `ntasks` tasks.
`init()` returns a `RegenerationTraverser` `T` and a state, `emit(state, T)` is called for
each cell of `T` and the results of `finish(state)` (of type `R`) of all tasks are returned.

The calling task starts alone. The other tasks join after `delay` seconds, since small
problems do not benefit from them. A task hands over a subtree whenever another task is idle.
Setting `work.failed[] = true` stops all tasks cooperatively.
"""
function parallel_traverse(
        emit::E,
        init::I,
        finish::F,
        ntasks::Integer,
        ::Type{R} = Any;
        delay = 5.0e-4,
        work::SharedWork = SharedWork(),
    ) where {E, I, F, R}
    work.active[] = 1 # the whole tree
    helpers = map(2:ntasks) do _
        Threads.@spawn begin
            deadline = time() + delay
            while time() < deadline
                (work.active[] == 0 || work.failed[]) && return nothing
                yield()
                Libc.systemsleep(2.0e-5)
            end
            work_loop!(emit, init, finish, work, nothing)
        end
    end
    results = R[]
    try
        T, state = init()
        while !work.failed[] && !next_cell!(T, 1, work)
            emit(state, T)
        end
        Threads.atomic_sub!(work.active, 1)
        r0 = work_loop!(emit, init, finish, work, (T, state))
        r0 === nothing || push!(results, r0::R)
    catch
        work.failed[] = true
        foreach(
            task -> try
                wait(task)
            catch end, helpers
        )
        rethrow()
    end
    for task in helpers
        result = try
            fetch(task)
        catch e
            work.failed[] = true
            foreach(
                t -> try
                    wait(t)
                catch end, helpers
            )
            e isa TaskFailedException ? throw(e.task.exception) : rethrow()
        end
        result === nothing || push!(results, result::R)
    end
    return results
end

# Traverses shared subtrees until all work is done. Returns nothing if it got no work.
function work_loop!(emit, init, finish, work::SharedWork, traverser_state)
    try
        Threads.atomic_add!(work.idle, 1)
        spins = 0
        while !work.failed[]
            item = take_work!(work)
            if item === nothing
                work.active[] == 0 && break
                # don't keep idle cores busy
                spins += 1
                yield()
                spins ≥ 100 && Libc.systemsleep(2.0e-5)
                continue
            end
            spins = 0
            Threads.atomic_sub!(work.idle, 1)
            if traverser_state === nothing
                traverser_state = init()
            end
            T, state = traverser_state
            cell, stage = item
            start_subtree!(T, cell, stage)
            while !work.failed[] && !next_cell!(T, stage + 1, work)
                emit(state, T)
            end
            Threads.atomic_sub!(work.active, 1)
            Threads.atomic_add!(work.idle, 1)
        end
    catch
        work.failed[] = true
        rethrow()
    end
    return traverser_state === nothing ? nothing : finish(last(traverser_state))
end

parallel_mixed_volume(A₁::Matrix, A_rest::Matrix...; kwargs...) =
    parallel_mixed_volume([A₁, A_rest...]; kwargs...)
function parallel_mixed_volume(f₁::MP.AbstractPolynomialLike, f_rest::MP.AbstractPolynomialLike...; kwargs...)
    return parallel_mixed_volume([f₁, f_rest...]; kwargs...)
end
function parallel_mixed_volume(F::Vector{<:MP.AbstractPolynomialLike}; kwargs...)
    return parallel_mixed_volume(support(F); kwargs...)
end
function _parallel_mixed_volume_uncapped(As::Vector{Matrix{Int32}}, ntasks::Int)
    volumes = parallel_traverse(() -> (RegenerationTraverser(As), Ref(0)), mv -> mv[], ntasks, Int) do mv, T
        mv[] = Base.checked_add(mv[], Int(mixed_cell(T).volume))
    end
    mv = 0
    for v in volumes
        mv = Base.checked_add(mv, v)
    end
    return mv
end
function _parallel_mixed_volume_capped(As::Vector{Matrix{Int32}}, ntasks::Int, cap::Int)
    work = SharedWork()
    total_vol = Threads.Atomic{Int}(0)
    exceeded = Threads.Atomic{Bool}(false)
    parallel_traverse(
        () -> (RegenerationTraverser(As), nothing),
        _ -> nothing,
        ntasks,
        Nothing;
        work = work,
    ) do _, T
        vol = Int(mixed_cell(T).volume)
        if _add_volume_exceeds!(total_vol, vol, cap)
            exceeded[] = true
            work.failed[] = true
        end
    end
    return exceeded[] ? nothing : total_vol[]
end
function parallel_mixed_volume(
        As::Vector{<:Matrix};
        algorithm = :regeneration,
        ntasks::Integer = Threads.nthreads(),
        max_volume::Union{Nothing, Integer} = nothing,
    )
    algorithm == :regeneration ||
        throw(ArgumentError("Parallel `mixed_volume` (`threads = true` or `threads > 1`) is only supported for `algorithm = :regeneration`."))
    _validate_supports(As)
    As32 = convert(Vector{Matrix{Int32}}, normalize_supports(As))
    nt = Int(ntasks)
    if max_volume === nothing
        return _parallel_mixed_volume_uncapped(As32, nt)
    elseif max_volume < 0
        return nothing
    elseif max_volume > typemax(Int)
        return _parallel_mixed_volume_uncapped(As32, nt)
    else
        return _parallel_mixed_volume_capped(As32, nt, Int(max_volume))
    end
end

function _parallel_mixed_cells(
        S::Vector{Matrix{Int32}},
        L::Vector{Vector{Int64}},
        ntasks::Int,
        require_fine::Bool,
        cap::Union{Nothing, Int},
    )
    work = SharedWork()
    total_vol = cap === nothing ? nothing : Threads.Atomic{Int}(0)
    volume_exceeded = Threads.Atomic{Bool}(false)
    non_fine = Threads.Atomic{Bool}(false)
    function init()
        iter = MixedCellIterator(S, L)
        return iter.start_traverser, (iter, MixedCell[])
    end
    chunks = parallel_traverse(init, last, ntasks, Vector{MixedCell}; work = work) do (iter, cells), T
        target = iter.target_traverser
        carry_over!(target, T)
        while !work.failed[] && !next_cell!(target)
            mt = mixed_cell(target)
            if cap !== nothing && _add_volume_exceeds!(total_vol, Int(mt.volume), cap)
                volume_exceeded[] = true
                work.failed[] = true
                break
            end
            if require_fine && !is_fine(mt)
                non_fine[] = true
                work.failed[] = true
                break
            end
            push!(cells, copy(fill_cell!(iter, mt)))
        end
    end
    if volume_exceeded[]
        return MixedCell[], false, true
    elseif non_fine[]
        return MixedCell[], false, false
    end
    return reduce(vcat, chunks; init = MixedCell[]), true, false
end

function parallel_mixed_cells(
        support::Vector{<:Matrix},
        lifting::Vector{<:Vector};
        ntasks::Integer = Threads.nthreads(),
    )
    _validate_supports(support)
    _validate_lifting(support, lifting)
    S = convert(Vector{Matrix{Int32}}, support)
    L = convert(Vector{Vector{Int64}}, lifting)
    cells, _, _ = _parallel_mixed_cells(S, L, Int(ntasks), false, nothing)
    return cells
end

"""
    MixedCell

Data structure representing a (fine) mixed cell.

## Fields
* `indices::Vector{NTuple{2, Int}}`: The columns of the support creating the mixed cell.
* `normal::Vector{Float64}`: The inner normal vector of the lifted mixed cell.
* `β::Vector{Float64}`: The vector ``(\\min_{a \\in A_i} (\\langle a, \\gamma \\rangle + w_i(a)))_i`` where ``\\gamma`` is `normal` and ``w`` is the lifting.
* `is_fine::Bool`: Whether the cell is fine (only its ``2n`` columns lie on the lower-hull face).
* `volume::Int`: The volume of the mixed cell.
"""
mutable struct MixedCell
    indices::Vector{NTuple{2, Int}}
    normal::Vector{Float64}
    β::Vector{Float64}
    is_fine::Bool
    volume::Int
end

function MixedCell(n::Int, ::Type{T} = Int64) where {T}
    indices = [(1, 1) for _ in 1:n]
    normal = zeros(Float64, n)
    β = zeros(Float64, n)
    is_fine = false
    return MixedCell(indices, normal, β, is_fine, 0)
end

Base.copy(C::MixedCell) =
    MixedCell(copy(C.indices), copy(C.normal), copy(C.β), copy(C.is_fine), C.volume)

function Base.show(io::IO, C::MixedCell)
    println(io, "MixedCell:")
    println(io, " • volume → ", C.volume)
    println(io, " • indices → ", C.indices)
    println(io, " • normal → ", C.normal)
    println(io, " • is_fine → ", C.is_fine)
    return print(io, " • β → ", C.β)
end
Base.show(io::IO, ::MIME"application/prs.juno.inline", C::MixedCell) = C

"""
    volume(C::MixedCell)

Returns the volume of the mixed cell `C`.
"""
volume(C::MixedCell) = C.volume

"""
    indices(C::MixedCell)

Returns the indices of the support creating the mixed cell.
"""
indices(C::MixedCell) = C.indices

"""
    normal(C::MixedCell)

The inner normal vector of the lifted mixed cell.
"""
normal(C::MixedCell) = C.normal

"""
    is_fine(cell::MixedCell)

Checks whether a given mixed cell `cell` is a fine mixed cell.
"""
is_fine(cell::MixedCell) = cell.is_fine

@deprecate(is_fully_mixed_cell(cell::MixedCell, support, lifting), is_fine(cell))

"""
    MixedCellIterator(support::Vector{<:Matrix}, lifting::Vector{<:Vector{<:Integer}}; algorithm=:regeneration)

Returns an iterator over all (fine) mixed cells of the given `support` induced
by the given `lifting`. If the lifting is not sufficiently generic the mixed cells
induced by a slightly perturbed lifting are computed.
The `algorithm` keyword selects the start-system traversal (`:regeneration` by default, or
`:total_degree`).
The iterator returns in each iteration a new [`MixedCell`](@ref).
Support coordinates must fit in `Int32` and lifting values in `Int64` (excluding
`typemin(Int64)`); internally, exact integer arithmetic widens automatically from
`Int32`/`Int64` to `Int64`/`Int128` as needed and throws `InexactError` or `OverflowError`
if those bounds are exceeded.
Alternatively you can also use [`mixed_cells`](@ref) to compute all mixed cells.
"""
mutable struct MixedCellIterator{T <: AbstractTraverser}
    start_traverser::T
    target_traverser::MixedCellTableTraverser{LexicographicOrdering}
    # a previous iteration stopped early, the traversers need to be rebuilt
    in_progress::Bool
    traverser_kwargs::NamedTuple
    support::Vector{Matrix{Int32}}
    lifting::Vector{Vector{Int64}}
    # cache to not allocate during return
    cell::MixedCell
    # cache for cell computation
    D::Matrix{Float64}
    b::Vector{Float64}
end

function MixedCellIterator(
        support::Vector{<:Matrix{<:Integer}},
        lifting::Vector{<:Vector{<:Integer}};
        kwargs...,
    )
    _validate_supports(support)
    _validate_lifting(support, lifting)
    return MixedCellIterator(
        convert(Vector{Matrix{Int32}}, support),
        convert(Vector{Vector{Int64}}, lifting);
        kwargs...,
    )
end
function MixedCellIterator(
        support::Vector{Matrix{Int32}},
        lifting::Vector{Vector{Int64}};
        kwargs...,
    )
    start_traverser, target_traverser = iterator_traversers(support, lifting; kwargs...)
    # initial dummy cell
    cell = MixedCell(length(support))
    # cache
    n = length(support)
    D = zeros(n, n)
    b = zeros(n)

    return MixedCellIterator(
        start_traverser,
        target_traverser,
        false,
        values(kwargs),
        support,
        lifting,
        cell,
        D,
        b,
    )
end

function iterator_traversers(support, lifting, ord = LexicographicOrdering(); kwargs...)
    _validate_supports(support)
    _validate_lifting(support, lifting)
    # We need to chain two traversers
    # 1) We compute a mixed subdivision w.r.t to the lexicographic ordering
    # 2) Each cell we then track to the mixed cells wrt to the given lifting
    start_traverser = traverser(support; kwargs...)

    # initialize target mixed cell with some dummy data
    indices = map(_ -> (1, 2), support)
    indexing = CayleyIndexing(size.(support, 2))
    A = cayley(support)
    target_cell = MixedCellTable(indices, A, indexing; fill_circuit_table = false)
    # set traverser to -target lifting since we compute internally in the MAX setting
    # but expect input in MIN setting; negate in Int128 so -typemin(Int64) throws InexactError
    neg_lifting = Vector{Int64}(undef, sum(length, lifting; init = 0))
    k = 0
    @inbounds for l in lifting, x in l
        k += 1
        neg_lifting[k] = Int64(-Int128(x))
    end
    target_traverser = MixedCellTableTraverser(target_cell, A, neg_lifting, ord)
    return start_traverser, target_traverser
end

function Base.show(io::IO, iter::MixedCellIterator)
    return print(io, typeof(iter), "")
end
Base.show(io::IO, ::MIME"application/prs.juno.inline", x::MixedCellIterator) = x

Base.IteratorSize(::Type{<:MixedCellIterator}) = Base.SizeUnknown()
Base.IteratorEltype(::Type{<:MixedCellIterator}) = Base.HasEltype()
Base.eltype(::Type{<:MixedCellIterator}) = MixedCell

function Base.iterate(iter::MixedCellIterator)
    if iter.in_progress
        iter.start_traverser, iter.target_traverser =
            iterator_traversers(iter.support, iter.lifting; iter.traverser_kwargs...)
    end
    iter.in_progress = true
    return iterate(iter, true)
end
@inline function Base.iterate(iter::MixedCellIterator, using_start_traverser::Bool)
    if using_start_traverser
        complete = next_cell!(iter.start_traverser)
    else
        complete = next_cell!(iter.target_traverser)
    end

    while true
        if complete && using_start_traverser
            break
        elseif complete
            using_start_traverser = true
            complete = next_cell!(iter.start_traverser)
            continue
        end

        if !using_start_traverser
            fill_cell!(iter, mixed_cell(iter.target_traverser))
            return copy(iter.cell), false
        end

        # Move to the target traverser
        carry_over!(iter.target_traverser, iter.start_traverser)
        using_start_traverser = false
        complete = next_cell!(iter.target_traverser)
    end
    iter.in_progress = false
    return nothing
end

"""
    carry_over!(target::MixedCellTableTraverser, start::AbstractTraverser)

We carry over the state (including circuit table) of the current cell of `start`
to the cell corresponding to the final homotopy.
"""
function carry_over!(target::MixedCellTableTraverser, start::AbstractTraverser)
    source, first_padded = final_stage(start)
    # The carried over entries are a subset of the entries of the source
    if target.allow32 && table_bound(mixed_cell(source)) ≤ target.limit32
        carry_over!(cell32!(target), current_cell32!(source), first_padded, target.target_bound)
        target.use64 = false
    else
        carry_over!(cell64!(target), current_cell64!(source), first_padded, target.target_bound)
        target.use64 = true
    end
    target.just_upgraded = false
    return target
end

# The traverser with the emitted cell and its first configuration with n+1 additional columns.
# All following configurations have them as well.
final_stage(T::TotalDegreeTraverser) = T.traverser, 1
final_stage(T::RegenerationTraverser) = T.traversers[end], length(T.traversers)

function carry_over!(
        B::MixedCellTable{T, D},
        A::MixedCellTable{T, D},
        first_padded::Int,
        τ_bound,
    ) where {T, D}
    n = nconfigurations(B.indexing)
    copyto!(B.indices, A.indices)
    B.volume = A.volume
    # The circuit tables are nearly identical,
    # A just has n+1 rows too much for each padded configuration.
    for i in 1:n
        off = offset(B.indexing, i)
        A_off = offset(A.indexing, i)
        if i ≥ first_padded
            A_off += n + 1
            shift_indices!(B.indices, n + 1, i)
        end
        for k in 1:n, j in 1:ncolumns(B.indexing, i)
            B.circuit_table[off + j, k] = A.circuit_table[A_off + j, k]
        end
    end

    compute_bounds!(B, τ_bound)

    return B
end

# `mixed_cell_table` is a cell just emitted by the target traverser,
# so its dot products with the (negated) lifting are up to date.
function fill_cell!(iter::MixedCellIterator, mixed_cell_table::MixedCellTable)
    fill_cell!(iter, mixed_cell_table.indices, mixed_cell_table.volume)
    iter.cell.is_fine = is_fine(mixed_cell_table)
    return iter.cell
end
# Fills everything except is_fine.
function fill_cell!(
        cell::MixedCell,
        support::Vector{Matrix{Int32}},
        lifting::Vector{<:AbstractVector{<:Real}},
        D::Matrix{Float64},
        b::Vector{Float64},
        indices,
        volume,
    )
    n = length(indices)
    for i in 1:n
        (aᵢ, bᵢ) = indices[i]
        cell.indices[i] = (Int(aᵢ), Int(bᵢ))
    end
    cell.volume = volume
    compute_normal!(cell, support, lifting, D, b)

    # compute smallest dot product of the normal and the lifted support
    γ = cell.normal
    for (i, Aᵢ) in enumerate(support)
        aᵢ = first(indices[i])
        βᵢ = Float64(lifting[i][aᵢ])
        for j in 1:n
            βᵢ += γ[j] * Aᵢ[j, aᵢ]
        end
        cell.β[i] = βᵢ
    end
    return cell
end
function fill_cell!(iter::MixedCellIterator, indices, volume)
    return fill_cell!(iter.cell, iter.support, iter.lifting, iter.D, iter.b, indices, volume)
end

@inline _diff_float64(a::Int64, b::Int64) = Float64(Int128(a) - Int128(b))
@inline function _diff_float64(a::Int128, b::Int128)
    d, ov = Base.Checked.sub_with_overflow(a, b)
    return ov ? Float64(BigInt(a) - BigInt(b)) : Float64(d)
end
@inline _diff_float64(a::Real, b::Real) = Float64(a) - Float64(b)

function compute_normal!(
        cell::MixedCell,
        support::Vector{Matrix{Int32}},
        lifting::Vector{<:AbstractVector{<:Real}},
        D::Matrix{Float64},
        b::Vector{Float64},
    )
    n = length(support)
    for i in 1:n
        aᵢ, bᵢ = cell.indices[i]
        for j in 1:n
            D[i, j] = Float64(Int64(support[i][j, aᵢ]) - Int64(support[i][j, bᵢ]))
        end
        b[i] = _diff_float64(lifting[i][bᵢ], lifting[i][aᵢ])
    end

    LinearAlgebra.ldiv!(LinearAlgebra.lu!(D), b)
    return cell.normal .= b
end
compute_normal!(cell::MixedCell, iter::MixedCellIterator) =
    compute_normal!(cell, iter.support, iter.lifting, iter.D, iter.b)

# The dot product of the inequality of a column with the lifting is zero exactly if
# the lifted point lies on the face of the cell. The cell is fine if only the 2n columns
# of the cell itself lie on it. The dot products are computed exactly in integers.
function is_fine(cell::MixedCellTable)
    nzeros = 0
    @inbounds for d in cell.dot
        nzeros += iszero(d)
    end
    return nzeros == 2 * length(cell.indices)
end

"""
    mixed_cells(support::Vector{<:Matrix}, lifting::Vector{<:Vector}; threads=false)

Compute all (fine) mixed cells of the given `support` induced
by the given `lifting`. If the lifting is not sufficiently generic the mixed cells
induced by a slightly perturbed lifting are computed.
The mixed cells are stored as a [`MixedCell`](@ref).
Support coordinates must fit in `Int32` and lifting values in `Int64` (excluding
`typemin(Int64)`); internally, exact integer arithmetic widens automatically from
`Int32`/`Int64` to `Int64`/`Int128` as needed, throwing an `OverflowError` if exact
arithmetic or input conversion overflows.

With `threads = true` the mixed cells are computed in parallel on `Threads.nthreads()`
threads; passing a positive integer `threads = n` uses up to `min(n, Threads.nthreads())` tasks
(`threads = 1` runs sequentially). When running in parallel, the order of the cells can differ between runs.
"""
function mixed_cells(
        support::Vector{<:Matrix},
        lifting::Vector{<:Vector};
        threads::Union{Bool, Integer} = false,
    )::Vector{MixedCell}
    try
        if _use_threads(threads)
            return parallel_mixed_cells(support, lifting; ntasks = _ntasks(threads))
        end
        return collect(MixedCellIterator(support, lifting))
    catch e
        if e isa InexactError || e isa OverflowError
            throw(OverflowError("Mixed cells cannot be computed for this lift since an integer overflow occurred."))
        else
            rethrow(e)
        end
    end
end

@inline function shift_indices!(ind::Vector{<:NTuple{2, <:Integer}}, m, i)
    @inbounds aᵢ, bᵢ = ind[i]
    @inbounds ind[i] = (aᵢ - m, bᵢ - m)
    return ind
end


"""
    fine_mixed_cells(f::Vector{<:MP.AbstractPolynomialLike}, lifting_sampler = uniform_lifting_sampler; show_progress = true, max_tries = 10, threads = false, rng = Random.default_rng(), balance = false, max_volume = nothing)
    fine_mixed_cells(support::Vector{<:Matrix}, lifting_sampler = uniform_lifting_sampler; show_progress = true, max_tries = 10, threads = false, rng = Random.default_rng(), balance = false, max_volume = nothing)

Compute all (fine) mixed cells of the given `support` induced by a generic lifting.
This guarantees that all induced initial forms are binomials.
If the chosen lifting is not generic, then the algorithm is restarted using `rng`, at most
`max_tries` times.
With `threads = true` the mixed cells are computed in parallel on `Threads.nthreads()`
threads; passing a positive integer `threads = n` uses up to `min(n, Threads.nthreads())` tasks
(`threads = 1` runs sequentially). See [`mixed_cells`](@ref).
With `balance = true`, non-vertex support columns are lowered to the smallest integer height
preserving each cell's minimum active-vertex gap (clamped to the active-vertex floor within
`Int64`).
If `max_volume` is set to an integer, traversal aborts early and returns `nothing` as soon
as the accumulated mixed volume exceeds `max_volume`.
Returns `(cells::Vector{MixedCell}, lifting::Vector{Vector{Int64}})`, or `nothing` if no
generic lifting was found within `max_tries` attempts (or if `max_volume` was exceeded or an
overflow/singularity occurred).
"""
function fine_mixed_cells(
        f::Vector{<:MP.AbstractPolynomialLike},
        lifting_sampler = uniform_lifting_sampler; kwargs...
    )::Union{Nothing, Tuple{Vector{MixedCell}, Vector{Vector{Int64}}}}
    return fine_mixed_cells(support(f), lifting_sampler; kwargs...)
end
@inline function _sample_lifting(lifting_sampler::F, rng::Random.AbstractRNG, nterms::Int, attempt::Int) where {F}
    if lifting_sampler === uniform_lifting_sampler || lifting_sampler === gaussian_lifting_sampler
        return lifting_sampler(rng, nterms, attempt)
    elseif applicable(lifting_sampler, rng, nterms, attempt)
        return lifting_sampler(rng, nterms, attempt)
    elseif applicable(lifting_sampler, nterms, attempt)
        return lifting_sampler(nterms, attempt)
    else
        # deprecated 1-argument sampler
        return lifting_sampler(nterms)
    end
end

# Exact integer-verified non-vertex lifting tightening:
# Lowers any column k that never appears as a mixed-cell vertex across `cells` down to the
# smallest integer height that still sits above every cell's lower-hull hyperplane by at least
# that cell's minimum positive active-vertex gap. Leaves all active cell vertices (and thus
# every cell's indices, volume, normal, and β) untouched.
function _tighten_nonvertices!(
        lifting::Vector{Vector{Int128}},
        support::Vector{Matrix{Int32}},
        cells::Vector{MixedCell},
    )
    isempty(cells) && return lifting
    n = length(support)
    is_vertex = Vector{BitVector}(undef, n)
    for i in 1:n
        is_vertex[i] = falses(size(support[i], 2))
    end
    for cell in cells, i in 1:n
        aᵢ, bᵢ = cell.indices[i]
        is_vertex[i][aᵢ] = true
        is_vertex[i][bᵢ] = true
    end
    all(all, is_vertex) && return lifting

    lb = Vector{Vector{Int128}}(undef, n)
    for i in 1:n
        lb[i] = fill(typemin(Int128), size(support[i], 2))
    end
    u_i128 = zeros(Int128, n)
    V_big = Matrix{BigInt}(undef, n, n)
    rhs_big = Matrix{BigInt}(undef, n, 1)

    for cell in cells
        d_i128 = Int128(cell.volume)
        d_f64 = Float64(d_i128)
        fits_f64 = true
        for j in 1:n
            nj = cell.normal[j]
            if !isfinite(nj) || abs(d_f64 * nj) >= maxintfloat(Float64)
                fits_f64 = false
                break
            end
        end
        exact_i128 = false
        if fits_f64
            ok = true
            for j in 1:n
                u_i128[j] = round(Int128, d_f64 * cell.normal[j])
            end
            for i in 1:n
                aᵢ, bᵢ = cell.indices[i]
                Aᵢ = support[i]
                lhs = zero(Int128)
                for j in 1:n
                    lhs_add, ov1 = Base.Checked.mul_with_overflow(Int128(Aᵢ[j, aᵢ]) - Int128(Aᵢ[j, bᵢ]), u_i128[j])
                    lhs, ov2 = Base.Checked.add_with_overflow(lhs, lhs_add)
                    (ov1 || ov2) && (ok = false; break)
                end
                ok || break
                Δω, ov3 = Base.Checked.sub_with_overflow(lifting[i][bᵢ], lifting[i][aᵢ])
                rhs, ov4 = Base.Checked.mul_with_overflow(d_i128, Δω)
                if ov3 || ov4 || lhs != rhs
                    ok = false
                    break
                end
            end
            exact_i128 = ok
        end

        if exact_i128
            _update_nonvertex_lb_typed!(lb, support, lifting, cell, is_vertex, d_i128, u_i128) ||
                _update_nonvertex_lb_bigint!(lb, support, lifting, cell, is_vertex, V_big, rhs_big)
        else
            _update_nonvertex_lb_bigint!(lb, support, lifting, cell, is_vertex, V_big, rhs_big)
        end
    end

    min_i64 = -Int128(typemax(Int64))
    max_i64 = Int128(typemax(Int64))
    for i in 1:n
        vᵢ = is_vertex[i]
        lᵢ = lifting[i]
        lbᵢ = lb[i]
        min_v = zero(Int128)
        for k in eachindex(lᵢ)
            vᵢ[k] && lᵢ[k] < min_v && (min_v = lᵢ[k])
        end
        floorᵢ = max(min_i64, min_v)
        for k in eachindex(lᵢ)
            if !vᵢ[k] && lbᵢ[k] > typemin(Int128)
                target = max(lbᵢ[k], floorᵢ)
                if target < lᵢ[k] || (lᵢ[k] < min_i64 && target ≤ max_i64)
                    lᵢ[k] = target
                end
            end
        end
    end
    return lifting
end

function _update_nonvertex_lb_typed!(
        lb::Vector{Vector{Int128}},
        support::Vector{Matrix{Int32}},
        lifting::Vector{Vector{Int128}},
        cell::MixedCell,
        is_vertex::Vector{BitVector},
        d::Int128,
        u::Vector{Int128},
    )
    n = length(support)
    B = Vector{Int128}(undef, n)
    δ_min = zero(Int128)
    has_active_gap = false
    try
        for i in 1:n
            aᵢ, bᵢ = cell.indices[i]
            Aᵢ = support[i]
            Bᵢ = d ⊙ lifting[i][aᵢ]
            for j in 1:n
                Bᵢ = Bᵢ ⊕ (Int128(Aᵢ[j, aᵢ]) ⊙ u[j])
            end
            B[i] = Bᵢ
            vᵢ = is_vertex[i]
            for k in 1:size(Aᵢ, 2)
                (!vᵢ[k] || k == aᵢ || k == bᵢ) && continue
                g = (d ⊙ lifting[i][k]) ⊖ Bᵢ
                for j in 1:n
                    g = g ⊕ (Int128(Aᵢ[j, k]) ⊙ u[j])
                end
                if g > 0 && (!has_active_gap || g < δ_min)
                    δ_min = g
                    has_active_gap = true
                end
            end
        end
        δ = has_active_gap ? max(one(Int128), δ_min) : max(one(Int128), d)
        for i in 1:n
            Aᵢ = support[i]
            Bᵢ = B[i]
            vᵢ = is_vertex[i]
            lbᵢ = lb[i]
            for k in 1:size(Aᵢ, 2)
                vᵢ[k] && continue
                num = Bᵢ ⊕ δ
                for j in 1:n
                    num = num ⊖ (Int128(Aᵢ[j, k]) ⊙ u[j])
                end
                req = cld(num, d)
                req > lbᵢ[k] && (lbᵢ[k] = req)
            end
        end
        return true
    catch e
        e isa OverflowError && return false
        rethrow()
    end
end

function _update_nonvertex_lb_bigint!(
        lb::Vector{Vector{Int128}},
        support::Vector{Matrix{Int32}},
        lifting::Vector{Vector{Int128}},
        cell::MixedCell,
        is_vertex::Vector{BitVector},
        V_big::Matrix{BigInt},
        rhs_big::Matrix{BigInt},
    )
    n = length(support)
    for i in 1:n
        aᵢ, bᵢ = cell.indices[i]
        Aᵢ = support[i]
        for j in 1:n
            V_big[i, j] = BigInt(Aᵢ[j, aᵢ]) - BigInt(Aᵢ[j, bᵢ])
        end
        rhs_big[i, 1] = BigInt(lifting[i][bᵢ]) - BigInt(lifting[i][aᵢ])
    end
    determinant = exact_solve!(V_big, rhs_big)
    d = abs(determinant)
    u = Vector{BigInt}(undef, n)
    for j in 1:n
        u[j] = determinant < 0 ? -rhs_big[j, 1] : rhs_big[j, 1]
    end

    B = Vector{BigInt}(undef, n)
    δ_min = BigInt(0)
    has_active_gap = false
    for i in 1:n
        aᵢ, bᵢ = cell.indices[i]
        Aᵢ = support[i]
        Bᵢ = d * BigInt(lifting[i][aᵢ])
        for j in 1:n
            Bᵢ += BigInt(Aᵢ[j, aᵢ]) * u[j]
        end
        B[i] = Bᵢ
        vᵢ = is_vertex[i]
        for k in 1:size(Aᵢ, 2)
            (!vᵢ[k] || k == aᵢ || k == bᵢ) && continue
            g = d * BigInt(lifting[i][k]) - Bᵢ
            for j in 1:n
                g += BigInt(Aᵢ[j, k]) * u[j]
            end
            if g > 0 && (!has_active_gap || g < δ_min)
                δ_min = g
                has_active_gap = true
            end
        end
    end
    δ = has_active_gap ? max(BigInt(1), δ_min) : max(BigInt(1), d)
    for i in 1:n
        Aᵢ = support[i]
        Bᵢ = B[i]
        vᵢ = is_vertex[i]
        lbᵢ = lb[i]
        for k in 1:size(Aᵢ, 2)
            vᵢ[k] && continue
            num = Bᵢ + δ
            for j in 1:n
                num -= BigInt(Aᵢ[j, k]) * u[j]
            end
            req_big = cld(num, d)
            if req_big ≤ BigInt(typemax(Int128))
                req = req_big < BigInt(typemin(Int128)) ? typemin(Int128) : Int128(req_big)
                req > lbᵢ[k] && (lbᵢ[k] = req)
            else
                lbᵢ[k] = typemax(Int128)
            end
        end
    end
    return nothing
end

function fine_mixed_cells(
        support::Vector{<:Matrix},
        lifting_sampler::F = uniform_lifting_sampler;
        show_progress = true,
        max_tries = 10,
        threads::Union{Bool, Integer} = false,
        rng::Random.AbstractRNG = Random.default_rng(),
        balance::Bool = false,
        max_volume::Union{Nothing, Integer} = nothing,
    )::Union{Nothing, Tuple{Vector{MixedCell}, Vector{Vector{Int64}}}} where {F}
    use_threads = _use_threads(threads)
    ntasks = _ntasks(threads)
    _validate_supports(support)
    return _fine_mixed_cells(
        support,
        lifting_sampler,
        Bool(show_progress),
        Int(max_tries),
        use_threads,
        ntasks,
        rng,
        balance,
        max_volume,
    )
end
function _fine_mixed_cells(
        support::Vector{<:Matrix},
        lifting_sampler::F,
        show_progress::Bool,
        max_tries::Int,
        use_threads::Bool,
        ntasks::Int,
        rng::Random.AbstractRNG,
        balance::Bool,
        max_volume::Union{Nothing, Integer},
    )::Union{Nothing, Tuple{Vector{MixedCell}, Vector{Vector{Int64}}}} where {F}
    if max_volume !== nothing && max_volume < 0
        return nothing
    end
    cap = (max_volume === nothing || max_volume > typemax(Int)) ? nothing : Int(max_volume)
    p = nothing
    try
        S = convert(Vector{Matrix{Int32}}, support)
        n = length(S)
        for ntries in 1:max_tries
            lifting = Vector{Vector{Int64}}(undef, n)
            for i in 1:n
                mᵢ = size(S[i], 2)
                sᵢ = _sample_lifting(lifting_sampler, rng, mᵢ, ntries)
                length(sᵢ) == mᵢ ||
                    throw(ArgumentError("`lifting_sampler` returned $(length(sᵢ)) entries, expected $mᵢ."))
                lᵢ = Vector{Int64}(undef, mᵢ)
                @inbounds for k in 1:mᵢ
                    x = Int128(sᵢ[k])
                    -Int128(typemax(Int64)) ≤ x ≤ Int128(typemax(Int64)) ||
                        throw(OverflowError("Lifting exceeds Int64."))
                    lᵢ[k] = Int64(x)
                end
                lifting[i] = lᵢ
            end
            if use_threads
                cells, all_valid, exceeded = _parallel_mixed_cells(S, lifting, ntasks, true, cap)
                exceeded && return nothing
                mv = 0
                if all_valid
                    for c in cells
                        mv = Base.checked_add(mv, c.volume)
                    end
                end
            else
                all_valid = true
                cells = MixedCell[]
                ncells = 0
                mv = 0
                for cell in MixedCellIterator(S, lifting)
                    if cap !== nothing
                        new_mv, ov = Base.Checked.add_with_overflow(mv, cell.volume)
                        if ov || new_mv > cap
                            return nothing
                        end
                        mv = new_mv
                    else
                        mv = Base.checked_add(mv, cell.volume)
                    end
                    if !is_fine(cell)
                        all_valid = false
                        break
                    end
                    ncells += 1
                    push!(cells, cell)
                    if p !== nothing
                        _noprogress(p, ncells; showvalues = ((:mixed_volume, mv),))
                    end
                end
            end
            if all_valid
                p !== nothing && _noprogress(
                    p;
                    showvalues = ((:mixed_volume, mv),),
                )
                if balance && !isempty(cells)
                    raw = Vector{Vector{Int128}}(undef, n)
                    for i in 1:n
                        raw[i] = Int128.(lifting[i])
                    end
                    _tighten_nonvertices!(raw, S, cells)
                    for i in 1:n
                        rawᵢ = raw[i]
                        lᵢ = lifting[i]
                        @inbounds for k in eachindex(rawᵢ)
                            x = rawᵢ[k]
                            -Int128(typemax(Int64)) ≤ x ≤ Int128(typemax(Int64)) ||
                                throw(OverflowError("Lifting exceeds Int64."))
                            lᵢ[k] = Int64(x)
                        end
                    end
                end
                return cells, lifting
            end
        end
        return nothing
    catch e
        if e isa InexactError || e isa OverflowError || e isa LinearAlgebra.SingularException
            return nothing
        else
            rethrow(e)
        end
    end
end

"""
    fine_refinement(f::Vector{<:MP.AbstractPolynomialLike}, w, lifting_sampler = uniform_lifting_sampler; show_progress = false, max_tries = 10, threads = false, rng = Random.default_rng(), balance = false, max_volume = nothing)
    fine_refinement(support::Vector{<:Matrix}, w::Vector{<:Vector}, lifting_sampler = uniform_lifting_sampler; show_progress = false, max_tries = 10, threads = false, rng = Random.default_rng(), balance = false, max_volume = nothing)

Compute a fine mixed subdivision refining the one induced by the lifting `w`, together with
a lifting (`Vector{Vector{Int64}}`) inducing it. The lifting is `M * w + r` for a random `r`,
drawn as in [`fine_mixed_cells`](@ref) using `rng`, and the smallest integer `M` for which this
lifting induces exactly the computed cells. Every cell of `w` which is already fine is also a
cell of the refinement; only where `w` has ties the cells are refined.

With `balance = true`, any support column that never appears as a vertex of the refined mixed
cells is lowered to the smallest integer height preserving each cell's minimum active-vertex
gap (clamped to the active-vertex floor within `Int64`).

If `max_volume` is set to an integer, traversal aborts early and returns `nothing` as soon
as the accumulated mixed volume exceeds `max_volume`.

Returns `(cells::Vector{MixedCell}, lifting::Vector{Vector{Int64}})`, or `nothing` if no
valid refinement could be computed within `max_tries` attempts (for example due to ties,
`Int64` lifting overflow, numerical singularity, or exceeding `max_volume`).

With `threads = true` the cells are computed in parallel on `Threads.nthreads()` threads;
passing a positive integer `threads = n` uses up to `min(n, Threads.nthreads())` tasks
(`threads = 1` runs sequentially). When running in parallel, the order of the cells can
differ between runs.
"""
function fine_refinement(
        f::Vector{<:MP.AbstractPolynomialLike},
        w,
        args...;
        kwargs...,
    )::Union{Nothing, Tuple{Vector{MixedCell}, Vector{Vector{Int64}}}}
    return fine_refinement(support(f), w, args...; kwargs...)
end
function fine_refinement(
        support::Vector{<:Matrix},
        w::Vector{<:Vector},
        lifting_sampler::F = uniform_lifting_sampler;
        show_progress = false,
        max_tries = 10,
        threads::Union{Bool, Integer} = false,
        rng::Random.AbstractRNG = Random.default_rng(),
        balance::Bool = false,
        max_volume::Union{Nothing, Integer} = nothing,
    )::Union{Nothing, Tuple{Vector{MixedCell}, Vector{Vector{Int64}}}} where {F}
    use_threads = _use_threads(threads)
    ntasks = _ntasks(threads)
    _validate_supports(support)
    _validate_lifting(support, w)
    return _fine_refinement(
        support,
        w,
        lifting_sampler,
        Bool(show_progress),
        Int(max_tries),
        use_threads,
        ntasks,
        rng,
        balance,
        max_volume,
    )
end
function _fine_refinement(
        support::Vector{<:Matrix},
        w::Vector{<:Vector},
        lifting_sampler::F,
        show_progress::Bool,
        max_tries::Int,
        use_threads::Bool,
        ntasks::Int,
        rng::Random.AbstractRNG,
        balance::Bool,
        max_volume::Union{Nothing, Integer},
    )::Union{Nothing, Tuple{Vector{MixedCell}, Vector{Vector{Int64}}}} where {F}
    if max_volume !== nothing && max_volume < 0
        return nothing
    end
    cap = (max_volume === nothing || max_volume > typemax(Int)) ? nothing : Int(max_volume)
    p = nothing
    try
        S = convert(Vector{Matrix{Int32}}, support)
        W = convert(Vector{Vector{Int64}}, w)
        n = length(S)
        D = zeros(Float64, n, n)
        b = zeros(Float64, n)
        r = Vector{Vector{Int64}}(undef, n)
        raw_lifting = Vector{Vector{Int128}}(undef, n)
        for attempt in 1:max_tries
            for i in 1:n
                mᵢ = size(S[i], 2)
                sᵢ = _sample_lifting(lifting_sampler, rng, mᵢ, attempt)
                length(sᵢ) == mᵢ ||
                    throw(ArgumentError("`lifting_sampler` returned $(length(sᵢ)) entries, expected $mᵢ."))
                r[i] = convert(Vector{Int64}, sᵢ)
            end
            res, exceeded = _refine_traverse(S, W, r, use_threads, ntasks, cap, p)
            exceeded && return nothing
            res === nothing && continue
            raw_cells, M, mv = res
            for i in 1:n
                wᵢ = W[i]
                rᵢ = r[i]
                mᵢ = length(wᵢ)
                rawᵢ = Vector{Int128}(undef, mᵢ)
                @inbounds for k in 1:mᵢ
                    rawᵢ[k] = (M ⊙ Int128(wᵢ[k])) ⊕ Int128(rᵢ[k])
                end
                raw_lifting[i] = rawᵢ
            end
            cells = Vector{MixedCell}(undef, length(raw_cells))
            for (idx, (inds, vol)) in enumerate(raw_cells)
                c = MixedCell(n)
                fill_cell!(c, S, raw_lifting, D, b, inds, vol)
                # M makes all inequalities strict
                c.is_fine = true
                cells[idx] = c
            end
            if balance && !isempty(cells)
                _tighten_nonvertices!(raw_lifting, S, cells)
            end
            lifting = Vector{Vector{Int64}}(undef, n)
            for i in 1:n
                rawᵢ = raw_lifting[i]
                mᵢ = length(rawᵢ)
                lᵢ = Vector{Int64}(undef, mᵢ)
                @inbounds for k in 1:mᵢ
                    x = rawᵢ[k]
                    -Int128(typemax(Int64)) ≤ x ≤ Int128(typemax(Int64)) ||
                        throw(OverflowError("Lifting exceeds Int64."))
                    lᵢ[k] = Int64(x)
                end
                lifting[i] = lᵢ
            end
            p !== nothing && _noprogress(
                p;
                showvalues = ((:mixed_volume, mv),),
            )
            return cells, lifting
        end
        return nothing
    catch e
        if e isa InexactError || e isa OverflowError || e isa LinearAlgebra.SingularException
            return nothing
        else
            rethrow(e)
        end
    end
end

mutable struct RefinementState
    cells::Vector{Tuple{Vector{NTuple{2, Int}}, Int}}
    # smallest M such that M * w + r induces the cells
    M::Int128
    volume::Int
    dot_r64::Vector{Int64}
    dot_r128::Vector{Int128}
end
RefinementState(m::Int) = RefinementState(
    Tuple{Vector{NTuple{2, Int}}, Int}[],
    one(Int128),
    0,
    Vector{Int64}(undef, m),
    Vector{Int128}(undef, m),
)

# Collects the cells of `target` reachable from the current cell of `start`.
# Sets `volume_exceeded` or `tie_found` (and `work.failed[] = true` if parallel) to stop early.
function collect_refined!(
        state::RefinementState,
        target,
        start,
        τ_r::Vector{Int64},
        τ_r_bound::Int64,
        cap::Union{Nothing, Int},
        work::Union{Nothing, SharedWork},
        total_vol::Union{Nothing, Threads.Atomic{Int}},
        volume_exceeded::Union{Ref{Bool}, Threads.Atomic{Bool}},
        tie_found::Union{Ref{Bool}, Threads.Atomic{Bool}},
        p::Nothing,
    )
    carry_over!(target, start)
    while (work === nothing || !work.failed[]) && !next_cell!(target)
        t = mixed_cell(target)
        vol = Int(t.volume)
        if cap !== nothing
            if total_vol === nothing
                new_vol, ov = Base.Checked.add_with_overflow(state.volume, vol)
                if ov || new_vol > cap
                    volume_exceeded[] = true
                    return state
                end
                state.volume = new_vol
            else
                if _add_volume_exceeds!(total_vol, vol, cap)
                    volume_exceeded[] = true
                    work !== nothing && (work.failed[] = true)
                    return state
                end
                state.volume = Base.checked_add(state.volume, vol)
            end
        else
            state.volume = Base.checked_add(state.volume, vol)
        end
        r_bound = _dot_bound_i128(t, τ_r_bound)
        use_r64 = r_bound < typemax(Int64)
        use_r128 = !use_r64 && r_bound < typemax(Int128)
        if use_r64
            _compute_dot!(state.dot_r64, t, τ_r, Int64)
        elseif use_r128
            _compute_dot!(state.dot_r128, t, τ_r, Int128)
        end
        @inbounds for I in t.indexing
            is_valid_inquality(t, I) || continue
            dot_w = Int128(t.dot[I.cayley_index]) # ≥ 0
            dot_r = if use_r64
                Int128(state.dot_r64[I.cayley_index])
            elseif use_r128
                state.dot_r128[I.cayley_index]
            else
                inequality_dot(t, I, τ_r)
            end
            if iszero(dot_w)
                # dot_r > 0 since the cell is a cell of the refinement
                if iszero(dot_r)
                    tie_found[] = true
                    work !== nothing && (work.failed[] = true)
                    return state
                end
            elseif dot_r < 0
                state.M = max(state.M, Base.checked_add(fld(Base.checked_neg(dot_r), dot_w), one(Int128)))
            end
        end
        push!(state.cells, (copy(t.indices), vol))
        if p !== nothing
            _noprogress(p, length(state.cells); showvalues = ((:mixed_volume, state.volume),))
        end
    end
    return state
end

function _refine_traverse_parallel(S, w, ord, τ_r::Vector{Int64}, τ_r_bound::Int64, ntasks::Int, cap::Union{Nothing, Int})
    work = SharedWork()
    total_vol = cap === nothing ? nothing : Threads.Atomic{Int}(0)
    volume_exceeded = Threads.Atomic{Bool}(false)
    tie_found = Threads.Atomic{Bool}(false)
    m = length(τ_r)
    init = () -> begin
        start, target = iterator_traversers(S, w, ord)
        start, (target, RefinementState(m))
    end
    states = parallel_traverse(init, last, ntasks, RefinementState; work = work) do (target, state), T
        collect_refined!(state, target, T, τ_r, τ_r_bound, cap, work, total_vol, volume_exceeded, tie_found, nothing)
    end
    volume_exceeded[] && return nothing, true
    tie_found[] && return nothing, false
    out = Tuple{Vector{NTuple{2, Int}}, Int}[]
    M_max = one(Int128)
    mv = 0
    for s in states
        append!(out, s.cells)
        s.M > M_max && (M_max = s.M)
        mv = Base.checked_add(mv, s.volume)
    end
    return (out, M_max, mv), false
end

function _refine_traverse_serial(S, w, ord, τ_r::Vector{Int64}, τ_r_bound::Int64, cap::Union{Nothing, Int}, p::Nothing)
    start, target = iterator_traversers(S, w, ord)
    state = RefinementState(length(τ_r))
    volume_exceeded = Ref(false)
    tie_found = Ref(false)
    while !volume_exceeded[] && !tie_found[] && !next_cell!(start)
        collect_refined!(state, target, start, τ_r, τ_r_bound, cap, nothing, nothing, volume_exceeded, tie_found, p)
    end
    volume_exceeded[] && return nothing, true
    tie_found[] && return nothing, false
    return (state.cells, state.M, state.volume), false
end

function _refine_traverse(
        S,
        w,
        r::Vector{Vector{Int64}},
        use_threads::Bool,
        ntasks::Int,
        cap::Union{Nothing, Int},
        progress::Nothing,
    )
    τ_r = Vector{Int64}(undef, sum(length, r; init = 0))
    τ_r_bound = zero(Int64)
    k = 0
    @inbounds for rᵢ in r, x in rᵢ
        k += 1
        neg_x = Int64(-Int128(x))
        τ_r[k] = neg_x
        ax = abs(neg_x)
        ax > τ_r_bound && (τ_r_bound = ax)
    end
    ord = RefinedTarget(τ_r)
    if use_threads
        return _refine_traverse_parallel(S, w, ord, τ_r, τ_r_bound, ntasks, cap)
    else
        return _refine_traverse_serial(S, w, ord, τ_r, τ_r_bound, cap, progress)
    end
end

# Traverses the cells of `w` refined by `r`. Returns `((cells, M, volume), false)` on success,
# `(nothing, true)` if `cap` was exceeded, or `(nothing, false)` if `r` has a tie.
function refine_traverse(
        S,
        w,
        r::Vector{Vector{Int64}};
        threads::Union{Bool, Integer} = false,
        cap::Union{Nothing, Int} = nothing,
        progress::Nothing = nothing,
    )
    return _refine_traverse(S, w, r, _use_threads(threads), _ntasks(threads), cap, progress)
end

function uniform_lifting_sampler(rng::Random.AbstractRNG, nterms::Integer, attempt::Integer = 1)
    b = Int64(1) << clamp(10 + Int(attempt), 1, 60)
    return rand(rng, (-b):b, nterms)
end
uniform_lifting_sampler(nterms::Integer, attempt::Integer = 1) =
    uniform_lifting_sampler(Random.default_rng(), nterms, attempt)

function gaussian_lifting_sampler(rng::Random.AbstractRNG, nterms::Integer, attempt::Integer = 1)
    scale = ldexp(1.0, clamp(11 + Int(attempt), 1, 50))
    lim = Float64(Int64(1) << 60)
    return map(_ -> round(Int64, clamp(randn(rng) * scale, -lim, lim)), 1:nterms)
end
gaussian_lifting_sampler(nterms::Integer, attempt::Integer = 1) =
    gaussian_lifting_sampler(Random.default_rng(), nterms, attempt)

end # module
