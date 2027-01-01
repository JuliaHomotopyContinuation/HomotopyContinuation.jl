# WP-SS4: Two-Stage Polyhedral Homotopy (`MixedSubdivisions.jl` + Column HNF Unit-Torus
# Binomial Cell Solver + Exact Rational Cell Normal + Minimax Möbius Warper + Shared
# Unique-Monomial Cross-Cell 8-Wide SIMD `ToricHomotopy` + Stage-2 `CoefficientHomotopy`).

export PolyhedralStartSolutionsIterator, mixed_volume

##############################################################################
# 1. Exact Column Hermite Normal Form (`V * U = L`, Int128 + BigInt Fallback)
##############################################################################

@inline _hnf_add(::Type{Int128}, a::Int128, b::Int128) = Base.checked_add(a, b)
@inline _hnf_sub(::Type{Int128}, a::Int128, b::Int128) = Base.checked_sub(a, b)
@inline _hnf_mul(::Type{Int128}, a::Int128, b::Int128) = Base.checked_mul(a, b)
@inline _hnf_neg(::Type{Int128}, a::Int128) = Base.checked_neg(a)
@inline _hnf_add(::Type{BigInt}, a::BigInt, b::BigInt) = a + b
@inline _hnf_sub(::Type{BigInt}, a::BigInt, b::BigInt) = a - b
@inline _hnf_mul(::Type{BigInt}, a::BigInt, b::BigInt) = a * b
@inline _hnf_neg(::Type{BigInt}, a::BigInt) = -a

function _column_hnf_typed(::Type{T}, V_in::AbstractMatrix{<:Integer}) where {T <: Integer}
    n = size(V_in, 1)
    L = Matrix{T}(V_in)
    U = Matrix{T}(LinearAlgebra.I, n, n)
    zeroT = zero(T)
    oneT = one(T)
    negoneT = -oneT
    @inbounds for k in 1:n
        # Smallest-nonzero-pivot RoundNearest reduction keeps unimodular U entries dramatically
        # smaller than pairwise gcdx (prevents Int128 -> BigInt swell on n >= 10).
        while true
            p = 0
            best = zeroT
            for j in k:n
                v = L[k, j]
                v == zeroT && continue
                av = v < zeroT ? _hnf_neg(T, v) : v
                if p == 0 || av < best
                    p = j
                    best = av
                    best == oneT && break
                end
            end
            p == 0 && throw(LinearAlgebra.SingularException(k))
            if p != k
                for r in k:n
                    L[r, k], L[r, p] = L[r, p], L[r, k]
                end
                for r in 1:n
                    U[r, k], U[r, p] = U[r, p], U[r, k]
                end
            end
            piv = L[k, k]
            if piv == oneT || piv == negoneT
                # Unit-pivot fast path: exact elimination in a single pass with zero divisions.
                for j in (k + 1):n
                    v = L[k, j]
                    v == zeroT && continue
                    q = piv == oneT ? v : _hnf_neg(T, v)
                    L[k, j] = zeroT
                    for r in (k + 1):n
                        L[r, j] = _hnf_sub(T, L[r, j], _hnf_mul(T, q, L[r, k]))
                    end
                    for r in 1:n
                        U[r, j] = _hnf_sub(T, U[r, j], _hnf_mul(T, q, U[r, k]))
                    end
                end
                break
            end
            any_rem = false
            for j in (k + 1):n
                v = L[k, j]
                v == zeroT && continue
                q = div(v, piv, RoundNearest)
                if q != zeroT
                    for r in k:n
                        L[r, j] = _hnf_sub(T, L[r, j], _hnf_mul(T, q, L[r, k]))
                    end
                    for r in 1:n
                        U[r, j] = _hnf_sub(T, U[r, j], _hnf_mul(T, q, U[r, k]))
                    end
                end
                L[k, j] != zeroT && (any_rem = true)
            end
            any_rem || break
        end
        if L[k, k] < zeroT
            for r in k:n
                L[r, k] = _hnf_neg(T, L[r, k])
            end
            for r in 1:n
                U[r, k] = _hnf_neg(T, U[r, k])
            end
        end
        piv = L[k, k]
        if piv == oneT
            # h_kk == 1 fast path: q = L[k, j] directly (no fld division), L[k, j] -> 0.
            for j in 1:(k - 1)
                q = L[k, j]
                q == zeroT && continue
                L[k, j] = zeroT
                for r in (k + 1):n
                    L[r, j] = _hnf_sub(T, L[r, j], _hnf_mul(T, q, L[r, k]))
                end
                for r in 1:n
                    U[r, j] = _hnf_sub(T, U[r, j], _hnf_mul(T, q, U[r, k]))
                end
            end
        else
            for j in 1:(k - 1)
                q = fld(L[k, j], piv)
                q == zeroT && continue
                for r in k:n
                    L[r, j] = _hnf_sub(T, L[r, j], _hnf_mul(T, q, L[r, k]))
                end
                for r in 1:n
                    U[r, j] = _hnf_sub(T, U[r, j], _hnf_mul(T, q, U[r, k]))
                end
            end
        end
    end
    return L, U
end

"""
    column_hnf(V_in::AbstractMatrix{<:Integer}) -> (L, U)

First-principles integer Column Hermite Normal Form: computes unimodular `U ∈ GL_n(ℤ)`
(`|det(U)| = 1`) and lower-triangular `L = V_in * U` with `L[k, k] > 0` and
`0 ≤ L[k, j] < L[k, k]` for `j < k`. Uses `Int128` with checked arithmetic and automatic
`BigInt` fallback on overflow.
"""
function column_hnf(V_in::AbstractMatrix{<:Integer})
    n = size(V_in, 1)
    size(V_in, 2) == n || throw(DimensionMismatch("Expected square edge matrix, got $(size(V_in))"))
    try
        return _column_hnf_typed(Int128, V_in)
    catch err
        err isa OverflowError &&
            return Base.inferencebarrier(_column_hnf_typed)(BigInt, V_in)::Tuple{Matrix{BigInt}, Matrix{BigInt}}
        rethrow()
    end
end

##############################################################################
# 2. Exact Rational Cell Normal & Per-Cell Minimum-Gap Normalized Exponents
##############################################################################

function _exact_cell_exponents_typed(
        ::Type{TI},
        supports::Vector{Matrix{Int32}},
        lifting::AbstractVector{<:AbstractVector{<:Integer}},
        cell::MixedSubdivisions.MixedCell,
        L::AbstractMatrix{<:Integer},
        U::AbstractMatrix{<:Integer},
        eq_ptr::Vector{Int32},
    ) where {TI <: Integer}
    n = length(supports)
    RT = Rational{TI}
    Δω = Vector{RT}(undef, n)
    for i in 1:n
        ai, bi = cell.indices[i]
        Δω[i] = RT(TI(lifting[i][bi]) - TI(lifting[i][ai]))
    end
    z = Vector{RT}(undef, n)
    for k in 1:n
        acc = Δω[k]
        for q in 1:(k - 1)
            acc -= RT(TI(L[k, q])) * z[q]
        end
        z[k] = acc / RT(TI(L[k, k]))
    end
    γ = Vector{RT}(undef, n)
    for j in 1:n
        s = zero(RT)
        for k in 1:n
            s += RT(TI(U[j, k])) * z[k]
        end
        γ[j] = s
    end

    M_tot = Int(eq_ptr[n + 1]) - 1
    m_rat = Vector{RT}(undef, M_tot)
    has_pos = false
    m_min = zero(RT)
    for i in 1:n
        A = supports[i]
        ω = lifting[i]
        ai, bi = cell.indices[i]
        βi = RT(TI(ω[ai]))
        βi_chk = RT(TI(ω[bi]))
        for j in 1:n
            βi += RT(TI(A[j, ai])) * γ[j]
            βi_chk += RT(TI(A[j, bi])) * γ[j]
        end
        βi == βi_chk || error("Exact cell normal mismatch on equation $i: $βi vs $βi_chk")
        t0 = Int(eq_ptr[i]) - 1
        mi = size(A, 2)
        for k in 1:mi
            if k == ai || k == bi
                m_rat[t0 + k] = zero(RT)
            else
                val = RT(TI(ω[k])) - βi
                for j in 1:n
                    val += RT(TI(A[j, k])) * γ[j]
                end
                val > 0 || error("Non-positive lifted gap $val at equation $i, term $k")
                m_rat[t0 + k] = val
                if !has_pos || val < m_min
                    m_min = val
                    has_pos = true
                end
            end
        end
    end
    inv_min = has_pos ? inv(m_min) : one(RT)
    m_hat = Vector{Float64}(undef, M_tot)
    m_max = 1.0
    for t in 1:M_tot
        v = Float64(m_rat[t] * inv_min)
        m_hat[t] = v
        v > m_max && (m_max = v)
    end
    return m_hat, m_max
end

Base.@nospecializeinfer function exact_cell_exponents(
        supports::Vector{Matrix{Int32}},
        @nospecialize(lifting::AbstractVector{<:AbstractVector{<:Integer}}),
        cell::MixedSubdivisions.MixedCell,
        @nospecialize(L::AbstractMatrix),
        @nospecialize(U::AbstractMatrix),
        eq_ptr::Vector{Int32},
    )::Tuple{Vector{Float64}, Float64}
    if eltype(L) === Int128 && eltype(U) === Int128
        try
            return _exact_cell_exponents_typed(Int128, supports, lifting, cell, L, U, eq_ptr)
        catch err
            err isa OverflowError || rethrow()
        end
    end
    Base.inferencebarrier(_exact_cell_exponents_typed)(BigInt, supports, lifting, cell, L, U, eq_ptr)::Tuple{Vector{Float64}, Float64}
end

##############################################################################
# 3. Unit-Torus Binomial Cell Solver & O(1) Polyhedral Start Solutions Iterator
##############################################################################

"""
    ToricStartPoint <: AbstractVector{ComplexF64}

Unit-torus start point `y ∈ (S^1)^n` tagged with its owning fine mixed-cell index `cell_id`,
enabling seamless scalar and 8-wide SIMD cross-cell tracking in [`ToricHomotopy`](@ref).
"""
struct ToricStartPoint <: AbstractVector{ComplexF64}
    y::Vector{ComplexF64}
    cell_id::Int32
end

Base.size(p::ToricStartPoint) = size(p.y)
Base.length(p::ToricStartPoint) = length(p.y)
Base.IndexStyle(::Type{ToricStartPoint}) = IndexLinear()
@inline Base.getindex(p::ToricStartPoint, i::Int) = @inbounds p.y[i]

struct _ToricCellSolver
    L_f64::Matrix{Float64}
    U_f64::Matrix{Float64}
    L_dd::Matrix{Float64x2}
    U_dd::Matrix{Float64x2}
    inv_diagL_dd::Vector{Float64x2}
    diagL::Vector{Int}
    r0::Vector{Float64}
    φ_f64::Vector{Float64}
    φ_turns::Vector{Float64x2}
    V::Matrix{Int32}
    neg_gb_over_ga::Vector{ComplexF64}
    L_big::Union{Nothing, Matrix{BigInt}}
    U_big::Union{Nothing, Matrix{BigInt}}
    fast_phase::Bool
    max_V::Int32
    volume::Int
    cum_offset::Int
    cell_id::Int32
end

"""
    PolyhedralStartSolutionsIterator <: AbstractVector{ToricStartPoint}

Memoryless `O(1)` random-access iterator over all `∑_C vol(C) = MV` cell-gauged binomial
start roots `z^{(0)} ∈ (ℂ*)^n` (`|z^{(0)}_j| = r_{0,j} ∈ [1/√2, √2]`) computed via exact
integer Column HNF `V U = L` and 1 log-space Newton polish step.
"""
struct PolyhedralStartSolutionsIterator <: AbstractVector{ToricStartPoint}
    n::Int
    cells::Vector{_ToricCellSolver}
    cell_offsets::Vector{Int}
    total::Int
end

Base.size(it::PolyhedralStartSolutionsIterator) = (it.total,)
Base.show(io::IO, it::PolyhedralStartSolutionsIterator) =
    print(
    io, "PolyhedralStartSolutionsIterator() with ", it.total, " start ",
    Printing.plural("solution", it.total)
)
Base.show(io::IO, ::MIME"text/plain", it::PolyhedralStartSolutionsIterator) = show(io, it)
Base.length(it::PolyhedralStartSolutionsIterator) = it.total
Base.IndexStyle(::Type{PolyhedralStartSolutionsIterator}) = IndexLinear()

# Fast signed integer power of a general nonzero complex number (no conj assumption)
@inline function _signed_pow(z::ComplexF64, e::Int32)
    e == 0 && return ComplexF64(1.0, 0.0)
    return e > 0 ? td_pow(z, Int(e)) : inv(td_pow(z, -Int(e)))
end

@noinline function _binomial_phases_big!(y::Vector{ComplexF64}, cell::_ToricCellSolver, rem0::Int)
    n = length(y)
    L_big = cell.L_big::Matrix{BigInt}
    U_big = cell.U_big::Matrix{BigInt}
    max_bits = 64
    for u in U_big
        b = ndigits(abs(u); base = 2)
        b > max_bits && (max_bits = b)
    end
    for l in L_big
        b = ndigits(abs(l); base = 2)
        b > max_bits && (max_bits = b)
    end
    prec = max(256, 128 + 2 * max_bits)
    setprecision(BigFloat, prec) do
        twopi = 2 * BigFloat(π)
        ψ = Vector{BigFloat}(undef, n)
        rem = rem0
        for k in 1:n
            dk = cell.diagL[k]
            rem, mk = fldmod(rem, dk)
            rk = cell.neg_gb_over_ga[k]
            φk = atan(BigFloat(imag(rk)), BigFloat(real(rk))) / twopi
            acc = φk + BigFloat(mk)
            for q in 1:(k - 1)
                lkq = L_big[k, q]
                iszero(lkq) && continue
                acc -= BigFloat(lkq) * ψ[q]
            end
            ψ[k] = dk == 1 ? acc : acc / BigFloat(L_big[k, k])
        end
        r0 = cell.r0
        for j in 1:n
            α = BigFloat(0)
            for k in 1:n
                ujk = U_big[j, k]
                iszero(ujk) && continue
                t = BigFloat(ujk) * ψ[k]
                α += t - round(t)
            end
            α -= round(α)
            s, c = sincospi(2.0 * Float64(α))
            y[j] = r0[j] * ComplexF64(c, s)
        end
    end
    return y
end

function Base.getindex(it::PolyhedralStartSolutionsIterator, idx::Int)
    @boundscheck (1 <= idx <= it.total || throw(BoundsError(it, idx)))
    idx0 = idx - 1
    c_idx = searchsortedlast(it.cell_offsets, idx0)
    cell = @inbounds it.cells[c_idx]
    n = it.n
    rem = idx0 - cell.cum_offset
    y = Vector{ComplexF64}(undef, n)
    L = cell.L_f64
    U = cell.U_f64
    if cell.fast_phase
        ψ = Vector{Float64}(undef, n)
        φ = cell.φ_f64
        r0 = cell.r0
        @inbounds for k in 1:n
            dk = cell.diagL[k]
            if dk == 1
                acc = φ[k]
                for q in 1:(k - 1)
                    acc -= L[k, q] * ψ[q]
                end
                ψ[k] = acc
            else
                rem, mk = fldmod(rem, dk)
                acc = φ[k] + (2.0 * π) * Float64(mk)
                for q in 1:(k - 1)
                    acc -= L[k, q] * ψ[q]
                end
                ψ[k] = acc / L[k, k]
            end
        end
        @inbounds for j in 1:n
            θ = 0.0
            for k in 1:n
                θ += U[j, k] * ψ[k]
            end
            y[j] = r0[j] * cis(θ)
        end
    elseif cell.L_big !== nothing
        _binomial_phases_big!(y, cell, rem)
    else
        # Solve L * ψ_turns = φ_turns + m and θ_turns = U * ψ_turns in Float64x2 (106-bit),
        # reducing turns mod 1 before sincospi so large U entries never lose phase mod 2π.
        ψ = Vector{Float64x2}(undef, n)
        L_dd = cell.L_dd
        U_dd = cell.U_dd
        inv_dL = cell.inv_diagL_dd
        φ_turns = cell.φ_turns
        r0 = cell.r0
        @inbounds for k in 1:n
            dk = cell.diagL[k]
            if dk == 1
                acc = φ_turns[k]
                for q in 1:(k - 1)
                    lkq = L_dd[k, q]
                    iszero(lkq) && continue
                    acc -= lkq * ψ[q]
                end
                ψ[k] = acc
            else
                rem, mk = fldmod(rem, dk)
                acc = φ_turns[k] + Float64x2(mk)
                for q in 1:(k - 1)
                    lkq = L_dd[k, q]
                    iszero(lkq) && continue
                    acc -= lkq * ψ[q]
                end
                ψ[k] = acc * inv_dL[k]
            end
        end
        @inbounds for j in 1:n
            α = zero(Float64x2)
            for k in 1:n
                ujk = U_dd[j, k]
                iszero(ujk) && continue
                t = ujk * ψ[k]
                α += t - Float64x2(round(Float64(t)))
            end
            α -= Float64x2(round(Float64(α)))
            s, c = sincospi(2.0 * Float64(α))
            y[j] = r0[j] * ComplexF64(c, s)
        end
    end
    # 1 log-space Newton polish step using the already-factored HNF (L, U) when exponents
    # are small enough that Float64 monomial evaluation does not introduce more rounding
    # noise than the DD/BigFloat phase solve already achieved.
    V = cell.V
    max_V = cell.max_V
    if cell.L_big === nothing && max_V <= Int32(1024)
        rhs = cell.neg_gb_over_ga
        δ = Vector{ComplexF64}(undef, n)
        max_res = 0.0
        @inbounds for i in 1:n
            mon = ComplexF64(1.0, 0.0)
            for j in 1:n
                e = V[i, j]
                e == 0 && continue
                mon *= _signed_pow(y[j], e)
            end
            ratio = mon / rhs[i]
            di = -log(ratio)
            δ[i] = di
            ad = abs(di)
            ad > max_res && (max_res = ad)
        end
        noise_floor = max(1.0e-13, 64.0 * eps() * Float64(max_V) * Float64(n))
        if isfinite(max_res) && noise_floor < max_res < 1.0e-2
            Δψ = Vector{ComplexF64}(undef, n)
            @inbounds for k in 1:n
                acc = δ[k]
                for q in 1:(k - 1)
                    acc -= L[k, q] * Δψ[q]
                end
                lkk = L[k, k]
                Δψ[k] = lkk == 1.0 ? acc : acc / lkk
            end
            @inbounds for j in 1:n
                Δz = zero(ComplexF64)
                for k in 1:n
                    Δz += U[j, k] * Δψ[k]
                end
                y[j] *= exp(Δz)
            end
        end
    end
    return ToricStartPoint(y, cell.cell_id)
end

# Cell-gauged polyhedral start roots satisfy |z^{(0)}_j| ∈ [1/√2, √2] (or O(1) if unclamped)
function compute_scale!(s::Vector{Float64}, it::PolyhedralStartSolutionsIterator)
    fill!(s, 1.0)
    @inbounds for cell in it.cells
        for j in eachindex(s)
            rj = cell.r0[j]
            rj > s[j] && (s[j] = rj)
        end
    end
    return s
end

##############################################################################
# 4. Shared Deduplicated Unique-Monomial Table & Minimax Möbius Warper
##############################################################################

struct _UniqueMonomialTable
    n::Int
    n_uniq::Int
    M_tot::Int
    max_pow_tbl::Int
    max_deg_var::Vector{Int32}
    monom_ptr::Vector{Int32}
    monom_var::Vector{Int32}
    monom_exp::Vector{Int32}
    eq_ptr::Vector{Int32}
    term_monom::Vector{Int32}
    term_g::Vector{ComplexF64}
end

function _build_unique_monomial_table(
        supports::Vector{Matrix{Int32}},
        g_coeffs::Vector{Vector{ComplexF64}},
    )
    n = length(supports)
    col_to_id = Dict{Vector{Int32}, Int32}()
    monom_ptr = Int32[1]
    monom_var = Int32[]
    monom_exp = Int32[]
    max_deg_var = zeros(Int32, n)
    eq_ptr = Vector{Int32}(undef, n + 1)
    term_monom = Int32[]
    term_g = ComplexF64[]
    n_uniq = 0

    for i in 1:n
        A = supports[i]
        g = g_coeffs[i]
        eq_ptr[i] = Int32(length(term_monom) + 1)
        mi = size(A, 2)
        for k in 1:mi
            key = Vector{Int32}(undef, n)
            for j in 1:n
                key[j] = A[j, k]
            end
            uid = get(col_to_id, key, Int32(0))
            if uid == 0
                n_uniq += 1
                uid = Int32(n_uniq)
                col_to_id[key] = uid
                for j in 1:n
                    e = key[j]
                    if e > 0
                        push!(monom_var, Int32(j))
                        push!(monom_exp, e)
                        e > max_deg_var[j] && (max_deg_var[j] = e)
                    end
                end
                push!(monom_ptr, Int32(length(monom_var) + 1))
            end
            push!(term_monom, uid)
            push!(term_g, g[k])
        end
    end
    eq_ptr[n + 1] = Int32(length(term_monom) + 1)
    max_p = min(Int(maximum(max_deg_var; init = Int32(0))), 32)
    return _UniqueMonomialTable(
        n, n_uniq, length(term_monom), max_p, max_deg_var,
        monom_ptr, monom_var, monom_exp, eq_ptr, term_monom, term_g
    )
end

# Minimax Möbius time warper τ_C(s) = ρ s / (1 + (ρ - 1) s) for s(t) = s0 + s1 * t
@inline function _mobius_jet(s0::T, s1::T, ρ_f::Float64) where {T}
    ρ = convert(real(T), ρ_f)
    α = ρ - one(real(T))
    q0 = one(T) + α * s0
    inv_q0 = inv(q0)
    τ0 = (ρ * s0) * inv_q0
    inv_q0_2 = inv_q0 * inv_q0
    τ1 = (ρ * s1) * inv_q0_2
    r = -(α * s1) * inv_q0
    τ2 = τ1 * r
    τ3 = τ2 * r
    return (τ0, τ1, τ2, τ3)
end

@inline function _toric_cpow(z::T, μ::Float64) where {T <: Union{ComplexF64, ComplexDF64, ComplexQD}}
    μ == 0.0 && return one(T)
    μ == 1.0 && return z
    μ == 2.0 && return z * z
    μ == 3.0 && return (z * z) * z
    iszero(z) && return zero(T)
    if T === ComplexF64
        imag(z) == 0.0 && real(z) > 0.0 && return ComplexF64(real(z)^μ, 0.0)
        return exp(μ * log(z))
    end
    return ModelKit.op_exp(ModelKit.op_log(z) * real(T)(μ))
end

@inline function _toric_cpow_hoisted(
        τ0::T,
        μ::Float64,
        at_zero::Bool,
        is_pos_real::Bool,
        log_τ0_r::Float64,
        log_τ0_c::T,
    ) where {T <: Union{ComplexF64, ComplexDF64, ComplexQD}}
    μ == 0.0 && return one(T)
    μ == 1.0 && return τ0
    μ == 2.0 && return τ0 * τ0
    μ == 3.0 && return (τ0 * τ0) * τ0
    at_zero && return zero(T)
    if T === ComplexF64
        is_pos_real && return ComplexF64(exp(μ * log_τ0_r), 0.0)
        return exp(μ * log_τ0_c)
    end
    return ModelKit.op_exp(log_τ0_c * real(T)(μ))
end

@inline function _toric_hoist_log(τ0::T) where {T <: Union{ComplexF64, ComplexDF64, ComplexQD}}
    at_zero = iszero(τ0)
    if T === ComplexF64
        is_pos_real = !at_zero && imag(τ0) == 0.0 && real(τ0) > 0.0
        log_r = is_pos_real ? log(real(τ0)) : 0.0
        log_c = (!at_zero && !is_pos_real) ? log(τ0) : zero(ComplexF64)
        return (at_zero, is_pos_real, log_r, log_c)
    end
    log_c = at_zero ? zero(T) : ModelKit.op_log(τ0)
    return (at_zero, false, 0.0, log_c)
end

@inline function _toric_weight_jet(
        gk::T,
        μ::Float64,
        τ0::T,
        τ1::T,
        τ2::T,
        τ3::T,
        at_zero::Bool,
        is_pos_real::Bool,
        log_τ0_r::Float64,
        log_τ0_c::T,
        u1::T,
        u2::T,
        u3::T,
    ) where {T}
    zT = zero(T)
    if μ == 0.0
        return (gk, zT, zT, zT)
    elseif at_zero
        if μ == 1.0
            return (zT, gk * τ1, gk * τ2, gk * τ3)
        elseif μ == 2.0
            return (zT, zT, gk * (τ1 * τ1), gk * (2 * (τ1 * τ2)))
        elseif μ == 3.0
            return (zT, zT, zT, gk * ((τ1 * τ1) * τ1))
        else
            return (zT, zT, zT, zT)
        end
    else
        p0 = gk * _toric_cpow_hoisted(τ0, μ, false, is_pos_real, log_τ0_r, log_τ0_c)
        iszero(p0) && return (zT, zT, zT, zT)
        R = real(T)
        μR = convert(R, μ)
        μ1 = convert(R, μ - 1.0)
        μ2 = convert(R, μ - 2.0)
        half = convert(R, 0.5)
        inv6 = inv(convert(R, 6.0))
        u12 = u1 * u1
        w1 = p0 * (μR * u1)
        w2 = p0 * (μR * u2 + (half * μR * μ1) * u12)
        w3 = p0 * (μR * u3 + (μR * μ1) * (u1 * u2) + (inv6 * μR * μ1 * μ2) * (u12 * u1))
        return (p0, w1, w2, w3)
    end
end
