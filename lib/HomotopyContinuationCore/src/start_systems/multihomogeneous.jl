# WP-SS3 (Part 2): Linear-Product Start System, MultiHomogeneousHomotopy, SIMD, Charts & Iterator.

##############################################################################
# 4. Haar Bombieri-Weyl Linear-Product Start System (Flat CSR, Zero-Alloc)
##############################################################################

"""
    LinearProductStartSystem

Haar-uniform Bombieri-Weyl unit-norm linear-product start system matching variable
partition `groups = (Z_1, ..., Z_k)` and multidegree matrix `D::Matrix{Int}` (`n × k`):
`G_i(y) = γ_i ∏_{g : D[i,g] > 0} ∏_{l=1}^{D[i,g]} (∑_r a_{i,g,l,r} y_{Z_g[r]} - b_{i,g,l})`.
"""
struct LinearProductStartSystem
    n::Int
    groups::Vector{Vector{Int}}
    D::Matrix{Int}
    γ::Vector{ComplexF64}
    A_lin::Matrix{Matrix{ComplexF64}}
    b_lin::Matrix{Vector{ComplexF64}}
    # Flat CSR layout for allocation-free SIMD / F64 / DD / QD evaluation
    eq_fac_ptr::Vector{Int}
    fac_grp::Vector{Int}
    fac_b::Vector{ComplexF64}
    fac_a_ptr::Vector{Int}
    fac_a::Vector{ComplexF64}
    max_eq_facs::Int
end

function _build_lp_csr(
        n::Int,
        groups::Vector{Vector{Int}},
        D::Matrix{Int},
        A_lin::Matrix{Matrix{ComplexF64}},
        b_lin::Matrix{Vector{ComplexF64}},
    )
    k = length(groups)
    eq_fac_ptr = Vector{Int}(undef, n + 1)
    fac_grp = Int[]
    fac_b = ComplexF64[]
    fac_a_ptr = Int[1]
    fac_a = ComplexF64[]
    max_eq = 0
    for i in 1:n
        eq_fac_ptr[i] = length(fac_grp) + 1
        nf_i = 0
        for g in 1:k
            d = D[i, g]
            d == 0 && continue
            mg = length(groups[g])
            A = A_lin[i, g]
            b = b_lin[i, g]
            for l in 1:d
                push!(fac_grp, g)
                push!(fac_b, b[l])
                for r in 1:mg
                    push!(fac_a, A[l, r])
                end
                push!(fac_a_ptr, length(fac_a) + 1)
                nf_i += 1
            end
        end
        nf_i > max_eq && (max_eq = nf_i)
    end
    eq_fac_ptr[n + 1] = length(fac_grp) + 1
    return eq_fac_ptr, fac_grp, fac_b, fac_a_ptr, fac_a, max_eq
end

function LinearProductStartSystem(
        groups::Vector{Vector{Int}},
        D::Matrix{Int};
        rng::Random.AbstractRNG = Random.Xoshiro(0x4d48535441525401),
    )
    n, k = size(D)
    γ = ComplexF64[cis(2π * rand(rng)) for _ in 1:n]
    A_lin = Matrix{Matrix{ComplexF64}}(undef, n, k)
    b_lin = Matrix{Vector{ComplexF64}}(undef, n, k)
    for i in 1:n, g in 1:k
        d = D[i, g]
        mg = length(groups[g])
        A = Matrix{ComplexF64}(undef, d, mg)
        b = Vector{ComplexF64}(undef, d)
        for l in 1:d
            # Haar unit-sphere Bombieri-Weyl normalized hyperplane: ||(a, b)||_2 = 1
            nrm2 = 0.0
            for r in 1:mg
                z = complex(randn(rng), randn(rng))
                A[l, r] = z
                nrm2 += abs2(z)
            end
            zb = complex(randn(rng), randn(rng))
            nrm2 += abs2(zb)
            inv_nrm = inv(sqrt(nrm2))
            for r in 1:mg
                A[l, r] *= inv_nrm
            end
            b[l] = zb * inv_nrm
        end
        A_lin[i, g] = A
        b_lin[i, g] = b
    end
    eq_fac_ptr, fac_grp, fac_b, fac_a_ptr, fac_a, max_eq =
        _build_lp_csr(n, groups, D, A_lin, b_lin)
    return LinearProductStartSystem(
        n, groups, D, γ, A_lin, b_lin,
        eq_fac_ptr, fac_grp, fac_b, fac_a_ptr, fac_a, max_eq
    )
end

# Exact algebraic multi-projective chart transformation of every linear factor:
# - Projectivized block Z_g (pivot p_g): z_{p_g} L(y) = ∑_{j ≠ p_g} (a_j σ_j) z_j - b z_{p_g} - (-a_{p_g} σ_{p_g})
# - Affine block Z_g:                    L(y)         = ∑_{j ∈ Z_g} (a_j σ_j) z_j - b
function _chart_transform_linear_product(G::LinearProductStartSystem, spec::ChartSpec)
    is_weighted(spec) && return nothing
    n, k = size(G.D)
    # Map each chart block to the matching partition block in G.groups
    pivot_of_group = zeros(Int, k)
    for (cg, cgrp) in enumerate(spec.groups)
        g_idx = findfirst(==(cgrp), G.groups)
        g_idx === nothing && return nothing
        pivot_of_group[g_idx] = spec.pivots[cg]
    end
    A_new = Matrix{Matrix{ComplexF64}}(undef, n, k)
    b_new = Matrix{Vector{ComplexF64}}(undef, n, k)
    σ = spec.σ
    for i in 1:n, g in 1:k
        d = G.D[i, g]
        grp = G.groups[g]
        mg = length(grp)
        A0 = G.A_lin[i, g]
        b0 = G.b_lin[i, g]
        A1 = Matrix{ComplexF64}(undef, d, mg)
        b1 = Vector{ComplexF64}(undef, d)
        piv = pivot_of_group[g]
        if piv == 0
            for l in 1:d
                for r in 1:mg
                    A1[l, r] = A0[l, r] * σ[grp[r]]
                end
                b1[l] = b0[l]
            end
        else
            for l in 1:d
                b1_val = zero(ComplexF64)
                for r in 1:mg
                    j = grp[r]
                    if j == piv
                        A1[l, r] = -b0[l]
                        b1_val = -A0[l, r] * σ[j]
                    else
                        A1[l, r] = A0[l, r] * σ[j]
                    end
                end
                b1[l] = b1_val
            end
        end
        A_new[i, g] = A1
        b_new[i, g] = b1
    end
    eq_fac_ptr, fac_grp, fac_b, fac_a_ptr, fac_a, max_eq =
        _build_lp_csr(n, G.groups, G.D, A_new, b_new)
    return LinearProductStartSystem(
        n, G.groups, G.D, G.γ, A_new, b_new,
        eq_fac_ptr, fac_grp, fac_b, fac_a_ptr, fac_a, max_eq
    )
end

# Zero-safe, zero-allocation prefix-suffix blend:
# u[i] = omc * u[i] + c * G_i(y), U[i, j] = omc * U[i, j] + c * ∂G_i/∂y_j
function _lp_blend_eval_and_jac!(
        u::AbstractVector{T},
        U::Union{Nothing, AbstractMatrix{T}},
        G::LinearProductStartSystem,
        y::AbstractVector{T},
        c::T,
        omc::T,
        vals::Vector{T},
        pref::Vector{T},
    ) where {T}
    if T <: Complex && iszero(c)
        return nothing
    end
    n = G.n
    groups = G.groups
    eq_ptr = G.eq_fac_ptr
    fac_grp = G.fac_grp
    fac_b = G.fac_b
    fac_a_ptr = G.fac_a_ptr
    fac_a = G.fac_a
    omc_zero = T <: Complex && iszero(omc)
    if U !== nothing
        if omc_zero
            fill!(U, zero(T))
        elseif T === ComplexF64 && imag(omc) == 0.0
            s = real(omc)
            @inbounds for idx in eachindex(U)
                z = U[idx]
                U[idx] = ComplexF64(s * real(z), s * imag(z))
            end
        else
            @inbounds for idx in eachindex(U)
                U[idx] = omc * U[idx]
            end
        end
    end
    @inbounds for i in 1:n
        f0 = eq_ptr[i]
        f1 = eq_ptr[i + 1] - 1
        nf = f1 - f0 + 1
        cγ = c * convert(T, G.γ[i])
        if nf == 0
            u[i] = omc_zero ? cγ : (omc * u[i] + cγ)
            continue
        end
        pref[1] = cγ
        for q in 1:nf
            f = f0 + q - 1
            grp = groups[fac_grp[f]]
            ap = fac_a_ptr[f]
            v = -convert(T, fac_b[f])
            for r in eachindex(grp)
                v = v + convert(T, fac_a[ap + r - 1]) * y[grp[r]]
            end
            vals[q] = v
            pref[q + 1] = pref[q] * v
        end
        u[i] = omc_zero ? pref[nf + 1] : (omc * u[i] + pref[nf + 1])
        if U !== nothing
            suff = one(T)
            for q in nf:-1:1
                dG_dv = pref[q] * suff
                f = f0 + q - 1
                grp = groups[fac_grp[f]]
                ap = fac_a_ptr[f]
                for r in eachindex(grp)
                    j = grp[r]
                    U[i, j] = U[i, j] + dG_dv * convert(T, fac_a[ap + r - 1])
                end
                suff = suff * vals[q]
            end
        end
    end
    return nothing
end

# Zero-allocation truncated polynomial product 3-jet blend for linear-product start system
function _lp_blend_taylor!(
        u::AbstractVector{T},
        ::Val{K},
        G::LinearProductStartSystem,
        tf::AbstractMatrix{T},
        ty::AbstractMatrix{T},
        c0::T,
        omc0::T,
        c1::T,
    ) where {K, T}
    n = G.n
    groups = G.groups
    eq_ptr = G.eq_fac_ptr
    fac_grp = G.fac_grp
    fac_b = G.fac_b
    fac_a_ptr = G.fac_a_ptr
    fac_a = G.fac_a
    zT = zero(T)
    @inbounds for i in 1:n
        f0 = eq_ptr[i]
        f1 = eq_ptr[i + 1] - 1
        p0 = convert(T, G.γ[i])
        p1 = zT
        p2 = zT
        p3 = zT
        for f in f0:f1
            grp = groups[fac_grp[f]]
            ap = fac_a_ptr[f]
            v0 = -convert(T, fac_b[f])
            v1 = zT
            v2 = zT
            for r in eachindex(grp)
                a = convert(T, fac_a[ap + r - 1])
                col = grp[r]
                v0 = v0 + a * ty[1, col]
                K >= 2 && (v1 = v1 + a * ty[2, col])
                K >= 3 && (v2 = v2 + a * ty[3, col])
            end
            if K == 1
                p0 = p0 * v0
            elseif K == 2
                np2 = p2 * v0 + p1 * v1
                np1 = p1 * v0 + p0 * v1
                np0 = p0 * v0
                p0, p1, p2 = np0, np1, np2
            else
                np3 = p3 * v0 + p2 * v1 + p1 * v2
                np2 = p2 * v0 + p1 * v1 + p0 * v2
                np1 = p1 * v0 + p0 * v1
                np0 = p0 * v0
                p0, p1, p2, p3 = np0, np1, np2, np3
            end
        end
        tg_km1, tg_k = if K == 1
            (p0, p1)
        elseif K == 2
            (p1, p2)
        else
            (p2, p3)
        end
        u[i] = omc0 * tf[K + 1, i] + c0 * tg_k + c1 * (tg_km1 - tf[K, i])
    end
    return nothing
end

##############################################################################
# 5. MultiHomogeneousHomotopy (F64, DD, QD, 8-Wide SIMD, ∏ ℙ^{m_g} Charts)
##############################################################################

struct _MHExtendedAux{E}
    tf::ModelKit.TaylorVector{4, E}
    vals::Vector{E}
    pref::Vector{E}
end

mutable struct _MHBatchBuf
    c8::ComplexVec8
    omc8::ComplexVec8
    dc8::ComplexVec8
    tf8::ModelKit.TaylorVector{4, ComplexVec8}
    vals8::Vector{ComplexVec8}
    pref8::Vector{ComplexVec8}
end

"""
    MultiHomogeneousHomotopy(F, G::LinearProductStartSystem; is_chart = false)

Linear-in-`c` multi-homogeneous homotopy `H(y, c) = (1 - c) F(y) + c G(y)` (`c: 1 → 0`),
with Haar Bombieri-Weyl linear-product start system `G`, zero-safe prefix-suffix
evaluation/Jacobian, 8-wide `ComplexVec8` SIMD batch tracking, `ComplexDF64`/`ComplexQD`
rungs, and multi-projective `∏ ℙ^{m_g}` chart compactification.
"""
mutable struct MultiHomogeneousHomotopy{S} <: AbstractLinearBlendHomotopy
    F::S
    G::LinearProductStartSystem
    is_chart::Bool
    jac_subset_F::Bool
    tf_f64::ModelKit.TaylorVector{4, ComplexF64}
    vals_f64::Vector{ComplexF64}
    pref_f64::Vector{ComplexF64}
    batch::Union{Nothing, _MHBatchBuf}
end

function _mh_jac_subset_F(F, G::LinearProductStartSystem)
    F isa ModelKit.InterpretedSystem || return false
    rv = ModelKit.analyze_system(F.system).row_vars
    length(rv) == G.n || return false
    D = G.D
    groups = G.groups
    @inbounds for i in 1:G.n
        rvi = rv[i]
        for g in eachindex(groups)
            D[i, g] > 0 || continue
            for j in groups[g]
                j in rvi || return false
            end
        end
    end
    return true
end

function MultiHomogeneousHomotopy(
        F::ModelKit.InterpretedSystem,
        G::LinearProductStartSystem;
        is_chart::Bool = false,
    )
    m, n = size(F)
    (m == n && n == G.n) || throw(DimensionMismatch("Expected $(G.n)×$(G.n) system, got $m×$n"))
    mf = max(1, G.max_eq_facs)
    return MultiHomogeneousHomotopy(
        F, G, is_chart, _mh_jac_subset_F(F, G),
        ModelKit.TaylorVector{4}(ComplexF64, n),
        Vector{ComplexF64}(undef, mf),
        Vector{ComplexF64}(undef, mf + 1),
        nothing
    )
end

function worker_homotopy(H::MultiHomogeneousHomotopy)
    mf = max(1, H.G.max_eq_facs)
    return MultiHomogeneousHomotopy(
        worker_system(H.F), H.G, H.is_chart, H.jac_subset_F,
        ModelKit.TaylorVector{4}(ComplexF64, H.G.n),
        Vector{ComplexF64}(undef, mf),
        Vector{ComplexF64}(undef, mf + 1),
        nothing
    )
end

extended_aux_type(::Type{E}, ::Type{<:MultiHomogeneousHomotopy}) where {E} =
    _MHExtendedAux{E}
@inline _unwrap_mh_aux(::Type{E}, aux::_MHExtendedAux{E}) where {E} = aux

function make_extended_aux(::Type{E}, H::MultiHomogeneousHomotopy) where {E}
    mf = max(1, H.G.max_eq_facs)
    return _MHExtendedAux{E}(
        ModelKit.TaylorVector{4}(E, H.G.n),
        Vector{E}(undef, mf), Vector{E}(undef, mf + 1)
    )
end

_is_chart_homotopy(H::MultiHomogeneousHomotopy) = H.is_chart
@inline _blend_ext_aux(::Type{E}, ::MultiHomogeneousHomotopy, B) where {E} =
    _unwrap_mh_aux(E, B.aux)
@inline _blend_tf(::MultiHomogeneousHomotopy, aux) = aux.tf
@inline _blend_batch_buf(H::MultiHomogeneousHomotopy) = H.batch::_MHBatchBuf

function homotopy_chart_spec(
        H::MultiHomogeneousHomotopy, x::AbstractVector{ComplexF64},
        σ::Vector{Float64}; v::Union{Nothing, Vector{Float64}} = nothing,
        min_scaled::Float64 = 1.0e3, allow_weighted::Bool = true
    )
    n = length(x)
    u = Vector{Float64}(undef, n)
    umax = 0.0
    @inbounds for j in 1:n
        uj = abs(x[j]) / σ[j]
        u[j] = uj
        uj > umax && (umax = uj)
    end
    umax > min_scaled || return nothing
    div_blocks = Int[]
    if v !== nothing
        for (g, grp) in enumerate(H.G.groups)
            if any(j -> isfinite(v[j]) && v[j] < CHART_VALUATION_MIN && u[j] > 10.0, grp)
                push!(div_blocks, g)
            end
        end
    end
    if isempty(div_blocks)
        thresh = max(100.0, 1.0e-3 * umax)
        for (g, grp) in enumerate(H.G.groups)
            if any(j -> u[j] > thresh, grp)
                push!(div_blocks, g)
            end
        end
    end
    isempty(div_blocks) && return nothing
    cgroups = Vector{Vector{Int}}(undef, length(div_blocks))
    cpivots = Vector{Int}(undef, length(div_blocks))
    for (idx, g) in enumerate(div_blocks)
        grp = H.G.groups[g]
        cgroups[idx] = copy(grp)
        piv = grp[1]
        bu = -1.0
        for j in grp
            if u[j] > bu
                bu = u[j]
                piv = j
            end
        end
        cpivots[idx] = piv
    end
    return ChartSpec(cgroups, cpivots, σ)
end

function chart_homotopy(
        H::MultiHomogeneousHomotopy, spec::ChartSpec,
        F_chart::ModelKit.InterpretedSystem, degs::Vector{Vector{Int}}
    )
    G_chart = _chart_transform_linear_product(H.G, spec)
    G_chart === nothing && return nothing
    n = H.G.n
    length(degs) == n || return nothing
    G_chart_count = length(spec.groups)
    g_map = Vector{Int}(undef, G_chart_count)
    all_match = true
    for (cg, cgrp) in enumerate(spec.groups)
        gi = findfirst(==(cgrp), H.G.groups)
        gi === nothing && return nothing
        g_map[cg] = gi
        for i in 1:n
            if degs[i][cg] != H.G.D[i, gi]
                all_match = false
            end
        end
    end
    all_match && return MultiHomogeneousHomotopy(F_chart, G_chart; is_chart = true)
    csys = certifiable(H.F)
    csys isa ModelKit.InterpretedSystem || return nothing
    S_adj = _align_chart_degrees(
        csys.system, F_chart.system, spec, degs, n, G_chart_count,
        (i, cg) -> H.G.D[i, g_map[cg]]
    )
    S_adj === nothing && return nothing
    return MultiHomogeneousHomotopy(ModelKit.InterpretedSystem(S_adj), G_chart; is_chart = true)
end

function chart_homotopy(
        H::MultiHomogeneousHomotopy, spec::ChartSpec,
        F_chart::ModelKit.InterpretedSystem
    )
    G_chart = _chart_transform_linear_product(H.G, spec)
    G_chart === nothing && return nothing
    return MultiHomogeneousHomotopy(F_chart, G_chart; is_chart = true)
end

@inline _blend_eval_and_jac!(u, U, H::MultiHomogeneousHomotopy, x, c, omc, ::Nothing) =
    _lp_blend_eval_and_jac!(u, U, H.G, x, c, omc, H.vals_f64, H.pref_f64)
@inline _blend_eval_and_jac!(u, U, H::MultiHomogeneousHomotopy, x, c, omc, aux::_MHExtendedAux) =
    _lp_blend_eval_and_jac!(u, U, H.G, x, c, omc, aux.vals, aux.pref)
@inline _blend_eval_and_jac!(u, U, H::MultiHomogeneousHomotopy, x, c, omc, B::_MHBatchBuf) =
    _lp_blend_eval_and_jac!(u, U, H.G, x, c, omc, B.vals8, B.pref8)

@inline _blend_taylor!(
    u, ::Val{K}, H::MultiHomogeneousHomotopy, tf, tx, c0, omc0, c1, ::Any;
    incremental::Bool = false
) where {K} =
    _lp_blend_taylor!(u, Val(K), H.G, tf, tx.data, c0, omc0, c1)

function init_batch_homotopy!(::BatchWorkspace, H::MultiHomogeneousHomotopy)
    if H.batch === nothing
        z = zero(ComplexVec8)
        mf = max(1, H.G.max_eq_facs)
        H.batch = _MHBatchBuf(
            z, z, z,
            ModelKit.TaylorVector{4}(ComplexVec8, H.G.n),
            Vector{ComplexVec8}(undef, mf),
            Vector{ComplexVec8}(undef, mf + 1)
        )
    end
    return nothing
end

##############################################################################
# 6. Block-Factorized MultiHomogeneousStartSolutionsIterator
##############################################################################

struct _MHAssignmentBlock
    eqs_per_group::Vector{Vector{Int}}
    group_sizes::Vector{Int}
    cum_offset::Int
    cached_sols::Vector{Union{Nothing, Vector{Vector{ComplexF64}}}}
end

"""
    MultiHomogeneousStartSolutionsIterator <: AbstractVector{Vector{ComplexF64}}

Block-factorized random-access start solutions iterator for a [`LinearProductStartSystem`](@ref).
Enumerates admissible equation-to-group assignments `φ` with `|φ⁻¹(g)| = m_g` and caches
small per-group `m_g × m_g` linear solves (`N_{φ,g} ≤ 2048`), solving larger blocks on demand
via binary search + mixed-radix decoding.
"""
struct MultiHomogeneousStartSolutionsIterator <: AbstractVector{Vector{ComplexF64}}
    G::LinearProductStartSystem
    blocks::Vector{_MHAssignmentBlock}
    block_offsets::Vector{Int}
    total::Int
end
Base.show(io::IO, it::MultiHomogeneousStartSolutionsIterator) =
    print(
    io, "Solutions iterator for a multi-homogeneous start system (", it.total, " start ",
    _plural("solution", it.total), ")"
)
Base.show(io::IO, ::MIME"text/plain", it::MultiHomogeneousStartSolutionsIterator) = show(io, it)

function _solve_group_linear_tuple(
        G::LinearProductStartSystem,
        g::Int,
        eqs_g::Vector{Int},
        local_idx::Int,
    )
    mg = length(eqs_g)
    M = Matrix{ComplexF64}(undef, mg, mg)
    rhs = Vector{ComplexF64}(undef, mg)
    rem = local_idx
    @inbounds for r in 1:mg
        eq = eqs_g[r]
        dg = G.D[eq, g]
        rem, l0 = fldmod(rem, dg)
        l = l0 + 1
        A = G.A_lin[eq, g]
        for c in 1:mg
            M[r, c] = A[l, c]
        end
        rhs[r] = G.b_lin[eq, g][l]
    end
    return LinearAlgebra.ldiv!(_dense_lu!(M), rhs)
end

function MultiHomogeneousStartSolutionsIterator(
        G::LinearProductStartSystem;
        cache_group_max::Int = 2048, cache_total_cap::Int = 200_000
    )
    n, k = size(G.D)
    m = Int[length(grp) for grp in G.groups]
    rem_pos = zeros(Int, n + 1, k)
    for i in n:-1:1, g in 1:k
        rem_pos[i, g] = rem_pos[i + 1, g] + (G.D[i, g] > 0 ? 1 : 0)
    end

    blocks = _MHAssignmentBlock[]
    offsets = Int[]
    total128 = Int128(0)
    cached_budget = Ref(cache_total_cap)
    assign = zeros(Int, n)
    counts = zeros(Int, k)

    function emit_block!()
        eqs_per_group = [Int[] for _ in 1:k]
        for i in 1:n
            push!(eqs_per_group[assign[i]], i)
        end
        group_sizes = Vector{Int}(undef, k)
        blk_prod128 = Int128(1)
        for g in 1:k
            pg128 = Int128(1)
            for eq in eqs_per_group[g]
                pg128 = Base.checked_mul(pg128, Int128(G.D[eq, g]))
                pg128 > Int128(typemax(Int)) && throw(
                    OverflowError(
                        "Multi-homogeneous group root count exceeds typemax(Int)"
                    )
                )
            end
            group_sizes[g] = Int(pg128)
            blk_prod128 = Base.checked_mul(blk_prod128, pg128)
        end
        new_tot = Base.checked_add(total128, blk_prod128)
        new_tot > Int128(typemax(Int)) && throw(
            OverflowError(
                "Multi-homogeneous Bézout bound exceeds typemax(Int)"
            )
        )

        cached = Vector{Union{Nothing, Vector{Vector{ComplexF64}}}}(nothing, k)
        for g in 1:k
            ng = group_sizes[g]
            if ng <= cache_group_max && ng <= cached_budget[]
                eqs_g = eqs_per_group[g]
                mg = m[g]
                sols_g = Vector{Vector{ComplexF64}}(undef, ng)
                M = Matrix{ComplexF64}(undef, mg, mg)
                rhs = Vector{ComplexF64}(undef, mg)
                for idx0 in 0:(ng - 1)
                    rem = idx0
                    @inbounds for r in 1:mg
                        eq = eqs_g[r]
                        dg = G.D[eq, g]
                        rem, l0 = fldmod(rem, dg)
                        l = l0 + 1
                        A = G.A_lin[eq, g]
                        for c in 1:mg
                            M[r, c] = A[l, c]
                        end
                        rhs[r] = G.b_lin[eq, g][l]
                    end
                    sols_g[idx0 + 1] = copy(LinearAlgebra.ldiv!(_dense_lu!(M), rhs))
                end
                cached[g] = sols_g
                cached_budget[] -= ng
            end
        end
        off = Int(total128)
        push!(blocks, _MHAssignmentBlock(eqs_per_group, group_sizes, off, cached))
        push!(offsets, off)
        return total128 = new_tot
    end

    function backtrack(i::Int)
        if i > n
            emit_block!()
            return
        end
        for g in 1:k
            G.D[i, g] > 0 || continue
            counts[g] < m[g] || continue
            counts[g] += 1
            ok = true
            @inbounds for h in 1:k
                if counts[h] + rem_pos[i + 1, h] < m[h]
                    ok = false
                    break
                end
            end
            if ok
                assign[i] = g
                backtrack(i + 1)
            end
            counts[g] -= 1
        end
        return
    end

    backtrack(1)
    return MultiHomogeneousStartSolutionsIterator(G, blocks, offsets, Int(total128))
end

Base.size(it::MultiHomogeneousStartSolutionsIterator) = (it.total,)
Base.length(it::MultiHomogeneousStartSolutionsIterator) = it.total
Base.IndexStyle(::Type{MultiHomogeneousStartSolutionsIterator}) = IndexLinear()

function Base.getindex(it::MultiHomogeneousStartSolutionsIterator, idx::Int)
    @boundscheck (1 <= idx <= it.total || throw(BoundsError(it, idx)))
    idx0 = idx - 1
    b_idx = searchsortedlast(it.block_offsets, idx0)
    blk = @inbounds it.blocks[b_idx]
    rem = idx0 - blk.cum_offset
    G = it.G
    k = length(G.groups)
    y = Vector{ComplexF64}(undef, G.n)
    @inbounds for g in 1:k
        ng = blk.group_sizes[g]
        rem, dg = fldmod(rem, ng)
        cg = blk.cached_sols[g]
        yg = cg !== nothing ? cg[dg + 1] : _solve_group_linear_tuple(G, g, blk.eqs_per_group[g], dg)
        grp = G.groups[g]
        for r in eachindex(grp)
            y[grp[r]] = yg[r]
        end
    end
    return y
end

# Efficient O(min(N, 2048) * n) scale computation (single pass over sampled start vectors)
function compute_scale!(s::Vector{Float64}, starts::MultiHomogeneousStartSolutionsIterator)
    k = length(starts)
    k == 0 && return s
    n = length(s)
    nsamp = min(k, 2048)
    step = k <= nsamp ? 1 : max(1, k ÷ nsamp)
    idxs = collect(1:step:k)
    length(idxs) > nsamp && resize!(idxs, nsamp)
    pts = Vector{Vector{ComplexF64}}(undef, length(idxs))
    for (p, idx) in enumerate(idxs)
        pts[p] = starts[idx]
    end
    return compute_scale!(s, pts)
end

##############################################################################
# 7. Public Helpers: `multihomogeneous_bezout_number` & `multihomogeneous_start_system`
##############################################################################

function multihomogeneous_bezout_number(
        D::AbstractMatrix{<:Integer},
        m::AbstractVector{<:Integer},
    )
    b = mbezout_dp(D, m)
    return b <= typemax(Int) ? Int(b) : BigInt(b)
end

"""
    multihomogeneous_bezout_number(F; variable_groups = nothing, target_parameters = nothing)

Return the multi-homogeneous Bézout bound for polynomial system `F`, honoring explicit
`variable_groups` (or `F.variable_groups`) if supplied, and otherwise running automatic
partition optimization ([`find_optimal_partition`](@ref)).
"""
function multihomogeneous_bezout_number(
        F::_StartSystemInput;
        variable_groups::Union{Nothing, AbstractVector} = nothing,
        target_parameters::Union{Nothing, AbstractVector} = nothing,
    )
    sys = _specialize_parameters(_unwrap_modelkit_system(F), target_parameters)
    ana = _check_polynomial_and_dims(sys)
    m_sys, n = size(sys)
    if m_sys > n
        S_sq = square_up(sys; mode = :matroid)
        sys = S_sq.squared.system
        ana = ModelKit.analyze_system(sys)
    end
    explicit_groups = _resolve_variable_groups(sys, variable_groups)
    supports = nothing
    sc = extract_polynomial_support(sys; max_terms = 50_000)
    if sc !== nothing
        _check_degree_zero(sc[1], sc[2]) === :inconsistent && return 0
        supports = sc[1]
    end
    if supports === nothing
        _check_degree_zero_analysis(sys, ana) === :inconsistent && return 0
    end
    if explicit_groups !== nothing
        D = supports !== nothing ? group_degree_matrix(supports, explicit_groups) :
            dag_group_degree_matrix(sys, explicit_groups)
        ms = Int[length(g) for g in explicit_groups]
        return multihomogeneous_bezout_number(D, ms)
    end
    _, b = supports !== nothing ? find_optimal_partition(supports) : find_optimal_partition(sys)
    return b <= typemax(Int) ? Int(b) : BigInt(b)
end

"""
    multihomogeneous_start_system(F; variable_groups = nothing, target_parameters = nothing,
        scaling = :none, seed = nothing) -> (MultiHomogeneousHomotopy, MultiHomogeneousStartSolutionsIterator)

Construct a multi-homogeneous linear-product start system, homotopy, and block-factorized
start solutions iterator for polynomial system `F`.
Defaults to `scaling = :none` so `H(x, 0) = 0` is directly in `F`'s original coordinates.
"""
function multihomogeneous_start_system(
        F::_StartSystemInput;
        variable_groups::Union{Nothing, AbstractVector} = nothing,
        target_parameters::Union{Nothing, AbstractVector} = nothing,
        scaling::Symbol = :none,
        seed::Union{Nothing, Integer} = nothing,
    )
    scaling in (:auto, :none) || throw(ArgumentError("scaling must be :auto or :none, got :$scaling"))
    sys = _specialize_parameters(_unwrap_modelkit_system(F), target_parameters)
    ana = _check_polynomial_and_dims(sys)
    m_sys, n = size(sys)
    m_sys == n || throw(
        ArgumentError(
            "multihomogeneous_start_system requires a square system (got $m_sys × $n); use `solve` or `square_up` first."
        )
    )
    explicit_groups = _resolve_variable_groups(sys, variable_groups)
    supports = nothing
    coeffs = nothing
    sc_ext = extract_polynomial_support(sys; max_terms = 50_000)
    if sc_ext !== nothing
        supports, coeffs = sc_ext
        _check_degree_zero(supports, coeffs) === :inconsistent &&
            throw(ArgumentError("System contains an inconsistent degree-0 equation (0 solutions)."))
    end
    if supports === nothing
        _check_degree_zero_analysis(sys, ana) === :inconsistent &&
            throw(ArgumentError("System contains an inconsistent degree-0 equation (0 solutions)."))
    end

    groups = if explicit_groups !== nothing
        explicit_groups
    elseif supports !== nothing
        first(find_optimal_partition(supports))
    else
        first(find_optimal_partition(sys))
    end
    D = supports !== nothing ? group_degree_matrix(supports, groups) :
        dag_group_degree_matrix(sys, groups)

    sys_sc = if scaling === :auto && supports !== nothing
        sc_obj, sc_cfs = compute_torus_scaling(supports, coeffs)
        build_scaled_system(sys, sc_obj; supports, scaled_coeffs = sc_cfs)
    else
        sys
    end
    F_sc = ModelKit.InterpretedSystem(sys_sc)
    rng = seed === nothing ? Random.Xoshiro(0x4d48535441525401) : Random.Xoshiro(UInt64(hash(seed)))
    G = LinearProductStartSystem(groups, D; rng)
    H = MultiHomogeneousHomotopy(F_sc, G)
    starts = MultiHomogeneousStartSolutionsIterator(G)
    return H, starts
end
