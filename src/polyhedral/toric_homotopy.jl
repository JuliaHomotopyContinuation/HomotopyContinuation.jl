# WP-SS4 (Part 2): Stage-1 ToricHomotopy with Deduplicated Monomials & Cross-Cell SIMD.

##############################################################################
# 5. Stage-1 `ToricHomotopy` (Deduplicated Table + Cross-Cell SIMD)
##############################################################################

mutable struct _ToricScratch{T}
    const pow_tbl::Matrix{T}   # max_pow_tbl × n
    const m_val::Vector{T}     # n_uniq
    const m_dval::Vector{T}    # length(monom_var)
    const pref::Vector{T}      # n + 1
    const pjet::Array{T, 3}     # 4 × max_pow_tbl × n
    const m_jet::Matrix{T}     # 4 × n_uniq
    const w_jet::Matrix{T}     # 4 × M_tot (used for SIMD prepacked lane weights)
end

function _ToricScratch(::Type{T}, tbl::_UniqueMonomialTable) where {T}
    mp = max(1, tbl.max_pow_tbl)
    z = zero(T)
    return _ToricScratch{T}(
        fill(z, mp, tbl.n),
        fill(z, tbl.n_uniq),
        fill(z, max(1, length(tbl.monom_var))),
        fill(z, tbl.n + 1),
        fill(z, 4, mp, tbl.n),
        fill(z, 4, tbl.n_uniq),
        fill(z, 4, max(1, tbl.M_tot)),
    )
end

"""
    ToricHomotopy <: AbstractHomotopy

Stage-1 polyhedral toric homotopy over all fine mixed cells with:
- deduplicated unique-monomial power table (`y_j = 0` safe prefix-suffix),
- exact `Rational{Int128}` per-cell minimum-gap normalized exponents (`min m̂ == 1.0`),
- minimax Möbius time warper `τ_C(s) = ρ_C s / (1 + (ρ_C - 1) s)`,
- cross-cell SIMD batching (`cell_of_path[slot.path_idx]`),
- full `ComplexDF64` and `ComplexQD` precision ladder support.
"""
mutable struct ToricHomotopy <: AbstractHomotopy
    table::_UniqueMonomialTable
    cell_c_hat::Matrix{ComplexF64} # M_tot × n_cells (per-cell binary-gauged coefficients)
    cell_m_hat::Matrix{Float64}    # M_tot × n_cells
    cell_ρ::Vector{Float64}        # n_cells
    cell_e::Matrix{Int}            # n × n_cells (per-cell exact power-of-2 gauge exponents)
    has_cell_gauge::Bool
    cell_of_path::Vector{Int32}    # MV
    active_cell::Base.RefValue{Int32}
    F_generic::ModelKit.InterpretedSystem
    F_target_scaled::Union{Nothing, ModelKit.InterpretedSystem}
    scratch_f64::_ToricScratch{ComplexF64}
    batch::Union{Nothing, HomotopyBatch{_ToricScratch}}
end

Base.size(H::ToricHomotopy) = (H.table.n, H.table.n)
function worker_homotopy(H::ToricHomotopy)
    return ToricHomotopy(
        H.table, H.cell_c_hat, H.cell_m_hat, H.cell_ρ, H.cell_e, H.has_cell_gauge,
        H.cell_of_path,
        Ref(H.active_cell[]),
        worker_system(H.F_generic),
        H.F_target_scaled === nothing ? nothing : worker_system(H.F_target_scaled),
        _ToricScratch(ComplexF64, H.table),
        nothing,
    )
end
can_reverse(::ToricHomotopy) = false
@inline has_chord_kernel(::Type{ToricHomotopy}) = false
@inline static_linear_t(::Type{ToricHomotopy}) = Val(false)
@inline static_reuse_eval(::Type{ToricHomotopy}) = Val(true)
@inline static_has_eval_res(::Type{ToricHomotopy}) = Val(true)
@inline segment_type_hint(::Type{ToricHomotopy}) = ChordSegment
@inline has_reuse_homotopy_eval(::ToricHomotopy) = true
supports_complex_detours(::ToricHomotopy) = true
@inline supports_extended_precision(::ToricHomotopy) = true
homotopy_is_linear_t(::ToricHomotopy) = false
homotopy_param_dim(::ToricHomotopy) = 0
homotopy_lu(H::ToricHomotopy, n::Integer) = solver_lu(H.F_generic, n)
homotopy_lu(H::ToricHomotopy, m::Integer, n::Integer) = solver_lu(H.F_generic, m, n)
target_system_and_params(H::ToricHomotopy) = (H.F_generic, nothing)
slice_system_and_params(H::ToricHomotopy, r_e::Real) =
    r_e == 0 ? (H.F_generic, nothing) : (HomotopySliceSystem(H, Float64(r_e)), nothing)
chart_source_system(::ToricHomotopy) = nothing

@inline function set_active_start!(H::ToricHomotopy, x₀::ToricStartPoint)
    H.active_cell[] = x₀.cell_id
    return nothing
end

@inline function set_active_path!(H::ToricHomotopy, pid::Int)
    if 1 <= pid <= length(H.cell_of_path)
        @inbounds H.active_cell[] = H.cell_of_path[pid]
    end
    return nothing
end

make_segment(::ToricHomotopy) = make_chord_segment()

@inline function _toric_s0_s1(::Type{E}, S::ChordSegment, at) where {E}
    _, omc, dc = chord_c_omc_dc(E, S, at)
    return (omc, -dc)
end

make_extended_aux(::Type{E}, H::ToricHomotopy) where {E} = _ToricScratch(E, H.table)

# Evaluate unique monomial values (and partials if `need_jac`) into `sc` (zero allocations)
function _eval_unique_monomials!(
        sc::_ToricScratch{T},
        tbl::_UniqueMonomialTable,
        y::AbstractVector{T},
        need_jac::Bool,
    ) where {T}
    n = tbl.n
    pow_tbl = sc.pow_tbl
    max_deg = tbl.max_deg_var
    mp = tbl.max_pow_tbl
    @inbounds for j in 1:n
        dj = min(Int(max_deg[j]), mp)
        dj == 0 && continue
        yj = y[j]
        pow_tbl[1, j] = yj
        p = yj
        for e in 2:dj
            p = p * yj
            pow_tbl[e, j] = p
        end
    end

    mptr = tbl.monom_ptr
    mvar = tbl.monom_var
    mexp = tbl.monom_exp
    m_val = sc.m_val
    m_dval = sc.m_dval
    pref = sc.pref

    @inbounds for u in 1:tbl.n_uniq
        s0 = Int(mptr[u])
        s1 = Int(mptr[u + 1]) - 1
        na = s1 - s0 + 1
        if na == 0
            m_val[u] = one(T)
        elseif na == 1
            j = Int(mvar[s0])
            e = Int(mexp[s0])
            p_em1 = e == 1 ? one(T) : (e - 1 <= mp ? pow_tbl[e - 1, j] : td_pow(y[j], e - 1))
            m_val[u] = e <= mp ? pow_tbl[e, j] : p_em1 * y[j]
            need_jac && (m_dval[s0] = e * p_em1)
        else
            pref[1] = one(T)
            for q in 1:na
                slot = s0 + q - 1
                j = Int(mvar[slot])
                e = Int(mexp[slot])
                pq = e <= mp ? pow_tbl[e, j] : td_pow(y[j], e)
                pref[q + 1] = pref[q] * pq
            end
            m_val[u] = pref[na + 1]
            if need_jac
                suff = one(T)
                for q in na:-1:1
                    slot = s0 + q - 1
                    j = Int(mvar[slot])
                    e = Int(mexp[slot])
                    p_em1 = e == 1 ? one(T) : (e - 1 <= mp ? pow_tbl[e - 1, j] : td_pow(y[j], e - 1))
                    m_dval[slot] = (pref[q] * suff) * (e * p_em1)
                    pq = e <= mp ? pow_tbl[e, j] : p_em1 * y[j]
                    suff = suff * pq
                end
            end
        end
    end
    return nothing
end

function _eval_toric_scalar!(
        u::AbstractVector{T},
        U::Union{Nothing, AbstractMatrix{T}},
        H::ToricHomotopy,
        sc::_ToricScratch{T},
        y::AbstractVector{T},
        s0::T,
    ) where {T}
    tbl = H.table
    cid = Int(H.active_cell[])
    need_jac = U !== nothing
    _eval_unique_monomials!(sc, tbl, y, need_jac)
    need_jac && fill!(U, zero(T))

    τ0, _, _, _ = _mobius_jet(s0, one(T), H.cell_ρ[cid])
    at_zero, is_pos_real, log_τ0_r, log_τ0_c = _toric_hoist_log(τ0)
    c_hat = H.cell_c_hat
    m_hat = H.cell_m_hat
    eq_ptr = tbl.eq_ptr
    t_mon = tbl.term_monom
    m_val = sc.m_val
    m_dval = sc.m_dval
    mptr = tbl.monom_ptr
    mvar = tbl.monom_var

    @inbounds for i in 1:tbl.n
        acc = zero(T)
        t_lo = Int(eq_ptr[i])
        t_hi = Int(eq_ptr[i + 1]) - 1
        for t in t_lo:t_hi
            μ = m_hat[t, cid]
            w = convert(T, c_hat[t, cid]) * _toric_cpow_hoisted(τ0, μ, at_zero, is_pos_real, log_τ0_r, log_τ0_c)
            iszero(w) && continue
            uid = Int(t_mon[t])
            acc = acc + w * m_val[uid]
            if need_jac
                s_lo = Int(mptr[uid])
                s_hi = Int(mptr[uid + 1]) - 1
                for slot in s_lo:s_hi
                    j = Int(mvar[slot])
                    U[i, j] = U[i, j] + w * m_dval[slot]
                end
            end
        end
        u[i] = acc
    end
    return nothing
end

# Compute deduplicated unique-monomial truncated jets `sc.m_jet[1:(K+1), u]` from `tx_mat`
function _taylor_unique_monomials!(
        sc::_ToricScratch{T},
        ::Val{K},
        tbl::_UniqueMonomialTable,
        tx_mat::AbstractMatrix{T},
    ) where {K, T}
    n = tbl.n
    mp = tbl.max_pow_tbl
    max_deg = tbl.max_deg_var
    pjet = sc.pjet
    m_jet = sc.m_jet
    zT = zero(T)

    if K == 1
        # At K = 1, only x_0 is nonzero (x_1 = 0), so m_jet[1, u] = y^{a_u} and m_jet[2, u] = 0!
        pow_tbl = sc.pow_tbl
        @inbounds for j in 1:n
            dj = min(Int(max_deg[j]), mp)
            dj == 0 && continue
            yj = tx_mat[1, j]
            pow_tbl[1, j] = yj
            p = yj
            for e in 2:dj
                p = p * yj
                pow_tbl[e, j] = p
            end
        end
        mptr = tbl.monom_ptr
        mvar = tbl.monom_var
        mexp = tbl.monom_exp
        @inbounds for u in 1:tbl.n_uniq
            s0 = Int(mptr[u])
            s1 = Int(mptr[u + 1]) - 1
            v = one(T)
            for slot in s0:s1
                j = Int(mvar[slot])
                e = Int(mexp[slot])
                pq = e <= mp ? pow_tbl[e, j] : td_pow(tx_mat[1, j], e)
                v = v * pq
            end
            m_jet[1, u] = v
            m_jet[2, u] = zT
        end
        return nothing
    end

    # Precompute 1D variable power jets (y_j(s))^e mod s^(K+1) for e = 1..min(max_deg[j], mp)
    @inbounds for j in 1:n
        dj = min(Int(max_deg[j]), mp)
        dj == 0 && continue
        x0 = tx_mat[1, j]
        x1 = tx_mat[2, j]
        x2 = K >= 3 ? tx_mat[3, j] : zT
        pjet[1, 1, j] = x0
        pjet[2, 1, j] = x1
        pjet[3, 1, j] = x2
        pjet[4, 1, j] = zT
        q0, q1, q2, q3 = x0, x1, x2, zT
        if K == 2
            for e in 2:dj
                nq2 = q2 * x0 + q1 * x1
                nq1 = q1 * x0 + q0 * x1
                nq0 = q0 * x0
                q0, q1, q2 = nq0, nq1, nq2
                pjet[1, e, j] = q0
                pjet[2, e, j] = q1
                pjet[3, e, j] = q2
            end
        else # K == 3
            for e in 2:dj
                nq3 = q3 * x0 + q2 * x1 + q1 * x2
                nq2 = q2 * x0 + q1 * x1 + q0 * x2
                nq1 = q1 * x0 + q0 * x1
                nq0 = q0 * x0
                q0, q1, q2, q3 = nq0, nq1, nq2, nq3
                pjet[1, e, j] = q0
                pjet[2, e, j] = q1
                pjet[3, e, j] = q2
                pjet[4, e, j] = q3
            end
        end
    end

    # Multiply active variable power jets into each unique monomial jet
    mptr = tbl.monom_ptr
    mvar = tbl.monom_var
    mexp = tbl.monom_exp
    @inbounds for u in 1:tbl.n_uniq
        s0 = Int(mptr[u])
        s1 = Int(mptr[u + 1]) - 1
        p0 = one(T); p1 = zT; p2 = zT; p3 = zT
        if K == 2
            for slot in s0:s1
                j = Int(mvar[slot])
                e = Int(mexp[slot])
                if e <= mp
                    v0 = pjet[1, e, j]; v1 = pjet[2, e, j]; v2 = pjet[3, e, j]
                else
                    v0, v1, v2, _ = td_pow_jet(tx_mat[1, j], tx_mat[2, j], zT, e, Val(2))
                end
                np2 = p2 * v0 + p1 * v1 + p0 * v2
                np1 = p1 * v0 + p0 * v1
                np0 = p0 * v0
                p0, p1, p2 = np0, np1, np2
            end
            m_jet[1, u] = p0; m_jet[2, u] = p1; m_jet[3, u] = p2
        else # K == 3
            for slot in s0:s1
                j = Int(mvar[slot])
                e = Int(mexp[slot])
                if e <= mp
                    v0 = pjet[1, e, j]; v1 = pjet[2, e, j]; v2 = pjet[3, e, j]; v3 = pjet[4, e, j]
                else
                    v0, v1, v2, v3 = td_pow_jet(tx_mat[1, j], tx_mat[2, j], tx_mat[3, j], e, Val(3))
                end
                np3 = p3 * v0 + p2 * v1 + p1 * v2 + p0 * v3
                np2 = p2 * v0 + p1 * v1 + p0 * v2
                np1 = p1 * v0 + p0 * v1
                np0 = p0 * v0
                p0, p1, p2, p3 = np0, np1, np2, np3
            end
            m_jet[1, u] = p0; m_jet[2, u] = p1; m_jet[3, u] = p2; m_jet[4, u] = p3
        end
    end
    return nothing
end

function _taylor_toric_scalar!(
        u::AbstractVector{T},
        ::Val{K},
        H::ToricHomotopy,
        sc::_ToricScratch{T},
        tx_mat::AbstractMatrix{T},
        s0::T,
        s1::T,
    ) where {K, T}
    tbl = H.table
    cid = Int(H.active_cell[])
    _taylor_unique_monomials!(sc, Val(K), tbl, tx_mat)
    τ0, τ1, τ2, τ3 = _mobius_jet(s0, s1, H.cell_ρ[cid])
    at_zero, is_pos_real, log_τ0_r, log_τ0_c = _toric_hoist_log(τ0)
    inv_τ0 = at_zero ? zero(T) : inv(τ0)
    u1 = τ1 * inv_τ0
    u2 = τ2 * inv_τ0
    u3 = τ3 * inv_τ0

    c_hat = H.cell_c_hat
    m_hat = H.cell_m_hat
    eq_ptr = tbl.eq_ptr
    t_mon = tbl.term_monom
    m_jet = sc.m_jet

    @inbounds for i in 1:tbl.n
        acc = zero(T)
        t_lo = Int(eq_ptr[i])
        t_hi = Int(eq_ptr[i + 1]) - 1
        for t in t_lo:t_hi
            μ = m_hat[t, cid]
            w0, w1, w2, w3 = _toric_weight_jet(
                convert(T, c_hat[t, cid]), μ, τ0, τ1, τ2, τ3,
                at_zero, is_pos_real, log_τ0_r, log_τ0_c, u1, u2, u3
            )
            uid = Int(t_mon[t])
            if K == 1
                acc = acc + w1 * m_jet[1, uid]
            elseif K == 2
                acc = acc + (w0 * m_jet[3, uid] + w1 * m_jet[2, uid] + w2 * m_jet[1, uid])
            else
                acc = acc + (
                    w0 * m_jet[4, uid] + w1 * m_jet[3, uid] +
                        w2 * m_jet[2, uid] + w3 * m_jet[1, uid]
                )
            end
        end
        u[i] = acc
    end
    return nothing
end

function homotopy_eval_and_jac!(
        u::Vector{ComplexF64}, U::Matrix{ComplexF64},
        H::ToricHomotopy, S::ChordSegment, x::AbstractVector, at, ::Nothing = nothing
    )
    set_remaining!(S, H, at)
    _eval_toric_scalar!(u, U, H, H.scratch_f64, x, S.omc)
    return nothing
end

function homotopy_eval!(
        u::Vector{ComplexF64}, H::ToricHomotopy, S::ChordSegment,
        x::AbstractVector, at, ::Nothing = nothing; reuse_at::Bool = false
    )
    reuse_at || set_remaining!(S, H, at)
    _eval_toric_scalar!(u, nothing, H, H.scratch_f64, x, S.omc)
    return nothing
end

function homotopy_eval!(
        u::Vector{ComplexDF64}, H::ToricHomotopy, S::ChordSegment,
        x::Vector{ComplexDF64}, at, B::DDResidualBuf; reuse_at::Bool = false
    )
    s0, _ = _toric_s0_s1(ComplexDF64, S, at)
    _eval_toric_scalar!(u, nothing, H, B.aux::_ToricScratch{ComplexDF64}, x, s0)
    return nothing
end

function homotopy_eval_and_jac!(
        u::Vector{E}, U::Matrix{E}, H::ToricHomotopy,
        S::ChordSegment, x::Vector{E}, at, B::Extended{E}
    ) where {E}
    s0, _ = _toric_s0_s1(E, S, at)
    _eval_toric_scalar!(u, U, H, B.aux::_ToricScratch{E}, x, s0)
    return nothing
end

function homotopy_eval!(
        u::Vector{E}, H::ToricHomotopy, S::ChordSegment,
        x::Vector{E}, at, B::Extended{E}; reuse_at::Bool = false
    ) where {E}
    s0, _ = _toric_s0_s1(E, S, at)
    _eval_toric_scalar!(u, nothing, H, B.aux::_ToricScratch{E}, x, s0)
    return nothing
end

homotopy_prepare_taylor!(H::ToricHomotopy, S::ChordSegment, at, ::Nothing) =
    (set_remaining!(S, H, at); nothing)
homotopy_prepare_taylor!(::ToricHomotopy, ::ChordSegment, at, ::Extended) = nothing

function homotopy_taylor!(
        u::Vector{ComplexF64}, ::Val{K}, H::ToricHomotopy,
        S::ChordSegment, tx, at, ::Nothing, ::Bool
    ) where {K}
    _taylor_toric_scalar!(u, Val(K), H, H.scratch_f64, tx.data, S.omc, -S.dc)
    return nothing
end
@inline homotopy_taylor!(
    u::Vector{ComplexF64}, V::Val{K}, H::ToricHomotopy,
    S::ChordSegment, tx, at, ::Nothing; incremental::Bool = false
) where {K} = homotopy_taylor!(u, V, H, S, tx, at, nothing, incremental)

function homotopy_taylor!(
        u::Vector{E}, ::Val{K}, H::ToricHomotopy,
        S::ChordSegment, tx, at, B::Extended{E}, ::Bool
    ) where {K, E}
    s0, s1 = _toric_s0_s1(E, S, at)
    _taylor_toric_scalar!(u, Val(K), H, B.aux::_ToricScratch{E}, tx.data, s0, s1)
    return nothing
end
@inline homotopy_taylor!(
    u::Vector{E}, V::Val{K}, H::ToricHomotopy,
    S::ChordSegment, tx, at, B::Extended{E}; incremental::Bool = false
) where {K, E} = homotopy_taylor!(u, V, H, S, tx, at, B, incremental)

# Cross-Cell SIMD Batch Tracking for `ToricHomotopy`!
function can_batch_track(H::ToricHomotopy, options::TrackerOptions)
    F_int = batch_eval_system(H.F_generic)
    F_int === nothing && return false
    options.residual === :double_double && return false
    options.predictor_order == 3 || return false
    n = H.table.n
    return n >= 1 && (n <= BATCH_MAX_DENSE_N || schur_layout(F_int) !== nothing)
end

batch_eval_target(H::ToricHomotopy) = batch_eval_system(H.F_generic)
batch_scaling(::ToricHomotopy) = nothing

function init_batch_homotopy!(W::BatchWorkspace, H::ToricHomotopy)
    return init_batch_work!(W, H, _ToricScratch) do T
        _ToricScratch(T, H.table)
    end
end

set_batch_chord!(::BatchWorkspace, ::ToricHomotopy, ::Float64, ::Float64, ::Bool) = nothing

function pack_batch_homotopy!(
        W::BatchWorkspace, H::ToricHomotopy,
        ca::Float64, cb::Float64, is_chord::Bool, for_taylor::Bool
    )
    sc = batch_work(W, H)
    tbl = H.table
    M_tot = tbl.M_tot
    c_hat = H.cell_c_hat
    m_hat = H.cell_m_hat
    cell_ρ = H.cell_ρ
    cell_of_path = H.cell_of_path
    slots = W.slots
    batch_ids = W.batch_ids
    r_buf = W.r_buf
    d = ca - cb
    s1_f = is_chord ? d : 1.0
    s1_c = ComplexF64(s1_f, 0.0)
    om_cb = 1.0 - cb
    raw_w = reinterpret(reshape, Float64, sc.w_jet) # (2N, 4, M_tot)

    n_slots = length(slots)
    n_paths = length(cell_of_path)
    @inbounds for w in 1:batch_lanes(W)
        wi = batch_lanes(W) + w
        sid = batch_ids[w]
        pid = (1 <= sid <= n_slots) ? slots[sid].path_idx : 0
        cid = (1 <= pid <= n_paths) ? Int(cell_of_path[pid]) : 1
        s0_f = is_chord ? (om_cb - r_buf[w] * d) : (1.0 - r_buf[w])
        s0_c = ComplexF64(s0_f, 0.0)
        τ0, τ1, τ2, τ3 = _mobius_jet(s0_c, s1_c, cell_ρ[cid])
        at_zero, is_pos_real, log_τ0_r, log_τ0_c = _toric_hoist_log(τ0)
        if !for_taylor
            for t in 1:M_tot
                μ = m_hat[t, cid]
                wt = c_hat[t, cid] * _toric_cpow_hoisted(τ0, μ, at_zero, is_pos_real, log_τ0_r, log_τ0_c)
                raw_w[w, 1, t] = real(wt)
                raw_w[wi, 1, t] = imag(wt)
            end
        else
            inv_τ0 = at_zero ? zero(ComplexF64) : inv(τ0)
            u1 = τ1 * inv_τ0
            u2 = τ2 * inv_τ0
            u3 = τ3 * inv_τ0
            for t in 1:M_tot
                μ = m_hat[t, cid]
                w0, w1, w2, w3 = _toric_weight_jet(
                    c_hat[t, cid], μ, τ0, τ1, τ2, τ3,
                    at_zero, is_pos_real, log_τ0_r, log_τ0_c, u1, u2, u3
                )
                raw_w[w, 1, t] = real(w0); raw_w[wi, 1, t] = imag(w0)
                raw_w[w, 2, t] = real(w1); raw_w[wi, 2, t] = imag(w1)
                raw_w[w, 3, t] = real(w2); raw_w[wi, 3, t] = imag(w2)
                raw_w[w, 4, t] = real(w3); raw_w[wi, 4, t] = imag(w3)
            end
        end
    end
    return nothing
end

function batch_eval_and_jac!(W::BatchWorkspace, H::ToricHomotopy)
    sc = batch_work(W, H)
    tbl = H.table
    _eval_unique_monomials!(sc, tbl, W.x8, true)
    u8, U8 = W.u8, W.U8
    fill!(U8, zero(eltype(W.x8)))
    eq_ptr = tbl.eq_ptr
    t_mon = tbl.term_monom
    m_val = sc.m_val
    m_dval = sc.m_dval
    mptr = tbl.monom_ptr
    mvar = tbl.monom_var
    w_jet = sc.w_jet

    @inbounds for i in 1:tbl.n
        acc = zero(eltype(W.x8))
        t_lo = Int(eq_ptr[i])
        t_hi = Int(eq_ptr[i + 1]) - 1
        for t in t_lo:t_hi
            wt = w_jet[1, t]
            uid = Int(t_mon[t])
            acc = acc + wt * m_val[uid]
            s_lo = Int(mptr[uid])
            s_hi = Int(mptr[uid + 1]) - 1
            for slot in s_lo:s_hi
                j = Int(mvar[slot])
                U8[i, j] = U8[i, j] + wt * m_dval[slot]
            end
        end
        u8[i] = acc
    end
    return nothing
end

@inline batch_taylor!(
    W::BatchWorkspace, H::ToricHomotopy, V::Val{K}, tx; incremental::Bool = false
) where {K} = batch_taylor!(W, H, V, tx, incremental)

function batch_taylor!(
        W::BatchWorkspace, H::ToricHomotopy, ::Val{K}, tx, ::Bool
    ) where {K}
    sc = batch_work(W, H)
    tbl = H.table
    _taylor_unique_monomials!(sc, Val(K), tbl, tx.data)
    u8 = W.u8
    eq_ptr = tbl.eq_ptr
    t_mon = tbl.term_monom
    m_jet = sc.m_jet
    w_jet = sc.w_jet

    @inbounds for i in 1:tbl.n
        acc = zero(eltype(W.x8))
        t_lo = Int(eq_ptr[i])
        t_hi = Int(eq_ptr[i + 1]) - 1
        for t in t_lo:t_hi
            uid = Int(t_mon[t])
            if K == 1
                acc = acc + w_jet[2, t] * m_jet[1, uid]
            elseif K == 2
                acc = acc + (
                    w_jet[1, t] * m_jet[3, uid] +
                        w_jet[2, t] * m_jet[2, uid] + w_jet[3, t] * m_jet[1, uid]
                )
            else
                acc = acc + (
                    w_jet[1, t] * m_jet[4, uid] + w_jet[2, t] * m_jet[3, uid] +
                        w_jet[3, t] * m_jet[2, uid] + w_jet[4, t] * m_jet[1, uid]
                )
            end
        end
        u8[i] = acc
    end
    return nothing
end
