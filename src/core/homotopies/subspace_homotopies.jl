export ExtrinsicSubspaceHomotopy, IntrinsicSubspaceHomotopy,
    IntrinsicSubspaceProjectiveHomotopy, linear_subspace_homotopy

##########################################################################
## Stiefel–Grassmannian Geodesic Linear-Subspace Homotopies (WP-OD4)
##
## All three homotopies follow the remaining-time convention c ∈ [1 → 0]:
##   c = 1 : start subspace V  (where `starts` live)
##   c = 0 : target subspace W (where endpoints & endgames live)
##
## Features:
## - `atan`-stabilized Grassmannian geodesic γ(c) = Q_cos cos(c Θ) + Q sin(c Θ)
##   oriented from W (c = 0) to V (c = 1), giving zero target cancellation.
## - True complex discriminant avoidance on real subspace pairs via per-column
##   unitary twist U_γ ∈ U(p) (p ≥ 2) or holomorphic arc z(c) = c + i α c(1-c) (p = 1).
## - Exact order-3 Taylor jets through γ(c(t + s)) in Float64, ComplexDF64,
##   ComplexQD, and SIMD batches of two, four or eight paths.
## - Zero-recompilation `retarget_subspaces!(H, V_new, W_new)` preserving cached
##   parameterized target systems (`CertifyCache`, `DuplicateCache`, `Solver`).
##########################################################################

abstract type AbstractSubspaceHomotopy <: AbstractHomotopy end

@inline _sincos_val(z::Float64) = sincos(z)
@inline function _sincos_val(z::ComplexF64)
    if imag(z) == 0.0
        s, c = sincos(real(z))
        return (ComplexF64(s), ComplexF64(c))
    end
    return sincos(z)
end
@inline _sincos_val(z::ComplexDF64) = ModelKit.op_sincos(z)
@inline _sincos_val(z::ComplexQD) = ModelKit.op_sincos(z)

# Map remaining-time (c, dc) through optional 1D complex arc z(c) = c + i α c(1 - c)
# (used only on real 1D/codim-1 subspace pairs where a 1×1 unitary twist is a global scalar).
@inline function _arc_jet(c::T, dc::T, α::Float64) where {T}
    α == 0.0 && return (c, dc, zero(T))
    ia = T(zero(real(T)), convert(real(T), α))
    z0 = c + ia * c * (one(T) - c)
    z1 = dc * (one(T) + ia * (one(T) - (c + c)))
    z2 = -ia * (dc * dc)
    return (z0, z1, z2)
end

# Closer-end affine interpolation `a0 + z * (a1 - a0)` with full relative precision near both ends.
@inline function _interp_endpoints(a0::T, a1::T, z::T) where {T}
    zf = ComplexF64(z)
    return abs2(zf - 1.0) < abs2(zf) ? (a1 + (z - one(T)) * (a1 - a0)) : (a0 + z * (a1 - a0))
end

# Normalize input system F + optional fixed parameters `p` into `(InterpretedSystem, p_vec)`.
function _prepare_subspace_base(F_in, p)
    F = F_in isa ModelKit.System ? ModelKit.InterpretedSystem(F_in) :
        F_in isa ModelKit.InterpretedSystem ? F_in :
        throw(ArgumentError("expected System or InterpretedSystem, got $(typeof(F_in))"))
    np = ModelKit.nparameters(F)
    if np == 0
        p === nothing || isempty(p) ||
            throw(ArgumentError("system has no parameters, but parameters were provided"))
        return (F, nothing)
    end
    p === nothing && throw(ArgumentError("system has $np parameters; pass fixed `p = ...`"))
    pv = Vector{ComplexF64}(p)
    length(pv) == np || throw(DimensionMismatch("expected $np parameters, got $(length(pv))"))
    return (F, pv)
end

function _fixed_param_defs(sys::ModelKit.System, p_fixed::Union{Nothing, Vector{ComplexF64}})
    new_defs = Pair{ModelKit.Variable, ModelKit.Expression}[]
    if p_fixed !== nothing
        for j in eachindex(p_fixed)
            push!(new_defs, sys.parameters[j] => ModelKit.Expression(p_fixed[j]))
        end
    end
    append!(new_defs, sys.defs)
    return new_defs
end

# Unified per-precision workspace shared across F64, DD/QD Extended, and SIMD
# for all three subspace homotopies (Extrinsic, Intrinsic, Projective).
# Give the buffer a stable address. An immutable value in the width cache
# otherwise allocates a copy of the field references on each pack.
mutable struct _SubspaceWork{T}
    const G0::Matrix{T}
    const G1::Matrix{T}
    const G2::Matrix{T}
    const G3::Matrix{T}
    const v0::Vector{T}
    const v1::Vector{T}
    const v2::Vector{T}
    const x_amb::Vector{T}
    const uF::Vector{T}
    const UF::Matrix{T}
    const tx_amb::ModelKit.TaylorVector{4, T}
    const p::Union{Nothing, Vector{T}}
end

function _SubspaceWork(
        ::Type{T}, g_rows::Int, g_cols::Int, v_len::Int,
        x_len::Int, uF_len::Int, UF_rows::Int, UF_cols::Int, tx_len::Int,
        p_vec::Union{Nothing, Vector{T}}
    ) where {T}
    z = zero(T)
    return _SubspaceWork{T}(
        fill(z, g_rows, g_cols), fill(z, g_rows, g_cols),
        fill(z, g_rows, g_cols), fill(z, g_rows, g_cols),
        fill(z, v_len), fill(z, v_len), fill(z, v_len),
        fill(z, x_len), fill(z, uF_len), fill(z, UF_rows, UF_cols),
        ModelKit.TaylorVector{4}(T, tx_len), p_vec,
    )
end

mutable struct _SubspaceExtAux{E}
    version::Int
    M_cos::Matrix{E}
    M_sin::Matrix{E}
    Θ::Vector{E}
    off0::Vector{E}
    off1::Vector{E}
    work::_SubspaceWork{E}
end

# Shared geodesic trigonometric jet coefficients and row/column evaluators.
@inline function _geodesic_trig_coeffs(z0::T, z1::T, z2::T, θ) where {T}
    s, c = _sincos_val(z0 * θ)
    w1 = z1 * θ
    w2 = z2 * θ
    w1_2 = w1 * w1
    half = convert(real(T), 0.5)
    inv6 = one(real(T)) / convert(real(T), 6)
    return (s, c, w1, w2, -(half * w1_2), -(w1 * w2), -(inv6 * w1_2 * w1))
end

function _eval_geodesic!(
        G0::Matrix{T}, M_cos::Matrix{T}, M_sin::Matrix{T},
        Θ, z0::T, ::Val{row_wise}
    ) where {T, row_wise}
    nrow, ncol = size(G0)
    if row_wise
        @inbounds for i in 1:nrow
            si, ci = _sincos_val(z0 * Θ[i])
            for j in 1:ncol
                G0[i, j] = M_cos[i, j] * ci + M_sin[i, j] * si
            end
        end
    else
        @inbounds for j in 1:ncol
            sj, cj = _sincos_val(z0 * Θ[j])
            for i in 1:nrow
                G0[i, j] = M_cos[i, j] * cj + M_sin[i, j] * sj
            end
        end
    end
    return nothing
end

function _eval_geodesic_taylor!(
        G0::Matrix{T}, G1::Matrix{T}, G2::Matrix{T}, G3::Matrix{T},
        M_cos::Matrix{T}, M_sin::Matrix{T}, Θ, z0::T, z1::T, z2::T,
        ::Val{row_wise}
    ) where {T, row_wise}
    nrow, ncol = size(G0)
    if row_wise
        @inbounds for i in 1:nrow
            si, ci, w1, w2, c_g0_2, c_g0_3, c_gp_3 = _geodesic_trig_coeffs(z0, z1, z2, Θ[i])
            for j in 1:ncol
                mc = M_cos[i, j]; ms = M_sin[i, j]
                g0 = mc * ci + ms * si
                gp = ms * ci - mc * si
                G0[i, j] = g0
                G1[i, j] = w1 * gp
                G2[i, j] = w2 * gp + c_g0_2 * g0
                G3[i, j] = c_g0_3 * g0 + c_gp_3 * gp
            end
        end
    else
        @inbounds for j in 1:ncol
            sj, cj, w1, w2, c_g0_2, c_g0_3, c_gp_3 = _geodesic_trig_coeffs(z0, z1, z2, Θ[j])
            for i in 1:nrow
                mc = M_cos[i, j]; ms = M_sin[i, j]
                g0 = mc * cj + ms * sj
                gp = ms * cj - mc * sj
                G0[i, j] = g0
                G1[i, j] = w1 * gp
                G2[i, j] = w2 * gp + c_g0_2 * g0
                G3[i, j] = c_g0_3 * g0 + c_gp_3 * gp
            end
        end
    end
    return nothing
end

function _eval_offset!(v0::Vector{T}, off0::Vector{T}, off1::Vector{T}, z0::T) where {T}
    @inbounds for i in eachindex(v0)
        v0[i] = _interp_endpoints(off0[i], off1[i], z0)
    end
    return nothing
end

function _eval_offset_taylor!(
        v0::Vector{T}, v1::Vector{T}, v2::Vector{T},
        off0::Vector{T}, off1::Vector{T}, z0::T, z1::T, z2::T
    ) where {T}
    @inbounds for i in eachindex(v0)
        dv = off1[i] - off0[i]
        v0[i] = _interp_endpoints(off0[i], off1[i], z0)
        v1[i] = z1 * dv
        v2[i] = z2 * dv
    end
    return nothing
end

# White-box test helpers preserved for direct mid-geodesic inspection tests
function _eval_extrinsic_Ab!(
        A0::Matrix{T}, b_cur::Vector{T},
        P_cos::Matrix{T}, P_sin::Matrix{T}, Θ, b0::Vector{T}, b1::Vector{T},
        c::T, α::Float64
    ) where {T}
    z0, _, _ = _arc_jet(c, zero(T), α)
    _eval_geodesic!(A0, P_cos, P_sin, Θ, z0, Val(true))
    return _eval_offset!(b_cur, b0, b1, z0)
end

function _eval_proj_γ!(
        γ0::Matrix{T}, Q_cos::Matrix{T}, Q_sin::Matrix{T}, Θ, c::T,
        α::Float64 = 0.0
    ) where {T}
    z0, _, _ = _arc_jet(c, zero(T), α)
    return _eval_geodesic!(γ0, Q_cos, Q_sin, Θ, z0, Val(false))
end

# Unified SIMD lane packer across Extrinsic (row_wise = true), Intrinsic, and Projective
function _pack_subspace_batch!(
        work::_SubspaceWork{ComplexVec{N}},
        M_cos::Matrix{ComplexF64}, M_sin::Matrix{ComplexF64}, Θ::Vector{Float64},
        off0::Union{Nothing, Vector{ComplexF64}}, off1::Union{Nothing, Vector{ComplexF64}},
        α::Float64, r_buf::Vector{Float64}, ca::Float64, cb::Float64,
        is_chord::Bool, for_taylor::Bool, ::Val{row_wise}
    ) where {N, row_wise}
    nrow, ncol = size(M_cos)
    d = ca - cb
    dc_c = ComplexF64(is_chord ? (cb - ca) : -1.0)
    raw_G0 = reinterpret(reshape, Float64, work.G0)
    has_off = off0 !== nothing
    raw_v0 = has_off ? reinterpret(reshape, Float64, work.v0) : nothing
    if !for_taylor
        @inbounds for w in 1:N
            wi = N + w
            cw = ComplexF64(is_chord ? (cb + r_buf[w] * d) : r_buf[w])
            z0, _, _ = _arc_jet(cw, zero(ComplexF64), α)
            if row_wise
                for i in 1:nrow
                    si, ci = _sincos_val(z0 * Θ[i])
                    for j in 1:ncol
                        g = M_cos[i, j] * ci + M_sin[i, j] * si
                        raw_G0[w, i, j] = real(g); raw_G0[wi, i, j] = imag(g)
                    end
                end
            else
                for j in 1:ncol
                    sj, cj = _sincos_val(z0 * Θ[j])
                    for i in 1:nrow
                        g = M_cos[i, j] * cj + M_sin[i, j] * sj
                        raw_G0[w, i, j] = real(g); raw_G0[wi, i, j] = imag(g)
                    end
                end
            end
            if has_off
                o0 = off0::Vector{ComplexF64}; o1 = off1::Vector{ComplexF64}
                for i in eachindex(o0)
                    vi = _interp_endpoints(o0[i], o1[i], z0)
                    raw_v0[w, i] = real(vi); raw_v0[wi, i] = imag(vi)
                end
            end
        end
    else
        raw_G1 = reinterpret(reshape, Float64, work.G1)
        raw_G2 = reinterpret(reshape, Float64, work.G2)
        raw_G3 = reinterpret(reshape, Float64, work.G3)
        raw_v1 = has_off ? reinterpret(reshape, Float64, work.v1) : nothing
        raw_v2 = has_off ? reinterpret(reshape, Float64, work.v2) : nothing
        @inbounds for w in 1:N
            wi = N + w
            cw = ComplexF64(is_chord ? (cb + r_buf[w] * d) : r_buf[w])
            z0, z1, z2 = _arc_jet(cw, dc_c, α)
            if row_wise
                for i in 1:nrow
                    si, ci, w1, w2, c_g0_2, c_g0_3, c_gp_3 = _geodesic_trig_coeffs(z0, z1, z2, Θ[i])
                    for j in 1:ncol
                        mc = M_cos[i, j]; ms = M_sin[i, j]
                        g0 = mc * ci + ms * si; gp = ms * ci - mc * si
                        g1 = w1 * gp; g2 = w2 * gp + c_g0_2 * g0; g3 = c_g0_3 * g0 + c_gp_3 * gp
                        raw_G0[w, i, j] = real(g0); raw_G0[wi, i, j] = imag(g0)
                        raw_G1[w, i, j] = real(g1); raw_G1[wi, i, j] = imag(g1)
                        raw_G2[w, i, j] = real(g2); raw_G2[wi, i, j] = imag(g2)
                        raw_G3[w, i, j] = real(g3); raw_G3[wi, i, j] = imag(g3)
                    end
                end
            else
                for j in 1:ncol
                    sj, cj, w1, w2, c_g0_2, c_g0_3, c_gp_3 = _geodesic_trig_coeffs(z0, z1, z2, Θ[j])
                    for i in 1:nrow
                        mc = M_cos[i, j]; ms = M_sin[i, j]
                        g0 = mc * cj + ms * sj; gp = ms * cj - mc * sj
                        g1 = w1 * gp; g2 = w2 * gp + c_g0_2 * g0; g3 = c_g0_3 * g0 + c_gp_3 * gp
                        raw_G0[w, i, j] = real(g0); raw_G0[wi, i, j] = imag(g0)
                        raw_G1[w, i, j] = real(g1); raw_G1[wi, i, j] = imag(g1)
                        raw_G2[w, i, j] = real(g2); raw_G2[wi, i, j] = imag(g2)
                        raw_G3[w, i, j] = real(g3); raw_G3[wi, i, j] = imag(g3)
                    end
                end
            end
            if has_off
                o0 = off0::Vector{ComplexF64}; o1 = off1::Vector{ComplexF64}
                for i in eachindex(o0)
                    dv = o1[i] - o0[i]
                    v0v = _interp_endpoints(o0[i], o1[i], z0)
                    v1v = z1 * dv
                    v2v = z2 * dv
                    raw_v0[w, i] = real(v0v); raw_v0[wi, i] = imag(v0v)
                    raw_v1[w, i] = real(v1v); raw_v1[wi, i] = imag(v1v)
                    raw_v2[w, i] = real(v2v); raw_v2[wi, i] = imag(v2v)
                end
            end
        end
    end
    return nothing
end

# Shared `AbstractSubspaceHomotopy` protocol hooks
can_reverse(::AbstractSubspaceHomotopy) = false
supports_complex_detours(::AbstractSubspaceHomotopy) = true
homotopy_is_linear_t(::AbstractSubspaceHomotopy) = false
@inline _has_reuse_homotopy_eval(::AbstractSubspaceHomotopy) = true
@inline supports_extended_precision(::AbstractSubspaceHomotopy) = true
@inline _supports_narrow_batch(::AbstractSubspaceHomotopy) = true
@inline _noise_level(::AbstractSubspaceHomotopy) = 1.0e-8
homotopy_param_dim(::AbstractSubspaceHomotopy) = 0
homotopy_lu(::AbstractSubspaceHomotopy, n::Integer) = SolverLU(SplitLU(Int(n)))
homotopy_lu(::AbstractSubspaceHomotopy, m::Integer, n::Integer) =
    Int(m) > Int(n) ? SolverLU(SplitQR(Int(m), Int(n))) : SolverLU(SplitLU(Int(n)))
make_segment(::AbstractSubspaceHomotopy) = make_chord_segment()
batch_eval_target(H::AbstractSubspaceHomotopy) = H.F
batch_scaling(::AbstractSubspaceHomotopy) = nothing
batch_param_dim(::AbstractSubspaceHomotopy) = 0
function can_batch_track(H::AbstractSubspaceHomotopy, options::TrackerOptions)
    options.residual === :double_double && return false
    options.predictor_order == 3 || return false
    m_H, n_H = size(H)
    return n_H ≥ 1 && m_H ≥ n_H && n_H ≤ BATCH_MAX_DENSE_N && m_H ≤ BATCH_MAX_OVERDET_M
end
set_batch_chord!(::BatchWorkspace, ::AbstractSubspaceHomotopy, ::Float64, ::Float64, ::Bool) = nothing

function retarget_subspaces!(
        H::AbstractSubspaceHomotopy, V::LinearSubspace,
        W::LinearSubspace; rng::Random.AbstractRNG = Random.Xoshiro()
    )
    return _compute_subspace_geodesic!(H, V, W, rng)
end

function make_extended_aux(::Type{E}, H::AbstractSubspaceHomotopy) where {E}
    M_cos, _, Θ, off0, _ = _subspace_frame_data(H)
    p_E = H.p_fixed === nothing ? nothing : convert.(E, H.p_fixed)
    v_len = off0 === nothing ? 0 : length(off0)
    aux = _SubspaceExtAux{E}(
        -1,
        zeros(E, size(M_cos)...), zeros(E, size(M_cos)...), zeros(E, length(Θ)),
        zeros(E, v_len), zeros(E, v_len),
        _make_subspace_work(E, H, p_E),
    )
    return _sync_subspace_aux!(aux, H)
end

function _eval_subspace_frame!(
        work::_SubspaceWork{T}, M_cos::Matrix{T}, M_sin::Matrix{T},
        Θ, off0, off1, c::T, α::Float64, row_wise::Val
    ) where {T}
    z0, _, _ = _arc_jet(c, zero(T), α)
    _eval_geodesic!(work.G0, M_cos, M_sin, Θ, z0, row_wise)
    off0 === nothing || _eval_offset!(work.v0, off0, off1, z0)
    return nothing
end

function _eval_subspace_frame_taylor!(
        work::_SubspaceWork{T}, M_cos::Matrix{T}, M_sin::Matrix{T},
        Θ, off0, off1, c::T, dc::T, α::Float64, row_wise::Val
    ) where {T}
    z0, z1, z2 = _arc_jet(c, dc, α)
    _eval_geodesic_taylor!(work.G0, work.G1, work.G2, work.G3, M_cos, M_sin, Θ, z0, z1, z2, row_wise)
    off0 === nothing || _eval_offset_taylor!(work.v0, work.v1, work.v2, off0, off1, z0, z1, z2)
    return nothing
end

function homotopy_eval_and_jac!(
        u::Vector{ComplexF64}, U::Matrix{ComplexF64},
        H::AbstractSubspaceHomotopy, S::ChordSegment, x::AbstractVector, at, ::Nothing = nothing
    )
    set_remaining!(S, H, at)
    M_cos, M_sin, Θ, off0, off1 = _subspace_frame_data(H)
    _eval_subspace_frame!(H.work, M_cos, M_sin, Θ, off0, off1, S.c, H.arc_alpha, _subspace_row_wise(H))
    return _subspace_eval_and_jac!(u, U, H, x, H.work)
end

function homotopy_eval!(
        u::Vector{ComplexF64}, H::AbstractSubspaceHomotopy,
        S::ChordSegment, x::AbstractVector, at, ::Nothing = nothing; reuse_at::Bool = false
    )
    if !reuse_at
        set_remaining!(S, H, at)
        M_cos, M_sin, Θ, off0, off1 = _subspace_frame_data(H)
        _eval_subspace_frame!(H.work, M_cos, M_sin, Θ, off0, off1, S.c, H.arc_alpha, _subspace_row_wise(H))
    end
    _subspace_eval!(u, H, x, H.work)
    return nothing
end

function homotopy_eval_and_jac!(
        u::Vector{E}, U::Matrix{E}, H::AbstractSubspaceHomotopy,
        S::ChordSegment, x::Vector{E}, at, B::Extended{E}
    ) where {E}
    aux = _sync_subspace_aux!(B.aux::_SubspaceExtAux{E}, H)
    cE, _, _ = _chord_c_omc_dc(E, S, at)
    _eval_subspace_frame!(
        aux.work, aux.M_cos, aux.M_sin, aux.Θ,
        isempty(aux.off0) ? nothing : aux.off0, aux.off1, cE, H.arc_alpha, _subspace_row_wise(H)
    )
    return _subspace_eval_and_jac!(u, U, H, x, aux.work)
end

function _homotopy_eval_subspace_ext!(
        u::Vector{E}, H::AbstractSubspaceHomotopy,
        S::ChordSegment, x::Vector{E}, at, aux::_SubspaceExtAux{E}
    ) where {E}
    _sync_subspace_aux!(aux, H)
    cE, _, _ = _chord_c_omc_dc(E, S, at)
    _eval_subspace_frame!(
        aux.work, aux.M_cos, aux.M_sin, aux.Θ,
        isempty(aux.off0) ? nothing : aux.off0, aux.off1, cE, H.arc_alpha, _subspace_row_wise(H)
    )
    return _subspace_eval!(u, H, x, aux.work)
end

homotopy_eval!(
    u::Vector{ComplexDF64}, H::AbstractSubspaceHomotopy, S::ChordSegment,
    x::Vector{ComplexDF64}, at, B::DDResidualBuf; reuse_at::Bool = false
) =
    _homotopy_eval_subspace_ext!(u, H, S, x, at, B.aux::_SubspaceExtAux{ComplexDF64})
homotopy_eval!(
    u::Vector{E}, H::AbstractSubspaceHomotopy, S::ChordSegment,
    x::Vector{E}, at, B::Extended{E}; reuse_at::Bool = false
) where {E} =
    _homotopy_eval_subspace_ext!(u, H, S, x, at, B.aux::_SubspaceExtAux{E})

function homotopy_prepare_taylor!(H::AbstractSubspaceHomotopy, S::ChordSegment, at, ::Nothing)
    set_remaining!(S, H, at)
    M_cos, M_sin, Θ, off0, off1 = _subspace_frame_data(H)
    return _eval_subspace_frame_taylor!(
        H.work, M_cos, M_sin, Θ, off0, off1, S.c, S.dc,
        H.arc_alpha, _subspace_row_wise(H)
    )
end

function homotopy_prepare_taylor!(
        H::AbstractSubspaceHomotopy, S::ChordSegment, at,
        B::Extended{E}
    ) where {E}
    aux = _sync_subspace_aux!(B.aux::_SubspaceExtAux{E}, H)
    cE, _, dcE = _chord_c_omc_dc(E, S, at)
    return _eval_subspace_frame_taylor!(
        aux.work, aux.M_cos, aux.M_sin, aux.Θ,
        isempty(aux.off0) ? nothing : aux.off0, aux.off1, cE, dcE, H.arc_alpha, _subspace_row_wise(H)
    )
end

homotopy_taylor!(
    u::Vector{ComplexF64}, ::Val{K}, H::AbstractSubspaceHomotopy,
    ::ChordSegment, tx, at, ::Nothing, incremental::Bool
) where {K} =
    _subspace_taylor!(u, Val(K), H, tx, H.work; incremental)
@inline homotopy_taylor!(
    u::Vector{ComplexF64}, V::Val{K}, H::AbstractSubspaceHomotopy,
    S::ChordSegment, tx, at, ::Nothing; incremental::Bool = false
) where {K} = homotopy_taylor!(u, V, H, S, tx, at, nothing, incremental)

homotopy_taylor!(
    u::Vector{E}, ::Val{K}, H::AbstractSubspaceHomotopy,
    ::ChordSegment, tx, at, B::Extended{E}, incremental::Bool
) where {K, E} =
    _subspace_taylor!(u, Val(K), H, tx, (B.aux::_SubspaceExtAux{E}).work; incremental)
@inline homotopy_taylor!(
    u::Vector{E}, V::Val{K}, H::AbstractSubspaceHomotopy,
    S::ChordSegment, tx, at, B::Extended{E}; incremental::Bool = false
) where {K, E} = homotopy_taylor!(u, V, H, S, tx, at, B, incremental)

function init_batch_homotopy!(W::BatchWorkspace, H::AbstractSubspaceHomotopy)
    return _init_batch_work!(W, H, _SubspaceWork) do T
        p = isnothing(H.p_fixed) ? nothing : T.(H.p_fixed)
        _make_subspace_work(T, H, p)
    end
end

function pack_batch_homotopy!(
        W::BatchWorkspace, H::AbstractSubspaceHomotopy,
        ca::Float64, cb::Float64, is_chord::Bool, for_taylor::Bool
    )
    M_cos, M_sin, Θ, off0, off1 = _subspace_frame_data(H)
    return _pack_subspace_batch!(
        _batch_work(W, H), M_cos, M_sin, Θ, off0, off1,
        H.arc_alpha, W.r_buf, ca, cb, is_chord, for_taylor, _subspace_row_wise(H)
    )
end

batch_eval_and_jac!(W::BatchWorkspace, H::AbstractSubspaceHomotopy) =
    _subspace_eval_and_jac!(W.u8, W.U8, H, W.x8, _batch_work(W, H))

batch_taylor!(
    W::BatchWorkspace, H::AbstractSubspaceHomotopy, ::Val{K}, tx, incremental::Bool
) where {K} =
    _subspace_taylor!(W.u8, Val(K), H, tx, _batch_work(W, H); incremental)
@inline batch_taylor!(
    W::BatchWorkspace, H::AbstractSubspaceHomotopy, V::Val{K}, tx;
    incremental::Bool = false
) where {K} = batch_taylor!(W, H, V, tx, incremental)

function homotopy_params_and_deriv!(
        p_out::Vector{ComplexF64}, dp_dc::Vector{ComplexF64},
        H::AbstractSubspaceHomotopy, c::Float64
    )
    M_cos, M_sin, Θ, off0, off1 = _subspace_frame_data(H)
    _eval_subspace_frame_taylor!(
        H.work, M_cos, M_sin, Θ, off0, off1, ComplexF64(c),
        one(ComplexF64), H.arc_alpha, _subspace_row_wise(H)
    )
    G0, G1 = H.work.G0, H.work.G1
    nG = length(G0)
    @inbounds for idx in 1:nG
        p_out[idx] = G0[idx]
        dp_dc[idx] = G1[idx]
    end
    if off0 !== nothing
        v0, v1 = H.work.v0, H.work.v1
        @inbounds for i in eachindex(v0)
            p_out[nG + i] = v0[i]
            dp_dc[nG + i] = v1[i]
        end
    end
    return nothing
end

function slice_system_and_params(H::AbstractSubspaceHomotopy, r_e::Real)
    r_e == 0 && return target_system_and_params(H)
    M_cos, M_sin, Θ, off0, off1 = _subspace_frame_data(H)
    G_r = Matrix{ComplexF64}(undef, size(M_cos)...)
    z0, _, _ = _arc_jet(ComplexF64(r_e), zero(ComplexF64), H.arc_alpha)
    _eval_geodesic!(G_r, M_cos, M_sin, Θ, z0, _subspace_row_wise(H))
    F_tgt = _get_target_system(H)
    if off0 === nothing
        return (F_tgt, vec(G_r))
    end
    v_r = Vector{ComplexF64}(undef, length(off0))
    _eval_offset!(v_r, off0, off1, z0)
    return (F_tgt, [vec(G_r); v_r; _system_parameters(H)])
end
# The parameters of `F` that the target system still has.
_system_parameters(H::AbstractSubspaceHomotopy) = ComplexF64[]

##########################################################################
## 1. `ExtrinsicSubspaceHomotopy` — (m + c) × n in ambient x ∈ ℂⁿ
##########################################################################

"""
    ExtrinsicSubspaceHomotopy(F, V::LinearSubspace, W::LinearSubspace;
                              p = nothing, complex_twist = :auto, rng = Random.Xoshiro())

Creates a homotopy ``H(x,t) = [F(x); A(t)x - b(t)]`` from ``V`` to ``W``.
At ``t=1``, the linear equations define ``V``, and at ``t=0``, they define ``W``.
The matrix part ``A(t)`` follows a geodesic in the Grassmannian in Stiefel coordinates, while the offset
``b(t)`` is interpolated linearly. See also [`LinearSubspace`](@ref).

### Options
* `p = nothing`: The values of the parameters of `F`.
* `complex_twist = :auto`: If both subspaces are real, the path goes through complex subspaces. Use `:always` to do this for
  all subspaces and `:none` to disable it.
"""
mutable struct ExtrinsicSubspaceHomotopy <: AbstractSubspaceHomotopy
    F::ModelKit.InterpretedSystem
    F_target::Union{Nothing, ModelKit.InterpretedSystem}
    p_fixed::Union{Nothing, Vector{ComplexF64}}
    V::LinearSubspace
    W::LinearSubspace
    m::Int
    n::Int
    c_dim::Int
    complex_twist::Symbol
    arc_alpha::Float64
    P_cos::Matrix{ComplexF64}     # c × n  (= U' * W.A)
    P_sin::Matrix{ComplexF64}     # c × n  (= Q')
    Θ::Vector{Float64}            # c
    U_svd::Matrix{ComplexF64}     # c × c
    V_svd::Matrix{ComplexF64}     # c × c
    U_gamma::Matrix{ComplexF64}   # c × c
    b0::Vector{ComplexF64}        # c (= U' * W.b)
    b1::Vector{ComplexF64}        # c (= V_svd' * U_gamma' * V.b)
    work::_SubspaceWork{ComplexF64}
    batch::Union{Nothing, _HomotopyBatch{_SubspaceWork}}
    version::Base.RefValue{Int}
    geo_scratch::_GrassmannScratch
end

@inline _subspace_row_wise(::ExtrinsicSubspaceHomotopy) = Val(true)
@inline _subspace_frame_data(H::ExtrinsicSubspaceHomotopy) = (H.P_cos, H.P_sin, H.Θ, H.b0, H.b1)
@inline _make_subspace_work(::Type{T}, H::ExtrinsicSubspaceHomotopy, p_vec) where {T} =
    _SubspaceWork(T, H.c_dim, H.n, H.c_dim, 0, H.m, H.m, H.n, 0, p_vec)

_build_extrinsic_target_system(F::ModelKit.InterpretedSystem, c_dim::Int, p_fixed) =
    _build_extrinsic_target_system(F.system, c_dim, p_fixed)
function _build_extrinsic_target_system(
        sys::ModelKit.System, c_dim::Int,
        p_fixed::Union{Nothing, Vector{ComplexF64}}
    )
    n = length(sys.variables)
    new_defs = _fixed_param_defs(sys, p_fixed)
    A_vars = Matrix{ModelKit.Variable}(undef, c_dim, n)
    for j in 1:n, i in 1:c_dim
        A_vars[i, j] = ModelKit.unique_variable(Symbol(:_exA_, i, :_, j))
    end
    b_vars = ModelKit.Variable[ModelKit.unique_variable(Symbol(:_exb_, i)) for i in 1:c_dim]
    slice_eqs = Vector{ModelKit.Expression}(undef, c_dim)
    for i in 1:c_dim
        acc = -ModelKit.Expression(b_vars[i])
        for j in 1:n
            acc += A_vars[i, j] * sys.variables[j]
        end
        slice_eqs[i] = acc
    end
    target = ModelKit.System(
        vcat(sys.expressions, slice_eqs),
        sys.variables, vcat(vec(A_vars), b_vars), nothing, new_defs
    )
    isnothing(p_fixed) && isempty(sys.parameters) || return quick_evaluator(target)
    exact = ModelKit.exact_system(target)
    P = ModelKit.affine_evaluator(exact, sys, Symbol.(A_vars), Symbol.(b_vars))
    return with_exact_program(target, P)
end

function _compute_subspace_geodesic!(
        H::ExtrinsicSubspaceHomotopy, V::LinearSubspace,
        W::LinearSubspace, rng::Random.AbstractRNG
    )
    ambient_dim(V) == H.n && ambient_dim(W) == H.n || throw(
        DimensionMismatch(
            "subspaces must live in ambient dim $(H.n)"
        )
    )
    codim(V) == H.c_dim && codim(W) == H.c_dim || throw(
        DimensionMismatch(
            "subspaces must have codim $(H.c_dim)"
        )
    )
    if H.version[] > 0 && V === H.V && W === H.W
        return H
    end
    need_arc = _need_complex_arc(W.A, V.A, H.complex_twist, H.c_dim)
    sc = H.geo_scratch
    same_frame = H.version[] > 0 && H.V.A == V.A && H.W.A == W.A
    H.V = V; H.W = W
    if !same_frame
        Ac, Bc = sc.Ac, sc.Bc
        @inbounds for j in 1:H.c_dim, i in 1:H.n
            Ac[i, j] = conj(ComplexF64(W.A[j, i]))
            Bc[i, j] = conj(ComplexF64(V.A[j, i]))
        end
        _grassmannian_svd!(sc.Q_cos, sc.Q, H.Θ, H.U_svd, H.V_svd, Ac, Bc, sc)
        @inbounds for j in 1:H.n, i in 1:H.c_dim
            H.P_cos[i, j] = conj(sc.Q_cos[j, i])
            H.P_sin[i, j] = conj(sc.Q[j, i])
        end
        # U_gamma is identity (filled once at construction).
    end
    c_dim = H.c_dim
    U_svd = H.U_svd
    V_svd = H.V_svd
    Wb = W.b
    Vb = V.b
    @inbounds for i in 1:c_dim
        s0 = zero(ComplexF64)
        s1 = zero(ComplexF64)
        for j in 1:c_dim
            s0 += conj(U_svd[j, i]) * ComplexF64(Wb[j])
            s1 += conj(V_svd[j, i]) * ComplexF64(Vb[j])
        end
        H.b0[i] = s0
        H.b1[i] = s1
    end
    max_θ = isempty(H.Θ) ? 0.0 : maximum(H.Θ)
    has_shift = false
    if max_θ <= 1.0e-13
        s2 = 0.0
        @inbounds for i in 1:H.c_dim
            s2 += abs2(H.b0[i] - H.b1[i])
        end
        has_shift = s2 > 1.0e-26
    end
    H.arc_alpha = (need_arc && (max_θ > 1.0e-13 || has_shift)) ? (rand(rng, Bool) ? 0.17 : -0.17) : 0.0
    H.version[] += 1
    return H
end

function ExtrinsicSubspaceHomotopy(
        F_in, V::LinearSubspace, W::LinearSubspace;
        p = nothing, complex_twist::Symbol = :auto, rng::Random.AbstractRNG = Random.Xoshiro(),
    )
    F, p_fixed = _prepare_subspace_base(F_in, p)
    m, n = size(F)
    c_dim = codim(V)
    ambient_dim(V) == n && ambient_dim(W) == n || throw(
        DimensionMismatch(
            "subspace ambient dim must equal nvariables(F) = $n"
        )
    )
    codim(W) == c_dim || throw(
        DimensionMismatch(
            "start and target subspaces must have the same codim ($c_dim vs $(codim(W)))"
        )
    )
    m + c_dim >= n || throw(
        ArgumentError(
            "extrinsic slice system ($m + $c_dim) × $n is underdetermined"
        )
    )
    H = ExtrinsicSubspaceHomotopy(
        F, nothing, p_fixed,
        V, W, m, n, c_dim, complex_twist, 0.0,
        zeros(ComplexF64, c_dim, n), zeros(ComplexF64, c_dim, n), zeros(Float64, c_dim),
        zeros(ComplexF64, c_dim, c_dim), zeros(ComplexF64, c_dim, c_dim),
        Matrix{ComplexF64}(LinearAlgebra.I, c_dim, c_dim),
        zeros(ComplexF64, c_dim), zeros(ComplexF64, c_dim),
        _SubspaceWork(ComplexF64, c_dim, n, c_dim, 0, m, m, n, 0, p_fixed),
        nothing, Ref(0), _GrassmannScratch(n, c_dim),
    )
    return _compute_subspace_geodesic!(H, V, W, rng)
end

function _get_target_system(H::ExtrinsicSubspaceHomotopy)
    ft = H.F_target
    if ft === nothing
        ft = _build_extrinsic_target_system(H.F, H.c_dim, H.p_fixed)
        H.F_target = ft
    end
    return ft
end

Base.size(H::ExtrinsicSubspaceHomotopy) = (H.m + H.c_dim, H.n)
target_system_and_params(H::ExtrinsicSubspaceHomotopy) =
    (_get_target_system(H), vcat(vec(ComplexF64.(H.W.A)), ComplexF64.(H.W.b)))

function worker_homotopy(H::ExtrinsicSubspaceHomotopy)
    return ExtrinsicSubspaceHomotopy(
        worker_system(H.F), H.F_target === nothing ? nothing : worker_system(H.F_target), H.p_fixed,
        H.V, H.W, H.m, H.n, H.c_dim, H.complex_twist, H.arc_alpha,
        copy(H.P_cos), copy(H.P_sin), copy(H.Θ),
        copy(H.U_svd), copy(H.V_svd), copy(H.U_gamma), copy(H.b0), copy(H.b1),
        _make_subspace_work(ComplexF64, H, H.p_fixed), nothing, Ref(H.version[]),
        _GrassmannScratch(H.n, H.c_dim),
    )
end

@inline _ext_convert_mat(::Type{E}, A::Matrix{Float64}) where {E} = Matrix{E}(A)
@inline _ext_convert_mat(::Type{E}, A::Matrix{ComplexF64}) where {E} = Matrix{E}(A)
@inline _ext_convert_vec(::Type{E}, v::Vector{Float64}) where {E} = Vector{E}(v)
@inline _ext_convert_vec(::Type{E}, v::Vector{ComplexF64}) where {E} = Vector{E}(v)

function _sync_subspace_aux!(aux::_SubspaceExtAux{E}, H::ExtrinsicSubspaceHomotopy) where {E}
    aux.version == H.version[] && return aux
    U_E = Matrix{E}(H.U_svd)
    V_E = Matrix{E}(H.V_svd)
    Ug_E = Matrix{E}(H.U_gamma)
    # Compute P_cos = U_E' * W.A_E and b0 = U_E' * W.b_E in precision E so c = 0 is EXACT!
    W_ext = H.W.extrinsic
    V_ext = H.V.extrinsic
    LinearAlgebra.mul!(aux.M_cos, U_E', _ext_convert_mat(E, W_ext.A))
    LinearAlgebra.mul!(aux.off0, U_E', _ext_convert_vec(E, W_ext.b))
    aux.M_sin .= E.(H.P_sin)
    aux.Θ .= E.(H.Θ)
    aux.off1 .= V_E' * (Ug_E' * _ext_convert_vec(E, V_ext.b))
    aux.version = H.version[]
    return aux
end

function _subspace_eval_and_jac!(
        u::Vector{T}, U::Matrix{T}, H::ExtrinsicSubspaceHomotopy,
        x::AbstractVector, work::_SubspaceWork{T}
    ) where {T}
    ModelKit.evaluate_and_jacobian!(work.uF, work.UF, H.F, x, work.p)
    m, n, cd = H.m, H.n, H.c_dim
    A0, b0 = work.G0, work.v0
    @inbounds for i in 1:m
        u[i] = work.uF[i]
    end
    @inbounds for j in 1:n, i in 1:m
        U[i, j] = work.UF[i, j]
    end
    @inbounds for i in 1:cd
        acc = -b0[i]
        for j in 1:n
            aij = A0[i, j]
            U[m + i, j] = aij
            acc += aij * x[j]
        end
        u[m + i] = acc
    end
    return nothing
end

function _subspace_eval!(
        u::Vector{T}, H::ExtrinsicSubspaceHomotopy,
        x::AbstractVector, work::_SubspaceWork{T}
    ) where {T}
    ModelKit.evaluate!(work.uF, H.F, x, work.p)
    m, n, cd = H.m, H.n, H.c_dim
    A0, b0 = work.G0, work.v0
    @inbounds for i in 1:m
        u[i] = work.uF[i]
    end
    @inbounds for i in 1:cd
        acc = -b0[i]
        for j in 1:n
            acc += A0[i, j] * x[j]
        end
        u[m + i] = acc
    end
    return nothing
end

function _subspace_taylor!(
        u::Vector{T}, ::Val{K}, H::ExtrinsicSubspaceHomotopy,
        tx, work::_SubspaceWork{T}; incremental::Bool = false
    ) where {K, T}
    ModelKit.taylor!(work.uF, Val(K), H.F, tx, work.p; incremental)
    m, n, cd = H.m, H.n, H.c_dim
    @inbounds for i in 1:m
        u[i] = work.uF[i]
    end
    xd = tx.data
    A1, A2, A3 = work.G1, work.G2, work.G3
    b1, b2 = work.v1, work.v2
    @inbounds for i in 1:cd
        acc = K == 1 ? -b1[i] : (K == 2 ? -b2[i] : zero(T))
        if K == 1
            for j in 1:n
                acc += A1[i, j] * xd[1, j]
            end
        elseif K == 2
            for j in 1:n
                acc += A1[i, j] * xd[2, j] + A2[i, j] * xd[1, j]
            end
        else
            for j in 1:n
                acc += A1[i, j] * xd[3, j] + A2[i, j] * xd[2, j] + A3[i, j] * xd[1, j]
            end
        end
        u[m + i] = acc
    end
    return nothing
end

##########################################################################
## 2. Shared Intrinsic / Projective Helpers & `IntrinsicSubspaceHomotopy`
##########################################################################

function _build_intrinsic_target_base(
        F::ModelKit.InterpretedSystem, ncols::Int,
        p_fixed::Union{Nothing, Vector{ComplexF64}}, projective::Bool
    )
    sys = F.system
    n = length(sys.variables)
    nrows = projective ? n + 1 : n
    v_prefix = projective ? :_pv_ : :_iv_
    Y_prefix = projective ? :_pY_ : :_inY_
    v_vars = ModelKit.Variable[ModelKit.unique_variable(Symbol(v_prefix, j)) for j in 1:ncols]
    Y_vars = Matrix{ModelKit.Variable}(undef, nrows, ncols)
    for j in 1:ncols, i in 1:nrows
        Y_vars[i, j] = ModelKit.unique_variable(Symbol(Y_prefix, i, :_, j))
    end
    u_vars = projective ? ModelKit.Variable[] :
        ModelKit.Variable[ModelKit.unique_variable(Symbol(:_inu_, i)) for i in 1:n]
    new_defs = Pair{ModelKit.Variable, ModelKit.Expression}[]
    # The affine target keeps the parameters of `F` after those of the slice.
    if p_fixed !== nothing && projective
        for j in eachindex(p_fixed)
            push!(new_defs, sys.parameters[j] => ModelKit.Expression(p_fixed[j]))
        end
    end
    for i in 1:n
        acc = projective ? zero(ModelKit.Expression) : ModelKit.Expression(u_vars[i])
        for j in 1:ncols
            acc += Y_vars[i, j] * v_vars[j]
        end
        push!(new_defs, sys.variables[i] => acc)
    end
    append!(new_defs, sys.defs)
    if projective
        chart_eq = -one(ModelKit.Expression)
        for j in 1:ncols
            chart_eq += Y_vars[n + 1, j] * v_vars[j]
        end
        all_eqs = vcat(sys.expressions, ModelKit.Expression[chart_eq])
        return quick_evaluator(ModelKit.System(all_eqs, v_vars, vec(Y_vars), nothing, new_defs))
    end
    return quick_evaluator(
        ModelKit.System(
            sys.expressions, v_vars,
            vcat(vec(Y_vars), u_vars, sys.parameters), nothing, new_defs
        )
    )
end

@inline function _intrinsic_jac_mul!(
        U::Matrix{ComplexF64}, U_amb::Matrix{ComplexF64},
        γ0::Matrix{ComplexF64}, m::Int, n::Int, k::Int, add_chart::Bool
    )
    if !add_chart
        LinearAlgebra.mul!(U, U_amb, γ0)
        return nothing
    end
    @inbounds for col in 1:k
        for i in 1:m
            acc = zero(ComplexF64)
            for j in 1:n
                acc += U_amb[i, j] * γ0[j, col]
            end
            U[i, col] = acc
        end
        U[m + 1, col] = γ0[n + 1, col]
    end
    return nothing
end

function _intrinsic_jac_mul!(
        U::Matrix{T}, U_amb::Matrix{T}, γ0::Matrix{T},
        m::Int, n::Int, k::Int, add_chart::Bool
    ) where {T}
    @inbounds for col in 1:k
        for i in 1:m
            acc = zero(T)
            for j in 1:n
                acc += U_amb[i, j] * γ0[j, col]
            end
            U[i, col] = acc
        end
        add_chart && (U[m + 1, col] = γ0[n + 1, col])
    end
    return nothing
end

function _compose_amb!(
        x_amb::AbstractVector{T}, γ0::Matrix{T},
        u0::Union{Nothing, Vector{T}}, v::AbstractVector, n::Int, ncols::Int
    ) where {T}
    @inbounds for i in 1:n
        acc = u0 === nothing ? zero(T) : u0[i]
        for j in 1:ncols
            acc += γ0[i, j] * v[j]
        end
        x_amb[i] = acc
    end
    if u0 === nothing
        ch = -one(T)
        @inbounds for j in 1:ncols
            ch += γ0[n + 1, j] * v[j]
        end
        return ch
    end
    return zero(T)
end

function _fill_tx_amb!(
        Xd::Matrix{T}, ::Val{K}, vd::Matrix{T},
        γ0::Matrix{T}, γ1::Matrix{T}, γ2::Matrix{T}, γ3::Matrix{T},
        u0_0::Union{Nothing, Vector{T}}, u0_1::Vector{T}, u0_2::Vector{T},
        n::Int, ncols::Int
    ) where {K, T}
    proj = u0_0 === nothing
    @inbounds if K == 1
        for i in 1:n
            a0 = proj ? zero(T) : u0_0[i]
            a1 = proj ? zero(T) : u0_1[i]
            for j in 1:ncols
                v0 = vd[1, j]
                a0 += γ0[i, j] * v0
                a1 += γ1[i, j] * v0
            end
            Xd[1, i] = a0; Xd[2, i] = a1
        end
        proj || return zero(T)
        ch = zero(T)
        for j in 1:ncols
            ch += γ1[n + 1, j] * vd[1, j]
        end
        return ch
    elseif K == 2
        for i in 1:n
            a1 = proj ? zero(T) : u0_1[i]
            a2 = proj ? zero(T) : u0_2[i]
            for j in 1:ncols
                v0 = vd[1, j]; v1 = vd[2, j]
                a1 += γ0[i, j] * v1 + γ1[i, j] * v0
                a2 += γ1[i, j] * v1 + γ2[i, j] * v0
            end
            Xd[2, i] = a1; Xd[3, i] = a2
        end
        proj || return zero(T)
        ch = zero(T)
        for j in 1:ncols
            ch += γ1[n + 1, j] * vd[2, j] + γ2[n + 1, j] * vd[1, j]
        end
        return ch
    else # K == 3
        for i in 1:n
            a2 = proj ? zero(T) : u0_2[i]
            a3 = zero(T)
            for j in 1:ncols
                v0 = vd[1, j]; v1 = vd[2, j]; v2 = vd[3, j]
                a2 += γ0[i, j] * v2 + γ1[i, j] * v1 + γ2[i, j] * v0
                a3 += γ1[i, j] * v2 + γ2[i, j] * v1 + γ3[i, j] * v0
            end
            Xd[3, i] = a2; Xd[4, i] = a3
        end
        proj || return zero(T)
        ch = zero(T)
        for j in 1:ncols
            ch += γ1[n + 1, j] * vd[3, j] + γ2[n + 1, j] * vd[2, j] + γ3[n + 1, j] * vd[1, j]
        end
        return ch
    end
end

"""
    IntrinsicSubspaceHomotopy(F, V::LinearSubspace, W::LinearSubspace;
                              p = nothing, complex_twist = :auto, rng = Random.Xoshiro())

Creates a homotopy ``H(v,t) = F(A(t)v + a(t))`` from ``V`` to ``W``. The variables ``v`` are
intrinsic coordinates. At ``t=1``, the points ``A(t)v + a(t)`` form the subspace ``V``, and at ``t=0``, they form ``W``.
The matrix part ``A(t)`` follows a geodesic in the Grassmannian in Stiefel coordinates, while the offset
``a(t)`` is interpolated linearly. See also [`LinearSubspace`](@ref).

The options are the same as for [`ExtrinsicSubspaceHomotopy`](@ref).
"""
mutable struct IntrinsicSubspaceHomotopy <: AbstractSubspaceHomotopy
    F::ModelKit.InterpretedSystem
    F_target::Union{Nothing, ModelKit.InterpretedSystem}
    p_fixed::Union{Nothing, Vector{ComplexF64}}
    V::LinearSubspace
    W::LinearSubspace
    m::Int
    n::Int
    k::Int
    complex_twist::Symbol
    arc_alpha::Float64
    Q_cos::Matrix{ComplexF64}     # n × k (= W.Y * U_svd)
    Q_sin::Matrix{ComplexF64}     # n × k
    Θ::Vector{Float64}            # k
    γ_start::Matrix{ComplexF64}   # n × k (= V.Y * U_gamma * V_svd)
    u0_W::Vector{ComplexF64}      # n
    u0_V::Vector{ComplexF64}      # n
    work::_SubspaceWork{ComplexF64}
    batch::Union{Nothing, _HomotopyBatch{_SubspaceWork}}
    version::Base.RefValue{Int}
    geo_scratch::_GrassmannScratch
end

@inline _subspace_row_wise(::IntrinsicSubspaceHomotopy) = Val(false)
@inline _subspace_frame_data(H::IntrinsicSubspaceHomotopy) = (H.Q_cos, H.Q_sin, H.Θ, H.u0_W, H.u0_V)
@inline _make_subspace_work(::Type{T}, H::IntrinsicSubspaceHomotopy, p_vec) where {T} =
    _SubspaceWork(T, H.n, H.k, H.n, H.n, 0, H.m, H.n, H.n, p_vec)

function _compute_subspace_geodesic!(
        H::IntrinsicSubspaceHomotopy, V::LinearSubspace,
        W::LinearSubspace, rng::Random.AbstractRNG
    )
    ambient_dim(V) == H.n && ambient_dim(W) == H.n || throw(
        DimensionMismatch(
            "subspaces must live in ambient dim $(H.n)"
        )
    )
    dim(V) == H.k && dim(W) == H.k || throw(
        DimensionMismatch(
            "subspaces must have dim $(H.k)"
        )
    )
    if H.version[] > 0 && V === H.V && W === H.W
        return H
    end
    need_arc = _need_complex_arc(W.Y, V.Y, H.complex_twist, H.k)
    same_frame = H.version[] > 0 && H.V.Y == V.Y && H.W.Y == W.Y
    H.V = V; H.W = W
    if !same_frame
        sc = H.geo_scratch
        Ac, Bc = sc.Ac, sc.Bc
        @inbounds for idx in eachindex(Ac)
            Ac[idx] = ComplexF64(W.Y[idx])
            Bc[idx] = ComplexF64(V.Y[idx])
        end
        _grassmannian_svd!(H.Q_cos, H.Q_sin, H.Θ, nothing, nothing, Ac, Bc, sc)
        copyto!(H.γ_start, sc.BV)
    end
    @inbounds for i in 1:H.n
        H.u0_W[i] = ComplexF64(W.u0[i])
        H.u0_V[i] = ComplexF64(V.u0[i])
    end
    max_θ = isempty(H.Θ) ? 0.0 : maximum(H.Θ)
    has_shift = false
    if max_θ <= 1.0e-13
        s2 = 0.0
        @inbounds for i in 1:H.n
            s2 += abs2(H.u0_W[i] - H.u0_V[i])
        end
        has_shift = s2 > 1.0e-26
    end
    H.arc_alpha = (need_arc && (max_θ > 1.0e-13 || has_shift)) ? (rand(rng, Bool) ? 0.17 : -0.17) : 0.0
    H.version[] += 1
    return H
end

function IntrinsicSubspaceHomotopy(
        F_in, V::LinearSubspace, W::LinearSubspace;
        p = nothing, complex_twist::Symbol = :auto, rng::Random.AbstractRNG = Random.Xoshiro(),
    )
    F, p_fixed = _prepare_subspace_base(F_in, p)
    m, n = size(F)
    k = dim(V)
    k >= 1 || throw(ArgumentError("IntrinsicSubspaceHomotopy requires dim(V) >= 1, got $k"))
    ambient_dim(V) == n && ambient_dim(W) == n || throw(
        DimensionMismatch(
            "subspace ambient dim must equal nvariables(F) = $n"
        )
    )
    dim(W) == k || throw(
        DimensionMismatch(
            "start and target subspaces must have the same dim ($k vs $(dim(W)))"
        )
    )
    m >= k || throw(ArgumentError("intrinsic system $m × $k is underdetermined"))
    H = IntrinsicSubspaceHomotopy(
        F, nothing, p_fixed,
        V, W, m, n, k, complex_twist, 0.0,
        zeros(ComplexF64, n, k), zeros(ComplexF64, n, k), zeros(Float64, k),
        zeros(ComplexF64, n, k), zeros(ComplexF64, n), zeros(ComplexF64, n),
        _SubspaceWork(ComplexF64, n, k, n, n, 0, m, n, n, p_fixed),
        nothing, Ref(0), _GrassmannScratch(n, k),
    )
    return _compute_subspace_geodesic!(H, V, W, rng)
end

_intrinsic_target_system(F, k, p_fixed) =
    _shared_evaluator(F.system, Symbol(:intrinsic_slice_, k)) do
    _build_intrinsic_target_base(F, k, p_fixed, false)
end

function _get_target_system(H::IntrinsicSubspaceHomotopy)
    ft = H.F_target
    if ft === nothing
        ft = _intrinsic_target_system(H.F, H.k, H.p_fixed)
        H.F_target = ft
    end
    return ft
end

Base.size(H::IntrinsicSubspaceHomotopy) = (H.m, H.k)
target_system_and_params(H::IntrinsicSubspaceHomotopy) = (
    _get_target_system(H),
    [vec(H.Q_cos); H.u0_W; _system_parameters(H)],
)
_system_parameters(H::IntrinsicSubspaceHomotopy) = something(H.p_fixed, ComplexF64[])

function worker_homotopy(H::IntrinsicSubspaceHomotopy)
    return IntrinsicSubspaceHomotopy(
        worker_system(H.F), H.F_target === nothing ? nothing : worker_system(H.F_target), H.p_fixed,
        H.V, H.W, H.m, H.n, H.k, H.complex_twist, H.arc_alpha,
        copy(H.Q_cos), copy(H.Q_sin), copy(H.Θ), copy(H.γ_start),
        copy(H.u0_W), copy(H.u0_V),
        _make_subspace_work(ComplexF64, H, H.p_fixed), nothing, Ref(H.version[]),
        _GrassmannScratch(H.n, H.k),
    )
end

function _sync_subspace_aux!(aux::_SubspaceExtAux{E}, H::IntrinsicSubspaceHomotopy) where {E}
    aux.version == H.version[] && return aux
    aux.M_cos .= convert.(E, H.Q_cos)
    aux.M_sin .= convert.(E, H.Q_sin)
    aux.Θ .= convert.(E, H.Θ)
    aux.off0 .= convert.(E, H.u0_W)
    aux.off1 .= convert.(E, H.u0_V)
    aux.version = H.version[]
    return aux
end

function _subspace_eval_and_jac!(
        u::Vector{T}, U::Matrix{T}, H::IntrinsicSubspaceHomotopy,
        v::AbstractVector, work::_SubspaceWork{T}
    ) where {T}
    _compose_amb!(work.x_amb, work.G0, work.v0, v, H.n, H.k)
    ModelKit.evaluate_and_jacobian!(u, work.UF, H.F, work.x_amb, work.p)
    return _intrinsic_jac_mul!(U, work.UF, work.G0, H.m, H.n, H.k, false)
end

function _subspace_eval!(
        u::Vector{T}, H::IntrinsicSubspaceHomotopy,
        v::AbstractVector, work::_SubspaceWork{T}
    ) where {T}
    _compose_amb!(work.x_amb, work.G0, work.v0, v, H.n, H.k)
    ModelKit.evaluate!(u, H.F, work.x_amb, work.p)
    return nothing
end

function _subspace_taylor!(
        u::Vector{T}, ::Val{K}, H::IntrinsicSubspaceHomotopy,
        tx, work::_SubspaceWork{T}; incremental::Bool = false
    ) where {K, T}
    _fill_tx_amb!(
        work.tx_amb.data, Val(K), tx.data,
        work.G0, work.G1, work.G2, work.G3, work.v0, work.v1, work.v2, H.n, H.k
    )
    ModelKit.taylor!(u, Val(K), H.F, work.tx_amb, work.p; incremental)
    return nothing
end

##########################################################################
## 3. `IntrinsicSubspaceProjectiveHomotopy` — (m + 1) × (k + 1) in Gr(k+1, n+1)
##########################################################################

"""
    IntrinsicSubspaceProjectiveHomotopy(F, V::LinearSubspace, W::LinearSubspace;
                                        p = nothing, complex_twist = :auto,
                                        rng = Random.Xoshiro())

Creates a homotopy ``H(v,t) = F(γ(t)v)`` where ``γ(t)`` is a family of linear subspaces
such that ``γ(1) = V`` and ``γ(0) = W``.
Here ``γ(t)`` is the geodesic between ``V`` and ``W`` in the Grassmannian after embedding ``V`` and ``W`` in projective space
via ``x ↦ [x; 1]``. The homotopy has one more equation, which says that the last coordinate of the embedded point is one.
This is useful for homogeneous systems, and if the base points of ``V`` and ``W`` are far apart.
See also [`LinearSubspace`](@ref) and [`geodesic`](@ref) and the references therein.

The options are the same as for [`ExtrinsicSubspaceHomotopy`](@ref).
"""
mutable struct IntrinsicSubspaceProjectiveHomotopy <: AbstractSubspaceHomotopy
    F::ModelKit.InterpretedSystem
    F_target::Union{Nothing, ModelKit.InterpretedSystem}
    p_fixed::Union{Nothing, Vector{ComplexF64}}
    V::LinearSubspace
    W::LinearSubspace
    m::Int
    n::Int
    kp1::Int              # k + 1
    complex_twist::Symbol
    arc_alpha::Float64
    Q_cos::Matrix{ComplexF64}     # (n+1) × (k+1)
    Q_sin::Matrix{ComplexF64}     # (n+1) × (k+1)
    Θ::Vector{Float64}            # k+1
    γ_start::Matrix{ComplexF64}   # (n+1) × (k+1)
    work::_SubspaceWork{ComplexF64}
    batch::Union{Nothing, _HomotopyBatch{_SubspaceWork}}
    version::Base.RefValue{Int}
    geo_scratch::_GrassmannScratch
end

@inline _subspace_row_wise(::IntrinsicSubspaceProjectiveHomotopy) = Val(false)
@inline _subspace_frame_data(H::IntrinsicSubspaceProjectiveHomotopy) =
    (H.Q_cos, H.Q_sin, H.Θ, nothing, nothing)
@inline _make_subspace_work(::Type{T}, H::IntrinsicSubspaceProjectiveHomotopy, p_vec) where {T} =
    _SubspaceWork(T, H.n + 1, H.kp1, 0, H.n, H.m, H.m, H.n, H.n, p_vec)

function _compute_subspace_geodesic!(
        H::IntrinsicSubspaceProjectiveHomotopy, V::LinearSubspace,
        W::LinearSubspace, rng::Random.AbstractRNG
    )
    ambient_dim(V) == H.n && ambient_dim(W) == H.n || throw(
        DimensionMismatch(
            "subspaces must live in ambient dim $(H.n)"
        )
    )
    dim(V) + 1 == H.kp1 && dim(W) + 1 == H.kp1 || throw(
        DimensionMismatch(
            "subspaces must have dim $(H.kp1 - 1)"
        )
    )
    if H.version[] > 0 && V === H.V && W === H.W
        return H
    end
    need_arc = _need_complex_arc(W.Y_proj, V.Y_proj, H.complex_twist, H.kp1)
    same_frame = H.version[] > 0 && H.V.Y_proj == V.Y_proj && H.W.Y_proj == W.Y_proj
    H.V = V; H.W = W
    if !same_frame
        sc = H.geo_scratch
        Ac, Bc = sc.Ac, sc.Bc
        @inbounds for idx in eachindex(Ac)
            Ac[idx] = ComplexF64(W.Y_proj[idx])
            Bc[idx] = ComplexF64(V.Y_proj[idx])
        end
        _grassmannian_svd!(H.Q_cos, H.Q_sin, H.Θ, nothing, nothing, Ac, Bc, sc)
        copyto!(H.γ_start, sc.BV)
    end
    max_θ = isempty(H.Θ) ? 0.0 : maximum(H.Θ)
    H.arc_alpha = (need_arc && max_θ > 1.0e-13) ? (rand(rng, Bool) ? 0.17 : -0.17) : 0.0
    H.version[] += 1
    return H
end

function IntrinsicSubspaceProjectiveHomotopy(
        F_in, V::LinearSubspace, W::LinearSubspace;
        p = nothing, complex_twist::Symbol = :auto, rng::Random.AbstractRNG = Random.Xoshiro(),
    )
    F, p_fixed = _prepare_subspace_base(F_in, p)
    m, n = size(F)
    k = dim(V)
    kp1 = k + 1
    ambient_dim(V) == n && ambient_dim(W) == n || throw(
        DimensionMismatch(
            "subspace ambient dim must equal nvariables(F) = $n"
        )
    )
    dim(W) == k || throw(
        DimensionMismatch(
            "start and target subspaces must have the same dim ($k vs $(dim(W)))"
        )
    )
    m + 1 >= kp1 || throw(
        ArgumentError(
            "projective intrinsic system ($(m + 1)) × $kp1 is underdetermined"
        )
    )
    H = IntrinsicSubspaceProjectiveHomotopy(
        F, nothing, p_fixed,
        V, W, m, n, kp1, complex_twist, 0.0,
        zeros(ComplexF64, n + 1, kp1), zeros(ComplexF64, n + 1, kp1), zeros(Float64, kp1),
        zeros(ComplexF64, n + 1, kp1),
        _SubspaceWork(ComplexF64, n + 1, kp1, 0, n, m, m, n, n, p_fixed),
        nothing, Ref(0), _GrassmannScratch(n + 1, kp1),
    )
    return _compute_subspace_geodesic!(H, V, W, rng)
end

function _get_target_system(H::IntrinsicSubspaceProjectiveHomotopy)
    ft = H.F_target
    if ft === nothing
        ft = _build_intrinsic_target_base(H.F, H.kp1, H.p_fixed, true)
        H.F_target = ft
    end
    return ft
end

Base.size(H::IntrinsicSubspaceProjectiveHomotopy) = (H.m + 1, H.kp1)
target_system_and_params(H::IntrinsicSubspaceProjectiveHomotopy) = (_get_target_system(H), vec(H.Q_cos))

function worker_homotopy(H::IntrinsicSubspaceProjectiveHomotopy)
    return IntrinsicSubspaceProjectiveHomotopy(
        worker_system(H.F), H.F_target === nothing ? nothing : worker_system(H.F_target), H.p_fixed,
        H.V, H.W, H.m, H.n, H.kp1, H.complex_twist, H.arc_alpha,
        copy(H.Q_cos), copy(H.Q_sin), copy(H.Θ), copy(H.γ_start),
        _make_subspace_work(ComplexF64, H, H.p_fixed), nothing, Ref(H.version[]),
        _GrassmannScratch(H.n + 1, H.kp1),
    )
end

function _sync_subspace_aux!(aux::_SubspaceExtAux{E}, H::IntrinsicSubspaceProjectiveHomotopy) where {E}
    aux.version == H.version[] && return aux
    aux.M_cos .= convert.(E, H.Q_cos)
    aux.M_sin .= convert.(E, H.Q_sin)
    aux.Θ .= convert.(E, H.Θ)
    aux.version = H.version[]
    return aux
end

function _subspace_eval_and_jac!(
        u::Vector{T}, U::Matrix{T},
        H::IntrinsicSubspaceProjectiveHomotopy, v::AbstractVector, work::_SubspaceWork{T}
    ) where {T}
    ch = _compose_amb!(work.x_amb, work.G0, nothing, v, H.n, H.kp1)
    ModelKit.evaluate_and_jacobian!(work.uF, work.UF, H.F, work.x_amb, work.p)
    @inbounds for i in 1:H.m
        u[i] = work.uF[i]
    end
    @inbounds u[H.m + 1] = ch
    return _intrinsic_jac_mul!(U, work.UF, work.G0, H.m, H.n, H.kp1, true)
end

function _subspace_eval!(
        u::Vector{T}, H::IntrinsicSubspaceProjectiveHomotopy,
        v::AbstractVector, work::_SubspaceWork{T}
    ) where {T}
    ch = _compose_amb!(work.x_amb, work.G0, nothing, v, H.n, H.kp1)
    ModelKit.evaluate!(work.uF, H.F, work.x_amb, work.p)
    @inbounds for i in 1:H.m
        u[i] = work.uF[i]
    end
    @inbounds u[H.m + 1] = ch
    return nothing
end

function _subspace_taylor!(
        u::Vector{T}, ::Val{K}, H::IntrinsicSubspaceProjectiveHomotopy,
        tx, work::_SubspaceWork{T}; incremental::Bool = false
    ) where {K, T}
    ch = _fill_tx_amb!(
        work.tx_amb.data, Val(K), tx.data,
        work.G0, work.G1, work.G2, work.G3, nothing, work.v1, work.v2, H.n, H.kp1
    )
    ModelKit.taylor!(work.uF, Val(K), H.F, work.tx_amb, work.p; incremental)
    @inbounds for i in 1:H.m
        u[i] = work.uF[i]
    end
    @inbounds u[H.m + 1] = ch
    return nothing
end

##########################################################################
## Coordinate Maps (`start_coordinates`, `target_extrinsic`)
##########################################################################

start_coordinates(::ExtrinsicSubspaceHomotopy, x::AbstractVector) = Vector{ComplexF64}(x)
target_extrinsic(::ExtrinsicSubspaceHomotopy, x::AbstractVector) = Vector{ComplexF64}(x)
target_extrinsic(::ExtrinsicSubspaceHomotopy, x::Vector{ComplexDF64}) = copy(x)
target_extrinsic(::ExtrinsicSubspaceHomotopy, x::Vector{ComplexQD}) = copy(x)

start_coordinates(H::IntrinsicSubspaceHomotopy, x::AbstractVector) =
    H.γ_start' * (ComplexF64.(x) .- H.u0_V)
target_extrinsic(H::IntrinsicSubspaceHomotopy, v::AbstractVector) =
    H.u0_W .+ H.Q_cos * ComplexF64.(v)
target_extrinsic(H::IntrinsicSubspaceHomotopy, v::Vector{E}) where {E <: Union{ComplexDF64, ComplexQD}} =
    convert.(E, H.u0_W) .+ convert.(E, H.Q_cos) * v

function start_coordinates(H::IntrinsicSubspaceProjectiveHomotopy, x::AbstractVector)
    xh = Vector{ComplexF64}(undef, H.n + 1)
    @inbounds for i in 1:H.n
        xh[i] = ComplexF64(x[i])
    end
    xh[H.n + 1] = one(ComplexF64)
    return H.γ_start' * xh
end

function _proj_target_extrinsic(
        ::Type{E}, H::IntrinsicSubspaceProjectiveHomotopy,
        v::AbstractVector
    ) where {E}
    x = Vector{E}(undef, H.n)
    denom = zero(E)
    @inbounds for j in 1:H.kp1
        denom += convert(E, H.Q_cos[H.n + 1, j]) * convert(E, v[j])
    end
    inv_d = Float64(abs(denom)) > 1.0e-12 ? inv(denom) : one(E)
    @inbounds for i in 1:H.n
        acc = zero(E)
        for j in 1:H.kp1
            acc += convert(E, H.Q_cos[i, j]) * convert(E, v[j])
        end
        x[i] = acc * inv_d
    end
    return x
end
target_extrinsic(H::IntrinsicSubspaceProjectiveHomotopy, v::AbstractVector) =
    _proj_target_extrinsic(ComplexF64, H, v)
target_extrinsic(
    H::IntrinsicSubspaceProjectiveHomotopy,
    v::Vector{E}
) where {E <: Union{ComplexDF64, ComplexQD}} =
    _proj_target_extrinsic(E, H, v)

##########################################################################
## 4. Factory `linear_subspace_homotopy`
##########################################################################

"""
    linear_subspace_homotopy(F, V::LinearSubspace, W::LinearSubspace;
                             intrinsic = :auto, projective = :auto,
                             p = nothing, complex_twist = :auto,
                             rng = Random.Xoshiro())

Creates a homotopy from ``V`` to ``W``. This is an [`ExtrinsicSubspaceHomotopy`](@ref), an
[`IntrinsicSubspaceHomotopy`](@ref) or an [`IntrinsicSubspaceProjectiveHomotopy`](@ref).

### Options
* `intrinsic = :auto`: If `true`, intrinsic coordinates are used. By default, this is the case if `F` has at least
  `dim(V)` equations and if `1 ≤ dim(V) ≤ n/2`, where `n` is the dimension of the ambient space. For
  homogeneous systems also dimensions up to `n - 2` are possible.
* `projective = :auto`: If `true`, intrinsic coordinates in projective space are used. By default, this is the case if
  `F` is homogeneous, and it can be the case if the base points of ``V`` and ``W`` are far apart. This option has no
  effect for extrinsic coordinates.

The options `p` and `complex_twist` are the same as for [`ExtrinsicSubspaceHomotopy`](@ref).
"""
function linear_subspace_homotopy(
        F_in,
        V::LinearSubspace,
        W::LinearSubspace;
        intrinsic::Union{Bool, Symbol} = :auto,
        projective::Union{Bool, Symbol} = :auto,
        p = nothing,
        complex_twist::Symbol = :auto,
        rng::Random.AbstractRNG = Random.Xoshiro(),
    )
    intrinsic in (true, false, :auto) ||
        throw(ArgumentError("intrinsic must be true, false, or :auto, got $intrinsic"))
    projective in (true, false, :auto) ||
        throw(ArgumentError("projective must be true, false, or :auto, got $projective"))
    F, _ = _prepare_subspace_base(F_in, p)
    m, n = size(F)
    k = dim(V)
    is_hom = ModelKit.is_homogeneous(F.system)
    use_intr = if intrinsic === :auto
        k >= 1 && m >= k && (k <= div(n, 2) || (is_hom && k <= n - 2))
    else
        intrinsic::Bool
    end
    use_intr || return ExtrinsicSubspaceHomotopy(F, V, W; p, complex_twist, rng)
    use_proj = if projective === :auto
        if is_hom
            true
        else
            if _large_subspace_shift(V, W) && real(LinearAlgebra.dot(ComplexF64.(V.u0), ComplexF64.(W.u0))) >= 0.0
                g_chk = grassmannian_svd(ComplexF64.(W.Y_proj), ComplexF64.(V.Y_proj))
                np1 = n + 1
                end_min = min(
                    LinearAlgebra.norm(@view V.Y_proj[np1, :]),
                    LinearAlgebra.norm(@view W.Y_proj[np1, :]),
                )
                safe_proj = end_min > 0.0
                if safe_proj
                    for c_s in (0.25, 0.5, 0.75)
                        bn2 = 0.0
                        for j in 1:size(g_chk.Q_cos, 2)
                            sj, cj = sincos(c_s * g_chk.Θ[j])
                            bn2 += abs2(g_chk.Q_cos[np1, j] * cj + g_chk.Q[np1, j] * sj)
                        end
                        if sqrt(bn2) < 0.25 * end_min
                            safe_proj = false
                            break
                        end
                    end
                end
                safe_proj
            else
                false
            end
        end
    else
        projective::Bool
    end
    return use_proj ?
        IntrinsicSubspaceProjectiveHomotopy(F, V, W; p, complex_twist, rng) :
        IntrinsicSubspaceHomotopy(F, V, W; p, complex_twist, rng)
end

function _large_subspace_shift(V, W)
    nV = LinearAlgebra.norm(V.u0)
    nW = LinearAlgebra.norm(W.u0)
    return max(nV, nW) > 1.0e2 * max(1.0, min(nV, nW)) || LinearAlgebra.norm(V.u0 .- W.u0) > 1.0e3
end

export set_subspaces!
"""
    set_subspaces!(H, start::LinearSubspace, target::LinearSubspace)

Update the homotopy `H` to track from the linear subspace `start` to `target`.
"""
function set_subspaces!(H::AbstractSubspaceHomotopy, V::LinearSubspace, W::LinearSubspace; kwargs...)
    retarget_subspaces!(H, V, W; kwargs...)
    return H
end
