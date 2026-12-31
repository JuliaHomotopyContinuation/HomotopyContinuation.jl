# Parameter storage, evaluation and Taylor coefficients for packed paths.
# The workspace owns the buffers. The homotopy determines their contents.

const _SLOPE_GEN_COUNTER = Threads.Atomic{Int}(0)

# A homotopy worker can alternate between widths. Allocate each buffer
# only when that width is first used, and keep it private to the worker.
mutable struct _HomotopyBatch{B}
    two::Union{Nothing, B}
    four::Union{Nothing, B}
    eight::Union{Nothing, B}
end
@inline _batch_field(::Type{ComplexVec{2}}) = :two
@inline _batch_field(::Type{ComplexVec{4}}) = :four
@inline _batch_field(::Type{ComplexVec{8}}) = :eight

function _init_batch_work!(build, W, H, ::Type{B}) where {B}
    H.batch === nothing && (H.batch = _HomotopyBatch{B}(nothing, nothing, nothing))
    T = eltype(W.x8)
    key = _batch_field(T)
    getfield(H.batch, key) === nothing && setfield!(H.batch, key, build(T))
    return nothing
end
@inline _batch_work(W, H) = _batch_work(H.batch, eltype(W.x8))
@inline _batch_work(cache::_HomotopyBatch{B}, ::Type{T}) where {B, T} =
    getfield(cache, _batch_field(T))::B{T}

function can_batch_track(H::ParameterHomotopy, options::TrackerOptions)
    H.path in (:linear, :arc, :geometric) || return false
    F_int = batch_eval_system(H.F)
    F_int === nothing && return false
    options.residual === :double_double && return false
    options.predictor_order == 3 || return false
    m, n = size(F_int)
    n ≥ 1 && m ≥ n || return false
    if m > n
        return n ≤ BATCH_MAX_DENSE_N && m ≤ BATCH_MAX_OVERDET_M
    end
    if n ≤ BATCH_MAX_DENSE_N
        return true
    end
    F_int isa ModelKit.InterpretedSystem || return false
    schur_layout(F_int) !== nothing && return true
    bsl = block_schur_layout(F_int)
    bsl !== nothing && length(bsl.globals) ≤ BATCH_MAX_BLOCK_SCHUR_G && return true
    crl = const_row_layout(F_int)
    crl !== nothing && crl.m ≤ BATCH_MAX_DENSE_N && return true
    trl = tri_schur_layout(F_int)
    trl !== nothing && trl.g ≤ BATCH_MAX_DENSE_N && return true
    bl = banded_layout(F_int)
    bl !== nothing && (bl.kl + bl.ku) ≤ BATCH_MAX_DENSE_N && return true
    return !WASM_BUILD && n ≤ BATCH_MAX_SLOT_N && H.F isa ModelKit.InterpretedSystem
end

function init_batch_homotopy!(W::BatchWorkspace, H::ParameterHomotopy)
    np = length(H.p)
    resize!(W.pH, np); copyto!(W.pH, H.p)
    resize!(W.qH, np); copyto!(W.qH, H.q)
    resize!(W.pq, np)
    resize!(W.p_slope_sc, np)
    @inbounds for j in 1:np
        W.pq[j] = H.p[j] - H.q[j]
    end
    W.slope_gen = 0
    W.arc_chord_ready = false
    return nothing
end

function batch_taylor!(
        A::_ArcBatch, H::ParameterHomotopy, order::Val, tx,
        incremental::Bool
    )
    ModelKit.arc_predict!(A.u8, A.tapes, order, tx, A.tp_arc)
    return nothing
end
@inline batch_taylor!(A::_ArcBatch, H::ParameterHomotopy, order::Val, tx; incremental::Bool = false) =
    batch_taylor!(A, H, order, tx, incremental)

@inline function pack_batch_homotopy!(
        A::_ArcBatch, H::ParameterHomotopy,
        ca::Float64, cb::Float64, is_chord::Bool, for_taylor::Bool
    )
    _pack_arc_params!(A, ca, cb, H.bend[], H.arc_weights::Vector{Float64}, for_taylor)
    return nothing
end

# Outlined single-loop parameter packing helpers so LLVM cleanly vectorizes all
# lanes to native SIMD FMAs and aligned vector stores in both JIT and pkgimages.
@noinline function _pack_linear_base!(
        dest::Vector{ComplexVec{N}}, offset::Int,
        base::Vector{ComplexF64}, dq::Vector{ComplexF64},
        s_tup::NTuple{N, Float64},
    ) where {N}
    lanes = Val(N)
    @inbounds for j in eachindex(dq)
        bj = base[j]; dqj = dq[j]
        bjr, bji = real(bj), imag(bj)
        dqr, dqi = real(dqj), imag(dqj)
        dest[offset + j] = ComplexVec(
            ntuple(w -> muladd(s_tup[w], dqr, bjr), lanes),
            ntuple(w -> muladd(s_tup[w], dqi, bji), lanes),
        )
    end
    return dest
end

@noinline function _pack_linear_mixed!(
        dest::Vector{ComplexVec{N}}, offset::Int,
        pH::Vector{ComplexF64}, qH::Vector{ComplexF64}, dq::Vector{ComplexF64},
        s_tup::NTuple{N, Float64}, m_tup::NTuple{N, UInt64},
    ) where {N}
    lanes = Val(N)
    @inbounds for j in eachindex(dq)
        pj = pH[j]; qj = qH[j]; dqj = dq[j]
        pjr_u = reinterpret(UInt64, real(pj)); qjr_u = reinterpret(UInt64, real(qj))
        pji_u = reinterpret(UInt64, imag(pj)); qji_u = reinterpret(UInt64, imag(qj))
        xr = pjr_u ⊻ qjr_u; xi = pji_u ⊻ qji_u
        dqr, dqi = real(dqj), imag(dqj)
        dest[offset + j] = ComplexVec(
            ntuple(w -> muladd(s_tup[w], dqr, reinterpret(Float64, qjr_u ⊻ (xr & m_tup[w]))), lanes),
            ntuple(w -> muladd(s_tup[w], dqi, reinterpret(Float64, qji_u ⊻ (xi & m_tup[w]))), lanes),
        )
    end
    return dest
end

# Fill chord parameters at the remaining chord fractions, matching `set_line!`
# directly into `dest[offset + j]`.
function _pack_batch_params_into!(
        dest::Vector{ComplexVec{N}}, offset::Int,
        W::BatchWorkspace, ca::Float64, cb::Float64, is_chord::Bool
    ) where {N}
    N == _width(W) || throw(DimensionMismatch("invalid parameter batch width"))
    r_buf = W.r_buf
    pq = W.pq
    pH, qH = W.pH, W.qH
    d = ca - cb
    lanes = Val(N)
    return @inbounds begin
        c_tup = ntuple(w -> is_chord ? (cb + r_buf[w] * d) : r_buf[w], lanes)
        fp_tup = ntuple(w -> (c_tup[w] - 1.0)^2 < c_tup[w] * c_tup[w], lanes)
        s_tup = ntuple(w -> ifelse(fp_tup[w], c_tup[w] - 1.0, c_tup[w]), lanes)
        if all(fp_tup)
            return _pack_linear_base!(dest, offset, pH, pq, s_tup)
        elseif !any(fp_tup)
            return _pack_linear_base!(dest, offset, qH, pq, s_tup)
        else
            m_tup = ntuple(w -> fp_tup[w] ? ~UInt64(0) : UInt64(0), lanes)
            return _pack_linear_mixed!(dest, offset, pH, qH, pq, s_tup, m_tup)
        end
    end
end

@inline function _pack_batch_params!(
        W::BatchWorkspace,
        ca::Float64, cb::Float64, is_chord::Bool
    )
    W.p_in_jac = false
    return _pack_batch_params_into!(W.p8, 0, W, ca, cb, is_chord)
end

function _set_chord_slopes!(
        W::BatchWorkspace, H::ParameterHomotopy,
        ca::Float64, cb::Float64, is_chord::Bool
    )
    p_sc = W.p_slope_sc
    d = ca - cb
    pH, qH = W.pH, W.qH
    np = W.np
    if _curved(H)
        d2 = d * d
        α = H.bend[]
        weights = H.arc_weights::Vector{Float64}
        length(W.p_arc) == 2 * np || resize!(W.p_arc, 2 * np)
        length(W.p_arc_perp) == np || resize!(W.p_arc_perp, np)
        length(W.p_arc_bend) == np || resize!(W.p_arc_bend, np)
        length(W.p_arc_quad) == np || resize!(W.p_arc_quad, np)
        p_perp = W.p_arc_perp
        p_bend = W.p_arc_bend
        p_quad = W.p_arc_quad
        @inbounds for j in 1:np
            dqj = W.pq[j]
            dr, di = reim(dqj)
            αj = α * weights[j]
            p_sc[j] = -d * dqj
            p_perp[j] = ComplexF64(αj * di, -αj * dr)
            p_bend[j] = ComplexF64(d * αj * di, -d * αj * dr)
            qval = αj * d2
            p_quad[j] = ComplexF64(-qval * di, qval * dr)
        end
        W.arc_chord_ready = true
    else
        W.arc_chord_ready = false
        @inbounds for j in 1:np
            sl = is_chord ? (-d * W.pq[j]) : (qH[j] - pH[j])
            p_sc[j] = sl
            W.tp_lin.data[2, j] = eltype(W.p8)(sl)
        end
    end
    W.slope_gen = Threads.atomic_add!(_SLOPE_GEN_COUNTER, 1) + 1
    return nothing
end

@inline set_batch_chord!(
    W::BatchWorkspace, H::ParameterHomotopy,
    ca::Float64, cb::Float64, is_chord::Bool
) =
    _set_chord_slopes!(W, H, ca, cb, is_chord)

@noinline function _pack_arc_base!(
        dest::Vector{ComplexVec{N}}, offset::Int,
        base::Vector{ComplexF64}, dq::Vector{ComplexF64}, perp::Vector{ComplexF64},
        s_tup::NTuple{N, Float64}, cv_tup::NTuple{N, Float64},
    ) where {N}
    lanes = Val(N)
    @inbounds for j in eachindex(dq)
        bj = base[j]; dqj = dq[j]; pj = perp[j]
        bjr, bji = real(bj), imag(bj)
        dqr, dqi = real(dqj), imag(dqj)
        pr, pi = real(pj), imag(pj)
        dest[offset + j] = ComplexVec(
            ntuple(w -> muladd(cv_tup[w], pr, muladd(s_tup[w], dqr, bjr)), lanes),
            ntuple(w -> muladd(cv_tup[w], pi, muladd(s_tup[w], dqi, bji)), lanes),
        )
    end
    return dest
end

@noinline function _pack_arc_mixed!(
        dest::Vector{ComplexVec{N}}, offset::Int,
        pH::Vector{ComplexF64}, qH::Vector{ComplexF64},
        dq::Vector{ComplexF64}, perp::Vector{ComplexF64},
        s_tup::NTuple{N, Float64}, cv_tup::NTuple{N, Float64}, m_tup::NTuple{N, UInt64},
    ) where {N}
    lanes = Val(N)
    @inbounds for j in eachindex(dq)
        pj = pH[j]; qj = qH[j]; dqj = dq[j]; pej = perp[j]
        pjr_u = reinterpret(UInt64, real(pj)); qjr_u = reinterpret(UInt64, real(qj))
        pji_u = reinterpret(UInt64, imag(pj)); qji_u = reinterpret(UInt64, imag(qj))
        xr = pjr_u ⊻ qjr_u; xi = pji_u ⊻ qji_u
        dqr, dqi = real(dqj), imag(dqj)
        per, pei = real(pej), imag(pej)
        dest[offset + j] = ComplexVec(
            ntuple(
                w -> muladd(
                    cv_tup[w], per,
                    muladd(s_tup[w], dqr, reinterpret(Float64, qjr_u ⊻ (xr & m_tup[w])))
                ), lanes
            ),
            ntuple(
                w -> muladd(
                    cv_tup[w], pei,
                    muladd(s_tup[w], dqi, reinterpret(Float64, qji_u ⊻ (xi & m_tup[w])))
                ), lanes
            ),
        )
    end
    return dest
end

@noinline function _pack_arc_p1!(
        dest::Vector{ComplexVec{N}}, offset::Int,
        s::Vector{ComplexF64}, bend::Vector{ComplexF64},
        z_tup::NTuple{N, Float64},
    ) where {N}
    lanes = Val(N)
    @inbounds for j in eachindex(s)
        sj = s[j]; bj = bend[j]
        sr, si = real(sj), imag(sj)
        br, bi = real(bj), imag(bj)
        dest[offset + j] = ComplexVec(
            ntuple(w -> muladd(z_tup[w], br, sr), lanes),
            ntuple(w -> muladd(z_tup[w], bi, si), lanes),
        )
    end
    return dest
end

function _pack_arc_params_into!(
        dest::Vector{ComplexVec{N}}, offset::Int,
        W::BatchWorkspace, ca::Float64, cb::Float64
    ) where {N}
    N == _width(W) || throw(DimensionMismatch("invalid parameter batch width"))
    r_buf = W.r_buf
    d = ca - cb
    lanes = Val(N)
    return @inbounds begin
        c_tup = ntuple(w -> r_buf[w] == 1.0 ? ca : muladd(r_buf[w], d, cb), lanes)
        fp_tup = ntuple(w -> c_tup[w] > 0.5, lanes)
        s_tup = ntuple(w -> ifelse(fp_tup[w], c_tup[w] - 1.0, c_tup[w]), lanes)
        cv_tup = ntuple(w -> c_tup[w] * (1.0 - c_tup[w]), lanes)
        if all(fp_tup)
            return _pack_arc_base!(dest, offset, W.pH, W.pq, W.p_arc_perp, s_tup, cv_tup)
        elseif !any(fp_tup)
            return _pack_arc_base!(dest, offset, W.qH, W.pq, W.p_arc_perp, s_tup, cv_tup)
        else
            m_tup = ntuple(w -> fp_tup[w] ? ~UInt64(0) : UInt64(0), lanes)
            return _pack_arc_mixed!(dest, offset, W.pH, W.qH, W.pq, W.p_arc_perp, s_tup, cv_tup, m_tup)
        end
    end
end

function _pack_arc_p1_from_r!(W::BatchWorkspace{N}, ca::Float64, cb::Float64) where {N}
    r_buf = W.r_buf
    d = ca - cb
    lanes = Val(N)
    z_tup = @inbounds ntuple(
        w -> 2.0 * (r_buf[w] == 1.0 ? ca : muladd(r_buf[w], d, cb)) - 1.0, lanes
    )
    _pack_arc_p1!(W.p_arc, W.np, W.p_slope_sc, W.p_arc_bend, z_tup)
    return nothing
end

@inline function _can_fast_arc_predictor(W::BatchWorkspace)::Bool
    F_sys = W.F_sys
    F_sys === nothing && return false
    seq = F_sys.cache.f64.eval.sequence
    return W.arc_chord_ready && W.slope_gen > 0 && (seq.is_poly_ops || seq.is_rat_ops)
end

# Curved edges carry per-coordinate quadratic arc weights `_arc_weight(j)`.
# Compute the arc scalars once per path. The width is known at compile time.
function _pack_arc_params!(W, ca, cb, α, weights::Vector{Float64}, for_taylor::Bool = false)
    d = ca - cb
    d2 = d * d
    r = W.r_buf
    lanes = Val(_width(W))
    c = ntuple(w -> @inbounds(r[w] == 1.0 ? ca : muladd(r[w], d, cb)), lanes)
    fp = ntuple(w -> c[w] > 0.5, lanes)
    s = ntuple(w -> ifelse(fp[w], c[w] - 1, c[w]), lanes)
    v = ntuple(w -> 1 - c[w], lanes)
    z = ntuple(w -> 2c[w] - 1, lanes)
    tp = W.tp_arc.data
    @inbounds for j in eachindex(W.pq)
        αj = α * weights[j]
        pr, pi = reim(W.pH[j])
        qr, qi = reim(W.qH[j])
        dr, di = reim(W.pq[j])
        y = ntuple(w -> αj * c[w] * v[w], lanes)
        vr = ntuple(w -> ifelse(fp[w], pr, qr) + (s[w] * dr + y[w] * di), lanes)
        vi = ntuple(w -> ifelse(fp[w], pi, qi) + (s[w] * di - y[w] * dr), lanes)
        W.p8[j] = ComplexVec(vr, vi)
        if for_taylor
            sli = ntuple(w -> -d * αj * z[w], lanes)
            sr = ntuple(w -> -d * dr - sli[w] * di, lanes)
            si = ntuple(w -> -d * di + sli[w] * dr, lanes)
            qval = αj * d2
            tp[1, j] = W.p8[j]
            tp[2, j] = ComplexVec(sr, si)
            tp[3, j] = ComplexVec{_width(W)}(ComplexF64(-qval * di, qval * dr))
            tp[4, j] = zero(eltype(tp))
        end
    end
    return W.p8
end

@inline function _geo_param_lane(pj::ComplexF64, qj::ComplexF64, Lj::ComplexF64, cw::Float64)
    cw == 1.0 && return pj
    cw == 0.0 && return qj
    if cw <= 0.5
        z = cw * Lj
        return abs2(z) < 0.01 ? (qj + qj * expm1(z)) : (qj * exp(z))
    else
        z = (cw - 1.0) * Lj
        return abs2(z) < 0.01 ? (pj + pj * expm1(z)) : (pj * exp(z))
    end
end

function _pack_geo_taylor_from_p8!(
        W::BatchWorkspace, H::ParameterHomotopy,
        ca::Float64, cb::Float64
    )
    d = ca - cb
    p8 = W.p8
    tp = W.tp_arc.data
    geo, L, pq = H.geo, H.L, W.pq
    z = zero(eltype(p8))
    @inbounds for j in eachindex(pq)
        a8 = p8[j]
        tp[1, j] = a8
        if geo[j]
            b = -d * L[j]
            b2 = 0.5 * (b * b)
            b3 = (1.0 / 6.0) * (b * (b * b))
            tp[2, j] = ModelKit.op_mul(b, a8)
            tp[3, j] = ModelKit.op_mul(b2, a8)
            tp[4, j] = ModelKit.op_mul(b3, a8)
        else
            tp[2, j] = eltype(p8)(-d * pq[j])
            tp[3, j] = z
            tp[4, j] = z
        end
    end
    return nothing
end

# Keep the lane evaluations explicit. Replacing them with a tuple map
# can change the rounding of the Taylor coefficients on ARM.
@inline function _geo_param_lanes(p, q, L, c::NTuple{N, Float64}) where {N}
    a1 = _geo_param_lane(p, q, L, c[1])
    a2 = _geo_param_lane(p, q, L, c[2])
    N == 2 && return ComplexVec((real(a1), real(a2)), (imag(a1), imag(a2)))
    a3 = _geo_param_lane(p, q, L, c[3])
    a4 = _geo_param_lane(p, q, L, c[4])
    N == 4 && return ComplexVec(
        (real(a1), real(a2), real(a3), real(a4)),
        (imag(a1), imag(a2), imag(a3), imag(a4))
    )
    a5 = _geo_param_lane(p, q, L, c[5])
    a6 = _geo_param_lane(p, q, L, c[6])
    a7 = _geo_param_lane(p, q, L, c[7])
    a8 = _geo_param_lane(p, q, L, c[8])
    return ComplexVec(
        (real(a1), real(a2), real(a3), real(a4), real(a5), real(a6), real(a7), real(a8)),
        (imag(a1), imag(a2), imag(a3), imag(a4), imag(a5), imag(a6), imag(a7), imag(a8)),
    )
end

function _pack_geo_params!(
        W::BatchWorkspace, H::ParameterHomotopy,
        ca::Float64, cb::Float64, is_chord::Bool, for_taylor::Bool
    )
    d = ca - cb
    r = W.r_buf
    lanes = Val(_width(W))
    c = ntuple(w -> @inbounds(is_chord ? (r[w] == 1.0 ? ca : muladd(r[w], d, cb)) : r[w]), lanes)
    c1 = c[1]
    all_same = all(==(c1), c)
    pH, qH, pq = W.pH, W.qH, W.pq
    geo, L = H.geo, H.L
    p8 = W.p8
    tp = W.tp_arc.data
    z = zero(eltype(p8))
    @inbounds for j in eachindex(pq)
        pj = pH[j]; qj = qH[j]
        if geo[j]
            Lj = L[j]
            a8 = if all_same
                eltype(p8)(_geo_param_lane(pj, qj, Lj, c1))
            else
                _geo_param_lanes(pj, qj, Lj, c)
            end
            p8[j] = a8
            if for_taylor
                b = -d * Lj
                b2 = 0.5 * (b * b)
                b3 = (1.0 / 6.0) * (b * (b * b))
                tp[1, j] = a8
                tp[2, j] = ModelKit.op_mul(b, a8)
                tp[3, j] = ModelKit.op_mul(b2, a8)
                tp[4, j] = ModelKit.op_mul(b3, a8)
            end
        else
            dq = pq[j]
            a8 = if all_same
                fp = (c1 - 1.0)^2 < c1 * c1
                eltype(p8)((fp ? pj : qj) + (fp ? c1 - 1.0 : c1) * dq)
            else
                pjr, pji = reim(pj); qjr, qji = reim(qj); dqr, dqi = reim(dq)
                let pjr = pjr, pji = pji, qjr = qjr, qji = qji, dqr = dqr, dqi = dqi
                    ComplexVec(
                        ntuple(
                            w -> begin
                                cw = c[w]; fpw = (cw - 1.0)^2 < cw * cw
                                muladd(ifelse(fpw, cw - 1.0, cw), dqr, ifelse(fpw, pjr, qjr))
                            end, lanes
                        ),
                        ntuple(
                            w -> begin
                                cw = c[w]; fpw = (cw - 1.0)^2 < cw * cw
                                muladd(ifelse(fpw, cw - 1.0, cw), dqi, ifelse(fpw, pji, qji))
                            end, lanes
                        ),
                    )
                end
            end
            p8[j] = a8
            if for_taylor
                tp[1, j] = a8
                tp[2, j] = eltype(p8)(-d * dq)
                tp[3, j] = z
                tp[4, j] = z
            end
        end
    end
    return p8
end

@inline function pack_batch_homotopy!(
        W::BatchWorkspace, H::ParameterHomotopy,
        ca::Float64, cb::Float64, is_chord::Bool, for_taylor::Bool
    )
    W.p_in_jac = false
    if _curved(H)
        if W.arc_chord_ready
            if !for_taylor
                _pack_arc_params_into!(W.p8, 0, W, ca, cb)
            elseif _can_fast_arc_predictor(W)
                _pack_arc_params_into!(W.p_arc, 0, W, ca, cb)
                _pack_arc_p1_from_r!(W, ca, cb)
            else
                _pack_arc_params!(W, ca, cb, H.bend[], H.arc_weights::Vector{Float64}, true)
            end
        else
            _pack_arc_params!(W, ca, cb, H.bend[], H.arc_weights::Vector{Float64}, for_taylor)
        end
        return nothing
    elseif H.path === :geometric
        _pack_geo_params!(W, H, ca, cb, is_chord, for_taylor)
        return nothing
    end
    _pack_batch_params!(W, ca, cb, is_chord)
    F_sys = W.F_sys
    if for_taylor && !(
            F_sys !== nothing &&
                (F_sys.cache.f64.eval.sequence.is_poly_ops || F_sys.cache.f64.eval.sequence.is_rat_ops)
        )
        @inbounds for j in 1:W.np
            W.tp_lin.data[1, j] = W.p8[j]
        end
    end
    return nothing
end

@inline function batch_eval_and_jac!(W::BatchWorkspace, H::ParameterHomotopy)
    F_sys = W.F_sys
    if F_sys !== nothing && W.scale_c === nothing
        jac = ModelKit.tapes(F_sys.cache, typeof(W.p8)).jac
        ModelKit.execute!(W.u8, W.U8, jac, W.x8, W.p8; structural_zeros_clean = true)
    elseif F_sys !== nothing
        ModelKit.evaluate_and_jacobian!(W.u8, W.U8, F_sys, W.x8, W.p8)
    else
        ModelKit.evaluate_and_jacobian!(W.u8, W.U8, batch_eval_system(H.F), W.x8, W.p8)
    end
    return nothing
end

# Non-polynomial curved-arc fallback for `InterpretedSystem` isolated behind `@cold` so
# polynomial curved-arc batch tracking never compiles `execute_taylor_tape_poly!` for SIMD.
@noinline function _batch_taylor_arc_fallback!(
        W::BatchWorkspace, F_sys::ModelKit.InterpretedSystem, K::Int, incremental::Bool
    )
    if K == 1
        ModelKit.taylor!(W.u8, Val(1), F_sys, W.tx1, W.tp_arc, incremental, true)
    elseif K == 2
        ModelKit.taylor!(W.u8, Val(2), F_sys, W.tx2, W.tp_arc, incremental, true)
    else
        ModelKit.taylor!(W.u8, Val(3), F_sys, W.tx3, W.tp_arc, incremental, true)
    end
    return nothing
end

# Separate curved-arc SIMD Taylor evaluation behind a runtime barrier so straight-line
# parameter batch tracking does not eagerly compile curved-arc kernels during precompile.
@noinline function _batch_taylor_arc!(
        W::BatchWorkspace, H::ParameterHomotopy, K::Int, incremental::Bool
    )
    F_sys = W.F_sys
    if F_sys !== nothing
        seq = F_sys.cache.f64.eval.sequence
        if _curved(H) && _can_fast_arc_predictor(W)
            tape = ModelKit.arc_predictor_tape(F_sys.cache, eltype(W.p8))
            tag = (objectid(W), W.slope_gen)
            if K == 1
                ModelKit.execute_arc_predictor_fast!(
                    W.u8, Val(1), tape, W.tx1, W.p_arc, W.p_arc_quad, tag, incremental
                )
            elseif K == 2
                ModelKit.execute_arc_predictor_fast!(
                    W.u8, Val(2), tape, W.tx2, W.p_arc, W.p_arc_quad, tag, incremental
                )
            else
                ModelKit.execute_arc_predictor_fast!(
                    W.u8, Val(3), tape, W.tx3, W.p_arc, W.p_arc_quad, tag, incremental
                )
            end
        elseif seq.is_poly_ops
            t = ModelKit.tapes(F_sys.cache, typeof(W.p8))
            if K == 1
                ModelKit.arc_predict!(W.u8, t, Val(1), W.tx1, W.tp_arc)
            elseif K == 2
                ModelKit.arc_predict!(W.u8, t, Val(2), W.tx2, W.tp_arc)
            else
                ModelKit.arc_predict!(W.u8, t, Val(3), W.tx3, W.tp_arc)
            end
        else
            @cold _batch_taylor_arc_fallback!(W, F_sys, K, incremental)::Nothing
        end
    elseif !WASM_BUILD && W.F_int isa OpaqueSystem
        F_op = W.F_int::OpaqueSystem
        if K == 1
            ModelKit.taylor!(W.u8, Val(1), F_op, W.tx1, W.tp_arc, incremental, true)
        elseif K == 2
            ModelKit.taylor!(W.u8, Val(2), F_op, W.tx2, W.tp_arc, incremental, true)
        else
            ModelKit.taylor!(W.u8, Val(3), F_op, W.tx3, W.tp_arc, incremental, true)
        end
    else
        F_ev = W.F_int
        if K == 1
            ModelKit.taylor!(W.u8, Val(1), F_ev, W.tx1, W.tp_arc; incremental)
        elseif K == 2
            ModelKit.taylor!(W.u8, Val(2), F_ev, W.tx2, W.tp_arc; incremental)
        else
            ModelKit.taylor!(W.u8, Val(3), F_ev, W.tx3, W.tp_arc; incremental)
        end
    end
    return nothing
end

@noinline function _batch_taylor_lin_fallback!(
        W::BatchWorkspace, F_sys::ModelKit.InterpretedSystem, ::Val{K}, tx, incremental::Bool
    ) where {K}
    ModelKit.taylor!(W.u8, Val(K), F_sys, tx, W.tp_lin, incremental, true)
    return nothing
end

@inline function _batch_taylor_param!(
        W::BatchWorkspace, H::ParameterHomotopy, F_sys::ModelKit.InterpretedSystem,
        ::Val{K}, tx, incremental::Bool
    ) where {K}
    if _curved(H) || H.path === :geometric
        @cold _batch_taylor_arc!(W, H, K, incremental)::Nothing
    else
        tape = ModelKit.predictor_tape(F_sys.cache, eltype(W.p8))
        if W.slope_gen > 0 && (tape.sequence.is_poly_ops || tape.sequence.is_rat_ops)
            if W.p_in_jac
                jac = ModelKit.tapes(F_sys.cache, typeof(W.p8)).jac
                p0_off = first(jac.sequence.parameters_range) - 1
                ModelKit.execute_linear_predictor_fast!(
                    W.u8, Val(K), tape, tx, jac.tape,
                    W.p_slope_sc, (objectid(W), W.slope_gen), incremental, p0_off
                )
            else
                ModelKit.execute_linear_predictor_fast!(
                    W.u8, Val(K), tape, tx, W.p8,
                    W.p_slope_sc, (objectid(W), W.slope_gen), incremental, 0
                )
            end
        else
            @cold _batch_taylor_lin_fallback!(W, F_sys, Val(K), tx, incremental)::Nothing
        end
    end
    return nothing
end
@inline function _batch_taylor_param!(
        W::BatchWorkspace, H::ParameterHomotopy, F_ev,
        ::Val{K}, tx, incremental::Bool
    ) where {K}
    if _curved(H) || H.path === :geometric
        ModelKit.taylor!(W.u8, Val(K), F_ev, tx, W.tp_arc, incremental, true)
    else
        ModelKit.taylor!(W.u8, Val(K), F_ev, tx, W.tp_lin, incremental, true)
    end
    return nothing
end
@inline batch_taylor!(W::BatchWorkspace, H::ParameterHomotopy, V::Val{K}, tx, incremental::Bool) where {K} =
    _batch_taylor_param!(W, H, batch_eval_system(H.F), V, tx, incremental)
@inline batch_taylor!(W::BatchWorkspace, H::ParameterHomotopy, V::Val{K}, tx; incremental::Bool = false) where {K} =
    batch_taylor!(W, H, V, tx, incremental)

# The Jacobian tape can own the only copy of the current parameters.
# Repeated chord corrections may reuse the previous transfer to the value tape.
@inline function _batch_values!(A::_ArcBatch, u, x, first_call)
    ModelKit.execute!(u, A.tapes.eval, x, A.p8)
    return nothing
end

@inline function _batch_values!(W::BatchWorkspace, u, x, first_call)
    F_sys = W.F_sys
    if !(_is_param_homotopy(W.homotopy) && F_sys !== nothing)
        @static if !WASM_BUILD
            ptr = W.vtable.eval_values
            if ptr != C_NULL
                H = W.homotopy
                GC.@preserve W H u x ccall(
                    ptr, Cvoid,
                    (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Bool),
                    pointer_from_objref(W), H.inner_ptr,
                    pointer_from_objref(u), pointer_from_objref(x), first_call
                )
                return nothing
            end
        end
        ModelKit.evaluate!(u, W.F_int, x, W.p8)
        return nothing
    end
    t8 = ModelKit.tapes(F_sys.cache, typeof(W.p8))
    ev = t8.eval
    if W.p_in_jac
        jac = t8.jac
        pr_j = jac.sequence.parameters_range
        if !WASM_BUILD && ev.fused !== nothing && !ev.sequence.has_param_stage && !ev.sequence.has_t_stage
            if first_call
                pr_e = ev.sequence.parameters_range
                copyto!(ev.tape, first(pr_e), jac.tape, first(pr_j), length(pr_e))
            end
            ModelKit.execute_preloaded_p!(u, nothing, ev, x)
            return nothing
        end
        copyto!(W.p8, 1, jac.tape, first(pr_j), length(pr_j))
        W.p_in_jac = false
    end
    ModelKit.execute!(u, ev, x, W.p8)
    return nothing
end

@inline function batch_eval_chord!(W::_BatchBuffers, first_call::Bool = true)
    _batch_values!(W, W.u8, W.x8, first_call)
    W isa BatchWorkspace && _scale_u!(W)
    return nothing
end

@inline batch_eval_probe!(W::_BatchBuffers, u, x) = _batch_values!(W, u, x, true)

@inline _incremental_batch_rows(W::BatchWorkspace) =
    _is_param_homotopy(W.homotopy) && W.F_sys !== nothing
@inline _incremental_batch_rows(::_ArcBatch) = true

@inline function _prepare_batch_taylor!(W, ca, cb, is_chord, is_init, first_slot)
    H, r_buf = W.homotopy, W.r_buf
    slots, batch_ids, lanes = W.slots, W.batch_ids, W.conv_lanes
    # The linear parameter interpreter reads only row k on incremental pass k.
    # Curved parameter homotopies fill all four rows of W.tp_arc.
    incremental_rows = _incremental_batch_rows(W)
    if incremental_rows && !_is_curved_param(H)
        # `_fire_newton!` / `_fire_init!` already packed valid parameters for every
        # lane in `W.p8` (or `jac.tape` when `W.p_in_jac`). Only non-polynomial tapes
        # read `W.tp_lin.data[1, :]`.
        F_sys = W isa BatchWorkspace ? (W.F_sys::ModelKit.InterpretedSystem) : W.F_int
        if !(F_sys.cache.f64.eval.sequence.is_poly_ops || F_sys.cache.f64.eval.sequence.is_rat_ops)
            @inbounds for j in eachindex(W.p8)
                W.tp_lin.data[1, j] = W.p8[j]
            end
        end
    elseif incremental_rows && W isa BatchWorkspace && _is_arc_param(H) && _can_fast_arc_predictor(W)
        # `_fire_newton!` / `_fire_init!` already packed valid `p0` for every lane in
        # `W.p8` (or `jac.tape` when `W.p_in_jac`) matching `W.r_buf`; reuse `p0` and
        # only compute the affine `p1` slice into `W.p_arc`.
        if W.p_in_jac
            jac = ModelKit.tapes((W.F_sys::ModelKit.InterpretedSystem).cache, typeof(W.p8)).jac
            copyto!(W.p_arc, 1, jac.tape, first(jac.sequence.parameters_range), W.np)
        else
            copyto!(W.p_arc, 1, W.p8, 1, W.np)
        end
        _pack_arc_p1_from_r!(W, ca, cb)
    elseif incremental_rows && W isa BatchWorkspace && _is_geo_param(H)
        # Reuse the exponential values from the Jacobian evaluation.
        _pack_geo_taylor_from_p8!(W, H, ca, cb)
    else
        fill!(r_buf, is_init ? 1.0 : first_slot.r′)
        @inbounds for w in lanes
            r_buf[w] = is_init ? 1.0 : slots[batch_ids[w]].r′
        end
        pack_batch_homotopy!(W, H, ca, cb, is_chord, true)
    end
    return incremental_rows
end

# Large linear parameter vectors can go straight into a fused Jacobian tape.
@inline function _prepare_batch_jacobian!(A, cfg)
    lu8 = A.lu8
    is_arc = _is_arc_param(A.homotopy)
    direct_p = !WASM_BUILD && A isa BatchWorkspace && A.np >= 32 &&
        A.has_direct_param_tape &&
        (!_is_curved_param(A.homotopy) || (is_arc && A.arc_chord_ready)) &&
        let F_sys = A.F_sys::ModelKit.InterpretedSystem
        F_sys.cache.f64.eval.sequence.is_poly_ops || F_sys.cache.f64.eval.sequence.is_rat_ops
    end &&
        (
        lu8.tag == BLU_SPLIT || lu8.tag == BLU_QR || lu8.tag == BLU_CONST_ROW ||
            A.tri_schur_input !== nothing || A.block_schur_input !== nothing ||
            A.schur_input !== nothing || A.banded_input !== nothing
    )
    if direct_p
        jac = ModelKit.tapes((A.F_sys::ModelKit.InterpretedSystem).cache, typeof(A.p8)).jac
        if jac.fused !== nothing && !jac.sequence.has_param_stage && !jac.sequence.has_t_stage
            p0_off = first(jac.sequence.parameters_range) - 1
            if is_arc
                _pack_arc_params_into!(jac.tape, p0_off, A, cfg.ca, cfg.cb)
            else
                _pack_batch_params_into!(jac.tape, p0_off, A, cfg.ca, cfg.cb, cfg.is_chord)
            end
            A.p_in_jac = true
            return nothing
        end
    end
    return pack_batch_homotopy!(A, A.homotopy, cfg.ca, cfg.cb, cfg.is_chord, false)
end
