# Factorized Schur-reduced Krawczyk certification for structured LU factorizations
# (`ConstRowSchurLU` and `BlockSchurLU`).
#
# Instead of materializing the full dense n × n approximate inverse C ≈ J(x̃)⁻¹ and forming
# the full n × n × n product C · mid(J(X)), we use an exact block-factorized point
# preconditioner C_fac = P_R · D · P_L · D_B whose only dense inverse and only O(·³) matrix
# product live on the small inner Schur complement (m × m for ConstRowSchurLU, g × g for
# BlockSchurLU). Every intermediate step carries rigorous outward-rounded Euclidean disk /
# triangle-inequality bounds, giving a 100% sound Krawczyk proof for the fixed point
# operator C = C_fac, with transparent fallback to the full dense path if contraction fails.

function _make_block_schur_work(bs::LA.BlockSchurLU)::Union{Nothing, _BlockSchurCertWork}
    n = bs.n
    g = length(bs.globals)
    (g > 0 && !isempty(bs.blocks)) || return nothing
    in_glob = falses(n)
    for c in bs.globals
        in_glob[c] = true
    end
    grow_other = Int[c for c in 1:n if !in_glob[c]]
    slices = Vector{_BlockCertSlice}(undef, length(bs.blocks))
    for (bi, blk) in enumerate(bs.blocks)
        bm = length(blk.rows)
        bl = length(blk.lcols)
        bd = bm - bl
        in_blk = copy(in_glob)
        for c in blk.lcols
            in_blk[c] = true
        end
        other = Int[c for c in 1:n if !in_blk[c]]
        slices[bi] = _BlockCertSlice(
            bm, bl, bd, other,
            Matrix{ComplexF64}(undef, bm, bm),
            Matrix{ComplexF64}(undef, bm, bm),
            Matrix{ComplexF64}(undef, bl, bm), Matrix{Float64}(undef, bl, bm),
            Matrix{ComplexF64}(undef, bd, bm), Matrix{Float64}(undef, bd, bm),
            Matrix{ComplexF64}(undef, bl, g), Matrix{Float64}(undef, bl, g),
            Vector{CDisk}(undef, bm), Vector{CDisk}(undef, bl),
            Vector{ComplexF64}(undef, bl), Vector{Float64}(undef, bl),
            Vector{ComplexF64}(undef, bd), Vector{Float64}(undef, bd),
            Matrix{ComplexF64}(undef, bm, bl), Matrix{Float64}(undef, bm, bl), Matrix{Float64}(undef, bm, bl),
            Matrix{ComplexF64}(undef, bm, g), Matrix{Float64}(undef, bm, g), Matrix{Float64}(undef, bm, g),
            Matrix{ComplexF64}(undef, bm, bl), Matrix{Float64}(undef, bm, bl),
            Matrix{ComplexF64}(undef, bm, g), Matrix{Float64}(undef, bm, g),
            Vector{Float64}(undef, bl), Vector{Float64}(undef, bm), Vector{Float64}(undef, bl),
        )
    end
    return _BlockSchurCertWork(
        n, g, slices, grow_other,
        Matrix{ComplexF64}(undef, g, g), Matrix{Float64}(undef, g, g),
        Matrix{ComplexF64}(undef, g, g), Matrix{Float64}(undef, g, g),
        Matrix{ComplexF64}(undef, g, g),
        Vector{CDisk}(undef, g), Vector{CDisk}(undef, g),
        Vector{ComplexF64}(undef, g), Vector{Float64}(undef, g),
        Vector{Float64}(undef, g), Vector{Float64}(undef, g),
        Vector{Float64}(undef, g), Vector{Float64}(undef, g),
        Vector{Float64}(undef, g), Vector{Float64}(undef, g),
        Vector{Float64}(undef, n),
    )
end

function _make_schur_cert_work(lu::SolverLU)::Union{Nothing, _SchurCertWork}
    WASM_BUILD && return nothing
    t = lu.tag
    if t == LU_CONST_ROW
        cr = lu.const_row::LA.ConstRowSchurLU
        spec = cr.spec
        k, m, n = spec.k, spec.m, spec.n
        (k > 0 && m > 0) || return nothing
        invB = Matrix{ComplexF64}(undef, k, k)
        invBa = Matrix{Float64}(undef, k, k)
        @inbounds for idx in eachindex(invB)
            z = ComplexF64(spec.invBr[idx], spec.invBi[idx])
            invB[idx] = z
            invBa[idx] = abs_up(z)
        end
        K = Matrix{ComplexF64}(undef, k, m)
        Ka = Matrix{Float64}(undef, k, m)
        @inbounds for idx in eachindex(K)
            z = ComplexF64(spec.Kr[idx], spec.Ki[idx])
            K[idx] = z
            Ka[idx] = abs_up(z)
        end
        k_col_l1 = Vector{Float64}(undef, m)
        @inbounds for j in 1:m
            s = 1.0
            for i in 1:k
                s += Ka[i, j]
            end
            k_col_l1[j] = s
        end
        invB_col_l1 = Vector{Float64}(undef, k)
        @inbounds for j in 1:k
            s = 0.0
            for i in 1:k
                s += invBa[i, j]
            end
            invB_col_l1[j] = s
        end
        w = _ConstRowCertWork(
            k, m, invB, invBa, K, Ka, k_col_l1, invB_col_l1,
            false, fill(CDisk(0.0), k, n), zeros(Float64, k, k), zeros(Float64, k, m), zeros(Float64, n),
            Matrix{ComplexF64}(undef, m, m), Matrix{Float64}(undef, m, m),
            zeros(ComplexF64, m, k), zeros(Float64, m, k),
            Matrix{ComplexF64}(undef, m, k), Matrix{Float64}(undef, m, k),
            Matrix{ComplexF64}(undef, m, m), Matrix{Float64}(undef, m, m),
            Matrix{ComplexF64}(undef, m, m),
            Vector{CDisk}(undef, k), Vector{CDisk}(undef, m),
            Vector{CDisk}(undef, k), Vector{CDisk}(undef, m),
            Vector{CDisk}(undef, m), Vector{CDisk}(undef, k),
            Vector{ComplexF64}(undef, k), Vector{Float64}(undef, k),
            Vector{ComplexF64}(undef, m), Vector{Float64}(undef, m),
            Vector{Float64}(undef, k), Vector{Float64}(undef, m),
            Vector{Float64}(undef, k), Vector{Float64}(undef, k), Vector{Float64}(undef, k),
            Vector{Float64}(undef, m), Vector{Float64}(undef, m),
            Vector{Float64}(undef, m), Vector{Float64}(undef, k),
            Vector{Float64}(undef, m), Vector{Float64}(undef, k),
            Vector{Float64}(undef, n),
        )
        return _SchurCertWork(LU_CONST_ROW, w, nothing)
    elseif t == LU_BLOCK_SCHUR
        bs = lu.block_schur::LA.BlockSchurLU
        w = _make_block_schur_work(bs)
        w === nothing && return nothing
        return _SchurCertWork(LU_BLOCK_SCHUR, nothing, w)
    end
    return nothing
end

# Rigorous rectangular point-matrix times Euclidean-disk vector product: `dst = A * src`.
@inline function _rect_point_ball_mul!(
        dst::Vector{CDisk}, A::Matrix{ComplexF64}, Aa::Matrix{Float64},
        src::Vector{CDisk}, m_buf::Vector{ComplexF64}, r_buf::Vector{Float64}
    )
    p, q = size(A)
    γ = (3q + 6) * BALL_U
    g = 1.0 + γ
    fill!(m_buf, zero(ComplexF64))
    fill!(r_buf, 0.0)
    @inbounds for j in 1:q
        bj = src[j]
        bm = bj.m
        bm_r, bm_i = real(bm), imag(bm)
        rj = up(fma(γ, abs_up(bm), bj.r))
        @simd ivdep for i in 1:p
            a = A[i, j]
            ar, ai = real(a), imag(a)
            mi = m_buf[i]
            m_buf[i] = ComplexF64(
                fma(-ai, bm_i, fma(ar, bm_r, real(mi))),
                fma(ai, bm_r, fma(ar, bm_i, imag(mi))),
            )
            r_buf[i] = muladd(Aa[i, j], rj, r_buf[i])
        end
    end
    @inbounds for i in 1:p
        dst[i] = CDisk(m_buf[i], up(r_buf[i] * g))
    end
    return dst
end

# Rigorous rectangular `dst = base - A * src`.
@inline function _rect_point_ball_submul!(
        dst::Vector{CDisk}, base::Vector{CDisk}, A::Matrix{ComplexF64}, Aa::Matrix{Float64},
        src::Vector{CDisk}, m_buf::Vector{ComplexF64}, r_buf::Vector{Float64}
    )
    p, q = size(A)
    γ = (3q + 6) * BALL_U
    g = 1.0 + γ
    fill!(m_buf, zero(ComplexF64))
    fill!(r_buf, 0.0)
    @inbounds for j in 1:q
        bj = src[j]
        bm = bj.m
        bm_r, bm_i = real(bm), imag(bm)
        rj = up(fma(γ, abs_up(bm), bj.r))
        @simd ivdep for i in 1:p
            a = A[i, j]
            ar, ai = real(a), imag(a)
            mi = m_buf[i]
            m_buf[i] = ComplexF64(
                fma(-ai, bm_i, fma(ar, bm_r, real(mi))),
                fma(ai, bm_r, fma(ar, bm_i, imag(mi))),
            )
            r_buf[i] = muladd(Aa[i, j], rj, r_buf[i])
        end
    end
    @inbounds for i in 1:p
        dst[i] = base[i] - CDisk(m_buf[i], up(r_buf[i] * g))
    end
    return dst
end

###############################################################################
## ConstRowSchurLU factorized Schur-reduced Krawczyk
###############################################################################

function _const_row_prepare_into!(
        Sinv::Matrix{ComplexF64}, Sinva::Matrix{Float64},
        J21::Matrix{ComplexF64}, J21a::Matrix{Float64},
        cr::LA.ConstRowSchurLU, sinv_work::LA.StructInvWork
    )::Bool
    (!cr.use_dense[] && LinearAlgebra.issuccess(cr)) || return false
    LA.invert_inner_schur!(Sinv, cr.lu, sinv_work)
    all(isfinite, Sinv) || return false
    _fill_abs_up!(Sinva, Sinv)
    spec = cr.spec
    r11, c11 = spec.j11_row_ptr, spec.j11_col_idx
    vr, vi = cr.j11_vr, cr.j11_vi
    fill!(J21, zero(ComplexF64))
    fill!(J21a, 0.0)
    @inbounds for r in 1:spec.m
        for p in Int(r11[r]):(Int(r11[r + 1]) - 1)
            l = Int(c11[p])
            z = ComplexF64(vr[p], vi[p])
            isfinite(z) || return false
            J21[r, l] = z
            J21a[r, l] = abs_up(z)
        end
    end
    return true
end

@inline _const_row_prepare!(w::_ConstRowCertWork, cr::LA.ConstRowSchurLU, sinv_work::LA.StructInvWork) =
    _const_row_prepare_into!(w.Sinv, w.Sinva, w.J21, w.J21a, cr, sinv_work)

function _const_row_delta!(
        Δb::Vector{CDisk}, ε::Vector{Float64},
        w::_ConstRowCertWork, spec::LA.ConstRowSpec,
        Sinv::Matrix{ComplexF64}, Sinva::Matrix{Float64},
        J21::Matrix{ComplexF64}, J21a::Matrix{Float64},
        rb::Vector{CDisk}, x̃::Vector{ComplexF64}
    )::Bool
    k, m = w.k, w.m
    const_rows, nl_rows = spec.const_rows, spec.nl_rows
    p1_cols, p2_cols = spec.p1_cols, spec.p2_cols
    @inbounds for i in 1:k
        w.f1[i] = rb[const_rows[i]]
    end
    @inbounds for r in 1:m
        w.f2[r] = rb[nl_rows[r]]
    end
    _rect_point_ball_mul!(w.y1, w.invB, w.invBa, w.f1, w.m_k, w.r_k)
    r11, c11 = spec.j11_row_ptr, spec.j11_col_idx
    γ_k = (3k + 6) * BALL_U
    g_k = 1.0 + γ_k
    @inbounds for l in 1:k
        yl = w.y1[l]
        w.r_k[l] = up(fma(γ_k, abs_up(yl.m), yl.r))
    end
    @inbounds for r in 1:m
        sr = 0.0; si = 0.0; rad = 0.0
        for p in Int(r11[r]):(Int(r11[r + 1]) - 1)
            l = Int(c11[p])
            a = J21[r, l]
            ar, ai = real(a), imag(a)
            ym = w.y1[l].m
            yr, yi = real(ym), imag(ym)
            sr = fma(-ai, yi, fma(ar, yr, sr))
            si = fma(ai, yr, fma(ar, yi, si))
            rad = muladd(J21a[r, l], w.r_k[l], rad)
        end
        w.y2[r] = w.f2[r] - CDisk(ComplexF64(sr, si), up(rad * g_k))
    end
    _rect_point_ball_mul!(w.d2, Sinv, Sinva, w.y2, w.m_m, w.r_m)
    _rect_point_ball_submul!(w.d1, w.y1, w.K, w.Ka, w.d2, w.m_k, w.r_k)
    @inbounds for i in 1:k
        Δb[p1_cols[i]] = w.d1[i]
    end
    @inbounds for j in 1:m
        Δb[p2_cols[j]] = w.d2[j]
    end
    @inbounds for i in eachindex(x̃)
        e = BALL_INFLATION * max(disk_mag(Δb[i]), eps() * abs(x̃[i]), floatmin(Float64))
        (isfinite(e) && e > 0) || return false
        ε[i] = e
    end
    return true
end

@noinline function _const_row_update_const_bounds!(
        w::_ConstRowCertWork, spec::LA.ConstRowSpec, J::Matrix{CDisk}
    )
    k, m, n = w.k, w.m, spec.n
    const_rows, p1_cols, p2_cols = spec.const_rows, spec.p1_cols, spec.p2_cols
    fill!(w.const_col_l1, 0.0)
    @inbounds for j in 1:n
        s = 0.0
        for i in 1:k
            d = J[const_rows[i], j]
            w.J_const_snap[i, j] = d
            s += abs_up(d.m)
        end
        w.const_col_l1[j] = s
    end
    γ_k = (3k + 6) * BALL_U
    g_k = 1.0 + γ_k
    @inbounds for j in 1:k
        cj = p1_cols[j]
        for i in 1:k
            sr = 0.0; si = 0.0; rad = 0.0
            for l in 1:k
                b = w.invB[i, l]
                d = J[const_rows[l], cj]
                br, bi = real(b), imag(b)
                dr, di = real(d.m), imag(d.m)
                sr = fma(-bi, di, fma(br, dr, sr))
                si = fma(bi, dr, fma(br, di, si))
                rad = muladd(w.invBa[i, l], up(fma(γ_k, abs_up(d.m), d.r)), rad)
            end
            if i == j
                sr -= 1.0
                diag_e = BALL_U * abs(sr)
            else
                diag_e = 0.0
            end
            w.E1[i, j] = up(abs_up(ComplexF64(sr, si)) + up(rad * g_k) + diag_e)
        end
    end
    @inbounds for j in 1:m
        cj = p2_cols[j]
        for i in 1:k
            sr = 0.0; si = 0.0; rad = 0.0
            for l in 1:k
                b = w.invB[i, l]
                d = J[const_rows[l], cj]
                br, bi = real(b), imag(b)
                dr, di = real(d.m), imag(d.m)
                sr = fma(-bi, di, fma(br, dr, sr))
                si = fma(bi, dr, fma(br, di, si))
                rad = muladd(w.invBa[i, l], up(fma(γ_k, abs_up(d.m), d.r)), rad)
            end
            dif = ComplexF64(sr, si) - w.K[i, j]
            sub_e = BALL_U * (abs(real(dif)) + abs(imag(dif)))
            w.E2[i, j] = up(abs_up(dif) + up(rad * g_k) + sub_e)
        end
    end
    w.const_valid = true
    return nothing
end

# Fast deterministic O(m² + k²) 1-norm bound on `C_fac` for `ConstRowSchurLU`
# (avoids 8–10 full `ldiv!`/`ldiv_adjoint!` calls inside Hager's estimator).
@inline function _const_row_cinv_norm1(
        w::_ConstRowCertWork, spec::LA.ConstRowSpec,
        Sinva::Matrix{Float64}, J21a::Matrix{Float64}
    )::Float64
    k, m = w.k, w.m
    k_col_l1, invB_col_l1, invBa = w.k_col_l1, w.invB_col_l1, w.invBa
    s_row_w, j21_row_w = w.s_row_w, w.j21_row_w
    nl_max = 0.0
    @inbounds for j in 1:m
        s = 0.0
        @simd for r in 1:m
            s = muladd(k_col_l1[r], Sinva[r, j], s)
        end
        s_row_w[j] = s
        s > nl_max && (nl_max = s)
    end
    fill!(j21_row_w, 0.0)
    r11, c11 = spec.j11_row_ptr, spec.j11_col_idx
    @inbounds for r in 1:m
        sr = s_row_w[r]
        for p in Int(r11[r]):(Int(r11[r + 1]) - 1)
            l = Int(c11[p])
            j21_row_w[l] = muladd(sr, J21a[r, l], j21_row_w[l])
        end
    end
    c_max = nl_max
    @inbounds for c in 1:k
        s = invB_col_l1[c]
        @simd for l in 1:k
            s = muladd(j21_row_w[l], invBa[l, c], s)
        end
        s > c_max && (c_max = s)
    end
    return c_max
end

function _const_row_krawczyk_rows!(
        row::Vector{Float64}, w::_ConstRowCertWork, spec::LA.ConstRowSpec,
        Sinv::Matrix{ComplexF64}, Sinva::Matrix{Float64},
        J21::Matrix{ComplexF64}, J21a::Matrix{Float64},
        J::Matrix{CDisk}, ε::Vector{Float64},
        const_checked::Bool = false
    )::Bool
    k, m, n = w.k, w.m, spec.n
    const_rows, nl_rows = spec.const_rows, spec.nl_rows
    p1_cols, p2_cols = spec.p1_cols, spec.p2_cols
    if !const_checked
        same_const = w.const_valid
        if same_const
            @inbounds for j in 1:n, i in 1:k
                if J[const_rows[i], j] !== w.J_const_snap[i, j]
                    same_const = false
                    break
                end
            end
        end
        same_const || _const_row_update_const_bounds!(w, spec, J)
    end

    γ_k = (3k + 8) * BALL_U
    γ_m = (3m + 6) * BALL_U
    g_m = 1.0 + (2m + 4) * BALL_U
    g_n = 1.0 + (2n + 4) * BALL_U
    g_w = 1.0 + (m + 4) * BALL_U
    scale = 1.0 + 0x1p-51

    eps1, eps2, e_top, k_eps2, t_k = w.eps1, w.eps2, w.e_top, w.k_eps2, w.t_k
    v_m, w_m, r2, r1 = w.v_m, w.w_m, w.r2, w.r1
    Smid, Smida, Ms, K, Ka = w.Smid, w.Smida, w.Ms, w.K, w.Ka
    J21_cur, J21_cura, col_l1 = w.J21_cur, w.J21_cura, w.col_l1

    @inbounds begin
        for i in 1:k
            eps1[i] = ε[p1_cols[i]]
        end
        for j in 1:m
            eps2[j] = ε[p2_cols[j]]
        end

        fill!(e_top, 0.0)
        for j in 1:k
            ej = eps1[j]
            @simd ivdep for i in 1:k
                e_top[i] = muladd(w.E1[i, j], ej, e_top[i])
            end
        end
        for j in 1:m
            ej = eps2[j]
            @simd ivdep for i in 1:k
                e_top[i] = muladd(w.E2[i, j], ej, e_top[i])
            end
        end
        for i in 1:k
            e_top[i] = up(e_top[i] * g_n)
        end

        fill!(k_eps2, 0.0)
        for j in 1:m
            ej = eps2[j]
            @simd ivdep for i in 1:k
                k_eps2[i] = muladd(Ka[i, j], ej, k_eps2[i])
            end
        end
        for i in 1:k
            t_k[i] = up(fma(γ_k, up(k_eps2[i] * g_m), e_top[i]))
        end

        copyto!(col_l1, w.const_col_l1)
        fill!(v_m, 0.0)
        # Gather J21 (m × k) and vectorize abs_up
        for l in 1:k
            cl = p1_cols[l]
            for r in 1:m
                J21_cur[r, l] = J[nl_rows[r], cl].m
            end
        end
        _fill_abs_up!(J21_cura, J21_cur)
        for l in 1:k
            cl = p1_cols[l]
            el = eps1[l]
            tl = t_k[l]
            csum = col_l1[cl]
            for r in 1:m
                csum += J21_cura[r, l]
                dm = J21_cur[r, l]
                dr = J[nl_rows[r], cl].r
                jref = J21[r, l]
                diff = dm === jref ? 0.0 : disk_dist_up(dm, jref)
                v_m[r] = muladd(up(diff + dr), el, muladd(J21a[r, l], tl, v_m[r]))
            end
            col_l1[cl] = csum
        end

        # Gather J22 (m × m) into Smid, vectorize abs_up, then BLAS Smid -= J21 * K
        for j in 1:m
            cj = p2_cols[j]
            for r in 1:m
                Smid[r, j] = J[nl_rows[r], cj].m
            end
        end
        _fill_abs_up!(Smida, Smid)
        for j in 1:m
            cj = p2_cols[j]
            ej = eps2[j]
            csum = col_l1[cj]
            for r in 1:m
                da = Smida[r, j]
                csum += da
                v_m[r] = muladd(muladd(γ_k, da, J[nl_rows[r], cj].r), ej, v_m[r])
            end
            col_l1[cj] = csum
        end
        LinearAlgebra.mul!(Smid, J21, K, -1.0 + 0.0im, 1.0 + 0.0im)
        _fill_abs_up!(Smida, Smid)
        for j in 1:m
            ej = γ_m * eps2[j]
            @simd ivdep for r in 1:m
                v_m[r] = muladd(Smida[r, j], ej, v_m[r])
            end
        end
        for r in 1:m
            v_m[r] = up(v_m[r] * g_n)
        end

        _cert_product!(Ms, Sinv, Smid)
        for r in 1:m
            Ms[r, r] -= 1
        end

        fill!(w_m, 0.0)
        for c in 1:m
            vc = v_m[c]
            vc == 0.0 && continue
            @simd ivdep for r in 1:m
                w_m[r] = muladd(Sinva[r, c], vc, w_m[r])
            end
        end

        fill!(r2, 0.0)
        slow_M = false
        for j in 1:m
            ej = eps2[j]
            for r in 1:m
                z = Ms[r, j]
                re = abs(real(z))
                im = abs(imag(z))
                r2[r] = muladd(sqrt(muladd(re, re, im * im)) * scale, ej, r2[r])
                mx = max(re, im)
                slow_M |= (mx > 1.0e150) | ((mx < 1.0e-150) & (mx != 0.0)) | isnan(mx)
            end
        end
        if slow_M
            fill!(r2, 0.0)
            for j in 1:m
                ej = eps2[j]
                for r in 1:m
                    r2[r] = muladd(abs_up(Ms[r, j]), ej, r2[r])
                end
            end
        end
        ok = true
        for r in 1:m
            wr = up(w_m[r] * g_w)
            diag_err = BALL_U * abs(real(Ms[r, r])) * eps2[r]
            rr = up((r2[r] + wr + diag_err) * g_m)
            r2[r] = rr
            row[p2_cols[r]] = rr
            ok &= isfinite(rr) && rr < eps2[r]
        end

        copyto!(r1, e_top)
        for j in 1:m
            rj = r2[j]
            @simd ivdep for i in 1:k
                r1[i] = muladd(Ka[i, j], rj, r1[i])
            end
        end
        for i in 1:k
            rr = up(r1[i] * g_m)
            r1[i] = rr
            row[p1_cols[i]] = rr
            ok &= isfinite(rr) && rr < eps1[i]
        end
        return ok
    end
end

###############################################################################
## BlockSchurLU factorized Schur-reduced Krawczyk
###############################################################################

function _block_schur_prepare!(
        w::_BlockSchurCertWork, bs::LA.BlockSchurLU, sinv_work::LA.StructInvWork
    )::Bool
    (!bs.fallback[] && LinearAlgebra.issuccess(bs)) || return false
    LA.invert_inner_schur!(w.Sinv, bs.lu, sinv_work)
    all(isfinite, w.Sinv) || return false
    _fill_abs_up!(w.Sinva, w.Sinv)
    g = w.g
    @inbounds for (bi, blk) in enumerate(bs.blocks)
        sl = w.slices[bi]
        bm, bl, bd = sl.m, sl.l, sl.d
        Lr, Li, piv = blk.Lr, blk.Li, blk.piv
        Ur, Ui = blk.Ur, blk.Ui
        Y = sl.Y
        fill!(Y, zero(ComplexF64))
        for j in 1:bm
            Y[j, j] = one(ComplexF64)
        end
        for k in 1:bl
            p = piv[k]
            if p != k
                for j in 1:bm
                    Y[k, j], Y[p, j] = Y[p, j], Y[k, j]
                end
            end
        end
        for k in 1:bl, j in 1:bm
            yk = Y[k, j]
            (real(yk) == 0.0 && imag(yk) == 0.0) && continue
            yr, yi = reim(yk)
            for i in (k + 1):bm
                lr, li = Lr[i, k], Li[i, k]
                zi = Y[i, j]
                Y[i, j] = ComplexF64(
                    muladd(-lr, yr, muladd(li, yi, real(zi))),
                    muladd(-lr, yi, muladd(-li, yr, imag(zi))),
                )
            end
        end
        T, TR = sl.T, sl.TR
        for j in 1:bm, i in 1:bl
            T[i, j] = Y[i, j]
        end
        for j in 1:bm
            for k in bl:-1:1
                ir, ii = Lr[k, k], Li[k, k]
                rk, ik = reim(T[k, j])
                zr = muladd(rk, ir, -ik * ii)
                zi = muladd(rk, ii, ik * ir)
                T[k, j] = ComplexF64(zr, zi)
                for i in 1:(k - 1)
                    ur, ui = Lr[i, k], Li[i, k]
                    ci = T[i, j]
                    T[i, j] = ComplexF64(
                        muladd(-ur, zr, muladd(ui, zi, real(ci))),
                        muladd(-ur, zi, muladd(-ui, zr, imag(ci))),
                    )
                end
            end
            for i in 1:bl
                TR[i, j] = T[i, j]
            end
        end
        all(isfinite, T) || return false
        _fill_abs_up!(sl.Ta, T)
        if bd > 0
            R = sl.R
            for j in 1:bm, i in 1:bd
                v = Y[bl + i, j]
                R[i, j] = v
                TR[bl + i, j] = v
            end
            all(isfinite, R) || return false
            _fill_abs_up!(sl.Ra, R)
        end
        W = sl.W
        for j in 1:g, i in 1:bl
            W[i, j] = ComplexF64(Ur[j, i], Ui[j, i])
        end
        for j in 1:g
            for k in bl:-1:1
                ir, ii = Lr[k, k], Li[k, k]
                rk, ik = reim(W[k, j])
                zr = muladd(rk, ir, -ik * ii)
                zi = muladd(rk, ii, ik * ir)
                W[k, j] = ComplexF64(zr, zi)
                for i in 1:(k - 1)
                    ur, ui = Lr[i, k], Li[i, k]
                    ci = W[i, j]
                    W[i, j] = ComplexF64(
                        muladd(-ur, zr, muladd(ui, zi, real(ci))),
                        muladd(-ur, zi, muladd(-ui, zr, imag(ci))),
                    )
                end
            end
        end
        all(isfinite, W) || return false
        _fill_abs_up!(sl.Wa, W)
    end
    return true
end

function _block_schur_delta!(
        Δb::Vector{CDisk}, ε::Vector{Float64},
        w::_BlockSchurCertWork, bs::LA.BlockSchurLU,
        rb::Vector{CDisk}, x̃::Vector{ComplexF64}
    )::Bool
    g = w.g
    globals, grows = bs.globals, bs.global_rows
    sb = w.sb
    @inbounds for (bi, blk) in enumerate(bs.blocks)
        sl = w.slices[bi]
        rows = blk.rows
        for i in 1:sl.m
            sl.fb[i] = rb[rows[i]]
        end
        _rect_point_ball_mul!(sl.tb, sl.T, sl.Ta, sl.fb, sl.m_l, sl.r_l)
        if sl.d > 0
            s_off = blk.s_offset
            γ = (3 * sl.m + 6) * BALL_U
            gf = 1.0 + γ
            fill!(sl.m_d, zero(ComplexF64))
            fill!(sl.r_d, 0.0)
            for j in 1:sl.m
                bj = sl.fb[j]
                bm = bj.m
                bm_r, bm_i = real(bm), imag(bm)
                rj = up(fma(γ, abs_up(bm), bj.r))
                @simd ivdep for i in 1:sl.d
                    a = sl.R[i, j]
                    ar, ai = real(a), imag(a)
                    mi = sl.m_d[i]
                    sl.m_d[i] = ComplexF64(
                        fma(-ai, bm_i, fma(ar, bm_r, real(mi))),
                        fma(ai, bm_r, fma(ar, bm_i, imag(mi))),
                    )
                    sl.r_d[i] = muladd(sl.Ra[i, j], rj, sl.r_d[i])
                end
            end
            for i in 1:sl.d
                sb[s_off + i] = CDisk(sl.m_d[i], up(sl.r_d[i] * gf))
            end
        end
    end
    if !isempty(grows)
        ng = length(grows)
        g_off = g - ng
        @inbounds for i in 1:ng
            sb[g_off + i] = rb[grows[i]]
        end
    end
    _rect_point_ball_mul!(w.dg, w.Sinv, w.Sinva, sb, w.m_g, w.r_g_buf)
    @inbounds for j in 1:g
        Δb[globals[j]] = w.dg[j]
    end
    @inbounds for (bi, blk) in enumerate(bs.blocks)
        sl = w.slices[bi]
        lcols = blk.lcols
        _rect_point_ball_submul!(sl.tb, sl.tb, sl.W, sl.Wa, w.dg, sl.m_l, sl.r_l)
        for i in 1:sl.l
            Δb[lcols[i]] = sl.tb[i]
        end
    end
    @inbounds for i in eachindex(x̃)
        e = BALL_INFLATION * max(disk_mag(Δb[i]), eps() * abs(x̃[i]), floatmin(Float64))
        (isfinite(e) && e > 0) || return false
        ε[i] = e
    end
    return true
end

# Fast deterministic O(g²) 1-norm bound on `C_fac` for `BlockSchurLU`.
@inline function _block_schur_cinv_norm1(w::_BlockSchurCertWork, bs::LA.BlockSchurLU)::Float64
    g = w.g
    w_col_l1, s_col_w, Sinva = w.w_col_l1, w.s_col_w, w.Sinva
    fill!(w_col_l1, 1.0)
    @inbounds for bi in eachindex(w.slices)
        sl = w.slices[bi]
        Wa = sl.Wa
        bl = sl.l
        for j in 1:g
            s = w_col_l1[j]
            for i in 1:bl
                s += Wa[i, j]
            end
            w_col_l1[j] = s
        end
    end
    @inbounds for j in 1:g
        s = 0.0
        @simd for i in 1:g
            s = muladd(w_col_l1[i], Sinva[i, j], s)
        end
        s_col_w[j] = s
    end
    cnorm = 0.0
    grows = bs.global_rows
    if !isempty(grows)
        ng = length(grows)
        g_off = g - ng
        @inbounds for i in 1:ng
            v = s_col_w[g_off + i]
            v > cnorm && (cnorm = v)
        end
    end
    @inbounds for (bi, blk) in enumerate(bs.blocks)
        sl = w.slices[bi]
        bm, bl, bd = sl.m, sl.l, sl.d
        Ta, Ra = sl.Ta, sl.Ra
        s_off = blk.s_offset
        for j in 1:bm
            s = 0.0
            for i in 1:bl
                s += Ta[i, j]
            end
            for i in 1:bd
                s = muladd(s_col_w[s_off + i], Ra[i, j], s)
            end
            s > cnorm && (cnorm = s)
        end
    end
    return cnorm
end

function _block_schur_krawczyk_rows!(
        row::Vector{Float64}, w::_BlockSchurCertWork, bs::LA.BlockSchurLU,
        J::Matrix{CDisk}, ε::Vector{Float64}
    )::Bool
    n, g = w.n, w.g
    globals, grows = bs.globals, bs.global_rows
    γ_g = (3g + 6) * BALL_U
    g_g = 1.0 + (2g + 4) * BALL_U
    g_n = 1.0 + (2n + 4) * BALL_U
    g_w = 1.0 + (g + 4) * BALL_U
    scale = 1.0 + 0x1p-51

    eps_g, v_g, w_g, r_g = w.eps_g, w.v_g, w.w_g, w.r_g
    Smid, Smida, Ms, Sinva, col_l1 = w.Smid, w.Smida, w.Ms, w.Sinva, w.col_l1

    @inbounds begin
        for j in 1:g
            eps_g[j] = ε[globals[j]]
        end
        fill!(col_l1, 0.0)
        fill!(v_g, 0.0)

        for (bi, blk) in enumerate(bs.blocks)
            sl = w.slices[bi]
            bm, bl, bd = sl.m, sl.l, sl.d
            rows, lcols = blk.rows, blk.lcols
            γ_b = (3bm + 8) * BALL_U
            for c in 1:bl
                sl.eps_l[c] = ε[lcols[c]]
            end
            fill!(sl.rad_in, 0.0)

            for c in sl.other_cols
                ec = ε[c]
                csum = col_l1[c]
                for i in 1:bm
                    d = J[rows[i], c]
                    if !(iszero(d.m) && iszero(d.r))
                        da = abs_up(d.m)
                        csum += da
                        sl.rad_in[i] = muladd(up(da + d.r), ec, sl.rad_in[i])
                    end
                end
                col_l1[c] = csum
            end

            for c in 1:bl
                col = lcols[c]
                for i in 1:bm
                    d = J[rows[i], col]
                    sl.Jloc_m[i, c] = d.m
                    sl.Jloc_r[i, c] = d.r
                end
            end
            _fill_abs_up!(sl.Jloc_a, sl.Jloc_m)
            for c in 1:bl
                col = lcols[c]
                ec = sl.eps_l[c]
                csum = col_l1[col]
                for i in 1:bm
                    da = sl.Jloc_a[i, c]
                    csum += da
                    sl.rad_in[i] = muladd(muladd(γ_b, da, sl.Jloc_r[i, c]), ec, sl.rad_in[i])
                end
                col_l1[col] = csum
            end

            for j in 1:g
                col = globals[j]
                for i in 1:bm
                    d = J[rows[i], col]
                    sl.Jglob_m[i, j] = d.m
                    sl.Jglob_r[i, j] = d.r
                end
            end
            _fill_abs_up!(sl.Jglob_a, sl.Jglob_m)
            for j in 1:g
                col = globals[j]
                ej = eps_g[j]
                csum = col_l1[col]
                for i in 1:bm
                    da = sl.Jglob_a[i, j]
                    csum += da
                    sl.rad_in[i] = muladd(muladd(γ_b, da, sl.Jglob_r[i, j]), ej, sl.rad_in[i])
                end
                col_l1[col] = csum
            end
            for i in 1:bm
                sl.rad_in[i] = up(sl.rad_in[i] * g_n)
            end

            # Fused BLAS products: [T; R] * Jloc_m and [T; R] * Jglob_m
            LinearAlgebra.mul!(sl.TR_Jloc, sl.TR, sl.Jloc_m)
            LinearAlgebra.mul!(sl.TR_Jglob, sl.TR, sl.Jglob_m)
            for i in 1:bl
                sl.TR_Jloc[i, i] -= 1
            end
            for j in 1:g, i in 1:bl
                sl.TR_Jglob[i, j] -= sl.W[i, j]
            end
            _fill_abs_up!(sl.TR_Jloca, sl.TR_Jloc)
            _fill_abs_up!(sl.TR_Jgloba, sl.TR_Jglob)

            fill!(sl.e_loc, 0.0)
            for c in 1:bl
                ec = sl.eps_l[c]
                @simd ivdep for i in 1:bl
                    sl.e_loc[i] = muladd(sl.TR_Jloca[i, c], ec, sl.e_loc[i])
                end
            end
            sub_scale = 1.0 + 2 * BALL_U
            for j in 1:g
                ej = eps_g[j] * sub_scale
                @simd ivdep for i in 1:bl
                    sl.e_loc[i] = muladd(sl.TR_Jgloba[i, j], ej, sl.e_loc[i])
                end
            end
            for j in 1:bm
                rj = sl.rad_in[j]
                rj == 0.0 && continue
                @simd ivdep for i in 1:bl
                    sl.e_loc[i] = muladd(sl.Ta[i, j], rj, sl.e_loc[i])
                end
            end
            for i in 1:bl
                diag_e = BALL_U * abs(real(sl.TR_Jloc[i, i])) * sl.eps_l[i]
                sl.e_loc[i] = up((sl.e_loc[i] + diag_e) * g_n)
            end

            if bd > 0
                s_off = blk.s_offset
                for j in 1:g, i in 1:bd
                    Smid[s_off + i, j] = sl.TR_Jglob[bl + i, j]
                end
                for c in 1:bl
                    ec = sl.eps_l[c]
                    @simd ivdep for i in 1:bd
                        v_g[s_off + i] = muladd(sl.TR_Jloca[bl + i, c], ec, v_g[s_off + i])
                    end
                end
                for j in 1:bm
                    rj = sl.rad_in[j]
                    rj == 0.0 && continue
                    @simd ivdep for i in 1:bd
                        v_g[s_off + i] = muladd(sl.Ra[i, j], rj, v_g[s_off + i])
                    end
                end
            end
        end

        if !isempty(grows)
            ng = length(grows)
            g_off = g - ng
            for c in w.grow_other_cols
                ec = ε[c]
                csum = col_l1[c]
                for i in 1:ng
                    d = J[grows[i], c]
                    if !(iszero(d.m) && iszero(d.r))
                        da = abs_up(d.m)
                        csum += da
                        v_g[g_off + i] = muladd(up(da + d.r), ec, v_g[g_off + i])
                    end
                end
                col_l1[c] = csum
            end
            for j in 1:g
                col = globals[j]
                ej = eps_g[j]
                csum = col_l1[col]
                for i in 1:ng
                    d = J[grows[i], col]
                    dm = d.m
                    csum += abs_up(dm)
                    Smid[g_off + i, j] = dm
                    v_g[g_off + i] = muladd(d.r, ej, v_g[g_off + i])
                end
                col_l1[col] = csum
            end
        end

        _fill_abs_up!(Smida, Smid)
        for j in 1:g
            ej = γ_g * eps_g[j]
            @simd ivdep for i in 1:g
                v_g[i] = muladd(Smida[i, j], ej, v_g[i])
            end
        end
        for i in 1:g
            v_g[i] = up(v_g[i] * g_n)
        end

        _cert_product!(Ms, w.Sinv, Smid)
        for i in 1:g
            Ms[i, i] -= 1
        end

        fill!(w_g, 0.0)
        for c in 1:g
            vc = v_g[c]
            vc == 0.0 && continue
            @simd ivdep for i in 1:g
                w_g[i] = muladd(Sinva[i, c], vc, w_g[i])
            end
        end

        fill!(r_g, 0.0)
        slow_M = false
        for j in 1:g
            ej = eps_g[j]
            for i in 1:g
                z = Ms[i, j]
                re = abs(real(z))
                im = abs(imag(z))
                r_g[i] = muladd(sqrt(muladd(re, re, im * im)) * scale, ej, r_g[i])
                mx = max(re, im)
                slow_M |= (mx > 1.0e150) | ((mx < 1.0e-150) & (mx != 0.0)) | isnan(mx)
            end
        end
        if slow_M
            fill!(r_g, 0.0)
            for j in 1:g
                ej = eps_g[j]
                for i in 1:g
                    r_g[i] = muladd(abs_up(Ms[i, j]), ej, r_g[i])
                end
            end
        end
        ok = true
        for i in 1:g
            wi = up(w_g[i] * g_w)
            diag_err = BALL_U * abs(real(Ms[i, i])) * eps_g[i]
            ri = up((r_g[i] + wi + diag_err) * g_g)
            r_g[i] = ri
            row[globals[i]] = ri
            ok &= isfinite(ri) && ri < eps_g[i]
        end

        for (bi, blk) in enumerate(bs.blocks)
            sl = w.slices[bi]
            lcols = blk.lcols
            bl = sl.l
            for i in 1:bl
                sl.r_l[i] = sl.e_loc[i]
            end
            for j in 1:g
                rj = r_g[j]
                @simd ivdep for i in 1:bl
                    sl.r_l[i] = muladd(sl.Wa[i, j], rj, sl.r_l[i])
                end
            end
            for i in 1:bl
                ri = up(sl.r_l[i] * g_g)
                row[lcols[i]] = ri
                ok &= isfinite(ri) && ri < sl.eps_l[i]
            end
        end
        return ok
    end
end

###############################################################################
## Unified Schur-reduced Krawczyk driver for `_certify_endpoint_f64!`
###############################################################################

@inline function _finalize_krawczyk_box!(
        x₁::Vector{CDisk}, x̃::Vector{ComplexF64},
        Δb::Vector{CDisk}, row::Vector{Float64}, ε::Vector{Float64}, real_system::Bool
    )::Tuple{Bool, Bool}
    certified = true
    conj_inside = true
    @inbounds for i in eachindex(x̃)
        a = CDisk(x̃[i]) - Δb[i]
        x₁[i] = CDisk(a.m, up(a.r + row[i]))
        r = x₁[i].r
        certified &= up(disk_dist_up(x₁[i].m, x̃[i]) + r) < ε[i]
        conj_inside &= up(disk_dist_up(conj(x₁[i].m), x̃[i]) + r) < ε[i]
    end
    return certified, certified && conj_inside && real_system
end

function _schur_certify_f64!(
        c::CertifyCache, lu::SolverLU, x̃::Vector{ComplexF64},
        p::Union{Nothing, Vector{ComplexF64}}, real_system::Bool
    )::Tuple{Bool, Bool}
    sw = c.schur_work::_SchurCertWork
    sinv = c.struct_inv::LA.StructInvWork
    n = length(x̃)
    xb, rb, Δb, x₁, J, ε, row = c.xb, c.rb, c.Δb, c.x₁, c.J, c.ε, c.row

    if sw.tag == LU_CONST_ROW && lu.tag == LU_CONST_ROW
        w = sw.cr::_ConstRowCertWork
        cr = lu.const_row::LA.ConstRowSchurLU
        _const_row_prepare!(w, cr, sinv) || return (false, false)
        @inbounds for i in 1:n
            xb[i] = CDisk(x̃[i])
        end
        ModelKit.execute!(rb, c.eval_ball, xb, p)
        _const_row_delta!(Δb, ε, w, cr.spec, w.Sinv, w.Sinva, w.J21, w.J21a, rb, x̃) || return (false, false)
        for attempt in 1:2
            @inbounds for i in 1:n
                xb[i] = CDisk(x̃[i], ε[i])
            end
            ModelKit.evaluate_and_jacobian!(nothing, J, c.tapes_ball, xb, p)
            if _const_row_krawczyk_rows!(row, w, cr.spec, w.Sinv, w.Sinva, w.J21, w.J21a, J, ε)
                cert, is_r = _finalize_krawczyk_box!(x₁, x̃, Δb, row, ε, real_system)
                if cert
                    res = 0.0
                    @inbounds for i in 1:n
                        a = abs(rb[i].m)
                        a > res && (res = a)
                    end
                    anorm = maximum(w.col_l1; init = 0.0)
                    c.last_residual = res
                    c.last_cond = max(1.0, anorm * _const_row_cinv_norm1(w, cr.spec, w.Sinva, w.J21a))
                    c.last_cert_schur = true
                    return (true, is_r)
                end
            end
            attempt == 2 && break
            bumped = false
            @inbounds for i in 1:n
                r = row[i]
                isfinite(r) || return (false, false)
                need = BALL_INFLATION * max(disk_mag(Δb[i]) + r, eps() * abs(x̃[i]), floatmin(Float64))
                isfinite(need) || return (false, false)
                if need > ε[i]
                    ε[i] = need
                    bumped = true
                end
            end
            bumped || break
        end
        return (false, false)
    elseif sw.tag == LU_BLOCK_SCHUR && lu.tag == LU_BLOCK_SCHUR
        w = sw.bs::_BlockSchurCertWork
        bs = lu.block_schur::LA.BlockSchurLU
        _block_schur_prepare!(w, bs, sinv) || return (false, false)
        @inbounds for i in 1:n
            xb[i] = CDisk(x̃[i])
        end
        ModelKit.execute!(rb, c.eval_ball, xb, p)
        _block_schur_delta!(Δb, ε, w, bs, rb, x̃) || return (false, false)
        for attempt in 1:2
            @inbounds for i in 1:n
                xb[i] = CDisk(x̃[i], ε[i])
            end
            ModelKit.evaluate_and_jacobian!(nothing, J, c.tapes_ball, xb, p)
            if _block_schur_krawczyk_rows!(row, w, bs, J, ε)
                cert, is_r = _finalize_krawczyk_box!(x₁, x̃, Δb, row, ε, real_system)
                if cert
                    res = 0.0
                    @inbounds for i in 1:n
                        a = abs(rb[i].m)
                        a > res && (res = a)
                    end
                    anorm = maximum(w.col_l1; init = 0.0)
                    c.last_residual = res
                    c.last_cond = max(1.0, anorm * _block_schur_cinv_norm1(w, bs))
                    c.last_cert_schur = true
                    return (true, is_r)
                end
            end
            attempt == 2 && break
            bumped = false
            @inbounds for i in 1:n
                r = row[i]
                isfinite(r) || return (false, false)
                need = BALL_INFLATION * max(disk_mag(Δb[i]) + r, eps() * abs(x̃[i]), floatmin(Float64))
                isfinite(need) || return (false, false)
                if need > ε[i]
                    ε[i] = need
                    bumped = true
                end
            end
            bumped || break
        end
        return (false, false)
    end
    return (false, false)
end

# Int-coded wrapper for 0-allocation `@cold` dispatch from `_certify_endpoint_f64!`:
# `0` = not certified, `1` = certified (not proven real), `2` = certified real.
@noinline function _schur_certify_f64_code!(
        c::CertifyCache, lu::SolverLU, x̃::Vector{ComplexF64},
        p::Union{Nothing, Vector{ComplexF64}}, real_system::Bool
    )::Int
    cert, is_r = _schur_certify_f64!(c, lu, x̃, p, real_system)
    return cert ? (is_r ? 2 : 1) : 0
end

# Reuse the active factorized Schur preconditioner in `c.schur_work` (already populated by
# `_schur_certify_f64!`) to test contraction on a widened uniqueness box `c.J` without
# forming the dense inverse `c.C`.
function _schur_widen_krawczyk_rows!(c::CertifyCache, ε::Vector{Float64})::Bool
    sw = c.schur_work
    sw === nothing && return false
    if sw.tag == LU_CONST_ROW
        w = sw.cr::_ConstRowCertWork
        cr = c.LU.const_row::LA.ConstRowSchurLU
        return _const_row_krawczyk_rows!(c.row, w, cr.spec, w.Sinv, w.Sinva, w.J21, w.J21a, c.J, ε)
    elseif sw.tag == LU_BLOCK_SCHUR
        w = sw.bs::_BlockSchurCertWork
        bs = c.LU.block_schur::LA.BlockSchurLU
        return _block_schur_krawczyk_rows!(c.row, w, bs, c.J, ε)
    end
    return false
end
