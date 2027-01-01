# W-wide cross-path SIMD Householder QR factorization (`BatchQR{W}`) and
# tagged wrapper for the same SIMD width (`BatchSolverLU{W}`).

@inline function _rmul_vec(a::ComplexVec{W}, d::NTuple{W, Float64}) where {W}
    ar, ai = a.r, a.i
    return ComplexVec{W}(
        ntuple(w -> @inbounds(ar[w] * d[w]), Val(W)),
        ntuple(w -> @inbounds(ai[w] * d[w]), Val(W)),
    )
end

@static if !WASM_BUILD
    # 2-lane NEON conjugate multiply-add: `conj(a) * b + c`
    @inline function _fcmadd2(ar::_V2, ai::_V2, br::_V2, bi::_V2, cr::_V2, ci::_V2)
        nr = (
            muladd(ar[1], br[1], muladd(ai[1], bi[1], cr[1])),
            muladd(ar[2], br[2], muladd(ai[2], bi[2], cr[2])),
        )
        ni = (
            muladd(ar[1], bi[1], muladd(-ai[1], br[1], ci[1])),
            muladd(ar[2], bi[2], muladd(-ai[2], br[2], ci[2])),
        )
        (nr, ni)
    end
    @inline function _fmadd2(ar::_V2, ai::_V2, br::_V2, bi::_V2, cr::_V2, ci::_V2)
        nr = (
            muladd(ar[1], br[1], muladd(-ai[1], bi[1], cr[1])),
            muladd(ar[2], br[2], muladd(-ai[2], bi[2], cr[2])),
        )
        ni = (
            muladd(ar[1], bi[1], muladd(ai[1], br[1], ci[1])),
            muladd(ar[2], bi[2], muladd(ai[2], br[2], ci[2])),
        )
        (nr, ni)
    end
    @inline function _csub2(ar::_V2, ai::_V2, br::_V2, bi::_V2)
        ((ar[1] - br[1], ar[2] - br[2]), (ai[1] - bi[1], ai[2] - bi[2]))
    end
    @inline function _rmul2(ar::_V2, ai::_V2, d::_V2)
        ((ar[1] * d[1], ar[2] * d[2]), (ai[1] * d[1], ai[2] * d[2]))
    end
end

struct BatchQR{W}
    m::Int
    n::Int
    equilibrate::Bool
    M::Matrix{ComplexVec{W}}
    τ::Vector{ComplexVec{W}}
    invd::Matrix{Float64}
    iv1::Vector{ComplexVec{W}}
    bbuf::Vector{ComplexVec{W}}
    T::Vector{ComplexVec{W}}        # 10-entry packed lower-triangular 4×4 compact-WY T
    row_scale::Matrix{Float64}
    norm2::Vector{Float64}
    orth_res::Vector{Float64}
    nonsingular::Vector{Bool}
end

function BatchQR{W}(m::Int, n::Int; equilibrate::Bool = m == n) where {W}
    m >= n >= 0 || throw(ArgumentError("BatchQR requires m >= n >= 0, got ($m, $n)"))
    z = zero(ComplexVec{W})
    return BatchQR{W}(
        m, n, equilibrate, fill(z, m, n), fill(z, n), zeros(Float64, W, n),
        fill(z, 1), fill(z, m), fill(z, 10), ones(Float64, W, m),
        zeros(Float64, W), zeros(Float64, W), fill(false, W)
    )
end

@inline function _batch_qr_apply_vec!(
        M::Matrix{ComplexVec{W}}, v::AbstractVector{ComplexVec{W}},
        k::Int, m::Int, tk::ComplexVec{W}
    ) where {W}
    return @inbounds begin
        s = v[k]
        for i in (k + 1):m
            s = op_muladd(conj(M[i, k]), v[i], s)
        end
        wv = _cmul_vec(tk, s)
        v[k] = v[k] - wv
        for i in (k + 1):m
            v[i] = _fnmadd(M[i, k], wv, v[i])
        end
    end
end

@noinline function _batch_qr_reflector_lane_safe!(
        raw, raw_tau, invd, raw_iv1, ok, k::Int, m::Int, w::Int, W::Int,
    )
    wi = W + w
    @inbounds begin
        mmax = 0.0
        for i in k:m
            v = max(abs(raw[w, i, k]), abs(raw[wi, i, k]))
            if !isfinite(v)
                ok[w] = false
                raw_tau[w, k] = 0.0; raw_tau[wi, k] = 0.0; invd[w, k] = 0.0
                raw_iv1[w, 1] = 0.0; raw_iv1[wi, 1] = 0.0
                return
            end
            v > mmax && (mmax = v)
        end
        if mmax == 0.0
            ok[w] = false
            raw_tau[w, k] = 0.0; raw_tau[wi, k] = 0.0; invd[w, k] = 0.0
            raw_iv1[w, 1] = 0.0; raw_iv1[wi, 1] = 0.0
            return
        end
        sh = -exponent(mmax)
        s = 0.0
        for i in k:m
            rr = ldexp(raw[w, i, k], sh); ii = ldexp(raw[wi, i, k], sh)
            s = muladd(rr, rr, muladd(ii, ii, s))
        end
        β_s, iv1r, iv1i, tr, ti, inv_β_s =
            _householder_step_f64(ldexp(raw[w, k, k], sh), ldexp(raw[wi, k, k], sh), sqrt(s))
        for i in (k + 1):m
            rr = ldexp(raw[w, i, k], sh); ii = ldexp(raw[wi, i, k], sh)
            raw[w, i, k] = muladd(rr, iv1r, -ii * iv1i)
            raw[wi, i, k] = muladd(rr, iv1i, ii * iv1r)
        end
        β = ldexp(β_s, -sh); inv_β = ldexp(inv_β_s, sh)
        if !isfinite(β) || !isfinite(inv_β)
            ok[w] = false
            raw_tau[w, k] = 0.0; raw_tau[wi, k] = 0.0; invd[w, k] = 0.0
            raw_iv1[w, 1] = 0.0; raw_iv1[wi, 1] = 0.0
            return
        end
        raw[w, k, k] = β; raw[wi, k, k] = 0.0
        raw_tau[w, k] = tr; raw_tau[wi, k] = ti; invd[w, k] = inv_β
        raw_iv1[w, 1] = 1.0; raw_iv1[wi, 1] = 0.0
    end
    return nothing
end

@static if !WASM_BUILD
    @inline _cneg2(ar::_V2, ai::_V2) = ((-ar[1], -ar[2]), (-ai[1], -ai[2]))

    # Apply single reflector k (in col k of M) to columns j_lo:j_hi of M using zero-spill 2-lane NEON.
    @noinline function _qr_apply_cols_2l!(
            M::Matrix{ComplexVec8}, τ::Vector{ComplexVec8},
            k::Int, j_lo::Int, j_hi::Int, m::Int,
        )
        j_lo > j_hi && return nothing
        GC.@preserve M τ begin
            pM = Ptr{Float64}(pointer(M))
            pTau = Ptr{Float64}(pointer(τ)) + ((k - 1) << 7)
            col_bytes = m << 7
            pk0 = pM + (k - 1) * col_bytes + ((k - 1) << 7)
            for h in 0:3
                hoff = h << 4
                tr, ti = _load_c2(pTau + hoff)
                pk = pk0 + hoff
                pj = pM + (j_lo - 1) * col_bytes + ((k - 1) << 7) + hoff
                for _ in j_lo:j_hi
                    sr, si = _load_c2(pj)
                    qu = pk + 128; qa = pj + 128
                    for _ in (k + 1):m
                        ur, ui = _load_c2(qu)
                        ar, ai = _load_c2(qa)
                        sr, si = _fcmadd2(ur, ui, ar, ai, sr, si)
                        qu += 128; qa += 128
                    end
                    wr, wi = _cmul2(tr, ti, sr, si)
                    a0r, a0i = _load_c2(pj)
                    a0r, a0i = _csub2(a0r, a0i, wr, wi)
                    _store_c2(pj, a0r, a0i)
                    qu = pk + 128; qa = pj + 128
                    for _ in (k + 1):m
                        ur, ui = _load_c2(qu)
                        ar, ai = _load_c2(qa)
                        ar, ai = _fnmadd2(ur, ui, wr, wi, ar, ai)
                        _store_c2(qa, ar, ai)
                        qu += 128; qa += 128
                    end
                    pj += col_bytes
                end
            end
        end
        nothing
    end

    # Build packed 10-entry lower-triangular 4×4 compact-WY T for panel j0..j0+3.
    @noinline function _qr_build_T4_2l!(
            T::Vector{ComplexVec8}, M::Matrix{ComplexVec8}, τ::Vector{ComplexVec8},
            j0::Int, m::Int,
        )
        GC.@preserve T M τ begin
            pT = Ptr{Float64}(pointer(T))
            pM = Ptr{Float64}(pointer(M))
            pTau = Ptr{Float64}(pointer(τ)) + ((j0 - 1) << 7)
            col_bytes = m << 7
            pY0 = pM + (j0 - 1) * col_bytes + ((j0 - 1) << 7)
            pY1 = pY0 + col_bytes
            pY2 = pY1 + col_bytes
            pY3 = pY2 + col_bytes
            for h in 0:3
                hoff = h << 4
                t11r, t11i = _load_c2(pTau + hoff)
                t22r, t22i = _load_c2(pTau + 128 + hoff)
                t33r, t33i = _load_c2(pTau + 256 + hoff)
                t44r, t44i = _load_c2(pTau + 384 + hoff)

                y10r, y10i = _load_c2(pY0 + 128 + hoff)
                y20r, y20i = _load_c2(pY0 + 256 + hoff)
                y30r, y30i = _load_c2(pY0 + 384 + hoff)
                y21r, y21i = _load_c2(pY1 + 256 + hoff)
                y31r, y31i = _load_c2(pY1 + 384 + hoff)
                y32r, y32i = _load_c2(pY2 + 384 + hoff)

                z21r, z21i = _fcmadd2(y21r, y21i, y20r, y20i, y10r, y10i)
                z21r, z21i = _fcmadd2(y31r, y31i, y30r, y30i, z21r, z21i)
                z31r, z31i = _fcmadd2(y32r, y32i, y30r, y30i, y20r, y20i)
                z32r, z32i = _fcmadd2(y32r, y32i, y31r, y31i, y21r, y21i)
                z41r, z41i = y30r, y30i
                z42r, z42i = y31r, y31i
                z43r, z43i = y32r, y32i

                q0 = pY0 + 512 + hoff
                q1 = pY1 + 512 + hoff
                q2 = pY2 + 512 + hoff
                q3 = pY3 + 512 + hoff
                for _ in (j0 + 4):m
                    a0r, a0i = _load_c2(q0)
                    a1r, a1i = _load_c2(q1)
                    a2r, a2i = _load_c2(q2)
                    a3r, a3i = _load_c2(q3)
                    z21r, z21i = _fcmadd2(a1r, a1i, a0r, a0i, z21r, z21i)
                    z31r, z31i = _fcmadd2(a2r, a2i, a0r, a0i, z31r, z31i)
                    z32r, z32i = _fcmadd2(a2r, a2i, a1r, a1i, z32r, z32i)
                    z41r, z41i = _fcmadd2(a3r, a3i, a0r, a0i, z41r, z41i)
                    z42r, z42i = _fcmadd2(a3r, a3i, a1r, a1i, z42r, z42i)
                    z43r, z43i = _fcmadd2(a3r, a3i, a2r, a2i, z43r, z43i)
                    q0 += 128; q1 += 128; q2 += 128; q3 += 128
                end

                # Row 2: T21 = -T22 * (z21 * T11)
                nt22r, nt22i = _cneg2(t22r, t22i)
                sr, si = _cmul2(z21r, z21i, t11r, t11i)
                t21r, t21i = _cmul2(nt22r, nt22i, sr, si)

                # Row 3: T31 = -T33 * (z31*T11 + z32*T21), T32 = -T33 * (z32*T22)
                nt33r, nt33i = _cneg2(t33r, t33i)
                sr, si = _cmul2(z31r, z31i, t11r, t11i)
                sr, si = _fmadd2(z32r, z32i, t21r, t21i, sr, si)
                t31r, t31i = _cmul2(nt33r, nt33i, sr, si)
                sr, si = _cmul2(z32r, z32i, t22r, t22i)
                t32r, t32i = _cmul2(nt33r, nt33i, sr, si)

                # Row 4: T41..T43 = -T44 * [z41,z42,z43] * T3
                nt44r, nt44i = _cneg2(t44r, t44i)
                sr, si = _cmul2(z41r, z41i, t11r, t11i)
                sr, si = _fmadd2(z42r, z42i, t21r, t21i, sr, si)
                sr, si = _fmadd2(z43r, z43i, t31r, t31i, sr, si)
                t41r, t41i = _cmul2(nt44r, nt44i, sr, si)
                sr, si = _cmul2(z42r, z42i, t22r, t22i)
                sr, si = _fmadd2(z43r, z43i, t32r, t32i, sr, si)
                t42r, t42i = _cmul2(nt44r, nt44i, sr, si)
                sr, si = _cmul2(z43r, z43i, t33r, t33i)
                t43r, t43i = _cmul2(nt44r, nt44i, sr, si)

                pt = pT + hoff
                _store_c2(pt, t11r, t11i)
                _store_c2(pt + 128, t21r, t21i)
                _store_c2(pt + 256, t22r, t22i)
                _store_c2(pt + 384, t31r, t31i)
                _store_c2(pt + 512, t32r, t32i)
                _store_c2(pt + 640, t33r, t33i)
                _store_c2(pt + 768, t41r, t41i)
                _store_c2(pt + 896, t42r, t42i)
                _store_c2(pt + 1024, t43r, t43i)
                _store_c2(pt + 1152, t44r, t44i)
            end
        end
        nothing
    end

    # Apply (I - Y T Y^H) from panel j0..j0+3 to trailing columns (j0+4):n using zero-spill 2-lane NEON.
    @noinline function _qr_apply_wy4_2l!(
            M::Matrix{ComplexVec8}, T::Vector{ComplexVec8},
            j0::Int, m::Int, n::Int,
        )
        j_start = j0 + 4
        j_start > n && return nothing
        GC.@preserve M T begin
            pM = Ptr{Float64}(pointer(M))
            pT = Ptr{Float64}(pointer(T))
            col_bytes = m << 7
            pY0 = pM + (j0 - 1) * col_bytes + ((j0 - 1) << 7)
            pY1 = pY0 + col_bytes
            pY2 = pY1 + col_bytes
            pY3 = pY2 + col_bytes
            for h in 0:3
                hoff = h << 4
                pt = pT + hoff
                py0 = pY0 + hoff; py1 = pY1 + hoff; py2 = pY2 + hoff; py3 = pY3 + hoff
                j = j_start
                pA = pM + (j_start - 1) * col_bytes + ((j0 - 1) << 7) + hoff
                while j + 1 <= n
                    pB = pA + col_bytes
                    # Pass 1 top 4 rows: Z = Y_top^H * A_top
                    a0r, a0i = _load_c2(pA);       a1r, a1i = _load_c2(pA + 128)
                    a2r, a2i = _load_c2(pA + 256); a3r, a3i = _load_c2(pA + 384)
                    b0r, b0i = _load_c2(pB);       b1r, b1i = _load_c2(pB + 128)
                    b2r, b2i = _load_c2(pB + 256); b3r, b3i = _load_c2(pB + 384)

                    yr, yi = _load_c2(py0 + 128)
                    z0ar, z0ai = _fcmadd2(yr, yi, a1r, a1i, a0r, a0i)
                    z0br, z0bi = _fcmadd2(yr, yi, b1r, b1i, b0r, b0i)
                    yr, yi = _load_c2(py0 + 256)
                    z0ar, z0ai = _fcmadd2(yr, yi, a2r, a2i, z0ar, z0ai)
                    z0br, z0bi = _fcmadd2(yr, yi, b2r, b2i, z0br, z0bi)
                    yr, yi = _load_c2(py0 + 384)
                    z0ar, z0ai = _fcmadd2(yr, yi, a3r, a3i, z0ar, z0ai)
                    z0br, z0bi = _fcmadd2(yr, yi, b3r, b3i, z0br, z0bi)

                    yr, yi = _load_c2(py1 + 256)
                    z1ar, z1ai = _fcmadd2(yr, yi, a2r, a2i, a1r, a1i)
                    z1br, z1bi = _fcmadd2(yr, yi, b2r, b2i, b1r, b1i)
                    yr, yi = _load_c2(py1 + 384)
                    z1ar, z1ai = _fcmadd2(yr, yi, a3r, a3i, z1ar, z1ai)
                    z1br, z1bi = _fcmadd2(yr, yi, b3r, b3i, z1br, z1bi)

                    yr, yi = _load_c2(py2 + 384)
                    z2ar, z2ai = _fcmadd2(yr, yi, a3r, a3i, a2r, a2i)
                    z2br, z2bi = _fcmadd2(yr, yi, b3r, b3i, b2r, b2i)

                    z3ar, z3ai = a3r, a3i
                    z3br, z3bi = b3r, b3i

                    # Pass 1 bottom rows: Z += Y_bot^H * A_bot
                    q0 = py0 + 512; q1 = py1 + 512; q2 = py2 + 512; q3 = py3 + 512
                    qa = pA + 512; qb = pB + 512
                    for _ in j_start:m
                        ar, ai = _load_c2(qa)
                        br, bi = _load_c2(qb)
                        yr, yi = _load_c2(q0)
                        z0ar, z0ai = _fcmadd2(yr, yi, ar, ai, z0ar, z0ai)
                        z0br, z0bi = _fcmadd2(yr, yi, br, bi, z0br, z0bi)
                        yr, yi = _load_c2(q1)
                        z1ar, z1ai = _fcmadd2(yr, yi, ar, ai, z1ar, z1ai)
                        z1br, z1bi = _fcmadd2(yr, yi, br, bi, z1br, z1bi)
                        yr, yi = _load_c2(q2)
                        z2ar, z2ai = _fcmadd2(yr, yi, ar, ai, z2ar, z2ai)
                        z2br, z2bi = _fcmadd2(yr, yi, br, bi, z2br, z2bi)
                        yr, yi = _load_c2(q3)
                        z3ar, z3ai = _fcmadd2(yr, yi, ar, ai, z3ar, z3ai)
                        z3br, z3bi = _fcmadd2(yr, yi, br, bi, z3br, z3bi)
                        q0 += 128; q1 += 128; q2 += 128; q3 += 128; qa += 128; qb += 128
                    end

                    # W = T * Z (lower-triangular 4×4, reverse order in place)
                    tr, ti = _load_c2(pt + 1152)
                    w3ar, w3ai = _cmul2(tr, ti, z3ar, z3ai)
                    w3br, w3bi = _cmul2(tr, ti, z3br, z3bi)
                    tr, ti = _load_c2(pt + 1024)
                    w3ar, w3ai = _fmadd2(tr, ti, z2ar, z2ai, w3ar, w3ai)
                    w3br, w3bi = _fmadd2(tr, ti, z2br, z2bi, w3br, w3bi)
                    tr, ti = _load_c2(pt + 896)
                    w3ar, w3ai = _fmadd2(tr, ti, z1ar, z1ai, w3ar, w3ai)
                    w3br, w3bi = _fmadd2(tr, ti, z1br, z1bi, w3br, w3bi)
                    tr, ti = _load_c2(pt + 768)
                    w3ar, w3ai = _fmadd2(tr, ti, z0ar, z0ai, w3ar, w3ai)
                    w3br, w3bi = _fmadd2(tr, ti, z0br, z0bi, w3br, w3bi)

                    tr, ti = _load_c2(pt + 640)
                    w2ar, w2ai = _cmul2(tr, ti, z2ar, z2ai)
                    w2br, w2bi = _cmul2(tr, ti, z2br, z2bi)
                    tr, ti = _load_c2(pt + 512)
                    w2ar, w2ai = _fmadd2(tr, ti, z1ar, z1ai, w2ar, w2ai)
                    w2br, w2bi = _fmadd2(tr, ti, z1br, z1bi, w2br, w2bi)
                    tr, ti = _load_c2(pt + 384)
                    w2ar, w2ai = _fmadd2(tr, ti, z0ar, z0ai, w2ar, w2ai)
                    w2br, w2bi = _fmadd2(tr, ti, z0br, z0bi, w2br, w2bi)

                    tr, ti = _load_c2(pt + 256)
                    w1ar, w1ai = _cmul2(tr, ti, z1ar, z1ai)
                    w1br, w1bi = _cmul2(tr, ti, z1br, z1bi)
                    tr, ti = _load_c2(pt + 128)
                    w1ar, w1ai = _fmadd2(tr, ti, z0ar, z0ai, w1ar, w1ai)
                    w1br, w1bi = _fmadd2(tr, ti, z0br, z0bi, w1br, w1bi)

                    tr, ti = _load_c2(pt)
                    w0ar, w0ai = _cmul2(tr, ti, z0ar, z0ai)
                    w0br, w0bi = _cmul2(tr, ti, z0br, z0bi)

                    # Pass 2 top 4 rows: A_top -= Y_top * W
                    ar, ai = _load_c2(pA); br, bi = _load_c2(pB)
                    ar, ai = _csub2(ar, ai, w0ar, w0ai); br, bi = _csub2(br, bi, w0br, w0bi)
                    _store_c2(pA, ar, ai); _store_c2(pB, br, bi)

                    ar, ai = _load_c2(pA + 128); br, bi = _load_c2(pB + 128)
                    yr, yi = _load_c2(py0 + 128)
                    ar, ai = _fnmadd2(yr, yi, w0ar, w0ai, ar, ai); ar, ai = _csub2(ar, ai, w1ar, w1ai)
                    br, bi = _fnmadd2(yr, yi, w0br, w0bi, br, bi); br, bi = _csub2(br, bi, w1br, w1bi)
                    _store_c2(pA + 128, ar, ai); _store_c2(pB + 128, br, bi)

                    ar, ai = _load_c2(pA + 256); br, bi = _load_c2(pB + 256)
                    yr, yi = _load_c2(py0 + 256)
                    ar, ai = _fnmadd2(yr, yi, w0ar, w0ai, ar, ai); br, bi = _fnmadd2(yr, yi, w0br, w0bi, br, bi)
                    yr, yi = _load_c2(py1 + 256)
                    ar, ai = _fnmadd2(yr, yi, w1ar, w1ai, ar, ai); ar, ai = _csub2(ar, ai, w2ar, w2ai)
                    br, bi = _fnmadd2(yr, yi, w1br, w1bi, br, bi); br, bi = _csub2(br, bi, w2br, w2bi)
                    _store_c2(pA + 256, ar, ai); _store_c2(pB + 256, br, bi)

                    ar, ai = _load_c2(pA + 384); br, bi = _load_c2(pB + 384)
                    yr, yi = _load_c2(py0 + 384)
                    ar, ai = _fnmadd2(yr, yi, w0ar, w0ai, ar, ai); br, bi = _fnmadd2(yr, yi, w0br, w0bi, br, bi)
                    yr, yi = _load_c2(py1 + 384)
                    ar, ai = _fnmadd2(yr, yi, w1ar, w1ai, ar, ai); br, bi = _fnmadd2(yr, yi, w1br, w1bi, br, bi)
                    yr, yi = _load_c2(py2 + 384)
                    ar, ai = _fnmadd2(yr, yi, w2ar, w2ai, ar, ai); ar, ai = _csub2(ar, ai, w3ar, w3ai)
                    br, bi = _fnmadd2(yr, yi, w2br, w2bi, br, bi); br, bi = _csub2(br, bi, w3br, w3bi)
                    _store_c2(pA + 384, ar, ai); _store_c2(pB + 384, br, bi)

                    # Pass 2 bottom rows: A_bot -= Y_bot * W
                    q0 = py0 + 512; q1 = py1 + 512; q2 = py2 + 512; q3 = py3 + 512
                    qa = pA + 512; qb = pB + 512
                    for _ in j_start:m
                        ar, ai = _load_c2(qa)
                        br, bi = _load_c2(qb)
                        yr, yi = _load_c2(q0)
                        ar, ai = _fnmadd2(yr, yi, w0ar, w0ai, ar, ai)
                        br, bi = _fnmadd2(yr, yi, w0br, w0bi, br, bi)
                        yr, yi = _load_c2(q1)
                        ar, ai = _fnmadd2(yr, yi, w1ar, w1ai, ar, ai)
                        br, bi = _fnmadd2(yr, yi, w1br, w1bi, br, bi)
                        yr, yi = _load_c2(q2)
                        ar, ai = _fnmadd2(yr, yi, w2ar, w2ai, ar, ai)
                        br, bi = _fnmadd2(yr, yi, w2br, w2bi, br, bi)
                        yr, yi = _load_c2(q3)
                        ar, ai = _fnmadd2(yr, yi, w3ar, w3ai, ar, ai)
                        br, bi = _fnmadd2(yr, yi, w3br, w3bi, br, bi)
                        _store_c2(qa, ar, ai)
                        _store_c2(qb, br, bi)
                        q0 += 128; q1 += 128; q2 += 128; q3 += 128; qa += 128; qb += 128
                    end

                    pA += 2 * col_bytes
                    j += 2
                end
                if j == n
                    a0r, a0i = _load_c2(pA);       a1r, a1i = _load_c2(pA + 128)
                    a2r, a2i = _load_c2(pA + 256); a3r, a3i = _load_c2(pA + 384)
                    yr, yi = _load_c2(py0 + 128); z0r, z0i = _fcmadd2(yr, yi, a1r, a1i, a0r, a0i)
                    yr, yi = _load_c2(py0 + 256); z0r, z0i = _fcmadd2(yr, yi, a2r, a2i, z0r, z0i)
                    yr, yi = _load_c2(py0 + 384); z0r, z0i = _fcmadd2(yr, yi, a3r, a3i, z0r, z0i)
                    yr, yi = _load_c2(py1 + 256); z1r, z1i = _fcmadd2(yr, yi, a2r, a2i, a1r, a1i)
                    yr, yi = _load_c2(py1 + 384); z1r, z1i = _fcmadd2(yr, yi, a3r, a3i, z1r, z1i)
                    yr, yi = _load_c2(py2 + 384); z2r, z2i = _fcmadd2(yr, yi, a3r, a3i, a2r, a2i)
                    z3r, z3i = a3r, a3i
                    q0 = py0 + 512; q1 = py1 + 512; q2 = py2 + 512; q3 = py3 + 512; qa = pA + 512
                    for _ in j_start:m
                        ar, ai = _load_c2(qa)
                        yr, yi = _load_c2(q0); z0r, z0i = _fcmadd2(yr, yi, ar, ai, z0r, z0i)
                        yr, yi = _load_c2(q1); z1r, z1i = _fcmadd2(yr, yi, ar, ai, z1r, z1i)
                        yr, yi = _load_c2(q2); z2r, z2i = _fcmadd2(yr, yi, ar, ai, z2r, z2i)
                        yr, yi = _load_c2(q3); z3r, z3i = _fcmadd2(yr, yi, ar, ai, z3r, z3i)
                        q0 += 128; q1 += 128; q2 += 128; q3 += 128; qa += 128
                    end
                    tr, ti = _load_c2(pt + 1152); w3r, w3i = _cmul2(tr, ti, z3r, z3i)
                    tr, ti = _load_c2(pt + 1024); w3r, w3i = _fmadd2(tr, ti, z2r, z2i, w3r, w3i)
                    tr, ti = _load_c2(pt + 896);  w3r, w3i = _fmadd2(tr, ti, z1r, z1i, w3r, w3i)
                    tr, ti = _load_c2(pt + 768);  w3r, w3i = _fmadd2(tr, ti, z0r, z0i, w3r, w3i)
                    tr, ti = _load_c2(pt + 640);  w2r, w2i = _cmul2(tr, ti, z2r, z2i)
                    tr, ti = _load_c2(pt + 512);  w2r, w2i = _fmadd2(tr, ti, z1r, z1i, w2r, w2i)
                    tr, ti = _load_c2(pt + 384);  w2r, w2i = _fmadd2(tr, ti, z0r, z0i, w2r, w2i)
                    tr, ti = _load_c2(pt + 256);  w1r, w1i = _cmul2(tr, ti, z1r, z1i)
                    tr, ti = _load_c2(pt + 128);  w1r, w1i = _fmadd2(tr, ti, z0r, z0i, w1r, w1i)
                    tr, ti = _load_c2(pt);        w0r, w0i = _cmul2(tr, ti, z0r, z0i)

                    ar, ai = _csub2(a0r, a0i, w0r, w0i); _store_c2(pA, ar, ai)
                    yr, yi = _load_c2(py0 + 128)
                    ar, ai = _fnmadd2(yr, yi, w0r, w0i, a1r, a1i); ar, ai = _csub2(ar, ai, w1r, w1i)
                    _store_c2(pA + 128, ar, ai)
                    yr, yi = _load_c2(py0 + 256); ar, ai = _fnmadd2(yr, yi, w0r, w0i, a2r, a2i)
                    yr, yi = _load_c2(py1 + 256); ar, ai = _fnmadd2(yr, yi, w1r, w1i, ar, ai)
                    ar, ai = _csub2(ar, ai, w2r, w2i); _store_c2(pA + 256, ar, ai)
                    yr, yi = _load_c2(py0 + 384); ar, ai = _fnmadd2(yr, yi, w0r, w0i, a3r, a3i)
                    yr, yi = _load_c2(py1 + 384); ar, ai = _fnmadd2(yr, yi, w1r, w1i, ar, ai)
                    yr, yi = _load_c2(py2 + 384); ar, ai = _fnmadd2(yr, yi, w2r, w2i, ar, ai)
                    ar, ai = _csub2(ar, ai, w3r, w3i); _store_c2(pA + 384, ar, ai)

                    q0 = py0 + 512; q1 = py1 + 512; q2 = py2 + 512; q3 = py3 + 512; qa = pA + 512
                    for _ in j_start:m
                        ar, ai = _load_c2(qa)
                        yr, yi = _load_c2(q0); ar, ai = _fnmadd2(yr, yi, w0r, w0i, ar, ai)
                        yr, yi = _load_c2(q1); ar, ai = _fnmadd2(yr, yi, w1r, w1i, ar, ai)
                        yr, yi = _load_c2(q2); ar, ai = _fnmadd2(yr, yi, w2r, w2i, ar, ai)
                        yr, yi = _load_c2(q3); ar, ai = _fnmadd2(yr, yi, w3r, w3i, ar, ai)
                        _store_c2(qa, ar, ai)
                        q0 += 128; q1 += 128; q2 += 128; q3 += 128; qa += 128
                    end
                end
            end
        end
        nothing
    end

    # Zero-spill 2-lane NEON `batch_ldiv!` for `BatchQR{8}` (row-scale + Q^H b + orth_res + R \ b).
    @noinline function _batch_qr_ldiv_2l!(
            X::Vector{ComplexVec8}, F::BatchQR{8}, B::Vector{ComplexVec8},
        )
        m, n, M, τ, invd, bbuf, rs = F.m, F.n, F.M, F.τ, F.invd, F.bbuf, F.row_scale
        GC.@preserve X B M τ invd bbuf rs begin
            pX = Ptr{Float64}(pointer(X))
            pB = Ptr{Float64}(pointer(B))
            pM = Ptr{Float64}(pointer(M))
            pTau = Ptr{Float64}(pointer(τ))
            pInvd = Ptr{Float64}(pointer(invd))
            pBuf = Ptr{Float64}(pointer(bbuf))
            pRs = Ptr{Float64}(pointer(rs))
            col_bytes = m << 7
            for h in 0:3
                hoff = h << 4
                # Scale RHS into bbuf
                pb = pB + hoff; pq = pBuf + hoff; pr = pRs + hoff
                for _ in 1:m
                    br, bi = _load_c2(pb)
                    sc = unsafe_load(Ptr{_V2}(pr))
                    br, bi = _rmul2(br, bi, sc)
                    _store_c2(pq, br, bi)
                    pb += 128; pq += 128; pr += 64
                end
                # Apply Q^H
                pk_col = pM + hoff
                pt = pTau + hoff
                pb_k = pBuf + hoff
                for k in 1:n
                    sr, si = _load_c2(pb_k)
                    qu = pk_col + (k << 7) # M[k+1, k]
                    qb = pb_k + 128
                    for _ in (k + 1):m
                        ur, ui = _load_c2(qu)
                        br, bi = _load_c2(qb)
                        sr, si = _fcmadd2(ur, ui, br, bi, sr, si)
                        qu += 128; qb += 128
                    end
                    tr, ti = _load_c2(pt)
                    wr, wi = _cmul2(tr, ti, sr, si)
                    b0r, b0i = _load_c2(pb_k)
                    b0r, b0i = _csub2(b0r, b0i, wr, wi)
                    _store_c2(pb_k, b0r, b0i)
                    qu = pk_col + (k << 7)
                    qb = pb_k + 128
                    for _ in (k + 1):m
                        ur, ui = _load_c2(qu)
                        br, bi = _load_c2(qb)
                        br, bi = _fnmadd2(ur, ui, wr, wi, br, bi)
                        _store_c2(qb, br, bi)
                        qu += 128; qb += 128
                    end
                    pk_col += col_bytes; pt += 128; pb_k += 128
                end
                # Back-substitution R \ b
                for j in n:-1:1
                    pj_off = (j - 1) << 7
                    br, bi = _load_c2(pBuf + pj_off + hoff)
                    id = unsafe_load(Ptr{_V2}(pInvd + ((j - 1) << 6) + hoff))
                    yr, yi = _rmul2(br, bi, id)
                    _store_c2(pX + pj_off + hoff, yr, yi)
                    qm = pM + (j - 1) * col_bytes + hoff
                    qb = pBuf + hoff
                    for _ in 1:(j - 1)
                        mr, mi = _load_c2(qm)
                        cr, ci = _load_c2(qb)
                        cr, ci = _fnmadd2(mr, mi, yr, yi, cr, ci)
                        _store_c2(qb, cr, ci)
                        qm += 128; qb += 128
                    end
                end
            end
        end
        raw_b = reinterpret(reshape, Float64, bbuf)
        @inbounds for w in 1:8
            ores = 0.0; wi = 8 + w
            for i in (n + 1):m
                v = hypot(raw_b[w, i], raw_b[wi, i])
                ores = max(ores, v)
            end
            F.orth_res[w] = ores * _inv_scale(view(invd, w, :))
        end
        X
    end
end

@noinline function _batch_qr_reflector_col!(
        F::BatchQR{W}, raw, raw_tau, raw_iv1, k::Int,
    ) where {W}
    m, M, invd, norm2, ok = F.m, F.M, F.invd, F.norm2, F.nonsingular
    @inbounds begin
        fill!(norm2, 0.0)
        for i in k:m
            @simd ivdep for w in 1:W
                rr = raw[w, i, k]; ii = raw[W + w, i, k]
                norm2[w] = muladd(rr, rr, muladd(ii, ii, norm2[w]))
            end
        end
        for w in 1:W
            s = norm2[w]
            if 1.0e-290 < s < 1.0e290
                wi = W + w
                β, iv1r, iv1i, tr, ti, inv_β =
                    _householder_step_f64(raw[w, k, k], raw[wi, k, k], sqrt(s))
                raw_iv1[w, 1] = iv1r; raw_iv1[wi, 1] = iv1i
                raw[w, k, k] = β; raw[wi, k, k] = 0.0
                raw_tau[w, k] = tr; raw_tau[wi, k] = ti; invd[w, k] = inv_β
            else
                _batch_qr_reflector_lane_safe!(raw, raw_tau, invd, raw_iv1, ok, k, m, w, W)
            end
        end
        iv1 = F.iv1[1]
        for i in (k + 1):m
            M[i, k] = _cmul_vec(M[i, k], iv1)
        end
    end
    return nothing
end

function _factorize_batch_qr_inplace!(F::BatchQR{W}) where {W}
    m, n, M, τ, invd = F.m, F.n, F.M, F.τ, F.invd
    raw = reinterpret(reshape, Float64, M)
    raw_tau = reinterpret(reshape, Float64, τ)
    raw_iv1 = reinterpret(reshape, Float64, F.iv1)
    rs, ok = F.row_scale, F.nonsingular

    @inbounds begin
        fill!(ok, true); fill!(F.orth_res, 0.0)
        if F.equilibrate && m > 0 && n > 0
            fill!(rs, 0.0)
            for j in 1:n, i in 1:m
                @simd ivdep for w in 1:W
                    v = max(abs(raw[w, i, j]), abs(raw[W + w, i, j]))
                    rs[w, i] = max(v, rs[w, i])
                end
            end
            for k in eachindex(rs)
                rs[k] = _qr_row_scale(rs[k])
            end
            for j in 1:n, i in 1:m
                @simd ivdep for w in 1:W
                    raw[w, i, j] *= rs[w, i]
                    raw[W + w, i, j] *= rs[w, i]
                end
            end
        else
            fill!(rs, 1.0)
        end

        if W == 8 && !WASM_BUILD && n >= 8
            j0 = 1
            while j0 + 3 <= n
                k_end = j0 + 3
                for k in j0:k_end
                    _batch_qr_reflector_col!(F, raw, raw_tau, raw_iv1, k)
                    k < k_end && _qr_apply_cols_2l!(M, τ, k, k + 1, k_end, m)
                end
                if k_end < n
                    _qr_build_T4_2l!(F.T, M, τ, j0, m)
                    _qr_apply_wy4_2l!(M, F.T, j0, m, n)
                end
                j0 += 4
            end
            for k in j0:n
                _batch_qr_reflector_col!(F, raw, raw_tau, raw_iv1, k)
                k < n && _qr_apply_cols_2l!(M, τ, k, k + 1, n, m)
            end
            return F
        end

        for k in 1:n
            _batch_qr_reflector_col!(F, raw, raw_tau, raw_iv1, k)
            tk = τ[k]
            j = k + 1
            while j + 1 <= n
                s1 = M[k, j]; s2 = M[k, j + 1]
                for i in (k + 1):m
                    cu = conj(M[i, k])
                    s1 = op_muladd(cu, M[i, j], s1)
                    s2 = op_muladd(cu, M[i, j + 1], s2)
                end
                w1 = _cmul_vec(tk, s1); w2 = _cmul_vec(tk, s2)
                M[k, j] = M[k, j] - w1; M[k, j + 1] = M[k, j + 1] - w2
                for i in (k + 1):m
                    u = M[i, k]
                    M[i, j] = _fnmadd(u, w1, M[i, j])
                    M[i, j + 1] = _fnmadd(u, w2, M[i, j + 1])
                end
                j += 2
            end
            if j == n
                _batch_qr_apply_vec!(M, view(M, :, j), k, m, tk)
            end
        end
    end
    return F
end

function batch_factorize!(F::BatchQR{W}, A::Matrix{ComplexVec{W}}) where {W}
    copyto!(F.M, A)
    return _factorize_batch_qr_inplace!(F)
end

function batch_ldiv!(X::Vector{ComplexVec{W}}, F::BatchQR{W}, B::Vector{ComplexVec{W}}) where {W}
    if W == 8 && !WASM_BUILD
        return _batch_qr_ldiv_2l!(X, F, B)
    end
    m, n, M, τ, invd, bbuf, rs = F.m, F.n, F.M, F.τ, F.invd, F.bbuf, F.row_scale
    raw_B = reinterpret(reshape, Float64, B)
    raw_b = reinterpret(reshape, Float64, bbuf)
    @inbounds begin
        for i in 1:m
            @simd ivdep for w in 1:W
                sc = rs[w, i]
                raw_b[w, i] = sc * raw_B[w, i]
                raw_b[W + w, i] = sc * raw_B[W + w, i]
            end
        end
        for k in 1:n
            _batch_qr_apply_vec!(M, bbuf, k, m, τ[k])
        end
        for w in 1:W
            ores = 0.0; wi = W + w
            for i in (n + 1):m
                v = hypot(raw_b[w, i], raw_b[wi, i])
                ores = max(ores, v)
            end
            F.orth_res[w] = ores * _inv_scale(view(invd, w, :))
        end
        for j in n:-1:1
            id = ntuple(w -> @inbounds(invd[w, j]), Val(W))
            yj = _rmul_vec(bbuf[j], id)
            X[j] = yj
            for i in 1:(j - 1)
                bbuf[i] = _fnmadd(M[i, j], yj, bbuf[i])
            end
        end
    end
    return X
end

function extract_lane!(dest::SplitQR, src::BatchQR{W}, w::Int) where {W}
    m, n = src.m, src.n
    raw = reinterpret(reshape, Float64, src.M)
    raw_tau = reinterpret(reshape, Float64, src.τ)
    wi = W + w
    @inbounds for j in 1:n, i in 1:m
        dest.re[i, j] = raw[w, i, j]; dest.im[i, j] = raw[wi, i, j]
    end
    @inbounds for k in 1:n
        dest.τr[k] = raw_tau[w, k]; dest.τi[k] = raw_tau[wi, k]
        dest.invd[k] = src.invd[w, k]
    end
    @inbounds for i in 1:m
        dest.row_scale[i] = src.row_scale[w, i]
    end
    dest.orth_res[] = src.orth_res[w]
    dest.nonsingular[] = src.nonsingular[w]
    return dest
end

# ---------------------------------------------------------------------------
# Tagged batch wrapper
# ---------------------------------------------------------------------------
const BLU_SPLIT = UInt8(1)
const BLU_SCHUR = UInt8(2)
const BLU_QR = UInt8(3)
const BLU_BLOCK_SCHUR = UInt8(4)
const BLU_CONST_ROW = UInt8(5)
const BLU_TRI_SCHUR = UInt8(6)
const BLU_BANDED = UInt8(7)
const BLU_SLOT = UInt8(8)  # Only the success flags are shared. Each path owns its factors.

struct BatchSolverLU{W}
    tag::UInt8
    nonsingular::Vector{Bool}
    split::Union{Nothing, BatchSplitLU{W}}
    schur::Union{Nothing, BatchSchurLU{W}}
    qr::Union{Nothing, BatchQR{W}}
    block_schur::Union{Nothing, BatchBlockSchurLU{W}}
    const_row::Union{Nothing, BatchConstRowSchurLU{W}}
    tri_schur::Union{Nothing, BatchTriSchurLU{W}}
    banded::Union{Nothing, BatchBandedLU{W}}
end
BatchSolverLU(F::BatchSplitLU{W}) where {W} = BatchSolverLU{W}(BLU_SPLIT, F.nonsingular, F, nothing, nothing, nothing, nothing, nothing, nothing)
BatchSolverLU(F::BatchSchurLU{W}) where {W} = BatchSolverLU{W}(BLU_SCHUR, F.nonsingular, nothing, F, nothing, nothing, nothing, nothing, nothing)
BatchSolverLU(F::BatchQR{W}) where {W} = BatchSolverLU{W}(BLU_QR, F.nonsingular, nothing, nothing, F, nothing, nothing, nothing, nothing)
BatchSolverLU(F::BatchBlockSchurLU{W}) where {W} = BatchSolverLU{W}(BLU_BLOCK_SCHUR, F.nonsingular, nothing, nothing, nothing, F, nothing, nothing, nothing)
BatchSolverLU(F::BatchConstRowSchurLU{W}) where {W} = BatchSolverLU{W}(BLU_CONST_ROW, F.nonsingular, nothing, nothing, nothing, nothing, F, nothing, nothing)
BatchSolverLU(F::BatchTriSchurLU{W}) where {W} = BatchSolverLU{W}(BLU_TRI_SCHUR, F.nonsingular, nothing, nothing, nothing, nothing, nothing, F, nothing)
BatchSolverLU(F::BatchBandedLU{W}) where {W} = BatchSolverLU{W}(BLU_BANDED, F.nonsingular, nothing, nothing, nothing, nothing, nothing, nothing, F)
BatchSolverLU(F::BatchSolverLU) = F
BatchSolverLU(::Val{:slot}, ::Val{W} = Val(8)) where {W} =
    BatchSolverLU{W}(BLU_SLOT, fill(false, W), nothing, nothing, nothing, nothing, nothing, nothing, nothing)
@noinline function _batch_lu_cold_factorize!(F::BatchSolverLU{W}, A::Matrix{ComplexVec{W}}) where {W}
    t = F.tag
    if t == BLU_BLOCK_SCHUR
        batch_factorize!(F.block_schur::BatchBlockSchurLU{W}, A)
    elseif t == BLU_CONST_ROW
        batch_factorize!(F.const_row::BatchConstRowSchurLU{W}, A)
    elseif t == BLU_TRI_SCHUR
        batch_factorize!(F.tri_schur::BatchTriSchurLU{W}, A)
    else
        batch_factorize!(F.banded::BatchBandedLU{W}, A)
    end
    return F
end
@noinline function _batch_lu_cold_ldiv!(X::Vector{ComplexVec{W}}, F::BatchSolverLU{W}, B::Vector{ComplexVec{W}}) where {W}
    t = F.tag
    if t == BLU_BLOCK_SCHUR
        batch_ldiv!(X, F.block_schur::BatchBlockSchurLU{W}, B)
    elseif t == BLU_CONST_ROW
        batch_ldiv!(X, F.const_row::BatchConstRowSchurLU{W}, B)
    elseif t == BLU_TRI_SCHUR
        batch_ldiv!(X, F.tri_schur::BatchTriSchurLU{W}, B)
    else
        batch_ldiv!(X, F.banded::BatchBandedLU{W}, B)
    end
    return X
end
@noinline function _batch_lu_cold_extract_lane!(dest::SolverLU, src::BatchSolverLU{W}, w::Int) where {W}
    t = src.tag
    if t == BLU_BLOCK_SCHUR
        extract_lane!(dest.block_schur::BlockSchurLU, src.block_schur::BatchBlockSchurLU{W}, w)
    elseif t == BLU_CONST_ROW
        extract_lane!(dest.const_row::ConstRowSchurLU, src.const_row::BatchConstRowSchurLU{W}, w)
    elseif t == BLU_TRI_SCHUR
        extract_lane!(dest.tri_schur::TriSchurLU, src.tri_schur::BatchTriSchurLU{W}, w)
    else
        extract_lane!(dest.banded::BandedLU, src.banded::BatchBandedLU{W}, w)
    end
    return dest
end
@noinline function _batch_lu_cold_try_extract_lane!(dest::SolverLU, src::BatchSolverLU{W}, w::Int)::Bool where {W}
    st = src.tag
    dt = dest.tag
    if st == BLU_BLOCK_SCHUR && dt == LU_BLOCK_SCHUR
        extract_lane!(dest.block_schur::BlockSchurLU, src.block_schur::BatchBlockSchurLU{W}, w)
        return true
    elseif st == BLU_CONST_ROW && dt == LU_CONST_ROW
        extract_lane!(dest.const_row::ConstRowSchurLU, src.const_row::BatchConstRowSchurLU{W}, w)
        return true
    elseif st == BLU_TRI_SCHUR && dt == LU_TRI_SCHUR
        extract_lane!(dest.tri_schur::TriSchurLU, src.tri_schur::BatchTriSchurLU{W}, w)
        return true
    elseif st == BLU_BANDED && dt == LU_BANDED
        extract_lane!(dest.banded::BandedLU, src.banded::BatchBandedLU{W}, w)
        return true
    end
    return false
end

@inline function batch_factorize!(F::BatchSolverLU{W}, A::Matrix{ComplexVec{W}}) where {W}
    t = F.tag
    if t == BLU_SPLIT
        batch_factorize!(F.split::BatchSplitLU{W}, A)
    elseif t == BLU_SCHUR
        batch_factorize!(F.schur::BatchSchurLU{W}, A)
    elseif t == BLU_QR
        batch_factorize!(F.qr::BatchQR{W}, A)
    else
        Base.inferencebarrier(_batch_lu_cold_factorize!)(F, A)
    end
    return F
end
@inline function batch_ldiv!(X::Vector{ComplexVec{W}}, F::BatchSolverLU{W}, B::Vector{ComplexVec{W}}) where {W}
    t = F.tag
    if t == BLU_SPLIT
        batch_ldiv!(X, F.split::BatchSplitLU{W}, B)
    elseif t == BLU_SCHUR
        batch_ldiv!(X, F.schur::BatchSchurLU{W}, B)
    elseif t == BLU_QR
        batch_ldiv!(X, F.qr::BatchQR{W}, B)
    else
        Base.inferencebarrier(_batch_lu_cold_ldiv!)(X, F, B)
    end
    return X
end
@inline function extract_lane!(dest::SolverLU, src::BatchSolverLU{W}, w::Int) where {W}
    t = src.tag
    if t == BLU_SPLIT
        extract_lane!(dest.split::SplitLU, src.split::BatchSplitLU{W}, w)
    elseif t == BLU_SCHUR
        extract_lane!(dest.schur::SchurLU, src.schur::BatchSchurLU{W}, w)
    elseif t == BLU_QR
        extract_lane!(dest.qr::SplitQR, src.qr::BatchQR{W}, w)
    else
        Base.inferencebarrier(_batch_lu_cold_extract_lane!)(dest, src, w)
    end
    return dest
end

@inline function try_extract_lane!(dest::SolverLU, src::BatchSolverLU{W}, w::Int)::Bool where {W}
    st = src.tag
    dt = dest.tag
    if st == BLU_SPLIT && dt == LU_SPLIT
        extract_lane!(dest.split::SplitLU, src.split::BatchSplitLU{W}, w)
        return true
    elseif st == BLU_SCHUR && dt == LU_SCHUR
        extract_lane!(dest.schur::SchurLU, src.schur::BatchSchurLU{W}, w)
        return true
    elseif st == BLU_QR && dt == LU_QR
        extract_lane!(dest.qr::SplitQR, src.qr::BatchQR{W}, w)
        return true
    elseif st > BLU_QR
        return Base.inferencebarrier(_batch_lu_cold_try_extract_lane!)(dest, src, w)::Bool
    end
    return false
end
