# W-wide cross-path SIMD Structural Triangular-Block Schur LU (`BatchTriSchurLU{W}`).
# Mirrors `TriSchurLU` (`src/la/tri_schur_lu.jl`) in `ComplexVec{W}` arithmetic with
# optional direct-from-tape loading (`TriSchurTapePlan`) and zero-spill 2-lane NEON
# micro-kernels for `W = L \ C`, `S = D - B * W`, and `batch_ldiv!`.

@inline function _cmul2(ar::_V2, ai::_V2, br::_V2, bi::_V2)
    nr = (
        muladd(ar[1], br[1], -ai[1] * bi[1]),
        muladd(ar[2], br[2], -ai[2] * bi[2]),
    )
    ni = (
        muladd(ar[1], bi[1], ai[1] * br[1]),
        muladd(ar[2], bi[2], ai[2] * br[2]),
    )
    return (nr, ni)
end

struct TriSchurTapePlan
    diag_slots::Vector{Int32}       # length k (0 mapped to zero_slot)
    diag_same::Vector{Int32}        # length k (0 or earlier index j < i sharing same non-zero slot)
    l_slots::Vector{Int32}          # length nnz_Lsub
    c_slots::Matrix{Int32}          # k × g (0 mapped to zero_slot)
    b_slots::Matrix{Int32}          # g × k (0 mapped to zero_slot)
    b_nz::Vector{Tuple{Int32, Int32, Int32}} # (r, c, slot) for sparse col_max2 + B load
    b_dense::Bool
    d_slots::Matrix{Int32}          # g × g (0 mapped to zero_slot)
    d_nz::Vector{Tuple{Int32, Int32, Int32}}
    d_dense::Bool
    zero_slot::Int32
end

function TriSchurTapePlan(
        spec::TriSchurSpec,
        seq::ModelKit.InstructionSequence,
        zero_slot::Int = seq.tape_space_needed + 1,
    )
    n, k, g = spec.n, spec.k, spec.g
    z32 = Int32(zero_slot)
    slots = zeros(Int32, n, n)
    @inbounds for (r, c, s) in seq.U_rc_assignments
        slots[r, c] = s
    end

    diag_slots = Vector{Int32}(undef, k)
    diag_same = zeros(Int32, k)
    first_seen = Dict{Int32, Int32}()
    @inbounds for i in 1:k
        s = slots[spec.tri_rows[i], spec.tri_cols[i]]
        if s == 0
            diag_slots[i] = z32
        else
            diag_slots[i] = s
            prev = get(first_seen, s, Int32(0))
            if prev > 0
                diag_same[i] = prev
            else
                first_seen[s] = Int32(i)
            end
        end
    end

    l_slots = Vector{Int32}(undef, length(spec.l_col_idx))
    @inbounds for i in 1:k
        rr = spec.tri_rows[i]
        for p in Int(spec.l_row_ptr[i]):(Int(spec.l_row_ptr[i + 1]) - 1)
            s = slots[rr, spec.tri_cols[Int(spec.l_col_idx[p])]]
            l_slots[p] = s == 0 ? z32 : s
        end
    end

    c_slots = Matrix{Int32}(undef, k, g)
    @inbounds for j in 1:g
        cj = spec.rem_cols[j]
        for i in 1:k
            s = slots[spec.tri_rows[i], cj]
            c_slots[i, j] = s == 0 ? z32 : s
        end
    end

    b_slots = Matrix{Int32}(undef, g, k)
    b_nz = Tuple{Int32, Int32, Int32}[]
    @inbounds for c in 1:k
        cc = spec.tri_cols[c]
        for r in 1:g
            s = slots[spec.rem_rows[r], cc]
            b_slots[r, c] = s == 0 ? z32 : s
            s != 0 && push!(b_nz, (Int32(r), Int32(c), s))
        end
    end
    b_dense = 5 * length(b_nz) >= 3 * g * k

    d_slots = Matrix{Int32}(undef, g, g)
    d_nz = Tuple{Int32, Int32, Int32}[]
    @inbounds for j in 1:g
        cj = spec.rem_cols[j]
        for r in 1:g
            s = slots[spec.rem_rows[r], cj]
            d_slots[r, j] = s == 0 ? z32 : s
            s != 0 && push!(d_nz, (Int32(r), Int32(j), s))
        end
    end
    d_dense = 5 * length(d_nz) >= 3 * g * g

    return TriSchurTapePlan(diag_slots, diag_same, l_slots, c_slots, b_slots, b_nz, b_dense, d_slots, d_nz, d_dense, z32)
end

struct BatchTriSchurLU{W}
    spec::TriSchurSpec
    inv_d::Vector{ComplexVec{W}}    # length k
    l_vals::Vector{ComplexVec{W}}   # length nnz_Lsub
    B::Matrix{ComplexVec{W}}        # g × k (column-major for 2-lane NEON GEMM & ldiv)
    Wmat::Matrix{ComplexVec{W}}     # k × g (holds W = L \ C, column-major)
    col_max2::Matrix{Float64}       # W × k scratch
    am_buf::Matrix{Float64}         # W × k scratch (stores |diag|^2 for duplicate-slot checks)
    y1::Vector{ComplexVec{W}}       # length k scratch
    lu::BatchSplitLU{W}             # g × g Schur complement
    dense_lus::Vector{SplitLU}      # W per-lane n × n fallback LUs
    dense_A::Matrix{ComplexF64}
    dense_b::Vector{ComplexF64}
    dense_x::Vector{ComplexF64}
    fallback::Vector{Bool}          # length W
    nonsingular::Vector{Bool}       # length W
end

function BatchTriSchurLU{W}(spec::TriSchurSpec) where {W}
    n, k, g = spec.n, spec.k, spec.g
    z = zero(ComplexVec{W})
    return BatchTriSchurLU{W}(
        spec,
        fill(z, k),
        fill(z, length(spec.l_col_idx)),
        fill(z, g, k),
        fill(z, k, g),
        zeros(Float64, W, k),
        zeros(Float64, W, k),
        fill(z, k),
        BatchSplitLU{W}(g),
        [SplitLU(n) for _ in 1:W],
        zeros(ComplexF64, n, n), zeros(ComplexF64, n), zeros(ComplexF64, n),
        fill(false, W), fill(false, W),
    )
end

# ---------------------------------------------------------------------------
# Zero-spill 2-lane NEON micro-kernels (W == 8, !WASM_BUILD)
# ---------------------------------------------------------------------------

# Solve L * Wmat = C in-place on Wmat (k × g, ComplexVec8).
@noinline function _tri_solve_W_2l!(
        Wmat::Matrix{ComplexVec8},
        inv_d::Vector{ComplexVec8},
        l_vals::Vector{ComplexVec8},
        l_rp::Vector{Int32},
        l_ci::Vector{Int32},
        k::Int, g::Int,
    )
    GC.@preserve Wmat inv_d l_vals begin
        pW = Ptr{Float64}(pointer(Wmat))
        pD = Ptr{Float64}(pointer(inv_d))
        pL = Ptr{Float64}(pointer(l_vals))
        col_bytes = k << 7
        col_bytes2 = col_bytes << 1
        @inbounds for i in 1:k
            p0 = Int(l_rp[i])
            p1 = Int(l_rp[i + 1]) - 1
            cnt = p1 - p0 + 1
            pDi = pD + (i - 1) << 7
            row_off = (i - 1) << 7
            if cnt == 0
                for h in 0:3
                    hoff = h << 4
                    idr, idi = _load_c2(pDi + hoff)
                    pWi = pW + row_off + hoff
                    for _ in 1:g
                        cr, ci = _load_c2(pWi)
                        rr, ri = _cmul2(cr, ci, idr, idi)
                        _store_c2(pWi, rr, ri)
                        pWi += col_bytes
                    end
                end
            elseif cnt == 1
                c = Int(l_ci[p0])
                pLp = pL + (p0 - 1) << 7
                c_off = (c - 1) << 7
                for h in 0:3
                    hoff = h << 4
                    idr, idi = _load_c2(pDi + hoff)
                    lr, li = _load_c2(pLp + hoff)
                    pWi = pW + row_off + hoff
                    pWc = pW + c_off + hoff
                    for _ in 1:g
                        cr, ci = _load_c2(pWi)
                        wr, wi = _load_c2(pWc)
                        sr, si = _fnmadd2(lr, li, wr, wi, cr, ci)
                        rr, ri = _cmul2(sr, si, idr, idi)
                        _store_c2(pWi, rr, ri)
                        pWi += col_bytes
                        pWc += col_bytes
                    end
                end
            else
                for h in 0:3
                    hoff = h << 4
                    idr, idi = _load_c2(pDi + hoff)
                    j = 1
                    pCol0 = pW + hoff
                    while j + 1 <= g
                        pCol1 = pCol0 + col_bytes
                        s0r, s0i = _load_c2(pCol0 + row_off)
                        s1r, s1i = _load_c2(pCol1 + row_off)
                        for p in p0:p1
                            c_off = (Int(l_ci[p]) - 1) << 7
                            lr, li = _load_c2(pL + (p - 1) << 7 + hoff)
                            w0r, w0i = _load_c2(pCol0 + c_off)
                            w1r, w1i = _load_c2(pCol1 + c_off)
                            s0r, s0i = _fnmadd2(lr, li, w0r, w0i, s0r, s0i)
                            s1r, s1i = _fnmadd2(lr, li, w1r, w1i, s1r, s1i)
                        end
                        r0r, r0i = _cmul2(s0r, s0i, idr, idi)
                        r1r, r1i = _cmul2(s1r, s1i, idr, idi)
                        _store_c2(pCol0 + row_off, r0r, r0i)
                        _store_c2(pCol1 + row_off, r1r, r1i)
                        pCol0 += col_bytes2
                        j += 2
                    end
                    if j <= g
                        s0r, s0i = _load_c2(pCol0 + row_off)
                        for p in p0:p1
                            c_off = (Int(l_ci[p]) - 1) << 7
                            lr, li = _load_c2(pL + (p - 1) << 7 + hoff)
                            w0r, w0i = _load_c2(pCol0 + c_off)
                            s0r, s0i = _fnmadd2(lr, li, w0r, w0i, s0r, s0i)
                        end
                        r0r, r0i = _cmul2(s0r, s0i, idr, idi)
                        _store_c2(pCol0 + row_off, r0r, r0i)
                    end
                end
            end
        end
    end
    return nothing
end

# 4-row × 2-col 2-lane NEON GEMM micro-tile: S[i0:i0+3, j0:j0+1] -= B[i0:i0+3, 1:k] * W[1:k, j0:j0+1]
# 22 NEON registers peak (16 acc + 4 w + 2 b) => 0 stack spills on ARM64.
@noinline function _tri_gemm_4x2_2l!(
        pS0::Ptr{Float64}, pS1::Ptr{Float64},
        pB::Ptr{Float64}, b_col_bytes::Int,
        pW0::Ptr{Float64}, pW1::Ptr{Float64},
        k::Int,
    )
    for h in 0:3
        hoff = h << 4
        s00r, s00i = _load_c2(pS0 + hoff);       s01r, s01i = _load_c2(pS1 + hoff)
        s10r, s10i = _load_c2(pS0 + 128 + hoff); s11r, s11i = _load_c2(pS1 + 128 + hoff)
        s20r, s20i = _load_c2(pS0 + 256 + hoff); s21r, s21i = _load_c2(pS1 + 256 + hoff)
        s30r, s30i = _load_c2(pS0 + 384 + hoff); s31r, s31i = _load_c2(pS1 + 384 + hoff)
        pb = pB + hoff
        pw0 = pW0 + hoff
        pw1 = pW1 + hoff
        for _ in 1:k
            w0r, w0i = _load_c2(pw0)
            w1r, w1i = _load_c2(pw1)
            br, bi = _load_c2(pb)
            s00r, s00i = _fnmadd2(br, bi, w0r, w0i, s00r, s00i)
            s01r, s01i = _fnmadd2(br, bi, w1r, w1i, s01r, s01i)
            br, bi = _load_c2(pb + 128)
            s10r, s10i = _fnmadd2(br, bi, w0r, w0i, s10r, s10i)
            s11r, s11i = _fnmadd2(br, bi, w1r, w1i, s11r, s11i)
            br, bi = _load_c2(pb + 256)
            s20r, s20i = _fnmadd2(br, bi, w0r, w0i, s20r, s20i)
            s21r, s21i = _fnmadd2(br, bi, w1r, w1i, s21r, s21i)
            br, bi = _load_c2(pb + 384)
            s30r, s30i = _fnmadd2(br, bi, w0r, w0i, s30r, s30i)
            s31r, s31i = _fnmadd2(br, bi, w1r, w1i, s31r, s31i)
            pb += b_col_bytes
            pw0 += 128
            pw1 += 128
        end
        _store_c2(pS0 + hoff, s00r, s00i); _store_c2(pS1 + hoff, s01r, s01i)
        _store_c2(pS0 + 128 + hoff, s10r, s10i); _store_c2(pS1 + 128 + hoff, s11r, s11i)
        _store_c2(pS0 + 256 + hoff, s20r, s20i); _store_c2(pS1 + 256 + hoff, s21r, s21i)
        _store_c2(pS0 + 384 + hoff, s30r, s30i); _store_c2(pS1 + 384 + hoff, s31r, s31i)
    end
    return nothing
end

@noinline function _tri_gemm_2x2_2l!(
        pS0::Ptr{Float64}, pS1::Ptr{Float64},
        pB::Ptr{Float64}, b_col_bytes::Int,
        pW0::Ptr{Float64}, pW1::Ptr{Float64},
        k::Int,
    )
    for h in 0:3
        hoff = h << 4
        s00r, s00i = _load_c2(pS0 + hoff);       s01r, s01i = _load_c2(pS1 + hoff)
        s10r, s10i = _load_c2(pS0 + 128 + hoff); s11r, s11i = _load_c2(pS1 + 128 + hoff)
        pb = pB + hoff; pw0 = pW0 + hoff; pw1 = pW1 + hoff
        for _ in 1:k
            w0r, w0i = _load_c2(pw0); w1r, w1i = _load_c2(pw1)
            br, bi = _load_c2(pb)
            s00r, s00i = _fnmadd2(br, bi, w0r, w0i, s00r, s00i)
            s01r, s01i = _fnmadd2(br, bi, w1r, w1i, s01r, s01i)
            br, bi = _load_c2(pb + 128)
            s10r, s10i = _fnmadd2(br, bi, w0r, w0i, s10r, s10i)
            s11r, s11i = _fnmadd2(br, bi, w1r, w1i, s11r, s11i)
            pb += b_col_bytes; pw0 += 128; pw1 += 128
        end
        _store_c2(pS0 + hoff, s00r, s00i); _store_c2(pS1 + hoff, s01r, s01i)
        _store_c2(pS0 + 128 + hoff, s10r, s10i); _store_c2(pS1 + 128 + hoff, s11r, s11i)
    end
    return nothing
end

@noinline function _tri_gemm_1x2_2l!(
        pS0::Ptr{Float64}, pS1::Ptr{Float64},
        pB::Ptr{Float64}, b_col_bytes::Int,
        pW0::Ptr{Float64}, pW1::Ptr{Float64},
        k::Int,
    )
    for h in 0:3
        hoff = h << 4
        s00r, s00i = _load_c2(pS0 + hoff); s01r, s01i = _load_c2(pS1 + hoff)
        pb = pB + hoff; pw0 = pW0 + hoff; pw1 = pW1 + hoff
        for _ in 1:k
            w0r, w0i = _load_c2(pw0); w1r, w1i = _load_c2(pw1)
            br, bi = _load_c2(pb)
            s00r, s00i = _fnmadd2(br, bi, w0r, w0i, s00r, s00i)
            s01r, s01i = _fnmadd2(br, bi, w1r, w1i, s01r, s01i)
            pb += b_col_bytes; pw0 += 128; pw1 += 128
        end
        _store_c2(pS0 + hoff, s00r, s00i); _store_c2(pS1 + hoff, s01r, s01i)
    end
    return nothing
end

@noinline function _tri_matvec_4_2l!(
        pOut::Ptr{Float64}, pM::Ptr{Float64}, m_col_bytes::Int, pX::Ptr{Float64}, n::Int,
    )
    for h in 0:3
        hoff = h << 4
        s0r, s0i = _load_c2(pOut + hoff)
        s1r, s1i = _load_c2(pOut + 128 + hoff)
        s2r, s2i = _load_c2(pOut + 256 + hoff)
        s3r, s3i = _load_c2(pOut + 384 + hoff)
        pm = pM + hoff; px = pX + hoff
        for _ in 1:n
            xr, xi = _load_c2(px)
            ar, ai = _load_c2(pm);       s0r, s0i = _fnmadd2(ar, ai, xr, xi, s0r, s0i)
            ar, ai = _load_c2(pm + 128); s1r, s1i = _fnmadd2(ar, ai, xr, xi, s1r, s1i)
            ar, ai = _load_c2(pm + 256); s2r, s2i = _fnmadd2(ar, ai, xr, xi, s2r, s2i)
            ar, ai = _load_c2(pm + 384); s3r, s3i = _fnmadd2(ar, ai, xr, xi, s3r, s3i)
            pm += m_col_bytes; px += 128
        end
        _store_c2(pOut + hoff, s0r, s0i)
        _store_c2(pOut + 128 + hoff, s1r, s1i)
        _store_c2(pOut + 256 + hoff, s2r, s2i)
        _store_c2(pOut + 384 + hoff, s3r, s3i)
    end
    return nothing
end

@noinline function _tri_matvec_2_2l!(
        pOut::Ptr{Float64}, pM::Ptr{Float64}, m_col_bytes::Int, pX::Ptr{Float64}, n::Int,
    )
    for h in 0:3
        hoff = h << 4
        s0r, s0i = _load_c2(pOut + hoff)
        s1r, s1i = _load_c2(pOut + 128 + hoff)
        pm = pM + hoff; px = pX + hoff
        for _ in 1:n
            xr, xi = _load_c2(px)
            ar, ai = _load_c2(pm);       s0r, s0i = _fnmadd2(ar, ai, xr, xi, s0r, s0i)
            ar, ai = _load_c2(pm + 128); s1r, s1i = _fnmadd2(ar, ai, xr, xi, s1r, s1i)
            pm += m_col_bytes; px += 128
        end
        _store_c2(pOut + hoff, s0r, s0i)
        _store_c2(pOut + 128 + hoff, s1r, s1i)
    end
    return nothing
end

@noinline function _tri_matvec_1_2l!(
        pOut::Ptr{Float64}, pM::Ptr{Float64}, m_col_bytes::Int, pX::Ptr{Float64}, n::Int,
    )
    for h in 0:3
        hoff = h << 4
        s0r, s0i = _load_c2(pOut + hoff)
        pm = pM + hoff; px = pX + hoff
        for _ in 1:n
            xr, xi = _load_c2(px)
            ar, ai = _load_c2(pm); s0r, s0i = _fnmadd2(ar, ai, xr, xi, s0r, s0i)
            pm += m_col_bytes; px += 128
        end
        _store_c2(pOut + hoff, s0r, s0i)
    end
    return nothing
end

# Compute S[1:g, 1:g] -= B[1:g, 1:k] * W[1:k, 1:g].
function _tri_schur_gemm!(
        S::Matrix{ComplexVec{W}},
        B::Matrix{ComplexVec{W}},
        Wmat::Matrix{ComplexVec{W}},
        g::Int, k::Int,
    ) where {W}
    if W == 8 && !WASM_BUILD
        GC.@preserve S B Wmat begin
            pS = Ptr{Float64}(pointer(S))
            pB = Ptr{Float64}(pointer(B))
            pW = Ptr{Float64}(pointer(Wmat))
            s_col_bytes = g << 7
            b_col_bytes = g << 7
            w_col_bytes = k << 7
            j = 1
            while j + 1 <= g
                pSj0 = pS + (j - 1) * s_col_bytes
                pSj1 = pSj0 + s_col_bytes
                pWj0 = pW + (j - 1) * w_col_bytes
                pWj1 = pWj0 + w_col_bytes
                i = 1
                while i + 3 <= g
                    off = (i - 1) << 7
                    _tri_gemm_4x2_2l!(pSj0 + off, pSj1 + off, pB + off, b_col_bytes, pWj0, pWj1, k)
                    i += 4
                end
                while i + 1 <= g
                    off = (i - 1) << 7
                    _tri_gemm_2x2_2l!(pSj0 + off, pSj1 + off, pB + off, b_col_bytes, pWj0, pWj1, k)
                    i += 2
                end
                if i <= g
                    off = (i - 1) << 7
                    _tri_gemm_1x2_2l!(pSj0 + off, pSj1 + off, pB + off, b_col_bytes, pWj0, pWj1, k)
                end
                j += 2
            end
            if j <= g
                pSj0 = pS + (j - 1) * s_col_bytes
                pWj0 = pW + (j - 1) * w_col_bytes
                i = 1
                while i + 3 <= g
                    off = (i - 1) << 7
                    _tri_matvec_4_2l!(pSj0 + off, pB + off, b_col_bytes, pWj0, k)
                    i += 4
                end
                while i + 1 <= g
                    off = (i - 1) << 7
                    _tri_matvec_2_2l!(pSj0 + off, pB + off, b_col_bytes, pWj0, k)
                    i += 2
                end
                if i <= g
                    off = (i - 1) << 7
                    _tri_matvec_1_2l!(pSj0 + off, pB + off, b_col_bytes, pWj0, k)
                end
            end
        end
        return nothing
    end
    @inbounds for j in 1:g
        for c in 1:k
            wcj = Wmat[c, j]
            for r in 1:g
                S[r, j] = _fnmadd(B[r, c], wcj, S[r, j])
            end
        end
    end
    return nothing
end

function _tri_matvec_sub!(
        out::Vector{ComplexVec{W}}, M::Matrix{ComplexVec{W}},
        x::Vector{ComplexVec{W}}, m::Int, n::Int
    ) where {W}
    if W == 8 && !WASM_BUILD
        GC.@preserve out M x begin
            pOut = Ptr{Float64}(pointer(out))
            pM = Ptr{Float64}(pointer(M))
            pX = Ptr{Float64}(pointer(x))
            col_bytes = m << 7
            i = 1
            while i + 3 <= m
                off = (i - 1) << 7
                _tri_matvec_4_2l!(pOut + off, pM + off, col_bytes, pX, n)
                i += 4
            end
            while i + 1 <= m
                off = (i - 1) << 7
                _tri_matvec_2_2l!(pOut + off, pM + off, col_bytes, pX, n)
                i += 2
            end
            if i <= m
                off = (i - 1) << 7
                _tri_matvec_1_2l!(pOut + off, pM + off, col_bytes, pX, n)
            end
        end
        return nothing
    end
    @inbounds for j in 1:n
        xj = x[j]
        for i in 1:m
            out[i] = _fnmadd(M[i, j], xj, out[i])
        end
    end
    return nothing
end

# Solve Wmat = L \ C and form + factor S = D - B * Wmat. Returns `true` iff all W lanes succeeded.
function _factor_tri_schur_finish!(F::BatchTriSchurLU{W}) where {W}
    spec = F.spec
    k, g = spec.k, spec.g
    if W == 8 && !WASM_BUILD
        _tri_solve_W_2l!(F.Wmat, F.inv_d, F.l_vals, spec.l_row_ptr, spec.l_col_idx, k, g)
    else
        Wmat, inv_d, l_vals = F.Wmat, F.inv_d, F.l_vals
        l_rp, l_ci = spec.l_row_ptr, spec.l_col_idx
        @inbounds for j in 1:g
            for i in 1:k
                s = Wmat[i, j]
                for p in Int(l_rp[i]):(Int(l_rp[i + 1]) - 1)
                    s = _fnmadd(l_vals[p], Wmat[Int(l_ci[p]), j], s)
                end
                Wmat[i, j] = _cmul_vec(s, inv_d[i])
            end
        end
    end
    _tri_schur_gemm!(F.lu.M, F.B, F.Wmat, g, k)
    _factor_batch_split!(F.lu)
    all_ok = true
    fb = F.fallback
    @inbounds for w in 1:W
        ok = !fb[w] && F.lu.nonsingular[w]
        F.nonsingular[w] = ok
        all_ok &= ok
    end
    return all_ok
end

@inline function _update_col_max2!(col_max2::Matrix{Float64}, c::Int, v::ComplexVec{W}) where {W}
    vr, vi = v.r, v.i
    @inbounds for w in 1:W
        m2 = muladd(vr[w], vr[w], vi[w] * vi[w])
        m2 > col_max2[w, c] && (col_max2[w, c] = m2)
    end
    return nothing
end

# Direct-from-tape factorization (zero n×n clear, deduplicated diagonal reciprocals).
# Returns `true` if all W lanes succeeded without fallback.
function _factor_tri_schur_tape!(
        F::BatchTriSchurLU{W},
        tape::Vector{ComplexVec{W}},
        plan::TriSchurTapePlan,
    ) where {W}
    z = zero(ComplexVec{W})
    zs = Int(plan.zero_slot)
    if length(tape) < zs
        old = length(tape)
        resize!(tape, zs)
        @inbounds for idx in (old + 1):zs
            tape[idx] = z
        end
    end
    spec = F.spec
    k, g = spec.k, spec.g
    fb = F.fallback
    fill!(fb, false)
    col_max2 = F.col_max2
    fill!(col_max2, 0.0)
    am_buf = F.am_buf

    l_vals = F.l_vals
    l_slots = plan.l_slots
    l_ci = spec.l_col_idx
    @inbounds for p in eachindex(l_slots)
        v = tape[Int(l_slots[p])]
        l_vals[p] = v
        _update_col_max2!(col_max2, Int(l_ci[p]), v)
    end

    B = F.B
    if plan.b_dense
        b_slots = plan.b_slots
        @inbounds for c in 1:k, r in 1:g
            v = tape[Int(b_slots[r, c])]
            B[r, c] = v
            _update_col_max2!(col_max2, c, v)
        end
    else
        ModelKit.zero!(B)
        @inbounds for (r32, c32, s32) in plan.b_nz
            v = tape[Int(s32)]
            c = Int(c32)
            B[Int(r32), c] = v
            _update_col_max2!(col_max2, c, v)
        end
    end

    inv_d = F.inv_d
    raw_inv = reinterpret(reshape, Float64, inv_d)
    d_slots = plan.diag_slots
    d_same = plan.diag_same
    @inbounds for i in 1:k
        prev = Int(d_same[i])
        if prev > 0
            inv_d[i] = inv_d[prev]
            for w in 1:W
                am = am_buf[w, prev]
                am_buf[w, i] = am
                if !(1.0e-290 < am < 1.0e290 && am > _TRI_PIVOT_TOL2 * col_max2[w, i])
                    fb[w] = true
                end
            end
        else
            dv = tape[Int(d_slots[i])]
            dr, di = dv.r, dv.i
            for w in 1:W
                a, b = dr[w], di[w]
                am = muladd(a, a, b * b)
                am_buf[w, i] = am
                wi = W + w
                if 1.0e-290 < am < 1.0e290 && am > _TRI_PIVOT_TOL2 * col_max2[w, i]
                    inv_am = 1.0 / am
                    raw_inv[w, i] = a * inv_am
                    raw_inv[wi, i] = -b * inv_am
                else
                    fb[w] = true
                    raw_inv[w, i] = 0.0
                    raw_inv[wi, i] = 0.0
                end
            end
        end
    end
    # Bail early before GEMM if any lane tripped the diagonal stability guard.
    @inbounds for w in 1:W
        fb[w] && return false
    end

    Wmat = F.Wmat
    c_slots = plan.c_slots
    @inbounds for j in 1:g, i in 1:k
        Wmat[i, j] = tape[Int(c_slots[i, j])]
    end

    S = F.lu.M
    if plan.d_dense
        d_slots_m = plan.d_slots
        @inbounds for j in 1:g, r in 1:g
            S[r, j] = tape[Int(d_slots_m[r, j])]
        end
    else
        ModelKit.zero!(S)
        @inbounds for (r32, j32, s32) in plan.d_nz
            S[Int(r32), Int(j32)] = tape[Int(s32)]
        end
    end

    return _factor_tri_schur_finish!(F)
end

@noinline function _dense_tri_lane_factorize!(
        F::BatchTriSchurLU{W},
        A::Matrix{ComplexVec{W}}, w::Int
    ) where {W}
    n, dA = F.spec.n, F.dense_A
    rawA = reinterpret(reshape, Float64, A)
    wi = W + w
    @inbounds for j in 1:n, i in 1:n
        dA[i, j] = ComplexF64(rawA[w, i, j], rawA[wi, i, j])
    end
    factorize!(F.dense_lus[w], dA)
    F.fallback[w] = true
    F.nonsingular[w] = LinearAlgebra.issuccess(F.dense_lus[w])
    return nothing
end

@noinline function _dense_tri_lane_ldiv!(
        X::Vector{ComplexVec{W}},
        F::BatchTriSchurLU{W}, B::Vector{ComplexVec{W}}, w::Int
    ) where {W}
    n, db, dx = F.spec.n, F.dense_b, F.dense_x
    rawB = reinterpret(reshape, Float64, B)
    rawX = reinterpret(reshape, Float64, X)
    wi = W + w
    @inbounds for i in 1:n
        db[i] = ComplexF64(rawB[w, i], rawB[wi, i])
    end
    LinearAlgebra.ldiv!(dx, F.dense_lus[w], db)
    @inbounds for i in 1:n
        rawX[w, i], rawX[wi, i] = reim(dx[i])
    end
    return nothing
end

function batch_factorize!(F::BatchTriSchurLU{W}, A::Matrix{ComplexVec{W}}) where {W}
    spec = F.spec
    k, g = spec.k, spec.g
    tri_rows, tri_cols = spec.tri_rows, spec.tri_cols
    rem_rows, rem_cols = spec.rem_rows, spec.rem_cols
    l_rp, l_ci = spec.l_row_ptr, spec.l_col_idx
    b_rp, b_ci = spec.b_row_ptr, spec.b_col_idx
    c_rp, c_ci = spec.c_row_ptr, spec.c_col_idx
    d_rp, d_ci = spec.d_row_ptr, spec.d_col_idx

    fb = F.fallback
    fill!(fb, false)
    col_max2 = F.col_max2
    fill!(col_max2, 0.0)

    l_vals = F.l_vals
    @inbounds for i in 1:k
        rr = tri_rows[i]
        for p in Int(l_rp[i]):(Int(l_rp[i + 1]) - 1)
            c = Int(l_ci[p])
            v = A[rr, tri_cols[c]]
            l_vals[p] = v
            _update_col_max2!(col_max2, c, v)
        end
    end

    B = F.B
    ModelKit.zero!(B)
    @inbounds for r in 1:g
        rr = rem_rows[r]
        for p in Int(b_rp[r]):(Int(b_rp[r + 1]) - 1)
            c = Int(b_ci[p])
            v = A[rr, tri_cols[c]]
            B[r, c] = v
            _update_col_max2!(col_max2, c, v)
        end
    end

    inv_d = F.inv_d
    raw_inv = reinterpret(reshape, Float64, inv_d)
    @inbounds for i in 1:k
        dv = A[tri_rows[i], tri_cols[i]]
        dr, di = dv.r, dv.i
        for w in 1:W
            a, b = dr[w], di[w]
            am = muladd(a, a, b * b)
            wi = W + w
            if 1.0e-290 < am < 1.0e290 && am > _TRI_PIVOT_TOL2 * col_max2[w, i]
                inv_am = 1.0 / am
                raw_inv[w, i] = a * inv_am
                raw_inv[wi, i] = -b * inv_am
            else
                fb[w] = true
                raw_inv[w, i] = 0.0
                raw_inv[wi, i] = 0.0
            end
        end
    end

    Wmat = F.Wmat
    ModelKit.zero!(Wmat)
    @inbounds for i in 1:k
        rr = tri_rows[i]
        for p in Int(c_rp[i]):(Int(c_rp[i + 1]) - 1)
            j = Int(c_ci[p])
            Wmat[i, j] = A[rr, rem_cols[j]]
        end
    end

    S = F.lu.M
    ModelKit.zero!(S)
    @inbounds for r in 1:g
        rr = rem_rows[r]
        for p in Int(d_rp[r]):(Int(d_rp[r + 1]) - 1)
            j = Int(d_ci[p])
            S[r, j] = A[rr, rem_cols[j]]
        end
    end

    if !_factor_tri_schur_finish!(F)
        @inbounds for w in 1:W
            if fb[w] || !F.lu.nonsingular[w]
                _dense_tri_lane_factorize!(F, A, w)
            end
        end
    end
    return F
end

function batch_ldiv!(
        X::Vector{ComplexVec{W}}, F::BatchTriSchurLU{W},
        B_rhs::Vector{ComplexVec{W}}
    ) where {W}
    spec = F.spec
    k, g = spec.k, spec.g
    tri_rows, tri_cols = spec.tri_rows, spec.tri_cols
    rem_rows, rem_cols = spec.rem_rows, spec.rem_cols
    l_rp, l_ci = spec.l_row_ptr, spec.l_col_idx
    inv_d, l_vals = F.inv_d, F.l_vals
    y1 = F.y1
    xg = F.lu.xbuf
    @inbounds begin
        # 1. Forward solve L y1 = B_rhs[tri_rows]
        for i in 1:k
            s = B_rhs[tri_rows[i]]
            for p in Int(l_rp[i]):(Int(l_rp[i + 1]) - 1)
                s = _fnmadd(l_vals[p], y1[Int(l_ci[p])], s)
            end
            y1[i] = _cmul_vec(s, inv_d[i])
        end
        # 2. Form xg = B_rhs[rem_rows] - B * y1
        for r in 1:g
            xg[r] = B_rhs[rem_rows[r]]
        end
        _tri_matvec_sub!(xg, F.B, y1, g, k)
        # 3. Solve S x2 = xg
        _ldiv_batch_split_vec!(xg, F.lu)
        for j in 1:g
            X[rem_cols[j]] = xg[j]
        end
        # 4. Back-substitute x1 = y1 - W * x2
        _tri_matvec_sub!(y1, F.Wmat, xg, k, g)
        for i in 1:k
            X[tri_cols[i]] = y1[i]
        end
        for w in 1:W
            F.fallback[w] && _dense_tri_lane_ldiv!(X, F, B_rhs, w)
        end
    end
    return X
end

function extract_lane!(dest::TriSchurLU, src::BatchTriSchurLU{W}, w::Int) where {W}
    if src.fallback[w]
        dest.fallback[] = true
        s = src.dense_lus[w]
        if s.use_lapack
            copyto!(dest.dense.lapack_A, s.lapack_A)
            copyto!(dest.dense.lapack_ipiv, s.lapack_ipiv)
        else
            copyto!(dest.dense.re, s.re)
            copyto!(dest.dense.im, s.im)
            copyto!(dest.dense.ipiv, s.ipiv)
            copyto!(dest.dense.inv_re, s.inv_re)
            copyto!(dest.dense.inv_im, s.inv_im)
        end
        dest.dense.nonsingular[] = s.nonsingular[]
        return dest
    end
    dest.fallback[] = false
    spec = src.spec
    k, g = spec.k, spec.g
    wi = W + w
    @inbounds begin
        raw_inv = reinterpret(reshape, Float64, src.inv_d)
        for i in 1:k
            dest.inv_dr[i] = raw_inv[w, i]
            dest.inv_di[i] = raw_inv[wi, i]
        end
        raw_l = reinterpret(reshape, Float64, src.l_vals)
        for p in eachindex(src.l_vals)
            dest.l_vr[p] = raw_l[w, p]
            dest.l_vi[p] = raw_l[wi, p]
        end
        raw_B = reinterpret(reshape, Float64, src.B)
        b_rp, b_ci = spec.b_row_ptr, spec.b_col_idx
        for r in 1:g
            for p in Int(b_rp[r]):(Int(b_rp[r + 1]) - 1)
                c = Int(b_ci[p])
                dest.b_vr[p] = raw_B[w, r, c]
                dest.b_vi[p] = raw_B[wi, r, c]
            end
        end
        raw_W = reinterpret(reshape, Float64, src.Wmat)
        for j in 1:g, i in 1:k
            dest.Wr[i, j] = raw_W[w, i, j]
            dest.Wi[i, j] = raw_W[wi, i, j]
        end
    end
    extract_lane!(dest.lu, src.lu, w)
    return dest
end
