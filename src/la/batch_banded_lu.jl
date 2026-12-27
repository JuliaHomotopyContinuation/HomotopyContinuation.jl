# W-wide cross-path SIMD Banded LU with partial pivoting (`BatchBandedLU{W}`).
# Mirrors `BandedLU` (`src/la/banded_lu.jl`) in `ComplexVec{W}` arithmetic with
# optional direct-from-tape loading (`BandedTapePlan`). Partial pivoting inside
# the band with fill bandwidth `ku_fill = kl + ku` is exact per lane (no dense
# fallback needed even when lanes select different pivot rows).

struct BandedTapePlan
    nz::Vector{Tuple{Int32, Int32}} # (linear index in B, slot index in jac.tape)
end

function BandedTapePlan(spec, n::Int, seq::ModelKit.InstructionSequence)
    kl, ku = spec.kl, spec.ku
    diag = kl + ku + 1
    ld = 2 * kl + ku + 1
    rperm, cperm = spec.rperm, spec.cperm
    slots = zeros(Int32, n, n)
    @inbounds for (r, c, s) in seq.U_rc_assignments
        slots[r, c] = s
    end
    nz = Tuple{Int32, Int32}[]
    @inbounds for j in 1:n
        cj = cperm[j]
        i0 = max(1, j - ku)
        i1 = min(n, j + kl)
        off = diag - j
        col_base = (j - 1) * ld
        for i in i0:i1
            s = slots[rperm[i], cj]
            s != 0 && push!(nz, (Int32(col_base + off + i), s))
        end
    end
    return BandedTapePlan(nz)
end

struct BatchBandedLU{W}
    n::Int
    kl::Int
    ku::Int
    ku_fill::Int                    # kl + ku
    diag::Int                       # kl + ku + 1
    rperm::Vector{Int}
    cperm::Vector{Int}
    B::Matrix{ComplexVec{W}}        # (2*kl + ku + 1) × n
    ipiv::Matrix{Int}               # W × n
    kp::Vector{Int}                 # length W scratch (pivot offset d in 0:ml)
    y::Vector{ComplexVec{W}}        # length n scratch for batch_ldiv!
    nonsingular::Vector{Bool}       # length W
end

function BatchBandedLU{W}(spec, n::Int) where {W}
    kl, ku = spec.kl, spec.ku
    ku_fill = kl + ku
    diag = kl + ku + 1
    ld = 2 * kl + ku + 1
    z = zero(ComplexVec{W})
    return BatchBandedLU{W}(
        n, kl, ku, ku_fill, diag,
        spec.rperm, spec.cperm,
        fill(z, ld, n),
        zeros(Int, W, n),
        zeros(Int, W),
        fill(z, n),
        fill(false, W),
    )
end

Base.size(F::BatchBandedLU) = (F.n, F.n)

@noinline function _batch_banded_pivot_lane_safe!(
        raw, ipiv::Matrix{Int}, ok::Vector{Bool},
        k::Int, n::Int, ml::Int, ku_fill::Int, diag::Int, w::Int, W::Int,
    )
    wi = W + w
    @inbounds begin
        kp_d = 0
        pmax = max(abs(raw[w, diag, k]), abs(raw[wi, diag, k]))
        for d in 1:ml
            pm = max(abs(raw[w, diag + d, k]), abs(raw[wi, diag + d, k]))
            if pm > pmax
                pmax = pm
                kp_d = d
            end
        end
        ipiv[w, k] = k + kp_d
        if pmax == 0.0 || !isfinite(pmax)
            ok[w] = false
            raw[w, diag, k] = NaN
            raw[wi, diag, k] = NaN
            return
        end
        jmax = min(n, k + ku_fill)
        if kp_d != 0
            for j in k:jmax
                ik = diag + k - j
                ip = ik + kp_d
                raw[w, ik, j], raw[w, ip, j] = raw[w, ip, j], raw[w, ik, j]
                raw[wi, ik, j], raw[wi, ip, j] = raw[wi, ip, j], raw[wi, ik, j]
            end
        end
        pr, pi = raw[w, diag, k], raw[wi, diag, k]
        iz = inv(ComplexF64(pr, pi))
        raw[w, diag, k] = real(iz)
        raw[wi, diag, k] = imag(iz)
        sh = -exponent(pmax)
        pr_s, pi_s = ldexp(pr, sh), ldexp(pi, sh)
        d_s = muladd(pr_s, pr_s, pi_s * pi_s)
        inv_ds = 1.0 / d_s
        ir_s, ii_s = pr_s * inv_ds, -pi_s * inv_ds
        for d in 1:ml
            r_s = ldexp(raw[w, diag + d, k], sh)
            im_s = ldexp(raw[wi, diag + d, k], sh)
            raw[w, diag + d, k] = muladd(r_s, ir_s, -im_s * ii_s)
            raw[wi, diag + d, k] = muladd(r_s, ii_s, im_s * ir_s)
        end
    end
    return nothing
end

# Zero-spill 2-lane NEON trailing band elimination for W == 8 (!WASM_BUILD).
# Processes 2 lanes per pass so `b_kj` and `L[1:ml]` stay strictly in NEON registers.
@static if !WASM_BUILD
    @inline function _banded_elim_2l!(
            B::Matrix{ComplexVec8}, k::Int, ml::Int, jmax::Int, diag::Int, ld::Int,
        )
        GC.@preserve B begin
            pB = Ptr{Float64}(pointer(B))
            col_bytes = ld << 7
            pk = pB + (k - 1) * col_bytes + (diag << 7) # points to B[diag + 1, k]
            # Step in column j: col increases by col_bytes, row ik = diag + k - j decreases by 1 (-128 bytes).
            step_j = col_bytes - 128
            pj0 = pB + k * col_bytes + ((diag - 2) << 7) # B[diag - 1, k + 1]
            @inbounds if ml == 1
                for h in 0:3
                    hoff = h << 4
                    l1r, l1i = _load_c2(pk + hoff)
                    pj = pj0 + hoff
                    for _ in (k + 1):jmax
                        br, bi = _load_c2(pj)
                        a1r, a1i = _load_c2(pj + 128)
                        a1r, a1i = _fnmadd2(l1r, l1i, br, bi, a1r, a1i)
                        _store_c2(pj + 128, a1r, a1i)
                        pj += step_j
                    end
                end
            elseif ml == 2
                for h in 0:3
                    hoff = h << 4
                    l1r, l1i = _load_c2(pk + hoff)
                    l2r, l2i = _load_c2(pk + 128 + hoff)
                    pj = pj0 + hoff
                    for _ in (k + 1):jmax
                        br, bi = _load_c2(pj)
                        a1r, a1i = _load_c2(pj + 128)
                        a2r, a2i = _load_c2(pj + 256)
                        a1r, a1i = _fnmadd2(l1r, l1i, br, bi, a1r, a1i)
                        a2r, a2i = _fnmadd2(l2r, l2i, br, bi, a2r, a2i)
                        _store_c2(pj + 128, a1r, a1i)
                        _store_c2(pj + 256, a2r, a2i)
                        pj += step_j
                    end
                end
            elseif ml == 3
                for h in 0:3
                    hoff = h << 4
                    l1r, l1i = _load_c2(pk + hoff)
                    l2r, l2i = _load_c2(pk + 128 + hoff)
                    l3r, l3i = _load_c2(pk + 256 + hoff)
                    pj = pj0 + hoff
                    for _ in (k + 1):jmax
                        br, bi = _load_c2(pj)
                        a1r, a1i = _load_c2(pj + 128)
                        a2r, a2i = _load_c2(pj + 256)
                        a3r, a3i = _load_c2(pj + 384)
                        a1r, a1i = _fnmadd2(l1r, l1i, br, bi, a1r, a1i)
                        a2r, a2i = _fnmadd2(l2r, l2i, br, bi, a2r, a2i)
                        a3r, a3i = _fnmadd2(l3r, l3i, br, bi, a3r, a3i)
                        _store_c2(pj + 128, a1r, a1i)
                        _store_c2(pj + 256, a2r, a2i)
                        _store_c2(pj + 384, a3r, a3i)
                        pj += step_j
                    end
                end
            else
                pj = pj0
                for _ in (k + 1):jmax
                    for h in 0:3
                        hoff = h << 4
                        br, bi = _load_c2(pj + hoff)
                        for d in 1:ml
                            off_l = (d - 1) << 7
                            off_u = d << 7
                            lr, li = _load_c2(pk + off_l + hoff)
                            ar, ai = _load_c2(pj + off_u + hoff)
                            ar, ai = _fnmadd2(lr, li, br, bi, ar, ai)
                            _store_c2(pj + off_u + hoff, ar, ai)
                        end
                    end
                    pj += step_j
                end
            end
        end
        nothing
    end
end

@inline function _banded_abs2(v::ComplexVec{W}) where {W}
    r, i = v.r, v.i
    return ntuple(w -> @inbounds(muladd(r[w], r[w], i[w] * i[w])), Val(W))
end

@inline function _banded_pivot_step(
        amax_t::NTuple{W, Float64}, kd_t::NTuple{W, Int}, bd::ComplexVec{W}, d::Int,
    ) where {W}
    r, i = bd.r, bd.i
    a_t = ntuple(w -> @inbounds(muladd(r[w], r[w], i[w] * i[w])), Val(W))
    new_kd = ntuple(w -> @inbounds(ifelse(a_t[w] > amax_t[w], d, kd_t[w])), Val(W))
    new_am = ntuple(w -> @inbounds(ifelse(a_t[w] > amax_t[w], a_t[w], amax_t[w])), Val(W))
    return (new_am, new_kd)
end

@inline function _banded_inv_diag(pk::ComplexVec{W}, amax_t::NTuple{W, Float64}) where {W}
    pr, pi = pk.r, pk.i
    inv_d = ntuple(w -> @inbounds(1.0 / amax_t[w]), Val(W))
    return ComplexVec{W}(
        ntuple(w -> @inbounds(pr[w] * inv_d[w]), Val(W)),
        ntuple(w -> @inbounds(-pi[w] * inv_d[w]), Val(W)),
    )
end

function _factor_batch_banded_inplace!(F::BatchBandedLU{W}) where {W}
    n, kl, ku_fill, diag = F.n, F.kl, F.ku_fill, F.diag
    B, ipiv, kp, ok = F.B, F.ipiv, F.kp, F.nonsingular
    ld = size(B, 1)
    fill!(ok, true)

    @inbounds for k in 1:n
        ml = min(kl, n - k)
        jmax = min(n, k + ku_fill)
        amax_t = _banded_abs2(B[diag, k])
        kd_t = ntuple(_ -> 0, Val(W))
        for d in 1:ml
            amax_t, kd_t = _banded_pivot_step(amax_t, kd_t, B[diag + d, k], d)
        end

        all_fast = true
        any_swap = false
        kp1 = kd_t[1]
        same_kp = true
        for w in 1:W
            kd = kd_t[w]
            kp[w] = kd
            same_kp &= (kd == kp1)
            any_swap |= (kd != 0)
            all_fast &= (1.0e-290 < amax_t[w] < 1.0e290)
        end

        if all_fast
            for w in 1:W
                ipiv[w, k] = k + kd_t[w]
            end
            if any_swap
                if same_kp
                    for j in k:jmax
                        ik = diag + k - j
                        ip = ik + kp1
                        B[ik, j], B[ip, j] = B[ip, j], B[ik, j]
                    end
                elseif W == 8 && !WASM_BUILD
                    GC.@preserve B begin
                        pB = Ptr{Float64}(pointer(B))
                        col_bytes = ld << 7
                        step_j = col_bytes - 128
                        pj = pB + (k - 1) * col_bytes + ((diag - 1) << 7)
                        d1 = kd_t[1] << 7; d2 = kd_t[2] << 7; d3 = kd_t[3] << 7; d4 = kd_t[4] << 7
                        d5 = kd_t[5] << 7; d6 = kd_t[6] << 7; d7 = kd_t[7] << 7; d8 = kd_t[8] << 7
                        for _ in k:jmax
                            _apply_swap_col8!(pj, 0, d1, d2, d3, d4, d5, d6, d7, d8)
                            pj += step_j
                        end
                    end
                else
                    raw = reinterpret(reshape, Float64, B)
                    for j in k:jmax
                        ik = diag + k - j
                        for w in 1:W
                            kd = kd_t[w]
                            kd == 0 && continue
                            ip = ik + kd
                            wi = W + w
                            raw[w, ik, j], raw[w, ip, j] = raw[w, ip, j], raw[w, ik, j]
                            raw[wi, ik, j], raw[wi, ip, j] = raw[wi, ip, j], raw[wi, ik, j]
                        end
                    end
                end
            end
            # Invert diagonal and scale subdiagonal multipliers (SIMD vectorized across W lanes)
            inv_k = _banded_inv_diag(B[diag, k], amax_t)
            B[diag, k] = inv_k
            for d in 1:ml
                B[diag + d, k] = _cmul_vec(B[diag + d, k], inv_k)
            end
        else
            raw = reinterpret(reshape, Float64, B)
            for w in 1:W
                wi = W + w
                kd = kd_t[w]
                rr = raw[w, diag + kd, k]; ii = raw[wi, diag + kd, k]
                amax = muladd(rr, rr, ii * ii)
                if 1.0e-290 < amax < 1.0e290
                    ipiv[w, k] = k + kd
                    if kd != 0
                        for j in k:jmax
                            ik = diag + k - j
                            ip = ik + kd
                            raw[w, ik, j], raw[w, ip, j] = raw[w, ip, j], raw[w, ik, j]
                            raw[wi, ik, j], raw[wi, ip, j] = raw[wi, ip, j], raw[wi, ik, j]
                        end
                    end
                    inv_d = 1.0 / amax
                    ir = rr * inv_d; iiv = -ii * inv_d
                    raw[w, diag, k] = ir; raw[wi, diag, k] = iiv
                    for d in 1:ml
                        r_v = raw[w, diag + d, k]; i_v = raw[wi, diag + d, k]
                        raw[w, diag + d, k] = muladd(r_v, ir, -i_v * iiv)
                        raw[wi, diag + d, k] = muladd(r_v, iiv, i_v * ir)
                    end
                else
                    _batch_banded_pivot_lane_safe!(raw, ipiv, ok, k, n, ml, ku_fill, diag, w, W)
                end
            end
        end

        if ml > 0 && k < jmax
            if W == 8 && !WASM_BUILD
                _banded_elim_2l!(B, k, ml, jmax, diag, ld)
            else
                for j in (k + 1):jmax
                    ik = diag + k - j
                    bkj = B[ik, j]
                    for d in 1:ml
                        B[ik + d, j] = _fnmadd(B[diag + d, k], bkj, B[ik + d, j])
                    end
                end
            end
        end
    end
    return F
end

function batch_factorize!(F::BatchBandedLU{W}, A::Matrix{ComplexVec{W}}) where {W}
    n, kl, ku, diag = F.n, F.kl, F.ku, F.diag
    rperm, cperm, B = F.rperm, F.cperm, F.B
    ModelKit.zero!(B)
    @inbounds for j in 1:n
        cj = cperm[j]
        i0 = max(1, j - ku)
        i1 = min(n, j + kl)
        off = diag - j
        for i in i0:i1
            B[off + i, j] = A[rperm[i], cj]
        end
    end
    return _factor_batch_banded_inplace!(F)
end

function _factor_banded_tape!(
        F::BatchBandedLU{W}, tape::Vector{ComplexVec{W}},
        plan::BandedTapePlan
    ) where {W}
    B = F.B
    ModelKit.zero!(B)
    @inbounds for (bidx, sidx) in plan.nz
        B[Int(bidx)] = tape[Int(sidx)]
    end
    return _factor_batch_banded_inplace!(F)
end

function batch_ldiv!(
        X::Vector{ComplexVec{W}}, F::BatchBandedLU{W},
        b::Vector{ComplexVec{W}}
    ) where {W}
    n, kl, ku_fill, diag = F.n, F.kl, F.ku_fill, F.diag
    B, ipiv, rperm, cperm, y = F.B, F.ipiv, F.rperm, F.cperm, F.y
    @inbounds begin
        for i in 1:n
            y[i] = b[rperm[i]]
        end
        for k in 1:n
            p1 = ipiv[1, k]
            same = true
            any_s = (p1 != k)
            for w in 2:W
                pw = ipiv[w, k]
                same &= (pw == p1)
                any_s |= (pw != k)
            end
            if any_s
                if same
                    y[k], y[p1] = y[p1], y[k]
                elseif W == 8 && !WASM_BUILD
                    GC.@preserve y begin
                        py = Ptr{Float64}(pointer(y))
                        _apply_swap_col8!(
                            py, (k - 1) << 7,
                            (ipiv[1, k] - 1) << 7, (ipiv[2, k] - 1) << 7,
                            (ipiv[3, k] - 1) << 7, (ipiv[4, k] - 1) << 7,
                            (ipiv[5, k] - 1) << 7, (ipiv[6, k] - 1) << 7,
                            (ipiv[7, k] - 1) << 7, (ipiv[8, k] - 1) << 7
                        )
                    end
                else
                    raw_y = reinterpret(reshape, Float64, y)
                    for w in 1:W
                        pw = ipiv[w, k]
                        pw == k && continue
                        wi = W + w
                        raw_y[w, k], raw_y[w, pw] = raw_y[w, pw], raw_y[w, k]
                        raw_y[wi, k], raw_y[wi, pw] = raw_y[wi, pw], raw_y[wi, k]
                    end
                end
            end
            yk = y[k]
            ml = min(kl, n - k)
            for d in 1:ml
                y[k + d] = _fnmadd(B[diag + d, k], yk, y[k + d])
            end
        end
        for j in n:-1:1
            yj = _cmul_vec(y[j], B[diag, j])
            y[j] = yj
            i0 = max(1, j - ku_fill)
            off = diag - j
            for i in i0:(j - 1)
                y[i] = _fnmadd(B[off + i, j], yj, y[i])
            end
        end
        for i in 1:n
            X[cperm[i]] = y[i]
        end
    end
    return X
end

function extract_lane!(dest::BandedLU, src::BatchBandedLU{W}, w::Int) where {W}
    n = src.n
    ld = size(src.B, 1)
    raw = reinterpret(reshape, Float64, src.B)
    wi = W + w
    Br, Bi, dipiv, sipiv = dest.Br, dest.Bi, dest.ipiv, src.ipiv
    @inbounds for j in 1:n
        dipiv[j] = sipiv[w, j]
        for i in 1:ld
            Br[i, j] = raw[w, i, j]
            Bi[i, j] = raw[wi, i, j]
        end
    end
    dest.nonsingular[] = src.nonsingular[w]
    return dest
end
