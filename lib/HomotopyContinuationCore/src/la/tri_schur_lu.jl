# Structural Triangular-Block Schur LU (`TriSchurLU`).
#
# Given an n × n Jacobian whose sparsity pattern admits a row/column permutation
#   P_r J P_c = [ L  C ;
#                 B  D ]
# with structurally lower-triangular k × k block L (structurally nonzero diagonal)
# and g × g remainder D (g = n - k), we factor J via:
#   W = L \ C          (k × g, sparse forward-substitution using L's CSR subdiagonal)
#   S = D - B * W      (g × g, dense Schur complement)
#   LU(S)              (g × g partial-pivoting SplitLU)
# If any diagonal entry |L[i, i]| is small relative to its column (growth guard)
# or S is singular, `factorize!` transparently retries with full n × n `SplitLU`.

struct TriSchurSpec
    n::Int
    k::Int
    g::Int
    tri_rows::Vector{Int}       # length k
    tri_cols::Vector{Int}       # length k
    rem_rows::Vector{Int}       # length g
    rem_cols::Vector{Int}       # length g
    l_row_ptr::Vector{Int32}    # length k + 1 (strictly lower-triangular CSR of L)
    l_col_idx::Vector{Int32}    # length nnz_Lsub (1-based indices in 1:(i-1))
    c_row_ptr::Vector{Int32}    # length k + 1 (CSR of C, k × g)
    c_col_idx::Vector{Int32}    # length nnz_C (1-based indices in 1:g)
    b_row_ptr::Vector{Int32}    # length g + 1 (CSR of B, g × k)
    b_col_idx::Vector{Int32}    # length nnz_B (1-based indices in 1:k)
    d_row_ptr::Vector{Int32}    # length g + 1 (CSR of D, g × g)
    d_col_idx::Vector{Int32}    # length nnz_D (1-based indices in 1:g)
    cost::Float64
end

function _build_tri_schur_spec(
        row_vars::Vector{Vector{Int}},
        n::Int,
        tri_rows::Vector{Int},
        tri_cols::Vector{Int},
    )::Union{Nothing, TriSchurSpec}
    k = length(tri_rows)
    (k >= 4 && k < n) || return nothing
    g = n - k
    tri_rset = falses(n); tri_rset[tri_rows] .= true
    tri_cset = falses(n); tri_cset[tri_cols] .= true
    rem_rows = Int[r for r in 1:n if !tri_rset[r]]
    rem_cols = Int[c for c in 1:n if !tri_cset[c]]

    tri_cpos = zeros(Int, n)
    @inbounds for (i, c) in enumerate(tri_cols)
        tri_cpos[c] = i
    end
    rem_cpos = zeros(Int, n)
    @inbounds for (j, c) in enumerate(rem_cols)
        rem_cpos[c] = j
    end

    l_row_ptr = Vector{Int32}(undef, k + 1)
    l_col_idx = Int32[]
    c_row_ptr = Vector{Int32}(undef, k + 1)
    c_col_idx = Int32[]
    @inbounds for i in 1:k
        l_row_ptr[i] = Int32(length(l_col_idx) + 1)
        c_row_ptr[i] = Int32(length(c_col_idx) + 1)
        r = tri_rows[i]
        has_diag = false
        for c in row_vars[r]
            cp = tri_cpos[c]
            if cp > 0
                if cp == i
                    has_diag = true
                elseif cp < i
                    push!(l_col_idx, Int32(cp))
                else
                    return nothing
                end
            else
                push!(c_col_idx, Int32(rem_cpos[c]))
            end
        end
        has_diag || return nothing
        # Sort column indices per row for sequential access.
        l0, l1 = Int(l_row_ptr[i]), length(l_col_idx)
        l1 > l0 && sort!(@view l_col_idx[l0:l1])
        c0, c1 = Int(c_row_ptr[i]), length(c_col_idx)
        c1 > c0 && sort!(@view c_col_idx[c0:c1])
    end
    l_row_ptr[k + 1] = Int32(length(l_col_idx) + 1)
    c_row_ptr[k + 1] = Int32(length(c_col_idx) + 1)

    b_row_ptr = Vector{Int32}(undef, g + 1)
    b_col_idx = Int32[]
    d_row_ptr = Vector{Int32}(undef, g + 1)
    d_col_idx = Int32[]
    @inbounds for r in 1:g
        b_row_ptr[r] = Int32(length(b_col_idx) + 1)
        d_row_ptr[r] = Int32(length(d_col_idx) + 1)
        rr = rem_rows[r]
        for c in row_vars[rr]
            cp = tri_cpos[c]
            if cp > 0
                push!(b_col_idx, Int32(cp))
            else
                push!(d_col_idx, Int32(rem_cpos[c]))
            end
        end
        b0, b1 = Int(b_row_ptr[r]), length(b_col_idx)
        b1 > b0 && sort!(@view b_col_idx[b0:b1])
        d0, d1 = Int(d_row_ptr[r]), length(d_col_idx)
        d1 > d0 && sort!(@view d_col_idx[d0:d1])
    end
    b_row_ptr[g + 1] = Int32(length(b_col_idx) + 1)
    d_row_ptr[g + 1] = Int32(length(d_col_idx) + 1)

    nnz_l = length(l_col_idx)
    nnz_b = length(b_col_idx)
    # Cost in the same 2-flops-per-complex-FMA units as `_compute_lu_plan`:
    #   factor = 2/3 g^3 + 2 nnz_L * g + k * g + 2 g^2 * k  (dense GEMM for B * W)
    #   4 ldivs = 4 * 2 * (nnz_L + nnz_B + g^2 + k * g)
    g_ldiv = g <= 12 ? 1.4 * g^2 : 2.0 * g^2
    factor_cost = (2.0 / 3.0) * g^3 + 2.0 * nnz_l * g + Float64(k * g) +
        2.0 * Float64(g) * Float64(min(g * k, nnz_b + (g * k) ÷ 4))
    ldiv_cost = 2.0 * Float64(nnz_l + nnz_b + k * g) + g_ldiv
    cost = factor_cost + 4.0 * ldiv_cost
    return TriSchurSpec(
        n, k, g, tri_rows, tri_cols, rem_rows, rem_cols,
        l_row_ptr, l_col_idx, c_row_ptr, c_col_idx,
        b_row_ptr, b_col_idx, d_row_ptr, d_col_idx,
        cost,
    )
end

function _greedy_tri_match(adj1::Vector{Vector{Int}}, adj2::Vector{Vector{Int}}, n::Int)
    avail1 = trues(n)
    avail2 = trues(n)
    seq1 = Int[]
    seq2 = Int[]
    sizehint!(seq1, n)
    sizehint!(seq2, n)
    @inbounds while length(seq1) < n - 1
        best_r = 0
        best_deg = n + 1
        for r in 1:n
            avail1[r] || continue
            d = 0
            for c in adj1[r]
                avail2[c] && (d += 1)
            end
            if d >= 1 && d < best_deg
                best_deg = d
                best_r = r
                d == 1 && break
            end
        end
        best_r == 0 && break
        best_c = 0
        best_cdeg = n + 1
        for c in adj1[best_r]
            avail2[c] || continue
            cd = 0
            for rr in adj2[c]
                avail1[rr] && (cd += 1)
            end
            if cd < best_cdeg
                best_cdeg = cd
                best_c = c
            end
        end
        push!(seq1, best_r)
        push!(seq2, best_c)
        avail1[best_r] = false
        for c in adj1[best_r]
            avail2[c] = false
        end
    end
    return seq1, seq2
end

function _detect_tri_schur(
        row_vars::Vector{Vector{Int}},
        col_rows::Vector{Vector{Int}},
        n::Int,
    )::Union{Nothing, TriSchurSpec}
    (n >= 10 && length(row_vars) == n && length(col_rows) == n) || return nothing
    # Direction 1: direct lower-triangular block L.
    tr1, tc1 = _greedy_tri_match(row_vars, col_rows, n)
    best = _build_tri_schur_spec(row_vars, n, tr1, tc1)
    # Direction 2: upper-triangular block U (reversed -> lower-triangular L).
    uc, ur = _greedy_tri_match(col_rows, row_vars, n)
    if length(ur) >= 4
        reverse!(ur)
        reverse!(uc)
        cand = _build_tri_schur_spec(row_vars, n, ur, uc)
        if cand !== nothing && (best === nothing || cand.cost < best.cost)
            best = cand
        end
    end
    return best
end

const _TRI_PIVOT_TOL2 = 1.0e-12  # |L[i,i]| > 1e-6 * max_col (caps growth factor <= 1e6)

mutable struct TriSchurLU
    const spec::TriSchurSpec
    const inv_dr::Vector{Float64}
    const inv_di::Vector{Float64}
    const l_vr::Vector{Float64}
    const l_vi::Vector{Float64}
    const b_vr::Vector{Float64}
    const b_vi::Vector{Float64}
    const Wr::Matrix{Float64}       # k × g
    const Wi::Matrix{Float64}       # k × g
    const col_max2::Vector{Float64} # length k scratch
    const y1r::Vector{Float64}      # length k scratch
    const y1i::Vector{Float64}      # length k scratch
    const rhs_buf::Vector{ComplexF64} # length g (for LAPACK / adjoint)
    const x2_buf::Vector{ComplexF64}  # length g (for LAPACK / adjoint)
    const lu::SplitLU               # g × g Schur complement
    const dense::SplitLU            # n × n full fallback
    const fallback::Base.RefValue{Bool}
end

function TriSchurLU(spec::TriSchurSpec)
    k, g, n = spec.k, spec.g, spec.n
    nnz_l = length(spec.l_col_idx)
    nnz_b = length(spec.b_col_idx)
    return TriSchurLU(
        spec,
        zeros(Float64, k), zeros(Float64, k),
        zeros(Float64, nnz_l), zeros(Float64, nnz_l),
        zeros(Float64, nnz_b), zeros(Float64, nnz_b),
        zeros(Float64, k, g), zeros(Float64, k, g),
        zeros(Float64, k),
        zeros(Float64, k), zeros(Float64, k),
        zeros(ComplexF64, g), zeros(ComplexF64, g),
        SplitLU(g), SplitLU(n),
        Ref(false),
    )
end

Base.size(F::TriSchurLU) = (F.spec.n, F.spec.n)
LinearAlgebra.issuccess(F::TriSchurLU) = LinearAlgebra.issuccess(F.fallback[] ? F.dense : F.lu)

@noinline function _tri_dense_retry!(F::TriSchurLU, A)
    F.fallback[] = true
    factorize!(F.dense, A)
    return F
end

function factorize!(F::TriSchurLU, A::AbstractMatrix{<:Complex})
    F.fallback[] = false
    spec = F.spec
    k, g = spec.k, spec.g
    tri_rows, tri_cols = spec.tri_rows, spec.tri_cols
    rem_rows, rem_cols = spec.rem_rows, spec.rem_cols
    l_rp, l_ci = spec.l_row_ptr, spec.l_col_idx
    c_rp, c_ci = spec.c_row_ptr, spec.c_col_idx
    b_rp, b_ci = spec.b_row_ptr, spec.b_col_idx
    d_rp, d_ci = spec.d_row_ptr, spec.d_col_idx
    inv_dr, inv_di = F.inv_dr, F.inv_di
    l_vr, l_vi = F.l_vr, F.l_vi
    b_vr, b_vi = F.b_vr, F.b_vi
    Wr, Wi = F.Wr, F.Wi
    col_max2 = F.col_max2
    @inbounds begin
        fill!(col_max2, 0.0)
        # Load strictly lower-triangular L and track column maxes.
        for i in 1:k
            rr = tri_rows[i]
            for p in Int(l_rp[i]):(Int(l_rp[i + 1]) - 1)
                c = Int(l_ci[p])
                ar, ai = reim(ComplexF64(A[rr, tri_cols[c]]))
                l_vr[p] = ar; l_vi[p] = ai
                m2 = muladd(ar, ar, ai * ai)
                m2 > col_max2[c] && (col_max2[c] = m2)
            end
        end
        # Load B and track column maxes.
        for r in 1:g
            rr = rem_rows[r]
            for p in Int(b_rp[r]):(Int(b_rp[r + 1]) - 1)
                c = Int(b_ci[p])
                ar, ai = reim(ComplexF64(A[rr, tri_cols[c]]))
                b_vr[p] = ar; b_vi[p] = ai
                m2 = muladd(ar, ar, ai * ai)
                m2 > col_max2[c] && (col_max2[c] = m2)
            end
        end
        # Invert diagonal of L with stability growth guard.
        for i in 1:k
            dr, di = reim(ComplexF64(A[tri_rows[i], tri_cols[i]]))
            am = muladd(dr, dr, di * di)
            if !(1.0e-290 < am < 1.0e290 && am > _TRI_PIVOT_TOL2 * col_max2[i])
                return _tri_dense_retry!(F, A)
            end
            inv_am = 1.0 / am
            inv_dr[i] = dr * inv_am
            inv_di[i] = -di * inv_am
        end
        # Compute W = L \ C (k × g).
        fill!(Wr, 0.0); fill!(Wi, 0.0)
        for i in 1:k
            rr = tri_rows[i]
            for p in Int(c_rp[i]):(Int(c_rp[i + 1]) - 1)
                j = Int(c_ci[p])
                Wr[i, j], Wi[i, j] = reim(ComplexF64(A[rr, rem_cols[j]]))
            end
        end
        for j in 1:g
            for i in 1:k
                sr, si = Wr[i, j], Wi[i, j]
                for p in Int(l_rp[i]):(Int(l_rp[i + 1]) - 1)
                    c = Int(l_ci[p])
                    lr, li = l_vr[p], l_vi[p]
                    wr, wi = Wr[c, j], Wi[c, j]
                    sr = muladd(-lr, wr, muladd(li, wi, sr))
                    si = muladd(-lr, wi, muladd(-li, wr, si))
                end
                idr, idi = inv_dr[i], inv_di[i]
                Wr[i, j] = muladd(sr, idr, -si * idi)
                Wi[i, j] = muladd(sr, idi, si * idr)
            end
        end
        # Form Schur complement S = D - B * W (g × g) and factor S.
        S = F.lu
        if USE_LAPACK && S.use_lapack
            M = S.lapack_A
            fill!(M, zero(ComplexF64))
            for r in 1:g
                rr = rem_rows[r]
                for p in Int(d_rp[r]):(Int(d_rp[r + 1]) - 1)
                    j = Int(d_ci[p])
                    M[r, j] = ComplexF64(A[rr, rem_cols[j]])
                end
            end
            for j in 1:g
                for r in 1:g
                    sr, si = reim(M[r, j])
                    for p in Int(b_rp[r]):(Int(b_rp[r + 1]) - 1)
                        c = Int(b_ci[p])
                        br, bi = b_vr[p], b_vi[p]
                        wr, wi = Wr[c, j], Wi[c, j]
                        sr = muladd(-br, wr, muladd(bi, wi, sr))
                        si = muladd(-br, wi, muladd(-bi, wr, si))
                    end
                    M[r, j] = ComplexF64(sr, si)
                end
            end
            _factorize_split_lapack!(S)
        else
            Sr, Si = S.re, S.im
            fill!(Sr, 0.0); fill!(Si, 0.0)
            for r in 1:g
                rr = rem_rows[r]
                for p in Int(d_rp[r]):(Int(d_rp[r + 1]) - 1)
                    j = Int(d_ci[p])
                    Sr[r, j], Si[r, j] = reim(ComplexF64(A[rr, rem_cols[j]]))
                end
            end
            for j in 1:g
                for r in 1:g
                    sr, si = Sr[r, j], Si[r, j]
                    for p in Int(b_rp[r]):(Int(b_rp[r + 1]) - 1)
                        c = Int(b_ci[p])
                        br, bi = b_vr[p], b_vi[p]
                        wr, wi = Wr[c, j], Wi[c, j]
                        sr = muladd(-br, wr, muladd(bi, wi, sr))
                        si = muladd(-br, wi, muladd(-bi, wr, si))
                    end
                    Sr[r, j] = sr; Si[r, j] = si
                end
            end
            _factorize_split_in_place!(S)
        end
        LinearAlgebra.issuccess(S) || return _tri_dense_retry!(F, A)
    end
    return F
end

function LinearAlgebra.ldiv!(x::AbstractVector{<:Complex}, F::TriSchurLU, b::AbstractVector)
    F.fallback[] && return LinearAlgebra.ldiv!(x, F.dense, b)
    spec = F.spec
    k, g = spec.k, spec.g
    tri_rows, tri_cols = spec.tri_rows, spec.tri_cols
    rem_rows, rem_cols = spec.rem_rows, spec.rem_cols
    l_rp, l_ci = spec.l_row_ptr, spec.l_col_idx
    b_rp, b_ci = spec.b_row_ptr, spec.b_col_idx
    inv_dr, inv_di = F.inv_dr, F.inv_di
    l_vr, l_vi = F.l_vr, F.l_vi
    b_vr, b_vi = F.b_vr, F.b_vi
    Wr, Wi = F.Wr, F.Wi
    y1r, y1i = F.y1r, F.y1i
    S = F.lu
    @inbounds begin
        # 1. Forward solve L y1 = b[tri_rows]
        for i in 1:k
            sr, si = reim(ComplexF64(b[tri_rows[i]]))
            for p in Int(l_rp[i]):(Int(l_rp[i + 1]) - 1)
                c = Int(l_ci[p])
                lr, li = l_vr[p], l_vi[p]
                yr, yi = y1r[c], y1i[c]
                sr = muladd(-lr, yr, muladd(li, yi, sr))
                si = muladd(-lr, yi, muladd(-li, yr, si))
            end
            idr, idi = inv_dr[i], inv_di[i]
            y1r[i] = muladd(sr, idr, -si * idi)
            y1i[i] = muladd(sr, idi, si * idr)
        end
        # 2. Form r2 = b[rem_rows] - B * y1 and solve S x2 = r2
        if USE_LAPACK && S.use_lapack
            rhs = F.rhs_buf
            for r in 1:g
                sr, si = reim(ComplexF64(b[rem_rows[r]]))
                for p in Int(b_rp[r]):(Int(b_rp[r + 1]) - 1)
                    c = Int(b_ci[p])
                    br, bi = b_vr[p], b_vi[p]
                    yr, yi = y1r[c], y1i[c]
                    sr = muladd(-br, yr, muladd(bi, yi, sr))
                    si = muladd(-br, yi, muladd(-bi, yr, si))
                end
                rhs[r] = ComplexF64(sr, si)
            end
            LinearAlgebra.ldiv!(F.x2_buf, S, rhs)
            x2 = F.x2_buf
            for j in 1:g
                zr, zi = reim(x2[j])
                x[rem_cols[j]] = x2[j]
                @simd ivdep for i in 1:k
                    wr, wi = Wr[i, j], Wi[i, j]
                    y1r[i] = muladd(-wr, zr, muladd(wi, zi, y1r[i]))
                    y1i[i] = muladd(-wr, zi, muladd(-wi, zr, y1i[i]))
                end
            end
        else
            xre, xim = S.xre, S.xim
            for r in 1:g
                sr, si = reim(ComplexF64(b[rem_rows[r]]))
                for p in Int(b_rp[r]):(Int(b_rp[r + 1]) - 1)
                    c = Int(b_ci[p])
                    br, bi = b_vr[p], b_vi[p]
                    yr, yi = y1r[c], y1i[c]
                    sr = muladd(-br, yr, muladd(bi, yi, sr))
                    si = muladd(-br, yi, muladd(-bi, yr, si))
                end
                xre[r] = sr; xim[r] = si
            end
            _ldiv_split_in_place!(S)
            for j in 1:g
                zr, zi = xre[j], xim[j]
                x[rem_cols[j]] = ComplexF64(zr, zi)
                @simd ivdep for i in 1:k
                    wr, wi = Wr[i, j], Wi[i, j]
                    y1r[i] = muladd(-wr, zr, muladd(wi, zi, y1r[i]))
                    y1i[i] = muladd(-wr, zi, muladd(-wi, zr, y1i[i]))
                end
            end
        end
        for i in 1:k
            x[tri_cols[i]] = ComplexF64(y1r[i], y1i[i])
        end
    end
    return x
end

# Adjoint solve J^H x = b:
#   S^H x2 = b[rem_cols] - W^H b[tri_cols]
#   L^H x1 = b[tri_cols] - B^H x2
function ldiv_adjoint!(x::AbstractVector{<:Complex}, F::TriSchurLU, b::AbstractVector)
    F.fallback[] && return ldiv_adjoint!(x, F.dense, b)
    spec = F.spec
    k, g = spec.k, spec.g
    tri_rows, tri_cols = spec.tri_rows, spec.tri_cols
    rem_rows, rem_cols = spec.rem_rows, spec.rem_cols
    l_rp, l_ci = spec.l_row_ptr, spec.l_col_idx
    b_rp, b_ci = spec.b_row_ptr, spec.b_col_idx
    inv_dr, inv_di = F.inv_dr, F.inv_di
    l_vr, l_vi = F.l_vr, F.l_vi
    b_vr, b_vi = F.b_vr, F.b_vi
    Wr, Wi = F.Wr, F.Wi
    t1r, t1i = F.y1r, F.y1i
    rhs, x2 = F.rhs_buf, F.x2_buf
    @inbounds begin
        for i in 1:k
            t1r[i], t1i[i] = reim(ComplexF64(b[tri_cols[i]]))
        end
        # rhs[j] = b[rem_cols[j]] - sum_i conj(W[i, j]) * b1[i]
        for j in 1:g
            sr, si = reim(ComplexF64(b[rem_cols[j]]))
            for i in 1:k
                wr, wi = Wr[i, j], Wi[i, j]
                br, bi = t1r[i], t1i[i]
                # conj(w) * b1 = (wr - i wi)(br + i bi) = (wr*br + wi*bi) + i(wr*bi - wi*br)
                sr = muladd(-wr, br, muladd(-wi, bi, sr))
                si = muladd(-wr, bi, muladd(wi, br, si))
            end
            rhs[j] = ComplexF64(sr, si)
        end
        ldiv_adjoint!(x2, F.lu, rhs)
        # t1 -= B^H * x2  (B stored CSR: for each row r, col c, t1[c] -= conj(B[r,c]) * x2[r])
        for r in 1:g
            xr, xi = reim(x2[r])
            x[rem_rows[r]] = x2[r]
            for p in Int(b_rp[r]):(Int(b_rp[r + 1]) - 1)
                c = Int(b_ci[p])
                br, bi = b_vr[p], b_vi[p]
                t1r[c] = muladd(-br, xr, muladd(-bi, xi, t1r[c]))
                t1i[c] = muladd(-br, xi, muladd(bi, xr, t1i[c]))
            end
        end
        # Upper-triangular back-solve L^H x1 = t1 (i = k down to 1)
        for i in k:-1:1
            sr, si = t1r[i], t1i[i]
            # conj(inv_d[i]) * s = (idr - i idi)(sr + i si) = (idr*sr + idi*si) + i(idr*si - idi*sr)
            idr, idi = inv_dr[i], inv_di[i]
            xr = muladd(idr, sr, idi * si)
            xi = muladd(idr, si, -idi * sr)
            x[tri_rows[i]] = ComplexF64(xr, xi)
            for p in Int(l_rp[i]):(Int(l_rp[i + 1]) - 1)
                c = Int(l_ci[p])
                lr, li = l_vr[p], l_vi[p]
                t1r[c] = muladd(-lr, xr, muladd(-li, xi, t1r[c]))
                t1i[c] = muladd(-lr, xi, muladd(li, xr, t1i[c]))
            end
        end
    end
    return x
end
