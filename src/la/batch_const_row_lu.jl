# W-wide cross-path SIMD Constant-Row Column-Pivoted Schur LU (`BatchConstRowSchurLU{W}`).
# Mirrors `ConstRowSchurLU` (`src/la/const_row_lu.jl`) in `ComplexVec{W}` arithmetic:
#   S = J₁₂ - J₁₁ K  (m × m, touching only the ~k/n nonzeros in pivot columns p₁),
#   x₂ = S \ (u_nl - J₁₁ (B⁻¹ u_lin)),  x₁ = B⁻¹ u_lin - K x₂.

@inline function _cmul_scalar(a::ComplexVec{W}, qr::Float64, qi::Float64) where {W}
    ar, ai = a.r, a.i
    return ComplexVec{W}(
        ntuple(w -> @inbounds(muladd(ar[w], qr, -ai[w] * qi)), Val(W)),
        ntuple(w -> @inbounds(muladd(ar[w], qi, ai[w] * qr)), Val(W)),
    )
end

@inline function _cmul_scalar_add(a::ComplexVec{W}, qr::Float64, qi::Float64, c::ComplexVec{W}) where {W}
    ar, ai = a.r, a.i
    cr, ci = c.r, c.i
    return ComplexVec{W}(
        ntuple(w -> @inbounds(muladd(ar[w], qr, muladd(-ai[w], qi, cr[w]))), Val(W)),
        ntuple(w -> @inbounds(muladd(ar[w], qi, muladd(ai[w], qr, ci[w]))), Val(W)),
    )
end

@inline function _cmul_scalar_sub(a::ComplexVec{W}, qr::Float64, qi::Float64, c::ComplexVec{W}) where {W}
    ar, ai = a.r, a.i
    cr, ci = c.r, c.i
    return ComplexVec{W}(
        ntuple(w -> @inbounds(muladd(-ar[w], qr, muladd(ai[w], qi, cr[w]))), Val(W)),
        ntuple(w -> @inbounds(muladd(-ar[w], qi, muladd(-ai[w], qr, ci[w]))), Val(W)),
    )
end

@inline function _iszero_cv(a::ComplexVec{W}) where {W}
    ar, ai = a.r, a.i
    @inbounds for w in 1:W
        (ar[w] == 0.0 && ai[w] == 0.0) || return false
    end
    return true
end

mutable struct BatchConstRowSchurLU{W}
    const spec::ConstRowSpec
    const lu::BatchSplitLU{W}            # m × m Schur complement S = J₁₂ - J₁₁ K
    const j11_vals::Vector{ComplexVec{W}} # length nnz11
    const w1buf::Vector{ComplexVec{W}}    # length k scratch
    dense_lu::Union{Nothing, BatchSplitLU{W}} # lazy n × n fallback for equilibrated dense A
    const use_dense::Base.RefValue{Bool}
    const nonsingular::Vector{Bool}
end

function BatchConstRowSchurLU{W}(spec::ConstRowSpec) where {W}
    z = zero(ComplexVec{W})
    return BatchConstRowSchurLU{W}(
        spec, BatchSplitLU{W}(spec.m),
        fill(z, length(spec.j11_col_idx)),
        fill(z, spec.k),
        nothing, Ref(false), fill(false, W),
    )
end

# Compute S = J₁₂ - J₁₁ K (with J₁₂ already placed in S) and factor the m × m Schur complement.
function _factor_const_row_schur!(F::BatchConstRowSchurLU{W}) where {W}
    spec = F.spec
    m = spec.m
    r11, c11 = spec.j11_row_ptr, spec.j11_col_idx
    j11_vals = F.j11_vals
    K_tr, K_ti = spec.K_tr, spec.K_ti
    S = F.lu.M
    @inbounds for r in 1:m
        p0 = Int(r11[r]); p1 = Int(r11[r + 1]) - 1
        p0 > p1 && continue
        j = 1
        while j + 1 <= m
            s0 = S[r, j]
            s1 = S[r, j + 1]
            for p in p0:p1
                l = Int(c11[p])
                vp = j11_vals[p]
                s0 = _cmul_scalar_sub(vp, K_tr[j, l], K_ti[j, l], s0)
                s1 = _cmul_scalar_sub(vp, K_tr[j + 1, l], K_ti[j + 1, l], s1)
            end
            S[r, j] = s0
            S[r, j + 1] = s1
            j += 2
        end
        if j <= m
            s0 = S[r, j]
            for p in p0:p1
                l = Int(c11[p])
                s0 = _cmul_scalar_sub(j11_vals[p], K_tr[j, l], K_ti[j, l], s0)
            end
            S[r, j] = s0
        end
    end
    _factor_batch_split!(F.lu)
    @inbounds for w in 1:W
        F.nonsingular[w] = F.lu.nonsingular[w]
    end
    return F
end

# Direct-from-tape factorization (zero n×n clear, zero copy of constant linear rows!).
function _factor_const_row_tape!(F::BatchConstRowSchurLU{W}, tape::Vector{ComplexVec{W}}) where {W}
    F.use_dense[] = false
    spec = F.spec
    j11_vals = F.j11_vals
    s11 = spec.j11_slot_idx
    @inbounds for p in eachindex(s11)
        j11_vals[p] = tape[Int(s11[p])]
    end
    S = F.lu.M
    ModelKit.zero!(S)
    r12, c12, s12 = spec.j12_row_ptr, spec.j12_col_idx, spec.j12_slot_idx
    @inbounds for r in 1:spec.m
        for p in Int(r12[r]):(Int(r12[r + 1]) - 1)
            S[r, Int(c12[p])] = tape[Int(s12[p])]
        end
    end
    return _factor_const_row_schur!(F)
end

@inline function _batch_const_rows_match(A::Matrix{ComplexVec{W}}, spec::ConstRowSpec) where {W}
    const_rows = spec.const_rows
    A_lin = spec.A_lin
    k, n = spec.k, spec.n
    @inbounds for j in 1:n
        for c in 1:k
            v = A[const_rows[c], j]
            ar, ai = reim(A_lin[c, j])
            vr, vi = v.r, v.i
            for w in 1:W
                (vr[w] == ar && vi[w] == ai) || return false
            end
        end
    end
    return true
end

function batch_factorize!(F::BatchConstRowSchurLU{W}, A::Matrix{ComplexVec{W}}) where {W}
    spec = F.spec
    if !_batch_const_rows_match(A, spec)
        dlu = F.dense_lu
        if dlu === nothing
            dlu = BatchSplitLU{W}(spec.n)
            F.dense_lu = dlu
        end
        copyto!(dlu.M, A)
        _factor_batch_split!(dlu)
        F.use_dense[] = true
        @inbounds for w in 1:W
            F.nonsingular[w] = dlu.nonsingular[w]
        end
        return F
    end
    F.use_dense[] = false
    nl_rows, p1_cols, p2_cols = spec.nl_rows, spec.p1_cols, spec.p2_cols
    r11, c11 = spec.j11_row_ptr, spec.j11_col_idx
    r12, c12 = spec.j12_row_ptr, spec.j12_col_idx
    j11_vals = F.j11_vals
    S = F.lu.M
    ModelKit.zero!(S)
    @inbounds for r in 1:spec.m
        rr = nl_rows[r]
        for p in Int(r11[r]):(Int(r11[r + 1]) - 1)
            j11_vals[p] = A[rr, p1_cols[Int(c11[p])]]
        end
        for p in Int(r12[r]):(Int(r12[r + 1]) - 1)
            j = Int(c12[p])
            S[r, j] = A[rr, p2_cols[j]]
        end
    end
    return _factor_const_row_schur!(F)
end

function batch_ldiv!(
        X::Vector{ComplexVec{W}}, F::BatchConstRowSchurLU{W},
        B::Vector{ComplexVec{W}}
    ) where {W}
    if F.use_dense[]
        return batch_ldiv!(X, F.dense_lu::BatchSplitLU{W}, B)
    end
    spec = F.spec
    k, m = spec.k, spec.m
    const_rows, nl_rows = spec.const_rows, spec.nl_rows
    p1_cols, p2_cols = spec.p1_cols, spec.p2_cols
    invBr, invBi = spec.invBr, spec.invBi
    Kr, Ki = spec.Kr, spec.Ki
    w1 = F.w1buf
    r_nl = F.lu.xbuf
    has_w = false
    @inbounds begin
        for c in 1:k
            bc = B[const_rows[c]]
            _iszero_cv(bc) && continue
            if !has_w
                for i in 1:k
                    w1[i] = _cmul_scalar(bc, invBr[i, c], invBi[i, c])
                end
                has_w = true
            else
                for i in 1:k
                    w1[i] = _cmul_scalar_add(bc, invBr[i, c], invBi[i, c], w1[i])
                end
            end
        end
        if has_w
            r11, c11 = spec.j11_row_ptr, spec.j11_col_idx
            j11_vals = F.j11_vals
            for r in 1:m
                s = B[nl_rows[r]]
                for p in Int(r11[r]):(Int(r11[r + 1]) - 1)
                    s = _fnmadd(j11_vals[p], w1[Int(c11[p])], s)
                end
                r_nl[r] = s
            end
        else
            for r in 1:m
                r_nl[r] = B[nl_rows[r]]
            end
        end

        _ldiv_batch_split_vec!(r_nl, F.lu)

        # Write x₂ = z₂ directly, and compute x₁ = (has_w ? w1 : 0) - K * z₂ (2 cols at a time).
        for j in 1:m
            X[p2_cols[j]] = r_nl[j]
        end
        j = 1
        if !has_w
            if m >= 2
                z0, z1 = r_nl[1], r_nl[2]
                for i in 1:k
                    t = _cmul_scalar(z0, -Kr[i, 1], -Ki[i, 1])
                    w1[i] = _cmul_scalar_sub(z1, Kr[i, 2], Ki[i, 2], t)
                end
                j = 3
            elseif m == 1
                z0 = r_nl[1]
                for i in 1:k
                    w1[i] = _cmul_scalar(z0, -Kr[i, 1], -Ki[i, 1])
                end
                j = 2
            end
        end
        while j + 1 <= m
            z0, z1 = r_nl[j], r_nl[j + 1]
            for i in 1:k
                t = _cmul_scalar_sub(z0, Kr[i, j], Ki[i, j], w1[i])
                w1[i] = _cmul_scalar_sub(z1, Kr[i, j + 1], Ki[i, j + 1], t)
            end
            j += 2
        end
        if j <= m
            z0 = r_nl[j]
            for i in 1:k
                w1[i] = _cmul_scalar_sub(z0, Kr[i, j], Ki[i, j], w1[i])
            end
        end
        for i in 1:k
            X[p1_cols[i]] = w1[i]
        end
    end
    return X
end

function extract_lane!(dest::ConstRowSchurLU, src::BatchConstRowSchurLU{W}, w::Int) where {W}
    if src.use_dense[]
        dlu = dest.dense_lu
        if dlu === nothing
            dlu = SplitLU(dest.spec.n)
            dest.dense_lu = dlu
        end
        extract_lane!(dlu, src.dense_lu::BatchSplitLU{W}, w)
        dest.use_dense[] = true
        dest.nonsingular[] = src.nonsingular[w]
        return dest
    end
    dest.use_dense[] = false
    vr, vi = dest.j11_vr, dest.j11_vi
    j11_vals = src.j11_vals
    @inbounds for p in eachindex(j11_vals)
        v = j11_vals[p]
        vr[p] = v.r[w]
        vi[p] = v.i[w]
    end
    extract_lane!(dest.lu, src.lu, w)
    dest.nonsingular[] = src.nonsingular[w]
    return dest
end
