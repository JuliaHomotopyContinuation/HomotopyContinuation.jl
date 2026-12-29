# Constant-row column-pivoted Schur LU (`ConstRowSchurLU`) for square systems with `k`
# constant-Jacobian linear equations `A_lin * x + b(p) = 0`.
#
# Precomputes once per system a rank-revealing column-pivoted partition `A_lin * P = [B N]`
# (`B ∈ C^{k×k}` maximally well-conditioned, `K = B⁻¹ N ∈ C^{k×m}`, `m = n - k`, `||K||_∞ ≤ 1e3`).
# Substituting `x₁ = B⁻¹ u_lin - K x₂` reduces `J Δx = u` exactly to the `m × m` Schur
# complement `S = J₁₂ - J₁₁ K` (touching only the `k/n` nonzeros of `J_nl` in pivot columns `p₁`),
# cutting factorization flops by ~4× and `ldiv!` overhead by ~2.3× vs unitary QR.

struct ConstRowSpec
    n::Int
    k::Int
    m::Int                       # n - k
    const_rows::Vector{Int}      # length k
    nl_rows::Vector{Int}         # length m
    p1_cols::Vector{Int}         # length k (pivot columns -> x₁)
    p2_cols::Vector{Int}         # length m (free columns  -> x₂)
    A_lin::Matrix{ComplexF64}    # k × n exact constant linear rows (for dense-fallback check)
    invBr::Matrix{Float64}       # k × k: real(B⁻¹)
    invBi::Matrix{Float64}       # k × k: imag(B⁻¹)
    Kr::Matrix{Float64}          # k × m: real(B⁻¹ N)
    Ki::Matrix{Float64}          # k × m: imag(B⁻¹ N)
    K_tr::Matrix{Float64}        # m × k: transpose(Kr) for contiguous j = 1:m in S = J₁₂ - J₁₁ K
    K_ti::Matrix{Float64}        # m × k: transpose(Ki)
    # CSR sparsity of J₁₁ (m × k) and J₁₂ (m × m) with local column indices (1..k, 1..m):
    j11_row_ptr::Vector{Int32}   # length m + 1
    j11_col_idx::Vector{Int32}   # length nnz11 (1..k)
    j11_slot_idx::Vector{Int32}  # length nnz11 (slot in jac.tape)
    j12_row_ptr::Vector{Int32}   # length m + 1
    j12_col_idx::Vector{Int32}   # length nnz12 (1..m)
    j12_slot_idx::Vector{Int32}  # length nnz12 (slot in jac.tape)
    cost::Float64
end

function _detect_const_row_schur(F, n::Int)
    n < 16 && return nothing
    F isa ModelKit.InterpretedSystem || return nothing
    jac = F.cache.f64.jac
    jac === nothing && return nothing
    seq = jac.sequence
    tape = jac.tape

    is_const = falses(length(tape))
    @inbounds for j in seq.constants_range
        is_const[j] = true
    end
    @inbounds for ins in seq.const_instrs
        ins.op === ModelKit.OP_STOP && break
        is_const[Int(ins.output)] = true
    end

    row_const = trues(n)
    row_nnz = zeros(Int, n)
    @inbounds for (r32, _, k32) in seq.U_rc_assignments
        ri = Int(r32)
        row_nnz[ri] += 1
        is_const[Int(k32)] || (row_const[ri] = false)
    end

    const_rows = Int[]
    nl_rows = Int[]
    row_to_nl = zeros(Int, n)
    row_to_const = zeros(Int, n)
    for r in 1:n
        if row_const[r] && row_nnz[r] > 0
            push!(const_rows, r)
            row_to_const[r] = length(const_rows)
        else
            push!(nl_rows, r)
            row_to_nl[r] = length(nl_rows)
        end
    end
    k = length(const_rows)
    m = length(nl_rows)
    (k >= 4 && m >= 4) || return nothing

    nl_nnz = sum(r -> row_nnz[r], nl_rows; init = 0)
    dense_cost = (2.0 / 3.0) * n^3 + 8.0 * n^2
    est_nnz11 = nl_nnz * (k / n)
    cr_cost = (2.0 / 3.0) * m^3 + 0.5 * est_nnz11 * m + 4.0 * (2.0 * m^2 + k * n + est_nnz11)
    cr_cost < 0.75 * dense_cost || return nothing

    # Extract exact constant A_lin (k × n) from jac.tape.
    A_lin = zeros(ComplexF64, k, n)
    @inbounds for (r32, c32, k32) in seq.U_rc_assignments
        rc = row_to_const[Int(r32)]
        rc != 0 && (A_lin[rc, Int(c32)] = tape[Int(k32)])
    end
    all(isfinite, A_lin) || return nothing

    # Rank-revealing column-pivoted QR of A_lin (`k × n`) selects maximally well-conditioned B.
    Fqp = LinearAlgebra.qr(A_lin, LinearAlgebra.ColumnNorm())
    p = Fqp.p
    p1_cols = Int[p[i] for i in 1:k]
    p2_cols = Int[p[k + j] for j in 1:m]
    B = A_lin[:, p1_cols]
    N = A_lin[:, p2_cols]
    sv = LinearAlgebra.svdvals(B)
    (isempty(sv) || !isfinite(sv[1]) || sv[1] == 0.0 || sv[end] <= 1.0e-8 * sv[1]) && return nothing

    invB = inv(B)
    Kmat = invB * N
    (all(isfinite, invB) && all(isfinite, Kmat)) || return nothing
    LinearAlgebra.opnorm(Kmat, Inf) <= 1.0e3 || return nothing

    invBr = Matrix{Float64}(real.(invB))
    invBi = Matrix{Float64}(imag.(invB))
    Kr = Matrix{Float64}(real.(Kmat))
    Ki = Matrix{Float64}(imag.(Kmat))
    K_tr = Matrix{Float64}(transpose(Kr))
    K_ti = Matrix{Float64}(transpose(Ki))

    col_to_p1 = zeros(Int32, n)
    col_to_p2 = zeros(Int32, n)
    @inbounds for i in 1:k
        col_to_p1[p1_cols[i]] = Int32(i)
    end
    @inbounds for j in 1:m
        col_to_p2[p2_cols[j]] = Int32(j)
    end

    c11 = zeros(Int32, m)
    c12 = zeros(Int32, m)
    @inbounds for (r32, c32, _) in seq.U_rc_assignments
        rn = row_to_nl[Int(r32)]
        rn == 0 && continue
        if col_to_p1[Int(c32)] != 0
            c11[rn] += Int32(1)
        else
            c12[rn] += Int32(1)
        end
    end
    j11_row_ptr = Vector{Int32}(undef, m + 1); j11_row_ptr[1] = Int32(1)
    j12_row_ptr = Vector{Int32}(undef, m + 1); j12_row_ptr[1] = Int32(1)
    @inbounds for r in 1:m
        j11_row_ptr[r + 1] = j11_row_ptr[r] + c11[r]
        j12_row_ptr[r + 1] = j12_row_ptr[r] + c12[r]
    end
    nnz11 = Int(j11_row_ptr[m + 1]) - 1
    nnz12 = Int(j12_row_ptr[m + 1]) - 1
    j11_col_idx = Vector{Int32}(undef, nnz11); j11_slot_idx = Vector{Int32}(undef, nnz11)
    j12_col_idx = Vector{Int32}(undef, nnz12); j12_slot_idx = Vector{Int32}(undef, nnz12)
    pos11 = copy(j11_row_ptr); pos12 = copy(j12_row_ptr)
    @inbounds for (r32, c32, k32) in seq.U_rc_assignments
        rn = row_to_nl[Int(r32)]
        rn == 0 && continue
        l1 = col_to_p1[Int(c32)]
        if l1 != 0
            idx = Int(pos11[rn])
            j11_col_idx[idx] = l1
            j11_slot_idx[idx] = k32
            pos11[rn] = Int32(idx + 1)
        else
            idx = Int(pos12[rn])
            j12_col_idx[idx] = col_to_p2[Int(c32)]
            j12_slot_idx[idx] = k32
            pos12[rn] = Int32(idx + 1)
        end
    end
    # Sort local columns within each CSR row for cache locality.
    @inbounds for (rptr, cidx, sidx) in (
            (j11_row_ptr, j11_col_idx, j11_slot_idx),
            (j12_row_ptr, j12_col_idx, j12_slot_idx),
        )
        for r in 1:m
            p0 = Int(rptr[r]); p1 = Int(rptr[r + 1]) - 1
            for i in (p0 + 1):p1
                ci = cidx[i]; si = sidx[i]
                j = i - 1
                while j >= p0 && cidx[j] > ci
                    cidx[j + 1] = cidx[j]; sidx[j + 1] = sidx[j]
                    j -= 1
                end
                cidx[j + 1] = ci; sidx[j + 1] = si
            end
        end
    end

    exact_cost = (2.0 / 3.0) * m^3 + 0.5 * nnz11 * m + 4.0 * (2.0 * m^2 + k * (k + m) + nnz11)
    exact_cost < 0.75 * dense_cost || return nothing

    return ConstRowSpec(
        n, k, m, const_rows, nl_rows, p1_cols, p2_cols, A_lin,
        invBr, invBi, Kr, Ki, K_tr, K_ti,
        j11_row_ptr, j11_col_idx, j11_slot_idx,
        j12_row_ptr, j12_col_idx, j12_slot_idx, exact_cost
    )
end

mutable struct ConstRowSchurLU
    const spec::ConstRowSpec
    const lu::SplitLU                 # m × m Schur complement S = J₁₂ - J₁₁ K
    const j11_vr::Vector{Float64}     # length nnz11
    const j11_vi::Vector{Float64}
    const w1r::Vector{Float64}        # length k scratch
    const w1i::Vector{Float64}
    const row_sr::Vector{Float64}     # length m contiguous row accumulator
    const row_si::Vector{Float64}
    const rhs_buf::Vector{ComplexF64} # length m scratch for ldiv_adjoint! / LAPACK
    const z2_buf::Vector{ComplexF64}  # length m scratch
    dense_lu::Union{Nothing, SplitLU}  # lazy n × n fallback when A's constant rows are rescaled
    const use_dense::Base.RefValue{Bool}
    const nonsingular::Base.RefValue{Bool}
end

function ConstRowSchurLU(spec::ConstRowSpec)
    nnz11 = length(spec.j11_col_idx)
    return ConstRowSchurLU(
        spec, SplitLU(spec.m),
        zeros(Float64, nnz11), zeros(Float64, nnz11),
        zeros(Float64, spec.k), zeros(Float64, spec.k),
        zeros(Float64, spec.m), zeros(Float64, spec.m),
        zeros(ComplexF64, spec.m), zeros(ComplexF64, spec.m),
        nothing, Ref(false), Ref(false),
    )
end

Base.size(F::ConstRowSchurLU) = (F.spec.n, F.spec.n)
LinearAlgebra.issuccess(F::ConstRowSchurLU) = F.nonsingular[]

@inline function _const_rows_match(A::AbstractMatrix{<:Complex}, spec::ConstRowSpec)
    const_rows = spec.const_rows
    A_lin = spec.A_lin
    k, n = spec.k, spec.n
    @inbounds for j in 1:n
        for c in 1:k
            ComplexF64(A[const_rows[c], j]) == A_lin[c, j] || return false
        end
    end
    return true
end

function factorize!(F::ConstRowSchurLU, A::AbstractMatrix{<:Complex})
    spec = F.spec
    if !_const_rows_match(A, spec)
        dlu = F.dense_lu
        if dlu === nothing
            dlu = SplitLU(spec.n)
            F.dense_lu = dlu
        end
        factorize!(dlu, A)
        F.use_dense[] = true
        F.nonsingular[] = LinearAlgebra.issuccess(dlu)
        return F
    end
    F.use_dense[] = false
    m = spec.m
    nl_rows, p1_cols, p2_cols = spec.nl_rows, spec.p1_cols, spec.p2_cols
    r11, c11 = spec.j11_row_ptr, spec.j11_col_idx
    r12, c12 = spec.j12_row_ptr, spec.j12_col_idx
    vr, vi = F.j11_vr, F.j11_vi
    sr, si = F.row_sr, F.row_si
    K_tr, K_ti = spec.K_tr, spec.K_ti
    S = F.lu
    if USE_LAPACK && S.use_lapack
        L = S.lapack_A
        @inbounds for r in 1:m
            rr = nl_rows[r]
            fill!(sr, 0.0); fill!(si, 0.0)
            for p in Int(r12[r]):(Int(r12[r + 1]) - 1)
                j = Int(c12[p])
                sr[j], si[j] = reim(ComplexF64(A[rr, p2_cols[j]]))
            end
            for p in Int(r11[r]):(Int(r11[r + 1]) - 1)
                l = Int(c11[p])
                ar, ai = reim(ComplexF64(A[rr, p1_cols[l]]))
                vr[p] = ar; vi[p] = ai
                @simd ivdep for j in 1:m
                    kr, ki = K_tr[j, l], K_ti[j, l]
                    sr[j] = muladd(-ar, kr, muladd(ai, ki, sr[j]))
                    si[j] = muladd(-ar, ki, muladd(-ai, kr, si[j]))
                end
            end
            for j in 1:m
                L[r, j] = ComplexF64(sr[j], si[j])
            end
        end
        _factorize_split_lapack!(S)
    else
        Sre, Sim = S.re, S.im
        @inbounds for r in 1:m
            rr = nl_rows[r]
            fill!(sr, 0.0); fill!(si, 0.0)
            for p in Int(r12[r]):(Int(r12[r + 1]) - 1)
                j = Int(c12[p])
                sr[j], si[j] = reim(ComplexF64(A[rr, p2_cols[j]]))
            end
            for p in Int(r11[r]):(Int(r11[r + 1]) - 1)
                l = Int(c11[p])
                ar, ai = reim(ComplexF64(A[rr, p1_cols[l]]))
                vr[p] = ar; vi[p] = ai
                @simd ivdep for j in 1:m
                    kr, ki = K_tr[j, l], K_ti[j, l]
                    sr[j] = muladd(-ar, kr, muladd(ai, ki, sr[j]))
                    si[j] = muladd(-ar, ki, muladd(-ai, kr, si[j]))
                end
            end
            for j in 1:m
                Sre[r, j] = sr[j]
                Sim[r, j] = si[j]
            end
        end
        _factorize_split_in_place!(S)
    end
    F.nonsingular[] = LinearAlgebra.issuccess(S)
    return F
end

function LinearAlgebra.ldiv!(x::AbstractVector{<:Complex}, F::ConstRowSchurLU, b::AbstractVector)
    if F.use_dense[]
        return LinearAlgebra.ldiv!(x, F.dense_lu::SplitLU, b)
    end
    spec = F.spec
    k, m = spec.k, spec.m
    const_rows, nl_rows = spec.const_rows, spec.nl_rows
    p1_cols, p2_cols = spec.p1_cols, spec.p2_cols
    invBr, invBi = spec.invBr, spec.invBi
    Kr, Ki = spec.Kr, spec.Ki
    w1r, w1i = F.w1r, F.w1i
    has_w = false
    @inbounds begin
        for c in 1:k
            br, bi = reim(ComplexF64(b[const_rows[c]]))
            (br == 0.0 && bi == 0.0) && continue
            if !has_w
                @simd ivdep for i in 1:k
                    ur, ui = invBr[i, c], invBi[i, c]
                    w1r[i] = muladd(ur, br, -ui * bi)
                    w1i[i] = muladd(ur, bi, ui * br)
                end
                has_w = true
            else
                @simd ivdep for i in 1:k
                    ur, ui = invBr[i, c], invBi[i, c]
                    w1r[i] = muladd(ur, br, muladd(-ui, bi, w1r[i]))
                    w1i[i] = muladd(ur, bi, muladd(ui, br, w1i[i]))
                end
            end
        end
        S = F.lu
        r11, c11 = spec.j11_row_ptr, spec.j11_col_idx
        vr, vi = F.j11_vr, F.j11_vi
        if USE_LAPACK && S.use_lapack
            rhs = F.rhs_buf
            for r in 1:m
                sr, si = reim(ComplexF64(b[nl_rows[r]]))
                if has_w
                    for p in Int(r11[r]):(Int(r11[r + 1]) - 1)
                        l = Int(c11[p])
                        ar, ai = vr[p], vi[p]
                        yr, yi = w1r[l], w1i[l]
                        sr = muladd(-ar, yr, muladd(ai, yi, sr))
                        si = muladd(-ar, yi, muladd(-ai, yr, si))
                    end
                end
                rhs[r] = ComplexF64(sr, si)
            end
            LinearAlgebra.ldiv!(F.z2_buf, S, rhs)
            if !has_w
                fill!(w1r, 0.0); fill!(w1i, 0.0)
            end
            z2 = F.z2_buf
            for j in 1:m
                zr, zi = reim(z2[j])
                x[p2_cols[j]] = z2[j]
                @simd ivdep for i in 1:k
                    kr, ki = Kr[i, j], Ki[i, j]
                    w1r[i] = muladd(-kr, zr, muladd(ki, zi, w1r[i]))
                    w1i[i] = muladd(-kr, zi, muladd(-ki, zr, w1i[i]))
                end
            end
        else
            xre, xim = S.xre, S.xim
            for r in 1:m
                sr, si = reim(ComplexF64(b[nl_rows[r]]))
                if has_w
                    for p in Int(r11[r]):(Int(r11[r + 1]) - 1)
                        l = Int(c11[p])
                        ar, ai = vr[p], vi[p]
                        yr, yi = w1r[l], w1i[l]
                        sr = muladd(-ar, yr, muladd(ai, yi, sr))
                        si = muladd(-ar, yi, muladd(-ai, yr, si))
                    end
                end
                xre[r] = sr; xim[r] = si
            end
            _ldiv_split_in_place!(S)
            if !has_w
                fill!(w1r, 0.0); fill!(w1i, 0.0)
            end
            for j in 1:m
                zr, zi = xre[j], xim[j]
                x[p2_cols[j]] = ComplexF64(zr, zi)
                @simd ivdep for i in 1:k
                    kr, ki = Kr[i, j], Ki[i, j]
                    w1r[i] = muladd(-kr, zr, muladd(ki, zi, w1r[i]))
                    w1i[i] = muladd(-kr, zi, muladd(-ki, zr, w1i[i]))
                end
            end
        end
        for i in 1:k
            x[p1_cols[i]] = ComplexF64(w1r[i], w1i[i])
        end
    end
    return x
end

# Adjoint solve J^H x = b:
#   S^H x_nl = b₂ - K^H b₁,   x_lin = B⁻ᴴ (b₁ - J₁₁^H x_nl)
function ldiv_adjoint!(x::AbstractVector{<:Complex}, F::ConstRowSchurLU, b::AbstractVector)
    if F.use_dense[]
        return ldiv_adjoint!(x, F.dense_lu::SplitLU, b)
    end
    spec = F.spec
    k, m = spec.k, spec.m
    const_rows, nl_rows = spec.const_rows, spec.nl_rows
    p1_cols, p2_cols = spec.p1_cols, spec.p2_cols
    invBr, invBi = spec.invBr, spec.invBi
    Kr, Ki = spec.Kr, spec.Ki
    w1r, w1i = F.w1r, F.w1i
    rhs, x_nl = F.rhs_buf, F.z2_buf
    @inbounds begin
        for i in 1:k
            w1r[i], w1i[i] = reim(ComplexF64(b[p1_cols[i]]))
        end
        for j in 1:m
            sr, si = reim(ComplexF64(b[p2_cols[j]]))
            for i in 1:k
                kr, ki = Kr[i, j], Ki[i, j]
                br, bi = w1r[i], w1i[i]
                # subtract conj(K[i, j]) * b1[i]
                sr = muladd(-kr, br, muladd(-ki, bi, sr))
                si = muladd(-kr, bi, muladd(ki, br, si))
            end
            rhs[j] = ComplexF64(sr, si)
        end
        ldiv_adjoint!(x_nl, F.lu, rhs)
        r11, c11 = spec.j11_row_ptr, spec.j11_col_idx
        vr, vi = F.j11_vr, F.j11_vi
        for r in 1:m
            xr, xi = reim(x_nl[r])
            x[nl_rows[r]] = ComplexF64(xr, xi)
            for p in Int(r11[r]):(Int(r11[r + 1]) - 1)
                l = Int(c11[p])
                ar, ai = vr[p], vi[p]
                # subtract conj(J11[r, l]) * x_nl[r]
                w1r[l] = muladd(-ar, xr, muladd(-ai, xi, w1r[l]))
                w1i[l] = muladd(-ar, xi, muladd(ai, xr, w1i[l]))
            end
        end
        for c in 1:k
            sr = 0.0; si = 0.0
            for i in 1:k
                ur, ui = invBr[i, c], invBi[i, c]
                tr, ti = w1r[i], w1i[i]
                sr = muladd(ur, tr, muladd(ui, ti, sr))
                si = muladd(ur, ti, muladd(-ui, tr, si))
            end
            x[const_rows[c]] = ComplexF64(sr, si)
        end
    end
    return x
end
