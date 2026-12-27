# Evaluator symbolic-model hook (shared by structural LU and future analyses).
# Unknown wrappers must not infer structural zeros from a numerical Jacobian.
symbolic_system(F) = nothing
symbolic_system(F::InterpretedSystem) = F.system isa ModelKit.System ? F.system : nothing

# Coordinate scaling protocol for wrapped systems `G(y; p) = c .* F(d .* y; p)`.
@inline batch_eval_system(F::ModelKit.InterpretedSystem) = F
@inline batch_eval_system(_) = nothing
@inline batch_scaling(_) = nothing

schur_model(F) = symbolic_system(F)

@inline function _safe_cinv(z::ComplexF64, s2::Float64)
    return if 1.0e-290 < s2 < 1.0e290
        ComplexF64(real(z) / s2, -imag(z) / s2)
    else
        inv(z)
    end
end

# Keep the rounded product in the same position in the scalar and SIMD
# branches of a batch. One exceptional lane can force a scalar retry.
@inline function _schur_multiplier(ar, ai, br, bi, ::Val{FuseReal}) where {FuseReal}
    re = fma(ar, br, -ai * bi)
    im = FuseReal ? fma(ar, bi, ai * br) : fma(ai, br, ar * bi)
    return re, im
end

# Exact 3×2 local block partial-pivoting elimination with hardware FMA, shared by
# `SchurLU` and `BatchSchurLU`.
@inline function _schur_elim32(
        a::Int, b::Int, c::Int,
        ahr_a::Float64, ahi_a::Float64,
        ahr_b::Float64, ahi_b::Float64,
        ahr_c::Float64, ahi_c::Float64,
        akr_a::Float64, aki_a::Float64,
        akr_b::Float64, aki_b::Float64,
        akr_c::Float64, aki_c::Float64,
        ::Val{Batch} = Val(false),
    ) where {Batch}
    sa = muladd(ahr_a, ahr_a, ahi_a * ahi_a)
    sb = muladd(ahr_b, ahr_b, ahi_b * ahi_b)
    sc = muladd(ahr_c, ahr_c, ahi_c * ahi_c)
    if sb > sa
        a, b = b, a
        ahr_a, ahr_b = ahr_b, ahr_a; ahi_a, ahi_b = ahi_b, ahi_a
        akr_a, akr_b = akr_b, akr_a; aki_a, aki_b = aki_b, aki_a
        sa, sb = sb, sa
    end
    if sc > sa
        a, c = c, a
        ahr_a, ahr_c = ahr_c, ahr_a; ahi_a, ahi_c = ahi_c, ahi_a
        akr_a, akr_c = akr_c, akr_a; aki_a, aki_c = aki_c, aki_a
        sa, sc = sc, sa
    end
    if !(0.0 < sa < Inf)
        return (false, a, b, c, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    end
    ip_z = _safe_cinv(ComplexF64(ahr_a, ahi_a), sa)
    ipr, ipi = real(ip_z), imag(ip_z)
    if Batch && !WASM_BUILD
        mr, mi = _schur_multiplier(ahr_b, ahi_b, ipr, ipi, Val(false))
        nr, ni = _schur_multiplier(ahr_c, ahi_c, ipr, ipi, Val(true))
    else
        mr = muladd(ahr_b, ipr, -ahi_b * ipi)
        mi = muladd(ahr_b, ipi, ahi_b * ipr)
        nr = muladd(ahr_c, ipr, -ahi_c * ipi)
        ni = muladd(ahr_c, ipi, ahi_c * ipr)
    end
    qr = muladd(-mr, akr_a, muladd(mi, aki_a, akr_b))
    qi = muladd(-mr, aki_a, muladd(-mi, akr_a, aki_b))
    vr = muladd(-nr, akr_a, muladd(ni, aki_a, akr_c))
    vi = muladd(-nr, aki_a, muladd(-ni, akr_a, aki_c))
    scale = max(
        muladd(akr_a, akr_a, aki_a * aki_a),
        muladd(akr_b, akr_b, aki_b * aki_b),
        muladd(akr_c, akr_c, aki_c * aki_c)
    )
    sq = muladd(qr, qr, qi * qi)
    sv = muladd(vr, vr, vi * vi)
    if sv > sq
        b, c = c, b
        mr, nr = nr, mr; mi, ni = ni, mi
        qr, vr = vr, qr; qi, vi = vi, qi
        sq = sv
    end
    if !(scale * (32eps())^2 < sq < Inf)
        return (false, a, b, c, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    end
    iq_z = _safe_cinv(ComplexF64(qr, qi), sq)
    iqr, iqi = real(iq_z), imag(iq_z)
    if Batch && !WASM_BUILD
        wr, wi = _schur_multiplier(vr, vi, iqr, iqi, Val(true))
    else
        wr = muladd(vr, iqr, -vi * iqi)
        wi = muladd(vr, iqi, vi * iqr)
    end
    return (true, a, b, c, ipr, ipi, mr, mi, nr, ni, akr_a, aki_a, iqr, iqi, wr, wi)
end

# Optimized layout: k disjoint row triples, two local columns in each, k globals.
function schur_layout(F)
    m, n = size(F); m == n && n >= 6 && n % 3 == 0 || return nothing
    sys = schur_model(F); isnothing(sys) && return nothing
    sa = ModelKit.analyze_system(sys)
    length(sa.col_rows) == n && length(sa.row_vars) == n || return nothing
    short = Tuple{Int, Vector{Int}}[]
    for j in 1:n
        r = sa.col_rows[j]
        isempty(r) && return nothing
        length(r) <= 3 && push!(short, (j, r))
    end
    length(short) == 2 * (n ÷ 3) || return nothing
    groups = NTuple{5, Int}[]; used = falses(n)
    for (j, r) in short
        used[first(r)] && continue
        mates = filter(t -> t[1] != j && !isdisjoint(r, t[2]), short)
        length(mates) == 1 || return nothing
        h, s = only(mates); rows = sort(union(r, s))
        length(rows) == 3 && !any(used[rows]) || return nothing
        used[rows] .= true; push!(groups, (rows..., j, h))
    end
    all(used) && length(groups) == n ÷ 3 || return nothing
    length(Set(c for g in groups for c in g[4:5])) == length(short) || return nothing
    return (groups, setdiff(1:n, first.(short)))
end

struct SchurLU
    groups::Vector{NTuple{5, Int}}
    globals::Vector{Int}
    piv::Matrix{Int}
    loc::Matrix{ComplexF64}
    u1r::Matrix{Float64}
    u1i::Matrix{Float64}
    u2r::Matrix{Float64}
    u2i::Matrix{Float64}
    lu::SplitLU
    y1r::Vector{Float64}
    y1i::Vector{Float64}
    y2r::Vector{Float64}
    y2i::Vector{Float64}
    dense::SplitLU
    fallback::Base.RefValue{Bool}
end
function SchurLU(p)
    k = length(p[1])
    return SchurLU(
        p...,
        zeros(Int, 3, k),
        zeros(ComplexF64, 6, k),
        zeros(Float64, k, k), zeros(Float64, k, k),
        zeros(Float64, k, k), zeros(Float64, k, k),
        SplitLU(k),
        zeros(Float64, k), zeros(Float64, k),
        zeros(Float64, k), zeros(Float64, k),
        SplitLU(3k),
        Ref(false),
    )
end
Base.size(F::SchurLU) = (3 * length(F.groups), 3 * length(F.groups))
LinearAlgebra.issuccess(F::SchurLU) = LinearAlgebra.issuccess(F.fallback[] ? F.dense : F.lu)

function factorize!(F::SchurLU, A)
    F.fallback[] = false
    K = length(F.groups)
    u1r, u1i, u2r, u2i = F.u1r, F.u1i, F.u2r, F.u2i
    Sr, Si = F.lu.re, F.lu.im
    globals = F.globals
    @inbounds for i in 1:K
        a0, b0, c0, h, k = F.groups[i]
        ahr_a, ahi_a = reim(ComplexF64(A[a0, h]))
        ahr_b, ahi_b = reim(ComplexF64(A[b0, h]))
        ahr_c, ahi_c = reim(ComplexF64(A[c0, h]))
        akr_a, aki_a = reim(ComplexF64(A[a0, k]))
        akr_b, aki_b = reim(ComplexF64(A[b0, k]))
        akr_c, aki_c = reim(ComplexF64(A[c0, k]))
        ok, a, b, c, ipr, ipi, mr, mi, nr, ni, tr0, ti0, iqr, iqi, wr, wi = _schur_elim32(
            a0, b0, c0,
            ahr_a, ahi_a, ahr_b, ahi_b, ahr_c, ahi_c,
            akr_a, aki_a, akr_b, aki_b, akr_c, aki_c,
        )
        ok || return dense_retry!(F, A)
        F.piv[1, i] = a; F.piv[2, i] = b; F.piv[3, i] = c
        F.loc[1, i] = ComplexF64(ipr, ipi); F.loc[2, i] = ComplexF64(mr, mi)
        F.loc[3, i] = ComplexF64(nr, ni);   F.loc[4, i] = ComplexF64(tr0, ti0)
        F.loc[5, i] = ComplexF64(iqr, iqi); F.loc[6, i] = ComplexF64(wr, wi)
        for j in 1:K
            s = globals[j]
            ar, ai = reim(A[a, s])
            br, bi = reim(A[b, s])
            cr, ci = reim(A[c, s])
            bbr = muladd(-mr, ar, muladd(mi, ai, br))
            bbi = muladd(-mr, ai, muladd(-mi, ar, bi))
            u1r[j, i] = ar; u1i[j, i] = ai
            u2r[j, i] = bbr; u2i[j, i] = bbi
            tr = muladd(-nr, ar, muladd(ni, ai, cr))
            ti = muladd(-nr, ai, muladd(-ni, ar, ci))
            Sr[i, j] = muladd(-wr, bbr, muladd(wi, bbi, tr))
            Si[i, j] = muladd(-wr, bbi, muladd(-wi, bbr, ti))
        end
    end
    _factorize_split_in_place!(F.lu)
    LinearAlgebra.issuccess(F.lu) || return dense_retry!(F, A)
    return F
end

function LinearAlgebra.ldiv!(x, F::SchurLU, b)
    F.fallback[] && return LinearAlgebra.ldiv!(x, F.dense, b)
    groups, globals = F.groups, F.globals
    K = length(groups)
    piv, loc = F.piv, F.loc
    u1r, u1i, u2r, u2i = F.u1r, F.u1i, F.u2r, F.u2i
    y1r, y1i, y2r, y2i = F.y1r, F.y1i, F.y2r, F.y2i
    xr, xi = F.lu.xre, F.lu.xim
    @inbounds for i in 1:K
        ar, ai = reim(b[piv[1, i]])
        br, bi = reim(b[piv[2, i]])
        cr, ci = reim(b[piv[3, i]])
        mr, mi = reim(loc[2, i])
        nr, ni = reim(loc[3, i])
        wr, wi = reim(loc[6, i])
        dr = muladd(-mr, ar, muladd(mi, ai, br))
        di = muladd(-mr, ai, muladd(-mi, ar, bi))
        y1r[i] = ar; y1i[i] = ai
        y2r[i] = dr; y2i[i] = di
        tr = muladd(-nr, ar, muladd(ni, ai, cr))
        ti = muladd(-nr, ai, muladd(-ni, ar, ci))
        xr[i] = muladd(-wr, dr, muladd(wi, di, tr))
        xi[i] = muladd(-wr, di, muladd(-wi, dr, ti))
    end
    _ldiv_split_in_place!(F.lu)
    @inbounds for i in 1:K
        x[globals[i]] = complex(xr[i], xi[i])
        ar, ai = y1r[i], y1i[i]
        dr, di = y2r[i], y2i[i]
        @simd ivdep for j in 1:K
            gr, gi = xr[j], xi[j]
            u1rj, u1ij = u1r[j, i], u1i[j, i]
            u2rj, u2ij = u2r[j, i], u2i[j, i]
            ar = muladd(-u1rj, gr, muladd(u1ij, gi, ar))
            ai = muladd(-u1rj, gi, muladd(-u1ij, gr, ai))
            dr = muladd(-u2rj, gr, muladd(u2ij, gi, dr))
            di = muladd(-u2rj, gi, muladd(-u2ij, gr, di))
        end
        iqr, iqi = reim(loc[5, i])
        vr = muladd(dr, iqr, -di * iqi)
        vi = muladd(dr, iqi, di * iqr)
        x[groups[i][5]] = complex(vr, vi)
        tr, ti = reim(loc[4, i])
        ur = muladd(-tr, vr, muladd(ti, vi, ar))
        ui = muladd(-tr, vi, muladd(-ti, vr, ai))
        ipr, ipi = reim(loc[1, i])
        x[groups[i][4]] = complex(muladd(ur, ipr, -ui * ipi), muladd(ur, ipi, ui * ipr))
    end
    return x
end

# Adjoint solve Aᴴ x = b, exact conjugate transpose of `ldiv!`. Safe when `x === b`.
function ldiv_adjoint!(x::AbstractVector{<:Complex}, F::SchurLU, b::AbstractVector)
    F.fallback[] && return ldiv_adjoint!(x, F.dense, b)
    K = length(F.groups)
    u1r, u1i, u2r, u2i = F.u1r, F.u1i, F.u2r, F.u2i
    y1r, y1i, y2r, y2i = F.y1r, F.y1i, F.y2r, F.y2i
    xr, xi = F.lu.xre, F.lu.xim
    @inbounds for i in 1:K
        h, k = F.groups[i][4], F.groups[i][5]
        α = conj(F.loc[1, i]) * b[h]
        β = conj(F.loc[5, i]) * (b[k] - conj(F.loc[4, i]) * α)
        y1r[i], y1i[i] = reim(α)
        y2r[i], y2i[i] = reim(β)
    end
    @inbounds for j in 1:K
        sr, si = reim(b[F.globals[j]])
        for i in 1:K
            u1rj, u1ij = u1r[j, i], u1i[j, i]
            u2rj, u2ij = u2r[j, i], u2i[j, i]
            αr, αi = y1r[i], y1i[i]
            βr, βi = y2r[i], y2i[i]
            sr = muladd(-u1rj, αr, muladd(-u1ij, αi, sr))
            si = muladd(-u1rj, αi, muladd(u1ij, αr, si))
            sr = muladd(-u2rj, βr, muladd(-u2ij, βi, sr))
            si = muladd(-u2rj, βi, muladd(u2ij, βr, si))
        end
        xr[j] = sr; xi[j] = si
    end
    _ldiv_adjoint_split_in_place!(F.lu)
    @inbounds for i in 1:K
        γ = complex(xr[i], xi[i])
        δ = complex(y2r[i], y2i[i]) - conj(F.loc[6, i]) * γ
        x[F.piv[3, i]] = γ
        x[F.piv[2, i]] = δ
        x[F.piv[1, i]] = complex(y1r[i], y1i[i]) - conj(F.loc[2, i]) * δ - conj(F.loc[3, i]) * γ
    end
    return x
end
