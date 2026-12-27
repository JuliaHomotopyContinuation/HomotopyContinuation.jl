# Generalized structural LU factorizations:
#   - _max_bipartite_matching: shared bipartite matching (used by BandedLU)
#   - BlockSchurLU:            doubly-bordered block-diagonal (DBBD / arrowhead)
#
# Every LU type implements the shared HomotopyContinuation LU contract:
#   size, LinearAlgebra.issuccess, factorize!, LinearAlgebra.ldiv!, ldiv_adjoint!

function _max_bipartite_matching(row_vars::Vector{Vector{Int}}, rows::AbstractVector{Int}, n::Int)
    m = length(rows)
    col_of_row = zeros(Int, m)
    row_of_col = zeros(Int, n)
    vis = falses(n)

    function augment(ri::Int)
        for c in row_vars[rows[ri]]
            vis[c] && continue
            vis[c] = true
            if row_of_col[c] == 0 || augment(row_of_col[c])
                row_of_col[c] = ri
                col_of_row[ri] = c
                return true
            end
        end
        return false
    end

    matched = 0
    for ri in 1:m
        fill!(vis, false)
        augment(ri) && (matched += 1)
    end
    return (matched, col_of_row, row_of_col)
end

####################
##  BlockSchurLU  ##
####################

struct _SchurBlock
    rows::Vector{Int}      # length m
    lcols::Vector{Int}     # length l (l <= m)
    s_offset::Int          # 0-based row offset in the g × g Schur complement
    Lr::Matrix{Float64}    # m × l (diagonal stores 1 / U[k, k])
    Li::Matrix{Float64}    # m × l
    Ur::Matrix{Float64}    # g × m (transposed for contiguous j = 1:g SIMD)
    Ui::Matrix{Float64}    # g × m
    piv::Vector{Int}       # length l
    yr::Vector{Float64}    # length m
    yi::Vector{Float64}    # length m
end

struct BlockSchurSpec
    blocks::Vector{Tuple{Vector{Int}, Vector{Int}}}
    globals::Vector{Int}
    global_rows::Vector{Int}
    cost::Float64
end

struct BlockSchurLU
    n::Int
    blocks::Vector{_SchurBlock}
    global_rows::Vector{Int}
    globals::Vector{Int}
    lu::SplitLU
    dense::SplitLU
    fallback::Base.RefValue{Bool}
end

Base.size(F::BlockSchurLU) = (F.n, F.n)
LinearAlgebra.issuccess(F::BlockSchurLU) =
    LinearAlgebra.issuccess(F.fallback[] ? F.dense : F.lu)

function _detect_block_schur(row_vars::Vector{Vector{Int}}, col_rows::Vector{Vector{Int}}, n::Int)
    n >= 8 || return nothing
    cdeg = length.(col_rows)
    best = nothing
    best_cost = Inf

    for d in sort!(unique(cdeg))
        d >= n && continue
        is_loc = [cdeg[j] <= d for j in 1:n]
        any(is_loc) || continue

        seen_c = falses(n)
        blocks = Tuple{Vector{Int}, Vector{Int}}[]
        row_owner = zeros(Int, n)
        for j in 1:n
            (is_loc[j] && !seen_c[j]) || continue
            lcols = Int[]
            rset = Int[]
            seen_r = falses(n)
            q = [j]
            seen_c[j] = true
            while !isempty(q)
                c = popfirst!(q)
                push!(lcols, c)
                for r in col_rows[c]
                    if !seen_r[r]
                        seen_r[r] = true
                        push!(rset, r)
                        for c2 in row_vars[r]
                            if is_loc[c2] && !seen_c[c2]
                                seen_c[c2] = true
                                push!(q, c2)
                            end
                        end
                    end
                end
            end
            if length(rset) >= length(lcols)
                push!(blocks, (sort!(rset), sort!(lcols)))
                for r in rset
                    row_owner[r] = length(blocks)
                end
            else
                for c in lcols
                    is_loc[c] = false
                end
            end
        end
        isempty(blocks) && continue
        globals = findall(!, is_loc)
        g = length(globals)
        (g == 0 || g >= n - 2) && continue
        global_rows = findall(==(0), row_owner)
        fac_cost = (2.0 / 3.0) * g^3 + 70.0 * length(blocks) + 60.0
        ldiv_cost = 2.0 * g^2 + 30.0 * length(blocks) + 30.0
        for (rs, ls) in blocks
            m, l = length(rs), length(ls)
            for k in 1:l
                fac_cost += 2.0 * (m - k) * (l - k + g)
            end
            ldiv_cost += 2.0 * (l * (m - l) + l^2 + l * g)
        end
        cost = fac_cost + 4.0 * ldiv_cost
        if cost < best_cost
            best_cost = cost
            best = BlockSchurSpec(blocks, globals, global_rows, cost)
        end
    end
    return best
end

function BlockSchurLU(spec, n::Int)
    g = length(spec.globals)
    blocks = Vector{_SchurBlock}(undef, length(spec.blocks))
    s_off = 0
    for (bi, (rs, ls)) in enumerate(spec.blocks)
        m, l = length(rs), length(ls)
        blocks[bi] = _SchurBlock(
            rs, ls, s_off,
            zeros(m, l), zeros(m, l), zeros(g, m), zeros(g, m),
            zeros(Int, l), zeros(m), zeros(m)
        )
        s_off += m - l
    end
    return BlockSchurLU(n, blocks, spec.global_rows, spec.globals, SplitLU(g), SplitLU(n), Ref(false))
end

function factorize!(F::BlockSchurLU, A::AbstractMatrix{<:Complex})
    size(A) == (F.n, F.n) || _la_dimension_error("expected a ", F.n, " × ", F.n, " matrix")
    F.fallback[] = false
    Sr, Si = F.lu.re, F.lu.im
    globals = F.globals
    g = length(globals)
    tol2 = (32 * eps())^2

    @inbounds begin
        for blk in F.blocks
            rows, lcols = blk.rows, blk.lcols
            m, l = length(rows), length(lcols)
            Lr, Li, Ur, Ui, piv = blk.Lr, blk.Li, blk.Ur, blk.Ui, blk.piv
            scales = blk.yr

            for k in 1:l
                ck = lcols[k]
                sc = 0.0
                for i in 1:m
                    ar, ai = reim(A[rows[i], ck])
                    Lr[i, k] = ar; Li[i, k] = ai
                    s2 = ar^2 + ai^2
                    s2 > sc && (sc = s2)
                end
                scales[k] = sc
            end
            for j in 1:g
                cj = globals[j]
                for i in 1:m
                    Ur[j, i], Ui[j, i] = reim(A[rows[i], cj])
                end
            end

            for k in 1:l
                kp = k
                amax = Lr[k, k]^2 + Li[k, k]^2
                for i in (k + 1):m
                    a = Lr[i, k]^2 + Li[i, k]^2
                    kp, amax = ifelse(a > amax, (i, a), (kp, amax))
                end
                (amax > 0.0 && scales[k] * tol2 < amax < Inf) || return dense_retry!(F, A)
                piv[k] = kp
                if kp != k
                    for j in 1:l
                        Lr[k, j], Lr[kp, j] = Lr[kp, j], Lr[k, j]
                        Li[k, j], Li[kp, j] = Li[kp, j], Li[k, j]
                    end
                    @simd ivdep for j in 1:g
                        Ur[j, k], Ur[j, kp] = Ur[j, kp], Ur[j, k]
                        Ui[j, k], Ui[j, kp] = Ui[j, kp], Ui[j, k]
                    end
                end
                ir, ii = Lr[k, k] / amax, -Li[k, k] / amax
                Lr[k, k] = ir; Li[k, k] = ii
                @simd ivdep for i in (k + 1):m
                    r, imv = Lr[i, k], Li[i, k]
                    Lr[i, k] = r * ir - imv * ii
                    Li[i, k] = r * ii + imv * ir
                end
                for j in (k + 1):l
                    br, bi = Lr[k, j], Li[k, j]
                    @simd ivdep for i in (k + 1):m
                        lr, li = Lr[i, k], Li[i, k]
                        Lr[i, j] = muladd(-lr, br, muladd(li, bi, Lr[i, j]))
                        Li[i, j] = muladd(-lr, bi, muladd(-li, br, Li[i, j]))
                    end
                end
                for i in (k + 1):m
                    lr, li = Lr[i, k], Li[i, k]
                    @simd ivdep for j in 1:g
                        br, bi = Ur[j, k], Ui[j, k]
                        Ur[j, i] = muladd(-lr, br, muladd(li, bi, Ur[j, i]))
                        Ui[j, i] = muladd(-lr, bi, muladd(-li, br, Ui[j, i]))
                    end
                end
            end

            s_off = blk.s_offset
            for d in 1:(m - l)
                @simd ivdep for j in 1:g
                    Sr[s_off + d, j] = Ur[j, l + d]
                    Si[s_off + d, j] = Ui[j, l + d]
                end
            end
        end

        grows = F.global_rows
        if !isempty(grows)
            g_off = g - length(grows)
            for j in 1:g
                cj = globals[j]
                for d in eachindex(grows)
                    Sr[g_off + d, j], Si[g_off + d, j] = reim(A[grows[d], cj])
                end
            end
        end
    end

    _factorize_split_in_place!(F.lu)
    LinearAlgebra.issuccess(F.lu) || return dense_retry!(F, A)
    return F
end

function LinearAlgebra.ldiv!(x::AbstractVector{<:Complex}, F::BlockSchurLU, b::AbstractVector)
    length(x) == length(b) == F.n || _la_dimension_error("expected vectors of length ", F.n)
    F.fallback[] && return LinearAlgebra.ldiv!(x, F.dense, b)
    xr, xi = F.lu.xre, F.lu.xim
    globals = F.globals
    g = length(globals)

    @inbounds begin
        for blk in F.blocks
            rows = blk.rows
            m, l = length(rows), length(blk.lcols)
            Lr, Li, piv = blk.Lr, blk.Li, blk.piv
            yr, yi = blk.yr, blk.yi
            for i in 1:m
                yr[i], yi[i] = reim(b[rows[i]])
            end
            for k in 1:l
                p = piv[k]
                if p != k
                    yr[k], yr[p] = yr[p], yr[k]
                    yi[k], yi[p] = yi[p], yi[k]
                end
            end
            for k in 1:l
                br, bi = yr[k], yi[k]
                @simd ivdep for i in (k + 1):m
                    lr, li = Lr[i, k], Li[i, k]
                    yr[i] = muladd(-lr, br, muladd(li, bi, yr[i]))
                    yi[i] = muladd(-lr, bi, muladd(-li, br, yi[i]))
                end
            end
            s_off = blk.s_offset
            for d in 1:(m - l)
                xr[s_off + d] = yr[l + d]
                xi[s_off + d] = yi[l + d]
            end
        end
        grows = F.global_rows
        if !isempty(grows)
            g_off = g - length(grows)
            for d in eachindex(grows)
                xr[g_off + d], xi[g_off + d] = reim(b[grows[d]])
            end
        end

        _ldiv_split_in_place!(F.lu)

        for j in 1:g
            x[globals[j]] = complex(xr[j], xi[j])
        end
        for blk in F.blocks
            lcols = blk.lcols
            l = length(lcols)
            Lr, Li, Ur, Ui = blk.Lr, blk.Li, blk.Ur, blk.Ui
            yr, yi = blk.yr, blk.yi
            for i in 1:l
                sr, si = yr[i], yi[i]
                @simd for j in 1:g
                    gr, gi = xr[j], xi[j]
                    ur, ui = Ur[j, i], Ui[j, i]
                    sr = muladd(-ur, gr, muladd(ui, gi, sr))
                    si = muladd(-ur, gi, muladd(-ui, gr, si))
                end
                yr[i] = sr; yi[i] = si
            end
            for k in l:-1:1
                ir, ii = Lr[k, k], Li[k, k]
                rk, ik = yr[k], yi[k]
                zr = rk * ir - ik * ii
                zi = rk * ii + ik * ir
                yr[k], yi[k] = zr, zi
                @simd ivdep for i in 1:(k - 1)
                    ur, ui = Lr[i, k], Li[i, k]
                    yr[i] = muladd(-ur, zr, muladd(ui, zi, yr[i]))
                    yi[i] = muladd(-ur, zi, muladd(-ui, zr, yi[i]))
                end
            end
            for k in 1:l
                x[lcols[k]] = complex(yr[k], yi[k])
            end
        end
    end
    return x
end

function ldiv_adjoint!(x::AbstractVector{<:Complex}, F::BlockSchurLU, b::AbstractVector)
    length(x) == length(b) == F.n || _la_dimension_error("expected vectors of length ", F.n)
    F.fallback[] && return ldiv_adjoint!(x, F.dense, b)
    xr, xi = F.lu.xre, F.lu.xim
    globals = F.globals
    g = length(globals)

    @inbounds begin
        for j in 1:g
            xr[j], xi[j] = reim(b[globals[j]])
        end
        for blk in F.blocks
            lcols = blk.lcols
            l = length(lcols)
            Lr, Li, Ur, Ui = blk.Lr, blk.Li, blk.Ur, blk.Ui
            yr, yi = blk.yr, blk.yi
            for k in 1:l
                yr[k], yi[k] = reim(b[lcols[k]])
            end
            for k in 1:l
                sr, si = yr[k], yi[k]
                for i in 1:(k - 1)
                    ur, ui = Lr[i, k], Li[i, k]
                    sr = muladd(-ur, yr[i], muladd(-ui, yi[i], sr))
                    si = muladd(-ur, yi[i], muladd(ui, yr[i], si))
                end
                ir, ii = Lr[k, k], Li[k, k]
                yr[k] = sr * ir + si * ii
                yi[k] = si * ir - sr * ii
            end
            for i in 1:l
                yir, yii = yr[i], yi[i]
                @simd ivdep for j in 1:g
                    ur, ui = Ur[j, i], Ui[j, i]
                    xr[j] = muladd(-ur, yir, muladd(-ui, yii, xr[j]))
                    xi[j] = muladd(-ur, yii, muladd(ui, yir, xi[j]))
                end
            end
        end

        _ldiv_adjoint_split_in_place!(F.lu)

        for blk in F.blocks
            rows = blk.rows
            m, l = length(rows), length(blk.lcols)
            Lr, Li, piv = blk.Lr, blk.Li, blk.piv
            yr, yi = blk.yr, blk.yi
            s_off = blk.s_offset
            for d in 1:(m - l)
                yr[l + d] = xr[s_off + d]
                yi[l + d] = xi[s_off + d]
            end
            for k in l:-1:1
                sr, si = yr[k], yi[k]
                for i in (k + 1):m
                    lr, li = Lr[i, k], Li[i, k]
                    sr = muladd(-lr, yr[i], muladd(-li, yi[i], sr))
                    si = muladd(-lr, yi[i], muladd(li, yr[i], si))
                end
                yr[k] = sr; yi[k] = si
            end
            for k in l:-1:1
                p = piv[k]
                if p != k
                    yr[k], yr[p] = yr[p], yr[k]
                    yi[k], yi[p] = yi[p], yi[k]
                end
            end
            for i in 1:m
                x[rows[i]] = complex(yr[i], yi[i])
            end
        end
        grows = F.global_rows
        if !isempty(grows)
            g_off = g - length(grows)
            for d in eachindex(grows)
                x[grows[d]] = complex(xr[g_off + d], xi[g_off + d])
            end
        end
    end
    return x
end
