# W-wide cross-path SIMD Doubly-Bordered Block-Diagonal (DBBD) LU (`BatchBlockSchurLU{W}`).
# Mirrors `BlockSchurLU` (`src/la/block_lu.jl`) in `ComplexVec{W}` arithmetic with:
# - Zero-swap `inv_perm` cache-line scatter directly from `jac.tape` (`BlockSchurTapePlan`)
#   or `A` into a 4-column L1-resident mini-buffer `buf4` (`m × 4` = 6 KB, avoiding store-to-load
#   forwarding stalls while keeping `blk.U` compact at `(l, g)` = half the memory).
# - Zero-spill column-outer 2-lane NEON elimination keeping `u[1:l]` in registers and
#   writing `blk.U[:, j]` and `Sr[s_off+1:s_off+m-l, j]` contiguously.
# - Single-pass sequential 2-lane NEON `batch_ldiv!` for `L` forward/back and `(l, g)` `U` back.

struct _BatchSchurBlock{W}
    rows::Vector{Int}           # length m
    lcols::Vector{Int}          # length l (l <= m)
    s_offset::Int               # 0-based row offset in g × g Schur complement
    L::Matrix{ComplexVec{W}}    # m × l (diagonal stores 1 / U[k, k])
    U::Matrix{ComplexVec{W}}    # l × g (column-major: U[1:l, j] contiguous per global col j)
    piv::Matrix{Int}            # W × l
    perm::Matrix{Int}           # W × m (perm[w, i] = original row placed at i)
    inv_perm::Matrix{Int}       # W × m (inv_perm[w, r] = destination row of original row r)
    same_perm::Base.RefValue{Bool}
    scales::Matrix{Float64}     # W × l
    y::Vector{ComplexVec{W}}    # length m (ldiv scratch)
    buf4::Matrix{ComplexVec{W}} # m × 4 L1 mini-buffer for zero-swap permuted column gather
end

struct BatchBlockSchurLU{W}
    n::Int
    blocks::Vector{_BatchSchurBlock{W}}
    global_rows::Vector{Int}
    globals::Vector{Int}
    lu::BatchSplitLU{W}         # g × g Schur complement
    dense_lus::Vector{SplitLU}  # W per-lane n × n fallback LUs
    dense_A::Matrix{ComplexF64}
    dense_b::Vector{ComplexF64}
    dense_x::Vector{ComplexF64}
    fallback::Vector{Bool}      # length W
    nonsingular::Vector{Bool}   # length W
end

function BatchBlockSchurLU{W}(spec, n::Int) where {W}
    g = length(spec.globals)
    z = zero(ComplexVec{W})
    blocks = Vector{_BatchSchurBlock{W}}(undef, length(spec.blocks))
    s_off = 0
    for (bi, (rs, ls)) in enumerate(spec.blocks)
        m, l = length(rs), length(ls)
        blocks[bi] = _BatchSchurBlock{W}(
            rs, ls, s_off,
            fill(z, m, l), fill(z, l, g),
            zeros(Int, W, l), zeros(Int, W, m), zeros(Int, W, m), Ref(true),
            zeros(Float64, W, l),
            fill(z, m), fill(z, m, 4),
        )
        s_off += m - l
    end
    return BatchBlockSchurLU{W}(
        n, blocks, spec.global_rows, spec.globals,
        BatchSplitLU{W}(g),
        [SplitLU(n) for _ in 1:W],
        zeros(ComplexF64, n, n), zeros(ComplexF64, n), zeros(ComplexF64, n),
        fill(false, W), fill(false, W),
    )
end

struct _BlockSchurTapeBlock
    L_slots::Matrix{Int32}      # m × l (0 mapped to zero_slot)
    U_slots_t::Matrix{Int32}    # m × g (contiguous per global col j; 0 mapped to zero_slot)
end

struct BlockSchurTapePlan
    blocks::Vector{_BlockSchurTapeBlock}
    grows_slots::Matrix{Int32}  # length(global_rows) × g (0 mapped to zero_slot)
    zero_slot::Int32            # dedicated trailing zero slot in jac.tape
end

function BlockSchurTapePlan(
        spec, n::Int, seq::ModelKit.InstructionSequence,
        zero_slot::Int = seq.tape_space_needed + 1
    )
    z32 = Int32(zero_slot)
    slots = zeros(Int32, n, n)
    @inbounds for (r, c, k) in seq.U_rc_assignments
        slots[r, c] = k
    end
    globals = spec.globals
    g = length(globals)
    tblocks = Vector{_BlockSchurTapeBlock}(undef, length(spec.blocks))
    @inbounds for (bi, (rs, ls)) in enumerate(spec.blocks)
        m, l = length(rs), length(ls)
        Ls = Matrix{Int32}(undef, m, l)
        for k in 1:l, i in 1:m
            s = slots[rs[i], ls[k]]
            Ls[i, k] = s == 0 ? z32 : s
        end
        Us_t = Matrix{Int32}(undef, m, g)
        for j in 1:g
            cj = globals[j]
            for i in 1:m
                s = slots[rs[i], cj]
                Us_t[i, j] = s == 0 ? z32 : s
            end
        end
        tblocks[bi] = _BlockSchurTapeBlock(Ls, Us_t)
    end
    grows = spec.global_rows
    ng = length(grows)
    gs = Matrix{Int32}(undef, ng, g)
    @inbounds for j in 1:g, d in 1:ng
        s = slots[grows[d], globals[j]]
        gs[d, j] = s == 0 ? z32 : s
    end
    return BlockSchurTapePlan(tblocks, gs, z32)
end

@inline function _swap_L_rows!(rawL, kp::NTuple{W, Int}, k::Int, l::Int) where {W}
    any_m = false
    @inbounds for w in 1:W
        any_m |= (kp[w] != k)
    end
    any_m || return nothing
    @inbounds for j in 1:l
        for w in 1:W
            p = kp[w]
            if p != k
                wi = W + w
                rawL[w, k, j], rawL[w, p, j] = rawL[w, p, j], rawL[w, k, j]
                rawL[wi, k, j], rawL[wi, p, j] = rawL[wi, p, j], rawL[wi, k, j]
            end
        end
    end
    return nothing
end

@inline function _compute_block_perm!(blk::_BatchSchurBlock{W}) where {W}
    m, l = length(blk.rows), length(blk.lcols)
    piv, perm, inv_perm = blk.piv, blk.perm, blk.inv_perm
    @inbounds begin
        for i in 1:m, w in 1:W
            perm[w, i] = i
        end
        for k in 1:l
            for w in 1:W
                p = piv[w, k]
                if p != k
                    perm[w, k], perm[w, p] = perm[w, p], perm[w, k]
                end
            end
        end
        same = true
        for i in 1:m
            p1 = perm[1, i]
            inv_perm[1, p1] = i
            for w in 2:W
                pw = perm[w, i]
                inv_perm[w, pw] = i
                same &= (pw == p1)
            end
        end
        blk.same_perm[] = same
    end
    return nothing
end

# ---------------------------------------------------------------------------
# Zero-swap `inv_perm` cache-line scatter into L1 mini-buffer `buf4` (m × ncols)
# Touches each 128-byte `tape[s]` cache line ONCE across all 8 lanes (branchless!).
# ---------------------------------------------------------------------------

@inline function _scatter_cols_tape!(
        buf::Matrix{ComplexVec{W}},
        tape::Vector{ComplexVec{W}},
        Us_t::Matrix{Int32},
        perm::Matrix{Int},
        inv_perm::Matrix{Int},
        same_perm::Bool,
        j0::Int, ncols::Int, m::Int,
    ) where {W}
    if same_perm
        @inbounds for c in 1:ncols
            j = j0 + c - 1
            for i in 1:m
                buf[i, c] = tape[Int(Us_t[perm[1, i], j])]
            end
        end
        return nothing
    end
    if W == 8 && !WASM_BUILD
        GC.@preserve buf tape begin
            pB = Ptr{Float64}(pointer(buf))
            pT = Ptr{Float64}(pointer(tape))
            m_bytes = m << 7
            @inbounds for c in 1:ncols
                j = j0 + c - 1
                pBc = pB + (c - 1) * m_bytes
                for r in 1:m
                    pt = pT + (Int(Us_t[r, j]) - 1) << 7
                    r1 = unsafe_load(pt, 1);  i1 = unsafe_load(pt, 9)
                    r2 = unsafe_load(pt, 2);  i2 = unsafe_load(pt, 10)
                    r3 = unsafe_load(pt, 3);  i3 = unsafe_load(pt, 11)
                    r4 = unsafe_load(pt, 4);  i4 = unsafe_load(pt, 12)
                    r5 = unsafe_load(pt, 5);  i5 = unsafe_load(pt, 13)
                    r6 = unsafe_load(pt, 6);  i6 = unsafe_load(pt, 14)
                    r7 = unsafe_load(pt, 7);  i7 = unsafe_load(pt, 15)
                    r8 = unsafe_load(pt, 8);  i8 = unsafe_load(pt, 16)
                    d1 = pBc + (inv_perm[1, r] - 1) << 7; unsafe_store!(d1, r1, 1); unsafe_store!(d1, i1, 9)
                    d2 = pBc + (inv_perm[2, r] - 1) << 7; unsafe_store!(d2, r2, 2); unsafe_store!(d2, i2, 10)
                    d3 = pBc + (inv_perm[3, r] - 1) << 7; unsafe_store!(d3, r3, 3); unsafe_store!(d3, i3, 11)
                    d4 = pBc + (inv_perm[4, r] - 1) << 7; unsafe_store!(d4, r4, 4); unsafe_store!(d4, i4, 12)
                    d5 = pBc + (inv_perm[5, r] - 1) << 7; unsafe_store!(d5, r5, 5); unsafe_store!(d5, i5, 13)
                    d6 = pBc + (inv_perm[6, r] - 1) << 7; unsafe_store!(d6, r6, 6); unsafe_store!(d6, i6, 14)
                    d7 = pBc + (inv_perm[7, r] - 1) << 7; unsafe_store!(d7, r7, 7); unsafe_store!(d7, i7, 15)
                    d8 = pBc + (inv_perm[8, r] - 1) << 7; unsafe_store!(d8, r8, 8); unsafe_store!(d8, i8, 16)
                end
            end
        end
        return nothing
    end
    rawB = reinterpret(reshape, Float64, buf)
    rawT = reinterpret(reshape, Float64, tape)
    @inbounds for c in 1:ncols
        j = j0 + c - 1
        for i in 1:m, w in 1:W
            s = Int(Us_t[perm[w, i], j])
            wi = W + w
            rawB[w, i, c] = rawT[w, s]
            rawB[wi, i, c] = rawT[wi, s]
        end
    end
    return nothing
end

@inline function _scatter_cols_mat!(
        buf::Matrix{ComplexVec{W}},
        A::Matrix{ComplexVec{W}},
        rows::Vector{Int},
        globals::Vector{Int},
        perm::Matrix{Int},
        inv_perm::Matrix{Int},
        same_perm::Bool,
        j0::Int, ncols::Int, m::Int,
    ) where {W}
    if same_perm
        @inbounds for c in 1:ncols
            cj = globals[j0 + c - 1]
            for i in 1:m
                buf[i, c] = A[rows[perm[1, i]], cj]
            end
        end
        return nothing
    end
    if W == 8 && !WASM_BUILD
        GC.@preserve buf A begin
            pB = Ptr{Float64}(pointer(buf))
            pA = Ptr{Float64}(pointer(A))
            m_bytes = m << 7
            a_col_bytes = size(A, 1) << 7
            @inbounds for c in 1:ncols
                pAj = pA + (globals[j0 + c - 1] - 1) * a_col_bytes
                pBc = pB + (c - 1) * m_bytes
                for r in 1:m
                    pt = pAj + (rows[r] - 1) << 7
                    r1 = unsafe_load(pt, 1);  i1 = unsafe_load(pt, 9)
                    r2 = unsafe_load(pt, 2);  i2 = unsafe_load(pt, 10)
                    r3 = unsafe_load(pt, 3);  i3 = unsafe_load(pt, 11)
                    r4 = unsafe_load(pt, 4);  i4 = unsafe_load(pt, 12)
                    r5 = unsafe_load(pt, 5);  i5 = unsafe_load(pt, 13)
                    r6 = unsafe_load(pt, 6);  i6 = unsafe_load(pt, 14)
                    r7 = unsafe_load(pt, 7);  i7 = unsafe_load(pt, 15)
                    r8 = unsafe_load(pt, 8);  i8 = unsafe_load(pt, 16)
                    d1 = pBc + (inv_perm[1, r] - 1) << 7; unsafe_store!(d1, r1, 1); unsafe_store!(d1, i1, 9)
                    d2 = pBc + (inv_perm[2, r] - 1) << 7; unsafe_store!(d2, r2, 2); unsafe_store!(d2, i2, 10)
                    d3 = pBc + (inv_perm[3, r] - 1) << 7; unsafe_store!(d3, r3, 3); unsafe_store!(d3, i3, 11)
                    d4 = pBc + (inv_perm[4, r] - 1) << 7; unsafe_store!(d4, r4, 4); unsafe_store!(d4, i4, 12)
                    d5 = pBc + (inv_perm[5, r] - 1) << 7; unsafe_store!(d5, r5, 5); unsafe_store!(d5, i5, 13)
                    d6 = pBc + (inv_perm[6, r] - 1) << 7; unsafe_store!(d6, r6, 6); unsafe_store!(d6, i6, 14)
                    d7 = pBc + (inv_perm[7, r] - 1) << 7; unsafe_store!(d7, r7, 7); unsafe_store!(d7, i7, 15)
                    d8 = pBc + (inv_perm[8, r] - 1) << 7; unsafe_store!(d8, r8, 8); unsafe_store!(d8, i8, 16)
                end
            end
        end
        return nothing
    end
    rawB = reinterpret(reshape, Float64, buf)
    rawA = reinterpret(reshape, Float64, A)
    @inbounds for c in 1:ncols
        cj = globals[j0 + c - 1]
        for i in 1:m, w in 1:W
            r = rows[perm[w, i]]
            wi = W + w
            rawB[w, i, c] = rawA[w, r, cj]
            rawB[wi, i, c] = rawA[wi, r, cj]
        end
    end
    return nothing
end

@inline function _scatter_vec_perm!(
        y::Vector{ComplexVec{W}},
        B::Vector{ComplexVec{W}},
        rows::Vector{Int},
        perm::Matrix{Int},
        inv_perm::Matrix{Int},
        same_perm::Bool,
        m::Int,
    ) where {W}
    if same_perm
        @inbounds for i in 1:m
            y[i] = B[rows[perm[1, i]]]
        end
        return nothing
    end
    if W == 8 && !WASM_BUILD
        GC.@preserve y B begin
            pY = Ptr{Float64}(pointer(y))
            pB = Ptr{Float64}(pointer(B))
            @inbounds for r in 1:m
                pt = pB + (rows[r] - 1) << 7
                r1 = unsafe_load(pt, 1);  i1 = unsafe_load(pt, 9)
                r2 = unsafe_load(pt, 2);  i2 = unsafe_load(pt, 10)
                r3 = unsafe_load(pt, 3);  i3 = unsafe_load(pt, 11)
                r4 = unsafe_load(pt, 4);  i4 = unsafe_load(pt, 12)
                r5 = unsafe_load(pt, 5);  i5 = unsafe_load(pt, 13)
                r6 = unsafe_load(pt, 6);  i6 = unsafe_load(pt, 14)
                r7 = unsafe_load(pt, 7);  i7 = unsafe_load(pt, 15)
                r8 = unsafe_load(pt, 8);  i8 = unsafe_load(pt, 16)
                d1 = pY + (inv_perm[1, r] - 1) << 7; unsafe_store!(d1, r1, 1); unsafe_store!(d1, i1, 9)
                d2 = pY + (inv_perm[2, r] - 1) << 7; unsafe_store!(d2, r2, 2); unsafe_store!(d2, i2, 10)
                d3 = pY + (inv_perm[3, r] - 1) << 7; unsafe_store!(d3, r3, 3); unsafe_store!(d3, i3, 11)
                d4 = pY + (inv_perm[4, r] - 1) << 7; unsafe_store!(d4, r4, 4); unsafe_store!(d4, i4, 12)
                d5 = pY + (inv_perm[5, r] - 1) << 7; unsafe_store!(d5, r5, 5); unsafe_store!(d5, i5, 13)
                d6 = pY + (inv_perm[6, r] - 1) << 7; unsafe_store!(d6, r6, 6); unsafe_store!(d6, i6, 14)
                d7 = pY + (inv_perm[7, r] - 1) << 7; unsafe_store!(d7, r7, 7); unsafe_store!(d7, i7, 15)
                d8 = pY + (inv_perm[8, r] - 1) << 7; unsafe_store!(d8, r8, 8); unsafe_store!(d8, i8, 16)
            end
        end
        return nothing
    end
    rawY = reinterpret(reshape, Float64, y)
    rawB = reinterpret(reshape, Float64, B)
    @inbounds for i in 1:m, w in 1:W
        r = rows[perm[w, i]]
        wi = W + w
        rawY[w, i] = rawB[w, r]
        rawY[wi, i] = rawB[wi, r]
    end
    return nothing
end

# ---------------------------------------------------------------------------
# Zero-spill multi-column 2-lane NEON elimination kernels (W == 8, !WASM_BUILD)
# Operates on `ncols` columns in L1-resident `pBuf` (m × ncols), stepping `pl`
# by `+l_col_bytes` so GPR pressure stays low (0 inner-loop spills!).
# ---------------------------------------------------------------------------

@noinline function _elim_cols_6!(
        pU::Ptr{Float64}, pSr::Ptr{Float64}, sr_col_bytes::Int,
        pBuf::Ptr{Float64}, pL::Ptr{Float64},
        m::Int, l_col_bytes::Int, ncols::Int,
    )
    m_bytes = m << 7
    for h in 0:3
        hoff = h << 4
        pLh = pL + hoff
        pb = pBuf + hoff
        pu = pU + hoff
        ps = pSr + hoff
        for _ in 1:ncols
            u0r, u0i = _load_c2(pb)

            u1r, u1i = _load_c2(pb + 128)
            pl = pLh + 128
            lr, li = _load_c2(pl); u1r, u1i = _fnmadd2(lr, li, u0r, u0i, u1r, u1i)

            u2r, u2i = _load_c2(pb + 256)
            pl = pLh + 256
            lr, li = _load_c2(pl); u2r, u2i = _fnmadd2(lr, li, u0r, u0i, u2r, u2i); pl += l_col_bytes
            lr, li = _load_c2(pl); u2r, u2i = _fnmadd2(lr, li, u1r, u1i, u2r, u2i)

            u3r, u3i = _load_c2(pb + 384)
            pl = pLh + 384
            lr, li = _load_c2(pl); u3r, u3i = _fnmadd2(lr, li, u0r, u0i, u3r, u3i); pl += l_col_bytes
            lr, li = _load_c2(pl); u3r, u3i = _fnmadd2(lr, li, u1r, u1i, u3r, u3i); pl += l_col_bytes
            lr, li = _load_c2(pl); u3r, u3i = _fnmadd2(lr, li, u2r, u2i, u3r, u3i)

            u4r, u4i = _load_c2(pb + 512)
            pl = pLh + 512
            lr, li = _load_c2(pl); u4r, u4i = _fnmadd2(lr, li, u0r, u0i, u4r, u4i); pl += l_col_bytes
            lr, li = _load_c2(pl); u4r, u4i = _fnmadd2(lr, li, u1r, u1i, u4r, u4i); pl += l_col_bytes
            lr, li = _load_c2(pl); u4r, u4i = _fnmadd2(lr, li, u2r, u2i, u4r, u4i); pl += l_col_bytes
            lr, li = _load_c2(pl); u4r, u4i = _fnmadd2(lr, li, u3r, u3i, u4r, u4i)

            u5r, u5i = _load_c2(pb + 640)
            pl = pLh + 640
            lr, li = _load_c2(pl); u5r, u5i = _fnmadd2(lr, li, u0r, u0i, u5r, u5i); pl += l_col_bytes
            lr, li = _load_c2(pl); u5r, u5i = _fnmadd2(lr, li, u1r, u1i, u5r, u5i); pl += l_col_bytes
            lr, li = _load_c2(pl); u5r, u5i = _fnmadd2(lr, li, u2r, u2i, u5r, u5i); pl += l_col_bytes
            lr, li = _load_c2(pl); u5r, u5i = _fnmadd2(lr, li, u3r, u3i, u5r, u5i); pl += l_col_bytes
            lr, li = _load_c2(pl); u5r, u5i = _fnmadd2(lr, li, u4r, u4i, u5r, u5i)

            _store_c2(pu, u0r, u0i); _store_c2(pu + 128, u1r, u1i)
            _store_c2(pu + 256, u2r, u2i); _store_c2(pu + 384, u3r, u3i)
            _store_c2(pu + 512, u4r, u4i); _store_c2(pu + 640, u5r, u5i)

            i = 7
            pc = pb + 768
            pl_row = pLh + 768
            psr = ps
            while i + 2 <= m
                s0r, s0i = _load_c2(pc)
                s1r, s1i = _load_c2(pc + 128)
                s2r, s2i = _load_c2(pc + 256)
                pl = pl_row
                lr, li = _load_c2(pl);       s0r, s0i = _fnmadd2(lr, li, u0r, u0i, s0r, s0i)
                lr, li = _load_c2(pl + 128); s1r, s1i = _fnmadd2(lr, li, u0r, u0i, s1r, s1i)
                lr, li = _load_c2(pl + 256); s2r, s2i = _fnmadd2(lr, li, u0r, u0i, s2r, s2i); pl += l_col_bytes
                lr, li = _load_c2(pl);       s0r, s0i = _fnmadd2(lr, li, u1r, u1i, s0r, s0i)
                lr, li = _load_c2(pl + 128); s1r, s1i = _fnmadd2(lr, li, u1r, u1i, s1r, s1i)
                lr, li = _load_c2(pl + 256); s2r, s2i = _fnmadd2(lr, li, u1r, u1i, s2r, s2i); pl += l_col_bytes
                lr, li = _load_c2(pl);       s0r, s0i = _fnmadd2(lr, li, u2r, u2i, s0r, s0i)
                lr, li = _load_c2(pl + 128); s1r, s1i = _fnmadd2(lr, li, u2r, u2i, s1r, s1i)
                lr, li = _load_c2(pl + 256); s2r, s2i = _fnmadd2(lr, li, u2r, u2i, s2r, s2i); pl += l_col_bytes
                lr, li = _load_c2(pl);       s0r, s0i = _fnmadd2(lr, li, u3r, u3i, s0r, s0i)
                lr, li = _load_c2(pl + 128); s1r, s1i = _fnmadd2(lr, li, u3r, u3i, s1r, s1i)
                lr, li = _load_c2(pl + 256); s2r, s2i = _fnmadd2(lr, li, u3r, u3i, s2r, s2i); pl += l_col_bytes
                lr, li = _load_c2(pl);       s0r, s0i = _fnmadd2(lr, li, u4r, u4i, s0r, s0i)
                lr, li = _load_c2(pl + 128); s1r, s1i = _fnmadd2(lr, li, u4r, u4i, s1r, s1i)
                lr, li = _load_c2(pl + 256); s2r, s2i = _fnmadd2(lr, li, u4r, u4i, s2r, s2i); pl += l_col_bytes
                lr, li = _load_c2(pl);       s0r, s0i = _fnmadd2(lr, li, u5r, u5i, s0r, s0i)
                lr, li = _load_c2(pl + 128); s1r, s1i = _fnmadd2(lr, li, u5r, u5i, s1r, s1i)
                lr, li = _load_c2(pl + 256); s2r, s2i = _fnmadd2(lr, li, u5r, u5i, s2r, s2i)
                _store_c2(psr, s0r, s0i)
                _store_c2(psr + 128, s1r, s1i)
                _store_c2(psr + 256, s2r, s2i)
                pc += 384; pl_row += 384; psr += 384
                i += 3
            end
            while i <= m
                s0r, s0i = _load_c2(pc)
                pl = pl_row
                lr, li = _load_c2(pl); s0r, s0i = _fnmadd2(lr, li, u0r, u0i, s0r, s0i); pl += l_col_bytes
                lr, li = _load_c2(pl); s0r, s0i = _fnmadd2(lr, li, u1r, u1i, s0r, s0i); pl += l_col_bytes
                lr, li = _load_c2(pl); s0r, s0i = _fnmadd2(lr, li, u2r, u2i, s0r, s0i); pl += l_col_bytes
                lr, li = _load_c2(pl); s0r, s0i = _fnmadd2(lr, li, u3r, u3i, s0r, s0i); pl += l_col_bytes
                lr, li = _load_c2(pl); s0r, s0i = _fnmadd2(lr, li, u4r, u4i, s0r, s0i); pl += l_col_bytes
                lr, li = _load_c2(pl); s0r, s0i = _fnmadd2(lr, li, u5r, u5i, s0r, s0i)
                _store_c2(psr, s0r, s0i)
                pc += 128; pl_row += 128; psr += 128
                i += 1
            end
            pb += m_bytes
            pu += 768
            ps += sr_col_bytes
        end
    end
    return nothing
end

@noinline function _elim_cols_5!(
        pU::Ptr{Float64}, pSr::Ptr{Float64}, sr_col_bytes::Int,
        pBuf::Ptr{Float64}, pL::Ptr{Float64},
        m::Int, l_col_bytes::Int, ncols::Int,
    )
    m_bytes = m << 7
    for h in 0:3
        hoff = h << 4
        pLh = pL + hoff
        pb = pBuf + hoff
        pu = pU + hoff
        ps = pSr + hoff
        for _ in 1:ncols
            u0r, u0i = _load_c2(pb)

            u1r, u1i = _load_c2(pb + 128)
            pl = pLh + 128
            lr, li = _load_c2(pl); u1r, u1i = _fnmadd2(lr, li, u0r, u0i, u1r, u1i)

            u2r, u2i = _load_c2(pb + 256)
            pl = pLh + 256
            lr, li = _load_c2(pl); u2r, u2i = _fnmadd2(lr, li, u0r, u0i, u2r, u2i); pl += l_col_bytes
            lr, li = _load_c2(pl); u2r, u2i = _fnmadd2(lr, li, u1r, u1i, u2r, u2i)

            u3r, u3i = _load_c2(pb + 384)
            pl = pLh + 384
            lr, li = _load_c2(pl); u3r, u3i = _fnmadd2(lr, li, u0r, u0i, u3r, u3i); pl += l_col_bytes
            lr, li = _load_c2(pl); u3r, u3i = _fnmadd2(lr, li, u1r, u1i, u3r, u3i); pl += l_col_bytes
            lr, li = _load_c2(pl); u3r, u3i = _fnmadd2(lr, li, u2r, u2i, u3r, u3i)

            u4r, u4i = _load_c2(pb + 512)
            pl = pLh + 512
            lr, li = _load_c2(pl); u4r, u4i = _fnmadd2(lr, li, u0r, u0i, u4r, u4i); pl += l_col_bytes
            lr, li = _load_c2(pl); u4r, u4i = _fnmadd2(lr, li, u1r, u1i, u4r, u4i); pl += l_col_bytes
            lr, li = _load_c2(pl); u4r, u4i = _fnmadd2(lr, li, u2r, u2i, u4r, u4i); pl += l_col_bytes
            lr, li = _load_c2(pl); u4r, u4i = _fnmadd2(lr, li, u3r, u3i, u4r, u4i)

            _store_c2(pu, u0r, u0i); _store_c2(pu + 128, u1r, u1i)
            _store_c2(pu + 256, u2r, u2i); _store_c2(pu + 384, u3r, u3i)
            _store_c2(pu + 512, u4r, u4i)

            i = 6
            pc = pb + 640
            pl_row = pLh + 640
            psr = ps
            while i + 2 <= m
                s0r, s0i = _load_c2(pc)
                s1r, s1i = _load_c2(pc + 128)
                s2r, s2i = _load_c2(pc + 256)
                pl = pl_row
                lr, li = _load_c2(pl);       s0r, s0i = _fnmadd2(lr, li, u0r, u0i, s0r, s0i)
                lr, li = _load_c2(pl + 128); s1r, s1i = _fnmadd2(lr, li, u0r, u0i, s1r, s1i)
                lr, li = _load_c2(pl + 256); s2r, s2i = _fnmadd2(lr, li, u0r, u0i, s2r, s2i); pl += l_col_bytes
                lr, li = _load_c2(pl);       s0r, s0i = _fnmadd2(lr, li, u1r, u1i, s0r, s0i)
                lr, li = _load_c2(pl + 128); s1r, s1i = _fnmadd2(lr, li, u1r, u1i, s1r, s1i)
                lr, li = _load_c2(pl + 256); s2r, s2i = _fnmadd2(lr, li, u1r, u1i, s2r, s2i); pl += l_col_bytes
                lr, li = _load_c2(pl);       s0r, s0i = _fnmadd2(lr, li, u2r, u2i, s0r, s0i)
                lr, li = _load_c2(pl + 128); s1r, s1i = _fnmadd2(lr, li, u2r, u2i, s1r, s1i)
                lr, li = _load_c2(pl + 256); s2r, s2i = _fnmadd2(lr, li, u2r, u2i, s2r, s2i); pl += l_col_bytes
                lr, li = _load_c2(pl);       s0r, s0i = _fnmadd2(lr, li, u3r, u3i, s0r, s0i)
                lr, li = _load_c2(pl + 128); s1r, s1i = _fnmadd2(lr, li, u3r, u3i, s1r, s1i)
                lr, li = _load_c2(pl + 256); s2r, s2i = _fnmadd2(lr, li, u3r, u3i, s2r, s2i); pl += l_col_bytes
                lr, li = _load_c2(pl);       s0r, s0i = _fnmadd2(lr, li, u4r, u4i, s0r, s0i)
                lr, li = _load_c2(pl + 128); s1r, s1i = _fnmadd2(lr, li, u4r, u4i, s1r, s1i)
                lr, li = _load_c2(pl + 256); s2r, s2i = _fnmadd2(lr, li, u4r, u4i, s2r, s2i)
                _store_c2(psr, s0r, s0i)
                _store_c2(psr + 128, s1r, s1i)
                _store_c2(psr + 256, s2r, s2i)
                pc += 384; pl_row += 384; psr += 384
                i += 3
            end
            while i <= m
                s0r, s0i = _load_c2(pc)
                pl = pl_row
                lr, li = _load_c2(pl); s0r, s0i = _fnmadd2(lr, li, u0r, u0i, s0r, s0i); pl += l_col_bytes
                lr, li = _load_c2(pl); s0r, s0i = _fnmadd2(lr, li, u1r, u1i, s0r, s0i); pl += l_col_bytes
                lr, li = _load_c2(pl); s0r, s0i = _fnmadd2(lr, li, u2r, u2i, s0r, s0i); pl += l_col_bytes
                lr, li = _load_c2(pl); s0r, s0i = _fnmadd2(lr, li, u3r, u3i, s0r, s0i); pl += l_col_bytes
                lr, li = _load_c2(pl); s0r, s0i = _fnmadd2(lr, li, u4r, u4i, s0r, s0i)
                _store_c2(psr, s0r, s0i)
                pc += 128; pl_row += 128; psr += 128
                i += 1
            end
            pb += m_bytes
            pu += 640
            ps += sr_col_bytes
        end
    end
    return nothing
end

@noinline function _elim_cols_4!(
        pU::Ptr{Float64}, pSr::Ptr{Float64}, sr_col_bytes::Int,
        pBuf::Ptr{Float64}, pL::Ptr{Float64},
        m::Int, l_col_bytes::Int, ncols::Int,
    )
    m_bytes = m << 7
    for h in 0:3
        hoff = h << 4
        pLh = pL + hoff
        pb = pBuf + hoff
        pu = pU + hoff
        ps = pSr + hoff
        for _ in 1:ncols
            u0r, u0i = _load_c2(pb)
            u1r, u1i = _load_c2(pb + 128)
            pl = pLh + 128
            lr, li = _load_c2(pl); u1r, u1i = _fnmadd2(lr, li, u0r, u0i, u1r, u1i)
            u2r, u2i = _load_c2(pb + 256)
            pl = pLh + 256
            lr, li = _load_c2(pl); u2r, u2i = _fnmadd2(lr, li, u0r, u0i, u2r, u2i); pl += l_col_bytes
            lr, li = _load_c2(pl); u2r, u2i = _fnmadd2(lr, li, u1r, u1i, u2r, u2i)
            u3r, u3i = _load_c2(pb + 384)
            pl = pLh + 384
            lr, li = _load_c2(pl); u3r, u3i = _fnmadd2(lr, li, u0r, u0i, u3r, u3i); pl += l_col_bytes
            lr, li = _load_c2(pl); u3r, u3i = _fnmadd2(lr, li, u1r, u1i, u3r, u3i); pl += l_col_bytes
            lr, li = _load_c2(pl); u3r, u3i = _fnmadd2(lr, li, u2r, u2i, u3r, u3i)
            _store_c2(pu, u0r, u0i); _store_c2(pu + 128, u1r, u1i)
            _store_c2(pu + 256, u2r, u2i); _store_c2(pu + 384, u3r, u3i)
            i = 5
            pc = pb + 512; pl_row = pLh + 512; psr = ps
            while i <= m
                s0r, s0i = _load_c2(pc)
                pl = pl_row
                lr, li = _load_c2(pl); s0r, s0i = _fnmadd2(lr, li, u0r, u0i, s0r, s0i); pl += l_col_bytes
                lr, li = _load_c2(pl); s0r, s0i = _fnmadd2(lr, li, u1r, u1i, s0r, s0i); pl += l_col_bytes
                lr, li = _load_c2(pl); s0r, s0i = _fnmadd2(lr, li, u2r, u2i, s0r, s0i); pl += l_col_bytes
                lr, li = _load_c2(pl); s0r, s0i = _fnmadd2(lr, li, u3r, u3i, s0r, s0i)
                _store_c2(psr, s0r, s0i)
                pc += 128; pl_row += 128; psr += 128
                i += 1
            end
            pb += m_bytes; pu += 512; ps += sr_col_bytes
        end
    end
    return nothing
end

@static if !WASM_BUILD
    # Zero-spill 2-lane NEON trailing panel update inside `_factor_block_L!` for larger `l`.
    @inline function _factor_block_L_trail_2l!(L::Matrix{ComplexVec8}, m::Int, l::Int, k::Int)
        k >= l && return nothing
        GC.@preserve L begin
            pL = Ptr{Float64}(pointer(L))
            col_bytes = m << 7
            pk_col = pL + (k - 1) * col_bytes + (k << 7) # L[k+1, k]
            k_off = (k - 1) << 7
            for h in 0:3
                hoff = h << 4
                pk0 = pk_col + hoff
                j = k + 1
                pj = pL + k * col_bytes + k_off + hoff # L[k, k+1]
                while j + 1 <= l
                    pj2 = pj + col_bytes
                    u1r, u1i = _load_c2(pj)
                    u2r, u2i = _load_c2(pj2)
                    ql = pk0; q1 = pj + 128; q2 = pj2 + 128
                    for _ in (k + 1):m
                        lr, li = _load_c2(ql)
                        a1r, a1i = _load_c2(q1); a1r, a1i = _fnmadd2(lr, li, u1r, u1i, a1r, a1i); _store_c2(q1, a1r, a1i)
                        a2r, a2i = _load_c2(q2); a2r, a2i = _fnmadd2(lr, li, u2r, u2i, a2r, a2i); _store_c2(q2, a2r, a2i)
                        ql += 128; q1 += 128; q2 += 128
                    end
                    pj += 2 * col_bytes
                    j += 2
                end
                if j == l
                    u1r, u1i = _load_c2(pj)
                    ql = pk0; q1 = pj + 128
                    for _ in (k + 1):m
                        lr, li = _load_c2(ql)
                        a1r, a1i = _load_c2(q1); a1r, a1i = _fnmadd2(lr, li, u1r, u1i, a1r, a1i); _store_c2(q1, a1r, a1i)
                        ql += 128; q1 += 128
                    end
                end
            end
        end
        nothing
    end

    # General-l zero-spill 4-column-blocked 2-lane NEON elimination kernel (`W == 8`).
    @noinline function _elim_cols_gen_2l!(
            pU::Ptr{Float64}, pSr::Ptr{Float64}, sr_col_bytes::Int,
            pBuf::Ptr{Float64}, pL::Ptr{Float64},
            m::Int, l::Int, l_col_bytes::Int, ncols::Int,
        )
        m_bytes = m << 7
        u_col_bytes = l << 7
        l_col4 = 4 * l_col_bytes
        for h in 0:3
            hoff = h << 4
            pLh = pL + hoff
            pb0 = pBuf + hoff
            pu0 = pU + hoff
            ps0 = pSr + hoff
            for _ in 1:ncols
                k = 1
                pLk = pLh
                pbk = pb0
                puk = pu0
                while k + 3 <= l
                    off_k = (k - 1) << 7
                    pl0 = pLk + off_k
                    pl1 = pl0 + l_col_bytes
                    pl2 = pl1 + l_col_bytes
                    pl3 = pl2 + l_col_bytes

                    u0r, u0i = _load_c2(pbk)
                    u1r, u1i = _load_c2(pbk + 128)
                    lr, li = _load_c2(pl0 + 128); u1r, u1i = _fnmadd2(lr, li, u0r, u0i, u1r, u1i)
                    u2r, u2i = _load_c2(pbk + 256)
                    lr, li = _load_c2(pl0 + 256); u2r, u2i = _fnmadd2(lr, li, u0r, u0i, u2r, u2i)
                    lr, li = _load_c2(pl1 + 256); u2r, u2i = _fnmadd2(lr, li, u1r, u1i, u2r, u2i)
                    u3r, u3i = _load_c2(pbk + 384)
                    lr, li = _load_c2(pl0 + 384); u3r, u3i = _fnmadd2(lr, li, u0r, u0i, u3r, u3i)
                    lr, li = _load_c2(pl1 + 384); u3r, u3i = _fnmadd2(lr, li, u1r, u1i, u3r, u3i)
                    lr, li = _load_c2(pl2 + 384); u3r, u3i = _fnmadd2(lr, li, u2r, u2i, u3r, u3i)

                    _store_c2(puk, u0r, u0i)
                    _store_c2(puk + 128, u1r, u1i)
                    _store_c2(puk + 256, u2r, u2i)
                    _store_c2(puk + 384, u3r, u3i)

                    qb = pbk + 512
                    q0 = pl0 + 512; q1 = pl1 + 512; q2 = pl2 + 512; q3 = pl3 + 512
                    for _ in (k + 4):m
                        sr, si = _load_c2(qb)
                        lr, li = _load_c2(q0); sr, si = _fnmadd2(lr, li, u0r, u0i, sr, si)
                        lr, li = _load_c2(q1); sr, si = _fnmadd2(lr, li, u1r, u1i, sr, si)
                        lr, li = _load_c2(q2); sr, si = _fnmadd2(lr, li, u2r, u2i, sr, si)
                        lr, li = _load_c2(q3); sr, si = _fnmadd2(lr, li, u3r, u3i, sr, si)
                        _store_c2(qb, sr, si)
                        qb += 128; q0 += 128; q1 += 128; q2 += 128; q3 += 128
                    end

                    k += 4
                    pLk += l_col4; pbk += 512; puk += 512
                end
                while k <= l
                    uk_r, uk_i = _load_c2(pbk)
                    _store_c2(puk, uk_r, uk_i)
                    qb = pbk + 128
                    ql = pLk + (k << 7)
                    for _ in (k + 1):m
                        sr, si = _load_c2(qb)
                        lr, li = _load_c2(ql)
                        sr, si = _fnmadd2(lr, li, uk_r, uk_i, sr, si)
                        _store_c2(qb, sr, si)
                        qb += 128; ql += 128
                    end
                    k += 1
                    pLk += l_col_bytes; pbk += 128; puk += 128
                end
                qb = pb0 + (l << 7)
                qs = ps0
                for _ in 1:(m - l)
                    sr, si = _load_c2(qb)
                    _store_c2(qs, sr, si)
                    qb += 128; qs += 128
                end
                pb0 += m_bytes; pu0 += u_col_bytes; ps0 += sr_col_bytes
            end
        end
        nothing
    end

    # General-l zero-spill 2-lane NEON forward L-solve for `batch_ldiv!`.
    @noinline function _block_ldiv_fwd_gen_2l!(
            pY::Ptr{Float64}, pXg::Ptr{Float64}, pL::Ptr{Float64},
            m::Int, l::Int, l_col_bytes::Int,
        )
        l_col4 = 4 * l_col_bytes
        for h in 0:3
            hoff = h << 4
            py0 = pY + hoff
            pLh = pL + hoff
            k = 1
            pLk = pLh
            pyk = py0
            while k + 3 <= l
                off_k = (k - 1) << 7
                pl0 = pLk + off_k
                pl1 = pl0 + l_col_bytes
                pl2 = pl1 + l_col_bytes
                pl3 = pl2 + l_col_bytes

                u0r, u0i = _load_c2(pyk)
                u1r, u1i = _load_c2(pyk + 128)
                lr, li = _load_c2(pl0 + 128); u1r, u1i = _fnmadd2(lr, li, u0r, u0i, u1r, u1i)
                _store_c2(pyk + 128, u1r, u1i)
                u2r, u2i = _load_c2(pyk + 256)
                lr, li = _load_c2(pl0 + 256); u2r, u2i = _fnmadd2(lr, li, u0r, u0i, u2r, u2i)
                lr, li = _load_c2(pl1 + 256); u2r, u2i = _fnmadd2(lr, li, u1r, u1i, u2r, u2i)
                _store_c2(pyk + 256, u2r, u2i)
                u3r, u3i = _load_c2(pyk + 384)
                lr, li = _load_c2(pl0 + 384); u3r, u3i = _fnmadd2(lr, li, u0r, u0i, u3r, u3i)
                lr, li = _load_c2(pl1 + 384); u3r, u3i = _fnmadd2(lr, li, u1r, u1i, u3r, u3i)
                lr, li = _load_c2(pl2 + 384); u3r, u3i = _fnmadd2(lr, li, u2r, u2i, u3r, u3i)
                _store_c2(pyk + 384, u3r, u3i)

                qy = pyk + 512
                q0 = pl0 + 512; q1 = pl1 + 512; q2 = pl2 + 512; q3 = pl3 + 512
                for _ in (k + 4):m
                    sr, si = _load_c2(qy)
                    lr, li = _load_c2(q0); sr, si = _fnmadd2(lr, li, u0r, u0i, sr, si)
                    lr, li = _load_c2(q1); sr, si = _fnmadd2(lr, li, u1r, u1i, sr, si)
                    lr, li = _load_c2(q2); sr, si = _fnmadd2(lr, li, u2r, u2i, sr, si)
                    lr, li = _load_c2(q3); sr, si = _fnmadd2(lr, li, u3r, u3i, sr, si)
                    _store_c2(qy, sr, si)
                    qy += 128; q0 += 128; q1 += 128; q2 += 128; q3 += 128
                end
                k += 4
                pLk += l_col4; pyk += 512
            end
            while k <= l
                uk_r, uk_i = _load_c2(pyk)
                qy = pyk + 128
                ql = pLk + (k << 7)
                for _ in (k + 1):m
                    sr, si = _load_c2(qy)
                    lr, li = _load_c2(ql)
                    sr, si = _fnmadd2(lr, li, uk_r, uk_i, sr, si)
                    _store_c2(qy, sr, si)
                    qy += 128; ql += 128
                end
                k += 1
                pLk += l_col_bytes; pyk += 128
            end
            qy = py0 + (l << 7)
            qx = pXg + hoff
            for _ in 1:(m - l)
                sr, si = _load_c2(qy)
                _store_c2(qx, sr, si)
                qy += 128; qx += 128
            end
        end
        nothing
    end

    # General-l zero-spill 2-lane NEON `y -= U * xg` + upper-triangular `U_loc \ y`.
    @noinline function _block_ldiv_back_gen_2l!(
            pY::Ptr{Float64}, pU::Ptr{Float64}, pXg::Ptr{Float64},
            pL::Ptr{Float64}, l::Int, l_col_bytes::Int, g::Int,
        )
        u_col_bytes = l << 7
        for h in 0:3
            hoff = h << 4
            py0 = pY + hoff
            pu0 = pU + hoff
            px0 = pXg + hoff
            # 1. y[1:l] -= U * xg in 4-row tiles
            i = 1
            while i + 3 <= l
                ioff = (i - 1) << 7
                s0r, s0i = _load_c2(py0 + ioff)
                s1r, s1i = _load_c2(py0 + ioff + 128)
                s2r, s2i = _load_c2(py0 + ioff + 256)
                s3r, s3i = _load_c2(py0 + ioff + 384)
                px = px0
                pu = pu0 + ioff
                for _ in 1:g
                    xr, xi = _load_c2(px)
                    ar, ai = _load_c2(pu);       s0r, s0i = _fnmadd2(ar, ai, xr, xi, s0r, s0i)
                    ar, ai = _load_c2(pu + 128); s1r, s1i = _fnmadd2(ar, ai, xr, xi, s1r, s1i)
                    ar, ai = _load_c2(pu + 256); s2r, s2i = _fnmadd2(ar, ai, xr, xi, s2r, s2i)
                    ar, ai = _load_c2(pu + 384); s3r, s3i = _fnmadd2(ar, ai, xr, xi, s3r, s3i)
                    px += 128; pu += u_col_bytes
                end
                _store_c2(py0 + ioff, s0r, s0i)
                _store_c2(py0 + ioff + 128, s1r, s1i)
                _store_c2(py0 + ioff + 256, s2r, s2i)
                _store_c2(py0 + ioff + 384, s3r, s3i)
                i += 4
            end
            while i <= l
                ioff = (i - 1) << 7
                s0r, s0i = _load_c2(py0 + ioff)
                px = px0
                pu = pu0 + ioff
                for _ in 1:g
                    xr, xi = _load_c2(px)
                    ar, ai = _load_c2(pu)
                    s0r, s0i = _fnmadd2(ar, ai, xr, xi, s0r, s0i)
                    px += 128; pu += u_col_bytes
                end
                _store_c2(py0 + ioff, s0r, s0i)
                i += 1
            end
            # 2. Back-solve upper-triangular L[1:l, 1:l] \ y[1:l]
            pl = pL + (l - 1) * l_col_bytes + hoff
            for k in l:-1:1
                koff = (k - 1) << 7
                yr, yi = _load_c2(py0 + koff)
                dr, di = _load_c2(pl + koff)
                zr, zi = _cmul2(yr, yi, dr, di)
                _store_c2(py0 + koff, zr, zi)
                qy = py0; ql = pl
                for _ in 1:(k - 1)
                    sr, si = _load_c2(qy)
                    ar, ai = _load_c2(ql)
                    sr, si = _fnmadd2(ar, ai, zr, zi, sr, si)
                    _store_c2(qy, sr, si)
                    qy += 128; ql += 128
                end
                pl -= l_col_bytes
            end
        end
        nothing
    end
end

@inline function _elim_cols_generic!(
        U::Matrix{ComplexVec{W}}, Sr::Matrix{ComplexVec{W}},
        buf::Matrix{ComplexVec{W}}, L::Matrix{ComplexVec{W}},
        j0::Int, ncols::Int, m::Int, l::Int, s_off::Int,
    ) where {W}
    @inbounds for c in 1:ncols
        j = j0 + c - 1
        for k in 1:l
            uk = buf[k, c]
            U[k, j] = uk
            for i in (k + 1):m
                buf[i, c] = _fnmadd(L[i, k], uk, buf[i, c])
            end
        end
        for d in 1:(m - l)
            Sr[s_off + d, j] = buf[l + d, c]
        end
    end
    return nothing
end

@inline _batch_max_tuple(sc::NTuple{W, Float64}, a::NTuple{W, Float64}, ::Val{W}) where {W} =
    ntuple(w -> @inbounds(ifelse(a[w] > sc[w], a[w], sc[w])), Val(W))

@inline function _batch_safe_invp(z::ComplexVec{W}, amax::NTuple{W, Float64}, fb::Vector{Bool}, ::Val{W}) where {W}
    return ComplexVec{W}(
        ntuple(w -> @inbounds(fb[w] ? 0.0 : z.r[w] / amax[w]), Val(W)),
        ntuple(w -> @inbounds(fb[w] ? 0.0 : -z.i[w] / amax[w]), Val(W)),
    )
end

# Factor one block's local L (m × l), recording pivots in `blk.piv` and perm/inv_perm.
@inline function _factor_block_L!(blk::_BatchSchurBlock{W}, fb::Vector{Bool}, tol2::Float64) where {W}
    m, l = length(blk.rows), length(blk.lcols)
    L, piv, scales = blk.L, blk.piv, blk.scales
    rawL = reinterpret(reshape, Float64, L)
    @inbounds begin
        for k in 1:l
            sc = ntuple(_ -> 0.0, Val(W))
            for i in 1:m
                sc = _batch_max_tuple(sc, abs2(L[i, k]), Val(W))
            end
            for w in 1:W
                scales[w, k] = sc[w]
            end
        end
        for k in 1:l
            kp = ntuple(_ -> k, Val(W))
            amax = abs2(L[k, k])
            for i in (k + 1):m
                kp, amax = _batch_pivot_step(kp, amax, abs2(L[i, k]), i, Val(W))
            end
            all_ok = true
            for w in 1:W
                am = amax[w]
                if !(1.0e-290 < am < 1.0e290 && scales[w, k] * tol2 < am)
                    fb[w] = true
                    all_ok = false
                end
                piv[w, k] = kp[w]
            end
            if W == 8
                _swap_rows_ptr8!(L, kp, k, m, l)
            else
                _swap_L_rows!(rawL, kp, k, l)
            end
            z = L[k, k]
            invp = all_ok ?
                ComplexVec{W}(ModelKit._vdiv(z.r, amax), ModelKit._vdiv(ModelKit._vneg(z.i), amax)) :
                _batch_safe_invp(z, amax, fb, Val(W))
            L[k, k] = invp
            for i in (k + 1):m
                L[i, k] = _cmul_vec(L[i, k], invp)
            end
            if W == 8 && !WASM_BUILD && l >= 7
                _factor_block_L_trail_2l!(L, m, l, k)
            else
                for j in (k + 1):l
                    u = L[k, j]
                    for i in (k + 1):m
                        L[i, j] = _fnmadd(L[i, k], u, L[i, j])
                    end
                end
            end
        end
    end
    _compute_block_perm!(blk)
    return nothing
end

function _factor_block_schur_finish!(F::BatchBlockSchurLU{W}) where {W}
    _factor_batch_split!(F.lu)
    fb = F.fallback
    all_ok = true
    @inbounds for w in 1:W
        ok = !fb[w] && F.lu.nonsingular[w]
        F.nonsingular[w] = ok
        all_ok &= ok
    end
    return all_ok
end

# Fused per-block zero-swap 4-column blocked tape load + factor.
function _factor_block_schur_tape!(
        F::BatchBlockSchurLU{W}, tape::Vector{ComplexVec{W}},
        plan::BlockSchurTapePlan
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
    Sr = F.lu.M
    g = length(F.globals)
    fb = F.fallback
    fill!(fb, false)
    tol2 = (32 * eps())^2
    sr_col_bytes = g << 7
    @inbounds for (blk, tblk) in zip(F.blocks, plan.blocks)
        L, U, buf = blk.L, blk.U, blk.buf4
        Ls = tblk.L_slots
        m, l = size(Ls)
        for k in 1:l, i in 1:m
            L[i, k] = tape[Int(Ls[i, k])]
        end
        _factor_block_L!(blk, fb, tol2)
        perm, inv_perm = blk.perm, blk.inv_perm
        same_perm = blk.same_perm[]
        Us_t = tblk.U_slots_t
        s_off = blk.s_offset
        if W == 8 && !WASM_BUILD
            u_col_bytes = l << 7
            l_col_bytes = m << 7
            sr_row_off = s_off << 7
            GC.@preserve L U Sr buf begin
                pL = Ptr{Float64}(pointer(L))
                pU = Ptr{Float64}(pointer(U))
                pSr = Ptr{Float64}(pointer(Sr)) + sr_row_off
                pBuf = Ptr{Float64}(pointer(buf))
                j = 1
                while j <= g
                    nc = min(4, g - j + 1)
                    _scatter_cols_tape!(buf, tape, Us_t, perm, inv_perm, same_perm, j, nc, m)
                    pUj = pU + (j - 1) * u_col_bytes
                    pSrj = pSr + (j - 1) * sr_col_bytes
                    if l == 6
                        _elim_cols_6!(pUj, pSrj, sr_col_bytes, pBuf, pL, m, l_col_bytes, nc)
                    elseif l == 5
                        _elim_cols_5!(pUj, pSrj, sr_col_bytes, pBuf, pL, m, l_col_bytes, nc)
                    elseif l == 4
                        _elim_cols_4!(pUj, pSrj, sr_col_bytes, pBuf, pL, m, l_col_bytes, nc)
                    else
                        _elim_cols_gen_2l!(pUj, pSrj, sr_col_bytes, pBuf, pL, m, l, l_col_bytes, nc)
                    end
                    j += nc
                end
            end
        else
            j = 1
            while j <= g
                nc = min(4, g - j + 1)
                _scatter_cols_tape!(buf, tape, Us_t, perm, inv_perm, same_perm, j, nc, m)
                _elim_cols_generic!(U, Sr, buf, L, j, nc, m, l, s_off)
                j += nc
            end
        end
    end
    gs = plan.grows_slots
    ng = size(gs, 1)
    if ng > 0
        g_off = g - ng
        @inbounds for j in 1:g, d in 1:ng
            Sr[g_off + d, j] = tape[Int(gs[d, j])]
        end
    end
    return _factor_block_schur_finish!(F)
end

@noinline function _dense_block_lane_factorize!(
        F::BatchBlockSchurLU{W},
        A::Matrix{ComplexVec{W}}, w::Int
    ) where {W}
    n, dA = F.n, F.dense_A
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

@noinline function _dense_block_lane_ldiv!(
        X::Vector{ComplexVec{W}},
        F::BatchBlockSchurLU{W}, B::Vector{ComplexVec{W}}, w::Int
    ) where {W}
    n, db, dx = F.n, F.dense_b, F.dense_x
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

function batch_factorize!(F::BatchBlockSchurLU{W}, A::Matrix{ComplexVec{W}}) where {W}
    globals = F.globals
    g = length(globals)
    Sr = F.lu.M
    fb = F.fallback
    fill!(fb, false)
    tol2 = (32 * eps())^2
    sr_col_bytes = g << 7
    @inbounds for blk in F.blocks
        rows, lcols = blk.rows, blk.lcols
        m, l = length(rows), length(lcols)
        L, U, buf = blk.L, blk.U, blk.buf4
        for k in 1:l
            ck = lcols[k]
            for i in 1:m
                L[i, k] = A[rows[i], ck]
            end
        end
        _factor_block_L!(blk, fb, tol2)
        perm, inv_perm = blk.perm, blk.inv_perm
        same_perm = blk.same_perm[]
        s_off = blk.s_offset
        if W == 8 && !WASM_BUILD
            u_col_bytes = l << 7
            l_col_bytes = m << 7
            sr_row_off = s_off << 7
            GC.@preserve L U Sr buf begin
                pL = Ptr{Float64}(pointer(L))
                pU = Ptr{Float64}(pointer(U))
                pSr = Ptr{Float64}(pointer(Sr)) + sr_row_off
                pBuf = Ptr{Float64}(pointer(buf))
                j = 1
                while j <= g
                    nc = min(4, g - j + 1)
                    _scatter_cols_mat!(buf, A, rows, globals, perm, inv_perm, same_perm, j, nc, m)
                    pUj = pU + (j - 1) * u_col_bytes
                    pSrj = pSr + (j - 1) * sr_col_bytes
                    if l == 6
                        _elim_cols_6!(pUj, pSrj, sr_col_bytes, pBuf, pL, m, l_col_bytes, nc)
                    elseif l == 5
                        _elim_cols_5!(pUj, pSrj, sr_col_bytes, pBuf, pL, m, l_col_bytes, nc)
                    elseif l == 4
                        _elim_cols_4!(pUj, pSrj, sr_col_bytes, pBuf, pL, m, l_col_bytes, nc)
                    else
                        _elim_cols_gen_2l!(pUj, pSrj, sr_col_bytes, pBuf, pL, m, l, l_col_bytes, nc)
                    end
                    j += nc
                end
            end
        else
            j = 1
            while j <= g
                nc = min(4, g - j + 1)
                _scatter_cols_mat!(buf, A, rows, globals, perm, inv_perm, same_perm, j, nc, m)
                _elim_cols_generic!(U, Sr, buf, L, j, nc, m, l, s_off)
                j += nc
            end
        end
    end
    grows = F.global_rows
    if !isempty(grows)
        g_off = g - length(grows)
        @inbounds for j in 1:g
            cj = globals[j]
            for d in eachindex(grows)
                Sr[g_off + d, j] = A[grows[d], cj]
            end
        end
    end
    if !_factor_block_schur_finish!(F)
        @inbounds for w in 1:W
            if F.fallback[w] || !F.lu.nonsingular[w]
                _dense_block_lane_factorize!(F, A, w)
            end
        end
    end
    return F
end

# ---------------------------------------------------------------------------
# Zero-spill 2-lane NEON `batch_ldiv!` kernels (W == 8, !WASM_BUILD)
# ---------------------------------------------------------------------------

# In-register forward solve of local L for l == 6, storing y[1:6] and xg[s_off+1:s_off+m-6].
@noinline function _block_ldiv_fwd6_8!(
        pY::Ptr{Float64}, pXg_out::Ptr{Float64}, pL::Ptr{Float64}, m::Int, l_col_bytes::Int,
    )
    for h in 0:3
        hoff = h << 4
        pLh = pL + hoff
        y0r, y0i = _load_c2(pY + hoff)
        y1r, y1i = _load_c2(pY + 128 + hoff)
        pl = pLh + 128
        lr, li = _load_c2(pl); y1r, y1i = _fnmadd2(lr, li, y0r, y0i, y1r, y1i)
        y2r, y2i = _load_c2(pY + 256 + hoff)
        pl = pLh + 256
        lr, li = _load_c2(pl); y2r, y2i = _fnmadd2(lr, li, y0r, y0i, y2r, y2i); pl += l_col_bytes
        lr, li = _load_c2(pl); y2r, y2i = _fnmadd2(lr, li, y1r, y1i, y2r, y2i)
        y3r, y3i = _load_c2(pY + 384 + hoff)
        pl = pLh + 384
        lr, li = _load_c2(pl); y3r, y3i = _fnmadd2(lr, li, y0r, y0i, y3r, y3i); pl += l_col_bytes
        lr, li = _load_c2(pl); y3r, y3i = _fnmadd2(lr, li, y1r, y1i, y3r, y3i); pl += l_col_bytes
        lr, li = _load_c2(pl); y3r, y3i = _fnmadd2(lr, li, y2r, y2i, y3r, y3i)
        y4r, y4i = _load_c2(pY + 512 + hoff)
        pl = pLh + 512
        lr, li = _load_c2(pl); y4r, y4i = _fnmadd2(lr, li, y0r, y0i, y4r, y4i); pl += l_col_bytes
        lr, li = _load_c2(pl); y4r, y4i = _fnmadd2(lr, li, y1r, y1i, y4r, y4i); pl += l_col_bytes
        lr, li = _load_c2(pl); y4r, y4i = _fnmadd2(lr, li, y2r, y2i, y4r, y4i); pl += l_col_bytes
        lr, li = _load_c2(pl); y4r, y4i = _fnmadd2(lr, li, y3r, y3i, y4r, y4i)
        y5r, y5i = _load_c2(pY + 640 + hoff)
        pl = pLh + 640
        lr, li = _load_c2(pl); y5r, y5i = _fnmadd2(lr, li, y0r, y0i, y5r, y5i); pl += l_col_bytes
        lr, li = _load_c2(pl); y5r, y5i = _fnmadd2(lr, li, y1r, y1i, y5r, y5i); pl += l_col_bytes
        lr, li = _load_c2(pl); y5r, y5i = _fnmadd2(lr, li, y2r, y2i, y5r, y5i); pl += l_col_bytes
        lr, li = _load_c2(pl); y5r, y5i = _fnmadd2(lr, li, y3r, y3i, y5r, y5i); pl += l_col_bytes
        lr, li = _load_c2(pl); y5r, y5i = _fnmadd2(lr, li, y4r, y4i, y5r, y5i)
        _store_c2(pY + 128 + hoff, y1r, y1i); _store_c2(pY + 256 + hoff, y2r, y2i)
        _store_c2(pY + 384 + hoff, y3r, y3i); _store_c2(pY + 512 + hoff, y4r, y4i)
        _store_c2(pY + 640 + hoff, y5r, y5i)
        py = pY + 768 + hoff; pl_row = pLh + 768; px = pXg_out + hoff
        for _ in 7:m
            sr, si = _load_c2(py)
            pl = pl_row
            lr, li = _load_c2(pl); sr, si = _fnmadd2(lr, li, y0r, y0i, sr, si); pl += l_col_bytes
            lr, li = _load_c2(pl); sr, si = _fnmadd2(lr, li, y1r, y1i, sr, si); pl += l_col_bytes
            lr, li = _load_c2(pl); sr, si = _fnmadd2(lr, li, y2r, y2i, sr, si); pl += l_col_bytes
            lr, li = _load_c2(pl); sr, si = _fnmadd2(lr, li, y3r, y3i, sr, si); pl += l_col_bytes
            lr, li = _load_c2(pl); sr, si = _fnmadd2(lr, li, y4r, y4i, sr, si); pl += l_col_bytes
            lr, li = _load_c2(pl); sr, si = _fnmadd2(lr, li, y5r, y5i, sr, si)
            _store_c2(px, sr, si)
            py += 128; pl_row += 128; px += 128
        end
    end
    return nothing
end

@noinline function _block_ldiv_fwd5_8!(
        pY::Ptr{Float64}, pXg_out::Ptr{Float64}, pL::Ptr{Float64}, m::Int, l_col_bytes::Int,
    )
    for h in 0:3
        hoff = h << 4
        pLh = pL + hoff
        y0r, y0i = _load_c2(pY + hoff)
        y1r, y1i = _load_c2(pY + 128 + hoff)
        pl = pLh + 128
        lr, li = _load_c2(pl); y1r, y1i = _fnmadd2(lr, li, y0r, y0i, y1r, y1i)
        y2r, y2i = _load_c2(pY + 256 + hoff)
        pl = pLh + 256
        lr, li = _load_c2(pl); y2r, y2i = _fnmadd2(lr, li, y0r, y0i, y2r, y2i); pl += l_col_bytes
        lr, li = _load_c2(pl); y2r, y2i = _fnmadd2(lr, li, y1r, y1i, y2r, y2i)
        y3r, y3i = _load_c2(pY + 384 + hoff)
        pl = pLh + 384
        lr, li = _load_c2(pl); y3r, y3i = _fnmadd2(lr, li, y0r, y0i, y3r, y3i); pl += l_col_bytes
        lr, li = _load_c2(pl); y3r, y3i = _fnmadd2(lr, li, y1r, y1i, y3r, y3i); pl += l_col_bytes
        lr, li = _load_c2(pl); y3r, y3i = _fnmadd2(lr, li, y2r, y2i, y3r, y3i)
        y4r, y4i = _load_c2(pY + 512 + hoff)
        pl = pLh + 512
        lr, li = _load_c2(pl); y4r, y4i = _fnmadd2(lr, li, y0r, y0i, y4r, y4i); pl += l_col_bytes
        lr, li = _load_c2(pl); y4r, y4i = _fnmadd2(lr, li, y1r, y1i, y4r, y4i); pl += l_col_bytes
        lr, li = _load_c2(pl); y4r, y4i = _fnmadd2(lr, li, y2r, y2i, y4r, y4i); pl += l_col_bytes
        lr, li = _load_c2(pl); y4r, y4i = _fnmadd2(lr, li, y3r, y3i, y4r, y4i)
        _store_c2(pY + 128 + hoff, y1r, y1i); _store_c2(pY + 256 + hoff, y2r, y2i)
        _store_c2(pY + 384 + hoff, y3r, y3i); _store_c2(pY + 512 + hoff, y4r, y4i)
        py = pY + 640 + hoff; pl_row = pLh + 640; px = pXg_out + hoff
        for _ in 6:m
            sr, si = _load_c2(py)
            pl = pl_row
            lr, li = _load_c2(pl); sr, si = _fnmadd2(lr, li, y0r, y0i, sr, si); pl += l_col_bytes
            lr, li = _load_c2(pl); sr, si = _fnmadd2(lr, li, y1r, y1i, sr, si); pl += l_col_bytes
            lr, li = _load_c2(pl); sr, si = _fnmadd2(lr, li, y2r, y2i, sr, si); pl += l_col_bytes
            lr, li = _load_c2(pl); sr, si = _fnmadd2(lr, li, y3r, y3i, sr, si); pl += l_col_bytes
            lr, li = _load_c2(pl); sr, si = _fnmadd2(lr, li, y4r, y4i, sr, si)
            _store_c2(px, sr, si)
            py += 128; pl_row += 128; px += 128
        end
    end
    return nothing
end

# Fused `y[1:6] -= U[1:6, 1:g] * xg[1:g]` + in-register `U_local \ y[1:6]`!
# Keeps s0..s5 in 12 NEON regs across BOTH the U-dot AND the upper-triangular back-solve!
@noinline function _block_ldiv_back6_8!(
        pY::Ptr{Float64}, pU::Ptr{Float64}, pXg::Ptr{Float64},
        pL::Ptr{Float64}, l_col_bytes::Int, g::Int,
    )
    for h in 0:3
        hoff = h << 4
        s0r, s0i = _load_c2(pY + hoff)
        s1r, s1i = _load_c2(pY + 128 + hoff)
        s2r, s2i = _load_c2(pY + 256 + hoff)
        s3r, s3i = _load_c2(pY + 384 + hoff)
        s4r, s4i = _load_c2(pY + 512 + hoff)
        s5r, s5i = _load_c2(pY + 640 + hoff)
        px = pXg + hoff
        pu = pU + hoff
        for _ in 1:g
            xr, xi = _load_c2(px)
            ar, ai = _load_c2(pu);       s0r, s0i = _fnmadd2(ar, ai, xr, xi, s0r, s0i)
            ar, ai = _load_c2(pu + 128); s1r, s1i = _fnmadd2(ar, ai, xr, xi, s1r, s1i)
            ar, ai = _load_c2(pu + 256); s2r, s2i = _fnmadd2(ar, ai, xr, xi, s2r, s2i)
            ar, ai = _load_c2(pu + 384); s3r, s3i = _fnmadd2(ar, ai, xr, xi, s3r, s3i)
            ar, ai = _load_c2(pu + 512); s4r, s4i = _fnmadd2(ar, ai, xr, xi, s4r, s4i)
            ar, ai = _load_c2(pu + 640); s5r, s5i = _fnmadd2(ar, ai, xr, xi, s5r, s5i)
            px += 128; pu += 768
        end
        # Back-solve 6×6 upper-triangular local U in registers!
        pl = pL + 5 * l_col_bytes + hoff
        dr, di = _load_c2(pl + 640); s5r, s5i = _cmul2(s5r, s5i, dr, di)
        ar, ai = _load_c2(pl);       s0r, s0i = _fnmadd2(ar, ai, s5r, s5i, s0r, s0i)
        ar, ai = _load_c2(pl + 128); s1r, s1i = _fnmadd2(ar, ai, s5r, s5i, s1r, s1i)
        ar, ai = _load_c2(pl + 256); s2r, s2i = _fnmadd2(ar, ai, s5r, s5i, s2r, s2i)
        ar, ai = _load_c2(pl + 384); s3r, s3i = _fnmadd2(ar, ai, s5r, s5i, s3r, s3i)
        ar, ai = _load_c2(pl + 512); s4r, s4i = _fnmadd2(ar, ai, s5r, s5i, s4r, s4i)

        pl -= l_col_bytes
        dr, di = _load_c2(pl + 512); s4r, s4i = _cmul2(s4r, s4i, dr, di)
        ar, ai = _load_c2(pl);       s0r, s0i = _fnmadd2(ar, ai, s4r, s4i, s0r, s0i)
        ar, ai = _load_c2(pl + 128); s1r, s1i = _fnmadd2(ar, ai, s4r, s4i, s1r, s1i)
        ar, ai = _load_c2(pl + 256); s2r, s2i = _fnmadd2(ar, ai, s4r, s4i, s2r, s2i)
        ar, ai = _load_c2(pl + 384); s3r, s3i = _fnmadd2(ar, ai, s4r, s4i, s3r, s3i)

        pl -= l_col_bytes
        dr, di = _load_c2(pl + 384); s3r, s3i = _cmul2(s3r, s3i, dr, di)
        ar, ai = _load_c2(pl);       s0r, s0i = _fnmadd2(ar, ai, s3r, s3i, s0r, s0i)
        ar, ai = _load_c2(pl + 128); s1r, s1i = _fnmadd2(ar, ai, s3r, s3i, s1r, s1i)
        ar, ai = _load_c2(pl + 256); s2r, s2i = _fnmadd2(ar, ai, s3r, s3i, s2r, s2i)

        pl -= l_col_bytes
        dr, di = _load_c2(pl + 256); s2r, s2i = _cmul2(s2r, s2i, dr, di)
        ar, ai = _load_c2(pl);       s0r, s0i = _fnmadd2(ar, ai, s2r, s2i, s0r, s0i)
        ar, ai = _load_c2(pl + 128); s1r, s1i = _fnmadd2(ar, ai, s2r, s2i, s1r, s1i)

        pl -= l_col_bytes
        dr, di = _load_c2(pl + 128); s1r, s1i = _cmul2(s1r, s1i, dr, di)
        ar, ai = _load_c2(pl);       s0r, s0i = _fnmadd2(ar, ai, s1r, s1i, s0r, s0i)

        pl -= l_col_bytes
        dr, di = _load_c2(pl);       s0r, s0i = _cmul2(s0r, s0i, dr, di)

        _store_c2(pY + hoff, s0r, s0i)
        _store_c2(pY + 128 + hoff, s1r, s1i)
        _store_c2(pY + 256 + hoff, s2r, s2i)
        _store_c2(pY + 384 + hoff, s3r, s3i)
        _store_c2(pY + 512 + hoff, s4r, s4i)
        _store_c2(pY + 640 + hoff, s5r, s5i)
    end
    return nothing
end

@noinline function _block_ldiv_back5_8!(
        pY::Ptr{Float64}, pU::Ptr{Float64}, pXg::Ptr{Float64},
        pL::Ptr{Float64}, l_col_bytes::Int, g::Int,
    )
    for h in 0:3
        hoff = h << 4
        s0r, s0i = _load_c2(pY + hoff)
        s1r, s1i = _load_c2(pY + 128 + hoff)
        s2r, s2i = _load_c2(pY + 256 + hoff)
        s3r, s3i = _load_c2(pY + 384 + hoff)
        s4r, s4i = _load_c2(pY + 512 + hoff)
        px = pXg + hoff
        pu = pU + hoff
        for _ in 1:g
            xr, xi = _load_c2(px)
            ar, ai = _load_c2(pu);       s0r, s0i = _fnmadd2(ar, ai, xr, xi, s0r, s0i)
            ar, ai = _load_c2(pu + 128); s1r, s1i = _fnmadd2(ar, ai, xr, xi, s1r, s1i)
            ar, ai = _load_c2(pu + 256); s2r, s2i = _fnmadd2(ar, ai, xr, xi, s2r, s2i)
            ar, ai = _load_c2(pu + 384); s3r, s3i = _fnmadd2(ar, ai, xr, xi, s3r, s3i)
            ar, ai = _load_c2(pu + 512); s4r, s4i = _fnmadd2(ar, ai, xr, xi, s4r, s4i)
            px += 128; pu += 640
        end
        pl = pL + 4 * l_col_bytes + hoff
        dr, di = _load_c2(pl + 512); s4r, s4i = _cmul2(s4r, s4i, dr, di)
        ar, ai = _load_c2(pl);       s0r, s0i = _fnmadd2(ar, ai, s4r, s4i, s0r, s0i)
        ar, ai = _load_c2(pl + 128); s1r, s1i = _fnmadd2(ar, ai, s4r, s4i, s1r, s1i)
        ar, ai = _load_c2(pl + 256); s2r, s2i = _fnmadd2(ar, ai, s4r, s4i, s2r, s2i)
        ar, ai = _load_c2(pl + 384); s3r, s3i = _fnmadd2(ar, ai, s4r, s4i, s3r, s3i)

        pl -= l_col_bytes
        dr, di = _load_c2(pl + 384); s3r, s3i = _cmul2(s3r, s3i, dr, di)
        ar, ai = _load_c2(pl);       s0r, s0i = _fnmadd2(ar, ai, s3r, s3i, s0r, s0i)
        ar, ai = _load_c2(pl + 128); s1r, s1i = _fnmadd2(ar, ai, s3r, s3i, s1r, s1i)
        ar, ai = _load_c2(pl + 256); s2r, s2i = _fnmadd2(ar, ai, s3r, s3i, s2r, s2i)

        pl -= l_col_bytes
        dr, di = _load_c2(pl + 256); s2r, s2i = _cmul2(s2r, s2i, dr, di)
        ar, ai = _load_c2(pl);       s0r, s0i = _fnmadd2(ar, ai, s2r, s2i, s0r, s0i)
        ar, ai = _load_c2(pl + 128); s1r, s1i = _fnmadd2(ar, ai, s2r, s2i, s1r, s1i)

        pl -= l_col_bytes
        dr, di = _load_c2(pl + 128); s1r, s1i = _cmul2(s1r, s1i, dr, di)
        ar, ai = _load_c2(pl);       s0r, s0i = _fnmadd2(ar, ai, s1r, s1i, s0r, s0i)

        pl -= l_col_bytes
        dr, di = _load_c2(pl);       s0r, s0i = _cmul2(s0r, s0i, dr, di)

        _store_c2(pY + hoff, s0r, s0i)
        _store_c2(pY + 128 + hoff, s1r, s1i)
        _store_c2(pY + 256 + hoff, s2r, s2i)
        _store_c2(pY + 384 + hoff, s3r, s3i)
        _store_c2(pY + 512 + hoff, s4r, s4i)
    end
    return nothing
end

function batch_ldiv!(
        X::Vector{ComplexVec{W}}, F::BatchBlockSchurLU{W},
        B::Vector{ComplexVec{W}}
    ) where {W}
    xg = F.lu.xbuf
    globals = F.globals
    g = length(globals)
    @inbounds begin
        # Scatter all blocks' RHS first so scalar stores drain before 128-bit NEON loads.
        for blk in F.blocks
            rows = blk.rows
            _scatter_vec_perm!(blk.y, B, rows, blk.perm, blk.inv_perm, blk.same_perm[], length(rows))
        end
        for blk in F.blocks
            m, l = length(blk.rows), length(blk.lcols)
            L, y = blk.L, blk.y
            s_off = blk.s_offset
            if !WASM_BUILD && W == 8 && l == 6
                GC.@preserve y xg L begin
                    _block_ldiv_fwd6_8!(
                        Ptr{Float64}(pointer(y)),
                        Ptr{Float64}(pointer(xg)) + (s_off << 7),
                        Ptr{Float64}(pointer(L)), m, m << 7
                    )
                end
            elseif !WASM_BUILD && W == 8 && l == 5
                GC.@preserve y xg L begin
                    _block_ldiv_fwd5_8!(
                        Ptr{Float64}(pointer(y)),
                        Ptr{Float64}(pointer(xg)) + (s_off << 7),
                        Ptr{Float64}(pointer(L)), m, m << 7
                    )
                end
            elseif !WASM_BUILD && W == 8
                GC.@preserve y xg L begin
                    _block_ldiv_fwd_gen_2l!(
                        Ptr{Float64}(pointer(y)),
                        Ptr{Float64}(pointer(xg)) + (s_off << 7),
                        Ptr{Float64}(pointer(L)), m, l, m << 7
                    )
                end
            else
                for k in 1:l
                    yk = y[k]
                    for i in (k + 1):m
                        y[i] = _fnmadd(L[i, k], yk, y[i])
                    end
                end
                for d in 1:(m - l)
                    xg[s_off + d] = y[l + d]
                end
            end
        end
        grows = F.global_rows
        if !isempty(grows)
            g_off = g - length(grows)
            for d in eachindex(grows)
                xg[g_off + d] = B[grows[d]]
            end
        end

        _ldiv_batch_split_vec!(xg, F.lu)

        for j in 1:g
            X[globals[j]] = xg[j]
        end
        for blk in F.blocks
            lcols = blk.lcols
            m, l = length(blk.rows), length(lcols)
            L, U, y = blk.L, blk.U, blk.y
            if !WASM_BUILD && W == 8 && l == 6
                GC.@preserve y U xg L begin
                    _block_ldiv_back6_8!(
                        Ptr{Float64}(pointer(y)),
                        Ptr{Float64}(pointer(U)), Ptr{Float64}(pointer(xg)),
                        Ptr{Float64}(pointer(L)), m << 7, g
                    )
                end
            elseif !WASM_BUILD && W == 8 && l == 5
                GC.@preserve y U xg L begin
                    _block_ldiv_back5_8!(
                        Ptr{Float64}(pointer(y)),
                        Ptr{Float64}(pointer(U)), Ptr{Float64}(pointer(xg)),
                        Ptr{Float64}(pointer(L)), m << 7, g
                    )
                end
            elseif !WASM_BUILD && W == 8
                GC.@preserve y U xg L begin
                    _block_ldiv_back_gen_2l!(
                        Ptr{Float64}(pointer(y)),
                        Ptr{Float64}(pointer(U)), Ptr{Float64}(pointer(xg)),
                        Ptr{Float64}(pointer(L)), l, m << 7, g
                    )
                end
            else
                if !WASM_BUILD && W == 8 && l >= 2
                    _tri_matvec_sub!(y, U, xg, l, g)
                else
                    for j in 1:g
                        xj = xg[j]
                        for i in 1:l
                            y[i] = _fnmadd(U[i, j], xj, y[i])
                        end
                    end
                end
                for k in l:-1:1
                    zk = _cmul_vec(y[k], L[k, k])
                    y[k] = zk
                    for i in 1:(k - 1)
                        y[i] = _fnmadd(L[i, k], zk, y[i])
                    end
                end
            end
            for k in 1:l
                X[lcols[k]] = y[k]
            end
        end
        for w in 1:W
            F.fallback[w] && _dense_block_lane_ldiv!(X, F, B, w)
        end
    end
    return X
end

function extract_lane!(dest::BlockSchurLU, src::BatchBlockSchurLU{W}, w::Int) where {W}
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
    wi = W + w
    @inbounds for (dblk, sblk) in zip(dest.blocks, src.blocks)
        m, l = size(sblk.L)
        g = size(sblk.U, 2)
        rawL = reinterpret(reshape, Float64, sblk.L)
        rawU = reinterpret(reshape, Float64, sblk.U)
        for k in 1:l
            dblk.piv[k] = sblk.piv[w, k]
            for i in 1:m
                dblk.Lr[i, k] = rawL[w, i, k]
                dblk.Li[i, k] = rawL[wi, i, k]
            end
        end
        for j in 1:g, i in 1:l
            dblk.Ur[j, i] = rawU[w, i, j]
            dblk.Ui[j, i] = rawU[wi, i, j]
        end
    end
    extract_lane!(dest.lu, src.lu, w)
    return dest
end
