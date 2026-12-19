# Read local Jacobian blocks from the interpreter tape. A zero slot is a
# structural zero. The plan depends only on the instruction sequence, never
# on a numerical evaluation at the current parameters.
struct SchurTapePlan
    slots::Matrix{Int}
    single::Union{Nothing,Matrix{NTuple{2,Int}}}
end

function SchurTapePlan(layout, seq::ModelKit.InstructionSequence)
    groups, globals = layout
    K = length(groups)
    slots = zeros(Int, 3K, 3K)
    for (r, c, k) in seq.U_rc_assignments
        slots[r, c] = k
    end
    # In some systems just one row in each triple has a global entry.
    # Cache its tape address and row. Retain the general map for other systems.
    single = Matrix{NTuple{2,Int}}(undef, K, K)
    for (i, (a, b, c)) in enumerate(groups), (j, g) in enumerate(globals)
        ia, ib, ic = slots[a, g], slots[b, g], slots[c, g]
        (ia > 0) + (ib > 0) + (ic > 0) == 1 || return SchurTapePlan(slots, nothing)
        single[j, i] = ia > 0 ? (ia, a) : ib > 0 ? (ib, b) : (ic, c)
    end
    SchurTapePlan(slots, single)
end

struct SchurTape{W}
    tape::Vector{ComplexVec{W}}
    plan::SchurTapePlan
end

Base.@propagate_inbounds function Base.getindex(A::SchurTape{W}, r::Int, c::Int) where {W}
    k = A.plan.slots[r, c]
    iszero(k) ? zero(ComplexVec{W}) : A.tape[k]
end

@inline function _pivoted_entry(z::ComplexVec{W}, piv, r, i, row) where {W}
    ComplexVec{W}(
        ntuple(w -> @inbounds(ifelse(piv[w, r, i] == row, z.r[w], 0.0)), Val(W)),
        ntuple(w -> @inbounds(ifelse(piv[w, r, i] == row, z.i[w], 0.0)), Val(W)),
    )
end

@inline function _schur_mul(a::ComplexVec{W}, b::ComplexVec{W}, order::Val) where {W}
    values = ntuple(w -> _schur_multiplier(a.r[w], a.i[w], b.r[w], b.i[w], order), Val(W))
    ComplexVec{W}(ntuple(w -> values[w][1], Val(W)), ntuple(w -> values[w][2], Val(W)))
end

@inline function _choose_lanes(mask, x::NTuple{W}, y::NTuple{W}) where {W}
    ntuple(w -> ifelse(mask[w], x[w], y[w]), Val(W))
end

@inline function _choose_lanes(mask, x::ComplexVec{W}, y::ComplexVec{W}) where {W}
    ComplexVec{W}(_choose_lanes(mask, x.r, y.r), _choose_lanes(mask, x.i, y.i))
end

@inline function _schur_local_pivots!(F::BatchSchurLU{W}, A, i, a, b, c, h, k) where {W}
    # Same two partial pivots and tie rules as _schur_elim32. Return false
    # before either division if any lane needs the scalar safety checks.
    @inbounds begin
        x, y, z = A[a, h], A[b, h], A[c, h]
        u, v, t = A[a, k], A[b, k], A[c, k]
        sa, sb, sc = abs2(x), abs2(y), abs2(z)
        mb = ntuple(w -> sb[w] > sa[w], Val(W))
        sab = _choose_lanes(mb, sb, sa)
        mc = ntuple(w -> sc[w] > sab[w], Val(W))
        s = _choose_lanes(mc, sc, sab)
        all(d -> 1e-290 < d < 1e290, s) || return false
        x, y = _choose_lanes(mb, y, x), _choose_lanes(mb, x, y)
        x, z = _choose_lanes(mc, z, x), _choose_lanes(mc, x, z)
        u, v = _choose_lanes(mb, v, u), _choose_lanes(mb, u, v)
        u, t = _choose_lanes(mc, t, u), _choose_lanes(mc, u, t)
        ip = ComplexVec{W}(ModelKit._vdiv(x.r, s), ModelKit._vdiv(ModelKit._vneg(x.i), s))
        m = _schur_mul(y, ip, Val(false))
        n = _schur_mul(z, ip, Val(true))
        q, r = _fnmadd(m, u, v), _fnmadd(n, u, t)
        sq0, sr = abs2(q), abs2(r)
        sw = ntuple(w -> sr[w] > sq0[w], Val(W))
        sq = _choose_lanes(sw, sr, sq0)
        su, sv, st = abs2(u), abs2(v), abs2(t)
        for w = 1:W
            scale = max(su[w], sv[w], st[w])
            (1e-290 < sq[w] < 1e290 && scale * (32eps())^2 < sq[w]) || return false
        end
        q, r = _choose_lanes(sw, r, q), _choose_lanes(sw, q, r)
        iq = ComplexVec{W}(ModelKit._vdiv(q.r, sq), ModelKit._vdiv(ModelKit._vneg(q.i), sq))
        F.ip[i], F.iq[i] = ip, iq
        F.m[i], F.n_mul[i] = _choose_lanes(sw, n, m), _choose_lanes(sw, m, n)
        F.t[i] = u
        F.w_mul[i] = _schur_mul(r, iq, Val(true))
        for w = 1:W
            pa, pb = ifelse(mb[w], b, a), ifelse(mb[w], a, b)
            pa, pc = ifelse(mc[w], c, pa), ifelse(mc[w], pa, c)
            F.piv[w, 1, i] = pa
            F.piv[w, 2, i] = ifelse(sw[w], pc, pb)
            F.piv[w, 3, i] = ifelse(sw[w], pb, pc)
        end
    end
    true
end

function _factor_schur_tape!(F::BatchSchurLU{W}, A::SchurTape{W}) where {W}
    K, piv, single, S = F.K, F.piv, A.plan.single, F.lu.M
    @inbounds for i = 1:K
        a, b, c, h, k = F.groups[i]
        _schur_local_pivots!(F, A, i, a, b, c, h, k) || return false
        mv, nv, wv = F.m[i], F.n_mul[i], F.w_mul[i]
        for j = 1:K
            if single === nothing
                g = F.globals[j]
                aa, ab, ac = A[a, g], A[b, g], A[c, g]
                av = _gather3(aa, ab, ac, piv, 1, i, a, b)
                bv = _gather3(aa, ab, ac, piv, 2, i, a, b)
                cv = _gather3(aa, ab, ac, piv, 3, i, a, b)
            else
                address, row = single[j, i]
                z = A.tape[address]
                av = _pivoted_entry(z, piv, 1, i, row)
                bv = _pivoted_entry(z, piv, 2, i, row)
                cv = _pivoted_entry(z, piv, 3, i, row)
            end
            bb = _fnmadd(mv, av, bv)
            F.u1[j, i] = av
            F.u2[j, i] = bb
            S[i, j] = _fnmadd(wv, bb, _fnmadd(nv, av, cv))
        end
    end
    _factorize_batch_split_inplace!(F.lu)
    all(F.lu.nonsingular) || return false
    fill!(F.fallback, false)
    fill!(F.nonsingular, true)
    true
end
