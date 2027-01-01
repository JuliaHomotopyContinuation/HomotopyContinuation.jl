# 8-wide SIMD batched Float64 Krawczyk certification (`CDiskVec8`) for endgame endpoints.
#
# As lanes retire at `t = 0`, each lane stages its freshly factored `SolverLU` inverse
# (dense `C`, or reduced Schur factors `Sinv + J21` for `ConstRowSchurLU`, or block-Schur
# factors for `BlockSchurLU`). Once 8 endpoints accumulate (or on chunk flush), all 8
# `eval_ball(F)` and `eval_ball(J)` evaluations execute in two fused 8-wide `CDiskVec8`
# passes, followed by lane-local Krawczyk contraction tests. Any lane that does not certify
# on attempt 1 returns `lane_certs[w] === nothing` for transparent scalar + Arb fallback.

@noinline function _make_batch_cert_state(c::CertifyCache)::_BatchCertState
    n = length(c.u)
    np = length(c.pd)
    P = certification_system(c.F)
    tapes8 = ModelKit.build_tapes(P.cache, Vector{CDiskVec8})
    sw = c.schur_work
    mode = if sw === nothing
        UInt8(0)
    elseif sw.tag == LU_CONST_ROW
        UInt8(1)
    elseif sw.tag == LU_BLOCK_SCHUR
        UInt8(2)
    else
        UInt8(0)
    end
    W = _CERT_BATCH_W
    Cs = mode == UInt8(0) ? [Matrix{ComplexF64}(undef, n, n) for _ in 1:W] : Matrix{ComplexF64}[]
    Cas = mode == UInt8(0) ? [Matrix{Float64}(undef, n, n) for _ in 1:W] : Matrix{Float64}[]
    Sinvs = Matrix{ComplexF64}[]
    Sinvas = Matrix{Float64}[]
    J21s = Matrix{ComplexF64}[]
    J21as = Matrix{Float64}[]
    bs_works = _BlockSchurCertWork[]
    if mode == UInt8(1)
        wcr = (sw::_SchurCertWork).cr::_ConstRowCertWork
        Sinvs = [Matrix{ComplexF64}(undef, wcr.m, wcr.m) for _ in 1:W]
        Sinvas = [Matrix{Float64}(undef, wcr.m, wcr.m) for _ in 1:W]
        J21s = [Matrix{ComplexF64}(undef, wcr.m, wcr.k) for _ in 1:W]
        J21as = [Matrix{Float64}(undef, wcr.m, wcr.k) for _ in 1:W]
    elseif mode == UInt8(2)
        bs = c.LU.block_schur::LA.BlockSchurLU
        bs_works = _BlockSchurCertWork[
            (@cold _make_block_schur_work(bs)::Union{Nothing, _BlockSchurCertWork})::_BlockSchurCertWork
                for _ in 1:W
        ]
    end
    return _BatchCertState(
        n, mode, tapes8,
        Vector{CDiskVec8}(undef, n),
        Vector{CDiskVec8}(undef, n),
        Matrix{CDiskVec8}(undef, n, n),
        Vector{CDiskVec8}(undef, np),
        false,
        Vector{ComplexF64}(undef, np),
        [Vector{ComplexF64}(undef, n) for _ in 1:W],
        [Vector{CDisk}(undef, n) for _ in 1:W],
        [Vector{Float64}(undef, n) for _ in 1:W],
        Cs, Cas, Sinvs, Sinvas, J21s, J21as, bs_works,
        fill(false, W),
        Vector{Union{Nothing, SolutionCertificate}}(nothing, W),
        fill(NaN, W),
        fill(NaN, W),
    )
end

@inline function _batch_cert_state!(c::CertifyCache)::Union{Nothing, _BatchCertState}
    (WASM_BUILD || c.overdet !== nothing) && return nothing
    bc = c.batch_cert
    bc === nothing && (bc = c.batch_cert = _make_batch_cert_state(c))
    return bc
end

# Stage one retired endpoint into lane `w` (`1 <= w <= 8`) while `reuse_lu` is hot.
# Returns `false` if the factor cannot be staged (caller falls back to scalar path).
function _batch_cert_stage!(
        bc::_BatchCertState, c::CertifyCache, w::Int,
        x::Vector{ComplexF64}, reuse_lu::SolverLU
    )::Bool
    LA.compatible_solver_lu(reuse_lu, c.LU) || return false
    mode = bc.mode
    if mode == UInt8(0)
        _certify_inverse_into!(bc.Cs[w], c, reuse_lu)
        all(isfinite, bc.Cs[w]) || return false
    elseif mode == UInt8(1)
        reuse_lu.tag == LU_CONST_ROW || return false
        cr = reuse_lu.const_row::LA.ConstRowSchurLU
        (
            @cold _const_row_prepare_into!(
                bc.Sinvs[w], bc.Sinvas[w], bc.J21s[w], bc.J21as[w],
                cr, c.struct_inv::LA.StructInvWork
            )::Bool
        ) || return false
    else
        reuse_lu.tag == LU_BLOCK_SCHUR || return false
        bs = reuse_lu.block_schur::LA.BlockSchurLU
        (@cold _block_schur_prepare!(bc.bs_works[w], bs, c.struct_inv::LA.StructInvWork)::Bool) ||
            return false
    end
    copyto!(bc.xs[w], x)
    return true
end

@inline function _sync_batch_cert_params!(
        bc::_BatchCertState, p::Union{Nothing, Vector{ComplexF64}}
    )::Vector{CDiskVec8}
    p === nothing && return bc.p8
    np = length(p)
    same = bc.p8_valid && length(bc.p_snap) == np
    if same
        @inbounds for i in 1:np
            if p[i] !== bc.p_snap[i]
                same = false
                break
            end
        end
    end
    if !same
        @inbounds for i in 1:np
            pi = p[i]
            bc.p_snap[i] = pi
            bc.p8[i] = CDiskVec8(CDisk(pi))
        end
        bc.p8_valid = true
    end
    return bc.p8
end

@inline function _pack_batch_cert_x_point!(
        xb8::Vector{CDiskVec8}, xs::Vector{Vector{ComplexF64}}, m::Int
    )
    n = length(xb8)
    z0 = ntuple(_ -> 0.0, Val(_CERT_BATCH_W))
    x1 = xs[1]
    x2 = m >= 2 ? xs[2] : x1
    x3 = m >= 3 ? xs[3] : x1
    x4 = m >= 4 ? xs[4] : x1
    x5 = m >= 5 ? xs[5] : x1
    x6 = m >= 6 ? xs[6] : x1
    x7 = m >= 7 ? xs[7] : x1
    x8 = m >= 8 ? xs[8] : x1
    @inbounds for i in 1:n
        a1 = x1[i]; a2 = x2[i]; a3 = x3[i]; a4 = x4[i]
        a5 = x5[i]; a6 = x6[i]; a7 = x7[i]; a8 = x8[i]
        xb8[i] = CDiskVec8(
            (real(a1), real(a2), real(a3), real(a4), real(a5), real(a6), real(a7), real(a8)),
            (imag(a1), imag(a2), imag(a3), imag(a4), imag(a5), imag(a6), imag(a7), imag(a8)),
            z0,
        )
    end
    return nothing
end

@inline function _pack_batch_cert_x_box!(
        xb8::Vector{CDiskVec8}, xs::Vector{Vector{ComplexF64}},
        εs::Vector{Vector{Float64}}, lane_ok::Vector{Bool}, m::Int, ref_w::Int
    )
    n = length(xb8)
    x_ref = xs[ref_w]; e_ref = εs[ref_w]
    x1 = (1 <= m && lane_ok[1]) ? xs[1] : x_ref; e1 = (1 <= m && lane_ok[1]) ? εs[1] : e_ref
    x2 = (2 <= m && lane_ok[2]) ? xs[2] : x_ref; e2 = (2 <= m && lane_ok[2]) ? εs[2] : e_ref
    x3 = (3 <= m && lane_ok[3]) ? xs[3] : x_ref; e3 = (3 <= m && lane_ok[3]) ? εs[3] : e_ref
    x4 = (4 <= m && lane_ok[4]) ? xs[4] : x_ref; e4 = (4 <= m && lane_ok[4]) ? εs[4] : e_ref
    x5 = (5 <= m && lane_ok[5]) ? xs[5] : x_ref; e5 = (5 <= m && lane_ok[5]) ? εs[5] : e_ref
    x6 = (6 <= m && lane_ok[6]) ? xs[6] : x_ref; e6 = (6 <= m && lane_ok[6]) ? εs[6] : e_ref
    x7 = (7 <= m && lane_ok[7]) ? xs[7] : x_ref; e7 = (7 <= m && lane_ok[7]) ? εs[7] : e_ref
    x8 = (8 <= m && lane_ok[8]) ? xs[8] : x_ref; e8 = (8 <= m && lane_ok[8]) ? εs[8] : e_ref
    @inbounds for i in 1:n
        a1 = x1[i]; a2 = x2[i]; a3 = x3[i]; a4 = x4[i]
        a5 = x5[i]; a6 = x6[i]; a7 = x7[i]; a8 = x8[i]
        xb8[i] = CDiskVec8(
            (real(a1), real(a2), real(a3), real(a4), real(a5), real(a6), real(a7), real(a8)),
            (imag(a1), imag(a2), imag(a3), imag(a4), imag(a5), imag(a6), imag(a7), imag(a8)),
            (e1[i], e2[i], e3[i], e4[i], e5[i], e6[i], e7[i], e8[i]),
        )
    end
    return nothing
end

# Evaluate Krawczyk certification for `m` staged lanes (`1 <= m <= 8`) in two 8-wide SIMD
# `CDiskVec8` passes. Populates `bc.lane_certs[1:m]`, `bc.lane_res[1:m]`, `bc.lane_cond[1:m]`.
function _batch_cert_eval!(
        bc::_BatchCertState, c::CertifyCache, m::Int,
        p::Union{Nothing, Vector{ComplexF64}}, real_system::Bool
    )
    n = bc.n
    mode = bc.mode
    p_eval = _sync_batch_cert_params!(bc, p)

    # 1. 8-wide SIMD `F(x̃)`
    _pack_batch_cert_x_point!(bc.xb8, bc.xs, m)
    ModelKit.execute!(bc.rb8, bc.tapes8.eval, bc.xb8, p_eval)

    # 2. Per-lane `Δb = C * F(x̃)` and `ε`
    first_ok = 0
    @inbounds for w in 1:m
        bc.lane_certs[w] = nothing
        bc.lane_res[w] = NaN
        bc.lane_cond[w] = NaN
        res = 0.0
        for i in 1:n
            d = lane(bc.rb8[i], w)
            c.rb[i] = d
            a = abs(d.m)
            a > res && (res = a)
        end
        bc.lane_res[w] = res
        xw = bc.xs[w]
        Δbw = bc.Δbs[w]
        εw = bc.εs[w]
        ok = if mode == UInt8(0)
            _point_ball_mul!(Δbw, bc.Cs[w], bc.Cas[w], c.rb, c.Δ, c.kv_v, c.e)
            ok_e = true
            for i in 1:n
                e = BALL_INFLATION * max(disk_mag(Δbw[i]), eps() * abs(xw[i]), floatmin(Float64))
                if !(isfinite(e) && e > 0)
                    ok_e = false
                    break
                end
                εw[i] = e
            end
            ok_e
        elseif mode == UInt8(1)
            wcr = (c.schur_work::_SchurCertWork).cr::_ConstRowCertWork
            cr = c.LU.const_row::LA.ConstRowSchurLU
            @cold _const_row_delta!(
                Δbw, εw, wcr, cr.spec,
                bc.Sinvs[w], bc.Sinvas[w], bc.J21s[w], bc.J21as[w],
                c.rb, xw
            )::Bool
        else
            bs = c.LU.block_schur::LA.BlockSchurLU
            @cold _block_schur_delta!(Δbw, εw, bc.bs_works[w], bs, c.rb, xw)::Bool
        end
        bc.lane_ok[w] = ok
        (ok && first_ok == 0) && (first_ok = w)
    end
    first_ok == 0 && return nothing

    # 3. 8-wide SIMD `J(X)`
    _pack_batch_cert_x_box!(bc.xb8, bc.xs, bc.εs, bc.lane_ok, m, first_ok)
    ModelKit.evaluate_and_jacobian!(nothing, bc.Jb8, bc.tapes8, bc.xb8, p_eval)

    # 4. Per-lane Krawczyk contraction test + certificate assembly
    Jb8 = bc.Jb8
    J = c.J
    x₁ = c.x₁
    row = c.row
    if mode == UInt8(1)
        @cold _batch_cert_finish_const_row!(bc, c, m, real_system)::Nothing
        return nothing
    elseif mode == UInt8(2)
        @cold _batch_cert_finish_block_schur!(bc, c, m, real_system)::Nothing
        return nothing
    end
    @inbounds for w in 1:m
        bc.lane_ok[w] || continue
        for idx in eachindex(J)
            J[idx] = lane(Jb8[idx], w)
        end
        xw = bc.xs[w]
        Δbw = bc.Δbs[w]
        εw = bc.εs[w]
        copyto!(c.C, bc.Cs[w])
        copyto!(c.Ca, bc.Cas[w])
        if _ball_krawczyk_rows!(c, εw, false)
            cert, is_r = _finalize_krawczyk_box!(x₁, xw, Δbw, row, εw, real_system)
            if cert
                uniq = CDisk[CDisk(xw[i], εw[i]) for i in 1:n]
                bc.lane_certs[w] = SolutionCertificate(
                    0, true, is_r, 53,
                    ComplexF64[b.m for b in x₁], copy(x₁), uniq
                )
                bc.lane_cond[w] = max(1.0, _matrix_opnorm1(c.Ja) * _matrix_opnorm1(c.Ca))
            end
        end
    end
    return nothing
end

@noinline function _batch_cert_finish_const_row!(
        bc::_BatchCertState, c::CertifyCache, m::Int, real_system::Bool
    )::Nothing
    n = bc.n
    Jb8 = bc.Jb8
    J = c.J
    x₁ = c.x₁
    row = c.row
    wcr = (c.schur_work::_SchurCertWork).cr::_ConstRowCertWork
    cr = c.LU.const_row::LA.ConstRowSchurLU
    spec = cr.spec
    const_rows, nl_rows = spec.const_rows, spec.nl_rows
    all_const_same = wcr.const_valid
    if all_const_same
        @inbounds for j in 1:n, i in 1:wcr.k
            if Jb8[const_rows[i], j] !== CDiskVec8(wcr.J_const_snap[i, j])
                all_const_same = false
                break
            end
        end
    end
    @inbounds for w in 1:m
        bc.lane_ok[w] || continue
        if all_const_same
            for j in 1:n, r in 1:wcr.m
                ri = nl_rows[r]
                J[ri, j] = lane(Jb8[ri, j], w)
            end
        else
            for idx in eachindex(J)
                J[idx] = lane(Jb8[idx], w)
            end
        end
        xw = bc.xs[w]
        Δbw = bc.Δbs[w]
        εw = bc.εs[w]
        if _const_row_krawczyk_rows!(
                row, wcr, spec,
                bc.Sinvs[w], bc.Sinvas[w], bc.J21s[w], bc.J21as[w],
                J, εw, all_const_same
            )
            cert, is_r = _finalize_krawczyk_box!(x₁, xw, Δbw, row, εw, real_system)
            if cert
                uniq = CDisk[CDisk(xw[i], εw[i]) for i in 1:n]
                bc.lane_certs[w] = SolutionCertificate(
                    0, true, is_r, 53,
                    ComplexF64[b.m for b in x₁], copy(x₁), uniq
                )
                anorm = maximum(wcr.col_l1; init = 0.0)
                bc.lane_cond[w] = max(1.0, anorm * _const_row_cinv_norm1(wcr, spec, bc.Sinvas[w], bc.J21as[w]))
            end
        end
    end
    return nothing
end

@noinline function _batch_cert_finish_block_schur!(
        bc::_BatchCertState, c::CertifyCache, m::Int, real_system::Bool
    )::Nothing
    Jb8 = bc.Jb8
    J = c.J
    x₁ = c.x₁
    row = c.row
    bs = c.LU.block_schur::LA.BlockSchurLU
    n = bc.n
    @inbounds for w in 1:m
        bc.lane_ok[w] || continue
        for idx in eachindex(J)
            J[idx] = lane(Jb8[idx], w)
        end
        xw = bc.xs[w]
        Δbw = bc.Δbs[w]
        εw = bc.εs[w]
        wbs = bc.bs_works[w]
        if _block_schur_krawczyk_rows!(row, wbs, bs, J, εw)
            cert, is_r = _finalize_krawczyk_box!(x₁, xw, Δbw, row, εw, real_system)
            if cert
                uniq = CDisk[CDisk(xw[i], εw[i]) for i in 1:n]
                bc.lane_certs[w] = SolutionCertificate(
                    0, true, is_r, 53,
                    ComplexF64[b.m for b in x₁], copy(x₁), uniq
                )
                anorm = maximum(wbs.col_l1; init = 0.0)
                bc.lane_cond[w] = max(1.0, anorm * _block_schur_cinv_norm1(wbs, bs))
            end
        end
    end
    return nothing
end
