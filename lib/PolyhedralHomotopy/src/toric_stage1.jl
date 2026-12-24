# WP-SS7: Isometric Cell-Local Kantorovich Stage-1 Duplicate/Retrack Engine
# and Direct `solve(::ToricHomotopy, starts; ...)` Unscaling Driver.

struct _ToricCellDupCache
    sc_dd::_ToricScratch{ComplexDF64}
    u::Vector{ComplexF64}
    U::Matrix{ComplexF64}
    LU::SolverLU
    Δ::Vector{ComplexF64}
    y::Vector{ComplexF64}
    v::Vector{ComplexF64}
    s::Vector{ComplexF64}
    u2::Vector{ComplexF64}
    zd::Vector{ComplexDF64}
    ud::Vector{ComplexDF64}
    w::Vector{Float64}
    phases::Matrix{ComplexF64}
end

function _ToricCellDupCache(H::ToricHomotopy)
    n = H.table.n
    return _ToricCellDupCache(
        _ToricScratch(ComplexDF64, H.table),
        zeros(ComplexF64, n),
        zeros(ComplexF64, n, n),
        homotopy_lu(H, n),
        zeros(ComplexF64, n),
        zeros(ComplexF64, n),
        zeros(ComplexF64, n),
        zeros(ComplexF64, n),
        zeros(ComplexF64, n),
        zeros(ComplexDF64, n),
        zeros(ComplexDF64, n),
        ones(Float64, n),
        _probe_phases(n),
    )
end

@inline function _toric_cell_dd_newton_step!(
        dc::_ToricCellDupCache, H::ToricHomotopy,
        z::Vector{ComplexF64}, one_f64::ComplexF64, one_dd::ComplexDF64
    )
    n = length(z)
    _eval_toric_scalar!(dc.u, dc.U, H, H.scratch_f64, z, one_f64)
    LinearAlgebra.issuccess(factorize!(dc.LU, dc.U)) || return false
    @inbounds for j in 1:n
        dc.zd[j] = ComplexDF64(z[j])
    end
    _eval_toric_scalar!(dc.ud, nothing, H, dc.sc_dd, dc.zd, one_dd)
    @inbounds for i in 1:n
        dc.u[i] = ComplexF64(dc.ud[i])
    end
    LinearAlgebra.ldiv!(dc.Δ, dc.LU, dc.u)
    return true
end

# Refine cell-local endpoint `z` at s = 1.0 (c = 0.0) in O(1)-conditioned cell coordinates
# and compute cell-local Kantorovich NewtonEstimate(β, ω, safety) with weights w_j = max(|z_j|, 1e-8).
function _toric_cell_newton_estimate!(
        dc::_ToricCellDupCache,
        H::ToricHomotopy,
        cid::Int,
        z::Vector{ComplexF64},
        w_out::Vector{Float64};
        refine::Int = 3,
        probes::Int = 2,
        ρ::Float64 = 1.0e-4,
        safety::Float64 = 4.0,
    )
    H.active_cell[] = Int32(cid)
    n = length(z)
    @inbounds for j in 1:n
        w_out[j] = max(abs(z[j]), 1.0e-8)
    end
    one_f64 = ComplexF64(1.0, 0.0)
    one_dd = one(ComplexDF64)
    prev = Inf
    for _ in 1:max(refine, 1)
        _toric_cell_dd_newton_step!(dc, H, z, one_f64, one_dd) || return NewtonEstimate(Inf, Inf, Inf, 0.0)
        nrm = wnorm(dc.Δ, w_out)
        (isfinite(nrm) && nrm < prev) || break
        @inbounds for j in 1:n
            z[j] -= dc.Δ[j]
            w_out[j] = max(abs(z[j]), 1.0e-8)
        end
        nrm <= 1.0e-10 && break
        prev = nrm
    end
    # Final residual & LU at refined z
    _toric_cell_dd_newton_step!(dc, H, z, one_f64, one_dd) || return NewtonEstimate(Inf, Inf, Inf, 0.0)
    nrm_final = wnorm(dc.Δ, w_out)
    β = nrm_final + 4 * eps() * wnorm(z, w_out)

    _eval_toric_scalar!(dc.u, nothing, H, H.scratch_f64, z, one_f64)
    ω = 0.0
    for k in 1:probes
        @inbounds for j in 1:n
            δ = ρ * w_out[j] * probe_phase(dc.phases, j, k)
            dc.y[j] = z[j] + δ
            dc.v[j] = z[j] - δ
        end
        _eval_toric_scalar!(dc.s, nothing, H, H.scratch_f64, dc.y, one_f64)
        _eval_toric_scalar!(dc.u2, nothing, H, H.scratch_f64, dc.v, one_f64)
        @inbounds for i in 1:n
            dc.s[i] = dc.s[i] + dc.u2[i] - 2 * dc.u[i]
        end
        LinearAlgebra.ldiv!(dc.Δ, dc.LU, dc.s)
        ω = max(ω, wnorm(dc.Δ, w_out) / ρ^2)
    end
    (isfinite(β) && isfinite(ω)) || return NewtonEstimate(Inf, Inf, Inf, 0.0)
    return NewtonEstimate(β, ω, safety)
end

# Isometric cell-local Kantorovich convergence & cross-cell duplicate detector:
# Compares pairs (i, k) across distinct binary gauges via exact `ldexp(z_k[j], e_{C_k, j} - e_{C_i, j})`.
function _toric_gauged_duplicates!(
        records::Vector{PathRecord},
        H::ToricHomotopy,
        dc::_ToricCellDupCache,
    )
    N = length(records)
    n = H.table.n
    cell_e = H.cell_e
    cell_of_path = H.cell_of_path

    ok = Int[i for i in 1:N if is_success(records[i])]
    M = length(ok)
    M == 0 && return Vector{Int}[], Int[]

    ests = Vector{NewtonEstimate}(undef, M)
    ws = [Vector{Float64}(undef, n) for _ in 1:M]
    cids = Vector{Int}(undef, M)
    log2_y = Matrix{Float64}(undef, n, M)
    max_log2_y = Vector{Float64}(undef, M)
    unconverged = Int[]
    conv = Int[]

    for idx in 1:M
        p_idx = ok[idx]
        cid = Int(cell_of_path[p_idx])
        cids[idx] = cid
        r = records[p_idx]
        est = _toric_cell_newton_estimate!(dc, H, cid, r.x, ws[idx])
        ests[idx] = est
        if is_converged(est)
            push!(conv, idx)
            ml = -Inf
            @inbounds for j in 1:n
                lj = log2(max(abs(r.x[j]), 1.0e-300)) + Float64(cell_e[j, cid])
                log2_y[j, idx] = lj
                lj > ml && (ml = lj)
            end
            max_log2_y[idx] = ml
        else
            push!(unconverged, p_idx)
        end
    end

    # O(N log N) sweep-line prefilter on max_j log2(|y_j|):
    # Two endpoints converging to the same y* must agree on log2(||y*||_∞) within << 1 bit.
    sort!(conv; by = k -> max_log2_y[k])
    parent = collect(1:M)
    unsure_set = Set{Int}(unconverged)
    nc = length(conv)
    @inbounds for a in 1:(nc - 1)
        ia = conv[a]
        ma = max_log2_y[ia]
        za = records[ok[ia]].x
        wa = ws[ia]
        ea = ests[ia]
        ca = cids[ia]
        for b in (a + 1):nc
            ib = conv[b]
            max_log2_y[ib] - ma > 2.0 && break
            zb = records[ok[ib]].x
            cb = cids[ib]
            # Fast per-coordinate log2 rejection when neither coordinate is near float64 noise
            far = false
            for j in 1:n
                if min(abs(za[j]), abs(zb[j])) > 1.0e-4 && abs(log2_y[j, ia] - log2_y[j, ib]) > 2.0
                    far = true
                    break
                end
            end
            far && continue
            wb = ws[ib]
            eb = ests[ib]
            # Exact isometric binary gauge map Φ_{C_a}^{-1}(Φ_{C_b}(z_b)) and reverse
            da = 0.0
            scale_ba = 0.0
            db = 0.0
            scale_ab = 0.0
            for j in 1:n
                Δe = cell_e[j, cb] - cell_e[j, ca]
                zb_in_a = _ldexp_complex(zb[j], Δe)
                za_in_b = _ldexp_complex(za[j], -Δe)
                dj_a = abs(zb_in_a - za[j]) / wa[j]
                dj_a > da && (da = dj_a)
                sb_a = _ldexp_exact(wb[j], Δe) / wa[j]
                sb_a > scale_ba && (scale_ba = sb_a)
                dj_b = abs(za_in_b - zb[j]) / wb[j]
                dj_b > db && (db = dj_b)
                sa_b = _ldexp_exact(wa[j], -Δe) / wb[j]
                sa_b > scale_ab && (scale_ab = sa_b)
            end
            r_b_in_a = eb.r₋ * scale_ba
            r_a_in_b = ea.r₋ * scale_ab
            distinct = (isfinite(da) && isfinite(r_b_in_a) && da > ea.r₋ + r_b_in_a) ||
                (isfinite(db) && isfinite(r_a_in_b) && db > eb.r₋ + r_a_in_b)
            same = (isfinite(da) && isfinite(r_b_in_a) && da + r_b_in_a <= ea.r₊) ||
                (isfinite(db) && isfinite(r_a_in_b) && db + r_a_in_b <= eb.r₊)
            if same && !distinct
                uf_union!(parent, ia, ib)
            elseif !distinct
                push!(unsure_set, ok[ia])
                push!(unsure_set, ok[ib])
            end
        end
    end

    groups = Dict{Int, Vector{Int}}()
    for idx in 1:M
        root = uf_find(parent, idx)
        push!(get!(groups, root, Int[]), ok[idx])
    end
    conflicts = Vector{Int}[sort!(g) for g in values(groups) if length(g) > 1]
    sort!(conflicts; by = first)
    return conflicts, sort!(collect(unsure_set))
end

# Retrack a single gauged ToricHomotopy path with optional local complex detour fallback
function _retrack_toric_path!(
        T::Tracker,
        r::PathRecord,
        x0::ToricStartPoint,
        stage_idx::Int,
        detours::DetourOptions,
        scale::Vector{Float64},
    )
    set_active_start!(T.homotopy, x0)
    copyto!(T.s, scale)
    pr = track(T, x0; from = 1.0, to = 0.0)
    push!(r.attempts, pr)
    if is_success(pr)
        r.status = :success
        r.kind = :regular
        r.x .= pr.x
        r.x_ext = pr.x_ext
        r.stage = stage_idx
        return true
    end
    if detours.mode !== :none && pr.t > 0.01 && pr.t < 0.99
        c_star = clamp(1.0 - pr.t, 1.0e-4, 1.0 - 1.0e-4)
        c_chk, x_chk = if pr.chk_x !== nothing && isfinite(pr.chk_t)
            cc = 1.0 - pr.chk_t
            (c_star + 1.0e-4 < cc <= 1.0 + 1.0e-12) ? (min(1.0, cc), pr.chk_x) : (1.0, x0)
        else
            (1.0, x0)
        end
        δ_im = clamp(max(c_chk - c_star, 0.02), 5.0e-4, 0.15)
        for sgn in (1.0, -1.0)
            set_active_start!(T.homotopy, x0)
            res_det = _try_local_bypass(
                T, x_chk, c_chk, c_star, sgn * δ_im, 0.0;
                max_chords = detours.max_chords
            )
            if res_det !== nothing
                pr_d, _ = res_det
                push!(r.attempts, pr_d)
                r.status = :success
                r.kind = :regular
                r.x .= pr_d.x
                r.x_ext = pr_d.x_ext
                r.stage = stage_idx
                return true
            end
        end
    end
    return false
end

@noinline function _unscale_toric_qd!(r::PathRecord, ec::AbstractVector{Int})
    y_qd = _ldexp_vec(r.x_ext::Vector{ComplexQD}, ec)
    @inbounds for j in 1:length(y_qd)
        r.x[j] = ComplexF64(y_qd[j])
    end
    r.x_ext = y_qd
    return nothing
end

# 106-bit ComplexDF64 polish in each cell's O(1) z-gauge (when |e_cell| >= 16 or x_ext !== nothing),
# followed by bit-exact `_ldexp_vec` unscaling into shared y-coordinates (skipped for cells
# in `skip_unscale_cells` that carry their binary gauge into Stage 2).
function _polish_and_unscale_toric_records!(
        records::Vector{PathRecord},
        H::ToricHomotopy,
        dc::_ToricCellDupCache;
        skip_unscale_cells::Union{Nothing, BitVector} = nothing,
    )
    n = H.table.n
    cell_e = H.cell_e
    cell_of_path = H.cell_of_path
    one_f64 = ComplexF64(1.0, 0.0)
    one_dd = one(ComplexDF64)
    z_f64 = Vector{ComplexF64}(undef, n)

    for r in records
        is_success(r) || continue
        cid = Int(cell_of_path[r.start])
        skip_unscale = skip_unscale_cells !== nothing && skip_unscale_cells[cid]
        ec = @view cell_e[:, cid]
        max_e = 0
        @inbounds for j in 1:n
            ae = abs(ec[j])
            ae > max_e && (max_e = ae)
        end
        if r.x_ext isa Vector{ComplexQD}
            skip_unscale || Base.inferencebarrier(_unscale_toric_qd!)(r, ec)
        elseif r.x_ext !== nothing || max_e >= 16
            H.active_cell[] = Int32(cid)
            z_dd = r.x_ext !== nothing ? ComplexDF64.(r.x_ext) : ComplexDF64.(r.x)
            @inbounds for j in 1:n
                z_f64[j] = ComplexF64(z_dd[j])
            end
            _eval_toric_scalar!(dc.u, dc.U, H, H.scratch_f64, z_f64, one_f64)
            if LinearAlgebra.issuccess(factorize!(dc.LU, dc.U))
                _eval_toric_scalar!(dc.ud, nothing, H, dc.sc_dd, z_dd, one_dd)
                res_cur = maximum(i -> Float64(abs(dc.ud[i])), 1:n; init = 0.0)
                z_try = Vector{ComplexDF64}(undef, n)
                for _ in 1:2
                    isfinite(res_cur) && res_cur > 0.0 || break
                    @inbounds for i in 1:n
                        dc.u[i] = ComplexF64(dc.ud[i])
                    end
                    LinearAlgebra.ldiv!(dc.Δ, dc.LU, dc.u)
                    all(isfinite, dc.Δ) || break
                    @inbounds for j in 1:n
                        z_try[j] = z_dd[j] - ComplexDF64(dc.Δ[j])
                    end
                    _eval_toric_scalar!(dc.ud, nothing, H, dc.sc_dd, z_try, one_dd)
                    res_new = maximum(i -> Float64(abs(dc.ud[i])), 1:n; init = Inf)
                    if isfinite(res_new) && res_new < res_cur
                        copyto!(z_dd, z_try)
                        res_cur = res_new
                    else
                        break
                    end
                end
            end
            pt_dd = skip_unscale ? z_dd : _ldexp_vec(z_dd, ec)
            @inbounds for j in 1:n
                r.x[j] = ComplexF64(pt_dd[j])
            end
            if r.x_ext !== nothing || max_e >= 28
                r.x_ext = pt_dd
            end
        elseif max_e > 0 && !skip_unscale
            _ldexp_vec!(r.x, ec)
        end
    end
    return nothing
end

# Unified Stage-1 driver for `ToricHomotopy`:
# - `!H1.has_cell_gauge`: delegates directly to `_solve_core` (zero overhead on unit-torus systems).
# - `H1.has_cell_gauge`: multi-worker 8-wide SIMD `first_pass`, isometric cell-local Kantorovich
#   duplicate/convergence detection + `retrack` (with complex detours), 106-bit DD cell polish,
#   and bit-exact `_ldexp_vec` unscaling into shared `y`-coordinates of `H1.F_generic(y) = 0`.
Base.@nospecializeinfer function _solve_toric_stage1(
        H1::ToricHomotopy,
        @nospecialize(starts::AbstractVector);
        profile::Symbol,
        @nospecialize(options::TrackerOptions),
        @nospecialize(retrack),
        detours::DetourOptions,
        rtol::Float64,
        workers::Int,
        @nospecialize(pool = nothing),
        @nospecialize(batches = nothing),
        @nospecialize(skip_unscale_cells::Union{Nothing, BitVector} = nothing),
    )
    _solve_toric_stage1_impl(
        H1, starts, profile, options, retrack, detours, rtol, workers,
        pool, batches, skip_unscale_cells
    )
end

Base.@nospecializeinfer @noinline function _solve_toric_stage1_impl(
        H1::ToricHomotopy,
        @nospecialize(starts::AbstractVector),
        profile::Symbol,
        @nospecialize(options::TrackerOptions),
        @nospecialize(retrack),
        detours::DetourOptions,
        rtol::Float64,
        workers::Int,
        @nospecialize(pool),
        @nospecialize(batches),
        @nospecialize(skip_unscale_cells),
    )
    if !H1.has_cell_gauge
        return _solve_core(
            H1, starts; targets = :regular, profile, options, retrack,
            verify = :none, certify = :none, endgame = nothing, detours,
            expected = length(starts), rtol, workers, pool, batches
        )
    end
    N = length(starts)
    seconds = Dict{Symbol, Float64}(
        :first => 0.0, :retrack => 0.0, :verify => 0.0,
        :endgame => 0.0, :certify => 0.0
    )
    if N == 0
        return SolveResult(
            PathRecord[], Vector{Int}[], Int[], 0, Int[], seconds,
            nothing, nothing, SingularCluster[], :none, :regular
        )
    end

    n_sys = H1.table.n
    nw = max(1, min(workers, Threads.nthreads(:default), N))
    if pool === nothing
        homotopy_lu(H1, n_sys, n_sys)
        scale = compute_scale!(zeros(Float64, n_sys), starts)
        Hs = ToricHomotopy[k == 1 ? H1 : worker_homotopy(H1) for k in 1:nw]
        Ws_ref = Ref{Any}(nothing)
        Ts_first = nothing
        Ts_retrack = nothing
    else
        scale = compute_scale!(pool.scale_buf, starts)
        Hs = nw == length(pool.Hs) ? pool.Hs : view(pool.Hs, 1:nw)
        Ws_ref = pool.Ws_ref
        Ts_first = pool.Ts_first
        Ts_retrack = pool.Ts_retrack
    end

    records = first_pass(Hs, starts, options, 0.0, seconds, false; scale, Ws_ref, Ts_pool = Ts_first, batches)

    t_ret0 = time()
    dc = _ToricCellDupCache(H1)
    conflicts, unsure = _toric_gauged_duplicates!(records, H1, dc)
    retracked = Int[]
    for (s_idx, opts_r) in enumerate(retrack)
        need_set = Set{Int}()
        for r in records
            is_success(r) || push!(need_set, r.start)
        end
        for cl in conflicts
            for pid in cl
                push!(need_set, pid)
            end
        end
        for pid in unsure
            push!(need_set, pid)
        end
        isempty(need_set) && break
        need = sort!(collect(need_set))
        push!(retracked, length(need))
        n_w_ret = min(nw, length(need))
        Ts_stage = if Ts_retrack !== nothing && s_idx <= length(Ts_retrack) &&
                length(Ts_retrack[s_idx]) >= n_w_ret
            Ts_retrack[s_idx]
        else
            [Tracker(Hs[k]; options = opts_r) for k in 1:n_w_ret]
        end
        each_path(view(Ts_stage, 1:n_w_ret), length(need)) do Tw, k
            pid = need[k]
            _retrack_toric_path!(Tw, records[pid], starts[pid], s_idx + 1, detours, scale)
        end
        conflicts, unsure = _toric_gauged_duplicates!(records, H1, dc)
    end
    _polish_and_unscale_toric_records!(records, H1, dc; skip_unscale_cells)
    seconds[:retrack] += time() - t_ret0

    SolveResult(
        records, conflicts, unsure, N, retracked, seconds,
        nothing, nothing, SingularCluster[], :none, :regular
    )
end

# Direct `solve(H::ToricHomotopy, starts; ...)` override so callers of
# `H, starts = polyhedral_start_system(F); R = solve(H, starts)` automatically get
# unscaled shared-`y` solutions satisfying `H.F_generic(y) == 0` (even when `H.has_cell_gauge`).
Base.@nospecializeinfer function _solve_homotopy(
        H::ToricHomotopy, @nospecialize(starts::AbstractVector);
        targets::Symbol = :regular, profile::Symbol = :default,
        @nospecialize(options::Union{Nothing, TrackerOptions} = nothing),
        @nospecialize(retrack = nothing),
        verify::Symbol = :none, @nospecialize(certify::Union{Nothing, Symbol} = nothing),
        @nospecialize(endgame::Union{Nothing, EndgameOptions, Symbol} = nothing),
        @nospecialize(deflation::Union{Nothing, DeflationOptions} = nothing),
        @nospecialize(detours::Union{Symbol, DetourOptions} = :default),
        @nospecialize(expected::Union{Nothing, Int} = length(starts)),
        rtol::Float64 = 1.0e-6, workers::Int = 1
    )
    _solve_homotopy_toric_impl(
        H, starts, targets, profile, options, retrack, verify,
        certify, endgame, deflation, detours, expected, rtol, workers
    )
end

Base.@nospecializeinfer @noinline function _solve_homotopy_toric_impl(
        H::ToricHomotopy,
        @nospecialize(starts::AbstractVector), targets::Symbol, profile::Symbol,
        @nospecialize(options), @nospecialize(retrack), verify::Symbol,
        @nospecialize(certify), @nospecialize(endgame), @nospecialize(deflation),
        @nospecialize(detours), @nospecialize(expected), rtol::Float64, workers::Int
    )
    opts_eff, retrack_eff, cert_eff, eg_eff, def_eff, det_eff =
        _resolve_solve_options(
        H, targets, profile, options, retrack, certify, endgame,
        deflation, detours
    )
    if !H.has_cell_gauge
        return _solve_core(
            H, starts; targets, profile, options = opts_eff, retrack = retrack_eff,
            verify, certify = cert_eff, endgame = eg_eff, deflation = def_eff, detours = det_eff,
            expected, rtol, workers
        )
    end
    R = _solve_toric_stage1(
        H, starts; profile, options = opts_eff, retrack = retrack_eff,
        detours = det_eff, rtol, workers
    )
    cert_eff === :none && return R
    _recertify_on_original(R, H.F_generic, nothing; certify = cert_eff, workers, rtol)
end

Base.@nospecializeinfer @noinline function _dispatch_solve_homotopy_dict(
        H::ToricHomotopy,
        @nospecialize(starts::AbstractVector), d::Dict{Symbol, Any}
    )
    _check_known_kwargs(_solve_homotopy, d, _SOLVE_HOMOTOPY_GENERIC_KWS)
    Base.inferencebarrier(_solve_homotopy_toric_impl)(
        H, starts,
        get(d, :targets, :regular)::Symbol,
        get(d, :profile, :default)::Symbol,
        get(d, :options, nothing),
        get(d, :retrack, nothing),
        get(d, :verify, :none)::Symbol,
        get(d, :certify, nothing),
        get(d, :endgame, nothing),
        get(d, :deflation, nothing),
        get(d, :detours, :default),
        get(d, :expected, length(starts)),
        Float64(get(d, :rtol, 1.0e-6)),
        Int(get(() -> _default_workers(H), d, :workers))
    )
end
