# WP-SS4 / WP-SS7: Smart Amoeba-Matched Per-Cell Binary-Archimedean 2-Stage Polyhedral
# Subdivision, Torus Boundary Filter & Driver.

##############################################################################
# 7. Support Preparation, Archimedean Subdivision, `mixed_volume`, `polyhedral_start_system`
##############################################################################

export Polyhedral, AutoPolyhedral, polyhedral

"""Polyhedral (Bernshtein-Khovanskii-Kushnirenko) start system algorithm."""
struct Polyhedral <: AbstractStartSystemAlgorithm end
"""Automatic start-system selector including polyhedral mixed-volume homotopy."""
struct AutoPolyhedral <: AbstractStartSystemAlgorithm end

_needs_unlimited_support(::Polyhedral) = true

struct _PolyhedralBundle <: AbstractStartSystemBundle
    H_toric::ToricHomotopy
    starts::PolyhedralStartSolutionsIterator
    F_generic::ModelKit.InterpretedSystem
    F_target_scaled::ModelKit.InterpretedSystem
    cell_r::Matrix{Int}
    supp::Vector{Matrix{Int32}}
    target_cfs::Vector{Vector{ComplexF64}}
    g_cfs::Vector{Vector{ComplexF64}}
    vars::Vector{ModelKit.Variable}
end

function _prepare_polyhedral_supports(
        supports::Vector{Matrix{Int32}},
        coeffs::Vector{Vector{ComplexF64}};
        only_torus::Bool = false,
    )
    n = length(supports)
    supp = Vector{Matrix{Int32}}(undef, n)
    target_cfs = Vector{Vector{ComplexF64}}(undef, n)
    if only_torus
        for i in 1:n
            A = supports[i]
            size(A, 2) <= 1 && return nothing # single monomial => 0 roots in (ℂ*)^n
            mins = minimum(A; dims = 2)
            supp[i] = A .- mins
            target_cfs[i] = copy(coeffs[i])
        end
    else
        for i in 1:n
            A = supports[i]
            cf = copy(coeffs[i])
            has_zero = false
            for col in 1:size(A, 2)
                if all(iszero, view(A, :, col))
                    has_zero = true
                    break
                end
            end
            if has_zero
                supp[i] = copy(A)
                target_cfs[i] = cf
            else
                supp[i] = hcat(A, zeros(Int32, n, 1))
                push!(cf, zero(ComplexF64))
                target_cfs[i] = cf
            end
        end
    end
    return supp, target_cfs
end

# Keep the existing distributions. The subdivision owns sampler dispatch and
# passes the same caller-owned RNG to every attempt, including the fallback.
function _fine_lifting(rng, nterms, attempt)
    scale = Float64(1 << (11 + min(attempt, 8)))
    return [round(Int64, clamp(randn(rng) * scale, -1.0e9, 1.0e9)) for _ in 1:nterms]
end

function _refinement_lifting(rng, nterms, attempt)
    scale = Float64(1 << (9 + min(attempt, 5)))
    return [round(Int64, clamp(randn(rng) * scale, -1.0e6, 1.0e6)) for _ in 1:nterms]
end

@noinline function _compute_fine_mixed_cells_fallback(
        supp::Vector{Matrix{Int32}},
        rng::Random.AbstractRNG,
        use_threads::Bool,
        balance::Bool,
    )
    # Distinguish genuinely zero mixed volume from a lifting/numerical failure
    mv = MixedSubdivisions.mixed_volume(supp; show_progress = false, threads = use_threads)
    mv == 0 && return nothing, :zero_mv
    # Retry with MixedSubdivisions' built-in uniform lifting sampler
    res2 = try
        MixedSubdivisions.fine_mixed_cells(
            supp;
            show_progress = false, threads = use_threads, rng, balance
        )
    catch err
        err isa Union{OverflowError, InexactError, LinearAlgebra.SingularException} ? nothing : rethrow()
    end
    if res2 !== nothing
        isempty(res2[1]) && return nothing, :zero_mv
        return res2, :ok
    end
    return nothing, :failed
end

function _compute_fine_mixed_cells(
        supp::Vector{Matrix{Int32}},
        rng::Random.AbstractRNG;
        workers::Int = 1,
        balance::Bool = false,
    )
    use_threads = workers > 1 && Threads.nthreads(:default) > 1
    res = try
        MixedSubdivisions.fine_mixed_cells(
            supp, _fine_lifting;
            show_progress = false, threads = use_threads, rng, balance
        )
    catch err
        err isa Union{OverflowError, InexactError, LinearAlgebra.SingularException} ? nothing : rethrow()
    end
    if res !== nothing
        isempty(res[1]) && return nothing, :zero_mv
        return res, :ok
    end
    return Base.inferencebarrier(_compute_fine_mixed_cells_fallback)(supp, rng, use_threads, balance)
end

@noinline function _run_fine_refinement(
        supp::Vector{Matrix{Int32}},
        w_arch::Vector{Vector{Int64}},
        use_threads::Bool,
        rng::Random.AbstractRNG,
        balance::Bool,
    )
    return try
        MixedSubdivisions.fine_refinement(
            supp, w_arch, _refinement_lifting;
            max_tries = 10, threads = use_threads, rng, balance
        )
    catch err
        err isa Union{OverflowError, InexactError, LinearAlgebra.SingularException} ? nothing : rethrow()
    end
end

@noinline _mixed_volume_fast_check(supp::Vector{Matrix{Int32}}, use_threads::Bool)::Int =
    Int(MixedSubdivisions.mixed_volume(supp; show_progress = false, threads = use_threads))

# Threshold-free coarse 4-bit Archimedean subdivision via `MixedSubdivisions.fine_refinement`
# (which already computes the exact minimal integer multiplier M over all emitted fine cells).
# When every equation has < 2-bit spread, `w_arch ≡ 0` automatically skips straight to standard
# `_compute_fine_mixed_cells` with zero overhead.
function _unified_archimedean_subdivision(
        supp::Vector{Matrix{Int32}},
        target_cfs::Vector{Vector{ComplexF64}},
        rng::Random.AbstractRNG;
        workers::Int = 1,
        abort_if_mv_ge::Int = typemax(Int),
        balance::Bool = false,
    )
    n = length(supp)
    lo = Inf
    hi = -Inf
    for cf in target_cfs
        for c in cf
            ac = abs(c)
            if ac > 0.0
                lg = log2(ac)
                lg < lo && (lo = lg)
                lg > hi && (hi = lg)
            end
        end
    end
    span = isfinite(lo) && isfinite(hi) ? (hi - lo) : 0.0

    max_eq_span = 0.0
    eq_min_lg = Vector{Float64}(undef, n)
    for i in 1:n
        cf = target_cfs[i]
        min_lg = Inf
        max_lg = -Inf
        for c in cf
            ac = abs(c)
            if ac > 0.0
                lg = log2(ac)
                lg < min_lg && (min_lg = lg)
                lg > max_lg && (max_lg = lg)
            end
        end
        if isfinite(min_lg) && isfinite(max_lg)
            sp_i = max_lg - min_lg
            sp_i > max_eq_span && (max_eq_span = sp_i)
            eq_min_lg[i] = min_lg
        else
            eq_min_lg[i] = 0.0
        end
    end

    # Only offset Li–Wang 0-augmented columns below nonzero terms when at least one equation
    # has >= 4-bit spread; unit/moderate-spread systems keep w_arch ≡ 0 (zero-overhead path).
    zero_shift = max_eq_span >= 4.0 ? 4.0 : 0.0
    virtual_log2 = Vector{Vector{Float64}}(undef, n)
    for i in 1:n
        cf = target_cfs[i]
        z_lg = eq_min_lg[i] - zero_shift
        virtual_log2[i] = Float64[abs(c) > 0.0 ? log2(abs(c)) : z_lg for c in cf]
    end

    Δ_bits = max(4.0, span / 24.0)
    w_arch = Vector{Vector{Int64}}(undef, n)
    all_trivial = true
    for i in 1:n
        wi = Int64[round(Int64, clamp(-lg / Δ_bits, -1.0e6, 1.0e6)) for lg in virtual_log2[i]]
        wi .-= minimum(wi)
        any(!iszero, wi) && (all_trivial = false)
        w_arch[i] = wi
    end

    if !all_trivial
        use_threads = workers > 1 && Threads.nthreads(:default) > 1
        res = Base.inferencebarrier(_run_fine_refinement)(supp, w_arch, use_threads, rng, balance)
        if res !== nothing
            cells_r, lifting_r = res
            isempty(cells_r) && return nothing, nothing, virtual_log2, :zero_mv
            if abort_if_mv_ge < typemax(Int)
                mv_fast = Int128(0)
                for c in cells_r
                    mv_fast += Int128(MixedSubdivisions.volume(c))
                    mv_fast >= Int128(abort_if_mv_ge) &&
                        return nothing, nothing, virtual_log2, :ge_mh
                end
            end
            return cells_r, lifting_r, virtual_log2, :ok
        end
    end

    mc_res, status = _compute_fine_mixed_cells(supp, rng; workers, balance)
    status === :ok || return nothing, nothing, virtual_log2, status
    cells, lifting = mc_res
    if abort_if_mv_ge < typemax(Int)
        mv_fast = Int128(0)
        for c in cells
            mv_fast += Int128(MixedSubdivisions.volume(c))
            mv_fast >= Int128(abort_if_mv_ge) &&
                return nothing, nothing, virtual_log2, :ge_mh
        end
    end
    return cells, lifting, virtual_log2, :ok
end

function _empty_toric_homotopy_and_starts(sys_spec::ModelKit.System)
    n = ModelKit.nvariables(sys_spec)
    tbl = _UniqueMonomialTable(
        n, 0, 0, 1, zeros(Int32, n), Int32[1], Int32[], Int32[],
        ones(Int32, n + 1), Int32[], ComplexF64[]
    )
    F_int = ModelKit.InterpretedSystem(sys_spec)
    H_empty = ToricHomotopy(
        tbl, zeros(ComplexF64, 0, 0), zeros(Float64, 0, 0), Float64[],
        zeros(Int, n, 0), false, Int32[], Ref(Int32(1)),
        F_int, F_int, _ToricScratch(ComplexF64, tbl), nothing
    )
    starts_empty = PolyhedralStartSolutionsIterator(n, _ToricCellSolver[], Int[], 0)
    return H_empty, starts_empty
end

function _build_polyhedral_components(
        sys_spec::ModelKit.System,
        supports::Vector{Matrix{Int32}},
        scaled_coeffs::Vector{Vector{ComplexF64}};
        sc::TorusScaling = identity_torus_scaling(length(supports)),
        raw_coeffs::Union{Nothing, Vector{Vector{ComplexF64}}} = nothing,
        only_torus::Bool = false,
        abort_if_mv_ge::Int = typemax(Int),
        balance::Bool = false,
        rng::Random.AbstractRNG = Random.Xoshiro(0x504f4c5948454401),
        workers::Int = 1,
    )
    n = length(supports)
    vars = ModelKit.variables(sys_spec)
    prep = _prepare_polyhedral_supports(supports, scaled_coeffs; only_torus)
    prep === nothing && return nothing, :zero_mv
    supp, target_cfs = prep

    # For high-dimensional `:auto` systems (n >= 10) with an m-homogeneous bound D_mH < D_TD,
    # check `mixed_volume` (~10x faster than subdivision) before triangulating cells we
    # would immediately discard in favor of 1-stage `MultiHomogeneousHomotopy`.
    if abort_if_mv_ge < typemax(Int) && n >= 10
        use_threads = workers > 1 && Threads.nthreads(:default) > 1
        mv_chk = Base.inferencebarrier(_mixed_volume_fast_check)(supp, use_threads)::Int
        mv_chk == 0 && return nothing, :zero_mv
        mv_chk >= abort_if_mv_ge && return nothing, :ge_mh
    end

    cells, lifting, virtual_log2, status = _unified_archimedean_subdivision(
        supp, target_cfs, rng; workers, abort_if_mv_ge, balance
    )
    status === :ok || return nothing, status

    # Amoeba-matched Stage-1 target coefficients: |g_{i,k}| == |c̃_{i,k}| (random phase),
    # and 2^{round(virtual_log2)} on 0-augmented columns so Stage-2 is pure O(1) phase rotation!
    g_cfs = Vector{Vector{ComplexF64}}(undef, n)
    for i in 1:n
        mi = size(supp[i], 2)
        gi = Vector{ComplexF64}(undef, mi)
        cf = target_cfs[i]
        vlg = virtual_log2[i]
        @inbounds for k in 1:mi
            ck = cf[k]
            φ = 2π * rand(rng)
            if iszero(ck)
                sh = clamp(round(Int, vlg[k]), -900, 900)
                vlg[k] = sh  # use the actual exponent of the added constant
                gi[k] = _ldexp_complex(cis(φ), sh)
            else
                gi[k] = ck * cis(φ)
            end
        end
        g_cfs[i] = gi
    end
    tbl = _build_unique_monomial_table(supp, g_cfs)

    # The parallel traversal can emit cells in a different order. The order
    # here determines path numbers and the meaning of iterator masks.
    sort!(cells; by = c -> c.indices)
    n_cells = length(cells)
    cell_solvers = Vector{_ToricCellSolver}(undef, n_cells)
    cell_offsets = Vector{Int}(undef, n_cells)
    cell_vols = Vector{Int128}(undef, n_cells)
    cell_c_hat = Matrix{ComplexF64}(undef, tbl.M_tot, n_cells)
    cell_m_hat = Matrix{Float64}(undef, tbl.M_tot, n_cells)
    cell_ρ = Vector{Float64}(undef, n_cells)
    cell_e = zeros(Int, n, n_cells)
    cell_r = zeros(Int, n, n_cells)
    inv_2pi_dd = inv(2 * ModelKit._XCONSTS_DD.pi)

    function _setup_cell!(
            cid::Int, V_buf::Matrix{Int32}, Δlg::Vector{Float64},
            w_tmp::Vector{Float64}, e_cell::Vector{Int}
        )
        cell = cells[cid]
        @inbounds for i in 1:n
            ai, bi = cell.indices[i]
            A = supp[i]
            for j in 1:n
                V_buf[i, j] = A[j, ai] - A[j, bi]
            end
            # A random phase preserves the magnitude mathematically. Using
            # abs after rotation can perturb even a unit radius by one ulp.
            Δlg[i] = virtual_log2[i][bi] - virtual_log2[i][ai]
        end
        L, U = column_hnf(V_buf)
        L_f64 = Float64.(L)
        U_f64 = Float64.(U)
        max_LU = max(
            maximum(abs, U; init = zero(eltype(U))),
            maximum(abs, L; init = zero(eltype(L)))
        )
        max_V = maximum(abs, V_buf; init = Int32(0))
        fast_phase = max_LU <= 64
        need_big = max_LU > 10^14
        L_big = need_big ? Matrix{BigInt}(L) : nothing
        U_big = need_big ? Matrix{BigInt}(U) : nothing
        L_dd = (fast_phase || need_big) ? Matrix{Float64x2}(undef, 0, 0) : Float64x2.(L)
        U_dd = (fast_phase || need_big) ? Matrix{Float64x2}(undef, 0, 0) : Float64x2.(U)
        diagL = Int[Int(L[k, k]) for k in 1:n]
        inv_diagL_dd = (fast_phase || need_big) ? Float64x2[] : Float64x2[inv(Float64x2(d)) for d in diagL]
        vol128 = Int128(1)
        for d in diagL
            vol128 = Base.checked_mul(vol128, Int128(d))
        end
        cell_vols[cid] = vol128
        vol = Int(vol128)

        # Per-cell exact power-of-2 tropical center gauge: V * η_log2 = Δlg
        η_log2 = Vector{Float64}(undef, n)
        if !fast_phase && !need_big
            w_dd = Vector{Float64x2}(undef, n)
            @inbounds for k in 1:n
                acc = Float64x2(Δlg[k])
                for q in 1:(k - 1)
                    lkq = L_dd[k, q]
                    iszero(lkq) && continue
                    acc -= lkq * w_dd[q]
                end
                w_dd[k] = diagL[k] == 1 ? acc : acc * inv_diagL_dd[k]
            end
            @inbounds for j in 1:n
                acc = zero(Float64x2)
                for k in 1:n
                    ujk = U_dd[j, k]
                    iszero(ujk) && continue
                    acc += ujk * w_dd[k]
                end
                η_log2[j] = Float64(acc)
            end
        else
            @inbounds for k in 1:n
                acc = Δlg[k]
                for q in 1:(k - 1)
                    acc -= L_f64[k, q] * w_tmp[q]
                end
                w_tmp[k] = acc / L_f64[k, k]
            end
            mul_eta = U_f64 * w_tmp
            copyto!(η_log2, mul_eta)
        end
        max_η = maximum(abs, η_log2; init = 0.0)
        sf = max_η > 450.0 ? (450.0 / max_η) : 1.0
        @inbounds for j in 1:n
            e_cell[j] = round(Int, sf * η_log2[j])
        end

        # Populate cell_c_hat with unclamped row exponent r_i; shrink e_cell only on Float64 overflow
        while true
            all_fin = true
            @inbounds for i in 1:n
                t0 = Int(tbl.eq_ptr[i]) - 1
                ai, bi = cell.indices[i]
                A = supp[i]
                gi = g_cfs[i]
                dot_ae = 0
                for j in 1:n
                    dot_ae += Int(A[j, ai]) * e_cell[j]
                end
                ri = -round(Int, virtual_log2[i][ai] + Float64(dot_ae))
                cell_r[i, cid] = ri
                for k in 1:size(A, 2)
                    dot_ke = 0
                    for j in 1:n
                        dot_ke += Int(A[j, k]) * e_cell[j]
                    end
                    ck = _ldexp_complex(gi[k], ri + dot_ke)
                    cell_c_hat[t0 + k, cid] = ck
                    (isfinite(ck) && (!iszero(ck) || iszero(gi[k]))) || (all_fin = false)
                end
            end
            (all_fin || !any(!=(0), e_cell)) && break
            @inbounds for j in 1:n
                e_cell[j] = div(e_cell[j], 2)
            end
        end
        @inbounds for j in 1:n
            cell_e[j, cid] = e_cell[j]
        end

        # Exact V^{-1} cancellation identity: |z^{(0)}_j| = 2^{η_log2[j] - e_cell[j]} ∈ [1/√2, √2]
        r0 = Vector{Float64}(undef, n)
        @inbounds for j in 1:n
            r0[j] = exp2(clamp(η_log2[j] - Float64(e_cell[j]), -900.0, 900.0))
        end
        φ_f64 = fast_phase ? Vector{Float64}(undef, n) : Float64[]
        φ_turns = (fast_phase || need_big) ? Float64x2[] : Vector{Float64x2}(undef, n)
        neg_gb_over_ga = Vector{ComplexF64}(undef, n)
        @inbounds for i in 1:n
            t0 = Int(tbl.eq_ptr[i]) - 1
            ai, bi = cell.indices[i]
            ca = cell_c_hat[t0 + ai, cid]
            cb = cell_c_hat[t0 + bi, cid]
            ratio = -cb / ca
            if !isfinite(ratio) || iszero(ratio)
                ve_i = 0
                for j in 1:n
                    ve_i += Int(V_buf[i, j]) * e_cell[j]
                end
                ratio = -cis(angle(g_cfs[i][bi]) - angle(g_cfs[i][ai])) *
                    exp2(clamp(Δlg[i] - Float64(ve_i), -900.0, 900.0))
            end
            neg_gb_over_ga[i] = ratio
            if fast_phase
                φ_f64[i] = angle(ratio)
            elseif !need_big
                φ_turns[i] = ModelKit.xatan(Float64x2(imag(ratio)), Float64x2(real(ratio))) * inv_2pi_dd
            end
        end
        cell_solvers[cid] = _ToricCellSolver(
            L_f64, U_f64, L_dd, U_dd, inv_diagL_dd, diagL,
            r0, φ_f64, φ_turns, copy(V_buf), neg_gb_over_ga, L_big, U_big, fast_phase, max_V,
            vol, 0, Int32(cid)
        )

        mh, m_max = exact_cell_exponents(supp, lifting, cell, L, U, tbl.eq_ptr)
        @inbounds for t in 1:tbl.M_tot
            cell_m_hat[t, cid] = mh[t]
        end
        cell_ρ[cid] = clamp(sqrt(m_max), 1.0, 2048.0)
        return nothing
    end

    nw_cell = max(1, min(workers, Threads.nthreads(:default), n_cells))
    if nw_cell > 1 && n_cells >= 16
        cell_work = [
            (
                Matrix{Int32}(undef, n, n), Vector{Float64}(undef, n),
                Vector{Float64}(undef, n), Vector{Int}(undef, n),
            ) for _ in 1:nw_cell
        ]
        each_path(cell_work, n_cells) do buf, cid
            _setup_cell!(cid, buf[1], buf[2], buf[3], buf[4])
        end
    else
        V_buf = Matrix{Int32}(undef, n, n)
        Δlg = Vector{Float64}(undef, n)
        w_tmp = Vector{Float64}(undef, n)
        e_cell = Vector{Int}(undef, n)
        for cid in 1:n_cells
            _setup_cell!(cid, V_buf, Δlg, w_tmp, e_cell)
        end
    end

    # Deterministic prefix sum for mixed volume and per-cell path offsets
    mv128 = Int128(0)
    @inbounds for cid in 1:n_cells
        vol128 = cell_vols[cid]
        new_mv = Base.checked_add(mv128, vol128)
        new_mv > Int128(typemax(Int)) && throw(
            OverflowError(
                "Polyhedral mixed volume exceeds typemax(Int)"
            )
        )
        off = Int(mv128)
        cell_offsets[cid] = off
        cs = cell_solvers[cid]
        if off != 0
            cell_solvers[cid] = _ToricCellSolver(
                cs.L_f64, cs.U_f64, cs.L_dd, cs.U_dd,
                cs.inv_diagL_dd, cs.diagL, cs.r0, cs.φ_f64, cs.φ_turns, cs.V,
                cs.neg_gb_over_ga, cs.L_big, cs.U_big, cs.fast_phase, cs.max_V,
                cs.volume, off, cs.cell_id
            )
        end
        mv128 = new_mv
    end
    mv = Int(mv128)
    mv == 0 && return nothing, :zero_mv
    cell_of_path = Vector{Int32}(undef, mv)
    @inbounds for cid in 1:n_cells
        cs = cell_solvers[cid]
        for k in 1:cs.volume
            cell_of_path[cs.cum_offset + k] = Int32(cid)
        end
    end

    # Horner-factored amoeba-matched generic target G̃(y) and exact DAG-scaled target F̃(y).
    # Preserving the original factored DAG for F̃ (via exact power-of-2 `build_scaled_system`)
    # avoids Float64 expansion rounding that can break exact cancellations at infinity and
    # create phantom roots at ~1/eps (e.g. `bacillus_subtilis` `(0.2 + sigmaB)` factor).
    sys_dag_scaled = build_scaled_system(sys_spec, sc; supports, scaled_coeffs, raw_coeffs)
    dag_eqs = ModelKit.expressions(sys_dag_scaled)
    dag_defs = ModelKit.definitions(sys_dag_scaled)
    G_exprs = Vector{ModelKit.Expression}(undef, n)
    F_exprs = Vector{ModelKit.Expression}(undef, n)
    for i in 1:n
        G_exprs[i] = ModelKit.horner(ModelKit.poly_from_exponents_coefficients(supp[i], g_cfs[i], vars), vars)
        shifted_i = only_torus && any(>(Int32(0)), minimum(supports[i]; dims = 2))
        if shifted_i
            nz = Int[k for k in eachindex(target_cfs[i]) if !iszero(target_cfs[i][k])]
            F_exprs[i] = isempty(nz) ? zero(ModelKit.Expression) :
                ModelKit.horner(ModelKit.poly_from_exponents_coefficients(supp[i][:, nz], target_cfs[i][nz], vars), vars)
        else
            F_exprs[i] = dag_eqs[i]
        end
    end
    F_generic = ModelKit.InterpretedSystem(ModelKit.System(G_exprs, vars))
    F_target_scaled = ModelKit.InterpretedSystem(
        ModelKit.System(
            F_exprs, vars,
            ModelKit.Variable[], ModelKit.variable_groups(sys_dag_scaled), dag_defs
        )
    )

    has_cell_gauge = any(!=(0), cell_e)
    H_toric = ToricHomotopy(
        tbl, cell_c_hat, cell_m_hat, cell_ρ, cell_e, has_cell_gauge,
        cell_of_path, Ref(Int32(1)), F_generic, F_target_scaled,
        _ToricScratch(ComplexF64, tbl), nothing
    )
    starts = PolyhedralStartSolutionsIterator(n, cell_solvers, cell_offsets, mv)
    bundle = _PolyhedralBundle(
        H_toric, starts, F_generic, F_target_scaled,
        cell_r, supp, target_cfs, g_cfs, vars
    )
    return bundle, :ok
end

"""
    mixed_volume(F; only_torus = true, target_parameters = nothing, threading = true) -> Int

Compute the BKK mixed volume of polynomial system `F` via `MixedSubdivisions.mixed_volume`:
- `only_torus = true` (default): classic Bernstein–Khovanskii–Kushnirenko mixed volume
  counting isolated roots in the algebraic torus `(ℂ*)^n`.
- `only_torus = false`: Li–Wang `0`-augmented affine mixed volume bounding all isolated
  roots in `ℂ^n` (including roots on coordinate hyperplanes `x_j = 0`).
"""
function mixed_volume(
        F::_StartSystemInput;
        only_torus::Bool = true,
        target_parameters::Union{Nothing, AbstractVector} = nothing,
        threading = nothing, workers = nothing,
    )
    workers = _worker_count(workers, threading)
    sys = _specialize_parameters(_unwrap_modelkit_system(F), target_parameters)
    _check_polynomial_and_dims(sys)
    m_sys, n = size(sys)
    if m_sys > n
        S_sq = square_up(sys; mode = :matroid)
        sys = S_sq.squared.system
    end
    supports, coeffs = extract_polynomial_support(sys)
    _check_degree_zero(supports, coeffs) === :inconsistent && return 0
    prep = _prepare_polyhedral_supports(supports, coeffs; only_torus)
    prep === nothing && return 0
    supp, _ = prep
    use_threads = workers > 1 && Threads.nthreads(:default) > 1
    return Int(MixedSubdivisions.mixed_volume(supp; show_progress = false, threads = use_threads))
end

"""
    polyhedral_start_system(F; only_torus = false, target_parameters = nothing,
        scaling = :none, seed = nothing, rng = nothing, threading = true, balance = false)
        -> (ToricHomotopy, PolyhedralStartSolutionsIterator)

Construct the Stage-1 polyhedral `ToricHomotopy` (with amoeba-matched generic fiber and
per-cell exact power-of-2 binary gauge) and its cell-gauged binomial start solutions
iterator (`PolyhedralStartSolutionsIterator`) for polynomial system `F`.
Defaults to `scaling = :none` so `H.F_generic(y) = 0` matches `F`'s original coordinates.
Returns an empty iterator when `mixed_volume == 0`. Supply either `seed` or
`rng` for repeatable starts. Set `balance = true` to lower the lifting heights
of non-vertex terms while keeping all mixed cells.
"""
function polyhedral_start_system(
        F::_StartSystemInput;
        only_torus::Bool = false,
        target_parameters::Union{Nothing, AbstractVector} = nothing,
        scaling::Symbol = :none,
        seed::Union{Nothing, Integer} = nothing,
        rng::Union{Nothing, Random.AbstractRNG} = nothing,
        balance::Bool = false,
        threading::Bool = true, workers::Int = _default_workers(threading),
    )
    scaling in (:auto, :none) || throw(ArgumentError("scaling must be :auto or :none, got :$scaling"))
    sys = _specialize_parameters(_unwrap_modelkit_system(F), target_parameters)
    _check_polynomial_and_dims(sys)
    m_sys, n = size(sys)
    m_sys == n || throw(
        ArgumentError(
            "polyhedral_start_system requires a square system (got $m_sys × $n); use `solve` or `square_up` first."
        )
    )
    supports, coeffs = extract_polynomial_support(sys)
    if _check_degree_zero(supports, coeffs) === :inconsistent
        return _empty_toric_homotopy_and_starts(sys)
    end
    sc, sc_cfs = if scaling === :auto
        compute_torus_scaling(supports, coeffs)
    else
        (identity_torus_scaling(n), coeffs)
    end
    if isnothing(rng)
        rng = Random.Xoshiro(isnothing(seed) ? 0x504f4c5948454401 : UInt64(hash(seed)))
    elseif !isnothing(seed)
        throw(ArgumentError("specify either seed or rng"))
    end
    built, status = _build_polyhedral_components(
        sys, supports, sc_cfs;
        sc, raw_coeffs = coeffs, only_torus, rng, workers, balance
    )
    status === :zero_mv && return _empty_toric_homotopy_and_starts(sys)
    status === :ok || error("MixedSubdivisions.fine_mixed_cells failed to compute a mixed subdivision.")
    return built.H_toric, built.starts
end

# Cells with |e_cell[j]| >= this threshold carry their exact power-of-2 binary gauge into
# Stage 2 (`CoefficientHomotopy(F_e, G_e)` in O(1) z-coordinates) before unscaling at t = 0,
# preventing Float64 overflow/underflow on bimodal systems spanning > 2^100 across cells.
const _STAGE2_EXTREME_GAUGE_BITS = 100

function _build_gauged_stage2_homotopy(bundle::_PolyhedralBundle, e_vec::Vector{Int}, ref_cid::Int)
    n = length(e_vec)
    vars = bundle.vars
    G_exprs = Vector{ModelKit.Expression}(undef, n)
    F_exprs = Vector{ModelKit.Expression}(undef, n)
    for i in 1:n
        A = bundle.supp[i]
        gi = bundle.g_cfs[i]
        fi = bundle.target_cfs[i]
        m = size(A, 2)
        dots = Vector{Int}(undef, m)
        @inbounds for k in 1:m
            s = 0
            for j in 1:n
                s += Int(A[j, k]) * e_vec[j]
            end
            dots[k] = s
        end
        ri = bundle.cell_r[i, ref_cid]
        # Ensure both G_e and F_e stay strictly finite at the row shift `ri`.
        max_lg = -Inf
        @inbounds for k in 1:m
            mg = max(abs(gi[k]), abs(fi[k]))
            if mg > 0.0
                lg = log2(mg) + Float64(dots[k])
                lg > max_lg && (max_lg = lg)
            end
        end
        if isfinite(max_lg) && max_lg + Float64(ri) > 500.0
            ri = round(Int, 500.0 - max_lg)
        end
        ge = ComplexF64[_ldexp_complex(gi[k], ri + dots[k]) for k in 1:m]
        fe = ComplexF64[_ldexp_complex(fi[k], ri + dots[k]) for k in 1:m]
        G_exprs[i] = ModelKit.horner(ModelKit.poly_from_exponents_coefficients(A, ge, vars), vars)
        nz = Int[k for k in 1:m if !iszero(fe[k])]
        F_exprs[i] = isempty(nz) ? zero(ModelKit.Expression) :
            ModelKit.horner(ModelKit.poly_from_exponents_coefficients(A[:, nz], fe[nz], vars), vars)
    end
    F_e = ModelKit.InterpretedSystem(ModelKit.System(F_exprs, vars))
    G_e = ModelKit.InterpretedSystem(ModelKit.System(G_exprs, vars))
    return CoefficientHomotopy(F_e, G_e)
end

# Always-2-Stage Smart Amoeba-Matched Polyhedral Execution:
#   Stage 1: Per-cell binary-gauged `ToricHomotopy` (O(1) z-gauge -> unscaled amoeba-matched G̃)
#   Stage 2: `CoefficientHomotopy` G̃ -> F̃ (O(1) phase rotation + full endgame & certification),
#            carrying extreme binary cell gauges (|e| >= 100) into per-gauge Stage-2 groups.
Base.@nospecializeinfer function _solve_polyhedral_core(
        bundle::_PolyhedralBundle;
        targets::SolveTargets.T,
        profile::SolveProfile.T,
        @nospecialize(options::TrackerOptions),
        @nospecialize(retrack),
        verify::VerifyMode.T,
        certify::CertifyMode.T,
        @nospecialize(endgame::Union{Nothing, EndgameOptions}),
        deflation::DeflationOptions,
        detours::DetourOptions,
        @nospecialize(expected::Union{Nothing, Int}),
        rtol::Float64,
        workers::Int,
        @nospecialize(pool1 = nothing),
        @nospecialize(pool2 = nothing),
        @nospecialize(batches = nothing),
        @nospecialize(starts = bundle.starts),
    )
    with_single_blas_thread() do
        _solve_polyhedral_core_impl(
            bundle, targets, profile, options, retrack, verify, certify,
            endgame, deflation, detours, expected, rtol, workers, pool1, pool2, batches, starts
        )
    end
end

Base.@nospecializeinfer @noinline function _solve_polyhedral_core_impl(
        bundle::_PolyhedralBundle,
        targets::SolveTargets.T,
        profile::SolveProfile.T,
        @nospecialize(options::TrackerOptions),
        @nospecialize(retrack),
        verify::VerifyMode.T,
        certify::CertifyMode.T,
        @nospecialize(endgame),
        deflation::DeflationOptions,
        detours::DetourOptions,
        @nospecialize(expected),
        rtol::Float64,
        workers::Int,
        @nospecialize(pool1),
        @nospecialize(pool2),
        @nospecialize(batches),
        @nospecialize(starts),
    )::SolveResult
    t0 = time()
    H1 = (pool1 === nothing ? bundle.H_toric : unwrap_homotopy(pool1.Hs[1]))::ToricHomotopy
    n_sys = size(H1.cell_e, 1)
    n_cells = size(H1.cell_e, 2)
    extreme_cells = if H1.has_cell_gauge && n_cells > 0
        BitVector(
            any(j -> abs(H1.cell_e[j, cid]) >= _STAGE2_EXTREME_GAUGE_BITS, 1:n_sys)
                for cid in 1:n_cells
        )
    else
        falses(0)
    end
    has_extreme = any(extreme_cells)
    path_cids = if has_extreme
        starts === bundle.starts ? copy(H1.cell_of_path) : Int32[s.cell_id for s in starts]
    else
        Int32[]
    end
    skip_unscale = has_extreme ? extreme_cells : nothing

    # Tracking, duplicate detection and unscaling index cells by the local
    # path number. A selected batch can start anywhere in the subdivision.
    # Rebind each worker's lookup and leave the shared subdivision intact.
    stage1() = _solve_toric_stage1(
        H1, starts; profile, options, retrack, detours,
        rtol, workers, pool = pool1, batches, skip_unscale_cells = skip_unscale
    )
    R1 = if starts === bundle.starts
        stage1()
    else
        cells = Int32[s.cell_id for s in starts]
        hs = isnothing(pool1) ? ToricHomotopy[H1] : ToricHomotopy[unwrap_homotopy(h)::ToricHomotopy for h in pool1.Hs]
        original = map(h -> h.cell_of_path, hs)
        try
            for h in hs
                h.cell_of_path = cells
            end
            stage1()
        finally
            for (h, ids) in zip(hs, original)
                h.cell_of_path = ids
            end
        end
    end
    R1.stopped && return _stopped(_empty_solve_result(targets, certify, endgame; expected))
    t_toric = time() - t0

    idx1 = Int[r.start for r in R1.records if is_success(r)]
    if !has_extreme
        s1_starts = any(i -> R1.records[i].x_ext !== nothing, idx1) ?
            Any[R1.records[i].x_ext !== nothing ? R1.records[i].x_ext : R1.records[i].x for i in idx1] :
            Vector{ComplexF64}[R1.records[i].x for i in idx1]

        H_stage2 = pool2 === nothing ? CoefficientHomotopy(bundle.F_target_scaled, bundle.F_generic) : pool2.Hs[1]
        R2 = _solve_core(
            H_stage2, s1_starts; targets, profile, options, retrack,
            verify, certify, endgame, deflation, detours, expected, rtol, workers, pool = pool2, batches
        )

        records = Vector{PathRecord}(undef, length(starts))
        for r in R1.records
            is_success(r) && continue
            endgame === nothing || (r.kind = :failed)
            records[r.start] = r
        end
        for r in R2.records
            r.start = idx1[r.start]
            records[r.start] = r
        end
        seconds = copy(R2.seconds)
        seconds[:toric] = t_toric
        clusters = SingularCluster[
            SingularCluster(
                idx1[c.members], c.point, c.multiplicity, c.windings,
                c.consistent, c.dim, c.isolated
            )
                for c in R2.clusters
        ]
        retracked = Int[
            get(R1.retracked, k, 0) + get(R2.retracked, k, 0)
                for k in 1:max(length(R1.retracked), length(R2.retracked))
        ]
        return SolveResult(
            records, [idx1[c] for c in R2.conflicts], idx1[R2.unsure], expected,
            retracked, seconds, R2.certification, R2.endgame, clusters, :two_stage, R2.targets
        )
    end

    Base.inferencebarrier(_solve_polyhedral_extreme)(
        bundle, H1, R1, idx1, path_cids,
        extreme_cells, n_sys, t_toric, targets, profile, options, retrack, verify, certify,
        endgame, deflation, detours, expected, rtol, workers, pool2, batches, starts
    )::SolveResult
end

Base.@nospecializeinfer @noinline function _solve_polyhedral_extreme(
        bundle::_PolyhedralBundle, H1::ToricHomotopy, R1::SolveResult, idx1::Vector{Int},
        path_cids::Vector{Int32}, extreme_cells::BitVector, n_sys::Int, t_toric::Float64,
        targets::SolveTargets.T, profile::SolveProfile.T, @nospecialize(options::TrackerOptions),
        @nospecialize(retrack), verify::VerifyMode.T, certify::CertifyMode.T, @nospecialize(endgame),
        deflation::DeflationOptions, detours::DetourOptions, @nospecialize(expected),
        rtol::Float64, workers::Int, @nospecialize(pool2), @nospecialize(batches),
        @nospecialize(starts),
    )
    # Extreme-gauge Stage-2 path: partition Stage-1 survivors into the normal unscaled group
    # and per-`e_vec` gauged groups, track each in O(1) coordinates, unscale at t = 0, and
    # run unified certification on `bundle.F_target_scaled`.
    normal_idx = Int[]
    extreme_map = Dict{Vector{Int}, Tuple{Int, Vector{Int}}}()
    for p in idx1
        cid = Int(path_cids[p])
        if extreme_cells[cid]
            e_vec = Int[H1.cell_e[j, cid] for j in 1:n_sys]
            entry = get(extreme_map, e_vec, nothing)
            if entry === nothing
                extreme_map[e_vec] = (cid, Int[p])
            else
                push!(entry[2], p)
            end
        else
            push!(normal_idx, p)
        end
    end
    extreme_keys = sort!(collect(keys(extreme_map)))

    records = Vector{PathRecord}(undef, length(starts))
    for r in R1.records
        is_success(r) && continue
        endgame === nothing || (r.kind = :failed)
        records[r.start] = r
    end
    merged_conflicts = Vector{Int}[]
    merged_unsure = Int[]
    merged_clusters = SingularCluster[]
    merged_retracked = copy(R1.retracked)
    seconds = Dict{Symbol, Float64}(
        :toric => t_toric, :first => 0.0, :retrack => 0.0,
        :verify => 0.0, :endgame => 0.0, :certify => 0.0
    )
    merged_targets = _to_symbol(targets)
    merged_eg = endgame

    function _absorb_group!(R_grp::SolveResult, grp_idx::Vector{Int}, e_vec::Union{Nothing, Vector{Int}})
        recs, cls = e_vec === nothing ? (R_grp.records, R_grp.clusters) :
            _unscale_records_and_clusters(R_grp, e_vec)
        for r in recs
            r.start = grp_idx[r.start]
            r.cluster = 0
            records[r.start] = r
        end
        for c in R_grp.conflicts
            push!(merged_conflicts, grp_idx[c])
        end
        for u in R_grp.unsure
            push!(merged_unsure, grp_idx[u])
        end
        for cl in cls
            gm = grp_idx[cl.members]
            push!(
                merged_clusters, SingularCluster(
                    gm, cl.point, cl.multiplicity, cl.windings,
                    cl.consistent, cl.dim, cl.isolated
                )
            )
            cid_new = length(merged_clusters)
            for m in gm
                records[m].cluster = cid_new
            end
        end
        if length(R_grp.retracked) > length(merged_retracked)
            old_len = length(merged_retracked)
            resize!(merged_retracked, length(R_grp.retracked))
            for k in (old_len + 1):length(merged_retracked)
                merged_retracked[k] = 0
            end
        end
        for k in eachindex(R_grp.retracked)
            merged_retracked[k] += R_grp.retracked[k]
        end
        for (sym, dt) in R_grp.seconds
            seconds[sym] = get(seconds, sym, 0.0) + dt
        end
        merged_targets = R_grp.targets
        merged_eg = R_grp.endgame
    end

    if !isempty(normal_idx)
        n_starts = any(i -> R1.records[i].x_ext !== nothing, normal_idx) ?
            Any[R1.records[i].x_ext !== nothing ? R1.records[i].x_ext : R1.records[i].x for i in normal_idx] :
            Vector{ComplexF64}[R1.records[i].x for i in normal_idx]
        H_norm = pool2 === nothing ? CoefficientHomotopy(bundle.F_target_scaled, bundle.F_generic) : pool2.Hs[1]
        R_norm = _solve_core(
            H_norm, n_starts; targets, profile, options, retrack,
            verify, certify = CertifyMode.None, endgame, deflation, detours, expected = nothing,
            rtol, workers, pool = pool2, batches
        )
        R_norm.stopped && return _stopped(_empty_solve_result(targets, certify, endgame; expected))
        _absorb_group!(R_norm, normal_idx, nothing)
    end
    for e_vec in extreme_keys
        ref_cid, grp_idx = extreme_map[e_vec]
        g_starts = any(i -> R1.records[i].x_ext !== nothing, grp_idx) ?
            Any[R1.records[i].x_ext !== nothing ? R1.records[i].x_ext : R1.records[i].x for i in grp_idx] :
            Vector{ComplexF64}[R1.records[i].x for i in grp_idx]
        H_e = _build_gauged_stage2_homotopy(bundle, e_vec, ref_cid)
        R_e = _solve_core(
            H_e, g_starts; targets, profile, options, retrack,
            verify, certify = CertifyMode.None, endgame, deflation, detours, expected = nothing,
            rtol, workers, pool = nothing, batches
        )
        R_e.stopped && return _stopped(_empty_solve_result(targets, certify, endgame; expected))
        _absorb_group!(R_e, grp_idx, e_vec)
    end

    sort!(merged_conflicts; by = first)
    sort!(merged_unsure)
    R_merged = SolveResult(
        records, merged_conflicts, merged_unsure, expected,
        merged_retracked, seconds, nothing, merged_eg, merged_clusters, :two_stage, merged_targets
    )
    certify === CertifyMode.None && return R_merged
    _recertify_on_original(R_merged, bundle.F_target_scaled, nothing; certify, workers, rtol)
end

# ---------------------------------------------------------------------------
# Typed `AbstractStartSystemAlgorithm` / `AbstractStartSystemBundle` hooks
# ---------------------------------------------------------------------------
function _choose_start_strategy(
        ::Polyhedral, sys::ModelKit.System, n::Int,
        supports, coeffs, degs, explicit_groups, has_explicit_kw::Bool
    )
    return (;
        status = :ok, chosen = Polyhedral(), supports, coeffs, degs,
        groups = Vector{Int}[], D_mh = zeros(Int, 0, 0), is_large_dag = false,
    )
end

function _choose_start_strategy(
        ::AutoPolyhedral, sys::ModelKit.System, n::Int,
        supports, coeffs, degs, explicit_groups, has_explicit_kw::Bool
    )
    return Base.inferencebarrier(_analyze_start_strategy_auto_shortcircuit)(
        sys, n, supports, coeffs,
        degs, explicit_groups, has_explicit_kw, Polyhedral()
    )
end

function _count_strategy_paths(
        alg::AbstractStartSystemAlgorithm, ::Polyhedral, st;
        only_torus::Bool, workers::Int
    )
    prep = _prepare_polyhedral_supports(st.supports, st.coeffs; only_torus)
    prep === nothing && return 0
    use_threads = workers > 1 && Threads.nthreads(:default) > 1
    mv = Int(MixedSubdivisions.mixed_volume(prep[1]; show_progress = false, threads = use_threads))
    if alg isa AutoPolyhedral
        d_mh = multihomogeneous_bezout_number(st.D_mh, Int[length(g) for g in st.groups])
        return min(mv, d_mh)
    end
    return mv
end

function _build_start_for_chosen(
        alg::AbstractStartSystemAlgorithm, ::Polyhedral,
        sys_work::ModelKit.System, st, sc::TorusScaling, scaled_coeffs;
        only_torus::Bool, balance::Bool, rng::Random.AbstractRNG, workers::Int
    )
    abort_mv = if alg isa AutoPolyhedral && !only_torus && length(st.groups) >= 2
        D_mH_chk = mbezout_dp(st.D_mh, Int[length(g) for g in st.groups])
        D_TD_chk = _checked_bezout_product(st.degs)
        (D_mH_chk < D_TD_chk && D_mH_chk <= Int128(typemax(Int))) ? Int(D_mH_chk) : typemax(Int)
    else
        typemax(Int)
    end
    built, pstat = _build_polyhedral_components(
        sys_work, st.supports, scaled_coeffs;
        sc, raw_coeffs = st.coeffs, only_torus, abort_if_mv_ge = abort_mv, rng, workers, balance
    )
    if pstat === :zero_mv
        return (
            mode = :zero_mv, H = nothing, starts = Vector{ComplexF64}[],
            bundle = nothing, shifted_torus = false,
        )
    elseif pstat === :ge_mh
        return _build_start_for_chosen(
            alg, MultiHomogeneous(), sys_work, st, sc, scaled_coeffs;
            only_torus, balance, rng, workers
        )
    elseif pstat === :ok
        return (
            mode = :polyhedral, H = built.H_toric, starts = built.starts,
            bundle = built, shifted_torus = only_torus,
        )
    elseif alg isa AutoPolyhedral
        D_TD = _checked_bezout_product(st.degs)
        D_mH = multihomogeneous_bezout_number(st.D_mh, Int[length(g) for g in st.groups])
        fallback = D_mH < D_TD ? MultiHomogeneous() : TotalDegree()
        return _build_start_for_chosen(
            alg, fallback, sys_work, st, sc, scaled_coeffs;
            only_torus, balance, rng, workers
        )
    else
        error("MixedSubdivisions.fine_mixed_cells failed to compute a mixed subdivision.")
    end
end

_solve_bundle(bundle::_PolyhedralBundle; kwargs...)::SolveResult = _solve_polyhedral_core(bundle; kwargs...)

function _build_bundle_solver_pools(
        bundle::_PolyhedralBundle, opts_eff, retrack_eff,
        verify::VerifyMode.T, inner_cert::CertifyMode.T, eg_eff, workers::Int
    )
    pool1 = _build_solver_pool(
        bundle.H_toric, opts_eff, retrack_eff,
        VerifyMode.None, CertifyMode.None, nothing, workers
    )
    H_stage2 = CoefficientHomotopy(bundle.F_target_scaled, bundle.F_generic)
    pool2 = _build_solver_pool(H_stage2, opts_eff, retrack_eff, verify, inner_cert, eg_eff, workers)
    return (bundle.H_toric, pool1, pool2, bundle.starts)
end

polyhedral(F; kwargs...) = solver_startsolutions(F, Polyhedral(); kwargs...)
function polyhedral(support, coeffs; kwargs...)
    for row in coeffs, c in row
        z = ComplexF64(c)
        isfinite(z) && (!iszero(z) || iszero(c)) ||
            throw(ArgumentError("coefficient outside the range of ComplexF64"))
    end
    return polyhedral(System(support, coeffs); kwargs...)
end
