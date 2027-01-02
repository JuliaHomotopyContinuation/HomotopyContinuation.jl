# WP-SS4 / WP-SS7: Smart Amoeba-Matched Per-Cell Binary-Archimedean 2-Stage Polyhedral
# Subdivision, Torus Boundary Filter & Driver.

##############################################################################
# 7. Support Preparation, Archimedean Subdivision, `mixed_volume`, `polyhedral_start_system`
##############################################################################

struct _PolyhedralBundle <: AbstractStartBundle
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

function _shift_to_axes(A::Matrix{Int32})
    m, n = size(A)
    shifted = copy(A)
    @inbounds for i in 1:m
        low = A[i, 1]
        for k in 2:n
            low = min(low, A[i, k])
        end
        for k in 1:n
            shifted[i, k] -= low
        end
    end
    return shifted
end

# Some variable divides all terms.
function _has_monomial_factor(A::Matrix{Int32})
    for j in axes(A, 1)
        smallest = typemax(Int32)
        for k in axes(A, 2)
            smallest = min(smallest, A[j, k])
        end
        smallest > 0 && return true
    end
    return false
end

function _append_zero_column(A::Matrix{Int32})
    m, n = size(A)
    B = zeros(Int32, m, n + 1)
    @inbounds for k in 1:n, i in 1:m
        B[i, k] = A[i, k]
    end
    return B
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
            supp[i] = _shift_to_axes(A)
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
                supp[i] = _append_zero_column(A)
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

const _MixedCellsRes = Tuple{Vector{MixedSubdivisions.MixedCell}, Vector{Vector{Int64}}}
const _MixedCellsAnyRes = Tuple{Vector{MixedSubdivisions.MixedCell}, AbstractVector{<:AbstractVector{<:Integer}}}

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
    return Base.inferencebarrier(_compute_fine_mixed_cells_fallback)(
        supp, rng, use_threads, balance
    )::Tuple{Union{Nothing, _MixedCellsAnyRes}, Symbol}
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
        res = Base.inferencebarrier(_run_fine_refinement)(
            supp, w_arch, use_threads, rng, balance
        )::Union{Nothing, _MixedCellsRes}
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

struct _ToricCellSetupCtx{TL <: AbstractVector{<:AbstractVector{<:Integer}}}
    n::Int
    cells::Vector{MixedSubdivisions.MixedCell}
    supp::Vector{Matrix{Int32}}
    lifting::TL
    virtual_log2::Vector{Vector{Float64}}
    g_cfs::Vector{Vector{ComplexF64}}
    tbl::_UniqueMonomialTable
    inv_2pi_dd::Float64x2
    cell_solvers::Vector{_ToricCellSolver}
    cell_vols::Vector{Int128}
    cell_c_hat::Matrix{ComplexF64}
    cell_m_hat::Matrix{Float64}
    cell_ρ::Vector{Float64}
    cell_e::Matrix{Int}
    cell_r::Matrix{Int}
end

# The factors of the Hermite normal form `V * U = L` in the precisions of `_ToricCellSolver`.
struct _HermiteFactors
    L_f64::Matrix{Float64}
    U_f64::Matrix{Float64}
    L_dd::Matrix{Float64x2}
    U_dd::Matrix{Float64x2}
    L_big::Union{Nothing, Matrix{BigInt}}
    U_big::Union{Nothing, Matrix{BigInt}}
    diagL::Vector{Int}
    fast_phase::Bool # all entries are small enough for Float64 phases
end

function _HermiteFactors(L::Matrix{TI}, U::Matrix{TI}) where {TI <: Integer}
    n = size(L, 1)
    L_f64 = Matrix{Float64}(undef, n, n)
    U_f64 = Matrix{Float64}(undef, n, n)
    max_LU = zero(TI)
    @inbounds for k in eachindex(L, U)
        L_f64[k] = Float64(L[k])
        U_f64[k] = Float64(U[k])
        max_LU = max(max_LU, abs(L[k]), abs(U[k]))
    end
    diagL = Vector{Int}(undef, n)
    for k in 1:n
        diagL[k] = Int(L[k, k])
    end
    fast_phase = max_LU <= 64
    if max_LU > 10^14
        no_dd = Matrix{Float64x2}(undef, 0, 0)
        return _HermiteFactors(L_f64, U_f64, no_dd, no_dd, Matrix{BigInt}(L), Matrix{BigInt}(U), diagL, fast_phase)
    end
    n_dd = fast_phase ? 0 : n
    L_dd = Matrix{Float64x2}(undef, n_dd, n_dd)
    U_dd = Matrix{Float64x2}(undef, n_dd, n_dd)
    # every entry is exact in Float64
    @inbounds for k in eachindex(L_dd, U_dd)
        L_dd[k] = Float64x2(L_f64[k])
        U_dd[k] = Float64x2(U_f64[k])
    end
    return _HermiteFactors(L_f64, U_f64, L_dd, U_dd, nothing, nothing, diagL, fast_phase)
end

function _setup_toric_cell_solver!(
        ctx::_ToricCellSetupCtx,
        cid::Int,
        cell::MixedSubdivisions.MixedCell,
        V_buf::Matrix{Int32},
        Δlg::Vector{Float64},
        w_tmp::Vector{Float64},
        e_cell::Vector{Int},
        factors::_HermiteFactors,
    )
    n = ctx.n
    supp = ctx.supp
    virtual_log2 = ctx.virtual_log2
    g_cfs = ctx.g_cfs
    tbl = ctx.tbl
    L_f64, U_f64, L_dd, U_dd = factors.L_f64, factors.U_f64, factors.L_dd, factors.U_dd
    L_big, U_big, diagL = factors.L_big, factors.U_big, factors.diagL
    fast_phase, need_big = factors.fast_phase, L_big !== nothing
    max_V = Int32(0)
    for v in V_buf
        max_V = max(max_V, abs(v))
    end
    inv_diagL_dd = Float64x2[]
    if !fast_phase && !need_big
        for d in diagL
            push!(inv_diagL_dd, inv(Float64x2(d)))
        end
    end
    vol128 = Int128(1)
    for d in diagL
        vol128 = Base.checked_mul(vol128, Int128(d))
    end
    ctx.cell_vols[cid] = vol128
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
    cell_c_hat = ctx.cell_c_hat
    cell_r = ctx.cell_r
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
                ck = ldexp_complex(gi[k], ri + dot_ke)
                cell_c_hat[t0 + k, cid] = ck
                (isfinite(ck) && (!iszero(ck) || iszero(gi[k]))) || (all_fin = false)
            end
        end
        (all_fin || !any(!=(0), e_cell)) && break
        @inbounds for j in 1:n
            e_cell[j] = div(e_cell[j], 2)
        end
    end
    cell_e = ctx.cell_e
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
    inv_2pi_dd = ctx.inv_2pi_dd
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
    ctx.cell_solvers[cid] = _ToricCellSolver(
        L_f64, U_f64, L_dd, U_dd, inv_diagL_dd, diagL,
        r0, φ_f64, φ_turns, copy(V_buf), neg_gb_over_ga, L_big, U_big, fast_phase, max_V,
        vol, 0, Int32(cid)
    )
    return nothing
end

function _setup_toric_cell!(
        ctx::_ToricCellSetupCtx,
        cid::Int,
        V_buf::Matrix{Int32},
        Δlg::Vector{Float64},
        w_tmp::Vector{Float64},
        e_cell::Vector{Int},
    )
    n = ctx.n
    cell = ctx.cells[cid]
    supp = ctx.supp
    virtual_log2 = ctx.virtual_log2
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
    _setup_toric_cell_solver!(ctx, cid, cell, V_buf, Δlg, w_tmp, e_cell, _HermiteFactors(L, U))
    mh, m_max = exact_cell_exponents(supp, ctx.lifting, cell, L, U, ctx.tbl.eq_ptr)
    cell_m_hat = ctx.cell_m_hat
    @inbounds for t in 1:ctx.tbl.M_tot
        cell_m_hat[t, cid] = mh[t]
    end
    ctx.cell_ρ[cid] = clamp(sqrt(m_max), 1.0, 2048.0)
    return nothing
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
                gi[k] = ldexp_complex(cis(φ), sh)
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
    inv_2pi_dd = inv(2 * ModelKit.XCONSTS_DD.pi)

    ctx = _ToricCellSetupCtx(
        n, cells, supp, lifting, virtual_log2, g_cfs, tbl, inv_2pi_dd,
        cell_solvers, cell_vols, cell_c_hat, cell_m_hat, cell_ρ, cell_e, cell_r
    )

    nw_cell = max(1, min(workers, Threads.nthreads(:default), n_cells))
    if nw_cell > 1 && n_cells >= 16
        cell_work = Tuple{Matrix{Int32}, Vector{Float64}, Vector{Float64}, Vector{Int}}[
            (
                Matrix{Int32}(undef, n, n), Vector{Float64}(undef, n),
                Vector{Float64}(undef, n), Vector{Int}(undef, n),
            ) for _ in 1:nw_cell
        ]
        each_path(cell_work, n_cells) do buf, cid
            _setup_toric_cell!(ctx, cid, buf[1], buf[2], buf[3], buf[4])
        end
    else
        V_buf = Matrix{Int32}(undef, n, n)
        Δlg = Vector{Float64}(undef, n)
        w_tmp = Vector{Float64}(undef, n)
        e_cell = Vector{Int}(undef, n)
        for cid in 1:n_cells
            _setup_toric_cell!(ctx, cid, V_buf, Δlg, w_tmp, e_cell)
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
        shifted_i = only_torus && _has_monomial_factor(supports[i])
        if shifted_i
            nz = Int[]
            for k in eachindex(target_cfs[i])
                iszero(target_cfs[i][k]) || push!(nz, k)
            end
            F_exprs[i] = isempty(nz) ? zero(ModelKit.Expression) :
                ModelKit.horner(ModelKit.poly_from_exponents_coefficients(supp[i][:, nz], target_cfs[i][nz], vars), vars)
        else
            F_exprs[i] = dag_eqs[i]
        end
    end
    F_generic = ModelKit.InterpretedSystem(ModelKit.System(G_exprs, vars); exact = false)
    F_target_scaled = ModelKit.InterpretedSystem(
        ModelKit.System(
            F_exprs, vars,
            ModelKit.Variable[], ModelKit.variable_groups(sys_dag_scaled), dag_defs
        );
        exact = false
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
    mixed_volume(F; only_torus = true, target_parameters = nothing, threading = true)

Compute the mixed volume of the Newton polytopes of the polynomial system `F`. By the theorem of Bernstein, Khovanskii and
Kushnirenko this is an upper bound for the number of isolated solutions with non-zero coordinates.

If `only_torus = false`, the mixed volume of the convex hulls of ``supp(F_i) ∪ \\{0\\}`` is computed, where ``supp(F_i)`` is the
support of ``F_i``. This is an upper bound for the number of all isolated solutions.
"""
function mixed_volume(
        F::StartSystemInput;
        only_torus::Bool = true,
        target_parameters::Union{Nothing, AbstractVector} = nothing,
        threading = nothing, workers = nothing,
    )
    workers = worker_count(workers, threading)
    sys = specialize_parameters(unwrap_modelkit_system(F), target_parameters)
    check_polynomial_and_dims(sys)
    m_sys, n = size(sys)
    if m_sys > n
        S_sq = square_up(sys; mode = :matroid)
        sys = S_sq.squared.system
    end
    supports, coeffs = extract_polynomial_support(sys)
    check_degree_zero(supports, coeffs) === :inconsistent && return 0
    prep = _prepare_polyhedral_supports(supports, coeffs; only_torus)
    prep === nothing && return 0
    supp, _ = prep
    use_threads = workers > 1 && Threads.nthreads(:default) > 1
    return Int(MixedSubdivisions.mixed_volume(supp; show_progress = false, threads = use_threads))
end

"""
    polyhedral_start_system(F; only_torus = false, target_parameters = nothing,
        scaling = :none, seed = nothing, rng = nothing, threading = true, balance = false)

Construct the first homotopy of the polyhedral homotopy method for the square polynomial system `F`. Its target is a
generic system with the support of `F`. Returns a `ToricHomotopy` and an iterator for the start solutions. If the mixed
volume is zero, the iterator is empty.

### Options
* `only_torus = false`: If `true`, only start solutions for the solutions of `F` with non-zero coordinates are computed.
* `scaling = :none`: If `:auto`, the variables and equations are scaled.
* `seed`, `rng`: The random seed or the random number generator. Only one of them can be given.
* `balance = false`: If `true`, the lifting is lowered at points of the support which are not vertices. This does not change
  the mixed cells.
"""
function polyhedral_start_system(
        F::StartSystemInput;
        only_torus::Bool = false,
        target_parameters::Union{Nothing, AbstractVector} = nothing,
        scaling::Symbol = :none,
        seed::Union{Nothing, Integer} = nothing,
        rng::Union{Nothing, Random.AbstractRNG} = nothing,
        balance::Bool = false,
        threading::Bool = true, workers::Int = default_workers(threading),
    )
    scaling in (:auto, :none) || throw(ArgumentError("scaling must be :auto or :none, got :$scaling"))
    sys = specialize_parameters(unwrap_modelkit_system(F), target_parameters)
    check_polynomial_and_dims(sys)
    m_sys, n = size(sys)
    m_sys == n || throw(
        ArgumentError(
            "polyhedral_start_system requires a square system (got $m_sys × $n); use `solve` or `square_up` first."
        )
    )
    supports, coeffs = extract_polynomial_support(sys)
    if check_degree_zero(supports, coeffs) === :inconsistent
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
        ge = ComplexF64[ldexp_complex(gi[k], ri + dots[k]) for k in 1:m]
        fe = ComplexF64[ldexp_complex(fi[k], ri + dots[k]) for k in 1:m]
        G_exprs[i] = ModelKit.horner(ModelKit.poly_from_exponents_coefficients(A, ge, vars), vars)
        nz = Int[k for k in 1:m if !iszero(fe[k])]
        F_exprs[i] = isempty(nz) ? zero(ModelKit.Expression) :
            ModelKit.horner(ModelKit.poly_from_exponents_coefficients(A[:, nz], fe[nz], vars), vars)
    end
    F_e = ModelKit.InterpretedSystem(ModelKit.System(F_exprs, vars); exact = false)
    G_e = ModelKit.InterpretedSystem(ModelKit.System(G_exprs, vars); exact = false)
    return CoefficientHomotopy(F_e, G_e)
end
