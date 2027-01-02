# Polyhedral start-system strategy registration, 2-stage toric/coefficient solve driver,
# direct `solve(H::ToricHomotopy, starts; ...)` hook, and public `polyhedral`/`PolyhedralTracker`.

##############################################################################
# 1. StartSystems Protocol Integration (`Polyhedral` & `AutoPolyhedralAlg`)
##############################################################################

"""
    Polyhedral()

Indicates the use of a polyhedral start system. This is the same as `start_system = :polyhedral`.
It can be given as the second argument to [`solve`](@ref HomotopyContinuation.HCCore.solve),
[`result_iterator`](@ref HomotopyContinuation.HCCore.result_iterator),
[`solve_many`](@ref HomotopyContinuation.HCCore.solve_many) and
[`paths_to_track`](@ref HomotopyContinuation.StartSystems.paths_to_track).
"""
struct Polyhedral <: AbstractStartSystem end
Base.show(io::IO, ::Polyhedral) = print(io, "Polyhedral()")
Base.show(io::IO, ::MIME"text/plain", x::Polyhedral) = show(io, x)

const PolyhedralAlg = Polyhedral
struct AutoPolyhedralAlg <: AbstractStartSystem end

start_system_symbol(::Polyhedral) = :polyhedral
start_system_symbol(::AutoPolyhedralAlg) = :auto

export Polyhedral

needs_unlimited_support(::PolyhedralAlg) = true

function choose_start_strategy(
        ::PolyhedralAlg, sys::ModelKit.System, n::Int,
        supports, coeffs, degs::Vector{Int}, explicit_groups, has_explicit_kw::Bool
    )
    return (;
        status = :ok, chosen = PolyhedralAlg(), supports, coeffs, degs,
        groups = Vector{Int}[], D_mh = zeros(Int, 0, 0), is_large_dag = false,
    )
end

function choose_start_strategy(
        ::AutoPolyhedralAlg, sys::ModelKit.System, n::Int,
        supports, coeffs, degs::Vector{Int}, explicit_groups, has_explicit_kw::Bool
    )
    res, groups_mh = auto_core_short_circuit(
        sys, n, supports, coeffs, degs,
        explicit_groups, has_explicit_kw
    )
    res === nothing || return res
    return (;
        status = :ok, chosen = PolyhedralAlg(), supports, coeffs, degs,
        groups = groups_mh, D_mh = group_degree_matrix(supports, groups_mh),
        is_large_dag = false,
    )
end

function count_strategy_paths(
        ::PolyhedralAlg, alg::AbstractStartSystem, st;
        only_torus::Bool, workers::Int
    )
    prep = _prepare_polyhedral_supports(st.supports, st.coeffs; only_torus)
    prep === nothing && return 0
    mv = count_mixed_volume(prep[1]; workers)
    if alg isa AutoPolyhedralAlg
        d_mh = multihomogeneous_bezout_number(st.D_mh, Int[length(g) for g in st.groups])
        return min(mv, d_mh)
    end
    return mv
end

function build_start(
        ::PolyhedralAlg, alg::AbstractStartSystem,
        sys_work::ModelKit.System, st, sc::TorusScaling, scaled_coeffs;
        only_torus::Bool, balance::Bool, rng::Random.AbstractRNG, workers::Int
    )
    is_auto = alg isa AutoPolyhedralAlg
    # In `:auto` affine mode with a multi-homogeneous partition (k >= 2, D_mH < D_TD),
    # switch immediately to 1-stage `:multihomogeneous` whenever MV >= D_mH!
    abort_mv = if is_auto && !only_torus && length(st.groups) >= 2
        D_mH_chk = mbezout_dp(st.D_mh, Int[length(g) for g in st.groups])
        D_TD_chk = checked_bezout_product(st.degs)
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
        return build_single_stage_start(MultiHomogeneousAlg(), sys_work, st, sc, scaled_coeffs, rng)
    elseif pstat === :ok
        return (
            mode = :bundle, H = built.H_toric, starts = built.starts,
            bundle = built, shifted_torus = only_torus,
        )
    elseif is_auto
        D_TD = checked_bezout_product(st.degs)
        D_mH = multihomogeneous_bezout_number(st.D_mh, Int[length(g) for g in st.groups])
        fallback = D_mH < D_TD ? MultiHomogeneousAlg() : TotalDegreeAlg()
        return build_single_stage_start(fallback, sys_work, st, sc, scaled_coeffs, rng)
    else
        error("MixedSubdivisions.fine_mixed_cells failed to compute a mixed subdivision.")
    end
end

bundle_name(::_PolyhedralBundle) = :polyhedral

function build_bundle_pools(
        built::_PolyhedralBundle, opts_eff, retrack_eff,
        verify::Symbol, inner_cert::Symbol, eg_eff, workers::Int
    )
    pool1 = build_solver_pool(built.H_toric, opts_eff, retrack_eff, :none, :none, nothing, workers)
    H_stage2 = CoefficientHomotopy(built.F_target_scaled, built.F_generic)
    pool2 = build_solver_pool(H_stage2, opts_eff, retrack_eff, verify, inner_cert, eg_eff, workers)
    return (pool1, pool2)
end

solve_bundle(bundle::_PolyhedralBundle; kwargs...) =
    _solve_polyhedral_core(bundle; kwargs...)

##############################################################################
# 2. Stage-1 ToricHomotopy Driver & Core Homotopy Hooks
##############################################################################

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
        return solve_core(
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
        return Result(
            PathResult[], Vector{Int}[], Int[], 0, Int[], seconds,
            nothing, nothing, SingularCluster[], :none, :regular
        )
    end

    n_sys = H1.table.n
    nw = max(1, min(workers, Threads.nthreads(:default), N))
    if pool === nothing
        homotopy_lu(H1, n_sys, n_sys)
        scale = compute_scale!(zeros(Float64, n_sys), starts)
        H1_op = solver_homotopy(H1)
        Hs = nw == 1 ? [H1_op] : [k == 1 ? H1_op : solver_homotopy(worker_homotopy(H1)) for k in 1:nw]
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
    s_idx = 0
    for opts_r in retrack
        s_idx += 1
        need_set = BitSet()
        for r in records
            is_nonsingular(r) || push!(need_set, r.start)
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
        need = collect(need_set)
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

    Result(
        records, conflicts, unsure, N, retracked, seconds,
        nothing, nothing, SingularCluster[], :none, :regular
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
        resolve_solve_options(
        H, targets, profile, options, retrack, certify, endgame,
        deflation, detours
    )
    if !H.has_cell_gauge
        return solve_core(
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
    recertify_on_original(R, H.F_generic, nothing; certify = cert_eff, workers, rtol)
end

# Direct `solve(H::ToricHomotopy, starts; ...)` override
Base.@nospecializeinfer @noinline function dispatch_solve_homotopy(
        H::ToricHomotopy,
        @nospecialize(starts::AbstractVector), d::Dict{Symbol, Any}
    )
    check_known_kwargs(nothing, d, SOLVE_HOMOTOPY_GENERIC_KWS)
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
        Int(get(() -> default_workers(H), d, :workers))
    )
end

Base.@nospecializeinfer @noinline function dispatch_solve_homotopy_typed(
        H::ToricHomotopy,
        @nospecialize(starts::AbstractVector),
        opts::SolveOptions,
    )::Result
    eg = solve_options_endgame_arg(opts)
    exp_arg = opts.has_expected ? opts.expected : length(starts)
    return Base.inferencebarrier(_solve_homotopy_toric_impl)(
        H, starts,
        solve_options_targets_sym(opts),
        solve_options_profile_sym(opts),
        solve_options_tracker_arg(opts),
        nothing,
        solve_options_verify_sym(opts),
        solve_options_certify_sym(opts),
        eg,
        solve_options_deflation_arg(opts),
        solve_options_detours_arg(opts),
        exp_arg,
        opts.rtol,
        solve_options_workers(opts, H),
    )::Result
end

checkpoint_start_data(H::ToricHomotopy) = (
    :toric, H.table, H.cell_c_hat, H.cell_m_hat,
    H.cell_ρ, H.cell_e, H.has_cell_gauge, H.cell_of_path, Checkpoints.content_hash(H.F_generic.system),
)

homotopy_progress_label(::ToricHomotopy) = "polyhedral"

##############################################################################
# 3. 2-Stage Smart Amoeba-Matched Polyhedral Execution
##############################################################################

Base.@nospecializeinfer function _solve_polyhedral_core(
        bundle::_PolyhedralBundle;
        targets::Symbol,
        profile::Symbol,
        @nospecialize(options::TrackerOptions),
        @nospecialize(retrack),
        verify::Symbol,
        certify::Symbol,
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
        fill_residuals::Bool = true,
    )
    with_single_blas_thread() do
        _solve_polyhedral_core_impl(
            bundle, targets, profile, options, retrack, verify, certify,
            endgame, deflation, detours, expected, rtol, workers, pool1, pool2, batches, starts,
            fill_residuals
        )
    end
end

Base.@nospecializeinfer @noinline function _solve_polyhedral_core_impl(
        bundle::_PolyhedralBundle,
        targets::Symbol,
        profile::Symbol,
        @nospecialize(options::TrackerOptions),
        @nospecialize(retrack),
        verify::Symbol,
        certify::Symbol,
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
        fill_residuals::Bool = true,
    )
    t0 = time()
    H1 = (pool1 === nothing ? bundle.H_toric : unwrap_homotopy(pool1.Hs[1]))::ToricHomotopy
    n_sys = size(H1.cell_e, 1)
    n_cells = size(H1.cell_e, 2)
    extreme_cells = falses(H1.has_cell_gauge ? n_cells : 0)
    for cid in eachindex(extreme_cells), j in 1:n_sys
        abs(H1.cell_e[j, cid]) >= _STAGE2_EXTREME_GAUGE_BITS && (extreme_cells[cid] = true)
    end
    has_extreme = any(extreme_cells)
    path_cids = if has_extreme
        starts === bundle.starts ? copy(H1.cell_of_path) : Int32[s.cell_id for s in starts]
    else
        Int32[]
    end
    skip_unscale = has_extreme ? extreme_cells : nothing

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
    R1.stopped && return stopped_result(empty_solve_result(targets, certify, endgame; expected))
    t_toric = time() - t0

    idx1 = Int[]
    for r in R1.records
        is_nonsingular(r) && push!(idx1, r.start)
    end
    if !has_extreme
        s1_starts = any(i -> R1.records[i].x_ext !== nothing, idx1) ?
            Any[R1.records[i].x_ext !== nothing ? R1.records[i].x_ext : R1.records[i].x for i in idx1] :
            Vector{ComplexF64}[R1.records[i].x for i in idx1]

        H_stage2 = pool2 === nothing ? CoefficientHomotopy(bundle.F_target_scaled, bundle.F_generic) : pool2.Hs[1]
        R2 = solve_core(
            H_stage2, s1_starts; targets, profile, options, retrack,
            verify, certify, endgame, deflation, detours, expected, rtol, workers, pool = pool2,
            batches, fill_residuals
        )

        records = Vector{PathResult}(undef, length(starts))
        for r in R1.records
            is_nonsingular(r) && continue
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
        return Result(
            records, Vector{Int}[idx1[c] for c in R2.conflicts], idx1[R2.unsure], expected,
            retracked, seconds, R2.certification, R2.endgame, clusters, :two_stage, R2.targets
        )
    end

    Base.inferencebarrier(_solve_polyhedral_extreme)(
        bundle, H1, R1, idx1, path_cids,
        extreme_cells, n_sys, t_toric, targets, profile, options, retrack, verify, certify,
        endgame, deflation, detours, expected, rtol, workers, pool2, batches, starts,
        fill_residuals
    )::Result
end

mutable struct _PolyExtremeAcc
    const records::Vector{PathResult}
    const merged_conflicts::Vector{Vector{Int}}
    const merged_unsure::Vector{Int}
    const merged_clusters::Vector{SingularCluster}
    const merged_retracked::Vector{Int}
    const seconds::Dict{Symbol, Float64}
    merged_targets::Symbol
    merged_eg::Union{Nothing, EndgameOptions}
end

function _absorb_extreme_group!(
        acc::_PolyExtremeAcc, R_grp::Result, grp_idx::Vector{Int},
        e_vec::Union{Nothing, Vector{Int}}
    )
    recs, cls = e_vec === nothing ? (R_grp.records, R_grp.clusters) :
        unscale_records_and_clusters(R_grp, e_vec)
    for r in recs
        r.start = grp_idx[r.start]
        r.cluster = 0
        acc.records[r.start] = r
    end
    for c in R_grp.conflicts
        push!(acc.merged_conflicts, grp_idx[c])
    end
    for u in R_grp.unsure
        push!(acc.merged_unsure, grp_idx[u])
    end
    for cl in cls
        gm = grp_idx[cl.members]
        push!(
            acc.merged_clusters, SingularCluster(
                gm, cl.point, cl.multiplicity, cl.windings,
                cl.consistent, cl.dim, cl.isolated
            )
        )
        cid_new = length(acc.merged_clusters)
        for m in gm
            acc.records[m].cluster = cid_new
        end
    end
    if length(R_grp.retracked) > length(acc.merged_retracked)
        old_len = length(acc.merged_retracked)
        resize!(acc.merged_retracked, length(R_grp.retracked))
        for k in (old_len + 1):length(acc.merged_retracked)
            acc.merged_retracked[k] = 0
        end
    end
    for k in eachindex(R_grp.retracked)
        acc.merged_retracked[k] += R_grp.retracked[k]
    end
    for (sym, dt) in R_grp.seconds
        acc.seconds[sym] = get(acc.seconds, sym, 0.0) + dt
    end
    acc.merged_targets = R_grp.targets
    acc.merged_eg = R_grp.endgame
    return nothing
end

Base.@nospecializeinfer @noinline function _solve_polyhedral_extreme(
        bundle::_PolyhedralBundle, H1::ToricHomotopy, R1::Result, idx1::Vector{Int},
        path_cids::Vector{Int32}, extreme_cells::BitVector, n_sys::Int, t_toric::Float64,
        targets::Symbol, profile::Symbol, @nospecialize(options::TrackerOptions),
        @nospecialize(retrack), verify::Symbol, certify::Symbol, @nospecialize(endgame),
        deflation::DeflationOptions, detours::DetourOptions, @nospecialize(expected),
        rtol::Float64, workers::Int, @nospecialize(pool2), @nospecialize(batches),
        @nospecialize(starts), fill_residuals::Bool = true,
    )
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

    records = Vector{PathResult}(undef, length(starts))
    for r in R1.records
        is_nonsingular(r) && continue
        endgame === nothing || (r.kind = :failed)
        records[r.start] = r
    end
    acc = _PolyExtremeAcc(
        records, Vector{Int}[], Int[], SingularCluster[], copy(R1.retracked),
        Dict{Symbol, Float64}(
            :toric => t_toric, :first => 0.0, :retrack => 0.0,
            :verify => 0.0, :endgame => 0.0, :certify => 0.0
        ),
        targets, endgame
    )

    if !isempty(normal_idx)
        n_starts = any(i -> R1.records[i].x_ext !== nothing, normal_idx) ?
            Any[R1.records[i].x_ext !== nothing ? R1.records[i].x_ext : R1.records[i].x for i in normal_idx] :
            Vector{ComplexF64}[R1.records[i].x for i in normal_idx]
        H_norm = pool2 === nothing ? CoefficientHomotopy(bundle.F_target_scaled, bundle.F_generic) : pool2.Hs[1]
        R_norm = solve_core(
            H_norm, n_starts; targets, profile, options, retrack,
            verify, certify = :none, endgame, deflation, detours, expected = nothing,
            rtol, workers, pool = pool2, batches, fill_residuals
        )
        R_norm.stopped && return stopped_result(empty_solve_result(targets, certify, endgame; expected))
        _absorb_extreme_group!(acc, R_norm, normal_idx, nothing)
    end
    for e_vec in extreme_keys
        ref_cid, grp_idx = extreme_map[e_vec]
        g_starts = any(i -> R1.records[i].x_ext !== nothing, grp_idx) ?
            Any[R1.records[i].x_ext !== nothing ? R1.records[i].x_ext : R1.records[i].x for i in grp_idx] :
            Vector{ComplexF64}[R1.records[i].x for i in grp_idx]
        H_e = _build_gauged_stage2_homotopy(bundle, e_vec, ref_cid)
        R_e = solve_core(
            H_e, g_starts; targets, profile, options, retrack,
            verify, certify = :none, endgame, deflation, detours, expected = nothing,
            rtol, workers, pool = nothing, batches, fill_residuals = false
        )
        R_e.stopped && return stopped_result(empty_solve_result(targets, certify, endgame; expected))
        _absorb_extreme_group!(acc, R_e, grp_idx, e_vec)
    end

    sort!(acc.merged_conflicts; by = first)
    sort!(acc.merged_unsure)
    R_merged = Result(
        acc.records, acc.merged_conflicts, acc.merged_unsure, expected,
        acc.merged_retracked, acc.seconds, nothing, acc.merged_eg, acc.merged_clusters,
        :two_stage, acc.merged_targets
    )
    certify === :none && return R_merged
    recertify_on_original(R_merged, bundle.F_target_scaled, nothing; certify, workers, rtol)
end

##############################################################################
# 4. Public `PolyhedralTracker` & `polyhedral`
##############################################################################

export PolyhedralTracker, polyhedral

"""
    PolyhedralTracker

This tracker realises the two step approach of the polyhedral homotopy.
See also [`polyhedral`](@ref).
"""
const PolyhedralTracker = Solver{ToricHomotopy}

"""
    polyhedral(F; only_non_zero = false, options...)

Solve the system `F` in two steps: first solve a generic system derived from the support
of `F` using a polyhedral homotopy as proposed in [^HS95], then perform a
coefficient-parameter homotopy towards `F`.
This returns a path tracker and an iterator to compute the start solutions. It is the same as
`solver_startsolutions(F; start_system = :polyhedral, options...)`.

If `only_non_zero` is `true`, then only the solutions with non-zero coordinates are computed.
In this case the number of paths to track is equal to the
mixed volume of the Newton polytopes of `F`.

If `only_non_zero` is `false`, then all isolated solutions of `F` are computed.
In this case the number of paths to track is equal to the
mixed volume of the convex hulls of ``supp(F_i) ∪ \\{0\\}`` where ``supp(F_i)`` is the support
of ``F_i``. See also [^LW96].

    polyhedral(support, coefficients; options...)

It is also possible to provide directly the support and coefficients of the system `F` to be solved.
The columns of the matrix `support[i]` are the exponents of the `i`-th polynomial, and `coefficients[i]` are the corresponding coefficients.

[^HS95]: Birkett Huber and Bernd Sturmfels. "A Polyhedral Method for Solving Sparse Polynomial Systems." Mathematics of Computation, vol. 64, no. 212, 1995, pp. 1541–1555
[^LW96]: T.Y. Li and Xiaoshen Wang. "The BKK root count in C^n". Math. Comput. 65, 216 (October 1996), 1477–1484.
"""
polyhedral(F; kwargs...) = solver_startsolutions(F; start_system = :polyhedral, kwargs...)
function polyhedral(support, coeffs; kwargs...)
    for row in coeffs, c in row
        z = ComplexF64(c)
        isfinite(z) && (!iszero(z) || iszero(c)) ||
            throw(ArgumentError("coefficient outside the range of ComplexF64"))
    end
    isempty(support) && throw(ArgumentError("expected at least one equation"))
    n = size(first(support), 1)
    all(A -> size(A, 1) == n, support) ||
        throw(ArgumentError("the supports have different numbers of variables"))
    length(support) == length(coeffs) && all(size.(support, 2) .== length.(coeffs)) ||
        throw(ArgumentError("the numbers of terms and coefficients do not coincide"))
    variables = ModelKit.Variable[ModelKit.Variable(:x, i) for i in 1:n]
    return polyhedral(ModelKit.System(support, coeffs; variables); kwargs...)
end
