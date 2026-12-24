export Solver

# Pre-allocated worker pool owned by a reusable `Solver`. Retargeting `Solver` to new
# `(start_parameters, target_parameters)` updates `Hs`, `Ws`, `Hs_rev`, `Ws_rev`, `Es`,
# and cached chart bundles in place, eliminating repeated preprocessing, symbolic analysis,
# LU planning, and buffer allocation across repeated solves.
mutable struct _SolverPool{H <: AbstractSolverHomotopy, T <: Tracker{H}, R, V, BW, EG, DC}
    Hs::Vector{H}
    Ws_ref::Base.RefValue{Union{Nothing, Vector{BW}}}
    Ts_first::Vector{T}
    Ts_retrack::R
    Hs_rev::Union{Nothing, Vector{H}}
    Ts_rev::V
    Ws_rev_ref::Base.RefValue{Union{Nothing, Vector{BW}}}
    Es::EG
    chart_templates::Union{Nothing, ChartTemplateDict}
    ccs::Union{Nothing, Vector{CertifyCache}}
    dcs::Vector{DC}
    scale_buf::Vector{Float64}
end

Base.@nospecializeinfer @noinline function _build_solver_pool(
        @nospecialize(H::AbstractSolverHomotopy),
        @nospecialize(options::TrackerOptions), @nospecialize(retrack),
        verify::VerifyMode.T, certify::CertifyMode.T, @nospecialize(endgame::Union{Nothing, EndgameOptions}),
        workers::Int
    )
    H = solver_homotopy(H)
    m_sys, n_sys = size(H)
    m_sys >= n_sys || _throw_underdetermined(m_sys, n_sys)
    F_t, _ = target_system_and_params(H)
    csys = certifiable(F_t)
    certify === CertifyMode.None || csys !== nothing || throw(
        ArgumentError(
            "certify = :$(_to_symbol(certify)) needs an InterpretedSystem; pass certify = :none"
        )
    )
    # Warm symbolic LU / geometry / certification metadata once serially before worker fork.
    homotopy_lu(H, m_sys, n_sys)
    if F_t isa ModelKit.InterpretedSystem
        system_geometry(F_t.system)
    end
    nw = max(1, min(workers, Threads.nthreads(:default)))
    Hs = [k == 1 ? H : worker_homotopy(H) for k in 1:nw]
    forcing = endgame !== nothing && endgame.boundary_forcing
    opts_first = endgame === nothing ? options : _first_pass_boundary_options(options, forcing)
    Ts_first = [Tracker(Hs[k], opts_first, forcing) for k in 1:nw]
    # Each retry can select a different factorization.
    Ts_retrack = map(o -> [Tracker(Hs[k]; options = o) for k in 1:nw], retrack)
    need_batch = _can_batch_track(Ts_first) || any(_can_batch_track, Ts_retrack) ||
        (endgame !== nothing && can_batch_track(H, with_options(options; mode = :main)))
    BW = BatchWorkspace{typeof(H), typeof(batch_eval_target(H))}
    Ws_ref = Base.RefValue{Union{Nothing, Vector{BW}}}(
        need_batch ? _make_batch_workspaces(Hs) : nothing
    )
    Hs_rev = nothing
    Ts_rev = nothing
    Ws_rev_ref = Base.RefValue{Union{Nothing, Vector{BW}}}(nothing)
    if verify !== VerifyMode.None
        rev_opts = _reverse_options(options.factorization)
        if endgame === nothing && can_reverse(H)
            Hs_rev = [reverse(Hs[k]) for k in 1:nw]
            Ts_rev = [Tracker(Hs_rev[k]; options = rev_opts) for k in 1:nw]
            if _can_batch_track(Ts_rev)
                Ws_rev_ref[] = _make_batch_workspaces(Hs_rev)
            end
        else
            Ts_rev = [Tracker(Hs[k]; options = rev_opts) for k in 1:nw]
        end
    end
    scale_buf = ones(Float64, n_sys)
    chart_templates = endgame === nothing ? nothing : ChartTemplateDict()
    Es = if endgame === nothing
        nothing
    else
        dummy_starts = Vector{ComplexF64}[ones(ComplexF64, n_sys)]
        _make_endgame_workers(
            Hs, dummy_starts; options, endgame, certify_level = _to_symbol(certify),
            scale = scale_buf, chart_templates
        )
    end
    ccs = if certify === CertifyMode.None || csys === nothing
        nothing
    elseif Es !== nothing && Es[1].cert_cache !== nothing
        # Reuse task-private CertifyCache already allocated inside each Endgame worker.
        CertifyCache[Ew.cert_cache::CertifyCache for Ew in Es]
    else
        _make_certify_caches([certifiable(first(target_system_and_params(Hs[k]))) for k in 1:nw], nw)
    end
    dcs = [DuplicateCache(first(target_system_and_params(Hs[k]))) for k in 1:nw]
    _SolverPool(
        Hs, Ws_ref, Ts_first, Ts_retrack, Hs_rev, Ts_rev, Ws_rev_ref,
        Es, chart_templates, ccs, dcs, scale_buf
    )
end

"""
    Solver(H::ParameterHomotopy; targets = :isolated, profile = :default, ...)
    Solver(F; start_parameters = nothing, target_parameters = nothing, path = :linear, ...)

Pre-allocated reusable homotopy solver splitting system preprocessing, symbolic tearing,
LU structure analysis, `SystemGeometry`, and worker workspace/tracker/endgame/certification
buffer allocation out of [`solve`](@ref).

Call `solve(S, starts; start_parameters = ..., target_parameters = ...)` repeatedly across
different parameter pairs and start sets without redoing preprocessing or reallocating
solver workspaces.
"""
struct _SolverBootstrapOpts{A <: AbstractStartSystemAlgorithm, VG}
    alg::A
    only_torus::Bool
    variable_groups::VG
    scaling::ScalingMode.T
    seed::Union{Nothing, Int64, UInt64}
    balance::Bool
    chart::Union{Nothing, @NamedTuple{groups::Vector{Vector{Int}}, forms::ModelKit.System}}
    fixed_rows::Int
    projective_groups::Union{Nothing, Vector{Vector{Int}}}
end

const _LiftBufs = Tuple{
    ModelKit.Interpreter{Vector{ComplexDF64}}, Vector{ComplexDF64}, Vector{ComplexDF64},
}

mutable struct Solver{H <: AbstractSolverHomotopy, R, Tag, P, CS, BS, AB, BO}
    base_H::H
    targets::SolveTargets.T
    profile::SolveProfile.T
    options::TrackerOptions{Tag}
    retrack::R
    verify::VerifyMode.T
    certify::CertifyMode.T
    endgame::Union{Nothing, EndgameOptions}
    deflation::DeflationOptions
    detours::DetourOptions
    rtol::Float64
    normalize::Float64
    normalize_path::NormalizePath.T
    workers::Int
    tearing::TearingMode.T
    pool::P # _SolverPool or nothing (when torn delegates to core_solver)
    torn::Union{Nothing, ModelKit.TornSystem}
    torn_plan::Union{Nothing, _TornPlan}
    core_solver::CS # Union{Nothing,Solver}
    lift_bufs::Union{Nothing, _LiftBufs}
    base_starts::BS # Cached generic-fiber starts for parametric bootstrap
    base_p0::Union{Nothing, Vector{ComplexF64}}
    ab_initio::AB
    bootstrap_opts::BO
end

function _with_bootstrap_opts(S::Solver{H, R, Tag, P, CS, BS, AB}, bo::BO) where {H, R, Tag, P, CS, BS, AB, BO}
    return Solver{H, R, Tag, P, CS, BS, AB, BO}(
        S.base_H, S.targets, S.profile, S.options, S.retrack, S.verify, S.certify,
        S.endgame, S.deflation, S.detours, S.rtol, S.normalize, S.normalize_path,
        S.workers, S.tearing, S.pool, S.torn, S.torn_plan, S.core_solver, S.lift_bufs,
        S.base_starts, S.base_p0, S.ab_initio, bo
    )
end

function Solver(@nospecialize(H::ParameterHomotopy), opts::SolveOptions)
    eg_in = opts.endgame_mode === EndgameMode.Custom ? opts.endgame : opts.endgame_mode
    det_in = opts.detour_mode === DetourMode.Custom ? opts.detours : opts.detour_mode
    return _solver_param_impl(
        H,
        opts.targets,
        opts.profile,
        opts.use_custom_options ? opts.options : nothing,
        opts.use_custom_retrack ? opts.retrack : nothing,
        opts.verify,
        opts.certify,
        eg_in,
        opts.use_custom_deflation ? opts.deflation : nothing,
        det_in,
        opts.rtol,
        opts.normalize,
        opts.normalize_path,
        opts.workers,
        opts.tearing,
    )
end

function Solver(
        @nospecialize(H::ParameterHomotopy);
        targets = SolveTargets.Isolated, profile = SolveProfile.Default,
        options = _UNSET, tracker_options = nothing, retrack = nothing,
        verify = VerifyMode.Retracked, certify = CertifyMode.Auto,
        endgame = _UNSET, endgame_options = nothing,
        deflation = nothing, detours = DetourMode.Default,
        rtol::Real = 1.0e-6, normalize::Real = 1.0e6,
        normalize_path = NormalizePath.Auto, workers = nothing, threading = nothing,
        tearing = TearingMode.Safe
    )
    opts = _merge_solve_options(
        default_solve_options(H);
        targets, profile, options, tracker_options, retrack, verify, certify,
        endgame, endgame_options, deflation, detours, rtol,
        normalize, normalize_path, workers, threading, tearing
    )
    return Solver(H, opts)
end

Base.@nospecializeinfer @noinline function _build_torn_param_solver(
        @nospecialize(H_own::ParameterHomotopy),
        torn::ModelKit.TornSystem, targets::SolveTargets.T, profile::SolveProfile.T,
        @nospecialize(opts_eff), @nospecialize(retrack_eff), verify::VerifyMode.T,
        cert_eff::CertifyMode.T, @nospecialize(eg_eff), def_eff::DeflationOptions,
        det_eff::DetourOptions, rtol::Float64, normalize::Float64,
        normalize_path::NormalizePath.T, workers::Int, tear_mode::TearingMode.T
    )
    plan = _torn_plan(H_own.F, torn)
    H_core = ParameterHomotopy(plan.F_core, copy(H_own.p), copy(H_own.q); path = H_own.path, bend = H_own.bend[])
    core_solver = _solver_param_impl(
        H_core, targets, profile, opts_eff,
        retrack_eff, verify, cert_eff, eg_eff, def_eff, det_eff, rtol, normalize,
        normalize_path, workers, TearingMode.None
    )
    n_core = length(torn.core_var_indices)
    n_full = length(torn.original.variables)
    ev_dd = ModelKit.tapes(plan.F_lift.cache, Vector{ComplexDF64}).eval
    lift_bufs = (ev_dd, zeros(ComplexDF64, n_core), zeros(ComplexDF64, n_full))
    Solver{
        typeof(H_own), typeof(retrack_eff), typeof(opts_eff.factorization), Nothing,
        typeof(core_solver), Union{Nothing, Vector{Vector{ComplexF64}}}, Nothing, Nothing,
    }(
        H_own, targets, profile, opts_eff, retrack_eff, verify, cert_eff,
        eg_eff, def_eff, det_eff, Float64(rtol), Float64(normalize), normalize_path,
        workers, tear_mode, nothing, torn, plan, core_solver, lift_bufs,
        nothing, nothing, nothing, nothing
    )
end

Base.@nospecializeinfer @noinline function _solver_param_impl(
        @nospecialize(H::ParameterHomotopy),
        targets::SolveTargets.T, profile::SolveProfile.T,
        @nospecialize(options), @nospecialize(retrack), verify::VerifyMode.T,
        certify::CertifyMode.T, @nospecialize(endgame), @nospecialize(deflation),
        @nospecialize(detours), rtol::Float64, normalize::Float64,
        normalize_path::NormalizePath.T, workers::Int, tearing::TearingMode.T
    )::Solver
    workers > 0 || throw(ArgumentError("workers must be positive"))
    workers == 1 || has_worker_homotopy(H) || throw(
        ArgumentError(
            "no task-owned evaluator for $(typeof(H.F)); use workers = 1"
        )
    )
    tear_mode = tearing === TearingMode.Auto ? TearingMode.Safe : tearing
    opts_eff, retrack_eff, cert_eff, eg_eff, def_eff, det_eff =
        _resolve_solve_options(
        H, targets, profile, options, retrack, certify, endgame,
        deflation, detours
    )
    # Own private copies of p, q so retargeting `Solver` never mutates caller's `H`.
    H_own = ParameterHomotopy(H.F, copy(H.p), copy(H.q); path = H.path, bend = H.bend[])
    if tear_mode !== TearingMode.None && H_own.F isa ModelKit.InterpretedSystem
        torn = _maybe_tear_system(H_own.F.system; mode = tear_mode, parameter_homotopy = true)
        if torn !== nothing
            return Base.inferencebarrier(_build_torn_param_solver)(
                H_own, torn, targets, profile,
                opts_eff, retrack_eff, verify, cert_eff, eg_eff, def_eff, det_eff, rtol,
                normalize, normalize_path, workers, tear_mode
            )::Solver
        end
    end
    pool = _build_solver_pool(H_own, opts_eff, retrack_eff, verify, cert_eff, eg_eff, workers)
    Solver{
        typeof(H_own), typeof(retrack_eff), typeof(opts_eff.factorization), typeof(pool),
        Nothing, Union{Nothing, Vector{Vector{ComplexF64}}}, Nothing, Nothing,
    }(
        H_own, targets, profile, opts_eff, retrack_eff, verify, cert_eff,
        eg_eff, def_eff, det_eff, Float64(rtol), Float64(normalize), normalize_path,
        workers, tear_mode, pool, nothing, nothing, nothing, nothing,
        nothing, nothing, nothing, nothing
    )
end

Base.@nospecializeinfer function _build_nonparametric_solver(
        @nospecialize(F::_StartSystemInput),
        alg::AbstractStartSystemAlgorithm = AutoStartSystem();
        @nospecialize(square::Union{Nothing, SquaredSystem} = nothing),
        only_torus::Bool = false,
        balance::Bool = false,
        @nospecialize(variable_groups::Union{Nothing, AbstractVector} = nothing),
        scaling::ScalingMode.T = ScalingMode.Auto,
        @nospecialize(seed::Union{Nothing, Integer} = nothing),
        targets::SolveTargets.T = SolveTargets.Isolated,
        profile::SolveProfile.T = SolveProfile.Default,
        @nospecialize(options::Union{Nothing, TrackerOptions} = nothing),
        @nospecialize(retrack = nothing),
        verify::VerifyMode.T = VerifyMode.Retracked,
        certify::CertifyMode.T = CertifyMode.Auto,
        @nospecialize(endgame::Union{Nothing, EndgameOptions, EndgameMode.T} = EndgameMode.Auto),
        @nospecialize(deflation::Union{Nothing, DeflationOptions} = nothing),
        @nospecialize(detours::Union{DetourMode.T, DetourOptions} = DetourMode.Default),
        rtol::Float64 = 1.0e-6,
        @nospecialize(normalize::Real = 1.0e6),
        normalize_path::NormalizePath.T = NormalizePath.Auto,
        workers::Int = _default_workers(),
        tearing::TearingMode.T = TearingMode.Safe,
        fixed_rows::Int = 0,
    )
    _build_nonparametric_solver_impl(
        F, square, alg, only_torus, balance,
        variable_groups, scaling, seed, targets, profile, options, retrack, verify,
        certify, endgame, deflation, detours, rtol, Float64(normalize), normalize_path,
        workers, tearing, fixed_rows
    )
end

Base.@nospecializeinfer @noinline function _build_nonparametric_solver_impl(
        @nospecialize(F::_StartSystemInput),
        @nospecialize(square),
        alg::AbstractStartSystemAlgorithm,
        only_torus::Bool,
        balance::Bool,
        @nospecialize(variable_groups),
        scaling::ScalingMode.T,
        @nospecialize(seed),
        targets::SolveTargets.T,
        profile::SolveProfile.T,
        @nospecialize(options),
        @nospecialize(retrack),
        verify::VerifyMode.T,
        certify::CertifyMode.T,
        @nospecialize(endgame),
        @nospecialize(deflation),
        @nospecialize(detours),
        rtol::Float64,
        normalize::Float64,
        normalize_path::NormalizePath.T,
        workers::Int,
        tearing::TearingMode.T,
        fixed_rows::Int,
    )
    workers > 0 || throw(ArgumentError("workers must be positive"))
    tear_mode = tearing === TearingMode.Auto ? TearingMode.Safe : tearing

    sys_orig = _unwrap_modelkit_system(F)
    F_orig_interp = _unwrap_interpreted_system(F)
    _check_polynomial_and_dims(sys_orig)
    opts_eff, retrack_eff, cert_eff, eg_eff, def_eff, det_eff =
        _resolve_solve_options(
        sys_orig, targets, profile, options, retrack, certify, endgame,
        deflation, detours
    )

    torn = _maybe_tear_ab_initio(
        sys_orig, alg; mode = tear_mode, only_torus,
        variable_groups, workers
    )
    sys_work = torn === nothing ? sys_orig : torn.system
    torn !== nothing && (fixed_rows = 0)
    m_w, n_w = size(sys_work)
    S_sq = nothing
    F_cert_core = torn === nothing ? F_orig_interp : ModelKit.InterpretedSystem(sys_work)
    if m_w > n_w
        S_sq = isnothing(square) ?
            square_up(sys_work; mode = fixed_rows > 0 ? :degree : :matroid, fixed = fixed_rows, seed) :
            square
        size(S_sq.squared, 1) == n_w || throw(
            ArgumentError(
                "Overdetermined system ($m_w × $n_w) is rank-deficient (generic rank $(size(S_sq.squared, 1)) < $n_w)."
            )
        )
        sys_work = S_sq.squared.system
        F_cert_core = S_sq.squared
    end

    st = _analyze_start_strategy(sys_work, alg; only_torus, variable_groups)
    rng = seed === nothing ? Random.Xoshiro(0x574e445253544152) : Random.Xoshiro(UInt64(hash(seed)))
    if st.status === :inconsistent
        H_dummy = ParameterHomotopy(F_cert_core, ComplexF64[], ComplexF64[])
        plan = _AbInitioSolverPlan(
            :inconsistent, F_orig_interp, F_orig_interp, torn, S_sq,
            identity_torus_scaling(n_w), false, F_cert_core, Vector{ComplexF64}[], nothing, nothing
        )
        return Solver(
            H_dummy, targets, profile, opts_eff, retrack_eff, verify, cert_eff,
            eg_eff, def_eff, det_eff, Float64(rtol), Float64(normalize), normalize_path,
            workers, tear_mode, nothing, torn, nothing, nothing, nothing,
            nothing, nothing, plan, nothing
        )
    end

    sc, scaled_coeffs = if scaling === ScalingMode.Auto && st.supports !== nothing
        compute_torus_scaling(st.supports, st.coeffs)
    else
        (identity_torus_scaling(n_w), st.coeffs)
    end
    need_recert = !sc.is_identity
    inner_cert = (need_recert && eg_eff === nothing) ? CertifyMode.None : cert_eff

    spec = _build_ab_initio_start(
        sys_work, alg, st, sc, scaled_coeffs;
        only_torus, balance, rng, workers
    )
    if spec.mode === :zero_mv
        H_dummy = ParameterHomotopy(F_cert_core, ComplexF64[], ComplexF64[])
        plan = _AbInitioSolverPlan(
            :zero_mv, F_orig_interp, F_orig_interp, torn, S_sq,
            sc, only_torus, F_cert_core, Vector{ComplexF64}[], nothing, nothing
        )
        return Solver(
            H_dummy, targets, profile, opts_eff, retrack_eff, verify, cert_eff,
            eg_eff, def_eff, det_eff, Float64(rtol), Float64(normalize), normalize_path,
            workers, tear_mode, nothing, torn, nothing, nothing, nothing,
            nothing, nothing, plan, nothing
        )
    elseif spec.bundle !== nothing
        H_stage1, pool1, pool2, bstarts = build_bundle_solver_pools(
            spec.bundle,
            opts_eff, retrack_eff, verify, inner_cert, eg_eff, workers
        )
        plan = _AbInitioSolverPlan(
            spec.mode, F_orig_interp, F_orig_interp, torn, S_sq,
            sc, only_torus, F_cert_core, bstarts, spec.bundle, pool2
        )
        return Solver(
            H_stage1, targets, profile, opts_eff, retrack_eff, verify, cert_eff,
            eg_eff, def_eff, det_eff, Float64(rtol), Float64(normalize), normalize_path,
            workers, tear_mode, pool1, torn, nothing, nothing, nothing,
            bstarts, nothing, plan, nothing
        )
    end
    pool = _build_solver_pool(spec.H, opts_eff, retrack_eff, verify, inner_cert, eg_eff, workers)
    plan = _AbInitioSolverPlan(
        :single_stage, F_orig_interp, F_orig_interp, torn, S_sq,
        sc, only_torus, F_cert_core, spec.starts, nothing, nothing
    )
    Solver(
        spec.H, targets, profile, opts_eff, retrack_eff, verify, cert_eff,
        eg_eff, def_eff, det_eff, Float64(rtol), Float64(normalize), normalize_path,
        workers, tear_mode, pool, torn, nothing, nothing, nothing,
        spec.starts, nothing, plan, nothing
    )
end

function Solver(
        @nospecialize(F::_StartSystemInput),
        alg::AbstractStartSystemAlgorithm,
        opts::SolveOptions;
        start_options::StartSystemOptions = StartSystemOptions(),
        start_parameters::Union{Nothing, AbstractVector} = nothing,
        target_parameters::Union{Nothing, AbstractVector} = start_options.target_parameters,
        path::Union{PathKind.T, Symbol} = PathKind.Linear,
        eager_bootstrap::Bool = true,
        projective = :auto,
    )
    input = F
    path_sym = _to_symbol(_as_path_kind(path))
    F, n_fixed_proj, proj_groups = _projective_patch_info(
        F, start_options.variable_groups, start_options.seed, projective
    )
    n_fixed = start_options.fixed_rows > 0 ? start_options.fixed_rows : n_fixed_proj
    np = ModelKit.nparameters(F)
    if np == 0 && start_parameters === nothing && target_parameters === nothing
        eg_in = opts.endgame_mode === EndgameMode.Custom ? opts.endgame : opts.endgame_mode
        det_in = opts.detour_mode === DetourMode.Custom ? opts.detours : opts.detour_mode
        S = _build_nonparametric_solver_impl(
            F, nothing, alg, start_options.only_torus, start_options.balance,
            start_options.variable_groups, start_options.scaling, start_options.seed,
            opts.targets, opts.profile,
            opts.use_custom_options ? opts.options : nothing,
            opts.use_custom_retrack ? opts.retrack : nothing,
            opts.verify, opts.certify, eg_in,
            opts.use_custom_deflation ? opts.deflation : nothing,
            det_in, opts.rtol, opts.normalize, opts.normalize_path,
            opts.workers, opts.tearing, n_fixed
        )
        if proj_groups !== nothing
            S = _with_bootstrap_opts(
                S,
                _SolverBootstrapOpts(
                    alg, start_options.only_torus, nothing, start_options.scaling,
                    _normalize_seed(start_options.seed),
                    start_options.balance, nothing, n_fixed, proj_groups
                )
            )
        end
        return S
    end
    F_int = F isa ModelKit.System ? ModelKit.InterpretedSystem(F) : F
    p = start_parameters === nothing ? ones(ComplexF64, np) : Vector{ComplexF64}(start_parameters)
    q = target_parameters === nothing ? ones(ComplexF64, np) : Vector{ComplexF64}(target_parameters)
    length(p) == np && length(q) == np || throw(DimensionMismatch("invalid parameter count"))
    S = Solver(ParameterHomotopy(F_int, p, q; path = path_sym), opts)
    if np > 0 || proj_groups !== nothing
        chart = F === input ? nothing :
            _chart_scaling(_unwrap_modelkit_system(input), F, start_options.variable_groups)
        S = _with_bootstrap_opts(
            S,
            _SolverBootstrapOpts(
                alg, start_options.only_torus, start_options.variable_groups,
                start_options.scaling, _normalize_seed(start_options.seed),
                start_options.balance, chart, n_fixed, proj_groups
            )
        )
    end
    if np > 0 && eager_bootstrap
        p0 = _generic_base_parameters(np, start_options.seed)
        R0 = _solve_ab_initio(
            F, alg; target_parameters = p0, only_torus = start_options.only_torus,
            variable_groups = start_options.variable_groups, scaling = start_options.scaling,
            seed = start_options.seed, balance = start_options.balance,
            targets = SolveTargets.Regular, certify = CertifyMode.None,
            workers = S.workers, fixed_rows = n_fixed
        )
        R0.stopped && throw(InterruptException())
        S.base_starts = solutions(R0)
        S.base_p0 = p0
        retarget_homotopy!(S.base_H, p0, isnothing(target_parameters) ? p0 : q)
    end
    return S
end

function Solver(
        @nospecialize(F::_StartSystemInput),
        alg::AbstractStartSystemAlgorithm;
        start_parameters::Union{Nothing, AbstractVector} = nothing,
        target_parameters::Union{Nothing, AbstractVector} = nothing,
        path = PathKind.Linear,
        eager_bootstrap::Bool = true,
        only_torus::Bool = false,
        balance::Bool = false,
        variable_groups::Union{Nothing, AbstractVector} = nothing,
        scaling = ScalingMode.Auto,
        seed::Union{Nothing, Integer} = nothing,
        projective = :auto,
        fixed_rows::Integer = 0,
        targets = SolveTargets.Isolated,
        profile = SolveProfile.Default,
        options = _UNSET,
        tracker_options = nothing,
        retrack = nothing,
        verify = VerifyMode.Retracked,
        certify = CertifyMode.Auto,
        endgame = _UNSET,
        endgame_options = nothing,
        deflation = nothing,
        detours = DetourMode.Default,
        rtol::Real = 1.0e-6,
        normalize::Real = 1.0e6,
        normalize_path = NormalizePath.Auto,
        workers = nothing,
        threading = nothing,
        tearing = TearingMode.Safe,
    )
    opts = SolveOptions(;
        targets, profile, options, tracker_options, retrack, verify, certify,
        endgame, endgame_options, deflation, detours, rtol,
        normalize, normalize_path, workers, threading, tearing
    )
    sopt = StartSystemOptions(;
        only_torus, balance, variable_groups, scaling, target_parameters, seed, fixed_rows
    )
    return Solver(
        F, alg, opts;
        start_options = sopt, start_parameters, target_parameters,
        path, eager_bootstrap, projective
    )
end

function Base.show(io::IO, S::Solver)
    m, n = size(S.base_H)
    np = S.base_H isa ParameterHomotopy ? length(S.base_H.p) : 0
    print(
        io, "Solver(", m, "×", n, ", ", np, " params, targets=:", _to_symbol(S.targets),
        ", profile=:", _to_symbol(S.profile), ", workers=", S.workers
    )
    S.torn === nothing || print(io, ", torn=", length(S.torn.core_var_indices), "/", n)
    S.ab_initio === nothing || print(io, ", ab_initio=:", S.ab_initio.mode)
    S.base_p0 === nothing || print(io, ", bootstrapped=", length(S.base_starts))
    return print(io, ")")
end

function _retarget_pool!(pool::_SolverPool, p::AbstractVector, q::AbstractVector, n::Int)
    Ws = pool.Ws_ref[]
    if Ws !== nothing && n > length(Ws)
        Ws = _make_batch_workspaces(pool.Hs)
        pool.Ws_ref[] = Ws
    end
    for k in 1:n
        retarget_homotopy!(pool.Hs[k], p, q)
        Ws !== nothing && init_batch_homotopy!(Ws[k], pool.Hs[k])
    end
    return nothing
end

Base.@nospecializeinfer @noinline _solve_torn_reusing(
    @nospecialize(S::Solver),
    @nospecialize(starts::AbstractVector), @nospecialize(expected), rtol::Float64
) =
    _solve_torn(
    S.base_H, S.torn::ModelKit.TornSystem, starts;
    targets = S.targets, profile = S.profile, options = S.options,
    retrack = S.retrack, verify = S.verify, certify = S.certify,
    endgame = S.endgame, deflation = S.deflation, detours = S.detours,
    expected, rtol, normalize = S.normalize, normalize_path = S.normalize_path,
    workers = S.workers, plan = S.torn_plan, core_solver = S.core_solver,
    lift_bufs = S.lift_bufs
)

Base.@constprop :aggressive function solve(
        @nospecialize(S::Solver), @nospecialize(starts::AbstractVector);
        start_parameters = nothing,
        target_parameters = nothing,
        expected = _UNSET,
        rtol::Real = S.rtol,
        progress = :auto, show_progress = nothing,
        catch_interrupt::Bool = false, iterator_only::Bool = false,
        bitmask = nothing, stop_early_cb = nothing
    )
    prog = _progress_option(progress, show_progress)
    rtol_f = Float64(rtol)
    if iterator_only
        _stream_requested(true, bitmask, stop_early_cb, catch_interrupt)
        return result_iterator(
            S, starts; start_parameters, target_parameters, bitmask, rtol = rtol_f
        )
    end
    if !isnothing(stop_early_cb)
        _stream_requested(false, bitmask, stop_early_cb, catch_interrupt)
        return _solve_reusing_starts_stop_early(
            S, starts, start_parameters, target_parameters, expected, rtol_f,
            prog, catch_interrupt, stop_early_cb
        )
    end
    isnothing(bitmask) || throw(ArgumentError("bitmask requires iterator_only"))
    return _solve_reusing_starts_entry(
        S, starts, start_parameters, target_parameters, expected, rtol_f,
        prog, catch_interrupt
    )
end

@inline function _solver_projective_groups(S::Solver)::Union{Nothing, Vector{Vector{Int}}}
    bo = S.bootstrap_opts
    return bo === nothing ? nothing : bo.projective_groups
end

function _prepare_reusing_starts(S::Solver, starts_in::AbstractVector)
    starts = _starts(starts_in)
    bo = S.bootstrap_opts
    bo_chart = bo === nothing ? nothing : bo.chart
    if bo_chart !== nothing && starts !== S.base_starts
        starts = _chart_starts(bo_chart, starts)
    end
    return starts
end

Base.@nospecializeinfer @noinline function _solve_reusing_starts_entry(
        @nospecialize(S::Solver),
        @nospecialize(starts_in::AbstractVector),
        @nospecialize(start_parameters), @nospecialize(target_parameters),
        @nospecialize(expected_in), rtol::Float64,
        @nospecialize(progress), catch_interrupt::Bool
    )::SolveResult
    starts = _prepare_reusing_starts(S, starts_in)
    exp_stream = expected_in === _UNSET ? nothing : expected_in
    R = _with_progress(progress, :solve, S.base_H, nothing; mode = :solve) do
        _with_interrupt_recovery(catch_interrupt, S.targets, exp_stream) do
            exp_val = expected_in === _UNSET ? (S.endgame === nothing ? length(starts) : nothing) : expected_in
            _solve_reusing_starts_impl(
                S, starts, start_parameters, target_parameters, exp_val, rtol
            )
        end
    end::SolveResult
    return _with_projective_groups(R, _solver_projective_groups(S))
end

Base.@nospecializeinfer @noinline function _solve_reusing_starts_stop_early(
        @nospecialize(S::Solver),
        @nospecialize(starts_in::AbstractVector),
        @nospecialize(start_parameters), @nospecialize(target_parameters),
        @nospecialize(expected_in), rtol::Float64,
        @nospecialize(progress), catch_interrupt::Bool, @nospecialize(stop_early_cb)
    )::SolveResult
    exp_stream = expected_in === _UNSET ? nothing : expected_in
    R = _with_progress(progress, :solve, S.base_H, nothing; mode = :solve) do
        _with_interrupt_recovery(catch_interrupt, S.targets, exp_stream) do
            it = result_iterator(
                S, starts_in; start_parameters, target_parameters, rtol
            )
            _solve_until(it, stop_early_cb, exp_stream)
        end
    end
    return _with_projective_groups(R, _solver_projective_groups(S))
end

Base.@nospecializeinfer function _solve_reusing(
        @nospecialize(S::Solver), @nospecialize(starts::AbstractVector);
        @nospecialize(start_parameters::Union{Nothing, AbstractVector} = nothing),
        @nospecialize(target_parameters::Union{Nothing, AbstractVector} = nothing),
        @nospecialize(expected::Union{Nothing, Int} = S.endgame === nothing ? length(starts) : nothing),
        rtol::Float64 = S.rtol
    )::SolveResult
    return _solve_reusing_starts_impl(S, starts, start_parameters, target_parameters, expected, rtol)
end

Base.@nospecializeinfer @noinline function _solve_reusing_starts_impl(
        @nospecialize(S::Solver),
        @nospecialize(starts::AbstractVector),
        @nospecialize(start_parameters), @nospecialize(target_parameters),
        @nospecialize(expected), rtol::Float64
    )::SolveResult
    p = start_parameters === nothing ? S.base_H.p : start_parameters
    q = target_parameters === nothing ? S.base_H.q : target_parameters
    if start_parameters !== nothing || target_parameters !== nothing
        retarget_homotopy!(S.base_H, p, q)
    end
    if S.core_solver !== nothing
        return Base.inferencebarrier(_solve_torn_reusing)(S, starts, expected, rtol)::SolveResult
    end
    H = S.base_H
    R_norm = _maybe_normalize_solve(
        H, starts;
        targets = S.targets, profile = S.profile, options = S.options,
        retrack = S.retrack, verify = S.verify, certify = S.certify,
        endgame = S.endgame, deflation = S.deflation, detours = S.detours,
        expected, rtol, normalize = S.normalize, normalize_path = S.normalize_path,
        workers = S.workers
    )
    R_norm === nothing || return R_norm
    pool = S.pool::_SolverPool
    n = isempty(starts) ? 1 : min(S.workers, Threads.nthreads(:default), length(starts))
    _retarget_pool!(pool, H.p, H.q, n)
    return _solve_core(
        pool.Hs[1], starts;
        targets = S.targets, profile = S.profile, options = S.options,
        retrack = S.retrack, verify = S.verify, certify = S.certify,
        endgame = S.endgame, deflation = S.deflation, detours = S.detours,
        expected, rtol, workers = S.workers, pool
    )
end

function _ensure_bootstrapped!(S::Solver)::Bool
    S.base_H isa ParameterHomotopy || throw(
        ArgumentError("Solver does not hold a ParameterHomotopy or ab-initio plan.")
    )
    S.base_starts === nothing || return false
    np = length(S.base_H.p)
    bo = S.bootstrap_opts
    bo_torus = bo === nothing ? false : bo.only_torus
    bo_alg = bo === nothing ? AutoStartSystem() : bo.alg
    bo_vg = bo === nothing ? nothing : bo.variable_groups
    bo_sc = bo === nothing ? ScalingMode.Auto : bo.scaling
    bo_seed = bo === nothing ? nothing : bo.seed
    bo_fixed = bo === nothing ? 0 : bo.fixed_rows
    p0 = _generic_base_parameters(np, bo_seed)
    R0 = _solve_ab_initio(
        S.base_H.F, bo_alg; target_parameters = p0,
        only_torus = bo_torus, variable_groups = bo_vg, scaling = bo_sc, seed = bo_seed,
        balance = !isnothing(bo) && bo.balance,
        targets = SolveTargets.Regular, certify = CertifyMode.None,
        workers = S.workers, fixed_rows = bo_fixed
    )
    R0.stopped && return true
    S.base_starts = solutions(R0)
    S.base_p0 = p0
    retarget_homotopy!(S.base_H, p0, p0)
    return false
end

Base.@constprop :aggressive function solve(
        @nospecialize(S::Solver);
        path_range = nothing,
        target_parameters = nothing,
        expected = nothing,
        rtol::Real = S.rtol,
        progress = :auto,
        show_progress = nothing, catch_interrupt::Bool = false,
        iterator_only::Bool = false, bitmask = nothing,
        stop_early_cb = nothing
    )
    prog = _progress_option(progress, show_progress)
    rtol_f = Float64(rtol)
    if iterator_only
        _stream_requested(true, bitmask, stop_early_cb, catch_interrupt)
        isnothing(path_range) || throw(ArgumentError("path_range is not supported with streaming"))
        return result_iterator(S; target_parameters, bitmask, rtol = rtol_f)
    end
    if !isnothing(stop_early_cb)
        _stream_requested(false, bitmask, stop_early_cb, catch_interrupt)
        isnothing(path_range) || throw(ArgumentError("path_range is not supported with streaming"))
        return _solve_reusing_noparam_stop_early(
            S, target_parameters, expected, rtol_f,
            prog, catch_interrupt, stop_early_cb
        )
    end
    isnothing(bitmask) || throw(ArgumentError("bitmask requires iterator_only"))
    return _solve_reusing_noparam_entry(
        S, path_range, target_parameters, expected, rtol_f,
        prog, catch_interrupt
    )
end

Base.@nospecializeinfer @noinline function _solve_reusing_noparam_entry(
        @nospecialize(S::Solver),
        @nospecialize(path_range), @nospecialize(target_parameters),
        @nospecialize(expected), rtol::Float64,
        @nospecialize(progress), catch_interrupt::Bool
    )::SolveResult
    F = isnothing(S.ab_initio) ? S.base_H : S.ab_initio.F_orig
    R = _with_progress(progress, :solve, F, nothing; mode = :solve) do
        _with_interrupt_recovery(catch_interrupt, S.targets, expected) do
            _solve_reusing_noparam_impl(
                S, path_range, target_parameters, expected, rtol
            )
        end
    end::SolveResult
    return _with_projective_groups(R, _solver_projective_groups(S))
end

Base.@nospecializeinfer @noinline function _solve_reusing_noparam_stop_early(
        @nospecialize(S::Solver),
        @nospecialize(target_parameters),
        @nospecialize(expected), rtol::Float64,
        @nospecialize(progress), catch_interrupt::Bool, @nospecialize(stop_early_cb)
    )::SolveResult
    F = isnothing(S.ab_initio) ? S.base_H : S.ab_initio.F_orig
    R = _with_progress(progress, :solve, F, nothing; mode = :solve) do
        _with_interrupt_recovery(catch_interrupt, S.targets, expected) do
            if !isnothing(S.ab_initio)
                isnothing(target_parameters) || throw(
                    ArgumentError("Nonparametric Solver has 0 parameters; do not pass `target_parameters`.")
                )
                return _solve_until(result_iterator(S; rtol), stop_early_cb, expected)
            end
            _ensure_bootstrapped!(S) &&
                return _stopped(_empty_solve_result(S.targets, S.certify, S.endgame; expected))
            it = result_iterator(S; target_parameters, rtol)
            return _solve_until(it, stop_early_cb, expected)
        end
    end
    return _with_projective_groups(R, _solver_projective_groups(S))
end

Base.@nospecializeinfer function _solve_reusing(
        @nospecialize(S::Solver);
        @nospecialize(path_range = nothing),
        @nospecialize(target_parameters::Union{Nothing, AbstractVector} = nothing),
        @nospecialize(expected::Union{Nothing, Int} = nothing),
        rtol::Float64 = S.rtol
    )::SolveResult
    return _solve_reusing_noparam_impl(S, path_range, target_parameters, expected, rtol)
end

Base.@nospecializeinfer @noinline function _solve_reusing_noparam_impl(
        @nospecialize(S::Solver),
        @nospecialize(path_range), @nospecialize(target_parameters),
        @nospecialize(expected), rtol::Float64
    )::SolveResult
    plan = S.ab_initio
    if plan !== nothing
        target_parameters === nothing || throw(
            ArgumentError(
                "Nonparametric Solver has 0 parameters; do not pass `target_parameters`."
            )
        )
        if plan.mode === :inconsistent || plan.mode === :zero_mv
            return _empty_solve_result(S.targets, S.certify, S.endgame; expected = 0)
        end
        starts = isnothing(path_range) ? plan.starts : view(plan.starts, path_range)
        need_recert = !plan.sc.is_identity
        inner_cert = (need_recert && S.endgame === nothing) ? CertifyMode.None : S.certify
        R_sc = if plan.bundle !== nothing
            pool1 = S.pool::_SolverPool
            solve_start_bundle(
                plan.bundle;
                targets = S.targets, profile = S.profile, options = S.options,
                retrack = S.retrack, verify = S.verify, certify = inner_cert,
                endgame = S.endgame, deflation = S.deflation, detours = S.detours,
                expected, rtol, workers = S.workers, pool1, pool2 = plan.pool_stage2, starts
            )
        else
            pool = S.pool::_SolverPool
            _solve_core(
                pool.Hs[1], starts; targets = S.targets, profile = S.profile,
                options = S.options, retrack = S.retrack, verify = S.verify, certify = inner_cert,
                endgame = S.endgame, deflation = S.deflation, detours = S.detours,
                expected, rtol, workers = S.workers, pool
            )
        end
        F_ex = plan.S_sq === nothing ? nothing : (plan.torn === nothing ? plan.F_orig : plan.S_sq.original)
        return _postprocess_ab_initio_result(
            R_sc, plan.sc, plan.F_cert_core, nothing;
            only_torus = plan.only_torus, recertify = plan.only_torus,
            F_excess = F_ex, torn = plan.torn, F_sys_q = plan.F_sys_q, F_orig = plan.F_orig,
            certify = S.certify, workers = S.workers, rtol
        )
    end

    # Parametric Solver without explicit `starts`: lazy offline bootstrap if needed,
    # then fast 1-stage ParameterHomotopy tracking from `S.base_p0 -> target_parameters`.
    _ensure_bootstrapped!(S) &&
        return _stopped(_empty_solve_result(S.targets, S.certify, S.endgame; expected))
    q_eff = isnothing(target_parameters) ? copy(S.base_H.q) : target_parameters
    bo = S.bootstrap_opts
    bo_torus = bo === nothing ? false : bo.only_torus
    R = _solve_reusing_starts_impl(
        S, S.base_starts::Vector{Vector{ComplexF64}}, S.base_p0, q_eff, expected, rtol
    )
    if bo_torus
        R = _filter_torus_boundary!(R; F_cert = S.base_H.F, q_cert = ComplexF64.(q_eff))
    end
    return R
end

# A fresh tracker for the homotopy and tracker options of the solver.
function path_info(S::Solver, x₀::AbstractVector{<:Number}, t₁::Number = 1.0, t₀::Number = 0.0)
    S.torn === nothing || throw(ArgumentError("path_info needs a solver without tearing"))
    return path_info(Tracker(S.base_H; options = S.options), x₀, t₁, t₀)
end
path_info(S::Solver, starts::AbstractVector{<:AbstractVector}, i::Integer) =
    path_info(S, collect(starts[i]))
