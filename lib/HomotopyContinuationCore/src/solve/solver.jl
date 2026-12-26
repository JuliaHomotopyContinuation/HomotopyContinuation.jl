export Solver

# Pre-allocated worker pool owned by a reusable `Solver`. Retargeting `Solver` to new
# `(start_parameters, target_parameters)` updates `Hs`, `Ws`, `Hs_rev`, `Ws_rev`, `Es`,
# and cached chart bundles in place, eliminating repeated preprocessing, symbolic analysis,
# LU planning, and buffer allocation across repeated solves.
mutable struct _SolverPool{T <: Tracker, R, V, EG, DC}
    Hs::Vector{_TrackerHomotopy}
    Ws_ref::Base.RefValue{Any}
    Ts_first::Vector{T}
    Ts_retrack::R
    Hs_rev::Union{Nothing, Vector{_TrackerHomotopy}}
    Ts_rev::V
    Ws_rev_ref::Base.RefValue{Any}
    Es::EG
    chart_templates::Union{Nothing, ChartTemplateDict}
    ccs::Union{Nothing, Vector{CertifyCache}}
    dcs::Vector{DC}
    scale_buf::Vector{Float64}
end

Base.@nospecializeinfer @noinline function _build_solver_pool(
        @nospecialize(H::AbstractHomotopy),
        @nospecialize(options::TrackerOptions), @nospecialize(retrack),
        verify::Symbol, certify::Symbol, @nospecialize(endgame::Union{Nothing, EndgameOptions}),
        workers::Int
    )
    H = solver_homotopy(H)
    m_sys, n_sys = size(H)
    m_sys >= n_sys || _throw_underdetermined(m_sys, n_sys)
    F_t, _ = target_system_and_params(H)
    csys = certifiable(F_t)
    certify === :none || csys !== nothing || throw(
        ArgumentError(
            "certify = :$certify needs an InterpretedSystem; pass certify = :none"
        )
    )
    # Warm symbolic LU / geometry / certification metadata once serially before worker fork.
    homotopy_lu(H, m_sys, n_sys)
    if F_t isa ModelKit.InterpretedSystem
        system_geometry(F_t.system)
    end
    nw = max(1, min(workers, Threads.nthreads(:default)))
    Hs = _TrackerHomotopy[k == 1 ? H : worker_homotopy(H) for k in 1:nw]
    forcing = endgame !== nothing && endgame.boundary_forcing
    opts_first = endgame === nothing ? options : _first_pass_boundary_options(options, forcing)
    Ts_first = [Tracker(Hs[k], opts_first, forcing) for k in 1:nw]
    # Each retry can select a different factorization.
    Ts_retrack = map(o -> [Tracker(Hs[k]; options = o) for k in 1:nw], retrack)
    # The number of starts determines the SIMD width at the first solve.
    Ws_ref = Ref{Any}(nothing)
    Hs_rev::Union{Nothing, Vector{_TrackerHomotopy}} = nothing
    Ts_rev = nothing
    Ws_rev_ref = Ref{Any}(nothing)
    if verify !== :none
        rev_opts = _reverse_options(options.factorization)
        if endgame === nothing && can_reverse(H)
            Hs_rev_vec = _TrackerHomotopy[reverse(Hs[k]) for k in 1:nw]
            Hs_rev = Hs_rev_vec
            Ts_rev = [Tracker(Hs_rev_vec[k]; options = rev_opts) for k in 1:nw]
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
            Hs, dummy_starts; options, endgame, certify_level = certify,
            scale = scale_buf, chart_templates
        )
    end
    ccs = if certify === :none || csys === nothing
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

struct _SolverBootstrapOpts{A <: AbstractStartSystemAlgorithm, VG}
    alg::A
    only_torus::Bool
    variable_groups::VG
    scaling::Symbol
    seed::_SeedType
    balance::Bool
    chart::Union{Nothing, @NamedTuple{groups::Vector{Vector{Int}}, forms::ModelKit.System}}
    fixed_rows::Int
    projective_groups::Union{Nothing, Vector{Vector{Int}}}
end

const _LiftBufs = Tuple{
    ModelKit.Interpreter{Vector{ComplexDF64}}, Vector{ComplexDF64}, Vector{ComplexDF64},
}

"""
    Solver(H::ParameterHomotopy; targets = :isolated, profile = :default, ...)
    Solver(F; start_parameters = nothing, target_parameters = nothing, path = :linear, ...)

Pre-allocated reusable homotopy solver splitting system preprocessing, symbolic tearing,
LU structure analysis, `SystemGeometry`, and worker workspace/tracker/endgame/certification
buffer allocation out of [`solve`](@ref).

Call `solve(S, starts; start_parameters = ..., target_parameters = ...)` repeatedly across
different parameter pairs and start sets without redoing preprocessing or reallocating
solver workspaces.

Set `seed` when you construct the solver. Each call to `solve(S)` or
`solve(S, starts)` reuses this setting. The result labels it as
`construction_seed`. Use [`seed`](@ref) on the solver or the result to read it.
If the solver generates its starts, the result records the start system it
selected, including when you use `:auto`.
"""
mutable struct Solver{H <: AbstractHomotopy, R, Tag, P, CS, BS, AB, BO}
    base_H::H
    targets::Symbol
    profile::Symbol
    options::TrackerOptions{Tag}
    retrack::R
    verify::Symbol
    certify::Symbol
    endgame::Union{Nothing, EndgameOptions}
    deflation::DeflationOptions
    detours::DetourOptions
    rtol::Float64
    normalize::Float64
    normalize_path::Symbol
    workers::Int
    tearing::Symbol
    pool::P # _SolverPool or nothing (when torn delegates to core_solver)
    torn::Union{Nothing, ModelKit.TornSystem}
    torn_plan::Union{Nothing, _TornPlan}
    core_solver::CS # Union{Nothing,Solver}
    lift_bufs::Union{Nothing, _LiftBufs}
    base_starts::BS # Cached generic-fiber starts for parametric bootstrap
    base_p0::Union{Nothing, Vector{ComplexF64}}
    ab_initio::AB
    bootstrap_opts::BO
    construction_seed::_SeedType
    start_system::Symbol  # Method that generated the solver's own starts.
end

function _with_bootstrap_opts(S::Solver{H, R, Tag, P, CS, BS, AB}, bo::BO) where {H, R, Tag, P, CS, BS, AB, BO}
    return Solver{H, R, Tag, P, CS, BS, AB, BO}(
        S.base_H, S.targets, S.profile, S.options, S.retrack, S.verify, S.certify,
        S.endgame, S.deflation, S.detours, S.rtol, S.normalize, S.normalize_path,
        S.workers, S.tearing, S.pool, S.torn, S.torn_plan, S.core_solver, S.lift_bufs,
        S.base_starts, S.base_p0, S.ab_initio, bo, S.construction_seed, S.start_system
    )
end

Base.@nospecializeinfer function Solver(
        @nospecialize(H::ParameterHomotopy);
        targets::Symbol = :isolated, profile::Symbol = :default,
        @nospecialize(options::Union{Nothing, TrackerOptions} = nothing),
        @nospecialize(retrack = nothing),
        verify::Symbol = :retracked, @nospecialize(certify::Union{Nothing, Symbol} = nothing),
        @nospecialize(endgame::Union{Nothing, EndgameOptions, Symbol, Bool} = :auto),
        @nospecialize(deflation::Union{Nothing, DeflationOptions} = nothing),
        @nospecialize(detours::Union{Symbol, DetourOptions} = :default),
        rtol::Float64 = 1.0e-6, @nospecialize(normalize::Real = 1.0e6),
        normalize_path::Symbol = :auto, workers::Int = _default_workers(H),
        tearing::Symbol = :safe, @nospecialize(seed::Union{Nothing, Integer} = nothing), kwargs...
    )
    _no_more_keywords(:solve, (_SOLVE_HOMOTOPY_PARAM_KWS..., _SOLVE_ENTRY_KWS...), kwargs)
    S = _solver_param_impl(
        H, targets, profile, options, retrack, verify, certify, endgame,
        deflation, detours, rtol, Float64(normalize), normalize_path, workers, tearing
    )
    S.construction_seed = _normalize_seed(seed)
    S
end

Base.@nospecializeinfer @noinline function _build_torn_param_solver(
        @nospecialize(H_own::ParameterHomotopy),
        torn::ModelKit.TornSystem, targets::Symbol, profile::Symbol,
        @nospecialize(opts_eff), @nospecialize(retrack_eff), verify::Symbol,
        cert_eff::Symbol, @nospecialize(eg_eff), def_eff::DeflationOptions,
        det_eff::DetourOptions, rtol::Float64, normalize::Float64,
        normalize_path::Symbol, workers::Int, tear_mode::Symbol
    )
    plan = _torn_plan(H_own.F, torn)
    H_core = ParameterHomotopy(plan.F_core, copy(H_own.p), copy(H_own.q); path = H_own.path, bend = H_own.bend[])
    core_solver = _solver_param_impl(
        H_core, targets, profile, opts_eff,
        retrack_eff, verify, cert_eff, eg_eff, def_eff, det_eff, rtol, normalize,
        normalize_path, workers, :none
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
        nothing, nothing, nothing, nothing, nothing, :none
    )
end

Base.@nospecializeinfer @noinline function _solver_param_impl(
        @nospecialize(H::ParameterHomotopy),
        targets::Symbol, profile::Symbol,
        @nospecialize(options), @nospecialize(retrack), verify::Symbol,
        @nospecialize(certify), @nospecialize(endgame), @nospecialize(deflation),
        @nospecialize(detours), rtol::Float64, normalize::Float64,
        normalize_path::Symbol, workers::Int, tearing::Symbol
    )
    endgame isa Bool && (endgame = endgame ? :auto : nothing)
    workers > 0 || throw(ArgumentError("workers must be positive"))
    workers == 1 || has_worker_homotopy(H) || throw(
        ArgumentError(
            "no task-owned evaluator for $(typeof(H.F)); use workers = 1"
        )
    )
    verify in (:none, :retracked, :all) ||
        throw(ArgumentError("verify must be :none, :retracked or :all"))
    normalize_path in (:auto, :two_stage, :geometric) ||
        throw(ArgumentError("normalize_path must be :auto, :two_stage or :geometric"))
    tearing in (:safe, :aggressive, :none, :auto) ||
        throw(ArgumentError("tearing must be :safe, :aggressive, :none or :auto"))
    tear_mode = tearing === :auto ? :safe : tearing
    opts_eff, retrack_eff, cert_eff, eg_eff, def_eff, det_eff =
        _resolve_solve_options(
        H, targets, profile, options, retrack, certify, endgame,
        deflation, detours
    )
    # Own private copies of p, q so retargeting `Solver` never mutates caller's `H`.
    H_own = ParameterHomotopy(H.F, copy(H.p), copy(H.q); path = H.path, bend = H.bend[])
    if tear_mode !== :none && H_own.F isa ModelKit.InterpretedSystem
        torn = _maybe_tear_system(H_own.F.system; mode = tear_mode, parameter_homotopy = true)
        if torn !== nothing
            return Base.inferencebarrier(_build_torn_param_solver)(
                H_own, torn, targets, profile,
                opts_eff, retrack_eff, verify, cert_eff, eg_eff, def_eff, det_eff, rtol,
                normalize, normalize_path, workers, tear_mode
            )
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
        nothing, nothing, nothing, nothing, nothing, :none
    )
end

Base.@nospecializeinfer function _build_nonparametric_solver(
        @nospecialize(F::_StartSystemInput),
        alg::AbstractStartSystemAlgorithm = AutoStartSystem();
        @nospecialize(square::Union{Nothing, SquaredSystem} = nothing),
        only_torus::Bool = false,
        balance::Bool = false,
        @nospecialize(variable_groups::Union{Nothing, AbstractVector} = nothing),
        scaling::Symbol = :auto,
        @nospecialize(seed::Union{Nothing, Integer} = nothing),
        targets::Symbol = :isolated,
        profile::Symbol = :default,
        @nospecialize(options::Union{Nothing, TrackerOptions} = nothing),
        @nospecialize(retrack = nothing),
        verify::Symbol = :retracked,
        @nospecialize(certify::Union{Nothing, Symbol} = nothing),
        @nospecialize(endgame::Union{Nothing, EndgameOptions, Symbol} = :auto),
        @nospecialize(deflation::Union{Nothing, DeflationOptions} = nothing),
        @nospecialize(detours::Union{Symbol, DetourOptions} = :default),
        rtol::Float64 = 1.0e-6,
        @nospecialize(normalize::Real = 1.0e6),
        normalize_path::Symbol = :auto,
        workers::Int = _default_workers(),
        tearing::Symbol = :safe,
        fixed_rows::Int = 0, kwargs...,
    )
    _no_more_keywords(:solve, (_SOLVE_AB_INITIO_KWS..., _SOLVE_ENTRY_KWS...), kwargs)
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
        scaling::Symbol,
        @nospecialize(seed),
        targets::Symbol,
        profile::Symbol,
        @nospecialize(options),
        @nospecialize(retrack),
        verify::Symbol,
        @nospecialize(certify),
        @nospecialize(endgame),
        @nospecialize(deflation),
        @nospecialize(detours),
        rtol::Float64,
        normalize::Float64,
        normalize_path::Symbol,
        workers::Int,
        tearing::Symbol,
        fixed_rows::Int,
    )
    workers > 0 || throw(ArgumentError("workers must be positive"))
    verify in (:none, :retracked, :all) ||
        throw(ArgumentError("verify must be :none, :retracked or :all"))
    scaling in (:auto, :none) ||
        throw(ArgumentError("scaling must be :auto or :none, got :$scaling"))
    tearing in (:safe, :aggressive, :none, :auto) ||
        throw(ArgumentError("tearing must be :safe, :aggressive, :none or :auto"))
    tear_mode = tearing === :auto ? :safe : tearing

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
            nothing, nothing, plan, nothing, _normalize_seed(seed), :none
        )
    end

    sc, scaled_coeffs = if scaling === :auto && st.supports !== nothing
        compute_torus_scaling(st.supports, st.coeffs)
    else
        (identity_torus_scaling(n_w), st.coeffs)
    end
    need_recert = !sc.is_identity
    inner_cert = (need_recert && eg_eff === nothing) ? :none : cert_eff

    spec = _build_ab_initio_start(
        sys_work, st, sc, scaled_coeffs, alg;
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
            nothing, nothing, plan, nothing, _normalize_seed(seed), :none
        )
    elseif spec.bundle !== nothing
        built = spec.bundle::AbstractStartSystemBundle
        pool1, pool2 = _build_bundle_solver_pools(built, opts_eff, retrack_eff, verify, inner_cert, eg_eff, workers)
        plan = _AbInitioSolverPlan(
            :bundle, F_orig_interp, F_orig_interp, torn, S_sq,
            sc, only_torus, F_cert_core, spec.starts, built, pool2
        )
        return Solver(
            spec.H, targets, profile, opts_eff, retrack_eff, verify, cert_eff,
            eg_eff, def_eff, det_eff, Float64(rtol), Float64(normalize), normalize_path,
            workers, tear_mode, pool1, torn, nothing, nothing, nothing,
            spec.starts, nothing, plan, nothing, _normalize_seed(seed), _bundle_start_system_name(built)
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
        spec.starts, nothing, plan, nothing, _normalize_seed(seed), _start_system_name(spec)
    )
end

Base.@nospecializeinfer function Solver(
        @nospecialize(F::_StartSystemInput),
        alg::AbstractStartSystemAlgorithm;
        @nospecialize(start_parameters::Union{Nothing, AbstractVector} = nothing),
        @nospecialize(target_parameters::Union{Nothing, AbstractVector} = nothing),
        path::Symbol = :linear,
        eager_bootstrap::Bool = false,
        only_torus::Bool = false,
        balance::Bool = false,
        @nospecialize(variable_groups::Union{Nothing, AbstractVector} = nothing),
        scaling::Symbol = :auto,
        @nospecialize(seed::Union{Nothing, Integer} = nothing),
        @nospecialize(projective = :auto),
        fixed_rows::Int = 0, kw...
    )
    kw = _solve_options(; kw...)
    input = F
    F, n_fixed_proj, proj_groups = _projective_patch_info(F, variable_groups, seed, projective)
    n_fixed = n_fixed_proj > 0 ? n_fixed_proj : fixed_rows
    np = ModelKit.nparameters(F)
    if np == 0 && start_parameters === nothing && target_parameters === nothing
        S = _build_nonparametric_solver(
            F, alg; only_torus,
            variable_groups, scaling, seed, balance, fixed_rows = n_fixed, kw...
        )
        if proj_groups !== nothing
            S = _with_bootstrap_opts(
                S,
                _SolverBootstrapOpts(
                    alg, only_torus, nothing, scaling, _normalize_seed(seed),
                    balance, nothing, n_fixed, proj_groups
                )
            )
        end
        return S
    end
    F_int = F isa ModelKit.System ? ModelKit.InterpretedSystem(F) : F
    p = start_parameters === nothing ? ones(ComplexF64, np) : Vector{ComplexF64}(start_parameters)
    q = target_parameters === nothing ? ones(ComplexF64, np) : Vector{ComplexF64}(target_parameters)
    length(p) == np && length(q) == np || throw(DimensionMismatch("invalid parameter count"))
    S = Solver(ParameterHomotopy(F_int, p, q; path); seed, kw...)
    if np > 0 || proj_groups !== nothing
        chart = F === input ? nothing :
            _chart_scaling(_unwrap_modelkit_system(input), F, variable_groups)
        S = _with_bootstrap_opts(
            S,
            _SolverBootstrapOpts(
                alg, only_torus, variable_groups, scaling, _normalize_seed(seed),
                balance, chart, n_fixed, proj_groups
            )
        )
    end
    if np > 0 && eager_bootstrap
        p0 = _generic_base_parameters(np, seed)
        R0 = _solve_ab_initio(
            F, alg; target_parameters = p0, only_torus,
            variable_groups, scaling, seed, balance, targets = :regular, certify = :none,
            workers = S.workers, fixed_rows = n_fixed
        )
        R0.stopped && throw(InterruptException())
        S.base_starts = solutions(R0)
        S.base_p0 = p0
        S.start_system = R0.start_system
        retarget_homotopy!(S.base_H, p0, isnothing(target_parameters) ? p0 : q)
    end
    S
end

function Base.show(io::IO, S::Solver)
    m, n = size(S.base_H)
    np = S.base_H isa ParameterHomotopy ? length(S.base_H.p) : 0
    print(io, "Solver(", Printing.count_string(m, "equation"), " in ", Printing.count_string(n, "variable"))
    np > 0 && print(io, ", ", Printing.count_string(np, "parameter"))
    S.ab_initio === nothing || print(io, ", ", length(S.ab_initio.starts), " paths")
    return print(io, ")")
end

function _retarget_pool!(pool::_SolverPool, p::AbstractVector, q::AbstractVector, n::Int)
    Ws = pool.Ws_ref[]
    if Ws !== nothing && n > length(Ws)
        Ws = pool.Ws_ref[] = nothing
    end
    for k in 1:n
        retarget_homotopy!(pool.Hs[k], p, q)
        Ws !== nothing && init_batch_homotopy!(Ws[k], pool.Hs[k])
    end
    return nothing
end

const _SOLVE_REUSING_STARTS_KWS = (:start_parameters, :target_parameters, :expected, :rtol)
const _SOLVE_REUSING_NOPARAM_KWS = (:path_range, :target_parameters, :expected, :rtol)

Base.@nospecializeinfer @noinline _stream_parameters_dict(
    @nospecialize(S::Solver),
    @nospecialize(starts), @nospecialize(stop_early_cb), @nospecialize(bitmask),
    d::Dict{Symbol, Any}
) =
    _stream_parameters(S, starts, stop_early_cb; bitmask, pairs(d)...)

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

Base.@nospecializeinfer function solve(
        @nospecialize(S::Solver), @nospecialize(starts::AbstractVector);
        @nospecialize(progress = :auto), @nospecialize(show_progress = nothing),
        catch_interrupt::Bool = false, iterator_only::Bool = false,
        @nospecialize(bitmask = nothing), @nospecialize(stop_early_cb = nothing), kwargs...
    )
    d = Dict{Symbol, Any}()
    for (k, v) in pairs(kwargs)
        d[k] = v
    end
    _solve_reusing_starts_entry(
        S, starts, d, Progress.option(progress, show_progress),
        catch_interrupt, iterator_only, bitmask, stop_early_cb
    )
end

@inline _solver_projective_groups(S::Solver) =
    S.bootstrap_opts === nothing ? nothing : S.bootstrap_opts.projective_groups

function _with_solver_info(R, S::Solver, start_system::Symbol)
    groups = _solver_projective_groups(S)
    groups === R.projective_groups || (R = _with_projective_groups(R, groups))
    seed = S.construction_seed
    seed_from_solver = !isnothing(seed)
    if R.seed === seed && R.seed_from_solver == seed_from_solver && R.start_system === start_system
        return R
    end
    return with_fields(R; seed, seed_from_solver, start_system)
end

Base.@nospecializeinfer @noinline function _solve_reusing_starts_entry(
        @nospecialize(S::Solver),
        @nospecialize(starts_in::AbstractVector), d::Dict{Symbol, Any},
        @nospecialize(progress), catch_interrupt::Bool, iterator_only::Bool,
        @nospecialize(bitmask), @nospecialize(stop_early_cb)
    )
    if !isnothing(S.ab_initio)
        d[:path_range] = _start_indices(S, starts_in)
        return _solve_reusing_noparam_entry(
            S, d, progress, catch_interrupt, iterator_only,
            bitmask, stop_early_cb
        )
    end
    starts = _starts(starts_in)
    bo_chart = S.bootstrap_opts === nothing ? nothing : S.bootstrap_opts.chart
    if bo_chart !== nothing && starts !== S.base_starts
        starts = _chart_starts(bo_chart, starts)
    end
    stream = _stream_requested(iterator_only, bitmask, stop_early_cb, catch_interrupt)
    expected = get(d, :expected, nothing)
    # A cached start system does not describe independently supplied starts.
    own_starts = starts === S.base_starts &&
        something(get(d, :start_parameters, nothing), S.base_H.p) == S.base_p0
    R = Progress.with(iterator_only ? false : progress, :solve, S.base_H, S.construction_seed; mode = :solve) do
        _with_interrupt_recovery(catch_interrupt, S.targets, expected) do
            stream && return Base.inferencebarrier(_stream_parameters_dict)(S, starts, stop_early_cb, bitmask, d)
            _check_known_kwargs(_solve_reusing, d, _SOLVE_REUSING_STARTS_KWS)
            exp_default = S.endgame === nothing ? length(starts) : nothing
            p = get(d, :start_parameters, nothing)
            _with_checked_starts(S.base_H, starts, p) do valid
                _solve_reusing_starts_impl(
                    S, valid, p, get(d, :target_parameters, nothing),
                    get(d, :expected, exp_default), Float64(get(d, :rtol, S.rtol))
                )
            end
        end
    end
    _with_solver_info(R, S, own_starts ? S.start_system : :none)
end

Base.@nospecializeinfer function _solve_reusing(
        @nospecialize(S::Solver), @nospecialize(starts::AbstractVector);
        @nospecialize(start_parameters::Union{Nothing, AbstractVector} = nothing),
        @nospecialize(target_parameters::Union{Nothing, AbstractVector} = nothing),
        @nospecialize(expected::Union{Nothing, Int} = S.endgame === nothing ? length(starts) : nothing),
        rtol::Float64 = S.rtol
    )
    _solve_reusing_starts_impl(S, starts, start_parameters, target_parameters, expected, rtol)
end

Base.@nospecializeinfer @noinline function _solve_reusing_starts_impl(
        @nospecialize(S::Solver),
        @nospecialize(starts::AbstractVector),
        @nospecialize(start_parameters), @nospecialize(target_parameters),
        @nospecialize(expected), rtol::Float64
    )
    p = start_parameters === nothing ? S.base_H.p : start_parameters
    q = target_parameters === nothing ? S.base_H.q : target_parameters
    if start_parameters !== nothing || target_parameters !== nothing
        retarget_homotopy!(S.base_H, p, q)
    end
    if S.core_solver !== nothing
        return Base.inferencebarrier(_solve_torn_reusing)(S, starts, expected, rtol)::Result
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
    _solve_core(
        pool.Hs[1], starts;
        targets = S.targets, profile = S.profile, options = S.options,
        retrack = S.retrack, verify = S.verify, certify = S.certify,
        endgame = S.endgame, deflation = S.deflation, detours = S.detours,
        expected, rtol, workers = S.workers, pool
    )
end

Base.@nospecializeinfer @noinline _stream_auto_dict(
    @nospecialize(S::Solver),
    @nospecialize(stop_early_cb), @nospecialize(bitmask), d::Dict{Symbol, Any}
) =
    _stream_auto(S, stop_early_cb; bitmask, pairs(d)...)

Base.@nospecializeinfer function solve(
        @nospecialize(S::Solver); @nospecialize(progress = :auto),
        @nospecialize(show_progress = nothing), catch_interrupt::Bool = false,
        iterator_only::Bool = false, @nospecialize(bitmask = nothing),
        @nospecialize(stop_early_cb = nothing), kwargs...
    )
    d = Dict{Symbol, Any}()
    for (k, v) in pairs(kwargs)
        d[k] = v
    end
    _solve_reusing_noparam_entry(
        S, d, Progress.option(progress, show_progress),
        catch_interrupt, iterator_only, bitmask, stop_early_cb
    )
end

Base.@nospecializeinfer @noinline function _solve_reusing_noparam_entry(
        @nospecialize(S::Solver), d::Dict{Symbol, Any},
        @nospecialize(progress), catch_interrupt::Bool, iterator_only::Bool,
        @nospecialize(bitmask), @nospecialize(stop_early_cb)
    )
    stream = _stream_requested(iterator_only, bitmask, stop_early_cb, catch_interrupt)
    F = isnothing(S.ab_initio) ? S.base_H : S.ab_initio.F_orig
    expected = get(d, :expected, nothing)
    R = Progress.with(iterator_only ? false : progress, :solve, F, S.construction_seed; mode = :solve) do
        _with_interrupt_recovery(catch_interrupt, S.targets, expected) do
            if stream && !isnothing(S.ab_initio)
                return Base.inferencebarrier(_stream_auto_dict)(S, stop_early_cb, bitmask, d)
            end
            _check_known_kwargs(_solve_reusing, d, _SOLVE_REUSING_NOPARAM_KWS)
            _solve_reusing_noparam_impl(
                S, get(d, :path_range, nothing), iterator_only,
                bitmask, stop_early_cb, get(d, :target_parameters, nothing),
                expected, Float64(get(d, :rtol, S.rtol))
            )
        end
    end
    _with_solver_info(R, S, S.start_system)
end

Base.@nospecializeinfer function _solve_reusing(
        @nospecialize(S::Solver);
        @nospecialize(path_range = nothing), iterator_only::Bool = false,
        @nospecialize(bitmask = nothing), @nospecialize(stop_early_cb = nothing),
        @nospecialize(target_parameters::Union{Nothing, AbstractVector} = nothing),
        @nospecialize(expected::Union{Nothing, Int} = nothing),
        rtol::Float64 = S.rtol, @nospecialize(stream_pools = nothing)
    )
    _solve_reusing_noparam_impl(
        S, path_range, iterator_only, bitmask, stop_early_cb,
        target_parameters, expected, rtol, stream_pools
    )
end

Base.@nospecializeinfer @noinline function _solve_reusing_noparam_impl(
        @nospecialize(S::Solver),
        @nospecialize(path_range), iterator_only::Bool, @nospecialize(bitmask),
        @nospecialize(stop_early_cb), @nospecialize(target_parameters),
        @nospecialize(expected), rtol::Float64, @nospecialize(stream_pools = nothing)
    )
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
        inner_cert = (need_recert && S.endgame === nothing) ? :none : S.certify
        pool, pool2 = isnothing(stream_pools) ? (S.pool, plan.pool_stage2) : stream_pools
        R_sc = if plan.bundle !== nothing
            _solve_bundle(
                plan.bundle;
                targets = S.targets, profile = S.profile, options = S.options,
                retrack = S.retrack, verify = S.verify, certify = inner_cert,
                endgame = S.endgame, deflation = S.deflation, detours = S.detours,
                expected, rtol, workers = S.workers, pool1 = pool, pool2, starts
            )
        else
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
    S.base_H isa ParameterHomotopy || throw(
        ArgumentError(
            "Solver does not hold a ParameterHomotopy or ab-initio plan."
        )
    )
    np = length(S.base_H.p)
    q_eff = isnothing(target_parameters) ? copy(S.base_H.q) : target_parameters
    bo = S.bootstrap_opts
    bo_torus = bo === nothing ? false : bo.only_torus
    if S.base_starts === nothing
        bo_alg = bo === nothing ? AutoStartSystem() : bo.alg
        bo_vg = bo === nothing ? nothing : bo.variable_groups
        bo_sc = bo === nothing ? :auto : bo.scaling
        bo_seed = S.construction_seed
        bo_fixed = bo === nothing ? 0 : bo.fixed_rows
        p0 = _generic_base_parameters(np, bo_seed)
        R0 = _solve_ab_initio(
            S.base_H.F, bo_alg; target_parameters = p0,
            only_torus = bo_torus, variable_groups = bo_vg, scaling = bo_sc, seed = bo_seed,
            balance = !isnothing(bo) && bo.balance,
            targets = :regular, certify = :none, workers = S.workers, fixed_rows = bo_fixed
        )
        R0.stopped && return _stopped(_empty_solve_result(S.targets, S.certify, S.endgame; expected))
        S.base_starts = solutions(R0)
        S.base_p0 = p0
        S.start_system = R0.start_system
        retarget_homotopy!(S.base_H, p0, p0)
    end
    R = solve(
        S, S.base_starts; start_parameters = S.base_p0, target_parameters = q_eff,
        expected, rtol, iterator_only, bitmask, stop_early_cb
    )
    if bo_torus && R isa Result
        R = _filter_torus_boundary!(R; F_cert = S.base_H.F, q_cert = ComplexF64.(q_eff))
    end
    R
end

# A fresh tracker for the homotopy and tracker options of the solver.
function path_info(S::Solver, x₀::AbstractVector{<:Number}, t₁::Number = 1.0, t₀::Number = 0.0)
    S.torn === nothing || throw(ArgumentError("path_info needs a solver without tearing"))
    return path_info(Tracker(S.base_H; options = S.options), x₀, t₁, t₀)
end
path_info(S::Solver, starts::AbstractVector{<:AbstractVector}, i::Integer) =
    path_info(S, collect(starts[i]))
