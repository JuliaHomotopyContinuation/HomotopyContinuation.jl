export total_degree, solver_startsolutions, start_parameters!, target_parameters!

# A start's coordinates alone can be ambiguous. In particular two mixed
# cells can have the same binomial root. Keep the index and the owning plan.
struct _StartPath{A} <: AbstractVector{ComplexF64}
    source::A
    index::Int
end
Base.size(p::_StartPath) = size(p.source[p.index])
Base.getindex(p::_StartPath, i::Int) = p.source[p.index][i]

struct _StartPaths{A} <: AbstractVector{_StartPath{A}}
    source::A
end
Base.size(p::_StartPaths) = size(p.source)
# Summarize the start solutions instead of listing every point.
Base.show(io::IO, p::_StartPaths) = show(io, p.source)
Base.show(io::IO, ::MIME"text/plain", p::_StartPaths) = show(io, p.source)
function Base.getindex(p::_StartPaths, i::Int)
    checkbounds(p, i)
    return _StartPath(p.source, i)
end
Base.broadcastable(S::Solver) = Ref(S)
function track(S::Solver, p::_StartPath)
    !isnothing(S.ab_initio) && S.ab_initio.starts === p.source ||
        throw(ArgumentError("start belongs to a different solver"))
    r = only(_solve_reusing(S; path_range = p.index:p.index).records)
    r.start = p.index
    return r
end
function track(S::Solver, x::AbstractVector)
    isnothing(S.ab_initio) || throw(ArgumentError("use a start from solver_startsolutions"))
    return only(solve(S, [x]; progress = false).records)
end

function start_parameters!(S::Solver, p)
    isnothing(S.ab_initio) || throw(ArgumentError("expected a parameter solver"))
    retarget_homotopy!(S.base_H, p, S.base_H.q)
    return S
end
function target_parameters!(S::Solver, q)
    isnothing(S.ab_initio) || throw(ArgumentError("expected a parameter solver"))
    retarget_homotopy!(S.base_H, S.base_H.p, q)
    return S
end

"""
    solver_startsolutions(F; start_system=:auto, generic_parameters=nothing, ...)

Return a reusable solver and its starts. Use `track.(solver, starts)` for
individual paths. Keep each indexed start with its solver. For parameter
tracking, supply the initial fiber in `generic_parameters`.
"""
function solver_startsolutions(
        F::_StartSystemInput, alg::AbstractStartSystemAlgorithm;
        generic_parameters = nothing, target_parameters = nothing, projective = :auto,
        seed = nothing, variable_groups = nothing, only_non_zero = false,
        only_torus = only_non_zero, show_progress = false,
        balance::Bool = false, scaling = ScalingMode.Auto, fixed_rows::Integer = 0,
        kwargs...
    )
    sys = _unwrap_modelkit_system(F)
    patched = _projective_input(sys, variable_groups, seed, projective)
    fixed = length(patched) - length(sys)
    if !isnothing(generic_parameters)
        R = solve(
            sys, alg; target_parameters = generic_parameters, seed, projective,
            variable_groups, only_torus, balance, scaling, fixed_rows,
            show_progress, kwargs...
        )
        S = Solver(
            sys, alg; eager_bootstrap = false, start_parameters = generic_parameters,
            seed, projective, variable_groups, balance, scaling, fixed_rows,
            target_parameters = something(target_parameters, generic_parameters), kwargs...
        )
        return S, solutions(R)
    end
    target = _specialize_parameters(patched, target_parameters)
    m, n = size(target)
    grouped = !isnothing(_resolve_variable_groups(target, variable_groups))
    mode = alg isa TotalDegree && grouped ? MultiHomogeneous() : alg
    # Keep chart equations separate. Mixing them into higher degree rows
    # adds paths at infinity and changes the normalization during tracking.
    square = m > n && (_prefers_degree_squaring(mode) || fixed > 0) ?
        square_up(target; mode = :degree, fixed, seed) : nothing
    opts = SolveOptions(; tearing = TearingMode.None, kwargs...)
    eg_in = opts.endgame_mode === EndgameMode.Custom ? opts.endgame : opts.endgame_mode
    det_in = opts.detour_mode === DetourMode.Custom ? opts.detours : opts.detour_mode
    S = _build_nonparametric_solver_impl(
        target, square, mode, only_torus, balance, variable_groups,
        _as_scaling_mode(scaling), seed,
        opts.targets, opts.profile,
        opts.use_custom_options ? opts.options : nothing,
        opts.use_custom_retrack ? opts.retrack : nothing,
        opts.verify, opts.certify, eg_in,
        opts.use_custom_deflation ? opts.deflation : nothing,
        det_in, opts.rtol, opts.normalize, opts.normalize_path,
        opts.workers, opts.tearing, Int(fixed_rows)
    )
    return S, _StartPaths(S.ab_initio.starts)
end
solver_startsolutions(rows::AbstractVector{<:Symbolic}, alg::AbstractStartSystemAlgorithm; kwargs...) =
    solver_startsolutions(System(rows), alg; kwargs...)
solver_startsolutions(
    rows::AbstractVector{<:ModelKit.MP.AbstractPolynomialLike},
    alg::AbstractStartSystemAlgorithm;
    parameters = nothing, variable_ordering = nothing, variables = variable_ordering,
    variable_groups = nothing, kwargs...
) =
    solver_startsolutions(System(rows; parameters, variables, variable_groups), alg; kwargs...)
total_degree(F; kwargs...) = solver_startsolutions(F, TotalDegree(); kwargs...)

export slice, total_degree_start_solutions, fixed

total_degree_start_solutions(d) = TotalDegreeStartSolutionsIterator(d)
fixed(F::System) = InterpretedSystem(F)

struct Slice{F}
    system::F
    subspace::_AnyLinearSubspace
end
slice(F, L::LinearSubspace) = Slice(F, L)
struct SliceSolver{T}
    trackers::Vector{T}
    target::_AnyLinearSubspace
end
Base.broadcastable(S::SliceSolver) = Ref(S)
function solver_startsolutions(
        G::Slice, F::Slice, alg::AbstractStartSystemAlgorithm;
        intrinsic = :auto, seed = nothing, kwargs...
    )
    G.system === F.system || throw(ArgumentError("slice moves require the same system"))
    H = linear_subspace_homotopy(F.system, G.subspace, F.subspace; intrinsic, rng = Random.Xoshiro(seed))
    R = solve(G.system, alg; target_subspace = G.subspace, seed, kwargs...)
    opts = _solve_options(; kwargs...)
    t_opts = get(opts, :options, nothing)
    T = isnothing(t_opts) ? Tracker(H) : Tracker(H; options = t_opts)
    return SliceSolver([(; tracker = T)], F.subspace), solutions(R)
end
function track(S::SliceSolver, x::AbstractVector)
    T = only(S.trackers).tracker
    H = unwrap_homotopy(T.homotopy)
    r_amb = if H isa ExtrinsicSubspaceHomotopy
        track(T, x)
    else
        r = track(T, start_coordinates(H, x))
        rx = r.x_ext
        x_ext = rx === nothing ? nothing : target_extrinsic(H, rx)
        x_f64 = x_ext === nothing ? target_extrinsic(H, r.x) : ComplexF64.(x_ext)
        PathResult(
            r.status, x_f64, r.t, r.accuracy,
            r.accepted_steps, r.rejected_steps, r.factorizations, r.solves, x_ext,
            r.reason, r.cost_units, r.chk_t, nothing
        )
    end
    ok = is_success(r_amb)
    return PathRecord(
        1, r_amb.status, copy(r_amb.x), 1, PathResult[r_amb], :none,
        ok ? :regular : :failed, ok ? 1 : 0, 0, nothing, r_amb.x_ext
    )
end


_slice_system(F::AbstractVector) = System(F)
_slice_system(f::Symbolic) = System([f])
_slice_system(F) = _unwrap_modelkit_system(F)
"""
    intersect(F::System, L::LinearSubspace)
    F ∩ L

Return the system with the equations of `F` and the linear equations of `L`.
"""
Base.intersect(F::Union{System, InterpretedSystem}, L::LinearSubspace) = _sliced_system(_slice_system(F), L)
Base.intersect(L::LinearSubspace, F::Union{System, InterpretedSystem}) = F ∩ L
is_real(S::Slice) = is_real(_slice_system(S.system)) && isreal(S.subspace.A) && isreal(S.subspace.b)
certify(S::Slice, points; kwargs...) =
    certify(_sliced_system(_slice_system(S.system), S.subspace), points; kwargs...)
