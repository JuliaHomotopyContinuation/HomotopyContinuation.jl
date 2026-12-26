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
# The paths of the solver that belong to the given start solutions, `nothing` for all paths.
function _start_indices(S::Solver, starts)
    all_starts = S.ab_initio.starts
    starts isa _StartPaths && starts.source === all_starts && return nothing
    all(p -> p isa _StartPath && p.source === all_starts, starts) ||
        throw(ArgumentError("use the start solutions from solver_startsolutions"))
    return Int[p.index for p in starts]
end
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

"""
    start_parameters!(S::Solver, p)

Set the start parameters of `S` to `p`.
"""
function start_parameters!(S::Solver, p)
    isnothing(S.ab_initio) || throw(ArgumentError("expected a parameter solver"))
    retarget_homotopy!(S.base_H, p, S.base_H.q)
    return S
end
"""
    target_parameters!(S::Solver, q)

Set the target parameters of `S` to `q`.
"""
function target_parameters!(S::Solver, q)
    isnothing(S.ab_initio) || throw(ArgumentError("expected a parameter solver"))
    retarget_homotopy!(S.base_H, S.base_H.p, q)
    return S
end

"""
    solver_startsolutions(F; start_system=:auto, generic_parameters=nothing, ...)
    solver_startsolutions(F, starts; start_parameters, target_parameters, ...)
    solver_startsolutions(G, F, starts; gamma = 1, ...)
    solver_startsolutions(H, starts; ...)

Return a reusable solver and its starts. Use `track.(solver, starts)` for
individual paths. Keep each indexed start with its solver. For parameter
tracking, supply the initial fiber in `generic_parameters`.
Set `seed` here to repeat the construction. Both `solve(solver)` and
`solve(solver, starts)` report this seed when it is known.
"""
function solver_startsolutions(
        F::_StartSystemInput, alg::AbstractStartSystemAlgorithm;
        generic_parameters = nothing, p₁ = nothing, start_parameters = p₁,
        p₀ = nothing, target_parameters = p₀, projective = :auto,
        seed = nothing, variable_groups = nothing, only_non_zero = false,
        only_torus = only_non_zero, show_progress = false,
        balance::Bool = false, scaling = ScalingMode.Auto, fixed_rows::Integer = 0,
        kwargs...
    )
    if !isnothing(start_parameters)
        return solver_startsolutions(
            F, nothing; start_parameters, target_parameters, seed,
            projective, variable_groups, kwargs...
        )
    end
    sys = _unwrap_modelkit_system(F)
    if !isnothing(generic_parameters)
        R = solve(
            sys, alg; target_parameters = generic_parameters, seed, projective,
            variable_groups, only_torus, balance, scaling, fixed_rows,
            show_progress, kwargs...
        )
        S = Solver(
            sys, alg; eager_bootstrap = false, start_parameters = generic_parameters,
            seed = R.seed, projective, variable_groups, balance, scaling, fixed_rows,
            target_parameters = something(target_parameters, generic_parameters), kwargs...
        )
        S.base_starts = solutions(R)
        S.base_p0 = copy(S.base_H.p)
        S.start_system = R.start_system
        return S, S.base_starts
    end
    patched, fixed, groups = _projective_patch_info(sys, variable_groups, seed, projective)
    target = _specialize_parameters(patched, target_parameters)
    m, n = size(target)
    grouped = !isnothing(_resolve_variable_groups(target, variable_groups))
    mode_alg = alg isa TotalDegree && grouped ? MultiHomogeneous() : alg
    # Keep chart equations separate. Mixing them into higher degree rows
    # adds paths at infinity and changes the normalization during tracking.
    square = m > n && (mode_alg isa TotalDegree || mode_alg isa MultiHomogeneous || fixed > 0) ?
        square_up(target; mode = :degree, fixed, seed) : nothing
    opts = SolveOptions(; tearing = TearingMode.None, kwargs...)
    eg_in = opts.endgame_mode === EndgameMode.Custom ? opts.endgame : opts.endgame_mode
    det_in = opts.detour_mode === DetourMode.Custom ? opts.detours : opts.detour_mode
    S = _build_nonparametric_solver_impl(
        target, square, mode_alg, only_torus, balance, variable_groups,
        _as_scaling_mode(scaling), seed,
        opts.targets, opts.profile,
        opts.use_custom_options ? opts.options : nothing,
        opts.use_custom_retrack ? opts.retrack : nothing,
        opts.verify, opts.certify, eg_in,
        opts.use_custom_deflation ? opts.deflation : nothing,
        det_in, opts.rtol, opts.normalize, opts.normalize_path,
        opts.workers, opts.tearing, Int(fixed_rows)
    )
    isnothing(groups) || (S = _with_bootstrap_opts(S, (; chart = nothing, projective_groups = groups)))
    return S, _StartPaths(S.ab_initio.starts)
end
function solver_startsolutions(
        F::_StartSystemInput, starts::Union{Nothing, AbstractVector};
        generic_parameters = nothing, p₁ = generic_parameters, start_parameters = p₁,
        p₀ = generic_parameters, target_parameters = p₀, show_progress = false, kwargs...
    )
    isnothing(start_parameters) && return solver_startsolutions(
        F; target_parameters,
        show_progress, kwargs...
    )
    S = Solver(
        F, AutoStartSystem(); start_parameters, target_parameters = something(target_parameters, start_parameters),
        kwargs...
    )
    return S, starts
end

function solver_startsolutions(
        H::ParameterHomotopy, starts = nothing;
        show_progress = false, seed = nothing, kwargs...
    )
    return Solver(H; seed, _solve_options(; kwargs...)...), starts
end
solver_startsolutions(H::Homotopy, starts = nothing; parameters = ComplexF64[], kwargs...) =
    solver_startsolutions(_symbolic_path(H, parameters), starts; kwargs...)
solver_startsolutions(H::InterpretedHomotopy, starts = nothing; kwargs...) =
    solver_startsolutions(H.homotopy, starts; kwargs...)

# Use one parameter for the linear blend so that the ordinary reusable
# parameter solver owns both the evaluation workspace and the tracking pool.
function solver_startsolutions(
        G::_StartSystemInput, F::_StartSystemInput, starts = nothing;
        γ = 1, gamma = γ, seed = nothing, projective = :auto,
        start_parameters = nothing, target_parameters = nothing, kwargs...
    )
    seed = _solve_seed(seed, nothing)
    g = _specialize_parameters(_unwrap_modelkit_system(G), start_parameters)
    f = _specialize_parameters(_unwrap_modelkit_system(F), target_parameters)
    size(g) == size(f) || throw(DimensionMismatch("start and target sizes differ"))
    variables(g) == variables(f) || throw(ArgumentError("the systems have different variables"))
    patched, fixed, groups = _projective_patch_info(g, nothing, seed, projective)
    if patched !== g
        g.variable_groups == f.variable_groups || throw(ArgumentError("projective coordinates must agree"))
        f = _projective_input(f, nothing, seed, true)
    end
    phase = isnothing(gamma) ? cis(2π * rand(Random.Xoshiro(seed))) : ComplexF64(gamma)
    isfinite(phase) && !iszero(phase) || throw(ArgumentError("expected a finite nonzero gamma"))
    t = ModelKit.unique_variable(:t)
    a, b = ModelKit.inline_defs(patched), ModelKit.inline_defs(f)
    rows = Expression[
        i > length(a) - fixed ? a[i] :
            t * phase * a[i] + (1 - t) * b[i] for i in eachindex(a)
    ]
    S, _ = solver_startsolutions(Homotopy(rows, variables(g), t), starts; seed, kwargs...)
    if patched !== g
        S = _with_bootstrap_opts(S, (; chart = _chart_scaling(g, patched), projective_groups = groups))
    end
    return S, starts
end
function solver_startsolutions(H::CoefficientHomotopy, starts = nothing; kwargs...)
    return solver_startsolutions(H.G, H.F, starts; kwargs...)
end
function solver_startsolutions(
        rows::AbstractVector{<:Union{Symbolic, ModelKit.MP.AbstractPolynomialLike}},
        args...; parameters = nothing, variable_ordering = nothing, variables = variable_ordering,
        variable_groups = nothing, kwargs...
    )
    return solver_startsolutions(System(rows; parameters, variables, variable_groups), args...; kwargs...)
end
"""
    total_degree(F; options...)

A solver for the total degree start system and its start solutions. The same as
`solver_startsolutions(F; start_system = :total_degree, options...)`.

```julia
S, starts = total_degree(F)
results = track.(S, starts)
```
"""
total_degree(F; kwargs...) = solver_startsolutions(F, TotalDegree(); kwargs...)

export slice, total_degree_start_solutions, fixed

"""
    total_degree_start_solutions(degrees)

An iterator over the solutions of `xᵢ^dᵢ = 1` for the given degrees `dᵢ`.
"""
total_degree_start_solutions(d) = TotalDegreeStartSolutionsIterator(d)
"""
    fixed(F::System)

Prepare `F` for a fast numerical evaluation. The same as [`InterpretedSystem`](@ref)`(F)`.
"""
function fixed(F::System; compile = nothing)
    isnothing(compile) || _legacy_compile(compile, :fixed)
    return InterpretedSystem(F)
end

struct Slice{F}
    system::F
    subspace::_AnyLinearSubspace
end
"""
    slice(F, L::LinearSubspace)

The system `F` restricted to the linear subspace `L`. The same as `F ∩ L`, but `F` and `L` are kept
separately.
"""
slice(F, L::LinearSubspace) = Slice(F, L)
Base.show(io::IO, S::Slice) = print(
    io, "Slice(", Printing.count_string(size(S.system, 1), "equation"), " in ",
    Printing.count_string(size(S.system, 2), "variable"), ", ", S.subspace, ")"
)
Base.show(io::IO, m::MIME"text/plain", S::Slice) = Printing.block(io) do io
    println(io, "Slice of the system")
    show(io, m, S.system)
    println(io, "\nwith the")
    show(io, m, S.subspace)
end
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
        TrackerResult(
            r.status, x_f64, r.t, r.accuracy,
            r.accepted_steps, r.rejected_steps, r.factorizations, r.solves, x_ext,
            r.reason, r.cost_units, r.chk_t, nothing
        )
    end
    ok = is_success(r_amb)
    rec = PathResult(
        1, r_amb.status, copy(r_amb.x), 1, TrackerResult[r_amb], :none,
        ok ? :regular : :failed, ok ? 1 : 0, 0, nothing, r_amb.x_ext
    )
    rec.start_solution = Vector{ComplexF64}(x)
    return rec
end


_slice_system(F::AbstractVector) = System(F)
_slice_system(f::Symbolic) = System([f])
_slice_system(F) = _unwrap_modelkit_system(F)
"""
    intersect(F::System, L::LinearSubspace)
    F ∩ L

Return the system with the equations of `F` and the linear equations of `L`.
"""
Base.intersect(F::Union{System, InterpretedSystem}, L::LinearSubspace) = Slices.sliced_system(_slice_system(F), L)
Base.intersect(L::LinearSubspace, F::Union{System, InterpretedSystem}) = F ∩ L
is_real(S::Slice) = is_real(_slice_system(S.system)) && isreal(S.subspace.A) && isreal(S.subspace.b)
certify(S::Slice, points; kwargs...) =
    certify(Slices.sliced_system(_slice_system(S.system), S.subspace), points; kwargs...)

(S::Solver)(starts; kwargs...) = solve(S, starts; kwargs...)
solve(S::Solver, R::Result; kwargs...) = solve(S, solutions(R); kwargs...)
