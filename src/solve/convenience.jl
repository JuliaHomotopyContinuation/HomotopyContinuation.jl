export real_solutions, nreal, results, failed, singular, statistics, is_positive,
    newton, NewtonResult, solution

"""Build a system from expressions. Specify the variable order when it matters."""
function solve(rows::AbstractVector{<:ModelKit.Symbolic}, args...;
        variables = nothing, parameters = nothing, variable_groups = nothing, kwargs...)
    F = System(rows; variables, parameters, variable_groups)
    solve(F, args...; kwargs...)
end

function solve(start::AbstractVector{<:ModelKit.Symbolic},
        target::AbstractVector{<:ModelKit.Symbolic}, starts::AbstractVector;
        variables = nothing, kwargs...)
    vars = isnothing(variables) ? ModelKit.variables([start; target]) : variables
    solve(System(start, vars), System(target, vars), starts; kwargs...)
end

function certify(rows::AbstractVector{<:ModelKit.Symbolic}, args...;
        variables = nothing, parameters = nothing, kwargs...)
    certify(System(rows; variables, parameters), args...; kwargs...)
end

function paths_to_track(rows::AbstractVector{<:ModelKit.Symbolic};
        variables = nothing, parameters = nothing, variable_groups = nothing, kwargs...)
    paths_to_track(System(rows; variables, parameters, variable_groups); kwargs...)
end

"""Track the supplied zeros of G to F. A seed selects a phase for the start equations."""
function solve(G::_StartSystemInput, F::_StartSystemInput, starts::AbstractVector;
        seed = nothing, gamma = nothing, start_parameters = nothing, target_parameters = nothing,
        projective = :auto, kwargs...)
    g = _specialize_parameters(_unwrap_modelkit_system(G), start_parameters)
    f = _specialize_parameters(_unwrap_modelkit_system(F), target_parameters)
    starts = _starts(starts)
    patched, n_fixed, proj_groups = _projective_patch_info(g, nothing, seed, projective)
    if patched !== g
        g.variables == f.variables && g.variable_groups == f.variable_groups ||
            throw(ArgumentError("projective coordinates must agree"))
        starts = _chart_starts(g, patched, starts)
        g = patched
        f = _projective_input(f, nothing, seed, true)
    end
    size(g) == size(f) || throw(DimensionMismatch("start and target sizes differ"))
    isempty(g.parameters) && isempty(f.parameters) ||
        throw(ArgumentError("provide systems with fixed parameters"))
    phase = isnothing(gamma) ? cis(2π*rand(Random.Xoshiro(seed))) : ComplexF64(gamma)
    isfinite(phase) && !iszero(phase) || throw(ArgumentError("expected a finite nonzero gamma"))
    g_rows = ModelKit.inline_defs(g)
    n_orig = length(g_rows) - n_fixed
    start_rows = Expression[i <= n_orig ? phase * g_rows[i] : g_rows[i] for i in eachindex(g_rows)]
    start = System(start_rows, g.variables)
    _with_projective_groups(
        solve(CoefficientHomotopy(InterpretedSystem(f), InterpretedSystem(start)), starts; kwargs...),
        proj_groups)
end

"""Track a symbolic homotopy from t = 1 to t = 0 with fixed parameters."""
function solve(H::ModelKit.Homotopy, starts::AbstractVector;
        parameters = ComplexF64[], seed = nothing, kwargs...)
    length(parameters) == length(H.parameters) || throw(DimensionMismatch("invalid parameter count"))
    F = System(H.expressions, H.variables, [H.t; H.parameters]; defs = H.defs)
    path = ParameterHomotopy(InterpretedSystem(F), [1; parameters], [0; parameters])
    solve(path, starts; kwargs...)
end

function _target_results(f, targets, transform_result, flatten)
    scope = get(task_local_storage(), _InterruptScope, nothing)
    function run_target(q)
        r = f(q)
        isnothing(transform_result) || return transform_result(r, q)
        r isa ResultIterator ? r : (r, q)
    end
    values = if isnothing(scope)
        map(run_target, targets)
    else
        prefix = Any[]
        try
            for q in targets
                push!(prefix, run_target(q))
                scope.stopped && break
            end
        catch err
            _catch_interrupt(err) || rethrow()
        end
        map(identity, prefix)
    end
    flatten ? collect(Iterators.flatten(values)) : values
end

function _solve_from_starts(F, starts; p₁ = nothing, p₀ = nothing,
        start_parameters = p₁, target_parameters = p₀, projective = :auto,
        target_subspaces = nothing, transform_parameters = identity, transform_result = nothing,
        flatten = false, seed = nothing, kwargs...)
    if isnothing(start_parameters) && isnothing(target_parameters)
        opts = (; kwargs..., projective)
        isnothing(seed) || haskey(kwargs, :rng) || (opts = (; opts..., rng = Random.Xoshiro(seed)))
        isnothing(target_subspaces) && return _solve_subspace(F, starts; opts...)
        return _target_results(target_subspaces, transform_result, flatten) do L
            _solve_subspace(F, starts; target_subspace = L, opts...)
        end
    end
    !isnothing(start_parameters) && !isnothing(target_parameters) && isnothing(target_subspaces) ||
        throw(ArgumentError("supply start_parameters and target_parameters together"))
    patched, _, proj_groups = _projective_patch_info(F, nothing, seed, projective)
    if patched !== F
        starts = _chart_starts(_unwrap_modelkit_system(F), patched, starts)
        F = patched
    end
    size(F, 1) >= size(F, 2) || throw(ArgumentError("too few equations for parameter tracking"))
    np = ModelKit.nparameters(F)
    length(start_parameters) == np || throw(DimensionMismatch("invalid start_parameters"))
    if transform_parameters === identity && target_parameters isa AbstractVector{<:Number}
        length(target_parameters) == np || throw(DimensionMismatch("invalid target_parameters"))
        return _with_projective_groups(
            solve(ParameterHomotopy(_unwrap_interpreted_system(F), start_parameters, target_parameters),
                starts; kwargs...),
            proj_groups)
    end
    _solve_many_parameters(F, starts, start_parameters, target_parameters;
        transform_parameters, transform_result, flatten, seed, proj_groups, kwargs...)
end

function _solve_many_parameters(F, starts, p, targets;
        transform_parameters, transform_result, flatten, seed, expected = nothing,
        iterator_only = false, bitmask = nothing, stop_early_cb = nothing,
        proj_groups = nothing, kwargs...)
    # Iterators can be consumed in any order. Never share a mutable target.
    S = iterator_only ? nothing : Solver(F; start_parameters = p, seed, kwargs...)
    _target_results(targets, transform_result, flatten) do target
        q = transform_parameters(target)
        length(q) == length(p) || throw(DimensionMismatch("invalid target_parameters"))
        if iterator_only
            T = Solver(F; start_parameters = p, target_parameters = q, seed, kwargs...)
            return _with_projective_groups(
                solve(T, starts; iterator_only, bitmask, expected, progress = false),
                proj_groups)
        end
        _with_projective_groups(
            solve(S, starts; start_parameters = p, target_parameters = q, expected,
                stop_early_cb, progress = false),
            proj_groups)
    end
end

certification(R::SolveResult) = R.certification
is_positive(x::AbstractVector; tol::Real = 1e-8) = all(z -> abs(imag(z)) <= tol && real(z) > 0, x)
is_positive(r::PathRecord; kwargs...) = is_success(r) && is_positive(r.x; kwargs...)
statistics(R::SolveResult) = (; paths = length(R.records), regular = nregular(R),
    singular = nsingular(R), failed = nfailed(R), at_infinity = nat_infinity(R),
    excess = nexcess_solutions(R), solutions = nsolutions(R), real = nreal(R), stopped = R.stopped)

struct NewtonResult
    return_code::Symbol
    x::Vector{ComplexF64}
    iterations::Int
    residual::Float64
end
is_success(r::NewtonResult) = r.return_code === :success
solution(r::Union{NewtonResult,PathRecord,PathResult}) = r.x

"""
    newton(F, x, p = nothing; max_iters = 10, tol = 1e-12)

Refine a point with Newton or least squares steps. Require both a small
coordinate correction and a small residual. This is a numerical test.
"""
function _newton_nonzero_probe(G::InterpretedSystem, y::Vector{ComplexF64}, p)
    n = length(y)
    m = size(G, 1)
    nx = maximum(abs, y; init = 0.0)
    h = 0.05 * max(1.0, nx) / sqrt(Float64(max(1, n)))
    yp = Vector{ComplexF64}(undef, n)
    @inbounds for j = 1:n
        yp[j] = y[j] + h * cis(1.37 * j + 0.41)
    end
    up = Vector{ComplexF64}(undef, m)
    ModelKit.evaluate!(up, G, yp, p)
    any(z -> isfinite(z) && !iszero(z), up)
end

function newton(F::_StartSystemInput, x::AbstractVector, p = nothing;
        max_iters::Integer = 10, tol::Real = 1e-12)
    G = _unwrap_interpreted_system(F)
    length(x) == size(G, 2) || throw(DimensionMismatch("invalid point dimension"))
    ModelKit.nparameters(G) == (isnothing(p) ? 0 : length(p)) || throw(DimensionMismatch("invalid parameters"))
    max_iters >= 0 && isfinite(tol) && tol > 0 || throw(ArgumentError("invalid iteration limit or tolerance"))
    y = Vector{ComplexF64}(x)
    c = certify_cache(G)
    isnothing(p) || (c.pd .= p)
    for k in 0:max_iters
        all(isfinite, y) || return NewtonResult(:nonfinite, y, k, Inf)
        ok = jacobian_lu!(c, y, p)
        dd_residual!(c, y, p)
        residual = LinearAlgebra.norm(c.u, Inf)
        isfinite(residual) || return NewtonResult(:nonfinite, y, k, Inf)
        if iszero(residual)
            if ok || _newton_nonzero_probe(G, y, p)
                return NewtonResult(:success, y, k, 0.0)
            end
            return NewtonResult(:singular, y, k, 0.0)
        end
        ok || return NewtonResult(:singular, y, k, residual)
        LinearAlgebra.ldiv!(c.Δ, c.LU, c.u)
        all(isfinite, c.Δ) || return NewtonResult(:nonfinite, y, k, residual)
        if residual <= tol && all(i -> abs(c.Δ[i]) <= tol * max(1, abs(y[i])), eachindex(y))
            return NewtonResult(:success, y, k, residual)
        end
        k == max_iters && return NewtonResult(:max_iters, y, k, residual)
        y .-= c.Δ
    end
end

export compose, fix_parameters, FixedParameterSystem, Result

const Result = SolveResult
Base.:∘(outer::System, inner::System) = compose(outer, inner)
FixedParameterSystem(F::_StartSystemInput, p::AbstractVector) = fix_parameters(F, p)

function _polynomial_system(rows; parameters = nothing, variables = nothing, variable_groups = nothing)
    System(rows; parameters, variables, variable_groups)
end
function solve(start::AbstractVector{<:ModelKit.MP.AbstractPolynomialLike},
        target::AbstractVector{<:ModelKit.MP.AbstractPolynomialLike}, starts::AbstractVector;
        variable_ordering = nothing, variables = variable_ordering, kwargs...)
    vars = isnothing(variables) ? ModelKit._mp_variables([collect(start); collect(target)]) : variables
    solve(System(start; variables = vars), System(target; variables = vars), starts; kwargs...)
end
for op in (:solve, :certify, :paths_to_track)
    @eval function $op(rows::AbstractVector{<:ModelKit.MP.AbstractPolynomialLike}, args...;
            parameters = nothing, variable_ordering = nothing,
            variables = variable_ordering, variable_groups = nothing, kwargs...)
        F = _polynomial_system(rows; parameters, variables, variable_groups)
        $op(F, args...; kwargs...)
    end
end

"""Substitute the outputs of the inner system into the outer system in variable order."""
function compose(outer::_StartSystemInput, inner::_StartSystemInput)
    g, f = _unwrap_modelkit_system(outer), _unwrap_modelkit_system(inner)
    nvariables(g) == length(f) || throw(DimensionMismatch("outer input and inner output sizes differ"))
    params = union(f.parameters, g.parameters)
    isempty(intersect(f.variables, params)) ||
        throw(ArgumentError("a parameter cannot also be an input variable"))
    rows = ModelKit.subs(ModelKit.inline_defs(g), g.variables => ModelKit.inline_defs(f))
    System(rows, f.variables, params; variable_groups = f.variable_groups)
end

"""Set all parameters in a system. Retain the exact binary value of each floating point input."""
function fix_parameters(F::_StartSystemInput, p::AbstractVector)
    sys = ModelKit.exact_system(_unwrap_modelkit_system(F))
    length(sys.parameters) == length(p) || throw(DimensionMismatch("invalid parameter count"))
    rows = ModelKit.subs(ModelKit.inline_defs(sys), sys.parameters => ModelKit.exactify_lit.(p))
    System(rows, sys.variables; variable_groups = sys.variable_groups)
end

export semialgebraic_solver
"""
    semialgebraic_solver(; real_tol = 1e-8, kwargs...)

Load SemialgebraicSets to use HomotopyContinuation as an algebraic solver. It returns
numerical real regular solutions. It returns nothing if a finite set of
regular solutions could not be established.
"""
function semialgebraic_solver end

function solve(F::_StartSystemInput, R::MonodromyResult; target_parameters,
        kwargs...)
    if parameters(R) isa LinearSubspace
        return solve(F, solutions(R); start_subspace = parameters(R),
            target_subspace = target_parameters, kwargs...)
    end
    solve(F, solutions(R); start_parameters = parameters(R), target_parameters, kwargs...)
end
