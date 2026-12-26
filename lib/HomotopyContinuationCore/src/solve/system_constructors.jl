export AffineChartSystem, AffineChartHomotopy, CompositionSystem, FixedParameterHomotopy,
    SlicedSystem, RandomizedSystem, OverdeterminedTracker,
    excess_solution_check!, SemialgebraicSetsHCSolver, on_affine_chart

"""Prepare a homotopy for repeated numerical evaluation."""
function fixed(H::Homotopy; compile = nothing)
    isnothing(compile) || _legacy_compile(compile, :fixed)
    return InterpretedHomotopy(H)
end
function fixed(F::Union{InterpretedSystem, InterpretedHomotopy}; compile = nothing)
    isnothing(compile) || _legacy_compile(compile, :fixed)
    return F
end
"""Compose two systems, in the order `outer(inner(x))`."""
CompositionSystem(outer, inner) = compose(outer, inner)

"""Substitute the parameters `p` in a homotopy and leave its continuation variable free."""
FixedParameterHomotopy(H, p) = fix_parameters(H, p)
function fix_parameters(H::Homotopy, p::AbstractVector)
    length(p) == nparameters(H) || throw(DimensionMismatch("invalid parameter count"))
    rows = subs(ModelKit.inline_defs(H), parameters(H) => ModelKit.exactify_lit.(p))
    return Homotopy(rows, variables(H), H.t)
end
fix_parameters(H::InterpretedHomotopy, p::AbstractVector) = fixed(fix_parameters(H.homotopy, p))
@static if WASM_BUILD
    solve(H::InterpretedHomotopy, starts::AbstractVector; kwargs...) = solve(H.homotopy, starts; kwargs...)
else
    function solve(
            H::InterpretedHomotopy, starts::AbstractVector;
            parameters = ComplexF64[], seed = nothing, kwargs...
        )
        R = solve(InterpretedHomotopyWrapper(H; parameters), starts; kwargs...)
        isnothing(seed) ? R : _with_seed(R, seed)
    end
end

# A projective dimension d corresponds to d + 1 homogeneous coordinates.
function _chart_blocks(vars, dims)
    all(d -> d >= 0, dims) && sum(d -> d + 1, dims; init = 0) == length(vars) ||
        throw(DimensionMismatch("the chart dimensions do not match the variables"))
    ends = cumsum(collect(dims) .+ 1)
    return [vars[(k - d):k] for (k, d) in zip(ends, dims)]
end

"""
    on_affine_chart(F::System; seed)

Add the equation `ℓ(x) = 1` with a random linear form `ℓ` for each variable group of the homogeneous
system `F`. The solutions are representatives of the solutions in projective space.
[`solve`](@ref) and the other functions do this automatically.
"""
function on_affine_chart(F::System; seed::Integer = rand(Random.RandomDevice(), UInt32))
    chart = Slices.homogeneous_chart(F, F.variable_groups, seed)
    return System([chart.rows; chart.patches], F.variables, F.parameters; F.variable_groups)
end

function on_affine_chart(F::System, dims; kwargs...)
    isnothing(dims) && return on_affine_chart(F; kwargs...)
    groups = _chart_blocks(variables(F), dims)
    return on_affine_chart(
        System(
            F.expressions, F.variables, F.parameters; variable_groups = groups,
            defs = F.defs
        ); kwargs...
    )
end
on_affine_chart(F::InterpretedSystem, dims = nothing; kwargs...) =
    fixed(on_affine_chart(F.system, dims; kwargs...))

function on_affine_chart(H::Homotopy, dims = nothing; seed::Integer = rand(Random.RandomDevice(), UInt32))
    blocks = isnothing(dims) ? [variables(H)] : _chart_blocks(variables(H), dims)
    rng = Random.Xoshiro(seed)
    patches = [sum(randn(rng, ComplexF64) * v for v in group) - 1 for group in blocks]
    return Homotopy([expressions(H); patches], variables(H), H.t, parameters(H); defs = H.defs)
end
on_affine_chart(H::InterpretedHomotopy, dims = nothing; kwargs...) =
    fixed(on_affine_chart(H.homotopy, dims; kwargs...))

"""Add affine chart equations to a homogeneous system. See [`on_affine_chart`](@ref)."""
AffineChartSystem(F; kwargs...) = on_affine_chart(F; kwargs...)
"""Add affine chart equations to a homotopy. See [`on_affine_chart`](@ref)."""
AffineChartHomotopy(H; kwargs...) = on_affine_chart(H; kwargs...)
function _chart_equation(vars, v)
    length(vars) == length(v) || throw(DimensionMismatch("one chart coefficient per variable required"))
    return sum(x * a for (x, a) in zip(vars, v)) - 1
end
AffineChartSystem(F::System, v::AbstractVector) =
    System([expressions(F); _chart_equation(variables(F), v)], variables(F), parameters(F); defs = F.defs)
AffineChartHomotopy(H::Homotopy, v::AbstractVector) =
    Homotopy([expressions(H); _chart_equation(variables(H), v)], variables(H), H.t, parameters(H); defs = H.defs)
AffineChartSystem(F::InterpretedSystem, v::AbstractVector) = fixed(AffineChartSystem(F.system, v))
AffineChartHomotopy(H::InterpretedHomotopy, v::AbstractVector) = fixed(AffineChartHomotopy(H.homotopy, v))

export system, linear_subspace

"""A system with the equations of a linear subspace. Construct it with [`slice`](@ref)."""
const SlicedSystem = Slice
system(S::Slice) = S.system
linear_subspace(S::Slice) = S.subspace
Base.size(S::Slice) = (size(S.system, 1) + codim(S.subspace), size(S.system, 2))
Base.size(S::Slice, i::Integer) = size(S)[i]
ModelKit.variables(S::Slice) = variables(S.system)
ModelKit.parameters(S::Slice) = parameters(S.system)
(S::Slice)(x, p = nothing) = (S.system ∩ S.subspace)(x, p)
solve(S::Slice; kwargs...) = solve(S.system; target_subspace = S.subspace, kwargs...)
solve(S::Slice, alg::AbstractStartSystemAlgorithm; kwargs...) =
    solve(S.system, alg; target_subspace = S.subspace, kwargs...)

"""
    RandomizedSystem(F, k; identity_block = true)
    RandomizedSystem(F, A; identity_block = true)

Form `k` linear combinations of the equations in `F`. With an identity block
the matrix of the combinations is `[I A]`. Otherwise it is `A`.
"""
const RandomizedSystem = SquaredSystem
function SquaredSystem(
        F::Union{System, InterpretedSystem}, k::Integer;
        identity_block = true, rng = Random.default_rng()
    )
    1 <= k <= size(F, 1) || throw(ArgumentError("invalid number of combinations"))
    return SquaredSystem(F, randn(rng, ComplexF64, k, size(F, 1) - (identity_block ? k : 0)); identity_block)
end
function SquaredSystem(F::Union{System, InterpretedSystem}, A::AbstractMatrix; identity_block = true)
    k = size(A, 1)
    M = identity_block ? [Matrix{ComplexF64}(LinearAlgebra.I, k, k) A] : Matrix{ComplexF64}(A)
    size(M, 2) == size(F, 1) || throw(DimensionMismatch("incompatible randomization matrix"))
    return Certification.squared_system(
        _unwrap_modelkit_system(F), _unwrap_interpreted_system(F),
        M, :randomized, collect(1:k)
    )
end
(S::SquaredSystem)(x, p = nothing) = S.squared(x, p)

function _check_excess_system(S::SquaredSystem)
    return iszero(nparameters(S.original)) || throw(
        ArgumentError(
            "fix the target parameters with fix_parameters(F, p) before constructing RandomizedSystem"
        )
    )
end

"""
    excess_solution_check!(r, S::RandomizedSystem[, cache::NewtonCache])

Mark a finite endpoint as excess if it fails the original equations.
An undecided test leaves the record unchanged. Fix the parameters of the
original system first, or use `excess_solution_check(S, solution(r), p)`.
"""
function excess_solution_check!(r::PathResult, S::SquaredSystem, cache::NewtonCache = NewtonCache(S.original))
    is_finite(r) || return r
    _check_excess_system(S)
    F = Certification.checked_cache_system(S.original, cache.work)
    length(solution(r)) == size(F, 2) || throw(DimensionMismatch("invalid point dimension"))
    size(F, 1) == size(F, 2) && return r
    if Certification.excess_solution_check_with_cache(cache.work, F, something(r.x_ext, r.x), nothing; prove = false) === :excess
        r.status = r.kind = :excess_solution
        r.multiplicity = 0
    end
    return r
end
struct _ExcessSolutionCheck
    system::SquaredSystem
end
Base.show(io::IO, c::_ExcessSolutionCheck) = print(io, "excess_solution_check(", c.system, ")")
(c::_ExcessSolutionCheck)(r::PathResult) = excess_solution_check!(r, c.system)
excess_solution_check(S::SquaredSystem) = _ExcessSolutionCheck(S)

"""
    OverdeterminedTracker(tracker, S::RandomizedSystem)

Apply [`excess_solution_check!`](@ref) to each path from a tracker or solver.
Supply `S` with fixed target parameters. For an ordinary [`Tracker`](@ref),
the returned [`PathResult`](@ref) retains the original tracking attempt.
"""
struct OverdeterminedTracker{T} <: AbstractPathTracker
    tracker::T
    system::SquaredSystem
    cache::NewtonCache
    function OverdeterminedTracker(tracker::T, S::SquaredSystem) where {T}
        _check_excess_system(S)
        return new{T}(tracker, S, NewtonCache(S.original))
    end
end
Base.show(io::IO, T::OverdeterminedTracker) = print(io, "OverdeterminedTracker(", T.tracker, ", ", T.system, ")")
track(T::OverdeterminedTracker, x, args...; kwargs...) =
    excess_solution_check!(track(T.tracker, x, args...; kwargs...), T.system, T.cache)
function track(T::OverdeterminedTracker{<:Tracker}, x, args...; path_number = nothing, kwargs...)
    a = track(T.tracker, x, args...; kwargs...)
    ok = is_success(a)
    r = PathResult(
        something(path_number, 1), a.status, copy(a.x), 0, [a], :none,
        ok ? :regular : :failed, Int(ok), 0, nothing, a.x_ext
    )
    r.start_solution = Vector{ComplexF64}(x isa TrackerResult ? solution(x) : x)
    r.multiplicity = Int(ok)
    _fill_residuals!([r], T.cache.work.F, nothing)
    return excess_solution_check!(r, T.system, T.cache)
end

"""Construct a solver for SemialgebraicSets. Load SemialgebraicSets before calling it."""
SemialgebraicSetsHCSolver(; real_atol = 1.0e-6, real_tol = real_atol, real_rtol = 0.0, kwargs...) =
    semialgebraic_solver(; real_tol, real_rtol, kwargs...)
