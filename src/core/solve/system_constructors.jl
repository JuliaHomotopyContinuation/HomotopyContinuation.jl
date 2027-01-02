export AffineChartSystem, AffineChartHomotopy, CompositionSystem, FixedParameterHomotopy,
    SlicedSystem, RandomizedSystem, OverdeterminedTracker,
    excess_solution_check!, SemialgebraicSetsHCSolver, on_affine_chart

"""
    fixed(H::Homotopy)

Constructs an [`InterpretedHomotopy`](@ref) from `H`. This is used for the numerical evaluation of `H`.
"""
function fixed(H::Homotopy; compile = nothing)
    isnothing(compile) || _legacy_compile(compile, :fixed)
    return InterpretedHomotopy(H)
end
function fixed(F::Union{InterpretedSystem, InterpretedHomotopy}; compile = nothing)
    isnothing(compile) || _legacy_compile(compile, :fixed)
    return F
end
"""
    CompositionSystem(G, F)

Construct the system ``G(F(x))``. The same as [`compose`](@ref).
"""
CompositionSystem(outer, inner) = compose(outer, inner)

"""
    FixedParameterHomotopy(H, p)

Construct a homotopy from the given homotopy `H` with the given parameters `p` fixed. The same as `fix_parameters(H, p)`.
"""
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
    on_affine_chart(F::System, dimensions; seed)

Given a homogeneous system ``F`` on ``ℙ^{m_1} × ⋯ × ℙ^{m_N}`` this constructs the system on a random affine chart. That is, for each variable group we add an
equation ``vᵀx = 1``, where the entries of ``v`` are random complex numbers.
The solutions are representatives of the solutions in projective space.

The `dimensions` are the numbers ``m_1, …, m_N``. By default, they are given by the variable groups of `F`.
Note that for homogeneous systems [`solve`](@ref) does this automatically.
"""
function on_affine_chart(F::System; seed::Integer = rand(Random.RandomDevice(), UInt32))
    chart = _homogeneous_chart(F, F.variable_groups, seed)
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

"""
    AffineChartSystem(F; seed)
    AffineChartSystem(F, v)

Given a homogeneous system ``F`` this creates a new affine system, which operates on the affine chart defined by the vector ``v`` and the
augmented condition ``vᵀx = 1``. If `v` is not given, a random chart is used, see [`on_affine_chart`](@ref).
"""
AffineChartSystem(F; kwargs...) = on_affine_chart(F; kwargs...)
"""
    AffineChartHomotopy(H; seed)
    AffineChartHomotopy(H, v)

Given a homogeneous homotopy ``H(x,t)`` this creates a new homotopy, which operates on the affine chart defined by the vector ``v`` and the
augmented condition ``vᵀx = 1``. If `v` is not given, a random chart is used, see [`on_affine_chart`](@ref).
"""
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

"""
    SlicedSystem

A system together with a linear subspace. It is constructed with [`slice`](@ref).
"""
const SlicedSystem = Slice
system(S::Slice) = S.system
linear_subspace(S::Slice) = S.subspace
Base.size(S::Slice) = (size(S.system, 1) + codim(S.subspace), size(S.system, 2))
Base.size(S::Slice, i::Integer) = size(S)[i]
ModelKit.variables(S::Slice) = variables(S.system)
ModelKit.parameters(S::Slice) = parameters(S.system)
(S::Slice)(x, p = nothing) = (S.system ∩ S.subspace)(x, p)
solve(S::Slice; kwargs...) = solve(S.system; target_subspace = S.subspace, kwargs...)

"""
    RandomizedSystem(F, k::Integer; identity_block = true)

Given a system `F` of ``n`` equations this constructs the system
``\\mathfrak{R}(F; k)(x) = A⋅F(x)`` where ``A`` is a ``k × n`` matrix.
If `identity_block = true` then the first `k` columns of ``A`` form an identity matrix.
The other entries are random complex numbers. See Chapter 13.5 in [^SW05] for more details.

    RandomizedSystem(F, A::AbstractMatrix; identity_block = true)

Explicitly provide the used randomization matrix. If `identity_block = true` then `A` has to be a ``k × (n - k)`` matrix.
Otherwise `A` has to be a ``k × n`` matrix.

[^SW05]: Sommese, A. J., & Wampler, C. W. (2005). The Numerical Solution of Systems of Polynomials Arising in Engineering and Science. World Scientific.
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
    excess_solution_check!(path_result::PathResult, F::RandomizedSystem, newton_cache = NewtonCache(F.original))

Assigns to the [`PathResult`](@ref) `path_result` the status `:excess_solution` if
the `path_result` is a solution of the randomized system `F` but not of
the polynomial system underlying `F`. If this can't be decided, `path_result` is not changed.

Note that the system underlying `F` must not have parameters, see [`fix_parameters`](@ref). Otherwise, use `excess_solution_check(F, solution(path_result), p)`.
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
    OverdeterminedTracker(tracker, F::RandomizedSystem)

Wraps the given `tracker` to apply [`excess_solution_check!`](@ref) for the given randomized system `F` on each path result.
Here, `tracker` is a path tracker or a [`Solver`](@ref). Note that the system underlying `F` must not have parameters.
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

"""
    SemialgebraicSetsHCSolver(; options...)

Construct a solver for SemialgebraicSets. This requires to load `SemialgebraicSets`.

## Options

* `real_atol = 1e-6` and `real_rtol = 0.0`: the tolerances for checking whether a solution is real.
* `excess_residual_tol`: for overdetermined systems, real points are accepted if the maximal absolute value of the equations is at
  most `excess_residual_tol`. By default, solutions which do not satisfy all equations are excluded.

The other options are passed to [`solve`](@ref).
"""
SemialgebraicSetsHCSolver(; real_atol = 1.0e-6, real_tol = real_atol, real_rtol = 0.0, kwargs...) =
    semialgebraic_solver(; real_tol, real_rtol, kwargs...)
