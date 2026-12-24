export total_degree, polyhedral, solver_startsolutions, start_parameters!, target_parameters!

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
    _StartPath(p.source, i)
end
Base.broadcastable(S::Solver) = Ref(S)
# The paths of the solver that belong to the given start solutions, `nothing` for all paths.
function _start_indices(S::Solver, starts)
    all_starts = S.ab_initio.starts
    starts isa _StartPaths && starts.source === all_starts && return nothing
    all(p -> p isa _StartPath && p.source === all_starts, starts) ||
        throw(ArgumentError("use the start solutions from solver_startsolutions"))
    Int[p.index for p in starts]
end
function track(S::Solver, p::_StartPath)
    !isnothing(S.ab_initio) && S.ab_initio.starts === p.source ||
        throw(ArgumentError("start belongs to a different solver"))
    r = only(_solve_reusing(S; path_range = p.index:p.index).records)
    r.start = p.index
    r
end
function track(S::Solver, x::AbstractVector)
    isnothing(S.ab_initio) || throw(ArgumentError("use a start from solver_startsolutions"))
    only(solve(S, [x]; progress = false).records)
end

"""
    start_parameters!(S::Solver, p)

Set the start parameters of `S` to `p`.
"""
function start_parameters!(S::Solver, p)
    isnothing(S.ab_initio) || throw(ArgumentError("expected a parameter solver"))
    retarget_homotopy!(S.base_H, p, S.base_H.q)
    S
end
"""
    target_parameters!(S::Solver, q)

Set the target parameters of `S` to `q`.
"""
function target_parameters!(S::Solver, q)
    isnothing(S.ab_initio) || throw(ArgumentError("expected a parameter solver"))
    retarget_homotopy!(S.base_H, S.base_H.p, q)
    S
end

"""
    solver_startsolutions(F; start_system=:auto, generic_parameters=nothing, ...)

Return a reusable solver and its starts. Use `track.(solver, starts)` for
individual paths. Keep each indexed start with its solver. For parameter
tracking, supply the initial fiber in `generic_parameters`.
"""
function solver_startsolutions(F::_StartSystemInput; start_system = :auto,
        generic_parameters = nothing, target_parameters = nothing, projective = :auto,
        seed = nothing, variable_groups = nothing, only_non_zero = false,
        only_torus = only_non_zero, show_progress = false, kwargs...)
    sys = _unwrap_modelkit_system(F)
    patched = _projective_input(sys, variable_groups, seed, projective)
    fixed = length(patched) - length(sys)
    if !isnothing(generic_parameters)
        R = solve(sys; start_system, target_parameters = generic_parameters, seed, projective,
            variable_groups, only_torus, show_progress, kwargs...)
        S = Solver(sys; start_parameters = generic_parameters, seed, projective, variable_groups,
            target_parameters = something(target_parameters, generic_parameters), kwargs...)
        return S, solutions(R)
    end
    target = _specialize_parameters(patched, target_parameters)
    m, n = size(target)
    grouped = !isnothing(_resolve_variable_groups(target, variable_groups))
    mode = start_system === :total_degree && grouped ? :multihomogeneous : start_system
    # Keep chart equations separate. Mixing them into higher degree rows
    # adds paths at infinity and changes the normalization during tracking.
    square = m > n && (mode in (:total_degree, :multihomogeneous) || fixed > 0) ?
        square_up(target; mode = :degree, fixed, seed) : nothing
    opts = _solve_options(; kwargs...)
    S = _build_nonparametric_solver(target; start_system = mode, variable_groups,
        seed, only_torus, tearing = :none, square, opts...)
    S, _StartPaths(S.ab_initio.starts)
end
solver_startsolutions(rows::AbstractVector{<:Symbolic}; kwargs...) =
    solver_startsolutions(System(rows); kwargs...)
solver_startsolutions(rows::AbstractVector{<:ModelKit.MP.AbstractPolynomialLike};
        parameters = nothing, variable_ordering = nothing, variables = variable_ordering,
        variable_groups = nothing, kwargs...) =
    solver_startsolutions(System(rows; parameters, variables, variable_groups); kwargs...)
"""
    total_degree(F; options...)

A solver for the total degree start system and its start solutions. The same as
`solver_startsolutions(F; start_system = :total_degree, options...)`.

```julia
S, starts = total_degree(F)
results = track.(S, starts)
```
"""
total_degree(F; kwargs...) = solver_startsolutions(F; start_system = :total_degree, kwargs...)
"""
    polyhedral(F; options...)
    polyhedral(support, coefficients; options...)

A solver for the polyhedral start system and its start solutions. The same as
`solver_startsolutions(F; start_system = :polyhedral, options...)`.
"""
polyhedral(F; kwargs...) = solver_startsolutions(F; start_system = :polyhedral, kwargs...)
function polyhedral(support, coeffs; kwargs...)
    for row in coeffs, c in row
        z = ComplexF64(c)
        isfinite(z) && (!iszero(z) || iszero(c)) ||
            throw(ArgumentError("coefficient outside the range of ComplexF64"))
    end
    polyhedral(System(support, coeffs); kwargs...)
end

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
fixed(F::System) = InterpretedSystem(F)

struct Slice{F}
    system::F
    subspace::LinearSubspace
end
"""
    slice(F, L::LinearSubspace)

The system `F` restricted to the linear subspace `L`. The same as `F ∩ L`, but `F` and `L` are kept
separately.
"""
slice(F, L::LinearSubspace) = Slice(F, L)
Base.show(io::IO, S::Slice) = print(io, "Slice(", _count_string(size(S.system, 1), "equation"), " in ",
    _count_string(size(S.system, 2), "variable"), ", ", S.subspace, ")")
Base.show(io::IO, m::MIME"text/plain", S::Slice) = _print_block(io) do io
    println(io, "Slice of the system")
    show(io, m, S.system)
    println(io, "\nwith the")
    show(io, m, S.subspace)
end
struct SliceSolver{T}
    trackers::Vector{T}
    target::LinearSubspace
end
Base.broadcastable(S::SliceSolver) = Ref(S)
function solver_startsolutions(G::Slice, F::Slice; intrinsic = :auto, seed = nothing, kwargs...)
    G.system === F.system || throw(ArgumentError("slice moves require the same system"))
    H = linear_subspace_homotopy(F.system, G.subspace, F.subspace; intrinsic, rng = Random.Xoshiro(seed))
    R = solve(G.system; target_subspace = G.subspace, seed, kwargs...)
    opts = _solve_options(; kwargs...)
    t_opts = get(opts, :options, nothing)
    T = isnothing(t_opts) ? Tracker(H) : Tracker(H; options = t_opts)
    SliceSolver([(; tracker = T)], F.subspace), solutions(R)
end
function track(S::SliceSolver, x::AbstractVector)
    T = only(S.trackers).tracker
    H = unwrap_homotopy(T.homotopy)
    r_amb = if H isa ExtrinsicSubspaceHomotopy
        track(T, x)
    else
        r = track(T, start_coordinates(H, x))
        x_ext = r.x_ext === nothing ? nothing : target_extrinsic(H, r.x_ext)
        x_f64 = x_ext === nothing ? target_extrinsic(H, r.x) : ComplexF64.(x_ext)
        TrackerResult(r.status, x_f64, r.t, r.accuracy,
            r.accepted_steps, r.rejected_steps, r.factorizations, r.solves, x_ext,
            r.reason, r.cost_units, r.chk_t, nothing)
    end
    ok = is_success(r_amb)
    PathResult(1, r_amb.status, copy(r_amb.x), 1, TrackerResult[r_amb], :none,
        ok ? :regular : :failed, ok ? 1 : 0, 0, nothing, r_amb.x_ext)
end


_slice_system(F::AbstractVector) = System(F)
_slice_system(f::Symbolic) = System([f])
_slice_system(F) = _unwrap_modelkit_system(F)
"""
    intersect(F::System, L::LinearSubspace)
    F ∩ L

Return the system with the equations of `F` and the linear equations of `L`.
"""
Base.intersect(F::Union{System,InterpretedSystem}, L::LinearSubspace) = _sliced_system(_slice_system(F), L)
Base.intersect(L::LinearSubspace, F::Union{System,InterpretedSystem}) = F ∩ L
is_real(S::Slice) = is_real(_slice_system(S.system)) && isreal(S.subspace.A) && isreal(S.subspace.b)
certify(S::Slice, points; kwargs...) =
    certify(_sliced_system(_slice_system(S.system), S.subspace), points; kwargs...)
