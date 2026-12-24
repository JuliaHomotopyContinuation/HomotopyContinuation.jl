export monodromy_solve

function _chart_actions(actions, chart)
    group = HomotopyContinuation._normalize_symmetry(actions)
    isnothing(group) && return nothing
    generators = map(eachindex(group.generators)) do j
        HomotopyContinuation._ChartSymmetryAction(group.generators[j], group.is_param_dependent[j], chart)
    end
    return SymmetryGroup(generators...; max_orbit = group.max_orbit)
end

function monodromy_solve(
        F, args...; group_action = nothing, group_actions = group_action,
        max_loops_no_progress = nothing, kwargs...
    )
    # Preserve v2's fixed limit. Validation can require 20 clean rounds.
    slice = (!isempty(args) && last(args) isa HomotopyContinuation.LinearSubspace) ||
        !isnothing(get(kwargs, :dim, nothing)) || !isnothing(get(kwargs, :codim, nothing))
    if isnothing(max_loops_no_progress)
        _, max_loops_no_progress = HomotopyContinuation._monodromy_stopping(15, slice; kwargs...)
    end
    if !slice && F isa HomotopyContinuation._StartSystemInput
        sys = HomotopyContinuation._unwrap_modelkit_system(F)
        if get(kwargs, :projective, :auto) !== false && nvariables(sys) > 1 &&
                ModelKit.is_polynomial(sys) && is_homogeneous(sys)
            original, F, _ = _geometry(sys, true, get(kwargs, :seed, 0))
            chart = HomotopyContinuation._chart_scaling(original, F)
            group_actions = _chart_actions(group_actions, chart)
            if !isempty(args)
                starts_raw = args[1]
                starts_patched = starts_raw isa AbstractVector{<:Number} ?
                    HomotopyContinuation._normalize_start(chart, starts_raw) :
                    HomotopyContinuation._chart_starts(chart, starts_raw)
                args = (starts_patched, Base.tail(args)...)
            end
        end
    end
    return HomotopyContinuation.monodromy_solve(F, args...; group_actions, max_loops_no_progress, kwargs...)
end

function monodromy_solve(
        rows::AbstractVector{<:Symbolic}, args...;
        variables = nothing, parameters = nothing, kwargs...
    )
    return monodromy_solve(System(rows; variables, parameters), args...; kwargs...)
end
function monodromy_solve(
        rows::AbstractVector{<:ModelKit.MP.AbstractPolynomialLike}, args...;
        variable_ordering = nothing, variables = variable_ordering, parameters = nothing, kwargs...
    )
    return monodromy_solve(System(rows; variables, parameters), args...; kwargs...)
end
