"""
    using HomotopyContinuation.HCCompat

Import the main interface with the v2 endgame budget and export list.
New scripts can use `using HomotopyContinuation` directly. See the migration
guide for the budget settings and the extra names in the main module.
"""
module HCCompat
import ..HomotopyContinuation

# Re-export the same functions, including all their methods and docstrings.
for name in names(HomotopyContinuation)
    name in (:HomotopyContinuation, :HCCompat, :bezout_number, :EndgameOptions,
        :UniquePoints, :search_in_radius, :add!) && continue
    @eval import ..HomotopyContinuation: $name
    @eval export $name
end

export bezout_number
function bezout_number(F; kwargs...)
    Base.depwarn("bezout_number is deprecated, use paths_to_track(F; start_system = :total_degree)", :bezout_number)
    HomotopyContinuation.bezout_number(F; kwargs...)
end

export EndgameOptions
function EndgameOptions(; max_endgame_steps = nothing, kwargs...)
    isnothing(max_endgame_steps) && return HomotopyContinuation.EndgameOptions(; kwargs...)
    max_endgame_steps >= 0 || throw(ArgumentError("negative endgame budget"))
    # Trackers have a positive per-segment step cap. A zero total budget
    # stops the calculation before any tracker enters the endgame.
    cap = max(1, max_endgame_steps)
    HomotopyContinuation.EndgameOptions(; finish_budget = cap, segment_budget = cap,
        confirm_budget = cap, max_total_cost = max_endgame_steps, kwargs...)
end

end
