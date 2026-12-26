using HomotopyContinuation

# Intersect the affine line with x² - 4 = 0 by three u-regeneration moves.
function checkpoint_example(directory; through = 3, restart_from = nothing)
    @var x u t a b c
    F = System(
        [(1 - t) * (u^2 - 1) + im * t * (x^2 - 4), a * x + b * u - c],
        [x, u], [t, a, b, c]
    )
    starts = [[0, 1], [0, -1]]
    waypoints = [
        [0, 1, 0, 0],      # x = 0, u² = 1
        [0, 1, 1, 1 // 4],   # x + u = 1/4
        [1, 1, 1, 1 // 4],   # x² = 4
        [1, 0, 1, 0],      # u = 0
    ]
    result = checkpointed_certify_paths(
        DirectoryCheckpoints(directory), F, starts,
        waypoints[1:(through + 1)]; batch_size = 1, restart_from
    )
    for h in result.history
        println("Leg ", h.leg, ", path ", only(h.indices), " was ", h.source)
    end
    for box in result.boxes
        println("Center ", box.center)
    end
    return result
end

if abspath(PROGRAM_FILE) == @__FILE__
    1 <= length(ARGS) <= 2 || error("Supply the checkpoint directory and optionally the last leg.")
    checkpoint_example(ARGS[1]; through = length(ARGS) == 1 ? 3 : parse(Int, ARGS[2]))
end
