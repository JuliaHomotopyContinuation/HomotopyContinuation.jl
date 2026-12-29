# Generates deterministic plain-array frozen start sets for the parameter-homotopy
# benchmark cases once on the base commit so base and head track identical paths.

using Serialization: serialize

function parse_prep_args(args::Vector{String})
    suite_path = ""
    out_path = ""
    i = 1
    while i <= length(args)
        arg = args[i]
        if arg == "--suite" && i < length(args)
            suite_path = args[i + 1]
            i += 2
        elseif arg == "--out" && i < length(args)
            out_path = args[i + 1]
            i += 2
        else
            error("Unknown argument: $arg")
        end
    end
    isempty(suite_path) && error("--suite is required")
    isempty(out_path) && error("--out is required")
    return (suite_path = suite_path, out_path = out_path)
end

const PREP_CFG = parse_prep_args(ARGS)
include(PREP_CFG.suite_path)

frozen = generate_frozen_inputs()
serialize(PREP_CFG.out_path, frozen)
