# Package call sites allowed to dispatch at runtime in hot numerical kernels,
# keyed by `(function, path, callee)`, each with its reason. `callee` is the
# immediate non-package function invoked by the package frame (`"Module.name"`),
# `"Base"` for Base/Core, or `":self"` when the dispatch happens directly inside
# the package frame (`call_site` in `test/quality/helpers/jet_analysis.jl`).
#
# `test/quality/jet.jl` fails on runtime dispatch anywhere else in the checked
# numerical kernels (including an unlisted callee inside an already-exempted
# function) and fails on any entry here that is no longer reached.

const EXEMPTIONS = Dict{Tuple{Symbol, String, String}, String}(
    (
        :_exec_stage!,
        "lib/ModelKit/src/model_kit/instruction_interpreter.jl",
        ":self",
    ) => "intentional Base.inferencebarrier isolating the non-polynomial transcendental interpreter from the polynomial hot path",
)
