using Documenter, HomotopyContinuation

DocMeta.setdocmeta!(
    HomotopyContinuation, :DocTestSetup, :(using HomotopyContinuation); recursive = true
)

# Documenter checks that exported docstrings appear in the manual. Also reject
# exports with no docstring. DynamicPolynomials owns the re-exported @polyvar.
for mod in (HomotopyContinuation, HomotopyContinuation.ModelKit)
    bindings = setdiff(names(mod), [:HomotopyContinuation, :ModelKit, Symbol("@polyvar")])
    undocumented = filter(name -> !Docs.hasdoc(mod, name), bindings)
    isempty(undocumented) || error("Missing docstrings in $mod for $(join(undocumented, ", "))")
    @info "Verified $(length(bindings)) exported bindings in $mod"
end

makedocs(
    sitename = "HomotopyContinuation.jl",
    pages = [
        "Introduction" => "index.md",
        "Problem formulation" => [
            "ModelKit" => "model_kit.md",
            "Systems" => "systems.md",
            "Homotopies" => "homotopies.md",
            "Linear Subspaces" => "linear_subspaces.md",
        ],
        "Solving Systems" => [
            "Solve (finitely many solutions)" => "solve.md",
            "Positive dimensional solution sets" => "witness_sets.md",
            "Monodromy" => "monodromy.md",
            "Results" => "result.md",
            "Certification" => "certification.md",
            "Examples" => "solve_examples.md",
            "Start systems" => "start_systems.md",
        ],
        "Trackers" => ["Tracker" => "tracker.md", "EndgameTracker" => "endgame_tracker.md"],
        "Further methods" => [
            "Certified tracking" => "certified_tracking.md",
            "Geometry" => "geometry.md",
            "Projections" => "projections.md",
            "Visualization" => "visualization.md",
            "Checkpoints" => "checkpoints.md",
        ],
        "Miscellaneous" => "misc.md",
        "Package structure" => "structure.md",
    ],
    format = Documenter.HTML(
        prettyurls = get(ENV, "CI", nothing) == "true",
        edit_link = "main",
    ),
    modules = [HomotopyContinuation, HomotopyContinuation.ModelKit],
    checkdocs = :exports,
)
