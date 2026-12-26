using Documenter, HomotopyContinuation, LinearAlgebra

# Documenter checks that exported docstrings appear in the manual. Also reject
# exports with no docstring. DynamicPolynomials owns the re-exported @polyvar.
const _SUBPACKAGE_MODULES = (
    :HomotopyContinuation, :ModelKit, :HomotopyContinuationCore, :PolyhedralHomotopy,
    :CertifiedPathTracking, :MonodromyHomotopy, :NumericalAlgebraicGeometry,
    Symbol("@polyvar"),
)
for mod in (HomotopyContinuation, HomotopyContinuation.ModelKit)
    exported = [n for n in names(mod) if Base.isexported(mod, n)]
    bindings = setdiff(exported, _SUBPACKAGE_MODULES)
    undocumented = filter(name -> !Docs.hasdoc(mod, name), bindings)
    isempty(undocumented) || error("Missing docstrings in $mod for $(join(undocumented, ", "))")
    @info "Verified $(length(bindings)) exported bindings in $mod"
end

# The migration guide is also read directly on GitHub. Run its Julia blocks in order.
module MigrationExamples
    path = joinpath(@__DIR__, "hc-migration.md")
    examples = collect(eachmatch(r"(?ms)^```julia\n(.*?)^```", read(path, String)))
    isempty(examples) && error("No migration examples found")
    for (i, block) in enumerate(examples)
        Base.include_string(@__MODULE__, block.captures[1], "$path (example $i)")
    end
    @info "Verified $(length(examples)) migration examples"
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
            "Checkpoints" => "checkpoints.md",
        ],
        "Miscellaneous" => "misc.md",
    ],
    format = Documenter.HTML(
        prettyurls = get(ENV, "CI", nothing) == "true",
        edit_link = "main",
    ),
    modules = [
        HomotopyContinuation, HomotopyContinuation.ModelKit,
        HomotopyContinuation.HomotopyContinuationCore, HomotopyContinuation.PolyhedralHomotopy,
        HomotopyContinuation.CertifiedPathTracking, HomotopyContinuation.MonodromyHomotopy,
        HomotopyContinuation.NumericalAlgebraicGeometry,
    ],
    checkdocs = :exports,
)
