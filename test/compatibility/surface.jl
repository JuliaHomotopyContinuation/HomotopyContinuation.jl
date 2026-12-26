module PublicInterfaceTests
using Test, HomotopyContinuation
const HC = HomotopyContinuation

# Keep these exceptions narrow. A new omission must fail the test, and
# restoring a name requires removing the corresponding exception here.
const retired = Set(
    Symbol.(
        split(
            """
                BSPPartition bsp max_leaf_size nleaf_splits nleaves oversized_leaves unsplittable_leaves
                CompiledHomotopy CompiledSystem MixedHomotopy MixedSystem set_default_compile
                TrackerParameters CONSERVATIVE_TRACKER_PARAMETERS DEFAULT_TRACKER_PARAMETERS FAST_TRACKER_PARAMETERS
            """
        )
    )
)
const baseline = readlines(joinpath(@__DIR__, "v2.24.1.tsv"))

@testset "Public names and displays of $mod" for mod in (HC, HC.ModelKit, HC.TrackerCode)
    prefix = string(nameof(mod), '\t')
    old = Set(Symbol(last(split(row, '\t'))) for row in baseline if startswith(row, prefix))
    @test !isempty(old)
    @test setdiff(old, names(mod)) == intersect(old, retired)
    for name in names(mod)
        @test isdefined(mod, name)
    end
    # Public constructors and unexported types returned by public functions.
    extra = mod === HC ? (
            :SliceSolver, :SubspaceGeodesic, :_StartPaths, :_StartPath,
            :_EndpointStarts, :ToricStartPoint, :ToricHomotopy, :MultiHomogeneousHomotopy,
            :TotalDegreeHomotopy, :_PathIterator, :DeflationResult, :NewtonEstimate,
            :_ExcessSolutionCheck,
        ) :
        mod === HC.ModelKit ? (
            :DAGArena, :TapeAnalysis, :TaylorTape, :ArcPredictor,
            :InstructionSequence,
        ) : (:codes,)
    types = Set{Any}()
    # Check display methods on exported types and unexported types returned by
    # user-facing functions; non-exported `public` inter-package seam bindings
    # (including foreign aliases such as `ComplexDF64`) are excluded.
    exported = (name for name in names(mod) if Base.isexported(mod, name))
    for name in (exported..., extra...)
        T = isdefined(mod, name) ? getfield(mod, name) : getfield(HC.HomotopyContinuationCore, name)
        T isa Union{DataType, UnionAll} && !isabstracttype(T) || continue
        push!(types, T)
        m = which(show, Tuple{IO, T})
        @test m.module in (HC, HC.ModelKit, HC.HomotopyContinuationCore, HC.TrackerCode, HC.Progress, HC.Checkpoints, HC.Certification, HC.PolyhedralHomotopy, HC.CertifiedPathTracking, HC.Monodromy, HC.NumericalAlgebraicGeometry)
        # Base's generic text method forwards to show(io, x). A more specific
        # Base method (e.g. for Function) can hide the intended display.
        plain = which(show, Tuple{IO, MIME"text/plain", T})
        @test plain.module in (HC, HC.ModelKit, HC.HomotopyContinuationCore, HC.TrackerCode, HC.Progress, HC.Checkpoints, HC.Certification, HC.PolyhedralHomotopy, HC.CertifiedPathTracking, HC.Monodromy, HC.NumericalAlgebraicGeometry) ||
            plain === which(show, Tuple{IO, MIME"text/plain", Any})
    end
    println(
        nameof(mod), " — ", length(old), " release names, ", length(intersect(old, names(mod))),
        " retained, ", length(types), " display types checked"
    )
end
end
