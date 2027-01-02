module PublicInterfaceTests
using Test, HomotopyContinuation
const HC = HomotopyContinuation

# All names in this list are public. If one of them is removed on purpose, also
# remove it from the list.
const public_names = readlines(joinpath(@__DIR__, "data", "public_names.tsv"))

@testset "Public names and displays of $mod" for mod in (HC, HC.ModelKit, HC.TrackerCode)
    prefix = string(nameof(mod), '\t')
    expected = Set(Symbol(last(split(row, '\t'))) for row in public_names if startswith(row, prefix))
    @test !isempty(expected)
    @test isempty(setdiff(expected, names(mod)))
    for name in names(mod)
        @test isdefined(mod, name)
    end
    # Public constructors and unexported types returned by public functions.
    extra = mod === HC ? (
            (HC, :SliceSolver), (HC, :SubspaceGeodesic),
            (HC.HCCore, :_StartPaths), (HC.HCCore, :_StartPath), (HC.HCCore, :_EndpointStarts),
            (HC, :ToricStartPoint), (HC, :ToricHomotopy), (HC, :MultiHomogeneousHomotopy),
            (HC, :TotalDegreeHomotopy), (HC.HCCore, :_PathIterator), (HC, :DeflationResult),
            (HC, :NewtonEstimate), (HC.HCCore, :_ExcessSolutionCheck),
        ) : mod === HC.ModelKit ? (
            (mod, :DAGArena), (mod, :TapeAnalysis), (mod, :TaylorTape),
            (mod, :ArcPredictor), (mod, :InstructionSequence),
        ) : ((mod, :codes),)
    types = Set{Any}()
    for (owner, name) in ([(mod, n) for n in names(mod)]..., extra...)
        T = getfield(owner, name)
        T isa Union{DataType, UnionAll} && !isabstracttype(T) || continue
        push!(types, T)
        m = which(show, Tuple{IO, T})
        @test m.module in (HC, HC.ModelKit, HC.HCCore, HC.TrackerCode, HC.Progress, HC.Checkpoints, HC.Certification, HC.StartSystems, HC.PolyhedralHomotopy, HC.CertifiedPathTracking, HC.Monodromy, HC.NumericalAlgebraicGeometry)
        # Base's generic text method forwards to show(io, x). A more specific
        # Base method (e.g. for Function) can hide the intended display.
        plain = which(show, Tuple{IO, MIME"text/plain", T})
        @test plain.module in (HC, HC.ModelKit, HC.HCCore, HC.TrackerCode, HC.Progress, HC.Checkpoints, HC.Certification, HC.StartSystems, HC.PolyhedralHomotopy, HC.CertifiedPathTracking, HC.Monodromy, HC.NumericalAlgebraicGeometry) ||
            plain === which(show, Tuple{IO, MIME"text/plain", Any})
    end
    println(
        nameof(mod), " — ", length(expected), " public names and ", length(types), " display types checked"
    )
end
end
