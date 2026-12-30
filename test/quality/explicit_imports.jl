using Test: @test, @testset
using ExplicitImports:
    check_all_explicit_imports_via_owners,
    check_no_implicit_imports,
    check_no_self_qualified_accesses,
    check_no_stale_explicit_imports,
    explicit_imports,
    improper_explicit_imports
using HomotopyContinuation: HomotopyContinuation
using SemialgebraicSets: SemialgebraicSets

# Unexported bindings intentionally exposed on the root `HomotopyContinuation`
# module for `wasm/`, `docs/`, and `test/compatibility/surface.jl`.
const ROOT_COMPAT_BINDINGS = Set{Symbol}(
    [
        :AnonymousHomotopy,
        :ComplexDF64,
        :ComplexQD,
        :DeflationResult,
        :DenseLUOnly,
        :DuplicateCache,
        :EXTENDED_TRACKING,
        :ExtPoint,
        :ExtendedLU,
        :FactorizationWorkspace,
        :FiberPool,
        :Float64x2,
        :LinearProductStartSystem,
        :MultiHomogeneousHomotopy,
        :MultiHomogeneousStartSolutionsIterator,
        :NewtonEstimate,
        :OpaqueHomotopy,
        :SliceSolver,
        :SplitLU,
        :SquaredSystem,
        :SubspaceGeodesic,
        :ToricHomotopy,
        :ToricStartPoint,
        :TotalDegreeHomotopy,
        :TotalDegreeStartSolutionsIterator,
        :TrackState,
        :USE_LAPACK,
        :WASM_PROFILE,
        :factorization_workspace,
        :factorize!,
        :factorize_jacobian!,
        :find_duplicates,
        :find_optimal_partition,
        :index_subsets,
        :multihomogeneous_start_system,
        :newton_estimate!,
        :newton_estimates!,
        :polyhedral_start_system,
        :retarget_homotopy!,
        :set_scale!,
        :set_segment!,
        :total_degree_start_system,
        :track_line,
        :worker_system,
    ]
)

@testset "ExplicitImports (HomotopyContinuation)" begin
    @testset "No implicit imports across all submodules" begin
        # Use `skip = (Base, Core)` so cross-submodule implicit imports inside
        # HomotopyContinuation are checked too. Only the umbrella root module is
        # allowed to use bare `using .Submodule` for re-exporting.
        for (mod, names) in explicit_imports(HomotopyContinuation; skip = (Base, Core))
            mod === HomotopyContinuation && continue
            if isnothing(names)
                println("  Unanalyzable submodule: $mod")
            elseif !isempty(names)
                println("  Implicit imports in $mod: ", [n.name => n.source for n in names])
            end
            @test !isnothing(names)
            @test isempty(names)
        end
    end

    @testset "No stale explicit imports" begin
        # `allow_internal_imports = false` ensures intra-package cross-submodule
        # explicit imports are audited too.
        for (mod, entries) in improper_explicit_imports(HomotopyContinuation; allow_internal_imports = false)
            @test !isnothing(entries)
            stale = filter(e -> e.stale, entries)
            if mod === HomotopyContinuation
                stale_names = Set(e.name for e in stale)
                unexpected = filter(e -> !(e.name in ROOT_COMPAT_BINDINGS), stale)
                if !isempty(unexpected)
                    println("  Unexpected stale imports in $mod: ", [(e.name, e.location) for e in unexpected])
                end
                unused_allowlist = sort!(collect(setdiff(ROOT_COMPAT_BINDINGS, stale_names)))
                if !isempty(unused_allowlist)
                    println("  Stale entries in ROOT_COMPAT_BINDINGS: ", unused_allowlist)
                end
                @test isempty(unexpected)
                @test isempty(unused_allowlist)
            else
                if !isempty(stale)
                    println("  Stale explicit imports in $mod: ", [(e.name, e.location) for e in stale])
                end
                @test isempty(stale)
            end
        end
    end

    @testset "Explicit imports via owners" begin
        @test check_all_explicit_imports_via_owners(HomotopyContinuation) === nothing
    end

    @testset "No self-qualified accesses" begin
        # `ModelKit.variables(...)` is used inside `System(...; variables = ...)`
        # where the keyword argument shadows the function name.
        @test check_no_self_qualified_accesses(HomotopyContinuation; ignore = (:variables,)) === nothing
    end

    @testset "Extension (HomotopyContinuationSemialgebraicSetsExt)" begin
        ext = Base.get_extension(HomotopyContinuation, :HomotopyContinuationSemialgebraicSetsExt)
        @test ext isa Module
        @test check_no_implicit_imports(ext) === nothing
        @test check_no_stale_explicit_imports(ext) === nothing
        @test check_all_explicit_imports_via_owners(ext) === nothing
        @test check_no_self_qualified_accesses(ext) === nothing
    end
end
