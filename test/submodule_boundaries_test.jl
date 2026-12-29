module SubmoduleBoundariesTests

using Test
using HomotopyContinuation

const ROOT = dirname(@__DIR__)
const SRC_DIR = joinpath(ROOT, "src")
const LIB_DIR = joinpath(ROOT, "lib")
const WASM_SRC_DIR = joinpath(ROOT, "wasm", "src")

# Ordered layer table (strict DAG: a submodule may only import from strictly earlier layers,
# or from `HomotopyContinuation` Core if it sits above Core).
const SUBMODULE_SPECS = [
    # (name, src_root, entry_file, owned_prefixes, layer_rank)
    ("ModelKit", joinpath(LIB_DIR, "HomotopyContinuationModelKit", "src"), "ModelKit.jl", ["model_kit/", "ModelKit.jl"], 0),
    ("LA", joinpath(LIB_DIR, "HomotopyContinuationCore", "src"), "LA.jl", ["la/", "LA.jl"], 1),
    ("Printing", joinpath(LIB_DIR, "HomotopyContinuationCore", "src"), "printing.jl", ["printing.jl"], 2),
    ("Progress", joinpath(LIB_DIR, "HomotopyContinuationCore", "src"), "progress.jl", ["progress.jl"], 3),
    ("Checkpoints", joinpath(LIB_DIR, "HomotopyContinuationCore", "src"), "checkpoints.jl", ["checkpoints.jl"], 4),
    ("Certification", joinpath(LIB_DIR, "HomotopyContinuationCore", "src"), "Certification.jl", ["certification/", "Certification.jl"], 5),
    ("HCCore", joinpath(LIB_DIR, "HomotopyContinuationCore", "src"), "HCCore.jl", ["core/", "HCCore.jl"], 6),
    ("StartSystems", joinpath(LIB_DIR, "HomotopyContinuationCore", "src"), "StartSystems.jl", ["start_systems/", "StartSystems.jl"], 7),
    ("PolyhedralHomotopy", joinpath(LIB_DIR, "HomotopyContinuationCore", "src"), "PolyhedralHomotopy.jl", ["polyhedral/", "PolyhedralHomotopy.jl"], 8),
    ("CertifiedPathTracking", joinpath(LIB_DIR, "CertifiedPathTracking", "src"), "CertifiedPathTracking.jl", ["certified_path_tracking/", "CertifiedPathTracking.jl"], 9),
    ("Monodromy", joinpath(LIB_DIR, "MonodromyHomotopy", "src"), "MonodromyHomotopy.jl", ["monodromy/", "MonodromyHomotopy.jl"], 10),
    ("NumericalAlgebraicGeometry", joinpath(LIB_DIR, "NumericalAlgebraicGeometry", "src"), "NumericalAlgebraicGeometry.jl", ["numerical_algebraic_geometry/", "NumericalAlgebraicGeometry.jl"], 11),
    ("HomotopyContinuation", SRC_DIR, "HomotopyContinuation.jl", ["HomotopyContinuation.jl"], 12),
]

function _active_submodules()
    return [
        (name, src_root, file, prefixes, rank) for (name, src_root, file, prefixes, rank) in SUBMODULE_SPECS
            if isfile(joinpath(src_root, file))
    ]
end

const _INTERNAL_PKG_PREFIXES = (
    "HomotopyContinuationModelKit", "HomotopyContinuationCore",
    "CertifiedPathTracking", "MonodromyHomotopy", "NumericalAlgebraicGeometry",
)

function _normalize_import_target(raw::AbstractString)
    if startswith(raw, ".")
        return lstrip(raw, '.')
    end
    parts = split(raw, '.')
    parts[1] in _INTERNAL_PKG_PREFIXES || return nothing
    last_part = parts[end]
    return last_part == "MonodromyHomotopy" ? "Monodromy" : String(last_part)
end

function _parse_relative_imports_with_lines(path::String)
    lines = readlines(path)
    out = Tuple{String, String, Vector{String}, UnitRange{Int}}[]
    i = 1
    while i <= length(lines)
        m = match(r"^\s*(using|import)\s+(\.+[A-Za-z0-9_]+|[A-Za-z0-9_]+(?:\.[A-Za-z0-9_]+)*)\s*:\s*(.*)", lines[i])
        if m !== nothing
            target = _normalize_import_target(m.captures[2])
            if target !== nothing
                start_line = i
                kind = String(m.captures[1])
                body = first(split(String(m.captures[3]), '#'; limit = 2))
                while i < length(lines) && occursin(r"^\s+", lines[i + 1]) &&
                        !occursin(r"^\s*(using|import|include|export|end|module|Base\.|const|function|struct)\b", lines[i + 1])
                    i += 1
                    body *= " " * first(split(lines[i], '#'; limit = 2))
                end
                names = String[strip(first(split(strip(n), " as "; limit = 2))) for n in split(body, ',') if !isempty(strip(n))]
                push!(out, (kind, target, names, start_line:i))
            end
        end
        i += 1
    end
    return out
end

function _parse_relative_imports(path::String)
    return [(kind, target, names) for (kind, target, names, _) in _parse_relative_imports_with_lines(path)]
end

function _owner_module(src_root::String, relpath_src::String, active)
    for (name, mod_root, _, prefixes, _) in active
        mod_root == src_root || continue
        for p in prefixes
            if endswith(p, "/") ? startswith(relpath_src, p) : relpath_src == p
                return name
            end
        end
    end
    # Top-level package wrapper modules (e.g. HomotopyContinuationCore.jl, HomotopyContinuationModelKit.jl)
    if relpath_src in ("HomotopyContinuationCore.jl", "HomotopyContinuationModelKit.jl")
        return "HomotopyContinuation"
    end
    error("Unowned source file in $src_root: $relpath_src")
end

function _all_jl_files(dir::String)
    files = String[]
    isdir(dir) || return files
    for (root, _, names) in walkdir(dir)
        for n in names
            endswith(n, ".jl") && push!(files, joinpath(root, n))
        end
    end
    return sort!(files)
end

function _all_source_files(active)
    roots = unique(src_root for (_, src_root, _, _, _) in active)
    out = Tuple{String, String, String}[]
    for r in roots
        for f in _all_jl_files(r)
            rel = replace(relpath(f, r), '\\' => '/')
            push!(out, (r, rel, f))
        end
    end
    return out
end

@testset "Submodule Boundary Enforcement" begin
    active = _active_submodules()
    @test length(active) == length(SUBMODULE_SPECS)
    rank_of = Dict(name => rank for (name, _, _, _, rank) in active)
    mod_names = Set(name for (name, _, _, _, _) in active)
    all_src = _all_source_files(active)

    @testset "1. Zero underscore-prefixed cross-submodule imports" begin
        violations = String[]
        for (name, src_root, file, _, _) in active
            path = joinpath(src_root, file)
            for (kind, target, syms) in _parse_relative_imports(path)
                for sym in syms
                    if startswith(sym, "_")
                        push!(violations, "$file: $kind $target: $sym")
                    end
                end
            end
        end
        isempty(violations) || @error "Underscore cross-submodule imports found" violations
        @test isempty(violations)
    end

    @testset "2. Zero qualified cross-module underscore calls in src/ and wasm/src/" begin
        check_mods = union(mod_names, Set(["MonodromyHomotopy"]))
        pat = Regex("\\b(" * join(sort!(collect(check_mods)), "|") * ")\\.(_[A-Za-z0-9_!]+)")
        violations = String[]
        for (src_root, rel, f) in all_src
            owner = _owner_module(src_root, rel, active)
            for (lineno, line) in enumerate(eachline(f))
                code = first(split(line, '#'; limit = 2))
                for m in eachmatch(pat, code)
                    target = String(m.captures[1])
                    sym = String(m.captures[2])
                    (target == owner || (target == "MonodromyHomotopy" && owner == "Monodromy")) && continue
                    push!(violations, "$rel:$lineno: $target.$sym (owner=$owner)")
                end
            end
        end
        for f in _all_jl_files(WASM_SRC_DIR)
            rel = replace(relpath(f, WASM_SRC_DIR), '\\' => '/')
            for (lineno, line) in enumerate(eachline(f))
                code = first(split(line, '#'; limit = 2))
                for m in eachmatch(pat, code)
                    target = String(m.captures[1])
                    sym = String(m.captures[2])
                    push!(violations, "wasm/src/$rel:$lineno: $target.$sym")
                end
            end
        end
        isempty(violations) || @error "Qualified cross-module underscore calls found" violations
        @test isempty(violations)
    end

    @testset "3. Acyclic DAG submodule layering" begin
        violations = String[]
        for (name, src_root, file, _, my_rank) in active
            name == "HomotopyContinuation" && continue
            path = joinpath(src_root, file)
            for (kind, target, _) in _parse_relative_imports(path)
                haskey(rank_of, target) || continue
                if rank_of[target] >= my_rank
                    push!(violations, "$file ($name, layer $my_rank) imports $target (layer $(rank_of[target]))")
                end
            end
        end
        isempty(violations) || @error "Layering violations found" violations
        @test isempty(violations)
    end

    @testset "4. Internal submodules have zero accidental exports" begin
        for internal_mod in (HomotopyContinuation.LA, HomotopyContinuation.Printing)
            exps = filter(s -> s !== nameof(internal_mod), names(internal_mod))
            @test isempty(exps)
        end
    end

    @testset "5. Zero unused explicit cross-submodule imports" begin
        violations = String[]
        for (name, src_root, file, _, _) in active
            name == "HomotopyContinuation" && continue
            entry_path = joinpath(src_root, file)
            imps = _parse_relative_imports_with_lines(entry_path)
            isempty(imps) && continue
            imp_lines = BitSet()
            for (_, _, _, rng) in imps
                union!(imp_lines, rng)
            end
            io = IOBuffer()
            for (lineno, line) in enumerate(eachline(entry_path))
                lineno in imp_lines && continue
                println(io, first(split(line, '#'; limit = 2)))
            end
            for (r, rel, f) in all_src
                f == entry_path && continue
                _owner_module(r, rel, active) == name || continue
                for line in eachline(f)
                    println(io, first(split(line, '#'; limit = 2)))
                end
            end
            body = String(take!(io))
            for (kind, target, syms, _) in imps
                for sym in syms
                    esc = replace(sym, r"([.+*?^$()\[\]{}|\\])" => s"\\\1")
                    pat = Regex("(?<![A-Za-z0-9_])" * esc * "(?![A-Za-z0-9_!])")
                    if !occursin(pat, body)
                        push!(violations, "$file: unused $kind $target: $sym")
                    end
                end
            end
        end
        isempty(violations) || @error "Unused explicit submodule imports found" violations
        @test isempty(violations)
    end

    @testset "6. HCCore, StartSystems & PolyhedralHomotopy ownership and MixedSubdivisions isolation" begin
        CORE = HomotopyContinuation.HCCore
        SS = HomotopyContinuation.StartSystems
        PH = HomotopyContinuation.PolyhedralHomotopy
        for sym in (
                :Tracker, :TrackerOptions, :TrackerResult, :Endgame, :EndgameOptions,
                :Solver, :Result, :PathResult, :ParameterHomotopy, :CoefficientHomotopy,
                :LinearSubspace, :OpaqueHomotopy, :solve, :track,
            )
            @test parentmodule(getfield(HomotopyContinuation, sym)) === CORE
        end
        for sym in (
                :TotalDegreeHomotopy, :TotalDegreeStartSolutionsIterator,
                :MultiHomogeneousHomotopy, :MultiHomogeneousStartSolutionsIterator,
                :LinearProductStartSystem, :bezout_number, :multihomogeneous_bezout_number,
                :paths_to_track, :total_degree, :total_degree_start_solutions,
                :total_degree_start_system, :multihomogeneous_start_system,
                :find_optimal_partition,
            )
            @test parentmodule(getfield(HomotopyContinuation, sym)) === SS
        end
        for sym in (
                :ToricHomotopy, :ToricStartPoint, :PolyhedralStartSolutionsIterator,
                :polyhedral, :polyhedral_start_system,
            )
            @test parentmodule(getfield(HomotopyContinuation, sym)) === PH
        end
        @test !isdir(joinpath(LIB_DIR, "HomotopyContinuationCore", "src", "core", "start_systems"))
        # Zero MixedSubdivisions imports outside PolyhedralHomotopy
        ms_violations = String[]
        for (r, rel, f) in all_src
            _owner_module(r, rel, active) == "PolyhedralHomotopy" && continue
            for (lineno, line) in enumerate(eachline(f))
                code = first(split(line, '#'; limit = 2))
                occursin(r"\bMixedSubdivisions\b", code) &&
                    push!(ms_violations, "$rel:$lineno")
            end
        end
        isempty(ms_violations) || @error "MixedSubdivisions referenced outside PolyhedralHomotopy" ms_violations
        @test isempty(ms_violations)
    end
end

end # module SubmoduleBoundariesTests
