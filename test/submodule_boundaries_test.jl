module SubmoduleBoundariesTests

using Test
using HomotopyContinuation

const ROOT = dirname(@__DIR__)
const SRC_DIR = joinpath(ROOT, "src")
const WASM_SRC_DIR = joinpath(ROOT, "wasm", "src")

# Ordered layer table (strict DAG: a submodule may only import from strictly earlier layers,
# or from `HomotopyContinuation` Core if it sits above Core).
const SUBMODULE_SPECS = [
    # (name, entry_file, owned_prefixes, layer_rank)
    ("ModelKit", "ModelKit.jl", ["model_kit/", "ModelKit.jl"], 0),
    ("LA", "LA.jl", ["la/", "LA.jl"], 1),
    ("Printing", "printing.jl", ["printing.jl"], 2),
    ("Progress", "progress.jl", ["progress.jl"], 3),
    ("Checkpoints", "checkpoints.jl", ["checkpoints.jl"], 4),
    ("Certification", "Certification.jl", ["certification/", "Certification.jl"], 5),
    ("HomotopyContinuation", "HomotopyContinuation.jl", ["core/", "HomotopyContinuation.jl", "precompile.jl"], 6),
    ("Slices", "slices.jl", ["slices.jl"], 7),
    ("PolyhedralHomotopy", "PolyhedralHomotopy.jl", ["polyhedral/", "PolyhedralHomotopy.jl"], 8),
    ("CertifiedPathTracking", "CertifiedPathTracking.jl", ["certified_path_tracking/", "CertifiedPathTracking.jl"], 9),
    ("Monodromy", "Monodromy.jl", ["monodromy/", "Monodromy.jl"], 10),
    ("NumericalAlgebraicGeometry", "NumericalAlgebraicGeometry.jl", ["numerical_algebraic_geometry/", "NumericalAlgebraicGeometry.jl"], 11),
]

function _active_submodules()
    [(name, file, prefixes, rank) for (name, file, prefixes, rank) in SUBMODULE_SPECS
        if isfile(joinpath(SRC_DIR, file))]
end

function _parse_relative_imports_with_lines(path::String)
    lines = readlines(path)
    out = Tuple{String,String,Vector{String},UnitRange{Int}}[]
    i = 1
    while i <= length(lines)
        m = match(r"^\s*(using|import)\s+(\.+[A-Za-z0-9_]+)\s*:\s*(.*)", lines[i])
        if m !== nothing
            start_line = i
            kind = String(m.captures[1])
            target = lstrip(String(m.captures[2]), '.')
            body = first(split(String(m.captures[3]), '#'; limit = 2))
            while i < length(lines) && occursin(r"^\s+", lines[i + 1]) &&
                    !occursin(r"^\s*(using|import|include|export|end|module|Base\.|const|function|struct)\b", lines[i + 1])
                i += 1
                body *= " " * first(split(lines[i], '#'; limit = 2))
            end
            names = String[strip(n) for n in split(body, ',') if !isempty(strip(n))]
            push!(out, (kind, target, names, start_line:i))
        end
        i += 1
    end
    out
end

function _parse_relative_imports(path::String)
    [(kind, target, names) for (kind, target, names, _) in _parse_relative_imports_with_lines(path)]
end

function _owner_module(relpath_src::String, active)
    for (name, _, prefixes, _) in active
        for p in prefixes
            if endswith(p, "/") ? startswith(relpath_src, p) : relpath_src == p
                return name
            end
        end
    end
    error("Unowned source file in src/: $relpath_src")
end

function _all_jl_files(dir::String)
    files = String[]
    isdir(dir) || return files
    for (root, _, names) in walkdir(dir)
        for n in names
            endswith(n, ".jl") && push!(files, joinpath(root, n))
        end
    end
    sort!(files)
end

@testset "Submodule Boundary Enforcement" begin
    active = _active_submodules()
    rank_of = Dict(name => rank for (name, _, _, rank) in active)
    mod_names = Set(name for (name, _, _, _) in active)

    @testset "1. Zero underscore-prefixed cross-submodule imports" begin
        violations = String[]
        for (name, file, _, _) in active
            path = joinpath(SRC_DIR, file)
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
        pat = Regex("\\b(" * join(sort!(collect(mod_names)), "|") * ")\\.(_[A-Za-z0-9_!]+)")
        violations = String[]
        for f in _all_jl_files(SRC_DIR)
            rel = replace(relpath(f, SRC_DIR), '\\' => '/')
            owner = _owner_module(rel, active)
            for (lineno, line) in enumerate(eachline(f))
                code = first(split(line, '#'; limit = 2))
                for m in eachmatch(pat, code)
                    target = String(m.captures[1])
                    sym = String(m.captures[2])
                    target == owner && continue
                    push!(violations, "src/$rel:$lineno: $target.$sym (owner=$owner)")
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
        for (name, file, _, my_rank) in active
            name == "HomotopyContinuation" && continue
            path = joinpath(SRC_DIR, file)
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
        for internal_mod in (HomotopyContinuation.LA, HomotopyContinuation.Printing, HomotopyContinuation.Slices)
            exps = filter(s -> s !== nameof(internal_mod), names(internal_mod))
            @test isempty(exps)
        end
    end

    @testset "5. Zero unused explicit cross-submodule imports" begin
        all_src = _all_jl_files(SRC_DIR)
        violations = String[]
        for (name, file, _, _) in active
            name == "HomotopyContinuation" && continue
            entry_path = joinpath(SRC_DIR, file)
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
            for f in all_src
                f == entry_path && continue
                rel = replace(relpath(f, SRC_DIR), '\\' => '/')
                _owner_module(rel, active) == name || continue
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
end

end # module SubmoduleBoundariesTests
