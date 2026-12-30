using Test: @test, @testset, detect_ambiguities, detect_unbound_args
using Aqua: Aqua
using MultiFloats: MultiFloats
using HomotopyContinuation: HomotopyContinuation
using SemialgebraicSets: SemialgebraicSets

# MultiFloats defines `(::Type{T})(x::MultiFloat{T, N}) where {T, N}` with an
# unconstrained `T`, which collides with every 1-argument constructor in every
# dependent package. Filter only that single upstream constructor method.
function _is_multifloats_ctor_ambiguity(m1::Method, m2::Method)::Bool
    mf_name = Base.unwrap_unionall(MultiFloats.MultiFloat).name
    for m in (m1, m2)
        m.module === MultiFloats || continue
        sig = Base.unwrap_unionall(m.sig)
        sig isa DataType && length(sig.parameters) == 2 &&
            sig.parameters[1] isa DataType &&
            sig.parameters[1].name === Type.body.name &&
            sig.parameters[1].parameters[1] isa TypeVar &&
            sig.parameters[2] isa DataType &&
            sig.parameters[2].name === mf_name &&
            return true
    end
    return false
end

function _in_module(m::Method, root::Module)::Bool
    cur = m.module
    while true
        cur === root && return true
        p = parentmodule(cur)
        p === cur && return false
        cur = p
    end
    return
end

function _all_submodules(root::Module)
    mods = Module[root]
    seen = Set{Module}(mods)
    i = 1
    while i <= length(mods)
        m = mods[i]
        i += 1
        for name in names(m; all = true, imported = false)
            isdefined(m, name) || continue
            val = getfield(m, name)
            if val isa Module && parentmodule(val) === m && !(val in seen)
                push!(seen, val)
                push!(mods, val)
            end
        end
    end
    return mods
end

@testset "Aqua.jl (HomotopyContinuation)" begin
    # Ambiguities and piracies are checked explicitly below:
    # - ambiguities: filter only MultiFloats' unconstrained constructor method.
    # - piracies: Aqua.Piracy.hunt only checks `method.module === mod`, so walk
    #   all submodules explicitly so internal modules are not skipped.
    Aqua.test_all(HomotopyContinuation; ambiguities = false, piracies = false)

    @testset "Method ambiguities" begin
        ambs = filter(detect_ambiguities(HomotopyContinuation, Base, Core; recursive = true)) do (m1, m2)
            (_in_module(m1, HomotopyContinuation) || _in_module(m2, HomotopyContinuation)) &&
                !_is_multifloats_ctor_ambiguity(m1, m2)
        end
        if !isempty(ambs)
            for (m1, m2) in ambs
                println("  Ambiguity:\n    $m1\n    $m2")
            end
        end
        @test isempty(ambs)
    end

    @testset "Type piracies (recursive across submodules)" begin
        # `variables(:x, 1:3)` intentionally extends `MultivariatePolynomials.variables`
        # as part of the public symbolic variable-creation API.
        treat_as_own = [HomotopyContinuation.ModelKit.MP.variables]
        piracies = Method[]
        for sub in _all_submodules(HomotopyContinuation)
            append!(piracies, Aqua.Piracy.hunt(sub; treat_as_own))
        end
        if !isempty(piracies)
            for m in piracies
                println("  Piracy: $m @ $(m.file):$(m.line)")
            end
        end
        @test isempty(piracies)
    end

    @testset "Extension (HomotopyContinuationSemialgebraicSetsExt)" begin
        ext = Base.get_extension(HomotopyContinuation, :HomotopyContinuationSemialgebraicSetsExt)
        @test ext isa Module
        @test isempty(detect_unbound_args(ext; recursive = true))
        # The extension legitimately implements these two parent-package hooks.
        ext_own = [
            HomotopyContinuation.ModelKit.System,
            HomotopyContinuation.HCCore.semialgebraic_solver,
        ]
        @test isempty(Aqua.Piracy.hunt(ext; treat_as_own = ext_own))
        ext_ambs = filter(detect_ambiguities(ext, HomotopyContinuation, SemialgebraicSets, Base, Core; recursive = true)) do (m1, m2)
            (_in_module(m1, ext) || _in_module(m2, ext)) &&
                !_is_multifloats_ctor_ambiguity(m1, m2)
        end
        @test isempty(ext_ambs)
    end
end
