# Shared Aqua helper for root and subpackage `aqua.jl` scripts.
#
# MultiFloats defines `(::Type{T})(x::MultiFloat{T, N}) where {T, N}` with an
# unconstrained `T`, which collides with every 1-argument constructor in every
# dependent package. We run `Aqua.test_all` with `ambiguities = false` and check
# `Test.detect_ambiguities` directly while filtering only that single
# MultiFloats constructor method.

using Test: @test, @testset, detect_ambiguities
using Aqua: Aqua
using MultiFloats: MultiFloats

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

function run_aqua_suite(mod::Module; piracies = true)
    @testset "Aqua.jl ($(nameof(mod)))" begin
        Aqua.test_all(mod; ambiguities = false, piracies = piracies)
        @testset "Method ambiguities" begin
            ambs = filter(detect_ambiguities(mod, Base, Core; recursive = true)) do (m1, m2)
                (_in_module(m1, mod) || _in_module(m2, mod)) &&
                    !_is_multifloats_ctor_ambiguity(m1, m2)
            end
            if !isempty(ambs)
                for (m1, m2) in ambs
                    println("  Ambiguity:\n    $m1\n    $m2")
                end
            end
            @test isempty(ambs)
        end
    end
    return nothing
end
