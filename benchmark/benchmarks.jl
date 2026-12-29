# Benchmark suite entry point for BenchmarkTools.jl and local runs.

using BenchmarkTools: @benchmarkable, BenchmarkGroup
using Serialization: serialize

include(joinpath(@__DIR__, "suite.jl"))

const SUITE = BenchmarkGroup()

function register_suite!(suite::BenchmarkGroup; threaded::Bool = false, frozen_path::String = "")
    for c in build_suite(; threaded, frozen_path)
        g = haskey(suite, c.group) ? suite[c.group] : (suite[c.group] = BenchmarkGroup())
        fn = c.fn
        g[c.name] = @benchmarkable ($fn)()
    end
    return suite
end

let tmp_frozen = tempname() * ".jls"
    try
        serialize(tmp_frozen, generate_frozen_inputs())
        register_suite!(SUITE; threaded = false, frozen_path = tmp_frozen)
        if Threads.nthreads() > 1
            register_suite!(SUITE; threaded = true, frozen_path = tmp_frozen)
        end
    finally
        isfile(tmp_frozen) && rm(tmp_frozen; force = true)
    end
end
