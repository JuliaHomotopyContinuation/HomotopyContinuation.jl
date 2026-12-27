# The parent runs only one timed solve at a time, across all processes.
include("large_inputs.jl")
include("../harness/tier_c_multistart.jl")

BLAS.set_num_threads(1)
const workers = Threads.nthreads(:default)
const store = mkpath(ARGS[3])
@assert BLAS.get_num_threads() == 1
println(stderr, "Julia ", VERSION, " ", Sys.CPU_NAME, " ", workers, " threads ", pkgdir(HomotopyContinuation))
digest(x) = (io = IOBuffer(); serialize(io, x); bytes2hex(sha256(take!(io))))

function setup(name, large)
    Random.seed!(0x6831)
    if occursin("__", name)
        system, version = split(name, "__")
        file = _tier_c_cache_path(system, ARGS[4])
        entry = load_tier_c_instance(system, Symbol(version); dir = ARGS[4])
        sys = load_system(entry.relpath)
        @assert entry.id == name && sys.name == system && entry.p1 == instance_parameters(entry.relpath)
        @assert Symbol.(entry.vars) == sys.vars && Symbol.(entry.params) == sys.params
        @assert length(entry.S0) == entry.generic_count
        d = (; system = entry.relpath, start = entry.S0, p₀ = entry.p0, p₁ = entry.p1)
        F = InterpretedSystem(build_system(sys, Variable, System))
    else
        file = joinpath(ARGS[large ? 2 : 1], name * ".jls")
        d = deserialize(file)
        if large
            @assert name == d.name && 10_000 <= length(d.start) <= 20_000
            @assert allunique(d.start) && d.p₀ != d.p₁
            prob = large_problem(name)
            @assert d.p₁ == prob.p1
            F = InterpretedSystem(prob.F)
        else
            F = InterpretedSystem(build_system(load_system(d.system), Variable, System))
        end
    end
    @assert all(x -> length(x) == size(F, 2) && all(isfinite, x), d.start)
    H = ParameterHomotopy(F, d.p₀, d.p₁)
    # Count the scalar instruction sequences before any path tracking.
    meta = (
        length(first(d.start)), length(d.p₀), length(F.cache.f64.eval.sequence.instructions),
        length(F.cache.f64.jac.sequence.instructions),
    )
    return H, d, bytes2hex(open(sha256, file)), digest((d.start, d.p₀, d.p₁)), meta
end

function measure(name, rep, large, H, d, hash, input_hash, meta)
    # Compilation in a measured call triggers another call from the parent.
    starts = large && rep == 0 ? d.start[1:256] : d.start
    GC.gc()
    Random.seed!(0x6831)
    t = @timed solve(H, starts; workers, certify = :none, show_progress = false)
    r = t.value
    @assert length(r.records) == length(starts)
    @assert all(i -> r.records[i].start == i, eachindex(starts))
    @assert digest((d.start, d.p₀, d.p₁)) == input_hash
    endpoints = [(; x.status, x = copy(x.x)) for x in r.records]
    h = digest(endpoints)
    file = joinpath(store, name * "_" * h * ".jls")
    if rep > 0 && !isfile(file)
        serialize(file, endpoints)
    end
    s = r.seconds
    steps(x) = isnothing(x.endgame) ? 0 : x.endgame.steps
    infinity_steps = sum((steps(x) for x in r.records if x.kind === :at_infinity); init = 0)
    println(
        join(
            (
                name, rep, t.time, t.bytes, t.gctime, t.compile_time,
                length(starts), nregular(r), nsingular(r), nfailed(r), sum(r.retracked; init = 0),
                get(s, :first, 0.0), get(s, :endgame, 0.0), get(s, :verify, 0.0), hash, h, meta...,
                input_hash, nat_infinity(r), nunconfirmed(r), sum(steps, r.records), infinity_steps,
                r.normalized,
            ), '\t'
        )
    )
    return flush(stdout)
end

function run_worker()
    println(
        "system\trep\ttime_s\tbytes\tgc_s\tcompile_s\tpaths\tregular\tsingular\tfailed\tretracked\t" *
            "first_s\tendgame_s\tverify_s\tinput_sha256\tendpoint_sha256\tvariables\tparameters\t" *
            "eval_ops\tjac_ops\tordered_sha256\tinfinity\tunconfirmed\tendgame_steps\tinfinity_steps\tnormalized"
    )
    flush(stdout)
    previous = nothing
    state = nothing
    for line in eachline(stdin)
        name, rep = split(line)
        large = name in LARGE_CASES
        if name != previous
            state = setup(name, large)
            previous = name
        end
        measure(name, parse(Int, rep), large, state...)
    end
    return
end
run_worker()
