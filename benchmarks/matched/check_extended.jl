# Check ordered results and certify the regular roots of the new Tier C cases.
include("large_inputs.jl")
include("../harness/load_system.jl")
BLAS.set_num_threads(1)

function checked_read(path, hash)
    @assert bytes2hex(open(sha256, path)) == hash
    return deserialize(path)
end

function differences(a, b)
    @assert length(a) == length(b)
    status = numerical = compared = 0
    worst = 0.0
    for (x, y) in zip(a, b)
        if x.status != y.status
            status += 1
        elseif x.status in (:success, :singular)
            compared += 1
            err = norm(x.x - y.x, Inf) / max(1, norm(x.x, Inf), norm(y.x, Inf))
            numerical += !(err <= 1.0e-8)
            worst = max(worst, err)
        end
    end
    return (; status, compared, numerical, worst)
end

function max_residual(F, xs, p)
    u = zeros(ComplexF64, size(F, 1))
    J = zeros(ComplexF64, size(F))
    worst = 0.0
    for x in xs
        ModelKit.evaluate_and_jacobian!(u, J, F, x, p)
        scale = max(1, opnorm(J, Inf) * max(1, norm(x, Inf)))
        worst = max(worst, norm(u, Inf) / scale)
    end
    return worst
end

function read_table(path)
    lines = readlines(path)
    labels = Tuple(Symbol.(split(first(lines), '\t')))
    return [NamedTuple{labels}(Tuple(split(line, '\t'))) for line in lines[2:end]]
end

function check_endgame(name, endpoints, expected)
    path = "tier_c/$name.toml"
    F = build_system(load_system(path), Variable, System)
    p = instance_parameters(path)
    counts = parse.(Int, (expected.regular, expected.singular, expected.infinity))
    for arm in ("pr1", "pr8")
        es = endpoints[arm]
        actual = map(s -> count(x -> x.status === s, es), (:success, :singular, :at_infinity))
        actual == counts && sum(actual) == length(es) ||
            error("$arm $name expected $counts, got $actual on $(length(es)) paths")
        xs = [x.x for x in es if x.status === :success]
        isempty(xs) && continue
        n = ndistinct_certified(certify(F, xs, p; level = :full))
        n == length(xs) || error("$arm $name certified $n of $(length(xs)) regular endpoints")
    end
    return
end

function check(dir, inputs)
    rows = read_table(joinpath(dir, "solve.tsv"))
    filter!(r -> r.accepted == "1", rows)
    legacy = Set(r.system for r in read_table(joinpath(@__DIR__, "../log/extended_84c614a8.tsv")))
    expected = Dict(r.system => r for r in read_table(joinpath(@__DIR__, "endgame_cases.tsv")))
    names(acsv) = Set("$(r.system)__v$i" for r in values(expected) if (r.suite == "acsv") == acsv for i in 0:2)
    routine = names(false)
    @assert Set(r.system for r in rows) in (legacy, routine, union(legacy, routine), names(true))
    println("system\tpair\tpaths\tstatus_changes\tfinite_pairs\tcoordinate_changes\tmax_error\tstart_residual\ttarget_residual")
    for name in unique(r.system for r in rows)
        rs = filter(r -> r.system == name, rows)
        hash = only(unique(r.input_sha256 for r in rs))
        endpoints = Dict{String, Any}()
        for arm in ["main1", "main8", "pr1", "pr8"]
            trials = filter(r -> r.version * r.threads == arm, rs)
            h = only(unique(r.endpoint_sha256 for r in trials))
            endpoints[arm] = checked_read(joinpath(dir, arm, name * "_" * h * ".jls"), h)
            @assert length(endpoints[arm]) == parse(Int, first(trials).paths)
        end
        start = ""
        target = ""
        if occursin("__", name)
            system = first(split(name, "__"))
            check_endgame(system, endpoints, expected[system])
        elseif name in LARGE_CASES
            d = checked_read(joinpath(inputs, name * ".jls"), hash)
            @assert length(d.start) == length(endpoints["main1"])
            F = InterpretedSystem(large_problem(name).F)
            start = max_residual(F, d.start, d.p₀)
            target = maximum(
                max_residual(F, (z.x for z in es if z.status in (:success, :singular)), d.p₁)
                    for es in values(endpoints)
            )
            @assert isfinite(start) && isfinite(target)
        end
        for (a, b) in [("main1", "pr1"), ("main8", "pr8"), ("main1", "main8"), ("pr1", "pr8")]
            diff = differences(endpoints[a], endpoints[b])
            println(join((name, a * "-" * b, length(endpoints[a]), diff..., start, target), '\t'))
        end
    end
    return
end
if abspath(PROGRAM_FILE) == @__FILE__
    check(ARGS...)
end
