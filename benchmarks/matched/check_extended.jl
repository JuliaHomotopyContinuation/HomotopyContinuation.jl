# Check ordered results outside the timed processes. No certification is implied.
include("large_inputs.jl")
BLAS.set_num_threads(1)

function checked_read(path, hash)
    @assert bytes2hex(open(sha256, path)) == hash
    deserialize(path)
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
            numerical += !(err <= 1e-8)
            worst = max(worst, err)
        end
    end
    (; status, compared, numerical, worst)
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
    worst
end

function check(dir, inputs)
    lines = readlines(joinpath(dir, "solve.tsv"))
    labels = Tuple(Symbol.(split(first(lines), '\t')))
    rows = [NamedTuple{labels}(Tuple(split(line, '\t'))) for line in lines[2:end]]
    filter!(r -> r.accepted == "1", rows)
    @assert length(unique(r.system for r in rows)) == 40 + length(LARGE_CASES)
    println("system\tpair\tpaths\tstatus_changes\tfinite_pairs\tcoordinate_changes\tmax_error\tstart_residual\ttarget_residual")
    for name in unique(r.system for r in rows)
        rs = filter(r -> r.system == name, rows)
        hash = only(unique(r.input_sha256 for r in rs))
        endpoints = Dict{String,Any}()
        for arm in ["main1", "main8", "pr1", "pr8"]
            trials = filter(r -> r.version * r.threads == arm, rs)
            h = only(unique(r.endpoint_sha256 for r in trials))
            endpoints[arm] = checked_read(joinpath(dir, arm, name * "_" * h * ".jls"), h)
            @assert length(endpoints[arm]) == parse(Int, first(trials).paths)
        end
        start = ""
        target = ""
        if name in LARGE_CASES
            d = checked_read(joinpath(inputs, name * ".jls"), hash)
            @assert length(d.start) == length(endpoints["main1"])
            F = InterpretedSystem(large_problem(name).F)
            start = max_residual(F, d.start, d.p₀)
            target = maximum(max_residual(F, (z.x for z in es if z.status in (:success, :singular)), d.p₁)
                             for es in values(endpoints))
            @assert isfinite(start) && isfinite(target)
        end
        for (a, b) in [("main1", "pr1"), ("main8", "pr8"), ("main1", "main8"), ("pr1", "pr8")]
            diff = differences(endpoints[a], endpoints[b])
            println(join((name, a * "-" * b, length(endpoints[a]), diff..., start, target), '\t'))
        end
    end
end
check(ARGS...)
