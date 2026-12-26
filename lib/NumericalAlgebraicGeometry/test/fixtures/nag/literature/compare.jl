include("systems.jl")
using .Literature: cases, system, probe
using HomotopyContinuationCore, CertifiedPathTracking, MonodromyHomotopy, NumericalAlgebraicGeometry

# Require a small residual in the original rows, including any denominators.
# Scale each row separately by a bound on the magnitude of its terms.
function residual_ok(problem, point)
    (; data, evaluate_rows) = problem
    x = Complex{BigFloat}.(point)
    env = Dict(zip(Symbol.(data["variables"]), x))
    for s in get(data, "exclude_zeros", String[])
        abs(Literature.polynomial(Meta.parse(s), env, BigFloat)) > 1.0e-8 || return false
    end
    scale = abs.(evaluate_rows(x; bound = true))
    return all(isfinite, x) && all(isfinite, scale) &&
        all(abs.(evaluate_rows(x)) .<= 1.0e-8 .* max.(1, scale))
end

function check_decomposition(problem, D)
    profile = sort([[dim(W), degree(W)] for W in components(D)])
    checked = all(witness_supersets(D)) do W
        C = certification(W)
        !isnothing(C) && ndistinct_certified(C) == degree(W) && distinctness_proven(C) &&
            all(x -> residual_ok(problem, x), W.points)
    end
    trace = all(W -> W.trace_status in (:heuristic_complete, :not_applicable), components(D))
    return (; profile, checked, trace, status = diagnose(D).status, D.reports)
end

function trial(problem; method = :slices, seed = 17, max_paths = 1024)
    (; F, data) = problem
    opts = (; seed, workers = 1, max_paths, progress = false, certify_overdetermined = true)
    if get(data, "exclude_zeros", []) == ["y - 1"]
        # Clear the denominator only for tracking. Check every returned
        # witness against both the open set and the original rational row.
        x, y, z = variables(F)
        F = System([x^2 + y^2 - z, x + (y - 1) * (y + z - 1)], [x, y, z])
    end
    if haskey(data, "multidegrees")
        # These are numbers of points per slice type, not Segre degrees.
        groups = [HomotopyContinuationCore.ModelKit.Variable.(Symbol.(g)) for g in data["variable_groups"]]
        types = [row[1:(end - 1)] for row in data["multidegrees"]]
        R = projective_witness_sets(F, types; groups, opts...)
        profile = [[r.counts..., r.degree] for r in R]
        checked = all(r -> all(x -> residual_ok(problem, x), r.points), R)
        reports = [s for r in R for s in r.reports]
        status = any(s -> s.coverage === :partial, reports) ? :partial :
            any(s -> haskey(s, :retry) || !isempty(get(s, :decisions, [])), reports) ? :recovered : :ok
        return (; profile, checked, trace = missing, status, reports)
    end
    if get(data, "space", "") == "projective"
        D = projective_nid(F; method, opts...).decomposition
    else
        # The reference dimensions are affine.
        D = nid(F; method, projective = false, opts...)
    end
    return check_decomposition(problem, D)
end

# One row per system that required investigation. A new square system
# can have a different path count. Keep the two sets of counts separate.
function recovery_row(io, name, result)
    slices = filter(r -> r.stage === :slice, result.reports)
    any(r -> haskey(r, :retry) || haskey(r, :decisions) || r.coverage === :partial, slices) || return
    initial = [
        s for r in slices for s in (
                haskey(r, :retry) ? r.retry.first.statuses :
                get(r, :raw_statuses, r.statuses)
            )
    ]
    final = [s for r in slices for s in r.statuses]
    retries = [
        string(r.retry.action, r.retry.accepted ? "" : " (rejected)")
            for r in slices if haskey(r, :retry)
    ]
    mult = sort(
        [
            t.multiplicity for r in slices for t in get(r, :decisions, [])
                if haskey(t, :multiplicity)
        ]
    )
    tally(xs) = isempty(xs) ? "-" : join((string(s, "=", count(==(s), xs)) for s in sort(unique(xs))), ",")
    fields = (
        name, tally(filter(!NumericalAlgebraicGeometry._resolved_path, initial)), tally(retries),
        count(==(:higher_dimensional), final), count(==(:deflated), final),
        tally(mult), tally(filter(!NumericalAlgebraicGeometry._resolved_path, final)), result.status,
    )
    println(io, join(fields, '\t'))
    return flush(io)
end

function compare(io, name; max_paths = 1024, seed = 17, method = :slices, recovery = nothing)
    problem = system(name)
    (; F, data) = problem
    err = maximum((17, 29, 43)) do s
        r = probe(problem, s)
        max(maximum(r.values), maximum(r.derivatives))
    end
    @assert err < 1.0e-9
    expected = haskey(data, "profile") ? data["profile"] : data["multidegrees"]
    fmt(rows) = join((join(r, ",") for r in rows), "|")
    fields = (name, data["paper"], size(F)..., round(err; sigdigits = 3), fmt(expected))
    if !haskey(data, "exclude_zeros") && prod(big.(sort(degrees(F), rev = true)[1:min(size(F)...)])) > max_paths
        result = ("budget", "-", "-", "-", "-")
    else
        result = try
            r = trial(problem; max_paths, seed, method)
            isnothing(recovery) || recovery_row(recovery, name, r)
            (r.status, fmt(r.profile), r.checked, r.trace, r.profile == expected)
        catch e
            e isa InterruptException && rethrow()
            @warn "Decomposition failed" name exception = (e, catch_backtrace())
            ("error", string(nameof(typeof(e))), "-", "-", "-")
        end
    end
    println(io, join((fields..., result...), '\t'))
    return flush(io)
end

function survey(io, names = sort(collect(keys(cases))); kwargs...)
    println(io, "case\tpaper\trows\tvariables\tprobe_error\texpected\tstatus\tobserved\tpoints\ttrace\tmatch")
    for name in names
        compare(io, name; kwargs...)
    end
    return
end
