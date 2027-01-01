include("reference.jl")

# A distance is useful for detecting loss of accuracy. It cannot prove identity.
distance(x, y) = norm(x - y, Inf) / max(1.0, norm(x, Inf), norm(y, Inf))
const REPORT_TOL = 1.0e-8

function point_box(ws, x, p)
    all(isfinite, x) || return nothing
    ok, b, _, _ = HC.CertifiedPathTracking._certify_point_box!(ws, 0, x, p)
    if ok && maximum(b.radius) <= 1.0e-11 * max(1.0, norm(b.center, Inf))
        return b
    end
    # In a poorly conditioned system, a valid enclosure can be much wider
    # than the requested accuracy. Refine before measuring any displacement.
    seed = [HC.CertifiedPathTracking.Acb(z; prec = 256) for z in x]
    ok, b, _, _ = HC.CertifiedPathTracking._certify_point_box!(ws, 0, seed, p; start_precision = 256)
    return ok ? b : nothing
end

function classify(gold, point, x)
    isnothing(point) && return :unproven
    # Point certification can do Newton iterations. Do not silently reward a
    # poor approximation just because these iterations found a nearby root.
    distance(x, point.center) <= REPORT_TOL || return :inaccurate
    HC.CertifiedPathTracking._same_checkpoint_root(gold, point) && return :match
    HC.CertifiedPathTracking.boxes_disjoint(gold, point) && return :wrong_root
    return :unresolved
end

function validate_reference(ws, d, ids, ref)
    ref.key == signature(d, ids) && ref.ids == ids && length(ids) == length(ref.paths) ||
        error("Reference does not describe the same inputs for $(d.name)")
    anchors = CertifiedBox[]
    ends = CertifiedBox[]
    certified = Dict{Int, CertifiedBox}()
    for (i, path) in zip(ids, ref.paths)
        if !path.certified
            isnothing(d.target) || error("Missing reference for $(d.name) start $i")
            continue
        end
        path.return_code == :certified && path.start_box.chart == path.end_box.chart == 0 ||
            error("Invalid path certificate")
        start = point_box(ws, d.start[i], d.p₀)
        goal = isnothing(d.target) ? path.end_box.center : d.target[i]
        endpoint = point_box(ws, goal, d.p₁)
        # A certified box center need not be an accurate point approximation.
        # Check identity of the refined enclosure, not displacement of its center.
        for (box, expected, prior) in (
                (start, path.start_box, anchors),
                (endpoint, path.end_box, ends),
            )
            !isnothing(box) && HC.CertifiedPathTracking._same_checkpoint_root(expected, box) ||
                error("Could not confirm $(d.name) start $i at a reference endpoint")
            all(b -> HC.CertifiedPathTracking.boxes_disjoint(b, box), prior) ||
                error("Could not separate $(d.name) start $i from earlier roots")
            push!(prior, box)
        end
        distance(start.center, d.start[i]) <= REPORT_TOL || error("Inaccurate start $i")
        if !isnothing(d.target)
            distance(endpoint.center, goal) <= 1.0e-12 || error("Analytic root differs at $i")
        end
        certified[i] = endpoint
    end
    return certified
end

function variants(d, workers)
    opts = HC.HCCore._regular_tracking_options(HC.HCCore.first_pass_options(:default))
    h = opts.initial_step
    ids = collect(eachindex(d.start))
    trial(tag; step = h, order = ids, nw = workers, boundary = 0.1) =
        (; tag, order, nw, boundary, options = HC.HCCore.with_options(opts; initial_step = step))
    runs = [
        trial(:base), trial(:prev; step = prevfloat(h)), trial(:next; step = nextfloat(h)),
        trial(:smaller; step = 0.99h), trial(:larger; step = 1.01h),
        trial(:boundary; boundary = nextfloat(0.1)), trial(:reordered; order = reverse(ids)),
    ]
    workers > 1 && push!(runs, trial(:one_worker; nw = 1))
    if !isnothing(d.target)
        for n in (1, 7, 8, 9, 15, 16)
            n < length(ids) && push!(runs, trial(Symbol("first", n); order = ids[1:n]))
        end
        if d.name == "cubic_turn"
            h₀ = 0.04967359808426127
            push!(runs, trial(:left; step = h₀), trial(:right; step = nextfloat(h₀)))
        end
    end
    return runs
end

function run_trial(d, v)
    Random.seed!(0x6831)
    H = ParameterHomotopy(InterpretedSystem(d.F), d.p₀, d.p₁; path = :linear)
    # No automatic route changes. Keep the same ordered set for all step tests.
    endgame = EndgameOptions(:isolated; boundary = v.boundary, max_qd_detours = 0)
    R = solve(
        H, d.start[v.order]; workers = v.nw, options = v.options, endgame,
        normalize = Inf, detours = :none, tearing = :none, show_progress = false,
        verify = :all, certify = isnothing(d.target) ? :none : :full
    )
    R.normalized == :none && !R.stopped || error("Route changed or solve stopped")
    sort([r.start for r in R.records]) == collect(eachindex(v.order)) ||
        error("Missing or repeated start")
    return R
end

work(r) = (;
    accepted = sum(a.accepted_steps for a in r.attempts; init = 0),
    rejected = sum(a.rejected_steps for a in r.attempts; init = 0),
    cost = sum(a.cost_units for a in r.attempts; init = 0),
    end_steps = isnothing(r.endgame) ? 0 : r.endgame.steps, stage = r.stage,
)
row(io, fields...) = println(io, join(fields, '\t'))

function compare_case(summary, details, d, ref, trials)
    ws = HC.CertifiedPathTracking.CertifiedTrackerWorkspace(HC.CertifiedPathTracking._prepare_certified_problem(d.F))
    verified = validate_reference(ws, d, ref.ids, ref)
    proof = Dict(zip(ref.ids, ref.paths))
    base = Dict{Int, PathResult}()
    for v in trials
        R = run_trial(d, v)
        complete = is_complete(R)
        distinct = isnothing(R.certification) ? -1 : ndistinct_certified(R.certification)
        changed = moved = different_work = 0
        counts = Dict{Symbol, Int}()
        for r in R.records
            i = v.order[r.start]
            v.tag == :base && (base[i] = r)
            orig = base[i]
            w = work(r)
            diff = r.status != orig.status
            both = is_success(r) && is_success(orig)
            drift = both ? distance(r.x, orig.x) : NaN
            flag = both && !(drift <= REPORT_TOL)
            changed += diff
            moved += flag
            different_work += w != work(orig)
            haskey(proof, i) || diff || flag || continue
            path = get(proof, i, nothing)
            covered = !isnothing(path) && path.certified
            verdict = if !covered
                :no_reference
            elseif !is_success(r)
                :lost_regular
            else
                classify(verified[i], point_box(ws, r.x, d.p₁), r.x)
            end
            counts[verdict] = get(counts, verdict, 0) + 1
            err = covered && is_success(r) ? distance(r.x, verified[i].center) : NaN
            row(
                details, d.name, v.tag, i, isnothing(path) ? :unsampled : path.return_code,
                verdict, r.status, r.reverse, err, drift, diff, values(w)..., orig.status
            )
        end
        row(
            summary, d.name, v.tag, v.nw, v.options.initial_step, v.boundary, length(R.records),
            nregular(R), complete, distinct, changed, moved, different_work,
            (
                get(counts, k, 0) for k in (
                        :match, :wrong_root, :lost_regular, :inaccurate,
                        :unproven, :unresolved, :no_reference,
                    )
            )..., ref.key
        )
        flush(summary)
        flush(details)
    end
    return
end

function compare(dir, out, inputs = nothing, limit = 64; repeat_only = false)
    mkpath(out)
    return open(joinpath(out, "systems.tsv"), "w") do summary
        open(joinpath(out, "paths.tsv"), "w") do details
            row(
                summary, :system, :trial, :workers, :initial_step, :boundary, :starts, :regular,
                :complete, :distinct_certified, :changed_status, :moved, :work_changed, :matched,
                :wrong_root, :lost_regular, :inaccurate, :unproven, :unresolved, :no_reference, :input_id
            )
            row(
                details, :system, :trial, :start, :reference, :verdict, :status, :reverse,
                :distance_to_reference, :distance_to_base, :status_changed, :accepted, :rejected,
                :cost, :end_steps, :stage, :base_status
            )
            eachcase(inputs, limit) do d, ids
                ref = deserialize(joinpath(dir, d.name * ".jls"))
                ids == ref.ids || error("Different sample for $(d.name)")
                trials = variants(d, Threads.nthreads())
                if repeat_only
                    base = first(trials)
                    trials = [base, merge(base, (; tag = :repeat))]
                end
                compare_case(summary, details, d, ref, trials)
                println(d.name)
                flush(stdout)
            end
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    BLAS.set_num_threads(1)
    repeat_only = !isempty(ARGS) && first(ARGS) == "--repeat"
    repeat_only && popfirst!(ARGS)
    2 <= length(ARGS) <= 4 || error("compare.jl [--repeat] REFERENCE OUT [INPUTS [SAMPLE]]")
    compare(
        ARGS[1], ARGS[2], length(ARGS) >= 3 ? ARGS[3] : nothing,
        length(ARGS) == 4 ? parse(Int, ARGS[4]) : 64; repeat_only
    )
end
