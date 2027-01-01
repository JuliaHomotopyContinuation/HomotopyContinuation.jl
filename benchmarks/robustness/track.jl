using HomotopyContinuation: set_scale!
# A direct scalar control. Use the same start-set scale as the full solve.
include("compare.jl")

function compare_tracking(io, dir, inputs = nothing, limit = 64)
    row(io, :system, :start, :options, :verdict, :status, :accepted, :rejected, :cost, :input_id)
    return eachcase(inputs, limit) do d, ids
        ws = HC.CertifiedPathTracking.CertifiedTrackerWorkspace(HC.CertifiedPathTracking._prepare_certified_problem(d.F))
        ref = deserialize(joinpath(dir, d.name * ".jls"))
        targets = validate_reference(ws, d, ids, ref)
        firstpass = HC.HCCore._regular_tracking_options(HC.HCCore.first_pass_options(:default))
        for (tag, options) in ((:strict, TrackerOptions()), (:first_pass, firstpass))
            H = ParameterHomotopy(InterpretedSystem(d.F), d.p₀, d.p₁; path = :linear)
            T = Tracker(H; options)
            set_scale!(T, d.start)
            for i in ids
                haskey(targets, i) || continue
                r = track(T, d.start[i])
                verdict = is_success(r) ?
                    classify(targets[i], point_box(ws, r.x, d.p₁), r.x) : :lost_regular
                row(
                    io, d.name, i, tag, verdict, r.status, r.accepted_steps,
                    r.rejected_steps, r.cost_units, ref.key
                )
            end
        end
        flush(io)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    BLAS.set_num_threads(1)
    1 <= length(ARGS) <= 3 || error("track.jl REFERENCE [INPUTS [SAMPLE]]")
    compare_tracking(
        stdout, ARGS[1], length(ARGS) >= 2 ? ARGS[2] : nothing,
        length(ARGS) == 3 ? parse(Int, ARGS[3]) : 64
    )
end
