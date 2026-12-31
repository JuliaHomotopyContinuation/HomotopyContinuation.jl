using HomotopyContinuation: set_scale!
# Find out whether a wrong assignment is already present at the endgame boundary.
include("compare.jl")

function localize(io, dir)
    row(
        io, :system, :trial, :start, :first_status, :first_accepted, :first_rejected, :first_match,
        :scalar_status, :scalar_match, :reverse, :final_match, :stage
    )
    for d in examples()
        d.name in ("flat", "cubic_turn", "pole_1.0e-22") || continue
        ws = HC.CertifiedPathTracking.CertifiedTrackerWorkspace(HC.CertifiedPathTracking._prepare_certified_problem(d.F))
        ref = deserialize(joinpath(dir, d.name * ".jls"))
        targets = validate_reference(ws, d, collect(eachindex(d.start)), ref)
        for v in variants(d, 1)
            v.tag in (:base, :left, :right, :first7, :boundary) || continue
            # Preserve the exact binary value of this boundary on the original line.
            r = v.boundary
            exact = Complex{Rational{BigInt}}
            mid = exact.(d.p₁) .+ Rational{BigInt}(r) .* (exact.(d.p₀) .- exact.(d.p₁))
            paths = certify_paths(d.F, d.start, d.p₀, mid; min_step = 1.0e-35)
            for (p, gold) in zip(paths, ref.paths)
                p.certified && HC.CertifiedPathTracking._same_checkpoint_root(p.start_box, gold.start_box) ||
                    error("Unproven boundary for $(d.name)")
            end
            R = run_trial(d, v)
            H = HC.HCCore.solver_homotopy(ParameterHomotopy(InterpretedSystem(d.F), d.p₀, d.p₁))
            T = Tracker(H, HC.HCCore._first_pass_boundary_options(v.options, true), true)
            set_scale!(T, d.start[v.order])
            for rec in R.records
                i = v.order[rec.start]
                first_try = first(rec.attempts)
                scalar = track(T, d.start[i]; to = r)
                function verdict(a)
                    is_success(a) || return :stopped
                    return classify(paths[i].end_box, point_box(ws, a.x, mid), a.x)
                end
                final = is_success(rec) ?
                    classify(targets[i], point_box(ws, rec.x, d.p₁), rec.x) : :stopped
                row(
                    io, d.name, v.tag, i, first_try.status, first_try.accepted_steps,
                    first_try.rejected_steps, verdict(first_try), scalar.status, verdict(scalar),
                    rec.reverse, final, rec.stage
                )
            end
        end
    end
    return
end

if abspath(PROGRAM_FILE) == @__FILE__
    BLAS.set_num_threads(1)
    localize(stdout, only(ARGS))
end
