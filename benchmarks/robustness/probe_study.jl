# Research only. Run as a script in a new Julia process. The method changes
# below affect this process only. They are for PR 764 at f68163e6.
(abspath(PROGRAM_FILE) == @__FILE__) || error("Run probe_study.jl as a separate process")
using HomotopyContinuation
isempty(ARGS) && error("Select a study mode. See README.md.")
mode = Symbol(popfirst!(ARGS))
mode in (:none, :global, :coordinate, :uniform, :power, :growth, :conjugate) ||
    error("Unknown study mode $mode")
println(stderr, "Experimental tracker on PR 764: ", mode)
@eval HomotopyContinuation begin
    const PROBE_STUDY = $(QuoteNode(mode))
    const UNIFORM_PROBE = PROBE_STUDY in (:uniform, :power, :growth, :conjugate)

    # Disable determinant decisions in the scalar and packed drivers.
    @inline _use_det(r::RegularPathOptions) = false
    @inline _check_probe(r::RegularPathOptions, st) = r.triggered_probe
    function _active_rules(H, opts)
        opts.trust_region && _pade_predictor(opts) && opts.β_τ > 0 &&
            size(H, 1) >= size(H, 2) >= 1 || return _REGULAR_OFF
        !UNIFORM_PROBE && opts.β_τ > 0.8 && return _REGULAR_OFF
        o = opts.β_τ > 0.8 ? _safety_only(opts.regular) : opts.regular
        enabled = PROBE_STUDY !== :none && o.triggered_probe && _can_probe(H)
        return with_options(
            o; first_probe = enabled, triggered_probe = enabled,
            newton_det_guard = false, det_slope = false
        )
    end

    # Compute the radius at commit. A rejected trial can overwrite f.trial.
    # No determinant history is active. Its last_h slot is available for
    # the radius and survives copies at the scalar and SIMD boundary.
    @inline function _commit_history!(st, h, rules)
        rules.triggered_probe || return
        f = _fixed_probe(st)
        f === nothing && return
        p = st.history
        if PROBE_STUDY in (:growth, :conjugate)
            ratio = 1.0
            for i in eachindex(p.signature)
                floor2 = abs2(_probe_dir(i))
                ratio = max(ratio, (floor2 + abs2(f.trial[i])) / (floor2 + abs2(p.signature[i])))
            end
            p.last_h = ratio > 1 ? h / (sqrt(ratio) - 1) : Inf
        end
        p.signature, f.trial = f.trial, p.signature
        return nothing
    end

    # For a fixed diagonal scale D and direction v, getz is the difference
    # of the two Newton solves at x + Dv and x, with the same Jacobian.
    function _probe_test!(st, w, is_init, getz)
        f = _fixed_probe(st)
        f === nothing && return false
        a = st.history.signature
        is_init && resize!(a, length(w))
        cross = prev = curr = 0.0
        flip = false
        for i in eachindex(w)
            b = getz(i) / f.scale[i] - _probe_dir(i)
            if is_init
                a[i] = b
            else
                f.trial[i] = b
                dot = real(conj(a[i]) * b)
                cross += dot
                prev += abs2(a[i])
                curr += abs2(b)
                flip |= dot < 0 && min(abs2(a[i]), abs2(b)) > eps(Float64)
            end
        end
        is_init && return false
        return PROBE_STUDY === :global ? cross < 0 && min(prev, curr) > eps(Float64) : flip
    end
end

if HomotopyContinuation.UNIFORM_PROBE
    @eval HomotopyContinuation _can_probe(H::ParameterHomotopy) =
        batch_eval_system(H.F) isa ModelKit.InterpretedSystem
end
if mode == :conjugate
    # Conjugation changes relative phases. A global sign change would
    # leave every homogeneous quadratic remainder unchanged.
    @eval HomotopyContinuation @inline _probe_dir(i) = 0.125 * cis(-2.4 * i)
end

if mode in (:power, :growth, :conjugate)
    @eval HomotopyContinuation begin
        # If a response L grows like 1/d, then L_now/L_prev = 1 + h_prev/d.
        function probe_growth_radius(st)
            p = st.history
            return (p === nothing || p.last_h <= 0) ? Inf : p.last_h
        end

        # Use the original proposal and precision rules. Change only the
        # distance cap so the trial goes through both real tracker drivers.
        @inline function _step_plan(X, w, st, τ, opts, rules, at_target, rung)
            step = opts.trust_region ? min(st.Δt, st.β_eff * τ) : st.Δt
            q = z = zero(ComplexF64)
            has_q = false
            τ_fwd = τ
            if _use_fit(rules)
                fitted, q_fit, use_fit, τ_fwd, ρ, z = _regular_step_fast(X, w, st, τ, rules)
                if rung == F64 && !st.start_clock
                    step, q, has_q = fitted, q_fit, use_fit
                elseif rules.forward_small_radius && τ_fwd < τ
                    step = min(step, st.β_eff * τ_fwd)
                end
                cap = max(0.9 * ρ, τ / 3)
                if PROBE_STUDY === :power
                    m = _regular_moments_scaled(X, w)[2]
                    if real(z) > 0 && real(conj(z) * m) > 0
                        cap = 0.9 / abs(z)
                    end
                elseif rules.triggered_probe
                    cap = min(cap, 0.9 * probe_growth_radius(st))
                end
                step = min(step, cap)
            end
            τ_res = rules.forward_small_radius ? τ_fwd : τ
            promote = rules.adaptive_residual && rung == F64 && _guarded_residual(τ_res, opts, X, w)
            if rules.forward_small_radius && !_singular_target(z, st.r, at_target)
                step = _guarded_limit_fwd(step, τ_fwd, opts.newton_tol)
            end
            return step, q, has_q, τ_fwd, promote
        end
    end
end

if !isempty(ARGS) && ARGS[1] == "--certified"
    length(ARGS) == 3 || error("Expected --certified REFERENCE OUT")
    include("compare.jl")
    BLAS.set_num_threads(1)
    compare(ARGS[2], ARGS[3])
elseif !isempty(ARGS) && ARGS[1] == "--direct"
    length(ARGS) == 4 || error("Expected --direct REFERENCE INPUTS SAMPLE")
    include("track.jl")
    BLAS.set_num_threads(1)
    compare_tracking(stdout, ARGS[2], ARGS[3], parse(Int, ARGS[4]))
else
    include("framework.jl")
    main(ARGS) || exit(1)
end
