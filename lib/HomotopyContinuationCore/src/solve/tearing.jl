##########################################################################
## Automatic Tier-1 Tearing & Rigorous Ball Enclosure Lifting in `solve`
##########################################################################

# Fast zero-false-negative pre-filter: a polynomial equation with no `defs` where every
# variable occurrence has exponent >= 2 cannot possibly admit a linear pivot `a * x_j + b = 0`.
function _expr_has_linear_var_cand(id::Int32, var_ids::Set{Int32})::Bool
    nd = ModelKit._node(id)
    k = nd.kind
    k === ModelKit.NK_VAR && return id in var_ids
    (k === ModelKit.NK_NUM || k === ModelKit.NK_CONST) && return false
    if k === ModelKit.NK_ADD
        for (tid, _) in nd.add_terms
            _expr_has_linear_var_cand(tid, var_ids) && return true
        end
        return false
    elseif k === ModelKit.NK_MUL
        for (bid, bexp) in nd.mul_factors
            bexp == 1 && _expr_has_linear_var_cand(bid, var_ids) && return true
        end
        return false
    end
    return true
end

function _sys_has_linear_pivot_cand(sys::ModelKit.System)::Bool
    isempty(sys.defs) || return true
    var_ids = Set{Int32}(v.expr_id for v in sys.variables)
    for ex in sys.expressions
        _expr_has_linear_var_cand(ex.id, var_ids) && return true
    end
    return false
end

# Accept only disjoint products z = ±x*y with unit pivots. Restrict factors to
# retained variables to exclude parameters and chains of substitutions.
function _independent_bilinear_eliminations(torn::ModelKit.TornSystem)
    unused = Set(v.expr_id for v in torn.system.variables)
    for e in torn.eliminations
        e.constant_pivot || return false
        pivot = ModelKit._node(e.pivot.id).num
        (ModelKit.lit_isone(pivot) || ModelKit.lit_isminusone(pivot)) || return false
        rhs = ModelKit._node(e.rhs.id)
        rhs.kind === ModelKit.NK_MUL && length(rhs.mul_factors) == 2 || return false
        (ModelKit.lit_isone(rhs.num) || ModelKit.lit_isminusone(rhs.num)) || return false
        for (id, exponent) in rhs.mul_factors
            exponent == 1 && id in unused || return false
            delete!(unused, id)
        end
    end
    return true
end

@noinline function _maybe_tear_system_core(
        sys::ModelKit.System, mode::TearingMode.T,
        parameter_homotopy::Bool
    )::Union{Nothing, ModelKit.TornSystem}
    m, n = size(sys)
    torn = ModelKit.tear(sys; allow_rational = false)
    isempty(torn.eliminations) && return nothing
    n_core = length(torn.core_var_indices)
    (0 < n_core < n && length(torn.core_eq_indices) >= n_core) || return nothing
    # Guard against turning sparse/banded stencils (e.g. 1D/2D nonlinear BVPs) or small
    # nonlinear systems into degree-inflated recurrences whose conditioning degrades.
    ana_orig = ModelKit.analyze_system(sys)
    all_affine = all(e -> 0 <= ana_orig.total_degrees[e.equation_index] <= 1, torn.eliminations)
    if ana_orig.is_polynomial
        ana_core = ModelKit.analyze_system(torn.system)
        ana_core.is_polynomial || return nothing
        orig_max = maximum(ana_orig.total_degrees; init = 1)
        core_max = maximum(ana_core.total_degrees; init = 0)
        if mode === TearingMode.Aggressive
            (core_max <= max(4 * orig_max, 16)) || return nothing
            (n <= 4 && core_max > orig_max) && return nothing
        else
            safe_nonlin = core_max <= orig_max && n - n_core >= max(2, n ÷ 5)
            if !all_affine && !safe_nonlin
                # With supplied starts a higher degree does not add paths. Limit
                # growth to 50% and require a reduction of at least 20% and two
                # variables. These are cost heuristics, not conditioning bounds.
                parameter_homotopy && orig_max < core_max <= orig_max + orig_max ÷ 2 &&
                    n - n_core >= max(2, cld(n, 5)) &&
                    _independent_bilinear_eliminations(torn) || return nothing
            end
        end
    elseif mode === TearingMode.Aggressive
        # Even in aggressive mode, never eliminate a non-polynomial (rational) equation,
        # which could hide a denominator pole on the eliminated branch.
        all(e -> ana_orig.total_degrees[e.equation_index] >= 0, torn.eliminations) || return nothing
    else
        all_affine || return nothing
    end
    return torn
end

function _maybe_tear_system(
        sys::ModelKit.System; mode::Union{TearingMode.T, Symbol} = TearingMode.Safe,
        parameter_homotopy::Bool = false
    )
    m, n = size(sys)
    # Eliminating a variable can hide an exact row identity behind a
    # parameter-dependent substitution. Retain the original overdetermined
    # equations for certification and for seed discovery.
    (m == n && n >= 2) || return nothing
    _sys_has_linear_pivot_cand(sys) || return nothing
    return Base.inferencebarrier(_maybe_tear_system_core)(sys, _as_tearing_mode(mode), parameter_homotopy)::Union{Nothing, ModelKit.TornSystem}
end

function _lift_point_dd(
        ev_dd::ModelKit.Interpreter{Vector{ComplexDF64}},
        x_core::AbstractVector{ComplexF64}, core_idx::Vector{Int}, n_full::Int,
        q_dd::Vector{ComplexDF64}, x_dd_buf::Vector{ComplexDF64}, out_dd_buf::Vector{ComplexDF64}
    )
    if all(isfinite, x_core)
        @inbounds for k in eachindex(x_core)
            x_dd_buf[k] = ComplexDF64(x_core[k])
        end
        ModelKit.execute!(out_dd_buf, ev_dd, x_dd_buf, q_dd)
        return ComplexF64[ComplexF64(out_dd_buf[j]) for j in 1:n_full]
    end
    out = fill(complex(NaN, NaN), n_full)
    @inbounds for (k, j) in enumerate(core_idx)
        out[j] = x_core[k]
    end
    return out
end

# Construct full `n`-dimensional uniqueness box `X_full` from core `(K_core, X_core)` and
# lifted eliminated boxes `(K_full, W_uniq)`: since Tier-1 tearing is a global polynomial
# isomorphism `(x_core, w) ↦ (x_core, Φ(x_core; q))`, any `X_w` strictly containing `K_w`
# and `W_uniq` gives a rigorously unique zero of `F(x; q) = 0` inside `X_full = (X_core, X_w)`.
@noinline function _lift_point_qd(
        F_lift::ModelKit.InterpretedSystem,
        x_core::Vector{ComplexQD},
        core_idx::Vector{Int},
        n_full::Int,
        q::Vector{ComplexF64},
    )
    ev_qd = ModelKit.tapes(F_lift.cache, Vector{ComplexQD}).eval
    q_qd = ComplexQD.(q)
    out_qd = Vector{ComplexQD}(undef, n_full)
    ModelKit.execute!(out_qd, ev_qd, x_core, q_qd)
    @inbounds for (k, j) in enumerate(core_idx)
        out_qd[j] = x_core[k]
    end
    return (ComplexF64.(out_qd), out_qd)
end

function _lift_point_ext(
        F_lift::ModelKit.InterpretedSystem,
        ev_dd::ModelKit.Interpreter{Vector{ComplexDF64}},
        x_core::AbstractVector,
        core_idx::Vector{Int},
        n_full::Int,
        q::Vector{ComplexF64},
        q_dd::Vector{ComplexDF64},
        x_dd_buf::Vector{ComplexDF64},
        out_dd_buf::Vector{ComplexDF64},
    )
    if x_core isa Vector{ComplexQD}
        return Base.inferencebarrier(_lift_point_qd)(F_lift, x_core, core_idx, n_full, q)::Tuple{Vector{ComplexF64}, ExtPoint}
    elseif x_core isa Vector{ComplexDF64}
        ModelKit.execute!(out_dd_buf, ev_dd, x_core, q_dd)
        @inbounds for (k, j) in enumerate(core_idx)
            out_dd_buf[j] = x_core[k]
        end
        return (ComplexF64.(out_dd_buf), copy(out_dd_buf))
    else
        xf = _lift_point_dd(ev_dd, x_core, core_idx, n_full, q_dd, x_dd_buf, out_dd_buf)
        return (xf, nothing)
    end
end

@noinline function _acb_mid_to_qd(V::Union{Arblib.AcbRefVector, Arblib.AcbMatrix})
    n = size(V, 1)
    out = Vector{ComplexQD}(undef, n)
    for i in 1:n
        vi = V isa Arblib.AcbMatrix ? V[i, 1] : V[i]
        re = Arblib.midref(Arblib.realref(vi))
        im = Arblib.midref(Arblib.imagref(vi))
        # Extract 4 non-overlapping Float64 limbs via sequential residual subtraction
        r1 = Float64(re); t = Arblib.Arf(re; prec = 256)
        Arblib.sub!(t, t, Arblib.Arf(r1; prec = 256), prec = 256)
        r2 = Float64(t); Arblib.sub!(t, t, Arblib.Arf(r2; prec = 256), prec = 256)
        r3 = Float64(t); Arblib.sub!(t, t, Arblib.Arf(r3; prec = 256), prec = 256)
        r4 = Float64(t)
        i1 = Float64(im); t = Arblib.Arf(im; prec = 256)
        Arblib.sub!(t, t, Arblib.Arf(i1; prec = 256), prec = 256)
        i2 = Float64(t); Arblib.sub!(t, t, Arblib.Arf(i2; prec = 256), prec = 256)
        i3 = Float64(t); Arblib.sub!(t, t, Arblib.Arf(i3; prec = 256), prec = 256)
        i4 = Float64(t)
        out[i] = ComplexQD(Float64x4((r1, r2, r3, r4)), Float64x4((i1, i2, i3, i4)))
    end
    return out
end

function _assemble_lifted_boxes!(
        K_full::Vector{CDisk},
        X_full::Vector{CDisk},
        W_uniq::Vector{CDisk},
        K_core::Vector{CDisk},
        X_core::Vector{CDisk},
        core_idx::Vector{Int},
        core_mask::BitVector,
        real_full::Bool,
    )
    @inbounds for (k, j) in enumerate(core_idx)
        K_full[j] = K_core[k]
        X_full[j] = X_core[k]
    end
    @inbounds for j in eachindex(K_full)
        core_mask[j] && continue
        kj = K_full[j]
        wj = W_uniq[j]
        (isfinite(kj) && isfinite(wj)) || return false
        m_x = real_full ? complex(real(wj.m), 0.0) : wj.m
        r_w = up(_disk_dist_up(wj.m, m_x) + wj.r)
        dk = _disk_dist_up(kj.m, m_x)
        dk_c = real_full ? _disk_dist_up(conj(kj.m), m_x) : 0.0
        r_k = up(max(dk, dk_c) + kj.r)
        r_x = up(max(r_w, r_k) * (1.0 + 1.0e-7) + floatmin(Float64))
        isfinite(r_x) || return false
        X_full[j] = CDisk(m_x, r_x)
    end
    return all(isfinite, K_full) && all(isfinite, X_full) && inside(K_full, X_full)
end

function _lift_certificates(
        cert_core::CertificationResult,
        F_orig::ModelKit.InterpretedSystem,
        F_lift::ModelKit.InterpretedSystem,
        torn::ModelKit.TornSystem,
        q::Vector{ComplexF64},
        level::Symbol,
        ev_dd::ModelKit.Interpreter{Vector{ComplexDF64}},
        q_dd::Vector{ComplexDF64},
        x_dd_buf::Vector{ComplexDF64},
        out_dd_buf::Vector{ComplexDF64},
    )
    N = length(cert_core.certificates)
    N == 0 && return CertificationResult(Certificate[], Int[], Tuple{Int, Int}[])

    n_full = length(torn.original.variables)
    n_core = length(torn.core_var_indices)
    core_idx = torn.core_var_indices
    core_mask = falses(n_full)
    for j in core_idx
        core_mask[j] = true
    end

    P_lift = certification_system(F_lift)
    lift_is_real = is_real_cert_system(F_lift, q)
    ev_cball = ModelKit.interpreter(Vector{CDisk}, P_lift.eval_ComplexF64)
    ev_arbs = Dict{Int, Tuple{ModelKit.Interpreter{AcbRefVector}, AcbRefVector, AcbRefVector, AcbRefVector, AcbRefVector}}()
    mag = Arblib.Mag()

    K_full = Vector{CDisk}(undef, n_full)
    W_uniq = Vector{CDisk}(undef, n_full)
    X_full = Vector{CDisk}(undef, n_full)
    full_cc_ref = Ref{Union{Nothing, CertifyCache}}(nothing)
    full_real_ref = Ref{Union{Nothing, Bool}}(nothing)

    function get_arb_lift(prec::Int)
        return get!(ev_arbs, prec) do
            ev_a = ModelKit.setprecision!(ModelKit.interpreter(AcbRefVector, P_lift.eval_ComplexF64), prec)
            (
                ev_a, AcbRefVector(n_core; prec), AcbRefVector(n_core; prec),
                AcbRefVector(n_full; prec), AcbRefVector(n_full; prec),
            )
        end
    end

    lifted = Vector{Certificate}(undef, N)
    for k in 1:N
        cc = cert_core.certificates[k]
        if !cc.certified || size(F_orig, 1) > size(F_orig, 2)
            xf = _lift_point_dd(ev_dd, cc.solution, core_idx, n_full, q_dd, x_dd_buf, out_dd_buf)
            if level !== :none && all(isfinite, xf)
                if full_cc_ref[] === nothing
                    full_cc_ref[] = certify_cache(F_orig)
                    full_real_ref[] = is_real_cert_system(F_orig, q)
                end
                lifted[k] = certify_endpoint!(
                    full_cc_ref[]::CertifyCache, xf, q, cc.index;
                    level, real_system = full_real_ref[]::Bool
                )
            else
                lifted[k] = Certificate(cc.index, xf)
            end
            continue
        end
        real_full = cc.real && lift_is_real
        ok_lift = false
        lift_prec = cc.precision
        if cc.precision == 53
            ModelKit.execute!(K_full, ev_cball, cc.enclosure, q)
            ModelKit.execute!(W_uniq, ev_cball, cc.uniqueness, q)
            ok_lift = _assemble_lifted_boxes!(
                K_full, X_full, W_uniq,
                cc.enclosure, cc.uniqueness, core_idx, core_mask, real_full
            )
        end
        if !ok_lift
            prec = max(128, cc.precision)
            ev_a, enc_a, uniq_a, K_a, W_a = get_arb_lift(prec)
            if cc.arb_enclosure !== nothing && cc.arb_uniqueness !== nothing
                @inbounds for j in 1:n_core
                    Arblib.set!(enc_a[j], cc.arb_enclosure[j, 1])
                    Arblib.set!(uniq_a[j], cc.arb_uniqueness[j, 1])
                end
            else
                _cball_to_acb!(enc_a, cc.enclosure, mag)
                _cball_to_acb!(uniq_a, cc.uniqueness, mag)
            end
            ModelKit.execute!(K_a, ev_a, enc_a, q)
            ModelKit.execute!(W_a, ev_a, uniq_a, q)
            @inbounds for j in 1:n_full
                K_full[j] = outer_ball(K_a[j])
                W_uniq[j] = outer_ball(W_a[j])
            end
            ok_lift = _assemble_lifted_boxes!(
                K_full, X_full, W_uniq,
                cc.enclosure, cc.uniqueness, core_idx, core_mask, real_full
            )
            lift_prec = prec
            if ok_lift
                sol_full = ComplexF64[b.m for b in K_full]
                arb_enc_full = Arblib.AcbMatrix(n_full, 1; prec)
                arb_uniq_full = Arblib.AcbMatrix(n_full, 1; prec)
                @inbounds for j in 1:n_full
                    Arblib.set!(arb_enc_full[j, 1], K_a[j])
                    Arblib.set!(arb_uniq_full[j, 1], W_a[j])
                end
                lifted[k] = Certificate(
                    cc.index, true, real_full, lift_prec, sol_full,
                    copy(K_full), copy(X_full), arb_enc_full, arb_uniq_full
                )
                continue
            end
        end
        if ok_lift
            sol_full = ComplexF64[b.m for b in K_full]
            lifted[k] = Certificate(
                cc.index, true, real_full, lift_prec, sol_full,
                copy(K_full), copy(X_full)
            )
        else
            # Ultra-rare fallback: certify directly in full n-space using high-precision
            # lifted midpoint when Arb enclosures were available (avoids 53-bit truncation
            # on huge-norm roots like ||x|| ~ 1e18).
            if full_cc_ref[] === nothing
                full_cc_ref[] = certify_cache(F_orig)
                full_real_ref[] = is_real_cert_system(F_orig, q)
            end
            xf_seed = if cc.arb_enclosure !== nothing
                prec = max(256, cc.precision)
                ev_a, enc_a, _, K_a, _ = get_arb_lift(prec)
                @inbounds for j in 1:n_core
                    Arblib.set!(enc_a[j], cc.arb_enclosure[j, 1])
                end
                ModelKit.execute!(K_a, ev_a, enc_a, q)
                _acb_mid_to_qd(K_a)
            else
                _lift_point_dd(ev_dd, cc.solution, core_idx, n_full, q_dd, x_dd_buf, out_dd_buf)
            end
            lifted[k] = certify_endpoint!(
                full_cc_ref[]::CertifyCache, xf_seed, q, cc.index;
                level = :full, max_precision = max(CERTIFY_MAX_PRECISION, cc.precision),
                real_system = full_real_ref[]::Bool
            )
        end
    end

    classes, undecided = distinct_classes(lifted)
    return CertificationResult(lifted, classes, undecided)
end

struct _TornPlan
    torn::ModelKit.TornSystem
    F_core::ModelKit.InterpretedSystem
    F_lift::ModelKit.InterpretedSystem
end

function _torn_plan(F::ModelKit.InterpretedSystem, torn::ModelKit.TornSystem)
    key = (torn.core_var_indices, torn.core_eq_indices)
    base = lock(F.system._cache_lock) do
        plans = get!(F.cache.other, _TornPlan) do
            Dict{Tuple{Vector{Int}, Vector{Int}}, _TornPlan}()
        end::Dict{Tuple{Vector{Int}, Vector{Int}}, _TornPlan}
        get!(plans, key) do
            F_core = ModelKit.InterpretedSystem(torn.system)
            lift_sys = ModelKit.System(
                ModelKit.Expression.(torn.original.variables),
                torn.system.variables,
                torn.system.parameters,
                nothing,
                torn.system.defs,
            )
            F_lift = ModelKit.InterpretedSystem(lift_sys)
            _TornPlan(torn, F_core, F_lift)
        end
    end
    # Return worker-isolated copies so concurrent solves sharing `F` never race on tapes.
    return _TornPlan(base.torn, worker_system(base.F_core), worker_system(base.F_lift))
end

function _lift_torn_records_and_clusters(
        R_core::SolveResult, F_lift::ModelKit.InterpretedSystem,
        ev_dd::ModelKit.Interpreter{Vector{ComplexDF64}}, core_idx::Vector{Int}, n_full::Int,
        q::Vector{ComplexF64}, q_dd::Vector{ComplexDF64}, att_p_dd::Vector{ComplexDF64},
        x_dd_buf::Vector{ComplexDF64}, out_dd_buf::Vector{ComplexDF64}
    )
    return _map_records_and_clusters(
        R_core,
        r -> _lift_point_ext(
            F_lift, ev_dd, r.x_ext !== nothing ? r.x_ext : r.x,
            core_idx, n_full, q, q_dd, x_dd_buf, out_dd_buf
        ),
        a -> PathResult(
            a.status,
            _lift_point_dd(ev_dd, a.x, core_idx, n_full, att_p_dd, x_dd_buf, out_dd_buf),
            a.t, a.accuracy, a.accepted_steps, a.rejected_steps, a.factorizations, a.solves,
            nothing, a.reason, a.cost_units, NaN, nothing
        ),
        (eg, xf, xf_ext) -> EndgameResult(
            eg.kind, copy(xf), eg.winding, eg.accuracy,
            eg.cond, eg.radius, eg.steps, eg.confirmation, xf_ext
        ),
        pt -> _lift_point_dd(ev_dd, pt, core_idx, n_full, q_dd, x_dd_buf, out_dd_buf)
    )
end

function _merge_torn_clusters!(
        records::Vector{PathRecord},
        core_clusters::Vector{SingularCluster}, fb_clusters::Vector{SingularCluster},
        bad_set::Set{Int}, I_bad::Vector{Int}, rtol::Float64, σ::Vector{Float64}
    )
    merged = SingularCluster[]
    for cl in core_clusters
        kept = Int[m for m in cl.members if !(m in bad_set)]
        isempty(kept) && continue
        ws = Int[records[m].winding for m in kept]
        cons = all(w -> w > 0 && count(==(w), ws) % w == 0, ws)
        push!(merged, SingularCluster(kept, cl.point, length(kept), ws, cons, cl.dim, cl.isolated))
    end
    for cl in fb_clusters
        remapped = Int[I_bad[m] for m in cl.members]
        ws = Int[records[m].winding for m in remapped]
        cons = all(w -> w > 0 && count(==(w), ws) % w == 0, ws)
        push!(merged, SingularCluster(remapped, cl.point, length(remapped), ws, cons, cl.dim, cl.isolated))
    end
    return _merge_singular_clusters!(records, merged, rtol, σ)
end

function _solve_torn(
        H::ParameterHomotopy{ModelKit.InterpretedSystem},
        torn::ModelKit.TornSystem,
        @nospecialize(starts::AbstractVector);
        targets::SolveTargets.T = SolveTargets.Isolated, profile::SolveProfile.T = SolveProfile.Default,
        @nospecialize(options), @nospecialize(retrack), verify::VerifyMode.T, certify::CertifyMode.T,
        @nospecialize(endgame),
        deflation::DeflationOptions = DeflationOptions(targets, profile),
        detours::DetourOptions = DetourOptions(profile),
        @nospecialize(expected), rtol::Float64, @nospecialize(normalize::Real),
        normalize_path::NormalizePath.T, workers::Int,
        @nospecialize(plan::Union{Nothing, _TornPlan} = nothing),
        @nospecialize(core_solver = nothing),
        @nospecialize(lift_bufs = nothing),
    )
    return _solve_torn_impl(
        H, torn, starts, targets, profile, options, retrack, verify, certify,
        endgame, deflation, detours, expected, rtol, Float64(normalize), normalize_path,
        workers, plan, core_solver, lift_bufs
    )
end

@noinline function _solve_torn_impl(
        H::ParameterHomotopy{ModelKit.InterpretedSystem},
        torn::ModelKit.TornSystem,
        @nospecialize(starts::AbstractVector),
        targets::SolveTargets.T, profile::SolveProfile.T,
        @nospecialize(options), @nospecialize(retrack), verify::VerifyMode.T, certify::CertifyMode.T,
        @nospecialize(endgame), deflation::DeflationOptions, detours::DetourOptions,
        @nospecialize(expected), rtol::Float64, normalize::Float64, normalize_path::NormalizePath.T,
        workers::Int, @nospecialize(plan), @nospecialize(core_solver), @nospecialize(lift_bufs),
    )
    core_idx = torn.core_var_indices
    n_full = length(torn.original.variables)
    n_core = length(core_idx)

    plan_eff = plan === nothing ? _torn_plan(H.F, torn) : plan
    F_core = plan_eff.F_core
    F_lift = plan_eff.F_lift
    starts_core = Vector{ComplexF64}[ComplexF64[s[j] for j in core_idx] for s in starts]

    R_core = if core_solver !== nothing
        solve(
            core_solver, starts_core; start_parameters = H.p, target_parameters = H.q,
            expected, rtol
        )
    else
        H_core = ParameterHomotopy(F_core, H.p, H.q; path = H.path, bend = H.bend[])
        _solve_homotopy(
            H_core, starts_core; targets, profile, options, retrack, verify, certify,
            endgame, deflation, detours, expected, rtol, normalize, normalize_path, workers,
            tearing = TearingMode.None
        )
    end

    ev_dd, x_dd_buf, out_dd_buf = if lift_bufs !== nothing
        lift_bufs
    else
        (
            ModelKit.tapes(F_lift.cache, Vector{ComplexDF64}).eval,
            zeros(ComplexDF64, n_core), zeros(ComplexDF64, n_full),
        )
    end
    q_dd = ComplexDF64.(H.q)
    r_e = endgame === nothing ? 0.0 : endgame.boundary
    att_p_dd = ComplexDF64.(endgame === nothing ? H.q : parameters_at(H, r_e))

    lifted_records, lifted_clusters = _lift_torn_records_and_clusters(
        R_core, F_lift, ev_dd, core_idx, n_full, H.q, q_dd, att_p_dd, x_dd_buf, out_dd_buf
    )

    seconds = copy(R_core.seconds)
    ok_idx = Int[i for i in eachindex(lifted_records) if is_success(lifted_records[i])]
    lifted_cert = if R_core.certification === nothing
        nothing
    else
        t0 = time()
        c = _lift_certificates(
            R_core.certification, H.F, F_lift, torn, H.q, _to_symbol(certify),
            ev_dd, q_dd, x_dd_buf, out_dd_buf
        )
        # Update certified record endpoints to the high-precision lifted Arb midpoints so
        # Float64 coordinates of large-norm lifted solutions match full-space certification.
        for (k, cert_k) in enumerate(c.certificates)
            if cert_k.certified && k ≤ length(ok_idx)
                rec = lifted_records[ok_idx[k]]
                copyto!(rec.x, cert_k.solution)
                rec.endgame !== nothing && copyto!(rec.endgame.x, cert_k.solution)
            end
        end
        seconds[:certify] = get(seconds, :certify, 0.0) + (time() - t0)
        c
    end

    # Per-path untorn fallback: collect ONLY failed, conflicted, unsure, or uncertified-lift
    # path indices `I_bad`, solve `H` untorn on `starts[I_bad]`, and merge back cleanly.
    bad_set = Set{Int}()
    for r in lifted_records
        if is_success(r)
            # A product can overflow even when all retained coordinates are finite.
            all(isfinite, r.x) || push!(bad_set, r.start)
        elseif r.kind !== :singular && r.kind !== :at_infinity &&
                (targets !== SolveTargets.Regular || r.endgame === nothing || r.kind === :failed)
            push!(bad_set, r.start)
        end
    end
    for c in R_core.conflicts, i in c
        push!(bad_set, i)
    end
    for i in R_core.unsure
        push!(bad_set, i)
    end
    if lifted_cert !== nothing
        for (k, cert_k) in enumerate(lifted_cert.certificates)
            if !cert_k.certified && k ≤ length(ok_idx)
                push!(bad_set, ok_idx[k])
            end
        end
        for (a, b) in lifted_cert.undecided
            a ≤ length(ok_idx) && push!(bad_set, ok_idx[a])
            b ≤ length(ok_idx) && push!(bad_set, ok_idx[b])
        end
    end

    if R_core.stopped || isempty(bad_set)
        return with_fields(
            R_core; records = lifted_records, seconds,
            certification = lifted_cert, clusters = lifted_clusters
        )
    end

    I_bad = sort!(collect(bad_set))
    if length(I_bad) == length(starts)
        return _solve_homotopy(
            H, starts; targets, profile, options, retrack, verify, certify, endgame,
            deflation, detours, expected, rtol, normalize, normalize_path, workers,
            tearing = TearingMode.None
        )
    end

    H_fb = R_core.normalized === :geometric && H.path === :linear ?
        ParameterHomotopy(H.F, H.p, H.q; path = :geometric) : H
    norm_fb = R_core.normalized === :geometric ? Inf : normalize
    R_fb = _solve_homotopy(
        H_fb, starts[I_bad]; targets, profile, options, retrack, verify, certify, endgame,
        deflation, detours, expected = nothing, rtol, normalize = norm_fb, normalize_path,
        workers, tearing = TearingMode.None
    )

    # Preserve already-lifted certificates for untouched paths and fallback certificates for I_bad
    cert_by_rec = Dict{Int, Certificate}()
    if lifted_cert !== nothing
        for (k, i) in enumerate(ok_idx)
            if !(i in bad_set) && k ≤ length(lifted_cert.certificates)
                cert_by_rec[i] = lifted_cert.certificates[k]
            end
        end
    end
    if R_fb.certification !== nothing
        ok_fb = Int[j for j in eachindex(R_fb.records) if is_success(R_fb.records[j])]
        for (k, j) in enumerate(ok_fb)
            if k ≤ length(R_fb.certification.certificates)
                cert_by_rec[I_bad[j]] = R_fb.certification.certificates[k]
            end
        end
    end

    for (j, i) in enumerate(I_bad)
        rf = R_fb.records[j]
        rf.start = i
        rf.cluster = 0
        lifted_records[i] = rf
    end

    σ_full = compute_scale!(zeros(Float64, n_full), starts)
    c_rtol = endgame === nothing ? rtol : endgame.cluster_rtol
    merged_clusters = _merge_torn_clusters!(
        lifted_records, lifted_clusters, R_fb.clusters,
        bad_set, I_bad, c_rtol, σ_full
    )

    for (k, v) in R_fb.seconds
        seconds[k] = get(seconds, k, 0.0) + v
    end
    retracked = Int[
        get(R_core.retracked, k, 0) + get(R_fb.retracked, k, 0)
            for k in 1:max(length(R_core.retracked), length(R_fb.retracked))
    ]

    final_conflicts = Vector{Int}[sort!(Int[I_bad[m] for m in c]) for c in R_fb.conflicts]
    final_unsure = sort!(Int[I_bad[m] for m in R_fb.unsure])
    merged_cert = nothing

    if certify !== CertifyMode.None
        merged_cert = _certify_records!(
            lifted_records, final_conflicts, final_unsure,
            H.F, H.q, R_core.endgame, certify, rtol, seconds;
            workers, pre_cert_map = cert_by_rec
        )
    else
        # Without certification, check conflicts across the combined torn + fallback endpoints
        cfl_all, uns_all, _ = endpoint_conflicts([H], lifted_records, rtol, H.q, 0.0)
        final_conflicts = cfl_all
        final_unsure = uns_all
    end

    return with_fields(
        R_core; records = lifted_records, conflicts = final_conflicts,
        unsure = final_unsure, expected, retracked, seconds, certification = merged_cert,
        clusters = merged_clusters, stopped = R_core.stopped || R_fb.stopped
    )
end
