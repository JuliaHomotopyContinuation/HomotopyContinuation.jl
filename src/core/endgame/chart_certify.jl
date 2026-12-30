function chart_boundary_residual(
        bundle::ChartBundle, z::AbstractVector{ComplexF64},
        P₀::Vector{Int}, q::Union{Nothing, Vector{ComplexF64}}
    )
    m, n = size(bundle.F)
    zb = copy(z)
    for p in P₀
        zb[p] = 0.0
    end
    u = Vector{ComplexF64}(undef, m)
    J = Matrix{ComplexF64}(undef, m, n)
    ModelKit.evaluate_and_jacobian!(u, J, bundle.F, zb, q)
    # Row-scale-invariant reference Jacobian at a generic 10% perturbation of `zb`:
    # prevents a singular boundary row where BOTH F̃ᵢ(zb) and ∇F̃ᵢ(zb) vanish from
    # returning 0/0 = O(1) (e.g. hankel_corank1_r4_ed_drop, toric_4cycle_ml_drop).
    zb_ref = Vector{ComplexF64}(undef, n)
    @inbounds for j in 1:n
        θ = 2.0 * pi * mod(j * 0.6180339887498949, 1.0)
        zb_ref[j] = zb[j] + 0.1 * max(abs(zb[j]), 1.0) * ComplexF64(cos(θ), sin(θ))
    end
    u_ref = Vector{ComplexF64}(undef, m)
    J_ref = Matrix{ComplexF64}(undef, m, n)
    ModelKit.evaluate_and_jacobian!(u_ref, J_ref, bundle.F, zb_ref, q)
    ref_ok = all(isfinite, J_ref)
    rmax = 0.0
    @inbounds for i in 1:m
        t = 0.0
        for j in 1:n
            t += abs(J[i, j]) * max(abs(zb[j]), 1.0)
        end
        if ref_ok
            t_ref = 0.0
            for j in 1:n
                t_ref += abs(J_ref[i, j]) * max(abs(zb_ref[j]), 1.0)
            end
            isfinite(t_ref) && t_ref > t && (t = t_ref)
        end
        r = abs(u[i]) / (t + floatmin())
        r > rmax && (rmax = r)
    end
    return rmax
end

# Smooth positive-dimensional boundary probe on `{z_{P₀} = 0}` delegating to the unified
# LM + Local-Euler + Step-Out engine (`probe_positive_dim_branch!` in `tangent_probe.jl`).
function _chart_boundary_is_positive_dim(
        bundle::ChartBundle, z::AbstractVector{ComplexF64},
        P₀::Vector{Int}, q::Union{Nothing, Vector{ComplexF64}}
    )
    n = length(z)
    P₀_set = Set(P₀)
    R = Int[j for j in 1:n if !(j in P₀_set)]
    isempty(R) && return false
    zb = Vector{ComplexF64}(z)
    for p in P₀
        zb[p] = zero(ComplexF64)
    end
    σ_c = Float64[max(abs(zb[j]), 1.0) for j in 1:n]
    row_ref = compute_row_ref!(
        zeros(Float64, n), bundle.F, q, σ_c,
        Vector{ComplexF64}(undef, n), Matrix{ComplexF64}(undef, n, n),
        Vector{ComplexF64}(undef, n)
    )
    eval_dd! = _make_dd_eval_fn(bundle.F, q)
    return probe_positive_dim_branch!(
        bundle.F, eval_dd!, zb, q, σ_c, row_ref;
        free_vars = R, corank_tol = 1.0e-6
    )[1]
end

_is_exact_zero_expr(ex::ModelKit.Expression) = iszero(ex)

function _exact_param_expr(qj::ComplexF64)
    re = real(qj) == 0.0 ? ModelKit.Expression(0) :
        ModelKit.Expression(Rational{BigInt}(real(qj)))
    imag(qj) == 0.0 && return re
    im_e = ModelKit.Expression(Rational{BigInt}(imag(qj)))
    return real(qj) == 0.0 ? im_e * ModelKit.Expression(im) : re + im_e * ModelKit.Expression(im)
end

function _build_boundary_cache(
        bundle::ChartBundle, P₀::Vector{Int},
        q::Union{Nothing, Vector{ComplexF64}}
    )
    haskey(bundle.boundary_cache, P₀) && return bundle.boundary_cache[P₀]
    # Always build boundary proof expressions over exact Rational{BigInt} atoms
    # (matching `certification_system`) so exact `expand` never rounds a tiny nonzero residue to 0.
    exact_sys = _ensure_chart_cert_sys!(bundle).system
    tmpl = bundle.template
    g0 = tmpl !== nothing ? _chart_arena_gen() : -1
    zvars = ModelKit.variables(exact_sys)
    params = ModelKit.parameters(exact_sys)
    n = length(zvars)
    P₀_set = Set(P₀)
    R = [j for j in 1:n if !(j in P₀_set)]
    n_R = length(R)

    sub_vars = ModelKit.Variable[zvars[p] for p in P₀]
    sub_vals = ModelKit.Expression[ModelKit.Expression(0) for _ in P₀]
    if q !== nothing
        for (j, pv) in enumerate(params)
            push!(sub_vars, pv)
            push!(sub_vals, _exact_param_expr(q[j]))
        end
    end
    exprs_q = ModelKit.Expression[
        ModelKit.subs(ex, sub_vars => sub_vals)
            for ex in ModelKit.expressions(exact_sys)
    ]
    active = [i for i in 1:n if !_is_exact_zero_expr(exprs_q[i])]

    cache = if n_R == 0
        mode = isempty(active) ? :exact_zero : :none
        BoundaryProofCache(P₀, R, mode, active, nothing, nothing, nothing, exprs_q)
    elseif length(active) == n_R
        rvars = [zvars[j] for j in R]
        bsys = ModelKit.System(exprs_q[active], rvars)
        bF = ModelKit.InterpretedSystem(bsys)
        bcc = certify_cache(bF)
        BoundaryProofCache(
            P₀, R, bcc === nothing ? :none : :square,
            active, bsys, bF, bcc, exprs_q
        )
    elseif length(active) > n_R
        # Redundant equations on {z_{P₀} = 0}: checked dynamically against independent rows
        BoundaryProofCache(P₀, R, :dependent, active, nothing, nothing, nothing, exprs_q)
    else
        BoundaryProofCache(P₀, R, :none, active, nothing, nothing, nothing, exprs_q)
    end
    tmpl !== nothing && _record_chart_arena_growth!(tmpl.parent_sys, tmpl.parent_templates, g0)
    bundle.boundary_cache[P₀] = cache
    return cache
end

# Check whether an enclosure polydisk `enc` of length n_R lies strictly inside `uniq[R]`.
function _box_inside_uniqueness(enc::Vector{CDisk}, uniq::Vector{CDisk}, R::Vector{Int})
    @inbounds for (k, j) in enumerate(R)
        e = enc[k]
        u = uniq[j]
        u.r > 0 || return false
        up(disk_dist_up(e.m, u.m) + e.r) < u.r || return false
    end
    return true
end

# Verify that every redundant boundary equation r ∈ setdiff(active, I) is an exact symbolic
# linear combination of `exprs_q[I]`, using the numerical row-dependence vector at `z_R`.
function _verify_symbolic_row_dependence(
        exprs_q::Vector{ModelKit.Expression},
        I::Vector{Int}, redundant::Vector{Int}, J_R::Matrix{ComplexF64}
    )
    # Only attempt symbolic expansion on modest-sized boundary systems
    length(exprs_q) ≤ 16 || return false
    JI = J_R[I, :]
    F_I = LA.dense_lu(transpose(JI); check = false)
    LinearAlgebra.issuccess(F_I) || return false
    for r in redundant
        # Solve JI^T * c = J_R[r, :]^T and verify over EXACT Rational{BigInt} arithmetic only
        c = F_I \ Vector{ComplexF64}(J_R[r, :])
        all(isfinite, c) || return false
        comb = exprs_q[r]
        for (k, i) in enumerate(I)
            ck = c[k]
            abs(ck) < 1.0e-12 && continue
            re_r = abs(real(ck)) < 1.0e-12 ? zero(Rational{BigInt}) :
                rationalize(BigInt, real(ck); tol = 1.0e-11)
            im_r = abs(imag(ck)) < 1.0e-12 ? zero(Rational{BigInt}) :
                rationalize(BigInt, imag(ck); tol = 1.0e-11)
            (iszero(re_r) && iszero(im_r)) && continue
            coeff = iszero(im_r) ? ModelKit.Expression(re_r) :
                iszero(re_r) ? ModelKit.Expression(im_r) * ModelKit.Expression(im) :
                ModelKit.Expression(re_r) + ModelKit.Expression(im_r) * ModelKit.Expression(im)
            comb = comb - coeff * exprs_q[i]
        end
        ex_comb = ModelKit.expand(comb)
        iszero(ex_comb) || return false
    end
    return true
end

@noinline function _certify_dependent_boundary!(
        bundle::ChartBundle, bc::BoundaryProofCache, cert::SolutionCertificate,
        P₀::Vector{Int}, q::Union{Nothing, Vector{ComplexF64}},
        level::Symbol, max_precision::Int
    )::Bool
    m_b, n_b = size(bundle.F)
    u_tmp = Vector{ComplexF64}(undef, m_b)
    J_tmp = Matrix{ComplexF64}(undef, m_b, n_b)
    z_bdry = copy(cert.solution)
    for p in P₀
        z_bdry[p] = 0.0
    end
    ModelKit.evaluate_and_jacobian!(u_tmp, J_tmp, bundle.F, z_bdry, q)
    J_R = J_tmp[:, bc.R]
    n_R = length(bc.R)
    J_act = Matrix{ComplexF64}(J_R[bc.active_rows, :])
    @inbounds for i in axes(J_act, 1)
        rn2 = 0.0
        for j in axes(J_act, 2)
            rn2 += abs2(J_act[i, j])
        end
        if rn2 > 0.0
            inv_rn = inv(sqrt(rn2))
            for j in axes(J_act, 2)
                J_act[i, j] *= inv_rn
            end
        end
    end
    Fqr = LA.dense_qr(transpose(J_act), LinearAlgebra.ColumnNorm())
    I_rows = sort!(bc.active_rows[Fqr.p[1:n_R]])
    redundant = setdiff(bc.active_rows, I_rows)
    if _verify_symbolic_row_dependence(bc.exprs_q, I_rows, redundant, J_R)
        zvars = ModelKit.variables(bundle.sys)
        bsys = ModelKit.System(bc.exprs_q[I_rows], [zvars[j] for j in bc.R])
        bF = ModelKit.InterpretedSystem(bsys)
        bcc = certify_cache(bF)
        if bcc !== nothing
            zR = [cert.solution[j] for j in bc.R]
            cert_b = certify_endpoint!(bcc, zR, nothing, 0; level, max_precision)
            if is_certified(cert_b) &&
                    _box_inside_uniqueness(cert_b.enclosure, cert.uniqueness, bc.R)
                return true
            end
        end
    end
    return false
end

@noinline function _tighten_chart_endpoint_arb!(
        bundle::ChartBundle, cc::CertifyCache, cert::SolutionCertificate,
        P₀::Vector{Int}, q::Union{Nothing, Vector{ComplexF64}}, max_precision::Int
    )::Tuple{Symbol, SolutionCertificate, Vector{Int}}
    z_cur = cert.solution
    prec = max(128, cert.precision * 2)
    while prec ≤ max_precision
        ok_a, real_a, prec_a, enc_a, uniq_a, arb_enc_a, arb_uniq_a = arb_certify!(
            cc, z_cur, q, bundle.real_system, prec;
            has_f64_C = false, start_precision = prec
        )
        if ok_a
            cert = SolutionCertificate(
                0, true, real_a, prec_a, [b.m for b in enc_a], enc_a, uniq_a,
                arb_enc_a, arb_uniq_a
            )
            P₀ = [p for p in bundle.spec.pivots if !_box_excludes_zero(cert.enclosure[p])]
            isempty(P₀) && return (:finite_certified, cert, P₀)
            z_cur = cert.solution
        end
        prec *= 2
    end
    return (:near_infinity, cert, P₀)
end

# Rigorously classify and certify a chart endpoint `z` of `F̃(z; q) = 0`:
# - `(:finite_certified, cert, Int[])`: certified simple root of F̃ with 0 ∉ enc[p] for all pivots
# - `(:certified_infinity, cert, P₀)`: certified simple root of F̃ with 0 ∈ enc[P₀] AND
#     rigorously proven to lie on {z_{P₀} = 0} inside the full n-variable uniqueness box
# - `(:near_infinity, cert, P₀)`: certified simple root of F̃ with 0 ∈ enc[P₀] (e.g. nonlinear
#     boundary ideal membership not verified symbolically)
# - `(:uncertified, cert, P₀)`: F̃ failed simple certification (e.g. singular point at infinity)
function certify_chart_endpoint!(
        bundle::ChartBundle, z::Vector{ComplexF64},
        q::Union{Nothing, Vector{ComplexF64}}; level::Symbol = :full, max_precision::Int = 512,
        prove_boundary::Bool = true
    )
    cc = _chart_cert_cache!(bundle)
    cc === nothing && return (:uncertified, nothing, Int[])
    cert = certify_endpoint!(
        cc, z, q, 0; level, max_precision,
        real_system = bundle.real_system
    )
    if !is_certified(cert)
        P₀_est = [p for p in bundle.spec.pivots if abs(z[p]) < 1.0e-6]
        return (:uncertified, cert, P₀_est)
    end
    P₀ = [p for p in bundle.spec.pivots if !_box_excludes_zero(cert.enclosure[p])]
    isempty(P₀) && return (:finite_certified, cert, P₀)

    if prove_boundary && all(p -> _box_interior_contains_zero(cert.uniqueness[p]), P₀)
        # Prove ζ*_{P₀} = 0 inside cert.uniqueness via boundary certification
        bc = _build_boundary_cache(bundle, P₀, q)
        if bc.mode === :exact_zero
            # z = 0 is an exact zero of F̃(·; q) and lies in cert.uniqueness
            return (:certified_infinity, cert, P₀)
        elseif bc.mode === :square && bc.cert_cache !== nothing
            zR = [cert.solution[j] for j in bc.R]
            cert_b = certify_endpoint!(bc.cert_cache, zR, nothing, 0; level, max_precision)
            if is_certified(cert_b) && _box_inside_uniqueness(cert_b.enclosure, cert.uniqueness, bc.R)
                return (:certified_infinity, cert, P₀)
            end
        elseif bc.mode === :dependent
            if @cold _certify_dependent_boundary!(bundle, bc, cert, P₀, q, level, max_precision)::Bool
                return (:certified_infinity, cert, P₀)
            end
        end
    end

    # Boundary proof did not establish z_{P₀} = 0. If `cert` was certified at low precision
    # (e.g. 53-bit Float64 where off-diagonal coupling noise > |z_p| for a huge finite root
    # with |z_p| ~ 1e-20..1e-60), tighten the enclosure in Arb before concluding near-infinity.
    if !WASM_BUILD && level === :full
        return @cold _tighten_chart_endpoint_arb!(bundle, cc, cert, P₀, q, max_precision)::Tuple{Symbol, SolutionCertificate, Vector{Int}}
    end
    return (:near_infinity, cert, P₀)
end
