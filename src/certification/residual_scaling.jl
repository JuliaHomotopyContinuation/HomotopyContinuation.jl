# Row-wise polynomial magnitude scaling and double-double residual checks.

function _cached_evaluator(F::ModelKit.System)
    base = ModelKit.solver_cache!(F, :evaluator) do
        G = quick_evaluator(F)
        certification_system(G)
        G
    end
    return worker_system(base::ModelKit.InterpretedSystem)
end

# An evaluator, its parameters and the absolute values of the coefficients of each row.
struct RowScaleSpec
    sys::System
    interp::InterpretedSystem
    p::Union{Nothing, Vector{ComplexF64}}
    terms::Union{Nothing, Vector{Tuple{Matrix{Int}, Vector{Float64}}}}
end

row_scale_spec(sys::System) = RowScaleSpec(sys, _cached_evaluator(sys), nothing, row_terms(sys))

row_terms(sys::System) = something(
    ModelKit.solver_cache!(sys, :row_terms) do
        ModelKit.is_polynomial(sys) && ModelKit.estimate_expanded_terms(sys, 20_000) <= 20_000 || return Some(nothing)
        vars = variables(sys)
        try
            Some(
                Tuple{Matrix{Int}, Vector{Float64}}[
                    let (E, C) = exponents_coefficients(f, vars)
                        (E, Float64[abs(ComplexF64(c)) for c in C])
                    end for f in expressions(sys)
                ]
            )
        catch err
            err isa ModelKit.PolynomialError || rethrow()
            Some(nothing)
        end
    end
)

function row_scales_at(spec::RowScaleSpec, x::AbstractVector)
    m, n = size(spec.sys)
    scales = Vector{Float64}(undef, m)
    if spec.terms !== nothing
        ax = Float64[max(1.0, Float64(abs(x[i]))) for i in 1:n]
        @inbounds for r in 1:m
            E, C = spec.terms[r]
            s = 0.0
            for j in eachindex(C)
                t = C[j]
                for i in 1:n
                    e = E[i, j]
                    e == 0 || (t *= ax[i]^e)
                end
                s += t
            end
            scales[r] = s
        end
        return scales
    end
    # Fallback for huge DAGs: scale by Jacobian row norm * max(1, ‖x‖_∞).
    u = Vector{ComplexF64}(undef, m)
    U = Matrix{ComplexF64}(undef, m, n)
    xf = ComplexF64[ComplexF64(z) for z in x]
    ModelKit.evaluate_and_jacobian!(u, U, spec.interp, xf, spec.p)
    xnorm = max(1.0, LinearAlgebra.norm(xf, Inf))
    @inbounds for r in 1:m
        rn = 0.0
        for c in 1:n
            rn += abs2(U[r, c])
        end
        scales[r] = max(1.0, sqrt(rn) * xnorm, abs(u[r]))
    end
    return scales
end

function dd_scaled_residual(
        spec::RowScaleSpec, x_dd::Vector{ComplexDF64},
        u_dd::Vector{ComplexDF64} = Vector{ComplexDF64}(undef, size(spec.sys, 1))
    )
    all(z -> isfinite(Float64(real(z))) && isfinite(Float64(imag(z))), x_dd) || return Inf
    ModelKit.evaluate!(u_dd, spec.interp, x_dd, spec.p)
    scales = row_scales_at(spec, x_dd)
    worst = 0.0
    @inbounds for i in eachindex(u_dd)
        v = Float64(abs(u_dd[i]))
        iszero(v) && continue
        s = scales[i]
        isfinite(v) && isfinite(s) && s > 0.0 || return Inf
        r = v / s
        r > worst && (worst = r)
    end
    return worst
end
