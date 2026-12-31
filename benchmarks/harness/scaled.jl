# The `scaled` harness mode: G(y) = c .* F(D y) with row factors cᵢ and column factors
# D = diag(dⱼ) from 10^U(-3, 3) with a fixed seed (see run.jl).
using Random

function harness_scaling(sys)
    rng = MersenneTwister(0x0005ca1e)
    c = exp10.(6 .* rand(rng, length(sys.eqs)) .- 3)
    d = exp10.(6 .* rand(rng, length(sys.vars)) .- 3)
    return c, d
end

# G(y; p) = c .* F(d .* y; p) around an unchanged system F (scaling only at the boundary)
mutable struct Scaled{S}
    F::S
    c::Vector{Float64}
    d::Vector{Float64}
    x::Vector{ComplexF64}
    tx::Matrix{ComplexF64} # Taylor coefficients of x = d .* y, resized on demand
    xd::Vector{HomotopyContinuation.ComplexDF64}
end
Scaled(F, c, d) = Scaled(
    F, c, d, zeros(ComplexF64, length(d)), zeros(ComplexF64, 0, length(d)),
    zeros(HomotopyContinuation.ComplexDF64, length(d))
)
# Fresh x, tx and xd as well as fresh evaluator tapes. c and d are never written.
HomotopyContinuation.LA.symbolic_system(G::Scaled) = HomotopyContinuation.LA.symbolic_system(G.F)
HomotopyContinuation.LA.schur_model(G::Scaled) = HomotopyContinuation.LA.schur_model(G.F)
HomotopyContinuation.LA.batch_eval_system(G::Scaled) = HomotopyContinuation.LA.batch_eval_system(G.F)
HomotopyContinuation.LA.batch_scaling(G::Scaled) = (G.c, G.d)
HomotopyContinuation.worker_system(G::Scaled) = Scaled(HomotopyContinuation.worker_system(G.F), G.c, G.d)
Base.size(G::Scaled) = size(G.F)
Base.size(G::Scaled, d::Integer) = size(G.F, d)
function ModelKit.evaluate_and_jacobian!(u, U, G::Scaled, y, p = nothing)
    G.x .= G.d .* y
    ModelKit.evaluate_and_jacobian!(u, U, G.F, G.x, p)
    u .*= G.c
    U .*= G.c .* transpose(G.d)
    return nothing
end
# double-double / quad-double Jacobian (rare: escalated paths only, so allocating is fine)
function ModelKit.evaluate_and_jacobian!(
        u, U, G::Scaled,
        y::AbstractVector{<:Union{HomotopyContinuation.ComplexDF64, HomotopyContinuation.ComplexQD}}, p = nothing
    )
    ModelKit.evaluate_and_jacobian!(u, U, G.F, G.d .* y, p)
    u .*= G.c
    # two passes: a Float64 product cᵢ dⱼ would round U to Float64 accuracy
    U .*= G.c
    U .*= transpose(G.d)
    return nothing
end
function ModelKit.taylor!(
        u, v::Val, G::Scaled,
        ty::ModelKit.TaylorVector{N, <:Union{HomotopyContinuation.ComplexDF64, HomotopyContinuation.ComplexQD}}, p; kwargs...
    ) where {N}
    ModelKit.taylor!(u, v, G.F, typeof(ty)(ty.data .* transpose(G.d)), p; kwargs...)
    u .*= G.c
    return u
end
function ModelKit.evaluate!(u, G::Scaled, y::AbstractVector{HomotopyContinuation.ComplexQD}, p = nothing)
    ModelKit.evaluate!(u, G.F, G.d .* y, p)
    u .*= G.c
    return u
end
function ModelKit.evaluate!(u, G::Scaled, y::AbstractVector{HomotopyContinuation.ComplexDF64}, p = nothing)
    G.xd .= G.d .* y
    ModelKit.evaluate!(u, G.F, G.xd, p)
    u .*= G.c
    return u
end
function ModelKit.taylor!(u, v::Val, G::Scaled, ty::ModelKit.TaylorVector, p; kwargs...)
    size(G.tx) == size(ty.data) || (G.tx = similar(ty.data))
    G.tx .= ty.data .* transpose(G.d)
    ModelKit.taylor!(u, v, G.F, typeof(ty)(G.tx), p; kwargs...)
    u .*= G.c
    return u
end

ModelKit.parameters(G::Scaled) = ModelKit.parameters(G.F)
function ModelKit.evaluate!(u, G::Scaled, y::AbstractVector{ComplexF64}, p = nothing)
    G.x .= G.d .* y
    ModelKit.evaluate!(u, G.F, G.x, p)
    u .*= G.c
    return u
end

# certification of G's zeros y: certify x = d .* y on F, then map the resulting
# SolutionCertificate rigorously back to G's y-coordinates (y = x ./ d) so check_regular,
# regular_conflicts, and solve all observe consistent y-space solutions and boxes.
struct ScaledCertifyCache{C}
    inner::C
    d::Vector{Float64}
end
HomotopyContinuation.Certification.certifiable(G::Scaled) = G
HomotopyContinuation.Certification.is_real_cert_system(G::Scaled, p) = HomotopyContinuation.Certification.is_real_cert_system(G.F, p)
function HomotopyContinuation.Certification.certify_cache(G::Scaled)
    inner = HomotopyContinuation.Certification.certify_cache(G.F)
    return inner === nothing ? nothing : ScaledCertifyCache(inner, G.d)
end

function _scaled_cball_div_outward(b::HomotopyContinuation.Certification.CDisk, dj::Float64)
    my = ComplexF64(real(b.m) / dj, imag(b.m) / dj)
    err = HomotopyContinuation.Certification.up(HomotopyContinuation.Certification.BALL_U * max(abs(real(my)), abs(imag(my))))
    return HomotopyContinuation.Certification.CDisk(my, HomotopyContinuation.Certification.up(nextfloat(b.r / dj) + err))
end
function _scaled_cball_div_inward(b::HomotopyContinuation.Certification.CDisk, dj::Float64)
    my = ComplexF64(real(b.m) / dj, imag(b.m) / dj)
    err = HomotopyContinuation.Certification.up(HomotopyContinuation.Certification.BALL_U * max(abs(real(my)), abs(imag(my))))
    ry = max(0.0, prevfloat(prevfloat(b.r / dj) - err))
    return HomotopyContinuation.Certification.CDisk(my, ry)
end
function _scaled_arb_div_inward!(out::HomotopyContinuation.ModelKit.Arblib.Arb, u, dj::Float64, prec::Int)
    A = HomotopyContinuation.ModelKit.Arblib
    m = A.Arb(A.midref(u); prec)
    r = A.Arb(A.Arf(A.radref(u)); prec)
    da = A.Arb(dj; prec)
    md = A.div!(A.Arb(; prec), m, da)
    rd = A.div!(A.Arb(; prec), r, da)
    me = A.Arb(A.Arf(A.radref(md)); prec)
    net = A.sub!(A.Arb(; prec), rd, me)
    lb = A.lbound(A.Arf, net)
    A.set!(out, A.midref(md))
    if lb > 0
        rm = A.Mag()
        A.get_mag_lower!(rm, lb)
        A.add_error!(out, rm)
    end
    return out
end
function _unscale_cert(c::HomotopyContinuation.SolutionCertificate, d::Vector{Float64})
    n = length(d)
    if !c.certified
        return HomotopyContinuation.SolutionCertificate(
            c.index, false, false, c.precision,
            c.solution ./ d, HomotopyContinuation.Certification.CDisk[], HomotopyContinuation.Certification.CDisk[], nothing, nothing
        )
    end
    A = HomotopyContinuation.ModelKit.Arblib
    if c.arb_enclosure !== nothing
        prec = max(c.precision, 64)
        ae_y = A.AcbMatrix(n, 1; prec)
        zt = A.Acb(; prec)
        for j in 1:n
            A.div!(zt, c.arb_enclosure[j, 1], A.Arb(d[j]; prec))
            ae_y[j, 1] = zt
        end
        au_y = nothing
        if c.arb_uniqueness !== nothing
            au_y = A.AcbMatrix(n, 1; prec)
            tr = A.Arb(; prec)
            ti = A.Arb(; prec)
            for j in 1:n
                _scaled_arb_div_inward!(tr, A.realref(c.arb_uniqueness[j, 1]), d[j], prec)
                _scaled_arb_div_inward!(ti, A.imagref(c.arb_uniqueness[j, 1]), d[j], prec)
                au_y[j, 1] = A.Acb(tr, ti; prec)
            end
        end
        enc_y = HomotopyContinuation.Certification.CDisk[HomotopyContinuation.Certification.outer_ball(ae_y[j, 1]) for j in 1:n]
        uniq_y = au_y !== nothing ?
            HomotopyContinuation.Certification.CDisk[HomotopyContinuation.Certification.inner_ball(au_y[j, 1]) for j in 1:n] :
            HomotopyContinuation.Certification.CDisk[_scaled_cball_div_inward(c.uniqueness[j], d[j]) for j in 1:n]
        sol_y = ComplexF64[b.m for b in enc_y]
        return HomotopyContinuation.SolutionCertificate(c.index, true, c.real, c.precision, sol_y, enc_y, uniq_y, ae_y, au_y)
    end
    enc_y = HomotopyContinuation.Certification.CDisk[_scaled_cball_div_outward(c.enclosure[j], d[j]) for j in 1:n]
    uniq_y = HomotopyContinuation.Certification.CDisk[_scaled_cball_div_inward(c.uniqueness[j], d[j]) for j in 1:n]
    sol_y = ComplexF64[b.m for b in enc_y]
    return HomotopyContinuation.SolutionCertificate(c.index, true, c.real, c.precision, sol_y, enc_y, uniq_y, nothing, nothing)
end

HomotopyContinuation.Certification.certify_endpoint!(sc::ScaledCertifyCache, y::AbstractVector, p, index::Int; kwargs...) =
    _unscale_cert(HomotopyContinuation.Certification.certify_endpoint!(sc.inner, sc.d .* y, p, index; kwargs...), sc.d)
function HomotopyContinuation.certify(G::Scaled, ys::AbstractVector{<:AbstractVector}, p = nothing; kwargs...)
    res = HomotopyContinuation.certify(G.F, [G.d .* y for y in ys], p; kwargs...)
    return HomotopyContinuation.CertificationResult(
        HomotopyContinuation.SolutionCertificate[_unscale_cert(c, G.d) for c in res.certificates],
        res.classes, res.undecided
    )
end
