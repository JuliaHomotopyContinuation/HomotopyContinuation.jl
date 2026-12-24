# WP-SS4 (Part 3): Stage-2 CoefficientHomotopy with Full Weighted/Multi-Projective Charts & 8-Wide SIMD.

##############################################################################
# 6. Stage-2 `CoefficientHomotopy`: H(y, c) = (1 - c) F̃(y) + c G̃(y)
##############################################################################

struct _CoeffExtendedAux{E}
    tf::ModelKit.TaylorVector{4,E}
    tg::ModelKit.TaylorVector{4,E}
    uG::Vector{E}
    UG::Matrix{E}
end

mutable struct _CoeffBatchBuf
    c8::ComplexVec8
    omc8::ComplexVec8
    dc8::ComplexVec8
    tf8::ModelKit.TaylorVector{4,ComplexVec8}
    tg8::ModelKit.TaylorVector{4,ComplexVec8}
    uG8::Vector{ComplexVec8}
    UG8::Matrix{ComplexVec8}
end

"""
    CoefficientHomotopy(F, G)

Linear-in-`c` coefficient homotopy `H(y, c) = (1 - c) F(y) + c G(y)` (`c: 1 → 0`), used
as Stage 2 of the two-stage polyhedral homotopy. Because `supp(G_i) \\ {0} ≡ supp(F_i) \\ {0}`,
supports full unrestricted weighted and multi-projective `ChartSpec` compactifications,
8-wide `ComplexVec8` SIMD batch tracking, and zero-allocation `DD`/`QD` rungs.
"""
mutable struct CoefficientHomotopy{SF,SG} <: AbstractLinearBlendHomotopy
    F::SF
    G::SG
    jac_subset_F::Bool
    tf_f64::ModelKit.TaylorVector{4,ComplexF64}
    tg_f64::ModelKit.TaylorVector{4,ComplexF64}
    uG_f64::Vector{ComplexF64}
    UG_f64::Matrix{ComplexF64}
    batch::Union{Nothing,_CoeffBatchBuf}
end

function _coeff_jac_subset_F(F, G::ModelKit.InterpretedSystem)
    F isa ModelKit.InterpretedSystem || return false
    rv_F = ModelKit.analyze_system(F.system).row_vars
    rv_G = ModelKit.analyze_system(G.system).row_vars
    length(rv_F) == length(rv_G) || return false
    @inbounds for i in eachindex(rv_G)
        rvi = rv_F[i]
        for v in rv_G[i]
            v in rvi || return false
        end
    end
    true
end

function CoefficientHomotopy(
    F::ModelKit.InterpretedSystem,
    G::ModelKit.InterpretedSystem,
)
    m, n = size(F)
    size(G) == (m, n) || throw(DimensionMismatch("F ($(size(F))) and G ($(size(G))) must have identical sizes"))
    CoefficientHomotopy(F, G, _coeff_jac_subset_F(F, G),
        ModelKit.TaylorVector{4}(ComplexF64, m),
        ModelKit.TaylorVector{4}(ComplexF64, m),
        zeros(ComplexF64, m),
        zeros(ComplexF64, m, n),
        nothing)
end

function worker_homotopy(H::CoefficientHomotopy)
    m, n = size(H.F)
    CoefficientHomotopy(worker_system(H.F), worker_system(H.G), H.jac_subset_F,
        ModelKit.TaylorVector{4}(ComplexF64, m),
        ModelKit.TaylorVector{4}(ComplexF64, m),
        zeros(ComplexF64, m),
        zeros(ComplexF64, m, n),
        nothing)
end

function make_extended_aux(::Type{E}, H::CoefficientHomotopy) where {E}
    m, n = size(H.F)
    _CoeffExtendedAux{E}(
        ModelKit.TaylorVector{4}(E, m),
        ModelKit.TaylorVector{4}(E, m),
        zeros(E, m),
        zeros(E, m, n),
    )
end

@inline _blend_ext_aux(::Type{E}, ::CoefficientHomotopy, B) where {E} =
    B.aux::_CoeffExtendedAux{E}
@inline _blend_tf(::CoefficientHomotopy, aux) = aux.tf
@inline _blend_batch_buf(H::CoefficientHomotopy) = H.batch::_CoeffBatchBuf
@inline _coeff_g_bufs(H::CoefficientHomotopy, ::Nothing) = (H.uG_f64, H.UG_f64)
@inline _coeff_g_bufs(::CoefficientHomotopy, aux::_CoeffExtendedAux) = (aux.uG, aux.UG)
@inline _coeff_g_bufs(::CoefficientHomotopy, B::_CoeffBatchBuf) = (B.uG8, B.UG8)
@inline _coeff_tg_buf(H::CoefficientHomotopy, ::Nothing) = H.tg_f64
@inline _coeff_tg_buf(::CoefficientHomotopy, aux::_CoeffExtendedAux) = aux.tg
@inline _coeff_tg_buf(::CoefficientHomotopy, B::_CoeffBatchBuf) = B.tg8

function chart_homotopy(H::CoefficientHomotopy, spec::ChartSpec,
        F_chart::ModelKit.InterpretedSystem)
    f_res = _build_chart_system_with_degs(H.F.system, spec)
    g_res = _build_chart_system_with_degs(H.G.system, spec)
    (f_res === nothing || g_res === nothing) && return nothing
    _, degs_F = f_res
    G_csys, degs_G = g_res
    # Ensure F_chart and G_chart clear identical pivot powers z_{p_g}^{d_{i,g}} on every equation
    # (guards against symbolic top-degree cancellations in an unexpanded user DAG for F).
    zvars = ModelKit.variables(G_csys)
    G_eqs = copy(ModelKit.expressions(G_csys))
    changed = false
    for i in eachindex(G_eqs)
        for g in eachindex(spec.pivots)
            diff = degs_F[i][g] - degs_G[i][g]
            diff < 0 && return nothing
            if diff > 0
                zp = ModelKit.Expression(zvars[spec.pivots[g]])
                G_eqs[i] = diff == 1 ? G_eqs[i] * zp : G_eqs[i] * zp^diff
                changed = true
            end
        end
    end
    G_sys_final = changed ? ModelKit.System(G_eqs, zvars, ModelKit.parameters(G_csys)) : G_csys
    CoefficientHomotopy(F_chart, ModelKit.InterpretedSystem(G_sys_final))
end

@inline function _blend_eval_and_jac!(u, U, H::CoefficientHomotopy, x, c, omc, aux)
    T = typeof(c)
    if T <: Complex && iszero(c)
        return nothing
    end
    if T <: Complex && iszero(omc)
        if isone(c)
            if U === nothing
                ModelKit.evaluate!(u, H.G, x, nothing)
            else
                ModelKit.evaluate_and_jacobian!(u, U, H.G, x, nothing)
            end
            return nothing
        end
        uG, UG = _coeff_g_bufs(H, aux)
        if U === nothing
            ModelKit.evaluate!(uG, H.G, x, nothing)
        else
            ModelKit.evaluate_and_jacobian!(uG, UG, H.G, x, nothing)
            @inbounds for idx in eachindex(U)
                U[idx] = c * UG[idx]
            end
        end
        @inbounds for i in eachindex(u)
            u[i] = c * uG[i]
        end
        return nothing
    end
    uG, UG = _coeff_g_bufs(H, aux)
    if U === nothing
        ModelKit.evaluate!(uG, H.G, x, nothing)
    else
        ModelKit.evaluate_and_jacobian!(uG, UG, H.G, x, nothing)
        if T === ComplexF64 && imag(omc) == 0.0 && imag(c) == 0.0
            so, sc = real(omc), real(c)
            @inbounds for idx in eachindex(U)
                a = U[idx]; b = UG[idx]
                U[idx] = ComplexF64(muladd(so, real(a), sc * real(b)),
                    muladd(so, imag(a), sc * imag(b)))
            end
        else
            @inbounds for idx in eachindex(U)
                U[idx] = omc * U[idx] + c * UG[idx]
            end
        end
    end
    if T === ComplexF64 && imag(omc) == 0.0 && imag(c) == 0.0
        so, sc = real(omc), real(c)
        @inbounds for i in eachindex(u)
            a = u[i]; b = uG[i]
            u[i] = ComplexF64(muladd(so, real(a), sc * real(b)),
                muladd(so, imag(a), sc * imag(b)))
        end
    else
        @inbounds for i in eachindex(u)
            u[i] = omc * u[i] + c * uG[i]
        end
    end
    nothing
end

@inline function _blend_taylor!(u, ::Val{K}, H::CoefficientHomotopy, tf, tx, c0, omc0, c1, aux;
        incremental::Bool = false) where {K}
    tg_v = _coeff_tg_buf(H, aux)
    ModelKit.taylor!(tg_v, Val(K), H.G, tx, nothing; incremental, assign_highest_order_only = false)
    tg = tg_v.data
    @inbounds for i in eachindex(u)
        u[i] = omc0 * tf[K + 1, i] + c0 * tg[K + 1, i] + c1 * (tg[K, i] - tf[K, i])
    end
    nothing
end

function init_batch_homotopy!(::BatchWorkspace, H::CoefficientHomotopy)
    if H.batch === nothing
        m, n = size(H.F)
        z = zero(ComplexVec8)
        H.batch = _CoeffBatchBuf(z, z, z,
            ModelKit.TaylorVector{4}(ComplexVec8, m),
            ModelKit.TaylorVector{4}(ComplexVec8, m),
            fill(z, m),
            fill(z, m, n))
    end
    nothing
end

export StraightLineHomotopy
"""
    StraightLineHomotopy(G::System, F::System; gamma = 1)

The homotopy `H(x, t) = γ t G(x) + (1 - t) F(x)` from the start system `G` at `t = 1` to the target
system `F` at `t = 0`. The result is a [`CoefficientHomotopy`](@ref).

```julia
@var x y
F = System([x^2 + y^2 - 3, 2x^2 + 0.5x*y + 3y^2 - 2])
G = System(im * [x^2 - 1, y^2 - 1])
T = Tracker(StraightLineHomotopy(G, F))
results = track.(T, [[1, 1], [-1, 1], [1, -1], [-1, -1]])
```
"""
function StraightLineHomotopy(G, F; gamma::Number = 1, compile = nothing)
    isnothing(compile) || _legacy_compile(compile, :StraightLineHomotopy)
    g, f = _unwrap_modelkit_system(G), _unwrap_modelkit_system(F)
    g.variables == f.variables || throw(ArgumentError("the systems have different variables"))
    isempty(g.parameters) && isempty(f.parameters) ||
        throw(ArgumentError("fix the parameters with fix_parameters first"))
    isfinite(gamma) && !iszero(gamma) || throw(ArgumentError("expected a finite nonzero gamma"))
    isone(gamma) || (g = System(gamma .* ModelKit.inline_defs(g), g.variables))
    CoefficientHomotopy(InterpretedSystem(f), InterpretedSystem(g))
end
