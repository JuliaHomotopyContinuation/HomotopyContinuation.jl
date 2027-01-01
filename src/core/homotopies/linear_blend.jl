# Shared `AbstractLinearBlendHomotopy` protocol (`H(x, c) = (1 - c) F(x) + c G(x)`)
# and boundary fiber `HomotopySliceSystem` (`c = r_e`) for `DuplicateCache`.

##############################################################################
# 1. Shared `AbstractLinearBlendHomotopy` Protocol (`H = (1 - c) F + c G`)
##############################################################################

abstract type AbstractLinearBlendHomotopy <: AbstractHomotopy end

is_chart_homotopy(::AbstractLinearBlendHomotopy) = false
function blend_taylor_buf end
function blend_eval_and_jac! end
function blend_taylor! end

Base.size(H::AbstractLinearBlendHomotopy) = size(H.F)
can_reverse(::AbstractLinearBlendHomotopy) = false
supports_complex_detours(::AbstractLinearBlendHomotopy) = true
homotopy_is_linear_t(::AbstractLinearBlendHomotopy) = true
homotopy_param_dim(::AbstractLinearBlendHomotopy) = 0
homotopy_lu(H::AbstractLinearBlendHomotopy, n::Integer) =
    H.jac_subset_F ? solver_lu(H.F, n) : SolverLU(SplitLU(Int(n)))
homotopy_lu(H::AbstractLinearBlendHomotopy, m::Integer, n::Integer) =
    H.jac_subset_F ? solver_lu(H.F, m, n) :
    (Int(m) > Int(n) ? SolverLU(SplitQR(Int(m), Int(n))) : SolverLU(SplitLU(Int(n))))
allow_batch_schur(H::AbstractLinearBlendHomotopy) = H.jac_subset_F
target_system_and_params(H::AbstractLinearBlendHomotopy) = (H.F, nothing)
slice_system_and_params(H::AbstractLinearBlendHomotopy, r_e::Real) =
    r_e == 0 ? (H.F, nothing) : (HomotopySliceSystem(H, Float64(r_e)), nothing)

function chart_source_system(H::AbstractLinearBlendHomotopy)
    is_chart_homotopy(H) && return nothing
    csys = certifiable(H.F)
    return csys isa ModelKit.InterpretedSystem &&
        ModelKit.analyze_system(csys.system).is_polynomial ? csys.system : nothing
end

# Unified generic-`E` evaluation & Taylor kernel (`E ∈ {ComplexF64, ComplexDF64, ComplexQD,
# ComplexVec{2}, ComplexVec{4}, ComplexVec{8}}`) for all linear-blend homotopies.
# Concrete subtypes only implement `make_homotopy_work`, `homotopy_work_type`, `blend_taylor_buf`,
# `blend_eval_and_jac!`, and `blend_taylor!`.
@inline function homotopy_eval_and_jac_t!(
        u::Vector{E}, U::Matrix{E},
        H::AbstractLinearBlendHomotopy, x::AbstractVector, c::E, omc::E, work
    ) where {E}
    if E <: Complex && iszero(c)
        ModelKit.evaluate_and_jacobian!(u, U, H.F, x, nothing)
        return nothing
    end
    (E <: Complex && iszero(omc)) || ModelKit.evaluate_and_jacobian!(u, U, H.F, x, nothing)
    blend_eval_and_jac!(u, U, H, x, c, omc, work)
    return nothing
end

@inline function homotopy_eval_t!(
        u::Vector{E}, H::AbstractLinearBlendHomotopy,
        x::AbstractVector, c::E, omc::E, work
    ) where {E}
    if E <: Complex && iszero(c)
        ModelKit.evaluate!(u, H.F, x, nothing)
        return nothing
    end
    (E <: Complex && iszero(omc)) || ModelKit.evaluate!(u, H.F, x, nothing)
    blend_eval_and_jac!(u, nothing, H, x, c, omc, work)
    return nothing
end

@inline function homotopy_taylor_t!(
        u::Vector{E}, ::Val{K}, H::AbstractLinearBlendHomotopy,
        tx, c0::E, omc0::E, c1::E, work, incremental::Bool
    ) where {K, E}
    tf = blend_taylor_buf(H, work)
    ModelKit.taylor!(tf, Val(K), H.F, tx, nothing, incremental, false)
    blend_taylor!(u, Val(K), H, tf.data, tx, c0, omc0, c1, work, incremental)
    return nothing
end
@inline homotopy_taylor_t!(
    u::Vector{E}, V::Val{K}, H::AbstractLinearBlendHomotopy,
    tx, c0::E, omc0::E, c1::E, work; incremental::Bool = false
) where {K, E} = homotopy_taylor_t!(u, V, H, tx, c0, omc0, c1, work, incremental)

function can_batch_track(H::AbstractLinearBlendHomotopy, options::TrackerOptions)
    is_chart_homotopy(H) && return false
    F_int = batch_eval_system(H.F)
    F_int === nothing && return false
    options.residual === :double_double && return false
    options.predictor_order == 3 || return false
    m, n = size(F_int)
    return n >= 1 && m == n && (n <= BATCH_MAX_DENSE_N || (H.jac_subset_F && schur_layout(F_int) !== nothing))
end

batch_eval_target(H::AbstractLinearBlendHomotopy) = batch_eval_system(H.F)
batch_scaling(H::AbstractLinearBlendHomotopy) = batch_scaling(H.F)

# A blend that tracks as the parameter homotopy `kernel` on one appended tape. The parameters
# are `c kernel.p + (1 - c) kernel.q`.
abstract type AbstractTapeBlendHomotopy <: AbstractLinearBlendHomotopy end

kernel_homotopy(H::AbstractTapeBlendHomotopy) = H.kernel
worker_kernel(H::AbstractTapeBlendHomotopy) =
    ParameterHomotopy(_fork_interpreted(H.kernel.F), H.kernel.p, H.kernel.q)
homotopy_lu(H::AbstractTapeBlendHomotopy, n::Integer) =
    H.jac_subset_F ? solver_lu(H.kernel.F, n) : SolverLU(SplitLU(Int(n)))
homotopy_lu(H::AbstractTapeBlendHomotopy, m::Integer, n::Integer) =
    H.jac_subset_F ? solver_lu(H.kernel.F, m, n) :
    (Int(m) > Int(n) ? SolverLU(SplitQR(Int(m), Int(n))) : SolverLU(SplitLU(Int(n))))

# Direct evaluation with a `ChordSegment`. The tracker runs the kernel homotopy instead.
make_homotopy_work(::Type{E}, H::AbstractTapeBlendHomotopy) where {E} =
    ModelKit.TaylorVector{2}(E, length(H.kernel.p))
@inline homotopy_work_type(::Type{E}, ::Type{<:AbstractTapeBlendHomotopy}) where {E} =
    ModelKit.TaylorVector{2, E}
function _blend_parameters!(work::ModelKit.TaylorVector{2, E}, H::AbstractTapeBlendHomotopy, c::E, omc::E, dc::E) where {E}
    K, tp = H.kernel, work.data
    for i in eachindex(K.p)
        p, q = convert(E, K.p[i]), convert(E, K.q[i])
        tp[1, i], tp[2, i] = c * p + omc * q, dc * p - dc * q
    end
    return tp
end
function homotopy_eval_and_jac_t!(
        u::Vector{E}, U::Matrix{E}, H::AbstractTapeBlendHomotopy, x::AbstractVector, c::E, omc::E, work
    ) where {E}
    tp = _blend_parameters!(work, H, c, omc, zero(E))
    ModelKit.evaluate_and_jacobian!(u, U, H.kernel.F, x, view(tp, 1, :))
    return nothing
end
function homotopy_eval_t!(
        u::Vector{E}, H::AbstractTapeBlendHomotopy, x::AbstractVector, c::E, omc::E, work
    ) where {E}
    tp = _blend_parameters!(work, H, c, omc, zero(E))
    ModelKit.evaluate!(u, H.kernel.F, x, view(tp, 1, :))
    return nothing
end
@inline function homotopy_taylor_t!(
        u::Vector{E}, ::Val{K}, H::AbstractTapeBlendHomotopy, tx, c0::E, omc0::E, c1::E, work, incremental::Bool
    ) where {K, E}
    _blend_parameters!(work, H, c0, omc0, c1)
    ModelKit.taylor!(u, Val(K), H.kernel.F, tx, work, incremental, true)
    return nothing
end

##############################################################################
# 2. Boundary Fiber `HomotopySliceSystem` (`c = r_e`) for `DuplicateCache`
##############################################################################

"""
    HomotopySliceSystem(H, r_e)

Fixed-time fiber `x ↦ H(x, r_e)` of any non-parametric `AbstractHomotopy`, used by
[`slice_system_and_params`](@ref) so boundary duplicate detection refines endpoints in
double-double precision on the exact `c = r_e` homotopy fiber rather than `c = 0`.
"""
struct HomotopySliceSystem{H <: AbstractHomotopy, Seg}
    H::H
    r_e::Float64
    seg::Seg
    dd_buf::DDResidualBuf
end

function HomotopySliceSystem(H::AbstractHomotopy, r_e::Real)
    Hs = solver_homotopy(H)
    m, n = size(Hs)
    seg = make_segment(Hs)
    set_segment!(seg, Hs, 1.0, 0.0)
    set_remaining!(seg, Hs, Float64(r_e))
    ddb = DDResidualBuf(Hs, m, n)
    return HomotopySliceSystem(Hs, Float64(r_e), seg, ddb)
end

Base.size(S::HomotopySliceSystem) = size(S.H)
Base.size(S::HomotopySliceSystem, d::Integer) = size(S.H)[d]
ModelKit.parameters(::HomotopySliceSystem) = ModelKit.Variable[]
ModelKit.nparameters(::HomotopySliceSystem) = 0
solver_lu(S::HomotopySliceSystem, n::Integer) = homotopy_lu(S.H, n)
solver_lu(S::HomotopySliceSystem, m::Integer, n::Integer) = homotopy_lu(S.H, m, n)
certifiable(::HomotopySliceSystem) = nothing
worker_system(S::HomotopySliceSystem) = HomotopySliceSystem(worker_homotopy(S.H), S.r_e)

function ModelKit.evaluate_and_jacobian!(
        u, U, S::HomotopySliceSystem,
        x::AbstractVector{ComplexF64}, p = nothing
    )
    homotopy_eval_and_jac!(u, U, S.H, S.seg, x, S.r_e, nothing)
    return nothing
end

function ModelKit.evaluate!(
        u, S::HomotopySliceSystem,
        x::AbstractVector{ComplexF64}, p = nothing
    )
    homotopy_eval!(u, S.H, S.seg, x, S.r_e, nothing)
    return u
end

function ModelKit.evaluate!(
        u, S::HomotopySliceSystem,
        x::AbstractVector{ComplexDF64}, p = nothing
    )
    homotopy_eval!(u, S.H, S.seg, x, S.r_e, S.dd_buf)
    return u
end

# Default target & boundary-slice fiber for any custom `AbstractHomotopy` without
# a symbolic target system (enables `DuplicateCache`, `Endgame`, and `solve` out of the box).
target_system_and_params(H::AbstractHomotopy) = (HomotopySliceSystem(H, 0.0), nothing)
slice_system_and_params(H::AbstractHomotopy, r_e::Real) =
    r_e == 0 ? target_system_and_params(H) : (HomotopySliceSystem(H, Float64(r_e)), nothing)
