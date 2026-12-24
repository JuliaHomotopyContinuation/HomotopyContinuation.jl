# Unified tagged non-parametric homotopy and segment wrappers (`SolverHomotopy`, `SolverSeg`),
# mirroring `SolverLU` (`banded_lu.jl`) and `BatchSolverLU` (`batch_qr.jl`).
#
# Wraps the 8 built-in `InterpretedSystem`-target homotopies so `Tracker`, `BatchWorkspace`,
# `Endgame`, `ChartBundle`, `HomotopySliceSystem`, `DuplicateCache`, `_SolverPool`, and the
# entire `solve` pipeline compile ONCE instead of 8× across built-in homotopy types, while
# keeping custom user `AbstractSolverHomotopy` subtypes untouched via `solver_homotopy(H) = H`.

const SH_PARAM = UInt8(1)
const SH_TD = UInt8(2)
const SH_MH = UInt8(3)
const SH_COEFF = UInt8(4)
const SH_EXTR = UInt8(5)
const SH_INTR = UInt8(6)
const SH_PROJ = UInt8(7)

const _ParamIntH = ParameterHomotopy{ModelKit.InterpretedSystem}
const _TDIntH = TotalDegreeHomotopy{ModelKit.InterpretedSystem}
const _MHIntH = MultiHomogeneousHomotopy{ModelKit.InterpretedSystem}
const _CoeffIntH = CoefficientHomotopy{ModelKit.InterpretedSystem, ModelKit.InterpretedSystem}

const _SH_ALL = (
    (:SH_PARAM, :param, :_ParamIntH, :param, :SegmentState),
    (:SH_TD, :td, :_TDIntH, :chord, :ChordSegment),
    (:SH_MH, :mh, :_MHIntH, :chord, :ChordSegment),
    (:SH_COEFF, :coeff, :_CoeffIntH, :chord, :ChordSegment),
    (:SH_EXTR, :extr, :ExtrinsicSubspaceHomotopy, :chord, :ChordSegment),
    (:SH_INTR, :intr, :IntrinsicSubspaceHomotopy, :chord, :ChordSegment),
    (:SH_PROJ, :proj, :IntrinsicSubspaceProjectiveHomotopy, :chord, :ChordSegment),
)
const _SH_NONPARAM = _SH_ALL[2:end]
const _SH_LIN_START = _SH_ALL[2:4]
const _SH_SUBSPACE = _SH_ALL[5:7]
const _SH_CHARTS = (_SH_ALL[1], _SH_ALL[2], _SH_ALL[3], _SH_ALL[4])

mutable struct SolverHomotopy <: AbstractSolverHomotopy
    const tag::UInt8
    const param::Union{Nothing, _ParamIntH}
    const td::Union{Nothing, _TDIntH}
    const mh::Union{Nothing, _MHIntH}
    const coeff::Union{Nothing, _CoeffIntH}
    const extr::Union{Nothing, ExtrinsicSubspaceHomotopy}
    const intr::Union{Nothing, IntrinsicSubspaceHomotopy}
    const proj::Union{Nothing, IntrinsicSubspaceProjectiveHomotopy}
end

SolverHomotopy(H::SolverHomotopy) = H
@inline solver_homotopy(H::SolverHomotopy) = H

for (idx, (tag_sym, _, T_sym, _, _)) in enumerate(_SH_ALL)
    args = Any[i == idx ? :H : :nothing for i in 1:length(_SH_ALL)]
    @eval begin
        SolverHomotopy(H::$T_sym) = SolverHomotopy($tag_sym, $(args...))
        @inline solver_homotopy(H::$T_sym) = SolverHomotopy(H)
    end
end

# Build an `if t == TAG ... elseif ... else ... end` chain over `variants`.
Base.@nospecializeinfer function _sh_switch(
        @nospecialize(variants), @nospecialize(branch_fn);
        @nospecialize(default = nothing)
    )
    n = length(variants)
    expr = default === nothing ? branch_fn(variants[n]) : default
    hi = default === nothing ? n - 1 : n
    for i in hi:-1:1
        tag_sym = variants[i][1]
        expr = Expr(:if, :(t == $tag_sym), branch_fn(variants[i]), expr)
    end
    expr
end

_sh_h(v) = :((H.$(v[2]))::$(v[3]))
_sh_s(v) = :((S.$(v[4]))::$(v[5]))

const SEG_PARAM = UInt8(1)
const SEG_CHORD = UInt8(2)

mutable struct SolverSeg
    tag::UInt8
    seg::Tuple{ComplexF64, ComplexF64}
    param::Union{Nothing, SegmentState}
    chord::Union{Nothing, ChordSegment}
end

SolverSeg(s::SegmentState) = SolverSeg(SEG_PARAM, s.seg, s, nothing)
SolverSeg(s::ChordSegment) = SolverSeg(SEG_CHORD, s.seg, nothing, s)
@inline _set_restart!(S::SolverSeg, H::ParameterHomotopy, anchor) =
    _set_restart!(S.param::SegmentState, H, anchor)
@inline _segment_ends_at_target(S::SolverSeg) =
    S.tag == SEG_PARAM ? _segment_ends_at_target(S.param::SegmentState) : S.seg[2] == 0

_start_data(H::SolverHomotopy) = _start_data(unwrap_homotopy(H))

# ---------------------------------------------------------------------------
# Structural, lifecycle, segment, LU, target & batch hooks
# ---------------------------------------------------------------------------
@eval function unwrap_homotopy(H::SolverHomotopy)
    t = H.tag
    $(_sh_switch(_SH_ALL, _sh_h))
end

@eval @inline function Base.size(H::SolverHomotopy)
    t = H.tag
    $(_sh_switch(_SH_ALL, v -> :(size($(_sh_h(v))))))
end

@eval @inline function has_worker_homotopy(H::SolverHomotopy)
    t = H.tag
    $(_sh_switch(_SH_ALL, v -> :(has_worker_homotopy($(_sh_h(v))))))
end

const _SH_CORE = _SH_ALL[1:4]

@eval @noinline function _sh_worker_subspace(H::SolverHomotopy)::SolverHomotopy
    t = H.tag
    $(_sh_switch(_SH_SUBSPACE, v -> :(SolverHomotopy(worker_homotopy($(_sh_h(v)))))))
end

@eval @noinline function worker_homotopy(H::SolverHomotopy)::SolverHomotopy
    t = H.tag
    return if t <= SH_COEFF
        $(_sh_switch(_SH_CORE, v -> :(SolverHomotopy(worker_homotopy($(_sh_h(v)))))))
    else
        Base.inferencebarrier(_sh_worker_subspace)(H)::SolverHomotopy
    end
end

@inline can_reverse(H::SolverHomotopy) = H.tag == SH_PARAM
@noinline function Base.reverse(H::SolverHomotopy)::SolverHomotopy
    H.tag == SH_PARAM && return SolverHomotopy(reverse(H.param::_ParamIntH))
    throw(MethodError(reverse, (unwrap_homotopy(H),)))
end

@inline function supports_complex_detours(H::SolverHomotopy)
    H.tag == SH_PARAM && return supports_complex_detours(H.param::_ParamIntH)
    return true
end

@inline function homotopy_is_linear_t(H::SolverHomotopy)
    t = H.tag
    t == SH_PARAM && return homotopy_is_linear_t(H.param::_ParamIntH)
    return !(t == SH_EXTR || t == SH_INTR || t == SH_PROJ)
end

@inline homotopy_param_dim(H::SolverHomotopy) =
    H.tag == SH_PARAM ? homotopy_param_dim(H.param::_ParamIntH) : 0
_can_probe(H::SolverHomotopy) = _can_probe(unwrap_homotopy(H))
_probe_inputs(H::SolverHomotopy, S::SolverSeg) =
    _probe_inputs(H.param::_ParamIntH, S.param::SegmentState)
@inline _is_param_homotopy(H::SolverHomotopy) = H.tag == SH_PARAM
@inline _keep_batch_tail(H::SolverHomotopy) =
    H.tag == SH_PARAM && _keep_batch_tail(H.param::_ParamIntH)
@inline _is_geo_param(H::SolverHomotopy) =
    H.tag == SH_PARAM && (H.param::_ParamIntH).path === :geometric
@inline _is_curved_param(H::SolverHomotopy) =
    H.tag == SH_PARAM && _is_curved_param(H.param::_ParamIntH)
@inline _is_solver_homotopy(::SolverHomotopy) = true
@inline _has_reuse_homotopy_eval(::SolverHomotopy) = true

function retarget_homotopy!(H::SolverHomotopy, p::AbstractVector, q::AbstractVector)
    H.tag == SH_PARAM || throw(ArgumentError("retarget_homotopy! requires ParameterHomotopy"))
    retarget_homotopy!(H.param::_ParamIntH, p, q)
    return H
end

parameters_at(H::SolverHomotopy, r) = parameters_at(H.param::_ParamIntH, r)
parameters_at_ext(H::SolverHomotopy, r::Real) = parameters_at_ext(H.param::_ParamIntH, r)

@noinline function make_segment(H::SolverHomotopy)::SolverSeg
    return H.tag == SH_PARAM ? SolverSeg(make_segment(H.param::_ParamIntH)) : SolverSeg(make_chord_segment())
end

@noinline function set_segment!(S::SolverSeg, H::SolverHomotopy, ca::Number, cb::Number)
    s = H.tag == SH_PARAM ?
        set_segment!(S.param::SegmentState, H.param::_ParamIntH, ca, cb) :
        set_segment!(S.chord::ChordSegment, H, ca, cb)
    S.seg = s.seg
    return S
end
@inline set_segment!(S::SolverSeg, H::AbstractSolverHomotopy, ca::Number, cb::Number) =
    set_segment!(S, solver_homotopy(H), ca, cb)

@noinline function set_remaining!(S::SolverSeg, H::SolverHomotopy, at)
    if H.tag == SH_PARAM
        set_remaining!(S.param::SegmentState, H.param::_ParamIntH, at)
    else
        set_remaining!(S.chord::ChordSegment, H, at)
    end
    return S
end
@inline set_remaining!(S::SolverSeg, H::AbstractSolverHomotopy, at) =
    set_remaining!(S, solver_homotopy(H), at)

_extended_log_ratios(::Type{E}, H::SolverHomotopy) where {E} =
    H.tag == SH_PARAM ? _extended_log_ratios(E, H.param::_ParamIntH) : E[]
_update_ext_log_ratios!(L::Vector{E}, H::SolverHomotopy) where {E} =
    (H.tag == SH_PARAM && _update_ext_log_ratios!(L, H.param::_ParamIntH); L)

struct _SolverExtAux{E}
    td::Union{Nothing, ModelKit.TaylorVector{4, E}}
    mh::Union{Nothing, _MHExtendedAux{E}}
    coeff::Union{Nothing, _CoeffExtendedAux{E}}
    sub::Union{Nothing, _SubspaceExtAux{E}}
end

extended_aux_type(::Type{E}, ::Type{SolverHomotopy}) where {E} = _SolverExtAux{E}
@inline _unwrap_td_aux(::Type{E}, aux::_SolverExtAux{E}) where {E} =
    aux.td::ModelKit.TaylorVector{4, E}
@inline _unwrap_mh_aux(::Type{E}, aux::_SolverExtAux{E}) where {E} =
    aux.mh::_MHExtendedAux{E}
@inline _unwrap_coeff_aux(::Type{E}, aux::_SolverExtAux{E}) where {E} =
    aux.coeff::_CoeffExtendedAux{E}
@inline _unwrap_sub_aux(::Type{E}, aux::_SolverExtAux{E}) where {E} =
    aux.sub::_SubspaceExtAux{E}

@eval @noinline function _sh_make_ext_aux_subspace(::Type{E}, H::SolverHomotopy) where {E}
    t = H.tag
    $(_sh_switch(_SH_SUBSPACE, v -> :(make_extended_aux(E, $(_sh_h(v))))))
end

@noinline function make_extended_aux(::Type{E}, H::SolverHomotopy) where {E}
    t = H.tag
    t == SH_PARAM && return _SolverExtAux{E}(nothing, nothing, nothing, nothing)
    t == SH_TD && return _SolverExtAux{E}(make_extended_aux(E, H.td::_TDIntH), nothing, nothing, nothing)
    t == SH_MH && return _SolverExtAux{E}(nothing, make_extended_aux(E, H.mh::_MHIntH), nothing, nothing)
    t == SH_COEFF && return _SolverExtAux{E}(nothing, nothing, make_extended_aux(E, H.coeff::_CoeffIntH), nothing)
    return _SolverExtAux{E}(
        nothing, nothing, nothing,
        Base.inferencebarrier(_sh_make_ext_aux_subspace)(E, H)::_SubspaceExtAux{E}
    )
end

# ---------------------------------------------------------------------------
# Multi-precision evaluation & Taylor hooks (zero-allocation, @noinline + inferencebarriers)
# ---------------------------------------------------------------------------
@inline _sh_subspace(H::SolverHomotopy) =
    H.tag == SH_EXTR ? (H.extr::ExtrinsicSubspaceHomotopy) :
    H.tag == SH_INTR ? (H.intr::IntrinsicSubspaceHomotopy) :
    (H.proj::IntrinsicSubspaceProjectiveHomotopy)

@noinline function _subspace_eval_f64!(
        u::Vector{ComplexF64}, U::Union{Nothing, Matrix{ComplexF64}},
        H::AbstractSubspaceHomotopy, Sc::ChordSegment, x::AbstractVector, reuse_at::Bool
    )
    # A chord correction changes x but keeps the frame from the last Jacobian.
    if !reuse_at
        M_cos, M_sin, Θ, off0, off1 = _subspace_frame_data(H)
        _eval_subspace_frame!(H.work, M_cos, M_sin, Θ, off0, off1, Sc.c, H.arc_alpha, _subspace_row_wise(H))
    end
    if U === nothing
        _subspace_eval!(u, H, x, H.work)
    else
        _subspace_eval_and_jac!(u, U, H, x, H.work)
    end
    return nothing
end

@eval @noinline function homotopy_eval_and_jac!(
        u::Vector{ComplexF64}, U::Matrix{ComplexF64},
        H::SolverHomotopy, S::SolverSeg, x::AbstractVector, at, ::Nothing = nothing;
        reuse_at::Bool = false
    )
    t = H.tag
    if t == SH_PARAM
        homotopy_eval_and_jac!(u, U, H.param::_ParamIntH, S.param::SegmentState, x, at, nothing; reuse_at)
    elseif t <= SH_COEFF
        $(_sh_switch(_SH_LIN_START, v -> :(homotopy_eval_and_jac!(u, U, $(_sh_h(v)), $(_sh_s(v)), x, at, nothing))))
    else
        Sc = S.chord::ChordSegment
        set_remaining!(Sc, H, at)
        Hs = _sh_subspace(H)
        Base.inferencebarrier(_subspace_eval_f64!)(u, U, Hs, Sc, x, false)
    end
    return nothing
end

# Cold-path extended-precision dispatch for non-ParameterHomotopy variants behind
# `Base.inferencebarrier` so precompilation compiles DD/QD kernels only for ParameterHomotopy.
@eval @noinline function _ext_homotopy_eval_and_jac_subspace!(
        u::Vector{E}, U::Matrix{E},
        H::SolverHomotopy, S::SolverSeg, x::Vector{E}, at_arg, B::Extended{E}
    ) where {E}
    at = at_arg === nothing ? B.at_f64 : at_arg
    t = H.tag
    $(_sh_switch(_SH_SUBSPACE, v -> :(homotopy_eval_and_jac!(u, U, $(_sh_h(v)), $(_sh_s(v)), x, at, B))))
    return nothing
end

@eval @noinline function _ext_homotopy_eval_and_jac_other!(
        u::Vector{E}, U::Matrix{E},
        H::SolverHomotopy, S::SolverSeg, x::Vector{E}, at_arg, B::Extended{E}
    ) where {E}
    t = H.tag
    if t <= SH_COEFF
        at = at_arg === nothing ? B.at_f64 : at_arg
        $(_sh_switch(_SH_LIN_START, v -> :(homotopy_eval_and_jac!(u, U, $(_sh_h(v)), $(_sh_s(v)), x, at, B))))
    else
        Base.inferencebarrier(_ext_homotopy_eval_and_jac_subspace!)(u, U, H, S, x, at_arg, B)
    end
    return nothing
end

@noinline function homotopy_eval_and_jac!(
        u::Vector{E}, U::Matrix{E},
        H::SolverHomotopy, S::SolverSeg, x::Vector{E}, at, B::Extended{E};
        reuse_at::Bool = false
    ) where {E}
    if H.tag == SH_PARAM
        homotopy_eval_and_jac!(u, U, H.param::_ParamIntH, S.param::SegmentState, x, at, B; reuse_at)
    elseif at isa Float64
        B.at_f64 = at
        Base.inferencebarrier(_ext_homotopy_eval_and_jac_other!)(u, U, H, S, x, nothing, B)
    else
        Base.inferencebarrier(_ext_homotopy_eval_and_jac_other!)(u, U, H, S, x, at, B)
    end
    return nothing
end

@inline _homotopy_eval_and_jac!(
    u::Vector{ComplexF64}, U::Matrix{ComplexF64},
    H::SolverHomotopy, S::SolverSeg, x::AbstractVector, at, ::Nothing, reuse_at::Bool
) =
    homotopy_eval_and_jac!(u, U, H, S, x, at, nothing; reuse_at)
@inline _homotopy_eval_and_jac!(
    u::Vector{E}, U::Matrix{E},
    H::SolverHomotopy, S::SolverSeg, x::Vector{E}, at, B::Extended{E}, reuse_at::Bool
) where {E} =
    homotopy_eval_and_jac!(u, U, H, S, x, at, B; reuse_at)

@eval @noinline function homotopy_eval!(
        u::Vector{ComplexF64}, H::SolverHomotopy, S::SolverSeg,
        x::AbstractVector, at, ::Nothing = nothing; reuse_at::Bool = false
    )
    t = H.tag
    if t == SH_PARAM
        Hp = H.param::_ParamIntH; Sp = S.param::SegmentState
        reuse_at || set_remaining!(Sp, Hp, at)
        ModelKit.evaluate!(u, Hp.F, x, Sp.pt)
    elseif t <= SH_COEFF
        $(
            _sh_switch(
                _SH_LIN_START,
                v -> :(homotopy_eval!(u, $(_sh_h(v)), $(_sh_s(v)), x, at, nothing; reuse_at))
            )
        )
    else
        Sc = S.chord::ChordSegment
        reuse_at || set_remaining!(Sc, H, at)
        Base.inferencebarrier(_subspace_eval_f64!)(u, nothing, _sh_subspace(H), Sc, x, reuse_at)
    end
    return nothing
end

@eval @noinline function _dd_homotopy_eval_subspace!(
        u::Vector{ComplexDF64}, H::SolverHomotopy,
        S::SolverSeg, x::Vector{ComplexDF64}, at_arg, B::DDResidualBuf, reuse_at::Bool
    )
    at = at_arg === nothing ? B.at_f64 : at_arg
    t = H.tag
    $(_sh_switch(_SH_SUBSPACE, v -> :(homotopy_eval!(u, $(_sh_h(v)), $(_sh_s(v)), x, at, B; reuse_at))))
    return nothing
end

@eval @noinline function _dd_homotopy_eval_other!(
        u::Vector{ComplexDF64}, H::SolverHomotopy,
        S::SolverSeg, x::Vector{ComplexDF64}, at_arg, B::DDResidualBuf, reuse_at::Bool
    )
    t = H.tag
    if t <= SH_COEFF
        at = at_arg === nothing ? B.at_f64 : at_arg
        $(_sh_switch(_SH_LIN_START, v -> :(homotopy_eval!(u, $(_sh_h(v)), $(_sh_s(v)), x, at, B; reuse_at))))
    else
        Base.inferencebarrier(_dd_homotopy_eval_subspace!)(u, H, S, x, at_arg, B, reuse_at)
    end
    return nothing
end

@noinline function homotopy_eval!(
        u::Vector{ComplexDF64}, H::SolverHomotopy, S::SolverSeg,
        x::Vector{ComplexDF64}, at, B::DDResidualBuf; reuse_at::Bool = false
    )
    if H.tag == SH_PARAM
        homotopy_eval!(u, H.param::_ParamIntH, S.param::SegmentState, x, at, B; reuse_at)
    elseif at isa Float64
        B.at_f64 = at
        Base.inferencebarrier(_dd_homotopy_eval_other!)(u, H, S, x, nothing, B, reuse_at)
    else
        Base.inferencebarrier(_dd_homotopy_eval_other!)(u, H, S, x, at, B, reuse_at)
    end
    return nothing
end

@eval @noinline function _ext_homotopy_eval_subspace!(
        u::Vector{E}, H::SolverHomotopy, S::SolverSeg,
        x::Vector{E}, at_arg, B::Extended{E}, reuse_at::Bool
    ) where {E}
    at = at_arg === nothing ? B.at_f64 : at_arg
    t = H.tag
    $(_sh_switch(_SH_SUBSPACE, v -> :(homotopy_eval!(u, $(_sh_h(v)), $(_sh_s(v)), x, at, B; reuse_at))))
    return nothing
end

@eval @noinline function _ext_homotopy_eval_other!(
        u::Vector{E}, H::SolverHomotopy, S::SolverSeg,
        x::Vector{E}, at_arg, B::Extended{E}, reuse_at::Bool
    ) where {E}
    t = H.tag
    if t <= SH_COEFF
        at = at_arg === nothing ? B.at_f64 : at_arg
        $(_sh_switch(_SH_LIN_START, v -> :(homotopy_eval!(u, $(_sh_h(v)), $(_sh_s(v)), x, at, B; reuse_at))))
    else
        Base.inferencebarrier(_ext_homotopy_eval_subspace!)(u, H, S, x, at_arg, B, reuse_at)
    end
    return nothing
end

@noinline function homotopy_eval!(
        u::Vector{E}, H::SolverHomotopy, S::SolverSeg,
        x::Vector{E}, at, B::Extended{E}; reuse_at::Bool = false
    ) where {E}
    if H.tag == SH_PARAM
        homotopy_eval!(u, H.param::_ParamIntH, S.param::SegmentState, x, at, B; reuse_at)
    elseif at isa Float64
        B.at_f64 = at
        Base.inferencebarrier(_ext_homotopy_eval_other!)(u, H, S, x, nothing, B, reuse_at)
    else
        Base.inferencebarrier(_ext_homotopy_eval_other!)(u, H, S, x, at, B, reuse_at)
    end
    return nothing
end

@noinline function _subspace_prepare_taylor_f64!(H::AbstractSubspaceHomotopy, Sc::ChordSegment)
    M_cos, M_sin, Θ, off0, off1 = _subspace_frame_data(H)
    _eval_subspace_frame_taylor!(
        H.work, M_cos, M_sin, Θ, off0, off1, Sc.c, Sc.dc,
        H.arc_alpha, _subspace_row_wise(H)
    )
    return nothing
end

@eval @noinline function homotopy_prepare_taylor!(
        H::SolverHomotopy, S::SolverSeg, at, ::Nothing;
        reuse_at::Bool = false
    )
    t = H.tag
    if t == SH_PARAM
        homotopy_prepare_taylor!(H.param::_ParamIntH, S.param::SegmentState, at, nothing; reuse_at)
    elseif t <= SH_COEFF
        $(_sh_switch(_SH_LIN_START, v -> :(homotopy_prepare_taylor!($(_sh_h(v)), $(_sh_s(v)), at, nothing))))
    else
        Sc = S.chord::ChordSegment
        set_remaining!(Sc, H, at)
        Hs = _sh_subspace(H)
        Base.inferencebarrier(_subspace_prepare_taylor_f64!)(Hs, Sc)
    end
    return nothing
end

@eval @noinline function _ext_homotopy_prepare_taylor_subspace!(H::SolverHomotopy, S::SolverSeg, at_arg, B::Extended)
    at = at_arg === nothing ? B.at_f64 : at_arg
    t = H.tag
    $(_sh_switch(_SH_SUBSPACE, v -> :(homotopy_prepare_taylor!($(_sh_h(v)), $(_sh_s(v)), at, B))))
    return nothing
end

@eval @noinline function _ext_homotopy_prepare_taylor_other!(H::SolverHomotopy, S::SolverSeg, at_arg, B::Extended)
    t = H.tag
    if t <= SH_COEFF
        at = at_arg === nothing ? B.at_f64 : at_arg
        $(_sh_switch(_SH_LIN_START, v -> :(homotopy_prepare_taylor!($(_sh_h(v)), $(_sh_s(v)), at, B))))
    else
        Base.inferencebarrier(_ext_homotopy_prepare_taylor_subspace!)(H, S, at_arg, B)
    end
    return nothing
end

@noinline function homotopy_prepare_taylor!(
        H::SolverHomotopy, S::SolverSeg, at, B::Extended;
        reuse_at::Bool = false
    )
    if H.tag == SH_PARAM
        homotopy_prepare_taylor!(H.param::_ParamIntH, S.param::SegmentState, at, B; reuse_at)
    elseif at isa Float64
        B.at_f64 = at
        Base.inferencebarrier(_ext_homotopy_prepare_taylor_other!)(H, S, nothing, B)
    else
        Base.inferencebarrier(_ext_homotopy_prepare_taylor_other!)(H, S, at, B)
    end
    return nothing
end

@inline _homotopy_prepare_taylor!(H::SolverHomotopy, S::SolverSeg, at, ::Nothing, reuse_at::Bool) =
    homotopy_prepare_taylor!(H, S, at, nothing; reuse_at)
@inline _homotopy_prepare_taylor!(H::SolverHomotopy, S::SolverSeg, at, B::Extended, reuse_at::Bool) =
    homotopy_prepare_taylor!(H, S, at, B; reuse_at)

# Only the tracking predictor can use the polynomial tape directly.
@inline function _tracking_taylor!(u, order::Val{K}, H::SolverHomotopy, S::SolverSeg, tx, at) where {K}
    return if !WASM_BUILD && _is_curved_param(H) && H.param.F.cache.f64.eval.sequence.is_poly_ops
        ModelKit._arc_predict!(u, H.param.F.cache.f64, order, tx, S.param.tp)
    else
        homotopy_taylor!(u, order, H, S, tx, at, nothing; incremental = K > 1)
    end
end

@eval @noinline function _homotopy_taylor_f64_fallback!(
        u::Vector{ComplexF64}, ::Val{K},
        H::SolverHomotopy, S::SolverSeg, tx, incremental::Bool
    ) where {K}
    t = H.tag
    $(_sh_switch(_SH_ALL, v -> :(homotopy_taylor!(u, Val(K), $(_sh_h(v)), $(_sh_s(v)), tx, 0.0, nothing; incremental))))
    return nothing
end

@noinline function _subspace_taylor_f64!(
        u::Vector{ComplexF64}, ::Val{K},
        H::AbstractSubspaceHomotopy, Sc::ChordSegment, tx_data::Matrix{ComplexF64},
        incremental::Bool
    ) where {K}
    homotopy_taylor!(u, Val(K), H, Sc, ModelKit.TaylorVector{4}(tx_data), 0.0, nothing; incremental)
    return nothing
end

@eval @noinline function _homotopy_taylor_f64!(
        u::Vector{ComplexF64}, ::Val{K}, H::SolverHomotopy,
        S::SolverSeg, tx::ModelKit.TaylorVector{M, ComplexF64}, incremental::Bool
    ) where {K, M}
    t = H.tag
    if t == SH_PARAM
        homotopy_taylor!(u, Val(K), H.param::_ParamIntH, S.param::SegmentState, tx, 0.0, nothing; incremental)
    elseif t <= SH_COEFF && M == K
        $(
            _sh_switch(
                _SH_LIN_START,
                v -> :(homotopy_taylor!(u, Val(K), $(_sh_h(v)), $(_sh_s(v)), tx, 0.0, nothing; incremental));
                default = :(Base.inferencebarrier(_homotopy_taylor_f64_fallback!)(u, Val(K), H, S, tx, incremental))
            )
        )
    elseif t >= SH_EXTR && M == 4
        Sc = S.chord::ChordSegment
        Hs = _sh_subspace(H)
        Base.inferencebarrier(_subspace_taylor_f64!)(u, Val(K), Hs, Sc, tx.data, incremental)
    else
        Base.inferencebarrier(_homotopy_taylor_f64_fallback!)(u, Val(K), H, S, tx, incremental)
    end
    return nothing
end

@inline homotopy_taylor!(
    u::Vector{ComplexF64}, ::Val{K}, H::SolverHomotopy, S::SolverSeg,
    tx::ModelKit.TaylorVector{M, ComplexF64}, @nospecialize(at), ::Nothing;
    incremental::Bool = false
) where {K, M} =
    _homotopy_taylor_f64!(u, Val(K), H, S, tx, incremental)

@eval @noinline function _ext_homotopy_taylor_subspace!(
        u::Vector{E}, ::Val{K}, ::Val{M},
        H::SolverHomotopy, S::SolverSeg, tx_data::Matrix{E}, at_arg, B::Extended{E},
        incremental::Bool
    ) where {K, M, E}
    at = at_arg === nothing ? B.at_f64 : at_arg
    tx = ModelKit.TaylorVector{M}(tx_data)
    t = H.tag
    $(_sh_switch(_SH_SUBSPACE, v -> :(homotopy_taylor!(u, Val(K), $(_sh_h(v)), $(_sh_s(v)), tx, at, B; incremental))))
    return nothing
end

@eval @noinline function _ext_homotopy_taylor_other!(
        u::Vector{E}, ::Val{K}, ::Val{M},
        H::SolverHomotopy, S::SolverSeg, tx_data::Matrix{E}, at_arg, B::Extended{E},
        incremental::Bool
    ) where {K, M, E}
    t = H.tag
    if t <= SH_COEFF
        at = at_arg === nothing ? B.at_f64 : at_arg
        tx = ModelKit.TaylorVector{M}(tx_data)
        $(_sh_switch(_SH_LIN_START, v -> :(homotopy_taylor!(u, Val(K), $(_sh_h(v)), $(_sh_s(v)), tx, at, B; incremental))))
    else
        Base.inferencebarrier(_ext_homotopy_taylor_subspace!)(u, Val(K), Val(M), H, S, tx_data, at_arg, B, incremental)
    end
    return nothing
end

@inline function homotopy_taylor!(
        u::Vector{E}, ::Val{K}, H::SolverHomotopy,
        S::SolverSeg, tx::ModelKit.TaylorVector{M, E}, at, B::Extended{E};
        incremental::Bool = false
    ) where {K, M, E}
    if H.tag == SH_PARAM
        homotopy_taylor!(u, Val(K), H.param::_ParamIntH, S.param::SegmentState, tx, 0.0, B; incremental)
    elseif at isa Float64
        B.at_f64 = at
        Base.inferencebarrier(_ext_homotopy_taylor_other!)(u, Val(K), Val(M), H, S, tx.data, nothing, B, incremental)
    else
        Base.inferencebarrier(_ext_homotopy_taylor_other!)(u, Val(K), Val(M), H, S, tx.data, at, B, incremental)
    end
    return nothing
end

# ---------------------------------------------------------------------------
# Target, slice, LU & projective chart hooks
# ---------------------------------------------------------------------------
@eval @noinline function _sh_homotopy_lu_subspace(H::SolverHomotopy, m::Int, n::Int)::SolverLU
    t = H.tag
    $(_sh_switch(_SH_SUBSPACE, v -> :(homotopy_lu($(_sh_h(v)), m, n))))
end

@eval @noinline function homotopy_lu(H::SolverHomotopy, n::Integer)::SolverLU
    t = H.tag
    return if t <= SH_COEFF
        $(_sh_switch(_SH_CORE, v -> :(homotopy_lu($(_sh_h(v)), n))))
    else
        ni = Int(n)
        Base.inferencebarrier(_sh_homotopy_lu_subspace)(H, ni, ni)::SolverLU
    end
end

@eval @noinline function homotopy_lu(H::SolverHomotopy, m::Integer, n::Integer)::SolverLU
    t = H.tag
    return if t <= SH_COEFF
        $(_sh_switch(_SH_CORE, v -> :(homotopy_lu($(_sh_h(v)), m, n))))
    else
        Base.inferencebarrier(_sh_homotopy_lu_subspace)(H, Int(m), Int(n))::SolverLU
    end
end

@eval @noinline function _sh_target_subspace(
        H::SolverHomotopy
    )::Tuple{ModelKit.InterpretedSystem, Union{Nothing, Vector{ComplexF64}}}
    t = H.tag
    $(_sh_switch(_SH_SUBSPACE, v -> :(target_system_and_params($(_sh_h(v))))))
end

@eval @noinline function target_system_and_params(
        H::SolverHomotopy
    )::Tuple{ModelKit.InterpretedSystem, Union{Nothing, Vector{ComplexF64}}}
    t = H.tag
    return if t <= SH_COEFF
        $(_sh_switch(_SH_CORE, v -> :(target_system_and_params($(_sh_h(v))))))
    else
        Base.inferencebarrier(_sh_target_subspace)(H)::Tuple{ModelKit.InterpretedSystem, Union{Nothing, Vector{ComplexF64}}}
    end
end

@eval @noinline function _sh_slice_subspace(H::SolverHomotopy, r_e::Float64)
    t = H.tag
    $(_sh_switch(_SH_SUBSPACE, v -> :(slice_system_and_params($(_sh_h(v)), r_e))))
end

@noinline function slice_system_and_params(H::SolverHomotopy, r_e::Real)
    t = H.tag
    t == SH_PARAM && return slice_system_and_params(H.param::_ParamIntH, r_e)
    t >= SH_EXTR && return Base.inferencebarrier(_sh_slice_subspace)(H, Float64(r_e))
    return r_e == 0 ? target_system_and_params(H) : (HomotopySliceSystem(H, Float64(r_e)), nothing)
end

@noinline slice_params_ext(H::SolverHomotopy, r_e::Real) =
    H.tag == SH_PARAM ? slice_params_ext(H.param::_ParamIntH, r_e) : last(slice_system_and_params(H, r_e))

@eval @noinline function _sh_params_and_deriv_subspace!(
        p_out::Vector{ComplexF64},
        dp_dc::Vector{ComplexF64}, H::SolverHomotopy, c::Float64
    )
    t = H.tag
    $(_sh_switch(_SH_SUBSPACE, v -> :(homotopy_params_and_deriv!(p_out, dp_dc, $(_sh_h(v)), c))))
    return nothing
end

@noinline function homotopy_params_and_deriv!(
        p_out::Vector{ComplexF64},
        dp_dc::Vector{ComplexF64}, H::SolverHomotopy, c::Float64
    )
    t = H.tag
    if t == SH_PARAM
        homotopy_params_and_deriv!(p_out, dp_dc, H.param::_ParamIntH, c)
    elseif t >= SH_EXTR
        Base.inferencebarrier(_sh_params_and_deriv_subspace!)(p_out, dp_dc, H, c)
    else
        _, q = target_system_and_params(H)
        q === nothing || copyto!(p_out, q)
        fill!(dp_dc, zero(ComplexF64))
    end
    return nothing
end

@eval @noinline function chart_source_system(H::SolverHomotopy)
    t = H.tag
    $(_sh_switch(_SH_CHARTS, v -> :(chart_source_system($(_sh_h(v)))); default = :nothing))
end

@eval @noinline function chart_homotopy(
        H::SolverHomotopy, spec::ChartSpec,
        F_chart::ModelKit.InterpretedSystem
    )
    t = H.tag
    Hc = $(_sh_switch(_SH_CHARTS, v -> :(chart_homotopy($(_sh_h(v)), spec, F_chart)); default = :nothing))
    return Hc === nothing ? nothing : solver_homotopy(Hc)
end

@eval @noinline function chart_homotopy(
        H::SolverHomotopy, spec::ChartSpec,
        F_chart::ModelKit.InterpretedSystem, degs::Vector{Vector{Int}}
    )
    t = H.tag
    Hc = $(_sh_switch(_SH_CHARTS, v -> :(chart_homotopy($(_sh_h(v)), spec, F_chart, degs)); default = :nothing))
    return Hc === nothing ? nothing : solver_homotopy(Hc)
end

function homotopy_chart_spec(
        H::SolverHomotopy, x::AbstractVector{ComplexF64},
        σ::Vector{Float64}; v::Union{Nothing, Vector{Float64}} = nothing,
        min_scaled::Float64 = 1.0e3, allow_weighted::Bool = true
    )
    t = H.tag
    t == SH_TD && return homotopy_chart_spec(H.td::_TDIntH, x, σ; v, min_scaled, allow_weighted)
    t == SH_MH && return homotopy_chart_spec(H.mh::_MHIntH, x, σ; v, min_scaled, allow_weighted)
    return choose_chart_spec(x, σ; v, min_scaled, allow_weighted)
end

# ---------------------------------------------------------------------------
# 8-wide SIMD batch tracking hooks
# ---------------------------------------------------------------------------
@eval @noinline function _sh_can_batch_subspace(H::SolverHomotopy, @nospecialize(options::TrackerOptions))::Bool
    t = H.tag
    $(_sh_switch(_SH_SUBSPACE, v -> :(can_batch_track($(_sh_h(v)), options))))
end

@eval @noinline function can_batch_track(H::SolverHomotopy, options::TrackerOptions)
    t = H.tag
    return if t <= SH_COEFF
        $(_sh_switch(_SH_CORE, v -> :(can_batch_track($(_sh_h(v)), options))))
    else
        Base.inferencebarrier(_sh_can_batch_subspace)(H, options)::Bool
    end
end

@eval @inline function allow_batch_schur(H::SolverHomotopy)
    t = H.tag
    t == SH_PARAM && return true
    t <= SH_COEFF && return $(_sh_switch(_SH_LIN_START, v -> :(allow_batch_schur($(_sh_h(v))))))
    return false
end

@eval @noinline function _sh_batch_target_subspace(H::SolverHomotopy)::ModelKit.InterpretedSystem
    t = H.tag
    $(_sh_switch(_SH_SUBSPACE, v -> :(batch_eval_target($(_sh_h(v)))::ModelKit.InterpretedSystem)))
end

@eval @noinline function batch_eval_target(H::SolverHomotopy)::ModelKit.InterpretedSystem
    t = H.tag
    return if t <= SH_COEFF
        $(_sh_switch(_SH_CORE, v -> :(batch_eval_target($(_sh_h(v)))::ModelKit.InterpretedSystem)))
    else
        Base.inferencebarrier(_sh_batch_target_subspace)(H)::ModelKit.InterpretedSystem
    end
end

@eval @inline function batch_scaling(H::SolverHomotopy)
    t = H.tag
    $(_sh_switch(_SH_CHARTS, v -> :(batch_scaling($(_sh_h(v)))); default = :nothing))
end

@inline batch_param_dim(H::SolverHomotopy) = homotopy_param_dim(H)

@eval @noinline function _sh_init_batch_subspace!(W::BatchWorkspace)
    H = W.homotopy::SolverHomotopy
    t = H.tag
    $(_sh_switch(_SH_SUBSPACE, v -> :(init_batch_homotopy!(W, $(_sh_h(v))))))
    return nothing
end

@eval @noinline function init_batch_homotopy!(W::BatchWorkspace, H::SolverHomotopy)
    t = H.tag
    if t <= SH_COEFF
        $(_sh_switch(_SH_CORE, v -> :(init_batch_homotopy!(W, $(_sh_h(v))))))
    else
        Base.inferencebarrier(_sh_init_batch_subspace!)(W)
    end
    return nothing
end

@eval @noinline function set_batch_chord!(
        W::BatchWorkspace, H::SolverHomotopy,
        ca::Float64, cb::Float64, is_chord::Bool
    )
    t = H.tag
    $(_sh_switch(_SH_CHARTS, v -> :(set_batch_chord!(W, $(_sh_h(v)), ca, cb, is_chord)); default = :nothing))
    return nothing
end

@eval @noinline function _sh_pack_batch_subspace!(
        W::BatchWorkspace, ca::Float64, cb::Float64,
        is_chord::Bool, for_taylor::Bool
    )
    H = W.homotopy::SolverHomotopy
    t = H.tag
    $(_sh_switch(_SH_SUBSPACE, v -> :(pack_batch_homotopy!(W, $(_sh_h(v)), ca, cb, is_chord, for_taylor))))
    return nothing
end

@inline _pack_geo_taylor_from_p8!(W::BatchWorkspace, H::SolverHomotopy, ca::Float64, cb::Float64) =
    _pack_geo_taylor_from_p8!(W, H.param::_ParamIntH, ca, cb)

@eval @noinline function pack_batch_homotopy!(
        W::BatchWorkspace, H::SolverHomotopy,
        ca::Float64, cb::Float64, is_chord::Bool, for_taylor::Bool
    )
    t = H.tag
    if t <= SH_COEFF
        $(_sh_switch(_SH_CORE, v -> :(pack_batch_homotopy!(W, $(_sh_h(v)), ca, cb, is_chord, for_taylor))))
    else
        Base.inferencebarrier(_sh_pack_batch_subspace!)(W, ca, cb, is_chord, for_taylor)
    end
    return nothing
end

@eval @noinline function _sh_batch_eval_and_jac_subspace!(W::BatchWorkspace)
    H = W.homotopy::SolverHomotopy
    t = H.tag
    $(_sh_switch(_SH_SUBSPACE, v -> :(batch_eval_and_jac!(W, $(_sh_h(v))))))
    return nothing
end

@eval @noinline function batch_eval_and_jac!(W::BatchWorkspace, H::SolverHomotopy)
    t = H.tag
    if t <= SH_COEFF
        $(_sh_switch(_SH_CORE, v -> :(batch_eval_and_jac!(W, $(_sh_h(v))))))
    else
        Base.inferencebarrier(_sh_batch_eval_and_jac_subspace!)(W)
    end
    return nothing
end

# Separate subspace SIMD Taylor evaluation behind a runtime barrier so precompilation
# does not pull in subspace geodesic / generic `execute_taylor_tape!` for `Matrix{ComplexVec8}`.
@noinline function _batch_taylor_subspace!(W::BatchWorkspace, K::Int, incremental::Bool)
    H = W.homotopy::SolverHomotopy
    t = H.tag
    if t == SH_EXTR
        Hs = H.extr::ExtrinsicSubspaceHomotopy
        if K == 1
            batch_taylor!(W, Hs, Val(1), W.tx1; incremental)
        elseif K == 2
            batch_taylor!(W, Hs, Val(2), W.tx2; incremental)
        else
            batch_taylor!(W, Hs, Val(3), W.tx3; incremental)
        end
    else
        Hs = t == SH_INTR ? (H.intr::IntrinsicSubspaceHomotopy) :
            (H.proj::IntrinsicSubspaceProjectiveHomotopy)
        if K == 1
            batch_taylor!(W, Hs, Val(1), W.tx1; incremental)
        elseif K == 2
            batch_taylor!(W, Hs, Val(2), W.tx2; incremental)
        else
            batch_taylor!(W, Hs, Val(3), W.tx3; incremental)
        end
    end
    return nothing
end

@eval @noinline function batch_taylor!(
        W::BatchWorkspace, H::SolverHomotopy, ::Val{K}, tx;
        incremental::Bool = false
    ) where {K}
    t = H.tag
    $(
        _sh_switch(
            _SH_CORE,
            v -> :(batch_taylor!(W, $(_sh_h(v)), Val(K), tx; incremental));
            default = :(Base.inferencebarrier(_batch_taylor_subspace!)(W, K, incremental))
        )
    )
    return nothing
end
