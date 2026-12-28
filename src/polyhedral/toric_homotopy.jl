# WP-SS4 (Part 2): Stage-1 ToricHomotopy with Deduplicated Monomials & Cross-Cell SIMD.

##############################################################################
# 5. Stage-1 `ToricHomotopy` (Deduplicated Table + Cross-Cell SIMD)
##############################################################################

mutable struct _ToricScratch{T}
    const pow_tbl::Matrix{T}   # max_pow_tbl × n
    const m_val::Vector{T}     # n_uniq
    const m_dval::Vector{T}    # length(monom_var)
    const pref::Vector{T}      # n + 1
    const pjet::Array{T, 3}     # 4 × max_pow_tbl × n
    const m_jet::Matrix{T}     # 4 × n_uniq
    const w_jet::Matrix{T}     # 4 × M_tot (used for SIMD prepacked lane weights)
end

function _ToricScratch(::Type{T}, tbl::_UniqueMonomialTable) where {T}
    mp = max(1, tbl.max_pow_tbl)
    z = zero(T)
    return _ToricScratch{T}(
        fill(z, mp, tbl.n),
        fill(z, tbl.n_uniq),
        fill(z, max(1, length(tbl.monom_var))),
        fill(z, tbl.n + 1),
        fill(z, 4, mp, tbl.n),
        fill(z, 4, tbl.n_uniq),
        fill(z, 4, max(1, tbl.M_tot)),
    )
end

"""
    ToricHomotopy <: AbstractHomotopy

Stage-1 polyhedral toric homotopy over all fine mixed cells with:
- deduplicated unique-monomial power table (`y_j = 0` safe prefix-suffix),
- exact `Rational{Int128}` per-cell minimum-gap normalized exponents (`min m̂ == 1.0`),
- minimax Möbius time warper `τ_C(s) = ρ_C s / (1 + (ρ_C - 1) s)`,
- cross-cell SIMD batching (`cell_of_path[slot.path_idx]`),
- full `ComplexDF64` and `ComplexQD` precision ladder support.
"""
mutable struct ToricHomotopy <: AbstractHomotopy
    table::_UniqueMonomialTable
    cell_c_hat::Matrix{ComplexF64} # M_tot × n_cells (per-cell binary-gauged coefficients)
    cell_m_hat::Matrix{Float64}    # M_tot × n_cells
    cell_ρ::Vector{Float64}        # n_cells
    cell_e::Matrix{Int}            # n × n_cells (per-cell exact power-of-2 gauge exponents)
    has_cell_gauge::Bool
    cell_of_path::Vector{Int32}    # MV
    active_cell::Base.RefValue{Int32}
    F_generic::ModelKit.InterpretedSystem
    F_target_scaled::Union{Nothing, ModelKit.InterpretedSystem}
    scratch_f64::_ToricScratch{ComplexF64}
    batch::Union{Nothing, HomotopyBatch{_ToricScratch}}
end

Base.size(H::ToricHomotopy) = (H.table.n, H.table.n)
function worker_homotopy(H::ToricHomotopy)
    return ToricHomotopy(
        H.table, H.cell_c_hat, H.cell_m_hat, H.cell_ρ, H.cell_e, H.has_cell_gauge,
        H.cell_of_path,
        Ref(H.active_cell[]),
        worker_system(H.F_generic),
        H.F_target_scaled === nothing ? nothing : worker_system(H.F_target_scaled),
        _ToricScratch(ComplexF64, H.table),
        nothing,
    )
end
can_reverse(::ToricHomotopy) = false
@inline has_chord_kernel(::Type{ToricHomotopy}) = false
@inline static_linear_t(::Type{ToricHomotopy}) = Val(false)
@inline static_reuse_eval(::Type{ToricHomotopy}) = Val(true)
@inline static_has_eval_res(::Type{ToricHomotopy}) = Val(true)
@inline segment_type_hint(::Type{ToricHomotopy}) = ChordSegment
@inline has_reuse_homotopy_eval(::ToricHomotopy) = true
supports_complex_detours(::ToricHomotopy) = true
@inline supports_extended_precision(::ToricHomotopy) = true
homotopy_is_linear_t(::ToricHomotopy) = false
homotopy_param_dim(::ToricHomotopy) = 0
homotopy_lu(H::ToricHomotopy, n::Integer) = solver_lu(H.F_generic, n)
homotopy_lu(H::ToricHomotopy, m::Integer, n::Integer) = solver_lu(H.F_generic, m, n)
target_system_and_params(H::ToricHomotopy) = (H.F_generic, nothing)
slice_system_and_params(H::ToricHomotopy, r_e::Real) =
    r_e == 0 ? (H.F_generic, nothing) : (HomotopySliceSystem(H, Float64(r_e)), nothing)
chart_source_system(::ToricHomotopy) = nothing

@inline function set_active_start!(H::ToricHomotopy, x₀::ToricStartPoint)
    H.active_cell[] = x₀.cell_id
    return nothing
end

@inline function set_active_path!(H::ToricHomotopy, pid::Int)
    if 1 <= pid <= length(H.cell_of_path)
        @inbounds H.active_cell[] = H.cell_of_path[pid]
    end
    return nothing
end

make_segment(::ToricHomotopy) = make_chord_segment()

make_extended_aux(::Type{E}, H::ToricHomotopy) where {E} = _ToricScratch(E, H.table)

# Hot evaluation, Taylor, and SIMD kernels live in `PolyhedralHomotopy.Kernels` (`@optlevel 2`).
function _eval_unique_monomials! end
function _eval_toric_scalar! end
function _taylor_unique_monomials! end
function _taylor_toric_scalar! end

# Cross-Cell SIMD Batch Tracking for `ToricHomotopy`!
function can_batch_track(H::ToricHomotopy, options::TrackerOptions)
    F_int = batch_eval_system(H.F_generic)
    F_int === nothing && return false
    options.residual === :double_double && return false
    options.predictor_order == 3 || return false
    n = H.table.n
    return n >= 1 && (n <= BATCH_MAX_DENSE_N || schur_layout(F_int) !== nothing)
end

batch_eval_target(H::ToricHomotopy) = batch_eval_system(H.F_generic)
batch_scaling(::ToricHomotopy) = nothing

function init_batch_homotopy!(W::BatchWorkspace, H::ToricHomotopy)
    return init_batch_work!(W, H, _ToricScratch) do T
        _ToricScratch(T, H.table)
    end
end

set_batch_chord!(::BatchWorkspace, ::ToricHomotopy, ::Float64, ::Float64, ::Bool) = nothing
