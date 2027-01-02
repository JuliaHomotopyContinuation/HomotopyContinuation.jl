###############################################################################
## Certified Polydisk Path Tracker (WP-CERT2)
##
## Rigorous adaptive path tracking for square and overdetermined holomorphic
## systems `F(x; p(t)) = 0` along piecewise-linear parameter paths `p : [0, 1] → ℂᵏ`.
##
## Core guarantees:
## - Exact constant preservation via `ModelKit.exact_system(F)` (never truncates
##   arbitrary-precision `Rational{BigInt}` / `BigInt` coefficients).
## - Weighted polydisk Krawczyk certification (`E = diag(r₁, …, rₙ)`) over
##   degree-3 Taylor models (`TaylorModel3{CDisk}`, `TaylorModel3{DDDisk}`,
##   `TaylorModel3{Acb}`) with anchored linear preconditioner `A(τ) = A₀ + A₁ τ`.
## - 4-stage adaptive precision ladder (`:cdisk → :mixed_dd → :dddisk → :arb` up
##   to `max_precision` bits) with cooldown hysteresis and sound Disk↔Box
##   handoff conversions.
## - Certified canonical projective chart switching (`projective = true`) when
##   `‖x‖_∞ > 2.0`, proving `φ(E_old) ⊆ U_new` at every switch.
## - Overdetermined (`m > n`) support via syzygy row basis + exact original-system
##   endpoint verification (`:excess_solution` rejection).
###############################################################################

export CertifiedBox, CertifiedTubeSegment, CertifiedPathResult

"""
    CertifiedBox

A certified enclosure of a solution of ``F(x; p) = 0``. The disks (resp. intervals) around `center` with radii `radius` contain the solution, and this is the
only solution within the radii `uniqueness_radius`. If arbitrary precision was necessary, `center_arb` and `uniqueness_arb` are the corresponding intervals. Otherwise, they are `nothing`.

If `chart = 0`, the coordinates are the usual affine coordinates. If `chart = j`, they are the coordinates in the chart ``Xⱼ = 1`` of projective space. Then, the `j`-th entry is the
homogeneous coordinate ``X₀`` and the `k`-th entry is ``Xₖ`` for ``k ≠ j``.
"""
struct CertifiedBox
    center::Vector{ComplexF64}
    radius::Vector{Float64}
    uniqueness_radius::Vector{Float64}
    chart::Int
    center_arb::Union{Nothing, Vector{Acb}}
    uniqueness_arb::Union{Nothing, Vector{Acb}}
end

CertifiedBox(
    center::Vector{ComplexF64}, radius::Vector{Float64},
    uniqueness_radius::Vector{Float64}, chart::Int = 0
) =
    CertifiedBox(center, radius, uniqueness_radius, chart, nothing, nothing)

function _box_precision(b::CertifiedBox)
    isnothing(b.center_arb) && return "Float64 (53 bits)"
    return isempty(b.center_arb) ? "Arb" : "Arb ($(precision(first(b.center_arb))) bits)"
end
function Base.show(io::IO, b::CertifiedBox)
    return print(
        io, "CertifiedBox(dim=", length(b.center), ", chart=", b.chart, ", ",
        _box_precision(b), ", max radius=", Printing.preview_number(maximum(b.radius; init = 0.0), 6), ")"
    )
end

"""
    CertifiedTubeSegment

A certified neighborhood of a solution path for a single step from `t0` to `t1`. It is stored if the option `save_tubes = true` is used in [`certify_path`](@ref), and it is required
for [`separate_strands`](@ref).
"""
struct CertifiedTubeSegment
    t0::Float64x2
    t1::Float64x2
    h::Float64
    alpha::Float64
    chart::Int
    tm::Vector{TaylorModel3{CDisk}}
    tm_arb::Union{Nothing, Vector{TaylorModel3{Acb}}}
    tube_radius::Vector{Float64}
    tube_radius_arb::Union{Nothing, Vector{Arblib.Arb}}
    t0_arb::Union{Nothing, Arblib.Arb}
    t1_arb::Union{Nothing, Arblib.Arb}
    h_arb::Union{Nothing, Arblib.Arb}
end

"""
    CertifiedPathResult

The result of [`certify_path`](@ref).

## Fields

* `certified`: Whether the path is certified.
* `return_code`: The reason why the tracking stopped. Possible values are `:certified`, `:singular`, `:precision_exhausted`, `:step_limit`, `:cancelled`, `:excess_solution` and
  `:start_uncertified`.
* `start_box` and `end_box`: A [`CertifiedBox`](@ref) for the start and for the end of the path.
* `steps` and `rejections`: The number of accepted and rejected steps.
* `max_tier` and `max_precision_bits`: The highest arithmetic (`:cdisk`, `:mixed_dd`, `:dddisk` or `:arb`) and the highest precision (in bits) that were used.
* `chart_switches`: The number of changes of the chart for `projective = true`.
* `tubes`: The [`CertifiedTubeSegment`](@ref)s for each line segment if `save_tubes = true`, and `nothing` otherwise.
"""
struct CertifiedPathResult
    certified::Bool
    return_code::Symbol # :certified, :singular, :precision_exhausted, :step_limit, :cancelled, :excess_solution, :start_uncertified
    start_box::CertifiedBox
    end_box::CertifiedBox
    steps::Int
    rejections::Int
    max_tier::Symbol    # :cdisk, :mixed_dd, :dddisk, :arb
    max_precision_bits::Int
    chart_switches::Int
    tubes::Union{Nothing, Vector{Vector{CertifiedTubeSegment}}}
end

function Base.show(io::IO, r::CertifiedPathResult)
    return print(
        io, "CertifiedPathResult(:", r.return_code, ", ", r.steps, " accepted, ",
        r.rejections, " rejected)"
    )
end

###############################################################################
## Rigorous Box Predicates & Projective Chart Transitions
###############################################################################

@noinline function _acb_contains_interior(outer::Acb, inner::Acb)
    return Bool(Arblib.contains_interior(Arblib.realref(outer), Arblib.realref(inner))) &&
        Bool(Arblib.contains_interior(Arblib.imagref(outer), Arblib.imagref(inner)))
end

@noinline function _arb_set_mag!(dst::Arblib.Arb, m::Arblib.Mag)
    arf = Arblib.Arf(prec = precision(dst))
    Arblib.set!(arf, m)
    Arblib.set!(dst, arf)
    return dst
end

@noinline function _acb_max_rad_mag!(dst::Arblib.Mag, z::Acb)
    Arblib.max!(dst, Arblib.radref(Arblib.realref(z)), Arblib.radref(Arblib.imagref(z)))
    return dst
end

# Construct an inner uniqueness Acb box strictly contained in B(mid(x_mid), r_uniq):
# uses `get_mag_lower!` / `set_d_lower!` (never `add_error!` or `Mag(::Float64)`, which round up).
@noinline function _make_inner_uniq_acb(x_mid::Acb, r_uniq::Union{Arblib.Arb, Float64})
    u = copy(x_mid)
    Arblib.get_mid!(u, u)
    m_lo = Arblib.Mag()
    if r_uniq isa Arblib.Arb
        Arblib.get_mag_lower!(m_lo, r_uniq)
    elseif r_uniq > 0.0 && isfinite(r_uniq)
        Arblib.set_d_lower!(m_lo, r_uniq)
    else
        Arblib.zero!(m_lo)
    end
    Arblib.set!(Arblib.radref(Arblib.realref(u)), m_lo)
    Arblib.set!(Arblib.radref(Arblib.imagref(u)), m_lo)
    return u
end

@noinline function _dd_disk_box_to_arb(
        x_dd::Vector{ComplexDF64},
        r_core::Vector{Float64},
        r_uniq::Vector{Float64},
        chart::Int,
        prec::Int = 128,
    )
    n = length(x_dd)
    enc = Vector{Acb}(undef, n)
    uniq = Vector{Acb}(undef, n)
    @inbounds for i in 1:n
        e = ModelKit.acb_from_exact(DDDisk(x_dd[i]), prec)
        r_mid_f = max(
            Float64(Arblib.radref(Arblib.realref(e)), Arblib.ArbRoundUp),
            Float64(Arblib.radref(Arblib.imagref(e)), Arblib.ArbRoundUp),
        )
        u_rem = down(down(r_uniq[i] / ModelKit.SQRT2_UP) - r_mid_f)
        uniq[i] = _make_inner_uniq_acb(e, u_rem)
        Arblib.add_error!(e, Arblib.Mag(r_core[i]))
        enc[i] = e
    end
    return _disk_box_from_arb_vec(enc, uniq, chart)
end

function _make_disk_or_dd_box(
        tier::Symbol,
        x0_f64::Vector{ComplexF64},
        x0_dd::Vector{ComplexDF64},
        r_core::Vector{Float64},
        r_uniq::Vector{Float64},
        chart::Int,
    )
    tier === :cdisk && return CertifiedBox(copy(x0_f64), copy(r_core), copy(r_uniq), chart)
    n = length(x0_dd)
    if any(i -> r_core[i] < 1.0e-13 * max(1.0, abs(x0_f64[i])), 1:n)
        return _dd_disk_box_to_arb(x0_dd, r_core, r_uniq, chart, 128)
    end
    rc_s = Vector{Float64}(undef, n)
    ru_s = Vector{Float64}(undef, n)
    @inbounds for i in 1:n
        d_f64 = dddisk_mag(DDDisk(x0_dd[i]) - DDDisk(x0_f64[i]))
        rc_s[i] = up(r_core[i] + d_f64)
        ru_s[i] = down(r_uniq[i] - d_f64)
        if !(isfinite(rc_s[i]) && isfinite(ru_s[i]) && rc_s[i] < ru_s[i])
            return _dd_disk_box_to_arb(x0_dd, r_core, r_uniq, chart, 128)
        end
    end
    return CertifiedBox(copy(x0_f64), rc_s, ru_s, chart)
end

@noinline function _disk_box_from_arb_vec(enc::Vector{Acb}, uniq::Vector{Acb}, chart::Int)
    n = length(enc)
    c = Vector{ComplexF64}(undef, n)
    r = Vector{Float64}(undef, n)
    u = Vector{Float64}(undef, n)
    @inbounds for i in 1:n
        re_mid = Float64(Arblib.midref(Arblib.realref(enc[i])))
        im_mid = Float64(Arblib.midref(Arblib.imagref(enc[i])))
        c[i] = ComplexF64(re_mid, im_mid)
        rr_re = Float64(Arblib.radref(Arblib.realref(enc[i])), Arblib.ArbRoundUp)
        rr_im = Float64(Arblib.radref(Arblib.imagref(enc[i])), Arblib.ArbRoundUp)
        r_mid_err = up(BALL_U * abs_up(c[i]) + floatmin(Float64))
        r[i] = up(ModelKit.SQRT2_UP * max(rr_re, rr_im) + r_mid_err)
        ur_re = Float64(Arblib.Arf(Arblib.radref(Arblib.realref(uniq[i]))), RoundDown)
        ur_im = Float64(Arblib.Arf(Arblib.radref(Arblib.imagref(uniq[i]))), RoundDown)
        u[i] = max(0.0, down(min(ur_re, ur_im) - r_mid_err))
    end
    return CertifiedBox(c, r, u, chart, enc, uniq)
end

@noinline function _box_as_arb(b::CertifiedBox, prec::Int)
    if b.center_arb !== nothing && precision(b.center_arb[1]) >= prec
        return (b.center_arb, b.uniqueness_arb::Vector{Acb})
    end
    n = length(b.center)
    enc = Vector{Acb}(undef, n)
    uniq = Vector{Acb}(undef, n)
    if b.center_arb !== nothing
        @inbounds for i in 1:n
            e = Acb(prec = prec); Arblib.set!(e, b.center_arb[i]); enc[i] = e
            u = Acb(prec = prec); Arblib.set!(u, b.uniqueness_arb[i]); uniq[i] = u
        end
        return (enc, uniq)
    end
    # Sound Disk -> Box: outer Disk(m, r) ⊆ Box(m, r); inner Box(m, r_u/√2) ⊆ Disk(m, r_u)
    prec_eff = max(prec, 64)
    @inbounds for i in 1:n
        e = Acb(prec = prec_eff)
        Arblib.set!(e, b.center[i])
        u_box_r = max(0.0, down(b.uniqueness_radius[i] / ModelKit.SQRT2_UP))
        uniq[i] = _make_inner_uniq_acb(e, u_box_r)
        Arblib.add_error!(e, Arblib.Mag(b.radius[i]))
        enc[i] = e
    end
    return (enc, uniq)
end

# Unified canonical projective chart transition φ_{c_old -> c_new}(x) for CDisk, DDDisk, and Acb.
function _map_chart(x::Vector{B}, c_old::Int, c_new::Int) where {B}
    c_old == c_new && return B[ModelKit.tm_copy(xi) for xi in x]
    n = length(x)
    out = Vector{B}(undef, n)
    denom_idx = c_new == 0 ? c_old : c_new
    inv_d = ModelKit.tm_inv(x[denom_idx])
    @inbounds for k in 1:n
        if c_old == 0 || c_new == 0
            out[k] = k == denom_idx ? inv_d : ModelKit.tm_mul(x[k], inv_d)
        elseif k == c_new
            out[k] = ModelKit.tm_mul(x[c_old], inv_d)
        elseif k == c_old
            out[k] = inv_d
        else
            out[k] = ModelKit.tm_mul(x[k], inv_d)
        end
    end
    return out
end
_map_chart_disks(x::Vector{B}, c_old::Int, c_new::Int) where {B} = _map_chart(x, c_old, c_new)
@noinline _map_chart_arb(x::Vector{Acb}, c_old::Int, c_new::Int) = _map_chart(x, c_old, c_new)

"""
    boxes_disjoint(a::CertifiedBox, b::CertifiedBox)

Returns `true` if it is proven that the enclosures of `a` and `b` are disjoint. In this case, they belong to distinct solutions.
"""
function boxes_disjoint(a::CertifiedBox, b::CertifiedBox)
    n = length(a.center)
    length(b.center) == n || return false
    if a.center_arb === nothing && b.center_arb === nothing
        da = a.chart == b.chart ? nothing :
            _map_chart_disks(CDisk[CDisk(a.center[i], a.radius[i]) for i in 1:n], a.chart, b.chart)
        da !== nothing && !all(isfinite, da) && return false
        @inbounds for i in 1:n
            am = da === nothing ? a.center[i] : da[i].m
            ar = da === nothing ? a.radius[i] : da[i].r
            d_lo = abs_down(am - b.center[i]) * (1.0 - 0x1p-50) - floatmin(Float64)
            d_lo > up(ar + b.radius[i]) && return true
        end
        return false
    end
    prec = max(
        a.center_arb === nothing ? 128 : precision(a.center_arb[1]),
        b.center_arb === nothing ? 128 : precision(b.center_arb[1])
    )
    ea, _ = _box_as_arb(a, prec)
    eb, _ = _box_as_arb(b, prec)
    ea_mapped = _map_chart_arb(ea, a.chart, b.chart)
    for i in 1:n
        Bool(Arblib.isfinite(ea_mapped[i])) || return false
        Bool(Arblib.overlaps(ea_mapped[i], eb[i])) || return true
    end
    return false
end

"""
    enclosure_in_uniqueness(a::CertifiedBox, b::CertifiedBox)

Returns `true` if it is proven that the enclosure of `a` is contained in the interior of the region of uniqueness of `b`. In this case, they belong to the same solution.
"""
function enclosure_in_uniqueness(enc::CertifiedBox, target::CertifiedBox)
    n = length(enc.center)
    length(target.center) == n || return false
    if enc.center_arb === nothing && target.center_arb === nothing
        de = enc.chart == target.chart ? nothing :
            _map_chart_disks(CDisk[CDisk(enc.center[i], enc.radius[i]) for i in 1:n], enc.chart, target.chart)
        de !== nothing && !all(isfinite, de) && return false
        @inbounds for i in 1:n
            em = de === nothing ? enc.center[i] : de[i].m
            er = de === nothing ? enc.radius[i] : de[i].r
            d_err = BALL_U * (abs_up(em) + abs_up(target.center[i]))
            d_hi = up(abs_up(em - target.center[i]) + d_err + er)
            (isfinite(d_hi) && d_hi < target.uniqueness_radius[i]) || return false
        end
        return true
    end
    prec = max(
        enc.center_arb === nothing ? 128 : precision(enc.center_arb[1]),
        target.center_arb === nothing ? 128 : precision(target.center_arb[1])
    )
    ee, _ = _box_as_arb(enc, prec)
    _, ut = _box_as_arb(target, prec)
    ee_mapped = _map_chart_arb(ee, enc.chart, target.chart)
    for i in 1:n
        Bool(Arblib.isfinite(ee_mapped[i])) || return false
        _acb_contains_interior(ut[i], ee_mapped[i]) || return false
    end
    return true
end

###############################################################################
## Compiled Chart System & Problem Setup
###############################################################################

struct _ChartSystem
    chart::Int
    n::Int
    k::Int
    sys_exact::ModelKit.System
    sys_interp::ModelKit.InterpretedSystem
    seq_F::ModelKit.InstructionSequence
    seq_J::ModelKit.InstructionSequence
    vars::Vector{Symbol}
    params::Vector{Symbol}
end

function _build_chart_system(F_exact::ModelKit.System, chart::Int)
    m, n = size(F_exact)
    m == n || throw(ArgumentError("certified chart system must be square ($m × $n)"))
    k = ModelKit.nparameters(F_exact)
    vars = Symbol.(ModelKit.variables(F_exact))
    params = Symbol.(ModelKit.parameters(F_exact))
    seq_F = ModelKit.instruction_sequence(F_exact)
    J_sys = ModelKit.System(vec(ModelKit.jacobian(F_exact)), F_exact.variables, F_exact.parameters, nothing, F_exact.defs)
    seq_J = ModelKit.instruction_sequence(J_sys)
    return _ChartSystem(chart, n, k, F_exact, ModelKit.InterpretedSystem(F_exact), seq_F, seq_J, vars, params)
end

struct _CertifiedProblem
    n::Int
    m_orig::Int
    k::Int
    is_overdetermined::Bool
    rows_proven::Bool
    row_basis::Vector{Int}
    row_relations::Vector{SparseRow}
    is_polynomial::Bool
    projective::Bool
    charts::Vector{_ChartSystem}
    orig_exact::Union{Nothing, ModelKit.System}
    orig_seq_F::Union{Nothing, ModelKit.InstructionSequence}
    orig_vars::Vector{Symbol}
    orig_params::Vector{Symbol}
end

function _build_projective_chart_systems(F_exact::ModelKit.System)
    n = ModelKit.nvariables(F_exact)
    F_hom = ModelKit.homogenize(F_exact; variable_groups = [F_exact.variables])
    hvar = F_hom.variables[end]
    charts = Vector{_ChartSystem}(undef, n + 1)
    charts[1] = _build_chart_system(F_exact, 0)
    one_expr = ModelKit.Expression(1)
    for j in 1:n
        vj = F_exact.variables[j]
        new_defs = Pair{ModelKit.Variable, ModelKit.Expression}[lhs => ModelKit.subs(rhs, vj => one_expr) for (lhs, rhs) in F_hom.defs]
        new_exprs = ModelKit.Expression[ModelKit.subs(ex, vj => one_expr) for ex in F_hom.expressions]
        chart_vars = ModelKit.Variable[k == j ? hvar : F_exact.variables[k] for k in 1:n]
        Fj = ModelKit.exact_system(ModelKit.System(new_exprs, chart_vars, F_exact.parameters, nothing, new_defs))
        charts[j + 1] = _build_chart_system(Fj, j)
    end
    return charts
end

function _prepare_certified_problem(F_in; projective::Bool = false)
    F_raw = HCCore.extract_modelkit_system(F_in)
    m, n = size(F_raw)
    m >= n || throw(ArgumentError("certified path tracking requires m ≥ n equations (got $m × $n)"))
    k = ModelKit.nparameters(F_raw)
    F_orig_exact = ModelKit.exact_system(F_raw)
    is_poly = ModelKit.is_polynomial(F_orig_exact)
    projective && !is_poly && throw(ArgumentError("projective=true requires a polynomial system"))
    is_od = m > n
    S, rels, global_proven = is_od && is_poly ? syzygy_row_basis(F_orig_exact) :
        (collect(1:n), SparseRow[], true)
    S_eff = something(S, collect(1:n))
    F_sq_exact = is_od ? ModelKit.sub_system(F_orig_exact, S_eff) : F_orig_exact
    charts = projective ? _build_projective_chart_systems(F_sq_exact) :
        _ChartSystem[_build_chart_system(F_sq_exact, 0)]
    orig_seq = is_od ? ModelKit.instruction_sequence(F_orig_exact) : nothing
    return _CertifiedProblem(
        n, m, k, is_od, !is_od || global_proven, S_eff, rels, is_poly, projective, charts,
        is_od ? F_orig_exact : nothing, orig_seq,
        Symbol.(ModelKit.variables(F_orig_exact)), Symbol.(ModelKit.parameters(F_orig_exact)),
    )
end

function _proves_path_rows(prob::_CertifiedProblem, box::CertifiedBox)
    prob.rows_proven && return true
    (isempty(prob.row_relations) || box.chart != 0) && return false
    prec = box.center_arb === nothing ? 192 : max(192, precision(box.center_arb[1]))
    enc, _ = _box_as_arb(box, prec)
    return proves_row_rank(prob.row_relations, prob.row_basis, enc, prob.m_orig, prob.n)
end

###############################################################################
## Per-Worker Zero-Allocation Workspaces
###############################################################################

mutable struct _ChartWorkspace
    cs::_ChartSystem
    sys_w::ModelKit.InterpretedSystem
    I_F_cd::ModelKit.Interpreter{Vector{TaylorModel3{CDisk}}}
    I_J_cd::ModelKit.Interpreter{Vector{TaylorModel3{CDisk}}}
    I_F_pt_cd::ModelKit.Interpreter{Vector{CDisk}}
    I_J_pt_cd::ModelKit.Interpreter{Vector{CDisk}}
    I_F_dd::Union{Nothing, ModelKit.Interpreter{Vector{TaylorModel3{DDDisk}}}}
    I_F_pt_dd::Union{Nothing, ModelKit.Interpreter{Vector{DDDisk}}}
    I_J_dd::Union{Nothing, ModelKit.Interpreter{Vector{TaylorModel3{DDDisk}}}}
    I_J_pt_dd::Union{Nothing, ModelKit.Interpreter{Vector{DDDisk}}}
    arb_prec::Int
    I_F_arb::Union{Nothing, ModelKit.Interpreter{Vector{TaylorModel3{Acb}}}}
    I_J_arb::Union{Nothing, ModelKit.Interpreter{Vector{TaylorModel3{Acb}}}}
    I_F_pt_arb::Union{Nothing, ModelKit.Interpreter{AcbRefVector}}
    I_J_pt_arb::Union{Nothing, ModelKit.Interpreter{AcbRefVector}}
end

function _ChartWorkspace(cs::_ChartSystem)
    return _ChartWorkspace(
        cs, worker_system(cs.sys_interp),
        ModelKit.interpreter(TaylorModel3{CDisk}, cs.seq_F; variables = cs.vars, parameters = cs.params),
        ModelKit.interpreter(TaylorModel3{CDisk}, cs.seq_J; variables = cs.vars, parameters = cs.params),
        ModelKit.interpreter(CDisk, cs.seq_F; variables = cs.vars, parameters = cs.params),
        ModelKit.interpreter(CDisk, cs.seq_J; variables = cs.vars, parameters = cs.params),
        nothing, nothing, nothing, nothing,
        0, nothing, nothing, nothing, nothing,
    )
end

@inline function _ensure_mixed_dd!(cw::_ChartWorkspace)
    if cw.I_F_dd === nothing
        cs = cw.cs
        cw.I_F_dd = ModelKit.interpreter(TaylorModel3{DDDisk}, cs.seq_F; variables = cs.vars, parameters = cs.params)
        cw.I_F_pt_dd = ModelKit.interpreter(DDDisk, cs.seq_F; variables = cs.vars, parameters = cs.params)
    end
    return cw
end

@inline function _ensure_full_dd!(cw::_ChartWorkspace)
    _ensure_mixed_dd!(cw)
    if cw.I_J_dd === nothing
        cs = cw.cs
        cw.I_J_dd = ModelKit.interpreter(TaylorModel3{DDDisk}, cs.seq_J; variables = cs.vars, parameters = cs.params)
        cw.I_J_pt_dd = ModelKit.interpreter(DDDisk, cs.seq_J; variables = cs.vars, parameters = cs.params)
    end
    return cw
end

@noinline function _ensure_arb!(cw::_ChartWorkspace, prec::Int)
    if cw.I_F_arb === nothing
        cs = cw.cs
        cw.I_F_arb = arb_tm_interpreter(cs.seq_F, cs.vars, cs.params, prec)
        cw.I_J_arb = arb_tm_interpreter(cs.seq_J, cs.vars, cs.params, prec)
        cw.I_F_pt_arb = ModelKit.interpreter(AcbRefVector, cs.seq_F; variables = cs.vars, parameters = cs.params)
        cw.I_J_pt_arb = ModelKit.interpreter(AcbRefVector, cs.seq_J; variables = cs.vars, parameters = cs.params)
        ModelKit.setprecision!(cw.I_F_pt_arb, prec)
        ModelKit.setprecision!(cw.I_J_pt_arb, prec)
        cw.arb_prec = prec
    elseif cw.arb_prec != prec
        ModelKit.setprecision!(cw.I_F_arb, prec)
        ModelKit.setprecision!(cw.I_J_arb, prec)
        ModelKit.setprecision!(cw.I_F_pt_arb, prec)
        ModelKit.setprecision!(cw.I_J_pt_arb, prec)
        cw.arb_prec = prec
    end
    return cw
end

# Lazily allocated DD scratch buffers (zero overhead on `:cdisk`-only paths)
mutable struct _DDTrackWork
    lu::SplitDDLU
    u::Vector{ComplexDF64}
    J0::Matrix{ComplexDF64}
    A0::Matrix{ComplexDF64}
    A1::Matrix{ComplexDF64}
    J1::Matrix{ComplexDF64}
    tmp_mat::Matrix{ComplexDF64}
    rhs::Vector{ComplexDF64}
    v1::Vector{ComplexDF64}
    v2::Vector{ComplexDF64}
    v3::Vector{ComplexDF64}
    x_tmp::Vector{ComplexDF64}
    p_tmp::Vector{ComplexDF64}
    tx::ModelKit.TaylorVector{4, ComplexDF64}
    tp::ModelKit.TaylorVector{2, ComplexDF64}
    X_pt::Vector{TaylorModel3{DDDisk}}
    X_tube::Vector{TaylorModel3{DDDisk}}
    P_tm::Vector{TaylorModel3{DDDisk}}
    F_tm::Vector{TaylorModel3{DDDisk}}
    J_tm::Matrix{TaylorModel3{DDDisk}}
    J_tm_vec::Vector{TaylorModel3{DDDisk}}
    AF_tm::Vector{TaylorModel3{DDDisk}}
    M_tm::Matrix{TaylorModel3{DDDisk}}
    x_pt::Vector{DDDisk}
    p_pt::Vector{DDDisk}
    f_pt::Vector{DDDisk}
    J_pt::Matrix{DDDisk}
    J_pt_vec::Vector{DDDisk}
    M_pt::Matrix{DDDisk}
end

@noinline function _DDTrackWork(n::Int, k::Int)
    J_tm = zeros(TaylorModel3{DDDisk}, n, n)
    J_pt = zeros(DDDisk, n, n)
    return _DDTrackWork(
        SplitDDLU(n),
        zeros(ComplexDF64, n), zeros(ComplexDF64, n, n),
        zeros(ComplexDF64, n, n), zeros(ComplexDF64, n, n),
        zeros(ComplexDF64, n, n), zeros(ComplexDF64, n, n),
        zeros(ComplexDF64, n), zeros(ComplexDF64, n), zeros(ComplexDF64, n), zeros(ComplexDF64, n),
        zeros(ComplexDF64, n), zeros(ComplexDF64, k),
        ModelKit.TaylorVector{4}(ComplexDF64, n), ModelKit.TaylorVector{2}(ComplexDF64, k),
        zeros(TaylorModel3{DDDisk}, n), zeros(TaylorModel3{DDDisk}, n),
        zeros(TaylorModel3{DDDisk}, k), zeros(TaylorModel3{DDDisk}, n),
        J_tm, vec(J_tm), zeros(TaylorModel3{DDDisk}, n), zeros(TaylorModel3{DDDisk}, n, n),
        zeros(DDDisk, n), zeros(DDDisk, k), zeros(DDDisk, n), J_pt, vec(J_pt), zeros(DDDisk, n, n),
    )
end

mutable struct CertifiedTrackerWorkspace
    prob::_CertifiedProblem
    n::Int
    k::Int
    chart_ws::Vector{_ChartWorkspace}
    # Float64 predictor & LA buffers
    lu_f64::SplitLU
    inverse_block::Union{Nothing, LA.InverseBlock}
    u_f64::Vector{ComplexF64}
    J0_f64::Matrix{ComplexF64}
    Js_f64::Matrix{ComplexF64}
    A0_f64::Matrix{ComplexF64}
    A1_f64::Matrix{ComplexF64}
    As_f64::Matrix{ComplexF64}
    J1_f64::Matrix{ComplexF64}
    tmp_mat_f64::Matrix{ComplexF64}
    rhs_f64::Vector{ComplexF64}
    v1_f64::Vector{ComplexF64}
    v2_f64::Vector{ComplexF64}
    v3_f64::Vector{ComplexF64}
    x_tmp_f64::Vector{ComplexF64}
    p_tmp_f64::Vector{ComplexF64}
    tx_f64::ModelKit.TaylorVector{4, ComplexF64}
    tp_f64::ModelKit.TaylorVector{2, ComplexF64}
    # CDisk TM buffers
    X_pt_cd::Vector{TaylorModel3{CDisk}}
    X_tube_cd::Vector{TaylorModel3{CDisk}}
    P_tm_cd::Vector{TaylorModel3{CDisk}}
    F_tm_cd::Vector{TaylorModel3{CDisk}}
    J_tm_cd::Matrix{TaylorModel3{CDisk}}
    J_tm_cd_vec::Vector{TaylorModel3{CDisk}}
    AF_tm_cd::Vector{TaylorModel3{CDisk}}
    M_tm_cd::Matrix{TaylorModel3{CDisk}}
    # Point CDisk buffers
    x_pt_cd::Vector{CDisk}
    p_pt_cd::Vector{CDisk}
    f_pt_cd::Vector{CDisk}
    J_pt_cd::Matrix{CDisk}
    J_pt_cd_vec::Vector{CDisk}
    M_pt_cd::Matrix{CDisk}
    # Rump BLAS split buffers (for n >= 8)
    P_re::Matrix{Float64}
    P_im::Matrix{Float64}
    P_abs::Matrix{Float64}
    B_re::Matrix{Float64}
    B_im::Matrix{Float64}
    B_r::Matrix{Float64}
    C_re::Matrix{Float64}
    C_im::Matrix{Float64}
    C_r::Matrix{Float64}
    T_mat::Matrix{Float64}
    # Scalar scratch vectors
    r_vec::Vector{Float64}
    r_core::Vector{Float64}
    r_uniq::Vector{Float64}
    r_core_next::Vector{Float64}
    r_uniq_next::Vector{Float64}
    y_vec::Vector{Float64}
    q_vec::Vector{Float64}
    q0_vec::Vector{Float64}
    y0_vec::Vector{Float64}
    # Lazy DD buffers
    dd::Union{Nothing, _DDTrackWork}
    # Overdetermined check interpreters (allocated only when prob.is_overdetermined)
    orig_I_dd::Union{Nothing, ModelKit.Interpreter{Vector{DDDisk}}}
    orig_I_arb::Union{Nothing, ModelKit.Interpreter{AcbRefVector}}
    orig_arb_prec::Int
end

@inline function _ensure_dd_work!(ws::CertifiedTrackerWorkspace)::_DDTrackWork
    dd = ws.dd
    if dd === nothing
        dd = _DDTrackWork(ws.n, ws.k)
        ws.dd = dd
    end
    return dd
end

function CertifiedTrackerWorkspace(prob::_CertifiedProblem)
    n, k = prob.n, prob.k
    chart_ws = [_ChartWorkspace(cs) for cs in prob.charts]
    orig_I_dd = prob.is_overdetermined ?
        ModelKit.interpreter(
            DDDisk, prob.orig_seq_F::ModelKit.InstructionSequence;
            variables = prob.orig_vars, parameters = prob.orig_params
        ) : nothing
    J_tm_cd = zeros(TaylorModel3{CDisk}, n, n)
    J_pt_cd = zeros(CDisk, n, n)
    return CertifiedTrackerWorkspace(
        prob, n, k, chart_ws,
        SplitLU(n), LA.inverse_block(n),
        zeros(ComplexF64, n), zeros(ComplexF64, n, n), zeros(ComplexF64, n, n),
        zeros(ComplexF64, n, n), zeros(ComplexF64, n, n), zeros(ComplexF64, n, n),
        zeros(ComplexF64, n, n), zeros(ComplexF64, n, n),
        zeros(ComplexF64, n), zeros(ComplexF64, n), zeros(ComplexF64, n), zeros(ComplexF64, n),
        zeros(ComplexF64, n), zeros(ComplexF64, k),
        ModelKit.TaylorVector{4}(ComplexF64, n), ModelKit.TaylorVector{2}(ComplexF64, k),
        zeros(TaylorModel3{CDisk}, n), zeros(TaylorModel3{CDisk}, n),
        zeros(TaylorModel3{CDisk}, k), zeros(TaylorModel3{CDisk}, n),
        J_tm_cd, vec(J_tm_cd), zeros(TaylorModel3{CDisk}, n), zeros(TaylorModel3{CDisk}, n, n),
        zeros(CDisk, n), zeros(CDisk, k), zeros(CDisk, n), J_pt_cd, vec(J_pt_cd), zeros(CDisk, n, n),
        zeros(Float64, n, n), zeros(Float64, n, n), zeros(Float64, n, n),
        zeros(Float64, n, n), zeros(Float64, n, n), zeros(Float64, n, n),
        zeros(Float64, n, n), zeros(Float64, n, n), zeros(Float64, n, n), zeros(Float64, n, n),
        zeros(Float64, n), zeros(Float64, n), zeros(Float64, n),
        zeros(Float64, n), zeros(Float64, n),
        zeros(Float64, n), zeros(Float64, n), zeros(Float64, n), zeros(Float64, n),
        nothing, orig_I_dd, nothing, 0,
    )
end

###############################################################################
## Rigorous Matrix-Vector & Matrix-Matrix Kernels (CDisk, DDDisk, Acb)
###############################################################################

# Rigorous point_mat * disk_vec: dst[i] = Σ_j P[i, j] * v[j]
@inline function _point_mat_disk_vec_mul!(
        dst::Vector{CDisk},
        P::Matrix{ComplexF64},
        v::Vector{CDisk},
        n::Int,
    )
    u_k = (2 * n + 4) * BALL_U
    γ_safe = u_k < 0.5 ? (2.0 * u_k) / (1.0 - u_k) : Inf
    rad_scale = 1.0 + (n + 4) * BALL_U
    underflow = (n + 4) * floatmin(Float64)
    @inbounds for i in 1:n
        re = 0.0; im = 0.0; rad = 0.0
        for j in 1:n
            p = P[i, j]; bj = v[j]
            pr, pi = real(p), imag(p)
            br, bi = real(bj.m), imag(bj.m)
            re = muladd(pr, br, muladd(-pi, bi, re))
            im = muladd(pr, bi, muladd(pi, br, im))
            rad = muladd(abs_up(p), muladd(γ_safe, abs_up(bj.m), bj.r), rad)
        end
        dst[i] = CDisk(ComplexF64(re, im), fma(rad, rad_scale, underflow))
    end
    return dst
end

# Small products use SIMD to avoid BLAS contention between tracking workers.
const _CERTIFIED_BLAS_MIN_N = 28

@inline function _dgemm_small_or_blas!(C::Matrix{Float64}, A::Matrix{Float64}, B::Matrix{Float64}, n::Int)
    if n < _CERTIFIED_BLAS_MIN_N
        @inbounds for j in 1:n
            for i in 1:n
                C[i, j] = 0.0
            end
            for k in 1:n
                bkj = B[k, j]
                @simd for i in 1:n
                    C[i, j] = muladd(A[i, k], bkj, C[i, j])
                end
            end
        end
    else
        LinearAlgebra.mul!(C, A, B)
    end
    return C
end

@inline function _zgemm_small_or_blas!(C::Matrix{ComplexF64}, A::Matrix{ComplexF64}, B::Matrix{ComplexF64}, n::Int)
    if n < _CERTIFIED_BLAS_MIN_N
        @inbounds for j in 1:n
            for i in 1:n
                C[i, j] = zero(ComplexF64)
            end
            for k in 1:n
                bkj = B[k, j]
                @simd for i in 1:n
                    C[i, j] += A[i, k] * bkj
                end
            end
        end
    else
        LinearAlgebra.mul!(C, A, B)
    end
    return C
end

# Sound C = P * B for ComplexF64 matrix P and CDisk matrix B (Rump split for n ≥ 8).
function _point_mat_disk_mat_mul!(
        ws::CertifiedTrackerWorkspace,
        C::Matrix{CDisk},
        P::Matrix{ComplexF64},
        B::Matrix{CDisk},
        n::Int,
    )
    u_k = (2 * n + 4) * BALL_U
    γ_safe = u_k < 0.5 ? (2.0 * u_k) / (1.0 - u_k) : Inf
    rad_scale = 1.0 + (n + 4) * BALL_U
    underflow = (n + 4) * floatmin(Float64)
    if n < 8
        @inbounds for j in 1:n, i in 1:n
            re = 0.0; im = 0.0; rad = 0.0
            for k in 1:n
                p = P[i, k]; bk = B[k, j]
                pr, pi = real(p), imag(p)
                br, bi = real(bk.m), imag(bk.m)
                re = muladd(pr, br, muladd(-pi, bi, re))
                im = muladd(pr, bi, muladd(pi, br, im))
                rad = muladd(abs_up(p), muladd(γ_safe, abs_up(bk.m), bk.r), rad)
            end
            C[i, j] = CDisk(ComplexF64(re, im), fma(rad, rad_scale, underflow))
        end
        return C
    end
    P_re, P_im, P_abs = ws.P_re, ws.P_im, ws.P_abs
    B_re, B_im, B_r = ws.B_re, ws.B_im, ws.B_r
    C_re, C_im, C_r, T_mat = ws.C_re, ws.C_im, ws.C_r, ws.T_mat
    @inbounds for j in 1:n, i in 1:n
        p = P[i, j]
        P_re[i, j] = real(p); P_im[i, j] = imag(p); P_abs[i, j] = abs_up(p)
        b = B[i, j]
        B_re[i, j] = real(b.m); B_im[i, j] = imag(b.m)
        B_r[i, j] = fma(γ_safe, abs_up(b.m), b.r)
    end
    _dgemm_small_or_blas!(C_re, P_re, B_re, n)
    _dgemm_small_or_blas!(T_mat, P_im, B_im, n)
    @inbounds @simd for idx in eachindex(C_re)
        C_re[idx] -= T_mat[idx]
    end
    _dgemm_small_or_blas!(C_im, P_re, B_im, n)
    _dgemm_small_or_blas!(T_mat, P_im, B_re, n)
    @inbounds @simd for idx in eachindex(C_im)
        C_im[idx] += T_mat[idx]
    end
    _dgemm_small_or_blas!(C_r, P_abs, B_r, n)
    @inbounds for j in 1:n, i in 1:n
        C[i, j] = CDisk(ComplexF64(C_re[i, j], C_im[i, j]), fma(C_r[i, j], rad_scale, underflow))
    end
    return C
end

# Shared FMA dot product: Σ_{k=1}^n (A0[i, k] + A1[i, k] τ) * B[col_offset + k]
@inline function _precond_tm_dot_cd(
        A0::Matrix{ComplexF64},
        A1::Matrix{ComplexF64},
        B::AbstractArray{TaylorModel3{CDisk}},
        i::Int,
        col_offset::Int,
        n::Int,
        γ_safe::Float64,
        rad_s0::Float64,
        uf0::Float64,
        rad_s1::Float64,
        uf1::Float64,
        negate::Bool,
        diag_one::Bool,
    )
    r0 = 0.0; i0 = 0.0; e0 = 0.0
    r1 = 0.0; i1 = 0.0; e1 = 0.0
    r2 = 0.0; i2 = 0.0; e2 = 0.0
    r3 = 0.0; i3 = 0.0; e3 = 0.0
    r4 = 0.0; i4 = 0.0; e4 = 0.0
    r5 = 0.0; i5 = 0.0; e5 = 0.0
    @inbounds for k in 1:n
        a0 = A0[i, k]; a0r = real(a0); a0i = imag(a0); a0a = abs_up(a0)
        a1 = A1[i, k]; a1r = real(a1); a1i = imag(a1); a1a = abs_up(a1)
        bt = B[col_offset + k]
        f0, f1, f2, f3, f4 = bt.c0, bt.c1, bt.c2, bt.c3, bt.c4
        b0r, b0i = real(f0.m), imag(f0.m)
        r0 = muladd(a0r, b0r, muladd(-a0i, b0i, r0))
        i0 = muladd(a0r, b0i, muladd(a0i, b0r, i0))
        e0 = muladd(a0a, muladd(γ_safe, abs_up(f0.m), f0.r), e0)
        b1r, b1i = real(f1.m), imag(f1.m)
        r1 = muladd(a0r, b1r, muladd(-a0i, b1i, muladd(a1r, b0r, muladd(-a1i, b0i, r1))))
        i1 = muladd(a0r, b1i, muladd(a0i, b1r, muladd(a1r, b0i, muladd(a1i, b0r, i1))))
        e1 = muladd(a0a, muladd(γ_safe, abs_up(f1.m), f1.r), muladd(a1a, muladd(γ_safe, abs_up(f0.m), f0.r), e1))
        b2r, b2i = real(f2.m), imag(f2.m)
        r2 = muladd(a0r, b2r, muladd(-a0i, b2i, muladd(a1r, b1r, muladd(-a1i, b1i, r2))))
        i2 = muladd(a0r, b2i, muladd(a0i, b2r, muladd(a1r, b1i, muladd(a1i, b1r, i2))))
        e2 = muladd(a0a, muladd(γ_safe, abs_up(f2.m), f2.r), muladd(a1a, muladd(γ_safe, abs_up(f1.m), f1.r), e2))
        b3r, b3i = real(f3.m), imag(f3.m)
        r3 = muladd(a0r, b3r, muladd(-a0i, b3i, muladd(a1r, b2r, muladd(-a1i, b2i, r3))))
        i3 = muladd(a0r, b3i, muladd(a0i, b3r, muladd(a1r, b2i, muladd(a1i, b2r, i3))))
        e3 = muladd(a0a, muladd(γ_safe, abs_up(f3.m), f3.r), muladd(a1a, muladd(γ_safe, abs_up(f2.m), f2.r), e3))
        b4r, b4i = real(f4.m), imag(f4.m)
        r4 = muladd(a0r, b4r, muladd(-a0i, b4i, muladd(a1r, b3r, muladd(-a1i, b3i, r4))))
        i4 = muladd(a0r, b4i, muladd(a0i, b4r, muladd(a1r, b3i, muladd(a1i, b3r, i4))))
        e4 = muladd(a0a, muladd(γ_safe, abs_up(f4.m), f4.r), muladd(a1a, muladd(γ_safe, abs_up(f3.m), f3.r), e4))
        r5 = muladd(a1r, b4r, muladd(-a1i, b4i, r5))
        i5 = muladd(a1r, b4i, muladd(a1i, b4r, i5))
        e5 = muladd(a1a, muladd(γ_safe, abs_up(f4.m), f4.r), e5)
    end
    if negate
        c0_raw = CDisk(ComplexF64(r0, i0), fma(e0, rad_s1, uf1))
        c0 = diag_one ? (one(CDisk) - c0_raw) : (-c0_raw)
        c1 = CDisk(ComplexF64(-r1, -i1), fma(e1, rad_s1, uf1))
        c2 = CDisk(ComplexF64(-r2, -i2), fma(e2, rad_s1, uf1))
        c3 = CDisk(ComplexF64(-r3, -i3), fma(e3, rad_s1, uf1))
        c4 = CDisk(ComplexF64(-r4, -i4), fma(e4, rad_s1, uf1)) +
            mul_01(CDisk(ComplexF64(-r5, -i5), fma(e5, rad_s1, uf1)))
        return TaylorModel3{CDisk}(c0, c1, c2, c3, c4)
    end
    c0 = CDisk(ComplexF64(r0, i0), fma(e0, rad_s0, uf0))
    c1 = CDisk(ComplexF64(r1, i1), fma(e1, rad_s1, uf1))
    c2 = CDisk(ComplexF64(r2, i2), fma(e2, rad_s1, uf1))
    c3 = CDisk(ComplexF64(r3, i3), fma(e3, rad_s1, uf1))
    c4 = CDisk(ComplexF64(r4, i4), fma(e4, rad_s1, uf1)) +
        mul_01(CDisk(ComplexF64(r5, i5), fma(e5, rad_s0, uf0)))
    return TaylorModel3{CDisk}(c0, c1, c2, c3, c4)
end

@inline _tm_get(t::TaylorModel3, d::Int) =
    d == 0 ? t.c0 : d == 1 ? t.c1 : d == 2 ? t.c2 : d == 3 ? t.c3 : t.c4
@inline _tm_set(t::TaylorModel3{B}, d::Int, v::B) where {B} =
    d == 0 ? TaylorModel3{B}(v, t.c1, t.c2, t.c3, t.c4) :
    d == 1 ? TaylorModel3{B}(t.c0, v, t.c2, t.c3, t.c4) :
    d == 2 ? TaylorModel3{B}(t.c0, t.c1, v, t.c3, t.c4) :
    d == 3 ? TaylorModel3{B}(t.c0, t.c1, t.c2, v, t.c4) :
    TaylorModel3{B}(t.c0, t.c1, t.c2, t.c3, v)

# Compute AF_tm = (A0 + A1*τ) * F_tm directly into ws.AF_tm_cd (zero allocations)
function _apply_precond_vec_cd!(
        ws::CertifiedTrackerWorkspace,
        A0::Matrix{ComplexF64},
        A1::Matrix{ComplexF64},
        F_tm::Vector{TaylorModel3{CDisk}},
        n::Int,
    )
    AF = ws.AF_tm_cd
    u_k = (4 * n + 4) * BALL_U
    γ_safe = u_k < 0.5 ? (2.0 * u_k) / (1.0 - u_k) : Inf
    rad_s0 = 1.0 + (n + 4) * BALL_U; uf0 = (n + 4) * floatmin(Float64)
    rad_s1 = 1.0 + (2n + 4) * BALL_U; uf1 = (2n + 4) * floatmin(Float64)
    @inbounds for i in 1:n
        AF[i] = _precond_tm_dot_cd(A0, A1, F_tm, i, 0, n, γ_safe, rad_s0, uf0, rad_s1, uf1, false, false)
    end
    return AF
end

# Compute M_tm = I - (A0 + A1*τ) * J_tm directly into ws.M_tm_cd
function _apply_precond_mat_cd!(
        ws::CertifiedTrackerWorkspace,
        A0::Matrix{ComplexF64},
        A1::Matrix{ComplexF64},
        J_tm::Matrix{TaylorModel3{CDisk}},
        n::Int,
    )
    M = ws.M_tm_cd
    if n < 8
        u_k = (4 * n + 4) * BALL_U
        γ_safe = u_k < 0.5 ? (2.0 * u_k) / (1.0 - u_k) : Inf
        rad_s = 1.0 + (2n + 6) * BALL_U; uf = (2n + 6) * floatmin(Float64)
        @inbounds for j in 1:n
            off = (j - 1) * n
            for i in 1:n
                M[i, j] = _precond_tm_dot_cd(A0, A1, J_tm, i, off, n, γ_safe, rad_s, uf, rad_s, uf, true, i == j)
            end
        end
        return M
    end
    # Large n ≥ 8: Rump BLAS split per degree (0..4) for both A0 and A1
    B_tmp, C_tmp = ws.J_pt_cd, ws.M_pt_cd
    zc = zero(CDisk)
    for d in 0:4
        @inbounds for idx in eachindex(B_tmp)
            B_tmp[idx] = _tm_get(J_tm[idx], d)
        end
        _point_mat_disk_mat_mul!(ws, C_tmp, A0, B_tmp, n)
        if d == 0
            @inbounds for j in 1:n, i in 1:n
                c0 = i == j ? (one(CDisk) - C_tmp[i, j]) : (-C_tmp[i, j])
                M[i, j] = TaylorModel3{CDisk}(c0, zc, zc, zc, zc)
            end
        else
            @inbounds for idx in eachindex(M)
                M[idx] = _tm_set(M[idx], d, _tm_get(M[idx], d) - C_tmp[idx])
            end
        end
        _point_mat_disk_mat_mul!(ws, C_tmp, A1, B_tmp, n)
        if d < 4
            @inbounds for idx in eachindex(M)
                M[idx] = _tm_set(M[idx], d + 1, -C_tmp[idx])
            end
        else
            @inbounds for idx in eachindex(M)
                mt = M[idx]
                M[idx] = TaylorModel3{CDisk}(mt.c0, mt.c1, mt.c2, mt.c3, mt.c4 - mul_01(C_tmp[idx]))
            end
        end
    end
    return M
end

# DD Taylor-model preconditioner application (vector or matrix)
function _apply_precond_dd!(
        dst::AbstractArray{TaylorModel3{DDDisk}},
        A0::Matrix{ComplexDF64},
        A1::Matrix{ComplexDF64},
        src::AbstractArray{TaylorModel3{DDDisk}},
        n::Int,
        is_mat::Bool,
    )
    zd = zero(DDDisk)
    ncols = is_mat ? n : 1
    @inbounds for j in 1:ncols
        off = (j - 1) * n
        for i in 1:n
            acc = zero(TaylorModel3{DDDisk})
            for k in 1:n
                a_tm = TaylorModel3{DDDisk}(DDDisk(A0[i, k]), DDDisk(A1[i, k]), zd, zd, zd)
                acc += a_tm * src[off + k]
            end
            dst[off + i] = is_mat ? (i == j ? (one(TaylorModel3{DDDisk}) - acc) : (-acc)) : acc
        end
    end
    return dst
end

###############################################################################
## Exact Parameter Evaluation Helpers Along Segment [p_start, p_end]
###############################################################################

struct _ExactSegment
    p0_exact::Vector{Any}
    p1_exact::Vector{Any}
    p0_dd::Vector{DDDisk}
    dp_dd::Vector{DDDisk}
    p0_f64::Vector{ComplexF64}
    dp_f64::Vector{ComplexF64}
    p0_cdf::Vector{ComplexDF64}
    dp_cdf::Vector{ComplexDF64}
end

@inline _dd_hl(h::Float64, l::Float64) = Float64x2(h) + Float64x2(l)
@inline _cdf_from_dddisk(d::DDDisk) = ComplexDF64(_dd_hl(d.rh, d.rl), _dd_hl(d.ih, d.il))
@inline _f64_from_dddisk(d::DDDisk) = ComplexF64(d.rh + d.rl, d.ih + d.il)

function _make_exact_segment(p0::AbstractVector, p1::AbstractVector)
    k = length(p0)
    length(p1) == k || throw(DimensionMismatch("segment endpoints must have equal length"))
    p0_ex = Any[p0[j] for j in 1:k]
    p1_ex = Any[p1[j] for j in 1:k]
    p0_dd = DDDisk[DDDisk(p0_ex[j]) for j in 1:k]
    p1_dd = DDDisk[DDDisk(p1_ex[j]) for j in 1:k]
    dp_dd = DDDisk[p1_dd[j] - p0_dd[j] for j in 1:k]
    p0_f64 = ComplexF64[_f64_from_dddisk(p0_dd[j]) for j in 1:k]
    dp_f64 = ComplexF64[_f64_from_dddisk(dp_dd[j]) for j in 1:k]
    p0_cdf = ComplexDF64[_cdf_from_dddisk(p0_dd[j]) for j in 1:k]
    dp_cdf = ComplexDF64[_cdf_from_dddisk(dp_dd[j]) for j in 1:k]
    return _ExactSegment(p0_ex, p1_ex, p0_dd, dp_dd, p0_f64, dp_f64, p0_cdf, dp_cdf)
end

@inline function _fill_param_f64!(dst::Vector{ComplexF64}, seg::_ExactSegment, t_dd::Float64x2)
    t_f = Float64(t_dd)
    @inbounds for j in eachindex(dst)
        dst[j] = seg.p0_f64[j] + t_f * seg.dp_f64[j]
    end
    return dst
end
@inline function _fill_param_cdf!(dst::Vector{ComplexDF64}, seg::_ExactSegment, t_dd::Float64x2)
    @inbounds for j in eachindex(dst)
        dst[j] = seg.p0_cdf[j] + t_dd * seg.dp_cdf[j]
    end
    return dst
end
@inline function _fill_param_pt_cd!(dst::Vector{CDisk}, seg::_ExactSegment, t_dd::Float64x2)
    td = DDDisk(t_dd)
    @inbounds for j in eachindex(dst)
        dst[j] = CDisk(seg.p0_dd[j] + td * seg.dp_dd[j])
    end
    return dst
end
@inline function _fill_param_tm!(dst::Vector{TaylorModel3{B}}, seg::_ExactSegment, t_dd::Float64x2, h::Float64) where {B <: ModelKit.AbstractDisk}
    td = DDDisk(t_dd); hd = DDDisk(h); z = zero(B)
    @inbounds for j in eachindex(dst)
        c0 = B === CDisk ? CDisk(seg.p0_dd[j] + td * seg.dp_dd[j]) : (seg.p0_dd[j] + td * seg.dp_dd[j])
        c1 = B === CDisk ? CDisk(hd * seg.dp_dd[j]) : (hd * seg.dp_dd[j])
        dst[j] = TaylorModel3{B}(c0, c1, z, z, z)
    end
    return dst
end

@noinline function _fill_param_pt_arb!(dst::AcbRefVector, seg::_ExactSegment, t_arb::Arblib.Arb, prec::Int)
    k = length(dst)
    t_acb = Acb(prec = prec); Arblib.set!(Arblib.realref(t_acb), t_arb)
    one_acb = Acb(prec = prec); Arblib.one!(one_acb)
    one_m_t = Acb(prec = prec); Arblib.sub!(one_m_t, one_acb, t_acb)
    tmp1 = Acb(prec = prec); tmp2 = Acb(prec = prec)
    for j in 1:k
        Arblib.mul!(tmp1, one_m_t, ModelKit.acb_from_exact(seg.p0_exact[j], prec))
        Arblib.mul!(tmp2, t_acb, ModelKit.acb_from_exact(seg.p1_exact[j], prec))
        Arblib.add!(dst[j], tmp1, tmp2)
    end
    return dst
end

@noinline function _fill_param_tm_arb(seg::_ExactSegment, t_arb::Arblib.Arb, h_arb::Arblib.Arb, prec::Int)
    k = length(seg.p0_exact)
    out = Vector{TaylorModel3{Acb}}(undef, k)
    t_acb = Acb(prec = prec); Arblib.set!(Arblib.realref(t_acb), t_arb)
    one_acb = Acb(prec = prec); Arblib.one!(one_acb)
    one_m_t = Acb(prec = prec); Arblib.sub!(one_m_t, one_acb, t_acb)
    h_acb = Acb(prec = prec); Arblib.set!(Arblib.realref(h_acb), h_arb)
    z = Acb(prec = prec)
    for j in 1:k
        p0_a = ModelKit.acb_from_exact(seg.p0_exact[j], prec)
        p1_a = ModelKit.acb_from_exact(seg.p1_exact[j], prec)
        dp_a = Acb(prec = prec); Arblib.sub!(dp_a, p1_a, p0_a)
        c0 = Acb(prec = prec)
        t1 = Acb(prec = prec); Arblib.mul!(t1, one_m_t, p0_a)
        t2 = Acb(prec = prec); Arblib.mul!(t2, t_acb, p1_a)
        Arblib.add!(c0, t1, t2)
        c1 = Acb(prec = prec); Arblib.mul!(c1, h_acb, dp_a)
        out[j] = TaylorModel3{Acb}(c0, c1, copy(z), copy(z), copy(z))
    end
    return out
end

###############################################################################
## Point Box Certification & Tightening (CDisk -> DDDisk -> Arb)
###############################################################################

# Shared Newton polish for Float64 or ComplexDF64 point vectors
function _newton_polish_vec!(
        sys_w::ModelKit.InterpretedSystem,
        u::Vector{T},
        J0::Matrix{T},
        lu,
        rhs::Vector{T},
        x::Vector{T},
        p::Vector{T},
        max_iters::Int,
        tol::Float64,
    ) where {T}
    n = length(x)
    for _ in 1:max_iters
        ModelKit.evaluate_and_jacobian!(u, J0, sys_w, x, p)
        (all(isfinite, u) && all(isfinite, J0)) || break
        factorize!(lu, J0)
        LinearAlgebra.issuccess(lu) || break
        LinearAlgebra.ldiv!(rhs, lu, u)
        max_rel = 0.0
        @inbounds for i in 1:n
            d = rhs[i]
            isfinite(d) || (max_rel = Inf; break)
            x[i] -= d
            r = Float64(abs(d)) / max(1.0, Float64(abs(x[i])))
            r > max_rel && (max_rel = r)
        end
        (!isfinite(max_rel) || max_rel <= tol) && break
    end
    return x
end

# Shared CDisk point-Jacobian Krawczyk check for trial radii `r`:
# assumes `ws.y_vec` already holds `|A * F(x)|` (or computes it when `eval_f = true`).
function _check_pt_jac_cd!(
        ws::CertifiedTrackerWorkspace,
        cw::_ChartWorkspace,
        x::Vector{ComplexF64},
        r::Vector{Float64},
        A::Matrix{ComplexF64},
        p_cd::Vector{CDisk},
        eval_f::Bool,
    )
    n = ws.n
    if eval_f
        @inbounds for i in 1:n
            ws.x_pt_cd[i] = CDisk(x[i])
        end
        ModelKit.execute!(ws.f_pt_cd, cw.I_F_pt_cd, ws.x_pt_cd, p_cd)
        all(isfinite, ws.f_pt_cd) || return (false, Inf, Inf)
        _point_mat_disk_vec_mul!(ws.x_pt_cd, A, ws.f_pt_cd, n)
        @inbounds for i in 1:n
            ws.y_vec[i] = disk_mag(ws.x_pt_cd[i])
        end
    end
    @inbounds for i in 1:n
        ws.f_pt_cd[i] = CDisk(x[i], r[i])
    end
    ModelKit.execute!(ws.J_pt_cd_vec, cw.I_J_pt_cd, ws.f_pt_cd, p_cd)
    all(isfinite, ws.J_pt_cd) || return (false, Inf, Inf)
    _point_mat_disk_mat_mul!(ws, ws.M_pt_cd, A, ws.J_pt_cd, n)
    @inbounds for i in 1:n
        ws.M_pt_cd[i, i] = one(CDisk) - ws.M_pt_cd[i, i]
    end
    rad_scale = 1.0 + (n + 4) * BALL_U
    underflow = (n + 4) * floatmin(Float64)
    all_ok = true
    ρ_max = 0.0; d_max = 0.0
    @inbounds for i in 1:n
        s = 0.0
        for j in 1:n
            s = muladd(disk_mag(ws.M_pt_cd[i, j]), r[j], s)
        end
        qi = fma(s, rad_scale, underflow)
        ws.q_vec[i] = qi
        ki = up(ws.y_vec[i] + qi)
        ws.r_core[i] = ki
        ri = r[i]
        di = up(qi / ri); ρi = up(ki / ri)
        di > d_max && (d_max = di)
        ρi > ρ_max && (ρ_max = ρi)
        (isfinite(ki) && ki < ri) || (all_ok = false)
    end
    return (all_ok, ρ_max, d_max)
end

function _certify_point_box!(
        ws::CertifiedTrackerWorkspace,
        chart::Int,
        x_in::AbstractVector,
        p_exact::AbstractVector;
        max_precision::Int = 1024,
        start_precision::Int = 128,
    )
    n, k = ws.n, ws.k
    cw = ws.chart_ws[chart + 1]
    has_arb_input = (x_in isa AbstractVector{Acb}) || any(z -> z isa Acb || z isa Arblib.AcbRef, p_exact)
    p_dd = has_arb_input ? DDDisk[] : DDDisk[DDDisk(p_exact[j]) for j in 1:k]
    p_f64_ok = !has_arb_input && all(isfinite, p_dd)
    x0_f64 = Vector{ComplexF64}(undef, n)
    x_f64_ok = true
    @inbounds for i in 1:n
        xi = x_in[i]
        v = xi isa Acb ? ComplexF64(
                Float64(Arblib.midref(Arblib.realref(xi))),
                Float64(Arblib.midref(Arblib.imagref(xi)))
            ) : ComplexF64(xi)
        isfinite(v) || (x_f64_ok = false; break)
        x0_f64[i] = v
    end

    if p_f64_ok && x_f64_ok
        p_f64 = ws.p_tmp_f64
        @inbounds for j in 1:k
            p_f64[j] = _f64_from_dddisk(p_dd[j])
        end
        _newton_polish_vec!(cw.sys_w, ws.u_f64, ws.J0_f64, ws.lu_f64, ws.rhs_f64, x0_f64, p_f64, 6, 1.0e-15)
        box_cd = _point_krawczyk_cd!(ws, cw, chart, x0_f64, p_dd)
        box_cd !== nothing && return (true, box_cd, :cdisk, 53)

        # Try DD Newton polish + DDDisk point Krawczyk
        _ensure_full_dd!(cw)
        dd = _ensure_dd_work!(ws)
        x0_dd = Vector{ComplexDF64}(undef, n)
        keep_hi = eltype(x_in) <: Union{BigFloat, Complex{BigFloat}, Rational, Complex{<:Rational}, Acb}
        @inbounds for i in 1:n
            xi = x_in[i]
            x0_dd[i] = keep_hi ? (xi isa ComplexDF64 ? xi : (xi isa Acb ? ComplexDF64(x0_f64[i]) : _cdf_from_dddisk(DDDisk(xi)))) :
                ComplexDF64(x0_f64[i])
        end
        @inbounds for j in 1:k
            dd.p_tmp[j] = _cdf_from_dddisk(p_dd[j])
        end
        _newton_polish_vec!(cw.sys_w, dd.u, dd.J0, dd.lu, dd.rhs, x0_dd, dd.p_tmp, 6, 1.0e-30)
        box_dd = _point_krawczyk_dd!(ws, cw, chart, x0_dd, p_dd)
        box_dd !== nothing && return (true, box_dd, :dddisk, 106)
    end

    prec = start_precision
    x_prev_arb::Union{Nothing, Vector{Acb}} = nothing
    while prec <= max_precision
        ok, box_arb, x_ref = _point_krawczyk_arb!(
            ws, cw, chart,
            x_prev_arb === nothing ? x_in : x_prev_arb, p_exact, prec
        )
        ok && return (true, box_arb::CertifiedBox, :arb, prec)
        x_ref !== nothing && (x_prev_arb = x_ref)
        prec *= 2
    end
    dummy = CertifiedBox(zeros(ComplexF64, n), fill(Inf, n), zeros(Float64, n), chart)
    return (false, dummy, :arb, max_precision)
end

function _point_krawczyk_cd!(
        ws::CertifiedTrackerWorkspace,
        cw::_ChartWorkspace,
        chart::Int,
        x0::Vector{ComplexF64},
        p_dd::Vector{DDDisk},
    )
    n = ws.n
    p_f64, p_cd = ws.p_tmp_f64, ws.p_pt_cd
    @inbounds for j in 1:ws.k
        p_f64[j] = _f64_from_dddisk(p_dd[j])
        p_cd[j] = CDisk(p_dd[j])
        isfinite(p_cd[j]) || return nothing
    end
    ModelKit.evaluate_and_jacobian!(ws.u_f64, ws.J0_f64, cw.sys_w, x0, p_f64)
    all(isfinite, ws.J0_f64) || return nothing
    factorize!(ws.lu_f64, ws.J0_f64)
    LA.invert_split_lu!(ws.A0_f64, ws.lu_f64, ws.rhs_f64, ws.inverse_block) || return nothing

    for use_dd_res in (false, true)
        if !use_dd_res
            @inbounds for i in 1:n
                ws.x_pt_cd[i] = CDisk(x0[i])
            end
            ModelKit.execute!(ws.f_pt_cd, cw.I_F_pt_cd, ws.x_pt_cd, p_cd)
        else
            _ensure_mixed_dd!(cw)
            dd = _ensure_dd_work!(ws)
            @inbounds for i in 1:n
                dd.x_pt[i] = DDDisk(x0[i])
            end
            ModelKit.execute!(dd.f_pt, cw.I_F_pt_dd, dd.x_pt, p_dd)
            @inbounds for i in 1:n
                ws.f_pt_cd[i] = CDisk(dd.f_pt[i])
            end
        end
        all(isfinite, ws.f_pt_cd) || continue
        _point_mat_disk_vec_mul!(ws.x_pt_cd, ws.A0_f64, ws.f_pt_cd, n)
        ok_init = true
        @inbounds for i in 1:n
            yi = disk_mag(ws.x_pt_cd[i])
            ws.y_vec[i] = yi
            r0 = 4.0 * max(yi, 2.0 * BALL_U * max(1.0, abs_up(x0[i])), 1.0e-15)
            (isfinite(r0) && r0 > 0.0) || (ok_init = false; break)
            ws.r_vec[i] = r0
        end
        ok_init || continue
        for attempt in 1:5
            all_ok, _, _ = _check_pt_jac_cd!(ws, cw, x0, ws.r_vec, ws.A0_f64, p_cd, false)
            if all_ok
                u_rad = copy(ws.r_vec); c_rad = copy(ws.r_core)
                r_try = Float64[16.0 * ws.r_vec[i] for i in 1:n]
                inf_ok, _, _ = _check_pt_jac_cd!(ws, cw, x0, r_try, ws.A0_f64, p_cd, false)
                inf_ok && (u_rad = r_try)
                return CertifiedBox(copy(x0), c_rad, u_rad, chart)
            end
            attempt == 5 && break
            bumped = false
            @inbounds for i in 1:n
                need = 4.0 * max(up(ws.y_vec[i] + ws.q_vec[i]), 2.0 * BALL_U * max(1.0, abs_up(x0[i])))
                isfinite(need) || (bumped = false; break)
                if need > ws.r_vec[i]
                    ws.r_vec[i] = need; bumped = true
                end
            end
            bumped || break
        end
    end
    return nothing
end

@noinline function _point_krawczyk_dd!(
        ws::CertifiedTrackerWorkspace,
        cw::_ChartWorkspace,
        chart::Int,
        x0::Vector{ComplexDF64},
        p_dd::Vector{DDDisk},
    )
    n = ws.n
    dd = _ensure_dd_work!(ws)
    @inbounds for j in 1:ws.k
        dd.p_tmp[j] = _cdf_from_dddisk(p_dd[j])
    end
    ModelKit.evaluate_and_jacobian!(dd.u, dd.J0, cw.sys_w, x0, dd.p_tmp)
    all(isfinite, dd.J0) || return nothing
    factorize!(dd.lu, dd.J0)
    LA.invert_split_lu!(dd.A0, dd.lu, dd.rhs) || return nothing

    @inbounds for i in 1:n
        dd.x_pt[i] = DDDisk(x0[i])
    end
    ModelKit.execute!(dd.f_pt, cw.I_F_pt_dd, dd.x_pt, p_dd)
    all(isfinite, dd.f_pt) || return nothing
    @inbounds for i in 1:n
        acc = zero(DDDisk)
        for j in 1:n
            acc += DDDisk(dd.A0[i, j]) * dd.f_pt[j]
        end
        yi = dddisk_mag(acc)
        ws.y_vec[i] = yi
        r0 = 4.0 * max(yi, 1.0e-29 * max(1.0, Float64(abs(x0[i]))))
        (isfinite(r0) && r0 > 0.0) || return nothing
        ws.r_vec[i] = r0
    end
    rad_scale = 1.0 + (n + 4) * BALL_U; underflow = (n + 4) * floatmin(Float64)
    for attempt in 1:5
        @inbounds for i in 1:n
            xd = DDDisk(x0[i])
            dd.x_pt[i] = DDDisk(xd.rh, xd.rl, xd.ih, xd.il, ws.r_vec[i])
        end
        ModelKit.execute!(dd.J_pt_vec, cw.I_J_pt_dd, dd.x_pt, p_dd)
        all(isfinite, dd.J_pt) || return nothing
        all_ok = true
        @inbounds for i in 1:n
            s = 0.0
            for j in 1:n
                acc = zero(DDDisk)
                for k in 1:n
                    acc += DDDisk(dd.A0[i, k]) * dd.J_pt[k, j]
                end
                mij = i == j ? (one(DDDisk) - acc) : acc
                s = muladd(dddisk_mag(mij), ws.r_vec[j], s)
            end
            qi = fma(s, rad_scale, underflow)
            ws.q_vec[i] = qi
            ki = up(ws.y_vec[i] + qi)
            ws.r_core[i] = ki
            (isfinite(ki) && ki < ws.r_vec[i]) || (all_ok = false)
        end
        all_ok && return _dd_disk_box_to_arb(x0, ws.r_core, ws.r_vec, chart, 128)
        attempt == 5 && break
        bumped = false
        @inbounds for i in 1:n
            need = 4.0 * max(up(ws.y_vec[i] + ws.q_vec[i]), 1.0e-29 * max(1.0, Float64(abs(x0[i]))))
            isfinite(need) || return nothing
            if need > ws.r_vec[i]
                ws.r_vec[i] = need; bumped = true
            end
        end
        bumped || break
    end
    return nothing
end

@noinline function _copy_acb_vec_to_mat!(dst::AcbRefMatrix, src::AcbRefVector, n::Int)
    @inbounds for j in 1:n, i in 1:n
        Arblib.set!(dst[i, j], src[(j - 1) * n + i])
    end
    return dst
end

@noinline function _arb_l1_mag!(dst::Arblib.Mag, z::Union{Acb, Arblib.AcbRef}, re_m::Arblib.Mag, im_m::Arblib.Mag)
    Arblib.get!(re_m, Arblib.realref(z))
    Arblib.get!(im_m, Arblib.imagref(z))
    Arblib.add!(dst, re_m, im_m)
    return dst
end

@noinline function _point_krawczyk_arb!(
        ws::CertifiedTrackerWorkspace,
        cw::_ChartWorkspace,
        chart::Int,
        x_in::AbstractVector,
        p_exact::AbstractVector,
        prec::Int,
    )
    n, k = ws.n, ws.k
    _ensure_arb!(cw, prec)
    p_arb = AcbRefVector(k; prec = prec)
    for j in 1:k
        Arblib.set!(p_arb[j], ModelKit.acb_from_exact(p_exact[j], prec))
    end
    x_mid = AcbRefMatrix(n, 1; prec = prec)
    for i in 1:n
        Arblib.set!(x_mid[i, 1], ModelKit.acb_from_exact(x_in[i], prec))
        Arblib.get_mid!(x_mid[i, 1], x_mid[i, 1])
    end
    f_v = AcbRefMatrix(n, 1; prec = prec); Δ_v = AcbRefMatrix(n, 1; prec = prec)
    J_v = AcbRefVector(n * n; prec = prec)
    J_m = AcbRefMatrix(n, n; prec = prec); C_m = AcbRefMatrix(n, n; prec = prec)
    mag = Arblib.Mag(); tiny_rel = exp2(16 - prec)
    for _ in 1:10
        ModelKit.execute!(f_v, cw.I_F_pt_arb, x_mid, p_arb)
        ModelKit.execute!(J_v, cw.I_J_pt_arb, x_mid, p_arb)
        _copy_acb_vec_to_mat!(J_m, J_v, n)
        Bool(Arblib.approx_inv!(C_m, J_m)) || return (false, nothing, nothing)
        Arblib.mul!(Δ_v, C_m, f_v)
        max_rel = 0.0; ok_step = true
        for i in 1:n
            Bool(Arblib.isfinite(Δ_v[i, 1])) || (ok_step = false; break)
            Arblib.get!(mag, Δ_v[i, 1]); dm = Arblib.get(mag)
            Arblib.get!(mag, x_mid[i, 1]); xm = Arblib.get(mag)
            rel = dm / max(xm, exp2(-prec))
            rel > max_rel && (max_rel = rel)
        end
        ok_step || break
        Arblib.sub!(x_mid, x_mid, Δ_v)
        for i in 1:n
            Arblib.get_mid!(x_mid[i, 1], x_mid[i, 1])
        end
        max_rel <= tiny_rel && break
    end
    ModelKit.execute!(f_v, cw.I_F_pt_arb, x_mid, p_arb)
    ModelKit.execute!(J_v, cw.I_J_pt_arb, x_mid, p_arb)
    _copy_acb_vec_to_mat!(J_m, J_v, n)
    Bool(Arblib.approx_inv!(C_m, J_m)) || return (false, nothing, Acb[copy(x_mid[i, 1]) for i in 1:n])
    Arblib.mul!(Δ_v, C_m, f_v)

    eps_mags = [Arblib.Mag() for _ in 1:n]; y_mags = [Arblib.Mag() for _ in 1:n]
    tmp_m = Arblib.Mag()
    mach_m = Arblib.Mag(); Arblib.one!(mach_m); Arblib.mul_2exp!(mach_m, mach_m, -prec + 4)
    incr_m = Arblib.Mag(); Arblib.one!(incr_m); Arblib.mul_2exp!(incr_m, incr_m, max(4, div(prec, 8)))
    for i in 1:n
        Arblib.get!(y_mags[i], Δ_v[i, 1])
        Arblib.get!(tmp_m, x_mid[i, 1]); Arblib.mul!(tmp_m, tmp_m, mach_m)
        Arblib.max!(eps_mags[i], y_mags[i], tmp_m)
        Arblib.max!(eps_mags[i], eps_mags[i], mach_m)
        Arblib.mul!(eps_mags[i], eps_mags[i], incr_m)
    end
    x_box = AcbRefMatrix(n, 1; prec = prec); M_m = AcbRefMatrix(n, n; prec = prec)
    row_m = Arblib.Mag(); prod_m = Arblib.Mag(); l1_m = Arblib.Mag(); re_m = Arblib.Mag(); im_m = Arblib.Mag()
    k_mags = [Arblib.Mag() for _ in 1:n]
    for attempt in 1:5
        for i in 1:n
            Arblib.set!(x_box[i, 1], x_mid[i, 1]); Arblib.add_error!(x_box[i, 1], eps_mags[i])
        end
        ModelKit.execute!(J_v, cw.I_J_pt_arb, x_box, p_arb)
        _copy_acb_vec_to_mat!(J_m, J_v, n)
        Arblib.mul!(M_m, C_m, J_m)
        for i in 1:n
            Arblib.sub!(M_m[i, i], M_m[i, i], 1)
        end
        ok = true
        for i in 1:n
            Arblib.zero!(row_m)
            for j in 1:n
                _arb_l1_mag!(l1_m, M_m[i, j], re_m, im_m)
                Arblib.mul!(prod_m, l1_m, eps_mags[j])
                Arblib.add!(row_m, row_m, prod_m)
            end
            Arblib.add!(k_mags[i], y_mags[i], row_m)
            (Bool(Arblib.isfinite(k_mags[i])) && Arblib.cmp(k_mags[i], eps_mags[i]) < 0) || (ok = false)
        end
        if ok
            enc = Acb[
                let e = Acb(prec = prec)
                    Arblib.set!(e, x_mid[i, 1]); Arblib.add_error!(e, k_mags[i]); e
                end for i in 1:n
            ]
            uniq = Acb[
                let u = Acb(prec = prec)
                    Arblib.set!(u, x_mid[i, 1]); Arblib.add_error!(u, eps_mags[i]); u
                end for i in 1:n
            ]
            return (true, _disk_box_from_arb_vec(enc, uniq, chart), Acb[copy(x_mid[i, 1]) for i in 1:n])
        end
        attempt == 5 && break
        bumped = false
        for i in 1:n
            Arblib.mul!(tmp_m, k_mags[i], Arblib.Mag(4.0))
            if Bool(Arblib.isfinite(tmp_m)) && Arblib.cmp(tmp_m, eps_mags[i]) > 0
                Arblib.set!(eps_mags[i], tmp_m); bumped = true
            end
        end
        bumped || break
    end
    return (false, nothing, Acb[copy(x_mid[i, 1]) for i in 1:n])
end

###############################################################################
## Rigorous Overdetermined Excess Check (Original Exact System)
###############################################################################

function _verify_overdetermined_box!(
        ws::CertifiedTrackerWorkspace,
        box::CertifiedBox,
        p_exact::AbstractVector,
    )
    ws.prob.is_overdetermined || return :ok
    m_orig, n, k = ws.prob.m_orig, ws.n, ws.k
    if box.center_arb === nothing
        dx0 = _map_chart_disks(CDisk[CDisk(box.center[i], box.radius[i]) for i in 1:n], box.chart, 0)
        if all(isfinite, dx0)
            p_dd = DDDisk[DDDisk(p_exact[j]) for j in 1:k]
            if all(isfinite, p_dd)
                out = Vector{DDDisk}(undef, m_orig)
                ModelKit.execute!(out, ws.orig_I_dd, DDDisk[DDDisk(dx0[i]) for i in 1:n], p_dd)
                if all(isfinite, out)
                    for i in 1:m_orig
                        dd_abs_down(out[i]) > out[i].r && return :excess
                    end
                    return :ok
                end
            end
        end
    end
    prec = box.center_arb === nothing ? 128 : max(128, precision(box.center_arb[1]))
    if ws.orig_I_arb === nothing
        ws.orig_I_arb = ModelKit.interpreter(
            AcbRefVector, ws.prob.orig_seq_F::ModelKit.InstructionSequence;
            variables = ws.prob.orig_vars, parameters = ws.prob.orig_params
        )
        ModelKit.setprecision!(ws.orig_I_arb, prec)
        ws.orig_arb_prec = prec
    elseif ws.orig_arb_prec != prec
        ModelKit.setprecision!(ws.orig_I_arb, prec)
        ws.orig_arb_prec = prec
    end
    ea, _ = _box_as_arb(box, prec)
    ea0 = _map_chart_arb(ea, box.chart, 0)
    x_v = AcbRefVector(n; prec = prec); for i in 1:n
        Arblib.set!(x_v[i], ea0[i])
    end
    p_v = AcbRefVector(k; prec = prec); for j in 1:k
        Arblib.set!(p_v[j], ModelKit.acb_from_exact(p_exact[j], prec))
    end
    out_a = AcbRefVector(m_orig; prec = prec)
    ModelKit.execute!(out_a, ws.orig_I_arb, x_v, p_v)
    for i in 1:m_orig
        Bool(Arblib.isfinite(out_a[i])) || return :undecided
        Bool(Arblib.contains_zero(out_a[i])) || return :excess
    end
    return :ok
end

###############################################################################
## Unified Order-3 Jet Predictors (Single LU via ModelKit.taylor!)
###############################################################################

@inline function _taylor_jet_order!(
        ::Val{K},
        sys_w::ModelKit.InterpretedSystem,
        lu,
        tx::ModelKit.TaylorVector{4, T},
        tp::ModelKit.TaylorVector{2, T},
        rhs::Vector{T},
        dst::Vector{T},
        row::Int,
        n::Int,
    ) where {K, T}
    ModelKit.taylor!(rhs, Val(K), sys_w, tx, tp)
    LinearAlgebra.ldiv!(dst, lu, rhs)
    @inbounds for i in 1:n
        v = -dst[i]
        isfinite(v) || return false
        dst[i] = v
        row != 0 && (tx.data[row, i] = v)
    end
    return true
end

# Compute order-3 Taylor jet (v1, v2, v3) for ComplexF64 or ComplexDF64 and return (ok, τ_pole).
function _compute_taylor_jet!(
        sys_w::ModelKit.InterpretedSystem,
        lu,
        tx::ModelKit.TaylorVector{4, T},
        tp::ModelKit.TaylorVector{2, T},
        rhs::Vector{T},
        v1::Vector{T},
        v2::Vector{T},
        v3::Vector{T},
        x0::Vector{T},
        p_t::Vector{T},
        dp::Vector{T},
        h_scale,
    ) where {T}
    n, k = length(x0), length(p_t)
    @inbounds for j in 1:k
        tp.data[1, j] = p_t[j]
        tp.data[2, j] = h_scale === nothing ? dp[j] : h_scale * dp[j]
    end
    z = zero(T)
    @inbounds for i in 1:n
        tx.data[1, i] = x0[i]; tx.data[2, i] = z; tx.data[3, i] = z; tx.data[4, i] = z
    end
    _taylor_jet_order!(Val(1), sys_w, lu, tx, tp, rhs, v1, 2, n) || return (false, Inf)
    _taylor_jet_order!(Val(2), sys_w, lu, tx, tp, rhs, v2, 3, n) || return (false, Inf)
    _taylor_jet_order!(Val(3), sys_w, lu, tx, tp, rhs, v3, 0, n) || return (false, Inf)
    τ_pole = Inf
    @inbounds for i in 1:n
        s0 = abs2(ComplexF64(x0[i])); s1 = abs2(ComplexF64(v1[i]))
        s2 = abs2(ComplexF64(v2[i])); s3 = abs2(ComplexF64(v3[i]))
        if s2 > 1.0e-24 * (s0 + s1) && s3 > 1.0e-24 * (s0 + s1 + s2)
            ratio = sqrt(s2 / s3)
            ratio < τ_pole && (τ_pole = ratio)
        end
    end
    return (true, τ_pole)
end

function _compute_unscaled_jet_f64!(
        ws::CertifiedTrackerWorkspace,
        cw::_ChartWorkspace,
        seg::_ExactSegment,
        x0::Vector{ComplexF64},
        t_dd::Float64x2,
    )
    _fill_param_f64!(ws.p_tmp_f64, seg, t_dd)
    ModelKit.evaluate_and_jacobian!(ws.u_f64, ws.J0_f64, cw.sys_w, x0, ws.p_tmp_f64)
    all(isfinite, ws.J0_f64) || return (false, Inf)
    factorize!(ws.lu_f64, ws.J0_f64)
    LinearAlgebra.issuccess(ws.lu_f64) || return (false, Inf)
    LA.invert_split_lu!(ws.A0_f64, ws.lu_f64, ws.rhs_f64, ws.inverse_block) || return (false, Inf)
    return _compute_taylor_jet!(
        cw.sys_w, ws.lu_f64, ws.tx_f64, ws.tp_f64, ws.rhs_f64,
        ws.v1_f64, ws.v2_f64, ws.v3_f64, x0, ws.p_tmp_f64, seg.dp_f64, nothing
    )
end

function _compute_jet_dd!(
        ws::CertifiedTrackerWorkspace,
        cw::_ChartWorkspace,
        seg::_ExactSegment,
        x0::Vector{ComplexDF64},
        t_dd::Float64x2,
        h::Float64,
    )
    dd = _ensure_dd_work!(ws)
    _fill_param_cdf!(dd.p_tmp, seg, t_dd)
    ModelKit.evaluate_and_jacobian!(dd.u, dd.J0, cw.sys_w, x0, dd.p_tmp)
    all(isfinite, dd.J0) || return (false, h)
    factorize!(dd.lu, dd.J0)
    LinearAlgebra.issuccess(dd.lu) || return (false, h)
    ok, τ_pole = _compute_taylor_jet!(
        cw.sys_w, dd.lu, dd.tx, dd.tp, dd.rhs,
        dd.v1, dd.v2, dd.v3, x0, dd.p_tmp, seg.dp_cdf, Float64x2(h)
    )
    ok || return (false, h)
    h_out = h
    if τ_pole < 1.1 && τ_pole > 0.0
        s = min(0.65 * τ_pole, 0.7)
        if s > 1.0e-12
            h_out = h * s
            s_df = Float64x2(s); s2_df = s_df * s_df; s3_df = s2_df * s_df
            @inbounds for i in 1:ws.n
                dd.v1[i] *= s_df; dd.v2[i] *= s2_df; dd.v3[i] *= s3_df
            end
        end
    end
    return (true, h_out)
end

###############################################################################
## Unified Contraction Evaluation & Continuous 6-Step α* Bisection
###############################################################################

const SECANT1_TAU = 2.0 * (sqrt(2.0) - 1.0)

@inline function _eval_krawczyk_alpha_disk!(
        AF::Vector{TaylorModel3{B}},
        M::Matrix{TaylorModel3{B}},
        r::Vector{Float64},
        y_vec::Vector{Float64},
        q_vec::Vector{Float64},
        α::Float64,
        n::Int,
        κ_limit::Float64,
    ) where {B <: ModelKit.AbstractDisk}
    rad_scale = 1.0 + (n + 4) * BALL_U
    underflow = (n + 4) * floatmin(Float64)
    κ_max = 0.0; ρ_max = 0.0
    @inbounds for i in 1:n
        yi = ModelKit.tm_mag(eval_tm_range_centered(AF[i], α))
        isfinite(yi) || return (false, Inf, Inf)
        y_vec[i] = yi
        s = 0.0
        for j in 1:n
            s = muladd(ModelKit.tm_mag(eval_tm_range_centered(M[i, j], α)), r[j], s)
        end
        qi = fma(s, rad_scale, underflow)
        isfinite(qi) || return (false, Inf, Inf)
        q_vec[i] = qi
        ri = r[i]
        ρi = up(qi / ri); κi = up(up(yi + qi) / ri)
        ρi > ρ_max && (ρ_max = ρi)
        κi > κ_max && (κ_max = κi)
        (isfinite(κi) && κi < κ_limit) || return (false, κ_max, ρ_max)
    end
    return (true, κ_max, ρ_max)
end

# Shared 6-step α ∈ [0.35, 1.0] bisection for disk Taylor models (0-B allocs)
@inline function _bisect_krawczyk_disk!(
        AF::Vector{TaylorModel3{B}},
        M::Matrix{TaylorModel3{B}},
        ws::CertifiedTrackerWorkspace,
        n::Int,
        κ_limit::Float64,
    ) where {B <: ModelKit.AbstractDisk}
    ok1, κ1, ρ1 = _eval_krawczyk_alpha_disk!(AF, M, ws.r_vec, ws.y_vec, ws.q_vec, 1.0, n, κ_limit)
    ok1 && return (true, 1.0, κ1, ρ1, ρ1)
    ok_lo, κ_lo, ρ_lo = _eval_krawczyk_alpha_disk!(AF, M, ws.r_vec, ws.y_vec, ws.q_vec, 0.35, n, κ_limit)
    ok_lo || return (false, 0.0, Inf, ρ_lo, ρ_lo)
    lo = 0.35; hi = 1.0; κ_best = κ_lo; ρ_best = ρ_lo
    for _ in 1:6
        mid = 0.5 * (lo + hi)
        ok_m, κ_m, ρ_m = _eval_krawczyk_alpha_disk!(AF, M, ws.r_vec, ws.y_vec, ws.q_vec, mid, n, κ_limit)
        if ok_m
            lo = mid; κ_best = κ_m; ρ_best = ρ_m
        else
            hi = mid
        end
    end
    return (true, lo, κ_best, ρ_best, ρ_lo)
end

@inline function _check_handoff_and_k0_disk!(
        AF::Vector{TaylorModel3{B}},
        M::Matrix{TaylorModel3{B}},
        ws::CertifiedTrackerWorkspace,
        n::Int,
    ) where {B <: ModelKit.AbstractDisk}
    r, r_core, r_uniq = ws.r_vec, ws.r_core, ws.r_uniq
    rad_scale = 1.0 + (n + 4) * BALL_U
    underflow = (n + 4) * floatmin(Float64)
    case1 = true; case2 = true
    max_ρ0 = 0.0; max_y0_rel = 0.0
    @inbounds for i in 1:n
        y0 = ModelKit.tm_mag(AF[i].c0)
        ws.y0_vec[i] = y0
        s = 0.0
        for j in 1:n
            s = muladd(ModelKit.tm_mag(M[i, j].c0), r[j], s)
        end
        q0 = fma(s, rad_scale, underflow)
        ws.q0_vec[i] = q0
        k0 = up(y0 + q0)
        ri = r[i]
        case1 &= r_core[i] < ri
        case2 &= isfinite(k0) && k0 < r_uniq[i]
        ρ0 = up(q0 / ri); yr = up(y0 / ri)
        ρ0 > max_ρ0 && (max_ρ0 = ρ0)
        yr > max_y0_rel && (max_y0_rel = yr)
    end
    return (case1 || case2, max_ρ0, max_y0_rel)
end

@inline function _classify_k0_health(max_ρ0::Float64, max_y0_rel::Float64)
    (max_ρ0 < 0.7 && max_y0_rel < 0.65) && return :ok
    (max_ρ0 >= 0.7 && max_y0_rel >= 0.2) && return :escalate
    max_ρ0 >= 0.7 && return :adjust_r
    return max_ρ0 < 0.05 ? :adjust_r : :escalate
end

###############################################################################
## Optimal Initial & Fallback Polydisk Sizing (τ_spatial = 0.16)
###############################################################################

function _fallback_refine_cd!(
        ws::CertifiedTrackerWorkspace,
        cw::_ChartWorkspace,
        seg::_ExactSegment,
        x_old::Vector{ComplexF64},
        t_dd::Float64x2;
        τ_target::Float64 = 0.16,
    )
    n = ws.n
    p_f64, p_cd = ws.p_tmp_f64, ws.p_pt_cd
    _fill_param_f64!(p_f64, seg, t_dd)
    _fill_param_pt_cd!(p_cd, seg, t_dd)
    all(isfinite, p_cd) || return false

    y = copy(x_old)
    for _ in 1:2
        ModelKit.evaluate_and_jacobian!(ws.u_f64, ws.J0_f64, cw.sys_w, y, p_f64)
        (all(isfinite, ws.u_f64) && all(isfinite, ws.J0_f64)) || break
        factorize!(ws.lu_f64, ws.J0_f64)
        LinearAlgebra.issuccess(ws.lu_f64) || break
        LinearAlgebra.ldiv!(ws.rhs_f64, ws.lu_f64, ws.u_f64)
        ok_step = true
        @inbounds for i in 1:n
            d = ws.rhs_f64[i]
            (!isfinite(d) || abs_up(y[i] - d - x_old[i]) > 0.75 * ws.r_uniq[i]) && (ok_step = false; break)
        end
        ok_step || break
        @inbounds for i in 1:n
            y[i] -= ws.rhs_f64[i]
        end
    end
    ModelKit.evaluate_and_jacobian!(ws.u_f64, ws.J0_f64, cw.sys_w, y, p_f64)
    all(isfinite, ws.J0_f64) || return false
    factorize!(ws.lu_f64, ws.J0_f64)
    LA.invert_split_lu!(ws.A0_f64, ws.lu_f64, ws.rhs_f64, ws.inverse_block) || return false

    @inbounds for i in 1:n
        ws.x_pt_cd[i] = CDisk(y[i])
    end
    ModelKit.execute!(ws.f_pt_cd, cw.I_F_pt_cd, ws.x_pt_cd, p_cd)
    all(isfinite, ws.f_pt_cd) || return false
    _point_mat_disk_vec_mul!(ws.x_pt_cd, ws.A0_f64, ws.f_pt_cd, n)
    s_small = Vector{Float64}(undef, n)
    @inbounds for i in 1:n
        sc_i = max(abs(y[i]), 1.0e-30)
        d_i = disk_mag(CDisk(y[i]) - CDisk(x_old[i]))
        slack = down(ws.r_uniq[i] - d_i)
        slack > 0.0 || return false
        s_min = max(32.0 * disk_mag(ws.x_pt_cd[i]), 64.0 * eps(Float64) * sc_i)
        s_small[i] = min(max(s_min, 1.0e-6 * ws.r_uniq[i]), 0.8 * slack)
        s_small[i] > 0.0 || return false
    end
    _, ρ_sm, _ = _check_pt_jac_cd!(ws, cw, y, s_small, ws.A0_f64, p_cd, true)
    if !(
            isfinite(ρ_sm) && ρ_sm <= 0.45 &&
                all(i -> up(disk_mag(CDisk(y[i]) - CDisk(x_old[i])) + up(ρ_sm * s_small[i])) < ws.r_uniq[i], 1:n)
        )
        return false
    end

    # Velocity-aware single probe -> jump straight to τ_target = 0.16
    @inbounds for j in 1:ws.k
        ws.tp_f64.data[1, j] = p_f64[j]; ws.tp_f64.data[2, j] = seg.dp_f64[j]
    end
    @inbounds for i in 1:n
        ws.tx_f64.data[1, i] = y[i]
        ws.tx_f64.data[2, i] = ws.tx_f64.data[3, i] = ws.tx_f64.data[4, i] = zero(ComplexF64)
    end
    ModelKit.taylor!(ws.rhs_f64, Val(1), cw.sys_w, ws.tx_f64, ws.tp_f64)
    LinearAlgebra.ldiv!(ws.v1_f64, ws.lu_f64, ws.rhs_f64)
    max_y = max(1.0, maximum(abs, y))
    s_probe = Vector{Float64}(undef, n)
    @inbounds for i in 1:n
        v1a = isfinite(ws.v1_f64[i]) ? min(0.25 * abs(ws.v1_f64[i]), max_y) : 0.0
        sc_i = max(abs(y[i]), v1a)
        s_probe[i] = max(1.0e-3 * (sc_i == 0.0 ? 1.0 : sc_i), s_small[i])
    end
    _, ρ_p, d_p = _check_pt_jac_cd!(ws, cw, y, s_probe, ws.A0_f64, p_cd, true)
    ref_d = (isfinite(d_p) && d_p > 0.0) ? d_p : ρ_p
    λ = (isfinite(ref_d) && ref_d > 0.0) ? clamp(τ_target / ref_d, 1.0e-10, 200.0) : 1.0
    s_opt = Float64[max(λ * s_probe[i], s_small[i]) for i in 1:n]
    for _ in 1:5
        _, ρ_o, _ = _check_pt_jac_cd!(ws, cw, y, s_opt, ws.A0_f64, p_cd, true)
        if isfinite(ρ_o) && ρ_o <= 0.3
            copyto!(x_old, y)
            @inbounds for i in 1:n
                ws.r_uniq[i] = s_opt[i]; ws.r_core[i] = up(ρ_o * s_opt[i]); ws.r_vec[i] = s_opt[i]
            end
            return true
        end
        @inbounds for i in 1:n
            s_opt[i] = max(0.35 * s_opt[i], s_small[i])
        end
    end
    copyto!(x_old, y)
    @inbounds for i in 1:n
        ws.r_uniq[i] = s_small[i]; ws.r_core[i] = up(ρ_sm * s_small[i]); ws.r_vec[i] = s_small[i]
    end
    return true
end

###############################################################################
## Single Step Kernels: Tier 1 (:cdisk), Tier 2 (:mixed_dd), Tier 3 (:dddisk)
###############################################################################

function _build_precond_A1_f64!(ws::CertifiedTrackerWorkspace, precond::Symbol)
    n = ws.n
    nrmA0 = max(LinearAlgebra.opnorm(ws.A0_f64, 1), 1.0e-30)
    if precond === :secant1
        τs = SECANT1_TAU
        @inbounds for j in 1:n, i in 1:n
            jt = ws.J_tm_cd[i, j]
            ws.Js_f64[i, j] = jt.c0.m + τs * (jt.c1.m + τs * (jt.c2.m + τs * jt.c3.m))
        end
        if all(isfinite, ws.Js_f64)
            factorize!(ws.lu_f64, ws.Js_f64)
            if LA.invert_split_lu!(ws.As_f64, ws.lu_f64, ws.rhs_f64, ws.inverse_block)
                inv_τ = 1.0 / τs
                @inbounds for idx in eachindex(ws.A1_f64)
                    ws.A1_f64[idx] = (ws.As_f64[idx] - ws.A0_f64[idx]) * inv_τ
                end
                all(isfinite, ws.A1_f64) && LinearAlgebra.opnorm(ws.A1_f64, 1) <= 6.0 * nrmA0 && return true
            end
        end
    end
    @inbounds for j in 1:n, i in 1:n
        ws.J1_f64[i, j] = ws.J_tm_cd[i, j].c1.m
    end
    _zgemm_small_or_blas!(ws.tmp_mat_f64, ws.A0_f64, ws.J1_f64, n)
    _zgemm_small_or_blas!(ws.A1_f64, ws.tmp_mat_f64, ws.A0_f64, n)
    @inbounds for idx in eachindex(ws.A1_f64)
        ws.A1_f64[idx] = -ws.A1_f64[idx]
    end
    (all(isfinite, ws.A1_f64) && LinearAlgebra.opnorm(ws.A1_f64, 1) <= 4.0 * nrmA0) ||
        fill!(ws.A1_f64, zero(ComplexF64))
    return true
end

# Fast Tier 1 (:cdisk) step — strictly 0-B allocations on hot path!
function _try_step_cd_fast!(
        ws::CertifiedTrackerWorkspace,
        cw::_ChartWorkspace,
        seg::_ExactSegment,
        x_old::Vector{ComplexF64},
        t_dd::Float64x2,
        h_prev::Float64,
        h_rem::Float64,
        d0_prev::Float64,
        precond::Symbol,
        use_fused::Bool,
    )
    n = ws.n
    p_t = ws.p_tmp_f64
    _fill_param_f64!(p_t, seg, t_dd)
    copyto!(ws.x_tmp_f64, x_old)

    if use_fused
        for _ in 1:2
            ModelKit.evaluate_and_jacobian!(ws.u_f64, ws.J0_f64, cw.sys_w, ws.x_tmp_f64, p_t)
            (all(isfinite, ws.u_f64) && all(isfinite, ws.J0_f64)) || break
            factorize!(ws.lu_f64, ws.J0_f64)
            LinearAlgebra.issuccess(ws.lu_f64) || break
            LinearAlgebra.ldiv!(ws.rhs_f64, ws.lu_f64, ws.u_f64)
            ok_step = true; max_d = 0.0; max_x = 1.0
            @inbounds for i in 1:n
                d = ws.rhs_f64[i]
                (!isfinite(d) || abs_up(ws.x_tmp_f64[i] - d - x_old[i]) > 0.5 * ws.r_uniq[i]) && (ok_step = false; break)
            end
            ok_step || break
            @inbounds for i in 1:n
                d = ws.rhs_f64[i]; ws.x_tmp_f64[i] -= d
                ad = abs(d); ax = abs(ws.x_tmp_f64[i])
                ad > max_d && (max_d = ad); ax > max_x && (max_x = ax)
            end
            max_d <= 2.0 * eps(Float64) * max_x && break
        end
    end

    ok_jet, τ_pole = _compute_unscaled_jet_f64!(ws, cw, seg, ws.x_tmp_f64, t_dd)
    ok_jet || return (:escalate, 0.0, h_prev, Inf, Inf, 0, false)

    if use_fused
        gain = clamp(0.16 / max(d0_prev, 1.0e-10), 0.25, 6.0)
        old_ratio = 0.0
        @inbounds for i in 1:n
            wi = max(abs(ws.x_tmp_f64[i]), 0.25 * abs(ws.v1_f64[i]), ws.r_uniq[i], 1.0e-30)
            old_ratio += ws.r_uniq[i] / wi
        end
        old_ratio /= n
        @inbounds for i in 1:n
            wi = max(abs(ws.x_tmp_f64[i]), 0.25 * abs(ws.v1_f64[i]), ws.r_uniq[i], 1.0e-30)
            rn = max(gain * old_ratio * wi, 1.0e-13 * max(abs(ws.x_tmp_f64[i]), 1.0e-15))
            ws.r_vec[i] = rn
        end
    end

    h_cap = (isfinite(τ_pole) && τ_pole > 0.0) ? 0.65 * τ_pole : h_rem
    h = min(1.35 * h_prev, h_rem, h_cap)
    (isfinite(h) && h > 0.0) || return (:escalate, 0.0, h_prev, Inf, Inf, 0, false)
    aiming_end = (h == h_rem)

    zc = zero(CDisk)
    rad_scale = 1.0 + (n + 4) * BALL_U; underflow = (n + 4) * floatmin(Float64)
    inner_rej = 0; max_ρ0 = 0.0
    for retry in 1:6
        h2 = h * h; h3 = h2 * h
        _fill_param_tm!(ws.P_tm_cd, seg, t_dd, h)
        @inbounds for i in 1:n
            c0 = CDisk(ws.x_tmp_f64[i])
            c1 = CDisk(h * ws.v1_f64[i])
            c2 = CDisk(h2 * ws.v2_f64[i])
            c3 = CDisk(h3 * ws.v3_f64[i])
            ws.X_pt_cd[i] = TaylorModel3{CDisk}(c0, c1, c2, c3, zc)
            ws.X_tube_cd[i] = TaylorModel3{CDisk}(CDisk(ws.x_tmp_f64[i], ws.r_vec[i]), c1, c2, c3, zc)
        end
        ModelKit.execute!(ws.F_tm_cd, cw.I_F_cd, ws.X_pt_cd, ws.P_tm_cd)
        ModelKit.execute!(ws.J_tm_cd_vec, cw.I_J_cd, ws.X_tube_cd, ws.P_tm_cd)
        if !(all(isfinite, ws.F_tm_cd) && all(isfinite, ws.J_tm_cd))
            if retry < 6 && h > 1.0e-7
                inner_rej += 1; h *= 0.35; aiming_end = false; continue
            end
            return (:escalate, 0.0, h, Inf, Inf, inner_rej, false)
        end
        _build_precond_A1_f64!(ws, precond)
        _apply_precond_vec_cd!(ws, ws.A0_f64, ws.A1_f64, ws.F_tm_cd, n)
        _apply_precond_mat_cd!(ws, ws.A0_f64, ws.A1_f64, ws.J_tm_cd, n)

        if retry == 1
            c_new_in_old = true; c_old_in_new = true
            max_ρ0 = 0.0; max_k0_rel = 0.0
            @inbounds for i in 1:n
                y0 = disk_mag(ws.AF_tm_cd[i].c0); ws.y0_vec[i] = y0
                s = 0.0
                for j in 1:n
                    s = muladd(disk_mag(ws.M_tm_cd[i, j].c0), ws.r_vec[j], s)
                end
                q0 = fma(s, rad_scale, underflow); ws.q0_vec[i] = q0
                k0 = up(y0 + q0); ri = ws.r_vec[i]
                shift_i = use_fused ? disk_mag(CDisk(ws.x_tmp_f64[i]) - CDisk(x_old[i])) : 0.0
                c_new_in_old &= isfinite(k0) && up(shift_i + k0) < ws.r_uniq[i]
                c_old_in_new &= up(shift_i + ws.r_core[i]) < ri
                ρ0 = up(q0 / ri); kr = up(k0 / ri)
                ρ0 > max_ρ0 && (max_ρ0 = ρ0)
                kr > max_k0_rel && (max_k0_rel = kr)
            end
            if !(max_k0_rel <= 0.65 && max_ρ0 <= 0.55 && (c_new_in_old || c_old_in_new))
                return (use_fused ? :adjust_r : :escalate, 0.0, h, Inf, max_ρ0, inner_rej, false)
            end
        end

        acc, α_acc, κ_acc, _, ρ_lo = _bisect_krawczyk_disk!(ws.AF_tm_cd, ws.M_tm_cd, ws, n, 0.875)
        if acc
            return (:accepted, α_acc, h, κ_acc, max_ρ0, inner_rej, α_acc == 1.0 && aiming_end)
        end
        if use_fused && isfinite(ρ_lo) && ρ_lo < 0.25 && isfinite(max_ρ0) && max_ρ0 < 0.05
            return (:adjust_r, 0.0, h, Inf, max_ρ0, inner_rej, false)
        end
        (retry == 6 || h < 1.0e-7) && return (:shrink_h, 0.0, h, Inf, max_ρ0, inner_rej, false)
        inner_rej += 1; h *= 0.35; aiming_end = false
    end
    return (:shrink_h, 0.0, h, Inf, max_ρ0, inner_rej, false)
end

# Shared K(0) + α-bisection finish for Tier 2 (:mixed_dd) and Tier 3 (:dddisk)
function _finish_dd_step!(
        ws::CertifiedTrackerWorkspace,
        AF::Vector{TaylorModel3{B}},
        M::Matrix{TaylorModel3{B}},
        h::Float64,
        n::Int,
    ) where {B <: ModelKit.AbstractDisk}
    handoff_ok, max_ρ0, max_y0_rel = _check_handoff_and_k0_disk!(AF, M, ws, n)
    handoff_ok || return (:adjust_r, 0.0, h, Inf, max_ρ0)
    health = _classify_k0_health(max_ρ0, max_y0_rel)
    health === :ok || return (health, 0.0, h, Inf, max_ρ0)
    acc, α_acc, κ_acc, ρ_acc, ρ_lo = _bisect_krawczyk_disk!(AF, M, ws, n, 0.875)
    acc && return (:accepted, α_acc, h, κ_acc, ρ_acc)
    if isfinite(ρ_lo) && ρ_lo < 0.25 && isfinite(max_ρ0) && max_ρ0 < 0.05
        return (:adjust_r, 0.0, h, Inf, max_ρ0)
    end
    return (:shrink_h, 0.0, h, Inf, max_ρ0)
end

# Tier 2 (:mixed_dd — DD residual TM + CDisk Jacobian TM)
@noinline function _try_step_mixed_dd!(
        ws::CertifiedTrackerWorkspace,
        cw::_ChartWorkspace,
        seg::_ExactSegment,
        x0::Vector{ComplexF64},
        x0_dd::Vector{ComplexDF64},
        t_dd::Float64x2,
        h_in::Float64,
        precond::Symbol,
    )
    n = ws.n
    _ensure_mixed_dd!(cw)
    dd = _ensure_dd_work!(ws)
    ok_jet, h = _compute_jet_dd!(ws, cw, seg, x0_dd, t_dd, h_in)
    ok_jet || return (:escalate, 0.0, h, Inf, Inf)
    @inbounds for idx in eachindex(ws.J0_f64)
        ws.J0_f64[idx] = ComplexF64(dd.J0[idx])
    end
    factorize!(ws.lu_f64, ws.J0_f64)
    LA.invert_split_lu!(ws.A0_f64, ws.lu_f64, ws.rhs_f64, ws.inverse_block) || return (:escalate, 0.0, h, Inf, Inf)
    _fill_param_tm!(dd.P_tm, seg, t_dd, h)
    _fill_param_tm!(ws.P_tm_cd, seg, t_dd, h)
    zd = zero(DDDisk); zc = zero(CDisk)
    @inbounds for i in 1:n
        dd.X_pt[i] = TaylorModel3{DDDisk}(DDDisk(x0_dd[i]), DDDisk(dd.v1[i]), DDDisk(dd.v2[i]), DDDisk(dd.v3[i]), zd)
        x0[i] = ComplexF64(x0_dd[i])
        ws.v1_f64[i] = ComplexF64(dd.v1[i]); ws.v2_f64[i] = ComplexF64(dd.v2[i]); ws.v3_f64[i] = ComplexF64(dd.v3[i])
        c0_cd = CDisk(DDDisk(x0_dd[i]))
        c1_cd = CDisk(DDDisk(dd.v1[i])); c2_cd = CDisk(DDDisk(dd.v2[i])); c3_cd = CDisk(DDDisk(dd.v3[i]))
        ws.X_pt_cd[i] = TaylorModel3{CDisk}(c0_cd, c1_cd, c2_cd, c3_cd, zc)
        ws.X_tube_cd[i] = TaylorModel3{CDisk}(CDisk(c0_cd.m, up(c0_cd.r + ws.r_vec[i])), c1_cd, c2_cd, c3_cd, zc)
    end
    ModelKit.execute!(dd.F_tm, cw.I_F_dd, dd.X_pt, dd.P_tm)
    ModelKit.execute!(ws.J_tm_cd_vec, cw.I_J_cd, ws.X_tube_cd, ws.P_tm_cd)
    @inbounds for i in 1:n
        ft = dd.F_tm[i]
        ws.F_tm_cd[i] = TaylorModel3{CDisk}(CDisk(ft.c0), CDisk(ft.c1), CDisk(ft.c2), CDisk(ft.c3), CDisk(ft.c4))
    end
    (all(isfinite, ws.F_tm_cd) && all(isfinite, ws.J_tm_cd)) || return (:escalate, 0.0, h, Inf, Inf)
    _build_precond_A1_f64!(ws, precond)
    _apply_precond_vec_cd!(ws, ws.A0_f64, ws.A1_f64, ws.F_tm_cd, n)
    _apply_precond_mat_cd!(ws, ws.A0_f64, ws.A1_f64, ws.J_tm_cd, n)
    return _finish_dd_step!(ws, ws.AF_tm_cd, ws.M_tm_cd, h, n)
end

# Tier 3 (:dddisk — full 106-bit TaylorModel3{DDDisk})
@noinline function _try_step_dddisk!(
        ws::CertifiedTrackerWorkspace,
        cw::_ChartWorkspace,
        seg::_ExactSegment,
        x0_dd::Vector{ComplexDF64},
        t_dd::Float64x2,
        h_in::Float64,
    )
    n = ws.n
    _ensure_full_dd!(cw)
    dd = _ensure_dd_work!(ws)
    ok_jet, h = _compute_jet_dd!(ws, cw, seg, x0_dd, t_dd, h_in)
    ok_jet || return (:escalate, 0.0, h, Inf, Inf)
    LA.invert_split_lu!(dd.A0, dd.lu, dd.rhs) || return (:escalate, 0.0, h, Inf, Inf)
    _fill_param_tm!(dd.P_tm, seg, t_dd, h)
    zd = zero(DDDisk)
    @inbounds for i in 1:n
        xd = DDDisk(x0_dd[i])
        c1 = DDDisk(dd.v1[i]); c2 = DDDisk(dd.v2[i]); c3 = DDDisk(dd.v3[i])
        dd.X_pt[i] = TaylorModel3{DDDisk}(xd, c1, c2, c3, zd)
        dd.X_tube[i] = TaylorModel3{DDDisk}(DDDisk(xd.rh, xd.rl, xd.ih, xd.il, ws.r_vec[i]), c1, c2, c3, zd)
    end
    ModelKit.execute!(dd.F_tm, cw.I_F_dd, dd.X_pt, dd.P_tm)
    ModelKit.execute!(dd.J_tm_vec, cw.I_J_dd, dd.X_tube, dd.P_tm)
    (all(isfinite, dd.F_tm) && all(isfinite, dd.J_tm)) || return (:escalate, 0.0, h, Inf, Inf)
    @inbounds for j in 1:n, i in 1:n
        dd.J1[i, j] = _cdf_from_dddisk(dd.J_tm[i, j].c1)
    end
    LinearAlgebra.mul!(dd.tmp_mat, dd.A0, dd.J1)
    LinearAlgebra.mul!(dd.A1, dd.tmp_mat, dd.A0)
    @inbounds for idx in eachindex(dd.A1)
        dd.A1[idx] = -dd.A1[idx]
    end
    all(isfinite, dd.A1) || fill!(dd.A1, zero(ComplexDF64))
    _apply_precond_dd!(dd.AF_tm, dd.A0, dd.A1, dd.F_tm, n, false)
    _apply_precond_dd!(dd.M_tm, dd.A0, dd.A1, dd.J_tm, n, true)
    return _finish_dd_step!(ws, dd.AF_tm, dd.M_tm, h, n)
end

###############################################################################
## Tier 4 (:arb) Full Arbitrary-Precision Polydisk/Box Step Kernel
###############################################################################

mutable struct _ArbTrackState
    prec::Int
    t_arb::Arblib.Arb
    h_arb::Arblib.Arb
    x_mid::Vector{Acb}
    r_core::Vector{Arblib.Arb}
    r_uniq::Vector{Arblib.Arb}
    r_tube::Vector{Arblib.Arb}
end

@noinline function _arb_state_setprec!(st::_ArbTrackState, new_prec::Int)
    st.prec == new_prec && return st
    t_new = Arblib.Arb(prec = new_prec); Arblib.set!(t_new, st.t_arb); Arblib.get_mid!(t_new, t_new)
    h_new = Arblib.Arb(prec = new_prec); Arblib.set!(h_new, st.h_arb); Arblib.get_mid!(h_new, h_new)
    st.t_arb = t_new; st.h_arb = h_new
    for i in 1:length(st.x_mid)
        xm = Acb(prec = new_prec); Arblib.set!(xm, st.x_mid[i]); Arblib.get_mid!(xm, xm); st.x_mid[i] = xm
        rc = Arblib.Arb(prec = new_prec); Arblib.set!(rc, st.r_core[i]); st.r_core[i] = rc
        ru = Arblib.Arb(prec = new_prec); Arblib.set!(ru, st.r_uniq[i]); st.r_uniq[i] = ru
        rt = Arblib.Arb(prec = new_prec); Arblib.set!(rt, st.r_tube[i]); st.r_tube[i] = rt
    end
    st.prec = new_prec
    return st
end

@noinline function _arb_mag_to_arb_up(m::Arblib.Mag, prec::Int)
    return _arb_set_mag!(Arblib.Arb(prec = prec), m)
end

@noinline function _arb_state_from_box(
        box::CertifiedBox,
        prec::Int,
        t_a::Arblib.Arb,
        h_a::Arblib.Arb,
        prev_st::Union{Nothing, _ArbTrackState} = nothing,
        preserve_tube::Bool = false,
    )
    n = length(box.center)
    ea, ua = _box_as_arb(box, prec)
    xm = Acb[
        let m = copy(ea[i])
            Arblib.get_mid!(m, m); m
        end for i in 1:n
    ]
    m_tmp = Arblib.Mag()
    rc = Arblib.Arb[(_acb_max_rad_mag!(m_tmp, ea[i]); _arb_mag_to_arb_up(m_tmp, prec)) for i in 1:n]
    ru = Arblib.Arb[
        let l1 = Arblib.Arf(prec = prec)
            Arblib.set!(l1, Arblib.radref(Arblib.realref(ua[i])))
            l2 = Arblib.Arf(prec = prec); Arblib.set!(l2, Arblib.radref(Arblib.imagref(ua[i])))
            a = Arblib.Arb(prec = prec); Arblib.set!(a, Arblib.cmp(l1, l2) <= 0 ? l1 : l2); a
        end for i in 1:n
    ]
    rt = Arblib.Arb[
        let a = Arblib.Arb(prec = prec)
            Arblib.mul_2exp!(a, ru[i], -1)
            if preserve_tube && prev_st !== nothing
                old_rt = Arblib.Arb(prec = prec); Arblib.set!(old_rt, prev_st.r_tube[i])
                fl_rc = Arblib.Arb(prec = prec); Arblib.mul_2exp!(fl_rc, rc[i], 3)
                if Bool(Arblib.gt(old_rt, a)) && Bool(Arblib.gt(old_rt, fl_rc))
                    Arblib.set!(a, old_rt)
                end
            end
            Arblib.get_mid!(a, a); a
        end for i in 1:n
    ]
    return _ArbTrackState(prec, t_a, h_a, xm, rc, ru, rt)
end

@noinline function _fallback_refine_arb!(
        ws::CertifiedTrackerWorkspace,
        cw::_ChartWorkspace,
        seg::_ExactSegment,
        st::_ArbTrackState;
        τ_target::Float64 = 0.16,
    )
    n, k, prec = ws.n, ws.k, st.prec
    _ensure_arb!(cw, prec)
    p_v = AcbRefVector(k; prec = prec); _fill_param_pt_arb!(p_v, seg, st.t_arb, prec)
    x_v = AcbRefMatrix(n, 1; prec = prec); for i in 1:n
        Arblib.set!(x_v[i, 1], st.x_mid[i])
    end
    f_v = AcbRefMatrix(n, 1; prec = prec); Δ_v = AcbRefMatrix(n, 1; prec = prec)
    J_v = AcbRefVector(n * n; prec = prec)
    J_m = AcbRefMatrix(n, n; prec = prec); C_m = AcbRefMatrix(n, n; prec = prec); M_m = AcbRefMatrix(n, n; prec = prec)
    ModelKit.execute!(f_v, cw.I_F_pt_arb, x_v, p_v)
    ModelKit.execute!(J_v, cw.I_J_pt_arb, x_v, p_v)
    _copy_acb_vec_to_mat!(J_m, J_v, n)
    Bool(Arblib.approx_inv!(C_m, J_m)) || return false
    Arblib.mul!(Δ_v, C_m, f_v)
    y_mags = [Arblib.Mag() for _ in 1:n]
    for i in 1:n
        Bool(Arblib.isfinite(Δ_v[i, 1])) || return false
        Arblib.get!(y_mags[i], Δ_v[i, 1])
    end
    x_box = AcbRefMatrix(n, 1; prec = prec)
    re_m = Arblib.Mag(); im_m = Arblib.Mag(); l1_m = Arblib.Mag(); prod_m = Arblib.Mag()
    row_m = Arblib.Mag(); tot_m = Arblib.Mag(); rat_m = Arblib.Mag(); xm_m = Arblib.Mag()

    function _check_arb_r(r_try::Vector{Arblib.Mag})
        for i in 1:n
            Arblib.set!(x_box[i, 1], st.x_mid[i]); Arblib.add_error!(x_box[i, 1], r_try[i])
        end
        ModelKit.execute!(J_v, cw.I_J_pt_arb, x_box, p_v)
        _copy_acb_vec_to_mat!(J_m, J_v, n)
        Arblib.mul!(M_m, C_m, J_m)
        for i in 1:n
            Arblib.sub!(M_m[i, i], M_m[i, i], 1)
        end
        ρ_max_m = Arblib.Mag(); d_max_m = Arblib.Mag()
        for i in 1:n
            Arblib.zero!(row_m)
            for j in 1:n
                _arb_l1_mag!(l1_m, M_m[i, j], re_m, im_m)
                Arblib.mul!(prod_m, l1_m, r_try[j])
                Arblib.add!(row_m, row_m, prod_m)
            end
            Arblib.add!(tot_m, y_mags[i], row_m)
            Arblib.div!(rat_m, row_m, r_try[i]); Arblib.max!(d_max_m, d_max_m, rat_m)
            Arblib.div!(rat_m, tot_m, r_try[i]); Arblib.max!(ρ_max_m, ρ_max_m, rat_m)
        end
        return (ρ_max_m, d_max_m)
    end

    one_a = Arblib.Arb(prec = prec); Arblib.one!(one_a)
    P_tm_1 = _fill_param_tm_arb(seg, st.t_arb, one_a, prec)
    z_a = Acb(prec = prec)
    X_c = [TaylorModel3{Acb}(copy(st.x_mid[i]), copy(z_a), copy(z_a), copy(z_a), copy(z_a)) for i in 1:n]
    F_c = [TaylorModel3{Acb}(copy(z_a)) for _ in 1:n]
    ModelKit.execute!(F_c, cw.I_F_arb, X_c, P_tm_1)
    rhs_1 = AcbRefMatrix(n, 1; prec = prec); sol_1 = AcbRefMatrix(n, 1; prec = prec)
    for i in 1:n
        Arblib.set!(rhs_1[i, 1], F_c[i].c1)
    end
    Arblib.mul!(sol_1, C_m, rhs_1)
    max_xm_m = Arblib.Mag(1.0)
    for i in 1:n
        Arblib.get!(xm_m, st.x_mid[i]); Arblib.max!(max_xm_m, max_xm_m, xm_m)
    end
    v1_m = Arblib.Mag(); tmp_m = Arblib.Mag()
    s_small = [Arblib.Mag() for _ in 1:n]; s_probe = [Arblib.Mag() for _ in 1:n]
    mach_m = Arblib.Mag(); Arblib.one!(mach_m); Arblib.mul_2exp!(mach_m, mach_m, -prec + 16)
    for i in 1:n
        Arblib.get!(s_small[i], st.r_core[i]); Arblib.mul!(s_small[i], s_small[i], Arblib.Mag(4.0))
        Arblib.mul!(tmp_m, y_mags[i], Arblib.Mag(32.0)); Arblib.max!(s_small[i], s_small[i], tmp_m)
        Arblib.get!(xm_m, st.x_mid[i])
        Arblib.max!(tmp_m, xm_m, Arblib.Mag(1.0)); Arblib.mul!(tmp_m, tmp_m, mach_m)
        Arblib.max!(s_small[i], s_small[i], tmp_m)
        if Bool(Arblib.isfinite(sol_1[i, 1]))
            Arblib.get!(v1_m, sol_1[i, 1]); Arblib.mul!(v1_m, v1_m, Arblib.Mag(0.25))
            Arblib.min!(v1_m, v1_m, max_xm_m); Arblib.max!(xm_m, xm_m, v1_m)
        end
        if Bool(Arblib.iszero(xm_m))
            Arblib.set!(s_probe[i], Arblib.Mag(1.0e-3))
        else
            Arblib.mul!(s_probe[i], xm_m, Arblib.Mag(1.0e-3))
        end
        Arblib.max!(s_probe[i], s_probe[i], s_small[i])
    end
    ρ_p_m, d_p_m = _check_arb_r(s_probe)
    ref_m = (Bool(Arblib.isfinite(d_p_m)) && !Bool(Arblib.iszero(d_p_m))) ? d_p_m : ρ_p_m
    s_opt = [Arblib.Mag() for _ in 1:n]
    if Bool(Arblib.isfinite(ref_m)) && !Bool(Arblib.iszero(ref_m))
        λ_m = Arblib.Mag(); Arblib.div!(λ_m, Arblib.Mag(τ_target), ref_m)
        Arblib.min!(λ_m, λ_m, Arblib.Mag(1.0e6))
        for i in 1:n
            Arblib.mul!(s_opt[i], s_probe[i], λ_m); Arblib.max!(s_opt[i], s_opt[i], s_small[i])
        end
    elseif Bool(Arblib.iszero(ref_m))
        for i in 1:n
            Arblib.mul!(s_opt[i], s_probe[i], Arblib.Mag(100.0)); Arblib.max!(s_opt[i], s_opt[i], s_small[i])
        end
    else
        for i in 1:n
            Arblib.get!(s_opt[i], st.r_uniq[i]); Arblib.max!(s_opt[i], s_opt[i], s_small[i])
        end
    end
    thr_m = Arblib.Mag(0.35)
    for _ in 1:6
        ρ_o_m, _ = _check_arb_r(s_opt)
        if Bool(Arblib.isfinite(ρ_o_m)) && Arblib.cmp(ρ_o_m, thr_m) <= 0
            new_rt = [_arb_mag_to_arb_up(s_opt[i], prec) for i in 1:n]
            for i in 1:n
                Arblib.get_mid!(new_rt[i], new_rt[i])
            end
            if all(i -> Bool(Arblib.gt(new_rt[i], st.r_core[i])), 1:n)
                for i in 1:n
                    st.r_tube[i] = new_rt[i]; st.r_uniq[i] = copy(new_rt[i])
                    Arblib.mul!(tmp_m, s_opt[i], ρ_o_m)
                    st.r_core[i] = _arb_mag_to_arb_up(tmp_m, prec)
                end
                return true
            end
        end
        for i in 1:n
            Arblib.mul!(s_opt[i], s_opt[i], Arblib.Mag(0.25))
            Arblib.max!(s_opt[i], s_opt[i], s_small[i])
        end
    end
    return false
end

@noinline function _eval_krawczyk_alpha_arb!(
        AF_tm::Vector{TaylorModel3{Acb}},
        M_tm::Matrix{TaylorModel3{Acb}},
        r_mags::Vector{Arblib.Mag},
        y_mags::Vector{Arblib.Mag},
        q_mags::Vector{Arblib.Mag},
        α::Float64,
        n::Int,
        κ_limit::Float64,
    )
    re_m = Arblib.Mag(); im_m = Arblib.Mag(); l1_m = Arblib.Mag(); prod_m = Arblib.Mag()
    row_m = Arblib.Mag(); tot_m = Arblib.Mag(); rat_m = Arblib.Mag()
    κ_max = 0.0; ρ_max = 0.0
    for i in 1:n
        ev_af = eval_tm_range_centered(AF_tm[i], α)
        Bool(Arblib.isfinite(ev_af)) || return (false, Inf, Inf)
        Arblib.get!(y_mags[i], ev_af)
        Arblib.zero!(row_m)
        for j in 1:n
            ev_m = eval_tm_range_centered(M_tm[i, j], α)
            Bool(Arblib.isfinite(ev_m)) || return (false, Inf, Inf)
            _arb_l1_mag!(l1_m, ev_m, re_m, im_m)
            Arblib.mul!(prod_m, l1_m, r_mags[j])
            Arblib.add!(row_m, row_m, prod_m)
        end
        Arblib.set!(q_mags[i], row_m)
        Arblib.add!(tot_m, y_mags[i], row_m)
        Arblib.div!(rat_m, row_m, r_mags[i]); ρi = Arblib.get(rat_m)
        Arblib.div!(rat_m, tot_m, r_mags[i]); κi = Arblib.get(rat_m)
        ρi > ρ_max && (ρ_max = ρi); κi > κ_max && (κ_max = κi)
        (isfinite(κi) && κi < κ_limit) || return (false, κ_max, ρ_max)
    end
    return (true, κ_max, ρ_max)
end

@noinline function _apply_precond_arb!(
        dst::AbstractArray{TaylorModel3{Acb}},
        A0::AcbRefMatrix,
        A1::AcbRefMatrix,
        src::AbstractArray{TaylorModel3{Acb}},
        B_m::AcbRefMatrix,
        C_m::AcbRefMatrix,
        use_A1::Bool,
        is_mat::Bool,
        prec::Int,
    )
    n = size(A0, 1); ncols = is_mat ? n : 1
    iv01 = Acb(prec = prec); Arblib.set!(Arblib.realref(iv01), 0.5)
    Arblib.add_error!(Arblib.realref(iv01), Arblib.Mag(0.5)); Arblib.zero!(Arblib.imagref(iv01))
    one_acb = Acb(prec = prec); Arblib.one!(one_acb)
    tmp_acb = Acb(prec = prec)
    for d in 0:4
        for j in 1:ncols, i in 1:n
            Arblib.set!(B_m[i, j], _tm_get(src[(j - 1) * n + i], d))
        end
        Arblib.mul!(C_m, A0, B_m)
        for j in 1:ncols, i in 1:n
            el = _tm_get(dst[(j - 1) * n + i], d)
            if d == 0
                if is_mat
                    i == j ? Arblib.sub!(el, one_acb, C_m[i, j]) : Arblib.neg!(el, C_m[i, j])
                else
                    Arblib.set!(el, C_m[i, j])
                end
            else
                is_mat ? Arblib.sub!(el, el, C_m[i, j]) : Arblib.add!(el, el, C_m[i, j])
            end
        end
        if use_A1
            Arblib.mul!(C_m, A1, B_m)
            for j in 1:ncols, i in 1:n
                if d < 4
                    el = _tm_get(dst[(j - 1) * n + i], d + 1)
                    is_mat ? Arblib.neg!(el, C_m[i, j]) : Arblib.set!(el, C_m[i, j])
                else
                    Arblib.mul!(tmp_acb, C_m[i, j], iv01)
                    el = dst[(j - 1) * n + i].c4
                    is_mat ? Arblib.sub!(el, el, tmp_acb) : Arblib.add!(el, el, tmp_acb)
                end
            end
        end
    end
    return dst
end

@noinline function _try_step_arb!(
        ws::CertifiedTrackerWorkspace,
        cw::_ChartWorkspace,
        seg::_ExactSegment,
        st::_ArbTrackState,
        save_tubes::Bool,
    )
    n, k, prec = ws.n, ws.k, st.prec
    _ensure_arb!(cw, prec)
    one_arb = Arblib.Arb(prec = prec); Arblib.one!(one_arb)
    rem_arb = Arblib.Arb(prec = prec); Arblib.sub!(rem_arb, one_arb, st.t_arb)
    rem_ub = Arblib.Arf(prec = prec); Arblib.get_ubound!(rem_ub, rem_arb)
    h_use = Arblib.Arb(prec = prec); Arblib.set!(h_use, st.h_arb); Arblib.get_mid!(h_use, h_use)
    aiming_end = false
    if Arblib.cmp(Arblib.midref(h_use), rem_ub) >= 0
        Arblib.set!(h_use, rem_ub); aiming_end = true
    end

    x_v = AcbRefVector(n; prec = prec); for i in 1:n
        Arblib.set!(x_v[i], st.x_mid[i])
    end
    p_v = AcbRefVector(k; prec = prec); _fill_param_pt_arb!(p_v, seg, st.t_arb, prec)
    J0_v = AcbRefVector(n * n; prec = prec)
    J0 = AcbRefMatrix(n, n; prec = prec); A0 = AcbRefMatrix(n, n; prec = prec)
    ModelKit.execute!(J0_v, cw.I_J_pt_arb, x_v, p_v)
    _copy_acb_vec_to_mat!(J0, J0_v, n)
    Bool(Arblib.approx_inv!(A0, J0)) || return (:escalate, 0.0, Inf, Inf, nothing)

    # Order-3 predictor in Arb (3 TM evals, 1 inverse)
    P_tm = _fill_param_tm_arb(seg, st.t_arb, h_use, prec)
    z = Acb(prec = prec)
    X_pt = [TaylorModel3{Acb}(copy(st.x_mid[i]), copy(z), copy(z), copy(z), copy(z)) for i in 1:n]
    F_tm = [TaylorModel3{Acb}(copy(z)) for _ in 1:n]
    rhs_v = AcbRefMatrix(n, 1; prec = prec); sol_v = AcbRefMatrix(n, 1; prec = prec)
    vs = Vector{Vector{Acb}}(undef, 3)
    for ord in 1:3
        ModelKit.execute!(F_tm, cw.I_F_arb, X_pt, P_tm)
        for i in 1:n
            Arblib.neg!(rhs_v[i, 1], _tm_get(F_tm[i], ord))
            Arblib.get_mid!(rhs_v[i, 1], rhs_v[i, 1])
        end
        Arblib.mul!(sol_v, A0, rhs_v)
        vo = Acb[
            let a = Acb(prec = prec)
                Arblib.set!(a, sol_v[i, 1]); Arblib.get_mid!(a, a); a
            end for i in 1:n
        ]
        all(a -> Bool(Arblib.isfinite(a)), vo) || return (:escalate, 0.0, Inf, Inf, nothing)
        vs[ord] = vo
        for i in 1:n
            X_pt[i] = _tm_set(X_pt[i], ord, vo[i])
        end
    end
    v1, v2, v3 = vs[1], vs[2], vs[3]

    # Full-precision Arb pole-distance cap
    m0 = Arblib.Mag(); m1 = Arblib.Mag(); m2 = Arblib.Mag(); m3 = Arblib.Mag()
    tot_m = Arblib.Mag(); thr_m = Arblib.Mag(); ratio_m = Arblib.Mag()
    τ_pole_m = Arblib.Mag(); Arblib.inf!(τ_pole_m); has_pole = false; tiny_m = Arblib.Mag(1.0e-12)
    for i in 1:n
        Arblib.get!(m0, st.x_mid[i]); Arblib.get!(m1, v1[i]); Arblib.get!(m2, v2[i]); Arblib.get!(m3, v3[i])
        Arblib.max!(tot_m, m0, m1); Arblib.mul!(thr_m, tot_m, tiny_m)
        if Arblib.cmp(m2, thr_m) > 0 && !Bool(Arblib.iszero(m3))
            Arblib.max!(tot_m, tot_m, m2); Arblib.mul!(thr_m, tot_m, tiny_m)
            if Arblib.cmp(m3, thr_m) > 0
                Arblib.div!(ratio_m, m2, m3)
                if Bool(Arblib.isfinite(ratio_m)) && Arblib.cmp(ratio_m, τ_pole_m) < 0
                    Arblib.set!(τ_pole_m, ratio_m); has_pole = true
                end
            end
        end
    end
    if has_pole && Arblib.cmp(τ_pole_m, Arblib.Mag(1.1)) < 0
        s_m = Arblib.Mag(); Arblib.mul!(s_m, τ_pole_m, Arblib.Mag(0.65)); Arblib.min!(s_m, s_m, Arblib.Mag(0.7))
        s_arb = _arb_mag_to_arb_up(s_m, prec); Arblib.get_mid!(s_arb, s_arb)
        Arblib.mul!(h_use, h_use, s_arb); Arblib.get_mid!(h_use, h_use)
        Arblib.set!(st.h_arb, h_use); aiming_end = false
        s1 = Acb(prec = prec); Arblib.set!(Arblib.realref(s1), s_arb)
        s2 = Acb(prec = prec); Arblib.sqr!(s2, s1)
        s3 = Acb(prec = prec); Arblib.mul!(s3, s2, s1)
        for i in 1:n
            Arblib.mul!(v1[i], v1[i], s1); Arblib.get_mid!(v1[i], v1[i])
            Arblib.mul!(v2[i], v2[i], s2); Arblib.get_mid!(v2[i], v2[i])
            Arblib.mul!(v3[i], v3[i], s3); Arblib.get_mid!(v3[i], v3[i])
        end
        P_tm = _fill_param_tm_arb(seg, st.t_arb, h_use, prec)
    end

    r_mags = [Arblib.Mag() for _ in 1:n]
    X_tube = Vector{TaylorModel3{Acb}}(undef, n)
    for i in 1:n
        Arblib.get!(r_mags[i], st.r_tube[i])
        X_pt[i] = TaylorModel3{Acb}(copy(st.x_mid[i]), v1[i], v2[i], v3[i], copy(z))
        c0_t = copy(st.x_mid[i]); Arblib.add_error!(c0_t, r_mags[i])
        X_tube[i] = TaylorModel3{Acb}(c0_t, v1[i], v2[i], v3[i], copy(z))
    end
    ModelKit.execute!(F_tm, cw.I_F_arb, X_pt, P_tm)
    J_tm = [TaylorModel3{Acb}(copy(z)) for _ in 1:n, _ in 1:n]
    ModelKit.execute!(vec(J_tm), cw.I_J_arb, X_tube, P_tm)
    (all(isfinite, F_tm) && all(isfinite, J_tm)) || return (:escalate, 0.0, Inf, Inf, nothing)

    # :taylor1 linear preconditioner A1 = -A0 * mid(J_tm.c1) * A0 with ‖A1‖₁ ≤ 4 ‖A0‖₁ guard
    J1_m = AcbRefMatrix(n, n; prec = prec)
    for j in 1:n, i in 1:n
        Arblib.set!(J1_m[i, j], J_tm[i, j].c1); Arblib.get_mid!(J1_m[i, j], J1_m[i, j])
    end
    tmp_m = AcbRefMatrix(n, n; prec = prec); A1 = AcbRefMatrix(n, n; prec = prec)
    Arblib.mul!(tmp_m, A0, J1_m); Arblib.mul!(A1, tmp_m, A0); Arblib.neg!(A1, A1)
    nrmA0_m = Arblib.Mag(); nrmA1_m = Arblib.Mag(); col_m = Arblib.Mag(); ent_m = Arblib.Mag()
    for j in 1:n
        Arblib.zero!(col_m)
        for i in 1:n
            Arblib.get_mid!(A0[i, j], A0[i, j]); Arblib.get!(ent_m, A0[i, j]); Arblib.add!(col_m, col_m, ent_m)
        end
        Arblib.max!(nrmA0_m, nrmA0_m, col_m)
        Arblib.zero!(col_m)
        for i in 1:n
            Arblib.get_mid!(A1[i, j], A1[i, j]); Arblib.get!(ent_m, A1[i, j]); Arblib.add!(col_m, col_m, ent_m)
        end
        Arblib.max!(nrmA1_m, nrmA1_m, col_m)
    end
    Arblib.mul!(col_m, nrmA0_m, Arblib.Mag(4.0))
    use_A1 = Bool(Arblib.isfinite(nrmA1_m)) && Arblib.cmp(nrmA1_m, col_m) <= 0
    if !use_A1
        for j in 1:n, i in 1:n
            Arblib.zero!(A1[i, j])
        end
    end

    AF_tm = [TaylorModel3{Acb}(Acb(prec = prec), Acb(prec = prec), Acb(prec = prec), Acb(prec = prec), Acb(prec = prec)) for _ in 1:n]
    M_tm = [TaylorModel3{Acb}(Acb(prec = prec), Acb(prec = prec), Acb(prec = prec), Acb(prec = prec), Acb(prec = prec)) for _ in 1:n, _ in 1:n]
    _apply_precond_arb!(AF_tm, A0, A1, F_tm, rhs_v, sol_v, use_A1, false, prec)
    _apply_precond_arb!(M_tm, A0, A1, J_tm, J0, tmp_m, use_A1, true, prec)

    # Check K(0) handoff and spatial/residual health
    y0_mags = [Arblib.Mag() for _ in 1:n]; q0_mags = [Arblib.Mag() for _ in 1:n]
    re_m = Arblib.Mag(); im_m = Arblib.Mag(); l1_m = Arblib.Mag(); prod_m = Arblib.Mag()
    row_m = Arblib.Mag(); k0_m = Arblib.Mag(); rat_m = Arblib.Mag(); rc_m = Arblib.Mag(); ru_m = Arblib.Mag()
    case1 = true; case2 = true; max_ρ0 = 0.0; max_y0_rel = 0.0
    for i in 1:n
        Arblib.get!(y0_mags[i], AF_tm[i].c0)
        Arblib.zero!(row_m)
        for j in 1:n
            _arb_l1_mag!(l1_m, M_tm[i, j].c0, re_m, im_m)
            Arblib.mul!(prod_m, l1_m, r_mags[j]); Arblib.add!(row_m, row_m, prod_m)
        end
        Arblib.set!(q0_mags[i], row_m)
        Arblib.add!(k0_m, y0_mags[i], row_m)
        Arblib.get!(rc_m, st.r_core[i]); Arblib.get_mag_lower!(ru_m, st.r_uniq[i])
        case1 &= Arblib.cmp(rc_m, r_mags[i]) < 0
        case2 &= Bool(Arblib.isfinite(k0_m)) && Arblib.cmp(k0_m, ru_m) < 0
        Arblib.div!(rat_m, row_m, r_mags[i]); ρ0 = Arblib.get(rat_m)
        Arblib.div!(rat_m, y0_mags[i], r_mags[i]); yr = Arblib.get(rat_m)
        ρ0 > max_ρ0 && (max_ρ0 = ρ0); yr > max_y0_rel && (max_y0_rel = yr)
    end
    (case1 || case2) || return (:adjust_r, 0.0, Inf, max_ρ0, nothing)
    health = _classify_k0_health(max_ρ0, max_y0_rel)
    health === :ok || return (health, 0.0, Inf, max_ρ0, nothing)

    y_mags = [Arblib.Mag() for _ in 1:n]; q_mags = [Arblib.Mag() for _ in 1:n]
    ok, κ_acc, ρ_acc = _eval_krawczyk_alpha_arb!(AF_tm, M_tm, r_mags, y_mags, q_mags, 1.0, n, 0.96)
    α_acc = 1.0
    if !ok
        ok_lo, κ_lo, ρ_lo = _eval_krawczyk_alpha_arb!(AF_tm, M_tm, r_mags, y_mags, q_mags, 0.35, n, 0.96)
        if !ok_lo
            if isfinite(ρ_lo) && ρ_lo < 0.25 && isfinite(max_ρ0) && max_ρ0 < 0.05
                return (:grow_r, 0.0, Inf, max_ρ0, nothing)
            end
            Arblib.set!(st.h_arb, h_use)
            return (:shrink_h, 0.0, Inf, max_ρ0, nothing)
        end
        lo = 0.35; hi = 1.0; κ_acc = κ_lo; ρ_acc = ρ_lo
        for _ in 1:6
            mid = 0.5 * (lo + hi)
            ok_m, κ_m, ρ_m = _eval_krawczyk_alpha_arb!(AF_tm, M_tm, r_mags, y_mags, q_mags, mid, n, 0.96)
            if ok_m
                lo = mid; κ_acc = κ_m; ρ_acc = ρ_m
            else
                hi = mid
            end
        end
        α_acc = lo
    end

    # Advance t_arb using strict lower bound on t_old + α_acc * h_use
    t_old_arb = copy(st.t_arb)
    α_arb = Arblib.Arb(prec = prec); Arblib.set!(α_arb, α_acc)
    dt_arb = Arblib.Arb(prec = prec); Arblib.mul!(dt_arb, α_arb, h_use)
    t_sum = Arblib.Arb(prec = prec); Arblib.add!(t_sum, st.t_arb, dt_arb)
    t_lb = Arblib.Arf(prec = prec); Arblib.get_lbound!(t_lb, t_sum)
    t_next = Arblib.Arb(prec = prec)
    if (aiming_end && α_acc == 1.0) || Arblib.cmp(t_lb, Arblib.midref(one_arb)) >= 0
        Arblib.one!(t_next)
    else
        Arblib.set!(t_next, t_lb)
    end
    Bool(Arblib.gt(t_next, t_old_arb)) || return (:escalate, 0.0, Inf, max_ρ0, nothing)
    α_eval_arb = Arblib.Arb(prec = prec); Arblib.sub!(α_eval_arb, t_next, t_old_arb); Arblib.div!(α_eval_arb, α_eval_arb, h_use)
    α_eval = Acb(prec = prec); Arblib.set!(Arblib.realref(α_eval), α_eval_arb)

    new_x_mid = Vector{Acb}(undef, n); new_r_core = Vector{Arblib.Arb}(undef, n); new_r_uniq = Vector{Arblib.Arb}(undef, n)
    z_mid_rad = Arblib.Mag(); shift_m = Arblib.Mag(); k_end = Arblib.Mag()
    for i in 1:n
        xb = eval_tm_at(X_pt[i], α_eval); af_e = eval_tm_at(AF_tm[i], α_eval)
        z_k = ModelKit.acb_sub(xb, af_e)
        xm = copy(z_k); Arblib.get_mid!(xm, xm); new_x_mid[i] = xm
        _acb_max_rad_mag!(z_mid_rad, z_k)
        Arblib.zero!(row_m)
        for j in 1:n
            _arb_l1_mag!(l1_m, eval_tm_at(M_tm[i, j], α_eval), re_m, im_m)
            Arblib.mul!(prod_m, l1_m, r_mags[j]); Arblib.add!(row_m, row_m, prod_m)
        end
        Arblib.add!(k_end, row_m, z_mid_rad)
        new_r_core[i] = _arb_mag_to_arb_up(k_end, prec)
        diff_x = ModelKit.acb_sub(xm, xb)
        Arblib.get!(re_m, Arblib.realref(diff_x)); Arblib.get!(im_m, Arblib.imagref(diff_x))
        Arblib.max!(shift_m, re_m, im_m)
        u_diff = Arblib.Arb(prec = prec); Arblib.sub!(u_diff, st.r_tube[i], _arb_mag_to_arb_up(shift_m, prec))
        u_lb = Arblib.Arf(prec = prec); Arblib.get_lbound!(u_lb, u_diff)
        ru = Arblib.Arb(prec = prec); Arblib.set!(ru, u_lb)
        if !Bool(Arblib.is_positive(ru)) || !Bool(Arblib.lt(new_r_core[i], ru))
            Arblib.set!(st.h_arb, h_use); return (:shrink_h, 0.0, Inf, max_ρ0, nothing)
        end
        new_r_uniq[i] = ru
    end

    tube_seg = if save_tubes
        _acb_mid_cd(a::Acb) = CDisk(
            ComplexF64(
                Float64(Arblib.midref(Arblib.realref(a))),
                Float64(Arblib.midref(Arblib.imagref(a)))
            )
        )
        tm_cd = TaylorModel3{CDisk}[
            TaylorModel3{CDisk}(
                _acb_mid_cd(X_pt[i].c0), _acb_mid_cd(X_pt[i].c1),
                _acb_mid_cd(X_pt[i].c2), _acb_mid_cd(X_pt[i].c3), zero(CDisk)
            )
                for i in 1:n
        ]
        CertifiedTubeSegment(
            Float64x2(Float64(t_old_arb)), Float64x2(Float64(t_next)), Float64(h_use), α_acc, cw.cs.chart,
            tm_cd, copy(X_pt), Float64[Arblib.get(r_mags[i]) for i in 1:n],
            Arblib.Arb[copy(st.r_tube[i]) for i in 1:n], copy(t_old_arb), copy(t_next), copy(h_use),
        )
    else
        nothing
    end

    st.t_arb = t_next; st.x_mid = new_x_mid; st.r_core = new_r_core; st.r_uniq = new_r_uniq
    h_fac = α_acc == 1.0 ? clamp((0.55 / max(κ_acc, 0.05))^0.25, 1.0, 2.0) : 0.9 * α_acc
    fac_arb = Arblib.Arb(prec = prec); Arblib.set!(fac_arb, h_fac)
    Arblib.mul!(st.h_arb, h_use, fac_arb); Arblib.get_mid!(st.h_arb, st.h_arb)

    res_fl_m = Arblib.Mag()
    scale_all = max_ρ0 > 1.0e-300 ? clamp(0.16 / max_ρ0, 0.25, 4.0) : 2.0
    s_arb = Arblib.Arb(prec = prec); Arblib.set!(s_arb, scale_all)
    for i in 1:n
        rt_new = Arblib.Arb(prec = prec); Arblib.mul!(rt_new, st.r_tube[i], s_arb)
        Arblib.mul!(res_fl_m, y0_mags[i], Arblib.Mag(20.0))
        fl_arb = _arb_mag_to_arb_up(res_fl_m, prec)
        Bool(Arblib.lt(rt_new, fl_arb)) && Arblib.set!(rt_new, fl_arb)
        Arblib.get_mid!(rt_new, rt_new); st.r_tube[i] = rt_new
    end
    return (:accepted, α_acc, κ_acc, ρ_acc, tube_seg)
end

###############################################################################
## Certified Canonical Projective Chart Switching
###############################################################################

function _choose_best_chart(x_abs::Vector{Float64}, cur_chart::Int)
    n = length(x_abs)
    maximum(x_abs) > 2.0 || return cur_chart
    best_c = 0; best_v = cur_chart == 0 ? 1.0 : x_abs[cur_chart]
    @inbounds for k in 1:n
        vk = k == cur_chart ? 1.0 : x_abs[k]
        vk > best_v && (best_v = vk; best_c = k)
    end
    return best_c
end

@noinline function _switch_chart_certified!(
        ws::CertifiedTrackerWorkspace,
        seg::_ExactSegment,
        cur_chart::Int,
        new_chart::Int,
        x0_f64::Vector{ComplexF64},
        x0_dd::Vector{ComplexDF64},
        t_dd::Float64x2,
        tier::Symbol,
        arb_st::Union{Nothing, _ArbTrackState},
        max_precision::Int,
    )
    n = ws.n
    if tier === :arb && arb_st !== nothing
        prec = arb_st.prec
        p_v = AcbRefVector(ws.k; prec = prec); _fill_param_pt_arb!(p_v, seg, arb_st.t_arb, prec)
        p_ex = Any[copy(p_v[j]) for j in 1:ws.k]
        E_old = Acb[
            let e = copy(arb_st.x_mid[i])
                Arblib.add_error!(e, arb_st.r_core[i]); e
            end for i in 1:n
        ]
        E_img = _map_chart_arb(E_old, cur_chart, new_chart)
        all(z -> Bool(Arblib.isfinite(z)), E_img) || return (false, nothing)
        x_guess = Acb[
            let m = copy(E_img[i])
                Arblib.get_mid!(m, m); m
            end for i in 1:n
        ]
        ok, new_box, _, _ = _certify_point_box!(ws, new_chart, x_guess, p_ex; max_precision, start_precision = prec)
        ok || return (false, nothing)
        u_new_arb = new_box.uniqueness_arb === nothing ? _box_as_arb(new_box, prec)[2] : new_box.uniqueness_arb
        all(i -> _acb_contains_interior(u_new_arb[i], E_img[i]), 1:n) || return (false, nothing)
        return (true, new_box)
    end
    p_ex = Any[seg.p0_dd[j] + DDDisk(t_dd) * seg.dp_dd[j] for j in 1:ws.k]
    E_old = if tier === :cdisk
        CDisk[CDisk(x0_f64[i], ws.r_core[i]) for i in 1:n]
    else
        CDisk[
            CDisk(
                DDDisk(
                    x0_dd[i].re._limbs[1], x0_dd[i].re._limbs[2],
                    x0_dd[i].im._limbs[1], x0_dd[i].im._limbs[2], ws.r_core[i]
                )
            ) for i in 1:n
        ]
    end
    E_img = _map_chart_disks(E_old, cur_chart, new_chart)
    all(isfinite, E_img) || return (false, nothing)
    ok, new_box, _, _ = _certify_point_box!(ws, new_chart, ComplexF64[e.m for e in E_img], p_ex; max_precision)
    ok || return (false, nothing)
    img_box = CertifiedBox(ComplexF64[e.m for e in E_img], Float64[e.r for e in E_img], Float64[e.r for e in E_img], new_chart)
    enclosure_in_uniqueness(img_box, new_box) && return (true, new_box)
    ok_t, tight_old, _, _ = _certify_point_box!(ws, cur_chart, tier === :cdisk ? x0_f64 : x0_dd, p_ex; max_precision)
    if ok_t
        old_box = _make_disk_or_dd_box(tier, x0_f64, x0_dd, ws.r_core, ws.r_uniq, cur_chart)
        if (enclosure_in_uniqueness(tight_old, old_box) || enclosure_in_uniqueness(old_box, tight_old)) &&
                enclosure_in_uniqueness(tight_old, new_box)
            return (true, new_box)
        end
    end
    return (false, nothing)
end

###############################################################################
## Master Single-Path Multi-Segment Tracker
###############################################################################

@inline _tier_rank(s::Symbol) = s === :cdisk ? 1 : s === :mixed_dd ? 2 : s === :dddisk ? 3 : 4

@noinline function _arb_h_below_floor(h_arb::Arblib.Arb, prec::Int)
    fl = Arblib.Arb(prec = prec); Arblib.one!(fl); Arblib.mul_2exp!(fl, fl, -prec + 24)
    return Bool(Arblib.lt(h_arb, fl))
end

# Shared endpoint Krawczyk midpoint shift for `:cdisk`, `:mixed_dd`, and `:dddisk`
function _endpoint_krawczyk_shift_disk!(
        ws::CertifiedTrackerWorkspace,
        tier::Symbol,
        α_dd_ball::DDDisk,
        n::Int,
    )
    rad_scale = 1.0 + (n + 4) * BALL_U
    underflow = (n + 4) * floatmin(Float64)
    if tier === :cdisk
        α_eval = CDisk(α_dd_ball)
        @inbounds for i in 1:n
            xb = eval_tm_at(ws.X_pt_cd[i], α_eval)
            z_k = xb - eval_tm_at(ws.AF_tm_cd[i], α_eval)
            s = 0.0
            for j in 1:n
                s = muladd(disk_mag(eval_tm_at(ws.M_tm_cd[i, j], α_eval)), ws.r_vec[j], s)
            end
            rc_n = up(fma(s, rad_scale, underflow) + z_k.r)
            ru_n = down(ws.r_vec[i] - disk_mag(CDisk(z_k.m) - xb))
            (isfinite(z_k.m) && isfinite(rc_n) && isfinite(ru_n) && rc_n < ru_n) || return false
            ws.x_tmp_f64[i] = z_k.m; ws.r_core_next[i] = rc_n; ws.r_uniq_next[i] = ru_n
        end
        return true
    end
    dd = _ensure_dd_work!(ws)
    α_cd = CDisk(α_dd_ball)
    @inbounds for i in 1:n
        xb = eval_tm_at(dd.X_pt[i], α_dd_ball)
        af_dd = tier === :mixed_dd ? DDDisk(eval_tm_at(ws.AF_tm_cd[i], α_cd)) :
            eval_tm_at(dd.AF_tm[i], α_dd_ball)
        z_dd = xb - af_dd
        x_next_dd = _cdf_from_dddisk(z_dd)
        z_mid = tier === :mixed_dd ? DDDisk(x_next_dd) : DDDisk(z_dd.rh, z_dd.rl, z_dd.ih, z_dd.il, 0.0)
        s = 0.0
        if tier === :mixed_dd
            for j in 1:n
                s = muladd(disk_mag(eval_tm_at(ws.M_tm_cd[i, j], α_cd)), ws.r_vec[j], s)
            end
        else
            for j in 1:n
                s = muladd(dddisk_mag(eval_tm_at(dd.M_tm[i, j], α_dd_ball)), ws.r_vec[j], s)
            end
        end
        q_e = fma(s, rad_scale, underflow)
        rc_n = up(q_e + (tier === :mixed_dd ? dddisk_mag(z_mid - z_dd) : z_dd.r))
        ru_n = down(ws.r_vec[i] - dddisk_mag(z_mid - xb))
        (isfinite(z_dd) && isfinite(rc_n) && isfinite(ru_n) && rc_n < ru_n) || return false
        dd.x_tmp[i] = x_next_dd
        ws.x_tmp_f64[i] = ComplexF64(x_next_dd)
        ws.r_core_next[i] = rc_n; ws.r_uniq_next[i] = ru_n
    end
    return true
end

Base.@nospecializeinfer function _track_certified_path!(
        ws::CertifiedTrackerWorkspace,
        @nospecialize(x_start::AbstractVector),
        segments::Vector{_ExactSegment};
        preconditioner::Symbol = :taylor1,
        max_steps::Int = 50_000,
        max_precision::Int = 1024,
        min_step::Float64 = 1.0e-14,
        initial_step::Float64 = 0.25,
        save_tubes::Bool = false,
        @nospecialize(start_box_pre::Union{Nothing, CertifiedBox} = nothing),
        @nospecialize(cancel::Union{Nothing, Threads.Atomic{Bool}} = nothing),
        report_steps::Bool = false,
    )
    _track_certified_path_impl!(
        ws, x_start, segments, preconditioner, max_steps,
        max_precision, min_step, initial_step, save_tubes, start_box_pre, cancel, report_steps
    )
end

mutable struct _CertifiedTrackState
    cur_chart::Int
    tier::Symbol
    max_tier::Symbol
    max_bits::Int
    arb_st::Union{Nothing, _ArbTrackState}
    x0_f64::Vector{ComplexF64}
    x0_dd::Vector{ComplexDF64}
    total_steps::Int
    total_rejections::Int
    chart_switches::Int
    cooldown::Int
    d0_prev::Float64
    cd_just_refined::Bool
    consec_rejects::Int
    t_dd::Float64x2
    h::Float64
    tubes::Union{Nothing, Vector{Vector{CertifiedTubeSegment}}}
    x_abs_buf::Vector{Float64}
end

@noinline function _ct_load_box_into_state!(
        ws::CertifiedTrackerWorkspace, cst::_CertifiedTrackState,
        box::CertifiedBox, cur_t_dd::Float64x2, cur_h::Float64
    )
    n = ws.n
    prev_chart = cst.cur_chart
    cst.cur_chart = box.chart
    copyto!(cst.x0_f64, box.center)
    @inbounds for i in 1:n
        cst.x0_dd[i] = ComplexDF64(cst.x0_f64[i])
        ws.r_core[i] = box.radius[i]
        ws.r_uniq[i] = box.uniqueness_radius[i]
        ws.r_vec[i] = max(8.0 * box.radius[i], 0.5 * box.uniqueness_radius[i])
    end
    if cst.tier === :arb || (
            box.center_arb !== nothing &&
                (!all(isfinite, box.center) || any(i -> box.uniqueness_radius[i] <= box.radius[i], 1:n))
        )
        arb_st = cst.arb_st
        prec_b = box.center_arb !== nothing ? max(128, precision(box.center_arb[1])) :
            (arb_st !== nothing ? arb_st.prec : 128)
        t_a = arb_st !== nothing ? copy(arb_st.t_arb) : ModelKit.arb_from_dd_exact(cur_t_dd, prec_b)
        h_a = arb_st !== nothing ? copy(arb_st.h_arb) : (
                let a = Arblib.Arb(prec = prec_b)
                    Arblib.set!(a, cur_h); a
            end
            )
        cst.arb_st = _arb_state_from_box(box, prec_b, t_a, h_a, arb_st, box.chart == prev_chart)
        cst.tier = :arb
        _tier_rank(:arb) > _tier_rank(cst.max_tier) && (cst.max_tier = :arb)
        prec_b > cst.max_bits && (cst.max_bits = prec_b)
    end
    return nothing
end

@noinline function _ct_retighten_arb_at!(
        ws::CertifiedTrackerWorkspace, cst::_CertifiedTrackState,
        seg::_ExactSegment, cw::_ChartWorkspace, t_dd::Float64x2, h_cur::Float64,
        max_p::Int, start_p::Int
    )
    n = ws.n
    st_a = cst.arb_st::_ArbTrackState
    p_v = AcbRefVector(ws.k; prec = start_p)
    _fill_param_pt_arb!(p_v, seg, st_a.t_arb, start_p)
    p_ex = Any[copy(p_v[j]) for j in 1:ws.k]
    ok_r, box_r, _, _ = _certify_point_box!(ws, cst.cur_chart, st_a.x_mid, p_ex; max_precision = max_p, start_precision = start_p)
    if ok_r && box_r.center_arb !== nothing
        old_u = Acb[_make_inner_uniq_acb(st_a.x_mid[i], st_a.r_uniq[i]) for i in 1:n]
        new_e, _ = _box_as_arb(box_r, start_p)
        all(i -> _acb_contains_interior(old_u[i], new_e[i]), 1:n) &&
            _ct_load_box_into_state!(ws, cst, box_r, t_dd, h_cur)
    end
    cst.arb_st !== nothing && _fallback_refine_arb!(ws, cw, seg, cst.arb_st::_ArbTrackState)
    return nothing
end

@noinline function _ct_polish_dd_at!(
        ws::CertifiedTrackerWorkspace, cst::_CertifiedTrackState,
        seg::_ExactSegment, t_dd::Float64x2
    )
    n = ws.n
    cw = ws.chart_ws[cst.cur_chart + 1]
    dd = _ensure_dd_work!(ws)
    _fill_param_cdf!(dd.p_tmp, seg, t_dd)
    copyto!(dd.x_tmp, cst.x0_dd)
    _newton_polish_vec!(cw.sys_w, dd.u, dd.J0, dd.lu, dd.rhs, dd.x_tmp, dd.p_tmp, 4, 1.0e-30)
    ok_shift = true
    @inbounds for i in 1:n
        shift = dddisk_mag(DDDisk(dd.x_tmp[i]) - DDDisk(cst.x0_dd[i]))
        rc_s = up(ws.r_core[i] + shift); ru_s = down(ws.r_uniq[i] - shift)
        (isfinite(rc_s) && isfinite(ru_s) && rc_s < ru_s) || (ok_shift = false; break)
    end
    if ok_shift
        @inbounds for i in 1:n
            shift = dddisk_mag(DDDisk(dd.x_tmp[i]) - DDDisk(cst.x0_dd[i]))
            cst.x0_dd[i] = dd.x_tmp[i]; cst.x0_f64[i] = ComplexF64(dd.x_tmp[i])
            ws.r_core[i] = up(ws.r_core[i] + shift); ws.r_uniq[i] = down(ws.r_uniq[i] - shift)
        end
    end
    return nothing
end

@noinline function _ct_escalate_to_arb!(
        ws::CertifiedTrackerWorkspace, cst::_CertifiedTrackState,
        seg::_ExactSegment, t_dd::Float64x2, h_cur::Float64,
        target_prec::Int, max_precision::Int
    )
    n = ws.n
    prec_a = max(128, target_prec)
    t_a = ModelKit.arb_from_dd_exact(t_dd, prec_a)
    h_a = Arblib.Arb(prec = prec_a); Arblib.set!(h_a, max(h_cur, 1.0e-12))
    xm = Vector{Acb}(undef, n); rc = Vector{Arblib.Arb}(undef, n)
    ru = Vector{Arblib.Arb}(undef, n); rt = Vector{Arblib.Arb}(undef, n)
    r_mid_m = Arblib.Mag()
    for i in 1:n
        xm_raw = cst.tier === :cdisk ? ModelKit.acb_from_exact(cst.x0_f64[i], prec_a) :
            ModelKit.acb_from_exact(DDDisk(cst.x0_dd[i]), prec_a)
        _acb_max_rad_mag!(r_mid_m, xm_raw)
        r_mid_f = Float64(r_mid_m, Arblib.ArbRoundUp)
        xm[i] = copy(xm_raw); Arblib.get_mid!(xm[i], xm[i])
        a_c = Arblib.Arb(prec = prec_a); Arblib.set!(a_c, up(ws.r_core[i] + ModelKit.SQRT2_UP * r_mid_f)); rc[i] = a_c
        a_u = Arblib.Arb(prec = prec_a); Arblib.set!(a_u, max(0.0, down(down(ws.r_uniq[i] / ModelKit.SQRT2_UP) - r_mid_f))); ru[i] = a_u
        a_t = Arblib.Arb(prec = prec_a); Arblib.set!(a_t, max(ws.r_vec[i], 4.0 * ws.r_core[i])); rt[i] = a_t
    end
    cst.arb_st = _ArbTrackState(prec_a, t_a, h_a, xm, rc, ru, rt)
    cst.tier = :arb
    _tier_rank(:arb) > _tier_rank(cst.max_tier) && (cst.max_tier = :arb)
    prec_a > cst.max_bits && (cst.max_bits = prec_a)
    cst.cooldown = 8
    _ct_retighten_arb_at!(ws, cst, seg, ws.chart_ws[cst.cur_chart + 1], t_dd, h_cur, min(max_precision, prec_a * 2), prec_a)
    return nothing
end

@noinline function _ct_escalate_disk_tier!(
        ws::CertifiedTrackerWorkspace, cst::_CertifiedTrackState,
        seg::_ExactSegment, t_cur::Float64x2, h_cur::Float64,
        max_precision::Int, allow_arb::Bool
    )
    n = ws.n
    if cst.tier === :cdisk
        @inbounds for i in 1:n
            cst.x0_dd[i] = ComplexDF64(cst.x0_f64[i])
        end
        _ct_polish_dd_at!(ws, cst, seg, t_cur)
        cst.tier = :mixed_dd
        _tier_rank(:mixed_dd) > _tier_rank(cst.max_tier) && (cst.max_tier = :mixed_dd)
        106 > cst.max_bits && (cst.max_bits = 106)
        cst.cooldown = 8; cst.consec_rejects = 0
    elseif cst.tier === :mixed_dd
        _ct_polish_dd_at!(ws, cst, seg, t_cur)
        cst.tier = :dddisk
        _tier_rank(:dddisk) > _tier_rank(cst.max_tier) && (cst.max_tier = :dddisk)
        cst.cooldown = 8; cst.consec_rejects = 0
    elseif allow_arb
        _ct_escalate_to_arb!(ws, cst, seg, t_cur, h_cur, 128, max_precision)
        cst.consec_rejects = 0
    end
    return nothing
end

@noinline function _ct_current_state_box_arb(
        cst::_CertifiedTrackState, n::Int
    )::CertifiedBox
    st_d = cst.arb_st::_ArbTrackState
    return _disk_box_from_arb_vec(
        Acb[
            let e = copy(st_d.x_mid[i])
                Arblib.add_error!(e, st_d.r_core[i]); e
            end for i in 1:n
        ],
        Acb[_make_inner_uniq_acb(st_d.x_mid[i], st_d.r_uniq[i]) for i in 1:n], cst.cur_chart
    )
end

function _ct_current_state_box(
        ws::CertifiedTrackerWorkspace, cst::_CertifiedTrackState
    )::CertifiedBox
    if cst.tier === :arb && cst.arb_st !== nothing
        return Base.inferencebarrier(_ct_current_state_box_arb)(cst, ws.n)::CertifiedBox
    end
    return _make_disk_or_dd_box(cst.tier, cst.x0_f64, cst.x0_dd, ws.r_core, ws.r_uniq, cst.cur_chart)
end

@noinline function _ct_fail(
        ws::CertifiedTrackerWorkspace, cst::_CertifiedTrackState,
        start_box::CertifiedBox, code::Symbol
    )::CertifiedPathResult
    return CertifiedPathResult(
        false, code, start_box, _ct_current_state_box(ws, cst),
        cst.total_steps, cst.total_rejections, cst.max_tier, cst.max_bits,
        cst.chart_switches, cst.tubes
    )
end

@noinline function _ct_maybe_projective_switch!(
        ws::CertifiedTrackerWorkspace, cst::_CertifiedTrackState,
        seg::_ExactSegment, t_dd::Float64x2, h_cur::Float64, max_precision::Int
    )::Bool
    n = ws.n
    if cst.tier === :arb && cst.arb_st !== nothing
        st_a = cst.arb_st::_ArbTrackState
        mag = Arblib.Mag()
        for i in 1:n
            Arblib.get!(mag, st_a.x_mid[i]); cst.x_abs_buf[i] = Arblib.get(mag)
        end
    else
        @inbounds for i in 1:n
            cst.x_abs_buf[i] = cst.tier === :cdisk ? abs(cst.x0_f64[i]) : Float64(abs(cst.x0_dd[i]))
        end
    end
    new_c = _choose_best_chart(cst.x_abs_buf, cst.cur_chart)
    new_c == cst.cur_chart && return true
    ok_sw, new_box = _switch_chart_certified!(
        ws, seg, cst.cur_chart, new_c, cst.x0_f64, cst.x0_dd, t_dd,
        cst.tier, cst.arb_st, max_precision
    )
    if ok_sw && new_box !== nothing
        _ct_load_box_into_state!(ws, cst, new_box, t_dd, h_cur)
        if cst.tier === :arb && cst.arb_st !== nothing
            _fallback_refine_arb!(ws, ws.chart_ws[cst.cur_chart + 1], seg, cst.arb_st::_ArbTrackState)
        elseif cst.tier === :cdisk
            _fallback_refine_cd!(ws, ws.chart_ws[cst.cur_chart + 1], seg, cst.x0_f64, t_dd)
            cst.d0_prev = 0.16; cst.cd_just_refined = true
        end
        cst.chart_switches += 1
        return true
    end
    return false
end

@noinline function _ct_init_arb_start!(
        ws::CertifiedTrackerWorkspace, cst::_CertifiedTrackState,
        start_box::CertifiedBox, seg1::_ExactSegment, initial_step::Float64
    )
    prec0 = max(128, precision(start_box.center_arb[1]))
    cst.tier = :arb; cst.max_tier = :arb; cst.max_bits = prec0
    h0 = Arblib.Arb(prec = prec0); Arblib.set!(h0, initial_step)
    cst.arb_st = _arb_state_from_box(start_box, prec0, Arblib.Arb(prec = prec0), h0)
    _fallback_refine_arb!(ws, ws.chart_ws[cst.cur_chart + 1], seg1, cst.arb_st::_ArbTrackState)
    return nothing
end

@noinline function _ct_arb_seg_done(st::_ArbTrackState)::Bool
    one_a = Arblib.Arb(prec = st.prec); Arblib.one!(one_a)
    return Bool(Arblib.ge(st.t_arb, one_a))
end

@noinline function _ct_arb_reset_seg!(st::_ArbTrackState, initial_step::Float64)
    Arblib.zero!(st.t_arb)
    Arblib.set!(st.h_arb, initial_step)
    return nothing
end

@noinline function _ct_step_arb_branch!(
        ws::CertifiedTrackerWorkspace, cst::_CertifiedTrackState,
        cw::_ChartWorkspace, seg::_ExactSegment, seg_idx::Int,
        save_tubes::Bool, max_precision::Int, min_step::Float64
    )::Symbol
    n = ws.n
    st = cst.arb_st::_ArbTrackState
    status, α_acc, κ_acc, ρ_acc, tube_seg = _try_step_arb!(ws, cw, seg, st, save_tubes)
    if status === :accepted
        cst.total_steps += 1; cst.consec_rejects = 0
        if save_tubes && tube_seg !== nothing && cst.tubes !== nothing
            push!(cst.tubes[seg_idx], tube_seg)
        end
        if cst.cooldown > 0
            cst.cooldown -= 1
        elseif α_acc == 1.0 && κ_acc < 0.25 && st.prec <= 128 &&
                Float64(st.h_arb) > 1.0e-4 && all(
                i -> begin
                    m = Arblib.Mag(); Arblib.get!(m, st.x_mid[i]); xm = Arblib.get(m)
                    rc = Float64(st.r_core[i]); ru = Float64(st.r_uniq[i])
                    isfinite(xm) && xm < 1.0e50 && isfinite(rc) && isfinite(ru) &&
                        up(ModelKit.SQRT2_UP * rc) * 16.0 < down(ru) && down(ru) > 1.0e-12 * max(1.0, xm)
                end, 1:n
            ) && all(isfinite, seg.p0_dd) && all(isfinite, seg.dp_dd)
            t_hi = Float64(st.t_arb)
            tmp_a = Arblib.Arb(prec = st.prec); Arblib.set!(tmp_a, t_hi)
            t_rem = Arblib.Arb(prec = st.prec); Arblib.sub!(t_rem, st.t_arb, tmp_a)
            t_lo = Float64(t_rem)
            t_check = Arblib.Arb(prec = st.prec); ModelKit.set_acb_dd!(t_check, t_hi, t_lo, st.prec)
            if Bool(Arblib.equal(t_check, st.t_arb))
                m_up = Arblib.Mag(); m_lo = Arblib.Mag()
                cand_dd = Vector{ComplexDF64}(undef, n); cand_f64 = Vector{ComplexF64}(undef, n)
                cand_rc = Vector{Float64}(undef, n); cand_ru = Vector{Float64}(undef, n); cand_rv = Vector{Float64}(undef, n)
                ok_deesc = true
                for i in 1:n
                    re_hi = Float64(Arblib.midref(Arblib.realref(st.x_mid[i])))
                    im_hi = Float64(Arblib.midref(Arblib.imagref(st.x_mid[i])))
                    Arblib.set!(tmp_a, re_hi); re_rem = Arblib.Arb(prec = st.prec); Arblib.sub!(re_rem, Arblib.realref(st.x_mid[i]), tmp_a)
                    Arblib.set!(tmp_a, im_hi); im_rem = Arblib.Arb(prec = st.prec); Arblib.sub!(im_rem, Arblib.imagref(st.x_mid[i]), tmp_a)
                    cand_dd[i] = ComplexDF64(_dd_hl(re_hi, Float64(re_rem)), _dd_hl(im_hi, Float64(im_rem)))
                    cand_f64[i] = ComplexF64(re_hi, im_hi)
                    diff_a = ModelKit.acb_sub(st.x_mid[i], ModelKit.acb_from_exact(DDDisk(cand_dd[i]), st.prec))
                    Arblib.get!(m_up, diff_a); dd_err = Float64(m_up, Arblib.ArbRoundUp)
                    Arblib.get!(m_up, st.r_core[i]); rc_f = Float64(m_up, Arblib.ArbRoundUp)
                    Arblib.get_mag_lower!(m_lo, st.r_uniq[i]); ru_f = Float64(Arblib.Arf(m_lo), RoundDown)
                    rc_n = up(ModelKit.SQRT2_UP * rc_f + dd_err); ru_n = down(ru_f - dd_err)
                    (isfinite(rc_n) && isfinite(ru_n) && rc_n * 16.0 < ru_n) || (ok_deesc = false; break)
                    cand_rc[i] = rc_n; cand_ru[i] = ru_n
                    cand_rv[i] = clamp(Float64(st.r_tube[i]), 8.0 * rc_n, 0.8 * ru_n)
                end
                if ok_deesc
                    cst.t_dd = _dd_hl(t_hi, t_lo); cst.h = Float64(st.h_arb)
                    copyto!(cst.x0_dd, cand_dd); copyto!(cst.x0_f64, cand_f64)
                    copyto!(ws.r_core, cand_rc); copyto!(ws.r_uniq, cand_ru); copyto!(ws.r_vec, cand_rv)
                    cst.tier = :dddisk; cst.arb_st = nothing; cst.cooldown = 8
                end
            end
        end
        return :ok
    elseif status === :grow_r
        cst.total_rejections += 1; cst.consec_rejects += 1
        if cst.consec_rejects == 1 && _fallback_refine_arb!(ws, cw, seg, st)
        elseif cst.consec_rejects > 8
            Arblib.mul_2exp!(st.h_arb, st.h_arb, -1)
            if _arb_h_below_floor(st.h_arb, st.prec)
                st.prec * 2 <= max_precision || return :singular
                _arb_state_setprec!(st, st.prec * 2)
                st.prec > cst.max_bits && (cst.max_bits = st.prec)
                _fallback_refine_arb!(ws, cw, seg, st); cst.consec_rejects = 0
            end
        else
            jump = ρ_acc > 1.0e-300 ? clamp(0.16 / ρ_acc, 4.0, 1.0e8) : 1.0e8
            j_arb = Arblib.Arb(prec = st.prec); Arblib.set!(j_arb, jump)
            for i in 1:n
                Arblib.mul!(st.r_tube[i], st.r_tube[i], j_arb); Arblib.get_mid!(st.r_tube[i], st.r_tube[i])
            end
        end
        return :ok
    elseif status === :shrink_h
        cst.total_rejections += 1; cst.consec_rejects += 1
        Arblib.mul_2exp!(st.h_arb, st.h_arb, cst.consec_rejects > 4 ? -2 : -1)
        if _arb_h_below_floor(st.h_arb, st.prec) || cst.consec_rejects > 40
            if st.prec * 2 <= max_precision
                _arb_state_setprec!(st, st.prec * 2)
                st.prec > cst.max_bits && (cst.max_bits = st.prec)
                _ct_retighten_arb_at!(ws, cst, seg, cw, cst.t_dd, cst.h, st.prec, st.prec)
                cst.consec_rejects = 0
            else
                h_min_a = Arblib.Arb(prec = st.prec); Arblib.set!(h_min_a, min_step)
                return (_arb_h_below_floor(st.h_arb, st.prec) || Bool(Arblib.lt(st.h_arb, h_min_a))) ?
                    :singular : :precision_exhausted
            end
        end
        return :ok
    elseif status === :adjust_r
        cst.total_rejections += 1; cst.consec_rejects += 1
        if cst.consec_rejects == 1 && _fallback_refine_arb!(ws, cw, seg, st)
        elseif cst.consec_rejects > 12
            st.prec * 2 <= max_precision || return :precision_exhausted
            _arb_state_setprec!(st, st.prec * 2)
            st.prec > cst.max_bits && (cst.max_bits = st.prec)
            _fallback_refine_arb!(ws, cw, seg, st); cst.consec_rejects = 0
        else
            for i in 1:n
                if ρ_acc >= 0.65
                    Arblib.mul_2exp!(st.r_tube[i], st.r_tube[i], -2)
                else
                    j_arb = Arblib.Arb(prec = st.prec)
                    Arblib.set!(j_arb, ρ_acc > 1.0e-300 ? clamp(0.16 / ρ_acc, 4.0, 1.0e8) : 1.0e6)
                    Arblib.mul!(st.r_tube[i], st.r_tube[i], j_arb)
                end
                Arblib.get_mid!(st.r_tube[i], st.r_tube[i])
            end
        end
        return :ok
    else # :escalate
        cst.total_rejections += 1
        st.prec * 2 <= max_precision || return :singular
        _arb_state_setprec!(st, st.prec * 2)
        st.prec > cst.max_bits && (cst.max_bits = st.prec)
        _ct_retighten_arb_at!(ws, cst, seg, cw, cst.t_dd, cst.h, st.prec, st.prec)
        cst.consec_rejects = 0
        return :ok
    end
end

@noinline function _ct_try_step_dd_tier!(
        ws::CertifiedTrackerWorkspace, cst::_CertifiedTrackState,
        cw::_ChartWorkspace, seg::_ExactSegment, h_try::Float64, preconditioner::Symbol
    )::Tuple{Symbol, Float64, Float64, Float64, Float64}
    return cst.tier === :mixed_dd ?
        _try_step_mixed_dd!(ws, cw, seg, cst.x0_f64, cst.x0_dd, cst.t_dd, h_try, preconditioner) :
        _try_step_dddisk!(ws, cw, seg, cst.x0_dd, cst.t_dd, h_try)
end

@noinline function _ct_save_tube_segment!(
        ws::CertifiedTrackerWorkspace, cst::_CertifiedTrackState,
        seg_idx::Int, t_old::Float64x2, t_next::Float64x2, h_used::Float64, α_acc::Float64
    )
    n = ws.n
    tm_save = if cst.tier === :cdisk || cst.tier === :mixed_dd
        copy(ws.X_pt_cd)
    else
        dd = _ensure_dd_work!(ws)
        TaylorModel3{CDisk}[
            TaylorModel3{CDisk}(
                CDisk(dd.X_pt[i].c0), CDisk(dd.X_pt[i].c1),
                CDisk(dd.X_pt[i].c2), CDisk(dd.X_pt[i].c3), CDisk(dd.X_pt[i].c4)
            )
                for i in 1:n
        ]
    end
    tubes = cst.tubes::Vector{Vector{CertifiedTubeSegment}}
    push!(
        tubes[seg_idx], CertifiedTubeSegment(
            t_old, t_next, h_used, α_acc, cst.cur_chart, tm_save, nothing,
            copy(ws.r_vec), nothing, nothing, nothing, nothing
        )
    )
    return nothing
end

@noinline function _ct_pullback_projective_endpoint!(
        ws::CertifiedTrackerWorkspace, end_box::CertifiedBox,
        p_end_ex, max_precision::Int
    )::CertifiedBox
    n = ws.n
    if end_box.center_arb === nothing
        de0 = _map_chart_disks(CDisk[CDisk(end_box.center[i], end_box.radius[i]) for i in 1:n], end_box.chart, 0)
        if all(d -> isfinite(d) && disk_mag(d) < 1.0e12, de0)
            ok_a, box0, _, _ = _certify_point_box!(ws, 0, ComplexF64[d.m for d in de0], p_end_ex; max_precision)
            ok_a && enclosure_in_uniqueness(end_box, box0) && return box0
        end
    else
        ea, _ = _box_as_arb(end_box, precision(end_box.center_arb[1]))
        ea0 = _map_chart_arb(ea, end_box.chart, 0)
        if all(z -> Bool(Arblib.isfinite(z)), ea0)
            ok_a, box0, _, _ = _certify_point_box!(
                ws, 0, ea0, p_end_ex;
                max_precision, start_precision = precision(end_box.center_arb[1])
            )
            ok_a && enclosure_in_uniqueness(end_box, box0) && return box0
        end
    end
    return end_box
end

Base.@nospecializeinfer @noinline function _track_certified_path_impl!(
        ws::CertifiedTrackerWorkspace,
        @nospecialize(x_start::AbstractVector),
        segments::Vector{_ExactSegment},
        preconditioner::Symbol,
        max_steps::Int,
        max_precision::Int,
        min_step::Float64,
        initial_step::Float64,
        save_tubes::Bool,
        @nospecialize(start_box_pre::Union{Nothing, CertifiedBox}),
        @nospecialize(cancel::Union{Nothing, Threads.Atomic{Bool}}),
        report_steps::Bool = false,
    )::CertifiedPathResult
    prob = ws.prob; n = ws.n; nseg = length(segments)
    nseg >= 1 || throw(ArgumentError("at least one path segment is required"))

    if !prob.rows_proven && isempty(prob.row_relations)
        dummy = CertifiedBox(zeros(ComplexF64, n), fill(Inf, n), zeros(Float64, n), 0)
        return CertifiedPathResult(false, :start_uncertified, dummy, dummy, 0, 0, :cdisk, 53, 0, nothing)
    end

    # 1. Certify start box at segment 1 start parameter (or reuse pre-certified base box)
    start_box::CertifiedBox = if start_box_pre !== nothing
        if !prob.rows_proven && !_proves_path_rows(prob, start_box_pre)
            return CertifiedPathResult(false, :start_uncertified, start_box_pre, start_box_pre, 0, 0, :arb, max_precision, 0, nothing)
        end
        start_box_pre
    else
        ok0, b0, _, _ = _certify_point_box!(ws, 0, x_start, segments[1].p0_exact; max_precision)
        ok0 || return CertifiedPathResult(false, :start_uncertified, b0, b0, 0, 0, :arb, max_precision, 0, nothing)
        if prob.is_overdetermined &&
                Base.inferencebarrier(_verify_overdetermined_box!)(ws, b0, segments[1].p0_exact) === :excess
            return CertifiedPathResult(false, :excess_solution, b0, b0, 0, 0, :cdisk, 53, 0, nothing)
        end
        if !prob.rows_proven && !_proves_path_rows(prob, b0)
            return CertifiedPathResult(false, :start_uncertified, b0, b0, 0, 0, :arb, max_precision, 0, nothing)
        end
        b0
    end

    x0_f64 = copy(start_box.center)
    x0_dd = ComplexDF64[ComplexDF64(z) for z in x0_f64]
    @inbounds for i in 1:n
        ws.r_core[i] = start_box.radius[i]
        ws.r_uniq[i] = start_box.uniqueness_radius[i]
        ws.r_vec[i] = clamp(
            max(8.0 * start_box.radius[i], 0.5 * start_box.uniqueness_radius[i]),
            1.0e-13 * max(1.0, abs(x0_f64[i])), 1.0e-2 * max(1.0, abs(x0_f64[i]))
        )
    end
    tubes = save_tubes ? [CertifiedTubeSegment[] for _ in 1:nseg] : nothing
    cst = _CertifiedTrackState(
        start_box.chart, :cdisk, :cdisk, 53, nothing, x0_f64, x0_dd,
        0, 0, 0, 0, 0.16, true, 0, Float64x2(0.0), initial_step, tubes, zeros(Float64, n)
    )

    if start_box.center_arb !== nothing &&
            (
            !all(isfinite, start_box.center) || !all(isfinite, start_box.radius) ||
                any(i -> start_box.uniqueness_radius[i] <= start_box.radius[i], 1:n) ||
                any(i -> start_box.uniqueness_radius[i] < 1.0e-14 * max(1.0, abs(start_box.center[i])), 1:n)
        )
        Base.inferencebarrier(_ct_init_arb_start!)(ws, cst, start_box, segments[1], initial_step)
    else
        _fallback_refine_cd!(ws, ws.chart_ws[cst.cur_chart + 1], segments[1], cst.x0_f64, Float64x2(0.0))
        @inbounds for i in 1:n
            cst.x0_dd[i] = ComplexDF64(cst.x0_f64[i])
        end
    end

    # 2. Loop over piecewise-linear parameter segments
    for seg_idx in 1:nseg
        seg = segments[seg_idx]
        cst.t_dd = Float64x2(0.0); cst.h = initial_step
        if cst.tier === :arb && cst.arb_st !== nothing
            Base.inferencebarrier(_ct_arb_reset_seg!)(cst.arb_st::_ArbTrackState, initial_step)
        end
        cst.consec_rejects = 0

        while true
            if report_steps
                position = cst.tier === :arb ? Float64((cst.arb_st::_ArbTrackState).t_arb) : Float64(cst.t_dd)
                Progress.emit(
                    :step; leg = seg_idx, legs = nseg, position,
                    steps = cst.total_steps, rejections = cst.total_rejections
                )
            end
            cancel !== nothing && cancel[] && return _ct_fail(ws, cst, start_box, :cancelled)
            if cst.total_steps >= max_steps || cst.total_rejections >= max(1000, 4 * max_steps)
                return _ct_fail(ws, cst, start_box, cst.total_steps >= max_steps ? :step_limit : :singular)
            end
            if cst.tier === :arb
                _ct_arb_seg_done(cst.arb_st::_ArbTrackState) && break
            else
                cst.t_dd >= Float64x2(1.0) && break
            end

            if prob.projective
                _ct_maybe_projective_switch!(ws, cst, seg, cst.t_dd, cst.h, max_precision)
            end
            cw = ws.chart_ws[cst.cur_chart + 1]

            if cst.tier === :arb
                arb_code = _ct_step_arb_branch!(
                    ws, cst, cw, seg, seg_idx, save_tubes, max_precision, min_step
                )
                arb_code === :ok || return _ct_fail(ws, cst, start_box, arb_code)
                continue
            end

            # --- Disk tiers: :cdisk, :mixed_dd, :dddisk ---
            rem_dd = DDDisk(1.0) - DDDisk(cst.t_dd)
            h_rem = up(up(rem_dd.rh + rem_dd.rl) + rem_dd.r)
            if cst.tier === :cdisk
                status, α_acc, h_used, κ_acc, ρ_acc, inner_rej, aiming_end = _try_step_cd_fast!(
                    ws, cw, seg, cst.x0_f64, cst.t_dd, cst.h, h_rem, cst.d0_prev, preconditioner, !cst.cd_just_refined
                )
            else
                aiming_end = cst.h >= h_rem
                h_try = aiming_end ? h_rem : cst.h
                status, α_acc, h_used, κ_acc, ρ_acc = _ct_try_step_dd_tier!(
                    ws, cst, cw, seg, h_try, preconditioner
                )
                inner_rej = 0
            end
            cst.total_rejections += inner_rej

            if status === :accepted
                t_old = cst.t_dd
                t_sum_dd = DDDisk(t_old) + DDDisk(α_acc) * DDDisk(h_used)
                δ_lb = up(2.0 * t_sum_dd.r + 4.0 * 0x1p-105 * max(abs(t_sum_dd.rh), 1.0) + floatmin(Float64))
                t_lb = _dd_hl(t_sum_dd.rh, t_sum_dd.rl) - Float64x2(δ_lb)
                t_next = ((aiming_end && h_used == h_rem && α_acc == 1.0) || t_lb >= Float64x2(1.0)) ? Float64x2(1.0) : t_lb
                if !(t_next > t_old)
                    Base.inferencebarrier(_ct_escalate_disk_tier!)(ws, cst, seg, cst.t_dd, cst.h, max_precision, true)
                    continue
                end
                α_dd_ball = (DDDisk(t_next) - DDDisk(t_old)) / DDDisk(h_used)
                if !_endpoint_krawczyk_shift_disk!(ws, cst.tier, α_dd_ball, n)
                    cst.total_rejections += 1; cst.consec_rejects += 1; cst.h = 0.35 * h_used
                    if cst.h < 1.0e-7 || cst.consec_rejects > 6
                        Base.inferencebarrier(_ct_escalate_disk_tier!)(ws, cst, seg, cst.t_dd, cst.h, max_precision, true)
                    end
                    continue
                end
                if save_tubes
                    Base.inferencebarrier(_ct_save_tube_segment!)(ws, cst, seg_idx, t_old, t_next, h_used, α_acc)
                end

                cst.t_dd = t_next
                copyto!(cst.x0_f64, ws.x_tmp_f64)
                if cst.tier !== :cdisk
                    copyto!(cst.x0_dd, _ensure_dd_work!(ws).x_tmp)
                end
                copyto!(ws.r_core, ws.r_core_next); copyto!(ws.r_uniq, ws.r_uniq_next)
                cst.total_steps += 1; cst.consec_rejects = 0

                if cst.tier === :cdisk
                    cst.h = α_acc * h_used; cst.d0_prev = max(ρ_acc, 1.0e-10); cst.cd_just_refined = false
                else
                    cst.h = α_acc == 1.0 ? h_used * clamp((0.55 / max(κ_acc, 0.05))^0.25, 1.0, 1.5) : 0.9 * α_acc * h_used
                    max_ρ0_dd = 0.0
                    @inbounds for i in 1:n
                        ρi = ws.q0_vec[i] / ws.r_vec[i]
                        ρi > max_ρ0_dd && (max_ρ0_dd = ρi)
                    end
                    scale_dd = clamp(0.16 / max(max_ρ0_dd, 1.0e-10), 0.25, 4.0)
                    @inbounds for i in 1:n
                        fl_i = max(20.0 * ws.y0_vec[i], 1.0e-28 * max(abs(cst.x0_f64[i]), 1.0e-15))
                        ws.r_vec[i] = max(ws.r_vec[i] * scale_dd, fl_i)
                    end
                end

                if cst.cooldown > 0
                    cst.cooldown -= 1
                elseif cst.tier !== :cdisk && α_acc == 1.0 && κ_acc < 0.25 && cst.h > 1.0e-3
                    if cst.tier === :dddisk && all(i -> ws.r_vec[i] > 1.0e-11 * max(1.0, abs(cst.x0_f64[i])), 1:n)
                        cst.tier = :mixed_dd; cst.cooldown = 8
                    elseif cst.tier === :mixed_dd && all(i -> ws.r_vec[i] > 1.0e-9 * max(1.0, abs(cst.x0_f64[i])), 1:n)
                        ok_down = true
                        @inbounds for i in 1:n
                            err_f = abs_up(ComplexF64(real(cst.x0_dd[i])._limbs[2], imag(cst.x0_dd[i])._limbs[2]))
                            up(ws.r_core[i] + err_f) * 8.0 < down(ws.r_uniq[i] - err_f) || (ok_down = false; break)
                        end
                        if ok_down
                            @inbounds for i in 1:n
                                err_f = abs_up(ComplexF64(real(cst.x0_dd[i])._limbs[2], imag(cst.x0_dd[i])._limbs[2]))
                                ws.r_core[i] = up(ws.r_core[i] + err_f)
                                ws.r_uniq[i] = down(ws.r_uniq[i] - err_f)
                                ws.r_vec[i] = max(ws.r_vec[i], 8.0 * ws.r_core[i])
                            end
                            cst.tier = :cdisk; cst.d0_prev = 0.16; cst.cd_just_refined = true; cst.cooldown = 8
                        end
                    end
                end
            elseif status === :shrink_h
                cst.total_rejections += 1; cst.consec_rejects += 1; cst.h = 0.35 * h_used
                if cst.h < 1.0e-7 || cst.consec_rejects > 15
                    Base.inferencebarrier(_ct_escalate_disk_tier!)(
                        ws, cst, seg, cst.t_dd, cst.h, max_precision,
                        cst.h < 1.0e-11 || cst.consec_rejects > 25
                    )
                end
            elseif status === :adjust_r
                cst.total_rejections += 1; cst.consec_rejects += 1
                if cst.tier === :cdisk && cst.consec_rejects == 1 && _fallback_refine_cd!(ws, cw, seg, cst.x0_f64, cst.t_dd)
                    cst.d0_prev = 0.16; cst.cd_just_refined = true
                elseif cst.consec_rejects > 6 || cst.tier === :cdisk
                    Base.inferencebarrier(_ct_escalate_disk_tier!)(ws, cst, seg, cst.t_dd, cst.h, max_precision, true)
                else
                    @inbounds for i in 1:n
                        ρ0_i = ws.q0_vec[i] / ws.r_vec[i]; yr_i = ws.y0_vec[i] / ws.r_vec[i]
                        ws.r_vec[i] = ρ0_i >= 0.5 ? ws.r_vec[i] * clamp(0.16 / ρ0_i, 0.1, 0.5) :
                            yr_i >= 0.5 ? max(ws.r_vec[i] * 4.0, 8.0 * ws.y0_vec[i]) :
                            max(4.0 * ws.r_core[i], 0.5 * ws.r_uniq[i])
                    end
                end
            else # :escalate
                cst.total_rejections += 1
                Base.inferencebarrier(_ct_escalate_disk_tier!)(ws, cst, seg, cst.t_dd, cst.h, max_precision, true)
            end
        end
    end

    # 3. Final certified endpoint box, optional affine pullback, and overdetermined check
    end_box::CertifiedBox = _ct_current_state_box(ws, cst)
    p_end_ex = segments[end].p1_exact
    let x_end_guess = end_box.center_arb === nothing ? end_box.center : end_box.center_arb,
            p_hint = end_box.center_arb === nothing ? 128 : precision(end_box.center_arb[1])
        ok_p, tight_b, _, _ = _certify_point_box!(
            ws, end_box.chart, x_end_guess, p_end_ex;
            max_precision, start_precision = p_hint
        )
        if ok_p && (enclosure_in_uniqueness(tight_b, end_box) || enclosure_in_uniqueness(end_box, tight_b))
            end_box = tight_b
        end
    end
    if prob.projective && end_box.chart != 0
        end_box = Base.inferencebarrier(_ct_pullback_projective_endpoint!)(ws, end_box, p_end_ex, max_precision)::CertifiedBox
    end
    if prob.is_overdetermined &&
            Base.inferencebarrier(_verify_overdetermined_box!)(ws, end_box, p_end_ex) === :excess
        return CertifiedPathResult(
            false, :excess_solution, start_box, end_box,
            cst.total_steps, cst.total_rejections, cst.max_tier, cst.max_bits,
            cst.chart_switches, cst.tubes
        )
    end
    return CertifiedPathResult(
        true, :certified, start_box, end_box,
        cst.total_steps, cst.total_rejections, cst.max_tier, cst.max_bits,
        cst.chart_switches, cst.tubes
    )
end
