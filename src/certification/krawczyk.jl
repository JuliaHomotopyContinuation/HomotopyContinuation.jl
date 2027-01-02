export certify, SolutionCertificate, CertificationResult, is_certified, certificates,
    ncertified, nreal_certified, ndistinct_certified, ndistinct_real_certified,
    duplicate_groups, distinctness_proven

# Certification of endpoints with the Krawczyk operator and ε-inflation (Breiding, Rose,
# Timme 2023). For an approximate zero x̃ of a square
# system F, a nonsingular matrix C ≈ J(x̃)⁻¹ and a polydisk X ∋ x̃,
#
#     K(x̃, X) = x̃ - C F(x̃) + (I - C J(X)) (X - x̃).
#
# If K(x̃, X) ⊂ int X and ‖E⁻¹ (I - C J(X)) E‖ < 1, F has exactly one zero in X, and it lies
# in K(x̃, X). Each endpoint is tried first in Float64 disk arithmetic (`CDisk`, cheap), then
# with the residual F(x̃) in double-double disks (`DDDisk`), then, for `level = :full`, in
# Arb at 128, 192, …, `max_precision` bits.

const KRAWCZYK_NORM_BOUND = 0.7071 # < 1/√2
const BALL_INFLATION = 4.0
const CERTIFY_MAX_PRECISION = 256

const _CertArbMat = WASM_BUILD ? Nothing : Union{Nothing, Arblib.AcbMatrix}

"""
    SolutionCertificate

Result of [`certify`](@ref) for a single solution. Contains the given solution and, if the certification was successful, two vectors of complex intervals in which
the true solution is contained. Use [`certified_solution_interval`](@ref) and [`certified_solution_interval_after_krawczyk`](@ref) to obtain them. See also [`is_certified`](@ref),
[`is_real`](@ref) and [`is_complex`](@ref).

## Fields

* `certified`: Whether the certification was successful.
* `real`: Whether the true solution is certified to be real.
* `precision`: The precision (in bits) that was used. It is 53 if `Float64` was sufficient.
* `solution`: The midpoint of `enclosure` as a `Vector{ComplexF64}`.
* `enclosure` and `uniqueness`: Disks in the complex plane for every coordinate. There is exactly one solution in the product of the disks in `uniqueness`, and it is contained in
  the product of the disks in `enclosure`.
* `arb_enclosure` and `arb_uniqueness`: The corresponding intervals, if arbitrary precision was necessary, and `nothing` otherwise. In this case, they have to be used
  instead of `enclosure` and `uniqueness`.
"""
struct SolutionCertificate
    index::Int
    certified::Bool
    real::Bool
    precision::Int
    solution::Vector{ComplexF64}
    enclosure::Vector{CDisk}
    uniqueness::Vector{CDisk}
    arb_enclosure::_CertArbMat
    arb_uniqueness::_CertArbMat
    candidate::Vector{ComplexF64}
end
SolutionCertificate(index, certified, real, precision, solution, enclosure, uniqueness, arb_enc, arb_uniq) =
    SolutionCertificate(
    index, certified, real, precision, solution, enclosure, uniqueness,
    arb_enc, arb_uniq, solution
)
_with_candidate(c::SolutionCertificate, x) = SolutionCertificate(
    c.index, c.certified, c.real,
    c.precision, c.solution, c.enclosure, c.uniqueness, c.arb_enclosure, c.arb_uniqueness,
    Vector{ComplexF64}(x)
)
SolutionCertificate(index, certified, real, precision, solution, enclosure, uniqueness) =
    SolutionCertificate(index, certified, real, precision, solution, enclosure, uniqueness, nothing, nothing)
SolutionCertificate(index, x) = SolutionCertificate(index, false, false, 0, Vector{ComplexF64}(x), CDisk[], CDisk[], nothing, nothing)
"""
    is_certified(c::SolutionCertificate)

Returns `true` if `c` is a certificate that `certified_solution_interval(c)` contains a unique zero.
"""
is_certified(c::SolutionCertificate) = c.certified
is_real(c::SolutionCertificate) = c.real

"""
    CertificationResult

The result of [`certify`](@ref) for multiple solutions.
Contains a vector of [`SolutionCertificate`](@ref)s as well as a list of certificates
which correspond to the same true solution.

## Fields

* `certificates`: The certificates in the order of the given solutions.
* `classes`: Two certificates with the same entry in `classes` correspond to the same true solution. The entry is 0 if a solution could not be certified.
* `undecided`: The pairs of certificates for which it could not be decided whether they correspond to the same true solution. See [`distinctness_proven`](@ref).
"""
struct CertificationResult
    certificates::Vector{SolutionCertificate}
    classes::Vector{Int}
    undecided::Vector{Tuple{Int, Int}}
    program::Union{Nothing, ModelKit.InstructionSequence}
end
CertificationResult(cs, classes, undecided) = CertificationResult(cs, classes, undecided, nothing)

export show_straight_line_program
"""
    show_straight_line_program(C)
    show_straight_line_program(io::IO, C)

Print a representation of the used straight line program. This throws an error if `C` does not contain a straight line program.
"""
show_straight_line_program(C::CertificationResult) = show_straight_line_program(stdout, C)
function show_straight_line_program(io::IO, C::CertificationResult)
    seq = C.program
    isnothing(seq) && throw(ArgumentError("no common evaluation program was stored"))
    println(io, seq)
    for (i, c) in zip(seq.constants_range, seq.constants)
        println(io, "t[", i, "] = ", c)
    end
    for (name, slots) in (("x", seq.variables_range), ("p", seq.parameters_range))
        for (i, slot) in enumerate(slots)
            println(io, "t[", slot, "] = ", name, "[", i, "]")
        end
    end
    for instr in seq
        println(io, instr)
    end
    for (i, slot) in seq.u_assignments
        println(io, "u[", i, "] = t[", slot, "]")
    end
    return
end

"""
    certificates(C)

Obtain the stored [`SolutionCertificate`](@ref)s. There is one for each given solution.
"""
certificates(R::CertificationResult) = R.certificates
"""
    ncertified(C)

Returns the number of certified solutions. Some of them can be equal, see
[`ndistinct_certified`](@ref).
"""
ncertified(R::CertificationResult) = count(is_certified, R.certificates)
"""
    nreal_certified(C)

Returns the number of certified real solutions.
"""
nreal_certified(R::CertificationResult) = count(is_real, R.certificates)
"""
    ndistinct_certified(C)

Returns the number of distinct certified solutions. Pairs of solutions for which this could not be
decided are counted as distinct, see [`distinctness_proven`](@ref).
"""
ndistinct_certified(R::CertificationResult) = length(unique(filter(!iszero, R.classes)))
"""
    ndistinct_real_certified(C)

Returns the number of distinct certified real solutions.
"""
ndistinct_real_certified(R::CertificationResult) =
    length(unique(R.classes[i] for i in eachindex(R.classes) if is_real(R.certificates[i])))
"""
    duplicate_groups(C)

Returns the groups of indices of those given solutions that are certified to be the same solution.
Groups with only one element are left out.
"""
function duplicate_groups(R::CertificationResult)
    g = Dict{Int, Vector{Int}}()
    for (i, c) in enumerate(R.classes)
        c == 0 || push!(get!(g, c, Int[]), i)
    end
    return sort!([v for v in values(g) if length(v) > 1])
end
"""
    distinctness_proven(C)

Returns `true` if for every pair of certified solutions it is proven that they are distinct or that they are equal.
"""
distinctness_proven(R::CertificationResult) = isempty(R.undecided)

function Base.show(io::IO, R::CertificationResult)
    n = ndistinct_certified(R)
    label = distinctness_proven(R) ? "$n distinct" : "at most $n distinct, unresolved pairs"
    return print(io, "CertificationResult(", ncertified(R), " certified, ", label, ")")
end

function _reality_counts(n, real, nonreal)
    unknown = n - real - nonreal
    suffix = unknown > 0 ? ", $unknown undecided" : ""
    return "($real real, $nonreal proven nonreal$suffix)"
end

Base.show(io::IO, ::MIME"text/plain", R::CertificationResult) = Printing.block(io) do io
    Printing.header(io, "CertificationResult")
    n = length(R.certificates)
    println(io, "• $n solution $(Printing.plural("candidate", n)) given")
    c = ncertified(R)
    println(
        io, "• $c certified solution $(Printing.plural("interval", c)) ",
        _reality_counts(c, nreal_certified(R), ncomplex_certified(R))
    )
    d = ndistinct_certified(R)
    if distinctness_proven(R)
        println(
            io, "• $d distinct certified solution $(Printing.plural("interval", d)) ",
            _reality_counts(d, ndistinct_real_certified(R), ndistinct_complex_certified(R))
        )
    else
        nund = length(R.undecided)
        Printing.warnln(
            io, "• at most $d distinct certified solutions, " *
                "$nund undecided $(Printing.plural("pair", nund)) (see distinctness_proven)"
        )
    end
end

function Base.show(io::IO, c::SolutionCertificate)
    return print(
        io, "SolutionCertificate(", c.index, ", ", c.certified ? "certified" : "not certified",
        c.certified ? (c.real ? ", real" : is_complex(c) ? ", nonreal" : ", reality undecided") : "", ", ", Printing.point_string(c.solution), ")"
    )
end

_interval_string(d::CDisk) = string(d.m, " ± ", d.r)

function _print_candidate(io, c)
    println(io, "solution_candidate = [")
    for z in c.candidate
        println(io, "  ", z, ",")
    end
    return println(io, "]")
end

function _print_certificate_intervals(io, c)
    for (name, arb, disks) in (
            (:certified_solution_interval, c.arb_uniqueness, c.uniqueness),
            (:certified_solution_interval_after_krawczyk, c.arb_enclosure, c.enclosure),
        )
        println(io, name, " = [")
        if isnothing(arb)
            for d in disks
                println(io, "  ", _interval_string(d), ",")
            end
        else
            for i in 1:length(arb)
                println(io, "  ", string(arb[i]), ",")
            end
        end
        println(io, "]")
    end
    return
end

# Keep the format of the report independent of the interactive display.
_write_certificate(io, c::SolutionCertificate) = Printing.block(io) do io
    println(io, "SolutionCertificate:")
    _print_candidate(io, c)
    println(io, "is_certified = ", c.certified)
    if c.certified
        _print_certificate_intervals(io, c)
        println(io, "precision = ", c.precision)
        println(io, "is_real = ", c.real ? "true" : is_complex(c) ? "false" : "undecided")
    end
    println(io, "index = ", c.index)
end

function _certificate_radius(arb, disks)
    isnothing(arb) && return maximum(d -> d.r, disks; init = 0.0)
    # Use the actual Arb intervals. The comparison disks can lose precision.
    r = Arblib.Mag()
    for z in arb
        Arblib.max!(r, r, Arblib.radref(Arblib.realref(z)))
        Arblib.max!(r, r, Arblib.radref(Arblib.imagref(z)))
    end
    return r
end

Base.show(io::IO, ::MIME"text/plain", c::SolutionCertificate) = Printing.block(io) do io
    verdict = !c.certified ? "Not certified" : c.real ? "Certified real root" :
        is_complex(c) ? "Certified nonreal root" : "Certified root (reality undecided)"
    Printing.header(io, "Certificate $(c.index)   ·   $verdict")
    n = length(c.candidate)
    print(io, n, " ", Printing.plural("coordinate", n))
    if c.certified
        println(io, "   ·   ", c.precision, " bits of precision")
        radius = isnothing(c.arb_uniqueness) ? "radius" : "component radius"
        println(
            io, "Largest $radius before the Krawczyk step   ",
            _certificate_radius(c.arb_uniqueness, c.uniqueness)
        )
        println(
            io, "Largest $radius after the Krawczyk step    ",
            _certificate_radius(c.arb_enclosure, c.enclosure)
        )
    else
        println(io)
    end
    println(io)
    if n > 3 && get(io, :limit, true)
        println(io, Printing.point_preview(io, c.candidate; prefix = "Candidate   "))
        println(io, "Full details for c")
        print(io, "  show(IOContext(stdout, :limit => false), \"text/plain\", c)")
    else
        _print_candidate(io, c)
        c.certified && _print_certificate_intervals(io, c)
    end
end

const _BRANCHED_OPS = (
    ModelKit.OP_SQRT, ModelKit.OP_LOG, ModelKit.OP_LOG1P, ModelKit.OP_CBRT,
    ModelKit.OP_ASIN, ModelKit.OP_ACOS, ModelKit.OP_ATAN, ModelKit.OP_ASINH,
    ModelKit.OP_ACOSH, ModelKit.OP_ATANH, ModelKit.OP_POW,
)

# Unified Arb buffers and interpreters at one precision (serves both square m == n and
# overdetermined m > n systems; overdetermined full-m buffers are `nothing` when m == n).
mutable struct ArbWork
    const prec::Int
    const has_branched::Bool
    const eval::ModelKit.Interpreter{AcbRefVector}
    const jac::ModelKit.Interpreter{AcbRefVector}
    const C::AcbRefMatrix
    const r₀::AcbRefMatrix # n × 1
    const Δx::AcbRefMatrix
    const x̃::AcbRefMatrix
    const x₀::AcbRefMatrix
    const x₁::AcbRefMatrix
    const δx::AcbRefMatrix
    const J::AcbRefMatrix
    const M::AcbRefMatrix
    const mag::Arblib.Mag
    const mag_row::Arblib.Mag
    const mag_prod::Arblib.Mag
    const arb_tmp::Arblib.Arb
    const arf_tmp::Arblib.Arf
    const x_buf::Union{Nothing, AcbRefVector}
    const r_full::Union{Nothing, AcbRefVector}
    const J_full::Union{Nothing, AcbRefMatrix}
end
@noinline function ArbWork(F::InterpretedSystem, prec::Int)
    m, n = size(F)
    ev = ModelKit.setprecision!(ModelKit.interpreter(AcbRefVector, F.eval_ComplexF64), prec)
    jac = ModelKit.setprecision!(ModelKit.interpreter(AcbRefVector, F.jac_ComplexF64), prec)
    has_branched = any(i -> i.op in _BRANCHED_OPS, ev.sequence.instructions)
    v() = AcbRefMatrix(n, 1; prec)
    x_buf = m > n ? AcbRefVector(n; prec) : nothing
    r_full = m > n ? AcbRefVector(m; prec) : nothing
    J_full = m > n ? AcbRefMatrix(m, n; prec) : nothing
    return ArbWork(
        prec, has_branched, ev, jac, AcbRefMatrix(n, n; prec), v(), v(), v(), v(), v(), v(),
        AcbRefMatrix(n, n; prec), AcbRefMatrix(n, n; prec),
        Arblib.Mag(), Arblib.Mag(), Arblib.Mag(), Arblib.Arb(; prec = 64), Arblib.Arf(; prec = 64),
        x_buf, r_full, J_full
    )
end

# Extra state allocated ONLY for overdetermined (m > n) CertifyCache instances.
# Square systems keep `overdet === nothing` (zero memory/runtime overhead).
const _CertArbDict = WASM_BUILD ? Nothing : Dict{Int, ArbWork}
const _CertFactorInterps = WASM_BUILD ? Nothing : Dict{Int32, ModelKit.Interpreter{AcbRefVector}}
const _CertJacBall = WASM_BUILD ? Union{Nothing, ModelKit.Interpreter{Vector{CDisk}}} : ModelKit.Interpreter{Vector{CDisk}}

mutable struct _OverdetCertState
    m::Int
    n::Int
    P_full::InterpretedSystem
    dd_qr::SplitDDQR
    lu_sub::SplitLU
    U_sub::Matrix{ComplexF64}
    rb_full::Vector{CDisk}
    Jb_full::Matrix{CDisk}
    xd_work::Vector{ComplexDF64}
    Jd_work::Matrix{ComplexDF64}
    ud_work::Vector{ComplexDF64}
    Δd_work::Vector{ComplexDF64}
    eval_dd_full::ModelKit.Interpreter{Vector{DDDisk}}
    xdd_full::Vector{DDDisk}
    rdd_full::Vector{DDDisk}
    arb_full::_CertArbDict
    factor_interps::_CertFactorInterps
    default_basis::Vector{Int}
    last_basis::Vector{Int}
    JT_buf::Matrix{ComplexF64}
    col_norms::Vector{Float64}
    piv::Vector{Int}
    row_scale::Vector{Float64}
    in_basis::BitVector
end

mutable struct _ConstRowCertWork
    const k::Int
    const m::Int
    const invB::Matrix{ComplexF64}
    const invBa::Matrix{Float64}
    const K::Matrix{ComplexF64}
    const Ka::Matrix{Float64}
    const k_col_l1::Vector{Float64}
    const invB_col_l1::Vector{Float64}
    const_valid::Bool
    const J_const_snap::Matrix{CDisk}
    const E1::Matrix{Float64}
    const E2::Matrix{Float64}
    const const_col_l1::Vector{Float64}
    const Sinv::Matrix{ComplexF64}
    const Sinva::Matrix{Float64}
    const J21::Matrix{ComplexF64}
    const J21a::Matrix{Float64}
    const J21_cur::Matrix{ComplexF64}
    const J21_cura::Matrix{Float64}
    const Smid::Matrix{ComplexF64}
    const Smida::Matrix{Float64}
    const Ms::Matrix{ComplexF64}
    const f1::Vector{CDisk}
    const f2::Vector{CDisk}
    const y1::Vector{CDisk}
    const y2::Vector{CDisk}
    const d2::Vector{CDisk}
    const d1::Vector{CDisk}
    const m_k::Vector{ComplexF64}
    const r_k::Vector{Float64}
    const m_m::Vector{ComplexF64}
    const r_m::Vector{Float64}
    const eps1::Vector{Float64}
    const eps2::Vector{Float64}
    const e_top::Vector{Float64}
    const k_eps2::Vector{Float64}
    const t_k::Vector{Float64}
    const v_m::Vector{Float64}
    const w_m::Vector{Float64}
    const r2::Vector{Float64}
    const r1::Vector{Float64}
    const s_row_w::Vector{Float64}
    const j21_row_w::Vector{Float64}
    const col_l1::Vector{Float64}
end

struct _BlockCertSlice
    m::Int
    l::Int
    d::Int
    other_cols::Vector{Int}
    Y::Matrix{ComplexF64}
    TR::Matrix{ComplexF64}
    T::Matrix{ComplexF64}
    Ta::Matrix{Float64}
    R::Matrix{ComplexF64}
    Ra::Matrix{Float64}
    W::Matrix{ComplexF64}
    Wa::Matrix{Float64}
    fb::Vector{CDisk}
    tb::Vector{CDisk}
    m_l::Vector{ComplexF64}
    r_l::Vector{Float64}
    m_d::Vector{ComplexF64}
    r_d::Vector{Float64}
    Jloc_m::Matrix{ComplexF64}
    Jloc_r::Matrix{Float64}
    Jloc_a::Matrix{Float64}
    Jglob_m::Matrix{ComplexF64}
    Jglob_r::Matrix{Float64}
    Jglob_a::Matrix{Float64}
    TR_Jloc::Matrix{ComplexF64}
    TR_Jloca::Matrix{Float64}
    TR_Jglob::Matrix{ComplexF64}
    TR_Jgloba::Matrix{Float64}
    eps_l::Vector{Float64}
    rad_in::Vector{Float64}
    e_loc::Vector{Float64}
end

mutable struct _BlockSchurCertWork
    const n::Int
    const g::Int
    const slices::Vector{_BlockCertSlice}
    const grow_other_cols::Vector{Int}
    const Sinv::Matrix{ComplexF64}
    const Sinva::Matrix{Float64}
    const Smid::Matrix{ComplexF64}
    const Smida::Matrix{Float64}
    const Ms::Matrix{ComplexF64}
    const sb::Vector{CDisk}
    const dg::Vector{CDisk}
    const m_g::Vector{ComplexF64}
    const r_g_buf::Vector{Float64}
    const eps_g::Vector{Float64}
    const v_g::Vector{Float64}
    const w_g::Vector{Float64}
    const r_g::Vector{Float64}
    const w_col_l1::Vector{Float64}
    const s_col_w::Vector{Float64}
    const col_l1::Vector{Float64}
end

struct _SchurCertWork
    tag::UInt8
    cr::Union{Nothing, _ConstRowCertWork}
    bs::Union{Nothing, _BlockSchurCertWork}
end

const _CERT_BATCH_W = 8

mutable struct _BatchCertState
    const n::Int
    const mode::UInt8
    const tapes8::ModelKit.Tapes{Vector{CDiskVec8}, CDiskVec8}
    const xb8::Vector{CDiskVec8}
    const rb8::Vector{CDiskVec8}
    const Jb8::Matrix{CDiskVec8}
    const p8::Vector{CDiskVec8}
    p8_valid::Bool
    const p_snap::Vector{ComplexF64}
    const xs::Vector{Vector{ComplexF64}}
    const Δbs::Vector{Vector{CDisk}}
    const εs::Vector{Vector{Float64}}
    const Cs::Vector{Matrix{ComplexF64}}
    const Cas::Vector{Matrix{Float64}}
    const Sinvs::Vector{Matrix{ComplexF64}}
    const Sinvas::Vector{Matrix{Float64}}
    const J21s::Vector{Matrix{ComplexF64}}
    const J21as::Vector{Matrix{Float64}}
    const bs_works::Vector{_BlockSchurCertWork}
    const lane_ok::Vector{Bool}
    const lane_certs::Vector{Union{Nothing, SolutionCertificate}}
    const lane_res::Vector{Float64}
    const lane_cond::Vector{Float64}
end

"""
    CertifyCache(F::InterpretedSystem)

Contains the necessary data structures for [`certify`](@ref). The system `F` can be square or overdetermined.
"""
mutable struct CertifyCache
    const F::InterpretedSystem
    # Newton refinement (Float64 Jacobian and LU/QR, double-double residual) and C = J⁻¹
    const u::Vector{ComplexF64}
    const U::Matrix{ComplexF64}
    const LU::SolverLU
    const inverse_block::Union{Nothing, LA.InverseBlock}
    const struct_inv::Union{Nothing, LA.StructInvWork}
    const schur_work::Union{Nothing, _SchurCertWork}
    const C::Matrix{ComplexF64}
    const Δ::Vector{ComplexF64}
    const e::Vector{ComplexF64}
    const xd::Vector{ComplexDF64}
    const pd::Vector{ComplexDF64}
    const ud::Vector{ComplexDF64}
    # Float64 disk Krawczyk
    const tapes_ball::ModelKit.Tapes{Vector{CDisk}, CDisk}
    const eval_ball::ModelKit.Interpreter{Vector{CDisk}}
    const jac_ball::_CertJacBall
    const xb::Vector{CDisk}
    const rb::Vector{CDisk}
    const Δb::Vector{CDisk}
    const x₁::Vector{CDisk}
    const J::Matrix{CDisk}
    # midpoint/radius split of J(X) and M = C J(X) - I, |C|, |mid J(X)|, |C| |mid J(X)|
    const Jm::Matrix{ComplexF64}
    const Jr::Matrix{Float64}
    const Ja::Matrix{Float64}
    const Ca::Matrix{Float64}
    const Mm::Matrix{ComplexF64}
    const Mr::Matrix{Float64}
    const S::Matrix{Float64}
    const ε::Vector{Float64}
    const row::Vector{Float64}
    const kv_v::Vector{Float64}
    const kv_w::Vector{Float64}
    # double-double disk residual
    const eval_dd::ModelKit.Interpreter{Vector{DDDisk}}
    const xdd::Vector{DDDisk}
    const rdd::Vector{DDDisk}
    const arb::_CertArbDict
    const overdet::Union{Nothing, _OverdetCertState}
    batch_cert::Union{Nothing, _BatchCertState}
    last_residual::Float64
    last_cond::Float64
    last_cert_schur::Bool
end

function CertifyCache(F::InterpretedSystem; lu = nothing)
    m, n = size(F)
    m >= n || throw(ArgumentError("underdetermined systems cannot be certified, got $m × $n"))
    np = length(ModelKit.parameters(F))
    P = certification_system(F)
    tapes_ball = ModelKit.build_tapes(P.cache, Vector{CDisk})
    eval_dd = ModelKit.interpreter(Vector{DDDisk}, P.eval_ComplexF64)
    xdd = zeros(DDDisk, n)
    rdd = zeros(DDDisk, m)
    arb = @static WASM_BUILD ? nothing : Dict{Int, ArbWork}()
    factor_interps = @static WASM_BUILD ? nothing : Dict{Int32, ModelKit.Interpreter{AcbRefVector}}()
    od = m == n ? nothing : _OverdetCertState(
            m, n, P, SplitDDQR(m, n), SplitLU(n), zeros(ComplexF64, n, n),
            zeros(CDisk, m), zeros(CDisk, m, n),
            zeros(ComplexDF64, n), zeros(ComplexDF64, m, n),
            zeros(ComplexDF64, m), zeros(ComplexDF64, n),
            eval_dd, xdd, rdd, arb,
            factor_interps,
            Int[], Int[],
            zeros(ComplexF64, n, m), zeros(Float64, m), collect(1:m),
            ones(Float64, m), falses(m),
        )
    lu_sol = isnothing(lu) ? (m == n ? solver_lu(F, n) : solver_lu(F, m, n)) : SolverLU(lu)
    block = m > n || lu_sol.tag == LU_SPLIT ? LA.inverse_block(n) : nothing
    is_struct_schur = m == n && (
        lu_sol.tag == LU_CONST_ROW || lu_sol.tag == LU_BLOCK_SCHUR || lu_sol.tag == LA.LU_TRI_SCHUR
    )
    sinv = is_struct_schur ?
        (@cold LA.structured_inv_work(lu_sol)::Union{Nothing, LA.StructInvWork}) : nothing
    swork = sinv !== nothing ?
        (@cold _make_schur_cert_work(lu_sol)::Union{Nothing, _SchurCertWork}) : nothing
    return CertifyCache(
        F, zeros(ComplexF64, m), zeros(ComplexF64, m, n), lu_sol, block, sinv, swork,
        zeros(ComplexF64, n, n), zeros(ComplexF64, n), zeros(ComplexF64, n),
        zeros(ComplexDF64, n), zeros(ComplexDF64, np), zeros(ComplexDF64, m),
        tapes_ball, tapes_ball.eval, tapes_ball.jac,
        zeros(CDisk, n), zeros(CDisk, n), zeros(CDisk, n), zeros(CDisk, n),
        zeros(CDisk, n, n), zeros(ComplexF64, n, n), zeros(n, n), zeros(n, n), zeros(n, n),
        zeros(ComplexF64, n, n), zeros(n, n), zeros(n, n), zeros(n), zeros(n), zeros(n), zeros(n),
        eval_dd, xdd, rdd, arb, od, nothing, NaN, NaN, false
    )
end

function _certify_inverse_into!(dst::Matrix{ComplexF64}, c::CertifyCache, lu::Union{SplitLU, SolverLU})
    if lu isa SolverLU && c.struct_inv !== nothing && LinearAlgebra.issuccess(lu)
        return @cold LA.structured_inverse!(dst, lu, c.struct_inv, c.e, c.Δ)::Matrix{ComplexF64}
    end
    split = lu isa SolverLU ? lu.split : lu
    if c.inverse_block !== nothing && split !== nothing && LinearAlgebra.issuccess(split)
        return LA.inverse_columns!(dst, split, c.inverse_block)
    end
    return inv_matrix!(dst, lu, c.e, c.Δ)
end
_certify_inverse!(c::CertifyCache, lu::Union{SplitLU, SolverLU}) =
    _certify_inverse_into!(c.C, c, lu)

certify_cache(F::InterpretedSystem) =
    get!(() -> CertifyCache(F), F.cache.other, CertifyCache)::CertifyCache
certify_cache(F) = nothing
arb_work(c::CertifyCache, prec) = get!(() -> ArbWork(certification_system(c.F), prec), c.arb, prec)

# Convert a vector of `CDisk`s into an outer-enclosing `AcbRefVector` rectangle (since
# `{|z - m| ≤ r} ⊆ {|Re(z - m)| ≤ r, |Im(z - m)| ≤ r}`).
@noinline function _cball_to_acb!(dst::Arblib.AcbRefVector, bs::AbstractVector{CDisk}, mag::Arblib.Mag)
    @inbounds for i in eachindex(bs)
        b = bs[i]
        dst[i] = b.m
        mag[] = b.r
        Arblib.add_error!(dst[i], mag)
    end
    return dst
end

# The uniqueness box proves a root is real by also containing its conjugate.
# This requires F(conj(x)) = conj(F(x)), not just a real value at a test point.
function is_real_system(F::InterpretedSystem, p)
    seq = F.eval_ComplexF64.sequence
    return (isnothing(p) || all(isreal, p)) && all(isreal, seq.constants) &&
        all(i -> i.op in REAL_SYMMETRIC_OPS, seq.instructions)
end
is_real_cert_system(F::InterpretedSystem, p) =
    is_real_system(F, p) && is_real_system(certification_system(F), p)
is_real_cert_system(F, p) = false
const REAL_SYMMETRIC_OPS = (
    ModelKit.OP_STOP, ModelKit.OP_IDENTITY, ModelKit.OP_NEG,
    ModelKit.OP_SQR, ModelKit.OP_CB, ModelKit.OP_INV, ModelKit.OP_INVSQR, ModelKit.OP_POW_INT,
    ModelKit.OP_ADD, ModelKit.OP_SUB, ModelKit.OP_MUL, ModelKit.OP_DIV, ModelKit.OP_ADD3,
    ModelKit.OP_MUL3, ModelKit.OP_ADD4, ModelKit.OP_MUL4, ModelKit.OP_MULADD, ModelKit.OP_MULSUB,
    ModelKit.OP_SUBMUL, ModelKit.OP_MULMULADD, ModelKit.OP_MULMULSUB, ModelKit.OP_EXP,
    ModelKit.OP_COS, ModelKit.OP_SIN, ModelKit.OP_TAN, ModelKit.OP_COSH, ModelKit.OP_SINH,
    ModelKit.OP_TANH, ModelKit.OP_ATAN, ModelKit.OP_ASINH, ModelKit.OP_EXPM1,
)

# Shared coordinate-relative Newton step norm (returns `Inf` on any non-finite Δ entry).
function _rel_step_norm(Δ::AbstractVector, x::AbstractVector; scale_floor::Bool = false)
    n = length(x)
    z_thr = floatmin(Float64)
    z_sc = 1.0
    if scale_floor
        nx = 0.0
        @inbounds for j in 1:n
            ax = abs(ComplexF64(x[j]))
            ax > nx && (nx = ax)
        end
        z_thr = nx > 0.0 ? min(1.0e-12, 1.0e-12 * nx) : 1.0e-12
        z_sc = nx > 0.0 ? min(1.0, nx) : 1.0
    end
    nrm = 0.0
    @inbounds for i in 1:n
        d = abs(ComplexF64(Δ[i]))
        isfinite(d) || return Inf
        d == 0.0 && continue
        xi = abs(ComplexF64(x[i]))
        r = scale_floor ? d / (xi > z_thr ? xi : z_sc) : (xi > z_thr ? d / xi : d)
        r > nrm && (nrm = r)
    end
    return nrm
end

# The Newton step shared by `refine!` and the duplicate detector (`newton_estimate!`):
# a Float64 Jacobian and LU, and a double-double residual at the Float64 point.
function jacobian_lu!(c, x, p)
    ModelKit.evaluate_and_jacobian!(c.u, c.U, c.F, x, p)
    factorize!(c.LU, c.U)
    return LinearAlgebra.issuccess(c.LU)
end
function dd_residual!(c, x, p)
    c.xd .= x
    ModelKit.evaluate!(c.ud, c.F, c.xd, isnothing(p) ? nothing : c.pd)
    return c.u .= ComplexF64.(c.ud)
end

# Newton refinement of x in place: Float64 Jacobian and LU, double-double residual.
# Leaves C ≈ J(x)⁻¹ (from the last factorization) in c.C for square systems.
function refine!(c::CertifyCache, x::AbstractVector{ComplexF64}, p)
    isnothing(p) || (c.pd .= p)
    prev = Inf
    ok = false
    for k in 1:4
        jacobian_lu!(c, x, p) || break
        ok = true
        dd_residual!(c, x, p)
        LinearAlgebra.ldiv!(c.Δ, c.LU, c.u)
        nrm = _rel_step_norm(c.Δ, x)
        isfinite(nrm) || return false
        k > 1 && nrm > prev && break
        x .-= c.Δ
        nrm ≤ 1.0e-12 && break
        prev = nrm
    end
    ok || return false
    c.overdet === nothing || return true
    _certify_inverse!(c, c.LU)
    return all(isfinite, c.C)
end

# Refine a batch of approximate zeros of `F_sys(x; p_dd) = 0` in `ComplexDF64` (~32 decimal
# digits) using `SplitDDLU` (m == n) or `SplitDDQR` (m > n), parallelized across `workers` threads.
function refine_dd_batch(
        F_sys::ModelKit.InterpretedSystem,
        xs::Vector{Vector{ComplexF64}},
        p_dd::Vector{ComplexDF64},
        workers::Int,
    )
    D = length(xs)
    m, n = size(F_sys)
    out = Vector{Vector{ComplexDF64}}(undef, D)
    D == 0 && return out
    nw = max(1, min(workers, Threads.nthreads(:default), D))

    function refine_range!(F_w, lo::Int, hi::Int)
        la = m > n ? SolverDDLA(SplitDDQR(m, n)) : SolverDDLA(SplitDDLU(n))
        u_dd = Vector{ComplexDF64}(undef, m)
        U_dd = Matrix{ComplexDF64}(undef, m, n)
        Δ_dd = Vector{ComplexDF64}(undef, n)
        for k in lo:hi
            x_dd = ComplexDF64.(xs[k])
            for _ in 1:4
                ModelKit.evaluate_and_jacobian!(u_dd, U_dd, F_w, x_dd, p_dd)
                factorize!(la, U_dd)
                LinearAlgebra.issuccess(la) || break
                LinearAlgebra.ldiv!(Δ_dd, la, u_dd)
                max_rel = 0.0
                ok = true
                @inbounds for i in 1:n
                    d = Δ_dd[i]
                    if !isfinite(d)
                        ok = false
                        break
                    end
                    x_dd[i] -= d
                    s = max(1.0, Float64(abs(x_dd[i])))
                    r = Float64(abs(d)) / s
                    r > max_rel && (max_rel = r)
                end
                ok || break
                max_rel <= 1.0e-30 && break
            end
            out[k] = x_dd
        end
        return nothing
    end

    if nw == 1
        refine_range!(F_sys, 1, D)
    else
        # Pre-instantiate worker-private evaluators on main thread for zero contention
        F_ws = [worker_system(F_sys) for _ in 1:nw]
        chunk = cld(D, nw)
        with_single_blas_thread() do
            @sync for w in 1:nw
                lo = (w - 1) * chunk + 1
                hi = min(D, w * chunk)
                lo > hi && continue
                Fw = F_ws[w]
                Threads.@spawn :default refine_range!(Fw, lo, hi)
            end
        end
    end
    return out
end

# y = A b for a point matrix A and Euclidean disk matrix B (column j):
# By Cauchy–Schwarz, |Re(a_k) Re(b_k)| + |Im(a_k) Im(b_k)| ≤ |a_k| |b_k| (same for Im),
# so each part's rounding error is ≤ γ_{2n} Σ_k |a_k| |b_k.m|, giving Euclidean error
# ≤ √2 γ_{2n} S ≤ (3n + 6) u S (holds under any summation order / FMA contraction).
@inline function point_ball_dot(A, B, i, j)
    n = size(A, 2)
    m = zero(ComplexF64)
    R = S = 0.0
    @inbounds for k in 1:n
        a, b = A[i, k], B[k, j]
        m += a * b.m
        aa = abs_up(a)
        R = muladd(aa, b.r, R)
        S = muladd(aa, abs_up(b.m), S)
    end
    γ = (3n + 6) * BALL_U
    return CDisk(m, up(fma(γ, S, R) * (1 + γ)))
end

# Vectorized branchless upper bound `dst[k] = abs_up(src[k])` for normal magnitudes
# (`1e-150 <= max(|re|, |im|) <= 1e150` or exact zero), falling back to scalar `abs_up`
# if any entry hits subnormal/overflow/NaN.
@inline function _fill_abs_up!(dst::Matrix{Float64}, src::Matrix{ComplexF64})
    scale = 1.0 + 0x1p-51
    slow = false
    @inbounds for k in eachindex(dst, src)
        z = src[k]
        re = abs(real(z))
        im = abs(imag(z))
        dst[k] = sqrt(muladd(re, re, im * im)) * scale
        mx = max(re, im)
        slow |= (mx > 1.0e150) | ((mx < 1.0e-150) & (mx != 0.0)) | isnan(mx)
    end
    if slow
        @inbounds for k in eachindex(dst, src)
            dst[k] = abs_up(src[k])
        end
    end
    return dst
end

# Column-major rigorous point-matrix times Euclidean-disk vector product `Δb = C * rb`.
# Populates `Ca[k] = abs_up(C[k])` once so `_ball_krawczyk_rows!` reuses `Ca`.
function _point_ball_mul!(
        Δb::Vector{CDisk}, C::Matrix{ComplexF64}, Ca::Matrix{Float64},
        rb::Vector{CDisk}, m_buf::Vector{ComplexF64}, r_buf::Vector{Float64},
        b_mid::Vector{ComplexF64}
    )
    n = length(rb)
    _fill_abs_up!(Ca, C)
    γ = (3n + 6) * BALL_U
    g = 1.0 + γ
    fill!(r_buf, 0.0)
    if USE_LAPACK && n > 24
        @inbounds for k in 1:n
            b_mid[k] = rb[k].m
        end
        LinearAlgebra.mul!(m_buf, C, b_mid)
        @inbounds for k in 1:n
            bk = rb[k]
            rk = up(fma(γ, abs_up(bk.m), bk.r))
            rk == 0.0 && continue
            @simd ivdep for i in 1:n
                r_buf[i] = muladd(Ca[i, k], rk, r_buf[i])
            end
        end
    else
        fill!(m_buf, zero(ComplexF64))
        @inbounds for k in 1:n
            bk = rb[k]
            bm = bk.m
            rk = up(fma(γ, abs_up(bm), bk.r))
            bm_r, bm_i = real(bm), imag(bm)
            @simd ivdep for i in 1:n
                c = C[i, k]
                cr, ci = real(c), imag(c)
                mi = m_buf[i]
                mr = fma(-ci, bm_i, fma(cr, bm_r, real(mi)))
                mm = fma(ci, bm_r, fma(cr, bm_i, imag(mi)))
                m_buf[i] = ComplexF64(mr, mm)
                r_buf[i] = muladd(Ca[i, k], rk, r_buf[i])
            end
        end
    end
    @inbounds for i in 1:n
        Δb[i] = CDisk(m_buf[i], up(r_buf[i] * g))
    end
    return Δb
end

# Concurrent calls to BLAS for small products can dominate certification.
# The cache supplies distinct square matrices. Update two columns together
# to reuse A. Each component still uses at most 2n roundings per dot product,
# as required by the disk error bound above.
@inline _cert_fma(a::Float64, b::Float64, c::Float64) = fma(a, b, c)
@inline function _cert_fma(a::ComplexF64, b::ComplexF64, c::ComplexF64)
    r = fma(-imag(a), imag(b), fma(real(a), real(b), real(c)))
    i = fma(imag(a), real(b), fma(real(a), imag(b), imag(c)))
    return ComplexF64(r, i)
end

function _cert_product!(C::Matrix{T}, A::Matrix{T}, B::Matrix{T}) where {T <: Union{Float64, ComplexF64}}
    n = size(C, 1)
    USE_LAPACK && n > 12 && return LinearAlgebra.mul!(C, A, B)
    fill!(C, zero(T))
    @inbounds for j in 1:2:(n - 1), k in 1:n
        b, d = B[k, j], B[k, j + 1]
        @simd for i in 1:n
            a = A[i, k]
            C[i, j] = _cert_fma(a, b, C[i, j])
            C[i, j + 1] = _cert_fma(a, d, C[i, j + 1])
        end
    end
    if isodd(n)
        @inbounds for k in 1:n
            @simd for i in 1:n
                C[i, n] = _cert_fma(A[i, k], B[k, n], C[i, n])
            end
        end
    end
    return C
end

# M = C J(X) - I from c.C (Float64) and c.J (Euclidean disks) as midpoint and radius matrices
# (Rump): mid(M) = C mid(J), rad(M) ≤ |C| rad(J) + γ |C| |mid(J)|.
function ball_krawczyk_matrix!(c::CertifyCache)
    J, C = c.J, c.C
    n = size(J, 1)
    Jm, Jr, Ja, Ca, Mm, Mr, S = c.Jm, c.Jr, c.Ja, c.Ca, c.Mm, c.Mr, c.S
    @inbounds for k in eachindex(J)
        Jm[k] = J[k].m
        Jr[k] = J[k].r
        Ja[k] = abs_up(J[k].m)
        Ca[k] = abs_up(C[k])
    end
    _cert_product!(Mm, C, Jm)
    _cert_product!(S, Ca, Ja)
    @inbounds for i in 1:n
        Mm[i, i] -= 1
    end
    return _ball_krawczyk_radius!(c)
end

function _ball_krawczyk_radius!(c::CertifyCache)
    Mr, Mm, S = c.Mr, c.Mm, c.S
    n = size(Mr, 1)
    _cert_product!(Mr, c.Ca, c.Jr)
    γ = (3n + 6) * BALL_U
    @inbounds for k in eachindex(Mr)
        Mr[k] = up(fma(γ, S[k], Mr[k]) * (1 + γ))
    end
    @inbounds for i in 1:n
        Mr[i, i] = up(Mr[i, i] + BALL_U * abs(real(Mm[i, i])))
    end
    return nothing
end

# Only for another box with the same inverse immediately after a disk test.
# The midpoint of a disk operation can depend on its radius. Require bitwise
# equality before reusing C*mid(J)-I, abs(C) and abs(C)*abs(mid(J)).
function _widen_krawczyk_matrix!(c::CertifyCache)
    @inbounds for k in eachindex(c.J)
        c.J[k].m === c.Jm[k] || return ball_krawczyk_matrix!(c)
        c.Jr[k] = c.J[k].r
    end
    return _ball_krawczyk_radius!(c)
end

# Upper bound of Σⱼ |Mᵢⱼ| εⱼ for Euclidean polydisks X - x̃ = {|δⱼ| ≤ εⱼ}.
@inline function krawczyk_row(c::CertifyCache, i, ε)
    n = size(c.Mm, 1)
    row = 0.0
    @inbounds for j in 1:n
        row = muladd(abs_up(c.Mm[i, j]) + c.Mr[i, j], ε[j], row)
    end
    return up(row * (1 + (2n + 4) * BALL_U))
end

# Fused Krawczyk contraction test for `ball_krawczyk!`: computes `Mm = C * mid(J) - I`
# once and bounds the nonnegative radius contribution `Σ_j (γ |C||Jm| + |C|Jr)_{ij} ε_j`
# via two O(n²) matvecs `v = (γ|Jm| + Jr) ε`, `w = |C| v` instead of two O(n³) products.
function _ball_krawczyk_rows!(c::CertifyCache, ε::Vector{Float64}, init_C::Bool)::Bool
    J, C = c.J, c.C
    n = size(J, 1)
    Jm, Jr, Ja, Ca, Mm, row, v, w = c.Jm, c.Jr, c.Ja, c.Ca, c.Mm, c.row, c.kv_v, c.kv_w
    init_C && _fill_abs_up!(Ca, C)
    scale = 1.0 + 0x1p-51
    slow_J = false
    @inbounds for k in eachindex(J)
        jk = J[k]
        jm = jk.m
        Jm[k] = jm
        Jr[k] = jk.r
        re = abs(real(jm))
        im = abs(imag(jm))
        Ja[k] = sqrt(muladd(re, re, im * im)) * scale
        mx = max(re, im)
        slow_J |= (mx > 1.0e150) | ((mx < 1.0e-150) & (mx != 0.0)) | isnan(mx)
    end
    if slow_J
        @inbounds for k in eachindex(J)
            Ja[k] = abs_up(Jm[k])
        end
    end
    _cert_product!(Mm, C, Jm)
    @inbounds for i in 1:n
        Mm[i, i] -= 1
    end
    γ = (3n + 6) * BALL_U
    g_v = 1.0 + (2n + 4) * BALL_U
    g_w = 1.0 + (n + 4) * BALL_U
    @inbounds begin
        fill!(v, 0.0)
        for j in 1:n
            ej = ε[j]
            @simd ivdep for k in 1:n
                v[k] = muladd(muladd(γ, Ja[k, j], Jr[k, j]), ej, v[k])
            end
        end
        for k in 1:n
            v[k] = up(v[k] * g_v)
        end
        fill!(w, 0.0)
        for k in 1:n
            vk = v[k]
            vk == 0.0 && continue
            @simd ivdep for i in 1:n
                w[i] = muladd(Ca[i, k], vk, w[i])
            end
        end
        fill!(row, 0.0)
        slow_M = false
        for j in 1:n
            ej = ε[j]
            for i in 1:n
                z = Mm[i, j]
                re = abs(real(z))
                im = abs(imag(z))
                row[i] = muladd(sqrt(muladd(re, re, im * im)) * scale, ej, row[i])
                mx = max(re, im)
                slow_M |= (mx > 1.0e150) | ((mx < 1.0e-150) & (mx != 0.0)) | isnan(mx)
            end
        end
        if slow_M
            fill!(row, 0.0)
            for j in 1:n
                ej = ε[j]
                for i in 1:n
                    row[i] = muladd(abs_up(Mm[i, j]), ej, row[i])
                end
            end
        end
        ok = true
        for i in 1:n
            wi = up(w[i] * g_w)
            diag_err = BALL_U * abs(real(Mm[i, i])) * ε[i]
            r = up((row[i] + wi + diag_err) * g_v)
            row[i] = r
            ok &= isfinite(r) && r < ε[i]
        end
        return ok
    end
end

# Fill c.row[i] = upper bound of Σⱼ |Mᵢⱼ| εⱼ and return true iff ‖E⁻¹ M E‖ < 1.
function weighted_krawczyk_rows!(c::CertifyCache, ε, ε_lo = ε)
    row = c.row
    ok = true
    @inbounds for i in eachindex(ε)
        r = krawczyk_row(c, i, ε)
        row[i] = r
        ok &= isfinite(r) && r < ε_lo[i]
    end
    return ok
end

function _select_cert_rows!(out, full, S::Vector{Int})
    @inbounds for j in axes(out, 2), i in axes(out, 1)
        out[i, j] = full[S[i], j]
    end
    return out
end

# The witness projection uses the same binary coefficients as the exact
# symbolic square. Project only the support rows. Copy the slice rows intact.
# Converting a ComplexF64 to a disk is exact. Do all subsequent arithmetic
# in the source type, including interval arithmetic for the proof.
function _select_cert_rows!(out, full::VecOrMat{T}, R::Matrix{ComplexF64}) where {T}
    k, m = size(R)
    n = size(out, 1)
    size(full, 1) - m == n - k >= 0 && size(out, 2) == size(full, 2) ||
        throw(DimensionMismatch("invalid witness projection"))
    @inbounds for j in axes(full, 2)
        for i in 1:k
            v = zero(T)
            for h in 1:m
                a = R[i, h]
                iszero(a) && continue
                term = isone(a) ? full[h, j] : T(a) * full[h, j]
                v = iszero(v) ? term : term + v
            end
            out[i, j] = v
        end
        for i in 1:(n - k)
            out[k + i, j] = full[m + i, j]
        end
    end
    return out
end

# Unified Krawczyk test in Float64/DD Euclidean disk arithmetic at x̃ (C must be set).
# When S is given, evaluate all equations before selecting or projecting
# rows into the square buffers.
function ball_krawczyk!(
        c::CertifyCache, x̃, p, real_system;
        residual::Symbol = :float64, S::Union{Nothing, Vector{Int}, Matrix{ComplexF64}} = nothing
    )
    n = length(x̃)
    xb, rb, Δb, x₁, J, ε, C = c.xb, c.rb, c.Δb, c.x₁, c.J, c.ε, c.C
    od = c.overdet
    if residual === :double_double
        @inbounds for i in 1:n
            c.xdd[i] = DDDisk(x̃[i])
        end
        ModelKit.execute!(c.rdd, c.eval_dd, c.xdd, p)
        if S === nothing
            @inbounds for i in 1:n
                rb[i] = CDisk(c.rdd[i])
            end
        else
            _select_cert_rows!(rb, c.rdd, S)
        end
    else
        @inbounds for i in 1:n
            xb[i] = CDisk(x̃[i])
        end
        if S === nothing
            ModelKit.execute!(rb, c.eval_ball, xb, p)
        else
            ods = od::_OverdetCertState
            ModelKit.execute!(ods.rb_full, c.eval_ball, xb, p)
            _select_cert_rows!(rb, ods.rb_full, S)
        end
    end
    _point_ball_mul!(Δb, C, c.Ca, rb, c.Δ, c.kv_v, c.e)
    @inbounds for i in 1:n
        e = BALL_INFLATION * max(disk_mag(Δb[i]), eps() * abs(x̃[i]), floatmin(Float64))
        (isfinite(e) && e > 0) || return (false, false)
        ε[i] = e
    end
    for attempt in 1:4
        @inbounds for i in 1:n
            xb[i] = CDisk(x̃[i], ε[i])
        end
        if S === nothing
            ModelKit.evaluate_and_jacobian!(nothing, J, c.tapes_ball, xb, p)
        else
            ods = od::_OverdetCertState
            ModelKit.evaluate_and_jacobian!(nothing, ods.Jb_full, c.tapes_ball, xb, p)
            _select_cert_rows!(J, ods.Jb_full, S)
        end
        if _ball_krawczyk_rows!(c, ε, false)
            certified = conj_inside = true
            @inbounds for i in 1:n
                a = CDisk(x̃[i]) - Δb[i]
                x₁[i] = CDisk(a.m, up(a.r + c.row[i]))
                r = x₁[i].r
                certified &= up(disk_dist_up(x₁[i].m, x̃[i]) + r) < ε[i]
                conj_inside &= up(disk_dist_up(conj(x₁[i].m), x̃[i]) + r) < ε[i]
            end
            certified && return (true, conj_inside && real_system)
        end
        attempt == 4 && break
        bumped = false
        @inbounds for i in 1:n
            r = c.row[i]
            isfinite(r) || return (false, false)
            need = BALL_INFLATION * max(disk_mag(Δb[i]) + r, eps() * abs(x̃[i]), floatmin(Float64))
            isfinite(need) || return (false, false)
            if need > ε[i]
                ε[i] = need
                bumped = true
            end
        end
        bumped || break
    end
    return (false, false)
end

# Float64 Euclidean disk (outer) enclosing the rectangular Acb box z:
# every corner lies at distance ≤ √(rr² + ri²) from (mr, mi).
@noinline function outer_ball(z)
    re, im = Arblib.realref(z), Arblib.imagref(z)
    mr, mi = Float64(Arblib.midref(re)), Float64(Arblib.midref(im))
    rr = up(Float64(Arblib.radref(re), Arblib.ArbRoundUp) + BALL_U * abs(mr))
    ri = up(Float64(Arblib.radref(im), Arblib.ArbRoundUp) + BALL_U * abs(mi))
    return CDisk(complex(mr, mi), up(abs_up(ComplexF64(rr, ri))))
end

@inline function _inner_ball_coord(x, m::Float64, t::Arblib.Arb, a::Arblib.Arf)
    Arblib.set!(t, Arblib.midref(x))
    Arblib.set!(a, m)
    Arblib.sub!(t, t, a)
    Arblib.get_abs_ubound!(a, t)
    off = Float64(a, RoundUp)
    Arblib.set!(a, Arblib.radref(x))
    rad = Float64(a, RoundDown)
    return max((rad - off) * (1 - 4BALL_U), 0.0)
end

# Float64 Euclidean disk contained INSIDE the rectangular Acb box z (inscribed disk).
@noinline function inner_ball(z, t::Arblib.Arb, a::Arblib.Arf)
    re, im = Arblib.realref(z), Arblib.imagref(z)
    mr, mi = Float64(Arblib.midref(re)), Float64(Arblib.midref(im))
    return CDisk(complex(mr, mi), min(_inner_ball_coord(re, mr, t, a), _inner_ball_coord(im, mi, t, a)))
end
@noinline inner_ball(z) = inner_ball(z, Arblib.Arb(; prec = 64), Arblib.Arf(; prec = 64))

# Rigorous upper bound of ‖E⁻¹ M E‖∞ < KRAWCZYK_NORM_BOUND in Arb, where E = diag(rad(x₀)).
@noinline function arb_weighted_contraction(
        M, x₀, m::Arblib.Mag, row::Arblib.Mag = Arblib.Mag(), prod::Arblib.Mag = Arblib.Mag()
    )
    n = size(M, 1)
    for i in 1:n
        Arblib.zero!(row)
        for j in 1:n
            Arblib.get!(m, M[i, j])
            Arblib.mul!(prod, m, Arblib.radref(Arblib.realref(x₀[j])))
            Arblib.add!(row, row, prod)
        end
        Arblib.div!(row, row, Arblib.radref(Arblib.realref(x₀[i])))
        Arblib.get(row) < KRAWCZYK_NORM_BOUND || return false
    end
    return true
end

@noinline function _arb_eval_rows!(r₀::AcbRefMatrix, W::ArbWork, x, p, S::Union{Nothing, Vector{Int}})
    return if S === nothing
        ModelKit.execute!(r₀, W.eval, x, p)
    else
        rf = W.r_full::AcbRefVector
        ModelKit.execute!(rf, W.eval, x, p)
        @inbounds for k in eachindex(S)
            Arblib.set!(r₀[k], rf[S[k]])
        end
    end
end

@noinline function _arb_jac_rows!(J::AcbRefMatrix, W::ArbWork, x, p, S::Union{Nothing, Vector{Int}})
    return if S === nothing
        ModelKit.execute!(nothing, J, W.jac, x, p)
    else
        Jf = W.J_full::AcbRefMatrix
        ModelKit.execute!(nothing, Jf, W.jac, x, p)
        n = length(S)
        @inbounds for j in 1:n, k in 1:n
            Arblib.set!(J[k, j], Jf[S[k], j])
        end
    end
end

# A change of ±rad(Re J[k,i]) in this one entry moves (C*J-I)[i,i]
# by ±C[i,k]*rad(Re J[k,i]). The diagonal is invariant under the
# weighting, so a lower bound of 1 suffices to rule out contraction.
@inline function _arb_excludes_contraction(C, J, m, n)
    n >= 4 || return false
    for i in 1:min(2, n), k in 1:n
        rad = Arblib.radref(Arblib.realref(J[k, i]))
        Arblib.get_mag_lower!(m, C[i, k])
        Arblib.mul_lower!(m, m, rad)
        Arblib.cmp_2exp(m, 0) >= 0 && return true
    end
    return false
end

# Unified Krawczyk test in Arb (both square `S === nothing` and row-sliced `S::Vector{Int}`).
# Returns `(certified, real, ran_full_arb)` where `ran_full_arb` is true if full `prec`-bit
# Arb Krawczyk ran (either `mixed == false` or `C` was refreshed in full precision during
# chord Newton), letting `_arb_certify_loop!` skip a duplicate same-precision retry.
@noinline function _arb_krawczyk_step!(
        c::CertifyCache, W::ArbWork, p::Union{Nothing, AbstractVector};
        mixed::Bool = false, refresh_on_failure::Bool = true,
        refresh_if_full::Bool = refresh_on_failure,
        reuse_residual::Bool = false, S::Union{Nothing, Vector{Int}} = nothing
    )
    r₀, Δx, x̃, x₀, x₁, J, M, δx, C, m = W.r₀, W.Δx, W.x̃, W.x₀, W.x₁, W.J, W.M, W.δx, W.C, W.mag
    prec = W.prec
    n = size(x̃, 1)
    acc = Inf
    mach = exp2(-prec)
    tiny_rel = exp2(16 - prec)
    refreshed_C = false
    for i in 1:10
        reuse_residual || _arb_eval_rows!(r₀, W, x̃, p, S)
        reuse_residual = false
        Bool(Arblib.is_finite(r₀)) || break
        Arblib.mul!(Δx, C, r₀)
        acc_new = 0.0
        for j in 1:n
            dj = Arblib.get(Arblib.get!(m, Δx[j]))
            xj = Arblib.get(Arblib.get!(m, x̃[j]))
            rj = dj / max(xj, mach)
            rj > acc_new && (acc_new = rj)
        end
        if acc_new ≤ tiny_rel || i == 10
            break
        end
        if acc_new > acc / 16
            if !refreshed_C && (!mixed || acc_new > 1.0e-12)
                # C stalled chord Newton before reaching target precision: refresh C at the
                # current midpoint in full working precision and continue iterating.
                _arb_jac_rows!(J, W, x̃, p, S)
                # A failed inversion can overwrite its output. Retain the inverse
                # that produced Δx unless the new inverse is available.
                if Bool(Arblib.is_finite(J)) && Bool(Arblib.approx_inv!(M, J))
                    Arblib.set!(C, M)
                    # Only the inverse changed. The midpoint and its residual remain valid.
                    reuse_residual = true
                    refreshed_C = true
                    acc = Inf
                    continue
                end
            end
            break
        end
        acc = acc_new
        Arblib.sub!(x̃, x̃, Δx)
        Arblib.get_mid!(x̃, x̃)
    end
    Arblib.get_mid!(x₀, x̃)
    incr = exp2(div(prec, 4))
    for i in 1:n
        m[] = max(Arblib.get(Arblib.get!(m, Δx[i])), mach) * incr
        Arblib.add_error!(x₀[i], m)
    end
    _arb_jac_rows!(J, W, x₀, p, S)
    # For systems containing branched operations (e.g., log, atan, sqrt), J(x₀) alone may be
    # rational and cut-free even when F(x₀) crosses a branch cut. Evaluate F on the full box
    # x₀ so cut-crossing boxes become indeterminate and are rejected before Krawczyk runs.
    cut_ok = Bool(Arblib.is_finite(r₀)) && Bool(Arblib.is_finite(J))
    if cut_ok && W.has_branched
        _arb_eval_rows!(x₁, W, x₀, p, S)
        cut_ok = Bool(Arblib.is_finite(x₁))
    end
    certified = real = false
    # The correction and contraction must use the same inverse. After a
    # chord refresh, W.C holds the new inverse while c.C still holds the old one.
    if cut_ok && mixed && !refreshed_C
        for j in 1:n, i in 1:n
            c.J[i, j] = outer_ball(J[i, j])
        end
        # Each rectangular Acb entry `x₀[j] - x̃[j]` has Euclidean radius ≤ √2 * rad(x₀[j]).
        ok_rad = true
        for j in 1:n
            rad = Arblib.radref(Arblib.realref(x₀[j]))
            c.ε[j] = up(ModelKit.SQRT2_UP * Float64(rad, Arblib.ArbRoundUp))
            ok_rad &= isfinite(c.ε[j]) && c.ε[j] > 0
        end
        if ok_rad
            ball_krawczyk_matrix!(c)
            contract = true
            for i in 1:n
                r = krawczyk_row(c, i, c.ε)
                c.row[i] = r
                lo = Float64(Arblib.Arf(Arblib.radref(Arblib.realref(x₀[i]))), RoundDown)
                contract &= isfinite(r) && r < lo
            end
            if contract
                Arblib.sub!(x₁, x̃, Δx)
                for i in 1:n
                    m[] = c.row[i]
                    Arblib.add_error!(x₁[i], m)
                end
                certified = Bool(Arblib.contains(x₀, x₁))
                Arblib.conjugate!(δx, x₁)
                real = certified && Bool(Arblib.contains(x₀, δx))
            end
        end
    elseif cut_ok && !_arb_excludes_contraction(C, J, m, n)
        Arblib.mul!(M, C, J)
        for i in 1:n
            Arblib.sub!(M[i, i], M[i, i], 1)
        end
        if arb_weighted_contraction(M, x₀, m, W.mag_row, W.mag_prod)
            Arblib.sub!(δx, x₀, x̃)
            Arblib.mul!(x₁, M, δx)
            Arblib.sub!(δx, x̃, Δx)
            Arblib.sub!(x₁, δx, x₁)
            certified = Bool(Arblib.contains(x₀, x₁))
            Arblib.conjugate!(δx, x₁)
            real = certified && Bool(Arblib.contains(x₀, δx))
        end
    end
    ran_full_arb = !mixed || refreshed_C
    # Only another Krawczyk test can use a new approximate inverse.
    # If chord Newton already refreshed C at this precision (`refreshed_C`),
    # `W.C` already holds a `prec`-bit approximate inverse of `J(x̃)`.
    do_refresh = !refreshed_C && (ran_full_arb ? refresh_if_full : refresh_on_failure)
    if !certified && do_refresh
        if !Bool(Arblib.is_finite(J)) || !Bool(Arblib.approx_inv!(C, J))
            _arb_jac_rows!(J, W, x̃, p, S)
            Bool(Arblib.is_finite(J)) && Arblib.approx_inv!(C, J)
        end
    end
    return certified, real, ran_full_arb
end

function arb_krawczyk!(
        c::CertifyCache, W::ArbWork, @nospecialize(p);
        mixed::Bool = false, refresh_on_failure::Bool = true,
        reuse_residual::Bool = false, S::Union{Nothing, Vector{Int}} = nothing
    )
    certified, real, _ = _arb_krawczyk_step!(c, W, p; mixed, refresh_on_failure, reuse_residual, S)
    return certified, real
end

@inline _is_ext_scalar(z) =
    z isa Float64x2 || z isa Float64x4 || z isa ComplexDF64 || z isa ComplexQD
@inline _is_ext_vec(v) =
    v isa AbstractVector{ComplexDF64} || v isa AbstractVector{ComplexQD} ||
    v isa AbstractVector{Float64x2} || v isa AbstractVector{Float64x4} ||
    (v isa AbstractVector && !isconcretetype(eltype(v)) && any(_is_ext_scalar, v))
@inline _is_qd_vec(v) =
    v isa AbstractVector{ComplexQD} || v isa AbstractVector{Float64x4} ||
    (v isa AbstractVector && !isconcretetype(eltype(v)) && any(z -> z isa ComplexQD || z isa Float64x4, v))
@inline _needs_exact_acb_params(p) =
    !WASM_BUILD && p !== nothing && (
    _is_ext_vec(p) ||
        !(
        p isa AbstractVector{Float64} || p isa AbstractVector{ComplexF64} ||
            p isa AbstractVector{Int} || p isa Arblib.AcbRefVector || p isa AbstractVector{Arblib.Acb}
    )
)

@noinline function _set_acb_exact!(dst::Union{AcbRefMatrix, AcbRefVector}, @nospecialize(x̃::AbstractVector), prec::Int)
    n = length(x̃)
    for i in 1:n
        zi = x̃[i]
        di = dst[i]
        if zi isa Arblib.Acb || zi isa Arblib.AcbRef
            Arblib.set!(di, zi)
        elseif zi isa Complex
            ModelKit.set_acb_real_const!(Arblib.realref(di), real(zi))
            ModelKit.set_acb_real_const!(Arblib.imagref(di), imag(zi))
        elseif zi isa Real
            ModelKit.set_acb_real_const!(Arblib.realref(di), zi)
            Arblib.zero!(Arblib.imagref(di))
        else
            dst[i] = zi
        end
    end
    return dst
end

@noinline function _copy_acb_matrix(M::AcbRefMatrix, prec::Int)
    A = Arblib.AcbMatrix(size(M, 1), size(M, 2); prec)
    Arblib.set!(A, M)
    return A
end

# Unified Arb precision-escalation driver (handles both square `S === nothing` and
# overdetermined `S::Vector{Int}` with excess-row + common-zero verification).
@native_nospecializeinfer @noinline function _arb_certify_loop!(
        c::CertifyCache, @nospecialize(x̃), @nospecialize(p),
        real_system::Bool, max_precision::Int;
        has_f64_C::Bool = true, start_precision::Int = 128,
        S::Union{Nothing, Vector{Int}} = nothing
    )
    WASM_BUILD && return (:failed, false, 0, CDisk[], CDisk[], nothing, nothing)
    n = length(x̃)
    od = S === nothing ? nothing : c.overdet::_OverdetCertState
    prev = nothing
    prec = start_precision
    while prec ≤ max_precision
        W = arb_work(c, prec)
        p_eval = _needs_exact_acb_params(p) ? _set_acb_exact!(AcbRefVector(length(p); prec), p, prec) : p
        if isnothing(prev)
            _set_acb_exact!(W.x̃, x̃, prec)
            if has_f64_C
                for j in 1:n, i in 1:n
                    W.C[i, j] = c.C[i, j]
                end
            else
                _arb_jac_rows!(W.J, W, W.x̃, p_eval, S)
                if !Bool(Arblib.is_finite(W.J)) || !Bool(Arblib.approx_inv!(W.C, W.J))
                    prec += 64
                    continue
                end
            end
        elseif Bool(Arblib.is_finite(prev.C)) && Bool(Arblib.is_finite(prev.x̃))
            Arblib.set!(W.C, prev.C)
            Arblib.set!(W.x̃, prev.x̃)
        else
            _set_acb_exact!(W.x̃, x̃, prec)
            _arb_jac_rows!(W.J, W, W.x̃, p_eval, S)
            if !Bool(Arblib.is_finite(W.J)) || !Bool(Arblib.approx_inv!(W.C, W.J))
                prec += 64
                continue
            end
        end
        use_mixed = isnothing(prev) && has_f64_C
        # A mixed test can retry at the same precision, even on the last pass,
        # unless chord Newton already refreshed C and ran full `prec`-bit Arb Krawczyk.
        escalate = max_precision - prec >= 64
        certified, real, ran_full_arb = _arb_krawczyk_step!(
            c, W, p_eval; mixed = use_mixed,
            refresh_on_failure = use_mixed || escalate,
            refresh_if_full = escalate, S
        )
        if !certified && use_mixed && !ran_full_arb &&
                Bool(Arblib.is_finite(W.C)) && Bool(Arblib.is_finite(W.x̃))
            # Mixed Float64-ball contraction failed at `prec`; retry full `prec`-bit Arb Krawczyk
            # at the same precision with the refreshed `W.C` before escalating `prec += 64`.
            # The mixed pass leaves the residual at its final midpoint in W.r₀.
            certified, real, _ = _arb_krawczyk_step!(
                c, W, p_eval; mixed = false,
                refresh_on_failure = escalate, reuse_residual = true, S
            )
        end
        if certified
            if od !== nothing
                ex = _check_excess_arb!(od, W.x₁, p, prec, S)
                if ex === :rejected
                    return (:rejected, false, 0, CDisk[], CDisk[], nothing, nothing)
                elseif ex === :ok
                    enc = CDisk[outer_ball(W.x₁[i]) for i in 1:n]
                    uniq = CDisk[inner_ball(W.x₀[i], W.arb_tmp, W.arf_tmp) for i in 1:n]
                    if _proves_common_zero(od, S, enc, uniq, p, W)
                        return (
                            :ok, real && real_system, prec, enc, uniq,
                            _copy_acb_matrix(W.x₁, prec), _copy_acb_matrix(W.x₀, prec),
                        )
                    end
                end
            else
                enc = CDisk[outer_ball(W.x₁[i]) for i in 1:n]
                uniq = CDisk[inner_ball(W.x₀[i], W.arb_tmp, W.arf_tmp) for i in 1:n]
                return (
                    :ok, real && real_system, prec, enc, uniq,
                    _copy_acb_matrix(W.x₁, prec), _copy_acb_matrix(W.x₀, prec),
                )
            end
        end
        prev = W
        prec += 64
    end
    (:failed, false, 0, CDisk[], CDisk[], nothing, nothing)
end

@native_nospecializeinfer @noinline function arb_certify!(
        c::CertifyCache, @nospecialize(x̃), @nospecialize(p),
        real_system::Bool, max_precision::Int;
        has_f64_C::Bool = true, start_precision::Int = 128
    )
    WASM_BUILD && return (false, false, 0, CDisk[], CDisk[], nothing, nothing)
    st, real, prec, enc, uniq, arb_enc, arb_uniq = _arb_certify_loop!(
        c, x̃, p, real_system, max_precision; has_f64_C, start_precision
    )
    (st === :ok, real, prec, enc, uniq, arb_enc, arb_uniq)
end

# ── Overdetermined certification helpers (m > n) ───────────────────────────────

# Rigorous test that 0 ∉ b for a Euclidean DDDisk b = (rh + rl) + i(ih + il) ± r.
@inline _ddball_excludes_zero(b::DDDisk) = isfinite(b) && dd_abs_down(b) > b.r

# Scale-invariant row scales s_i = Σ_j |J_{i,j}| |x̃_j|.
function _fill_row_scale!(row_scale::Vector{Float64}, J::Matrix{ComplexF64}, x̃::AbstractVector)
    m, n = size(J)
    nx = 0.0
    @inbounds for j in 1:n
        ax = abs(ComplexF64(x̃[j]))
        ax > nx && (nx = ax)
    end
    zero_thresh = nx > 0.0 ? min(1.0e-12, 1.0e-12 * nx) : 1.0e-12
    zero_scale = nx > 0.0 ? min(1.0, nx) : 1.0
    @inbounds for i in 1:m
        sx = sr = 0.0
        for j in 1:n
            aij = abs(J[i, j])
            sr += aij
            xj = abs(ComplexF64(x̃[j]))
            sx = muladd(aij, xj > zero_thresh ? xj : zero_scale, sx)
        end
        row_scale[i] = sx > 0.0 ? sx : (sr > 0.0 ? sr : 1.0)
    end
    return row_scale
end

@inline _max_comp(z::ComplexF64) = max(abs(real(z)), abs(imag(z)))
@inline _pow2_inv_scale(v::Float64) =
    (v > 0.0 && isfinite(v)) ? ldexp(1.0, clamp(-exponent(v), -950, 950)) : 1.0

# Row- and column-equilibrated (2-pass Ruiz) column-pivoted double Gram–Schmidt on J' (n × m)
# selecting the best-conditioned n-row subset S (sorted canonically for CertifyCache reuse).
function _select_row_basis!(od::_OverdetCertState, J::Matrix{ComplexF64}; relative_cut = 1.0e-24)
    m, n = od.m, od.n
    JT, cn, piv = od.JT_buf, od.col_norms, od.piv
    col_scale = Vector{Float64}(undef, n)
    @inbounds for j in 1:n
        cm = 0.0
        for i in 1:m
            a = _max_comp(J[i, j])
            a > cm && (cm = a)
        end
        col_scale[j] = _pow2_inv_scale(cm)
    end
    row_str = Vector{Float64}(undef, m)
    max_rstr = 0.0
    @inbounds for i in 1:m
        rm = 0.0
        for j in 1:n
            a = _max_comp(J[i, j]) * col_scale[j]
            a > rm && (rm = a)
        end
        row_str[i] = rm
        rm > max_rstr && (max_rstr = rm)
    end
    zero_row_cut = relative_cut * max_rstr
    @inbounds for i in 1:m
        piv[i] = i
        if row_str[i] > zero_row_cut && isfinite(row_str[i])
            s = _pow2_inv_scale(row_str[i])
            for j in 1:n
                JT[j, i] = conj(J[i, j]) * col_scale[j] * s
            end
        else
            for j in 1:n
                JT[j, i] = zero(ComplexF64)
            end
        end
    end
    sort!(piv; by = i -> row_str[i], rev = true)
    # 2 Ruiz passes of row (j) and column (i) max-norm equilibration on JT
    @inbounds for pass in 1:2
        for j in 1:n
            cm = 0.0
            for i in 1:m
                a = _max_comp(JT[j, i]); a > cm && (cm = a)
            end
            s = _pow2_inv_scale(cm)
            s != 1.0 && for i in 1:m
                JT[j, i] *= s
            end
        end
        pass == 2 && break
        for i in 1:m
            rm = 0.0
            for j in 1:n
                a = _max_comp(JT[j, i]); a > rm && (rm = a)
            end
            s = _pow2_inv_scale(rm)
            s != 1.0 && for j in 1:n
                JT[j, i] *= s
            end
        end
    end
    # Normalize each equilibrated row of J (column of JT) to unit 2-norm
    @inbounds for i in 1:m
        s2 = 0.0
        for j in 1:n
            s2 += abs2(JT[j, i])
        end
        if s2 > 0.0 && isfinite(s2)
            inv_rn = inv(sqrt(s2))
            for j in 1:n
                JT[j, i] *= inv_rn
            end
            cn[i] = 1.0
        else
            cn[i] = 0.0
        end
    end
    @inbounds for k in 1:n
        best_l = k
        best_n = cn[piv[k]]
        for l in (k + 1):m
            v = cn[piv[l]]
            v > best_n && (best_n = v; best_l = l)
        end
        best_n > 1.0e-14 || return Int[]
        if best_l != k
            piv[k], piv[best_l] = piv[best_l], piv[k]
        end
        ck = piv[k]
        # Second Gram–Schmidt pass on chosen pivot column for machine-precision orthogonality
        if k > 1
            for q in 1:(k - 1)
                cq = piv[q]
                dot = zero(ComplexF64)
                for j in 1:n
                    dot += conj(JT[j, cq]) * JT[j, ck]
                end
                for j in 1:n
                    JT[j, ck] -= dot * JT[j, cq]
                end
            end
        end
        s2 = 0.0
        for j in 1:n
            s2 += abs2(JT[j, ck])
        end
        s2 > 1.0e-28 || return Int[]
        inv_nv = inv(sqrt(s2))
        for j in 1:n
            JT[j, ck] *= inv_nv
        end
        for l in (k + 1):m
            cl = piv[l]
            dot = zero(ComplexF64)
            for j in 1:n
                dot += conj(JT[j, ck]) * JT[j, cl]
            end
            rem2 = 0.0
            for j in 1:n
                v = JT[j, cl] - dot * JT[j, ck]
                JT[j, cl] = v
                rem2 += abs2(v)
            end
            cn[cl] = sqrt(rem2)
        end
    end
    return sort!(piv[1:n])
end

@inline function _mark_basis!(in_basis::BitVector, basis::Union{Nothing, Vector{Int}})
    basis === nothing && return nothing
    fill!(in_basis, false)
    @inbounds for i in basis
        in_basis[i] = true
    end
    return nothing
end

# Verify excess equations (or all m equations when `basis === nothing`) in DDDisk on polydisk K.
function _check_excess_dd!(
        od::_OverdetCertState, K::AbstractVector{CDisk}, p,
        basis::Union{Nothing, Vector{Int}}; tol::Float64 = 1.0e-6
    )
    _mark_basis!(od.in_basis, basis)
    @inbounds for j in 1:od.n
        od.xdd_full[j] = DDDisk(K[j])
    end
    ModelKit.execute!(od.rdd_full, od.eval_dd_full, od.xdd_full, p)
    any_smear = false
    @inbounds for i in 1:od.m
        (basis !== nothing && od.in_basis[i]) && continue
        bi = od.rdd_full[i]
        _ddball_excludes_zero(bi) && return :rejected
        mag = dddisk_mag(bi)
        (!isfinite(mag) || mag > tol * od.row_scale[i]) && (any_smear = true)
    end
    return any_smear ? :smear : :ok
end

Base.@nospecializeinfer @noinline function _check_excess_arb!(
        od::_OverdetCertState,
        @nospecialize(K_arb::Union{Arblib.AcbMatrix, AcbRefMatrix, AbstractVector{CDisk}}),
        @nospecialize(p), prec::Int, basis::Union{Nothing, Vector{Int}}
    )
    W = get!(() -> ArbWork(od.P_full, prec), od.arb_full, prec)
    _mark_basis!(od.in_basis, basis)
    xb = W.x_buf::AcbRefVector
    rf = W.r_full::AcbRefVector
    if K_arb isa Arblib.AcbMatrix || K_arb isa AcbRefMatrix
        @inbounds for j in 1:od.n
            Arblib.set!(xb[j], K_arb[j, 1])
        end
    else
        _cball_to_acb!(xb, K_arb, W.mag)
    end
    p_eval = _needs_exact_acb_params(p) ? _set_acb_exact!(AcbRefVector(length(p); prec), p, prec) : p
    ModelKit.execute!(rf, W.eval, xb, p_eval)
    tol = max(1.0e-12, exp2(-div(prec, 3)))
    any_smear = false
    @inbounds for i in 1:od.m
        (basis !== nothing && od.in_basis[i]) && continue
        ri = rf[i]
        if !Bool(Arblib.is_finite(ri))
            any_smear = true
            continue
        end
        Bool(Arblib.contains_zero(ri)) || return :rejected
        mag_i = Arblib.get(Arblib.get!(W.mag, ri))
        (!isfinite(mag_i) || mag_i > tol * od.row_scale[i]) && (any_smear = true)
    end
    any_smear ? :smear : :ok
end

function _overdet_dd_polish!(c::CertifyCache, od::_OverdetCertState, x_in::AbstractVector, p)
    od.xd_work .= x_in
    p_dd = if p === nothing
        nothing
    else
        c.pd .= p
        c.pd
    end
    prev = Inf
    ok = false
    for k in 1:4
        ModelKit.evaluate_and_jacobian!(od.ud_work, od.Jd_work, c.F, od.xd_work, p_dd)
        factorize!(od.dd_qr, od.Jd_work)
        LinearAlgebra.issuccess(od.dd_qr) || break
        ok = true
        LinearAlgebra.ldiv!(od.Δd_work, od.dd_qr, od.ud_work)
        nrm = _rel_step_norm(od.Δd_work, od.xd_work; scale_floor = true)
        isfinite(nrm) || return false
        k == 1 && nrm > 0.05 && return false
        k > 1 && nrm > prev && break
        @inbounds for j in 1:od.n
            od.xd_work[j] -= od.Δd_work[j]
        end
        nrm ≤ 1.0e-26 && break
        prev = nrm
    end
    return ok
end

@native_nospecializeinfer @noinline function _overdet_try_basis_arb!(
        c::CertifyCache,
        od::_OverdetCertState, S::Vector{Int}, @nospecialize(x_cand::AbstractVector),
        @nospecialize(x_orig::AbstractVector), @nospecialize(p), index::Int,
        max_precision::Int, real_system::Bool, has_C::Bool, x_is_ext::Bool, p_is_ext::Bool
    )
    WASM_BUILD && return (:failed, SolutionCertificate(index, x_orig))
    is_qd = _is_qd_vec(x_cand) || _is_qd_vec(p)
    start_precision = is_qd ? 256 : 128
    max_prec = max(max_precision, is_qd ? 512 : 256)
    st, real, prec, enc, uniq, arb_enc, arb_uniq = _arb_certify_loop!(
        c, x_cand, p, real_system, max_prec;
        has_f64_C = has_C && !x_is_ext && !p_is_ext, start_precision, S
    )
    if st === :ok
        od.last_basis = S
        return (
            :ok, SolutionCertificate(
                index, true, real, prec,
                ComplexF64[b.m for b in enc], enc, uniq, arb_enc, arb_uniq
            ),
        )
    end
    (st, SolutionCertificate(index, x_orig))
end

@native_nospecializeinfer @noinline function _overdet_try_basis!(
        c::CertifyCache, od::_OverdetCertState, S::Vector{Int},
        @nospecialize(x_cand::AbstractVector), x_f64::Vector{ComplexF64},
        @nospecialize(x_orig::AbstractVector), @nospecialize(p), index::Int,
        level::Symbol, max_precision::Int, real_system::Bool
    )
    n = od.n
    x_is_ext = _is_ext_vec(x_cand)
    p_is_ext = _is_ext_vec(p) || _needs_exact_acb_params(p)
    @inbounds for j in 1:n, k in 1:n
        od.U_sub[k, j] = c.U[S[k], j]
    end
    factorize!(od.lu_sub, od.U_sub)
    has_C = LinearAlgebra.issuccess(od.lu_sub)
    if has_C
        _certify_inverse!(c, od.lu_sub)
        has_C = all(isfinite, c.C)
    end
    if has_C && !p_is_ext
        certified, real = ball_krawczyk!(c, x_f64, p, real_system; residual = :float64, S)
        certified || ((certified, real) = ball_krawczyk!(c, x_f64, p, real_system; residual = :double_double, S))
        if certified
            ex = _check_excess_dd!(od, c.x₁, p, S)
            if ex === :ok
                uniq = CDisk[CDisk(x_f64[i], c.ε[i]) for i in 1:n]
                if _proves_common_zero(od, S, c.x₁, uniq, p)
                    od.last_basis = S
                    return (
                        :ok, SolutionCertificate(
                            index, true, real, 53,
                            ComplexF64[b.m for b in c.x₁], copy(c.x₁), uniq
                        ),
                    )
                end
            elseif ex === :rejected
                return (:rejected, SolutionCertificate(index, x_orig))
            end
        end
    end
    (WASM_BUILD || level !== :full) && return (:failed, SolutionCertificate(index, x_orig))
    @cold _overdet_try_basis_arb!(
        c, od, S, x_cand, x_orig, p, index,
        max_precision, real_system, has_C, x_is_ext, p_is_ext
    )::Tuple{Symbol, SolutionCertificate}
end

function _max_scaled_residual(u::AbstractVector, row_scale::Vector{Float64})
    r_eq = 0.0
    @inbounds for i in eachindex(row_scale)
        ri = abs(ComplexF64(u[i])) / row_scale[i]
        isfinite(ri) || return Inf
        ri > r_eq && (r_eq = ri)
    end
    return r_eq
end

@native_nospecializeinfer @noinline function _certify_overdetermined!(
        c::CertifyCache, od::_OverdetCertState,
        @nospecialize(x::AbstractVector), @nospecialize(p), index::Int;
        level::Symbol, max_precision::Int, real_system::Bool, pre_refined::Bool
    )
    x̃ = Vector{ComplexF64}(x)
    all(isfinite, x̃) || return SolutionCertificate(index, x)
    x_is_ext = _is_ext_vec(x)
    p_is_ext = _is_ext_vec(p) || _needs_exact_acb_params(p)
    p_f64 = p === nothing ? nothing : (p_is_ext ? ComplexF64.(p) : p)
    x_cand::AbstractVector = x

    if !x_is_ext && !p_is_ext
        isnothing(p) || (c.pd .= p)
        if !pre_refined
            prev = Inf
            for k in 1:4
                jacobian_lu!(c, x̃, p) || break
                dd_residual!(c, x̃, p)
                LinearAlgebra.ldiv!(c.Δ, c.LU, c.u)
                nrm = _rel_step_norm(c.Δ, x̃; scale_floor = true)
                isfinite(nrm) || break
                if k == 1 && nrm > 0.05
                    copyto!(x̃, x)
                    break
                end
                k > 1 && nrm > prev && break
                x̃ .-= c.Δ
                nrm ≤ 1.0e-12 && break
                prev = nrm
            end
        end
        ModelKit.evaluate_and_jacobian!(c.u, c.U, c.F, x̃, p)
        _fill_row_scale!(od.row_scale, c.U, x̃)
        dd_residual!(c, x̃, p)
        if _max_scaled_residual(c.u, od.row_scale) > 1.0e-2
            if level === :full && (@cold _overdet_dd_polish!(c, od, x, p)::Bool)
                x̃ .= ComplexF64.(od.xd_work)
                ModelKit.evaluate_and_jacobian!(c.u, c.U, c.F, x̃, p)
                _fill_row_scale!(od.row_scale, c.U, x̃)
                ModelKit.evaluate!(od.ud_work, c.F, od.xd_work, isnothing(p) ? nothing : c.pd)
                _max_scaled_residual(od.ud_work, od.row_scale) ≤ 1.0e-2 || return SolutionCertificate(index, x)
                x_cand = od.xd_work
            else
                return SolutionCertificate(index, x)
            end
        else
            x_cand = x̃
        end
    else
        ModelKit.evaluate_and_jacobian!(c.u, c.U, c.F, x̃, p_f64)
        _fill_row_scale!(od.row_scale, c.U, x̃)
    end

    if isempty(od.default_basis)
        S0 = _select_row_basis!(od, c.U)
        isempty(S0) && return SolutionCertificate(index, x)
        od.default_basis = copy(S0)
    end
    S0 = od.default_basis
    if !x_is_ext && !p_is_ext
        st0, cert0 = _overdet_try_basis!(
            c, od, S0, x_cand, x̃, x, p, index,
            :mild, max_precision, real_system
        )
        (st0 === :ok || st0 === :rejected) && return cert0
    end
    S_opt = _select_row_basis!(od, c.U)
    if !isempty(S_opt) && S_opt != S0
        st_opt, cert_opt = _overdet_try_basis!(
            c, od, S_opt, x_cand, x̃, x, p, index,
            level, max_precision, real_system
        )
        (st_opt === :ok || st_opt === :rejected) && return cert_opt
    end
    if level === :full || x_is_ext || p_is_ext
        st_f, cert_f = _overdet_try_basis!(
            c, od, S0, x_cand, x̃, x, p, index,
            level, max_precision, real_system
        )
        st_f !== :failed && return cert_f
        strong = _select_row_basis!(od, c.U; relative_cut = sqrt(eps(Float64)))
        if !isempty(strong) && strong != S0 && strong != S_opt
            st, cert = _overdet_try_basis!(
                c, od, strong, x_cand, x̃, x, p, index,
                level, max_precision, real_system
            )
            st === :ok && return cert
        end
    end
    SolutionCertificate(index, x)
end

@inline function _make_f64_cert(c::CertifyCache, index::Int, real::Bool, x̃::AbstractVector{ComplexF64})
    uniq = CDisk[CDisk(x̃[i], c.ε[i]) for i in eachindex(x̃)]
    return SolutionCertificate(index, true, real, 53, ComplexF64[b.m for b in c.x₁], copy(c.x₁), uniq)
end

# Fast first pass for a square witness projection. A full slice evaluator
# already exists for the residual checks. Its overdetermined workspace also
# holds a square Jacobian and LU, so this needs no new evaluation program.
function _projected_certificate!(c::CertifyCache, x, p, R, i, real_system)
    od = c.overdet::_OverdetCertState
    all(isfinite, x) || return nothing
    ModelKit.evaluate_and_jacobian!(c.u, c.U, c.F, x, p)
    _select_cert_rows!(od.U_sub, c.U, R)
    factorize!(od.lu_sub, od.U_sub)
    LinearAlgebra.issuccess(od.lu_sub) || return nothing
    _select_cert_rows!(c.e, c.u, R)
    LinearAlgebra.ldiv!(c.Δ, od.lu_sub, c.e)
    all(j -> abs(c.Δ[j]) <= 1.0e-10 * max(1.0, abs(x[j])), eachindex(x)) || return nothing
    _certify_inverse!(c, od.lu_sub)
    all(isfinite, c.C) || return nothing
    ok, real = ball_krawczyk!(c, x, p, real_system; S = R)
    ok || return nothing
    return _with_candidate(_make_f64_cert(c, i, real, x), x)
end

@native_nospecializeinfer @noinline function _certify_overdet_dispatch!(
        c::CertifyCache,
        od::_OverdetCertState, @nospecialize(x::AbstractVector), @nospecialize(p), index::Int,
        level::Symbol, max_precision::Int, real_system::Bool, pre_refined::Bool
    )::SolutionCertificate
    _certify_overdetermined!(c, od, x, p, index; level, max_precision, real_system, pre_refined)
end

@native_nospecializeinfer @noinline function _certify_endpoint_ext!(
        c::CertifyCache,
        @nospecialize(x::AbstractVector), x̃::Vector{ComplexF64}, @nospecialize(p), index::Int,
        level::Symbol, max_precision::Int, real_system::Bool
    )::SolutionCertificate
    p_is_ext = _needs_exact_acb_params(p)
    if !p_is_ext && jacobian_lu!(c, x̃, p) &&
            (_certify_inverse!(c, c.LU); all(isfinite, c.C))
        certified, real = ball_krawczyk!(c, x̃, p, real_system)
        certified || ((certified, real) = ball_krawczyk!(c, x̃, p, real_system; residual = :double_double))
        certified && return _make_f64_cert(c, index, real, x̃)
    end
    (WASM_BUILD || level !== :full) && return SolutionCertificate(index, x)
    is_qd = _is_qd_vec(x) || _is_qd_vec(p)
    start_prec = is_qd ? 256 : 128
    max_prec = max(max_precision, is_qd ? 512 : 256)
    certified, real, prec, enc, uniq, arb_enc, arb_uniq =
        arb_certify!(
        c, x, p, real_system, max_prec;
        has_f64_C = false, start_precision = start_prec
    )
    certified || return SolutionCertificate(index, x)
    SolutionCertificate(
        index, true, real, prec, ComplexF64[b.m for b in enc], enc, uniq,
        arb_enc, arb_uniq
    )
end

@native_nospecializeinfer @noinline function _certify_endpoint_arb!(
        c::CertifyCache,
        work::Vector{ComplexF64}, @nospecialize(x::AbstractVector), @nospecialize(p),
        index::Int, real_system::Bool, max_precision::Int, ok_ref::Bool
    )::SolutionCertificate
    WASM_BUILD && return SolutionCertificate(index, x)
    certified, real, prec, enc, uniq, arb_enc, arb_uniq =
        arb_certify!(c, work, p, real_system, max_precision; has_f64_C = ok_ref)
    if !certified && ok_ref
        certified, real, prec, enc, uniq, arb_enc, arb_uniq =
            arb_certify!(
            c, Vector{ComplexF64}(x), p,
            real_system, max_precision; has_f64_C = false
        )
    end
    certified || return SolutionCertificate(index, x)
    SolutionCertificate(index, true, real, prec, ComplexF64[b.m for b in enc], enc, uniq, arb_enc, arb_uniq)
end

@inline function _matrix_opnorm1(A::Matrix{Float64})
    m, n = size(A)
    anorm = 0.0
    @inbounds for j in 1:n
        col = 0.0
        @simd for i in 1:m
            col += A[i, j]
        end
        col > anorm && (anorm = col)
    end
    return anorm
end

function _certify_endpoint_f64!(
        c::CertifyCache,
        x::Vector{ComplexF64},
        p::Union{Nothing, Vector{ComplexF64}},
        index::Int,
        level::Symbol,
        max_precision::Int,
        real_system::Bool,
        pre_refined::Bool,
        refine_solution::Bool,
        reuse_lu::SolverLU = c.LU,
        has_reuse_lu::Bool = false,
    )::SolutionCertificate
    c.last_residual = NaN
    c.last_cond = NaN
    c.last_cert_schur = false
    if c.overdet !== nothing
        return @cold _certify_overdet_dispatch!(
            c, c.overdet::_OverdetCertState,
            x, p, index, level, max_precision, real_system, pre_refined || !refine_solution
        )::SolutionCertificate
    end
    all(isfinite, x) || return SolutionCertificate(index, x)
    # When the caller just refined `x` at the exact target system, reuse its factored
    # `SolverLU` to form `C ≈ J(x)⁻¹` directly without re-evaluating `F+J` and refactoring.
    # Any stale-factor failure falls through transparently to fresh `jacobian_lu!`.
    if (pre_refined || !refine_solution) && has_reuse_lu &&
            LA.compatible_solver_lu(reuse_lu, c.LU)
        if c.schur_work !== nothing
            rc = @cold _schur_certify_f64_code!(c, reuse_lu, x, p, real_system)::Int
            rc != 0 && return _make_f64_cert(c, index, rc == 2, x)
        end
        _certify_inverse!(c, reuse_lu)
        if all(isfinite, c.C)
            certified, real = ball_krawczyk!(c, x, p, real_system)
            if certified
                # `certification_system(c.F)` is `exact_system(c.F)` (identical values, exact literals),
                # so `c.rb[i].m` and `c.Ja` give the exact target residual and ‖J(x)‖₁.
                res = 0.0
                @inbounds for i in eachindex(c.rb)
                    a = abs(c.rb[i].m)
                    a > res && (res = a)
                end
                c.last_residual = res
                c.last_cond = max(1.0, _matrix_opnorm1(c.Ja) * _matrix_opnorm1(c.Ca))
                return _make_f64_cert(c, index, real, x)
            end
        end
    end
    fast_ok = false
    if jacobian_lu!(c, x, p)
        if pre_refined || !refine_solution
            fast_ok = true
        else
            LinearAlgebra.ldiv!(c.Δ, c.LU, c.u)
            fast_ok = all(isfinite, c.Δ) &&
                all(i -> abs(c.Δ[i]) <= 1.0e-10 * max(1.0, abs(x[i])), eachindex(x))
        end
        if fast_ok && c.schur_work !== nothing
            rc = @cold _schur_certify_f64_code!(c, c.LU, x, p, real_system)::Int
            rc != 0 && return _make_f64_cert(c, index, rc == 2, x)
        end
        if fast_ok && (_certify_inverse!(c, c.LU); all(isfinite, c.C))
            certified, real = ball_krawczyk!(c, x, p, real_system)
            if certified
                c.last_residual = maximum(abs, c.u; init = 0.0)
                if all(isfinite, c.U)
                    c.last_cond = max(1.0, _matrix_opnorm1(c.Ja) * _matrix_opnorm1(c.Ca))
                end
                return _make_f64_cert(c, index, real, x)
            end
        end
    end
    work = copy(x)
    ok_ref = refine_solution && refine!(c, work, p)
    if ok_ref
        certified, real = ball_krawczyk!(c, work, p, real_system)
        certified || ((certified, real) = ball_krawczyk!(c, work, p, real_system; residual = :double_double))
        certified && return _make_f64_cert(c, index, real, work)
    else
        copyto!(work, x)
    end
    (WASM_BUILD || level !== :full) && return SolutionCertificate(index, x)
    return @cold _certify_endpoint_arb!(
        c, work, x, p, index, real_system,
        max_precision, ok_ref
    )::SolutionCertificate
end

"""
    certify_endpoint!(cache, x, p, index; level = :full, max_precision = CERTIFY_MAX_PRECISION,
                      real_system)

Certify a single solution `x` of `cache.F(x; p) = 0`. See also [`certify`](@ref).
"""
@native_nospecializeinfer function certify_endpoint!(
        c::CertifyCache, @nospecialize(x::AbstractVector),
        @nospecialize(p), index::Int;
        level::Symbol = :full, max_precision::Int = CERTIFY_MAX_PRECISION,
        real_system::Bool = is_real_cert_system(c.F, p),
        pre_refined::Bool = false, refine_solution::Bool = true,
        @nospecialize(reuse_lu::Union{Nothing, SolverLU} = nothing)
    )::SolutionCertificate
    if x isa Vector{ComplexF64} && (p === nothing || p isa Vector{ComplexF64})
        has_reuse_lu = reuse_lu !== nothing
        lu_arg = has_reuse_lu ? (reuse_lu::SolverLU) : c.LU
        return _certify_endpoint_f64!(
            c, x, p, index, level, max_precision, real_system,
            pre_refined, refine_solution, lu_arg, has_reuse_lu
        )
    end
    if c.overdet !== nothing
        return @cold _certify_overdet_dispatch!(
            c, c.overdet::_OverdetCertState,
            x, p, index, level, max_precision, real_system, pre_refined || !refine_solution
        )::SolutionCertificate
    end
    x̃ = Vector{ComplexF64}(x)
    all(isfinite, x̃) || return SolutionCertificate(index, x)
    if _is_ext_vec(x) || _needs_exact_acb_params(p)
        return @cold _certify_endpoint_ext!(
            c, x, x̃, p, index, level,
            max_precision, real_system
        )::SolutionCertificate
    end
    return _certify_endpoint_f64!(
        c, x̃, p === nothing ? nothing : Vector{ComplexF64}(p),
        index, level, max_precision, real_system, pre_refined, refine_solution
    )
end

certifiable(F::ModelKit.InterpretedSystem) = F
certifiable(F) = nothing

"""
    certify(F, solutions, [p, certify_cache]; options...)
    certify(F, result, [p, certify_cache]; options...)

Attempt to certify that the given approximate `solutions` correspond to true solutions
of the polynomial system ``F(x;p)``. Also attempts to certify for each solution whether it
approximates a real solution. The certification is done using interval arithmetic and the
Krawczyk method[^Moo77]. Returns a [`CertificationResult`](@ref) which additionally returns
the number of distinct solutions. For more details see [^BRT20].

## Options

* `show_progress`: If `true` shows a progress bar of the certification process. By default, it is displayed on an interactive terminal.
* `max_precision`: The maximal accuracy (in bits) that is used in the certification process.
* `refine_solution = true`: Whether to refine the solutions with Newton's method before the certification.
* `summary = false`: If `true`, only the numbers are returned and not the certificates. See [`CertificationSummary`](@ref).
* `batch_size = 256`: The number of solutions that are certified together.
* `threading = true`: Enable multi-threading for the computation.
* `cache`: A [`CertificationCache`](@ref).

[^Moo77]: Moore, Ramon E. "A test for existence of solutions to nonlinear systems." SIAM Journal on Numerical Analysis 14.4 (1977): 611-615.
[^BRT20]: Breiding, P., Rose, K. and Timme, S. "Certifying zeros of polynomial systems using interval arithmetic." arXiv:2011.05000.
"""
function certify end

## Distinctness

# Outward-rounded interval of ℓ(z) = Σᵢ (aᵢ/sᵢ Re zᵢ + bᵢ/sᵢ Im zᵢ) over polydisk B.
function projection_interval(B::AbstractVector{CDisk}, a, b, s)
    n = length(B)
    c = R = S = 0.0
    @inbounds for i in 1:n
        ai, bi = a[i] / s[i], b[i] / s[i]
        t = muladd(ai, real(B[i].m), bi * imag(B[i].m))
        c += t
        S += abs(ai * real(B[i].m)) + abs(bi * imag(B[i].m))
        R = muladd(ai + bi, B[i].r, R)
    end
    γ = (2n + 4) * BALL_U
    rad = up(fma(γ, S, R) * (1 + γ))
    return prevfloat(c - rad), nextfloat(c + rad)
end

# Polydisks A and B are rigorously disjoint iff |A_i.m - B_i.m| > A_i.r + B_i.r for some i.
function disjoint(A::AbstractVector{CDisk}, B::AbstractVector{CDisk})
    @inbounds for i in eachindex(A)
        (isfinite(A[i]) && isfinite(B[i])) || continue
        disk_dist_down(A[i].m, B[i].m) > up(A[i].r + B[i].r) && return true
    end
    return false
end

# Polydisk A lies rigorously inside polydisk U iff |A_i.m - U_i.m| + A_i.r ≤ U_i.r for all i.
function inside(A::AbstractVector{CDisk}, U::AbstractVector{CDisk})
    @inbounds for i in eachindex(A)
        (isfinite(A[i]) && isfinite(U[i])) || return false
        up(disk_dist_up(A[i].m, U[i].m) + A[i].r) ≤ U[i].r || return false
    end
    return true
end

@noinline function _arb_disjoint(A::Arblib.AcbMatrix, B::Arblib.AcbMatrix)
    for i in 1:size(A, 1)
        Bool(Arblib.overlaps(A[i], B[i])) || return true
    end
    return false
end
@noinline function _arb_inside(A::Arblib.AcbMatrix, U::Arblib.AcbMatrix)
    for i in 1:size(A, 1)
        Bool(Arblib.contains(U[i], A[i])) || return false
    end
    return true
end

"""
    distinct_classes(certs) -> (classes, undecided)

Compute which certificates correspond to the same true solution. This is the case if the enclosure of one certificate is contained in the region of uniqueness of the
other. Here, `undecided` are the pairs of certificates that overlap, but for which neither equality nor distinctness could be proven.
"""
function distinct_classes(certs::AbstractVector{SolutionCertificate})
    if length(certs) >= 1024
        result = _indexed_classes(certs)
        isnothing(result) || return result
    end
    return _distinct_classes_sweep(certs)
end

function _distinct_classes_sweep(certs::AbstractVector{SolutionCertificate})
    N = length(certs)
    idx = [i for i in 1:N if certs[i].certified]
    classes = zeros(Int, N)
    undecided = Tuple{Int, Int}[]
    isempty(idx) && return classes, undecided
    n = length(certs[idx[1]].enclosure)
    a, b = projection_coefficients(n)
    s = map(1:n) do i
        v = sort!([abs(certs[k].solution[i]) for k in idx])
        m = v[(length(v) + 1) ÷ 2]
        m > 0 ? m : (v[end] > 0 ? v[end] : 1.0)
    end
    lo, hi = zeros(N), zeros(N)
    for k in idx
        lo[k], hi[k] = projection_interval(certs[k].enclosure, a, b, s)
    end
    parent = collect(1:N)
    candidates = Tuple{Int, Int}[]
    overlapping_pairs(idx, lo, hi) do i, j
        relation = _certificate_relation(certs[i], certs[j])
        if relation === :same
            uf_union!(parent, i, j)
        elseif relation === :undecided
            push!(candidates, (i, j))
        end
    end
    for k in idx
        classes[k] = uf_find(parent, k)
    end
    for (i, j) in candidates
        classes[i] == classes[j] || push!(undecided, (i, j))
    end
    return classes, undecided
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

# Refine a single certified endpoint at explicit Arb precision `prec` so overlapping
# `:undecided` pairs can be separated or merged rigorously.
@noinline function _refine_certificate_arb!(
        cc::CertifyCache, c::SolutionCertificate, @nospecialize(p),
        index::Int, prec::Int, real_system::Bool
    )
    WASM_BUILD && return SolutionCertificate(index, c.solution)
    x = c.arb_enclosure === nothing ? c.solution : _acb_mid_to_qd(c.arb_enclosure)
    if cc.overdet !== nothing
        return certify_endpoint!(cc, x, p, index; level = :full, max_precision = prec, real_system)
    end
    ok, real, bits, enc, uniq, arb_enc, arb_uniq = arb_certify!(
        cc, x, p, real_system, prec; has_f64_C = false, start_precision = prec
    )
    ok || return SolutionCertificate(index, c.solution)
    return SolutionCertificate(index, true, real, bits, [b.m for b in enc], enc, uniq, arb_enc, arb_uniq)
end

# Resolve a single overlapping `:undecided` pair by escalating Arb precision on both
# endpoints while verifying that each refined proof still refers to its original zero.
@noinline function _resolve_undecided_pair!(
        cc::CertifyCache, a::SolutionCertificate, b::SolutionCertificate,
        @nospecialize(p), real_system::Bool, max_precision::Int
    )
    WASM_BUILD && return (:undecided, a, b)
    limit = max(512, max_precision)
    prec = max(128, max(a.precision, b.precision) + 64)
    a_best, b_best = a, b
    while prec <= limit
        a_ref = _refine_certificate_arb!(cc, a_best, p, a.index, prec, real_system)
        b_ref = _refine_certificate_arb!(cc, b_best, p, b.index, prec, real_system)
        if is_certified(a_ref) && _certificate_relation(a_ref, a) === :same
            a_best = a_ref
        end
        if is_certified(b_ref) && _certificate_relation(b_ref, b) === :same
            b_best = b_ref
        end
        rel = _certificate_relation(a_best, b_best)
        rel === :undecided || return (rel, a_best, b_best)
        prec += 128
    end
    return (:undecided, a_best, b_best)
end

# Auto-tighten overlapping `:undecided` pairs in standalone `certify` results.
@noinline function _tighten_undecided_certificates!(
        cs::Vector{SolutionCertificate},
        undecided::Vector{Tuple{Int, Int}}, cc::CertifyCache, @nospecialize(p),
        real_system::Bool, max_precision::Int
    )
    WASM_BUILD && return distinct_classes(cs)
    limit = max(512, max_precision)
    classes = Int[]
    cur_undecided = undecided
    for step in 1:4
        isempty(cur_undecided) && break
        ids = BitSet(i for pair in cur_undecided for i in pair)
        improved = false
        for i in ids
            old = cs[i]
            prec = min(limit, max(128, old.precision + 64 * step))
            prec <= old.precision && continue
            refined = _refine_certificate_arb!(cc, old, p, i, prec, real_system)
            if is_certified(refined) && _certificate_relation(refined, old) === :same
                cs[i] = _with_candidate(refined, old.candidate)
                improved = true
            end
        end
        improved || break
        classes, cur_undecided = distinct_classes(cs)
    end
    return isempty(classes) ? distinct_classes(cs) : (classes, cur_undecided)
end

export ncomplex_certified, ndistinct_complex_certified
@noinline function _proven_nonreal(c::SolutionCertificate)
    is_certified(c) || return false
    isnothing(c.arb_enclosure) && return any(z -> abs(imag(z.m)) > z.r, c.enclosure)
    return any(z -> !Bool(Arblib.contains_zero(imag(z))), c.arb_enclosure)
end
"""
    ncomplex_certified(C)

Returns the number of certified solutions that are certified to be non-real.
"""
ncomplex_certified(R::CertificationResult) = count(_proven_nonreal, certificates(R))
"""
    ndistinct_complex_certified(C)

Returns the number of distinct certified solutions that are certified to be non-real.
"""
ndistinct_complex_certified(R::CertificationResult) =
    length(Set(R.classes[i] for i in eachindex(R.classes) if _proven_nonreal(R.certificates[i])))

@noinline function is_positive(c::SolutionCertificate, i::Integer)
    is_certified(c) && is_real(c) || return false
    if isnothing(c.arb_enclosure)
        z = c.enclosure[i]
        return real(z.m) > z.r
    end
    return Bool(Arblib.is_positive(real(c.arb_enclosure[i, 1])))
end
is_positive(c::SolutionCertificate) = is_certified(c) && is_real(c) &&
    all(i -> is_positive(c, i), eachindex(c.solution))

## Certificate accessors & display

export solution_candidate, initial_solution, certified_solution,
    certified_solution_interval, certified_solution_interval_after_krawczyk,
    solution_approximation, is_complex, distinct_certificates, distinct_solutions

"""
    solution_candidate(c::SolutionCertificate)

Returns the given provided solution candidate.
"""
solution_candidate(c::SolutionCertificate) = c.candidate

"""The same as [`solution_candidate`](@ref)."""
initial_solution(c::SolutionCertificate) = solution_candidate(c)
"""The same as [`certified_solution_interval`](@ref)."""
certified_solution(c::SolutionCertificate) = certified_solution_interval(c)

"""
    certified_solution_interval(c::SolutionCertificate)

Returns an `Arblib.AcbMatrix` representing a vector of complex intervals where a unique
zero of the system is contained in. Returns `nothing` if `is_certified(c)` is `false`.

If `Float64` was sufficient for the certification, the zero is unique in a product of disks. In this case, the intervals are the smallest rectangles that contain these disks.
"""
function certified_solution_interval(c::SolutionCertificate)
    is_certified(c) || return nothing
    isnothing(c.arb_uniqueness) || return c.arb_uniqueness
    return _interval_matrix(c.uniqueness, max(c.precision, 64))
end

"""
    certified_solution_interval_after_krawczyk(c::SolutionCertificate)

Returns an `Arblib.AcbMatrix` representing a vector of complex intervals where a unique
zero of the system is contained in.
This is the result of applying the Krawczyk operator to `certified_solution_interval(c)`. Returns `nothing` if `is_certified(c)` is `false`.
"""
function certified_solution_interval_after_krawczyk(c::SolutionCertificate)
    is_certified(c) || return nothing
    isnothing(c.arb_enclosure) || return c.arb_enclosure
    return _interval_matrix(c.enclosure, max(c.precision, 64))
end

function _interval_matrix(disks, prec)
    n = length(disks)
    v = _cball_to_acb!(AcbRefVector(n; prec), disks, Arblib.Mag())
    I = Arblib.AcbMatrix(n, 1; prec)
    for i in 1:n
        I[i, 1] = v[i]
    end
    return I
end

"""
    solution_approximation(c::SolutionCertificate)

If `is_certified(c)` is `true` this returns the midpoint of
[`certified_solution_interval_after_krawczyk`](@ref) as a `Vector{ComplexF64}`.
Returns `nothing` if `is_certified(c)` is `false`.
"""
function solution_approximation(c::SolutionCertificate)
    is_certified(c) || return nothing
    isnothing(c.arb_enclosure) || return vec(ComplexF64.(c.arb_enclosure))
    return ComplexF64[d.m for d in c.enclosure]
end

"""
    is_complex(c::SolutionCertificate)

Returns `true` if `c` certifies that the certified solution interval
contains a non-real complex zero of the system. If both `is_real(c)` and `is_complex(c)` are `false`, it could not be decided whether the zero is real.
"""
is_complex(c::SolutionCertificate) = _proven_nonreal(c)

"""
    distinct_certificates(C::CertificationResult)

Obtain the certificates corresponding to the determined distinct solution intervals.
"""
function distinct_certificates(C::CertificationResult)
    seen = Set{Int}()
    return [c for (c, k) in zip(C.certificates, C.classes) if k != 0 && !(k in seen) && (push!(seen, k); true)]
end

"""
    distinct_solutions(C::CertificationResult)

Obtain the solutions corresponding to the determined distinct solution intervals.
"""
function distinct_solutions(C::CertificationResult)::Vector{Vector{ComplexF64}}
    out = Vector{ComplexF64}[]
    for c in distinct_certificates(C)
        push!(out, solution_approximation(c)::Vector{ComplexF64})
    end
    return out
end

Base.show(io::IO, c::CertifyCache) = print(
    io, "CertificationCache(",
    size(c.F, 1), "×", size(c.F, 2), " system)"
)
