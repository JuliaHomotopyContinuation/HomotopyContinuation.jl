module ModelKit

export @var,
    @unique_var,
    AbstractSystem,
    AbstractHomotopy,
    Expression,
    Variable,
    Symbolic,
    DAGBuilder,
    DirectionalEvaluator,
    let_var!,
    definitions,
    inline_defs,
    Interpreter,
    System,
    SystemAnalysis,
    InterpretedSystem,
    Homotopy,
    InterpretedHomotopy,
    TornSystem,
    TornElimination,
    MatroidSquaring,
    TaylorVector,
    TruncatedTaylorSeries,
    analyze_system,
    arena_stats,
    coefficients,
    coeffs_as_dense_poly,
    compose,
    dag_node_count,
    dag_prod,
    dag_sum,
    deflate_system,
    dehomogenize,
    degree,
    degrees,
    differentiate,
    dense_poly,
    evaluate,
    evaluate!,
    evaluate_and_jacobian!,
    exact_system,
    expand,
    exponents_coefficients,
    expressions,
    get_num_den,
    homogenize,
    horner,
    interpreter,
    is_number,
    is_polynomial,
    is_homogeneous,
    jacobian,
    jacobian!,
    jvp!,
    mahajan_vinay_det,
    matroid_circuit_squaring,
    multi_degrees,
    parameters,
    nparameters,
    nvariables,
    monomials,
    optimize,
    poly_from_exponents_coefficients,
    rationalize_literals,
    reconstruct,
    subs,
    sub_system,
    symbolic_adjugate,
    symbolic_det,
    symbolic_gradient,
    rand_poly,
    taylor!,
    tear,
    to_dict,
    to_number,
    unique_variable,
    variables,
    variable_groups,
    vectors,
    vjp!,
    with_arena

# Companion-package extension interface
public WASM_PROFILE, WASM_BUILD, EXTENDED_TRACKING, USE_LAPACK,
    ComplexDF64, ComplexQD, ComplexVec, ComplexVec8,
    dd_complex, dd_limbs, dd_submul_limbs, op_muladd,
    worker_system, certification_system,
    BALL_U, CDisk, DDDisk, TaylorModel3,
    up, down, l1, abs_up, abs_down, dd_abs_down,
    disk_mag, dddisk_mag, disk_dist_up, disk_dist_down, mul_01,
    arb_tm_interpreter, eval_tm_at, eval_tm_range_centered,
    _quick_evaluator

import MultiFloats
using MultiFloats: Float64x2, Float64x4
import Preferences

# Build profile preferences. Check this module's UUID first and fall back to
# the HomotopyContinuation umbrella UUID so wasm/*/Project.toml preferences
# apply cleanly even after ModelKit is extracted into its own subpackage.
const _HC_UMBRELLA_UUID = Base.UUID("f213a82b-91d6-5c5d-acf7-10f1c761b327")
function _build_option(key::String, default)
    pkg_uuid = Base.PkgId(@__MODULE__).uuid
    if pkg_uuid !== nothing
        v = Preferences.load_preference(pkg_uuid, key, nothing)
        v !== nothing && return v
    end
    if pkg_uuid != _HC_UMBRELLA_UUID
        v = Preferences.load_preference(_HC_UMBRELLA_UUID, key, nothing)
        v !== nothing && return v
    end
    return default
end

const WASM_PROFILE = _build_option("wasm_profile", "native")::String
WASM_PROFILE in ("native", "float64", "adaptive") ||
    throw(ArgumentError("wasm_profile must be native, float64 or adaptive"))
const WASM_BUILD = WASM_PROFILE != "native"
const EXTENDED_TRACKING = WASM_PROFILE != "float64"
const USE_LAPACK = !WASM_BUILD && _build_option("lapack", true)::Bool

# Extended precision for on-demand evaluation (double-double and quad-double).
const ComplexDF64 = Complex{Float64x2}
const ComplexQD = Complex{Float64x4}

import Arblib: Arblib, Acb, AcbRef, AcbRefVector
import LinearAlgebra
import Serialization
import MultivariatePolynomials:
    MultivariatePolynomials,
    coefficients,
    degree,
    differentiate,
    nvariables,
    monomials,
    subs,
    variables
const MP = MultivariatePolynomials

@static if USE_LAPACK
    _mk_dense_det(A) = LinearAlgebra.det(A)
    _mk_ls_factor(A) = LinearAlgebra.qr(A)
    _mk_ls_solve(F, b) = F \ b
else
    struct _MKJuliaMatrix{T} <: AbstractMatrix{T}
        data::Matrix{T}
    end
    Base.size(A::_MKJuliaMatrix) = size(A.data)
    Base.IndexStyle(::Type{<:_MKJuliaMatrix}) = IndexLinear()
    Base.@propagate_inbounds Base.getindex(A::_MKJuliaMatrix, i::Int) = A.data[i]
    Base.@propagate_inbounds Base.setindex!(A::_MKJuliaMatrix, v, i::Int) = (A.data[i] = v)
    _mk_dense_det(A) = LinearAlgebra.det(LinearAlgebra.lu!(_MKJuliaMatrix(Matrix(A)); check = false))

    function _mk_ls_factor(A::AbstractMatrix{ComplexF64})
        _, n = size(A)
        Q = Matrix{ComplexF64}(A)
        R = zeros(ComplexF64, n, n)
        @inbounds for j in 1:n
            q = @view Q[:, j]
            for _ in 1:2
                for i in 1:(j - 1)
                    qi = @view Q[:, i]
                    r_ij = LinearAlgebra.dot(qi, q)
                    R[i, j] += r_ij
                    @. q -= r_ij * qi
                end
            end
            r_jj = LinearAlgebra.norm(q)
            R[j, j] = r_jj
            r_jj > 0 && (q ./= r_jj)
        end
        (Q, R)
    end
    function _mk_ls_solve(QR::Tuple{Matrix{ComplexF64}, Matrix{ComplexF64}}, b::AbstractVector{ComplexF64})
        Q, R = QR
        n = size(R, 1)
        rhs = Q' * b
        x = zeros(ComplexF64, n)
        @inbounds for i in n:-1:1
            s = rhs[i]
            for j in (i + 1):n
                s -= R[i, j] * x[j]
            end
            d = R[i, i]
            d == 0 && throw(LinearAlgebra.SingularException(i))
            x[i] = s / d
        end
        x
    end
end

include("./model_kit/numbers.jl")
include("./model_kit/dag.jl")
include("./model_kit/polynomial.jl")
include("./model_kit/differentiate.jl")
include("./model_kit/system.jl")
include("./model_kit/operations.jl")
include("./model_kit/complex_dd.jl")
include("./model_kit/complex_qd.jl")
include("./model_kit/complex_extended.jl")
include("./model_kit/simd_batch.jl")
include("./model_kit/extended_transcendental.jl")
include("./model_kit/intermediate_representation.jl")
include("./model_kit/horner.jl")
include("./model_kit/taylor.jl")
include("./model_kit/acb.jl")
include("./model_kit/disk_ball.jl")
include("./model_kit/instruction_sequence.jl")
include("./model_kit/instruction_interpreter.jl")
include("./model_kit/taylor_model.jl")
include("./model_kit/directional_ad.jl")
include("./model_kit/analysis.jl")
include("./model_kit/abstract_system_homotopy.jl")
include("./model_kit/interpreted_system.jl")
include("./model_kit/interpreted_homotopy.jl")

end # module
