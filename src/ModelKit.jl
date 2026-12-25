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

import MultiFloats
using MultiFloats: Float64x2, Float64x4
import Preferences

# Keep the browser settings in the build projects. Preferences records these
# choices in Julia's cache key. A direct include has no package UUID.
function _build_option(key::String, default)
    root = Base.moduleroot(@__MODULE__)
    Base.PkgId(root).uuid === nothing && return default
    Preferences.load_preference(root, key, default)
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
        m, n = size(A)
        Q = Matrix{ComplexF64}(A)
        R = zeros(ComplexF64, n, n)
        @inbounds for j = 1:n
            for _ = 1:2
                for i = 1:j-1
                    r_ij = zero(ComplexF64)
                    for k = 1:m
                        r_ij += conj(Q[k, i]) * Q[k, j]
                    end
                    R[i, j] += r_ij
                    for k = 1:m
                        Q[k, j] -= r_ij * Q[k, i]
                    end
                end
            end
            mmax = 0.0
            for k = 1:m
                z = Q[k, j]
                a = max(abs(real(z)), abs(imag(z)))
                a > mmax && (mmax = a)
            end
            if mmax > 0.0 && isfinite(mmax)
                inv_m = inv(mmax)
                s2 = 0.0
                for k = 1:m
                    z = Q[k, j] * inv_m
                    s2 += abs2(z)
                end
                r_jj = mmax * sqrt(s2)
                R[j, j] = r_jj
                inv_r = inv(r_jj)
                for k = 1:m
                    Q[k, j] *= inv_r
                end
            else
                R[j, j] = mmax
            end
        end
        (Q, R)
    end
    function _mk_ls_solve(QR::Tuple{Matrix{ComplexF64},Matrix{ComplexF64}}, b::AbstractVector{ComplexF64})
        Q, R = QR
        m, n = size(Q)
        rhs = Vector{ComplexF64}(undef, n)
        @inbounds for i = 1:n
            s = zero(ComplexF64)
            for k = 1:m
                s += conj(Q[k, i]) * b[k]
            end
            rhs[i] = s
        end
        x = zeros(ComplexF64, n)
        @inbounds for i = n:-1:1
            s = rhs[i]
            for j = i+1:n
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
include("./model_kit/affine_composition.jl")
include("./model_kit/interpreted_homotopy.jl")

end # module
