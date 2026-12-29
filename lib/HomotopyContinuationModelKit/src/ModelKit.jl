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
# choices in Julia's cache key. Check both `HomotopyContinuationModelKit` and
# the umbrella `HomotopyContinuation` UUID so existing `[preferences.HomotopyContinuation]`
# build configs remain effective. A direct include has no package UUID.
const _HC_UMBRELLA_UUID = Base.UUID("f213a82b-91d6-5c5d-acf7-10f1c761b327")
function _build_option(key::String, default)
    root = Base.moduleroot(@__MODULE__)
    Base.PkgId(root).uuid === nothing && return default
    val = Preferences.load_preference(root, key, nothing)
    val === nothing || return val
    return Preferences.load_preference(_HC_UMBRELLA_UUID, key, default)
end

const WASM_PROFILE = _build_option("wasm_profile", "native")::String
WASM_PROFILE in ("native", "wasm", "adaptive") ||
    throw(ArgumentError("wasm_profile must be native or wasm"))
const WASM_BUILD = WASM_PROFILE != "native"
const EXTENDED_TRACKING = true
const USE_LAPACK = !WASM_BUILD && _build_option("lapack", true)::Bool

# In native Julia, `Base.inferencebarrier` keeps cold paths out of hot specialization
# and pkgimage precompilation. WasmCodegen runs `juliac --trim=safe`, which rejects
# `Base.compilerbarrier(:type, ...)` as an unresolved dynamic call, so WASM_BUILD
# invokes the callee directly for static whole-program inference.
macro cold(ex)
    WASM_BUILD && return esc(ex)
    if ex isa Expr && ex.head === :(::) && ex.args[1] isa Expr && ex.args[1].head === :call
        call = ex.args[1]
        T = ex.args[2]
        return esc(:(Base.inferencebarrier($(call.args[1]))($(call.args[2:end]...))::$T))
    elseif ex isa Expr && ex.head === :call
        return esc(:(Base.inferencebarrier($(ex.args[1]))($(ex.args[2:end]...))))
    else
        error("@cold expects a call expression, got $ex")
    end
end

function _unwrap_nospecialize_arg(a)
    if a isa Expr && a.head === :macrocall && length(a.args) == 3 &&
            (a.args[1] === Symbol("@nospecialize") || a.args[1] == :(Base.@nospecialize))
        inner = a.args[3]
        return inner isa Expr && inner.head === :(=) ? Expr(:kw, inner.args...) : inner
    elseif a isa Expr && a.head === :parameters
        return Expr(:parameters, Any[_unwrap_nospecialize_arg(x) for x in a.args]...)
    end
    return a
end

function _strip_nospecialize_sig(sig)
    sig isa Expr || return sig
    if sig.head === :call
        return Expr(:call, sig.args[1], Any[_unwrap_nospecialize_arg(a) for a in sig.args[2:end]]...)
    elseif sig.head === :where
        return Expr(:where, _strip_nospecialize_sig(sig.args[1]), sig.args[2:end]...)
    elseif sig.head === :(::)
        return Expr(:(::), _strip_nospecialize_sig(sig.args[1]), sig.args[2])
    end
    return sig
end

function _strip_nospecialize_def(ex)
    ex isa Expr || return ex
    if ex.head === :macrocall && length(ex.args) == 3
        return Expr(:macrocall, ex.args[1], ex.args[2], _strip_nospecialize_def(ex.args[3]))
    elseif ex.head === :function && length(ex.args) == 2
        return Expr(:function, _strip_nospecialize_sig(ex.args[1]), ex.args[2])
    elseif ex.head === :(=) && length(ex.args) == 2 && ex.args[1] isa Expr &&
            ex.args[1].head in (:call, :where, :(::))
        return Expr(:(=), _strip_nospecialize_sig(ex.args[1]), ex.args[2])
    end
    return ex
end

# In native Julia, `Base.@nospecializeinfer` avoids JIT specialization bloat on wrapper
# functions. In closed-world Wasm compilation (`juliac --trim=safe`), erasing concrete
# argument types creates unresolved dynamic calls, so WASM_BUILD specializes normally.
macro native_nospecializeinfer(ex)
    return WASM_BUILD ? esc(_strip_nospecialize_def(ex)) : esc(:(Base.@nospecializeinfer $ex))
end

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

    # Scale each column and the right-hand side independently by powers of two.
    # This preserves the least-squares objective and avoids forming a reciprocal
    # that could overflow for a subnormal input.
    _mk_ldexp(z::ComplexF64, e) = complex(ldexp(real(z), e), ldexp(imag(z), e))
    function _mk_scale!(v)
        a = maximum(z -> max(abs(real(z)), abs(imag(z))), v; init = 0.0)
        iszero(a) && return 0
        shift = -exponent(a)
        if shift < 0
            # Keep small components normal when possible. Reserve headroom
            # for the Householder updates at the top of the Float64 range.
            limit = min(0, shift + exponent(floatmax(Float64)) - 8)
            for z in v, t in reim(z)
                iszero(t) && continue
                shift = clamp(exponent(floatmin(Float64)) - exponent(t), shift, limit)
            end
        end
        iszero(shift) && return 0
        v .= _mk_ldexp.(v, shift)
        shift
    end

    function _mk_ls_factor(A::AbstractMatrix{ComplexF64})
        m, n = size(A)
        m >= n || throw(DimensionMismatch("expected a square or tall matrix"))
        B = Matrix(A)
        shifts = [_mk_scale!(col) for col in eachcol(B)]
        # Non-strided storage selects Julia's generic Householder QR.
        F = LinearAlgebra.qr!(_MKJuliaMatrix(copy(B)))
        (; F, B, shifts)
    end

    # Apply the reflectors and solve R x = Q' b explicitly. The generic QR
    # backslash also compiles a LAPACK branch for wide matrices.
    function _mk_qr_solve!(F, rhs)
        n = size(F, 2)
        LinearAlgebra.lmul!(F.Q', rhs)
        resize!(rhs, n)
        LinearAlgebra.ldiv!(LinearAlgebra.UpperTriangular(view(F.factors, 1:n, :)), rhs)
    end

    function _mk_ls_solve(qr, b::AbstractVector{ComplexF64})
        (; F, B, shifts) = qr
        rhs = Vector(b)
        shift = _mk_scale!(rhs)
        x = _mk_qr_solve!(F, copy(rhs))

        # Nearly parallel rows amplify rounding errors enough to change which
        # equations belong to a circuit. Refine once with a double-double residual.
        for i in eachindex(rhs)
            r = ComplexDF64(rhs[i])
            for j in eachindex(x)
                r -= ComplexDF64(B[i, j]) * ComplexDF64(x[j])
            end
            rhs[i] = ComplexF64(r)
        end
        x .+= _mk_qr_solve!(F, rhs)
        for j in eachindex(x)
            x[j] = _mk_ldexp(x[j], shifts[j] - shift)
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
include("./model_kit/instruction_planner.jl")
include("./model_kit/kernel_codegen.jl")
include("./model_kit/kernels.jl")
include("./model_kit/taylor_model.jl")
include("./model_kit/directional_ad.jl")
include("./model_kit/analysis.jl")
include("./model_kit/abstract_system_homotopy.jl")
include("./model_kit/interpreted_system.jl")
include("./model_kit/affine_composition.jl")
include("./model_kit/interpreted_homotopy.jl")

# Package-internal ModelKit API (unexported; non-underscore bindings used across submodules)
const disk_dist_up = _disk_dist_up
const disk_dist_down = _disk_dist_down
const quick_evaluator = _quick_evaluator
const with_exact_program = _with_exact_program
const dag_node = _node
const expr_from_id = _expr_from_id
const current_arena = _current_arena
const mp_variables = _mp_variables
const XCONSTS_DD = _XCONSTS_DD
const finish_instruction_sequence! = _finish_instruction_sequence!
const arb_from_dd_exact = _arb_from_dd_exact
const acb_from_exact = _acb_from_exact
const acb_sub = _acb_sub
const set_acb_dd! = _set_acb_dd!
const set_acb_real_const! = _set_acb_real_const!
const tm_copy = _tm_copy
const tm_inv = _tm_inv
const tm_mul = _tm_mul
const tm_mag = _tm_mag
const appended_evaluator = _appended_evaluator
const affine_evaluator = _affine_evaluator
const arc_predict! = _arc_predict!
const predictor_tape = _predictor_tape
const extract_jacobian! = _extract_jacobian!
const matches_parameter_degrees = _matches_parameter_degrees
const dd_sum = _dd_sum
const dd_prod_add = _dd_prod_add
const dd_start = _dd_start
const dd_finish = _dd_finish
const vdiv = _vdiv
const vneg = _vneg
const pack_cvec = _pack_cvec

end # module
