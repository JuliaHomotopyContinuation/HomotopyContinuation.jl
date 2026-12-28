# More op ideas:
# eucl_sqr = (a - b) ^ 2
# inv_sqr = a ^ - 2

@enum OpType begin
    # Arity 0
    OP_STOP

    # Arity 1
    OP_CB # a ^ 3 TODO
    OP_ACOS # cos^-1(a)
    OP_ASIN # sin^-1(a)
    OP_COS # cos(a)
    OP_COSH # cosh(a)
    OP_EXP # e^a
    OP_INV # 1 / a
    OP_INVSQR # 1 / a^2
    OP_LOG # log(a)
    OP_NEG # -a
    OP_SIN # sin(a)
    OP_SINH # sinh(a)
    OP_SQR # a ^ 2
    OP_SQRT # √(a)
    OP_TAN # tan(a)
    OP_TANH # tanh(a)
    OP_ATAN # atan(a)
    OP_ASINH # asinh(a)
    OP_ACOSH # acosh(a)
    OP_ATANH # atanh(a)
    OP_CBRT # cbrt(a)
    OP_LOG1P # log1p(a)
    OP_EXPM1 # expm1(a)
    OP_IDENTITY # a

    # Arity 2
    OP_ADD # a + b
    OP_DIV # a / b
    OP_MUL # a * b
    OP_SUB # a - b

    OP_POW_INT # a ^ p where p isa Integer
    OP_POW # a ^ b where b isa Number

    # Arity 3
    OP_ADD3 # a + b + c
    OP_MUL3 # a * b * c
    OP_MULADD # a * b + c
    OP_MULSUB # a * b - c
    OP_SUBMUL # c - a * b

    # Arity 4
    OP_ADD4 # a + b + c + d
    OP_MUL4 # a * b * c * d
    OP_MULMULADD # a * b + c * d
    OP_MULMULSUB # a * b - c * d
end

const _OP_SPEC = (
    (OP_STOP, 0, :op_stop),
    (OP_CB, 1, :op_cb), (OP_ACOS, 1, :op_acos), (OP_ASIN, 1, :op_asin),
    (OP_COS, 1, :op_cos), (OP_COSH, 1, :op_cosh), (OP_EXP, 1, :op_exp),
    (OP_INV, 1, :op_inv), (OP_INVSQR, 1, :op_invsqr), (OP_LOG, 1, :op_log),
    (OP_NEG, 1, :op_neg), (OP_SIN, 1, :op_sin), (OP_SINH, 1, :op_sinh),
    (OP_SQR, 1, :op_sqr), (OP_SQRT, 1, :op_sqrt), (OP_TAN, 1, :op_tan),
    (OP_TANH, 1, :op_tanh), (OP_ATAN, 1, :op_atan), (OP_ASINH, 1, :op_asinh),
    (OP_ACOSH, 1, :op_acosh), (OP_ATANH, 1, :op_atanh), (OP_CBRT, 1, :op_cbrt),
    (OP_LOG1P, 1, :op_log1p), (OP_EXPM1, 1, :op_expm1), (OP_IDENTITY, 1, :op_identity),
    (OP_ADD, 2, :op_add), (OP_DIV, 2, :op_div), (OP_MUL, 2, :op_mul),
    (OP_SUB, 2, :op_sub), (OP_POW_INT, 2, :op_pow_int), (OP_POW, 2, :op_pow),
    (OP_ADD3, 3, :op_add3), (OP_MUL3, 3, :op_mul3), (OP_MULADD, 3, :op_muladd),
    (OP_MULSUB, 3, :op_mulsub), (OP_SUBMUL, 3, :op_submul),
    (OP_ADD4, 4, :op_add4), (OP_MUL4, 4, :op_mul4),
    (OP_MULMULADD, 4, :op_mulmuladd), (OP_MULMULSUB, 4, :op_mulmulsub),
)
const _OP_ARITY = (
    0,
    1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
    2, 2, 2, 2, 2, 2,
    3, 3, 3, 3, 3,
    4, 4, 4, 4,
)
const _OP_CALL = (
    :op_stop,
    :op_cb, :op_acos, :op_asin,
    :op_cos, :op_cosh, :op_exp,
    :op_inv, :op_invsqr, :op_log,
    :op_neg, :op_sin, :op_sinh,
    :op_sqr, :op_sqrt, :op_tan,
    :op_tanh, :op_atan, :op_asinh,
    :op_acosh, :op_atanh, :op_cbrt,
    :op_log1p, :op_expm1, :op_identity,
    :op_add, :op_div, :op_mul,
    :op_sub, :op_pow_int, :op_pow,
    :op_add3, :op_mul3, :op_muladd,
    :op_mulsub, :op_submul,
    :op_add4, :op_mul4,
    :op_mulmuladd, :op_mulmulsub,
)

@inline arity(op::OpType) = @inbounds _OP_ARITY[Int(op) + 1]
@inline op_call(op::OpType) = @inbounds _OP_CALL[Int(op) + 1]

@inline should_use_index_not_reference(op::OpType, index::Integer) =
    op === OP_POW_INT && index == 2


# arity 0
op_stop() = nothing
# arity 1
op_acos(x) = acos(x)
op_asin(x) = asin(x)

# Generic fallback: 2 complex multiplications (8 real muls)
op_cb(x) = x * x * x
# Specialized for Complex: use op_sqr (2 real muls via Karatsuba) + 1 complex mul (4 real muls) = 6 real muls total
@inline function op_cb(z::Complex)
    x, y = reim(z)
    a = (x + y) * (x - y)   # real part of z²
    b = (x + x) * y          # imag part of z²
    return Complex(a * x - b * y, a * y + b * x)
end

@inline function op_sqr(z::Complex)
    x, y = reim(z)
    return Complex((x + y) * (x - y), (x + x) * y)
end
op_cos(x) = cos(x)
op_cosh(x) = cosh(x)
op_exp(x) = exp(x)
op_identity(x) = identity(x)
@inline _in_fast_inv_window(d::Float64) = 0x1p-996 <= d < 0x1p996
@noinline _op_inv_slow(x::ComplexF64) = inv(x)
@noinline _op_div_slow(a::ComplexF64, b::ComplexF64) = a / b
op_inv(x) = inv(x)
@inline function op_inv(x::ComplexF64)
    a, b = reim(x)
    d = muladd(a, a, b * b)
    if _in_fast_inv_window(d)
        return ComplexF64(a / d, -b / d)
    end
    return _op_inv_slow(x)
end
op_inv(x::Complex) = inv(x)
op_invsqr(x) = op_sqr(op_inv(x))
op_log(x) = log(x)
op_neg(x) = -x
op_sin(x) = sin(x)
op_sincos(x) = sincos(x)
op_sinh(x) = sinh(x)
op_sqr(x) = x * x
op_sqrt(x) = sqrt(x)
op_tan(x) = tan(x)
op_tanh(x) = tanh(x)
op_atan(x) = atan(x)
op_asinh(x) = asinh(x)
op_acosh(x) = acosh(x)
op_atanh(x) = atanh(x)
op_cbrt(x) = cbrt(x)
@inline op_cbrt(z::Complex) = _dag_cbrt(z)
op_log1p(x) = log1p(x)
op_expm1(x) = expm1(x)

# arity 2
op_add(a, b) = a + b
op_div(a, b) = a / b
@inline function op_div(a::ComplexF64, b::ComplexF64)
    br, bi = reim(b)
    d = muladd(br, br, bi * bi)
    if _in_fast_inv_window(d)
        inv_d = inv(d)
        ir, ii = br * inv_d, -bi * inv_d
        ar, ai = reim(a)
        return ComplexF64(muladd(ar, ir, -ai * ii), muladd(ar, ii, ai * ir))
    end
    return _op_div_slow(a, b)
end
op_mul(a, b) = a * b
op_sub(a, b) = a - b

function op_pow_int(x, p::Integer)
    p == 0 && return one(x)
    return p > 0 ? Base.power_by_squaring(x, p) : Base.power_by_squaring(op_inv(x), -Int64(p))
end
op_pow(x, y) = x^y

# arity 3
@inline op_add3(x, y, z) = x + y + z
@inline op_mul3(x, y, z) = x * y * z
# Generic: plain multiply-add
@inline op_muladd(x, y, z) = x * y + z
# For real floats, use muladd which maps to a hardware FMA instruction when available
@inline op_muladd(x::T, y::T, z::T) where {T <: AbstractFloat} = muladd(x, y, z)
@inline op_mulsub(x, y, z) = x * y - z
@inline op_submul(x, y, z) = z - x * y

# arity 4
@inline op_add4(a, b, c, d) = a + b + c + d
@inline op_mul4(a, b, c, d) = a * b * c * d
@inline op_mulmuladd(a, b, c, d) = a * b + c * d
@inline op_mulmulsub(a, b, c, d) = a * b - c * d

# Out-of-line kernels for heap-allocating arbitrary-precision GMP/MPFR types: each op costs
# ~100–2000 ns of GMP/MPFR work, so a ~1 ns call avoids huge GC-root/allocation IR bloat
# inside multi-op interpreter, Taylor, and directional-AD switches.
for T in (BigInt, BigFloat, Rational{BigInt}, Complex{BigInt}, Complex{BigFloat}, Complex{Rational{BigInt}})
    sqr_body = T <: Complex ?
        :(
            begin
                a, b = reim(x); Complex((a + b) * (a - b), (a + a) * b)
            end
        ) : :(x * x)
    @eval begin
        @noinline op_neg(x::$T) = -x
        @noinline op_sqr(x::$T) = $sqr_body
        @noinline op_cb(x::$T) = op_mul(op_sqr(x), x)
        @noinline op_inv(x::$T) = inv(x)
        @noinline op_invsqr(x::$T) = op_sqr(inv(x))
        @noinline op_add(a::$T, b::$T) = a + b
        @noinline op_sub(a::$T, b::$T) = a - b
        @noinline op_mul(a::$T, b::$T) = a * b
        @noinline op_div(a::$T, b::$T) = a / b
        @noinline op_pow_int(x::$T, p::Integer) =
            p > 0 ? Base.power_by_squaring(x, p) : inv(Base.power_by_squaring(x, -p))
        @noinline op_pow(x::$T, y::$T) = x^y
        @noinline op_add3(a::$T, b::$T, c::$T) = a + b + c
        @noinline op_mul3(a::$T, b::$T, c::$T) = a * b * c
        @noinline op_muladd(a::$T, b::$T, c::$T) = a * b + c
        @noinline op_mulsub(a::$T, b::$T, c::$T) = a * b - c
        @noinline op_submul(a::$T, b::$T, c::$T) = c - a * b
        @noinline op_add4(a::$T, b::$T, c::$T, d::$T) = a + b + c + d
        @noinline op_mul4(a::$T, b::$T, c::$T, d::$T) = a * b * c * d
        @noinline op_mulmuladd(a::$T, b::$T, c::$T, d::$T) = a * b + c * d
        @noinline op_mulmulsub(a::$T, b::$T, c::$T, d::$T) = a * b - c * d
    end
    for f in (
            :acos, :asin, :cos, :cosh, :exp, :log, :sin, :sincos, :sinh,
            :sqrt, :tan, :tanh, :atan, :asinh, :acosh, :atanh, :log1p, :expm1,
        )
        @eval @noinline $(Symbol(:op_, f))(x::$T) = Base.$f(x)
    end
    @eval @noinline op_cbrt(x::$T) = $(T <: Complex ? :(_dag_cbrt(x)) : :(cbrt(x)))
end
