# Elementary functions in double-double (`Float64x2`) and quad-double (`Float64x4`) and
# their complex versions as `op_*` methods. MultiFloats implements only the real `exp`,
# `log` and roots; its `sin`, `cos`, `atan`, … throw, so complex `exp` and `log` throw too.
# The functions here are internal (no methods of `Base.sin` etc. on MultiFloats types).
#
# - sincos: x = q·π/2 + j·π/16 + t with |t| ≤ π/32; x - q·π/2 with π/2 as 9 Float64 pieces
#   and exact FMA products (`_xreduce`), Payne–Hanek reduction beyond |x| = 2^40 or within
#   2^-100·|x| (2^-200 for quad-double) of a multiple of π/2; Taylor series in t, table of
#   sin(jπ/16), cos(jπ/16).
# - atan(y, x): Newton on sin z = y/r (or cos z = x/r) from the Float64 angle; each step
#   doubles the correct bits (2 steps for double-double, 3 for quad-double).
# - exp: x = k·log 2 + r reduced like sincos, MultiFloats' exp(r), times 2^k (MultiFloats'
#   own exp loses about log₂|x| bits).
# - Accuracy, fuzzed against 600-bit BigFloat (3 × 30,000 samples per function): real
#   functions ≤ 5.6 u, complex ones ≤ 7.3 u normwise (u = 2^-104, 2^-208); pow adds its
#   condition |y log z|. Below about 1e-292 (double-double) or 1e-260
#   (quad-double) the format itself loses limbs.
# - log1p by Kahan's u = 1 + a trick; sinh, tanh by series for |x| < 0.6.
# - Complex functions by the usual real formulas; asin and acos by Kahan's formulas, as
#   Base does for Complex{Float64}.

const XFloat = Union{Float64x2,Float64x4}

# number of Newton steps for atan, and the order of the series terms kept
_xnewton(::Type{Float64x2}) = 2
_xnewton(::Type{Float64x4}) = 3
_xclose(::Type{Float64x2}) = 0x1p-100
_xclose(::Type{Float64x4}) = 0x1p-200
_xsin_terms(::Type{Float64x2}) = 9   # (π/32)^18 / 19! < 2^-110
_xsin_terms(::Type{Float64x4}) = 16  # (π/32)^32 / 33! < 2^-220
_xsinh_terms(::Type{Float64x2}) = 14 # 0.6^28 / 29! < 2^-115
_xsinh_terms(::Type{Float64x4}) = 23 # 0.6^46 / 47! < 2^-220

# Fixed tables keep arbitrary-precision arithmetic out of module initialization.
include("extended_constants.jl")
const _XCONSTS_DD = _make_xconsts(Float64x2)
const _XCONSTS_QD = _make_xconsts(Float64x4)
const _XINVFACT_DD = Float64x2[_XCONSTS_DD.invfact...]
const _XINVFACT_QD = Float64x4[_XCONSTS_QD.invfact...]
_xc(::Type{Float64x2}) = _XCONSTS_DD
_xc(::Type{Float64x4}) = _XCONSTS_QD
_xinvfact(::Type{Float64x2}) = _XINVFACT_DD
_xinvfact(::Type{Float64x4}) = _XINVFACT_QD

_hi(x::XFloat) = Float64(x)

# Out-of-line MultiFloats wrappers for Float64x4 (where sqrt = 740, inv = 583, / = 393,
# exp = 153, and log = 5,620 LLVM lines) so transcendental kernels share one compiled copy
# instead of inlining ~40,000+ lines of duplicate quad-double IR. Float64x2 keeps its
# compact (~25-line) ops inline except `log` (555 lines).
@noinline xlog(x::XFloat) = log(x)
@inline _xsqrt(x::Float64x2) = sqrt(x)
@noinline _xsqrt(x::Float64x4) = sqrt(x)
@inline _xdiv(a::Float64x2, b::Float64x2) = a / b
@noinline _xdiv(a::Float64x4, b::Float64x4) = a / b
@inline _xdiv(a::T, b::Int) where {T<:XFloat} = _xdiv(a, T(b))
@inline _xdiv(a::Int, b::T) where {T<:XFloat} = _xdiv(T(a), b)
@inline _xinv(x::Float64x2) = inv(x)
@noinline _xinv(x::Float64x4) = inv(x)
@inline _xexp_raw(x::Float64x2) = exp(x)
@noinline _xexp_raw(x::Float64x4) = exp(x)

# x - q·c with c = Σ pieces: every q·cᵢ is split exactly into p + e (FMA), and the terms
# are subtracted largest first, so the cancellation of x - q·c is exact up to the pieces'
# tail (|q| ≤ 2^40 with 9 pieces of π/2: about 2^-430·|x|).
@noinline function _xreduce(x::T, q::Float64, pieces) where {T<:XFloat}
    s = x
    for c in pieces
        p = q * c
        e = fma(q, c, -p)
        s = (s - p) - e
    end
    s
end

# sin t, cos t for |t| ≤ π/32 + ε
@noinline function _xsincos_series(t::T) where {T<:XFloat}
    C = _xc(T)
    K = _xsin_terms(T)
    t2 = t * t
    s = C.invfact[2K+2]
    c = C.invfact[2K+1]
    # Σₖ (-t²)ᵏ / (2k+1)! and Σₖ (-t²)ᵏ / (2k)!, Horner in -t²
    for k = K-1:-1:0
        s = s * (-t2) + C.invfact[2k+2]
        c = c * (-t2) + C.invfact[2k+1]
    end
    (t * s, c)
end

# 2/π in base 2^24, most significant digit first. These are the first
# 1728 fractional bits, enough for a Float64 exponent and 576 fraction bits.
const _TWO_OVER_PI = UInt32[
    0xa2f983, 0x6e4e44, 0x1529fc, 0x2757d1, 0xf534dd, 0xc0db62, 0x95993c, 0x439041,
    0xfe5163, 0xabdebb, 0xc561b7, 0x246e3a, 0x424dd2, 0xe00649, 0x2eea09, 0xd1921c,
    0xfe1deb, 0x1cb129, 0xa73ee8, 0x8235f5, 0x2ebb44, 0x84e99c, 0x7026b4, 0x5f7e41,
    0x3991d6, 0x398353, 0x39f49c, 0x845f8b, 0xbdf928, 0x3b1ff8, 0x97ffde, 0x05980f,
    0xef2f11, 0x8b5a0a, 0x6d1f6d, 0x367ecf, 0x27cb09, 0xb74f46, 0x3f669e, 0x5fea2d,
    0x7527ba, 0xc7ebe5, 0xf17b3d, 0x0739f7, 0x8a5292, 0xea6bfb, 0x5fb11f, 0x8d5d08,
    0x560330, 0x46fc7b, 0x6babf0, 0xcfbc20, 0x9af436, 0x1da9e3, 0x91615e, 0xe61b08,
    0x659985, 0x5f14a0, 0x68408d, 0xffd880, 0x4d7327, 0x310606, 0x1556ca, 0x73a8c9,
    0x60e27b, 0xc08c6b, 0x47c419, 0xc367cd, 0xdce809, 0x2a8359, 0xc4768b, 0x961ca6,
]

# Low 24 bits of floor(2^k * 2/π). The largest k is 971 + 48 + 576.
@inline function _two_over_pi_digit(k::Int)
    k <= 0 && return 0
    i, shift = fldmod(k, 24)
    hi = i == 0 ? 0 : Int(_TWO_OVER_PI[i])
    ((hi << shift) | (Int(_TWO_OVER_PI[i+1]) >> (24-shift))) & 0xffffff
end

# Payne–Hanek reduction. Keep just the low integer digit and 24 fractional
# digits of x * 2/π. A signed 64-bit accumulator holds a 24×24 product
# and carry. Retain guard digits for cancellation at multiples of π/2.
function _xreduce_pio2(x::T) where {T<:XFloat}
    n = 24
    digits = zeros(Int64, n+1)
    for h in x._limbs
        iszero(h) && continue
        bits = reinterpret(UInt64, h)
        e = Int((bits >> 52) & 0x7ff)
        mantissa = (bits & 0x000fffffffffffff) | (iszero(e) ? UInt64(0) : UInt64(1) << 52)
        for offset in (0, 24, 48)
            m = Int64((mantissa >> offset) & 0xffffff)
            iszero(m) && continue
            signbit(h) && (m = -m)
            k = max(e, 1) - 1075 + offset + 24*n
            carry = Int64(0)
            for i in eachindex(digits)
                z = digits[i] + m * _two_over_pi_digit(k) + carry
                digits[i] = z & 0xffffff
                carry = z >> 24
                k -= 24
            end
        end
    end
    # Round to the nearest quadrant. Complement negative fractions before
    # conversion to avoid subtracting two nearly equal floating point values.
    up = digits[n] >= 0x800000
    q = (digits[n+1] + up) & 3
    r = zero(T)
    carry = Int64(0)
    for i in 1:n
        d = up ? carry - digits[i] : digits[i]
        carry = d >> 24
        r = (r + Float64(d & 0xffffff)) * 0x1p-24
    end
    (up ? -r : r) * _xc(T).pio2, q
end

"""
    xsincos(x::Union{Float64x2,Float64x4})

`(sin x, cos x)` to working precision.
"""
@noinline function xsincos(x::T) where {T<:XFloat}
    isfinite(x) || return (T(NaN), T(NaN))
    iszero(x) && return (x, one(T)) # keeps the sign of -0 (MultiFloat -0 * 1 is +0)
    C = _xc(T)
    ax = abs(_hi(x))
    if ax <= 0.7853981633974483
        r, q = x, 0
    elseif ax <= 0x1p40
        qf = round(_hi(x) * (2 / π))
        r = _xreduce(x, qf, C.pio2_pieces)
        q = Int(mod(Int64(qf), 4))
        if abs(_hi(r)) < ax * _xclose(T)
            r, q = _xreduce_pio2(x)
        end
    else
        r, q = _xreduce_pio2(x)
    end
    j = round(Int, _hi(r) * (16 / π))
    t = j == 0 ? r : r - j * C.pio16
    st, ct = _xsincos_series(t)
    if j == 0
        sr, cr = st, ct
    else
        sj, cj = C.sin_tab[abs(j)+1], C.cos_tab[abs(j)+1]
        j < 0 && (sj = -sj)
        sr = sj * ct + cj * st
        cr = cj * ct - sj * st
    end
    q == 0 ? (sr, cr) : q == 1 ? (cr, -sr) : q == 2 ? (-sr, -cr) : (-cr, sr)
end
xsin(x::XFloat) = xsincos(x)[1]
xcos(x::XFloat) = xsincos(x)[2]
@noinline function xtan(x::XFloat)
    iszero(x) && return x
    s, c = xsincos(x)
    _xdiv(s, c)
end

# Normal-range lower bound for squaring x::T without flushing lower limbs to subnormal.
@inline _xhypot_lo(::Type{Float64x2}) = 1e-130
@inline _xhypot_lo(::Type{Float64x4}) = 1e-100

@inline function _xldexp_safe(x::T, sh::Int) where {T<:XFloat}
    sh > 900 && return ldexp(ldexp(x, 900), sh - 900)
    sh < -900 && return ldexp(ldexp(x, -900), sh + 900)
    ldexp(x, sh)
end

# hypot without overflow (direct sqrt(x^2 + y^2) in normal range avoids an extended division)
@noinline function _xhypot(x::T, y::T) where {T<:XFloat}
    a, b = abs(x), abs(y)
    ah, bh = _hi(a), _hi(b)
    (isnan(ah) || isnan(bh)) && return T(NaN)
    (isinf(ah) || isinf(bh)) && return T(Inf)
    ah < bh && ((a, b, ah, bh) = (b, a, bh, ah))
    iszero(a) && return a
    if _xhypot_lo(T) < ah < 1e130
        return _xsqrt(a * a + b * b)
    end
    q = _xdiv(b, a)
    a * _xsqrt(1 + q * q)
end

"""
    xatan(y, x)

The angle of `(x, y)` in `[-π, π]` to working precision (as `atan(y, x)`).
"""
@inline _xsigned(v::T, neg::Bool) where {T<:XFloat} = neg ? -v : v

@noinline function xatan(y::T, x::T) where {T<:XFloat}
    C = _xc(T)
    yh, xh = _hi(y), _hi(x)
    if !isfinite(xh) || !isfinite(yh)
        (isnan(xh) || isnan(yh)) && return T(NaN)
        ny, nx = signbit(yh), signbit(xh)
        if isinf(yh)
            if isinf(xh)
                # ±3π/4 or ±π/4 to full working precision
                q = nx ? ldexp(C.pio2, -1) + C.pio2 : ldexp(C.pio2, -1)
                return _xsigned(q, ny)
            end
            return _xsigned(C.pio2, ny)
        end
        return nx ? _xsigned(C.pi, ny) : _xsigned(zero(T), ny)
    end
    if iszero(y)
        return signbit(xh) ? _xsigned(C.pi, signbit(yh)) : _xsigned(zero(T), signbit(yh))
    elseif iszero(x)
        return _xsigned(C.pio2, signbit(yh))
    end
    # Pre-scale when near floatmax/floatmin so `xs*c + ys*s` never overflows or underflows.
    m = max(abs(xh), abs(yh))
    xs, ys = if m > 1e150 || m < 1e-150
        sh = -exponent(m)
        (_xldexp_safe(x, sh), _xldexp_safe(y, sh))
    else
        (x, y)
    end
    # 1-xsincos, 0-sqrt tangent identity:
    #   tan(atan(y, x) - z0) = (ys*cos(z0) - xs*sin(z0)) / (xs*cos(z0) + ys*sin(z0)) = u
    # Since |u| <= 2^-51: u^3/3 < 2^-154 << eps(Float64x2), and u^5/5 < 2^-257 << eps(Float64x4).
    z = T(atan(yh, xh))
    s, c = xsincos(z)
    u = _xdiv(ys * c - xs * s, xs * c + ys * s)
    if T === Float64x2
        z = z + u
    else
        z = z + (u - _xdiv(u * (u * u), 3))
    end
    iszero(z) ? copysign(z, y) : z # an underflowed angle has the sign of y
end
xatan(x::T) where {T<:XFloat} = xatan(x, one(T))
xasin(x::T) where {T<:XFloat} = xatan(x, _xsqrt((1 - x) * (1 + x)))
xacos(x::T) where {T<:XFloat} = xatan(_xsqrt((1 - x) * (1 + x)), x)

"""
    xexp(x)

`exp(x)` to working precision; MultiFloats' `exp` loses about log₂|x| bits.
"""
@noinline function xexp(x::T) where {T<:XFloat}
    h = _hi(x)
    isnan(h) && return x
    h > 709.79 && return T(Inf)
    h < -745.2 && return zero(T)
    abs(h) <= 0.35 && return _xexp_raw(x)
    C = _xc(T)
    k = round(h / 0.6931471805599453)
    r = _xreduce(x, k, C.ln2_pieces)
    ldexp(_xexp_raw(r), Int(k))
end

# e^|x| / 2 without overflow up to |x| ≈ 710.47, and without rounding |x| - log 2
@noinline function _xexp_half(a::T) where {T<:XFloat}
    h = _hi(a)
    h > 710.47586 && return T(Inf)
    k = round(h / 0.6931471805599453)
    r = _xreduce(a, k, _xc(T).ln2_pieces)
    ldexp(_xexp_raw(r), Int(k) - 1)
end

"""
    xlog1p(a)

`log(1 + a)` to working precision, also for tiny `a` (Kahan: with u = 1 + a rounded,
`log(u) · a / (u − 1)`).
"""
@noinline function xlog1p(a::T) where {T<:XFloat}
    u = 1 + a
    u == 1 && return a
    isinf(u) && return u
    xlog(u) * _xdiv(a, u - 1)
end

@noinline function _xsinh_series(x::T) where {T<:XFloat}
    iszero(x) && return x
    C = _xc(T)
    K = _xsinh_terms(T)
    x2 = x * x
    s = C.invfact[2K+2]
    for k = K-1:-1:0
        s = s * x2 + C.invfact[2k+2]
    end
    x * s
end
# (sinh x, cosh x). Beyond |x| = 80, e^-|x| is below quad-double precision relative to
# e^|x|, and e^|x|/2 stays finite up to |x| ≈ 710.47.
@noinline function xsinhcosh(x::T) where {T<:XFloat}
    a = abs(_hi(x))
    if a < 0.6
        s = _xsinh_series(x)
        return (s, _xsqrt(1 + s * s))
    elseif a > 80
        h = _xexp_half(abs(x))
        return (copysign(h, x), h)
    end
    e = xexp(x)
    ei = _xinv(e)
    (_xdiv(e - ei, 2), _xdiv(e + ei, 2))
end
xsinh(x::XFloat) = abs(_hi(x)) < 0.6 ? _xsinh_series(x) : xsinhcosh(x)[1]
xcosh(x::XFloat) = xsinhcosh(x)[2]
@noinline function xtanh(x::T) where {T<:XFloat}
    iszero(x) && return x
    a = abs(_hi(x))
    if a < 0.6
        s = _xsinh_series(x)
        return _xdiv(s, _xsqrt(1 + s * s))
    end
    a > 80 && return copysign(one(T), x) # 1 - tanh < 2e^-160
    e2 = xexp(2 * abs(x))
    copysign(1 - _xdiv(2, e2 + 1), x)
end
@noinline function xasinh(x::T) where {T<:XFloat}
    (iszero(x) || isinf(x)) && return x
    a = abs(x)
    y = if _hi(a) > 1e150
        xlog(a) + _xc(T).ln2
    else
        a2 = a * a
        xlog1p(a + _xdiv(a2, 1 + _xsqrt(1 + a2)))
    end
    copysign(y, x)
end
@noinline function xacosh(x::T) where {T<:XFloat}
    x < one(T) && return T(NaN)
    x == one(T) && return zero(T)
    _hi(x) > 1e150 && return xlog(x) + _xc(T).ln2
    d = x - 1
    xlog1p(d + _xsqrt(d * (x + 1)))
end
@noinline function xatanh(x::T) where {T<:XFloat}
    iszero(x) && return x
    a = abs(x)
    a > one(T) && return T(NaN)
    a == one(T) && return copysign(T(Inf), x)
    copysign(_xdiv(xlog1p(_xdiv(2 * a, 1 - a)), 2), x)
end
@noinline function xcbrt(x::T) where {T<:XFloat}
    (iszero(x) || !isfinite(x)) && return x
    y = T(cbrt(_hi(x)))
    for _ = 1:_xnewton(T)
        y = _xdiv(2 * y + _xdiv(x, y * y), 3)
    end
    y
end
@noinline function _xexpm1_series(w, ::Type{T}) where {T<:XFloat}
    invf = _xinvfact(T)
    K = T === Float64x2 ? 18 : 32
    s = w isa Complex ? Complex(invf[K + 1], zero(T)) : invf[K + 1]
    @inbounds for k = K-1:-1:1
        s = s * w + invf[k + 1]
    end
    w * s
end
@noinline function xexpm1(x::T) where {T<:XFloat}
    iszero(x) && return x
    abs(_hi(x)) < 0.05 ? _xexpm1_series(x, T) : xexp(x) - one(T)
end

# real double-double / quad-double ops
for name in (:sin, :cos, :sincos, :tan, :asin, :acos, :atan, :exp, :expm1,
             :log, :log1p, :sinh, :cosh, :tanh, :asinh, :acosh, :atanh, :cbrt)
    @eval @noinline $(Symbol(:op_, name))(x::XFloat) = $(Symbol(:x, name))(x)
end

# complex double-double / quad-double ops
#
# MultiFloat arithmetic drops the sign of zero (-0 · 1 = +0), which decides the side of a
# branch cut in a later log, sqrt, asin, …. An exactly zero part of a result therefore takes
# its sign from Base's ComplexF64 function at the rounded argument, so the extended
# evaluation stays on the same sheet as the Float64 one.
@inline function _zero_signs(f::F, r::Complex{T}, z) where {F,T<:XFloat}
    a, b = reim(r)
    (iszero(a) || iszero(b)) || return r
    ref = f(ComplexF64(z))
    iszero(a) && iszero(real(ref)) && (a = signbit(real(ref)) ? -zero(T) : zero(T))
    iszero(b) && iszero(imag(ref)) && (b = signbit(imag(ref)) ? -zero(T) : zero(T))
    Complex(a, b)
end

function _xcexp(z::Complex{T}) where {T<:XFloat}
    x, y = reim(z)
    ex = xexp(x)
    iszero(y) && return Complex(ex, y)
    s, c = xsincos(y)
    # MultiFloat Inf * c is NaN: give the signed infinities (or zeros) directly
    isinf(ex) && return Complex(iszero(c) ? c : copysign(ex, c), iszero(s) ? s : copysign(ex, s))
    Complex(ex * c, ex * s)
end
@noinline op_exp(z::Complex{<:XFloat}) = _zero_signs(exp, _xcexp(z), z)

# exp(z) - 1 without cancellation near z = 0 (Taylor series for |Re z|, |Im z| < 0.05;
# |z| ≤ 0.071 gives 0.071^18/19! < 2e-38 << 2^-106 and 0.071^32/33! < 2e-74 << 2^-212).
@noinline function op_expm1(w::Complex{T}) where {T<:XFloat}
    (abs(_hi(real(w))) < 0.05 && abs(_hi(imag(w))) < 0.05) ?
        _xexpm1_series(w, T) : op_exp(w) - one(w)
end

@noinline function _xclog(z::Complex{T}) where {T<:XFloat}
    x, y = reim(z)
    ax, ay = abs(x), abs(y)
    θ, β = ax < ay ? (ax, ay) : (ay, ax)
    βh = _hi(β)
    ρ = if 0.5 < βh * βh && βh <= 1.25
        # near the unit circle: log|z| without cancellation
        ldexp(xlog1p((β - 1) * (β + 1) + θ * θ), -1)
    elseif _xhypot_lo(T) < βh < 1e130
        # normal range: 0.5 * log(x^2 + y^2) avoids both sqrt and division
        ldexp(xlog(β * β + θ * θ), -1)
    else
        xlog(_xhypot(x, y))
    end
    Complex(ρ, xatan(y, x))
end
@noinline op_log(z::Complex{<:XFloat}) = _zero_signs(log, _xclog(z), z)

function _xcsincos(z::Complex{T}) where {T<:XFloat}
    x, y = reim(z)
    s, c = xsincos(x)
    sh, ch = xsinhcosh(y)
    (Complex(s * ch, c * sh), Complex(c * ch, -(s * sh)))
end
@noinline function op_sincos(z::Complex{<:XFloat})
    s, c = _xcsincos(z)
    (_zero_signs(sin, s, z), _zero_signs(cos, c, z))
end
@noinline op_sin(z::Complex{<:XFloat}) = _zero_signs(sin, _xcsincos(z)[1], z)
@noinline op_cos(z::Complex{<:XFloat}) = _zero_signs(cos, _xcsincos(z)[2], z)

function _xcsinhcosh(z::Complex{T}) where {T<:XFloat}
    x, y = reim(z)
    sh, ch = xsinhcosh(x)
    s, c = xsincos(y)
    (Complex(sh * c, ch * s), Complex(ch * c, sh * s))
end
@noinline op_sinh(z::Complex{<:XFloat}) = _zero_signs(sinh, _xcsinhcosh(z)[1], z)
@noinline op_cosh(z::Complex{<:XFloat}) = _zero_signs(cosh, _xcsinhcosh(z)[2], z)

# Base's algorithm for tanh(::Complex) (Kahan), with the real functions above
@noinline function _xctanh(z::Complex{T}) where {T<:XFloat}
    ξ, η = reim(z)
    if 4 * abs(_hi(ξ)) > 710.5 # asinh(floatmax)
        return Complex(copysign(one(T), ξ), copysign(zero(T), η * xsin(2 * abs(η))))
    end
    t = xtan(η)
    β = 1 + t * t
    s = xsinh(ξ)
    ρ = _xsqrt(1 + s * s)
    if !isfinite(t) || !isfinite(β)
        return iszero(s) ? Complex(zero(T), T(Inf)) : Complex(_xdiv(ρ, s), zero(T))
    end
    den = 1 + β * s * s
    if !isfinite(den)
        return Complex(_xdiv(ρ, s), zero(T))
    end
    inv_den = _xinv(den)
    Complex((β * ρ * s) * inv_den, t * inv_den)
end
@inline function _neg_i_f_iz(ref_f::F, g::G, z::Complex{<:XFloat}) where {F,G}
    w = g(Complex(-imag(z), real(z)))
    _zero_signs(ref_f, Complex(imag(w), -real(w)), z)
end
@noinline op_tanh(z::Complex{<:XFloat}) = _zero_signs(tanh, _xctanh(z), z)
@noinline op_tan(z::Complex{<:XFloat}) = _neg_i_f_iz(tan, _xctanh, z)

# Zero-allocation complex sqrt in double-double / quad-double (Base.sqrt(::Complex{<:XFloat})
# allocates 672 B per call via generic hypot).
@noinline function _xcsqrt(z::Complex{T}) where {T<:XFloat}
    x, y = reim(z)
    (iszero(x) && iszero(y)) && return Complex(zero(T), y)
    m = max(abs(_hi(x)), abs(_hi(y)))
    if m > 1e150
        w = _xcsqrt(Complex(ldexp(x, -2), ldexp(y, -2)))
        return Complex(ldexp(real(w), 1), ldexp(imag(w), 1))
    end
    r = _xhypot(x, y)
    if x >= zero(T)
        u = _xsqrt((r + x) * 0.5)
        v = iszero(u) ? zero(T) : _xdiv(y, 2 * u)
        return Complex(u, v)
    else
        v_abs = _xsqrt((r - x) * 0.5)
        u = iszero(v_abs) ? zero(T) : _xdiv(abs(y), 2 * v_abs)
        v = iszero(y) ? (signbit(y) ? -v_abs : v_abs) : copysign(v_abs, y)
        return Complex(u, v)
    end
end
@noinline op_sqrt(z::Complex{<:XFloat}) = _zero_signs(sqrt, _xcsqrt(z), z)

# Kahan's formulas, as Base's asin/acos for Complex
function _xcasin(z::Complex{T}) where {T<:XFloat}
    zr = real(z)
    ξ = iszero(zr) ? zr : xatan(zr, real(_xcsqrt(1 - z) * _xcsqrt(1 + z)))
    η = xasinh(copysign(imag(_xcsqrt(conj(1 - z)) * _xcsqrt(1 + z)), imag(z)))
    Complex(ξ, η)
end
@noinline op_asin(z::Complex{<:XFloat}) = _zero_signs(asin, _xcasin(z), z)
function _xcacos(z::Complex{T}) where {T<:XFloat}
    ξ = 2 * xatan(real(_xcsqrt(1 - z)), real(_xcsqrt(1 + z)))
    η = xasinh(imag(_xcsqrt(conj(1 + z)) * _xcsqrt(1 - z)))
    Complex(ξ, η)
end
@noinline op_acos(z::Complex{<:XFloat}) = _zero_signs(acos, _xcacos(z), z)

@noinline function _xclog1p(z::Complex{T}) where {T<:XFloat}
    x, y = reim(z)
    if abs(_hi(x)) < 0.5 && abs(_hi(y)) < 0.5
        return Complex(_xdiv(xlog1p(x * (2 + x) + y * y), 2), xatan(y, 1 + x))
    end
    _xclog(Complex(1 + x, y))
end
@noinline op_log1p(z::Complex{<:XFloat}) = _zero_signs(log1p, _xclog1p(z), z)

@noinline function _xcatanh(z::Complex{T}) where {T<:XFloat}
    x, y = reim(z)
    xh, yh = _hi(x), _hi(y)
    if !isfinite(xh) || !isfinite(yh)
        if isinf(xh) || isinf(yh)
            re = _xsigned(zero(T), signbit(xh))
            im = isnan(yh) ? T(NaN) : _xsigned(_xc(T).pio2, signbit(yh))
            return Complex(re, im)
        end
        return Complex(T(NaN), T(NaN))
    end
    ax = abs(x)
    if abs(xh) > 1e150 || abs(yh) > 1e150
        s = max(ax, abs(y))
        xs, ys = _xdiv(x, s), _xdiv(y, s)
        d = s * (xs * xs + ys * ys)
        return Complex(_xdiv(xs, d), _xsigned(_xc(T).pio2, signbit(yh)) - _xdiv(ys, d))
    end
    r = (1 - ax) * (1 - ax) + y * y
    ξ = if iszero(x)
        x
    elseif iszero(r)
        _xsigned(T(Inf), signbit(xh))
    else
        q = _xdiv(4 * ax, r)
        if isfinite(q)
            _xsigned(_xdiv(xlog1p(q), 4), signbit(xh))
        else
            _xsigned(_xdiv(xlog(4 * ax) - xlog(r), 4), signbit(xh))
        end
    end
    # Preserve signbit of -0.0 (MultiFloats drops -0.0 on `2 * y`), which selects ±π/2 on the cut.
    y2 = iszero(y) ? y : 2 * y
    η = _xdiv(xatan(y2, (1 - x) * (1 + x) - y * y), 2)
    Complex(ξ, η)
end
@noinline op_atanh(z::Complex{<:XFloat}) = _zero_signs(atanh, _xcatanh(z), z)

@noinline op_atan(z::Complex{<:XFloat}) = _neg_i_f_iz(atan, _xcatanh, z)
@noinline op_asinh(z::Complex{<:XFloat}) = _neg_i_f_iz(asinh, _xcasin, z)

function _xcacosh(z::Complex{T}) where {T<:XFloat}
    sp = _xcsqrt(z + 1)
    sm = _xcsqrt(z - 1)
    ξ = xasinh(real(conj(sm) * sp))
    η = 2 * xatan(imag(sm), real(sp))
    Complex(ξ, η)
end
@noinline op_acosh(z::Complex{<:XFloat}) = _zero_signs(acosh, _xcacosh(z), z)

@noinline function _xccbrt(z::Complex{T}) where {T<:XFloat}
    iszero(z) && return z
    r = xcbrt(_xhypot(real(z), imag(z)))
    θ = _xdiv(xatan(imag(z), real(z)), 3)
    s, c = xsincos(θ)
    Complex(r * c, r * s)
end
@noinline op_cbrt(z::Complex{<:XFloat}) = _zero_signs(_dag_cbrt, _xccbrt(z), z)

@noinline op_pow(x::Complex{<:XFloat}, y::Integer) = op_pow_int(x, y)
@noinline function op_pow(x::Complex{T}, y::Number) where {T<:XFloat}
    if iszero(x)
        iszero(y) && return one(x)
        real(y) > 0 && return zero(x)
        return Complex(T(NaN), T(NaN))
    end
    op_exp(y * op_log(x))
end
