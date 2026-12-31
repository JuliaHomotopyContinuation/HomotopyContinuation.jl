# Rigorous Euclidean complex disk arithmetic in Float64 (`CDisk`) and double-double (`DDDisk`).
#
# A Euclidean disk `{z ∈ ℂ : |z - m| ≤ r}` is rotation-invariant: multiplication uses `|m|`
# (not `‖m‖₁`) and `r₁ r₂` (not `2 r₁ r₂`), and inversion has no `√2` inflation on `r`.
# Over degree-d polynomials and Taylor-model evaluations this eliminates up to `(√2)^d`
# spurious radius growth while serving as the single ball arithmetic engine for certification
# and certified path tracking.
#
# Rounding contract:
# - Every radius bound is rounded UP (via `up` / `ddup`, adding `floatmin(Float64)` to absorb
#   underflow).
# - Every lower bound (e.g. `abs_down` in `inv`) is rounded DOWN.
# - Overflow, division by a disk containing 0, or non-holomorphic/branched ops return
#   `NODISK` / `NODDDISK` (non-finite radius `Inf`), forcing safe escalation to higher tiers
#   or `Arb`.

const BALL_U = 0x1p-53
const SQRT2_UP = 1.4142135623730951 # Float64(√2) rounds up: 1.4142135623730951 > √2

@inline up(r::Float64) = fma(r, 1 + 0x1p-49, floatmin(Float64))
@inline ddup(r::Float64) = fma(r, 1 + 0x1p-46, floatmin(Float64))
@inline l1(z::ComplexF64) = abs(real(z)) + abs(imag(z))

"""
    abs_up(z::ComplexF64) -> Float64

Sound upper bound on `|z|` in round-to-nearest Float64 arithmetic, overflow- and
underflow-safe across the full IEEE 754 exponent range.
"""
@inline function abs_up(z::ComplexF64)
    re = abs(real(z))
    im = abs(imag(z))
    mx = max(re, im)
    if mx <= 1.0e150 && (mx >= 1.0e-150 || mx == 0.0)
        # re*re + im*im has ≤ 2 roundings (+ ≤ 2^-1075 subnormal error << u * mx^2),
        # sqrt has ≤ 1 rounding => fl(sqrt) ≥ |z| * (1 - 2.1u). Multiplying by 1 + 4u
        # guarantees result ≥ |z| even after final multiplication rounding.
        # Exact zero maps to 0.0 cleanly without branching to the cold hypot path.
        return sqrt(muladd(re, re, im * im)) * (1.0 + 0x1p-51)
    end
    return fma(hypot(re, im), 1.0 + 0x1p-50, floatmin(Float64))
end

"""
    abs_down(z::ComplexF64) -> Float64

Sound lower bound on `|z|` in round-to-nearest Float64 arithmetic, nonnegative for all
finite `z` (and `NaN` for `NaN`).
"""
@inline function abs_down(z::ComplexF64)
    re = abs(real(z))
    im = abs(imag(z))
    mx = max(re, im)
    if mx <= 1.0e150 && mx >= 1.0e-150
        return sqrt(muladd(re, re, im * im)) * (1.0 - 0x1p-51)
    end
    iszero(mx) && return 0.0
    isfinite(mx) || return NaN
    h = hypot(re, im)
    if isfinite(h)
        return max(0.0, h * (1.0 - 0x1p-50) - floatmin(Float64))
    end
    return mx * (1.0 - 0x1p-50)
end

"""
    down(r::Float64) -> Float64

Sound downward rounding of a nonnegative `Float64` quantity computed with up to 4
round-to-nearest operations (returns `0.0` if non-positive or underflowing).
"""
@inline function down(r::Float64)
    (r > 0.0 && isfinite(r)) || return r > 0.0 ? r : 0.0
    v = r * (1.0 - 0x1p-49) - floatmin(Float64)
    return v > 0.0 ? v : 0.0
end

# Sound upper/lower Euclidean distance bounds |u - v| using IEEE 754 exactness of subnormal
# subtraction (Higham Thm 2.3: |fl(a - b) - (a - b)| ≤ u |fl(a - b)| for all finite a, b).
@inline _disk_dist_up(u::ComplexF64, v::ComplexF64) = abs_up(u - v) * (1.0 + 2 * BALL_U)
@inline function _disk_dist_down(u::ComplexF64, v::ComplexF64)
    d = u - v
    return (isfinite(real(d)) && isfinite(imag(d))) ? abs_down(d) * (1.0 - 2 * BALL_U) :
        (isfinite(u) && isfinite(v) ? floatmax(Float64) : NaN)
end

# TwoSum with the roles of a and b swapped relative to `two_sum` in `complex_dd.jl`:
# identical for finite a, b, a + b, except near overflow (|a|, |b| ≈ floatmax), where
# this form's intermediate overflows and the error becomes NaN, so the disk fails
# (`NODDDISK`) instead of getting a finite midpoint.
@inline function _ddball_two_sum(a::Float64, b::Float64)
    s = a + b
    bb = s - a
    return s, (a - (s - bb)) + (b - bb)
end

# x + y for double-doubles: (zh, zl, S) with |zh + zl - (x + y)| ≤ u S
@inline function dd_add(xh, xl, yh, yl)
    sh, sl = _ddball_two_sum(xh, yh)
    t1 = xl + yl
    t2 = sl + t1
    zh, zl = _ddball_two_sum(sh, t2)
    return zh, zl, abs(t1) + abs(t2)
end

# x y: (zh, zl, S) with |zh + zl - x y| ≤ u S (plus underflow)
@inline function dd_mul(xh, xl, yh, yl)
    ph, pl = two_prod(xh, yh)
    t1 = xh * yl
    t2 = xl * yh
    t3 = xl * yl
    s1 = t1 + t2
    s2 = s1 + t3
    s3 = pl + s2
    zh, zl = _ddball_two_sum(ph, s3)
    return zh, zl, abs(t1) + abs(t2) + abs(t3) + abs(s1) + abs(s2) + abs(s3)
end

# Preserve the mantissa of the input, even if its precision exceeds the current BigFloat precision.
function exact_binary_rational(x::BigFloat)
    m, k, d = Base.decompose(x)
    return (m // d) * (big(2) // 1)^k
end

@inline dd_split(x::Int32) = (Float64(x), 0.0, 0.0)
@inline function dd_split(x::Int64)
    fx = Float64x2(x)
    return (fx._limbs[1], fx._limbs[2], 0.0)
end

# A real constant as h + l, with an upper bound of |x - (h + l)|
function dd_split(x::Real)
    h = Float64(x)
    h == x && return (h, 0.0, 0.0)
    isfinite(h) || return (h, 0.0, Inf)
    if x isa Rational{Int64}
        n, d = numerator(x), denominator(x)
        if d > 0 && (d & (d - 1)) == 0
            fx = ldexp(Float64x2(n), -trailing_zeros(d))
            return (fx._limbs[1], fx._limbs[2], 0.0)
        end
    end
    if x isa Union{Integer, Rational, BigFloat}
        q = x isa BigFloat ? exact_binary_rational(x) : Rational{BigInt}(x)
        rest = q - Rational{BigInt}(h)
        l = Float64(rest)
        err = Float64(abs(rest - Rational{BigInt}(l)))
        return (h, l, ddup(err))
    end
    if x isa AbstractIrrational
        h, l, e = dd_split(BigFloat(x; precision = 256))
        return (h, l, ddup(e + 0x1p-254 * abs(h)))
    end
    return (h, 0.0, ddup(2 * BALL_U * abs(h)))
end

###############################################################################
## AbstractDisk & Concrete Types (`CDisk`, `DDDisk`)
###############################################################################

abstract type AbstractDisk <: Number end

struct CDisk <: AbstractDisk
    m::ComplexF64
    r::Float64
end

struct DDDisk <: AbstractDisk
    rh::Float64
    rl::Float64
    ih::Float64
    il::Float64
    r::Float64
end

const NODISK = CDisk(complex(NaN, NaN), Inf)
const NODDDISK = DDDisk(NaN, 0.0, NaN, 0.0, Inf)

@inline _nodisk(::Type{CDisk}) = NODISK
@inline _nodisk(::Type{DDDisk}) = NODDDISK
@inline _nodisk(x::AbstractDisk) = _nodisk(typeof(x))

# Shared AbstractDisk boilerplate
Base.convert(::Type{T}, x::Number) where {T <: AbstractDisk} = T(x)
Base.convert(::Type{T}, x::T) where {T <: AbstractDisk} = x
Base.promote_rule(::Type{CDisk}, ::Type{<:Number}) = CDisk
Base.promote_rule(::Type{DDDisk}, ::Type{<:Number}) = DDDisk
Base.promote_rule(::Type{DDDisk}, ::Type{CDisk}) = DDDisk
Base.zero(d::T) where {T <: AbstractDisk} = zero(T)
Base.one(d::T) where {T <: AbstractDisk} = one(T)
Base.copy(d::AbstractDisk) = d

@inline op_cb(a::AbstractDisk) = op_sqr(a) * a
@inline Base.:/(a::T, b::T) where {T <: AbstractDisk} = a * inv(b)
Base.FastMath.div_fast(a::T, b::T) where {T <: AbstractDisk} = a / b
Base.FastMath.inv_fast(b::AbstractDisk) = inv(b)
@noinline Base.:^(b::AbstractDisk, p::Integer) =
    p >= 0 ? Base.power_by_squaring(b, p) : inv(Base.power_by_squaring(b, -p))
@noinline op_pow_int(b::AbstractDisk, p::Integer) = b^p

@inline _half_disk(d::CDisk) = CDisk(0.5 * d.m, up(0.5 * d.r))
@inline _half_disk(b::DDDisk) =
    DDDisk(0.5 * b.rh, 0.5 * b.rl, 0.5 * b.ih, 0.5 * b.il, ddup(0.5 * b.r))
const half_dd = _half_disk

@noinline Base.sin(z::AbstractDisk) = -_half_disk(rot_i(exp(rot_i(z)) - exp(-rot_i(z))))
@noinline Base.cos(z::AbstractDisk) = _half_disk(exp(rot_i(z)) + exp(-rot_i(z)))
@noinline Base.sinh(z::AbstractDisk) = _half_disk(exp(z) - exp(-z))
@noinline Base.cosh(z::AbstractDisk) = _half_disk(exp(z) + exp(-z))
@noinline Base.tan(z::AbstractDisk) = sin(z) / cos(z)
@noinline Base.tanh(z::AbstractDisk) = sinh(z) / cosh(z)

for f in (:sqrt, :log, :asin, :acos, :atan, :asinh, :acosh, :atanh, :cbrt, :log1p)
    @eval Base.$f(x::AbstractDisk) = _nodisk(x)
end
Base.:^(x::AbstractDisk, ::AbstractDisk) = _nodisk(x)
Base.:^(x::AbstractDisk, ::Rational) = _nodisk(x)
Base.:^(x::AbstractDisk, ::Arblib.ArbSeries) = _nodisk(x)
Base.:^(x::AbstractDisk, ::Arblib.AcbSeries) = _nodisk(x)
Base.:^(x::AbstractDisk, ::Number) = _nodisk(x)

###############################################################################
## CDisk: Float64 midpoint + Float64 Euclidean radius
###############################################################################

CDisk(z::Union{Float64, ComplexF64}) = CDisk(ComplexF64(z), 0.0)
CDisk(d::CDisk) = d
@inline function CDisk(x::Float64x2)
    h, l = x._limbs[1], x._limbs[2]
    isfinite(h) && isfinite(l) || return NODISK
    return CDisk(ComplexF64(h, 0.0), iszero(l) ? 0.0 : up(abs(l)))
end
@inline function CDisk(z::ComplexDF64)
    rh, rl = real(z)._limbs[1], real(z)._limbs[2]
    ih, il = imag(z)._limbs[1], imag(z)._limbs[2]
    (isfinite(rh) && isfinite(rl) && isfinite(ih) && isfinite(il)) || return NODISK
    r = (iszero(rl) && iszero(il)) ? 0.0 : up(abs_up(ComplexF64(rl, il)))
    return CDisk(ComplexF64(rh, ih), r)
end
function CDisk(b::DDDisk)
    mr, mi = b.rh + b.rl, b.ih + b.il
    r = up(b.r + BALL_U * abs_up(ComplexF64(mr, mi)))
    (isfinite(mr) && isfinite(mi) && isfinite(r)) || return NODISK
    return CDisk(ComplexF64(mr, mi), r)
end
function CDisk(z::Number)
    m = ComplexF64(z)
    isfinite(m) || return NODISK
    m == z && return CDisk(m, 0.0)
    # Componentwise rounding error is ≤ u |Re m| + η and ≤ u |Im m| + η; Euclidean error
    # is ≤ u |m| + √2 η ≤ 2 u abs_up(m) + floatmin(Float64).
    return CDisk(m, up(2 * BALL_U * abs_up(m)))
end

Base.zero(::Type{CDisk}) = CDisk(0.0 + 0.0im, 0.0)
Base.one(::Type{CDisk}) = CDisk(1.0 + 0.0im, 0.0)
Base.iszero(d::CDisk) = iszero(d.m) & iszero(d.r)
Base.isfinite(d::CDisk) = isfinite(d.m) & isfinite(d.r)
Base.show(io::IO, d::CDisk) = print(io, "CDisk(", d.m, " ± ", d.r, ")")

"Upper bound on `|z|` for every `z ∈ d`."
@inline disk_mag(d::CDisk) = up(abs_up(d.m) + d.r)

@inline Base.:-(a::CDisk) = CDisk(-a.m, a.r)
@inline function Base.:+(a::CDisk, b::CDisk)
    m = a.m + b.m
    # |fl(a.m + b.m) - (a.m + b.m)| ≤ u |m| ≤ u l1(m) (exact for subnormals in +)
    return CDisk(m, up(a.r + b.r + BALL_U * l1(m)))
end
@inline function Base.:-(a::CDisk, b::CDisk)
    m = a.m - b.m
    return CDisk(m, up(a.r + b.r + BALL_U * l1(m)))
end
@inline function Base.:*(a::CDisk, b::CDisk)
    A = abs_up(a.m)
    B = abs_up(b.m)
    # Euclidean midpoint error of ComplexF64 mul is ≤ √2 (2u + u^2) |ma||mb| + 5η < 4u A B + floatmin
    r = up(fma(B, a.r, fma(A, b.r, fma(a.r, b.r, 4 * BALL_U * (A * B)))))
    return CDisk(a.m * b.m, r)
end
@inline function op_mul(a::ComplexF64, b::CDisk)
    A = abs_up(a)
    return CDisk(a * b.m, up(fma(A, b.r, 4 * BALL_U * (A * l1(b.m)))))
end
@inline function op_muladd(a::ComplexF64, b::CDisk, c::CDisk)
    ar, ai = reim(a); br, bi = reim(b.m); cr, ci = reim(c.m)
    mr = fma(-ai, bi, fma(ar, br, cr))
    mi = fma(ar, bi, fma(ai, br, ci))
    m = ComplexF64(mr, mi)
    A = abs_up(a)
    return CDisk(m, up(fma(A, b.r, c.r + fma(4 * BALL_U * A, l1(b.m), 2 * BALL_U * l1(m)))))
end
@inline function op_submul(a::ComplexF64, b::CDisk, c::CDisk)
    ar, ai = reim(a); br, bi = reim(b.m); cr, ci = reim(c.m)
    mr = fma(ai, bi, fma(-ar, br, cr))
    mi = fma(-ar, bi, fma(-ai, br, ci))
    m = ComplexF64(mr, mi)
    A = abs_up(a)
    return CDisk(m, up(fma(A, b.r, c.r + fma(4 * BALL_U * A, l1(b.m), 2 * BALL_U * l1(m)))))
end
@inline _op_inv4(a::CDisk, b::CDisk, c::CDisk, d::CDisk) = (inv(a), inv(b), inv(c), inv(d))
@inline function op_sqr(a::CDisk)
    A = abs_up(a.m)
    # op_sqr(ComplexF64) has Euclidean midpoint error ≤ √(3.1^2 + 1) u |m|^2 + 2η < 4u A^2 + floatmin
    r = up(fma(2.0 * A + a.r, a.r, 4 * BALL_U * (A * A)))
    return CDisk(op_sqr(a.m), r)
end

@noinline function Base.inv(b::CDisk)
    isfinite(b) || return NODISK
    a = abs_down(b.m)
    (isfinite(a) && a > b.r) || return NODISK
    # Avoid squaring `a` so |m| ∈ [1e-300, 1e300] never prematurely underflows/overflows:
    # r / (a * (a - r)) = (r / a) / (a * (1 - r / a)).
    s = iszero(b.r) ? 0.0 : fma(b.r / a, 1.0 + 0x1p-51, floatmin(Float64))
    s < 1.0 || return NODISK
    a_minus_r = (a * (1.0 - s)) * (1.0 - 0x1p-50) - floatmin(Float64)
    a_minus_r > 0.0 || return NODISK
    m = inv(b.m)
    isfinite(m) || return NODISK
    return CDisk(m, up(s / a_minus_r + 8 * BALL_U * abs_up(m)))
end

@inline rot_i(z::CDisk) = CDisk(complex(-imag(z.m), real(z.m)), z.r)

# Reduce to |z| ≤ 1/2 by binary halving and evaluate degree-16 Horner polynomial.
# Taylor remainder: |∑_{j≥17} z^j / j!| ≤ exp(1/2) (1/2)^17 / 17! < 2^-64.
@noinline function Base.exp(z::CDisk)
    isfinite(z) || return NODISK
    k = 0
    while disk_mag(z) > 0.5
        z = _half_disk(z)
        k += 1
        k > 1024 && return NODISK
    end
    v = one(CDisk)
    for j in 16:-1:1
        a = 1.0 / j
        v = one(CDisk) + (z * v) * CDisk(complex(a), eps(a))
    end
    v = CDisk(v.m, up(v.r + 0x1p-64))
    for _ in 1:k
        v = op_sqr(v)
        isfinite(v) || return NODISK
    end
    return v
end

@noinline function Base.expm1(z::CDisk)
    isfinite(z) || return NODISK
    if disk_mag(z) <= 0.5
        v = one(CDisk)
        for j in 17:-1:2
            a = 1.0 / j
            v = one(CDisk) + (z * v) * CDisk(complex(a), eps(a))
        end
        v = z * v
        return CDisk(v.m, up(v.r + 0x1p-64))
    end
    return exp(z) - one(CDisk)
end

###############################################################################
## DDDisk: Double-double midpoint + Float64 Euclidean radius
###############################################################################

# For any finite Float64s a, b, fl(a + b) = (a + b) / (1 + δ) with |δ| ≤ u (exact underflow),
# so |a + b| ≤ (1 + u) |fl(a + b)| and |a + b| ≥ (1 - u) |fl(a + b)| even under cancellation.
@inline function dd_abs_up(b::DDDisk)
    return abs_up(ComplexF64(b.rh + b.rl, b.ih + b.il)) * (1.0 + 0x1p-51)
end
@inline dd_l1(b::DDDisk) = ddup(abs(b.rh + b.rl) + abs(b.ih + b.il))
@inline function dd_abs_down(b::DDDisk)
    mr = b.rh + b.rl
    mi = b.ih + b.il
    (isfinite(mr) && isfinite(mi)) || return NaN
    return abs_down(ComplexF64(mr, mi)) * (1.0 - 0x1p-51)
end

"Upper bound on `|z|` for every `z ∈ b`."
@inline dddisk_mag(b::DDDisk) = ddup(dd_abs_up(b) + b.r)

DDDisk(x::Float64) = DDDisk(x, 0.0, 0.0, 0.0, 0.0)
DDDisk(z::ComplexF64) = DDDisk(real(z), 0.0, imag(z), 0.0, 0.0)
@inline DDDisk(x::Int32) = DDDisk(Float64(x), 0.0, 0.0, 0.0, 0.0)
@inline DDDisk(x::Int64) = DDDisk(Float64x2(x))
@inline DDDisk(x::Float64x2) = DDDisk(x._limbs[1], x._limbs[2], 0.0, 0.0, 0.0)
@inline DDDisk(z::ComplexDF64) =
    DDDisk(real(z)._limbs[1], real(z)._limbs[2], imag(z)._limbs[1], imag(z)._limbs[2], 0.0)
@inline function DDDisk(x::Float64x4)
    r1, r2, r3, r4 = x._limbs
    re = abs(r3) + abs(r4)
    return DDDisk(r1, r2, 0.0, 0.0, re == 0.0 ? 0.0 : ddup(re))
end
@inline function DDDisk(z::ComplexQD)
    r1, r2, r3, r4 = real(z)._limbs
    i1, i2, i3, i4 = imag(z)._limbs
    re = abs(r3) + abs(r4)
    ie = abs(i3) + abs(i4)
    err = (re == 0.0 && ie == 0.0) ? 0.0 : ddup(abs_up(ComplexF64(re, ie)))
    return DDDisk(r1, r2, i1, i2, err)
end
DDDisk(b::DDDisk) = b
@inline DDDisk(b::CDisk) = DDDisk(real(b.m), 0.0, imag(b.m), 0.0, b.r)
function DDDisk(z::Number)
    (ah, al, ae), (bh, bl, be) = dd_split(real(z)), dd_split(imag(z))
    r = (ae == 0.0 && be == 0.0) ? 0.0 : ddup(abs_up(ComplexF64(ae, be)))
    return DDDisk(ah, al, bh, bl, r)
end

Base.zero(::Type{DDDisk}) = DDDisk(0.0, 0.0, 0.0, 0.0, 0.0)
Base.one(::Type{DDDisk}) = DDDisk(1.0, 0.0, 0.0, 0.0, 0.0)
Base.iszero(b::DDDisk) =
    iszero(b.rh) & iszero(b.rl) & iszero(b.ih) & iszero(b.il) & iszero(b.r)
Base.isfinite(b::DDDisk) =
    isfinite(b.rh) & isfinite(b.rl) & isfinite(b.ih) & isfinite(b.il) & isfinite(b.r)
Base.show(io::IO, b::DDDisk) =
    print(io, "DDDisk((", b.rh, " + ", b.rl, ") + (", b.ih, " + ", b.il, ")im ± ", b.r, ")")

@inline Base.:-(a::DDDisk) = DDDisk(-a.rh, -a.rl, -a.ih, -a.il, a.r)
@noinline function Base.:+(a::DDDisk, b::DDDisk)
    rh, rl, e1 = dd_add(a.rh, a.rl, b.rh, b.rl)
    ih, il, e2 = dd_add(a.ih, a.il, b.ih, b.il)
    # Euclidean midpoint error ≤ √((u e1)^2 + (u e2)^2) ≤ u (e1 + e2)
    return DDDisk(rh, rl, ih, il, ddup(a.r + b.r + BALL_U * (e1 + e2)))
end
@noinline Base.:-(a::DDDisk, b::DDDisk) = a + (-b)

@noinline function Base.:*(a::DDDisk, b::DDDisk)
    p1h, p1l, e1 = dd_mul(a.rh, a.rl, b.rh, b.rl)
    p2h, p2l, e2 = dd_mul(a.ih, a.il, b.ih, b.il)
    rh, rl, e3 = dd_add(p1h, p1l, -p2h, -p2l)
    p3h, p3l, e4 = dd_mul(a.rh, a.rl, b.ih, b.il)
    p4h, p4l, e5 = dd_mul(a.ih, a.il, b.rh, b.rl)
    ih, il, e6 = dd_add(p3h, p3l, p4h, p4l)
    e = BALL_U * ((e1 + e2 + e3) + (e4 + e5 + e6))
    A = dd_abs_up(a)
    B = dd_abs_up(b)
    r = fma(B, a.r, fma(A, b.r, fma(a.r, b.r, e)))
    return DDDisk(rh, rl, ih, il, ddup(r))
end

@noinline function op_sqr(a::DDDisk)
    p1h, p1l, e1 = dd_mul(a.rh, a.rl, a.rh, a.rl)
    p2h, p2l, e2 = dd_mul(a.ih, a.il, a.ih, a.il)
    rh, rl, e3 = dd_add(p1h, p1l, -p2h, -p2l)
    p3h, p3l, e4 = dd_mul(a.rh, a.rl, a.ih, a.il)
    ih, il = 2.0 * p3h, 2.0 * p3l # exact binary doubling (overflow caught by isfinite)
    e = BALL_U * ((e1 + e2 + e3) + 2.0 * e4)
    A = dd_abs_up(a)
    r = fma(2.0 * A + a.r, a.r, e)
    return DDDisk(rh, rl, ih, il, ddup(r))
end

@noinline function Base.inv(b::DDDisk)
    isfinite(b) || return NODDDISK
    scale = max(abs(b.rh), abs(b.ih), abs(b.rl), abs(b.il))
    scale == 0.0 && return NODDDISK
    if scale > 0x1p500 || scale < 0x1p-500
        k = Base.exponent(scale)
        r_s = ldexp(b.r, -k)
        k > 0 && (r_s = ddup(r_s))
        b_s = DDDisk(ldexp(b.rh, -k), ldexp(b.rl, -k), ldexp(b.ih, -k), ldexp(b.il, -k), r_s)
        inv_s = inv(b_s)
        isfinite(inv_s) || return NODDDISK
        res = DDDisk(
            ldexp(inv_s.rh, -k), ldexp(inv_s.rl, -k),
            ldexp(inv_s.ih, -k), ldexp(inv_s.il, -k), ddup(ldexp(inv_s.r, -k))
        )
        return isfinite(res) ? res : NODDDISK
    end
    a_lo = dd_abs_down(b)
    lb = (a_lo - b.r) * (1.0 - 0x1p-50) - floatmin(Float64)
    (isfinite(lb) && lb > 0.0) || return NODDDISK
    y = inv(ComplexF64(b.rh + b.rl, b.ih + b.il))
    isfinite(y) || return NODDDISK
    Y = DDDisk(y)
    m = DDDisk(b.rh, b.rl, b.ih, b.il, 0.0)
    E = one(DDDisk) - m * Y
    Q = Y + Y * E
    q = DDDisk(Q.rh, Q.rl, Q.ih, Q.il, 0.0)
    e = dddisk_mag(one(DDDisk) - q * b)
    isfinite(e) || return NODDDISK
    return DDDisk(q.rh, q.rl, q.ih, q.il, ddup(e / lb))
end

@inline rot_i(b::DDDisk) = DDDisk(-b.ih, -b.il, b.rh, b.rl, b.r)

const DDDISK_INV_INT = (
    DDDisk(1.0, 0.0, 0.0, 0.0, 0.0),
    DDDisk(0.5, 0.0, 0.0, 0.0, 0.0),
    DDDisk(0.3333333333333333, 1.850371707708594e-17, 0.0, 0.0, 1.0271626370065553e-33),
    DDDisk(0.25, 0.0, 0.0, 0.0, 0.0),
    DDDisk(0.2, -1.1102230246251566e-17, 0.0, 0.0, 6.162975822039332e-34),
    DDDisk(0.16666666666666666, 9.25185853854297e-18, 0.0, 0.0, 5.135813185032777e-34),
    DDDisk(0.14285714285714285, 7.93016446160826e-18, 0.0, 0.0, 4.402125587170951e-34),
    DDDisk(0.125, 0.0, 0.0, 0.0, 0.0),
    DDDisk(0.1111111111111111, 6.1679056923619804e-18, 0.0, 0.0, 3.4238754566885183e-34),
    DDDisk(0.1, -5.551115123125783e-18, 0.0, 0.0, 3.081487911019666e-34),
    DDDisk(0.09090909090909091, -2.523234146875356e-18, 0.0, 0.0, 7.003381615953787e-35),
    DDDisk(0.08333333333333333, 4.625929269271485e-18, 0.0, 0.0, 2.5679065925163883e-34),
    DDDisk(0.07692307692307693, -4.270088556250602e-18, 0.0, 0.0, 2.3703753161689742e-34),
    DDDisk(0.07142857142857142, 3.96508223080413e-18, 0.0, 0.0, 2.2010627935854756e-34),
    DDDisk(0.06666666666666667, 9.251858538542971e-19, 0.0, 0.0, 1.283953296258194e-35),
    DDDisk(0.0625, 0.0, 0.0, 0.0, 0.0),
    DDDisk(0.058823529411764705, 8.163404592832033e-19, 0.0, 0.0, 1.1328999672866419e-35),
    DDDisk(0.05555555555555555, 3.0839528461809902e-18, 0.0, 0.0, 1.7119377283442592e-34),
    DDDisk(0.05263157894736842, 2.921639538487254e-18, 0.0, 0.0, 1.6218357426419296e-34),
    DDDisk(0.05, -2.7755575615628915e-18, 0.0, 0.0, 1.540743955509833e-34),
    DDDisk(0.047619047619047616, 2.64338815386942e-18, 0.0, 0.0, 1.4673751957236507e-34),
    DDDisk(0.045454545454545456, -1.261617073437678e-18, 0.0, 0.0, 3.5016908079768936e-35),
    DDDisk(0.043478260869565216, 1.206764157201257e-18, 0.0, 0.0, 3.3494433815431155e-35),
    DDDisk(0.041666666666666664, 2.3129646346357427e-18, 0.0, 0.0, 1.2839532962581942e-34),
)

@noinline function Base.exp(z::DDDisk)
    isfinite(z) || return NODDDISK
    k = 0
    while dddisk_mag(z) > 0.25
        z = _half_disk(z)
        k += 1
        k > 1024 && return NODDDISK
    end
    v = one(DDDisk)
    @inbounds for j in 24:-1:1
        v = one(DDDisk) + (z * v) * DDDISK_INV_INT[j]
    end
    v = DDDisk(v.rh, v.rl, v.ih, v.il, ddup(v.r + 0x1p-130))
    for _ in 1:k
        v = op_sqr(v)
        isfinite(v) || return NODDDISK
    end
    return v
end

@noinline function Base.expm1(z::DDDisk)
    isfinite(z) || return NODDDISK
    if dddisk_mag(z) <= 0.25
        v = one(DDDisk)
        @inbounds for j in 24:-1:2
            v = one(DDDisk) + (z * v) * DDDISK_INV_INT[j]
        end
        v = z * v
        return DDDisk(v.rh, v.rl, v.ih, v.il, ddup(v.r + 0x1p-130))
    end
    return exp(z) - one(DDDisk)
end

###############################################################################
## CDiskVec{W}: W-wide cross-path SIMD Euclidean complex disks
###############################################################################

struct CDiskVec{W} <: AbstractDisk
    mr::NTuple{W, Float64}
    mi::NTuple{W, Float64}
    r::NTuple{W, Float64}
end

const CDiskVec4 = CDiskVec{4}
const CDiskVec8 = CDiskVec{8}

@inline CDiskVec{W}(d::CDisk) where {W} =
    CDiskVec{W}(_vsplat(real(d.m), Val(W)), _vsplat(imag(d.m), Val(W)), _vsplat(d.r, Val(W)))
@inline CDiskVec{W}(d::CDiskVec{W}) where {W} = d
@inline CDiskVec{W}(x::Number) where {W} = CDiskVec{W}(CDisk(x))

@inline Base.zero(::Type{CDiskVec{W}}) where {W} =
    CDiskVec{W}(_vsplat(0.0, Val(W)), _vsplat(0.0, Val(W)), _vsplat(0.0, Val(W)))
@inline Base.one(::Type{CDiskVec{W}}) where {W} =
    CDiskVec{W}(_vsplat(1.0, Val(W)), _vsplat(0.0, Val(W)), _vsplat(0.0, Val(W)))
@inline Base.convert(::Type{CDiskVec{W}}, d::CDiskVec{W}) where {W} = d
@inline Base.convert(::Type{CDiskVec{W}}, x::Number) where {W} = CDiskVec{W}(x)
Base.promote_rule(::Type{CDiskVec{W}}, ::Type{<:Number}) where {W} = CDiskVec{W}
@inline _nodisk(::Type{CDiskVec{W}}) where {W} = CDiskVec{W}(NODISK)
@inline lane(d::CDiskVec, k::Int) = @inbounds CDisk(ComplexF64(d.mr[k], d.mi[k]), d.r[k])

@inline _vup(r::NTuple{W, Float64}) where {W} =
    _vfma_s(1.0 + 0x1p-49, r, _vsplat(floatmin(Float64), Val(W)))

@inline _vabs_up(mr::NTuple{W, Float64}, mi::NTuple{W, Float64}) where {W} =
    _vabs_up_simd(mr, mi)

@inline Base.:-(a::CDiskVec{W}) where {W} = CDiskVec{W}(_vneg(a.mr), _vneg(a.mi), a.r)
@inline function Base.:+(a::CDiskVec{W}, b::CDiskVec{W}) where {W}
    mr = _vadd(a.mr, b.mr)
    mi = _vadd(a.mi, b.mi)
    l1v = _vadd(_vabs(mr), _vabs(mi))
    return CDiskVec{W}(mr, mi, _vup(_vfma_s(BALL_U, l1v, _vadd(a.r, b.r))))
end
@inline function Base.:-(a::CDiskVec{W}, b::CDiskVec{W}) where {W}
    mr = _vsub(a.mr, b.mr)
    mi = _vsub(a.mi, b.mi)
    l1v = _vadd(_vabs(mr), _vabs(mi))
    return CDiskVec{W}(mr, mi, _vup(_vfma_s(BALL_U, l1v, _vadd(a.r, b.r))))
end
@inline function Base.:*(a::CDiskVec{W}, b::CDiskVec{W}) where {W}
    A = _vabs_up(a.mr, a.mi)
    B = _vabs_up(b.mr, b.mi)
    mr = _vfnma(a.mi, b.mi, _vmul(a.mr, b.mr))
    mi = _vfma(a.mr, b.mi, _vmul(a.mi, b.mr))
    r = _vup(_vfma(B, a.r, _vfma(A, b.r, _vfma(a.r, b.r, _vscale(4 * BALL_U, _vmul(A, B))))))
    return CDiskVec{W}(mr, mi, r)
end
@inline function op_mul(a::ComplexF64, b::CDiskVec{W}) where {W}
    ar, ai = reim(a)
    A = abs_up(a)
    mr = _vfnma_s(ai, b.mi, _vscale(ar, b.mr))
    mi = _vfma_s(ar, b.mi, _vscale(ai, b.mr))
    l1b = _vadd(_vabs(b.mr), _vabs(b.mi))
    r = _vup(_vfma_s(A, b.r, _vscale(4 * BALL_U * A, l1b)))
    return CDiskVec{W}(mr, mi, r)
end
@inline function op_muladd(a::ComplexF64, b::CDiskVec{W}, c::CDiskVec{W}) where {W}
    ar, ai = reim(a)
    A = abs_up(a)
    mr = _vfnma_s(ai, b.mi, _vfma_s(ar, b.mr, c.mr))
    mi = _vfma_s(ar, b.mi, _vfma_s(ai, b.mr, c.mi))
    l1b = _vadd(_vabs(b.mr), _vabs(b.mi))
    l1m = _vadd(_vabs(mr), _vabs(mi))
    r = _vup(_vfma_s(A, b.r, _vadd(c.r, _vfma_s(4 * BALL_U * A, l1b, _vscale(2 * BALL_U, l1m)))))
    return CDiskVec{W}(mr, mi, r)
end
@inline function op_submul(a::ComplexF64, b::CDiskVec{W}, c::CDiskVec{W}) where {W}
    ar, ai = reim(a)
    A = abs_up(a)
    mr = _vfma_s(ai, b.mi, _vfnma_s(ar, b.mr, c.mr))
    mi = _vfnma_s(ar, b.mi, _vfnma_s(ai, b.mr, c.mi))
    l1b = _vadd(_vabs(b.mr), _vabs(b.mi))
    l1m = _vadd(_vabs(mr), _vabs(mi))
    r = _vup(_vfma_s(A, b.r, _vadd(c.r, _vfma_s(4 * BALL_U * A, l1b, _vscale(2 * BALL_U, l1m)))))
    return CDiskVec{W}(mr, mi, r)
end
@inline _op_inv4(a::CDiskVec{W}, b::CDiskVec{W}, c::CDiskVec{W}, d::CDiskVec{W}) where {W} =
    (inv(a), inv(b), inv(c), inv(d))
@inline function op_sqr(a::CDiskVec{W}) where {W}
    A = _vabs_up(a.mr, a.mi)
    mr = _vfnma(a.mi, a.mi, _vmul(a.mr, a.mr))
    mi = _vmul(_vadd(a.mr, a.mr), a.mi)
    r = _vup(_vfma(_vadd(_vadd(A, A), a.r), a.r, _vscale(4 * BALL_U, _vmul(A, A))))
    return CDiskVec{W}(mr, mi, r)
end

@inline function _pack_cdisk_lanes(ds::NTuple{W, CDisk}) where {W}
    return CDiskVec{W}(
        ntuple(w -> @inbounds(real(ds[w].m)), Val(W)),
        ntuple(w -> @inbounds(imag(ds[w].m)), Val(W)),
        ntuple(w -> @inbounds(ds[w].r), Val(W)),
    )
end
@noinline Base.inv(a::CDiskVec{W}) where {W} =
    _pack_cdisk_lanes(ntuple(w -> inv(lane(a, w)), Val(W)))
@noinline Base.exp(a::CDiskVec{W}) where {W} =
    _pack_cdisk_lanes(ntuple(w -> exp(lane(a, w)), Val(W)))
@noinline Base.expm1(a::CDiskVec{W}) where {W} =
    _pack_cdisk_lanes(ntuple(w -> expm1(lane(a, w)), Val(W)))
@inline rot_i(a::CDiskVec{W}) where {W} = CDiskVec{W}(_vneg(a.mi), a.mr, a.r)
@inline _half_disk(a::CDiskVec{W}) where {W} =
    CDiskVec{W}(_vscale(0.5, a.mr), _vscale(0.5, a.mi), _vup(_vscale(0.5, a.r)))
