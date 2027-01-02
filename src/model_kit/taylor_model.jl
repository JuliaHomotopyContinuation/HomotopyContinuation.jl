# Normalized degree-3 Taylor models (`TaylorModel3{B}`) on `τ ∈ [0, 1]` with `c4 * τ^4`
# factored remainder enclosure, supporting `B ∈ {CDisk, DDDisk, Acb}`.
#
# A `TaylorModel3{B}(c0, c1, c2, c3, c4)` represents the set of functions `f : [0, 1] → ℂ`
# of the form
#     f(τ) = c0 + c1 τ + c2 τ^2 + c3 τ^3 + r(τ) τ^4,   with r(τ) ∈ c4 ∀ τ ∈ [0, 1].
#
# Because the `τ^4` factor is preserved explicitly, shrinking the evaluation interval from
# `[0, 1]` to `[0, α]` via `eval_tm_range_centered(T, α)` shrinks the remainder by `α^4`
# without re-evaluating the polynomial system.

struct TaylorModel3{B <: Number} <: Number
    c0::B
    c1::B
    c2::B
    c3::B
    c4::B
end

const NOTM_CDISK = TaylorModel3(NODISK, NODISK, NODISK, NODISK, NODISK)
const NOTM_DDDISK = TaylorModel3(NODDDISK, NODDDISK, NODDDISK, NODDDISK, NODDDISK)
const _CDISK_SIXTH = CDisk(ComplexF64(0.16666666666666666, 0.0), 3.700743415417197e-17)
const _DDDISK_SIXTH = DDDisk(0.16666666666666666, 9.25185853854297e-18, 0.0, 0.0, 5.135813185032777e-34)

###############################################################################
## Acb precision-preserving scalar helpers & unified TaylorModel3 traits
###############################################################################

@noinline function _acb_from_exact(c::Number, prec::Int)
    dst = Acb(prec = prec)
    if c isa Acb || c isa AcbRef
        Arblib.set!(dst, c)
    elseif c isa Complex
        _set_acb_real_const!(Arblib.realref(dst), real(c))
        _set_acb_real_const!(Arblib.imagref(dst), imag(c))
    elseif c isa Real
        _set_acb_real_const!(Arblib.realref(dst), c)
        Arblib.zero!(Arblib.imagref(dst))
    elseif c isa CDisk
        Arblib.set!(dst, c.m)
        if !iszero(c.r)
            err = Arblib.Mag(c.r)
            Arblib.add_error!(Arblib.realref(dst), err)
            Arblib.add_error!(Arblib.imagref(dst), err)
        end
    elseif c isa DDDisk
        _set_acb_dd!(Arblib.realref(dst), c.rh, c.rl, prec)
        _set_acb_dd!(Arblib.imagref(dst), c.ih, c.il, prec)
        if !iszero(c.r)
            err = Arblib.Mag(c.r)
            Arblib.add_error!(Arblib.realref(dst), err)
            Arblib.add_error!(Arblib.imagref(dst), err)
        end
    else
        Arblib.set!(dst, ComplexF64(c))
    end
    return dst
end

@noinline function _set_acb_dd!(dst, h::Float64, l::Float64, prec::Int)
    if iszero(l)
        Arblib.set!(dst, h)
    else
        # Sum both finite Float64 limbs exactly in 2100-bit Arb before copying to `dst`.
        prec_ex = max(prec, precision(dst), 2100)
        acc = Arblib.Arb(prec = prec_ex)
        tmp = Arblib.Arb(prec = prec_ex)
        Arblib.set!(acc, h)
        Arblib.set!(tmp, l)
        Arblib.add!(acc, acc, tmp)
        Arblib.set!(dst, acc)
    end
    return dst
end

# Exact zero-radius Arb representation of a Float64x2 without discarding limb separation.
@noinline function _arb_from_dd_exact(x::Float64x2, min_prec::Int)
    h, l = x._limbs[1], x._limbs[2]
    if iszero(l) || !isfinite(h) || !isfinite(l)
        a = Arblib.Arb(prec = min_prec)
        Arblib.set!(a, h)
        return a
    end
    a = Arblib.Arb(prec = min_prec)
    _set_acb_dd!(a, h, l, min_prec)
    Bool(Arblib.is_exact(a)) && return a
    ex = Arblib.Arb(prec = max(min_prec, 2100))
    tmp = Arblib.Arb(prec = max(min_prec, 2100))
    Arblib.set!(ex, h)
    Arblib.set!(tmp, l)
    Arblib.add!(ex, ex, tmp)
    return ex
end

for (fn, afn) in (
        (:_acb_neg, :neg!), (:_acb_sqr, :sqr!), (:_acb_inv, :inv!),
        (:_acb_exp, :exp!), (:_acb_expm1, :expm1!), (:_acb_rot_i, :mul_onei!),
    )
    @eval @noinline function $fn(a::Acb)
        r = Acb(prec = precision(a))
        Arblib.$afn(r, a)
        return r
    end
end
for (fn, afn) in ((:_acb_add, :add!), (:_acb_sub, :sub!), (:_acb_mul, :mul!))
    @eval @noinline function $fn(a::Acb, b::Acb)
        r = Acb(prec = max(precision(a), precision(b)))
        Arblib.$afn(r, a, b)
        return r
    end
end

# Scalar traits unifying `B <: AbstractDisk` (zero-alloc) and `B === Acb` (precision-preserving)
@inline _notm(::Type{CDisk}) = NOTM_CDISK
@inline _notm(::Type{DDDisk}) = NOTM_DDDISK
@noinline function _notm(::Type{Acb}, prec::Int = 256)
    z = Arblib.indeterminate!(Acb(prec = prec))
    return TaylorModel3{Acb}(z, copy(z), copy(z), copy(z), copy(z))
end
@inline _notm_like(::TaylorModel3{B}) where {B} = _notm(B)
@noinline _notm_like(a::TaylorModel3{Acb}) = _notm(Acb, precision(a.c0))

@inline _zero_like(::T) where {T <: AbstractDisk} = zero(T)
@noinline _zero_like(x::Acb) = Acb(prec = precision(x))
@inline _one_like(::T) where {T <: AbstractDisk} = one(T)
@noinline function _one_like(x::Acb)
    o = Acb(prec = precision(x))
    Arblib.one!(o)
    return o
end
@inline _sixth_like(::CDisk) = _CDISK_SIXTH
@inline _sixth_like(::DDDisk) = _DDDISK_SIXTH
@noinline _sixth_like(x::Acb) = _acb_from_exact(1 // 6, precision(x))
@inline _const_like(::T, c::Number) where {T <: AbstractDisk} = T(c)
@noinline _const_like(x::Acb, c::Number) = _acb_from_exact(c, precision(x))

@inline _tm_copy(x::AbstractDisk) = x
@noinline _tm_copy(x::Acb) = copy(x)
@inline _tm_mag(x::CDisk) = disk_mag(x)
@inline _tm_mag(x::DDDisk) = dddisk_mag(x)
@inline _tm_iszero(x) = iszero(x)
@noinline _tm_iszero(x::Acb) = Bool(Arblib.iszero(x))
@inline _tm_isfinite(x) = isfinite(x)
@noinline _tm_isfinite(x::Acb) = Bool(Arblib.isfinite(x))
@inline _tm_is_const(a::TaylorModel3) =
    _tm_iszero(a.c1) && _tm_iszero(a.c2) && _tm_iszero(a.c3) && _tm_iszero(a.c4)
@inline _tm_is_affine(a::TaylorModel3) =
    _tm_iszero(a.c2) && _tm_iszero(a.c3) && _tm_iszero(a.c4)

@inline _tm_neg(a::AbstractDisk) = -a
@noinline _tm_neg(a::Acb) = _acb_neg(a)
@inline _tm_add(a::T, b::T) where {T <: AbstractDisk} = a + b
@noinline _tm_add(a::Acb, b::Acb) = _acb_add(a, b)
@inline _tm_sub(a::T, b::T) where {T <: AbstractDisk} = a - b
@noinline _tm_sub(a::Acb, b::Acb) = _acb_sub(a, b)
@inline _tm_mul(a::T, b::T) where {T <: AbstractDisk} = a * b
@noinline _tm_mul(a::Acb, b::Acb) = _acb_mul(a, b)
@inline _tm_sqr(a::AbstractDisk) = op_sqr(a)
@noinline _tm_sqr(a::Acb) = _acb_sqr(a)
@inline _tm_inv(a::AbstractDisk) = inv(a)
@noinline _tm_inv(a::Acb) = _acb_inv(a)
@inline _tm_exp(a::AbstractDisk) = exp(a)
@noinline _tm_exp(a::Acb) = _acb_exp(a)
@inline _tm_expm1(a::AbstractDisk) = expm1(a)
@noinline _tm_expm1(a::Acb) = _acb_expm1(a)
@inline _tm_rot_i(a::AbstractDisk) = rot_i(a)
@noinline _tm_rot_i(a::Acb) = _acb_rot_i(a)

@inline _double_ball(x::CDisk) = CDisk(2.0 * x.m, up(2.0 * x.r))
@inline _double_ball(x::DDDisk) =
    DDDisk(2.0 * x.rh, 2.0 * x.rl, 2.0 * x.ih, 2.0 * x.il, ddup(2.0 * x.r))
@noinline function _double_ball(x::Acb)
    r = Acb(prec = precision(x))
    Arblib.mul_2exp!(r, x, 1)
    return r
end

@inline function _tm_const(c::B) where {B <: Number}
    z = _zero_like(c)
    return TaylorModel3{B}(c, z, _tm_copy(z), _tm_copy(z), _tm_copy(z))
end

# Constructors & conversions
TaylorModel3(c::B) where {B <: Number} = _tm_const(c)
TaylorModel3{B}(c::B) where {B <: Number} = _tm_const(c)
TaylorModel3{B}(c::Number) where {B <: Number} = _tm_const(convert(B, c))
TaylorModel3{Acb}(c::Number) = _tm_const(_acb_from_exact(c, 256))
TaylorModel3{B}(t::TaylorModel3{B}) where {B <: Number} = t
TaylorModel3{Acb}(t::TaylorModel3{Acb}) = t
TaylorModel3{Acb}(c::Acb) = _tm_const(c)

Base.convert(::Type{TaylorModel3{B}}, x::TaylorModel3{B}) where {B} = x
Base.convert(::Type{TaylorModel3{B}}, x::Number) where {B} = TaylorModel3{B}(x)
Base.promote_rule(::Type{TaylorModel3{B}}, ::Type{<:Number}) where {B} = TaylorModel3{B}
Base.zero(::Type{TaylorModel3{B}}) where {B} =
    TaylorModel3{B}(zero(B), zero(B), zero(B), zero(B), zero(B))
Base.zero(t::TaylorModel3{B}) where {B} = _tm_const(_zero_like(t.c0))
@noinline function zero!(v::AbstractArray{TaylorModel3{Acb}})
    isempty(v) && return v
    z = Acb(prec = precision(v[1].c0))
    @inbounds for idx in eachindex(v)
        v[idx] = TaylorModel3{Acb}(copy(z), copy(z), copy(z), copy(z), copy(z))
    end
    return v
end
Base.one(::Type{TaylorModel3{B}}) where {B} =
    TaylorModel3{B}(one(B), zero(B), zero(B), zero(B), zero(B))
Base.one(t::TaylorModel3{B}) where {B} = _tm_const(_one_like(t.c0))
Base.copy(t::TaylorModel3{B}) where {B} =
    TaylorModel3{B}(copy(t.c0), copy(t.c1), copy(t.c2), copy(t.c3), copy(t.c4))
Base.iszero(t::TaylorModel3) =
    _tm_iszero(t.c0) && _tm_iszero(t.c1) && _tm_iszero(t.c2) && _tm_iszero(t.c3) && _tm_iszero(t.c4)
Base.isfinite(t::TaylorModel3) =
    _tm_isfinite(t.c0) && _tm_isfinite(t.c1) && _tm_isfinite(t.c2) && _tm_isfinite(t.c3) && _tm_isfinite(t.c4)

###############################################################################
## Range-scaling primitives: mul_0_alpha, mul_01, mul_pm1
###############################################################################

"""
    mul_0_alpha(b, α)

Compute an enclosure of `{ t * z : t ∈ [0, α], z ∈ b }` for `α ≥ 0`.
"""
@inline function mul_0_alpha(b::CDisk, α::Float64)
    (iszero(b) || iszero(α)) && return zero(CDisk)
    (isfinite(b) && isfinite(α) && α >= 0.0) || return NODISK
    ha = 0.5 * α
    c = ha * b.m
    ha_up = up(ha)
    r = up(fma(ha_up, abs_up(b.m), fma(α, b.r, BALL_U * abs_up(c))))
    return CDisk(c, r)
end
@inline function mul_0_alpha(b::DDDisk, α::Float64)
    (iszero(b) || iszero(α)) && return zero(DDDisk)
    (isfinite(b) && isfinite(α) && α >= 0.0) || return NODDDISK
    ha = 0.5 * α
    p1h, p1l, e1 = dd_mul(b.rh, b.rl, ha, 0.0)
    p2h, p2l, e2 = dd_mul(b.ih, b.il, ha, 0.0)
    ha_up = ddup(ha)
    r = ddup(fma(ha_up, dd_abs_up(b), fma(α, b.r, BALL_U * (e1 + e2))))
    return DDDisk(p1h, p1l, p2h, p2l, r)
end
@noinline function mul_0_alpha(b::Acb, α::Union{Float64, Arblib.Arb})
    prec = precision(b)
    (Bool(Arblib.iszero(b)) || (α isa Float64 ? iszero(α) : Bool(Arblib.iszero(α)))) &&
        return Acb(prec = prec)
    iv = Arblib.Arb(prec = prec)
    z0 = Arblib.Arb(prec = prec)
    if α isa Float64
        a1 = Arblib.Arb(prec = prec)
        Arblib.set!(a1, α)
        Arblib.union!(iv, z0, a1)
    else
        Arblib.union!(iv, z0, α)
    end
    res = Acb(prec = prec)
    Arblib.mul!(res, b, iv)
    return res
end

"""
    mul_01(b)

Compute an enclosure of `{ t * z : t ∈ [0, 1], z ∈ b }`.
"""
@inline mul_01(b::CDisk) = iszero(b) ? zero(CDisk) :
    (isfinite(b) ? CDisk(0.5 * b.m, up(0.5 * abs_up(b.m) + b.r)) : NODISK)
@inline mul_01(b::DDDisk) = iszero(b) ? zero(DDDisk) :
    (isfinite(b) ? DDDisk(0.5 * b.rh, 0.5 * b.rl, 0.5 * b.ih, 0.5 * b.il, ddup(0.5 * dd_abs_up(b) + b.r)) : NODDDISK)
@noinline function mul_01(b::Acb)
    prec = precision(b)
    Bool(Arblib.iszero(b)) && return Acb(prec = prec)
    iv = Arblib.Arb(prec = prec)
    Arblib.set!(iv, 0.5)
    Arblib.add_error!(iv, Arblib.Mag(0.5))
    res = Acb(prec = prec)
    Arblib.mul!(res, b, iv)
    return res
end

"""
    mul_pm1(b, h)

Compute an enclosure of `{ u * z : u ∈ [-h, h], z ∈ b }` for `h ≥ 0`.
"""
@inline function mul_pm1(b::CDisk, h::Float64)
    (iszero(b) || iszero(h)) && return zero(CDisk)
    (isfinite(b) && isfinite(h) && h >= 0.0) || return NODISK
    return CDisk(0.0 + 0.0im, up(h * disk_mag(b)))
end
@inline function mul_pm1(b::DDDisk, h::Float64)
    (iszero(b) || iszero(h)) && return zero(DDDisk)
    (isfinite(b) && isfinite(h) && h >= 0.0) || return NODDDISK
    return DDDisk(0.0, 0.0, 0.0, 0.0, ddup(h * dddisk_mag(b)))
end
@noinline function mul_pm1(b::Acb, h::Union{Float64, Arblib.Arb})
    prec = precision(b)
    (Bool(Arblib.iszero(b)) || (h isa Float64 ? iszero(h) : Bool(Arblib.iszero(h)))) &&
        return Acb(prec = prec)
    iv = Arblib.Arb(prec = prec)
    Arblib.add_error!(iv, h isa Float64 ? Arblib.Mag(h) : h)
    res = Acb(prec = prec)
    Arblib.mul!(res, b, iv)
    return res
end

###############################################################################
## Evaluation primitives: eval_tm_range, eval_tm_range_centered, eval_tm_at
###############################################################################

"""
    eval_tm_range(T::TaylorModel3{B}, α::Float64)

Compute an enclosure of the values `T(τ)` for `τ ∈ [0, α]`, where `0 ≤ α ≤ 1`. This uses the Horner scheme.
See also `eval_tm_range_centered`.
"""
@inline function eval_tm_range(T::TaylorModel3{B}, α::Float64) where {B}
    r = mul_0_alpha(T.c4, α)
    r = mul_0_alpha(_tm_add(T.c3, r), α)
    r = mul_0_alpha(_tm_add(T.c2, r), α)
    r = mul_0_alpha(_tm_add(T.c1, r), α)
    return _tm_add(T.c0, r)
end

"""
    eval_tm_range_centered(T::TaylorModel3{B}, α::Float64)

Compute an enclosure of the values `T(τ)` for `τ ∈ [0, α]`, where `0 ≤ α ≤ 1`. For this, the cubic part of `T` is
expanded at the midpoint `m = α/2`. The enclosure uses that `u = τ - m` satisfies `u^2 ∈ [0, (α/2)^2]` and
that the factor `τ^4` of the remainder is in `[0, α^4]`.
"""
@inline function eval_tm_range_centered(T::TaylorModel3{B}, α::Float64) where {B}
    (_tm_is_const(T) || iszero(α)) && return _tm_copy(T.c0)
    if _tm_is_affine(T)
        return _tm_add(T.c0, mul_0_alpha(T.c1, α))
    end
    if B === Acb
        prec = precision(T.c0)
        h_val = Arblib.Arb(prec = prec)
        Arblib.set!(h_val, α)
        Arblib.mul_2exp!(h_val, h_val, -1)
        mB = Acb(prec = prec)
        Arblib.set!(Arblib.realref(mB), h_val)
        h2_val = Arblib.Arb(prec = prec); Arblib.sqr!(h2_val, h_val)
        a4_val = Arblib.Arb(prec = prec); Arblib.set!(a4_val, α)
        Arblib.sqr!(a4_val, a4_val); Arblib.sqr!(a4_val, a4_val)
    else
        m = 0.5 * α
        h_val = (m + m == α) ? m : up(m)
        mB = _const_like(T.c0, m)
        h2_val = up(h_val * h_val)
        α2_up = up(α * α)
        a4_val = up(α2_up * α2_up)
    end
    two = _const_like(T.c0, 2)
    three = _const_like(T.c0, 3)
    p0 = _tm_add(T.c0, _tm_mul(mB, _tm_add(T.c1, _tm_mul(mB, _tm_add(T.c2, _tm_mul(mB, T.c3))))))
    p1 = _tm_add(T.c1, _tm_mul(mB, _tm_add(_tm_mul(two, T.c2), _tm_mul(_tm_mul(three, mB), T.c3))))
    p2 = _tm_add(T.c2, _tm_mul(_tm_mul(three, mB), T.c3))
    q = mul_0_alpha(p2, h2_val)
    odd = mul_pm1(_tm_add(p1, mul_0_alpha(T.c3, h2_val)), h_val)
    rem = mul_0_alpha(T.c4, a4_val)
    return _tm_add(_tm_add(p0, q), _tm_add(odd, rem))
end

"""
    eval_tm_at(T::TaylorModel3{B}, τ::B)

Compute an enclosure of the values of `T` on the disk `τ`, which contains a number in `[0, 1]`.
"""
@inline function eval_tm_at(T::TaylorModel3{B}, τ::B) where {B}
    return _tm_add(T.c0, _tm_mul(τ, _tm_add(T.c1, _tm_mul(τ, _tm_add(T.c2, _tm_mul(τ, _tm_add(T.c3, _tm_mul(τ, T.c4))))))))
end

###############################################################################
## TaylorModel3 arithmetic (+, -, *, op_sqr, inv, /, ^, exp, sin, cos, ...)
###############################################################################

@inline Base.:-(a::TaylorModel3{CDisk}) =
    TaylorModel3{CDisk}(-a.c0, -a.c1, -a.c2, -a.c3, -a.c4)
@inline Base.:+(a::TaylorModel3{CDisk}, b::TaylorModel3{CDisk}) =
    TaylorModel3{CDisk}(a.c0 + b.c0, a.c1 + b.c1, a.c2 + b.c2, a.c3 + b.c3, a.c4 + b.c4)
@inline Base.:-(a::TaylorModel3{CDisk}, b::TaylorModel3{CDisk}) =
    TaylorModel3{CDisk}(a.c0 - b.c0, a.c1 - b.c1, a.c2 - b.c2, a.c3 - b.c3, a.c4 - b.c4)

@noinline Base.:-(a::TaylorModel3{B}) where {B} =
    TaylorModel3{B}(_tm_neg(a.c0), _tm_neg(a.c1), _tm_neg(a.c2), _tm_neg(a.c3), _tm_neg(a.c4))

@noinline Base.:+(a::TaylorModel3{B}, b::TaylorModel3{B}) where {B} =
    TaylorModel3{B}(
    _tm_add(a.c0, b.c0), _tm_add(a.c1, b.c1), _tm_add(a.c2, b.c2),
    _tm_add(a.c3, b.c3), _tm_add(a.c4, b.c4),
)

@noinline Base.:-(a::TaylorModel3{B}, b::TaylorModel3{B}) where {B} =
    TaylorModel3{B}(
    _tm_sub(a.c0, b.c0), _tm_sub(a.c1, b.c1), _tm_sub(a.c2, b.c2),
    _tm_sub(a.c3, b.c3), _tm_sub(a.c4, b.c4),
)

@noinline function Base.:*(a::TaylorModel3{B}, b::TaylorModel3{B}) where {B}
    # Fast path 1: constant × TM (5 muls instead of 25)
    if _tm_is_const(a)
        k = a.c0
        return TaylorModel3{B}(
            _tm_mul(k, b.c0), _tm_mul(k, b.c1), _tm_mul(k, b.c2),
            _tm_mul(k, b.c3), _tm_mul(k, b.c4),
        )
    end
    if _tm_is_const(b)
        k = b.c0
        return TaylorModel3{B}(
            _tm_mul(a.c0, k), _tm_mul(a.c1, k), _tm_mul(a.c2, k),
            _tm_mul(a.c3, k), _tm_mul(a.c4, k),
        )
    end
    # Fast path 2: affine × TM (9 muls instead of 25)
    if _tm_is_affine(a)
        a0, a1 = a.c0, a.c1
        d0 = _tm_mul(a0, b.c0)
        d1 = _tm_add(_tm_mul(a0, b.c1), _tm_mul(a1, b.c0))
        d2 = _tm_add(_tm_mul(a0, b.c2), _tm_mul(a1, b.c1))
        d3 = _tm_add(_tm_mul(a0, b.c3), _tm_mul(a1, b.c2))
        d4 = _tm_add(_tm_mul(a0, b.c4), _tm_mul(a1, b.c3))
        d5 = _tm_mul(a1, b.c4)
        return TaylorModel3{B}(d0, d1, d2, d3, _tm_add(d4, mul_01(d5)))
    end
    if _tm_is_affine(b)
        b0, b1 = b.c0, b.c1
        d0 = _tm_mul(a.c0, b0)
        d1 = _tm_add(_tm_mul(a.c0, b1), _tm_mul(a.c1, b0))
        d2 = _tm_add(_tm_mul(a.c1, b1), _tm_mul(a.c2, b0))
        d3 = _tm_add(_tm_mul(a.c2, b1), _tm_mul(a.c3, b0))
        d4 = _tm_add(_tm_mul(a.c3, b1), _tm_mul(a.c4, b0))
        d5 = _tm_mul(a.c4, b1)
        return TaylorModel3{B}(d0, d1, d2, d3, _tm_add(d4, mul_01(d5)))
    end
    # General degree-3 × degree-3: Horner-fold degrees 5..8 onto τ^4
    d0 = _tm_mul(a.c0, b.c0)
    d1 = _tm_add(_tm_mul(a.c0, b.c1), _tm_mul(a.c1, b.c0))
    d2 = _tm_add(_tm_add(_tm_mul(a.c0, b.c2), _tm_mul(a.c1, b.c1)), _tm_mul(a.c2, b.c0))
    d3 = _tm_add(
        _tm_add(_tm_mul(a.c0, b.c3), _tm_mul(a.c1, b.c2)),
        _tm_add(_tm_mul(a.c2, b.c1), _tm_mul(a.c3, b.c0)),
    )
    d4 = _tm_add(
        _tm_add(_tm_mul(a.c0, b.c4), _tm_mul(a.c1, b.c3)),
        _tm_add(_tm_mul(a.c2, b.c2), _tm_add(_tm_mul(a.c3, b.c1), _tm_mul(a.c4, b.c0))),
    )
    d5 = _tm_add(
        _tm_add(_tm_mul(a.c1, b.c4), _tm_mul(a.c2, b.c3)),
        _tm_add(_tm_mul(a.c3, b.c2), _tm_mul(a.c4, b.c1)),
    )
    d6 = _tm_add(_tm_add(_tm_mul(a.c2, b.c4), _tm_mul(a.c3, b.c3)), _tm_mul(a.c4, b.c2))
    d7 = _tm_add(_tm_mul(a.c3, b.c4), _tm_mul(a.c4, b.c3))
    d8 = _tm_mul(a.c4, b.c4)
    rem = _tm_add(d4, mul_01(_tm_add(d5, mul_01(_tm_add(d6, mul_01(_tm_add(d7, mul_01(d8))))))))
    return TaylorModel3{B}(d0, d1, d2, d3, rem)
end

# Exploiting symmetry cuts general TM squaring from 25 muls to 15 muls (and 1 / 3 for const / affine)
@noinline function op_sqr(a::TaylorModel3{B}) where {B}
    z = _zero_like(a.c0)
    if _tm_is_const(a)
        return TaylorModel3{B}(_tm_sqr(a.c0), z, _tm_copy(z), _tm_copy(z), _tm_copy(z))
    end
    if _tm_is_affine(a)
        return TaylorModel3{B}(
            _tm_sqr(a.c0), _double_ball(_tm_mul(a.c0, a.c1)), _tm_sqr(a.c1), z, _tm_copy(z),
        )
    end
    d0 = _tm_sqr(a.c0)
    d1 = _double_ball(_tm_mul(a.c0, a.c1))
    d2 = _tm_add(_double_ball(_tm_mul(a.c0, a.c2)), _tm_sqr(a.c1))
    d3 = _double_ball(_tm_add(_tm_mul(a.c0, a.c3), _tm_mul(a.c1, a.c2)))
    d4 = _tm_add(_double_ball(_tm_add(_tm_mul(a.c0, a.c4), _tm_mul(a.c1, a.c3))), _tm_sqr(a.c2))
    d5 = _double_ball(_tm_add(_tm_mul(a.c1, a.c4), _tm_mul(a.c2, a.c3)))
    d6 = _tm_add(_double_ball(_tm_mul(a.c2, a.c4)), _tm_sqr(a.c3))
    d7 = _double_ball(_tm_mul(a.c3, a.c4))
    d8 = _tm_sqr(a.c4)
    rem = _tm_add(d4, mul_01(_tm_add(d5, mul_01(_tm_add(d6, mul_01(_tm_add(d7, mul_01(d8))))))))
    return TaylorModel3{B}(d0, d1, d2, d3, rem)
end

# Rigorous inversion: 1/a(τ) = q(τ) + (1 - a(τ)q(τ))/a(τ) with exact O(τ^4) remainder
@noinline function Base.inv(a::TaylorModel3{B}) where {B}
    z = _zero_like(a.c0)
    q0 = _tm_inv(a.c0)
    _tm_isfinite(q0) || return _notm_like(a)
    if _tm_is_const(a)
        return TaylorModel3{B}(q0, z, _tm_copy(z), _tm_copy(z), _tm_copy(z))
    end
    q1 = _tm_neg(_tm_mul(q0, _tm_mul(a.c1, q0)))
    q2 = _tm_neg(_tm_mul(q0, _tm_add(_tm_mul(a.c1, q1), _tm_mul(a.c2, q0))))
    q3 = _tm_neg(_tm_mul(q0, _tm_add(_tm_add(_tm_mul(a.c1, q2), _tm_mul(a.c2, q1)), _tm_mul(a.c3, q0))))
    q_tm = TaylorModel3{B}(q0, q1, q2, q3, z)
    e_tm = one(a) - a * q_tm
    inv_range = _tm_inv(eval_tm_range_centered(a, 1.0))
    _tm_isfinite(inv_range) || return _notm_like(a)
    # Low-degree residual (pure rounding, O(u) or O(u^2)) goes into c0; c4 keeps τ^4 factor.
    e_low = eval_tm_range_centered(TaylorModel3{B}(e_tm.c0, e_tm.c1, e_tm.c2, e_tm.c3, _tm_copy(z)), 1.0)
    return TaylorModel3{B}(
        _tm_add(q0, _tm_mul(e_low, inv_range)), q1, q2, q3, _tm_mul(e_tm.c4, inv_range),
    )
end

@inline Base.:/(a::TaylorModel3{B}, b::TaylorModel3{B}) where {B} = a * inv(b)
Base.FastMath.div_fast(a::TaylorModel3{B}, b::TaylorModel3{B}) where {B} = a / b
Base.FastMath.inv_fast(b::TaylorModel3{B}) where {B} = inv(b)
@inline op_cb(a::TaylorModel3) = op_sqr(a) * a

function _tm_pow_pos(a::TaylorModel3{B}, p::Integer) where {B}
    p == 1 && return a
    p == 2 && return op_sqr(a)
    p == 3 && return op_sqr(a) * a
    p == 4 && return op_sqr(op_sqr(a))
    acc = one(a)
    base = a
    e = Int(p)
    while e > 0
        isodd(e) && (acc = acc * base)
        e >>= 1
        e > 0 && (base = op_sqr(base))
    end
    return acc
end
@noinline op_pow_int(a::TaylorModel3, p::Integer) =
    p == 0 ? one(a) : (p > 0 ? _tm_pow_pos(a, p) : inv(_tm_pow_pos(a, -p)))
Base.:^(a::TaylorModel3, p::Integer) = op_pow_int(a, p)

@inline rot_i(a::TaylorModel3{B}) where {B} =
    TaylorModel3{B}(_tm_rot_i(a.c0), _tm_rot_i(a.c1), _tm_rot_i(a.c2), _tm_rot_i(a.c3), _tm_rot_i(a.c4))

@inline function _tm_exp_tail(g_range::B, exp_d::B) where {B <: AbstractDisk}
    g_m = _tm_mag(g_range)
    g2 = up(g_m * g_m)
    g4 = up(g2 * g2)
    tail_r = up(g4 * _tm_mag(exp_d) * (1.0 / 24.0) * (1.0 + 0x1p-50))
    isfinite(tail_r) || return _nodisk(B)
    return B === CDisk ? CDisk(0.0 + 0.0im, tail_r) : DDDisk(0.0, 0.0, 0.0, 0.0, tail_r)
end
@noinline function _tm_exp_tail(g_range::Acb, exp_d::Acb)
    prec = precision(g_range)
    gm = Arblib.Arb(prec = prec)
    Arblib.abs!(gm, g_range)
    Arblib.sqr!(gm, gm)
    Arblib.sqr!(gm, gm)
    em = Arblib.Arb(prec = prec)
    Arblib.abs!(em, exp_d)
    Arblib.mul!(gm, gm, em)
    Arblib.div!(gm, gm, UInt(24))
    tail_b = Acb(prec = prec)
    Arblib.add_error!(Arblib.realref(tail_b), gm)
    Arblib.add_error!(Arblib.imagref(tail_b), gm)
    return tail_b
end

# Holomorphic exponential on TaylorModel3{B}:
# exp(c0 + δ(τ)) = exp(c0) * (1 + δ + δ^2/2 + δ^3/6 + R_exp(δ)), where δ(τ) = τ * g(τ) and
# |R_exp(δ(τ)) / τ^4| ≤ |g(τ)|^4 * max_{s ∈ [0,1]} |exp(s δ(τ))| / 24.
@noinline function Base.exp(a::TaylorModel3{B}) where {B}
    isfinite(a) || return _notm_like(a)
    z = _zero_like(a.c0)
    e0 = _tm_exp(a.c0)
    _tm_isfinite(e0) || return _notm_like(a)
    if _tm_is_const(a)
        return TaylorModel3{B}(e0, z, _tm_copy(z), _tm_copy(z), _tm_copy(z))
    end
    δ = TaylorModel3{B}(z, a.c1, a.c2, a.c3, a.c4)
    δ2 = op_sqr(δ)
    δ3 = δ2 * δ
    half_tm = TaylorModel3{B}(_const_like(a.c0, 1 // 2))
    sixth_tm = TaylorModel3{B}(_sixth_like(a.c0))
    poly = one(a) + δ + half_tm * δ2 + sixth_tm * δ3
    # g(τ) = c1 + c2 τ + c3 τ^2 + c4 τ^3 encloses δ(τ)/τ for τ ∈ [0, 1]
    g_range = eval_tm_range_centered(TaylorModel3{B}(a.c1, a.c2, a.c3, a.c4, _tm_copy(z)), 1.0)
    d_range = mul_01(g_range)
    exp_d = _tm_exp(d_range)
    _tm_isfinite(exp_d) || return _notm_like(a)
    tail_b = _tm_exp_tail(g_range, exp_d)
    _tm_isfinite(tail_b) || return _notm_like(a)
    poly_full = TaylorModel3{B}(poly.c0, poly.c1, poly.c2, poly.c3, _tm_add(poly.c4, tail_b))
    return TaylorModel3{B}(e0) * poly_full
end

@inline _scale_half(a::TaylorModel3{B}) where {B} = TaylorModel3{B}(_const_like(a.c0, 1 // 2)) * a
@noinline Base.sin(a::TaylorModel3{B}) where {B} =
    -(_scale_half(rot_i(exp(rot_i(a)) - exp(-rot_i(a)))))
@noinline Base.cos(a::TaylorModel3{B}) where {B} = _scale_half(exp(rot_i(a)) + exp(-rot_i(a)))
@noinline Base.sinh(a::TaylorModel3{B}) where {B} = _scale_half(exp(a) - exp(-a))
@noinline Base.cosh(a::TaylorModel3{B}) where {B} = _scale_half(exp(a) + exp(-a))
@noinline Base.tan(a::TaylorModel3{B}) where {B} = sin(a) / cos(a)
@noinline Base.tanh(a::TaylorModel3{B}) where {B} = sinh(a) / cosh(a)
@noinline function Base.expm1(a::TaylorModel3{B}) where {B}
    if _tm_is_const(a)
        z = _zero_like(a.c0)
        return TaylorModel3{B}(_tm_expm1(a.c0), z, _tm_copy(z), _tm_copy(z), _tm_copy(z))
    end
    return exp(a) - one(a)
end

for f in (:sqrt, :log, :asin, :acos, :atan, :asinh, :acosh, :atanh, :cbrt, :log1p)
    @eval Base.$f(a::TaylorModel3) = _notm_like(a)
end
Base.:^(a::TaylorModel3, ::Rational) = _notm_like(a)
Base.:^(a::TaylorModel3, ::Arblib.ArbSeries) = _notm_like(a)
Base.:^(a::TaylorModel3, ::Arblib.AcbSeries) = _notm_like(a)
Base.:^(a::TaylorModel3, ::Number) = _notm_like(a)

###############################################################################
## Precision-aware ModelKit.Interpreter support for TaylorModel3{Acb}
###############################################################################

@noinline function arb_tm_interpreter(
        seq::InstructionSequence,
        variables::Vector{Symbol},
        parameters::Vector{Symbol} = Symbol[],
        prec::Int = 256,
    )
    z = TaylorModel3{Acb}(Acb(prec = prec))
    tape = [copy(z) for _ in 1:seq.tape_space_needed]
    _fill_arb_tm_constants!(tape, seq, prec)
    need_pcache = (seq.has_param_stage || seq.has_t_stage) && !isempty(seq.parameters_range)
    p_cache = [copy(z) for _ in 1:(need_pcache ? length(seq.parameters_range) : 0)]
    t_cache = [copy(z) for _ in 1:(seq.has_t_stage ? 1 : 0)]
    I = Interpreter(seq, nothing, tape, variables, parameters, p_cache, false, t_cache, false, nothing)
    _exec_stage!(I, seq.const_instrs, seq.const_runs)
    return I
end

@noinline function _fill_arb_tm_constants!(
        tape::Vector{TaylorModel3{Acb}},
        seq::InstructionSequence,
        prec::Int,
    )
    @inbounds for (k, c) in zip(seq.constants_range, seq.constants)
        tape[k] = TaylorModel3{Acb}(_acb_from_exact(c, prec))
    end
    return tape
end

@noinline function setprecision!(I::Interpreter{Vector{TaylorModel3{Acb}}}, prec::Int)
    !isempty(I.tape) && precision(I.tape[1].c0) == prec && return I
    z = TaylorModel3{Acb}(Acb(prec = prec))
    for buf in (I.tape, I.p_cache, I.t_cache)
        for k in eachindex(buf)
            buf[k] = copy(z)
        end
    end
    I.p_valid = false
    I.t_valid = false
    _fill_arb_tm_constants!(I.tape, I.sequence, prec)
    _exec_stage!(I, I.sequence.const_instrs, I.sequence.const_runs)
    return I
end
