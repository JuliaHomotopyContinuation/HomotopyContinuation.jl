# Fused complex quad-double kernels for `ComplexQD = Complex{Float64x4}`.
#
# Same idea as `complex_dd.jl`: each real or imaginary part of a complex operation is one
# sum of products and addends, renormalized once, instead of a chain of MultiFloats
# operations that each renormalize. The terms of every product are split by order (uᵏ
# relative to the product): orders 0–2 exactly with `two_prod`, order 3 in plain
# arithmetic. Each order is summed with `two_sum`, its rounding errors move to the next
# order, and order 3 is summed in plain arithmetic. The error is O(u⁴) relative to the sum
# of the magnitudes of the terms, as for chained quad-double operations, including under
# cancellation.

const QD = Float64x4

@inline _limbs(x::QD) = x._limbs

# Accumulator (s₀, s₁, s₂, s₃): sᵏ sums the terms of order k (uᵏ relative to the
# products). Adding a term of order k < 3 is a `two_sum` whose rounding error is added at
# order k + 1; order 3 is summed in plain arithmetic.
@inline function _qd_add(s::NTuple{4, Float64}, t::Float64, ::Val{0})
    s0, e = two_sum(s[1], t)
    return _qd_add((s0, s[2], s[3], s[4]), e, Val(1))
end
@inline function _qd_add(s::NTuple{4, Float64}, t::Float64, ::Val{1})
    s1, e = two_sum(s[2], t)
    return _qd_add((s[1], s1, s[3], s[4]), e, Val(2))
end
@inline function _qd_add(s::NTuple{4, Float64}, t::Float64, ::Val{2})
    s2, e = two_sum(s[3], t)
    return (s[1], s[2], s2, s[4] + e)
end
@inline _qd_add(s::NTuple{4, Float64}, t::Float64, ::Val{3}) = (s[1], s[2], s[3], s[4] + t)

@inline function _qd_terms(a::QD, b::QD)
    x1, x2, x3, x4 = _limbs(a)
    y1, y2, y3, y4 = _limbs(b)
    p00, e00 = two_prod(x1, y1)
    p01, e01 = two_prod(x1, y2)
    p10, e10 = two_prod(x2, y1)
    p02, e02 = two_prod(x1, y3)
    p11, e11 = two_prod(x2, y2)
    p20, e20 = two_prod(x3, y1)
    o3 = muladd(x1, y4, muladd(x2, y3, muladd(x3, y2, x4 * y1)))
    return (p00,), (e00, p01, p10), (e01, e10, p02, p11, p20), (e02 + e11 + e20 + o3,)
end
@inline _qd_terms(z::QD) = ((z1, z2, z3, z4) = _limbs(z); ((z1,), (z2,), (z3,), (z4,)))

# s + a*b and s + z using `_qd_terms`
@inline function _qd_add(s::NTuple{4, Float64}, (a, b)::Tuple{QD, QD})
    t0, t1, t2, t3 = _qd_terms(a, b)
    s = _qd_add(s, t0[1], Val(0))
    for v in t1
        s = _qd_add(s, v, Val(1))
    end
    for v in t2
        s = _qd_add(s, v, Val(2))
    end
    return _qd_add(s, t3[1], Val(3))
end
@inline function _qd_add(s::NTuple{4, Float64}, z::QD)
    z1, z2, z3, z4 = _limbs(z)
    s = _qd_add(s, z1, Val(0))
    s = _qd_add(s, z2, Val(1))
    s = _qd_add(s, z3, Val(2))
    return _qd_add(s, z4, Val(3))
end

# Σ aᵢ bᵢ + Σ zⱼ for products ((a₁, b₁), …) and addends (z₁, …), renormalized once
@inline function _qd_sum(prods::Tuple, adds::Tuple = ())
    s = foldl(_qd_add, adds; init = foldl(_qd_add, prods; init = (0.0, 0.0, 0.0, 0.0)))
    return QD(MultiFloats.renormalize(s))
end

# The same sum for few terms: all terms of an order are collected first and summed with
# one running `two_sum`, whose errors move to the next order. Fewer operations than
# `_qd_sum`, but the term tuples get too long for inference beyond two products.
@inline _qd_flat(::Tuple{}) = ()
@inline _qd_flat(ts::Tuple) = (ts[1]..., _qd_flat(Base.tail(ts))...)
@inline _qd_level(t::Tuple{Float64}) = (t[1], ())
@inline function _qd_level(t::Tuple{Float64, Float64, Vararg{Float64}})
    s, e = two_sum(t[1], t[2])
    s′, es = _qd_level((s, Base.tail(Base.tail(t))...))
    return s′, (e, es...)
end
@inline function _qd_sum_short(prods::Tuple, adds::Tuple = ())
    T = (map(p -> _qd_terms(p[1], p[2]), prods)..., map(_qd_terms, adds)...)
    s0, e0 = _qd_level(_qd_flat(map(t -> t[1], T)))
    s1, e1 = _qd_level((_qd_flat(map(t -> t[2], T))..., e0...))
    s2, e2 = _qd_level((_qd_flat(map(t -> t[3], T))..., e1...))
    s3 = +(_qd_flat(map(t -> t[4], T))..., e2...)
    return QD(MultiFloats.renormalize((s0, s1, s2, s3)))
end
@inline _qd_twice(x::QD) = QD(map(l -> 2l, _limbs(x)))

# 2-wide SIMD pairing of real & imaginary quad-double lanes (`!WASM_BUILD`).
@static if !WASM_BUILD
    const _QDPair = MultiFloats.MultiFloatVec{2, Float64, 4}
    @inline _limbs(x::_QDPair) = x._limbs

    @inline function _qdp_terms(a::_QDPair, b::_QDPair)
        x1, x2, x3, x4 = _limbs(a)
        y1, y2, y3, y4 = _limbs(b)
        p00, e00 = two_prod(x1, y1)
        p01, e01 = two_prod(x1, y2)
        p10, e10 = two_prod(x2, y1)
        p02, e02 = two_prod(x1, y3)
        p11, e11 = two_prod(x2, y2)
        p20, e20 = two_prod(x3, y1)
        o3 = fma(x1, y4, fma(x2, y3, fma(x3, y2, x4 * y1)))
        (p00,), (e00, p01, p10), (e01, e10, p02, p11, p20), (e02 + e11 + e20 + o3,)
    end
    @inline _qdp_terms(z::_QDPair) = ((z1, z2, z3, z4) = _limbs(z); ((z1,), (z2,), (z3,), (z4,)))

    @inline _qdp_level(t::Tuple{T}) where {T} = (t[1], ())
    @inline function _qdp_level(t::Tuple{T, T, Vararg{T}}) where {T}
        s, e = two_sum(t[1], t[2])
        s′, es = _qdp_level((s, Base.tail(Base.tail(t))...))
        s′, (e, es...)
    end
    @inline function _qdp_add_chunk(acc, errs, tup)
        for v in tup
            acc, e = two_sum(acc, v)
            errs = errs + e
        end
        acc, errs
    end
    @inline function _qdp_sum_short(prods::Tuple, adds::Tuple = ())
        T = (map(p -> _qdp_terms(p[1], p[2]), prods)..., map(_qdp_terms, adds)...)
        s0, e0 = _qdp_level(_qd_flat(map(t -> t[1], T)))
        s1, e1 = _qdp_level((_qd_flat(map(t -> t[2], T))..., e0...))
        s2, e2 = _qdp_level((_qd_flat(map(t -> t[3], T))..., e1...))
        s3 = +(_qd_flat(map(t -> t[4], T))..., e2...)
        z = _QDPair(MultiFloats.renormalize((s0, s1, s2, s3)))
        @inbounds Complex(z[1], z[2])
    end
    @inline function _qdp_sum_short_pair(prods::Tuple, adds::Tuple = ())
        T = (map(p -> _qdp_terms(p[1], p[2]), prods)..., map(_qdp_terms, adds)...)
        s0, e0 = _qdp_level(_qd_flat(map(t -> t[1], T)))
        s1, e1 = _qdp_level((_qd_flat(map(t -> t[2], T))..., e0...))
        s2, e2 = _qdp_level((_qd_flat(map(t -> t[3], T))..., e1...))
        s3 = +(_qd_flat(map(t -> t[4], T))..., e2...)
        _QDPair(MultiFloats.renormalize((s0, s1, s2, s3)))
    end
    @inline function _qdp_sum4(
            p1::Tuple{_QDPair, _QDPair}, p2::Tuple{_QDPair, _QDPair},
            p3::Tuple{_QDPair, _QDPair}, p4::Tuple{_QDPair, _QDPair}
        )
        t1 = _qdp_terms(p1[1], p1[2]); t2 = _qdp_terms(p2[1], p2[2])
        t3 = _qdp_terms(p3[1], p3[2]); t4 = _qdp_terms(p4[1], p4[2])
        s0a, e0a = two_sum(t1[1][1], t2[1][1])
        s0b, e0b = two_sum(t3[1][1], t4[1][1])
        s0, e0c = two_sum(s0a, s0b)
        a1, ea1 = _qdp_level((t1[2]..., t2[2]..., e0a))
        b1, eb1 = _qdp_level((t3[2]..., t4[2]..., e0b))
        s1a, e1x = two_sum(a1, b1)
        s1, e1y = two_sum(s1a, e0c)
        s2 = t1[3][1]
        s3 = t1[4][1] + t2[4][1] + t3[4][1] + t4[4][1]
        s2, s3 = _qdp_add_chunk(s2, s3, Base.tail(t1[3]))
        s2, s3 = _qdp_add_chunk(s2, s3, t2[3])
        s2, s3 = _qdp_add_chunk(s2, s3, t3[3])
        s2, s3 = _qdp_add_chunk(s2, s3, t4[3])
        s2, s3 = _qdp_add_chunk(s2, s3, ea1)
        s2, s3 = _qdp_add_chunk(s2, s3, eb1)
        s2, e2x = two_sum(s2, e1x); s3 += e2x
        s2, e2y = two_sum(s2, e1y); s3 += e2y
        z = _QDPair(MultiFloats.renormalize((s0, s1, s2, s3)))
        @inbounds Complex(z[1], z[2])
    end
end

# Out-of-line entry points for quad-double complex ops: each kernel is ~150–350 FP ops
# (~60–120 ns), so `@noinline` avoids 20–30× LLVM code-size blowup inside generated
# `taylor_op_*` kernels (~8 s → <0.5 s compile) with <2% runtime overhead.
@noinline function op_add(x::ComplexQD, y::ComplexQD)
    @static !WASM_BUILD && return _qdp_sum_short((), (_QDPair(reim(x)), _QDPair(reim(y))))
    return Complex(_qd_sum_short((), (real(x), real(y))), _qd_sum_short((), (imag(x), imag(y))))
end
@noinline function op_add3(x::ComplexQD, y::ComplexQD, z::ComplexQD)
    @static !WASM_BUILD && return _qdp_sum_short((), (_QDPair(reim(x)), _QDPair(reim(y)), _QDPair(reim(z))))
    return Complex(
        _qd_sum_short((), (real(x), real(y), real(z))),
        _qd_sum_short((), (imag(x), imag(y), imag(z))),
    )
end
@noinline function op_add4(a::ComplexQD, b::ComplexQD, c::ComplexQD, d::ComplexQD)
    @static !WASM_BUILD && return _qdp_sum_short((), (_QDPair(reim(a)), _QDPair(reim(b)), _QDPair(reim(c)), _QDPair(reim(d))))
    return Complex(
        _qd_sum_short((), (real(a), real(b), real(c), real(d))),
        _qd_sum_short((), (imag(a), imag(b), imag(c), imag(d))),
    )
end

@noinline function op_mul(x::ComplexQD, y::ComplexQD)
    a, b = reim(x)
    c, d = reim(y)
    @static !WASM_BUILD && return _qdp_sum_short(((_QDPair(a, a), _QDPair(c, d)), (_QDPair(-b, b), _QDPair(d, c))))
    return Complex(_qd_sum_short(((a, c), (-b, d))), _qd_sum_short(((a, d), (b, c))))
end

@noinline function op_muladd(x::ComplexQD, y::ComplexQD, z::ComplexQD)
    a, b = reim(x)
    c, d = reim(y)
    @static !WASM_BUILD && return _qdp_sum_short(
        ((_QDPair(a, a), _QDPair(c, d)), (_QDPair(-b, b), _QDPair(d, c))),
        (_QDPair(reim(z)),),
    )
    return Complex(_qd_sum_short(((a, c), (-b, d)), (real(z),)), _qd_sum_short(((a, d), (b, c)), (imag(z),)))
end

@noinline function op_mulmuladd(x::ComplexQD, y::ComplexQD, z::ComplexQD, w::ComplexQD)
    a, b = reim(x)
    c, d = reim(y)
    e, f = reim(z)
    g, h = reim(w)
    @static !WASM_BUILD && return _qdp_sum4(
        (_QDPair(a, a), _QDPair(c, d)), (_QDPair(-b, b), _QDPair(d, c)),
        (_QDPair(e, e), _QDPair(g, h)), (_QDPair(-f, f), _QDPair(h, g)),
    )
    return Complex(
        _qd_sum(((a, c), (-b, d), (e, g), (-f, h))),
        _qd_sum(((a, d), (b, c), (e, h), (f, g))),
    )
end

@noinline function op_sqr(z::ComplexQD)
    a, b = reim(z)
    @static !WASM_BUILD && return _qdp_sum_short(
        ((_QDPair(a, _qd_twice(a)), _QDPair(a, b)), (_QDPair(-b, zero(QD)), _QDPair(b, zero(QD))))
    )
    return Complex(_qd_sum_short(((a, a), (-b, b))), _qd_twice(_qd_sum_short(((a, b),))))
end

@inline _qd_in_fast_window(m::Float64) = 0x1p-400 <= m <= 0x1p400

@noinline function op_inv(z::ComplexQD)
    a, b = reim(z)
    ah, bh = _limbs(a)[1], _limbs(b)[1]
    m = max(abs(ah), abs(bh))
    if _qd_in_fast_window(m)
        inv_d = inv(_qd_sum_short(((a, a), (b, b))))
        @static !WASM_BUILD && return _qdp_sum_short(((_QDPair(a, -b), _QDPair(inv_d, inv_d)),))
        return Complex(_qd_sum_short(((a, inv_d),)), _qd_sum_short(((-b, inv_d),)))
    end
    (isfinite(ah) && isfinite(bh)) || return inv(z)
    m == 0.0 && return Complex(QD(Inf), QD(NaN))
    sh = -exponent(m)
    as, bs = ldexp(a, sh), ldexp(b, sh)
    inv_d = inv(_qd_sum_short(((as, as), (bs, bs))))
    return Complex(
        ldexp(_qd_sum_short(((as, inv_d),)), sh),
        ldexp(_qd_sum_short(((-bs, inv_d),)), sh)
    )
end

@noinline function op_div(x::ComplexQD, y::ComplexQD)
    a, b = reim(x)
    c, d = reim(y)
    ah, bh, ch, dh = _limbs(a)[1], _limbs(b)[1], _limbs(c)[1], _limbs(d)[1]
    mx = max(abs(ah), abs(bh))
    my = max(abs(ch), abs(dh))
    if _qd_in_fast_window(my) && (_qd_in_fast_window(mx) || mx == 0.0)
        inv_den = inv(_qd_sum_short(((c, c), (d, d))))
        @static if !WASM_BUILD
            num = _qdp_sum_short_pair(((_QDPair(a, b), _QDPair(c, c)), (_QDPair(b, -a), _QDPair(d, d))))
            return _qdp_sum_short(((num, _QDPair(inv_den, inv_den)),))
        end
        re = _qd_sum_short(((a, c), (b, d)))
        im = _qd_sum_short(((b, c), (-a, d)))
        return Complex(_qd_sum_short(((re, inv_den),)), _qd_sum_short(((im, inv_den),)))
    end
    (isfinite(ah) && isfinite(bh) && isfinite(ch) && isfinite(dh)) || return x / y
    my == 0.0 && return x / y
    mx == 0.0 && return Complex(zero(QD), zero(QD))
    sy = -exponent(my)
    sx = -exponent(mx)
    as, bs = ldexp(a, sx), ldexp(b, sx)
    cs, ds = ldexp(c, sy), ldexp(d, sy)
    inv_den = inv(_qd_sum_short(((cs, cs), (ds, ds))))
    re = _qd_sum_short(((as, cs), (bs, ds)))
    im = _qd_sum_short(((bs, cs), (-as, ds)))
    sh = sy - sx
    return Complex(
        ldexp(_qd_sum_short(((re, inv_den),)), sh),
        ldexp(_qd_sum_short(((im, inv_den),)), sh)
    )
end
