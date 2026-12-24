# Fused complex double-double kernels for `ComplexDF64 = Complex{Float64x2}`.
#
# Generic `Complex` arithmetic composes real MultiFloats operations, and each one
# renormalizes its result. A complex product then costs four multiplications and two
# additions, each renormalized. These kernels evaluate each real or imaginary part as one
# dot product: the high-limb products are formed exactly with an FMA, the high parts are
# summed with `two_sum`, all first-order error terms are accumulated in Float64, and the
# result is renormalized once. The accuracy matches chained double-double operations
# (the error is O(u²) relative to the sum of the magnitudes of the terms).
#
# The op_* functions are used by the interpreter and the Taylor kernels,
# so all three pick these methods up. Kernels shared with quad-double are in
# `complex_extended.jl`.

const DF64 = Float64x2

@inline _limbs(x::DF64) = x._limbs
# Error-free transformations: s + e = a + b and p + e = a b exactly (barring overflow).
# `two_prod` is also used by the double-double balls (`DDDisk`).
@inline function two_prod(a::T, b::T) where {T}
    p = a * b
    return p, fma(a, b, -p)
end
@inline function two_sum(a::T, b::T) where {T}
    s = a + b
    a′ = s - b
    b′ = s - a′
    return s, (a - a′) + (b - b′)
end

# Accumulator state (s, e): s is the running sum of high parts, e the accumulated errors.
@inline function _dd_start(a::T, b::T) where {T}
    (ah, al), (bh, bl) = _limbs(a), _limbs(b)
    p, ep = two_prod(ah, bh)
    return p, ep + fma(ah, bl, al * bh)
end
@inline _dd_start(z::DF64) = _limbs(z)
@inline function _dd_add(s, e, a::T, b::T) where {T}
    (ah, al), (bh, bl) = _limbs(a), _limbs(b)
    p, ep = two_prod(ah, bh)
    s, es = two_sum(s, p)
    return s, e + es + ep + fma(ah, bl, al * bh)
end
@inline function _dd_add(s, e, z)
    zh, zl = _limbs(z)
    s, ez = two_sum(s, zh)
    return s, e + ez + zl
end
# `two_sum`, not `fast_two_sum`: after cancellation |e| may exceed |s|.
@inline _dd_finish((s, e)::Tuple{Float64, Float64}) = DF64(two_sum(s, e))

# a*b + c*d
@inline _dd_dot(a, b, c, d) = _dd_finish(_dd_add(_dd_start(a, b)..., c, d))
# a*b + c*d + z
@inline _dd_dot(a, b, c, d, z) = _dd_finish(_dd_add(_dd_add(_dd_start(a, b)..., c, d)..., z))
# a*b + z
@inline _dd_prod_add(a, b, z) = _dd_finish(_dd_add(_dd_start(a, b)..., z))
# a*b + c*d + e*f + g*h
@inline _dd_dot4(a, b, c, d, e, f, g, h) =
    _dd_finish(_dd_add(_dd_add(_dd_add(_dd_start(a, b)..., c, d)..., e, f)..., g, h))
@inline _dd_twice(x::DF64) = ((h, l) = _limbs(x); DF64((2h, 2l)))

# Sums: one `two_sum` per extra term on the high limbs, low limbs added in Float64, one
# renormalization. Same bound as above (relative to the sum of magnitudes), about half the
# flops of MultiFloats' accurate addition, which bounds the error relative to the result.
@inline _dd_sum(a::DF64, b::DF64) = _dd_finish(_dd_add(_dd_start(a)..., b))
@inline _dd_sum(a::DF64, b::DF64, c::DF64) = _dd_finish(_dd_add(_dd_add(_dd_start(a)..., b)..., c))
@inline _dd_sum(a::DF64, b::DF64, c::DF64, d::DF64) =
    _dd_finish(_dd_add(_dd_add(_dd_add(_dd_start(a)..., b)..., c)..., d))

# Pair the real and imaginary dot products. Each lane keeps the scalar
# order of products, error terms and renormalization.
@static if !WASM_BUILD
    const _DDPair = MultiFloats.MultiFloatVec{2, Float64, 2}
    @inline _limbs(x::_DDPair) = x._limbs
    @inline _dd_start(z::_DDPair) = _limbs(z)

    @inline function _dd_complex_finish((s, e))
        z = _DDPair(two_sum(s, e))
        @inbounds Complex(z[1], z[2])
    end

    @inline function _dd_complex_product(x, y)
        a, b = reim(x)
        c, d = reim(y)
        p = _dd_start(_DDPair(a, a), _DDPair(c, d))
        _dd_add(p..., _DDPair(-b, b), _DDPair(d, c))
    end
end

@inline function op_add(x::ComplexDF64, y::ComplexDF64)
    @static !WASM_BUILD && return _dd_complex_finish(_dd_add(_dd_start(_DDPair(reim(x)))..., _DDPair(reim(y))))
    return Complex(_dd_sum(real(x), real(y)), _dd_sum(imag(x), imag(y)))
end
@inline function op_add3(x::ComplexDF64, y::ComplexDF64, z::ComplexDF64)
    @static if !WASM_BUILD
        p = _dd_add(_dd_start(_DDPair(reim(x)))..., _DDPair(reim(y)))
        return _dd_complex_finish(_dd_add(p..., _DDPair(reim(z))))
    end
    return Complex(_dd_sum(real(x), real(y), real(z)), _dd_sum(imag(x), imag(y), imag(z)))
end
@inline function op_add4(a::ComplexDF64, b::ComplexDF64, c::ComplexDF64, d::ComplexDF64)
    @static if !WASM_BUILD
        p1 = _dd_add(_dd_start(_DDPair(reim(a)))..., _DDPair(reim(b)))
        p2 = _dd_add(p1..., _DDPair(reim(c)))
        return _dd_complex_finish(_dd_add(p2..., _DDPair(reim(d))))
    end
    return Complex(
        _dd_sum(real(a), real(b), real(c), real(d)),
        _dd_sum(imag(a), imag(b), imag(c), imag(d)),
    )
end

@inline function op_mul(x::ComplexDF64, y::ComplexDF64)
    @static !WASM_BUILD && return _dd_complex_finish(_dd_complex_product(x, y))
    a, b = reim(x)
    c, d = reim(y)
    return Complex(_dd_dot(a, c, -b, d), _dd_dot(a, d, b, c))
end

@inline function op_muladd(x::ComplexDF64, y::ComplexDF64, z::ComplexDF64)
    @static if !WASM_BUILD
        return _dd_complex_finish(_dd_add(_dd_complex_product(x, y)..., _DDPair(reim(z))))
    end
    a, b = reim(x)
    c, d = reim(y)
    return Complex(_dd_dot(a, c, -b, d, real(z)), _dd_dot(a, d, b, c, imag(z)))
end

@inline function op_mulmuladd(x::ComplexDF64, y::ComplexDF64, z::ComplexDF64, w::ComplexDF64)
    a, b = reim(x)
    c, d = reim(y)
    e, f = reim(z)
    g, h = reim(w)
    @static if !WASM_BUILD
        p = _dd_add(_dd_complex_product(x, y)..., _DDPair(e, e), _DDPair(g, h))
        return _dd_complex_finish(_dd_add(p..., _DDPair(-f, f), _DDPair(h, g)))
    end
    return Complex(_dd_dot4(a, c, -b, d, e, g, -f, h), _dd_dot4(a, d, b, c, e, h, f, g))
end

@inline function op_sqr(z::ComplexDF64)
    a, b = reim(z)
    @static if !WASM_BUILD
        p = _dd_start(_DDPair(a, _dd_twice(a)), _DDPair(a, b))
        return _dd_complex_finish(_dd_add(p..., _DDPair(-b, zero(DF64)), _DDPair(b, zero(DF64))))
    end
    return Complex(_dd_dot(a, a, -b, b), _dd_twice(_dd_finish(_dd_start(a, b))))
end

@inline _dd_in_fast_window(m::Float64) = 0x1p-450 <= m <= 0x1p450

@noinline function _dd_inv_scaled(z::ComplexDF64)
    a, b = reim(z)
    ah, bh = _limbs(a)[1], _limbs(b)[1]
    (isfinite(ah) && isfinite(bh)) || return inv(z)
    m = max(abs(ah), abs(bh))
    m == 0.0 && return Complex(DF64(Inf), DF64(NaN))
    sh = -exponent(m)
    as, bs = ldexp(a, sh), ldexp(b, sh)
    inv_d = inv(_dd_dot(as, as, bs, bs))
    return Complex(
        ldexp(_dd_finish(_dd_start(as, inv_d)), sh),
        ldexp(_dd_finish(_dd_start(-bs, inv_d)), sh)
    )
end

@inline function op_inv(z::ComplexDF64)
    a, b = reim(z)
    m = max(abs(_limbs(a)[1]), abs(_limbs(b)[1]))
    if _dd_in_fast_window(m)
        inv_d = inv(_dd_dot(a, a, b, b))
        @static !WASM_BUILD && return _dd_complex_finish(_dd_start(_DDPair(a, -b), _DDPair(inv_d, inv_d)))
        return Complex(_dd_finish(_dd_start(a, inv_d)), _dd_finish(_dd_start(-b, inv_d)))
    end
    return _dd_inv_scaled(z)
end

@noinline function _dd_div_scaled(x::ComplexDF64, y::ComplexDF64)
    a, b = reim(x)
    c, d = reim(y)
    ah, bh, ch, dh = _limbs(a)[1], _limbs(b)[1], _limbs(c)[1], _limbs(d)[1]
    (isfinite(ah) && isfinite(bh) && isfinite(ch) && isfinite(dh)) || return x / y
    my = max(abs(ch), abs(dh))
    my == 0.0 && return x / y
    sy = -exponent(my)
    cs, ds = ldexp(c, sy), ldexp(d, sy)
    inv_den = inv(_dd_dot(cs, cs, ds, ds))
    mx = max(abs(ah), abs(bh))
    if mx == 0.0
        return Complex(zero(DF64), zero(DF64))
    end
    sx = -exponent(mx)
    as, bs = ldexp(a, sx), ldexp(b, sx)
    re = _dd_dot(as, cs, bs, ds)
    im = _dd_dot(bs, cs, -as, ds)
    sh = sy - sx
    return Complex(
        ldexp(_dd_finish(_dd_start(re, inv_den)), sh),
        ldexp(_dd_finish(_dd_start(im, inv_den)), sh)
    )
end

@inline function op_div(x::ComplexDF64, y::ComplexDF64)
    a, b = reim(x)
    c, d = reim(y)
    mx = max(abs(_limbs(a)[1]), abs(_limbs(b)[1]))
    my = max(abs(_limbs(c)[1]), abs(_limbs(d)[1]))
    if _dd_in_fast_window(my) && (_dd_in_fast_window(mx) || mx == 0.0)
        inv_den = inv(_dd_dot(c, c, d, d))
        @static if !WASM_BUILD
            num = _DDPair(two_sum(_dd_add(_dd_start(_DDPair(a, b), _DDPair(c, c))..., _DDPair(b, -a), _DDPair(d, d))...))
            return _dd_complex_finish(_dd_start(num, _DDPair(inv_den, inv_den)))
        end
        re = _dd_dot(a, c, b, d)
        im = _dd_dot(b, c, -a, d)
        return Complex(_dd_finish(_dd_start(re, inv_den)), _dd_finish(_dd_start(im, inv_den)))
    end
    return _dd_div_scaled(x, y)
end
# Limb-level kernels for the split double-double LU (`SplitDDLU`), which stores the limbs
# of the real and imaginary parts in separate Float64 matrices.
@inline dd_complex(rh, rl, ih, il) = Complex(DF64((rh, rl)), DF64((ih, il)))
@inline dd_limbs(z::ComplexDF64) = (_limbs(real(z))..., _limbs(imag(z))...)
# limbs of c − l·u for double-double complex c, l, u given by their limbs
@inline function dd_submul_limbs(crh, crl, cih, cil, lrh, lrl, lih, lil, urh, url, uih, uil)
    lr, li, ur, ui = DF64((lrh, lrl)), DF64((lih, lil)), DF64((urh, url)), DF64((uih, uil))
    @static if !WASM_BUILD
        c = _DDPair(DF64((crh, crl)), DF64((cih, cil)))
        p = _dd_add(_dd_start(c)..., _DDPair(-lr, -lr), _DDPair(ur, ui))
        z = _DDPair(two_sum(_dd_add(p..., _DDPair(li, -li), _DDPair(ui, ur))...))
        @inbounds return (_limbs(z[1])..., _limbs(z[2])...)
    end
    re = _dd_finish(_dd_add(_dd_add(_dd_start(DF64((crh, crl)))..., -lr, ur)..., li, ui))
    im = _dd_finish(_dd_add(_dd_add(_dd_start(DF64((cih, cil)))..., -lr, ui)..., -li, ur))
    return (_limbs(re)..., _limbs(im)...)
end
