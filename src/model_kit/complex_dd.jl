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
@inline function two_prod(a::Float64, b::Float64)
    p = a * b
    p, fma(a, b, -p)
end
@inline function two_sum(a::Float64, b::Float64)
    s = a + b
    a′ = s - b
    b′ = s - a′
    s, (a - a′) + (b - b′)
end

# Accumulator state (s, e): s is the running sum of high parts, e the accumulated errors.
@inline function _dd_start(a::DF64, b::DF64)
    (ah, al), (bh, bl) = _limbs(a), _limbs(b)
    p, ep = two_prod(ah, bh)
    p, ep + fma(ah, bl, al * bh)
end
@inline _dd_start(z::DF64) = _limbs(z)
@inline function _dd_add(s::Float64, e::Float64, a::DF64, b::DF64)
    (ah, al), (bh, bl) = _limbs(a), _limbs(b)
    p, ep = two_prod(ah, bh)
    s, es = two_sum(s, p)
    s, e + es + ep + fma(ah, bl, al * bh)
end
@inline function _dd_add(s::Float64, e::Float64, z::DF64)
    zh, zl = _limbs(z)
    s, ez = two_sum(s, zh)
    s, e + ez + zl
end
# `two_sum`, not `fast_two_sum`: after cancellation |e| may exceed |s|.
@inline _dd_finish((s, e)::Tuple{Float64,Float64}) = DF64(two_sum(s, e))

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

@inline op_add(x::ComplexDF64, y::ComplexDF64) =
    Complex(_dd_sum(real(x), real(y)), _dd_sum(imag(x), imag(y)))
@inline op_add3(x::ComplexDF64, y::ComplexDF64, z::ComplexDF64) =
    Complex(_dd_sum(real(x), real(y), real(z)), _dd_sum(imag(x), imag(y), imag(z)))
@inline op_add4(a::ComplexDF64, b::ComplexDF64, c::ComplexDF64, d::ComplexDF64) = Complex(
    _dd_sum(real(a), real(b), real(c), real(d)),
    _dd_sum(imag(a), imag(b), imag(c), imag(d)),
)

@inline function op_mul(x::ComplexDF64, y::ComplexDF64)
    a, b = reim(x)
    c, d = reim(y)
    Complex(_dd_dot(a, c, -b, d), _dd_dot(a, d, b, c))
end

@inline function op_muladd(x::ComplexDF64, y::ComplexDF64, z::ComplexDF64)
    a, b = reim(x)
    c, d = reim(y)
    Complex(_dd_dot(a, c, -b, d, real(z)), _dd_dot(a, d, b, c, imag(z)))
end

@inline function op_mulmuladd(x::ComplexDF64, y::ComplexDF64, z::ComplexDF64, w::ComplexDF64)
    a, b = reim(x)
    c, d = reim(y)
    e, f = reim(z)
    g, h = reim(w)
    Complex(_dd_dot4(a, c, -b, d, e, g, -f, h), _dd_dot4(a, d, b, c, e, h, f, g))
end

@inline function op_sqr(z::ComplexDF64)
    a, b = reim(z)
    Complex(_dd_dot(a, a, -b, b), _dd_twice(_dd_finish(_dd_start(a, b))))
end
# Limb-level kernels for the split double-double LU (`SplitDDLU`), which stores the limbs
# of the real and imaginary parts in separate Float64 matrices.
@inline dd_complex(rh, rl, ih, il) = Complex(DF64((rh, rl)), DF64((ih, il)))
@inline dd_limbs(z::ComplexDF64) = (_limbs(real(z))..., _limbs(imag(z))...)
# limbs of c − l·u for double-double complex c, l, u given by their limbs
@inline function dd_submul_limbs(crh, crl, cih, cil, lrh, lrl, lih, lil, urh, url, uih, uil)
    lr, li, ur, ui = DF64((lrh, lrl)), DF64((lih, lil)), DF64((urh, url)), DF64((uih, uil))
    re = _dd_finish(_dd_add(_dd_add(_dd_start(DF64((crh, crl)))..., -lr, ur)..., li, ui))
    im = _dd_finish(_dd_add(_dd_add(_dd_start(DF64((cih, cil)))..., -lr, ui)..., -li, ur))
    (_limbs(re)..., _limbs(im)...)
end
