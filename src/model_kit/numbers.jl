# Overflow-safe exact vs. inexact numeric literal arithmetic for SymbolicKit.

const ExactReal = Union{Int64, BigInt, Rational{Int64}, Rational{BigInt}}
const ExactComplex = Union{Complex{Int64}, Complex{BigInt}, Complex{Rational{Int64}}, Complex{Rational{BigInt}}}
const ExactNum = Union{ExactReal, ExactComplex}

const InexactReal = Union{Float64, BigFloat}
const InexactComplex = Union{ComplexF64, Complex{BigFloat}}
const InexactNum = Union{InexactReal, InexactComplex}

const LitNum = Union{ExactNum, InexactNum}

is_exact_num(::ExactNum) = true
is_exact_num(::InexactNum) = false

@inline _canon_int(n::Int64) = n
@inline _canon_int(n::Integer) = typemin(Int64) <= n <= typemax(Int64) ? Int64(n) : BigInt(n)

function _canon_rat(r::Rational)
    num, den = numerator(r), denominator(r)
    den == 1 && return _canon_int(num)
    return (typemin(Int64) < num < typemax(Int64) && typemin(Int64) < den < typemax(Int64)) ?
        Rational{Int64}(Int64(num), Int64(den)) : Rational{BigInt}(BigInt(num), BigInt(den))
end

@inline _bf_prec(x::BigFloat) = precision(x)
@inline _bf_prec(z::Complex{BigFloat}) = max(precision(real(z)), precision(imag(z)))
@inline _bf_prec(@nospecialize(_)) = 0

Base.@nospecializeinfer @noinline function _with_bf_prec(@nospecialize(f), @nospecialize(a), @nospecialize(b = 0))
    p = max(_bf_prec(a), _bf_prec(b))
    p > precision(BigFloat) ? setprecision(f, BigFloat, p) : f()
end

@inline canonical_lit(x::Bool) = Int64(x)
@inline canonical_lit(x::Int64) = x
@inline canonical_lit(x::Integer) = _canon_int(x)
@inline canonical_lit(x::Rational) = _canon_rat(x)
@inline canonical_lit(x::Float64) = iszero(x) ? 0.0 : x
@inline canonical_lit(x::Union{Float16, Float32}) = canonical_lit(Float64(x))
@inline canonical_lit(x::BigFloat) = iszero(x) ? zero(BigFloat) : x
@inline canonical_lit(x::AbstractFloat) = canonical_lit(BigFloat(x))

Base.@nospecializeinfer function canonical_lit(@nospecialize(z::Complex))
    re, im_p = canonical_lit(real(z)), canonical_lit(imag(z))
    iszero(im_p) && return re
    T = promote_type(typeof(re), typeof(im_p))
    if T === BigFloat
        return _with_bf_prec(re, im_p) do
            Complex{BigFloat}(
                re isa BigFloat ? re : BigFloat(re),
                im_p isa BigFloat ? im_p : BigFloat(im_p)
            )
        end
    elseif T === Float64 || T === Int64 || T === BigInt || T === Rational{Int64} || T === Rational{BigInt}
        return Complex{T}(convert(T, re), convert(T, im_p))
    end
    Complex{Rational{BigInt}}(Rational{BigInt}(re), Rational{BigInt}(im_p))
end

Base.@nospecializeinfer _to_big_exact(@nospecialize(x::Union{Int64, BigInt})) = BigInt(x)
Base.@nospecializeinfer _to_big_exact(@nospecialize(x::Rational)) = Rational{BigInt}(BigInt(numerator(x)), BigInt(denominator(x)))
Base.@nospecializeinfer _to_big_crat(@nospecialize(x::ExactNum)) = (Rational{BigInt}(real(x)), Rational{BigInt}(imag(x)))

Base.@nospecializeinfer lit_iszero(@nospecialize(x::LitNum)) = iszero(x)
Base.@nospecializeinfer lit_isone(@nospecialize(x::LitNum)) =
    x isa ExactNum ? (x == 1) : (x == 1.0 && (x isa Real || iszero(imag(x))))
Base.@nospecializeinfer lit_isminusone(@nospecialize(x::LitNum)) =
    x isa ExactNum ? (x == -1) : (x == -1.0 && (x isa Real || iszero(imag(x))))

@inline lit_neg(x::Int64) = x == typemin(Int64) ? -BigInt(x) : -x
function lit_neg(x::Rational{Int64})
    n, d = numerator(x), denominator(x)
    return n == typemin(Int64) ? _canon_rat(Rational{BigInt}(-BigInt(n), BigInt(d))) : Rational{Int64}(-n, d)
end
@inline function lit_neg(z::Complex{Int64})
    re, im_p = real(z), imag(z)
    (re == typemin(Int64) || im_p == typemin(Int64)) &&
        return canonical_lit(Complex{BigInt}(-BigInt(re), -BigInt(im_p)))
    return Complex{Int64}(-re, -im_p)
end
function lit_neg(z::Complex{Rational{Int64}})
    nr = lit_neg(real(z))
    ni = lit_neg(imag(z))
    if nr isa Rational{Int64} && ni isa Rational{Int64}
        return Complex{Rational{Int64}}(nr, ni)
    end
    return canonical_lit(Complex{Rational{BigInt}}(Rational{BigInt}(nr), Rational{BigInt}(ni)))
end
@inline lit_neg(x::Float64) = iszero(x) ? 0.0 : -x
@inline lit_neg(z::ComplexF64) = iszero(imag(z)) ? lit_neg(real(z)) : ComplexF64(-real(z), -imag(z))
Base.@nospecializeinfer function lit_neg(@nospecialize(z::ExactComplex))
    ra, ia = _to_big_crat(z)
    canonical_lit(Complex{Rational{BigInt}}(-ra, -ia))
end
Base.@nospecializeinfer lit_neg(@nospecialize(x::LitNum)) = _with_bf_prec(x) do;
    canonical_lit(-x)
end

@inline _rat64_parts(x::Int64) = (x, Int64(1))
@inline _rat64_parts(x::Rational{Int64}) = (numerator(x), denominator(x))

@inline function _rat64_canon(n::Int64, d::Int64)
    d == 1 && return n
    (n == typemin(Int64) || d == typemin(Int64)) && return nothing
    g = gcd(n, d)
    n2 = div(n, g)
    d2 = div(d, g)
    if d2 < 0
        (n2 == typemin(Int64) || d2 == typemin(Int64)) && return nothing
        n2 = -n2
        d2 = -d2
    end
    d2 == 1 && return n2
    (n2 == typemin(Int64) || n2 == typemax(Int64) || d2 == typemax(Int64)) && return nothing
    return Rational{Int64}(n2, d2)
end

@inline function _lit_rat64_add(a::Union{Int64, Rational{Int64}}, b::Union{Int64, Rational{Int64}})
    na, da = _rat64_parts(a)
    nb, db = _rat64_parts(b)
    g = gcd(da, db)
    da_g = div(da, g)
    db_g = div(db, g)
    p1, ov1 = Base.Checked.mul_with_overflow(na, db_g)
    p2, ov2 = Base.Checked.mul_with_overflow(nb, da_g)
    s, ov3 = Base.Checked.add_with_overflow(p1, p2)
    d, ov4 = Base.Checked.mul_with_overflow(da_g, db)
    (ov1 | ov2 | ov3 | ov4) && return nothing
    return _rat64_canon(s, d)
end

@inline function _lit_rat64_mul(a::Union{Int64, Rational{Int64}}, b::Union{Int64, Rational{Int64}})
    na, da = _rat64_parts(a)
    nb, db = _rat64_parts(b)
    (na == typemin(Int64) || nb == typemin(Int64)) && return nothing
    g1 = gcd(na, db)
    g2 = gcd(nb, da)
    n, ov1 = Base.Checked.mul_with_overflow(div(na, g1), div(nb, g2))
    d, ov2 = Base.Checked.mul_with_overflow(div(da, g2), div(db, g1))
    (ov1 | ov2) && return nothing
    return _rat64_canon(n, d)
end

@inline function _lit_rat64_div(a::Union{Int64, Rational{Int64}}, b::Union{Int64, Rational{Int64}})
    nb, db = _rat64_parts(b)
    nb == 0 && throw(DivideError())
    (nb == typemin(Int64) || db == typemin(Int64)) && return nothing
    na, da = _rat64_parts(a)
    na == typemin(Int64) && return nothing
    g1 = gcd(na, nb)
    g2 = gcd(da, db)
    n, ov1 = Base.Checked.mul_with_overflow(div(na, g1), div(db, g2))
    d, ov2 = Base.Checked.mul_with_overflow(div(da, g2), div(nb, g1))
    (ov1 | ov2) && return nothing
    return _rat64_canon(n, d)
end

@inline function _lit_rat64_sub(a::Union{Int64, Rational{Int64}}, b::Union{Int64, Rational{Int64}})
    nb, db = _rat64_parts(b)
    nb == typemin(Int64) && return nothing
    b_neg = db == 1 ? -nb : Rational{Int64}(-nb, db)
    return _lit_rat64_add(a, b_neg)
end

@inline function _canon_complex_rat64(re::Union{Int64, Rational{Int64}}, im_p::Union{Int64, Rational{Int64}})
    iszero(im_p) && return re
    if re isa Int64 && im_p isa Int64
        return Complex{Int64}(re, im_p)
    end
    return Complex{Rational{Int64}}(Rational{Int64}(re), Rational{Int64}(im_p))
end

@inline function _lit_crat64_add(
        ra::Union{Int64, Rational{Int64}}, ia::Union{Int64, Rational{Int64}},
        rb::Union{Int64, Rational{Int64}}, ib::Union{Int64, Rational{Int64}}
    )
    sr = _lit_rat64_add(ra, rb)
    sr === nothing && return nothing
    si = _lit_rat64_add(ia, ib)
    si === nothing && return nothing
    return _canon_complex_rat64(sr, si)
end

@inline function _lit_crat64_mul(
        ra::Union{Int64, Rational{Int64}}, ia::Union{Int64, Rational{Int64}},
        rb::Union{Int64, Rational{Int64}}, ib::Union{Int64, Rational{Int64}}
    )
    p1 = _lit_rat64_mul(ra, rb)
    p1 === nothing && return nothing
    p2 = _lit_rat64_mul(ia, ib)
    p2 === nothing && return nothing
    sr = _lit_rat64_sub(p1, p2)
    sr === nothing && return nothing
    p3 = _lit_rat64_mul(ra, ib)
    p3 === nothing && return nothing
    p4 = _lit_rat64_mul(ia, rb)
    p4 === nothing && return nothing
    si = _lit_rat64_add(p3, p4)
    si === nothing && return nothing
    return _canon_complex_rat64(sr, si)
end

const _SmallExact = Union{Int64, Rational{Int64}, Complex{Int64}, Complex{Rational{Int64}}}
@inline _small_exact_parts(x::Union{Int64, Rational{Int64}}) = (x, Int64(0))
@inline _small_exact_parts(z::Union{Complex{Int64}, Complex{Rational{Int64}}}) = (real(z), imag(z))

@inline function lit_add(a::Int64, b::Int64)
    r, ov = Base.Checked.add_with_overflow(a, b)
    return ov ? _canon_int(BigInt(a) + BigInt(b)) : r
end
@inline lit_add(a::Float64, b::Float64) = (r = a + b; iszero(r) ? 0.0 : r)
@inline function lit_add(a::ComplexF64, b::ComplexF64)
    r = a + b
    return iszero(imag(r)) ? (iszero(real(r)) ? 0.0 : real(r)) : r
end
Base.@nospecializeinfer function lit_add(@nospecialize(a::ExactNum), @nospecialize(b::ExactNum))
    if a isa ExactReal && b isa ExactReal
        if (a isa Int64 || a isa Rational{Int64}) && (b isa Int64 || b isa Rational{Int64})
            fast = _lit_rat64_add(a, b)
            fast === nothing || return fast
        end
        return canonical_lit(_to_big_exact(a) + _to_big_exact(b))
    elseif a isa _SmallExact && b isa _SmallExact
        ra, ia = _small_exact_parts(a)
        rb, ib = _small_exact_parts(b)
        fast = _lit_crat64_add(ra, ia, rb, ib)
        fast === nothing || return fast
    end
    (ra, ia), (rb, ib) = _to_big_crat(a), _to_big_crat(b)
    canonical_lit(Complex{Rational{BigInt}}(ra + rb, ia + ib))
end
Base.@nospecializeinfer function lit_add(@nospecialize(a::LitNum), @nospecialize(b::LitNum))
    a === Int64(0) && return b
    b === Int64(0) && return a
    if (a isa Float64 || a isa ComplexF64 || a isa Int64) &&
            (b isa Float64 || b isa ComplexF64 || b isa Int64)
        r = a + b
        return r isa ComplexF64 ? (iszero(imag(r)) ? (iszero(real(r)) ? 0.0 : real(r)) : r) :
            (iszero(r) ? 0.0 : Float64(r))
    end
    _with_bf_prec(a, b) do;
        canonical_lit(a + b)
    end
end

@inline function lit_sub(a::Int64, b::Int64)
    r, ov = Base.Checked.sub_with_overflow(a, b)
    return ov ? _canon_int(BigInt(a) - BigInt(b)) : r
end
Base.@nospecializeinfer lit_sub(@nospecialize(a::LitNum), @nospecialize(b::LitNum)) = lit_add(a, lit_neg(b))

@inline function lit_mul(a::Int64, b::Int64)
    r, ov = Base.Checked.mul_with_overflow(a, b)
    return ov ? _canon_int(BigInt(a) * BigInt(b)) : r
end
@inline lit_mul(a::Float64, b::Float64) = (r = a * b; iszero(r) ? 0.0 : r)
@inline function lit_mul(a::ComplexF64, b::ComplexF64)
    r = a * b
    return iszero(imag(r)) ? (iszero(real(r)) ? 0.0 : real(r)) : r
end
Base.@nospecializeinfer function lit_mul(@nospecialize(a::ExactNum), @nospecialize(b::ExactNum))
    if a isa ExactReal && b isa ExactReal
        if (a isa Int64 || a isa Rational{Int64}) && (b isa Int64 || b isa Rational{Int64})
            fast = _lit_rat64_mul(a, b)
            fast === nothing || return fast
        end
        return canonical_lit(_to_big_exact(a) * _to_big_exact(b))
    elseif a isa _SmallExact && b isa _SmallExact
        ra, ia = _small_exact_parts(a)
        rb, ib = _small_exact_parts(b)
        fast = _lit_crat64_mul(ra, ia, rb, ib)
        fast === nothing || return fast
    end
    (ra, ia), (rb, ib) = _to_big_crat(a), _to_big_crat(b)
    canonical_lit(Complex{Rational{BigInt}}(ra * rb - ia * ib, ra * ib + ia * rb))
end
Base.@nospecializeinfer function lit_mul(@nospecialize(a::LitNum), @nospecialize(b::LitNum))
    a === Int64(1) && return b
    b === Int64(1) && return a
    a === Int64(-1) && return lit_neg(b)
    b === Int64(-1) && return lit_neg(a)
    if (a isa Float64 || a isa ComplexF64 || a isa Int64) &&
            (b isa Float64 || b isa ComplexF64 || b isa Int64)
        r = a * b
        return r isa ComplexF64 ? (iszero(imag(r)) ? (iszero(real(r)) ? 0.0 : real(r)) : r) :
            (iszero(r) ? 0.0 : Float64(r))
    end
    _with_bf_prec(a, b) do;
        canonical_lit(a * b)
    end
end

Base.@nospecializeinfer function lit_div(@nospecialize(a::ExactNum), @nospecialize(b::ExactNum))
    iszero(b) && throw(DivideError())
    if a isa ExactReal && b isa ExactReal
        if (a isa Int64 || a isa Rational{Int64}) && (b isa Int64 || b isa Rational{Int64})
            fast = _lit_rat64_div(a, b)
            fast === nothing || return fast
        end
        return canonical_lit(Rational{BigInt}(_to_big_exact(a)) // Rational{BigInt}(_to_big_exact(b)))
    end
    (ra, ia), (rb, ib) = _to_big_crat(a), _to_big_crat(b)
    denom = rb * rb + ib * ib
    canonical_lit(Complex{Rational{BigInt}}((ra * rb + ia * ib) // denom, (ia * rb - ra * ib) // denom))
end
Base.@nospecializeinfer function lit_div(@nospecialize(a::LitNum), @nospecialize(b::LitNum))
    iszero(b) && throw(DivideError())
    b === Int64(1) && return a
    b === Int64(-1) && return lit_neg(a)
    _with_bf_prec(a, b) do;
        canonical_lit(a / b)
    end
end

Base.@nospecializeinfer function lit_pow(@nospecialize(a::ExactNum), @nospecialize(k::Integer))
    k == 0 && return Int64(1)
    k == 1 && return a
    if lit_iszero(a)
        k < 0 && throw(DivideError())
        return Int64(0)
    end
    lit_isone(a) && return Int64(1)
    lit_isminusone(a) && return iseven(k) ? Int64(1) : Int64(-1)
    if a isa ExactComplex && iszero(real(a)) && (imag(a) == 1 || imag(a) == -1)
        r, s = mod(k, 4), (imag(a) == 1 ? Int64(1) : Int64(-1))
        return r == 0 ? Int64(1) : r == 1 ? Complex{Int64}(0, s) : r == 2 ? Int64(-1) : Complex{Int64}(0, -s)
    end
    k < 0 && return lit_pow(lit_div(Int64(1), a), -BigInt(k))
    ki = k <= typemax(Int) ? Int(k) : k
    a isa ExactReal && return canonical_lit(_to_big_exact(a)^ki)
    ra, ia = _to_big_crat(a)
    canonical_lit(Complex{Rational{BigInt}}(ra, ia)^ki)
end
Base.@nospecializeinfer function lit_pow(@nospecialize(a::InexactNum), @nospecialize(k::Integer))
    k == 0 && return canonical_lit(one(a))
    k == 1 && return a
    _with_bf_prec(a) do
        if k < 0 && k == typemin(Int64)
            canonical_lit(inv(a)^BigInt(-BigInt(k)))
        elseif typemin(Int) <= k <= typemax(Int)
            canonical_lit(a^Int(k))
        else
            canonical_lit(a^k)
        end
    end
end

Base.@nospecializeinfer exactify_lit(@nospecialize(x::ExactNum)) = x
Base.@nospecializeinfer function exactify_lit(@nospecialize(x::InexactReal))
    iszero(x) && return Int64(0)
    isfinite(x) || throw(DomainError(x, "Cannot exactify non-finite float literal"))
    _with_bf_prec(x) do;
        canonical_lit(Rational{BigInt}(x))
    end
end
Base.@nospecializeinfer function exactify_lit(@nospecialize(z::InexactComplex))
    lit_add(exactify_lit(real(z)), lit_mul(exactify_lit(imag(z)), Complex{Int64}(0, 1)))
end

struct LitKey
    exact::Bool
    val::LitNum
    Base.@nospecializeinfer LitKey(exact::Bool, @nospecialize(val::LitNum)) = new(exact, val)
end
Base.:(==)(a::LitKey, b::LitKey) =
    a.exact == b.exact && typeof(a.val) === typeof(b.val) && isequal(a.val, b.val)
Base.hash(a::LitKey, h::UInt) = hash(a.val, hash(typeof(a.val), hash(a.exact, h)))
