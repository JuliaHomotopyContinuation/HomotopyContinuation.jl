# Overflow-safe exact vs. inexact numeric literal arithmetic for SymbolicKit.
# Common literals (`Int64`, `Float64`, `Rational{Int64}`, `Complex{Int64}`, `ComplexF64`)
# are stored unboxed inside the 24-byte `isbits` `LitVal`. Arbitrary-precision literals live
# in concrete typed side pools accessed only behind `@cold` barriers so `BigInt`/`BigFloat`
# arithmetic is never compiled into the package image.

const ExactReal = Union{Int64, BigInt, Rational{Int64}, Rational{BigInt}}
const ExactComplex = Union{Complex{Int64}, Complex{BigInt}, Complex{Rational{Int64}}, Complex{Rational{BigInt}}}
const ExactNum = Union{ExactReal, ExactComplex}

const InexactReal = Union{Float64, BigFloat}
const InexactComplex = Union{ComplexF64, Complex{BigFloat}}
const InexactNum = Union{InexactReal, InexactComplex}

const LitNum = Union{ExactNum, InexactNum}

@enum LitTag::UInt8 begin
    LIT_INT = 1
    LIT_FLOAT = 2
    LIT_RAT64 = 3
    LIT_CINT64 = 4
    LIT_CF64 = 5
    LIT_BIGINT = 6
    LIT_BIGFLOAT = 7
    LIT_RATBIG = 8
    LIT_CBIGINT = 9
    LIT_CBIGFLOAT = 10
    LIT_CRAT64 = 11
    LIT_CRATBIG = 12
end

struct LitVal
    tag::LitTag
    a::UInt64
    b::UInt64
end

struct _BigLitPool
    lock::ReentrantLock
    bigints::Vector{BigInt}
    bigints_idx::Dict{BigInt, Int64}
    bigfloats::Vector{BigFloat}
    bigfloats_idx::Dict{Tuple{BigFloat, Int}, Int64}
    ratbigs::Vector{Rational{BigInt}}
    ratbigs_idx::Dict{Rational{BigInt}, Int64}
    cbigints::Vector{Complex{BigInt}}
    cbigints_idx::Dict{Complex{BigInt}, Int64}
    cbigfloats::Vector{Complex{BigFloat}}
    cbigfloats_idx::Dict{Tuple{Complex{BigFloat}, Int, Int}, Int64}
    crat64s::Vector{Complex{Rational{Int64}}}
    crat64s_idx::Dict{Complex{Rational{Int64}}, Int64}
    cratbigs::Vector{Complex{Rational{BigInt}}}
    cratbigs_idx::Dict{Complex{Rational{BigInt}}, Int64}
end

const _BIG_LITERALS = _BigLitPool(
    ReentrantLock(),
    BigInt[],
    Dict{BigInt, Int64}(),
    BigFloat[],
    Dict{Tuple{BigFloat, Int}, Int64}(),
    Rational{BigInt}[],
    Dict{Rational{BigInt}, Int64}(),
    Complex{BigInt}[],
    Dict{Complex{BigInt}, Int64}(),
    Complex{BigFloat}[],
    Dict{Tuple{Complex{BigFloat}, Int, Int}, Int64}(),
    Complex{Rational{Int64}}[],
    Dict{Complex{Rational{Int64}}, Int64}(),
    Complex{Rational{BigInt}}[],
    Dict{Complex{Rational{BigInt}}, Int64}(),
)

@inline _lit_int(x::Int64) = LitVal(LIT_INT, reinterpret(UInt64, x), UInt64(0))
@inline _lit_float(x::Float64) = LitVal(LIT_FLOAT, reinterpret(UInt64, iszero(x) ? 0.0 : x), UInt64(0))
@inline _lit_rat64(n::Int64, d::Int64) = LitVal(LIT_RAT64, reinterpret(UInt64, n), reinterpret(UInt64, d))
@inline _lit_cint64(re::Int64, im_p::Int64) =
    im_p == 0 ? _lit_int(re) : LitVal(LIT_CINT64, reinterpret(UInt64, re), reinterpret(UInt64, im_p))
@inline function _lit_cf64(re::Float64, im_p::Float64)
    iszero(im_p) && return _lit_float(re)
    return LitVal(LIT_CF64, reinterpret(UInt64, iszero(re) ? 0.0 : re), reinterpret(UInt64, im_p))
end

const LIT_ZERO = _lit_int(Int64(0))
const LIT_ONE = _lit_int(Int64(1))
const LIT_MONE = _lit_int(Int64(-1))
const LIT_TWO = _lit_int(Int64(2))
const LIT_IM = _lit_cint64(Int64(0), Int64(1))

@inline is_exact_num(::ExactNum) = true
@inline is_exact_num(::InexactNum) = false
@inline is_exact_num(v::LitVal) =
    v.tag !== LIT_FLOAT && v.tag !== LIT_CF64 && v.tag !== LIT_BIGFLOAT && v.tag !== LIT_CBIGFLOAT

@inline _lit_as_int(v::LitVal) = reinterpret(Int64, v.a)
@inline _lit_as_float(v::LitVal) = reinterpret(Float64, v.a)
@inline _lit_as_rat64_parts(v::LitVal) = (reinterpret(Int64, v.a), reinterpret(Int64, v.b))
@inline _lit_as_cint64_parts(v::LitVal) = (reinterpret(Int64, v.a), reinterpret(Int64, v.b))
@inline _lit_as_cf64(v::LitVal) = ComplexF64(reinterpret(Float64, v.a), reinterpret(Float64, v.b))

@inline _big_key(x::BigFloat) = (x, precision(x))
@inline _big_key(x::Complex{BigFloat}) = (x, precision(real(x)), precision(imag(x)))
@inline _big_key(x) = x

@noinline function _store_big_lit(tag::LitTag, vec::Vector{T}, idx_map::Dict{K, Int64}, x::T)::LitVal where {T, K}
    key = _big_key(x)
    lock(_BIG_LITERALS.lock)
    try
        existing = get(idx_map, key, Int64(0))
        if existing != 0
            return LitVal(tag, UInt64(existing), UInt64(0))
        end
        push!(vec, x)
        i = Int64(length(vec))
        idx_map[key] = i
        return LitVal(tag, UInt64(i), UInt64(0))
    finally
        unlock(_BIG_LITERALS.lock)
    end
end

@noinline function _get_big_lit(vec::Vector{T}, idx::UInt64)::T where {T}
    lock(_BIG_LITERALS.lock)
    try
        return @inbounds vec[Int(idx)]
    finally
        unlock(_BIG_LITERALS.lock)
    end
end

@inline _canon_int(n::Int64) = n
@noinline _canon_int(n::Integer) = typemin(Int64) <= n <= typemax(Int64) ? Int64(n) : BigInt(n)

@noinline function _canon_rat(r::Rational)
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
    return p > precision(BigFloat) ? setprecision(f, BigFloat, p) : f()
end

@inline canonical_lit(x::Bool) = Int64(x)
@inline canonical_lit(x::Int64) = x
@inline canonical_lit(x::Integer) = _canon_int(x)
@inline canonical_lit(x::Rational) = _canon_rat(x)
@inline canonical_lit(x::Float64) = iszero(x) ? 0.0 : x
@inline canonical_lit(x::Union{Float16, Float32}) = canonical_lit(Float64(x))
@inline canonical_lit(x::BigFloat) = iszero(x) ? zero(BigFloat) : x
@inline canonical_lit(x::AbstractFloat) = canonical_lit(BigFloat(x))

Base.@nospecializeinfer @noinline function canonical_lit(@nospecialize(z::Complex))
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
    return Complex{Rational{BigInt}}(Rational{BigInt}(re), Rational{BigInt}(im_p))
end

# Convert Julia Number -> LitVal (fast unboxed paths for small types; `@cold` for big types).
@inline lit_val(x::LitVal) = x
@inline lit_val(x::Bool) = _lit_int(Int64(x))
@inline lit_val(x::Int64) = _lit_int(x)
@inline lit_val(x::Union{Int8, Int16, Int32, UInt8, UInt16, UInt32}) = _lit_int(Int64(x))
@inline lit_val(x::Float64) = _lit_float(x)
@inline lit_val(x::Union{Float16, Float32}) = _lit_float(Float64(x))
@inline lit_val(z::ComplexF64) = _lit_cf64(real(z), imag(z))
@inline lit_val(z::Complex{Int64}) = _lit_cint64(real(z), imag(z))
@inline lit_val(z::Complex{Bool}) = _lit_cint64(Int64(real(z)), Int64(imag(z)))
@inline lit_val(z::Complex{<:Union{Int8, Int16, Int32}}) = _lit_cint64(Int64(real(z)), Int64(imag(z)))
@inline lit_val(z::Complex{<:Union{Float16, Float32}}) = _lit_cf64(Float64(real(z)), Float64(imag(z)))
@inline function lit_val(r::Rational{Int64})
    n, d = numerator(r), denominator(r)
    d == 1 && return _lit_int(n)
    if typemin(Int64) < n < typemax(Int64) && typemin(Int64) < d < typemax(Int64)
        return _lit_rat64(n, d)
    end
    return @cold _lit_val_big(r)::LitVal
end
@inline function lit_val(r::Rational{<:Union{Int8, Int16, Int32}})
    n, d = Int64(numerator(r)), Int64(denominator(r))
    return d == 1 ? _lit_int(n) : _lit_rat64(n, d)
end
@inline lit_val(x::Union{Real, Complex}) = @cold _lit_val_big(x)::LitVal

@noinline function _lit_val_from_canon(@nospecialize(c::LitNum))::LitVal
    c isa Int64 && return _lit_int(c)
    c isa Float64 && return _lit_float(c)
    c isa Rational{Int64} && return _lit_rat64(numerator(c), denominator(c))
    c isa Complex{Int64} && return _lit_cint64(real(c), imag(c))
    c isa ComplexF64 && return _lit_cf64(real(c), imag(c))
    c isa BigInt && return _store_big_lit(LIT_BIGINT, _BIG_LITERALS.bigints, _BIG_LITERALS.bigints_idx, c)
    c isa BigFloat && return _store_big_lit(LIT_BIGFLOAT, _BIG_LITERALS.bigfloats, _BIG_LITERALS.bigfloats_idx, c)
    c isa Rational{BigInt} && return _store_big_lit(LIT_RATBIG, _BIG_LITERALS.ratbigs, _BIG_LITERALS.ratbigs_idx, c)
    c isa Complex{BigInt} && return _store_big_lit(LIT_CBIGINT, _BIG_LITERALS.cbigints, _BIG_LITERALS.cbigints_idx, c)
    c isa Complex{BigFloat} && return _store_big_lit(LIT_CBIGFLOAT, _BIG_LITERALS.cbigfloats, _BIG_LITERALS.cbigfloats_idx, c)
    c isa Complex{Rational{Int64}} && return _store_big_lit(LIT_CRAT64, _BIG_LITERALS.crat64s, _BIG_LITERALS.crat64s_idx, c)
    return _store_big_lit(LIT_CRATBIG, _BIG_LITERALS.cratbigs, _BIG_LITERALS.cratbigs_idx, c::Complex{Rational{BigInt}})
end

Base.@nospecializeinfer @noinline function _lit_val_big(@nospecialize(x))::LitVal
    return _lit_val_from_canon(canonical_lit(x))
end

# Convert LitVal -> Julia Number (boundary conversion).
@noinline function _lit_to_num_big(v::LitVal)::LitNum
    t = v.tag
    t === LIT_BIGINT && return _get_big_lit(_BIG_LITERALS.bigints, v.a)
    t === LIT_BIGFLOAT && return _get_big_lit(_BIG_LITERALS.bigfloats, v.a)
    t === LIT_RATBIG && return _get_big_lit(_BIG_LITERALS.ratbigs, v.a)
    t === LIT_CBIGINT && return _get_big_lit(_BIG_LITERALS.cbigints, v.a)
    t === LIT_CBIGFLOAT && return _get_big_lit(_BIG_LITERALS.cbigfloats, v.a)
    t === LIT_CRAT64 && return _get_big_lit(_BIG_LITERALS.crat64s, v.a)
    return _get_big_lit(_BIG_LITERALS.cratbigs, v.a)
end

@inline function lit_to_num(v::LitVal)
    t = v.tag
    t === LIT_INT && return _lit_as_int(v)
    t === LIT_FLOAT && return _lit_as_float(v)
    t === LIT_RAT64 && return Rational{Int64}(reinterpret(Int64, v.a), reinterpret(Int64, v.b))
    t === LIT_CINT64 && return Complex{Int64}(reinterpret(Int64, v.a), reinterpret(Int64, v.b))
    t === LIT_CF64 && return _lit_as_cf64(v)
    return @cold _lit_to_num_big(v)
end

# Predicates and hashing on LitVal
@noinline _lit_iszero_big(v::LitVal)::Bool = iszero(_lit_to_num_big(v))
@noinline function _lit_isone_big(v::LitVal)::Bool
    x = _lit_to_num_big(v)
    return x isa ExactNum ? (x == 1) : (x == 1.0 && (x isa Real || iszero(imag(x))))
end
@noinline function _lit_isminusone_big(v::LitVal)::Bool
    x = _lit_to_num_big(v)
    return x isa ExactNum ? (x == -1) : (x == -1.0 && (x isa Real || iszero(imag(x))))
end
@noinline function _lit_isnegreal_big(v::LitVal)::Bool
    x = _lit_to_num_big(v)
    return x isa Real && x < 0
end
@noinline _lit_real_isneg_big(v::LitVal)::Bool = real(_lit_to_num_big(v)) < 0
@noinline _lit_same_big(a::LitVal, b::LitVal)::Bool = isequal(_lit_to_num_big(a), _lit_to_num_big(b))
@noinline _lit_hash_big(a::LitVal, h::UInt)::UInt = hash(_lit_to_num_big(a), hash(a.tag, h))

@inline function lit_iszero(v::LitVal)::Bool
    v.tag === LIT_INT && return v.a == UInt64(0)
    v.tag === LIT_FLOAT && return iszero(_lit_as_float(v))
    v.tag <= LIT_CF64 && return false
    return @cold _lit_iszero_big(v)::Bool
end
@inline function lit_isone(v::LitVal)::Bool
    v.tag === LIT_INT && return _lit_as_int(v) == Int64(1)
    v.tag === LIT_FLOAT && return _lit_as_float(v) == 1.0
    v.tag <= LIT_CF64 && return false
    return @cold _lit_isone_big(v)::Bool
end
@inline function lit_isminusone(v::LitVal)::Bool
    v.tag === LIT_INT && return _lit_as_int(v) == Int64(-1)
    v.tag === LIT_FLOAT && return _lit_as_float(v) == -1.0
    v.tag <= LIT_CF64 && return false
    return @cold _lit_isminusone_big(v)::Bool
end
@inline function lit_isnegreal(v::LitVal)::Bool
    v.tag === LIT_INT && return _lit_as_int(v) < Int64(0)
    v.tag === LIT_FLOAT && return _lit_as_float(v) < 0.0
    v.tag === LIT_RAT64 && return reinterpret(Int64, v.a) < Int64(0)
    v.tag <= LIT_CF64 && return false
    return @cold _lit_isnegreal_big(v)::Bool
end
@inline function lit_real_isneg(v::LitVal)::Bool
    (v.tag === LIT_INT || v.tag === LIT_RAT64 || v.tag === LIT_CINT64) && return reinterpret(Int64, v.a) < Int64(0)
    (v.tag === LIT_FLOAT || v.tag === LIT_CF64) && return reinterpret(Float64, v.a) < 0.0
    return @cold _lit_real_isneg_big(v)::Bool
end
@inline lit_needs_parens(v::LitVal)::Bool =
    v.tag === LIT_RAT64 || v.tag === LIT_CINT64 || v.tag === LIT_CF64 ||
    v.tag >= LIT_RATBIG || lit_isnegreal(v)
@inline lit_needs_coeff_parens(v::LitVal)::Bool =
    v.tag === LIT_RAT64 || v.tag === LIT_CINT64 || v.tag === LIT_CF64 || v.tag >= LIT_RATBIG

@noinline function _lit_same_slow(a::LitVal, b::LitVal)::Bool
    if a.tag === LIT_FLOAT
        return isequal(_lit_as_float(a), _lit_as_float(b))
    elseif a.tag === LIT_CF64
        return isequal(reinterpret(Float64, a.a), reinterpret(Float64, b.a)) &&
            isequal(reinterpret(Float64, a.b), reinterpret(Float64, b.b))
    end
    a.a == b.a && return true
    return @cold _lit_same_big(a, b)::Bool
end

@inline function _lit_same(a::LitVal, b::LitVal)::Bool
    a.tag === b.tag || return false
    if a.tag === LIT_INT || a.tag === LIT_RAT64 || a.tag === LIT_CINT64
        return a.a === b.a && a.b === b.b
    end
    return _lit_same_slow(a, b)
end

@noinline function _lit_hash_slow(a::LitVal, h::UInt)::UInt
    if a.tag === LIT_FLOAT
        return hash(_lit_as_float(a), hash(LIT_FLOAT, h))
    elseif a.tag === LIT_CF64
        return hash(reinterpret(Float64, a.b), hash(reinterpret(Float64, a.a), hash(LIT_CF64, h)))
    end
    return @cold _lit_hash_big(a, h)::UInt
end

@inline function _lit_hash(a::LitVal, h::UInt)::UInt
    if a.tag === LIT_INT || a.tag === LIT_RAT64 || a.tag === LIT_CINT64
        return hash(a.b, hash(a.a, hash(a.tag, h)))
    end
    return _lit_hash_slow(a, h)
end

Base.:(==)(a::LitVal, b::LitVal) = _lit_same(a, b)
Base.isequal(a::LitVal, b::LitVal) = _lit_same(a, b)
Base.hash(a::LitVal, h::UInt) = _lit_hash(a, h)

@noinline _lit_eq_num_big(a::LitVal, @nospecialize(b))::Bool = lit_to_num(a) == b
@inline function _lit_eq_num(a::LitVal, b::Union{Real, Complex})::Bool
    a.tag === LIT_INT && return _lit_as_int(a) == b
    a.tag === LIT_FLOAT && return _lit_as_float(a) == b
    a.tag === LIT_RAT64 && return Rational{Int64}(reinterpret(Int64, a.a), reinterpret(Int64, a.b)) == b
    a.tag === LIT_CINT64 && return Complex{Int64}(reinterpret(Int64, a.a), reinterpret(Int64, a.b)) == b
    a.tag === LIT_CF64 && return _lit_as_cf64(a) == b
    return @cold _lit_eq_num_big(a, b)::Bool
end

@noinline _lit_real_big(v::LitVal)::LitVal = _lit_val_big(real(_lit_to_num_big(v)))
@noinline _lit_imag_big(v::LitVal)::LitVal = _lit_val_big(imag(_lit_to_num_big(v)))
@inline function lit_real(v::LitVal)::LitVal
    (v.tag === LIT_INT || v.tag === LIT_FLOAT || v.tag === LIT_RAT64) && return v
    v.tag === LIT_CINT64 && return _lit_int(reinterpret(Int64, v.a))
    v.tag === LIT_CF64 && return _lit_float(reinterpret(Float64, v.a))
    return @cold _lit_real_big(v)::LitVal
end
@inline function lit_imag(v::LitVal)::LitVal
    (v.tag === LIT_INT || v.tag === LIT_RAT64) && return LIT_ZERO
    v.tag === LIT_FLOAT && return _lit_float(0.0)
    v.tag === LIT_CINT64 && return _lit_int(reinterpret(Int64, v.b))
    v.tag === LIT_CF64 && return _lit_float(reinterpret(Float64, v.b))
    return @cold _lit_imag_big(v)::LitVal
end

@noinline _lit_to_cf64_big(v::LitVal)::ComplexF64 = ComplexF64(_lit_to_num_big(v))
@noinline function lit_to_complex_f64(v::LitVal)::ComplexF64
    v.tag === LIT_INT && return ComplexF64(Float64(_lit_as_int(v)), 0.0)
    v.tag === LIT_FLOAT && return ComplexF64(_lit_as_float(v), 0.0)
    v.tag === LIT_RAT64 && return ComplexF64(Float64(Rational{Int64}(reinterpret(Int64, v.a), reinterpret(Int64, v.b))), 0.0)
    v.tag === LIT_CINT64 && return ComplexF64(Float64(reinterpret(Int64, v.a)), Float64(reinterpret(Int64, v.b)))
    v.tag === LIT_CF64 && return _lit_as_cf64(v)
    return @cold _lit_to_cf64_big(v)::ComplexF64
end

@inline _lit_small_inexact_val(v::LitVal)::ComplexF64 = lit_to_complex_f64(v)
@inline function _lit_small_real_f64(v::LitVal)::Float64
    v.tag === LIT_FLOAT && return _lit_as_float(v)
    v.tag === LIT_INT && return Float64(_lit_as_int(v))
    return Float64(Rational{Int64}(reinterpret(Int64, v.a), reinterpret(Int64, v.b)))
end

# Checked Int64 rational helpers (pure register arithmetic, no BigInt).
@inline function _rat64_parts_val(v::LitVal)
    return v.tag === LIT_INT ? (reinterpret(Int64, v.a), Int64(1)) :
        (reinterpret(Int64, v.a), reinterpret(Int64, v.b))
end

@inline function _rat64_canon_lit(n::Int64, d::Int64)::Tuple{Bool, LitVal}
    d == 1 && return (true, _lit_int(n))
    (n == typemin(Int64) || d == typemin(Int64)) && return (false, LIT_ZERO)
    g = gcd(n, d)
    n2 = div(n, g)
    d2 = div(d, g)
    if d2 < 0
        (n2 == typemin(Int64) || d2 == typemin(Int64)) && return (false, LIT_ZERO)
        n2 = -n2
        d2 = -d2
    end
    d2 == 1 && return (true, _lit_int(n2))
    (n2 == typemin(Int64) || n2 == typemax(Int64) || d2 == typemax(Int64)) && return (false, LIT_ZERO)
    return (true, _lit_rat64(n2, d2))
end

@inline function _rat64_add_raw(na::Int64, da::Int64, nb::Int64, db::Int64)::Tuple{Bool, LitVal}
    g = gcd(da, db)
    da_g = div(da, g)
    db_g = div(db, g)
    p1, ov1 = Base.Checked.mul_with_overflow(na, db_g)
    p2, ov2 = Base.Checked.mul_with_overflow(nb, da_g)
    s, ov3 = Base.Checked.add_with_overflow(p1, p2)
    d, ov4 = Base.Checked.mul_with_overflow(da_g, db)
    (ov1 | ov2 | ov3 | ov4) && return (false, LIT_ZERO)
    return _rat64_canon_lit(s, d)
end

@inline function _rat64_mul_raw(na::Int64, da::Int64, nb::Int64, db::Int64)::Tuple{Bool, LitVal}
    (na == typemin(Int64) || nb == typemin(Int64)) && return (false, LIT_ZERO)
    g1 = gcd(na, db)
    g2 = gcd(nb, da)
    n, ov1 = Base.Checked.mul_with_overflow(div(na, g1), div(nb, g2))
    d, ov2 = Base.Checked.mul_with_overflow(div(da, g2), div(db, g1))
    (ov1 | ov2) && return (false, LIT_ZERO)
    return _rat64_canon_lit(n, d)
end

@inline function _rat64_div_raw(na::Int64, da::Int64, nb::Int64, db::Int64)::Tuple{Bool, LitVal}
    nb == 0 && throw(DivideError())
    (nb == typemin(Int64) || db == typemin(Int64) || na == typemin(Int64)) && return (false, LIT_ZERO)
    g1 = gcd(na, nb)
    g2 = gcd(da, db)
    n, ov1 = Base.Checked.mul_with_overflow(div(na, g1), div(db, g2))
    d, ov2 = Base.Checked.mul_with_overflow(div(da, g2), div(nb, g1))
    (ov1 | ov2) && return (false, LIT_ZERO)
    return _rat64_canon_lit(n, d)
end

# Cold arbitrary-precision fallback kernels (never compiled unless reached).
Base.@nospecializeinfer _to_big_exact(@nospecialize(x::Union{Int64, BigInt})) = BigInt(x)
Base.@nospecializeinfer _to_big_exact(@nospecialize(x::Rational)) =
    Rational{BigInt}(BigInt(numerator(x)), BigInt(denominator(x)))
Base.@nospecializeinfer _to_big_crat(@nospecialize(x::ExactNum)) =
    (Rational{BigInt}(real(x)), Rational{BigInt}(imag(x)))

@noinline function _lit_neg_big(x::LitVal)::LitVal
    v = lit_to_num(x)
    if v isa ExactComplex
        ra, ia = _to_big_crat(v)
        return _lit_val_from_canon(canonical_lit(Complex{Rational{BigInt}}(-ra, -ia)))
    elseif v isa ExactReal
        return _lit_val_from_canon(canonical_lit(-_to_big_exact(v)))
    end
    return _lit_val_from_canon(
        _with_bf_prec(v) do;
            canonical_lit(-v)
        end
    )
end

@noinline function _lit_add_big(a::LitVal, b::LitVal)::LitVal
    va, vb = lit_to_num(a), lit_to_num(b)
    if va isa ExactNum && vb isa ExactNum
        if va isa ExactReal && vb isa ExactReal
            return _lit_val_from_canon(canonical_lit(_to_big_exact(va) + _to_big_exact(vb)))
        end
        (ra, ia), (rb, ib) = _to_big_crat(va), _to_big_crat(vb)
        return _lit_val_from_canon(canonical_lit(Complex{Rational{BigInt}}(ra + rb, ia + ib)))
    end
    return _lit_val_from_canon(
        _with_bf_prec(va, vb) do;
            canonical_lit(va + vb)
        end
    )
end

@noinline function _lit_sub_big(a::LitVal, b::LitVal)::LitVal
    va, vb = lit_to_num(a), lit_to_num(b)
    if va isa ExactNum && vb isa ExactNum
        if va isa ExactReal && vb isa ExactReal
            return _lit_val_from_canon(canonical_lit(_to_big_exact(va) - _to_big_exact(vb)))
        end
        (ra, ia), (rb, ib) = _to_big_crat(va), _to_big_crat(vb)
        return _lit_val_from_canon(canonical_lit(Complex{Rational{BigInt}}(ra - rb, ia - ib)))
    end
    return _lit_val_from_canon(
        _with_bf_prec(va, vb) do;
            canonical_lit(va - vb)
        end
    )
end

@noinline function _lit_mul_big(a::LitVal, b::LitVal)::LitVal
    va, vb = lit_to_num(a), lit_to_num(b)
    if va isa ExactNum && vb isa ExactNum
        if va isa ExactReal && vb isa ExactReal
            return _lit_val_from_canon(canonical_lit(_to_big_exact(va) * _to_big_exact(vb)))
        end
        (ra, ia), (rb, ib) = _to_big_crat(va), _to_big_crat(vb)
        return _lit_val_from_canon(canonical_lit(Complex{Rational{BigInt}}(ra * rb - ia * ib, ra * ib + ia * rb)))
    end
    return _lit_val_from_canon(
        _with_bf_prec(va, vb) do;
            canonical_lit(va * vb)
        end
    )
end

@noinline function _lit_div_big(a::LitVal, b::LitVal)::LitVal
    va, vb = lit_to_num(a), lit_to_num(b)
    iszero(vb) && throw(DivideError())
    if va isa ExactNum && vb isa ExactNum
        if va isa ExactReal && vb isa ExactReal
            return _lit_val_from_canon(canonical_lit(Rational{BigInt}(_to_big_exact(va)) // Rational{BigInt}(_to_big_exact(vb))))
        end
        (ra, ia), (rb, ib) = _to_big_crat(va), _to_big_crat(vb)
        denom = rb * rb + ib * ib
        return _lit_val_from_canon(
            canonical_lit(Complex{Rational{BigInt}}((ra * rb + ia * ib) // denom, (ia * rb - ra * ib) // denom))
        )
    end
    return _lit_val_from_canon(
        _with_bf_prec(va, vb) do;
            canonical_lit(va / vb)
        end
    )
end

@noinline function _lit_pow_big(a::LitVal, k::Integer)::LitVal
    va = lit_to_num(a)
    if va isa ExactNum
        k == 0 && return LIT_ONE
        k == 1 && return a
        if iszero(va)
            k < 0 && throw(DivideError())
            return LIT_ZERO
        end
        va == 1 && return LIT_ONE
        va == -1 && return iseven(k) ? LIT_ONE : LIT_MONE
        if va isa ExactComplex && iszero(real(va)) && (imag(va) == 1 || imag(va) == -1)
            r, s = mod(k, 4), (imag(va) == 1 ? Int64(1) : Int64(-1))
            return r == 0 ? LIT_ONE : r == 1 ? _lit_cint64(Int64(0), s) : r == 2 ? LIT_MONE : _lit_cint64(Int64(0), -s)
        end
        k < 0 && return _lit_pow_big(_lit_div_big(LIT_ONE, a), -BigInt(k))
        ki = k <= typemax(Int) ? Int(k) : k
        va isa ExactReal && return _lit_val_from_canon(canonical_lit(_to_big_exact(va)^ki))
        ra, ia = _to_big_crat(va)
        return _lit_val_from_canon(canonical_lit(Complex{Rational{BigInt}}(ra, ia)^ki))
    end
    k == 0 && return _lit_val_from_canon(canonical_lit(one(va)))
    k == 1 && return a
    return _lit_val_from_canon(
        _with_bf_prec(va) do
            if k < 0 && k == typemin(Int64)
                canonical_lit(inv(va)^BigInt(-BigInt(k)))
            elseif typemin(Int) <= k <= typemax(Int)
                canonical_lit(va^Int(k))
            else
                canonical_lit(va^k)
            end
        end
    )
end

@noinline function _exactify_real_litnum(@nospecialize(x::InexactReal))::ExactReal
    iszero(x) && return Int64(0)
    isfinite(x) || throw(DomainError(x, "Cannot exactify non-finite float literal"))
    return _with_bf_prec(x) do;
        canonical_lit(Rational{BigInt}(x))
    end
end

@noinline function _lit_exactify_big(a::LitVal)::LitVal
    va = lit_to_num(a)
    va isa ExactNum && return a
    if va isa InexactReal
        return _lit_val_from_canon(_exactify_real_litnum(va))
    end
    # InexactComplex: compute exact real and imaginary parts in LitNum without intermediate pool pushes
    re_e = _exactify_real_litnum(real(va))
    im_e = _exactify_real_litnum(imag(va))
    iszero(im_e) && return _lit_val_from_canon(re_e)
    return _lit_val_from_canon(canonical_lit(Complex{Rational{BigInt}}(Rational{BigInt}(re_e), Rational{BigInt}(im_e))))
end

# Concrete LitVal arithmetic: tiny Int64/Float64 fast paths inline; mixed-tag paths stay `@noinline`
# to avoid duplicating tag-dispatch code into DAG/IR callers.
@noinline function _lit_neg_slow(x::LitVal)::LitVal
    t = x.tag
    if t === LIT_RAT64
        n, d = _lit_as_rat64_parts(x)
        return n == typemin(Int64) ? @cold(_lit_neg_big(x))::LitVal : _lit_rat64(-n, d)
    elseif t === LIT_CINT64
        re, im_p = _lit_as_cint64_parts(x)
        (re == typemin(Int64) || im_p == typemin(Int64)) && return @cold(_lit_neg_big(x))::LitVal
        return _lit_cint64(-re, -im_p)
    elseif t === LIT_CF64
        return _lit_cf64(-reinterpret(Float64, x.a), -reinterpret(Float64, x.b))
    end
    return @cold(_lit_neg_big(x))::LitVal
end

@inline function lit_neg(x::LitVal)::LitVal
    t = x.tag
    if t === LIT_INT
        n = _lit_as_int(x)
        return n == typemin(Int64) ? @cold(_lit_neg_big(x))::LitVal : _lit_int(-n)
    elseif t === LIT_FLOAT
        return _lit_float(-_lit_as_float(x))
    end
    return _lit_neg_slow(x)
end

@noinline function _lit_add_mixed(a::LitVal, b::LitVal)::LitVal
    ta, tb = a.tag, b.tag
    if ta === LIT_CF64 && tb === LIT_CF64
        r = _lit_as_cf64(a) + _lit_as_cf64(b)
        return _lit_cf64(real(r), imag(r))
    elseif ta <= LIT_CF64 && tb <= LIT_CF64
        if ta === LIT_FLOAT || tb === LIT_FLOAT || ta === LIT_CF64 || tb === LIT_CF64
            (ta === LIT_INT && a.a == 0) && return b
            (tb === LIT_INT && b.a == 0) && return a
            if ta !== LIT_CINT64 && tb !== LIT_CINT64 && ta !== LIT_CF64 && tb !== LIT_CF64
                return _lit_float(_lit_small_real_f64(a) + _lit_small_real_f64(b))
            end
            r = _lit_small_inexact_val(a) + _lit_small_inexact_val(b)
            return _lit_cf64(real(r), imag(r))
        elseif (ta === LIT_INT || ta === LIT_RAT64) && (tb === LIT_INT || tb === LIT_RAT64)
            na, da = _rat64_parts_val(a)
            nb, db = _rat64_parts_val(b)
            ok, v = _rat64_add_raw(na, da, nb, db)
            ok && return v
        elseif (ta === LIT_INT || ta === LIT_CINT64) && (tb === LIT_INT || tb === LIT_CINT64)
            ra = reinterpret(Int64, a.a); ia = ta === LIT_CINT64 ? reinterpret(Int64, a.b) : Int64(0)
            rb = reinterpret(Int64, b.a); ib = tb === LIT_CINT64 ? reinterpret(Int64, b.b) : Int64(0)
            sr, ov1 = Base.Checked.add_with_overflow(ra, rb)
            si, ov2 = Base.Checked.add_with_overflow(ia, ib)
            (ov1 | ov2) || return _lit_cint64(sr, si)
        end
    end
    return @cold(_lit_add_big(a, b))::LitVal
end

@inline function lit_add(a::LitVal, b::LitVal)::LitVal
    ta, tb = a.tag, b.tag
    if ta === LIT_INT && tb === LIT_INT
        r, ov = Base.Checked.add_with_overflow(_lit_as_int(a), _lit_as_int(b))
        return ov ? @cold(_lit_add_big(a, b))::LitVal : _lit_int(r)
    elseif ta === LIT_FLOAT && tb === LIT_FLOAT
        return _lit_float(_lit_as_float(a) + _lit_as_float(b))
    end
    return _lit_add_mixed(a, b)
end

@inline function lit_sub(a::LitVal, b::LitVal)::LitVal
    ta, tb = a.tag, b.tag
    if ta === LIT_INT && tb === LIT_INT
        r, ov = Base.Checked.sub_with_overflow(_lit_as_int(a), _lit_as_int(b))
        return ov ? @cold(_lit_sub_big(a, b))::LitVal : _lit_int(r)
    elseif ta === LIT_FLOAT && tb === LIT_FLOAT
        return _lit_float(_lit_as_float(a) - _lit_as_float(b))
    elseif ta > LIT_CF64 || tb > LIT_CF64
        return @cold(_lit_sub_big(a, b))::LitVal
    end
    return lit_add(a, lit_neg(b))
end

@noinline function _lit_mul_mixed(a::LitVal, b::LitVal)::LitVal
    ta, tb = a.tag, b.tag
    if ta === LIT_CF64 && tb === LIT_CF64
        r = _lit_as_cf64(a) * _lit_as_cf64(b)
        return _lit_cf64(real(r), imag(r))
    elseif ta <= LIT_CF64 && tb <= LIT_CF64
        if ta === LIT_FLOAT || tb === LIT_FLOAT || ta === LIT_CF64 || tb === LIT_CF64
            (ta === LIT_INT && _lit_as_int(a) == 1) && return b
            (tb === LIT_INT && _lit_as_int(b) == 1) && return a
            (ta === LIT_INT && _lit_as_int(a) == -1) && return lit_neg(b)
            (tb === LIT_INT && _lit_as_int(b) == -1) && return lit_neg(a)
            if ta !== LIT_CINT64 && tb !== LIT_CINT64 && ta !== LIT_CF64 && tb !== LIT_CF64
                return _lit_float(_lit_small_real_f64(a) * _lit_small_real_f64(b))
            end
            r = _lit_small_inexact_val(a) * _lit_small_inexact_val(b)
            return _lit_cf64(real(r), imag(r))
        elseif (ta === LIT_INT || ta === LIT_RAT64) && (tb === LIT_INT || tb === LIT_RAT64)
            na, da = _rat64_parts_val(a)
            nb, db = _rat64_parts_val(b)
            ok, v = _rat64_mul_raw(na, da, nb, db)
            ok && return v
        elseif (ta === LIT_INT || ta === LIT_CINT64) && (tb === LIT_INT || tb === LIT_CINT64)
            ra = reinterpret(Int64, a.a); ia = ta === LIT_CINT64 ? reinterpret(Int64, a.b) : Int64(0)
            rb = reinterpret(Int64, b.a); ib = tb === LIT_CINT64 ? reinterpret(Int64, b.b) : Int64(0)
            p1, ov1 = Base.Checked.mul_with_overflow(ra, rb)
            p2, ov2 = Base.Checked.mul_with_overflow(ia, ib)
            sr, ov3 = Base.Checked.sub_with_overflow(p1, p2)
            p3, ov4 = Base.Checked.mul_with_overflow(ra, ib)
            p4, ov5 = Base.Checked.mul_with_overflow(ia, rb)
            si, ov6 = Base.Checked.add_with_overflow(p3, p4)
            (ov1 | ov2 | ov3 | ov4 | ov5 | ov6) || return _lit_cint64(sr, si)
        end
    end
    return @cold(_lit_mul_big(a, b))::LitVal
end

@inline function lit_mul(a::LitVal, b::LitVal)::LitVal
    ta, tb = a.tag, b.tag
    if ta === LIT_INT && tb === LIT_INT
        r, ov = Base.Checked.mul_with_overflow(_lit_as_int(a), _lit_as_int(b))
        return ov ? @cold(_lit_mul_big(a, b))::LitVal : _lit_int(r)
    elseif ta === LIT_FLOAT && tb === LIT_FLOAT
        return _lit_float(_lit_as_float(a) * _lit_as_float(b))
    end
    return _lit_mul_mixed(a, b)
end

@noinline function lit_div(a::LitVal, b::LitVal)::LitVal
    lit_iszero(b) && throw(DivideError())
    ta, tb = a.tag, b.tag
    if ta <= LIT_CF64 && tb <= LIT_CF64
        if ta === LIT_FLOAT || tb === LIT_FLOAT || ta === LIT_CF64 || tb === LIT_CF64
            (tb === LIT_INT && _lit_as_int(b) == 1) && return a
            (tb === LIT_INT && _lit_as_int(b) == -1) && return lit_neg(a)
            if ta !== LIT_CINT64 && tb !== LIT_CINT64 && ta !== LIT_CF64 && tb !== LIT_CF64
                return _lit_float(_lit_small_real_f64(a) / _lit_small_real_f64(b))
            end
            r = _lit_small_inexact_val(a) / _lit_small_inexact_val(b)
            return _lit_cf64(real(r), imag(r))
        elseif (ta === LIT_INT || ta === LIT_RAT64) && (tb === LIT_INT || tb === LIT_RAT64)
            na, da = _rat64_parts_val(a)
            nb, db = _rat64_parts_val(b)
            ok, v = _rat64_div_raw(na, da, nb, db)
            ok && return v
        end
    end
    return @cold(_lit_div_big(a, b))::LitVal
end

@inline function _int64_pow_checked(base::Int64, k::Int64)::Tuple{Bool, Int64}
    res = Int64(1)
    cur = base
    e = k
    while e > 0
        if isodd(e)
            res, ov = Base.Checked.mul_with_overflow(res, cur)
            ov && return (false, Int64(0))
        end
        e >>= 1
        if e > 0
            cur, ov = Base.Checked.mul_with_overflow(cur, cur)
            ov && return (false, Int64(0))
        end
    end
    return (true, res)
end

@noinline lit_pow(a::Number, k::Integer) = lit_to_num(lit_pow(lit_val(a), k))

@noinline function lit_pow(a::LitVal, k::Integer)::LitVal
    if k == 0
        is_exact_num(a) && return LIT_ONE
        a.tag === LIT_FLOAT && return _lit_float(1.0)
        a.tag === LIT_CF64 && return _lit_float(1.0)
        return @cold(_lit_pow_big(a, k))::LitVal
    end
    k == 1 && return a
    t = a.tag
    if t === LIT_INT
        v = _lit_as_int(a)
        if v == 0
            k < 0 && throw(DivideError())
            return LIT_ZERO
        end
        v == 1 && return LIT_ONE
        v == -1 && return iseven(k) ? LIT_ONE : LIT_MONE
        if k > 0 && k <= typemax(Int64)
            ok, r = _int64_pow_checked(v, Int64(k))
            ok && return _lit_int(r)
        elseif k < 0 && k > typemin(Int64)
            ok, r = _int64_pow_checked(v, -Int64(k))
            if ok
                ok2, rv = _rat64_canon_lit(Int64(1), r)
                ok2 && return rv
            end
        end
    elseif t === LIT_FLOAT
        if typemin(Int) < k <= typemax(Int)
            return _lit_float(_lit_as_float(a)^Int(k))
        end
    elseif t === LIT_CF64
        if typemin(Int) < k <= typemax(Int)
            r = _lit_as_cf64(a)^Int(k)
            return _lit_cf64(real(r), imag(r))
        end
    elseif t === LIT_CINT64
        re, im_p = _lit_as_cint64_parts(a)
        if re == 0 && (im_p == 1 || im_p == -1)
            r, s = mod(k, 4), im_p
            return r == 0 ? LIT_ONE : r == 1 ? _lit_cint64(Int64(0), s) : r == 2 ? LIT_MONE : _lit_cint64(Int64(0), -s)
        end
    end
    return @cold(_lit_pow_big(a, k))::LitVal
end

@inline function exactify_lit(a::LitVal)::LitVal
    is_exact_num(a) && return a
    lit_iszero(a) && return LIT_ZERO
    if a.tag === LIT_FLOAT
        x = _lit_as_float(a)
        isfinite(x) || throw(DomainError(x, "Cannot exactify non-finite float literal"))
        if isinteger(x) && -9.0e18 < x < 9.0e18
            return _lit_int(Int64(x))
        end
    end
    return @cold(_lit_exactify_big(a))::LitVal
end

# Public/cross-submodule convenience overload accepting Julia numbers and returning Julia numbers.
@inline exactify_lit(x::ExactNum) = x
@inline function exactify_lit(x::Float64)
    iszero(x) && return Int64(0)
    isfinite(x) || throw(DomainError(x, "Cannot exactify non-finite float literal"))
    isinteger(x) && -9.0e18 < x < 9.0e18 && return Int64(x)
    return lit_to_num(@cold(_lit_exactify_big(_lit_float(x)))::LitVal)
end
@inline function exactify_lit(z::ComplexF64)
    iszero(imag(z)) && return exactify_lit(real(z))
    return lit_to_num(@cold(_lit_exactify_big(_lit_cf64(real(z), imag(z))))::LitVal)
end
Base.@nospecializeinfer @noinline exactify_lit(@nospecialize(x::Union{Real, Complex})) =
    lit_to_num(exactify_lit(lit_val(x)))

# Convenience overloads for Julia Number callers of lit_* helpers (used by `_eval_add`/`_eval_mul`).
@inline lit_iszero(x::LitNum) = iszero(x)
@inline lit_isone(x::LitNum) = x isa ExactNum ? (x == 1) : (x == 1.0 && (x isa Real || iszero(imag(x))))
@inline lit_isminusone(x::LitNum) = x isa ExactNum ? (x == -1) : (x == -1.0 && (x isa Real || iszero(imag(x))))
@inline lit_add(a::ExactNum, b::ExactNum) = lit_to_num(lit_add(lit_val(a), lit_val(b)))
@inline lit_mul(a::ExactNum, b::ExactNum) = lit_to_num(lit_mul(lit_val(a), lit_val(b)))
@inline lit_pow(a::ExactNum, k::Integer) = lit_to_num(lit_pow(lit_val(a), k))
