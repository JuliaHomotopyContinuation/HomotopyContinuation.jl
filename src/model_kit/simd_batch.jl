# Cross-path SIMD complex value type for W-wide batched Float64 evaluation and Taylor
# series. Stored as split real/imaginary NTuples (64 bytes for W = 4, 128 bytes for W = 8)
# so LLVM lowers elementwise muladd/add/mul to native NEON/AVX2 vector instructions with
# zero external dependencies and zero per-system LLVM compilation cost.

struct ComplexVec{W}
    r::NTuple{W,Float64}
    i::NTuple{W,Float64}
end

const ComplexVec8 = ComplexVec{8}
const ComplexVec4 = ComplexVec{4}

@inline ComplexVec{W}(z::ComplexF64) where {W} =
    ComplexVec{W}(ntuple(_ -> real(z), Val(W)), ntuple(_ -> imag(z), Val(W)))
@inline ComplexVec{W}(x::Real) where {W} =
    ComplexVec{W}(ntuple(_ -> Float64(x), Val(W)), ntuple(_ -> 0.0, Val(W)))
@inline ComplexVec{W}(z::Number) where {W} = ComplexVec{W}(ComplexF64(z))
@inline ComplexVec{W}(z::ComplexVec{W}) where {W} = z

@inline Base.zero(::Type{ComplexVec{W}}) where {W} =
    ComplexVec{W}(ntuple(_ -> 0.0, Val(W)), ntuple(_ -> 0.0, Val(W)))
@inline Base.zero(::ComplexVec{W}) where {W} = zero(ComplexVec{W})
@inline Base.one(::Type{ComplexVec{W}}) where {W} =
    ComplexVec{W}(ntuple(_ -> 1.0, Val(W)), ntuple(_ -> 0.0, Val(W)))
@inline Base.one(::ComplexVec{W}) where {W} = one(ComplexVec{W})
@inline Base.convert(::Type{ComplexVec{W}}, z::ComplexVec{W}) where {W} = z
@inline Base.convert(::Type{ComplexVec{W}}, z::Number) where {W} = ComplexVec{W}(z)
Base.promote_rule(::Type{ComplexVec{W}}, ::Type{<:Number}) where {W} = ComplexVec{W}

@inline lane(z::ComplexVec, k::Int) = @inbounds ComplexF64(z.r[k], z.i[k])
@inline Base.conj(z::ComplexVec{W}) where {W} = ComplexVec{W}(z.r, _vneg(z.i))
@inline Base.abs2(z::ComplexVec{W}) where {W} = _vfma(z.r, z.r, _vmul(z.i, z.i))
@inline Base.isfinite(z::ComplexVec{W}) where {W} =
    all(isfinite, z.r) && all(isfinite, z.i)

# Primitive W-wide Float64 tuple arithmetic (LLVM auto-vectorizes to NEON/AVX2 FMAs)
@inline _vadd(a::NTuple{W,Float64}, b::NTuple{W,Float64}) where {W} =
    ntuple(k -> @inbounds(a[k] + b[k]), Val(W))
@inline _vsub(a::NTuple{W,Float64}, b::NTuple{W,Float64}) where {W} =
    ntuple(k -> @inbounds(a[k] - b[k]), Val(W))
@inline _vneg(a::NTuple{W,Float64}) where {W} =
    ntuple(k -> @inbounds(-a[k]), Val(W))
@inline _vmul(a::NTuple{W,Float64}, b::NTuple{W,Float64}) where {W} =
    ntuple(k -> @inbounds(a[k] * b[k]), Val(W))
@inline _vdiv(a::NTuple{W,Float64}, b::NTuple{W,Float64}) where {W} =
    ntuple(k -> @inbounds(a[k] / b[k]), Val(W))
@inline _vfma(a::NTuple{W,Float64}, b::NTuple{W,Float64}, c::NTuple{W,Float64}) where {W} =
    ntuple(k -> @inbounds(muladd(a[k], b[k], c[k])), Val(W))
@inline _vfnma(a::NTuple{W,Float64}, b::NTuple{W,Float64}, c::NTuple{W,Float64}) where {W} =
    ntuple(k -> @inbounds(muladd(-a[k], b[k], c[k])), Val(W))
@inline _vscale(s::Float64, a::NTuple{W,Float64}) where {W} =
    ntuple(k -> @inbounds(s * a[k]), Val(W))

# Base arithmetic for generic Taylor / helper compatibility
@inline Base.:+(a::ComplexVec{W}, b::ComplexVec{W}) where {W} = op_add(a, b)
@inline Base.:+(a::ComplexVec{W}, s::Real) where {W} = op_add(a, ComplexVec{W}(s))
@inline Base.:+(s::Real, a::ComplexVec{W}) where {W} = op_add(ComplexVec{W}(s), a)
@inline Base.:-(a::ComplexVec{W}, b::ComplexVec{W}) where {W} = op_sub(a, b)
@inline Base.:-(a::ComplexVec{W}, s::Real) where {W} = op_sub(a, ComplexVec{W}(s))
@inline Base.:-(s::Real, a::ComplexVec{W}) where {W} = op_sub(ComplexVec{W}(s), a)
@inline Base.:-(a::ComplexVec{W}) where {W} = op_neg(a)
@inline Base.:*(a::ComplexVec{W}, b::ComplexVec{W}) where {W} = op_mul(a, b)
@inline Base.:*(s::Real, a::ComplexVec{W}) where {W} =
    ComplexVec{W}(_vscale(Float64(s), a.r), _vscale(Float64(s), a.i))
@inline Base.:*(a::ComplexVec{W}, s::Real) where {W} = s * a
@inline Base.:*(z::Complex, a::ComplexVec{W}) where {W} = op_mul(ComplexVec{W}(z), a)
@inline Base.:*(a::ComplexVec{W}, z::Complex) where {W} = op_mul(a, ComplexVec{W}(z))
@inline Base.:/(a::ComplexVec{W}, b::ComplexVec{W}) where {W} = op_div(a, b)
@inline Base.:/(a::ComplexVec{W}, s::Real) where {W} = (inv(Float64(s))) * a
@inline Base.inv(a::ComplexVec{W}) where {W} = op_inv(a)
@inline Base.muladd(a::ComplexVec{W}, b::ComplexVec{W}, c::ComplexVec{W}) where {W} =
    op_muladd(a, b, c)
@inline Base.:^(a::ComplexVec{W}, k::Integer) where {W} = op_pow_int(a, Int(k))

# ModelKit SLP operations
@inline op_identity(a::ComplexVec{W}) where {W} = a
@inline op_neg(a::ComplexVec{W}) where {W} = ComplexVec{W}(_vneg(a.r), _vneg(a.i))
@inline op_add(a::ComplexVec{W}, b::ComplexVec{W}) where {W} =
    ComplexVec{W}(_vadd(a.r, b.r), _vadd(a.i, b.i))
@inline op_sub(a::ComplexVec{W}, b::ComplexVec{W}) where {W} =
    ComplexVec{W}(_vsub(a.r, b.r), _vsub(a.i, b.i))
@inline op_mul(a::ComplexVec{W}, b::ComplexVec{W}) where {W} = ComplexVec{W}(
    _vfnma(a.i, b.i, _vmul(a.r, b.r)),
    _vfma(a.r, b.i, _vmul(a.i, b.r)),
)
@inline op_sqr(a::ComplexVec{W}) where {W} = ComplexVec{W}(
    _vfnma(a.i, a.i, _vmul(a.r, a.r)),
    _vmul(_vadd(a.r, a.r), a.i),
)
@inline op_cb(a::ComplexVec{W}) where {W} = op_mul(op_sqr(a), a)
@inline op_add3(a::ComplexVec{W}, b::ComplexVec{W}, c::ComplexVec{W}) where {W} =
    op_add(op_add(a, b), c)
@inline op_add4(a::ComplexVec{W}, b::ComplexVec{W}, c::ComplexVec{W}, d::ComplexVec{W}) where {W} =
    op_add(op_add(a, b), op_add(c, d))
@inline op_mul3(a::ComplexVec{W}, b::ComplexVec{W}, c::ComplexVec{W}) where {W} =
    op_mul(op_mul(a, b), c)
@inline op_mul4(a::ComplexVec{W}, b::ComplexVec{W}, c::ComplexVec{W}, d::ComplexVec{W}) where {W} =
    op_mul(op_mul(a, b), op_mul(c, d))
@inline op_muladd(a::ComplexVec{W}, b::ComplexVec{W}, c::ComplexVec{W}) where {W} = ComplexVec{W}(
    _vfnma(a.i, b.i, _vfma(a.r, b.r, c.r)),
    _vfma(a.r, b.i, _vfma(a.i, b.r, c.i)),
)
@inline op_mulsub(a::ComplexVec{W}, b::ComplexVec{W}, c::ComplexVec{W}) where {W} = ComplexVec{W}(
    _vfnma(a.i, b.i, _vfma(a.r, b.r, _vneg(c.r))),
    _vfma(a.r, b.i, _vfma(a.i, b.r, _vneg(c.i))),
)
@inline op_submul(a::ComplexVec{W}, b::ComplexVec{W}, c::ComplexVec{W}) where {W} = ComplexVec{W}(
    _vfma(a.i, b.i, _vfnma(a.r, b.r, c.r)),
    _vfnma(a.r, b.i, _vfnma(a.i, b.r, c.i)),
)
@inline op_mulmuladd(a::ComplexVec{W}, b::ComplexVec{W}, c::ComplexVec{W},
        d::ComplexVec{W}) where {W} = ComplexVec{W}(
    _vfnma(c.i, d.i, _vfma(c.r, d.r, _vfnma(a.i, b.i, _vmul(a.r, b.r)))),
    _vfma(c.r, d.i, _vfma(c.i, d.r, _vfma(a.r, b.i, _vmul(a.i, b.r)))),
)
@inline op_mulmulsub(a::ComplexVec{W}, b::ComplexVec{W}, c::ComplexVec{W},
        d::ComplexVec{W}) where {W} = ComplexVec{W}(
    _vfma(c.i, d.i, _vfnma(c.r, d.r, _vfnma(a.i, b.i, _vmul(a.r, b.r)))),
    _vfnma(c.r, d.i, _vfnma(c.i, d.r, _vfma(a.r, b.i, _vmul(a.i, b.r)))),
)

@inline _pack_cvec(z::NTuple{W,ComplexF64}) where {W} = ComplexVec{W}(
    ntuple(j -> @inbounds(real(z[j])), Val(W)),
    ntuple(j -> @inbounds(imag(z[j])), Val(W)),
)

@noinline _op_inv_slow(a::ComplexVec{W}) where {W} =
    _pack_cvec(ntuple(j -> inv(lane(a, j)), Val(W)))

@noinline function op_inv(a::ComplexVec{W}) where {W}
    d = _vfma(a.r, a.r, _vmul(a.i, a.i))
    if all(x -> 1e-290 < x < 1e290, d)
        return ComplexVec{W}(_vdiv(a.r, d), _vdiv(_vneg(a.i), d))
    end
    _op_inv_slow(a)
end
@noinline op_invsqr(a::ComplexVec{W}) where {W} = op_sqr(op_inv(a))
@noinline op_div(a::ComplexVec{W}, b::ComplexVec{W}) where {W} = op_mul(a, op_inv(b))
@inline op_div(a::Real, b::ComplexVec{W}) where {W} = op_mul(Float64(a), op_inv(b))
@inline op_div(a::ComplexVec{W}, b::Real) where {W} = op_mul(a, inv(Float64(b)))

@noinline _op_pow_int_slow(a::ComplexVec{W}, k::Int) where {W} =
    _pack_cvec(ntuple(j -> op_pow_int(lane(a, j), k), Val(W)))

@noinline function op_pow_int(a::ComplexVec{W}, k::Int) where {W}
    k == 0 && return one(ComplexVec{W})
    k == 1 && return a
    k == 2 && return op_sqr(a)
    k == 3 && return op_cb(a)
    k == 4 && return op_sqr(op_sqr(a))
    k == -1 && return op_inv(a)
    k == -2 && return op_invsqr(a)
    _op_pow_int_slow(a, k)
end

@noinline op_pow(a::ComplexVec{W}, b::ComplexVec{W}) where {W} =
    _pack_cvec(ntuple(j -> lane(a, j)^lane(b, j), Val(W)))
@inline op_pow(a::ComplexVec{W}, b::Number) where {W} = op_pow(a, ComplexVec{W}(b))

@noinline function op_sincos(a::ComplexVec{W}) where {W}
    sc = ntuple(j -> sincos(lane(a, j)), Val(W))
    (_pack_cvec(ntuple(j -> @inbounds(sc[j][1]), Val(W))),
     _pack_cvec(ntuple(j -> @inbounds(sc[j][2]), Val(W))))
end

for (fn, basefn) in (
    (:op_exp, :exp), (:op_log, :log), (:op_sin, :sin), (:op_cos, :cos),
    (:op_tan, :tan), (:op_sinh, :sinh), (:op_cosh, :cosh), (:op_tanh, :tanh),
    (:op_sqrt, :sqrt), (:op_acos, :acos), (:op_asin, :asin),
    (:op_atan, :atan), (:op_asinh, :asinh), (:op_acosh, :acosh),
    (:op_atanh, :atanh), (:op_cbrt, :op_cbrt), (:op_log1p, :log1p),
    (:op_expm1, :expm1),
)
    @eval @noinline $fn(a::ComplexVec{W}) where {W} =
        _pack_cvec(ntuple(j -> $basefn(lane(a, j)), Val(W)))
end
