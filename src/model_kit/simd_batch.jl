# Cross-path SIMD complex value type for W-wide batched Float64 evaluation and Taylor
# series. Stored as split real/imaginary NTuples (16 bytes per lane)
# so LLVM lowers elementwise muladd/add/mul to native NEON/AVX2 vector instructions with
# zero external dependencies and zero per-system LLVM compilation cost.

struct ComplexVec{W}
    r::NTuple{W,Float64}
    i::NTuple{W,Float64}
end

const ComplexVec2 = ComplexVec{2}
const ComplexVec4 = ComplexVec{4}
const ComplexVec8 = ComplexVec{8}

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
@inline Base.abs2(z::ComplexVec{W}) where {W} = _vadd(_vmul(z.r, z.r), _vmul(z.i, z.i))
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
    ntuple(k -> @inbounds(fma(a[k], b[k], c[k])), Val(W))
# Scalar fma must round only once. LLVM can leave a tuple of fma calls
# scalar on AArch64 even when the same loop with muladd is vectorized.
# Specify the vector intrinsic for the native batch widths.
@static if !WASM_BUILD
    for W in (2, 4, 8)
        V = NTuple{W,VecElement{Float64}}
        T = NTuple{W,Float64}
        @eval @inline function _vfma(a::$T, b::$T, c::$T)
            v = ccall($("llvm.fma.v$(W)f64"), llvmcall, $V, ($V, $V, $V),
                reinterpret($V, a), reinterpret($V, b), reinterpret($V, c))
            reinterpret($T, v)
        end
    end
end

@inline _vfnma(a::NTuple{W,Float64}, b::NTuple{W,Float64}, c::NTuple{W,Float64}) where {W} =
    ntuple(k -> @inbounds(muladd(-a[k], b[k], c[k])), Val(W))
@inline _vscale(s::Float64, a::NTuple{W,Float64}) where {W} =
    ntuple(k -> @inbounds(s * a[k]), Val(W))
@inline _vfma_s(s::Float64, b::NTuple{W,Float64}, c::NTuple{W,Float64}) where {W} =
    ntuple(k -> @inbounds(muladd(s, b[k], c[k])), Val(W))
@inline _vfnma_s(s::Float64, b::NTuple{W,Float64}, c::NTuple{W,Float64}) where {W} =
    ntuple(k -> @inbounds(muladd(-s, b[k], c[k])), Val(W))
@inline _vadd_s(s::Float64, b::NTuple{W,Float64}) where {W} =
    ntuple(k -> @inbounds(s + b[k]), Val(W))
@inline _vsub_s(a::NTuple{W,Float64}, s::Float64) where {W} =
    ntuple(k -> @inbounds(a[k] - s), Val(W))

# Base arithmetic for generic Taylor / helper compatibility
@inline Base.:+(a::ComplexVec{W}, b::ComplexVec{W}) where {W} = op_add(a, b)
@inline Base.:+(a::ComplexVec{W}, s::Real) where {W} = op_add(a, ComplexVec{W}(s))
@inline Base.:+(s::Real, a::ComplexVec{W}) where {W} = op_add(ComplexVec{W}(s), a)
@inline Base.:-(a::ComplexVec{W}, b::ComplexVec{W}) where {W} = op_sub(a, b)
@inline Base.:-(a::ComplexVec{W}, s::Real) where {W} = op_sub(a, ComplexVec{W}(s))
@inline Base.:-(s::Real, a::ComplexVec{W}) where {W} = op_sub(ComplexVec{W}(s), a)
@inline Base.:-(a::ComplexVec{W}) where {W} = op_neg(a)
# Match Base's scalar multiplication in linear algebra and integer powers.
# The polynomial evaluator uses its own explicit FMA sequence below.
@inline Base.:*(a::ComplexVec{W}, b::ComplexVec{W}) where {W} = ComplexVec{W}(
    _vsub(_vmul(a.r, b.r), _vmul(a.i, b.i)),
    _vadd(_vmul(a.r, b.i), _vmul(a.i, b.r)),
)
@inline Base.:*(s::Real, a::ComplexVec{W}) where {W} =
    ComplexVec{W}(_vscale(Float64(s), a.r), _vscale(Float64(s), a.i))
@inline Base.:*(a::ComplexVec{W}, s::Real) where {W} = s * a
@inline Base.:*(z::Complex, a::ComplexVec{W}) where {W} = ComplexVec{W}(z) * a
@inline Base.:*(a::ComplexVec{W}, z::Complex) where {W} = a * ComplexVec{W}(z)
@inline Base.:/(a::ComplexVec{W}, b::ComplexVec{W}) where {W} = op_div(a, b)
@inline Base.:/(a::ComplexVec{W}, s::Real) where {W} = ComplexVec{W}(
    ntuple(k -> @inbounds(a.r[k] / s), Val(W)),
    ntuple(k -> @inbounds(a.i[k] / s), Val(W)),
)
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
# Keep the first real product and the first imaginary product in the
# same positions at each width. Do not contract a difference of two
# products across the subtraction (a*b - a*b must be exactly zero).
@inline op_mul(a::ComplexF64, b::ComplexF64) = ComplexF64(
    fma(-imag(a), imag(b), real(a) * real(b)),
    fma(real(a), imag(b), imag(a) * real(b)),
)
@inline op_mul(a::ComplexVec{W}, b::ComplexVec{W}) where {W} = ComplexVec{W}(
    _vfma(_vneg(a.i), b.i, _vmul(a.r, b.r)),
    _vfma(a.r, b.i, _vmul(a.i, b.r)),
)
@inline op_mul3(a::T, b::T, c::T) where {T<:Union{ComplexF64,ComplexVec}} =
    op_mul(op_mul(a, b), c)
@inline op_mul4(a::T, b::T, c::T, d::T) where {T<:Union{ComplexF64,ComplexVec}} =
    op_mul(op_mul3(a, b, c), d)
@inline op_cb(a::ComplexF64) = op_mul(op_sqr(a), a)
@inline op_sqr(a::ComplexVec{W}) where {W} = ComplexVec{W}(
    _vmul(_vadd(a.r, a.i), _vsub(a.r, a.i)),
    _vmul(_vadd(a.r, a.r), a.i),
)
@inline op_cb(a::ComplexVec) = op_mul(op_sqr(a), a)
@inline op_mul(a::ComplexF64, b::ComplexVec{W}) where {W} = op_mul(ComplexVec{W}(a), b)
@inline function op_add(a::ComplexVec{W}, b::ComplexF64) where {W}
    br, bi = reim(b)
    ComplexVec{W}(_vadd_s(br, a.r), _vadd_s(bi, a.i))
end
@inline function op_sub(a::ComplexVec{W}, b::ComplexF64) where {W}
    br, bi = reim(b)
    ComplexVec{W}(_vsub_s(a.r, br), _vsub_s(a.i, bi))
end

# Use the same two fused operations in each real component at every width.
# Keep the separate product and difference in a*b - c*d so identical
# products still cancel exactly.
@inline _product_add(a::Float64, b::Float64, c::Float64) = fma(a, b, c)
@inline _product_add(a::NTuple, b::NTuple, c::NTuple) = _vfma(a, b, c)
@inline _minus_component(x::Float64) = -x
@inline _minus_component(x::NTuple) = _vneg(x)
@inline function _cmadd(ar, ai, br, bi, cr, ci)
    (_product_add(_minus_component(ai), bi, _product_add(ar, br, cr)),
     _product_add(ar, bi, _product_add(ai, br, ci)))
end
@inline op_muladd(a::ComplexF64, b::ComplexF64, c::ComplexF64) =
    ComplexF64(_cmadd(reim(a)..., reim(b)..., reim(c)...)...)
@inline op_muladd(a::V, b::V, c::V) where {V<:ComplexVec} =
    V(_cmadd(a.r, a.i, b.r, b.i, c.r, c.i)...)
@inline op_muladd(a::ComplexF64, b::V, c::V) where {V<:ComplexVec} = op_muladd(V(a), b, c)
@inline op_mulsub(a::T, b::T, c::T) where {T<:Union{ComplexF64,ComplexVec}} = op_muladd(a, b, -c)
@inline op_submul(a::T, b::T, c::T) where {T<:Union{ComplexF64,ComplexVec}} = op_muladd(-a, b, c)
@inline op_submul(a::ComplexF64, b::V, c::V) where {V<:ComplexVec} = op_submul(V(a), b, c)
@inline op_mulmuladd(a::T, b::T, c::T, d::T) where {T<:Union{ComplexF64,ComplexVec}} =
    op_muladd(c, d, op_mul(a, b))

@inline _pack_cvec(z::NTuple{W,ComplexF64}) where {W} = ComplexVec{W}(
    ntuple(j -> @inbounds(real(z[j])), Val(W)),
    ntuple(j -> @inbounds(imag(z[j])), Val(W)),
)

@inline function _op_inv_inline(a::ComplexVec{W}) where {W}
    d = _vfma(a.r, a.r, _vmul(a.i, a.i))
    if all(_in_fast_inv_window, d)
        return ComplexVec{W}(_vdiv(a.r, d), _vdiv(_vneg(a.i), d))
    end
    _pack_cvec(ntuple(j -> op_inv(lane(a, j)), Val(W)))
end
@noinline op_inv(a::ComplexVec) = _op_inv_inline(a)
@noinline op_invsqr(a::ComplexVec) = op_sqr(_op_inv_inline(a))
@noinline function op_div(a::ComplexVec{W}, b::ComplexVec{W}) where {W}
    d = _vfma(b.r, b.r, _vmul(b.i, b.i))
    all(_in_fast_inv_window, d) || return _op_div_mixed(a, b)
    # Match the scalar reciprocal and both fused products in operations.jl.
    inv_d = ntuple(j -> @inbounds(inv(d[j])), Val(W))
    ir, ii = _vmul(b.r, inv_d), _vmul(_vneg(b.i), inv_d)
    ComplexVec{W}(
        _vfma(a.r, ir, _vmul(_vneg(a.i), ii)),
        _vfma(a.r, ii, _vmul(a.i, ir)),
    )
end
@noinline _op_div_mixed(a::ComplexVec{W}, b::ComplexVec{W}) where {W} =
    _pack_cvec(ntuple(j -> op_div(lane(a, j), lane(b, j)), Val(W)))
@inline op_div(a::Real, b::ComplexVec{W}) where {W} = op_div(ComplexVec{W}(a), b)
@inline op_div(a::ComplexVec, b::Real) = a / b

@inline _mont_ok(d::Float64) = 1e-60 < d < 1e60
@inline _mont_ok(d::NTuple{W,Float64}) where {W} = all(x -> 1e-60 < x < 1e60, d)

# 4-way real Montgomery batch inversion: 1 hardware division per 4 complex inversions
# (4x fewer fdivs on Apple M4 / AVX2) with strict overflow/underflow window guard.
@inline function _op_inv4(a1::ComplexF64, a2::ComplexF64, a3::ComplexF64, a4::ComplexF64)
    r1, i1 = reim(a1); d1 = fma(r1, r1, i1 * i1)
    r2, i2 = reim(a2); d2 = fma(r2, r2, i2 * i2)
    r3, i3 = reim(a3); d3 = fma(r3, r3, i3 * i3)
    r4, i4 = reim(a4); d4 = fma(r4, r4, i4 * i4)
    if _mont_ok(d1) & _mont_ok(d2) & _mont_ok(d3) & _mont_ok(d4)
        p12 = d1 * d2; p34 = d3 * d4
        inv_all = 1.0 / (p12 * p34)
        inv12 = inv_all * p34; inv34 = inv_all * p12
        id1 = inv12 * d2; id2 = inv12 * d1
        id3 = inv34 * d4; id4 = inv34 * d3
        return (ComplexF64(r1 * id1, -i1 * id1),
                ComplexF64(r2 * id2, -i2 * id2),
                ComplexF64(r3 * id3, -i3 * id3),
                ComplexF64(r4 * id4, -i4 * id4))
    end
    (op_inv(a1), op_inv(a2), op_inv(a3), op_inv(a4))
end

@inline function _op_inv4(a1::ComplexVec{W}, a2::ComplexVec{W},
                          a3::ComplexVec{W}, a4::ComplexVec{W}) where {W}
    d1 = _vfma(a1.r, a1.r, _vmul(a1.i, a1.i))
    d2 = _vfma(a2.r, a2.r, _vmul(a2.i, a2.i))
    d3 = _vfma(a3.r, a3.r, _vmul(a3.i, a3.i))
    d4 = _vfma(a4.r, a4.r, _vmul(a4.i, a4.i))
    if _mont_ok(d1) && _mont_ok(d2) && _mont_ok(d3) && _mont_ok(d4)
        p12 = _vmul(d1, d2); p34 = _vmul(d3, d4)
        p1234 = _vmul(p12, p34)
        inv_all = ntuple(k -> @inbounds(1.0 / p1234[k]), Val(W))
        inv12 = _vmul(inv_all, p34); inv34 = _vmul(inv_all, p12)
        id1 = _vmul(inv12, d2); id2 = _vmul(inv12, d1)
        id3 = _vmul(inv34, d4); id4 = _vmul(inv34, d3)
        return (ComplexVec{W}(_vmul(a1.r, id1), _vmul(_vneg(a1.i), id1)),
                ComplexVec{W}(_vmul(a2.r, id2), _vmul(_vneg(a2.i), id2)),
                ComplexVec{W}(_vmul(a3.r, id3), _vmul(_vneg(a3.i), id3)),
                ComplexVec{W}(_vmul(a4.r, id4), _vmul(_vneg(a4.i), id4)))
    end
    # An extreme value in one lane must not change another lane.
    lanes = ntuple(j -> _op_inv4(lane(a1, j), lane(a2, j), lane(a3, j), lane(a4, j)), Val(W))
    ntuple(i -> _pack_cvec(ntuple(j -> lanes[j][i], Val(W))), Val(4))
end

# Base.power_by_squaring works on the whole vector and copies it for p == 1.
@inline Base.copy(a::ComplexVec) = a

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
