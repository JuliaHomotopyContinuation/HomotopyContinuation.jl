# Cross-path SIMD complex value type for W-wide batched Float64 evaluation and Taylor
# series. Stored as split real/imaginary NTuples (16 bytes per lane)
# so LLVM lowers elementwise muladd/add/mul to native NEON/AVX2 vector instructions with
# zero external dependencies and zero per-system LLVM compilation cost.

struct ComplexVec{W}
    r::NTuple{W, Float64}
    i::NTuple{W, Float64}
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
@inline Base.abs2(z::ComplexVec{W}) where {W} = _vfma(z.r, z.r, _vmul(z.i, z.i))
@inline Base.isfinite(z::ComplexVec{W}) where {W} =
    all(isfinite, z.r) && all(isfinite, z.i)

# Primitive W-wide Float64 tuple arithmetic. Explicit `<W x double>` LLVM vector ops
# for W in (2, 4, 8) guarantee native NEON/AVX2/AVX-512 SIMD lowering in both JIT and
# AOT pkgimages without relying on LLVM's SLP vectorizer across multi-loop kernels.
@inline _vadd(a::NTuple{W, Float64}, b::NTuple{W, Float64}) where {W} =
    ntuple(k -> @inbounds(a[k] + b[k]), Val(W))
@inline _vsub(a::NTuple{W, Float64}, b::NTuple{W, Float64}) where {W} =
    ntuple(k -> @inbounds(a[k] - b[k]), Val(W))
@inline _vneg(a::NTuple{W, Float64}) where {W} =
    ntuple(k -> @inbounds(-a[k]), Val(W))
@inline _vmul(a::NTuple{W, Float64}, b::NTuple{W, Float64}) where {W} =
    ntuple(k -> @inbounds(a[k] * b[k]), Val(W))
@inline _vdiv(a::NTuple{W, Float64}, b::NTuple{W, Float64}) where {W} =
    ntuple(k -> @inbounds(a[k] / b[k]), Val(W))
@inline _vfma(a::NTuple{W, Float64}, b::NTuple{W, Float64}, c::NTuple{W, Float64}) where {W} =
    ntuple(k -> @inbounds(muladd(a[k], b[k], c[k])), Val(W))
@inline _vfnma(a::NTuple{W, Float64}, b::NTuple{W, Float64}, c::NTuple{W, Float64}) where {W} =
    ntuple(k -> @inbounds(muladd(-a[k], b[k], c[k])), Val(W))
@inline _vscale(s::Float64, a::NTuple{W, Float64}) where {W} =
    ntuple(k -> @inbounds(s * a[k]), Val(W))
@inline _vfma_s(s::Float64, b::NTuple{W, Float64}, c::NTuple{W, Float64}) where {W} =
    ntuple(k -> @inbounds(muladd(s, b[k], c[k])), Val(W))
@inline _vfnma_s(s::Float64, b::NTuple{W, Float64}, c::NTuple{W, Float64}) where {W} =
    ntuple(k -> @inbounds(muladd(-s, b[k], c[k])), Val(W))
@inline _vadd_s(s::Float64, b::NTuple{W, Float64}) where {W} =
    ntuple(k -> @inbounds(s + b[k]), Val(W))
@inline _vsub_s(a::NTuple{W, Float64}, s::Float64) where {W} =
    ntuple(k -> @inbounds(a[k] - s), Val(W))
@inline _vabs(a::NTuple{W, Float64}) where {W} =
    ntuple(k -> @inbounds(abs(a[k])), Val(W))
@inline _vsqrt(a::NTuple{W, Float64}) where {W} =
    ntuple(k -> @inbounds(sqrt(a[k])), Val(W))
@inline _vsplat(s::Float64, ::Val{W}) where {W} =
    ntuple(_ -> s, Val(W))

@inline _to_vec(t::NTuple{W, Float64}) where {W} =
    ntuple(k -> @inbounds(VecElement(t[k])), Val(W))
@inline _from_vec(v::NTuple{W, VecElement{Float64}}) where {W} =
    ntuple(k -> @inbounds(v[k].value), Val(W))
@inline _splat_vec(s::Float64, ::Val{W}) where {W} =
    ntuple(_ -> VecElement(s), Val(W))

for W in (2, 4, 8)
    VT = NTuple{W, VecElement{Float64}}
    TT = NTuple{W, Float64}
    vty = "<$W x double>"
    add_ir = "define $vty @entry($vty %a, $vty %b) #0 { %r = fadd $vty %a, %b\n ret $vty %r }\nattributes #0 = { alwaysinline }"
    sub_ir = "define $vty @entry($vty %a, $vty %b) #0 { %r = fsub $vty %a, %b\n ret $vty %r }\nattributes #0 = { alwaysinline }"
    mul_ir = "define $vty @entry($vty %a, $vty %b) #0 { %r = fmul $vty %a, %b\n ret $vty %r }\nattributes #0 = { alwaysinline }"
    div_ir = "define $vty @entry($vty %a, $vty %b) #0 { %r = fdiv $vty %a, %b\n ret $vty %r }\nattributes #0 = { alwaysinline }"
    neg_ir = "define $vty @entry($vty %a) #0 { %r = fneg $vty %a\n ret $vty %r }\nattributes #0 = { alwaysinline }"
    fma_ir = """
    declare $vty @llvm.fmuladd.v$(W)f64($vty, $vty, $vty)
    define $vty @entry($vty %a, $vty %b, $vty %c) #0 {
      %r = call $vty @llvm.fmuladd.v$(W)f64($vty %a, $vty %b, $vty %c)
      ret $vty %r
    }
    attributes #0 = { alwaysinline }
    """
    fnma_ir = """
    declare $vty @llvm.fmuladd.v$(W)f64($vty, $vty, $vty)
    define $vty @entry($vty %a, $vty %b, $vty %c) #0 {
      %na = fneg $vty %a
      %r = call $vty @llvm.fmuladd.v$(W)f64($vty %na, $vty %b, $vty %c)
      ret $vty %r
    }
    attributes #0 = { alwaysinline }
    """
    abs_ir = """
    declare $vty @llvm.fabs.v$(W)f64($vty)
    define $vty @entry($vty %a) #0 {
      %r = call $vty @llvm.fabs.v$(W)f64($vty %a)
      ret $vty %r
    }
    attributes #0 = { alwaysinline }
    """
    sqrt_ir = """
    declare $vty @llvm.sqrt.v$(W)f64($vty)
    define $vty @entry($vty %a) #0 {
      %r = call $vty @llvm.sqrt.v$(W)f64($vty %a)
      ret $vty %r
    }
    attributes #0 = { alwaysinline }
    """
    abs_up_ir = """
    declare $vty @llvm.fabs.v$(W)f64($vty)
    declare $vty @llvm.fmuladd.v$(W)f64($vty, $vty, $vty)
    declare $vty @llvm.sqrt.v$(W)f64($vty)
    define $vty @entry($vty %mr, $vty %mi) #0 {
      %ar = call $vty @llvm.fabs.v$(W)f64($vty %mr)
      %ai = call $vty @llvm.fabs.v$(W)f64($vty %mi)
      %ii = fmul $vty %ai, %ai
      %s = call $vty @llvm.fmuladd.v$(W)f64($vty %ar, $vty %ar, $vty %ii)
      %lo = fcmp ogt $vty %s, <$(join(["double 0x01D0000000000000" for _ in 1:W], ", "))>
      %hi = fcmp ogt $vty <$(join(["double 0x7E10000000000000" for _ in 1:W], ", "))>, %s
      %ok = and <$W x i1> %lo, %hi
      %sq = call $vty @llvm.sqrt.v$(W)f64($vty %s)
      %l1 = fadd $vty %ar, %ai
      %mag = select <$W x i1> %ok, $vty %sq, $vty %l1
      %res = fmul $vty %mag, <$(join(["double 0x3FF0000000000004" for _ in 1:W], ", "))>
      ret $vty %res
    }
    attributes #0 = { alwaysinline }
    """
    @eval begin
        @inline _vadd(a::$TT, b::$TT) = _from_vec(Base.llvmcall(($add_ir, "entry"), $VT, Tuple{$VT, $VT}, _to_vec(a), _to_vec(b)))
        @inline _vsub(a::$TT, b::$TT) = _from_vec(Base.llvmcall(($sub_ir, "entry"), $VT, Tuple{$VT, $VT}, _to_vec(a), _to_vec(b)))
        @inline _vmul(a::$TT, b::$TT) = _from_vec(Base.llvmcall(($mul_ir, "entry"), $VT, Tuple{$VT, $VT}, _to_vec(a), _to_vec(b)))
        @inline _vdiv(a::$TT, b::$TT) = _from_vec(Base.llvmcall(($div_ir, "entry"), $VT, Tuple{$VT, $VT}, _to_vec(a), _to_vec(b)))
        @inline _vneg(a::$TT) = _from_vec(Base.llvmcall(($neg_ir, "entry"), $VT, Tuple{$VT}, _to_vec(a)))
        @inline _vabs(a::$TT) = _from_vec(Base.llvmcall(($abs_ir, "entry"), $VT, Tuple{$VT}, _to_vec(a)))
        @inline _vsqrt(a::$TT) = _from_vec(Base.llvmcall(($sqrt_ir, "entry"), $VT, Tuple{$VT}, _to_vec(a)))
        @inline _vabs_up_simd(mr::$TT, mi::$TT) = _from_vec(Base.llvmcall(($abs_up_ir, "entry"), $VT, Tuple{$VT, $VT}, _to_vec(mr), _to_vec(mi)))
        @inline _vfma(a::$TT, b::$TT, c::$TT) = _from_vec(Base.llvmcall(($fma_ir, "entry"), $VT, Tuple{$VT, $VT, $VT}, _to_vec(a), _to_vec(b), _to_vec(c)))
        @inline _vfnma(a::$TT, b::$TT, c::$TT) = _from_vec(Base.llvmcall(($fnma_ir, "entry"), $VT, Tuple{$VT, $VT, $VT}, _to_vec(a), _to_vec(b), _to_vec(c)))
        @inline _vscale(s::Float64, a::$TT) = _from_vec(Base.llvmcall(($mul_ir, "entry"), $VT, Tuple{$VT, $VT}, _splat_vec(s, Val($W)), _to_vec(a)))
        @inline _vfma_s(s::Float64, b::$TT, c::$TT) = _from_vec(Base.llvmcall(($fma_ir, "entry"), $VT, Tuple{$VT, $VT, $VT}, _splat_vec(s, Val($W)), _to_vec(b), _to_vec(c)))
        @inline _vfnma_s(s::Float64, b::$TT, c::$TT) = _from_vec(Base.llvmcall(($fnma_ir, "entry"), $VT, Tuple{$VT, $VT, $VT}, _splat_vec(s, Val($W)), _to_vec(b), _to_vec(c)))
        @inline _vadd_s(s::Float64, b::$TT) = _from_vec(Base.llvmcall(($add_ir, "entry"), $VT, Tuple{$VT, $VT}, _splat_vec(s, Val($W)), _to_vec(b)))
        @inline _vsub_s(a::$TT, s::Float64) = _from_vec(Base.llvmcall(($sub_ir, "entry"), $VT, Tuple{$VT, $VT}, _to_vec(a), _splat_vec(s, Val($W))))
    end
end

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
@inline function op_mul(a::ComplexF64, b::ComplexVec{W}) where {W}
    ar, ai = reim(a)
    return ComplexVec{W}(
        _vfnma_s(ai, b.i, _vscale(ar, b.r)),
        _vfma_s(ar, b.i, _vscale(ai, b.r)),
    )
end
@inline function op_muladd(a::ComplexF64, b::ComplexVec{W}, c::ComplexVec{W}) where {W}
    ar, ai = reim(a)
    return ComplexVec{W}(
        _vfnma_s(ai, b.i, _vfma_s(ar, b.r, c.r)),
        _vfma_s(ar, b.i, _vfma_s(ai, b.r, c.i)),
    )
end
@inline function op_submul(a::ComplexF64, b::ComplexVec{W}, c::ComplexVec{W}) where {W}
    ar, ai = reim(a)
    return ComplexVec{W}(
        _vfma_s(ai, b.i, _vfnma_s(ar, b.r, c.r)),
        _vfnma_s(ar, b.i, _vfnma_s(ai, b.r, c.i)),
    )
end
@inline function op_add(a::ComplexVec{W}, b::ComplexF64) where {W}
    br, bi = reim(b)
    return ComplexVec{W}(_vadd_s(br, a.r), _vadd_s(bi, a.i))
end
@inline function op_sub(a::ComplexVec{W}, b::ComplexF64) where {W}
    br, bi = reim(b)
    return ComplexVec{W}(_vsub_s(a.r, br), _vsub_s(a.i, bi))
end
@inline op_mulmuladd(
    a::ComplexVec{W}, b::ComplexVec{W}, c::ComplexVec{W},
    d::ComplexVec{W}
) where {W} = ComplexVec{W}(
    _vfnma(c.i, d.i, _vfma(c.r, d.r, _vfnma(a.i, b.i, _vmul(a.r, b.r)))),
    _vfma(c.r, d.i, _vfma(c.i, d.r, _vfma(a.r, b.i, _vmul(a.i, b.r)))),
)
@inline op_mulmulsub(
    a::ComplexVec{W}, b::ComplexVec{W}, c::ComplexVec{W},
    d::ComplexVec{W}
) where {W} = ComplexVec{W}(
    _vfma(c.i, d.i, _vfnma(c.r, d.r, _vfnma(a.i, b.i, _vmul(a.r, b.r)))),
    _vfnma(c.r, d.i, _vfnma(c.i, d.r, _vfma(a.r, b.i, _vmul(a.i, b.r)))),
)

@inline _pack_cvec(z::NTuple{W, ComplexF64}) where {W} = ComplexVec{W}(
    ntuple(j -> @inbounds(real(z[j])), Val(W)),
    ntuple(j -> @inbounds(imag(z[j])), Val(W)),
)

@noinline _op_inv_slow(a::ComplexVec{W}) where {W} =
    _pack_cvec(ntuple(j -> inv(lane(a, j)), Val(W)))

@inline function _op_inv_inline(a::ComplexVec{W}) where {W}
    d = _vfma(a.r, a.r, _vmul(a.i, a.i))
    if all(x -> 1.0e-290 < x < 1.0e290, d)
        inv_d = ntuple(k -> @inbounds(1.0 / d[k]), Val(W))
        return ComplexVec{W}(_vmul(a.r, inv_d), _vmul(_vneg(a.i), inv_d))
    end
    return _op_inv_slow(a)
end
@noinline op_inv(a::ComplexVec{W}) where {W} = _op_inv_inline(a)
@noinline op_invsqr(a::ComplexVec{W}) where {W} = op_sqr(_op_inv_inline(a))
@noinline op_div(a::ComplexVec{W}, b::ComplexVec{W}) where {W} = op_mul(a, _op_inv_inline(b))
@inline op_div(a::Real, b::ComplexVec{W}) where {W} = op_mul(Float64(a), _op_inv_inline(b))
@inline op_div(a::ComplexVec{W}, b::Real) where {W} = op_mul(a, inv(Float64(b)))

@inline _mont_ok(d::Float64) = 1.0e-60 < d < 1.0e60
@inline _mont_ok(d::NTuple{W, Float64}) where {W} = all(x -> 1.0e-60 < x < 1.0e60, d)

# 4-way real Montgomery batch inversion: 1 hardware division per 4 complex inversions
# (4x fewer fdivs on Apple M4 / AVX2) with strict overflow/underflow window guard.
@inline function _op_inv4(a1::ComplexF64, a2::ComplexF64, a3::ComplexF64, a4::ComplexF64)
    r1, i1 = reim(a1); d1 = muladd(r1, r1, i1 * i1)
    r2, i2 = reim(a2); d2 = muladd(r2, r2, i2 * i2)
    r3, i3 = reim(a3); d3 = muladd(r3, r3, i3 * i3)
    r4, i4 = reim(a4); d4 = muladd(r4, r4, i4 * i4)
    if _mont_ok(d1) & _mont_ok(d2) & _mont_ok(d3) & _mont_ok(d4)
        p12 = d1 * d2; p34 = d3 * d4
        inv_all = 1.0 / (p12 * p34)
        inv12 = inv_all * p34; inv34 = inv_all * p12
        id1 = inv12 * d2; id2 = inv12 * d1
        id3 = inv34 * d4; id4 = inv34 * d3
        return (
            ComplexF64(r1 * id1, -i1 * id1),
            ComplexF64(r2 * id2, -i2 * id2),
            ComplexF64(r3 * id3, -i3 * id3),
            ComplexF64(r4 * id4, -i4 * id4),
        )
    end
    return (op_inv(a1), op_inv(a2), op_inv(a3), op_inv(a4))
end

@inline function _op_inv4(
        a1::ComplexVec{W}, a2::ComplexVec{W},
        a3::ComplexVec{W}, a4::ComplexVec{W}
    ) where {W}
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
        return (
            ComplexVec{W}(_vmul(a1.r, id1), _vmul(_vneg(a1.i), id1)),
            ComplexVec{W}(_vmul(a2.r, id2), _vmul(_vneg(a2.i), id2)),
            ComplexVec{W}(_vmul(a3.r, id3), _vmul(_vneg(a3.i), id3)),
            ComplexVec{W}(_vmul(a4.r, id4), _vmul(_vneg(a4.i), id4)),
        )
    end
    return (_op_inv_inline(a1), _op_inv_inline(a2), _op_inv_inline(a3), _op_inv_inline(a4))
end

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
    return _op_pow_int_slow(a, k)
end

@noinline op_pow(a::ComplexVec{W}, b::ComplexVec{W}) where {W} =
    _pack_cvec(ntuple(j -> lane(a, j)^lane(b, j), Val(W)))
@inline op_pow(a::ComplexVec{W}, b::Number) where {W} = op_pow(a, ComplexVec{W}(b))

@noinline function op_sincos(a::ComplexVec{W}) where {W}
    sc = ntuple(j -> sincos(lane(a, j)), Val(W))
    return (
        _pack_cvec(ntuple(j -> @inbounds(sc[j][1]), Val(W))),
        _pack_cvec(ntuple(j -> @inbounds(sc[j][2]), Val(W))),
    )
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
