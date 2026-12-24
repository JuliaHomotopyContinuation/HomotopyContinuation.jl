# Complex double-double and quad-double kernels composed from the fused operations of
# `complex_dd.jl` and `complex_qd.jl` in the same way for both types.

const ComplexExtended = Union{ComplexDF64, ComplexQD}

@inline op_sub(x::T, y::T) where {T <: ComplexExtended} = op_add(x, -y)
@inline op_mulsub(x::T, y::T, z::T) where {T <: ComplexExtended} = op_muladd(x, y, -z)
@inline op_submul(x::T, y::T, z::T) where {T <: ComplexExtended} = op_muladd(-x, y, z)
@inline op_mulmulsub(x::T, y::T, z::T, w::T) where {T <: ComplexExtended} =
    op_mulmuladd(x, y, -z, w)

@noinline op_cb(z::ComplexExtended) = op_mul(op_sqr(z), z)
@noinline op_mul3(x::T, y::T, z::T) where {T <: ComplexExtended} = op_mul(op_mul(x, y), z)
@noinline op_mul4(a::T, b::T, c::T, d::T) where {T <: ComplexExtended} =
    op_mul(op_mul(a, b), op_mul(c, d))

function _power_by_squaring(x::ComplexExtended, p::Integer)
    p == 1 && return x
    p == 0 && return one(x)
    p == 2 && return op_sqr(x)
    t = trailing_zeros(p) + 1
    p >>= t
    while (t -= 1) > 0
        x = op_sqr(x)
    end
    y = x
    while p > 0
        t = trailing_zeros(p) + 1
        p >>= t
        while (t -= 1) >= 0
            x = op_sqr(x)
        end
        y = op_mul(y, x)
    end
    return y
end
@noinline function op_pow_int(x::ComplexExtended, p::Integer)
    p == 0 && return one(x)
    return p > 0 ? _power_by_squaring(x, p) : _power_by_squaring(op_inv(x), -Int64(p))
end
