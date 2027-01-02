"""
    TruncatedTaylorSeries(coefficients)

A data structure representing a truncated Taylor series with the given coefficients.
The coefficient of order `k` of `s` is `s[k]`. In particular, the constant term is `s[0]`.
"""
struct TruncatedTaylorSeries{N, T}
    val::NTuple{N, T}
end
TruncatedTaylorSeries(v::AbstractVector) = TruncatedTaylorSeries(tuple(v...))
TruncatedTaylorSeries(v::Number) = TruncatedTaylorSeries((v,))
TruncatedTaylorSeries(v::Tuple) = TruncatedTaylorSeries(promote(v...))

Base.show(io::IO, x::TruncatedTaylorSeries) = show(io, x.val)
Base.eltype(::TruncatedTaylorSeries{N, T}) where {N, T} = T
Base.length(x::TruncatedTaylorSeries) = length(x.val)
Base.iterate(x::TruncatedTaylorSeries) = iterate(x.val)
Base.iterate(x::TruncatedTaylorSeries, s) = iterate(x.val, s)
Base.getindex(x::TruncatedTaylorSeries, k) = getindex(x.val, k + 1)
Base.zero(::TruncatedTaylorSeries{N, T}) where {N, T} =
    TruncatedTaylorSeries(ntuple(_ -> zero(T), Val(N)))
Base.zero(::Type{TruncatedTaylorSeries{N, T}}) where {N, T} =
    TruncatedTaylorSeries(ntuple(_ -> zero(T), Val(N)))
Base.:(==)(tx::TruncatedTaylorSeries, ty::TruncatedTaylorSeries) = tx.val == ty.val

function Base.convert(
        ::Type{TruncatedTaylorSeries{N, T}},
        x::TruncatedTaylorSeries{K1},
    ) where {N, T, K1}
    return TruncatedTaylorSeries(ntuple(i -> i <= K1 ? convert(T, @inbounds(x.val[i])) : zero(T), Val(N)))
end
function Base.convert(::Type{TruncatedTaylorSeries{N, T}}, x::Number) where {N, T}
    return TruncatedTaylorSeries(ntuple(i -> i == 1 ? convert(T, x) : zero(T), Val(N)))
end
Base.convert(::Type{TruncatedTaylorSeries{N, T}}, x::Tuple) where {N, T} =
    convert(TruncatedTaylorSeries{N, T}, TruncatedTaylorSeries(x))

expression(x, ε = Variable(:ε)) = x
function expression(x::TruncatedTaylorSeries, ε = Variable(:ε))
    ex = zero(Expression)
    for (k, xk) in enumerate(x)
        ex += xk * ε^(k - 1)
    end
    return ex
end

"""
    TaylorVector{N,T}

A data structure representing a vector of Taylor series with `N` terms.
Each element is a `TruncatedTaylorSeries{N,T}`.
"""
struct TaylorVector{N, T} <: AbstractVector{TruncatedTaylorSeries{N, T}}
    data::Matrix{T}
end
TaylorVector{N}(data::Matrix{T}) where {N, T} = TaylorVector{N, T}(data)
TaylorVector{N}(TV::TaylorVector{M, T}) where {N, M, T} = TaylorVector{N, T}(TV.data)
TaylorVector{N}(T, n::Integer) where {N} = TaylorVector{N}(zeros(T, N, n))
TaylorVector{N, T}(::UndefInitializer, dims::Tuple{Int}) where {N, T} =
    TaylorVector{N, T}(similar(Matrix{T}, N, dims[1]))

function Base.show(io::IO, ::MIME"text/plain", X::TaylorVector)
    summary(io, X)
    isempty(X) && return
    println(io, ":")
    return Base.print_array(io, map(i -> X[i], 1:length(X)))
end

Base.length(TV::TaylorVector) = size(TV.data, 2)
Base.size(TV::TaylorVector) = (length(TV),)
Base.IndexStyle(::Type{<:TaylorVector}) = Base.IndexLinear()
Base.fill!(v::TaylorVector, x) = fill!(v.data, x)

"""
    vectors(TV::TaylorVector{N})

Return the Taylor series as `N` separate vectors. These are views into `TV`.
"""
@inline vectors(TV::TaylorVector{N}) where {N} = ntuple(k -> view(TV.data, k, :), Val(N))
Base.@propagate_inbounds Base.getindex(TV::TaylorVector{N}, i::Integer) where {N} =
    TruncatedTaylorSeries(ntuple(k -> TV.data[k, i], Val(N)))
Base.getindex(TV::TaylorVector, i::Integer, j::Integer) = getindex(TV.data, j, i)
Base.setindex!(TV::TaylorVector{N, T}, x, i::Integer) where {N, T} =
    setindex!(TV, convert(TruncatedTaylorSeries{N, T}, x), i)
Base.@propagate_inbounds function Base.setindex!(
        TV::TaylorVector{N, T},
        x::TruncatedTaylorSeries{N, T},
        i::Integer,
    ) where {N, T}
    d = TV.data
    for k in 1:N
        d[k, i] = x.val[k]
    end
    return x
end
for N in 1:4
    @eval @inline vectors(TV::TaylorVector{$N}) = ($([:(view(TV.data, $k, :)) for k in 1:N]...),)
    @eval Base.@propagate_inbounds Base.getindex(TV::TaylorVector{$N}, i::Integer) =
        TruncatedTaylorSeries(($([:(TV.data[$k, i]) for k in 1:N]...),))
    @eval Base.@propagate_inbounds function Base.setindex!(
            TV::TaylorVector{$N, T},
            x::TruncatedTaylorSeries{$N, T},
            i::Integer,
        ) where {T}
        d = TV.data
        $((:(d[$k, i] = x.val[$k]) for k in 1:N)...)
        return x
    end
end
Base.setindex!(TV::TaylorVector, x, i::Integer, j::Integer) = setindex!(TV.data, x, j, i)

# Higher-order Taylor arithmetic (Chapter 13 of Griewank & Walther).
# Zero-allocation NTuple recurrences with zero `@generated` AST bloat.

taylor_op_call(op::OpType) = Symbol(:taylor_, op_call(op))

@inline truncated_taylor_series(t::TruncatedTaylorSeries) = t
@inline truncated_taylor_series(t::Union{Number, ComplexVec}) = TruncatedTaylorSeries((t,))
@inline truncated_taylor_series(t) = TruncatedTaylorSeries(t)

for op in instances(OpType)
    f = taylor_op_call(op)
    a = arity(op)
    if a == 1
        @eval @inline $f(::Val{K}, x) where {K} = $f(Val(K), truncated_taylor_series(x))
    elseif a == 2
        if op == OP_POW_INT
            @eval $f(::Val{K}, x, r::Integer) where {K} = $f(Val(K), truncated_taylor_series(x), r)
        elseif op == OP_POW
            @eval $f(::Val{K}, x, r::Union{Number, ComplexVec}) where {K} =
                $f(Val(K), truncated_taylor_series(x), r)
            @eval $f(::Val{K}, x, y::TruncatedTaylorSeries) where {K} =
                $f(Val(K), truncated_taylor_series(x), y)
        else
            @eval @inline $f(::Val{K}, x, y) where {K} =
                $f(Val(K), truncated_taylor_series(x), truncated_taylor_series(y))
        end
    elseif a == 3
        @eval @inline $f(::Val{K}, x, y, z) where {K} = $f(
            Val(K),
            truncated_taylor_series(x),
            truncated_taylor_series(y),
            truncated_taylor_series(z),
        )
    elseif a == 4
        @eval @inline $f(::Val{K}, x, y, z, w) where {K} = $f(
            Val(K),
            truncated_taylor_series(x),
            truncated_taylor_series(y),
            truncated_taylor_series(z),
            truncated_taylor_series(w),
        )
    end
end

@inline _tget(::Type{R}, x::TruncatedTaylorSeries{M}, k::Int) where {R, M} =
    k < M ? convert(R, @inbounds(x.val[k + 1])) : zero(R)
@inline _tval(::Type{R}, x::TruncatedTaylorSeries{M}, ::Val{k}) where {R, M, k} =
    k < M ? convert(R, @inbounds(x.val[k + 1])) : zero(R)
@inline _tzero(::Type{R}, ::Val{N}) where {R, N} = ntuple(_ -> zero(R), Val(N))
@inline _tscale(k::Int, v) = k == 1 ? v : (k == 2 ? op_add(v, v) : (k == -1 ? op_neg(v) : k * v))
@inline _tdivk(v, k::Int) =
    k == 1 ? v : k == 2 ? op_div(v, 2) : k == 3 ? op_div(v, 3) : k == 4 ? op_div(v, 4) : op_div(v, k)

@inline function _tconv(::Type{R}, x::TruncatedTaylorSeries{M}, y::TruncatedTaylorSeries{N}, k::Int) where {R, M, N}
    jlo = max(0, k - N + 1)
    jhi = min(k, M - 1)
    jlo > jhi && return zero(R)
    acc = op_mul(_tget(R, x, jlo), _tget(R, y, k - jlo))
    for j in (jlo + 1):jhi
        acc = op_muladd(_tget(R, x, j), _tget(R, y, k - j), acc)
    end
    return acc
end
@inline function _tconv_acc(
        ::Type{R}, x::TruncatedTaylorSeries{M}, y::TruncatedTaylorSeries{N},
        k::Int, acc::R, sub::Bool
    ) where {R, M, N}
    for j in max(0, k - N + 1):min(k, M - 1)
        acc = sub ? op_submul(_tget(R, x, j), _tget(R, y, k - j), acc) :
            op_muladd(_tget(R, x, j), _tget(R, y, k - j), acc)
    end
    return acc
end

# Scalar-argument Cauchy convolution helpers for orders k = 0..4.
# Taking element values directly (not `TruncatedTaylorSeries{M}`) compiles once per scalar
# type `T` instead of multiplying specializations across `(M, N)` series lengths.
@inline _cauchy0(x0, y0) = op_mul(x0, y0)
@inline _cauchy1(x0, x1, y0, y1) = op_muladd(x1, y0, op_mul(x0, y1))
@inline _cauchy2(x0, x1, x2, y0, y1, y2) =
    op_muladd(x2, y0, op_muladd(x1, y1, op_mul(x0, y2)))
@inline _cauchy3(x0, x1, x2, x3, y0, y1, y2, y3) =
    op_muladd(x3, y0, op_muladd(x2, y1, op_muladd(x1, y2, op_mul(x0, y3))))
@inline _cauchy4(x0, x1, x2, x3, x4, y0, y1, y2, y3, y4) =
    op_muladd(x4, y0, op_muladd(x3, y1, op_muladd(x2, y2, op_muladd(x1, y3, op_mul(x0, y4)))))

@inline _cauchy_fma0(x0, y0, acc) = op_muladd(x0, y0, acc)
@inline _cauchy_fma1(x0, x1, y0, y1, acc) = op_muladd(x1, y0, op_muladd(x0, y1, acc))
@inline _cauchy_fma2(x0, x1, x2, y0, y1, y2, acc) =
    op_muladd(x2, y0, op_muladd(x1, y1, op_muladd(x0, y2, acc)))
@inline _cauchy_fma3(x0, x1, x2, x3, y0, y1, y2, y3, acc) =
    op_muladd(x3, y0, op_muladd(x2, y1, op_muladd(x1, y2, op_muladd(x0, y3, acc))))
@inline _cauchy_fma4(x0, x1, x2, x3, x4, y0, y1, y2, y3, y4, acc) =
    op_muladd(x4, y0, op_muladd(x3, y1, op_muladd(x2, y2, op_muladd(x1, y3, op_muladd(x0, y4, acc)))))

@inline _cauchy_fnma0(x0, y0, acc) = op_submul(x0, y0, acc)
@inline _cauchy_fnma1(x0, x1, y0, y1, acc) = op_submul(x1, y0, op_submul(x0, y1, acc))
@inline _cauchy_fnma2(x0, x1, x2, y0, y1, y2, acc) =
    op_submul(x2, y0, op_submul(x1, y1, op_submul(x0, y2, acc)))
@inline _cauchy_fnma3(x0, x1, x2, x3, y0, y1, y2, y3, acc) =
    op_submul(x3, y0, op_submul(x2, y1, op_submul(x1, y2, op_submul(x0, y3, acc))))
@inline _cauchy_fnma4(x0, x1, x2, x3, x4, y0, y1, y2, y3, y4, acc) =
    op_submul(x4, y0, op_submul(x3, y1, op_submul(x2, y2, op_submul(x1, y3, op_submul(x0, y4, acc)))))

@inline _sqrc0(x0) = op_sqr(x0)
@inline _sqrc1(x0, x1) = (p = op_mul(x0, x1); op_add(p, p))
@inline _sqrc2(x0, x1, x2) = op_muladd(2, op_mul(x0, x2), op_sqr(x1))
@inline _sqrc3(x0, x1, x2, x3) = (p = op_muladd(x1, x2, op_mul(x0, x3)); op_add(p, p))
@inline _sqrc4(x0, x1, x2, x3, x4) = op_muladd(2, op_muladd(x1, x3, op_mul(x0, x4)), op_sqr(x2))

@inline function _tsqr_dyn(::Type{T}, x::TruncatedTaylorSeries{M}, k::Int) where {T, M}
    k == 0 && return op_sqr(_tget(T, x, 0))
    jlo = max(0, k - M + 1)
    jhi = min(div(k - 1, 2), M - 1)
    return if jlo > jhi
        iseven(k) && div(k, 2) < M ? op_sqr(_tget(T, x, div(k, 2))) : zero(T)
    else
        acc = op_mul(_tget(T, x, jlo), _tget(T, x, k - jlo))
        for j in (jlo + 1):jhi
            acc = op_muladd(_tget(T, x, j), _tget(T, x, k - j), acc)
        end
        if iseven(k) && div(k, 2) < M
            op_muladd(2, acc, op_sqr(_tget(T, x, div(k, 2))))
        else
            op_add(acc, acc)
        end
    end
end

# Polynomial & rational Taylor ops: uniform-type exact-length fast paths for K = 0..4
# (matching 100% of tape calls) plus direct scalar-series overloads (no TTS{1} wrapping).
taylor_op_stop(::Val{K}) where {K} = nothing
@inline taylor_op_identity(::Val{K}, x::TruncatedTaylorSeries{M, T}) where {K, M, T} =
    convert(TruncatedTaylorSeries{K + 1, T}, x)

const _TaylorScalar = Union{Number, ComplexVec}

for K in 0:4
    N = K + 1
    ks = 0:K
    xv(k) = :(@inbounds x.val[$(k + 1)])
    yv(k) = :(@inbounds y.val[$(k + 1)])
    zv(k) = :(@inbounds z.val[$(k + 1)])
    wv(k) = :(@inbounds w.val[$(k + 1)])
    cauchy_call(k, a, b) = Expr(:call, Symbol(:_cauchy, k), (a(j) for j in 0:k)..., (b(j) for j in 0:k)...)
    cauchy_fma_call(k, a, b, acc) =
        Expr(:call, Symbol(:_cauchy_fma, k), (a(j) for j in 0:k)..., (b(j) for j in 0:k)..., acc)
    cauchy_fnma_call(k, a, b, acc) =
        Expr(:call, Symbol(:_cauchy_fnma, k), (a(j) for j in 0:k)..., (b(j) for j in 0:k)..., acc)
    sqrc_call(k, a) = Expr(:call, Symbol(:_sqrc, k), (a(j) for j in 0:k)...)

    @eval begin
        @inline taylor_op_neg(::Val{$K}, x::TruncatedTaylorSeries{$N, T}) where {T} =
            TruncatedTaylorSeries(($((:(op_neg($(xv(k)))) for k in ks)...),))
        @inline taylor_op_add(::Val{$K}, x::TruncatedTaylorSeries{$N, T}, y::TruncatedTaylorSeries{$N, T}) where {T} =
            TruncatedTaylorSeries(($((:(op_add($(xv(k)), $(yv(k)))) for k in ks)...),))
        @inline taylor_op_add(::Val{$K}, s::T, y::TruncatedTaylorSeries{$N, T}) where {T <: _TaylorScalar} =
            TruncatedTaylorSeries((op_add(s, $(yv(0))), $((yv(k) for k in 1:K)...)))
        @inline taylor_op_add(::Val{$K}, x::TruncatedTaylorSeries{$N, T}, s::T) where {T <: _TaylorScalar} =
            taylor_op_add(Val($K), s, x)
        @inline taylor_op_sub(::Val{$K}, x::TruncatedTaylorSeries{$N, T}, y::TruncatedTaylorSeries{$N, T}) where {T} =
            TruncatedTaylorSeries(($((:(op_sub($(xv(k)), $(yv(k)))) for k in ks)...),))
        @inline taylor_op_sub(::Val{$K}, s::T, y::TruncatedTaylorSeries{$N, T}) where {T <: _TaylorScalar} =
            TruncatedTaylorSeries((op_sub(s, $(yv(0))), $((:(op_neg($(yv(k)))) for k in 1:K)...)))
        @inline taylor_op_sub(::Val{$K}, x::TruncatedTaylorSeries{$N, T}, s::T) where {T <: _TaylorScalar} =
            TruncatedTaylorSeries((op_sub($(xv(0)), s), $((xv(k) for k in 1:K)...)))
        @inline taylor_op_mul(::Val{$K}, x::TruncatedTaylorSeries{$N, T}, y::TruncatedTaylorSeries{$N, T}) where {T} =
            TruncatedTaylorSeries(($((cauchy_call(k, xv, yv) for k in ks)...),))
        @inline taylor_op_mul(::Val{$K}, s::T, y::TruncatedTaylorSeries{$N, T}) where {T <: _TaylorScalar} =
            TruncatedTaylorSeries(($((:(op_mul(s, $(yv(k)))) for k in ks)...),))
        @inline taylor_op_mul(::Val{$K}, x::TruncatedTaylorSeries{$N, T}, s::T) where {T <: _TaylorScalar} =
            taylor_op_mul(Val($K), s, x)
        @inline taylor_op_sqr(::Val{$K}, x::TruncatedTaylorSeries{$N, T}) where {T} =
            TruncatedTaylorSeries(($((sqrc_call(k, xv) for k in ks)...),))
        @inline taylor_op_add3(::Val{$K}, x::TruncatedTaylorSeries{$N, T}, y::TruncatedTaylorSeries{$N, T}, z::TruncatedTaylorSeries{$N, T}) where {T} =
            TruncatedTaylorSeries(($((:(op_add3($(xv(k)), $(yv(k)), $(zv(k)))) for k in ks)...),))
        @inline taylor_op_add4(::Val{$K}, x::TruncatedTaylorSeries{$N, T}, y::TruncatedTaylorSeries{$N, T}, z::TruncatedTaylorSeries{$N, T}, w::TruncatedTaylorSeries{$N, T}) where {T} =
            TruncatedTaylorSeries(($((:(op_add4($(xv(k)), $(yv(k)), $(zv(k)), $(wv(k)))) for k in ks)...),))
        @inline taylor_op_muladd(::Val{$K}, x::TruncatedTaylorSeries{$N, T}, y::TruncatedTaylorSeries{$N, T}, z::TruncatedTaylorSeries{$N, T}) where {T} =
            TruncatedTaylorSeries(($((cauchy_fma_call(k, xv, yv, zv(k)) for k in ks)...),))
        @inline taylor_op_mulsub(::Val{$K}, x::TruncatedTaylorSeries{$N, T}, y::TruncatedTaylorSeries{$N, T}, z::TruncatedTaylorSeries{$N, T}) where {T} =
            TruncatedTaylorSeries(($((cauchy_fma_call(k, xv, yv, :(op_neg($(zv(k))))) for k in ks)...),))
        @inline taylor_op_submul(::Val{$K}, x::TruncatedTaylorSeries{$N, T}, y::TruncatedTaylorSeries{$N, T}, z::TruncatedTaylorSeries{$N, T}) where {T} =
            TruncatedTaylorSeries(($((cauchy_fnma_call(k, xv, yv, zv(k)) for k in ks)...),))
        @inline taylor_op_mulmuladd(::Val{$K}, x::TruncatedTaylorSeries{$N, T}, y::TruncatedTaylorSeries{$N, T}, z::TruncatedTaylorSeries{$N, T}, w::TruncatedTaylorSeries{$N, T}) where {T} =
            TruncatedTaylorSeries(($((cauchy_fma_call(k, zv, wv, cauchy_call(k, xv, yv)) for k in ks)...),))
        @inline taylor_op_mulmulsub(::Val{$K}, x::TruncatedTaylorSeries{$N, T}, y::TruncatedTaylorSeries{$N, T}, z::TruncatedTaylorSeries{$N, T}, w::TruncatedTaylorSeries{$N, T}) where {T} =
            TruncatedTaylorSeries(($((cauchy_fnma_call(k, zv, wv, cauchy_call(k, xv, yv)) for k in ks)...),))
    end
end

@inline taylor_op_neg(::Val{K}, x::TruncatedTaylorSeries{M, T}) where {K, M, T} =
    TruncatedTaylorSeries(ntuple(k -> op_neg(_tget(T, x, k - 1)), Val(K + 1)))
@inline function taylor_op_add(::Val{K}, x::TruncatedTaylorSeries{M, T1}, y::TruncatedTaylorSeries{N, T2}) where {K, M, N, T1, T2}
    R = promote_type(T1, T2)
    return TruncatedTaylorSeries(ntuple(k -> op_add(_tget(R, x, k - 1), _tget(R, y, k - 1)), Val(K + 1)))
end
@inline function taylor_op_sub(::Val{K}, x::TruncatedTaylorSeries{M, T1}, y::TruncatedTaylorSeries{N, T2}) where {K, M, N, T1, T2}
    R = promote_type(T1, T2)
    return TruncatedTaylorSeries(ntuple(k -> op_sub(_tget(R, x, k - 1), _tget(R, y, k - 1)), Val(K + 1)))
end
@inline function taylor_op_add3(::Val{K}, x::TruncatedTaylorSeries{M, T1}, y::TruncatedTaylorSeries{N, T2}, z::TruncatedTaylorSeries{O, T3}) where {K, M, N, O, T1, T2, T3}
    R = promote_type(T1, T2, T3)
    return TruncatedTaylorSeries(ntuple(k -> op_add3(_tget(R, x, k - 1), _tget(R, y, k - 1), _tget(R, z, k - 1)), Val(K + 1)))
end
@inline function taylor_op_add4(::Val{K}, x::TruncatedTaylorSeries{M, T1}, y::TruncatedTaylorSeries{N, T2}, z::TruncatedTaylorSeries{O, T3}, w::TruncatedTaylorSeries{P, T4}) where {K, M, N, O, P, T1, T2, T3, T4}
    R = promote_type(T1, T2, T3, T4)
    return TruncatedTaylorSeries(ntuple(k -> op_add4(_tget(R, x, k - 1), _tget(R, y, k - 1), _tget(R, z, k - 1), _tget(R, w, k - 1)), Val(K + 1)))
end
@inline function taylor_op_mul(::Val{K}, x::TruncatedTaylorSeries{M, T1}, y::TruncatedTaylorSeries{N, T2}) where {K, M, N, T1, T2}
    R = promote_type(T1, T2)
    return TruncatedTaylorSeries(ntuple(k -> _tconv(R, x, y, k - 1), Val(K + 1)))
end
@inline taylor_op_sqr(::Val{K}, x::TruncatedTaylorSeries{M, T}) where {K, M, T} =
    TruncatedTaylorSeries(ntuple(k -> _tsqr_dyn(T, x, k - 1), Val(K + 1)))
# Out-of-line fixed-arity trampolines so execute_taylor_tape! and compound Taylor ops
# share one compiled specialization per (op, Val{K}, T) without vararg boxing (0 B allocs).
@noinline _taylor_op_invoke(f::F, v::V, a::A) where {F, V, A} = f(v, a)
@noinline _taylor_op_invoke(f::F, v::V, a::A, b::B) where {F, V, A, B} = f(v, a, b)
@noinline _taylor_op_invoke(f::F, v::V, a::A, b::B, c::C) where {F, V, A, B, C} = f(v, a, b, c)
@noinline _taylor_op_invoke(f::F, v::V, a::A, b::B, c::C, d::D) where {F, V, A, B, C, D} = f(v, a, b, c, d)

@noinline taylor_op_cb(V::Val{K}, x::TruncatedTaylorSeries) where {K} =
    _taylor_op_invoke(taylor_op_mul, V, _taylor_op_invoke(taylor_op_sqr, V, x), x)
@noinline taylor_op_mul3(V::Val{K}, x::TruncatedTaylorSeries, y::TruncatedTaylorSeries, z::TruncatedTaylorSeries) where {K} =
    _taylor_op_invoke(taylor_op_mul, V, _taylor_op_invoke(taylor_op_mul, V, x, y), z)
@noinline taylor_op_mul4(V::Val{K}, x::TruncatedTaylorSeries, y::TruncatedTaylorSeries, z::TruncatedTaylorSeries, w::TruncatedTaylorSeries) where {K} =
    _taylor_op_invoke(taylor_op_mul, V, _taylor_op_invoke(taylor_op_mul, V, x, y), _taylor_op_invoke(taylor_op_mul, V, z, w))
@inline function taylor_op_muladd(::Val{K}, x::TruncatedTaylorSeries{M, T1}, y::TruncatedTaylorSeries{N, T2}, z::TruncatedTaylorSeries{L, T3}) where {K, M, N, L, T1, T2, T3}
    R = promote_type(T1, T2, T3)
    return TruncatedTaylorSeries(ntuple(k -> _tconv_acc(R, x, y, k - 1, _tget(R, z, k - 1), false), Val(K + 1)))
end
@inline function taylor_op_mulsub(::Val{K}, x::TruncatedTaylorSeries{M, T1}, y::TruncatedTaylorSeries{N, T2}, z::TruncatedTaylorSeries{L, T3}) where {K, M, N, L, T1, T2, T3}
    R = promote_type(T1, T2, T3)
    return TruncatedTaylorSeries(ntuple(k -> _tconv_acc(R, x, y, k - 1, op_neg(_tget(R, z, k - 1)), false), Val(K + 1)))
end
@inline function taylor_op_submul(::Val{K}, x::TruncatedTaylorSeries{M, T1}, y::TruncatedTaylorSeries{N, T2}, z::TruncatedTaylorSeries{L, T3}) where {K, M, N, L, T1, T2, T3}
    R = promote_type(T1, T2, T3)
    return TruncatedTaylorSeries(ntuple(k -> _tconv_acc(R, x, y, k - 1, _tget(R, z, k - 1), true), Val(K + 1)))
end
@inline function taylor_op_mulmuladd(::Val{K}, x::TruncatedTaylorSeries{M, T1}, y::TruncatedTaylorSeries{N, T2}, z::TruncatedTaylorSeries{O, T3}, w::TruncatedTaylorSeries{P, T4}) where {K, M, N, O, P, T1, T2, T3, T4}
    R = promote_type(T1, T2, T3, T4)
    return TruncatedTaylorSeries(ntuple(k -> _tconv_acc(R, z, w, k - 1, _tconv(R, x, y, k - 1), false), Val(K + 1)))
end
@inline function taylor_op_mulmulsub(::Val{K}, x::TruncatedTaylorSeries{M, T1}, y::TruncatedTaylorSeries{N, T2}, z::TruncatedTaylorSeries{O, T3}, w::TruncatedTaylorSeries{P, T4}) where {K, M, N, O, P, T1, T2, T3, T4}
    R = promote_type(T1, T2, T3, T4)
    return TruncatedTaylorSeries(ntuple(k -> _tconv_acc(R, z, w, k - 1, _tconv(R, x, y, k - 1), true), Val(K + 1)))
end

@noinline function taylor_op_inv(::Val{K}, x::TruncatedTaylorSeries{M}) where {K, M}
    inv_x0 = op_inv(@inbounds x.val[1])
    R = typeof(inv_x0)
    y = Base.setindex(_tzero(R, Val(K + 1)), inv_x0, 1)
    for k in 1:K
        s = zero(R)
        for j in max(0, k - M + 1):(k - 1)
            s = op_muladd(@inbounds(y[j + 1]), _tget(R, x, k - j), s)
        end
        y = Base.setindex(y, op_mul(op_neg(s), inv_x0), k + 1)
    end
    return TruncatedTaylorSeries(y)
end

# Solve q*y = x one coefficient at a time. Both predictors use this order
# of subtraction so a small derivative survives cancellation.
@inline function _quotient_coeff(s::R, y, q, inv_y0, k) where {R}
    @inbounds for j in max(0, k + 1 - length(y)):(k - 1)
        s = op_submul(q[j + 1], convert(R, y[k - j + 1]), s)
    end
    return op_mul(s, inv_y0)
end

@noinline function taylor_op_div(::Val{K}, x::TruncatedTaylorSeries{M, T1}, y::TruncatedTaylorSeries{N, T2}) where {K, M, N, T1, T2}
    R0 = promote_type(T1, T2)
    inv_y0 = op_inv(convert(R0, @inbounds(y.val[1])))
    R = typeof(inv_y0)
    q = _tzero(R, Val(K + 1))
    for k in 0:K
        c = _quotient_coeff(_tget(R, x, k), y.val, q, inv_y0, k)
        q = Base.setindex(q, c, k + 1)
    end
    return TruncatedTaylorSeries(q)
end

@noinline taylor_op_invsqr(V::Val{K}, x::TruncatedTaylorSeries) where {K} =
    taylor_op_div(V, 1, _taylor_op_invoke(taylor_op_sqr, V, x))

# Shared O(K^2) transcendental recurrence templates (out-of-line so 18+ callers share one
# compiled ODE loop per (T, Val{K}) with 0 B heap allocations)
@noinline function _taylor_sqrt_tuple(::Val{K}, u::Tuple{R, Vararg{R, N}}) where {K, N, R}
    v0 = op_sqrt(@inbounds u[1])
    R2 = typeof(v0)
    v = Base.setindex(_tzero(R2, Val(K + 1)), v0, 1)
    K == 0 && return v
    d = op_add(v0, v0)
    for k in 1:K
        s = k <= N ? convert(R2, @inbounds(u[k + 1])) : zero(R2)
        for j in 1:(k - 1)
            s = op_submul(@inbounds(v[j + 1]), @inbounds(v[k - j + 1]), s)
        end
        v = Base.setindex(v, op_div(s, d), k + 1)
    end
    return v
end

@noinline function taylor_op_sqrt(V::Val{K}, x::TruncatedTaylorSeries{M}) where {K, M}
    v0 = op_sqrt(@inbounds x.val[1])
    R = typeof(v0)
    u = ntuple(k -> _tget(R, x, k - 1), Val(K + 1))
    return TruncatedTaylorSeries(_taylor_sqrt_tuple(V, u))
end

# Solve g(x) * y' = sign * x' with initial value y0 (covers log, log1p, atan, atanh, asin, acos, asinh).
@noinline function _taylor_inv_ode(::Val{K}, x::TruncatedTaylorSeries, y0::R, g::NTuple{G, R}, sign::Int) where {K, G, R}
    y = Base.setindex(_tzero(R, Val(K + 1)), y0, 1)
    K == 0 && return TruncatedTaylorSeries(y)
    inv_g0 = op_inv(@inbounds g[1])
    ky = _tzero(R, Val(K))
    for k in 1:K
        val = _tscale(sign * k, _tget(R, x, k))
        for j in 1:(k - 1)
            val = op_submul(@inbounds(ky[k - j]), @inbounds(g[j + 1]), val)
        end
        ky_k = op_mul(val, inv_g0)
        ky = Base.setindex(ky, ky_k, k)
        y = Base.setindex(y, _tdivk(ky_k, k), k + 1)
    end
    return TruncatedTaylorSeries(y)
end

@noinline function _taylor_1_pm_x2(::Val{K}, x::TruncatedTaylorSeries, ::Type{R}, plus::Bool) where {K, R}
    x2 = _taylor_op_invoke(taylor_op_sqr, Val(K), x).val
    return ntuple(Val(K + 1)) do kp1
        v = convert(R, @inbounds(x2[kp1]))
        kp1 == 1 ? (plus ? op_add(one(R), v) : op_sub(one(R), v)) : (plus ? v : op_neg(v))
    end
end

@noinline function taylor_op_log(V::Val{K}, x::TruncatedTaylorSeries) where {K}
    y0 = op_log(@inbounds x.val[1])
    R = typeof(y0)
    g = ntuple(k -> _tget(R, x, k - 1), Val(K + 1))
    return _taylor_inv_ode(V, x, y0, g, 1)
end
@noinline function taylor_op_log1p(V::Val{K}, x::TruncatedTaylorSeries) where {K}
    y0 = op_log1p(@inbounds x.val[1])
    R = typeof(y0)
    g = ntuple(k -> k == 1 ? op_add(one(R), _tget(R, x, 0)) : _tget(R, x, k - 1), Val(K + 1))
    return _taylor_inv_ode(V, x, y0, g, 1)
end
@noinline function taylor_op_atan(V::Val{K}, x::TruncatedTaylorSeries) where {K}
    y0 = op_atan(@inbounds x.val[1])
    return _taylor_inv_ode(V, x, y0, _taylor_1_pm_x2(V, x, typeof(y0), true), 1)
end
@noinline function taylor_op_atanh(V::Val{K}, x::TruncatedTaylorSeries) where {K}
    y0 = op_atanh(@inbounds x.val[1])
    return _taylor_inv_ode(V, x, y0, _taylor_1_pm_x2(V, x, typeof(y0), false), 1)
end
@noinline function taylor_op_asinh(V::Val{K}, x::TruncatedTaylorSeries) where {K}
    y0 = op_asinh(@inbounds x.val[1])
    return _taylor_inv_ode(V, x, y0, _taylor_sqrt_tuple(V, _taylor_1_pm_x2(V, x, typeof(y0), true)), 1)
end
@noinline function taylor_op_asin(V::Val{K}, x::TruncatedTaylorSeries) where {K}
    y0 = op_asin(@inbounds x.val[1])
    return _taylor_inv_ode(V, x, y0, _taylor_sqrt_tuple(V, _taylor_1_pm_x2(V, x, typeof(y0), false)), 1)
end
@noinline function taylor_op_acos(V::Val{K}, x::TruncatedTaylorSeries) where {K}
    y0 = op_acos(@inbounds x.val[1])
    return _taylor_inv_ode(V, x, y0, _taylor_sqrt_tuple(V, _taylor_1_pm_x2(V, x, typeof(y0), false)), -1)
end

@noinline function _taylor_exp_core(::Val{K}, x::TruncatedTaylorSeries, is_expm1::Bool) where {K}
    x0 = @inbounds x.val[1]
    e0 = op_exp(x0)
    R = typeof(e0)
    e = Base.setindex(_tzero(R, Val(K + 1)), e0, 1)
    if K > 0
        jx = ntuple(j -> _tscale(j, _tget(R, x, j)), Val(K))
        for k in 1:K
            acc = zero(R)
            for j in 1:k
                acc = op_muladd(@inbounds(jx[j]), @inbounds(e[k - j + 1]), acc)
            end
            e = Base.setindex(e, _tdivk(acc, k), k + 1)
        end
    end
    return TruncatedTaylorSeries(is_expm1 ? Base.setindex(e, op_expm1(x0), 1) : e)
end
@noinline taylor_op_exp(V::Val{K}, x::TruncatedTaylorSeries) where {K} = _taylor_exp_core(V, x, false)
@noinline taylor_op_expm1(V::Val{K}, x::TruncatedTaylorSeries) where {K} = _taylor_exp_core(V, x, true)

@noinline function _taylor_trig_pair(::Val{K}, x::TruncatedTaylorSeries, is_hyp::Bool, want_even::Bool) where {K}
    x0 = @inbounds x.val[1]
    if K == 0
        y0 = is_hyp ? (want_even ? op_cosh(x0) : op_sinh(x0)) : (want_even ? op_cos(x0) : op_sin(x0))
        return TruncatedTaylorSeries((y0,))
    end
    s0, c0 = is_hyp ? (op_sinh(x0), op_cosh(x0)) : op_sincos(x0)
    R = typeof(s0)
    s = Base.setindex(_tzero(R, Val(K + 1)), s0, 1)
    c = Base.setindex(_tzero(R, Val(K + 1)), c0, 1)
    jx = ntuple(j -> _tscale(j, _tget(R, x, j)), Val(K))
    for k in 1:K
        if !want_even || k < K
            sk = zero(R)
            for j in 1:k
                sk = op_muladd(@inbounds(jx[j]), @inbounds(c[k - j + 1]), sk)
            end
            s = Base.setindex(s, _tdivk(sk, k), k + 1)
        end
        if want_even || k < K
            ck = zero(R)
            for j in 1:k
                ck = is_hyp ? op_muladd(@inbounds(jx[j]), @inbounds(s[k - j + 1]), ck) :
                    op_submul(@inbounds(jx[j]), @inbounds(s[k - j + 1]), ck)
            end
            c = Base.setindex(c, _tdivk(ck, k), k + 1)
        end
    end
    return TruncatedTaylorSeries(want_even ? c : s)
end
@noinline taylor_op_sin(V::Val{K}, x::TruncatedTaylorSeries) where {K} = _taylor_trig_pair(V, x, false, false)
@noinline taylor_op_cos(V::Val{K}, x::TruncatedTaylorSeries) where {K} = _taylor_trig_pair(V, x, false, true)
@noinline taylor_op_sinh(V::Val{K}, x::TruncatedTaylorSeries) where {K} = _taylor_trig_pair(V, x, true, false)
@noinline taylor_op_cosh(V::Val{K}, x::TruncatedTaylorSeries) where {K} = _taylor_trig_pair(V, x, true, true)

@noinline function _taylor_tan_tanh(::Val{K}, x::TruncatedTaylorSeries, is_tanh::Bool) where {K}
    y0 = is_tanh ? op_tanh(@inbounds x.val[1]) : op_tan(@inbounds x.val[1])
    R = typeof(y0)
    y = Base.setindex(_tzero(R, Val(K + 1)), y0, 1)
    K == 0 && return TruncatedTaylorSeries(y)
    sq = _tzero(R, Val(K))
    jx = ntuple(j -> _tscale(j, _tget(R, x, j)), Val(K))
    for k in 1:K
        n = k - 1
        sq_n = zero(R)
        for m in 0:n
            sq_n = op_muladd(@inbounds(y[m + 1]), @inbounds(y[n - m + 1]), sq_n)
        end
        sq = Base.setindex(sq, sq_n, k)
        acc = @inbounds jx[k]
        for j in 1:k
            acc = is_tanh ? op_submul(@inbounds(jx[j]), @inbounds(sq[k - j + 1]), acc) :
                op_muladd(@inbounds(jx[j]), @inbounds(sq[k - j + 1]), acc)
        end
        y = Base.setindex(y, _tdivk(acc, k), k + 1)
    end
    return TruncatedTaylorSeries(y)
end
@noinline taylor_op_tan(V::Val{K}, x::TruncatedTaylorSeries) where {K} = _taylor_tan_tanh(V, x, false)
@noinline taylor_op_tanh(V::Val{K}, x::TruncatedTaylorSeries) where {K} = _taylor_tan_tanh(V, x, true)

# OP_ACOSH: y' = x' * (x - 1)^(-1/2) * (x + 1)^(-1/2) (exact branch sign on all of ℂ)
@noinline function taylor_op_acosh(::Val{K}, x::TruncatedTaylorSeries) where {K}
    y0 = op_acosh(@inbounds x.val[1])
    R = typeof(y0)
    y = Base.setindex(_tzero(R, Val(K + 1)), y0, 1)
    K == 0 && return TruncatedTaylorSeries(y)
    x0 = _tget(R, x, 0)
    um0, up0 = op_sub(x0, one(R)), op_add(x0, one(R))
    inv_um0, inv_up0 = op_inv(um0), op_inv(up0)
    am = Base.setindex(_tzero(R, Val(K)), op_inv(op_sqrt(um0)), 1)
    ap = Base.setindex(_tzero(R, Val(K)), op_inv(op_sqrt(up0)), 1)
    for k in 1:(K - 1)
        kxk = _tscale(k, _tget(R, x, k))
        sm = op_mul(kxk, @inbounds(am[1]))
        sp = op_mul(kxk, @inbounds(ap[1]))
        for j in 1:(k - 1)
            cxj = _tscale(2 * k - j, _tget(R, x, j))
            sm = op_muladd(cxj, @inbounds(am[k - j + 1]), sm)
            sp = op_muladd(cxj, @inbounds(ap[k - j + 1]), sp)
        end
        am = Base.setindex(am, _tdivk(op_mul(op_neg(sm), inv_um0), 2 * k), k + 1)
        ap = Base.setindex(ap, _tdivk(op_mul(op_neg(sp), inv_up0), 2 * k), k + 1)
    end
    h = let am = am, ap = ap
        ntuple(Val(K)) do np1
            n = np1 - 1
            acc = zero(R)
            for m in 0:n
                acc = op_muladd(@inbounds(am[m + 1]), @inbounds(ap[n - m + 1]), acc)
            end
            acc
        end
    end
    for k in 1:K
        num = zero(R)
        for j in 1:k
            num = op_muladd(_tscale(j, _tget(R, x, j)), @inbounds(h[k - j + 1]), num)
        end
        y = Base.setindex(y, _tdivk(num, k), k + 1)
    end
    return TruncatedTaylorSeries(y)
end

# OP_CBRT: y^3 = x => 3 y_0^2 y_k = x_k - y_0 ∑_{m=1}^{k-1} y_m y_{k-m} - ∑_{j=1}^{k-1} y_j s_{k-j}
@noinline function taylor_op_cbrt(::Val{K}, x::TruncatedTaylorSeries) where {K}
    y0 = op_cbrt(@inbounds x.val[1])
    R = typeof(y0)
    y = Base.setindex(_tzero(R, Val(K + 1)), y0, 1)
    K == 0 && return TruncatedTaylorSeries(y)
    s0 = op_sqr(y0)
    s = Base.setindex(_tzero(R, Val(K)), s0, 1)
    inv_3s0 = op_inv(_tscale(3, s0))
    two_y0 = op_add(y0, y0)
    for k in 1:K
        inner_s = zero(R)
        for m in 1:(k - 1)
            inner_s = op_muladd(@inbounds(y[m + 1]), @inbounds(y[k - m + 1]), inner_s)
        end
        rem = op_mul(y0, inner_s)
        for j in 1:(k - 1)
            rem = op_muladd(@inbounds(y[j + 1]), @inbounds(s[k - j + 1]), rem)
        end
        yk = op_mul(op_sub(_tget(R, x, k), rem), inv_3s0)
        y = Base.setindex(y, yk, k + 1)
        if k < K
            s = Base.setindex(s, op_muladd(two_y0, yk, inner_s), k + 1)
        end
    end
    return TruncatedTaylorSeries(y)
end

# OP_POW_INT and OP_POW
@noinline function taylor_op_pow_zero_constant(V::Val{K}, x, r::Integer) where {K}
    result = taylor_op_identity(V, one(x[0]))
    base = taylor_op_identity(V, x)
    while r > 0
        isodd(r) && (result = _taylor_op_invoke(taylor_op_mul, V, result, base))
        r = div(r, 2)
        r > 0 && (base = _taylor_op_invoke(taylor_op_sqr, V, base))
    end
    return result
end

@inline _any_lane_zero(x) = iszero(x)
@inline function _any_lane_zero(x::ComplexVec{W}) where {W}
    @inbounds for k in 1:W
        (x.r[k] == 0.0 && x.i[k] == 0.0) && return true
    end
    return false
end

@inline function _all_higher_zero(::Val{K}, y::TruncatedTaylorSeries{N}) where {K, N}
    n = min(K, N - 1)
    @inbounds for k in 1:n
        iszero(y.val[k + 1]) || return false
    end
    return true
end

@noinline function _taylor_pow_scalar_recur(
        x::NTuple{5, T}, M::Int, K::Int, r, op_fn::F
    ) where {T, F}
    x0 = @inbounds x[1]
    w0 = op_fn(x0, r)
    R = typeof(w0)
    z = zero(R)
    w = (w0, z, z, z, z)
    K == 0 && return w
    u0_inv = op_inv(convert(R, x0))
    rR = r isa Integer ? r : convert(R, r)
    @inbounds for k in 1:K
        jmax = min(k, M - 1)
        s = if jmax == 0
            z
        else
            acc = op_mul(w[k], convert(R, x[2]))
            for j in 2:jmax
                acc = op_muladd(w[k - j + 1], _tscale(j, convert(R, x[j + 1])), acc)
            end
            acc
        end
        s = op_mul(rR, s)
        tlo = max(1, k - M + 1)
        diff = if tlo > k - 1
            s
        else
            t = op_mul(convert(R, x[k - tlo + 1]), _tscale(tlo, w[tlo + 1]))
            for j in (tlo + 1):(k - 1)
                t = op_muladd(convert(R, x[k - j + 1]), _tscale(j, w[j + 1]), t)
            end
            op_sub(s, t)
        end
        wk = _tdivk(op_mul(u0_inv, diff), k)
        w = Base.setindex(w, wk, k + 1)
    end
    return w
end

@noinline function _taylor_pow_scalar(V::Val{K}, x::TruncatedTaylorSeries{M, T}, r, op_fn::F) where {K, M, T, F}
    x0 = @inbounds x.val[1]
    if _any_lane_zero(x0)
        if r isa Integer && r >= 0
            return taylor_op_pow_zero_constant(V, x, r)
        elseif r isa Number && isreal(r) && isfinite(real(r)) && isinteger(real(r)) && 0 <= real(r) <= 1024
            return taylor_op_pow_zero_constant(V, x, Int(real(r)))
        elseif !(x0 isa ComplexVec) && r isa Number && isfinite(real(r)) && real(r) > K
            return TruncatedTaylorSeries(_tzero(typeof(op_fn(x0, r)), Val(K + 1)))
        end
    end
    if K <= 4 && M <= 5
        z = zero(T)
        x5 = ntuple(i -> i <= M ? @inbounds(x.val[i]) : z, Val(5))
        w5 = _taylor_pow_scalar_recur(x5, M, K, r, op_fn)
        return TruncatedTaylorSeries(ntuple(i -> @inbounds(w5[i]), Val(K + 1)))
    end
    w0 = op_fn(x0, r)
    R = typeof(w0)
    w = Base.setindex(_tzero(R, Val(K + 1)), w0, 1)
    K == 0 && return TruncatedTaylorSeries(w)
    u0_inv = op_inv(convert(R, x0))
    rR = r isa Integer ? r : convert(R, r)
    for k in 1:K
        jmax = min(k, M - 1)
        s = if jmax == 0
            zero(R)
        else
            acc = op_mul(@inbounds(w[k]), _tget(R, x, 1))
            for j in 2:jmax
                acc = op_muladd(@inbounds(w[k - j + 1]), _tscale(j, _tget(R, x, j)), acc)
            end
            acc
        end
        s = op_mul(rR, s)
        tlo = max(1, k - M + 1)
        diff = if tlo > k - 1
            s
        else
            t = op_mul(_tget(R, x, k - tlo), _tscale(tlo, @inbounds(w[tlo + 1])))
            for j in (tlo + 1):(k - 1)
                t = op_muladd(_tget(R, x, k - j), _tscale(j, @inbounds(w[j + 1])), t)
            end
            op_sub(s, t)
        end
        wk = _tdivk(op_mul(u0_inv, diff), k)
        w = Base.setindex(w, wk, k + 1)
    end
    return TruncatedTaylorSeries(w)
end

@noinline taylor_op_pow_int(V::Val{K}, x::TruncatedTaylorSeries, r::Integer) where {K} =
    _taylor_pow_scalar(V, x, r, op_pow_int)
@noinline taylor_op_pow(V::Val{K}, x::TruncatedTaylorSeries, r::Union{Number, ComplexVec}) where {K} =
    _taylor_pow_scalar(V, x, r, op_pow)
@noinline function taylor_op_pow(V::Val{K}, x::TruncatedTaylorSeries, y::TruncatedTaylorSeries) where {K}
    _all_higher_zero(V, y) && return taylor_op_pow(V, x, y[0])
    return taylor_op_exp(V, _taylor_op_invoke(taylor_op_mul, V, y, taylor_op_log(V, x)))
end
