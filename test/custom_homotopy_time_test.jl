# A homotopy with its own segment and methods that accept only a Float64 time.
module CustomHomotopyTimeTest
using HomotopyContinuation, Test
const H = HomotopyContinuation.HCCore
const MK = HomotopyContinuation.ModelKit
struct Square <: HomotopyContinuation.AbstractHomotopy
    target::Float64
end
mutable struct Seg
    seg::Tuple{ComplexF64, ComplexF64}
    c::ComplexF64
end
const TIMES = Any[]
Base.size(::Square) = (1, 1)
H.make_segment(::Square) = Seg((1, 0), 1)
H.set_segment!(S::Seg, ::Square, a::Number, b::Number) = (S.seg = (a, b); S.c = a; S)
H.set_remaining!(S::Seg, ::Square, r::Float64) = (push!(TIMES, r); S.c = S.seg[2] + r * (S.seg[1] - S.seg[2]); S)
function H.homotopy_eval_and_jac!(u::Vector{ComplexF64}, U::Matrix{ComplexF64}, P::Square, S::Seg, x::AbstractVector, r::Float64, ::Nothing = nothing)
    H.set_remaining!(S, P, r)
    u[1] = x[1]^2 - (S.c + (1 - S.c) * P.target); U[1, 1] = 2x[1]
    return nothing
end
H.homotopy_prepare_taylor!(P::Square, S::Seg, r::Float64, ::Nothing) = (H.set_remaining!(S, P, r); nothing)
function H.homotopy_taylor!(u::Vector{ComplexF64}, ::Val{K}, P::Square, S::Seg, tx, r::Float64, ::Nothing; incremental::Bool = false) where {K}
    dc = S.seg[2] - S.seg[1]
    u[1] = K == 1 ? -(1 - P.target) * dc : K == 2 ? tx[1, 2]^2 : 2 * tx[1, 2] * tx[1, 3]
    return nothing
end
@testset "plain number for a custom homotopy" begin
    T = Tracker(Square(9.0); options = TrackerOptions(; residual = :float64, max_precision = :float64))
    r = track(T, ComplexF64[1])
    @test is_success(r) && solution(r)[1] ≈ 3
    @test !isempty(TIMES) && all(t -> t isa Float64, TIMES)
    empty!(TIMES)
    # A first step below the rounding unit of the remaining time uses the elapsed time.
    r = track(Tracker(Square(9.0); options = TrackerOptions(; residual = :float64, max_precision = :float64, initial_step = 1.0e-18, min_step = 1.0e-40)), ComplexF64[1])
    @test is_success(r) && solution(r)[1] ≈ 3
    @test all(t -> t isa Float64, TIMES)
end
end
