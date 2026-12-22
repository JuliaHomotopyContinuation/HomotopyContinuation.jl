using HomotopyContinuation, HomotopyContinuation.ModelKit, Test, Random, LinearAlgebra
using HomotopyContinuation: ComplexDF64

# Keep the normal precision policy. Only replace HomotopyContinuation's LAPACK methods.
@assert !HomotopyContinuation.USE_LAPACK && HomotopyContinuation.EXTENDED_TRACKING
Random.seed!(0x8b868a97)
include("../../lib/HomotopyContinuationCore/test/svd_test.jl")
include("../../lib/HomotopyContinuationCore/test/endgame_test.jl")
