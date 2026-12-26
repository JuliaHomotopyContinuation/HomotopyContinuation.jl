# Public API regression tests for P. Breiding, Numerical Irreducible Decomposition
# in Julia, https://arxiv.org/abs/2608.01966. Keep the published call signatures,
# default options and intermediate results. Random slices need not agree.
module NIDExamples
using HomotopyContinuationCore, CertifiedPathTracking, MonodromyHomotopy, NumericalAlgebraicGeometry, Test

@testset "Breiding 1.1–1.2: direct and staged decomposition" begin
    @var x y z
    p = x * y - x^2 - z + 1
    q = x^4 + x^2 - y - 1
    F = [p * q * (x - 3) * (x - 5); p * q * (y - 3) * (y - 5); p * (z - 3) * (z - 5)]
    N = nid(F)
    sets = witness_sets(N)
    @test Dict(d => length(group) for (d, group) in sets) == Dict(0 => 8, 1 => 2, 2 => 1)
    regen = regeneration(F)
    @test Dict(dim(W) => degree(W) for W in regen) == Dict(0 => 8, 1 => 8, 2 => 2)
    dec = decompose(regen)
    staged = NumericalIrreducibleDecomposition(dec)
    for D in (N, staged)
        @test degrees(D) == Dict(0 => ones(Int, 8), 1 => [4, 4], 2 => [2])
    end
end

@testset "Breiding 2.6–2.9: operations on witness sets" begin
    @var x y
    f = x^2 + y^2 - 1
    W = witness_set(f; dim = 1)
    @test is_irreducible(W) === :undecided
    dec = decompose(W)
    W_irred = first(dec)
    @test is_irreducible(W_irred) === true

    @var x y z
    p = x * y - x^2 - z + 1
    W = witness_set(p; codim = 1)
    A = [1 0 0; 0 1 0]
    b = [1; 1]
    L = LinearSubspace(A, b)
    moved = witness_set(W, L)
    @test (dim(W), degree(W)) == (2, 2)
    @test (dim(moved), degree(moved)) == (2, 1)
    @test only(solutions(moved)) ≈ [1, 1, 1]

    q = x^4 + x^2 - y - 1
    W = witness_set([q; (z - 3) * (z - 5)]; codim = 2)
    @test (dim(W), degree(W)) == (1, 8)
    pt = randn(3)
    @test membership(pt, W) === false
    P = solutions(W)
    @test isequal(membership(P, W), trues(8))
    dec = decompose(W)
    W_irred = first(dec)
    members = membership(P, W_irred)
    @test length(members) == 8
    @test count(isequal(true), members) == count(isequal(false), members) == 4
    g = x^2 + y^2 + z^2 - 1
    cut = intersect(W, g)
    @test (dim(cut), degree(cut)) == (0, 16)
end

@testset "Breiding 5: equation order and input domains" begin
    @var x y
    f = System([(x - 1)^2; x - 1], variables = [x, y])
    W = only(regeneration(f; sorted = :randomized))
    @test (dim(W), degree(W)) == (1, 1)

    @var x[1:4]
    a = x[1]^2 + x[2]^2 + x[3]^2 + x[4]^2
    b = x[1]^3 + x[2]^3 + 2x[3]^3 + 3x[4]^3
    c = x[1]^4 + 2x[2]^4 + 4x[3]^4 - x[4]^4
    g = [a * c; b * c]
    @test degrees(nid(g)) == Dict(2 => [4], 1 => [6])

    @var x y z
    g = [x^2 + y^2 - z; x / (y - 1) + y + z - 1]
    @test degrees(nid(g)) == Dict(1 => [4])
end
end
