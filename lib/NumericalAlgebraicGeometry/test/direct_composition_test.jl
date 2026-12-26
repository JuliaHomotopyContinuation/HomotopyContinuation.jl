module DirectCompositionTests

using Test, HomotopyContinuationCore, CertifiedPathTracking, MonodromyHomotopy, NumericalAlgebraicGeometry
const HC = HomotopyContinuationCore

@testset "Certify square witnesses from the full slice" begin
    @var x y z
    F = System([(x - 1) * (x + 1), (y - 1) * (y + 1), (x - 1) * (x + 1) * (y - 1)], [x, y, z])
    L = LinearSubspace([0 0 1], [1])
    spec = HomotopyContinuationCore.Slices._row_scale_spec(F, L)
    Q, projection = NumericalAlgebraicGeometry._witness_projection(F, L, false)
    @test !isnothing(projection)
    xs = [ComplexF64[a, b, 1] for (a, b) in ((1, 1), (1, -1), (-1, 1), (-1, -1), (1, 1))]
    ref = certify(HomotopyContinuationCore.Slices._evaluator(NumericalAlgebraicGeometry._witness_square(F, L, false)), xs; workers = 1)
    for workers in (1, 2)
        C = NumericalAlgebraicGeometry._certify_witnesses(spec, Q, xs; workers, projection)
        @test !haskey(Q.solver_cache, :evaluator)
        @test ncertified(C) == 5 && ndistinct_certified(C) == 4 && distinctness_proven(C)
        @test C.classes == ref.classes == [1, 2, 3, 4, 1]
        @test all(
            HomotopyContinuationCore.Certification._certificate_relation(a, b) === :same
                for (a, b) in zip(certificates(C), certificates(ref))
        )
        @test [c.candidate for c in certificates(C)] == xs
    end
    # Decomposition checks the public points again. A different fixed system
    # cannot use the projection, even if it shares a root with the support.
    W = NumericalAlgebraicGeometry._checked_set(F, F, L, xs[1:4]; square = Q)
    @test solutions(W) == xs[1:4]
    @test !haskey(Q.solver_cache, :evaluator)
    @test_throws ArgumentError NumericalAlgebraicGeometry._checked_set(F, F, L, [ComplexF64[2, 1, 1]]; square = Q)
    other = System([x - 1, y - 1, z - 1], [x, y, z])
    V = NumericalAlgebraicGeometry._checked_set(F, F, L, xs[1:1]; square = other)
    @test solutions(V) == xs[1:1]
    @test haskey(other.solver_cache, :evaluator)

    # Later requests for the fixed system still have the original equations.
    @test ncertified(certify(HomotopyContinuationCore.Slices._evaluator(Q), xs)) == length(xs)
    cc = HomotopyContinuationCore.certify_cache(spec.interp)
    @test is_certified(HomotopyContinuationCore.Certification._projected_certificate!(cc, first(xs), spec.p, projection.R, 1, false))
    @test first(
        HomotopyContinuationCore.Certification.ball_krawczyk!(
            cc, first(xs), spec.p, false;
            residual = :double_double, S = projection.R
        )
    )

    # The interval check must use the original rows only, even on a different slice.
    shifted = HomotopyContinuationCore.Slices._row_scale_spec(F, LinearSubspace([0 0 1], [2]))
    @test NumericalAlgebraicGeometry._interval_excludes_zero(F, certificates(ref); slice = shifted) ==
        NumericalAlgebraicGeometry._interval_excludes_zero(F, certificates(ref)) == falses(5)

    # A point that needs a Newton correction retries the entire set.
    B, P = NumericalAlgebraicGeometry._witness_projection(F, L, false)
    perturbed = [xs[1], ComplexF64[1.0001, -1, 1]]
    C = NumericalAlgebraicGeometry._certify_witnesses(spec, B, perturbed; workers = 2, projection = P)
    @test haskey(B.solver_cache, :evaluator)
    @test ndistinct_certified(C) == 2 && distinctness_proven(C)
    @test last(certificates(C)).candidate == last(perturbed)

    # Do not project when folding coefficients rounds the fixed polynomial.
    _, folded = NumericalAlgebraicGeometry._witness_projection(System([x, y, 0.1x], [x, y, z]), L, false)
    @test isnothing(folded)
    @test NumericalAlgebraicGeometry._witness_projection(F, L, true) == (nothing, nothing)

    # A root of the projected equations alone must fail the full checks.
    G = System([x, y, z], [x, y, z])
    K = LinearSubspace([0 0 1], [1.0e-9])
    _, P = NumericalAlgebraicGeometry._witness_projection(G, K, false)
    q = ComplexF64[-P.R[1, 3], -P.R[2, 3], 1] .* 1.0e-9
    s = HomotopyContinuationCore.Slices._row_scale_spec(G, K)
    excess = HomotopyContinuationCore._projected_certificates(s.interp, s.p, P.R, [q], 1)
    @test ncertified(excess) == 1
    @test NumericalAlgebraicGeometry._interval_excludes_zero(G, certificates(excess); slice = s) ==
        NumericalAlgebraicGeometry._interval_excludes_zero(G, certificates(excess)) == trues(1)
    reports = NamedTuple[]
    W = NumericalAlgebraicGeometry._collect_cut!(reports, G, G, K, [q], false; certify_overdetermined = false)
    @test isempty(solutions(W))
    @test only(reports).excess_dd == 1
end

end
