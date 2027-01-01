# Compare the box sweep and the tree with all pairs.
module CertificateBoxesTest
using HomotopyContinuation, Random, Test
const C = HomotopyContinuation.Certification
const D = HomotopyContinuation.ModelKit.CDisk
mk(k, x, r, u) = SolutionCertificate(k, true, false, 53, x, [D(z, r) for z in x], [D(z, u) for z in x])
function reference(cs)
    classes = collect(1:length(cs)); open = Tuple{Int, Int}[]
    for j in eachindex(cs), i in 1:(j - 1)
        r = C._certificate_relation(cs[i], cs[j])
        r === :same && C.uf_union!(classes, i, j)
        r === :undecided && push!(open, (i, j))
    end
    classes = [C.uf_find(classes, i) for i in eachindex(cs)]
    return classes, sort!(filter(p -> classes[p[1]] != classes[p[2]], open))
end
function points(kind, N, n, rng)
    kind == :random && return [randn(rng, ComplexF64, n) for _ in 1:N]
    kind == :real && return [ComplexF64.(randn(rng, n)) for _ in 1:N]
    kind == :sign && return [ComplexF64[(k >> (i - 1)) & 1 == 1 ? 1.0 : -1.0 for i in 1:n] for k in 0:(N - 1)]
    kind == :identical && return [ones(ComplexF64, n) for _ in 1:N]
    kind == :scales && return [randn(rng, ComplexF64, n) .* 10.0 .^ rand(rng, -12:12, n) for _ in 1:N]
    centers = [randn(rng, ComplexF64, n) for _ in 1:max(1, N ÷ 20)]
    return [centers[rand(rng, eachindex(centers))] .+ 10.0^rand(rng, -14:-8) .* randn(rng, ComplexF64, n) for _ in 1:N]
end
@testset "boxes against all pairs" begin
    for kind in (:random, :real, :sign, :identical, :scales, :clustered), (N, n) in ((2, 1), (33, 3), (400, 4), (1500, 11)), (r, u) in ((1.0e-12, 1.0e-9), (1.0e-9, 1.0e-9), (1.0e-2, 0.5))
        kind == :sign && N > 2^n && continue
        rng = Xoshiro(hash((kind, N, n)))
        xs = points(kind, N, n, rng)
        cs = [mk(k, x, r * 2.0^rand(rng, -3:3), u) for (k, x) in enumerate(xs)]
        ref = reference(cs)
        @test C.distinct_classes(cs) == ref
        let
            ids = Int32.(1:N)
            hits = Set((i, j) for j in 1:N for i in 1:(j - 1) if !C.disjoint(cs[i].enclosure, cs[j].enclosure))
            sweep, tree = C.overlapping_boxes(cs, ids, C.projection_scales(cs, ids, 2n)), C._tree_overlapping_boxes(cs, ids, 2n)
            @test allunique(sweep) && allunique(tree)
            @test issubset(hits, sweep) && issubset(hits, tree)
        end
        w = C.endpoint_weights(xs)
        est = [k % 50 == 0 ? C.NewtonEstimate(1.0, 1.0, 4.0) : C.NewtonEstimate(r * 2.0^rand(rng, -3:3), rand(rng, (1.0e-3, 1.0, 10.0)), 4.0) for k in 1:N]
        parent = collect(1:N); unsure = Tuple{Int, Int}[]
        for j in 1:N, i in 1:(j - 1)
            (C.is_converged(est[i]) && C.is_converged(est[j])) || continue
            d = maximum(k -> abs(xs[i][k] - xs[j][k]) / w[k], 1:n)
            distinct = d > est[i].r₋ + est[j].r₋
            same = d + est[i].r₋ <= est[j].r₊ || d + est[j].r₋ <= est[i].r₊
            same && !distinct && C.uf_union!(parent, i, j)
            !same && !distinct && push!(unsure, (i, j))
        end
        kind == :real && @test C.find_duplicates([real.(x) for x in xs], est; weights = w).cluster == C.find_duplicates(xs, est; weights = w).cluster
        got = C.find_duplicates(xs, est; weights = w)
        @test got.cluster == [C.uf_find(parent, i) for i in 1:N]
        @test sort(got.unsure) == sort(unsure)
        @test got.unconverged == [i for i in 1:N if !C.is_converged(est[i])]
        P = UniquePoints(xs[1], 1); new = Int[]
        for (k, x) in enumerate(xs)
            last(add!(P, x, k, 1.0e-7)) && push!(new, k)
        end
        kept = Int[]
        for k in 1:N
            any(i -> sqrt(sum(abs2, xs[i] .- xs[k])) <= 1.0e-7 || maximum(abs, xs[i] .- xs[k]) <= 1.0e-7, kept) || push!(kept, k)
        end
        kind in (:random, :sign, :identical) && @test new == kept
    end
end
end
