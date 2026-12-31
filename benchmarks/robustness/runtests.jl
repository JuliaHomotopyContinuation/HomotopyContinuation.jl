using Test
include("compare.jl")
BLAS.set_num_threads(1)

@testset "Certified tracking reference" begin
    golden = Dict{Tuple{String, Int}, Vector{ComplexF64}}()
    inputs = Dict{String, String}()
    for line in Iterators.drop(eachline(joinpath(@__DIR__, "golden.tsv")), 1)
        fields = split(line, '\t')
        @test fields[4] == "certified"
        @test get!(inputs, fields[1], fields[3]) == fields[3]
        coords = [ComplexF64(parse.(Float64, split(pair, ','))...) for pair in split(last(fields))]
        golden[(fields[1], parse(Int, fields[2]))] = coords
    end
    mktempdir() do dir
        eachcase(nothing, 64) do d, ids
            ref = generate(dir, d, ids)
            @test ref.key == inputs[d.name]
            ws = HC.CertifiedPathTracking.CertifiedTrackerWorkspace(HC.CertifiedPathTracking._prepare_certified_problem(d.F))
            boxes = validate_reference(ws, d, ids, ref)
            @test all(p -> p.certified, ref.paths)
            @test length(boxes) == length(ids)
            for i in ids
                target = pop!(golden, (d.name, i))
                @test distance(target, d.target[i]) < 1.0e-12
                candidate = point_box(ws, target, d.p₁)
                @test classify(boxes[i], candidate, target) == :match
                # A permutation preserves every residual and the complete set of roots.
                j = mod1(i + 1, length(ids))
                @test classify(boxes[j], candidate, target) == :wrong_root
            end
            @test_throws ErrorException generate(dir, merge(d, (; start = reverse(d.start))), ids)
            @test_throws ErrorException generate(dir, merge(d, (; p₁ = d.p₀)), ids)
            invalid = merge(ref, (; paths = reverse(ref.paths)))
            @test_throws ErrorException validate_reference(ws, d, ids, invalid)
        end
        @test isempty(golden)
        d = first(examples())
        ref = generate(joinpath(dir, "limited"), d, [1, 2]; max_steps = 1)
        @test all(p -> !p.certified, ref.paths)
        ws = HC.CertifiedPathTracking.CertifiedTrackerWorkspace(HC.CertifiedPathTracking._prepare_certified_problem(d.F))
        @test_throws ErrorException validate_reference(ws, d, [1, 2], ref)
    end
end

@testset "Classification does not use a distance to identify a root" begin
    box(x, r) = CertifiedBox(ComplexF64[x], [r], [1.5r])
    a, b = box(1, 1.0e-14), box(1 + 1.0e-11, 1.0e-14)
    @test distance(a.center, b.center) < REPORT_TOL
    @test classify(a, b, b.center) == :wrong_root
    @test classify(a, nothing, a.center) == :unproven
    @test classify(a, a, ComplexF64[4]) == :inaccurate
    @test classify(box(0, 1.0), box(1, 1.0), ComplexF64[1]) == :unresolved
end
