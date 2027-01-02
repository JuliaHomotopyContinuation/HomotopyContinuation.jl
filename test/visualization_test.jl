using Test
using HomotopyContinuation
const Vis = HomotopyContinuation.Visualization

labels(S) = [l.label for l in S.layers]
# distance of the drawn points from a variety, given by a function that vanishes on it
vertices(S) = [v for l in S.layers for line in l.lines for v in line]
mesh(S) = [v for l in S.layers for v in l.vertices]

@testset "Visualization" begin
    @var x y z

    @testset "curves and surfaces" begin
        S = visualize((x^2 + y^2 - 4) * (x - y)^2)
        @test length(S.axes) == 2
        @test sort(labels(S)) == ["degree 1, multiplicity 2", "degree 2, multiplicity 1"]
        circle = S.layers[findfirst(==("degree 2, multiplicity 1"), labels(S))]
        @test all(p -> abs(hypot(p...) - 2) < 1.0e-2, reduce(vcat, circle.lines))

        # the same seed gives the same picture
        F = (x^2 + y^2 - 4)^2 * (y - x^2 / 2)
        @test labels(visualize(F)) == labels(visualize(F))

        S = visualize(System([x^2 + y^2 - 1, z - x], [x, y, z]))
        @test !isempty(vertices(S))
        @test all(p -> abs(p[1]^2 + p[2]^2 - 1) < 1.0e-6 && abs(p[3] - p[1]) < 1.0e-6, vertices(S))

        S = visualize(x^2 + y^2 + z^2 - 4; resolution = 24)
        @test !isempty(mesh(S))
        @test all(p -> abs(hypot(p...) - 2) < 0.1, mesh(S))

        # a component without real points of full dimension
        S = @test_logs (:warn,) match_mode = :any visualize(x^2 + y^2)
        @test isempty(S.layers)
    end

    @testset "thickening" begin
        F = System([x^2, x * y, y^2], [x, y, z])
        @test isempty(mesh(visualize(F)))
        S = visualize(F; thicken = true)
        # a round tube around the z-axis
        @test maximum(p -> abs(p[1]), mesh(S)) ≈ maximum(p -> abs(p[2]), mesh(S)) rtol = 0.05
        # a band in the x-direction
        S = visualize(System([x^2, y], [x, y, z]); thicken = true)
        @test maximum(p -> abs(p[1]), mesh(S)) > 0.1
        @test maximum(p -> abs(p[2]), mesh(S)) < 1.0e-6

        S = visualize((x^2 + y^2 - 4)^3; thicken = true)
        @test only(S.layers).shell ≈ 2 * 3 / 25
    end

    @testset "points" begin
        S = visualize([[1.0, 2.0], [-1.0, 0.5], [1im, 0]])
        @test only(S.layers).points == [[1.0, 2.0], [-1.0, 0.5]]
        F = System([x^2 + y^2 - 4, y - x], [x, y])
        R = solve(F; show_progress = false)
        @test length(only(visualize(R).layers).points) == 2
        @test length(only(visualize(certify(F, R; show_progress = false)).layers).points) == 2
        E = ed_critical_points(System([x^2 / 4 + y^2 - 1], [x, y]), [0.5, 0.3]; show_progress = false)
        @test "normals" in labels(visualize(E))
    end

    @testset "local algebra and local branches" begin
        S = visualize(local_algebra(System([x^2, x * y, y^2], [x, y]), [0, 0]))
        @test !isempty(S.layers)
        cusp = local_branches(System([y^2 - x^3], [x, y]), [0, 0]; radius = 1.0e-3, neighborhood = 0.1)
        S = visualize(cusp)
        @test labels(S) == ["branch 1 (winding number 2)", ""]
        @test_throws ArgumentError visualize(cusp, x - y)
    end

    @testset "Newton polytopes and mixed cells" begin
        F = System([1 + x^3 + y^2 + x * y, 1 + x^2 * y + y^3 + x], [x, y])
        S = visualize(F; newton = true)
        @test length(S.layers) == 2
        S = visualize(F; mixed_cells = true)
        volumes = [parse(Int, only(l.labels)[2]) for l in S.layers if !isempty(l.labels)]
        @test sum(volumes) == mixed_volume(F)
    end

    @testset "options and HTML" begin
        S = visualize(y - x^2; colors = :red, linewidth = 5, axes = false, legend = false)
        @test S.bare
        @test S.style.colors == ["red"]
        @test S.style.linewidth == 5
        path = save_html(joinpath(mktempdir(), "picture.html"), S; title = "</script>", background = "black")
        html = read(path, String)
        @test startswith(html, "<!DOCTYPE html>")
        @test !occursin("__DATA__", html)
        @test occursin("\"background\":\"black\"", html)
        @test count("</script>", html) == 1
        dark = read(save_html(path, S; theme = :dark), String)
        @test occursin("\"theme\":\"dark\"", dark)
        # the colors come from style.css, for the light and the dark theme
        @test !occursin("__STYLE__", dark) && !occursin("__THEMES__", dark)
        @test occursin("prefers-color-scheme:dark", dark)
        @test_throws ArgumentError save_html(path, S; theme = :blue)
        @test_throws ArgumentError visualize(y - x^2; colour = :red)
        @test_throws ArgumentError save_html(path, S; width = 2)
        @test_throws ArgumentError visualize(x + y + z + x^0, x - y)
    end
end
