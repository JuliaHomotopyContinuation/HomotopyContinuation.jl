using HomotopyContinuation
using Test

const P = HomotopyContinuation.Printing

P.@named_result _TestNamedResult

@testset "Printing" begin
    @testset "Pluralization and headers" begin
        @test P._plural("point", 1) == "point"
        @test P._plural("point", 0) == "points"
        @test P._plural("point", 3) == "points"
        @test P._plural("box", 2) == "boxes"
        @test P._plural("branch", 2) == "branches"
        @test P._plural("class", 2) == "classes"

        h = sprint(P._print_header, "Summary")
        @test h == "Summary\n=======\n"
    end

    @testset "Warnings (plain and colored)" begin
        plain = sprint(P._print_warning, " • Watch out")
        @test plain == " • Watch out"

        colored = sprint(io -> P._print_warning(IOContext(io, :color => true), " • Watch out"))
        @test occursin("•", colored)
        @test occursin("Watch out", colored)
        @test occursin("\e[", colored)

        colored_no_bullet = sprint(io -> P._print_warning(IOContext(io, :color => true), "Warning"))
        @test occursin("Warning", colored_no_bullet)
        @test occursin("\e[", colored_no_bullet)

        ln = sprint(P._println_warning, "Notice")
        @test ln == "Notice\n"
    end

    @testset "Field formatting and label-value blocks" begin
        s = sprint(P._print_fieldname, :tol, 1.23456789)
        @test s == " • tol → 1.2346\n"
        @test sprint(P._print_fieldname, :empty, nothing) == ""
        @test sprint(P._print_steps, 10, 2) == " • steps (accepted / rejected) → 10 / 2\n"

        nt = (a = 1, b = nothing, c = "ok")
        blk = sprint(io -> P._print_fieldnames(io, nt; title = "Demo"))
        @test occursin("Demo:\n", blk)
        @test occursin(" • a → 1\n", blk)
        @test !occursin(" • b →", blk)
        @test occursin(" • c → ok\n", blk)

        lv = P._label_value_lines([:a => 1, :longer => 2]; indent = 2)
        @test lv == ["       a: 1", "  longer: 2"]
        @test isempty(P._label_value_lines(Pair{Symbol, Int}[]))

        @test sprint(io -> P._print_block(io2 -> println(io2, "line1\n"), io)) == "line1"
    end

    @testset "Box table alignment and highlight" begin
        tbl = sprint(
            io -> P._box_table(
                io, ["Name", "Val"], [["a", 1], ["bb", 200]];
                align = [:left, :right],
            ),
        )
        @test startswith(tbl, "╭")
        @test endswith(tbl, "╯")
        @test occursin("│ a    │   1 │", tbl)
        @test occursin("│ bb   │ 200 │", tbl)

        tbl_col = sprint(
            io -> P._box_table(
                IOContext(io, :color => true), ["K"], [["ok"]];
                align = :center, highlight = (i, j) -> :green,
            ),
        )
        @test occursin("\e[", tbl_col)
        @test occursin("ok", tbl_col)
    end

    @testset "NamedResult interface" begin
        r1 = _TestNamedResult((x = 1, y = 2))
        r2 = _TestNamedResult((x = 1, y = 2))
        r3 = _TestNamedResult((x = 1, y = 3))

        @test _TestNamedResult(nothing) === nothing
        @test _TestNamedResult(r1) == r1
        @test r1.x == 1 && r1.y == 2
        @test r1[1] == 1 && r1[:y] == 2
        @test hasproperty(r1, :x) && !hasproperty(r1, :z)
        @test propertynames(r1) == (:x, :y)
        @test haskey(r1, :x) && get(r1, :z, 9) == 9
        @test keys(r1) == (:x, :y) && values(r1) == (1, 2)
        @test length(r1) == 2 && collect(r1) == [1, 2]
        @test collect(pairs(r1)) == [:x => 1, :y => 2]
        @test NamedTuple(r1) == (x = 1, y = 2)
        @test merge((z = 0,), r1) == (z = 0, x = 1, y = 2)
        @test merge(r1, (z = 3,)) == (x = 1, y = 2, z = 3)
        @test r1 == r2 && isequal(r1, r2) && hash(r1) == hash(r2)
        @test r1 != r3
    end

    @testset "Points, previews, lists, and compact numbers" begin
        @test P._count_string(1, "root") == "1 root"
        @test P._count_string(3, "root") == "3 roots"
        @test P._size_string(zeros(2, 3)) == "2×3 matrix"

        @test P._point_string([1.0 + 0.0im, 0.0 + 2.0im, 1.0 - 3.0im]) == "[1.0, 2.0im, 1.0 - 3.0im]"
        @test occursin("…", P._point_string(collect(1.0:8.0); maxlen = 3))

        wide = IOContext(IOBuffer(), :displaysize => (24, 80))
        narrow = IOContext(IOBuffer(), :displaysize => (24, 14))
        tiny = IOContext(IOBuffer(), :displaysize => (24, 2))
        @test P._point_preview(wide, [1.0, 2.0]; prefix = "p: ") == "p: [1.0, 2.0]"
        @test occursin("…", P._point_preview(narrow, [1.234567, 2.345678, 3.456789]; prefix = " • x → "))
        @test P._point_preview(tiny, [1.0, 2.0]) == "…"

        c_short = sprint(io -> P._print_coordinates(IOContext(io, :displaysize => (24, 80)), "x", [1.0, 2.0], "solution(r)"))
        @test c_short == " • x → [1.0, 2.0]\n"
        c_long = sprint(io -> P._print_coordinates(IOContext(io, :displaysize => (24, 80)), "x", [1.0, 2.0, 3.0, 4.0], "solution(r)"))
        @test occursin("4 coordinates", c_long)
        @test occursin("solution(r)", c_long)

        pts = sprint(io -> P._print_points(io, [[Float64(i)] for i in 1:7]; max = 2))
        @test occursin("⋮ (5 more)", pts)

        @test P._short_list(1:5; max = 3) == "1, 2, 3, …"

        @test P._num(0.0) == "0"
        @test P._num(NaN) == "NaN"
        @test P._num(Inf) == "Inf"
        @test P._num(1.0e250) == "∞"
        @test P._num(0.01234) == "0.0123"
        @test P._num(1.42e-12) == "1.42e-12"
        @test P._num(:sym) == "sym"
    end
end
