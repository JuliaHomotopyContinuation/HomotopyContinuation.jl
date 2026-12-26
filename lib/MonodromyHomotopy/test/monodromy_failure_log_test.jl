using HomotopyContinuationCore, CertifiedPathTracking, MonodromyHomotopy, Test

@testset "Monodromy failure log" begin
    @var x p
    @test_throws ArgumentError MonodromyOptions(failure_log = " ")
    mktempdir() do dir
        path = joinpath(dir, "bad.tsv")
        write(path, "unrelated data\n")
        @test_throws ArgumentError MonodromyHomotopy._init_failure_log(path)
        @test read(path, String) == "unrelated data\n"
    end

    # A one-step budget forces failures on regular paths. Resume a checkpoint
    # made with logging off, then check both file append and a change of path.
    for graph in (:K4, :petal)
        mktempdir() do dir
            n = graph == :petal ? 2 * HomotopyContinuationCore.BATCH_CHUNK + 1 : 5
            F = System([x^n - p], [x], [p])
            starts = [[cis((π / 2 + 2π * k) / n)] for k in 0:(n - 1)]
            opts = (;
                graph, seed = 41, workers = 3, checkpoints = MemoryCheckpoints(),
                options = TrackerOptions(max_steps = 1), tearing = :none,
                max_loops_no_progress = 6,
            )
            function advance(prev, path)
                initial = Ref(-1)
                result = monodromy_solve(
                    F, starts, [im]; opts..., failure_log = path,
                    stop_callback = (_, _, s) -> begin
                        initial[] < 0 && (initial[] = s.tracking_failures)
                        s.tracking_failures > prev
                    end
                )
                @test initial[] == prev
                @test result.statistics.tracking_failures > prev
                result.statistics.tracking_failures
            end
            path = joinpath(dir, "logs", "attempts.tsv")
            before = advance(0, nothing)
            @test !isfile(path)
            count1 = advance(before, path)
            count2 = advance(count1, path)
            lines = readlines(path)
            @test length(lines) == 1 + count2 - before
            header = split(first(lines), '\t')
            for line in lines[2:end]
                fields = split(line, '\t')
                @test length(fields) == length(header)
                row = Dict(zip(header, fields))
                @test row["stage"] == "tracking"
                @test row["status"] == "max_steps"
                @test row["leg"] == "1"
                @test row["route"] in (graph == :petal ? ("petal",) : ("forward", "backward"))
                @test parse(Int, row["start_orbit"]) in 1:n
                @test parse(Float64, row["jacobian_cond_2"]) ≈ 1
                @test 0 <= parse(Float64, row["t"]) < 1
                @test !isempty(row["scale"])
                z(key) = complex(parse.(Float64, split(row[key], ','))...)
                @test z("x_start")^n ≈ z("p_start")
                @test z("p_stop") ≈ z("p_start") + parse(Float64, row["t"]) *
                    (z("p_target") - z("p_start"))
                @test isapprox(
                    abs(z("x_stop")^n - z("p_stop")),
                    parse(Float64, row["residual_inf"]); atol = 1.0e-11
                )
            end
            other = joinpath(dir, "second.tsv")
            count3 = advance(count2, other)
            @test length(readlines(other)) == 1 + count3 - count2
            @test readlines(path) == lines
        end
    end
end
