module ProgressRenderTests
using Test, HomotopyContinuation

@testset "Terminal progress estimates and bounds" begin
    batch(t, n; stage = :tracking, total = 100, leg = 1) =
        (; kind = :batch, elapsed = Float64(t), stage, done = n, total, leg, legs = 1)
    target(t, n; expected = 100, expected_orbits = nothing, stagnant = 0) =
        (;
        kind = :discovery, elapsed = Float64(t), solutions = n, orbits = n ÷ 2,
        expected, expected_orbits, stagnant,
    )
    trace(t, n; resumed = false) =
        (; kind = :loop, elapsed = Float64(t), verified = n, total = 10, resumed)
    estimate = HomotopyContinuation.Progress._ProgressEstimate()
    function remaining(e)
        HomotopyContinuation.Progress._update_estimate!(estimate, e)
        estimate.seconds
    end
    @testset "Timing boundaries" begin
        @test isnothing(remaining(batch(10, 0)))
        @test remaining(batch(15, 25)) == 15
        @test remaining(batch(30, 100)) == 0
        @test isnothing(remaining(batch(31, 0; stage = :endgame)))
        @test remaining(batch(51, 50; stage = :endgame)) == 20
        @test isnothing(remaining((; kind = :checkpoint, source = :reused)))
        @test isnothing(remaining(batch(52, 80; stage = :endgame)))
        @test remaining(batch(53, 90; stage = :endgame)) == 1
        @test isnothing(remaining(batch(54, 0; stage = :u_regeneration)))
        @test remaining(batch(64, 20; stage = :u_regeneration)) == 40
        @test remaining(batch(65, 0)) == 40 # nested solve
        @test remaining(batch(66, 100)) == 40
        @test remaining(batch(84, 50; stage = :u_regeneration)) == 30
        @test isnothing(remaining(batch(85, 0; stage = :u_regeneration, leg = 2)))
        @test isnothing(remaining(target(90, 60))) # seed or resumed solutions
        @test remaining(target(95, 70)) == 15
        @test isnothing(remaining(target(100, 70; stagnant = 1)))
        @test isnothing(remaining(target(105, 80; expected = nothing)))
        remaining((; kind = :start))
        @test isnothing(remaining(target(110, 20; expected_orbits = 40)))
        @test remaining(target(114, 40; expected_orbits = 40)) == 8
        @test isnothing(remaining(trace(120, 4; resumed = true)))
        @test remaining(trace(126, 6)) == 12
        @test isnothing(remaining(trace(128, 6)))
        @test isnothing(remaining(trace(130, 3)))
        @test isnothing(remaining((; kind = :finish)))
        @test estimate.scope === :none
    end

    @testset "Counter and text overflow" begin
        n = typemax(Int)
        @test HomotopyContinuation.Progress._progress_units(n - 1, n, 100) == 99
        @test HomotopyContinuation.Progress._progress_units(n, n, 100) == 100
        @test HomotopyContinuation.Progress._progress_units(n, 1, 16) == 16
        @test HomotopyContinuation.Progress._progress_units(0, 0, 16) == 0
        @test startswith(HomotopyContinuation.Progress._meter(n, n, 80), "━"^16)
        @test occursin("paths/s", HomotopyContinuation.Progress.throughput(n, 0.1, "paths"))
        @test HomotopyContinuation.Progress._eta_text((; eta_scope = :phase, eta_seconds = 3599.8)) == "Phase ETA 1:00:00"
        @test HomotopyContinuation.Progress._eta_text((; eta_scope = :leg, eta_seconds = 0.2)) == "Leg ETA <1s"
        @test HomotopyContinuation.Progress._eta_text((; eta_scope = :target, eta_seconds = 1.0e30)) == "Target ETA >999d"
        @test HomotopyContinuation.Progress._eta_text((; eta_scope = :target, eta_seconds = nothing)) == "Target ETA --:--"
        @test HomotopyContinuation.Progress._eta_text((; eta_scope = :phase, eta_seconds = 42.0), 14) == "ETA 00:42"
        @test HomotopyContinuation.Progress._eta_text((; eta_scope = :phase, eta_seconds = 42.0), 6) == "00:42"
        @test HomotopyContinuation.Progress._clip_progress("界aβ文字", 4) == "界a…"
        @test HomotopyContinuation.Progress._clip_progress("a\u0301bb", 2) == "a\u0301…"
        @test HomotopyContinuation.Progress._clip_progress("界面", 1) == "…"
        @test HomotopyContinuation.Progress._clip_progress("a\nb\e", 4) == "a b "
        @test HomotopyContinuation.Progress.size_summary(fill(2, 10000)) == "10000 of size 2"
    end

    @testset "Resize, clipping and final status" begin
        buffer = IOBuffer()
        output(h, w) = TerminalProgress(
            IOContext(buffer, :displaysize => (h, w));
            live = true, color = true, interval = 0
        )
        panel = HomotopyContinuation.Progress.Panel(output(24, 80))
        panel.mode = :solve
        panel.method = "solve"
        function frame(h, w, event)
            panel.output = output(h, w)
            HomotopyContinuation.Progress._display_progress!(panel, (; event..., eta_scope = :phase, eta_seconds = 10.0))
            String(take!(buffer))
        end
        clean(s) = replace(s, r"\e\[[0-9;]*[AKm]|\r" => "")
        @test occursin("33/100  33%  ETA: 0:00:10", frame(24, 80, batch(5, 33)))
        @test occursin("\e[1A", frame(24, 80, batch(6, 40)))
        nested = (; batch(7, 0)..., eta_scope = :leg, eta_seconds = 30.0)
        HomotopyContinuation.Progress._display_progress!(panel, nested)
        @test isempty(take!(buffer))
        for (h, w) in ((4, 36), (2, 18), (1, 1), (0, 0), (12, 2), (25, 99), (5, 40))
            text = frame(h, w, batch(8, typemax(Int) - 1; total = typemax(Int)))
            @test !occursin("\e[1A", text)
            rows = readlines(IOBuffer(clean(text)))
            @test length(rows) <= max(h - 1, 0)
            @test all(row -> textwidth(row) < w, rows)
        end
        stopped = frame(3, 18, (; kind = :stopped, elapsed = 11.0, error = :InterruptException))
        @test occursin("Stopped", stopped) && !occursin("ETA", stopped)
        panel = HomotopyContinuation.Progress.Panel(output(10, 36))
        frame(
            10, 36, (;
                kind = :partition, elapsed = 12.0, dimension = 1,
                total = 1, step = 1, count = 100,
            )
        )
        # A new report for a dimension replaces its previous row.
        for d in 1:100
            rows = split(
                clean(
                    frame(
                        10, 36, (;
                            kind = :components, elapsed = 15.0,
                            dimension = 1, degrees = fill(2, d), tested = true, passed = false,
                        )
                    )
                ), '\n'
            )
            @test all(s -> textwidth(s) < 36, rows)
        end
        @test only(panel.degrees) == (1 => fill(2, 100))
        @test panel.warning && panel.decomposition_status == "trace test unresolved"
    end
end
end
