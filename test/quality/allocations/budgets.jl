# Allocation and streaming budgets for parameter retargeting, reusable solvers,
# parameter sweeps, and `ResultIterator`.
#
# Every measurement runs inside a typed function after warmup so testset-scope
# boxing is not charged to the measured call. Each budget is a property (exact
# zero or a relative comparison within the same run), never a hard-coded byte count.

using Test
using Random: MersenneTwister, randn
using HomotopyContinuation
using HomotopyContinuation.HCCore: retarget_homotopy!, set_segment!
using HomotopyContinuation.StartSystems: TotalDegreeStartSolutionsIterator

alloc_retarget(H, p, q) = @allocated retarget_homotopy!(H, p, q)
alloc_segment(seg, H, t0, t1) = @allocated set_segment!(seg, H, t0, t1)
alloc_solver_solve(S, starts, q) =
    @allocated solve(S, starts; target_parameters = q, show_progress = false)
alloc_sweep(F, starts, p0, qs) = @allocated solve(
    F, starts;
    start_parameters = p0, target_parameters = qs,
    threading = false, show_progress = false,
)
alloc_iterate_first(ri) = @allocated iterate(ri)
alloc_iterate_next(ri, st) = @allocated iterate(ri, st)

@testset "Retargeting, sweep-step, reusable solver, and ResultIterator budgets" begin
    @var x y p_a p_b p_c
    F = System(
        [x^2 + y^2 - p_a, p_b * x + p_c * y - 1],
        [x, y], [p_a, p_b, p_c],
    )
    rng = MersenneTwister(0x2401)
    p0 = randn(rng, ComplexF64, 3)
    p1 = randn(rng, ComplexF64, 3)
    p2 = randn(rng, ComplexF64, 3)
    starts = solutions(
        solve(
            fix_parameters(F, p0);
            start_system = :total_degree, seed = UInt32(1), threading = false, show_progress = false,
        )
    )
    x0 = starts[1]

    @testset "Parameter homotopy retargeting (zero allocations)" begin
        IS = InterpretedSystem(F)
        H = ParameterHomotopy(IS, p0, p1)
        T = Tracker(H)

        alloc_retarget(H, p0, p2)
        alloc_segment(T.seg, T.homotopy, 1.0, 0.0)

        @test alloc_retarget(H, p0, p2) == 0
        @test alloc_segment(T.seg, T.homotopy, 1.0, 0.0) == 0
    end

    @testset "Parameter sweep marginal per-target allocation budget" begin
        qs1 = [p1]
        qs10 = [randn(rng, ComplexF64, 3) for _ in 1:10]

        alloc_sweep(F, starts, p0, qs1)
        alloc_sweep(F, starts, p0, qs10)

        a1 = alloc_sweep(F, starts, p0, qs1)
        a10 = alloc_sweep(F, starts, p0, qs10)
        marginal = div(a10 - a1, 9)
        # Rebuilding the solver per target would cost at least the single-target setup.
        @test 0 <= marginal < a1 - marginal
    end

    @testset "Reusable Solver avoids cold-setup allocations" begin
        S = Solver(F; start_parameters = p0, target_parameters = p1, threading = false)
        alloc_solver_solve(S, starts, p1)
        alloc_sweep(F, starts, p0, [p1])

        a_reuse = alloc_solver_solve(S, starts, p2)
        a_cold = alloc_sweep(F, starts, p0, [p2])
        @test a_reuse < div(a_cold, 4)
    end

    @testset "ResultIterator streaming and lazy start generation" begin
        starts4 = [copy(x0) for _ in 1:4]
        starts128 = [copy(x0) for _ in 1:128]

        ri_warm = solve(
            F, starts4;
            start_parameters = p0, target_parameters = p1,
            threading = false, show_progress = false, iterator_only = true,
        )
        alloc_iterate_first(ri_warm)
        _, st_warm = iterate(ri_warm)
        alloc_iterate_next(ri_warm, st_warm)

        ri4 = solve(
            F, starts4;
            start_parameters = p0, target_parameters = p1,
            threading = false, show_progress = false, iterator_only = true,
        )
        ri128 = solve(
            F, starts128;
            start_parameters = p0, target_parameters = p1,
            threading = false, show_progress = false, iterator_only = true,
        )

        # Streaming cost per result does not grow with the number of start paths.
        @test alloc_iterate_first(ri128) == alloc_iterate_first(ri4)

        _, st4 = iterate(ri4)
        _, st128 = iterate(ri128)
        @test alloc_iterate_next(ri128, st128) == alloc_iterate_next(ri4, st4)

        # Total-degree start solutions are generated lazily: 81 Bezout paths do not
        # multiply per-result cost over 16 Bezout paths.
        @var z[1:4]
        chain(d) = System(
            [z[1]^d + z[2] - 1, z[2]^d + z[3] - 2, z[3]^d + z[4] - 3, z[4]^d + z[1] - 4],
            collect(z),
        )
        alloc_td_setup(G) = @allocated solve(
            G;
            start_system = :total_degree, seed = UInt32(1), threading = false, show_progress = false, iterator_only = true,
        )
        function td_costs(G)
            setup_alloc = alloc_td_setup(G)
            ri = solve(
                G;
                start_system = :total_degree, seed = UInt32(1), threading = false, show_progress = false, iterator_only = true,
            )
            @test start_solutions(ri) isa TotalDegreeStartSolutionsIterator
            first_alloc = alloc_iterate_first(ri)
            _, st = iterate(ri)
            next1 = alloc_iterate_next(ri, st)
            _, st = iterate(ri, st)
            next2 = alloc_iterate_next(ri, st)
            return length(ri), setup_alloc, first_alloc, next1, next2
        end
        td_costs(chain(2))
        td_costs(chain(3))
        n16, setup16, first16, next16, step16 = td_costs(chain(2))
        n81, setup81, first81, next81, step81 = td_costs(chain(3))
        @test (n16, n81) == (16, 81)
        @test setup81 < 2 * setup16
        @test first81 < 2 * first16
        @test next81 < 2 * next16
        @test step81 < 2 * step16
    end
end
