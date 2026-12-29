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
using HomotopyContinuation.StartSystems:
    MultiHomogeneousStartSolutionsIterator, TotalDegreeStartSolutionsIterator
using HomotopyContinuation.PolyhedralHomotopy: PolyhedralStartSolutionsIterator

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

        # Multi-homogeneous and polyhedral start iterators also stream lazily
        # without scaling per-step allocations with the number of start paths.
        alloc_ss_next(ss, st) = @allocated iterate(ss, st)
        function lazy_start_costs(G; kw...)
            ri = solve(
                G;
                seed = UInt32(1), threading = false, show_progress = false, iterator_only = true,
                kw...,
            )
            ss = start_solutions(ri)
            _, st = iterate(ss)
            next_ss = alloc_ss_next(ss, st)
            first_ri = alloc_iterate_first(ri)
            return ss, length(ss), next_ss, first_ri
        end

        @var u[1:2] v[1:2]
        mh_sys(d) = System(
            [
                u[1]^d * v[1] + 2 * u[2]^d * v[2] + u[1] + v[2] - 1,
                u[1]^d * v[2] - u[2]^d * v[1] + 3 * u[2] - v[1] + 2,
                u[1] * v[1]^d + u[2] - v[1] - 1,
                u[2] * v[2]^d + v[2] - u[2] - 2,
            ],
            vcat(u, v),
        )
        lazy_start_costs(mh_sys(1); start_system = :auto, variable_groups = [collect(u), collect(v)])
        lazy_start_costs(mh_sys(2); start_system = :auto, variable_groups = [collect(u), collect(v)])
        ss_mh1, nmh1, mh_n1, mh_ri1 = lazy_start_costs(
            mh_sys(1); start_system = :auto, variable_groups = [collect(u), collect(v)]
        )
        ss_mh2, nmh2, mh_n2, mh_ri2 = lazy_start_costs(
            mh_sys(2); start_system = :auto, variable_groups = [collect(u), collect(v)]
        )
        @test ss_mh1 isa MultiHomogeneousStartSolutionsIterator
        @test ss_mh2 isa MultiHomogeneousStartSolutionsIterator
        @test nmh2 > 3 * nmh1
        @test mh_n2 <= mh_n1 + 1024
        @test mh_ri2 < 2 * mh_ri1

        lazy_start_costs(chain(2); start_system = :polyhedral)
        lazy_start_costs(chain(3); start_system = :polyhedral)
        ss_p1, np1, p_n1, p_ri1 = lazy_start_costs(chain(2); start_system = :polyhedral)
        ss_p2, np2, p_n2, p_ri2 = lazy_start_costs(chain(3); start_system = :polyhedral)
        @test ss_p1 isa PolyhedralStartSolutionsIterator
        @test ss_p2 isa PolyhedralStartSolutionsIterator
        @test np2 > 3 * np1
        @test p_n2 <= p_n1 + 1024
        @test p_ri2 < 2 * p_ri1
    end
end
