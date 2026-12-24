# Self-contained first-use workload for the TTFX pull-request check. It runs
# after `using HomotopyContinuation` and uses only the stable umbrella API so
# the same script executes cleanly against both `main` and the PR branch.
using HomotopyContinuation

let
    @var x y a b
    F = System([x^2 + y - 1, x * y - 0.5], [x, y])
    solve(F; start_system = :total_degree, seed = UInt32(0x1234), threading = false, show_progress = false)
    solve(F; start_system = :polyhedral, seed = UInt32(0x1234), threading = false, show_progress = false)

    Fp = System([x^2 - a, x * y - a + b], [x, y], [a, b])
    solve(
        Fp, [[1.0, 1.0]];
        start_parameters = [1.0, 0.0],
        target_parameters = [2.0, 4.0],
        seed = UInt32(0x1234), threading = false, show_progress = false,
    )
end
