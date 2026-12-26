# julia --project=. -t4 benchmarks/nag/terminal_progress.jl
module TerminalDemo
using LinearAlgebra, HomotopyContinuation
include("examples.jl")

function standard(n, progress)
    @var x[1:n]
    F = System([x[i]^2 + 0.1 * x[mod1(i + 1, n)] - 1 - i / 10 for i in 1:n], x)
    return solve(F; start_system = :total_degree, workers = 4, seed = 17, progress)
end

function discovery(n, progress)
    @var x[1:n] p[1:n]
    F = System([x[i]^2 - p[i] for i in 1:n], x, p)
    return monodromy_solve(F, ones(n), ones(n); expected = 2^n, workers = 4, seed = 17, progress)
end

function decomposition(progress)
    return nid(example(:svw); method = :u_regeneration, seed = 17, workers = 4, progress)
end

function heading(step, title, input)
    if stdout isa Base.TTY && !haskey(ENV, "NO_COLOR")
        printstyled("\n  0$step / 03    $title\n"; color = :light_blue, bold = true)
    else
        println("\n  0$step / 03    $title")
    end
    println("  ", input, "\n")
    return flush(stdout)
end

function demo()
    heading(1, "Standard solve", "Coupled quadrics    /    14 equations    /    16,384 paths")
    standard(14, TerminalProgress(interval = 0.04))
    heading(2, "Monodromy", "Independent square roots    /    12 parameters    /    4,096 solutions")
    discovery(12, TerminalProgress(interval = 0.04))
    heading(3, "Numerical decomposition", "Sphere, curves and point    /    Three equations    /    U-regeneration")
    return decomposition(TerminalProgress(interval = 0))
end
if abspath(PROGRAM_FILE) == @__FILE__
    BLAS.set_num_threads(1)
    demo()
end
end
