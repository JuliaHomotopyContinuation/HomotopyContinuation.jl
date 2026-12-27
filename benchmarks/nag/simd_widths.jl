# julia --threads=1 --project=. benchmarks/nag/simd_widths.jl
# The same public solve call runs on v2.24.1. Check the endpoint of every
# labelled path, including partial batches and the last worker chunk.
using HomotopyContinuation, LinearAlgebra, Statistics

function labelled_paths()
    @var x y p
    F = System([x^16 - p, y^16 - 1], [x, y], [p])
    starts = [ComplexF64[cispi(i / 8), cispi(j / 8)] for j in 0:15 for i in 0:15]
    targets = [ComplexF64[a * cispi(1 / 32), b] for (a, b) in starts]
    return F, starts, targets
end

function measure_paths(F, xs, targets)
    t = @timed solve(
        F, xs; start_parameters = [1], target_parameters = [im],
        threading = false, show_progress = false, seed = UInt32(17)
    )
    paths = path_results(t.value)
    @assert length(paths) == length(xs)
    for (i, path) in enumerate(paths)
        @assert path_number(path) == i && is_success(path)
        @assert norm(solution(path) - targets[i], Inf) < 1.0e-10
    end
    return (μs = t.time * 1.0e6, bytes = t.bytes, jit = t.compile_time)
end

function benchmark_paths(repeats = 21)
    BLAS.set_num_threads(1)
    @assert Threads.nthreads() == 1
    F, starts, targets = labelled_paths()
    println("paths\tmedian_us\tallocated_bytes\tmax_compilation_s")
    for n in (1, 2, 3, 4, 6, 7, 8, 16, 48, 64, 256)
        xs = starts[1:n]
        for _ in 1:2
            measure_paths(F, xs, targets)
        end
        samples = [measure_paths(F, xs, targets) for _ in 1:repeats]
        println(
            join(
                (
                    n, median(getproperty.(samples, :μs)), median(getproperty.(samples, :bytes)),
                    maximum(getproperty.(samples, :jit)),
                ), '\t'
            )
        )
    end
    return
end

abspath(PROGRAM_FILE) == (@__FILE__) && benchmark_paths()
