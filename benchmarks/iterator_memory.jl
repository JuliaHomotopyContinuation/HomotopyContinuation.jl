# Run each mode in a separate Julia process. Peak RSS includes compilation.
using HomotopyContinuation

function measure(mode, d)
    @var x y z
    F = System([x^d - 1, y^d - 1, z^d - 1], [x, y, z])
    opts = (;
        seed = 17, start_system = :total_degree, workers = 1,
        certify = :none, endgame = nothing, progress = false,
    )
    if mode == "iterator"
        it = solve(F; iterator_only = true, opts...)
        n = count(is_success, it)
    elseif mode == "full"
        R = solve(F; opts...)
        n = nregular(R)
    else
        error("expected full or iterator")
    end
    @assert n == d^3
    return (; mode, regular = n, peak_rss_bytes = Sys.maxrss())
end

println(measure(only(ARGS), 12))
