# Run with HomotopyContinuation 2.24.1 in a separate environment.
# The historical v2 reference environment targets an older release.
using HomotopyContinuation

function partition_check()
    errors = 0
    @var x y
    grid = System([x^4 - 1, y^4 - 1]; variables = [x, y])
    same = System([x - 1, y^16 - 1]; variables = [x, y])
    repeated = System([x^2 - 1]; variables = [x])
    mask = BitVector(isodd(i) for i in 1:16)
    for (name, F, n, unique_count) in (
            (:same, same, 16, 16), (:grid, grid, 16, 16),
            (:mask, grid, 8, 8), (:repeated, repeated, 4, 2),
        )
        for threading in (false, true), (limit, force, coordinate) in
                ((50000, false, 1), (2, false, 1), (2, true, 1), (2, true, 2))
            coordinate > length(variables(F)) && continue
            opts = (;
                seed = UInt32(17), compile = :none, iterator_only = true,
                threading, show_progress = false,
            )
            it = if name === :repeated
                solve(F, F, [[1.0], [-1.0], [1.0], [-1.0]]; opts...)
            else
                solve(F; start_system = :total_degree, bitmask = name === :mask ? mask : nothing, opts...)
            end
            c = try
                certify(
                    F, it; show_progress = false, threading, leaf_size_bound = limit,
                    certify_oversized_leaves = force, coordinate, boundaries = [-2.0, 2.0], max_depth = 12
                )
            catch err
                msg = sprint(showerror, err)
                threading && occursin("cannot convert a value to nothing", msg) || rethrow()
                errors += 1
                println((; name, threading, limit, force, coordinate, error = first(split(msg, "Stacktrace:"))))
                continue
            end
            expected = force || c.oversized_leaves == 0 ? unique_count :
                name === :same && coordinate == 1 ? 0 : nothing
            passed = c.certified == n && (isnothing(expected) || c.distinct_certified == expected)
            errors += !passed
            println(
                (;
                    name, threading, limit, force, coordinate, c.certified,
                    c.distinct_certified, c.oversized_leaves, c.unsplittable_leaves, c.npaths, expected, passed,
                )
            )
            flush(stdout)
        end
    end
    return errors
end

println("v2 ", pkgversion(HomotopyContinuation))
failures = sum(partition_check() for _ in 1:parse(Int, get(ENV, "REPEATS", "1")))
iszero(failures) || error("Encountered $failures certification errors or incorrect counts")
