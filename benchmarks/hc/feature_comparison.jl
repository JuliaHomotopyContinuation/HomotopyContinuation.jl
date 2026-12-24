# See docs/homotopycontinuation-comparison.md for the two Julia environments.
# Each row records a result or the first line of an exception. This is a
# comparison, so an unavailable method does not stop the remaining checks.
length(ARGS) == 1 && only(ARGS) in ("v2", "v3") || error("Expected v2 or v3")
const hc = only(ARGS) == "v2"
if hc
    using HomotopyContinuation
    const P = HomotopyContinuation
else
    using HomotopyContinuation
    const P = HomotopyContinuation
end

println("Julia ", VERSION, "  ", P, " ", pkgversion(P))
function probe(f, label)
    try
        println(label, "  ", f())
    catch e
        (e isa InterruptException || e isa AssertionError) && rethrow()
        println(label, "  ", first(split(sprint(showerror, e), '\n')))
    end
    return flush(stdout)
end

function real_value(z)
    @assert isfinite(z) && abs(imag(z)) < 1.0e-8
    return round(real(z), digits = 8)
end
roots1(R) = sort([real_value(only(v)) for v in solutions(R)])

@var x y z p t
const opts = (show_progress = false, threading = false, compile = :none, seed = UInt32(17))
const certopts = (show_progress = false, threading = false)
const F = System([x^2 - 4], [x])
const G = System([x^2 - 1], [x])
const A = System([x^2 - p], [x], [p])
const starts = [ComplexF64[-1], ComplexF64[1]]
const targets = [[4.0], [9.0]]

# For nonzero delta, subtract the equations. They require x = 0 and x^2 = 2.
for delta in (0.0, 2.0^-20, 2.0^-60, 2.0^-100)
    B = System([x^2 - 2, x^2 - 2 + delta * x], [x])
    if !hc
        a, b = exact_system(B)([big(1) // 1])
        @assert b - a == Rational{BigInt}(delta)
    end
    probe("certify, delta = $delta") do
        ncertified(certify(B, [[sqrt(2.0)]]; certopts...))
    end
    hc && continue
    for mode in (:default, :full)
        probe("solve ($mode), delta = $delta") do
            R = mode === :default ? solve(B; seed = 17) : solve(B; certify = :full, seed = 17)
            (
                roots = length(solutions(R)), certified = ncertified(R.certification),
                excess = nexcess_solutions(R), complete = is_complete(R),
            )
        end
    end
    probe("path to an extra equation, delta = $delta") do
        V = System([x^2 - p, x^2 - p + delta * (p - 1) * x], [x], [p])
        certify_path(V, [1.0], [1.0], [2.0]).return_code
    end
end
if !hc
    probe("path with valid endpoints and no interior solution") do
        V = System([x^2 - p, x^2 - p + (p - 1) * (p - 2)], [x], [p])
        certify_path(V, [1.0], [1.0], [2.0]).return_code
    end
    probe("square path") do
        certify_path(A, [1.0], [1.0], [4.0]).return_code
    end
end

for method in (:total_degree, :polyhedral)
    probe("solve with $method") do
        roots1(solve(F; start_system = method, opts...))
    end
end
probe("expression vector") do
    roots1(solve([x^2 - 4]; opts...))
end
probe("projective ratios x/y") do
    R = solve(System([x^2 - y^2], [x, y]); start_system = :total_degree, opts...)
    sort([real_value(a / b) for (a, b) in solutions(R)])
end
probe("explicit chart y = 1") do
    R = solve(System([x^2 - y^2, y - 1], [x, y]); opts...)
    sort([real_value(a / b) for (a, b) in solutions(R)])
end
probe("start and target systems") do
    roots1(solve(G, F, starts; opts...))
end
probe("symbolic homotopy") do
    H = Homotopy([x^2 - (4 - 3t)], [x], t)
    roots1(solve(H, starts; opts...))
end
probe("many targets") do
    pairs = solve(A, starts; start_parameters = [1.0], target_parameters = targets, opts...)
    [(q, roots1(r)) for (r, q) in pairs]
end
if !hc
    probe("coefficient homotopy") do
        H = CoefficientHomotopy(InterpretedSystem(F), InterpretedSystem(G))
        roots1(solve(H, starts))
    end
    probe("reusable parameter solver") do
        S = Solver(A; start_parameters = [1.0])
        [
            (q, roots1(solve(S, starts; start_parameters = [1.0], target_parameters = q)))
                for q in targets
        ]
    end
end
probe("lazy results") do
    length(collect(solve(F; iterator_only = true, opts...)))
end
probe("iterator certificates") do
    it = solve(F; iterator_only = true, opts...)
    ndistinct_certified(certify(F, it; certopts...))
end
probe("stop at first success") do
    length(solutions(solve(F; stop_early_cb = (_ -> true), opts...)))
end
probe("incremental certificates") do
    d = P.DistinctCertifiedSolutions(F, nothing)
    for v in [2, -2, 2]
        P.add_solution!(d, ComplexF64[v])
    end
    (distinct = length(d), duplicates = P.nduplicates(d))
end
probe("batch certificates") do
    r = certify(F, [[2.0], [-2.0], [2.0]]; certopts...)
    (certified = ncertified(r), distinct = ndistinct_certified(r))
end
probe("real roots") do
    length(P.real_solutions(solve(F; opts...)))
end
probe("Newton refinement") do
    is_success(P.newton(F, [2.01]))
end
probe("monodromy") do
    roots1(monodromy_solve(A, starts[2], [1.0]; target_solutions_count = 2, opts...))
end
probe("combined result filters") do
    length(results(solve(F; opts...); only_real = true, only_nonsingular = true))
end
probe("certify solve result") do
    ndistinct_certified(certify(F, solve(F; opts...); certopts...))
end
for (name, args, params) in (
        ("parameter", (A, starts), (start_parameters = [1.0], target_parameters = [4.0])),
        ("coefficient", (G, F, starts), (;)),
    )
    probe("$name iterator") do
        roots1(solve(args...; params..., opts..., iterator_only = true))
    end
    probe("$name iterator filter") do
        it = solve(args...; params..., opts..., iterator_only = true)
        roots1(bitmask_filter(r -> real(only(solution(r))) > 0, it))
    end
    probe("$name early stop") do
        length(solutions(solve(args...; params..., opts..., stop_early_cb = _ -> true)))
    end
end
for qs in (targets, reverse(targets))
    probe("iterator targets $qs") do
        its = solve(
            A, starts; start_parameters = [1.0], target_parameters = qs,
            opts..., iterator_only = true
        )
        roots = roots1.(its)
        (roots = roots, correct = roots == [[-sqrt(q[1]), sqrt(q[1])] for q in qs])
    end
end

# The first system has a circle and the isolated point (2,1).
# The rational example is from the v2.24.1 documentation for nid.
const c = x^2 + y^2 - 9
const mixed = System([c * (x + y - 3), c * (x - y - 1)], [x, y])
const rational = System([x^2 + y^2 - z, x / (y - 1) + y + z - 1], [x, y, z])
const points = [[3.0, 0.0], [2.0, 1.0]]
probe("circle and point") do
    D = nid(mixed; seed = UInt32(17), show_progress = false, threading = false)
    W = only(witness_sets(D; dim = 1)[1])
    (degrees(D), membership(points, W; show_progress = false))
end
probe("rational curve") do
    degrees(nid(rational; seed = UInt32(17), show_progress = false, threading = false))
end
if !hc
    for mode in (:slices, :u_regeneration)
        probe("circle and point ($mode)") do
            D = nid(mixed; method = mode, seed = 17, progress = false)
            W = only(components(D, 1))
            (
                [(dim(w), degree(w), w.trace_status) for w in components(D)],
                [membership(W, v) for v in points],
            )
        end
    end
    probe("projective decomposition") do
        R = projective_nid(System([x^2 - y^2], [x, y]); seed = 17, progress = false)
        [(dim(w), degree(w)) for w in components(R.decomposition)]
    end
end
