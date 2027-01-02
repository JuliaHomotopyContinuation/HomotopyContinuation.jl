# julia --startup-file=no -t1 --project=. benchmarks/nag/direct_slices.jl
# Research control for small affine examples. Generate each dimension independently.
# Singular points stay in the path counts. This experiment only groups regular points.
using HomotopyContinuation
using LinearAlgebra, Random
BLAS.set_num_threads(1)
include("examples.jl")

function slice_trial(F, name, k, seed)
    rng = Xoshiro(seed)
    m, n = size(F)
    vars = variables(F)
    L = rand_subspace(n; dim = k, rng)
    slices = [sum(L.A[i, j] * vars[j] for j in 1:n) - L.b[i] for i in 1:(n - k)]
    original = InterpretedSystem(System([expressions(F); slices], vars))

    # Randomize the equations only. Keep the slice equations unchanged.
    f = expressions(F)[sortperm(degrees(F); rev = true)]
    g = copy(f[1:k])
    for i in 1:k, j in (k + 1):m
        g[i] += randn(rng, ComplexF64) * f[j]
    end
    target = System([g; slices], vars)
    strategy = :total_degree
    count = paths_to_track(target; start_system = strategy, tearing = :none)
    0 < count <= 1000 || error("Expected a small polynomial system")
    R = solve(
        target; start_system = strategy, seed, targets = :all, certify = :full,
        workers = 1, tearing = :none
    )
    @assert length(R.records) == count
    @assert nregular(R) == length(certificates(R.certification))

    # A certificate for the square target alone cannot validate a discarded equation.
    P = Vector{ComplexF64}[]
    excess = undecided = rechecked = 0
    for (r, cert) in zip(filter(is_success, R.records), certificates(R.certification))
        check = is_certified(cert) ? excess_solution_check(original, r.x; cert) : :undecided
        if check == :true_solution
            push!(P, copy(r.x))
        elseif check == :excess
            excess += 1
        else
            undecided += 1
            # Refit the point with all rows. Keep this count separate because
            # the new box can refer to a different square subsystem.
            rechecked += ncertified(certify(original, [r.x]))
        end
    end
    @assert nregular(R) == length(P) + excess + undecided
    distinct = distinctness_proven(R.certification) &&
        ndistinct_certified(R.certification) == ncertified(R.certification)
    verified = true
    if !distinct || !isempty(R.conflicts) || !isempty(R.unsure)
        groups = []
        verified = false
    elseif isempty(P) || k == n
        groups = [[x] for x in P]
    else
        dec = monodromy_decompose!(F, P, L; workers = 1, seed)
        groups = [P[g] for g in dec.components]
        verified = all(dec.verified)
    end
    profile = isempty(groups) ? "-" : join(sort(length.(groups)), ",")
    verified || (profile *= "?")
    matches = verified && matches_components(name, n - k, groups)
    return (
        n - k, count, nregular(R), nsingular(R), nat_infinity(R), nfailed(R),
        excess, undecided, rechecked, length(R.conflicts), length(R.unsure), profile, matches,
    )
end

println("system\tseed\tdim\tstarts\tregular\tsingular\tinfinity\tfailed\texcess\tundecided\trechecked\tconflicts\tunsure\tdegrees\tmatch")
for name in examples, seed in seeds
    F = example(name)
    for k in 1:min(size(F)...)
        println(join((name, seed, slice_trial(F, name, k, seed)...), '\t'))
        flush(stdout)
    end
end
