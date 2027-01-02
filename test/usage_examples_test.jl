# Examples for the use of the public functions. They are run in order and share their variables.
module UsageExamplesTests
using HomotopyContinuation, Test

# Projective and affine solutions
@var x y z
directions = System([x^2 - y^2], [x, y])
R = solve(directions; seed = UInt32(17), show_progress = false)
ratios = [q[1] / q[2] for q in solutions(R)]
@test sort(ratios; by = real) ≈ [-1, 1]
@test nreal(R) == 2
@test nreal_certified(certify(directions, R; show_progress = false)) == 2

origin = System([x, y], [x, y])
@test nresults(solve(origin; show_progress = false)) == 0
A = solve(origin; projective = false, show_progress = false)
@test maximum(abs, only(solutions(A))) < 1.0e-10

# Dimensions of projective witness sets
C = System([x^2 + y^2 - 5z^2], [x, y, z])
curve = witness_set(C; seed = 17, show_progress = false)
cone = witness_set(C; projective = false, seed = 17, show_progress = false)
@test (dim(curve), codim(curve), degree(curve)) == (1, 1, 2)
@test (dim(cone), codim(cone), degree(cone)) == (2, 1, 2)

# Number of paths
P = System([x^2 + y - 1, x * y - 1], [x, y])
@test bezout_number(P) == 4
@test paths_to_track(P; start_system = :polyhedral) == 3
@test paths_to_track(P; start_system = :total_degree) == 4

# Endgame limits
n = 300
k = max(1, n)
limits = EndgameOptions(
    finish_budget = k, segment_budget = k,
    confirm_budget = k, max_total_cost = n
)
@test limits.max_total_cost == n && limits.segment_budget == k

# No steps in the endgame
stop_at_boundary = EndgameOptions(max_total_cost = 0)
R = solve(
    System([x^2 - 1], [x]); start_system = :total_degree,
    tearing = :none, endgame_options = stop_at_boundary, seed = 17
)
@test nfailed(R) == 2 && isempty(solutions(R))
@test all(r -> r.endgame.steps == 0 && r.endgame.confirmation === :budget_exhausted, R)

# Solve and certify
@var x p
F = System([x^2 - 4], [x])
R = solve(F; show_progress = false, threading = true, seed = UInt32(17))
@test sort(only.(real_solutions(R))) ≈ [-2, 2]
@test length(results(R; only_real = true, only_nonsingular = true)) == 2

C = certify(F, R; show_progress = false, threading = true)
@test distinctness_proven(C) && ndistinct_certified(C) == 2

# Tracker
@var x t
T = Tracker(Homotopy([x^2 - (4 - 3t)], [x], t))
r = track(T, [1.0], 1, 0)
@test is_success(r) && solution(r) ≈ [2]
@test is_invalid_startvalue(track(T, [100.0]))

# Start systems
tracker, starts = total_degree(F; seed = 17)
records = track.(tracker, starts)
@test count(is_success, records) == 2

tracker, starts = polyhedral(F; seed = 17)
@test count(is_success, track.(tracker, starts)) == 2

# Several target parameters and iterators
G = System([x^2 - 1], [x])
starts = [[-1.0], [1.0]]
R = solve(G, F, starts)
A = System([x^2 - p], [x], [p])
targets = [[4.0], [9.0]]
pairs = solve(A, starts; start_parameters = [1.0], target_parameters = targets)
for (result, q) in pairs
    @test all(z -> only(z)^2 ≈ only(q), solutions(result))
end

iters = solve(
    A, starts; start_parameters = [1.0], target_parameters = targets,
    iterator_only = true
)
@test sort(only.(collect(real_solutions(iters[2])))) ≈ [-3, 3]
@test sort(only.(collect(real_solutions(iters[1])))) ≈ [-2, 2]
positive = bitmask_filter(is_positive, iters[1])
@test only(only(collect(solutions(positive)))) ≈ 2

# Start solutions without start parameters
one_start = [[1.0]]
tracked = solve(A, one_start; start_parameters = [1.0], target_parameters = [4.0])
fresh = solve(A, one_start; target_parameters = [4.0])
@test only(only(solutions(tracked))) ≈ 2
@test sort(only.(real_solutions(fresh))) ≈ [-2, 2]

# Iterator as start solutions
next_it = solve(A, iters[1]; target_parameters = [9.0], iterator_only = true)
C = certify(A, next_it)
@test npaths(C) == target_iterator_length(C) == ndistinct_certified(C) == 2

# Certification cache
cache = CertificationCache(A)
q = certification_parameters([4.0])
c = certify_solution(A, [2.0], q, cache, 1)
@test is_certified(c) && is_real(c)
batch = certify(A, [[3.0], [-3.0]], [9.0], cache)
@test ndistinct_certified(batch) == 2

# Monodromy and decomposition
M = monodromy_solve(
    A, [1.0], [1.0]; target_solutions_count = 2,
    seed = UInt32(17), show_progress = false
)
@test nsolutions(M) == 2

@var y
c = x^2 + y^2 - 9
D = nid(
    System([c * (x + y - 3), c * (x - y - 1)], [x, y]); seed = UInt32(17),
    show_progress = false, threading = false
)
@test degrees(D) == Dict(1 => [2], 0 => [1])
W = only(witness_sets(D; dim = 1)[1])
@test membership([[3, 0], [2, 1]], W; show_progress = false) == [true, false]

end
