# %% [markdown]
# # HomotopyContinuation.jl | A tour of the public interface
#
# **Start here.** Use Julia 1.13 or later with two threads. Run the cells in order.
# The large calculations take several seconds each. The first run also compiles Julia code.
# Use the [run instructions](README.md) to start the notebook or the matching script.
#
# | Question | Calculation |
# |---|---|
# | Where are the periodic points of a quadratic map? | Solve, total degree, path records, statistics and a plot |
# | Which roots have a proof? | Certification, solution files and an iterator |
# | Can sparsity reduce the work? | Polyhedral starts and mixed volume |
# | How does a load change stability? | Monodromy, parameter homotopy and a force sweep |
# | Which points belong to the same curve? | Affine, projective and pseudo-witness sets, decomposition and membership |
# | What if the components have different dimensions? | U-regeneration, monodromy, special slices and rational equations |
# | Which root reaches which endpoint? | Stepping, endgames, certified paths and certified permutations |
#
# Compare the live panel, the final result and the checks below it.
# Each large example uses a fixed seed. The order of the roots can change with scheduling.

# %%
import Pkg
review_root = isfile(joinpath(@__DIR__, "review_support.jl")) ?
    dirname(@__DIR__) : @__DIR__
Pkg.activate(review_root; io = devnull)
using HomotopyContinuation, LinearAlgebra, Random, Statistics, Printf
@assert realpath(pathof(HomotopyContinuation)) ==
    realpath(joinpath(review_root, "src", "HomotopyContinuation.jl"))
include(joinpath(review_root, "examples", "review_support.jl"))
using .ReviewSupport
demo_dir = mktempdir(; prefix = "hc-review-", cleanup = false)
flush(stderr)
println(
    "Julia $VERSION  ·  HomotopyContinuation $(pkgversion(HomotopyContinuation))" *
        "  ·  $(Threads.nthreads()) Julia threads\nFiles for this run  $demo_dir"
)

# %% [markdown]
# ## 1. Find the periodic points of a quadratic map
#
# Start with a complex number and apply $f(z)=z^2+c$ repeatedly.
# When do we return to the start after 17 steps? Introduce a variable for
# each step. The last equation connects the last point to the first.
# A root describes the entire sequence. Fixed points also satisfy these equations.
#
# The total degree bound is $2^{17}$. Elimination gives the equation
# $f^{17}(z)-z=0$, where the exponent on $f$ denotes composition.
# Counting multiplicity, the equation has exactly that many roots.

# %%
demo_section("1  ·  Periodic points")
function orbit_system(n, c)
    @var z[1:n]
    return System([z[i]^2 + c - z[mod1(i + 1, n)] for i in 1:n], z)
end
orbit_n = 17
orbit_c = -0.12 + 0.74im
orbit_F = orbit_system(orbit_n, orbit_c)
display(orbit_F)
orbit_bound = paths_to_track(orbit_F; start_system = :total_degree)
@assert orbit_bound == bezout_number(orbit_F) == 2^orbit_n
println("Total degree bound  ", orbit_bound)

# %% [markdown]
# ### Try one path before the full solve
#
# Keep the solver and its own starts together. The starts are an iterator.
# Inspect the first start, then follow that path to its endpoint.

# %%
orbit_solver, orbit_starts = total_degree(orbit_F; seed = 17, certify = :none)
display(orbit_solver)
display(orbit_starts)
r = track(orbit_solver, first(orbit_starts))
@assert is_success(r)
display(r)

# %% [markdown]
# ### Solve all paths
#
# Watch the path count and the phase of the calculation. The notebook uses the
# package's terminal panel and replaces the previous frame in this cell.
# In the terminal, the package draws the panel directly.
# The progress meter times the current phase. The line below the meter
# gives the total time for the call, including compilation.
# Certification comes in the next section. Use at most two workers for this solve.

# %%
orbit_result = demo_run(
    "Total degree solve", () ->
    solve(
        orbit_F; start_system = :total_degree, seed = 17, certify = :none,
        workers = min(2, Threads.nthreads()), progress = demo_progress()
    )
)
display(orbit_result)
@assert is_complete(orbit_result) && nfailed(orbit_result) == 0
@assert nsolutions(orbit_result) == ntracked(orbit_result) == orbit_bound

# %% [markdown]
# ### Compare short and full output
#
# In a list or a string, Julia shows a short summary. At the Julia prompt,
# enter the result by itself to see the full report. In a script use
# `display` or `show(stdout, "text/plain", result)`. Use `repr("text/plain", result)`
# to keep the report as a string. Inspect the statistics separately.

# %%
println(orbit_result)
display([orbit_result])
display(statistics(orbit_result))
orbit_points = solutions(orbit_result)
println("First three values of the initial coordinate")
for point in first(orbit_points, 3)
    @printf("  % .9f %+.9fi\n", real(point[1]), imag(point[1]))
end

# %% [markdown]
# ### Plot the initial coordinates
#
# Each mark represents one or more points. The plot shows the first coordinate of each
# computed root. Check the numerical residual along each sequence. A small residual alone does not prove that a nearby root exists.

# %%
orbit_initial = first.(orbit_points)
orbit_errors = [
    maximum(
        abs(pt[j]^2 + orbit_c - pt[mod1(j + 1, orbit_n)])
            for j in 1:orbit_n
    ) for pt in orbit_points
]
@printf(
    "Residual over all equations   median %.2e   maximum %.2e\n",
    median(orbit_errors), maximum(orbit_errors)
)
@assert maximum(orbit_errors) < 1.0e-8
orbit_figure(demo_dir, orbit_initial)

# %% [markdown]
# ## 2. Certify the endpoints
#
# A certificate encloses a zero. Distinctness checks determine which
# certificates describe different zeros. Compare the number of distinct
# certified zeros with the degree bound before claiming completeness.
#
# Shift each sequence forward by one step. The shifted sequences are also
# solutions. Each point in this second list should match one in the original
# list. Use a summary to limit the number of certificates held in memory.
# The certifier can temporarily store older proof boxes on disk.

# %%
demo_section("2  ·  Endpoint certificates")
orbit_shifted = [circshift(pt, -1) for pt in orbit_points]
orbit_C = demo_run(
    "Certify and compare the two lists", () ->
    certify(
        orbit_F, [orbit_points; orbit_shifted]; summary = true, batch_size = 512,
        workers = 1, progress = demo_progress()
    )
)
display(orbit_C)
@assert distinctness_proven(orbit_C)
@assert ncertified(orbit_C) == 2orbit_bound
@assert ndistinct_certified(orbit_C) == orbit_bound
@assert ndistinct_complex_certified(orbit_C) == orbit_bound

# %% [markdown]
# ### Save coordinates and a certificate report
#
# Save three points. Submit the first point twice to see how certification
# handles duplicates. The reader restores the coordinates. To check the
# proof again, certify the points with the same system and parameters.
# The certificate report is for inspection.

# %%
point_file = joinpath(demo_dir, "points.txt")
report_file = joinpath(demo_dir, "certificates.txt")
sample_points = first(orbit_points, 3)
write_solutions(point_file, sample_points)
reloaded = read_solutions(point_file)
@assert reloaded == sample_points
sample_C = certify(orbit_F, [reloaded; reloaded[1:1]]; progress = false)
@assert ncertified(sample_C) == 4 && ndistinct_certified(sample_C) == 3
@assert distinctness_proven(sample_C)
println("Read back  ", length(reloaded), " points  ·  All coordinates match")
display(sample_C)
println("Repeated candidates  ", duplicate_groups(sample_C))
println("Certificate report for inspection  ", save(report_file, sample_C))

# %% [markdown]
# Check the verdict and compare the two enclosure radii. Open the saved
# certificate report to inspect the candidate and both enclosures in full.
# You can use the solution file to restart a calculation. The report
# contains the verdict for each candidate and its class.

# %%
c = first(certificates(sample_C))
display(c)

# %% [markdown]
# ### Stream paths into certification
#
# Use a real value of $c$ and 16 steps. How many solutions are real?
# The iterator tracks paths as the certifier requests them. It does not keep
# a full solve result. Disable certification inside the iterator so each
# candidate goes through the certifier only once.

# %%
stream_F = orbit_system(16, -1.1)
stream_paths = solve(
    stream_F; iterator_only = true, start_system = :total_degree,
    certify = :none, seed = 17
)
display(stream_paths)

# %%
stream_C = demo_run(
    "Track and certify an iterator", () ->
    certify(stream_F, stream_paths; batch_size = 512, progress = demo_progress())
)
display(stream_C)
@assert distinctness_proven(stream_C)
@assert npaths(stream_C) == ndistinct_certified(stream_C) == 2^16
@assert ndistinct_real_certified(stream_C) == 4
@assert ndistinct_complex_certified(stream_C) == 2^16 - 4

# %% [markdown]
# ## 3. Use a sparse start system
#
# In the next ring each equation has only three terms,
# $u_i^2 u_{i+1} - 0.2 u_i - (1+0.45i)=0$. A zero coordinate would leave
# a nonzero constant in its own equation. Thus all roots are in the complex torus.
# Compare the total degree bound with the polyhedral path count.
# Build the polyhedral solver once and solve from its own starts.

# %%
demo_section("3  ·  Sparse polynomial system")
sparse_n = 13
@var u[1:sparse_n]
sparse_F = System(
    [
        u[i]^2 * u[mod1(i + 1, sparse_n)] - 0.2u[i] - (1 + 0.45im)
            for i in 1:sparse_n
    ], u
)
sparse_bound = paths_to_track(sparse_F; start_system = :total_degree)
sparse_count = paths_to_track(sparse_F; start_system = :polyhedral, only_non_zero = true)
@printf(
    "Total degree  %d    Polyhedral  %d    Reduction  %.1f%%\n",
    sparse_bound, sparse_count, 100 * (1 - sparse_count / sparse_bound)
)
sparse_solver, sparse_starts = polyhedral(sparse_F; only_non_zero = true, seed = 17)
@assert length(sparse_starts) == sparse_count < sparse_bound
display(sparse_solver)
display(sparse_starts)

# %%
sparse_result = demo_run(
    "Polyhedral solve", () ->
    solve(sparse_solver, sparse_starts; progress = demo_progress())
)
display(sparse_result)
@assert seed(sparse_result) == 17 && sparse_result.start_system === :polyhedral
@assert is_complete(sparse_result) && nsolutions(sparse_result) == sparse_count
display(certification(sparse_result))

# %% [markdown]
# ## 4. Monodromy from one equilibrium
#
# Ten springs form a ring. Each spring alone has two stable positions, $-1$ and $1$.
# Adjacent springs resist differences in displacement. How many stable positions
# does the ring have under load?
#
# The displacement of spring $i$ is $x_i$. The applied force is $p_i$.
# At equilibrium, each spring satisfies
#
# $$x_i^3-x_i + k(2x_i-x_{i-1}-x_{i+1}) - p_i = 0,\qquad k=1/64.$$
#
# The leading terms are $x_i^3$. They cannot all vanish in a projective
# direction. Thus Bézout's theorem gives $3^{10}=59{,}049$ complex
# equilibria, counted with multiplicity.

# %%
demo_section("4  ·  Monodromy and parameter homotopy")
mo_n = 10
mo_k = 1 / 64
@var mo_x[1:mo_n] mo_p[1:mo_n]
mo_F = System(
    [
        mo_x[i]^3 - mo_x[i] +
            mo_k * (2mo_x[i] - mo_x[mod1(i - 1, mo_n)] - mo_x[mod1(i + 1, mo_n)]) - mo_p[i]
            for i in 1:mo_n
    ], mo_x, mo_p
)
println("$(length(mo_x)) springs  ·  $(length(mo_p)) load parameters  ·  Degree bound $(3^mo_n)")
display(mo_F[1])

# %% [markdown]
# Choose one complex displacement. Evaluate the internal forces there to get
# a matching load. This gives one solution without a preliminary solve.
# Monodromy follows paths through complex loads. A loop can return to
# the same load at a different equilibrium.
# The search can reach the target before the next loop finishes. Compare
# the last count in the loop history with the final solution count.
# The estimate uses repeated discoveries. It can exceed the number found.
# Compare the number of distinct certified solutions with the degree bound.

# %%
mo_start = 1 .+ 0.12 * randn(Xoshiro(17), ComplexF64, mo_n) .+ 0.22im
mo_base = mo_F(mo_start, zeros(mo_n))
mo_bound = bezout_number(mo_F; target_parameters = mo_base)
@assert mo_bound == 3^mo_n
@assert norm(mo_F(mo_start, mo_base), Inf) < 1.0e-12
mo_M = demo_run(
    "Monodromy from one equilibrium", () ->
    monodromy_solve(
        mo_F, mo_start, mo_base; target_solutions_count = mo_bound,
        seed = 17, progress = demo_progress()
    )
)
@assert is_success(mo_M) && nsolutions(mo_M) == mo_bound
mo_estimate = mo_M.statistics.estimated_solutions
@assert isnan(mo_estimate) || mo_estimate >= nsolutions(mo_M)
@assert distinctness_proven(certification(mo_M))
@assert ndistinct_certified(certification(mo_M)) == mo_bound
display(mo_M)
display(mo_M.statistics)

# %% [markdown]
# ### Parameter homotopy to zero force
#
# The certified roots reach the Bézout bound. Use the complete list as
# starts. Save and read the parameters. Move the load from the complex base point to zero.
# Each path starts from a different equilibrium. Use one worker for this step
# so there is time to inspect the progress panel.

# %%
mo_starts = solutions(mo_M)
load_file = joinpath(demo_dir, "loads.txt")
write_parameters(load_file, parameters(mo_M))
mo_load = read_parameters(load_file)
@assert mo_load == parameters(mo_M)
mo_zero = demo_run(
    "Track the equilibria to zero force", () ->
    solve(
        mo_F, mo_starts; start_parameters = mo_load,
        target_parameters = zeros(mo_n), expected = mo_bound,
        seed = 17, workers = 1, progress = demo_progress()
    )
)
display(mo_zero)

# %% [markdown]
# A positive definite Hessian gives a strict local minimum of the potential energy.
# The matrix of second derivatives has diagonal entries $3x_i^2 - 1 + 2k$
# and entries $-k$ at both neighbors. Test whether this matrix is positive
# definite. The certificates prove the root counts. The stability test is numerical.

# %%
function mo_stable(mo_point, mo_coupling)
    mo_size = length(mo_point)
    mo_diagonal = 3 .* mo_point .^ 2 .- 1 .+ 2mo_coupling
    mo_off = fill(-mo_coupling, mo_size - 1)
    mo_hessian = diagm(0 => mo_diagonal, 1 => mo_off, -1 => mo_off)
    mo_hessian[1, end] = mo_hessian[end, 1] = -mo_coupling
    return isposdef!(Symmetric(mo_hessian))
end

function mo_row(mo_result, mo_force)
    @assert is_complete(mo_result) && nsolutions(mo_result) == mo_bound
    mo_cert = certification(mo_result)
    @assert distinctness_proven(mo_cert) && ndistinct_certified(mo_cert) == mo_bound
    mo_points = real_solutions(mo_result)
    @assert ndistinct_real_certified(mo_cert) == length(mo_points)
    @assert length(mo_points) + ndistinct_complex_certified(mo_cert) == mo_bound
    mo_count = count(mo_point -> mo_stable(mo_point, mo_k), mo_points)
    return (; force = mo_force, total = mo_bound, real = length(mo_points), stable = mo_count)
end

mo_initial = mo_row(mo_zero, 0.0)
@assert mo_initial.real == 3^mo_n && mo_initial.stable == 2^mo_n
display(mo_initial)

# %% [markdown]
# ### Parameter sweep under uniform load
#
# At zero load the ring has $2^{10}=1{,}024$ stable equilibria.
# Apply the same force to every spring. Use the original complex starts
# for each target. This keeps the calculation independent of the order
# of the loads. Retain four numbers for each result.

# %%
mo_forces = [0.3, 0.335, 0.345, 0.35, 0.36, 0.37, 0.38, 0.39, 0.5]
mo_sweep = demo_run(
    "Sweep the uniform force", () ->
    solve(
        mo_F, mo_starts; start_parameters = mo_load,
        target_parameters = mo_forces, transform_parameters = mo_force -> fill(mo_force, mo_n),
        transform_result = mo_row, expected = mo_bound, seed = 17, progress = demo_progress()
    )
)
mo_rows = [mo_initial; mo_sweep]
@assert getproperty.(mo_sweep, :force) == mo_forces
@assert last(mo_rows).real == last(mo_rows).stable == 1
@printf("%7s  %10s  %10s  %10s\n", "Force", "Total", "Real", "Stable")
for mo_r in mo_rows
    @printf("%7.3f  %10d  %10d  %10d\n", mo_r.force, mo_r.total, mo_r.real, mo_r.stable)
end
force_figure(demo_dir, mo_rows)

# %% [markdown]
# At force 0.37, only two of the 1,025 real equilibria are stable.
# At 0.39 there is only one real equilibrium. The total count stays
# constant because it includes nonreal roots.
#
# The last result has a simple check. Above $2/(3\sqrt{3})\approx0.385$,
# the cubic $x^3-x$ reaches the applied force at only one real value.
# The spring with the smallest displacement must be at or above this value.
# The spring with the largest displacement must be at or below it.
# Thus every spring has the same displacement.

# %% [markdown]
# ## 5. Affine and projective witness sets
#
# Ten cubic equations in twelve complex variables define a surface.
# Two random linear equations cut this surface in a finite set of points.
# The matrix acts on the cubes of the coordinates. Each row gives one equation.
# Reduce `geo_k` by one to divide the expected number of points by three.

# %%
demo_section("5  ·  Witness sets and decomposition")
geo_k = 10
@var geo_x[1:(geo_k + 2)]
geo_rng = Xoshiro(795)
geo_A = randn(geo_rng, ComplexF64, geo_k, geo_k + 2)
geo_b = randn(geo_rng, ComplexF64, geo_k)
geo_cubics = geo_A * (geo_x .^ 3)
geo_surface = System(geo_cubics - geo_b, geo_x)
println("Affine surface  ·  $(length(geo_surface)) cubics in $(length(geo_x)) variables  ·  2 linear slices")
println("First three coefficients of the first affine equation")
display(geo_A[1, 1:3])

# %%
geo_affine = demo_run(
    "Slice the affine surface", () ->
    witness_set(geo_surface; dim = 2, seed = 17, progress = demo_progress())
)
display(geo_affine)

# %% [markdown]
# ### Projective witness sets
#
# Set the right side to zero. Now each nonzero multiple of a solution
# represents the same projective point. The result is a projective curve.
# The solver fixes the scale in an affine chart and uses one linear slice.

# %%
geo_curve = System(geo_cubics, geo_x)
geo_projective = demo_run(
    "Slice the projective curve", () ->
    witness_set(geo_curve; dim = 1, projective = true, seed = 17, progress = demo_progress())
)
display(geo_projective)

# %%
@assert (dim(geo_affine), dim(geo_projective)) == (2, 1)
for W in (geo_affine, geo_projective)
    @assert degree(W) == 3^geo_k
    @assert distinctness_proven(certification(W)) && ndistinct_certified(certification(W)) == degree(W)
end
println("Expected degree  $(3^geo_k)")
@printf("%-15s %10s %8s\n", "Witness set", "Dimension", "Degree")
for (label, W) in (("Affine", geo_affine), ("Projective", geo_projective))
    @printf("%-15s %10d %8d\n", label, dim(W), degree(W))
end

# %% [markdown]
# ### Decomposition and membership
#
# The first equation is a product. Either the first or the second
# coordinate must be zero. Seven more quadrics cut each hyperplane
# in a curve of degree 128. Use monodromy and the trace test to
# separate the two groups of witness points.

# %%
@var geo_y[1:9]
Random.seed!(104)
geo_union = System([geo_y[1] * geo_y[2]; [rand_poly(geo_y, 2) for _ in 1:7]], geo_y)
geo_D = demo_run(
    "Separate the two curves", () ->
    nid(geo_union; method = :slices, dimensions = [1], seed = 17, progress = demo_progress())
)
display(geo_D)
@assert degrees(geo_D)[1] == [128, 128]

# %% [markdown]
# Move each curve to a new slice. Test points from both slices against
# the first curve. All points satisfy the same original equations.
# The first group should pass. The second group should fail the membership test.

# %%
geo_first, geo_second = components(geo_D)
geo_n = min(48, degree(geo_first), degree(geo_second))
geo_test_points = [
    first(solutions(sample(geo_first; seed = 30, progress = false)), geo_n)
    first(solutions(sample(geo_second; seed = 31, progress = false)), geo_n)
]
geo_members = demo_run(
    "Test membership in the first curve", () ->
    membership(geo_test_points, geo_first; seed = 18, progress = demo_progress())
)
display(
    (;
        members = count(isequal(true), geo_members), nonmembers = count(isequal(false), geo_members),
        inconclusive = count(ismissing, geo_members),
    )
)
@assert isequal(geo_members, [trues(geo_n); falses(geo_n)])

# %% [markdown]
# ### From three equations to eleven components
#
# The previous example requested only curves. Now let the algorithm find every
# dimension. Follow Examples 1.1 and 1.2 in Paul Breiding's
# [Numerical Irreducible Decomposition in Julia](https://arxiv.org/pdf/2608.01966).
# Read Sections 3–5 before changing the algorithm or interpreting its diagnostics.
#
# The common factor $p$ gives a surface. Away from the surface, $z$ must be
# 3 or 5. At each height, either $q=0$ gives a curve or both $x$ and $y$
# must be 3 or 5. This predicts one quadric, two quartics and eight points.
# The default method of `nid` is u-regeneration followed by decomposition.

# %%
demo_section("5  ·  Mixed dimensions")
@var x y z
p = x * y - x^2 - z + 1
q = x^4 + x^2 - y - 1
paper_F = [p * q * (x - 3) * (x - 5), p * q * (y - 3) * (y - 5), p * (z - 3) * (z - 5)]
paper_expected = Dict(2 => [2], 1 => [4, 4], 0 => ones(Int, 8))
paper_N = demo_run(
    "Find the eleven components", () ->
    nid(paper_F; seed = 17, progress = demo_progress())
)
display(paper_N)
@assert degrees(paper_N) == degrees(paper_N; only_irreducible = false) == paper_expected

# %% [markdown]
# Plot the two real sections. Each panel cuts the same surface.
# Draw the curves from the equations and the isolated points from the computed
# witness sets. Check each point against the predicted grid before plotting it.

# %%
paper_sets = witness_sets(paper_N)
paper_points = [only(solutions(W)) for W in paper_sets[0]]
@assert all(
    count(v -> v ≈ [i, j, k], paper_points) == 1
        for i in (3, 5), j in (3, 5), k in (3, 5)
)
section_figure(demo_dir, paper_points)

# %% [markdown]
# **Inspect the two stages.** Regeneration processes one equation at a time.
# An intersection first moves the slice, then changes one polynomial, then
# moves the slice again. The algorithm checks the starts for the middle step.
# It also tracks paths again when two regular endpoints coincide. If a
# start check fails, a path fails or a collision persists, it can repeat
# the whole intersection with a new slice.
#
# Each dimension has one set before the split. Monodromy groups the points
# into components. The numerical trace test checks each group. A small trace
# gives numerical evidence of completeness. It does not certify completeness.

# %%
paper_layers = regeneration(paper_F; seed = 17, progress = false)
display(paper_layers)
paper_parts = decompose(paper_layers; seed = 17, progress = false)
paper_staged = NumericalIrreducibleDecomposition(paper_parts)
@assert Dict(dim(W) => degree(W) for W in paper_layers) == Dict(2 => 2, 1 => 8, 0 => 8)
@assert degrees(paper_staged) == degrees(paper_staged; only_irreducible = false) == paper_expected
println("Direct and staged degree tables agree for all 11 components.")

# %% [markdown]
# **What changes after decomposition?** In Example 2.6 the first slice
# gives two points on a circle. The slice alone cannot decide irreducibility.
# In Example 2.7 the line $x=y=1$ meets the quadric at just $(1,1,1)$.
# One path goes to infinity. The count on this special line is below the
# generic degree. The original witness set still has two points.

# %%
paper_circle = witness_set(x^2 + y^2 - 1; dim = 1, seed = 17, progress = false)
paper_before = is_irreducible(paper_circle)
paper_after = is_irreducible(only(decompose(paper_circle; seed = 17, progress = false)))
@assert paper_before === :undecided && paper_after === true
println("Circle irreducibility  ·  Before  ", paper_before, "  ·  After  ", paper_after)
paper_surface = witness_set(p; codim = 1, seed = 17, progress = false)
paper_line = LinearSubspace([1 0 0; 0 1 0], [1, 1])
paper_move = witness_set(paper_surface, paper_line; seed = 17, progress = false)
@assert degree(paper_surface) == 2 && degree(paper_move) == 1
@assert paper_move.coverage === :partial && only(solutions(paper_move)) ≈ [1, 1, 1]
println("Generic line  ", degree(paper_surface), " points  ·  Special line  ", degree(paper_move), " finite point")
display(paper_move)

# %% [markdown]
# **Which curve contains each point?** Repeat Examples 2.8 and 2.9.
# Test all eight points against the union and against its first component.
# The order of the two curves can change. A quadratic cut by the unit sphere
# gives sixteen complex points. The real sphere cannot reach either height.

# %%
paper_curves = witness_set([q, (z - 3) * (z - 5)]; codim = 2, seed = 17, progress = false)
paper_P = solutions(paper_curves)
paper_pair = decompose(paper_curves; seed = 17, progress = false)
paper_union = membership(paper_P, paper_curves; seed = 17, progress = false)
paper_first = membership(paper_P, first(paper_pair); seed = 17, progress = false)
@assert membership([0, 0, 0], paper_curves; seed = 17, progress = false) === false
@assert degree.(paper_pair) == [4, 4] && isequal(paper_union, trues(8))
@assert count(isequal(true), paper_first) == count(isequal(false), paper_first) == 4
paper_cut = intersect(paper_curves, x^2 + y^2 + z^2 - 1; seed = 17, progress = false)
@assert dim(paper_cut) == 0 && degree(paper_cut) == 16
println(
    "Members of the union  ", count(isequal(true), paper_union), "/", length(paper_P),
    "  ·  Members of the first curve  ", count(isequal(true), paper_first), "/", length(paper_P)
)
println("Sphere intersection  ", degree(paper_cut), " complex points")

# %% [markdown]
# **When does equation order matter?** The first equation in Examples 5.2
# and 5.4 has a repeated factor. Both equations define the same line.
# The Jacobian of the first equation vanishes there. Explicit
# powers can be removed. Randomization also avoids a repeated first equation in this case.
# Keep both variables in the system so that $y$ stays free.

# %%
paper_repeated = System([(x - 1)^2, x - 1], [x, y])
for order in (true, false, :randomized)
    line = only(regeneration(paper_repeated; sorted = order, seed = 17, progress = false))
    @assert (dim(line), degree(line)) == (1, 1)
    @printf("sorted = %-12s  Dimension %d  ·  Degree %d\n", repr(order), dim(line), degree(line))
end

# %% [markdown]
# **Projective and rational inputs.** Section 5.3 uses homogeneous equations
# in four coordinates. Projective space is selected automatically.
# In Section 5.4 the second equation is undefined at $y=1$. Check the four
# witnesses against the original rational system after excluding the pole.

# %%
@var h[1:4]
paper_a = sum(h .^ 2)
paper_b = h[1]^3 + h[2]^3 + 2h[3]^3 + 3h[4]^3
paper_c = h[1]^4 + 2h[2]^4 + 4h[3]^4 - h[4]^4
paper_projective = nid([paper_a * paper_c, paper_b * paper_c]; seed = 17, progress = false)
@assert all(W -> W.projective, components(paper_projective))
@assert degrees(paper_projective) == Dict(2 => [4], 1 => [6])
println("Projective space  ·  Four homogeneous coordinates")
display(paper_projective)

# %%
paper_rational = System([x^2 + y^2 - z, x / (y - 1) + y + z - 1], [x, y, z])
paper_R = nid(paper_rational; seed = 17, progress = false)
paper_RW = only(regeneration(paper_rational; seed = 17, progress = false))
@assert degrees(paper_R) == Dict(1 => [4]) && degree(paper_RW) == 4
@assert all(
    v -> abs(v[2] - 1) > 1.0e-8 && norm(paper_rational(v), Inf) < 1.0e-8,
    solutions(paper_RW)
)
println("Rational curve  ·  Degree ", degree(paper_RW), "  ·  All four witnesses satisfy the original equations")

# %% [markdown]
# **Repeat the mixed example.** Section 5.5 reports 10,000 sequential runs.
# Use 50 seeds for this short check. A correct degree table can coexist with
# an unresolved path. Check the diagnostic status separately. Inspect
# `paper_checks` for the individual seeds. Then check seed 8044, where
# two paths previously reached the same point. Losing the intermediate
# line $x=3, z=5$ removes two points from the final grid. Check the
# coordinates as well as the count. The retries can vary by platform.

# %%
paper_checks = demo_run(
    "Repeat the mixed example 50 times", () ->
    map(1:50) do s
        N = nid(paper_F; seed = s, workers = 1, progress = false)
        matches = degrees(N) == degrees(N; only_irreducible = false) == paper_expected
        (; seed = s, matches, status = diagnose(N).status)
    end
)
paper_matches = count(r -> r.matches, paper_checks)
paper_unresolved = [r.seed for r in paper_checks if r.status in (:partial, :blocked)]
println("Expected degree table  ", paper_matches, " / ", length(paper_checks))
println("Seeds with unresolved diagnostics  ", isempty(paper_unresolved) ? "none" : join(paper_unresolved, ", "))
@assert paper_matches == length(paper_checks)
paper_replay = nid(paper_F; seed = 8044, workers = 1, progress = false)
paper_grid = [only(solutions(W)) for W in components(paper_replay, 0)]
paper_error = maximum(
    minimum(norm(pt - [i, j, k], Inf) for pt in paper_grid)
        for i in (3, 5), j in (3, 5), k in (3, 5)
)
@assert degrees(paper_replay) == paper_expected && paper_error < 1.0e-8
@printf(
    "Seed 8044  ·  %d isolated points  ·  Maximum grid error %.2e  ·  %s\n",
    length(paper_grid), paper_error, string(diagnose(paper_replay).status)
)

# %% [markdown]
# ## 6. Pseudo-witness sets
#
# This polynomial map sends eight coordinates to nine coordinates.
# A pseudo-witness set records points on a slice of the image and their
# preimages. Each preimage is called a lift. This example certifies one lift
# per image point. That does not establish that the lift is unique.
# We test the trace in 24 directions for numerical evidence of completeness.
# Reduce `trace_orientations` for a faster check.

# %%
demo_section("6  ·  Pseudo-witness sets")
pw_n = 8
@var pw_t[1:pw_n]
pw_cubics = [pw_t[i]^3 + pw_t[mod1(i + 1, pw_n)] for i in 1:pw_n]
pw_map = PolynomialMap([pw_cubics; pw_t[1] * pw_t[2] + pw_t[3] * pw_t[4]], pw_t)
pw_image = demo_run(
    "Slice the image of the polynomial map", () ->
    pseudo_witness_set(pw_map; seed = 403, trace_orientations = 24, progress = demo_progress())
)
display(pw_image)
@assert degree(pw_image) == 3^pw_n && image_dim(pw_image) == pw_n
@assert ncertified(certification(pw_image)) == degree(pw_image)
@assert pw_image.trace_status == :heuristic_complete

# %% [markdown]
# ## 7. Follow two roots as they approach a singular point
#
# Apply $f(z)=z^2-2$ repeatedly. Which starting values give the output $p$?
# Write the inverse problem as $z_1^2-2=p$ and $z_j^2-2=z_{j-1}$.
# The last coordinate $z_n$ is the input to the first application of $f$.
#
# At $p=0$, the identity $f(2\cos\theta)=2\cos(2\theta)$ gives all $2^n$ roots.
# Number them in decreasing order of $z_n$. First use three equations, so we can inspect each step.

# %%
demo_section("7  ·  Trackers, endgames and certified paths")
function ct_inverse(ct_n)
    @var ct_z[1:ct_n] ct_p
    ct_eqs = [ct_z[j]^2 - 2 - (j == 1 ? ct_p : ct_z[j - 1]) for j in 1:ct_n]
    ct_roots = [
        ComplexF64[2cospi((2k + 1) / 2^(j + 1)) for j in 1:ct_n]
            for k in 0:(2^ct_n - 1)
    ]
    return System(ct_eqs, ct_z, [ct_p]), ct_roots
end
ct_small, ct_eight = ct_inverse(3)
display(ct_small)

# %% [markdown]
# Track root 2 from $p=0$ to $p=2-2^{-8}$. Stop after one step to inspect the tracker.
# The path parameter $t$ decreases from 1 to 0 as $p$ increases.

# %%
ct_start = ComplexF64[0]
ct_near = ComplexF64[2 - 2.0^-8]
ct_tracker = Tracker(ParameterHomotopy(ct_small, ct_start, ct_near))
ct_stepper = init!(ct_tracker, ct_eight[2])
step!(ct_stepper)
display(state(ct_tracker))

# %% [markdown]
# Continue to the target. The segment fraction increases from 0 to 1.

# %%
while !is_finished(ct_stepper)
    step!(ct_stepper)
end
@assert is_success(ct_stepper)
display(ct_stepper.state)

# %% [markdown]
# Repeat this path with a step record. The tracker reduces the step size near the target.

# %%
ct_steps = path_info(ct_tracker, ct_eight[2])
@assert is_success(ct_steps.result)
display(ct_steps)

# %% [markdown]
# Move the target to $p=2$. Roots 2 and 3 now meet.
# The endgame estimates the common endpoint and its winding number.
# A winding number of 2 indicates a square root near this endpoint.

# %%
ct_endgame = EndgameTracker(ParameterHomotopy(ct_small, ct_start, [2]))
ct_meeting = [track(ct_endgame, ct_eight[k]; path_number = k) for k in 2:3]
@assert all(is_singular, ct_meeting)
@assert all(r -> winding_number(r) == 2, ct_meeting)
@assert norm(solution(ct_meeting[1]) - solution(ct_meeting[2]), Inf) < 1.0e-8
display(first(ct_meeting))

# %% [markdown]
# ### Prove that the two paths stay apart before the critical value
#
# Stop again at $2-2^{-8}$. Save the enclosures for each step.
# Use them to check the separation of the last coordinates over the entire segment.
# Strands 1 and 2 in this pair start at roots 2 and 3 of the original list.

# %%
ct_pair = certify_paths(
    ct_small, ct_eight[2:3], ct_start, ct_near;
    save_tubes = true, progress = demo_progress()
)
@assert all(r -> r.certified, ct_pair)
println("Path 1 of 2  ·  Start root 2")
display(first(ct_pair))

# %%
ct_separation = separate_strands(ct_pair; coordinate = 3)
@assert !isempty(ct_separation) && all(s -> s.certified, ct_separation)
display(only(ct_separation))

# %% [markdown]
# ### Endpoint certificates and path certificates
#
# Use 12 equations and move closer to the critical value.
# First track all 4,096 roots numerically. Certify the roots at the target.
# This proves that the endpoints are distinct. It leaves the connection to each start open.

# %%
ct_F, ct_starts = ct_inverse(12)
ct_d = length(ct_starts)
ct_target = ComplexF64[2 - 2.0^-16]
ct_numeric = solve(
    ct_F, ct_starts; start_parameters = ct_start, target_parameters = ct_target,
    certify = :full, seed = 17, progress = demo_progress()
)
@assert is_complete(ct_numeric) && nsolutions(ct_numeric) == ct_d
@assert ndistinct_certified(certification(ct_numeric)) == ct_d
display(ct_numeric)

# %% [markdown]
# Now certify each path from start to finish. The tracker checks a sequence of
# enclosures along the path. Compare the step counts and inspect the longest record.
# The bar counts processed paths. Check the certified count when the bar reaches 100%.

# %%
ct_paths = demo_run(
    "Certify 4,096 paths near p = 2", () ->
    certify_paths(ct_F, ct_starts, ct_start, ct_target; progress = demo_progress())
)
@assert length(ct_paths) == ct_d && all(r -> r.certified, ct_paths)
ct_counts = [r.steps for r in ct_paths]
display(
    (;
        certified = length(ct_paths), fewest_steps = minimum(ct_counts),
        median_steps = median(ct_counts), most_steps = maximum(ct_counts),
    )
)

# %%
ct_longest = argmax(ct_counts)
println("Path $ct_longest of $(length(ct_paths))  ·  Most accepted steps")
display(ct_paths[ct_longest])

# %% [markdown]
# For an Arb box, the largest uniqueness bound can round down to zero in
# Float64. The proof uses the higher precision box in `uniqueness_arb`.
#
# Match each numerical record to the certified path with the same start number.
# The distance to the center of the final enclosure is a numerical check.

# %%
ct_error, ct_path = maximum(
    (norm(solution(r) - ct_paths[path_number(r)].end_box.center, Inf), path_number(r))
        for r in results(ct_numeric)
)
ct_tolerance = 1.0e-8
@assert ct_error < ct_tolerance
@printf(
    "Largest distance to a certified center  %.3e  ·  Path %d  ·  Tolerance %.1e\n",
    ct_error, ct_path, ct_tolerance
);

# %% [markdown]
# ### What happens if an endpoint is uncertain?
#
# The two roots of $x^2=p$ meet at zero. Turn off the endgame to
# inspect the uncertain endpoints. Compare the summary and the full report.
# A path can finish tracking without an accepted solution.

# %%
@var review_x review_p
review_fold = System([review_x^2 - review_p], [review_x], [review_p])
review_uncertain = solve(
    review_fold, [[1.0], [-1.0]]; start_parameters = [1.0],
    target_parameters = [0.0], endgame = nothing, certify = :full,
    seed = 7, progress = false
)
println(review_uncertain)
display(review_uncertain)
display(statistics(review_uncertain))
@assert nsolutions(review_uncertain) == 0 && ntracked(review_uncertain) == 2
@assert statistics(review_uncertain).unsure == 2
@assert isempty(solutions(review_uncertain)) && !is_complete(review_uncertain)

# %% [markdown]
# ## 8. Which roots can a loop exchange?
#
# The derivative of $f$ vanishes at zero. Its successive images are $-2,2,2,\ldots$.
# Start and finish at $p=0$. One loop surrounds $+2$. The other surrounds $-2$.
# Both loops have the same set of endpoints. Their permutations can differ.
# First inspect both permutations for the eight roots. Entry $i$ gives the destination of root $i$.

# %%
demo_section("8  ·  Certified permutations")
ct_positive = ComplexF64[0, 2 + 2im, 4, 2 - 2im, 0]
ct_loops = [ct_positive, -ct_positive]
ct_preview = certify_monodromy_group(ct_small, ct_eight, ct_loops; progress = demo_progress())
@assert ct_preview.certified
display(
    (;
        around_plus_two = ct_preview.loops[1].permutation,
        around_minus_two = ct_preview.loops[2].permutation,
    )
)

# %% [markdown]
# Certify both loops for the 4,096 roots. The algorithm proves that the base roots
# are distinct. It tracks every path and matches the endpoint to a unique base root.
# It computes the order of the group generated by these two permutations.
# The bar restarts for each loop. Expect 4,096 matches per loop and 8,192 in total.
# Compare the certified paths with the matched endpoints for each loop.
# Use `display(ct_group.loops[1])` to inspect the first permutation and its step counts.

# %%
ct_group = demo_run(
    "Prove two permutations of 4,096 roots", () ->
    certify_monodromy_group(ct_F, ct_starts, ct_loops; progress = demo_progress())
)
@assert ct_group.certified && is_transitive(ct_group)
@assert group_order(ct_group) == 2ct_d
@assert all(l -> l.inferred_last_root == 0 && length(l.path_results) == ct_d, ct_group.loops)
display(ct_group)

# %%
display(ct_group.loops)

# %% [markdown]
# By combining the two loops, we can move root 1 to any root. The loops also preserve pairs.
# Each pair contains opposite values of $z_n$. Both values give the same $z_{n-1}$.
# Check the pairs from the group calculation against the original numbering.

# %%
ct_pairs = only(minimal_block_systems(ct_group))
@assert ct_pairs == [[k, ct_d + 1 - k] for k in 1:(ct_d ÷ 2)]
display((; number_of_pairs = length(ct_pairs), first_three = first(ct_pairs, 3)))

# %% [markdown]
# ## Review the run
#
# Revisit a cell to compare its display with the script. Repeat a calculation
# to see its time after compilation. The Julia variables remain available.
# The files below contain the three plots, three sample points, the base load
# and a report for the four certificate candidates.

# %%
demo_section("Run summary")
demo_times()
println("\nTemporary directory on the computer that ran the demo\n", demo_dir)
println("Data     points.txt   ·   read_solutions")
println("Data     loads.txt    ·   read_parameters")
println("Plots    periodic-points.svg   ·   spring-load.svg   ·   components.svg")
println("Report   certificates.txt   ·   For inspection")
