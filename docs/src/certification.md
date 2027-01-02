# Certification

We provide support for certifying non-singular solutions to polynomial systems.
The details of the implementation are described in the article

Breiding, P., Rose, K. and Timme, S. "Certifying zeros of polynomial systems using interval arithmetic." arXiv:2011.05000

## Certify

For *homogeneous* systems, the solutions are certified on an affine chart of projective space.

```@docs
certify
certify_summary
CertifyOptions
```

## CertificationResult
The result of [`certify`](@ref) is a [`CertificationResult`](@ref):

```@docs
CertificationResult
```

## Certification summary

With `summary = true` only the numbers are returned and the certificates are not stored. This is useful for large sets of
solutions.

```@docs
CertificationSummary
```

Example: the four solutions of ``x^4=1``, where one of them is given twice.

```@example
using HomotopyContinuation #hide
@var x
F = System([x^4 - 1])
S = certify(F, [[1.0], [-1.0], [im], [-im], [im]]; summary = true, progress = false)
@assert ncertified(S) == 5 && nreal_certified(S) == 2 && ncomplex_certified(S) == 3 #hide
@assert distinctness_proven(S) && ndistinct_certified(S) == 4 #hide
@assert ndistinct_real_certified(S) == ndistinct_complex_certified(S) == 2 #hide
S
```

If [`distinctness_proven`](@ref) returns `false`, it could not be decided whether some of the certificates correspond to the
same true solution.

## IteratorCertificationResult
Certifying a [`ResultIterator`](@ref) produces an [`IteratorCertificationResult`](@ref):
```@docs
IteratorCertificationResult
```

## SolutionCertificate
A [`CertificationResult`](@ref) contains in particular all [`SolutionCertificate`](@ref)s:
```@docs
SolutionCertificate
certificates
distinct_certificates
distinct_solutions
is_certified
is_complex
is_positive
solution_candidate
initial_solution
certified_solution
certified_solution_interval
certified_solution_interval_after_krawczyk
certificate_index
solution_approximation
```

If both [`is_real`](@ref) and [`is_complex`](@ref) return `false`, it could not be decided whether the solution is real.

```@example
using HomotopyContinuation #hide
@var x
F = System([x^2 - 4])
R = solve(F; seed = 17, show_progress = false)
C = certify(F, R; show_progress = false)
@assert distinctness_proven(C) && ndistinct_real_certified(C) == 2 #hide
C #hide
```

### Example with real and nonreal solutions

We take the [first example](https://www.juliahomotopycontinuation.org/guides/introduction/#a-first-example) from our
introduction guide. We obtain 18 solutions and it seems that 4 solutions are real. However,
this is based on heuristics. To be absolutely certain we can certify the result.

```@example
using HomotopyContinuation #hide
@var x y
f₁ = (x^4 + y^4 - 1) * (x^2 + y^2 - 2) + x^5*y
f₂ = x^2 + 2x*y^2 - 2y^2 - 1/2
F = System([f₁, f₂]; variables = [x, y])
result = solve(F; seed = 17, show_progress = false)
C = certify(F, result; show_progress = false)
@assert nsolutions(result) == ndistinct_certified(C) == 18 #hide
@assert distinctness_proven(C) && ndistinct_real_certified(C) == 4 #hide
@assert ndistinct_complex_certified(C) == 14 #hide
C #hide
```

We see that there are indeed 18 solutions, that they are all distinct and that exactly 4 of them are real.

## Incremental Certified Sets
For iteratively building a certified set of distinct solutions, use [`DistinctCertifiedSolutions`](@ref)
and [`add_solution!`](@ref). This API can be updated batch-by-batch and merged in memory with
[`merge!`](https://docs.julialang.org/en/v1/base/collections/#Base.merge!).

```@docs
DistinctCertifiedSolutions
add_solution!
distinct_certified_solutions
distinct_certified_solutions!
stats
ncertified_distinct
```

## Helper functions

```@docs
ncertified
nreal_certified
ncomplex_certified
ndistinct_certified
ndistinct_real_certified
ndistinct_complex_certified
nprocessed
nduplicates
nnotcertified
npaths
start_iterator_length
target_iterator_length
save
show_straight_line_program
certification
distinctness_proven
duplicate_groups
```

## Certification cache

```@docs
CertificationCache
certification_parameters
certify_solution
```

## Duplicate points

```@docs
duplicates!
DuplicateResult
nclusters
HomotopyContinuation.newton_estimate!
HomotopyContinuation.newton_estimates!
HomotopyContinuation.NewtonEstimate
HomotopyContinuation.find_duplicates
```
