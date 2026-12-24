# Certification

We provide support for certifying non-singular solutions to polynomial systems.
See the following article for details of the method.

Breiding, P., Rose, K. and Timme, S. "Certifying zeros of polynomial systems using interval arithmetic." arXiv:2011.05000

## Certify
```@docs
certify
```

## CertificationResult
The result of [`certify`](@ref) is a [`CertificationResult`](@ref):

```@docs
CertificationResult
```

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

Use [`is_real`](@ref) to check whether the certificate proves that the solution
is real. If both `is_real(c)` and `is_complex(c)` are false, the test was inconclusive.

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

The [first example in the introduction](https://www.juliahomotopycontinuation.org/guides/introduction/#a-first-example)
has 18 numerical solutions. A numerical test suggests that four are real.
Use `certify` to prove that these 18 solutions are distinct and that
exactly four of them are real.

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
CertificationSummary
```

Version 3 uses a spatial index to compare certified roots. The binary space
partition (`bsp`) from v2 no longer applies. This also removes the tree statistics
`nleaves`, `max_leaf_size`, `oversized_leaves`, `unsplittable_leaves`
and `nleaf_splits`. Use [`npaths`](@ref) and [`target_iterator_length`](@ref)
to compare the number of paths with the number of submitted endpoints.
Remove the iterator options `boundaries`, `coordinate`, `max_depth` and
`certify_oversized_leaves`. Version 3 accepts them for old scripts and ignores
their values. Use `batch_size` to set the number of endpoints per batch.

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
