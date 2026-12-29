# Certification

We provide support for certifying non-singular solutions to polynomial systems.
See the following article for details of the method.

Breiding, P., Rose, K. and Timme, S. "Certifying zeros of polynomial systems using interval arithmetic." arXiv:2011.05000

## Certify

For projective solutions, the certificate describes a representative on
an affine chart. The normalization equation has real coefficients in each
group of homogeneous variables. Thus a real projective point has real
coordinates on this chart, even if the input uses a complex scale.
For a result iterator, the producer normalizes each candidate before it
passes the batch to the certification workers.

```@docs
certify
certify_summary
CertifyOptions
```

## CertificationResult
By default, [`certify`](@ref) returns a [`CertificationResult`](@ref) for a list of candidates.

```@docs
CertificationResult
```

## Certification summary

Use `summary = true` to keep the counts without keeping all certificates in
memory. This option also works with a result iterator. The same functions
give the counts for a summary and a full result.

```@docs
CertificationSummary
```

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

[`nreal_certified`](@ref) counts proven real roots. [`ncomplex_certified`](@ref)
counts proven nonreal roots. The number of certified candidates with undecided
reality is `ncertified(S) - nreal_certified(S) - ncomplex_certified(S)`.
This count excludes failed candidates.

Check [`distinctness_proven`](@ref) before you use the distinct counts.
If it returns `false`, two classes can still represent the same root.
The field `S.undecided` refers to this question of equality.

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

Check [`is_certified`](@ref) first. For a certified root, [`is_real`](@ref)
and [`is_complex`](@ref) test the two possible proofs. If both return `false`,
the reality of the root is undecided.

The display gives the verdict first. For a certified root it also gives
the precision and the largest radius before and after the Krawczyk step.
For an Arb box, this is the largest radius of a real or imaginary interval.
For more than three coordinates, the display gives a preview of the candidate.
Use `show(IOContext(stdout, :limit => false), "text/plain", c)` to see the
full candidate and both proof regions for certificate `c`.
[`save`](@ref) writes a text report for inspection and keeps the v2 field order.
Use [`write_solutions`](@ref) and [`read_solutions`](@ref) to exchange coordinates.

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
