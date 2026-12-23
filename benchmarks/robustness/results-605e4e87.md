# Regular path assignments before the three fixes

The reference and all measurements in this report use [commit 605e4e87](https://github.com/JuliaHomotopyContinuation/HomotopyContinuation.jl/commit/605e4e875b5d4646313551642c48e4c685a7dfbf) on an Apple M4 with Julia 1.13.3. The tests use one BLAS thread. The solver code is unchanged.

## Three failures with known roots

The certified tracker proved all 49 paths on eight small systems. Each path also has an independent formula for its root. With the ordinary `solve` defaults, all 49 paths reported success. **Ten reached the wrong root.** The same ten failed the assignment check when the solver certified the endpoints and ran all reverse checks.

| Example | Change | Evidence | Location |
|---|---|---|---|
| Narrow rational turn, gap `1e-22` | Seven starts to eight | The first seven assignments changed. All eight were wrong. All reverse checks passed. | The batch returned the wrong roots at the boundary. The scalar replay with the same scale stopped. With seven starts the solver retried and recovered. |
| Flat derivatives at the boundary | Compare the boundary and the target | Both paths reached the right boundary points. The endgame exchanged the two roots. | The reverse check covered only the segment to the boundary. |
| Cubic turn | Reduce the initial step from `0.05` to `0.0495` | Both assignments changed. Both roots still passed endpoint certification. Both reverse checks reported a mismatch. | The scalar tracker changed branches before the boundary. |

These are deliberately difficult cases. Their failure rate is unsuitable for estimating the frequency of failures in ordinary systems.

### One floating-point increment

For the cubic example, let `u = 2p³ − 1`. The two roots are `±(u − 0.25i) / hypot(u, 0.25)`. The parameter runs from −112 to 16. The first pass ends at 3.2. I used bisection between the two initial step sizes to isolate adjacent Float64 values.

| Initial step | Accepted | Rejected | Result for both starts |
|---|---:|---:|---|
| `0.04967359808426127` | 16 | 0 | Wrong root |
| `0.04967359808426128` | 21 | 2 | Correct root |

At accepted step 10, both runs have `p ≈ −0.301`. The first run accepts a step to `p ≈ 0.947` and the error increases from `1.84e-6` to 2. The other run rejects the trial. Its next accepted step ends at `p ≈ 0.323`. Changing the default step by one floating-point increment did not reproduce this error. The adjacent pair came from the search.

### Controls that located the failures

1. On the narrow turn, the batch accepted 25 steps without rejection. The seven-start scalar first attempt stopped after 58 accepted steps.
2. For the flat example, the first three derivatives provide little information at the boundary. Both roots were correct when the solver tracked directly to the target.
3. For the cubic example, disabling boundary forcing or halving the trust factor restored both assignments. Disabling radius expansion or switching to the coordinate predictor alone did not. These controls narrow the investigation. They do not prove which rule caused the failure.

Both direct scalar configurations reached 39 correct roots and stopped on ten paths. Neither returned an incorrect success. The direct tracker has no automatic solver retries. A stop and a wrong assignment require separate counts.

## Matched benchmark

Each of the eight runs used all 140,875 ordered starts on 46 systems. The certified reference selected up to 64 evenly spaced indices per system before any solver comparison. The sample contained 2,484 starts. The certified tracker proved 2,301 paths on 45 systems. It reached the step limit on 165 paths and returned `singular` on 18. Neither code proves a path assignment.

All eight runs matched all 2,301 certified assignments. Both direct scalar configurations also matched all 2,301. **101 sampled paths with a regular result in the base run still lack a path certificate.** The other unsampled results have only the comparisons between runs.

| Change from the eight-worker base run | Changed status | Changed work |
|---|---:|---:|
| Previous Float64 initial step | 1 | 416 |
| Next Float64 initial step | 1 | 397 |
| Initial step −1% | 11 | 84,289 |
| Initial step +1% | 6 | 83,719 |
| Next Float64 endgame boundary | 4 | 7,054 |
| Reverse start order | 1 | 12,854 |
| One worker | 0 | 303 |

When both runs returned a regular point, no scaled displacement exceeded `1e-8`. Work includes step counts, cost and retry stage. A change in work alone is diagnostic.

**RC circuit, issue #414.** All status changes came from the badly scaled instance. They affected 16 distinct starts on the forced linear route. For example, start 30 changed from an endgame failure to a path to infinity when the initial step changed by one floating-point increment. This comparison disabled automatic normalization. With the usual two-stage route, all eight control runs gave 96 regular results and 48 paths to infinity. No status changed. The linear reference does not apply to that route.

**Jacobian system, issue #574.** The first and second calls differed in endgame work for 259 singular paths and 44 paths to infinity. The first attempt counts did not change. The effect also occurred with one worker on both calls. Later calls with one and eight workers agreed. The unchanged eight-worker repeat also reproduced the 303 differences. No path classification changed in these repeats.

## Decision rule

Require zero wrong assignments and zero lost regular paths on the certified set. Investigate every change of status or large displacement outside that set. Keep the same reference when testing a fix. Run the unchanged control before attributing a work difference to the change. See [the reproduction instructions](README.md).

## Retest with the same references

The [solver fixes](https://github.com/JuliaHomotopyContinuation/HomotopyContinuation.jl/commit/dfc9f79f2d10c51f7ddde3d8f2218c3a43c11b0a) kept the existing scalar and SIMD decision rules together. The SIMD predictor now uses the scalar Taylor quotient recurrence for expressions that depend only on parameters or time. The common step calculation limits the first step when the first two derivatives are negligible and there is no pole estimate. It also halves a step if the projected tangent reverses early.

| Small test | Original wrong assignments | After the fixes |
|---|---:|---:|
| 49 default solver paths | 10 | 0 |
| 480 comparisons across all solver trials | 85 | 0 |

These counts overlap. Direct tracking still stops on ten paths in each configuration. Solver recovery completes those paths. The two adjacent initial steps on the cubic example now give the same correct assignment.
