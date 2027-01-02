# Wrong endpoints at commit 605e4e87

This report describes three types of wrong endpoints that were found at [commit 605e4e87](https://github.com/JuliaHomotopyContinuation/HomotopyContinuation.jl/commit/605e4e875b5d4646313551642c48e4c685a7dfbf), before they were corrected. We used an Apple M4, Julia 1.13.3 and one BLAS thread. The method is explained in [Does every path end at the correct solution?](README.md).

## Three examples

There are eight small systems with 49 paths. All of these paths were certified, and there is also a formula for each endpoint. With the default options `solve` reported success for all 49 paths, but ten endpoints were wrong. The same ten endpoints were wrong when the endpoints were certified and all paths were tracked backwards.

| Example | Change | Result | Where the error occurred |
|---|---|---|---|
| Narrow turn of a rational curve, distance `1e-22` | Eight instead of seven start solutions | The first seven endpoints changed, and all eight were wrong. Tracking backwards did not show this. | The tracker for several paths returned the wrong solutions at the beginning of the endgame. The tracker for a single path with the same scaling stopped. With seven start solutions the paths were therefore tracked again, and the result was correct. |
| Small derivatives at the beginning of the endgame | Compare this point with the target | Both paths were correct up to this point. In the endgame the two solutions were exchanged. | Tracking backwards only tests the path up to the beginning of the endgame. |
| Turn of a cubic curve | Initial step `0.0495` instead of `0.05` | Both endpoints changed, but they could still be certified as solutions. Tracking backwards showed the error for both of them. | The tracker for a single path changed the branch before the endgame. |

These examples were constructed to be difficult. They don't show how often such an error occurs for other systems.

### Two neighboring step sizes

In the example with the cubic curve let u = 2p³ − 1. The two solutions are ±(u − 0.25i) / √(u² + 0.25²), and the parameter p goes from −112 to 16. The endgame starts at p = 3.2. By bisection we found two neighboring floating-point numbers for the initial step, for which the results are different.

| Initial step | Accepted | Rejected | Result for both starts |
|---|---:|---:|---|
| `0.04967359808426127` | 16 | 0 | Wrong root |
| `0.04967359808426128` | 21 | 2 | Correct root |

In both cases p ≈ −0.301 at the tenth accepted step. With the smaller initial step, a step to p ≈ 0.947 is accepted, and the error increases from `1.84e-6` to 2. With the larger one this step is rejected, and the next accepted step ends at p ≈ 0.323. If the default initial step is replaced by the next floating-point number, the error does not occur.

### Further experiments

1. For the narrow turn the tracker for several paths accepted 25 steps and rejected none. With seven start solutions the tracker for a single path stopped after 58 accepted steps.
2. In the second example the first three derivatives are almost zero at the beginning of the endgame. If the solutions are tracked directly to the target, both endpoints are correct.
3. For the cubic curve both endpoints were correct after `boundary_forcing` was switched off or the factor for the trust region was divided by two. It was not sufficient to switch off the expansion of the radius or to use the coordinate predictor. This does not prove which part of the algorithm caused the error.

If the tracker is used without `solve`, then 39 endpoints were correct for both sets of options, and it stopped for the other ten paths. There were no wrong endpoints. The tracker does not repeat a path with other options, and one should distinguish a path that stopped from a path with a wrong endpoint.

## Matched benchmark

In each of eight runs all 140,875 paths of the 46 systems were tracked. Up to 64 start solutions with evenly spaced indices were chosen for each system before the runs, in total 2,484. Of these, 2,301 paths in 45 systems were certified. For 165 paths the maximal number of steps was reached, and for 18 paths the result was `singular`. In both cases nothing is known about the endpoint.

All 2,301 certified endpoints were correct in all eight runs, and also for the tracker with both sets of options. There are 101 chosen paths with a regular endpoint that could not be certified. For the paths that were not chosen, we can only compare the runs with each other.

The first run used eight threads. The next table shows the number of paths that changed.

| Change from the eight-worker base run | Changed status | Changed work |
|---|---:|---:|
| Previous Float64 initial step | 1 | 416 |
| Next Float64 initial step | 1 | 397 |
| Initial step −1% | 11 | 84,289 |
| Initial step +1% | 6 | 83,719 |
| Next Float64 endgame boundary | 4 | 7,054 |
| Reverse start order | 1 | 12,854 |
| One worker | 0 | 303 |

If both endpoints were regular, the distance between them was never greater than `1e-8`. Here, the work consists of the numbers of steps, the cost and the number of attempts. A change of the work is not an error.

For the RC circuit (issue #414) the changes of the status belong to the badly scaled instance. They concern 16 start solutions for the straight line. For example, start solution 30 was a failure in the endgame and became a path to infinity after the initial step was replaced by the next floating-point number. In this comparison the automatic normalization was switched off. With the usual path, which has two segments, there were 96 regular solutions and 48 paths to infinity in all eight runs, and no status changed. The reference for the straight line can't be used for this path.

For the Jacobian system (issue #574) the first and the second run needed a different number of steps in the endgame for 259 singular paths and 44 paths to infinity. The number of steps before the endgame was the same. This also happened when both runs used one thread. Later runs with one and with eight threads were equal. The 303 differences were also found when the run with eight threads was repeated. The classification of the paths did not change.

## When a change is accepted

There should be no wrong endpoints and no lost regular paths among the certified paths. For the other paths, every change of the status and every large distance should be examined. A correction is tested with the same reference, and the run without the change should be repeated before a different number of steps is explained by the change. The commands are given [here](README.md).

## Results after the correction

In the [correction](https://github.com/JuliaHomotopyContinuation/HomotopyContinuation.jl/commit/dfc9f79f2d10c51f7ddde3d8f2218c3a43c11b0a) the trackers for one and for several paths use the same rules. The predictor for several paths now computes the Taylor coefficients of quotients that only depend on parameters or time as the one for a single path. Furthermore, the first step is limited if the first two derivatives are almost zero and the distance to the next pole could not be estimated, and a step is divided by two if the projected tangent changes its direction too early.

| Small test | Original wrong assignments | After the fixes |
|---|---:|---:|
| 49 default solver paths | 10 | 0 |
| 480 comparisons across all solver trials | 85 | 0 |

The 49 paths are contained in the 480 comparisons. The tracker alone still stops for ten paths with both sets of options, and `solve` tracks them again successfully. For the two neighboring initial steps the endpoints for the cubic curve are the same now, and they are correct.
