# Can a nonlinear check replace the determinant checks?

**Keep the current checks during research.** A fixed direction can give a zero response on distinct branches. A check along the step can also miss an exchange. No experimental rule passed all tests.

This study uses PR #764 at `f68163e6` and PR #788 at `24c9f845`. The benchmark code is in this directory. The [study script](probe_study.jl) changes methods only in its Julia process. The package source and solver defaults are unchanged.

## Measurements

I used Julia 1.13.3 with one BLAS thread. I ran the same [framework](framework.jl) on both PRs and on seven variants of PR #764. Each variant keeps the predictor, precision selection and Newton convergence tests. Each disables the determinant checks. The optional S11 experiment is separate.

| Tracker | Diagnostic trials passed out of 364 | Wrong assignments in diagnostics | Other failures in diagnostics | Wrong assignments in 83,664 paths | Paths that stopped in 83,664 |
|---|---:|---:|---:|---:|---:|
| PR #764 | 338 | 103 | 13 | 0 | 0 |
| PR #788 | 330 | 73 | 3 | 1,020 | 0 |
| `none` | 108 | 1,394 | 7 | 56,596 | 0 |
| `global` | 319 | 382 | 13 | 0 | 0 |
| `coordinate` | 334 | 94 | 13 | 0 | 0 |
| `uniform` | 340 | 21 | 13 | 0 | 0 |
| `power` | 326 | 23 | 61 | 0 | 52,101 |
| `growth` | 342 | 13 | 15 | 0 | 0 |
| `conjugate` | 346 | 10 | 14 | 0 | 0 |

One diagnostic trial can follow many paths. A wrong assignment means that the tracker reported success outside the specified tolerance for the assigned root. Other failures include stops, reverse errors and failed numerical checks. Some checks test a component even if the experimental tracker does not use it. S14 reports the 83,664 paths separately. These deliberately difficult systems do not estimate error rates in ordinary use.

### Independent references

The small [reference](golden.tsv) has 63 certified paths. It includes 14 new paths on four systems. The original 49 records are unchanged. Each trial keeps the assignment to the original start, including when the start order changes.

| Tracker | Correct assignments out of 603 comparisons | Wrong assignments |
|---|---:|---:|
| PR #764 | 603 | 0 |
| PR #788 | 514 | 89 |
| `uniform` | 603 | 0 |
| `growth` | 603 | 0 |
| `conjugate` | 603 | 0 |

S13 also tests the default solver and a stricter round trip. On `phase_reverse`, PR #788 returned two distinct certified roots. Both reverse checks passed. Both assignments were wrong. Keep the existing path certificates as the reference. A strict solve can provide a useful consistency check.

### Sample from the 46 systems

The saved sample contains 2,484 starts. Certified continuation succeeded for 2,301 starts in 45 systems. It reached the step limit on 165 starts and reported a singularity on 18. No start in `rc_circuit_badly_scaled_issue414_instance` had a successful certificate. I checked the input keys and start indices against the frozen index.

All six configurations below matched every one of the 2,301 certified targets under both strict and first-pass settings. These are direct scalar runs. They exclude solver recovery and the endgame.

| Tracker | First-pass accepted steps | First-pass rejected steps | First-pass cost units | Strict cost units |
|---|---:|---:|---:|---:|
| PR #764 | 96,623 | 4,010 | 100,683 | 224,218 |
| `none` | 93,650 | 4,332 | 98,750 | 226,743 |
| `global` | 95,256 | 6,208 | 101,569 | 224,073 |
| `uniform` | 155,732 | 45,047 | 200,934 | 281,924 |
| `growth` | 161,066 | 40,237 | 201,454 | 283,851 |
| `conjugate` | 161,521 | 40,420 | 202,109 | 283,366 |

The `growth` rule used 2.00 times the first-pass cost units of PR #764. The `uniform` rule already used almost as many units. Cost units weight steps by precision. They do not measure elapsed time or the extra evaluation and solve for each probe. The sample alone did not detect the risk of removing the checks. The analytic sweep exposed 56,596 wrong assignments with `none`.

## Mathematical tests

### 1. Compare the nonlinear remainder

For a fixed direction $v$ and a regular square system, define

$$
W(x,t;v) = J_xF(x,t)^{-1} \big(F(x+v,t)-F(x,t)\big)-v .
$$

Replacing $F$ by $A(t)F$ leaves $W$ unchanged in exact arithmetic if $A(t)$ is invertible. The factors cancel because both evaluations use the same parameter. The determinant of the Jacobian acquires the factor $\det A(t)$. The cancellation argument does not apply to a general weighted least-squares solve.

The implementation freezes the variable scale $D$ per segment. It compares $D^{-1}W(x,t;Dv)$ at consecutive Newton linearizations. Each accepted trial supplies the next reference. A rejected trial cannot change the reference.

- `none` disables the probes as well as the determinant checks.
- `global` rejects a negative real inner product of successive responses. Both squared norms must exceed Float64 machine epsilon.
- `coordinate` applies the same test to each coordinate. One negative component product suffices. The two versions use the original eligibility rules for probes.
- `uniform` also enables the coordinate test for scaled interpreted systems and keeps safety checks active above $\beta_\tau=0.8$. It retains the strict predictor policy there.
- `growth` adds a step cap to `uniform`. Let $L_i=\sqrt{|v_i|^2+|W_i|^2}$ in scaled coordinates. Set $R=\max_i L_{i,\mathrm{new}}/L_{i,\mathrm{old}}$. For $R>1$, cap the next step at $0.9h_{\mathrm{prev}}/(R-1)$. The distance estimate is exact if the response magnitude grows as the reciprocal of the remaining distance. This is a model assumption.
- `conjugate` uses the growth rule with the complex conjugate of the original direction.

In the S02 test with a second nearby pair of roots, the global check missed 284 assignments. The coordinate check missed eight. A large response in a stationary coordinate can hide a reversal in the global inner product. The growth rule reduced the count to four. It also caused two stops on the S07 branch with exponent 1.5.

### 2. Test the limitation of a fixed direction

The independent equations in [S15](phase_folds.jl) set $y=1$ and, in three dimensions, $z=1$. The first equation is

$$
 (1+iat)^2 \big[(x-c(t))^2 - (t^2+e^2)- k(y-1)^2 - l(z-1)^2\big]=0 .
$$

Here $c(t)=2+t^2-t^3/3$ and $e=10^{-6}$. The terms with $k$ and $l$ vanish on the solutions. Their first derivatives vanish there too. The roots and Jacobians on both branches therefore stay fixed as these coefficients vary.

For an actual displacement $u$, the first component of the remainder at a root is

$$
 W_1 = \frac{u_1^2-k u_2^2-l u_3^2}{2(x-c(t))}.
$$

With $l=0$ and $k=(u_1/u_2)^2$, both branches give zero. In three dimensions the original displacement has components proportional to $(w e^{i\theta},e^{2i\theta},e^{3i\theta})$. Choose $k=2w^2\cos(2\theta)$ and $l=-w^2$. Both this direction and its conjugate give zero. The test fixes the coefficients using the original direction, independently of the tracker under test.

Certified continuation confirmed all 18 positive branches. PR #764 missed four in direct tracking. Its default solver returned the correct assignment in all 18 cases. The `growth` and `conjugate` experiments missed nine and six direct assignments respectively. Both missed all three examples designed to cancel both directions.

### 3. Test the distance estimate

For a single power $x=C+(d-s)^\alpha$ with nonzero first and second Taylor coefficients,

$$
 z=3x_3/x_2-2x_2/x_1=1/d,\qquad
 \operatorname{Re}(\overline{z}x_3/x_2)=(2-\alpha)/(3|d|^2).
$$

The `power` experiment changes the `uniform` proposal. It uses $0.9/|z|$ as a cap when $\operatorname{Re}z>0$ and the second expression is positive. It passed all five S07 step tests around the exponent threshold. It also stopped on 52,101 paths in S14 and on two smooth turning tests. A small first derivative at a regular turn can make $x_2/x_1$ arbitrarily large. Three local coefficients alone do not establish that the single-power model applies.

### 4. Test the displacement between successive points

[The secant experiment](secants.jl) observes accepted steps without changing them. Set $u=x_{\mathrm{new}}-x_{\mathrm{old}}$. Compare the remainders for $u$ at the old point and $-u$ at the new point. A negative real inner product flagged all four branch changes in 674 accepted S15 steps on PR #764. There were no false alarms on those steps.

Two independent examples bound this result.

1. For $(x-2-1.25t)^2=t^2+(3/8)^2$, the positive branch goes from 2 to 3.25 as $t$ goes from $-1/2$ to $1/2$. The wrong endpoint is 2. The displacement to that root is zero.
2. For $F=x-t+t(x-t)^2$, the regular branch is $x=t$ with Jacobian 1. The remainder is $t u^2$. It reverses sign at zero even on this straight path.

The tests certify both correct paths. The first example presents an intentionally wrong candidate to the check. It does not claim that the tracker took that step.

## Decision

Use the new tests for future changes. Keep the experimental rules outside the solver. A single direction can miss a branch change. The sign of a remainder can also change on a regular path. The next question is whether a bound on the Newton correction over the **entire proposed segment** can detect an ambiguous step at an acceptable cost. Any such rule must pass the cancellation and straight-path controls.

## Reproduction

Use the [reference generation commands](README.md) first. Use the same benchmark files with a separate Julia project for each solver revision. The framework returns 1 for known findings and still writes the TSV. Check the report before treating this as an expected failure. Use a fresh process for each study mode.

```sh
D=benchmarks/robustness
julia --project=. --startup-file=no -t2 "$D/framework.jl" --out "$OUT/current.tsv"
julia --project="$PR788" --startup-file=no -t2 "$D/framework.jl" --out "$OUT/pr788.tsv"
for mode in none global coordinate uniform power growth conjugate
do
    julia --project=. --startup-file=no -t2 "$D/probe_study.jl" "$mode" --out "$OUT/$mode.tsv"
done
julia --project=. --startup-file=no -t1 "$D/secants.jl"
julia --project=. --startup-file=no -t4 "$D/probe_study.jl" growth --certified "$OUT/reference" "$OUT/growth"
python3 "$D/check.py" "$D/golden.tsv" "$OUT/growth"
julia --project=. --startup-file=no -t1 "$D/probe_study.jl" growth --direct "$SAMPLE_REFERENCE" "$INPUTS" 64 > "$OUT/growth-direct.tsv"
```

Set `PR788` to a checkout of `24c9f845` with the same dependencies. Set `SAMPLE_REFERENCE` to the saved 46-system reference from the [original measurements](results-605e4e87.md). Use a separate directory for the small reference. Compare the ordered system, input ID, start index and option fields before summing the work.
