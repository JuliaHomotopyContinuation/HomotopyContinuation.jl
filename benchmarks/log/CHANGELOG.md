# Changelog of measured changes

Newest first. Each entry: commit, rung, what changed, and the effect on robustness and
cost, with a pointer to the rows in `runs.tsv` (filter by `commit` and `label`).

## 998af15 — D1: structural Schur LU and boundary forcing on by default

`WNDR_SCHUR` now defaults to on (`WNDR_SCHUR=0` forces dense LU) and
`EndgameOptions(boundary_forcing = true)`; the harness switch is `WNDR_BOUNDARY_FORCING=0`.
Evidence is Astra's paired runs at `241459b` (`numerical_241459b.tsv`): 69.64 → 47.60 s
plain, 73.93 → 51.74 s scaled, every regular endpoint on the same certified root, 493
nonregular records unchanged, stress 223/228 and monodromy unchanged. `Pkg.test()` passes
with the new defaults.

**Matched rerun at `998af15`** (`matched_998af15.tsv`, `benchmarks/matched/run.sh
wndr-interpreted` + `certify`): 80,382 distinct certified (as at `dfbf413` / `cddebf1`), warm
totals 41.38 / 41.51 / 41.45 s (`cddebf1`: 67.6–68.2 s), first calls 115.4 s, external
verification 21.7 s. HC.jl rows from `matched_dfbf413.tsv`: `:none` 355.4 s, `:all` 267.4 s
(sum of warm medians; wndr 41.4 s). Still slower than HC.jl on RC #414 (2.29 vs 0.99 s, 76
vs 9 zeros) and on the smallest systems. README benchmark section and chart rebuilt from
these files.

## 71a0291 / 241459b — relative Newton forcing only before the endgame boundary (keep, opt-in)

After two fresh strongly contracting Float64 updates, use the relative forcing
criterion tested in `6f9924c` only on interior steps of the first pass to the
boundary. Do not relax direct tracking, initial or final refinement, retracks,
polish or confirmation. The public switch is `EndgameOptions(boundary_forcing=true)`;
default false. The first pass still tracks each input independently.

Public API, `WNDR_SCHUR=1` plus boundary forcing vs both off: all 40 warm
`solve(...; workers=1, certify=:full)` calls, one interpreted Julia/BLAS thread,
averaged over two opposite orders: **69.64 → 47.60 s plain (1.463×)**;
**73.93 → 51.74 s scaled (1.429×)**. Pooled **1.445× wall and 1.446× CPU**.
Plain four-bar 1.82×, Steiner 1.45×, Fano 1.04×, RC instance unchanged. A separate
more heavily loaded four-arm sweep gave 1.515× plain and 1.465× scaled; this
does not establish the requested 1.5× across both scales. See `numerical_241459b.tsv`
and `numerical_screens_29be2e9.tsv`; warm-ups excluded in both.

Independent HC joint certificates matched the dense root at **all 80,382 regular
starts** on each scale. No new failures, no nonregular confirmation changes on
any of the 493 nonregular starts per scale. Stress 223/228 vs HC 188, all 9,960
classifications unchanged. Both 10-loop returns remained bijective on every loop.
The public switch preserved all ordered endpoints/statuses, tested metadata and
certificate classes bitwise vs the measured opt-in and off prototypes, and all
nontiming stress fields vs the opt-in prototype. All 180 analytic near-collision
lifts and the flat two-sheet control reached the expected ordered endpoints.

## a983c43 / fc17344 — larger step for regular finishes with strict per-path fallback (reject)

Try the larger first step only in an initial regular finish. Restart the unchanged
strict prefix from the same boundary on failure. With six speculative attempts,
all 80,382 regular starts per scale matched baseline in joint HC certification;
all 986 nonregular confirmations across scales, all 9,960 stress confirmation
flags, and all 120 endgame-on/off certified loop legs passed. Fano and generic
Steiner were faster in the initial screen; four-bar and Steiner-real g2 slower.

An analytic control overturned the corpus result: two regular paths with different
endpoints have three vanishing derivatives at the boundary. Two half-chord steps
with zero final Newton update **exchanged both endpoints**. Each passed the regular
finish and Krawczyk certificate, so there was no fallback or conflict. The strict
finish took 26 steps per path and preserved start order. With the full 150-step
probe budget, a second control also swapped both starts, this time on a seven-attempt
finish where the six-attempt version fell back correctly. Neither shortcut belongs
in `solve`. See the `boundary finish preserves sheet order` regression.

The full-budget candidate also passed both 40-scenario ordered HC comparisons,
223/228 stress cases and 120/120 certified loop legs on the standard corpus.
It removed a successful confirmation on two stress paths classified at infinity.
Unpaired gate costs: 45.82/49.93 s plain/scaled, not a speedup measurement.

## d952b2f prototypes — directional step control, one-LU Newton, proof-first finish (reject)

All three ran the plain and scaled 40-case harness, external HC certification,
228-system stress suite and both ten-loop regressions. Each reached the same
80,382 regular roots **by start** on each scale; all prescribed loops completed
with zero lost paths. Full-set counts hid reasons to reject two of the trackers:

- Direction-dependent pole clearance: 1.001× over dense on three full solves.
  Fewer accepted steps, 46% more rejections. Four new Float64-only failures;
  Lagrange stress path 277 changed from `at_infinity` to `endgame_failed`.
- One-LU convergence check (`acb0f56`): 24.639 → 24.682 s across six direct
  and boundary workloads. Steiner-real g2 direct start 545 recovered its own
  root, but 2250 switched to root 3222. Joint HC certification confirmed the
  switch despite equal counts. No stress classification changes.
- Set-wide proof-first regular finish (`9593aa3`): 27.805 → 28.455 s on nine
  warm paired cases. The late fallback repeated earlier work: Steiner-real g2
  and g3 slowed 23.6% and 33.1%. No ordered root or classification loss;
  scaled wrapper fell back. All 120 loop legs (endgames on and off) passed.

## 6f9924c / 65a0725 — unrestricted relative Newton forcing (reject)

After two contracting Float64 Newton steps, accepted an interior update with
contraction Θ ≤ 1/32 when its estimated remaining error Θ‖Δ‖/(1−Θ) was below
both the previous update divided by 1,000 and the square root of the tolerance.
With dense LU, direct Steiner-real g2 lost start 2280. With Schur, paired full
solves took 70.25 → 47.33 s plain, 74.68 → 51.42 s scaled, but four-bar g1
certified only 8,650 of 8,652 on each scale. In both versions Lagrange stress
failures increased from 3 to 16 although the stress judge stayed at 223/228.

## 95952d0 / 29be2e9 — length-scaled finish and confirmation step (do not promote)

Start the length-0.1 finish chord with an initial fraction of 0.5 instead of
0.05, leaving the pole bound and step budgets intact. Tested with Schur and
with Schur plus boundary-only forcing. Both arms preserved all 80,382 ordered
regular HC classes on each scale, 223/228 stress verdicts and all loop returns.
Nevertheless **47 → 48** plain RC confirmations exhausted their budget. Scaled
exhaustions fell from 90 to 81 across all systems. Five plain #502 confirmations
changed from `success` to `step_size_too_small`; one changed the other way. The
combined variant measured 1.502× pooled under load, but does not qualify.

## fab8639 — pivoted local elimination from symbolic Jacobian sparsity (keep, opt-in)

`WNDR_SCHUR=1`: find disjoint triples of equations with two local unknowns per
triple. Pivot within each triple, factor the remaining global block, and reuse
the factors for Newton and the three Taylor right-hand sides. Fall back to the
original dense LU on weak local pivots or failed global factorization. No equation
rewrites, changes to extended precision, symmetry, or inferred path endpoints.

Warm full `solve` including `certify=:full`, one interpreted Julia/BLAS thread,
two oppositely ordered pairs on the same 40 sets: **73.03 → 53.01 s plain**,
**77.59 → 57.41 s scaled** (1.364× pooled). Twelve four-bar/Steiner targets
qualified; the other 28 used dense LU. Independent HC joint certification agreed
on the same root for all 80,382 regular starts per scale; 493 nonregular points
per scale were bitwise unchanged. Three regular confirmation flags changed.
All 9,960 stress paths unchanged (223/228 judged correct; none eligible), both
10-loop series complete and bijective with endgames both on and off. To exercise
eligible non-benchmark systems, 592 analytic branches with permuted rows/columns,
changing local pivots and two conditioning levels all matched their ordered roots.
Raw paired rows and controls: `.amp/in/schur26/{suite.log,joint.log,REPORT.md,manufactured.jl}`.

Two further hypotheses stopped before source implementation. Exploiting single-entry
global columns roughly halved Schur assembly time on four-bar but did not accelerate
local recovery; profile-weighted projection only 0.46–0.62 s saved per suite. Reusing
every consecutive parameter preparation could save an estimated 0.408/0.403 s
plain/scaled. The implicit two-stage RC solve uses linear chords: no harness path
paid the much higher preparation cost measured on an explicit geometric Fano control.

## ae4f29b / 075b07b / 7f943bf — predictor alternatives (reject)

- Padé(3,1) reused the LU for one extra Taylor coefficient and solve. Four-bar,
  Fano and Steiner-real boundary tracking: 11.140 → 10.252 s (1.087×), and Fano
  slowed. All 80,382 certified roots on both scales, 223/228 stress and 60/60
  certified loop legs. Lagrange start 709 lost its infinity classification.
- A least-squares common denominator avoided the fourth solve: 11.185 → 10.455 s
  (1.070×); rejections more than doubled. Same full certificates, stress and loops,
  no ordered stress classification loss. Neither predictor changes the default.
- A previous-LU residual precorrection before fresh Newton took 12.54 s vs 11.11 s
  for the three boundary populations. The full gates passed, including both
  10-loop bijections, but did not justify the extra work.

## d952b2f — cost at fixed robustness (targeted screens, no change to defaults)

Keep the first-pass, precision ladder and confirmation policy fixed when measuring
throughput. `workers=8` on an M4 Max with eight Julia threads and single-thread BLAS
took 1.82 vs 10.44 s on four-bar, 0.47 vs 2.29 s on RC #414 and 0.36 vs 2.38 s on
#574 (`:mild`, warm). Across four rotated repeats, per-start endpoints, classifications,
windings, cluster IDs, confirmation statuses, certificate classes and undecided pairs
matched serial. Eight-worker/serial process CPU ratios were 1.01, 1.11 and 0.92.
These are latency gains, not equivalent reductions in compute. RC needs `:full` for
proofs: its 76 regular endpoints do not pass the final `:mild` certificate.

With `certify=:full` timed inside each solve, one/eight workers took 11.06/1.84 s
on four-bar (8,652 distinct), 2.35/0.50 s on RC (76), and 2.17/0.35 s on #574
(348). All ordered checks matched again. Paired median speedups 5.97×, 4.69×,
6.10×; eight-worker/serial CPU ratios 0.95, 1.10, 0.92. Four warm pairs per case.

Four forward/reverse warm repeats, serial, same inputs, `finish_budget=150`. Times
are default solves in seconds, excluding the subsequent joint full certification.
Each cell gives wall / distinct certified regular / nonregular with confirmation
budget exhausted. A shorter budget can keep the root count while losing evidence.

| Confirmation steps | RC #414 | #574 |
|---:|---|---|
| 2,000 | 2.30 / 76 / 47 | 2.13 / 348 / 12 |
| 1,024 | 1.41 / 76 / 48 | 2.02 / 348 / 18 |
| 512 | 0.95 / 75 / 49 | 1.84 / 348 / 48 |
| 256 | 0.65 / 60 / 78 | 1.71 / 348 / 48 |

At 1,024 neither case changed any path's kind or regular-root correspondence. Merely
lowering the initial finish budget to 32 with confirmation still at 2,000 lost one
RC root; raising it to 512 slowed both cases. Do not promote either change.

The four four-bar targets account for 38.46 of 67.87 s (sum of per-case medians) in
`matched_cddebf1.tsv`. Float64 LU factorization appears in 2,949/6,300 solve samples
on the base target. Skipping a trailing update when both complex pivot entries are
zero saved 11% of factor time over 64 actual Jacobians, but cost 2% on dense controls
and changed a signed zero on an identity-matrix control. Static dimension alone was
1–3% slower. Neither kernel was promoted or measured as a solver speedup.

## cddebf1 — distinguish variables named e/E from Euler's constant (kept)

Before: on `e² − exp(2.0)`, the evaluator lowered the variable's square as exp(2),
and `certify` accepted a uniqueness box at 100 (actual residual 9,992.61). The IR
now checks the symbolic constant, not its printed name. Both interpreted and compiled
evaluation agree with ordinary powers; `certify` rejects 100 and certifies ±√exp(2.0).
No benchmark equation was edited. On the integrated `final26` run, every one of
80,875 statuses and endpoints per scale was bitwise identical to F1. Sets took
70.5/75.2 s plain/scaled, each 40/40 complete, 80,382 vs cached HC 80,296 distinct.
Fano/four-bar loops took 63.1/248.4 s endgame-off and 80.2/278.1 s endgame-on;
all 120 legs certified, all 40 returns bijective, zero lost. Four-thread package test:
34,905 checks passed. Timings throughout this entry were measured under shared load.

The final one-thread matched **interpreted** sweep took 153.1 s first use, then
67.90, 67.59 and 68.22 s warm (bulk certificate off, another 24.55–24.70 s to verify).
See `matched_cddebf1.tsv`. The repaired Wndr verifier reproduces every external
distinct count for both scales, cached HC and all four original matched modes, with
zero undecided pairs; see `proof_cddebf1.tsv`. It reports one fewer *real* certificate
(13,114 vs HC 13,115) on the complex-parameter #647 zero root; both roots certified.

## e9a920c + 905dab9 — enclose the derivative of the actual residual (kept)

On Griffis–Duffy I, exact rational arithmetic put two different zeros strictly inside
one reported uniqueness box. HC.jl 2.22.4 accepted a false box too. Differentiating
floating coefficient atoms can round derivative coefficients before any ball is
evaluated; raising Arb precision does not repair the input program. Prepare proof
programs from the original atoms as exact binary rationals. Do not change the
tracking equations. `905dab9` also bounds high-precision input conversion independent
of ambient BigFloat precision. On 45 rational points determining the quadratic
Jacobian, the repaired program equals the exact derivative. Two sets of eight old
component certificates now give zero, as does the six-point analytic curve; isolated
controls still certify. Proof preparation took 18.2 ms on RC and 5.5 ms on Griffis–Duffy.

`certjac`: plain/scaled 70.6/73.7 s; both 40/40 complete, 80,382 vs cached HC 80,296.
Fano/four-bar loops 62.3/253.0 s, 60 certified legs, 20 bijections, zero loss. Both
this rung and `final26` score **223/228 vs HC 188/228** (70.4/70.3 s stress).
On Griffis–Duffy the old candidates inflated the judge's expected number of regular
roots. The retained solver reports 0 regular/128 singular instead of 8/120; the
positive-dimensional judge now passes both solvers. This is removal of false claims,
not eight lost isolated roots or proof of a component decomposition. Excluding that
row yields **222 vs 187 on 227**; the four genuine gains over F1 are all from T1.
The repaired verifier and HC agree on all 228 final regular distinct counts for each
solver (`stress_cddebf1.tsv`). Five cases still miss the judge: sparse10, cluster6,
eco6/7 and book_lagrange; the last and cluster6 have uncertain reference counts.

## 3e728a0 — hybrid Jacobian evaluator (benchmark opt-in; integrated as 3df4ed7)

Compile only Float64 joint residual/Jacobian calls; keep Taylor, extended precision,
and certification interpreted. On the F2 matched matrix, first set calls totaled
198.7 s instead of 2,073.7 s for fully compiled evaluation. Six alternating warm
pairs on the integrated B1 parent gave 1.249× Fano and 1.082× four-bar, with all
12 pairs faster. The 40-set unpaired timing is not evidence for a suite-wide speedup.
`hybridgate@hybrid`: 77.6/87.0 s plain/scaled. Joint HC certification with the parent
matched all 80,382 regular starts to the same certified roots at each scale; no
status changes. Stress 223 vs 187 by the legacy judge, only +1 on the invalid
Griffis–Duffy oracle (not a win). All 120 loop legs certified and 40/40 returns
bijective across endgame-on/off Fano and four-bar. Interpreted stays the default.

## 85bbb49 — require a proof of conjugation symmetry (kept)

A single real-valued probe cannot establish that F commutes with conjugation. A
linear complex system passed the old probe yet its unique zero has imaginary part
2.90e−22. Require real parameters/constants and conjugation-compatible instructions
before reporting `real=true`. This can withhold a realness claim; the root remains
certifiable as complex. `realproof` took 70.2/90.2 s, with 80,382 vs cached HC 80,296
at each scale, 40/40 complete; stress 222 vs 187 in 72.0 s.

## 283cfe1 / 27a23bb — defect controller / predictor using history (both rejected)

On 399 fixed starts the fourth-root controller with independent pole cap avoided four
rejections but raised LU/solve counts from 100,919/199,448 to 101,860/202,888. Four
of 132 Fano paths entered QD vs none at baseline. Skipping alternate cubic passes
using accepted-step history cost **118,138/218,756** (+17.1% LU, +9.7% solves).
`defect01` and `histcurv` each retained all path statuses and 80,382 vs 80,296 at both
scales; 60/60 certified loop legs and 20 bijections each. Sets took 148.3/116.4 s
and 82.5/85.0 s; stress 219 vs 187 in 61.5 and 76.9 s. The sole apparent gain vs
218 at F2 was the false Griffis–Duffy certificate. Neither candidate is on main.

## 1996578 — B1: matched set-solver measurement (kept)

`benchmarks/matched/` measures both set solvers from frozen source, identical input
hashes, one Julia/BLAS thread each, default endgames, bulk Wndr certification off,
common external HC certification. Unlike the original bare-tracker table this measures
the same unit of work. See `matched_dfbf413.tsv` for all 160 scenario/mode rows and
three warm repeats. Interpreted Wndr 80,382 distinct vs HC `:none` 80,260, with no
scenario loss. Compiled Wndr 80,382 vs HC `:all` 80,257. Warm solve totals respectively
89.0–89.9 vs 325.6–362.1 s and 71.2–74.1 vs 262.8–276.9 s. First uses 203.1,
348.3, 2073.7 and 363.3 s respectively. Windows had different host load. Neither
speed ratios nor certification of singular/infinite endpoints follow from these data.
Labels `b1`: default harness 78.5/80.1 s, 40/40 complete and 80,382 vs cached HC
80,296 at both scales; stress 222/228 vs 187, 69.3 s.

## 1af383a — W4: task-private parallel path tracking (opt-in)

`workers=4` with four Julia default-pool threads and one BLAS thread. Each task owns
its homotopy, trackers, tapes and scaling scratch. Records are reconciled globally in
start order. `workers=1` remains the default; four small paths slowed from 0.113 to
0.769 ms on the prototype. Plain/scaled 38.2/40.6 s, 40/40 complete, certified
80,382 vs cached HC 80,296 each. Against serial `4b84ed6`, all ordered endpoints and
statuses in both harnesses and all recorded non-time results on 9,960 stress paths
matched bitwise; stress 222 vs 187 in 33.2 s. Fano/four-bar **endgame-on** loops
30.7/104.3 s; 60/60 legs certified and 20/20 bijections.

In four interleaved warmed repeats, median paired serial-to-four-worker wall ratios
were 2.30× Fano, 3.15× four-bar and 3.35× #574. Serial worker infrastructure changed
median paired thread-CPU time by +0.7%, +0.6%, −0.8% respectively vs `4b84ed6`.
This control used the full default set solve and checked ordered results after each call.

## 4b84ed6 — resume direct endgame confirmations (kept)

Preserve the finish attempt at its budget and resume the same chord if direct
confirmation is needed. No early infinity verdict and no smaller budget. Compared
with replay, steps fell 242,527→233,531 on linear #574 and 246,732→232,932 on geometric
RC; 10 alternating pairs gave median wall savings 2.9%/6.5%, CPU 1.9%/4.6%. A raw
infinity verdict still confirmed a finite RC zero of magnitude 8.63e20. Pausing after
each attempt reproduced all uninterrupted PathResult fields on eight QD Fano paths.
`eg26-confirm`: 129.5/121.9 s, 80,382 vs 80,296 at both scales, all paths bitwise
identical to parent. Stress 222 vs 187, 69.0 s, identical path results. Loops 71.2/
275.3 s, zero lost; extra endgame-on Fano sentinel 30/30 legs fully certified.

## 204de60 — adaptive Cauchy winding window (kept)

When 16 turns have not closed, extend the Cauchy window to 32 only if measured sheet
differences rotate compatibly. Only actual separated closure establishes winding;
an explicit integer limit remains hard. On x^m−r, all 93 sheets for m=17,20,24,32
now reach zero at the right winding, error <3.1e−16. At 32, this costs more (186,856→
218,984 steps); at 33, failure and cost unchanged. `eg26-winding`: 142.4/111.3 s,
80,382 vs 80,296 each, every ordered status/endpoint bitwise identical to parent.
Stress 222 vs 187, 70.1 s: five `book_lagrange` paths changed failed→infinity with
winding 30, matching same-start HC replays (not a proof of divergence). No changed
regular zeros. Loops 68.0/285.0 s, zero lost, all legs certified.

## 35c0ebb — P1: cheaper Taylor passes on the QD rung (kept)

DD Taylor right-hand sides, QD Jacobian/factor/solve and corrector. Rebuild in full QD
if the pole estimate collapses or correction fails. On 37 historical Fano crawlers,
summed per-path median 1.330→0.660 s (8 QD paths 1.072→0.402 s); rejections 642→661;
same endpoints including the three historical QD-only rescues. `p1`: 128.1/110.8 s,
80,382 vs 80,296 each; ordered harness results bitwise identical to T1. Stress 222 vs
187, 82.1 s, same per-system verdicts and distinct counts. Loops 66.1/291.8 s, every
leg complete/certified, every loop bijective. Concurrent full-gate timings are not
paired performance measurements.

## 0e753ae — guarded chord correction (rejected, not merged)

Reusing the Float64 LU for a small second Newton update, with fresh-Jacobian fallback,
saved 0.7–1.7% of factorizations on three 256-start controls. Median paired CPU ratios
were 0.995 four-bar, 0.985 Steiner-real and 1.037 Fano. Direct tracking at βτ=0.8
sent Steiner-real-g2 start 2250 to root 3222 instead of 2250 (relative separation
0.01170). At βτ=0.4 and 0.1 it reached 2250. Full `solve` masked the error: `chord1`
40/40 complete, 80,382 vs 80,296 at both scales (115.8/85.8 s); 60/60 loop legs,
20/20 bijections (72.2/264.5 s). Stress 219 vs 187, 71.1 s; the apparent +1 over F1
on Griffis–Duffy is not an independently established isolated root. Keep fresh Newton.

## d3b3b0d — T1: sub-ulp motion at the start (kept)

On 38 missing paths, the first trust cap was between 4.09e−20 and 3.56e−16, above
`min_step` but below the remaining-time clock's `4eps()` guard. None had attempted a
single step. When this happens on a linear segment starting at p, accumulate elapsed
fraction and evaluate the displacement from p; switch back to remaining time at its
midpoint. The chord, equations and trust cap do not change.

**Stress 218 → 222/228** (HC 187): HC certified 0→9 bigsol7, 0→8 bigsol8, 1→20
Wilkinson20 and 0→2 book_unscaled. No other stress counts or pass/fail changed.
The same 1→39 aggregate held on three additional gamma seeds (12, 987, 2918).
Both harnesses (`t1`): every ordered endpoint and status bitwise identical to C1;
80,382 vs cached HC 80,296 distinct each. Cost under load: 95.0 s plain, 123.2 scaled,
114.5 stress; Fano/four-bar loops 69.9/286.3 s, 60/60 complete and certified, 20/20
return bijections. Not a speed claim.

## F2 research screens — no default changes

- **Rounded Float64 LU with DD iterative refinement at first DD escalation:** reject.
  On the same 37 difficult Fano starts, factorization alone fell from 453 to 124 ns,
  but factor plus Newton and three verified Taylor solves rose from 1.55 to 2.53 μs.
  One correction gave median relative residual 1.43e−10 vs native DD's 8.24e−25
  (256-bit oracle). All 37 eventually needed the fallback. All endpoints and step
  counts were unchanged. Native `SplitDDLU` stays.
- **Fold leaf identity copies into the interpreter output scatter:** reject. Eligible
  instructions: 0/1,879 on Fano, 0/265 four-bar, 10/228 Steiner, 1/317 Katsura10.
  Steiner's Jacobian kernel measured 311 → 303 ns under load. No solver change.
- **Normal-corrected displacement in the Jacobian kernel as a component test:** reject.
  At relative displacement 0.01, all 94 probes on seven known positive-dimensional
  examples attained scaled residual <1e−11, but so did all 14 probes on an isolated
  sevenfold root and all 18 on an isolated corank-one ninefold root. The actual double
  line passed 0/4. Neither a pass nor a failure establishes local dimension.
- **A stable radial exponent as an early infinity verdict:** reject. A regular `bigsol3`
  path had slope 0.500 at eleven decade samples, but finished with finite norm 1.4e10.
  For `(r+ε)x=A`, the projective coordinate `A/x` differs from that of `rx=A` by
  just ε/r relatively until the last turn. Any finite observation window and tolerance
  can therefore admit a false infinity verdict. No confirmation budgets were reduced.

## 0d36db4 — C1: certify entire functions without Arb (kept)

`CBall` encloses exp by scaling to |z| ≤ 1/2, evaluating its degree-16 Taylor polynomial
with a rigorous remainder, and squaring back. Rotated exponentials enclose sin and cos.
No change to the DD/QD point functions, and no claim about log or other branch cuts.
The F2 non-polynomial solve now certifies **4/4** distinct regular roots at `:mild` (0/4
before), still 4/4 at `:full`. The certification test suite passed 12,572 checks.

Label `c1`, default solve: all 80,875 statuses and endpoint vectors bitwise identical
to F1 in each of plain and scaled, 40/40 complete. HC.jl certified 80,382 distinct roots
for wndr vs 80,296 for HC.jl on each run; no per-scenario changes. Stress: unchanged
counts, certified distinct roots, inconsistencies and verdicts on all 228 systems,
218 vs 187. Measured cost: 94.8 s plain, 100.3 s scaled, 141.8 s stress on a busy host
with concurrent trials. These are not quiet-machine speed comparisons.

## ab1c898 — F2: elementary functions above Float64 (no harness change)

Non-polynomial systems threw once a path needed double-double: MultiFloats has no `sin`,
`cos`, `atan`, so complex `exp` and `log` threw too. New `extended_transcendental.jl`:
internal double-double / quad-double `sincos` (exact FMA reduction by π/2), `atan` (Newton),
`exp` (exact log 2 reduction; MultiFloats' own loses log₂|x| bits), `log1p`, hyperbolic
functions, and the complex ops (`op_exp`, `op_log`, `op_sin`, …, `op_pow`), with zero signs
taken from Base so branch cuts match the Float64 evaluation. `2580507` fixes the tape builder
for `exp(x)` as a factor of a product of three or more terms (an HC.jl leftover).

**Accuracy** against 600-bit BigFloat, 3 × 30,000 samples per function including inputs near
kπ/2 and huge arguments: real ≤ 5.6 u, complex ≤ 7.3 u normwise (u = 2^-104 / 2^-208).
Cost: double-double `sincos` 88 ns, complex `log` 351 ns; quad-double 0.8 / 4.2 µs.

**Harness and stress suite not rerun**: they are polynomial and never reach these ops; the
Taylor generators now call `op_sin(x0)` etc., which are Base's functions for `ComplexF64`.
`Pkg.test()` passes. Open: `certify = :mild` (Float64 / double-double balls) has no enclosures
for these functions, so non-polynomial zeros certify only with `:full` (Arb).

## e55989d — F1: foundation refactor (review of all three layers; fixes and cleanups)

Labels `solve-default` and `solve-geometric`, plain and `_scaled`, certified with HC.jl.
Baseline S10 / S11 (`7f33b3e`, `src` identical to S10). 26 commits `1790654`..`e55989d`;
reviews and plan in `.amp/in/review/` (`set_layer.md`, `path_layer.md`, `eval_layer.md`).

**Refactors, each bitwise identical on per-path baselines** (set layer 47 cases, path
layer 127, evaluation 822 evaluator records + 13 `solve` runs, compared after every commit):
- `solve` split into stage functions; shared point-set helpers in `point_sets.jl`; one
  Newton step core for certification and duplicates; named certification precisions.
- Tracker: one precision rung behind tracker functions; `track_line` split into
  `correct!`, `polish!`, `refine_endpoint!`; one Taylor-pass helper.
- Endgame: explicit `max_precision` / `polish_cond` in `EndgameOptions` instead of hidden
  overrides; shared infinity / residual / finish checks; named thresholds; `check_regular`
  one `:full` certify call; `certsys` typed.
- ModelKit: shared double-double / quad-double kernels; dead internals and the unused
  `Parameters` / `Printf` deps removed.
- Removed: `confirm = :suspect`, `dedup = :tolerance`, `inflation` / `threading` keywords,
  `undecided_pairs` and internal exports.

**Fixes (change results only where they trigger).**
- Crashes: `retrack = ()` with a conflict left; empty start set (also when normalization's
  first stage fails every path); `set_scale!` on an empty set.
- Interpreter wrote outputs `u` / `U` under `@inbounds` without a size check.
- Interpreted evaluation now runs in the precision of its inputs: quad-double `jacobian!` and
  homotopy Taylor at double-double / quad-double silently ran the Float64 tape (no `solve`
  caller hit this; all 13 `solve` baselines identical).
- Unknown `floor` / `confirm` symbols throw instead of silently picking another mode.
- Final Newton refinement at t = 1 is no longer applied when it diverges (Newton had already
  converged, or the update grew > 1000×): on the #502 instance with plain line tracking about
  27 paths had reported `:success` at |x| ≈ 4e12; `solve` results on #502 and #574 unchanged.
- Normalization bookkeeping: `retracked` counts both stages; new `SolveResult.normalized`.

**Robustness.** Unchanged: 80,382 certified in all four runs, every row complete, RC 76,
#574 348, #502 86. Stress suite: same verdict on every system (218, HC.jl 187). Monodromy,
10 loops, no endgame: Fano and four-bar 0 lost, all 60 legs complete.

**Cost.** Harness base 62.0 s plain (59.0), 64.9 s scaled (63.2); stress 60.8 s (58.4).
Not a regression: an interleaved bisect over 10 of the commits (one leg of four-bar and
Fano, minimum of 3) gives four-bar 7.46 s at `b5ee204` and 7.29 s at `e55989d`, Fano 2.89 /
2.86 s, every commit in between within ±3 %. Interpreted evaluation timings 0.89–1.04× of
before, 0 allocations on every hot path.

**Decisions after F1.** `floor = :accuracy` and `noise_factor` removed (rejected in R1,
`530cbe0`; the default `:path_max` path is unchanged, `Pkg.test()` passes). The
`ModelKit.Homotopy` stack stays. Open: transcendental functions above Float64 (throw today),
the Cauchy finish throttle, the ModelKit / Wndr boundary.

## 7f33b3e — S11: failed paths tracked around where they stopped (detour stage, removed)

**Removed again** (revert of `7f33b3e`; `src` and `test` back to S10). With the default
ladder no path reaches the stage on the harness, the stress suite or either monodromy run,
so it adds nothing there. It only helps a cheap Float64 first pass, which then matches the
ladder without beating it (Fano 61.4 vs 61.3 s, four-bar 240 vs 234 s). As a replacement for
quad-double it falls short: with Float64-only detours Fano still loses 3 solutions over
10 loops, where the trouble is at the end of the path and nothing can be gone around.

Labels `solve-default` and `solve-geometric`, plain and `_scaled`, certified with HC.jl.
Baseline S10 (`ca430aa`). Port of the Nov 8 prototype (`.amp/in/detour/notes.md`).

**Change.** New `solve` stage after the retracks and the reverse check, outside the
endgame (`solve(...; detour = TrackerOptions())`, `nothing` turns it off). A path that
still failed is tracked from its start to r_t + d, then around the point r_t where it
stopped on both sides of the real segment in the complex r-plane (triangle through the
midpoint ± 2d·i) to max(r_t − d, r_e), then straight to r_e; d = 0.02, then 0.08 and 0.005.
Only endpoints that no successful path has count. Both sides at the same new point
(closure) or one new side: that point. Two different new sides (the path splits): both are
candidates, resolved over all failed paths (a single remaining candidate, repeatedly; then
set-wise if paths and candidates are as many). Detoured records get `stage = -1`. The
radius must be local: d = r_t (an arc around the whole rest of the path) gave no new zero
on any failed Fano path, because both sides ended on other paths' zeros.

**The idea tested: track around bad numerics instead of out-computing them.** Monodromy,
10 loops p₀ → p_a → p_b → p₀ (`benchmarks/harness/monodromy.jl`, now with switches),
`endgame = nothing`. Per cell: solutions lost summed over the 30 legs / missing at p₀ after
10 loops, complete legs of 30, detours, time (logs in `.amp/in/mono/`):

| first pass | detour | Fano (2,875) | four-bar (8,652) |
|---|---|---|---|
| default ladder (quad-double, retracks) | on (unused) | 0 / 0, 30, 0, 61.3 s | 0 / 0, 30, 0, 234 s |
| Float64, 10,000 steps, no retracks | off | 4,404 / 280, 0 | – |
| Float64, 500 steps, no retracks | off | – | 78 / 6, 3 |
| Float64, 10,000 steps, no retracks | Float64 | 56 / 4, 3, 288, 151 s | – |
| Float64, 500 steps, no retracks | Float64 | 29 / 3, 19, 317, 70 s | **0 / 0, 30, 6, 240 s** |
| Float64, 500 steps, no retracks | default (quad-double allowed) | **0 / 0, 30, 321, 61.4 s** | – |

Every complete loop is a bijection of the set at p₀. A Float64 first pass with a short
budget plus detours matches the full precision ladder in correctness and cost: the
detours of 16 failed Fano paths take 0.06 s, while waiting 10,000 steps for each failure
costs 4 s a leg. Where Float64 detours lose a path, the trouble is at the target itself
(Fano loop 7 leg 2: stops at r_t = 0.0016 with |x| ≈ 350; no arc can go around the end
of the path; quad-double arcs close there at every radius ≤ 0.08). Wilkinson 20's failures
are at the start of the path (stress class E) and are not rescued either.

**Robustness.** Harness: nothing fails there, so the stage never runs: 80,382 certified in
all four runs, every row complete, RC 76, #574 348 / 336 / 48, #502 86 / 40 / 1. Stress
suite identical on all 228 systems (218, HC.jl 187).

**Cost.** Base 59.0 s plain, 63.2 s scaled; instances 4.6 / 5.4 s. Stress suite 58 s.

**Open.** A cheaper default first pass (Float64, ~500 steps, detours for the rest) on the
whole harness; an early trigger from the tracker's own data instead of the step budget;
detours for paths that fail inside the endgame zone.

## ca430aa — S10: no polish above Float64 (kept); monodromy loops on Fano and four-bar

Labels `solve-default` and `solve-geometric`, plain and `_scaled`, certified with HC.jl.
Baseline S9 (`0a4137f`).

**Why.** New check `benchmarks/harness/monodromy.jl`: 10 loops p₀ → p_a → p_b → p₀ through
random complex parameters, `solve` on every leg with the previous endpoints as starts. At
S9, Fano lost one solution on loop 8 (p_b → p₀): `solve` reported it honestly (1 failed,
`is_complete = false`, nothing duplicated), but nothing repaired it. The path is regular
(|x| ≈ 10, plain tracking from p_b reaches its solution with any settings); inside the
endgame it passes a near-singular stretch (|x| ≈ 1e3 near r = 0.04). `cond_lower_bound`
returned `Inf` above Float64, so the S8 polish ran on every step at the extended levels,
and at the endgame's double-double cap that tracker could not cross the stretch (the
uncapped one crosses it in quad-double; cap alone and polish alone both pass).

**Change.** Above Float64 the polish is off (`cond_lower_bound` returns 0 there). A real
estimate at double-double (residual ratio saved before the extended solve) still lost the
path, and did not keep RC's 77th zero either.

**Monodromy.** Fano (2,875) and four-bar (8,652), 10 loops each, seed 1: every one of the
60 legs complete, no solution lost, no conflict, no retrack; every loop returns a
bijection of the solution set at p₀ (Fano moves 2,860–2,875 per loop, four-bar 8,646–8,652).
`:mild` leaves 1–3 ill-conditioned zeros uncertified on 14 Fano legs, and 2–6 on 14
four-bar legs (always 2 on the legs ending at p₀); `:full` certifies all of them on every
leg. Fano 2.1–3.4 s per leg, four-bar 5.7–11.7 s.

**Robustness.** Harness: every row complete, 80,382 certified in all four runs. RC 76 (the
77th zero of S8/S9, found in 2 of 4 runs, came from the polish at double-double and is
gone); unconfirmed verdicts back to 47 (S7 48). Stress suite 219 → **218**
(`cluster6_d3_sep8` back to 3 regular, 3 failed, as at S7).

**Cost.** Base 59.4 s plain, 63.8 s scaled (S9 58.4 / 62.1, single runs). #574 2.09 s
(S8/S9 2.8 s, S7 2.1 s); RC 2.48 s. Stress suite 76 → 60 s.

**Net.** The polish, now Float64-only, measures as neutral against S7 on every set here.
Its S8 gains need the extended levels; doing that safely needs the capped tracker to
handle near-singular stretches, which is endgame work (pinned).

## 0a4137f — S9: lone endpoints certified up to 1024 bits (kept); no polish at infinity (rejected)

Labels `solve-default` and `solve-geometric`, plain and `_scaled`, certified with HC.jl.
Baseline S8 (`baf41d2`).

**Change.** `solve` certifies its lone unconverged endpoints (`unsure` without a neighbour)
in Arb up to 1024 bits instead of 256. RC's 77th zero (condition number 2e16) needs 512.

**Robustness.** Every row of all four runs is complete now; RC's two runs with 77 zeros
were incomplete (`unsure 1`) at S8. Certified 80,382 / 80,383 / 80,383 / 80,382, as at S8.

**Cost.** Unchanged: base 58.4 s plain, 62.1 s scaled; instances 4.9 / 4.5 s.

**Rejected: the polish off for confirmations of verdicts at infinity** (a polish-free
confirmation tracker). #574 back to 2.08 s (S8 2.74 s), but RC two-stage loses the 77th
zero again, its unconfirmed verdicts go 24 → 48 and it gets slower (1.83 → 2.43 s): the
confirmations that reach RC's large regular zeros start from verdicts at infinity. Note:
`polish_cond = floatmax()` does not turn the polish off, because the condition estimate is
`Inf` at the extended levels; `Inf` does.

## baf41d2 — S8: corrector contract on ill-conditioned paths (kept)

Labels `solve-default` and `solve-geometric`, plain and `_scaled`, certified with HC.jl.
Baseline S7 (`08a3708`). Second analysis, suggestion 2 (`.amp/in/astra/report_claude.md`).

**Change.** Newton accepts on one update ≤ `newton_tol`, but its contraction region has
radius ≈ 1/κ (κ the relative condition number), so on ill-conditioned paths an accepted
point can sit at its edge and the Taylor coefficients computed there are noise; the steps
then shrink like 1/κ. New `TrackerOptions` `polish_cond` / `polish_tol` (default `Inf`,
off): after a converged step, κ̂ = ‖Δx‖_w / maxᵢ(|Fᵢ| / ‖Jᵢ·diag(w)‖₂), a lower bound of κ
from the update just computed (O(n²), once per converged step); if κ̂ > `polish_cond`,
Newton continues (≤ 3 updates; double-double residual above 10·`polish_cond`) until the
update is ≤ 1e-15 or stops contracting, and never rejects. `Endgame(...)` uses
`polish_cond = 1e5`; the first pass is unchanged.

**Robustness.** No zero lost: 80,382 certified in default plain and geometric scaled, and
**80,383** in default scaled and geometric plain. The extra one is a 77th RC zero (κ ≈ 2e16,
|x| ≈ 16, certified by HC.jl; wndr's Krawczyk needs 512 bits), on a path previously
reported "singular, winding 1" (S5 geometric path 61). Those two RC runs are `is_complete =
false` with `unsure 1`, because `solve`'s `:full` certification stops at 256 bits. RC
unconfirmed verdicts 48 → 24 (scaled 20, geometric 14 / 16). #574 and #502 unchanged.
Stress suite **218 → 219** (`cluster6_d3_sep8`, three roots within 1e-8: now 6 regular,
was 3 regular and 3 failed); no other system changed.

**Cost.** Base 60.2 → 58.4 s plain, 63.3 → 62.2 s scaled; instances 4.5 → 4.9 s plain,
5.4 → 4.6 s scaled, geometric 8.6 → 8.1 s. RC 2.35 → 2.0 s, geometric 6.4 → 5.3 s. #574
2.1 → 2.8 s plain (rerun alone: 2.11 → 2.82 s) but 2.84 → 2.60 s scaled: of its 48
diverging paths, 36 used to stall early (`step_size_too_small`); with the polish 20 of
them keep tracking and spend the full 2,000-step confirmation budget (at-infinity steps
77k → 107k). Stress suite 59 → 76 s (posdim and Bertini families).

**Open.** The confirmation of truly diverging paths now runs further for nothing (#574);
the polish could stay off where the path is diverging projectively. `solve`'s `:full`
certification could go past 256 bits for the lone uncertified regular endpoint.

## 08a3708 — S7: endgame trackers capped at double-double (P1, precision part) (kept)

Labels `solve-default` and `solve-geometric`, plain and `_scaled`, certified with HC.jl.
Baseline S6 (`d3bec2b`). Proposed by the second analysis (`.amp/in/astra/report_claude.md`,
suggestion 1).

**Change.** `Endgame(...)` lowers `max_precision` from `:quad_double` to `:double_double`
for its four trackers; the first pass, the reverse check and `retrack` keep quad-double.
The tracker's state is Float64 at every level, so quad-double evaluation cannot improve an
accepted point, and the endgame's escalations come from Newton's contraction region on
ill-conditioned paths, not from rounding. A quad-double step costs about 12 double-double
steps.

**Robustness.** Unchanged everywhere: 80,382 / 80,382 certified in all four runs; RC 76 /
0 / 68 / 0 (geometric 76 / 2 / 66 / 0), #574 348 / 336 / 48 / 0, #502 86 / 40 / 1 / 0,
the same unconfirmed counts. Stress suite: identical verdicts on all 228 systems (218,
HC.jl 187).

**Cost.** Instances 48.2 → **4.5 s** plain, 58.9 → 5.4 s scaled; geometric 65.6 → 8.6 s,
72.5 → 9.3 s. RC 35.9 → 2.35 s (geometric 53.2 → 6.4 s), #574 11.9 → 2.1 s (HC.jl 10 s),
#502 0.44 → 0.07 s. Base unchanged (60.2 s plain, 63.3 s scaled). Stress suite wndr time
587 → 59 s.

## d3bec2b — S6: dimensionless endgame decision metrics (P0 of the Astra report) (kept)

Labels `solve-default` and `solve-geometric`, plain and `_scaled`, certified with HC.jl.
Baseline S5 (`3e18224`).

**Change.** The endgame's decisions no longer depend on the units of the variables:
- the infinity test works on Z = (z₀, z₀·x/σ) with σ the start-set scale, so it compares
  |xᵢ/σᵢ| (it compared raw |x|);
- the Cauchy closure test measures the return distance and the separation from the other
  sheets in the same weighted norm (it compared a normalized with an unnormalized one);
- `pole_fraction` counts a pure negative Laurent mode as a pole (it returned 0);
- `check_regular`'s Newton accuracy is relative in units of σ.
`EndgameResult` records `confirmation` (`:none`, `:success`, `:contradicted` or the
tracker status); `nunconfirmed(R)` counts non-regular verdicts whose confirmation ran out
of steps. `is_complete` is unchanged. Test "units": a system in units D = (1e6, 1e-6),
where the old code called Griewank–Osborne's triple point regular.

**Robustness.** Certified 80,380 → **80,382** in all four runs. RC (#414) default 74 →
**76** certified, plain and scaled, now complete: 76 / 0 / 68 / 0 (was 74 / 3 / 63 / 4);
geometric 76 / 2 / 66 / 0. #574 348 / 336 / 48 / 0 and #502 86 / 40 / 1 / 0 unchanged.
Stress suite: identical counts on all 228 systems (218 correct, HC.jl 187).
Unconfirmed verdicts: RC 48 (geometric 46), #574 12 plain / 40 scaled, #502 1.

**Cost.** Single runs, likely sharing the machine with another analysis: base 59.8 →
62.9 s plain, 63.8 → 66.2 s scaled; instances 49.1 → 48.2 s plain. RC default 37.4 →
35.9 s, geometric 49.6 → 53.2 s; #574 11.3 → 11.9 s.

**Open.** P1: the endgame's trackers climb to quad-double although the state is Float64
(the second analysis measures #574 12 → 2.2 s and RC 36–53 → 3–7 s with a double-double
cap, no verdict changed).

## 3e18224 — S5: parameters in full precision for the extended evaluators (kept)

Labels `solve-default` and `solve-geometric`, plain and `_scaled`, certified with HC.jl.
Baseline S4 (`3faed85`, `solve-default-quiet` for timing).

**Change.** `set_remaining!` rounded the parameters c(r) to Float64, and the double-double
and quad-double evaluators copied that value, so a parameter change below eps·|c| was
invisible to them (the audit's open bug). Each parameter is now kept as its closer end (p
or q) plus the displacement from it in full relative precision (r(p − q) or (r − 1)(p − q)
on the line, q·expm1(rL) or p·expm1((r − 1)L) on the geometric path); the extended buffers
add the two in their own precision. The Float64 value is the same sum. Test: x = 1e30(c −
1) tracked to r = 1e-30 gives x = 1 (was 0), linear and geometric.

**Robustness.** RC (#414) certified distinct regular zeros, 22 real in each:
- default (two-stage) 64 → **74** plain and scaled; still 3 / 2 singular and 4 / 9 failed
  (incomplete);
- geometric 64 → **76**, complete, 2 singular. 76 is also the union of all three
  variants (linear 73). The S4 "singular" geometric paths 4 and 61 now track through r
  ≈ 1e-15 and settle at |x| ≈ 16 by 1e-18.
Base: 80,380 / 80,380 certified (geometric 80,382), #574 and #502 unchanged. Stress suite:
identical counts on all 228 systems (218, HC.jl 187).

**Cost.** Base unchanged: 59.8 s plain, 63.8 s scaled. #574 7.2 → 11.3 s plain, 8.1 → 20.8
s scaled: the same 234k endgame steps, but confirmations of diverging paths now keep
tracking where they used to stall, at extended precision (at-infinity paths 39k → 72k
steps; some spend ~1,840 more, nearly the 2,000 budget). Feeding the rounded parameters
back restores 7.3 s, so the bookkeeping itself costs nothing. RC two-stage 29.6 → 37.4 s,
geometric 40.2 → 49.6 s.

**Open.** The confirmation cost of truly infinite paths (projective confirmation, a
per-decade budget). Geometric is now the most complete on RC; it stays opt-in because
two-stage is faster (37 vs 50 s).

## 3faed85 — S4: geometric parameter path (opt-in) and the winding-1 check (kept)

Labels `solve-default` and `solve-geometric` (`normalize_path=geometric`), plain and
`_scaled`, certified with HC.jl; `solve-default-quiet` is a timing rerun alone on the
machine. Baseline S3 (`d259831`). Commits `8ef4ce3`, `d9cea07` (harness options), `3faed85`.

**Change.**
- `ParameterHomotopy(F, p, q; path = :geometric)`: cᵢ(r) = qᵢ exp(r log(pᵢ/qᵢ)) for
  parameters with nonzero ends, so all parameters reach their target size together. The
  parameter Taylor rows go to order 3, and the interpreter's incremental Taylor mode now
  also loads the order-K parameter coefficient (no extra full pass for a curved path).
  `solve(...; normalize_path = :geometric)` uses it when the `normalize` trigger fires,
  in one stage; the default stays `:two_stage`.
- Confirmation of a doubtful "singular, winding 1" verdict first tracks to a tenth of
  the verdict's radius; a path that is far from the estimate there (relative distance
  > 0.1) is `failed`. The check is not at the end of the confirmation because paths on
  positive-dimensional components drift with rounding noise further down (#502: checking
  at r → 0 lost 6 of its 40 singular paths).

**Robustness.** All four runs: every regular endpoint certified (80,370 / 80,370), RC 64
certified distinct (22 real; HC.jl 48), #574 348 / 336 / 48 / 0 with 108 complete
clusters, #502 86 / 40 / 1 / 0. RC's false finite singular verdicts (S3 open item):
- default plain: 5 → 1 singular, 4 failed (they diverge like 1/r below the turn the
  endgame took for a limit; the tracker stalls below r ≈ 1e-12, cond ≈ 1e23). The row is
  now incomplete, which is the honest state. The remaining one runs out of confirmation
  budget before it reaches a tenth of its radius.
- default scaled: 15 → 0 singular, 15 failed.
- geometric: 2 singular, 0 failed, complete. These two hold still at |x| ≈ 1.2e9 from r =
  1e-5 to 1e-7 and then that coordinate shrinks like r until the tracker stalls at r ≈
  1e-15, where Float64 parameters resolve only ~1% of the remaining motion; no check near
  the verdict's radius sees that.
Endgame stress suite: 218 / 228 (HC.jl 187), identical counts on all 228 systems
(no total-degree homotopy triggers the normalization; the winding-1 check leaves all 15
positive-dimensional systems unchanged).

**Cost.** Base 59.8 s plain alone (S3 59.6 s); the geometric option costs nothing on
well-scaled rows (forced on, outside the harness, at `8ef4ce3`'s code: four-bar g1 7.4 s vs linear
8.0 s, fano g1 3.2 vs 3.2 s, steiner real g1 1.7 vs 1.7 s; two-stage forced: 14.2, 4.5,
2.5 s). RC: two-stage 29.6 s plain / 24.5 s scaled, geometric 40.2 / 46.5 s. Endgame
time dominates both (paths that go to infinity confirm with up to 2,000 steps).

**Open.** The parameter floor: `set_remaining!` rounds c(r) to Float64 before the
double-double and quad-double evaluators see it, which ends RC's geometric paths 4 and 61
at r ≈ 1e-15. Default stays two-stage until geometric is not slower on RC.

## d259831 — S3: `solve` normalizes the parameter path (kept)

Label `solve-default`, plain and `_scaled`, certified with HC.jl. Baseline S2 (`682a247`).
**Change.** If some parameter changes by more than `normalize = 1e6` times its nonzero
target size, `solve` first tracks the starts to a generic intermediate point p̃ᵢ = qᵢγᵢ
(fixed γᵢ, |γᵢ| ∈ [e^-0.5, e^0.5]) without endgame, then solves p̃ → q. On the harness
only the RC instance (#414) triggers it: its 134 start parameters run from 1e-7 to 1e32
against targets of 1, so parameter i reaches its target size near r* = 1/|pᵢ − qᵢ|, spread
over 33 decades of r. Path 8's regimes (v = ½ at 1e-6…1e-9, v = −1 at 1e-20…1e-33,
analytic from 1e-38) line up with those r*.

**Robustness.** RC: **64 certified distinct regular** (22 real, all of Maple's), was 62;
the 2 new ones are a complex pair with coordinates from 3e-11 to 3e10. Plain and scaled
alike. Base scenarios: 78,853 / 78,853 certified distinct, 0 wrong paths, every row
complete. #574, #502 unchanged. Endgame stress suite unchanged (218 / 228; no
total-degree homotopy triggers it, their b targets are 0).

**Cost.** RC 71.5 → **28.0 s** plain (27.0 s scaled). Base 59.4 s plain / 63.1 s scaled.

**Open.** RC reports 5 (plain) / 15 (scaled) paths as singular with winding 1 at |x| ≈
1e4–1e8, in clusters that pass the complete-cycle check; they are likely large or
diverging, not singular zeros. Zero targets get no normalization.

## 682a247 — S2: `solve` defaults (β_τ 0.8, endgame, mild certification) and endgame robustness (kept)

Label `solve-default` (`solve.jl default [scaled]`), plain and `_scaled`, certified with
HC.jl. Baseline E1 (`155297e`, endgame opt-in) and `solve-b08` at R9b.

**Change** (commits `ecad242` … `682a247`):
- `solve` defaults: first pass `β_τ = 0.8`, `endgame = EndgameOptions()`, `certify =
  :mild`; `certifiable(F)` converts a `CompiledSystem`; the harness certifies `Scaled`
  systems through the original coordinates.
- Endgame segments get their own step budget (300): RC 113 → 48 s, #574 8.9 → 7 s.
- Regularity test: Krawczyk fallback for every certifiable system (scaled Steiner → real
  lost one regular zero per variant).
- Conflicts among regular endpoints after the endgame (a jump inside the endgame zone,
  Steiner → real g2 path 2250) rerun their endgames with the retrack settings; conflicts
  that remain go to the member that reaches the zero without confirmation
  (`confirm = :none`).
- Singular clusters that are not complete cycles get Cauchy loops at smaller radii
  (`rewind`): #574's 6 clusters of 3 paths with winding 4 were 3-cycles merged with a
  regular zero 7e-4 away down to r ≈ 1e-10.
- Lone unconverged endpoints are certified at `:full` (RC: 0 of 62 at `:mild`).
- `max_winding` 16; the Cauchy pole rule waits for the operating zone; a backward-error
  test for singular verdicts (residual ratio ≤ 10 × accuracy), and estimates that fail it
  are never the best.

**Robustness.** Base scenarios (30, plain and scaled): 78,853 / 78,853 certified distinct, every path at its R9b reference endpoint (0 failed, 0 visible, 0 silent), every row complete. Instances: RC (#414) 62 regular (all certified, 22 real) / 0 / 82 / 0, complete (was `unsure` 58, incomplete); #574 348 (all certified) / 336 / 48 / 0 with all 108 clusters complete cycles, plain and scaled alike (E1: 348 / 333 / 51 with 6 inconsistent clusters; scaled at `ecad242`: 336 regular); #502 86 / 40 / 1 / 0 (= HC.jl).

**Endgame stress suite** (`.amp/in/endgame/stress/`: 194 generated total-degree systems
plus 34 from Bertini 1, Bertini 2 and the SIAM Bertini book, 9,960 paths, truth by
construction, from the literature or certified): **218 of 228 correct, HC.jl 187**
(before this rung 175 of 194, HC.jl 159). Wrong: tracker failures with huge coefficients
(bigsol7, bigsol8, Wilkinson 20, book_unscaled), paths that blow up before the boundary
(eco6, eco7; HC.jl fails them too), 2 paths of sparse10, an ill-posed cluster, and
book_lagrange (truth uncertain).

**Cost.** Base scenarios 61.0 s plain / 62.6 s scaled including the endgame and mild certification (`solve-b08` without endgame 52.0 s; HC.jl 162 s). RC 71.5 s (E1 112.7 s; 47 s at `d53855d`, before the pole rule waited for the zone), #574 7.7 s (HC.jl 10 s), #502 0.6 s.

**Rejected.** A progress rule for the confirmation (stop when r has not halved within 200
steps): 4.7× cheaper confirmations on Bertini 6R, but RC's confirmations to regular zeros
crawl up to 650 steps without halving r and 9 of 62 were lost; a safe window (1,000) saves
little. Confirmation of truly infinite paths stays the main endgame cost (Bertini 6R: 213 s,
HC.jl 3 s with 7 failed paths).

## 155297e — E1: endgame stage in `solve` (kept, opt-in)

Labels `eg` (tracker), `b08` and `egauto` (`solve.jl … endgame=auto`), plain, run on the
`endgame` branch with rows in `.amp/in/eg/` (not in `runs.tsv`). **Change.** `track(T, x;
from, to)` tracks along a chord of complex remaining time; `src/endgame.jl` adds the `auto`
cascade:
1. a plain finish from r_e = 0.1 with a regularity test;
2. a projective power-series endgame;
3. Cauchy with a pole-mass check.

Every verdict other than regular is confirmed by plain tracking (≤ 2,000 steps): a path
that reaches a regular zero is regular whatever its size. `solve(…; endgame =
EndgameOptions())` adds the stages: boundary duplicate check, per-path endgame, singular
clusters with a complete-cycle check. Off by default. Research notes:
`.amp/in/endgame/notes.md`.

**Endgame off.** Tracker and `solve` match R9b on every path (80,490); `solve` β_τ 0.8
50.7 s on the base scenarios.

**Endgame on** (regular / singular / at infinity / failed):

| scenario | wndr | time | without endgame |
|---|---|---|---|
| base scenarios (30) | all regular | as without | — |
| #502 instance | 86 / 40 / 1 / 0, all clusters complete cycles (= HC.jl) | 0.7 s | 0.8 s, 24 uncertified "successes" |
| #574 instance | 348 / 333 / 51 / 0, 6 of 107 clusters inconsistent | **8.9 s** | 49 s (HC.jl 10 s) |
| #414 RC instance | 62 / 0 / 82 / 0 | 112.7 s | 127 s |

**Open.** RC is slow inside the endgame (likely quad-double segments, not profiled); truly
infinite paths pay up to 2,000 confirmation steps; the RC instance reports
`is_complete = false` (not investigated).

## 872d418 — R9b: `:accuracy_limit` counts stalls in a row (kept)

Labels `r9b` and `solve-b08`, plain and `_scaled`. Baseline R9. **Change.** The stall
counter behind `:accuracy_limit` was never reset, so 100 noisy rejections spread over a
long path that kept accepting steps ended it (RC instance: 16 paths stopped at
1 − t ≈ 1e-11…1e-15). It now resets on every accepted step.

**Robustness.** **RC circuit (#414) instance: 62 / 62 successes certified distinct, 22
real**, which is all 22 real solutions Maple reports (HC.jl: 48 certified, 21 real); was
36 (13 real). Base 78,853 / 78,853 certified, every path at its R9 endpoint, all four runs.
#502 and #574 certified counts unchanged. **Cost.** Base: tracker 74.1 s plain / 79.5 s
scaled, `solve` β_τ 0.8 52.0 / 54.5 s (noise vs R9). RC instance 55 → 127 s: paths that
cannot finish now run to `max_steps` instead of stopping early (endgame / progress stop
needed).

## fc3a5d4 — R9: performance audit items (kept)

Labels `r9` (tracker) and `solve-b08` (`solve`, first pass β_τ = 0.8), plain and
`_scaled`. Baseline R8b / S1. **Changes** (all give bitwise-identical steps and endpoints):
abs2 in the weighted norm and the Padé guard (8053041), `pole_distance` with squared
magnitudes (c72067e), two-column triangular solves (4eb4708), two pivots per LU sweep for
n ≥ 20 (d33194b); `solve` retracks a failed path only at stage 1 and only after an
optimistic first pass (cdaed26). CPU profiles and the audit are in
`.amp/in/perf/audit/report.md` (not committed).

**Robustness.** All four runs: 78,853 / 78,853 base paths certified distinct, every path
at its R8b endpoint (0 failed, 0 visible, 0 silent). Issue instances as R8b.

**Cost (base scenarios).**

| | plain | scaled |
|---|---|---|
| tracker R8b | 86.2 s | 91.7 s |
| tracker R9 | **77.6 s** | **77.9 s** |
| `solve` β_τ 0.8 (S1) | 60.3 s | 63.7 s |
| `solve` β_τ 0.8 (R9) | **52.7 s** | **55.6 s** |

Four-bar 17.5 → 15.8 s (tracker); Steiner 1.04 → 0.91 s; katsura10 unchanged (Taylor-bound,
its solve was already unrolled).

## 35fea54 — S1: set layer `solve` (kept)

Labels `def` (first pass at default settings) and `b08` (first pass β_τ = 0.8), via
`benchmarks/harness/solve.jl`, plain and `_scaled`; rows in `log/solve_runs.tsv`,
certification rows under `35fea54_solve-*`, per-path comparison with R8b in
`log/compare_35fea54_solve.tsv`. Tracker as R8b. **Change.** `solve(H, starts)` tracks
every start, finds duplicates with the Newton–Kantorovich detector `duplicates!`
(certification branch, merged), retracks every member of a duplicate cluster and every
failed path (stages: default, then β_τ = 0.1), reverse-checks retracked paths, and can
certify the set (`certify = :mild | :full`, Krawczyk; certification branch).

**Robustness.** All four runs: 78,853 / 78,853 base paths certified distinct, and every
path ends at its R8b endpoint (0 failed, 0 visible, 0 silent). With β_τ = 0.8 the first
pass has 2 conflicts (Steiner → real g2), retracked in 1 ms, reverse checks ok. Issue
instances: certified counts as R8b (#502 86, #574 348, RC 36–37).

**Cost (base scenarios).**

| | plain | scaled |
|---|---|---|
| `def` (= tracker + detector) | 85.6 s | 90.9 s |
| `b08` | **60.3 s** | **63.7 s** |

The detector adds ≤ 1% (0.05 s on four-bar's 8,652 endpoints). **Open.** (1) Scaled
Steiner → real reports 10 `unsure` endpoints per scenario: the detector calls them
unconverged and `solve` cannot certify through the harness's `Scaled` wrapper (plain mode
certifies them, unsure 0); all 3,264 are found and distinct. (2) On #414 and #574 the
retrack stages cost 57–113 s and rescued 0–1 failed path at the second stage; 1461095
retracks a failed path only once (to be measured).

## fab92a8 — R8b: τ guard against underflow; max_steps 10,000 (kept)

Labels `r8b`, mode `interpreted`, plain and `_scaled`. Baseline R8. **Changes.** (1)
`pole_distance` skips a coordinate whose negligibility test is NaN: a coordinate
converging to 0 has subnormal coefficients, λ² underflows, and τ came out 0 (725c62b;
katsura10 scaled path 91 stopped at t = 0.86 under R8). (2) `max_steps` 100,000 →
10,000 (HC.jl's default; fab92a8). Every harness path needing more than 5,000 steps was
on the #574 instance, going into a singular endpoint.

**Robustness.** Base scenarios 78,853 / 78,853 certified distinct, plain and scaled.
Issue instances: certified counts unchanged (#502 86, #574 348, RC 36 plain / 37
scaled); 27 uncertified singular-endpoint "successes" on #574 now end at `max_steps`.
**Cost.** RC instance 310 → 55 s, #574 instance 108 → 49 s; base 86.2 s plain, 91.7 s
scaled.

## feda7e6 — R8: step in the remaining time r = 1 − t; min_step 1e-48 (kept)

Labels `r8`, mode `interpreted`, plain and `_scaled`. Baseline R7b (61c77e5 run).
**Change.** The tracker steps in r = 1 − t with parameters q + r (p − q), so it resolves
times within 1e-16 of the target; `min_step` 1e-14 → 1e-48 (HC.jl's `min_step_size`), and
a step too short to change r ends the path. **Cause found on the RC circuit instance
(#414):** 121 of 144 paths reached t > 1 − 1e-7 and stopped with `step_size_too_small`
far from their endpoints (path 5: r12 = 0.77, HC.jl 3.3e10); they move at 1 − t ≈ 1e-31,
below the resolution of t near 1.

**Robustness.** RC instance: 4 → 36 certified distinct (13 real; HC.jl 48 / 21). #574
instance: 402 → 473 successes, the 71 new ones uncertified (singular endpoints). Base
78,853 / 78,853 plain; scaled lost katsura10 path 91 to a τ underflow bug (fixed in R8b).
**Cost.** Base 86.9 s plain (82.7 s at 61c77e5), 90.2 s scaled; RC instance 10.7 → 310 s
(8 paths crawl 100,000 quad-double steps), fixed in R8b.

## c286e91 — Stage A: error frontier of τ cap × corrector strictness (no tracker change)

Labels `fa-*`, mode `interpreted`, plain and `_scaled`, full harness (40 scenarios,
80,388 reference paths). Tracker as R7b, options set per run (`run.jl … key=value`): β_τ
0.4–1.6, no trust region, `max_newton = 2`, `max_contraction = 0.25`. Three runs at a
time (rows from `WNDR_RUNS` files, merged); times ±10%. Per path, the endpoint is compared
with the certified 61c77e5 endpoints (`benchmarks/harness/compare.jl`, output
`frontier_c286e91.tsv`): *visible* = wrong and a duplicate of another endpoint of the
run, *silent* = wrong without a duplicate (swap, cycle), *unknown* = matches no reference
endpoint. Per-path results files are not committed (235 MB).

Base scenarios (30, plain; scaled within 7%):

| variant | accepted | rejected | time | failed | visible | silent |
|---|---|---|---|---|---|---|
| β_τ 0.4 (default) | 10.16 M | 0.03 M | 89.4 s | 0 | 0 | 0 |
| β_τ 0.6 | 6.63 M | 0.37 M | 66.1 s | 0 | 0 | 0 |
| β_τ 0.8 | 5.60 M | 0.77 M | 61.6 s | 0 | 1 | 0 |
| β_τ 1.0 | 5.30 M | 1.07 M | 60.9 s | 0 | 2 | 0 |
| β_τ 1.2 | 5.12 M | 1.21 M | 60.5 s | 0 | 2 | 0 |
| β_τ 1.6 | 4.99 M | 1.38 M | 60.7 s | 0 | 2 | 0 |
| no trust region | 4.84 M | 1.70 M | 109.6 s | 0 | 13 | 0 |
| β_τ 0.4, `max_newton` 2 | 12.07 M | 1.23 M | 115.1 s | 16 | 0 | 0 |
| β_τ 0.8, `max_newton` 2 | 9.99 M | 2.64 M | 106.1 s | 11 | 0 | 0 |
| β_τ 0.8, `max_contraction` 0.25 | 5.62 M | 0.78 M | 63.6 s | 0 | 0 | 0 |

**Findings.** (1) β_τ = 0.4 reproduces the reference on every path. (2) The τ cap is
conservative: β_τ 0.6 is 26% faster with no wrong endpoint, β_τ 0.8–1.6 31–32% faster;
past 0.8 the saved accepted steps are spent on rejections, and without the cap the cost
rises again. (3) **No silent error in any of the 26 runs**: every jump lands on another
path's endpoint (all on Steiner → real, the scenario with the smallest distance between
solutions, 1e-4), so a duplicate check plus retrack recovers it. (4) A stricter corrector
(`max_newton = 2`) costs more and fails paths; `max_contraction = 0.25` changes nothing.
(5) On the issue instances with singular endpoints (#502, #574), larger β_τ fails 33–70
of the reference's uncertified "successes" at singular endpoints and is 2–8× faster
there; endgame territory.

## 61c77e5 — five systems from HC.jl issues (no tracker change)

Label `issues`, mode `interpreted`, plain and `_scaled`. Tracker as R7b. **Change.** Ten
scenarios from the HC.jl issue survey, each system random → random and generic → stored
instance (`_instance`): #647 constant zero path, #649 biquadratic factorization (data at
1e9–1e10), #502 bicritical 9-cycle, #414 badly scaled RC circuit (random parameters
normalized by the stored coefficient magnitudes, so only the instance is badly scaled),
#574 3-torsion on a genus-3 Jacobian. `certify.jl` now drops endpoints whose Jacobian is
exactly singular (HC.jl's `certify` throws on them) and certifies the rest.

**Base scenarios.** Unchanged against R7b: 78,853 / 78,853, all certified distinct;
82.7 s plain, 90.1 s scaled.

**Issue scenarios (certified distinct, wndr vs HC.jl).** All five random → random
scenarios and both #647 and #649 instances: complete for both, wndr 1.1–2× faster.

| instance | wndr success / certified distinct | HC.jl success / certified distinct | wndr time | HC.jl time |
|---|---|---|---|---|
| #502 bicritical (86 nonsingular expected) | 110 / 86 | 87 / 86 | 0.67 s | 0.95 s |
| #574 Jacobian (348 nonsingular found by HC.jl) | 402 / 348 | 566 / 348 | 88.5 s | 10.0 s |
| #414 RC circuit (22 real per Maple) | 4 / 4 (2 real) | 48 / 48 (21 real) | 10.7 s | 5.6 s |

Scaled: the same certified counts. **Findings.** (1) Without an endgame wndr reports
uncertified "successes" at singular endpoints (24 on #502, 54 on #574) and crawls on paths
into singular endpoints (#574: 330 `step_size_too_small`, up to 4 s per path). (2) On the
RC circuit wndr loses 44 nonsingular solutions that HC.jl finds: the paths cross 20
orders of magnitude (capacities 1e-10, resistances up to 1e21); open.

## 798aab0 — R7b: split double-double LU (kept)

Labels `r7b`, mode `interpreted`, plain and `_scaled`. Baseline R7. **Change.** The
double-double level of the precision ladder uses `SplitDDLU`: limbs of the real and
imaginary parts in four Float64 matrices, `@simd` row loops, each update through the fused
double-double kernels of ModelKit (shared with the `op_*` methods). Quad-double keeps
`ExtendedLU`. Factorization + solve 1.1×, 1.3×, 1.5×, 1.6× faster than `ExtendedLU` at
n = 6, 12, 24, 48 (same pivots).

**Robustness and cost.** Identical to R7 path by path, plain and scaled: same status and
step counts on all 78,853 paths, all certified distinct. Total 82.6 s plain, 88.9 s
scaled (HC.jl 162.1 s); sum of median times per path 15.6 ms. The drop from R7's 88.7 s
is machine load (R7 ran next to another Julia process; this run had the machine to itself),
not the LU: escalated paths are too few to move the total. This is the clean reference
time for the current tracker.

## 47f0253 — R7: quad-double as the default max_precision (kept, new default)

Labels `r7`, mode `interpreted`, plain and `_scaled`. Baseline R6. **Change.**
`max_precision = :quad_double` by default, on top of 5e8fbd2: fused complex quad-double
`op_*` kernels (one renormalization per real/imaginary part, error O(u⁴) relative to the
terms) and `ExtendedLU` (LU for double-double / quad-double entries with the fused
`op_submul`), which replaces generic `lu!` in the ladder.

**Micro-benchmarks (5e8fbd2).** Per op vs generic `Complex{Float64x4}`: mul 29 vs 53 ns,
muladd 31 vs 77, mulmuladd 73 vs 129. Whole system in quad-double: F+J 88 vs 167 µs (Fano),
7.6 vs 15.5 µs (four-bar); Taylor order 3 496 vs 853 µs (Fano), 47 vs 88 µs (four-bar).
LU + solve vs generic: double-double 2.6–2.8×, quad-double 2.6–3.4× faster at n = 6–24.
Quad-double stays expensive: on Fano a quad-double step costs ≈ 1 ms (Taylor ≈ 100× Float64).

**Robustness.** 78,853 of 78,853 succeed, plain and scaled (R6 78,850); all endpoints
certified and distinct, no duplicates, the same 95 Steiner → real `≠HC` matchings. All four
Fano scenarios are complete, 2875 / 2875 (HC.jl 2863, 2853, 2867, 2859). The three R6
`step_size_too_small` paths (Fano 1635, g1 337, g1 2103) succeed in 0.09–0.13 s each; 9
other escalated paths changed step counts (+1.0 s together). Plain vs scaled: 1,258 paths
differ.

**Cost.** Total 84.1 → 88.7 s (scaled 89.5 → 89.9 s; HC.jl 162.1 s); sum of median times
per path 16.0 → 16.7 ms. Most of the difference is machine load, not quad-double: medians
rose 2–6% on every system, including those where no path escalates (katsura10, Steiner,
tritangents), while another thread ran a Julia prototype on the machine. The
quad-double-specific cost is ≈ 1.3 s (the 3 rescued and 9 escalated paths).

**Not landed.** A split double-double LU (limbs of real and imaginary parts in separate
Float64 matrices, fused kernel in `@simd` loops; prototype `.amp/in/splitdd.jl`) is 1.0×,
1.3×, 1.5× faster than `ExtendedLU` at n = 6, 12, 24 — about 6× Float64 `SplitLU` at n = 24.

## f8ff3ed — R6: precision ladder and :accuracy_limit stop (kept, new default)

Labels `r6`, mode `interpreted`; plain at f8ff3ed, scaled at 2059e9a (harness fix only,
see below). Baseline R5c. **Change.** A stall (the R5c test) while the double-double
residual is already on raises the precision of the Jacobian, residual, LU, solve and
Taylor coefficients one level, Float64 → double-double → quad-double, for the rest of the
path, and retries the step; at most once per accepted step. Option `max_precision`,
default `:double_double` (`:quad_double` opt-in, `:float64` disables the ladder). At
`max_precision`, `accuracy_stalls = 100` rejections ending at rounding noise
(‖Δx‖_w ≤ 1e3·tol, Θ ≥ 0.1) stop the path with the new status `:accuracy_limit`. The
extended precision LU and solve are generic `LinearAlgebra.lu!`, and quad-double uses
generic `Complex{Float64x4}` arithmetic (no fused kernels).

**Diagnosis behind it.** The 37 Fano `max_steps` paths pass near infinity of the line
chart (b → λa); cond(J) grows like |x|⁶ and Float64 runs out at |x| ≈ 400, so Newton
stalls at 1e-8–5e-7 and the step hovers at ~1e-10 for 100k steps. Raising only the LU
rescues 17/37 (prototype); Jacobian and Taylor coefficients need the precision too.
Double-double carries the paths up to |x| ≈ 1e4; 3 paths peak higher and need quad-double.

**Robustness.** 78,850 of 78,853 succeed (R5c 78,816), plain and scaled; all successful
endpoints certified and distinct, no duplicates, the same 95 Steiner → real `≠HC`
matchings. Of the 37 R5c `max_steps` paths, 34 succeed; 3 (Fano 1635, g1 337, g1 2103;
quad-double rescues them) end with `step_size_too_small` after ~110 steps. Fano is now
2874, 2873, 2875, 2875 / 2875 (HC.jl 2863, 2853, 2867, 2859); with `max_precision =
:quad_double` all four are complete (43/43 on the Fano failure + crawler set). No other
path changed status; 22 changed step counts. Plain vs scaled: 1,258 paths differ.

**Cost.** Total wall time 197.6 → 84.1 s (scaled 211.1 → 89.5 s; HC.jl 162.1 s); Fano
120.0 → 9.0 s (HC.jl 13.2 s). Accepted steps 13.15M → 10.16M, factorizations per accepted step 2.41 →
2.18 (both: the 37 paths no longer run 100k steps). Sum of median times per path 16.5 →
16.0 ms (HC.jl 29.1 ms).

**Rejected variant.** The first version (acbbcf9, not kept) counted every stall, including
3 rejections in a row, with `accuracy_stalls = 10`: four-bar g1 path 4821 (a healthy
path whose steps are briefly too long near |x| ≈ 5e3) ended at `:accuracy_limit`, also
under quad-double. Counting only rounding-noise rejections was not enough for that path
(the signature also fits a slowly converging long step); 100 stalls is far below the
hundreds a failing path collects within ~1,000 steps.

**Harness fix (2059e9a).** `Scaled` multiplied the Jacobian by the Float64 matrix cᵢdⱼ,
which rounds a double-double Jacobian to Float64 accuracy: the first scaled R6 run
rescued 4 of 39 paths (35 `:accuracy_limit`). Rows and columns are now scaled in two
passes; Float64 results are unchanged.

**Follow-ups.** A double-double `SplitLU` (the generic double-double LU is ~20× Float64
at n = 24) if escalation becomes common; fused quad-double kernels only if quad-double
becomes a default.

## 87f2fca — R5c: adaptive double-double residual (kept, new default)

Labels `r5c`, mode `interpreted`, plain and `_scaled`. **Change.** `residual = :adaptive`:
Newton evaluates the residual in Float64 until an attempt stalls (rejected with
‖Δx‖_w ≤ 1e3·newton_tol and Θ ≥ 0.1, or 3 rejections in a row), then retries the same
step with a double-double residual and keeps it for the rest of the path. The final
refinement at t = 1 always uses double-double. Baseline R3b (double-double always on).

**Robustness.** Unchanged: 78,816 of 78,853 succeed (99.95%); scaled 78,814. All
successful endpoints certified and distinct, no duplicates, the same 95 Steiner → real
`≠HC` matchings, the same 37 Fano `max_steps` failures. Versus R3b no path changed
status and 1,268 changed step counts; accepted steps 13.15M, rejections per accepted step
0.063 and factorizations per accepted step 2.41 are unchanged. Plain vs scaled: 1,259
paths differ.

**Cost.** Sum of median times per path 21.5 → 16.5 ms (−23%; scaled 22.9 → 17.3; HC.jl
29.1 ms). Now faster than HC.jl on every scenario except the 2-path toy
`coinciding_paths_no_branch_point`: four-bar 2065 vs 4053 µs, Steiner → real 639 vs
1131 µs, tritangents 444 vs 681 µs, Fano 756 vs 1013 µs (R3b 1291), katsura10 355 vs
520 µs. Total wall time 210.5 → 197.6 s (HC.jl 162.1 s); the gap is the Fano `max_steps`
paths (≈2.9 s each, 37 paths, ≈105 s), which HC.jl abandons after ~100 steps.

## d3affdc — R3b: Newton stop from the observed contraction rate (kept)

Labels `r3b`, mode `interpreted`, plain and `_scaled`. **Change.** From the second update
on, Newton accepts when the estimated remaining error Θ/(1−Θ)·‖Δxₖ‖_w ≤ newton_tol
(Θ = ‖Δxₖ‖/‖Δxₖ₋₁‖) and rejects as soon as Θ ≥ 0.5. Tolerance unchanged.

**Robustness.** 78,816 of 78,853 succeed (99.95%, R3a 78,814; 2 gained, 0 lost); scaled
78,814. All successful endpoints certified and distinct, no duplicates, the same 95
Steiner → real `≠HC` matchings. Remaining failures: 37 Fano `max_steps`. Plain vs
scaled: 470 paths differ.

**Cost.** Factorizations per accepted step 2.93 → 2.41, rejections per accepted step
0.083 → 0.063, accepted steps 13.8M → 13.2M. Sum of median times per path 26.1 → 21.5 ms
(−18%; HC.jl 29.1 ms). Now faster than HC.jl on every scenario except Fano (1.2–1.3×),
five-point (1.1×) and the two 2-path toy systems; four-bar 2362 vs 4053 µs, Steiner →
real 802 vs 1131 µs, tritangents 645 vs 681 µs.

## 4f1a0e2 — R3a: reuse the last Newton LU for the Taylor coefficients (kept)

Labels `r3a`, mode `interpreted`, plain and `_scaled`. **Change.** x₁..x₃ at the accepted
point use the factorization of the final Newton iteration (one converged update before
the accepted point), as HC.jl does, instead of a refactor at the accepted point.

**Robustness.** 78,814 of 78,853 succeed (99.95%); scaled 78,807. All successful endpoints
certified and distinct, no duplicates, the same 95 Steiner → real `≠HC` matchings.
katsura10 now 1024 / 1024 (path 773 no longer hits `max_steps`). Remaining failures: 39
Fano `max_steps` (all also HC.jl failures). Versus R5b, 1 path changed status and 3,674
changed step count. Plain vs scaled: 520 paths differ.

**Cost.** Factorizations per accepted step 3.9 → 2.9, accepted steps 13.8M (unchanged).
Sum of median times per path 32.3 → 26.1 ms (−19%; HC.jl 29.1 ms). Faster than HC.jl on
four-bar, Steiner generic and → real, cyclooctane, Stewart–Gough, eco8, six-revolute;
slower on Fano (1.6×), tritangents (1.1–1.2×), katsura10 (1.16×), five-point.

## 8a3437a — R5b: weight floor from the start-set scale (kept)

Labels `r5b`, mode `interpreted`, plain and `_scaled`. **Change.** Default floor
`scale_floor · max(Mᵢ, sᵢ)` with sᵢ the median |xᵢ| over the start solutions, so a start
coordinate that is a rounded zero (1e-32 in katsura10) gets a usable weight.

**Robustness.** 78,813 of 78,853 succeed (99.95%, R5a 99.91%); scaled 78,807. All
successful endpoints certified and distinct, no duplicates; the 95 Steiner → real
`≠HC` matchings from R5a are unchanged. katsura10: 1023 / 1024 (R5a 990); 33 of the 34
former failures now take ~50 steps each, path 773 hits `max_steps` at t ≈ 0.985 (open).
All other paths take exactly the same steps as R5a. Plain vs scaled: 503 paths differ.

**Cost.** 13.9M accepted steps (+0.1M, all from katsura10 path 773's 100k steps); sum of
median times per path 32.3 ms (R5a 31.4, noise).

## 994ccdb — R5a: double-double Newton residual, always on (kept)

Labels `r5a`, mode `interpreted`, plain and `_scaled`. **Change.** Every Newton update
evaluates H(x, t) in double-double at the same Float64 point; Jacobian, LU and Taylor
coefficients stay Float64 (mixed-precision iterative refinement). Option `residual`,
default `:double_double`. Micro-benchmark: one double-double residual costs 0.2–2.0× a
Float64 F+J+LU+solve (four-bar 0.2×, Steiner 0.5×, katsura/tritangents 1.0×, Fano 2.0×).

**Robustness.** 78,780 of 78,853 succeed (99.91%, R4 94.35%); scaled 78,803. All
successful endpoints certified and distinct, no duplicates. Complete on every scenario
except katsura10 (990 / 1024, the weight-floor defect, next rung) and Fano: 2866, 2860,
2871, 2864 / 2875, now above HC.jl (2863, 2853, 2867, 2859). The 39 Fano failures are
`max_steps` (100k), all paths HC.jl also fails. Steiner → real: 3264 / 3264 on all four
targets (R4 2103–2489). **95 `≠HC` on Steiner → real**: all were R4 failures; the sets
are complete and certified distinct real, so these are start→end matchings that differ
from HC.jl's (a swap by one of the two trackers), not lost solutions. Plain vs scaled:
step counts differ on only 510 paths (R4 9,344): the rounding noise in borderline
Newton decisions is gone.

**Cost.** 13.8M accepted steps (R4 10.5M; the 49 max_steps Fano paths account for
3.3M). Rejections per accepted step 0.08 (R4 0.03), factorizations 3.9 (R4 3.7). Sum of
median times per path 31.4 ms (R4 22.1, HC.jl 29.1): the residual adds ≈ 40% per path.
Faster than HC.jl on four-bar, Steiner generic, cyclooctane, Stewart–Gough; slower on
Fano (1.9×), tritangents (1.4×), katsura10 and Steiner → real (1.08×).

**Takeaway.** Arithmetic was the main failure source. Always-on double-double is a
baseline for step-size work; a switch that turns it on only when Newton stagnates (or
from a μ·ω test) should recover most of the 40%.

## fd732eb — R4: Padé pole-distance trust region (kept)

Labels `r4`, mode `interpreted`, plain and `_scaled`. **Change.** Every step capped at
β_τ·τ, τ = minᵢ |x₂ᵢ|/|x₃ᵢ| (HC.jl's trust region, β_τ = 0.4, guard scaled by |x₁ᵢ|
instead of an absolute 1e-6). After a rejection the next attempt halves the step just
tried (previously it halved Δt, which can exceed the capped step).

**Robustness.** 74,398 of 78,853 succeed (94.35%, R2c 94.57%); scaled 74,433. All
successful endpoints certified and distinct, **no duplicates and no `≠HC` mismatches**
(R2c: 1 jump, 2 swaps); the Steiner → real jump at path 816 is gone. Per path vs R2c:
536 gained, 711 lost. Steiner generic back to 3262–3263 (R2c 3264), Steiner → real
2103, 2441, 2489, 2228 (R2c 2185–2479), four-bar 8640–8652. 3,785 of the 4,455 failures
stop within 1e-6 of t = 1. Plain vs scaled: steps differ on 9,344 paths.

**Cost.** 10.48M accepted steps (R2c 6.69M, +57%; HC.jl 11.7M), but rejections per
accepted step drop 0.35 → 0.03 and factorizations per step 5.0 → 3.7 (HC.jl ≈ 3.5).
Sum of median times per path 22.1 ms (R2c 18.8, HC.jl 29.1); still faster than HC.jl
on every hard system.

**Takeaway.** The cap now sets almost every step, and the ×2/÷2 rule rarely matters.
Step size should come from an error estimate (R3) with the trust region as an upper
bound; β_τ = 0.4 should be revisited there.

## c7ee8e1 — R2c: coordinate-wise Padé(2,1) predictor (kept, one path jump)

Labels `r2c`, mode `interpreted`, plain and `_scaled`. **Change.** x̂ᵢ = xᵢ + h x₁ᵢ +
h² x₂ᵢ / (1 − h x₃ᵢ/x₂ᵢ) from the same x₁..x₃ as Taylor-3, HC.jl's fallback to Taylor
where x₂ᵢ or x₃ᵢ is negligible (step h in place of its trust region). No pole-distance
step limit yet (R4).

**Robustness.** 74,573 of 78,853 succeed (94.57%, R2b 94.07%); scaled 74,520. Steiner
generic now complete on all four targets (3264 / 3264, R2b 3262–3263); four-bar
8646–8652; Steiner → real 2185, 2479, 2467, 2281 / 3264 (R2b 2087–2398); katsura10 990.
3,644 of the 4,280 failures stop within 1e-6 of t = 1.
**First path jump:** on `steiner_conics_real`, path 816 ends on path 2547's endpoint
(certified, so 2185 certified but 2184 distinct; 2547 matches HC.jl, 816 does not). Two
more `≠HC` paths (steiner_conics_real 816, steiner_conics_real_g1 637) and one in the
scaled run: certified distinct endpoints, but not the endpoint HC.jl reaches from the
same start (a swap by one of the two trackers). Expected without a trust region: the
rational predictor can leap past a nearby pole. Plain vs scaled: steps differ on 8,343.

**Cost.** 6.69M accepted steps (R2b 8.25M, −19%; HC.jl 11.7M, −43%). Rejections 0.35,
factorizations 5.0, solves 8.1 per accepted step. Sum of median times per path 18.8 ms
(R2b 21.5, HC.jl 29.1); faster than HC.jl on every hard system (four-bar 2220 vs 4053 µs,
Steiner → real 905 vs 1131 µs, tritangents 595 vs 681 µs).

## 41a2555 — R2b: Taylor predictor of order 3 (kept)

Labels `r2b`, mode `interpreted`, plain and `_scaled`. The tracker code is c4e4a81
(`predictor_order = 3` by default); 41a2555 only adds the R2a log. **Change.** Adds x₃:
one more incremental Taylor pass and one solve, no new LU.

**Robustness.** 74,180 of 78,853 succeed (94.07%, R2a 93.67%); scaled 74,204. All
successful endpoints certified and distinct, no `≠HC` mismatches. Steiner → real 2087,
2365, 2398, 2204 / 3264; katsura10 990; Fano unchanged. 3,990 of the 4,673 failures stop
within 1e-6 of t = 1. Plain vs scaled: step counts differ on 8,960 paths.

**Cost.** 8.25M accepted steps (R2a 11.3M, −27%; HC.jl 11.7M, so −30% vs HC.jl).
Rejections 0.34 and factorizations 5.0 per accepted step unchanged, solves 8.0. Sum of
median times per path 21.5 ms (R2a 26.5, HC.jl 29.1). Now faster than HC.jl on every
hard system except tritangents base (728 vs 681 µs) and Steiner → real g2 (862 vs 841);
four-bar 2388 vs 4053 µs, Steiner 433 vs 583 µs.

## b687fe9 — R2a: Taylor predictor of order 2 (kept)

Labels `r2a`, mode `interpreted`, plain and `_scaled`. **Change.** x̂ = x + h x₁ + h² x₂;
x₂ from one incremental Taylor pass and one solve with the LU already used for x₁ (no
new LU). Baseline is R1.

**Robustness.** 73,859 of 78,853 succeed (93.67%, R1: 92.77%); scaled 73,884. All
successful endpoints certified and distinct, no `≠HC` mismatches. Steiner → real
1997, 2276, 2322, 2147 / 3264 (R1: 1831–2146); katsura10 990 (unchanged), Fano
unchanged within 3 paths. 4,300 of the 4,994 failures stop within 1e-6 of t = 1
(accuracy-limited, as for R1). Plain vs scaled: step counts differ on 9,674 paths.

**Cost.** 11.3M accepted steps (R1: 24.4M, −54%; HC.jl 11.7M). Rejections per accepted
step 0.34 and factorizations per step 5.0 unchanged (the ×2/÷2 rule); solves per step
6.0 → 7.0. Sum of median times per path over the 30 scenarios 26.5 ms (R1 49.9 ms,
HC.jl 29.1 ms). Faster than HC.jl on four-bar (3326 vs 4053 µs), katsura10, cyclooctane,
Steiner generic, Fano; slower on Steiner → real (1369 vs 1131 µs) and tritangents.

## a07e732 — harness records final t and accuracy; R1 rerun (no tracker change)

Label `r1`, mode `interpreted`. Same counts as 7ab323f (73,148 / 78,853). Of the 5,705
failures, 4,987 (87%) stop within 1e-6 of the target (4,429 within 1e-10) with the last
weighted Newton update in (1e-8, 1e-6): accuracy-limited, not lost. Nearly all
Steiner → real failures are of this kind (13 of 5,018 stop earlier). The 705 that stop
before t = 1 − 1e-2 are Fano (617), katsura10 (34), four-bar (31), Steiner generic (7)
and others: genuine mid-path failures, as under R0.

## Decision after R1 (owner, 2026-11-08)

R1 is **kept** as the new baseline (dynamic weighted norm, `floor = :path_max`). Its
success regression against R0 is intended: R1 demands per-coordinate relative accuracy,
which R0 never did (R0 was relative to the largest coordinate, so a coordinate of 0.02
next to 20 only got ≈ 1e-5 relative accuracy). Later rungs compare against R1 and must
recover the lost paths without loosening the norm. The `accuracy` and `start_set` floors
stay available as options.

Open questions for the next rungs:

- Does the norm need to be fixed, or should it adapt, e.g. to the observed Newton
  convergence speed (contraction rate)?
- When is high accuracy actually needed? On ill-conditioned stretches the derivatives
  change fast, so a tighter corrector is plausibly right there; elsewhere a looser one
  may track just as safely at lower cost. This has to be balanced against step size.
- Accuracy-limited Newton (stalls near the target, e.g. Steiner → real at
  t ≈ 1 − 1e-12) can be fixed by evaluating the residual in higher precision, without a
  double-double Jacobian or LU (mixed-precision iterative refinement).
- The harness should separate "path reached the target" from "endpoint accuracy"
  (record the final t and the achieved accuracy per path).

## 530cbe0 — R1 floor variants `accuracy` and `start_set` (both rejected)

Labels `r1_accuracy`, `r1_start_set`, mode `interpreted`, plain and `_scaled`; run with
`floor=accuracy` / `floor=start_set` (default stays `path_max`, i.e. R1). All successful
endpoints certified and distinct; all failures `step_size_too_small`.

| variant | success plain / scaled | Steiner → real (base, g1–g3) | katsura10 | steps differ plain vs scaled |
|---|---|---|---|---|
| R0 | 98.05% / 98.52% | 3016, 3061, 3045, 3035 | 1024 | 75,645 |
| R1 (`path_max`) | 92.77% / 92.83% | 1831, 2113, 2146, 1956 | 990 | 10,786 |
| `accuracy` | 96.52% / 96.55% | 2661, 2837, 2798, 2713 | 990 | 9,541 |
| `start_set` | 92.79% / 92.83% | 1828, 2108, 2145, 1947 | 1024 | 10,749 |

- `start_set` fixes katsura10: its 34 R1 failures come from the running-maximum floor.
  It does nothing for Steiner → real, where the floor never binds.
- `accuracy` recovers about two thirds of the Steiner → real loss. Remaining failures
  stall at t ≈ 1 − 1e-12 with Newton stuck at 1–4·10⁻⁸ relative on five coordinates:
  the attainable accuracy at the near-singular real target. The μ floor only updates on
  accepted steps, so it cannot adapt when no step near t = 1 is accepted. It keeps
  R1's katsura10 failures (same running-maximum floor in the clamp).
- Cost: 24.3–24.4M accepted steps for all R1 variants (R0 21.8M, +12%).

**Takeaway.** Neither floor recovers R0 on every scenario; see the decision above.

## 7ab323f — R1: weighted-norm Newton test (kept, see decision above)

Labels `r1`, mode `interpreted`, plain and `_scaled`. **Change.** Newton converges when
maxᵢ |Δxᵢ| / wᵢ ≤ 1e-8 with wᵢ = max(|xᵢ|, 1e-4 · max |xᵢ| on the path so far), instead of
‖Δx‖∞ ≤ 1e-8 (1 + ‖x‖∞).

**Robustness: regression.** 73,148 of 78,853 succeed (92.77%, R0: 98.05%); scaled 73,203.
All successful endpoints certified and distinct; all failures `step_size_too_small`.
Steiner → real drops to 1831, 2113, 2146, 1956 / 3264 (R0: 3016–3061), katsura10 to
990 / 1024 (R0: 1024); Fano loses up to 7 paths per target; the rest is unchanged.
Diagnosis on 8 failing Steiner → real paths: all stall at t ≈ 1 − 1e-6 with weighted
Newton updates stuck at 1–2·10⁻⁸ on the small coordinates (|xᵢ| ≈ 0.02–0.3 next to
10–20). The target is ill-conditioned, and 1e-8 relative accuracy per coordinate is not
attainable there; R0's test is relative to the largest coordinate and much looser.

**Invariance: improved.** Per path, plain vs scaled accepted-step counts differ on 10,786
of 78,853 paths (R0: 75,645). The rest is rounding (row scaling changes pivoting), which
flips borderline Newton decisions.

**Cost.** 24.4M accepted steps (R0: 21.8M, +12%); time per path +5–20%.

**Takeaway.** The weighted norm works; the lost paths are accuracy-limited near the
target. Floor variants tested in 530cbe0.

## 2b2e13a — R0 on the scaled harness (no tracker change)

Label `r0`, mode `interpreted`, file suffix `_scaled`. Every system tracked as
G(y) = c .* F(d .* y) with seeded random cᵢ, dⱼ ∈ 10^U(-3, 3), applied around the
unchanged program. Supersedes the `2bf2b75` scaled rows, which rewrote (expanded) the
equations.

**Robustness.** 77,687 of 78,853 succeed (98.52%, plain R0: 98.05%); all successful
endpoints are certified and distinct. R0 is not scale-invariant: success counts move on
Steiner → real (3016–3061 plain vs 3124–3139 scaled), four-bar and Fano by a few paths,
and 23 certified Steiner → real endpoints differ from HC.jl's endpoint of the same start
(path swapping by one of the two trackers; not yet investigated).

**Cost.** 20.6M accepted steps vs 21.8M plain; time per path within ±10% of plain on the
hard systems, so the wrapper adds no measurable cost.

## 4b3a0e9 — R0 on more targets per hard system (no tracker change)

Label `r0`, mode `interpreted`. The harness gained `<name>_g1`..`_g3` for four-bar, Fano,
Steiner and tritangents (same start set, three more random complex targets), and
`steiner_conics_real_g1`..`_g3` (generic → real, starting from each Steiner `_g<k>`
target). 30 scenarios, 78,853 paths.

**Robustness.** 77,313 succeed (98.05%); all 1,540 failures are `step_size_too_small`.
Every successful R0 endpoint is certified and distinct. The new targets confirm the
earlier picture, so the spread is target noise, not a single bad instance:

| scenario family | R0 certified distinct (base, g1, g2, g3) | HC.jl |
|---|---|---|
| steiner_conics_real | 3016, 3061, 3045, 3035 / 3264 | 3264 each |
| fano_quintic_lines | 2747, 2725, 2714, 2712 / 2875 | 2863, 2853, 2867, 2859 |
| alt_nine_point_four_bar | 8642, 8638, 8652, 8647 / 8652 | 8652 each |
| steiner_conics | 3262, 3262, 3263, 3262 / 3264 | 3264 each |
| tritangents | 720 each | 720 each |

**Cost.** 21.8M accepted steps vs HC.jl's 11.7M (1.87×). Time per path 1.4–2.1× HC.jl on
the hard families (four-bar_g1 4305 vs 3074 µs, steiner_real_g3 2542 vs 1195 µs).

## 13167e8 — R0 on the hard harness (no tracker change)

Label `r0`, mode `interpreted`. Same tracker as fe36a61; the harness gained four-bar
(8652), Fano quintic (2875), tritangents (720) and Steiner (3264) from certified monodromy
sets, plus `steiner_conics_real` (generic → real conics, 3264 real solutions). Endpoints
are certified with HC.jl (`certification.tsv`).

**Robustness.** 22,137 of 22,528 paths succeed (98.26%); all 391 failures are
`step_size_too_small`. Every successful R0 endpoint is certified and distinct, so there is
no path jumping on any system.

| scenario | R0 certified distinct | HC.jl certified distinct |
|---|---|---|
| steiner_conics_real | 3016 / 3264 (real) | 3264 / 3264 (real) |
| fano_quintic_lines | 2747 / 2875 | 2863 / 2875 |
| alt_nine_point_four_bar | 8642 / 8652 | 8652 / 8652 |
| steiner_conics | 3262 / 3264 | 3264 / 3264 |
| cyclooctane | 1406 / 1408 | 1408 / 1408 |
| stewart_gough_fk | 39 / 40 | 40 / 40 |
| all others | complete | complete |

**Cost.** 6.31M accepted steps vs HC.jl's 3.44M (1.8×). Median time per path 1.5–2.0× HC.jl
on the hard systems (four-bar 5999 vs 4053 µs, steiner real 2242 vs 1131 µs).

**Takeaway.** The generic → real Steiner scenario is the hardest case (248 failures, 7.6%),
then Fano (128, 4.5%). Both are the targets for the step-size and precision rungs.

## fe36a61 — R0: naive baseline tracker

Label `r0`, mode `interpreted`. Apple M4 Max, Julia 1.13.3, single thread.

**Change.** First tracker: straight-line parameters, Euler predictor, Newton with at most 3
iterations and test `‖Δx‖∞ ≤ 1e-8 (1 + ‖x‖∞)`, step ×2 after 3 accepted steps and ÷2 on
rejection, Float64, no endgame. Evaluation via `InterpretedSystem`, linear algebra via
`SplitLU`.

**Robustness.** 7,049 of 7,057 paths succeed (99.89%). All 8 failures are
`step_size_too_small`: steiner_conics 5/3264, cyclooctane 2/1408, stewart_gough_fk 1/40.
HC.jl tracks all 7,057. No duplicate endpoints and no endpoint mismatches against HC.jl
on paths both finished, including both path-jumping test systems.

**Cost.**
- Accepted steps are 1.3–2.2× HC.jl's (steiner 669k vs 300k, katsura10 130k vs 98k).
- Rejections are high: 25–33% of all steps on the larger systems.
- About 5.0 factorizations and 6.0 solves per accepted step (HC.jl: ~3.5 and ~6.8). Each
  accepted step refactors at the accepted point; each Newton iteration refactors.
- Median time per path is 1.1–1.8× HC.jl's (`compile = :all`), e.g. katsura10 600 vs
  520 µs, steiner_conics 1247 vs 701 µs.

**Next rungs suggested by this.** The step-size rule is the main cost (rejections and
step count); factorizations per step are the second.
