# Path Tracking Golden Baseline & Robustness Evaluation Framework

Alongside the certified continuation benchmark in [`README.md`](README.md), this directory provides two complementary reproducible verification tools for regular-endpoint path tracking in `HomotopyContinuation.jl`:

1. **[`golden_baseline.jl`](golden_baseline.jl)** — Ground-truth regular-endpoint baseline (52 cases, 81,160 paths) spanning all linear algebra backends, homotopy path types, synthetic hard crossings, and the 37-scenario cached regular-endpoint corpus.
2. **[`framework.jl`](framework.jl)** — 12-suite perturbation, invariance, adversarial geometry, efficiency, ablation, and hyperparameter sensitivity framework for detecting algorithm flaws and tracking regressions against small changes.

---

## 1. Golden Path Tracking Baseline (Regular Endpoints)

### Corpus (52 cases, 81,160 paths)
- **Self-contained synthetic & fixture suite (`--suite synthetic`, 15 cases, 1,288 paths)**:
  - Dense square LU across `:linear`, `:arc`, and `:geometric` paths (`SplitLU`)
  - Structured linear algebra backends: `BlockSchurLU`, `BLU_SLOT`, `ConstRowSchurLU`, `BandedLU`
  - Overdetermined & squared QR backends: `SplitQR`/`BatchQR`, `SquaredSystem`
  - Hard regular crossings, high-dimensional folds, sub-ULP pinches, overdetermined folds, and real-world hard fixtures (`fixture_fano_arc`, `fixture_steiner_real`)
- **Cached real-world regular suite (`--suite cached`, 37 cases, 79,872 paths)**:
  - Every regular-endpoint parameter homotopy scenario from `benchmarks/cache/*.jls` (excluding the 9 singular/at-infinity instance scenarios).

### Ground-Truth Construction & Verification Criteria
- Synthetic cases use exact closed-form analytic continuation or verified reference endpoints.
- Cached cases (`--build-golden`) are established via strict conservative tracking (`β_τ = 0.25`, `_STRICT_RULES`, `detours = :none`), reverse-path verification on every path (`verify = :all`), and interval Krawczyk certification (`certify = :mild`) to prove distinct regular zeros and exact `start -> end` bijection.
- Every baseline comparison checks:
  - **0 failures**, **0 status diffs**, **0 coordinate diffs** (`‖x - x_gold‖_∞ / max(1, ‖x‖_∞, ‖x_gold‖_∞) ≤ 1e-6`, exact per-start match — no path swapping permitted)
  - Exact deterministic work metrics (`accepted`, `rejected`, `factorizations`, `solves`, `cost_units`, `retracked`, `ext_paths`)
  - Multi-worker median wall-clock time (`wall_ms`, `--workers 8 --reps 3`)

### Commands

```bash
# Build & verify golden ground truth (writes to gitignored cache)
julia --project=. -t 8 benchmarks/robustness/golden_baseline.jl \
  --suite all --build-golden benchmarks/cache/golden/regular_endpoints.jls

# Verify current tracker against golden ground truth and compare to PR #764 baseline
julia --project=. -t 8 benchmarks/robustness/golden_baseline.jl \
  --suite all --workers 8 --reps 3 \
  --golden benchmarks/cache/golden/regular_endpoints.jls \
  --compare-tsv benchmarks/robustness/golden_regular_baseline_pr764.tsv \
  --out-tsv benchmarks/robustness/golden_regular_baseline_simplified.tsv

# Fast self-contained subset (no benchmarks/cache required)
julia --project=. -t 8 benchmarks/robustness/golden_baseline.jl --suite synthetic
```

---

## 2. Algorithm Robustness Evaluation Framework

### Design Principle
Standard endpoint benchmarks test a tracker at a single initial step size, crossing location, coordinate basis, and dimension, allowing brittle heuristics to look clean by step-grid luck or retry masking. `framework.jl` evaluates **first-pass tracking** (`retrack = ()`, `detours = :none`, except where restart behavior is explicitly tested) under controlled small perturbations across 12 orthogonal axes:

| Suite | Axis Tested | Failure Modes Targeted |
| :--- | :--- | :--- |
| `S01_h0_jitter` | Initial-step jitter (`11` log-spaced `h0` scales) | Step-grid alignment luck on folds, overdetermined systems, sub-ULP pinches, and real fixtures |
| `S02_phase_sweep` | Crossing location sweep `t* ∈ (0, 1)` | Hidden exchanges (`SQ`), fold/pinch phase sensitivity, late/early crossings |
| `S03_scaling` | Row/column scaling (`10^±3`, `2^±30`, `10^±12`), subnormal traps, `Scaled` wrapper | Determinant overflow/underflow corruption, wrapper-dependent guard disabling |
| `S04_symmetry` | Row/col permutations, Haar unitary equation/variable mixing, complex phase rotations | Basis-dependent heuristics, phase-drift blind spots |
| `S05_dim_cliffs` | Dimension padding (`n = 2..58`), sub-ULP pinches (`n = 1..16`), multi-vanishing rows (`k/n = 1/12..6/12`) | Hardcoded dimension cliffs, row-median dilution |
| `S06_context` | Scalar vs batch parity, lane packing, segment splitting near folds | Scalar/batch divergence, cross-lane interference, restart boundary fragility |
| `S07_adversarial` | Opposing fwd/bwd folds, `α = 3/2` branch point, `120°` cubic branch, asymmetric twin folds, overdetermined rotation+fold | Singularity-distance overshoot, multiplicity overshoot, opposing row-scale drift |
| `S08_gap_frontier` | Logarithmic gap frontier `δ ∈ [10^-3, 10^-18]` × `h0` jitters | Precision escalation/de-escalation failures, deep-pinch restart losses |
| `S09_micro_perturb` | Parameter micro-perturbations on real fixtures (`fano`, `steiner`) | Sensitivity of real-world near-singular arcs to tiny parameter shifts |
| `S10_zeno_guard` | Benign smooth inflections, smooth drift, steady phase rotation, smooth turning points | False-positive guard slowdowns and Zeno step-size traps |
| `S11_ablation` | Leave-One-Out (LOO) ablation over every `RegularPathOptions` flag | Dead/redundant flags, safety vs speedup attribution |
| `S12_sensitivity` | Hyperparameter sweeps (`β_τ ∈ [0.4, 0.95]`, `newton_tol ∈ [1e-6, 1e-10]`) | Guard-cutoff cliffs and tolerance fragility |

### Metrics
- **PSR (Perturbation Survival Rate)**: Fraction of perturbation trials completing with 0 failures and 0 branch jumps.
- **Jumps / Fails**: Exact count of branch swaps (wrong endpoint) and non-convergent paths.
- **Work-Variance (`max/min`)**: Ratio of maximum to minimum factorizations across a perturbation sweep (detects brittle step-count spikes).

### Commands

```bash
# Run all suites + Leave-One-Out component ablation
julia --project=. benchmarks/robustness/framework.jl \
  --ablation --out benchmarks/robustness/robustness_simplified.tsv

# Run selected suites
julia --project=. benchmarks/robustness/framework.jl --only S03,S05,S07,S12
```

### Checked-In Baseline Snapshots
- [`golden_regular_baseline_pr764.tsv`](golden_regular_baseline_pr764.tsv) / [`golden_regular_baseline_simplified.tsv`](golden_regular_baseline_simplified.tsv)
- [`robustness_pr764.tsv`](robustness_pr764.tsv) / [`robustness_simplified.tsv`](robustness_simplified.tsv)
