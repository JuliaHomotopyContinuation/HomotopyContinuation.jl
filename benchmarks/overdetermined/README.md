# Overdetermined (`m > n`) Tracking & Monodromy Benchmark Suite

**30 live-verified overdetermined (`m > n`) polynomial systems** extracted from our arXiv corpus (`papers/catalog.json`), designed specifically to test **overdetermined path tracking** (Gauss–Newton / QR least-squares Newton / squaring + residual check / excess-solution rejection) and **overdetermined `monodromy_solve`** in both HomotopyContinuation.jl v3 and v2.

Every system has been live-verified in **`HomotopyContinuation.jl v2.22.4`** (`30/30 PASS`):
- **25 parameterized monodromy + tracking benchmarks** (`supports_monodromy = true`): exact algebraically fabricated seed pair `(x0, p0)` with `‖F(x0; p0)‖ ≤ 1e-12`, full column rank `rank(J_x) == n`, exact `monodromy_solve` root count, and exact parameter-homotopy tracking `p0 → p1` to machine relative residual (`~1e-16`–`1e-12`).
- **5 adversarial / edge-case benchmarks** (`supports_monodromy = false`): subset-selection impossibility tests, sharp `n! → 1 → 0` inconsistent-target rejection, generic inconsistency vs. 176-root equi-area slice, and an overdetermined singular endgame test (`54` regular + `54` multiplicity-2 roots).

---

## Quick Usage (Solver-Agnostic: Works with Both HomotopyContinuation v3 and v2)

```julia
include("benchmarks/overdetermined/suite.jl")
using .OverdeterminedSuite
using HomotopyContinuation # v3 or v2

# Build any single benchmark
spec = get_benchmark("five_point_Rt")
inst = spec.build(Variable, System)
# inst = (; F, m, n, k, x0, p0, p1, p_inconsistent, expected_roots, group_action, extra)

# Run overdetermined monodromy & parameter-homotopy tracking:
# res_mon = monodromy_solve(inst.F, [inst.x0], inst.p0)
# res_trk = solve(inst.F, solutions(res_mon); start_parameters=inst.p0, target_parameters=inst.p1)

# Filter by tier (:smoke, :vision, :high_excess, :physics, :edge_cases)
list_benchmarks(tier = :smoke)
```

To re-run the `HomotopyContinuation.jl` baseline verification:
```bash
julia --project=benchmarks/hc benchmarks/overdetermined/verify_hcjl.jl [name1 name2 ...]
```

---

## Verified Benchmark Roster (30/30 PASS in `HC.jl 2.22.4`)

### Tier 1 — Smoke & Unit Tests (`:smoke`, 6 systems, 3–10 roots)

| System | Paper (arXiv) | `m × n` (`ex`) | `k` | Roots | HC.jl `mon` / `trk` | Key Feature |
|---|---|---:|---:|---:|---|---|
| `twisted_cubic_slice` | `1710.06362` / `1912.04394` | `5 × 4` (`1`) | 9 | **3** | 4.9s* / 0.23s | Simplest non-CI curve slice + chart |
| `seiler_prime_curve_slice` | `1602.00700` §8.4 | `4 × 3` (`1`) | 4 | **3** | 1.6s / 0.07s | Affine rational cubic curve + slice |
| `eigenvector_pencil_n4_slice` | `2606.20432` Prop. 2.2 | `6 × 4` (`2`) | 9 | **6** | 1.9s / 0.07s | 4 determinantal cubics + slice + chart |
| `minors_3x5_linear` | HC.jl `minors` companion | `10 × 3` (`7`) | 60 | **10** | 1.9s / 0.07s | Pure cubics; 10 roots vs 27 squared Bézout |
| `five_point_demazure_reduced` | `2112.03444` §4 Eqs. 8–10 | `9 × 3` (`6`) | 36 | **10** | 1.6s / 0.07s | Nullspace-reduced 5-pt Demazure cubics |
| `five_point_demazure_full` | `1710.06362` / `2212.01596` | `16 × 9` (`7`) | 39 | **10** | 2.2s / 0.08s | 9 Demazure + `det(E)` + 5 epipolar + chart (deg 1, 3) |

*\*Includes first-call JIT compilation time.*

### Tier 2 — Computer Vision Minimal Problems (`:vision`, 9 systems, 7–312 roots)

| System | Paper (arXiv) | `m × n` (`ex`) | `k` | Roots | HC.jl `mon` / `trk` | Key Feature |
|---|---|---:|---:|---:|---|---|
| `five_point_Rt` | `2507.10407` §2.3 & §5 | `12 × 11` (`1`) | 30 | **20** | 2.3s / 0.08s | $\mathbb{Z}_2$ twisted pair (`group_action`); `det(R)-1` locally dependent yet halves 40→20 |
| `five_point_Rt_redundant` | `2507.10407` §5 (verbatim) | `15 × 11` (`4`) | 30 | **20** | 2.5s / 0.08s | Keeps 3 exact duplicate rows of $RR^\top - I$ |
| `six_point_radial_distortion` | `1710.06362` §7.2 Eq. 12 | `16 × 10` (`6`) | 33 | **52** | 4.3s / 0.12s | $\mathbb{P}^8 \times \mathbb{C}$, mixed degs `[1, 3, 4]`, nonlinear params |
| `projective_2pt_6line` | `2503.04351` Table 9 `(2,0,6,0)` | `36 × 18` (`18`) | 48 | **7** | 6.8s / 0.13s | `m = 2n` pure quadrics; 7 roots vs $2^{18} = 262{,}144$ Bézout |
| `projective_9line_3view` | `2503.04351` Table 9 `(0,0,9,0)` | `36 × 18` (`18`) | 54 | **36** | 16.5s / 0.36s | `m = 2n` pure bilinear quadrics, unconstrained params |
| `calibrated_3collinear_1pt` | `1903.10008` Table 1 `3100_0` | `24 × 11` (`13`) | 21 | **64** | 11.5s / 0.35s | Pure cubics; Cayley $d_v = 0$ spurious loci + large-norm roots |
| `rolling_shutter_7pt_linear` | `2403.11295` Fig. 4 `270000001` | `14 × 13` (`1`) | 30 | **140** | 11.3s / 0.27s | Breaks twisted-pair symmetry; `det(R)-1` halves 280→140 |
| `cleveland_3pt_1line` | `1903.10008` Table 1 `3010_0` | `22 × 11` (`11`) | 24 | **216** | 19.0s / 0.43s | Mixed degs `[3, 4]`, unconstrained 24D param space |
| `chicago_3pt_2line` | `1903.10008` Table 1 `3002_1` | `20 × 11` (`9`) | 24 | **312** | 26.2s / 0.48s | Canonical trifocal benchmark; large-norm Cayley roots |

### Tier 3 — High-Excess Varieties & Determinantal ED (`:high_excess`, 7 systems, `ex = 3` to `35`)

| System | Paper (arXiv) | `m × n` (`ex`) | `k` | Roots | HC.jl `mon` / `trk` | Key Feature |
|---|---|---:|---:|---:|---|---|
| `c3z3_quiver_moduli_slice` | `1210.6038` §4.1.1 | `14 × 9` (`5`) | 50 | **6** | 1.4s / 0.09s | 9 F-term quadrics + 5 affine slices |
| `grassmann_gr24_ed_11` | `2601.22843` Thm. 5.1 | `10 × 6` (`4`) | 10 | **12** | 3.9s / 0.08s | ED-general surface `(1,1)` in $\operatorname{Gr}(2,4)$, 5×5 minors |
| `hilbert_gr26_slice` | `2103.16363` Prop. 1.2 (`I_8`) | `24 × 15` (`9`) | 143 | **14** | 3.3s / 0.10s | 15 Plücker quadrics of $\operatorname{Gr}(2,6)$ + 8 slices + chart |
| `hilbert_hilb2_p2_slice` | `2103.16363` Prop. 1.2 (`I_4`) | `50 × 15` (`35`) | 79 | **21** | 6.5s / 0.13s | **Extreme excess 35**; 1,003 spurious roots in 10-eq squaring |
| `lowrank_ed_3x3_r2_s2` | `2010.15636` Table 3 | `19 × 9` (`10`) | 7 | **25** | 1.4s / 0.07s | Rank $\le 2$ $3\times 3$ ED with 2 zeros; lower-rank spurious loci |
| `lowrank_ed_4x4_r2_s1` | `2010.15636` Table 3 | `48 × 16` (`32`) | 15 | **21** | 5.3s / 0.13s | **Excess 32**; 16 cubic minors + 32 quadrics, linear params |
| `skew6_rank4_slice` | `1507.07069` §5.3 Table 4 | `15 × 12` (`3`) | 39 | **45** | 2.5s / 0.09s | Kernel-parameterized rank-4 skew-symmetric $6\times 6$ 3-fold |

### Tier 4 — Physics & Exact Polynomial Syzygies (`:physics`, 2 systems)

| System | Paper (arXiv) | `m × n` (`ex`) | `k` | Roots | HC.jl `mon` / `trk` | Key Feature |
|---|---|---:|---:|---:|---|---|
| `dipole_cluster_n2` | `1408.4412` SI Eqs. 1–3 | `8 × 6` (`2`) | 9 | **12** | 1.2s / 0.09s | 2 exact cross-product syzygies, $\mathbb{Z}_2$ polarity `x -> -x` |
| `dipole_cluster_n3` | `1408.4412` SI Eqs. 1–3 | `12 × 9` (`3`) | 27 | **120** | 3.5s / 0.10s | 3 exact syzygies; specializes 120→96 on equilateral triangle |

### Tier 5 — Adversarial & Edge-Case Torture Tests (`:edge_cases`, 6 systems)

| System | Paper (arXiv) | `m × n` (`ex`) | `k` | Roots | Verified Behavior |
|---|---|---:|---:|---:|---|
| `wampler_sommese_3lines` | `2609.28909` Ex. 1.3 | `3 × 2` (`1`) | 0 | **3** | Every 2-eq subset drops to a 1D line (proves subset selection fails) |
| `bassik_3dm_no_instance` | `2609.28909` Thm. 4.1 | `4 × 3` (`1`) | 0 | **3** | Radical ideal with 3 simple rational roots; NO 3-eq subset keeps all 3 isolated |
| `unlabeled_sensing_q4` | `2405.16407` Thm. 1 | `4 × 3` (`1`) | 4 | **1** / **0** | Degs `[1,2,3,4]`: `1` root at consistent `p0`, **`0` (inconsistent!)** at `p_inconsistent` (vs `6` for $Q_3$) |
| `two_4simplex_gravity` | `2402.17080` §VI.A Eq. 19 | `16 × 14` (`2`) | 16 | **176** / **0** | **`0` (inconsistent!)** for generic `p_inconsistent`, **`176` nonsingular** on equi-area `p0` |
| `c3z3_quiver_reducible_slice` | `1210.6038` §4.1.2 | `12 × 9` (`3`) | 30 | **6** & **1** | Reducible 6 components `[6,6,6,1,1,1]`: `x0` finds 6, `extra[:x0_deg1]` stays at 1 |
| `cyclic9_sliced_singular` | `1408.2721` §4.3 | `11 × 9` (`2`) | 0 | **108** | Overdetermined singular endgame: **54 regular + 54 multiplicity-2 singular** |

---

## Companion Existing Overdetermined Files in Workspace

- Fixed quadratic-entry 3×5 minors (`10 × 3`, deg 6, 80 roots + 136 excess): `benchmarks/systems/hcjl/minors_3x5.toml`
- 39 additional non-complete-intersection varieties in `benchmarks/decomposition/` (adding `dim` generic slices yields strictly overdetermined `m > n` systems, e.g. `eigenvector_d3_n5_surface.toml` `8×5` deg 10, `funtf_f52_so2_surface.toml` `12×10` deg 80, `hilbert_scheme_y5_p14.toml` `27×15` deg 56).

## Numerical Implementation Notes Caught During Verification

1. **Scale-aware residual checking on overdetermined roots:** Cayley-parameterized minimal problems (`calibrated_3collinear_1pt`, `chicago_3pt_2line`) have genuine isolated roots near 180° rotations with `‖x‖ ~ 10²`, so unscaled `‖F(x)‖∞` can be `1e-7`–`1e-6` even when relative residual `‖F(x)‖ / (‖J(x)‖ · max(1, ‖x‖))` is `~2e-16`. Excess-solution / consistency filters should check scaled residual or Gauss–Newton step `‖J⁺ F‖`, not a flat absolute `‖F‖` threshold!
2. **Locally dependent yet globally essential equations:** In `five_point_Rt` and `rolling_shutter_7pt_linear`, $\mathrm{d}(\det R - 1)$ is in the row span of $\mathrm{d}(R R^\top - I_3)$ at every point of $\mathrm{SO}(3)$, so Jacobian column rank is full (`n`) without it, yet omitting it doubles the solution count (`20→40` and `140→280`) via $R \mapsto -R$.
3. **Inconsistent-target rejection:** On `unlabeled_sensing_q4` and `two_4simplex_gravity` at `p_inconsistent`, Gauss–Newton / least-squares Newton can converge to a stationary point of $\frac{1}{2}\|F(x)\|^2$ with $J(x)^\top F(x) = 0$ but $\|F(x)\| > 0$; overdetermined trackers must explicitly reject nonzero-residual endpoints.
