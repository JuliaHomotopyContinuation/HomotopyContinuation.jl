# Systems with more equations than variables

This is a collection of 30 polynomial systems with m equations in n variables, where m > n. Most of them are taken from papers on the arXiv. They are used for testing path tracking and `monodromy_solve` for overdetermined systems. In particular, it is tested whether solutions of a square subsystem that do not satisfy all equations are removed.

For 25 of the systems there is a start pair `(x0, p0)` with `‖F(x0; p0)‖ ≤ 1e-12`, such that the Jacobian matrix has rank n, and the number of solutions is known. For these systems `supports_monodromy = true`. The other five systems are special cases, for which `supports_monodromy = false`. For some of them no square subsystem has the same isolated solutions. Others have no solution for a generic target parameter, and one system has singular solutions.

## Usage

```julia
include("benchmarks/overdetermined/suite.jl")
using .OverdeterminedSuite
using HomotopyContinuation

spec = get_benchmark("five_point_Rt")
inst = spec.build(Variable, System)
# inst = (; F, m, n, k, x0, p0, p1, p_inconsistent, expected_roots, group_action, extra)

# Compute all solutions by monodromy and track them to the parameter p1
res_mon = monodromy_solve(inst.F, [inst.x0], inst.p0)
res_trk = solve(inst.F, solutions(res_mon); start_parameters=inst.p0, target_parameters=inst.p1)

# Select systems by :smoke, :vision, :high_excess, :physics or :edge_cases
list_benchmarks(tier = :smoke)
```

The numbers of solutions in the tables below were computed with release 2.22.4. This can be repeated by the following command.

```sh
julia --project=benchmarks/reference benchmarks/overdetermined/verify.jl [name1 name2 ...]
```

## List of systems

In the following tables `ex` is the number m - n of additional equations and `k` is the number of parameters. The times are for `monodromy_solve` (`mon`) and for tracking all solutions from `p0` to `p1` (`trk`).

### Small systems (`:smoke`, 6 systems)

| System | Paper (arXiv) | `m × n` (`ex`) | `k` | Roots | Time `mon` / `trk` | Remarks |
|---|---|---:|---:|---:|---|---|
| `twisted_cubic_slice` | `1710.06362` / `1912.04394` | `5 × 4` (`1`) | 9 | 3 | 4.9s* / 0.23s | Simplest non-CI curve slice + chart |
| `seiler_prime_curve_slice` | `1602.00700` §8.4 | `4 × 3` (`1`) | 4 | 3 | 1.6s / 0.07s | Affine rational cubic curve + slice |
| `eigenvector_pencil_n4_slice` | `2606.20432` Prop. 2.2 | `6 × 4` (`2`) | 9 | 6 | 1.9s / 0.07s | 4 determinantal cubics + slice + chart |
| `minors_3x5_linear` | see `minors_3x5.toml` | `10 × 3` (`7`) | 60 | 10 | 1.9s / 0.07s | Pure cubics; 10 roots vs 27 squared Bézout |
| `five_point_demazure_reduced` | `2112.03444` §4 Eqs. 8–10 | `9 × 3` (`6`) | 36 | 10 | 1.6s / 0.07s | Nullspace-reduced 5-pt Demazure cubics |
| `five_point_demazure_full` | `1710.06362` / `2212.01596` | `16 × 9` (`7`) | 39 | 10 | 2.2s / 0.08s | 9 Demazure + `det(E)` + 5 epipolar + chart (deg 1, 3) |

*) This time includes compilation.

### Minimal problems in computer vision (`:vision`, 9 systems)

| System | Paper (arXiv) | `m × n` (`ex`) | `k` | Roots | Time `mon` / `trk` | Remarks |
|---|---|---:|---:|---:|---|---|
| `five_point_Rt` | `2507.10407` §2.3 & §5 | `12 × 11` (`1`) | 30 | 20 | 2.3s / 0.08s | $\mathbb{Z}_2$ twisted pair (`group_action`); `det(R)-1` locally dependent yet halves 40→20 |
| `five_point_Rt_redundant` | `2507.10407` §5 (verbatim) | `15 × 11` (`4`) | 30 | 20 | 2.5s / 0.08s | Keeps 3 exact duplicate rows of $RR^\top - I$ |
| `six_point_radial_distortion` | `1710.06362` §7.2 Eq. 12 | `16 × 10` (`6`) | 33 | 52 | 4.3s / 0.12s | $\mathbb{P}^8 \times \mathbb{C}$, mixed degs `[1, 3, 4]`, nonlinear params |
| `projective_2pt_6line` | `2503.04351` Table 9 `(2,0,6,0)` | `36 × 18` (`18`) | 48 | 7 | 6.8s / 0.13s | `m = 2n` pure quadrics; 7 roots vs $2^{18} = 262{,}144$ Bézout |
| `projective_9line_3view` | `2503.04351` Table 9 `(0,0,9,0)` | `36 × 18` (`18`) | 54 | 36 | 16.5s / 0.36s | `m = 2n` pure bilinear quadrics, unconstrained params |
| `calibrated_3collinear_1pt` | `1903.10008` Table 1 `3100_0` | `24 × 11` (`13`) | 21 | 64 | 11.5s / 0.35s | Pure cubics; Cayley $d_v = 0$ spurious loci + large-norm roots |
| `rolling_shutter_7pt_linear` | `2403.11295` Fig. 4 `270000001` | `14 × 13` (`1`) | 30 | 140 | 11.3s / 0.27s | Breaks twisted-pair symmetry; `det(R)-1` halves 280→140 |
| `cleveland_3pt_1line` | `1903.10008` Table 1 `3010_0` | `22 × 11` (`11`) | 24 | 216 | 19.0s / 0.43s | Mixed degs `[3, 4]`, unconstrained 24D param space |
| `chicago_3pt_2line` | `1903.10008` Table 1 `3002_1` | `20 × 11` (`9`) | 24 | 312 | 26.2s / 0.48s | Trifocal problem; large-norm Cayley roots |

### Systems with many additional equations (`:high_excess`, 7 systems)

| System | Paper (arXiv) | `m × n` (`ex`) | `k` | Roots | Time `mon` / `trk` | Remarks |
|---|---|---:|---:|---:|---|---|
| `c3z3_quiver_moduli_slice` | `1210.6038` §4.1.1 | `14 × 9` (`5`) | 50 | 6 | 1.4s / 0.09s | 9 F-term quadrics + 5 affine slices |
| `grassmann_gr24_ed_11` | `2601.22843` Thm. 5.1 | `10 × 6` (`4`) | 10 | 12 | 3.9s / 0.08s | ED-general surface `(1,1)` in $\operatorname{Gr}(2,4)$, 5×5 minors |
| `hilbert_gr26_slice` | `2103.16363` Prop. 1.2 (`I_8`) | `24 × 15` (`9`) | 143 | 14 | 3.3s / 0.10s | 15 Plücker quadrics of $\operatorname{Gr}(2,6)$ + 8 slices + chart |
| `hilbert_hilb2_p2_slice` | `2103.16363` Prop. 1.2 (`I_4`) | `50 × 15` (`35`) | 79 | 21 | 6.5s / 0.13s | 1,003 spurious roots in 10-eq squaring |
| `lowrank_ed_3x3_r2_s2` | `2010.15636` Table 3 | `19 × 9` (`10`) | 7 | 25 | 1.4s / 0.07s | Rank $\le 2$ $3\times 3$ ED with 2 zeros; lower-rank spurious loci |
| `lowrank_ed_4x4_r2_s1` | `2010.15636` Table 3 | `48 × 16` (`32`) | 15 | 21 | 5.3s / 0.13s | 16 cubic minors + 32 quadrics, linear params |
| `skew6_rank4_slice` | `1507.07069` §5.3 Table 4 | `15 × 12` (`3`) | 39 | 45 | 2.5s / 0.09s | Kernel-parameterized rank-4 skew-symmetric $6\times 6$ 3-fold |

### Physics (`:physics`, 2 systems)

In these systems there are polynomial relations (syzygies) between the equations.

| System | Paper (arXiv) | `m × n` (`ex`) | `k` | Roots | Time `mon` / `trk` | Remarks |
|---|---|---:|---:|---:|---|---|
| `dipole_cluster_n2` | `1408.4412` SI Eqs. 1–3 | `8 × 6` (`2`) | 9 | 12 | 1.2s / 0.09s | 2 exact cross-product syzygies, $\mathbb{Z}_2$ polarity `x -> -x` |
| `dipole_cluster_n3` | `1408.4412` SI Eqs. 1–3 | `12 × 9` (`3`) | 27 | 120 | 3.5s / 0.10s | 3 exact syzygies; specializes 120→96 on equilateral triangle |

### Special cases (`:edge_cases`, 6 systems)

| System | Paper (arXiv) | `m × n` (`ex`) | `k` | Roots | Result |
|---|---|---:|---:|---:|---|
| `wampler_sommese_3lines` | `2609.28909` Ex. 1.3 | `3 × 2` (`1`) | 0 | 3 | Every 2-eq subset drops to a 1D line so no two of the equations suffice |
| `bassik_3dm_no_instance` | `2609.28909` Thm. 4.1 | `4 × 3` (`1`) | 0 | 3 | Radical ideal with 3 simple rational roots; no 3-eq subset keeps all 3 isolated |
| `unlabeled_sensing_q4` | `2405.16407` Thm. 1 | `4 × 3` (`1`) | 4 | 1 / 0 | Degs `[1,2,3,4]`: `1` root at consistent `p0`, `0` (inconsistent) at `p_inconsistent` (vs `6` for $Q_3$) |
| `two_4simplex_gravity` | `2402.17080` §VI.A Eq. 19 | `16 × 14` (`2`) | 16 | 176 / 0 | `0` (inconsistent) for generic `p_inconsistent`, `176` nonsingular on equi-area `p0` |
| `c3z3_quiver_reducible_slice` | `1210.6038` §4.1.2 | `12 × 9` (`3`) | 30 | 6 & 1 | Reducible 6 components `[6,6,6,1,1,1]`: `x0` finds 6, `extra[:x0_deg1]` stays at 1 |
| `cyclic9_sliced_singular` | `1408.2721` §4.3 | `11 × 9` (`2`) | 0 | 108 | Overdetermined singular endgame: 54 regular + 54 multiplicity-2 singular |

## Related systems in this repository

- The 3 × 3 minors of a 3 × 5 matrix with quadratic entries (10 equations in 3 variables of degree 6, 80 solutions and 136 excess solutions) are in `benchmarks/systems/hcjl/minors_3x5.toml`.
- In `benchmarks/decomposition/` there are 39 varieties that are not complete intersections. If we add `dim` generic linear equations, we get systems with m > n. Examples are `eigenvector_d3_n5_surface.toml` (8 × 5, degree 10), `funtf_f52_so2_surface.toml` (12 × 10, degree 80) and `hilbert_scheme_y5_p14.toml` (27 × 15, degree 56).

## Remarks on the numerics

1. The problems `calibrated_3collinear_1pt` and `chicago_3pt_2line` use the Cayley parametrization of rotations. They have isolated solutions close to rotations by 180°, where `‖x‖` is about 10². There, `‖F(x)‖∞` can be between `1e-7` and `1e-6`, although the relative residual `‖F(x)‖ / (‖J(x)‖ · max(1, ‖x‖))` is about `2e-16`. To decide whether all equations are satisfied one should therefore use the relative residual or the Gauss–Newton step `‖J⁺ F‖`, and not a fixed bound for `‖F‖`.
2. In `five_point_Rt` and `rolling_shutter_7pt_linear` the derivative of $\det R - 1$ is in the row span of the derivative of $R R^\top - I_3$ at every point of $\mathrm{SO}(3)$. So the Jacobian matrix has rank n also without the equation $\det R = 1$. If we omit this equation, however, the number of solutions doubles from 20 to 40 and from 140 to 280, because of the symmetry $R \mapsto -R$.
3. For `unlabeled_sensing_q4` and `two_4simplex_gravity` at the parameter `p_inconsistent`, the Gauss–Newton method can converge to a critical point of $\frac{1}{2}\|F(x)\|^2$, i.e., $J(x)^\top F(x) = 0$ but $\|F(x)\| > 0$. Such endpoints are not solutions and must be rejected.
