# Large monodromy problems

This directory contains 26 systems from articles on the arXiv with 96,120 to 1,847,560 isolated complex solutions. They can be used to test `monodromy_solve` for a large number of solutions. Smaller systems are in [`benchmarks/systems/`](../systems/README.md).

* Tier A (`:tier_a`) contains 16 systems with 96k to 363k solutions. They can be computed on a workstation with `run_tier_a.jl`.
* Tier B (`:tier_b`) contains 10 systems with 460k to 1.85M solutions. These computations take from several hours to several days.

## Determinants

Determinants of size at least 3 are constructed by `HomotopyContinuation.ModelKit.symbolic_det`, which is also used by `LinearAlgebra.det` for symbolic matrices. It expands the determinant such that common minors are only stored once. No divisions are needed.

| System | Tier | Determinant Usage | Determinants |
|---|---|---|---:|
| `cc_lih_ccs_4_8` | `tier_a` | $4 \times 4$ Plücker minors of $M(t) = [I_4 \; \tilde T]$ | 69 (`4×4`) |
| `cegm_gr38_scattering` | `tier_a` | $3 \times 3$ Plücker minors of $3 \times 8$ $M(x, y)$ | 48 (`3×3`) |
| `quartic_symmetroid_q4` | `tier_b` | $4 \times 4$ pencil determinants $\det(\sum x_i^{(q)} A_i(b))$ at 35 fixed interpolation nodes | 35 (`4×4`) |
| `rolling_shutter_rs1_1628k` | `tier_b` | $\det(R_i) - 1 = 0$ for cameras $i = 2, 3, 4$ | 3 (`3×3`) |
| `cc_flag_fl234_7` | `tier_b` | $3 \times 3$ and $4 \times 4$ subdeterminants of $4 \times 8$ $M(t)$ | 90 (`55×3×3, 35×4×4`) |

## Tier A

In the following tables `m × n × k` are the numbers of equations, variables and parameters.

| # | Name | arXiv | `m × n × k` | Expected Roots | Symmetry / Orbits | `symbolic_det` | Notes |
|---:|---|---|---|---:|---|:---:|---|
| 1 | `cubic_surface_pgl4_orbit` | `1909.06620` | `16 × 16 × 45` | `96,120` | trivial | | PGL(4)-orbit degree of cubic surface; linear chart on $\mathbb{P}^{15}$ |
| 2 | `so7_orthogonal_group` | `1609.08722` | `49 × 49 × 21` *(or `k=1050`)* | `111,616` | trivial | | Parallel slice of $SO(7)$; Cayley seed stays off $O^-(7)$ without $\det X = 1$ |
| 3 | `cc_li_ccsd_3_8` | `2308.05258` | `46 × 46 × 1541` | `145,608` | trivial | | First-quantized CCSD for Lithium (deg 3, symmetric $H$) |
| 4 | `cc_lih_ccs_4_8` | `2308.05258` | `17 × 17 × 1054` | `154,441` | trivial | yes (69) | CCS on $\operatorname{Gr}(4,8)$ for LiH (deg 4, symmetric $H$) |
| 5 | `positive_gr29_ml` | `2401.03684` | `14 × 14 × 36` | `177,840` | trivial | | Rational $d\log$ ML equations on $\operatorname{Gr}(2,9)$ |
| 6 | `cluster_scattering_d7` | `2109.13900` | `7 × 7 × 49` | `183,256` | trivial | | Rational $d\log$ scattering equations on $D_7$ cluster space |
| 7 | `cyclic11` | `1609.08722` | `11 × 11 × 112` | `184,756` | $\mathbb{Z}_{11}$ (`16,796` orbits) | | Sparse coefficient cyclic-11 family; free $\mathbb{Z}_{11}$ scaling |
| 8 | `line_multiview_m11_ed` | `2203.01694` | `15 × 15 × 33` | `≥ 187,406` | trivial | | Deg-5 ED critical points of 11-view line multiview variety (lower bound) |
| 9 | `cegm_gr38_scattering` | `2012.05041` | `8 × 8 × 48` | `188,112` | trivial | yes (48) | Rational CEGM $X(3,8)$ equations (`149,408` real at Eq. 14) |
| 10 | `watt1_sixbar_n7` | `2005.00327` | `60 × 60 × 20` | `198,614` | trivial | | Pure-quadratic Watt I 6-bar 7-position synthesis (`fixed=:A` per Table 1) |
| 11 | `tensor_singular_tuples_6_8_13` | `2206.08606` | `27 × 27 × 624` | `201,536` | trivial | | Pure-quadratic singular vector tuples of $6 \times 8 \times 13$ tensor |
| 12 | `secant_sigma6_3_4_6` | `1305.0779` | `66 × 66 × 66` | `206,472` orbits | $S_6$ (`|G|=720`, unexpanded) | | Degree of $\sigma_6(\mathbb{P}^2 \times \mathbb{P}^3 \times \mathbb{P}^5)$ |
| 13 | `tensor_decomp_4_5_7` | `1501.00090` | `140 × 140 × 140` | `≥ 222,556` orbits | $S_{10}$ (`10!`, quotient) | | Rank-10 decomposition of $4 \times 5 \times 7$ tensors; computed up to symmetry |
| 14 | `gaussian_mixture_4_moments` | `1612.08807` | `12 × 12 × 12` | `248,400` | $S_4$ (`10,350` orbits) | | 4-component univariate Gaussian mixture moments (variances $v_i = \sigma_i^2$) |
| 15 | `cc_spinor_splus_n7` | `2505.17276` | `22 × 22 × 1177` | `318,118` | trivial | | Fock-space CC on spinor variety $S^+_7$ (64 even sub-Pfaffians) |
| 16 | `chy_scattering_m012` | `2012.05041` | `9 × 9 × 54` | `362,880` (`9!`) | trivial | | Rational CHY $\mathcal{M}_{0,12}$ equations (all real for $s > 0$) |

The linkage problem `sixbar_linkage_synthesis` (arXiv:2011.05000, `22×22`, `k=224`, `92,752` solutions) is not included. The article does not contain the start system with 224 parameters from `[PM14, Eq. (35)]`, and we could not access the reference. The system `watt1_sixbar_n7` is another example for the synthesis of a six-bar linkage.

## Tier B

| # | Name | arXiv | `m × n × k` | Expected Roots | Symmetry / Orbits | `symbolic_det` | Notes |
|---:|---|---|---|---:|---|:---:|---|
| 17 | `rayleigh_ritz_determinantal` | `2512.06939` | `21 × 21 × 325` | `460,351` | trivial | | Projective Lagrange Rayleigh–Ritz on rank $\le 3$ $5 \times 5$ matrices |
| 18 | `rolling_shutter_scanline_532k` | `2506.22069` | `89 × 89 × 105` | `≥ 532,000` | trivial | | Gravity-prior rolling-shutter `(C, 15, 5)` square minimal problem |
| 19 | `matmul_secant_sigma5` | `1512.04312` | `50 × 50 × 50` | `581,584` orbits | $S_5$ (`|G|=120`, unexpanded) | | Degree of $\sigma_5(\mathbb{P}^2 \times \mathbb{P}^3 \times \mathbb{P}^4)$ for matrix-mult border rank |
| 20 | `projection_gr_d10` | `2401.03684` | `45 × 45 × 25` | `672,288` | trivial | | Lemma 6.7 cubic witness slice of projection Grassmannian $\mathrm{pGr}(5,10)$ |
| 21 | `rayleigh_ritz_binary_tt6` | `2512.06939` | `14 × 14 × 2080` | `≥ 691,127` | trivial | | Order-6 binary tensor train $V_{(2)_6,(1,2,2,2,1)}$ (direct deg-4 chart) |
| 22 | `quartic_symmetroid_q4` | `2110.06608` | `25 × 25 × 900` | `≥ 849,998` | 9D fiber (quotient) | yes (35) | Quartic symmetroid $Q_4 \cap L_2$; deduplicate modulo $w(b) \in \mathbb{C}^{35}$ |
| 23 | `resonance_arrangement_r6` | `2412.20869` | `6 × 6 × 64` | `1,066,044` | trivial *(or $\mathbb{Z}_2$ centered)* | | 63 hyperplanes of $\mathcal{R}_6$ + positive quadric (all real at `(1..1, 32)`) |
| 24 | `rolling_shutter_rs1_1628k` | `2403.11295` | `45 × 42 × 36` | `≥ 1,627,967` | trivial | yes (3) | Overdetermined (excess 3) signature `410020001` (4 $\mathrm{RS}_1$ cams, 1 pt, 2 lines) |
| 25 | `cc_flag_fl234_7` | `2505.17276` | `20 × 20 × 1630` | `1,821,528` | trivial | yes (90) | Fock-space CC on partial flag variety $\mathcal{F}\ell(2,3,4;7)$ |
| 26 | `pv_powerflow_c20` | `2011.14977` | `38 × 38 × 20` | `1,323,272` nontriv | $\mathbb{Z}_2 \times \mathbb{Z}_2$ (`330,818` orbits) | | Pure-quadratic $C_{20}$ cycle power flow (`1,847,560` total w/ `524,288` trivial) |

## Run the benchmarks

The following command checks the construction of all 26 systems, the start pairs, the ranks of the Jacobian matrices, the symmetries and the determinants.

```bash
julia --project=. benchmarks/large_scale/run_tier_a.jl --tier=all --verify-seeds
```

For a short test of all systems in Tier A use `--smoke`.

```bash
julia --threads=8 --project=. benchmarks/large_scale/run_tier_a.jl --smoke --block-orbits --include-quotient
```

To compute all solutions of the systems in Tier A, use the next command. The computation can be continued from its checkpoints, and the results are written to a CSV file.

```bash
julia --threads=8 --project=. benchmarks/large_scale/run_tier_a.jl \
    --block-orbits --include-quotient \
    --checkpoints=/tmp/hc_tier_a_ckpt \
    --failure-logs=/tmp/hc_tier_a_failures \
    --csv=/tmp/hc_tier_a_results.csv
```

If `--failure-logs` is given, a TSV file with the failed paths is written for each system; see [failure logging](../../docs/checkpoints.md#monodromy-failure-log). It can also be used when a computation is continued. In this case, only the number of the earlier failures is known.

It is also possible to choose single systems, or to run Tier B with a time limit.

```bash
# Fast symmetry-reduced Tier A warmup targets:
julia --threads=8 --project=. benchmarks/large_scale/run_tier_a.jl \
    --only=gaussian_mixture_4_moments,cyclic11

# Timed Tier B exploratory run:
julia --threads=8 --project=. benchmarks/large_scale/run_tier_a.jl \
    --tier=tier_b --timeout=600 --checkpoints=/tmp/hc_tier_b_ckpt
```

### Symmetry and memory

For `secant_sigma6_3_4_6` use the option `--block-orbits`. Otherwise, all 720 permutations of every solution are stored, and the coordinates alone can need 146 GiB. For `tensor_decomp_4_5_7` use `--include-quotient`. In both cases only one representative of every orbit is stored. For this, the option `same_class = block_permutation_classes(blocks)` of `monodromy_solve` is used. Two solutions are in the same class if their blocks agree up to a permutation within the numerical tolerance.

With `--tearing=safe` seven coordinates of `tensor_decomp_4_5_7` can be eliminated. They are computed again when two solutions are compared, and the checkpoints only contain the remaining coordinates. To track all variables use `--tearing=none`. Note that for the same seed the paths can be different if the number of variables changes.

The certificates are for the representatives. They do not prove that all orbits were found. The system `quartic_symmetroid_q4` in Tier B has a different group action, for which no comparison is implemented. It is skipped.

### Output

The CSV file contains the following columns, among others.

| Column | Meaning |
|---|---|
| `target_match` | Whether the number of orbits and the number of returned points are as expected. If only a lower bound is known, they can also be larger. |
| `certified_all` | Whether all returned points are certified as distinct solutions. |
| `wall_s`, `gc_s`, `allocated_bytes` | The time, the time for garbage collection, and the allocated memory for the call of `monodromy_solve`. The last number includes memory that was released or used again during the call. |
| `process_peak_rss_bytes` | The maximal memory of the Julia process. This includes starting Julia, compilation and all systems that were computed before in the same process. To measure the memory for one system, start a new process with `--only=NAME`. |

An error is thrown if a full computation does not find the expected number of solutions, or if solutions are missing in the output or are not certified.
