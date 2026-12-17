# Large-Scale Monodromy Benchmark Suite (`benchmarks/large_scale/`)

This directory is a dedicated **large-scale stress-test bucket** separated from the smaller robustness suite in `benchmarks/systems/`. It collects **26 arXiv-verified polynomial and rational monodromy benchmark systems** spanning **96,120 to 1,847,560** isolated complex solutions across two difficulty tiers:

- **Tier A (`:tier_a`, 16 systems)**: `96k – 363k` solutions (stress-test tier runnable on a workstation via `run_tier_a.jl`).
- **Tier B (`:tier_b`, 10 systems)**: `460k – 1.85M` solutions (hero-scale / multi-hour to multi-day tier).

## Symbolic Determinants (`symbolic_det` / `LinearAlgebra.det`)

Every formulation containing $m \times m$ determinants with $m \ge 3$ constructs them via **`HomotopyContinuation.ModelKit.symbolic_det`** (which also backs `LinearAlgebra.det` on `AbstractMatrix{<:Symbolic}`), expanding via singleton row/column peeling and bitmask-memoized sparse-ordered Laplace directly into standard hash-consed `DAGArena` expression nodes (shared subminors, zero divisions, full 8-wide SIMD & `CompiledSystem` support):

| System | Tier | Determinant Usage | Determinants |
|---|---|---|---:|
| `cc_lih_ccs_4_8` | `tier_a` | $4 \times 4$ Plücker minors of $M(t) = [I_4 \; \tilde T]$ | 69 (`4×4`) |
| `cegm_gr38_scattering` | `tier_a` | $3 \times 3$ Plücker minors of $3 \times 8$ $M(x, y)$ | 48 (`3×3`) |
| `quartic_symmetroid_q4` | `tier_b` | $4 \times 4$ pencil determinants $\det(\sum x_i^{(q)} A_i(b))$ at 35 fixed interpolation nodes | 35 (`4×4`) |
| `rolling_shutter_rs1_1628k` | `tier_b` | $\det(R_i) - 1 = 0$ for cameras $i = 2, 3, 4$ | 3 (`3×3`) |
| `cc_flag_fl234_7` | `tier_b` | $3 \times 3$ and $4 \times 4$ subdeterminants of $4 \times 8$ $M(t)$ | 90 (`55×3×3, 35×4×4`) |

---

## Tier A Catalog (`96k – 363k` solutions)

| # | Name | arXiv | `m × n × k` | Expected Roots | Symmetry / Orbits | `symbolic_det` | Notes |
|---:|---|---|---|---:|---|:---:|---|
| 1 | `cubic_surface_pgl4_orbit` | `1909.06620` | `16 × 16 × 45` | `96,120` | trivial | — | PGL(4)-orbit degree of cubic surface; linear chart on $\mathbb{P}^{15}$ |
| 2 | `so7_orthogonal_group` | `1609.08722` | `49 × 49 × 21` *(or `k=1050`)* | `111,616` | trivial | — | Parallel slice of $SO(7)$; Cayley seed stays off $O^-(7)$ without $\det X = 1$ |
| 3 | `cc_li_ccsd_3_8` | `2308.05258` | `46 × 46 × 1541` | `145,608` | trivial | — | First-quantized CCSD for Lithium (deg 3, symmetric $H$) |
| 4 | `cc_lih_ccs_4_8` | `2308.05258` | `17 × 17 × 1054` | `154,441` | trivial | **yes (69)** | CCS on $\operatorname{Gr}(4,8)$ for LiH (deg 4, symmetric $H$) |
| 5 | `positive_gr29_ml` | `2401.03684` | `14 × 14 × 36` | `177,840` | trivial | — | Rational $d\log$ ML equations on $\operatorname{Gr}(2,9)$ |
| 6 | `cluster_scattering_d7` | `2109.13900` | `7 × 7 × 49` | `183,256` | trivial | — | Rational $d\log$ scattering equations on $D_7$ cluster space |
| 7 | `cyclic11` | `1609.08722` | `11 × 11 × 112` | `184,756` | $\mathbb{Z}_{11}$ (`16,796` orbits) | — | Sparse coefficient cyclic-11 family; free $\mathbb{Z}_{11}$ scaling |
| 8 | `line_multiview_m11_ed` | `2203.01694` | `15 × 15 × 33` | `≥ 187,406` | trivial | — | Deg-5 ED critical points of 11-view line multiview variety (lower bound) |
| 9 | `cegm_gr38_scattering` | `2012.05041` | `8 × 8 × 48` | `188,112` | trivial | **yes (48)** | Rational CEGM $X(3,8)$ equations (`149,408` real at Eq. 14) |
| 10 | `watt1_sixbar_n7` | `2005.00327` | `60 × 60 × 20` | `198,614` | trivial | — | Pure-quadratic Watt I 6-bar 7-position synthesis (`fixed=:A` per Table 1) |
| 11 | `tensor_singular_tuples_6_8_13` | `2206.08606` | `27 × 27 × 624` | `201,536` | trivial | — | Pure-quadratic singular vector tuples of $6 \times 8 \times 13$ tensor |
| 12 | `secant_sigma6_3_4_6` | `1305.0779` | `66 × 66 × 66` | `206,472` orbits | $S_6$ (`|G|=720`, unexpanded) | — | Degree of $\sigma_6(\mathbb{P}^2 \times \mathbb{P}^3 \times \mathbb{P}^5)$ |
| 13 | `tensor_decomp_4_5_7` | `1501.00090` | `140 × 140 × 140` | `≥ 222,556` orbits | $S_{10}$ (`10!`, **quotient dedup**) | — | Rank-10 decomposition of $4 \times 5 \times 7$ tensors; needs quotient dedup |
| 14 | `gaussian_mixture_4_moments` | `1612.08807` | `12 × 12 × 12` | `248,400` | $S_4$ (`10,350` orbits) | — | 4-component univariate Gaussian mixture moments (variances $v_i = \sigma_i^2$) |
| 15 | `cc_spinor_splus_n7` | `2505.17276` | `22 × 22 × 1177` | `318,118` | trivial | — | Fock-space CC on spinor variety $S^+_7$ (64 even sub-Pfaffians) |
| 16 | `chy_scattering_m012` | `2012.05041` | `9 × 9 × 54` | `362,880` (`9!`) | trivial | — | Rational CHY $\mathcal{M}_{0,12}$ equations (**all real** for $s > 0$) |

> **Note on `sixbar_linkage_synthesis` (`2011.05000`, `22×22, k=224`, `92,752`)**: `arXiv:2011.05000` does not print the 224-parameter generalized start system `[PM14, Eq. (35)]`, and the external Plecnik–McCarthy PDF was not publicly fetchable. Rather than fabricating an unverified monomial support, it is intentionally omitted until `[PM14, Eq. (35)]` is obtained directly. (`watt1_sixbar_n7` provides a verified 6-bar linkage benchmark in Tier A.)

---

## Tier B Catalog (`460k – 1.85M` solutions)

| # | Name | arXiv | `m × n × k` | Expected Roots | Symmetry / Orbits | `symbolic_det` | Notes |
|---:|---|---|---|---:|---|:---:|---|
| 17 | `rayleigh_ritz_determinantal` | `2512.06939` | `21 × 21 × 325` | `460,351` | trivial | — | Projective Lagrange Rayleigh–Ritz on rank $\le 3$ $5 \times 5$ matrices |
| 18 | `rolling_shutter_scanline_532k` | `2506.22069` | `89 × 89 × 105` | `≥ 532,000` | trivial | — | Gravity-prior rolling-shutter `(C, 15, 5)` square minimal problem |
| 19 | `matmul_secant_sigma5` | `1512.04312` | `50 × 50 × 50` | `581,584` orbits | $S_5$ (`|G|=120`, unexpanded) | — | Degree of $\sigma_5(\mathbb{P}^2 \times \mathbb{P}^3 \times \mathbb{P}^4)$ for matrix-mult border rank |
| 20 | `projection_gr_d10` | `2401.03684` | `45 × 45 × 25` | `672,288` | trivial | — | Lemma 6.7 cubic witness slice of projection Grassmannian $\mathrm{pGr}(5,10)$ |
| 21 | `rayleigh_ritz_binary_tt6` | `2512.06939` | `14 × 14 × 2080` | `≥ 691,127` | trivial | — | Order-6 binary tensor train $V_{(2)_6,(1,2,2,2,1)}$ (direct deg-4 chart) |
| 22 | `quartic_symmetroid_q4` | `2110.06608` | `25 × 25 × 900` | `≥ 849,998` | 9D fiber (**quotient dedup**) | **yes (35)** | Quartic symmetroid $Q_4 \cap L_2$; deduplicate modulo $w(b) \in \mathbb{C}^{35}$ |
| 23 | `resonance_arrangement_r6` | `2412.20869` | `6 × 6 × 64` | `1,066,044` | trivial *(or $\mathbb{Z}_2$ centered)* | — | 63 hyperplanes of $\mathcal{R}_6$ + positive quadric (**all real** at `(1..1, 32)`) |
| 24 | `rolling_shutter_rs1_1628k` | `2403.11295` | `45 × 42 × 36` | `≥ 1,627,967` | trivial | **yes (3)** | **Overdetermined** (excess 3) signature `410020001` (4 $\mathrm{RS}_1$ cams, 1 pt, 2 lines) |
| 25 | `cc_flag_fl234_7` | `2505.17276` | `20 × 20 × 1630` | `1,821,528` | trivial | **yes (90)** | Fock-space CC on partial flag variety $\mathcal{F}\ell(2,3,4;7)$ |
| 26 | `pv_powerflow_c20` | `2011.14977` | `38 × 38 × 20` | `1,323,272` nontriv | $\mathbb{Z}_2 \times \mathbb{Z}_2$ (`330,818` orbits) | — | Pure-quadratic $C_{20}$ cycle power flow (`1,847,560` total w/ `524,288` trivial) |

---

## Running the Benchmarks

### 1. Verify all 26 builders, seeds, Jacobian ranks, symmetries, and `symbolic_det` nodes
```bash
julia --project=. benchmarks/large_scale/run_tier_a.jl --tier=all --verify-seeds
```

### 2. Quick end-to-end smoke test across all Tier A problems
```bash
julia --threads=8 --project=. benchmarks/large_scale/run_tier_a.jl --smoke --block-orbits --include-quotient
```

### 3. Full Tier A stress run (with resumable checkpoints and CSV logging)
```bash
julia --threads=8 --project=. benchmarks/large_scale/run_tier_a.jl \
    --block-orbits --include-quotient \
    --checkpoints=/tmp/hc_tier_a_ckpt \
    --failure-logs=/tmp/hc_tier_a_failures \
    --csv=/tmp/hc_tier_a_results.csv
```

The optional `--failure-logs` directory contains one TSV file per system.
You can turn on [failure logging](../../docs/checkpoints.md#monodromy-failure-log)
when you restart a saved run. Earlier failures have only aggregate counts.

### 4. Targeted subset or Tier B runs
```bash
# Fast symmetry-reduced Tier A warmup targets:
julia --threads=8 --project=. benchmarks/large_scale/run_tier_a.jl \
    --only=gaussian_mixture_4_moments,cyclic11

# Timed Tier B exploratory run:
julia --threads=8 --project=. benchmarks/large_scale/run_tier_a.jl \
    --tier=tier_b --timeout=600 --checkpoints=/tmp/hc_tier_b_ckpt
```

### Counts and memory

Use `--block-orbits` for `secant_sigma6_3_4_6`. The usual symmetry search stores
720 permutations per orbit. These coordinates alone can use 146 GiB.
Use `--include-quotient` for `tensor_decomp_4_5_7`. Both options store one
representative per orbit. The search compares all coordinates and checks for
a one-to-one match between the blocks within the numerical tolerance.
The runner uses `same_class = block_permutation_classes(blocks)`. With
`--tearing=safe`, the tracker can eliminate seven coordinates from
`tensor_decomp_4_5_7`. HomotopyContinuation reconstructs the coordinates at the current
node for each comparison. The checkpoint stores the reduced points.
HomotopyContinuation rebuilds the comparison index when the search resumes. Use
`--tearing=none` for the full system. The same seed can produce different
paths if the number of tracked variables changes.
Certificates apply to the individual representatives. They do not prove
that all orbits were found. The Tier B quartic symmetroid has a different
group action. The runner skips it until a suitable comparison is available.

The CSV column `target_match` checks both the orbit count and the number of
returned points. For a lower bound, a larger count also passes this check.
Use `certified_all` to check if all returned points have distinct certificates.
The runner reports an error if a full run misses its target or if
the return or certification is incomplete.

For a separate memory measurement, run one system per Julia process with
`--only=NAME`. The column `process_peak_rss_bytes` includes Julia startup,
compilation, warmup and all prior systems in the process. The columns
`wall_s`, `gc_s` and `allocated_bytes` measure the call to `monodromy_solve`.
Allocated bytes include memory that Julia reused or released during the call.
