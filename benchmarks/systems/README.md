# Benchmark polynomial systems

This is a collection of polynomial systems for testing the tracking of parameter homotopies. For every system we give its source and the expected number of solutions. Each system is stored in a TOML file, and the equations are written in infix notation that can be parsed by `Meta.parse`. The files can therefore also be used with other solvers.

```
benchmarks/systems/
  tier_a/   parameter homotopies from applications (kinematics, vision, chemistry, power flow, geometry)
  tier_b/   families of increasing size (coefficient-parameter families, constructions for path jumping)
  tier_c/   endgame: target parameters with singular endpoints or paths to infinity
  tier_d/   large systems: many unknowns, many terms, many parameters (written by generate.jl)
  hcjl/     systems from the test suite and the benchmarks of HomotopyContinuation.jl that are not in tier_a-c
  validate.jl
```

To check all files run the following command. Only the standard library of Julia is needed.

```
julia benchmarks/systems/validate.jl
```

This checks the format that is described below. The equations must parse, and they can only use the allowed operations and the declared names. The systems must be square unless the file says otherwise, the vectors of values must have the correct length, and every equation must have a finite value at a random complex point.

## File format

```toml
name = "stewart_gough_fk"          # == file name
tier = "A"                         # "A" | "B" | "C" | "D" | "HC" (== directory)
description = "..."
tags = ["kinematics", ...]
variables = ["n1", "n2", ...]      # unknowns, in order
parameters = ["A21", ...]          # may be empty (see [parametrization])
equations = ["n1^2 + n2^2 + n3^2 - 1", ...]

# optional top-level keys
variable_groups = [[...], [...]]   # multi-homogeneous structure (variables are listed in group order)
square = false                     # only for over/underdetermined systems
example_parameters = ["0.645275", ...]      # a realistic instance from the source
start_parameters   = ["0.1+2.0im", ...]     # start pair from the source (tier C / hcjl test cases)
start_solution     = [...]
target_parameters  = [...]                  # target instance (required in tier C)
target_solution    = [...]
generator = "..."                  # how to produce other members of a family (e.g. katsura-n)
benchmark_paths = "..."            # which parameter paths to track (path-jumping constructions)

[source]
citation = "..."                   # paper(s) for the system and its count
url = "..."                        # pinned link to the file the equations were taken from
file = "Repo@commit:path:lines"    # same, as text

[solutions]
generic_nonsingular = 40           # nonsingular solutions for generic (complex) parameters
generic_nonsingular_formula = "2^N = 2^100"  # instead, when the count does not fit in a TOML integer
count_source = "..."               # where that number comes from
target_endpoints = "..."           # tier C: what happens at target_parameters
expected_outcome = "..."           # single-path / path-jumping cases: what a correct tracker returns
zero_dimensional = false           # only for systems where no count applies
count_known = false                # count not known (hcjl/rigid_multiview)

[parametrization]
kind = "explicit"                  # "explicit" | "coefficients" | "pointer" | "fixed"
description = "..."
generic_parameters = [...]         # kind = "coefficients": optional explicit generic family
generic_equations = [...]

[verification]                     # what was checked (see below)
status = "verified"                # "verified" | "partial" | "not-verified" | "not-needed"
method = "..."
hc_version = "2.22.4"
verified_count = 40

[hcjl]                             # hcjl/ files: how the source parametrizes and solves the system
[start_data]                       # pointers to GPU-v2 start/target data files
[external]                         # kind = "pointer": where the data lives
```

### Equations

The operations are `+ - * / ^`, where the exponents are nonnegative integers. Numbers can be integers, decimals (also `1e-3`), quotients such as `29/16` and complex numbers such as `0.5-1.2im`. The function `sqrt` only appears in expressions of the parameters (`hcjl/sqrt_parameters`). Division appears in rational systems and Laurent systems, for instance in `hcjl/rigid_multiview`, `hcjl/small_rational` and in the likelihood, scattering and eigenvalue problems in `tier_a`–`tier_c`. Names are ASCII identifiers of Julia different from `im`.

To read a file use `TOML.parsefile`, then `Meta.parse` for each equation, and replace the symbols by your own variables. A short evaluator of 10 lines can be found in `validate.jl`.

### Parametrization

The field `kind` has one of the following values.

* `explicit`: The equations depend on the parameters in `parameters`.
* `coefficients`: There are no parameters, and the equations are one member of a family. The family is obtained by multiplying every monomial of the expanded equations by an independent parameter. If it is small, it is given by `generic_equations` and `generic_parameters`. The number of solutions of a generic member is `generic_nonsingular`.
* `pointer`: The data is too large or is maintained elsewhere. In this case, `[external]` contains the repository, the revision and the files.
* `fixed`: The system does not belong to a family, for example the overdetermined system `minors`.

The parameters are listed in the same order as in the source. For systems from HomotopyContinuation.jl this is the order of `System(...).parameters`. Vectors of values such as `start_parameters` use the same order.

### Verification

The counts were computed with HomotopyContinuation.jl 2.22.4 and Julia 1.13.3. Equations from the repository of HomotopyContinuation.jl were compared with the original functions at random complex points, and equations from PHCpack were compared with the files in its Demo folder. The relative difference is about 1e-16. For `stewgou40` it is 2e-10, because the coefficients in PHCpack are rounded. Then, the number of solutions was computed in one of the following ways.

* By `monodromy_solve`. This gives a lower bound. The computation was stopped after 10-20 loops without new solutions.
* By `solve` with a polyhedral or a total degree start system.
* For the problems from GPU-v2, by monodromy starting from one of the start solutions in GPU-v2. In addition, it was checked that all of these start solutions have a small residual.

The method for each system is stored in `[verification]`.

## Systems

Here, `#x` and `#p` are the numbers of unknowns and parameters, and `count` is the number of nonsingular solutions for generic parameters. If a system was taken from the repository of HomotopyContinuation.jl, the last column contains the file and the lines at commit `0cbf1e27`.

| tier | system | #x | #p | count | verified | tags | source | file |
|---|---|---|---|---|---|---|---|---|
| A | [`acetylene_stretch_bend_cp`](tier_a/acetylene_stretch_bend_cp.toml) | 7 | 3 | 1696 | yes | chemical_physics, molecular_spectroscopy, hamiltonian, symmetry | https://arxiv.org/abs/nlin/0408038 |  |
| A | [`algebraic_square_peg_d5`](tier_a/algebraic_square_peg_d5.toml) | 4 | 21 | 260 | yes | discrete_geometry, real_algebraic_geometry, symmetry, medium | https://arxiv.org/abs/1403.5979 |  |
| A | [`alt_nine_point_four_bar`](tier_a/alt_nine_point_four_bar.toml) | 24 | 16 | 8652 | yes (8652) | kinematics, mechanism-synthesis, parameter-homotopy | HomotopyContinuation.jl:test/test_systems.jl:954-979 (four_bar) | test/test_systems.jl:954-979 |
| A | [`angles_only_iod_elliptical`](tier_a/angles_only_iod_elliptical.toml) | 7 | 30 | 132 | yes | astrodynamics, orbit-determination, computer-vision, quadric-tangency | https://arxiv.org/abs/2304.02157 |  |
| A | [`bacillus_subtilis`](tier_a/bacillus_subtilis.toml) | 10 | 1 | 44 | yes (44) | chemistry, reaction-network, steady-states | HomotopyContinuation.jl:test/test_systems.jl:79-129 (bacillus) | test/test_systems.jl:79-129 |
| A | [`biquadratic_factorization_issue649`](tier_a/biquadratic_factorization_issue649.toml) | 10 | 10 | 6 | yes (6) | badly-scaled, parameter-homotopy, optimization, factorization | https://github.com/JuliaHomotopyContinuation/HomotopyContinuation.jl/issues/649 |  |
| A | [`bp_3x3_ising_grid`](tier_a/bp_3x3_ising_grid.toml) | 24 | 21 | 520 | yes | graphical-models, belief-propagation, ising, sparse | https://arxiv.org/abs/2209.05464 |  |
| A | [`camera_resectioning_ed_n7`](tier_a/camera_resectioning_ed_n7.toml) | 11 | 14 | 360 | yes | vision, camera-resectioning, rational, euclidean-distance-degree | https://arxiv.org/abs/2309.04028 |  |
| A | [`cegm_scattering_x37_rational`](tier_a/cegm_scattering_x37_rational.toml) | 6 | 28 | 1272 | yes | physics, scattering_amplitudes, grassmannian, ml_degree | https://arxiv.org/abs/2108.09494 |  |
| A | [`central_force_4body_eq`](tier_a/central_force_4body_eq.toml) | 6 | 12 | 576 | yes | celestial-mechanics, n-body, electrostatics, quartic | https://arxiv.org/abs/2106.11416 |  |
| A | [`chicago_trifocal`](tier_a/chicago_trifocal.toml) | 30 | 33 | 312 | yes (312) | vision, minimal-problem, trifocal | Homotopy-Continuation-Tracker-on-GPU:auto-data-gen-tools/p2c-problems/sys_trifocal_2op1p_30x30.m |  |
| A | [`compliant_4bar_taylor_poly`](tier_a/compliant_4bar_taylor_poly.toml) | 11 | 9 | 120 | yes | kinematics, robotics, compliant-mechanism, diverging-paths | arXiv:1109.4547 Section 4.2 pp. 15-16 |  |
| A | [`coupled_cluster_grassmannian_3_7`](tier_a/coupled_cluster_grassmannian_3_7.toml) | 13 | 455 | 2883 | yes | chemistry, quantum-chemistry, coupled-cluster, grassmannian | SagbiHomotopy.jl:examples/CCEquations/CCequations_solve.jl:6-35 |  |
| A | [`coverage_control_3veh_quartic`](tier_a/coverage_control_3veh_quartic.toml) | 3 | 3 | 44 | yes | robotics, optimization, coverage_control | https://arxiv.org/abs/1801.10285 |  |
| A | [`deep_linear_net_h2_d2`](tier_a/deep_linear_net_h2_d2.toml) | 10 | 13 | 641 | yes | machine_learning, neural_networks, sparse, symmetry | https://arxiv.org/abs/2301.12651 |  |
| A | [`discrete_gravity_4simplex`](tier_a/discrete_gravity_4simplex.toml) | 10 | 10 | 64 | yes | discrete-gravity, quantum-gravity, heron, quadratic | https://arxiv.org/abs/2402.17080 |  |
| A | [`elbow_manipulator_6dof_cluster`](tier_a/elbow_manipulator_6dof_cluster.toml) | 12 | 6 | 48 | yes | robotics, inverse-kinematics, 6dof, sparse | https://arxiv.org/abs/2211.05266 |  |
| A | [`euler_obstruction_sym3_det_r3`](tier_a/euler_obstruction_sym3_det_r3.toml) | 8 | 9 | 49 | yes | singularity_theory, maximum_likelihood, rational, determinantal | https://arxiv.org/abs/1804.10936 |  |
| A | [`fdoa_geolocation_3d`](tier_a/fdoa_geolocation_3d.toml) | 7 | 27 | 44 | yes | signal-processing, geolocation, fdoa, quadratic | https://arxiv.org/abs/1712.01916 |  |
| A | [`five_point_relative_pose`](tier_a/five_point_relative_pose.toml) | 6 | 20 | 40 | yes (40) | vision, minimal-problem, relative-pose | Homotopy-Continuation-Tracker-on-GPU:auto-data-gen-tools/p2c-problems/sys_5pt_rel_pos_alg_form_quat.m |  |
| A | [`gamma_mixture_3comp_moments`](tier_a/gamma_mixture_3comp_moments.toml) | 8 | 8 | 1452 | yes | statistics, moments, mixture-model, symmetry | arXiv:2312.10433 Section 5.1-5.2 Table 1 pp. 18-20 |  |
| A | [`gnep_2player_nonconvex_kkt`](tier_a/gnep_2player_nonconvex_kkt.toml) | 10 | 0 | 499 | yes | game-theory, nash-equilibrium, gnep, kkt | arXiv:2208.03931 Section 5 Example 5.2 pp. 17-18 |  |
| A | [`grassmann_chow_cubic_ed`](tier_a/grassmann_chow_cubic_ed.toml) | 3 | 10 | 97 | yes | metric-algebraic-geometry, euclidean-distance, grassmannian, rational | https://arxiv.org/abs/2601.22843 |  |
| A | [`grassmannian_gr25_schubert8_ml`](tier_a/grassmannian_gr25_schubert8_ml.toml) | 6 | 7 | 400 | yes | grassmannian, schubert, hyperplane_arrangement, ml_degree | https://arxiv.org/abs/2409.04288 |  |
| A | [`grassmannian_gr27_ml`](tier_a/grassmannian_gr27_ml.toml) | 10 | 21 | 1368 | yes | algebraic-statistics, grassmannian, maximum-likelihood, rational | https://arxiv.org/abs/2607.19593 |  |
| A | [`hi_c_3d_genome_6var`](tier_a/hi_c_3d_genome_6var.toml) | 6 | 24 | 80 | yes | biology, genomics, distance-geometry, mv-drop | arXiv:2301.11764 Section 4 Eq. (4.2) pp. 11-13 |  |
| A | [`higgs_2hdm_5singlets`](tier_a/higgs_2hdm_5singlets.toml) | 10 | 9 | 1458 | yes | particle-physics, higgs-potential, optimization, cubic | https://arxiv.org/abs/1203.0409 |  |
| A | [`levins_culver_routing_16v`](tier_a/levins_culver_routing_16v.toml) | 16 | 4 | 196 | yes | mathematical-ecology, routing-points, hyperplane-arrangement, sparse | https://arxiv.org/abs/2505.00128 |  |
| A | [`line_multiview_m5`](tier_a/line_multiview_m5.toml) | 9 | 15 | 3651 | yes | vision, multiview, line-triangulation, euclidean-distance-degree | https://arxiv.org/abs/2203.01694 |  |
| A | [`linear_cov_2d_diag_n15_ml`](tier_a/linear_cov_2d_diag_n15_ml.toml) | 2 | 15 | 27 | yes | algebraic_statistics, maximum_likelihood, rational, gaussian | https://arxiv.org/abs/1909.04553 |  |
| A | [`linear_pentapod_case3b_singdist`](tier_a/linear_pentapod_case3b_singdist.toml) | 11 | 12 | 98 | yes | robotics, kinematics, parallel-manipulator, kkt | arXiv:2312.09160 Section 3 Case 3b & Table 6 |  |
| A | [`linkage_11bar_cayley_menger`](tier_a/linkage_11bar_cayley_menger.toml) | 5 | 11 | 56 | yes | kinematics, rigidity, cayley-menger, distance-geometry | https://arxiv.org/abs/1010.6214 |  |
| A | [`log_voronoi_2binom_ml`](tier_a/log_voronoi_2binom_ml.toml) | 3 | 6 | 78 | yes | algebraic_statistics, mixture_model, log_voronoi, ml_degree | https://arxiv.org/abs/2006.09431 |  |
| A | [`lossless_powerflow_k4`](tier_a/lossless_powerflow_k4.toml) | 6 | 9 | 20 | yes (20) | power-flow, kuramoto, parameter-homotopy | https://doi.org/10.1109/TCS.1982.1085093 |  |
| A | [`lowrank_zeros_4x4_r2_diag3_ed`](tier_a/lowrank_zeros_4x4_r2_diag3_ed.toml) | 9 | 13 | 282 | yes | low_rank, euclidean_distance, determinantal, rational | https://arxiv.org/abs/2010.15636 |  |
| A | [`lsrk54_d_form_fixed_c4`](tier_a/lsrk54_d_form_fixed_c4.toml) | 7 | 1 | 60 | partial (60) | numerical-analysis, runge-kutta, high-precision, high-degree | arXiv:2506.08444 Appendix B Eqs. (B.1)-(B.7) pp. 32-33 |  |
| A | [`mapk_model26_original`](tier_a/mapk_model26_original.toml) | 11 | 3 | 6 | yes (6) | chemistry, reaction-network, steady-states, missed-solutions | arXiv:1902.04882 Section 2.2 Eq. (6) pp. 8-9 |  |
| A | [`mimo_interference_align_5u`](tier_a/mimo_interference_align_5u.toml) | 20 | 180 | 216 | yes | wireless-communications, mimo, interference-alignment, bilinear | https://arxiv.org/abs/1303.5678 |  |
| A | [`nash_game_3x3x3`](tier_a/nash_game_3x3x3.toml) | 6 | 54 | 10 | yes | game-theory, nash-equilibrium, multilinear, phcpack | https://arxiv.org/abs/math/0612462 |  |
| A | [`phylo_cfn_5leaf_binary_ml`](tier_a/phylo_cfn_5leaf_binary_ml.toml) | 23 | 16 | 5344 | yes | statistics, phylogenetics, maximum-likelihood, polyhedral-oom | Computing-algebraic-degrees-of-phylogenetic-varieties:Algebraic_Invariants_functions.jl:129-142 |  |
| A | [`phylo_jc69_quartet_ed_saturated`](tier_a/phylo_jc69_quartet_ed_saturated.toml) | 6 | 12 | 290 | yes | phylogenetics, euclidean_distance, computational_biology, rabinowitsch | https://arxiv.org/abs/1912.02138 |  |
| A | [`phylo_jc69_unresolved5_ed`](tier_a/phylo_jc69_unresolved5_ed.toml) | 6 | 30 | 3819 | yes | statistics, phylogenetics, euclidean-distance, toric | Computing-algebraic-degrees-of-phylogenetic-varieties:PhylogeneticData.jl:23 |  |
| A | [`plane_quartic_branch_recovery`](tier_a/plane_quartic_branch_recovery.toml) | 12 | 12 | 120 | yes | algebraic-geometry, enumerative-geometry, plane-curves, hurwitz | https://arxiv.org/abs/2205.11287 |  |
| A | [`plmp_31000_calibrated_3view`](tier_a/plmp_31000_calibrated_3view.toml) | 14 | 21 | 64 | yes | computer_vision, minimal_problem, rational, trifocal | https://arxiv.org/abs/1903.10008 |  |
| A | [`poly_nn_attention_ed`](tier_a/poly_nn_attention_ed.toml) | 10 | 28 | 895 | yes | machine-learning, neural-networks, euclidean-distance-degree, parameter-homotopy | https://arxiv.org/abs/2602.06105 |  |
| A | [`polytope_quad_moments_80`](tier_a/polytope_quad_moments_80.toml) | 9 | 8 | 80 | yes | inverse-problems, moments, polytopes, dihedral-symmetry | https://arxiv.org/abs/1807.10258 |  |
| A | [`projective_plmp_4view_1044`](tier_a/projective_plmp_4view_1044.toml) | 24 | 36 | 25 | yes | computer_vision, minimal_problem, projective_sfm, sparse | https://arxiv.org/abs/2503.04351 |  |
| A | [`pwm_she_5level_k28`](tier_a/pwm_she_5level_k28.toml) | 7 | 7 | 35 | yes | power-electronics, pwm, selective-harmonic-elimination, symmetric-polynomials | https://arxiv.org/abs/2512.08201 |  |
| A | [`quantum_dsf_tomography_19v`](tier_a/quantum_dsf_tomography_19v.toml) | 19 | 19 | 2328 | yes | quantum-physics, hamiltonian-tomography, spin-chain, linear-tearing | https://arxiv.org/abs/2611.15859 |  |
| A | [`quantum_lindblad_2qubit_id`](tier_a/quantum_lindblad_2qubit_id.toml) | 7 | 7 | 48 | yes | quantum_physics, system_identification, symmetry | https://arxiv.org/abs/1503.06918 |  |
| A | [`quantum_nash_2qubit`](tier_a/quantum_nash_2qubit.toml) | 6 | 30 | 20 | yes | quantum-information, quantum-games, nash-equilibrium, quadratic | https://arxiv.org/abs/2405.21011 |  |
| A | [`rank2_mixture_3x7_rational_ml`](tier_a/rank2_mixture_3x7_rational_ml.toml) | 9 | 21 | 250 | yes | algebraic_statistics, maximum_likelihood, rational, mixture_model | https://arxiv.org/abs/1505.06536 |  |
| A | [`rigid_graph_l880_r2`](tier_a/rigid_graph_l880_r2.toml) | 24 | 17 | 880 | yes | kinematics, rigidity, laman-graph, quadratic | https://arxiv.org/abs/1811.12800 |  |
| A | [`saddle_zerosum_5x5_kkt`](tier_a/saddle_zerosum_5x5_kkt.toml) | 12 | 55 | 961 | yes | game-theory, saddle-point, nonconvex-optimization, kkt | https://arxiv.org/abs/1809.01218 |  |
| A | [`santalo_permutahedron_3d_ml`](tier_a/santalo_permutahedron_3d_ml.toml) | 14 | 15 | 569 | yes | convex_geometry, wachspress, ml_degree, rational | https://arxiv.org/abs/2402.18955 |  |
| A | [`six_revolute_ik`](tier_a/six_revolute_ik.toml) | 12 | 15 | 16 | yes (16) | kinematics, robotics, inverse-kinematics | HomotopyContinuation.jl:test/test_systems.jl:695-728 (six_revolute) | test/test_systems.jl:695-728 |
| A | [`snappability_3leg_6bar`](tier_a/snappability_3leg_6bar.toml) | 6 | 12 | 221 | yes | robotics, kinematics, elastic-energy, snappability | https://arxiv.org/abs/2003.09904 |  |
| A | [`squared_grassmannian_sgr36_ml`](tier_a/squared_grassmannian_sgr36_ml.toml) | 9 | 20 | 552 | yes | algebraic_statistics, dpp, grassmannian, ml_degree | https://arxiv.org/abs/2401.03684 |  |
| A | [`steiner_conics`](tier_a/steiner_conics.toml) | 15 | 30 | 3264 | yes (3264) | enumerative-geometry, parameter-homotopy, large-count | HomotopyContinuation.jl:test/test_systems.jl:873-900 (steiner) | test/test_systems.jl:873-900 |
| A | [`stewart_gough_fk`](tier_a/stewart_gough_fk.toml) | 9 | 29 | 40 | yes (40) | kinematics, robotics, forward-kinematics | PHCpack:src/Demo/stewgou40 |  |
| A | [`tdoa_2d_6r3s_dual`](tier_a/tdoa_2d_6r3s_dual.toml) | 8 | 18 | 180 | yes | sensor_networks, tdoa, rational, minimal_problem | https://arxiv.org/abs/2108.00667 |  |
| A | [`tensor_comp_4x3x2_rank2`](tier_a/tensor_comp_4x3x2_rank2.toml) | 14 | 14 | 6 | yes | signal-processing, tensor-completion, compressed-sensing, sparse | https://arxiv.org/abs/2108.13208 |  |
| A | [`tensor_kron_heig_4x4x4x4`](tier_a/tensor_kron_heig_4x4x4x4.toml) | 5 | 10 | 108 | yes | tensors, eigenvalues, multilinear_algebra, small | https://arxiv.org/abs/2508.19902 |  |
| A | [`three_rpr_extrinsic_singdist`](tier_a/three_rpr_extrinsic_singdist.toml) | 11 | 6 | 88 | yes | robotics, kinematics, singularity-distance, ill-conditioned | arXiv:2304.14199 Section 3.1 Eq. (27) & Section 6 Eqs. (67)-(68) |  |
| A | [`toric_hypersimplex_delta62_ed`](tier_a/toric_hypersimplex_delta62_ed.toml) | 6 | 15 | 693 | yes | euclidean_distance, toric, optimization, symmetry | https://arxiv.org/abs/1603.06544 |  |
| A | [`triangulation_3view`](tier_a/triangulation_3view.toml) | 8 | 24 | 31 | yes (31) | vision, triangulation, critical-points | Homotopy-Continuation-Tracker-on-GPU:auto-data-gen-tools/p2c-problems/sys_3view_triangulation.m |  |
| A | [`triangulation_4view`](tier_a/triangulation_4view.toml) | 11 | 35 | 142 | yes (142) | vision, triangulation, critical-points | Homotopy-Continuation-Tracker-on-GPU:auto-data-gen-tools/p2c-problems/sys_4view_triangulation.m |  |
| A | [`twisted_cubics_common_secants`](tier_a/twisted_cubics_common_secants.toml) | 4 | 16 | 40 | yes | enumerative-geometry, real-solutions, pos-dim-components, symmetry | arXiv:2603.25003 Section 2 Eq. (6) & Example 2.4 pp. 5-8 |  |
| A | [`unlabeled_sensing_q7`](tier_a/unlabeled_sensing_q7.toml) | 7 | 7 | 5040 | yes | signal-processing, unlabeled-sensing, dense, power-sums | https://arxiv.org/abs/2405.16407 |  |
| A | [`wb5_lossy_ac_opf_5bus`](tier_a/wb5_lossy_ac_opf_5bus.toml) | 8 | 9 | 48 | yes | power-flow, ac-opf, lossy, engineering | arXiv:1608.00598 Fig. 1 & Eqs. (2), (6) pp. 2-3, 7 |  |
| A | [`wnt_shuttle_19v_crn`](tier_a/wnt_shuttle_19v_crn.toml) | 19 | 36 | 9 | yes | systems-biology, chemical-reaction-network, wnt, sparse | https://arxiv.org/abs/1502.03188 |  |
| B | [`ac_loadflow_pq_ring12_22v`](tier_b/ac_loadflow_pq_ring12_22v.toml) | 22 | 68 | 12288 | yes | power_systems, load_flow, bilinear, high_root_count | https://arxiv.org/abs/1512.04987 |  |
| B | [`algpath_clustered_roots`](tier_b/algpath_clustered_roots.toml) | 1 | 1 | nc*cs (instances: 25, 15, 50, 100, 100) | n/a | path-jumping, clustered-roots, stress | algpath-bench:gen.sage (class ClusteredHomotopy) |  |
| B | [`algpath_waring_rank5_n15`](tier_b/algpath_waring_rank5_n15.toml) | 15 | 15 | 15^15 | yes | slp, unexpanded-circuit, waring-rank, newton-homotopy | arXiv:2401.17973 Table 1 (structured N 15 15) |  |
| B | [`belgian_chocolate_deg10`](tier_b/belgian_chocolate_deg10.toml) | 6 | 0 | 32 | yes | control-theory, hurwitz-stability, global-optimization, phcpack | arXiv:1708.08114 Section 5 pp. 9-10 (config [3,1],[2],[1]) |  |
| B | [`brownian_star_tree_t10_ml`](tier_b/brownian_star_tree_t10_ml.toml) | 12 | 55 | 4050 | yes | phylogenetics, algebraic-statistics, gaussian-models, maximum-likelihood | https://arxiv.org/abs/2402.10322 |  |
| B | [`cayley_cubic_linear_orbit_16v`](tier_b/cayley_cubic_linear_orbit_16v.toml) | 16 | 45 | 7320 | yes | enumerative_geometry, linear_orbit, cubic_surface, symmetry | https://arxiv.org/abs/1909.06620 |  |
| B | [`ccd_4e8o_quantum_chem`](tier_b/ccd_4e8o_quantum_chem.toml) | 37 | 179 | 73 | yes | quantum-chemistry, coupled-cluster, high-dimensional, quadratic | https://arxiv.org/abs/2405.12238 |  |
| B | [`chebyshev_cosine_laurent_d129`](tier_b/chebyshev_cosine_laurent_d129.toml) | 2 | 14 | 258 | yes | chebyshev, trigonometric, laurent, symmetric | arXiv:2401.12140 Section 6.3 Example 6.5 pp. 23-24 |  |
| B | [`chy_scattering_m010_rational_7v`](tier_b/chy_scattering_m010_rational_7v.toml) | 7 | 35 | 5040 | yes | physics, scattering_amplitudes, rational, high_root_count | https://arxiv.org/abs/2406.17331 |  |
| B | [`cluster_scattering_f4`](tier_b/cluster_scattering_f4.toml) | 4 | 28 | 2411 | yes | physics, scattering-equations, cluster-algebra, rational | https://arxiv.org/abs/2109.13900 |  |
| B | [`coinciding_paths_no_branch_point`](tier_b/coinciding_paths_no_branch_point.toml) | 1 | 3 | 2 | n/a | path-jumping, stress, univariate | https://arxiv.org/abs/1909.04984 |  |
| B | [`coupled_duffing_n6_12v`](tier_b/coupled_duffing_n6_12v.toml) | 12 | 108 | 15625 | yes | nonlinear_dynamics, oscillators, bkk_deficit, bezout_deficit | https://arxiv.org/abs/2208.08179 |  |
| B | [`cp5_hildebrand_boundary`](tier_b/cp5_hildebrand_boundary.toml) | 16 | 30 | 320 | yes | conic-optimization, completely-positive, symmetry, quintic | https://arxiv.org/abs/2108.11928 |  |
| B | [`cyclic7`](tier_b/cyclic7.toml) | 7 | 0 | 924 | yes (924) | stress, coefficient-parameter, symmetric | HomotopyContinuation.jl:test/test_systems.jl:72-77 (cyclic) | test/test_systems.jl:72-77 |
| B | [`deep_linear_net_h1_d3`](tier_b/deep_linear_net_h1_d3.toml) | 12 | 27 | 2537 | yes | machine-learning, deep-linear-networks, optimization, symmetry | https://arxiv.org/abs/1810.07716 |  |
| B | [`delpezzo_y37_likelihood`](tier_b/delpezzo_y37_likelihood.toml) | 6 | 35 | 3600 | yes | algebraic-geometry, del-pezzo, scattering-equations, rational | https://arxiv.org/abs/2306.13604 |  |
| B | [`dense_univariate_1000`](tier_b/dense_univariate_1000.toml) | 1 | 1001 | 1000 | n/a | stress, scaling, univariate | algpath-bench:data/linear/dense-1000/all/ |  |
| B | [`dense_univariate_500`](tier_b/dense_univariate_500.toml) | 1 | 501 | 500 | n/a | stress, scaling, univariate | algpath-bench:data/linear/dense-500/all/ |  |
| B | [`duffing_optimal_control_18var`](tier_b/duffing_optimal_control_18var.toml) | 18 | 2 | 15 | yes | optimal-control, kkt, complementarity, bertini | arXiv:1804.04183 Appendix A Input 3 p. 23 |  |
| B | [`eco8`](tier_b/eco8.toml) | 8 | 0 | 64 | yes (64) | stress, coefficient-parameter, diverging-paths | PHCpack:src/Demo/eco8 |  |
| B | [`eigenvector_variety_14x14_d7_20v`](tier_b/eigenvector_variety_14x14_d7_20v.toml) | 20 | 84 | 3432 | yes | linear_algebra, eigenvector_variety, bilinear, high_dim | https://arxiv.org/abs/2606.20432 |  |
| B | [`fano_2planes_p10_4quadrics_24v`](tier_b/fano_2planes_p10_4quadrics_24v.toml) | 24 | 264 | 32768 | yes | enumerative_geometry, fano_scheme, galois_group, bezout_deficit | https://arxiv.org/abs/2209.07010 |  |
| B | [`geiringer_rigid_3d_j51`](tier_b/geiringer_rigid_3d_j51.toml) | 24 | 18 | 640 | yes | rigidity, graph-embedding, sparse-quadratic, geiringer | arXiv:2005.14485 Section 2.2 Eq. (1) & Table 3 pp. 6, 15 |  |
| B | [`globtim_chebyshev_grad_2d_d16`](tier_b/globtim_chebyshev_grad_2d_d16.toml) | 2 | 0 | 225 | yes | optimization, chebyshev, high-degree, badly-scaled | arXiv:2507.13071 Section 4.1 & Example 2 (d=16) |  |
| B | [`gnep_quasilinear_ex67`](tier_b/gnep_quasilinear_ex67.toml) | 18 | 10 | 17098 | yes | game-theory, gnep, nonconvex-optimization, kkt | https://arxiv.org/abs/2405.03926 |  |
| B | [`graf_townsend_ex31_groebner_chain`](tier_b/graf_townsend_ex31_groebner_chain.toml) | 6 | 1 | 64 | yes (64) | ill-conditioned, groebner-instability, root-cluster, symmetric | arXiv:2408.02805 Example 3.1 p. 7 |  |
| B | [`graf_townsend_ex53_perm_quad`](tier_b/graf_townsend_ex53_perm_quad.toml) | 6 | 1 | 64 | yes | ill-conditioned, eigensolver-instability, normal-form-failure, resultant-failure | arXiv:2408.02805 Example 5.3 pp. 11-12 |  |
| B | [`graphical_scattering_k10_minus_k3`](tier_b/graphical_scattering_k10_minus_k3.toml) | 7 | 32 | 3000 | yes | particle-physics, scattering-equations, chy, rational | https://arxiv.org/abs/2511.07316 |  |
| B | [`harmonic_balance_n1_m5`](tier_b/harmonic_balance_n1_m5.toml) | 10 | 80 | 3125 | yes | physics, nonlinear-dynamics, harmonic-balance, excess-paths | SagbiHomotopy.jl:examples/Oscillators/oscillators_solve.jl:4-46 |  |
| B | [`heptagon_adjoint_inverse`](tier_b/heptagon_adjoint_inverse.toml) | 14 | 14 | 12096 | yes | positive_geometry, polypols, adjoints, symmetry | https://arxiv.org/abs/2108.11747 |  |
| B | [`hetero_quad_stiefel_k3_n4`](tier_b/hetero_quad_stiefel_k3_n4.toml) | 18 | 30 | 960 | yes | optimization, stiefel-manifold, flag-variety, quadratic | https://arxiv.org/abs/2505.15969 |  |
| B | [`hyperbola_path_jumping`](tier_b/hyperbola_path_jumping.toml) | 1 | 2 | 2 | n/a | path-jumping, stress, univariate | https://arxiv.org/abs/1909.04984 |  |
| B | [`imbach_sec51_cluster_g`](tier_b/imbach_sec51_cluster_g.toml) | 2 | 1 | 300 | partial (300) | root-cluster, multiscale, high-precision, triangular | arXiv:1806.10164 Section 5.1 Eq. (5) p. 15 |  |
| B | [`katsura10`](tier_b/katsura10.toml) | 11 | 0 | 1024 | yes (1024) | stress, scaling, coefficient-parameter | PolynomialTestSystems.jl:src/systems.jl (katsura) |  |
| B | [`katsura12`](tier_b/katsura12.toml) | 13 | 0 | 4096 | yes (4096) | stress, scaling, coefficient-parameter | PolynomialTestSystems.jl:src/systems.jl (katsura) |  |
| B | [`kuramoto_weierstrass_rational_k9_8v`](tier_b/kuramoto_weierstrass_rational_k9_8v.toml) | 8 | 44 | 12870 | yes | kuramoto, rational, dynamical_systems, high_root_count | https://arxiv.org/abs/1603.05905 |  |
| B | [`lagrange_quadric_critical_points_n70`](tier_b/lagrange_quadric_critical_points_n70.toml) | 71 | 70 | 2 | yes | optimization, lagrange-multipliers, high-dimension, polyhedral-failure | arXiv:2302.04117 Section 5 Table 1 (d=2, n=70) |  |
| B | [`linear_cov_model_5x7_ml`](tier_b/linear_cov_model_5x7_ml.toml) | 32 | 15 | 1245 | yes | algebraic-statistics, gaussian-mle, linear-covariance, high-dimensional | https://arxiv.org/abs/1909.00566 |  |
| B | [`ma7_composite_likelihood`](tier_b/ma7_composite_likelihood.toml) | 8 | 14 | 2185 | yes | algebraic-statistics, time-series, arma, composite-likelihood | https://arxiv.org/abs/2607.04046 |  |
| B | [`marx_generator_eig_n7`](tier_b/marx_generator_eig_n7.toml) | 7 | 7 | 5040 | yes | electrical-engineering, control, inverse-eigenvalue, exact-bezout | https://arxiv.org/abs/1301.7741 |  |
| B | [`mimo_interference_align_4u_d2`](tier_b/mimo_interference_align_4u_d2.toml) | 48 | 300 | 3700 | yes | wireless-communications, mimo, interference-alignment, high-dimensional | https://arxiv.org/abs/1303.5678 |  |
| B | [`noon5`](tier_b/noon5.toml) | 5 | 0 | 233 | yes (233) | stress, coefficient-parameter, symmetric | PHCpack:src/Demo/noon5 |  |
| B | [`powerlaw_xy_n7_a075`](tier_b/powerlaw_xy_n7_a075.toml) | 12 | 3 | 924 | yes | statistical-mechanics, xy-model, quadratic, irrational-coefficients | https://arxiv.org/abs/1104.5497 |  |
| B | [`quad_2neuron_nn_ed_n6_29v`](tier_b/quad_2neuron_nn_ed_n6_29v.toml) | 29 | 21 | 8683 | yes | neural_networks, euclidean_distance, bilinear, bezout_deficit | https://arxiv.org/abs/2512.21016 |  |
| B | [`radial_camera_4view_13pt`](tier_b/radial_camera_4view_13pt.toml) | 22 | 52 | 3584 | yes | computer_vision, minimal_problem, radial_camera, bezout_deficit | https://arxiv.org/abs/2507.10407 |  |
| B | [`random_spectrahedron_nodes_n18_35v`](tier_b/random_spectrahedron_nodes_n18_35v.toml) | 35 | 513 | 969 | yes | spectrahedra, random_algebraic_geometry, high_dimension, bilinear | https://arxiv.org/abs/1711.08253 |  |
| B | [`rank2_matrix_ml_4x4`](tier_b/rank2_matrix_ml_4x4.toml) | 16 | 16 | 191 | yes | algebraic-statistics, maximum-likelihood, rank-constrained, mv-drop | https://arxiv.org/abs/1210.0198 |  |
| B | [`repv_rational_eig_n10_m4`](tier_b/repv_rational_eig_n10_m4.toml) | 10 | 18 | 2002 | yes | numerical-linear-algebra, rational-system, eigenvalue-problem, eigenvector-nonlinearity | https://arxiv.org/abs/2205.12367 |  |
| B | [`schubert_gr38_simple_13v`](tier_b/schubert_gr38_simple_13v.toml) | 13 | 104 | 6006 | yes | schubert, grassmannian, determinantal, galois_group | https://arxiv.org/abs/0710.4607 |  |
| B | [`schubert_gr39_hybrid_24v`](tier_b/schubert_gr39_hybrid_24v.toml) | 24 | 87 | 437 | yes | enumerative-geometry, schubert-calculus, grassmannian, bilinear | https://arxiv.org/abs/1406.0864 |  |
| B | [`schubert_osculating_32v`](tier_b/schubert_osculating_32v.toml) | 32 | 192 | 126 | yes | enumerative-geometry, schubert-calculus, high-dimensional, bilinear | https://arxiv.org/abs/1011.1091 |  |
| B | [`second_quant_spinor_cc_16v`](tier_b/second_quant_spinor_cc_16v.toml) | 16 | 392 | 2572 | yes | quantum_chemistry, coupled_cluster, spinor_variety, pfaffian | https://arxiv.org/abs/2505.17276 |  |
| B | [`sparse_2d_high_degree_mixed`](tier_b/sparse_2d_high_degree_mixed.toml) | 2 | 0 | 608 | yes | sparse, high-degree, toric, missed-roots | arXiv:1903.12002 Section 7.3-7.4 Table 3 (n=2, NZ=20, dmax=20) |  |
| B | [`structured_lowrank_dual_n5`](tier_b/structured_lowrank_dual_n5.toml) | 9 | 50 | 2205 | yes | optimization, low-rank-approximation, euclidean-distance, cubic | https://arxiv.org/abs/1311.2376 |  |
| B | [`tensor_decomp_2234_r6_48v`](tier_b/tensor_decomp_2234_r6_48v.toml) | 48 | 48 | 2880 | yes | tensor_decomposition, high_dimension, bezout_deficit, symmetry | https://arxiv.org/abs/1501.00090 |  |
| B | [`tensor_secant_mle_333`](tier_b/tensor_secant_mle_333.toml) | 8 | 10 | 3876 | yes | algebraic-statistics, tensors, maximum-likelihood, rational | https://arxiv.org/abs/2012.05041 |  |
| B | [`tensor_singular_tuples_222226_16v`](tier_b/tensor_singular_tuples_222226_16v.toml) | 16 | 192 | 3840 | yes | tensors, singular_tuples, bezout_deficit, high_root_count | https://arxiv.org/abs/2206.08606 |  |
| B | [`three_rpr_intrinsic_7var`](tier_b/three_rpr_intrinsic_7var.toml) | 7 | 12 | 858 | yes | robotics, kinematics, 3-rpr, singularity-distance | https://arxiv.org/abs/2307.14721 |  |
| B | [`u1_lattice_gribov_3x3`](tier_b/u1_lattice_gribov_3x3.toml) | 16 | 36 | 5220 | yes | lattice-gauge-theory, gribov-copies, xy-model, quadratic | https://arxiv.org/abs/1203.4847 |  |
| B | [`waring_sim_334_r7_35v`](tier_b/waring_sim_334_r7_35v.toml) | 35 | 35 | 5040 | yes | tensors, waring_decomposition, symmetry, bezout_deficit | https://arxiv.org/abs/1601.01869 |  |
| B | [`zero_solution_constant_path_issue647`](tier_b/zero_solution_constant_path_issue647.toml) | 1 | 1 | 2 | yes (2) | regression, single-path, zero-coordinate, user-report | https://github.com/JuliaHomotopyContinuation/HomotopyContinuation.jl/issues/647 |  |
| C | [`acsv_noncomb_extended_12var`](tier_c/acsv_noncomb_extended_12var.toml) | 12 | 0 | 3276 | yes | combinatorics, acsv, mv-drop, at-infinity | arXiv:2208.04490 Eqs. (3)-(8) & Table 4 Row 2 pp. 6, 14 |  |
| C | [`beltran_leykin_tropical_multiscale`](tier_c/beltran_leykin_tropical_multiscale.toml) | 3 | 3 | 12 | yes | multiscale, tropical, ill_conditioned, near_singular | https://arxiv.org/abs/1105.5992 |  |
| C | [`bethe_heisenberg_n6_m3`](tier_c/bethe_heisenberg_n6_m3.toml) | 3 | 4 | 486 | yes | physics, quantum-integrable, bethe-ansatz, singular | https://arxiv.org/abs/1308.4645 |  |
| C | [`bicritical_cycle_issue502`](tier_c/bicritical_cycle_issue502.toml) | 8 | 0 | 127 | yes (127) | dynamics, rational-maps, lost-solutions, singular-endpoint | https://github.com/JuliaHomotopyContinuation/HomotopyContinuation.jl/issues/502 |  |
| C | [`binomial_3x4_adj_minors_excess`](tier_c/binomial_3x4_adj_minors_excess.toml) | 12 | 6 | 36 | yes | binomial, determinantal, mixed_dim_excess, positive_dim_excess | https://arxiv.org/abs/1405.0320 |  |
| C | [`caprasse_mult4`](tier_c/caprasse_mult4.toml) | 4 | 4 | 56 | yes | endgame, singular-endpoint, deflation, high-multiplicity | arXiv:1408.2721 Section 4.2 p. 16 (Caprasse) |  |
| C | [`cayley_4nodal_cubic_27_lines`](tier_c/cayley_4nodal_cubic_27_lines.toml) | 4 | 1 | 27 | yes | singularity, corank_2, multiplicity_4, algebraic_geometry | https://arxiv.org/abs/1605.07806 |  |
| C | [`chemical_equilibrium_scale_failure`](tier_c/chemical_equilibrium_scale_failure.toml) | 3 | 0 | 8 | yes | badly-scaled, multiprecision, chemistry, bertini | arXiv:math/0605105 Section 5.3 p. 18 |  |
| C | [`cheng_dou_wen_ex10_illcond`](tier_c/cheng_dou_wen_ex10_illcond.toml) | 2 | 2 | 2 | yes (2) | endgame, singular-endpoint, ill-conditioned, badly-scaled | arXiv:1812.11534 Example 10 p. 21 |  |
| C | [`complex_quadric_excess_2d`](tier_c/complex_quadric_excess_2d.toml) | 3 | 9 | 74 | yes | positive-dimensional, excess-intersection, 2d-surface, real-variety | https://arxiv.org/abs/0806.3874 |  |
| C | [`copositivity_hidden_circle_ex41`](tier_c/copositivity_hidden_circle_ex41.toml) | 3 | 13 | 36 | yes | copositivity, positive-dimensional, hidden-circle, singular | https://arxiv.org/abs/2512.07373 |  |
| C | [`corank1_arclength_endgame_c8`](tier_c/corank1_arclength_endgame_c8.toml) | 5 | 5 | 128 | yes | endgame, corank-1, high-winding, singular-endpoint | arXiv:2607.06329 Section 6.1 Eq. (19) & Fig. 1(b) |  |
| C | [`cpd_4x4x2_illcond_boundary`](tier_c/cpd_4x4x2_illcond_boundary.toml) | 32 | 32 | 24 | yes | tensors, tensor-decomposition, ill-conditioned, large-norm | https://arxiv.org/abs/1903.05527 |  |
| C | [`crn_base_locus_degree_drop`](tier_c/crn_base_locus_degree_drop.toml) | 2 | 8 | 7 | yes (7) | chemistry, base-locus, missed-solutions, torus-origin-loss | arXiv:2506.06264 Example 3.8 & 4.3 pp. 8-11 |  |
| C | [`cubic_pencil_conic_tangent_tacnode`](tier_c/cubic_pencil_conic_tangent_tacnode.toml) | 3 | 1 | 12 | yes | singularity, split_winding, multiplicity_3, algebraic_geometry | https://arxiv.org/abs/2309.07357 |  |
| C | [`cyclic9_mult4_posdim`](tier_c/cyclic9_mult4_posdim.toml) | 9 | 0 | 11016 | yes | endgame, singular-endpoint, positive-dimensional, high-multiplicity | arXiv:2205.07380 Section 6 (Cyclic 9-roots) |  |
| C | [`cyclic_quartic_polar_n5`](tier_c/cyclic_quartic_polar_n5.toml) | 5 | 1 | 204 | yes | real-algebraic-geometry, polar-variety, positive-dimensional, singular | https://arxiv.org/abs/2002.04707 |  |
| C | [`cylinder_simplex_e3_lagrange_pinch`](tier_c/cylinder_simplex_e3_lagrange_pinch.toml) | 5 | 1 | 36 | yes | discrete_geometry, lagrange_multipliers, embedded_component, positive_dim_excess | https://arxiv.org/abs/math/0211344 |  |
| C | [`db_src_decoupling_w4_mult4`](tier_c/db_src_decoupling_w4_mult4.toml) | 3 | 7 | 8 | yes | power-electronics, decoupling-singularity, rational, near-singular | https://arxiv.org/abs/2607.10436 |  |
| C | [`decomposable_sparse_32_corank3_mult24`](tier_c/decomposable_sparse_32_corank3_mult24.toml) | 3 | 23 | 32 | yes | sparse, decomposable, singular, high_multiplicity | https://arxiv.org/abs/2312.12685 |  |
| C | [`degenerate_sdp_druwo_lagrangian`](tier_c/degenerate_sdp_druwo_lagrangian.toml) | 8 | 11 | 6 | yes | sdp, optimization, degenerate-sdp, singular-endpoint | arXiv:2405.13625 Section 6.1 Eq. (6.3) & Eq. (4.8) |  |
| C | [`double_root_issue614`](tier_c/double_root_issue614.toml) | 1 | 2 | 2 | partial (2) | endgame, singular-endpoint, multiplicity | https://github.com/JuliaHomotopyContinuation/HomotopyContinuation.jl/issues/614 |  |
| C | [`dpp_n4_likelihood_ml`](tier_c/dpp_n4_likelihood_ml.toml) | 10 | 16 | 3526 | yes | statistics, dpp, maximum-likelihood, rational | arXiv:2307.13486 Examples 4.2 & 4.4 pp. 8-10 |  |
| C | [`dz1_mult131`](tier_c/dz1_mult131.toml) | 4 | 4 | 256 | partial (256) | endgame, singular-endpoint, high-multiplicity, deflation | arXiv:1812.11534 p. 29 System 1 |  |
| C | [`dz2_mult16`](tier_c/dz2_mult16.toml) | 3 | 3 | 32 | yes | endgame, singular-endpoint, high-multiplicity, deflation | VDSS/fun.m:25-35 (DZ2) |  |
| C | [`ed_defect_rank2_3x3`](tier_c/ed_defect_rank2_3x3.toml) | 9 | 16 | 36 | yes | euclidean-distance, ed-defect, degree-drop, divergent-paths | https://arxiv.org/abs/2605.13726 |  |
| C | [`einstein_flag_so7_b3`](tier_c/einstein_flag_so7_b3.toml) | 9 | 19 | 5376 | yes | differential-geometry, einstein-metrics, laurent, rational | arXiv:2509.09830 Section 6 Tables 3 & 5, Remark 6.1 pp. 23-26 |  |
| C | [`elliptic_normal_quintic_secant_corank4`](tier_c/elliptic_normal_quintic_secant_corank4.toml) | 4 | 4 | 96 | yes | tensors, secant_variety, positive_dim_excess, non_reduced | https://arxiv.org/abs/1801.04852 |  |
| C | [`erk_reduced_hopf_10var`](tier_c/erk_reduced_hopf_10var.toml) | 10 | 13 | 3 | yes | chemical-reaction-network, biology, hopf-bifurcation, badly-scaled | https://arxiv.org/abs/1903.02617 |  |
| C | [`factor_analysis_31_ridge`](tier_c/factor_analysis_31_ridge.toml) | 7 | 6 | 96 | yes | algebraic-statistics, factor-analysis, positive-dimensional, 0d-to-1d-blowup | https://arxiv.org/abs/1702.04477 |  |
| C | [`fermat_cubic_p3_ml_datazeros`](tier_c/fermat_cubic_p3_ml_datazeros.toml) | 5 | 4 | 30 | yes | algebraic_statistics, ml_degree, rational, rational_pole | https://arxiv.org/abs/1310.4197 |  |
| C | [`feynman_banana_b6_massless_collapse`](tier_c/feynman_banana_b6_massless_collapse.toml) | 6 | 14 | 63 | yes | particle-physics, feynman-integrals, banana-diagram, rational | https://arxiv.org/abs/2311.16219 |  |
| C | [`feynman_dbox_massless_degen`](tier_c/feynman_dbox_massless_degen.toml) | 6 | 21 | 227 | yes | physics, feynman-integrals, rational, pole-locus | arXiv:2109.08036 Section 5.2 & Table 3 pp. 52-55 |  |
| C | [`feynman_parachute_embedded_bp`](tier_c/feynman_parachute_embedded_bp.toml) | 4 | 12 | 19 | yes | particle-physics, feynman-integrals, landau-singularity, embedded-component | https://arxiv.org/abs/2311.16219 |  |
| C | [`five_point_2view_depth`](tier_c/five_point_2view_depth.toml) | 9 | 20 | 96 | yes | vision, minimal-problem, relative-pose, high-multiplicity | learning_minimal:5p2v/model/anchors.txt:2 |  |
| C | [`five_point_illposed_double`](tier_c/five_point_illposed_double.toml) | 5 | 20 | 20 | yes | vision, relative-pose, double-root, singular | https://arxiv.org/abs/2310.02719 |  |
| C | [`formation_shape_control_n4_mult13`](tier_c/formation_shape_control_n4_mult13.toml) | 3 | 6 | 27 | yes | singularity, high_multiplicity, corank_2, control | https://arxiv.org/abs/1605.07806 |  |
| C | [`gale_fewnomial_scale1e10`](tier_c/gale_fewnomial_scale1e10.toml) | 2 | 1 | 95 | yes | fewnomials, gale-duality, extreme-scaling, ill-conditioned | https://arxiv.org/abs/1505.05241 |  |
| C | [`geometric_frustration_2d_bifurcation`](tier_c/geometric_frustration_2d_bifurcation.toml) | 2 | 2 | 9 | yes | physics, bifurcation, endgame, singular-endpoint | arXiv:2601.07927 Appendix E.3 Eq. (E.9) |  |
| C | [`gmm_k2_overfit_single_gaussian`](tier_c/gmm_k2_overfit_single_gaussian.toml) | 6 | 6 | 18 | yes | algebraic_statistics, mixture_model, mixed_dim_excess, non_reduced | https://arxiv.org/abs/1612.08807 |  |
| C | [`grassmannian_gr36_ex44`](tier_c/grassmannian_gr36_ex44.toml) | 9 | 180 | 42 | yes | algebraic-geometry, grassmannian, plucker, diverging-paths | arXiv:2506.06264 Example 4.4 p. 12 |  |
| C | [`griewank_osborne`](tier_c/griewank_osborne.toml) | 2 | 9 | 3 | yes (3) | endgame, singular-endpoint, multiplicity | PolynomialTestSystems.jl:src/systems.jl (griewank_osborne) |  |
| C | [`h2_model_reduction_bad_locus`](tier_c/h2_model_reduction_bad_locus.toml) | 8 | 12 | 49 | yes | control-theory, model-reduction, bad-locus, at-infinity | arXiv:2611.00258 Eq. (6), Prop. 4.4 & Ex. 5.2, 5.4 pp. 5, 16-19 |  |
| C | [`hankel_corank1_r4_ed_drop`](tier_c/hankel_corank1_r4_ed_drop.toml) | 10 | 18 | 121 | yes | optimization, hankel, euclidean-distance, ed-defect | https://arxiv.org/abs/1311.2376 |  |
| C | [`hidden_tropism_mult256_n10`](tier_c/hidden_tropism_mult256_n10.toml) | 10 | 1 | 256 | yes | singular, high-multiplicity, corank-8, multiplicity-256 | https://arxiv.org/abs/1606.05563 |  |
| C | [`high_curvature_nonreduced_ed_collapse`](tier_c/high_curvature_nonreduced_ed_collapse.toml) | 2 | 3 | 44 | yes | non_reduced, positive_dimensional, embedded_singularity, corank_2 | https://arxiv.org/abs/2010.07976 |  |
| C | [`hubbard_dimer_ipt_dmft_fold`](tier_c/hubbard_dimer_ipt_dmft_fold.toml) | 2 | 2 | 16 | yes | physics, condensed-matter, dmft, hubbard | arXiv:2505.21287 Eqs. (58)-(59) pp. 18-19 |  |
| C | [`hyperbolic_6_6`](tier_c/hyperbolic_6_6.toml) | 2 | 9 | 12 | partial (12) | endgame, singular-endpoint, multiplicity | HomotopyContinuation.jl:test/endgame_test.jl:7-22 | test/endgame_test.jl:7-22 |
| C | [`hypergraph_ppi_eigenpairs`](tier_c/hypergraph_ppi_eigenpairs.toml) | 6 | 1 | 405 | yes | combinatorics, hypergraph, tensor-eigenpairs, high-multiplicity | https://arxiv.org/abs/2106.00277 |  |
| C | [`hypersimplex_u27_ml_drop_rational`](tier_c/hypersimplex_u27_ml_drop_rational.toml) | 6 | 21 | 57 | yes | algebraic_statistics, matroids, ml_degree, rational | https://arxiv.org/abs/2312.10010 |  |
| C | [`infinite_endpoints_quadrics`](tier_c/infinite_endpoints_quadrics.toml) | 2 | 12 | 4 | yes (4) | endgame, infinite-endpoint, diverging-paths | HomotopyContinuation.jl:test/endgame_test.jl:54-60 | test/endgame_test.jl:54-60 |
| C | [`jacobian_3torsion_genus3_issue574`](tier_c/jacobian_3torsion_genus3_issue574.toml) | 10 | 0 | 732 | partial (732) | number-theory, torsion-points, near-singular, lost-solutions | https://github.com/JuliaHomotopyContinuation/HomotopyContinuation.jl/issues/574 |  |
| C | [`khovanskii_rolle_fewnomial_5v`](tier_c/khovanskii_rolle_fewnomial_5v.toml) | 5 | 20 | 102 | yes | fewnomials, laurent, rational-system, gale-duality | https://arxiv.org/abs/0908.4579 |  |
| C | [`knot_8_1_tropical_slice`](tier_c/knot_8_1_tropical_slice.toml) | 10 | 11 | 22 | yes | tropical-geometry, knot-theory, singular, infinity | https://arxiv.org/abs/1605.04203 |  |
| C | [`kss_n10_mult638`](tier_c/kss_n10_mult638.toml) | 10 | 10 | 1024 | yes | endgame, singular-endpoint, high-multiplicity, deflation | Table 1 (p. 27, KSS n=10, mult=638) |  |
| C | [`kuramoto_6cycle_curves`](tier_c/kuramoto_6cycle_curves.toml) | 5 | 11 | 60 | yes | kuramoto, laurent, rational, positive-dimensional | https://arxiv.org/abs/2304.08598 |  |
| C | [`lecerf_mult18`](tier_c/lecerf_mult18.toml) | 3 | 3 | 54 | yes (54) | endgame, singular-endpoint, high-multiplicity, deflation | arXiv:math/0602031 Section 6.2 Eq. (30) p. 16 |  |
| C | [`linear_pentapod_pedal_factorization`](tier_c/linear_pentapod_pedal_factorization.toml) | 7 | 7 | 26 | yes | robotics, at_infinity, multiplier_divergence, reducible_factorization | https://arxiv.org/abs/1910.04810 |  |
| C | [`lissajous_discriminant_c8`](tier_c/lissajous_discriminant_c8.toml) | 8 | 22 | 1960 | yes | kuramoto, lissajous, laurent, rational | https://arxiv.org/abs/2509.06844 |  |
| C | [`log_adisc_5cube_horn_collision`](tier_c/log_adisc_5cube_horn_collision.toml) | 5 | 38 | 120 | yes | logarithmic-discriminant, lefschetz-thimble, rational, singular | https://arxiv.org/abs/2610.29204 |  |
| C | [`lotka_volterra_exp_taylor_n4`](tier_c/lotka_volterra_exp_taylor_n4.toml) | 5 | 5 | 1024 | yes | systems-biology, lotka-volterra, near-singular, cluster-ladder | https://arxiv.org/abs/2401.16220 |  |
| C | [`mapk_model28_reduced`](tier_c/mapk_model28_reduced.toml) | 2 | 3 | 8 | yes (8) | chemistry, reaction-network, returns-zero-roots, large-coefficients | arXiv:1902.04882 Section 8.2 pp. 34-35 (also Zenodo 10.5281/zenodo.2533280) |  |
| C | [`martin_octic_pinch_mult31`](tier_c/martin_octic_pinch_mult31.toml) | 2 | 3 | 37 | yes | algebraic_curves, singular, high_multiplicity, high_corank | https://arxiv.org/abs/2502.05357 |  |
| C | [`molecular_config_mult8`](tier_c/molecular_config_mult8.toml) | 3 | 1 | 16 | yes | chemistry, high-multiplicity, singular, infinity | https://arxiv.org/abs/0809.5281 |  |
| C | [`monomial_excess_mult9_line`](tier_c/monomial_excess_mult9_line.toml) | 3 | 1 | 125 | yes | excess-intersection, positive-dimensional, non-reduced, multiplicity-9 | https://arxiv.org/abs/1212.2249 |  |
| C | [`motzkin_tensor_heig`](tier_c/motzkin_tensor_heig.toml) | 4 | 3 | 75 | yes | tensor-eigenvalue, endgame, singular-endpoint, high-multiplicity | arXiv:1501.04201 Section 5.2 Example 5.5 Table 6 |  |
| C | [`nested_excess_2d_1d`](tier_c/nested_excess_2d_1d.toml) | 3 | 3 | 8 | yes | positive-dimensional, nested-components, excess-intersection, singular | https://arxiv.org/abs/2304.08598 |  |
| C | [`nid_mixed_0d_1d_2d`](tier_c/nid_mixed_0d_1d_2d.toml) | 3 | 3 | 36 | yes | positive-dimensional, mixed-dimension, 0d-1d-2d, nid | https://arxiv.org/abs/2608.01966 |  |
| C | [`noonburg3_mult4_corank2`](tier_c/noonburg3_mult4_corank2.toml) | 3 | 1 | 21 | yes | neural-networks, bifurcation, singular, corank-2 | https://arxiv.org/abs/0809.5281 |  |
| C | [`odeco_2x3x3_eps1e6`](tier_c/odeco_2x3x3_eps1e6.toml) | 5 | 1 | 15 | yes | tensors, singular-vectors, odeco, ill-conditioned | https://arxiv.org/abs/1603.09004 |  |
| C | [`p1121_weighted_projective_3var`](tier_c/p1121_weighted_projective_3var.toml) | 3 | 3 | 4 | partial (4) | toric, weighted-projective, missed-solutions, near-infinity | arXiv:2012.04255 Section 5 Experiment 3 pp. 23-24 |  |
| C | [`perturbed_cyclic4_bifurcation`](tier_c/perturbed_cyclic4_bifurcation.toml) | 4 | 1 | 16 | yes (16) | endgame, nonisolated, embedded-ultrasingular, bifurcation | arXiv:2101.09180 Example 8.2 Eq. (8.2) p. 23 |  |
| C | [`phi4_lattice_3x3_bifurcation`](tier_c/phi4_lattice_3x3_bifurcation.toml) | 9 | 1 | 19683 | yes | physics, statistical-mechanics, energy-landscape, bifurcation | https://arxiv.org/abs/1202.3320 |  |
| C | [`plane_quartic_3torsion_C1`](tier_c/plane_quartic_3torsion_C1.toml) | 9 | 0 | n/a | partial | number-theory, algebraic-geometry, torsion-points, missed-roots | Genus3Conductors:schemes.m (threeTorsScheme on C1) |  |
| C | [`powerflow_4bus_maxreal_16`](tier_c/powerflow_4bus_maxreal_16.toml) | 6 | 9 | 20 | yes | power-flow, real-solutions, infinite-endpoints, bertini | arXiv:1603.05908 Section II-B Table I & Section III |  |
| C | [`prolongation_mult8_corank2`](tier_c/prolongation_mult8_corank2.toml) | 2 | 2 | 13 | yes | singular, corank-2, multiplicity-8, prolongation-failure | https://arxiv.org/abs/0806.3874 |  |
| C | [`puiseux_fractional_w18`](tier_c/puiseux_fractional_w18.toml) | 1 | 1 | 18 | yes | singular, extreme-winding, winding-18, multiplicity-18 | https://arxiv.org/abs/2404.17681 |  |
| C | [`quadric3fold_birational_per8`](tier_c/quadric3fold_birational_per8.toml) | 8 | 2 | 509 | yes | complex-dynamics, birational-maps, positive-dimensional, multiplicity | https://arxiv.org/abs/2208.14327 |  |
| C | [`quintic_spectrahedron_mult4_nodes`](tier_c/quintic_spectrahedron_mult4_nodes.toml) | 9 | 60 | 20 | yes | spectrahedra, real-algebraic-geometry, singular-endpoint, high-multiplicity | arXiv:2011.13860 Remark 2.9 p. 6 |  |
| C | [`rank1_kuramoto_n10_equidistant`](tier_c/rank1_kuramoto_n10_equidistant.toml) | 18 | 9 | 1022 | yes | kuramoto, coupled-oscillators, power-flow, at-infinity | arXiv:1705.06568 Eq. (4) & Table 1 (n=10) pp. 3, 16 |  |
| C | [`rank3_4x4_ml_rational_zeros`](tier_c/rank3_4x4_ml_rational_zeros.toml) | 17 | 16 | 191 | yes | algebraic_statistics, determinantal, ml_degree, rational | https://arxiv.org/abs/1310.4197 |  |
| C | [`rc_circuit_badly_scaled_issue414`](tier_c/rc_circuit_badly_scaled_issue414.toml) | 4 | 0 | 144 | partial (144) | badly-scaled, ill-conditioned, lost-solutions, circuit | https://github.com/JuliaHomotopyContinuation/HomotopyContinuation.jl/files/5441335/nonlinsys.txt |  |
| C | [`reducible_sextic_crit_9nodes_blowup`](tier_c/reducible_sextic_crit_9nodes_blowup.toml) | 3 | 6 | 24 | yes | algebraic_curves, lagrange_multipliers, partial_infinity, singular | https://arxiv.org/abs/1704.07536 |  |
| C | [`reflexive_cube_c4_ml_drop`](tier_c/reflexive_cube_c4_ml_drop.toml) | 5 | 85 | 384 | yes | algebraic-statistics, toric-ml, reflexive-polytope, extreme-degree-drop | https://arxiv.org/abs/2311.13572 |  |
| C | [`regular_tetrahedron_mult6`](tier_c/regular_tetrahedron_mult6.toml) | 3 | 6 | 12 | yes | geometry, high-multiplicity, ill-conditioned, singular | https://arxiv.org/abs/2204.08089 |  |
| C | [`resonance_r4_morse_rational_drop`](tier_c/resonance_r4_morse_rational_drop.toml) | 4 | 16 | 370 | yes | hyperplane_arrangement, morse_theory, rational, rational_pole | https://arxiv.org/abs/2412.20869 |  |
| C | [`routing_dingdong_circle`](tier_c/routing_dingdong_circle.toml) | 5 | 3 | 11 | yes | real-algebraic-geometry, routing-points, singular-surface, 0d-to-1d-blowup | https://arxiv.org/abs/2405.18578 |  |
| C | [`scattering_x37_soft_limit`](tier_c/scattering_x37_soft_limit.toml) | 6 | 29 | 1272 | yes | physics, scattering-equations, rational, pole-locus | arXiv:2107.10518 Sections 2, 5, 6 pp. 4, 18-21 |  |
| C | [`schubert_g37_secant_embedded_pinch`](tier_c/schubert_g37_secant_embedded_pinch.toml) | 4 | 16 | 12 | yes | schubert_calculus, positive_dimensional, embedded_singularity, corank_2 | https://arxiv.org/abs/1010.0665 |  |
| C | [`scranton_4pt_3view_depth`](tier_c/scranton_4pt_3view_depth.toml) | 12 | 24 | 1408 | yes | vision, minimal-problem, trifocal, positive-dimensional-component | learning_minimal:4p3v/model/anchors.txt:2 |  |
| C | [`segre_p2p2p2_degenerate_trisecant`](tier_c/segre_p2p2p2_degenerate_trisecant.toml) | 6 | 6 | 90 | yes | enumerative_geometry, segre_variety, mixed_dim_excess, positive_dim_excess | https://arxiv.org/abs/2409.01356 |  |
| C | [`segre_rank1_4x4_ed_defect`](tier_c/segre_rank1_4x4_ed_defect.toml) | 7 | 32 | 284 | yes | euclidean-distance, ed-defect, degree-drop, divergent-paths | https://arxiv.org/abs/1905.06758 |  |
| C | [`seidel_wolpert_apple_crit_mult13`](tier_c/seidel_wolpert_apple_crit_mult13.toml) | 2 | 2 | 38 | yes | algebraic_curves, singular, high_multiplicity, high_corank | https://arxiv.org/abs/2603.12985 |  |
| C | [`sic_povm_ghost_d4`](tier_c/sic_povm_ghost_d4.toml) | 8 | 0 | 1152 | yes | quantum-information, sic-povm, singular-endpoint, bihomogeneous | arXiv:2611.01524 Eq. (1) & Table I (d=4) |  |
| C | [`singular_qmep_n4_multieig`](tier_c/singular_qmep_n4_multieig.toml) | 26 | 1 | 144 | yes | eigenvalue, multiparameter-eigenvalue, infinite-endpoints, singular-pencil | arXiv:1806.10578 Section 10 Eq. (10.2) & Table 5 (n=4) |  |
| C | [`six_r_ik_near_infinity`](tier_c/six_r_ik_near_infinity.toml) | 8 | 32 | 64 | yes | robotics, 6r-ik, near-infinity, large-norm | https://arxiv.org/abs/2403.18749 |  |
| C | [`skew_symmetric_6x6_rank4_3d_excess`](tier_c/skew_symmetric_6x6_rank4_3d_excess.toml) | 12 | 1 | 105 | yes | positive_dimensional, excess_3d, corank_3, bilinear | https://arxiv.org/abs/1507.07069 |  |
| C | [`so4_cayley_dual_pole`](tier_c/so4_cayley_dual_pole.toml) | 6 | 6 | 40 | yes | rational, rational_pole, orthogonal_group, algebraic_geometry | https://arxiv.org/abs/1609.08722 |  |
| C | [`space_curve_winding3_line`](tier_c/space_curve_winding3_line.toml) | 3 | 1 | 4 | yes | positive-dimensional, 0d-to-1d-blowup, embedded-singularity, winding-3 | https://arxiv.org/abs/1606.05563 |  |
| C | [`spheroid_bottleneck_mixed_0d_1d_2d`](tier_c/spheroid_bottleneck_mixed_0d_1d_2d.toml) | 8 | 5 | 24 | yes | positive_dimensional, mixed_dimension, bottleneck, excess_2d | https://arxiv.org/abs/2209.01654 |  |
| C | [`spin1_xxx_bethe_n4_m4`](tier_c/spin1_xxx_bethe_n4_m4.toml) | 4 | 4 | 1242 | partial (1242) | physics, bethe-ansatz, singular-endpoint, repeated-roots | arXiv:1312.2982 Eq. (1.5) p. 2 |  |
| C | [`spiral_endgame_path_interchange`](tier_c/spiral_endgame_path_interchange.toml) | 1 | 1 | 5 | yes | singular, endgame, path-interchange, false-winding | https://arxiv.org/abs/2609.26370 |  |
| C | [`spring_2d_k5_minus_p3_u_e`](tier_c/spring_2d_k5_minus_p3_u_e.toml) | 14 | 14 | 1088 | partial (1088) | mechanics, spring-network, singular-endpoint, excess-paths | arXiv:2609.03143 Section 2.2, Fig. 6 & Table 4 |  |
| C | [`spring_3d_k4`](tier_c/spring_3d_k4.toml) | 12 | 12 | 880 | partial (880) | mechanics, spring-network, singular-endpoint, dimensional-singularization | arXiv:2609.03143 Section 2.2 & Fig. 7 |  |
| C | [`sqcd_chiral_ring_n8_nf6`](tier_c/sqcd_chiral_ring_n8_nf6.toml) | 7 | 8 | 320 | yes | theoretical-physics, sqcd, singular, high-multiplicity | https://arxiv.org/abs/0810.0816 |  |
| C | [`stereographic_lattice_landau_2x2_poles`](tier_c/stereographic_lattice_landau_2x2_poles.toml) | 6 | 8 | 32 | yes | rational, rational_pole, removable_pole_0_over_0, lattice_qcd | https://arxiv.org/abs/1406.6678 |  |
| C | [`stewart_gough_self_mobile`](tier_c/stewart_gough_self_mobile.toml) | 7 | 42 | 40 | yes | robotics, stewart-gough, positive-dimensional, singular | https://arxiv.org/abs/2403.18749 |  |
| C | [`stratified_quadric_ed_defect`](tier_c/stratified_quadric_ed_defect.toml) | 5 | 8 | 6 | yes | euclidean-distance, ed-defect, degree-drop, non-reduced | https://arxiv.org/abs/1905.06758 |  |
| C | [`string_vacua_mult30`](tier_c/string_vacua_mult30.toml) | 2 | 4 | 86 | yes | string-theory, high-multiplicity, singular, hc-failure | https://arxiv.org/abs/1108.1201 |  |
| C | [`sturm_viro_multiscale_1e24`](tier_c/sturm_viro_multiscale_1e24.toml) | 2 | 1 | 6 | yes | multiscale, tropical, viro_patchworking, ill_conditioned | https://arxiv.org/abs/1910.01957 |  |
| C | [`sym3x3_rank2_frobenius_ed_defect`](tier_c/sym3x3_rank2_frobenius_ed_defect.toml) | 7 | 12 | 13 | yes | euclidean_distance, determinantal, ed_defect, at_infinity | https://arxiv.org/abs/2607.13277 |  |
| C | [`sym3x3_rank2_ml_rational_embedded`](tier_c/sym3x3_rank2_ml_rational_embedded.toml) | 7 | 6 | 6 | yes | rational, positive_dimensional, embedded_singularity, corank_3 | https://arxiv.org/abs/1605.07806 |  |
| C | [`sym4x4_rank2_ml_rank1_excess`](tier_c/sym4x4_rank2_ml_rank1_excess.toml) | 10 | 10 | 37 | yes | algebraic_statistics, ml_degree, positive_dim_excess, non_reduced | https://arxiv.org/abs/2206.02869 |  |
| C | [`symmetric_ellipsoid_critcurv_umbilic`](tier_c/symmetric_ellipsoid_critcurv_umbilic.toml) | 6 | 3 | 12 | yes | positive_dimensional, excess_1d, multiplier_divergence, curvature | https://arxiv.org/abs/2104.01124 |  |
| C | [`tacnode_critical_curvature_mult26`](tier_c/tacnode_critical_curvature_mult26.toml) | 2 | 3 | 26 | yes | singularity, high_multiplicity, corank_2, deflation_depth_3 | https://arxiv.org/abs/1906.11337 |  |
| C | [`tangent_quadrics_333_fullreal`](tier_c/tangent_quadrics_333_fullreal.toml) | 11 | 42 | 104 | yes | enumerative-geometry, real-solutions, singular-endpoint, ill-conditioned | arXiv:2010.10879 Example 4.2 & Section 5 pp. 7-10 |  |
| C | [`tensegrity_4bar_catastrophe`](tier_c/tensegrity_4bar_catastrophe.toml) | 11 | 2 | 64 | yes | mechanics, tensegrity, catastrophe, fold-bifurcation | arXiv:2009.13408 Section 5 pp. 16-18 |  |
| C | [`tensor_train_p1_3_phys_hamiltonian`](tier_c/tensor_train_p1_3_phys_hamiltonian.toml) | 3 | 36 | 48 | yes | quantum-physics, tensor-train, rayleigh-ritz, rational | https://arxiv.org/abs/2512.06939 |  |
| C | [`three_body_lagrange_mult9`](tier_c/three_body_lagrange_mult9.toml) | 6 | 2 | 64 | yes | singularity, high_multiplicity, corank_2, deflation_depth_2 | https://arxiv.org/abs/1507.07069 |  |
| C | [`tmv_sparse_3var_2352`](tier_c/tmv_sparse_3var_2352.toml) | 3 | 3 | 2352 | yes | non_reduced, excess_2d, at_infinity, fractional_puiseux | https://arxiv.org/abs/1711.04543 |  |
| C | [`toric_4cycle_ml_drop`](tier_c/toric_4cycle_ml_drop.toml) | 9 | 16 | 64 | yes | algebraic-statistics, graphical-models, toric-ml, degree-drop | https://arxiv.org/abs/1703.02251 |  |
| C | [`toric_near_infinity_eps1e10`](tier_c/toric_near_infinity_eps1e10.toml) | 2 | 1 | 3 | yes | near-infinity, large-norm, ill-conditioned, hc-failure | https://arxiv.org/abs/2006.10654 |  |
| C | [`trapped_vortices_m2n1_rational_poles`](tier_c/trapped_vortices_m2n1_rational_poles.toml) | 6 | 4 | 36 | yes | fluid_dynamics, vortices, rational, rational_pole | https://arxiv.org/abs/1810.11529 |  |
| C | [`tritangent_circles_144`](tier_c/tritangent_circles_144.toml) | 9 | 15 | 184 | partial (184) | enumerative-geometry, ill-conditioned, false-singular, high-precision | arXiv:2609.01521v1 Appendix p. 9 |  |
| C | [`twisted_cubic_excess_bi`](tier_c/twisted_cubic_excess_bi.toml) | 3 | 1 | 23 | yes | excess-intersection, positive-dimensional, twisted-cubic, singular | https://arxiv.org/abs/1212.2249 |  |
| C | [`twisted_cubic_k3_primary_embedded_w6`](tier_c/twisted_cubic_k3_primary_embedded_w6.toml) | 4 | 4 | 54 | yes | primary_ideals, embedded_component, non_reduced, high_winding | https://arxiv.org/abs/2001.04700 |  |
| C | [`twisted_cubic_rr_isotropic_pole`](tier_c/twisted_cubic_rr_isotropic_pole.toml) | 1 | 10 | 10 | yes | quantum-physics, rayleigh-ritz, isotropic-discriminant, rational-poles | https://arxiv.org/abs/2512.06939 |  |
| C | [`two_layer_brusselator_turing_turing`](tier_c/two_layer_brusselator_turing_turing.toml) | 4 | 5 | 24 | yes | singularity, corank_2, multiplicity_4, bifurcation | https://arxiv.org/abs/2001.11730 |  |
| C | [`verschelde_cascade_3d2d1d0d`](tier_c/verschelde_cascade_3d2d1d0d.toml) | 4 | 4 | 24 | yes | positive_dimensional, mixed_dimension, excess_3d, excess_2d | https://arxiv.org/abs/1804.03807 |  |
| C | [`wronski_honeycomb_delta7_mu`](tier_c/wronski_honeycomb_delta7_mu.toml) | 3 | 0 | 1764 | yes | positive-dimensional, missed-solutions, tropical, real-solutions | arXiv:2411.10776 Eq. (18) & Figure 2 (delta=7, omega=mu) |  |
| C | [`zeng_empirical_singular_ex1`](tier_c/zeng_empirical_singular_ex1.toml) | 3 | 0 | 124 | yes | empirical-data, near-positive-dimensional, ill-conditioned, multiprecision | arXiv:2102.09496 Section 7 Example 1 p. 9 |  |
| HC | [`biochem_network1`](hcjl/biochem_network1.toml) | 3 | 10 | 3 | yes (3) | chemistry, reaction-network, steady-states | HomotopyContinuation.jl:benchmarks/bio-chemical-rection-networks.jl:19-44 | benchmarks/bio-chemical-rection-networks.jl:19-44 |
| HC | [`biochem_network2`](hcjl/biochem_network2.toml) | 3 | 8 | 6 | yes (6) | chemistry, reaction-network, steady-states | HomotopyContinuation.jl:benchmarks/bio-chemical-rection-networks.jl:46-104 | benchmarks/bio-chemical-rection-networks.jl:46-104 |
| HC | [`biochem_network4`](hcjl/biochem_network4.toml) | 1 | 3 | 3 | yes (3) | chemistry, reaction-network, univariate | HomotopyContinuation.jl:benchmarks/bio-chemical-rection-networks.jl:106-125 | benchmarks/bio-chemical-rection-networks.jl:106-125 |
| HC | [`cyclic5`](hcjl/cyclic5.toml) | 5 | 0 | 70 | yes (70) | coefficient-parameter, symmetric, polyhedral | HomotopyContinuation.jl:test/test_systems.jl:72-77 (cyclic(n), n = 5) | test/test_systems.jl:72-77 |
| HC | [`cyclooctane`](hcjl/cyclooctane.toml) | 17 | 36 | 1408 | partial | chemistry, molecular-conformation, witness-set | HomotopyContinuation.jl:test/test_systems.jl:57-70 (cyclo, 15 equations, no slice) | test/test_systems.jl:57-70; benchmarks/cyclooctane.jl:1-29 |
| HC | [`fano_quintic_lines`](hcjl/fano_quintic_lines.toml) | 6 | 125 | 2875 | yes (2875) | enumerative-geometry, parameter-homotopy, large-count | HomotopyContinuation.jl:test/test_systems.jl:730-870 (fano_quintic) | test/test_systems.jl:730-870 |
| HC | [`four_bar_tracker_case`](hcjl/four_bar_tracker_case.toml) | 24 | 16 | 8652 | yes (single path) | kinematics, single-path, path-jumping | HomotopyContinuation.jl:test/test_cases/four_bar.jl:1-97 | test/test_cases/four_bar.jl:1-97 |
| HC | [`minors_3x5`](hcjl/minors_3x5.toml) | 3 | 0 | 80 | yes (80) | overdetermined, fixed, excess-solutions | HomotopyContinuation.jl:test/test_systems.jl:131-692 (minors) | test/test_systems.jl:131-692 |
| HC | [`moments3_gaussian_mixture`](hcjl/moments3_gaussian_mixture.toml) | 9 | 9 | 1350 | yes (1350) | statistics, parameter-homotopy, symmetric | HomotopyContinuation.jl:test/test_systems.jl:903-952 (moments3) | test/test_systems.jl:903-952 |
| HC | [`rigid_multiview`](hcjl/rigid_multiview.toml) | 7 | 29 | n/a | no | vision, triangulation, critical-points | HomotopyContinuation.jl:test/test_systems.jl:1-29 (RigidMultiView | test/test_systems.jl:1-29 |
| HC | [`small_rational`](hcjl/small_rational.toml) | 6 | 8 | n/a | n/a | rational, evaluation-only, not-square | HomotopyContinuation.jl:test/test_systems.jl:981-995 (small_rational) | test/test_systems.jl:981-995 |
| HC | [`sqrt_parameters`](hcjl/sqrt_parameters.toml) | 2 | 2 | 6 | yes (6) | non-polynomial-parameters, sqrt, small | HomotopyContinuation.jl:test/test_systems.jl:997-1001 (sqrt_parameters) | test/test_systems.jl:997-1001 |
| HC | [`steiner_higher_prec_case`](hcjl/steiner_higher_prec_case.toml) | 15 | 30 | 3264 | yes (single path) | enumerative-geometry, single-path, near-singular | HomotopyContinuation.jl:test/test_cases/steiner_higher_prec.jl:1-153 | test/test_cases/steiner_higher_prec.jl:1-153 |
| HC | [`tritangents`](hcjl/tritangents.toml) | 12 | 20 | 720 | yes (720) | enumerative-geometry, parameter-homotopy, symmetric | HomotopyContinuation.jl:test/test_systems.jl:31-53 (Tritangtens) | test/test_systems.jl:31-53 |

### Tier D: large systems

These systems have many unknowns (up to 100), many terms (up to 11440), many parameters (up to 4004) or a large number of solutions. The files are written by [`tier_d/generate.jl`](tier_d/generate.jl), which only needs the standard library.

```
julia benchmarks/systems/tier_d/generate.jl
```

The functions in this script have the size as an argument, so that other members of the families can be written in the same way (katsura-n, cyclic-n, eco-n, noon-n, dense systems with n variables and degree d, power flow on K_n, the boundary value problem with N nodes). The script also reproduces `tier_b/katsura12`, `tier_b/cyclic7`, `tier_b/eco8`, `tier_b/noon5` and `tier_a/lossless_powerflow_k4`. All equations are expanded. The largest file is `fano_septic_lines` with 250 KB.

In the table, `#terms` is the number of monomials in the unknowns, summed over all expanded equations. Parameters are counted as coefficients.

| system | #x | #p | #terms | max deg | count | verified | tags | source |
|---|---|---|---|---|---|---|---|---|
| [`katsura15`](tier_d/katsura15.toml) | 16 | 0 | 216 | 2 | 32768 | yes (32768) | sparse, coefficient-parameter | PolynomialTestSystems.jl:src/systems.jl (katsura) |
| [`katsura20`](tier_d/katsura20.toml) | 21 | 0 | 362 | 2 | 1048576 | no | sparse, coefficient-parameter | PolynomialTestSystems.jl:src/systems.jl (katsura) |
| [`cyclic10`](tier_d/cyclic10.toml) | 10 | 0 | 92 | 10 | 35940 (family) | yes (35940) | symmetric, polyhedral, high-degree | PHCpack:src/Demo/cyclic10 |
| [`eco15`](tier_d/eco15.toml) | 15 | 0 | 134 | 3 | 8192 | yes (8192) | diverging-paths, coefficient-parameter | PHCpack:src/Demo/eco8 (family) |
| [`noon9`](tier_d/noon9.toml) | 9 | 0 | 90 | 3 | 19665 | yes (19665) | symmetric, coefficient-parameter | PHCpack:src/Demo/noon5 (family) |
| [`bvp_quadratic_n100`](tier_d/bvp_quadratic_n100.toml) | 100 | 101 | 498 | 2 | 2^100 | partial (N = 8, 10) | boundary-value, tridiagonal, single-path | https://doi.org/10.1007/s00607-005-0132-4 |
| [`dense_n6_d4`](tier_d/dense_n6_d4.toml) | 6 | 1260 | 1260 | 4 | 4096 | n/a (Bezout) | dense, many-terms, many-parameters | Bezout's theorem |
| [`dense_n8_d4`](tier_d/dense_n8_d4.toml) | 8 | 3960 | 3960 | 4 | 65536 | n/a (Bezout) | dense, many-terms, many-parameters | Bezout's theorem |
| [`dense_n4_d10`](tier_d/dense_n4_d10.toml) | 4 | 4004 | 4004 | 10 | 10000 | n/a (Bezout) | dense, many-terms, high-degree | Bezout's theorem |
| [`lossless_powerflow_k10`](tier_d/lossless_powerflow_k10.toml) | 18 | 54 | 189 | 2 | 48620 | yes (48620) | power-flow, kuramoto, parameter-homotopy | https://doi.org/10.1109/TCS.1982.1085093 |
| [`fano_septic_lines`](tier_d/fano_septic_lines.toml) | 8 | 791 | 11440 | 7 | 698005 | no | enumerative-geometry, many-terms, many-parameters | https://oeis.org/A027363 |

Some remarks on these systems:

* `cyclic10`: The count is the mixed volume 35940 of the coefficient family. If all coefficients are equal to 1, there are 34940 isolated solutions (Dai-Kim-Kojima 2003).
* `katsura15`, `katsura20`: As for `katsura12`, the mixed volume for the torus is smaller than 2^n. For n = 15 it is 32730.
* `eco15`, `noon9`: The counts 2^(n-2) and 3^n - 2n are equal to the computed mixed volumes for every n = 8..16 and n = 5..9, respectively.
* `bvp_quadratic_n100`: This system is for tracking a few paths in a large sparse system, for example to the real solutions of the unforced problem at `example_parameters`. The number of solutions is 2^100. Since this number is too large for an integer in TOML, it is stored as `generic_nonsingular_formula`. The count can be proved by using the forcing parameters `f1..f100`; see the file.
* `lossless_powerflow_k10`: The mixed volume is 257536, which is more than five times the number 48620 of solutions. Hence, most of the paths in a polyhedral homotopy are not needed. The same holds for `tier_a/lossless_powerflow_k4` with 40 paths and 20 solutions. Here, one should use monodromy or a parameter homotopy.
* Dense systems: The parameters are all of the coefficients. The total degree start system is a member of the family; see the files.

The Chandrasekhar H-equation for n = 16 (`chandra4-6` in PHCpack, mixed volume 2^(n-1)) is not included, because its count could not be checked. By polyhedral homotopy we found 124 of 128 solutions for n = 8, 823 of 2048 for n = 12 and about 3000 of 32768 for n = 16. There are solutions with norm 1e5 and larger. Monodromy only found one solution.

### Notes on specific systems

* `hcjl/cyclooctane`, `hcjl/biochem_network4`: In these examples monodromy does not find all solutions, because the solution variety is reducible. For `cyclooctane` monodromy from one point finds 632 of 1408 solutions. For `biochem_network4` there is a separate component `x = 0`, and monodromy finds 2 of 3 solutions. A start system for all solutions must be used.
* `hyperbolic_6_6`: The endpoints at the target parameters are singular. The total degree homotopy reaches them, but all 12 paths of the parameter homotopy from a generic member failed in our computation with version 2.22.4.
* `double_root_issue614`: This is the example from issue #614. Close to the double root the result depends on the random choices. In the computation with version 2.22.4 a path failed in 2 of 10 runs.
* `bacillus_subtilis`: This system is badly scaled. In one computation with a polyhedral start system for a random complex `T` only 43 of 44 solutions were found.
* `tier_a/alt_nine_point_four_bar`, `hcjl/four_bar_tracker_case`: Both files contain the same system for Alt's problem with 24 equations in 24 variables. The first one is the full parameter homotopy with 8652 paths. Up to the symmetry of order 6 from cognates and relabeling there are 1442 solutions. The second one is a single difficult path from complex parameters `p` to physical parameters `q` together with its start solution (`test/test_cases/four_bar.jl`). The start solution is stored with 8 digits and its residual is 4.4e-7. It should be refined by Newton's method before the path is tracked.
* `hcjl/steiner_higher_prec_case`: This is a single path from complex parameters `p` to real parameters `q`. It passes close to a singularity, and the residuals must be evaluated in extended precision for 1-2 steps.
* Problems from GPU-v2 (5-point, Chicago, triangulation): The equations were copied from the MATLAB files. The repository also contains start parameters and start solutions; see `[start_data]`, where the paths are relative to `GPU-v2/problems/`. The counts 31 and 142 for triangulation are for the formulation in GPU-v2, which uses the epipolar constraints for consecutive pairs of views. The exact problem for 3 views has 47 critical points.
* `katsura12`: The mixed volume for the torus is 4020, but there are 4096 solutions in affine space, because 76 of them have a zero coordinate. These are missed by a polyhedral start system for the torus.
* `tier_b/algpath_clustered_roots`: This file only contains references to the instances in algpath-bench. For the dense univariate families of degree 500 and 1000 a generic member is stored explicitly.

For larger power flow problems, such as the IEEE test cases, we did not find a source with known counts. The systems `tier_a/lossless_powerflow_k4` and `tier_d/lossless_powerflow_k10` are for complete graphs and were written for this collection. The larger vision problems from GPU-v2 and MINUS are not included (e.g. `generalized_3views_6lines` with 600 solutions and `uncalibrated_trifocal_rel_pos_CH` with 5344 paths). They can be found in `auto-data-gen-tools/p2c-problems/` in the repository of GPU-v2.
