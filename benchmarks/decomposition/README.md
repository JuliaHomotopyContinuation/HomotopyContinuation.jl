# Positive-Dimensional Decomposition Benchmark Suite

This directory holds a curated benchmark collection for **positive-dimensional Numerical Algebraic Geometry (NAG)**: numerical irreducible decomposition (NID), witness set construction, surface and space-curve degree computation, cascade / regeneration / $u$-regeneration, multiprojective witness collections and multidegrees, and numerical primary decomposition (non-reduced and embedded components).

It is intentionally separate from [`benchmarks/systems/`](../systems/README.md), which targets zero-dimensional square parameter-homotopy tracking (`generic_nonsingular` root counts). Here, systems may be **underdetermined** ($m < n$), **overdetermined** ($m > n$), or **square with mixed-dimensional components** ($m = n$), and the ground truth is a full **dimension / degree / multiplicity / component decomposition** rather than a single integer.

---

## Quick Start

Validate every TOML file (schema, syntax, homogeneity, and arithmetic consistency between `[structure]` and `[[components]]` — uses only the Julia standard library):

```sh
julia benchmarks/decomposition/validate.jl
```

Run live NID cross-verification against `HomotopyContinuation.jl` (`nid`) on all files, a specific category, only purely reduced benchmarks (`--reduced`), or easy starter benchmarks (`--tag=easy`):

```sh
julia --project=benchmarks/hc benchmarks/decomposition/verify_nid.jl
julia --project=benchmarks/hc benchmarks/decomposition/verify_nid.jl --reduced
julia --project=benchmarks/hc benchmarks/decomposition/verify_nid.jl --reduced --tag=easy
julia --project=benchmarks/hc benchmarks/decomposition/verify_nid.jl surfaces_curves
```

---

## Categories

Files live under `<category>/<name>.toml`, where `<category>` is one of four algorithmic suites:

| Directory | Focus |
|---|---|
| `surfaces_curves/` | Pure 1D space curves and 2D algebraic surfaces: surface degrees, reducible surfaces and hypersurfaces, surface-intersection curves, mechanism configuration surfaces, and real topology metadata. |
| `mixed_dim/` | Systems with **simultaneous components of multiple dimensions** (e.g., dims `2, 1, 0` or `3, 2, 1, 0` or `9, 8, 7`): stress-tests cascade, regeneration, $u$-regeneration, diagonal homotopy, membership filtering, and junk removal. |
| `high_dim_varieties/` | Higher-dimensional ($\dim \ge 3$), heavily overdetermined, determinantal, binomial, line-incidence, Hilbert-scheme, quiver-moduli, and multiprojective varieties with rich witness-set degrees and multidegrees. |
| `nonreduced_embedded/` | **Non-reduced positive-dimensional components** ($\text{multiplicity} > 1$ along a curve or surface), intermediate non-reduced traps (where unsorted $u$-regeneration fails), and **embedded components** (embedded 0D points or 1D curves inside higher-dimensional components): stress-tests deflation, randomization, and numerical primary decomposition. |

---

## File Schema

Every `<category>/<name>.toml` file uses plain ASCII Julia-parseable polynomial/rational expressions (`+`, `-`, `*`, `/`, `^` with nonnegative integer literals, `sqrt`, and `im`).

### Top-Level Fields

| Field | Type | Required | Meaning |
|---|---|---|---|
| `name` | `String` | yes | Must match filename stem (`<name>.toml`). |
| `category` | `String` | yes | Must match directory (`surfaces_curves`, `mixed_dim`, `high_dim_varieties`, `nonreduced_embedded`). |
| `description` | `String` | yes | Short mathematical description of the variety and decomposition. |
| `tags` | `Vector{String}` | yes | Non-empty search tags (e.g. `["surface", "reducible", "complete-intersection"]`). |
| `ambient_space` | `String` | yes | One of `"affine"`, `"projective"`, `"multiprojective"`, `"torus"`. |
| `variables` | `Vector{String}` | yes | Variable names (valid Julia identifiers, not `im`). All must appear in `equations`. |
| `variable_groups` | `Vector{Vector{String}}` | if `multiprojective` | Partition of `variables` into projective/affine factor groups. |
| `parameters` | `Vector{String}` | yes | Parameter names (`[]` for fixed varieties). |
| `example_parameters` | `Vector{Number/String}` | if `parameters` non-empty | Concrete parameter specialization realizing the recorded decomposition. |
| `exclude_zeros` | `Vector{String}` | no | Saturation polynomials/coordinates excluded from $V(F)$ (e.g., torus coordinates `["x1", "x2", "x3"]`). |
| `equations` | `Vector{String}` | yes | Defining polynomial (or rational) expressions $f_i(x; p) = 0$. |

### `[structure]` Table

Summary invariants of the decomposition (all strictly checked against `[[components]]` by `validate.jl`):

| Field | Type | Required | Meaning |
|---|---|---|---|
| `n_vars` | `Int` | yes | Number of variables (`length(variables)`). |
| `n_eqs` | `Int` | yes | Number of equations (`length(equations)`). |
| `is_square` | `Bool` | yes | `n_vars == n_eqs`. |
| `is_homogeneous` | `Bool` | yes | Whether every equation is homogeneous (or multihomogeneous w.r.t. `variable_groups`). Numerically verified by `validate.jl`. |
| `is_complete_intersection` | `Bool` | yes | Whether every isolated component has codimension equal to `n_eqs`. |
| `is_equidimensional` | `Bool` | yes | `max_dim == min_dim` across isolated (non-embedded) components. |
| `is_reduced` | `Bool` | yes | `true` iff every isolated component has `multiplicity == 1` and `reduced == true`. |
| `has_embedded_components` | `Bool` | yes | `true` iff `[[components]]` records at least one embedded associated prime (`embedded = true`). |
| `max_dim` | `Int` | yes | Maximum dimension among isolated components (projective dimension when `ambient_space` is `"projective"` or `"multiprojective"`). |
| `min_dim` | `Int` | yes | Minimum dimension among isolated components. |
| `degrees_by_dim` | `Dict{String, Int}` | yes | Total **geometric (reduced)** witness-set degree per dimension (`"d" => sum(degree * count)` over isolated components of dim `d`). For `multiprojective` systems without a single Segre/affine total degree, may record affine-patch degree or Segre degree (noted in `degree_convention`). |
| `components_by_dim` | `Dict{String, Int}` | yes | Number of irreducible isolated components per dimension (`"d" => sum(count)`). |
| `scheme_degrees_by_dim` | `Dict{String, Int}` | no | Multiplicity-weighted total degree per dimension (`sum(degree * multiplicity * count)`), recommended whenever `is_reduced = false`. |
| `multidegrees_by_dim` | `Dict{String, Dict{String, Int}}` | no | Optional multiprojective witness-collection multidegrees indexed by dim string and slice tuple (e.g. `"2,0" = 1`). |
| `degree_convention` | `String` | no | Clarifies degree meaning for multiprojective or torus systems (e.g. `"affine"`, `"projective"`, `"segre"`, `"affine_patch"`). |

### `[[components]]` Array of Tables

Explicit breakdown of irreducible (and, when known, embedded) components:

| Field | Type | Required | Meaning |
|---|---|---|---|
| `dim` | `Int` | yes | Component dimension (in `ambient_space`). |
| `degree` | `Int` | yes | Reduced geometric degree of each irreducible component in this group (`>= 1`). |
| `count` | `Int` | yes | Number of distinct irreducible components sharing this `(dim, degree, multiplicity)` signature (`>= 1`). |
| `multiplicity` | `Int` | yes | Generic ideal-theoretic multiplicity (`1` if reduced, `> 1` if non-reduced). |
| `reduced` | `Bool` | yes | Must equal `multiplicity == 1` for isolated components. |
| `embedded` | `Bool` | yes | `false` for minimal/isolated components, `true` for embedded associated primes. |
| `description` | `String` | yes | Human-readable geometric/algebraic description (e.g. `"unit sphere x^2+y^2+z^2-1=0"`). |
| `multidegree` | `Dict{String, Int}` | no | Optional per-component multidegree table for `multiprojective` varieties. |
| `embedded_in` | `String` | no | For `embedded = true`, which higher-dimensional component(s) contain it. |
| `deflation_order` | `Int` | no | Known minimal deflation depth needed to regularize or expose this component. |

### Optional `[geometry]` Table

Additional topological / real-algebraic invariants when established in the source paper:

- `genus`, `real_connected_components`, `euler_characteristic`, `betti_numbers`, `singular_locus`, `real_dim`.

### `[source]` & `[verification]` Tables

- `[source]`: `citation` (required), `url` (required), `original_solver` (required), optional `section`.
- `[verification]`: `status` (`"verified"`, `"partial"`, `"literature_only"`), `method`, `hcjl_nid_matches` (`Bool`, whether `HomotopyContinuation.jl` `nid(F)` recovers all reduced isolated components cleanly), optional `hcjl_nid_time_s`, `hcjl_nid_sorted` (e.g., `"default"` or `"randomized"`), and `notes`.
