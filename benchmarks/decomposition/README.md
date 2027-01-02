# Benchmarks for the decomposition of varieties

This is a collection of polynomial systems whose solution sets have components of positive dimension. It can be used for testing numerical irreducible decomposition, the computation of witness sets, regeneration, and multiprojective witness sets. There are also examples with non-reduced and embedded components.

The systems for parameter homotopies with finitely many solutions are in [`benchmarks/systems/`](../systems/README.md). Here, a system can have fewer equations than variables ($m < n$), more equations than variables ($m > n$), or $m = n$ and components of different dimensions. Instead of the number of solutions, each file contains the dimensions, degrees and multiplicities of the components.

## Usage

To check all files run the following command. It checks the format, the equations, homogeneity, and that `[structure]` agrees with `[[components]]`. Only the standard library of Julia is needed.

```sh
julia benchmarks/decomposition/validate.jl
```

The decompositions can be compared with the output of `nid`. It is possible to choose a category, only reduced examples (`--reduced`), or only easy examples (`--tag=easy`).

```sh
julia --project=benchmarks/reference benchmarks/decomposition/verify_nid.jl
julia --project=benchmarks/reference benchmarks/decomposition/verify_nid.jl --reduced
julia --project=benchmarks/reference benchmarks/decomposition/verify_nid.jl --reduced --tag=easy
julia --project=benchmarks/reference benchmarks/decomposition/verify_nid.jl surfaces_curves
```

## Categories

The files are stored as `<category>/<name>.toml`. There are four categories.

| Directory | Focus |
|---|---|
| `surfaces_curves/` | Curves and surfaces: degrees of surfaces, reducible surfaces and hypersurfaces, intersection curves, configuration spaces of mechanisms, and data on the real topology. |
| `mixed_dim/` | Systems with components of several dimensions (e.g. `2, 1, 0` or `3, 2, 1, 0` or `9, 8, 7`). These examples test regeneration, $u$-regeneration, diagonal homotopies and membership tests, since superfluous points must be removed. |
| `high_dim_varieties/` | Varieties of dimension at least 3. This includes systems with many more equations than variables, determinantal and binomial varieties, line incidences, Hilbert schemes, quiver moduli and multiprojective varieties. |
| `nonreduced_embedded/` | Curves and surfaces of multiplicity larger than one, systems for which a non-reduced variety appears in an intermediate step of $u$-regeneration if the equations are not reordered, and embedded components (points or curves inside components of larger dimension). These examples test deflation, randomization and numerical primary decomposition. |

## File format

The equations are polynomials or rational functions in ASCII notation that can be parsed by Julia. The allowed operations are `+`, `-`, `*`, `/`, `^` with nonnegative integer exponents, and `sqrt`. The imaginary unit is `im`.

### General fields

| Field | Type | Required | Meaning |
|---|---|---|---|
| `name` | `String` | yes | The name of the file without `.toml`. |
| `category` | `String` | yes | The name of the directory (`surfaces_curves`, `mixed_dim`, `high_dim_varieties`, `nonreduced_embedded`). |
| `description` | `String` | yes | A short description of the variety and its decomposition. |
| `tags` | `Vector{String}` | yes | At least one tag (e.g. `["surface", "reducible", "complete-intersection"]`). |
| `ambient_space` | `String` | yes | One of `"affine"`, `"projective"`, `"multiprojective"`, `"torus"`. |
| `variables` | `Vector{String}` | yes | The names of the variables. They are identifiers of Julia different from `im`, and all of them appear in `equations`. |
| `variable_groups` | `Vector{Vector{String}}` | if `multiprojective` | The partition of `variables` that belongs to the factors of the product space. |
| `parameters` | `Vector{String}` | yes | The names of the parameters (`[]` if there are none). |
| `example_parameters` | `Vector{Number/String}` | if `parameters` non-empty | Values of the parameters for which the decomposition is given. |
| `exclude_zeros` | `Vector{String}` | no | Polynomials whose zeros are removed from $V(F)$ (e.g. the coordinates `["x1", "x2", "x3"]` for the torus). |
| `equations` | `Vector{String}` | yes | The equations $f_i(x; p) = 0$. |

### The table `[structure]`

This table contains the invariants of the decomposition. The script `validate.jl` checks that they agree with `[[components]]`.

| Field | Type | Required | Meaning |
|---|---|---|---|
| `n_vars` | `Int` | yes | The number of variables. |
| `n_eqs` | `Int` | yes | The number of equations. |
| `is_square` | `Bool` | yes | Whether `n_vars == n_eqs`. |
| `is_homogeneous` | `Bool` | yes | Whether every equation is homogeneous, or multihomogeneous with respect to `variable_groups`. This is checked numerically by `validate.jl`. |
| `is_complete_intersection` | `Bool` | yes | Whether every isolated component has codimension equal to `n_eqs`. |
| `is_equidimensional` | `Bool` | yes | Whether all components that are not embedded have the same dimension. |
| `is_reduced` | `Bool` | yes | Whether every isolated component has multiplicity one. |
| `has_embedded_components` | `Bool` | yes | Whether `[[components]]` contains an embedded component (`embedded = true`). |
| `max_dim` | `Int` | yes | The maximal dimension of an isolated component (the projective dimension if `ambient_space` is `"projective"` or `"multiprojective"`). |
| `min_dim` | `Int` | yes | The minimal dimension of an isolated component. |
| `degrees_by_dim` | `Dict{String, Int}` | yes | The sum of the degrees of the isolated components for every dimension, without multiplicities (`"d" => sum(degree * count)`). In multiprojective space this can be the degree in an affine patch or the degree of the Segre embedding; see `degree_convention`. |
| `components_by_dim` | `Dict{String, Int}` | yes | The number of isolated irreducible components for every dimension (`"d" => sum(count)`). |
| `scheme_degrees_by_dim` | `Dict{String, Int}` | no | The sum of the degrees with multiplicities (`sum(degree * multiplicity * count)`). This should be given if `is_reduced = false`. |
| `multidegrees_by_dim` | `Dict{String, Dict{String, Int}}` | no | The multidegrees for every dimension, indexed by the numbers of linear equations in each factor (e.g. `"2,0" = 1`). |
| `degree_convention` | `String` | no | The meaning of the degree for multiprojective varieties or the torus (e.g. `"affine"`, `"projective"`, `"segre"`, `"affine_patch"`). |

### The components `[[components]]`

There is one entry for all irreducible components with the same dimension, degree and multiplicity. Embedded components are listed if they are known.

| Field | Type | Required | Meaning |
|---|---|---|---|
| `dim` | `Int` | yes | The dimension (in `ambient_space`). |
| `degree` | `Int` | yes | The degree of each component, without multiplicity. |
| `count` | `Int` | yes | The number of components with this dimension, degree and multiplicity. |
| `multiplicity` | `Int` | yes | The multiplicity of the ideal at a generic point of the component. It is `1` if the component is reduced. |
| `reduced` | `Bool` | yes | For isolated components this is equal to `multiplicity == 1`. |
| `embedded` | `Bool` | yes | `true` for embedded components and `false` for isolated components. |
| `description` | `String` | yes | A description of the component (e.g. `"unit sphere x^2+y^2+z^2-1=0"`). |
| `multidegree` | `Dict{String, Int}` | no | The multidegree of the component for multiprojective varieties. |
| `embedded_in` | `String` | no | For embedded components, the components that contain it. |
| `deflation_order` | `Int` | no | The minimal number of deflation steps for this component, if known. |

### The table `[geometry]`

This table is optional. It contains further invariants from the source: `genus`, `real_connected_components`, `euler_characteristic`, `betti_numbers`, `singular_locus`, `real_dim`.

### The tables `[source]` and `[verification]`

The table `[source]` contains `citation`, `url`, `original_solver` and optionally `section`. The fields of `[verification]` are as follows.

* `status`: One of `"verified"`, `"partial"` and `"literature_only"`.
* `method`: How the decomposition was verified.
* `hcjl_nid_matches`: Whether `nid(F)` returned all reduced isolated components.
* `hcjl_nid_time_s` (optional): The time in seconds.
* `hcjl_nid_sorted` (optional): How the equations were ordered, e.g. `"default"` or `"randomized"`.
* `notes` (optional).
