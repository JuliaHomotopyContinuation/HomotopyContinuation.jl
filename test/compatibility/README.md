# Check the v2 public interface

Run these commands at the repository root with Julia 1.13 or later.
Use a clean checkout so the recorded revision identifies the tested code.

```sh
git fetch origin tag v2.24.1
bash test/compatibility/check.sh /tmp/hc-comparison
HC_TESTSET=compat_interface julia --project test/runtests.jl
julia --project=docs -e 'using Pkg; Pkg.instantiate()'
julia --project=docs docs/check_v2.jl
julia --project=docs docs/make.jl
```

The first check verifies the tag commit, extracts it into a temporary directory
and loads the two versions in separate processes. The CI job uploads the
inventories and logs as `v2-public-interface-comparison`.

| Evidence | What it checks |
|---|---|
| `v2.24.1.tsv` | All names reported by Julia for HomotopyContinuation, ModelKit and TrackerCode. The check compares this list with the actual release. It includes re-exports and the module names. |
| `comparison.tsv` | One row per release binding, with its kind, signature counts and display dispatch in both versions. An absent binding is marked explicitly. |
| `v2/methods.tsv`, `v3/methods.tsv` | Positional signatures and declared keyword names grouped by binding. This covers methods in the package modules and the defining module. The exact matches are textual. A changed signature can still accept the original calls. A forwarded keyword may have additional constraints. |
| `v2/tests.log`, `v3/tests.log` | The same assertions in both versions for symbolic operations, solving, tracking, geometry, monodromy, certification, file formats and displays. |
| [surface.jl](surface.jl) | All retained names are defined. A new omission or a stale exception fails the check. Concrete exported types and the listed additional result types have a package `show` method. The plain-text display must use a package method or the generic forwarder. The method check cannot establish visual quality. |
| [regressions.jl](regressions.jl) | Further v3 checks, including invalid starts, singular results, lazy iterator chaining, proof output and concurrent insertion. These run with the interface test group. |
| [Documentation checks](../../docs/README.md) | Location of each release heading and documentation entry, exported docstrings, examples, doctests and links. |

The module lists overlap. Of the 276 top-level release names, 260 are
available. V2 exported `nfinite` without defining it. V3 defines it.
ModelKit retains 50 of 52 names. The two missing names also appear in
the top-level list. TrackerCode exports only its own module name.
The [migration guide](../../docs/hc-migration.md) explains the 16 missing
names and changes to constructors, defaults and numerical methods.

These checks establish coverage of the listed names, display methods,
documentation entries and executable cases. They cannot establish
equivalence for every type, input, keyword, numerical path or display.

Two cases are v3 regression checks because the release itself fails on them.
In v2.24.1, `failed(path_results(R))` calls a missing vector method, and
`show_straight_line_program(io, C)` reads a missing interpreter field.
Use [regressions.jl](regressions.jl) for the corresponding v3 assertions.
