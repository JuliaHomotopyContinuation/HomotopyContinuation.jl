# HomotopyContinuation.jl documentation

The [manual](src/index.md) describes the public interface. If you have scripts
for version 2, see the [migration guide](hc-migration.md).

## Build and check the manual

Run these commands from the repository root with Julia 1.13 or later.
If the release tag is missing, first run `git fetch origin tag v2.24.1`.

```sh
julia --project=docs -e 'using Pkg; Pkg.instantiate()'
julia --project=docs docs/check_v2.jl
julia --project=docs docs/make.jl
```

Open `docs/build/index.html` to read the manual. The build does not publish it.

- `check_v2.jl` verifies the release commit and checks each v2 manual page
  against the navigation. It also checks for the original headings on each
  page. The table gives the original `@docs` signature and
  tells you where its name appears in v3. A reference can cover several
  signatures. A migration note identifies a removed interface. This check
  compares names and locations. It does not test method dispatch or behavior.
- `make.jl` checks for missing docstrings on the exports of HomotopyContinuation
  and ModelKit. It skips the two module names and `@polyvar`, which comes from
  DynamicPolynomials. An example in the manual exercises `@polyvar`.
- The build runs the migration examples in order. Documenter checks the
  exported docstrings and internal references, runs the doctests and executes
  each `@example` block. The examples test the specific inputs shown.
