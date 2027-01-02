# HomotopyContinuation.jl documentation

The [manual](src/index.md) is a technical description of the package functionality. It is built with the following commands from the root of the repository. This requires Julia 1.13 or later.

```sh
julia --project=docs -e 'using Pkg; Pkg.instantiate()'
julia --project=docs docs/make.jl
```

Afterwards, the manual can be found in `docs/build/index.html`. It is not published.

Before the manual is built, `make.jl` checks that all functions that are exported by HomotopyContinuation and ModelKit have a docstring (except for `@polyvar`, which comes from DynamicPolynomials). All examples and doctests in the manual are run.
