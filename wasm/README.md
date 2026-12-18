# HomotopyContinuation in WebAssembly

The browser build solves square polynomial systems and samples affine
complete intersections. It prepares the interpreter from the input equations,
tracks paths, runs the numerical endgame and checks regular roots. A web page
can load the module without a server or a Julia installation.

The [API guide](PACKAGE.md) covers monodromy, total degree, reusable parameter
families, affine sections, deflation, witness sets and the direct Wasm interface.

## Build

Run the following commands in this directory. The tested toolchain uses Julia
1.13.3 and Node.js 24. The build also needs Make, curl, shasum, tar and zip.
The first build downloads the compiler and Julia dependencies.

```sh
make float64
make adaptive
```

Use `make all` for both builds. Set `JULIA` to select a Julia executable.
Open the generated `index.html` in a browser with WasmGC support.

| Build | Offline page | Library archive |
| --- | --- | --- |
| Float64 | `build/float64/index.html` | `build/homotopy-continuation-float64.zip` |
| [Adaptive](adaptive/README.md) | `build/adaptive/index.html` | `build/homotopy-continuation-adaptive.zip` |

The page embeds the module and adapter. For a separate application, use
`systems.wasm` with the optional `solver.mjs` adapter from one archive.
The build reports the size of each file before and after gzip compression.

## Test

After the build, run `make check`. It runs the Julia tests, the Node tests,
and the direct Wasmtime tests. The last tests use uv to install the version
of Wasmtime specified in the test file. Use `make test` to rebuild first.
For the browser tests, install the test dependencies and select the engines.

```sh
npm ci
npx playwright install chromium firefox webkit
make test-node BROWSERS="chromium firefox webkit"
```

The tests cover regular and singular endpoints, invalid inputs, parameter
batches, affine sections and instance reuse. The runtime tests include
five variables, 32 start points, powers above three, Jacobian minors,
witness sets and trace tests. The route tests check entry
into eight endgame stages in Float64 and thirteen in adaptive mode. They
do not establish coverage of every branch. The adaptive tests also compare
the precision components with high-precision reference values.

Run the standard Julia suite from the repository root in a fresh process.

```sh
julia --project=. -e 'using Pkg; Pkg.test()'
```

## Implementation

- `float64/` and `adaptive/` set the HomotopyContinuation build preference `wasm_profile`.
  Native Julia keeps its usual compiled evaluators, LAPACK, lazy allocation
  of higher precision workspaces and precompile workload. The separate
  `lapackfree/` project tests Julia factorizations with the native endgame.
- `setup.sh` pins the source revisions and archive hashes of
  [WasmCodegen](https://github.com/JuliaWASM/WasmCodegen.jl) and
  [WasmBuilder](https://github.com/gbaraldi/WasmBuilder.jl).
- `src/equations.jl` parses an expression tree and expands it into terms
  for coefficient homotopies. Literal constants use Float64. Complex
  coefficients use two Float64 values. The native Julia constant type
  remains unchanged.
- For new polynomial supports, `src/sparse.jl` builds only the evaluation
  instructions. ModelKit uses forward differentiation of those instructions
  for tracking and interval checks. The dense cubic ABI keeps the optimized
  ModelKit tapes that Julia builds on the host.
- Both paths use HomotopyContinuation's `InterpretedSystem`, `Tracker` and `Endgame`.
  WasmCodegen compiles the functions reachable from the exported entry
  points. The build fails on unsupported operations or host imports.
- `src/solve.jl` schedules a serial total-degree or monodromy solve.
  `src/prepared.jl` stores the start system and tracks batches of targets.
  These entry points use a subset of the native solver options.
- `src/deflation.jl` adds Jacobian minors and checks the numerical rank of
  the augmented system. `src/witness.jl` selects a complex slice, tracks two
  parallel translations and calls HomotopyContinuation's relative trace error calculation.
- `src/boxes.jl` uses ModelKit complex balls and a fixed-radius Krawczyk
  test. A certificate applies to the expanded Float64 polynomial. It
  does not certify the path or the multiplicity of a singular root.
- `src/interface.jl` defines the ABI. `build.mjs` uses the Julia field
  names to generate the adapter and the offline page. Each solver object
  owns one Wasm instance. Use a web worker for long batches.

The module has no Arb fallback, projective chart recovery, general
numerical irreducible decomposition or internal parallel scheduler. A result
can be partial. Check both `certified` and `reachedBound` before using a
result as a complete set of regular roots.
