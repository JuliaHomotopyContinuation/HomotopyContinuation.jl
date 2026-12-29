JULIA ?= julia
JL = $(JULIA) --startup-file=no --color=yes

.PHONY: test test-shard test-ext quality jet alloc strict-mode bench bench-abba ttfx docs wasm format

test:
	$(JL) --project=. -e 'using Pkg; Pkg.test()'

test-shard:
	HC_TESTSET=$(SHARD) $(JL) --project=. -e 'using Pkg; Pkg.test()'

test-ext:
	$(JL) -e 'using Pkg; Pkg.activate(; temp = true); Pkg.develop(path = pwd()); Pkg.add(["SemialgebraicSets", "DynamicPolynomials"]); include("test/semialgebraic_sets.jl")'

quality:
	$(JL) --project=test/quality -e 'using Pkg; Pkg.instantiate()'
	$(JL) --project=test/quality test/quality/runtests.jl

jet:
	$(JL) --project=test/quality/jet -e 'using Pkg; Pkg.instantiate()'
	$(JL) --project=test/quality/jet test/quality/jet/inference.jl
	$(JL) --project=test/quality/jet test/quality/jet/jet.jl

alloc:
	$(JL) --project=test/quality/allocations -e 'using Pkg; Pkg.instantiate()'
	$(JL) --project=test/quality/allocations test/quality/allocations/allocations.jl
	$(JL) --project=test/quality/allocations test/quality/allocations/budgets.jl

strict-mode:
	$(JL) --project=test/quality/strict_mode -e 'using Pkg; Pkg.instantiate()'
	$(JL) --project=test/quality/strict_mode test/quality/strict_mode/strict_mode.jl

bench:
	$(JL) --project=benchmark -e 'using Pkg, BenchmarkTools; Pkg.instantiate(); include("benchmark/benchmarks.jl"); show(stdout, MIME"text/plain"(), run(SUITE))'

bench-abba:
	$(JL) benchmark/abba_gate.jl --base main --head HEAD

ttfx:
	$(JL) --project=. benchmark/ttfx/ttfx_check.jl

docs:
	$(JL) --project=docs -e 'using Pkg; Pkg.instantiate()'
	$(JL) --project=docs docs/check_v2.jl
	$(JL) --project=docs docs/make.jl

wasm:
	$(MAKE) -C wasm test

format:
	runic --inplace src ext test benchmark
