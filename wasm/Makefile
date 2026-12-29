# Run from wasm/. Use JULIA to select the Julia executable or juliaup channel.
JULIA ?= julia
JL = $(JULIA) --startup-file=no
RUN = $(JL) --compiled-modules=existing -O0
INIT = -e 'using Pkg; Pkg.instantiate(allow_autoprecomp=false)'
BROWSERS ?=

.PHONY: all wasm build setup test check test-julia test-node test-standalone test-native-profile test-native

all: wasm
build: wasm

setup:
	sh setup.sh

wasm: setup
	$(JL) --project=. $(INIT)
	$(RUN) --project=. src/systems.jl
	node build.mjs

# test rebuilds first. check runs the same tests against existing builds.
test: all
	$(MAKE) check

check: test-julia test-node test-standalone test-native

test-julia: setup
	$(JL) --project=. $(INIT)
	$(RUN) --project=. test/serial-solve.jl
	$(RUN) --project=. test/adaptive-endgame.jl
	$(RUN) --project=. test/wasm-core.jl

test-node:
	node test/gc-solver.mjs $(BROWSERS)
	node test/gc-batch.mjs $(BROWSERS)
	node test/gc-runtime.mjs $(BROWSERS)
	node test/gc-routes.mjs $(BROWSERS)
	node test/gc-precision.mjs $(BROWSERS)
	@if [ -n "$(BROWSERS)" ]; then node test/gc-page.mjs $(BROWSERS); fi

test-standalone:
	uv run test/gc-standalone.py

test-native-profile:
	$(JL) --project=.. $(INIT)
	$(RUN) --project=.. test/native-profile.jl

test-native: test-native-profile
	$(JL) --project=lapackfree $(INIT)
	$(RUN) --project=lapackfree test/no-lapack.jl
