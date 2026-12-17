# Run from wasm/. Use JULIA to select the Julia executable or juliaup channel.
JULIA ?= julia
JL = $(JULIA) --startup-file=no
RUN = $(JL) --compiled-modules=existing -O0
INIT = -e 'using Pkg; Pkg.instantiate(allow_autoprecomp=false)'
BROWSERS ?=
PROFILES = float64 adaptive

.PHONY: all setup $(PROFILES) test check test-julia test-node test-standalone test-native

all: $(PROFILES)

setup:
	sh setup.sh

$(PROFILES): setup
	$(JL) --project=$@ $(INIT)
	$(RUN) --project=$@ src/systems.jl
	node build.mjs $@

# test rebuilds first. check runs the same tests against existing builds.
test: all
	$(MAKE) check

check: test-julia test-node test-standalone test-native

test-julia: setup
	@set -e; for p in $(PROFILES); do \
		$(JL) --project=$$p $(INIT); \
		$(RUN) --project=$$p test/serial-solve.jl; \
	done
	$(RUN) --project=adaptive test/adaptive-endgame.jl

test-node:
	@set -e; for p in $(PROFILES); do \
		if [ "$$p" = adaptive ]; then export HC_ADAPTIVE=1; else export HC_ADAPTIVE=0; fi; \
		echo "Testing $$p"; \
		node test/gc-solver.mjs $(BROWSERS); \
		node test/gc-batch.mjs $(BROWSERS); \
		node test/gc-runtime.mjs $(BROWSERS); \
		node test/gc-routes.mjs $(BROWSERS); \
		if [ "$$p" = adaptive ]; then node test/gc-precision.mjs $(BROWSERS); fi; \
		if [ -n "$(BROWSERS)" ]; then node test/gc-page.mjs $(BROWSERS); fi; \
	done

test-standalone:
	uv run test/gc-standalone.py

test-native:
	$(JL) --project=.. $(INIT)
	$(RUN) --project=.. test/native-profile.jl
	$(JL) --project=lapackfree $(INIT)
	$(RUN) --project=lapackfree test/no-lapack.jl
