PYTHON ?= python3
GO ?= go
export GOMAXPROCS ?= 4
export CKKSOPT_RESULTS ?= $(CURDIR)/build/results
export PYTHONDONTWRITEBYTECODE := 1

.PHONY: help verify test build reconstruct x86 algebra crossparam ablation isolated interleaved discrete
help:
	@printf '%s\n' 'make verify       Replay archived measurements and check bounds' \
	  'make x86          Reproduce the tuned comparisons on Linux x86-64' \
	  'make reconstruct  Regenerate operator certificates on Apple silicon' \
	  'make test         Run Go tests and compile both Go modules' \
	  'make algebra      Check factorization and interval cases' \
	  'make crossparam   Generate n=1024 tables and compute their errors' \
	  'make ablation     Compare six configurations (two keys)' \
	  'make isolated     Run separate-process timing suites' \
	  'make interleaved  Run the preliminary shared-process experiment' \
	  'make discrete     Regenerate the discrete witnesses (macOS only)'
verify:
	$(PYTHON) -B certificates/affine/lift.py
	$(PYTHON) -B scripts/verify_all.py
	$(PYTHON) -B scripts/replay.py
	$(PYTHON) -B scripts/new_results.py
	$(PYTHON) -B scripts/summarize_x64.py evidence/x86_64
	$(PYTHON) -B scripts/compare_builds.py
	$(PYTHON) -B scripts/storage_rows.py
	$(PYTHON) -B scripts/check_paper.py

reconstruct: build
	bash scripts/reconstruct.sh

x86:
	bash scripts/run-x86.sh

build:
	mkdir -p build
	$(GO) build -mod=readonly -o build/bootexp ./cmd/bootexp

test: build
	$(GO) test -mod=readonly ./...
	$(GO) vet -mod=readonly ./...
	cd certificates/discrete && $(GO) build -mod=readonly -o ../../build/discrete ./probe

algebra:
	$(PYTHON) -B scripts/verify_generalized.py

crossparam: build
	./build/bootexp -mode=crossparam
	$(PYTHON) -B scripts/certify_n1024.py

ablation: build
	./build/bootexp -mode=ablation -keys=2
	$(PYTHON) -B scripts/analyze_ablation.py

isolated: build
	$(PYTHON) -B scripts/run_isolated_bench.py
	$(PYTHON) -B scripts/analyze_isolated.py

interleaved: build
	./build/bootexp -mode=bench -keys=3 -trials=10
	$(PYTHON) -B scripts/analyze_bench.py

discrete:
	@test "$$(uname -s)" = Darwin || { echo 'The C++ witness search uses Apple Accelerate.'; exit 1; }
	bash certificates/discrete/reproduce.sh
