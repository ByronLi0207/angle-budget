R ?= Rscript
NODE ?= node

export OPENBLAS_NUM_THREADS := 1
export VECLIB_MAXIMUM_THREADS := 1
export OMP_NUM_THREADS := 1

.PHONY: all test

all:
	$(R) --vanilla scripts/reproduce.R
	$(R) --vanilla scripts/target-case.R
	$(R) --vanilla scripts/measured-shift.R
	$(R) --vanilla scripts/figures.R
	$(MAKE) test PARITY_ARGS=--report

test:
	$(R) --vanilla tests/test-core.R
	$(R) --vanilla tests/test-target.R
	$(R) --vanilla tests/test-reference.R
	$(R) --vanilla tests/test-study.R
	$(NODE) tests/browser-parity.cjs $(PARITY_ARGS)
	$(NODE) tests/test-presentation.cjs
