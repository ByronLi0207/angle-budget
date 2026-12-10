R ?= Rscript
NODE ?= node
UV ?= uv

export UV_CACHE_DIR ?= $(CURDIR)/.uv-cache
export MPLCONFIGDIR ?= $(CURDIR)/.mpl-cache
export UV_PYTHON_DOWNLOADS := never
export PYTHONDONTWRITEBYTECODE := 1

export OPENBLAS_NUM_THREADS := 1
export VECLIB_MAXIMUM_THREADS := 1
export OMP_NUM_THREADS := 1

# Figure text and demo labels contain non-ASCII characters (degree sign,
# middle dot). Build under a UTF-8 locale even when the calling shell uses
# the C locale, so rebuilt outputs match the committed ones.
UTF8_LOCALE := $(shell locale -a 2>/dev/null | grep -i -m1 -E '^en_US\.utf-?8$$' || locale -a 2>/dev/null | grep -i -m1 -E '^C\.utf-?8$$')
ifneq ($(UTF8_LOCALE),)
export LC_ALL := $(UTF8_LOCALE)
endif

.PHONY: all test

all:
	$(R) --vanilla scripts/reproduce.R
	$(R) --vanilla scripts/target-case.R
	$(R) --vanilla scripts/target-power.R
	$(R) --vanilla scripts/measured-shift.R
	$(R) --vanilla scripts/figures.R
	$(UV) run --locked python scripts/make-cover.py
	$(MAKE) test PARITY_ARGS=--report

test:
	$(R) --vanilla tests/test-core.R
	$(R) --vanilla tests/test-target.R
	$(R) --vanilla tests/test-reference.R
	$(R) --vanilla tests/test-study.R
	$(NODE) tests/browser-parity.cjs $(PARITY_ARGS)
	$(NODE) tests/test-presentation.cjs
	$(R) --vanilla tests/test-assess-shift.R
