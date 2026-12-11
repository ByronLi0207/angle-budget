R ?= Rscript
NODE ?= node
OUTPUT_DIR ?= build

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

.PHONY: test reproduce all

test:
	$(R) --vanilla tests/test-core.R
	$(R) --vanilla tests/test-target.R
	$(R) --vanilla tests/test-reference.R
	$(R) --vanilla tests/test-study.R
	$(NODE) tests/browser-parity.cjs
	$(R) --vanilla tests/test-assess-shift.R
	$(R) --vanilla tests/test-export-model.R
	$(R) --vanilla tests/test-fit-batch.R
	$(R) --vanilla tests/test-fit-values.R

reproduce:
	mkdir -p "$(OUTPUT_DIR)"
	$(R) --vanilla scripts/reproduce.R "$(OUTPUT_DIR)"
	$(R) --vanilla scripts/target-case.R "$(OUTPUT_DIR)"
	$(R) --vanilla scripts/target-power.R "$(OUTPUT_DIR)"
	$(R) --vanilla scripts/measured-shift.R "$(OUTPUT_DIR)"
	$(R) --vanilla scripts/figures.R "$(OUTPUT_DIR)"

all: reproduce
