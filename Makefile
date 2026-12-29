MATLAB ?= matlab
PYTHON ?= python3

.PHONY: test test-arch sim finite cross plot-finite all

test:
	$(MATLAB) -batch "test_verify"

test-arch:
	$(MATLAB) -batch "test_archaeology"

sim:
	$(MATLAB) -batch "main_simulation"

finite:
	$(MATLAB) -batch "main_finite_sample"

cross:
	PYTHON=$(PYTHON) $(MATLAB) -batch "addpath('core','sim','plot','utils'); verify_cross_language()"

plot-finite:
	$(PYTHON) plot/plot_finite_sample.py

all: test test-arch sim finite cross plot-finite
