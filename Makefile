MATLAB ?= matlab
PYTHON ?= python3

.PHONY: test test-arch sim finite cross tsp plot-tsp plot-finite all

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

tsp:
	$(MATLAB) -batch "addpath('core','sim','plot','utils'); run_tsp_fig1_3(); run_tsp_fig5(); run_tsp_fig6(); run_tsp_fig7(); run_tsp_fig8(); run_tsp_fig9();"
	$(PYTHON) sim/compare_paper_figures.py

plot-tsp:
	$(PYTHON) plot/plot_tsp_figures.py

plot-finite:
	$(PYTHON) plot/plot_finite_sample.py

extra-figures:
	$(PYTHON) plot_extra_figures.py

compare-algorithms:
	$(PYTHON) sim/compare_algorithms.py

all: test test-arch sim finite cross tsp plot-tsp plot-finite
