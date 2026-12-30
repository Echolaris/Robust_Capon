MATLAB ?= matlab
PYTHON ?= python3

.PHONY: test test-arch sim finite finite-seeds cross tsp plot-tsp plot-finite extra-figures compare-algorithms seed-sens all

test:
	$(MATLAB) -batch "test_verify"

test-arch:
	$(MATLAB) -batch "test_archaeology"

sim:
	$(MATLAB) -batch "main_simulation"

finite:
	$(MATLAB) -batch "main_finite_sample"

finite-seeds:
	$(MATLAB) -batch "main_finite_sample_seeds"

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

seed-sens:
	$(MATLAB) -batch "addpath('core','sim','plot','utils'); run_tsp_seed_sensitivity();"
	cp results/tsp_seed_sens/seed_sensitivity.csv results/tsp/seed_sensitivity.csv

all: test test-arch sim finite cross tsp plot-tsp plot-finite
