% MAIN_FINITE_SAMPLE_SEEDS  多种子有限快拍蒙特卡洛实验。
close all; clear; clc;
set(groot, 'defaultFigureVisible', 'off');

addpath('core', 'sim', 'plot', 'utils');

params = config();
opts = struct();
opts.K_list = [1, 3, 8];
opts.snapshots = [10, 20, 50, 100, 200];
opts.trials = 200;
opts.seeds = [20261230, 20261231, 20261232, 20261233, 20261234];
opts.delta_deg = 0.2;
opts.epsilon_factors = [0.5, 1.5];
opts.output_dir = fullfile(params.results_dir, 'finite_sample_seeds');

summary = run_finite_sample(params, opts); %#ok<NASGU>
fprintf('Multi-seed finite-sample results saved to %s\n', opts.output_dir);
