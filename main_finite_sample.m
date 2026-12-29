% MAIN_FINITE_SAMPLE  运行有限快拍蒙特卡洛实验并绘图。
close all; clear; clc;
set(groot, 'defaultFigureVisible', 'off');

addpath('core', 'sim', 'plot', 'utils');

params = config();
opts = struct();
opts.K_list = [1, 3, 8];
opts.snapshots = [10, 20, 50, 100, 200];
opts.trials = 200;
opts.delta_deg = 0.2;
opts.epsilon_factors = [0.5, 1.5];
opts.seed = 20261230;
opts.output_dir = fullfile(params.results_dir, 'finite_sample');

summary = run_finite_sample(params, opts);

% 无图形显示时（例如 WSL 的 matlab -batch）跳过 MATLAB 绘图，改用 Python 脚本
if usejava('desktop') || ~isempty(getenv('DISPLAY'))
    plot_finite_sample(summary, params, opts);
else
    fprintf('No display detected; skip MATLAB plotting.\n');
    fprintf('Run: python plot/plot_finite_sample.py\n');
end
