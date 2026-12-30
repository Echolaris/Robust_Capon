% MAIN_TSP  运行 TSP 2003 Fig. 1–9 的 MATLAB 复现实验并保存 CSV/MAT。
close all; clear; clc;
addpath('core', 'sim', 'plot', 'utils');

run_tsp_fig1_3();
run_tsp_fig5();
run_tsp_fig6();
run_tsp_fig7();
run_tsp_fig8();
run_tsp_fig9();

fprintf('\nTSP experiments finished. Run make plot-tsp PYTHON=<python> to plot.\n');
