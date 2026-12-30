function summary = run_tsp_seed_sensitivity(opts)
% RUN_TSP_SEED_SENSITIVITY  TSP Fig. 6 / Fig. 8 的种子敏感性。
%   summary = run_tsp_seed_sensitivity(opts)
%
%   改变随机种子，统计 Fig. 6 RCB/SCB 峰值功率以及 Fig. 8 样本协方差
%   波束图峰值的变化，用于说明蒙特卡洛实现依赖。

if nargin < 1 || isempty(opts), opts = struct(); end
if ~isfield(opts, 'seeds'), opts.seeds = [20261230, 20261231, 20261232, 20261233, 20261234]; end
if ~isfield(opts, 'output_dir'), opts.output_dir = fullfile('results', 'tsp_seed_sens'); end

if ~exist(opts.output_dir, 'dir'), mkdir(opts.output_dir); end

angles = [-35, -15, 0, 10, 40];
n_s = numel(opts.seeds);
peaks_rcb = nan(n_s, numel(angles));
peaks_scb = nan(n_s, numel(angles));
flat_max = zeros(n_s, 2);
sphere_max = zeros(n_s, 2);

for si = 1:n_s
    o6 = struct('seed', opts.seeds(si), 'output_dir', opts.output_dir);
    r6 = run_tsp_fig6(o6);
    for k = 1:numel(angles)
        idx = abs(r6.theta_scan - angles(k)) <= 2;
        peaks_rcb(si, k) = max(r6.rcb_dB(idx, end));
        peaks_scb(si, k) = max(r6.scb_dB(idx));
    end

    o8 = struct('seed', opts.seeds(si), 'output_dir', opts.output_dir);
    r8 = run_tsp_fig8(o8);
    ks = unique([r8.records.K]);
    for ki = 1:numel(ks)
        rec = r8.records([r8.records.K] == ks(ki) & strcmp({r8.records.cov}, 'sample'));
        rec = rec(1);
        flat_max(si, ki) = max(rec.flat);
        sphere_max(si, ki) = max(rec.sphere);
    end
end

rows = {};
for k = 1:numel(angles)
    rows(end+1, :) = {'fig6', 'RCB_eps0.1_peak_dB', angles(k), ...
        mean(peaks_rcb(:, k)), std(peaks_rcb(:, k))}; %#ok<AGROW>
    rows(end+1, :) = {'fig6', 'SCB_peak_dB', angles(k), ...
        mean(peaks_scb(:, k)), std(peaks_scb(:, k))}; %#ok<AGROW>
end
for ki = 1:2
    K = [1, 8];
    rows(end+1, :) = {'fig8', 'flat_pattern_max_dB', K(ki), ...
        mean(flat_max(:, ki)), std(flat_max(:, ki))}; %#ok<AGROW>
    rows(end+1, :) = {'fig8', 'sphere_pattern_max_dB', K(ki), ...
        mean(sphere_max(:, ki)), std(sphere_max(:, ki))}; %#ok<AGROW>
end

summary = struct('seeds', opts.seeds, 'rows', {rows});
csv_path = fullfile(opts.output_dir, 'seed_sensitivity.csv');
fid = fopen(csv_path, 'w');
fprintf(fid, 'experiment,quantity,condition,mean,std\n');
for i = 1:size(rows, 1)
    fprintf(fid, '%s,%s,%.4g,%.6f,%.6f\n', rows{i, :});
end
fclose(fid);
save(fullfile(opts.output_dir, 'seed_sensitivity.mat'), 'summary');
fprintf('Saved %s\n', csv_path);
for i = 1:size(rows, 1)
    fprintf('  %s %s %g: mean=%.2f, std=%.2f\n', rows{i, :});
end
end
