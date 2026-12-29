function plot_finite_sample(summary, params, opts)
% PLOT_FINITE_SAMPLE  绘制有限快拍蒙特卡洛结果。
%   plot_finite_sample(summary, params, opts)

if nargin < 2 || isempty(params)
    params = config();
end
if nargin < 3 || isempty(opts)
    opts = summary.opts;
end

out_dir = opts.output_dir;
if ~exist(out_dir, 'dir')
    mkdir(out_dir);
end

records = summary.records;
K_list = opts.K_list;
nK = numel(K_list);
nE = numel(opts.epsilon_factors);

% 每个 K 一个子图；展示第一个 epsilon 因子（默认 0.5*eps0）与最后一个（默认 1.5*eps0）
fig = figure('Visible', 'off');
for ki = 1:nK
    K = K_list(ki);
    subplot(1, nK, ki);
    hold on;

    idx = arrayfun(@(r) r.K == K, records);
    recs = records(idx);
    if isempty(recs)
        continue;
    end
    snap = [recs.snapshots];

    scb_mean = [recs.scb_mismatch_mean_dB];
    scb_std = [recs.scb_mismatch_std_dB];
    scb_true_mean = [recs.scb_true_mean_dB];
    errorbar(snap, scb_mean, scb_std, 'o-', 'LineWidth', 1.2, ...
        'DisplayName', 'SCB (mismatched)');

    plot(snap, scb_true_mean, 's--', 'LineWidth', 1.0, ...
        'DisplayName', 'SCB (true steering)');

    for ei = 1:nE
        rcb_mean = arrayfun(@(r) r.rcb_mean_dB(ei), recs);
        rcb_std = arrayfun(@(r) r.rcb_std_dB(ei), recs);
        errorbar(snap, rcb_mean, rcb_std, '^-', 'LineWidth', 1.2, ...
            'DisplayName', sprintf('RCB (%.1f\\epsilon_0)', opts.epsilon_factors(ei)));
    end

    yline(params.soi_power_dB, 'k-', 'True', 'LineWidth', 1.0, ...
        'DisplayName', 'True power');
    set(gca, 'XScale', 'log');
    xlabel('Snapshots L');
    ylabel('Estimated SOI power (dB)');
    title(sprintf('K = %d', K));
    grid on;
    ylim([10, 35]);
    if ki == 1
        legend('Location', 'southeast');
    end
    hold off;
end

saveas(fig, fullfile(out_dir, 'finite_sample_power.png'));
close(fig);
fprintf('Saved %s\n', fullfile(out_dir, 'finite_sample_power.png'));
end
