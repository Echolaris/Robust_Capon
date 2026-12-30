function out = run_tsp_fig1_3(opts)
% RUN_TSP_FIG1_3  复现 TSP 2003 Fig. 1 / Fig. 3：功率估计 vs 快拍数 N
%   out = run_tsp_fig1_3(opts)
%
%   论文参数（TSP 2003, Sec. IV）：
%     M=10, 半波长 ULA, SOI 功率 10 dB, K=2 干扰（60°, 80°）各 20 dB,
%     噪声 0 dB (Q=I), theta_soi=0°。
%     Fig. 1: Delta=0°, eps=0.5 (a) / 3.5 (b)
%     Fig. 3: Delta=2°, eps0=3.2460, eps=2.5 (a) / 4.5 (b)
%   每个 (Delta, eps, N) 做 trials 次蒙特卡洛，使用样本协方差 R_hat。

if nargin < 1 || isempty(opts), opts = struct(); end
if ~isfield(opts, 'M'), opts.M = 10; end
if ~isfield(opts, 'd_over_lambda'), opts.d_over_lambda = 0.5; end
if ~isfield(opts, 'theta_soi'), opts.theta_soi = 0; end
if ~isfield(opts, 'soi_power_dB'), opts.soi_power_dB = 10; end
if ~isfield(opts, 'intf_theta'), opts.intf_theta = [60, 80]; end
if ~isfield(opts, 'intf_power_dB'), opts.intf_power_dB = 20; end
if ~isfield(opts, 'noise_power_dB'), opts.noise_power_dB = 0; end
if ~isfield(opts, 'N_list'), opts.N_list = [2, 5, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100]; end
if ~isfield(opts, 'trials'), opts.trials = 100; end
if ~isfield(opts, 'seed'), opts.seed = 20261230; end
if ~isfield(opts, 'output_dir'), opts.output_dir = fullfile('results', 'tsp'); end

if ~exist(opts.output_dir, 'dir'), mkdir(opts.output_dir); end

M = opts.M;
d = opts.d_over_lambda;
cases = struct( ...
    'figure', {'fig1', 'fig1', 'fig3', 'fig3'}, ...
    'delta_deg', {0, 0, 2, 2}, ...
    'epsilon', {0.5, 3.5, 2.5, 4.5});

rng(opts.seed, 'twister');
rows = {};
out = struct();
out.opts = opts;
out.records = [];

warning('off', 'MATLAB:nearlySingularMatrix');
warning('off', 'MATLAB:singularMatrix');

for ci = 1:numel(cases)
    c = cases(ci);
    R = generate_covariance(M, d, opts.theta_soi, opts.soi_power_dB, ...
        opts.intf_theta, opts.intf_power_dB, opts.noise_power_dB);
    a_true = steering_vector(opts.theta_soi, M, d);
    a_bar = steering_vector(opts.theta_soi + c.delta_deg, M, d);
    eps0 = norm(a_true - a_bar)^2;

    % 理论协方差参考值
    [scb_th, ~] = scb_power(R, a_bar);
    [~, ~, ~, info_th] = rcb_lagrange(R, a_bar, c.epsilon, M);
    scb_theory_dB = pow2db(real(scb_th));
    rcb_theory_dB = pow2db(real(info_th.sigma2_hat));

    Lc = chol(R, 'lower');
    for ni = 1:numel(opts.N_list)
        N = opts.N_list(ni);
        scb_vals = nan(opts.trials, 1);
        rcb_vals = nan(opts.trials, 1);
        n_fail_rcb = 0;
        for t = 1:opts.trials
            Z = (randn(M, N) + 1j * randn(M, N)) / sqrt(2);
            X = Lc * Z;
            R_hat = (X * X') / N;
            R_hat = (R_hat + R_hat') / 2;

            [p_scb, ~] = scb_power(R_hat, a_bar);
            scb_vals(t) = pow2db(real(p_scb));

            % N < M 时 R_hat 秩亏，论文式 (24) 对零特征值项无解；
            % 这里不强行正则化，记录为 NaN（见 notes.md 的复现差异说明）
            if N >= M
                try
                    [~, ~, ~, info] = rcb_lagrange(R_hat, a_bar, c.epsilon, M);
                    if ~info.converged
                        n_fail_rcb = n_fail_rcb + 1;
                    else
                        rcb_vals(t) = pow2db(real(info.sigma2_hat));
                    end
                catch
                    n_fail_rcb = n_fail_rcb + 1;
                end
            else
                n_fail_rcb = n_fail_rcb + 1;
            end
        end

        rec = struct();
        rec.figure = c.figure;
        rec.delta_deg = c.delta_deg;
        rec.epsilon = c.epsilon;
        rec.epsilon0 = eps0;
        rec.N = N;
        rec.trials = opts.trials;
        rec.n_fail_rcb = n_fail_rcb;
        rec.scb_mean_dB = mean(scb_vals, 'omitnan');
        rec.scb_std_dB = std(scb_vals, 'omitnan');
        rec.scb_mean_linear_dB = pow2db(mean(10.^(scb_vals / 10), 'omitnan'));
        rec.rcb_mean_dB = mean(rcb_vals, 'omitnan');
        rec.rcb_std_dB = std(rcb_vals, 'omitnan');
        rec.rcb_mean_linear_dB = pow2db(mean(10.^(rcb_vals / 10), 'omitnan'));
        rec.scb_theory_dB = scb_theory_dB;
        rec.rcb_theory_dB = rcb_theory_dB;
        out.records = [out.records, rec];

        rows(end+1, :) = {c.figure, c.delta_deg, eps0, c.epsilon, N, ...
            opts.trials, n_fail_rcb, rec.scb_mean_dB, rec.scb_std_dB, ...
            rec.scb_mean_linear_dB, rec.rcb_mean_dB, rec.rcb_std_dB, ...
            rec.rcb_mean_linear_dB, scb_theory_dB, rcb_theory_dB}; %#ok<AGROW>

        fprintf('%s Delta=%g eps=%.1f N=%3d: SCB=%.2f dB, RCB=%.2f dB (fail=%d, theory %.2f / %.2f)\n', ...
            c.figure, c.delta_deg, c.epsilon, N, ...
            rec.scb_mean_dB, rec.rcb_mean_dB, n_fail_rcb, scb_theory_dB, rcb_theory_dB);
    end
end

csv_path = fullfile(opts.output_dir, 'fig1_3_snapshots.csv');
fid = fopen(csv_path, 'w');
fprintf(fid, ['figure,delta_deg,epsilon0,epsilon,N,trials,n_fail_rcb,' ...
    'scb_mean_dB,scb_std_dB,scb_mean_linear_dB,' ...
    'rcb_mean_dB,rcb_std_dB,rcb_mean_linear_dB,' ...
    'scb_theory_dB,rcb_theory_dB\n']);
for i = 1:size(rows, 1)
    fprintf(fid, '%s,%.6g,%.10g,%.10g,%d,%d,%d,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f\n', rows{i, :});
end
fclose(fid);
save(fullfile(opts.output_dir, 'fig1_3_snapshots.mat'), 'out');
fprintf('Saved %s\n', csv_path);
end
