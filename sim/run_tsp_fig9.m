function out = run_tsp_fig9(opts)
% RUN_TSP_FIG9  复现 TSP 2003 Fig. 9：SCB / 平坦椭球 RCB / 球形 RCB vs 快拍数
%   out = run_tsp_fig9(opts)
%
%   论文参数：δ=2.4°, K=1 与 K=8, SOI 20 dB, 干扰 40 dB, Δ=2°, eps0=3.1349,
%   使用样本协方差 R_hat，100 次蒙特卡洛平均。

if nargin < 1 || isempty(opts), opts = struct(); end
if ~isfield(opts, 'M'), opts.M = 10; end
if ~isfield(opts, 'd_over_lambda'), opts.d_over_lambda = 0.5; end
if ~isfield(opts, 'theta_soi'), opts.theta_soi = 10; end
if ~isfield(opts, 'soi_power_dB'), opts.soi_power_dB = 20; end
if ~isfield(opts, 'intf_power_dB'), opts.intf_power_dB = 40; end
if ~isfield(opts, 'intf_doas'), opts.intf_doas = [-75, -60, -45, -30, -10, 25, 35, 50]; end
if ~isfield(opts, 'delta_deg'), opts.delta_deg = 2; end
if ~isfield(opts, 'delta_flat'), opts.delta_flat = 2.4; end
if ~isfield(opts, 'K_list'), opts.K_list = [1, 8]; end
if ~isfield(opts, 'N_list'), opts.N_list = [10, 20, 30, 40, 50, 60, 70, 80, 90, 100]; end
if ~isfield(opts, 'trials'), opts.trials = 100; end
if ~isfield(opts, 'seed'), opts.seed = 20261230; end
if ~isfield(opts, 'output_dir'), opts.output_dir = fullfile('results', 'tsp'); end

if ~exist(opts.output_dir, 'dir'), mkdir(opts.output_dir); end

M = opts.M;
d = opts.d_over_lambda;
theta_bar = opts.theta_soi + opts.delta_deg;
a_bar = steering_vector(theta_bar, M, d);
a_true = steering_vector(opts.theta_soi, M, d);
eps0 = norm(a_true - a_bar)^2;
b1 = a_bar - steering_vector(theta_bar - opts.delta_flat, M, d);
b2 = a_bar - steering_vector(theta_bar + opts.delta_flat, M, d);
B = [b1, b2];
eps_sphere = max(norm(b1)^2, norm(b2)^2);

rng(opts.seed, 'twister');
rows = {};
out = struct();
out.opts = opts;
out.epsilon0 = eps0;
out.eps_sphere = eps_sphere;
out.records = [];

for ki = 1:numel(opts.K_list)
    K = opts.K_list(ki);
    R = generate_covariance(M, d, opts.theta_soi, opts.soi_power_dB, ...
        opts.intf_doas(1:K), opts.intf_power_dB, 0);
    Lc = chol(R, 'lower');

    for ni = 1:numel(opts.N_list)
        N = opts.N_list(ni);
        scb_vals = nan(opts.trials, 1);
        flat_vals = nan(opts.trials, 1);
        sphere_vals = nan(opts.trials, 1);
        n_fail_flat = 0;
        n_fail_sphere = 0;

        for t = 1:opts.trials
            Z = (randn(M, N) + 1j * randn(M, N)) / sqrt(2);
            X = Lc * Z;
            R_hat = (X * X') / N;
            R_hat = (R_hat + R_hat') / 2;

            [p_scb, ~] = scb_power(R_hat, a_bar);
            scb_vals(t) = pow2db(real(p_scb));

            try
                [~, sig_f, ~, info_f] = rcb_flat_ellipsoid(R_hat, a_bar, B, M);
                if info_f.converged
                    flat_vals(t) = pow2db(real(sig_f));
                else
                    n_fail_flat = n_fail_flat + 1;
                end
            catch
                n_fail_flat = n_fail_flat + 1;
            end

            try
                [~, ~, ~, info_s] = rcb_lagrange(R_hat, a_bar, eps_sphere, M);
                if info_s.converged
                    sphere_vals(t) = pow2db(real(info_s.sigma2_hat));
                else
                    n_fail_sphere = n_fail_sphere + 1;
                end
            catch
                n_fail_sphere = n_fail_sphere + 1;
            end
        end

        rec = struct();
        rec.K = K;
        rec.N = N;
        rec.trials = opts.trials;
        rec.n_fail_flat = n_fail_flat;
        rec.n_fail_sphere = n_fail_sphere;
        rec.scb_mean_dB = mean(scb_vals, 'omitnan');
        rec.flat_mean_dB = mean(flat_vals, 'omitnan');
        rec.sphere_mean_dB = mean(sphere_vals, 'omitnan');
        rec.scb_mean_linear_dB = pow2db(mean(10.^(scb_vals / 10), 'omitnan'));
        rec.flat_mean_linear_dB = pow2db(mean(10.^(flat_vals / 10), 'omitnan'));
        rec.sphere_mean_linear_dB = pow2db(mean(10.^(sphere_vals / 10), 'omitnan'));
        out.records = [out.records, rec];

        rows(end+1, :) = {K, N, opts.trials, n_fail_flat, n_fail_sphere, ...
            rec.scb_mean_dB, rec.flat_mean_dB, rec.sphere_mean_dB, ...
            rec.scb_mean_linear_dB, rec.flat_mean_linear_dB, rec.sphere_mean_linear_dB}; %#ok<AGROW>

        fprintf('K=%d N=%3d: SCB=%.2f, flat=%.2f (fail=%d), sphere=%.2f (fail=%d) dB\n', ...
            K, N, rec.scb_mean_dB, rec.flat_mean_dB, n_fail_flat, ...
            rec.sphere_mean_dB, n_fail_sphere);
    end
end

csv_path = fullfile(opts.output_dir, 'fig9_snapshots.csv');
fid = fopen(csv_path, 'w');
fprintf(fid, ['K,N,trials,n_fail_flat,n_fail_sphere,' ...
    'scb_mean_dB,flat_mean_dB,sphere_mean_dB,' ...
    'scb_mean_linear_dB,flat_mean_linear_dB,sphere_mean_linear_dB\n']);
for i = 1:size(rows, 1)
    fprintf(fid, '%d,%d,%d,%d,%d,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f\n', rows{i, :});
end
fclose(fid);
save(fullfile(opts.output_dir, 'fig9_snapshots.mat'), 'out');
fprintf('Saved %s\n', csv_path);
end
