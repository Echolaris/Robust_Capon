function out = run_tsp_fig8(opts)
% RUN_TSP_FIG8  复现 TSP 2003 Fig. 8：SCB / 平坦椭球 RCB / 球形 RCB 波束图
%   out = run_tsp_fig8(opts)
%
%   论文参数：δ=2.4°, K=1 与 K=8, SOI 20 dB, 干扰 40 dB,
%   (a) K=1 用 R, (b) K=1 用 R_hat (N=10),
%   (c) K=8 用 R, (d) K=8 用 R_hat (N=10)。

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
if ~isfield(opts, 'N_sample'), opts.N_sample = 10; end
if ~isfield(opts, 'theta_scan'), opts.theta_scan = -90:0.5:90; end
if ~isfield(opts, 'seed'), opts.seed = 20261230; end
if ~isfield(opts, 'output_dir'), opts.output_dir = fullfile('results', 'tsp'); end

if ~exist(opts.output_dir, 'dir'), mkdir(opts.output_dir); end

M = opts.M;
d = opts.d_over_lambda;
theta_bar = opts.theta_soi + opts.delta_deg;
a_bar = steering_vector(theta_bar, M, d);
b1 = a_bar - steering_vector(theta_bar - opts.delta_flat, M, d);
b2 = a_bar - steering_vector(theta_bar + opts.delta_flat, M, d);
B = [b1, b2];
eps_sphere = max(norm(b1)^2, norm(b2)^2);

rng(opts.seed, 'twister');
rows = {};
out = struct();
out.opts = opts;
out.eps_sphere = eps_sphere;
out.records = [];

for ki = 1:numel(opts.K_list)
    K = opts.K_list(ki);
    R = generate_covariance(M, d, opts.theta_soi, opts.soi_power_dB, ...
        opts.intf_doas(1:K), opts.intf_power_dB, 0);
    Lc = chol(R, 'lower');
    Z = (randn(M, opts.N_sample) + 1j * randn(M, opts.N_sample)) / sqrt(2);
    X = Lc * Z;
    R_hat = (X * X') / opts.N_sample;
    R_hat = (R_hat + R_hat') / 2;

    covs = {R, R_hat};
    cov_names = {'theory', 'sample'};
    for ci = 1:2
        Sigma = covs{ci};
        cov_name = cov_names{ci};

        [~, ~, ~, info_sph] = rcb_lagrange(Sigma, a_bar, eps_sphere, M);
        [~, ~, ~, info_flat] = rcb_flat_ellipsoid(Sigma, a_bar, B, M);

        a_est = {a_bar, info_flat.a_hat_raw, info_sph.a_hat_raw};
        % RCB 权重使用缩放后的导向矢量（论文 (32) 用 scaled estimate）
        a_est{2} = sqrt(M) * a_est{2} / norm(a_est{2});
        a_est{3} = sqrt(M) * a_est{3} / norm(a_est{3});
        names = {'scb', 'flat', 'sphere'};
        patterns = zeros(numel(opts.theta_scan), 3);

        for mi = 1:3
            w = Sigma \ a_est{mi};
            w = w / (a_est{mi}' * w);
            for ti = 1:numel(opts.theta_scan)
                a_th = steering_vector(opts.theta_scan(ti), M, d);
                patterns(ti, mi) = 20 * log10(max(abs(w' * a_th), 1e-12));
            end
        end

        for ti = 1:numel(opts.theta_scan)
            rows(end+1, :) = {K, cov_name, opts.theta_scan(ti), ...
                patterns(ti, 1), patterns(ti, 2), patterns(ti, 3)}; %#ok<AGROW>
        end

        rec = struct();
        rec.K = K;
        rec.cov = cov_name;
        rec.scb = patterns(:, 1);
        rec.flat = patterns(:, 2);
        rec.sphere = patterns(:, 3);
        out.records = [out.records, rec];

        fprintf('K=%d cov=%s: pattern peak SCB=%.2f flat=%.2f sphere=%.2f dB\n', ...
            K, cov_name, max(patterns(:, 1)), max(patterns(:, 2)), max(patterns(:, 3)));
    end
end

csv_path = fullfile(opts.output_dir, 'fig8_beampatterns.csv');
fid = fopen(csv_path, 'w');
fprintf(fid, 'K,cov,theta_deg,scb_dB,flat_dB,sphere_dB\n');
for i = 1:size(rows, 1)
    fprintf(fid, '%d,%s,%.4f,%.6f,%.6f,%.6f\n', rows{i, :});
end
fclose(fid);
save(fullfile(opts.output_dir, 'fig8_beampatterns.mat'), 'out');
fprintf('Saved %s\n', csv_path);
end
