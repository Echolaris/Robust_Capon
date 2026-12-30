function out = run_tsp_fig7(opts)
% RUN_TSP_FIG7  复现 TSP 2003 Fig. 7：平坦椭球 vs 球形 RCB vs SCB（vs K）
%   out = run_tsp_fig7(opts)
%
%   论文参数：M=10, theta_soi=10°, SOI 20 dB, 干扰 40 dB,
%   干扰方向 [-75 -60 -45 -30 -10 25 35 50]°, K=1..8, Delta=2°, eps0=3.1349。
%   平坦椭球：B 的两列为 a(θ0+Δ)-a(θ0+Δ-δ) 与 a(θ0+Δ)-a(θ0+Δ+δ)，
%     (a) δ=1.8°, (b) δ=2.4°。
%   球形 RCB：ε 取两列范数平方的较大者。
%   使用理论协方差 R。

if nargin < 1 || isempty(opts), opts = struct(); end
if ~isfield(opts, 'M'), opts.M = 10; end
if ~isfield(opts, 'd_over_lambda'), opts.d_over_lambda = 0.5; end
if ~isfield(opts, 'theta_soi'), opts.theta_soi = 10; end
if ~isfield(opts, 'soi_power_dB'), opts.soi_power_dB = 20; end
if ~isfield(opts, 'intf_power_dB'), opts.intf_power_dB = 40; end
if ~isfield(opts, 'intf_doas'), opts.intf_doas = [-75, -60, -45, -30, -10, 25, 35, 50]; end
if ~isfield(opts, 'delta_deg'), opts.delta_deg = 2; end
if ~isfield(opts, 'delta_flat_list'), opts.delta_flat_list = [1.8, 2.4]; end
if ~isfield(opts, 'K_list'), opts.K_list = 1:8; end
if ~isfield(opts, 'output_dir'), opts.output_dir = fullfile('results', 'tsp'); end

if ~exist(opts.output_dir, 'dir'), mkdir(opts.output_dir); end

M = opts.M;
d = opts.d_over_lambda;
theta_bar = opts.theta_soi + opts.delta_deg;
a_true = steering_vector(opts.theta_soi, M, d);
a_bar = steering_vector(theta_bar, M, d);
eps0 = norm(a_true - a_bar)^2;

rows = {};
out = struct();
out.opts = opts;
out.epsilon0 = eps0;
out.records = [];

for di = 1:numel(opts.delta_flat_list)
    delta_flat = opts.delta_flat_list(di);
    b1 = a_bar - steering_vector(theta_bar - delta_flat, M, d);
    b2 = a_bar - steering_vector(theta_bar + delta_flat, M, d);
    B = [b1, b2];
    eps_sphere = max(norm(b1)^2, norm(b2)^2);

    for ki = 1:numel(opts.K_list)
        K = opts.K_list(ki);
        R = generate_covariance(M, d, opts.theta_soi, opts.soi_power_dB, ...
            opts.intf_doas(1:K), opts.intf_power_dB, 0);

        [scb, ~] = scb_power(R, a_bar);
        [~, sig_flat, ~, info_flat] = rcb_flat_ellipsoid(R, a_bar, B, M);
        [~, ~, ~, info_sph] = rcb_lagrange(R, a_bar, eps_sphere, M);
        sig_sphere = info_sph.sigma2_hat;

        rec = struct();
        rec.delta_flat_deg = delta_flat;
        rec.K = K;
        rec.eps_sphere = eps_sphere;
        rec.epsilon0 = eps0;
        rec.scb_dB = pow2db(real(scb));
        rec.flat_dB = pow2db(real(sig_flat));
        rec.sphere_dB = pow2db(real(sig_sphere));
        rec.flat_lambda = info_flat.lambda_opt;
        rec.flat_converged = info_flat.converged;
        rec.sphere_converged = info_sph.converged;
        out.records = [out.records, rec];

        rows(end+1, :) = {delta_flat, K, eps_sphere, eps0, ...
            rec.scb_dB, rec.flat_dB, rec.sphere_dB, ...
            info_flat.lambda_opt, info_flat.converged, info_sph.converged}; %#ok<AGROW>

        fprintf('delta_flat=%.1f K=%d: SCB=%.2f, flat=%.2f, sphere=%.2f dB (eps_s=%.4f)\n', ...
            delta_flat, K, rec.scb_dB, rec.flat_dB, rec.sphere_dB, eps_sphere);
    end
end

csv_path = fullfile(opts.output_dir, 'fig7_ellipsoid_k.csv');
fid = fopen(csv_path, 'w');
fprintf(fid, ['delta_flat_deg,K,eps_sphere,epsilon0,scb_dB,flat_dB,sphere_dB,' ...
    'flat_lambda,flat_converged,sphere_converged\n']);
for i = 1:size(rows, 1)
    fprintf(fid, '%.6g,%d,%.10g,%.10g,%.6f,%.6f,%.6f,%.10g,%d,%d\n', rows{i, :});
end
fclose(fid);
save(fullfile(opts.output_dir, 'fig7_ellipsoid_k.mat'), 'out');
fprintf('Saved %s\n', csv_path);
end
