function out = run_tsp_fig6(opts)
% RUN_TSP_FIG6  复现 TSP 2003 Fig. 6：五信号成像示例
%   out = run_tsp_fig6(opts)
%
%   论文参数：M=10, 5 个入射信号：
%     功率 [30, 15, 40, 35, 20] dB，方向 [-35, -15, 0, 10, 40]°；
%     每个导向矢量加零均值复高斯扰动，扰动范数平方为 0.05；
%     噪声 Q=I (0 dB)。扫描 steering direction theta in [-60, 60]°，
%     比较 SCB、RCB (eps=0.03, 0.1) 与 Delay-and-Sum。

if nargin < 1 || isempty(opts), opts = struct(); end
if ~isfield(opts, 'M'), opts.M = 10; end
if ~isfield(opts, 'd_over_lambda'), opts.d_over_lambda = 0.5; end
if ~isfield(opts, 'powers_dB'), opts.powers_dB = [30, 15, 40, 35, 20]; end
if ~isfield(opts, 'angles_deg'), opts.angles_deg = [-35, -15, 0, 10, 40]; end
if ~isfield(opts, 'perturb_norm2'), opts.perturb_norm2 = 0.05; end
if ~isfield(opts, 'noise_power_dB'), opts.noise_power_dB = 0; end
if ~isfield(opts, 'eps_list'), opts.eps_list = [0.03, 0.1]; end
if ~isfield(opts, 'theta_scan'), opts.theta_scan = -60:0.5:60; end
if ~isfield(opts, 'seed'), opts.seed = 20261230; end
if ~isfield(opts, 'output_dir'), opts.output_dir = fullfile('results', 'tsp'); end

if ~exist(opts.output_dir, 'dir'), mkdir(opts.output_dir); end

M = opts.M;
d = opts.d_over_lambda;
K = numel(opts.angles_deg);

rng(opts.seed, 'twister');

% 生成扰动后的真实导向矢量
a_assumed = zeros(M, K);
a_true_pert = zeros(M, K);
R = db2pow(opts.noise_power_dB) * eye(M);
for k = 1:K
    a_assumed(:, k) = steering_vector(opts.angles_deg(k), M, d);
    e = (randn(M, 1) + 1j * randn(M, 1)) / sqrt(2);
    e = e / norm(e) * sqrt(opts.perturb_norm2);
    a_true_pert(:, k) = a_assumed(:, k) + e;
    R = R + db2pow(opts.powers_dB(k)) * (a_true_pert(:, k) * a_true_pert(:, k)');
end

n_theta = numel(opts.theta_scan);
scb_dB = nan(n_theta, 1);
rcb_dB = nan(n_theta, numel(opts.eps_list));
das_dB = nan(n_theta, 1);

for ti = 1:n_theta
    theta = opts.theta_scan(ti);
    a_bar = steering_vector(theta, M, d);

    [p_scb, ~] = scb_power(R, a_bar);
    scb_dB(ti) = pow2db(real(p_scb));

    for ei = 1:numel(opts.eps_list)
        [~, ~, ~, info] = rcb_lagrange(R, a_bar, opts.eps_list(ei), M);
        rcb_dB(ti, ei) = pow2db(real(info.sigma2_hat));
    end

    w_das = a_bar / M;
    das_dB(ti) = pow2db(real(w_das' * R * w_das));
end

csv_path = fullfile(opts.output_dir, 'fig6_imaging.csv');
fid = fopen(csv_path, 'w');
fprintf(fid, 'theta_deg,scb_dB,das_dB');
for ei = 1:numel(opts.eps_list)
    fprintf(fid, ',rcb_eps%.3g_dB', opts.eps_list(ei));
end
fprintf(fid, '\n');
for ti = 1:n_theta
    fprintf(fid, '%.4f,%.6f,%.6f', opts.theta_scan(ti), scb_dB(ti), das_dB(ti));
    for ei = 1:numel(opts.eps_list)
        fprintf(fid, ',%.6f', rcb_dB(ti, ei));
    end
    fprintf(fid, '\n');
end
fclose(fid);

% 保存真实信号点与扰动信息
out = struct();
out.opts = opts;
out.a_assumed = a_assumed;
out.a_true_pert = a_true_pert;
out.perturb_norm2 = zeros(1, K);
for k = 1:K
    out.perturb_norm2(k) = norm(a_true_pert(:, k) - a_assumed(:, k))^2;
end
out.theta_scan = opts.theta_scan;
out.scb_dB = scb_dB;
out.das_dB = das_dB;
out.rcb_dB = rcb_dB;
out.eps_list = opts.eps_list;
out.true_points = [opts.angles_deg(:), opts.powers_dB(:)];
save(fullfile(opts.output_dir, 'fig6_imaging.mat'), 'out');

fprintf('Perturbation norm^2: %s\n', mat2str(out.perturb_norm2, 4));
fprintf('RCB peaks within +/-2 deg of each true angle (eps=%.2f):\n', opts.eps_list(end));
for k = 1:K
    win = abs(opts.theta_scan - opts.angles_deg(k)) <= 2;
    idx_win = find(win);
    [~, j] = max(rcb_dB(idx_win, end));
    idx = idx_win(j);
    fprintf('  true theta=%g power=%g dB; RCB peak at %.1f deg, %.2f dB\n', ...
        opts.angles_deg(k), opts.powers_dB(k), ...
        opts.theta_scan(idx), rcb_dB(idx, end));
end
fprintf('Saved %s\n', csv_path);
end
