function out = run_tsp_fig5(opts)
% RUN_TSP_FIG5  复现 TSP 2003 Fig. 5：固定对角加载 vs RCB
%   out = run_tsp_fig5(opts)
%
%   论文参数：与 Fig. 4(d) 相同（M=10, theta_soi=10°, K=2 干扰 60°/80°,
%   干扰 20 dB, Delta=2°, eps=4.5, eps0=3.2460），假设 R 已知。
%     (a,c,e): 噪声固定 0 dB，SOI 功率 = SNR（-10..20 dB）
%     (b,d,f): SOI 固定 10 dB，噪声功率 = 10 - SNR（SNR -10..20 dB）
%   固定对角加载量 = 10 * 噪声功率。
%   输出：对角加载量、SINR（dB）、SOI 功率估计（dB）。

if nargin < 1 || isempty(opts), opts = struct(); end
if ~isfield(opts, 'M'), opts.M = 10; end
if ~isfield(opts, 'd_over_lambda'), opts.d_over_lambda = 0.5; end
if ~isfield(opts, 'theta_soi'), opts.theta_soi = 10; end
if ~isfield(opts, 'intf_theta'), opts.intf_theta = [60, 80]; end
if ~isfield(opts, 'intf_power_dB'), opts.intf_power_dB = 20; end
if ~isfield(opts, 'delta_deg'), opts.delta_deg = 2; end
if ~isfield(opts, 'epsilon'), opts.epsilon = 4.5; end
if ~isfield(opts, 'snr_grid'), opts.snr_grid = linspace(-10, 20, 10); end
if ~isfield(opts, 'output_dir'), opts.output_dir = fullfile('results', 'tsp'); end

if ~exist(opts.output_dir, 'dir'), mkdir(opts.output_dir); end

M = opts.M;
d = opts.d_over_lambda;
a_true = steering_vector(opts.theta_soi, M, d);
a_bar = steering_vector(opts.theta_soi + opts.delta_deg, M, d);
eps0 = norm(a_true - a_bar)^2;

modes = {'soi_sweep', 'noise_sweep'};
rows = {};
out = struct();
out.opts = opts;
out.epsilon0 = eps0;
out.records = [];

for mi = 1:numel(modes)
    mode = modes{mi};
    for si = 1:numel(opts.snr_grid)
        snr_dB = opts.snr_grid(si);
        if strcmp(mode, 'soi_sweep')
            soi_power_dB = snr_dB;
            noise_power_dB = 0;
        else
            soi_power_dB = 10;
            noise_power_dB = 10 - snr_dB;
        end

        R = generate_covariance(M, d, opts.theta_soi, soi_power_dB, ...
            opts.intf_theta, opts.intf_power_dB, noise_power_dB);
        sigma2_soi = db2pow(soi_power_dB);
        sigma2_noise = db2pow(noise_power_dB);
        % 干扰 + 噪声协方差（SINR 分母，式 (34)）
        R_in = R - sigma2_soi * (a_true * a_true');

        % RCB
        [~, ~, mu_rcb, info_rcb] = rcb_lagrange(R, a_bar, opts.epsilon, M);
        sigma2_rcb = info_rcb.sigma2_hat;
        a_raw = info_rcb.a_hat_raw;
        w_rcb = R \ a_raw;
        w_rcb = w_rcb / (a_raw' * w_rcb);
        sinr_rcb = sigma2_soi * abs(w_rcb' * a_true)^2 / real(w_rcb' * R_in * w_rcb);

        % 固定对角加载：beta = 10 * noise power
        beta = 10 * sigma2_noise;
        R_dl = R + beta * eye(M);
        w_dl = R_dl \ a_bar;
        w_dl = w_dl / (a_bar' * w_dl);
        % 固定对角加载的功率估计用加载权重的实际输出功率 w' R w
        sigma2_dl = real(w_dl' * R * w_dl);
        sinr_dl = sigma2_soi * abs(w_dl' * a_true)^2 / real(w_dl' * R_in * w_dl);

        rec = struct();
        rec.mode = mode;
        rec.snr_dB = snr_dB;
        rec.soi_power_dB = soi_power_dB;
        rec.noise_power_dB = noise_power_dB;
        rec.rcb_loading = mu_rcb;
        rec.fixed_loading = beta;
        rec.rcb_sinr_dB = pow2db(real(sinr_rcb));
        rec.fixed_sinr_dB = pow2db(real(sinr_dl));
        rec.rcb_power_dB = pow2db(real(sigma2_rcb));
        rec.fixed_power_dB = pow2db(real(sigma2_dl));
        rec.rcb_converged = info_rcb.converged;
        out.records = [out.records, rec];

        rows(end+1, :) = {mode, snr_dB, soi_power_dB, noise_power_dB, ...
            rec.rcb_loading, rec.fixed_loading, ...
            rec.rcb_sinr_dB, rec.fixed_sinr_dB, ...
            rec.rcb_power_dB, rec.fixed_power_dB}; %#ok<AGROW>

        fprintf('%s SNR=%6.2f dB: loading RCB=%.2f fixed=%.2f, SINR RCB=%.2f fixed=%.2f dB, power RCB=%.2f fixed=%.2f dB\n', ...
            mode, snr_dB, rec.rcb_loading, rec.fixed_loading, ...
            rec.rcb_sinr_dB, rec.fixed_sinr_dB, rec.rcb_power_dB, rec.fixed_power_dB);
    end
end

csv_path = fullfile(opts.output_dir, 'fig5_diagonal_loading.csv');
fid = fopen(csv_path, 'w');
fprintf(fid, ['mode,snr_dB,soi_power_dB,noise_power_dB,' ...
    'rcb_loading,fixed_loading,rcb_sinr_dB,fixed_sinr_dB,' ...
    'rcb_power_dB,fixed_power_dB\n']);
for i = 1:size(rows, 1)
    fprintf(fid, '%s,%.6f,%.6f,%.6f,%.10g,%.10g,%.6f,%.6f,%.6f,%.6f\n', rows{i, :});
end
fclose(fid);
save(fullfile(opts.output_dir, 'fig5_diagonal_loading.mat'), 'out');
fprintf('Saved %s\n', csv_path);
end
