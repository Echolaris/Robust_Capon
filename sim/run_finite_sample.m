function summary = run_finite_sample(params, opts)
% RUN_FINITE_SAMPLE  有限快拍蒙特卡洛实验：比较 SCB 与 RCB 的 SOI 功率估计。
%   summary = run_finite_sample(params, opts)
%
%   对每个干扰数 K、快拍数 L，重复 trials 次生成复高斯快拍并构造样本协方差
%   R_hat = (1/L) * sum(x_l x_l')，统计 SCB（失配/真实导向矢量）和 RCB 的
%   功率估计均值与标准差，同时给出理论协方差下的参考值。
%
%   输入：
%     params - config() 返回的结构体
%     opts   - 可选参数结构体，字段缺省时使用下面的默认值
%   输出：
%     summary - 汇总结果结构体，并写入 opts.output_dir/summary.csv

if nargin < 1 || isempty(params)
    params = config();
end
if nargin < 2 || isempty(opts)
    opts = struct();
end

% 默认参数：与 config() 的仿真设置保持一致，只增加快拍与蒙特卡洛维度
if ~isfield(opts, 'K_list'),           opts.K_list = [1, 3, 8]; end
if ~isfield(opts, 'snapshots'),        opts.snapshots = [10, 20, 50, 100, 200]; end
if ~isfield(opts, 'trials'),           opts.trials = 200; end
if ~isfield(opts, 'delta_deg'),        opts.delta_deg = 0.2; end
if ~isfield(opts, 'epsilon_factors'),  opts.epsilon_factors = [0.5, 1.5]; end
if ~isfield(opts, 'seed'),             opts.seed = 20261230; end
if ~isfield(opts, 'seeds'),            opts.seeds = []; end
if ~isfield(opts, 'output_dir'),       opts.output_dir = fullfile(params.results_dir, 'finite_sample'); end

if ~exist(opts.output_dir, 'dir')
    mkdir(opts.output_dir);
end

M = params.M;
d = params.d_over_lambda;
delta = opts.delta_deg;
eps_factors = opts.epsilon_factors;
n_eps = numel(eps_factors);

% 固定随机种子，保证结果可复现；若给出 opts.seeds，则按多个种子重复试验
use_seeds = ~isempty(opts.seeds);
if use_seeds
    seed_list = opts.seeds;
else
    seed_list = opts.seed;
    rng(opts.seed, 'twister');
end

rows = {};
recs = {};
summary = struct();
summary.opts = opts;
summary.params = params;

fprintf('=== Finite-sample Monte Carlo ===\n');
if use_seeds
    fprintf('M=%d, delta=%.2f deg, trials=%d x %d seeds\n', M, delta, opts.trials, numel(seed_list));
else
    fprintf('M=%d, delta=%.2f deg, trials=%d, seed=%d\n', M, delta, opts.trials, opts.seed);
end
fprintf('K_list=%s, snapshots=%s, epsilon_factors=%s\n', ...
    mat2str(opts.K_list), mat2str(opts.snapshots), mat2str(eps_factors));

for ki = 1:numel(opts.K_list)
    K = opts.K_list(ki);
    theta_intf = params.all_intf_DOAs(1:K);

    % 理论协方差矩阵与导向矢量
    R = generate_covariance(M, d, params.theta_soi, params.soi_power_dB, ...
        theta_intf, params.intf_power_dB, params.noise_power_dB);
    a_true = steering_vector(params.theta_soi, M, d);
    a_bar = steering_vector(params.theta_soi + delta, M, d);
    epsilon0 = norm(a_true - a_bar)^2;
    eps_vec = eps_factors * epsilon0;

    % 理论协方差下的参考值（无采样噪声）
    [scb_theory, ~] = scb_power(R, a_bar);
    scb_true_theory = scb_power(R, a_true);
    rcb_theory = zeros(1, n_eps);
    for ei = 1:n_eps
        [~, ~, ~, info] = rcb_lagrange(R, a_bar, eps_vec(ei), M);
        rcb_theory(ei) = pow2db(real(info.sigma2_hat));
    end

    % 复高斯快拍的平方根因子：R = Lc * Lc'
    Lc = chol(R, 'lower');

    for li = 1:numel(opts.snapshots)
        L = opts.snapshots(li);

        n_total = opts.trials * numel(seed_list);
        scb_bar_db = nan(n_total, 1);
        scb_true_db = nan(n_total, 1);
        rcb_db = nan(n_total, n_eps);
        n_fail = 0;
        idx = 0;

        for si = 1:numel(seed_list)
            if use_seeds
                rng(seed_list(si), 'twister');
            end
            for t = 1:opts.trials
                idx = idx + 1;
                % 生成 L 个复高斯快拍，均值为 0，协方差为 R
                Z = (randn(M, L) + 1j * randn(M, L)) / sqrt(2);
                X = Lc * Z;
                R_hat = (X * X') / L;
                R_hat = (R_hat + R_hat') / 2;

                [p_scb, ~] = scb_power(R_hat, a_bar);
                p_scb_true = scb_power(R_hat, a_true);
                scb_bar_db(idx) = pow2db(real(p_scb));
                scb_true_db(idx) = pow2db(real(p_scb_true));

                for ei = 1:n_eps
                    try
                        [~, ~, ~, info] = rcb_lagrange(R_hat, a_bar, eps_vec(ei), M);
                        rcb_db(idx, ei) = pow2db(real(info.sigma2_hat));
                    catch
                        n_fail = n_fail + 1;
                        rcb_db(idx, ei) = NaN;
                    end
                end
            end
        end

        rec = struct();
        rec.K = K;
        rec.snapshots = L;
        rec.trials = n_total;
        rec.n_seeds = numel(seed_list);
        rec.seeds = seed_list;
        rec.n_fail = n_fail;
        rec.delta_deg = delta;
        rec.epsilon0 = epsilon0;
        rec.epsilon_factors = eps_factors;
        rec.scb_theory_dB = pow2db(real(scb_theory));
        rec.scb_true_theory_dB = pow2db(real(scb_true_theory));
        rec.rcb_theory_dB = rcb_theory;
        rec.scb_mismatch_mean_dB = mean(scb_bar_db, 'omitnan');
        rec.scb_mismatch_std_dB = std(scb_bar_db, 'omitnan');
        rec.scb_true_mean_dB = mean(scb_true_db, 'omitnan');
        rec.scb_true_std_dB = std(scb_true_db, 'omitnan');
        rec.rcb_mean_dB = mean(rcb_db, 1, 'omitnan');
        rec.rcb_std_dB = std(rcb_db, 0, 1, 'omitnan');
        rec.scb_mismatch_ci95 = 1.96 * rec.scb_mismatch_std_dB / sqrt(sum(~isnan(scb_bar_db)));
        rec.scb_true_ci95 = 1.96 * rec.scb_true_std_dB / sqrt(sum(~isnan(scb_true_db)));
        rec.rcb_ci95 = 1.96 * rec.rcb_std_dB ./ sqrt(sum(~isnan(rcb_db), 1));

        recs{end+1} = rec; %#ok<AGROW>

        % 写 CSV 行：每个 epsilon 因子一行
        for ei = 1:n_eps
            rows(end+1, :) = {K, L, n_total, numel(seed_list), n_fail, delta, ...
                eps_factors(ei), epsilon0, ...
                rec.scb_mismatch_mean_dB, rec.scb_mismatch_std_dB, rec.scb_mismatch_ci95, ...
                rec.scb_true_mean_dB, rec.scb_true_std_dB, rec.scb_true_ci95, ...
                rec.scb_theory_dB, rec.scb_true_theory_dB, ...
                rec.rcb_mean_dB(ei), rec.rcb_std_dB(ei), rec.rcb_ci95(ei), rec.rcb_theory_dB(ei)}; %#ok<AGROW>
        end

        fprintf('K=%d, L=%3d: SCB(bar)=%.2f±%.2f dB, SCB(true)=%.2f±%.2f dB, RCB=%.2f dB, fail=%d\n', ...
            K, L, rec.scb_mismatch_mean_dB, rec.scb_mismatch_std_dB, ...
            rec.scb_true_mean_dB, rec.scb_true_std_dB, ...
            rec.rcb_mean_dB(1), n_fail);
    end
end

summary.records = [recs{:}];

% 写汇总 CSV
csv_path = fullfile(opts.output_dir, 'summary.csv');
fid = fopen(csv_path, 'w');
fprintf(fid, ['K,snapshots,trials,n_seeds,n_fail,delta_deg,epsilon_factor,epsilon0,' ...
    'scb_mismatch_mean_dB,scb_mismatch_std_dB,scb_mismatch_ci95,' ...
    'scb_true_mean_dB,scb_true_std_dB,scb_true_ci95,' ...
    'scb_theory_dB,scb_true_theory_dB,' ...
    'rcb_mean_dB,rcb_std_dB,rcb_ci95,rcb_theory_dB\n']);
for i = 1:size(rows, 1)
    fprintf(fid, '%d,%d,%d,%d,%d,%.6g,%.6g,%.10g,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f\n', rows{i, :});
end
fclose(fid);

save(fullfile(opts.output_dir, 'summary.mat'), 'summary');
fprintf('Saved %s and %s\n', csv_path, fullfile(opts.output_dir, 'summary.mat'));
end
