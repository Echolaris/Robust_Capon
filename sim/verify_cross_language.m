function report = verify_cross_language(python_bin)
% VERIFY_CROSS_LANGUAGE  比较 MATLAB 与 Python 两套 RCB 实现的数值结果。
%   report = verify_cross_language(python_bin)
%
%   python_bin 可选，默认取环境变量 PYTHON，否则用 python3。
%   测试样例写入系统临时目录，结果保存在 results/cross_language/。

if nargin < 1 || isempty(python_bin)
    python_bin = getenv('PYTHON');
    if isempty(python_bin)
        python_bin = 'python3';
    end
end

addpath('core', 'sim', 'utils');
params = config();
M = params.M;
d = params.d_over_lambda;

out_dir = fullfile(params.results_dir, 'cross_language');
if ~exist(out_dir, 'dir')
    mkdir(out_dir);
end

% 测试样例：{delta_deg, epsilon_factor}
cases = {
    0.2, 1.5;
    0.2, 0.5;
    0.0, 0.2;   % delta=0 时用绝对 epsilon
};

py_script = fullfile(pwd, 'sim', 'cross_language_eval.py');
report = struct('case', {}, 'sigma2_rel_err', {}, 'mu_rel_err', {}, 'a_hat_rel_err', {}, 'passed', {});
all_passed = true;

for ci = 1:size(cases, 1)
    delta = cases{ci, 1};
    ef = cases{ci, 2};

    R = generate_covariance(M, d, params.theta_soi, params.soi_power_dB, ...
        params.all_intf_DOAs(1:3), params.intf_power_dB, params.noise_power_dB);
    a_true = steering_vector(params.theta_soi, M, d);
    a_bar = steering_vector(params.theta_soi + delta, M, d);
    epsilon0 = norm(a_true - a_bar)^2;
    if delta == 0
        epsilon = ef;
    else
        epsilon = ef * epsilon0;
    end

    % MATLAB 结果
    [a_hat, ~, mu_opt, info] = rcb_lagrange(R, a_bar, epsilon, M);
    sigma2_hat = info.sigma2_hat;

    % 写 JSON 输入
    case_path = fullfile(tempdir, sprintf('rcb_case_%d.json', ci));
    out_path = fullfile(tempdir, sprintf('rcb_out_%d.json', ci));
    case_struct = struct( ...
        'M', M, ...
        'epsilon', epsilon, ...
        'R_re', real(R), 'R_im', imag(R), ...
        'a_bar_re', real(a_bar), 'a_bar_im', imag(a_bar));
    fid = fopen(case_path, 'w');
    fwrite(fid, jsonencode(case_struct), 'char');
    fclose(fid);

    % 调 Python
    cmd = sprintf('"%s" "%s" --case "%s" --out "%s"', python_bin, py_script, case_path, out_path);
    [status, cmdout] = system(cmd);
    if status ~= 0
        error('Python 调用失败：%s\n%s', cmd, cmdout);
    end
    py = jsondecode(fileread(out_path));
    a_py = py.a_hat_re + 1j * py.a_hat_im;
    sigma2_py = py.sigma2_hat;
    mu_py = py.mu_opt;

    % 相对误差
    sigma2_rel_err = abs(sigma2_hat - sigma2_py) / max(abs(sigma2_hat), eps);
    mu_rel_err = abs(mu_opt - mu_py) / max(abs(mu_opt), eps);
    a_hat_rel_err = norm(a_hat - a_py) / max(norm(a_hat), eps);

    passed = (sigma2_rel_err < 1e-6) && (mu_rel_err < 1e-4) && (a_hat_rel_err < 1e-6);
    all_passed = all_passed && passed;

    fprintf('Case %d (delta=%.1f, eps_factor=%.2f, eps=%.6g):\n', ci, delta, ef, epsilon);
    fprintf('  sigma2: MATLAB=%.10g, Python=%.10g, rel_err=%.2e\n', sigma2_hat, sigma2_py, sigma2_rel_err);
    fprintf('  mu_opt: MATLAB=%.10g, Python=%.10g, rel_err=%.2e\n', mu_opt, mu_py, mu_rel_err);
    fprintf('  a_hat:  rel_err=%.2e\n', a_hat_rel_err);
    fprintf('  %s\n', ternary(passed, 'PASSED', 'FAILED'));

    rec = struct();
    rec.case = sprintf('delta=%.1f,eps_factor=%.2f', delta, ef);
    rec.sigma2_rel_err = sigma2_rel_err;
    rec.mu_rel_err = mu_rel_err;
    rec.a_hat_rel_err = a_hat_rel_err;
    rec.passed = passed;
    report(end+1) = rec; %#ok<AGROW>
end

if ~all_passed
    error('Cross-language verification failed.');
end
fprintf('\nAll cross-language checks PASSED.\n');

save(fullfile(out_dir, 'cross_language_report.mat'), 'report');
end

function s = ternary(cond, a, b)
if cond
    s = a;
else
    s = b;
end
end
