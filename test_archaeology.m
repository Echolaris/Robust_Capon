% TEST_ARCHAEOLOGY  复现考古新增验证：对角加载等价、椭球退化、约束满足。
addpath('core', 'sim', 'plot', 'utils');
if exist(fullfile('third_party', 'sedumi'), 'dir')
    addpath(genpath(fullfile('third_party', 'sedumi')));
end

fprintf('=== Archaeology Verification Tests ===\n');

params = config();
M = params.M;
d = params.d_over_lambda;

R = generate_covariance(M, d, params.theta_soi, params.soi_power_dB, ...
    params.all_intf_DOAs(1:3), params.intf_power_dB, params.noise_power_dB);
a_true = steering_vector(params.theta_soi, M, d);
a_bar = steering_vector(params.theta_soi + 0.2, M, d);
epsilon0 = norm(a_true - a_bar)^2;
epsilon = 1.5 * epsilon0;

% Test 1: RCB 权重方向等于对角加载 Capon 权重，加载量 beta = mu_opt
[a_hat, ~, mu_opt, info] = rcb_lagrange(R, a_bar, epsilon, M);
a_raw = info.a_hat_raw;
w_rcb = (R \ a_raw) / (a_raw' * (R \ a_raw));
w_dl = (R + mu_opt * eye(M)) \ a_bar;
w_dl = w_dl / (a_bar' * ((R + mu_opt * eye(M)) \ a_bar));  % 仅比较方向
cos_sim = abs(w_rcb' * w_dl) / (norm(w_rcb) * norm(w_dl));
fprintf('Test 1: diagonal loading equivalence, |cos|=%.12f, mu=%.6g\n', cos_sim, mu_opt);
assert(abs(cos_sim - 1) < 1e-10, 'RCB 权重应与对角加载权重同向');

% Test 2: C = epsilon * I 时椭球解退化为球形解
C = epsilon * eye(M);
[a_ell, sig_ell, mu_ell, info_ell] = rcb_ellipsoid(R, a_bar, C, M);
a_rel = norm(a_ell - a_hat) / norm(a_hat);
sig_rel = abs(sig_ell - info.sigma2_hat) / abs(info.sigma2_hat);
mu_rel = abs(mu_ell - mu_opt / epsilon) / max(abs(mu_opt / epsilon), eps);
fprintf('Test 2: ellipsoid C=eps*I vs sphere: a_rel=%.2e, sig_rel=%.2e, mu_rel=%.2e\n', ...
    a_rel, sig_rel, mu_rel);
assert(a_rel < 1e-8, '椭球解导向矢量应与球形解一致');
assert(sig_rel < 1e-8, '椭球解功率应与球形解一致');
assert(mu_rel < 1e-6, '椭球乘子应满足 mu_ell = mu_sphere/epsilon');

% Test 3: 一般椭球 C 的约束满足与 KKT 条件
% 取一个与 R 不同的 Hermitian 正定 C
Ac = randn(M, M) + 1j * randn(M, M);
C_gen = Ac * Ac' / M + 0.5 * eye(M);
C_gen = (C_gen + C_gen') / 2;
[a_gen, sig_gen, mu_gen, info_gen] = rcb_ellipsoid(R, a_bar, C_gen, M);
constraint_err = abs(info_gen.constraint_val - 1);
% 验证 a_raw 满足一阶条件：R^{-1} a_raw + lambda * C^{-1}(a_raw - a_bar) = 0
% 这里 lambda = 1/mu_gen（对应球形参数化下的拉格朗日乘子）
lambda_eff = 1 / mu_gen;
grad = R \ info_gen.a_hat_raw + lambda_eff * (C_gen \ (info_gen.a_hat_raw - a_bar));
grad_rel = norm(grad) / max(norm(R \ info_gen.a_hat_raw), eps);
fprintf('Test 3: general ellipsoid: constraint_err=%.2e, kkt_rel=%.2e, converged=%d\n', ...
    constraint_err, grad_rel, info_gen.converged);
assert(constraint_err < 1e-6, '椭球约束应满足');
assert(grad_rel < 1e-5, '椭球解应满足一阶最优性条件');
assert(info_gen.converged, '椭球求解应收敛');

% Test 4: 若已安装 SeDuMi，验证 SDP 与拉格朗日解一致
if exist('sedumi', 'file') == 2
    [a_sdp, ~, info_sdp] = rcb_sdp(R, a_bar, epsilon, M);
    sig_sdp = info_sdp.sigma2_hat;
    a_rel_sdp = norm(a_sdp - a_hat) / norm(a_hat);
    sig_rel_sdp = abs(sig_sdp - info.sigma2_hat) / abs(info.sigma2_hat);
    fprintf('Test 4: SDP vs Lagrange: a_rel=%.2e, sig_rel=%.2e, converged=%d\n', ...
        a_rel_sdp, sig_rel_sdp, info_sdp.converged);
    assert(a_rel_sdp < 1e-3, 'SDP 导向矢量应与拉格朗日解一致');
    assert(sig_rel_sdp < 1e-4, 'SDP 功率应与拉格朗日解一致');
    assert(info_sdp.converged, 'SDP 应收敛');
else
    fprintf('Test 4: SeDuMi not found, skipping SDP comparison.\n');
end

% Test 5: 平坦椭球 B = sqrt(epsilon) * I 退化为球形 RCB
B_iso = sqrt(epsilon) * eye(M);
[a_flat, sig_flat, lam_flat, info_flat] = rcb_flat_ellipsoid(R, a_bar, B_iso, M);
a_rel_flat = norm(a_flat - a_hat) / norm(a_hat);
sig_rel_flat = abs(sig_flat - info.sigma2_hat) / abs(info.sigma2_hat);
fprintf('Test 5: flat ellipsoid B=sqrt(eps)*I vs sphere: a_rel=%.2e, sig_rel=%.2e\n', ...
    a_rel_flat, sig_rel_flat);
assert(a_rel_flat < 1e-8, '平坦椭球退化解导向矢量应与球形解一致');
assert(sig_rel_flat < 1e-8, '平坦椭球退化解功率应与球形解一致');

% Test 6: 一般平坦椭球 B（M x 2）的约束满足与一阶条件
% 缩小 B 使无约束解落在约束外，确保约束活跃（||u||=1）
B_gen = 0.5 * [a_bar - steering_vector(params.theta_soi, M, d), ...
               a_bar - steering_vector(params.theta_soi + 4.0, M, d)];
[a_fgen, sig_fgen, lam_fgen, info_fgen] = rcb_flat_ellipsoid(R, a_bar, B_gen, M);
u_opt = info_fgen.u_opt;
% 一阶条件：R_tilde * u + a_tilde + lambda * u = 0
Rinv = R \ eye(M);
R_tilde = B_gen' * Rinv * B_gen;
a_tilde = B_gen' * Rinv * a_bar;
grad_u = R_tilde * u_opt + a_tilde + lam_fgen * u_opt;
grad_rel = norm(grad_u) / max(norm(a_tilde), eps);
fprintf('Test 6: flat ellipsoid (M x 2): ||u||^2=%.6f, kkt_rel=%.2e, lambda=%.6g, converged=%d\n', ...
    info_fgen.constraint_val, grad_rel, lam_fgen, info_fgen.converged);
assert(abs(info_fgen.constraint_val - 1) < 1e-8, '平坦椭球约束应满足 ||u||^2 = 1');
assert(grad_rel < 1e-8, '平坦椭球解应满足 u 空间一阶条件');
assert(info_fgen.converged, '平坦椭球求解应收敛');
assert(lam_fgen > 0, '该算例约束应活跃（lambda > 0）');
assert(norm(info_fgen.a_hat_raw - (a_bar + B_gen * u_opt)) < 1e-10, ...
    'a_raw 应等于 a_bar + B*u');

% Test 7: 椭球不确定集含原点时应报错（论文式 (36)）
C_bad = 100 * eye(M);  % a_bar' C^{-1} a_bar < 1
threw_ell = false;
try
    rcb_ellipsoid(R, a_bar, C_bad, M);
catch err
    threw_ell = strcmp(err.identifier, 'rcb_ellipsoid:trivialSolution');
end
assert(threw_ell, 'ellipsoid containing origin should raise trivialSolution');
fprintf('Test 7 PASSED: rcb_ellipsoid rejects ellipsoid containing origin\n');

% Test 8: 投影系数为零，但平坦椭球不经过原点。
[~, ~, ~, info_off] = rcb_flat_ellipsoid(eye(2), [0; 1], [1; 0], 2);
assert(norm(info_off.a_hat_raw - [0; 1]) < 1e-12);
fprintf('Test 8 PASSED: flat ellipsoid outside origin\n');

fprintf('\nAll archaeology tests PASSED!\n');
