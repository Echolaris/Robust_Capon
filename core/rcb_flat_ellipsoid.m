function [a_hat, sigma2_hat, lambda_opt, info] = rcb_flat_ellipsoid(R, a_bar, B, M)
% RCB_FLAT_ELLIPSOID  平坦椭球不确定集下的 RCB（论文式 (37)-(55)）
%   min_a  a' * R^{-1} * a
%   s.t.   a = B * u + a_bar,  ||u|| <= 1
%
%   其中 B 为 M x L 列满秩矩阵（L < M）。通过 u 的低维表示把问题化为
%   L 维球形约束：
%     R_tilde = B' * R^{-1} * B,   a_tilde = B' * R^{-1} * a_bar
%     u(lambda) = -(R_tilde + lambda I)^{-1} a_tilde
%   lambda = 0（若 ||R_tilde^{-1} a_tilde|| <= 1），否则二分求解
%     sum_l |z_l|^2 / (gamma_l + lambda)^2 = 1
%
%   输入：
%     R     - (M x M) Hermitian 正定协方差矩阵
%     a_bar - (M x 1) 名义导向矢量
%     B     - (M x L) 列满秩矩阵（L <= M）
%     M     - 阵元数（用于缩放校正，缺省为 size(R,1)）
%   输出：
%     a_hat, sigma2_hat, lambda_opt, info

if nargin < 4
    M = size(R, 1);
end

Rinv = pinv(R);
R_tilde = B' * Rinv * B;
R_tilde = (R_tilde + R_tilde') / 2;
a_tilde = B' * Rinv * a_bar;

% 论文式 (45)：排除平凡解 a = 0
u_triv = -pinv(B) * a_bar;
% 式 (43) 要求 -a_bar 位于 B 的值域内。
reachable = norm(B*u_triv + a_bar) <= 1e-12 * norm(a_bar);
if reachable && norm(u_triv)^2 <= 1 + 1e-12
    error('rcb_flat_ellipsoid:trivialSolution', ...
        ['||B^+ a_bar||^2 = %.6g <= 1; the flat ellipsoid contains the ' ...
         'origin and the RCB problem has the trivial solution a = 0 ' ...
         '(paper Eq. (45)).'], norm(u_triv)^2);
end

[U, D] = eig(R_tilde);
gamma = real(diag(D));
gamma(gamma < 0) = 0;
z = U' * a_tilde;
z_abs2 = abs(z).^2;

u0 = -pinv(R_tilde) * a_tilde;
if norm(u0) <= 1
    u_opt = u0;
    lambda_opt = 0;
    converged = true;
else
    g = @(lam) sum(z_abs2 ./ (gamma + lam).^2);

    lam_high = 1;
    while g(lam_high) > 1
        lam_high = lam_high * 2;
        if lam_high > 1e15
            error('rcb_flat_ellipsoid:noUpperBound', ...
                'Failed to bracket g(lambda) = 1 below lambda = 1e15.');
        end
    end

    lam_low = 0;
    tol = 1e-12;
    max_iter = 1000;
    converged = false;
    for iter = 1:max_iter
        lam_mid = (lam_low + lam_high) / 2;
        g_mid = g(lam_mid);
        if abs(g_mid - 1) < tol
            converged = true;
            break;
        end
        if g_mid > 1
            lam_low = lam_mid;
        else
            lam_high = lam_mid;
        end
    end
    if ~converged
        warning('Bisection did not converge after %d iterations', max_iter);
    end
    lambda_opt = (lam_low + lam_high) / 2;
    u_opt = -U * (z ./ (gamma + lambda_opt));
end

a_raw = a_bar + B * u_opt;
sigma2_tilde = 1 / real(a_raw' * Rinv * a_raw);
[a_hat, sigma2_hat] = scaling_correction(a_raw, sigma2_tilde, M);

info = struct();
info.a_hat_raw = a_raw;
info.sigma2_tilde = sigma2_tilde;
info.sigma2_hat = sigma2_hat;
info.lambda_opt = lambda_opt;
info.u_opt = u_opt;
info.converged = converged;
info.constraint_val = norm(u_opt)^2;
info.norm_B_pinv_a_bar2 = norm(u_triv)^2;
end
