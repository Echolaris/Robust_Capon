function [a_hat, sigma2_hat, mu_opt, info] = rcb_ellipsoid(R, a_bar, C, M)
% RCB_ELLIPSOID  椭球不确定集下的 RCB：min a' R^{-1} a
%   s.t. (a - a_bar)' C^{-1} (a - a_bar) <= 1
%
%   通过变量替换 b = C^{-1/2} a 化为球形约束的 RCB，再变换回原坐标。
%   当 C = epsilon * I 时与 rcb_lagrange(R, a_bar, epsilon, M) 一致。
%
%   输入：
%     R     - (M x M) Hermitian 正定协方差矩阵
%     a_bar - (M x 1) 名义导向矢量
%     C     - (M x M) Hermitian 正定不确定集矩阵
%     M     - 阵元数（用于缩放校正）
%   输出：
%     a_hat, sigma2_hat, mu_opt, info

if nargin < 4
    M = size(R, 1);
end

% C 的平方根与逆平方根
[Vc, Dc] = eig(C);
dc = real(diag(Dc));
if any(dc <= 0)
    error('C 必须正定');
end
C_half = Vc * diag(sqrt(dc)) * Vc';
C_invhalf = Vc * diag(1 ./ sqrt(dc)) * Vc';
C_half = (C_half + C_half') / 2;
C_invhalf = (C_invhalf + C_invhalf') / 2;

% 变换到球形约束：b = C^{-1/2} a, R_eff = C^{-1/2} R C^{-1/2}
R_eff = C_invhalf * R * C_invhalf;
R_eff = (R_eff + R_eff') / 2;
b_bar = C_invhalf * a_bar;

% 求解球形 RCB：||b - b_bar||^2 = 1
[Ve, De] = eig(R_eff);
d = real(diag(De));
z = Ve' * b_bar;
z_abs2 = abs(z).^2;

g = @(mu) sum(z_abs2 .* (mu ./ (d + mu)).^2);

% 论文式 (36)：要求 a_bar' C^{-1} a_bar > 1，否则不确定集包含原点，
% RCB 问题有平凡解 a = 0，功率估计无界（此时不应继续求解）。
b_bar_norm2 = real(b_bar' * b_bar);
if b_bar_norm2 <= 1 + 1e-12
    error('rcb_ellipsoid:trivialSolution', ...
        ['a_bar'' * C^{-1} * a_bar = %.6g <= 1; the ellipsoid contains the ' ...
         'origin and the RCB problem has the trivial solution a = 0 ' ...
         '(paper Eq. (36)).'], b_bar_norm2);
end

% 约束为 1，且在边界上
mu_high = 1;
while g(mu_high) < 1
    mu_high = mu_high * 2;
    if mu_high > 1e15
        error('rcb_ellipsoid:noUpperBound', ...
            'Failed to bracket g(mu) = 1 below mu = 1e15.');
    end
end
mu_low = 0;
tol = 1e-10;
max_iter = 1000;
converged = false;
for iter = 1:max_iter
    mu_mid = (mu_low + mu_high) / 2;
    g_mid = g(mu_mid);
    if abs(g_mid - 1) < tol
        converged = true;
        break;
    end
    if g_mid < 1
        mu_low = mu_mid;
    else
        mu_high = mu_mid;
    end
end
if ~converged
    warning('Bisection did not converge after %d iterations', max_iter);
end
mu_opt = (mu_low + mu_high) / 2;
x = z .* d ./ (d + mu_opt);
b_raw = Ve * x;
terms = zeros(size(d));
nz = d > 0;
terms(nz) = abs(x(nz)).^2 ./ d(nz);
sigma2_tilde = 1 / real(sum(terms));

% 变回原坐标并做缩放校正
a_raw = C_half * b_raw;
[a_hat, sigma2_hat] = scaling_correction(a_raw, sigma2_tilde, M);

info = struct();
info.a_hat_raw = a_raw;
info.b_raw = b_raw;
info.sigma2_hat = sigma2_hat;
info.sigma2_tilde = sigma2_tilde;
info.mu_opt = mu_opt;
info.converged = converged;
info.constraint_val = real((a_raw - a_bar)' * (C \ (a_raw - a_bar)));
end
