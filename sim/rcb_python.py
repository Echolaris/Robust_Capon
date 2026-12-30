#!/usr/bin/env python3
"""Python 端 RCB 核心实现，供交叉验证与算法对比脚本共用。"""

import numpy as np


def steering_vector(theta_deg, M, d_over_lambda=0.5):
    n = np.arange(M)
    return np.exp(-1j * 2 * np.pi * d_over_lambda
                  * np.sin(np.deg2rad(theta_deg)) * n)


def db2pow(x):
    return 10.0 ** (x / 10.0)


def pow2db(x):
    return 10.0 * np.log10(np.maximum(x, 1e-30))


def generate_covariance(M, d_over_lambda, theta_soi, soi_power_dB,
                        theta_intf, intf_power_dB, noise_power_dB):
    sigma2_soi = db2pow(soi_power_dB)
    sigma2_intf = db2pow(intf_power_dB)
    sigma2_noise = db2pow(noise_power_dB)

    a0 = steering_vector(theta_soi, M, d_over_lambda)
    R = sigma2_soi * np.outer(a0, a0.conj())
    for th in np.atleast_1d(theta_intf):
        ak = steering_vector(th, M, d_over_lambda)
        R = R + sigma2_intf * np.outer(ak, ak.conj())
    return R + sigma2_noise * np.eye(M)


def scb_power(R, a):
    R_inv_a = np.linalg.solve(R, a)
    return 1.0 / np.real(a.conj() @ R_inv_a)


def scaling_correction(a_hat_raw, sigma2_tilde, M):
    norm_a = np.linalg.norm(a_hat_raw)
    a_hat = np.sqrt(M) * a_hat_raw / norm_a
    sigma2_hat = sigma2_tilde * norm_a ** 2 / M
    return a_hat, sigma2_hat


def rcb_lagrange(R, a_bar, epsilon, M=None, tol=1e-10, max_iter=1000):
    """与 core/rcb_lagrange.m 对齐：返回 a_hat, sigma2_tilde, mu_opt, info。

    info 中 sigma2_hat 为缩放校正后的功率；mu_opt 对应 MATLAB 代码中的 mu（论文 lambda 的倒数）。
    """
    if M is None:
        M = R.shape[0]
    a_bar = np.asarray(a_bar)
    epsilon = float(epsilon)

    if epsilon == 0:
        sigma2_tilde = scb_power(R, a_bar)
        a_hat, sigma2_hat = scaling_correction(a_bar, sigma2_tilde, M)
        return a_hat, sigma2_tilde, 0.0, {
            'a_hat_raw': a_bar, 'sigma2_hat': sigma2_hat,
            'sigma2_tilde': sigma2_tilde, 'mu_opt': 0.0,
            'norm_a_hat': np.linalg.norm(a_bar), 'converged': True,
        }

    a_bar_norm2 = float(np.real(a_bar.conj() @ a_bar))
    if epsilon >= a_bar_norm2 - 1e-12:
        raise ValueError('epsilon must be smaller than ||a_bar||^2')

    d, V = np.linalg.eigh(R)
    d = np.real(d)
    d[d < 0] = 0.0
    z = V.conj().T @ a_bar
    z_abs2 = np.abs(z) ** 2

    def g(mu):
        return float(np.sum(z_abs2 * (mu / (d + mu)) ** 2))

    null_proj = float(np.sum(z_abs2[d == 0]))
    if epsilon < null_proj - 1e-12:
        raise ValueError('no solution: epsilon smaller than null-space projection')

    mu_high = 1.0
    while g(mu_high) < epsilon:
        mu_high *= 2.0
        if mu_high > 1e15:
            raise RuntimeError('failed to bracket g(mu) = epsilon')

    mu_low = 0.0
    converged = False
    for _ in range(max_iter):
        mu_mid = (mu_low + mu_high) / 2.0
        if abs(g(mu_mid) - epsilon) < tol:
            converged = True
            break
        if g(mu_mid) < epsilon:
            mu_low = mu_mid
        else:
            mu_high = mu_mid

    mu_opt = (mu_low + mu_high) / 2.0
    x = z * d / (d + mu_opt)
    a_raw = V @ x
    terms = np.zeros_like(d)
    nz = d > 0
    terms[nz] = np.abs(x[nz]) ** 2 / d[nz]
    sigma2_tilde = 1.0 / float(np.real(np.sum(terms)))
    a_hat, sigma2_hat = scaling_correction(a_raw, sigma2_tilde, M)

    info = {
        'a_hat_raw': a_raw, 'sigma2_hat': sigma2_hat,
        'sigma2_tilde': sigma2_tilde, 'mu_opt': mu_opt,
        'constraint_val': g(mu_opt), 'converged': converged,
    }
    return a_hat, sigma2_tilde, mu_opt, info


def rcb_power(R, a_bar, epsilon, M, return_extra=False):
    """保留原 compare_algorithms.py 的返回格式。"""
    if epsilon <= 0:
        return scb_power(R, a_bar), None, None, a_bar
    a_hat, _, mu_opt, info = rcb_lagrange(R, a_bar, epsilon, M)
    if return_extra:
        return info['sigma2_hat'], mu_opt, epsilon, a_hat
    return info['sigma2_hat'], None, None, a_hat
