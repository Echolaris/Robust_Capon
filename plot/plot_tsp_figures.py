#!/usr/bin/env python3
"""Generate TSP 2003 reproduction figures from results/tsp/*.csv."""
import csv
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

DATA_DIR = os.path.join('results', 'tsp')
OUT_DIR = os.path.join(DATA_DIR, 'figures')


def read_csv(name):
    with open(os.path.join(DATA_DIR, name), newline='') as f:
        return list(csv.DictReader(f))


def fcol(rows, key):
    return np.array([float(r[key]) if r[key] not in ('', 'NaN', 'nan') else np.nan for r in rows])


def plot_fig1_3():
    rows = read_csv('fig1_3_snapshots.csv')
    cases = [
        ('fig1', 0.0, 0.5, 'Fig. 1(a) $\\Delta=0^\\circ,\\ \\epsilon=0.5$'),
        ('fig1', 0.0, 3.5, 'Fig. 1(b) $\\Delta=0^\\circ,\\ \\epsilon=3.5$'),
        ('fig3', 2.0, 2.5, 'Fig. 3(a) $\\Delta=2^\\circ,\\ \\epsilon=2.5$'),
        ('fig3', 2.0, 4.5, 'Fig. 3(b) $\\Delta=2^\\circ,\\ \\epsilon=4.5$'),
    ]
    fig, axes = plt.subplots(2, 2, figsize=(11, 7.5), sharex=True)
    for ax, (fig_name, delta, eps, title) in zip(axes.ravel(), cases):
        sub = [r for r in rows if r['figure'] == fig_name
               and abs(float(r['delta_deg']) - delta) < 1e-9
               and abs(float(r['epsilon']) - eps) < 1e-9]
        sub.sort(key=lambda r: float(r['N']))
        N = fcol(sub, 'N')
        ax.plot(N, fcol(sub, 'scb_mean_dB'), 'o--', color='tab:blue',
                label='SCB (sample $\\hat{R}$)')
        ax.plot(N, fcol(sub, 'rcb_mean_dB'), '^--', color='tab:red',
                label='RCB (sample $\\hat{R}$)')
        ax.axhline(float(sub[0]['scb_theory_dB']), color='tab:blue',
                   linestyle=':', linewidth=1.2, label='SCB (theory $R$)')
        ax.axhline(float(sub[0]['rcb_theory_dB']), color='tab:red',
                   linestyle='-', linewidth=1.2, label='RCB (theory $R$)')
        ax.set_title(title)
        ax.set_xlabel('Number of snapshots $N$')
        ax.set_ylabel('SOI power estimate (dB)')
        ax.set_ylim([-12, 12])
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=7, loc='lower right')
    fig.suptitle('TSP 2003 Fig. 1 / Fig. 3: sample-covariance power vs snapshots', y=1.01)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, 'fig1_3_snapshots.png'), dpi=180,
                bbox_inches='tight')
    plt.close(fig)


def plot_fig5():
    rows = read_csv('fig5_diagonal_loading.csv')
    fig, axes = plt.subplots(2, 3, figsize=(13, 7.5))
    for ri, mode in enumerate(['soi_sweep', 'noise_sweep']):
        sub = [r for r in rows if r['mode'] == mode]
        sub.sort(key=lambda r: float(r['snr_dB']))
        snr = fcol(sub, 'snr_dB')
        ax = axes[ri, 0]
        ax.plot(snr, fcol(sub, 'rcb_loading'), '^-', label='RCB')
        ax.plot(snr, fcol(sub, 'fixed_loading'), 'o--',
                label='Fixed diagonal loading')
        ax.set_yscale('log')
        ax.set_ylabel('Diagonal loading level')
        ax.set_title('(a)' if ri == 0 else '(b)')
        ax.legend(fontsize=8)
        ax.grid(True, alpha=0.3)

        ax = axes[ri, 1]
        ax.plot(snr, fcol(sub, 'rcb_sinr_dB'), '^-', label='RCB')
        ax.plot(snr, fcol(sub, 'fixed_sinr_dB'), 'o--',
                label='Fixed diagonal loading')
        ax.set_ylabel('SINR (dB)')
        ax.set_title('(c)' if ri == 0 else '(d)')
        ax.legend(fontsize=8)
        ax.grid(True, alpha=0.3)

        ax = axes[ri, 2]
        ax.plot(snr, fcol(sub, 'soi_power_dB'), 'k-', linewidth=1.2,
                label='SOI power')
        ax.plot(snr, fcol(sub, 'rcb_power_dB'), '^-', label='RCB')
        ax.plot(snr, fcol(sub, 'fixed_power_dB'), 'o--',
                label='Fixed diagonal loading')
        ax.set_xlabel('SNR (dB)')
        ax.set_ylabel('SOI power estimate (dB)')
        ax.set_title('(e)' if ri == 0 else '(f)')
        ax.legend(fontsize=8)
        ax.grid(True, alpha=0.3)
    fig.suptitle('TSP 2003 Fig. 5: fixed diagonal loading vs RCB '
                 '($\\epsilon=4.5,\\ \\epsilon_0=3.2460,\\ \\Delta=2^\\circ$)',
                 y=1.01)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, 'fig5_diagonal_loading.png'), dpi=180,
                bbox_inches='tight')
    plt.close(fig)


def plot_fig6():
    rows = read_csv('fig6_imaging.csv')
    theta = fcol(rows, 'theta_deg')
    eps_cols = [c for c in rows[0].keys() if c.startswith('rcb_eps')]
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8), sharey=True)
    for ax, eps_col in zip(axes, eps_cols):
        ax.plot(theta, fcol(rows, 'das_dB'), '--', color='tab:green',
                label='Delay-and-sum')
        ax.plot(theta, fcol(rows, 'scb_dB'), '-.', color='tab:blue', label='SCB')
        ax.plot(theta, fcol(rows, eps_col), '-', color='tab:red', label='RCB')
        true_theta = [-35, -15, 0, 10, 40]
        true_power = [30, 15, 40, 35, 20]
        ax.plot(true_theta, true_power, 'ko', markerfacecolor='none',
                markersize=7, label='True signals')
        ax.set_xlabel('Steering direction $\\theta$ (degrees)')
        ax.set_ylabel('SOI power estimate (dB)')
        ax.set_title(eps_col.replace('rcb_', '').replace('_dB', ''))
        ax.set_xlim([-60, 60])
        ax.set_ylim([-12, 45])
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=8, loc='upper left')
    fig.suptitle('TSP 2003 Fig. 6: five-signal imaging example '
                 '($\\epsilon_0=0.05$)', y=1.02)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, 'fig6_imaging.png'), dpi=180,
                bbox_inches='tight')
    plt.close(fig)


def plot_fig7():
    rows = read_csv('fig7_ellipsoid_k.csv')
    deltas = sorted({float(r['delta_flat_deg']) for r in rows})
    fig, axes = plt.subplots(1, len(deltas), figsize=(11, 4.5), sharey=True)
    for ax, delta in zip(np.atleast_1d(axes), deltas):
        sub = [r for r in rows if abs(float(r['delta_flat_deg']) - delta) < 1e-9]
        sub.sort(key=lambda r: float(r['K']))
        K = fcol(sub, 'K')
        ax.plot(K, fcol(sub, 'scb_dB'), 'o--', color='tab:blue', label='SCB')
        ax.plot(K, fcol(sub, 'flat_dB'), '^-', color='tab:red',
                label='RCB (flat ellipsoid)')
        ax.plot(K, fcol(sub, 'sphere_dB'), 's--', color='tab:green',
                label='RCB (sphere)')
        ax.set_xlabel('Number of interferences $K$')
        ax.set_ylabel('SOI power estimate (dB)')
        ax.set_title(f'$\\delta={delta:g}^\\circ$')
        ax.set_ylim([0, 25])
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=8, loc='center right')
    fig.suptitle('TSP 2003 Fig. 7: flat ellipsoidal vs spherical RCB '
                 '($\\Delta=2^\\circ,\\ \\epsilon_0=3.1349$)', y=1.02)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, 'fig7_ellipsoid_k.png'), dpi=180,
                bbox_inches='tight')
    plt.close(fig)


def plot_fig8():
    rows = read_csv('fig8_beampatterns.csv')
    cases = [(1, 'theory', 'K=1, $R$'), (1, 'sample', 'K=1, $\\hat{R}$ ($N=10$)'),
             (8, 'theory', 'K=8, $R$'), (8, 'sample', 'K=8, $\\hat{R}$ ($N=10$)')]
    fig, axes = plt.subplots(2, 2, figsize=(12, 7.5), sharex=True, sharey=True)
    for ax, (K, cov, title) in zip(axes.ravel(), cases):
        sub = [r for r in rows if int(r['K']) == K and r['cov'] == cov]
        sub.sort(key=lambda r: float(r['theta_deg']))
        theta = fcol(sub, 'theta_deg')
        ax.plot(theta, fcol(sub, 'scb_dB'), '-.', color='tab:blue', label='SCB')
        ax.plot(theta, fcol(sub, 'flat_dB'), '--', color='tab:red',
                label='RCB (flat ellipsoid)')
        ax.plot(theta, fcol(sub, 'sphere_dB'), '-', color='tab:green',
                label='RCB (sphere)')
        ax.set_title(title)
        ax.set_xlim([-90, 90])
        ax.set_ylim([-100, 40])
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=7, loc='lower left')
        ax.set_xlabel('$\\theta$ (degrees)')
        ax.set_ylabel('Array beampattern (dB)')
    fig.suptitle('TSP 2003 Fig. 8: beampatterns, $\\delta=2.4^\\circ$', y=1.01)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, 'fig8_beampatterns.png'), dpi=180,
                bbox_inches='tight')
    plt.close(fig)


def plot_fig9():
    rows = read_csv('fig9_snapshots.csv')
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5), sharey=True)
    for ax, K in zip(axes, [1, 8]):
        sub = [r for r in rows if int(r['K']) == K]
        sub.sort(key=lambda r: float(r['N']))
        N = fcol(sub, 'N')
        ax.plot(N, fcol(sub, 'scb_mean_dB'), 'o--', color='tab:blue', label='SCB')
        ax.plot(N, fcol(sub, 'flat_mean_dB'), '^-', color='tab:red',
                label='RCB (flat ellipsoid)')
        ax.plot(N, fcol(sub, 'sphere_mean_dB'), 's--', color='tab:green',
                label='RCB (sphere)')
        ax.set_xlabel('Number of snapshots $N$')
        ax.set_ylabel('SOI power estimate (dB)')
        ax.set_title(f'K={K}')
        ax.set_ylim([-15, 25])
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=8, loc='lower right')
    fig.suptitle('TSP 2003 Fig. 9: power vs snapshots, $\\delta=2.4^\\circ$', y=1.02)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, 'fig9_snapshots.png'), dpi=180,
                bbox_inches='tight')
    plt.close(fig)


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    plot_fig1_3()
    plot_fig5()
    plot_fig6()
    plot_fig7()
    plot_fig8()
    plot_fig9()
    print(f'Saved TSP figures to {OUT_DIR}/')


if __name__ == '__main__':
    main()
