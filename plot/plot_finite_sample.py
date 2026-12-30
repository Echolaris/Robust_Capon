#!/usr/bin/env python3
"""plot_finite_sample.py

读取 results/finite_sample/summary.csv，绘制有限快拍蒙特卡洛结果。
不依赖 MATLAB 图形环境，适合 WSL/无头服务器。

用法：
  python plot/plot_finite_sample.py
  python plot/plot_finite_sample.py --csv results/finite_sample/summary.csv \
      --out results/finite_sample/finite_sample_power.png
"""

import argparse
import csv
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def read_csv(path):
    rows = []
    with open(path, newline='') as f:
        for row in csv.DictReader(f):
            rows.append({k: (float(v) if k not in ('K', 'snapshots', 'trials', 'n_seeds', 'n_fail') else int(float(v)))
                         for k, v in row.items()})
    return rows


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--csv', default='results/finite_sample/summary.csv')
    parser.add_argument('--out', default='results/finite_sample/finite_sample_power.png')
    args = parser.parse_args()

    rows = read_csv(args.csv)
    by_k = defaultdict(list)
    for row in rows:
        by_k[row['K']].append(row)

    ks = sorted(by_k)
    fig, axes = plt.subplots(1, len(ks), figsize=(5 * len(ks), 4.2), squeeze=False)
    axes = axes[0]

    for ax, K in zip(axes, ks):
        recs = by_k[K]
        # 每个 (snapshots, epsilon_factor) 一行；按快拍数整理
        snapshots = sorted({r['snapshots'] for r in recs})
        eps_factors = sorted({r['epsilon_factor'] for r in recs})

        def series(eps_factor, key_mean, key_std):
            vals = []
            for s in snapshots:
                hit = [r for r in recs if r['snapshots'] == s and r['epsilon_factor'] == eps_factor]
                vals.append((hit[0][key_mean], hit[0][key_std]) if hit else (float('nan'), 0.0))
            return vals

        # SCB 行在两个 epsilon_factor 下重复，取第一个即可
        scb = series(eps_factors[0], 'scb_mismatch_mean_dB', 'scb_mismatch_std_dB')
        scb_true = series(eps_factors[0], 'scb_true_mean_dB', 'scb_true_std_dB')
        ax.errorbar(snapshots, [v[0] for v in scb], yerr=[v[1] for v in scb],
                    fmt='o-', linewidth=1.2, label='SCB (mismatched)')
        ax.plot(snapshots, [v[0] for v in scb_true], 's--', linewidth=1.0,
                label='SCB (true steering)')

        for ef in eps_factors:
            rcb = series(ef, 'rcb_mean_dB', 'rcb_std_dB')
            ax.errorbar(snapshots, [v[0] for v in rcb], yerr=[v[1] for v in rcb],
                        fmt='^-', linewidth=1.2, label=f'RCB ({ef:.1f}$\\epsilon_0$)')

        true_power = recs[0]['scb_true_theory_dB']
        ax.axhline(true_power, color='k', linestyle='-',
                   linewidth=1.0, label='True power')

        ax.set_xscale('log')
        ax.set_xlabel('Snapshots L')
        ax.set_ylabel('Estimated SOI power (dB)')
        ax.set_title(f'K = {K}')
        ax.grid(True, alpha=0.3)
        ax.set_ylim(10, 35)
        if K == ks[0]:
            ax.legend(fontsize=8, loc='lower right')

    fig.suptitle('Finite-sample Monte Carlo: SCB vs RCB', y=1.02)
    fig.tight_layout()
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=200, bbox_inches='tight')
    plt.close(fig)
    print(f'Saved {out}')


if __name__ == '__main__':
    main()
