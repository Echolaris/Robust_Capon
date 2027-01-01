#!/usr/bin/env python3
"""Join manual paper-figure readouts with reproduction results."""
import csv
import os

DATA_DIR = os.path.join('results', 'tsp')


def load(name):
    with open(os.path.join(DATA_DIR, name), newline='') as f:
        return list(csv.DictReader(f))


def as_float(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return float('nan')


readouts = load('paper_figure_readouts.csv')
fig1_3 = load('fig1_3_snapshots.csv')
fig5 = load('fig5_diagonal_loading.csv')
fig6 = load('fig6_imaging.csv')
fig7 = load('fig7_ellipsoid_k.csv')
fig9 = load('fig9_snapshots.csv')

out_rows = []


def add(fig, panel, x_key, x_value, series, paper, sim, note=''):
    diff = sim - paper if sim == sim and paper == paper else float('nan')
    out_rows.append({
        'figure': fig, 'panel': panel, 'x_key': x_key, 'x_value': x_value,
        'series': series, 'paper_dB': paper, 'sim_dB': sim,
        'diff_dB': diff, 'note': note,
    })


for r in readouts:
    fig = r['figure']
    panel = r['panel']
    x_key = r['x_key']
    x_val = float(r['x_value'])
    series = r['series']
    paper = float(r['paper_dB'])
    note = r['note']
    sim = float('nan')

    if fig in ('fig1', 'fig3'):
        eps_map = {('fig1', 'a'): 0.5, ('fig1', 'b'): 3.5,
                   ('fig3', 'a'): 2.5, ('fig3', 'b'): 4.5}
        eps = eps_map[(fig, panel)]
        col = 'rcb_mean_dB' if series == 'RCB' else 'scb_mean_dB'
        cand = [row for row in fig1_3 if row['figure'] == fig
                and abs(float(row['epsilon']) - eps) < 1e-6
                and abs(float(row['N']) - x_val) < 1e-6]
        if cand:
            sim = as_float(cand[0][col])
            if sim != sim and cand[0]['n_fail_rcb'].lower() == 'nan':
                note += ' | N<M: skipped by this experiment'

    elif fig == 'fig5':
        mode = 'soi_sweep' if panel in ('a', 'c', 'e') else 'noise_sweep'
        cand = [row for row in fig5 if row['mode'] == mode]
        if cand:
            best = min(cand, key=lambda row: abs(float(row['snr_dB']) - x_val))
            sim = as_float(best[series])

    elif fig == 'fig6':
        cand = [row for row in fig6
                if abs(float(row['theta_deg']) - x_val) < 1e-6]
        if cand:
            sim = as_float(cand[0][series])

    elif fig == 'fig7':
        delta = 1.8 if panel == 'a' else 2.4
        cand = [row for row in fig7
                if abs(float(row['delta_flat_deg']) - delta) < 1e-6
                and int(row['K']) == int(x_val)]
        if cand:
            sim = as_float(cand[0][series])

    elif fig == 'fig9':
        K = 1 if panel == 'a' else 8
        cand = [row for row in fig9
                if int(row['K']) == K and abs(float(row['N']) - x_val) < 1e-6]
        if cand:
            sim = as_float(cand[0][series])

    add(fig, panel, x_key, x_val, series, paper, sim, note)

out_path = os.path.join(DATA_DIR, 'paper_comparison.csv')
with open(out_path, 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(out_rows[0].keys()))
    w.writeheader()
    w.writerows(out_rows)

# 对角加载量是线性值，单独保留在 CSV，不参与 dB 误差汇总。
valid = [r for r in out_rows if not r['series'].endswith('_loading')
         and r['diff_dB'] == r['diff_dB']]
print(f'Wrote {out_path}: {len(out_rows)} rows, {len(valid)} comparable in dB')
if valid:
    diffs = sorted(abs(r['diff_dB']) for r in valid)
    print(f'abs diff (dB): median={diffs[len(diffs)//2]:.2f}, '
          f'max={diffs[-1]:.2f}')
    for r in sorted(valid, key=lambda r: -abs(r['diff_dB']))[:10]:
        print(f"  {r['figure']}{r['panel']} {r['x_key']}={r['x_value']:g} "
              f"{r['series']}: paper={r['paper_dB']:.2f}, "
              f"sim={r['sim_dB']:.2f}, diff={r['diff_dB']:+.2f}")
