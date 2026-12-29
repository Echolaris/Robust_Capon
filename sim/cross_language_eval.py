#!/usr/bin/env python3
"""cross_language_eval.py

读取 MATLAB 写出的 JSON 测试样例，用 Python 实现计算 RCB，
输出结果 JSON 供 MATLAB 端比较。

用法：
  python sim/cross_language_eval.py --case case.json --out result.json
"""

import argparse
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compare_algorithms import rcb_power  # noqa: E402


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--case', required=True)
    parser.add_argument('--out', required=True)
    args = parser.parse_args()

    with open(args.case, encoding='utf-8') as f:
        case = json.load(f)

    R = np.array(case['R_re'], dtype=float) + 1j * np.array(case['R_im'], dtype=float)
    a_bar = np.array(case['a_bar_re'], dtype=float) + 1j * np.array(case['a_bar_im'], dtype=float)
    M = int(case['M'])
    epsilon = float(case['epsilon'])

    sigma2_hat, mu_opt, _, a_hat = rcb_power(R, a_bar, epsilon, M, return_extra=True)

    result = {
        'sigma2_hat': float(sigma2_hat),
        'mu_opt': (None if mu_opt is None else float(mu_opt)),
        'a_hat_re': np.real(a_hat).tolist(),
        'a_hat_im': np.imag(a_hat).tolist(),
    }
    with open(args.out, 'w', encoding='utf-8') as f:
        json.dump(result, f)

    print(f'Python RCB: sigma2_hat={result["sigma2_hat"]:.10g}, mu_opt={result["mu_opt"]}')


if __name__ == '__main__':
    main()
