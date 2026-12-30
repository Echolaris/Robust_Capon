# Robust Capon Beamforming：复现考古（Reproduction Archaeology）

关键词 / Topics：`robust-capon`、`beamforming`、`reproduction`、`reproducibility`、`paper-audit`、`reproduction-archaeology`、`signal-processing`、`matlab`、`python`

对一个经典论文条目做“可验证的复现考古”：固定文献版本、抽取主张、核对实现歧义、补做论文未覆盖的边界实验，并留下可重跑的证据。

当前条目：Stoica–Wang–Li / Li–Stoica–Wang (2003) 的 Robust Capon Beamforming（RCB）。

- 文献档案：[`paper.md`](paper.md)
- 复现考古笔记：[`notes.md`](notes.md)
- 主张—代码—实验审计表：[`audit.md`](audit.md)
- 复现命令：[`REPRODUCE.md`](REPRODUCE.md)
- 方法与模板：[`docs/methodology.md`](docs/methodology.md)
- 来源与环境记录：[`docs/provenance.md`](docs/provenance.md)
- 原课程作业材料：已归档至 `archive/course-deliverables/`

## 项目定位

普通复现只关心“代码能跑、图能出来”。本项目额外记录：

1. 论文多个版本（SPL 2003 快报、TSP 2003 长文、ICASSP 2003、2005 专著章节）的关系与引用口径；
2. 论文未明确写出的参数、记号与实现约定；
3. 代码与公式的逐项对应；
4. 公式级测试、MATLAB/Python 交叉验证、有限快拍蒙特卡洛、边界失效分析；
5. 哪些结论已复现、哪些只是部分复现、哪些未验证。

## 当前结论摘要

- **理论协方差数值算例**（$`\Delta=0^\circ/0.2^\circ`$，$`K=1\ldots8`$）：SCB 在 $`\Delta=0.2^\circ`$ 时明显低估 SOI 功率（$`K=1,3,8`$ 约 $`17.10/17.38/18.81\,\mathrm{dB}`$），RCB 在较宽 $`\epsilon/\epsilon_0`$ 范围内恢复到 $`20\,\mathrm{dB}`$ 附近，与论文趋势一致。
- **缩放模糊校正**：不校正时功率严重高估；归一化 $`\lVert\hat{\mathbf{a}}\rVert^2=M`$ 并同步缩放后恢复到 $`20\,\mathrm{dB}`$ 附近。
- **对角加载等价**：数值验证 RCB 权重与 $`(\mathbf{R}+\mu\mathbf{I})^{-1}\bar{\mathbf{a}}`$ 同向（余弦相似度 $`1.000000000000`$），$`\mu`$ 为代码中的二分变量，对应论文 $`\lambda`$ 的倒数。
- **椭球与平坦椭球不确定集**：实现 `core/rcb_ellipsoid.m` 与 `core/rcb_flat_ellipsoid.m`；$`\mathbf{C}=\epsilon\mathbf{I}`$ 时与球形解误差 $`\sim10^{-12}`$；平坦椭球有 TSP Fig. 7–9 数值对照。
- **有限快拍蒙特卡洛**（$`L=10\ldots200`$，200 次试验，种子 `20261230`）：小快拍时 SCB 方差极大；RCB 在 $`K=1,3`$ 时接近 $`20\,\mathrm{dB}`$，但在 $`K=8,L=10`$ 时因样本协方差病态而明显偏低（约 $`11.5`$–$`12.0\,\mathrm{dB}`$）。这是本次复现中补充的边界发现。
- **MATLAB/Python 一致性**：3 组样例的功率、乘子、导向矢量相对误差 $`\sim10^{-14}`$。
- **SDP vs 拉格朗日**：安装 SeDuMi 后功率差约 $`1.5\times10^{-4}\,\mathrm{dB}`$，导向矢量相对误差 $`8.4\times10^{-5}`$，两者一致。
- **TSP 长文实验**：Fig. 5（固定对角加载）、Fig. 6（五信号成像）、Fig. 7–9（平坦椭球 vs 球形 RCB）已复现；67 个读图锚点对照中位绝对差 $`0.17\,\mathrm{dB}`$（见 `results/tsp/paper_comparison.csv`）。
- **复现差异**：TSP Fig. 1/3 中 $`N<M`$ 的 RCB 点在秩亏样本协方差上按论文式 (24) 无解，记录为 NaN，详见 `notes.md` 第 6 节。
- **范围说明**：TSP Fig. 1/3 $`N<M`$ 的作者实现细节保留为复现差异；ICASSP 2003 / 2005 专著章节仅记录元数据。

## 结果速览

| 项目 | 论文/预期 | 当前复现结果 | 证据 |
|---|---|---|---|
| 理论协方差失配（$`\Delta=0.2^\circ`$） | SCB 低估、RCB 恢复约 $`20\,\mathrm{dB}`$ | SCB $`K=1,3,8`$ 约 $`17.10/17.38/18.81\,\mathrm{dB}`$；RCB 约 $`20\,\mathrm{dB}`$ | `audit.md` A7、`main_simulation.m` |
| 对角加载等价 | RCB 等价于精确加载的对角加载 | 权重余弦相似度 $`1.000000000000`$ | `test_archaeology.m` Test 1 |
| SDP vs 拉格朗日 | 两者一致 | 功率差 $`1.5\times10^{-4}\,\mathrm{dB}`$ | `test_archaeology.m` Test 4 |
| TSP Fig. 5 固定对角加载 | SNR 20 dB 时 RCB 加载量约 1700 | 1699.4；SINR/功率曲线一致 | `results/tsp/fig5_diagonal_loading.csv` |
| TSP Fig. 7 平坦椭球 vs 球形 | flat 约 $`20\,\mathrm{dB}`$ | flat $`19.6`$–$`20.4\,\mathrm{dB}`$ | `results/tsp/fig7_ellipsoid_k.csv` |
| TSP Fig. 9 功率 vs 快拍数 | $`K=1/8`$ 曲线 | 与图中一致（如 $`K=8,N=100`$ flat $`20.0\,\mathrm{dB}`$） | `results/tsp/fig9_snapshots.csv` |
| 读图锚点对照 | — | 67 个可比点，绝对差中位 $`0.17\,\mathrm{dB}`$，最大 $`3.79\,\mathrm{dB}`$ | `results/tsp/paper_comparison.csv` |
| 有限快拍边界 | 小快拍 RCB 仍稳健 | $`K=8,L=10`$ 时 RCB 约 $`11.5`$–$`12.0\,\mathrm{dB}`$（失效边界）；多种子 95% CI 见 `results/finite_sample_seeds/summary.csv` | `results/finite_sample/summary.csv`、`notes.md` 第 4 节 |
| $`N<M`$ 的 RCB | 论文图中约 $`7`$–$`9\,\mathrm{dB}`$ | 按式 (24) 在秩亏 $`\hat{\mathbf{R}}`$ 上无解，记录 NaN | `notes.md` 第 6 节、`audit.md` A13 |

## 功能与代码结构

```text
├── README.md                   # 项目入口
├── paper.md                    # 论文档案：版本、模型、公式与代码对应
├── notes.md                    # 记号歧义、实现陷阱、实验记录、待办
├── audit.md                    # 主张—代码—实验—结论审计表
├── REPRODUCE.md                # 复现命令与环境
├── Makefile                    # all（MATLAB 主流程）/ all-python（含交叉验证与绘图）等目标
├── main_simulation.m           # 理论协方差全部场景
├── main_finite_sample.m        # 有限快拍蒙特卡洛
├── main_finite_sample_seeds.m  # 多种子有限快拍蒙特卡洛
├── main_tsp.m                  # TSP 2003 Fig. 1–9 统一入口
├── config.m                    # 仿真参数
├── test_verify.m               # 基础验证（9 项）
├── test_archaeology.m          # 考古新增验证（对角加载、椭球、平坦椭球、KKT、SDP，7 项）
├── core/
│   ├── steering_vector.m       # 均匀线阵导向矢量
│   ├── generate_covariance.m   # 理论协方差矩阵
│   ├── scb_power.m             # 标准 Capon
│   ├── rcb_lagrange.m          # RCB 拉格朗日法（O(M³)）
│   ├── rcb_ellipsoid.m         # 椭球不确定集 RCB
│   ├── rcb_flat_ellipsoid.m    # 平坦椭球不确定集 RCB（TSP Fig. 7–9）
│   ├── rcb_sdp.m               # RCB 半定规划（需 SeDuMi）
│   └── scaling_correction.m    # 缩放模糊校正
├── sim/
│   ├── rcb_python.py           # Python 端 RCB（供交叉验证与对比脚本共用）
│   ├── run_power_vs_epsilon.m  # ε 扫描
│   ├── run_beam_pattern.m      # 波束方向图
│   ├── run_finite_sample.m     # 有限快拍蒙特卡洛
│   ├── run_tsp_seed_sensitivity.m # Fig. 6/8 种子敏感性
│   ├── run_tsp_fig1_3.m        # TSP Fig. 1/3：功率 vs 快拍数
│   ├── run_tsp_fig5.m          # TSP Fig. 5：固定对角加载 vs RCB
│   ├── run_tsp_fig6.m          # TSP Fig. 6：五信号成像
│   ├── run_tsp_fig7.m          # TSP Fig. 7：平坦椭球 vs 球形 vs SCB
│   ├── run_tsp_fig8.m          # TSP Fig. 8：波束图
│   ├── run_tsp_fig9.m          # TSP Fig. 9：功率 vs 快拍数
│   ├── compare_paper_figures.py# 论文读图锚点与仿真结果对照
│   ├── verify_cross_language.m # MATLAB/Python 交叉验证
│   └── cross_language_eval.py  # Python 端入口
├── plot/
│   ├── plot_power_vs_epsilon.m # 功率 vs ε 图
│   ├── plot_beam_pattern.m     # 波束方向图
│   ├── plot_finite_sample.m    # 有限快拍图（MATLAB）
│   ├── plot_finite_sample.py   # 有限快拍图（Python，无头环境）
│   └── plot_tsp_figures.py     # TSP Fig. 1–9 复现图
├── utils/
│   ├── db2pow.m, pow2db.m      # 单位转换
│   └── compute_epsilon0.m      # 最小不确定半径
├── docs/
│   ├── methodology.md          # 复现考古方法与清单
│   └── provenance.md           # 来源、环境、随机性记录
├── papers/                     # 本地论文副本（不随仓库分发；引用见 paper.md）
├── results/tsp/                # TSP 实验 CSV 与对照表（图由 make plot-tsp 生成）
├── archive/course-deliverables/# 原课程作业展示材料（历史归档）
└── LICENSE                     # MIT
```

## 语言与依赖分工

MATLAB 是主实现：`core/` 里的求解器、`main_*.m` 和 `sim/run_*.m` 都在 MATLAB 下运行。Python 只做辅助：跨语言交叉验证、绘图和读图对照。

- **只用 MATLAB**：可以运行 `make test test-arch sim finite tsp`。`make tsp` 最后一步的读图对照脚本只用 Python 标准库；SeDuMi 可选，只影响 SDP 对比。
- **MATLAB + Python（numpy/matplotlib）**：还可以运行 `make cross`、`make plot-tsp`、`make plot-finite`，或一次运行 `make all-python`。
- Python 端 RCB 统一放在 `sim/rcb_python.py`；`cross_language_eval.py`、`compare_algorithms.py`、`plot_extra_figures.py` 共用这一份。

## 快速开始

最短路径（MATLAB + 带 numpy/matplotlib 的 Python）：

```bash
# 0) Python 依赖（已有环境可跳过）
# 建议先激活虚拟环境（如 source .venv/bin/activate）
python3 -m pip install -r requirements.txt

# 1) 基础验证与考古验证
make test test-arch

# 2) TSP 长文 Fig. 1–9 实验 + 读图对照 + 绘图
make tsp PYTHON=python3
make plot-tsp PYTHON=python3   # 需要 numpy/matplotlib

# 3) 看结果
# results/tsp/paper_comparison.csv（逐点对照）
# results/tsp/figures/*.png（复现图）
```

如果使用虚拟环境或指定解释器，把 `PYTHON` 换成对应路径。逐条命令如下：

```bash
# 基础验证与考古验证
matlab -batch "test_verify"
matlab -batch "test_archaeology"

# 理论协方差仿真（无显示环境自动跳过 MATLAB 绘图）
matlab -batch "main_simulation"

PYTHON=/path/to/python   # 指向带 numpy/matplotlib 的解释器（不设置则用 python3）
PYTHON=${PYTHON:-python3}

# 有限快拍蒙特卡洛 + Python 绘图
matlab -batch "main_finite_sample"
$PYTHON plot/plot_finite_sample.py

# MATLAB/Python 交叉验证
PYTHON=$PYTHON matlab -batch "addpath('core','sim','plot','utils'); verify_cross_language()"

# TSP 长文 Fig. 1–9 实验 + 对照表 + 绘图
matlab -batch "main_tsp"
$PYTHON sim/compare_paper_figures.py
$PYTHON plot/plot_tsp_figures.py
```

`make all` 只跑 MATLAB 主流程与读图对照；`make all-python PYTHON=<解释器>` 还会运行 MATLAB/Python 交叉验证和 Python 绘图。其他目标见 `Makefile` 与 `REPRODUCE.md`。课程阶段的可选脚本：`plot_extra_figures.py`（`make extra-figures`）与 `sim/compare_algorithms.py`（`make compare-algorithms`），输出到 `results/extra_figures/`、`results/comparison/`。

## 依赖

- MATLAB R2020b 或更高版本（本机验证 R2025a）
- Python 3.9+，`numpy>=1.24`、`matplotlib>=3.7`
- 可选：SeDuMi（SDP 交叉验证）— `git clone https://github.com/SQLP/SeDuMi.git third_party/sedumi`，然后 `cd third_party/sedumi && matlab -batch "install_sedumi"`

## 算法

RCB 求解

$$
\min_{\mathbf{a}}\ \mathbf{a}^H\mathbf{R}^{-1}\mathbf{a}
\quad\text{s.t.}\quad
\lVert\mathbf{a}-\bar{\mathbf{a}}\rVert^2=\epsilon.
$$

对 $\mathbf{R}$ 特征分解后化为一维二分：

$$
g(\mu)=\sum_i |z_i|^2\left(\frac{\mu}{d_i+\mu}\right)^2=\epsilon,
\qquad
\hat{\mathbf{a}}=V\,\mathrm{diag}\!\left(\frac{d_i}{d_i+\mu}\right)V^H\bar{\mathbf{a}}.
$$

随后归一化至 $\lVert\hat{\mathbf{a}}\rVert^2=M$ 以消除缩放模糊。注意代码中的 $\mu$ 是论文拉格朗日乘子 $\lambda$ 的倒数（见 `notes.md`）。

## 引用与许可

若使用本仓库的代码或笔记，请引用原始论文：

> P. Stoica, Z. Wang, J. Li, "Robust Capon Beamforming," *IEEE Signal Processing Letters*, 10(6), 172–175, 2003.

> J. Li, P. Stoica, Z. Wang, "On robust Capon beamforming and diagonal loading," *IEEE Transactions on Signal Processing*, 51(7), 1702–1715, 2003.

本仓库代码与文档以 MIT 许可证发布，见 `LICENSE`。
