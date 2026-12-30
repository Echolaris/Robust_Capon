# 来源与环境记录（Provenance）

## 1. 代码仓库

- 仓库：`https://github.com/Echolaris/Robust_Capon`
- 考古工作开始时的 commit：`4ad9c94`（"Fix corrected RCB power and add algorithm benchmarks"）
- 工作日期：2026-12-30
- 原始用途：课程作业；现已整理为复现考古项目，课程展示材料移至 `archive/course-deliverables/`

## 2. 论文来源

| 文献 | DOI | 核对方式/日期 |
|---|---|---|
| Stoica, Wang, Li, "Robust Capon Beamforming," IEEE SPL 10(6):172–175, 2003 | 10.1109/LSP.2003.811637 | Crossref API，2026-12-30 |
| Li, Stoica, Wang, "On robust Capon beamforming and diagonal loading," IEEE TSP 51(7):1702–1715, 2003 | 10.1109/TSP.2003.812831 | Crossref API，2026-12-30 |
| Li, Stoica, Wang, ICASSP 2003, vol. V, pp. 337–340 | 10.1109/ICASSP.2003.1199947 | Crossref API，2026-12-30 |
| Stoica, Wang, Li, "Robust Capon Beamforming," in *Robust Adaptive Beamforming*, Wiley, 2005, ch. 3 | 10.1002/0471733482.ch3 | Crossref API，2026-12-30 |

勘误/评论检索：Crossref 标题检索 "Comments on Robust Capon beamforming"、"Corrections to On robust Capon beamforming and diagonal loading"（2026-12-30）未发现针对上述论文的公开 comment/erratum；检索非穷尽，正式引用前应核对 IEEE Xplore。

## 3. 运行环境

- OS：Windows 本机 WSL 2 Ubuntu（Linux）
- MATLAB：R2025a (25.1.0.2943329)，Linux
- Python：3.10（绘图脚本使用 numpy 2.2.6、matplotlib 3.10.9）
- 无头环境：WSL 无 X 显示，MATLAB 绘图通过 Python 脚本完成；`main_simulation.m` 与 `main_finite_sample.m` 自动检测显示环境并跳过 MATLAB 绘图
- 可选依赖：SeDuMi（已克隆到 `third_party/sedumi` 并编译 mex；该目录被 gitignore，不随仓库分发）

## 4. 数据与随机性

- 全部实验使用合成数据，无外部数据集。
- 理论协方差仿真：参数见 `config.m` 与 `paper.md` 第 4 节。
- 有限快拍蒙特卡洛：随机种子 `20261230`，MATLAB `rng(seed,'twister')`，每个 $(K,L)$ 200 次试验，参数见 `main_finite_sample.m` 与 `notes.md` 第 4 节。
- 结果文件：`results/finite_sample/summary.csv`、`results/finite_sample/finite_sample_power.png`（`results/` 下其他文件为运行产物）。

## 5. 可复现入口

见 `REPRODUCE.md` 和 `Makefile`。
