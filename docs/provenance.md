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

勘误/评论检索：Crossref `/works/{doi}` 元数据（`relation`/`update-to` 为空）与 IEEE Xplore `/rest/search`（2026-12-30，查询 `"Robust Capon"` 全部 148 条结果标题及精确 comment/erratum/correction 查询）均未发现针对上述论文的公开 comment/erratum；检索非绝对穷尽。完整记录见 `notes.md` 第 7 节。

引用影响（OpenAlex，2026-12-30）：TSP 长文被引 1588 次（FWCI 47.6），SPL 短稿 429 次（FWCI 17.4），ICASSP 会议版 38 次（FWCI 0.45）。完整检索记录与公开复现调查见 `notes.md` 第 7 节。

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
- TSP 2003 Fig. 1–9 实验：随机种子 `20261230`，蒙特卡洛 100 次（Fig. 1/3、Fig. 9），参数见 `sim/run_tsp_*.m` 与 `notes.md` 第 6 节；Fig. 8 的样本协方差使用同一种子的一次实现。
- 结果文件：`results/finite_sample/summary.csv`、`results/finite_sample/finite_sample_power.png`；`results/tsp/*.csv`、`results/tsp/figures/*.png`（`results/` 下其他文件为运行产物）。

## 5. 论文原始文件与提取物

- `papers/On_robust_Capon_beamforming_and_diagonal_loading.pdf`：TSP 2003 长文（14 页）。
- `papers/Robust_Capon_beamforming.pdf`：SPL 2003 短稿（4 页）。
- `papers/*.txt`：从 PDF 抽取的文本（数学符号有缺失，仅用于检索）。
- `papers/figs/extracted/`：用 PyMuPDF 从 TSP PDF 提取的高分辨率嵌入图（`p<page>_x<xref>_<w>x<h>.png`），用于读图对照。
- `papers/pages/`、`papers/extracted_images/`：页面渲染图与碎片图（中间产物）。
- 整个 `papers/` 目录仅作本地工作副本，不纳入版本库；论文引用与 DOI 见 `paper.md` 和本文件第 2 节。`results/tsp/figures/` 与 `*.mat` 为可重新生成的运行产物，也不纳入版本库。

## 6. 可复现入口

见 `REPRODUCE.md` 和 `Makefile`。
