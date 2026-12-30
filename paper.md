# 论文档案：Robust Capon Beamforming (2003)

## 1. 原始文献

| 条目 | 内容 |
|---|---|
| 短稿 | P. Stoica, Z. Wang, J. Li, "Robust Capon Beamforming," *IEEE Signal Processing Letters*, vol. 10, no. 6, pp. 172–175, June 2003. DOI: [10.1109/LSP.2003.811637](https://doi.org/10.1109/LSP.2003.811637) |
| 长文 | J. Li, P. Stoica, Z. Wang, "On robust Capon beamforming and diagonal loading," *IEEE Transactions on Signal Processing*, vol. 51, no. 7, pp. 1702–1715, July 2003. DOI: [10.1109/TSP.2003.812831](https://doi.org/10.1109/TSP.2003.812831) |
| 会议版 | J. Li, P. Stoica, Z. Wang, "On robust Capon beamforming and diagonal loading," *ICASSP 2003*, vol. V, pp. 337–340. DOI: [10.1109/ICASSP.2003.1199947](https://doi.org/10.1109/ICASSP.2003.1199947) |
| 后续专著章节 | P. Stoica, Z. Wang, J. Li, "Robust Capon Beamforming," in *Robust Adaptive Beamforming*, Wiley, 2005, ch. 3, pp. 91–200. DOI: [10.1002/0471733482.ch3](https://doi.org/10.1002/0471733482.ch3) |

作者顺序在短稿和长文之间不同（短稿 Stoica–Wang–Li，长文 Li–Stoica–Wang）。两篇内容高度重叠，引用时应写明使用的是哪一篇的公式和实验设置。Crossref 元数据 `relation`/`update-to` 字段（2026-12-30）与 IEEE Xplore `/rest/search` 检索（同日，查询 `"Robust Capon"` 全部 148 条结果及精确 comment/erratum 标题）均未发现针对这两篇的公开 comment/erratum；检索仍非绝对穷尽。

### 1.1 版本差异与覆盖范围

| 版本 | 定位 | 主要新增/差异 | 本仓库覆盖 |
|---|---|---|---|
| SPL 2003 短稿 | 4 页快报 | RCB 基本思想、SDP 形式、理论协方差数值算例（$K=1\ldots8$）；平坦椭球留待长文 | 理论协方差功率–$\epsilon$ 曲线、波束图、缩放校正 |
| TSP 2003 长文 | 14 页长文 | 完整推导、对角加载等价、非退化/平坦椭球、样本协方差 Fig. 1–9、附录 A–C | 全部核心公式与 Fig. 1–9；$N<M$ 的 RCB 差异见 `notes.md` 第 6 节 |
| ICASSP 2003 会议版 | 4 页会议版 | 长文的会议压缩版；目前只有元数据，未获取全文逐条核对 | 未逐条对照 |
| 2005 专著章节 | Wiley 章节 | 长文的教程化扩展；目前只有元数据，未获取全文逐条核对 | 未逐条对照 |

引用口径：理论公式与 Fig. 1–9 统一以 TSP 2003 长文为准；SPL 2003 短稿用于核对早期表述。本条目以 SPL/TSP 全文为核对范围，ICASSP 与 2005 专著章节仅作元数据记录。
## 2. 问题与模型

阵列接收协方差矩阵（论文数值示例）：

$$
\mathbf{R} = \sigma_0^2 \mathbf{a}(\theta_0)\mathbf{a}^H(\theta_0)
+ \sum_{k=1}^{K}\sigma_k^2 \mathbf{a}(\theta_k)\mathbf{a}^H(\theta_k) + \mathbf{Q},
$$

其中 $\mathbf{Q}=\sigma^2\mathbf{I}$，均匀线阵导向矢量取

$$
\mathbf{a}(\theta) = \bigl[1, e^{-j\pi\sin\theta}, \dots, e^{-j\pi(M-1)\sin\theta}\bigr]^T
$$

（半波长间距，$M=10$）。导向矢量不确定集采用球形约束

$$
\|\mathbf{a}-\bar{\mathbf{a}}\|^2 \le \epsilon,\qquad
\bar{\mathbf{a}}=\mathbf{a}(\theta_0+\Delta).
$$

标准 Capon（SCB）的功率估计为

$$
\hat{\sigma}_{\mathrm{SCB}}^2 = \frac{1}{\mathbf{a}^H\mathbf{R}^{-1}\mathbf{a}}.
$$

RCB 把导向矢量作为不确定集内的未知量：

$$
\max_{\sigma^2,\mathbf{a}}\ \sigma^2
\quad\text{s.t.}\quad
\mathbf{R}-\sigma^2\mathbf{a}\mathbf{a}^H\succeq 0,\quad
\|\mathbf{a}-\bar{\mathbf{a}}\|^2\le\epsilon.
$$

等价地，在 $\|\bar{\mathbf{a}}\|^2>\epsilon$ 时约束取等号：

$$
\min_{\mathbf{a}}\ \mathbf{a}^H\mathbf{R}^{-1}\mathbf{a}
\quad\text{s.t.}\quad
\|\mathbf{a}-\bar{\mathbf{a}}\|^2=\epsilon.
$$

拉格朗日乘子形式（论文中的 $\lambda$）：

$$
\hat{\mathbf{a}}(\lambda)=\bar{\mathbf{a}}-(\mathbf{I}+\lambda\mathbf{R})^{-1}\bar{\mathbf{a}},
\qquad
\sum_{i=1}^{M}\frac{\rho_i}{(1+\lambda\gamma_i)^2}=\epsilon,
$$

其中 $\mathbf{R}=\sum_i\gamma_i\mathbf{u}_i\mathbf{u}_i^H$，$\rho_i=|\mathbf{u}_i^H\bar{\mathbf{a}}|^2$。

## 3. 代码与公式对应

| 论文内容 | 仓库位置 | 说明 |
|---|---|---|
| 导向矢量 $\mathbf{a}(\theta)$ | `core/steering_vector.m` | 半波长 ULA，指数符号与论文一致 |
| 理论协方差 $\mathbf{R}$ | `core/generate_covariance.m` | 含 SOI、干扰、噪声 |
| SCB 功率 | `core/scb_power.m` | $\hat\sigma^2=1/(\mathbf{a}^H\mathbf{R}^{-1}\mathbf{a})$ |
| RCB 拉格朗日求解 | `core/rcb_lagrange.m` | 特征分解 + 一维二分；变量 `mu` 是论文 $\lambda$ 的倒数（见 `notes.md`） |
| 椭球不确定集 RCB | `core/rcb_ellipsoid.m` | 通过 $b=C^{-1/2}a$ 化为球形 RCB；$C=\epsilon I$ 退化为球形解 |
| 平坦椭球不确定集 RCB | `core/rcb_flat_ellipsoid.m` | 按式 (37)–(55) 解 $a=B u+\bar a$；用于 TSP Fig. 7–9 |
| 缩放模糊校正 | `core/scaling_correction.m` | 归一化 $\|\hat{\mathbf{a}}\|^2=M$，并同步缩放功率 |
| 对角加载等价验证 | `test_archaeology.m` Test 1 | 验证权重与 $(\mathbf{R}+\mu\mathbf{I})^{-1}\bar{\mathbf{a}}$ 同向 |
| SDP 交叉验证 | `core/rcb_sdp.m` | 需 SeDuMi；本地已安装，Scenario C / Test 4 与拉格朗日法一致 |
| 最小不确定半径 $\epsilon_0$ | `utils/compute_epsilon0.m` | $\epsilon_0=\|\mathbf{a}(\theta_0)-\mathbf{a}(\theta_0+\Delta)\|^2$ |
| 功率–$\epsilon$ 扫描 | `sim/run_power_vs_epsilon.m` | $\Delta=0,0.2^\circ$，$K=1\ldots8$ |
| 波束方向图 | `sim/run_beam_pattern.m` | SCB vs RCB |
| 有限快拍蒙特卡洛 | `sim/run_finite_sample.m`、`main_finite_sample.m` | 本次新增，见 `notes.md` 第 4 节 |
| MATLAB/Python 一致性 | `sim/verify_cross_language.m`、`sim/cross_language_eval.py` | 本次新增 |

### 3.1 关键公式编号与页码映射

| 论文位置 | 内容 | 代码/实验 |
|---|---|---|
| TSP Eq. (1)–(3), p.1702–1703 | 协方差模型、$\|\mathbf{a}_0\|^2=M$、样本协方差 $\hat{\mathbf{R}}$ | `core/generate_covariance.m`、`core/steering_vector.m`、`sim/run_finite_sample.m`、`sim/run_tsp_fig1_3.m` |
| TSP Eq. (4), p.1703 | 椭球不确定集 | `core/rcb_ellipsoid.m`、`core/rcb_flat_ellipsoid.m` |
| TSP Eq. (5)–(7), p.1703–1704 | SCB 优化与功率估计 | `core/scb_power.m` |
| TSP Eq. (8)–(9), p.1704 | RCB 最大功率/最小二次型形式 | `core/rcb_lagrange.m`、`core/rcb_sdp.m` |
| TSP Eq. (10)–(14), p.1704 | 椭球到球形约束的变换 | `core/rcb_ellipsoid.m` |
| TSP Eq. (15), p.1704 | 排除平凡解条件 $\|\bar{\mathbf{a}}\|^2>\epsilon$ | `core/rcb_lagrange.m` 的 `epsilonOutOfRange` 检查 |
| TSP Eq. (16)–(26), p.1704 | 球形 RCB 的拉格朗日推导、$g(\lambda)$ 与二分区间 | `core/rcb_lagrange.m`（代码变量 `mu` $=1/\lambda$） |
| TSP Eq. (27)–(30), p.1705 | $\lambda$ 区间、$\hat{\mathbf{a}}$、$\tilde\sigma^2$ 与缩放校正 | `core/rcb_lagrange.m`、`core/scaling_correction.m` |
| TSP Eq. (31)–(34), p.1705 | 权重向量与 SINR 定义 | `sim/run_tsp_fig5.m`、`sim/run_tsp_fig8.m` |
| TSP Eq. (35)–(36), p.1705 | 一般椭球排除平凡解条件 | `core/rcb_ellipsoid.m` 的 `trivialSolution` 检查 |
| TSP Eq. (37)–(55), p.1706 | 平坦椭球 RCB 算法 | `core/rcb_flat_ellipsoid.m` |
| TSP Eq. (56)–(57), p.1706 | 波形估计权重恒等式 | 未实现（本项目只做功率估计） |
| TSP Eq. (58), p.1707 | 数值实验的不确定集与 $\epsilon_0$ | `utils/compute_epsilon0.m` |
| TSP Fig. 1–9, p.1707–1712 | 样本协方差、固定加载、成像、平坦椭球实验 | `sim/run_tsp_fig*.m` |

## 4. 论文数值实验与复现状态

论文数值示例的参数：

- $M=10$，$d/\lambda=1/2$，$\theta_0=10^\circ$；
- SOI 功率 $20\,\mathrm{dB}$，干扰功率 $40\,\mathrm{dB}$，噪声功率 $0\,\mathrm{dB}$（$\mathbf{Q}=\mathbf{I}$）；
- 干扰方向 $[-75,-60,-45,-30,-10,25,35,50]^\circ$，$K=1\ldots8$；
- 失配 $\Delta=0^\circ, 0.2^\circ$，$\Delta=0.2^\circ$ 时 $\epsilon_0\approx 0.0332$；
- $\epsilon/\epsilon_0$ 扫描范围约 $0.1$–$3.0$。

| 实验 | 状态 |
|---|---|
| $\Delta=0$ 功率–$\epsilon$ 曲线（$K=1\ldots8$） | 已复现（理论协方差） |
| $\Delta=0.2^\circ$ 功率–$\epsilon$ 曲线（$K=1\ldots8$） | 已复现（理论协方差） |
| SCB vs RCB 波束方向图 | 已复现 |
| 缩放模糊校正前后功率对比 | 已复现 |
| 拉格朗日 vs SDP | 已复现：安装 SeDuMi 后功率差 $1.49\times10^{-4}\,\mathrm{dB}$，导向矢量相对误差 $8.36\times10^{-5}$ |
| 对角加载等价 | 已复现（`test_archaeology.m` Test 1，余弦相似度 1.0） |
| 椭球不确定集 | 已实现并验证退化与 KKT（`test_archaeology.m` Test 2/3/5/6）；平坦椭球有 TSP Fig. 7–9 数值算例对照 |
| 有限快拍 / 蒙特卡洛统计 | 本次新增；论文“小样本”结论的统计验证 |
| TSP Fig. 1 / Fig. 3：功率 vs 快拍数 $N$ | 已复现 $N\ge M$ 段（`sim/run_tsp_fig1_3.m`）；$N<M$ 段论文公式在秩亏 $\hat R$ 上无解，见 `notes.md` 第 6 节 |
| TSP Fig. 5：固定对角加载 vs RCB | 已复现（`sim/run_tsp_fig5.m`）；加载量、SINR、功率三项均对照，固定加载功率用 $w^H R w$ |
| TSP Fig. 6：五信号成像 | 已复现（`sim/run_tsp_fig6.m`）；扰动实现依赖随机种子 |
| TSP Fig. 7 / Fig. 8 / Fig. 9：平坦椭球 vs 球形 | 已复现（`core/rcb_flat_ellipsoid.m`、`sim/run_tsp_fig7.m`、`run_tsp_fig8.m`、`run_tsp_fig9.m`） |
| 逐图逐点数值对照 | 已补：`results/tsp/paper_figure_readouts.csv` + `sim/compare_paper_figures.py` → `results/tsp/paper_comparison.csv`（67 个可比锚点，中位绝对差 0.17 dB） |

## 5. 复现结论（截至当前）

- 理论协方差下，SCB 在 $\Delta=0.2^\circ$ 时明显低估 SOI 功率（$K=1,3,8$ 分别约 $17.10,17.38,18.81\,\mathrm{dB}$），RCB 在 $\epsilon/\epsilon_0$ 较宽范围内恢复到 $20\,\mathrm{dB}$ 附近，与论文结论一致。
- 有限快拍（$L=10\ldots200$，200 次蒙特卡洛）下，SCB 在小快拍时方差极大；RCB 在 $K=1,3$ 时保持接近 $20\,\mathrm{dB}$，在 $K=8,L=10$ 时仍明显偏低（约 $11.5\,\mathrm{dB}$），说明干扰数接近阵元数且快拍不足时 RCB 也会失效，这一边界在论文叙述中没有单独量化。
- MATLAB 与 Python 两套实现在 3 组样例上功率相对误差 $\sim10^{-14}$，导向矢量相对误差 $\sim10^{-14}$，可作为后续修改的回归检查。
- 对角加载等价：RCB 权重与加载协方差 $(\mathbf{R}+\mu\mathbf{I})^{-1}\bar{\mathbf{a}}$ 同向（余弦相似度 $1.000000000000$），加载量 $\mu$ 即二分求解变量，与论文 $\lambda$ 互为倒数。
- 椭球不确定集：`core/rcb_ellipsoid.m` 在 $\mathbf{C}=\epsilon\mathbf{I}$ 时与球形解一致（相对误差 $\sim10^{-12}$）；一般椭球满足约束误差 $2.7\times10^{-11}$、KKT 相对残差 $2.4\times10^{-11}$。论文的数值算例只用了球形约束；平坦椭球部分已用 TSP Fig. 7–9 对照。
- SDP 与拉格朗日法：安装 SeDuMi 后，`test_archaeology.m` Test 4 与 `main_simulation.m` Scenario C 均通过；功率差约 $1.5\times10^{-4}\,\mathrm{dB}$，导向矢量相对误差 $8.4\times10^{-5}$，与论文“两者一致”的结论相符。
- TSP 长文数值实验：Fig. 5（固定对角加载）、Fig. 6（五信号成像）、Fig. 7–9（平坦椭球 vs 球形）均已复现，锚点对照见 `results/tsp/paper_comparison.csv`，中位绝对差 $0.17\,\mathrm{dB}$。
- **复现差异**：TSP Fig. 1 / Fig. 3 中 $N<M$ 的 RCB 点在论文图上约为 $7$–$9\,\mathrm{dB}$，但论文式 (24) 在秩亏 $\hat{\mathbf{R}}$ 上要求 $\epsilon$ 大于零特征值子空间投影，否则无 $\lambda>0$ 解；本仓库按原式记录为 NaN，未用未记录的正则化强行拟合。详见 `notes.md` 第 6 节。
- **实现细节**：Fig. 5 中固定对角加载的功率估计采用加载权重的实际输出功率 $w^H\mathbf{R}w$（而 RCB 用式 (28) 的缩放校正功率）；这是由图中数值反推确认的约定。

## 6. 文献谱系与后续影响

- **前置工作**：Capon (1969) 的 MVDR/Capon 波束形成；Cox (1973)、Cox–Zeskind–Owen (1987)、Carlson (1988) 关于失配敏感性与对角加载的讨论；Marzetta (1983) 的协方差拟合解释（TSP 参考文献 [3]、[6]、[18]、[19]、[27]）。
- **同期独立路线**：Vorobyov–Gershman–Luo 的 worst-case 性能优化（TSP [8]；正式出版为 IEEE TSP 51(2):313–324, 2003）和 Lorenz–Boyd 的 robust minimum variance / GPS 阵列鲁棒波束形成（TSP [9]、[28]；正式出版为 IEEE TSP 53(5):1684–1696, 2005）。TSP 附录 A、C 证明 RCB 与这两类方法的权重向量相同，但 RCB 用 $O(M^3)$ 的闭式/一维求根，不需要迭代 SOCP。
- **后续影响**：截至 2026-12-30，OpenAlex 记录 TSP 长文被引 1588 次（FWCI 47.6）、SPL 短稿 429 次（FWCI 17.4）。后续工作大体沿三条线展开：更一般的导向矢量不确定集与 worst-case 设计、基于协方差矩阵重建/导向矢量估计的鲁棒波束形成、以及 RCB 在雷达/声呐/超声/通信中的工程应用。本项目只复现 2003 年两篇原文，不逐一复现后续文献。
- **范围说明**：ICASSP 2003 与 2005 专著章节不在全文核对范围内；后续文献只梳理到方向层面，不做逐条复现。
