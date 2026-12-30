# 论文档案：Robust Capon Beamforming (2003)

## 1. 原始文献

| 条目 | 内容 |
|---|---|
| 短稿 | P. Stoica, Z. Wang, J. Li, "Robust Capon Beamforming," *IEEE Signal Processing Letters*, vol. 10, no. 6, pp. 172–175, June 2003. DOI: [10.1109/LSP.2003.811637](https://doi.org/10.1109/LSP.2003.811637) |
| 长文 | J. Li, P. Stoica, Z. Wang, "On robust Capon beamforming and diagonal loading," *IEEE Transactions on Signal Processing*, vol. 51, no. 7, pp. 1702–1715, July 2003. DOI: [10.1109/TSP.2003.812831](https://doi.org/10.1109/TSP.2003.812831) |
| 会议版 | J. Li, P. Stoica, Z. Wang, "On robust Capon beamforming and diagonal loading," *ICASSP 2003*, vol. V, pp. 337–340. DOI: [10.1109/ICASSP.2003.1199947](https://doi.org/10.1109/ICASSP.2003.1199947) |
| 后续专著章节 | P. Stoica, Z. Wang, J. Li, "Robust Capon Beamforming," in *Robust Adaptive Beamforming*, Wiley, 2005, ch. 3, pp. 91–200. DOI: [10.1002/0471733482.ch3](https://doi.org/10.1002/0471733482.ch3) |

作者顺序在短稿和长文之间不同（短稿 Stoica–Wang–Li，长文 Li–Stoica–Wang）。两篇内容高度重叠，引用时应写明使用的是哪一篇的公式和实验设置。Crossref 标题检索（2026-12-30）未发现针对这两篇的公开 comment/erratum；检索不是穷尽的，投稿或正式引用前应再核对 IEEE Xplore 记录。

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
| 缩放模糊校正 | `core/scaling_correction.m` | 归一化 $\|\hat{\mathbf{a}}\|^2=M$，并同步缩放功率 |
| 对角加载等价验证 | `test_archaeology.m` Test 1 | 验证权重与 $(\mathbf{R}+\mu\mathbf{I})^{-1}\bar{\mathbf{a}}$ 同向 |
| SDP 交叉验证 | `core/rcb_sdp.m` | 需 SeDuMi；本地已安装，Scenario C / Test 4 与拉格朗日法一致 |
| 最小不确定半径 $\epsilon_0$ | `utils/compute_epsilon0.m` | $\epsilon_0=\|\mathbf{a}(\theta_0)-\mathbf{a}(\theta_0+\Delta)\|^2$ |
| 功率–$\epsilon$ 扫描 | `sim/run_power_vs_epsilon.m` | $\Delta=0,0.2^\circ$，$K=1\ldots8$ |
| 波束方向图 | `sim/run_beam_pattern.m` | SCB vs RCB |
| 有限快拍蒙特卡洛 | `sim/run_finite_sample.m`、`main_finite_sample.m` | 本次新增，见 `notes.md` 第 4 节 |
| MATLAB/Python 一致性 | `sim/verify_cross_language.m`、`sim/cross_language_eval.py` | 本次新增 |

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
| 椭球不确定集 | 已实现并验证退化与 KKT（`test_archaeology.m` Test 2/3）；无数值算例对照 |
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
- 椭球不确定集：`core/rcb_ellipsoid.m` 在 $\mathbf{C}=\epsilon\mathbf{I}$ 时与球形解一致（相对误差 $\sim10^{-12}$）；一般椭球满足约束误差 $2.7\times10^{-11}$、KKT 相对残差 $2.4\times10^{-11}$。论文的数值算例只用了球形约束，椭球部分没有对应的论文数值图可比对。
- SDP 与拉格朗日法：安装 SeDuMi 后，`test_archaeology.m` Test 4 与 `main_simulation.m` Scenario C 均通过；功率差约 $1.5\times10^{-4}\,\mathrm{dB}$，导向矢量相对误差 $8.4\times10^{-5}$，与论文“两者一致”的结论相符。
- TSP 长文数值实验：Fig. 5（固定对角加载）、Fig. 6（五信号成像）、Fig. 7–9（平坦椭球 vs 球形）均已复现，锚点对照见 `results/tsp/paper_comparison.csv`，中位绝对差 $0.17\,\mathrm{dB}$。
- **复现差异**：TSP Fig. 1 / Fig. 3 中 $N<M$ 的 RCB 点在论文图上约为 $7$–$9\,\mathrm{dB}$，但论文式 (24) 在秩亏 $\hat{\mathbf{R}}$ 上要求 $\epsilon$ 大于零特征值子空间投影，否则无 $\lambda>0$ 解；本仓库按原式记录为 NaN，未用未记录的正则化强行拟合。详见 `notes.md` 第 6 节。
- **实现细节**：Fig. 5 中固定对角加载的功率估计采用加载权重的实际输出功率 $w^H\mathbf{R}w$（而 RCB 用式 (28) 的缩放校正功率）；这是由图中数值反推确认的约定。
