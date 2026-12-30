# 审计表：论文主张 → 代码 → 实验 → 结论

本表逐项记录论文中的主张、对应实现、验证实验与当前状态。状态分为：

- **已复现**：代码实现与实验均验证，且与论文结论一致；
- **部分复现**：实现存在并做了数值验证，但缺少论文级别的完整对照；
- **未验证**：受依赖或环境限制，尚未完成；
- **新发现**：本次复现中观察到、论文未明确量化的边界现象。

| 编号 | 论文主张/公式 | 依据 | 代码/实验 | 当前结果 | 状态 |
|---|---|---|---|---|---|
| A1 | 阵列信号模型与半波长 ULA 导向矢量 | `paper.md` 第 2 节；短稿/长文数值设置 | `core/steering_vector.m`、`core/generate_covariance.m`、`test_verify.m` Test 1/3 | 导向矢量、Hermitian 正定协方差、$\epsilon_0=0.033202$ 均通过 | 已复现 |
| A2 | SCB 功率估计 $\hat\sigma^2=1/(a^H R^{-1} a)$ | `paper.md` 第 2 节 | `core/scb_power.m`、`test_verify.m` Test 4 | 真实导向矢量下 $20.00\,\mathrm{dB}$，与真实功率一致 | 已复现 |
| A3 | RCB 球形不确定集优化与拉格朗日求解 | `paper.md` 第 2 节；`notes.md` 第 2 节 | `core/rcb_lagrange.m`、`test_verify.m` Test 6/7 | 约束误差 $7.0\times10^{-11}$，$\epsilon=0$ 退化为 SCB | 已复现 |
| A4 | 缩放模糊校正：$\|\hat a\|^2=M$ 并同步缩放功率 | `notes.md` 第 2 节 | `core/scaling_correction.m`、`test_verify.m` Test 5/8 | 校正前后功率差可区分，校正后 $20.005\,\mathrm{dB}$ | 已复现 |
| A5 | RCB 等价于对角加载 Capon，加载量由 $\epsilon$ 确定 | `paper.md` 第 2 节；`notes.md` 第 2 节 | `test_archaeology.m` Test 1 | RCB 权重与 $(\mathbf{R}+\mu\mathbf{I})^{-1}\bar a$ 方向余弦相似度 $1.000000000000$ | 已复现 |
| A6 | 椭球不确定集 $(\mathbf{a}-\bar{\mathbf{a}})^H\mathbf{C}^{-1}(\mathbf{a}-\bar{\mathbf{a}})\le1$ | `paper.md` 第 2 节 | `core/rcb_ellipsoid.m`、`core/rcb_flat_ellipsoid.m`、`test_archaeology.m` Test 2/3/5/6 | $\mathbf{C}=\epsilon\mathbf{I}$ 时与球形解误差 $\sim10^{-12}$；一般椭球约束误差 $2.7\times10^{-11}$、KKT 相对残差 $2.4\times10^{-11}$；平坦椭球与 TSP Fig. 7–9 对照 | 已复现 |
| A7 | 理论协方差数值算例：$\Delta=0^\circ,0.2^\circ$，$K=1\ldots8$，$\epsilon$ 扫描 | `paper.md` 第 4 节 | `main_simulation.m`、`sim/run_power_vs_epsilon.m` | 无头运行全部完成；SCB 失配时约 $17.1/17.4/18.8\,\mathrm{dB}$（$K=1/3/8$），RCB 恢复到 $20\,\mathrm{dB}$ 附近 | 已复现 |
| A8 | SCB vs RCB 波束方向图 | `paper.md` 第 4 节 | `sim/run_beam_pattern.m`、`main_simulation.m` | 计算完成；无头环境跳过绘图 | 已复现（数值） |
| A9 | SDP 与拉格朗日法一致 | `paper.md` 第 3 节 | `core/rcb_sdp.m`、`main_simulation.m` Scenario C、`test_archaeology.m` Test 4 | 本地编译 SeDuMi 后：功率差 $1.49\times10^{-4}\,\mathrm{dB}$，导向矢量相对误差 $8.36\times10^{-5}$，功率相对误差 $5.80\times10^{-5}$ | 已复现 |
| A10 | 有限快拍下 RCB 的鲁棒性（论文“小样本”叙述） | `paper.md` 第 4 节；`notes.md` 第 4 节 | `main_finite_sample.m`、`sim/run_finite_sample.m` | 200 次蒙特卡洛：$K=1,3$ 时 RCB 接近 $20\,\mathrm{dB}$；$K=8,L=10$ 时 RCB 仅约 $11.5$–$12.0\,\mathrm{dB}$ | 已复现 + 新发现 |
| A11 | MATLAB 与 Python 实现一致 | `paper.md` 第 3 节 | `sim/verify_cross_language.m`、`sim/cross_language_eval.py` | 3 组样例功率/乘子/导向矢量相对误差 $\sim10^{-14}$ | 已复现 |
| A12 | 论文版本与公开勘误信息 | `paper.md` 第 1 节 | Crossref 元数据 + IEEE Xplore `/rest/search`（2026-12-30） | 确认 SPL/TSP/ICASSP/专著章节 DOI；Crossref `relation`/`update-to` 为空；IEEE Xplore `"Robust Capon"` 148 条结果标题及精确 comment/erratum 查询均无 comment/erratum | 已复现（检索非绝对穷尽） |
| A13 | TSP Fig. 1 / Fig. 3：SCB、RCB 功率 vs 快拍数 $N$ | `paper.md` 第 4 节；TSP Sec. IV | `sim/run_tsp_fig1_3.m` | $N\ge M$ 与论文一致（如 Fig. 1(a) $N=20$：$9.63$ vs 约 $9.9\,\mathrm{dB}$）；$N<M$ 时论文式 (24) 在秩亏 $\hat{\mathbf{R}}$ 上无解，记录为 NaN | 部分复现 + 新发现 |
| A14 | TSP Fig. 5：固定对角加载 vs RCB（加载量、SINR、功率） | `paper.md` 第 4 节；TSP Sec. IV | `sim/run_tsp_fig5.m` | 加载量 SNR 20 dB 约 $1699$（图中约 $1700$）；SINR、功率曲线一致；固定加载功率用 $w^H R w$ | 已复现 |
| A15 | TSP Fig. 6：五信号成像示例 | `paper.md` 第 4 节；TSP Sec. IV | `sim/run_tsp_fig6.m` | 5 个峰位与峰高与图中一致（$30,15,40,35,20\,\mathrm{dB}$）；SCB 严重低估，DAS 分辨率差 | 已复现 |
| A16 | TSP Fig. 7 / Fig. 8 / Fig. 9：平坦椭球 vs 球形 RCB vs SCB | `paper.md` 第 4 节；TSP Sec. IV | `core/rcb_flat_ellipsoid.m`、`sim/run_tsp_fig7.m`、`run_tsp_fig8.m`、`run_tsp_fig9.m` | Fig. 7 flat $19.6$–$20.4\,\mathrm{dB}$；Fig. 9 K=1/8 与图中一致 | 已复现 |
| A17 | 论文图表逐点数值对照 | `docs/methodology.md` | `results/tsp/paper_figure_readouts.csv`、`sim/compare_paper_figures.py` | 67 个可比锚点，绝对差中位数 $0.17\,\mathrm{dB}$，最大 $3.79\,\mathrm{dB}$（Fig. 3(a) $N=10$ SCB 病态） | 已补（人工读图锚点，非全自动数字化） |
| A18 | $\epsilon\ge\|\bar{\mathbf{a}}\|^2$ 的边界行为 | `paper.md` 式 (15)；TSP 式 (36) | `core/rcb_lagrange.m`、`core/rcb_ellipsoid.m`、`test_verify.m` Test 9、`test_archaeology.m` Test 7 | 显式报错（平凡解 $\mathbf{a}=0$，功率无界），不再静默发散 | 已修正 |

## 关键差异与限制

1. **论文中的图/表数值对照方式**：`results/tsp/paper_comparison.csv` 使用人工从论文嵌入图读取的锚点（约 $\pm0.5\,\mathrm{dB}$），不是全自动曲线数字化；Fig. 6 的扰动实现依赖随机种子，峰高可能有 $1\,\mathrm{dB}$ 级波动。
2. **SDP 路径**：本地已从 GitHub 克隆 SeDuMi 到 `third_party/sedumi`（gitignored）并编译 mex，`core/rcb_sdp.m` 与拉格朗日法在 Scenario C/Test 4 中一致；新环境需重新安装 SeDuMi，见 `REPRODUCE.md`。
3. **平坦椭球与球形约束**：TSP Fig. 7–9 已用 `core/rcb_flat_ellipsoid.m` 复现；球形约束的 $\epsilon$ 按论文取 $B$ 两列范数平方的较大者。
4. **有限快拍的新发现**：$K=8, L=10$（快拍数等于阵元数）时样本协方差接近奇异，RCB 也明显失效；TSP Fig. 1/3 的 $N<M$ 段则因秩亏 $\hat{\mathbf{R}}$ 使式 (24) 无解，论文未说明其处理方式。
5. **随机性**：有限快拍与 TSP 蒙特卡洛依赖种子和试验次数；当前固定种子 `20261230`、200 次（有限快拍）或 100 次（TSP），重跑应一致。
