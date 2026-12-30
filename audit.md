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
| A6 | 椭球不确定集 $(\mathbf{a}-\bar{\mathbf{a}})^H\mathbf{C}^{-1}(\mathbf{a}-\bar{\mathbf{a}})\le1$ | `paper.md` 第 2 节 | `core/rcb_ellipsoid.m`、`test_archaeology.m` Test 2/3 | $\mathbf{C}=\epsilon\mathbf{I}$ 时与球形解误差 $\sim10^{-12}$；一般椭球约束误差 $2.7\times10^{-11}$、KKT 相对残差 $2.4\times10^{-11}$ | 部分复现（无数值算例对照） |
| A7 | 理论协方差数值算例：$\Delta=0^\circ,0.2^\circ$，$K=1\ldots8$，$\epsilon$ 扫描 | `paper.md` 第 4 节 | `main_simulation.m`、`sim/run_power_vs_epsilon.m` | 无头运行全部完成；SCB 失配时约 $17.1/17.4/18.8\,\mathrm{dB}$（$K=1/3/8$），RCB 恢复到 $20\,\mathrm{dB}$ 附近 | 已复现 |
| A8 | SCB vs RCB 波束方向图 | `paper.md` 第 4 节 | `sim/run_beam_pattern.m`、`main_simulation.m` | 计算完成；无头环境跳过绘图 | 已复现（数值） |
| A9 | SDP 与拉格朗日法一致 | `paper.md` 第 3 节 | `core/rcb_sdp.m`、`main_simulation.m` Scenario C、`test_archaeology.m` Test 4 | 本地编译 SeDuMi 后：功率差 $1.49\times10^{-4}\,\mathrm{dB}$，导向矢量相对误差 $8.36\times10^{-5}$，功率相对误差 $5.80\times10^{-5}$ | 已复现 |
| A10 | 有限快拍下 RCB 的鲁棒性（论文“小样本”叙述） | `paper.md` 第 4 节；`notes.md` 第 4 节 | `main_finite_sample.m`、`sim/run_finite_sample.m` | 200 次蒙特卡洛：$K=1,3$ 时 RCB 接近 $20\,\mathrm{dB}$；$K=8,L=10$ 时 RCB 仅约 $11.5$–$12.0\,\mathrm{dB}$ | 已复现 + 新发现 |
| A11 | MATLAB 与 Python 实现一致 | `paper.md` 第 3 节 | `sim/verify_cross_language.m`、`sim/cross_language_eval.py` | 3 组样例功率/乘子/导向矢量相对误差 $\sim10^{-14}$ | 已复现 |
| A12 | 论文版本与公开勘误信息 | `paper.md` 第 1 节 | Crossref 标题检索（2026-12-30） | 确认 SPL/TSP/ICASSP/专著章节 DOI；未发现公开 comment/erratum | 部分复现（检索非穷尽） |

## 关键差异与限制

1. **论文中的图/表数值尚未逐点数字化**：当前对比的是趋势与关键量级；`paper.md` 第 4 节已列出待补项。
2. **SDP 路径**：本地已从 GitHub 克隆 SeDuMi 到 `third_party/sedumi`（gitignored）并编译 mex，`core/rcb_sdp.m` 与拉格朗日法在 Scenario C/Test 4 中一致；新环境需重新安装 SeDuMi，见 `REPRODUCE.md`。
3. **椭球不确定集没有论文数值算例**：实现与 KKT 验证完成，但没有与论文图对照的算例数据。
4. **有限快拍的新发现**：$K=8, L=10$（快拍数等于阵元数）时样本协方差接近奇异，RCB 也明显失效；论文的数值算例主要使用理论协方差，未量化这一边界。
5. **随机性**：有限快拍结果依赖种子和试验次数；当前固定种子 `20261230`、200 次试验，重跑应一致。
