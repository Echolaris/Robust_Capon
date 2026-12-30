# 复现考古笔记：实现约定、歧义与差异

## 1. 记号与参数约定

- 导向矢量：`steering_vector.m` 使用
  $$
  a_n=\exp\bigl(-j2\pi(d/\lambda)\sin\theta\cdot n\bigr),\quad n=0,\ldots,M-1,
  $$
  半波长时与论文的 $[1,e^{-j\pi\sin\theta},\ldots]^T$ 一致。若换成 $+j$ 约定，波束方向图会左右翻转，但功率估计不受影响。
- 协方差矩阵包含 SOI 分量（$\sigma_0^2\mathbf{a}_0\mathbf{a}_0^H$ 在 $\mathbf{R}$ 内）。有些文献做自适应训练时会把 SOI 从样本协方差中剔除；本题/论文的数值算例包含 SOI，代码与此一致。有限快拍实验也按包含 SOI 的 $\mathbf{R}$ 生成快拍。
- 噪声功率：`noise_power_dB = 0` 表示 $\mathbf{Q}=\mathbf{I}$；SOI 功率 $20\,\mathrm{dB}$、干扰功率 $40\,\mathrm{dB}$ 均为线性功率取 dB。
- 功率与 dB：`pow2db(x)=10log10(x)`，`db2pow` 为其逆；`pow2db` 对非正值有下限保护。

## 2. 论文未明说或容易踩坑的地方

1. **拉格朗日乘子的倒数关系**：`core/rcb_lagrange.m` 里的变量 `mu` 满足
   $$
   g(\mu)=\sum_i |z_i|^2\left(\frac{\mu}{d_i+\mu}\right)^2=\epsilon,\qquad
   \hat{\mathbf{a}}=V\,\mathrm{diag}\!\left(\frac{d_i}{d_i+\mu}\right)V^H\bar{\mathbf{a}}.
   $$
   与论文中的 $\lambda$ 对照可得 $\mu=1/\lambda$（论文形式为
   $\hat{\mathbf{a}}=\bar{\mathbf{a}}-(\mathbf{I}+\lambda\mathbf{R})^{-1}\bar{\mathbf{a}}$，
   $\sum_i\rho_i/(1+\lambda\gamma_i)^2=\epsilon$）。读代码或对照公式时不要把 `mu` 当成论文的 $\lambda$。
2. **缩放模糊**：优化问题对 $(\sigma^2,\mathbf{a})$ 存在尺度自由度；不校正时 $\tilde\sigma^2$ 会严重高估。仓库用已知范数 $\|\mathbf{a}\|^2=M$ 归一化，并同步把功率乘以 $\|\hat{\mathbf{a}}\|^2/M$。这是论文数值结果能对上 $20\,\mathrm{dB}$ 的关键，不能省略。
3. **$\epsilon$ 的边界**：论文式 (15) 要求 $0<\epsilon<\|\bar{\mathbf{a}}\|^2$。当 $\epsilon\ge\|\bar{\mathbf{a}}\|^2$ 时不确定球包含原点，RCB 问题出现平凡解 $\mathbf{a}=\mathbf{0}$、功率估计无界；这不是“退化为 SCB”。当前 `rcb_lagrange.m` 与 `rcb_ellipsoid.m` 显式报错（`epsilonOutOfRange` / `trivialSolution`），并由 `test_verify.m` Test 9、`test_archaeology.m` Test 7 覆盖。论文数值实验的 $\epsilon$ 都远小于 $\|\bar{\mathbf{a}}\|^2=M=10$。
4. **$\epsilon=0$**：`rcb_lagrange.m` 显式返回 SCB 解（`a_hat=a_bar`）；`run_power_vs_epsilon.m` 在 $\Delta=0$ 时跳过 $\epsilon=0$，避免退化点。`test_verify.m` 的第 7 项专门验证这一退化。
5. **样本协方差与快拍数**：有限快拍实验用
   $$
   \hat{\mathbf{R}}=\frac{1}{L}\sum_{l=1}^{L}\mathbf{x}_l\mathbf{x}_l^H,\qquad
   \mathbf{x}_l\sim\mathcal{CN}(\mathbf{0},\mathbf{R}),
   $$
   由 $\mathbf{R}$ 的 Cholesky 因子生成。$L=M=10$ 时 $\hat{\mathbf{R}}$ 接近奇异，SCB/RCB 方差都很大；这与论文“小样本”叙述方向一致，但具体数值依赖 $L$、$K$ 和随机种子，不能把单次结果当成论文图的精确复现。
6. **SDP 与 SeDuMi**：`core/rcb_sdp.m` 用两个 Hermitian PSD 块和等式约束建模，依赖 SeDuMi；本地已在 `third_party/sedumi` 克隆并编译 mex（该目录被 gitignore，不随仓库分发）。实测 SDP 与拉格朗日法的功率差 $1.49\times10^{-4}\,\mathrm{dB}$、导向矢量相对误差 $8.36\times10^{-5}$，说明 `K.scomplex` 和复数等式约束的实/虚部写法正确。新环境需重新安装 SeDuMi（见 `REPRODUCE.md`）。
7. **特征值排序与数值误差**：MATLAB `eig` 与 Python `np.linalg.eigh` 都返回升序特征值；但特征向量相位不唯一，比较导向矢量时应比较重构后的向量而不是特征向量本身。交叉验证采用 $a_{\mathrm{hat}}$ 的相对误差和功率相对误差。
8. **功率平均方式**：有限快拍汇总对每次试验先算 dB 再取均值/标准差；若需要线性域平均功率，应改为对线性功率取均值后再转 dB，并注明口径。

## 3. 论文版本差异与 lineage

- 短稿（SPL 2003）是 4 页快报，给出 RCB 基本思想、拉格朗日/SDP 求解和数值示例；长文（TSP 2003）给出更完整的理论分析、与对角加载的等价关系和更多数值结果。本仓库当前公式和实验设置主要对齐短稿/长文的共同部分，但 README 和代码中没有逐条标注每条公式来自哪一篇。
- 后续工作（对角线加载、worst-case optimization、SOCP/SDP 鲁棒波束形成等）把 RCB 放在更一般的鲁棒优化框架下；本仓库暂未纳入这些对照，只在 `sim/compare_algorithms.py` 里对比了 LSMI、ESB、DAS 等启发式方法。
- 文献检索范围：comment/erratum 已完成 Crossref 与 IEEE Xplore 核查（见第 7 节）；作者后续论文与 scaling ambiguity 专门讨论不在当前条目范围内。

## 4. 本次新增实验记录

### 4.1 有限快拍蒙特卡洛

命令：

```bash
matlab -batch "main_finite_sample"
python plot/plot_finite_sample.py   # 无 MATLAB 图形环境时绘图
```

设置：$M=10$，$\Delta=0.2^\circ$，$K\in\{1,3,8\}$，快拍 $L\in\{10,20,50,100,200\}$，每个 $(K,L)$ 做 200 次蒙特卡洛，$\epsilon/\epsilon_0\in\{0.5,1.5\}$，随机种子 `20261230`（MATLAB `rng(seed,'twister')`）。

结果摘要（均值，dB）：

| $K$ | $L$ | SCB（失配） | SCB（真实导向） | RCB（$0.5\epsilon_0$） | RCB（$1.5\epsilon_0$） |
|---:|---:|---:|---:|---:|---:|
| 1 | 10 | 4.88 | 7.54 | 19.08 | 19.33 |
| 1 | 50 | 16.17 | 19.09 | 19.86 | 19.87 |
| 1 | 200 | 16.89 | 19.81 | 19.98 | 19.99 |
| 3 | 10 | 4.33 | 7.44 | 17.85 | 18.13 |
| 3 | 50 | 16.46 | 19.06 | 19.68 | 19.69 |
| 3 | 200 | 17.16 | 19.80 | 19.95 | 19.96 |
| 8 | 10 | 6.22 | 7.64 | 11.51 | 12.02 |
| 8 | 50 | 17.86 | 19.09 | 19.22 | 19.25 |
| 8 | 200 | 18.59 | 19.79 | 19.84 | 19.88 |

完整数据见 `results/finite_sample/summary.csv`（不纳入 git）。观察：小快拍时 SCB 严重低估且方差大；RCB 在 $K=1,3$ 时接近真实功率，但 $K=8,L=10$ 时因快拍数等于阵元数、样本协方差病态，RCB 也明显失效。这个边界值得在后续与论文图对照时单独说明。

多种子验证（`main_finite_sample_seeds.m`）：5 个种子（`20261230`–`20261234`），每个 $(K,L)$ 共 1000 次试验；表中数值为均值 ± 按样本标准差计算的 95% 置信区间半宽。输出在 `results/finite_sample_seeds/summary.csv`。

| $K$ | $L$ | SCB（失配，均值±95%CI 半宽，dB） | RCB（$0.5\epsilon_0$，dB） |
|---:|---:|---:|---:|
| 1 | 10 | $4.73\pm0.35$ | $18.98\pm0.11$ |
| 1 | 50 | $16.17\pm0.04$ | $19.83\pm0.04$ |
| 1 | 200 | $16.90\pm0.02$ | $19.96\pm0.02$ |
| 3 | 10 | $5.18\pm0.34$ | $17.95\pm0.13$ |
| 3 | 50 | $16.46\pm0.04$ | $19.68\pm0.04$ |
| 3 | 200 | $17.18\pm0.02$ | $19.93\pm0.02$ |
| 8 | 10 | $6.46\pm0.33$ | $11.60\pm0.25$ |
| 8 | 50 | $17.86\pm0.04$ | $19.23\pm0.04$ |
| 8 | 200 | $18.61\pm0.02$ | $19.85\pm0.02$ |

结论：$K=8,L=10$ 的 RCB 失效在 5 个种子下稳定复现，不是单一种子偶然。

### 4.2 MATLAB/Python 交叉验证

命令：

```bash
PYTHON=/path/to/python matlab -batch "addpath('core','sim','plot','utils'); verify_cross_language()"
```

三组样例（$\Delta=0.2^\circ$，$\epsilon/\epsilon_0=1.5,0.5$；$\Delta=0^\circ$，$\epsilon=0.2$）的功率、乘子和导向矢量相对误差均在 $10^{-14}$ 量级，全部通过。脚本保存在 `sim/verify_cross_language.m` 与 `sim/cross_language_eval.py`。

### 4.3 对角加载与椭球不确定集

命令：

```bash
matlab -batch "test_archaeology"
```

- Test 1：RCB 权重与对角加载权重 $(\mathbf{R}+\mu\mathbf{I})^{-1}\bar{\mathbf{a}}$ 的余弦相似度为 $1.000000000000$，验证了“RCB 等价于精确确定加载量的对角加载”这一论文主张；加载量 $\mu$ 等于 `rcb_lagrange` 返回的二分变量。
- Test 2：$\mathbf{C}=\epsilon\mathbf{I}$ 时 `rcb_ellipsoid` 与 `rcb_lagrange` 的导向矢量、功率相对误差分别为 $1.02\times10^{-12}$、$3.50\times10^{-13}$；椭球乘子满足 $\mu_{\mathrm{ell}}=\mu_{\mathrm{sphere}}/\epsilon$（相对误差 $1.1\times10^{-10}$）。
- Test 3：随机正定椭球 $\mathbf{C}$ 下，约束值误差 $2.66\times10^{-11}$，一阶最优性条件相对残差 $2.37\times10^{-11}$。
- Test 4：安装 SeDuMi 后，SDP 与拉格朗日法的导向矢量相对误差 $8.36\times10^{-5}$、功率相对误差 $5.80\times10^{-5}$（功率差 $1.49\times10^{-4}\,\mathrm{dB}$），两者均收敛。未安装 SeDuMi 时该测试自动跳过。

### 4.4 TSP Fig. 6 / Fig. 8 的种子敏感性

`sim/run_tsp_seed_sensitivity.m` 在 5 个种子（`20261230`–`20261234`）上运行 Fig. 6 与 Fig. 8，结果写入 `results/tsp/seed_sensitivity.csv`：

- Fig. 6 RCB（$\epsilon=0.1$）峰值功率的标准差在 $0.11$–$0.20\,\mathrm{dB}$；SCB 峰值标准差为 $0.47$–$1.44\,\mathrm{dB}$。
- Fig. 8 样本协方差（$N=10$）波束图峰值：球形 RCB 在 $K=1$ 时稳定（标准差 $0.04\,\mathrm{dB}$）；平坦椭球 RCB 的峰值对实现敏感（$K=1$ 时均值 $29.8\,\mathrm{dB}$、标准差 $3.8\,\mathrm{dB}$，$K=8$ 时均值 $10.2\,\mathrm{dB}$、标准差 $1.0\,\mathrm{dB}$）。因此比较 Fig. 8 的具体峰值时应看形状趋势，不能把单次实现的最大值当成论文固定值。


## 5. 后续待办

- 对 TSP Fig. 1 / Fig. 3 的 $N<M$ RCB 点，继续查证作者是否使用了未在文中说明的正则化（例如 $\hat{\mathbf{R}}+\sigma_n^2\mathbf{I}$ 或其他处理）；当前按论文式 (24) 记录为无解。
- 有限快拍实验扩展：SOI 从训练协方差剔除的变体、对角线加载预处理（多种子与 95% 置信区间已补）。
- 增加椭球不确定集的独立构造算例（目前已有 TSP Fig. 7–9 的平坦椭球对照）。

## 6. TSP 长文新增实验与复现差异

### 6.1 实验脚本与参数

- `sim/run_tsp_fig1_3.m`：TSP Fig. 1 / Fig. 3，$M=10$，$\theta_0=0^\circ$，SOI $10\,\mathrm{dB}$，$K=2$ 干扰（$60^\circ,80^\circ$）各 $20\,\mathrm{dB}$，噪声 $0\,\mathrm{dB}$；$\Delta=0^\circ$ 时 $\epsilon=0.5,3.5$，$\Delta=2^\circ$（$\epsilon_0=3.2460$）时 $\epsilon=2.5,4.5$；$N\in\{2,5,10,\ldots,100\}$，100 次蒙特卡洛。
- `sim/run_tsp_fig5.m`：TSP Fig. 5，与 Fig. 4(d) 相同场景（$M=10$，$\theta_0=10^\circ$，$K=2$ 干扰 $60^\circ/80^\circ$，干扰 $20\,\mathrm{dB}$，$\Delta=2^\circ$，$\epsilon=4.5$，$\epsilon_0=3.2460$，假设 $R$ 已知）；固定对角加载量 $=10\times$ 噪声功率；SNR 网格 $-10,\ldots,20\,\mathrm{dB}$。
- `sim/run_tsp_fig6.m`：TSP Fig. 6，五信号功率 $[30,15,40,35,20]\,\mathrm{dB}$，方向 $[-35,-15,0,10,40]^\circ$，每个导向矢量扰动范数平方 $0.05$，$\epsilon=0.03/0.1$，扫描 $-60^\circ\ldots60^\circ$。
- `sim/run_tsp_fig7.m`、`run_tsp_fig8.m`、`run_tsp_fig9.m`：TSP Fig. 7–9，SOI $20\,\mathrm{dB}$、干扰 $40\,\mathrm{dB}$、$K=1\ldots8$、$\Delta=2^\circ$（$\epsilon_0=3.1349$），平坦椭球 $B=[\mathbf{a}(\theta_0+\Delta)-\mathbf{a}(\theta_0+\Delta-\delta),\ \mathbf{a}(\theta_0+\Delta)-\mathbf{a}(\theta_0+\Delta+\delta)]$，$\delta=1.8^\circ$（Fig. 7(a)）或 $2.4^\circ$（Fig. 7(b)、Fig. 8、Fig. 9）；球形 RCB 取 $\epsilon=\max(\|b_1\|^2,\|b_2\|^2)$。

### 6.2 对照结果

`sim/compare_paper_figures.py` 把 `results/tsp/paper_figure_readouts.csv`（从论文嵌入图读取的锚点，人工读数约 $\pm0.5\,\mathrm{dB}$）与仿真结果连接，输出 `results/tsp/paper_comparison.csv`。67 个可比锚点的绝对差中位数 $0.17\,\mathrm{dB}$，最大 $3.79\,\mathrm{dB}$（Fig. 3(a) $N=10$ 的 SCB，样本协方差病态、方差大）。Fig. 5 的加载量、SINR、功率与 Fig. 7–9 的曲线均与论文一致。

### 6.3 两个实现约定

1. **固定对角加载的功率估计**：Fig. 5(e,f) 中固定加载的功率不是 $1/(\bar{\mathbf{a}}^H(\mathbf{R}+\beta\mathbf{I})^{-1}\bar{\mathbf{a}})$，而是加载权重 $\mathbf{w}=(\mathbf{R}+\beta\mathbf{I})^{-1}\bar{\mathbf{a}}$ 归一化后的实际输出功率 $\mathbf{w}^H\mathbf{R}\mathbf{w}$。用后者才能对上图中 SNR 20 dB 处约 $3.5\,\mathrm{dB}$（Fig. 5(e)）和约 $-7\,\mathrm{dB}$（Fig. 5(f)）的读数。
2. **Fig. 5 的 SNR 范围**：PDF 文本抽取丢失了负号；图中横轴为 $-10\ldots20\,\mathrm{dB}$，对应噪声固定 0 dB 时 SOI 功率 $-10\ldots20\,\mathrm{dB}$，以及 SOI 固定 10 dB 时噪声功率 $-10\ldots20\,\mathrm{dB}$。

### 6.4 复现差异：$N<M$ 的 RCB

TSP Fig. 1 / Fig. 3 的 RCB 点在 $N=2,5$ 时也画出了约 $7$–$9\,\mathrm{dB}$ 的值。按论文式 (24)，若 $\hat{\mathbf{R}}$ 秩亏（$N<M$），零特征值对应项 $\rho_i=|\mathbf{u}_i^H\bar{\mathbf{a}}|^2$ 在 $g(\lambda)$ 中不随 $\lambda$ 衰减，$g(\lambda)$ 的下界为零特征值子空间投影
$$
g_\infty=\sum_{\gamma_i=0}\rho_i.
$$
当 $\epsilon<g_\infty$ 时不存在 $\lambda>0$ 使 $g(\lambda)=\epsilon$；对 $N=2,5$ 且 $\epsilon=0.5$ 或 $2.5$，该条件通常不满足。等价地，SDP 约束要求 $\mathbf{a}$ 落在 $\hat{\mathbf{R}}$ 的值域内，而 $\|\mathbf{a}-\bar{\mathbf{a}}\|^2\le\epsilon$ 的球与值域不相交。因此论文图中 $N<M$ 的 RCB 点无法由文中公式直接得到，推测作者使用了未说明的样本协方差正则化或不同的数值实现；本仓库在 `run_tsp_fig1_3.m` 中对 $N<M$ 记录 NaN，并在对照表中标注。$N\ge M$ 的 RCB 点与论文一致（如 Fig. 1(a) $N=20$：$9.63$ vs 图中约 $9.9\,\mathrm{dB}$）。

## 7. 检索记录与公开复现调查

检索日期：2026-12-30。

| 渠道 | 检索式/入口 | 结果 |
|---|---|---|
| Crossref | `/works/{doi}` 元数据（两个 2003 DOI） | `relation` 均为空对象，`update-to` 均为空；另做标题检索亦未见公开 comment/erratum |
| OpenAlex | DOI `10.1109/TSP.2003.812831` | 被引 1588 次，FWCI 47.6 |
| OpenAlex | DOI `10.1109/LSP.2003.811637` | 被引 429 次，FWCI 17.4 |
| OpenAlex | DOI `10.1109/ICASSP.2003.1199947` | 被引 38 次，FWCI 0.45 |
| GitHub 仓库搜索 | `robust capon beamforming` | 1 个仓库：`nicocamba/multiantenna-robust-capon`（Python 学习型复现，0 star） |
| GitHub 仓库搜索 | `robust capon` | 2 个仓库：上述仓库与 `Echolaris/Robust_Capon`（本仓库） |
| GitHub 仓库搜索 | `robust adaptive beamforming` | 14 个仓库，多为算法实现/论文代码，未发现同格式的“主张—代码—实验审计”考古仓库 |
| GitHub 仓库搜索 | `reproduction archaeology`、`replication archaeology`、`算法考古` | 结果多为真实考古学或通用可复现研究；相邻项目如 `Hassanforeman/subsurface-sar-tomo`、`nickfast2025/AlgoDig`、`PaddySun/Stu-Agent-OmniArch` |
| IEEE Xplore `/rest/search` | `"Robust Capon"`（取回全部 6 页共 148 条）、精确 comment/correction/erratum/corrigendum 标题与 `"Erratum" "Capon"` 等 | 未发现针对两篇 2003 论文的 comment/erratum；`"Robust Capon"` 的 148 条结果中没有标题含 comment/correction/erratum/corrigendum 的文献；精确查询返回 0 条 |

补充说明：IEEE Xplore 的网页搜索结果由 `/rest/search` 接口返回；两个目标条目在结果中的 `articleNumber` 分别为 1206680（TSP）和 1198667（SPL），文档页未在静态 HTML 中给出额外评论链接。Crossref 的 `relation`/`update-to` 与 IEEE Xplore 检索结论一致，但不能排除未以 comment/erratum 命名的引用或评论。

GitHub 仓库搜索只匹配仓库名/描述/README，未做需要认证的 code search；检索存在遗漏。OpenAlex 引用数（TSP 1588）与 IEEE Xplore 自身引用数（1319）口径不同，均仅作公开指标参考。
