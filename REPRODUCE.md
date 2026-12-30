# 复现说明（REPRODUCE）

本仓库的复现实验分五类：基础验证、考古验证、理论协方差仿真、有限快拍蒙特卡洛、MATLAB/Python 交叉验证。

## 环境

- MATLAB R2020b 或更高版本（本机验证：R2025a，Linux/WSL2）
- Python 3.9+，`numpy>=1.24`、`matplotlib>=3.7`（见 `requirements.txt`）
- 可选：SeDuMi（SDP 对比）— `git clone https://github.com/SQLP/SeDuMi.git third_party/sedumi`，然后 `cd third_party/sedumi && matlab -batch "install_sedumi"`；`main_simulation.m` 和 `test_archaeology.m` 会自动把 `third_party/sedumi` 加入路径（若存在）
- 无图形界面的 WSL/服务器上，MATLAB 绘图可能因缺少 X 显示而退出；此时只跑计算，再用 Python 绘图脚本生成图片。

## 1. 基础验证

```bash
matlab -batch "addpath('core','sim','plot','utils'); test_verify"
```

当前 `test_verify.m` 覆盖导向矢量、$\epsilon_0$、协方差矩阵、SCB、缩放校正、RCB 收敛与约束满足、$\epsilon=0$ 退化、功率扫描输出一致性。

考古新增验证：

```bash
matlab -batch "test_archaeology"
```

覆盖对角加载等价、椭球不确定集退化为球形解、一般椭球约束满足与一阶最优性条件；若检测到 `third_party/sedumi`，还会比较 SDP 与拉格朗日解。

## 2. 理论协方差仿真（论文数值算例）

```bash
matlab -batch "main_simulation"
```

输出保存在 `results/`。若未安装 SeDuMi，SDP 对比会自动跳过。

## 3. 有限快拍蒙特卡洛

```bash
matlab -batch "main_finite_sample"
```

默认参数：$K\in\{1,3,8\}$，$L\in\{10,20,50,100,200\}$，每个 $(K,L)$ 200 次试验，$\Delta=0.2^\circ$，$\epsilon/\epsilon_0\in\{0.5,1.5\}$，随机种子 `20261230`。结果写入 `results/finite_sample/summary.csv` 和 `summary.mat`。

无 MATLAB 图形环境时用 Python 绘图：

```bash
python plot/plot_finite_sample.py
```

输出 `results/finite_sample/finite_sample_power.png`。

## 4. MATLAB/Python 交叉验证

```bash
PYTHON=/path/to/python matlab -batch "addpath('core','sim','plot','utils'); verify_cross_language()"
```

`PYTHON` 需指向已安装 `numpy` 的 Python；省略时使用环境变量 `PYTHON` 或 `python3`。结果保存在 `results/cross_language/`。

## 5. 文献与考古笔记

- `paper.md`：两篇 2003 年论文的出处、模型、公式与代码对应、实验复现状态
- `notes.md`：记号歧义、实现陷阱、论文版本差异、新增实验记录与待办
- `audit.md`：主张—代码—实验—结论逐项审计表
- `docs/methodology.md`：复现考古方法与完成度清单
- `docs/provenance.md`：来源、环境、随机性记录
- `archive/course-deliverables/`：原课程作业展示材料（历史归档）

也可以用 `make test`、`make test-arch`、`make sim`、`make finite`、`make cross`、`make plot-finite` 或 `make all` 运行（`PYTHON` 变量指定带 numpy/matplotlib 的解释器）。
