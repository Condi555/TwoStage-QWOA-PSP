# A Two-Stage Quantum Walk-based Optimization Framework for Protein Structure Prediction


This repository contains the source code for reproducing the figures and results in the following paper:

> **Two-Stage Quantum-Walk Algorithm for Constrained Combinatorial Optimization: Protein Folding on a Tetrahedral Lattice**
> Kang Xu, Mathieu Roget, Kaushika De Silva, Cédric Damour, Yusen Wu, Frederic Cadet, and Jingbo B. Wang
> [arXiv:2612.34632](https://arxiv.org/abs/2612.34632)

本仓库包含复现论文全部数值结果所需的代码和数据。所有量子态都用态矢量精确模拟，没有测量采样，也没有噪声。

框架分两个阶段：

- **Stage I**（`exp1_saw_preparation/`）求解自回避行走（SAW）问题。用带启发式初始化的 NVQWOA 最小化重叠代价 $Q_\mathrm{I}$，制备 **anchor state** $|r\rangle$，它的振幅集中在可行（自回避）构型上。Stage I 只依赖链长 $N$，同一长度的所有序列共用一个 anchor state。
- **Stage II**（`exp2_whole_scheme/`）对每条序列求解蛋白质结构预测（PSP）问题。从 $|r\rangle$ 出发，量子行走交替施加代价层 $e^{-i\gamma Q_\mathrm{II}}$ 和 **anchor mixer** $e^{-itH_r}$，其中 $H_r=|r\rangle\langle r|$。完整方法称为 **AQWOA**，并与三个消融方法比较。

`appendix_stage1_initialization/` 文件夹是论文附录中的两项研究，考察 Stage I 对起始点的依赖，说明为什么采用启发式初始化（论文中的 *favorable start*）。

下面所有命令都在本文件夹（README 所在的文件夹）中运行，所有路径都相对于本文件夹。

---

## 快速开始

```
pip install -r requirements.txt
```

用独立的参考实现检查模拟代码（约 5 秒）：

```
python src/self_test.py
```

从已保存的结果重新生成论文中的全部图和表（几秒钟，不重新优化）：

```
python exp1_saw_preparation/plot_stage1_depth.py
python exp2_whole_scheme/plot_warmstart.py
python exp2_whole_scheme/plot_ablation_strips.py
python exp2_whole_scheme/plot_depth.py
python exp2_whole_scheme/replay_layers.py
python exp2_whole_scheme/table_folding.py
python appendix_stage1_initialization/plot_random_start.py
python appendix_stage1_initialization/plot_landscape.py
```

从头重跑实验，见[复现步骤](#复现步骤)。

---

## 文件结构

```
Two-Stage-Quantum-Walk-based-Optimization-Framework/
├── README.md, README_zh.md        说明文件（英文 / 中文）
├── requirements.txt               所有结果使用的软件包版本
├── src/                           公共代码
│   ├── problem.py                 格点与转角编码、Q_I 和 Q_II、惩罚权重、序列与随机初值
│   ├── stage1.py                  Stage I：NVQWOA（integer mixer、线性调度）-> anchor state |r>
│   ├── stage1_starts.py           从任意起始点运行 Stage I，integer 或 binary mixer（附录研究）
│   ├── stage2.py                  Stage II：integer mixer 与 anchor mixer、CVaR、伴随梯度、单次优化
│   ├── self_test.py               与独立参考实现的对照检查
│   ├── plot_style.py              作图样式
│   └── mj_matrix.txt              Miyazawa–Jernigan 接触能
├── exp1_saw_preparation/          Stage I
│   ├── prepare_anchors.py         N = 6..11、p1 = 20 的 anchor state（供 Stage II 使用）
│   ├── run_depth_scan.py          N = 5..13、p1 = 5, 10, 20, 40 的 Stage I（论文的 Stage I 图）
│   ├── plot_stage1_depth.py       论文的 Stage I 图
│   ├── anchors/                   anchor_N6.npz .. anchor_N11.npz、stage1_anchors.json
│   ├── results/stage1_depth.json  深度扫描结果
│   ├── figures/                   fig_exp1_saw_depth.(png|pdf|svg)
│   └── run_log.txt                深度扫描的运行日志
├── exp2_whole_scheme/             Stage II（完整的两阶段框架）
│   ├── run_stage2.py              主实验：4 种方法 × N = 6..11 × 每个长度 50 条序列 × p2 = 5, 10, 20, 30
│   ├── table_folding.py           论文表 tab:folding
│   ├── table_mean_sd.py           每种方法、每个 N 和 p2 的均值 ± SD
│   ├── plot_warmstart.py          论文的 warm-start 图
│   ├── plot_ablation_strips.py    论文的消融图 fig:ablation
│   ├── plot_depth.py              论文的深度图 fig:depth
│   ├── replay_layers.py           优化后的 AQWOA 线路逐层的 P_F，论文图 fig:res_full
│   ├── results/                   results.csv（4800 次运行，论文数据）、run_config.json、replay_layers_N11_p2_30.json
│   ├── results_seed20261213/      换一个主种子重复的同一实验（稳健性检查）
│   ├── tables/                    tab_folding_p2_30.tex、mean_sd.md、mean_sd.csv
│   └── figures/                   论文的 Stage II 图（png 和 pdf）
└── appendix_stage1_initialization/
    ├── run_random_start.py        每个长度 30 个随机起始点，N = 5..13，p1 = 20
    ├── plot_random_start.py       论文附录图 fig:random_start
    ├── run_landscape.py           随机起始点和 18 × 18 网格起始点，N = 6..8，两种 mixer
    ├── plot_landscape.py          论文附录图 fig:anchor_landscape
    ├── results/                   random_start.csv、landscape_random.csv、landscape_grid.csv
    └── figures/                   两张附录图（png 和 pdf）
```

**论文中的图表与对应脚本**

| 论文中的图表 | 脚本 | 输出 |
|---|---|---|
| Stage I 图（anchor state 的 P_F，N = 5–13，p1 = 5/10/20/40） | `exp1_saw_preparation/plot_stage1_depth.py` | `exp1_saw_preparation/figures/fig_exp1_saw_depth.*` |
| warm-start 图（integer mixer，uniform 与 anchor 初态对比，p2 = 20） | `exp2_whole_scheme/plot_warmstart.py` | `exp2_whole_scheme/figures/fig_warmstart_p2_20_integer.*` |
| 消融图 `fig:ablation`（N = 6–8，p2 = 20） | `exp2_whole_scheme/plot_ablation_strips.py` | `exp2_whole_scheme/figures/fig_framework_strips_N6-8_p2_20.*` |
| 深度图 `fig:depth`（N = 9–11，p2 = 5–30） | `exp2_whole_scheme/plot_depth.py` | `exp2_whole_scheme/figures/fig_framework_depth_N9-11.*` |
| 逐层可行概率图 `fig:res_full`（AQWOA，N = 11，p2 = 30） | `exp2_whole_scheme/replay_layers.py` | `exp2_whole_scheme/figures/fig_replay_layers_N11_p2_30.*` |
| 表 `tab:folding`（N = 6–11，p2 = 30） | `exp2_whole_scheme/table_folding.py` | `exp2_whole_scheme/tables/tab_folding_p2_30.tex` |
| 附录图 `fig:random_start`（随机起始点，N = 5–13，p1 = 20） | `appendix_stage1_initialization/plot_random_start.py` | `appendix_stage1_initialization/figures/fig_appendix_random_start.*` |
| 附录图 `fig:anchor_landscape`（起始点分布与 favorable start 的选取，N = 6–8） | `appendix_stage1_initialization/plot_landscape.py` | `appendix_stage1_initialization/figures/fig_2_anchor_landscape.*` |
| 框架示意图和动机图 | 无（手绘） | — |

**论文与代码中的方法名**（`results.csv` 的 `arm` 列）

| 论文 | 代码 | 初态 | Mixer |
|---|---|---|---|
| Standard QWOA | `uniform_integer` | uniform $\|s\rangle$ | integer $H_\mathrm{int}$ |
| Anchor + Integer mixer | `anchor_integer` | anchor $\|r\rangle$ | integer $H_\mathrm{int}$ |
| Uniform + Anchor mixer | `uniform_anchor_mixer` | uniform $\|s\rangle$ | anchor $H_r$ |
| AQWOA | `anchor_qwoa` | anchor $\|r\rangle$ | anchor $H_r$ |

---

## 问题设置（`src/problem.py`）

**编码。** 长度为 $N$ 的链在四面体格点上有 $N-1$ 个键，每个键取四个方向 $a\in\{0,1,2,3\}$ 之一。前两个转角固定为 $(0,1)$，以消除格点对称性，剩下 $N-3$ 个自由转角组成转角串 $x$。每个转角用两个量子比特存储（标签 $=2q_\mathrm{odd}+q_\mathrm{even}$），寄存器共有 $n_t=2(N-3)$ 个量子比特（$N=6,\dots,11$ 时为 6、8、10、12、14、16）。基矢按大端序排列：第一个自由转角对应最高位的一对量子比特。

**几何。** 在四轴表示中，第 $k$ 个键的位移为 $(-1)^k e_{a_k}\in\mathbb{Z}^4$，各残基位置是位移的累加。平方距离 $d(i,j)=\|r_i-r_j\|^2$ 为 0 表示两个残基占据同一格点，为 1 表示它们是格点近邻。

**Stage I 代价。** $Q_\mathrm{I}=\sum_x C_\mathrm{SAW}(x)|x\rangle\langle x|$，其中 $C_\mathrm{SAW}(x)$ 是 $d(i,j)=0$ 的残基对数（包括回折）。可行集 $\mathcal{F}=\{x: C_\mathrm{SAW}(x)=0\}$；$N=6,\dots,11$ 时，它在 $4^{N-3}$ 个转角串中分别包含 27、79、233、683、2005、5849 个。

**Stage II 代价。** $Q_\mathrm{II}=Q_\mathrm{int}+\lambda_N Q_\mathrm{I}$，相互作用能为 $E_\mathrm{int}(x)=\sum_{(i,j)\in\mathcal{C}}\epsilon_{s_is_j}\,[d(i,j)=1]$。

- 接触对：$\mathcal{C}=\{(i,j): j\ge i+5,\ j-i\ \text{为奇数}\}$。
- $\epsilon$：`src/mj_matrix.txt` 中的 Miyazawa–Jernigan 能量（上三角，残基顺序 `CMFILVWYAGTSNQDEHRKP`），取值从 −7.37（L–L）到 −0.12，全部为负。
- 惩罚权重：$\lambda_N=\lfloor|\epsilon_\mathrm{min}|\max_{x\notin\mathcal{F}} n_c(x)/C_\mathrm{SAW}(x)\rfloor+1$，$n_c(x)$ 为接触数。由此得到 $N=6,\dots,11$ 时 $\lambda_N=4, 15, 23, 30, 30, 37$。这个取值保证 $Q_\mathrm{II}$ 在每个不可行构型上都大于 0，因此 $Q_\mathrm{II}$ 的基态恰好是能量最低的自回避构型 $X^*$。每次运行都会检查这一点（`ground_is_x_star` 列，所有行均为 True）。
- $Q_\mathrm{II}$ 直接用于代价层和目标函数，不做任何缩放。

**指标。** 记末态的 $p(x)=|\langle x|\psi\rangle|^2$：基态概率 $P_\mathrm{GS}=\sum_{x\in X^*}p(x)$，可行概率 $P_\mathcal{F}=\sum_{x\in\mathcal{F}}p(x)$。$X^*$ 可能包含多个构型（`x_star_size` 列）。

**实例。** $N=6,\dots,11$，每个长度 50 条不同的序列，每个位置从 20 种氨基酸中均匀抽取。序列由 `problem.instances(seed, N, 50, p2)` 从主种子 20261107 生成；每次运行的序列都记录在 `sequence` 列中。

---

## 算法

### Stage I（`src/stage1.py`）

- 初态：均匀叠加态 $|s\rangle=|+\rangle^{\otimes n_t}$。
- 每层：$e^{-it_\ell H_\mathrm{int}}\,e^{+i\gamma_\ell Q_\mathrm{I}}$，共 $p_1$ 层。integer mixer $H_\mathrm{int}=\sum_k(J-I)_k$：在每个转角的四个标签上构成完全图 $K_4$。
- 三参数线性调度 $(\gamma,t,\beta)$，$u_\ell=(\ell-1)/(p_1-1)$：$\gamma_\ell=\gamma(\beta+(1-\beta)u_\ell)$，$t_\ell=t(1-(1-\beta)u_\ell)$。
- 启发式初值 $(1/\sqrt{p_1},\,1/\sqrt{p_1},\,0.15)$；边界 $\gamma\in[0,2\pi]$、$t\in[0,\pi]$、$\beta\in[0,1]$。
- 目标 $\langle Q_\mathrm{I}\rangle$；L-BFGS-B，使用 SciPy 的有限差分梯度，maxiter 500，ftol 1e−9，gtol 1e−6。

Stage II 使用的 anchor state（$p_1=20$，`exp1_saw_preparation/anchors/stage1_anchors.json`）：

| N | θ* = (γ, t, β) | 迭代次数 | \|r⟩ 的 P_F | \|s⟩ 的 P_F |
|---|---|---|---|---|
| 6 | (0.706514, 0.160386, 0.024458) | 12 | 0.99720 | 0.4219 |
| 7 | (1.026581, 0.209657, 0.023898) | 15 | 0.99806 | 0.3086 |
| 8 | (0.900421, 0.196620, 0.039866) | 17 | 0.99699 | 0.2275 |
| 9 | (0.715049, 0.151416, 0.026224) | 16 | 0.99614 | 0.1667 |
| 10 | (0.684032, 0.145069, 0.036299) | 23 | 0.99575 | 0.1224 |
| 11 | (0.653223, 0.139717, 0.046180) | 16 | 0.99492 | 0.0892 |

### Stage II（`src/stage2.py`）

- 每层：$e^{-it_\ell H_M}\,e^{-i\gamma_\ell Q_\mathrm{II}}$，共 $p_2$ 层，参数为 $(\gamma_1,t_1,\dots,\gamma_{p_2},t_{p_2})$。$H_M$ 为 $H_\mathrm{int}$ 或 $H_r=|r\rangle\langle r|$，其中 $e^{-itH_r}=I+(e^{-it}-1)|r\rangle\langle r|$。
- 目标：$\mathrm{CVaR}_{0.25}(Q_\mathrm{II})$，即概率质量中代价最低的 25% 上 $Q_\mathrm{II}$ 的平均值。
- 优化器：L-BFGS-B，使用精确的伴随梯度（$\partial\,\mathrm{CVaR}/\partial p_x=\min(c_x-c_k,0)/\alpha$，逐层反向传播）；边界 $\gamma_\ell\in[-2\pi,2\pi]$、$t_\ell\in[0,\pi]$；maxiter 500，ftol 1e−10，gtol 1e−7。
- 随机初值：$\gamma_\ell\sim U(-\pi,\pi)$，$t_\ell\sim U(0,\pi)$。每个（序列，$p_2$）抽一组初值，四种方法共用。
- `stop_reason`：`converged`（SciPy 报告收敛）、`maxiter`（达到 500 次迭代）或 `optimizer_stop`（其他原因，例如线搜索失败）。

---

## 复现步骤

原始结果的运行环境：Python 3.8.10、numpy 1.23.5、scipy 1.10.1、pandas 2.0.3、matplotlib 3.7.5，Windows 11（Intel i7-14650HX，12 个进程）。运行脚本会把 BLAS 设为单线程，并用多进程并行（`--workers`，默认使用全部 CPU 核）。

### 第 1 步：Stage I anchor state（约 15 秒）

```
python exp1_saw_preparation/prepare_anchors.py
```

生成 `exp1_saw_preparation/anchors/anchor_N6.npz … anchor_N11.npz`（复数态矢量 `anchor` 和优化后的 `theta`）以及 `stage1_anchors.json`。打印出的 P_F 应与上表一致。仓库中的这些文件就是由这条命令生成的。

### 第 2 步：Stage I 深度扫描（论文的 Stage I 图；12 个进程约 8 分钟）

```
python exp1_saw_preparation/run_depth_scan.py
python exp1_saw_preparation/plot_stage1_depth.py
```

共 36 次运行：$N=5,\dots,13$ × $p_1=5,10,20,40$，每个设置从启发式初值做一次优化。结果写入 `exp1_saw_preparation/results/stage1_depth.json`；重复运行同一条命令时，已完成的设置会被跳过。用 `--output <文件夹>` 可以写到别处，再用 `--results <文件夹>/stage1_depth.json --out <文件夹>` 作图。

- 最长的一次运行（N = 13，p1 = 40）约 8 分钟，决定了总耗时。
- 36 次运行全部收敛。每个深度下 P_F 的最小值都出现在 N = 13：p1 = 5、10、20、40 时分别为 86.07%、93.33%、98.80%、99.54%。
- 其中 N = 6–11、p1 = 20 的运行与第 1 步是同一个计算，得到的 θ* 相同。

### 第 3 步：Stage II

冒烟测试（48 次运行，不到 1 分钟）：

```
python exp2_whole_scheme/run_stage2.py --lengths 6 7 9 --count 2 --depths 5 20 --output smoke
```

这些行的 `id` 与 `exp2_whole_scheme/results/results.csv` 中的行相同；在原始平台上，除 `runtime_seconds` 外每一列的值都完全相同。

完整实验（4800 次运行；原始运行的总耗时为 54 CPU 小时，12 个进程约 4.5 小时）：

```
python exp2_whole_scheme/run_stage2.py --output rerun
```

- 脚本先运行自检，打印每个长度的 $\lambda_N$ 和 anchor state 的 P_F，然后写出 `rerun/run_config.json` 和 `rerun/results.csv`。
- 如果运行中断，重复同一条命令即可：`results.csv` 中已有 `id` 的运行会被跳过。
- 不加 `--output` 时，脚本写入 `exp2_whole_scheme/results/`。那里已有全部 4800 次运行，所以什么也不会重算。
- 用 `--methods`、`--lengths`、`--count`、`--depths` 可以只跑一部分；`--anchors <文件夹>` 可以使用其他文件夹中的 anchor state。
- `python exp2_whole_scheme/run_stage2.py --summary --output rerun` 打印每种方法在每个 N 和 p2 下的平均 P_GS 和 P_F。

### 第 4 步：用新结果生成表和图

除 `replay_layers.py`（见下一节）外，所有制表和作图脚本都接受 `--results <文件>` 和 `--out <文件夹>`，例如：

```
python exp2_whole_scheme/table_folding.py --results rerun/results.csv --out rerun
python exp2_whole_scheme/plot_depth.py --results rerun/results.csv --out rerun
```

### AQWOA 逐层的可行概率（论文图 `fig:res_full`；约 5 秒）

```
python exp2_whole_scheme/replay_layers.py
```

- 对 N = 11、p2 = 30 的 50 条序列，脚本从 `results/results.csv` 读取 AQWOA 优化后的参数 `theta_star`，从 anchor state 出发逐层重新施加线路，并记录每层之后的 P_F 和 P_GS（第 0 层就是 anchor state）。不做任何优化。
- 中间各层属于同一个在 p2 = 30 下优化的线路，所以曲线不代表更浅的线路能达到的结果。
- 每次运行重放得到的最终 P_F 和 P_GS 与保存值的差必须在 1e−9 以内，否则脚本会停止。
- 突出显示的序列从 50 条中随机抽取（`--select-seed`，默认 20261215，抽到第 17 号 HNEDYYEAFHM）；也可以用 `--instance <0-49>` 直接指定。`--length` 和 `--p2` 可以换成其他设置，但结果文件中必须有该设置的全部 50 次 AQWOA 运行。
- `--results <文件>` 可以读取其他结果文件。脚本没有 `--out`：输出总是写入 `exp2_whole_scheme/results/` 和 `exp2_whole_scheme/figures/`，并覆盖相同 N 和 p2 的文件。

### 附录研究：Stage I 的起始点

```
python appendix_stage1_initialization/run_random_start.py --output rerun
python appendix_stage1_initialization/run_landscape.py --output rerun
python appendix_stage1_initialization/plot_random_start.py --results rerun/random_start.csv --out rerun
python appendix_stage1_initialization/plot_landscape.py --results rerun --out rerun
```

- `run_random_start.py`：integer mixer，p1 = 20，N = 5–13，每个长度 30 个随机起始点（270 次运行，共 6.4 CPU 小时，其中 N = 13 占 5 小时）。快速测试可以用 `--lengths 5 6 7 8`。
- `run_landscape.py`：N = 6–8，integer 和 binary 两种 mixer；12 个深度 p1 = 2–30 下共 2160 个随机起始点（`landscape_random.csv`），以及 p1 = 5、10、20 下共 5832 个网格起始点（`landscape_grid.csv`）；合计 0.5 CPU 小时。
- 随机起始点在 $\gamma\in[0,2\pi]$、$t\in[0,\pi]$、$\beta\in[0,1]$ 上均匀抽取。网格起始点为 $\gamma=a/\sqrt{p_1}$、$t=b/\sqrt{p_1}$、$\beta=0.15$，$a\in[0.1,8]$、$b\in[0.05,4]$ 各取 18 个对数等距的值。如果一个网格起始点最终的 P_F 与该设置（N、p1、mixer）下找到的最佳 P_F 相差不超过 0.01，就算在该设置下成功。
- binary mixer $\sum_q X_q$ 只用于这项起始点分布研究，论文中其他 Stage I 运行都使用 integer mixer。
- 不加 `--output` 时，脚本使用 `appendix_stage1_initialization/results/`。那里已有全部运行，所以什么也不会重算。运行中断后，重复同一条命令即可继续。
- 作图脚本还会打印附录正文中引用的数字。

### 更换主种子

`--seed` 改变主种子，它同时决定 50 条序列和所有随机初值（anchor state 与种子无关）。不同种子的结果必须写到不同文件夹；如果 `--output` 中已有另一个种子的结果，脚本会拒绝续跑。`exp2_whole_scheme/results_seed20261213/` 中的稳健性检查由以下命令生成：

```
python exp2_whole_scheme/run_stage2.py --seed 20261213 --output exp2_whole_scheme/results_seed20261213
python exp2_whole_scheme/table_mean_sd.py --results exp2_whole_scheme/results_seed20261213/results.csv --out exp2_whole_scheme/results_seed20261213
```

---

## 结果文件

`exp2_whole_scheme/results/results.csv` 每次运行一行（共 4800 行）：

| 列 | 含义 |
|---|---|
| `p1`、`p2` | Stage I 和 Stage II 的深度 |
| `id` | `N<N>_<序号>_<方法>_p2<p2>` |
| `length`、`instance`、`sequence` | 链长、序列编号 0–49、氨基酸序列 |
| `arm` | 方法（见上面的方法名表） |
| `lambda` | 惩罚权重 $\lambda_N$ |
| `ground_is_x_star`、`x_star_size` | $Q_\mathrm{II}$ 的基态是否等于 $X^*$；$X^*$ 中的构型数 |
| `p_feasible`、`p_gs` | 末态的 $P_\mathcal{F}$ 和 $P_\mathrm{GS}$ |
| `p_feasible_init`、`p_gs_init` | 初态的相应值 |
| `norm_error` | 末态的 $\lvert\langle\psi\vert\psi\rangle-1\rvert$ |
| `objective` | 最终的 $\mathrm{CVaR}_{0.25}(Q_\mathrm{II})$ |
| `nit`、`nfev`、`stop_reason` | L-BFGS-B 迭代次数、函数调用次数、停止原因 |
| `runtime_seconds` | 单次运行的耗时 |
| `theta_star` | 优化后的 $(\gamma_1,t_1,\dots)$，JSON 格式 |

`run_config.json` 记录运行设置、$\lambda_N$、各 anchor state 的 P_F 和软件版本。`exp1_saw_preparation/results/stage1_depth.json` 每次 Stage I 运行一条记录，包括 `p_feasible`（Stage I 图的纵坐标）、`theta`、`nit`、`nfev`、`stop_reason` 和每层的角度。

`exp2_whole_scheme/results/replay_layers_N11_p2_30.json` 保存突出显示的序列在每层之后的 P_F 和 P_GS（`p_feasible_per_layer`、`p_gs_per_layer`，各 31 个值，第一个是 anchor state）、该序列的汇总（`chosen`），以及 50 条序列逐层 P_F 变化的统计（`all_50_sequences`）。所有数值都是小数，不是百分数。

`appendix_stage1_initialization/results/` 中的三个文件每次优化一行：`length`、`mixer`、`p1`；`run` 和 `seed`（随机起始点）或 `a` 和 `b`（网格起始点）；优化前的参数（`gamma_start`、`t_start`、`beta_start`）和优化后的参数（`gamma_opt`、`t_opt`、`beta_opt`）；优化前（`p_feasible_start`）、优化后（`p_feasible`）和均匀叠加态（`p_feasible_uniform`）的 P_F；最终的 $\langle Q_\mathrm{I}\rangle$（`expected_overlaps`）；以及 `nit`、`nfev`、`stop_reason`、`runtime_seconds`。

**主要结果**（平均 P_GS，单位 %，p2 = 30，每个长度 50 条序列；带 SD 和 P_F 的完整表格见 `tables/tab_folding_p2_30.tex`）：

| 方法 | N = 6 | 7 | 8 | 9 | 10 | 11 |
|---|---|---|---|---|---|---|
| Standard QWOA | 30.77 | 25.14 | 15.49 | 0.49 | 0.04 | 0.02 |
| Anchor + Integer mixer | 32.59 | 25.22 | 15.43 | 0.53 | 0.05 | 0.02 |
| Uniform + Anchor mixer | 33.30 | 25.94 | 23.88 | 1.83 | 0.18 | 0.09 |
| AQWOA | 55.84 | 48.65 | 35.66 | 21.84 | 21.63 | 17.54 |

---

## 验证记录

- `src/self_test.py`（每个运行脚本启动时都会执行）检查以下几点：
  - 重叠数和接触与一个在三维四面体坐标中独立枚举的结果一致；
  - $|\mathcal{F}|$ 和 $\lambda_N$ 取上面给出的值；
  - 所有 integer mixer 实现、binary mixer、anchor mixer 和 Stage I 线路都与稠密矩阵指数一致；
  - $Q_\mathrm{II}$ 的基态等于 $X^*$；
  - 对四种方法，伴随梯度都与中心有限差分一致。
- 第 1 步生成的 anchor state 与论文结果所用的逐位相同。
- 论文中的 Stage I 图是用同一 Stage I 算法的早期实现画的（integer mixer 用闭式公式，而不是 `src/stage1.py` 中的分块实现）。本仓库的深度扫描用这里的代码重新计算，P_F 与早期结果相差最多 1.1e−8，重新生成的图逐像素相同。
- 冒烟测试的 48 次运行与 `results/results.csv` 中对应的行完全一致（除 `runtime_seconds` 外的所有列，包括 `theta_star`）。
- 在两个结果文件夹中，`run_stage2.py` 都发现没有需要重算的运行，说明每个 `id` 都与代码生成的任务列表一致。
- `exp2_whole_scheme/` 中的表和图都由上面的脚本重新生成：`tab_folding_p2_30.tex` 与论文所用文件逐字节相同，三张图逐像素相同。
- `replay_layers.py` 重现了 N = 11、p2 = 30 全部 50 次 AQWOA 运行保存的最终 P_F 和 P_GS，误差在 1e−9 以内。在原始平台上重新运行，得到的 JSON 文件和 PNG 图逐字节相同。
- 附录研究：用这里的代码重跑了起始点分布研究的全部 7992 次运行、随机起始点研究中 N ≤ 12 的全部 240 次运行，以及 N = 13 的 30 次中的 3 次，结果与 `appendix_stage1_initialization/results/` 中的文件完全一致（除 `runtime_seconds` 外的所有列）。N = 13 的其余 27 次没有重跑。重新生成的两张图与论文中的图逐像素相同。
- `results/results.csv` 的数据完整性：4800 行，`ground_is_x_star` 全为 True，`norm_error` 最大 1.3e−12；`stop_reason`：converged 3815，maxiter 898，optimizer_stop 87。

---

## 说明

1. **逐位相同的结果需要相同的平台。** L-BFGS-B 对浮点舍入很敏感，换用其他版本的 numpy/scipy/BLAS 或操作系统，优化路径可能不同，尤其是停在 500 次迭代的运行（占 19%）。个别运行的结果可能因此不同，但均值和结论应当一致。在同一平台上重复运行，结果完全相同。
2. **CVaR 水平与 P_F。** $\mathrm{CVaR}_{0.25}$ 只看概率质量中代价最低的 25%。一旦这部分质量全部落在可行构型上，继续提高 $P_\mathcal{F}$ 对目标没有帮助；例如 N = 9 时，有几种方法的 $P_\mathcal{F}$ 停在 25.0%。
3. **相同的 p2 不代表相同的门数。** 在硬件上，每个 anchor mixer 层要调用一次 Stage I 线路 $U_\mathrm{SAW}$ 和它的逆，因为 $e^{-itH_r}=U_\mathrm{SAW}\,e^{-it|s\rangle\langle s|}\,U_\mathrm{SAW}^\dagger$。这里只在相同 $p_2$ 下比较各方法。
4. **随机初值与边界。** Stage II 的初值从 $\gamma\in[-\pi,\pi]$ 中抽取，而优化边界是 $[-2\pi,2\pi]$。
5. **梯度。** Stage I 使用 SciPy 的有限差分梯度（三个参数）；Stage II 使用精确的伴随梯度。两者都是确定性的。
6. **相位符号。** Stage I 的代价层是 $e^{+i\gamma Q_\mathrm{I}}$，$\gamma\ge 0$；Stage II 的代价层是 $e^{-i\gamma Q_\mathrm{II}}$，$\gamma$ 可正可负。
7. **模拟中的代价层。** $Q_\mathrm{I}$ 和 $Q_\mathrm{II}$ 都是对角的；代码对每个转角串经典地计算它们，再把代价层作为对角相位施加。
