# A Two-Stage Quantum Walk-based Optimization Framework for Protein Structure Prediction

This repository contains the source code for reproducing the figures and results in the following paper:

> **Two-Stage Quantum-Walk Algorithm for Constrained Combinatorial Optimization: Protein Folding on a Tetrahedral Lattice**
> Kang Xu, Mathieu Roget, Kaushika De Silva, Cédric Damour, Yusen Wu, Frederic Cadet, and Jingbo B. Wang
> [arXiv:2612.34632](https://arxiv.org/abs/2612.34632)



This repository contains the source code for reproducing the figures and results in the following paper:

> **Two-Stage Quantum-Walk Algorithm for Constrained Combinatorial Optimization: Protein Folding on a Tetrahedral Lattice**
> Kang Xu, Mathieu Roget, Kaushika De Silva, Cédric Damour, Yusen Wu, Frederic Cadet, and Jingbo B. Wang
> [arXiv:2612.34632](https://arxiv.org/abs/2612.34632)

Code and data that reproduce every numerical result of the paper. All quantum states are simulated exactly as state vectors, with no measurement sampling and no noise.

The framework has two stages:

- **Stage I** (`exp1_saw_preparation/`) solves the self-avoiding walk (SAW) problem. NVQWOA with heuristic initialization minimizes the overlap cost $Q_\mathrm{I}$ and prepares an **anchor state** $|r\rangle$ whose amplitude is concentrated on the feasible (self-avoiding) conformations. Stage I depends only on the chain length $N$, so one anchor state serves every sequence of that length.
- **Stage II** (`exp2_whole_scheme/`) solves the protein structure prediction (PSP) problem for each sequence. Starting from $|r\rangle$, a quantum walk alternates the cost layer $e^{-i\gamma Q_\mathrm{II}}$ with the **anchor mixer** $e^{-itH_r}$, $H_r=|r\rangle\langle r|$. The full method is called **AQWOA** and is compared with three ablations.

The folder `appendix_stage1_initialization/` holds the two studies of the paper's appendix on how Stage I depends on its starting point; they motivate the heuristic initialization (the paper's *favorable start*).

Every command below is run from this folder (the one containing this README), and every path is relative to it.

---

## Quick start

```
pip install -r requirements.txt
```

Check the simulation code against independent references (about 5 s):

```
python src/self_test.py
```

Regenerate every figure and table of the paper from the saved results (seconds; no optimization is run):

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

Rerun the experiments from scratch: see [How to reproduce](#how-to-reproduce).

---

## Folder layout

```
Two-Stage-Quantum-Walk-based-Optimization-Framework/
├── README.md, README_zh.md        this file (English / Chinese)
├── requirements.txt               package versions used for all results
├── src/                           shared library
│   ├── problem.py                 lattice and turn encoding, Q_I and Q_II, penalty weight, sequences and random starts
│   ├── stage1.py                  Stage I: NVQWOA (integer mixer, linear schedule) -> anchor state |r>
│   ├── stage1_starts.py           Stage I from arbitrary starts, integer or binary mixer (appendix studies)
│   ├── stage2.py                  Stage II: integer and anchor mixers, CVaR, adjoint gradient, one optimization run
│   ├── self_test.py               checks against independent references
│   ├── plot_style.py              figure style
│   └── mj_matrix.txt              Miyazawa–Jernigan contact energies
├── exp1_saw_preparation/          Stage I
│   ├── prepare_anchors.py         anchor states for N = 6..11, p1 = 20 (used by Stage II)
│   ├── run_depth_scan.py          Stage I for N = 5..13 and p1 = 5, 10, 20, 40 (paper's Stage-I figure)
│   ├── plot_stage1_depth.py       paper's Stage-I figure
│   ├── anchors/                   anchor_N6.npz .. anchor_N11.npz, stage1_anchors.json
│   ├── results/stage1_depth.json  depth-scan results
│   ├── figures/                   fig_exp1_saw_depth.(png|pdf|svg)
│   └── run_log.txt                log of the depth scan
├── exp2_whole_scheme/             Stage II (the complete two-stage framework)
│   ├── run_stage2.py              main experiment: 4 methods x N = 6..11 x 50 sequences x p2 = 5, 10, 20, 30
│   ├── table_folding.py           paper's table tab:folding
│   ├── table_mean_sd.py           mean ± SD of every method, N and p2
│   ├── plot_warmstart.py          paper's warm-start figure
│   ├── plot_ablation_strips.py    paper's ablation figure fig:ablation
│   ├── plot_depth.py              paper's depth figure fig:depth
│   ├── replay_layers.py           layer-by-layer P_F of the optimized AQWOA circuits, paper's figure fig:res_full
│   ├── results/                   results.csv (4800 runs, the paper's data), run_config.json, replay_layers_N11_p2_30.json
│   ├── results_seed20261213/      the same experiment with another master seed (robustness check)
│   ├── tables/                    tab_folding_p2_30.tex, mean_sd.md, mean_sd.csv
│   └── figures/                   the paper's Stage-II figures (png and pdf)
└── appendix_stage1_initialization/
    ├── run_random_start.py        30 random starts per length, N = 5..13, p1 = 20
    ├── plot_random_start.py       paper's appendix figure fig:random_start
    ├── run_landscape.py           random starts and an 18 x 18 grid of starts, N = 6..8, both mixers
    ├── plot_landscape.py          paper's appendix figure fig:anchor_landscape
    ├── results/                   random_start.csv, landscape_random.csv, landscape_grid.csv
    └── figures/                   the two appendix figures (png and pdf)
```

**Paper elements and the scripts that produce them**

| Paper element | Script | Output |
|---|---|---|
| Stage-I figure (P_F of the anchor state, N = 5–13, p1 = 5/10/20/40) | `exp1_saw_preparation/plot_stage1_depth.py` | `exp1_saw_preparation/figures/fig_exp1_saw_depth.*` |
| Warm-start figure (integer mixer, uniform vs anchor start, p2 = 20) | `exp2_whole_scheme/plot_warmstart.py` | `exp2_whole_scheme/figures/fig_warmstart_p2_20_integer.*` |
| Ablation figure `fig:ablation` (N = 6–8, p2 = 20) | `exp2_whole_scheme/plot_ablation_strips.py` | `exp2_whole_scheme/figures/fig_framework_strips_N6-8_p2_20.*` |
| Depth figure `fig:depth` (N = 9–11, p2 = 5–30) | `exp2_whole_scheme/plot_depth.py` | `exp2_whole_scheme/figures/fig_framework_depth_N9-11.*` |
| Layer-by-layer feasibility figure `fig:res_full` (AQWOA, N = 11, p2 = 30) | `exp2_whole_scheme/replay_layers.py` | `exp2_whole_scheme/figures/fig_replay_layers_N11_p2_30.*` |
| Table `tab:folding` (N = 6–11, p2 = 30) | `exp2_whole_scheme/table_folding.py` | `exp2_whole_scheme/tables/tab_folding_p2_30.tex` |
| Appendix figure `fig:random_start` (random starts, N = 5–13, p1 = 20) | `appendix_stage1_initialization/plot_random_start.py` | `appendix_stage1_initialization/figures/fig_appendix_random_start.*` |
| Appendix figure `fig:anchor_landscape` (landscape and choice of the favorable start, N = 6–8) | `appendix_stage1_initialization/plot_landscape.py` | `appendix_stage1_initialization/figures/fig_2_anchor_landscape.*` |
| Framework schematic and motivation figure | none (drawn by hand) | — |

**Method names in the paper and in the code** (`arm` column of `results.csv`)

| Paper | Code | Initial state | Mixer |
|---|---|---|---|
| Standard QWOA | `uniform_integer` | uniform $\|s\rangle$ | integer $H_\mathrm{int}$ |
| Anchor + Integer mixer | `anchor_integer` | anchor $\|r\rangle$ | integer $H_\mathrm{int}$ |
| Uniform + Anchor mixer | `uniform_anchor_mixer` | uniform $\|s\rangle$ | anchor $H_r$ |
| AQWOA | `anchor_qwoa` | anchor $\|r\rangle$ | anchor $H_r$ |

---

## Problem setup (`src/problem.py`)

**Encoding.** A chain of $N$ residues has $N-1$ bonds on the tetrahedral lattice, and each bond takes one of four directions $a\in\{0,1,2,3\}$. The first two turns are fixed to $(0,1)$, which removes the lattice symmetry and leaves a turn string $x$ of $N-3$ free turns. Each turn is stored in two qubits (label $=2q_\mathrm{odd}+q_\mathrm{even}$), so the register has $n_t=2(N-3)$ qubits (6, 8, 10, 12, 14, 16 for $N=6,\dots,11$). Basis states are big-endian: the first free turn is the most significant pair of qubits.

**Geometry.** In the four-axis representation, bond $k$ has displacement $(-1)^k e_{a_k}\in\mathbb{Z}^4$ and bead positions are cumulative sums. The squared distance $d(i,j)=\|r_i-r_j\|^2$ is 0 when two residues share a site and 1 when they are lattice neighbours.

**Stage-I cost.** $Q_\mathrm{I}=\sum_x C_\mathrm{SAW}(x)|x\rangle\langle x|$, where $C_\mathrm{SAW}(x)$ is the number of residue pairs with $d(i,j)=0$ (backtracking included). The feasible set is $\mathcal{F}=\{x: C_\mathrm{SAW}(x)=0\}$; it contains 27, 79, 233, 683, 2005 and 5849 of the $4^{N-3}$ turn strings for $N=6,\dots,11$.

**Stage-II cost.** $Q_\mathrm{II}=Q_\mathrm{int}+\lambda_N Q_\mathrm{I}$, with interaction energy $E_\mathrm{int}(x)=\sum_{(i,j)\in\mathcal{C}}\epsilon_{s_is_j}\,[d(i,j)=1]$.

- Contact pairs: $\mathcal{C}=\{(i,j): j\ge i+5,\ j-i \text{ odd}\}$.
- $\epsilon$: Miyazawa–Jernigan energies in `src/mj_matrix.txt` (upper triangle, residue order `CMFILVWYAGTSNQDEHRKP`), from −7.37 (L–L) to −0.12, all negative.
- Penalty weight: $\lambda_N=\lfloor|\epsilon_\mathrm{min}|\max_{x\notin\mathcal{F}} n_c(x)/C_\mathrm{SAW}(x)\rfloor+1$, where $n_c(x)$ is the number of contacts. This gives $\lambda_N=4, 15, 23, 30, 30, 37$ for $N=6,\dots,11$ and makes $Q_\mathrm{II}>0$ on every infeasible $x$, so the ground states of $Q_\mathrm{II}$ are exactly the minimum-energy self-avoiding conformations $X^*$. Every run checks this (column `ground_is_x_star`, True in all rows).
- $Q_\mathrm{II}$ enters the cost layers and the objective as it is, without any rescaling.

**Metrics.** With $p(x)=|\langle x|\psi\rangle|^2$ for the final state: ground-state probability $P_\mathrm{GS}=\sum_{x\in X^*}p(x)$ and feasible probability $P_\mathcal{F}=\sum_{x\in\mathcal{F}}p(x)$. $X^*$ may contain several conformations (column `x_star_size`).

**Instances.** $N=6,\dots,11$, 50 distinct sequences per length, residues drawn uniformly from the 20 amino acids. They are generated by `problem.instances(seed, N, 50, p2)` from the master seed 20261107; the sequence of each run is stored in the `sequence` column.

---

## Algorithms

### Stage I (`src/stage1.py`)

- Initial state: the uniform superposition $|s\rangle=|+\rangle^{\otimes n_t}$.
- Layer: $e^{-it_\ell H_\mathrm{int}}\,e^{+i\gamma_\ell Q_\mathrm{I}}$, $p_1$ layers. Integer mixer $H_\mathrm{int}=\sum_k(J-I)_k$: complete graph $K_4$ on the four labels of each turn.
- Linear schedule with three parameters $(\gamma,t,\beta)$, $u_\ell=(\ell-1)/(p_1-1)$: $\gamma_\ell=\gamma(\beta+(1-\beta)u_\ell)$, $t_\ell=t(1-(1-\beta)u_\ell)$.
- Heuristic initialization $(1/\sqrt{p_1},\,1/\sqrt{p_1},\,0.15)$; bounds $\gamma\in[0,2\pi]$, $t\in[0,\pi]$, $\beta\in[0,1]$.
- Objective $\langle Q_\mathrm{I}\rangle$; L-BFGS-B with SciPy's finite-difference gradient, maxiter 500, ftol 1e−9, gtol 1e−6.

Anchor states used by Stage II ($p_1=20$, `exp1_saw_preparation/anchors/stage1_anchors.json`):

| N | θ* = (γ, t, β) | Iterations | P_F of \|r⟩ | P_F of \|s⟩ |
|---|---|---|---|---|
| 6 | (0.706514, 0.160386, 0.024458) | 12 | 0.99720 | 0.4219 |
| 7 | (1.026581, 0.209657, 0.023898) | 15 | 0.99806 | 0.3086 |
| 8 | (0.900421, 0.196620, 0.039866) | 17 | 0.99699 | 0.2275 |
| 9 | (0.715049, 0.151416, 0.026224) | 16 | 0.99614 | 0.1667 |
| 10 | (0.684032, 0.145069, 0.036299) | 23 | 0.99575 | 0.1224 |
| 11 | (0.653223, 0.139717, 0.046180) | 16 | 0.99492 | 0.0892 |

### Stage II (`src/stage2.py`)

- Layer: $e^{-it_\ell H_M}\,e^{-i\gamma_\ell Q_\mathrm{II}}$, $p_2$ layers, parameters $(\gamma_1,t_1,\dots,\gamma_{p_2},t_{p_2})$. $H_M$ is $H_\mathrm{int}$ or $H_r=|r\rangle\langle r|$, with $e^{-itH_r}=I+(e^{-it}-1)|r\rangle\langle r|$.
- Objective: $\mathrm{CVaR}_{0.25}(Q_\mathrm{II})$, the mean of $Q_\mathrm{II}$ over the lowest-cost 25% of the probability mass.
- Optimizer: L-BFGS-B with the exact adjoint gradient ($\partial\,\mathrm{CVaR}/\partial p_x=\min(c_x-c_k,0)/\alpha$, propagated back layer by layer); bounds $\gamma_\ell\in[-2\pi,2\pi]$, $t_\ell\in[0,\pi]$; maxiter 500, ftol 1e−10, gtol 1e−7.
- Random start: $\gamma_\ell\sim U(-\pi,\pi)$, $t_\ell\sim U(0,\pi)$, one start per (sequence, $p_2$), shared by the four methods.
- `stop_reason`: `converged` (SciPy reports convergence), `maxiter` (500 iterations reached) or `optimizer_stop` (any other stop, for example a failed line search).

---

## How to reproduce

The original results were computed with Python 3.8.10, numpy 1.23.5, scipy 1.10.1, pandas 2.0.3 and matplotlib 3.7.5 on Windows 11 (Intel i7-14650HX, 12 processes). The run scripts force single-threaded BLAS and run jobs in parallel processes (`--workers`, default: all CPU cores).

### Step 1 — Stage I anchor states (about 15 s)

```
python exp1_saw_preparation/prepare_anchors.py
```

Writes `exp1_saw_preparation/anchors/anchor_N6.npz … anchor_N11.npz` (the complex state vector `anchor` and the optimized `theta`) and `stage1_anchors.json`. The printed P_F values should match the table above. The files in the package were produced by this command.

### Step 2 — Stage I depth scan (paper's Stage-I figure; about 8 minutes with 12 processes)

```
python exp1_saw_preparation/run_depth_scan.py
python exp1_saw_preparation/plot_stage1_depth.py
```

36 runs: $N=5,\dots,13$ × $p_1=5,10,20,40$, one optimization each from the heuristic start. Results go to `exp1_saw_preparation/results/stage1_depth.json`; finished runs are skipped when the command is repeated. Use `--output <folder>` to write elsewhere and `--results <folder>/stage1_depth.json --out <folder>` to plot them.

- The longest run (N = 13, p1 = 40) takes about 8 minutes and sets the total time.
- All 36 runs converge. At every depth the lowest P_F occurs at N = 13: 86.07%, 93.33%, 98.80% and 99.54% for p1 = 5, 10, 20 and 40.
- The p1 = 20 runs for N = 6–11 are the same computation as Step 1 and give the same θ*.

### Step 3 — Stage II

Smoke test (48 runs, under a minute):

```
python exp2_whole_scheme/run_stage2.py --lengths 6 7 9 --count 2 --depths 5 20 --output smoke
```

Its rows have the same `id` as rows of `exp2_whole_scheme/results/results.csv` and, on the original platform, identical values in every column except `runtime_seconds`.

Full experiment (4800 runs; the summed run time of the original runs is 54 CPU hours, about 4.5 h with 12 processes):

```
python exp2_whole_scheme/run_stage2.py --output rerun
```

- The script runs the self-test, prints $\lambda_N$ and the P_F of each anchor state, and writes `rerun/run_config.json` and `rerun/results.csv`.
- If the run is interrupted, repeat the same command: runs whose `id` is already in `results.csv` are skipped.
- Without `--output`, the script writes to `exp2_whole_scheme/results/`, which already holds all 4800 runs, so nothing is recomputed.
- `--methods`, `--lengths`, `--count` and `--depths` select a subset; `--anchors <folder>` uses anchor states from another folder.
- `python exp2_whole_scheme/run_stage2.py --summary --output rerun` prints the mean P_GS and P_F per method, N and p2.

### Step 4 — tables and figures from new results

Every table and plotting script except `replay_layers.py` (next section) accepts `--results <file>` and `--out <folder>`, for example:

```
python exp2_whole_scheme/table_folding.py --results rerun/results.csv --out rerun
python exp2_whole_scheme/plot_depth.py --results rerun/results.csv --out rerun
```

### Layer-by-layer feasibility of AQWOA (paper's figure `fig:res_full`; about 5 s)

```
python exp2_whole_scheme/replay_layers.py
```

- For each of the 50 sequences at N = 11, p2 = 30, the script reads the optimized parameters `theta_star` of AQWOA from `results/results.csv`, applies the circuit again one layer at a time from the anchor state, and records P_F and P_GS after every layer (layer 0 is the anchor state). No optimization is run.
- The intermediate layers belong to one circuit optimized at depth p2 = 30, so the curves do not show what a shallower circuit could reach.
- The replayed final P_F and P_GS must agree with the stored values of every run to within 1e−9; otherwise the script stops.
- The highlighted sequence is drawn at random from the 50 (`--select-seed`, default 20261215, gives instance 17, HNEDYYEAFHM); `--instance <0-49>` selects one directly. `--length` and `--p2` select another setting, which needs all 50 AQWOA runs in the results file.
- `--results <file>` reads another results file. There is no `--out`: the output always goes to `exp2_whole_scheme/results/` and `exp2_whole_scheme/figures/` and overwrites files of the same N and p2.

### Appendix studies: starting points of Stage I

```
python appendix_stage1_initialization/run_random_start.py --output rerun
python appendix_stage1_initialization/run_landscape.py --output rerun
python appendix_stage1_initialization/plot_random_start.py --results rerun/random_start.csv --out rerun
python appendix_stage1_initialization/plot_landscape.py --results rerun --out rerun
```

- `run_random_start.py`: integer mixer, p1 = 20, N = 5–13, 30 random starts per length (270 runs, 6.4 CPU hours, of which N = 13 takes 5). For a quick test use `--lengths 5 6 7 8`.
- `run_landscape.py`: N = 6–8 with the integer and the binary mixer; 2160 random starts over 12 depths p1 = 2–30 (`landscape_random.csv`) and 5832 grid starts at p1 = 5, 10, 20 (`landscape_grid.csv`); 0.5 CPU hours in total.
- Random starts are uniform in $\gamma\in[0,2\pi]$, $t\in[0,\pi]$, $\beta\in[0,1]$. Grid starts are $\gamma=a/\sqrt{p_1}$, $t=b/\sqrt{p_1}$, $\beta=0.15$ with 18 × 18 logarithmically spaced values $a\in[0.1,8]$, $b\in[0.05,4]$. A grid start succeeds in a setting (N, p1, mixer) if its final P_F is within 0.01 of the best P_F found in that setting.
- The binary mixer $\sum_q X_q$ is used only in this landscape study; every other Stage-I run in the paper uses the integer mixer.
- Without `--output`, the scripts use `appendix_stage1_initialization/results/`, which already holds every run, so nothing is recomputed. Interrupted runs resume with the same command.
- The plotting scripts also print the numbers quoted in the appendix.

### Another master seed

`--seed` changes the master seed, which determines both the 50 sequences and all random starts (the anchor states do not depend on it). Results of different seeds must go to different folders; the script refuses to resume a folder that holds another seed. The robustness check in `exp2_whole_scheme/results_seed20261213/` was produced by:

```
python exp2_whole_scheme/run_stage2.py --seed 20261213 --output exp2_whole_scheme/results_seed20261213
python exp2_whole_scheme/table_mean_sd.py --results exp2_whole_scheme/results_seed20261213/results.csv --out exp2_whole_scheme/results_seed20261213
```

---

## Result files

`exp2_whole_scheme/results/results.csv` has one row per run (4800 rows):

| Column | Meaning |
|---|---|
| `p1`, `p2` | Stage-I and Stage-II depths |
| `id` | `N<N>_<instance>_<method>_p2<p2>` |
| `length`, `instance`, `sequence` | chain length, sequence index 0–49, amino-acid sequence |
| `arm` | method (see the name table above) |
| `lambda` | penalty weight $\lambda_N$ |
| `ground_is_x_star`, `x_star_size` | ground states of $Q_\mathrm{II}$ equal $X^*$; number of conformations in $X^*$ |
| `p_feasible`, `p_gs` | final $P_\mathcal{F}$ and $P_\mathrm{GS}$ |
| `p_feasible_init`, `p_gs_init` | the same for the initial state |
| `norm_error` | $\lvert\langle\psi\vert\psi\rangle-1\rvert$ of the final state |
| `objective` | final $\mathrm{CVaR}_{0.25}(Q_\mathrm{II})$ |
| `nit`, `nfev`, `stop_reason` | L-BFGS-B iterations, function evaluations, stop reason |
| `runtime_seconds` | wall time of the run |
| `theta_star` | optimized $(\gamma_1,t_1,\dots)$ as JSON |

`run_config.json` records the settings, $\lambda_N$, the P_F of each anchor state and the software versions. `exp1_saw_preparation/results/stage1_depth.json` has one record per Stage-I run with `p_feasible` (the y value of the Stage-I figure), `theta`, `nit`, `nfev`, `stop_reason` and the per-layer angles.

`exp2_whole_scheme/results/replay_layers_N11_p2_30.json` holds P_F and P_GS after each layer for the highlighted sequence (`p_feasible_per_layer`, `p_gs_per_layer`; 31 values, starting with the anchor state), its summary (`chosen`), and statistics of the per-layer change of P_F over all 50 sequences (`all_50_sequences`). All values are fractions, not percentages.

The three files in `appendix_stage1_initialization/results/` have one row per optimization: `length`, `mixer`, `p1`; `run` and `seed` (random starts) or `a` and `b` (grid starts); the parameters before (`gamma_start`, `t_start`, `beta_start`) and after optimization (`gamma_opt`, `t_opt`, `beta_opt`); P_F before (`p_feasible_start`) and after optimization (`p_feasible`) and of the uniform state (`p_feasible_uniform`); the final $\langle Q_\mathrm{I}\rangle$ (`expected_overlaps`); and `nit`, `nfev`, `stop_reason`, `runtime_seconds`.

**Main numbers** (mean P_GS in %, p2 = 30, 50 sequences per length; the full table with SDs and P_F is `tables/tab_folding_p2_30.tex`):

| Method | N = 6 | 7 | 8 | 9 | 10 | 11 |
|---|---|---|---|---|---|---|
| Standard QWOA | 30.77 | 25.14 | 15.49 | 0.49 | 0.04 | 0.02 |
| Anchor + Integer mixer | 32.59 | 25.22 | 15.43 | 0.53 | 0.05 | 0.02 |
| Uniform + Anchor mixer | 33.30 | 25.94 | 23.88 | 1.83 | 0.18 | 0.09 |
| AQWOA | 55.84 | 48.65 | 35.66 | 21.84 | 21.63 | 17.54 |

---

## Verification

- `src/self_test.py` (run at the start of every run script) checks that the overlaps and contacts agree with an independent enumeration in 3D tetrahedral coordinates, that $|\mathcal{F}|$ and $\lambda_N$ have the values above, that all integer-mixer implementations, the binary mixer, the anchor mixer and the Stage-I circuit agree with dense matrix exponentials, that the ground states of $Q_\mathrm{II}$ equal $X^*$, and that the adjoint gradient agrees with central finite differences for all four methods.
- The anchor states produced by Step 1 are bit-identical to the ones used for the published results.
- The published Stage-I figure was made with an earlier implementation of the same Stage-I algorithm (a closed-form integer mixer instead of the block-wise one in `src/stage1.py`). The depth scan in this package was recomputed with the code here; its P_F values differ from the earlier ones by at most 1.1e−8, and the regenerated figure is pixel-identical.
- The 48 runs of the smoke test reproduce the corresponding rows of `results/results.csv` exactly in all columns except `runtime_seconds`, including `theta_star`.
- With all 4800 runs present, `run_stage2.py` finds nothing to recompute in either results folder, so every `id` matches the job list generated by the code.
- The tables and figures in `exp2_whole_scheme/` were regenerated by the scripts above; `tab_folding_p2_30.tex` is byte-identical and the three figures are pixel-identical to those made for the paper.
- `replay_layers.py` reproduces the stored final P_F and P_GS of all 50 AQWOA runs at N = 11, p2 = 30 to within 1e−9. Rerunning it on the original platform gives a byte-identical JSON file and PNG figure.
- Appendix studies: rerunning all 7992 landscape runs, all 240 random-start runs with N ≤ 12 and 3 of the 30 runs at N = 13 with the code here reproduced the files in `appendix_stage1_initialization/results/` exactly (every column except `runtime_seconds`). The other 27 runs at N = 13 were not repeated. Both regenerated figures are pixel-identical to those in the paper.
- Data integrity of `results/results.csv`: 4800 rows, `ground_is_x_star` True everywhere, maximum `norm_error` 1.3e−12; `stop_reason`: converged 3815, maxiter 898, optimizer_stop 87.

---

## Notes

1. **Bit-identical results need the same platform.** L-BFGS-B is sensitive to floating-point rounding, so other numpy/scipy/BLAS versions or operating systems may follow different optimization paths, especially in runs that stop at 500 iterations (19% of the runs). Individual runs can then differ, while means and conclusions should agree. Repeating a run on the same platform gives identical results.
2. **CVaR level and P_F.** $\mathrm{CVaR}_{0.25}$ only looks at the lowest-cost 25% of the probability mass. Once that mass lies on feasible conformations, the optimizer gains nothing from raising $P_\mathcal{F}$ further; for example, several methods end with $P_\mathcal{F}=25.0\%$ at N = 9.
3. **Equal p2 is not equal gate count.** On hardware, each anchor-mixer layer applies the Stage-I circuit $U_\mathrm{SAW}$ and its inverse once, because $e^{-itH_r}=U_\mathrm{SAW}\,e^{-it|s\rangle\langle s|}\,U_\mathrm{SAW}^\dagger$. The methods are compared at equal $p_2$.
4. **Random starts and bounds.** Stage-II starts are drawn from $\gamma\in[-\pi,\pi]$, while the optimization bounds are $[-2\pi,2\pi]$.
5. **Gradients.** Stage I uses SciPy's finite-difference gradient (three parameters); Stage II uses the exact adjoint gradient. Both are deterministic.
6. **Phase signs.** The Stage-I cost layer is $e^{+i\gamma Q_\mathrm{I}}$ with $\gamma\ge 0$; the Stage-II cost layer is $e^{-i\gamma Q_\mathrm{II}}$ with $\gamma$ of either sign.
7. **Cost layers in simulation.** $Q_\mathrm{I}$ and $Q_\mathrm{II}$ are diagonal; the code evaluates them classically for every turn string and applies the cost layers as diagonal phases.
