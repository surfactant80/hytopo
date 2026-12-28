# HyTopo 1.1.1

[English](README.md) · [新版下载](https://github.com/surfactant80/hytopo/releases/tag/v1.1.1) · [更新记录](CHANGELOG.zh-CN.md) · [Energy & Fuels](https://pubs.acs.org/enfuem/article/doi/10.1021/acs.energyfuels.6c04935/5498801/HyTopo-A-High-Performance-Hierarchical-Algorithm)

## 第一次运行

```bash
python -m pip install https://github.com/surfactant80/hytopo/releases/download/v1.1.1/hytopo-1.1.1-py3-none-any.whl
hytopo --version
hytopo npt --stop 5001
```

示例读取自己的 `npt.tpr` 和 `npt.xtc`，分析第 0–5000 帧（不超过轨迹长度）。省略 `--stop` 即分析全部轨迹。打开 `npt_analysis/report.html` 或 `summary_zh.md`。此命令不会启动动力学模拟。源码目录可以直接运行 `python -m hytopo benchmarks/genice_cases/sII_thf.gro --serial`，应得到 16 个空小笼与 8 个含 THF 的大笼；单帧不能统计转变频率。

| 需求 | 命令 |
|---|---|
| 精简自动分析 | `hytopo npt` |
| 已知有模板，分析生长或分解 | `hytopo npt --template present` |
| 完整追踪、观测寿命、晶相和局部成核路径 | `hytopo npt --nucleus-path --no-hop-pdb --no-cage-pdb --no-labels` |
| 沿用旧版束搜索 | `hytopo -top npt.tpr -traj npt.xtc -guest "resname CH4" --find-cages --cage-search guest` |
| 只对水分类 | `hytopo -top npt.tpr -traj npt.xtc --no-nucleation` |

前缀模式识别 SOL/HOH/WAT/TIP3/TIP4/TIP4P 水中的 OW/O/OH2，以及 CH4/Me/CO2/THF/CP/CYC5/C5H10 客体。核对终端输出的选择，特殊客体请显式指定。结构分析需要轨迹坐标、周期盒及正确的原子映射；同名 MDP 与轨迹步长不同只提示，不阻止结构分析。独立发射仍须匹配生产参数。

**hytopo** 是一个用于分析气体水合物分子动力学轨迹的程序。它按局部有序度
（HOP）对每个水分子分类，从水网络识别完整笼（含空笼），或围绕客体识别完整笼和
缺陷笼，跨帧追踪这些笼，依据**笼心空间关联**判定水合物相，检测成核，并生成
一页式汇总报告。

包名与命令同名：

```bash
hytopo -top system.tpr -traj traj.xtc -guest "resname CH4" --find-cages
```

带拓扑的输入由 MDAnalysis 读取，需要有效周期盒、与拓扑一致的原子顺序及正确的分子选择。
只需把 `-top` 与 `-traj` 指向对应文件——GROMACS（`.tpr`/`.xtc`/`.trr`）、
Amber、NAMD/CHARMM（DCD）、LAMMPS、`.gro`、`.pdb`、`.dcd`、`.trj` 等，
都走同一套 MDAnalysis 读取器。周期性扩展 XYZ（`.xyz`、`.extxyz`、`.etxyz`）
由 hytopo 自带的轻量读取器解析，因为这种格式没有拓扑信息。

---

## 目录

1. [功能](#功能)
2. [安装](#安装)
3. [依赖](#依赖)
4. [快速上手](#快速上手)
5. [输入与选择器](#输入与选择器)
6. [命令行选项](#命令行选项)
7. [输出结构](#输出结构)
8. [各分析器的原理](#各分析器的原理)
9. [性能](#性能)
10. [并行、断点续跑与长跑](#并行断点续跑与长跑)
11. [验证与基准](#验证与基准)
12. [Python API](#python-api)
13. [常见问题](#常见问题)
14. [引用与许可](#引用与许可)

---

## 功能

### 1. 水合物有序度（HOP）

每个水氧用局部环境描述：四面体度 `qtet`、交错/重叠氢键计数 `S`/`E`、配位数，
经过邻域平滑后映射到连续的六态概率谱：

| 标签 | 含义 |
|---|---|
| `liquid` | 类体相液体 |
| `ice_Ih`、`ice_Ic` | 六方冰 / 立方冰 |
| `hydrate_crystal_like` | 结晶水合物 |
| `hydrate_precursor` | 无定形水合物 / 前驱体 |
| `interface_or_uncertain` | 界面或不确定 |

逐帧统计量（`H_total`、`H_crys`、`H_pre`、`Hyd_order`、`Ice`、`Delta`、
`Nmax_hyd`、`Nmax_ice`）写入主时间序列；逐水标签可写成文本表，也可写成多模型
PDB（标签放在 B-factor 列）供 VMD/PyMOL 着色。

### 2. 笼识别

默认 `--cage-search auto` 现在是**混合搜索**。先从骨架识别完整笼（含空笼），
再仅对未分配给完整笼的客体中心或位点分析半笼、缺陷笼、开放笼等。两阶段共享
4–6 元无弦环；保留二配位的开放边缘，不要求非完整壳层满足闭合判据。
没有客体选择时只报告完整笼，不从纯水环团簇推断半笼。非完整笼是基于客体邻域的
结构分类，不等于严格的空间包围或动力学稳定性证明。

```bash
python -m hytopo -top ARAS1.tpr -traj ARAS1.xtc -guest "resname CH4" \
  --find-cages --cage-search auto -outdir aras_auto

# GenIce2 三客体示例。SOL 的氧名是 O，不能把 THF 的 O 当作水氧。
python -m hytopo -top benchmarks/genice_cases/sII_three_species.gro \
  -oxygen "name O" -guest "resname THF CH4 CO2" --find-cages -outdir mixed
```

`water` 或 `auto --standard-cages-only` 只找完整笼，使用三配位剪枝，不写逐客体壳层。
完整笼需要连通、每条边属于两个面、每个顶点三配位、欧拉示性数为 2，且面数组合
匹配 13 种目标之一。默认有 HOP 候选过滤，成核初期可用 `--skip-hop` 对照。

**占据与计数**：`auto` 和 `water` 先用距周期展开笼心 `--occupancy-radius`
（默认 4.5 Å）作初筛，再要求位点与笼心位于所有环面同侧。这是凸多面体近似，
强畸变时需核查。一个位点最多分给一个完整笼，允许一笼多位点，主 ID 为最近者。
未匹配任何选中位点时 `guest_id=-1`；不提供客体时不能据此推断真实空笼率。
`02_cages/cage_stat.dat` 中 `auto` 的 `total = complete_total + partial_total`，
`empty_total` 和 `empty_5^12` 等只统计完整笼。空笼率的分母为 `complete_total`。
`guest_shell.dat` 按位点输出；已匹配者记录完整笼面数及闭合覆盖值 1，未匹配者
记录局部壳层。`guest` 模式保留旧算法及原始口径。

**半笼型水合物（实验性）**：半笼型晶体不等于普通的半笼缺陷。可用显式 Br⁻ 骨架和
多个丁基位点分析局部结构。下面是自带 GenIce2 HS1 模型，不是实验晶型拟合：

```bash
python -m hytopo -top benchmarks/genice_cases/HS1_tba.gro -oxygen "name O" \
  --framework-br "name Br" --br-o-cutoff 3.6 \
  --guest-site "resname G0 and name C2 C3 C4" --find-cages -outdir hs1
```

此文件每条丁基链单独一个 G0 残基。若一个 TBA⁺ 在同一残基中，应重复四次
`--guest-site`，分别选择各臂的代表原子；其他客体也各用独立选择，不能与 `-guest`
混用。每个选择按残基取周期展开的几何中心，不能重叠。`guest_sites.tsv` 记录位点
与原残基关系；此时 `n_guest`、跟踪、占据以**位点**而非整个离子为单位。要求有残基拓扑。
Br⁻ 只与水氧连边，不作客体、不加入 HOP。启用 Br⁻ 后为避免误删离子周围的水，
不使用纯水 HOP 掩码筛笼。`br_containing` 是含 Br⁻ 的笼及壳层数。3.6 Å 仅是示例，
真实体系应按 Br–O 径向分布第一极小值校准。未增加 TBAB 晶相判别器；分析此类结构
时可用 `--no-phase-analysis`，不要把原有 sI/sII/sH 判相当作 TBAB 鉴定。

[GenIce2 测试结果](benchmarks/genice_cases/results.json) 可用
`python -m benchmarks.genice_matrix 新目录` 重建；无需 GenIce2 即可直接读取附带的 GRO。

**原有 `--cage-search guest` 算法**以客体为中心：

* 每帧对候选水分子子图**只做一次**无弦环感知（4–6 元环，Numba DFS），每个环
  通过平面性筛选；
* 朝向客体的环按打分排序，用**位掩码状态 + Numba kernel 的 beam search**
  逐面装配成闭合多面体，用欧拉示性数、共边关系与连通性校验；
* 识别 13 种标准拓扑（`5^12`、`5^12 6^2`、`5^12 6^4`、`4^3 5^6 6^3`、
  `5^12 6^8` 等），以及半笼、部分笼、初期笼、开口笼、畸变笼；
* HOP 得到的候选掩码会跳过不可能属于笼的水分子，这是大体系仍然可算的关键。

### 3. 客体分子识别

客体是**分子**而不是原子：

* 有拓扑（`.tpr`、`.gro`、`.pdb`）时，`-guest` 选中的原子按残基分组；
* 无拓扑（扩展 XYZ）时，按共价半径成键判断：`d <= 1.15 (r_i + r_j)`（系数可调），
  使用考虑周期边界的近邻列表加速；
* 每个分子给出一个周期性正确的中心，所以全原子 CH4 是 1 个客体、CO2 也是 1 个。

只选中心原子（`-guest "resname CH4 and name C"`）时每个客体只有一个原子，
效果与联合原子模型一致。

### 4. 笼追踪

相邻帧的笼按水分子集合的 Jaccard 重叠、客体身份与类型连续性匹配，并容忍少量
漏检。输出包括：

* 每个轨迹的笼寿命；
* 笼型跃迁事件及其汇总；
* 每个笼的客体占据（空 / 单占据 / 多占据）；
* 笼形品质：笼心到顶点距离的均值与标准差、球形度 `1 - std/mean`、
  顶点协方差各向异性；
* 客体逃逸（笼消失）与重捕获（同一客体重新成笼）事件。

### 5. 基于笼心空间关联的相判定

两个笼共享一个**经过几何校验**的面时才连边：至少 3 个公共水氧、两笼心位于该面
两侧、且 `|d(笼心,笼心) - (d_a + d_b)|` 在容差内。该网络的连通分量即**晶畴**。
相（`sI`、`sII`、`sH`、`mixed`）由最大晶畴的组成决定，并用晶格相干性缩放，
再与 `hytopo/ideal_crystal/` 中的理想结构交叉校验：

* 首次使用时从 `sI.pdb`、`sII.pdb`、`sH.pdb` 提取参考笼心距签名并缓存；
* 实测的面共享距离分布与各参考按**丰度加权**比较，只有几个 `5^12 6^4` 的体系
  不会被误判成 `sII`；
* 同时给出晶畴尺寸（笼数）、晶畴半径（Å）以及最大晶畴之外的笼占比
  （界面 + 无定形）。

想退回“纯组成比”判相可加 `--no-ideal-reference`。

### 6. 成核

新增 `--nucleus-path`，自动开启搜笼；`--nucleus-only` 只保留局部成核分析、逐帧汇总和关键快照，关闭常规跟踪、判相、大型逐客体表和逐原子输出。需要 HOP，使用 `auto` 或 `water`，不能使用旧版 `guest` 的局部环编号。示例：

```bash
python -m hytopo -top ../nucleation/npt.tpr -traj ../nucleation/npt.xtc \
  -guest 'resname CH4' --nucleus-only --stop 5001 --n-procs 6 -outdir npt_path
```

1. 原有 `Nmax_hyd` 是最大有序水团簇的概率权重和，旧方法取整后检测持续越阈；不保证最大团簇身份连续。`hop_onset_waters.tsv` 回放该帧给出实际水氧和权重。
2. 完整笼（含空笼）和有客体、面连通、至少 6 面、闭合度 ≥ `--nucleus-closure`（0.45）的壳层组成图。只有共享同一环且中心在环面两侧才连边。沿图展开周期坐标；中心及回转半径为等权笼心统计，贯穿周期盒时记 NaN。用 `water` 可单独分析完整笼。
3. 跨帧至少共用 8 个水氧且重叠占较小集合 ≥ `--nucleus-overlap`（0.4）。优先最近观测，再按 Dice 重叠与共用客体数贪心一对一延续。`--nucleus-gap-ps` 默认 100 ps，缺失不计为生长。分裂、合并为重叠线索，不保证唯一谱系。
4. 回溯候选必须从至少 `--nucleus-min-cages`（3）个笼或壳层、其中至少 1 个完整笼开始。默认向后 `--nucleus-horizon-ps`（5000 ps）检查，首尾窗口各 `--nucleus-window-ps`（1000 ps）。首窗至少 70% 的帧满足初始条件，尾窗至少 70% 有 ≥5 个笼或壳层（初始门槛+2）且 ≥2 个完整笼；全段至少 70% 有同一分支，首尾窗中位规模增加至少 2。比例 `--nucleus-support` 可调。窗口右端不含，每窗至少两帧。请用等间隔采样；时间须严格递增。没有足够后续时间的候选不能确认。
5. 独立检查同一笼型、同一组骨架原子的闭合复现。首尾窗及全段均达到上述支持比例才记为高复现，不要求每帧连续，也不要求客体身份不变。它不是临界核判据。

`05_nucleation/` 下 `nucleus_site.json` 汇总，`embryos.tsv`、`lineages.tsv`、`lineage_links.tsv` 保留团簇、谱系和竞争链接；`recurring_cores.tsv` 列出至少出现两次的相同骨架。`growth_candidates.tsv` 每条满足条件的分支只取首次触发；`sensitivity.tsv` 改变最小规模和前瞻时间。`site_N_guests.tsv` 在候选前后各两个前瞻区间回查同一批客体，track=0 表示未进入合格图。`landmark_overlap.tsv` 比较关键帧成员。`candidate` 为首个候选，后续为 `site_2` 等；`.ndx` 中原始原子序号从 1 起，位点 ID、帧从 0 起。坐标 Å，时间 ps。局部 PDB 仅为结构示意，非完整重启构型。

以上为路径上的操作性标记，不能将其解释为经过承诺概率验证的临界晶核。

### 模板筛查与承诺概率

`--template auto` 检查原轨迹开始最多三帧，即使 `--start` 在后面。各帧最大连通完整笼域至少 8 个笼，且相对首帧保留至少 50% 的水，才跳过自发成核判定。该判据只能说明初态可能已有晶体，不证明来源。用 `present` 或 `absent` 覆盖。

需要与原始模拟一致的 TPR、XTC、MDP、TOP/ITP、统一目标温度和 PATH 中的 GROMACS。`check` 核对步长、温控和可解析的水几何；有同名日志时也检查生产参数。`prepare` 提取完整体系（不是示意 PDB），独立设置速度种子与随机项种子，并核对新拓扑。先标定液相、生长态与驻留时长，再发射。

```bash
hytopo committor check npt
hytopo committor prepare npt --frame 2198
hytopo committor run shots_npt_2198 --limit 2
hytopo committor score shots_npt_2198
```

只有 `run` 启动模拟。不加 `--limit` 会运行全部待发射任务（默认 `--shots 120 --ps 5000`，累计 600 ns）。`--interval 20 --hold 500` 设置输出间隔和驻留时间，单位 ps。最大连通完整笼团簇首先持续达到 ≤`--a-max 0` 或 ≥`--b-min 8` 分别判 A/B。用 `--members` 替代 `--frame` 可从成员表确定帧，并要求至少共享 8 个原骨架水氧，属不同的局部概率。`committor.json` 给出已决分支 B/(A+B) 及精确二项 95% 区间。未决不记作失败。只有全部已决且区间在 [0.40, 0.60] 内才标记 `near_half`。这是固定样本量的筛查约定，不证明已找到临界核。不可混合构型或重复使用相同种子。

### 7. 笼结构转变路径与频率

`08_plots/cage_transition_pathways.{pdf,svg,png}` 将环形有向弦图与镜像频率图组合。带的颜色表示来源，尖端指向目的状态，宽度对应次数。按双向总次数排序，在最多 9 个节点中选取最多 10 对。每行较多的方向为 A → B，反向为 B → A，不代表统一的生长或分解方向。完整计数保留在表中。

频率 = 转变次数 / **首末分析帧之间的时间（ns）**，包括首尾无笼的时段。它不是反应速率常数或条件概率。时长不可用时只解释次数。比较时要统一采样间隔和分子选择。

- 精简模式：`02_cages/site_transition_frequency.tsv` 按客体位点比较相邻帧的原始分配，含完整笼之间的变化。`Unassigned` 不等于液态。`site_flux.tsv` 和 `site_transitions.tsv` 按大类统计，`site_pathways` 画进入和离开完整笼的变化。
- 完整追踪：`03_tracking/cage_transition_network_edges.dat` 结合笼轨迹中的类型变化与经三次观测多数平滑的客体环境变化。出现和消失属于记账事件，不代表液态。`cage_transition_network` 矩阵色标为 log₁₀(1 + 次数)。另存原始位点表，口径不同，不能混用。

无转变时不生成有向图。已有追踪表可用 `from hytopo.network import generate_network_from_tables` 和 `generate_network_from_tables("run/03_tracking", outdir="run")` 重绘。

### 8. 报告与采样受限的寿命

查看 `report.html`（内嵌图表）、`final_summary.txt`（英文）或 `summary_zh.md`（中文）。PDF/SVG 保留可编辑文字，PNG 为 400 dpi。不同设置请用新目录。

`03_tracking/cage_lifetime.dat` 记录**追踪跨度**，可含容许的漏检和笼型变化。`closed_cage_runs.tsv` 只记录相同笼型、相同骨架原子集合在连续采样帧中的完整笼；断开或换水即另起一段，换客体本身不分段，计入空笼。若一次连续存在且检测无误，首次、末次检出在 tᵢ 和 tⱼ，寿命下界为 tⱼ − tᵢ，上界为 tⱼ₊₁ − tᵢ₋₁。接触观测边界时无有限上界。每 100 ps 一帧，前后都没有的单帧检出只能约束为 0–200 ps，并非零寿命。帧间断开重组或完全未检出的短笼无法直接恢复。

`cage_persistence.tsv` 以每次完整笼检出为时间原点，不计缺少后续帧的起点。`continuous` 要求逐帧都在，`intermittent` 只要求两端在，两者之差表示中途消失又出现的比例。`miss_fraction` 是每 s 帧取一帧时，当前已检出段被漏掉的比例，平均所有 s 种起始偏移。每个长 m 帧的段贡献 max(0, 1 − m/s)。不能据此直接推断原始轨迹漏检率。等间隔时附带 `exponential_scale_ps = −lag / ln(continuous)`，只在单指数衰减假设下有解释意义；不同滞后值不一致时不要当作校正寿命。

`hytopo npt --lifetime-target-ps 5 --md-step-ps 0.002` 会建议间隔 ≤0.5 ps，并写出 `sampling_override.mdp`，其中 `nstxout-compressed = 250`。时间步长必须按真实模拟核实。此文件只给出输出频率，不是完整 MDP。先用 `--stride 1`；若原始帧仍太稀，应从有效检查点补跑高频片段，并在不同抽样间隔下验证持续率是否收敛。每个目标寿命取十个样本是经验起点，不是精度保证。

### 9. 工程能力

* 默认全核并行（识别 CPU 亲和性、cgroup 配额、SLURM/PBS/SGE 变量），
  worker 数不超过待分析帧数；
* 断点续跑（`--checkpoint-every`、`--resume`），续跑结果与一次跑完**逐字节一致**；
* 单行进度条，显示速率与 ETA；
* Numba 内核 + 纯 Python 回退（`--no-numba`）；
* 回归基准：给单帧结果打指纹，内核改动若改变结果会直接报错。

---

## 安装

### 从源码（推荐）

```bash
git clone https://github.com/surfactant80/hytopo.git
cd hytopo
pip install .
```

开发模式（可编辑安装，含 pytest）：

```bash
pip install -e ".[dev]"
```

### 从 wheel 安装

```bash
pip install hytopo-1.1.1-py3-none-any.whl
```

### 用 conda

```bash
conda create -n hytopo python=3.11
conda activate hytopo
conda install -c conda-forge numpy scipy mdanalysis numba matplotlib networkx
pip install .
```

安装后即可使用 `hytopo` 命令。不想安装时也可以直接：

```bash
python -m hytopo -h
```

> 注意：如果从旧版本（包名 `HyTopo`）升级，请先删除旧的 `__pycache__` 目录，
> 因为 numba 的磁盘缓存记录了旧模块名。

---

## 依赖

| 包 | 版本 | 用途 |
|---|---|---|
| Python | ≥ 3.10 | |
| numpy | ≥ 1.22 | 数组与线性代数 |
| scipy | ≥ 1.8 | 球谐函数 |
| MDAnalysis | ≥ 2.0 | 轨迹读取、周期距离 |
| numba | ≥ 0.56 | 环感知、笼装配 |
| matplotlib | ≥ 3.5 | 绘图与报告插图 |
| networkx | ≥ 2.8 | 跃迁网络 |

可选：`pytest`（测试）。

没有 numba 也能运行，只是更慢（`--no-numba` 强制使用 Python 回退）。

---

## 快速上手

只做 HOP：

```bash
hytopo -top system.tpr -traj traj.xtc
```

HOP + 笼搜索：

```bash
hytopo -top system.tpr -traj traj.xtc -guest "resname CH4" --find-cages
```

生产跑（稀疏可视化输出）：

```bash
hytopo -top system.tpr -traj traj.xtc \
  -start 0 -stop 10001 -stride 2 \
  -guest "resname CH4" --find-cages \
  --cage-pdb-stride 100 --hop-pdb-stride 1000 \
  -outdir hydrate_analysis
```

只搜索笼（不做 HOP）：

```bash
hytopo -top system.tpr -traj traj.xtc -guest "resname CH4" \
  --find-cages --skip-hop --no-nucleation
```

周期性扩展 XYZ：

```bash
hytopo -top trajectory.etxyz -water "element O" -oxygen "element O" \
  -guest "element C" --find-cages
```

运行结束后打开 `hydrate_analysis/report.html`。

---

## 输入与选择器

| 选项 | 含义 | 默认 |
|---|---|---|
| `-top`、`--top` | 拓扑/结构文件（不用前缀模式时必需） | – |
| `-traj`、`--traj` | 轨迹文件 | 只读拓扑 |
| `-water`、`--water-selection` | 水分子选择 | `resname SOL` |
| `-oxygen`、`--oxygen-selection` | 水氧选择 | `name OW` |
| `-guest`、`--guest-selection` | 客体原子/分子选择 | 无 |
| `-start`、`--start` | 起始帧 | 0 |
| `-stop`、`--stop` | 结束帧（不含） | 末尾 |
| `-stride`、`--stride` | 帧间隔 | 1 |

氧原子选择实际是 `(water) and (oxygen)`。扩展 XYZ 的选择语法为 `all`、
`element X`、`name X`、`species X`、`resname X`、`index a:b`。

客体重组（`-guest-grouping`）：`auto`（有拓扑用残基、无拓扑用共价键）、
`residue`、`bonded`、`none`（每个原子一个客体，兼容旧行为）。成键判据为
`d <= scale (r_i + r_j)`，系数用 `--guest-bond-scale`（默认 1.15）。

---

## 命令行选项

完整列表见 `hytopo -h`，按组说明如下。

**分析模式** —— `--find-cages`、`--skip-hop`、`--no-exclude-liquid`、
`--include-ice-for-cage`、`--standard-cages-only`。

**HOP 参数** —— `--oo-cutoff`(3.5)、`--dist-smooth`(0.15)，以及阈值
`--hyd-crys-*`、`--hyd-pre-*`、`--ice-q-min`、`--coord-min/max`、`--pc-hyd`、
`--pc-ice`、`--delta-s`、`--c-e-center`、`--sigma-ce`、`--sigma-count`。

**笼参数** —— `--cage-oo-cutoff`(3.6)、`--guest-radius`(6.2)、
`--face-radius`(7.2)、`--min-ring`/`--max-ring`(4/6)、`--ring-planarity`(1.5 Å)、
`--max-local-cycles`(每帧 5000)、`--max-rings-per-guest`(56)、`--beam-width`(64)、
`--candidate-limit`(20)、`--cage-dedup-overlap`(0.85)，各种部分笼阈值，
候选掩码概率（`--liquid-exclude-prob`、`--hyd-candidate-prob`、
`--ice-candidate-prob`），以及 `--ring-backend {auto,python,numba}`。

**追踪** —— `--no-tracking`、`--tracking-gap`、`--tracking-water-overlap`、
`--tracking-same-guest-overlap`、`--tracking-dedup-overlap`、
`--occupancy-radius`、`--occupancy-center`。

**相判定** —— `--no-phase-analysis`、`--phase-min-cages`、
`--phase-min-confidence`、`--phase-transition-persistence`、
`--phase-mixed-margin`、`--phase-lattice-cutoff`、`--phase-lattice-tolerance`、
`--phase-min-coherence`、`--no-ideal-reference`、`--phase-reference-weight`。

**成核** —— `--no-nucleation`、`--nucleation-method
{fixed,adaptive,commitment}`、`--nucleation-min-size`、
`--nucleation-persist-frames`、`--nucleation-allow-gaps`、
`--nucleation-baseline-frames`、`--nucleation-baseline-sigma`、
`--nucleation-adaptive-min-size`、`--nucleation-min-growth`、
`--nucleation-min-slope`。

**输出** —— `-outdir`、`--timeseries`、`--labels`、`--no-labels`、
`--label-stride`、`--hop-pdb`、`--no-hop-pdb`、`--hop-pdb-stride`、
`--cage-stat`、`--shell-stat`、`--cage-pdb-dir`、`--no-cage-pdb`、
`--cage-pdb-stride`、`--no-plots`、`--no-report`。

**性能** —— `--no-numba`、`--serial`、`--n-procs`、`--chunksize`、
`--checkpoint-every`、`--resume`。

**其他** —— `-q/--quiet`、`--verbose-guests`。

---

## 输出结构

输出按编号目录分类：

```text
hydrate_analysis/
  report.html                     内嵌中文摘要与图表
  README.txt                      文件清单
  final_summary.txt               纯文本汇总
  summary_zh.md
  01_timeseries/hydrate_timeseries.dat
  02_cages/cage_stat.dat
  02_cages/guest_shell.dat
  02_cages/site_flux.tsv, site_transitions.tsv, site_transition_frequency.tsv
  02_cages/guest_sites.tsv
  03_tracking/closed_cage_runs.tsv, lifetime_sampling.json, cage_persistence.tsv
  02_cages/cage_center_distances.dat
  03_tracking/cage_lifetime.dat
  03_tracking/cage_transitions.dat
  03_tracking/cage_transition_summary.dat
  03_tracking/cage_occupancy.dat
  03_tracking/cage_quality.dat
  03_tracking/guest_events.dat
  03_tracking/cage_transition_network_{nodes,edges}.dat
  03_tracking/cage_network_events.dat
  04_phase/hydrate_phase_timeseries.dat
  04_phase/hydrate_phase_transitions.dat
  04_phase/phase_domains.dat
  05_nucleation/template_check.json, nucleus_site.json
  05_nucleation/growth_candidates.tsv, candidate_path.tsv, sensitivity.tsv
  05_nucleation/candidate.pdb, candidate.ndx, candidate_members.tsv
  05_nucleation/nucleation_summary.txt
  05_nucleation/nucleation_timeseries.dat
  06_labels/hydrate_labels.dat
  06_labels/hydrate_labels.pdb
  07_cages_pdb/cages_frame_*.pdb
  08_plots/cage_transition_pathways.{pdf,svg,png}
  08_plots/*.{pdf,svg,png}
  09_views/view_*.vmd, view_*.pml
```

大部分表格为 TSV。旧网络表按空白符分列并以 `#` 注释，`# elapsed_ns` 记录重绘所需时长。实际文件取决于启用的模块。

关键列说明：

* `hydrate_timeseries.dat` —— HOP 统计量、`Nmax_hyd`/`Nmax_ice`、各笼型计数、
  `total_cages`。
* `hydrate_phase_timeseries.dat` —— `phase`、`confidence`、各相得分、组成、
  `domain_size`、`domain_radius`、`interface_fraction`、`coherence`、`n_domains`，
  以及理想结构参考分。
* `phase_domains.dat` —— 每个晶畴一行（排名、笼数、相、得分、半径）。
* `cage_center_distances.dat` —— 各笼型对的**面共享笼心距**统计
  （count、mean、median、min、max）。
* `cage_quality.dat` —— 每个笼的球形度与各向异性。
* `guest_events.dat` —— 逃逸/重捕获事件。

---

### 笼 PDB 中的残基名含义

`07_cages_pdb/cages_frame_*.pdb` 里**每个笼是一个 HETATM 残基**：

* `resid` 是该帧内的笼编号；
* 每个残基的第一个原子是 `CNT`，残基名 `CGE`（元素 `X`），标记笼心位置；
* 该笼的每个水氧原子的残基名就是笼型代码，`name`/`element` 列写伪元素，
  B-factor 列写同一个型号码，方便 VMD/PyMOL 直接按类型着色；
* `CONECT` 记录按笼的成环边连接这些氧原子；坐标以笼心为基准做了周期性展开，
  所以跨边界的笼不会被切断。

PDB 残基名只有 3 个字符，因此共用同一代码的类型靠 **B-factor** 区分：

| 残基名 | 笼型 | 伪元素 | B-factor |
|---|---|---|---|
| `SML` | `5^12` | C | 1 |
| `LR1` | `5^12 6^2` | N | 2 |
| `LR2` | `5^12 6^4` | S | 3 |
| `SHM` | `4^3 5^6 6^3` | P | 4 |
| `SHL` | `5^12 6^8` | F | 5 |
| `T13` | `5^12 6^1` | O | 6 |
| `T15` | `5^12 6^3` | B | 7 |
| `T17` | `5^12 6^5` | I | 8 |
| `T18` | `5^12 6^6` | K | 9 |
| `A13` | `4^1 5^10 6^2` | V | 10 |
| `A14` | `4^1 5^10 6^3` | Ti | 11 |
| `A15` | `4^1 5^10 6^4` | Cr | 12 |
| `A16` | `4^2 5^8 6^4` | Mn | 13 |
| `HSM` | `half 5^12` | Xe | 21 |
| `HLR` | `half 5^12 6^2` / `half 5^12 6^4` | Xe | 22 / 23 |
| `HSH` | `half 4^3 5^6 6^3` / `half 5^12 6^8` | Xe | 24 / 25 |
| `HT1` | `half 5^12 6^1` / `6^3` / `6^5` / `6^6` | Xe | 26 / 27 / 28 / 29 |
| `HA1` | `half 4^1 5^10 6^2` / `6^3` / `6^4`、`half 4^2 5^8 6^4` | Xe | 30 / 31 / 32 / 33 |
| `P12` | `partial 5^12` | Al | 45 |
| `P14` | `partial 5^12 6^2` | Si | 46 |
| `P16` | `partial 5^12 6^4` | Cl | 47 |
| `INC` | 初期笼 incipient | Y | 41 |
| `OPN` | 开口笼 open | Zr | 42 |
| `DST` | 畸变笼 distorted | Nb | 43 |
| `PAR` | 一般部分笼 partial | Xe | 44 |
| `OTH` | 其他 other | Xe | 50 |

这些代码与追踪表、跃迁表里的 `cage_type` 列完全一一对应，可以据此反查统计量。


## 各分析器的原理

**HOP。** 每个水氧用最近 4 个邻居描述：四面体度 `qtet` 与键取向相关向量 `q3m`。
邻居间的相关度转化为交错/重叠氢键计数，在最近邻壳层内平滑（CSR 图，混合系数
0.15），再用 Fermi/高斯门函数得到各相倾向，取置信度最高且通过结构门限的状态
作为标签。

**笼。** `auto` 和 `water` 先按共环和三配位规则装配闭合曲面，再判定客体；`auto` 额外对未匹配客体的环面打分。只有 `guest` 围绕每个客体做束搜索。

**相。** 面共享的笼心构成晶格网络，最大连通分量即晶畴。组成只在最大晶畴上统计，
并与理想结构的距离签名混合，因此孤立或缺陷笼无法把相“带偏”。

**成核。** `Nmax_hyd` 需要持续超过阈值（可允许少量间隙）。`fixed` 用
`--nucleation-min-size`；`adaptive` 从初始基线估计阈值；`commitment` 额外要求
增长量与正斜率。

---

## 性能

计时时请区分 JIT 预热、逐帧分析、追踪与文件读写。长轨迹优先使用精简模式或降低 PDB 输出频率。`--n-procs 0` 自动选择可用 CPU；内存或磁盘成为瓶颈时减少进程。参见[基准测试方法](benchmarks/PERFORMANCE.md)。

## 并行、断点续跑与长跑

多进程默认开启。worker 数为 `min(可用 CPU 数, 待分析帧数)`，其中“可用”会综合
`HYTOPO_NPROCS`、调度器亲和性、cgroup CPU 配额以及 SLURM/PBS/SGE 变量。
可用 `--n-procs N` 指定，或 `--serial` 关闭。

长跑可中断续跑：

```bash
hytopo ... --checkpoint-every 200 --outdir run
# ……崩溃或 Ctrl-C……
hytopo ... --checkpoint-every 200 --outdir run --resume
```

检查点保存追踪器状态以及每个输出文件的字节偏移；续跑时先按偏移截断输出，再继续
写入。续跑结果与一次跑完逐字节一致。参数或轨迹不一致时会拒绝续跑。

---

## 验证与基准

`hytopo.benchmark_regression` 会对单帧结果打指纹（HOP 统计量、标签哈希、完整笼
清单、笼型计数、完整 guest shell 表），并与基准文件比对：

```bash
python -m hytopo.benchmark_regression \
  -top system.tpr -traj traj.xtc -guest "resname CH4" \
  --frames 0,500,1000,1500 --golden my_reference.json --write-golden
```

输出每帧墙钟时间与 `REGRESSION : PASSED/FAILED`。用
`--golden 文件 --write-golden` 生成基准。

`hytopo.benchmark_scaling` 用合成的百万原子体系测量局部图构建性能。

测试套件：

```bash
python -m unittest discover -s hytopo -t .      # 或 python -m unittest hytopo.test_core
```

---

## Python API

```python
from hytopo.config import AnalysisConfig, TrajectoryConfig, CageParameters
from hytopo.runner import run

config = AnalysisConfig(
    trajectory=TrajectoryConfig(top="system.tpr", traj="traj.xtc",
                                guest_selection="resname CH4"),
    find_cages=True,
)
run(config)
```

逐帧构件也可直接调用：`hytopo.cage.analyze_cages_for_frame`、
`hytopo.hop.analyze_hop_from_graph`、`hytopo.cage_lattice.build_cage_lattice`、
`hytopo.phase.classify_phase`、`hytopo.tracking.CageTracker`。

---

## 常见问题

**报 `No water oxygen atoms found`** —— 选择器没匹配上。GROMACS 常用
`-water "resname SOL" -oxygen "name OW"`；可先用 `-oxygen "name O"` 或
`element O` 试。

**找不到笼** —— 使用前缀模式或 `--find-cages`，检查周期盒、氧原子名、Å 单位及 HOP 过滤。完整笼不要求客体。

**未输出成核结果** —— 检查 `05_nucleation/template_check.json`。初态已有晶体时跳过自发成核；确有理由才用 `--template absent` 强制分析。检查 `--no-nucleation` 与 `--skip-hop`。

**很慢或内存不足** —— 检查 `--n-procs`（每个 worker 会各自读一遍拓扑），
或降低 `--max-rings-per-guest`/`--beam-width`，并把 `--cage-pdb-stride`、
`--hop-pdb-stride` 调大。

**numba 出问题** —— 用 `--no-numba` 回退到等价的 Python 内核。

**MDAnalysis 读不了轨迹** —— GROMACS 用 `.tpr` + `.xtc`；拓扑与轨迹必须描述
同一批原子。

**没有路径图** —— 使用多帧轨迹并提供客体选择，或开启笼追踪。确认对应表有转变且没有关闭画图。

## 引用与许可

如使用 HyTopo，请引用正式期刊论文并注明软件版本。机器可读信息见 [CITATION.cff](CITATION.cff)。

> Zherui Chen, Shuquan Huang, Ke Xu, Zhanbo Li, Xinyu Song, Haijun Wang, Dingyuan Tang, Qingxia Liu, and Yajun Deng. [HyTopo: A High-Performance Hierarchical Algorithm for Mapping the Structural Evolution and Transition Networks of Gas Hydrates](https://pubs.acs.org/enfuem/article/doi/10.1021/acs.energyfuels.6c04935/5498801/HyTopo-A-High-Performance-Hierarchical-Algorithm). *Energy & Fuels* (2026). DOI: [10.1021/acs.energyfuels.6c04935](https://doi.org/10.1021/acs.energyfuels.6c04935).

```bibtex
@article{Chen2026HyTopo,
  author = {Chen, Zherui and Huang, Shuquan and Xu, Ke and Li, Zhanbo and
            Song, Xinyu and Wang, Haijun and Tang, Dingyuan and Liu, Qingxia and Deng, Yajun},
  title = {{HyTopo}: A High-Performance Hierarchical Algorithm for Mapping the
           Structural Evolution and Transition Networks of Gas Hydrates},
  journal = {Energy \& Fuels},
  year = {2026},
  doi = {10.1021/acs.energyfuels.6c04935},
  url = {https://doi.org/10.1021/acs.energyfuels.6c04935}
}
```

**许可证。** hytopo 以 **GNU 宽通用公共许可证第 3 版或其后续版本**
（LGPL-3.0-or-later）发布，详见 `LICENSE`（LGPL-3.0）与 `COPYING`
（GPL-3.0，LGPL 通过引用并入）。你可以把 hytopo 作为库用于自己的程序
（包括闭源程序），修改并分发 hytopo 本身时需继续使用 LGPL。
