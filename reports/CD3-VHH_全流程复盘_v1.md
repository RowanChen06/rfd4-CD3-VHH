# CD3-VHH 项目全流程复盘
## 用 RFD4-Proteina 做 CD3ε 纳米抗体从头设计：参数、代码、结果与原理

**版本** v1.0 ｜ **日期** 2026-12-09 ｜ **范围** 阶段 0–6 全部工程与结果
**数据口径** 以 `0_campaign_ledger/campaign.sqlite` 为唯一真值，辅以磁盘实盘核对（差异在第 6 章单列）
**配套** 5 张自制统计图（`reports/figures/`）、参数速查表（附录 A）、复现命令（附录 D）

> **阅读提示**：本文把“**代码/配置里能查到的事实**”与“**基于模型机理的推断**”分开写。凡写“推断”的地方，都给了可验证的间接证据；凡涉及数值，都注明了出处。参数名称一律保留配置文件里的原始拼写，方便检索。

**目录**

**0　一页纸结论**　做了什么 / 漏斗 / 三句真话

**1　项目全貌**　技术路线 / 产物地图 / 数据流 / 账本

**2　模型原理**　三套表征 / 采样器 / recycle / 条件 / partial diffusion / 三个边界

**3　六个阶段逐个拆解**　每阶段的参数、产物、结果与解释

**4　结果与统计**　分布 / 判别力 / 多样性 / 表位与 paratope / 序列证据

**5　八条判断**　证据 → 机制 → 决策含义

**6　风险与未解问题**　含口径冲突

**7　下一步建议**　P0–P3，及不建议做的事

**附录 A–E**　参数速查 / 产物索引 / 术语 / 复现命令 / 新增脚本

---

# 0. 一页纸结论

## 0.1 做了什么

用 RFD4-Proteina（NVIDIA 开源的 RFdiffusion 系最新一代蛋白质生成模型，本项目锁定 `rfd4-proteina-flow-release-2026-10-19.ckpt` + `rfd4-proteina-ae-release-2026-10-19.ckpt`）在 **CD3δ/ε 异二聚体** 的固定表位上，从头设计 **VHH 单域抗体**：只重设计三个 CDR，框架与靶点保持不动，热点（hotspot）指定结合位置，再用 **AlphaFold3 双 oracle（on-target 重折叠 + apo 重折叠）** 做“能不能折回设计构象”的判据筛选，最后对通过者做 **partial diffusion 局部精修**。

## 0.2 三段漏斗

| 阶段 | 投料 | 通过 | 通过率 | GPU·h | 单通过成本 |
|---|---|---|---|---|---|
| 阶段 3 首轮 pilot（账本口径，seed=42） | 14 个设计 | 1（双判据） | 7.1% | 0.598 | 0.60 GPU·h |
| 阶段 3 复跑（5 个 seed，未入账） | 70 个任务 | 1（仅 ppi） | 1.4% | 未计 | — |
| 阶段 4+5 扩产与评估（5 批 × 100） | 500 个设计 | 12 | **2.4%** | 4.118 | **0.343 GPU·h** |
| 阶段 6 精修（12 父本 × 3 档 × 12 复制） | 432 个子代 | 288 keep | 66.7% | 2.347 | — |
| **合计** | 1016 个结构 | 12 + 288 | — | **≈7.06** | — |

![筛选漏斗](figures/fig1_funnel.png)

## 0.3 三句真话

1. **瓶颈不在生成，在判别。** 生成器几乎总能“够到”热点（通过者与失败者的热点满足率中位数都是 0.667），但它无法保证出来的界面在物理上真实存在——AF3 重折叠一刀砍掉 97.6%。所以**加算力生成更多并不能线性换来更多通过者**。
2. **多样性坍缩是这套流程最大的隐性成本。** 500 个设计只收敛出 **1 个结构家族、1 个表位、1 套 paratope 拓扑**；序列上有 474 种，骨架上只有 1 种。想要“不同结合模式”，改 seed 没用，必须改条件（换支架、换表位、换热点组合）。
3. **阶段 6 的“66.7% 提升”里有相当一部分是重折叠噪声。** 145 个序列与父本**完全相同**的子代中，仍有 108 个（74.5%）被判“改进”——同一序列、同一模型、只有坐标抖动。这个数字不能当成交付 KPI 汇报。

---

# 1. 项目全貌

## 1.1 为什么是这套技术路线

CD3ε 上的表位（本项目用三个热点：E56、E79 以及随机采样的第三点 E100–105）是一个**构象明确、界面不大、适合用刚性支架去“卡”** 的靶点。传统做法是免疫/噬菌体展示筛纳米抗体，周期以月计；生成式做法的价值在于**在给定表位上直接产出可折叠的结合体**，把“找结合体”变成“验证少量候选”。

选择 RFdiffusion 系而不是纯 sequence 模型（ProteinMPNN/ESM 类）的原因很直接：我们需要 **几何**（热点必须被“够到”、界面必须互补），而 diffussion 是唯一原生以坐标为输出的范式；RFD4-Proteina 又额外把**序列**也放进同一个扩散回路里联合生成，因此产出的 CDR 序列天然与几何自洽（这一点在阶段 6 得到了强证据，见 4.5）。

## 1.2 目录与产物地图

```
CD3-VHH/
├─ 0_campaign_ledger/        账本（SQLite）+ 14 份输入 + 19 份 resolved config + 判据 JSON
├─ 1_environment/            唯一的运行时事实来源 env.sh（CUDA/AF3 SIF/FoldSeek/MSA 服务）
├─ 2_annotated-cif/          输入构建：prepare_inputs.py（907 行）+ inputs/ 14 份带注解 CIF + sidecar JSON
├─ 3_small_generate_eval/    pilot：P12|P123/<7框架>/seed_<42|123|2024|3407|7>/ 共 70 个任务
├─ 4_expend_generate/        扩产：scale/P12/ADI-98218/batch0N_seedNN（5 批 × 100）+ 分片/canonicalize/verify 工具链
├─ 5_evaluation_aggregation/ 评估：build_inputs.py（软链农场）+ run_evaluate.sh（4 卡分片）+ 聚类 + 报告
├─ 6_refine_eval/            精修：parents.tsv + run_refine.sh + 432 子代 + 6 条 OR 判据
├─ canvases/ VHH/            只读的框架来源（7 个 VHH 结构）
└─ reports/                  跨阶段追溯、家系卷宗、序列审计、本复盘与图表
```

## 1.3 数据流（谁喂给谁）

```
14 份 annotated CIF ─┐
14 份 resolved 配置  ├─► 阶段3 pilot（seed=42，每输入 1 个设计）──► 账本：14 设计 / 28 次 AF3 / 1 通过
账本 campaign.sqlite ┘                       │
                                             │ 只保留 P12 × ADI-98218 这条线 + 三个热点
                                             ▼
阶段4：5 批 × 100 设计 = 500（seeds 42,46,50,54,58；4 分片；生成时不跑指标）
                                             │ canonicalize（replica 全局重编号）+ verify（500/500）
                                             ▼
阶段5：软链农场（500 个扁平 CIF）→ 4 分片 AF3（ppi + apo 双 oracle）→ 聚合 → FoldSeek 聚类 → 12 判据
                                             │ 12 个 antibody.pass 设计 = 父本
                                             ▼
阶段6：12 父本 × 3 档回退步数 × 12 复制 = 432 → 同口径重打分 → 6 条 OR → 288 keep
```

## 1.4 账本（campaign.sqlite）存在的意义

它不是日志，而是**防事后改口径**的审计链：`inputs → config_snapshots → runs → designs → oracle_evaluations → oracle_predictions → metric_observations → passer_evaluations`。三条硬规则在代码里被强制执行：

- **事件文件写后不可变**，判据只增不改（改阈值必须新建 `criteria_set` 版本）；
- **空值必须记 `missing`，不能当 0 或“通过”**；
- **只有协调者进程能写库**，其它脚本一律 `mode=ro` 打开，并在前后比对文件 sha256（阶段 5 的 `framework_compare.py` 就是这么做的，输出里带 `ledger_db_unchanged=true`）。

这三条看着像流程洁癖，实际是这套“多阶段、多批、多脚本”流水线能自证没算错的唯一办法。汇报时这是加分项，不是负担。

---

# 2. 模型原理：RFD4-Proteina 在生成什么

这一章是“知其所以然”的部分。所有参数都能在 `3_small_generate_eval/P12/ADI-98218/seed_42/hydra/.hydra/config.yaml`（569 行，hydra 的 resolved 全量配置）里查到。

## 2.1 三套耦合的表征

从配置和输出 CIF 的注解可以确认，模型同时维护三样东西：

| 表征 | 配置里的名字 | 物理含义 | 输出物证 |
|---|---|---|---|
| 主链 Cα 框架 | `model.bb_ca` | 每个残基的 Cα 位置 + 局部刚体朝向 | `*_generated.cif` 的 `Cartn_x/y/z` |
| 局部坐标（侧链） | `model.local_latents` | 相对主链框架的侧链内坐标 | 同上，以及 `design_metrics.BondLengthMetric` 的内坐标校验 |
| 序列概率 | `condition_sequence-probability-*` | 每个残基 20 种氨基酸 + 8 种核酸的类别分布 | **输出 CIF 里直接带 28 列逐残基序列概率** |

第三点是这套模型与“先生成骨架、再用 ProteinMPNN 补序列”的老流程的本质区别：**序列与结构在同一回路里被联合去噪**，配置里 `condition_decoder_on_sequence_prediction: true` 明确写了“结构解码器以序列预测为条件”。这解释了两件后面会反复出现的事：

- 为什么 CDR 区**从不出现 indel**（阶段 6 序列审计：432 个子代，0 indel）——长度是 scaffold 定死的，模型只改身份；
- 为什么“低噪声精修”会大量回吐父本序列（f015 档 75.7% 完全不变）——噪声低时结构条件强，序列解码器基本在复述输入。

> **一处需要留意的设计细节**：`inverse_folding: false` 但 `inverse_folding_method: resampled_forward_marginal`。说明模型**具备**给定结构反解序列的能力（从预测的边缘分布重采样），本次流程没启用。这是后续做“序列空间定向优化”的现成入口（见 7.3）。

## 2.2 采样器：不是 DDPM，是带时间重标定的向量场

关键参数：

- `sampling_mode: vf_tsr` —— 向量场（flow）+ **time-step rescaling**；
- `tsr_k` / `tsr_sigma`：主链 `16.0 / 3.0`，局部坐标 `4.0 / 12.0`；
- `t_lim_ode: 0.95`，`t_lim_ode_below: 0.02`：把积分限制在 [0.02, 0.95] 内，避开 t→0 与 t→1 两端的数值病态；
- 噪声日程 `mode: log, p: 2.0, tail_steps: 10, tail_step_multiplier: 2`：步长按对数分布铺开，并在末端 10 步加密一倍。

**为什么侧链和主链用两套 tsr？** 主链要“大步走”（k 大、σ 小 → 重噪弱、方向稳），才能找到正确的折叠拓扑；侧链要“多试探”（k 小、σ 大 → 重噪强），因为侧链构象空间是局部的、多模态的（χ1 的 ±60/180°），需要更大随机性才能跳出局部极小。这是“给不同自由度配不同探索温度”的标准做法。

## 2.3 60 步是怎么花的：recycle 日程

```
n_recycle = 0
n_recycle_schedule = [[10,9],[10,8],[10,5],[20,3],[10,2]]   # (步数, 剩余 recycle 数)
condition_on_recycle_remaining = true
```

把 5 段加起来是 **60 步**，与命令行的 `nsteps=60` 对应。含义是：整条轨迹被切成 5 轮，第 1 轮剩 9 次 recycle、最后 1 轮只剩 2 次。模型**知道**自己还剩多少轮（`condition_on_recycle_remaining`），于是早期轮次敢做大改动、后期轮次只做收敛。这与 AF3 的 recycle 概念同源，但用在扩散的“退火阶段”上。

对实战的含义：**改 `nsteps` 不等于线性增加质量**，真正决定“能改多远”的是噪声日程与 recycle 分配；阶段 6 里我们只改 `partial_trajectory_fraction_steps` 而不动 `nsteps`（始终 60），就是为了只调“起点噪声”、不调“退火预算”，让三档可比较。

## 2.4 条件：热点、坐标组、以及“哪部分来自输入”

输入 CIF 被 `2_annotated-cif/prepare_inputs.py` 注入了整套 AtomWorks 注解，落到生成时是这些条件：

| 注解 | 作用 |
|---|---|
| `condition_hotspot_1_atom` | 每个原子一个布尔：是否是热点（E56/E79/E105 的侧链原子） |
| `annotation_src-coordinate-conditioned-region_1_atom` | 哪些原子来自输入坐标（靶链、VHH 框架），哪些是"要生成的"（CDR） |
| `condition_CoordinateGroup_1_atom` | 坐标组编号（本例：主干 1，侧链/sentinel −1） |
| `condition_index-group_1_token` | 同源索引组（让靶链与 VHH 各自成组） |
| `condition_cath-label_1_residue` | 折叠类别（VHH = 2.60.40，免疫球蛋白样） |
| `annotation_expsegmin/max_1_residue` | 可扩展片段边界（CDR 的 sentinel 就是靠它插进去的） |
| `condition_sequence-probability-*` | 每一轮迭代写回的当前序列分布 |

**“框架不动”不是靠外力约束，而是靠三件事叠加**：（a）框架原子的 `src-coordinate-conditioned-region` 标记为“来自输入”，模型每步都被提醒它已有坐标；（b）CDR 用 sentinel（`<M>` 占位残基）挖空，模型只重建缺口；（c）扩散先验本身在低噪声段强烈偏好“贴近条件坐标”。实测证据：`design_motif_allatom_rmsd` 在 500 个设计里全部落在 **0.214–0.227 Å**，等于“框架与输入几乎逐原子重合”。

## 2.5 partial diffusion：回退步数 = 探索半径

阶段 6 的核心参数只有一个：`partial_trajectory_fraction_steps`（0.15 / 0.25 / 0.35）。它的语义是“从轨迹的第 (1−f) 段开始跑”——先把父本结构加噪到对应噪声水平，再只跑末端 f×60 步：

| 档 | 回退比例 | 实际步数 | 直觉 |
|---|---|---|---|
| f015 | 0.15 | 9 / 60 | 只允许局部弛豫，序列几乎不动 |
| f025 | 0.25 | 15 / 60 | 允许改 1–2 个残基 |
| f035 | 0.35 | 21 / 60 | 允许改 3–6 个残基、小幅改构象 |

这条曲线在本项目里被**定量验证**了（4.5）：序列与父本完全相同的比例 75.7% → 20.1% → 4.9%，单调下降；CDR 区突变数均值 0.26 → 1.33 → 2.29，单调上升。**“回退步数”确实就是“允许改动多少”的旋钮**，这是 partial diffusion 最值得记住的一条经验。

## 2.6 这个模型的三个边界（也是本项目的三个坑）

1. **热点是局部几何约束，不是表位指定。** 它只要求“热点原子附近 4.5 Å 内有你的原子”（`max_hotspot_distance: 4.5`），不规定你用哪个 CDR、以什么角度、形成多大界面。所以热点满足率可以很高而界面依旧不成立——本项目通过者与失败者的焦点满足率**完全一样**（都是 0.667），就是这条边界的直接证据。
2. **pTM / pLDDT 会饱和，不具备筛选力。** 500 个设计里 pTM 落在 83–90 的窄带，通过者 87–88、失败者中位 83——重叠严重；更极端的是 4 个失败设计的 binder pLDDT 比所有通过者都高（最高 92.62）。**置信度高 ≠ 设计对。**
3. **ipae 与 RMSD 不等价。** 二者相关系数只有 0.717。rep436 是活教材：界面 PAE 1.435 Å（看似完美）、pTM 90，但重折叠 RMSD 45.2 Å——AF3 对着一小片高置信接触给了高分，整体拓扑却是错的。**任何单指标判据都会被这类样本骗。**

---

# 3. 六个阶段逐个拆解

每个阶段固定五段式：**目的 → 输入 → 命令与关键参数 → 产物 → 结果与解释**。

## 3.1 阶段 0：账本与判据（一切数字的锚）

- **产物**：`campaign.sqlite`（19 张表）、`config/criteria_antibody_v1.json`、`criteria_ppi_v1.json`、`config/eval_plan.json`、`config/refine_plan.json`。
- **两条判据**（不可变，`missing_policy=fail`，即缺值按不通过处理）：

| 判据集 | 条件 | 用途 |
|:----------------|:----------------------------|:------------------|
| `cd3vhh-antibody-v1` | `oracle_ppi.min_ipae_coi ≤ 2.0` **且** `refolded_target_aligned_binder_rmsd.rmsd ≤ 2.0` | 主判据（"抗体式"结合） |
| `cd3vhh-ppi-v1` | `oracle_ppi.ptm_coi ≥ 80` **且** `min_ipae_coi ≤ 1.5` **且** `refolded_target_backbone_aligned_binder_rmsd.rmsd ≤ 2.5` | 副判据（"蛋白-蛋白界面"式） |

- **解释**：为什么用“PAE + RMSD”这一对？`min_ipae_coi` 衡量“界面残基之间的预测误差”，回答“AF3 认为这两条链在这里接触吗”；`aligned_binder_rmsd` 衡量“把靶点对齐后，重折叠出来的 binder 与设计坐标差多少”，回答“同一条链还折得回来吗”。**前者管“对不对上”，后者管“是不是同一个东西”**——必须成对使用，rep436 就是“对上了但不是同一个东西”。

## 3.2 阶段 1：环境（`1_environment/env.sh`，167 行）

这是整个项目**唯一**的运行时事实来源，所有脚本都 `source` 它。几个反直觉但关键的决定：

| 设置 | 值 | 为什么 |
|---|---|---|
| `CUDA_VISIBLE_DEVICES` | 强制 `0,1,2,3` + `CUDA_DEVICE_ORDER=PCI_BUS_ID` | 保证"物理卡号 = 逻辑卡号"，否则 4 分片会跑到同一张卡 |
| `unset CUDA_HOME/CUDA_PATH/...` | 清空 | 容器/宿主混用时，残留的 CUDA_HOME 会让 jax 去编错版本的 kernel |
| `CCD_MIRROR_PATH` / `PDB_MIRROR_PATH` | 置空 | 走 Biotite 内置 CCD；指向镜像反而会因缺文件报错 |
| `AF3_IMAGE` | `of3_af3_refolding_env-cuda13.sif` | AF3 **权重**（`af3.bin`）+ **OpenFold3 运行时镜像**，apptainer 1.5.4 以同路径 bind 进容器 |
| `AF3_CCD_DIR` / `LIBCIFPP_DATA_DIR` | `/home/usr001/tools/models/af3_ccd` | AF3 需要独立 CCD 库，与设计侧 Biotite 的 CCD 不是同一份 |
| `CD3_MSA_SERVICE` | `http://172.30.11.14:10001` | MSA 服务；但评估阶段显式 `msa_dir=null` 走单序列（见 3.6） |
| `FOLDSEEK_EXEC` | `.../foldseek`（10-941cd33） | 聚类固定版本，报告里要写版本号才可复现 |

- **解释**：这套 env 的本质是“把不确定性挡在流程之外”。GPU 编号、CCD 版本、AF3 镜像、FoldSeek 版本，任何一项漂移都会让“通过率”这个数字失去可比性。

## 3.3 阶段 2：输入构建（`2_annotated-cif/prepare_inputs.py`，907 行）

**目的**：把 7 个实验结构（PDB/mmCIF）里的 VHH 链，搬到 CD3δ/ε 靶点上，挖掉三个 CDR，写成带 AtomWorks 注解的“待生成”输入。

**流程（8 步）**：

1. `discover_frameworks` / `select_frameworks`：按 `design_spec.json` 取框架，缺省回退到目录扫描；
2. `choose_structure_file` + `detect_vhh_chain`：挑结构完整的那份，自动识别 VHH 链（本例 ADI-98218 → `B1`）；
3. `number_cdrs`：**主方案 anarcii**（`Anarcii().number({'VHH': seq})`，按 IMGT 27–38 / 56–65 / 105–117 取边界）；失败则回退 `_number_cdrs_anchor`（C23/W41/WG 锚点 + FR3 `RFT[SIF]` 校验 + CDR 长度 3–30 + FR4 `V(?:TV)?SS`）；
4. `place_vhh_onto_antigen`：以靶点 D:22–105、E:23–126 的主干原子做 `biotite.superimpose`；逐残基校验 `(auth_seq_id, res_name, atom_name)` 防链错配；**RMSD > 5.0 Å 或配对缺失就放弃叠合、保留原坐标并告警**（框架位姿自由）；
5. `_fold_cdr`：用 `insert_expandable_segment(seg_min=seg_max=原生 CDR 长度, atom_idx=CDR 首残基 N)` 插入 sentinel，删掉 CDR 区所有原子，再手工补 sentinel 与后邻 N 的 `SINGLE` 键——保留旧模板“C/N 双侧键接”的语义；
6. `build_annotated_frame`：**按 CDR3 → CDR2 → CDR1 逆序折叠**（因为删残基会移动后续编号，逆序才不会错位）；移除 `_expseg_uid`；残基 1-based 连续重编号、链名统一 `H`；断言恰好 3 个 sentinel；`C_SEQ` 用 ground truth 打框架残基（sentinel 自动 `<M>`）、`C_IDX` 全 True、`C_HOT` 全 False、`C_CATH = 2.60.40`、`C_CRD = generate`；
7. 主干掩码 = `N/CA/C/O` 且非 sentinel 且坐标有限 → `convert_to_internal_coords` + `materialize_internal_coords`（`C_CRDGRP` 主干 1、侧链/sentinel −1）；
8. `_validate` + 外部 `check_annotated_cif.sh`（900 s 超时）。

**产物**：`inputs/<表位>/<框架>/CD3__<框架>__<表位>.cif` + 同名 sidecar JSON（77 行，记录 sha256、链、CDR 序列、锚定位姿 RMSD、四项校验结果、`check_annotated_cif` 的 0 error/3 warning）。

**六个实测坑**（都写进了 sidecar 或 `prepare_summary.json`）：

- **sentinel 必须“三个且只三个”**：多一个少一个，模型就会把整段框架当生成区重写；
- **逆序折叠 CDR**：正序删残基会让后续 CDR 的区间编号漂移，这是最隐蔽的一类输入错误；
- **锚定位姿可以失败**：ADI-98218 的叠合 RMSD 0.8679 Å 很漂亮，但流程允许 >5 Å 时回退。回退并不意味着错——只是意味着“结合姿势由模型自己决定”，这类输入的通过率会显著不同；
- **`check_annotated_cif.sh` 只报 error/warning，不阻断**：3 个 warning 一直存在，属于已知噪声；
- **重跑不覆盖**：`prepare_summary.json` 里 14 条全是 `FileExistsError: 输出已存在且未指定 --overwrite`，`ok=false`——这是幂等保护，说明“输入已冻结”；
- **`regression_compare: absent`**：旧实现没有输出可比对，第一次迁移时这一项是空的，属于历史遗留（不影响正确性，但复现时要知道）。

> **原理层解释**：为什么一定要“挖洞 + sentinel”而不是“给 CDR 打 mask 让它重画”？因为扩散模型重建的是**坐标场**，不是“覆盖写”。把 CDR 原子物理删掉、用可扩展片段占位，模型才会把它当“缺失区”去生成；如果只是 mask，模型会倾向于保留输入坐标（信息泄漏），设计就退化成“复述”。

## 3.4 阶段 3：pilot（小规模摸底）

**目的**：在 14 个输入（7 框架 × 2 表位 P12/P123）上跑通全链路，拿到第一版通过率与成本。

**关键参数**（`run_info.txt` + resolved config）：

```
num_replicates=1  batch_size=1  seed=42
recycle_strategy=high/front_loaded
++generation.dataset.sampling_transforms=[{_target_:cd3_hotspot_sampling.ResampleP3Hotspot,
    min_atom_sasa:1.0, min_distance:5.0}]
metrics=all_metrics  metrics/refolding_oracles=af3
metrics/inline_metrics=all_inline_metrics_with_cdr_torsion
metrics_tags=[design, hotspot_conditioning, 3d_coordinate_conditioning, internal_coordinate_conditioning,
              interchain_interactions, cms, antibody, ppi_refolding, apo_refolding]
hardware.ngpus_per_node_=1  hardware.nnodes_=1  num_workers=0  compile_lengths=null
```

**产物**：每个任务 `inference_samples/<example_id>/` 下 5 个文件（设计 CIF、AF3 ppi 重折叠 CIF、AF3 ppi 置信度 JSON、AF3 apo 重折叠 CIF、AF3 apo 置信度 JSON）+ `inference_metrics/` 两张 CSV。

**结果**：账本口径 14 个设计、28 次 AF3、**1 个通过**（`design_P12_ADI-98218_rep01`：ipae 1.35 Å、RMSD 1.4551 Å、pTM 88、binder pLDDT 92.27）。其它 11 个的 ipae 在 13.2–25.6 Å、RMSD 38.3–66.1 Å——**不是“差一点”，是根本没对上**。成本 0.598 GPU·h（14 个串行任务，每个 134–185 s）。

**一个必须写进汇报的发现**：磁盘上 `3_small_generate_eval/` 实际有 **70 个任务**（7 框架 × 2 表位 × 5 个 seed：42/123/2024/3407/7），是 2026-12-02 的一次复跑，**未进账本**。我复核了这 70 个设计：**antibody 判据 0 个通过，ppi 判据 1 个通过**（同一个 P12/ADI-98218/seed_42，ipae 1.325、RMSD 2.2138）。也就是说，**同名同 seed 的两次生成，得到的是不同坐标**（sha256 不同，`8cc33f97…` vs `1ce23439…`，字节数却都是 1050363），而 RMSD 从 1.4551 漂到 2.2138，正好跨过 2.0 的门槛，把“通过”翻成“不通过”。

这不是 bug，是 bf16 + 非确定性 kernel + `torch_deterministic=false` 的必然结果。**它的直接后果是：任何贴着阈值的结论都不可复现。**

## 3.5 阶段 4：扩产（500 个设计）

**目的**：在唯一一条“跑得通”的线上（P12 × ADI-98218 × 三热点）加量，把通过数从 1 抬到两位数。

**关键参数与工程决策**：

| 决策 | 做法 | 理由 |
|---|---|---|
| 分 5 批 | `batch01_seed42` … `batch05_seed58`，每批 100 设计 = 4 分片 × 25 | 单批控制在 ~0.43 GPU·h，失败可局部重跑 |
| seed 分配 | 每批 4 个 seed（42–45 / 46–49 / … / 58–61） | 分片各用一个 seed，避免"4 张卡跑同一随机流" |
| 生成时不跑指标 | `metrics_mode=none`，命令里 `~metrics` | **生成与评估解耦**：生成阶段不调用 AF3，避免 4 卡争抢、避免指标失败拖垮生成 |
| 分片可合并 | `canonicalize` 把 `_jobN_generated.cif` 重命名为全局 `rep000..rep499` | 否则 `example_id` 里带 job 号，后续农场/聚类全乱 |
| 硬校验 | `verify_report.tsv` 必须 `100 100 0 0 0 0 100 100 0 OK` | expected/generated/missing/extra/empty/bad_cif/csv_rows/audit_unique/exit |
| 布局迁移 | `migrate_layout.py`：旧扁平 `scale/batch01/...` → 新嵌套 `scale/P12/ADI-98218/batch01_seed42` | 账本里的 `hydra.run.dir` 指向旧布局，迁移时若不一致就 `LEDGER_ACTIVE=0` 跳过入账（**这是 500 个设计在账本里没有指标的原因**） |

**产物**（每批）：`plan.tsv`（4 行分片命令）、`run_info.txt`、`design_index.tsv`（example_id/design_id/global_rep/job/seed/cif/sha256）、`sample_manifest.tsv`、`verify_report.tsv`、`hotspot_sampling.jsonl`（100 行，每个设计用的 P3 原子）。

**结果**：500/500 生成成功，0 缺失、0 重复、0 坏 CIF；实际耗时 2.1733 GPU·h（预算 16.0 的 13.6%）。

**P3 热点抽样**：500 条记录里 P3 落在 **22 种不同原子**上，最常见 `E101:ARG:O`(41)、`E100:PRO:CB`(35)、`E102:GLY:O`(31)。12 个通过者用到 11 种不同 P3。**抽样没有坍缩到单点**——这是阶段 4 做对的一件事（阶段 0 文档里担心的“7 个 arm 抽到同一 P3 原子”没有发生在这 500 个里）。

## 3.6 阶段 5：评估（把“能不能折回来”量出来）

**目的**：用一把与 pilot 逐字相同的尺子，测量 500 个设计。

**四步流水线**（`5_evaluation_aggregation/scripts/run_evaluate.sh`，366 行）：

1. **`build_inputs.py` → 软链农场**：把 500 个 canonical CIF 软链到一个扁平目录，并生成可校验 manifest。**五个硬断言**：拒绝 `_shards` 路径、必须在 `<batch>/inference_samples` 下、必须 `*_generated.cif`、名字不得含 `_job`、行数必须 500、`global_rep` 必须连续 0..499、sha256 与源 manifest 一致。
   *为什么非要做农场*：FoldSeek 的聚类键是 `(output_base_dir, dataset_name, task)`，而 `dataset_name = inputs_dir.name`——只有所有分片共用**同一个叶子目录名**，才能得到**一次全局聚类**而不是 4 份分片聚类。
2. **`cmd_check` → 配置预检**：用 `rfd4-evaluate --cfg job --resolve` 导出 resolved YAML，正则断言 9 个 metrics_tags、两个 oracle 名（`af3_ppi`/`af3_apo`）、**不含 `of3`**、不含 `unconditional_refolding`/`motif_*`/`developability`、`pre_oracle_filters` 已移除、`msa_dir=null`、农场 500 个 CIF、AF3 镜像/权重/FoldSeek 存在、根分区 ≥20 GiB。任何一条不过就拒绝开跑。
3. **`cmd_eval` → 4 分片并行**：`CUDA_VISIBLE_DEVICES=$i ... job_id=$i gen_njobs=4 hydra.run.dir=$OUT/hydra/job$i`，**分片间错峰 70 s**（等 job0 先把 JAX 编译缓存写出来，否则 4 个进程同时编译会互相踩）。每片写自己的 `per_example_metrics_job$i.csv`。
4. **`cmd_aggregate` → 聚合**：先核 4 片行数合计 = 500，再 `python -m rfproteina.inference_utils.aggregate_metrics <dir> --cleanup_chains=False --foldseek_threads=32 --sequence_probability_workers=32`；聚类另起一次，加 `--cluster_with_foldseek --cleanup=False --cleanup_chains=False`。

**十个关键开关，每个都有“不加会怎样”**：

| 开关 | 值 | 不加/反着设的后果 |
|---|---|---|
| `metrics/refolding_oracles` | `af3` | 默认是 `of3`，会静默换成另一个 oracle，与 pilot 不可比 |
| `~metrics/pre_oracle_filters` | 删除 | 默认的 pre-oracle 过滤会先丢一批设计，导致"500 变 4xx" |
| `delete_failing_pre_oracle` | `false` | 设 true 会删掉失败品，之后无法分析失败模式 |
| `unconditional_refolding` | **禁用** | 会产生第二个未变换的 refold 标签，`refold.untransformed` 歧义 → **整列 `refolded_*_rmsd` 静默消失** |
| `developability` | **禁用** | 无 `PYROSETTA_CONTAINER` 时抛 `OSError`，`raise_errors=True` 会连带丢掉该设计**全部** design 指标 |
| `oracle_ppi.template_query` | **不改** | 默认模板为空；手工覆盖会破坏与 pilot 的可比性 |
| `msa_dir` | `null` | 单序列模式；de novo 设计没有 MSA，硬给会引入错配 |
| `cleanup_chains` | `false` | 设 true 会删掉 `foldseek_input_chains`，之后就**无法**复算 0.7/0.8/0.95 聚类 |
| `compress_outputs` | `false` | 压缩后无法复查结构 |
| `gen_njobs` / `job_id` | 4 / 0–3 | 这不是性能参数，是**目录隔离**参数：同 `out_dir` 不同 `job_id` 才不会互相覆盖 |

**结果**：500/500 完成、0 缺失；4 片墙钟 1745–1758 s，合计 1.945 GPU·h（预算 16.0 的 12.2%）；`per_design_wide.csv` 500 × 123。通过率：**antibody 12/500 = 2.4%，ppi 12/500**。分批 1/4/0/2/5。

**为什么 b03 是 0？** 若真实通过率 p = 2.4%，100 个全失败的概率约 **8.8%**——这完全在抽样噪声内。5 批的中位 ipae 分别是 21.11 / 20.49 / 20.75 / 21.42 / 21.40，p10 是 10.96 / 11.63 / 13.54 / 8.06 / 14.33，**没有批次效应**。汇报时不要把它解读成“某批质量差”。

## 3.7 阶段 6：精修（partial diffusion）

**目的**：在 12 个通过者基础上，做“局部重设计”，看能不能把界面做得更好（更低 PAE、更低 RMSD、更多氢键/盐桥/π 堆积）。

**父本选择的一个坑**：规则本来是“TM0.5 簇里 `is_representative=1` 且 `antibody.pass=1`”，但唯一那个簇的代表是 `rep000`（未通过），与 12 个通过者**交集为空**。于是走了 `fallback_all_passers`：12 个通过者按 `ipae↑ → rmsd↑ → ptm↓` 取前 12。`reports/parent_selection.json` 里写明了 `selection_tier`。**这个 fallback 必须写进报告**，否则“12 个父本”看起来像是代表性抽样，其实不是。

**关键参数**：

```
num_replicates=12  batch_size=12  seed = 6400 + 10*parent_rank + frac_index
nsteps=60          partial_trajectory_fraction_steps = 0.15 / 0.25 / 0.35
recycle_strategy=high/front_loaded
++generation.dataset.sampling_transforms=null      # 关键：禁用 P3 重采样
prevalidate_inputs=true  compile_lengths=null  num_workers=0  skip_existing=true
save_chain_of_interest=true  ~metrics              # 生成不跑指标，AF3 事后统一补
```

**为什么必须 `sampling_transforms=null`**：`ResampleP3Hotspot` 内部把热点硬编码成“父本的第 1/2/3 号热点”，而精修阶段的父本是**生成结构**、热点编号早已不同。不禁用的话，它会随机挑一个无关原子当热点，把子代往错方向推。

**6 条 OR 判据**（`refine_keep_v1`，满足任一即 keep）：

| 判据 | 阈值 | 说明 |
|---|---|---|
| `ipae` | 子代 < 父本 `min_ipae_coi` | 界面更紧 |
| `rmsd` | 子代 < 父本 `aligned_binder_rmsd` | 更折得回设计 |
| `pass_flip` | 子代 pass=1 且父本 pass=0 | **结构性恒假**（12 个父本全 pass），`compare_summary.json` 里标了 `pass_flip_structurally_impossible=true` |
| `hbond` | 子代 > 父本 | 界面氢键更多 |
| `saltbridge` | 子代 > 父本 | 盐桥更多 |
| `pistack` | 子代 > 父本 | π 堆积更多 |

**结果**：432/432 生成成功（36 个任务，exit 0），评估 432 行 × 112 列。**288 keep / 144 drop = 66.7%**；命中分布：ipae 159、rmsd 148、hbond 145、saltbridge 25、pistack 0、pass_flip 0。成本 0.656（生成）+ 1.691（评估）= 2.347 GPU·h（上限 6.0）。

**三档对比**（这张表是阶段 6 的全部信息量）：

| 档 | keep 率 | 序列与父本相同 | 突变均值 | 中位 Δipae | 中位 ΔRMSD | 子代 antibody.pass 率 |
|---|---|---|---|---|---|---|
| f015（9 步） | **71.5%** | **75.7%** | 0.26 | +0.0450 Å | +0.1855 Å | 66.0% |
| f025（15 步） | 65.3% | 20.1% | 1.33 | +0.0725 Å | +0.1716 Å | 68.8% |
| f035（21 步） | 63.2% | 4.9% | 2.29 | +0.0700 Å | +0.2142 Å | 59.7% |

![精修三档](figures/fig4_refine.png)

**怎么读这张表**：keep 率随回退步数**下降**，但序列改动量**上升**；同时**中位 Δ 是正的**（子代普遍比父本略差）。三者合起来说明：**改进来自少数样本的大幅跃迁，退化来自多数样本的小幅漂移**。最好的子代 `design_P12_ADI-98218_rep017__f035_rep8` 同时命中 4 条（ipae + rmsd + hbond + saltbridge，Δipae −0.005、ΔRMSD −0.276 Å），确实是“更好”的；但 66.7% 的 keep 率如果拿去汇报“精修成功率三分之二”，会严重高估。

---

# 4. 结果与统计

## 4.1 分布：双峰，不是渐变

![ipae 分布](figures/fig2_ipae.png)

`min_ipae_coi` 在 500 个设计上是**双峰**的：≤2 Å 只有 20 个，2–5 Å 只有 10 个，而 15–25 Å 有 409 个（中位 21.04 Å）。**中间几乎没有样本**。这说明模型的行为是“要么把 binder 摆到了界面上，要么完全摆错边”，而不是“逐步变差”。对流程的含义：**这不是一个可以靠“再多跑几轮挑更好的”来优化的分布**，它是一个二值的成功/失败生成过程。

## 4.2 失败与通过，到底差在哪

![指标分布对比](figures/fig3_metrics.png)

| 指标（中位） | 通过（12） | 未通过（488） | 判别力 |
|---|---|---|---|
| binder pLDDT | 92.17（91.67–92.54） | 83.43（78.33–**92.62**） | 有，但**有反例**（4 个失败者 >92） |
| overall pLDDT | 89.57 | 81.50 | 同上 |
| pTM | 87–88 | 83–90 | **几乎无**（重叠） |
| 界面接触面积 CMS（Å²） | 426.3（410–441） | 242.6（130–466） | 有，但**有反例**（失败者最大 465.8） |
| 界面氢键（原子对） | 11（9–14） | 5（0–20） | 有 |
| 热点满足率 | 0.667 | 0.667 | **完全没有** |
| motif RMSD | 0.22 Å | 0.22 Å | 没有（框架都保持） |
| 键长异常比例 | 0 | 0 | 没有 |

**一句话**：能区分“通过/不通过”的只有**重折叠之后的界面几何**（ipae、RMSD、CMS、氢键），而**生成阶段的置信度类指标基本不能**。这就是“判别瓶颈”。

## 4.3 多样性：500 → 1

| 维度 | 数字 | 说明 |
|---|---|---|
| 唯一序列 | 474 / 500（94.8%） | 序列层面看很多样 |
| 重复序列组 | 20 组，最大一组 6 条完全相同 | 定长 CDR + 固定框架下探索空间本就窄 |
| FoldSeek TM=0.5/0.7/0.8 | **各 1 簇** | 500 个设计是同一个结构家族 |
| FoldSeek TM=0.95 | 2 簇（428 / 72） | 只有极细的构象差异 |
| 全对全 alntmscore | 124,750 对，中位 0.975，<0.5 的对数 = 0 | 不是聚类失败，是真的都一样 |
| 500 个 chain CIF sha256 | 全唯一 | 文件不同、结构相同 |

**解释**：VHH 框架被“条件坐标 + sentinel”钉死，可变的只有三个 CDR 环；三个 CDR 环加起来不到 30 个残基，能摆出的结合模式本就有限。模型在 500 次采样里反复收敛到同一个“爪形”界面（4.4），是因为**在这个表位上，能同时满足三个热点的几何解几乎是唯一的**。

## 4.4 表位与 paratope：所有通过者用的是同一套接触

这是本次梳理里我自己做的接触分析（4 Å 重原子判据，脚本在 `_report_work/`），也是最能说明“模型学到了什么”的一张图：

![表位与 paratope](figures/fig5_epitope.png)

**靶点侧**（CD3ε，模型编号；原始编号 = 模型编号 + 22）：

- 12 个通过者，每个形成 **34–36 个重原子接触**，覆盖 **18 个残基**；
- 其中 **14 个残基是 12/12 全部命中**：E9、E30–E34、E57、E78–E82、E85、E87；
- **P1（E56→34）与 P2（E79→57）100% 被接触**；
- **P3（E105→83）在 12 个通过者里一次都没被直接接触**——热点满足率稳定在 0.667（2/3），它只是把界面“拉”到了 78–82 这一段，却没有真正形成接触；
- **CD3δ（D 链）几乎不碰**：5 个通过者完全不碰 D 链，其余 7 个只有 1–3 个接触、且集中在 D60–62 → **CD3ε 特异，不跨到 δ 链**。

**结合侧**（VHH）：

- 每个通过者的接触位点**完全一致**，共 18–19 个：CDR1 的 V33；**FR2 hallmark 区的 Y37/Q44/R45/F47**；CDR2 的 A50/D56/D58/Y59/D61；CDR3 的 98–104 与 V106/W108；
- 不同设计之间只在这些位点上换氨基酸（如 56 位 D/S、102 位 G/P/S/N、103 位 A/S/V/N），**拓扑不变**；
- **CDR1 只在 33 位参与，CDR2 只贡献 4–5 个位点，界面主要由 CDR3 + FR2 承担**。

**失败者对照**（随机 30 个）：平均只有 **20.4 个**接触、却散布在 **32 个** E 链残基上（更多、更浅）；hallmark 位点只有 5–19/30 命中（通过者是 12/12）；**CDR3 末端 V106/W108 几乎不接触**（2/30）。

> **机制解释（推断，但有强证据）**：VHH 的 FR2 hallmark（37/44/45/47）在常规 VH/VL 里是埋藏在 VH–VL 界面的疏水补丁，而单域抗体没有轻链，这块补丁**裸露在外、天然适合贴抗原**。本项目 12 个通过者全部用上了它，说明模型学到的不是“某个 CDR 序列模体”，而是**“用 VHH 的框架补丁 + CDR3 端部把表位夹住”这个拓扑**。这解释了为什么 CDR 序列怎么换都能过（拓扑相同）、也解释了为什么失败者是“接触少而散”（没有形成这个夹持）。

## 4.5 精修的序列层证据：改进是“少数跃迁 + 多数漂移”

`reports/parent_offspring_sequence_audit.md` 给出的数字，配上我做的交叉统计，构成了一条很硬的证据链：

- 432 个子代，**0 indel**（长度全 118），突变只发生在 CDR：CDR1 304 次、CDR3 203 次、CDR2 53 次、**框架 0 次**；
- 突变高度集中在 3 个位点：27 位（171 次）、103 位（76 次）、31 位（60 次）；
- 按档位，与父本完全相同的比例 75.7% / 20.1% / 4.9%；
- **145 个“零突变”子代里，108 个（74.5%）仍被判 keep**；287 个“有突变”子代里 keep 180 个（62.7%）——**零突变的 keep 率反而更高**；
- 子代间有 255/432 个唯一序列，出现 37 个重复组，最大一组 23 条（`p194`/`p365` 原样继承）；跨父本重复 10 组，其中 3 例是**真正的序列收敛**（不同父本改出了同一个序列，例如 `rep151__f035_rep2` 与父本 `p017` 完全相同：S103V+S105D）。

**结论**：阶段 6 的 keep 判定里，**“序列真的变好了”只占少数**；大量 keep 来自“同一序列、重折叠坐标抖动”。若要做严肃的精修，判据必须加“同一设计至少评估 3 次、取中位”这一条，否则 66.7% 这个数字没有意义。

---

# 5. 八条判断（每条：证据 → 机制 → 对决策的含义）

**J1｜生成不是瓶颈，判别是瓶颈。**
证据：热点满足率两组相同（0.667）；pLDDT/pTM 两组大幅重叠；失败者里也有 CMS 465.8 Ų 的“大界面”。机制：热点是局部几何约束，可被无数种（错误的）摆法满足；真正决定成败的是界面能否被独立模型重折叠复现。含义：**继续加 seed 扩产的边际收益很低**；钱应该花在“更强的判别器”（多次 AF3 / 更好的共折叠模型 / 实验）上。

**J2｜多样性坍缩是最大的隐性成本。**
证据：500 设计 → 1 个 TM0.5 簇、1 个表位、1 套 paratope；474 个唯一序列但同一骨架。机制：框架被钉死 + 只有 3 个 CDR 可动 + 该表位几何解近乎唯一。含义：**要新结合模式，必须改条件**（换支架、换表位、换热点组合、加构象多样性约束），而不是加采样数。

**J3｜“深而集中”优于“大而散”。**
证据：通过者 34.7 个原子对 / 18 个残基（14 个 100% 共享）；失败者 20.4 个原子对 / **32 个**残基。含义：可以在**不跑 AF3** 的情况下，用“核心表位覆盖率 + 接触集中度”做生成侧预筛，能砍掉一部分明显“散”的设计，省评估算力。

**J4｜paratope 由 FR2 hallmark 决定，CDR3 中段是唯一有意义的多样性来源。**
证据：12/12 通过者用到 37/44/45/47 + V33 + CDR2 的 50/56/58/59/61 + CDR3 的 98–104/106/108；CDR1 仅 33 位参与。含义：**别去改 hallmark 和 CDR3 端部**（改了就不成界面）；多样性应集中在 **CDR3 的 96–105 与 CDR1 的 30–35**，这也正好是阶段 6 突变最集中的 27/31/103 位。

**J5｜阈值落在密集区，任何“卡线”结论都不可复现。**
证据：12→20 个通过只差 0.5 Å；同一 seed 两次生成 RMSD 1.4551 vs 2.2138，通过/不通过翻转。含义：判据必须**连续化**（用分数排序、不用通过数），并对同一设计**重复评估取中位**。

**J6｜精修收益被噪声支配。**
证据：145 个零突变子代中 74.5% 被判“提升”；中位 Δ 为正（普遍略差）；f015 档 75.7% 序列不变。含义：partial diffusion 在当前噪声水平下**不适合做“优化器”**；要么上“定向突变 + 严格重复评估”，要么直接用模型自带的 inverse folding（`inverse_folding_method=resampled_forward_marginal`）做序列空间搜索。

**J7｜第三个热点是“装饰”。**
证据：P3（E105/83）在 12 个通过者中零直接接触，热点满足率卡在 2/3；P3 抽样在 500 个设计里散布到 22 种原子，却没有一个真正被“抓住”。含义：热点应当**联合设计**（选几何上可同时满足的组合），而不是随机采第三个点；精修阶段禁用 `ResampleP3Hotspot` 是正确的，扩产阶段其实也该考虑。

**J8｜成本极低，但价值密度也低。**
证据：全流程 ≈7 GPU·h 得到 12 个“可重折叠”设计、288 个“相对改进”子代，**0 个实验验证**。含义：下一阶段的瓶颈**不是算力而是实验**；3–5 个候选做 SPR/BLI + 结合细胞实验，比再跑 5000 个设计有价值得多。

---

# 6. 风险与未解问题（含我核对出的口径冲突）

| # | 问题 | 证据 | 影响 | 建议 |
|---|---|---|---|---|
| R1 | 生成不可复现 | 同 seed 两次 sha256 不同、RMSD 1.4551→2.2138 | 卡线结论不可信 | 重复评估取中位；报告里禁用"通过数"作唯一 KPI |
| R2 | 判据阈值敏感 | 2.0 Å 落在 1.95–2.10 的密集区 | 12 vs 20 只差 0.5 Å | 改连续分数 + 分档（优/良/灰） |
| R3 | 单家族/单表位 | TM0.5 只 1 簇；只用 P12×ADI-98218 | 交付物多样性不足 | 换支架/表位做第二、第三家族 |
| R4 | pLDDT/pTM 反例 | rep436：ipae 1.435、pTM 90、RMSD 45.2 | 单指标筛选会放错 | 双指标 + 人工看界面 |
| R5 | **文档与实盘口径漂移** | README 写"14 设计/seed 42"，实盘 70 任务/5 seed；账本 500 个 scale 设计**无 AF3 指标**（只有 hotspot 指标） | 汇报数字容易被质疑 | 以账本为准，实盘差异单列（本文第 3.4、3.5 已写） |
| R6 | 判据只测"可重折叠" | 无亲和力、无特异性、无免疫原性、无可开发性 | "通过"≠"能用" | 实验闭环；补 developability（需 PYROSETTA 容器）与聚集预测 |
| R7 | P3 热点系统性落空 | 12 个通过者零接触 P3 | 采样算力部分浪费 | 热点联合优化 |
| R8 | 成本口径不一致 | pilot 0.598 / scale 4.118 / refine 2.347，另有 70 任务复跑未计 | 预算对不上 | 统一按 run 表 `gpu_hours` 汇总 |

**特别说明 R5**：`0_campaign_ledger/README.md` 与 `reports/cross_stage_screening_trace.md` 都写“阶段 3 是 14 个设计、seed=42”，但磁盘上 `3_small_generate_eval/` 有 70 个任务（5 个 seed）。两者都对——账本记的是 2026-11-29 的首次 pilot（14 个），70 个是 2026-12-02 的复跑（未入账）。**汇报时要把这两件事分开说**，否则“pilot 通过率 1/14”与“复跑 0/70”会互相打脸。

---

# 7. 下一步建议（按优先级）

## 7.1 P0：把“数字可信”这件事先做完（1–2 天）

1. **冻结唯一性/聚类定义**（这是账本里挂着的开放事项，Refine 前必须做）。
2. **把 500 个 scale 设计的 AF3 指标补进账本**（现在只有 hotspot 指标），否则“514 个设计”的池子里有 500 个是“无评估”状态。
3. **对 12 个通过者各重评 3 次**，估计 RMSD/ipae 的噪声底——这是判断“精修是否真的有效”的前提。
4. 用 rep436 这类“三指标互相矛盾”的样本做 QC 清单，人工看界面。

## 7.2 P1：把“多样性”做出来（1–2 周）

1. **换支架**：ADI-98218 一条线已证明可行，但 7 个框架里另外 6 个只跑了 2 个设计（`hold_underpowered`）。给 60E11、caplacizumab 等各跑 50–100 个（预算 ~1 GPU·h/框架），才有资格说“哪个框架更好”。
2. **换表位**：P123 组只有 12 个设计、0 通过，需要补量；另可试 CD3δ 侧或 δ/ε 界面。
3. **热点联合设计**：不要随机采第三个热点；用“三个热点两两距离 8–15 Å、且都在同一可及面”的几何约束先筛组合，再生成。

## 7.3 P2：把“优化”从 diffusion 换到序列空间（2–4 周）

1. 用模型自带的 inverse folding（`inverse_folding: true` + `resampled_forward_marginal`）对 12 个父本做**序列重设计**，每个父本采 100–200 条，AF3 重打分——这比 partial diffusion 的搜索效率高得多，且不动骨架。
2. 或者做**定点饱和突变**：只动 J4 认定的可动位点（CDR3 96–105、CDR1 30–35），每位点 19 种，约 300 个变体/父本，AF3 打分。
3. 判据改成**连续分 + 分档**：`score = w1·(−ipae) + w2·(−rmsd) + w3·hbond`，输出 Top-20 而不是“通过/不通过”。

## 7.4 P3：实验闭环（决定项目成败）

挑 3–5 个候选（建议覆盖 2 个不同 paratope 微类：rep151 类与 rep017 类），做表达 + SPR/BLI 测 KD + CD3ε 阳性细胞结合 + 与 CD3δ 的阴性对照。**没有这一步，前面所有数字都只是“可重折叠”。**

## 7.5 我不建议做的事（以及为什么）

- **不要再盲目扩产 5000 个**：通过率 2.4%、单家族、单表位，加量只会得到更多同一家族的设计；成本虽低，但**分析成本与误判成本**会线性上升。
- **不要把“288 keep”当成果汇报**：其中 74.5% 的零突变子代判 keep 是噪声（J6）。
- **不要在精修阶段开 `ResampleP3Hotspot`**：热点编号与父本不符，会往错方向推（阶段 6 已正确禁用）。
- **不要用 `unconditional_refolding` 或 developability 指标“顺手加一个”**：前者会让 `refolded_*` 整列静默消失，后者会因缺 Rosetta 容器抛错并连带丢掉整个设计的指标（3.6 已列）。

---

# 附录 A：参数速查表

| 参数 | 值 | 出处 | 作用 |
|:------------------|:--------------|:------------|:------------------|
| `nsteps` | 60 | resolved config | 总去噪步数 |
| `n_recycle_schedule` | `[[10,9],[10,8],[10,5],[20,3],[10,2]]` | config | 5 轮 recycle 分配（和为 60） |
| `condition_on_recycle_remaining` | true | config | 告知模型剩余轮次 |
| `sampling_mode` | `vf_tsr` | config | 向量场 + 时间重标定采样 |
| `tsr_k` / `tsr_sigma`（bb_ca） | 16.0 / 3.0 | config | 主链重噪强度 |
| `tsr_k` / `tsr_sigma`（local） | 4.0 / 12.0 | config | 侧链重噪强度 |
| `t_lim_ode` / `_below` | 0.95 / 0.02 | config | 积分区间 |
| noise `schedule` | `log, p=2.0, tail_steps=10, ×2` | config | 步长分布与末端加密 |
| `batch_size` | 1 / 25 / 12 | 三阶段 | 每批样本数 |
| `num_replicates` | 1 / 100 / 12 | 三阶段 | 复制数 |
| `seed` | 42 / 42,46,50,54,58 / 6400+10r+i | 三阶段 | 随机种子 |
| `partial_trajectory_fraction_steps` | null / 0.15,0.25,0.35 | pilot / refine | 回退比例 |
| `dataset.sampling_transforms` | ResampleP3Hotspot(1.0, 5.0) / **null** | 三个阶段 | 第三热点采样（精修禁用） |
| `max_hotspot_distance` | 4.5 Å | metrics 配置 | 热点满足判距 |
| `clash threshold` | 1.5 Å | design_metrics | 碰撞判据 |
| 判据 antibody | ipae ≤2.0 且 rmsd ≤2.0 | criteria_v1 | 主判据 |
| 判据 ppi | ptm ≥80 且 ipae ≤1.5 且 rmsd ≤2.5 | criteria_v1 | 副判据 |
| FoldSeek TM | 0.5 / 0.7 / 0.8 / 0.95 | eval_plan | 主/复算/探索聚类 |
| `cleanup_chains` | false | 聚合命令 | 保留聚类输入 |
| `foldseek_threads` / `sequence_probability_workers` | 32 / 32 | 聚合命令 | 并行度 |
| GPU 预算 | 评估 16.0 / 精修 6.0 | eval_plan / refine_plan | 超限即停 |

# 附录 B：产物索引（汇报时可现场打开）

| 文件 | 内容 |
|---|---|
| `0_campaign_ledger/campaign.sqlite` | 19 张表，全部设计/评估/指标的唯一真值 |
| `5_evaluation_aggregation/reports/P12/ADI-98218/per_design_wide.csv` | 500 × 123 全指标宽表（本复盘统计的原始数据） |
| `.../reports/P12/ADI-98218/evaluation_report.md` | 阶段 5 官方统计（通过率、家族表、失败 Top5） |
| `.../reports/frameworks/framework_comparison.csv` | 7 框架横向对比（514 池子） |
| `6_refine_eval/reports/summary.md` | 阶段 6 三档汇总 + Top5 子代 |
| `reports/parent_offspring_sequence_audit.md` | 432 子代序列审计（突变位点/重复/收敛） |
| `reports/parent_offspring_screening_dossier.md` | 家系卷宗（139 KB，逐设计明细） |
| `reports/cross_stage_screening_trace.md` | 跨阶段漏斗追溯 |
| `reports/figures/fig1–5.png` | 本复盘自制图 |

# 附录 C：术语表

| 术语 | 含义 |
|---|---|
| VHH | 骆驼科重链抗体的单可变域（纳米抗体），无轻链 |
| CDR1/2/3 | 互补决定区；本项目用 IMGT 27–38 / 56–65 / 105–117 |
| hotspot | 用户指定的、希望被结合体接触的靶点原子 |
| partial diffusion | 从父本结构加噪到中间时刻再往回跑，实现局部重设计 |
| ipae（`min_ipae_coi`） | 界面残基对的最低预测对齐误差，越小说明 AF3 越确信"这里接触" |
| pTM | 全局拓扑置信度（0–1，本项目 pTM×100 记） |
| RMSD（`refolded_target_aligned_binder_rmsd`） | 靶点对齐后，重折叠 binder 与设计坐标的偏差 |
| CMS | 接触分子表面积，衡量界面埋藏大小 |
| FoldSeek alntmscore | 结构比对的 TM-score |
| keep（`refine_keep_v1`） | 阶段 6 的 6 条 OR 判据，满足任一即保留 |

# 附录 D：复现命令（关键几条）

```bash
# 输入构建（幂等，已存在会 FileExistsError 提醒）
python 2_annotated-cif/prepare_inputs.py

# 阶段3 pilot（单任务，账本口径）
rfd4-generate inputs=<cif> num_replicates=1 out_dir=<dir> batch_size=1 seed=42 \
  recycle_strategy=high/front_loaded \
  ++generation.dataset.sampling_transforms='[{_target_:cd3_hotspot_sampling.ResampleP3Hotspot,min_atom_sasa:1.0,min_distance:5.0}]' \
  prevalidate_inputs=true compile_lengths=null num_workers=0 skip_existing=true \
  compress_outputs=false metrics=all_metrics metrics/refolding_oracles=af3 \
  ~metrics/pre_oracle_filters delete_failing_pre_oracle=false

# 阶段4 扩产（单批，4 分片由 run_scale_batches.sh 生成 plan.tsv）
bash 4_expend_generate/run_scale_batches.sh <batch>

# 阶段5 评估（四步，run_evaluate.sh 内部就是这些）
python 5_evaluation_aggregation/scripts/build_inputs.py <batch_dir> <farm_dir>
CUDA_VISIBLE_DEVICES=0 rfd4-evaluate <farm_dir> <out_dir> job_id=0 gen_njobs=4 \
  metrics=all_metrics metrics/refolding_oracles=af3 metrics_tags='[...9 项...]' ~metrics/pre_oracle_filters
python -m rfproteina.inference_utils.aggregate_metrics <metrics_dir> \
  --cleanup_chains=False --foldseek_threads=32 --sequence_probability_workers=32
python -m rfproteina.inference_utils.aggregate_metrics <metrics_dir> \
  --cluster_with_foldseek --cleanup=False --cleanup_chains=False

# 阶段6 精修（单父本单档）
rfd4-generate inputs=<parent_cif> num_replicates=12 out_dir=<child_dir> batch_size=12 \
  seed=$((6400+10*rank+i)) nsteps=60 \
  ++generation.args.partial_trajectory_fraction_steps=0.15 \
  recycle_strategy=high/front_loaded ++generation.dataset.sampling_transforms=null \
  prevalidate_inputs=true compile_lengths=null num_workers=0 skip_existing=true \
  save_chain_of_interest=true ~metrics
```

# 附录 E：本次梳理新增的分析脚本（`_report_work/`）

| 脚本 | 作用 |
|---|---|
| `analyze_wide.py` | 500 设计分布统计、序列唯一性、P3 抽样统计 |
| `analyze2.py` | 通过/失败单指标对比、阈值敏感性、矛盾样本提取 |
| `pilot_count.py` | 复核 70 个 pilot 任务的通过情况 |
| `iface.py` / `epitope.py` / `epitope_fail.py` | 极简 mmCIF 解析 + 4 Å 接触统计 |
| `hcontacts.py` / `paratope.py` / `dump_counts.py` | paratope 位点频率（通过 vs 失败） |
| `make_figs.py` / `make_fig5.py` | 5 张图 |

> 这些脚本只读项目数据、不改任何流程文件；产物在 `_report_work/`，不污染账本目录。
