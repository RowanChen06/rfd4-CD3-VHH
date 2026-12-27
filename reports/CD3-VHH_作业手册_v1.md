# CD3-VHH × RFD4-Proteina 作业手册

用 RFD4-Proteina 在 CD3ε 固定表位上生成 VHH 单域抗体，用 AlphaFold3 双 oracle 判"能不能折回设计构象"，再对通过者做 partial diffusion 精修。

**范围**： `D:\OO\H200\CD3-VHH` 内的工作。

**读法**：第 1 页总览；第 2–7 页每页一个步骤，固定五段——思路 / 输入输出 / 命令 / 参数 / 用时与判据；第 8 页总账。

## 全流程总览

| 阶段 | 做什么 | 输入 → 输出 | 用时 | GPU·h | 判据 |
|:-------------|:---------------------|:-----------------------------------|:-----------|:--------|:--------------------|
| 0 账本 | 建证据链、冻判据 | 官方 schema → `campaign.sqlite` | 分钟级 | — | 缺失不算通过 |
| 1 环境 | 钉死运行时 | — → `env.sh`（167 行） | 分钟级 | — | 版本全固定 |
| 2 输入 | 搬运 + 挖空 CDR | 7 框架 + CD3 → 14 份 CIF | 3 分 03 秒 | 0 | 0 error |
| 3 pilot | 小样本探路 | 14 份 CIF → 14 个设计 | 13 分 18 秒 | 0.598 | 14→1（7.1%） |
| 4 扩产 | 单组合加量 | 同一 CIF → 500 个设计 | 40 分 07 秒 | 2.173 | 500/500 |
| 5 评估 | 同一尺子量 500 | 500 CIF → 宽表 + 聚类 | 29 分 05 秒 | 1.945 | 500→12（2.4%） |
| 6 精修 | 父本附近再设计 | 12 父本 → 432 子代 | 36 分 42 秒 | 2.347 | 432→288（66.7%） |

**三个数字**：通过率 **2.4%**（12/500）；结构家族 **1 个**（TM 0.5 单簇）；全流程 **7.06 GPU·小时**。

**三条结论**：

1. **瓶颈不在生成，在判别**。通过者与失败者的热点满足率中位数都是 0.667，但 AF3 重折叠砍掉 97.6%。
2. **多样性坍缩是隐性成本**。500 个设计 → 1 家族、1 表位、1 套 paratope；序列 474 种而骨架 1 种。
3. **数字可信度需单独验证**。阈值落在密集区、同 seed 不可复现——"通过数"只能当趋势。

\newpage

# 阶段 0+1｜账本与环境：先把"锚"钉死

**思路**：产出是几百个指标，临时统计会让"通过率"失去可比性。所以先建只追加的账本、把判据冻结成不可改的版本，再把运行环境锁进一个脚本——任何数字都能追到"哪次运行、哪个文件、哪条判据"。

| 项 | 内容 |
|:------|:----------------------------------------------------------------------------------|
| 输入 | 官方技能 `rfd4-proteina-campaign` 的 schema 与示例；annotated CIF；`campaign_cd3vhh_vhh_v1` |
| 输出 | `0_campaign_ledger/campaign.sqlite`（19 表）、`config/criteria_antibody_v1.json`、`criteria_ppi_v1.json` |
| 环境 | `1_environment/env.sh`（167 行），被所有脚本 `source` |

**命令**：无独立命令。建库/写判据一次性完成；`eval_plan.json`、`refine_plan.json` 从这里继承口径。

| 参数 | 值 | 作用 |
|:------------------|:-----------------------------------------|:---------------------------------------------|
| `missing_policy` | `fail` | 空值不允许当成"通过"或 0 |
| 主判据 | `min_ipae_coi≤2.0` 且 `aligned_binder_rmsd≤2.0` | 抗体式结合 |
| 副判据 | `ptm_coi≥80` 且 `ipae≤1.5` 且 `backbone_rmsd≤2.5` | 界面式结合 |
| `CUDA_VISIBLE_DEVICES` | 强制 `0,1,2,3` + `PCI_BUS_ID` | 保证物理卡=逻辑卡，否则 4 分片撞卡 |
| `CCD_MIRROR_PATH` | 置空 | 走 Biotite 内置 CCD |
| `AF3_IMAGE` / `FOLDSEEK_EXEC` | `of3...cuda13.sif` / `10-941cd33` | AF3 运行时与聚类版本固定 |

**用时与判据**：两步均分钟级、无日志（唯一没有计时的环节）。判据没有任何"分数"，就是两条阈值的布尔组合；写入后不可改，改阈值必须新建版本。

\newpage

# 阶段 2｜输入构建：把实验结构改成"待生成"模板

**思路**：RFD4 要一份"半成品"——靶点与框架保持真实构象，三个 CDR 挖空成可生长占位（sentinel），再用注解说明哪些原子绝对冻结、哪些给内部坐标、哪些是热点。这一步决定后面能否设计出东西。

| 项 | 内容 |
|:------|:----------------------------------------------------------------------------------|
| 输入 | `VHH/<7 框架>/*.cif`；`2_annotated-cif/CD3_ecto_D22-105_E23-126.cif`（仅 D/E 链）；`design_spec.json`（热点） |
| 输出 | `inputs/<P12\|P123>/<框架>/CD3__<框架>__<表位>.cif`（14 份）+ `.json` sidecar + `validation_report.json` |
| 中间 | `.converted/`、`prepare_summary.json`（记录走了哪条支路） |

**命令**

```bash
python 2_annotated-cif/prepare_inputs.py --p12 all --p123 all
# 重建才加 --overwrite；否则已存在抛 FileExistsError（幂等保护）
```

| 参数 | 值 | 作用 |
|:------------------|:------------------------------------|:--------------------------------------------------|
| CDR 定位 | `anarcii` 优先，失败回退锚点 C23/W41/C104/WG | 3 个样例框架实际全走锚点（`cdr_numbering_method=anchor`） |
| 叠合 | D↔A1 22–105、E↔A2 23–126，主干原子 | 把 VHH 摆到 CD3 结合面 |
| 叠合阈值 | `RMSD ≤ 5.0 Å` | 超阈值回退保留原坐标 |
| 主干定义 | `N/CA/C/O` | 只有主干给内部坐标约束 |
| CDR 占位 | `insert_expandable_segment(seg_min=seg_max=原长)` | 三个 sentinel `8-8/10-10/12-12`，坐标 nan |
| 条件注解 | `C_CRD=generate`、`C_IDX` 全 True | CDR 位姿自由，全部残基有内部坐标条件 |
| 热点 | P1 `E50–58`、P2 `E76–84`、P3 `E100–105` | P12 只标 P1+P2，P123 加 P3 |

**用时与判据**：12 份 **3 分 03 秒**（17 秒/份，串行）；另 2 份在 18:39 补跑，跨度 13 分 50 秒，**返工率 2/14**。判据是 `check_annotated_cif.sh` 的 **0 error / 3 warning**（warning 文本未落盘）+ 自查：编号连续、恰好 3 个 sentinel、框架叠合 RMSD 0.84–0.94 Å。这是格式检查，不是质量评分。

\newpage

# 阶段 3｜pilot：14 个设计探路

**思路**：用最小样本回答两件事——这个"表位 × 框架"有没有设计出东西的可能；整条链路（生成 → AF3 → 账本 → 判据）能否跑通。所以每任务 1 个复制品、seed 固定 42、完整 60 步、评估 oracle 一并打开。

| 项 | 内容 |
|:------|:----------------------------------------------------------------------------------|
| 输入 | 阶段 2 的 14 份 annotated CIF，直接 `inputs=<cif>` |
| 输出 | `3_small_generate_eval/<表位>/<框架>/seed_42/inference_samples/<id>/` 下 5 文件：`*_generated.cif`、`*_af3_ppi_refolded.cif`、`*_af3_ppi_confidences.json`、`*_apo_af3_apo_refolded.cif`、`*_apo_af3_apo_confidences.json`；另 `inference_metrics/*.csv`、`hotspot_sampling.jsonl`、`run_info.txt` |
| 入账 | 14 个 `designs`、28 次 `oracle_evaluations`（每设计 ppi + apo） |

**命令**

```bash
rfd4-generate inputs=.../CD3__ADI-98218__P12.cif \
  num_replicates=1 batch_size=1 seed=42 \
  recycle_strategy=high/front_loaded \
  metrics=all_metrics metrics/refolding_oracles=af3 \
  metrics_tags=[design,hotspot_conditioning,3d_coordinate_conditioning,\
internal_coordinate_conditioning,interchain_interactions,cms,antibody,\
ppi_refolding,apo_refolding] \
  ++generation.dataset.sampling_transforms=[\
{_target_:cd3_hotspot_sampling.ResampleP3Hotspot,min_atom_sasa:1.0,min_distance:5.0}] \
  ~metrics/pre_oracle_filters
# 完整命令行与 9 个 metrics_tags 见各任务 run_info.txt
```

| 参数 | 值 | 作用 |
|:----------------------|:----------------------------------------|:-----------------------------|
| `nsteps` | `60` | 总去噪步数 |
| `n_recycle_schedule` | `[[10,9],[10,8],[10,5],[20,3],[10,2]]` | 5 轮 recycle，和为 60 |
| `sampling_mode` | `vf_tsr`；`tsr_k` 主干 16.0 / 侧链 4.0 | 向量场 + 时间重标定 |
| `batch_size` / `num_replicates` | `1` / `1` | 小样本，吞吐低 |
| `metrics/refolding_oracles` | `af3` | 不覆盖会静默用 of3 |
| `ResampleP3Hotspot` | `min_atom_sasa 1.0`、`min_distance 5.0` | 第三热点运行时重采样 |

**用时与判据**：**13 分 18 秒 / 0.598 GPU·h**，单任务 134–185 秒（**154 秒/设计**，batch=1，启动与编译都算进单个设计）。判据 `cd3vhh-antibody-v1`（ipae≤2.0 且 RMSD≤2.0）与 `cd3vhh-ppi-v1`（pTM≥80 且 ipae≤1.5 且 RMSD≤2.5）同时算：**各 1/14**。唯一通过者 `rep01`：ipae 1.35 Å、RMSD 1.455 Å、pTM 88、pLDDT 92.3——只有 P12×ADI-98218 入围，这就是阶段 4 只扩这一个组合的原因。

\newpage

# 阶段 4｜扩产：单组合加量，生成与评估解耦

**思路**：入围组合只有一个，扩产不是"多试组合"，而是把这一个组合的采样从 1 加到 500。同时拆开生成与评估：生成阶段 `~metrics` 只产结构，评估留给阶段 5 用同一把尺子统一做——4 张卡不会在生成时抢 AF3。

| 项 | 内容 |
|:------|:----------------------------------------------------------------------------------|
| 输入 | 仍是阶段 2 那份 `CD3__ADI-98218__P12.cif`（**不复制 rep01**，是重新采样） |
| 输出 | `4_expend_generate/scale/P12/ADI-98218/batch01_seed42 … batch05_seed58/inference_samples/` 共 500 个 canonical CIF（rep000–499） |
| 每批 | `plan.tsv`（4 条分片命令）、`design_index.tsv`、`sample_manifest.tsv`、`verify_report.tsv`、`hotspot_sampling.jsonl` |

**命令**

```bash
bash 4_expend_generate/run_scale_batches.sh batch01_seed42
# 脚本内四步：--check 生成 plan.tsv → prepare（布局/账本核对）
#   → 生成（4 卡分片 + canonicalize + verify）→ ingest（布局不符则 LEDGER_ACTIVE=0 跳过）
```

| 参数 | 值 | 作用 |
|:----------------------|:----------------------------------|:---------------------------------------------|
| 规模 | 5 批 × 100 设计 | 单批约 0.43 GPU·h，失败可局部重跑 |
| `batch_size` | `25` | 一次出 25 个设计，摊薄编译/加载 |
| `gen_njobs` | `4`（每片 25 个） | 4 卡并行 |
| `seed` | `42/46/50/54/58`（每批 4 个） | 分片各用一个 seed，避免同随机流 |
| `metrics_mode` | `none`（命令行 `~metrics`） | 生成阶段不调 AF3 |
| 分片合并 | `canonicalize`：`*_jobN_generated.cif` → rep000..499 | 否则 example_id 带 job 号，农场/聚类全乱 |

**用时与判据**：**40 分 07 秒 / 2.173 GPU·h**（单批 387–399 秒，批间约 3.5 分钟做 canonicalize/verify/ingest），**15.6 秒/设计**——batch=25 比 pilot 快 10 倍。判据是完整性：`verify_report.tsv` 必须出现 `100 100 0 0 0 0 100 100 0 OK`；整批 500/500、0 缺失、0 重复、500 个 CIF 的 sha256 全唯一。

\newpage

# 阶段 5｜双 oracle 评估：把"能不能折回来"量出来

**思路**：500 个必须用与 pilot **逐字相同**的配置量，否则前后通过率不可比。四步：① 分片产物做成扁平软链农场（同叶子目录名，FoldSeek 才会全局聚一次类）；② 4 分片跑 AF3 on-target 与 apo 两种重折叠；③ 合并宽表算判据；④ FoldSeek 聚类看家族。

| 项 | 内容 |
|:------|:----------------------------------------------------------------------------------|
| 输入 | 阶段 4 的 500 个 CIF；`5_evaluation_aggregation/config/eval_plan.json`（冻结 v2） |
| 中间 | `eval_inputs/` 软链农场 + `MANIFEST.tsv`（含 sha256，逐条校验源文件） |
| 输出 | `reports/per_design_wide.csv`（500×123）、`per_example_metrics.csv`（500×116）、`clusters_tm50/70/80/95.tsv`、`evaluation_report.md` |

**命令**

```bash
python 5_evaluation_aggregation/scripts/build_inputs.py <batch_dir> <farm_dir>
CUDA_VISIBLE_DEVICES=$i rfd4-evaluate inputs=<farm> job_id=$i gen_njobs=4 \
  metrics/refolding_oracles=af3 ~metrics/pre_oracle_filters msa_dir=null
python -m rfproteina.inference_utils.aggregate_metrics <dir> --cleanup_chains=False --foldseek_threads=32
python -m rfproteina.inference_utils.aggregate_metrics <dir> --cluster_with_foldseek --cleanup=False
```

| 参数 | 值 | 作用 |
|:------------------|:------------------------------------|:-----------------------------------|
| `oracle` | `af3_ppi` + `af3_apo` | 结合态 + 单体态各折一次 |
| `msa_dir` | `null` | 单序列，不用 MSA |
| `~metrics/pre_oracle_filters` | 关闭 | 前置过滤会删设计，影响分母 |
| 分片错峰 | 4 片各睡 70 秒 | 等 job0 落 JAX 编译缓存 |
| FoldSeek | TM 0.5 主簇；0.7/0.8 复算；0.95 探索 | 0.95 看"家族内是否还有子簇" |
| `cleanup_chains` | `false` | 保留聚类输入便于复核 |

**用时与判据**：冒烟 113 秒；**评估 29 分 05 秒 / 1.945 GPU·h**（单片 1745–1758 秒，4 片并行）；聚合 58 秒；聚类 54 秒；报告复算 11 分 28 秒。结果：主判据 **12/500（2.4%）**，副判据同为 12（成员 3 进 3 出）。`cd3vhh-af3dual-v1`（pAE<4.0 且 pLDDT>90）**0/514**——13 个界面通过者的 overall_pAE 5.45–6.61，被靶链跨链 PAE 主导，故只作分档。家族：TM 0.5/0.7/0.8 均 1 簇，TM 0.95 分 2 簇（428/72），12 个通过者全在主簇。

\newpage

# 阶段 6｜partial diffusion 精修：在父本附近再设计

**思路**：12 个通过者已经"能折回来"，但序列还有空间。partial diffusion 不从头去噪，而是把父本轨迹退回到某个中间时刻（`partial_trajectory_fraction_steps`）再继续——退得越少越保守，三档比例就是看"改多少序列还能保住界面"。

| 项 | 内容 |
|:------|:----------------------------------------------------------------------------------|
| 输入 | 12 个父本的 `*_generated.cif`（阶段 5 产物；**绝不能用 AF3 refold 结构当父本**）；`config/refine_plan.json`（冻结 v1） |
| 输出 | `refine_output/<父本>/<f015\|f025\|f035>/inference_samples/<子代>/`；汇总 `refined_keepers.tsv`（432 行）、`compare_summary.json`、`reports/summary.md` |
| 规模 | 12 父本 × 3 档 × 12 复制品 = 432 子代，同样 432 次双 oracle |

**命令**

```bash
rfd4-generate inputs=<父本 cif> num_replicates=12 batch_size=12 \
  seed=$((6400+10*rank+frac_index)) nsteps=60 \
  ++generation.args.partial_trajectory_fraction_steps=0.25 \
  ++generation.dataset.sampling_transforms=null recycle_strategy=high/front_loaded \
  prevalidate_inputs=true num_workers=0 skip_existing=true save_chain_of_interest=true ~metrics
# 评估与阶段 5 逐字一致（4 分片、错峰 70 秒、aggregate --cleanup_chains=False）
```

| 参数 | 值 | 作用 |
|:----------------------|:-----------------------------|:---------------------------------------|
| `partial_trajectory_fraction_steps` | `0.15/0.25/0.35`（= 9/15/21 步） | 回退比例，越小越保守 |
| `num_replicates` / `batch_size` | `12` / `12` | 每父本每档 12 个复制品 |
| `seed` | `6400 + 10×父本序号 + 档位` | 各档独立随机流 |
| `dataset.sampling_transforms` | `null`（禁 ResampleP3Hotspot） | 热点编号与父本不符，会往错方向推 |
| 生成侧 | 不传 `gen_njobs/job_id` | 否则 example_id 带 `_jobN` 后缀被破坏 |

**用时与判据**：生成 **11 分 27 秒**（0.656 GPU·h、5.5 秒/子代）＋评估 **25 分 15 秒**（1.683 GPU·h、14 秒/结构）＝**36 分 42 秒 / 2.347 GPU·h**。判据 `refine_keep_v1` 六条 OR：ipae 变好、RMSD 变好、pass_flip、氢键↑、盐桥↑、π-堆积↑。结果 **288/432（66.7%）** keep，但中位 Δipae **+0.045/+0.0725/+0.0700**、ΔRMSD **+0.1856/+0.1716/+0.2142**——中位数是退化。**必讲噪声**：145 个子代与父本序列完全相同，其中 **108 个（74.5%）仍被判 keep**，所以 66.7% 不能说成"改进了 66.7%"。

\newpage

# 总账：时间、判据与下一步

**时间账**

| 阶段 | 用时 | GPU·h | 单结构成本 |
|:------------------|:------------|:-----------|:----------------------------------|
| 2 输入构建 | 3 分 03 秒 | 0 | — |
| 3 pilot（14） | 13 分 18 秒 | 0.598 | 154 秒/设计（batch=1，含启动开销） |
| 4 扩产（500） | 40 分 07 秒 | 2.173 | 15.6 秒/设计（batch=25，60 步） |
| 5 评估（500） | 29 分 05 秒 | 1.945 | 14.0 秒/结构（双 oracle） |
| 6 精修（432） | 36 分 42 秒 | 2.347 | 生成 5.5 秒/子代、评估 14.0 秒/结构 |
| **合计** | **约 2 小时** | **7.06** | — |

单结构成本 14–16 GPU·秒；**batch_size 是吞吐主因**（1→25，154 秒→15.6 秒）。

**判据演进（三个判据集，别混读）**

| 阶段 | 判据集 | 条件 | 入口 → 通过 |
|:--------|:-------------------|:------------------------------------------|:---------------------------|
| 3 | `cd3vhh-antibody-v1` | ipae≤2.0 且 aligned_rmsd≤2.0 | 14 → 1（7.1%） |
| 3 | `cd3vhh-ppi-v1` | pTM≥80 且 ipae≤1.5 且 backbone_rmsd≤2.5 | 14 → 1 |
| 5 | 同上（逐字相同） | 同上 | 500 → 12（2.4%） |
| 5 | `cd3vhh-af3dual-v1` | overall_pAE<4.0 且 pLDDT>90 | 514 → 0（只作分档） |
| 6 | `refine_keep_v1` | 六条 OR（相对父本改进） | 432 → 288（含 74.5% 噪声） |

**三条结论**

1. **加量不如改条件**：500 个与 14 个落在同一家族、同一表位、同一 paratope。
2. **阈值决定结论**：ipae 从 2.0 放到 2.5 只差 0.5 Å，通过数就从 12 变 20；同 seed 重跑，唯一通过者的 RMSD 从 1.4551 变 2.2138，翻成不通过。
3. **分子分母要写清**：`288 keep`（相对改进）≠ `280 antibody.pass`（绝对阈值）。

**下一步**　P0：500 个指标补进账本、冻结聚类定义、12 个通过者各重评 3 次；P1：换支架 / 表位（P123、CD3δ）/ 热点组合；P2：优化搬到序列表（inverse folding 或饱和突变）；P3：挑 3–5 个做表达 + SPR/BLI + 细胞结合，含 CD3δ 阴性对照。
