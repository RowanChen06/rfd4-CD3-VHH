# 跨阶段筛选追踪报告（CD3-VHH 项目）

**追踪范围**：阶段 3 初筛 → 阶段 4 扩大生产 → 阶段 5 评估聚合 → 阶段 6 局部优化

**数据截止**：2026-11-30（阶段 6 已完成）

---

## 一、筛选漏斗总览

| 阶段 | 输入数 | 通过数 | 通过率 | 进入下一阶段数 | 判据版本 | 判据配置文件 |
|---|---:|---:|---:|---:|---|---|
| 3 初筛 | 12 个设计（6 个框架 × P12/P123 两种热点模式） | **1** | 1/12 = **8.3%** | **1 个输入**（P12/ADI-98218，用于扩产） | `cd3vhh-antibody-v1`（副判据 `cd3vhh-ppi-v1`） | `0_campaign_ledger/config/criteria_antibody_v1.json`、`criteria_ppi_v1.json` |
| 4+5 扩大生产 | 500 个设计（5 批次 × 100，seed 42/46/50/54/58） | **12** | 12/500 = **2.4%** | **12 个父本** | `cd3vhh-antibody-v1`（与初筛同一份冻结文件） | 同左 + `5_evaluation_aggregation/config/eval_plan.json` |
| 6 局部优化 | 12 个父本 → 432 个子代 | **288**（keep） | 288/432 = **66.7%** | 无下游阶段（项目终点暂为阶段 6） | `refine_keep_v1`（6 条 OR 判据，**非** `cd3vhh-antibody-v1`） | `6_refine_eval/config/refine_plan.json` |

> 口径说明：阶段 3 的“进入下一阶段”是 1 个**输入 CIF 与热点条件**，扩产是据此重新生成 500 个设计，并非对初筛那个 `rep01` 做复制。阶段 5 的参考判据 `cd3vhh-af3dual-v1` 为 0/500，**不是正式主判据**，仅用于框架对比。

---

## 二、阶段 3 初筛（`3_small_generate_eval`）

### 2.1 通过者（1 个）

| 设计 ID | 臂/输入 | min_ipae_coi | aligned binder RMSD (Å) | ptm_coi | plddt_coi | overall pLDDT | hotspot P3 | 副判据 ppi |
|---|---|---:|---:|---:|---:|---:|---|---|
| `design_P12_ADI-98218_rep01` | P12/ADI-98218 | **1.35** | **1.4551** | **88.0** | 92.27 | 89.96 | E:105:PRO:CD | 通过（1.4716 ≤ 2.5，88 ≥ 80，1.35 ≤ 1.5） |

- 判据：`oracle_ppi.min_ipae_coi ≤ 2.0` **且** `refolded_target_aligned_binder_rmsd.rmsd ≤ 2.0`。
- 账本记录：`0_campaign_ledger/reports/passers_primary.csv`、`passers_secondary.csv`。
- 筛选脚本：`3_small_generate_eval/select_pass_candidates.py`；候选清单：`3_small_generate_eval/pass_candidates.json`（仅 1 条输入）。

### 2.2 未通过者概况（11 个）

其余 11 个设计的 `min_ipae_coi` 为 **13.2–25.6 Å**、`refolded_target_aligned_binder_rmsd` 为 **38.3–66.1 Å**，全部远超阈值；其中 `P123/ADI-98218` 的 min_ipae_coi 为 19.415，同一框架换 P123 热点模式后即不再成立。

---

## 三、阶段 4+5 扩大生产与评估（`4_expend_generate` + `5_evaluation_aggregation`）

### 3.1 规模与通过率

- 扩产范围：仅 `P12/ADI-98218`（初筛唯一通过者），`scale_manifest.tsv` 共 500 个设计；`P123` 目录为空。
- 评估协议：AF3（`af3_ppi` + `af3_apo`）、**单序列**（`msa_dir=null`）、`pre_oracle_filters` 关闭；500/500 评出，**缺失 0**。
- 主判据 `cd3vhh-antibody-v1`：**12 pass / 488 fail / 0 missing，通过率 2.4%**。
- 副判据 `cd3vhh-ppi-v1`：同样 **12/500（2.4%）**；两判据**同时通过 9 个**（`failing_designs.tsv` 491 个 = 任一判据失败）。
- 分层分布：b01 **1**、b02 **4**、b03 **0**、b04 **2**、b05 **5**。

### 3.2 12 个通过设计明细（即阶段 6 父本池）

| 排名 | 设计 ID | batch | min_ipae_coi | aligned RMSD (Å) | ptm_coi | plddt_coi | ppi 副判据 | 局部优化保留/36 |
|---:|---|---|---:|---:|---:|---:|---|---:|
| 1 | `design_P12_ADI-98218_rep151` | b02 | **1.19** | 1.4684 | 88.0 | 92.54 | 通过 | 14 |
| 2 | `design_P12_ADI-98218_rep481` | b05 | 1.245 | 1.3892 | 88.0 | 92.34 | 通过 | 13 |
| 3 | `design_P12_ADI-98218_rep412` | b05 | 1.3 | 1.7238 | 88.0 | 92.38 | 通过 | 31 |
| 4 | `design_P12_ADI-98218_rep116` | b02 | 1.33 | 1.4494 | 88.0 | 92.51 | 通过 | 6 |
| 5 | `design_P12_ADI-98218_rep017` | b01 | 1.34 | 1.9508 | 87.0 | 91.88 | 通过 | 33 |
| 6 | `design_P12_ADI-98218_rep365` | b04 | 1.41 | 1.5828 | 87.0 | 92.27 | 通过 | 21 |
| 7 | `design_P12_ADI-98218_rep445` | b05 | 1.465 | 1.4899 | 88.0 | 92.04 | 通过 | 23 |
| 8 | `design_P12_ADI-98218_rep194` | b02 | 1.465 | 1.7068 | 87.0 | 92.02 | 通过 | 29 |
| 9 | `design_P12_ADI-98218_rep496` | b05 | 1.48 | 1.8284 | 87.0 | 91.86 | 通过 | **36（全保留）** |
| 10 | `design_P12_ADI-98218_rep358` | b04 | 1.705 | 1.4616 | 88.0 | 92.54 | 未过 | 15 |
| 11 | `design_P12_ADI-98218_rep467` | b05 | 1.8 | 1.8176 | 87.0 | 91.67 | 未过 | 34 |
| 12 | `design_P12_ADI-98218_rep124` | b02 | 1.875 | 1.542 | 88.0 | 92.06 | 未过 | 33 |

- passer 汇总：min_ipae_coi **1.467 ± 0.209**，RMSD **1.618 ± 0.174 Å**。
- **代表设计**：`design_P12_ADI-98218_rep151`（rep151，b02）——min_ipae_coi **1.19**、RMSD **1.4684 Å**、ptm_coi **88.0**、overall pLDDT **90.04**。

### 3.3 家族归属判定

| 项 | 结果 |
|---|---|
| 聚类口径 | FoldSeek designed chain（H_1），TM=0.5 主簇 |
| 簇结构 | 500 个设计仅 **1 个簇**（cluster 0，500 成员）；成对 TM 最小 0.926、中位 0.9748 |
| 簇内 passer | **12 个**，passer 率 2.4% |
| TM=0.7 / 0.8 稳健性 | 仍为 1 簇，**12 个 passer 全部同簇** |
| TM=0.95 探索档 | 2 个子簇（428 / 72），12 个 passer 全在 cluster 0 |
| 稳定家族数 | **1 个**（满足“≥3 成员且 ≥3 passer 且 0.7/0.8 保持”） |
| 孤立神迹 | **0 个** |
| 家族角色 | `stable=true`，`role=stage4_partial_diffusion_parent_pool` |

结论：本轮 500 个设计的差异集中在 CDR，整体仍属**同一结构家族**；12 个通过者集中在同一家族内，因此作为阶段 6 的唯一父本池。

---

## 四、阶段 6 局部优化（`6_refine_eval`）

### 4.1 执行状态：**已完成**（非未执行）

| 项 | 结果 |
|---|---|
| 父本 | **12 个**（`fallback_all_passers`：阶段 5 代表设计 rep000 的 `antibody.pass=0`，与 passer 无交集，故降级取全部 12 个 passer） |
| 子代规模 | 12 父本 × 3 档回退幅度 × 12 复制品 = **432** |
| 三档 | `f015`（9/60 步）、`f025`（15/60）、`f035`（21/60） |
| 生成/评估 | 432/432 全部成功，0 缺失；生成 0.656 GPU-h + 评估 1.691 GPU-h = **2.347 GPU-h** |
| 保留判据 | `refine_keep_v1`，**6 条 OR**：子代 ipae 更低 / RMSD 更低 / antibody.pass 翻转 / hbond 更多 / saltbridge 更多 / pistack 更多 |
| 保留结果 | **288 keep / 144 drop，保留率 66.67%** |
| 重打分结果（抗体主判据） | `antibody.pass` **280/432 = 64.8%**；`ppi.pass` **221/432 = 51.2%** |

### 4.2 三档敏感性

| 档位 | 回退步数 | 子代 | 保留 | 保留率 | median d_ipae | median d_rmsd | antibody.pass 率 |
|---|---:|---:|---:|---:|---:|---:|---:|
| `f015` | 9/60 | 144 | 103 | 71.53% | +0.0450 | +0.1856 | 65.97% |
| `f025` | 15/60 | 144 | 94 | 65.28% | +0.0725 | +0.1716 | 68.75% |
| `f035` | 21/60 | 144 | 91 | 63.19% | +0.0700 | +0.2142 | 59.72% |

### 4.3 判据命中与代表子代

- 判据命中：`ipae` **159**、`rmsd` **148**、`hbond` **145**、`saltbridge` **25**、`pistack` **0**、`pass_flip` **0**（12 个父本原均通过，翻转结构性不可能，已标注 `pass_flip_structurally_impossible=true`）。
- 最优子代 Top-3：

| rank | 子代 ID | 父本 | 档位 | 命中判据数 | keep_reasons | d_ipae | d_rmsd |
|---:|---|---|---|---:|---|---:|---:|
| 1 | `design_P12_ADI-98218_rep017__f035_rep8` | rep017 | f035 | 4 | ipae;rmsd;hbond;saltbridge | **-0.005** | **-0.276 Å** |
| 2 | `design_P12_ADI-98218_rep467__f025_rep11` | rep467 | f025 | 3 | ipae;rmsd;hbond | -0.590 | -0.341 Å |
| 3 | `design_P12_ADI-98218_rep467__f015_rep7` | rep467 | f015 | 3 | ipae;rmsd;saltbridge | -0.545 | -0.308 Å |

- 288 个 keep 的完整清单：`6_refine_eval/reports/refined_keepers.tsv`；逐子代明细：`offspring_vs_parent.csv`。
- **无下游阶段**：项目目录当前止于 `6_refine_eval`，288 个 keep 是局部优化的最终产出，尚未进入 MD/实验验证阶段。

---

## 五、判据版本与配置路径汇总

| 用途 | 判据 ID | 定义文件 | 关键内容 |
|---|---|---|---|
| 初筛主判据 | `cd3vhh-antibody-v1` | `/home/usr001/CD3-VHH/0_campaign_ledger/config/criteria_antibody_v1.json` | min_ipae_coi ≤ 2.0 且 RMSD ≤ 2.0；missing=fail |
| 初筛副判据 | `cd3vhh-ppi-v1` | `/home/usr001/CD3-VHH/0_campaign_ledger/config/criteria_ppi_v1.json` | ptm_coi ≥ 80、min_ipae_coi ≤ 1.5、backbone RMSD ≤ 2.5 |
| 扩产评估计划 | `eval_plan_v2`（FROZEN） | `/home/usr001/CD3-VHH/5_evaluation_aggregation/config/eval_plan.json` | 主判据 `criteria_set_id=cd3vhh-antibody-v1`；唯一性 `unique_v2_PROVISIONAL` |
| 框架对比参考判据 | `cd3vhh-af3dual-v1` | `/home/usr001/CD3-VHH/5_evaluation_aggregation/config/criteria_af3dual_v1.json` | overall_pae < 5 且 overall_plddt > 90；非正式主判据（0/500） |
| 局部优化保留判据 | `refine_keep_v1` | `/home/usr001/CD3-VHH/6_refine_eval/config/refine_plan.json` | 6 条 OR：ipae / rmsd / pass_flip / hbond / saltbridge / pistack |

**关键结果文件**：

- 阶段 3 账本：`0_campaign_ledger/reports/passers_primary.csv`、`passers_secondary.csv`
- 阶段 5 通过率：`5_evaluation_aggregation/reports/P12/ADI-98218/pass_rate_summary.json`
- 阶段 5 家族：`reports/P12/ADI-98218/top_families.tsv`、`family_summary.json`
- 阶段 6 汇总：`6_refine_eval/reports/summary.md`、`compare_summary.json`、`parent_selection.json`、`refined_keepers.tsv`

---

## 六、结论

1. **漏斗链路完整闭合**：12 → 1（初筛）→ 500 扩产 → 12（主判据）→ 432 子代 → 288 keep（局部优化）。
2. **阶段 3 与阶段 5 使用同一把尺子**（`cd3vhh-antibody-v1`），因此 1 个初筛通过者在扩产池中仍能产生 12 个同判据通过者，判据本身一致；差异来自扩产是**重新采样生成**，不是原设计复制。
3. **家族判定支持继续推进**：12 个 passer 全部落在 TM=0.5 的唯一稳定家族内，TM=0.7/0.8 仍保持 12 个同簇成员，0 孤立神迹——这是阶段 6 敢于用全部 12 个 passer 做父本的依据。
4. **阶段 6 的“通过”口径已切换**：不再用 `cd3vhh-antibody-v1` 做唯一准入，而用 `refine_keep_v1` 的 6 条 OR 判据（相对父本改进），最终保留 288 个子代；若按传统抗体主判据重打分，432 个子代中 280 个 `antibody.pass=1`。这两组数字不可混读。
