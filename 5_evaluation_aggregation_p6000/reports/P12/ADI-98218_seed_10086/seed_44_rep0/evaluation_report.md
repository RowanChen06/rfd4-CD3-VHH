# 阶段 5：事后评估与聚合报告（mode=P12 / arm=seed_44_rep0 / framework=ADI-98218_seed_10086）

- 模式：`P12`；arm：`seed_44_rep0`；框架：`ADI-98218_seed_10086`；判据集：`cd3vhh-antibody-v1`；唯一性：`unique_v2_PROVISIONAL`（提案，未冻结）
- 预期设计 1000，实际评出 1000，缺失 0
- 协议：AF3（`af3_ppi` + `af3_apo`）、单序列（无 MSA）、pre_oracle_filters 关闭
- 计算：`gen_njobs=8` 个分片，GPU 列表 `[0, 1, 2, 3, 4, 5, 6, 7]`（共 8 张）；本报告仅覆盖 mode=`P12` / arm=`seed_44_rep0`，全计划 2 个 mode、3 个 arm（P12/seed_44_rep0, P123/seed_43_rep0, P123/seed_45_rep4），各 arm 顺序执行
- 主表：`/data1/cyx/CD3-VHH/5_evaluation_aggregation_p6000/evaluation/P12/ADI-98218_seed_10086/seed_44_rep0/evaluation_metrics/per_example_metrics.csv`
- 跨 mode 对比（可选）：`reports/modes/mode_comparison.{csv,md,json}`

## 通过率（三态，双分母）

| 判据 | 通过 | 未通过 | 缺失 | pass/(pass+fail) | pass/预期 |
|---|---|---|---|---|---|
| antibody | 8 | 992 | 0 | 0.008 | 0.008 |
| ppi | 3 | 997 | 0 | 0.003 | 0.003 |

> 缺失指标既不算通过也不算失败；两个分母都给出，避免分母漂移。

## FoldSeek 结构聚类（designed chain = H_1，不含靶链）

| TM | 簇数 | cluster_diversity | antibody 通过 | antibody 通过簇 | antibody 通过簇/n | antibody 通过簇/总簇 | ppi 通过 | ppi 通过簇 | ppi 通过簇/n | ppi 通过簇/总簇 |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.5 | 1 | 0.001 | 8 | 1 | 0.001 | 1.0 | 3 | 1 | 0.001 | 1.0 |
| 0.7 | 1 | 0.001 | 8 | 1 | 0.001 | 1.0 | 3 | 1 | 0.001 | 1.0 |
| 0.8 | 1 | 0.001 | 8 | 1 | 0.001 | 1.0 | 3 | 1 | 0.001 | 1.0 |
| 0.95 （探索档） | 2 | 0.002 | 8 | 1 | 0.001 | 0.5 | 3 | 1 | 0.001 | 0.5 |

> `通过簇/n` = CLI 口径的 `clustered_pass_rate`（=`per_task_metrics.csv` 同名列）；`通过簇/总簇` 是家族级小数。簇数 = 1 时后者恒为 1.0、前者退化为 pass/1000，两者都**不得**读作“家族级通过率 100%”；结构唯一性尚未冻结（`reports/P12/ADI-98218_seed_10086/seed_44_rep0/unique_v2_proposal.json`）。

### 结构家族判定

- 官方默认 **TM=0.5** 下，1000 个设计只给出 **1 个簇**：本轮设计在结构上属**同一家族**。
- 因此 0.5/0.7/0.8 **均无可分辨差异**；这**不是** foldseek 失败（`foldseek_cluster_id` 非空率 100%，簇数上限检查通过）。根因是 1000 个设计共享同一套 VHH 框架（`ADI-98218_seed_10086`），差异集中在 CDR，故整体 TM 偏高。
- 由此，TM=0.5 时家族级小数 `通过簇/总簇` 必然为 1.0（单一家族只要含一个通过设计就是 1），CLI 的 `clustered_pass_rate` = 1/1000 = 0.0010；两者都**不得**读作“家族级通过率 100%”，结论以设计级三态为准，家族细分看探索档 `tm0.95`。

## 分层（batch）

| batch | n | antibody pass | fail | missing | pass/(pass+fail) | pass/n | ppi pass | fail | missing | pass/(pass+fail) | pass/n | 不同簇数 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| seed_53 | 200 | 3 | 197 | 0 | 0.015 | 0.015 | 1 | 199 | 0 | 0.005 | 0.005 | 1 |
| seed_54 | 200 | 3 | 197 | 0 | 0.015 | 0.015 | 1 | 199 | 0 | 0.005 | 0.005 | 1 |
| seed_55 | 200 | 1 | 199 | 0 | 0.005 | 0.005 | 1 | 199 | 0 | 0.005 | 0.005 | 1 |
| seed_56 | 200 | 1 | 199 | 0 | 0.005 | 0.005 | 0 | 200 | 0 | 0.0 | 0.0 | 1 |
| seed_57 | 200 | 0 | 200 | 0 | 0.0 | 0.0 | 0 | 200 | 0 | 0.0 | 0.0 | 1 |

`pass/(pass+fail)` 为排除缺失后的分母；`pass/n` 为按预期分母。机读版：`reports/P12/ADI-98218_seed_10086/seed_44_rep0/per_batch_summary.csv`。

## 失败设计

任一判据 `pass==0` 的设计共 **999** 个（missing 不计入），逐条清单：`reports/P12/ADI-98218_seed_10086/seed_44_rep0/failing_designs.tsv`。

最差 5 例（`min_ipae_coi` 最大，即界面预测最不一致）：

| design_id | batch | min_ipae_coi | antibody.pass | ppi.pass |
|---|---|---|---|---|
| design_P12_ADI-98218_seed_10086_seed_44_rep0_s57_rep165 | seed_57 | 26.845 | 0.0 | 0.0 |
| design_P12_ADI-98218_seed_10086_seed_44_rep0_s57_rep074 | seed_57 | 26.625 | 0.0 | 0.0 |
| design_P12_ADI-98218_seed_10086_seed_44_rep0_s54_rep104 | seed_54 | 26.53 | 0.0 | 0.0 |
| design_P12_ADI-98218_seed_10086_seed_44_rep0_s56_rep147 | seed_56 | 26.235 | 0.0 | 0.0 |
| design_P12_ADI-98218_seed_10086_seed_44_rep0_s54_rep134 | seed_54 | 25.985 | 0.0 | 0.0 |

## 预算实耗

- 累计 GPU 时间：**0.497 GPU-h**（上限 `gpu_hours_cap = 40.0`，占比 1.2%）
- 模式：`P12`；arm：`seed_44_rep0`；分片：`gen_njobs=8`；GPU 编号：[0, 1, 2, 3, 4, 5, 6, 7]（共 8 张，使用 8 张）
- 实耗来源：`run_status`（status 文件 8 个）

| job | GPU | 设计数 | 退出码 | 墙钟 (s) | GPU-h |
|---|---|---|---|---|---|
| 0 | 0 | 125 | 0 | 97 | 0.027 |
| 1 | 1 | 125 | 0 | 102 | 0.028 |
| 2 | 2 | 125 | 0 | 97 | 0.027 |
| 3 | 3 | 125 | 0 | 166 | 0.046 |
| 4 | 4 | 125 | 0 | 233 | 0.065 |
| 5 | 5 | 125 | 0 | 282 | 0.078 |
| 6 | 6 | 125 | 0 | 352 | 0.098 |
| 7 | 7 | 125 | 0 | 460 | 0.128 |
| **合计** | - | **1000** | - | **1789** | **0.497** |

<!-- FAMILY_ANALYSIS:BEGIN -->
## Top Families（阶段 4 候选父本池）

> mode `P12` / arm `seed_44_rep0`（framework=`ADI-98218_seed_10086`，预期 1000 个设计，已评分 1000 个）；主阈值 TM=0.5，敏感性 TM=0.7/0.8，探索 TM=0.95。
> 判据：TM=0.5 主簇内 `antibody.pass==1` 成员 ≥ 3，且在 TM=0.7 或 0.8 下仍保留 ≥3 成员子簇（相似性有裕度）。**家族级 go/no-go 只看本表数量与质量，孤立神迹不计入。**
> 机读版：`reports/P12/ADI-98218_seed_10086/seed_44_rep0/top_families.tsv`；汇总：`reports/P12/ADI-98218_seed_10086/seed_44_rep0/family_summary.json`。

| rank | TM | cluster | 成员数 | passer 数 | passer 率 | 代表设计 | 代表 min_ipae_coi | passer min_ipae_coi mean±std | passer rmsd mean±std | TM0.7 同簇 | TM0.8 同簇 | TM0.95 子簇 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | tm0.5 | 0 | 1000 | 8 | 0.008 | `design_P12_ADI-98218_seed_10086_seed_44_rep0_s54_rep035` (rep235, seed_54) | 1.215 | 1.681±0.174 | 1.814±0.145 | 8 | 8 | 0 |

**结论（mode `P12` / arm `seed_44_rep0`）**：当前盘面有 **1 个**稳定通过家族（核心信号）；rank 1 的 cluster 0 含 1000 个设计、8 个 antibody passer，passer 的 `min_ipae_coi` 1.681±0.174，在 TM0.7/0.8 下仍保留 8 个同簇成员。阶段 4 局部优化应优先从该家族的代表设计与高一致性成员起跳。

### 孤立神迹（Low Confidence，不作决策依据）

本轮 TM=0.5 下无单例簇 ⇒ **0 个孤立神迹**。即使存在 min_ipae_coi ≤ p01（1.754）的设计，它们也都在非单例簇（稳定家族或成员簇）中，信号来自可重复家族而非偶然孤立个体。

## 决策记录

### 跨 mode 对比（补充证据，不替代家族级结论）

| mode | framework | verdict | n | pass_rate_antibody | pass_rate_interface | 通过簇≥3(antibody) | n_clusters_all | GPU-h | verdict_reasons |
|---|---|---|---|---|---|---|---|---|---|
| **P12**（当前） | ADI-98218_seed_10086 | hold_no_stable_family | 1000 | 0.0080 | 0.0010 | 1 | 1 | 0.497 | 存在 interface 通过者，但没有任何 mode 形成 stable family（TM 主阈值簇内通过设计 >= 3）；raw 计数仅作描述，不作淘汰依据 |
| P123 | h-NbBCII10 | hold_no_stable_family | 2000 | 0.0010 | 0.0005 | 0 | 1 | 5.900 | 存在 interface 通过者，但没有任何 mode 形成 stable family（TM 主阈值簇内通过设计 >= 3）；raw 计数仅作描述，不作淘汰依据 |

> 数据源：`reports/modes/mode_comparison.csv`（`mode_compare.py` / `run_evaluate.sh modes` 生成；本表只取 `scope=mode` 行 = 跨 arm 聚合，逐 arm 明细见同文件 `scope=arm` 行（若存在））。跨 mode 判定为补充证据；**家族级结论仍以 `top_families.tsv` 的稳定家族为准，孤立神迹不计入决策。**

> 口径差异：本表 `通过簇≥3(...)` 即 `mode_compare.py` 的 `n_stable_passer_clusters_*`（TM 主阈值簇内通过设计 ≥3）；Top Families 的冻结“稳定家族”另要求这些 passer 在 TM0.7/0.8 下仍保留 ≥3 成员子簇，两者数量不可直接等同。

| 项 | 结论 | 依据 |
|---|---|---|
| 跨 mode 判定 | `P12`（当前） → hold_no_stable_family；`P123` → hold_no_stable_family | 来自 `reports/modes/mode_comparison.csv`；只作补充证据，不替代家族级结论 |
| 保留（家族级） | 当前 mode `P12` / arm `seed_44_rep0`：稳定家族 1 个；rank 1 = cluster 0（1000 成员 / 8 passer） | 存在 TM=0.5 主簇 ≥3 成员且 ≥3 antibody passer，且 TM0.7/0.8 仍保留 ≥3 成员子簇；依据 `top_families.tsv` |
| 阶段 4 父本 | `reports/P12/ADI-98218_seed_10086/seed_44_rep0/top_families.tsv` rank 1 家族的代表 + 成员 | 成员数最多、passer 指标一致性最好（簇内 std 最小） |
| 孤立神迹 | 0 个；不作决策依据 | 仅人工结构审查；不计入任何 keep/eliminate 判定 |
| 账本 | 未写入；p6000 不在旧 0_campaign_ledger 体系内；只交 artifact 由协调者注册 | 本目录不修改 0_campaign_ledger 的 JSON/SQLite |

> GPU 效率：mode `P12` / arm `seed_44_rep0` 评估实耗 0.4969 GPU-h（8 张 GPU × 8 个分片，来源 `_logs/run_status_P12_seed_44_rep0_job*.tsv`；per-batch 数值按 job 内 batch 行数比例均摊，见 `per_batch_summary.csv` 的 `gpu_hours_est`）。 单序列模式（无 MSA）下绝对置信度低于 pilot 管线，排序与相对比较仍有效。
<!-- FAMILY_ANALYSIS:END -->

## 口径与限制

1. 单序列重折叠（不注入 MSA），与生成阶段策略一致；绝对置信度低于注入 MSA 的 pilot 管线，排序与相对比较不受影响。
2. 聚类作用域是 designed chain（VHH），靶链 CD3 未参与聚类。
3. 账本未写入：本目录只产出可注册 artifact，由协调者冻结并注册。
4. 指标基线由 plan 的 `shared_overrides` 决定：`metrics=all_metrics`、`metrics/refolding_oracles=af3`、`metrics/inline_metrics=all_inline_metrics`、`~metrics/pre_oracle_filters`。 本机采用 `all_inline_metrics`，**无 `cdr_torsion_naturalness.*` 列**（CDR torsion 参考数据未安装）。
5. 本报告仅覆盖 mode=`P12` / arm=`seed_44_rep0`（framework=`ADI-98218_seed_10086`）；跨 mode/arm 对比由 `scripts/mode_compare.py` 单独产出（统一链池），不依赖本文件。
6. 每个候选 arm 是独立评估单元（不合并不同候选）：本目录仅含本 arm 设计；跨 arm / 跨 mode 的结构关系不得直接比较本 arm 簇号。

