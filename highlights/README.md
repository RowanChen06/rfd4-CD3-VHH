# highlights：通过筛选的设计结构

本目录从全量产出中挑出 **15 个通过筛选的设计**，便于在不下载 25 GB 原始数据的情况下直接查看关键结果。

每个设计目录包含 5 个文件（原始 CIF 副本，未修改坐标）：

| 文件 | 含义 |
|---|---|
| `<example_id>_generated.cif` | RFD4-Proteina 生成的设计结构 |
| `<example_id>_af3_ppi_refolded.cif` | AF3 on-target（ppi）重折叠结构 |
| `<example_id>_af3_ppi_confidences.json` | AF3 on-target 置信度 |
| `<example_id>_apo_af3_apo_refolded.cif` | AF3 apo 重折叠结构 |
| `<example_id>_apo_af3_apo_confidences.json` | AF3 apo 置信度 |

## 1. pilot 阶段通过设计（3 个）

来自 [`3_small_generate_eval_p6000/pass_candidates.json`](../3_small_generate_eval_p6000/pass_candidates.json)，
即 [`sequence_comparison_report.md`](../sequence_comparison_report.md) 与
[`vhh_native_sequence_comparison_report.md`](../vhh_native_sequence_comparison_report.md) 中分析的 A / B / C：

| 目录 | 代号与来源 |
|---|---|
| `CD3__ADI-98218_seed_10086__P12_rep0` | A：ADI-98218 / P12 / seed_44 / rep0 |
| `CD3__h-NbBCII10__P123_rep0` | B：h-NbBCII10 / P123 / seed_43 / rep0 |
| `CD3__h-NbBCII10__P123_rep4` | C：h-NbBCII10 / P123 / seed_45 / rep4 |

## 2. p6000 阶段 5 通过设计（12 个）

来自 [`5_evaluation_aggregation_p6000/reports/modes/mode_passers.tsv`](../5_evaluation_aggregation_p6000/reports/modes/mode_passers.tsv)
（本目录另存一份 [`p6000_passers.tsv`](p6000_passers.tsv)）。指标列取自该表；完整 117 列见阶段 5 报告与聚类表。

| design_id | mode | framework | arm | seed | rep | min_ipae_coi | overall_plddt | ptm_coi | binder_rmsd | passer_tags |
|---|---|---|---|---:|---:|---:|---:|---:|---:|---|
| `design_P12_ADI-98218_seed_10086_seed_44_rep0_s53_rep032` | P12 | ADI-98218_seed_10086 | `seed_44_rep0` | 53 | 32 | 1.46 | 88.48 | 87.0 | 2.5024 | `ppi` |
| `design_P12_ADI-98218_seed_10086_seed_44_rep0_s53_rep057` | P12 | ADI-98218_seed_10086 | `seed_44_rep0` | 53 | 57 | 1.705 | 88.46 | 87.0 | 1.6859 | `antibody` |
| `design_P12_ADI-98218_seed_10086_seed_44_rep0_s53_rep130` | P12 | ADI-98218_seed_10086 | `seed_44_rep0` | 53 | 130 | 1.895 | 88.93 | 87.0 | 1.6114 | `antibody` |
| `design_P12_ADI-98218_seed_10086_seed_44_rep0_s53_rep162` | P12 | ADI-98218_seed_10086 | `seed_44_rep0` | 53 | 162 | 1.52 | 89.21 | 88.0 | 1.9391 | `antibody` |
| `design_P12_ADI-98218_seed_10086_seed_44_rep0_s54_rep017` | P12 | ADI-98218_seed_10086 | `seed_44_rep0` | 54 | 17 | 1.775 | 88.99 | 88.0 | 1.9481 | `antibody` |
| `design_P12_ADI-98218_seed_10086_seed_44_rep0_s54_rep028` | P12 | ADI-98218_seed_10086 | `seed_44_rep0` | 54 | 28 | 1.95 | 88.52 | 87.0 | 1.9594 | `antibody` |
| `design_P12_ADI-98218_seed_10086_seed_44_rep0_s54_rep046` | P12 | ADI-98218_seed_10086 | `seed_44_rep0` | 54 | 46 | 1.425 | 89.05 | 87.0 | 1.5982 | `antibody;ppi;interface` |
| `design_P12_ADI-98218_seed_10086_seed_44_rep0_s55_rep155` | P12 | ADI-98218_seed_10086 | `seed_44_rep0` | 55 | 155 | 1.35 | 89.46 | 88.0 | 2.3318 | `ppi` |
| `design_P12_ADI-98218_seed_10086_seed_44_rep0_s55_rep184` | P12 | ADI-98218_seed_10086 | `seed_44_rep0` | 55 | 184 | 1.635 | 89.05 | 87.0 | 1.885 | `antibody` |
| `design_P12_ADI-98218_seed_10086_seed_44_rep0_s56_rep045` | P12 | ADI-98218_seed_10086 | `seed_44_rep0` | 56 | 45 | 1.54 | 89.32 | 87.0 | 1.8863 | `antibody` |
| `design_P123_h-NbBCII10_seed_43_rep0_s45_rep061` | P123 | h-NbBCII10 | `seed_43_rep0` | 45 | 61 | 1.605 | 89.08 | 90.0 | 1.5018 | `antibody` |
| `design_P123_h-NbBCII10_seed_45_rep4_s51_rep002` | P123 | h-NbBCII10 | `seed_45_rep4` | 51 | 2 | 1.185 | 90.7 | 91.0 | 1.1366 | `antibody;ppi;interface` |

> 注：评估阶段的 `metrics_example_id`（如 `CD3__ADI-98218_seed_10086__P12__s53_rep32_generated_22116f3c`）
> 与生成阶段的 example id 不同，二者映射见 [`p6000_passers.tsv`](p6000_passers.tsv) 与
> [`5_evaluation_aggregation_p6000/README_p6000.md`](../5_evaluation_aggregation_p6000/README_p6000.md)。

## 3. 说明

- 本目录是便于浏览的精选子集（15 个通过设计）。p6000 的完整生成/重折叠结构现已收录在
  [`3_small_generate_eval_p6000/`](../3_small_generate_eval_p6000/)、[`4_expend_generate_p6000/`](../4_expend_generate_p6000/)、
  [`5_evaluation_aggregation_p6000/`](../5_evaluation_aggregation_p6000/)，p6000 阶段 6 精修与重评估见
  [`6_refine_eval_p6000/`](../6_refine_eval_p6000/)（2 个父本 / 72 个子代 / 55 个保留）；
  旧服务器阶段 6（`6_refine_eval/`，含 432 个子代）已按要求从仓库移除，详见仓库根目录 README 的「仓库范围与未纳入数据」。
- 这些是通过**计算 oracle 判据**（AF3 重折叠 + 几何/界面指标）筛选出的候选，并非实验验证的结合体；
  结论解读请结合 [`reports/CD3-VHH_全流程复盘_v1.md`](../reports/CD3-VHH_全流程复盘_v1.md) 第 6 章的风险与口径说明。
