# 阶段 6（p6000）跨 arm 结果总览

> plan：`config/refine_plan_p6000.json`（refine_plan_p6000_v1，sha256=`1d26df42dd4df491…`） · 已完成 arm：2

本文件只做横向浏览；不同 `mode/framework/arm` 的生成、评估与判据**各自独立**，不合并分母、不做跨 arm 的统计推断。

## 1. 跨 arm 总表

| mode | framework | arm | 父本 | 子代 | 保留 | 保留率 | `ipae` | `rmsd` | `pass_flip` | `hbond` | `saltbridge` | `pistack` | GPU-h |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `P12` | `ADI-98218_seed_10086` | `seed_44_rep0` | 1 | 36 | 22 | 61.11% | 5 | 4 | 0 | 14 | 2 | 0 | 0.286 |
| `P123` | `h-NbBCII10` | `seed_45_rep4` | 1 | 36 | 33 | 91.67% | 26 | 5 | 0 | 23 | 0 | 0 | 0.284 |
| **合计** | — | — | 2 | 72 | 55 | 76.39% | 31 | 9 | 0 | 37 | 2 | 0 | 0.57 |

GPU 小时合计：生成 0.081 + 评估 0.489 = 0.57（记录值，来自各 arm `_logs/run_status*.tsv`）。

## 2. 逐 arm 摘要

### P12 / ADI-98218_seed_10086 / seed_44_rep0

- 子代 36（父本 1），保留 22 （61.11%，判定分母 61.11%）
- 父本过滤：`--parents p246`（1/8 个父本）
- 评估审计：pass=`True`，行数 36/36，列数 99
- 产物：`P12/ADI-98218_seed_10086/seed_44_rep0/reports/`（`summary.md`、`offspring_vs_parent.csv`、`refined_keepers.tsv`、`compare_summary.json`）

| 档位 | fraction | 步数 | 子代 | 保留 | 保留率 | median d_ipae | median d_rmsd | median d_ptm |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `f015` | 0.15 | 9 | 12 | 10 | 83.33% | 0.1000 | 0.3701 | 0.0000 |
| `f025` | 0.25 | 15 | 12 | 6 | 50.00% | 0.1275 | 0.6182 | 0.0000 |
| `f035` | 0.35 | 21 | 12 | 6 | 50.00% | 0.3050 | 0.3910 | 0.0000 |

| rank | child_example_id | parent_id | 档位 | n_reasons | keep_reasons | d_ipae | d_rmsd | d_ptm |
|---:|---|---|---|---:|---|---:|---:|---:|
| 1 | `design_P12_ADI-98218_seed_10086_seed_44_rep0_s54_rep046__f015_rep3` | `p246` | `f015` | 2 | `ipae;hbond` | -0.0100 | 0.4282 | 1.0000 |
| 2 | `design_P12_ADI-98218_seed_10086_seed_44_rep0_s54_rep046__f035_rep8` | `p246` | `f035` | 2 | `rmsd;hbond` | 0.0700 | -0.2421 | 0.0000 |
| 3 | `design_P12_ADI-98218_seed_10086_seed_44_rep0_s54_rep046__f015_rep8` | `p246` | `f015` | 2 | `rmsd;hbond` | 0.1050 | -0.1853 | 0.0000 |
| 4 | `design_P12_ADI-98218_seed_10086_seed_44_rep0_s54_rep046__f025_rep7` | `p246` | `f025` | 1 | `ipae` | -0.1500 | 0.4694 | 2.0000 |
| 5 | `design_P12_ADI-98218_seed_10086_seed_44_rep0_s54_rep046__f025_rep8` | `p246` | `f025` | 1 | `ipae` | -0.1200 | 2.3085 | 2.0000 |

父本：

| parent_id | design_id | global_rep | ipae | rmsd | ptm | antibody.pass | ppi.pass |
|---|---|---:|---:|---:|---:|---:|---:|
| `p246` | `design_P12_ADI-98218_seed_10086_seed_44_rep0_s54_rep046` | 246 | 1.425 | 1.5982 | 87.0 | 1 | 1 |

### P123 / h-NbBCII10 / seed_45_rep4

- 子代 36（父本 1），保留 33 （91.67%，判定分母 91.67%）
- 父本过滤：`--parents p602`（1/1 个父本）
- 评估审计：pass=`True`，行数 36/36，列数 99
- 产物：`P123/h-NbBCII10/seed_45_rep4/reports/`（`summary.md`、`offspring_vs_parent.csv`、`refined_keepers.tsv`、`compare_summary.json`）

| 档位 | fraction | 步数 | 子代 | 保留 | 保留率 | median d_ipae | median d_rmsd | median d_ptm |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `f015` | 0.15 | 9 | 12 | 12 | 100.00% | -0.0400 | 0.2955 | 0.0000 |
| `f025` | 0.25 | 15 | 12 | 11 | 91.67% | -0.0450 | 0.1598 | 0.0000 |
| `f035` | 0.35 | 21 | 12 | 10 | 83.33% | -0.0425 | 0.2987 | 0.0000 |

| rank | child_example_id | parent_id | 档位 | n_reasons | keep_reasons | d_ipae | d_rmsd | d_ptm |
|---:|---|---|---|---:|---|---:|---:|---:|
| 1 | `design_P123_h-NbBCII10_seed_45_rep4_s51_rep002__f015_rep7` | `p602` | `f015` | 3 | `ipae;rmsd;hbond` | -0.0400 | -0.0333 | 0.0000 |
| 2 | `design_P123_h-NbBCII10_seed_45_rep4_s51_rep002__f025_rep11` | `p602` | `f025` | 2 | `ipae;hbond` | -0.2200 | 0.4973 | 1.0000 |
| 3 | `design_P123_h-NbBCII10_seed_45_rep4_s51_rep002__f035_rep1` | `p602` | `f035` | 2 | `ipae;hbond` | -0.1850 | 0.5181 | 0.0000 |
| 4 | `design_P123_h-NbBCII10_seed_45_rep4_s51_rep002__f035_rep0` | `p602` | `f035` | 2 | `ipae;hbond` | -0.1550 | 0.3596 | 0.0000 |
| 5 | `design_P123_h-NbBCII10_seed_45_rep4_s51_rep002__f035_rep11` | `p602` | `f035` | 2 | `ipae;hbond` | -0.1200 | 0.1021 | 0.0000 |

父本：

| parent_id | design_id | global_rep | ipae | rmsd | ptm | antibody.pass | ppi.pass |
|---|---|---:|---:|---:|---:|---:|---:|
| `p602` | `design_P123_h-NbBCII10_seed_45_rep4_s51_rep002` | 602 | 1.185 | 1.1366 | 91.0 | 1 | 1 |

## 3. 口径提醒

- 每个 arm 的父本选择、生成、AF3 评估、保留判据均由 `config/refine_plan_p6000.json` 统一规定；`mode`/`framework`/`arm` 为自动发现，新增目录无需改脚本。
- 跨 arm 合计仅作工作量与命中数浏览，不应当作合并后的通过率或家族级结论。
- 每个 arm 的详细口径、provenance 与复现命令见各自 `reports/summary.md`。

