# 阶段 5（p6000）跨 mode / arm 对比：P12（ADI-98218_seed_10086） vs P123（h-NbBCII10）

> **账本边界声明**：p6000 不在旧 `0_campaign_ledger` 体系内。本报告由 `scripts/mode_compare.py` 从阶段 5 的新评估输出生成，**不读取、不写入**账本 SQLite / config，也不生成任何账本注册 payload（`framework_registration_proposal` 不适用于 p6000）。

生成时间：2026-12-26T19:10:51　|　plan：`config/eval_plan_p6000.json`（eval_plan_p6000_v2）　|　设计池：3000 条（P12 1000 + P123 2000；3 个 arm）　|　统一聚类：TM 0.5, 0.7, 0.8, 0.95（primary 0.5）　|　FoldSeek 11.b853a93

**布局（mode → arm）**：每个 mode 含若干候选 arm（候选组），各 arm 独立评估、独立 manifest/指标表；本报告跨 mode 汇总（`scope=mode`），同时给出 arm 级候选组明细（`scope=arm`）与 seed 任务明细（`scope=batch`）。arm 行只作明细（`verdict=informational`）；保留/淘汰判定只在 mode 层做（见 4.6）。

## 1. 判据口径

AF3 双阈值 v1（`cd3vhh-af3dual-v1`，`config/criteria_af3dual_v1.json`，immutable=True）：

| 档位 | 定义 | 计数用途 |
|---|---|---|
| 高质量带 high_quality | `overall_pae < 4` 且 `overall_plddt > 90` | 参考带；单独报告，不等同于 baseline pass（pass 仍需 min_ipae_coi 门槛） |
| 基准合格线 baseline_pass（**passer**） | `overall_pae < 5` 且 `overall_plddt > 90` 且 `min_ipae_coi <= 2` | 主判据；mode 对比与 verdict 的决策判据（存在通过者时优先 af3dual） |
| 灰色区间 gray_zone_reserve | 三项指标齐全、未达 baseline_pass，且 `4 <= overall_pae < 7` | 备用池；不计入 passer，也不计入 fail |
| fail | 未落入以上任何一档 | 失败 |
| missing | 任一必需指标（pAE / pLDDT / min_ipae_coi）缺失 | 独立三态；不当 0、不当 fail |

> 重叠说明：`high_quality` 是 pAE/pLDDT 的参考带（可与 passer 重叠；若 `min_ipae_coi` 缺失，该设计 `high_quality=1` 但 `af3dual_tier=missing`、`af3dual_pass` 仍为 missing）。`gray_zone_reserve` 是与 passer 不重叠的备用池（pAE 落在 [4,5) 且已通过 baseline 的设计归 passer）。`af3dual_tier` 的优先级：missing > high_quality_passer > baseline_passer > gray_zone_reserve > fail。

`pLDDT` 在本项目为 **0-100 尺度**（`oracle_ppi.overall_plddt`），文献口径的 `pLDDT > 0.9` 因此实现为 `> 90`。阈值来源：`/data1/cyx/CD3-VHH/5_evaluation_aggregation_p6000/config/criteria_af3dual_v1.json`（sha256 `a03872db3dfc…`）；收紧/放宽须新建 v2，不得原地改 v1。所有 arm 共用同一 `criteria_af3dual_v1` 阈值。

并行判据（不互相替代，并列报告；判定直接取指标表的 pass 列，用 `all_metrics_present == 1` 门控）：

* `antibody.pass == 1`（`cd3vhh-antibody-v1`，各 arm 阈值一致）：oracle_ppi.min_ipae_coi ≤ 2 且 refolded_target_aligned_binder_rmsd.rmsd ≤ 2
* `ppi.pass == 1`（RFD4 ppi 判据，各 arm 阈值一致）：oracle_ppi.ptm_coi ≥ 80 且 oracle_ppi.min_ipae_coi ≤ 1.5 且 refolded_target_backbone_aligned_binder_rmsd.rmsd ≤ 2.5
* `interface`（本报告合并口径）：`antibody.pass == 1` **且** `ppi.pass == 1`
* 门控：`all_metrics_present != 1` 或 pass 列缺失 ⇒ 该判据记 `missing`（decided pass rate 的分母只含已计算设计）

三态约定：`pass`（1）、`fail`（0）、`missing`（空）。`n_attempts` 为设计分母；`pass_rate_*` 分母为 `n_attempts`（expected），`pass_rate_decided_*` 分母为该判据已计算设计数。mode 行 = 该 mode 全部 arm 合并；arm 行 = 该候选 arm；batch 行 = 该 arm 内某 seed 任务。

## 2. 数据覆盖与审计

### 2.1 按 mode 汇总（全部 arm 合并）

| mode | framework | arms | expected | manifest | metrics rows | matched | unmatched | scored | missing | metrics source | chains expected | chains available | GPU-h (eval) | run_status files |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| P12 | ADI-98218_seed_10086 | 1 | 1000 | 1000 | 1000 | 1000 | 0 | 1000 | 0 | per_example_metrics.csv | 1000 | 1000 | 0.497 | 8 |
| P123 | h-NbBCII10 | 2 | 2000 | 2000 | 2000 | 2000 | 0 | 2000 | 0 | per_example_metrics.csv | 2000 | 2000 | 5.900 | 16 |

### 2.2 按 arm（候选组）明细

| mode | framework | arm | expected | manifest | metrics rows | matched | unmatched | scored | missing | metrics source | chains expected | chains available | GPU-h (eval) | run_status files |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| P12 | ADI-98218_seed_10086 | seed_44_rep0 | 1000 | 1000 | 1000 | 1000 | 0 | 1000 | 0 | per_example_metrics.csv | 1000 | 1000 | 0.497 | 8 |
| P123 | h-NbBCII10 | seed_43_rep0 | 1000 | 1000 | 1000 | 1000 | 0 | 1000 | 0 | per_example_metrics.csv | 1000 | 1000 | 2.924 | 8 |
| P123 | h-NbBCII10 | seed_45_rep4 | 1000 | 1000 | 1000 | 1000 | 0 | 1000 | 0 | per_example_metrics.csv | 1000 | 1000 | 2.976 | 8 |

审计 checks（完整版见 `mode_comparison.json` 的 `checks`）：

* `n_designs_equals_expected` = **yes**（n_designs=3000，expected_total=3000 = 各 arm expected 之和）
* `design_ids_unique` = **yes**；arms=3（P12/seed_44_rep0, P123/seed_43_rep0, P123/seed_45_rep4）
* 各 mode 设计数：P12: manifest=1000 / expected=1000（arms 1000）→ OK；P123: manifest=2000 / expected=2000（arms 2000）→ OK
* 各 arm 设计数：P12/seed_44_rep0: manifest=1000 / expected=1000 → OK；P123/seed_43_rep0: manifest=1000 / expected=1000 → OK；P123/seed_45_rep4: manifest=1000 / expected=1000 → OK
* `arms_expected_sum_equals_mode_expected_total` = **yes**
* missing（AF3 指标缺失，三态中的 missing）：P12 0/1000；P123 0/2000（合计 0）；按 arm：P12/seed_44_rep0 0/1000；P123/seed_43_rep0 0/1000；P123/seed_45_rep4 0/1000
* 指标行全部匹配 manifest：**yes**（unmatched：P12/seed_44_rep0=0；P123/seed_43_rep0=0；P123/seed_45_rep4=0）
* 主阈值 TM0.5（label 50）聚类：**yes**；各阈值状态：TM0.5=ok；TM0.7=ok；TM0.8=ok；TM0.95=ok；池内链数 3000；簇覆盖完整 **yes**
* chain 池：expected=3000，available=3000，无 chain_path 0，文件缺失 0，入池 3000
* GPU-h 完整（各 mode > 0）：**yes**；按 arm 完整：**yes**；P12 0.4969 GPU-h；P123 5.9 GPU-h（按 arm：P12/seed_44_rep0 0.4969；P123/seed_43_rep0 2.9236；P123/seed_45_rep4 2.9764）
* 判据配置已读取：**yes**；`ledger_touched` = **no**（本脚本无 SQLite/ledger 代码路径）

## 3. 主对比表（mode / framework / arm）

> 每个 mode 只有 1 个 framework（P12 → ADI-98218_seed_10086，P123 → h-NbBCII10），因此 `scope=framework` 与 `scope=mode` 数值相同；跨 mode 对比即跨 framework 对比。P123 的两个候选 arm 合并后才构成 P123 的 mode 级数字。

| mode | framework | attempts | scored | missing | pass af3dual | rate (exp) | rate (dec) | pass antibody | pass ppi | pass interface | clusters af3dual | stable af3dual | clusters interface | stable interface | distinct clusters | cluster diversity | GPU-h (eval) | clusters/GPU-h af3dual | clusters/GPU-h interface | verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| P12 | ADI-98218_seed_10086 | 1000 | 1000 | 0 | 0 | 0.00% | 0.00% | 8 | 3 | 1 | 0 | 0 | 1 | 0 | 1 | 0.001 | 0.497 | 0.0000 | 2.0125 | hold_no_stable_family |
| P123 | h-NbBCII10 | 2000 | 2000 | 0 | 0 | 0.00% | 0.00% | 2 | 1 | 1 | 0 | 0 | 1 | 0 | 1 | 0.001 | 5.900 | 0.0000 | 0.1695 | hold_no_stable_family |

### 3.1 各 arm（候选组）对比表

| mode | arm | attempts | scored | missing | pass af3dual | rate (exp) | rate (dec) | pass antibody | pass ppi | pass interface | clusters af3dual | stable af3dual | clusters interface | stable interface | distinct clusters | GPU-h (eval) | clusters/GPU-h af3dual | clusters/GPU-h interface | verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| P12 | seed_44_rep0 | 1000 | 1000 | 0 | 0 | 0.00% | 0.00% | 8 | 3 | 1 | 0 | 0 | 1 | 0 | 1 | 0.497 | 0.0000 | 2.0125 | informational |
| P123 | seed_43_rep0 | 1000 | 1000 | 0 | 0 | 0.00% | 0.00% | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 2.924 | 0.0000 | 0.0000 | informational |
| P123 | seed_45_rep4 | 1000 | 1000 | 0 | 0 | 0.00% | 0.00% | 1 | 1 | 1 | 0 | 0 | 1 | 0 | 1 | 2.976 | 0.0000 | 0.3360 | informational |

各判据拆解（长表；`n_scored` 为对应判据已计算设计数；含 mode 行与 arm 行）：

| scope | mode | arm | criterion | attempts | scored | pass | rate (exp) | rate (dec) | passer clusters | stable families | max passer cluster | clusters/GPU-h |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| mode | P12 | ALL | af3dual | 1000 | 1000 | 0 | 0.00% | 0.00% | 0 | 0 | 0 | 0.0000 |
| mode | P12 | ALL | antibody | 1000 | 1000 | 8 | 0.80% | 0.80% | 1 | 1 | 8 | 2.0125 |
| mode | P12 | ALL | ppi | 1000 | 1000 | 3 | 0.30% | 0.30% | 1 | 1 | 3 | 2.0125 |
| mode | P12 | ALL | interface | 1000 | 1000 | 1 | 0.10% | 0.10% | 1 | 0 | 1 | 2.0125 |
| mode | P123 | ALL | af3dual | 2000 | 2000 | 0 | 0.00% | 0.00% | 0 | 0 | 0 | 0.0000 |
| mode | P123 | ALL | antibody | 2000 | 2000 | 2 | 0.10% | 0.10% | 1 | 0 | 2 | 0.1695 |
| mode | P123 | ALL | ppi | 2000 | 2000 | 1 | 0.05% | 0.05% | 1 | 0 | 1 | 0.1695 |
| mode | P123 | ALL | interface | 2000 | 2000 | 1 | 0.05% | 0.05% | 1 | 0 | 1 | 0.1695 |
| arm | P12 | seed_44_rep0 | af3dual | 1000 | 1000 | 0 | 0.00% | 0.00% | 0 | 0 | 0 | 0.0000 |
| arm | P12 | seed_44_rep0 | antibody | 1000 | 1000 | 8 | 0.80% | 0.80% | 1 | 1 | 8 | 2.0125 |
| arm | P12 | seed_44_rep0 | ppi | 1000 | 1000 | 3 | 0.30% | 0.30% | 1 | 1 | 3 | 2.0125 |
| arm | P12 | seed_44_rep0 | interface | 1000 | 1000 | 1 | 0.10% | 0.10% | 1 | 0 | 1 | 2.0125 |
| arm | P123 | seed_43_rep0 | af3dual | 1000 | 1000 | 0 | 0.00% | 0.00% | 0 | 0 | 0 | 0.0000 |
| arm | P123 | seed_43_rep0 | antibody | 1000 | 1000 | 1 | 0.10% | 0.10% | 1 | 0 | 1 | 0.3420 |
| arm | P123 | seed_43_rep0 | ppi | 1000 | 1000 | 0 | 0.00% | 0.00% | 0 | 0 | 0 | 0.0000 |
| arm | P123 | seed_43_rep0 | interface | 1000 | 1000 | 0 | 0.00% | 0.00% | 0 | 0 | 0 | 0.0000 |
| arm | P123 | seed_45_rep4 | af3dual | 1000 | 1000 | 0 | 0.00% | 0.00% | 0 | 0 | 0 | 0.0000 |
| arm | P123 | seed_45_rep4 | antibody | 1000 | 1000 | 1 | 0.10% | 0.10% | 1 | 0 | 1 | 0.3360 |
| arm | P123 | seed_45_rep4 | ppi | 1000 | 1000 | 1 | 0.10% | 0.10% | 1 | 0 | 1 | 0.3360 |
| arm | P123 | seed_45_rep4 | interface | 1000 | 1000 | 1 | 0.10% | 0.10% | 1 | 0 | 1 | 0.3360 |

## 4. 直接回答

### 4.1 哪个 mode 的通过者更多 / 更多样？

* **AF3 双阈值 v1 (primary)**：`P12: 0 通过 / 0 簇 / 0 稳定家族（最大簇 0）；P123: 0 通过 / 0 簇 / 0 稳定家族（最大簇 0）` → raw 通过数更多：**持平**；稳定家族（≥3 设计）更多：**持平**。
* **antibody.pass (cd3vhh-antibody-v1)**：`P12: 8 通过 / 1 簇 / 1 稳定家族（最大簇 8）；P123: 2 通过 / 1 簇 / 0 稳定家族（最大簇 2）` → raw 通过数更多：**P12**；稳定家族（≥3 设计）更多：**P12**。
* **ppi.pass (RFD4 ppi 判据)**：`P12: 3 通过 / 1 簇 / 1 稳定家族（最大簇 3）；P123: 1 通过 / 1 簇 / 0 稳定家族（最大簇 1）` → raw 通过数更多：**P12**；稳定家族（≥3 设计）更多：**P12**。
* **interface = antibody.pass ∧ ppi.pass**：`P12: 1 通过 / 1 簇 / 0 稳定家族（最大簇 1）；P123: 1 通过 / 1 簇 / 0 稳定家族（最大簇 1）` → raw 通过数更多：**持平**；稳定家族（≥3 设计）更多：**持平**。

* **结论（决策判据 = `interface`，按 af3dual → interface → antibody → ppi 顺序取首个有通过者的判据）**：
  * P12（1 个 arm 合并）：1 通过 / 1 个通过簇 / 0 个稳定家族（≥3 设计），簇内最大通过数 1；verdict=`hold_no_stable_family`。
  * P123（2 个 arm 合并）：1 通过 / 1 个通过簇 / 0 个稳定家族（≥3 设计），簇内最大通过数 1；verdict=`hold_no_stable_family`。
  * 两 mode 的通过簇数持平（均为 1），但稳定家族数/最大簇/raw 通过数仍有差异（见上）；verdict 判定依据见 4.6，单位算力见 4.3。

### 4.2 各候选 arm 对比（mode 内候选组）

> arm 是 mode 内的候选组（P12: `seed_44_rep0`；P123: `seed_43_rep0`、`seed_45_rep4`），各 arm 独立评估；本 plan 各 arm：P12/seed_44_rep0（1000 设计 = 5 个 seed 任务 × 200 reps）；P123/seed_43_rep0（1000 设计 = 5 个 seed 任务 × 200 reps）；P123/seed_45_rep4（1000 设计 = 5 个 seed 任务 × 200 reps）。arm 行只作明细（`verdict=informational`），mode 级判定在 4.6。

* **AF3 双阈值 v1 (primary)**：`P12/seed_44_rep0: 0 通过 / 0 簇 / 0 稳定家族（最大簇 0）；P123/seed_43_rep0: 0 通过 / 0 簇 / 0 稳定家族（最大簇 0）；P123/seed_45_rep4: 0 通过 / 0 簇 / 0 稳定家族（最大簇 0）`。
  * P123 内 arm 对比：raw 通过数更多：**持平**；稳定家族更多：**持平**。
* **antibody.pass (cd3vhh-antibody-v1)**：`P12/seed_44_rep0: 8 通过 / 1 簇 / 1 稳定家族（最大簇 8）；P123/seed_43_rep0: 1 通过 / 1 簇 / 0 稳定家族（最大簇 1）；P123/seed_45_rep4: 1 通过 / 1 簇 / 0 稳定家族（最大簇 1）`。
  * P123 内 arm 对比：raw 通过数更多：**持平**；稳定家族更多：**持平**。
* **ppi.pass (RFD4 ppi 判据)**：`P12/seed_44_rep0: 3 通过 / 1 簇 / 1 稳定家族（最大簇 3）；P123/seed_43_rep0: 0 通过 / 0 簇 / 0 稳定家族（最大簇 0）；P123/seed_45_rep4: 1 通过 / 1 簇 / 0 稳定家族（最大簇 1）`。
  * P123 内 arm 对比：raw 通过数更多：**P123/seed_45_rep4**；稳定家族更多：**持平**。
* **interface = antibody.pass ∧ ppi.pass**：`P12/seed_44_rep0: 1 通过 / 1 簇 / 0 稳定家族（最大簇 1）；P123/seed_43_rep0: 0 通过 / 0 簇 / 0 稳定家族（最大簇 0）；P123/seed_45_rep4: 1 通过 / 1 簇 / 0 稳定家族（最大簇 1）`。
  * P123 内 arm 对比：raw 通过数更多：**P123/seed_45_rep4**；稳定家族更多：**持平**。

* **各 arm AF3 missing**：P12/seed_44_rep0 0/1000（scored 1000）；P123/seed_43_rep0 0/1000（scored 1000）；P123/seed_45_rep4 0/1000（scored 1000）。
* 注意：同一 mode 的多个 arm 是该 mode 同一 framework 下的候选组（不同 seed 任务集合），不是独立 mode；它们合并为该 mode 的 mode 级数字后再与另一 mode 比较。

### 4.3 单位算力（eval GPU-h）产出：哪个 mode / arm 更高效？

| scope | mode | arm | criterion | pass | GPU-h (eval) | raw pass / GPU-h | passer clusters | clusters / GPU-h |
|---|---|---|---|---|---|---|---|---|
| mode | P12 | ALL | af3dual | 0 | 0.497 | 0.000 | 0 | 0.0000 |
| mode | P12 | ALL | antibody | 8 | 0.497 | 16.100 | 1 | 2.0125 |
| mode | P12 | ALL | ppi | 3 | 0.497 | 6.037 | 1 | 2.0125 |
| mode | P12 | ALL | interface | 1 | 0.497 | 2.012 | 1 | 2.0125 |
| mode | P123 | ALL | af3dual | 0 | 5.900 | 0.000 | 0 | 0.0000 |
| mode | P123 | ALL | antibody | 2 | 5.900 | 0.339 | 1 | 0.1695 |
| mode | P123 | ALL | ppi | 1 | 5.900 | 0.169 | 1 | 0.1695 |
| mode | P123 | ALL | interface | 1 | 5.900 | 0.169 | 1 | 0.1695 |
| arm | P12 | seed_44_rep0 | af3dual | 0 | 0.497 | 0.000 | 0 | 0.0000 |
| arm | P12 | seed_44_rep0 | antibody | 8 | 0.497 | 16.100 | 1 | 2.0125 |
| arm | P12 | seed_44_rep0 | ppi | 3 | 0.497 | 6.037 | 1 | 2.0125 |
| arm | P12 | seed_44_rep0 | interface | 1 | 0.497 | 2.012 | 1 | 2.0125 |
| arm | P123 | seed_43_rep0 | af3dual | 0 | 2.924 | 0.000 | 0 | 0.0000 |
| arm | P123 | seed_43_rep0 | antibody | 1 | 2.924 | 0.342 | 1 | 0.3420 |
| arm | P123 | seed_43_rep0 | ppi | 0 | 2.924 | 0.000 | 0 | 0.0000 |
| arm | P123 | seed_43_rep0 | interface | 0 | 2.924 | 0.000 | 0 | 0.0000 |
| arm | P123 | seed_45_rep4 | af3dual | 0 | 2.976 | 0.000 | 0 | 0.0000 |
| arm | P123 | seed_45_rep4 | antibody | 1 | 2.976 | 0.336 | 1 | 0.3360 |
| arm | P123 | seed_45_rep4 | ppi | 1 | 2.976 | 0.336 | 1 | 0.3360 |
| arm | P123 | seed_45_rep4 | interface | 1 | 2.976 | 0.336 | 1 | 0.3360 |

* mode 级 af3dual：P12: 0 通过/0.000 通过·GPU-h⁻¹、0 簇/0.0000 簇·GPU-h⁻¹；P123: 0 通过/0.000 通过·GPU-h⁻¹、0 簇/0.0000 簇·GPU-h⁻¹ → 单位算力更高：**P12**。
* mode 级 antibody：P12: 8 通过/16.100 通过·GPU-h⁻¹、1 簇/2.0125 簇·GPU-h⁻¹；P123: 2 通过/0.339 通过·GPU-h⁻¹、1 簇/0.1695 簇·GPU-h⁻¹ → 单位算力更高：**P12**。
* mode 级 ppi：P12: 3 通过/6.037 通过·GPU-h⁻¹、1 簇/2.0125 簇·GPU-h⁻¹；P123: 1 通过/0.169 通过·GPU-h⁻¹、1 簇/0.1695 簇·GPU-h⁻¹ → 单位算力更高：**P12**。
* mode 级 interface：P12: 1 通过/2.012 通过·GPU-h⁻¹、1 簇/2.0125 簇·GPU-h⁻¹；P123: 1 通过/0.169 通过·GPU-h⁻¹、1 簇/0.1695 簇·GPU-h⁻¹ → 单位算力更高：**P12**。

* arm 级 af3dual：P12/seed_44_rep0: 0 通过/0.000 通过·GPU-h⁻¹、0 簇/0.0000 簇·GPU-h⁻¹；P123/seed_43_rep0: 0 通过/0.000 通过·GPU-h⁻¹、0 簇/0.0000 簇·GPU-h⁻¹；P123/seed_45_rep4: 0 通过/0.000 通过·GPU-h⁻¹、0 簇/0.0000 簇·GPU-h⁻¹ → 单位算力更高：**P12/seed_44_rep0**。
* arm 级 antibody：P12/seed_44_rep0: 8 通过/16.100 通过·GPU-h⁻¹、1 簇/2.0125 簇·GPU-h⁻¹；P123/seed_43_rep0: 1 通过/0.342 通过·GPU-h⁻¹、1 簇/0.3420 簇·GPU-h⁻¹；P123/seed_45_rep4: 1 通过/0.336 通过·GPU-h⁻¹、1 簇/0.3360 簇·GPU-h⁻¹ → 单位算力更高：**P12/seed_44_rep0**。
* arm 级 ppi：P12/seed_44_rep0: 3 通过/6.037 通过·GPU-h⁻¹、1 簇/2.0125 簇·GPU-h⁻¹；P123/seed_43_rep0: 0 通过/0.000 通过·GPU-h⁻¹、0 簇/0.0000 簇·GPU-h⁻¹；P123/seed_45_rep4: 1 通过/0.336 通过·GPU-h⁻¹、1 簇/0.3360 簇·GPU-h⁻¹ → 单位算力更高：**P12/seed_44_rep0**。
* arm 级 interface：P12/seed_44_rep0: 1 通过/2.012 通过·GPU-h⁻¹、1 簇/2.0125 簇·GPU-h⁻¹；P123/seed_43_rep0: 0 通过/0.000 通过·GPU-h⁻¹、0 簇/0.0000 簇·GPU-h⁻¹；P123/seed_45_rep4: 1 通过/0.336 通过·GPU-h⁻¹、1 簇/0.3360 簇·GPU-h⁻¹ → 单位算力更高：**P12/seed_44_rep0**。

> 口径：`gpu_hours_eval` 仅为事后 AF3 评估耗时（新状态文件 `_logs/run_status_<MODE>_<ARM>_job*.tsv` 的 `elapsed_seconds` 之和，按 arm 求和再按 mode 求和，1 卡 × 秒），不含 `4_expend_generate_p6000` 生成算力。各 mode 设计数：P12 1000；P123 2000；各 arm 设计数：P12/seed_44_rep0 1000；P123/seed_43_rep0 1000；P123/seed_45_rep4 1000。因此 `clusters/GPU-h` 与 raw pass/GPU-h 是比绝对数更公平的效率口径；arm 间因各 1000 设计且 GPU-h 独立计量而可直接比较。

### 4.4 每个 mode 与每个 arm 的最佳簇（TM0.95 子簇）

| scope | mode | arm | criterion | best cluster | cluster members | pass af3dual | pass antibody | pass ppi | pass interface | best design | best ipae | best pAE | TM0.95 subclusters (passers) | TM0.95 subcluster ids (passers) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| mode | P12 | ALL | interface | 0 | 1000 | 0 | 8 | 3 | 1 | design_P12_ADI-98218_seed_10086_seed_44_rep0_s54_rep046 | 1.425 | 6.358 | 1 | 8 |
| mode | P123 | ALL | interface | 0 | 2000 | 0 | 2 | 1 | 1 | design_P123_h-NbBCII10_seed_45_rep4_s51_rep002 | 1.185 | 5.465 | 1 | 5 |
| arm | P12 | seed_44_rep0 | interface | 0 | 1000 | 0 | 8 | 3 | 1 | design_P12_ADI-98218_seed_10086_seed_44_rep0_s54_rep046 | 1.425 | 6.358 | 1 | 8 |
| arm | P123 | seed_43_rep0 | interface | 0 | 1000 | 0 | 1 | 0 | 0 | design_P123_h-NbBCII10_seed_43_rep0_s47_rep138 | 1.335 | 5.764 | 0 |  |
| arm | P123 | seed_45_rep4 | interface | 0 | 1000 | 0 | 1 | 1 | 1 | design_P123_h-NbBCII10_seed_45_rep4_s51_rep002 | 1.185 | 5.465 | 1 | 5 |

完整排序（每个 mode 与每个 arm 前 20 个通过簇）见 `mode_top_clusters.tsv`；`scope=mode` 行是该 mode 合并全部 arm 后的簇；`scope=arm` 行是候选 arm 的簇；`is_best=1` 即对应组的最佳簇。最深阈值 TM0.95 的子簇用于在单一家族内拆出多个局部优化起点（阶段 4 交接）。

### 4.5 AF3 双阈值 v1 的分辨力与失败模式

* 两 mode 的 AF3 dual v1 原始通过数合计为 **0**：`pAE < 5` 且 `pLDDT > 90` 且 `min_ipae_coi <= 2` 在本轮数据上零通过，**v1 口径当前无分辨力**，不能单独用它区分 P12 / P123 或 arm。决策判据会自动回退到 interface/antibody/ppi（若存在通过者）。

* **P12**（合并）：`overall_pae` 中位 15.93 A（min 5.62 / max 17.45），`overall_plddt` 中位 81.59（max 89.58），`min_ipae_coi` 中位 20.99 A（min 1.22）；单项通过：pAE<5 0、pLDDT>90 0、ipae<=2 15，三项同时 0。
* **P123**（合并）：`overall_pae` 中位 16.09 A（min 5.46 / max 17.47），`overall_plddt` 中位 81.77（max 90.70），`min_ipae_coi` 中位 21.34 A（min 1.19）；单项通过：pAE<5 0、pLDDT>90 1、ipae<=2 4，三项同时 0。
* **P12/seed_44_rep0**：pAE 中位 15.93 A（min 5.62），pLDDT 中位 81.59（max 89.58），min_ipae_coi 中位 20.99 A；三项同时通过 0（pAE<5 0、pLDDT>90 0、ipae<=2 15）。
* **P123/seed_43_rep0**：pAE 中位 16.09 A（min 5.76），pLDDT 中位 81.74（max 89.08），min_ipae_coi 中位 21.25 A；三项同时通过 0（pAE<5 0、pLDDT>90 0、ipae<=2 2）。
* **P123/seed_45_rep4**：pAE 中位 16.10 A（min 5.46），pLDDT 中位 81.79（max 90.70），min_ipae_coi 中位 21.41 A；三项同时通过 0（pAE<5 0、pLDDT>90 1、ipae<=2 2）。

### 4.6 每个 mode 的判定（arm 行不作判定）

判定规则（两 mode 专用；完整规则常量见 JSON `verdict_rule`）：

1. `n_attempts < 10` → `hold_underpowered`（统计功效不足，不得据此淘汰）。
2. 主阈值聚类失败 → `hold_clustering_failed`。
3. 决策判据 tag 依次取 `af3dual` → `interface` → `antibody` → `ppi` 中第一个在任一 mode 有通过者的；若全部为 0 → `hold_no_passers`（无通过者可比）。
4. 若没有任何 mode 形成 stable family（决策判据下 TM 主阈值簇内通过设计 ≥ 3）→ `hold_no_stable_family`。
5. 否则：决策判据下没有 stable family（而另一 mode 有）→ `eliminate`；`passing clusters / attempt < 最佳 mode 的 1/3` → `eliminate`；其余 → `keep`。

| mode | arms | attempts | decision tag | pass (decision) | stable families | clusters/attempt | clusters/GPU-h | verdict | reasons |
|---|---|---|---|---|---|---|---|---|---|
| P12 | 1 | 1000 | interface | 1 | 0 | 0.0010 | 2.0125 | hold_no_stable_family | 存在 interface 通过者，但没有任何 mode 形成 stable family（TM 主阈值簇内通过设计 >= 3）；raw 计数仅作描述，不作淘汰依据 |
| P123 | 2 | 2000 | interface | 1 | 0 | 0.0005 | 0.1695 | hold_no_stable_family | 存在 interface 通过者，但没有任何 mode 形成 stable family（TM 主阈值簇内通过设计 >= 3）；raw 计数仅作描述，不作淘汰依据 |

> `verdict` 是两 mode 之间的相对判定（mode 行 = 全部 arm 合并），不是对绝对质量的背书；`hold_*` 表示数据不足以做淘汰/保留决策，应补数据或人工复核，而不是“通过”。arm 行与 batch 行的 `verdict` 固定为 `informational`；P123 两个候选 arm 的优劣见 4.2 / 4.3，由阶段 4 决策时参考，不改变 mode 级判定。

## 5. 分 seed 任务明细（scope=batch，含 arm）

| mode | arm | batch | seed | attempts | scored | missing | pass af3dual | pass antibody | pass ppi | pass interface | clusters af3dual | clusters interface | max interface cluster | clusters/GPU-h interface | GPU-h (eval) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| P12 | seed_44_rep0 | seed_53 | 53 | 200 | 200 | 0 | 0 | 3 | 1 | 0 | 0 | 0 | 0 | 0.0000 | 0.099 |
| P12 | seed_44_rep0 | seed_54 | 54 | 200 | 200 | 0 | 0 | 3 | 1 | 1 | 0 | 1 | 1 | 10.0604 | 0.099 |
| P12 | seed_44_rep0 | seed_55 | 55 | 200 | 200 | 0 | 0 | 1 | 1 | 0 | 0 | 0 | 0 | 0.0000 | 0.099 |
| P12 | seed_44_rep0 | seed_56 | 56 | 200 | 200 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 0 | 0.0000 | 0.099 |
| P12 | seed_44_rep0 | seed_57 | 57 | 200 | 200 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0000 | 0.099 |
| P123 | seed_43_rep0 | seed_43 | 43 | 200 | 200 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0000 | 0.585 |
| P123 | seed_43_rep0 | seed_44 | 44 | 200 | 200 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0000 | 0.585 |
| P123 | seed_43_rep0 | seed_45 | 45 | 200 | 200 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 0 | 0.0000 | 0.585 |
| P123 | seed_43_rep0 | seed_46 | 46 | 200 | 200 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0000 | 0.585 |
| P123 | seed_43_rep0 | seed_47 | 47 | 200 | 200 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0000 | 0.585 |
| P123 | seed_45_rep4 | seed_48 | 48 | 200 | 200 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0000 | 0.595 |
| P123 | seed_45_rep4 | seed_49 | 49 | 200 | 200 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0000 | 0.595 |
| P123 | seed_45_rep4 | seed_50 | 50 | 200 | 200 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0000 | 0.595 |
| P123 | seed_45_rep4 | seed_51 | 51 | 200 | 200 | 0 | 0 | 1 | 1 | 1 | 0 | 1 | 1 | 1.6798 | 0.595 |
| P123 | seed_45_rep4 | seed_52 | 52 | 200 | 200 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0000 | 0.595 |

> batch 行 GPU-h 按 `arm 总 GPU-h × (batch 设计数 / arm 设计数)` 线性分摊；P12/seed_44_rep0 为 5 个 seed 任务（seed_53..seed_57，各 200 reps）；P123/seed_43_rep0 为 5 个 seed 任务（seed_43..seed_47，各 200 reps）；P123/seed_45_rep4 为 5 个 seed 任务（seed_48..seed_52，各 200 reps）。batch 行只作明细，`verdict=informational`。

## 6. 方法、口径与限制

* **聚类**：`rfproteina.inference_utils.foldseek.cluster_structures(pool, tm_threshold=TM, alignment_type=1, threads=32, timeout=3600s)`，对全池 3000 条 designed chain（`chain_of_interest=H_1`，单域 VHH，不含 CD3 靶链；来自 3 个 arm）**一次全池聚类**；阈值：0.5, 0.7, 0.8, 0.95（primary 0.5）。簇号全局唯一，跨 mode / 跨 arm 直接可比；按 mode 或按 arm 分别聚类会人为制造“每家 1 簇”的假多样性。
* **工具版本**：foldseek `11.b853a93`（plan pin `11.b853a93`，一致），exec `/data1/lxg/miniconda3/envs/rfd4_py312/bin/foldseek`；rfproteina `0.0.3`；python `3.12.16`；pandas `2.3.3`；numpy `2.5.5`。
* **GPU-h 口径**：仅统计事后 AF3 评估：`_logs/run_status_<MODE>_<ARM>_job*.tsv`（header 含 `mode`/`arm`/`elapsed_seconds`）的 `elapsed_seconds` 之和，先按 arm 求和、再按 mode 求和（每分片独占 1 卡）；本报告合计 6.397 GPU-h（按 mode：P12 0.4969；P123 5.9；按 arm：P12/seed_44_rep0 0.4969；P123/seed_43_rep0 2.9236；P123/seed_45_rep4 2.9764）。兼容旧命名 `run_status_<MODE>_job*.tsv`（仅单 arm mode 可归属）与带 mode/arm 列的 `run_status_job*.tsv`；无法归属的多 arm 旧日志会被忽略并告警（不猜测、不跨 arm 分摊）。不含生成算力，也不含旧服务器成本。
* **设计分母**：各 arm manifest 行数之和（P12 1000（1000×seed_44_rep0）；P123 2000（1000×seed_43_rep0 + 1000×seed_45_rep4），合计 3000），`n_designs_equals_expected=yes`。指标表行缺失的设计按 `missing` 计入分母，不当作 fail，也不进入 chain 池/聚类。`design_id` 含 arm，跨 arm 唯一（`design_ids_unique`）。
* **指标来源**：每个 arm 优先 `evaluation/<mode>/<framework>/<arm>/evaluation_metrics/per_example_metrics.csv`，缺失时回退 `reports/<mode>/<framework>/<arm>/per_design_wide.csv`；实际来源见 2.2 表 `metrics source` 与 JSON `arms.<mode>/<arm>.metrics_csv`。
* **chain 池**：`reports/modes/mode_chains/pool`（`<design_id>_chain.cif`，优先软链到 `designed_chain_path`，失败回退复制；design_id 含 mode+arm，跨 arm 不重名）。簇号缓存位于 `mode_chains/cluster_maps/`。
* **与单 arm / 单 mode 聚类的区别**：`per_example_metrics.csv` / `per_design_wide.csv` 里可能已有各 arm 单独聚类写出的 `foldseek_cluster_id`；那是按 arm 各自聚类的结果，**不可跨 arm / 跨 mode 比较**。本报告 `mode_designs.tsv` 的 `cluster_id` / `cluster_id_tm*` 与所有摘要统计均来自跨 arm 统一池聚类。
* **arm 语义**：arm 是 mode 内的候选组（本 plan：P12: `seed_44_rep0`；P123: `seed_43_rep0`、`seed_45_rep4`；同 mode 各 arm 对应不同 seed 任务集合），不是独立 framework，也不是独立 mode。mode 级通过/多样性/效率均先把同 mode 各 arm 合并再计算；arm 级数字仅作候选组对比与阶段 4 选点参考（`verdict=informational`）。
* **判据不可变**：`cd3vhh-af3dual-v1` 已冻结；若要收紧/放宽（如 pAE<4 严格版），须新建 v2，并保留 v1 的历史判定。
* **样本独立性**：各 arm 的 seed 任务数为 P12/seed_44_rep0（1000 设计 = 5 个 seed 任务 × 200 reps）；P123/seed_43_rep0（1000 设计 = 5 个 seed 任务 × 200 reps）；P123/seed_45_rep4（1000 设计 = 5 个 seed 任务 × 200 reps）；同一 seed 任务内的 rep 是同一 seed 的重复采样，彼此非完全独立。各 mode 的 seed 任务数：P12 5 个（1 个 arm）；P123 10 个（2 个 arm）；`stable family`（≥3 设计）只说明簇内重复出现，不等价于统计独立重复。
* **账本**：p6000 在旧 `0_campaign_ledger` 体系之外；本报告未读取/写入账本，也不产出 `framework_registration_proposal`。若需入库，属于后续协调者决策，不在本阶段范围。

产物清单：`mode_comparison.csv`、`mode_comparison.md`、`mode_comparison.json`、`mode_designs.tsv`、`mode_passers.tsv`、`mode_top_clusters.tsv`（均在 `reports/modes`）。

