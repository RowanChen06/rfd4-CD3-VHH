# CD3-VHH 父本 / 子代筛选与序列同一性台账

**范围**：12 个父本（阶段 5 `cd3vhh-antibody-v1` 通过者）× 各 36 个子代 = 432 个子代；子代筛选结论取自阶段 6 的 keep 判定。
**一句话结论**：12 个父本只有 **10 种序列**（p151≡p481、p365≡p194）；432 个子代中 **288 个通过筛选**，其中 **108 个序列与父本完全相同、180 个有变化**，变化全部位于 CDR。

## 〇、口径与数据来源

| 项 | 说明 |
|---|---|
| 路径基准 | 全文路径均相对于 `CD3-VHH/`（即 `d:/OO/H200/CD3-VHH/`）|
| 父本清单与路径 | `6_refine_eval/parents.tsv` 的 `cif_path` 列 |
| 子代路径 | `6_refine_eval/reports/offspring_vs_parent.csv` 的 `child_cif_path` 列 |
| 序列提取 | CIF `_entity_poly` 中的 **chain H**（重设计 VHH 链），全长 118 aa；12 个父本序列的 sha256 与 `5_evaluation_aggregation/inputs/P12/ADI-98218/_manifest.tsv` 的 `sequence_sha256` 12/12 一致 |
| 序列比对 | 逐位比较，允许不等长对齐；实测 432 个子代与父本等长，无插入缺失 |
| 筛选口径 | `offspring_vs_parent.csv` 的 `keep = 1`，即阈值判定 `keep_ipae / keep_rmsd / keep_pass_flip / keep_hbond / keep_saltbridge / keep_pistack` 全部通过 |
| CDR 划分 | 与 `0_campaign_ledger` 同一套锚点算法（CDR1 25–32、CDR2 50–59、CDR3 95–106，1-based）|
| 明细数据 | `reports/seq_identity_audit/`：`sequences.tsv`、`child_vs_parent.tsv`、`parent_pairs.tsv`、`region_analysis.json` |

目录：

- [一、12 个父本及其相对路径](#一12-个父本及其相对路径)
- [二、父本之间的序列关系](#二父本之间的序列关系)：2.1 相同分组 / 2.2 差异矩阵 / 2.3 CDR 组成 / 2.4 逐对差异明细
- [三、逐父本子代台账](#三逐父本子代台账)：12 个小节，每节含全部 36 个子代路径 + 筛选结果 + 三张序列清单
- [四、跨父本的“同分子”情形](#四跨父本的同分子情形)
- [五、汇总数字](#五汇总数字)
- [附录 A：10 种父本序列](#附录-a10-种父本序列chain-h118-aa) / [附录 B：复现方式](#附录-b复现方式)

## 一、12 个父本及其相对路径

| # | 父本 | design_id | rep | batch | 长度 | 序列组 | 通过筛选子代 | 相对路径 |
|---:|---|---|---:|---|---:|---|---:|---|
| 1 | **p151** | `design_P12_ADI-98218_rep151` | 151 | b02 | 118 | G1 | 14/36 | `4_expend_generate/scale/P12/ADI-98218/batch02_seed46/inference_samples/CD3__ADI-98218__P12_rep151/CD3__ADI-98218__P12_rep151_generated.cif` |
| 2 | **p481** | `design_P12_ADI-98218_rep481` | 481 | b05 | 118 | G1 | 13/36 | `4_expend_generate/scale/P12/ADI-98218/batch05_seed58/inference_samples/CD3__ADI-98218__P12_rep481/CD3__ADI-98218__P12_rep481_generated.cif` |
| 3 | **p412** | `design_P12_ADI-98218_rep412` | 412 | b05 | 118 | G2 | 31/36 | `4_expend_generate/scale/P12/ADI-98218/batch05_seed58/inference_samples/CD3__ADI-98218__P12_rep412/CD3__ADI-98218__P12_rep412_generated.cif` |
| 4 | **p116** | `design_P12_ADI-98218_rep116` | 116 | b02 | 118 | G3 | 6/36 | `4_expend_generate/scale/P12/ADI-98218/batch02_seed46/inference_samples/CD3__ADI-98218__P12_rep116/CD3__ADI-98218__P12_rep116_generated.cif` |
| 5 | **p017** | `design_P12_ADI-98218_rep017` | 17 | b01 | 118 | G4 | 33/36 | `4_expend_generate/scale/P12/ADI-98218/batch01_seed42/inference_samples/CD3__ADI-98218__P12_rep17/CD3__ADI-98218__P12_rep17_generated.cif` |
| 6 | **p365** | `design_P12_ADI-98218_rep365` | 365 | b04 | 118 | G5 | 21/36 | `4_expend_generate/scale/P12/ADI-98218/batch04_seed54/inference_samples/CD3__ADI-98218__P12_rep365/CD3__ADI-98218__P12_rep365_generated.cif` |
| 7 | **p445** | `design_P12_ADI-98218_rep445` | 445 | b05 | 118 | G6 | 23/36 | `4_expend_generate/scale/P12/ADI-98218/batch05_seed58/inference_samples/CD3__ADI-98218__P12_rep445/CD3__ADI-98218__P12_rep445_generated.cif` |
| 8 | **p194** | `design_P12_ADI-98218_rep194` | 194 | b02 | 118 | G5 | 29/36 | `4_expend_generate/scale/P12/ADI-98218/batch02_seed46/inference_samples/CD3__ADI-98218__P12_rep194/CD3__ADI-98218__P12_rep194_generated.cif` |
| 9 | **p496** | `design_P12_ADI-98218_rep496` | 496 | b05 | 118 | G7 | 36/36 | `4_expend_generate/scale/P12/ADI-98218/batch05_seed58/inference_samples/CD3__ADI-98218__P12_rep496/CD3__ADI-98218__P12_rep496_generated.cif` |
| 10 | **p358** | `design_P12_ADI-98218_rep358` | 358 | b04 | 118 | G8 | 15/36 | `4_expend_generate/scale/P12/ADI-98218/batch04_seed54/inference_samples/CD3__ADI-98218__P12_rep358/CD3__ADI-98218__P12_rep358_generated.cif` |
| 11 | **p467** | `design_P12_ADI-98218_rep467` | 467 | b05 | 118 | G9 | 34/36 | `4_expend_generate/scale/P12/ADI-98218/batch05_seed58/inference_samples/CD3__ADI-98218__P12_rep467/CD3__ADI-98218__P12_rep467_generated.cif` |
| 12 | **p124** | `design_P12_ADI-98218_rep124` | 124 | b02 | 118 | G10 | 33/36 | `4_expend_generate/scale/P12/ADI-98218/batch02_seed46/inference_samples/CD3__ADI-98218__P12_rep124/CD3__ADI-98218__P12_rep124_generated.cif` |

同一父本的 36 个子代都放在固定目录下，命名规律为：

```
6_refine_eval/refine_output/<design_id>/<f015|f025|f035>/inference_samples/<子代ID>/<子代ID>_generated.cif
子代ID = <design_id>__<ftag>_rep<0-11>
```

## 二、父本之间的序列关系

### 2.1 相同序列分组

| 序列组 | 成员 | 说明 |
|---|---|---|
| G1 | `p151` / `p481` | **序列完全相同**（118/118） |
| G2 | `p412` | 独立序列，与其余父本均不同 |
| G3 | `p116` | 独立序列，与其余父本均不同 |
| G4 | `p017` | 独立序列，与其余父本均不同 |
| G5 | `p365` / `p194` | **序列完全相同**（118/118） |
| G6 | `p445` | 独立序列，与其余父本均不同 |
| G7 | `p496` | 独立序列，与其余父本均不同 |
| G8 | `p358` | 独立序列，与其余父本均不同 |
| G9 | `p467` | 独立序列，与其余父本均不同 |
| G10 | `p124` | 独立序列，与其余父本均不同 |

66 个父本对中 **2 对完全相同、64 对不同**；不同者差异 2–10 个残基。差异位点只涉及 11 个位置：**28、31（CDR1）、56（CDR2）、98–105（CDR3）**，框架区在所有父本间零差异。

### 2.2 两两差异矩阵（数值 = 差异残基数，0 = 序列相同）

| | p151 | p481 | p412 | p116 | p017 | p365 | p445 | p194 | p496 | p358 | p467 | p124 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **p151** | 0 | 0 | 3 | 8 | 2 | 9 | 3 | 9 | 3 | 10 | 8 | 5 |
| **p481** | 0 | 0 | 3 | 8 | 2 | 9 | 3 | 9 | 3 | 10 | 8 | 5 |
| **p412** | 3 | 3 | 0 | 9 | 3 | 8 | 6 | 8 | 4 | 9 | 9 | 6 |
| **p116** | 8 | 8 | 9 | 0 | 9 | 2 | 6 | 2 | 7 | 2 | 3 | 8 |
| **p017** | 2 | 2 | 3 | 9 | 0 | 8 | 5 | 8 | 3 | 9 | 9 | 5 |
| **p365** | 9 | 9 | 8 | 2 | 8 | 0 | 7 | 0 | 6 | 2 | 5 | 7 |
| **p445** | 3 | 3 | 6 | 6 | 5 | 7 | 0 | 7 | 2 | 8 | 8 | 2 |
| **p194** | 9 | 9 | 8 | 2 | 8 | 0 | 7 | 0 | 6 | 2 | 5 | 7 |
| **p496** | 3 | 3 | 4 | 7 | 3 | 6 | 2 | 6 | 0 | 7 | 9 | 2 |
| **p358** | 10 | 10 | 9 | 2 | 9 | 2 | 8 | 2 | 7 | 0 | 3 | 6 |
| **p467** | 8 | 8 | 9 | 3 | 9 | 5 | 8 | 5 | 9 | 3 | 0 | 8 |
| **p124** | 5 | 5 | 6 | 8 | 5 | 7 | 2 | 7 | 2 | 6 | 8 | 0 |

### 2.3 每个父本的 CDR 组成（框架区 118 aa 中其余部分完全相同）

| 父本 | 序列组 | CDR1 (25–32) | CDR2 (50–59) | CDR3 (95–106) |
|---|---|---|---|---|
| `p151` | G1 | `SGSAVSDY` | `AITSGGDTDY` | `CNAVRTSPSPSV` |
| `p481` | G1 | `SGSAVSDY` | `AITSGGDTDY` | `CNAVRTSPSPSV` |
| `p412` | G2 | `SGSAVSSY` | `AITSGGDTDY` | `CNAVRTSPSADV` |
| `p116` | G3 | `SGSSVSSY` | `AITSGGDTDY` | `CNATYVGSAPSV` |
| `p017` | G4 | `SGSAVSDY` | `AITSGGDTDY` | `CNAVRTSPVPDV` |
| `p365` | G5 | `SGSSVSSY` | `AITSGGDTDY` | `CNATYVGNAPDV` |
| `p445` | G6 | `SGSAVSDY` | `AITSGGDTDY` | `CNATRVYPSPSV` |
| `p194` | G5 | `SGSSVSSY` | `AITSGGDTDY` | `CNATYVGNAPDV` |
| `p496` | G7 | `SGSAVSDY` | `AITSGGDTDY` | `CNATRVSPSPDV` |
| `p358` | G8 | `SGSSVSSY` | `AITSGGSTDY` | `CNATYVGSAPDV` |
| `p467` | G9 | `SGSSVSSY` | `AITSGGSTDY` | `CNAVYVGSNPSV` |
| `p124` | G10 | `SGSAVSDY` | `AITSGGSTDY` | `CNATRVYPSPDV` |

### 2.4 不同父本对的逐位差异明细

| 父本对 | 差异数 | 差异（父本A→父本B） |
|---|---:|---|
| p151 vs p412 | 3 | `D31S, P104A, S105D` |
| p151 vs p116 | 8 | `A28S, D31S, V98T, R99Y, T100V, S101G, P102S, S103A` |
| p151 vs p017 | 2 | `S103V, S105D` |
| p151 vs p365 | 9 | `A28S, D31S, V98T, R99Y, T100V, S101G, P102N, S103A, S105D` |
| p151 vs p445 | 3 | `V98T, T100V, S101Y` |
| p151 vs p194 | 9 | `A28S, D31S, V98T, R99Y, T100V, S101G, P102N, S103A, S105D` |
| p151 vs p496 | 3 | `V98T, T100V, S105D` |
| p151 vs p358 | 10 | `A28S, D31S, D56S, V98T, R99Y, T100V, S101G, P102S, S103A, S105D` |
| p151 vs p467 | 8 | `A28S, D31S, D56S, R99Y, T100V, S101G, P102S, S103N` |
| p151 vs p124 | 5 | `D56S, V98T, T100V, S101Y, S105D` |
| p481 vs p412 | 3 | `D31S, P104A, S105D` |
| p481 vs p116 | 8 | `A28S, D31S, V98T, R99Y, T100V, S101G, P102S, S103A` |
| p481 vs p017 | 2 | `S103V, S105D` |
| p481 vs p365 | 9 | `A28S, D31S, V98T, R99Y, T100V, S101G, P102N, S103A, S105D` |
| p481 vs p445 | 3 | `V98T, T100V, S101Y` |
| p481 vs p194 | 9 | `A28S, D31S, V98T, R99Y, T100V, S101G, P102N, S103A, S105D` |
| p481 vs p496 | 3 | `V98T, T100V, S105D` |
| p481 vs p358 | 10 | `A28S, D31S, D56S, V98T, R99Y, T100V, S101G, P102S, S103A, S105D` |
| p481 vs p467 | 8 | `A28S, D31S, D56S, R99Y, T100V, S101G, P102S, S103N` |
| p481 vs p124 | 5 | `D56S, V98T, T100V, S101Y, S105D` |
| p412 vs p116 | 9 | `A28S, V98T, R99Y, T100V, S101G, P102S, S103A, A104P, D105S` |
| p412 vs p017 | 3 | `S31D, S103V, A104P` |
| p412 vs p365 | 8 | `A28S, V98T, R99Y, T100V, S101G, P102N, S103A, A104P` |
| p412 vs p445 | 6 | `S31D, V98T, T100V, S101Y, A104P, D105S` |
| p412 vs p194 | 8 | `A28S, V98T, R99Y, T100V, S101G, P102N, S103A, A104P` |
| p412 vs p496 | 4 | `S31D, V98T, T100V, A104P` |
| p412 vs p358 | 9 | `A28S, D56S, V98T, R99Y, T100V, S101G, P102S, S103A, A104P` |
| p412 vs p467 | 9 | `A28S, D56S, R99Y, T100V, S101G, P102S, S103N, A104P, D105S` |
| p412 vs p124 | 6 | `S31D, D56S, V98T, T100V, S101Y, A104P` |
| p116 vs p017 | 9 | `S28A, S31D, T98V, Y99R, V100T, G101S, S102P, A103V, S105D` |
| p116 vs p365 | 2 | `S102N, S105D` |
| p116 vs p445 | 6 | `S28A, S31D, Y99R, G101Y, S102P, A103S` |
| p116 vs p194 | 2 | `S102N, S105D` |
| p116 vs p496 | 7 | `S28A, S31D, Y99R, G101S, S102P, A103S, S105D` |
| p116 vs p358 | 2 | `D56S, S105D` |
| p116 vs p467 | 3 | `D56S, T98V, A103N` |
| p116 vs p124 | 8 | `S28A, S31D, D56S, Y99R, G101Y, S102P, A103S, S105D` |
| p017 vs p365 | 8 | `A28S, D31S, V98T, R99Y, T100V, S101G, P102N, V103A` |
| p017 vs p445 | 5 | `V98T, T100V, S101Y, V103S, D105S` |
| p017 vs p194 | 8 | `A28S, D31S, V98T, R99Y, T100V, S101G, P102N, V103A` |
| p017 vs p496 | 3 | `V98T, T100V, V103S` |
| p017 vs p358 | 9 | `A28S, D31S, D56S, V98T, R99Y, T100V, S101G, P102S, V103A` |
| p017 vs p467 | 9 | `A28S, D31S, D56S, R99Y, T100V, S101G, P102S, V103N, D105S` |
| p017 vs p124 | 5 | `D56S, V98T, T100V, S101Y, V103S` |
| p365 vs p445 | 7 | `S28A, S31D, Y99R, G101Y, N102P, A103S, D105S` |
| p365 vs p496 | 6 | `S28A, S31D, Y99R, G101S, N102P, A103S` |
| p365 vs p358 | 2 | `D56S, N102S` |
| p365 vs p467 | 5 | `D56S, T98V, N102S, A103N, D105S` |
| p365 vs p124 | 7 | `S28A, S31D, D56S, Y99R, G101Y, N102P, A103S` |
| p445 vs p194 | 7 | `A28S, D31S, R99Y, Y101G, P102N, S103A, S105D` |
| p445 vs p496 | 2 | `Y101S, S105D` |
| p445 vs p358 | 8 | `A28S, D31S, D56S, R99Y, Y101G, P102S, S103A, S105D` |
| p445 vs p467 | 8 | `A28S, D31S, D56S, T98V, R99Y, Y101G, P102S, S103N` |
| p445 vs p124 | 2 | `D56S, S105D` |
| p194 vs p496 | 6 | `S28A, S31D, Y99R, G101S, N102P, A103S` |
| p194 vs p358 | 2 | `D56S, N102S` |
| p194 vs p467 | 5 | `D56S, T98V, N102S, A103N, D105S` |
| p194 vs p124 | 7 | `S28A, S31D, D56S, Y99R, G101Y, N102P, A103S` |
| p496 vs p358 | 7 | `A28S, D31S, D56S, R99Y, S101G, P102S, S103A` |
| p496 vs p467 | 9 | `A28S, D31S, D56S, T98V, R99Y, S101G, P102S, S103N, D105S` |
| p496 vs p124 | 2 | `D56S, S101Y` |
| p358 vs p467 | 3 | `T98V, A103N, D105S` |
| p358 vs p124 | 6 | `S28A, S31D, Y99R, G101Y, S102P, A103S` |
| p467 vs p124 | 8 | `S28A, S31D, V98T, Y99R, G101Y, S102P, N103S, S105D` |

## 三、逐父本子代台账

每节包含：父本信息 → 全部 36 个子代的路径 / 筛选 / 序列状态 → 通过筛选子代的三种清单（与父本相同、与父本不同、彼此相同）；前两张清单均附 118 aa 完整序列。表中“差异”列的写法如 `S103V, S105D`，表示相对父本在 103 位由 S 变为 V、105 位由 S 变为 D。

### 1. 父本 `p151`（G1，design_P12_ADI-98218_rep151，rep151，b02）

- 父本序列路径：`4_expend_generate/scale/P12/ADI-98218/batch02_seed46/inference_samples/CD3__ADI-98218__P12_rep151/CD3__ADI-98218__P12_rep151_generated.cif`
- 父本序列：118 aa，sha256 `27bd9a6254d5a504…`；CDR1 `SGSAVSDY` / CDR2 `AITSGGDTDY` / CDR3 `CNAVRTSPSPSV`
- 同序列父本：`p481`（父本序列完全相同）
- 子代根目录：`6_refine_eval/refine_output/design_P12_ADI-98218_rep151/`
- 通过筛选：**14/36**（其中与父本序列相同 4 个、有变化 10 个；通过者含 11 种唯一序列）

| 子代 | 筛选 | vs 父本 | 差异 | 相对路径 |
|---|---|---|---|---|
| `f015_rep0` | ❌ 未通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep151/f015/inference_samples/design_P12_ADI-98218_rep151__f015_rep0/design_P12_ADI-98218_rep151__f015_rep0_generated.cif` |
| `f015_rep1` | ❌ 未通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep151/f015/inference_samples/design_P12_ADI-98218_rep151__f015_rep1/design_P12_ADI-98218_rep151__f015_rep1_generated.cif` |
| `f015_rep2` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep151/f015/inference_samples/design_P12_ADI-98218_rep151__f015_rep2/design_P12_ADI-98218_rep151__f015_rep2_generated.cif` |
| `f015_rep3` | ❌ 未通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep151/f015/inference_samples/design_P12_ADI-98218_rep151__f015_rep3/design_P12_ADI-98218_rep151__f015_rep3_generated.cif` |
| `f015_rep4` | ❌ 未通过 | 变化 | `S27V` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep151/f015/inference_samples/design_P12_ADI-98218_rep151__f015_rep4/design_P12_ADI-98218_rep151__f015_rep4_generated.cif` |
| `f015_rep5` | ❌ 未通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep151/f015/inference_samples/design_P12_ADI-98218_rep151__f015_rep5/design_P12_ADI-98218_rep151__f015_rep5_generated.cif` |
| `f015_rep6` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep151/f015/inference_samples/design_P12_ADI-98218_rep151__f015_rep6/design_P12_ADI-98218_rep151__f015_rep6_generated.cif` |
| `f015_rep7` | ❌ 未通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep151/f015/inference_samples/design_P12_ADI-98218_rep151__f015_rep7/design_P12_ADI-98218_rep151__f015_rep7_generated.cif` |
| `f015_rep8` | ❌ 未通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep151/f015/inference_samples/design_P12_ADI-98218_rep151__f015_rep8/design_P12_ADI-98218_rep151__f015_rep8_generated.cif` |
| `f015_rep9` | ❌ 未通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep151/f015/inference_samples/design_P12_ADI-98218_rep151__f015_rep9/design_P12_ADI-98218_rep151__f015_rep9_generated.cif` |
| `f015_rep10` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep151/f015/inference_samples/design_P12_ADI-98218_rep151__f015_rep10/design_P12_ADI-98218_rep151__f015_rep10_generated.cif` |
| `f015_rep11` | ✅ 通过 | 变化 | `S27D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep151/f015/inference_samples/design_P12_ADI-98218_rep151__f015_rep11/design_P12_ADI-98218_rep151__f015_rep11_generated.cif` |
| `f025_rep0` | ❌ 未通过 | 变化 | `S30N, S105D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep151/f025/inference_samples/design_P12_ADI-98218_rep151__f025_rep0/design_P12_ADI-98218_rep151__f025_rep0_generated.cif` |
| `f025_rep1` | ✅ 通过 | 变化 | `I51V, D58N` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep151/f025/inference_samples/design_P12_ADI-98218_rep151__f025_rep1/design_P12_ADI-98218_rep151__f025_rep1_generated.cif` |
| `f025_rep2` | ❌ 未通过 | 变化 | `S27D, S103D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep151/f025/inference_samples/design_P12_ADI-98218_rep151__f025_rep2/design_P12_ADI-98218_rep151__f025_rep2_generated.cif` |
| `f025_rep3` | ❌ 未通过 | 变化 | `S27N` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep151/f025/inference_samples/design_P12_ADI-98218_rep151__f025_rep3/design_P12_ADI-98218_rep151__f025_rep3_generated.cif` |
| `f025_rep4` | ❌ 未通过 | 变化 | `S27D, S103N` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep151/f025/inference_samples/design_P12_ADI-98218_rep151__f025_rep4/design_P12_ADI-98218_rep151__f025_rep4_generated.cif` |
| `f025_rep5` | ❌ 未通过 | 变化 | `S30D, D31S` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep151/f025/inference_samples/design_P12_ADI-98218_rep151__f025_rep5/design_P12_ADI-98218_rep151__f025_rep5_generated.cif` |
| `f025_rep6` | ❌ 未通过 | 变化 | `S103T` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep151/f025/inference_samples/design_P12_ADI-98218_rep151__f025_rep6/design_P12_ADI-98218_rep151__f025_rep6_generated.cif` |
| `f025_rep7` | ✅ 通过 | 变化 | `S27D, S103T, S105D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep151/f025/inference_samples/design_P12_ADI-98218_rep151__f025_rep7/design_P12_ADI-98218_rep151__f025_rep7_generated.cif` |
| `f025_rep8` | ✅ 通过 | 变化 | `S105N` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep151/f025/inference_samples/design_P12_ADI-98218_rep151__f025_rep8/design_P12_ADI-98218_rep151__f025_rep8_generated.cif` |
| `f025_rep9` | ✅ 通过 | 变化 | `S27N, R99K` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep151/f025/inference_samples/design_P12_ADI-98218_rep151__f025_rep9/design_P12_ADI-98218_rep151__f025_rep9_generated.cif` |
| `f025_rep10` | ❌ 未通过 | 变化 | `S27D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep151/f025/inference_samples/design_P12_ADI-98218_rep151__f025_rep10/design_P12_ADI-98218_rep151__f025_rep10_generated.cif` |
| `f025_rep11` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep151/f025/inference_samples/design_P12_ADI-98218_rep151__f025_rep11/design_P12_ADI-98218_rep151__f025_rep11_generated.cif` |
| `f035_rep0` | ❌ 未通过 | 变化 | `S27T, S103A, S105D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep151/f035/inference_samples/design_P12_ADI-98218_rep151__f035_rep0/design_P12_ADI-98218_rep151__f035_rep0_generated.cif` |
| `f035_rep1` | ✅ 通过 | 变化 | `T100S, S103F` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep151/f035/inference_samples/design_P12_ADI-98218_rep151__f035_rep1/design_P12_ADI-98218_rep151__f035_rep1_generated.cif` |
| `f035_rep2` | ❌ 未通过 | 变化 | `S103V, S105D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep151/f035/inference_samples/design_P12_ADI-98218_rep151__f035_rep2/design_P12_ADI-98218_rep151__f035_rep2_generated.cif` |
| `f035_rep3` | ❌ 未通过 | 变化 | `S27D, S103T, S105A` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep151/f035/inference_samples/design_P12_ADI-98218_rep151__f035_rep3/design_P12_ADI-98218_rep151__f035_rep3_generated.cif` |
| `f035_rep4` | ✅ 通过 | 变化 | `S27L, Y32F, D56S, S103D, S105L` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep151/f035/inference_samples/design_P12_ADI-98218_rep151__f035_rep4/design_P12_ADI-98218_rep151__f035_rep4_generated.cif` |
| `f035_rep5` | ✅ 通过 | 变化 | `S27N, A28S, S103T` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep151/f035/inference_samples/design_P12_ADI-98218_rep151__f035_rep5/design_P12_ADI-98218_rep151__f035_rep5_generated.cif` |
| `f035_rep6` | ❌ 未通过 | 变化 | `S101T` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep151/f035/inference_samples/design_P12_ADI-98218_rep151__f035_rep6/design_P12_ADI-98218_rep151__f035_rep6_generated.cif` |
| `f035_rep7` | ❌ 未通过 | 变化 | `S30N` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep151/f035/inference_samples/design_P12_ADI-98218_rep151__f035_rep7/design_P12_ADI-98218_rep151__f035_rep7_generated.cif` |
| `f035_rep8` | ✅ 通过 | 变化 | `S27D, S103T, S105A` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep151/f035/inference_samples/design_P12_ADI-98218_rep151__f035_rep8/design_P12_ADI-98218_rep151__f035_rep8_generated.cif` |
| `f035_rep9` | ❌ 未通过 | 变化 | `S27D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep151/f035/inference_samples/design_P12_ADI-98218_rep151__f035_rep9/design_P12_ADI-98218_rep151__f035_rep9_generated.cif` |
| `f035_rep10` | ❌ 未通过 | 变化 | `A28G, T52D, D56W, S103T` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep151/f035/inference_samples/design_P12_ADI-98218_rep151__f035_rep10/design_P12_ADI-98218_rep151__f035_rep10_generated.cif` |
| `f035_rep11` | ✅ 通过 | 变化 | `S27D, S103I, S105D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep151/f035/inference_samples/design_P12_ADI-98218_rep151__f035_rep11/design_P12_ADI-98218_rep151__f035_rep11_generated.cif` |

**通过筛选的子代中，与父本序列相同的：**

`f015_rep2`, `f015_rep6`, `f015_rep10`, `f025_rep11`（共 4 个，序列完全相同，即父本序列：）

```
EVQLLESGGGLVQPGGSLRLSCAASGSAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPSPSVSWGQGTLVTVSS
```

**通过筛选的子代中，与父本序列不同的：**

| 子代 | 差异 | 子代序列 | 同一性 |
|---|---|---|---:|
| `f015_rep11` | `S27D` | `EVQLLESGGGLVQPGGSLRLSCAASGDAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPSPSVSWGQGTLVTVSS` | 99.2% |
| `f025_rep1` | `I51V, D58N` | `EVQLLESGGGLVQPGGSLRLSCAASGSAVSDYVMGWYRQAPGKQREFVSAVTSGGDTNYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPSPSVSWGQGTLVTVSS` | 98.3% |
| `f025_rep7` | `S27D, S103T, S105D` | `EVQLLESGGGLVQPGGSLRLSCAASGDAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPTPDVSWGQGTLVTVSS` | 97.5% |
| `f025_rep8` | `S105N` | `EVQLLESGGGLVQPGGSLRLSCAASGSAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPSPNVSWGQGTLVTVSS` | 99.2% |
| `f025_rep9` | `S27N, R99K` | `EVQLLESGGGLVQPGGSLRLSCAASGNAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVKTSPSPSVSWGQGTLVTVSS` | 98.3% |
| `f035_rep1` | `T100S, S103F` | `EVQLLESGGGLVQPGGSLRLSCAASGSAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRSSPFPSVSWGQGTLVTVSS` | 98.3% |
| `f035_rep4` | `S27L, Y32F, D56S, S103D, S105L` | `EVQLLESGGGLVQPGGSLRLSCAASGLAVSDFVMGWYRQAPGKQREFVSAITSGGSTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPDPLVSWGQGTLVTVSS` | 95.8% |
| `f035_rep5` | `S27N, A28S, S103T` | `EVQLLESGGGLVQPGGSLRLSCAASGNSVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPTPSVSWGQGTLVTVSS` | 97.5% |
| `f035_rep8` | `S27D, S103T, S105A` | `EVQLLESGGGLVQPGGSLRLSCAASGDAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPTPAVSWGQGTLVTVSS` | 97.5% |
| `f035_rep11` | `S27D, S103I, S105D` | `EVQLLESGGGLVQPGGSLRLSCAASGDAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPIPDVSWGQGTLVTVSS` | 97.5% |

**通过筛选的子代之间，序列彼此相同的分组：**

- 组 1（4 个，= 父本序列）：`f015_rep2`, `f015_rep6`, `f015_rep10`, `f025_rep11`

> 未通过的 22 个子代中，7 个序列与父本相同（序列没变但结构指标未达标，说明失败来自折叠/评估波动而非序列设计）。

### 2. 父本 `p481`（G1，design_P12_ADI-98218_rep481，rep481，b05）

- 父本序列路径：`4_expend_generate/scale/P12/ADI-98218/batch05_seed58/inference_samples/CD3__ADI-98218__P12_rep481/CD3__ADI-98218__P12_rep481_generated.cif`
- 父本序列：118 aa，sha256 `447a3a0fcfaae4eb…`；CDR1 `SGSAVSDY` / CDR2 `AITSGGDTDY` / CDR3 `CNAVRTSPSPSV`
- 同序列父本：`p151`（父本序列完全相同）
- 子代根目录：`6_refine_eval/refine_output/design_P12_ADI-98218_rep481/`
- 通过筛选：**13/36**（其中与父本序列相同 6 个、有变化 7 个；通过者含 8 种唯一序列）

| 子代 | 筛选 | vs 父本 | 差异 | 相对路径 |
|---|---|---|---|---|
| `f015_rep0` | ❌ 未通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep481/f015/inference_samples/design_P12_ADI-98218_rep481__f015_rep0/design_P12_ADI-98218_rep481__f015_rep0_generated.cif` |
| `f015_rep1` | ❌ 未通过 | 变化 | `V98S` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep481/f015/inference_samples/design_P12_ADI-98218_rep481__f015_rep1/design_P12_ADI-98218_rep481__f015_rep1_generated.cif` |
| `f015_rep2` | ✅ 通过 | 变化 | `S27H` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep481/f015/inference_samples/design_P12_ADI-98218_rep481__f015_rep2/design_P12_ADI-98218_rep481__f015_rep2_generated.cif` |
| `f015_rep3` | ✅ 通过 | 变化 | `Y32F` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep481/f015/inference_samples/design_P12_ADI-98218_rep481__f015_rep3/design_P12_ADI-98218_rep481__f015_rep3_generated.cif` |
| `f015_rep4` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep481/f015/inference_samples/design_P12_ADI-98218_rep481__f015_rep4/design_P12_ADI-98218_rep481__f015_rep4_generated.cif` |
| `f015_rep5` | ❌ 未通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep481/f015/inference_samples/design_P12_ADI-98218_rep481__f015_rep5/design_P12_ADI-98218_rep481__f015_rep5_generated.cif` |
| `f015_rep6` | ✅ 通过 | 变化 | `S27T` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep481/f015/inference_samples/design_P12_ADI-98218_rep481__f015_rep6/design_P12_ADI-98218_rep481__f015_rep6_generated.cif` |
| `f015_rep7` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep481/f015/inference_samples/design_P12_ADI-98218_rep481__f015_rep7/design_P12_ADI-98218_rep481__f015_rep7_generated.cif` |
| `f015_rep8` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep481/f015/inference_samples/design_P12_ADI-98218_rep481__f015_rep8/design_P12_ADI-98218_rep481__f015_rep8_generated.cif` |
| `f015_rep9` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep481/f015/inference_samples/design_P12_ADI-98218_rep481__f015_rep9/design_P12_ADI-98218_rep481__f015_rep9_generated.cif` |
| `f015_rep10` | ❌ 未通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep481/f015/inference_samples/design_P12_ADI-98218_rep481__f015_rep10/design_P12_ADI-98218_rep481__f015_rep10_generated.cif` |
| `f015_rep11` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep481/f015/inference_samples/design_P12_ADI-98218_rep481__f015_rep11/design_P12_ADI-98218_rep481__f015_rep11_generated.cif` |
| `f025_rep0` | ❌ 未通过 | 变化 | `S27D, S103T` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep481/f025/inference_samples/design_P12_ADI-98218_rep481__f025_rep0/design_P12_ADI-98218_rep481__f025_rep0_generated.cif` |
| `f025_rep1` | ❌ 未通过 | 变化 | `S27T, S30N, S103T` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep481/f025/inference_samples/design_P12_ADI-98218_rep481__f025_rep1/design_P12_ADI-98218_rep481__f025_rep1_generated.cif` |
| `f025_rep2` | ❌ 未通过 | 变化 | `D56A` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep481/f025/inference_samples/design_P12_ADI-98218_rep481__f025_rep2/design_P12_ADI-98218_rep481__f025_rep2_generated.cif` |
| `f025_rep3` | ❌ 未通过 | 变化 | `S103T` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep481/f025/inference_samples/design_P12_ADI-98218_rep481__f025_rep3/design_P12_ADI-98218_rep481__f025_rep3_generated.cif` |
| `f025_rep4` | ❌ 未通过 | 变化 | `S27T, S103A` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep481/f025/inference_samples/design_P12_ADI-98218_rep481__f025_rep4/design_P12_ADI-98218_rep481__f025_rep4_generated.cif` |
| `f025_rep5` | ❌ 未通过 | 变化 | `S27D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep481/f025/inference_samples/design_P12_ADI-98218_rep481__f025_rep5/design_P12_ADI-98218_rep481__f025_rep5_generated.cif` |
| `f025_rep6` | ❌ 未通过 | 变化 | `A28S, S105H` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep481/f025/inference_samples/design_P12_ADI-98218_rep481__f025_rep6/design_P12_ADI-98218_rep481__f025_rep6_generated.cif` |
| `f025_rep7` | ❌ 未通过 | 变化 | `S105D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep481/f025/inference_samples/design_P12_ADI-98218_rep481__f025_rep7/design_P12_ADI-98218_rep481__f025_rep7_generated.cif` |
| `f025_rep8` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep481/f025/inference_samples/design_P12_ADI-98218_rep481__f025_rep8/design_P12_ADI-98218_rep481__f025_rep8_generated.cif` |
| `f025_rep9` | ❌ 未通过 | 变化 | `S27T, S53A, T100S` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep481/f025/inference_samples/design_P12_ADI-98218_rep481__f025_rep9/design_P12_ADI-98218_rep481__f025_rep9_generated.cif` |
| `f025_rep10` | ❌ 未通过 | 变化 | `S30N, D31E, S101A, S103T` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep481/f025/inference_samples/design_P12_ADI-98218_rep481__f025_rep10/design_P12_ADI-98218_rep481__f025_rep10_generated.cif` |
| `f025_rep11` | ❌ 未通过 | 变化 | `S27N, S103D, S105H` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep481/f025/inference_samples/design_P12_ADI-98218_rep481__f025_rep11/design_P12_ADI-98218_rep481__f025_rep11_generated.cif` |
| `f035_rep0` | ❌ 未通过 | 变化 | `S27T, S103T` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep481/f035/inference_samples/design_P12_ADI-98218_rep481__f035_rep0/design_P12_ADI-98218_rep481__f035_rep0_generated.cif` |
| `f035_rep1` | ❌ 未通过 | 变化 | `S27D, G54A, S103V, S105D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep481/f035/inference_samples/design_P12_ADI-98218_rep481__f035_rep1/design_P12_ADI-98218_rep481__f035_rep1_generated.cif` |
| `f035_rep2` | ❌ 未通过 | 变化 | `S27N, S103T, S105H` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep481/f035/inference_samples/design_P12_ADI-98218_rep481__f035_rep2/design_P12_ADI-98218_rep481__f035_rep2_generated.cif` |
| `f035_rep3` | ❌ 未通过 | 变化 | `S27D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep481/f035/inference_samples/design_P12_ADI-98218_rep481__f035_rep3/design_P12_ADI-98218_rep481__f035_rep3_generated.cif` |
| `f035_rep4` | ❌ 未通过 | 变化 | `S27D, S103A` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep481/f035/inference_samples/design_P12_ADI-98218_rep481__f035_rep4/design_P12_ADI-98218_rep481__f035_rep4_generated.cif` |
| `f035_rep5` | ✅ 通过 | 变化 | `S27D, T100M, S103A` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep481/f035/inference_samples/design_P12_ADI-98218_rep481__f035_rep5/design_P12_ADI-98218_rep481__f035_rep5_generated.cif` |
| `f035_rep6` | ✅ 通过 | 变化 | `S27Q, S103V, S105D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep481/f035/inference_samples/design_P12_ADI-98218_rep481__f035_rep6/design_P12_ADI-98218_rep481__f035_rep6_generated.cif` |
| `f035_rep7` | ❌ 未通过 | 变化 | `S27D, A28S, S103T, S105D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep481/f035/inference_samples/design_P12_ADI-98218_rep481__f035_rep7/design_P12_ADI-98218_rep481__f035_rep7_generated.cif` |
| `f035_rep8` | ❌ 未通过 | 变化 | `S27D, V98S, T100S` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep481/f035/inference_samples/design_P12_ADI-98218_rep481__f035_rep8/design_P12_ADI-98218_rep481__f035_rep8_generated.cif` |
| `f035_rep9` | ✅ 通过 | 变化 | `S27L, S103A, S105D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep481/f035/inference_samples/design_P12_ADI-98218_rep481__f035_rep9/design_P12_ADI-98218_rep481__f035_rep9_generated.cif` |
| `f035_rep10` | ❌ 未通过 | 变化 | `S27E, S101A, S103A, S105D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep481/f035/inference_samples/design_P12_ADI-98218_rep481__f035_rep10/design_P12_ADI-98218_rep481__f035_rep10_generated.cif` |
| `f035_rep11` | ✅ 通过 | 变化 | `S27D, T52D, S53G, S103T, S105D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep481/f035/inference_samples/design_P12_ADI-98218_rep481__f035_rep11/design_P12_ADI-98218_rep481__f035_rep11_generated.cif` |

**通过筛选的子代中，与父本序列相同的：**

`f015_rep4`, `f015_rep7`, `f015_rep8`, `f015_rep9`, `f015_rep11`, `f025_rep8`（共 6 个，序列完全相同，即父本序列：）

```
EVQLLESGGGLVQPGGSLRLSCAASGSAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPSPSVSWGQGTLVTVSS
```

**通过筛选的子代中，与父本序列不同的：**

| 子代 | 差异 | 子代序列 | 同一性 |
|---|---|---|---:|
| `f015_rep2` | `S27H` | `EVQLLESGGGLVQPGGSLRLSCAASGHAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPSPSVSWGQGTLVTVSS` | 99.2% |
| `f015_rep3` | `Y32F` | `EVQLLESGGGLVQPGGSLRLSCAASGSAVSDFVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPSPSVSWGQGTLVTVSS` | 99.2% |
| `f015_rep6` | `S27T` | `EVQLLESGGGLVQPGGSLRLSCAASGTAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPSPSVSWGQGTLVTVSS` | 99.2% |
| `f035_rep5` | `S27D, T100M, S103A` | `EVQLLESGGGLVQPGGSLRLSCAASGDAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRMSPAPSVSWGQGTLVTVSS` | 97.5% |
| `f035_rep6` | `S27Q, S103V, S105D` | `EVQLLESGGGLVQPGGSLRLSCAASGQAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPVPDVSWGQGTLVTVSS` | 97.5% |
| `f035_rep9` | `S27L, S103A, S105D` | `EVQLLESGGGLVQPGGSLRLSCAASGLAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPAPDVSWGQGTLVTVSS` | 97.5% |
| `f035_rep11` | `S27D, T52D, S53G, S103T, S105D` | `EVQLLESGGGLVQPGGSLRLSCAASGDAVSDYVMGWYRQAPGKQREFVSAIDGGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPTPDVSWGQGTLVTVSS` | 95.8% |

**通过筛选的子代之间，序列彼此相同的分组：**

- 组 1（6 个，= 父本序列）：`f015_rep4`, `f015_rep7`, `f015_rep8`, `f015_rep9`, `f015_rep11`, `f025_rep8`

> 未通过的 23 个子代中，3 个序列与父本相同（序列没变但结构指标未达标，说明失败来自折叠/评估波动而非序列设计）。

### 3. 父本 `p412`（G2，design_P12_ADI-98218_rep412，rep412，b05）

- 父本序列路径：`4_expend_generate/scale/P12/ADI-98218/batch05_seed58/inference_samples/CD3__ADI-98218__P12_rep412/CD3__ADI-98218__P12_rep412_generated.cif`
- 父本序列：118 aa，sha256 `82fab6be91ee1669…`；CDR1 `SGSAVSSY` / CDR2 `AITSGGDTDY` / CDR3 `CNAVRTSPSADV`
- 子代根目录：`6_refine_eval/refine_output/design_P12_ADI-98218_rep412/`
- 通过筛选：**31/36**（其中与父本序列相同 13 个、有变化 18 个；通过者含 18 种唯一序列）

| 子代 | 筛选 | vs 父本 | 差异 | 相对路径 |
|---|---|---|---|---|
| `f015_rep0` | ✅ 通过 | 变化 | `T52S` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep412/f015/inference_samples/design_P12_ADI-98218_rep412__f015_rep0/design_P12_ADI-98218_rep412__f015_rep0_generated.cif` |
| `f015_rep1` | ❌ 未通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep412/f015/inference_samples/design_P12_ADI-98218_rep412__f015_rep1/design_P12_ADI-98218_rep412__f015_rep1_generated.cif` |
| `f015_rep2` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep412/f015/inference_samples/design_P12_ADI-98218_rep412__f015_rep2/design_P12_ADI-98218_rep412__f015_rep2_generated.cif` |
| `f015_rep3` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep412/f015/inference_samples/design_P12_ADI-98218_rep412__f015_rep3/design_P12_ADI-98218_rep412__f015_rep3_generated.cif` |
| `f015_rep4` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep412/f015/inference_samples/design_P12_ADI-98218_rep412__f015_rep4/design_P12_ADI-98218_rep412__f015_rep4_generated.cif` |
| `f015_rep5` | ✅ 通过 | 变化 | `D58E` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep412/f015/inference_samples/design_P12_ADI-98218_rep412__f015_rep5/design_P12_ADI-98218_rep412__f015_rep5_generated.cif` |
| `f015_rep6` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep412/f015/inference_samples/design_P12_ADI-98218_rep412__f015_rep6/design_P12_ADI-98218_rep412__f015_rep6_generated.cif` |
| `f015_rep7` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep412/f015/inference_samples/design_P12_ADI-98218_rep412__f015_rep7/design_P12_ADI-98218_rep412__f015_rep7_generated.cif` |
| `f015_rep8` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep412/f015/inference_samples/design_P12_ADI-98218_rep412__f015_rep8/design_P12_ADI-98218_rep412__f015_rep8_generated.cif` |
| `f015_rep9` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep412/f015/inference_samples/design_P12_ADI-98218_rep412__f015_rep9/design_P12_ADI-98218_rep412__f015_rep9_generated.cif` |
| `f015_rep10` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep412/f015/inference_samples/design_P12_ADI-98218_rep412__f015_rep10/design_P12_ADI-98218_rep412__f015_rep10_generated.cif` |
| `f015_rep11` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep412/f015/inference_samples/design_P12_ADI-98218_rep412__f015_rep11/design_P12_ADI-98218_rep412__f015_rep11_generated.cif` |
| `f025_rep0` | ✅ 通过 | 变化 | `S27N` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep412/f025/inference_samples/design_P12_ADI-98218_rep412__f025_rep0/design_P12_ADI-98218_rep412__f025_rep0_generated.cif` |
| `f025_rep1` | ✅ 通过 | 变化 | `S27D, S103H` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep412/f025/inference_samples/design_P12_ADI-98218_rep412__f025_rep1/design_P12_ADI-98218_rep412__f025_rep1_generated.cif` |
| `f025_rep2` | ✅ 通过 | 变化 | `S103T` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep412/f025/inference_samples/design_P12_ADI-98218_rep412__f025_rep2/design_P12_ADI-98218_rep412__f025_rep2_generated.cif` |
| `f025_rep3` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep412/f025/inference_samples/design_P12_ADI-98218_rep412__f025_rep3/design_P12_ADI-98218_rep412__f025_rep3_generated.cif` |
| `f025_rep4` | ❌ 未通过 | 变化 | `S31T, S103V` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep412/f025/inference_samples/design_P12_ADI-98218_rep412__f025_rep4/design_P12_ADI-98218_rep412__f025_rep4_generated.cif` |
| `f025_rep5` | ✅ 通过 | 变化 | `T52D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep412/f025/inference_samples/design_P12_ADI-98218_rep412__f025_rep5/design_P12_ADI-98218_rep412__f025_rep5_generated.cif` |
| `f025_rep6` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep412/f025/inference_samples/design_P12_ADI-98218_rep412__f025_rep6/design_P12_ADI-98218_rep412__f025_rep6_generated.cif` |
| `f025_rep7` | ✅ 通过 | 变化 | `A28S` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep412/f025/inference_samples/design_P12_ADI-98218_rep412__f025_rep7/design_P12_ADI-98218_rep412__f025_rep7_generated.cif` |
| `f025_rep8` | ✅ 通过 | 变化 | `S103V` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep412/f025/inference_samples/design_P12_ADI-98218_rep412__f025_rep8/design_P12_ADI-98218_rep412__f025_rep8_generated.cif` |
| `f025_rep9` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep412/f025/inference_samples/design_P12_ADI-98218_rep412__f025_rep9/design_P12_ADI-98218_rep412__f025_rep9_generated.cif` |
| `f025_rep10` | ❌ 未通过 | 变化 | `V98S` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep412/f025/inference_samples/design_P12_ADI-98218_rep412__f025_rep10/design_P12_ADI-98218_rep412__f025_rep10_generated.cif` |
| `f025_rep11` | ✅ 通过 | 变化 | `S27D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep412/f025/inference_samples/design_P12_ADI-98218_rep412__f025_rep11/design_P12_ADI-98218_rep412__f025_rep11_generated.cif` |
| `f035_rep0` | ❌ 未通过 | 变化 | `S27N, S31D, S103A, D105Q` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep412/f035/inference_samples/design_P12_ADI-98218_rep412__f035_rep0/design_P12_ADI-98218_rep412__f035_rep0_generated.cif` |
| `f035_rep1` | ✅ 通过 | 变化 | `S103F` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep412/f035/inference_samples/design_P12_ADI-98218_rep412__f035_rep1/design_P12_ADI-98218_rep412__f035_rep1_generated.cif` |
| `f035_rep2` | ✅ 通过 | 变化 | `S31D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep412/f035/inference_samples/design_P12_ADI-98218_rep412__f035_rep2/design_P12_ADI-98218_rep412__f035_rep2_generated.cif` |
| `f035_rep3` | ✅ 通过 | 变化 | `S27D, S30N, S31D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep412/f035/inference_samples/design_P12_ADI-98218_rep412__f035_rep3/design_P12_ADI-98218_rep412__f035_rep3_generated.cif` |
| `f035_rep4` | ✅ 通过 | 变化 | `S27D, S31N, S101K, S103F` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep412/f035/inference_samples/design_P12_ADI-98218_rep412__f035_rep4/design_P12_ADI-98218_rep412__f035_rep4_generated.cif` |
| `f035_rep5` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep412/f035/inference_samples/design_P12_ADI-98218_rep412__f035_rep5/design_P12_ADI-98218_rep412__f035_rep5_generated.cif` |
| `f035_rep6` | ✅ 通过 | 变化 | `S103A` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep412/f035/inference_samples/design_P12_ADI-98218_rep412__f035_rep6/design_P12_ADI-98218_rep412__f035_rep6_generated.cif` |
| `f035_rep7` | ✅ 通过 | 变化 | `S27N, A28N, S103H` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep412/f035/inference_samples/design_P12_ADI-98218_rep412__f035_rep7/design_P12_ADI-98218_rep412__f035_rep7_generated.cif` |
| `f035_rep8` | ✅ 通过 | 变化 | `S27H, S103V, A104P` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep412/f035/inference_samples/design_P12_ADI-98218_rep412__f035_rep8/design_P12_ADI-98218_rep412__f035_rep8_generated.cif` |
| `f035_rep9` | ✅ 通过 | 变化 | `S27D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep412/f035/inference_samples/design_P12_ADI-98218_rep412__f035_rep9/design_P12_ADI-98218_rep412__f035_rep9_generated.cif` |
| `f035_rep10` | ✅ 通过 | 变化 | `G54E, S103H` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep412/f035/inference_samples/design_P12_ADI-98218_rep412__f035_rep10/design_P12_ADI-98218_rep412__f035_rep10_generated.cif` |
| `f035_rep11` | ❌ 未通过 | 变化 | `S27N, S103T` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep412/f035/inference_samples/design_P12_ADI-98218_rep412__f035_rep11/design_P12_ADI-98218_rep412__f035_rep11_generated.cif` |

**通过筛选的子代中，与父本序列相同的：**

`f015_rep2`, `f015_rep3`, `f015_rep4`, `f015_rep6`, `f015_rep7`, `f015_rep8`, `f015_rep9`, `f015_rep10`, `f015_rep11`, `f025_rep3`, `f025_rep6`, `f025_rep9`, `f035_rep5`（共 13 个，序列完全相同，即父本序列：）

```
EVQLLESGGGLVQPGGSLRLSCAASGSAVSSYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPSADVSWGQGTLVTVSS
```

**通过筛选的子代中，与父本序列不同的：**

| 子代 | 差异 | 子代序列 | 同一性 |
|---|---|---|---:|
| `f015_rep0` | `T52S` | `EVQLLESGGGLVQPGGSLRLSCAASGSAVSSYVMGWYRQAPGKQREFVSAISSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPSADVSWGQGTLVTVSS` | 99.2% |
| `f015_rep5` | `D58E` | `EVQLLESGGGLVQPGGSLRLSCAASGSAVSSYVMGWYRQAPGKQREFVSAITSGGDTEYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPSADVSWGQGTLVTVSS` | 99.2% |
| `f025_rep0` | `S27N` | `EVQLLESGGGLVQPGGSLRLSCAASGNAVSSYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPSADVSWGQGTLVTVSS` | 99.2% |
| `f025_rep1` | `S27D, S103H` | `EVQLLESGGGLVQPGGSLRLSCAASGDAVSSYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPHADVSWGQGTLVTVSS` | 98.3% |
| `f025_rep2` | `S103T` | `EVQLLESGGGLVQPGGSLRLSCAASGSAVSSYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPTADVSWGQGTLVTVSS` | 99.2% |
| `f025_rep5` | `T52D` | `EVQLLESGGGLVQPGGSLRLSCAASGSAVSSYVMGWYRQAPGKQREFVSAIDSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPSADVSWGQGTLVTVSS` | 99.2% |
| `f025_rep7` | `A28S` | `EVQLLESGGGLVQPGGSLRLSCAASGSSVSSYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPSADVSWGQGTLVTVSS` | 99.2% |
| `f025_rep8` | `S103V` | `EVQLLESGGGLVQPGGSLRLSCAASGSAVSSYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPVADVSWGQGTLVTVSS` | 99.2% |
| `f025_rep11` | `S27D` | `EVQLLESGGGLVQPGGSLRLSCAASGDAVSSYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPSADVSWGQGTLVTVSS` | 99.2% |
| `f035_rep1` | `S103F` | `EVQLLESGGGLVQPGGSLRLSCAASGSAVSSYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPFADVSWGQGTLVTVSS` | 99.2% |
| `f035_rep2` | `S31D` | `EVQLLESGGGLVQPGGSLRLSCAASGSAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPSADVSWGQGTLVTVSS` | 99.2% |
| `f035_rep3` | `S27D, S30N, S31D` | `EVQLLESGGGLVQPGGSLRLSCAASGDAVNDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPSADVSWGQGTLVTVSS` | 97.5% |
| `f035_rep4` | `S27D, S31N, S101K, S103F` | `EVQLLESGGGLVQPGGSLRLSCAASGDAVSNYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTKPFADVSWGQGTLVTVSS` | 96.6% |
| `f035_rep6` | `S103A` | `EVQLLESGGGLVQPGGSLRLSCAASGSAVSSYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPAADVSWGQGTLVTVSS` | 99.2% |
| `f035_rep7` | `S27N, A28N, S103H` | `EVQLLESGGGLVQPGGSLRLSCAASGNNVSSYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPHADVSWGQGTLVTVSS` | 97.5% |
| `f035_rep8` | `S27H, S103V, A104P` | `EVQLLESGGGLVQPGGSLRLSCAASGHAVSSYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPVPDVSWGQGTLVTVSS` | 97.5% |
| `f035_rep9` | `S27D` | `EVQLLESGGGLVQPGGSLRLSCAASGDAVSSYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPSADVSWGQGTLVTVSS` | 99.2% |
| `f035_rep10` | `G54E, S103H` | `EVQLLESGGGLVQPGGSLRLSCAASGSAVSSYVMGWYRQAPGKQREFVSAITSEGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPHADVSWGQGTLVTVSS` | 98.3% |

**通过筛选的子代之间，序列彼此相同的分组：**

- 组 1（13 个，= 父本序列）：`f015_rep2`, `f015_rep3`, `f015_rep4`, `f015_rep6`, `f015_rep7`, `f015_rep8`, `f015_rep9`, `f015_rep10`, `f015_rep11`, `f025_rep3`, `f025_rep6`, `f025_rep9`, `f035_rep5`
- 组 2（2 个，不同于父本）：`f025_rep11`, `f035_rep9`

> 未通过的 5 个子代中，1 个序列与父本相同（序列没变但结构指标未达标，说明失败来自折叠/评估波动而非序列设计）。

### 4. 父本 `p116`（G3，design_P12_ADI-98218_rep116，rep116，b02）

- 父本序列路径：`4_expend_generate/scale/P12/ADI-98218/batch02_seed46/inference_samples/CD3__ADI-98218__P12_rep116/CD3__ADI-98218__P12_rep116_generated.cif`
- 父本序列：118 aa，sha256 `5a46cdb4b483b8b9…`；CDR1 `SGSSVSSY` / CDR2 `AITSGGDTDY` / CDR3 `CNATYVGSAPSV`
- 子代根目录：`6_refine_eval/refine_output/design_P12_ADI-98218_rep116/`
- 通过筛选：**6/36**（其中与父本序列相同 0 个、有变化 6 个；通过者含 5 种唯一序列）

| 子代 | 筛选 | vs 父本 | 差异 | 相对路径 |
|---|---|---|---|---|
| `f015_rep0` | ❌ 未通过 | 变化 | `S28D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep116/f015/inference_samples/design_P12_ADI-98218_rep116__f015_rep0/design_P12_ADI-98218_rep116__f015_rep0_generated.cif` |
| `f015_rep1` | ❌ 未通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep116/f015/inference_samples/design_P12_ADI-98218_rep116__f015_rep1/design_P12_ADI-98218_rep116__f015_rep1_generated.cif` |
| `f015_rep2` | ❌ 未通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep116/f015/inference_samples/design_P12_ADI-98218_rep116__f015_rep2/design_P12_ADI-98218_rep116__f015_rep2_generated.cif` |
| `f015_rep3` | ❌ 未通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep116/f015/inference_samples/design_P12_ADI-98218_rep116__f015_rep3/design_P12_ADI-98218_rep116__f015_rep3_generated.cif` |
| `f015_rep4` | ❌ 未通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep116/f015/inference_samples/design_P12_ADI-98218_rep116__f015_rep4/design_P12_ADI-98218_rep116__f015_rep4_generated.cif` |
| `f015_rep5` | ❌ 未通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep116/f015/inference_samples/design_P12_ADI-98218_rep116__f015_rep5/design_P12_ADI-98218_rep116__f015_rep5_generated.cif` |
| `f015_rep6` | ❌ 未通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep116/f015/inference_samples/design_P12_ADI-98218_rep116__f015_rep6/design_P12_ADI-98218_rep116__f015_rep6_generated.cif` |
| `f015_rep7` | ❌ 未通过 | 变化 | `S31D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep116/f015/inference_samples/design_P12_ADI-98218_rep116__f015_rep7/design_P12_ADI-98218_rep116__f015_rep7_generated.cif` |
| `f015_rep8` | ❌ 未通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep116/f015/inference_samples/design_P12_ADI-98218_rep116__f015_rep8/design_P12_ADI-98218_rep116__f015_rep8_generated.cif` |
| `f015_rep9` | ❌ 未通过 | 变化 | `S27T` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep116/f015/inference_samples/design_P12_ADI-98218_rep116__f015_rep9/design_P12_ADI-98218_rep116__f015_rep9_generated.cif` |
| `f015_rep10` | ✅ 通过 | 变化 | `S102N` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep116/f015/inference_samples/design_P12_ADI-98218_rep116__f015_rep10/design_P12_ADI-98218_rep116__f015_rep10_generated.cif` |
| `f015_rep11` | ❌ 未通过 | 变化 | `S27D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep116/f015/inference_samples/design_P12_ADI-98218_rep116__f015_rep11/design_P12_ADI-98218_rep116__f015_rep11_generated.cif` |
| `f025_rep0` | ❌ 未通过 | 变化 | `S31D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep116/f025/inference_samples/design_P12_ADI-98218_rep116__f025_rep0/design_P12_ADI-98218_rep116__f025_rep0_generated.cif` |
| `f025_rep1` | ❌ 未通过 | 变化 | `S27T, I51V, S102T` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep116/f025/inference_samples/design_P12_ADI-98218_rep116__f025_rep1/design_P12_ADI-98218_rep116__f025_rep1_generated.cif` |
| `f025_rep2` | ❌ 未通过 | 变化 | `S27T, S28N, S30N, S31L` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep116/f025/inference_samples/design_P12_ADI-98218_rep116__f025_rep2/design_P12_ADI-98218_rep116__f025_rep2_generated.cif` |
| `f025_rep3` | ❌ 未通过 | 变化 | `S27A, S102D, A103S` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep116/f025/inference_samples/design_P12_ADI-98218_rep116__f025_rep3/design_P12_ADI-98218_rep116__f025_rep3_generated.cif` |
| `f025_rep4` | ❌ 未通过 | 变化 | `S27P` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep116/f025/inference_samples/design_P12_ADI-98218_rep116__f025_rep4/design_P12_ADI-98218_rep116__f025_rep4_generated.cif` |
| `f025_rep5` | ✅ 通过 | 变化 | `S27D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep116/f025/inference_samples/design_P12_ADI-98218_rep116__f025_rep5/design_P12_ADI-98218_rep116__f025_rep5_generated.cif` |
| `f025_rep6` | ✅ 通过 | 变化 | `S30N, S31D, S102N, S105A` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep116/f025/inference_samples/design_P12_ADI-98218_rep116__f025_rep6/design_P12_ADI-98218_rep116__f025_rep6_generated.cif` |
| `f025_rep7` | ❌ 未通过 | 变化 | `S27D, S28T, S102D, S105N` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep116/f025/inference_samples/design_P12_ADI-98218_rep116__f025_rep7/design_P12_ADI-98218_rep116__f025_rep7_generated.cif` |
| `f025_rep8` | ❌ 未通过 | 变化 | `S27N, S31D, S105D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep116/f025/inference_samples/design_P12_ADI-98218_rep116__f025_rep8/design_P12_ADI-98218_rep116__f025_rep8_generated.cif` |
| `f025_rep9` | ❌ 未通过 | 变化 | `S27T, S102P` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep116/f025/inference_samples/design_P12_ADI-98218_rep116__f025_rep9/design_P12_ADI-98218_rep116__f025_rep9_generated.cif` |
| `f025_rep10` | ✅ 通过 | 变化 | `S27D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep116/f025/inference_samples/design_P12_ADI-98218_rep116__f025_rep10/design_P12_ADI-98218_rep116__f025_rep10_generated.cif` |
| `f025_rep11` | ❌ 未通过 | 变化 | `T52S` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep116/f025/inference_samples/design_P12_ADI-98218_rep116__f025_rep11/design_P12_ADI-98218_rep116__f025_rep11_generated.cif` |
| `f035_rep0` | ❌ 未通过 | 变化 | `S27L, S102V, S105D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep116/f035/inference_samples/design_P12_ADI-98218_rep116__f035_rep0/design_P12_ADI-98218_rep116__f035_rep0_generated.cif` |
| `f035_rep1` | ❌ 未通过 | 变化 | `S27D, S31D, S102D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep116/f035/inference_samples/design_P12_ADI-98218_rep116__f035_rep1/design_P12_ADI-98218_rep116__f035_rep1_generated.cif` |
| `f035_rep2` | ❌ 未通过 | 变化 | `S27T, S102A` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep116/f035/inference_samples/design_P12_ADI-98218_rep116__f035_rep2/design_P12_ADI-98218_rep116__f035_rep2_generated.cif` |
| `f035_rep3` | ✅ 通过 | 变化 | `S27T` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep116/f035/inference_samples/design_P12_ADI-98218_rep116__f035_rep3/design_P12_ADI-98218_rep116__f035_rep3_generated.cif` |
| `f035_rep4` | ❌ 未通过 | 变化 | `S30N, S105A` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep116/f035/inference_samples/design_P12_ADI-98218_rep116__f035_rep4/design_P12_ADI-98218_rep116__f035_rep4_generated.cif` |
| `f035_rep5` | ❌ 未通过 | 变化 | `S31D, S102N, S105E` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep116/f035/inference_samples/design_P12_ADI-98218_rep116__f035_rep5/design_P12_ADI-98218_rep116__f035_rep5_generated.cif` |
| `f035_rep6` | ✅ 通过 | 变化 | `S27D, S28A, S105D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep116/f035/inference_samples/design_P12_ADI-98218_rep116__f035_rep6/design_P12_ADI-98218_rep116__f035_rep6_generated.cif` |
| `f035_rep7` | ❌ 未通过 | 变化 | `S27T, S28N` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep116/f035/inference_samples/design_P12_ADI-98218_rep116__f035_rep7/design_P12_ADI-98218_rep116__f035_rep7_generated.cif` |
| `f035_rep8` | ❌ 未通过 | 变化 | `S31D, S105H` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep116/f035/inference_samples/design_P12_ADI-98218_rep116__f035_rep8/design_P12_ADI-98218_rep116__f035_rep8_generated.cif` |
| `f035_rep9` | ❌ 未通过 | 变化 | `S102T, S105N` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep116/f035/inference_samples/design_P12_ADI-98218_rep116__f035_rep9/design_P12_ADI-98218_rep116__f035_rep9_generated.cif` |
| `f035_rep10` | ❌ 未通过 | 变化 | `S27D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep116/f035/inference_samples/design_P12_ADI-98218_rep116__f035_rep10/design_P12_ADI-98218_rep116__f035_rep10_generated.cif` |
| `f035_rep11` | ❌ 未通过 | 变化 | `S27D, S30D, S105A` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep116/f035/inference_samples/design_P12_ADI-98218_rep116__f035_rep11/design_P12_ADI-98218_rep116__f035_rep11_generated.cif` |

**通过筛选的子代中，与父本序列相同的：**

无。

**通过筛选的子代中，与父本序列不同的：**

| 子代 | 差异 | 子代序列 | 同一性 |
|---|---|---|---:|
| `f015_rep10` | `S102N` | `EVQLLESGGGLVQPGGSLRLSCAASGSSVSSYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATYVGNAPSVSWGQGTLVTVSS` | 99.2% |
| `f025_rep5` | `S27D` | `EVQLLESGGGLVQPGGSLRLSCAASGDSVSSYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATYVGSAPSVSWGQGTLVTVSS` | 99.2% |
| `f025_rep6` | `S30N, S31D, S102N, S105A` | `EVQLLESGGGLVQPGGSLRLSCAASGSSVNDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATYVGNAPAVSWGQGTLVTVSS` | 96.6% |
| `f025_rep10` | `S27D` | `EVQLLESGGGLVQPGGSLRLSCAASGDSVSSYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATYVGSAPSVSWGQGTLVTVSS` | 99.2% |
| `f035_rep3` | `S27T` | `EVQLLESGGGLVQPGGSLRLSCAASGTSVSSYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATYVGSAPSVSWGQGTLVTVSS` | 99.2% |
| `f035_rep6` | `S27D, S28A, S105D` | `EVQLLESGGGLVQPGGSLRLSCAASGDAVSSYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATYVGSAPDVSWGQGTLVTVSS` | 97.5% |

**通过筛选的子代之间，序列彼此相同的分组：**

- 组 1（2 个，不同于父本）：`f025_rep5`, `f025_rep10`

> 未通过的 30 个子代中，7 个序列与父本相同（序列没变但结构指标未达标，说明失败来自折叠/评估波动而非序列设计）。

### 5. 父本 `p017`（G4，design_P12_ADI-98218_rep017，rep17，b01）

- 父本序列路径：`4_expend_generate/scale/P12/ADI-98218/batch01_seed42/inference_samples/CD3__ADI-98218__P12_rep17/CD3__ADI-98218__P12_rep17_generated.cif`
- 父本序列：118 aa，sha256 `a11626627ca94813…`；CDR1 `SGSAVSDY` / CDR2 `AITSGGDTDY` / CDR3 `CNAVRTSPVPDV`
- 子代根目录：`6_refine_eval/refine_output/design_P12_ADI-98218_rep017/`
- 通过筛选：**33/36**（其中与父本序列相同 13 个、有变化 20 个；通过者含 17 种唯一序列）

| 子代 | 筛选 | vs 父本 | 差异 | 相对路径 |
|---|---|---|---|---|
| `f015_rep0` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep017/f015/inference_samples/design_P12_ADI-98218_rep017__f015_rep0/design_P12_ADI-98218_rep017__f015_rep0_generated.cif` |
| `f015_rep1` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep017/f015/inference_samples/design_P12_ADI-98218_rep017__f015_rep1/design_P12_ADI-98218_rep017__f015_rep1_generated.cif` |
| `f015_rep2` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep017/f015/inference_samples/design_P12_ADI-98218_rep017__f015_rep2/design_P12_ADI-98218_rep017__f015_rep2_generated.cif` |
| `f015_rep3` | ✅ 通过 | 变化 | `S27D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep017/f015/inference_samples/design_P12_ADI-98218_rep017__f015_rep3/design_P12_ADI-98218_rep017__f015_rep3_generated.cif` |
| `f015_rep4` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep017/f015/inference_samples/design_P12_ADI-98218_rep017__f015_rep4/design_P12_ADI-98218_rep017__f015_rep4_generated.cif` |
| `f015_rep5` | ❌ 未通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep017/f015/inference_samples/design_P12_ADI-98218_rep017__f015_rep5/design_P12_ADI-98218_rep017__f015_rep5_generated.cif` |
| `f015_rep6` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep017/f015/inference_samples/design_P12_ADI-98218_rep017__f015_rep6/design_P12_ADI-98218_rep017__f015_rep6_generated.cif` |
| `f015_rep7` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep017/f015/inference_samples/design_P12_ADI-98218_rep017__f015_rep7/design_P12_ADI-98218_rep017__f015_rep7_generated.cif` |
| `f015_rep8` | ✅ 通过 | 变化 | `S27D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep017/f015/inference_samples/design_P12_ADI-98218_rep017__f015_rep8/design_P12_ADI-98218_rep017__f015_rep8_generated.cif` |
| `f015_rep9` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep017/f015/inference_samples/design_P12_ADI-98218_rep017__f015_rep9/design_P12_ADI-98218_rep017__f015_rep9_generated.cif` |
| `f015_rep10` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep017/f015/inference_samples/design_P12_ADI-98218_rep017__f015_rep10/design_P12_ADI-98218_rep017__f015_rep10_generated.cif` |
| `f015_rep11` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep017/f015/inference_samples/design_P12_ADI-98218_rep017__f015_rep11/design_P12_ADI-98218_rep017__f015_rep11_generated.cif` |
| `f025_rep0` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep017/f025/inference_samples/design_P12_ADI-98218_rep017__f025_rep0/design_P12_ADI-98218_rep017__f025_rep0_generated.cif` |
| `f025_rep1` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep017/f025/inference_samples/design_P12_ADI-98218_rep017__f025_rep1/design_P12_ADI-98218_rep017__f025_rep1_generated.cif` |
| `f025_rep2` | ✅ 通过 | 变化 | `S27D, S30D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep017/f025/inference_samples/design_P12_ADI-98218_rep017__f025_rep2/design_P12_ADI-98218_rep017__f025_rep2_generated.cif` |
| `f025_rep3` | ✅ 通过 | 变化 | `A28S` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep017/f025/inference_samples/design_P12_ADI-98218_rep017__f025_rep3/design_P12_ADI-98218_rep017__f025_rep3_generated.cif` |
| `f025_rep4` | ❌ 未通过 | 变化 | `S27N` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep017/f025/inference_samples/design_P12_ADI-98218_rep017__f025_rep4/design_P12_ADI-98218_rep017__f025_rep4_generated.cif` |
| `f025_rep5` | ❌ 未通过 | 变化 | `S27T` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep017/f025/inference_samples/design_P12_ADI-98218_rep017__f025_rep5/design_P12_ADI-98218_rep017__f025_rep5_generated.cif` |
| `f025_rep6` | ✅ 通过 | 变化 | `S27D, D31S` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep017/f025/inference_samples/design_P12_ADI-98218_rep017__f025_rep6/design_P12_ADI-98218_rep017__f025_rep6_generated.cif` |
| `f025_rep7` | ✅ 通过 | 变化 | `D58Q` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep017/f025/inference_samples/design_P12_ADI-98218_rep017__f025_rep7/design_P12_ADI-98218_rep017__f025_rep7_generated.cif` |
| `f025_rep8` | ✅ 通过 | 变化 | `A28S` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep017/f025/inference_samples/design_P12_ADI-98218_rep017__f025_rep8/design_P12_ADI-98218_rep017__f025_rep8_generated.cif` |
| `f025_rep9` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep017/f025/inference_samples/design_P12_ADI-98218_rep017__f025_rep9/design_P12_ADI-98218_rep017__f025_rep9_generated.cif` |
| `f025_rep10` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep017/f025/inference_samples/design_P12_ADI-98218_rep017__f025_rep10/design_P12_ADI-98218_rep017__f025_rep10_generated.cif` |
| `f025_rep11` | ✅ 通过 | 变化 | `V98T` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep017/f025/inference_samples/design_P12_ADI-98218_rep017__f025_rep11/design_P12_ADI-98218_rep017__f025_rep11_generated.cif` |
| `f035_rep0` | ✅ 通过 | 变化 | `S27D, V98T` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep017/f035/inference_samples/design_P12_ADI-98218_rep017__f035_rep0/design_P12_ADI-98218_rep017__f035_rep0_generated.cif` |
| `f035_rep1` | ✅ 通过 | 变化 | `S27N, T52D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep017/f035/inference_samples/design_P12_ADI-98218_rep017__f035_rep1/design_P12_ADI-98218_rep017__f035_rep1_generated.cif` |
| `f035_rep2` | ✅ 通过 | 变化 | `S27D, S30D, D31Q` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep017/f035/inference_samples/design_P12_ADI-98218_rep017__f035_rep2/design_P12_ADI-98218_rep017__f035_rep2_generated.cif` |
| `f035_rep3` | ✅ 通过 | 变化 | `T100V` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep017/f035/inference_samples/design_P12_ADI-98218_rep017__f035_rep3/design_P12_ADI-98218_rep017__f035_rep3_generated.cif` |
| `f035_rep4` | ✅ 通过 | 变化 | `V29I, S101Y` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep017/f035/inference_samples/design_P12_ADI-98218_rep017__f035_rep4/design_P12_ADI-98218_rep017__f035_rep4_generated.cif` |
| `f035_rep5` | ✅ 通过 | 变化 | `A28S` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep017/f035/inference_samples/design_P12_ADI-98218_rep017__f035_rep5/design_P12_ADI-98218_rep017__f035_rep5_generated.cif` |
| `f035_rep6` | ✅ 通过 | 变化 | `S27D, D58E` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep017/f035/inference_samples/design_P12_ADI-98218_rep017__f035_rep6/design_P12_ADI-98218_rep017__f035_rep6_generated.cif` |
| `f035_rep7` | ✅ 通过 | 变化 | `S27D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep017/f035/inference_samples/design_P12_ADI-98218_rep017__f035_rep7/design_P12_ADI-98218_rep017__f035_rep7_generated.cif` |
| `f035_rep8` | ✅ 通过 | 变化 | `S27D, V103H, D105A` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep017/f035/inference_samples/design_P12_ADI-98218_rep017__f035_rep8/design_P12_ADI-98218_rep017__f035_rep8_generated.cif` |
| `f035_rep9` | ✅ 通过 | 变化 | `S27N, V103D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep017/f035/inference_samples/design_P12_ADI-98218_rep017__f035_rep9/design_P12_ADI-98218_rep017__f035_rep9_generated.cif` |
| `f035_rep10` | ✅ 通过 | 变化 | `S27T, V29I, V103Y` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep017/f035/inference_samples/design_P12_ADI-98218_rep017__f035_rep10/design_P12_ADI-98218_rep017__f035_rep10_generated.cif` |
| `f035_rep11` | ✅ 通过 | 变化 | `S27D, T100V` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep017/f035/inference_samples/design_P12_ADI-98218_rep017__f035_rep11/design_P12_ADI-98218_rep017__f035_rep11_generated.cif` |

**通过筛选的子代中，与父本序列相同的：**

`f015_rep0`, `f015_rep1`, `f015_rep2`, `f015_rep4`, `f015_rep6`, `f015_rep7`, `f015_rep9`, `f015_rep10`, `f015_rep11`, `f025_rep0`, `f025_rep1`, `f025_rep9`, `f025_rep10`（共 13 个，序列完全相同，即父本序列：）

```
EVQLLESGGGLVQPGGSLRLSCAASGSAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPVPDVSWGQGTLVTVSS
```

**通过筛选的子代中，与父本序列不同的：**

| 子代 | 差异 | 子代序列 | 同一性 |
|---|---|---|---:|
| `f015_rep3` | `S27D` | `EVQLLESGGGLVQPGGSLRLSCAASGDAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPVPDVSWGQGTLVTVSS` | 99.2% |
| `f015_rep8` | `S27D` | `EVQLLESGGGLVQPGGSLRLSCAASGDAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPVPDVSWGQGTLVTVSS` | 99.2% |
| `f025_rep2` | `S27D, S30D` | `EVQLLESGGGLVQPGGSLRLSCAASGDAVDDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPVPDVSWGQGTLVTVSS` | 98.3% |
| `f025_rep3` | `A28S` | `EVQLLESGGGLVQPGGSLRLSCAASGSSVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPVPDVSWGQGTLVTVSS` | 99.2% |
| `f025_rep6` | `S27D, D31S` | `EVQLLESGGGLVQPGGSLRLSCAASGDAVSSYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPVPDVSWGQGTLVTVSS` | 98.3% |
| `f025_rep7` | `D58Q` | `EVQLLESGGGLVQPGGSLRLSCAASGSAVSDYVMGWYRQAPGKQREFVSAITSGGDTQYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPVPDVSWGQGTLVTVSS` | 99.2% |
| `f025_rep8` | `A28S` | `EVQLLESGGGLVQPGGSLRLSCAASGSSVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPVPDVSWGQGTLVTVSS` | 99.2% |
| `f025_rep11` | `V98T` | `EVQLLESGGGLVQPGGSLRLSCAASGSAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRTSPVPDVSWGQGTLVTVSS` | 99.2% |
| `f035_rep0` | `S27D, V98T` | `EVQLLESGGGLVQPGGSLRLSCAASGDAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRTSPVPDVSWGQGTLVTVSS` | 98.3% |
| `f035_rep1` | `S27N, T52D` | `EVQLLESGGGLVQPGGSLRLSCAASGNAVSDYVMGWYRQAPGKQREFVSAIDSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPVPDVSWGQGTLVTVSS` | 98.3% |
| `f035_rep2` | `S27D, S30D, D31Q` | `EVQLLESGGGLVQPGGSLRLSCAASGDAVDQYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPVPDVSWGQGTLVTVSS` | 97.5% |
| `f035_rep3` | `T100V` | `EVQLLESGGGLVQPGGSLRLSCAASGSAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRVSPVPDVSWGQGTLVTVSS` | 99.2% |
| `f035_rep4` | `V29I, S101Y` | `EVQLLESGGGLVQPGGSLRLSCAASGSAISDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTYPVPDVSWGQGTLVTVSS` | 98.3% |
| `f035_rep5` | `A28S` | `EVQLLESGGGLVQPGGSLRLSCAASGSSVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPVPDVSWGQGTLVTVSS` | 99.2% |
| `f035_rep6` | `S27D, D58E` | `EVQLLESGGGLVQPGGSLRLSCAASGDAVSDYVMGWYRQAPGKQREFVSAITSGGDTEYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPVPDVSWGQGTLVTVSS` | 98.3% |
| `f035_rep7` | `S27D` | `EVQLLESGGGLVQPGGSLRLSCAASGDAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPVPDVSWGQGTLVTVSS` | 99.2% |
| `f035_rep8` | `S27D, V103H, D105A` | `EVQLLESGGGLVQPGGSLRLSCAASGDAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPHPAVSWGQGTLVTVSS` | 97.5% |
| `f035_rep9` | `S27N, V103D` | `EVQLLESGGGLVQPGGSLRLSCAASGNAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPDPDVSWGQGTLVTVSS` | 98.3% |
| `f035_rep10` | `S27T, V29I, V103Y` | `EVQLLESGGGLVQPGGSLRLSCAASGTAISDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPYPDVSWGQGTLVTVSS` | 97.5% |
| `f035_rep11` | `S27D, T100V` | `EVQLLESGGGLVQPGGSLRLSCAASGDAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRVSPVPDVSWGQGTLVTVSS` | 98.3% |

**通过筛选的子代之间，序列彼此相同的分组：**

- 组 1（13 个，= 父本序列）：`f015_rep0`, `f015_rep1`, `f015_rep2`, `f015_rep4`, `f015_rep6`, `f015_rep7`, `f015_rep9`, `f015_rep10`, `f015_rep11`, `f025_rep0`, `f025_rep1`, `f025_rep9`, `f025_rep10`
- 组 2（3 个，不同于父本）：`f015_rep3`, `f015_rep8`, `f035_rep7`
- 组 3（3 个，不同于父本）：`f025_rep3`, `f025_rep8`, `f035_rep5`

> 未通过的 3 个子代中，1 个序列与父本相同（序列没变但结构指标未达标，说明失败来自折叠/评估波动而非序列设计）。

### 6. 父本 `p365`（G5，design_P12_ADI-98218_rep365，rep365，b04）

- 父本序列路径：`4_expend_generate/scale/P12/ADI-98218/batch04_seed54/inference_samples/CD3__ADI-98218__P12_rep365/CD3__ADI-98218__P12_rep365_generated.cif`
- 父本序列：118 aa，sha256 `0dd8799bd43decf1…`；CDR1 `SGSSVSSY` / CDR2 `AITSGGDTDY` / CDR3 `CNATYVGNAPDV`
- 同序列父本：`p194`（父本序列完全相同）
- 子代根目录：`6_refine_eval/refine_output/design_P12_ADI-98218_rep365/`
- 通过筛选：**21/36**（其中与父本序列相同 8 个、有变化 13 个；通过者含 13 种唯一序列）

| 子代 | 筛选 | vs 父本 | 差异 | 相对路径 |
|---|---|---|---|---|
| `f015_rep0` | ❌ 未通过 | 变化 | `S27L` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep365/f015/inference_samples/design_P12_ADI-98218_rep365__f015_rep0/design_P12_ADI-98218_rep365__f015_rep0_generated.cif` |
| `f015_rep1` | ❌ 未通过 | 变化 | `S27D, S28D, S31H` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep365/f015/inference_samples/design_P12_ADI-98218_rep365__f015_rep1/design_P12_ADI-98218_rep365__f015_rep1_generated.cif` |
| `f015_rep2` | ❌ 未通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep365/f015/inference_samples/design_P12_ADI-98218_rep365__f015_rep2/design_P12_ADI-98218_rep365__f015_rep2_generated.cif` |
| `f015_rep3` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep365/f015/inference_samples/design_P12_ADI-98218_rep365__f015_rep3/design_P12_ADI-98218_rep365__f015_rep3_generated.cif` |
| `f015_rep4` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep365/f015/inference_samples/design_P12_ADI-98218_rep365__f015_rep4/design_P12_ADI-98218_rep365__f015_rep4_generated.cif` |
| `f015_rep5` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep365/f015/inference_samples/design_P12_ADI-98218_rep365__f015_rep5/design_P12_ADI-98218_rep365__f015_rep5_generated.cif` |
| `f015_rep6` | ✅ 通过 | 变化 | `S28D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep365/f015/inference_samples/design_P12_ADI-98218_rep365__f015_rep6/design_P12_ADI-98218_rep365__f015_rep6_generated.cif` |
| `f015_rep7` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep365/f015/inference_samples/design_P12_ADI-98218_rep365__f015_rep7/design_P12_ADI-98218_rep365__f015_rep7_generated.cif` |
| `f015_rep8` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep365/f015/inference_samples/design_P12_ADI-98218_rep365__f015_rep8/design_P12_ADI-98218_rep365__f015_rep8_generated.cif` |
| `f015_rep9` | ❌ 未通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep365/f015/inference_samples/design_P12_ADI-98218_rep365__f015_rep9/design_P12_ADI-98218_rep365__f015_rep9_generated.cif` |
| `f015_rep10` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep365/f015/inference_samples/design_P12_ADI-98218_rep365__f015_rep10/design_P12_ADI-98218_rep365__f015_rep10_generated.cif` |
| `f015_rep11` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep365/f015/inference_samples/design_P12_ADI-98218_rep365__f015_rep11/design_P12_ADI-98218_rep365__f015_rep11_generated.cif` |
| `f025_rep0` | ✅ 通过 | 变化 | `S27D, S31N, A103S` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep365/f025/inference_samples/design_P12_ADI-98218_rep365__f025_rep0/design_P12_ADI-98218_rep365__f025_rep0_generated.cif` |
| `f025_rep1` | ❌ 未通过 | 变化 | `S27D, A103S` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep365/f025/inference_samples/design_P12_ADI-98218_rep365__f025_rep1/design_P12_ADI-98218_rep365__f025_rep1_generated.cif` |
| `f025_rep2` | ✅ 通过 | 变化 | `S27D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep365/f025/inference_samples/design_P12_ADI-98218_rep365__f025_rep2/design_P12_ADI-98218_rep365__f025_rep2_generated.cif` |
| `f025_rep3` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep365/f025/inference_samples/design_P12_ADI-98218_rep365__f025_rep3/design_P12_ADI-98218_rep365__f025_rep3_generated.cif` |
| `f025_rep4` | ❌ 未通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep365/f025/inference_samples/design_P12_ADI-98218_rep365__f025_rep4/design_P12_ADI-98218_rep365__f025_rep4_generated.cif` |
| `f025_rep5` | ✅ 通过 | 变化 | `S28N` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep365/f025/inference_samples/design_P12_ADI-98218_rep365__f025_rep5/design_P12_ADI-98218_rep365__f025_rep5_generated.cif` |
| `f025_rep6` | ✅ 通过 | 变化 | `S31D, D105Q` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep365/f025/inference_samples/design_P12_ADI-98218_rep365__f025_rep6/design_P12_ADI-98218_rep365__f025_rep6_generated.cif` |
| `f025_rep7` | ✅ 通过 | 变化 | `S31N` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep365/f025/inference_samples/design_P12_ADI-98218_rep365__f025_rep7/design_P12_ADI-98218_rep365__f025_rep7_generated.cif` |
| `f025_rep8` | ✅ 通过 | 变化 | `S31D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep365/f025/inference_samples/design_P12_ADI-98218_rep365__f025_rep8/design_P12_ADI-98218_rep365__f025_rep8_generated.cif` |
| `f025_rep9` | ✅ 通过 | 变化 | `S31N` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep365/f025/inference_samples/design_P12_ADI-98218_rep365__f025_rep9/design_P12_ADI-98218_rep365__f025_rep9_generated.cif` |
| `f025_rep10` | ❌ 未通过 | 变化 | `S28N` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep365/f025/inference_samples/design_P12_ADI-98218_rep365__f025_rep10/design_P12_ADI-98218_rep365__f025_rep10_generated.cif` |
| `f025_rep11` | ❌ 未通过 | 变化 | `S31N` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep365/f025/inference_samples/design_P12_ADI-98218_rep365__f025_rep11/design_P12_ADI-98218_rep365__f025_rep11_generated.cif` |
| `f035_rep0` | ❌ 未通过 | 变化 | `S31D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep365/f035/inference_samples/design_P12_ADI-98218_rep365__f035_rep0/design_P12_ADI-98218_rep365__f035_rep0_generated.cif` |
| `f035_rep1` | ❌ 未通过 | 变化 | `S27L, S31D, N102T` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep365/f035/inference_samples/design_P12_ADI-98218_rep365__f035_rep1/design_P12_ADI-98218_rep365__f035_rep1_generated.cif` |
| `f035_rep2` | ❌ 未通过 | 变化 | `T98V` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep365/f035/inference_samples/design_P12_ADI-98218_rep365__f035_rep2/design_P12_ADI-98218_rep365__f035_rep2_generated.cif` |
| `f035_rep3` | ❌ 未通过 | 变化 | `S28A, D105F` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep365/f035/inference_samples/design_P12_ADI-98218_rep365__f035_rep3/design_P12_ADI-98218_rep365__f035_rep3_generated.cif` |
| `f035_rep4` | ❌ 未通过 | 变化 | `S27D, G101D, A103D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep365/f035/inference_samples/design_P12_ADI-98218_rep365__f035_rep4/design_P12_ADI-98218_rep365__f035_rep4_generated.cif` |
| `f035_rep5` | ❌ 未通过 | 变化 | `S27E, S28N, T98I` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep365/f035/inference_samples/design_P12_ADI-98218_rep365__f035_rep5/design_P12_ADI-98218_rep365__f035_rep5_generated.cif` |
| `f035_rep6` | ✅ 通过 | 变化 | `S27D, S31N, A103G` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep365/f035/inference_samples/design_P12_ADI-98218_rep365__f035_rep6/design_P12_ADI-98218_rep365__f035_rep6_generated.cif` |
| `f035_rep7` | ✅ 通过 | 变化 | `S30N` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep365/f035/inference_samples/design_P12_ADI-98218_rep365__f035_rep7/design_P12_ADI-98218_rep365__f035_rep7_generated.cif` |
| `f035_rep8` | ✅ 通过 | 变化 | `T52N, A103S` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep365/f035/inference_samples/design_P12_ADI-98218_rep365__f035_rep8/design_P12_ADI-98218_rep365__f035_rep8_generated.cif` |
| `f035_rep9` | ✅ 通过 | 变化 | `S27D, A103N` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep365/f035/inference_samples/design_P12_ADI-98218_rep365__f035_rep9/design_P12_ADI-98218_rep365__f035_rep9_generated.cif` |
| `f035_rep10` | ✅ 通过 | 变化 | `S27Q` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep365/f035/inference_samples/design_P12_ADI-98218_rep365__f035_rep10/design_P12_ADI-98218_rep365__f035_rep10_generated.cif` |
| `f035_rep11` | ❌ 未通过 | 变化 | `S27F` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep365/f035/inference_samples/design_P12_ADI-98218_rep365__f035_rep11/design_P12_ADI-98218_rep365__f035_rep11_generated.cif` |

**通过筛选的子代中，与父本序列相同的：**

`f015_rep3`, `f015_rep4`, `f015_rep5`, `f015_rep7`, `f015_rep8`, `f015_rep10`, `f015_rep11`, `f025_rep3`（共 8 个，序列完全相同，即父本序列：）

```
EVQLLESGGGLVQPGGSLRLSCAASGSSVSSYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATYVGNAPDVSWGQGTLVTVSS
```

**通过筛选的子代中，与父本序列不同的：**

| 子代 | 差异 | 子代序列 | 同一性 |
|---|---|---|---:|
| `f015_rep6` | `S28D` | `EVQLLESGGGLVQPGGSLRLSCAASGSDVSSYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATYVGNAPDVSWGQGTLVTVSS` | 99.2% |
| `f025_rep0` | `S27D, S31N, A103S` | `EVQLLESGGGLVQPGGSLRLSCAASGDSVSNYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATYVGNSPDVSWGQGTLVTVSS` | 97.5% |
| `f025_rep2` | `S27D` | `EVQLLESGGGLVQPGGSLRLSCAASGDSVSSYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATYVGNAPDVSWGQGTLVTVSS` | 99.2% |
| `f025_rep5` | `S28N` | `EVQLLESGGGLVQPGGSLRLSCAASGSNVSSYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATYVGNAPDVSWGQGTLVTVSS` | 99.2% |
| `f025_rep6` | `S31D, D105Q` | `EVQLLESGGGLVQPGGSLRLSCAASGSSVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATYVGNAPQVSWGQGTLVTVSS` | 98.3% |
| `f025_rep7` | `S31N` | `EVQLLESGGGLVQPGGSLRLSCAASGSSVSNYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATYVGNAPDVSWGQGTLVTVSS` | 99.2% |
| `f025_rep8` | `S31D` | `EVQLLESGGGLVQPGGSLRLSCAASGSSVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATYVGNAPDVSWGQGTLVTVSS` | 99.2% |
| `f025_rep9` | `S31N` | `EVQLLESGGGLVQPGGSLRLSCAASGSSVSNYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATYVGNAPDVSWGQGTLVTVSS` | 99.2% |
| `f035_rep6` | `S27D, S31N, A103G` | `EVQLLESGGGLVQPGGSLRLSCAASGDSVSNYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATYVGNGPDVSWGQGTLVTVSS` | 97.5% |
| `f035_rep7` | `S30N` | `EVQLLESGGGLVQPGGSLRLSCAASGSSVNSYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATYVGNAPDVSWGQGTLVTVSS` | 99.2% |
| `f035_rep8` | `T52N, A103S` | `EVQLLESGGGLVQPGGSLRLSCAASGSSVSSYVMGWYRQAPGKQREFVSAINSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATYVGNSPDVSWGQGTLVTVSS` | 98.3% |
| `f035_rep9` | `S27D, A103N` | `EVQLLESGGGLVQPGGSLRLSCAASGDSVSSYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATYVGNNPDVSWGQGTLVTVSS` | 98.3% |
| `f035_rep10` | `S27Q` | `EVQLLESGGGLVQPGGSLRLSCAASGQSVSSYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATYVGNAPDVSWGQGTLVTVSS` | 99.2% |

**通过筛选的子代之间，序列彼此相同的分组：**

- 组 1（8 个，= 父本序列）：`f015_rep3`, `f015_rep4`, `f015_rep5`, `f015_rep7`, `f015_rep8`, `f015_rep10`, `f015_rep11`, `f025_rep3`
- 组 2（2 个，不同于父本）：`f025_rep7`, `f025_rep9`

> 未通过的 15 个子代中，3 个序列与父本相同（序列没变但结构指标未达标，说明失败来自折叠/评估波动而非序列设计）。

### 7. 父本 `p445`（G6，design_P12_ADI-98218_rep445，rep445，b05）

- 父本序列路径：`4_expend_generate/scale/P12/ADI-98218/batch05_seed58/inference_samples/CD3__ADI-98218__P12_rep445/CD3__ADI-98218__P12_rep445_generated.cif`
- 父本序列：118 aa，sha256 `6706c1ebe95e8f2d…`；CDR1 `SGSAVSDY` / CDR2 `AITSGGDTDY` / CDR3 `CNATRVYPSPSV`
- 子代根目录：`6_refine_eval/refine_output/design_P12_ADI-98218_rep445/`
- 通过筛选：**23/36**（其中与父本序列相同 10 个、有变化 13 个；通过者含 13 种唯一序列）

| 子代 | 筛选 | vs 父本 | 差异 | 相对路径 |
|---|---|---|---|---|
| `f015_rep0` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep445/f015/inference_samples/design_P12_ADI-98218_rep445__f015_rep0/design_P12_ADI-98218_rep445__f015_rep0_generated.cif` |
| `f015_rep1` | ✅ 通过 | 变化 | `Y101N` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep445/f015/inference_samples/design_P12_ADI-98218_rep445__f015_rep1/design_P12_ADI-98218_rep445__f015_rep1_generated.cif` |
| `f015_rep2` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep445/f015/inference_samples/design_P12_ADI-98218_rep445__f015_rep2/design_P12_ADI-98218_rep445__f015_rep2_generated.cif` |
| `f015_rep3` | ❌ 未通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep445/f015/inference_samples/design_P12_ADI-98218_rep445__f015_rep3/design_P12_ADI-98218_rep445__f015_rep3_generated.cif` |
| `f015_rep4` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep445/f015/inference_samples/design_P12_ADI-98218_rep445__f015_rep4/design_P12_ADI-98218_rep445__f015_rep4_generated.cif` |
| `f015_rep5` | ❌ 未通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep445/f015/inference_samples/design_P12_ADI-98218_rep445__f015_rep5/design_P12_ADI-98218_rep445__f015_rep5_generated.cif` |
| `f015_rep6` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep445/f015/inference_samples/design_P12_ADI-98218_rep445__f015_rep6/design_P12_ADI-98218_rep445__f015_rep6_generated.cif` |
| `f015_rep7` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep445/f015/inference_samples/design_P12_ADI-98218_rep445__f015_rep7/design_P12_ADI-98218_rep445__f015_rep7_generated.cif` |
| `f015_rep8` | ❌ 未通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep445/f015/inference_samples/design_P12_ADI-98218_rep445__f015_rep8/design_P12_ADI-98218_rep445__f015_rep8_generated.cif` |
| `f015_rep9` | ❌ 未通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep445/f015/inference_samples/design_P12_ADI-98218_rep445__f015_rep9/design_P12_ADI-98218_rep445__f015_rep9_generated.cif` |
| `f015_rep10` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep445/f015/inference_samples/design_P12_ADI-98218_rep445__f015_rep10/design_P12_ADI-98218_rep445__f015_rep10_generated.cif` |
| `f015_rep11` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep445/f015/inference_samples/design_P12_ADI-98218_rep445__f015_rep11/design_P12_ADI-98218_rep445__f015_rep11_generated.cif` |
| `f025_rep0` | ✅ 通过 | 变化 | `D31E` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep445/f025/inference_samples/design_P12_ADI-98218_rep445__f025_rep0/design_P12_ADI-98218_rep445__f025_rep0_generated.cif` |
| `f025_rep1` | ❌ 未通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep445/f025/inference_samples/design_P12_ADI-98218_rep445__f025_rep1/design_P12_ADI-98218_rep445__f025_rep1_generated.cif` |
| `f025_rep2` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep445/f025/inference_samples/design_P12_ADI-98218_rep445__f025_rep2/design_P12_ADI-98218_rep445__f025_rep2_generated.cif` |
| `f025_rep3` | ✅ 通过 | 变化 | `S27T` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep445/f025/inference_samples/design_P12_ADI-98218_rep445__f025_rep3/design_P12_ADI-98218_rep445__f025_rep3_generated.cif` |
| `f025_rep4` | ✅ 通过 | 变化 | `S103N` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep445/f025/inference_samples/design_P12_ADI-98218_rep445__f025_rep4/design_P12_ADI-98218_rep445__f025_rep4_generated.cif` |
| `f025_rep5` | ❌ 未通过 | 变化 | `S27D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep445/f025/inference_samples/design_P12_ADI-98218_rep445__f025_rep5/design_P12_ADI-98218_rep445__f025_rep5_generated.cif` |
| `f025_rep6` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep445/f025/inference_samples/design_P12_ADI-98218_rep445__f025_rep6/design_P12_ADI-98218_rep445__f025_rep6_generated.cif` |
| `f025_rep7` | ✅ 通过 | 变化 | `S27D, T52D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep445/f025/inference_samples/design_P12_ADI-98218_rep445__f025_rep7/design_P12_ADI-98218_rep445__f025_rep7_generated.cif` |
| `f025_rep8` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep445/f025/inference_samples/design_P12_ADI-98218_rep445__f025_rep8/design_P12_ADI-98218_rep445__f025_rep8_generated.cif` |
| `f025_rep9` | ❌ 未通过 | 变化 | `S27L` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep445/f025/inference_samples/design_P12_ADI-98218_rep445__f025_rep9/design_P12_ADI-98218_rep445__f025_rep9_generated.cif` |
| `f025_rep10` | ✅ 通过 | 变化 | `D31S` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep445/f025/inference_samples/design_P12_ADI-98218_rep445__f025_rep10/design_P12_ADI-98218_rep445__f025_rep10_generated.cif` |
| `f025_rep11` | ✅ 通过 | 变化 | `S27D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep445/f025/inference_samples/design_P12_ADI-98218_rep445__f025_rep11/design_P12_ADI-98218_rep445__f025_rep11_generated.cif` |
| `f035_rep0` | ❌ 未通过 | 变化 | `S27N, S103T` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep445/f035/inference_samples/design_P12_ADI-98218_rep445__f035_rep0/design_P12_ADI-98218_rep445__f035_rep0_generated.cif` |
| `f035_rep1` | ✅ 通过 | 变化 | `S27T, S103T, S105N` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep445/f035/inference_samples/design_P12_ADI-98218_rep445__f035_rep1/design_P12_ADI-98218_rep445__f035_rep1_generated.cif` |
| `f035_rep2` | ❌ 未通过 | 变化 | `S27E, S30L, A50G` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep445/f035/inference_samples/design_P12_ADI-98218_rep445__f035_rep2/design_P12_ADI-98218_rep445__f035_rep2_generated.cif` |
| `f035_rep3` | ✅ 通过 | 变化 | `Y101N, S103A` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep445/f035/inference_samples/design_P12_ADI-98218_rep445__f035_rep3/design_P12_ADI-98218_rep445__f035_rep3_generated.cif` |
| `f035_rep4` | ✅ 通过 | 变化 | `S27D, T52D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep445/f035/inference_samples/design_P12_ADI-98218_rep445__f035_rep4/design_P12_ADI-98218_rep445__f035_rep4_generated.cif` |
| `f035_rep5` | ❌ 未通过 | 变化 | `A28T` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep445/f035/inference_samples/design_P12_ADI-98218_rep445__f035_rep5/design_P12_ADI-98218_rep445__f035_rep5_generated.cif` |
| `f035_rep6` | ✅ 通过 | 变化 | `P104A, S105D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep445/f035/inference_samples/design_P12_ADI-98218_rep445__f035_rep6/design_P12_ADI-98218_rep445__f035_rep6_generated.cif` |
| `f035_rep7` | ✅ 通过 | 变化 | `S27D, T52D, S105D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep445/f035/inference_samples/design_P12_ADI-98218_rep445__f035_rep7/design_P12_ADI-98218_rep445__f035_rep7_generated.cif` |
| `f035_rep8` | ❌ 未通过 | 变化 | `A28S, V100T, S105N` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep445/f035/inference_samples/design_P12_ADI-98218_rep445__f035_rep8/design_P12_ADI-98218_rep445__f035_rep8_generated.cif` |
| `f035_rep9` | ❌ 未通过 | 变化 | `S27D, S30N, S103T` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep445/f035/inference_samples/design_P12_ADI-98218_rep445__f035_rep9/design_P12_ADI-98218_rep445__f035_rep9_generated.cif` |
| `f035_rep10` | ✅ 通过 | 变化 | `S27D, S103T` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep445/f035/inference_samples/design_P12_ADI-98218_rep445__f035_rep10/design_P12_ADI-98218_rep445__f035_rep10_generated.cif` |
| `f035_rep11` | ❌ 未通过 | 变化 | `S27T` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep445/f035/inference_samples/design_P12_ADI-98218_rep445__f035_rep11/design_P12_ADI-98218_rep445__f035_rep11_generated.cif` |

**通过筛选的子代中，与父本序列相同的：**

`f015_rep0`, `f015_rep2`, `f015_rep4`, `f015_rep6`, `f015_rep7`, `f015_rep10`, `f015_rep11`, `f025_rep2`, `f025_rep6`, `f025_rep8`（共 10 个，序列完全相同，即父本序列：）

```
EVQLLESGGGLVQPGGSLRLSCAASGSAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVYPSPSVSWGQGTLVTVSS
```

**通过筛选的子代中，与父本序列不同的：**

| 子代 | 差异 | 子代序列 | 同一性 |
|---|---|---|---:|
| `f015_rep1` | `Y101N` | `EVQLLESGGGLVQPGGSLRLSCAASGSAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVNPSPSVSWGQGTLVTVSS` | 99.2% |
| `f025_rep0` | `D31E` | `EVQLLESGGGLVQPGGSLRLSCAASGSAVSEYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVYPSPSVSWGQGTLVTVSS` | 99.2% |
| `f025_rep3` | `S27T` | `EVQLLESGGGLVQPGGSLRLSCAASGTAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVYPSPSVSWGQGTLVTVSS` | 99.2% |
| `f025_rep4` | `S103N` | `EVQLLESGGGLVQPGGSLRLSCAASGSAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVYPNPSVSWGQGTLVTVSS` | 99.2% |
| `f025_rep7` | `S27D, T52D` | `EVQLLESGGGLVQPGGSLRLSCAASGDAVSDYVMGWYRQAPGKQREFVSAIDSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVYPSPSVSWGQGTLVTVSS` | 98.3% |
| `f025_rep10` | `D31S` | `EVQLLESGGGLVQPGGSLRLSCAASGSAVSSYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVYPSPSVSWGQGTLVTVSS` | 99.2% |
| `f025_rep11` | `S27D` | `EVQLLESGGGLVQPGGSLRLSCAASGDAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVYPSPSVSWGQGTLVTVSS` | 99.2% |
| `f035_rep1` | `S27T, S103T, S105N` | `EVQLLESGGGLVQPGGSLRLSCAASGTAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVYPTPNVSWGQGTLVTVSS` | 97.5% |
| `f035_rep3` | `Y101N, S103A` | `EVQLLESGGGLVQPGGSLRLSCAASGSAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVNPAPSVSWGQGTLVTVSS` | 98.3% |
| `f035_rep4` | `S27D, T52D` | `EVQLLESGGGLVQPGGSLRLSCAASGDAVSDYVMGWYRQAPGKQREFVSAIDSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVYPSPSVSWGQGTLVTVSS` | 98.3% |
| `f035_rep6` | `P104A, S105D` | `EVQLLESGGGLVQPGGSLRLSCAASGSAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVYPSADVSWGQGTLVTVSS` | 98.3% |
| `f035_rep7` | `S27D, T52D, S105D` | `EVQLLESGGGLVQPGGSLRLSCAASGDAVSDYVMGWYRQAPGKQREFVSAIDSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVYPSPDVSWGQGTLVTVSS` | 97.5% |
| `f035_rep10` | `S27D, S103T` | `EVQLLESGGGLVQPGGSLRLSCAASGDAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVYPTPSVSWGQGTLVTVSS` | 98.3% |

**通过筛选的子代之间，序列彼此相同的分组：**

- 组 1（10 个，= 父本序列）：`f015_rep0`, `f015_rep2`, `f015_rep4`, `f015_rep6`, `f015_rep7`, `f015_rep10`, `f015_rep11`, `f025_rep2`, `f025_rep6`, `f025_rep8`
- 组 2（2 个，不同于父本）：`f025_rep7`, `f035_rep4`

> 未通过的 13 个子代中，5 个序列与父本相同（序列没变但结构指标未达标，说明失败来自折叠/评估波动而非序列设计）。

### 8. 父本 `p194`（G5，design_P12_ADI-98218_rep194，rep194，b02）

- 父本序列路径：`4_expend_generate/scale/P12/ADI-98218/batch02_seed46/inference_samples/CD3__ADI-98218__P12_rep194/CD3__ADI-98218__P12_rep194_generated.cif`
- 父本序列：118 aa，sha256 `1dbfc58615e6713e…`；CDR1 `SGSSVSSY` / CDR2 `AITSGGDTDY` / CDR3 `CNATYVGNAPDV`
- 同序列父本：`p365`（父本序列完全相同）
- 子代根目录：`6_refine_eval/refine_output/design_P12_ADI-98218_rep194/`
- 通过筛选：**29/36**（其中与父本序列相同 11 个、有变化 18 个；通过者含 18 种唯一序列）

| 子代 | 筛选 | vs 父本 | 差异 | 相对路径 |
|---|---|---|---|---|
| `f015_rep0` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep194/f015/inference_samples/design_P12_ADI-98218_rep194__f015_rep0/design_P12_ADI-98218_rep194__f015_rep0_generated.cif` |
| `f015_rep1` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep194/f015/inference_samples/design_P12_ADI-98218_rep194__f015_rep1/design_P12_ADI-98218_rep194__f015_rep1_generated.cif` |
| `f015_rep2` | ✅ 通过 | 变化 | `T98S` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep194/f015/inference_samples/design_P12_ADI-98218_rep194__f015_rep2/design_P12_ADI-98218_rep194__f015_rep2_generated.cif` |
| `f015_rep3` | ✅ 通过 | 变化 | `S30D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep194/f015/inference_samples/design_P12_ADI-98218_rep194__f015_rep3/design_P12_ADI-98218_rep194__f015_rep3_generated.cif` |
| `f015_rep4` | ❌ 未通过 | 变化 | `S31D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep194/f015/inference_samples/design_P12_ADI-98218_rep194__f015_rep4/design_P12_ADI-98218_rep194__f015_rep4_generated.cif` |
| `f015_rep5` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep194/f015/inference_samples/design_P12_ADI-98218_rep194__f015_rep5/design_P12_ADI-98218_rep194__f015_rep5_generated.cif` |
| `f015_rep6` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep194/f015/inference_samples/design_P12_ADI-98218_rep194__f015_rep6/design_P12_ADI-98218_rep194__f015_rep6_generated.cif` |
| `f015_rep7` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep194/f015/inference_samples/design_P12_ADI-98218_rep194__f015_rep7/design_P12_ADI-98218_rep194__f015_rep7_generated.cif` |
| `f015_rep8` | ✅ 通过 | 变化 | `S31N` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep194/f015/inference_samples/design_P12_ADI-98218_rep194__f015_rep8/design_P12_ADI-98218_rep194__f015_rep8_generated.cif` |
| `f015_rep9` | ✅ 通过 | 变化 | `Y99F` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep194/f015/inference_samples/design_P12_ADI-98218_rep194__f015_rep9/design_P12_ADI-98218_rep194__f015_rep9_generated.cif` |
| `f015_rep10` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep194/f015/inference_samples/design_P12_ADI-98218_rep194__f015_rep10/design_P12_ADI-98218_rep194__f015_rep10_generated.cif` |
| `f015_rep11` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep194/f015/inference_samples/design_P12_ADI-98218_rep194__f015_rep11/design_P12_ADI-98218_rep194__f015_rep11_generated.cif` |
| `f025_rep0` | ❌ 未通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep194/f025/inference_samples/design_P12_ADI-98218_rep194__f025_rep0/design_P12_ADI-98218_rep194__f025_rep0_generated.cif` |
| `f025_rep1` | ✅ 通过 | 变化 | `S31N` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep194/f025/inference_samples/design_P12_ADI-98218_rep194__f025_rep1/design_P12_ADI-98218_rep194__f025_rep1_generated.cif` |
| `f025_rep2` | ❌ 未通过 | 变化 | `D105S` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep194/f025/inference_samples/design_P12_ADI-98218_rep194__f025_rep2/design_P12_ADI-98218_rep194__f025_rep2_generated.cif` |
| `f025_rep3` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep194/f025/inference_samples/design_P12_ADI-98218_rep194__f025_rep3/design_P12_ADI-98218_rep194__f025_rep3_generated.cif` |
| `f025_rep4` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep194/f025/inference_samples/design_P12_ADI-98218_rep194__f025_rep4/design_P12_ADI-98218_rep194__f025_rep4_generated.cif` |
| `f025_rep5` | ✅ 通过 | 变化 | `S27T, I51V` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep194/f025/inference_samples/design_P12_ADI-98218_rep194__f025_rep5/design_P12_ADI-98218_rep194__f025_rep5_generated.cif` |
| `f025_rep6` | ❌ 未通过 | 变化 | `S27T, S28N` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep194/f025/inference_samples/design_P12_ADI-98218_rep194__f025_rep6/design_P12_ADI-98218_rep194__f025_rep6_generated.cif` |
| `f025_rep7` | ✅ 通过 | 变化 | `S31D, I51V` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep194/f025/inference_samples/design_P12_ADI-98218_rep194__f025_rep7/design_P12_ADI-98218_rep194__f025_rep7_generated.cif` |
| `f025_rep8` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep194/f025/inference_samples/design_P12_ADI-98218_rep194__f025_rep8/design_P12_ADI-98218_rep194__f025_rep8_generated.cif` |
| `f025_rep9` | ❌ 未通过 | 变化 | `S31D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep194/f025/inference_samples/design_P12_ADI-98218_rep194__f025_rep9/design_P12_ADI-98218_rep194__f025_rep9_generated.cif` |
| `f025_rep10` | ✅ 通过 | 变化 | `S31D, I51V, A103S` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep194/f025/inference_samples/design_P12_ADI-98218_rep194__f025_rep10/design_P12_ADI-98218_rep194__f025_rep10_generated.cif` |
| `f025_rep11` | ✅ 通过 | 变化 | `A103S` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep194/f025/inference_samples/design_P12_ADI-98218_rep194__f025_rep11/design_P12_ADI-98218_rep194__f025_rep11_generated.cif` |
| `f035_rep0` | ✅ 通过 | 变化 | `S27D, S28N, T52N` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep194/f035/inference_samples/design_P12_ADI-98218_rep194__f035_rep0/design_P12_ADI-98218_rep194__f035_rep0_generated.cif` |
| `f035_rep1` | ✅ 通过 | 变化 | `S27E, S28G, S31D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep194/f035/inference_samples/design_P12_ADI-98218_rep194__f035_rep1/design_P12_ADI-98218_rep194__f035_rep1_generated.cif` |
| `f035_rep2` | ✅ 通过 | 变化 | `S27Q` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep194/f035/inference_samples/design_P12_ADI-98218_rep194__f035_rep2/design_P12_ADI-98218_rep194__f035_rep2_generated.cif` |
| `f035_rep3` | ✅ 通过 | 变化 | `S27N, T98V` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep194/f035/inference_samples/design_P12_ADI-98218_rep194__f035_rep3/design_P12_ADI-98218_rep194__f035_rep3_generated.cif` |
| `f035_rep4` | ✅ 通过 | 变化 | `S27L, S28N` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep194/f035/inference_samples/design_P12_ADI-98218_rep194__f035_rep4/design_P12_ADI-98218_rep194__f035_rep4_generated.cif` |
| `f035_rep5` | ✅ 通过 | 变化 | `N102I` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep194/f035/inference_samples/design_P12_ADI-98218_rep194__f035_rep5/design_P12_ADI-98218_rep194__f035_rep5_generated.cif` |
| `f035_rep6` | ✅ 通过 | 变化 | `S27D, S28N, S31N, T52D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep194/f035/inference_samples/design_P12_ADI-98218_rep194__f035_rep6/design_P12_ADI-98218_rep194__f035_rep6_generated.cif` |
| `f035_rep7` | ❌ 未通过 | 变化 | `S27D, S30Q, S31N` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep194/f035/inference_samples/design_P12_ADI-98218_rep194__f035_rep7/design_P12_ADI-98218_rep194__f035_rep7_generated.cif` |
| `f035_rep8` | ✅ 通过 | 变化 | `S27Y` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep194/f035/inference_samples/design_P12_ADI-98218_rep194__f035_rep8/design_P12_ADI-98218_rep194__f035_rep8_generated.cif` |
| `f035_rep9` | ❌ 未通过 | 变化 | `S27F, N102I, D105A` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep194/f035/inference_samples/design_P12_ADI-98218_rep194__f035_rep9/design_P12_ADI-98218_rep194__f035_rep9_generated.cif` |
| `f035_rep10` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep194/f035/inference_samples/design_P12_ADI-98218_rep194__f035_rep10/design_P12_ADI-98218_rep194__f035_rep10_generated.cif` |
| `f035_rep11` | ✅ 通过 | 变化 | `S28N, S31D, T98V` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep194/f035/inference_samples/design_P12_ADI-98218_rep194__f035_rep11/design_P12_ADI-98218_rep194__f035_rep11_generated.cif` |

**通过筛选的子代中，与父本序列相同的：**

`f015_rep0`, `f015_rep1`, `f015_rep5`, `f015_rep6`, `f015_rep7`, `f015_rep10`, `f015_rep11`, `f025_rep3`, `f025_rep4`, `f025_rep8`, `f035_rep10`（共 11 个，序列完全相同，即父本序列：）

```
EVQLLESGGGLVQPGGSLRLSCAASGSSVSSYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATYVGNAPDVSWGQGTLVTVSS
```

**通过筛选的子代中，与父本序列不同的：**

| 子代 | 差异 | 子代序列 | 同一性 |
|---|---|---|---:|
| `f015_rep2` | `T98S` | `EVQLLESGGGLVQPGGSLRLSCAASGSSVSSYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNASYVGNAPDVSWGQGTLVTVSS` | 99.2% |
| `f015_rep3` | `S30D` | `EVQLLESGGGLVQPGGSLRLSCAASGSSVDSYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATYVGNAPDVSWGQGTLVTVSS` | 99.2% |
| `f015_rep8` | `S31N` | `EVQLLESGGGLVQPGGSLRLSCAASGSSVSNYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATYVGNAPDVSWGQGTLVTVSS` | 99.2% |
| `f015_rep9` | `Y99F` | `EVQLLESGGGLVQPGGSLRLSCAASGSSVSSYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATFVGNAPDVSWGQGTLVTVSS` | 99.2% |
| `f025_rep1` | `S31N` | `EVQLLESGGGLVQPGGSLRLSCAASGSSVSNYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATYVGNAPDVSWGQGTLVTVSS` | 99.2% |
| `f025_rep5` | `S27T, I51V` | `EVQLLESGGGLVQPGGSLRLSCAASGTSVSSYVMGWYRQAPGKQREFVSAVTSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATYVGNAPDVSWGQGTLVTVSS` | 98.3% |
| `f025_rep7` | `S31D, I51V` | `EVQLLESGGGLVQPGGSLRLSCAASGSSVSDYVMGWYRQAPGKQREFVSAVTSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATYVGNAPDVSWGQGTLVTVSS` | 98.3% |
| `f025_rep10` | `S31D, I51V, A103S` | `EVQLLESGGGLVQPGGSLRLSCAASGSSVSDYVMGWYRQAPGKQREFVSAVTSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATYVGNSPDVSWGQGTLVTVSS` | 97.5% |
| `f025_rep11` | `A103S` | `EVQLLESGGGLVQPGGSLRLSCAASGSSVSSYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATYVGNSPDVSWGQGTLVTVSS` | 99.2% |
| `f035_rep0` | `S27D, S28N, T52N` | `EVQLLESGGGLVQPGGSLRLSCAASGDNVSSYVMGWYRQAPGKQREFVSAINSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATYVGNAPDVSWGQGTLVTVSS` | 97.5% |
| `f035_rep1` | `S27E, S28G, S31D` | `EVQLLESGGGLVQPGGSLRLSCAASGEGVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATYVGNAPDVSWGQGTLVTVSS` | 97.5% |
| `f035_rep2` | `S27Q` | `EVQLLESGGGLVQPGGSLRLSCAASGQSVSSYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATYVGNAPDVSWGQGTLVTVSS` | 99.2% |
| `f035_rep3` | `S27N, T98V` | `EVQLLESGGGLVQPGGSLRLSCAASGNSVSSYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVYVGNAPDVSWGQGTLVTVSS` | 98.3% |
| `f035_rep4` | `S27L, S28N` | `EVQLLESGGGLVQPGGSLRLSCAASGLNVSSYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATYVGNAPDVSWGQGTLVTVSS` | 98.3% |
| `f035_rep5` | `N102I` | `EVQLLESGGGLVQPGGSLRLSCAASGSSVSSYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATYVGIAPDVSWGQGTLVTVSS` | 99.2% |
| `f035_rep6` | `S27D, S28N, S31N, T52D` | `EVQLLESGGGLVQPGGSLRLSCAASGDNVSNYVMGWYRQAPGKQREFVSAIDSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATYVGNAPDVSWGQGTLVTVSS` | 96.6% |
| `f035_rep8` | `S27Y` | `EVQLLESGGGLVQPGGSLRLSCAASGYSVSSYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATYVGNAPDVSWGQGTLVTVSS` | 99.2% |
| `f035_rep11` | `S28N, S31D, T98V` | `EVQLLESGGGLVQPGGSLRLSCAASGSNVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVYVGNAPDVSWGQGTLVTVSS` | 97.5% |

**通过筛选的子代之间，序列彼此相同的分组：**

- 组 1（11 个，= 父本序列）：`f015_rep0`, `f015_rep1`, `f015_rep5`, `f015_rep6`, `f015_rep7`, `f015_rep10`, `f015_rep11`, `f025_rep3`, `f025_rep4`, `f025_rep8`, `f035_rep10`
- 组 2（2 个，不同于父本）：`f015_rep8`, `f025_rep1`

> 未通过的 7 个子代中，1 个序列与父本相同（序列没变但结构指标未达标，说明失败来自折叠/评估波动而非序列设计）。

### 9. 父本 `p496`（G7，design_P12_ADI-98218_rep496，rep496，b05）

- 父本序列路径：`4_expend_generate/scale/P12/ADI-98218/batch05_seed58/inference_samples/CD3__ADI-98218__P12_rep496/CD3__ADI-98218__P12_rep496_generated.cif`
- 父本序列：118 aa，sha256 `ccbee918f949d8f0…`；CDR1 `SGSAVSDY` / CDR2 `AITSGGDTDY` / CDR3 `CNATRVSPSPDV`
- 子代根目录：`6_refine_eval/refine_output/design_P12_ADI-98218_rep496/`
- 通过筛选：**36/36**（其中与父本序列相同 13 个、有变化 23 个；通过者含 21 种唯一序列）

| 子代 | 筛选 | vs 父本 | 差异 | 相对路径 |
|---|---|---|---|---|
| `f015_rep0` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep496/f015/inference_samples/design_P12_ADI-98218_rep496__f015_rep0/design_P12_ADI-98218_rep496__f015_rep0_generated.cif` |
| `f015_rep1` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep496/f015/inference_samples/design_P12_ADI-98218_rep496__f015_rep1/design_P12_ADI-98218_rep496__f015_rep1_generated.cif` |
| `f015_rep2` | ✅ 通过 | 变化 | `S103D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep496/f015/inference_samples/design_P12_ADI-98218_rep496__f015_rep2/design_P12_ADI-98218_rep496__f015_rep2_generated.cif` |
| `f015_rep3` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep496/f015/inference_samples/design_P12_ADI-98218_rep496__f015_rep3/design_P12_ADI-98218_rep496__f015_rep3_generated.cif` |
| `f015_rep4` | ✅ 通过 | 变化 | `D58N` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep496/f015/inference_samples/design_P12_ADI-98218_rep496__f015_rep4/design_P12_ADI-98218_rep496__f015_rep4_generated.cif` |
| `f015_rep5` | ✅ 通过 | 变化 | `S27T` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep496/f015/inference_samples/design_P12_ADI-98218_rep496__f015_rep5/design_P12_ADI-98218_rep496__f015_rep5_generated.cif` |
| `f015_rep6` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep496/f015/inference_samples/design_P12_ADI-98218_rep496__f015_rep6/design_P12_ADI-98218_rep496__f015_rep6_generated.cif` |
| `f015_rep7` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep496/f015/inference_samples/design_P12_ADI-98218_rep496__f015_rep7/design_P12_ADI-98218_rep496__f015_rep7_generated.cif` |
| `f015_rep8` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep496/f015/inference_samples/design_P12_ADI-98218_rep496__f015_rep8/design_P12_ADI-98218_rep496__f015_rep8_generated.cif` |
| `f015_rep9` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep496/f015/inference_samples/design_P12_ADI-98218_rep496__f015_rep9/design_P12_ADI-98218_rep496__f015_rep9_generated.cif` |
| `f015_rep10` | ✅ 通过 | 变化 | `S27T` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep496/f015/inference_samples/design_P12_ADI-98218_rep496__f015_rep10/design_P12_ADI-98218_rep496__f015_rep10_generated.cif` |
| `f015_rep11` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep496/f015/inference_samples/design_P12_ADI-98218_rep496__f015_rep11/design_P12_ADI-98218_rep496__f015_rep11_generated.cif` |
| `f025_rep0` | ✅ 通过 | 变化 | `S101T` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep496/f025/inference_samples/design_P12_ADI-98218_rep496__f025_rep0/design_P12_ADI-98218_rep496__f025_rep0_generated.cif` |
| `f025_rep1` | ✅ 通过 | 变化 | `S27N` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep496/f025/inference_samples/design_P12_ADI-98218_rep496__f025_rep1/design_P12_ADI-98218_rep496__f025_rep1_generated.cif` |
| `f025_rep2` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep496/f025/inference_samples/design_P12_ADI-98218_rep496__f025_rep2/design_P12_ADI-98218_rep496__f025_rep2_generated.cif` |
| `f025_rep3` | ✅ 通过 | 变化 | `S27L` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep496/f025/inference_samples/design_P12_ADI-98218_rep496__f025_rep3/design_P12_ADI-98218_rep496__f025_rep3_generated.cif` |
| `f025_rep4` | ✅ 通过 | 变化 | `S27D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep496/f025/inference_samples/design_P12_ADI-98218_rep496__f025_rep4/design_P12_ADI-98218_rep496__f025_rep4_generated.cif` |
| `f025_rep5` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep496/f025/inference_samples/design_P12_ADI-98218_rep496__f025_rep5/design_P12_ADI-98218_rep496__f025_rep5_generated.cif` |
| `f025_rep6` | ✅ 通过 | 变化 | `S27D, A28S` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep496/f025/inference_samples/design_P12_ADI-98218_rep496__f025_rep6/design_P12_ADI-98218_rep496__f025_rep6_generated.cif` |
| `f025_rep7` | ✅ 通过 | 变化 | `S27N, S103N` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep496/f025/inference_samples/design_P12_ADI-98218_rep496__f025_rep7/design_P12_ADI-98218_rep496__f025_rep7_generated.cif` |
| `f025_rep8` | ✅ 通过 | 变化 | `S27D, D31E, S101T, S103N` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep496/f025/inference_samples/design_P12_ADI-98218_rep496__f025_rep8/design_P12_ADI-98218_rep496__f025_rep8_generated.cif` |
| `f025_rep9` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep496/f025/inference_samples/design_P12_ADI-98218_rep496__f025_rep9/design_P12_ADI-98218_rep496__f025_rep9_generated.cif` |
| `f025_rep10` | ✅ 通过 | 变化 | `S27D, S101A` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep496/f025/inference_samples/design_P12_ADI-98218_rep496__f025_rep10/design_P12_ADI-98218_rep496__f025_rep10_generated.cif` |
| `f025_rep11` | ✅ 通过 | 变化 | `S27T` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep496/f025/inference_samples/design_P12_ADI-98218_rep496__f025_rep11/design_P12_ADI-98218_rep496__f025_rep11_generated.cif` |
| `f035_rep0` | ✅ 通过 | 变化 | `S27D, S30H` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep496/f035/inference_samples/design_P12_ADI-98218_rep496__f035_rep0/design_P12_ADI-98218_rep496__f035_rep0_generated.cif` |
| `f035_rep1` | ✅ 通过 | 变化 | `S27L, T52D, V100T` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep496/f035/inference_samples/design_P12_ADI-98218_rep496__f035_rep1/design_P12_ADI-98218_rep496__f035_rep1_generated.cif` |
| `f035_rep2` | ✅ 通过 | 变化 | `S27D, S101T, S103D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep496/f035/inference_samples/design_P12_ADI-98218_rep496__f035_rep2/design_P12_ADI-98218_rep496__f035_rep2_generated.cif` |
| `f035_rep3` | ✅ 通过 | 变化 | `S27D, A28S` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep496/f035/inference_samples/design_P12_ADI-98218_rep496__f035_rep3/design_P12_ADI-98218_rep496__f035_rep3_generated.cif` |
| `f035_rep4` | ✅ 通过 | 变化 | `S27D, A28S, G54A` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep496/f035/inference_samples/design_P12_ADI-98218_rep496__f035_rep4/design_P12_ADI-98218_rep496__f035_rep4_generated.cif` |
| `f035_rep5` | ✅ 通过 | 变化 | `S27E` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep496/f035/inference_samples/design_P12_ADI-98218_rep496__f035_rep5/design_P12_ADI-98218_rep496__f035_rep5_generated.cif` |
| `f035_rep6` | ✅ 通过 | 变化 | `D31S` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep496/f035/inference_samples/design_P12_ADI-98218_rep496__f035_rep6/design_P12_ADI-98218_rep496__f035_rep6_generated.cif` |
| `f035_rep7` | ✅ 通过 | 变化 | `S27E, S30N` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep496/f035/inference_samples/design_P12_ADI-98218_rep496__f035_rep7/design_P12_ADI-98218_rep496__f035_rep7_generated.cif` |
| `f035_rep8` | ✅ 通过 | 变化 | `S27A` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep496/f035/inference_samples/design_P12_ADI-98218_rep496__f035_rep8/design_P12_ADI-98218_rep496__f035_rep8_generated.cif` |
| `f035_rep9` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep496/f035/inference_samples/design_P12_ADI-98218_rep496__f035_rep9/design_P12_ADI-98218_rep496__f035_rep9_generated.cif` |
| `f035_rep10` | ✅ 通过 | 变化 | `S27Y` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep496/f035/inference_samples/design_P12_ADI-98218_rep496__f035_rep10/design_P12_ADI-98218_rep496__f035_rep10_generated.cif` |
| `f035_rep11` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep496/f035/inference_samples/design_P12_ADI-98218_rep496__f035_rep11/design_P12_ADI-98218_rep496__f035_rep11_generated.cif` |

**通过筛选的子代中，与父本序列相同的：**

`f015_rep0`, `f015_rep1`, `f015_rep3`, `f015_rep6`, `f015_rep7`, `f015_rep8`, `f015_rep9`, `f015_rep11`, `f025_rep2`, `f025_rep5`, `f025_rep9`, `f035_rep9`, `f035_rep11`（共 13 个，序列完全相同，即父本序列：）

```
EVQLLESGGGLVQPGGSLRLSCAASGSAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVSPSPDVSWGQGTLVTVSS
```

**通过筛选的子代中，与父本序列不同的：**

| 子代 | 差异 | 子代序列 | 同一性 |
|---|---|---|---:|
| `f015_rep2` | `S103D` | `EVQLLESGGGLVQPGGSLRLSCAASGSAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVSPDPDVSWGQGTLVTVSS` | 99.2% |
| `f015_rep4` | `D58N` | `EVQLLESGGGLVQPGGSLRLSCAASGSAVSDYVMGWYRQAPGKQREFVSAITSGGDTNYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVSPSPDVSWGQGTLVTVSS` | 99.2% |
| `f015_rep5` | `S27T` | `EVQLLESGGGLVQPGGSLRLSCAASGTAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVSPSPDVSWGQGTLVTVSS` | 99.2% |
| `f015_rep10` | `S27T` | `EVQLLESGGGLVQPGGSLRLSCAASGTAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVSPSPDVSWGQGTLVTVSS` | 99.2% |
| `f025_rep0` | `S101T` | `EVQLLESGGGLVQPGGSLRLSCAASGSAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVTPSPDVSWGQGTLVTVSS` | 99.2% |
| `f025_rep1` | `S27N` | `EVQLLESGGGLVQPGGSLRLSCAASGNAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVSPSPDVSWGQGTLVTVSS` | 99.2% |
| `f025_rep3` | `S27L` | `EVQLLESGGGLVQPGGSLRLSCAASGLAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVSPSPDVSWGQGTLVTVSS` | 99.2% |
| `f025_rep4` | `S27D` | `EVQLLESGGGLVQPGGSLRLSCAASGDAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVSPSPDVSWGQGTLVTVSS` | 99.2% |
| `f025_rep6` | `S27D, A28S` | `EVQLLESGGGLVQPGGSLRLSCAASGDSVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVSPSPDVSWGQGTLVTVSS` | 98.3% |
| `f025_rep7` | `S27N, S103N` | `EVQLLESGGGLVQPGGSLRLSCAASGNAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVSPNPDVSWGQGTLVTVSS` | 98.3% |
| `f025_rep8` | `S27D, D31E, S101T, S103N` | `EVQLLESGGGLVQPGGSLRLSCAASGDAVSEYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVTPNPDVSWGQGTLVTVSS` | 96.6% |
| `f025_rep10` | `S27D, S101A` | `EVQLLESGGGLVQPGGSLRLSCAASGDAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVAPSPDVSWGQGTLVTVSS` | 98.3% |
| `f025_rep11` | `S27T` | `EVQLLESGGGLVQPGGSLRLSCAASGTAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVSPSPDVSWGQGTLVTVSS` | 99.2% |
| `f035_rep0` | `S27D, S30H` | `EVQLLESGGGLVQPGGSLRLSCAASGDAVHDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVSPSPDVSWGQGTLVTVSS` | 98.3% |
| `f035_rep1` | `S27L, T52D, V100T` | `EVQLLESGGGLVQPGGSLRLSCAASGLAVSDYVMGWYRQAPGKQREFVSAIDSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRTSPSPDVSWGQGTLVTVSS` | 97.5% |
| `f035_rep2` | `S27D, S101T, S103D` | `EVQLLESGGGLVQPGGSLRLSCAASGDAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVTPDPDVSWGQGTLVTVSS` | 97.5% |
| `f035_rep3` | `S27D, A28S` | `EVQLLESGGGLVQPGGSLRLSCAASGDSVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVSPSPDVSWGQGTLVTVSS` | 98.3% |
| `f035_rep4` | `S27D, A28S, G54A` | `EVQLLESGGGLVQPGGSLRLSCAASGDSVSDYVMGWYRQAPGKQREFVSAITSAGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVSPSPDVSWGQGTLVTVSS` | 97.5% |
| `f035_rep5` | `S27E` | `EVQLLESGGGLVQPGGSLRLSCAASGEAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVSPSPDVSWGQGTLVTVSS` | 99.2% |
| `f035_rep6` | `D31S` | `EVQLLESGGGLVQPGGSLRLSCAASGSAVSSYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVSPSPDVSWGQGTLVTVSS` | 99.2% |
| `f035_rep7` | `S27E, S30N` | `EVQLLESGGGLVQPGGSLRLSCAASGEAVNDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVSPSPDVSWGQGTLVTVSS` | 98.3% |
| `f035_rep8` | `S27A` | `EVQLLESGGGLVQPGGSLRLSCAASGAAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVSPSPDVSWGQGTLVTVSS` | 99.2% |
| `f035_rep10` | `S27Y` | `EVQLLESGGGLVQPGGSLRLSCAASGYAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVSPSPDVSWGQGTLVTVSS` | 99.2% |

**通过筛选的子代之间，序列彼此相同的分组：**

- 组 1（13 个，= 父本序列）：`f015_rep0`, `f015_rep1`, `f015_rep3`, `f015_rep6`, `f015_rep7`, `f015_rep8`, `f015_rep9`, `f015_rep11`, `f025_rep2`, `f025_rep5`, `f025_rep9`, `f035_rep9`, `f035_rep11`
- 组 2（3 个，不同于父本）：`f015_rep5`, `f015_rep10`, `f025_rep11`
- 组 3（2 个，不同于父本）：`f025_rep6`, `f035_rep3`

> 该父本 36 个子代 **全部通过筛选**。

### 10. 父本 `p358`（G8，design_P12_ADI-98218_rep358，rep358，b04）

- 父本序列路径：`4_expend_generate/scale/P12/ADI-98218/batch04_seed54/inference_samples/CD3__ADI-98218__P12_rep358/CD3__ADI-98218__P12_rep358_generated.cif`
- 父本序列：118 aa，sha256 `60f7e35cc43255a9…`；CDR1 `SGSSVSSY` / CDR2 `AITSGGSTDY` / CDR3 `CNATYVGSAPDV`
- 子代根目录：`6_refine_eval/refine_output/design_P12_ADI-98218_rep358/`
- 通过筛选：**15/36**（其中与父本序列相同 3 个、有变化 12 个；通过者含 13 种唯一序列）

| 子代 | 筛选 | vs 父本 | 差异 | 相对路径 |
|---|---|---|---|---|
| `f015_rep0` | ❌ 未通过 | 变化 | `S102N` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep358/f015/inference_samples/design_P12_ADI-98218_rep358__f015_rep0/design_P12_ADI-98218_rep358__f015_rep0_generated.cif` |
| `f015_rep1` | ✅ 通过 | 变化 | `S31L` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep358/f015/inference_samples/design_P12_ADI-98218_rep358__f015_rep1/design_P12_ADI-98218_rep358__f015_rep1_generated.cif` |
| `f015_rep2` | ❌ 未通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep358/f015/inference_samples/design_P12_ADI-98218_rep358__f015_rep2/design_P12_ADI-98218_rep358__f015_rep2_generated.cif` |
| `f015_rep3` | ❌ 未通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep358/f015/inference_samples/design_P12_ADI-98218_rep358__f015_rep3/design_P12_ADI-98218_rep358__f015_rep3_generated.cif` |
| `f015_rep4` | ❌ 未通过 | 变化 | `S102T` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep358/f015/inference_samples/design_P12_ADI-98218_rep358__f015_rep4/design_P12_ADI-98218_rep358__f015_rep4_generated.cif` |
| `f015_rep5` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep358/f015/inference_samples/design_P12_ADI-98218_rep358__f015_rep5/design_P12_ADI-98218_rep358__f015_rep5_generated.cif` |
| `f015_rep6` | ❌ 未通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep358/f015/inference_samples/design_P12_ADI-98218_rep358__f015_rep6/design_P12_ADI-98218_rep358__f015_rep6_generated.cif` |
| `f015_rep7` | ❌ 未通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep358/f015/inference_samples/design_P12_ADI-98218_rep358__f015_rep7/design_P12_ADI-98218_rep358__f015_rep7_generated.cif` |
| `f015_rep8` | ✅ 通过 | 变化 | `S102N` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep358/f015/inference_samples/design_P12_ADI-98218_rep358__f015_rep8/design_P12_ADI-98218_rep358__f015_rep8_generated.cif` |
| `f015_rep9` | ✅ 通过 | 变化 | `S30D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep358/f015/inference_samples/design_P12_ADI-98218_rep358__f015_rep9/design_P12_ADI-98218_rep358__f015_rep9_generated.cif` |
| `f015_rep10` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep358/f015/inference_samples/design_P12_ADI-98218_rep358__f015_rep10/design_P12_ADI-98218_rep358__f015_rep10_generated.cif` |
| `f015_rep11` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep358/f015/inference_samples/design_P12_ADI-98218_rep358__f015_rep11/design_P12_ADI-98218_rep358__f015_rep11_generated.cif` |
| `f025_rep0` | ✅ 通过 | 变化 | `S27T, D105S` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep358/f025/inference_samples/design_P12_ADI-98218_rep358__f025_rep0/design_P12_ADI-98218_rep358__f025_rep0_generated.cif` |
| `f025_rep1` | ❌ 未通过 | 变化 | `S27D, S28N, S31N` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep358/f025/inference_samples/design_P12_ADI-98218_rep358__f025_rep1/design_P12_ADI-98218_rep358__f025_rep1_generated.cif` |
| `f025_rep2` | ✅ 通过 | 变化 | `S27T` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep358/f025/inference_samples/design_P12_ADI-98218_rep358__f025_rep2/design_P12_ADI-98218_rep358__f025_rep2_generated.cif` |
| `f025_rep3` | ❌ 未通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep358/f025/inference_samples/design_P12_ADI-98218_rep358__f025_rep3/design_P12_ADI-98218_rep358__f025_rep3_generated.cif` |
| `f025_rep4` | ✅ 通过 | 变化 | `S53P, S102T` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep358/f025/inference_samples/design_P12_ADI-98218_rep358__f025_rep4/design_P12_ADI-98218_rep358__f025_rep4_generated.cif` |
| `f025_rep5` | ❌ 未通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep358/f025/inference_samples/design_P12_ADI-98218_rep358__f025_rep5/design_P12_ADI-98218_rep358__f025_rep5_generated.cif` |
| `f025_rep6` | ❌ 未通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep358/f025/inference_samples/design_P12_ADI-98218_rep358__f025_rep6/design_P12_ADI-98218_rep358__f025_rep6_generated.cif` |
| `f025_rep7` | ❌ 未通过 | 变化 | `S27D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep358/f025/inference_samples/design_P12_ADI-98218_rep358__f025_rep7/design_P12_ADI-98218_rep358__f025_rep7_generated.cif` |
| `f025_rep8` | ✅ 通过 | 变化 | `S31D, S56D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep358/f025/inference_samples/design_P12_ADI-98218_rep358__f025_rep8/design_P12_ADI-98218_rep358__f025_rep8_generated.cif` |
| `f025_rep9` | ❌ 未通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep358/f025/inference_samples/design_P12_ADI-98218_rep358__f025_rep9/design_P12_ADI-98218_rep358__f025_rep9_generated.cif` |
| `f025_rep10` | ✅ 通过 | 变化 | `S31L, S102V` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep358/f025/inference_samples/design_P12_ADI-98218_rep358__f025_rep10/design_P12_ADI-98218_rep358__f025_rep10_generated.cif` |
| `f025_rep11` | ✅ 通过 | 变化 | `S56D, S102L` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep358/f025/inference_samples/design_P12_ADI-98218_rep358__f025_rep11/design_P12_ADI-98218_rep358__f025_rep11_generated.cif` |
| `f035_rep0` | ✅ 通过 | 变化 | `S27D, S31N, S56D, S102T` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep358/f035/inference_samples/design_P12_ADI-98218_rep358__f035_rep0/design_P12_ADI-98218_rep358__f035_rep0_generated.cif` |
| `f035_rep1` | ✅ 通过 | 变化 | `S27T, S31D, S56D, S102N, D105S` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep358/f035/inference_samples/design_P12_ADI-98218_rep358__f035_rep1/design_P12_ADI-98218_rep358__f035_rep1_generated.cif` |
| `f035_rep2` | ❌ 未通过 | 变化 | `S27T, S31N, S102T` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep358/f035/inference_samples/design_P12_ADI-98218_rep358__f035_rep2/design_P12_ADI-98218_rep358__f035_rep2_generated.cif` |
| `f035_rep3` | ❌ 未通过 | 变化 | `S102D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep358/f035/inference_samples/design_P12_ADI-98218_rep358__f035_rep3/design_P12_ADI-98218_rep358__f035_rep3_generated.cif` |
| `f035_rep4` | ❌ 未通过 | 变化 | `S27T, S28N, Y99H, S102T` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep358/f035/inference_samples/design_P12_ADI-98218_rep358__f035_rep4/design_P12_ADI-98218_rep358__f035_rep4_generated.cif` |
| `f035_rep5` | ❌ 未通过 | 变化 | `S27T, S28A, S102T` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep358/f035/inference_samples/design_P12_ADI-98218_rep358__f035_rep5/design_P12_ADI-98218_rep358__f035_rep5_generated.cif` |
| `f035_rep6` | ❌ 未通过 | 变化 | `S53A` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep358/f035/inference_samples/design_P12_ADI-98218_rep358__f035_rep6/design_P12_ADI-98218_rep358__f035_rep6_generated.cif` |
| `f035_rep7` | ❌ 未通过 | 变化 | `S27T, S31N` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep358/f035/inference_samples/design_P12_ADI-98218_rep358__f035_rep7/design_P12_ADI-98218_rep358__f035_rep7_generated.cif` |
| `f035_rep8` | ❌ 未通过 | 变化 | `S27T` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep358/f035/inference_samples/design_P12_ADI-98218_rep358__f035_rep8/design_P12_ADI-98218_rep358__f035_rep8_generated.cif` |
| `f035_rep9` | ❌ 未通过 | 变化 | `S27N, S30N, D105A` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep358/f035/inference_samples/design_P12_ADI-98218_rep358__f035_rep9/design_P12_ADI-98218_rep358__f035_rep9_generated.cif` |
| `f035_rep10` | ❌ 未通过 | 变化 | `S27D, S30N, S31R, Y99L, S102T, D105S` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep358/f035/inference_samples/design_P12_ADI-98218_rep358__f035_rep10/design_P12_ADI-98218_rep358__f035_rep10_generated.cif` |
| `f035_rep11` | ✅ 通过 | 变化 | `S27N` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep358/f035/inference_samples/design_P12_ADI-98218_rep358__f035_rep11/design_P12_ADI-98218_rep358__f035_rep11_generated.cif` |

**通过筛选的子代中，与父本序列相同的：**

`f015_rep5`, `f015_rep10`, `f015_rep11`（共 3 个，序列完全相同，即父本序列：）

```
EVQLLESGGGLVQPGGSLRLSCAASGSSVSSYVMGWYRQAPGKQREFVSAITSGGSTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATYVGSAPDVSWGQGTLVTVSS
```

**通过筛选的子代中，与父本序列不同的：**

| 子代 | 差异 | 子代序列 | 同一性 |
|---|---|---|---:|
| `f015_rep1` | `S31L` | `EVQLLESGGGLVQPGGSLRLSCAASGSSVSLYVMGWYRQAPGKQREFVSAITSGGSTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATYVGSAPDVSWGQGTLVTVSS` | 99.2% |
| `f015_rep8` | `S102N` | `EVQLLESGGGLVQPGGSLRLSCAASGSSVSSYVMGWYRQAPGKQREFVSAITSGGSTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATYVGNAPDVSWGQGTLVTVSS` | 99.2% |
| `f015_rep9` | `S30D` | `EVQLLESGGGLVQPGGSLRLSCAASGSSVDSYVMGWYRQAPGKQREFVSAITSGGSTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATYVGSAPDVSWGQGTLVTVSS` | 99.2% |
| `f025_rep0` | `S27T, D105S` | `EVQLLESGGGLVQPGGSLRLSCAASGTSVSSYVMGWYRQAPGKQREFVSAITSGGSTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATYVGSAPSVSWGQGTLVTVSS` | 98.3% |
| `f025_rep2` | `S27T` | `EVQLLESGGGLVQPGGSLRLSCAASGTSVSSYVMGWYRQAPGKQREFVSAITSGGSTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATYVGSAPDVSWGQGTLVTVSS` | 99.2% |
| `f025_rep4` | `S53P, S102T` | `EVQLLESGGGLVQPGGSLRLSCAASGSSVSSYVMGWYRQAPGKQREFVSAITPGGSTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATYVGTAPDVSWGQGTLVTVSS` | 98.3% |
| `f025_rep8` | `S31D, S56D` | `EVQLLESGGGLVQPGGSLRLSCAASGSSVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATYVGSAPDVSWGQGTLVTVSS` | 98.3% |
| `f025_rep10` | `S31L, S102V` | `EVQLLESGGGLVQPGGSLRLSCAASGSSVSLYVMGWYRQAPGKQREFVSAITSGGSTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATYVGVAPDVSWGQGTLVTVSS` | 98.3% |
| `f025_rep11` | `S56D, S102L` | `EVQLLESGGGLVQPGGSLRLSCAASGSSVSSYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATYVGLAPDVSWGQGTLVTVSS` | 98.3% |
| `f035_rep0` | `S27D, S31N, S56D, S102T` | `EVQLLESGGGLVQPGGSLRLSCAASGDSVSNYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATYVGTAPDVSWGQGTLVTVSS` | 96.6% |
| `f035_rep1` | `S27T, S31D, S56D, S102N, D105S` | `EVQLLESGGGLVQPGGSLRLSCAASGTSVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATYVGNAPSVSWGQGTLVTVSS` | 95.8% |
| `f035_rep11` | `S27N` | `EVQLLESGGGLVQPGGSLRLSCAASGNSVSSYVMGWYRQAPGKQREFVSAITSGGSTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATYVGSAPDVSWGQGTLVTVSS` | 99.2% |

**通过筛选的子代之间，序列彼此相同的分组：**

- 组 1（3 个，= 父本序列）：`f015_rep5`, `f015_rep10`, `f015_rep11`

> 未通过的 21 个子代中，8 个序列与父本相同（序列没变但结构指标未达标，说明失败来自折叠/评估波动而非序列设计）。

### 11. 父本 `p467`（G9，design_P12_ADI-98218_rep467，rep467，b05）

- 父本序列路径：`4_expend_generate/scale/P12/ADI-98218/batch05_seed58/inference_samples/CD3__ADI-98218__P12_rep467/CD3__ADI-98218__P12_rep467_generated.cif`
- 父本序列：118 aa，sha256 `aa1d2a0d840e11e3…`；CDR1 `SGSSVSSY` / CDR2 `AITSGGSTDY` / CDR3 `CNAVYVGSNPSV`
- 子代根目录：`6_refine_eval/refine_output/design_P12_ADI-98218_rep467/`
- 通过筛选：**34/36**（其中与父本序列相同 13 个、有变化 21 个；通过者含 20 种唯一序列）

| 子代 | 筛选 | vs 父本 | 差异 | 相对路径 |
|---|---|---|---|---|
| `f015_rep0` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep467/f015/inference_samples/design_P12_ADI-98218_rep467__f015_rep0/design_P12_ADI-98218_rep467__f015_rep0_generated.cif` |
| `f015_rep1` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep467/f015/inference_samples/design_P12_ADI-98218_rep467__f015_rep1/design_P12_ADI-98218_rep467__f015_rep1_generated.cif` |
| `f015_rep2` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep467/f015/inference_samples/design_P12_ADI-98218_rep467__f015_rep2/design_P12_ADI-98218_rep467__f015_rep2_generated.cif` |
| `f015_rep3` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep467/f015/inference_samples/design_P12_ADI-98218_rep467__f015_rep3/design_P12_ADI-98218_rep467__f015_rep3_generated.cif` |
| `f015_rep4` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep467/f015/inference_samples/design_P12_ADI-98218_rep467__f015_rep4/design_P12_ADI-98218_rep467__f015_rep4_generated.cif` |
| `f015_rep5` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep467/f015/inference_samples/design_P12_ADI-98218_rep467__f015_rep5/design_P12_ADI-98218_rep467__f015_rep5_generated.cif` |
| `f015_rep6` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep467/f015/inference_samples/design_P12_ADI-98218_rep467__f015_rep6/design_P12_ADI-98218_rep467__f015_rep6_generated.cif` |
| `f015_rep7` | ✅ 通过 | 变化 | `S28N, S102D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep467/f015/inference_samples/design_P12_ADI-98218_rep467__f015_rep7/design_P12_ADI-98218_rep467__f015_rep7_generated.cif` |
| `f015_rep8` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep467/f015/inference_samples/design_P12_ADI-98218_rep467__f015_rep8/design_P12_ADI-98218_rep467__f015_rep8_generated.cif` |
| `f015_rep9` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep467/f015/inference_samples/design_P12_ADI-98218_rep467__f015_rep9/design_P12_ADI-98218_rep467__f015_rep9_generated.cif` |
| `f015_rep10` | ❌ 未通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep467/f015/inference_samples/design_P12_ADI-98218_rep467__f015_rep10/design_P12_ADI-98218_rep467__f015_rep10_generated.cif` |
| `f015_rep11` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep467/f015/inference_samples/design_P12_ADI-98218_rep467__f015_rep11/design_P12_ADI-98218_rep467__f015_rep11_generated.cif` |
| `f025_rep0` | ✅ 通过 | 变化 | `S102N, S105D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep467/f025/inference_samples/design_P12_ADI-98218_rep467__f025_rep0/design_P12_ADI-98218_rep467__f025_rep0_generated.cif` |
| `f025_rep1` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep467/f025/inference_samples/design_P12_ADI-98218_rep467__f025_rep1/design_P12_ADI-98218_rep467__f025_rep1_generated.cif` |
| `f025_rep2` | ✅ 通过 | 变化 | `S27D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep467/f025/inference_samples/design_P12_ADI-98218_rep467__f025_rep2/design_P12_ADI-98218_rep467__f025_rep2_generated.cif` |
| `f025_rep3` | ✅ 通过 | 变化 | `S31D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep467/f025/inference_samples/design_P12_ADI-98218_rep467__f025_rep3/design_P12_ADI-98218_rep467__f025_rep3_generated.cif` |
| `f025_rep4` | ✅ 通过 | 变化 | `S27T, S28T, S31D, S56D, S102N` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep467/f025/inference_samples/design_P12_ADI-98218_rep467__f025_rep4/design_P12_ADI-98218_rep467__f025_rep4_generated.cif` |
| `f025_rep5` | ✅ 通过 | 变化 | `Y99F` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep467/f025/inference_samples/design_P12_ADI-98218_rep467__f025_rep5/design_P12_ADI-98218_rep467__f025_rep5_generated.cif` |
| `f025_rep6` | ✅ 通过 | 变化 | `S31D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep467/f025/inference_samples/design_P12_ADI-98218_rep467__f025_rep6/design_P12_ADI-98218_rep467__f025_rep6_generated.cif` |
| `f025_rep7` | ✅ 通过 | 变化 | `S56T` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep467/f025/inference_samples/design_P12_ADI-98218_rep467__f025_rep7/design_P12_ADI-98218_rep467__f025_rep7_generated.cif` |
| `f025_rep8` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep467/f025/inference_samples/design_P12_ADI-98218_rep467__f025_rep8/design_P12_ADI-98218_rep467__f025_rep8_generated.cif` |
| `f025_rep9` | ✅ 通过 | 变化 | `S27L, S102V` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep467/f025/inference_samples/design_P12_ADI-98218_rep467__f025_rep9/design_P12_ADI-98218_rep467__f025_rep9_generated.cif` |
| `f025_rep10` | ❌ 未通过 | 变化 | `S31D, S56V` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep467/f025/inference_samples/design_P12_ADI-98218_rep467__f025_rep10/design_P12_ADI-98218_rep467__f025_rep10_generated.cif` |
| `f025_rep11` | ✅ 通过 | 变化 | `S102N` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep467/f025/inference_samples/design_P12_ADI-98218_rep467__f025_rep11/design_P12_ADI-98218_rep467__f025_rep11_generated.cif` |
| `f035_rep0` | ✅ 通过 | 变化 | `S31D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep467/f035/inference_samples/design_P12_ADI-98218_rep467__f035_rep0/design_P12_ADI-98218_rep467__f035_rep0_generated.cif` |
| `f035_rep1` | ✅ 通过 | 变化 | `S31D, S105T` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep467/f035/inference_samples/design_P12_ADI-98218_rep467__f035_rep1/design_P12_ADI-98218_rep467__f035_rep1_generated.cif` |
| `f035_rep2` | ✅ 通过 | 变化 | `S28N, T52D, S56N, V98T, S105D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep467/f035/inference_samples/design_P12_ADI-98218_rep467__f035_rep2/design_P12_ADI-98218_rep467__f035_rep2_generated.cif` |
| `f035_rep3` | ✅ 通过 | 变化 | `S27T, S28D, Y99R, S102N` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep467/f035/inference_samples/design_P12_ADI-98218_rep467__f035_rep3/design_P12_ADI-98218_rep467__f035_rep3_generated.cif` |
| `f035_rep4` | ✅ 通过 | 变化 | `S27D, S105A` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep467/f035/inference_samples/design_P12_ADI-98218_rep467__f035_rep4/design_P12_ADI-98218_rep467__f035_rep4_generated.cif` |
| `f035_rep5` | ✅ 通过 | 变化 | `S27T, S28N, S31D, S102T` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep467/f035/inference_samples/design_P12_ADI-98218_rep467__f035_rep5/design_P12_ADI-98218_rep467__f035_rep5_generated.cif` |
| `f035_rep6` | ✅ 通过 | 变化 | `S27P, S28A, S105E` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep467/f035/inference_samples/design_P12_ADI-98218_rep467__f035_rep6/design_P12_ADI-98218_rep467__f035_rep6_generated.cif` |
| `f035_rep7` | ✅ 通过 | 变化 | `S27D, S30K, S31D, S102N` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep467/f035/inference_samples/design_P12_ADI-98218_rep467__f035_rep7/design_P12_ADI-98218_rep467__f035_rep7_generated.cif` |
| `f035_rep8` | ✅ 通过 | 变化 | `N103D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep467/f035/inference_samples/design_P12_ADI-98218_rep467__f035_rep8/design_P12_ADI-98218_rep467__f035_rep8_generated.cif` |
| `f035_rep9` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep467/f035/inference_samples/design_P12_ADI-98218_rep467__f035_rep9/design_P12_ADI-98218_rep467__f035_rep9_generated.cif` |
| `f035_rep10` | ✅ 通过 | 变化 | `S28N` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep467/f035/inference_samples/design_P12_ADI-98218_rep467__f035_rep10/design_P12_ADI-98218_rep467__f035_rep10_generated.cif` |
| `f035_rep11` | ✅ 通过 | 变化 | `S27T, S28D, Y99L, S105D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep467/f035/inference_samples/design_P12_ADI-98218_rep467__f035_rep11/design_P12_ADI-98218_rep467__f035_rep11_generated.cif` |

**通过筛选的子代中，与父本序列相同的：**

`f015_rep0`, `f015_rep1`, `f015_rep2`, `f015_rep3`, `f015_rep4`, `f015_rep5`, `f015_rep6`, `f015_rep8`, `f015_rep9`, `f015_rep11`, `f025_rep1`, `f025_rep8`, `f035_rep9`（共 13 个，序列完全相同，即父本序列：）

```
EVQLLESGGGLVQPGGSLRLSCAASGSSVSSYVMGWYRQAPGKQREFVSAITSGGSTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVYVGSNPSVSWGQGTLVTVSS
```

**通过筛选的子代中，与父本序列不同的：**

| 子代 | 差异 | 子代序列 | 同一性 |
|---|---|---|---:|
| `f015_rep7` | `S28N, S102D` | `EVQLLESGGGLVQPGGSLRLSCAASGSNVSSYVMGWYRQAPGKQREFVSAITSGGSTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVYVGDNPSVSWGQGTLVTVSS` | 98.3% |
| `f025_rep0` | `S102N, S105D` | `EVQLLESGGGLVQPGGSLRLSCAASGSSVSSYVMGWYRQAPGKQREFVSAITSGGSTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVYVGNNPDVSWGQGTLVTVSS` | 98.3% |
| `f025_rep2` | `S27D` | `EVQLLESGGGLVQPGGSLRLSCAASGDSVSSYVMGWYRQAPGKQREFVSAITSGGSTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVYVGSNPSVSWGQGTLVTVSS` | 99.2% |
| `f025_rep3` | `S31D` | `EVQLLESGGGLVQPGGSLRLSCAASGSSVSDYVMGWYRQAPGKQREFVSAITSGGSTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVYVGSNPSVSWGQGTLVTVSS` | 99.2% |
| `f025_rep4` | `S27T, S28T, S31D, S56D, S102N` | `EVQLLESGGGLVQPGGSLRLSCAASGTTVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVYVGNNPSVSWGQGTLVTVSS` | 95.8% |
| `f025_rep5` | `Y99F` | `EVQLLESGGGLVQPGGSLRLSCAASGSSVSSYVMGWYRQAPGKQREFVSAITSGGSTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVFVGSNPSVSWGQGTLVTVSS` | 99.2% |
| `f025_rep6` | `S31D` | `EVQLLESGGGLVQPGGSLRLSCAASGSSVSDYVMGWYRQAPGKQREFVSAITSGGSTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVYVGSNPSVSWGQGTLVTVSS` | 99.2% |
| `f025_rep7` | `S56T` | `EVQLLESGGGLVQPGGSLRLSCAASGSSVSSYVMGWYRQAPGKQREFVSAITSGGTTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVYVGSNPSVSWGQGTLVTVSS` | 99.2% |
| `f025_rep9` | `S27L, S102V` | `EVQLLESGGGLVQPGGSLRLSCAASGLSVSSYVMGWYRQAPGKQREFVSAITSGGSTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVYVGVNPSVSWGQGTLVTVSS` | 98.3% |
| `f025_rep11` | `S102N` | `EVQLLESGGGLVQPGGSLRLSCAASGSSVSSYVMGWYRQAPGKQREFVSAITSGGSTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVYVGNNPSVSWGQGTLVTVSS` | 99.2% |
| `f035_rep0` | `S31D` | `EVQLLESGGGLVQPGGSLRLSCAASGSSVSDYVMGWYRQAPGKQREFVSAITSGGSTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVYVGSNPSVSWGQGTLVTVSS` | 99.2% |
| `f035_rep1` | `S31D, S105T` | `EVQLLESGGGLVQPGGSLRLSCAASGSSVSDYVMGWYRQAPGKQREFVSAITSGGSTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVYVGSNPTVSWGQGTLVTVSS` | 98.3% |
| `f035_rep2` | `S28N, T52D, S56N, V98T, S105D` | `EVQLLESGGGLVQPGGSLRLSCAASGSNVSSYVMGWYRQAPGKQREFVSAIDSGGNTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATYVGSNPDVSWGQGTLVTVSS` | 95.8% |
| `f035_rep3` | `S27T, S28D, Y99R, S102N` | `EVQLLESGGGLVQPGGSLRLSCAASGTDVSSYVMGWYRQAPGKQREFVSAITSGGSTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRVGNNPSVSWGQGTLVTVSS` | 96.6% |
| `f035_rep4` | `S27D, S105A` | `EVQLLESGGGLVQPGGSLRLSCAASGDSVSSYVMGWYRQAPGKQREFVSAITSGGSTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVYVGSNPAVSWGQGTLVTVSS` | 98.3% |
| `f035_rep5` | `S27T, S28N, S31D, S102T` | `EVQLLESGGGLVQPGGSLRLSCAASGTNVSDYVMGWYRQAPGKQREFVSAITSGGSTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVYVGTNPSVSWGQGTLVTVSS` | 96.6% |
| `f035_rep6` | `S27P, S28A, S105E` | `EVQLLESGGGLVQPGGSLRLSCAASGPAVSSYVMGWYRQAPGKQREFVSAITSGGSTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVYVGSNPEVSWGQGTLVTVSS` | 97.5% |
| `f035_rep7` | `S27D, S30K, S31D, S102N` | `EVQLLESGGGLVQPGGSLRLSCAASGDSVKDYVMGWYRQAPGKQREFVSAITSGGSTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVYVGNNPSVSWGQGTLVTVSS` | 96.6% |
| `f035_rep8` | `N103D` | `EVQLLESGGGLVQPGGSLRLSCAASGSSVSSYVMGWYRQAPGKQREFVSAITSGGSTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVYVGSDPSVSWGQGTLVTVSS` | 99.2% |
| `f035_rep10` | `S28N` | `EVQLLESGGGLVQPGGSLRLSCAASGSNVSSYVMGWYRQAPGKQREFVSAITSGGSTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVYVGSNPSVSWGQGTLVTVSS` | 99.2% |
| `f035_rep11` | `S27T, S28D, Y99L, S105D` | `EVQLLESGGGLVQPGGSLRLSCAASGTDVSSYVMGWYRQAPGKQREFVSAITSGGSTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVLVGSNPDVSWGQGTLVTVSS` | 96.6% |

**通过筛选的子代之间，序列彼此相同的分组：**

- 组 1（13 个，= 父本序列）：`f015_rep0`, `f015_rep1`, `f015_rep2`, `f015_rep3`, `f015_rep4`, `f015_rep5`, `f015_rep6`, `f015_rep8`, `f015_rep9`, `f015_rep11`, `f025_rep1`, `f025_rep8`, `f035_rep9`
- 组 2（3 个，不同于父本）：`f025_rep3`, `f025_rep6`, `f035_rep0`

> 未通过的 2 个子代中，1 个序列与父本相同（序列没变但结构指标未达标，说明失败来自折叠/评估波动而非序列设计）。

### 12. 父本 `p124`（G10，design_P12_ADI-98218_rep124，rep124，b02）

- 父本序列路径：`4_expend_generate/scale/P12/ADI-98218/batch02_seed46/inference_samples/CD3__ADI-98218__P12_rep124/CD3__ADI-98218__P12_rep124_generated.cif`
- 父本序列：118 aa，sha256 `bb29758c8b7e93f6…`；CDR1 `SGSAVSDY` / CDR2 `AITSGGSTDY` / CDR3 `CNATRVYPSPDV`
- 子代根目录：`6_refine_eval/refine_output/design_P12_ADI-98218_rep124/`
- 通过筛选：**33/36**（其中与父本序列相同 14 个、有变化 19 个；通过者含 17 种唯一序列）

| 子代 | 筛选 | vs 父本 | 差异 | 相对路径 |
|---|---|---|---|---|
| `f015_rep0` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep124/f015/inference_samples/design_P12_ADI-98218_rep124__f015_rep0/design_P12_ADI-98218_rep124__f015_rep0_generated.cif` |
| `f015_rep1` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep124/f015/inference_samples/design_P12_ADI-98218_rep124__f015_rep1/design_P12_ADI-98218_rep124__f015_rep1_generated.cif` |
| `f015_rep2` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep124/f015/inference_samples/design_P12_ADI-98218_rep124__f015_rep2/design_P12_ADI-98218_rep124__f015_rep2_generated.cif` |
| `f015_rep3` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep124/f015/inference_samples/design_P12_ADI-98218_rep124__f015_rep3/design_P12_ADI-98218_rep124__f015_rep3_generated.cif` |
| `f015_rep4` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep124/f015/inference_samples/design_P12_ADI-98218_rep124__f015_rep4/design_P12_ADI-98218_rep124__f015_rep4_generated.cif` |
| `f015_rep5` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep124/f015/inference_samples/design_P12_ADI-98218_rep124__f015_rep5/design_P12_ADI-98218_rep124__f015_rep5_generated.cif` |
| `f015_rep6` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep124/f015/inference_samples/design_P12_ADI-98218_rep124__f015_rep6/design_P12_ADI-98218_rep124__f015_rep6_generated.cif` |
| `f015_rep7` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep124/f015/inference_samples/design_P12_ADI-98218_rep124__f015_rep7/design_P12_ADI-98218_rep124__f015_rep7_generated.cif` |
| `f015_rep8` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep124/f015/inference_samples/design_P12_ADI-98218_rep124__f015_rep8/design_P12_ADI-98218_rep124__f015_rep8_generated.cif` |
| `f015_rep9` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep124/f015/inference_samples/design_P12_ADI-98218_rep124__f015_rep9/design_P12_ADI-98218_rep124__f015_rep9_generated.cif` |
| `f015_rep10` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep124/f015/inference_samples/design_P12_ADI-98218_rep124__f015_rep10/design_P12_ADI-98218_rep124__f015_rep10_generated.cif` |
| `f015_rep11` | ✅ 通过 | 变化 | `S56D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep124/f015/inference_samples/design_P12_ADI-98218_rep124__f015_rep11/design_P12_ADI-98218_rep124__f015_rep11_generated.cif` |
| `f025_rep0` | ✅ 通过 | 变化 | `S56D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep124/f025/inference_samples/design_P12_ADI-98218_rep124__f025_rep0/design_P12_ADI-98218_rep124__f025_rep0_generated.cif` |
| `f025_rep1` | ✅ 通过 | 变化 | `S27F, S56D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep124/f025/inference_samples/design_P12_ADI-98218_rep124__f025_rep1/design_P12_ADI-98218_rep124__f025_rep1_generated.cif` |
| `f025_rep2` | ❌ 未通过 | 变化 | `S27D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep124/f025/inference_samples/design_P12_ADI-98218_rep124__f025_rep2/design_P12_ADI-98218_rep124__f025_rep2_generated.cif` |
| `f025_rep3` | ✅ 通过 | 变化 | `S27N, S30N, D31S` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep124/f025/inference_samples/design_P12_ADI-98218_rep124__f025_rep3/design_P12_ADI-98218_rep124__f025_rep3_generated.cif` |
| `f025_rep4` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep124/f025/inference_samples/design_P12_ADI-98218_rep124__f025_rep4/design_P12_ADI-98218_rep124__f025_rep4_generated.cif` |
| `f025_rep5` | ✅ 通过 | 变化 | `S27D, S53E, S103T` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep124/f025/inference_samples/design_P12_ADI-98218_rep124__f025_rep5/design_P12_ADI-98218_rep124__f025_rep5_generated.cif` |
| `f025_rep6` | ✅ 通过 | 变化 | `S103N` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep124/f025/inference_samples/design_P12_ADI-98218_rep124__f025_rep6/design_P12_ADI-98218_rep124__f025_rep6_generated.cif` |
| `f025_rep7` | ✅ 通过 | 变化 | `D31S, S103N` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep124/f025/inference_samples/design_P12_ADI-98218_rep124__f025_rep7/design_P12_ADI-98218_rep124__f025_rep7_generated.cif` |
| `f025_rep8` | ✅ 通过 | 变化 | `S27L, S103T` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep124/f025/inference_samples/design_P12_ADI-98218_rep124__f025_rep8/design_P12_ADI-98218_rep124__f025_rep8_generated.cif` |
| `f025_rep9` | ✅ 通过 | 变化 | `S103N` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep124/f025/inference_samples/design_P12_ADI-98218_rep124__f025_rep9/design_P12_ADI-98218_rep124__f025_rep9_generated.cif` |
| `f025_rep10` | ✅ 通过 | 变化 | `S27A` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep124/f025/inference_samples/design_P12_ADI-98218_rep124__f025_rep10/design_P12_ADI-98218_rep124__f025_rep10_generated.cif` |
| `f025_rep11` | ✅ 通过 | 变化 | `S103A` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep124/f025/inference_samples/design_P12_ADI-98218_rep124__f025_rep11/design_P12_ADI-98218_rep124__f025_rep11_generated.cif` |
| `f035_rep0` | ❌ 未通过 | 变化 | `S27T, S103T` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep124/f035/inference_samples/design_P12_ADI-98218_rep124__f035_rep0/design_P12_ADI-98218_rep124__f035_rep0_generated.cif` |
| `f035_rep1` | ✅ 通过 | 变化 | `S27N, Y101S, S103V` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep124/f035/inference_samples/design_P12_ADI-98218_rep124__f035_rep1/design_P12_ADI-98218_rep124__f035_rep1_generated.cif` |
| `f035_rep2` | ✅ 通过 | 变化 | `S27D, S103A` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep124/f035/inference_samples/design_P12_ADI-98218_rep124__f035_rep2/design_P12_ADI-98218_rep124__f035_rep2_generated.cif` |
| `f035_rep3` | ✅ 通过 | 变化 | `S27D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep124/f035/inference_samples/design_P12_ADI-98218_rep124__f035_rep3/design_P12_ADI-98218_rep124__f035_rep3_generated.cif` |
| `f035_rep4` | ✅ 通过 | 变化 | `S27D, T52D, S56D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep124/f035/inference_samples/design_P12_ADI-98218_rep124__f035_rep4/design_P12_ADI-98218_rep124__f035_rep4_generated.cif` |
| `f035_rep5` | ✅ 通过 | 变化 | `S103A` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep124/f035/inference_samples/design_P12_ADI-98218_rep124__f035_rep5/design_P12_ADI-98218_rep124__f035_rep5_generated.cif` |
| `f035_rep6` | ✅ 通过 | 变化 | `S27D, A28H, S30D, S53Y, S103D` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep124/f035/inference_samples/design_P12_ADI-98218_rep124__f035_rep6/design_P12_ADI-98218_rep124__f035_rep6_generated.cif` |
| `f035_rep7` | ✅ 通过 | 变化 | `S27L, T98V` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep124/f035/inference_samples/design_P12_ADI-98218_rep124__f035_rep7/design_P12_ADI-98218_rep124__f035_rep7_generated.cif` |
| `f035_rep8` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep124/f035/inference_samples/design_P12_ADI-98218_rep124__f035_rep8/design_P12_ADI-98218_rep124__f035_rep8_generated.cif` |
| `f035_rep9` | ✅ 通过 | 相同 | — | `6_refine_eval/refine_output/design_P12_ADI-98218_rep124/f035/inference_samples/design_P12_ADI-98218_rep124__f035_rep9/design_P12_ADI-98218_rep124__f035_rep9_generated.cif` |
| `f035_rep10` | ✅ 通过 | 变化 | `S27D, V29I, T52D, S56D, S103N` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep124/f035/inference_samples/design_P12_ADI-98218_rep124__f035_rep10/design_P12_ADI-98218_rep124__f035_rep10_generated.cif` |
| `f035_rep11` | ❌ 未通过 | 变化 | `G54S, D105E` | `6_refine_eval/refine_output/design_P12_ADI-98218_rep124/f035/inference_samples/design_P12_ADI-98218_rep124__f035_rep11/design_P12_ADI-98218_rep124__f035_rep11_generated.cif` |

**通过筛选的子代中，与父本序列相同的：**

`f015_rep0`, `f015_rep1`, `f015_rep2`, `f015_rep3`, `f015_rep4`, `f015_rep5`, `f015_rep6`, `f015_rep7`, `f015_rep8`, `f015_rep9`, `f015_rep10`, `f025_rep4`, `f035_rep8`, `f035_rep9`（共 14 个，序列完全相同，即父本序列：）

```
EVQLLESGGGLVQPGGSLRLSCAASGSAVSDYVMGWYRQAPGKQREFVSAITSGGSTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVYPSPDVSWGQGTLVTVSS
```

**通过筛选的子代中，与父本序列不同的：**

| 子代 | 差异 | 子代序列 | 同一性 |
|---|---|---|---:|
| `f015_rep11` | `S56D` | `EVQLLESGGGLVQPGGSLRLSCAASGSAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVYPSPDVSWGQGTLVTVSS` | 99.2% |
| `f025_rep0` | `S56D` | `EVQLLESGGGLVQPGGSLRLSCAASGSAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVYPSPDVSWGQGTLVTVSS` | 99.2% |
| `f025_rep1` | `S27F, S56D` | `EVQLLESGGGLVQPGGSLRLSCAASGFAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVYPSPDVSWGQGTLVTVSS` | 98.3% |
| `f025_rep3` | `S27N, S30N, D31S` | `EVQLLESGGGLVQPGGSLRLSCAASGNAVNSYVMGWYRQAPGKQREFVSAITSGGSTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVYPSPDVSWGQGTLVTVSS` | 97.5% |
| `f025_rep5` | `S27D, S53E, S103T` | `EVQLLESGGGLVQPGGSLRLSCAASGDAVSDYVMGWYRQAPGKQREFVSAITEGGSTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVYPTPDVSWGQGTLVTVSS` | 97.5% |
| `f025_rep6` | `S103N` | `EVQLLESGGGLVQPGGSLRLSCAASGSAVSDYVMGWYRQAPGKQREFVSAITSGGSTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVYPNPDVSWGQGTLVTVSS` | 99.2% |
| `f025_rep7` | `D31S, S103N` | `EVQLLESGGGLVQPGGSLRLSCAASGSAVSSYVMGWYRQAPGKQREFVSAITSGGSTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVYPNPDVSWGQGTLVTVSS` | 98.3% |
| `f025_rep8` | `S27L, S103T` | `EVQLLESGGGLVQPGGSLRLSCAASGLAVSDYVMGWYRQAPGKQREFVSAITSGGSTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVYPTPDVSWGQGTLVTVSS` | 98.3% |
| `f025_rep9` | `S103N` | `EVQLLESGGGLVQPGGSLRLSCAASGSAVSDYVMGWYRQAPGKQREFVSAITSGGSTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVYPNPDVSWGQGTLVTVSS` | 99.2% |
| `f025_rep10` | `S27A` | `EVQLLESGGGLVQPGGSLRLSCAASGAAVSDYVMGWYRQAPGKQREFVSAITSGGSTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVYPSPDVSWGQGTLVTVSS` | 99.2% |
| `f025_rep11` | `S103A` | `EVQLLESGGGLVQPGGSLRLSCAASGSAVSDYVMGWYRQAPGKQREFVSAITSGGSTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVYPAPDVSWGQGTLVTVSS` | 99.2% |
| `f035_rep1` | `S27N, Y101S, S103V` | `EVQLLESGGGLVQPGGSLRLSCAASGNAVSDYVMGWYRQAPGKQREFVSAITSGGSTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVSPVPDVSWGQGTLVTVSS` | 97.5% |
| `f035_rep2` | `S27D, S103A` | `EVQLLESGGGLVQPGGSLRLSCAASGDAVSDYVMGWYRQAPGKQREFVSAITSGGSTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVYPAPDVSWGQGTLVTVSS` | 98.3% |
| `f035_rep3` | `S27D` | `EVQLLESGGGLVQPGGSLRLSCAASGDAVSDYVMGWYRQAPGKQREFVSAITSGGSTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVYPSPDVSWGQGTLVTVSS` | 99.2% |
| `f035_rep4` | `S27D, T52D, S56D` | `EVQLLESGGGLVQPGGSLRLSCAASGDAVSDYVMGWYRQAPGKQREFVSAIDSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVYPSPDVSWGQGTLVTVSS` | 97.5% |
| `f035_rep5` | `S103A` | `EVQLLESGGGLVQPGGSLRLSCAASGSAVSDYVMGWYRQAPGKQREFVSAITSGGSTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVYPAPDVSWGQGTLVTVSS` | 99.2% |
| `f035_rep6` | `S27D, A28H, S30D, S53Y, S103D` | `EVQLLESGGGLVQPGGSLRLSCAASGDHVDDYVMGWYRQAPGKQREFVSAITYGGSTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVYPDPDVSWGQGTLVTVSS` | 95.8% |
| `f035_rep7` | `S27L, T98V` | `EVQLLESGGGLVQPGGSLRLSCAASGLAVSDYVMGWYRQAPGKQREFVSAITSGGSTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRVYPSPDVSWGQGTLVTVSS` | 98.3% |
| `f035_rep10` | `S27D, V29I, T52D, S56D, S103N` | `EVQLLESGGGLVQPGGSLRLSCAASGDAISDYVMGWYRQAPGKQREFVSAIDSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVYPNPDVSWGQGTLVTVSS` | 95.8% |

**通过筛选的子代之间，序列彼此相同的分组：**

- 组 1（14 个，= 父本序列）：`f015_rep0`, `f015_rep1`, `f015_rep2`, `f015_rep3`, `f015_rep4`, `f015_rep5`, `f015_rep6`, `f015_rep7`, `f015_rep8`, `f015_rep9`, `f015_rep10`, `f025_rep4`, `f035_rep8`, `f035_rep9`
- 组 2（2 个，不同于父本）：`f015_rep11`, `f025_rep0`
- 组 3（2 个，不同于父本）：`f025_rep6`, `f025_rep9`
- 组 4（2 个，不同于父本）：`f025_rep11`, `f035_rep5`

> 未通过的 3 个子代中，0 个序列与父本相同（序列没变但结构指标未达标，说明失败来自折叠/评估波动而非序列设计）。

## 四、跨父本的“同分子”情形

在 288 个通过筛选的子代中，跨父本出现相同序列的共 **5 组**（子代名前缀为它所属的父本）：

| # | 涉及父本 | 子代 | 判定 |
|---:|---|---|---|
| 1 | p124 / p445 | `p124:f035_rep4`, `p445:f035_rep7` | **不同父本独立产生同一分子** |
| 2 | p151 / p481 | `p151:f015_rep2`, `p151:f015_rep6`, `p151:f015_rep10`, `p151:f025_rep11`, `p481:f015_rep4`, `p481:f015_rep7`, `p481:f015_rep8`, `p481:f015_rep9`, `p481:f015_rep11`, `p481:f025_rep8` | 父本序列未变（p151≡p481 本身同序列） |
| 3 | p194 / p365 | `p194:f015_rep0`, `p194:f015_rep1`, `p194:f015_rep5`, `p194:f015_rep6`, `p194:f015_rep7`, `p194:f015_rep10`, `p194:f015_rep11`, `p194:f025_rep3`, `p194:f025_rep4`, `p194:f025_rep8`, `p194:f035_rep10`, `p365:f015_rep3`, `p365:f015_rep4`, `p365:f015_rep5`, `p365:f015_rep7`, `p365:f015_rep8`, `p365:f015_rep10`, `p365:f015_rep11`, `p365:f025_rep3` | 父本序列未变（p365≡p194 本身同序列） |
| 4 | p194 / p365 | `p194:f015_rep8`, `p194:f025_rep1`, `p365:f025_rep7`, `p365:f025_rep9` | 同父本序列的两个谱系产生同一突变体（p365≡p194） |
| 5 | p194 / p365 | `p194:f035_rep2`, `p365:f035_rep10` | 同父本序列的两个谱系产生同一突变体（p365≡p194） |

其中真正需要去重合并的——**不同父本（且不等于任何父本序列）各自产生完全相同的分子——共 1 组**，即上表加粗行；其余重复均由 p151≡p481、p365≡p194 这两对同序列父本导致，性质上属于同一谱系内部重复。

另外还检查了**单个通过子代**的序列是否恰好等于另一个父本的父本序列（这类分子应按“已存在于父本库”处理）：

**无**——288 个通过子代中没有任何一个的序列等于其他父本组的父本序列（撞上本父本序列的那些已在上面统计）。

## 五、汇总数字

| 指标 | 数值 |
|---|---|
| 父本数 | 12（10 种唯一序列）|
| 子代数 | 432（36/父本）|
| 通过筛选子代 | 288/432（66.7%）|
| 通过且序列与父本相同 | 108/288（37.5%）|
| 通过且序列有变化 | 180/288（62.5%）|
| 通过子代的唯一序列数 | 169 |

按父本拆分：

| 父本 | 序列组 | 通过筛选 | 通过中 = 父本序列 | 通过中 ≠ 父本序列 | 通过中唯一序列 |
|---|---|---:|---:|---:|---:|
| `p151` | G1 | 14/36 | 4 | 10 | 11 |
| `p481` | G1 | 13/36 | 6 | 7 | 8 |
| `p412` | G2 | 31/36 | 13 | 18 | 18 |
| `p116` | G3 | 6/36 | 0 | 6 | 5 |
| `p017` | G4 | 33/36 | 13 | 20 | 17 |
| `p365` | G5 | 21/36 | 8 | 13 | 13 |
| `p445` | G6 | 23/36 | 10 | 13 | 13 |
| `p194` | G5 | 29/36 | 11 | 18 | 18 |
| `p496` | G7 | 36/36 | 13 | 23 | 21 |
| `p358` | G8 | 15/36 | 3 | 12 | 13 |
| `p467` | G9 | 34/36 | 13 | 21 | 20 |
| `p124` | G10 | 33/36 | 14 | 19 | 17 |

## 附录 A：10 种父本序列（chain H，118 aa）

```
> G1 (p151/p481)
EVQLLESGGGLVQPGGSLRLSCAASGSAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPSPSVSWGQGTLVTVSS

> G2 (p412)
EVQLLESGGGLVQPGGSLRLSCAASGSAVSSYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPSADVSWGQGTLVTVSS

> G3 (p116)
EVQLLESGGGLVQPGGSLRLSCAASGSSVSSYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATYVGSAPSVSWGQGTLVTVSS

> G4 (p017)
EVQLLESGGGLVQPGGSLRLSCAASGSAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRTSPVPDVSWGQGTLVTVSS

> G5 (p365/p194)
EVQLLESGGGLVQPGGSLRLSCAASGSSVSSYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATYVGNAPDVSWGQGTLVTVSS

> G6 (p445)
EVQLLESGGGLVQPGGSLRLSCAASGSAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVYPSPSVSWGQGTLVTVSS

> G7 (p496)
EVQLLESGGGLVQPGGSLRLSCAASGSAVSDYVMGWYRQAPGKQREFVSAITSGGDTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVSPSPDVSWGQGTLVTVSS

> G8 (p358)
EVQLLESGGGLVQPGGSLRLSCAASGSSVSSYVMGWYRQAPGKQREFVSAITSGGSTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATYVGSAPDVSWGQGTLVTVSS

> G9 (p467)
EVQLLESGGGLVQPGGSLRLSCAASGSSVSSYVMGWYRQAPGKQREFVSAITSGGSTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVYVGSNPSVSWGQGTLVTVSS

> G10 (p124)
EVQLLESGGGLVQPGGSLRLSCAASGSAVSDYVMGWYRQAPGKQREFVSAITSGGSTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNATRVYPSPDVSWGQGTLVTVSS

```

## 附录 B：复现方式

```bash
python reports/seq_identity_audit.py      # 抽取 CIF chain H 序列 + 比对
python reports/seq_identity_regions.py    # CDR 归属 / 跨父本撞序列
python reports/build_parent_offspring_dossier.py  # 生成本文档
```
