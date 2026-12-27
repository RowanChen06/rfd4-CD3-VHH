# 阶段 6（p6000）：Partial Diffusion 局部微调与重打分 — 结果摘要

- **arm**：`P123/h-NbBCII10/seed_45_rep4`（mode=`P123`，framework=`h-NbBCII10`，arm=`seed_45_rep4`）
- 数据源：`config/refine_plan_p6000.json`（refine_plan_p6000_v1，FROZEN） · 判据集 `refine_keep_v1` · scope=`prod`
- **父本过滤**：`--parents p602` → 本次仅处理 1/1 个父本（`p602`）；未选父本未参与本次生成/评估/汇总；`parent_selection.json` 与 `parents.tsv` 仍是完整父本池。

## 1. 结论

- 子代总数：**36**（1 父本 × 3 档 × 12 复制品）
- 保留数：**33**；丢弃数：**3**
- 保留率（全分母）：**33/36 = 91.67%**
- 保留率（判定分母 = keep+drop）：**33/36 = 91.67%**

### 判据命中分布（6 条 OR）

| 判据 | 命中子代数 | 占子代 |
|---|---:|---:|
| `ipae` | 26 | 72.22% |
| `rmsd` | 5 | 13.89% |
| `pass_flip` | 0 | 0.00% |
| `hbond` | 23 | 63.89% |
| `saltbridge` | 0 | 0.00% |
| `pistack` | 0 | 0.00% |

注：`pass_flip` 的结构性恒假标志为 `true`（本次 1 个父本 `antibody.pass` 全为 1，子代不可能「由 0 翻 1」）。

## 2. 三档敏感性

| 档位 | fraction | 回退步数 | 子代数 | 节点保留 | 保留率 | median d_ipae | median d_rmsd | median d_ptm | pass 率 |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `f015` | 0.15 | 9/60 | 12 | 12 | 100.00% | -0.0400 | 0.2955 | 0.0000 | 100.00% |
| `f025` | 0.25 | 15/60 | 12 | 11 | 91.67% | -0.0450 | 0.1598 | 0.0000 | 100.00% |
| `f035` | 0.35 | 21/60 | 12 | 10 | 83.33% | -0.0425 | 0.2987 | 0.0000 | 91.67% |

d_* 统一为「子代 − 父本」：ipae/rmsd 越负越好，ptm 越正越好。

## 3. 逐父本

| parent_id | design_id | 父本 ipae | 父本 rmsd | 父本 ptm | 子代数 | 保留 | 命中最多的判据 |
|---|---|---:|---:|---:|---:|---:|---|
| `p602` | `design_P123_h-NbBCII10_seed_45_rep4_s51_rep002` | 1.185 | 1.1366 | 91.0 | 36 | 33 | ipae=26, hbond=23, rmsd=5 |

## 4. 最优子代 Top-5

| rank | child_example_id | parent_id | 档位 | n_reasons | keep_reasons | d_ipae | d_rmsd | d_ptm |
|---:|---|---|---|---:|---|---:|---:|---:|
| 1 | `design_P123_h-NbBCII10_seed_45_rep4_s51_rep002__f015_rep7` | `p602` | `f015` | 3 | `ipae;rmsd;hbond` | -0.0400 | -0.0333 | 0.0000 |
| 2 | `design_P123_h-NbBCII10_seed_45_rep4_s51_rep002__f025_rep11` | `p602` | `f025` | 2 | `ipae;hbond` | -0.2200 | 0.4973 | 1.0000 |
| 3 | `design_P123_h-NbBCII10_seed_45_rep4_s51_rep002__f035_rep1` | `p602` | `f035` | 2 | `ipae;hbond` | -0.1850 | 0.5181 | 0.0000 |
| 4 | `design_P123_h-NbBCII10_seed_45_rep4_s51_rep002__f035_rep0` | `p602` | `f035` | 2 | `ipae;hbond` | -0.1550 | 0.3596 | 0.0000 |
| 5 | `design_P123_h-NbBCII10_seed_45_rep4_s51_rep002__f035_rep11` | `p602` | `f035` | 2 | `ipae;hbond` | -0.1200 | 0.1021 | 0.0000 |

## 5. 新增交互汇总（三类计数总增量）

| 交互 | 总增量 Σd | 上升条数 | 下降条数 | 命中该判据的子代数 |
|---|---:|---:|---:|---:|
| `hbond` | +44.000 | 23 | 8 | 23 |
| `saltbridge` | -1.000 | 0 | 1 | 0 |
| `pistack` | +0.000 | 0 | 0 | 0 |

## 6. 口径与限制

- 父本池选择 tier = `fallback_all_passers`（require_pass=1，prefer∩require=0，k=12（up_to），父本池选出=1，fallback_reason=`representative_pass_intersection_empty`）
- 本次运行按 `--parents` 仅处理 1/1 个父本；上方 tier 的“父本池选出”是规则在全量父本上的结果，不是本次子集大小。
- `pass_flip` 在本次数据上结构性恒假（1 个父本 `antibody.pass` 全为 1），不是漏算。
- 重打分与阶段5（p6000）逐字同协议：9 个 metrics_tags、`metrics/inline_metrics=all_inline_metrics`（p6000 未安装 CDR torsion 参考数据）、`msa_dir` 省略（p6000 RFD4 evaluate.yaml 无该键）、`~metrics/pre_oracle_filters`、`delete_failing_pre_oracle=false`、`compress_outputs=false`、`metrics/refolding_oracles=af3`（af3_ppi + af3_apo）。
- 本阶段不做 FoldSeek 聚类，也不产出 `foldseek_cluster_id`；家族级结论需回到阶段5或另行聚类。
- partial diffusion 幅度由 `partial_trajectory_fraction_steps` 控制，nsteps=60，三档分别回退 9 / 15 / 21 步；`sampling_transforms=null` 以避免 P1/P2/P3 硬编码热点覆盖父本编号。
- 子代指标若缺失（AF3 单设计失败），对应判据按 false 计，`n_missing_metrics` 列记录缺失项数。
- 每个 arm 独立生成、独立评估、独立对比；不同 arm 的父本/子代不合并。

## 7. Provenance

| 项 | 值 |
|---|---|
| plan | `config/refine_plan_p6000.json` sha256=`1d26df42dd4df491…` |
| parents.tsv | `P123/h-NbBCII10/seed_45_rep4/parents.tsv` sha256=`ccbfb0511f848929…` |
| eval farm _manifest.tsv | `P123/h-NbBCII10/seed_45_rep4/eval_inputs/P123_h-NbBCII10_seed_45_rep4_refine_v1/_manifest.tsv` sha256=`20c3fba81480fbe1…` |
| per_example_metrics.csv | `P123/h-NbBCII10/seed_45_rep4/eval_output/evaluation_metrics/per_example_metrics.csv` sha256=`e999c447b10181fb…` |
| 子代数 | 36 |
| 生成 GPU 小时 | 0.04 |
| 评估 GPU 小时 | 0.244 |
| 合计 GPU 小时 | 0.284（上限 6.0，告警线 3.0） |

## 8. 复现命令

```bash
cd /data1/cyx/CD3-VHH/6_refine_eval_p6000
source scripts/env_refine.sh
export CD3_REFINE_PARENTS=p602
python3 scripts/refine_paths.py --check --mode P123 --framework h-NbBCII10 --arm seed_45_rep4
python3 scripts/select_parents.py --check --mode P123 --framework h-NbBCII10 --arm seed_45_rep4
python scripts/check_parents.py --mode P123 --framework h-NbBCII10 --arm seed_45_rep4
python3 scripts/build_refine_inputs.py --check --mode P123 --framework h-NbBCII10 --arm seed_45_rep4
bash scripts/run_refine.sh check --mode P123 --framework h-NbBCII10 --arm seed_45_rep4
bash scripts/run_refine.sh smoke --mode P123 --framework h-NbBCII10 --arm seed_45_rep4
bash scripts/run_refine.sh generate --mode P123 --framework h-NbBCII10 --arm seed_45_rep4
bash scripts/run_refine.sh collect --mode P123 --framework h-NbBCII10 --arm seed_45_rep4
bash scripts/run_refine.sh eval --mode P123 --framework h-NbBCII10 --arm seed_45_rep4
bash scripts/run_refine.sh aggregate --mode P123 --framework h-NbBCII10 --arm seed_45_rep4
bash scripts/run_refine.sh compare --mode P123 --framework h-NbBCII10 --arm seed_45_rep4
bash scripts/run_refine.sh report --mode P123 --framework h-NbBCII10 --arm seed_45_rep4
```

