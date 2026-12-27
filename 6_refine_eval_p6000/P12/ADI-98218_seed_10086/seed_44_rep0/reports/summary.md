# 阶段 6（p6000）：Partial Diffusion 局部微调与重打分 — 结果摘要

- **arm**：`P12/ADI-98218_seed_10086/seed_44_rep0`（mode=`P12`，framework=`ADI-98218_seed_10086`，arm=`seed_44_rep0`）
- 数据源：`config/refine_plan_p6000.json`（refine_plan_p6000_v1，FROZEN） · 判据集 `refine_keep_v1` · scope=`prod`
- **父本过滤**：`--parents p246` → 本次仅处理 1/8 个父本（`p246`）；未选父本未参与本次生成/评估/汇总；`parent_selection.json` 与 `parents.tsv` 仍是完整父本池。

## 1. 结论

- 子代总数：**36**（1 父本 × 3 档 × 12 复制品）
- 保留数：**22**；丢弃数：**14**
- 保留率（全分母）：**22/36 = 61.11%**
- 保留率（判定分母 = keep+drop）：**22/36 = 61.11%**

### 判据命中分布（6 条 OR）

| 判据 | 命中子代数 | 占子代 |
|---|---:|---:|
| `ipae` | 5 | 13.89% |
| `rmsd` | 4 | 11.11% |
| `pass_flip` | 0 | 0.00% |
| `hbond` | 14 | 38.89% |
| `saltbridge` | 2 | 5.56% |
| `pistack` | 0 | 0.00% |

注：`pass_flip` 的结构性恒假标志为 `true`（本次 1 个父本 `antibody.pass` 全为 1，子代不可能「由 0 翻 1」）。

## 2. 三档敏感性

| 档位 | fraction | 回退步数 | 子代数 | 节点保留 | 保留率 | median d_ipae | median d_rmsd | median d_ptm | pass 率 |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `f015` | 0.15 | 9/60 | 12 | 10 | 83.33% | 0.1000 | 0.3701 | 0.0000 | 50.00% |
| `f025` | 0.25 | 15/60 | 12 | 6 | 50.00% | 0.1275 | 0.6182 | 0.0000 | 8.33% |
| `f035` | 0.35 | 21/60 | 12 | 6 | 50.00% | 0.3050 | 0.3910 | 0.0000 | 58.33% |

d_* 统一为「子代 − 父本」：ipae/rmsd 越负越好，ptm 越正越好。

## 3. 逐父本

| parent_id | design_id | 父本 ipae | 父本 rmsd | 父本 ptm | 子代数 | 保留 | 命中最多的判据 |
|---|---|---:|---:|---:|---:|---:|---|
| `p246` | `design_P12_ADI-98218_seed_10086_seed_44_rep0_s54_rep046` | 1.425 | 1.5982 | 87.0 | 36 | 22 | hbond=14, ipae=5, rmsd=4 |

## 4. 最优子代 Top-5

| rank | child_example_id | parent_id | 档位 | n_reasons | keep_reasons | d_ipae | d_rmsd | d_ptm |
|---:|---|---|---|---:|---|---:|---:|---:|
| 1 | `design_P12_ADI-98218_seed_10086_seed_44_rep0_s54_rep046__f015_rep3` | `p246` | `f015` | 2 | `ipae;hbond` | -0.0100 | 0.4282 | 1.0000 |
| 2 | `design_P12_ADI-98218_seed_10086_seed_44_rep0_s54_rep046__f035_rep8` | `p246` | `f035` | 2 | `rmsd;hbond` | 0.0700 | -0.2421 | 0.0000 |
| 3 | `design_P12_ADI-98218_seed_10086_seed_44_rep0_s54_rep046__f015_rep8` | `p246` | `f015` | 2 | `rmsd;hbond` | 0.1050 | -0.1853 | 0.0000 |
| 4 | `design_P12_ADI-98218_seed_10086_seed_44_rep0_s54_rep046__f025_rep7` | `p246` | `f025` | 1 | `ipae` | -0.1500 | 0.4694 | 2.0000 |
| 5 | `design_P12_ADI-98218_seed_10086_seed_44_rep0_s54_rep046__f025_rep8` | `p246` | `f025` | 1 | `ipae` | -0.1200 | 2.3085 | 2.0000 |

## 5. 新增交互汇总（三类计数总增量）

| 交互 | 总增量 Σd | 上升条数 | 下降条数 | 命中该判据的子代数 |
|---|---:|---:|---:|---:|
| `hbond` | +18.000 | 14 | 3 | 14 |
| `saltbridge` | +1.000 | 2 | 1 | 2 |
| `pistack` | +0.000 | 0 | 0 | 0 |

## 6. 口径与限制

- 父本池选择 tier = `fallback_all_passers`（require_pass=8，prefer∩require=0，k=12（up_to），父本池选出=8，fallback_reason=`representative_pass_intersection_empty`）
- 本次运行按 `--parents` 仅处理 1/8 个父本；上方 tier 的“父本池选出”是规则在全量父本上的结果，不是本次子集大小。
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
| parents.tsv | `P12/ADI-98218_seed_10086/seed_44_rep0/parents.tsv` sha256=`0c7508de6e4dfcc3…` |
| eval farm _manifest.tsv | `P12/ADI-98218_seed_10086/seed_44_rep0/eval_inputs/P12_ADI-98218_seed_10086_seed_44_rep0_refine_v1/_manifest.tsv` sha256=`d608dea916a5b243…` |
| per_example_metrics.csv | `P12/ADI-98218_seed_10086/seed_44_rep0/eval_output/evaluation_metrics/per_example_metrics.csv` sha256=`d923519e657854e5…` |
| 子代数 | 36 |
| 生成 GPU 小时 | 0.041 |
| 评估 GPU 小时 | 0.245 |
| 合计 GPU 小时 | 0.286（上限 6.0，告警线 3.0） |

## 8. 复现命令

```bash
cd /data1/cyx/CD3-VHH/6_refine_eval_p6000
source scripts/env_refine.sh
export CD3_REFINE_PARENTS=p246
python3 scripts/refine_paths.py --check --mode P12 --framework ADI-98218_seed_10086 --arm seed_44_rep0
python3 scripts/select_parents.py --check --mode P12 --framework ADI-98218_seed_10086 --arm seed_44_rep0
python scripts/check_parents.py --mode P12 --framework ADI-98218_seed_10086 --arm seed_44_rep0
python3 scripts/build_refine_inputs.py --check --mode P12 --framework ADI-98218_seed_10086 --arm seed_44_rep0
bash scripts/run_refine.sh check --mode P12 --framework ADI-98218_seed_10086 --arm seed_44_rep0
bash scripts/run_refine.sh smoke --mode P12 --framework ADI-98218_seed_10086 --arm seed_44_rep0
bash scripts/run_refine.sh generate --mode P12 --framework ADI-98218_seed_10086 --arm seed_44_rep0
bash scripts/run_refine.sh collect --mode P12 --framework ADI-98218_seed_10086 --arm seed_44_rep0
bash scripts/run_refine.sh eval --mode P12 --framework ADI-98218_seed_10086 --arm seed_44_rep0
bash scripts/run_refine.sh aggregate --mode P12 --framework ADI-98218_seed_10086 --arm seed_44_rep0
bash scripts/run_refine.sh compare --mode P12 --framework ADI-98218_seed_10086 --arm seed_44_rep0
bash scripts/run_refine.sh report --mode P12 --framework ADI-98218_seed_10086 --arm seed_44_rep0
```

