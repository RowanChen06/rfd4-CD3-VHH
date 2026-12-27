# CD3-VHH campaign — pilot（Discover）阶段报告

- campaign：`campaign_cd3vhh_vhh_v1` — CD3-VHH RFD4-Proteina VHH design campaign
- 账本：`/home/usr001/CD3-VHH/0_campaign_ledger/campaign.sqlite`（SQLite，官方 schema v1 + 3 张附加表）
- 判据版本：主闸门 `cd3vhh-antibody-v1`，副闸门 `cd3vhh-ppi-v1`（均为不可变定义）
- 阶段：Initialization = COMPLETE；Discover = COMPLETE；Compare & Scale = PREPARED（未启动）；Refine = PREPARED（未启动）

## 1. 规模与完整性

- 注册输入 14 个、resolved config 14 份、run 14 个（状态：{'completed': 14}）
- 设计 14 个、AF3 oracle 评估 28 次、预测结构 28 个
- 指标观测 1477 条、归档工件 188 个（43664374 字节，SHA-256 去重）
- pilot 计算量 0.598 GPU-hours（14 个 arm × 1 replicate，单卡串行绑定）
- 主闸门所需指标（min_ipae_coi + target-aligned RMSD）齐备的设计：14/14
- reconcile：通过（无缺失/校验和不符/关系断裂）

## 2. Pilot 结果（每 arm 1 个设计）

| arm | CDR(H1-H2-H3) | 实际 P3 热点 | min_ipae_coi | ptm_coi | target-aligned RMSD | 主闸门(antibody) | 副闸门(ppi) |
|---|---|---|---:|---:|---:|---|---|
| P12/60E11 | 7-9-8 | E:105:PRO:CD | 23.85 | 86.0 | 54.20 | REJECT | REJECT |
| P12/ADI-98218 | 7-5-10 | E:105:PRO:CD | 1.35 | 88.0 | 1.46 | PASS | PASS |
| P12/ADI-98226 | 7-6-16 | E:105:PRO:CD | 22.35 | 88.0 | 50.76 | REJECT | REJECT |
| P12/caplacizumab | 7-6-18 | E:105:PRO:CD | 20.12 | 87.0 | 60.65 | REJECT | REJECT |
| P12/h-NbBCII10 | 7-6-18 | E:105:PRO:CD | 21.68 | 90.0 | 59.95 | REJECT | REJECT |
| P12/ozoralizumab | 7-6-18 | E:105:PRO:CD | 25.04 | 84.0 | 64.50 | REJECT | REJECT |
| P12/vobarilizumab | 7-6-18 | E:105:PRO:CD | 17.04 | 85.0 | 39.64 | REJECT | REJECT |
| P123/60E11 | 7-9-8 | E:101:ARG:NH2 | 20.91 | 87.0 | 64.59 | REJECT | REJECT |
| P123/ADI-98218 | 7-5-10 | E:101:ARG:NH2 | 19.41 | 85.0 | 54.18 | REJECT | REJECT |
| P123/ADI-98226 | 7-6-16 | E:101:ARG:NH2 | 21.37 | 89.0 | 59.81 | REJECT | REJECT |
| P123/caplacizumab | 7-6-18 | E:101:ARG:NH2 | 13.22 | 88.0 | 62.12 | REJECT | REJECT |
| P123/h-NbBCII10 | 7-6-18 | E:101:ARG:NH2 | 24.87 | 90.0 | 66.12 | REJECT | REJECT |
| P123/ozoralizumab | 7-6-18 | E:101:ARG:NH2 | 20.07 | 88.0 | 38.26 | REJECT | REJECT |
| P123/vobarilizumab | 7-6-18 | E:101:ARG:NH2 | 25.55 | 88.0 | 62.04 | REJECT | REJECT |

**主闸门通过 1/14，副闸门通过 1/14。**

结论只说明“该 arm 的单个样本是否满足官方判据”，不代表通过率估计，也不构成结合或亲和力证据。

## 3. Pilot 可审计事实

- P12 的 7 个 arm 抽到了**同一个** P3 热点（`E:105:PRO:CD`，SASA 与距离完全一致）：热点重采样由 seed=42 与相同靶点几何决定，在本 pilot 中未形成 P3 维度变异。因此按热点组合比较 P3 优劣在现有数据上不可行；scale 阶段需改变 seed 或显式枚举 P3。
- 唯一通过主闸门的设计是 `design_P12_ADI-98218_rep01`（P12/ADI-98218，CDR 7-5-10，P3 E:105:PRO:CD）：min_ipae_coi=1.35、target-aligned RMSD=1.46 A、contact_ms=415.9、CDR contact fraction=0.40。
- 被拒设计的 min_ipae_coi 范围 13.22–25.55 A，与通过的 1.35 A 相差一个数量级：界面置信度是当前的主导衰减因素，而非 ptm 或结构自洽性。
- 14/14 个设计的 AF3 ptm_coi >= 80：复合物整体折叠可信，失败集中在界面对接姿态（min_ipae_coi）而非单体折叠质量。

## 4. Compare & Scale 统计口径预演（n=1，不构成决策依据）

账本已具备按维度聚合的能力，下列统计用于验证查询链路；`决策级=否` 表示样本量不足。

### 4.1 按框架类型

| 框架 | 尝试数 | 设计数 | 每 arm 最多设计数 | 主闸门通过 | 通过率 | Wilson 95% CI | GPU-h | 通过/GPU-h | 决策级 |
|---|---:|---:|---:|---:|---:|---|---:|---:|---|
| 60E11 | 2 | 2 | 1 | 0 | 0.00 | 0.00–0.66 | 0.083 | 0.000 | 否 |
| ADI-98218 | 2 | 2 | 1 | 1 | 0.50 | 0.09–0.91 | 0.089 | 11.249 | 否 |
| ADI-98226 | 2 | 2 | 1 | 0 | 0.00 | 0.00–0.66 | 0.096 | 0.000 | 否 |
| caplacizumab | 2 | 2 | 1 | 0 | 0.00 | 0.00–0.66 | 0.087 | 0.000 | 否 |
| h-NbBCII10 | 2 | 2 | 1 | 0 | 0.00 | 0.00–0.66 | 0.082 | 0.000 | 否 |
| ozoralizumab | 2 | 2 | 1 | 0 | 0.00 | 0.00–0.66 | 0.076 | 0.000 | 否 |
| vobarilizumab | 2 | 2 | 1 | 0 | 0.00 | 0.00–0.66 | 0.086 | 0.000 | 否 |

### 4.2 按热点组合

| 热点组合 | 尝试数 | 设计数 | 每 arm 最多设计数 | 主闸门通过 | 通过率 | Wilson 95% CI | GPU-h | 通过/GPU-h | 决策级 |
|---|---:|---:|---:|---:|---:|---|---:|---:|---|
| P12 | 7 | 7 | 1 | 1 | 0.14 | 0.03–0.51 | 0.304 | 3.285 | 否 |
| P123 | 7 | 7 | 1 | 0 | 0.00 | 0.00–0.35 | 0.294 | 0.000 | 否 |

### 4.3 按 CDR 长度签名

| CDR 长度 | 尝试数 | 设计数 | 每 arm 最多设计数 | 主闸门通过 | 通过率 | Wilson 95% CI | GPU-h | 通过/GPU-h | 决策级 |
|---|---:|---:|---:|---:|---:|---|---:|---:|---|
| 7-5-10 | 2 | 2 | 1 | 1 | 0.50 | 0.09–0.91 | 0.089 | 11.249 | 否 |
| 7-6-16 | 2 | 2 | 1 | 0 | 0.00 | 0.00–0.66 | 0.096 | 0.000 | 否 |
| 7-6-18 | 8 | 8 | 1 | 0 | 0.00 | 0.00–0.32 | 0.330 | 0.000 | 否 |
| 7-9-8 | 2 | 2 | 1 | 0 | 0.00 | 0.00–0.66 | 0.083 | 0.000 | 否 |

## 5. Refine 父本候选（追溯结果）

| design | arm | 父本来源 | min_ipae_coi | target-aligned RMSD | 聚类 | 可用于 partial diffusion |
|---|---|---|---:|---:|---|---|
| design_P12_ADI-98218_rep01 | P12/ADI-98218 | generated_cif | 1.35 | 1.46 | UNASSIGNED | 否 |

父本只从 `designs.structure_artifact_id`（`*_generated.cif`）取；AF3 重折叠结构在 `oracle_predictions` 中，按构造不会进入该列表。当前唯一性/聚类未冻结，因此 `eligible_for_partial_diffusion` 均为否。

## 6. 未决事项与下一步

- 唯一性/聚类定义未冻结（Refine 前必须完成）
- 大规模生成的算力预算与停止条件未设定（Compare & Scale 前必须完成）
- CD3_VHH_8_inputs/design_spec.json 仅覆盖 4 个框架；7 框架输入的实际作者脚本为 2_annotated-cif/prepare_inputs.py
- legacy 目录 runs/ 与 evaluate/ 属于 4 框架旧 pilot，不在本账本范围内（见 README 范围声明）

下一步（需显式授权，本阶段不自动执行）：

1. 冻结唯一性定义（聚类方法 / 阈值 / 代表规则）并注册；Refine 前必须完成。
2. 设定大规模生成的预算与停止条件，然后按 docs/02 协议提交 scale wave：先 plan-run，再生成，再 emit/ingest。
3. 每次 wave 后运行 `campaign_report.py` 与 `campaign_ledger.py reconcile`，保持账本与文件系统一致。

## 7. 交付位置

- 账本数据库：`/home/usr001/CD3-VHH/0_campaign_ledger/campaign.sqlite`
- 内容寻址工件库：`/home/usr001/CD3-VHH/0_campaign_ledger/artifacts/sha256`
- worker 事件：`/home/usr001/CD3-VHH/0_campaign_ledger/runs/<run_id>/events.jsonl`（不可变）
- 官方宽表导出：`/home/usr001/CD3-VHH/0_campaign_ledger/exports/designs_wide.csv`
- 分析导出与报告：`/home/usr001/CD3-VHH/0_campaign_ledger/reports`
