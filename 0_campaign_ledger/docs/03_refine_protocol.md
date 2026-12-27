# 阶段 4 协议：Refine / partial diffusion（就绪，未启动）

> 状态：**PREPARED_NOT_LAUNCHED**
> 本文件定义“如何从账本选出可追溯的父本，并把子代设计接回同一条谱系”。
> 未经用户明确授权，不运行 partial diffusion。

## 1. 进入条件

| 检查项 | 判定 | 当前值 |
|---|---|---|
| 至少 1 个设计通过主闸门 | `campaign_query.py passers --criteria cd3vhh-antibody-v1` | 1 个（`design_P12_ADI-98218_rep01`） |
| 唯一性/聚类已冻结并注册 | `config/unique_v1.json` + 聚类工件 | **未完成** |
| 父本具备完整谱系 | `campaign_query.py design <design_id>` 能回溯到输入/配置/预测 | 通过（见 `reports/lineage_*.json`） |
| 父本为原始生成结构 | `parent_source = generated_cif` | 通过 |

**聚类未冻结前不得启动**：官方要求“从优秀聚类中选父本”，未聚类时 `refine-parents` 的
`eligible_for_partial_diffusion` 恒为 `false`，`--require-cluster` 返回空集。

## 2. 父本筛选（只允许 `*_generated.cif`）

```bash
source /home/usr001/CD3-VHH/1_environment/env.sh
cd /home/usr001/CD3-VHH/0_campaign_ledger

# 2.1 候选池（含阻断原因；排除 refold 衍生由构造保证）
python scripts/campaign_query.py refine-parents --format json

# 2.2 聚类冻结后：只保留已分配聚类的父本
python scripts/campaign_query.py refine-parents --require-cluster --format csv \
  --output exports/refine_parents.csv
```

**为什么不会拿到重折叠结构**：父本只从 `designs.structure_artifact_id` 取，该字段指向
`*_generated.cif`；AF3 重折叠结果只存在于 `oracle_predictions.structure_artifact_id`。
查询同时输出 `refold_derivatives` 字段（apo / on-target 两条）作为“这些才是衍生结构”的正向证据。

选父本时的推荐排序（写死在流程里，避免事后挑选）：

1. 聚类代表（每簇 1–2 个），簇内按 `min_ipae_coi` 升序；
2. 同分时按 `refolded_target_aligned_binder_rmsd.rmsd` 升序；
3. 保留 CDR 长度多样性：同一 `cdr_length_signature` 不超过父本总数的 50%。

## 3. partial diffusion 契约（官方 v0.0.3）

```yaml
generation:
  dataset:
    sampling_transforms: null            # 不重新抽样热点
  args:
    partial_trajectory_fraction_steps: 0.4166666666666667   # 60 步里的最后约 25 步
```

- 输入用父本 `*_generated.cif`；**不用** AF3 重折叠 CIF 替代。
- 保留父本的抗原与框架条件、已实现的 CDR 长度，以及**父本实际使用的热点**：
  P12 父本在局部优化阶段也不重新抽 P3（其实际 P3 已记录在
  `metric_observations.hotspot_sampling.P3_identity`，例如 `E:105:PRO:CD`）。
- 子代必须使用新的 seed；`partial_trajectory_fraction_steps` 是采样步数比例，不是残基比例。

## 4. 登记顺序（父本 → 子代，全部入同一账本）

1. **输入**：子代沿用父本的 annotated CIF。若确实需要新的条件变体，必须
   `register-input --parent-input-id <父本 input_id>` 新建输入并写明理由，不得静默修改旧输入。
2. **配置**：`register-config` 归档 partial diffusion 的 resolved YAML（含上面的两个键）。
3. **运行**：`plan-run --phase refine --parent-run-id <父本 run_id>` 先登记再提交；
   调度参数原样保留。
4. **设计**：子代 `designs.parent_design_id = <父本 design_id>`；
   `search_branch` 可写 `partial_diffusion`，`search_checkpoint` 记录实际起点。
   父本设计记录**不修改**。
5. **评估**：子代独立跑 AF3 两角色 oracle，指标与判决全部新算；**父本指标不得复制给子代**。
   判据版本沿用 `cd3vhh-antibody-v1`（如需变更 → 新版本）。

子代 ID 约定：`design_refine_<父本arm>_w<wave>_repNN`，由协调者在提交前分配并写入 registry，
避免用文件名片段回溯亲缘关系。

## 5. 谱系验证（交接前必跑）

```sql
-- 每个子代都能回到父本、父本的输入与配置、以及自己的评估
SELECT
  child.id AS child, child.parent_design_id AS parent,
  pi.name AS parent_arm, pr.id AS parent_run,
  ci.name AS child_input, cr.id AS child_run, cr.parent_run_id,
  cc.name AS child_config,
  (SELECT COUNT(*) FROM oracle_evaluations e WHERE e.design_id = child.id) AS child_oracles,
  (SELECT COUNT(*) FROM metric_observations m WHERE m.design_id = child.id) AS child_metrics
FROM designs child
JOIN designs par ON par.id = child.parent_design_id
JOIN runs pr ON pr.id = par.run_id
JOIN inputs pi ON pi.id = pr.input_id
JOIN runs cr ON cr.id = child.run_id
JOIN inputs ci ON ci.id = cr.input_id
JOIN config_snapshots cc ON cc.id = cr.config_id
WHERE child.search_branch = 'partial_diffusion';
```

要求：`child_oracles = 2`、`child_metrics > 0`、`child.parent_design_id` 非空、
`cr.parent_run_id = pr.id`；否则该子代视为证据不完整，不得进入候选池。

## 6. 退出与交付

- 每个 wave 结束后：`campaign_report.py` → `reconcile` 必须 `ok=true`；
- 报告中父本与子代分列统计，父子通过率不得混算；
- 交付 TAR 由 `rfd4-proteina-package` 生成，账本保留为内部复现记录（不放入交付包）。
