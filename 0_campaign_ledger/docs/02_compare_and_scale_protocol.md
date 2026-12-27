# 阶段 3 协议：Compare & Scale（就绪，未启动）

> 状态：**PREPARED_NOT_LAUNCHED**
> 本文件定义“如何用账本决定把算力投向哪些参数组合”，以及提交前必须完成的登记动作。
> 未经用户明确授权，不提交任何生成任务；本文档中的命令仅作规程，不代表已执行。

## 1. 进入条件（全部满足才能启动）

| 检查项 | 判定命令 | 当前值 |
|---|---|---|
| 账本完整、无缺失工件 | `python scripts/campaign_query.py summary` + `bash scripts/run_discover_stage.sh --stage report`（内含 reconcile） | 通过 |
| pilot 已完成 ingest 与判据评估 | `passer_evaluations = 28`（14 设计 × 2 判据） | 通过 |
| 判据版本已冻结 | `config/criteria_antibody_v1.json` 内容不可变 | 通过 |
| 唯一性定义已冻结 | 见 `config/unique_v1.json`（**尚未创建**） | **未完成** |
| 预算与停止条件已设定 | `config/campaign.json → compute.scale_budget / stop_condition` | **未完成** |

唯一定义与预算未完成前，本阶段**不得提交任务**。

## 2. 必须冻结的四项

1. **唯一性版本**（`unique_v*`）：聚类方法（序列相似性 / VHH 结构 / 表位接触模式）、阈值、工具版本、
   代表规则。冻结后注册到账本（`metric_observations` 的 cluster 字段 + 独立聚类工件）。
2. **算力预算**：GPU-hours 上限或 wall-clock 上限。
3. **停止条件**：例如“累计 X GPU-hours 或连续两个 wave 的边际通过数 < 1”。
4. **arm 定义**：一个 arm = 一个 `输入 × 配置`（P12/P123 × 7 框架 × 抽样参数），必须可在账本中唯一寻址。

## 3. 决策查询（用账本回答“往哪投算力”）

```bash
source /home/usr001/CD3-VHH/1_environment/env.sh
cd /home/usr001/CD3-VHH/0_campaign_ledger

# 3.1 每个 arm 的历史尝试数与通过率（含 Wilson 95% 区间、GPU-hours、每 GPU-h 通过数）
python scripts/campaign_query.py arm-stats --dimension arm --format csv --output exports/scale_arm.csv

# 3.2 框架类型维度
python scripts/campaign_query.py arm-stats --dimension framework --format csv --output exports/scale_framework.csv

# 3.3 热点组合维度
python scripts/campaign_query.py arm-stats --dimension hotspot --format csv --output exports/scale_hotspot.csv

# 3.4 CDR 长度维度
python scripts/campaign_query.py arm-stats --dimension cdr_length --format csv --output exports/scale_cdr.csv

# 3.5 候选臂的逐判据历史证据（确认失败落在哪个阈值）
python scripts/campaign_query.py passers --criteria cd3vhh-antibody-v1
```

### 3.1 决策规则（先写死再执行）

对每个候选 arm 计算，并按顺序过滤：

1. **样本量门槛**：只有 `decision_grade = true`（`n_designs >= 3` 且 `max_designs_per_arm >= 3`）
   的行才可用于排序；pilot 的 n=1 数据仅作先验，不作依据。
2. **下限优先**：按 `pass_rate_ci95_low` 排序，而不是点估计，避免小样本假阳性。
3. **效率约束**：`passers_per_gpu_hour` 作为次级排序键。
4. **分配比例**：建议 70% 预算给历史最优臂，30% 探索（新框架、新 CDR 长度、未验证 P3）。
   P12 的 P3 在当前 seed 下坍缩为同一残基，若要在 P3 维度比较，必须显式枚举 P3 或改 seed。
5. **禁止**：用“通过数 / 总数”而不报分母；把 missing 当失败或成功；跨判据版本比较通过率。

每次决策必须记录（见 §5），且记录写在提交之前。

## 4. 提交前的登记顺序（不可颠倒）

```bash
# 4.1 冻结本轮判据版本（如未变更则复用 cd3vhh-antibody-v1，不得新建同义版本）
# 4.2 记录决策
$EDITOR decisions/decisions.jsonl        # 追加一行 JSON，字段见 §5

# 4.3 登记 run（示例：P12/ADI-98218，8 个候选）
python /home/usr001/tools/rfd4proteina003/src/RFD4-Proteina-main/skills/rfd4-proteina-campaign/scripts/campaign_ledger.py \
  plan-run --database campaign.sqlite \
  --input-id input_P12_ADI-98218 \
  --config-id config_P12_ADI-98218 \
  --phase scale \
  --command "<精确命令行，含所有覆盖项>" \
  --out-dir /home/usr001/CD3-VHH/4_scale/P12/ADI-98218 \
  --run-id run_scale_P12_ADI-98218_w01 \
  --cluster local \
  --gres "gpu:1 physical_gpu=<N>" \
  --runtime "<解析值>" \
  --mem "<解析值>" \
  --cpus-per-task "<解析值>" \
  --slurm-extra-options "<如有>"

# 4.4 把决策记录登记为该 run 的工件（形成账本内链接）
#     在 4.3 之后由协调者脚本归档 decisions/decisions.jsonl 中对应行，
#     写入 run_artifacts(name='decision_record', kind='decision_record')。
```

提交时**原样使用**用户给定的集群、分区、账号、QoS/优先级、预留、约束、GPU、内存、CPU 与时长；
资源效率建议只能作为建议提出，不得替换。

## 5. 决策记录格式（`decisions/decisions.jsonl`，追加写）

```json
{"decision_id":"dec_20261130_01","ts":"2026-11-30T10:00:00+08:00","stage":"compare_and_scale",
 "hypothesis":"ADI-98218 框架在 P12 下通过率高于其余框架",
 "attributable_change":"仅增加 replicate 数，输入/配置不变",
 "parent_run_ids":["run_pilot_P12_ADI-98218"],
 "planned_run_ids":["run_scale_P12_ADI-98218_w01"],
 "criteria_set_id":"cd3vhh-antibody-v1","unique_set_id":"unique_v1",
 "budget_gpu_hours":8.0,"stop_condition":"累计 8 GPU-h 或边际通过数 < 1",
 "decision":"promote","owner":"<user>"}
```

`decision` 取值：`promote`（扩大）、`freeze`（保留但不再投入）、`retire`（关闭分支）。
失败分支保留在账本中，不删除。

## 6. 产物摄入与对账

1. 生成完成后按 run 生成事件：`campaign_emit_events.py`（新增 wave 需扩展 `arm_paths` 或在
   `config/registry.json` 中登记新 arm 的产物路径）。
2. 单线程导入：`campaign_ledger.py ingest-events --database campaign.sqlite <events.jsonl>`。
3. 对账：记录“计划候选数 / 实际生成数 / 评估完成数 / 通过数”；缺额必须显式登记
   （`run_status=failed` 或 `status=missing`），不得从统计中静默剔除。
4. 重新评估判据：`evaluate-passers --criteria-set cd3vhh-antibody-v1`（只评估新设计，幂等）。
5. 导出与报告：`python scripts/campaign_report.py`；`reconcile` 必须为 `ok=true` 才能宣称该 wave 完成。

## 7. 退出条件

- 预算耗尽或停止条件触发；
- 任一 wave 后 `reconcile` 不通过 → 先修数据，不追加算力；
- 需要变更判据阈值 → 新增判据版本，重新评估全部设计，旧判决保留。
