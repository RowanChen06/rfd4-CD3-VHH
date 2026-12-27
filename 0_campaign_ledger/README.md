# CD3-VHH Campaign Ledger

> 本目录是 CD3-VHH VHH 设计项目的**顶层编排器与唯一事实来源**。
> 它不执行生成（generate）、评分（evaluate）或局部优化（partial diffusion），
> 而是为这些操作提供统一的登记、追溯、恢复与审计能力。

- Campaign：`campaign_cd3vhh_vhh_v1` — 在固定 CD3δ/ε 表位上重设计 VHH 三个 CDR
- 官方技能：`rfd4-proteina-campaign`（`/home/usr001/tools/rfd4proteina003/src/RFD4-Proteina-main/skills/rfd4-proteina-campaign`）
- 账本数据库：`0_campaign_ledger/campaign.sqlite`（SQLite，官方 schema v1）
- 当前阶段：**Initialization 完成 · Discover 完成 · Compare & Scale 就绪（未启动）· Refine 就绪（未启动）**

---

## 1. 为什么需要它

`3_small_generate_eval/` 里的 14 个输出目录能说明“跑过什么”，但不能回答：

- 这个 CIF 用的是哪份 annotated CIF、哪份 resolved config、哪次运行？
- `min_ipae_coi = 1.35` 是哪个 AF3 预测算出来的？置信度 JSON 还在不在？
- 它是通过还是被拒？依据哪一版阈值？缺指标时算通过还是失败？
- 中断重跑后，哪些设计已经付过算力、不需要重算？
- 哪些结构可以当 partial diffusion 父本，哪些只是 AF3 重折叠的衍生结构？

账本把上述关系固化成**一一对应的外键关系**，并归档每一份关键工件（SHA-256 内容寻址）。
CSV/Markdown 只是导出视图，**不是事实来源**。

### 1.1 追踪链（每个设计都满足）

```
annotated CIF (inputs)              2_annotated-cif/inputs/<P12|P123>/<framework>/*.cif
  └─ resolved config (config_snapshots)   3_small_generate_eval/_logs/config/<P12|P123>_<framework>.yaml
      └─ run (runs)                       3_small_generate_eval/<P12|P123>/<framework>/
          └─ design (designs)             inference_samples/<sample>/<sample>_generated.cif
              ├─ oracle_evaluation        af3 / on-target（ppi refold）
              │   └─ oracle_prediction    *_af3_ppi_refolded.cif + *_af3_ppi_confidences.json
              ├─ oracle_evaluation        af3 / apo（ApoOnlyTransform）
              │   └─ oracle_prediction    *_apo_af3_apo_refolded.cif + *_apo_af3_apo_confidences.json
              ├─ metric_observations      1477 条（含 missing 状态）
              └─ passer_evaluations       两个判据版本下的通过与逐条证据
```

一份完整的实例见 `reports/lineage_design_P12_ADI-98218_rep01.json`：

```bash
source /home/usr001/CD3-VHH/1_environment/env.sh
cd /home/usr001/CD3-VHH/0_campaign_ledger
python scripts/campaign_query.py design design_P12_ADI-98218_rep01
```

---

## 2. 目录与文件

| 路径 | 角色 | 可写 |
|---|---|---|
| `campaign.sqlite` | 账本本体：身份、关系、判据、指标、判决 | 仅协调者脚本 |
| `artifacts/sha256/` | 内容寻址工件库（输入 CIF、配置、生成结构、重折叠结构、置信度 JSON） | 仅追加工件 |
| `runs/<run_id>/events.jsonl` | worker 事件流（不可变；导入后禁止编辑） | 一次写入 |
| `config/campaign.json` | campaign 目标、闸门、阶段状态、开放事项 | 人工维护 |
| `config/criteria_antibody_v1.json` | 主闸门判据（不可变） | 冻结 |
| `config/criteria_ppi_v1.json` | 副闸门判据（不可变） | 冻结 |
| `config/registry.json` | 初始化产出的稳定 ID 映射 | 由脚本生成 |
| `scripts/campaign_common.py` | 路径、ID、附加表、pilot 产物解析 | 代码 |
| `scripts/campaign_init.py` | 阶段 1：初始化与登记 | 代码 |
| `scripts/campaign_emit_events.py` | 阶段 2：产物 → 不可变事件 | 代码 |
| `scripts/campaign_queries.py` | 查询层（arm 统计、父本筛选、谱系） | 代码 |
| `scripts/campaign_query.py` | 追溯查询 CLI | 代码 |
| `scripts/campaign_report.py` | reconcile + 导出 + 报告 | 代码 |
| `scripts/run_discover_stage.sh` | 一键编排（init → emit → ingest → report） | 代码 |
| `exports/designs_wide.csv` | 官方 export 语义的一行一设计宽表（16 身份列 + 108 指标列） | 导出 |
| `reports/` | 分析导出、判据证据、pilot 报告、谱系 JSON | 导出 |
| `docs/02_compare_and_scale_protocol.md` | 阶段 3 协议（未启动） | 文档 |
| `docs/03_refine_protocol.md` | 阶段 4 协议（未启动） | 文档 |
| `_attempts/` | 作废尝试的留档（含根因说明） | 只增 |

**范围声明**：`CD3-VHH/runs/` 与 `CD3-VHH/evaluate/` 属于更早的 4 框架 8 输入 pilot，其输入已被
`2_annotated-cif` 取代，**不进入本账本**；`VHH/` 是只读框架来源，其路径与 SHA-256 已写入输入 sidecar 并被归档。
两处排除都记录在 `config/campaign.json` 的 `scope_exclusions`。

---

## 3. 官方 schema 与 CD3-VHH 字段映射

| 官方表 | CD3-VHH 中的含义 |
|---|---|
| `campaigns` | 单个 campaign；`rfproteina_revision=0.0.3`、`atomworks_revision=3.0.4` 取自输入 sidecar |
| `inputs` | 14 份 annotated CIF；`name` 形如 `P12/60E11`，`intent` 写明热点策略与 CDR sentinel 长度 |
| `config_snapshots` | 14 份 hydra resolved YAML + 完整 CLI 覆盖项（`overrides_json`） |
| `runs` | 14 次 pilot 运行；`cluster=local`、`gres=gpu:1 physical_gpu=N`、`runtime`、`gpu_hours` |
| `designs` | 每个 run 的唯一生成结构 `*_generated.cif`；`example_id`、`chain_of_interest=H_1`、`seed=42` |
| `oracle_evaluations` | 每设计 2 次 AF3：`on-target`（ppi refold）与 `apo` |
| `oracle_predictions` | 重折叠结构与置信度 JSON，全部归档 |
| `metric_observations` | 观测值 + 状态（`computed` / `missing`），并链接到产生它的预测 |
| `criteria_sets` / `criteria` | 两份不可变判据：`cd3vhh-antibody-v1`（主）、`cd3vhh-ppi-v1`（副） |
| `passer_evaluations` / `criterion_results` | 每个设计 × 每个判据版本的通过与逐条证据 |
| `imported_events` | 154 条已导入事件，重复导入自动跳过 |
| `artifacts` | 188 份归档工件，SHA-256 去重，保留原始路径 |

**附加表**（additive，不改变官方语义）：

| 表 | 用途 |
|---|---|
| `campaign_documents` | 13 份项目级文档：design spec、annotated-CIF 作者脚本、pilot launcher、官方 `pass_criteria` YAML、流程文档、env.sh 等 |
| `run_artifacts` | 每个 run 的原始交付物：`run_info.txt`、`run_status.tsv`、`per_example_metrics.csv`、`aggregated_metrics.csv`、`generate.log`、P12 的 `hotspot_sampling.jsonl` |
| `input_attributes` | 框架、组别、热点策略、sentinel CDR 长度、输入 SHA-256、来源结构及其 SHA-256、校验状态 |

### 3.1 指标归属规则

| 指标族 | 归属 |
|---|---|
| `oracle_ppi.*`、`refolded_backbone_rmsd`、`refolded_target_*_aligned_binder_rmsd` | AF3 `on-target` 预测 |
| `oracle_apo.apo.*`、`refolded_apo_holo_rmsd` | AF3 `apo` 预测 |
| `ppi.pass`、`antibody.pass`、`*_all_metrics_present` | AF3 `on-target` 预测（RFD4 原生复算，用于交叉核对） |
| `hotspot_sampling.*` | 设计本身（P12 的实际 P3 抽样 / P123 的固定 P3） |
| 物理、几何、序列、CDR、接触类指标 | 设计本身（`prediction_id` 为空） |
| `generation.*` 列 | **不登记为指标**：已在 resolved config 快照中，避免把配置当观测 |

空值一律写为 `status=missing` 的观测（永不当作 0 或通过）。pilot 中共 114 条 missing，
全部来自不适用项（VHH 无轻链 L1–L3、部分链间键长指标不适用）。

**宽表导出修正**：官方 `campaign_ledger.py export_metrics` 有一个上游缺陷——它在把指标值写入
`design_catalog` 行之后才取 `base_columns`，导致首个设计（字典序 `P123/60E11`）的 103 个指标列
被重复写一遍（227 列、103 个同名重复列）。`campaign_report.py` 在导出后逐列校验重复列取值
完全一致，再去重为 124 列。语义不变（每设计一行、每指标取最新观测），校验不通过则报错退出。

---

## 4. 判据与判决

| 判据版本 | 定义 | 来源 |
|---|---|---|
| `cd3vhh-antibody-v1`（主） | `oracle_ppi.min_ipae_coi <= 2.0` 且 `refolded_target_aligned_binder_rmsd.rmsd <= 2.0` | 官方 `all_pass_criteria.yaml#antibody`；项目流程文档 §6 |
| `cd3vhh-ppi-v1`（副） | `oracle_ppi.ptm_coi >= 80` 且 `oracle_ppi.min_ipae_coi <= 1.5` 且 `refolded_target_backbone_aligned_binder_rmsd.rmsd <= 2.5` | 官方 `all_pass_criteria.yaml#ppi` |

- 缺失值策略：`fail`。任一判据缺指标 → 该设计不通过，并在 `criterion_results.status=missing` 留痕。
- 阈值不可原地修改：改阈值 = 新增判据版本，旧判决保留。
- **唯一通过数（unique passers）当前不可计算**：唯一性/聚类定义尚未冻结；任何报告不得把
  “通过数”表述为“唯一通过数”。

Pilot 结果：主闸门 1/14（`design_P12_ADI-98218_rep01`），副闸门同为 1/14。详见 `reports/pilot_report.md`。

---

## 5. 操作手册

### 5.1 首次 / 复现整条 Discover 链路

```bash
source /home/usr001/CD3-VHH/1_environment/env.sh
cd /home/usr001/CD3-VHH/0_campaign_ledger
bash scripts/run_discover_stage.sh --check    # 只预检 14 个 arm 的输入/配置/产物
bash scripts/run_discover_stage.sh            # init → emit → ingest → report（幂等）
```

分阶段执行：`--stage init|emit|ingest|report`。所有阶段都可重复运行：
已存在的输入/配置/run 会跳过，已导入事件按 `event_id` 去重，已评估设计不再重复评估。

> 必须使用项目 venv（Python ≥ 3.11）：官方 `campaign_ledger.py` 使用 `datetime.UTC`。
> `run_discover_stage.sh` 已 source `1_environment/env.sh`；直接调用 python 脚本时请先激活环境。

### 5.2 查询（Compare & Scale / Refine 的入口）

```bash
python scripts/campaign_query.py summary
python scripts/campaign_query.py arm-stats --dimension framework
python scripts/campaign_query.py arm-stats --dimension hotspot --format csv --output /tmp/hotspot.csv
python scripts/campaign_query.py passers --criteria cd3vhh-antibody-v1
python scripts/campaign_query.py refine-parents --require-cluster
python scripts/campaign_query.py design design_P12_ADI-98218_rep01
```

### 5.3 原始 SQL（审计时的最小依赖）

```sql
-- 一个设计的全部证据
SELECT d.id, i.name AS arm, c.name AS config, r.status, r.gpu_hours
FROM designs d JOIN runs r ON r.id=d.run_id
JOIN inputs i ON i.id=r.input_id JOIN config_snapshots c ON c.id=r.config_id
WHERE d.id='design_P12_ADI-98218_rep01';

-- 未通过设计与主导衰减指标
SELECT d.id, m.name, m.value_real
FROM designs d
JOIN passer_evaluations p ON p.design_id=d.id AND p.criteria_set_id='cd3vhh-antibody-v1'
JOIN metric_observations m ON m.design_id=d.id AND m.name='oracle_ppi.min_ipae_coi'
WHERE p.passed=0 ORDER BY m.value_real;
```

### 5.4 新增一个 wave（Scale / Refine 共用）

1. **先登记**：`campaign_ledger.py plan-run` 写入新 run（含集群/分区/GPU/时长/内存等精确调度解析），
   **再**提交任务；调度参数必须沿用用户给定值，不得替换。
2. 产物写入 run 目录；worker 只写事件或输出文件，**不并发写 SQLite**。
3. `campaign_emit_events.py` 生成事件 → `campaign_ledger.py ingest-events` 单线程导入。
4. `evaluate-passers`（仅评估新设计）→ `campaign_report.py` → `reconcile`。
5. 失败或中断的 run 保留原记录，另建新 run 重试并通过 `parent_run_id` 关联；**不删除、不覆盖**。

### 5.5 恢复流程（中断 / 器具故障）

1. 导入已有事件流（幂等，已完成工作不会重算）。
2. 跑 `reconcile`：检查归档文件存在性、SHA-256、以及“完成的 oracle 评估必须有预测”、
   “判据证据必须完整”。
3. 依据缺口决定补跑；缺口本身作为 `run_status=failed` 或 `status=missing` 显式留痕。
4. 重试使用新 run + `parent_run_id`。

`_attempts/attempt01_timestamp_bug/` 是一次真实演练：首次建库漏写 run 起止时间，按
“已导入事件不可编辑”的契约整份重跑并留档旧库，而不是偷偷 UPDATE。

---

## 6. 不变量（违反即视为破坏可追溯性）

1. 事件文件写后不可变；修正只能追加新 `event_id` 或新建 run。
2. 判据版本不可变；阈值变更必须新增版本。
3. 缺失指标是观测（`missing`），不是零、不是通过、也不是失败原因的省略。
4. 任何“唯一通过数”必须同时声明唯一性版本；未冻结时禁止使用该词。
5. 只有协调者（`run_discover_stage.sh` / `campaign_ledger.py`）写 SQLite。
6. 交付/交接必须附 `reconcile` 结果；存在缺失工件时不得声称完成。
7. `*_generated.cif` 才可作为 partial diffusion 父本；AF3 重折叠结构永不作为父本。

---

## 7. 当前状态与开放事项

| 项 | 值 |
|---|---|
| 注册输入 / 配置 / run | 14 / 14 / 14 |
| 设计 / AF3 评估 / 预测 | 14 / 28 / 28 |
| 指标观测 / 归档工件 | 1477 / 188（约 43.7 MB） |
| 主闸门通过 / 副闸门通过 | 1 / 1 |
| pilot 计算量 | 0.598 GPU-hours |
| `reconcile` | 通过 |

开放事项（同时记录在 `config/campaign.json`）：

1. 唯一性/聚类定义未冻结 → Refine 前必须完成。
2. 大规模生成的预算与停止条件未设定 → Compare & Scale 前必须完成。
3. P12 的 7 个 arm 抽到同一个 P3 热点（`E:105:PRO:CD`）：seed=42 与相同靶点几何导致抽样坍缩，
   按 P3 组合做比较在现有数据上不可行；scale 阶段需改变 seed 或显式枚举 P3。
4. `CD3_VHH_8_inputs/design_spec.json` 只覆盖 4 个框架；7 框架的实际作者脚本是
   `2_annotated-cif/prepare_inputs.py`（两份都已归档，映射关系见 `campaign_documents.note`）。
5. 通过判据不等于验证结合，更不等于亲和力；下游仍需实验验证。

---

## 8. 与官方 skill 的契约对照

| 官方要求 | 本实现 |
|---|---|
| 第一个 run 之前初始化账本 | `campaign_init.py` 在 pilot 之后补登记，但已完整重建“输入→配置→run→设计”的身份链；后续 wave 必须 `plan-run` 前置 |
| 每个设计稳定 ID | `design_<group>_<framework>_repNN`，由分组与框架决定，不依赖文件名匹配 |
| 保留全部 oracle 预测与置信度 | 28 个预测结构 + 28 个置信度 JSON 全部入 `artifacts/` |
| 判据不可变 + 存实际值与证据 | `criteria_sets` 冻结；`criterion_results` 存 `actual_value`、`metric_observation_id`、`status` |
| 中断可恢复 | 事件幂等导入 + `reconcile` + `_attempts` 留档 |
| worker 不并发写库 | 事件文件由脚本生成，SQLite 只由协调者写入 |
| 导出不是事实来源 | `exports/`、`reports/` 全部可由账本重生成 |
| 官方 export 语义 | 复用 `export_metrics`，并对上游重复列缺陷做“先校验、再去重”的确定性修正（见 §3.1） |
