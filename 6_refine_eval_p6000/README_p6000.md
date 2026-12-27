# 6_refine_eval_p6000

> **发布说明（2026-12-27）**：本 README 的目录布局与检测记录写于正式运行前；此后已按 `--parents` 完成
> P12 `p246` 与 P123 `p602` 两个父本的正式生成与 AF3 评估（共 72 个子代 / 55 个保留，记录 GPU 0.57 h）。
> 实际结果以 [`reports/REFINE_RESULTS_SUMMARY_ALL.md`](reports/REFINE_RESULTS_SUMMARY_ALL.md)、各 arm `reports/summary.md`
> 与 `_logs/full_selected_p246_p602_20261227_154749.out` 为准；第 10 节保留为正式运行前的零 GPU 检测记录。

`CD3-VHH` 阶段 6（Partial Diffusion 局部微调 + AF3 重打分）在本机
（8 × RTX PRO 6000 Blackwell 96GB）上的运行项目。
按本机路径、环境、硬件和阶段 5（p6000）的`<mode>/<framework>/<arm>` 目录约定。

**动态 arm 发现**：
配置里没有任何 `P12` / `P123` / framework / arm 清单；
每次运行从 `5_evaluation_aggregation_p6000/{reports,inputs}` 的三级目录自动发现全部
可运行 arm，并按发现顺序逐个执行。
以后新增 mode / framework / arm，只要按同一三级目录放入阶段 5 产物，本阶段无需改配置或脚本即可自动遍历。

> 当前自动发现结果（2026-12-27，仅用于展示，不是配置写死）：
>
> | mode | framework | arm | 阶段5 antibody passers | 选定父本 | 预期子代 |
> |---|---|---|---:|---:|---:|
> | P12 | ADI-98218_seed_10086 | seed_44_rep0 | 8 | 8 | 288 |
> | P123 | h-NbBCII10 | seed_43_rep0 | 1 | 1 | 36 |
> | P123 | h-NbBCII10 | seed_45_rep4 | 1 | 1 | 36 |
>
> 合计 10 个父本、360 个预期子代。新增 arm 后运行
> `python3 scripts/refine_paths.py --list-arms` 即可看到最新列表。

---

## 1. 项目环境与配置

当前项目位于 `/data1/cyx/CD3-VHH/6_refine_eval_p6000`，在本机单节点
（`CLUSTER=local`）的 8 × RTX PRO 6000 Blackwell 96GB 环境运行，按阶段 5
`5_evaluation_aggregation_p6000` 的 `<mode>/<framework>/<arm>` 目录约定组织输入输出。

| 项 | 当前配置 |
|---|---|
| 项目根 | `/data1/cyx/CD3-VHH/6_refine_eval_p6000`（由脚本位置推导） |
| 主机/存储 | 2 × Intel Xeon Gold 6530（64 物理核 / 128 线程）、1 TiB 内存；项目输出在 `/data1`（xfs，3.5 TB） |
| 环境入口 | `scripts/env_refine.sh`：加载 `1_environment/env_p6000.sh`（conda `rfd4_py312`）与 `RFD4-Proteina/.env.local`（AF3 镜像/权重/JAX 缓存） |
| RFD4 源码 | `/data1/lxg/RFD4-Proteina`（`RFD4_PROJECT_ROOT`） |
| 上游输入 | 自动发现 `5_evaluation_aggregation_p6000/{reports,inputs}` 下全部 `<mode>/<framework>/<arm>`（当前 3 个 arm） |
| 输出布局 | `6_refine_eval_p6000/<mode>/<framework>/<arm>/` 下自包含目录；跨 arm 总览在 `reports/` |
| 父本选择 | 每 arm 独立选择 `antibody.pass==1`；`k_mode=up_to`（最多 12 个，不足取全部，`min_k=1`）；当前 8/1/1 |
| 选择性运行 | `--parents`（或 `CD3_REFINE_PARENTS`）从已选父本池中挑子集，仅对这些父本做本次 partial diffusion + 评估；协议、目录、判据不变，详见 6.6 |
| H 链与掩码 | G0 逐父本校验 `vhh_length`；G1 以父本 H 长度/掩码数为基准；`<M>` 为 20–60 残基、3 段（当前 P123 父本为 36/42 残基） |
| GPU / 分片 | 8 卡（GPU 0-7），默认 `gen_njobs=8`；可用 `--gpus`/`--njobs` 收缩 |
| 评估协议 | `all_inline_metrics`（本机无 CDR torsion 参考数据）、**不传** `msa_dir`（p6000 `evaluate.yaml` 无该键）、AF3 `af3_ppi` + `af3_apo` |
| AF3 运行环境 | 由 `RFD4-Proteina/.env.local` 提供：`AF3_IMAGE=/data1/lxg/RFD4-Proteina/data_path/openfold3/runtime/of3_af3_refolding_env-cuda13.sif`、`AF3_MODEL_DIR=/data1/lxg/RFD4-Proteina/data_path/af3/weights`（`af3.bin.zst`）、`AF3_JAX_CACHE_DIR=/data1/lxg/RFD4-Proteina/data_path/openfold3/jax_cache` |
| 生成模型 bundle | 显式 `hf_ckpt_path=${RFD4_PROJECT_ROOT}/checkpoint`（`/data1/lxg/RFD4-Proteina/checkpoint`，含 `config.json` + `model.safetensors`），可用 `CD3_HF_CKPT_PATH` 覆盖；生成前 preflight 校验 |
| job 级 CSV | 兼容 `evaluation_metrics/` 与 `evaluation_metrics/individual_job_results/` |
| 审计 | 本地 `scripts/audit_children.py` 按当前 arm 的 plan 与列基线审计，生成 `eval_audit.json` 与 `expected_columns_children.txt`；必需列含 `plan.audit` 列、关键指标、AF3 产物路径、`all_metrics_present` 及 keep/delta 列（无 CDR torsion、无 FoldSeek 聚类列） |
| 父本记录 | 每 arm `parents.tsv` + `parents_qc.json` + `reports/parent_selection.json` |

所有可调参数集中在 `config/refine_plan_p6000.json`；脚本与文件清单见第 5 节。

---

## 2. 动态发现与目录布局

### 2.1 发现规则（配置见 `config/refine_plan_p6000.json → discovery`）

自动扫描 `5_evaluation_aggregation_p6000`：

- 候选 arm 来自以下任意位置：
  - `reports/<mode>/<framework>/<arm>/per_design_wide.csv`
  - `reports/<mode>/<framework>/<arm>/foldseek_clusters_tm50.tsv`
  - `inputs/<mode>/<framework>/<arm>/_manifest.tsv`
- **可运行 arm**：必须同时存在 `per_design_wide.csv` 与 `_manifest.tsv`；
  `foldseek_clusters_tm50.tsv` 可选（缺失时 `prefer=is_representative` 不可用，
  自动降级为全部 `require` 通过者，并打印 WARN）。
- 不完整候选（缺宽表或 manifest）不会被静默当成完整 arm：`--list-incomplete`
  可按 `--mode/--framework/--arm` 过滤列出原因；`run_refine.sh` 启动时会对被跳过的
  不完整候选打印 WARN；`--check --strict-discovery` 可把它们视为失败。
- 发现结果按 `(mode, framework, arm)` 字典序稳定遍历；`dataset_name` 由模板
  `{mode}_{framework}_{arm}_refine_v1` 动态生成。
- 不会误把 `reports/modes/...` 等非 arm 目录当 arm（只认上述三类特征文件）。

### 2.2 输出层级

每个 arm 自包含，输出直接按 `<mode>/<framework>/<arm>/` 排列：

```
6_refine_eval_p6000/
├── config/refine_plan_p6000.json       # 唯一事实源（不含 arm 清单）
├── scripts/                            # 本阶段脚本
├── reports/                            # 跨 arm 总览（full/overall 生成）
├── _logs/                              # 本阶段运行总日志（prep/check 等）
└── <mode>/<framework>/<arm>/
    ├── parents.tsv                     # 选定父本
    ├── parents_qc.json                 # G0 父本校验
    ├── refine_inputs/<ftag>/<design_id>__<ftag>.cif      # 软链 → 父本 canonical CIF
    ├── refine_output/<design_id>/<ftag>/inference_samples/<child_eid>/...
    ├── eval_inputs/<dataset_name>/<child_eid>_generated.cif + _manifest.tsv
    ├── eval_output/evaluation_samples/ + evaluation_metrics/
    ├── reports/
    │   ├── parent_selection.json
    │   ├── resolved_evaluate.yaml     # check 阶段的评估 Hydra resolved 配置
    │   ├── eval_audit.json
    │   ├── expected_columns_children.txt
    │   ├── offspring_vs_parent.csv
    │   ├── refined_keepers.tsv
    │   ├── compare_summary.json
    │   └── summary.md
    ├── smoke/                          # 该 arm 的冒烟（独立、不污染正式目录）
    └── _logs/                          # gen/、eval/、run_status*.tsv、eval_gen_njobs.txt
```

当前已生成的结构（`prep`/`check` 后）：

```
P12/ADI-98218_seed_10086/seed_44_rep0/{parents.tsv, parents_qc.json, refine_inputs/, reports/, _logs/}
P123/h-NbBCII10/seed_43_rep0/{...}
P123/h-NbBCII10/seed_45_rep4/{...}
```

`refine_output/`、`eval_inputs/`、`eval_output/` 要等对应阶段运行后才会出现。

### 2.3 新增 arm 怎么接入

不需要修改 `config/refine_plan_p6000.json` 或任何脚本。例如以后阶段 5 新增了
`P123 / 某新 framework / 某新 arm`，只要该 arm 的三级目录下有：

```
5_evaluation_aggregation_p6000/reports/<mode>/<framework>/<arm>/per_design_wide.csv
5_evaluation_aggregation_p6000/reports/<mode>/<framework>/<arm>/foldseek_clusters_tm50.tsv
5_evaluation_aggregation_p6000/inputs/<mode>/<framework>/<arm>/_manifest.tsv
```

则 `python3 scripts/refine_paths.py --list-arms` 会自动多出一行，`run_refine.sh`
的默认遍历（不带 `--mode/--framework/--arm`）会自动把它纳入。

如果个别新 arm 需要不同参数（例如不同的链命名、不同的热点规模或父本规则），
可在 plan 顶层的 `overrides` 中按 arm 精确名或 glob 局部覆盖，例如：

```json
"overrides": {
  "P123/NEW_FRAMEWORK/orphan_arm": {
    "parent_qc": {"chains": ["D", "E", "H"], "mask_residues_max": 60},
    "parent_selection": {"k": 6}
  }
}
```

这只是可选的局部覆盖，不是写死当前 arm。

---

## 3. 父本选择（当前规则与实际结果）

规则全部来自 `config/refine_plan_p6000.json → parent_selection`：

1. `require`：`antibody.pass == 1`（硬条件）；
2. `prefer`：`is_representative == 1`（来自阶段 5 TM=0.5 聚类表，仅用于首选分层）；
3. `require ∩ prefer` 为空时降级为全部 `require` 通过者，落盘
   `selection_tier=fallback_all_passers`；
4. 排序：`oracle_ppi.min_ipae_coi asc` → `refolded_target_aligned_binder_rmsd.rmsd asc`
   → `oracle_ppi.ptm_coi desc` → `design_id` 兜底；
5. `k_mode=up_to`：每 arm 最多取 `k=12` 个，不足时取全部（`min_k=1`）。

当前实际结果（详见各 arm 的 `parents.tsv` / `reports/parent_selection.json`）：

| arm | 阶段5 antibody passers | 选定 | parent_id (rank) | 备注 |
|---|---:|---:|---|---|
| `P12/ADI-98218_seed_10086/seed_44_rep0` | 8 | 8 | p246, p162, p645, p584, p057, p217, p130, p228 | 全部 non-representative 通过者 → fallback |
| `P123/h-NbBCII10/seed_43_rep0` | 1 | 1 | p461 | 单父本；`base_ppi_pass=0` |
| `P123/h-NbBCII10/seed_45_rep4` | 1 | 1 | p602 | 单父本；`base_antibody_pass=1`、`base_ppi_pass=1` |

注意：

- 当前 p6000 阶段 5 的 `antibody.pass==1` 通过者数量为 P12 8 个、P123 两 arm 各 1 个，
  因此父本选择采用 `k_mode=up_to`（最多取 12 个，不足时取全部）。P123 两个 arm 的
  refine 结果建立在单父本上，统计解释时需注意。
- 如果未来新增的某 arm 暂时没有 `antibody.pass==1` 的通过者，`on_empty=error` 会让该
  arm 在 `prep`/`check` 明确报错（其他 arm 仍会继续执行并最终汇总失败列表）；可在
  plan 或 `overrides` 中针对该 arm 调整 `parent_selection`（例如放宽 require）。
- `pass_flip` 在当前数据上结构性恒假（所有父本 `antibody.pass==1`），汇总中会
  明确标注。
- 如果希望把 `ppi.pass==1`（但 `antibody.pass==0`）的 arm 也纳入父本，可把 `require`
  改为对应门槛（例如 `ppi.pass==1`，或同时要求 antibody+ppi 的 interface），也可通过
  `overrides` 为特定 arm 覆盖 `parent_selection`。注意 `require` 内多条规则是 **AND**
  语义（全部满足）；当前不提供单列表 OR。改完重新运行 `prep`（或 `all`）即可，脚本不
  写死筛选门槛。

父本 CIF 一律指向阶段 4/5 的 canonical `*_generated.cif`（`/inference_samples/` 下，
文件名不含 `_af3_` / `refolded` / `_job`），并校验 manifest 的 `cif_sha256`；
**不会**把 AF3 refold CIF 当父本。

---

## 4. 生成与评估协议

- partial diffusion 三档：`f015=0.15`、`f025=0.25`、`f035=0.35`；`nsteps=60`，
  分别回退 9 / 15 / 21 步；每任务 12 个 replicate；`seed = 6400 + 10*parent_rank + frac_index`；
  `batch_size=12`；`sampling_transforms=null`（避免 P1/P2/P3 硬编码热点覆盖父本编号）。
- 生成侧固定：`recycle_strategy=high/front_loaded`、`prevalidate_inputs=true`、
  `compile_lengths=null`、`num_workers=0`、`skip_existing=true`、`compress_outputs=false`、
  `save_chain_of_interest=true`、`~metrics`、`delete_failing_pre_oracle=false`；
  不使用 `gen_njobs/job_id`。另外**显式传** `hf_ckpt_path`：默认
  `${RFD4_PROJECT_ROOT}/checkpoint`（本机为 `/data1/lxg/RFD4-Proteina/checkpoint`，含
  `config.json` 与 `model.safetensors`），可通过 `CD3_HF_CKPT_PATH` 覆盖；避免回落到
  `nvidia/RFD4-Proteina` 在离线/HF 缓存权限下失败。生成前 preflight 会校验这两个文件。
- 评估侧固定：9 个 `metrics_tags`、`metrics=all_metrics`、
  `metrics/refolding_oracles=af3`（严格 AF3：`af3_ppi` + `af3_apo`）、
  `metrics/inline_metrics=all_inline_metrics`、`~metrics/pre_oracle_filters`、
  `delete_failing_pre_oracle=false`、`compress_outputs=false`；**不传** `msa_dir`。
- 不做 FoldSeek 聚类、不启用 developability / cdr torsion；不产出
  `foldseek_cluster_id`。
- 保留判据 `refine_keep_v1`（6 条 OR）：`ipae↓`、`rmsd↓`、`pass_flip`、
  `hbond↑`、`saltbridge↑`、`pistack↑`（`d_* = 子代 − 父本`）。
- 每 arm 独立生成、独立评估、独立对比；**不同 arm 绝不合并** inputs/out_dir。

> 说明：`sweep.seed_rule` / `child_layout` / `child_example_id_pattern` 是文档化约定，
> 代码实现固定为 `seed_base + 10*parent_rank + frac_index`、
> `<refine_output>/<design_id>/<ftag>/inference_samples/<eid>/<eid>_generated.cif`、
> `<design_id>__<ftag>_rep<k>`；`smoke.gpu` 仅作参考，runner 实际取所选 GPU 列表的第一张；
> `budget.gen_gpu_hours_cap` / `eval_gpu_hours_cap` 仅记录，门禁用
> `total_gpu_hours_cap` / `alarm_at`。`STARTUP_SECONDS=39` 是当前默认启动开销估值，
> 仅影响 smoke 生成侧稳态外推，可用 `CD3_REFINE_STARTUP_SECONDS` 覆盖；p6000 首轮
> smoke 后可回填实测值。

---

## 5. 文件清单

| 文件 | 作用 |
|---|---|
| `config/refine_plan_p6000.json` | 唯一事实源：发现规则、父本规则、G0 边界、三档、Hydra 覆盖、判据、审计基线、预算、禁止项；**不含 arm 清单** |
| `scripts/env_refine.sh` | 环境入口：`env_p6000.sh` + `RFD4-Proteina/.env.local`（AF3 镜像/权重/JAX 缓存） |
| `scripts/refine_paths.py` | 动态发现 arm、派生路径、任务清单、shell 变量；`--list-arms` / `--check` / `--shell` / `--tasks` |
| `scripts/select_parents.py` | 每 arm 选父本 → `parents.tsv` + `reports/parent_selection.json` |
| `scripts/check_parents.py` | G0 父本 CIF 注解/几何校验；`--smoke-gates` 跑 G1 结构门禁 |
| `scripts/build_refine_inputs.py` | 每 arm 按三档建父本软链（`refine_inputs/<ftag>/...`） |
| `scripts/collect_offspring.py` | 把生成产物收敛成扁平农场 + `_manifest.tsv` |
| `scripts/audit_children.py` | 本地评估审计：行数/列基线/AF3 路径/关键指标非空率 → `eval_audit.json` + `expected_columns_children.txt` |
| `scripts/compare_offspring.py` | 父子对比 + 6 条 OR 保留判据 → `offspring_vs_parent.csv` / `refined_keepers.tsv` / `compare_summary.json` |
| `scripts/write_summary.py` | 每 arm `reports/summary.md` |
| `scripts/write_overall_summary.py` | 跨 arm 总览 → `reports/REFINE_RESULTS_SUMMARY_ALL.{md,json}` |
| `scripts/run_refine.sh` | 主 runner：自动遍历 arm；`prep/check/smoke/generate/collect/eval/aggregate/compare/report/status/all/overall/full` |
| `README_p6000.md` | 本文件 |

---

## 6. 运行方式

所有脚本从 `6_refine_eval_p6000` 目录运行；环境由脚本自动加载
（`scripts/env_refine.sh`），无需手工 `conda activate`。建议在 `tmux`/`screen`
或 `setsid nohup` 下运行正式任务。

### 6.1 查看自动发现的 arm

```bash
cd /data1/cyx/CD3-VHH/6_refine_eval_p6000
python3 scripts/refine_paths.py --list-arms          # mode<TAB>framework<TAB>arm
python3 scripts/refine_paths.py --list-incomplete    # 缺文件的候选（正常应为空）
```

### 6.2 零 GPU 准备与全量校验

```bash
bash scripts/run_refine.sh prep     # 全部发现 arm：select_parents → G0 → refine_inputs 软链
bash scripts/run_refine.sh check    # 全部发现 arm：plan/父本/软链/生成+评估 Hydra resolved
```

`prep` / `check` 也可只针对某个 arm（`--mode` / `--framework` / `--arm` 任意组合）：

```bash
bash scripts/run_refine.sh prep  --mode P123 --framework h-NbBCII10 --arm seed_45_rep4
bash scripts/run_refine.sh check --mode P12  --framework ADI-98218_seed_10086 --arm seed_44_rep0
```

### 6.3 冒烟（先跑；会真实占用 GPU 与 AF3）

```bash
bash scripts/run_refine.sh smoke                         # 全部发现 arm，逐 arm 串行
bash scripts/run_refine.sh smoke --mode P12 --framework ADI-98218_seed_10086 --arm seed_44_rep0
```

每个 arm 取 `parent_rank=1` 的父本 × `f025` × 4 复制品；跑通
生成 → G1 结构门禁 → collect → AF3 评估 → aggregate → 审计 → compare → 外推门禁。
输出落在 `<arm>/smoke/`，不污染正式目录。

### 6.4 正式流程

单 arm 标准流程：

```bash
bash scripts/run_refine.sh generate
bash scripts/run_refine.sh collect
bash scripts/run_refine.sh eval
bash scripts/run_refine.sh aggregate
bash scripts/run_refine.sh compare
bash scripts/run_refine.sh report
```

等价的一条命令（含 prep/check）：

```bash
bash scripts/run_refine.sh all --mode P12 --framework ADI-98218_seed_10086 --arm seed_44_rep0
```

不带 `--mode/--framework/--arm` 时，`all` 会按自动发现顺序逐个 arm 执行；`full`
在全部 arm 的 `all` 之后再生成跨 arm 总览：

```bash
# 全部发现 arm 顺序执行 + 总览
bash scripts/run_refine.sh full

# 只跑某个 mode 下的全部 arm
bash scripts/run_refine.sh full --mode P123

# 后台无人值守示例
setsid nohup bash scripts/run_refine.sh full \
  > _logs/full_$(date +%Y%m%d_%H%M%S).out 2>&1 < /dev/null &
```

> 多 arm 展开（不带过滤或匹配多个 arm）时，单个 arm 失败不会中断其余 arm，最后会
> 汇总失败 arm 列表并以非零退出；`all`/`full` 均如此。单 arm 调用失败即停。

常用选项：

```bash
# 只用 4 张卡（生成并发与评估分片自动收缩为 4）
bash scripts/run_refine.sh generate --gpus 0,1,2,3
bash scripts/run_refine.sh eval     --gpus 0,1,2,3

# 只限制评估分片数（<= 所选 GPU 数；例如 P123 小 arm 可减少分片启动开销）
bash scripts/run_refine.sh eval --njobs 4

# 只重跑某个评估分片 / 只查状态
bash scripts/run_refine.sh eval --only-job 2
bash scripts/run_refine.sh status

# 只对部分父本运行（详见 6.6）
bash scripts/run_refine.sh all --mode P12 --framework ADI-98218_seed_10086 \
  --arm seed_44_rep0 --parents p246,p162
```

> 注：当前默认 `--gpus` 为 plan 的 `0,1,2,3,4,5,6,7`，`--njobs=8`；冒烟固定用
> 所选 GPU 列表的第一张。runner 的 GPU 预检**只检查本次命令实际会用到的卡**：
> `smoke` 只查首卡、`generate` 查并发的 `GEN_CONCURRENCY` 张、`eval` 查 `--njobs` 张
> （`--only-job` 只查对应那 1 张）、`check` 不查 GPU。正式运行前仍建议先 `nvidia-smi`
> 确认目标卡空闲；被占用（>1 GiB）时等待最多 `GPU_WAIT_SECONDS`（默认 90 s）后拒绝启动。
> eval 会把实际 `gen_njobs` 记录到 `_logs/eval_gen_njobs.txt`，`aggregate`/`status`
> 未显式给分片数时会自动沿用该记录；分片数变化时会把超出当前 NJOBS 的上一轮 job CSV
> 归档到 `_logs/stale_eval_jobs/`；`aggregate` 若显式分片数与上次 eval 记录不一致会
> 直接拒绝，避免混用不同分片边界。`status` 只 WARN。
> 另：整批 `eval` 重跑前会把上一轮评估指标 CSV（含 `individual_job_results/`）归档到
> `_logs/stale_eval_results/<时间戳>/`，避免切换 `--parents` 子集后上一轮结果混入新聚合；
> `eval --only-job N` 只归档分片 N 及上一轮聚合文件。归档不是删除，可手工回查。

### 6.5 跨 arm 总览

```bash
bash scripts/run_refine.sh overall
# 或
python3 scripts/write_overall_summary.py
```

输出 `reports/REFINE_RESULTS_SUMMARY_ALL.md` / `.json`。未完成的 arm 会 WARN 并跳过；
不同 arm 仍各自独立，总览只汇总计数与保留率，不合并统计推断。`overall` 只读
artifact，不接受 `--gpus/--njobs/--only-job`。

### 6.6 选择性父本运行（`--parents`）

默认行为：`--parents` 省略时，对 `parents.tsv` 中全部已选父本执行标准的
partial diffusion + AF3 评估。传入 `--parents` 时，只是从**现有父本池**
（`<arm>/parents.tsv`，仍由 `parent_selection` 规则一次性选出）中挑出部分对象
作为本次运行目标；三档 fraction、AF3 协议、目录布局、保留判据、审计列均不变。

支持的父本标识（逗号分隔，可重复传入）：

- `parent_id`：如 `p246`（`prep` 输出与 `parents.tsv` 中最短的 ID；推荐）
- `design_id`：如 `design_P12_ADI-98218_seed_10086_seed_44_rep0_s54_rep046`
- `global_rep`：如 `246`
- `rank:N`：每个匹配 arm 中第 N 个父本，如 `rank:1`
- `all` / `*`：不过滤（默认）

```bash
# 单父本完整一条命令（含 prep/check → 生成 → collect → 评估 → 聚合 → 对比 → 报告）
bash scripts/run_refine.sh all \
  --mode P12 --framework ADI-98218_seed_10086 --arm seed_44_rep0 \
  --parents p246

# 多父本 / 跨 arm（只处理包含这些父本的 arm）
bash scripts/run_refine.sh all --mode P12 --framework ADI-98218_seed_10086 \
  --arm seed_44_rep0 --parents p246,p162
bash scripts/run_refine.sh full --parents p246,p461

# 分步运行时，每一步传同一个 --parents；或 export 环境变量后直接跑 Python 脚本
bash scripts/run_refine.sh generate --parents p246
bash scripts/run_refine.sh collect  --parents p246
bash scripts/run_refine.sh eval     --parents p246
bash scripts/run_refine.sh aggregate --parents p246
bash scripts/run_refine.sh compare   --parents p246
bash scripts/run_refine.sh report    --parents p246

export CD3_REFINE_PARENTS=p246
python3 scripts/refine_paths.py --mode P12 --framework ADI-98218_seed_10086 \
  --arm seed_44_rep0 --shell        # EXPECTED_PARENTS=1, EXPECTED=36
```

行为边界：

- **父本池不变**：`select_parents.py` 仍按规则选完整父本池，`parents.tsv`、
  `parent_selection.json`、`parents_qc.json` 记录的是完整池；`--parents` 只是本次
  运行目标集，不写回父本池。
- **prep/check 仍按完整父本池校验**：命中 arm 的 `select_parents`、G0、
  `build_refine_inputs` 仍准备/校验完整池；`check` 的生成侧 Hydra resolved 只针对
  所选父本任务。这样 `all --parents` 不会破坏父本池与父本软链。
- **生成**：只生成所选父本 × 3 档 × 12 复制品；seed 仍沿用原 `parent_rank`，因此
  同一父本单独跑与全量跑的子代 ID/seed 完全一致。
- **collect**：只收集所选父本的子代并重建农场/manifest；未选父本已存在的
  `refine_output/` 会被忽略，不报“多出子代”。
- **eval/aggregate/audit**：预期行数按所选父本计算（1 父本 = 36 行）；整批 eval
  重跑前会自动归档上一轮评估指标到 `_logs/stale_eval_results/<ts>/`，因此先跑子集、
  再跑全量（或换另一个子集）不会把上一轮结果混进新聚合。`eval --only-job` 只归档该分片
  与上一轮聚合文件；**切换 `--parents` 后请整批 `eval`，不要用 `--only-job` 只补一个分片**
  （`--only-job` 仅用于同一目标集内重试失败分片）。
- **compare/report/overall**：`compare_summary.json` 记录 `parent_filter`
  （tokens + 实际 parent_ids + 父本池大小）；`summary.md` 会显著标注
  “本次仅处理 N/M 个父本”。`report`/`overall` 若带了与 compare 不一致的
  `--parents` 会直接报错；不带 `--parents` 时按 compare 记录还原。
- **smoke**：有 `--parents` 时，取所选父本中 `rank` 最小者做冒烟（未传时仍是
  `parent_rank=1`），其余冒烟协议不变。
- **全量运行**：不带 `--parents` 即对完整父本池执行。显式写
  `--parents all` 等价于不过滤。
- **切换目标集**：后续要跑其它父本或全量，直接换 `--parents`（或省略）重新执行
  `all`/`full` 即可；已生成的兄弟父本产物保留，生成侧 `skip_existing=true` 会复用；
  但报告/农场/评估结果只对应当前这次目标集。若要多组父本合成一份报告，请把它们的
  ID 一起传入（如 `--parents p246,p162`）或直接跑全量。

---

## 7. 门禁与验收

| 阶段 | 校验内容 |
|---|---|
| `refine_paths.py --check` | stage5 宽表/manifest/cluster 行数与列；arm 元数据一致；manifest `cif_path` 全部存在；父本候选数满足 `min_k`；`parents.tsv` 与重算一致；三档步数；生成/评估 Hydra 覆盖；生成模型 bundle（`config.json` + `model.safetensors`）可读；9 个 metrics_tags；无 `msa_dir` / 无 CDR torsion；审计配置；判据列存在；预算 |
| `prep` | 父本 CIF 存在、位于 `/inference_samples/`、文件名 `*_generated.cif` 且不含 `_af3_`/`refolded`/`_job`、sha256 与 manifest 一致；G0；(每 arm) 三档软链数与目标。传 `--parents` 时仍按完整父本池执行 |
| G0（`check_parents.py`） | `ANNOTATED_CIF` 解析；三类条件注解；链集合；binder 长度 == vhh_length；`<M>` 只在 binder、残基数在 `parent_qc` 范围、恰 3 段；靶标坐标条件覆盖率 ≥0.99、binder ==0；`expseg` 全 -1 |
| G1（`check_parents.py --smoke-gates`） | 冒烟产物计数/命名；解析；链集合/H 长度/掩码数/段数与父本一致；靶标 CA RMSD < 0.5 Å；父子 binder CA RMSD 与两两独立性 |
| `check` | `refine_paths` + `select_parents --check` + G0 + `build_refine_inputs --check` + 每个生成任务 `--cfg job --resolve`（22 项断言，含 `hf_ckpt_path`）+ 评估 `--cfg job --resolve`（AF3 oracle/9 tags/pre_oracle_filters/msa_dir/cdr torsion/inline_metrics）+ 模型 bundle 预检 + 磁盘门禁（零 GPU，不检查显卡占用）。传 `--parents` 时生成 resolved 仅校验所选父本任务；父本池/G0/软链仍全量 |
| G2（`generate`） | 生成任务 exit_code 全 0；cif 总数 == 本次预期（`--parents` 时按所选父本） |
| G3（`collect`） | 子代矩阵完整；农场仅 `*_generated.cif` + `_manifest.tsv`；软链有效；manifest 字段幂等。`--parents` 时只检查所选父本，忽略未选父本的已有产物 |
| G4（`aggregate`） | 分片行数合计 == 本次预期才聚合；`audit_children.py` 行数/列基线/`example_id` 唯一/`designed_structure_path` 唯一且存在/`chain_of_interest=H_1`/7 个关键指标非空率 ≥99.9%/`all_metrics_present` 全 1/4 个 AF3 产物路径全部存在 |
| G5（`compare`） | 与 manifest 一一对应；父子映射无 NaN；每父本/每档位数正确；keep == any(6) 自洽。`--parents` 时按所选父本验证并记录 `parent_filter` |
| `smoke` | G1 + 4 项结构门禁 + G5/G6 计数 + 两套口径 GPU 小时外推；`STOP` 时拒绝放量。有 `--parents` 时冒烟父本取所选父本中 `rank` 最小者 |

---

## 8. 禁止操作

1. 写 `/data1/cyx/CD3-VHH/0_campaign_ledger`（含 SQLite 与 config）。
2. 重跑或改写 `4_expend_generate_p6000/**`、`5_evaluation_aggregation_p6000/**`
   （尤其 `eval`/`aggregate`/`cluster`）。
3. 用 AF3 refold CIF（`*_af3_ppi_refolded.cif` / `*_af3_apo_refolded.cif`）作父本。
4. 生成侧使用 `gen_njobs` / `job_id`（会产生 `_jobN` 后缀）。
5. 评估农场内出现非 `*_generated.cif` 文件（`_manifest.tsv` 除外）。
6. 开跑后改名/移动/删除 `eval_inputs/<dataset_name>/` 下的软链。
7. 设置 `delete_failing_pre_oracle=true`（会删除 canonical 生成产物）。
8. 开启 FoldSeek 聚类或 developability（非本阶段要求）。
9. 自动改写父本 CIF 注解（G0 失败即停，由人工决策）。
10. 把不同 mode/framework/arm 的 inputs/out_dir 合并。
11. 传 `msa_dir=null` 或 `metrics/inline_metrics=all_inline_metrics_with_cdr_torsion`
    （p6000 RFD4 不兼容）。
12. 把 refolding oracle 换成 `of3` 或关闭 AF3。

---

## 9. 资源与预算

- 本机：8 × RTX PRO 6000 Blackwell 96GB（GPU 0-7），64 物理核 / 128 线程，1 TiB 内存；
  项目输出在 `/data1`（xfs，3.5 TB）。
- 默认 8 卡并发生成（20 s 错峰）、每 arm 8 分片评估（70 s 错峰）。每个 arm 8 个分片
  各起一个 AF3 daemon；各 arm 顺序执行。
- `parent_selection.k_mode=up_to`，当前 3 个 arm 父本数 8/1/1，对应子代数 288/36/36
  （合计 360）。
- 预算上限（plan `budget`）：生成 1.0 GPU-h、评估 4.0 GPU-h、合计 6.0 GPU-h、
  告警线 3.0 GPU-h（按单 arm 冒烟外推判定）；`min_free_gib=20` 检查 `/data1`。
- 冒烟会给出稳态/保守两套 GPU-h 外推；正式运行前先跑 `smoke`。

---

## 10. 检测记录（2026-12-27）

本阶段已完成环境配置、脚本自检与零 GPU 检测；
**未运行真实 GPU 冒烟/正式生成/评估**，正式运行由用户执行。

已执行的命令与结果（最终一次完整日志见 `_logs/final_prep_all_20261227_144433.log`、
`_logs/final_check_all_20261227_144458.log`；检测时间 2026-12-27 14:44–14:49）：

1. **动态发现**：`python3 scripts/refine_paths.py --list-arms` → 发现 3 个 arm：
   - `P12 / ADI-98218_seed_10086 / seed_44_rep0`
   - `P123 / h-NbBCII10 / seed_43_rep0`
   - `P123 / h-NbBCII10 / seed_45_rep4`
2. **prep**：`bash scripts/run_refine.sh prep`
   - 父本：8 / 1 / 1；`selection_tier=fallback_all_passers`（无 representative∩pass）；
   - G0 全部 PASS：10 个父本解析成功；P12 H=118（mask 30/3 段）；P123 seed_43 H=125
     （mask 42/3 段）；P123 seed_45 H=119（mask 36/3 段）；靶标坐标条件 1.00，binder 0.00；
     `expseg` 全 -1；
   - 软链：24 / 3 / 3 个任务（每档 8 / 1 / 1 条）。
3. **check**：`bash scripts/run_refine.sh check`（全部 3 个 arm）
   - 每个 arm：`refine_paths --check`、`select_parents --check`、G0、`build_refine_inputs --check` 全部通过；
   - 生成侧 Hydra resolved：24 + 3 + 3 = 30 个任务、每个 22 项断言全部通过，其中包含
     `hf_ckpt_path=/data1/lxg/RFD4-Proteina/checkpoint` 断言；模型 bundle 的
     `config.json` + `model.safetensors` 预检通过（`cyx` 可读）；
   - 评估侧 Hydra resolved：3 个 arm 全部通过（`af3_ppi` + `af3_apo`、9 tags、
     `pre_oracle_filters` 移除、`delete_failing_pre_oracle=false`、无 `msa_dir`、
     无 `cdr_torsion`、`inline_metrics` 已配置）；
   - 检查本身零 GPU、不检查显卡占用；检查前确认 GPU 0-7 空闲（`nvidia-smi` 0 MiB），
     `/data1` 可用约 3.3 TiB。
4. **本地审计自检**：`audit_children.py` 在阶段 5 既有 P12 `per_example_metrics.csv`
   （1000 行、103 列含聚类列）上跑通（行数/唯一性/7 个关键指标/4 个 AF3 路径/列基线）；
   说明审计逻辑与 p6000 阶段 5 指标兼容。
5. **动态扩展自检**：在临时 stage5 目录中放入一个虚构的
   `P99/NEW_FRAMEWORK/arm_mock`（软链到现有产物），`refine_paths.py --list-arms` 正确
   列出并派生出 `P99/NEW_FRAMEWORK/arm_mock` 的独立输出路径与 `dataset_name`；随后已清理。
   验证新增 mode/framework/arm 不需要改配置或脚本；另用只含不完整候选的临时 stage5
   验证了 `--list-incomplete` 过滤与默认 runner 的 WARN 提示。
6. **G1 代码路径自检**：在临时 arm 中用 1 父本 + 4 子代结构产物跑
   `check_parents.py --smoke-gates`，gate 1–4 全部 PASS（不改动真实目录，随后清理）。
7. **prep 容错自检**：在 `P123/h-NbBCII10/seed_43_rep0` 临时构造 13 行过期
   `parents.tsv`（> k=12）和 1 条多余软链，执行 `prep` 成功重选为 1 行并清理多余软链；
   随后核对父本表与原始备份完全一致。
8. **未执行**：GPU `smoke`、`generate`、`collect`、`eval`、`aggregate`、`compare`、`report`。
   当前目录中只有 `prep`/`check` 产物（`parents.tsv`、`parents_qc.json`、
    `refine_inputs/`、`reports/parent_selection.json`、`reports/resolved_evaluate.yaml`、
    `_logs/gen/_resolved/` 与顶层 `_logs/final_*`/`_logs/check_*`），没有 `refine_output/`、
   `eval_inputs/`、`eval_output/`。
9. **选择性父本运行自检（2026-12-27 15:20–15:31，零 GPU）**：
   - 真实项目：`bash scripts/run_refine.sh check --mode P12 --framework ADI-98218_seed_10086 --arm seed_44_rep0 --parents p246` 通过（`_logs/check_subset_p246_20261227_152453.log`）：只对 p246 的 3 个（父本×档位）任务做生成侧 Hydra resolved（每任务 22 项断言），`EXPECTED_PARENTS=1`、`EXPECTED=36`；G0/父本池/软链仍全量 8 个。
   - `/tmp` 隔离副本（未触碰真实产物，测试后已删除）：mock 两父本子代，`collect --parents p246` 只收 36 行并忽略未选父本的已有输出；`compare/report/overall` 按 1/8 父本记录 `parent_filter`；无过滤全量 mock 为 288 行/8 父本；带不一致 `--parents` 的 `report/overall` 会被一致性校验拒绝，不带时按 compare 记录还原。
   - fake `rfd4-evaluate` + fake `nvidia-smi`（零 GPU）验证：整批 `eval` 先把上一轮指标 CSV 归档到 `_logs/stale_eval_results/<ts>/` 再写 8 个分片；`--only-job 2` 只归档分片 2 与上一轮聚合文件；未选父本/上一轮子集结果不会混入新聚合。
   - 冒烟父本过滤：`--parents p162` 下 `--scope smoke --tasks` 自动取 p162（rank 2、seed 6421），未传时仍为 p246（rank 1、seed 6411）。
   - 全量校验：`bash scripts/run_refine.sh check`（无 `--parents`）通过 3 个 arm、30 个生成 resolved 任务、3 个评估 resolved（`_logs/check_full_regression_20261227_153059.log`）。真实 GPU 冒烟/生成/评估仍未执行。

### 运行前需要确认的事项

1. **父本数量**：p6000 阶段 5 的 `antibody.pass==1` 通过者就是 8/1/1；P123 两个 arm
   各只有 1 个父本。若希望扩大 P123 父本池（例如纳入 `ppi.pass==1` 或放宽判据），
   需在 plan 的 `parent_selection` / `overrides` 调整后重新 `prep`；脚本不写死门槛。
   若父本集合发生变化，还需清理该 arm 既有的 `refine_output/`、`eval_inputs/<dataset>/`、
   `eval_output/`（或换新 arm/输出目录），避免已不在 `parents.tsv` 中的父本的子代与
   农场软链混入。
2. **冒烟未跑**：建议正式运行前先 `bash scripts/run_refine.sh smoke`；它会在每个 arm
   真实生成 4 个子代并做 AF3 评估，确认 G1 与 timing 外推后再放量。
3. **正式运行范围**：`bash scripts/run_refine.sh full` 会串行处理全部自动发现的 arm；
   只想跑某个 mode/arm 时用 `--mode/--framework/--arm` 过滤，或单独运行 `all`。
4. **当前只做零 GPU 检测**，没有占用 GPU，也没有修改阶段 4/5 的任何产物。
