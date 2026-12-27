# 阶段 5（p6000）：大规模生成事后 AF3 评估与聚合

对 `4_expend_generate_p6000` 的 **P12 / P123 两个模式、3 个候选 arm 共 3000 个 canonical
生成设计**做一次性事后评估。**候选 arm 各自落在独立子文件夹，不合并**：

| mode | framework | arm（候选子文件夹） | seed 任务 | 设计数 |
|---|---|---|---|---|
| P12 | ADI-98218_seed_10086 | `seed_44_rep0` | seed 53–57（5 × 200） | 1000 |
| P123 | h-NbBCII10 | `seed_43_rep0` | seed 43–47（5 × 200） | 1000 |
| P123 | h-NbBCII10 | `seed_45_rep4` | seed 48–52（5 × 200） | 1000 |

每个 arm 一个输入农场、一个 `out_dir`、**8 个分片（`job_id=0..7`, `gen_njobs=8`）各绑 1 张
RTX PRO 6000（GPU 0-7）**，**严格使用 AF3（`af3_ppi` + `af3_apo`）双 oracle 重折叠**；
先出逐设计主表，再用 FoldSeek 在 designed chain（`H_1`）上做 TM=0.5 聚类并复算 0.7 / 0.8 / 0.95；
最后给出家族级解读与 **P12 vs P123 跨模式/候选对比**（统一 chain 池一次聚类）。

> 本目录是旧服务器 `5_evaluation_aggregation/` 的 Pro 6000 适配版；旧目录保持只读不动。
> 唯一配置事实源：`config/eval_plan_p6000.json`（`status = FROZEN`，v2：mode→arm 层级），
> 所有脚本从它派生路径、规模、GPU 与判据，不内联绝对路径。

---

## 1. 本机适配要点（旧 → p6000）

| 项 | 旧 `5_evaluation_aggregation` | 本目录 `5_evaluation_aggregation_p6000` |
|---|---|---|
| 项目根 | `/home/usr001/CD3-VHH`（旧服务器） | 由脚本位置推导为 `/data1/cyx/CD3-VHH` |
| 环境 | `1_environment/env.sh`（venv + OF3 apptainer） | `scripts/env_eval.sh`：叠加 `1_environment/env_p6000.sh`（conda `rfd4_py312`）与 `RFD4-Proteina/.env.local` |
| RFD4 源码 | `/home/usr001/tools/rfd4proteina003/src/RFD4-Proteina-main` | `/data1/lxg/RFD4-Proteina` |
| AF3 运行镜像/权重 | `$RFD4_TOOLS_ROOT` 内 | `.../data_path/openfold3/runtime/of3_af3_refolding_env-cuda13.sif`、`data_path/af3/weights`（`af3.bin.zst`）、`data_path/openfold3/jax_cache`（`.env.local`） |
| FoldSeek | `/home/usr001/tools/deps/foldseek/bin/foldseek`（10-941cd33） | `/data1/lxg/miniconda3/envs/rfd4_py312/bin/foldseek`（11.b853a93） |
| 数据来源 | `4_expend_generate/scale`（500 设计、扁平 `batchNN_seedS`） | `4_expend_generate_p6000/{P12,P123}`（3000 设计、`<framework>/<candidate_dir>/seed_<S>/`） |
| 评估层级 | 单 mode / 单框架 / 5 批次 | **mode → 候选 arm**：P12 有 1 个 arm，P123 有 2 个 arm；每个 arm 独立评估目录 |
| 子文件夹 | 无候选层 | `inputs|evaluation|clusters|reports/<mode>/<framework>/<arm>/`；**不同候选不合并** |
| GPU | 4 卡（0-3），`gen_njobs=4` | 8 卡（0-7），每 arm 8 分片；各 arm 顺序执行 |
| 设计身份 | rep 0..499 全局唯一，软链名沿用生成名 | 软链名 `CD3__<framework>__<mode>__s<seed>_rep<rep>_generated.cif`；`manifest` 记 `mode/framework/arm/batch/seed/rep/global_rep/design_id` |
| `design_id` | `design_P12_ADI-98218_rep000` | `design_<mode>_<framework>_<arm>_s<seed>_rep<NNN>` |
| `global_rep` | 0..499 | 每个 arm 内 0..999 |
| design 指标基线 | `all_inline_metrics_with_cdr_torsion`（147 列） | `all_inline_metrics`（无 `cdr_torsion_naturalness.*`；本机无 CDR torsion 参考数据） |
| MSA | `msa_dir=null` | 省略：本机 RFD4 0.0.3 `evaluate.yaml` 无 `msa_dir` 键；单序列语义不变 |
| 分层维度 | `batch`（5 个规模批次） | `batch` = `seed_<S>`（每个 arm 5 个 seed 任务） |
| 框架对比 | 读旧 `0_campaign_ledger`（pilot 14 + scale 500） | `mode_compare.py` 只读本目录评估结果，跨模式/arm 统一聚类；**不读不写旧账本** |

---

## 2. 评分口径声明（阅读结果前必读）

| 项 | 取值 | 说明 |
|---|---|---|
| refolding oracle | `metrics/refolding_oracles=af3` → `af3_ppi` + `af3_apo` | `check` 硬断言 `oracle_name: af3_ppi` / `af3_apo` 存在且无 `of3`；**严格使用 AF3** |
| metrics_tags | `[design,hotspot_conditioning,3d_coordinate_conditioning,internal_coordinate_conditioning,interchain_interactions,cms,antibody,ppi_refolding,apo_refolding]` | 与 `4_expend_generate_p6000` / `3_small_generate_eval_p6000` 逐字一致 |
| inline metrics | `metrics/inline_metrics=all_inline_metrics` | 本机无 `metrics/cdr_torsion_data`，不启用 CDR torsion |
| pre_oracle_filters | `~metrics/pre_oracle_filters`（关闭） | 不让过滤器改写 `pass` |
| 删除行为 | `delete_failing_pre_oracle=false`、`compress_outputs=false` | 绝不删输入 |
| MSA | 单序列（不注入 MSA） | 与生成阶段一致；绝对置信度低于注入 MSA 的 pilot 管线，排序/相对比较仍有效 |
| 未启用 | `unconditional_refolding`、`developability`、`dna_*`、`motif_*`、`sm_*`、`ame_*`、`disco_*` | 见 §8 禁止项 |

**AF3 产物**：每个设计在 `evaluation/<mode>/<framework>/<arm>/evaluation_samples/<example_id>/` 下得到
`*_af3_ppi_refolded.cif`、`*_af3_ppi_confidences.json`、`*_apo_af3_apo_refolded.cif`、
`*_apo_af3_apo_confidences.json`，以及 `foldseek_input_chains/<ds_hash>/all/*_chain.cif`（设计链 `H_1`）。

---

## 3. 数据来源与设计身份

生成输出布局（只读）：

```
4_expend_generate_p6000/
├── P12/ADI-98218_seed_10086/seed_44_rep0/seed_{53..57}/inference_samples/<eid>/<eid>_generated.cif
└── P123/h-NbBCII10/
    ├── seed_43_rep0/seed_{43..47}/inference_samples/<eid>/<eid>_generated.cif
    └── seed_45_rep4/seed_{48..52}/inference_samples/<eid>/<eid>_generated.cif
```

- **候选 arm = `4_expend` 里的 `candidate_dir`**（`task` 的第一段，如 `seed_43_rep0`）。
  `run_info.txt` 的 `candidate_slug` 是**任务级**（如 `seed_44_rep0__seed_53`），
  `build_inputs.py` 会自动归一化到 arm。
- 同一 mode 下不同 seed 任务的 `<eid>` 相同（`CD3__<framework>__<mode>_repN`），因此
  `build_inputs.py` 为每个设计建唯一软链（放在对应 arm 目录内）：

  ```
  CD3__<framework>__<mode>__s<seed>_rep<rep>_generated.cif
  ```

  它派生唯一 `example_id = <stem>_<hash8(rel)>`；`_manifest.tsv` 记
  `mode/framework/arm/batch(=seed_<S>)/seed/candidate_slug/global_rep/rep/design_id/source_example_id/cif_path/bytes/cif_sha256/vhh_length/sequence_sha256/link_name/link_path`。
- `arm` 写入路径、manifest 与报告；**P123 的 `seed_43_rep0` 与 `seed_45_rep4` 各自独立成
  `inputs|evaluation|clusters|reports/P123/h-NbBCII10/<arm>/`，绝不合并**。
- `build_inputs.py` 与 `4_expend` 自带的 `sample_manifest.tsv` 交叉校验 `bytes`/`sha256`，
  并从生成 CIF 的 `H` 链并行提取 `vhh_length`/`sequence_sha256`。

---

## 4. 一键复现

```bash
cd /data1/cyx/CD3-VHH/5_evaluation_aggregation_p6000

# 0) 建/校验全部 arm 的输入农场（含序列元数据）
bash scripts/run_evaluate.sh prep --mode all

# 1) 零 GPU 配置校验（Hydra --cfg job --resolve + AF3 断言 + 农场计数 + GPU/磁盘门禁）
bash scripts/run_evaluate.sh check --mode all

# 2) 2 设计冒烟标定（AF3 真实折叠；写 expected_columns.txt / smoke_timing.json）
bash scripts/run_evaluate.sh smoke --mode all

# 3) 正式分片评估（每 arm 8 分片 × 1 GPU，错峰 45 s；3 个 arm 顺序执行）
bash scripts/run_evaluate.sh eval --mode all

# 4) 聚合 + FoldSeek 聚类 + 报告（逐 arm）
for spec in "P12 seed_44_rep0" "P123 seed_43_rep0" "P123 seed_45_rep4"; do
  set -- $spec
  bash scripts/run_evaluate.sh aggregate --mode $1 --arm $2
  bash scripts/run_evaluate.sh cluster   --mode $1 --arm $2
  bash scripts/run_evaluate.sh report    --mode $1 --arm $2
done

# 5) 跨模式/候选对比：P12 vs P123 + 3 个 arm（统一 chain 池一次聚类）
bash scripts/run_evaluate.sh modes

# 或一条命令：全部 arm 全流程 + 跨模式对比（前台）
bash scripts/run_evaluate.sh full

# 只跑某一个 arm
bash scripts/run_evaluate.sh full --mode P123 --arm seed_45_rep4
```

### 4.1 后台无人值守运行（关闭电脑/GUI 后仍在服务器继续）

```bash
cd /data1/cyx/CD3-VHH/5_evaluation_aggregation_p6000
setsid nohup bash scripts/run_full_detached.sh \
  > _logs/full_detached_$(date +%Y%m%d_%H%M%S).out 2>&1 < /dev/null &
echo $! > _logs/full_detached.pid
ln -sfn "$(ls -t _logs/full_detached_*.out | head -1 | xargs basename)" _logs/full_detached.latest.out
```

`run_full_detached.sh` 依次对 3 个候选 arm 执行 `all`（prep→check→eval→aggregate→
cluster→report），最后执行 `modes`；**单个 arm 失败不中断后续 arm**，失败清单写入
`_logs/full_detached.failed`。运行结束写 `_logs/full_detached.exit`（0=全部成功）。

监控命令：

```bash
cd /data1/cyx/CD3-VHH/5_evaluation_aggregation_p6000
tail -f _logs/full_detached.latest.out
cat _logs/full_detached.failed 2>/dev/null || echo "no failures"
cat _logs/full_detached.exit 2>/dev/null || echo "still running"
nvidia-smi
cat _logs/run_status_<MODE>_<ARM>_job*.tsv
```

底层命令（`run_evaluate.sh` 固化，`eval` 分片版，每个 arm 独立）：

```bash
source scripts/env_eval.sh
cd /data1/lxg/RFD4-Proteina
rfd4-evaluate \
  inputs=$EVAL_ROOT/inputs/$MODE/$FRAMEWORK/$ARM \
  out_dir=$EVAL_ROOT/evaluation/$MODE/$FRAMEWORK/$ARM \
  metrics_tags='[design,hotspot_conditioning,3d_coordinate_conditioning,internal_coordinate_conditioning,interchain_interactions,cms,antibody,ppi_refolding,apo_refolding]' \
  metrics=all_metrics metrics/refolding_oracles=af3 metrics/inline_metrics=all_inline_metrics \
  '~metrics/pre_oracle_filters' delete_failing_pre_oracle=false compress_outputs=false \
  job_id=<0..7> gen_njobs=8 hydra.run.dir=<out>/hydra/job<N>
```

聚合与聚类（**必须传目录、必须 `--cleanup_chains=False`**）：

```bash
python -m rfproteina.inference_utils.aggregate_metrics \
  evaluation/$MODE/$FRAMEWORK/$ARM/evaluation_metrics \
  --cleanup_chains=False --foldseek_threads=32 --sequence_probability_workers=32
python -m rfproteina.inference_utils.aggregate_metrics \
  evaluation/$MODE/$FRAMEWORK/$ARM/evaluation_metrics \
  --cluster_with_foldseek --cleanup=False --cleanup_chains=False --foldseek_threads=32
```

---

## 5. 目录结构

```
5_evaluation_aggregation_p6000/
├── config/
│   ├── eval_plan_p6000.json          # 冻结的唯一事实源（mode→arm、8 GPU、AF3 协议）
│   └── criteria_af3dual_v1.json      # 版本化 passer 判据（immutable，沿用）
├── scripts/
│   ├── env_eval.sh                   # 环境入口：env_p6000.sh + RFD4 .env.local
│   ├── eval_paths.py                 # 路径/mode/arm 解析与源数据校验
│   ├── build_inputs.py               # 每 arm 输入农场（唯一软链 + manifest）
│   ├── run_evaluate.sh               # 主 runner（prep/check/smoke/eval/…/modes/full）
│   ├── post_eval.py                  # 审计、宽表、分层、多阈值聚类、provenance、报告
│   ├── family_analysis.py            # 稳定家族 / 孤立神迹 / per-seed GPU 分摊
│   ├── mode_compare.py               # P12 vs P123 / 候选 arm 对比（不依赖旧账本）
│   ├── run_full_detached.sh          # 后台全流程（3 arm 串行 + modes；容错/幂等）
│   ├── collect_results.py            # 汇总 artifact → reports/RESULTS_SUMMARY.{md,json}
│   └── make_results_docx.py          # 排版版 Word 报告 → reports/RESULTS_SUMMARY.docx
├── inputs/<mode>/<framework>/<arm>/*.cif + _manifest.tsv
├── evaluation/<mode>/<framework>/<arm>/
│   ├── evaluation_samples/<eid>/…    # AF3 ppi + apo 重折叠产物 + foldseek chain
│   ├── evaluation_metrics/           # per_example_metrics_job0..7.csv → per_example_metrics.csv 等
│   └── hydra/job0..7/
├── clusters/<mode>/<framework>/<arm>/tm{0.5,0.7,0.8,0.95}/
├── reports/<mode>/<framework>/<arm>/ # 单 arm artifact（见 §7）
├── reports/modes/                    # 跨模式/arm 对比 + 统一 chain 池
├── inputs_smoke/  smoke/             # 冒烟
└── _logs/                            # driver/job/status（文件名含 MODE_ARM）
```

---

## 6. 门禁与验收标准

- `check`（零 GPU，逐 arm）：`af3_ppi` + `af3_apo` 激活且无 `of3`；tags 恰好 9 项且不含禁用标签；
  `pre_oracle_filters` 移除；`delete_failing_pre_oracle=false`；农场 CIF = `expected_designs`（每 arm 1000）；
  `AF3_IMAGE`/AF3 权重（`af3.bin` 或 `af3.bin.zst`）/`FOLDSEEK_EXEC` 可用；GPU 空闲；`/data1` ≥ 20 GiB。
- `smoke`（逐 arm）：2 设计（manifest 首/末 `global_rep`）；行数=2、`example_id` 唯一、`chain_of_interest==H_1`
  且 `designed_chain_path` 存在；4 个 oracle 产物路径存在；关键指标非 NaN；`all_metrics_present==1`；
  写 `expected_columns.txt` 与 `smoke_timing.json`。
- `aggregate`/`cluster`（逐 arm）：`per_example_metrics.csv` 行数 = 1000、`example_id` 唯一、
  与 `_manifest.tsv` 集合相等；关键列非空率 100%；`foldseek_cluster_id` 非空率 100% 且簇数 ≥ 1
  （簇数=1 时打印 WARN 并记录 `single_family=true`）。
- 通过率一律**三态**（pass / fail / missing）并给双分母：`pass/(pass+fail)` 与 `pass/expected`；
  `missing` 既不算通过也不算失败。聚类后给两个不可混用的簇级指标：
  `clustered_pass_rate`（通过簇数/设计数）与 `passing_cluster_fraction`（通过簇数/总簇数）。

---

## 7. Artifact 索引

单 arm（`reports/<mode>/<framework>/<arm>/`）：

| 文件 | 用途 |
|---|---|
| `evaluation/<mode>/<framework>/<arm>/evaluation_metrics/per_example_metrics.csv` | **设计级主表**（1000 行/arm） |
| `reports/<mode>/<framework>/<arm>/per_design_wide.csv` | 主表 + manifest 元数据（含 arm） |
| `reports/<mode>/<framework>/<arm>/completeness.json` / `completeness_2_1.json` / `completeness_2_2.json` | 行数/唯一性/关键列/聚类门禁 |
| `reports/<mode>/<framework>/<arm>/missing_designs.tsv` / `failing_designs.tsv` | 缺失与失败 triage |
| `reports/<mode>/<framework>/<arm>/per_batch_summary.csv` | 按 seed 任务（`batch=seed_<S>`）的 pass/fail/missing、簇数、GPU 分摊 |
| `reports/<mode>/<framework>/<arm>/pass_rate_summary.json` | 三态 + 双分母 + 各 TM 簇数 + families 段 |
| `reports/<mode>/<framework>/<arm>/foldseek_clusters_tm{50,70,80,95}.tsv` | design 粒度聚类表（含 `is_representative`） |
| `reports/<mode>/<framework>/<arm>/top_families.tsv` / `singleton_outliers.tsv` / `family_summary.json` | 家族级解读 |
| `reports/<mode>/<framework>/<arm>/provenance.json` / `resolved_evaluate.yaml` | 命令、tags、AF3/FoldSeek 版本、plan sha256、arm 级 GPU-h |
| `reports/<mode>/<framework>/<arm>/evaluation_report.md` | 人读报告 |
| `reports/<mode>/<framework>/<arm>/expected_columns.txt` / `smoke_timing.json` / `smoke_gates.json` | 列基线 / 冒烟标定 |

跨模式/候选（`reports/modes/`）：

| 文件 | 用途 |
|---|---|
| `mode_comparison.csv` / `mode_comparison.md` / `mode_comparison.json` | **P12 vs P123（mode 层）与候选 arm 层对比** |
| `mode_designs.tsv` | 逐设计身份（mode/arm/framework/seed/rep）、判据与统一簇号 |
| `mode_passers.tsv` | 通过者明细 |
| `mode_top_clusters.tsv` | 每个 mode/arm 的 top cluster + TM 0.95 子簇 |
| `mode_chains/pool/` | 统一聚类池（3 个 arm 全部 designed chain） |

> **汇总与排版文档**：`reports/RESULTS_SUMMARY.md`（纯文本）、`reports/RESULTS_SUMMARY.json`（机读）、
> `reports/RESULTS_SUMMARY.docx`（Word 排版版，9 页，含封面/核心结论/19 张编号表/附录，由
> `scripts/make_results_docx.py` 从 artifact 生成）。

---

## 8. 禁止操作清单

1. 不留 `job_id` 指向同一 `out_dir` 跑 `rfd4-evaluate`（会覆盖 `per_example_metrics.csv`）。
2. 聚合时让 `cleanup_chains` 取默认 True（会删掉唯一的 `foldseek_input_chains/`）。
3. `delete_failing_pre_oracle=true`（会删 canonical 生成产物）。
4. 开跑后改名/删除 `inputs/<mode>/<framework>/<arm>/*` 链接（`example_id` 依赖相对路径，AF3 缓存全失效）。
5. 手工移动/改名 `evaluation_metrics/*.csv`（破坏 mtime 去重/聚合语义）。
6. 把 `inputs=` 指向 `4_expend_generate_p6000` 根或 `inference_samples` 根（重复计数，混入 af3 产物）。
7. **把不同候选 arm（P123 的 `seed_43_rep0` 与 `seed_45_rep4`）合并进同一 inputs/out_dir。**
8. 把 refolding oracle 换成 `of3`，或关闭 AF3 oracle（`严格使用 AF3` 是硬约束）。
9. 改 `0_campaign_ledger/` 的 SQLite 与 config（p6000 不在旧账本体系内）。
10. 拿 `singleton_outliers.tsv` 当框架/参数决策依据（只建议人工结构审查）。

---

## 9. 预算与性能

`config/eval_plan_p6000.json → budget`：`gpu_hours_cap = 40.0`，
`apo_split_threshold_gpu_hours = 32.0`。旧服务器 500 设计实测 1.945 GPU-h；按此线性外推
3000 设计约 11.7 GPU-h，8 卡墙钟约 1.5 h 量级（另加每 arm 启动错峰与设计指标计算）。
冒烟实测与全量实耗见 §12。

---

## 10. 环境

```bash
source /data1/cyx/CD3-VHH/5_evaluation_aggregation_p6000/scripts/env_eval.sh
# = env_p6000.sh + RFD4-Proteina/.env.local + FOLDSEEK_EXEC
```

- Python/依赖：`/data1/lxg/miniconda3/envs/rfd4_py312`（RFD4-Proteina 0.0.3；torch 2.14.1+cu132）。
- AF3：本 pipeline 用 RFD4 的 apptainer 路径（`of3_af3_refolding_env-cuda13.sif`）与 `af3.bin.zst` 权重。
- GPU：8 × NVIDIA RTX PRO 6000 Blackwell Server Edition（96 GB）；`CUDA_VISIBLE_DEVICES=0..7`。
- 运行前先 `nvidia-smi`；`check`/`eval` 的 `gpu_guard` 会等待并拒绝被占用（>1 GiB）的 GPU。

---

## 11. 与旧版差异 / 迁移确认

- 旧 `5_evaluation_aggregation/` 未改动；其 `config/eval_plan.json` 仍指向旧服务器路径。
- 旧服务器 `0_campaign_ledger`（pilot 14 + scale 500）不适用于 p6000 数据；`mode_compare.py`
  不读不写它，也不生成 registration proposal。
- 旧 `framework_compare.py` 的判据口径（`cd3vhh-af3dual-v1` + 并行 `cd3vhh-antibody-v1`）沿用；
  p6000 产出的是 **P12 vs P123（mode 层）与 3 个候选 arm 层** 对比。
- 旧报告列中的 `cdr_torsion_naturalness.*` 在 p6000 基线中不存在（数据未安装），属于基线差异。
- 按用户要求：P123/h-NbBCII10 的 `seed_43_rep0` 与 `seed_45_rep4` 各自对应独立子文件夹，
  分别作为 `eval_plan_p6000` 的一个 arm 评估；P12 的 `seed_44_rep0` 同样按 arm 子文件夹组织。

---

## 12. 实际结果

正式运行：`scripts/run_full_detached.sh`（`setsid nohup`，脱离会话），2026-12-26 17:55→19:11，
退出码 `exit=0`，无失败。3 个 arm 共 3000 个设计**全部完成 AF3（af3_ppi + af3_apo）评估**，
0 缺失；8 分片全部 `exit_code=0`；`collect_results.py` 汇总见 `reports/RESULTS_SUMMARY.md`。

### 12.1 P12 / ADI-98218_seed_10086 / `seed_44_rep0`

| 项 | 实测值 |
|---|---|
| 设计级主表 | 1000 行 × 117 列（含聚类列），`example_id` 唯一；与 manifest 集合相等 |
| 缺失 | 0 / 1000 |
| 关键 AF3 列非空率 | `overall_plddt` / `ptm_coi` / `min_ipae_coi` / 4 个 RMSD 均 100% |
| 通过率（三态） | antibody `8 pass / 992 fail / 0 missing`（0.80%）；ppi `3 / 997 / 0`（0.30%）；interface（二者同时）`1` |
| FoldSeek 簇数（TM 0.5/0.7/0.8/0.95） | `1 / 1 / 1 / 2`（单一家族；TM0.95 才分出 2 簇） |
| 稳定家族 | 1 个（成员 1000、passer 8；代表 `design_P12_ADI-98218_seed_10086_seed_44_rep0_s54_rep035`；passer `min_ipae_coi` 1.681±0.174、rmsd 1.814±0.145） |
| 记录 GPU-h | 0.497（P12 在 arm 重构前已完成约 640 个设计的折叠并保留缓存，故只统计最终 arm 运行） |
| 墙钟 | eval 17:56:07→18:09:02；report 完成 18:10:38 |

### 12.2 P123 / h-NbBCII10 / `seed_43_rep0`

| 项 | 实测值 |
|---|---|
| 设计级主表 | 1000 行 × 117 列，0 缺失；`example_id` 唯一；与 manifest 集合相等 |
| 通过率（三态） | antibody `1 / 999 / 0`（0.10%）；ppi `0 / 1000 / 0`；interface `0` |
| FoldSeek 簇数（TM 0.5/0.7/0.8/0.95） | `1 / 1 / 1 / 10` |
| 稳定家族 | **0**（唯一 antibody passer 为孤立通过，未形成 ≥3 passer 的稳定家族） |
| 记录 GPU-h | 2.924（全新评估） |
| 墙钟 | 18:10:38→18:39:59 |

### 12.3 P123 / h-NbBCII10 / `seed_45_rep4`

| 项 | 实测值 |
|---|---|
| 设计级主表 | 1000 行 × 117 列，0 缺失；`example_id` 唯一；与 manifest 集合相等 |
| 通过率（三态） | antibody `1 / 999 / 0`（0.10%）；ppi `1 / 999 / 0`（0.10%）；interface `1` |
| FoldSeek 簇数（TM 0.5/0.7/0.8/0.95） | `1 / 1 / 1 / 8` |
| 稳定家族 | **0** |
| 记录 GPU-h | 2.976（全新评估） |
| 墙钟 | 18:39:59→19:09:59 |

### 12.4 跨模式/候选对比（`reports/modes/`）

- 统一 chain 池：3000/3000 条 designed chain，全池一次聚类；检查项
  `design_ids_unique`、`metrics_all_rows_matched`、`cluster_primary_ok`、
  `cluster_coverage_complete`、`gpu_hours_complete`、`n_designs_equals_expected` 全部为 true。
- 判据：AF3 双阈值 v1（`overall_pae<5` 且 `plddt>90` 且 `min_ipae_coi<=2`）**全池 0 通过**
  （与旧 500 设计结论一致：AF3 整体 pAE 被 CD3 靶链跨链 PAE 主导）；决策判据自动回退到
  `interface = antibody.pass ∧ ppi.pass`。
- mode 层（合并 arm）：

  | mode | attempts | missing | antibody pass | ppi pass | interface pass | 稳定家族(interface) | 记录 GPU-h | verdict |
  |---|---|---|---|---|---|---|---|---|
  | P12 | 1000 | 0 | 8 | 3 | 1 | 0 | 0.497 | hold_no_stable_family |
  | P123 | 2000 | 0 | 2 | 1 | 1 | 0 | 5.900 | hold_no_stable_family |

- arm 层：P12/`seed_44_rep0`（antibody 8、ppi 3、interface 1）；P123/`seed_43_rep0`（1、0、0）；
  P123/`seed_45_rep4`（1、1、1）。P123 内两候选 arm 的 ppi/interface 通过数：`seed_45_rep4` 略优；
  antibody 两者持平。
- **判定口径**：两 mode 的 verdict 均为 `hold_no_stable_family`（在 interface 决策判据下每个 mode
  仅 1 个通过设计，未形成 ≥3 的稳定家族）；`hold_*` 表示当前数据不足以做保留/淘汰决策，
  不是“通过”。若只看 antibody 判据，P12 有 1 个稳定家族（8 个 passer），P123 两个 arm 各仅 1 个。
- 最佳簇：P12 mode 最佳 `design_P12_ADI-98218_seed_10086_seed_44_rep0_s54_rep046`
  （min_ipae 1.425、pAE 6.358、pLDDT 89.05）；P123 mode 最佳
  `design_P123_h-NbBCII10_seed_45_rep4_s51_rep002`（min_ipae 1.185、pAE 5.465、pLDDT 90.70）。
- 全量记录 GPU-h：`0.497 + 2.924 + 2.976 = 6.397`（P12 含缓存复用，见 12.1 注）。
- SF 结论：3000 个设计在 TM≤0.8 下均为单一家族（每 arm 1 簇）；TM0.95 下 P12=2 簇、
  P123/seed_43_rep0=10 簇、P123/seed_45_rep4=8 簇，可用于族内局部优化起点，但不得读作“家族级通过率”。

### 12.5 冒烟与端到端验收

- `smoke --mode all`：3 个 arm 各 2 设计均 **AUDIT PASS**（AF3 真实折叠，`af3_ppi+af3_apo`），
  写 `expected_columns.txt`（117 列基线）/`smoke_timing.json`/`smoke_gates.json`；单卡外推约
  12.1–12.5 GPU-h（含 apptainer/AF3 冷启动），`decision=SINGLE_PASS`。
- `check --mode all`：3 个 arm 全部 PASS（AF3 oracle 断言、tags=9、pre_oracle_filters 移除、
  农场 CIF=1000、GPU/磁盘门禁）。
- `aggregate` + `cluster` + `report`：3 个 arm 全部成功，`completeness{, _2_1, _2_2}.json` 门禁通过；
  `modes`（3000 chain 统一聚类）成功，`exit=0`。
- 结果汇总：`reports/RESULTS_SUMMARY.md`（纯文本）/ `.json`（机读）/ `.docx`（Word 排版版，9 页）；
  各 arm 报告：`reports/<mode>/<framework>/<arm>/evaluation_report.md`。
- Word 版重新生成：
  `/data1/lxg/venvs/office-docs/bin/python scripts/make_results_docx.py`
  （只读 artifact；需先用 `python3 scripts/collect_results.py` 刷新汇总）。
