# 4_expend_generate_p6000

`CD3-VHH` 扩大生成阶段在本机（8 × RTX PRO 6000 Blackwell 96GB）上的适配版本。
内容来自旧服务器的 `4_expend_generate/`，已按本机路径、环境和硬件重写；
生成与评估口径与 `3_small_generate_eval_p6000/` 保持一致。

## 1. 本机适配要点

| 项目 | 旧 `4_expend_generate` | 本目录 `4_expend_generate_p6000` |
|---|---|---|
| 项目根路径 | `/home/usr001/CD3-VHH` | 由脚本位置推导为 `/data1/cyx/CD3-VHH` |
| 环境 | `1_environment/env.sh` | `1_environment/env_p6000.sh`（`RFD4_ENV_FILE` 可覆盖） |
| RFD4 模型/源码 | 旧服务器路径 | `/data1/lxg/RFD4-Proteina` |
| 生成代码 | `$PROJECT/generate` | `$PROJECT/generate`（当前为 `/data1/cyx/CD3-VHH/generate`，含 `cd3_hotspot_sampling.py`） |
| 候选来源 | 旧 `pass_candidates.json`（annotated 输入） | `3_small_generate_eval_p6000/pass_candidates.json`（通过初筛的 `..._generated.cif`） |
| GPU | 4 卡（0-3），`gen_njobs=4` | 默认 8 卡（0-7），`gen_njobs=8`；可用 `--gpus 0,1,2,3` 指定具体编号，分片数默认等于所选卡数 |
| 每任务 replicate | 100 | 默认 200；seed 模式下每个 seed 单独 200（单卡） |
| 候选去重 | 按框架去重 | 默认按 `(group, framework)` 去重；`--per-candidate` 时每个候选独立；`--seeds-per-candidate` 时每个候选再按 seed 拆任务 |
| 指标 | 仅 design 级，无 AF3 | design + AF3 refolding（`af3_ppi` + `af3_apo`） |
| 批次/账本 | `scale/*` + `0_campaign_ledger/scale_plan.json` | 无（p6000 不在旧账本体系内） |

候选解析规则：`pass_candidates.json` 中的生成候选按
`.../<P12|P123>/<framework>/seed_*/inference_samples/..._generated.cif` 解析出
`(group, framework)`，去重后映射到 `2_annotated-cif/inputs/<group>/<framework>/
CD3__<framework>__<group>.cif` 作为扩大生成的 annotated 输入。
当前 3 个通过设计映射为 2 个任务：

- `P12/ADI-98218_seed_10086`
- `P123/h-NbBCII10`

映射明细每次运行写入 `_logs/<timestamp>_<pid>/candidate_map.tsv`，同时写入各任务
`run_info.txt` 的 `source_candidates=`，便于追溯。

当多个生成候选来自同一框架时，默认只扩产 1 个任务；加 `--per-candidate` 可让每个候选
分别成一个任务，输出到 `<group>/<framework>/<seedX_repY>/`，并自动分配互不重叠的 seed 段
（第 i 个任务使用 `SEED + i*NUM_JOBS .. SEED + i*NUM_JOBS + NUM_JOBS - 1`），避免相同
输入+相同 seed 产生完全重复的结构。

如果要求“每个候选 5 个 seed、每个 seed 200 个”，再加 `--seeds-per-candidate 5`：

- 每个候选拆成 5 个 seed 任务，输出到
  `<group>/<framework>/<候选slug>/seed_<S>/`；
- 第 i 个候选使用 seed 段 `SEED + i*5 .. SEED + i*5 + 4`，因此
  `--seed 43` 时候选 1 用 43–47、候选 2 用 48–52，互不重叠；
- 每个 seed 任务是独立的单卡 200-rep 任务（`gen_njobs=1`，不会把 seed 再拆成派生 seed），
  `--gpus` 的每张卡起一个 worker，4 张卡并发跑 4 个 seed 任务。

## 2. 文件

| 文件 | 作用 |
|---|---|
| `run_expand_generate.sh` | 主 runner：候选解析、多卡分片生成、canonicalize、验收、汇总 |
| `verify_expand_outputs.py` | 验收器 + 分片规范化（AF3 感知，多卡分片） |
| `summarize_expand.py` | 汇总全部任务指标、按 antibody/ppi 判据初筛，输出 JSON/CSV |

旧目录里的 `run_scale_batches.sh`、`summarize_scale.py`、`migrate_layout.py` 未直接搬过来：

- `run_scale_batches.sh` / `summarize_scale.py` 依赖旧服务器的
  `0_campaign_ledger/config/scale_plan.json`、`campaign.sqlite` 与 5×100 批次扁平布局，
  这些数据仍指向旧路径且属于旧账本流程；
- `migrate_layout.py` 是旧服务器上一次性的布局迁移工具，p6000 没有待迁移的历史数据。

p6000 的汇总/初筛由 `summarize_expand.py` 取代，判定阈值与
`3_small_generate_eval_p6000/select_pass_candidates.py` 完全一致。

## 3. 运行

建议在 `tmux`/`screen` 或 `setsid nohup` 下运行。

```bash
cd /data1/cyx/CD3-VHH/4_expend_generate_p6000

# 1) 只做候选解析 + 本次所用分片的配置解析 + P3 热点预检，不占 GPU
bash run_expand_generate.sh --check

# 2) 正式生成（默认 200 reps、8 卡、seed 42、AF3）
bash run_expand_generate.sh

# 3) 只用指定编号的 GPU（例如 0、1、2、3 卡；gen_njobs 自动变成 4）
bash run_expand_generate.sh --gpus 0,1,2,3

# 4) 两个候选各自 5 个 seed × 200 个（候选1 seed 43–47，候选2 seed 48–52）
#    每个 seed 单卡 200 个，4 张卡并发跑 4 个 seed 任务，共 10 个任务
CD3_EXPAND_CANDIDATES=$PWD/pass_candidates_p123_2x5x200.json \
  bash run_expand_generate.sh --gpus 0,1,2,3 --per-candidate \
  --seeds-per-candidate 5 --seed 43

# 5) 只重跑/补跑单个任务
bash run_expand_generate.sh --only P123/h-NbBCII10

# 6) 显存不足时降 batch 续跑（skip_existing=true，已生成的结构会跳过）
bash run_expand_generate.sh --batch-size 4

# 7) 只运行验收器
bash run_expand_generate.sh --verify-only

# 8) 只做汇总/初筛
python3 summarize_expand.py
```

`--gpus` 只接受具体编号（0-7，逗号分隔，不允许重复），不能只写数量。默认不传时使用
`0,1,2,3,4,5,6,7`。`--njobs` 默认等于 `--gpus` 传入的卡数；如显式传 `--njobs`，必须
不超过所选卡数（例如 `--gpus 0,1,2,3 --njobs 2` 只会使用前 2 张、2 个分片）。
在 `--seeds-per-candidate` 模式下，每个 seed 任务固定单卡，`--gpus` 的卡数就是并发
worker 数，不能再设置 `--njobs > 1`。

常用覆盖变量（均可用命令行参数替代）：

```bash
CD3_EXPAND_REPLICATES=200
CD3_EXPAND_BATCH_SIZE=8
CD3_EXPAND_GPUS=0,1,2,3,4,5,6,7
# CD3_EXPAND_NJOBS 不设时默认等于所选 GPU 数；仅在需要限制分片数时设置
CD3_EXPAND_SEED=43
CD3_EXPAND_SEEDS_PER_CANDIDATE=0   # >0 时启用 seed 任务模式
CD3_EXPAND_OUT_ROOT=/path/to/out
CD3_EXPAND_CANDIDATES=/path/to/pass_candidates.json
CD3_EXPAND_INPUT_ROOT=/path/to/2_annotated-cif/inputs
CD3_EXPAND_METRICS=af3        # af3 | design | none
```

## 4. 输出布局

每个任务一个目录（默认 `OUT_ROOT` 为本目录）：

```
<P12|P123>/<framework>/
  inference_samples/
    CD3__<framework>__<group>_rep0/
      CD3__<framework>__<group>_rep0_generated.cif
      CD3__<framework>__<group>_rep0_af3_ppi_refolded.cif
      CD3__<framework>__<group>_rep0_af3_ppi_confidences.json
      CD3__<framework>__<group>_rep0_apo_af3_apo_refolded.cif
      CD3__<framework>__<group>_rep0_apo_af3_apo_confidences.json
    ...
  inference_metrics/per_example_metrics.csv
  hotspot_sampling.jsonl           # 仅 P12
  generate.log
  run_info.txt
  run_status.tsv
  sample_manifest.tsv
  design_index.tsv
  _shards/                         # 8 个分片的原始件归档
```

seed 任务模式（`--seeds-per-candidate N`）在候选目录下再按 seed 建任务目录：

```
<P12|P123>/<framework>/<candidate_slug>/
  seed_43/
    inference_samples/CD3__<framework>__<group>_rep0/...
    inference_metrics/per_example_metrics.csv
    generate.log
    run_info.txt
    run_status.tsv
    sample_manifest.tsv
  seed_44/
  ...
```

正式运行流程：

1. 每个任务用所选 GPU 数量个进程、每个进程绑定 1 张指定 GPU，通过官方
   `gen_njobs=<所选卡数> / job_id=0..<所选卡数-1>` 分片，replicate 尽量均分，
   seed 从 42 开始连续分配（默认 8 卡时为每片 25 个 replicate、seed 42..49）；
2. 全部分片成功后自动 `--canonicalize`：目录重命名为全局 `rep0..rep199`，AF3
   `refolded`/`confidence` 文件与 CSV 中的路径同步改写，分片原始件归档到 `_shards/`；
3. 自动运行验收并写 `verify_report.tsv`；
4. 自动运行 `summarize_expand.py`，写 `summary_expand_metrics.csv`、
   `summary_expand_full.csv`、`summary_expand.json` 与
   `pass_candidates_expand.json`。

seed 任务模式下跳过第 1 步的分片：每个 `(候选, seed)` 任务单卡直接生成 200 个
（`gen_njobs=1`，不做 job 级 seed 派生），`--gpus` 的每张卡一个 worker，自动并发。
全部 seed 任务完成后同样执行验收与汇总。

运行日志在 `_logs/<timestamp>_<pid>/`，包含 `settings.txt`、`candidate_map.tsv`、
每个任务的 resolved 配置和 P12 热点预检结果。

## 5. 验收标准（AF3 模式）

`verify_expand_outputs.py` 默认按 AF3 模式检查：

- `inference_samples/` 恰好是 `rep0..rep199`（或对应 `--num-replicates`）；
- 每个 rep 的 generated CIF 存在、非空、可被 gemmi 解析；
- 每个 rep 的 2 个 AF3 refolded CIF + 2 个 confidence JSON 齐全；
- `per_example_metrics.csv` 行数/ID 覆盖完整，含
  `oracle_ppi.*`、`oracle_apo.apo.*`、`refolded_*`、`refolded_apo_holo_rmsd.apo.rmsd`
  等 AF3 列，且 `antibody.all_metrics_present` 与 `ppi.all_metrics_present` 全为 1；
- `run_status.tsv` 的 `exit_code=0`，`generate.log` 含 `Generation complete` 且无
  Traceback/OOM。

## 6. 资源建议

- 本机 8 × 96GB 显存，`batch_size=8` 默认按 4 卡时代已验证值保留；如遇 OOM 用
  `--batch-size 4` 续跑即可，已完成的 replicate 不会重跑。
- 每任务 200 reps 分到所选卡数上（默认 8 卡时每卡 25 reps）；两个任务串行执行。
- seed 模式：10 个 seed 任务（2 候选 × 5 seed）单卡各 200 reps，`--gpus 0,1,2,3`
  时 4 个 worker 并发；总 GPU 工作量 2000 reps，预计需要数小时。
- 所有大文件输出均在 `/data1` 下；运行前用 `nvidia-smi` 确认没有他人占用目标 GPU。

## 7. 本版验证记录

- `--check`：默认 2 任务/8 分片模式、以及 seed 模式（2 候选 × 5 seed = 10 任务）
  的配置解析、AF3 oracle、P12 热点预检全部通过。
- 冒烟：在临时输出目录用 2 个任务 × 16 reps（8 卡、AF3）跑通
  `分片生成 -> canonicalize -> verify -> summarize`，验收结果为
  `generate=16/16, af3_artifacts=64` per task、状态 `OK`。
- 自定义 GPU 冒烟：`--gpus 6,7 --only P123/h-NbBCII10 --num-replicates 2`
  仅使用物理 GPU 6、7（`gen_njobs=2`），验收 `generate=2/2`、状态 `OK`。
- seed 任务冒烟：2 候选 × 2 seed × 2 reps（4 卡并发）跑通
  `seed 任务 -> 验收 -> 汇总`，4 个任务均 `OK`。
- 正式 5×200 已于 2026-12-25 16:19–20:33 完成：10/10 个 seed 任务验收 OK，共 2000 个设计；
  初筛结果 gate both 下 pass=1、review=2、exclude=1997，耗时约 4 小时 14 分钟。
- P12/ADI-98218_seed_10086 补扩产（seed 53–57）于 2026-12-26 12:13–14:53 完成：
  5/5 个 seed 任务验收 OK，共 1000 个设计；gate both 下 pass=1、review=6、exclude=993。
