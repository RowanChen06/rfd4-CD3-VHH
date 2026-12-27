#!/usr/bin/env bash
# =============================================================================
# CD3-VHH 扩大生成 + AF3 评估 runner（4_expend_generate_p6000）
#
# 输入：3_small_generate_eval_p6000/pass_candidates.json 中通过初筛的生成候选，
#       按 (group,framework) 去重后映射回 2_annotated-cif/inputs 下的框架 annotated 输入 CIF。
#       当前 3 条通过设计映射为 2 个任务（P12/ADI-98218_seed_10086、P123/h-NbBCII10）。
# 生成：每任务 num_replicates=200、batch_size=8、seed=42；默认 8 卡官方分片
#       （gen_njobs=8, job_id=0..7，每卡 25 个 replicate，seed=42..49）。
#       GPU 可自定义：--gpus 0,1,2,3（或 CD3_EXPAND_GPUS），分片数默认等于所选卡数；
#       可用 --njobs 进一步限制分片数（不能超过所选卡数）。
#       默认按 (group,framework) 去重；加 --per-candidate 时每个生成候选单独成一个任务，
#       输出到 <framework>/<seedX_repY>/，并按任务顺序分配不重叠的 seed 段
#       （第 i 个任务使用 seed = SEED + i*NUM_JOBS .. +NUM_JOBS-1）。
# 输出（生成阶段）：OUT_ROOT/<P12|P123>/<framework>/
#   指定 --batch-name batchNN_seedS 时改为：
#   OUT_ROOT/<P12|P123>/<framework>/<batchNN_seedS>/（项目→框架→批次_seed 层级）
#   inference_samples/<base>_rep{0..24}_job{0..7}/<example_id>_generated.cif  ( 共 200)
#   inference_metrics/per_example_metrics_job{0..7}.csv   (每个 25 行)
#   hotspot_sampling_job{0..7}.jsonl（P12 审计）  run_info.txt  run_status.tsv
#   generate_job{0..7}.log  hydra_job{0..7}/.hydra/{config,overrides,hydra}.yaml
#   --njobs 1 时直接产出单进程原生布局：rep0..rep199 / per_example_metrics.csv / generate.log
# 收尾：--njobs>1 成功后自动调用 verify_expand_outputs.py --canonicalize，把分片合并为
#       canonical 布局（全局 rep0..rep199、单 CSV/审计/log/hydra；分片原始件归档 _shards/），
#       全部任务完成后自动运行验收并写 verify_report.tsv，再汇总指标与初筛。
#
# 指标：design 级 + AF3 refolding（af3_ppi + af3_apo），与 3_small_generate_eval_p6000 同口径。
# 开启 refolding oracles（af3）、inline_metrics=all_inline_metrics；
# 移除 pre_oracle_filters 并置 delete_failing_pre_oracle=false，不删除失败产物。
# 收尾自动调用 summarize_expand.py 汇总指标并按 antibody/ppi 双判据给出扩增候选。
#
# 用法（建议 setsid/nohup 后台运行）：
#   bash run_expand_generate.sh --check         # 只解析候选/配置/P3 采样池，不占 GPU
#   bash run_expand_generate.sh                 # 8 卡分片正式生成 + AF3 + 验收（默认 --njobs 8）
#   bash run_expand_generate.sh --njobs 1       # 单卡原生编号（rep0..rep199）
#   bash run_expand_generate.sh --only P123/h-NbBCII10
#   bash run_expand_generate.sh --gpus 0,1,2,3  # 只用指定编号的 4 张卡（gen_njobs 自动为 4）
#   bash run_expand_generate.sh --gpus 0,1,2,3 --per-candidate  # 每个候选分别扩产
#   bash run_expand_generate.sh --batch-size 4  # OOM 时降 batch 续跑（skip_existing）
#   bash run_expand_generate.sh --verify-only   # 只运行验收器
#   bash run_expand_generate.sh --no-summarize  # 跳过收尾汇总/初筛
#
# 约束：物理 GPU 0-7（RTX PRO 6000 96GB × 8）；不修改 3_small_generate_eval_p6000 /
#       generate / RFD4 源码；多卡模式使用官方 gen_njobs/job_id 分片
#       （产物带 _jobN 后缀，每 job 内 rep0..rep24）。
# 路径：默认全部相对本目录推导；RFD4 模型在 /data1/lxg/RFD4-Proteina，
#       环境为 1_environment/env_p6000.sh（可被 RFD4_ENV_FILE 覆盖）。
# =============================================================================
set -eo pipefail

SCRIPT_PATH="$(readlink -f -- "${BASH_SOURCE[0]}")"
SCRIPT_DIR="$(dirname -- "$SCRIPT_PATH")"
CD3_ROOT="$(cd -- "$SCRIPT_DIR/.." && pwd)"

OUT_ROOT="${CD3_EXPAND_OUT_ROOT:-$SCRIPT_DIR}"
PASS_JSON="${CD3_EXPAND_CANDIDATES:-$CD3_ROOT/3_small_generate_eval_p6000/pass_candidates.json}"
INPUT_ROOT="${CD3_EXPAND_INPUT_ROOT:-$CD3_ROOT/2_annotated-cif/inputs}"
ENV_FILE="${RFD4_ENV_FILE:-$CD3_ROOT/1_environment/env_p6000.sh}"
GENERATE_DIR="${CD3_GENERATE_DIR:-$CD3_ROOT/generate}"

NUM_REPLICATES="${CD3_EXPAND_REPLICATES:-200}"
BATCH_SIZE="${CD3_EXPAND_BATCH_SIZE:-8}"
SEED="${CD3_EXPAND_SEED:-42}"
GPUS="${CD3_EXPAND_GPUS:-0,1,2,3,4,5,6,7}"
NUM_JOBS="${CD3_EXPAND_NJOBS:-}"             # 留空 => 默认等于所选 GPU 数
METRICS_MODE="${CD3_EXPAND_METRICS:-af3}"      # af3 | design | none（none => 显式 ~metrics）
REP_OFFSET="${CD3_EXPAND_REP_OFFSET:-0}"      # 本批全局 rep 起始（一般 0；分批扩展时递增）
CHAIN_OF_INTEREST="${CD3_EXPAND_CHAIN:-H_1}"  # design_index 中的链标识
PER_CANDIDATE=0                              # 1 => 每个生成候选独立任务/独立 seed 段
SEEDS_PER_CANDIDATE="${CD3_EXPAND_SEEDS_PER_CANDIDATE:-0}"  # >0 => 每个候选按 seed 拆任务（单卡/任务）
CONFIG_OUT=""
PLAN_OUT=""  # --check 时把待提交的精确命令写到该 TSV
BATCH_NAME=""        # 新布局：OUT_ROOT/<group>/<framework>/<batchNN_seedS>
LOG_ROOT="${CD3_EXPAND_LOG_ROOT:-}"  # 运行日志根；默认 OUT_ROOT
VERIFY_REPORT=""     # verify_report.tsv 路径；默认由 verify_expand_outputs.py 决定
SUMMARIZE_ENABLED=1  # 全部任务成功后自动汇总指标/初筛

MODE=generate
ONLY_TASK=""

AF3_METRICS_TAGS='[design,hotspot_conditioning,3d_coordinate_conditioning,internal_coordinate_conditioning,interchain_interactions,cms,antibody,ppi_refolding,apo_refolding]'
DESIGN_METRICS_TAGS='[design,hotspot_conditioning,3d_coordinate_conditioning,interchain_interactions,internal_coordinate_conditioning]'
METRICS_TAGS="$AF3_METRICS_TAGS"

die() { printf 'ERROR: %s\n' "$*" >&2; exit 1; }
usage() { sed -n '2,/^# =\{20,\}$/p' "$SCRIPT_PATH" | sed 's/^# \{0,1\}//'; exit "${1:-0}"; }

task_display_of() {
  local group="$1" framework="$2" out="$3"
  local label="$group/$framework"
  if (( SEEDS_PER_CANDIDATE > 0 )); then
    label="$label/$(basename -- "$(dirname -- "$out")")/$(basename -- "$out")"
  elif [[ "$PER_CANDIDATE" == 1 ]]; then
    label="$label/$(basename -- "$out")"
  fi
  printf '%s' "$label"
}

candidate_slug_of() {
  local out="$1"
  if (( SEEDS_PER_CANDIDATE > 0 )); then
    printf '%s' "$(basename -- "$(dirname -- "$out")")__$(basename -- "$out")"
  elif [[ "$PER_CANDIDATE" == 1 ]]; then
    printf '%s' "$(basename -- "$out")"
  fi
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --check) MODE=check; shift ;;
    --verify-only) MODE=verify; shift ;;
    --only) [[ $# -ge 2 ]] || die '--only 需要 <P12|P123>/<framework>'; ONLY_TASK="$2"; shift 2 ;;
    --batch-size) [[ $# -ge 2 ]] || die '--batch-size 需要正整数'; BATCH_SIZE="$2"; shift 2 ;;
    --num-replicates) [[ $# -ge 2 ]] || die '--num-replicates 需要正整数'; NUM_REPLICATES="$2"; shift 2 ;;
    --gpus) [[ $# -ge 2 ]] || die '--gpus 需要逗号分隔的 GPU 列表'; GPUS="$2"; shift 2 ;;
    --njobs) [[ $# -ge 2 ]] || die '--njobs 需要正整数'; NUM_JOBS="$2"; shift 2 ;;
    --seed) [[ $# -ge 2 ]] || die '--seed 需要非负整数'; SEED="$2"; shift 2 ;;
    --metrics-mode) [[ $# -ge 2 ]] || die '--metrics-mode 需要 af3|design|none'; METRICS_MODE="$2"; shift 2 ;;
    --rep-offset) [[ $# -ge 2 ]] || die '--rep-offset 需要非负整数'; REP_OFFSET="$2"; shift 2 ;;
    --chain-of-interest) [[ $# -ge 2 ]] || die '--chain-of-interest 需要链标识'; CHAIN_OF_INTEREST="$2"; shift 2 ;;
    --config-out) [[ $# -ge 2 ]] || die '--config-out 需要目录'; CONFIG_OUT="$2"; shift 2 ;;
    --plan-out) [[ $# -ge 2 ]] || die '--plan-out 需要文件路径'; PLAN_OUT="$2"; shift 2 ;;
    --batch-name) [[ $# -ge 2 ]] || die '--batch-name 需要 batchNN_seedS'; BATCH_NAME="$2"; shift 2 ;;
    --log-root) [[ $# -ge 2 ]] || die '--log-root 需要目录'; LOG_ROOT="$2"; shift 2 ;;
    --verify-report) [[ $# -ge 2 ]] || die '--verify-report 需要文件路径'; VERIFY_REPORT="$2"; shift 2 ;;
    --no-summarize) SUMMARIZE_ENABLED=0; shift ;;
    --per-candidate) PER_CANDIDATE=1; shift ;;
    --seeds-per-candidate) [[ $# -ge 2 ]] || die '--seeds-per-candidate 需要正整数'; SEEDS_PER_CANDIDATE="$2"; shift 2 ;;
    -h|--help) usage 0 ;;
    *) die "未知参数: $1" ;;
  esac
done

[[ "$NUM_REPLICATES" =~ ^[1-9][0-9]*$ ]] || die '--num-replicates 必须是正整数'
[[ "$BATCH_SIZE" =~ ^[1-9][0-9]*$ ]] || die '--batch-size 必须是正整数'
[[ "$SEED" =~ ^(0|[1-9][0-9]*)$ ]] || die '--seed 必须是非负整数'
[[ "$SEEDS_PER_CANDIDATE" =~ ^(0|[1-9][0-9]*)$ ]] || die '--seeds-per-candidate 必须是非负整数'
if (( SEEDS_PER_CANDIDATE > 0 )); then
  PER_CANDIDATE=1
fi
IFS=',' read -r -a RAW_GPU_LIST <<< "$GPUS"
GPU_LIST=()
declare -A GPU_SEEN=()
for gpu in "${RAW_GPU_LIST[@]}"; do
  gpu="${gpu// /}"
  [[ -n "$gpu" ]] || continue
  [[ "$gpu" =~ ^[0-7]$ ]] || die "GPU $gpu 不在白名单 0-7"
  [[ -z "${GPU_SEEN[$gpu]:-}" ]] || die "GPU $gpu 在 --gpus 中重复"
  GPU_SEEN[$gpu]=1
  GPU_LIST+=("$gpu")
done
(( ${#GPU_LIST[@]} > 0 )) || die '--gpus 不能为空'
GPU_CSV="$(IFS=,; echo "${GPU_LIST[*]}")"
if [[ -z "$NUM_JOBS" ]]; then
  if (( SEEDS_PER_CANDIDATE > 0 )); then
    NUM_JOBS=1
  else
    NUM_JOBS=${#GPU_LIST[@]}
  fi
fi
if (( SEEDS_PER_CANDIDATE > 0 )); then
  [[ "$NUM_JOBS" == 1 ]] || die '--seeds-per-candidate 模式下每个 seed 任务固定单卡，请不要设置 --njobs'
fi
[[ "$NUM_JOBS" =~ ^[1-9][0-9]*$ ]] || die '--njobs 必须是正整数'
(( NUM_JOBS <= NUM_REPLICATES )) || die '--njobs 不能大于 --num-replicates'
(( NUM_JOBS <= ${#GPU_LIST[@]} )) || die "--njobs=$NUM_JOBS 超过 --gpus 提供的 ${#GPU_LIST[@]} 张卡"
[[ "$METRICS_MODE" == af3 || "$METRICS_MODE" == design || "$METRICS_MODE" == none ]] || die '--metrics-mode 仅支持 af3|design|none'
[[ "$REP_OFFSET" =~ ^(0|[1-9][0-9]*)$ ]] || die '--rep-offset 必须是非负整数'
if [[ -n "$BATCH_NAME" ]]; then
  [[ "$PER_CANDIDATE" != 1 ]] || die '--per-candidate 与 --batch-name 不能同时使用'
  [[ "$BATCH_NAME" =~ ^batch([0-9]{2})_seed([0-9]+)$ ]] || die '--batch-name 必须形如 batch01_seed42'
  [[ "${BASH_REMATCH[2]}" == "$SEED" ]] || die "--batch-name 的 seed=${BASH_REMATCH[2]} 与 --seed=$SEED 不一致"
fi
if [[ "$METRICS_MODE" == design ]]; then
  METRICS_TAGS="$DESIGN_METRICS_TAGS"
fi
LOG_ROOT="${LOG_ROOT:-$OUT_ROOT}"

LAYOUT_ARGS=()
[[ -n "$BATCH_NAME" ]] && LAYOUT_ARGS+=(--batch-name "$BATCH_NAME")
[[ "$PER_CANDIDATE" == 1 ]] && LAYOUT_ARGS+=(--per-candidate)
if (( SEEDS_PER_CANDIDATE > 0 )); then
  LAYOUT_ARGS+=(--seeds-per-candidate "$SEEDS_PER_CANDIDATE" --seed-start "$SEED")
fi
REPORT_ARGS=()
[[ -n "$VERIFY_REPORT" ]] && REPORT_ARGS+=(--report "$VERIFY_REPORT")

if [[ "$MODE" == verify ]]; then
  exec python3 "$SCRIPT_DIR/verify_expand_outputs.py" \
    --root "$OUT_ROOT" --candidates "$PASS_JSON" --num-replicates "$NUM_REPLICATES" \
    --input-root "$INPUT_ROOT" \
    --rep-offset "$REP_OFFSET" --metrics-mode "$METRICS_MODE" --chain-of-interest "$CHAIN_OF_INTEREST" \
    "${LAYOUT_ARGS[@]}" "${REPORT_ARGS[@]}"
fi

# --- 1. 环境（source 之后再设 PYTHONPATH/GPU，避免环境脚本重置） --------------
[[ -r "$ENV_FILE" ]] || die "环境脚本不存在: $ENV_FILE"
# shellcheck disable=SC1090
source "$ENV_FILE"
set -euo pipefail
export PYTHONPATH="$GENERATE_DIR${PYTHONPATH:+:$PYTHONPATH}"
export CLUSTER=local
export PYTHONUNBUFFERED=1
export CUDA_DEVICE_ORDER=PCI_BUS_ID

for program in rfd4-generate python nvidia-smi setsid flock sha256sum; do
  command -v "$program" >/dev/null || die "缺少命令: $program"
done
[[ -f "$GENERATE_DIR/cd3_hotspot_sampling.py" ]] || die "缺少采样器: $GENERATE_DIR/cd3_hotspot_sampling.py"
# 本机可读模型 bundle（RFD4-Proteina/checkpoint）：不依赖 /home/ubuntu 的 HF 缓存权限。
CKPT_BUNDLE="${CD3_HF_CKPT_PATH:-${RFD4_PROJECT_ROOT:-/data1/lxg/RFD4-Proteina}/checkpoint}"
[[ -f "$CKPT_BUNDLE/config.json" && -f "$CKPT_BUNDLE/model.safetensors" ]] \
  || die "模型 bundle 不完整或不可读: $CKPT_BUNDLE（可用 CD3_HF_CKPT_PATH 覆盖）"

# --- 2. 候选解析（强校验 + 去重 + 输出目录冲突检查） --------------------------
TASK_TSV="$(python - "$PASS_JSON" "$INPUT_ROOT" "$OUT_ROOT" "$ONLY_TASK" "$BATCH_NAME" \
  "$PER_CANDIDATE" "$SEED" "$NUM_JOBS" "$SEEDS_PER_CANDIDATE" <<'PY'
import json
import os
import re
import sys

pass_json, input_root, out_root, only, batch_name, per_candidate, base_seed, njobs, seeds_per_candidate = sys.argv[1:10]
per_candidate = per_candidate == "1"
base_seed, njobs, seeds_per_candidate = int(base_seed), int(njobs), int(seeds_per_candidate)
input_root = os.path.abspath(input_root)
out_root = os.path.abspath(out_root)
try:
    data = json.load(open(pass_json, encoding="utf-8"))
except Exception as exc:  # noqa: BLE001
    sys.exit(f"ERROR: 无法读取候选清单 {pass_json}: {exc}")
inputs = data.get("inputs")
if not isinstance(inputs, list) or not inputs:
    sys.exit("ERROR: 候选清单 'inputs' 必须是非空列表")
# 支持两种输入写法：
#   1) <INPUT_ROOT>/<group>/<framework>/CD3__<framework>__<group>.cif（annotated 输入）
#   2) 3_small_generate_eval_p6000 输出中的 .../<group>/<framework>/seed_*/inference_samples/
#      <example>/<example>_generated.cif（通过初筛的生成候选）——按 (group,framework) 去重后
#      映射回 1) 的 annotated 输入。
annotated = re.compile(re.escape(input_root) + r"/(P12|P123)/([^/]+)/CD3__\2__\1\.cif")
generated = re.compile(
    r"/(P12|P123)/([^/]+)/(?:seed_(?P<seed>[^/]+)/)?inference_samples/[^/]+/[^/]+_generated\.cif$"
)


def candidate_slug(path: str) -> str:
    """生成候选的唯一短标签：seed_<S>_rep<k>。"""
    match = generated.search(path)
    seed = match.group("seed") if match and match.group("seed") else ""
    stem = os.path.basename(path)
    if stem.endswith("_generated.cif"):
        stem = stem[: -len("_generated.cif")]
    rep = re.search(r"_rep(\d+)$", stem)
    rep_label = f"rep{rep.group(1)}" if rep else stem
    return f"seed_{seed}_{rep_label}" if seed else rep_label


tasks: dict[tuple, dict] = {}
order: list[tuple] = []
for raw in inputs:
    candidate = os.path.abspath(os.path.expanduser(str(raw)))
    match = annotated.fullmatch(candidate)
    if match:
        group, framework = match.group(1), match.group(2)
        annotated_input = candidate
        generated_candidate = False
    else:
        match = generated.search(candidate)
        if not match:
            sys.exit(
                "ERROR: 候选路径既不是 annotated 输入 "
                "<INPUT_ROOT>/<P12|P123>/<framework>/CD3__<framework>__<group>.cif，"
                "也不是 3_small 生成输出的 ..._generated.cif: "
                f"{candidate}"
            )
        group, framework = match.group(1), match.group(2)
        if not os.path.isfile(candidate) or os.path.getsize(candidate) == 0:
            sys.exit(f"ERROR: 通过初筛的生成候选缺失或为空: {candidate}")
        annotated_input = os.path.join(
            input_root, group, framework, f"CD3__{framework}__{group}.cif"
        )
        generated_candidate = True
    if not os.path.isfile(annotated_input) or os.path.getsize(annotated_input) == 0:
        sys.exit(f"ERROR: 框架 annotated 输入缺失或为空: {annotated_input}")
    key = (group, framework, candidate) if (per_candidate and generated_candidate) else (group, framework)
    if key not in tasks:
        task_out = os.path.join(out_root, group, framework)
        if per_candidate and generated_candidate:
            task_out = os.path.join(task_out, candidate_slug(candidate))
        if batch_name:
            task_out = os.path.join(task_out, batch_name)
        tasks[key] = {
            "input": annotated_input,
            "group": group,
            "framework": framework,
            "out": task_out,
            "sources": [],
        }
        order.append(key)
    tasks[key]["sources"].append(candidate)

if seeds_per_candidate > 0:
    rows = []
    for cidx, key in enumerate(order):
        for step in range(seeds_per_candidate):
            seed = base_seed + cidx * seeds_per_candidate + step
            rows.append(
                (
                    tasks[key]["input"],
                    tasks[key]["group"],
                    tasks[key]["framework"],
                    os.path.join(tasks[key]["out"], f"seed_{seed}"),
                    str(seed),
                    ";".join(tasks[key]["sources"]),
                )
            )
else:
    for index, key in enumerate(order):
        tasks[key]["seed"] = base_seed + (index * njobs if per_candidate else 0)
    rows = [
        (
            tasks[key]["input"],
            tasks[key]["group"],
            tasks[key]["framework"],
            tasks[key]["out"],
            str(tasks[key]["seed"]),
            ";".join(tasks[key]["sources"]),
        )
        for key in order
    ]
if only:
    rows = [r for r in rows if f"{r[1]}/{r[2]}" == only]
    if not rows:
        sys.exit(f"ERROR: --only {only} 未匹配任何候选")
out_dirs = [r[3] for r in rows]
if len(set(out_dirs)) != len(out_dirs):
    sys.exit("ERROR: 多个候选映射到同一输出目录，请检查清单")
for row in rows:
    print("\t".join(row))
PY
)" || die '候选解析失败'
[[ -n "$TASK_TSV" ]] || die '没有可执行任务'

TASKS=()
declare -A SOURCES=()
declare -A TASK_SEEDS=()
while IFS=$'\t' read -r input group framework out task_seed sources; do
  [[ -n "$input" ]] || continue
  TASKS+=("$input|$group|$framework|$out")
  TASK_SEEDS["$out"]="$task_seed"
  SOURCES["$out"]="$sources"
done <<< "$TASK_TSV"
TASK_SEED="$SEED"
WORKERS="$NUM_JOBS"
(( SEEDS_PER_CANDIDATE > 0 )) && WORKERS=${#GPU_LIST[@]}

# --- 3. 日志目录、锁与 preflight 记录 ----------------------------------------
mkdir -p -- "$LOG_ROOT/_logs"
RUN_TS="$(date +%Y%m%d_%H%M%S)"
LOG_DIR="$LOG_ROOT/_logs/${RUN_TS}_$$"
mkdir -p -- "$LOG_DIR"

exec 9> "$OUT_ROOT/.expand.lock"
flock -n 9 || die '另一个 run_expand_generate.sh 正在使用该输出根'

{
  printf 'run_ts=%s\nmode=%s\n' "$RUN_TS" "$MODE"
  printf 'pass_json=%s\npass_json_sha256=%s\n' "$PASS_JSON" "$(sha256sum "$PASS_JSON" | cut -d' ' -f1)"
  printf 'runner=%s\nrunner_sha256=%s\n' "$SCRIPT_PATH" "$(sha256sum "$SCRIPT_PATH" | cut -d' ' -f1)"
  printf 'sampler=%s\nsampler_sha256=%s\n' \
    "$GENERATE_DIR/cd3_hotspot_sampling.py" \
    "$(sha256sum "$GENERATE_DIR/cd3_hotspot_sampling.py" | cut -d' ' -f1)"
  printf 'env_file=%s\n' "$ENV_FILE"
  printf 'ckpt_bundle=%s\n' "$CKPT_BUNDLE"
  printf 'num_replicates=%s\nbatch_size=%s\nbase_seed=%s\nper_candidate=%s\nseeds_per_candidate=%s\ngpus=%s\nnjobs=%s\nworkers=%s\n' \
    "$NUM_REPLICATES" "$BATCH_SIZE" "$SEED" "$PER_CANDIDATE" "$SEEDS_PER_CANDIDATE" "$GPU_CSV" "$NUM_JOBS" "$WORKERS"
  if [[ "$METRICS_MODE" == none ]]; then
    printf 'metrics_tags=\n'
  else
    printf 'metrics_tags=%s\n' "$METRICS_TAGS"
  fi
  printf 'metrics_mode=%s\n' "$METRICS_MODE"
  printf 'rep_offset=%s\nchain_of_interest=%s\n' "$REP_OFFSET" "$CHAIN_OF_INTEREST"
  printf 'python=%s\nrfd4_generate=%s\n' "$(command -v python)" "$(command -v rfd4-generate)"
  printf 'out_root=%s\nbatch_name=%s\nlog_root=%s\n' "$OUT_ROOT" "$BATCH_NAME" "$LOG_ROOT"
} > "$LOG_DIR/settings.txt"
sha256sum "$SCRIPT_PATH" "$GENERATE_DIR/cd3_hotspot_sampling.py" > "$LOG_DIR/script_sha256.txt"
{
  printf 'group\tframework\tannotated_input\tout_dir\tseed\tcandidate_path\n'
  for task in "${TASKS[@]}"; do
    IFS='|' read -r input group framework out <<< "$task"
    IFS=';' read -r -a candidate_paths <<< "${SOURCES["$out"]:-}"
    for candidate in "${candidate_paths[@]}"; do
      [[ -n "$candidate" ]] || continue
      printf '%s\t%s\t%s\t%s\t%s\t%s\n' \
        "$group" "$framework" "$input" "$out" "${TASK_SEEDS["$out"]}" "$candidate"
    done
  done
} > "$LOG_DIR/candidate_map.tsv"
nvidia-smi --query-gpu=index,name,memory.used,memory.total,utilization.gpu \
  --format=csv,noheader > "$LOG_DIR/gpu_baseline.csv" 2>&1 || true
df -h "$OUT_ROOT" > "$LOG_DIR/disk.txt" 2>&1 || true

for task in "${TASKS[@]}"; do
  IFS='|' read -r input group framework out <<< "$task"
  parent="$(dirname -- "$out")"
  for (( j=0; j<NUM_JOBS; j++ )); do
    shopt -s nullglob
    local_results=( "$parent"/results_*_"${j}".csv )
    shopt -u nullglob
    if (( ${#local_results[@]} > 0 )); then
      die "检测到 ${local_results[*]}；rfd4-generate 会静默退出，请先归档后重跑。"
    fi
  done
done

for gpu in "${GPU_LIST[@]}"; do
  used="$(nvidia-smi -i "$gpu" --query-gpu=memory.used --format=csv,noheader,nounits 2>/dev/null | tr -d ' ' || true)"
  if [[ -n "$used" ]] && (( used > 1000 )); then
    printf 'WARN: GPU %s 已占用 %s MiB（继续执行，请确认不是他人任务）\n' "$gpu" "$used" >&2
  fi
done

# --- 4. 命令构造（af3 分支与 3_small_generate_eval_p6000 同口径） -----------
make_command() {
  local group="$1" input="$2" out="$3" job_id="${4:-}"
  local hydra_dir="$out/hydra"
  local hotspot_transform
  case "$group" in
    P12)
      hotspot_transform='++generation.dataset.sampling_transforms=[{_target_:cd3_hotspot_sampling.ResampleP3Hotspot,min_atom_sasa:1.0,min_distance:5.0}]'
      ;;
    P123)
      hotspot_transform='++generation.dataset.sampling_transforms=null'
      ;;
    *) die "无法识别分区: $group" ;;
  esac
  CMD=(
    rfd4-generate
    "inputs=$input" "num_replicates=$NUM_REPLICATES" "out_dir=$out"
    "batch_size=$BATCH_SIZE" "seed=$TASK_SEED"
    "hf_ckpt_path=$CKPT_BUNDLE"
    recycle_strategy=high/front_loaded
    "$hotspot_transform"
    prevalidate_inputs=true
    compile_lengths=null
    num_workers=0
    hardware.ngpus_per_node_=1
    hardware.nnodes_=1
    skip_existing=true
    compress_outputs=false
  )
  if [[ "$METRICS_MODE" == af3 ]]; then
    CMD+=(
      metrics=all_metrics
      metrics/refolding_oracles=af3
      metrics/inline_metrics=all_inline_metrics
      "metrics_tags=$METRICS_TAGS"
      '~metrics/pre_oracle_filters'
    )
  elif [[ "$METRICS_MODE" == design ]]; then
    CMD+=(
      metrics=all_metrics
      metrics/inline_metrics=design_metrics
      "metrics_tags=$METRICS_TAGS"
      '~metrics/refolding_oracles'
      '~metrics/refolding_metrics'
      '~metrics/pass_criteria'
      '~metrics/pre_oracle_filters'
    )
  else
    CMD+=( '~metrics' )
  fi
  CMD+=( delete_failing_pre_oracle=false )
  if [[ -n "$job_id" ]]; then
    CMD+=("gen_njobs=$NUM_JOBS" "job_id=$job_id")
    hydra_dir="$out/hydra_job${job_id}"
  fi
  CMD+=("hydra.run.dir=$hydra_dir")
}

# --- 5. --check：配置解析 + P3 采样池预检（不占 GPU） -------------------------
if [[ "$MODE" == check ]]; then
  mkdir -p -- "$LOG_DIR/config"
  if [[ -n "$PLAN_OUT" ]]; then
    mkdir -p -- "$(dirname -- "$PLAN_OUT")"
    printf 'group\tframework\tjob\tout_dir\tcommand\n' > "$PLAN_OUT"
  fi
  failed=0
  for task in "${TASKS[@]}"; do
    IFS='|' read -r input group framework out <<< "$task"
    TASK_SEED="${TASK_SEEDS[$out]:-$SEED}"
    task_label="$(task_display_of "$group" "$framework" "$out")"
    task_label="${task_label//\//_}"
    task_failed=0
    for (( j=0; j<NUM_JOBS; j++ )); do
      if (( NUM_JOBS == 1 )); then
        make_command "$group" "$input" "$out"
        cfg_yaml="$LOG_DIR/config/${task_label}.yaml"
        cfg_log="$LOG_DIR/config/${task_label}.log"
      else
        make_command "$group" "$input" "$out" "$j"
        cfg_yaml="$LOG_DIR/config/${task_label}_job${j}.yaml"
        cfg_log="$LOG_DIR/config/${task_label}_job${j}.log"
      fi
      if ! CUDA_VISIBLE_DEVICES='' "${CMD[@]}" --cfg job --resolve \
          > "$cfg_yaml" 2> "$cfg_log"; then
        printf 'CONFIG FAILED %s job%s -> %s\n' "$task_label" "$j" "$cfg_log" >&2
        task_failed=1
        continue
      fi
      if ! python - "$cfg_yaml" "$group" "$framework" "$NUM_REPLICATES" "$BATCH_SIZE" "$NUM_JOBS" "$j" "$METRICS_MODE" "$task_label" <<'PY'
import sys

from omegaconf import OmegaConf

cfg_path, group, framework, num_rep, batch, njobs, job_id, metrics_mode, task_label = sys.argv[1:10]
cfg = OmegaConf.load(cfg_path)
njobs, job_id = int(njobs), int(job_id)
label = task_label + (f" job{job_id}" if njobs > 1 else "")


def fail(msg):
    print(f"ERROR: {msg}", file=sys.stderr)
    sys.exit(1)


if int(cfg.num_replicates) != int(num_rep):
    fail(f"{label}: num_replicates={cfg.num_replicates}，期望 {num_rep}")
if int(cfg.batch_size) != int(batch):
    fail(f"{label}: batch_size={cfg.batch_size}，期望 {batch}")
if int(cfg.get("gen_njobs", 1)) != njobs:
    fail(f"{label}: gen_njobs={cfg.get('gen_njobs')}，期望 {njobs}")
if njobs > 1 and int(cfg.get("job_id", -1)) != job_id:
    fail(f"{label}: job_id={cfg.get('job_id')}，期望 {job_id}")
if cfg.get("delete_failing_pre_oracle") is not False:
    fail(f"{label}: delete_failing_pre_oracle 必须为 false")
if metrics_mode == "none":
    if cfg.get("metrics") is not None:
        fail(f"{label}: metrics 模式为 none，但 resolved cfg.metrics 非空")
    if cfg.get("metrics_tags"):
        fail(f"{label}: metrics 模式为 none，但 metrics_tags 非空")
elif metrics_mode == "design":
    tags = set(cfg.get("metrics_tags") or [])
    expected_tags = {
        "design",
        "hotspot_conditioning",
        "3d_coordinate_conditioning",
        "interchain_interactions",
        "internal_coordinate_conditioning",
    }
    missing = expected_tags - tags
    if missing:
        fail(f"{label}: metrics_tags 缺少 {sorted(missing)}")
    metrics = cfg.get("metrics") or {}
    for key in ("refolding_oracles", "refolding_metrics", "pass_criteria", "pre_oracle_filters"):
        if key in metrics:
            fail(f"{label}: metrics/ 中仍存在 {key}")
    inline = metrics.get("inline_metrics") or {}
    if "hotspot_obedience" not in inline:
        fail(f"{label}: inline_metrics 缺少 hotspot_obedience（design_metrics 未生效）")
else:
    tags = set(cfg.get("metrics_tags") or [])
    expected_tags = {
        "design",
        "hotspot_conditioning",
        "3d_coordinate_conditioning",
        "internal_coordinate_conditioning",
        "interchain_interactions",
        "cms",
        "antibody",
        "ppi_refolding",
        "apo_refolding",
    }
    missing = expected_tags - tags
    if missing:
        fail(f"{label}: metrics_tags 缺少 {sorted(missing)}")
    metrics = cfg.get("metrics") or {}
    if "pre_oracle_filters" in metrics:
        fail(f"{label}: metrics/pre_oracle_filters 仍存在（应已移除）")
    for key in ("refolding_oracles", "refolding_metrics", "pass_criteria"):
        if not metrics.get(key):
            fail(f"{label}: metrics/{key} 缺失（AF3 评估未启用）")
    if "AF3Oracle" not in str(metrics.get("refolding_oracles")):
        fail(f"{label}: metrics/refolding_oracles 未指向 AF3Oracle")
    inline = metrics.get("inline_metrics") or {}
    if "hotspot_obedience" not in inline:
        fail(f"{label}: inline_metrics 缺少 hotspot_obedience")
transforms = cfg.generation.dataset.get("sampling_transforms")
if group == "P12":
    ok = bool(transforms) and any(
        "ResampleP3Hotspot" in str(item.get("_target_", "")) for item in transforms
    )
    if not ok:
        fail(f"{label}: P12 缺少 ResampleP3Hotspot sampling transform")
elif transforms is not None:
    fail(f"{label}: P123 的 sampling_transforms 应为 null")
print(f"CONFIG OK {label}")
PY
      then
        printf 'CONFIG CHECK FAILED %s job%s\n' "$task_label" "$j" >&2
        task_failed=1
        continue
      fi
      if [[ -n "$CONFIG_OUT" ]]; then
        mkdir -p -- "$CONFIG_OUT"
        cp -p -- "$cfg_yaml" "$CONFIG_OUT/${task_label}_job${j}.yaml"
      fi
      if [[ -n "$PLAN_OUT" ]]; then
        printf '%s\t%s\t%s\t%s\t' "$group" "$framework" "$j" "$out" >> "$PLAN_OUT"
        printf '%q ' "${CMD[@]}" >> "$PLAN_OUT"
        printf '\n' >> "$PLAN_OUT"
      fi
      printf 'RESOLVED %s job%s -> %s\n' "$task_label" "$j" "$cfg_yaml"
    done
    if (( task_failed != 0 )); then
      failed=$((failed + 1))
      continue
    fi
    if [[ "$group" == P12 ]]; then
      hotspot_json="$LOG_DIR/hotspot_preflight_${task_label}.json"
      if ! python - "$input" > "$hotspot_json" <<'PY'
import json
import sys
from pathlib import Path

import cd3_hotspot_sampling as mod
from atomworks.io import parse
from rfproteina.utils.parse_presets import ANNOTATED_CIF

sampler = mod.ResampleP3Hotspot()
array = parse(str(Path(sys.argv[1])), config=ANNOTATED_CIF)["assemblies"]["1"][0]
fixed, candidates, areas, distances = sampler.inspect(array)
record = {
    "input": sys.argv[1],
    "fixed_hotspots": [sampler.describe_atom(array, int(i)) for i in fixed.nonzero()[0]],
    "eligible_p3_atoms": int(len(candidates)),
    "eligible_p3_residues_auth": sorted({int(array.auth_seq_id[i]) for i in candidates}),
    "min_atom_sasa_A2": float(areas[candidates].min()),
    "min_distance_to_P1_P2_A": float(distances[candidates].min()),
}
print(json.dumps(record, ensure_ascii=False, indent=2))
PY
      then
        printf 'HOTSPOT CHECK FAILED %s\n' "$task_label" >&2
        failed=$((failed + 1))
        continue
      fi
      printf 'HOTSPOT OK %s -> %s\n' "$task_label" "$hotspot_json"
    fi
  done
  if (( failed != 0 )); then
    die "$failed 个任务的配置/热点预检失败"
  fi
  printf '全部 %s 个任务通过配置与热点预检（未启动模型/GPU）。\n' "${#TASKS[@]}"
  exit 0
fi

# --- 6. 正式生成 --------------------------------------------------------------
run_task() {
  local input="$1" group="$2" framework="$3" out="$4"
  shift 4
  local -a gpus=( "$@" )
  local njobs=${#gpus[@]}
  local started ended code=0 count=0 attempt=1
  local input_sha old_sha old_rep old_seed old_jobs task_seed="${TASK_SEEDS[$out]:-$SEED}"
  local task_display candidate_slug
  task_display="$(task_display_of "$group" "$framework" "$out")"
  candidate_slug="$(candidate_slug_of "$out")"
  local -a children=() codes=()
  local j gpu_csv expected_csv metrics_desc audit_desc
  TASK_SEED="$task_seed"
  input_sha="$(sha256sum "$input" | cut -d' ' -f1)"

  mkdir -p -- "$out"

  if [[ -f "$out/run_info.txt" ]]; then
    old_sha="$(awk -F= '$1=="input_sha256"{print $2}' "$out/run_info.txt" | tail -n1)"
    old_rep="$(awk -F= '$1=="num_replicates"{print $2}' "$out/run_info.txt" | tail -n1)"
    old_seed="$(awk -F= '$1=="seed"{print $2}' "$out/run_info.txt" | tail -n1)"
    old_jobs="$(awk -F= '$1=="njobs"{print $2}' "$out/run_info.txt" | tail -n1)"
    old_layout="$(awk -F= '$1=="layout"{print $2}' "$out/run_info.txt" | tail -n1)"
    old_metrics="$(awk -F= '$1=="metrics_mode"{print $2}' "$out/run_info.txt" | tail -n1)"
    old_offset="$(awk -F= '$1=="rep_offset"{print $2}' "$out/run_info.txt" | tail -n1)"
    if [[ "$old_layout" == canonical ]]; then
      shopt -s nullglob
      local -a done_cifs=( "$out"/inference_samples/"CD3__${framework}__${group}"_rep*/*_generated.cif )
      shopt -u nullglob
      (( ${#done_cifs[@]} == REP_OFFSET + NUM_REPLICATES )) \
        || die "任务 $out 已是 canonical 布局但 CIF 仅 ${#done_cifs[@]}/$((REP_OFFSET + NUM_REPLICATES))；请人工检查 _shards/ 后重跑"
      printf '[%s] SKIP %s: 已是 Spec 规范布局（%s CIF），不重复生成\n' \
        "$(date -Is)" "$task_display" "${#done_cifs[@]}"
      return 0
    fi
    [[ -z "$old_sha" || "$old_sha" == "$input_sha" ]] || die "续跑参数不一致（input_sha256）: $out；请先归档该任务目录"
    [[ -z "$old_rep" || "$old_rep" == "$NUM_REPLICATES" ]] || die "续跑参数不一致（num_replicates）: $out；请先归档该任务目录"
    [[ -z "$old_seed" || "$old_seed" == "$task_seed" ]] || die "续跑参数不一致（seed）: $out；请先归档该任务目录"
    [[ -z "$old_jobs" || "$old_jobs" == "$njobs" ]] || die "续跑参数不一致（njobs）: $out；请先归档该任务目录"
    [[ -z "$old_metrics" || "$old_metrics" == "$METRICS_MODE" ]] || die "续跑参数不一致（metrics_mode）: $out；请先归档该任务目录"
    [[ -z "$old_offset" || "$old_offset" == "$REP_OFFSET" ]] || die "续跑参数不一致（rep_offset）: $out；请先归档该任务目录"
  fi
  if [[ -f "$out/run_status.tsv" ]]; then
    attempt=$(( $(grep -c $'^started\t' "$out/run_status.tsv" || true) + 1 ))
  fi

  gpu_csv="$(IFS=,; echo "${gpus[*]}")"
  {
    printf 'group=%s\nframework=%s\n' "$group" "$framework"
    printf 'candidate_slug=%s\n' "$candidate_slug"
    printf 'input=%s\ninput_sha256=%s\n' "$input" "$input_sha"
    printf 'source_candidates=%s\n' "${SOURCES["$out"]:-}"
    printf 'ckpt_bundle=%s\n' "$CKPT_BUNDLE"
    printf 'num_replicates=%s\nbatch_size=%s\nseed=%s\nnjobs=%s\n' \
      "$NUM_REPLICATES" "$BATCH_SIZE" "$task_seed" "$njobs"
    printf 'physical_gpus=%s\n' "$gpu_csv"
    printf 'job_seeds='; for (( j=0; j<njobs; j++ )); do printf '%s ' "$((task_seed + j))"; done; printf '\n'
    printf 'rep_offset=%s\nchain_of_interest=%s\nwave=%s\n' \
      "$REP_OFFSET" "$CHAIN_OF_INTEREST" "${CD3_EXPAND_WAVE:-}"
    if [[ "$METRICS_MODE" == none ]]; then
      printf 'metrics_mode=%s\nmetrics_tags=\n' "$METRICS_MODE"
    else
      printf 'metrics_mode=%s\nmetrics_tags=%s\n' "$METRICS_MODE" "$METRICS_TAGS"
    fi
    printf 'sampler_sha256=%s\n' "$(sha256sum "$GENERATE_DIR/cd3_hotspot_sampling.py" | cut -d' ' -f1)"
    for (( j=0; j<njobs; j++ )); do
      if (( njobs == 1 )); then
        make_command "$group" "$input" "$out"
      else
        make_command "$group" "$input" "$out" "$j"
      fi
      printf 'command_job%s=' "$j"; printf '%q ' "${CMD[@]}"; printf '\n'
    done
  } > "$out/run_info.txt"

  started="$(date +%s)"
  {
    printf 'started\t%s\n' "$(date -Is)"
    printf 'attempt\t%s\n' "$attempt"
    printf 'physical_gpus\t%s\n' "$gpu_csv"
    printf 'njobs\t%s\n' "$njobs"
    printf 'batch_size\t%s\n' "$BATCH_SIZE"
  } >> "$out/run_status.tsv"
  printf '[%s] START GPUs %s: %s (replicates=%s, batch=%s, jobs=%s, attempt=%s, seed=%s)\n' \
    "$(date -Is)" "$gpu_csv" "$task_display" "$NUM_REPLICATES" "$BATCH_SIZE" "$njobs" "$attempt" "$task_seed"

  for (( j=0; j<njobs; j++ )); do
    local log audit
    if (( njobs == 1 )); then
      make_command "$group" "$input" "$out"
      log="$out/generate.log"
      audit="$out/hotspot_sampling.jsonl"
    else
      make_command "$group" "$input" "$out" "$j"
      log="$out/generate_job${j}.log"
      audit="$out/hotspot_sampling_job${j}.jsonl"
    fi
    if [[ "$group" == P12 ]]; then
      CUDA_VISIBLE_DEVICES="${gpus[$j]}" CUDA_DEVICE_ORDER=PCI_BUS_ID \
        CD3_HOTSPOT_AUDIT="$audit" setsid --wait "${CMD[@]}" > "$log" 2>&1 &
    else
      CUDA_VISIBLE_DEVICES="${gpus[$j]}" CUDA_DEVICE_ORDER=PCI_BUS_ID \
        setsid --wait "${CMD[@]}" > "$log" 2>&1 &
    fi
    children[$j]=$!
    if (( njobs == 1 )); then
      printf '%s\n' "${children[$j]}" > "$out/generate.pid"
    else
      printf '%s\n' "${children[$j]}" > "$out/generate_job${j}.pid"
    fi
    printf '[%s]   job %s -> GPU %s (pid %s)\n' \
      "$(date -Is)" "$j" "${gpus[$j]}" "${children[$j]}"
  done

  for (( j=0; j<njobs; j++ )); do
    codes[$j]=0
    wait "${children[$j]}" || codes[$j]=$?
    if (( codes[$j] != 0 && code == 0 )); then
      code=${codes[$j]}
    fi
  done

  shopt -s globstar nullglob
  local -a cifs=( "$out"/inference_samples/**/*_generated.cif )
  count=${#cifs[@]}
  shopt -u globstar nullglob

  if (( code == 0 && count < NUM_REPLICATES )); then
    printf '进程退出 0 但生成 CIF 仅 %s/%s\n' "$count" "$NUM_REPLICATES" >> "$out/generate.log"
    code=21
  fi

  expected_csv=$(( njobs == 1 ? 1 : njobs ))
  local csv_count=0
  if (( njobs == 1 )); then
    if [[ -s "$out/inference_metrics/per_example_metrics.csv" ]]; then
      csv_count=1
    fi
  else
    shopt -s nullglob
    local -a csvs=( "$out"/inference_metrics/per_example_metrics_job*.csv )
    csv_count=${#csvs[@]}
    shopt -u nullglob
  fi
  if [[ "$METRICS_MODE" == none ]]; then
    expected_csv=0
  elif (( code == 0 && csv_count < expected_csv )); then
    printf '进程退出 0 但 per_example_metrics CSV 缺失（%s/%s）\n' "$csv_count" "$expected_csv" >> "$out/generate.log"
    code=22
  fi

  ended="$(date +%s)"
  if (( csv_count == 0 )); then
    metrics_desc=""
  elif (( njobs == 1 )); then
    metrics_desc="$out/inference_metrics/per_example_metrics.csv"
  else
    metrics_desc="$out/inference_metrics/per_example_metrics_job0..job$((njobs - 1)).csv"
  fi
  if (( njobs == 1 )); then
    audit_desc="$out/hotspot_sampling.jsonl"
  else
    audit_desc="$out/hotspot_sampling_job0..job$((njobs - 1)).jsonl"
  fi
  if [[ "$group" != P12 ]]; then
    audit_desc=""
  fi
  {
    printf 'finished\t%s\n' "$(date -Is)"
    printf 'exit_code\t%s\n' "$code"
    printf 'elapsed_seconds\t%s\n' "$((ended - started))"
    printf 'generated_cifs\t%s\n' "$count"
    printf 'metrics_csv\t%s\n' "$metrics_desc"
    printf 'hotspot_audit\t%s\n' "$audit_desc"
    printf 'job_exit_codes\t%s\n' "$(IFS=,; echo "${codes[*]}")"
    printf 'job_gpus\t%s\n' "$gpu_csv"
  } >> "$out/run_status.tsv"

  if (( code != 0 )); then
    printf '[%s] FAIL GPUs %s: %s (code %s) -> %s/generate_job*.log\n' \
      "$(date -Is)" "$gpu_csv" "$task_display" "$code" "$out" >&2
    return "$code"
  fi
  if (( njobs > 1 )); then
    printf '[%s] CANONICALIZE %s: %s 分片 -> rep%s..%s\n' \
      "$(date -Is)" "$task_display" "$njobs" "$REP_OFFSET" "$((REP_OFFSET + NUM_REPLICATES - 1))"
    if ! python3 "$SCRIPT_DIR/verify_expand_outputs.py" \
        --root "$OUT_ROOT" --candidates "$PASS_JSON" \
        --input-root "$INPUT_ROOT" \
        --num-replicates "$NUM_REPLICATES" --out "$out" --canonicalize \
        --rep-offset "$REP_OFFSET" --metrics-mode "$METRICS_MODE" --chain-of-interest "$CHAIN_OF_INTEREST" \
        "${LAYOUT_ARGS[@]}"; then
      printf '[%s] FAIL canonicalize %s（分片原始件保留在 %s/_shards）\n' \
        "$(date -Is)" "$task_display" "$out" >&2
      return 25
    fi
  fi
  printf '[%s] DONE GPUs %s: %s, %s CIF(s), %s s\n' \
    "$(date -Is)" "$gpu_csv" "$task_display" "$count" "$((ended - started))"
  return 0
}

overall=0
if (( SEEDS_PER_CANDIDATE > 0 )); then
  # seed 模式：每个 seed 任务单卡，GPU 数=并发 worker 数，任务按序号轮转分配
  printf '\n[%s] seed 模式：%s 个任务，%s 个 worker（GPUs %s）\n' \
    "$(date -Is)" "${#TASKS[@]}" "${#GPU_LIST[@]}" "$GPU_CSV"
  declare -a WORKER_PIDS=()
  for (( slot=0; slot<${#GPU_LIST[@]}; slot++ )); do
    gpu="${GPU_LIST[$slot]}"
    (
      rc=0
      idx=0
      for task in "${TASKS[@]}"; do
        current=$idx
        idx=$((idx + 1))
        if (( current % ${#GPU_LIST[@]} != slot )); then
          continue
        fi
        IFS='|' read -r input group framework out <<< "$task"
        run_task "$input" "$group" "$framework" "$out" "$gpu" || rc=$?
      done
      exit "$rc"
    ) > "$LOG_DIR/worker_gpu${gpu}.log" 2>&1 &
    WORKER_PIDS[$slot]=$!
    printf '[%s] worker GPU %s (pid %s)\n' "$(date -Is)" "$gpu" "${WORKER_PIDS[$slot]}"
  done
  for slot in "${!WORKER_PIDS[@]}"; do
    code=0
    wait "${WORKER_PIDS[$slot]}" || code=$?
    if (( code != 0 )); then
      printf '[%s] worker GPU %s 失败 (code %s) -> %s\n' \
        "$(date -Is)" "${GPU_LIST[$slot]}" "$code" \
        "$LOG_DIR/worker_gpu${GPU_LIST[$slot]}.log" >&2
      overall=1
    fi
  done
elif (( NUM_JOBS == 1 && ${#GPU_LIST[@]} > 1 && ${#TASKS[@]} > 1 )); then
  # 多候选单卡：一候选一卡一进程，按 --gpus 轮转（Spec 步骤 1.6）
  idx=0
  declare -A task_pids=()
  for task in "${TASKS[@]}"; do
    IFS='|' read -r input group framework out <<< "$task"
    gpu="${GPU_LIST[$(( idx % ${#GPU_LIST[@]} ))]}"
    run_task "$input" "$group" "$framework" "$out" "$gpu" &
    task_pids[$!]="$group/$framework/$(basename -- "$out")"
    idx=$((idx + 1))
  done
  for pid in "${!task_pids[@]}"; do
    wait "$pid" || { printf '[%s] FAIL %s\n' "$(date -Is)" "${task_pids[$pid]}" >&2; overall=1; }
  done
  unset task_pids
else
  for task in "${TASKS[@]}"; do
    IFS='|' read -r input group framework out <<< "$task"
    run_task "$input" "$group" "$framework" "$out" "${GPU_LIST[@]:0:NUM_JOBS}" || overall=1
  done
fi

if (( overall == 0 )); then
  printf '\n[%s] 运行 Spec 验收器 …\n' "$(date -Is)"
  VERIFY_ONLY_ARGS=()
  [[ -n "$ONLY_TASK" ]] && VERIFY_ONLY_ARGS+=( --only "$ONLY_TASK" )
  if ! python3 "$SCRIPT_DIR/verify_expand_outputs.py" \
      --root "$OUT_ROOT" --candidates "$PASS_JSON" --num-replicates "$NUM_REPLICATES" \
      --input-root "$INPUT_ROOT" \
      --rep-offset "$REP_OFFSET" --metrics-mode "$METRICS_MODE" --chain-of-interest "$CHAIN_OF_INTEREST" \
      "${LAYOUT_ARGS[@]}" "${REPORT_ARGS[@]}" "${VERIFY_ONLY_ARGS[@]}"; then
    overall=1
  fi
fi

printf '\n任务状态汇总:\n'
for task in "${TASKS[@]}"; do
  IFS='|' read -r input group framework out <<< "$task"
  code="$(awk -F'\t' '$1=="exit_code"{v=$2} END{print v}' "$out/run_status.tsv" 2>/dev/null || true)"
  printf '  %-5s %-24s %-24s exit_code=%s\n' \
    "$group" "$framework" "$(basename -- "$out")" "${code:-<none>}"
done

if (( overall != 0 )); then
  printf '存在失败任务，请查看对应 generate.log / run_status.tsv。\n' >&2
  exit 1
fi
printf '全部 %s 个任务完成: %s\n' "${#TASKS[@]}" "$OUT_ROOT"

if (( SUMMARIZE_ENABLED )); then
  printf '\n[%s] 汇总指标与初筛 …\n' "$(date -Is)"
  SUMMARIZE_ARGS=( --root "$OUT_ROOT" --candidates "$PASS_JSON" --input-root "$INPUT_ROOT" --gate both )
  [[ "$PER_CANDIDATE" == 1 ]] && SUMMARIZE_ARGS+=( --per-candidate )
  if (( SEEDS_PER_CANDIDATE > 0 )); then
    SUMMARIZE_ARGS+=( --seeds-per-candidate "$SEEDS_PER_CANDIDATE" --seed-start "$SEED" )
  fi
  [[ -n "$ONLY_TASK" ]] && SUMMARIZE_ARGS+=( --allow-partial )
  if ! python3 "$SCRIPT_DIR/summarize_expand.py" \
      "${SUMMARIZE_ARGS[@]}"; then
    printf '汇总/初筛失败，请查看上方输出。\n' >&2
    exit 1
  fi
fi
