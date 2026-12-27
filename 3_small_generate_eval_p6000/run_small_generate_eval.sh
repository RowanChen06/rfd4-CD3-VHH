#!/usr/bin/env bash
# =============================================================================
# CD3-VHH 小规模生成 + AF3 refolding 评分
#
# 范围：动态发现 2_annotated-cif/inputs/{P12,P123} 下全部 VHH 框架（当前 17 个）
#       x {P12,P123} 共 34 个 annotated CIF 输入；每个输入 5 个 seed，
#       每个 seed 生成 7 个候选（num_replicates=7），即每个框架每组 35 个候选、
#       全量 2 x 17 x 5 x 7 = 1190 个候选（170 个 rfd4-generate 任务）。
#       默认 seed 集合 = 43 44 45 46 47；可用环境变量 CD3_SEEDS 覆盖。
#
# 生成规则（CD3-VHH_RFD4-Proteina设计与筛选流程.md 第 20-21 行）：
#   P12 : 固定 P1(E56)/P2(E79)，每个候选在 E100-105 内重采样 1 个 P3 热点；
#   P123: 固定 P1/P2/P3(E101)，不做热点重采样（sampling_transforms=null）。
#
# 评分：已开启 AF3 refolding 评分（af3_ppi + af3_apo），所有 refolding oracle
#   均为 AF3Oracle。对已有生成结构，skip_existing=true 会走 eval-only pass；
#   指标先写入 inference_metrics/per_example_metrics_reeval.csv，再由本脚本
#   提升为 per_example_metrics.csv（原生成列另存 per_example_metrics_generation.csv）。
#   全部任务完成后自动运行 select_pass_candidates.py 做初筛。
#
# 目录：输出严格为 <OUT_ROOT>/{P12,P123}/<framework>/seed_<seed>/
#       默认 OUT_ROOT = 本脚本所在目录（3_small_generate_eval_p6000），
#       即脚本与输出同目录；可用环境变量 CD3_OUT_ROOT_EVAL 覆盖。
#   seed_<seed>/inference_samples/<example_id>/<example_id>_generated.cif
#   seed_<seed>/inference_metrics/per_example_metrics.csv
#   seed_<seed>/generate.log, run_info.txt, run_status.tsv
#   P12 额外写 seed_<seed>/hotspot_sampling.jsonl（记录每候选实际抽到的 P3）
#
# 用法：
#   bash run_small_generate_eval.sh --check                          # 仅解析 170 份配置（17 x 2 x 5 seed）
#   bash run_small_generate_eval.sh --only P12/117G03_seed_101       # 单框架 5 个 seed x 7 候选（阶段 1 冒烟）
#   bash run_small_generate_eval.sh --only P12/117G03_seed_101/43    # 单个 seed 冒烟（7 个候选）
#   bash run_small_generate_eval.sh                                  # 8 GPU 并行跑全部 170 个（生成 + 评分）
#   bash run_small_generate_eval.sh --rerun                          # 忽略已完成任务，全部重跑
#
# 约束：物理 GPU 为当前 Pro 6000 平台全部 0-7（8 张卡）；每个 worker 只绑定 1 张卡。
#       已完成任务（7 个 generated CIF 且已有完整 AF3 oracle 指标）会被跳过，便于中断后续跑。
# =============================================================================
set -euo pipefail

SCRIPT_PATH="$(readlink -f -- "${BASH_SOURCE[0]}")"
SCRIPT_DIR="$(dirname -- "$SCRIPT_PATH")"
CD3_ROOT="$(cd -- "$SCRIPT_DIR/.." && pwd)"

if [[ -n "${RFD4_ENV_FILE:-}" ]]; then
  ENV_FILE="$RFD4_ENV_FILE"
else
  ENV_FILE="$CD3_ROOT/1_environment/env_p6000.sh"
fi
GENERATE_DIR="${CD3_GENERATE_DIR:-$CD3_ROOT/generate}"
INPUT_ROOT="${CD3_INPUT_ROOT_EVAL:-$CD3_ROOT/2_annotated-cif/inputs}"
OUT_ROOT="${CD3_OUT_ROOT_EVAL:-$SCRIPT_DIR}"
LOG_ROOT="$OUT_ROOT/_logs"

BATCHES=(P12 P123)
NUM_REPLICATES=7
BATCH_SIZE=1
if [[ -n "${CD3_SEEDS:-}" ]]; then
  SEEDS=(${CD3_SEEDS})
else
  SEEDS=(43 44 45 46 47)
fi
N_GPUS="${CD3_N_GPUS:-8}"
PASS_GATE="${CD3_PASS_GATE:-both}"
SELECT_ENABLED=1
SELECT_SCRIPT="$SCRIPT_DIR/select_pass_candidates.py"
METRICS_TAGS='[design,hotspot_conditioning,3d_coordinate_conditioning,internal_coordinate_conditioning,interchain_interactions,cms,antibody,ppi_refolding,apo_refolding]'

die() { printf 'ERROR: %s\n' "$*" >&2; exit 1; }

usage() { sed -n '3,/^# =\{10,\}$/p' "$SCRIPT_PATH" | sed 's/^# \{0,1\}//'; exit "${1:-0}"; }

MODE=all
ONLY_TASK=""
RERUN=0
while [[ $# -gt 0 ]]; do
  case "$1" in
    --check) MODE=check; shift ;;
    --only) MODE=only; ONLY_TASK="${2:?--only 需要 <P12|P123>/<framework>[/<seed>]}"; shift 2 ;;
    --no-select) SELECT_ENABLED=0; shift ;;
    --rerun) RERUN=1; shift ;;
    -h|--help) usage 0 ;;
    *) die "未知参数: $1" ;;
  esac
done

for seed in "${SEEDS[@]}"; do
  [[ "$seed" =~ ^(0|[1-9][0-9]*)$ ]] || die "CD3_SEEDS 含非法 seed: $seed（需非负整数）"
done
(( ${#SEEDS[@]} > 0 )) || die 'CD3_SEEDS 为空'

# 动态发现 INPUT_ROOT/{P12,P123} 下全部框架（目录名与 CD3__<framework>__<group>.cif 一致）
collect_frameworks() {
  local group="$1"
  local root="$INPUT_ROOT/$group" d name
  COLLECTED=()
  [[ -d "$root" ]] || die "输入分区目录不存在: $root"
  for d in "$root"/*/; do
    [[ -d "$d" ]] || continue
    name="$(basename -- "$d")"
    [[ "$name" == .* ]] && continue
    [[ -f "$d/CD3__${name}__${group}.cif" ]] || die "输入 CIF 缺失: $d/CD3__${name}__${group}.cif"
    COLLECTED+=("$name")
  done
  (( ${#COLLECTED[@]} > 0 )) || die "分区 $group 下未发现任何框架输入: $root"
  mapfile -t COLLECTED < <(printf '%s\n' "${COLLECTED[@]}" | LC_ALL=C sort)
}
collect_frameworks P12
FRAMEWORKS=("${COLLECTED[@]}")
collect_frameworks P123
FRAMEWORKS_P123=("${COLLECTED[@]}")
if [[ "${FRAMEWORKS[*]}" != "${FRAMEWORKS_P123[*]}" ]]; then
  die "P12 与 P123 框架集合不一致: P12=[${FRAMEWORKS[*]}] P123=[${FRAMEWORKS_P123[*]}]"
fi
N_TASKS=$(( ${#BATCHES[@]} * ${#FRAMEWORKS[@]} * ${#SEEDS[@]} ))

# --- 1. 环境 ----------------------------------------------------------------
[[ -r "$ENV_FILE" ]] || die "环境脚本不存在: $ENV_FILE"
# shellcheck disable=SC1090
source "$ENV_FILE" >/dev/null 2>&1 || die "环境激活失败: $ENV_FILE"
export CLUSTER="${CLUSTER:-local}"
export PYTHONUNBUFFERED=1
export PYTHONPATH="$GENERATE_DIR${PYTHONPATH:+:$PYTHONPATH}"
command -v rfd4-generate >/dev/null || die 'rfd4-generate 不在 PATH 中'
command -v python >/dev/null || die 'python 不在 PATH 中'

# 本机可读模型 bundle（RFD4-Proteina/checkpoint）：不依赖 /home/ubuntu HF 缓存权限。
CKPT_BUNDLE="${CD3_HF_CKPT_PATH:-${RFD4_PROJECT_ROOT:-/data1/lxg/RFD4-Proteina}/checkpoint}"
[[ -f "$CKPT_BUNDLE/config.json" && -f "$CKPT_BUNDLE/model.safetensors" ]] \
  || die "模型 bundle 不完整或不可读: $CKPT_BUNDLE（可用 CD3_HF_CKPT_PATH 覆盖）"

mkdir -p -- "$LOG_ROOT"
RUN_TS="$(date +%Y%m%d_%H%M%S)"
printf 'input_root=%s\nout_root=%s\nckpt_bundle=%s\nframeworks=%s (%s)\nbatches=%s\nnum_replicates=%s\nseeds=%s\nn_tasks=%s\nmetrics_mode=enabled (af3_ppi+af3_apo; all refolding oracles AF3)\n' \
  "$INPUT_ROOT" "$OUT_ROOT" "$CKPT_BUNDLE" "${#FRAMEWORKS[@]}" "${FRAMEWORKS[*]}" "${BATCHES[*]}" \
  "$NUM_REPLICATES" "${SEEDS[*]}" "$N_TASKS" > "$LOG_ROOT/settings_$RUN_TS.txt"

# --- 2. 任务构造 -------------------------------------------------------------
task_input() { printf '%s/%s/%s/CD3__%s__%s.cif' "$INPUT_ROOT" "$1" "$2" "$2" "$1"; }

make_command() {
  local group="$1" framework="$2" out="$3" seed="$4" input hotspot_transform
  input="$(task_input "$group" "$framework")"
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
    "batch_size=$BATCH_SIZE" "seed=$seed"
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
    metrics=all_metrics
    metrics/refolding_oracles=af3
    # 本机未安装 CDR torsion 参考数据；all_inline_metrics 不含该指标，
    # 但 AF3 oracle 的 PAE/RMSD/pass 指标不受影响。
    metrics/inline_metrics=all_inline_metrics
    "metrics_tags=$METRICS_TAGS"
    '~metrics/pre_oracle_filters'
    delete_failing_pre_oracle=false
    "hydra.run.dir=$out/hydra"
  )
}

csv_has_oracle_metrics() {
  local csv="$1"
  [[ -s "$csv" ]] || return 1
  python - "$csv" "$NUM_REPLICATES" <<'PY'
import csv
import math
import sys

path, expected = sys.argv[1], int(sys.argv[2])
required = (
    "oracle_ppi.overall_plddt",
    "oracle_ppi.ptm_coi",
    "oracle_ppi.min_ipae_coi",
    "refolded_backbone_rmsd.rmsd",
    "refolded_target_aligned_binder_rmsd.rmsd",
    "refolded_target_backbone_aligned_binder_rmsd.rmsd",
    "oracle_apo.apo.overall_plddt",
    "oracle_apo.apo.ptm_coi",
    "refolded_apo_holo_rmsd.apo.rmsd",
)

with open(path, newline="", encoding="utf-8") as handle:
    rows = list(csv.DictReader(handle))


def finite(row, key):
    value = row.get(key)
    if value in (None, ""):
        return False
    try:
        return math.isfinite(float(value))
    except (TypeError, ValueError):
        return False


def is_one(row, key):
    return finite(row, key) and abs(float(row[key]) - 1.0) < 1e-9


ok = (
    len(rows) >= expected
    and all(
        is_one(row, "ppi.all_metrics_present")
        and is_one(row, "antibody.all_metrics_present")
        and all(finite(row, key) for key in required)
        for row in rows
    )
)
raise SystemExit(0 if ok else 1)
PY
}

has_oracle_metrics() {
  local out="$1" csv
  for csv in "$out/inference_metrics/per_example_metrics.csv" \
             "$out/inference_metrics/per_example_metrics_reeval.csv"; do
    csv_has_oracle_metrics "$csv" && return 0
  done
  return 1
}

promote_reeval_metrics() {
  local out="$1"
  local gen="$out/inference_metrics/per_example_metrics.csv"
  local reeval="$out/inference_metrics/per_example_metrics_reeval.csv"
  local backup="$out/inference_metrics/per_example_metrics_generation.csv"
  [[ -s "$reeval" ]] || return 0
  csv_has_oracle_metrics "$reeval" || return 0
  if [[ -s "$gen" ]] && ! csv_has_oracle_metrics "$gen"; then
    cp -f -- "$gen" "$backup"
  fi
  cp -f -- "$reeval" "$gen"
}

is_complete() {
  local out="$1"
  local n_cif
  (( RERUN == 0 )) || return 1
  n_cif=$(find "$out/inference_samples" -name '*_generated.cif' -type f 2>/dev/null | wc -l || true)
  (( n_cif >= NUM_REPLICATES )) || return 1
  has_oracle_metrics "$out" || return 1
  return 0
}

verify_task() {
  local out="$1"
  local n_cif=0
  shopt -s globstar nullglob
  local -a cifs=( "$out"/inference_samples/**/*_generated.cif )
  n_cif=${#cifs[@]}
  shopt -u globstar nullglob
  if (( n_cif < NUM_REPLICATES )); then
    printf 'CIF 数量不足: %s/%s\n' "$n_cif" "$NUM_REPLICATES" >> "$out/generate.log"
    return 21
  fi
  return 0
}

run_task() {
  local group="$1" framework="$2" gpu="$3" seed="$4"
  local out="$OUT_ROOT/$group/$framework/seed_$seed" started ended code=0
  local input="$INPUT_ROOT/$group/$framework/CD3__${framework}__${group}.cif"
  [[ -s "$input" ]] || die "输入缺失或为空: $input"
  if is_complete "$out"; then
    printf '[%s] SKIP GPU %s: %s/%s/seed_%s（已完成）\n' "$(date -Is)" "$gpu" "$group" "$framework" "$seed"
    return 0
  fi
  export CUDA_VISIBLE_DEVICES="$gpu"
  export CUDA_DEVICE_ORDER=PCI_BUS_ID
  mkdir -p -- "$out"
  if [[ "$group" == P12 ]]; then
    export CD3_HOTSPOT_AUDIT="$out/hotspot_sampling.jsonl"
  else
    unset CD3_HOTSPOT_AUDIT
  fi
  make_command "$group" "$framework" "$out" "$seed"
  {
    printf 'physical_gpu=%s\ngroup=%s\nframework=%s\ninput=%s\n' "$gpu" "$group" "$framework" "$input"
    printf 'num_replicates=%s\nbatch_size=%s\nseed=%s\nmetrics_mode=enabled (af3_ppi+af3_apo; all refolding oracles AF3)\n' \
      "$NUM_REPLICATES" "$BATCH_SIZE" "$seed"
    printf 'command='; printf '%q ' "${CMD[@]}"; printf '\n'
  } > "$out/run_info.txt"
  started="$(date +%s)"
  printf 'started\t%s\n' "$(date -Is)" > "$out/run_status.tsv"
  printf '[%s] START GPU %s: %s/%s/seed_%s\n' "$(date -Is)" "$gpu" "$group" "$framework" "$seed"
  "${CMD[@]}" > "$out/generate.log" 2>&1 || code=$?
  (( code == 0 )) || true
  if (( code == 0 )); then
    verify_task "$out" || code=$?
  fi
  if (( code == 0 )); then
    promote_reeval_metrics "$out"
    if ! has_oracle_metrics "$out"; then
      printf 'oracle 指标缺失: %s\n' "$out" >> "$out/generate.log"
      code=22
    fi
  fi
  ended="$(date +%s)"
  printf 'finished\t%s\nexit_code\t%s\nelapsed_seconds\t%s\nmetrics_csv\t%s\n' \
    "$(date -Is)" "$code" "$((ended-started))" "$out/inference_metrics/per_example_metrics.csv" \
    >> "$out/run_status.tsv"
  if (( code != 0 )); then
    printf '[%s] FAIL GPU %s: %s/%s/seed_%s (code %s) -> %s/generate.log\n' \
      "$(date -Is)" "$gpu" "$group" "$framework" "$seed" "$code" "$out" >&2
    return "$code"
  fi
  printf '[%s] DONE GPU %s: %s/%s/seed_%s (%s s)\n' "$(date -Is)" "$gpu" "$group" "$framework" "$seed" "$((ended-started))"
}

# --- 收尾初筛（函数定义，调用见第 4 节末尾） -----------------------------------
run_selection() {
  local json="$OUT_ROOT/pass_candidates.json" count
  [[ -f "$SELECT_SCRIPT" ]] || die "初筛脚本缺失: $SELECT_SCRIPT"
  printf '\n[%s] 初筛: 判定 pass 候选 -> %s\n' "$(date -Is)" "$json"
  python "$SELECT_SCRIPT" --root "$OUT_ROOT" --out "$json" --gate "$PASS_GATE" \
    || die "初筛失败（见上方输出）"
  count="$(python - "$json" <<'PY'
import json
import sys

payload = json.load(open(sys.argv[1], encoding="utf-8"))
print(len(payload.get("inputs", [])))
PY
)" || die "初筛输出格式异常: $json"
  printf '[%s] 初筛完成: %s 个生成候选通过初筛\n' "$(date -Is)" "$count"
}

# --- 3. 配置解析（--check） ---------------------------------------------------
if [[ "$MODE" == check ]]; then
  mkdir -p -- "$LOG_ROOT/config"
  failed=0
  for group in "${BATCHES[@]}"; do
    for framework in "${FRAMEWORKS[@]}"; do
      for seed in "${SEEDS[@]}"; do
        out="$OUT_ROOT/$group/$framework/seed_$seed"
        make_command "$group" "$framework" "$out" "$seed"
        if CUDA_VISIBLE_DEVICES='' "${CMD[@]}" --cfg job --resolve \
            > "$LOG_ROOT/config/${group}_${framework}_seed${seed}.yaml" \
            2> "$LOG_ROOT/config/${group}_${framework}_seed${seed}.log"; then
          printf 'RESOLVED %s/%s/seed_%s\n' "$group" "$framework" "$seed"
        else
          printf 'FAILED   %s/%s/seed_%s -> %s\n' "$group" "$framework" "$seed" \
            "$LOG_ROOT/config/${group}_${framework}_seed${seed}.log" >&2
          failed=$((failed+1))
        fi
      done
    done
  done
  (( failed == 0 )) || die "$failed 份配置解析失败"
  printf '全部 %s 份配置解析通过（未启动模型/GPU）。\n' "$N_TASKS"
  exit 0
fi

# --- 4. 执行 -----------------------------------------------------------------
if [[ "$MODE" == only ]]; then
  [[ "$ONLY_TASK" == */* ]] || die '--only 格式应为 <P12|P123>/<framework>[/<seed>]'
  only_group="${ONLY_TASK%%/*}"
  only_rest="${ONLY_TASK#*/}"
  only_framework="${only_rest%%/*}"
  only_seed=""
  [[ "$only_rest" == */* ]] && only_seed="${only_rest#*/}"
  [[ -n "$only_group" && -n "$only_framework" ]] || die '--only 格式应为 <P12|P123>/<framework>[/<seed>]'
  if [[ -n "$only_seed" ]]; then
    [[ " ${SEEDS[*]} " == *" $only_seed "* ]] || die "seed 不在 CD3_SEEDS 列表: $only_seed"
    only_seeds=("$only_seed")
  else
    only_seeds=("${SEEDS[@]}")
  fi
  for seed in "${only_seeds[@]}"; do
    run_task "$only_group" "$only_framework" "${CD3_SMOKE_GPU:-0}" "$seed"
  done
  exit 0
fi

# 全部任务：按 GPU 轮转分配，worker 内顺序执行
declare -a WORKER_PIDS=()
for ((gpu=0; gpu<N_GPUS; gpu++)); do
  (
    rc=0
    idx=0
    for group in "${BATCHES[@]}"; do
      for framework in "${FRAMEWORKS[@]}"; do
        for seed in "${SEEDS[@]}"; do
          # 稳定轮转：先把全部任务（2 x 17 x 5 seed = 170）编号，仅执行 i % N_GPUS == gpu 的任务
          idx=$(( idx + 1 ))
          if (( (idx-1) % N_GPUS != gpu )); then continue; fi
          run_task "$group" "$framework" "$gpu" "$seed" || rc=$?
        done
      done
    done
    exit "$rc"
  ) > "$LOG_ROOT/worker_gpu${gpu}_${RUN_TS}.log" 2>&1 &
  WORKER_PIDS[$gpu]=$!
done

overall=0
for ((gpu=0; gpu<N_GPUS; gpu++)); do
  code=0
  wait "${WORKER_PIDS[$gpu]}" || code=$?
  if (( code != 0 )); then
    printf 'GPU %s worker 失败, code=%s -> %s\n' "$gpu" "$code" \
      "$LOG_ROOT/worker_gpu${gpu}_${RUN_TS}.log" >&2
    overall=1
  fi
done

printf '\n任务状态汇总:\n'
for group in "${BATCHES[@]}"; do
  for framework in "${FRAMEWORKS[@]}"; do
    for seed in "${SEEDS[@]}"; do
      f="$OUT_ROOT/$group/$framework/seed_$seed/run_status.tsv"
      [[ -f "$f" ]] && printf '  %-5s %-14s seed_%-5s %s\n' "$group" "$framework" "$seed" \
        "$(grep -E '^exit_code' "$f" | cut -f2)"
    done
  done
done
(( overall == 0 )) || {
  printf '存在失败任务，已跳过初筛（避免用不完整结果覆盖 %s）。\n' \
    "$OUT_ROOT/pass_candidates.json" >&2
  exit 1
}
printf '全部 %s 个任务完成: %s\n' "$N_TASKS" "$OUT_ROOT"

# --- 5. 收尾初筛（最后一步） --------------------------------------------------
if (( SELECT_ENABLED == 1 )); then
  run_selection
else
  printf '已指定 --no-select，跳过初筛。\n'
fi
