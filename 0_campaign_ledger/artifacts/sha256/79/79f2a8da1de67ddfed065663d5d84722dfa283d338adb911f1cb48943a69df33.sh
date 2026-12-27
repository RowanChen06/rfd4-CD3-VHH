#!/usr/bin/env bash
# =============================================================================
# CD3-VHH 小规模生成 + AF3 refolding 评分验证
#
# 范围：7 个 VHH 框架 x {P12,P123} 共 14 个 annotated CIF 输入，
#       每个输入只生成 1 个候选（官方小规模验证建议）。
#
# 生成规则（CD3-VHH_RFD4-Proteina设计与筛选流程.md 第 20-21 行）：
#   P12 : 固定 P1(E56)/P2(E79)，每个候选在 E100-105 内重采样 1 个 P3 热点；
#   P123: 固定 P1/P2/P3(E101)，不做热点重采样（sampling_transforms=null）。
#
# 评分：RFD4 内置 AF3 refolding oracle，在生成过程中即时重折叠并写指标。
#   metrics_tags 同时激活：design / hotspot_conditioning / 3d_coordinate_conditioning /
#   internal_coordinate_conditioning / interchain_interactions / cms /
#   antibody / ppi_refolding / apo_refolding。
#   -> oracle_ppi.*（overall_plddt、ptm_coi、min_ipae_coi 等全部置信度指标）、
#      oracle_apo.apo.*、refolded_backbone_rmsd、refolded_target_aligned_binder_rmsd、
#      refolded_target_backbone_aligned_binder_rmsd、refolded_apo_holo_rmsd、
#      antibody_contacts、CDR torsion、pass 判据（antibody/ppi）。
#   注意：不要再加 unconditional_refolding / motif / sm / ame / disco / dna 等 refolding
#   标签——它们会再引入一个未变换 oracle，框架会把 refold.untransformed 地址判为歧义，
#   从而静默丢弃 refolded_backbone_rmsd 等自洽性指标。
#
# 目录：输出严格为 <OUT_ROOT>/{P12,P123}/<framework>/
#   <framework>/inference_samples/<sample>/<sample>_generated.cif
#   <framework>/inference_metrics/per_example_metrics.csv
#   <framework>/inference_metrics/per_example_stats.json 等
#   <framework>/generate.log, run_info.txt, run_status.tsv
#   P12 额外写 hotspot_sampling.jsonl（记录每候选实际抽到的 P3）
#
# 用法：
#   bash run_small_generate_eval.sh --check                # 仅解析 14 份配置
#   bash run_small_generate_eval.sh --only P12/ADI-98226   # 单任务（阶段 1 冒烟）
#   bash run_small_generate_eval.sh                        # 4 GPU 并行跑全部 14 个
#   bash run_small_generate_eval.sh --rerun                # 忽略已完成任务，全部重跑
#
# 约束：物理 GPU 仅 0-3；每个 worker 只绑定 1 张卡（生成模型与 AF3 daemon 同卡）。
#       已完成任务（指标 CSV 含关键列且有 CIF）会被跳过，便于中断后续跑。
# =============================================================================
set -euo pipefail

SCRIPT_PATH="$(readlink -f -- "${BASH_SOURCE[0]}")"
SCRIPT_DIR="$(dirname -- "$SCRIPT_PATH")"

ENV_FILE="${RFD4_ENV_FILE:-/home/usr001/CD3-VHH/1_environment/env.sh}"
GENERATE_DIR="/home/usr001/CD3-VHH/generate"
INPUT_ROOT="${CD3_INPUT_ROOT_EVAL:-/home/usr001/CD3-VHH/2_annotated-cif/inputs}"
OUT_ROOT="${CD3_OUT_ROOT_EVAL:-/home/usr001/CD3-VHH/3_small_generate_eval}"
LOG_ROOT="$OUT_ROOT/_logs"
AF3_WEIGHTS="/home/usr001/tools/models/alphafold3-main/af3.bin"

FRAMEWORKS=(60E11 ADI-98218 ADI-98226 caplacizumab h-NbBCII10 ozoralizumab vobarilizumab)
BATCHES=(P12 P123)
NUM_REPLICATES=1
BATCH_SIZE=1
SEED="${RFD4_SEED:-42}"
N_GPUS=4

# 关键交付列：缺任一列即视为该任务评分不完整
REQUIRED_COLUMNS=(
  oracle_ppi.overall_plddt
  oracle_ppi.ptm_coi
  oracle_ppi.min_ipae_coi
  refolded_backbone_rmsd.rmsd
)

METRICS_TAGS='[design,hotspot_conditioning,3d_coordinate_conditioning,internal_coordinate_conditioning,interchain_interactions,cms,antibody,ppi_refolding,apo_refolding]'

die() { printf 'ERROR: %s\n' "$*" >&2; exit 1; }

usage() { sed -n '3,42p' "$SCRIPT_PATH" | sed 's/^# \{0,1\}//'; exit "${1:-0}"; }

MODE=all
ONLY_TASK=""
RERUN=0
while [[ $# -gt 0 ]]; do
  case "$1" in
    --check) MODE=check; shift ;;
    --only) MODE=only; ONLY_TASK="${2:?--only 需要 <P12|P123>/<framework>}"; shift 2 ;;
    --rerun) RERUN=1; shift ;;
    -h|--help) usage 0 ;;
    *) die "未知参数: $1" ;;
  esac
done

# --- 1. 环境 ----------------------------------------------------------------
[[ -r "$ENV_FILE" ]] || die "环境脚本不存在: $ENV_FILE"
# shellcheck disable=SC1090
source "$ENV_FILE" >/dev/null 2>&1 || die "环境激活失败: $ENV_FILE"
export CLUSTER="${CLUSTER:-local}"
export PYTHONUNBUFFERED=1
export PYTHONPATH="$GENERATE_DIR${PYTHONPATH:+:$PYTHONPATH}"
export AF3_CCD_DIR="${AF3_CCD_DIR:-/home/usr001/tools/models/af3_ccd}"
export LIBCIFPP_DATA_DIR="${LIBCIFPP_DATA_DIR:-$AF3_CCD_DIR}"
# 原生 AF3 权重（覆盖 rfd4_env.sh 默认的 OF3 转换权重）
export AF3_MODEL_DIR="$AF3_WEIGHTS"
[[ -f "$AF3_MODEL_DIR/af3.bin" ]] || die "AF3 权重缺失: $AF3_MODEL_DIR/af3.bin"
[[ -n "${AF3_IMAGE:-}" && -f "$AF3_IMAGE" ]] || die "AF3 运行镜像缺失: AF3_IMAGE=${AF3_IMAGE:-<未设置>}"
command -v apptainer >/dev/null || die 'apptainer 不在 PATH 中'
command -v rfd4-generate >/dev/null || die 'rfd4-generate 不在 PATH 中'
command -v python >/dev/null || die 'python 不在 PATH 中'

mkdir -p -- "$LOG_ROOT"
RUN_TS="$(date +%Y%m%d_%H%M%S)"
printf 'af3_model_dir=%s\naf3_image=%s\naf3_ccd_dir=%s\ninput_root=%s\nout_root=%s\n' \
  "$AF3_MODEL_DIR" "$AF3_IMAGE" "$AF3_CCD_DIR" "$INPUT_ROOT" "$OUT_ROOT" > "$LOG_ROOT/settings_$RUN_TS.txt"

# --- 2. 任务构造 -------------------------------------------------------------
task_input() { printf '%s/%s/%s/CD3__%s__%s.cif' "$INPUT_ROOT" "$1" "$2" "$2" "$1"; }

make_command() {
  local group="$1" framework="$2" out="$3" input hotspot_transform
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
    "batch_size=$BATCH_SIZE" "seed=$SEED"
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
    metrics/inline_metrics=all_inline_metrics_with_cdr_torsion
    "metrics_tags=$METRICS_TAGS"
    '~metrics/pre_oracle_filters'
    delete_failing_pre_oracle=false
    "hydra.run.dir=$out/hydra"
  )
}

is_complete() {
  local out="$1" csv="$1/inference_metrics/per_example_metrics.csv"
  local cif col header
  (( RERUN == 0 )) || return 1
  [[ -s "$csv" ]] || return 1
  cif=$(find "$out/inference_samples" -name '*_generated.cif' -type f -print -quit 2>/dev/null)
  [[ -n "$cif" ]] || return 1
  header="$(head -n 1 "$csv")"
  for col in "${REQUIRED_COLUMNS[@]}"; do
    [[ ",$header," == *",$col,"* ]] || return 1
  done
  return 0
}

verify_task() {
  local out="$1" csv="$1/inference_metrics/per_example_metrics.csv"
  local n_cif=0 col header missing=()
  shopt -s globstar nullglob
  local -a cifs=( "$out"/inference_samples/**/*_generated.cif )
  n_cif=${#cifs[@]}
  shopt -u globstar nullglob
  if (( n_cif < NUM_REPLICATES )); then
    printf 'CIF 数量不足: %s/%s\n' "$n_cif" "$NUM_REPLICATES" >> "$out/generate.log"
    return 21
  fi
  [[ -s "$csv" ]] || { printf '指标 CSV 缺失或为空\n' >> "$out/generate.log"; return 22; }
  header="$(head -n 1 "$csv")"
  for col in "${REQUIRED_COLUMNS[@]}"; do
    [[ ",$header," == *",$col,"* ]] || missing+=("$col")
  done
  if (( ${#missing[@]} )); then
    printf '指标列缺失: %s\n' "${missing[*]}" >> "$out/generate.log"
    return 23
  fi
  return 0
}

run_task() {
  local group="$1" framework="$2" gpu="$3"
  local out="$OUT_ROOT/$group/$framework" started ended code=0
  local input="$INPUT_ROOT/$group/$framework/CD3__${framework}__${group}.cif"
  [[ -s "$input" ]] || die "输入缺失或为空: $input"
  if is_complete "$out"; then
    printf '[%s] SKIP GPU %s: %s/%s（已完成）\n' "$(date -Is)" "$gpu" "$group" "$framework"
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
  make_command "$group" "$framework" "$out"
  {
    printf 'physical_gpu=%s\ngroup=%s\nframework=%s\ninput=%s\n' "$gpu" "$group" "$framework" "$input"
    printf 'num_replicates=%s\nbatch_size=%s\nseed=%s\nmetrics_tags=%s\n' \
      "$NUM_REPLICATES" "$BATCH_SIZE" "$SEED" "$METRICS_TAGS"
    printf 'af3_model_dir=%s\naf3_image=%s\n' "$AF3_MODEL_DIR" "$AF3_IMAGE"
    printf 'command='; printf '%q ' "${CMD[@]}"; printf '\n'
  } > "$out/run_info.txt"
  started="$(date +%s)"
  printf 'started\t%s\n' "$(date -Is)" > "$out/run_status.tsv"
  printf '[%s] START GPU %s: %s/%s\n' "$(date -Is)" "$gpu" "$group" "$framework"
  "${CMD[@]}" > "$out/generate.log" 2>&1 || code=$?
  (( code == 0 )) || true
  if (( code == 0 )); then
    verify_task "$out" || code=$?
  fi
  ended="$(date +%s)"
  printf 'finished\t%s\nexit_code\t%s\nelapsed_seconds\t%s\nmetrics_csv\t%s\n' \
    "$(date -Is)" "$code" "$((ended-started))" "$out/inference_metrics/per_example_metrics.csv" \
    >> "$out/run_status.tsv"
  if (( code != 0 )); then
    printf '[%s] FAIL GPU %s: %s/%s (code %s) -> %s/generate.log\n' \
      "$(date -Is)" "$gpu" "$group" "$framework" "$code" "$out" >&2
    return "$code"
  fi
  printf '[%s] DONE GPU %s: %s/%s (%s s)\n' "$(date -Is)" "$gpu" "$group" "$framework" "$((ended-started))"
}

# --- 3. 配置解析（--check） ---------------------------------------------------
if [[ "$MODE" == check ]]; then
  mkdir -p -- "$LOG_ROOT/config"
  failed=0
  for group in "${BATCHES[@]}"; do
    for framework in "${FRAMEWORKS[@]}"; do
      out="$OUT_ROOT/$group/$framework"
      make_command "$group" "$framework" "$out"
      if CUDA_VISIBLE_DEVICES='' "${CMD[@]}" --cfg job --resolve \
          > "$LOG_ROOT/config/${group}_${framework}.yaml" \
          2> "$LOG_ROOT/config/${group}_${framework}.log"; then
        printf 'RESOLVED %s/%s\n' "$group" "$framework"
      else
        printf 'FAILED   %s/%s -> %s\n' "$group" "$framework" \
          "$LOG_ROOT/config/${group}_${framework}.log" >&2
        failed=$((failed+1))
      fi
    done
  done
  (( failed == 0 )) || die "$failed 份配置解析失败"
  printf '全部 14 份配置解析通过（未启动模型/GPU）。\n'
  exit 0
fi

# --- 4. 执行 -----------------------------------------------------------------
if [[ "$MODE" == only ]]; then
  [[ "$ONLY_TASK" == */* ]] || die '--only 格式应为 <P12|P123>/<framework>'
  run_task "${ONLY_TASK%%/*}" "${ONLY_TASK#*/}" "${CD3_SMOKE_GPU:-0}"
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
        # 稳定轮转：先把 14 个任务编号，仅执行 i % N_GPUS == gpu 的任务
        idx=$(( idx + 1 ))
        if (( (idx-1) % N_GPUS != gpu )); then continue; fi
        run_task "$group" "$framework" "$gpu" || rc=$?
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
    f="$OUT_ROOT/$group/$framework/run_status.tsv"
    [[ -f "$f" ]] && printf '  %-5s %-14s %s\n' "$group" "$framework" \
      "$(grep -E '^exit_code' "$f" | cut -f2)"
  done
done
(( overall == 0 )) || exit 1
printf '全部 14 个任务完成: %s\n' "$OUT_ROOT"
