#!/usr/bin/env bash
# =============================================================================
# 阶段 6（p6000）：Partial Diffusion 局部微调 + AF3 重打分（按 arm 自动遍历）
#
# 动态分层：不写死 P12 / P123 / framework / arm。每次从
#   5_evaluation_aggregation_p6000/reports 与 inputs 的三级目录自动发现全部
#   <mode>/<framework>/<arm>，逐个 arm 独立生成、评估、对比、汇总：
#     6_refine_eval_p6000/<mode>/<framework>/<arm>/{refine_inputs,refine_output,
#       eval_inputs,<dataset>,eval_output,reports,smoke,_logs}/
# 新增 mode/framework/arm 无需改配置或脚本；可用 --mode/--framework/--arm 过滤子集。
#
# 布线（每个 arm 内，三层各自唯一生产者/消费者）：
#   refine_inputs/<ftag>/<design_id>__<ftag>.cif        ← build_refine_inputs.py
#   refine_output/<design_id>/<ftag>/inference_samples/ ← rfd4-generate
#   eval_inputs/<dataset_name>/<eid>_generated.cif      ← collect_offspring.py
#   eval_output/{evaluation_samples,evaluation_metrics} ← rfd4-evaluate
#   reports/{offspring_vs_parent.csv,refined_keepers.tsv,summary.md}
#
# 路径、父本规则、三档 fraction、生成/评估 Hydra 数组、审计列基线全部来自
# config/refine_plan_p6000.json（经 refine_paths.py --shell），本脚本不内联 Hydra 参数。
#
# 用法：
#   bash scripts/run_refine.sh prep       [--mode M] [--framework F] [--arm A]
#   bash scripts/run_refine.sh check      [...]          # 零 GPU 全量校验（plan/父本/G0/软链/Hydra resolved）
#   bash scripts/run_refine.sh smoke      [...]          # 每 arm 1 父本 × 4 复制品全链路 + 门禁
#   bash scripts/run_refine.sh generate   [...]          # 8 卡默认并发、20 s 错峰
#   bash scripts/run_refine.sh collect    [...] [--check]
#   bash scripts/run_refine.sh eval       [...] [--only-job N]   # 8 分片（GPU 0-7，70 s 错峰）
#   bash scripts/run_refine.sh aggregate  [...]          # 分片合计==预期才聚合 + 本地审计
#   bash scripts/run_refine.sh compare    [...]          # offspring_vs_parent.csv / refined_keepers.tsv
#   bash scripts/run_refine.sh report     [...]          # summary.md
#   bash scripts/run_refine.sh status     [...]          # 单 arm 进度
#   bash scripts/run_refine.sh all        [...]          # 单 arm：prep→check→generate→collect→eval→aggregate→compare→report
#   bash scripts/run_refine.sh overall    [...]          # 跨 arm 汇总（reports/REFINE_RESULTS_SUMMARY_ALL.{md,json}）
#   bash scripts/run_refine.sh full       [...]          # 全部发现 arm 的 all + overall
#
# 选项：
#   --mode M --framework F --arm A   只处理匹配的 arm；省略/all 表示全部自动发现
#   --parents ID[,ID...]             只对已选父本池中的这些对象做本次 partial diffusion + 评估；
#                                    ID 可为 parent_id（p246）、design_id、global_rep 或 rank:N，
#                                    all=全部（默认）。可多次传入/逗号分隔。
#                                    下游 collect/eval/aggregate/compare/report/status 同步生效；
#                                    prep/check 仍在命中 arm 内准备/校验完整父本池；check 的
#                                    生成 resolved 只断言所选父本任务；smoke 取所选父本中 rank 最小者。
#                                    不带该参数时行为与原脚本完全一致。
#   --gpus 0,1,2,3                   覆盖 plan.sweep.gpus；同时把生成并发/评估分片收缩到所选卡数
#   --njobs N                        仅覆盖评估分片数（<= 所选 GPU 数）
#   --only-job N                     仅重跑某个评估分片
#
# 例：
#   bash scripts/run_refine.sh all --mode P12 --framework ADI-98218_seed_10086 \
#        --arm seed_44_rep0 --parents p246,p162
#   bash scripts/run_refine.sh full --parents p246
#
# 禁止：写 0_campaign_ledger；重跑/改写阶段4/5；用 AF3 refold CIF 作父本；生成侧用
#       gen_njobs/job_id；农场内出现非 *_generated.cif；开跑后改名/移动农场；
#       传 msa_dir=null / all_inline_metrics_with_cdr_torsion；把不同 arm 合并。
# =============================================================================
set -euo pipefail

SELF="$(readlink -f -- "$0")"
ROOT="$(cd -- "$(dirname -- "$SELF")/.." && pwd)"
PLAN="$ROOT/config/refine_plan_p6000.json"
ENV_FILE="${CD3_REFINE_ENV_FILE:-$ROOT/scripts/env_refine.sh}"

# 单进程启动开销（仅用于冒烟外推，不参与任何 Hydra 参数）；p6000 首轮 smoke 后可回填
STARTUP_SECONDS="${CD3_REFINE_STARTUP_SECONDS:-39}"

die() { printf 'ERROR: %s\n' "$*" >&2; exit 1; }
log() { printf '[%s] %s\n' "$(date -Is)" "$*"; }

usage() { sed -n '3,/^# =\{10,\}$/p' "$SELF" | sed 's/^# \{0,1\}//'; exit "${1:-0}"; }

# --------------------------------------------------------------------------- #
# 参数解析
# --------------------------------------------------------------------------- #
if [[ -z "${1:-}" || "${1:-}" == "-h" || "${1:-}" == "--help" ]]; then usage 0; fi
CMD="${1:-}"; shift || true
MODE="all"; FRAMEWORK="all"; ARM="all"
GPUS_ARG=""; NJOBS_ARG=""; ONLY_JOB=""
PARENTS_CLI=()
ARGS=()
while [[ $# -gt 0 ]]; do
  case "$1" in
    --mode)      MODE="${2:?--mode 需要 mode 名}"; shift 2 ;;
    --mode=*)    MODE="${1#*=}"; shift ;;
    --framework) FRAMEWORK="${2:?--framework 需要 framework 名}"; shift 2 ;;
    --framework=*) FRAMEWORK="${1#*=}"; shift ;;
    --arm)       ARM="${2:?--arm 需要 arm 名}"; shift 2 ;;
    --arm=*)     ARM="${1#*=}"; shift ;;
    --gpus)      GPUS_ARG="${2:?--gpus 需要逗号分隔的 GPU 列表}"; shift 2 ;;
    --gpus=*)    GPUS_ARG="${1#*=}"; shift ;;
    --njobs)     NJOBS_ARG="${2:?--njobs 需要正整数}"; shift 2 ;;
    --njobs=*)   NJOBS_ARG="${1#*=}"; shift ;;
    --only-job)  ONLY_JOB="${2:?--only-job 需要分片号}"; shift 2 ;;
    --only-job=*) ONLY_JOB="${1#*=}"; shift ;;
    --parents)   [[ -n "${2:-}" ]] || die "--parents 需要父本标识"; PARENTS_CLI+=("$2"); shift 2 ;;
    --parents=*) PARENTS_CLI+=("${1#*=}"); shift ;;
    --parent)    [[ -n "${2:-}" ]] || die "--parent 需要父本标识"; PARENTS_CLI+=("$2"); shift 2 ;;
    --parent=*)  PARENTS_CLI+=("${1#*=}"); shift ;;
    *) ARGS+=("$1"); shift ;;
  esac
done

case "$CMD" in
  prep|check|smoke|generate|collect|eval|aggregate|compare|report|status|all|full|overall) ;;
  *) die "未知子命令：$CMD（见 --help）" ;;
esac

[[ -r "$PLAN" ]] || die "缺少配置：$PLAN"

# 父本过滤：命令行优先，其次沿用已导出的 CD3_REFINE_PARENTS；两者都无则全量。
PARENTS_RAW=""
if (( ${#PARENTS_CLI[@]} > 0 )); then
  PARENTS_RAW="$(IFS=,; printf '%s' "${PARENTS_CLI[*]}")"
  [[ -n "$PARENTS_RAW" ]] || die "--parents 不能为空；表示全量请用 --parents all"
else
  PARENTS_RAW="${CD3_REFINE_PARENTS:-}"
fi
if [[ -n "$PARENTS_RAW" ]]; then
  PARENTS_ARG="$(python3 - "$ROOT/scripts" "$PARENTS_RAW" <<'PY'
import sys
sys.path.insert(0, sys.argv[1])
import refine_paths as rp
print(",".join(rp.normalize_parent_tokens(sys.argv[2])))
PY
)" || die "父本过滤参数解析失败：$PARENTS_RAW"
else
  PARENTS_ARG=""
fi
if [[ -n "$PARENTS_ARG" ]]; then
  export CD3_REFINE_PARENTS="$PARENTS_ARG"
  log "父本过滤：$PARENTS_ARG（generate/eval 及下游只处理这些父本；prep/check 仍在命中 arm 内校验完整父本池）"
else
  unset CD3_REFINE_PARENTS
fi

if [[ "$CMD" == "overall" && ( -n "$GPUS_ARG" || -n "$NJOBS_ARG" || -n "$ONLY_JOB" ) ]]; then
  die "overall 不接受 --gpus/--njobs/--only-job（只做跨 arm 汇总，不占 GPU）"
fi
if [[ "$CMD" == "full" && -n "$ONLY_JOB" ]]; then
  die "full 不接受 --only-job；请对单个 arm 使用 eval --only-job"
fi

# 过滤参数（用于自动发现列表与 overall）
FILTER_ARGS=()
[[ "$MODE" != "all" ]] && FILTER_ARGS+=(--mode "$MODE")
[[ "$FRAMEWORK" != "all" ]] && FILTER_ARGS+=(--framework "$FRAMEWORK")
[[ "$ARM" != "all" ]] && FILTER_ARGS+=(--arm "$ARM")

# 自动发现匹配的 arm（mode<TAB>framework<TAB>arm）
PAIRS=()
PAIR_PARENTS=()
_pairs_file="$(mktemp)"
if [[ -n "$PARENTS_ARG" ]]; then
  # 多 arm 展开时每个子调用只接收自己 arm 内的父本，避免把其它 arm 的父本标识带过去。
  if ! python3 "$ROOT/scripts/refine_paths.py" --plan "$PLAN" --list-arm-parents "${FILTER_ARGS[@]}" > "$_pairs_file"; then
    rm -f "$_pairs_file"
    die "arm 自动发现失败（见上方 refine_paths.py 输出）"
  fi
  while IFS=$'\t' read -r _pm _pf _pa _pp; do
    [[ -n "${_pm:-}" ]] || continue
    PAIRS+=("${_pm}"$'\t'"${_pf}"$'\t'"${_pa}")
    PAIR_PARENTS+=("${_pp:-}")
  done < "$_pairs_file"
else
  if ! python3 "$ROOT/scripts/refine_paths.py" --plan "$PLAN" --list-arms "${FILTER_ARGS[@]}" > "$_pairs_file"; then
    rm -f "$_pairs_file"
    die "arm 自动发现失败（见上方 refine_paths.py 输出）"
  fi
  mapfile -t PAIRS < "$_pairs_file"
fi
rm -f "$_pairs_file"
if [[ -n "$PARENTS_ARG" ]] && (( ${#PAIRS[@]} > 0 )); then
  (( ${#PAIR_PARENTS[@]} == ${#PAIRS[@]} )) \
    || die "父本过滤解析异常：arm 数 ${#PAIRS[@]} 与父本映射数 ${#PAIR_PARENTS[@]} 不一致"
  for _pp in "${PAIR_PARENTS[@]}"; do
    [[ -n "$_pp" ]] || die "父本过滤解析异常：存在未映射父本的 arm"
  done
fi

_arm_parents_for_index() {  # $1 = PAIRS 下标；仅在有父本过滤时返回该 arm 的父本 ID 列表
  local idx="$1"
  if (( ${#PAIR_PARENTS[@]} > idx )); then
    printf '%s' "${PAIR_PARENTS[$idx]}"
  fi
}

# 不完整候选（缺宽表/manifest）不会被静默漏掉：先给出 WARN，再只遍历完整 arm
_incomplete="$(python3 "$ROOT/scripts/refine_paths.py" --plan "$PLAN" --list-incomplete "${FILTER_ARGS[@]}" 2>/dev/null || true)"
if [[ -n "$_incomplete" ]]; then
  while IFS=$'\t' read -r _im _if _ia _imiss; do
    [[ -n "${_im:-}" ]] || continue
    printf 'WARN: 不完整候选 arm %s/%s/%s 被跳过（缺 %s）；详见 refine_paths.py --list-incomplete\n' \
      "$_im" "$_if" "$_ia" "$_imiss" >&2
  done <<< "$_incomplete"
fi
(( ${#PAIRS[@]} > 0 )) || die "没有匹配的完整 arm（mode=$MODE framework=$FRAMEWORK arm=$ARM parents=${PARENTS_ARG:-all}）；用 refine_paths.py --list-arms / --list-incomplete 查看"

# 跨 arm 汇总：脚本内部处理全部匹配 arm
if [[ "$CMD" == "overall" ]]; then
  python3 "$ROOT/scripts/write_overall_summary.py" --plan "$PLAN" "${FILTER_ARGS[@]}" "${ARGS[@]}"
  exit 0
fi

# full：全部匹配 arm 的 all + overall
if [[ "$CMD" == "full" ]]; then
  _failed_arms=()
  for _idx in "${!PAIRS[@]}"; do
    _pair="${PAIRS[$_idx]}"
    IFS=$'\t' read -r _m _f _a <<< "$_pair"
    _cmd=("$SELF" all --mode "$_m" --framework "$_f" --arm "$_a")
    [[ -n "$GPUS_ARG" ]] && _cmd+=(--gpus "$GPUS_ARG")
    [[ -n "$NJOBS_ARG" ]] && _cmd+=(--njobs "$NJOBS_ARG")
    if [[ -n "$PARENTS_ARG" ]]; then
      _cmd+=(--parents "$(_arm_parents_for_index "$_idx")")
    fi
    _cmd+=("${ARGS[@]}")
    if ! "${_cmd[@]}"; then
      _failed_arms+=("$_m/$_f/$_a")
    fi
  done
  _overall_rc=0
  python3 "$ROOT/scripts/write_overall_summary.py" --plan "$PLAN" "${FILTER_ARGS[@]}" "${ARGS[@]}" \
    || _overall_rc=$?
  if (( ${#_failed_arms[@]} > 0 )); then
    die "以下 arm 的 all 失败（其余已完成；overall 退出码=${_overall_rc}）：${_failed_arms[*]}"
  fi
  exit "$_overall_rc"
fi

# 多 arm 展开：逐 arm 重新调用自身（单 arm 时继续往下）
if (( ${#PAIRS[@]} > 1 )); then
  _failed_arms=()
  for _idx in "${!PAIRS[@]}"; do
    _pair="${PAIRS[$_idx]}"
    IFS=$'\t' read -r _m _f _a <<< "$_pair"
    _cmd=("$SELF" "$CMD" --mode "$_m" --framework "$_f" --arm "$_a")
    [[ -n "$GPUS_ARG" ]] && _cmd+=(--gpus "$GPUS_ARG")
    [[ -n "$NJOBS_ARG" ]] && _cmd+=(--njobs "$NJOBS_ARG")
    [[ -n "$ONLY_JOB" ]] && _cmd+=(--only-job "$ONLY_JOB")
    if [[ -n "$PARENTS_ARG" ]]; then
      _cmd+=(--parents "$(_arm_parents_for_index "$_idx")")
    fi
    _cmd+=("${ARGS[@]}")
    if ! "${_cmd[@]}"; then
      _failed_arms+=("$_m/$_f/$_a")
    fi
  done
  if (( ${#_failed_arms[@]} > 0 )); then
    die "以下 arm 执行失败（其余已完成）：${_failed_arms[*]}"
  fi
  exit 0
fi
IFS=$'\t' read -r MODE FRAMEWORK ARM <<< "${PAIRS[0]}"

# --------------------------------------------------------------------------- #
# 环境
# --------------------------------------------------------------------------- #
[[ -r "$ENV_FILE" ]] || die "缺少环境脚本：$ENV_FILE"
# shellcheck disable=SC1090
source "$ENV_FILE" >/dev/null 2>&1 || die "环境激活失败：$ENV_FILE"
export PYTHONUNBUFFERED=1
export CLUSTER="${CLUSTER:-local}"
# 多个分片各自 spawn 自己的 AF3 daemon；继承来的 template 会让它们共用同一 socket。
unset AF3_LAUNCHER_SOCKET_TEMPLATE AF3_DAEMON_RANK

RFD4_ROOT="${RFD4_PROJECT_ROOT:-/data1/lxg/RFD4-Proteina}"
[[ -d "$RFD4_ROOT" ]] || die "RFD4 项目目录不存在：$RFD4_ROOT"
command -v rfd4-generate >/dev/null || die 'rfd4-generate 不在 PATH 中'
command -v rfd4-evaluate >/dev/null || die 'rfd4-evaluate 不在 PATH 中'
command -v python >/dev/null || die 'python 不在 PATH 中'

cd "$RFD4_ROOT"

# --------------------------------------------------------------------------- #
# 通用函数
# --------------------------------------------------------------------------- #
require_af3() {
  [[ -n "${AF3_IMAGE:-}" && -f "${AF3_IMAGE:-}" ]] \
    || die "AF3 运行镜像缺失：AF3_IMAGE=${AF3_IMAGE:-<未设置>}（检查 RFD4-Proteina/.env.local）"
  if [[ ! -f "${AF3_MODEL_DIR:-}/af3.bin" && ! -f "${AF3_MODEL_DIR:-}/af3.bin.zst" ]]; then
    die "AF3 权重缺失：${AF3_MODEL_DIR:-<未设置>}/af3.bin(.zst)"
  fi
}

require_ckpt() {
  [[ -n "${CKPT_BUNDLE:-}" ]] || die "模型 bundle 路径未解析（CKPT_BUNDLE；检查 plan.generate.ckpt_bundle）"
  if [[ ! -f "$CKPT_BUNDLE/config.json" || ! -f "$CKPT_BUNDLE/model.safetensors" ]]; then
    die "生成模型 bundle 不完整或不可读：$CKPT_BUNDLE（需 config.json + model.safetensors；可用 CD3_HF_CKPT_PATH 覆盖）"
  fi
}

load_paths() {  # $1 = prod|smoke
  local scope="${1:-prod}"
  local shell_out
  if ! shell_out="$(python3 "$ROOT/scripts/refine_paths.py" --plan "$PLAN" --mode "$MODE" \
            --framework "$FRAMEWORK" --arm "$ARM" --scope "$scope" --shell)"; then
    die "路径/计划解析失败（refine_paths.py --shell，mode=$MODE framework=$FRAMEWORK arm=$ARM）"
  fi
  eval "$shell_out"
  # GPU 子集 / 分片覆盖
  if [[ -n "${GPUS_ARG:-}" ]]; then
    [[ "$GPUS_ARG" =~ ^[0-9]+(,[0-9]+)*$ ]] || die "--gpus 需逗号分隔的非负整数：$GPUS_ARG"
    local dup
    dup="$(tr ',' '\n' <<< "$GPUS_ARG" | sort | uniq -d)"
    [[ -z "$dup" ]] || die "--gpus 含重复编号：$dup"
    GPUS="$GPUS_ARG"
  fi
  IFS=',' read -r -a GPU_ARR <<< "$GPUS"
  (( ${#GPU_ARR[@]} > 0 )) || die "GPUS 为空"
  local n_avail="${#GPU_ARR[@]}"
  if [[ -n "${GPUS_ARG:-}" && -z "${NJOBS_ARG:-}" ]]; then
    NJOBS="$n_avail"
  fi
  if [[ -n "${NJOBS_ARG:-}" ]]; then
    [[ "$NJOBS_ARG" =~ ^[1-9][0-9]*$ ]] || die "--njobs 需正整数：$NJOBS_ARG"
    NJOBS="$NJOBS_ARG"
  fi
  [[ "$NJOBS" =~ ^[1-9][0-9]*$ ]] || die "NJOBS=$NJOBS 非法"
  (( NJOBS <= n_avail )) || die "NJOBS=$NJOBS > 可用 GPU 数 $n_avail（GPUS=$GPUS）"
  if (( GEN_CONCURRENCY > n_avail )); then GEN_CONCURRENCY="$n_avail"; fi
  if (( GEN_CONCURRENCY < 1 )); then GEN_CONCURRENCY=1; fi
  SMOKE_GPU="${GPU_ARR[0]}"
  export CUDA_VISIBLE_DEVICES="$GPUS"
  export CUDA_DEVICE_ORDER=PCI_BUS_ID
  mkdir -p "$LOG_ROOT" "$REPORT"
}

gpu_guard() {  # 参数：本命令实际会用到的 GPU 编号；未传则跳过
  local -a check_gpus=("$@")
  (( ${#check_gpus[@]} > 0 )) || return 0
  local wait_s="${GPU_WAIT_SECONDS:-90}"
  local deadline=$(( $(date +%s) + wait_s ))
  local gpu used busy
  while true; do
    busy=""
    for gpu in "${check_gpus[@]}"; do
      used="$(nvidia-smi -i "$gpu" --query-gpu=memory.used --format=csv,noheader,nounits | tr -d ' ')"
      [[ -n "$used" ]] || die "读不到 GPU $gpu 的显存占用"
      (( used <= 1024 )) || busy="$busy gpu$gpu=${used}MiB"
    done
    [[ -z "$busy" ]] && return 0
    if (( $(date +%s) >= deadline )); then
      die "GPU 仍被占用（$busy），等待 ${wait_s}s 后拒绝启动"
    fi
    sleep 5
  done
}

disk_guard() {
  local free_g
  free_g="$(df -Pk "$ROOT" | awk 'NR==2{printf "%d", $4/1048576}')"
  (( free_g >= MIN_FREE_GIB )) || die "项目所在分区可用 ${free_g} GiB < ${MIN_FREE_GIB} GiB"
}

# 防止两个驱动同时写同一 arm 的 out_dir；锁放在 arm 根，prod/smoke 共用
LOCK_HELD=0
acquire_lock() {
  if [[ "$LOCK_HELD" == 1 ]]; then return 0; fi
  mkdir -p "$ARM_ROOT"
  exec 9>"$ARM_ROOT/.run_refine.lock"
  flock -n 9 || die "另一个 run_refine.sh 正在运行（$ARM_ROOT/.run_refine.lock）"
  LOCK_HELD=1
}

count_generated() {  # $1 = out_dir
  find "$1/inference_samples" -maxdepth 2 -name '*_generated.cif' -type f 2>/dev/null | wc -l
}

csv_rows() {  # $1 = csv path（字段内换行安全）
  python3 - "$1" <<'PY'
import csv, pathlib, sys
p = pathlib.Path(sys.argv[1])
if not p.is_file() or p.stat().st_size == 0:
    print(0)
else:
    with p.open(newline="", encoding="utf-8") as fh:
        print(max(0, sum(1 for _ in csv.DictReader(fh))))
PY
}

job_csv() {  # $1 = job id；兼容 p6000 的 evaluation_metrics/individual_job_results/
  local i="$1" p
  for p in "$METRICS/per_example_metrics_job${i}.csv" \
           "$METRICS/individual_job_results/per_example_metrics_job${i}.csv"; do
    if [[ -f "$p" ]]; then printf '%s\n' "$p"; return 0; fi
  done
  printf '%s\n' "$METRICS/per_example_metrics_job${i}.csv"
}

# 记录/读取 eval 实际使用的 gen_njobs：避免 aggregate/status 与 eval 分片数不一致
EVAL_STATE_MISMATCH=0
apply_eval_state() {
  local state="$LOG_ROOT/eval_gen_njobs.txt" sn
  [[ -f "$state" ]] || return 0
  sn="$(tr -d '[:space:]' < "$state")"
  [[ "$sn" =~ ^[1-9][0-9]*$ ]] || die "eval 分片状态文件非法：$state（内容=$sn）"
  if [[ -z "${NJOBS_ARG:-}" && -z "${GPUS_ARG:-}" ]]; then
    if (( sn != NJOBS )); then
      log "使用上次 eval 记录的 gen_njobs=$sn（plan 默认 $NJOBS）"
    fi
    NJOBS="$sn"
    (( NJOBS <= ${#GPU_ARR[@]} )) \
      || die "上次 eval 分片数 $NJOBS > 当前可用 GPU 数 ${#GPU_ARR[@]}；请用 --gpus 提供足够 GPU"
  elif (( sn != NJOBS )); then
    log "WARN: 显式分片数 $NJOBS 与上次 eval 记录 $sn 不一致；若未按 $NJOBS 重跑全部 eval，分片合计可能不匹配"
    EVAL_STATE_MISMATCH=1
  fi
}

# 分片数变化后，把超出当前 NJOBS 的旧 job CSV 归档，避免 aggregate_metrics 混入旧分片
archive_stale_eval_jobs() {
  local p base idx sub dest stamp
  stamp="$(date +%Y%m%d_%H%M%S)"
  for p in "$METRICS"/per_example_metrics_job*.csv \
           "$METRICS"/individual_job_results/per_example_metrics_job*.csv; do
    [[ -f "$p" ]] || continue
    base="$(basename "$p")"
    idx="${base#per_example_metrics_job}"
    idx="${idx%.csv}"
    [[ "$idx" =~ ^[0-9]+$ ]] || continue
    if (( idx >= NJOBS )); then
      sub="root"
      [[ "$p" == *"/individual_job_results/"* ]] && sub="individual_job_results"
      dest="$LOG_ROOT/stale_eval_jobs/$stamp/$sub"
      mkdir -p "$dest"
      mv "$p" "$dest/"
      log "归档旧评估分片（NJOBS=$NJOBS）：$p → $dest/"
    fi
  done
}

# 切换 --parents 子集或重跑整批 eval 时，旧评估 CSV 可能和新 job CSV 混在一起
# （aggregate_metrics 会把 root 与 individual_job_results 下所有 job CSV 合并）。
# 在真正重跑前把旧 CSV 归档到 _logs/stale_eval_results/<ts>/，保证聚合只看到本轮结果。
archive_eval_metrics() {  # $1 = all | job；job 时 $2 = 分片号
  local scope="$1" job="${2:-}" stamp dest p sub n=0
  [[ -d "$METRICS" ]] || return 0
  local -a files=()
  if [[ "$scope" == "all" ]]; then
    while IFS= read -r -d '' p; do
      files+=("$p")
    done < <(find "$METRICS" -maxdepth 2 -type f \( \
      -name 'per_example_metrics*.csv' -o -name 'aggregated_metrics*.csv' \
      -o -name 'per_task_metrics*.csv' -o -name 'sequence_probability_errors*.csv' \
      \) -print0)
  else
    for p in "$METRICS/per_example_metrics_job${job}.csv" \
             "$METRICS/individual_job_results/per_example_metrics_job${job}.csv" \
             "$METRICS/per_example_metrics.csv" \
             "$METRICS/aggregated_metrics.csv" \
             "$METRICS/per_task_metrics.csv" \
             "$METRICS/sequence_probability_errors.csv"; do
      if [[ -f "$p" ]]; then files+=("$p"); fi
    done
  fi
  (( ${#files[@]} > 0 )) || return 0
  stamp="$(date +%Y%m%d_%H%M%S)"
  dest="$LOG_ROOT/stale_eval_results/$stamp"
  for p in "${files[@]}"; do
    sub="${p#"$METRICS"/}"
    mkdir -p "$dest/$(dirname "$sub")"
    mv "$p" "$dest/$sub"
    n=$((n + 1))
  done
  log "归档旧评估指标（scope=$scope${job:+ job=$job}）：$n 个文件 → $dest"
}

# --------------------------------------------------------------------------- #
# 单个生成任务
# --------------------------------------------------------------------------- #
run_gen_task() {
  local gpu="$1" design_id="$2" ftag="$3" fraction="$4" seed="$5" \
        input="$6" outdir="$7" reps="$8" bs="$9"
  local logf="$LOG_ROOT/gen/${design_id}__${ftag}.log"
  local st="$LOG_ROOT/run_status/${design_id}__${ftag}.tsv"
  local t0 t1 rc=0 n
  mkdir -p "$LOG_ROOT/gen" "$LOG_ROOT/run_status" "$outdir"
  t0="$(date +%s)"
  CUDA_VISIBLE_DEVICES="$gpu" CUDA_DEVICE_ORDER=PCI_BUS_ID \
    rfd4-generate \
      "inputs=$input" \
      "num_replicates=$reps" "batch_size=$bs" "seed=$seed" \
      "out_dir=$outdir" \
      "${GEN_OVERRIDES[@]}" \
      "++generation.args.partial_trajectory_fraction_steps=$fraction" \
      "hydra.run.dir=$outdir/hydra" \
      > "$logf" 2>&1 || rc=$?
  t1="$(date +%s)"
  n="$(count_generated "$outdir")"
  printf 'task\tstarted\tfinished\texit_code\telapsed_seconds\tcif_count\tgpu\tseed\tfraction\tlog\n' > "$st"
  printf '%s__%s\t%s\t%s\t%d\t%d\t%d\t%s\t%s\t%s\t%s\n' \
    "$design_id" "$ftag" "$(date -Is -d "@$t0")" "$(date -Is -d "@$t1")" \
    "$rc" "$((t1 - t0))" "$n" "$gpu" "$seed" "$fraction" "$logf" >> "$st"
  return 0
}

# --------------------------------------------------------------------------- #
# prep
# --------------------------------------------------------------------------- #
cmd_prep() {
  # 先选父本，再加载路径：这样 plan 调整（例如 k/require）后，旧 parents.tsv
  # 不会在 refine_paths --shell 阶段提前触发 validate_parent_count 而阻塞重选。
  ARM_ROOT="$ROOT/$MODE/$FRAMEWORK/$ARM"
  acquire_lock
  if [[ -n "$PARENTS_ARG" ]]; then
    log "prep 仍准备命中 arm 的完整父本池；父本过滤只限制本次 generate/eval 及下游目标"
  fi
  log "prep $MODE/$FRAMEWORK/$ARM：select_parents"
  python3 "$ROOT/scripts/select_parents.py" --plan "$PLAN" --mode "$MODE" --framework "$FRAMEWORK" --arm "$ARM"
  load_paths prod
  log "prep $MODE/$FRAMEWORK/$ARM：check_parents(G0) → build_refine_inputs"
  python "$ROOT/scripts/check_parents.py" --plan "$PLAN" --mode "$MODE" --framework "$FRAMEWORK" --arm "$ARM"
  python3 "$ROOT/scripts/build_refine_inputs.py" --plan "$PLAN" --mode "$MODE" --framework "$FRAMEWORK" --arm "$ARM"
  log "prep 完成：$MODE/$FRAMEWORK/$ARM"
}

# --------------------------------------------------------------------------- #
# check
# --------------------------------------------------------------------------- #
cmd_check() {
  load_paths prod
  [[ -f "$PARENTS_TSV" ]] || die "缺少 $PARENTS_TSV：先运行 bash scripts/run_refine.sh prep --mode $MODE --framework $FRAMEWORK --arm $ARM"
  log "1/6 refine_paths --check"
  python3 "$ROOT/scripts/refine_paths.py" --plan "$PLAN" --mode "$MODE" --framework "$FRAMEWORK" --arm "$ARM" --check

  log "2/6 select_parents --check（字段级幂等）"
  python3 "$ROOT/scripts/select_parents.py" --plan "$PLAN" --mode "$MODE" --framework "$FRAMEWORK" --arm "$ARM" --check

  log "3/6 check_parents（G0 CIF 注解/几何校验）"
  python "$ROOT/scripts/check_parents.py" --plan "$PLAN" --mode "$MODE" --framework "$FRAMEWORK" --arm "$ARM"

  log "4/6 build_refine_inputs --check（每档父本软链）"
  python3 "$ROOT/scripts/build_refine_inputs.py" --plan "$PLAN" --mode "$MODE" --framework "$FRAMEWORK" --arm "$ARM" --check

  log "5/6 Hydra resolved 断言（generation，零 GPU）"
  require_ckpt
  local rdir="$LOG_ROOT/gen/_resolved"
  rm -rf "$rdir"; mkdir -p "$rdir"
  local n=0
  local n_expected_tasks=$(( EXPECTED / REPLICATES ))
  while IFS=$'\t' read -r design_id ftag fraction seed input outdir reps bs; do
    local y="$rdir/${design_id}__${ftag}.yaml"
    CUDA_VISIBLE_DEVICES='' rfd4-generate \
      "inputs=$input" "num_replicates=$reps" "batch_size=$bs" "seed=$seed" \
      "out_dir=$outdir" "${GEN_OVERRIDES[@]}" \
      "++generation.args.partial_trajectory_fraction_steps=$fraction" \
      "hydra.run.dir=$outdir/hydra" \
      --cfg job --resolve > "$y" 2> "$rdir/${design_id}__${ftag}.err" \
      || { tail -15 "$rdir/${design_id}__${ftag}.err" >&2
           die "--cfg job --resolve 失败：${design_id}__${ftag}"; }
    python3 - "$y" "$design_id" "$ftag" "$fraction" "$seed" "$outdir" "$reps" "$bs" "$NSTEPS" "$input" "$CKPT_BUNDLE" <<'PY'
import sys, yaml, pathlib
(y, design_id, ftag, fraction, seed, outdir, reps, bs, nsteps, inputs, ckpt_bundle) = sys.argv[1:]
cfg = yaml.safe_load(pathlib.Path(y).read_text(encoding="utf-8"))
fails, notes = [], []

def as_int(value, default=-1):
    return default if value is None or value == "" else int(value)

def check(cond, msg):
    (notes.append(msg) if cond else fails.append(msg))

g = cfg.get("generation") or {}
args = g.get("args") or {}
ds = g.get("dataset") or {}

check(float(args.get("partial_trajectory_fraction_steps") or -1) == float(fraction),
      f"partial_trajectory_fraction_steps={args.get('partial_trajectory_fraction_steps')} (期望 {fraction})")
check(args.get("partial_t_backbone") is None, "partial_t_backbone=null")
check(args.get("partial_t_latent") is None, "partial_t_latent=null")
check(args.get("couple_partial_t") is False, "couple_partial_t=false")
check(as_int(args.get("nsteps")) == int(nsteps), f"nsteps={args.get('nsteps')} (期望 {nsteps})")
check(ds.get("sampling_transforms") is None, "generation.dataset.sampling_transforms=null")
check(cfg.get("compress_outputs") is False, "compress_outputs=false")
check(cfg.get("delete_failing_pre_oracle") is False, "delete_failing_pre_oracle=false")
check(cfg.get("save_chain_of_interest") is True, "save_chain_of_interest=true")
check(cfg.get("prevalidate_inputs") is True, "prevalidate_inputs=true")
check(as_int(cfg.get("num_workers")) == 0, "num_workers=0")
check(cfg.get("compile_lengths") is None, "compile_lengths=null")
check("metrics" not in cfg, "顶层 metrics 已移除（~metrics）")
check(list(cfg.get("metrics_tags") or []) == [], f"metrics_tags=[] (实为 {cfg.get('metrics_tags')})")
check(as_int(cfg.get("num_replicates")) == int(reps), f"num_replicates={reps}")
check(as_int(cfg.get("batch_size")) == int(bs), f"batch_size={bs}")
check(as_int(cfg.get("seed")) == int(seed), f"seed={seed}")
check(str(cfg.get("out_dir")) == outdir, f"out_dir={outdir}")
check(str(cfg.get("inputs")) == inputs, f"inputs={inputs}")
check(str(cfg.get("hf_ckpt_path") or "") == ckpt_bundle,
      f"hf_ckpt_path={cfg.get('hf_ckpt_path')} (期望 {ckpt_bundle})")
check(cfg.get("job_id") in (None, "None"), "job_id 未设置（生成侧不用分片）")
check(as_int(cfg.get("gen_njobs"), 1) == 1, "gen_njobs=1（生成侧不分片）")

if fails:
    print(f"FAILED {design_id}__{ftag}")
    for f in fails:
        print("   -", f)
    raise SystemExit(1)
print(f"  OK {design_id}__{ftag} frac={fraction} seed={seed} reps={reps} ({len(notes)} 项断言)")
PY
    n=$((n + 1))
  done < <(python3 "$ROOT/scripts/refine_paths.py" --plan "$PLAN" --mode "$MODE" --framework "$FRAMEWORK" --arm "$ARM" --tasks)

  (( n == n_expected_tasks )) || die "resolved 断言任务数 $n != $n_expected_tasks（EXPECTED/REPLICATES=$EXPECTED/$REPLICATES）"
  log "5/6 生成侧 resolved 断言通过：$n 个任务"

  log "6/6 Hydra resolved 断言（evaluation，零 GPU）"
  require_af3
  local eres="$REPORT/resolved_evaluate.yaml"
  CUDA_VISIBLE_DEVICES='' rfd4-evaluate \
    "inputs=$EVAL_FARM" "out_dir=$OUT" "metrics_tags=$TAGS" \
    "${EVAL_OVERRIDES[@]}" "${EVAL_FLAGS[@]}" \
    "job_id=0" "gen_njobs=$NJOBS" "hydra.run.dir=$OUT/hydra/job0" \
    --cfg job --resolve > "$eres" 2> "$LOG_ROOT/check_eval_${MODE}_${ARM}.err" \
    || { tail -20 "$LOG_ROOT/check_eval_${MODE}_${ARM}.err" >&2; die "evaluation --cfg job --resolve 失败"; }

  python3 - "$eres" <<'PY'
import re, sys, pathlib
resolved = pathlib.Path(sys.argv[1])
text = resolved.read_text(encoding="utf-8", errors="replace")
fails = []

def need(cond, msg):
    print(f"  {'OK  ' if cond else 'FAIL'} {msg}")
    if not cond:
        fails.append(msg)

# 1) 严格 AF3：oracle_ppi=af3_ppi、oracle_apo=af3_apo，且不得混入 of3
need("oracle_name: af3_ppi" in text, "oracle_ppi.oracle_name = af3_ppi")
need("oracle_name: af3_apo" in text, "oracle_apo.oracle_name = af3_apo")
need("oracle_name: of3" not in text, "未混入 of3 oracle")

# 2) 标签与禁用项
tags = re.search(r"^metrics_tags:\s*\n((?:\s*-\s+\S+\n)+)", text, re.M)
tag_list = re.findall(r"-\s+(\S+)", tags.group(1)) if tags else []
need(len(tag_list) == 9, f"metrics_tags 解析出 {len(tag_list)} 个标签（预期 9）")
for bad in ("unconditional_refolding", "motif_scaffold_refolding", "sm_binder_refolding",
            "ame_refolding", "disco_refolding", "dna_refolding", "developability"):
    need(bad not in tag_list, f"标签不含 {bad}")
for must in ("design", "antibody", "ppi_refolding", "apo_refolding"):
    need(must in tag_list, f"标签含 {must}")

# 3) pre_oracle_filters 必须被移除、delete_failing 必须 false
need("pre_oracle_filters" not in text, "pre_oracle_filters 已移除")
need(re.search(r"delete_failing_pre_oracle:\s*false", text) is not None,
     "delete_failing_pre_oracle = false")

# 4) p6000 协议：无 msa_dir、无 cdr torsion、使用 all_inline_metrics
need("msa_dir" not in text, "未传 msa_dir（p6000 evaluate.yaml 无该键）")
need("cdr_torsion" not in text, "未启用 CDR torsion（p6000 无参考数据）")
need("inline_metrics:" in text, "metrics.inline_metrics 已配置")

if fails:
    print("\nFAILED:")
    for f in fails:
        print("  -", f)
    raise SystemExit(1)
print("  OK evaluation resolved 断言全部通过")
PY

  disk_guard
  log "check PASS：$MODE/$FRAMEWORK/$ARM（零 GPU 校验；/data1 磁盘门禁通过）"
}

# --------------------------------------------------------------------------- #
# smoke
# --------------------------------------------------------------------------- #
cmd_smoke() {
  load_paths smoke
  require_af3
  require_ckpt
  acquire_lock
  gpu_guard "$SMOKE_GPU"
  disk_guard
  [[ -f "$PARENTS_TSV" ]] || die "缺少 $PARENTS_TSV：先运行 prep"
  local smoke_root="$SMOKE_ROOT"
  rm -rf "$smoke_root"
  mkdir -p "$smoke_root/refine_inputs/$SMOKE_FTAG" "$smoke_root/refine_output" \
           "$smoke_root/reports" "$smoke_root/_logs/gen" "$smoke_root/_logs/eval"

  local parent_cif
  parent_cif="$(python3 - "$PARENTS_TSV" "$SMOKE_PARENT" <<'PY'
import csv, sys
rows = list(csv.DictReader(open(sys.argv[1], newline="", encoding="utf-8"), delimiter="\t"))
row = next((r for r in rows if r["design_id"] == sys.argv[2]), None)
print(row["cif_path"] if row else "")
PY
)"
  [[ -n "$parent_cif" && -r "$parent_cif" ]] || die "冒烟父本 CIF 不可读：$parent_cif（设计 $SMOKE_PARENT）"
  local smoke_in="$smoke_root/refine_inputs/$SMOKE_FTAG/${SMOKE_PARENT}__${SMOKE_FTAG}.cif"
  ln -sfn "$parent_cif" "$smoke_in"

  local design_id ftag fraction seed input outdir reps bs
  local task_line
  task_line="$(python3 "$ROOT/scripts/refine_paths.py" --plan "$PLAN" --mode "$MODE" \
    --framework "$FRAMEWORK" --arm "$ARM" --scope smoke --tasks)" \
    || die "无法解析 smoke 任务（check refine_paths --scope smoke --tasks）"
  [[ -n "$task_line" ]] || die "smoke 任务清单为空"
  IFS=$'\t' read -r design_id ftag fraction seed input outdir reps bs <<< "$task_line"
  [[ "$design_id" == "$SMOKE_PARENT" ]] || die "smoke 任务父本 $design_id != SMOKE_PARENT $SMOKE_PARENT"

  log "smoke 生成：$MODE/$FRAMEWORK/$ARM / $design_id / $ftag / ${reps} 复制品 / GPU $SMOKE_GPU"
  local t0 t1 g1
  t0="$(date +%s)"
  CUDA_VISIBLE_DEVICES="$SMOKE_GPU" CUDA_DEVICE_ORDER=PCI_BUS_ID \
    rfd4-generate \
      "inputs=$smoke_in" "num_replicates=$reps" "batch_size=$bs" "seed=$seed" \
      "out_dir=$outdir" "${GEN_OVERRIDES[@]}" \
      "++generation.args.partial_trajectory_fraction_steps=$fraction" \
      "hydra.run.dir=$outdir/hydra" \
      > "$LOG_ROOT/gen/smoke_${design_id}__${ftag}.log" 2>&1 \
    || { tail -20 "$LOG_ROOT/gen/smoke_${design_id}__${ftag}.log" >&2; die "冒烟生成失败"; }
  t1="$(date +%s)"
  g1=$((t1 - t0))
  log "smoke 生成完成 ${g1}s（$(count_generated "$outdir") 个子代）"

  log "G1 gate 1-4：结构门禁"
  python "$ROOT/scripts/check_parents.py" --plan "$PLAN" --mode "$MODE" \
    --framework "$FRAMEWORK" --arm "$ARM" --smoke-gates

  log "smoke collect"
  python3 "$ROOT/scripts/collect_offspring.py" --plan "$PLAN" --mode "$MODE" \
    --framework "$FRAMEWORK" --arm "$ARM" --scope smoke

  log "smoke 评估（1 分片，GPU $SMOKE_GPU，${SMOKE_REPLICATES} 行）"
  local elog="$LOG_ROOT/eval/smoke_job0.log"
  local e0 e1 eval_wall
  mkdir -p "$OUT"
  e0="$(date +%s)"
  CUDA_VISIBLE_DEVICES="$SMOKE_GPU" CUDA_DEVICE_ORDER=PCI_BUS_ID \
    rfd4-evaluate \
      "inputs=$EVAL_FARM" "out_dir=$OUT" "metrics_tags=$TAGS" \
      "${EVAL_OVERRIDES[@]}" "${EVAL_FLAGS[@]}" \
      "job_id=0" "gen_njobs=1" "hydra.run.dir=$OUT/hydra/job0" \
      > "$elog" 2>&1 \
    || { tail -30 "$elog" >&2; die "冒烟评估失败"; }
  e1="$(date +%s)"
  eval_wall=$((e1 - e0))

  log "smoke aggregate"
  python3 -m rfproteina.inference_utils.aggregate_metrics "$METRICS" "${AGG_ARGS[@]}" \
    || { tail -20 "$elog" >&2; die "冒烟聚合失败"; }

  local rows
  rows="$(csv_rows "$METRICS/per_example_metrics.csv")"
  (( rows == SMOKE_REPLICATES )) || die "冒烟评估行数 $rows != $SMOKE_REPLICATES"
  python3 "$ROOT/scripts/audit_children.py" --plan "$PLAN" --mode "$MODE" \
    --framework "$FRAMEWORK" --arm "$ARM" --scope smoke \
    --csv "$METRICS/per_example_metrics.csv" --expected "$SMOKE_REPLICATES" \
    || die "冒烟评估审计失败"

  log "smoke compare"
  python3 "$ROOT/scripts/compare_offspring.py" --plan "$PLAN" --mode "$MODE" \
    --framework "$FRAMEWORK" --arm "$ARM" --scope smoke

  local rc=0
  python3 - "$REPORT/smoke_gates.json" "$rows" "$SMOKE_REPLICATES" \
           "$REPORT/offspring_vs_parent.csv" "$g1" "$eval_wall" \
           "$EXPECTED" "$REPLICATES" "$STARTUP_SECONDS" "$ALARM_AT" "$TOTAL_CAP" \
           "$NJOBS" "$elog" <<'PY' || rc=$?
import csv, json, math, pathlib, re, statistics, sys
(gates_path, rows, expected, cmp_csv, gen_wall, eval_wall,
 total_expected, replicates, startup, alarm, cap, n_shards, eval_log) = sys.argv[1:]
gates = json.loads(pathlib.Path(gates_path).read_text(encoding="utf-8"))
rows, expected = int(rows), int(expected)
gen_wall, eval_wall = int(gen_wall), int(eval_wall)
total_expected, replicates, startup = int(total_expected), int(replicates), int(startup)
alarm, cap = float(alarm), float(cap)
n_shards = max(1, int(n_shards))

cmp_rows = list(csv.DictReader(pathlib.Path(cmp_csv).open(newline="", encoding="utf-8")))
nan_parent = sum(1 for r in cmp_rows if not r.get("parent_id") or r["parent_id"].lower() == "nan")

gates["gates"]["gate5_eval_rows"] = {
    "ok": rows == expected, "rows": rows, "expected": expected,
    "note": "audit_children.py 已校验 chain_of_interest/all_metrics_present/列基线/AF3 路径",
}
gates["gates"]["gate6_compare"] = {
    "ok": len(cmp_rows) == expected and nan_parent == 0,
    "rows": len(cmp_rows), "parent_nan": nan_parent,
}
gates["status"] = "PASS" if all(g["ok"] for g in gates["gates"].values()) else "FAIL"

TS_RE = re.compile(r"^\[(\d{4}-\d{2}-\d{2}) (\d{2}):(\d{2}):(\d{2}),(\d{3})\]")

def _secs(line: str):
    m = TS_RE.match(line)
    if not m:
        return None
    _, hh, mm, ss, ms = m.groups()
    return int(hh) * 3600 + int(mm) * 60 + int(ss) + int(ms) / 1000.0

fold_times: list[float] = []
first_log_ts = None
log_path = pathlib.Path(eval_log)
if log_path.is_file():
    for line in log_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if first_log_ts is None:
            first_log_ts = _secs(line)
        if "AF3 fold_batch: routing" in line:
            t = _secs(line)
            if t is not None:
                fold_times.append(t)

t_gen_steady = max(0.5, (gen_wall - startup) / max(1, expected))
n_tasks = total_expected // max(1, replicates)
gen_steady = (t_gen_steady * total_expected + startup * n_tasks) / 3600.0
gen_conservative = ((gen_wall / max(1, expected)) * total_expected + startup * n_tasks) / 3600.0

eval_steady = None
eval_parts = {}
if len(fold_times) >= 3 and first_log_ts is not None:
    gaps = [b - a for a, b in zip(fold_times, fold_times[1:])]
    warm_gap, steady_gaps = gaps[0], gaps[1:]
    steady_fold = statistics.median(steady_gaps)
    startup_sec = max(0.0, fold_times[0] - first_log_ts)
    fold_span = fold_times[-1] - fold_times[0]
    tail_sec = max(0.0, eval_wall - startup_sec - fold_span)
    folds_per_design = max(1, round(len(fold_times) / max(1, expected)))
    per_shard_designs = math.ceil(total_expected / n_shards)
    per_shard = (startup_sec + warm_gap
                 + (per_shard_designs * folds_per_design - 1) * steady_fold
                 + tail_sec)
    eval_steady = n_shards * per_shard / 3600.0
    eval_parts = {
        "observed_folds": len(fold_times),
        "folds_per_design": folds_per_design,
        "startup_seconds_per_shard": round(startup_sec, 2),
        "warmup_fold_seconds": round(warm_gap, 2),
        "steady_fold_seconds_median": round(steady_fold, 2),
        "tail_seconds_per_shard": round(tail_sec, 2),
        "designs_per_shard_in_prod": per_shard_designs,
    }
eval_conservative = (eval_wall / max(1, expected)) * total_expected / 3600.0
if eval_steady is None:
    eval_steady = eval_conservative
    eval_parts = {"observed_folds": len(fold_times), "fallback": "insufficient_fold_timestamps"}

total_steady = gen_steady + eval_steady
total_conservative = gen_conservative + eval_conservative
if total_steady > cap:
    decision = "STOP"
elif max(total_steady, total_conservative) > alarm or total_conservative > cap:
    decision = "WARN"
else:
    decision = "GO"

timing = {
    "version": "smoke_timing_v2",
    "smoke_designs": expected,
    "gen_wall_seconds": gen_wall,
    "eval_wall_seconds": eval_wall,
    "seconds_per_design_gen_raw": round(gen_wall / max(1, expected), 2),
    "seconds_per_design_gen_steady": round(t_gen_steady, 2),
    "seconds_per_design_eval_raw": round(eval_wall / max(1, expected), 2),
    "startup_seconds_per_task": startup,
    "n_tasks_total": n_tasks,
    "total_designs": total_expected,
    "n_shards": n_shards,
    "eval_log_parsed": str(eval_log),
    "eval_breakdown": eval_parts,
    "extrapolated_gen_gpu_hours": round(gen_steady, 3),
    "extrapolated_eval_gpu_hours": round(eval_steady, 3),
    "extrapolated_total_gpu_hours": round(total_steady, 3),
    "conservative_gen_gpu_hours": round(gen_conservative, 3),
    "conservative_eval_gpu_hours": round(eval_conservative, 3),
    "conservative_total_gpu_hours": round(total_conservative, 3),
    "alarm_at": alarm, "cap": cap, "decision": decision,
}
pathlib.Path(gates_path).write_text(json.dumps(gates, ensure_ascii=False, indent=2) + "\n",
                                    encoding="utf-8")
pathlib.Path(pathlib.Path(gates_path).with_name("smoke_timing.json")).write_text(
    json.dumps(timing, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
print(json.dumps(timing, ensure_ascii=False, indent=2))
if gates["status"] != "PASS":
    print("FAILED: smoke gates", file=sys.stderr)
    raise SystemExit(1)
if decision == "STOP":
    print(f"STOP: 稳态外推 {total_steady:.2f} GPU-h > 上限 {cap} GPU-h，禁止放量", file=sys.stderr)
    raise SystemExit(2)
if decision == "WARN":
    print(f"WARN: 外推 {max(total_steady, total_conservative):.2f} GPU-h > 告警线 {alarm} GPU-h"
          f"（稳态 {total_steady:.2f} / 保守 {total_conservative:.2f}）", file=sys.stderr)
PY
  (( rc == 0 || rc == 2 )) || die "冒烟门禁未通过（见 $REPORT/smoke_gates.json）"
  (( rc == 0 )) || die "冒烟外推超过预算上限，已按计划停止放量"
  log "smoke PASS：六项门禁全过，详见 $REPORT/smoke_gates.json 与 smoke_timing.json"
}

# --------------------------------------------------------------------------- #
# generate
# --------------------------------------------------------------------------- #
cmd_generate() {
  load_paths prod
  require_ckpt
  acquire_lock
  gpu_guard "${GPU_ARR[@]:0:$GEN_CONCURRENCY}"
  disk_guard
  mkdir -p "$LOG_ROOT/gen" "$LOG_ROOT/run_status"

  local -a tasks gpus pids
  mapfile -t tasks < <(python3 "$ROOT/scripts/refine_paths.py" --plan "$PLAN" --mode "$MODE" \
    --framework "$FRAMEWORK" --arm "$ARM" --tasks)
  local n="${#tasks[@]}"
  (( n > 0 )) || die "任务清单为空"
  local ngpu="$GEN_CONCURRENCY"
  gpus=("${GPU_ARR[@]:0:$ngpu}")
  (( ngpu >= 1 )) || die "并发 GPU 数为 0"

  if [[ -n "$PARENTS_ARG" ]]; then
    log "子集生成：$MODE/$FRAMEWORK/$ARM / $n 个任务（父本过滤：$PARENTS_ARG）/ $ngpu 卡 / 错峰 ${GEN_STAGGER}s / outputs=$REFINE_OUT"
  else
    log "全量生成：$MODE/$FRAMEWORK/$ARM / $n 个任务 / $ngpu 卡 / 错峰 ${GEN_STAGGER}s / outputs=$REFINE_OUT"
  fi

  _launch() {
    local line="${tasks[$1]}" design_id ftag fraction seed input outdir reps bs
    IFS=$'\t' read -r design_id ftag fraction seed input outdir reps bs <<< "$line"
    local gpu="${gpus[$(( $1 % ngpu ))]}"
    run_gen_task "$gpu" "$design_id" "$ftag" "$fraction" "$seed" "$input" "$outdir" "$reps" "$bs" &
    pids+=("$!")
  }
  _running() {
    local c=0 pid
    for pid in "${pids[@]}"; do kill -0 "$pid" 2>/dev/null && c=$((c+1)); done
    echo "$c"
  }

  local i
  for (( i = 0; i < ngpu && i < n; i++ )); do
    _launch "$i"
    if (( i < ngpu - 1 )); then sleep "$GEN_STAGGER"; fi
  done
  for (( i = ngpu; i < n; i++ )); do
    while (( $(_running) >= ngpu )); do sleep 10; done
    _launch "$i"
  done
  local failed=0
  for pid in "${pids[@]}"; do wait "$pid" || failed=1; done

  local total=0 rc_bad=0 st cnt exitc tline d_id f_tag _rest
  for tline in "${tasks[@]}"; do
    IFS=$'\t' read -r d_id f_tag _rest <<< "$tline"
    st="$LOG_ROOT/run_status/${d_id}__${f_tag}.tsv"
    if [[ ! -f "$st" ]]; then
      log "WARN: 缺生成状态文件 $st"
      rc_bad=$((rc_bad + 1))
      continue
    fi
    cnt="$(awk -F'\t' 'NR==2{print $6}' "$st")"
    exitc="$(awk -F'\t' 'NR==2{print $4}' "$st")"
    total=$(( total + ${cnt:-0} ))
    (( exitc == 0 )) || rc_bad=$((rc_bad + 1))
  done
  log "生成结束：cif 合计 $total / $EXPECTED，非零退出任务 $rc_bad"
  (( failed == 0 )) || die "至少一个生成进程非零退出（见 $LOG_ROOT/gen/*.log）"
  (( rc_bad == 0 )) || die "$rc_bad 个生成任务 exit_code != 0（见 $LOG_ROOT/run_status/*.tsv）"
  (( total == EXPECTED )) || die "生成产物 $total != $EXPECTED（先看 $LOG_ROOT/run_status/*.tsv）"
  log "G2 PASS"
}

# --------------------------------------------------------------------------- #
# collect
# --------------------------------------------------------------------------- #
cmd_collect() {
  load_paths prod
  python3 "$ROOT/scripts/collect_offspring.py" --plan "$PLAN" --mode "$MODE" \
    --framework "$FRAMEWORK" --arm "$ARM" --scope prod "${ARGS[@]}"
  log "G3 PASS"
}

# --------------------------------------------------------------------------- #
# eval
# --------------------------------------------------------------------------- #
cmd_eval() {
  load_paths prod
  acquire_lock
  require_af3
  disk_guard
  mkdir -p "$LOG_ROOT/eval" "$OUT"
  if [[ -n "$ONLY_JOB" ]]; then
    [[ "$ONLY_JOB" =~ ^[0-9]+$ ]] || die "--only-job 需非负整数：$ONLY_JOB"
    (( ONLY_JOB < NJOBS )) || die "--only-job=$ONLY_JOB 超出 0..$((NJOBS - 1))"
  fi

  [[ -d "$EVAL_FARM" ]] || die "评估农场不存在：$EVAL_FARM（先跑 collect）"
  local -a guard_gpus=("${GPU_ARR[@]:0:$NJOBS}")
  if [[ -n "$ONLY_JOB" ]]; then guard_gpus=("${GPU_ARR[$ONLY_JOB]}"); fi
  gpu_guard "${guard_gpus[@]}"
  local fc
  fc="$(find -L "$EVAL_FARM" -maxdepth 1 -name '*_generated.cif' -type f | wc -l)"
  (( fc == EXPECTED )) || die "农场 CIF 计数 $fc != $EXPECTED（先跑 collect）"
  mkdir -p "$LOG_ROOT"
  if [[ -n "$ONLY_JOB" ]]; then
    archive_eval_metrics job "$ONLY_JOB"
  else
    archive_eval_metrics all
  fi
  printf '%s\n' "$NJOBS" > "$LOG_ROOT/eval_gen_njobs.txt"
  archive_stale_eval_jobs

  local common=("inputs=$EVAL_FARM" "out_dir=$OUT" "metrics_tags=$TAGS")
  common+=("${EVAL_OVERRIDES[@]}" "${EVAL_FLAGS[@]}")

  local ts pids=() i
  ts="$(date +%Y%m%d_%H%M%S)"
  for (( i = 0; i < NJOBS; i++ )); do
    [[ -z "$ONLY_JOB" || "$ONLY_JOB" == "$i" ]] || continue
    local gpu="${GPU_ARR[$i]}"
    local jlog="$LOG_ROOT/eval/job${i}_${ts}.log"
    local st="$LOG_ROOT/run_status_job${i}.tsv"
    (
      t0="$(date +%s)"; rc=0
      CUDA_VISIBLE_DEVICES="$gpu" CUDA_DEVICE_ORDER=PCI_BUS_ID \
        rfd4-evaluate "${common[@]}" \
          "job_id=$i" "gen_njobs=$NJOBS" \
          "hydra.run.dir=$OUT/hydra/job$i" \
          > "$jlog" 2>&1 || rc=$?
      t1="$(date +%s)"
      rows="$(csv_rows "$(job_csv "$i")")"
      printf 'job\tstarted\tfinished\texit_code\trows\telapsed_seconds\tlog\n' > "$st"
      printf '%d\t%s\t%s\t%d\t%d\t%d\t%s\n' \
        "$i" "$(date -Is -d "@$t0")" "$(date -Is -d "@$t1")" "$rc" "$rows" "$((t1 - t0))" "$jlog" >> "$st"
      exit "$rc"
    ) &
    pids+=("$!")
    if [[ -z "$ONLY_JOB" ]] && (( i < NJOBS - 1 )); then sleep "$EVAL_STAGGER"; fi
  done
  local failed=0
  for pid in "${pids[@]}"; do wait "$pid" || failed=1; done
  cmd_status || true
  (( failed == 0 )) || die "至少一个评估分片非零退出（见 $LOG_ROOT/eval/*.log）"
  log "分片评估结束：$MODE/$FRAMEWORK/$ARM"
}

# --------------------------------------------------------------------------- #
# aggregate
# --------------------------------------------------------------------------- #
cmd_aggregate() {
  load_paths prod
  apply_eval_state
  if [[ "$EVAL_STATE_MISMATCH" == 1 ]]; then
    die "显式分片数 $NJOBS 与上次 eval 记录不一致；请用与 eval 相同的 --njobs/--gpus，或清理 eval_output 后按当前分片重跑 eval 再聚合"
  fi
  archive_stale_eval_jobs
  local total=0 i r
  for (( i = 0; i < NJOBS; i++ )); do
    r="$(csv_rows "$(job_csv "$i")")"
    total=$(( total + r ))
  done
  (( total == EXPECTED )) || die "分片合计 $total != $EXPECTED，先补齐再聚合（bash $0 status --mode $MODE --framework $FRAMEWORK --arm $ARM）"
  log "聚合（无聚类，cleanup_chains=False）$MODE/$FRAMEWORK/$ARM"
  python3 -m rfproteina.inference_utils.aggregate_metrics "$METRICS" "${AGG_ARGS[@]}"
  local csv="$METRICS/per_example_metrics.csv"
  [[ -s "$csv" ]] || die "聚合后缺少 $csv"
  python3 "$ROOT/scripts/audit_children.py" --plan "$PLAN" --mode "$MODE" \
    --framework "$FRAMEWORK" --arm "$ARM" --csv "$csv" --expected "$EXPECTED"
  log "G4 PASS：$csv"
}

cmd_compare() {
  load_paths prod
  python3 "$ROOT/scripts/compare_offspring.py" --plan "$PLAN" --mode "$MODE" \
    --framework "$FRAMEWORK" --arm "$ARM" --scope prod
  log "G5 PASS"
}

cmd_report() {
  load_paths prod
  python3 "$ROOT/scripts/write_summary.py" --plan "$PLAN" --mode "$MODE" \
    --framework "$FRAMEWORK" --arm "$ARM" --scope prod
}

cmd_status() {
  load_paths prod
  apply_eval_state
  local _tfile
  _tfile="$(mktemp)"
  if ! python3 "$ROOT/scripts/refine_paths.py" --plan "$PLAN" --mode "$MODE" \
       --framework "$FRAMEWORK" --arm "$ARM" --tasks > "$_tfile" 2>/dev/null; then
    rm -f "$_tfile"
    _tfile=""
  fi
  python3 - "$REFINE_OUT" "$EXPECTED" "$METRICS" "$NJOBS" "$LOG_ROOT" "$ARM_KEY" "$_tfile" <<'PY'
import csv, pathlib, sys
refine_out, expected, metrics, njobs, log_root, arm_key, tfile = (
    pathlib.Path(sys.argv[1]), int(sys.argv[2]), pathlib.Path(sys.argv[3]),
    int(sys.argv[4]), pathlib.Path(sys.argv[5]), sys.argv[6], sys.argv[7])
expected_tasks: set[str] = set()
if tfile and pathlib.Path(tfile).is_file():
    for line in pathlib.Path(tfile).read_text(encoding="utf-8").splitlines():
        parts = line.split("\t")
        if len(parts) >= 2:
            expected_tasks.add(f"{parts[0]}__{parts[1]}.tsv")
n_task = n_cif = n_bad = 0
status_dir = log_root / "run_status"
if status_dir.is_dir():
    for st in sorted(status_dir.glob("*.tsv")):
        if expected_tasks and st.name not in expected_tasks:
            continue
        rows = list(csv.DictReader(st.open(newline="", encoding="utf-8"), delimiter="\t"))
        if not rows:
            continue
        n_task += 1
        n_cif += int(rows[0].get("cif_count") or 0)
        n_bad += 1 if int(rows[0].get("exit_code") or 0) != 0 else 0
print(f"[{arm_key}] 生成：任务 {n_task} 个 / cif {n_cif} / {expected}，非零退出 {n_bad}")
print("评估：")
total = 0
for i in range(njobs):
    name = f"per_example_metrics_job{i}.csv"
    p = next((c for c in (metrics / name, metrics / "individual_job_results" / name) if c.is_file()), None)
    rows = (max(0, sum(1 for _ in csv.DictReader(p.open(newline="", encoding="utf-8")))) if p else 0)
    total += rows
    print(f"  job{i}: {rows} 行 {'(缺)' if not p else ''}")
agg = metrics / "per_example_metrics.csv"
if agg.is_file():
    print(f"  per_example_metrics.csv: {max(0, sum(1 for _ in csv.DictReader(agg.open(newline='', encoding='utf-8'))))} 行")
print(f"  分片合计 {total} / {expected}")
PY
  if [[ -n "$_tfile" ]]; then rm -f "$_tfile"; fi
}

# --------------------------------------------------------------------------- #
# dispatch
# --------------------------------------------------------------------------- #
case "$CMD" in
  prep)      cmd_prep ;;
  check)     cmd_check ;;
  smoke)     cmd_smoke ;;
  generate)  cmd_generate ;;
  collect)   cmd_collect ;;
  eval)      cmd_eval ;;
  aggregate) cmd_aggregate ;;
  compare)   cmd_compare ;;
  report)    cmd_report ;;
  status)    cmd_status ;;
  all)
    cmd_prep
    cmd_check
    cmd_generate
    cmd_collect
    cmd_eval
    cmd_aggregate
    cmd_compare
    cmd_report ;;
esac
