#!/usr/bin/env bash
# =============================================================================
# 阶段 5（p6000）：事后 AF3 评估 + 聚合 + FoldSeek 聚类 + 报告
#
# 范围：4_expend_generate_p6000 下按「mode → 候选 arm 子文件夹」组织，各 arm 独立评估：
#   P12  / ADI-98218_seed_10086 / seed_44_rep0  (5 seeds × 200 = 1000 设计)
#   P123 / h-NbBCII10          / seed_43_rep0  (5 seeds × 200 = 1000 设计)
#   P123 / h-NbBCII10          / seed_45_rep4  (5 seeds × 200 = 1000 设计)
# 严格使用 AF3（af3_ppi + af3_apo）作为 refolding oracle。
# 路径：全部由 scripts/eval_paths.py 从 config/eval_plan_p6000.json 派生，
#       inputs|evaluation|clusters|reports/<mode>/<framework>/<arm>/。
# 硬件：本机 8 × RTX PRO 6000（96 GB），每个 arm 分 8 个分片独占 GPU 0-7；
#       各 arm 顺序执行。
#
# 用法：
#   bash scripts/run_evaluate.sh prep      [--mode P12|P123|all] [--arm <arm>|all]
#   bash scripts/run_evaluate.sh check     [...]
#   bash scripts/run_evaluate.sh smoke     [...]
#   bash scripts/run_evaluate.sh eval      [...] [--only-job N]
#   bash scripts/run_evaluate.sh status    [...]
#   bash scripts/run_evaluate.sh aggregate [...]
#   bash scripts/run_evaluate.sh cluster   [...]
#   bash scripts/run_evaluate.sh report    [...]
#   bash scripts/run_evaluate.sh families  [...]
#   bash scripts/run_evaluate.sh modes                         # 跨 mode/arm 对比（P12 vs P123 + 候选）
#   bash scripts/run_evaluate.sh all       [--mode ... --arm ...]  # 单 arm 全流程
#   bash scripts/run_evaluate.sh full                          # 全部 arm 全流程 + modes
#
# 禁止：对同一 out_dir 省略 job_id 跑 rfd4-evaluate（会覆盖 per_example_metrics.csv）；
#       聚合时让 cleanup_chains 生效（会删掉唯一的 foldseek_input_chains/）；
#       开跑后改名/删除 inputs/<mode>/<framework>/<arm>/* 链接（缓存全失效）；
#       把 refolding oracle 换成 of3；把不同候选 arm 合并进同一 inputs/out_dir。
# =============================================================================
set -euo pipefail

SELF="$(readlink -f -- "$0")"
ROOT="$(cd -- "$(dirname -- "$SELF")/.." && pwd)"
PLAN="$ROOT/config/eval_plan_p6000.json"
ENV_FILE="${RFD4_ENV_FILE:-$ROOT/scripts/env_eval.sh}"

die() { printf 'ERROR: %s\n' "$*" >&2; exit 1; }
log() { printf '[%s] %s\n' "$(date -Is)" "$*"; }

[[ -r "$PLAN" ]] || die "缺少配置：$PLAN"

# --- 0. 参数解析：全局 --mode/--arm 与子命令参数分离 --------------------------
CMD="${1:-}"; shift || true
MODE="all"
ARM="all"
ARGS=()
while [[ $# -gt 0 ]]; do
  case "$1" in
    --mode) MODE="${2:?--mode 需要 P12|P123|all}"; shift 2 ;;
    --mode=*) MODE="${1#*=}"; shift ;;
    --arm) ARM="${2:?--arm 需要 arm 名|all}"; shift 2 ;;
    --arm=*) ARM="${1#*=}"; shift ;;
    *) ARGS+=("$1"); shift ;;
  esac
done

usage() { sed -n '3,/^# =\{10,\}$/p' "$SELF" | sed 's/^# \{0,1\}//'; exit "${1:-0}"; }

if [[ "$CMD" == "-h" || "$CMD" == "--help" || -z "$CMD" ]]; then usage 0; fi

# 全局（不区分 arm）命令：跨 mode 对比
if [[ "$CMD" == "modes" ]]; then
  # shellcheck disable=SC1090
  source "$ENV_FILE" >/dev/null 2>&1 || die "环境激活失败：$ENV_FILE"
  export PYTHONUNBUFFERED=1
  cd "${RFD4_PROJECT_ROOT:-/data1/lxg/RFD4-Proteina}"
  log "跨 mode/arm 对比：P12 vs P123（候选 arm 独立报告；判据 cd3vhh-af3dual-v1 + 并行 antibody/ppi）"
  python "$ROOT/scripts/mode_compare.py" --plan "$PLAN" "${ARGS[@]}"
  log "跨 mode 对比完成：reports/modes/mode_comparison.{csv,md,json}"
  exit 0
fi

# full：全部 arm 的 all + modes
if [[ "$CMD" == "full" ]]; then
  mapfile -t _pairs < <(python3 "$ROOT/scripts/eval_paths.py" --plan "$PLAN" --list-arms)
  (( ${#_pairs[@]} > 0 )) || die "plan 未定义任何 arm"
  for _pair in "${_pairs[@]}"; do
    IFS=$'\t' read -r _m _a <<< "$_pair"
    "$SELF" all --mode "$_m" --arm "$_a"
  done
  "$SELF" modes
  exit 0
fi

case "$CMD" in
  prep|check|smoke|eval|status|aggregate|cluster|report|families|all) ;;
  *) die "未知子命令：$CMD（见 --help）" ;;
esac

# 多 arm 展开：未显式指定单一 mode+arm 时，对每个 (mode, arm) 重新调用自身
if [[ "$MODE" == "all" || "$ARM" == "all" ]]; then
  if [[ "$ARM" != "all" && "$MODE" == "all" ]]; then
    die "指定 --arm 时必须同时指定 --mode"
  fi
  mapfile -t _pairs < <(python3 "$ROOT/scripts/eval_paths.py" --plan "$PLAN" --list-arms)
  (( ${#_pairs[@]} > 0 )) || die "plan 未定义任何 arm"
  _matched=0
  for _pair in "${_pairs[@]}"; do
    IFS=$'\t' read -r _m _a <<< "$_pair"
    [[ "$MODE" == "all" || "$MODE" == "$_m" ]] || continue
    _matched=$((_matched + 1))
    "$SELF" "$CMD" --mode "$_m" --arm "$_a" "${ARGS[@]}"
  done
  (( _matched > 0 )) || die "未找到匹配的 mode/arm：mode=$MODE arm=$ARM"
  exit 0
fi

# --- 1. 环境 ----------------------------------------------------------------
[[ -r "$ENV_FILE" ]] || die "缺少环境脚本：$ENV_FILE"
# shellcheck disable=SC1090
source "$ENV_FILE" >/dev/null 2>&1 || die "环境激活失败：$ENV_FILE"
export PYTHONUNBUFFERED=1
export CLUSTER="${CLUSTER:-local}"
unset AF3_LAUNCHER_SOCKET_TEMPLATE
unset AF3_DAEMON_RANK

RFD4_ROOT="${RFD4_PROJECT_ROOT:-/data1/lxg/RFD4-Proteina}"
command -v rfd4-evaluate >/dev/null || die 'rfd4-evaluate 不在 PATH 中'
command -v python >/dev/null || die 'python 不在 PATH 中'

# --- 2. 路径全部由 eval_paths.py 派生（mode+arm） ----------------------------
eval "$(python "$ROOT/scripts/eval_paths.py" --plan "$PLAN" --mode "$MODE" --arm "$ARM" --shell)"
[[ -n "${FARM:-}" ]] || die "eval_paths.py 未能派生路径（mode=$MODE arm=$ARM）"
FOLDSEEK_EXEC="${FOLDSEEK_EXEC:-${FS_EXEC:-}}"
if [[ ! -x "$FOLDSEEK_EXEC" ]]; then
  FOLDSEEK_EXEC="$FS_EXEC"
fi
[[ -x "$FOLDSEEK_EXEC" ]] || die "FoldSeek 不可执行：$FOLDSEEK_EXEC（聚类/报告阶段需要）"
export FOLDSEEK_EXEC

# AF3 资源（来自 RFD4-Proteina/.env.local）
[[ -n "${AF3_IMAGE:-}" && -f "${AF3_IMAGE:-}" ]] || die "AF3 运行镜像缺失：AF3_IMAGE=${AF3_IMAGE:-<未设置>}（检查 RFD4-Proteina/.env.local）"
if [[ ! -f "${AF3_MODEL_DIR:-}/af3.bin" && ! -f "${AF3_MODEL_DIR:-}/af3.bin.zst" ]]; then
  die "AF3 权重缺失：${AF3_MODEL_DIR:-<未设置>}/af3.bin(.zst)"
fi

mkdir -p "$LOG_ROOT" "$REPORT_ROOT" "$OUT" "$CLUSTER_ROOT"
TS="$(date +%Y%m%d_%H%M%S)"
TAG="${MODE}_${ARM}"
if [[ "$CMD" == "all" ]]; then
  DRIVER_LOG="$LOG_ROOT/driver_${TAG}_$TS.log"
  exec > >(tee -a "$DRIVER_LOG") 2>&1
fi

cd "$RFD4_ROOT"

COMMON=( "inputs=$FARM" "out_dir=$OUT" "metrics_tags=$TAGS" )
COMMON+=( "${OVERRIDES[@]}" )
COMMON+=( "${FLAGS[@]}" )

IFS=, read -ra GPUS <<< "$GPUS_CSV"
(( ${#GPUS[@]} > 0 )) || die "plan.gpus 为空"
(( NJOBS <= ${#GPUS[@]} )) || die "gen_njobs=$NJOBS > 可用 GPU 数 ${#GPUS[@]}"

rows_of() {
  python - "$1" "$METRICS_DIR" <<'PY'
import csv, sys, pathlib
name, metrics = sys.argv[1], pathlib.Path(sys.argv[2])
cands = [metrics / name, metrics / "individual_job_results" / name]
p = next((c for c in cands if c.is_file()), None)
if p is None or p.stat().st_size == 0:
    print(0); raise SystemExit
with p.open(newline="", encoding="utf-8") as fh:
    print(max(0, sum(1 for _ in csv.DictReader(fh))))
PY
}

gpu_guard() {
  # 允许短暂等待：上一 arm 的 AF3 daemon/apptainer 退出后显存需要几秒释放；
  # 若确有他人占用，等待 GPU_WAIT_SECONDS 后拒绝启动。
  local wait_s="${GPU_WAIT_SECONDS:-90}"
  local deadline=$(( $(date +%s) + wait_s ))
  local gpu used busy
  while true; do
    busy=""
    for gpu in "${GPUS[@]:0:NJOBS}"; do
      used="$(nvidia-smi -i "$gpu" --query-gpu=memory.used --format=csv,noheader,nounits | tr -d ' ')"
      (( used <= 1024 )) || busy="$busy gpu$gpu=${used}MiB"
    done
    [[ -z "$busy" ]] && return 0
    if (( $(date +%s) >= deadline )); then
      die "GPU 仍被占用（$busy），等待 ${wait_s}s 后拒绝启动"
    fi
    sleep 5
  done
}

cmd_prep() {
  python "$ROOT/scripts/build_inputs.py" --plan "$PLAN" --mode "$MODE" --arm "$ARM"
}

cmd_check() {
  local resolved="$REPORT_ROOT/resolved_evaluate.yaml"
  log "Hydra 解析（零 GPU）→ $resolved"
  rfd4-evaluate "${COMMON[@]}" --cfg job --resolve > "$resolved" 2> "$LOG_ROOT/check_${TAG}_$TS.err" \
    || { tail -20 "$LOG_ROOT/check_${TAG}_$TS.err" >&2; die "--cfg job --resolve 失败"; }

  python - "$resolved" "$FARM" "$EXPECTED" <<'PY'
import re, sys, pathlib, os
resolved, farm, expected = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2]), int(sys.argv[3])
text = resolved.read_text(encoding="utf-8", errors="replace")
fails = []

def need(cond, msg):
    (print(f"  OK   {msg}") if cond else fails.append(msg))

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
need("pre_oracle_filters" not in text.split("hydra:")[0], "pre_oracle_filters 已移除")
need(re.search(r"delete_failing_pre_oracle:\s*false", text) is not None, "delete_failing_pre_oracle = false")

# 4) 输入与外部资源
n_cif = len([p for p in farm.iterdir() if p.suffix == ".cif"]) if farm.is_dir() else 0
need(n_cif == expected, f"农场 CIF 计数 {n_cif} == {expected}")
need(bool(os.environ.get("AF3_IMAGE")) and os.path.isfile(os.environ["AF3_IMAGE"]), "AF3_IMAGE 存在")
md = os.environ.get("AF3_MODEL_DIR", "")
need(os.path.isfile(os.path.join(md, "af3.bin")) or os.path.isfile(os.path.join(md, "af3.bin.zst")),
     "AF3 权重 af3.bin(.zst) 存在")
need(bool(os.environ.get("FOLDSEEK_EXEC")) and os.access(os.environ["FOLDSEEK_EXEC"], os.X_OK), "FOLDSEEK_EXEC 可执行")

if fails:
    print("\nFAILED:")
    for f in fails:
        print("  -", f)
    raise SystemExit(1)
PY
  gpu_guard
  local free_g
  free_g="$(df -Pk /data1 | awk 'NR==2{printf "%d", $4/1048576}')"
  (( free_g >= 20 )) || die "/data1 可用 ${free_g} GiB < 20 GiB"
  log "check PASS（mode=$MODE arm=$ARM, GPU ${GPUS[*]:0:NJOBS} 空闲, /data1 ${free_g} GiB 可用）"
}

cmd_smoke() {
  local smoke_in="$SMOKE_IN"
  local smoke_out="$SMOKE_OUT"
  rm -rf "$smoke_in" "$smoke_out"
  mkdir -p "$smoke_in" "$smoke_out"
  local links
  mapfile -t links < <(python - "$FARM_MANIFEST" <<'PY'
import csv, sys
rows = list(csv.DictReader(open(sys.argv[1], newline="", encoding="utf-8"), delimiter="\t"))
rows.sort(key=lambda r: int(r["global_rep"]))
for r in (rows[0], rows[-1]):
    print(r["link_name"])
PY
)
  (( ${#links[@]} == 2 )) || die "无法从 manifest 取到 2 个冒烟设计：$FARM_MANIFEST"
  local name
  for name in "${links[@]}"; do
    ln -sfn "$FARM/$name" "$smoke_in/$name"
  done
  log "冒烟：mode=$MODE arm=$ARM 2 设计 / GPU ${GPUS[0]} / out=$smoke_out（${links[*]}）"
  local t0 t1
  t0="$(date +%s)"
  CUDA_VISIBLE_DEVICES="${GPUS[0]}" CUDA_DEVICE_ORDER=PCI_BUS_ID \
    rfd4-evaluate "inputs=$smoke_in" "out_dir=$smoke_out" "metrics_tags=$TAGS" \
      "${OVERRIDES[@]}" "${FLAGS[@]}" \
      "hydra.run.dir=$smoke_out/hydra" \
      > "$LOG_ROOT/smoke_${TAG}_$TS.log" 2>&1 || { tail -30 "$LOG_ROOT/smoke_${TAG}_$TS.log" >&2; die "冒烟失败"; }
  t1="$(date +%s)"
  local csv="$smoke_out/evaluation_metrics/per_example_metrics.csv"
  [[ -s "$csv" ]] || die "冒烟未写出 CSV：$csv"

  python "$ROOT/scripts/post_eval.py" --plan "$PLAN" --mode "$MODE" --arm "$ARM" --audit "$csv" --expected 2 \
    --expected-columns-out "$REPORT_ROOT/expected_columns.txt" \
    --json-out "$REPORT_ROOT/smoke_gates.json"
  python - "$REPORT_ROOT/smoke_gates.json" "$REPORT_ROOT/smoke_timing.json" "$((t1 - t0))" "$PLAN" "$MODE" "$ARM" "$EXPECTED" "$NJOBS" <<'PY'
import json, sys, pathlib
gates = json.load(open(sys.argv[1], encoding="utf-8"))
plan = json.load(open(sys.argv[4], encoding="utf-8"))
mode, arm = sys.argv[5], sys.argv[6]
expected = int(sys.argv[7]); njobs = max(1, int(sys.argv[8]))
elapsed = int(sys.argv[3]); rows = max(1, gates.get("rows", 1))
per_design = elapsed / rows
projected = expected * per_design / 3600.0
wall = projected / njobs
gpus = plan.get("gpus", [0])
out = {
    "mode": mode, "arm": arm,
    "smoke_elapsed_seconds": elapsed,
    "smoke_rows": rows,
    "seconds_per_design_single_gpu": round(per_design, 1),
    "expected_designs": expected,
    "projected_gpu_hours": round(projected, 2),
    "projected_wall_hours": round(wall, 2),
    "gpu_hours_cap": plan["budget"]["gpu_hours_cap"],
    "split_threshold": plan["budget"]["apo_split_threshold_gpu_hours"],
    "decision": ("SPLIT_APO" if projected > plan["budget"]["apo_split_threshold_gpu_hours"] else "SINGLE_PASS"),
}
pathlib.Path(sys.argv[2]).write_text(json.dumps(out, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
print(json.dumps(out, ensure_ascii=False, indent=2))
PY
  log "冒烟 PASS（详见 $REPORT_ROOT/smoke_timing.json）"
}

cmd_eval() {
  local only=""
  while [[ $# -gt 0 ]]; do
    case "$1" in
      --only-job) only="${2:?--only-job 需要 job 编号}"; shift 2 ;;
      *) die "eval 未知参数：$1" ;;
    esac
  done
  gpu_guard
  log "分片评估：mode=$MODE arm=$ARM njobs=$NJOBS expected=$EXPECTED gpus=${GPUS[*]:0:NJOBS}${only:+（只跑 job $only）}"
  local -a pids=()
  local i gpu idx
  for (( idx=0; idx<NJOBS; idx++ )); do
    i="$idx"; gpu="${GPUS[$idx]}"
    [[ -z "$only" || "$only" == "$i" ]] || continue
    local jlog="$LOG_ROOT/job${i}_${TAG}_$TS.log"
    local st="$LOG_ROOT/run_status_${TAG}_job${i}.tsv"
    (
      t0="$(date +%s)"
      rc=0
      CUDA_VISIBLE_DEVICES="$gpu" CUDA_DEVICE_ORDER=PCI_BUS_ID \
        rfd4-evaluate "${COMMON[@]}" \
          "job_id=$i" "gen_njobs=$NJOBS" \
          "hydra.run.dir=$OUT/hydra/job$i" \
          > "$jlog" 2>&1 || rc=$?
      t1="$(date +%s)"
      csv="$METRICS_DIR/per_example_metrics_job$i.csv"
      rows="$(python - "$csv" <<'PY'
import csv, sys, pathlib
p = pathlib.Path(sys.argv[1])
print(max(0, sum(1 for _ in csv.DictReader(p.open(newline="", encoding="utf-8")))) if p.is_file() else 0)
PY
)"
      printf 'mode\tarm\tjob\tgpu\tstarted\tfinished\texit_code\trows\telapsed_seconds\tlog\n%s\t%s\t%d\t%s\t%s\t%s\t%d\t%d\t%d\t%s\n' \
        "$MODE" "$ARM" "$i" "$gpu" "$(date -Is -d "@$t0")" "$(date -Is -d "@$t1")" "$rc" "$rows" "$((t1 - t0))" "$jlog" > "$st"
      exit "$rc"
    ) &
    pids+=("$!")
    if (( idx < NJOBS - 1 )); then sleep "$STAGGER"; fi
  done
  local failed=0
  for pid in "${pids[@]}"; do wait "$pid" || failed=1; done
  cmd_status || true
  (( failed == 0 )) || die "至少一个分片非零退出，见 $LOG_ROOT/job*_${TAG}_$TS.log"
  log "分片评估完成"
}

cmd_status() {
  python - "$METRICS_DIR" "$EXPECTED" "$NJOBS" <<'PY'
import csv, sys, pathlib
metrics, expected, njobs = pathlib.Path(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
total = 0
base = expected // njobs
print(f"{'job':>4} {'rows':>6} {'~expected':>9}  file")
for i in range(njobs):
    name = f"per_example_metrics_job{i}.csv"
    p = next((c for c in (metrics / name, metrics / "individual_job_results" / name) if c.is_file()), None)
    rows = max(0, sum(1 for _ in csv.DictReader(p.open(newline="", encoding="utf-8")))) if p else 0
    total += rows
    where = p.parent.name + "/" if p and p.parent != metrics else ""
    print(f"{i:>4} {rows:>6} {base:>9}  {'OK' if abs(rows - base) <= 1 else 'CHECK'}  {where}{name}")
agg = metrics / "per_example_metrics.csv"
if agg.is_file():
    print(f"\nper_example_metrics.csv 行数 = {max(0, sum(1 for _ in csv.DictReader(agg.open(newline='', encoding='utf-8'))))}")
print(f"\n合计 job 行数 = {total} / {expected}")
if total < expected:
    print("WARN: 存在缺失设计（单设计失败被 metrics_utils 吞掉），用同 job_id 重跑即可补齐（AF3 缓存命中）")
PY
  python "$ROOT/scripts/post_eval.py" --plan "$PLAN" --mode "$MODE" --arm "$ARM" --missing-out "$REPORT_ROOT/missing_designs.tsv" \
    --metrics-dir "$METRICS_DIR" || true
}

cmd_aggregate() {
  local csv="$METRICS_DIR/per_example_metrics.csv"
  local jobs_total=0
  local i
  for (( i=0; i<NJOBS; i++ )); do
    jobs_total=$(( jobs_total + $(rows_of "$METRICS_DIR/per_example_metrics_job$i.csv") ))
  done
  (( jobs_total == EXPECTED )) || die "分片合计 $jobs_total != $EXPECTED，先补齐再聚合（bash $0 status --mode $MODE --arm $ARM）"
  log "2.1 基础聚合（无聚类，cleanup_chains=False）mode=$MODE arm=$ARM"
  python -m rfproteina.inference_utils.aggregate_metrics "$METRICS_DIR" \
    --cleanup_chains=False --foldseek_threads="$FS_THREADS" --sequence_probability_workers="$FS_THREADS"
  [[ -s "$csv" ]] || die "聚合后缺少 $csv"
  python "$ROOT/scripts/post_eval.py" --plan "$PLAN" --mode "$MODE" --arm "$ARM" --audit "$csv" --expected "$EXPECTED" \
    --json-out "$REPORT_ROOT/completeness_2_1.json"
  python "$ROOT/scripts/post_eval.py" --plan "$PLAN" --mode "$MODE" --arm "$ARM" --missing-out "$REPORT_ROOT/missing_designs.tsv" \
    --metrics-dir "$METRICS_DIR" || true
  log "2.1 完成：$csv"
}

cmd_cluster() {
  local csv="$METRICS_DIR/per_example_metrics.csv"
  [[ -s "$csv" ]] || die "先跑 aggregate（缺少 $csv）"
  log "2.2 FoldSeek 聚类 TM=$FS_TM_PRIMARY（CLI --cluster_with_foldseek）mode=$MODE arm=$ARM"
  python -m rfproteina.inference_utils.aggregate_metrics "$METRICS_DIR" \
    --cluster_with_foldseek --cleanup=False --cleanup_chains=False --foldseek_threads="$FS_THREADS"
  python "$ROOT/scripts/post_eval.py" --plan "$PLAN" --mode "$MODE" --arm "$ARM" --audit "$csv" --expected "$EXPECTED" \
    --require-cluster --json-out "$REPORT_ROOT/completeness_2_2.json"
  mkdir -p "$CLUSTER_ROOT/tm$FS_TM_PRIMARY"
  python "$ROOT/scripts/post_eval.py" --plan "$PLAN" --mode "$MODE" --arm "$ARM" --clusters-tsv "$csv" \
    --tm "$FS_TM_PRIMARY" --out "$CLUSTER_ROOT/tm$FS_TM_PRIMARY/clusters_tm$FS_TM_LABEL.tsv"
  log "2.2 TM$FS_TM_PRIMARY 完成"
}

cmd_report() {
  local csv="$METRICS_DIR/per_example_metrics.csv"
  [[ -s "$csv" ]] || die "先跑 aggregate（缺少 $csv）"
  python "$ROOT/scripts/post_eval.py" --plan "$PLAN" --mode "$MODE" --arm "$ARM" --report "$csv" \
    --tm-sensitivity "$FS_TM_SENS" --cluster-root "$CLUSTER_ROOT" \
    --report-root "$REPORT_ROOT"
  python "$ROOT/scripts/family_analysis.py" --plan "$PLAN" --mode "$MODE" --arm "$ARM"
  log "报表完成（含家族分析）：$REPORT_ROOT"
}

cmd_families() {
  local csv="$METRICS_DIR/per_example_metrics.csv"
  [[ -s "$csv" ]] || die "先跑 aggregate（缺少 $csv）"
  log "家族分析：mode=$MODE arm=$ARM TM0.5 主阈值 + TM0.7/0.8 敏感性"
  python "$ROOT/scripts/family_analysis.py" --plan "$PLAN" --mode "$MODE" --arm "$ARM" "${ARGS[@]}"
  log "家族分析完成：$REPORT_ROOT/top_families.tsv"
}

case "$CMD" in
  prep)      cmd_prep ;;
  check)     cmd_check ;;
  smoke)     cmd_smoke ;;
  eval)      cmd_eval "${ARGS[@]}" ;;
  status)    cmd_status ;;
  aggregate) cmd_aggregate ;;
  cluster)   cmd_cluster ;;
  report)    cmd_report ;;
  families)  cmd_families ;;
  all)
    cmd_prep
    cmd_check
    cmd_eval
    cmd_aggregate
    cmd_cluster
    cmd_report
    ;;
esac
