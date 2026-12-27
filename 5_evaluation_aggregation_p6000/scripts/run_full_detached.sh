#!/usr/bin/env bash
# =============================================================================
# p6000 阶段 5 正式全流程（无人值守、可脱离终端/DSH 会话在服务器上继续运行）
#
# 顺序：3 个候选 arm 依次执行 all（prep → check → eval → aggregate → cluster →
#       report[+family]），最后执行 modes（P12 vs P123 + 候选 arm 对比）。
# 单个 arm 失败不会中断后续 arm（失败清单写入 _logs/full_detached.failed）。
#
# 启动（推荐）：
#   cd /data1/cyx/CD3-VHH/5_evaluation_aggregation_p6000
#   setsid nohup bash scripts/run_full_detached.sh \
#       > _logs/full_detached_$(date +%Y%m%d_%H%M%S).out 2>&1 < /dev/null &
#
# 监控：
#   tail -f _logs/full_detached.latest.out
#   cat _logs/full_detached.failed          # 仅失败时非空
#   cat _logs/full_detached.exit            # 0 = 全部成功
#   nvidia-smi
#   cat _logs/run_status_<MODE>_<ARM>_job*.tsv
# =============================================================================
set -uo pipefail

ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
mkdir -p _logs

ARMS=("P12 seed_44_rep0" "P123 seed_43_rep0" "P123 seed_45_rep4")
FAILED=()

log() { printf '[%s] %s\n' "$(date -Is)" "$*"; }

for spec in "${ARMS[@]}"; do
  set -- $spec
  mode="$1"; arm="$2"
  log "=== ARM $mode/$arm START ==="
  if bash "$ROOT/scripts/run_evaluate.sh" all --mode "$mode" --arm "$arm"; then
    log "=== ARM $mode/$arm OK ==="
  else
    rc=$?
    log "=== ARM $mode/$arm FAILED rc=$rc（继续其余 arm）==="
    FAILED+=("$mode/$arm")
  fi
done

log "=== MODES COMPARE START ==="
if bash "$ROOT/scripts/run_evaluate.sh" modes; then
  log "=== MODES COMPARE OK ==="
else
  rc=$?
  log "=== MODES COMPARE FAILED rc=$rc ==="
  FAILED+=("modes")
fi

if (( ${#FAILED[@]} > 0 )); then
  printf '%s\n' "${FAILED[@]}" > "$ROOT/_logs/full_detached.failed"
  log "=== DONE with failures: ${FAILED[*]} ==="
  exit 1
fi
: > "$ROOT/_logs/full_detached.failed"
log "=== DONE ALL OK ==="
exit 0
