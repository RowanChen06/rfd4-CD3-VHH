#!/usr/bin/env bash
# =============================================================================
# CD3-VHH campaign 账本：初始化 + Discover 阶段一键编排
#
# 职责：把“零散输出文件夹”变成可追溯的科学程序。本脚本只做编排，
#       不生成、不评分、不改动任何 pilot 产物：
#         init   -> 创建 campaign.sqlite，登记 14 输入 / 14 配置 / 14 planned run / 项目文档
#         emit   -> 把 pilot 产物转成不可变 worker 事件 runs/<run_id>/events.jsonl
#         ingest -> 协调者单线程导入事件 + 注册不可变判据 + 评估通过/拒绝
#         report -> 官方 reconcile + CSV/Markdown 导出
#
# 用法：
#   bash run_discover_stage.sh --check          # 只预检 14 个 arm 的产物
#   bash run_discover_stage.sh                  # 全流程（幂等，可重复执行）
#   bash run_discover_stage.sh --stage ingest   # 只跑某一阶段（init|emit|ingest|report）
#
# 约束：
#   * 必须 source 项目环境（venv python >= 3.11；官方账本依赖 datetime.UTC）
#   * 事件文件写后不可变；修正只能追加新 event_id 或新建 run
#   * 本脚本从不 submit 任何生成任务
# =============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd -- "$(dirname -- "$(readlink -f -- "${BASH_SOURCE[0]}")")" && pwd)"
CAMPAIGN_ROOT="$(cd -- "$SCRIPT_DIR/.." && pwd)"
ENV_FILE="${RFD4_ENV_FILE:-/home/usr001/CD3-VHH/1_environment/env.sh}"
RFD4_ROOT="${RFD4_PROJECT_ROOT:-/home/usr001/tools/rfd4proteina003/src/RFD4-Proteina-main}"
LEDGER_TOOL="$RFD4_ROOT/skills/rfd4-proteina-campaign/scripts/campaign_ledger.py"
DATABASE="$CAMPAIGN_ROOT/campaign.sqlite"
PRIMARY_CRITERIA="cd3vhh-antibody-v1"
SECONDARY_CRITERIA="cd3vhh-ppi-v1"

die() { printf 'ERROR: %s\n' "$*" >&2; exit 1; }
say() { printf '\n=== %s ===\n' "$*"; }

[[ -r "$ENV_FILE" ]] || die "环境脚本不存在: $ENV_FILE"
# shellcheck disable=SC1090
source "$ENV_FILE" >/dev/null 2>&1 || die "环境激活失败: $ENV_FILE"
[[ -f "$LEDGER_TOOL" ]] || die "官方账本工具缺失: $LEDGER_TOOL"
python - <<'PY' || die "需要 Python >= 3.11（官方账本依赖 datetime.UTC）"
import sys
raise SystemExit(0 if sys.version_info >= (3, 11) else 1)
PY

STAGE="all"
case "${1:-}" in
  --check)
    exec python "$SCRIPT_DIR/campaign_init.py" --check
    ;;
  --stage)
    STAGE="${2:?--stage 需要 init|emit|ingest|report|all}"
    ;;
  "" )
    ;;
  -h|--help)
    sed -n '3,25p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'
    exit 0
    ;;
  *)
    die "未知参数: $1"
    ;;
esac

run_init() {
  say "阶段 1/4：初始化账本并登记输入、配置与 run"
  python "$SCRIPT_DIR/campaign_init.py"
}

run_emit() {
  say "阶段 2/4：生成不可变 worker 事件"
  python "$SCRIPT_DIR/campaign_emit_events.py"
}

run_ingest() {
  say "阶段 3/4：协调者导入事件（幂等）"
  local events_file count=0
  while IFS= read -r events_file; do
    python "$LEDGER_TOOL" ingest-events --database "$DATABASE" "$events_file" >/dev/null
    count=$((count + 1))
  done < <(find "$CAMPAIGN_ROOT/runs" -mindepth 2 -maxdepth 2 -name events.jsonl -print | sort)
  printf '已导入事件文件: %d\n' "$count"

  say "注册不可变判据（主闸门 $PRIMARY_CRITERIA / 副闸门 $SECONDARY_CRITERIA）"
  python "$LEDGER_TOOL" register-criteria --database "$DATABASE" "$CAMPAIGN_ROOT/config/criteria_antibody_v1.json"
  python "$LEDGER_TOOL" register-criteria --database "$DATABASE" "$CAMPAIGN_ROOT/config/criteria_ppi_v1.json"

  say "评估通过/拒绝（只评估尚无该判据记录的设计）"
  python "$LEDGER_TOOL" evaluate-passers --database "$DATABASE" --criteria-set "$PRIMARY_CRITERIA"
  python "$LEDGER_TOOL" evaluate-passers --database "$DATABASE" --criteria-set "$SECONDARY_CRITERIA"
}

run_report() {
  say "阶段 4/4：reconcile 与导出"
  python "$SCRIPT_DIR/campaign_report.py"
}

case "$STAGE" in
  all)    run_init; run_emit; run_ingest; run_report ;;
  init)   run_init ;;
  emit)   run_emit ;;
  ingest) run_ingest ;;
  report) run_report ;;
  *)      die "未知阶段: $STAGE" ;;
esac

say "完成"
printf '账本: %s\n报告: %s\n' "$DATABASE" "$CAMPAIGN_ROOT/reports"
