#!/usr/bin/env bash
# =============================================================================
# 阶段 5（p6000）评估环境入口：在 1_environment/env_p6000.sh 之上补齐 AF3/FoldSeek。
#
# 用法：
#   source /data1/cyx/CD3-VHH/5_evaluation_aggregation_p6000/scripts/env_eval.sh
#
# 说明：
#   * 1_environment/env_p6000.sh 已提供 conda rfd4_py312、RFD4_PROJECT_ROOT、
#     CUDA_VISIBLE_DEVICES=0..7 等；不改动该共享文件。
#   * AF3 refolding oracle 的镜像/权重/JAX 缓存来自 RFD4-Proteina/.env.local
#     （旧服务器在 env.sh 里直接 export；本机由 RFD4 自己 dotenv 加载）。
#     这里显式 source 一份，供 run_evaluate.sh 的 preflight 断言与 provenance 读取；
#     RFD4 进程内加载 .env.local 仍是幂等的。
#   * FoldSeek 由 rfd4_py312 环境提供（11.b853a93）；缺失即不设置，由调用方硬失败。
# =============================================================================

CD3_ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)"
export CD3_ROOT

# shellcheck disable=SC1090
source "$CD3_ROOT/1_environment/env_p6000.sh"

_rfd4_dotenv="${RFD4_PROJECT_ROOT}/.env.local"
if [[ -r "$_rfd4_dotenv" ]]; then
  set -a
  # shellcheck disable=SC1090
  source "$_rfd4_dotenv"
  set +a
fi
unset _rfd4_dotenv

# FoldSeek：优先已有 FOLDSEEK_EXEC，其次 conda 环境里的 foldseek
if [[ -z "${FOLDSEEK_EXEC:-}" ]]; then
  _fs_bin="$(command -v foldseek 2>/dev/null || true)"
  if [[ -n "$_fs_bin" ]]; then
    export FOLDSEEK_EXEC="$_fs_bin"
  fi
  unset _fs_bin
fi

export CD3_STAGE5_P6000_ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
