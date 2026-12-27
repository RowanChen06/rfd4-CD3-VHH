#!/usr/bin/env bash
# =============================================================================
# 阶段 6（p6000）环境入口：1_environment/env_p6000.sh + RFD4-Proteina/.env.local
#
# 用法：
#   source /data1/cyx/CD3-VHH/6_refine_eval_p6000/scripts/env_refine.sh
#
# 说明：
#   * env_p6000.sh 提供 conda rfd4_py312、RFD4_PROJECT_ROOT=/data1/lxg/RFD4-Proteina、
#     CUDA_VISIBLE_DEVICES=0..7 等共享设置；本文件不改动它。
#   * AF3 refolding oracle 的镜像/权重/JAX 缓存来自 RFD4-Proteina/.env.local
#     （旧服务器在 env.sh 里直接 export；本机由 RFD4 自己 dotenv 加载）。
#     这里显式 source 一份，供 runner 的 preflight 断言与 provenance 读取；
#     RFD4 进程内加载 .env.local 仍是幂等的。
#   * 本阶段不需要 FoldSeek（不做聚类）。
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

export CD3_STAGE6_P6000_ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
