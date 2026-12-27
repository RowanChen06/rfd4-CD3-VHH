#!/usr/bin/env bash
# =============================================================================
# CD3-VHH 环境入口（唯一事实来源）
#
# 用法：
#   source /home/usr001/CD3-VHH/1_environment/env.sh
#
# 设计边界（务必保持）：
#   1. RFD4 工具本体（源码 / venv / 权重 / OF3 runtime）位于
#      /home/usr001/tools/rfd4proteina003，CD3-VHH **只调用不复制**。
#   2. 与 /home/usr001/Protein_pridect 完全解耦：本文件不引用该项目的任何路径，
#      并在激活时清理 PATH / PYTHONPATH 中的残留。
#   3. GPU 白名单固定 0,1,2,3（4-7 属其他用户进程，禁止访问）。
#   4. CD3 自有可写目录只有两处：
#        $CD3_ENV_DIR/msa_cache        MSA 序列级缓存
#        $CD3_ENV_DIR/cache            AF3-JAX / torch.compile / triton 编译缓存
#      模型资产（DATA_PATH / HF_HOME / AF3 权重）以只读方式共享工具目录。
#
# 可调开关：
#   CD3_ENV_QUIET=1        抑制激活横幅（rfd4_env.sh 的输出一并静音）
#   CD3_ENV_STRICT=1       任何前置检查失败即返回非零（默认仅缺失 venv 时报错）
# =============================================================================

# --- 0. 路径常量 -------------------------------------------------------------
export CD3_ROOT="/home/usr001/CD3-VHH"
export CD3_ENV_DIR="$CD3_ROOT/1_environment"

export RFD4_TOOLS_ROOT="/home/usr001/tools/rfd4proteina003"
export PROJECT_ROOT="$RFD4_TOOLS_ROOT/src/RFD4-Proteina-main"
export RFD4_VENV="$RFD4_TOOLS_ROOT/install/venv"

# --- 1. GPU 白名单（强制覆盖，不继承外部值） ---------------------------------
export CUDA_VISIBLE_DEVICES="0,1,2,3"
export CUDA_DEVICE_ORDER="PCI_BUS_ID"
# torch wheel 自带 cu132 运行时；清掉 Amber build_env 留下的 CUDA_HOME(12.8)
unset CUDA_HOME CUDA_PATH CUDA_TOOLKIT_ROOT_DIR

# --- 2. 共享只读模型资产（工具侧，不复制） -----------------------------------
export DATA_PATH="$RFD4_TOOLS_ROOT/install/data_path"
export HF_HOME="$RFD4_TOOLS_ROOT/install/hf_cache"
export HF_ENDPOINT="${HF_ENDPOINT:-https://hf-mirror.com}"

# atomworks 的 CCD/PDB 镜像：置空串（= “未配置镜像”）以避免每次导入打印 WARNING，
# 实际解析走 Biotite 内置 CCD（ALLOW_BIOTITE_CCD 默认 True）。
# 注意：af3_ccd 是 AF3 原生的 libcifpp 子集，不是 mirror 布局，不能直接赋给 CCD_MIRROR_PATH。
export CCD_MIRROR_PATH="${CCD_MIRROR_PATH:-}"
export PDB_MIRROR_PATH="${PDB_MIRROR_PATH:-}"

# --- 3. AF3 refolding oracle ------------------------------------------------
#   关联两类资源：
#     alphafold3-main/af3.bin  -> AF3_MODEL_DIR（原生 AF3 Haiku 权重目录）
#     af3_ccd/components.cif   -> AF3_CCD_DIR / LIBCIFPP_DATA_DIR（CCD 化学组件）
#   AF3_IMAGE 是 OpenFold3 出品的 AF3 兼容运行镜像；apptainer 会把
#   AF3_MODEL_DIR / AF3_JAX_CACHE_DIR 自动 bind 进容器（见 af3_apptainer.py）。
export AF3_CCD_DIR="/home/usr001/tools/models/af3_ccd"
export LIBCIFPP_DATA_DIR="$AF3_CCD_DIR"
export AF3_MODEL_DIR="/home/usr001/tools/models/alphafold3-main/af3.bin"
export AF3_JAX_CACHE_DIR="$CD3_ENV_DIR/cache/af3_jax"

_CD3_OF3_ROOT="$DATA_PATH/openfold3"
_CD3_OF3_SIF="$_CD3_OF3_ROOT/runtime/of3_af3_refolding_env-cuda13.sif"
if [[ -f "$_CD3_OF3_SIF" ]]; then
    export AF3_IMAGE="$_CD3_OF3_SIF"
else
    unset AF3_IMAGE   # 交由 rfd4_env.sh 判定并打印“oracle 未安装”
fi

export APPTAINER_CACHEDIR="${APPTAINER_CACHEDIR:-$RFD4_TOOLS_ROOT/dist/apptainer_cache}"

# 把 AF3 资源路径 bind 进容器同路径：SIF 内可直接读取 CCD 与权重。
_add_apptainer_bind() {
    local spec="$1"
    case ";${APPTAINER_BIND_PATHS:-};" in
        *";$spec;"*) ;;
        *) APPTAINER_BIND_PATHS="${APPTAINER_BIND_PATHS:+$APPTAINER_BIND_PATHS;}$spec" ;;
    esac
}
[[ -d "$AF3_CCD_DIR" ]] && _add_apptainer_bind "$AF3_CCD_DIR:$AF3_CCD_DIR"
[[ -d "$AF3_MODEL_DIR" ]] && _add_apptainer_bind "$AF3_MODEL_DIR:$AF3_MODEL_DIR"
export APPTAINER_BIND_PATHS

# --- 3b. FoldSeek（结构聚类；Phase 5 evaluate 的 --cluster_with_foldseek 依赖） --
# 二进制由 tools/deps/foldseek 提供（release 10-941cd33，avx2 静态包）。
# 只在存在时导出，缺失即不设置 FOLDSEEK_EXEC，rfd4 侧会显式报错而不是静默出 NaN。
_FOLDSEEK_BIN="${RFD4_TOOLS_ROOT%/*}/deps/foldseek/bin/foldseek"
if [[ -x "$_FOLDSEEK_BIN" ]]; then
    export FOLDSEEK_EXEC="$_FOLDSEEK_BIN"
fi
unset _FOLDSEEK_BIN

# --- 4. CD3 自有可写目录 -----------------------------------------------------
export CD3_MSA_CACHE="$CD3_ENV_DIR/msa_cache"
export CD3_MSA_SERVICE="http://172.30.11.14:10001"
export CD3_CACHE_DIR="$CD3_ENV_DIR/cache"
export TORCH_COMPILE_CACHE_BLOB="$CD3_CACHE_DIR/torch_compile/blob"
export TRITON_CACHE_DIR="$CD3_CACHE_DIR/triton"
mkdir -p "$CD3_CACHE_DIR" "$CD3_MSA_CACHE" 2>/dev/null || true

# --- 5. 运行时公共变量 -------------------------------------------------------
export CLUSTER="local"
export PYTHONNOUSERSITE=1
export RFD4_ENV_FILE="$CD3_ENV_DIR/env.sh"

# --- 6. 清除外来 venv / PYTHONPATH 污染 --------------------------------------
if [[ -n "${VIRTUAL_ENV:-}" && "$VIRTUAL_ENV" != "$RFD4_VENV" ]]; then
    _cd3_old_bin="$VIRTUAL_ENV/bin"
    _cd3_path=":$PATH:"
    _cd3_path="${_cd3_path//:$_cd3_old_bin:/:}"
    _cd3_path="${_cd3_path#:}"
    PATH="${_cd3_path%:}"
    unset VIRTUAL_ENV _cd3_path
fi

if [[ -n "${PYTHONPATH:-}" ]]; then
    _cd3_pp=""
    IFS=':' read -ra _cd3_items <<< "$PYTHONPATH"
    for _cd3_p in "${_cd3_items[@]}"; do
        [[ -z "$_cd3_p" ]] && continue
        case "$_cd3_p" in
            */Protein_pridect/*|*/CD3-VHH/1_environment/src/*) continue ;;
        esac
        _cd3_pp="${_cd3_pp:+$_cd3_pp:}$_cd3_p"
    done
    if [[ -n "$_cd3_pp" ]]; then export PYTHONPATH="$_cd3_pp"; else unset PYTHONPATH; fi
    unset _cd3_pp _cd3_items _cd3_p
fi

# --- 7. 激活 RFD4 工具环境 ---------------------------------------------------
if [[ ! -x "$RFD4_VENV/bin/python" ]]; then
    echo "[CD3-ENV][FATAL] 工具 venv 缺失：$RFD4_VENV" >&2
    echo "                 请先运行：bash $CD3_ENV_DIR/setup_and_preflight.sh" >&2
    return 1 2>/dev/null || exit 1
fi
if [[ ! -f "$RFD4_TOOLS_ROOT/scripts/rfd4_env.sh" ]]; then
    echo "[CD3-ENV][FATAL] 工具入口脚本缺失：$RFD4_TOOLS_ROOT/scripts/rfd4_env.sh" >&2
    return 1 2>/dev/null || exit 1
fi

if [[ "${CD3_ENV_QUIET:-0}" == "1" ]]; then
    source "$RFD4_TOOLS_ROOT/scripts/rfd4_env.sh" >/dev/null 2>&1
else
    source "$RFD4_TOOLS_ROOT/scripts/rfd4_env.sh"
fi

# --- 8. source 后复核（rfd4_env.sh 用 :- 语义，不应覆盖上面的显式值） --------
export CUDA_VISIBLE_DEVICES="0,1,2,3"   # 双保险：任何后续脚本都拿不到 4-7
export PROJECT_ROOT="$RFD4_TOOLS_ROOT/src/RFD4-Proteina-main"

if [[ "${CD3_ENV_QUIET:-0}" != "1" ]]; then
    echo "── CD3-VHH ──────────────────────────────────────────────"
    echo "  project  : $CD3_ROOT"
    echo "  tools    : $RFD4_TOOLS_ROOT  (调用，不复制)"
    echo "  venv     : $VIRTUAL_ENV"
    echo "  GPU      : CUDA_VISIBLE_DEVICES=$CUDA_VISIBLE_DEVICES (4-7 禁止)"
    echo "  DATA_PATH: $DATA_PATH"
    echo "  HF_HOME  : $HF_HOME"
    echo "  AF3 权重 : $AF3_MODEL_DIR"
    echo "  AF3 CCD  : $AF3_CCD_DIR"
    echo "  AF3 镜像 : ${AF3_IMAGE:-<未部署>}"
    echo "  FoldSeek : ${FOLDSEEK_EXEC:-<未部署>}"
    echo "  MSA 服务 : $CD3_MSA_SERVICE"
    echo "  MSA 缓存 : $CD3_MSA_CACHE"
    echo "  CD3 缓存 : $CD3_CACHE_DIR"
    echo "─────────────────────────────────────────────────────────"
fi

unset _CD3_OF3_ROOT _CD3_OF3_SIF _cd3_old_bin 2>/dev/null || true
