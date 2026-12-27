#!/usr/bin/env bash
# =============================================================================
# CD3-VHH 环境体检（Pro 6000 / 8 卡平台）
#
# 与旧版 doctor.sh 的关系：旧版 doctor.sh / env.sh / setup_and_preflight.sh
# 保留不动（对应旧 H200 / 4 卡 / /home/usr001 平台）。本脚本只适配当前平台：
#   - 环境入口 env_p6000.sh（conda rfd4_py312 + /data1/lxg/RFD4-Proteina）
#   - GPU 全卡 0-7（8 张 RTX PRO 6000）
#   - AF3 资产从 RFD4-Proteina/.env.local 解析（与 rfd4-generate 一致）
#
# 用法：
#   bash doctor_p6000.sh            # 快速体检（<20s）
#   bash doctor_p6000.sh --full     # 追加 uv pip check + 官方 preflight + 容器内探针
#
# 覆盖七段：
#   1 环境解析与平台隔离   2 Python / 依赖 / CUDA
#   3 GPU 资源 0-7         4 模型权重与 AF3 资产
#   5 AF3 oracle 可调用性  6 MSA 服务
#   7 遗留副本与跨平台引用
# =============================================================================
set -uo pipefail

CD3_ENV_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CD3_ROOT="$(cd "$CD3_ENV_DIR/.." && pwd)"
ENV_SH="$CD3_ENV_DIR/env_p6000.sh"
CONDA_ENV="/data1/lxg/miniconda3/envs/rfd4_py312"
CONDA_BIN="$CONDA_ENV/bin"
EXPECTED_PY="$CONDA_BIN/python"
EXPECTED_GPUS="0,1,2,3,4,5,6,7"
FULL=0
[[ "${1:-}" == "--full" ]] && FULL=1

PASS=0; FAIL=0; WARN=0
ok()   { printf '  [ OK ] %s\n' "$*"; PASS=$((PASS+1)); }
bad()  { printf '  [FAIL] %s\n' "$*"; FAIL=$((FAIL+1)); }
warn() { printf '  [WARN] %s\n' "$*"; WARN=$((WARN+1)); }
section() { printf '\n[%s] %s\n' "$1" "$2"; }

# --- 0. 加载环境 -------------------------------------------------------------
if [[ ! -f "$ENV_SH" ]]; then
    echo "[FATAL] 缺少环境入口：$ENV_SH" >&2
    exit 1
fi
if ! source "$ENV_SH"; then
    echo "[FATAL] 无法加载 $ENV_SH" >&2
    exit 1
fi
RFD4_ROOT="${RFD4_PROJECT_ROOT:-/data1/lxg/RFD4-Proteina}"

# 与 rfd4-generate 的运行时一致：解析 RFD4-Proteina/.env.local（补齐 AF3_* 等）
if [[ -f "$PROJECT_ROOT/scripts/load_local_env.sh" ]]; then
    # shellcheck disable=SC1091
    source "$PROJECT_ROOT/scripts/load_local_env.sh" >/dev/null 2>&1 || true
fi

echo "============================================================"
echo " CD3-VHH 环境体检（Pro 6000 / 8 卡）  $(date '+%F %T')"
echo "============================================================"

# =============================================================================
section "1/7" "环境解析与平台隔离"
# =============================================================================
[[ "${RFD4_ENV_FILE:-}" == "$CD3_ENV_DIR/env_p6000.sh" ]] \
    && ok "RFD4_ENV_FILE = $RFD4_ENV_FILE" \
    || bad "RFD4_ENV_FILE=${RFD4_ENV_FILE:-<空>}，期望 $CD3_ENV_DIR/env_p6000.sh"

py_bin="$(command -v python 2>/dev/null || true)"
case "$py_bin" in
    "$EXPECTED_PY") ok "python -> conda rfd4_py312 ($py_bin)" ;;
    "") bad "PATH 中找不到 python" ;;
    *) bad "python -> $py_bin（期望 $EXPECTED_PY）" ;;
esac

sys_prefix="$( cd /tmp && python -c 'import sys;print(sys.prefix)' 2>/dev/null || true )"
[[ "$sys_prefix" == "$CONDA_ENV" ]] \
    && ok "sys.prefix = $sys_prefix" \
    || bad "sys.prefix=${sys_prefix:-<无法执行>}，期望 $CONDA_ENV"

for c in rfd4-generate rfd4-evaluate; do
    p="$(command -v "$c" 2>/dev/null || true)"
    case "$p" in
        "$CONDA_BIN/$c") ok "$c -> conda rfd4_py312" ;;
        "") bad "$c 不在 PATH" ;;
        *) bad "$c -> $p（应来自 conda rfd4_py312）" ;;
    esac
done

if [[ "${PROJECT_ROOT:-}" == "$RFD4_ROOT" && -f "$PROJECT_ROOT/pyproject.toml" ]]; then
    ok "PROJECT_ROOT = $PROJECT_ROOT"
else
    bad "PROJECT_ROOT=${PROJECT_ROOT:-<空>}（期望 $RFD4_ROOT）"
fi

if [[ "${DATA_PATH:-}" == "$PROJECT_ROOT/data_path" && -d "$DATA_PATH" ]]; then
    ok "DATA_PATH = $DATA_PATH"
else
    bad "DATA_PATH=${DATA_PATH:-<空>}（期望 $PROJECT_ROOT/data_path）"
fi

case ":$PATH:" in
    *"/home/usr001"*|*"Protein_pridect"*) bad "PATH 含旧平台 / Protein_pridect 残留条目" ;;
    *) ok "PATH 无旧平台 / Protein_pridect 条目" ;;
esac
case ":$PATH:" in
    *"$CD3_ENV_DIR/.venv"*|*"$CD3_ENV_DIR/src"*) warn "PATH 残留已废弃副本目录（重开终端即可清除）" ;;
    *) ok "PATH 无 1_environment 遗留副本残留" ;;
esac
if [[ -n "${PYTHONPATH:-}" ]]; then
    case "$PYTHONPATH" in
        *"/home/usr001"*|*Protein_pridect*|*"$CD3_ENV_DIR/src"*)
            bad "PYTHONPATH 含旧平台 / 跨项目路径：$PYTHONPATH" ;;
        *) warn "PYTHONPATH 非空（已确认无旧平台路径）：$PYTHONPATH" ;;
    esac
else
    ok "PYTHONPATH 为空（无旧平台污染）"
fi

# =============================================================================
section "2/7" "Python / 依赖 / CUDA"
# =============================================================================
py_ver="$( cd /tmp && python -c 'import sys;print(".".join(map(str,sys.version_info[:3])))' 2>/dev/null )"
[[ "$py_ver" == 3.12.* ]] && ok "Python $py_ver" || bad "Python 版本异常：${py_ver:-<无法执行>}"

probe_out="$( cd /tmp && python - <<'PY' 2>&1
import os

def ok(m):  print("  [ OK ] " + m)
def bad(m): print("  [FAIL] " + m)

legacy_src = os.path.realpath(os.path.join(os.environ.get("CD3_ENV_DIR", ""), "src"))
proj_src = os.path.realpath(os.path.join(os.environ.get("RFD4_PROJECT_ROOT", ""), "src"))

try:
    import torch
    ok(f"torch {torch.__version__} (cuda {torch.version.cuda})")
    if not torch.cuda.is_available():
        bad("CUDA 不可用")
    else:
        n = torch.cuda.device_count()
        if n != 8:
            bad(f"可见 GPU 数 {n}，期望 8（0-7 全卡）")
        else:
            ok(f"可见 8 卡：{torch.cuda.get_device_name(0)}")
            try:
                t = torch.ones(1024, device="cuda:0", dtype=torch.bfloat16)
                if float(t.sum().item()) == 1024.0:
                    ok("cuda:0 bf16 张量运算通过")
                else:
                    bad("cuda:0 张量结果异常")
            except Exception as e:
                bad(f"cuda:0 张量运算失败：{e}")
except Exception as e:
    bad(f"torch 导入失败：{type(e).__name__}: {e}")

try:
    import numpy
    ok(f"numpy {numpy.__version__}")
except Exception as e:
    bad(f"numpy 导入失败：{type(e).__name__}: {e}")

try:
    import rfproteina
    from importlib.metadata import version
    f = os.path.realpath(rfproteina.__file__)
    if f.startswith(legacy_src + os.sep):
        bad(f"rfproteina 来自已废弃副本：{f}")
    elif f.startswith(proj_src + os.sep):
        ok(f"rfproteina {version('rfd4-proteina')} @ {f}")
    else:
        bad(f"rfproteina 来源异常：{f}（期望 $RFD4_PROJECT_ROOT/src/ 下）")
    ok(f"atomworks {version('atomworks')}")
except Exception as e:
    bad(f"rfproteina 导入失败：{type(e).__name__}: {e}")
PY
)"
printf '%s\n' "$probe_out"
PASS=$((PASS + $(printf '%s\n' "$probe_out" | grep -c '\[ OK \]' || true)))
FAIL=$((FAIL + $(printf '%s\n' "$probe_out" | grep -c '\[FAIL\]' || true)))

# =============================================================================
section "3/7" "GPU 资源（全卡 0-7）"
# =============================================================================
if [[ "${CUDA_VISIBLE_DEVICES:-}" == "$EXPECTED_GPUS" ]]; then
    ok "CUDA_VISIBLE_DEVICES=$CUDA_VISIBLE_DEVICES"
else
    bad "CUDA_VISIBLE_DEVICES=${CUDA_VISIBLE_DEVICES:-<空>}，期望 $EXPECTED_GPUS"
fi
[[ "${CUDA_DEVICE_ORDER:-}" == "PCI_BUS_ID" ]] \
    && ok "CUDA_DEVICE_ORDER=PCI_BUS_ID" \
    || warn "CUDA_DEVICE_ORDER=${CUDA_DEVICE_ORDER:-<空>}（期望 PCI_BUS_ID）"

if command -v nvidia-smi >/dev/null 2>&1; then
    n_gpu="$(nvidia-smi -L 2>/dev/null | grep -c '^GPU ' || true)"
    [[ "$n_gpu" == "8" ]] && ok "nvidia-smi -L 返回 8 卡" || bad "nvidia-smi -L 返回 ${n_gpu} 卡（期望 8）"
    gpu_csv="$(nvidia-smi -i 0,1,2,3,4,5,6,7 --query-gpu=index,memory.used,memory.total --format=csv,noheader,nounits 2>/dev/null)"
    n_rows="$(printf '%s\n' "$gpu_csv" | grep -c .)"
    if [[ "$n_rows" == "8" ]]; then
        ok "nvidia-smi -i 0,...,7 返回 8 卡"
        printf '%s\n' "$gpu_csv" | while IFS= read -r line; do
            echo "         gpu[$line] (used,total MiB)"
        done
    else
        bad "nvidia-smi -i 0,...,7 返回 ${n_rows} 行（期望 8）"
    fi
else
    bad "nvidia-smi 不可用"
fi

# =============================================================================
section "4/7" "模型权重与 AF3 资产"
# =============================================================================
# 4.1 本机模型 bundle（RFD4-Proteina/checkpoint）
bdir="$PROJECT_ROOT/checkpoint"
if [[ -f "$bdir/config.json" ]]; then
    has_ae="$(python - "$bdir/config.json" <<'PY'
import json,sys
c=json.load(open(sys.argv[1]))
cfg=c.get("config") if isinstance(c.get("config"), dict) else c
print("yes" if "autoencoder_config" in cfg else "no")
PY
)"
    wcount="$(find "$bdir" -maxdepth 1 -name '*.safetensors' 2>/dev/null | wc -l)"
    wbytes="$(find "$bdir" -maxdepth 1 -name '*.safetensors' -exec stat -Lc %s {} + 2>/dev/null | awk '{s+=$1} END{print s+0}')"
    if [[ "$has_ae" == "yes" && "$wcount" -ge 1 && "$wbytes" -gt 500000000 ]]; then
        wsum="$(awk -v b="$wbytes" 'BEGIN{printf "%.2f GiB", b/1073741824}')"
        ok "模型 bundle 完整：$bdir（autoencoder_config 在 config.json，${wcount} 个 safetensors，${wsum}）"
    else
        bad "模型 bundle 不完整：$bdir（autoencoder_config=$has_ae, safetensors=$wcount, bytes=$wbytes）"
    fi
else
    bad "模型 bundle 缺失：$bdir/config.json"
fi

# 4.2 HF 缓存（rfd4-generate / 官方 preflight 通过 snapshot_download 解析模型）
if [[ -r "${HF_HOME:-}" ]]; then
    snap="$(find "$HF_HOME/hub/models--nvidia--RFD4-Proteina/snapshots" -mindepth 1 -maxdepth 1 -type d 2>/dev/null | head -1)"
    if [[ -n "$snap" && -f "$snap/config.json" && -f "$snap/model.safetensors" ]]; then
        ok "HF 缓存可读：$snap"
    else
        warn "HF_HOME 可读但无 RFD4-Proteina 快照：$HF_HOME（HF_HUB_OFFLINE=${HF_HUB_OFFLINE:-<空>}）"
    fi
else
    bad "HF_HOME 不可读：${HF_HOME:-<空>}（当前用户 $(id -un)）→ rfd4-generate / 官方 preflight 的 snapshot_download 会报 LocalEntryNotFoundError；需修复权限/软链，或覆盖 hf_ckpt_path"
fi

# 4.3 原生 AF3 权重（来自 RFD4-Proteina/.env.local）
if [[ -n "${AF3_MODEL_DIR:-}" ]]; then
    wfile=""
    if [[ -f "$AF3_MODEL_DIR/af3.bin" ]]; then
        wfile="$AF3_MODEL_DIR/af3.bin"
    elif [[ -f "$AF3_MODEL_DIR/af3.bin.zst" ]]; then
        wfile="$AF3_MODEL_DIR/af3.bin.zst"
    fi
    if [[ -n "$wfile" ]]; then
        sz=$(stat -Lc %s "$wfile")
        szg=$(awk -v s="$sz" 'BEGIN{printf "%.2f", s/1073741824}')
        if [[ "$sz" -gt 1000000000 ]]; then
            ok "AF3 权重完整：$wfile (${szg} GiB)"
        else
            bad "AF3 权重体积异常：$wfile (${szg} GiB)"
        fi
    else
        bad "AF3 权重缺失：$AF3_MODEL_DIR（期望 af3.bin 或 af3.bin.zst）"
    fi
    if [[ -f "$AF3_MODEL_DIR/of3_ported_weights.provenance.json" ]]; then
        warn "AF3_MODEL_DIR 含 OF3 provenance（当前为转换权重，非原生 AF3）"
    else
        ok "AF3_MODEL_DIR 为原生 AF3 权重家族（无 OF3 provenance）"
    fi
else
    bad "AF3_MODEL_DIR 未设置（检查 env_p6000.sh / RFD4-Proteina/.env.local）"
fi

# 4.4 AF3 CCD（当前平台未配置，属可选；atomworks 走 Biotite 内置 CCD）
if [[ -n "${AF3_CCD_DIR:-}" && -f "$AF3_CCD_DIR/components.cif" ]]; then
    nblk=$(grep -c '^data_' "$AF3_CCD_DIR/components.cif" 2>/dev/null || echo 0)
    if [[ "$nblk" -ge 20 ]]; then
        ok "af3_ccd 可用：components.cif（${nblk} 个组件）"
    else
        warn "af3_ccd/components.cif 仅 ${nblk} 个组件"
    fi
    [[ "${LIBCIFPP_DATA_DIR:-}" == "$AF3_CCD_DIR" ]] \
        && ok "LIBCIFPP_DATA_DIR 已指向 af3_ccd" \
        || warn "LIBCIFPP_DATA_DIR=${LIBCIFPP_DATA_DIR:-<空>}"
else
    warn "未配置 AF3_CCD_DIR/components.cif（不影响本地生成；启用 AF3 oracle 时再补）"
fi

# 4.5 AF3 runtime（SIF 镜像 + JAX 编译缓存）
if [[ -n "${AF3_IMAGE:-}" && -f "$AF3_IMAGE" ]]; then
    ssz=$(stat -c %s "$AF3_IMAGE"); ssg=$(awk -v s="$ssz" 'BEGIN{printf "%.2f", s/1073741824}')
    [[ "$ssz" -gt 2000000000 ]] && ok "AF3 运行镜像完整：$AF3_IMAGE (${ssg} GiB)" \
                               || bad "AF3 运行镜像体积异常：${ssg} GiB"
else
    bad "AF3_IMAGE 缺失：${AF3_IMAGE:-<空>}（OF3 runtime SIF）"
fi
if [[ -n "${AF3_JAX_CACHE_DIR:-}" ]]; then
    if [[ -d "$AF3_JAX_CACHE_DIR" ]]; then
        [[ -w "$AF3_JAX_CACHE_DIR" ]] \
            && ok "AF3 JAX 缓存可写：$AF3_JAX_CACHE_DIR" \
            || warn "AF3 JAX 缓存不可写：$AF3_JAX_CACHE_DIR"
    else
        bad "AF3_JAX_CACHE_DIR 不存在：$AF3_JAX_CACHE_DIR"
    fi
else
    bad "AF3_JAX_CACHE_DIR 未设置"
fi
of3_prov="$DATA_PATH/openfold3/weights/of3_ported_weights.provenance.json"
[[ -f "$of3_prov" ]] && ok "OF3 转换权重 provenance 存在（备用 oracle 可用）" \
                     || warn "OF3 转换权重未部署（openfold3/weights 为空，仅原生 AF3 权重可用）"

# 4.6 MSA 缓存
if [[ -d "$CD3_MSA_CACHE" ]]; then
    a3m_n=$(find "$CD3_MSA_CACHE" -maxdepth 1 -name '*.a3m' 2>/dev/null | wc -l)
    if [[ -w "$CD3_MSA_CACHE" ]]; then
        ok "MSA 缓存可写：$CD3_MSA_CACHE（${a3m_n} 条 a3m）"
    else
        bad "MSA 缓存不可写：$CD3_MSA_CACHE"
    fi
else
    bad "MSA 缓存目录缺失：$CD3_MSA_CACHE"
fi

# =============================================================================
section "5/7" "AF3 refolding oracle 可调用性"
# =============================================================================
if command -v apptainer >/dev/null 2>&1; then
    ok "apptainer $(apptainer --version 2>/dev/null | awk '{print $3}')"
else
    bad "apptainer 不可用（AF3 oracle 依赖容器运行时）"
fi

if [[ -n "${AF3_IMAGE:-}" && -f "$AF3_IMAGE" ]]; then
    if command -v apptainer >/dev/null 2>&1; then
        if timeout 60 apptainer inspect "$AF3_IMAGE" >/dev/null 2>&1; then
            ok "SIF 可被 apptainer 解析"
        else
            bad "SIF 无法被 apptainer 解析"
        fi
        binds=(--bind "$AF3_MODEL_DIR:$AF3_MODEL_DIR")
        [[ -n "${AF3_CCD_DIR:-}" && -d "${AF3_CCD_DIR:-}" ]] && binds+=(--bind "$AF3_CCD_DIR:$AF3_CCD_DIR")
        probe_cmd="test -f '$AF3_MODEL_DIR/af3.bin' -o -f '$AF3_MODEL_DIR/af3.bin.zst' && echo WEIGHTS_OK"
        if [[ -n "${AF3_CCD_DIR:-}" && -d "${AF3_CCD_DIR:-}" ]]; then
            probe_cmd="$probe_cmd; test -f '$AF3_CCD_DIR/components.cif' && echo CCD_OK"
        fi
        probe_out="$(timeout 120 apptainer exec "${binds[@]}" "$AF3_IMAGE" bash -c "$probe_cmd" 2>/dev/null)"
        if printf '%s\n' "$probe_out" | grep -q WEIGHTS_OK; then
            ok "容器内可见 AF3 权重（$AF3_MODEL_DIR）"
        else
            bad "容器内看不到 AF3 权重（bind 失败）"
        fi
        if [[ -n "${AF3_CCD_DIR:-}" && -d "${AF3_CCD_DIR:-}" ]]; then
            if printf '%s\n' "$probe_out" | grep -q CCD_OK; then
                ok "容器内可见 af3_ccd/components.cif"
            else
                bad "容器内看不到 af3_ccd（bind 失败）"
            fi
        fi
        if [[ "$FULL" == "1" ]]; then
            if timeout 180 apptainer exec --nv "$AF3_IMAGE" python -c "import alphafold3; print('alphafold3 import ok')" 2>/dev/null | grep -q 'import ok'; then
                ok "容器内 alphafold3 可导入"
            else
                warn "容器内 alphafold3 导入探测失败（不影响宿主侧打包）"
            fi
        fi
    fi
else
    bad "AF3_IMAGE 未设置，无法探测容器"
fi

if ( cd /tmp && python - <<'PY' >/dev/null 2>&1
from rfproteina.af3.af3_apptainer import build_apptainer_fold_command
cmd = build_apptainer_fold_command(manifest_path="/tmp/_probe.json", gpu_device=0, save_full_outputs=False)
assert cmd[0] == "apptainer" and "--nv" in cmd
PY
); then
    ok "af3_apptainer 命令构建成功（三要素齐备）"
else
    bad "af3_apptainer 命令构建失败（缺 AF3_IMAGE / AF3_JAX_CACHE_DIR / AF3_MODEL_DIR）"
fi

# =============================================================================
section "6/7" "MSA 服务"
# =============================================================================
if [[ -z "${CD3_MSA_SERVICE:-}" ]]; then
    warn "CD3_MSA_SERVICE 未配置（env_p6000.sh 未导出；如需在线 MSA 请补齐）"
elif command -v curl >/dev/null 2>&1; then
    hz="$(curl -s -m 8 "$CD3_MSA_SERVICE/api/healthz" 2>/dev/null)"
    case "$hz" in
        *'"ok":true'*) ok "健康：$CD3_MSA_SERVICE/api/healthz -> $hz" ;;
        "") bad "无法连接 MSA 服务：$CD3_MSA_SERVICE" ;;
        *) warn "MSA 服务响应异常：$hz" ;;
    esac
    st="$(curl -s -m 8 "$CD3_MSA_SERVICE/api/stats" 2>/dev/null)"
    if [[ -n "$st" ]]; then
        echo "$st" | python -c '
import json,sys
d=json.load(sys.stdin)
db=",".join(k for k,v in d.get("databases",{}).items() if v.get("ready"))
print(f"         queue={d.get(\"queue_depth\")} workers={d.get(\"workers\",{}).get(\"max_concurrent\")} dbs_ready={db}")
' 2>/dev/null || true
    fi
else
    bad "curl 不可用，无法探测 MSA 服务"
fi

# =============================================================================
section "7/7" "遗留副本与跨平台引用"
# =============================================================================
legacy_hit=0
for d in .venv src python uv_cache data_path hf_cache models; do
    if [[ -e "$CD3_ENV_DIR/$d" ]]; then
        warn "遗留副本：1_environment/$d"
        legacy_hit=1
    fi
done
[[ "$legacy_hit" == 0 ]] && ok "1_environment 无遗留副本目录"

# 忽略：logs、0_campaign_ledger（历史归档快照）、1_environment 下保留的旧平台脚本
old_list="$(grep -rIl '/home/usr001' "$CD3_ROOT" --include='*.sh' --include='*.py' \
    --exclude-dir=logs --exclude-dir=0_campaign_ledger 2>/dev/null \
    | grep -v \
        -e "$CD3_ENV_DIR/env.sh" \
        -e "$CD3_ENV_DIR/doctor.sh" \
        -e "$CD3_ENV_DIR/doctor_p6000.sh" \
        -e "$CD3_ENV_DIR/setup_and_preflight.sh" || true)"
if [[ -n "$old_list" ]]; then
    n_old="$(printf '%s\n' "$old_list" | grep -c .)"
    warn "仍有 ${n_old} 个业务脚本含旧平台路径（/home/usr001，多为历史默认值/回退，按需更新）"
    printf '%s\n' "$old_list" | sed -n '1,5p' | sed 's/^/         /'
    [[ "$n_old" -gt 5 ]] && echo "         ...（省略其余 $((n_old-5)) 个）"
else
    ok "业务脚本无旧平台路径硬引用"
fi

# =============================================================================
if [[ "$FULL" == "1" ]]; then
    section "full" "深度校验"
    if command -v uv >/dev/null 2>&1; then
        if uv pip check --python "$(command -v python)" >/tmp/.cd3_pipcheck.$$ 2>&1; then
            ok "uv pip check 通过"
        else
            bad "uv pip check 失败"; tail -5 /tmp/.cd3_pipcheck.$$ | sed 's/^/         /'
        fi
        rm -f /tmp/.cd3_pipcheck.$$
    else
        warn "uv 不可用，跳过依赖一致性检查"
    fi

    echo "  ... 运行官方 skill preflight（约 20-60s）"
    if bash "$PROJECT_ROOT/skills/rfd4-proteina-setup/scripts/preflight.sh" >/tmp/.cd3_preflight.$$ 2>&1 \
         && grep -q "PREFLIGHT PASSED" /tmp/.cd3_preflight.$$; then
        ok "官方 preflight：PREFLIGHT PASSED"
    else
        bad "官方 preflight 未通过"
        tail -15 /tmp/.cd3_preflight.$$ | sed 's/^/         /'
    fi
    rm -f /tmp/.cd3_preflight.$$
fi

# --- 汇总 --------------------------------------------------------------------
echo
echo "============================================================"
printf " 结果：%d 通过 / %d 失败 / %d 警告\n" "$PASS" "$FAIL" "$WARN"
if [[ "$FAIL" -eq 0 ]]; then
    echo " ENV CHECK PASSED"
    echo "============================================================"
    exit 0
else
    echo " ENV CHECK FAILED"
    echo "============================================================"
    exit 1
fi
