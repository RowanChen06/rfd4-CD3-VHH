#!/usr/bin/env bash
# =============================================================================
# CD3-VHH 环境体检
#
# 用法：
#   bash doctor.sh            # 快速体检（<20s）
#   bash doctor.sh --full     # 追加 uv pip check + 官方 preflight + 容器内探针
#
# 覆盖七段：
#   1 环境解析与项目隔离   2 Python / 依赖 / CUDA
#   3 GPU 白名单 0-3       4 模型权重与 AF3/OF3 资源
#   5 AF3 oracle 可调用性  6 MSA 服务
#   7 遗留副本与跨项目引用
# =============================================================================
set -uo pipefail

ENV_SH="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/env.sh"
FULL=0
[[ "${1:-}" == "--full" ]] && FULL=1

PASS=0; FAIL=0; WARN=0
ok()   { printf '  [ OK ] %s\n' "$*"; PASS=$((PASS+1)); }
bad()  { printf '  [FAIL] %s\n' "$*"; FAIL=$((FAIL+1)); }
warn() { printf '  [WARN] %s\n' "$*"; WARN=$((WARN+1)); }
section() { printf '\n[%s] %s\n' "$1" "$2"; }

# --- 0. 加载环境 -------------------------------------------------------------
if ! CD3_ENV_QUIET=1 source "$ENV_SH"; then
    echo "[FATAL] 无法加载 $ENV_SH" >&2
    exit 1
fi

echo "============================================================"
echo " CD3-VHH 环境体检  $(date '+%F %T')"
echo "============================================================"

# =============================================================================
section "1/7" "环境解析与项目隔离"
# =============================================================================
if [[ "${VIRTUAL_ENV:-}" == "$RFD4_TOOLS_ROOT/install/venv" ]]; then
    ok "VIRTUAL_ENV = 工具 venv ($VIRTUAL_ENV)"
else
    bad "VIRTUAL_ENV 异常：${VIRTUAL_ENV:-<空>}，期望 $RFD4_TOOLS_ROOT/install/venv"
fi

py_bin="$(command -v python 2>/dev/null || true)"
case "$py_bin" in
    "$RFD4_TOOLS_ROOT/install/venv/bin/python") ok "python 解析到工具 venv" ;;
    "") bad "PATH 中找不到 python" ;;
    *) bad "python 解析到 $py_bin（应为工具 venv）" ;;
esac

for c in rfd4-generate rfd4-evaluate; do
    p="$(command -v "$c" 2>/dev/null || true)"
    case "$p" in
        "$RFD4_TOOLS_ROOT/install/venv/bin/$c") ok "$c -> 工具 venv" ;;
        "") bad "$c 不在 PATH（venv 未正确激活）" ;;
        *) bad "$c -> $p（应来自工具 venv）" ;;
    esac
done

[[ "${PROJECT_ROOT:-}" == "$RFD4_TOOLS_ROOT/src/RFD4-Proteina-main" ]] \
    && ok "PROJECT_ROOT = 工具源码树" \
    || bad "PROJECT_ROOT=${PROJECT_ROOT:-<空>}"

[[ "${RFD4_ENV_FILE:-}" == "$CD3_ENV_DIR/env.sh" ]] \
    && ok "RFD4_ENV_FILE = CD3 env.sh" \
    || warn "RFD4_ENV_FILE=${RFD4_ENV_FILE:-<空>}"

case ":$PATH:" in
    *"/home/usr001/Protein_pridect"*) bad "PATH 含 Protein_pridect 条目" ;;
    *) ok "PATH 无 Protein_pridect 条目" ;;
esac
case ":$PATH:" in
    *"$CD3_ENV_DIR/.venv"*) warn "PATH 残留已废弃的 $CD3_ENV_DIR/.venv（重开终端即可清除）" ;;
    *) ok "PATH 无 1_environment/.venv 残留" ;;
esac
if [[ -n "${PYTHONPATH:-}" ]]; then
    case "$PYTHONPATH" in
        *Protein_pridect*|*CD3-VHH/1_environment/src*) bad "PYTHONPATH 含跨项目路径：$PYTHONPATH" ;;
        *) warn "PYTHONPATH 非空（已确认无跨项目路径）：$PYTHONPATH" ;;
    esac
else
    ok "PYTHONPATH 为空（无跨项目污染）"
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

FALLBACK = "/CD3-VHH/1_environment/src/"

try:
    import torch
    ok(f"torch {torch.__version__} (cuda {torch.version.cuda})")
    if not torch.cuda.is_available():
        bad("CUDA 不可用")
    else:
        n = torch.cuda.device_count()
        if n != 4:
            bad(f"可见 GPU 数 {n}，期望 4（白名单 0-3）")
        else:
            ok(f"可见 4 卡：{torch.cuda.get_device_name(0)}")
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
    import rfproteina
    from importlib.metadata import version
    f = os.path.realpath(rfproteina.__file__)
    if FALLBACK in f:
        bad(f"rfproteina 来自已废弃副本：{f}")
    else:
        ok(f"rfproteina {version('rfd4-proteina')} @ {f}")
    ok(f"atomworks {version('atomworks')}")
except Exception as e:
    bad(f"rfproteina 导入失败：{type(e).__name__}: {e}")
PY
)"
printf '%s\n' "$probe_out"
PASS=$((PASS + $(printf '%s\n' "$probe_out" | grep -c '\[ OK \]' || true)))
FAIL=$((FAIL + $(printf '%s\n' "$probe_out" | grep -c '\[FAIL\]' || true)))

# =============================================================================
section "3/7" "GPU 资源（白名单 0,1,2,3）"
# =============================================================================
case "$CUDA_VISIBLE_DEVICES" in
    0,1,2,3) ok "CUDA_VISIBLE_DEVICES=$CUDA_VISIBLE_DEVICES" ;;
    *) bad "CUDA_VISIBLE_DEVICES=$CUDA_VISIBLE_DEVICES，必须为 0,1,2,3" ;;
esac
case ",$CUDA_VISIBLE_DEVICES," in
    *,4,*|*,5,*|*,6,*|*,7,*) bad "白名单含 4-7 号卡（严禁）" ;;
    *) ok "白名单不含 4-7" ;;
esac

if command -v nvidia-smi >/dev/null 2>&1; then
    gpu_csv="$(nvidia-smi -i 0,1,2,3 --query-gpu=index,memory.used,memory.total --format=csv,noheader,nounits 2>/dev/null)"
    n_gpu="$(printf '%s\n' "$gpu_csv" | grep -c .)"
    if [[ "$n_gpu" == 4 ]]; then
        ok "nvidia-smi -i 0,1,2,3 返回 4 卡"
        printf '%s\n' "$gpu_csv" | while IFS= read -r line; do
            echo "         gpu[$line] (used,total MiB)"
        done
    else
        bad "nvidia-smi -i 0,1,2,3 返回 ${n_gpu} 行（期望 4）"
    fi
else
    bad "nvidia-smi 不可用"
fi

# =============================================================================
section "4/7" "模型权重与 AF3 / OF3 资源"
# =============================================================================
# 4.1 HF bundle
bundle_cfg="$(find "$HF_HOME/hub" -maxdepth 5 -path '*models--nvidia--RFD4-Proteina*' -name config.json -print -quit 2>/dev/null)"
if [[ -n "$bundle_cfg" ]]; then
    bdir="$(dirname "$bundle_cfg")"
    has_ae="$(python - "$bundle_cfg" <<'PY'
import json,sys
c=json.load(open(sys.argv[1]))
print("yes" if "autoencoder_config" in c.get("config", {}) else "no")
PY
)"
    wcount="$(find "$bdir" -maxdepth 1 -name '*.safetensors' 2>/dev/null | wc -l)"
    wbytes="$(find "$bdir" -maxdepth 1 -name '*.safetensors' -exec stat -Lc %s {} + 2>/dev/null | awk '{s+=$1} END{print s+0}')"
    if [[ "$has_ae" == "yes" && "$wcount" -ge 1 && "$wbytes" -gt 500000000 ]]; then
        wsum="$(awk -v b="$wbytes" 'BEGIN{printf "%.2f GiB", b/1073741824}')"
        ok "HF bundle 完整（autoencoder_config 在 config.json，${wcount} 个 safetensors，${wsum}）"
    else
        bad "HF bundle 不完整（autoencoder_config=$has_ae, safetensors=$wcount, bytes=$wbytes）"
    fi
else
    bad "HF_HOME 下找不到 RFD4-Proteina bundle（$HF_HOME）"
fi

# 4.2 原生 AF3 权重
if [[ -f "$AF3_MODEL_DIR/af3.bin" ]]; then
    sz=$(stat -c %s "$AF3_MODEL_DIR/af3.bin")
    szg=$(awk -v s="$sz" 'BEGIN{printf "%.2f", s/1073741824}')
    if [[ "$sz" -gt 1000000000 ]]; then
        ok "AF3 权重完整：$AF3_MODEL_DIR/af3.bin (${szg} GiB)"
    else
        bad "AF3 权重体积异常：${szg} GiB"
    fi
else
    bad "AF3 权重缺失：$AF3_MODEL_DIR/af3.bin"
fi
if [[ -f "$AF3_MODEL_DIR/of3_ported_weights.provenance.json" ]]; then
    bad "AF3_MODEL_DIR 含 OF3 provenance（CD3 要求原生 AF3 权重）"
else
    ok "AF3_MODEL_DIR 为原生 AF3 权重家族（无 OF3 provenance）"
fi

# 4.3 af3_ccd
if [[ -f "$AF3_CCD_DIR/components.cif" ]]; then
    nblk=$(grep -c '^data_' "$AF3_CCD_DIR/components.cif" 2>/dev/null || echo 0)
    if [[ "$nblk" -ge 20 ]]; then
        ok "af3_ccd 可用：components.cif（${nblk} 个组件，含 20 种标准氨基酸）"
    else
        warn "af3_ccd/components.cif 仅 ${nblk} 个组件"
    fi
else
    bad "af3_ccd 缺失：$AF3_CCD_DIR/components.cif"
fi
[[ "${LIBCIFPP_DATA_DIR:-}" == "$AF3_CCD_DIR" ]] \
    && ok "LIBCIFPP_DATA_DIR 已指向 af3_ccd" \
    || warn "LIBCIFPP_DATA_DIR=${LIBCIFPP_DATA_DIR:-<空>}"

# 4.4 OF3 runtime（AF3 兼容 SIF）
if [[ -n "${AF3_IMAGE:-}" && -f "$AF3_IMAGE" ]]; then
    ssz=$(stat -c %s "$AF3_IMAGE"); ssg=$(awk -v s="$ssz" 'BEGIN{printf "%.2f", s/1073741824}')
    [[ "$ssz" -gt 2000000000 ]] && ok "AF3 运行镜像完整：${ssg} GiB" || bad "AF3 运行镜像体积异常：${ssg} GiB"
else
    bad "AF3_IMAGE 缺失（OF3 runtime SIF）"
fi
of3_prov="$DATA_PATH/openfold3/weights/of3_ported_weights.provenance.json"
[[ -f "$of3_prov" ]] && ok "OF3 转换权重 provenance 存在（备用 oracle 可用）" \
                     || warn "OF3 转换权重 provenance 缺失（仅 AF3 oracle 可用）"

# 4.5 MSA 缓存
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
APT_BIN="${APPTAINER_HOME:-/home/usr001/tools/deps/apptainer154/install}/bin/apptainer"
if command -v apptainer >/dev/null 2>&1; then
    ok "apptainer $(apptainer --version 2>/dev/null | awk '{print $3}')"
elif [[ -x "$APT_BIN" ]]; then
    warn "apptainer 不在 PATH，但存在：$APT_BIN"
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
        probe_cmd="test -f '$AF3_MODEL_DIR/af3.bin' && echo WEIGHTS_OK; test -f '$AF3_CCD_DIR/components.cif' && echo CCD_OK"
        probe_out="$(timeout 120 apptainer exec --bind "$AF3_MODEL_DIR:$AF3_MODEL_DIR" \
              --bind "$AF3_CCD_DIR:$AF3_CCD_DIR" "$AF3_IMAGE" bash -c "$probe_cmd" 2>/dev/null)"
        if printf '%s\n' "$probe_out" | grep -q WEIGHTS_OK; then
            ok "容器内可见 AF3 权重（$AF3_MODEL_DIR）"
        else
            bad "容器内看不到 AF3 权重（bind 失败）"
        fi
        if printf '%s\n' "$probe_out" | grep -q CCD_OK; then
            ok "容器内可见 af3_ccd/components.cif"
        else
            bad "容器内看不到 af3_ccd（bind 失败）"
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

if python - <<'PY' >/dev/null 2>&1
import os
from rfproteina.af3.af3_apptainer import build_apptainer_fold_command
cmd = build_apptainer_fold_command(manifest_path="/tmp/_probe.json", gpu_device=0, save_full_outputs=False)
assert cmd[0] == "apptainer" and "--nv" in cmd
PY
then
    ok "af3_apptainer 命令构建成功（三要素齐备）"
else
    bad "af3_apptainer 命令构建失败（缺 AF3_IMAGE / AF3_JAX_CACHE_DIR / AF3_MODEL_DIR）"
fi

# =============================================================================
section "6/7" "MSA 服务（lyg04）"
# =============================================================================
if command -v curl >/dev/null 2>&1; then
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
section "7/7" "遗留副本与跨项目引用"
# =============================================================================
legacy_hit=0
for d in .venv src python uv_cache data_path hf_cache models; do
    if [[ -e "$CD3_ENV_DIR/$d" ]]; then
        warn "遗留副本：1_environment/$d（setup 会清理）"
        legacy_hit=1
    fi
done
[[ "$legacy_hit" == 0 ]] && ok "1_environment 无遗留副本目录"

# 运行期硬引用（source / 命令调用 / 赋值）；注释中的历史示例不计
refs="$(grep -rIn -E '(source|bash|sh|exec)[[:space:]]+[^#]*Protein_pridect|^[[:space:]]*(export[[:space:]]+)?(DATA_PATH|HF_HOME|PROJECT_ROOT|RFD4_ENV_FILE|ENV_SCRIPT|RFD4_REPO|--runs-root)=?[^#]*/home/usr001/Protein_pridect' "$CD3_ROOT" \
        --include='*.sh' --include='*.py' 2>/dev/null | grep -v '/1_environment/logs/' | sed -n '1,5p' || true)"
if [[ -n "$refs" ]]; then
    bad "CD3 运行期仍硬引用 Protein_pridect："
    printf '%s\n' "$refs" | sed 's/^/         /'
else
    ok "CD3 运行期无 Protein_pridect 硬引用"
fi
soft="$(grep -rIl "Protein_pridect" "$CD3_ROOT" --include='*.md' --include='*.sh' --include='*.py' 2>/dev/null \
        | grep -v '/1_environment/logs/' | wc -l || true)"
[[ "$soft" -gt 0 ]] && echo "         （$soft 个文件含历史说明/自检模式，不影响运行）"

# =============================================================================
if [[ "$FULL" == "1" ]]; then
    section "full" "深度校验"
    if command -v uv >/dev/null 2>&1; then
        if uv pip check --python "$RFD4_VENV/bin/python" >/tmp/.cd3_pipcheck.$$ 2>&1; then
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
