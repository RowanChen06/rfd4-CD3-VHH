#!/usr/bin/env bash
# =============================================================================
# CD3-VHH 环境搭建与验收
#
# 设计前提（与上一版不同）：
#   RFD4 工具本体位于 /home/usr001/tools/rfd4proteina003，CD3-VHH **只调用不复制**。
#   本脚本负责：清理历史副本 → 解耦外部项目缓存 → 校验调用链 → 官方 preflight。
#
# 用法：
#   bash setup_and_preflight.sh                 # 完整流程（含清理）
#   bash setup_and_preflight.sh --no-clean      # 仅校验，不删任何文件
#   AF3_SMOKE=1 bash setup_and_preflight.sh     # 追加一次真实 AF3 重折叠
#   RUN_SMOKE=1 bash setup_and_preflight.sh     # 追加一次生成推理冒烟
#
# 退出码：0 全部通过；非 0 表示有步骤失败（日志见 logs/setup_<ts>.log）
# =============================================================================
set -Eeuo pipefail

CD3_ENV_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CD3_ROOT="$(cd "$CD3_ENV_DIR/.." && pwd)"
ENV_SH="$CD3_ENV_DIR/env.sh"
TS="$(date +%Y%m%d_%H%M%S)"
LOG_DIR="$CD3_ENV_DIR/logs"
mkdir -p "$LOG_DIR"
LOG="$LOG_DIR/setup_$TS.log"

RFD4_TOOLS_ROOT="/home/usr001/tools/rfd4proteina003"
PROJECT_ROOT="$RFD4_TOOLS_ROOT/src/RFD4-Proteina-main"
RFD4_VENV="$RFD4_TOOLS_ROOT/install/venv"

CLEAN=1
for arg in "$@"; do
    case "$arg" in
        --no-clean|--keep-legacy) CLEAN=0 ;;
        -h|--help) sed -n '2,20p' "$0"; exit 0 ;;
        *) echo "未知参数：$arg" >&2; exit 2 ;;
    esac
done

exec > >(tee -a "$LOG") 2>&1
trap 'rc=$?; echo; echo "[FATAL] 第 $LINENO 行失败（rc=$rc），日志：$LOG" >&2' ERR

step() { echo; echo "============================================================"; echo "== $*"; echo "============================================================"; }
ok()   { echo "  [ OK ] $*"; }
info() { echo "  ... $*"; }
warn() { echo "  [WARN] $*"; }

safe_rm() {
    local p="$1"
    if [[ -z "$p" || "$p" == "/" || "$p" == "$CD3_ENV_DIR" ]]; then
        echo "  [SKIP] 拒绝删除：$p" >&2; return 0
    fi
    case "$p" in
        "$CD3_ENV_DIR"/*) rm -rf -- "$p" ;;
        *) echo "  [SKIP] 非 CD3 环境内路径，不删：$p" >&2 ;;
    esac
}

echo "============================================================"
echo " CD3-VHH 环境搭建  $TS"
echo " 工具根：$RFD4_TOOLS_ROOT  (调用，不复制)"
echo " 日志  ：$LOG"
echo "============================================================"

# =============================================================================
step "0/7 前置约束：工具完整性 / GPU 白名单 / 磁盘 / 容器运行时"
# =============================================================================
for p in "$RFD4_VENV/bin/python" "$PROJECT_ROOT/pyproject.toml" \
         "$RFD4_TOOLS_ROOT/scripts/rfd4_env.sh" \
         "$RFD4_TOOLS_ROOT/install/data_path/openfold3/runtime/of3_af3_refolding_env-cuda13.sif" \
         "$RFD4_TOOLS_ROOT/install/hf_cache"; do
    [[ -e "$p" ]] || { echo "[FATAL] 工具资产缺失：$p" >&2; exit 1; }
done
ok "RFD4 工具完整（venv / 源码 / OF3 runtime / HF 缓存）"

n_gpu="$(nvidia-smi -i 0,1,2,3 --query-gpu=index --format=csv,noheader 2>/dev/null | grep -c . || true)"
[[ "$n_gpu" == 4 ]] || { echo "[FATAL] GPU 0-3 可见数=$n_gpu，期望 4" >&2; exit 1; }
ok "GPU 0,1,2,3 可见（4-7 不使用）"

avail_kb="$(df -Pk "$CD3_ROOT" | awk 'NR==2{print $4}' || echo 0)"
avail_kb="${avail_kb:-0}"
[[ "$avail_kb" -gt 5242880 ]] || { echo "[FATAL] 磁盘可用 ${avail_kb}KB < 5GiB" >&2; exit 1; }
ok "磁盘可用 $(awk -v k="$avail_kb" 'BEGIN{printf "%.1f", k/1048576}') GiB"

export PATH="$PATH:/home/usr001/tools/deps/apptainer154/install/bin"
command -v apptainer >/dev/null || { echo "[FATAL] apptainer 不可用（AF3 oracle 必需）" >&2; exit 1; }
ok "apptainer $(apptainer --version 2>/dev/null | awk '{print $3}')"

if curl -s -m 8 "http://172.30.11.14:10001/api/healthz" 2>/dev/null | grep -q '"ok":true'; then
    ok "MSA 服务在线（172.30.11.14:10001）"
else
    warn "MSA 服务当前不可达；评分时可改用 --msa-service ''"
fi

# =============================================================================
step "1/7 清理历史副本（改为调用工具后不再需要）"
# =============================================================================
LEGACY=(.venv src python uv_cache data_path hf_cache models)
if [[ "$CLEAN" == "1" ]]; then
    for d in "${LEGACY[@]}"; do
        if [[ -e "$CD3_ENV_DIR/$d" ]]; then
            sz="$(du -sh "$CD3_ENV_DIR/$d" 2>/dev/null | cut -f1)"
            info "删除 1_environment/$d（$sz）"
            safe_rm "$CD3_ENV_DIR/$d"
        fi
    done
    ok "冗余副本已清理"
else
    for d in "${LEGACY[@]}"; do
        [[ -e "$CD3_ENV_DIR/$d" ]] && warn "保留 1_environment/$d（--no-clean）"
    done
    ok "跳过清理"
fi

# =============================================================================
step "2/7 MSA 缓存解耦（确保与 Protein_pridect 不共享 inode）"
# =============================================================================
MSA_DIR="$CD3_ENV_DIR/msa_cache"
mkdir -p "$MSA_DIR"
sample="$(find "$MSA_DIR" -maxdepth 1 -name '*.a3m' -print -quit 2>/dev/null)"
if [[ -z "$sample" ]]; then
    ok "MSA 缓存为空（首次运行将按需写入）"
else
    links="$(stat -c %h "$sample")"
    if [[ "$links" -le 1 ]]; then
        ok "MSA 缓存已是独立 inode（links=1）"
    else
        info "检测到硬链接（links=$links），执行真实复制解耦（约 $(du -sh "$MSA_DIR" | cut -f1)）"
        tmp="${MSA_DIR}.detach.$$"; old="${MSA_DIR}.linked.$$"
        cp -a "$MSA_DIR" "$tmp"
        n_old="$(find "$MSA_DIR" -maxdepth 1 -name '*.a3m' | wc -l)"
        n_new="$(find "$tmp" -maxdepth 1 -name '*.a3m' | wc -l)"
        if [[ "$n_old" != "$n_new" ]]; then
            safe_rm "$tmp"; echo "[FATAL] MSA 复制条数不一致：$n_old -> $n_new" >&2; exit 1
        fi
        mv "$MSA_DIR" "$old"
        mv "$tmp" "$MSA_DIR"
        safe_rm "$old"
        ok "MSA 缓存解耦完成（$n_new 条 a3m，独立 inode）"
    fi
fi

# =============================================================================
step "3/7 播种 CD3 自有编译缓存"
# =============================================================================
CACHE_DIR="$CD3_ENV_DIR/cache"
mkdir -p "$CACHE_DIR/af3_jax" "$CACHE_DIR/torch_compile" "$CACHE_DIR/triton"
jax_src="$RFD4_TOOLS_ROOT/install/data_path/openfold3/jax_cache"
if [[ -d "$jax_src" ]] && [[ -z "$(ls -A "$CACHE_DIR/af3_jax" 2>/dev/null)" ]]; then
    cp -al "$jax_src/." "$CACHE_DIR/af3_jax/" 2>/dev/null || cp -a "$jax_src/." "$CACHE_DIR/af3_jax/"
    ok "af3_jax 缓存播种（$(du -sh "$CACHE_DIR/af3_jax" | cut -f1)，硬链接）"
else
    ok "af3_jax 缓存已存在或源缺失，跳过播种"
fi
ok "CD3 缓存目录就绪：$CACHE_DIR"

# =============================================================================
step "4/7 env.sh 干净环境校验（env -i，隔离当前 shell 残留）"
# =============================================================================
env -i HOME="$HOME" PATH="/usr/local/bin:/usr/bin:/bin:/usr/local/sbin:/usr/sbin:/sbin" \
    CD3_ENV_QUIET=1 bash -c '
set -euo pipefail
source "$1"

fail=0
chk() { if [[ "$2" == "$3" ]]; then echo "  [ OK ] $1 = $3"; else echo "  [FAIL] $1 = $2（期望 $3）"; fail=1; fi; }

chk "VIRTUAL_ENV"          "${VIRTUAL_ENV:-}"          "/home/usr001/tools/rfd4proteina003/install/venv"
chk "CUDA_VISIBLE_DEVICES" "${CUDA_VISIBLE_DEVICES:-}" "0,1,2,3"
chk "PROJECT_ROOT"         "${PROJECT_ROOT:-}"         "/home/usr001/tools/rfd4proteina003/src/RFD4-Proteina-main"
chk "python"               "$(command -v python)"      "/home/usr001/tools/rfd4proteina003/install/venv/bin/python"

for pair in \
  "AF3_IMAGE:${AF3_IMAGE:-}" \
  "AF3_MODEL_DIR/af3.bin:$AF3_MODEL_DIR/af3.bin" \
  "AF3_CCD_DIR/components.cif:$AF3_CCD_DIR/components.cif" \
  "DATA_PATH:$DATA_PATH" \
  "HF_HOME:$HF_HOME"; do
    name="${pair%%:*}"; path="${pair#*:}"
    if [[ -e "$path" ]]; then echo "  [ OK ] $name 存在"; else echo "  [FAIL] $name 缺失：$path"; fail=1; fi
done

[[ -w "$CD3_MSA_CACHE" ]] && echo "  [ OK ] MSA 缓存可写" || { echo "  [FAIL] MSA 缓存不可写"; fail=1; }

python - <<'PY'
import os, sys
import rfproteina
f = os.path.realpath(rfproteina.__file__)
bad = not f.startswith("/home/usr001/tools/rfd4proteina003/src/")
print(("  [FAIL] " if bad else "  [ OK ] ") + "rfproteina -> " + f)
sys.exit(1 if bad else 0)
PY
[[ $? -eq 0 ]] || fail=1

case ":$PATH:" in *"/home/usr001/Protein_pridect"*) echo "  [FAIL] PATH 含 Protein_pridect"; fail=1;; *) echo "  [ OK ] PATH 无 Protein_pridect";; esac
[[ -z "${PYTHONPATH:-}" ]] && echo "  [ OK ] PYTHONPATH 为空" || echo "  [WARN] PYTHONPATH=$PYTHONPATH"

exit $fail
' _ "$ENV_SH"
ok "env.sh 干净环境校验通过"

# =============================================================================
step "5/7 source 环境并复核 GPU / 权重 / AF3 oracle"
# =============================================================================
source "$ENV_SH"
ok "环境已激活：$(command -v python)"

python - <<'PY'
import json, os, sys
import torch
print(f"  [ OK ] torch {torch.__version__} | cuda {torch.version.cuda} | 可见 GPU {torch.cuda.device_count()}")
assert torch.cuda.device_count() == 4, "可见 GPU 数必须为 4（白名单 0-3）"
t = torch.ones(256, device="cuda:0", dtype=torch.bfloat16)
assert float(t.sum().item()) == 256.0
print("  [ OK ] cuda:0 bf16 运算通过")
d = os.environ.get("AF3_MODEL_DIR", "")
w = os.path.join(d, "af3.bin")
print(f"  [ OK ] AF3 权重 {w} ({os.path.getsize(w)/2**30:.2f} GiB)")
assert not os.path.exists(os.path.join(d, "of3_ported_weights.provenance.json")), "AF3_MODEL_DIR 不应含 OF3 provenance"
print("  [ OK ] AF3_MODEL_DIR 为原生 AF3 家族")
ccd = os.path.join(os.environ["AF3_CCD_DIR"], "components.cif")
n = sum(1 for line in open(ccd) if line.startswith("data_"))
print(f"  [ OK ] AF3 CCD {ccd}（{n} 个组件）")
from rfproteina.af3.af3_apptainer import build_apptainer_fold_command
cmd = build_apptainer_fold_command(manifest_path="/tmp/_cd3_probe.json", gpu_device=0, save_full_outputs=False)
assert cmd[0] == "apptainer" and "--nv" in cmd
print("  [ OK ] af3_apptainer 命令构建成功（AF3_IMAGE/AF3_MODEL_DIR/AF3_JAX_CACHE_DIR 齐备）")
PY

# =============================================================================
step "6/7 官方 skill preflight"
# =============================================================================
PF_LOG="$LOG_DIR/preflight_$TS.log"
bash "$PROJECT_ROOT/skills/rfd4-proteina-setup/scripts/preflight.sh" 2>&1 | tee "$PF_LOG"
grep -q "PREFLIGHT PASSED" "$PF_LOG" || { echo "[FATAL] preflight 未输出 PREFLIGHT PASSED" >&2; exit 1; }
ok "PREFLIGHT PASSED"

# =============================================================================
step "7/7 CD3 体检"
# =============================================================================
bash "$CD3_ENV_DIR/doctor.sh" || { echo "[FATAL] doctor 未通过" >&2; exit 1; }

# --- 可选：AF3 重折叠实跑 -----------------------------------------------------
if [[ "${AF3_SMOKE:-0}" == "1" ]]; then
    step "附加 A：AF3 refolding oracle 实跑（单候选）"
    CAND="${AF3_SMOKE_CANDIDATE:-}"
    if [[ -z "$CAND" ]]; then
        CAND="$(find "$CD3_ROOT/evaluate" -name '*_generated.cif' -path '*/input/*' -print -quit 2>/dev/null)"
    fi
    [[ -n "$CAND" && -f "$CAND" ]] || { echo "[FATAL] 找不到可用于 AF3 冒烟的 CIF" >&2; exit 1; }
    OUT="$CD3_ENV_DIR/smoke/af3_$TS"
    mkdir -p "$OUT"
    info "候选：$CAND"
    info "输出：$OUT"
    python "$CD3_ROOT/evaluate/evaluate_candidates_af3.py" \
        --candidates "$CAND" \
        --out-root "$OUT" \
        --limit 1 --gpus 0 --jobs-per-gpu 1 \
        --retries 0 --task-timeout 1800 || { echo "[FATAL] AF3 冒烟失败" >&2; exit 1; }
    csv="$(find "$OUT/results" -name 'per_example_metrics.csv' -print -quit 2>/dev/null)"
    [[ -n "$csv" ]] || { echo "[FATAL] AF3 冒烟未产出 per_example_metrics.csv" >&2; exit 1; }
    python - "$csv" <<'PY'
import csv, sys
row = next(csv.DictReader(open(sys.argv[1])))
keys = [k for k in ("oracle_ppi.overall_plddt", "oracle_ppi.overall_iptm", "oracle_ppi.min_ipae_coi")
        if k in row and row[k] not in ("", "nan", "NaN")]
assert keys, "AF3 指标为空"
for k in keys:
    print(f"  [ OK ] {k} = {row[k]}")
PY
    ok "AF3 oracle 实跑成功"
fi

# --- 可选：生成推理冒烟 -------------------------------------------------------
if [[ "${RUN_SMOKE:-0}" == "1" ]]; then
    step "附加 B：生成推理冒烟（官方 smoke 参数）"
    OUT="$CD3_ENV_DIR/smoke/gen_$TS"
    mkdir -p "$OUT"
    ( cd "$PROJECT_ROOT" && \
      CUDA_VISIBLE_DEVICES=0,1,2,3 timeout 1800 rfd4-generate \
        inputs=data/benchmarks/monomer subset_to_examples=monomer-short \
        num_replicates=1 out_dir="$OUT" hydra.run.dir="$OUT/hydra" \
        '~metrics' compile_lengths=null ) || { echo "[FATAL] 生成冒烟失败" >&2; exit 1; }
    n_cif="$(find "$OUT" -name '*_generated.cif' | wc -l)"
    [[ "$n_cif" -ge 1 ]] || { echo "[FATAL] 未生成 CIF" >&2; exit 1; }
    ok "生成冒烟成功（$n_cif 个 CIF）"
fi

echo
echo "============================================================"
echo " SETUP PASSED  $(date '+%F %T')"
echo " 日志：$LOG"
if [[ "${AF3_SMOKE:-0}" == "1" ]]; then echo " AF3 冒烟：$CD3_ENV_DIR/smoke/af3_$TS"; fi
if [[ "${RUN_SMOKE:-0}" == "1" ]]; then echo " 生成冒烟：$CD3_ENV_DIR/smoke/gen_$TS"; fi
echo "============================================================"
