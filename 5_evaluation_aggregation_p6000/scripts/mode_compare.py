#!/usr/bin/env python3
"""阶段 5（p6000）跨 mode / arm 对比：P12（ADI-98218_seed_10086）vs P123（h-NbBCII10）。

本脚本是旧 ``5_evaluation_aggregation/scripts/framework_compare.py`` 的 p6000 替代品。
plan v2 采用 **mode → arm（候选组）** 两级布局：每个 arm 独立评估、独立成目录，但跨 mode
对比仍按 mode 汇总，同时给出 arm 级（候选组）明细。

* **不读、不写** 旧 ``0_campaign_ledger``（无 SQLite、无 ledger JSON）。p6000 明确在旧账本
  体系之外，本报告也不生成 ``framework_registration_proposal``。
* 设计分母来自各 arm 的 manifest（P12: 1 arm×1000；P123: 2 arms×1000 = 2000；合计 3000）。
  指标来自每个 arm 的
  ``evaluation/<mode>/<framework>/<arm>/evaluation_metrics/per_example_metrics.csv``
  （缺失时回退 ``reports/<mode>/<framework>/<arm>/per_design_wide.csv``）。
* 把所有 arm 的 designed chain（H_1）落到同一个池
  ``reports/modes/mode_chains/pool/<design_id>_chain.cif``（design_id 含 arm，跨 arm 不重名），
  **全池一次性**做 FoldSeek 聚类，因此簇号跨 mode / 跨 arm 全局可比。
* 判据：``config/criteria_af3dual_v1.json``（AF3 双阈值 v1，primary）+ 并行判据
  ``antibody.pass`` / ``ppi.pass`` / ``interface = antibody.pass ∧ ppi.pass``。
  缺失指标按三态 ``missing`` 处理，不当 0、不当 fail。
* GPU-h：只统计事后 AF3 评估。新状态文件
  ``_logs/run_status_<MODE>_<ARM>_job<i>.tsv``（header 含 ``mode`` / ``arm`` / ``elapsed_seconds``）
  按 arm 求和，再按 mode 求和（1 卡 × 秒）；同时兼容旧的 mode 级 status 文件名（单 arm mode 才可归属）。
  不含 ``4_expend_generate_p6000`` 生成算力。

产物（``--out-dir``，默认 ``reports/modes``）::

    mode_comparison.csv   # 摘要表（scope = mode / framework / arm / batch；带 arm 列）
    mode_comparison.md    # 人读报告（判据、覆盖、主表、arm 候选组、直接回答、逐批、top 簇、判定、限制）
    mode_comparison.json  # 机器摘要 + checks + 阈值 + 版本 + GPU 小时（含 arms）
    mode_designs.tsv      # 逐设计分类 + 簇号（含 arm）
    mode_passers.tsv      # 通过设计明细（af3dual / antibody / ppi 任一通过；含 arm）
    mode_top_clusters.tsv # 每个 mode 与每个 arm 的最佳簇（及备选簇）+ TM95 子簇信息（scope/arm）

用法::

    python scripts/mode_compare.py --plan config/eval_plan_p6000.json
    python scripts/mode_compare.py --plan config/eval_plan_p6000.json --reuse-chains
    python scripts/mode_compare.py --plan config/eval_plan_p6000.json --check   # 只做全部 arm 预检
    bash scripts/run_evaluate.sh modes                                          # 经 driver 调用

``--reuse-chains``：复用已落好的 chain 池（缺失的补建、池内不属于当前设计集的陈旧条目会被清理），
并在 ``mode_chains/cluster_maps/`` 缓存指纹匹配时复用已算好的簇号映射（避免重复跑 FoldSeek）。
``--reuse-clusters``：只复用簇号缓存，仍重新校验/补建 chain 池。
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import platform
import re
import shutil
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

SCRIPT_DIR = Path(__file__).resolve().parent
ROOT = SCRIPT_DIR.parent
sys.path.insert(0, str(SCRIPT_DIR))
import eval_paths  # noqa: E402

DEFAULT_PLAN = ROOT / "config" / "eval_plan_p6000.json"

# ---------------------------------------------------------------------------
# 判据常量（与 config/criteria_af3dual_v1.json 一致；运行时以配置为准）
# ---------------------------------------------------------------------------
DEFAULT_CRIT = {
    "pae_lt": 5.0,        # baseline: oracle_ppi.overall_pae < 5.0
    "plddt_gt": 90.0,     # baseline: oracle_ppi.overall_plddt > 90.0 (0-100 scale)
    "ipae_le": 2.0,       # baseline: oracle_ppi.min_ipae_coi <= 2.0
    "hq_pae_lt": 4.0,     # high_quality: pAE < 4.0
    "hq_plddt_gt": 90.0,  # high_quality: pLDDT > 90.0
    "gray_lo": 4.0,       # gray zone: 4.0 <= pAE < 7.0
    "gray_hi": 7.0,
}

TAGS = ("af3dual", "antibody", "ppi", "interface")
TAG_LABELS = {
    "af3dual": "AF3 双阈值 v1 (primary)",
    "antibody": "antibody.pass (cd3vhh-antibody-v1)",
    "ppi": "ppi.pass (RFD4 ppi 判据)",
    "interface": "interface = antibody.pass ∧ ppi.pass",
}
TAG_PASS_COL = {
    "af3dual": "af3dual_pass",
    "antibody": "antibody_pass",
    "ppi": "ppi_pass",
    "interface": "interface_pass",
}
TAG_STATUS_COL = {
    "af3dual": "af3dual_status",
    "antibody": "antibody_status",
    "ppi": "ppi_status",
    "interface": "interface_status",
}

# manifest 必需列（build_inputs.py MANIFEST_COLUMNS 的子集）
MANIFEST_REQUIRED = ["design_id", "batch", "seed", "rep", "global_rep", "link_name", "cif_path"]
MANIFEST_OPTIONAL = ["mode", "framework", "arm", "candidate_slug", "source_example_id", "example_id_gen",
                     "link_path", "bytes", "cif_sha256", "vhh_length", "sequence_sha256"]

# 指标表里需要保留并报告的列（缺失的列按 missing 处理并告警）
REPORT_METRIC_COLS = [
    "designed_structure_path",
    "designed_chain_path",
    "chain_of_interest",
    "oracle_ppi.overall_pae",
    "oracle_ppi.overall_plddt",
    "oracle_ppi.overall_ptm",
    "oracle_ppi.min_ipae_coi",
    "oracle_ppi.ptm_coi",
    "refolded_target_aligned_binder_rmsd.rmsd",
    "refolded_target_backbone_aligned_binder_rmsd.rmsd",
    "antibody.pass",
    "antibody.all_metrics_present",
    "ppi.pass",
    "ppi.all_metrics_present",
]

# 汇总表 schema（mode_comparison.csv）—— family_analysis.py 依赖这些列名
IDENTITY_COLS = ["scope", "mode", "framework", "arm", "batch", "seed"]
CORE_COLS = [
    "n_attempts", "n_scored", "n_missing", "n_scored_antibody", "n_scored_ppi",
    "gpu_hours_eval",
    "n_pass_af3dual", "pass_rate_af3dual", "pass_rate_decided_af3dual",
    "n_pass_antibody", "pass_rate_antibody", "pass_rate_decided_antibody",
    "n_pass_ppi", "pass_rate_ppi", "pass_rate_decided_ppi",
    "n_pass_interface", "pass_rate_interface", "pass_rate_decided_interface",
    "n_high_quality", "n_gray_zone_reserve",
]


def tag_cluster_cols(tag: str) -> list[str]:
    return [
        f"n_passer_clusters_{tag}",
        f"n_stable_passer_clusters_{tag}",
        f"n_singleton_passer_clusters_{tag}",
        f"max_passer_cluster_size_{tag}",
        f"passer_cluster_size_median_{tag}",
        f"clusters_per_attempt_{tag}",
        f"clusters_per_gpu_hour_{tag}",
    ]


GLOBAL_COLS = ["n_clusters_all", "cluster_diversity", "power_adequate",
               "verdict", "verdict_reasons", "metrics_source"]
COMPARISON_COLS = (
    IDENTITY_COLS + CORE_COLS
    + [c for tag in TAGS for c in tag_cluster_cols(tag)]
    + GLOBAL_COLS
)


# ---------------------------------------------------------------------------
# 基础工具
# ---------------------------------------------------------------------------
def die(msg: str) -> "NoReturn":
    print(f"ERROR: {msg}", file=sys.stderr)
    raise SystemExit(1)


def warn(msg: str) -> None:
    print(f"WARN: {msg}", file=sys.stderr)


def tm_label(tm: float) -> str:
    return str(int(round(float(tm) * 100)))


def tm_disp(label: str) -> str:
    """TM label（如 "50"/"95"）→ 显示用阈值（0.5 / 0.95）。"""
    return f"{int(label) / 100:g}"


def arm_key(mode: str, arm: str) -> str:
    """arm 的稳定键：``P123/seed_43_rep0``（旧单层布局无 arm 时退化为 mode）。"""
    return f"{mode}/{arm}" if arm else str(mode)


def plan_arms(raw_plan: dict) -> list[tuple[str, str]]:
    """按 plan 顺序返回全部 ``(mode, arm)``；兼容无 arms 的旧单层 plan（arm=""）。"""
    if raw_plan.get("modes"):
        pairs = [(str(m), str(a or "")) for m, a in eval_paths.list_arms(raw_plan)]
        if pairs:
            return pairs
        return [(str(m), "") for m in eval_paths.mode_names(raw_plan)]
    mode = str(raw_plan.get("mode") or raw_plan.get("group") or "all")
    return [(mode, "")]


def plan_modes(raw_plan: dict) -> list[str]:
    """按 plan 顺序返回去重后的全部 mode 名。"""
    out: list[str] = []
    for m, _ in plan_arms(raw_plan):
        if m not in out:
            out.append(m)
    return out


def expected_maps(raw_plan: dict,
                  arms: list[tuple[str, str]]) -> tuple[dict[str, int], dict[tuple[str, str], int]]:
    """返回 ``(mode_expected, arm_expected)``：mode 的 expected 与各 arm 的 expected。"""
    mode_expected: dict[str, int] = {}
    arm_expected: dict[tuple[str, str], int] = {}
    modes_cfg = raw_plan.get("modes") or {}
    if not modes_cfg:
        mode = str(raw_plan.get("mode") or raw_plan.get("group") or "all")
        val = int(raw_plan.get("expected_designs", 0) or 0)
        return ({mode: val} if (mode, "") in arms else {}), {(mode, ""): val}
    for m in plan_modes(raw_plan):
        cfg = modes_cfg.get(m) or {}
        if cfg.get("arms"):
            total = 0
            for a in cfg["arms"]:
                aname = str(a.get("arm") or a.get("candidate_dir") or a.get("candidate_slug") or "")
                val = int(a.get("expected_designs", 0) or 0)
                arm_expected[(m, aname)] = val
                total += val
            mode_expected[m] = int(cfg.get("expected_designs", total) or total)
        else:
            val = int(cfg.get("expected_designs", 0) or 0)
            arm_expected[(m, "")] = val
            mode_expected[m] = val
    return mode_expected, arm_expected


_STATUS_RE = re.compile(r"^run_status_(.+)_job\d+\.tsv$")


def parse_status_name(name: str) -> str:
    """``run_status_<TAG>_job<i>.tsv`` → TAG（``MODE`` 或 ``MODE_ARM``；解析失败返回 ""）。"""
    m = _STATUS_RE.match(str(name))
    return m.group(1) if m else ""


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with Path(path).open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _s(value) -> str:
    """把标量安全地转成字符串（NaN/None/NA → ""）。"""
    if value is None:
        return ""
    try:
        if pd.isna(value):
            return ""
    except (TypeError, ValueError):
        pass
    return str(value).strip()


def _num(value) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return float("nan")


def _eq1(series: pd.Series) -> pd.Series:
    return pd.to_numeric(series, errors="coerce").eq(1.0)


def _num_series(df: pd.DataFrame, col: str) -> pd.Series:
    if col not in df.columns:
        return pd.Series(np.nan, index=df.index, dtype="float64")
    return pd.to_numeric(df[col], errors="coerce")


def _series_stats(series: pd.Series) -> dict | None:
    s = pd.to_numeric(series, errors="coerce").dropna()
    if len(s) == 0:
        return None
    return {
        "n": int(len(s)),
        "min": round(float(s.min()), 4),
        "median": round(float(s.median()), 4),
        "max": round(float(s.max()), 4),
    }


class _Jsonable:
    """递归把 numpy / pandas / Path 转成 JSON 可序列化对象（NaN → None）。"""

    @classmethod
    def conv(cls, obj):
        if obj is None:
            return None
        if isinstance(obj, (str, bool, int)):
            return obj
        if isinstance(obj, float):
            return None if math.isnan(obj) or math.isinf(obj) else obj
        if isinstance(obj, np.bool_):
            return bool(obj)
        if isinstance(obj, np.integer):
            return int(obj)
        if isinstance(obj, np.floating):
            v = float(obj)
            return None if math.isnan(v) or math.isinf(v) else v
        if isinstance(obj, Path):
            return str(obj)
        if isinstance(obj, dict):
            return {str(k): cls.conv(v) for k, v in obj.items()}
        if isinstance(obj, (list, tuple, set)):
            return [cls.conv(v) for v in obj]
        if obj is pd.NA or obj is pd.NaT:
            return None
        try:
            if pd.isna(obj):
                return None
        except (TypeError, ValueError):
            pass
        return str(obj)


def to_jsonable(obj):
    return _Jsonable.conv(obj)


# ---------------------------------------------------------------------------
# plan / 参数解析
# ---------------------------------------------------------------------------
def resolve_tms(raw_plan: dict, tm_arg: str | None) -> list[float]:
    if tm_arg:
        tms: list[float] = []
        for tok in str(tm_arg).replace(";", ",").split(","):
            tok = tok.strip()
            if not tok:
                continue
            try:
                tms.append(float(tok))
            except ValueError:
                die(f"--tm 含非法阈值：{tok!r}")
        if not tms:
            die("--tm 为空")
        for t in tms:
            if not (0.0 < t <= 1.0):
                die(f"--tm 阈值须在 (0, 1]：{t}")
        return sorted(set(tms))
    fs = raw_plan.get("foldseek") or {}
    cand: list[float] = []
    if fs.get("primary_tm_threshold") is not None:
        cand.append(float(fs["primary_tm_threshold"]))
    cand += [float(x) for x in (fs.get("sensitivity_tm_thresholds") or [])]
    cand += [float(x) for x in (fs.get("exploratory_tm_thresholds") or [])]
    if not cand:
        die("plan.foldseek 未定义任何 TM 阈值，且未给 --tm")
    return sorted(set(cand))


# ---------------------------------------------------------------------------
# 判据配置
# ---------------------------------------------------------------------------
def load_criteria_config(raw_plan: dict) -> tuple[dict, dict]:
    """读取 criteria_af3dual 配置并抽取阈值；解析失败时回退内置常量并告警。"""
    rel = raw_plan.get("criteria_af3dual_path", "config/criteria_af3dual_v1.json")
    path = Path(rel)
    if not path.is_absolute():
        path = ROOT / rel
    crit = dict(DEFAULT_CRIT)
    info: dict = {
        "path": str(path), "present": path.is_file(), "source": "builtin_default",
        "sha256": None, "id": None, "version": None, "immutable": None,
        "warnings": [], "parsed": {},
    }
    if not path.is_file():
        info["warnings"].append(f"缺少判据配置：{path}；使用内置默认阈值")
        info["thresholds"] = dict(crit)
        warn(info["warnings"][-1])
        return crit, info
    try:
        cfg = json.loads(path.read_text(encoding="utf-8"))
    except Exception as exc:  # noqa: BLE001
        info["warnings"].append(f"判据配置解析失败：{exc}；使用内置默认阈值")
        info["thresholds"] = dict(crit)
        warn(info["warnings"][-1])
        return crit, info

    info.update({
        "sha256": sha256_file(path),
        "id": cfg.get("id"),
        "name": cfg.get("name"),
        "version": cfg.get("version"),
        "immutable": cfg.get("immutable"),
    })
    parsed: dict = {}
    for c in cfg.get("criteria") or []:
        metric = c.get("metric")
        op = c.get("operator")
        thr = c.get("threshold")
        try:
            thr_f = float(thr)
        except (TypeError, ValueError):
            continue
        if metric == "oracle_ppi.overall_pae" and op == "<":
            parsed["pae_lt"] = thr_f
        elif metric == "oracle_ppi.overall_plddt" and op == ">":
            parsed["plddt_gt"] = thr_f
        elif metric == "oracle_ppi.min_ipae_coi" and op == "<=":
            parsed["ipae_le"] = thr_f

    tiers = cfg.get("tiers") or {}

    def _first(pattern: str, text: str):
        m = re.search(pattern, str(text or ""))
        return float(m.group(1)) if m else None

    hq = str(tiers.get("high_quality", ""))
    hq_pae = _first(r"overall_pae\s*<\s*([0-9.]+)", hq)
    hq_plddt = _first(r"overall_plddt\s*>\s*([0-9.]+)", hq)
    gray = str(tiers.get("gray_zone_reserve", ""))
    gray_m = re.search(r"([0-9.]+)\s*<=\s*oracle_ppi\.overall_pae\s*<\s*([0-9.]+)", gray)
    if hq_pae is not None:
        parsed["hq_pae_lt"] = hq_pae
    if hq_plddt is not None:
        parsed["hq_plddt_gt"] = hq_plddt
    if gray_m:
        parsed["gray_lo"] = float(gray_m.group(1))
        parsed["gray_hi"] = float(gray_m.group(2))

    crit.update({k: v for k, v in parsed.items() if k in DEFAULT_CRIT})
    diffs = {k: {"builtin": DEFAULT_CRIT[k], "config": crit[k]}
             for k in DEFAULT_CRIT if abs(crit[k] - DEFAULT_CRIT[k]) > 1e-12}
    if diffs:
        info["warnings"].append(f"配置阈值与内置常量不一致（以配置为准）：{diffs}")
        warn(info["warnings"][-1])
    info["source"] = "config"
    info["parsed"] = parsed
    info["thresholds"] = dict(crit)
    return crit, info


def read_pass_criteria(plan_arm: dict, mode: str, arm: str = "") -> dict:
    """从该 arm 的 resolved_evaluate.yaml 解析 antibody/ppi 的 pass_criteria（可选、失败不致命）。"""
    label = f"mode={mode}" + (f" arm={arm}" if arm else "")
    path = eval_paths.report_root(plan_arm) / "resolved_evaluate.yaml"
    out: dict = {"path": str(path), "present": path.is_file(), "antibody": {}, "ppi": {}, "warnings": []}
    if not path.is_file():
        out["warnings"].append(f"{label} 缺少 {path}，无法记录 antibody/ppi 阈值来源")
        return out
    try:
        import yaml  # type: ignore
        doc = yaml.safe_load(path.read_text(encoding="utf-8", errors="replace"))
    except Exception as exc:  # noqa: BLE001
        out["warnings"].append(f"{label} 解析 {path} 失败：{exc}")
        return out

    def _find_pass_criteria(node, depth: int = 0):
        if depth > 6 or not isinstance(node, dict):
            return None
        if "pass_criteria" in node and isinstance(node["pass_criteria"], dict):
            return node["pass_criteria"]
        for v in node.values():
            hit = _find_pass_criteria(v, depth + 1)
            if hit is not None:
                return hit
        return None

    pc = _find_pass_criteria(doc) or {}
    for name in ("antibody", "ppi"):
        block = pc.get(name) or {}
        mt = block.get("metric_thresholds") or {}
        out[name] = {str(m): {str(b): float(v) for b, v in (bounds or {}).items()}
                     for m, bounds in mt.items()}
    if not out["antibody"] and not out["ppi"]:
        out["warnings"].append(f"{label} 的 {path} 未找到 pass_criteria.antibody / pass_criteria.ppi")
    return out


def fmt_pass_criteria(block: dict) -> str:
    ops = {"max": "≤", "min": "≥", "max_exclusive": "<", "min_exclusive": ">"}
    parts = []
    for metric, bounds in (block or {}).items():
        for b, v in (bounds or {}).items():
            parts.append(f"{metric} {ops.get(b, b)} {v:g}")
    return " 且 ".join(parts) if parts else "（未从 resolved_evaluate.yaml 解析到）"


# ---------------------------------------------------------------------------
# 读入：manifest + 指标表 + 关联
# ---------------------------------------------------------------------------
def read_manifest(plan_arm: dict, mode: str, arm: str = "") -> tuple[pd.DataFrame, Path]:
    label = f"mode={mode}" + (f" arm={arm}" if arm else "")
    path = eval_paths.farm_manifest(plan_arm)
    if not path.is_file():
        arm_arg = f" --arm {arm}" if arm else ""
        die(f"{label} 缺少农场 manifest：{path}\n"
            f"  先跑：bash scripts/run_evaluate.sh prep --mode {mode}{arm_arg}")
    man = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, low_memory=False)
    if len(man) == 0:
        die(f"manifest 为空：{path}")
    missing = [c for c in MANIFEST_REQUIRED if c not in man.columns]
    if missing:
        die(f"manifest 缺少必需列 {missing}：{path}（请用本阶段的 build_inputs.py 重建农场）")
    for c in MANIFEST_OPTIONAL:
        if c not in man.columns:
            man[c] = ""
    if "mode" in man.columns:
        bad = sorted({v for v in man["mode"].astype(str) if v and v != mode})
        if bad:
            warn(f"manifest {path} 含非本 mode 的 mode 值 {bad}（{label}）")
    arm_mismatch = 0
    if arm:
        if "arm" in man.columns:
            bad_arm = sorted({v for v in man["arm"].astype(str) if v and v != arm})
            arm_mismatch = int(sum(1 for v in man["arm"].astype(str) if v and v != arm))
            if bad_arm:
                warn(f"manifest {path} 含非本 arm 的 arm 值 {bad_arm[:5]}（{label}）；以目录/plan 为准")
    man.attrs["arm_mismatch_rows"] = arm_mismatch
    man["mode"] = mode
    man["arm"] = arm
    if not man["framework"].astype(str).str.strip().any():
        man["framework"] = str(plan_arm["framework"])
    man = man.reset_index(drop=True)
    return man, path


def resolve_metrics_csv(plan_arm: dict, mode: str, arm: str = "") -> tuple[Path, str]:
    """优先 per_example_metrics.csv，回退该 arm 的 reports/<mode>/<framework>/<arm>/per_design_wide.csv。"""
    label = f"mode={mode}" + (f" arm={arm}" if arm else "")
    arm_arg = f" --arm {arm}" if arm else ""
    cands = [
        ("per_example_metrics.csv", eval_paths.metrics_dir(plan_arm) / "per_example_metrics.csv"),
        ("per_design_wide.csv", eval_paths.report_root(plan_arm) / "per_design_wide.csv"),
    ]
    for kind, path in cands:
        if path.is_file() and path.stat().st_size > 0:
            return path, kind
    die(f"{label} 缺少评估指标表（per_example_metrics.csv 与 per_design_wide.csv 都不存在/为空）\n"
        f"  已查找：\n    - {cands[0][1]}\n    - {cands[1][1]}\n"
        f"  先跑：bash scripts/run_evaluate.sh aggregate --mode {mode}{arm_arg}（或 report/--arm）")
    raise AssertionError("unreachable")


def load_metrics_csv(path: Path, kind: str, label: str = "") -> pd.DataFrame:
    try:
        df = pd.read_csv(path, low_memory=False)
    except Exception as exc:  # noqa: BLE001
        die(f"读取指标表失败：{path}：{exc}")
    if len(df) == 0:
        die(f"指标表为空：{path}")
    if "designed_chain_path" not in df.columns:
        warn(f"{path} 无 designed_chain_path 列，chain 池将为空")
    print(f"OK  读取指标表（{kind}）{('[' + label + ']') if label else ''}：{path}  rows={len(df)}")
    return df


def _eid_to_stems(eid: str) -> list[str]:
    """example_id → manifest link_name 的 stem（去掉 `_cif` 与 `_<hash>` 后缀）。"""
    out = [eid]
    m = re.match(r"^(.*)_generated_[0-9a-fA-F]{6,}$", eid)
    if m:
        out.append(m.group(1) + "_generated")
    if "_" in eid:
        out.append(eid.rsplit("_", 1)[0])
    return out


def attach_metrics(manifest: pd.DataFrame, metrics: pd.DataFrame, mode: str,
                   metrics_path: Path, arm: str = "") -> tuple[pd.DataFrame, dict]:
    """把指标表按设计关联到 manifest（manifest 行为设计分母，左连接；missing 保持 missing）。"""
    label = f"mode={mode}" + (f" arm={arm}" if arm else "")
    metrics = metrics.copy()

    # 兼容老/精简指标表：all_metrics_present 列缺失时退化为 pass 非空
    for gate, pass_col in (("antibody.all_metrics_present", "antibody.pass"),
                           ("ppi.all_metrics_present", "ppi.pass")):
        if gate not in metrics.columns and pass_col in metrics.columns:
            metrics[gate] = pd.to_numeric(metrics[pass_col], errors="coerce").notna().astype(float)
            warn(f"{label} 指标表缺 {gate}，退化为 {pass_col} 非空（请确认指标表来源）")

    metrics_design_id = metrics["design_id"].astype(str) if "design_id" in metrics.columns else None

    m_design = {str(d): i for i, d in enumerate(manifest["design_id"])}
    m_link: dict[str, int] = {}
    m_stem: dict[str, int] = {}
    for i, ln in enumerate(manifest["link_name"].astype(str)):
        m_link.setdefault(ln, i)
        stem = ln[:-4] if ln.lower().endswith(".cif") else ln
        m_stem.setdefault(stem, i)
    m_real: dict[str, int] = {}
    for i, (cif, link) in enumerate(zip(manifest["cif_path"].astype(str),
                                        manifest["link_path"].astype(str), strict=False)):
        for p in (cif, link):
            if p:
                m_real.setdefault(os.path.realpath(p), i)

    recs = metrics.to_dict("records")
    matched: list[int | None] = []
    kinds: list[str] = []
    for j, rec in enumerate(recs):
        hit: int | None = None
        kind = ""
        did = _s(metrics_design_id.iloc[j]) if metrics_design_id is not None else ""
        if did and did in m_design:
            hit, kind = m_design[did], "design_id"
        if hit is None:
            dsp = _s(rec.get("designed_structure_path"))
            if dsp:
                rp = os.path.realpath(dsp)
                if rp in m_real:
                    hit, kind = m_real[rp], "realpath"
                elif Path(dsp).name in m_link:
                    hit, kind = m_link[Path(dsp).name], "basename_link"
        if hit is None:
            eid = _s(rec.get("example_id"))
            if eid:
                for cand in _eid_to_stems(eid):
                    if cand in m_stem:
                        hit, kind = m_stem[cand], "example_id_stem"
                        break
        matched.append(hit)
        kinds.append(kind)

    idx = pd.to_numeric(pd.Series(matched, dtype="object"), errors="coerce")
    unmatched_mask = idx.isna()
    n_unmatched = int(unmatched_mask.sum())
    unmatched_examples: list[str] = []
    if n_unmatched and "example_id" in metrics.columns:
        unmatched_examples = metrics.loc[unmatched_mask.to_numpy(), "example_id"].astype(str).head(10).tolist()

    metrics["_manifest_idx"] = idx.to_numpy()
    metrics["_match_kind"] = kinds

    matched_df = metrics[idx.notna()].copy()
    matched_df["_manifest_idx"] = idx[idx.notna()].astype(int).to_numpy()
    dup_mask = matched_df.duplicated("_manifest_idx", keep="last")
    n_dup = int(dup_mask.sum())
    if n_dup:
        warn(f"{label} 有 {n_dup} 条指标行重复映射到同一 manifest 设计（保留最后一条）")
    matched_df = matched_df.drop_duplicates("_manifest_idx", keep="last").set_index("_manifest_idx")
    aligned = matched_df.reindex(range(len(manifest)))

    out = manifest.reset_index(drop=True).copy()
    keep_cols = [c for c in metrics.columns
                 if c not in set(manifest.columns) | {"_match_kind", "_manifest_idx", "design_id"}]
    rename = {"example_id": "metrics_example_id"}
    for c in keep_cols:
        out[rename.get(c, c)] = aligned[c].to_numpy()
    if "metrics_example_id" not in out.columns:
        out["metrics_example_id"] = None

    matched_mask = np.zeros(len(manifest), dtype=bool)
    matched_mask[matched_df.index.to_numpy(dtype=int)] = True
    out["has_metrics"] = matched_mask.astype(int)

    # 补齐报告列；缺失列按 missing 处理
    missing_cols = [c for c in REPORT_METRIC_COLS if c not in out.columns]
    if missing_cols:
        warn(f"{label} 指标表缺少列（按 missing 处理）：{missing_cols}")
        for c in missing_cols:
            out[c] = np.nan
    for c in ("designed_structure_path", "designed_chain_path", "chain_of_interest"):
        if c not in out.columns:
            out[c] = None

    stats = {
        "n_metrics_rows": int(len(metrics)),
        "n_manifest_rows": int(len(manifest)),
        "n_matched": int(matched_mask.sum()),
        "n_designs_without_metrics": int(len(manifest) - matched_mask.sum()),
        "n_unmatched_metrics": n_unmatched,
        "unmatched_examples": unmatched_examples,
        "n_duplicate_metrics": n_dup,
        "missing_columns": missing_cols,
        "match_key_counts": dict(Counter(k for k in kinds if k)),
        "metrics_csv": str(metrics_path),
    }
    print(f"OK  {label} 关联 manifest：matched={stats['n_matched']}/{len(manifest)}"
          f"  unmatched_metrics={n_unmatched}  dup={n_dup}")
    if n_unmatched:
        warn(f"{label} 有 {n_unmatched} 条指标行未匹配到 manifest 设计"
             f"（例：{unmatched_examples[:3]}）")
    if stats["n_matched"] == 0:
        die(f"{label} 指标表与 manifest 完全对不上（0 匹配）——检查 manifest/指标表是否同一批设计")
    return out, stats


# ---------------------------------------------------------------------------
# 分类（三态）
# ---------------------------------------------------------------------------
def classify(df: pd.DataFrame, crit: dict) -> pd.DataFrame:
    """AF3 dual v1 + antibody/ppi/interface 三态分类；missing 不当 0/失败。"""
    df = df.copy()
    pae = _num_series(df, "oracle_ppi.overall_pae")
    pld = _num_series(df, "oracle_ppi.overall_plddt")
    ipae = _num_series(df, "oracle_ppi.min_ipae_coi")

    # --- AF3 dual v1（primary）---
    scored = pae.notna() & pld.notna() & ipae.notna()
    df["af3dual_status"] = np.where(scored, "computed", "missing")
    df["af3dual_pass"] = np.where(
        scored,
        ((pae < crit["pae_lt"]) & (pld > crit["plddt_gt"]) & (ipae <= crit["ipae_le"])).astype(float),
        np.nan,
    )
    hq_ok = pae.notna() & pld.notna()
    df["high_quality"] = np.where(
        hq_ok, ((pae < crit["hq_pae_lt"]) & (pld > crit["hq_plddt_gt"])).astype(float), np.nan
    )
    pass_mask = df["af3dual_pass"].eq(1.0).to_numpy()
    hq_mask = df["high_quality"].eq(1.0).to_numpy()
    scored_np = scored.to_numpy()
    # 灰色备用池：三项指标齐全、未达 baseline_pass、且 4.0 <= pAE < 7.0
    # （与 passer 不重叠；pAE 在 [4,5) 且已通过 baseline 的设计归 passer，不归备用池）
    gray_mask = scored_np & ~pass_mask & (pae >= crit["gray_lo"]).to_numpy() & (pae < crit["gray_hi"]).to_numpy()
    df["gray_zone_reserve"] = np.where(scored_np, gray_mask.astype(float), np.nan)
    tier = np.full(len(df), "fail", dtype=object)
    tier[pass_mask & hq_mask] = "high_quality_passer"
    tier[pass_mask & ~hq_mask] = "baseline_passer"
    tier[~pass_mask & gray_mask] = "gray_zone_reserve"
    tier[~scored_np] = "missing"
    df["af3dual_tier"] = tier

    # --- 并行判据：antibody.pass / ppi.pass（all_metrics_present 门控）---
    for tag, pass_col, gate_col in (
        ("antibody", "antibody.pass", "antibody.all_metrics_present"),
        ("ppi", "ppi.pass", "ppi.all_metrics_present"),
    ):
        raw = _num_series(df, pass_col)
        gate = _num_series(df, gate_col)
        ok = gate.eq(1.0) & raw.notna()
        df[f"{tag}_status"] = np.where(ok, "computed", "missing")
        df[f"{tag}_pass"] = np.where(ok, raw.eq(1.0).astype(float), np.nan)

    ab_ok = df["antibody_status"].eq("computed")
    ppi_ok = df["ppi_status"].eq("computed")
    iface_ok = ab_ok & ppi_ok
    df["interface_status"] = np.where(iface_ok, "computed", "missing")
    df["interface_pass"] = np.where(
        iface_ok,
        (df["antibody_pass"].eq(1.0) & df["ppi_pass"].eq(1.0)).astype(float),
        np.nan,
    )
    return df


def add_passer_tags(df: pd.DataFrame) -> pd.DataFrame:
    """passer_any（三态）+ passer_tags（通过项拼接）。"""
    df = df.copy()
    p = df[["af3dual_pass", "antibody_pass", "ppi_pass"]]
    any_pass = p.eq(1.0).any(axis=1)
    any_missing = p.isna().any(axis=1)
    df["passer_any"] = np.where(any_pass, 1.0, np.where(any_missing, np.nan, 0.0))
    tag_cols = [("af3dual", "af3dual_pass"), ("antibody", "antibody_pass"),
                ("ppi", "ppi_pass"), ("interface", "interface_pass")]
    tags: list[str] = []
    for rec in df[[c for _, c in tag_cols]].to_dict("records"):
        tags.append(";".join(t for t, c in tag_cols if _num(rec.get(c)) == 1.0))
    df["passer_tags"] = tags
    return df


# ---------------------------------------------------------------------------
# chain 池
# ---------------------------------------------------------------------------
def collect_chain_sources(df: pd.DataFrame) -> tuple[dict[str, Path], dict]:
    """从指标表的 designed_chain_path 收集要入池的 H_1 chain 文件。"""
    wanted: dict[str, Path] = {}
    stats: dict = {
        "n_designs": int(len(df)),
        "n_no_metrics": 0,
        "n_chain_expected": 0,
        "n_no_chain_path": 0,
        "n_chain_file_missing": 0,
        "n_chain_available": 0,
        "n_failures_total": 0,
        "failures": [],
    }

    def _fail(design_id: str, reason: str) -> None:
        stats["n_failures_total"] += 1
        if len(stats["failures"]) < 100:
            stats["failures"].append({"design_id": design_id, "reason": reason})

    recs = df[["design_id", "has_metrics", "designed_chain_path"]].to_dict("records")
    for rec in recs:
        did = _s(rec.get("design_id"))
        if int(_num(rec.get("has_metrics")) or 0) != 1:
            stats["n_no_metrics"] += 1
            continue
        stats["n_chain_expected"] += 1
        src_s = _s(rec.get("designed_chain_path"))
        if not src_s:
            stats["n_no_chain_path"] += 1
            _fail(did, "designed_chain_path 为空")
            continue
        p = Path(src_s)
        if not p.is_absolute():
            alt = eval_paths.EVAL_ROOT / p
            if alt.is_file():
                p = alt
        if not p.is_file():
            stats["n_chain_file_missing"] += 1
            _fail(did, f"chain 文件不存在：{p}")
            continue
        stats["n_chain_available"] += 1
        wanted[f"{did}_chain.cif"] = p
    return wanted, stats


def build_chain_pool(wanted: dict[str, Path], pool: Path, reuse: bool) -> dict:
    """把 chain 落到统一池：优先软链（失败回退复制）；文件名 <design_id>_chain.cif。"""
    pool.mkdir(parents=True, exist_ok=True)
    stats = {
        "pool": str(pool),
        "n_wanted": len(wanted),
        "n_staged": 0,
        "n_reused": 0,
        "n_retargeted": 0,
        "n_removed_stale": 0,
        "n_failed": 0,
        "n_pool_files": 0,
        "n_missing_after_stage": 0,
        "failures": [],
    }
    wanted_names = set(wanted.keys())
    existing = {p.name: p for p in pool.glob("*_chain.cif")}
    stale = sorted(name for name in existing if name not in wanted_names)
    for name in stale:
        p = existing[name]
        try:
            p.unlink()
            stats["n_removed_stale"] += 1
        except OSError as exc:  # noqa: PERF203
            stats["n_failed"] += 1
            stats["failures"].append({"file": str(p), "reason": f"无法清理陈旧池文件：{exc}"})
    if stale:
        warn(f"chain 池内清理 {len(stale)} 个不属于当前设计集的陈旧条目（例：{stale[:3]}）")

    for name, src in sorted(wanted.items()):
        dest = pool / name
        src_real = os.path.realpath(src)
        if reuse and dest.exists():
            if dest.is_symlink():
                if os.path.realpath(dest) == src_real:
                    stats["n_reused"] += 1
                    continue
                stats["n_retargeted"] += 1
            else:
                stats["n_reused"] += 1
                continue
        try:
            if dest.is_symlink() or dest.exists():
                dest.unlink()
            os.symlink(src_real, dest)
            stats["n_staged"] += 1
        except OSError:
            try:
                if dest.is_symlink() or dest.exists():
                    dest.unlink()
                shutil.copy2(src, dest)
                stats["n_staged"] += 1
            except Exception as exc:  # noqa: BLE001
                stats["n_failed"] += 1
                if len(stats["failures"]) < 100:
                    stats["failures"].append({"design_id": name, "reason": str(exc)})
    present = {p.name for p in pool.glob("*_chain.cif")}
    stats["n_pool_files"] = len(present)
    missing = sorted(wanted_names - present)
    stats["n_missing_after_stage"] = len(missing)
    if missing:
        stats["failures"].append({"reason": f"{len(missing)} 条 chain 未落到池中", "examples": missing[:5]})
    print(f"OK  chain 池：staged={stats['n_staged']} reused={stats['n_reused']} "
          f"retargeted={stats['n_retargeted']} stale_removed={stats['n_removed_stale']} "
          f"pool_files={stats['n_pool_files']} failed={stats['n_failed']}  -> {pool}")
    return stats


def pool_entries(pool: Path) -> list[tuple[str, str, int]]:
    entries: list[tuple[str, str, int]] = []
    for p in sorted(pool.glob("*_chain.cif")):
        real = os.path.realpath(p)
        try:
            size = Path(real).stat().st_size
        except OSError:
            real, size = "", -1
        did = p.name[: -len("_chain.cif")]
        entries.append((did, real, size))
    return entries


def pool_fingerprint(entries: list[tuple[str, str, int]]) -> str:
    h = hashlib.sha256()
    for did, real, size in entries:
        h.update(f"{did}\t{real}\t{size}\n".encode("utf-8"))
    return h.hexdigest()


# ---------------------------------------------------------------------------
# FoldSeek 聚类（全池一次）
# ---------------------------------------------------------------------------
def get_foldseek_exec(fs: dict) -> str:
    env_exec = os.environ.get("FOLDSEEK_EXEC", "")
    plan_exec = str(fs.get("exec", "") or "")
    tried: list[str] = []
    for cand in (plan_exec, env_exec, shutil.which("foldseek") or ""):
        if not cand:
            continue
        tried.append(cand)
        if Path(cand).is_file() and os.access(cand, os.X_OK):
            if env_exec and os.path.realpath(env_exec) != os.path.realpath(cand):
                warn(f"FOLDSEEK_EXEC={env_exec} 与 plan.foldseek.exec={cand} 不同；使用 {cand}")
            if plan_exec and os.path.realpath(cand) != os.path.realpath(plan_exec):
                warn(f"plan.foldseek.exec={plan_exec} 不可执行，改用 {cand}")
            os.environ["FOLDSEEK_EXEC"] = cand
            return cand
    die(f"找不到可执行 foldseek（尝试：{tried}）；检查 plan.foldseek.exec 或 FOLDSEEK_EXEC")
    raise AssertionError("unreachable")


def foldseek_version(exec_path: str) -> str | None:
    try:
        proc = subprocess.run([exec_path, "version"], capture_output=True, text=True, timeout=60)
    except Exception:  # noqa: BLE001
        return None
    text = (proc.stdout or "") + (proc.stderr or "")
    lines = [ln.strip() for ln in text.splitlines() if ln.strip()]
    return lines[0] if lines else None


def _cluster_map_stats(cmap: dict[str, int]) -> dict:
    vals = pd.Series(list(cmap.values()), dtype="int64")
    vc = vals.value_counts()
    return {
        "n_chains": int(len(cmap)),
        "n_clusters": int(vc.size),
        "n_singletons": int((vc == 1).sum()) if len(vc) else 0,
        "max_cluster_size": int(vc.max()) if len(vc) else 0,
        "median_cluster_size": round(float(vc.median()), 2) if len(vc) else 0.0,
    }


def _load_cluster_cache(path: Path, tm: float, align: int, fp: str,
                        expected_ids: set[str], fs_ver: str | None,
                        cov_mode: int) -> dict[str, int] | None:
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except Exception:  # noqa: BLE001
        return None
    if abs(float(payload.get("tm", -1)) - float(tm)) > 1e-9:
        return None
    if int(payload.get("alignment_type", -1)) != int(align):
        return None
    if int(payload.get("cov_mode", 0)) != int(cov_mode):
        return None
    cached_ver = payload.get("foldseek_version")
    if cached_ver and fs_ver and str(cached_ver) != str(fs_ver):
        warn(f"簇号缓存 {path.name} 的 foldseek 版本 {cached_ver} != 当前 {fs_ver}，忽略缓存重新聚类")
        return None
    if payload.get("pool_fingerprint") != fp:
        return None
    raw_map = payload.get("map")
    if not isinstance(raw_map, dict):
        return None
    cmap = {str(k): int(v) for k, v in raw_map.items()}
    if set(cmap.keys()) != expected_ids:
        return None
    return cmap


def run_clustering(pool: Path, tms: list[float], fs: dict, reuse: bool, fp: str,
                   cache_dir: Path, expected_ids: set[str]) -> tuple[dict[str, dict[str, int]], dict, str, str | None]:
    """全池一次性聚类（每阈值一次 easy-cluster）；单阈值失败记录后继续，不拖垮其它阈值。"""
    from rfproteina.inference_utils.foldseek import cluster_structures  # 延迟导入（--check 不需要）

    fs_exec = get_foldseek_exec(fs)
    fs_ver = foldseek_version(fs_exec)
    align = int(fs.get("alignment_type", 1))
    cov_mode = int(fs.get("cov_mode", 0))
    threads = int(fs.get("threads", 32))
    timeout = float(fs.get("timeout_seconds", 3600))
    cache_dir.mkdir(parents=True, exist_ok=True)
    cmaps: dict[str, dict[str, int]] = {}
    stats: dict[str, dict] = {}

    for tm in tms:
        lab = tm_label(tm)
        cache_path = cache_dir / f"cluster_tm{lab}.json"
        if reuse and cache_path.is_file():
            cached = _load_cluster_cache(cache_path, tm, align, fp, expected_ids,
                                         fs_ver, cov_mode)
            if cached is not None:
                cmaps[lab] = cached
                stats[lab] = {"tm": float(tm), "label": lab, "status": "ok", "reused": True,
                              "error": None, "wall_seconds": None,
                              **_cluster_map_stats(cached)}
                print(f"[cluster] TM={tm}: 复用缓存 {len(cached)} 链 / "
                      f"{stats[lab]['n_clusters']} 簇（{cache_path.name}）")
                continue
            warn(f"簇号缓存 {cache_path} 指纹/参数不匹配，重新聚类 TM={tm}")

        t0 = time.monotonic()
        err: str | None = None
        raw = None
        try:
            raw = cluster_structures(pool, tm_threshold=tm, alignment_type=align,
                                     timeout=timeout, threads=threads)
        except Exception as exc:  # noqa: BLE001 - 单阈值失败要能继续
            err = f"{type(exc).__name__}: {exc}"
        wall = round(time.monotonic() - t0, 2)

        if raw is not None:
            keys = {str(k) for k in raw.keys()}
            miss = sorted(expected_ids - keys)
            extra = sorted(keys - expected_ids)
            if miss or extra:
                err = (f"foldseek 返回链集合与池不一致：missing={len(miss)} extra={len(extra)}"
                       f"（missing 例 {miss[:3]} / extra 例 {extra[:3]}）")
                raw = None
        elif err is None:
            err = "cluster_structures 返回 None（foldseek 失败/超时）"

        if raw is None:
            stats[lab] = {"tm": float(tm), "label": lab, "status": "failed", "reused": False,
                          "error": err, "wall_seconds": wall, "n_chains": 0, "n_clusters": 0,
                          "n_singletons": 0, "max_cluster_size": 0, "median_cluster_size": 0.0}
            warn(f"FoldSeek 聚类失败（TM={tm}）：{err}")
            continue

        cmap = {str(k): int(v) for k, v in raw.items()}
        cmaps[lab] = cmap
        stats[lab] = {"tm": float(tm), "label": lab, "status": "ok", "reused": False,
                      "error": None, "wall_seconds": wall, **_cluster_map_stats(cmap)}
        payload = {
            "tm": float(tm), "tm_label": lab, "alignment_type": align,
            "cov_mode": int(fs.get("cov_mode", 0)), "threads": threads,
            "timeout_seconds": timeout, "foldseek_exec": fs_exec,
            "foldseek_version": fs_ver, "pool_fingerprint": fp,
            "n_chains": len(cmap), "cluster_stats": _cluster_map_stats(cmap),
            "map": {k: int(v) for k, v in sorted(cmap.items())},
            "created_at": pd.Timestamp.now().isoformat(timespec="seconds"),
        }
        try:
            cache_path.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n",
                                  encoding="utf-8")
        except OSError as exc:  # noqa: PERF203
            warn(f"写簇号缓存失败（不影响报告）：{cache_path}：{exc}")
        print(f"[cluster] TM={tm}: {stats[lab]['n_clusters']} 簇 / {len(cmap)} 链"
              f"（wall {wall}s，threads={threads}）")
    return cmaps, stats, fs_exec, fs_ver


# ---------------------------------------------------------------------------
# GPU-hours
# ---------------------------------------------------------------------------
def collect_gpu_hours(log_root: Path, arm_pairs: list[tuple[str, str]],
                      modes: list[str]) -> dict:
    """按 arm 汇总审计 GPU-h（再按 mode 求和，1 卡 × 秒）。

    * 新命名：``_logs/run_status_<MODE>_<ARM>_job<i>.tsv``，header 含
      ``mode / arm / job / ... / elapsed_seconds / ...``；按 arm 归集。
    * 兼容旧命名：``run_status_<MODE>_job*.tsv``（仅当该 mode 只有 1 个 arm 时可归属）；
      ``run_status_job*.tsv``（行里有 ``arm`` 列时按列归属；多 arm mode 且缺 arm 列则告警忽略）。
    * 任何 arm 没有可归属日志 → 该 arm GPU-h 回退 0 并告警；不做跨 arm 猜测/分摊。
    """
    by_arm: dict[tuple[str, str], dict] = {
        (m, a): {"mode": m, "arm": a, "gpu_hours": 0.0, "gpu_seconds": 0.0,
                 "files": [], "n_jobs": 0, "nonzero_exit_jobs": [], "warnings": []}
        for m, a in arm_pairs
    }
    out: dict = {
        "method": "sum(elapsed_seconds)/3600 per arm from _logs/run_status_<MODE>_<ARM>_job*.tsv "
                  "(1 GPU x seconds), then summed per mode; post-hoc AF3 evaluation only, "
                  "excludes generation",
        "log_root": str(log_root),
        "by_arm": {}, "by_mode": {m: 0.0 for m in modes},
        "gpu_seconds_by_arm": {}, "gpu_seconds_by_mode": {m: 0.0 for m in modes},
        "total": 0.0, "gpu_seconds_total": 0.0,
        "status_files": [], "used_files": [], "unused_files": [], "warnings": [],
    }

    def _finish() -> dict:
        for info in by_arm.values():
            info["gpu_seconds"] = round(float(info.get("gpu_seconds", 0.0)), 2)
            info["gpu_hours"] = round(info["gpu_seconds"] / 3600.0, 4)
        for m in modes:
            sec = sum(by_arm[(mm, a)]["gpu_seconds"] for (mm, a) in by_arm if mm == m)
            out["gpu_seconds_by_mode"][m] = round(sec, 2)
            out["by_mode"][m] = round(sec / 3600.0, 4)
        out["gpu_seconds_total"] = round(sum(out["gpu_seconds_by_mode"].values()), 2)
        out["total"] = round(sum(out["by_mode"].values()), 4)
        out["by_arm"] = {arm_key(m, a): info for (m, a), info in by_arm.items()}
        out["gpu_seconds_by_arm"] = {arm_key(m, a): info["gpu_seconds"] for (m, a), info in by_arm.items()}
        return out

    if not log_root.is_dir():
        msg = f"日志目录不存在：{log_root}；GPU-hours 回退为 0"
        out["warnings"].append(msg)
        warn(msg)
        for info in by_arm.values():
            info["warnings"].append(msg)
        return _finish()

    files = sorted(p for p in log_root.glob("run_status_*.tsv") if p.is_file())
    if not files:
        msg = f"未找到 run_status_*.tsv（{log_root}）；GPU-hours 回退为 0"
        out["warnings"].append(msg)
        warn(msg)
        for info in by_arm.values():
            info["warnings"].append(msg)
        return _finish()

    modes_sorted = sorted(modes, key=len, reverse=True)
    arms_by_mode: dict[str, list[str]] = {}
    for m, a in arm_pairs:
        arms_by_mode.setdefault(m, []).append(a)
    pair_set = set(arm_pairs)

    def _resolve_key(f_mode: str, f_arm: str, tag: str) -> tuple[tuple[str, str] | None, str]:
        if f_mode in modes and f_arm and (f_mode, f_arm) in pair_set:
            return (f_mode, f_arm), "row_cols"
        if tag:
            for m in modes_sorted:
                if tag == m:
                    alist = arms_by_mode.get(m, [])
                    if len(alist) == 1:
                        return (m, alist[0]), "filename_mode_single_arm"
                    return None, f"文件名 tag={tag} 缺 arm，且 mode 有 {len(alist)} 个 arm"
                if tag.startswith(m + "_"):
                    cand = tag[len(m) + 1:]
                    if (m, cand) in pair_set:
                        return (m, cand), "filename_mode_arm"
                    return None, f"文件名 arm={cand} 不在 plan（mode={m}）"
        if f_mode in modes:
            if f_arm and (f_mode, f_arm) in pair_set:
                return (f_mode, f_arm), "row_mode_arm"
            alist = arms_by_mode.get(f_mode, [])
            if len(alist) == 1:
                return (f_mode, alist[0]), "row_mode_single_arm"
            return None, f"行 mode={f_mode} 无 arm 列，且该 mode 有 {len(alist)} 个 arm"
        return None, f"无法归属（mode={f_mode or '?'} arm={f_arm or '?'} filetag={tag or '?'}）"

    unresolved: list[str] = []
    for path in files:
        tag = parse_status_name(path.name)
        try:
            with path.open(newline="", encoding="utf-8") as fh:
                rows = list(csv.DictReader(fh, delimiter="\t"))
        except Exception as exc:  # noqa: BLE001
            msg = f"解析 status 文件失败：{path}：{exc}"
            out["warnings"].append(msg)
            warn(msg)
            out["unused_files"].append(path.name)
            continue
        file_keys: set[tuple[str, str]] = set()
        for row in rows:
            sec_raw = row.get("elapsed_seconds")
            if sec_raw in (None, ""):
                continue
            try:
                sec = float(sec_raw)
            except ValueError:
                continue
            f_mode = _s(row.get("mode"))
            f_arm = _s(row.get("arm"))
            key, why = _resolve_key(f_mode, f_arm, tag)
            if key is None:
                if len(unresolved) < 50:
                    unresolved.append(f"{path.name}: {why}")
                continue
            info = by_arm[key]
            info["gpu_seconds"] += sec
            info["n_jobs"] += 1
            if path.name not in info["files"]:
                info["files"].append(path.name)
            file_keys.add(key)
            code = _s(row.get("exit_code", "0"))
            if code not in ("", "0", "0.0") and len(info["nonzero_exit_jobs"]) < 20:
                info["nonzero_exit_jobs"].append(
                    {"file": path.name, "job": row.get("job"), "exit_code": code})
        used = bool(file_keys)
        out["status_files"].append({
            "file": path.name, "tag": tag, "used": used,
            "arms": sorted(arm_key(m, a) for m, a in file_keys)})
        (out["used_files"] if used else out["unused_files"]).append(path.name)

    if unresolved:
        out["warnings"].append(f"{len(unresolved)} 行 status 无法归属到 (mode, arm)，已忽略（例：{unresolved[:3]}）")
    for (m, a), info in by_arm.items():
        info["gpu_seconds"] = round(info["gpu_seconds"], 2)
        info["gpu_hours"] = round(info["gpu_seconds"] / 3600.0, 4)
        if info["n_jobs"] == 0:
            msg = f"未找到可归属的 run_status 文件（mode={m} arm={a or '-'}，{log_root}）；GPU-hours 回退为 0"
            info["warnings"].append(msg)
            warn(msg)
        if info["nonzero_exit_jobs"]:
            info["warnings"].append(f"{len(info['nonzero_exit_jobs'])} 个分片 exit_code != 0，见 nonzero_exit_jobs")
        out["warnings"].extend(info["warnings"])
    if out["unused_files"]:
        out["warnings"].append(f"{len(out['unused_files'])} 个 status 文件未归属任何 arm（见 unused_files）")
    return _finish()


# ---------------------------------------------------------------------------
# 汇总
# ---------------------------------------------------------------------------
def summarize_one(g: pd.DataFrame, rec: dict) -> dict:
    """对一组设计（某 mode / mode+framework / mode+batch）计算摘要。"""
    rec = dict(rec)
    n = int(len(g))
    rec["n_attempts"] = n
    n_scored = int(g["af3dual_status"].eq("computed").sum())
    rec["n_scored"] = n_scored
    rec["n_missing"] = n - n_scored
    rec["n_scored_antibody"] = int(g["antibody_status"].eq("computed").sum())
    rec["n_scored_ppi"] = int(g["ppi_status"].eq("computed").sum())
    gpu = round(float(pd.to_numeric(g["gpu_hours_alloc"], errors="coerce").fillna(0.0).sum()), 4)
    rec["gpu_hours_eval"] = gpu

    for tag in TAGS:
        p = pd.to_numeric(g[TAG_PASS_COL[tag]], errors="coerce")
        n_pass = int(p.eq(1.0).sum())
        decided = int(p.notna().sum())
        rec[f"n_pass_{tag}"] = n_pass
        rec[f"pass_rate_{tag}"] = round(n_pass / n, 6) if n else None
        rec[f"pass_rate_decided_{tag}"] = round(n_pass / decided, 6) if decided else None
        clusters = g.loc[p.eq(1.0), "cluster_id"].dropna()
        sizes = clusters.value_counts()
        n_pc = int(clusters.nunique())
        rec[f"n_passer_clusters_{tag}"] = n_pc
        rec[f"n_stable_passer_clusters_{tag}"] = int((sizes >= 3).sum()) if len(sizes) else 0
        rec[f"n_singleton_passer_clusters_{tag}"] = int((sizes == 1).sum()) if len(sizes) else 0
        rec[f"max_passer_cluster_size_{tag}"] = int(sizes.max()) if len(sizes) else 0
        rec[f"passer_cluster_size_median_{tag}"] = round(float(sizes.median()), 3) if len(sizes) else 0.0
        rec[f"clusters_per_attempt_{tag}"] = round(n_pc / n, 6) if n else None
        rec[f"clusters_per_gpu_hour_{tag}"] = round(n_pc / gpu, 4) if gpu and gpu > 0 else None

    rec["n_high_quality"] = int(_num_series(g, "high_quality").eq(1.0).sum())
    rec["n_gray_zone_reserve"] = int(_num_series(g, "gray_zone_reserve").eq(1.0).sum())
    rec["n_clusters_all"] = int(g["cluster_id"].dropna().nunique())
    rec["cluster_diversity"] = round(rec["n_clusters_all"] / n, 6) if n else None
    rec["power_adequate"] = bool(n >= 10)
    sources = sorted({_s(v) for v in g["metrics_source"].dropna().unique() if _s(v)})
    rec["metrics_source"] = ",".join(sources)
    return rec


def assign_verdicts(rows: list[dict], primary_ok: bool) -> tuple[list[dict], str | None]:
    """两 mode 判定规则（详见 md / JSON 的 verdict_rule）；arm / batch 行仅作明细。

    * ``hold_underpowered``：n_attempts < 10
    * ``hold_clustering_failed``：主阈值聚类失败
    * ``hold_no_passers``：两 mode 在 af3dual/antibody/ppi 下全部 0 通过
    * ``hold_no_stable_family``：存在通过者，但没有任何 mode 形成 stable family
      （TM 主阈值簇内通过设计 >= 3）
    * 决策判据 tag：af3dual（首选）→ interface → antibody → ppi，取第一个在任一 mode 有通过者的
    * ``eliminate``：该 mode 在决策判据下没有 stable family（而另一 mode 有），或
      passing clusters / attempt < 最佳 mode 的 1/3
    * ``keep``：其余
    * ``arm`` 与 ``batch`` 行仅作明细，``verdict = "informational"``（判定只在 mode 层做：
      同一 mode 的各 arm 合并后才是该 mode 的通过/多样性/效率；P123 的两个候选 arm 不是两个 mode）
    """
    mode_rows = [r for r in rows if r["scope"] == "mode"]
    fw_rows = [r for r in rows if r["scope"] == "framework"]
    arm_rows = [r for r in rows if r["scope"] == "arm"]
    batch_rows = [r for r in rows if r["scope"] == "batch"]
    for r in arm_rows:
        r["verdict"] = "informational"
        r["verdict_reasons"] = (
            "candidate arm breakdown; no verdict (decision rule applies at mode scope only)")
    for r in batch_rows:
        r["verdict"] = "informational"
        r["verdict_reasons"] = "per-batch breakdown; no verdict (decision rule applies at mode scope only)"

    if not primary_ok:
        for r in mode_rows + fw_rows:
            r["verdict"] = "hold_clustering_failed"
            r["verdict_reasons"] = "primary TM clustering failed; cannot assess passer family diversity"
        return rows, None

    for r in mode_rows + fw_rows:
        if not r["power_adequate"]:
            r["verdict"] = "hold_underpowered"
            r["verdict_reasons"] = f"n_attempts={r['n_attempts']} < 10, 统计功效不足，不得据此淘汰"

    decision_tag: str | None = None
    for tag in ("af3dual", "interface", "antibody", "ppi"):
        if sum(r[f"n_pass_{tag}"] for r in mode_rows) > 0:
            decision_tag = tag
            break

    if decision_tag is None:
        for r in mode_rows + fw_rows:
            if r["power_adequate"]:
                r["verdict"] = "hold_no_passers"
                r["verdict_reasons"] = (
                    "all modes have 0 passers under af3dual/antibody/ppi; "
                    "criteria have no discriminative power in this round"
                )
        return rows, None

    powered = [r for r in mode_rows if r["power_adequate"]]
    any_stable = any(r[f"n_stable_passer_clusters_{decision_tag}"] > 0 for r in powered)
    if not any_stable:
        for r in mode_rows + fw_rows:
            if r["power_adequate"]:
                r["verdict"] = "hold_no_stable_family"
                r["verdict_reasons"] = (
                    f"存在 {decision_tag} 通过者，但没有任何 mode 形成 stable family"
                    f"（TM 主阈值簇内通过设计 >= 3）；raw 计数仅作描述，不作淘汰依据"
                )
        return rows, decision_tag

    best_ratio = max((r[f"clusters_per_attempt_{decision_tag}"] or 0.0) for r in powered)
    by_mode: dict[str, tuple[str, str]] = {}
    for r in mode_rows:
        if not r["power_adequate"]:
            by_mode[r["mode"]] = (r["verdict"], r["verdict_reasons"])
            continue
        reasons: list[str] = []
        if r[f"n_stable_passer_clusters_{decision_tag}"] == 0:
            reasons.append(f"no stable {decision_tag} passer family (cluster with >=3 designs) "
                           f"while another mode has one")
        ratio = r[f"clusters_per_attempt_{decision_tag}"]
        if ratio is not None and best_ratio > 0 and ratio < best_ratio / 3.0:
            reasons.append(f"{decision_tag} passing clusters/attempt {ratio:.4f} < best {best_ratio:.4f}/3")
        r["verdict"] = "eliminate" if reasons else "keep"
        r["verdict_reasons"] = "；".join(reasons) if reasons else (
            "meets keep criteria (powered; stable family present or efficiency within 1/3 of best)"
        )
        by_mode[r["mode"]] = (r["verdict"], r["verdict_reasons"])
    for r in fw_rows:
        if r["mode"] in by_mode:
            r["verdict"], r["verdict_reasons"] = by_mode[r["mode"]]
    return rows, decision_tag


# ---------------------------------------------------------------------------
# top clusters（每 mode 最佳簇 + TM95 子簇）
# ---------------------------------------------------------------------------
def build_top_clusters(g: pd.DataFrame, mode: str, arm_label: str, scope: str,
                       decision_tag: str | None, cmaps: dict[str, dict[str, int]],
                       primary_lab: str, max_per_mode: int = 20) -> list[dict]:
    """对一组设计（某 mode 全部 arm 或单个 arm）给出通过簇排序；rank=1 为最佳簇。"""
    rows: list[dict] = []
    if primary_lab not in cmaps or not len(g) or "cluster_id" not in g.columns:
        return rows
    deep_lab = max(cmaps.keys(), key=lambda k: int(k)) if cmaps else primary_lab
    deep_col = f"cluster_id_tm{deep_lab}"
    tag = decision_tag or "af3dual"
    pass_col = TAG_PASS_COL[tag]
    fw = ",".join(sorted({v for v in g["framework"].astype(str) if v}))
    passers = g[_eq1(g[pass_col])]
    pclusters = passers["cluster_id"].dropna()
    entries: list[tuple[int, int, float]] = []
    if len(pclusters):
        sizes = pclusters.value_counts()
        for cid, cnt in sizes.items():
            pc = passers[passers["cluster_id"].eq(cid)]
            ipae_pc = pd.to_numeric(pc["oracle_ppi.min_ipae_coi"], errors="coerce")
            min_ipae = float(ipae_pc.min()) if ipae_pc.notna().any() else float("inf")
            entries.append((int(cid), int(cnt), min_ipae))
        entries.sort(key=lambda x: (-x[1], x[2], x[0]))
    else:
        allc = g["cluster_id"].dropna()
        if len(allc):
            entries = [(int(allc.value_counts().index[0]), 0, float("inf"))]

    for rank, (cid, _, _) in enumerate(entries[:max_per_mode], start=1):
        members = g[g["cluster_id"].eq(cid)]
        pc = members[_eq1(members[pass_col])]
        pool = pc if len(pc) else members
        ipae = pd.to_numeric(pool["oracle_ppi.min_ipae_coi"], errors="coerce")
        pae = pd.to_numeric(pool["oracle_ppi.overall_pae"], errors="coerce")
        plddt = pd.to_numeric(pool["oracle_ppi.overall_plddt"], errors="coerce")
        grep = pd.to_numeric(pool["global_rep"], errors="coerce")
        tmp = pd.DataFrame({
            "_ipae": ipae.fillna(float("inf")),
            "_pae": pae.fillna(float("inf")),
            "_grep": grep.fillna(float("inf")),
        }, index=pool.index)
        best_idx = tmp.sort_values(["_ipae", "_pae", "_grep"]).index[0]
        best = pool.loc[best_idx]
        best_tags = ";".join(
            t for t, col in (("af3dual", "af3dual_pass"), ("antibody", "antibody_pass"),
                             ("ppi", "ppi_pass"), ("interface", "interface_pass"))
            if _num(best.get(col)) == 1.0
        )
        deep_passers: list[int] = []
        deep_all: list[int] = []
        if deep_col in members.columns:
            deep_all = sorted({int(x) for x in pd.to_numeric(members[deep_col], errors="coerce").dropna()})
            deep_passers = sorted({int(x) for x in pd.to_numeric(pc[deep_col], errors="coerce").dropna()})

        rows.append({
            "scope": scope,
            "mode": mode,
            "framework": fw,
            "arm": arm_label,
            "rank": rank,
            "is_best": int(rank == 1),
            "criterion": tag,
            "cluster_id": int(cid),
            "n_designs_in_cluster": int(len(members)),
            "n_pass_af3dual": int(_eq1(members["af3dual_pass"]).sum()),
            "n_pass_antibody": int(_eq1(members["antibody_pass"]).sum()),
            "n_pass_ppi": int(_eq1(members["ppi_pass"]).sum()),
            "n_pass_interface": int(_eq1(members["interface_pass"]).sum()),
            "best_design": _s(best.get("design_id")),
            "best_design_tier": _s(best.get("af3dual_tier")),
            "best_design_pass_tags": best_tags,
            "best_min_ipae_coi": round(float(ipae.min()), 3) if ipae.notna().any() else None,
            "best_overall_pae": round(float(pae.min()), 3) if pae.notna().any() else None,
            "best_overall_plddt": round(float(plddt.max()), 3) if plddt.notna().any() else None,
            "deep_threshold": round(int(deep_lab) / 100.0, 4),
            "deep_label": deep_lab,
            f"tm{deep_lab}_subclusters_passers": ",".join(map(str, deep_passers)),
            f"tm{deep_lab}_subclusters_all": ",".join(map(str, deep_all)),
            f"n_tm{deep_lab}_subclusters_passers": len(deep_passers),
        })
    return rows


def top_cluster_columns(deep_lab: str) -> list[str]:
    """mode_top_clusters.tsv 的规范列（空结果也写表头，便于下游读取）。"""
    return [
        "scope", "mode", "framework", "arm", "rank", "is_best", "criterion", "cluster_id",
        "n_designs_in_cluster",
        "n_pass_af3dual", "n_pass_antibody", "n_pass_ppi", "n_pass_interface",
        "best_design", "best_design_tier", "best_design_pass_tags",
        "best_min_ipae_coi", "best_overall_pae", "best_overall_plddt",
        "deep_threshold", "deep_label",
        f"tm{deep_lab}_subclusters_passers", f"tm{deep_lab}_subclusters_all",
        f"n_tm{deep_lab}_subclusters_passers",
    ]


# ---------------------------------------------------------------------------
# 写产物
# ---------------------------------------------------------------------------
def _write_tsv(df: pd.DataFrame, cols: list[str], path: Path, label: str) -> None:
    out = df.copy()
    for c in cols:
        if c not in out.columns:
            out[c] = ""
    out = out[cols]
    out.to_csv(path, sep="\t", index=False)
    print(f"OK  {label}={path}  rows={len(out)}")


def write_designs(df: pd.DataFrame, path: Path, tm_labels: list[str]) -> None:
    tm_cols = [f"cluster_id_tm{lab}" for lab in tm_labels]
    cols = [
        "mode", "framework", "arm", "batch", "seed", "rep", "global_rep", "candidate_slug",
        "design_id", "source_example_id", "example_id_gen", "link_name",
        "cif_path", "link_path", "bytes", "cif_sha256", "vhh_length", "sequence_sha256",
        "has_metrics", "metrics_example_id", "chain_of_interest",
        "designed_structure_path", "designed_chain_path",
        "oracle_ppi.overall_pae", "oracle_ppi.overall_plddt", "oracle_ppi.min_ipae_coi",
        "oracle_ppi.ptm_coi",
        "refolded_target_aligned_binder_rmsd.rmsd",
        "refolded_target_backbone_aligned_binder_rmsd.rmsd",
        "antibody.pass", "antibody.all_metrics_present", "ppi.pass", "ppi.all_metrics_present",
        "af3dual_status", "af3dual_pass", "af3dual_tier", "high_quality", "gray_zone_reserve",
        "antibody_status", "antibody_pass", "ppi_status", "ppi_pass",
        "interface_status", "interface_pass", "passer_any", "passer_tags",
        "cluster_id", "cluster_size",
    ] + tm_cols + ["gpu_hours_alloc"]
    _write_tsv(df, cols, path, "mode_designs")


def write_passers(df: pd.DataFrame, path: Path, tm_labels: list[str]) -> None:
    tm_cols = [f"cluster_id_tm{lab}" for lab in tm_labels]
    cols = [
        "mode", "framework", "arm", "batch", "seed", "rep", "global_rep", "design_id",
        "metrics_example_id", "cluster_id", "cluster_size",
    ] + tm_cols + [
        "oracle_ppi.overall_pae", "oracle_ppi.overall_plddt", "oracle_ppi.min_ipae_coi",
        "oracle_ppi.ptm_coi",
        "refolded_target_aligned_binder_rmsd.rmsd",
        "refolded_target_backbone_aligned_binder_rmsd.rmsd",
        "af3dual_tier", "af3dual_pass", "high_quality", "gray_zone_reserve",
        "antibody_pass", "ppi_pass", "interface_pass", "passer_any", "passer_tags",
    ]
    passers = df[_eq1(df["passer_any"])].copy()
    if len(passers) == 0:
        pd.DataFrame(columns=cols).to_csv(path, sep="\t", index=False)
        print(f"OK  mode_passers={path}  rows=0（本轮无任何判据通过者）")
        return
    combo = passers["mode"].astype(str) + "\x00" + passers["arm"].astype(str)
    passers["_order"] = combo.map({k: i for i, k in enumerate(pd.unique(combo))})
    passers["_grep"] = pd.to_numeric(passers["global_rep"], errors="coerce")
    passers = passers.sort_values(["_order", "_grep"], kind="stable")
    _write_tsv(passers, cols, path, "mode_passers")


def write_comparison(rows: list[dict], path: Path) -> pd.DataFrame:
    table = pd.DataFrame(rows)
    for c in COMPARISON_COLS:
        if c not in table.columns:
            table[c] = None
    table = table[COMPARISON_COLS]
    table.to_csv(path, index=False)
    print(f"OK  mode_comparison={path}  rows={len(table)}")
    return table


def _fmt(value, fmt: str = "str") -> str:
    if value is None:
        return "—"
    try:
        if pd.isna(value):
            return "—"
    except (TypeError, ValueError):
        pass
    if isinstance(value, (bool, np.bool_)):
        return "yes" if value else "no"
    if fmt == "int":
        return str(int(round(float(value))))
    if fmt == "3":
        return f"{float(value):.3f}"
    if fmt == "4":
        return f"{float(value):.4f}"
    if fmt == "pct2":
        return f"{float(value) * 100:.2f}%"
    if fmt == "pct1":
        return f"{float(value) * 100:.1f}%"
    if isinstance(value, float):
        text = f"{value:g}"
    else:
        text = str(value)
    return text.replace("|", "\\|").replace("\n", " ")


def md_table(rows: list[dict], cols: list[str], headers: list[str],
             fmts: dict[str, str] | None = None) -> str:
    fmts = fmts or {}
    lines = ["| " + " | ".join(headers) + " |", "|" + "|".join(["---"] * len(headers)) + "|"]
    for r in rows:
        lines.append("| " + " | ".join(_fmt(r.get(c), fmts.get(c, "str")) for c in cols) + " |")
    return "\n".join(lines)


def compute_extra(g: pd.DataFrame, gpu: float, crit: dict) -> dict:
    """md 直接回答用的附加统计（mode 级与 arm 级共用）。"""
    ex: dict = {
        "n_scored_interface": int(g["interface_status"].eq("computed").sum()),
        "pae": _series_stats(g["oracle_ppi.overall_pae"]),
        "plddt": _series_stats(g["oracle_ppi.overall_plddt"]),
        "ipae": _series_stats(g["oracle_ppi.min_ipae_coi"]),
        "ptm": _series_stats(g["oracle_ppi.ptm_coi"]),
    }
    pae_s = _num_series(g, "oracle_ppi.overall_pae")
    pld_s = _num_series(g, "oracle_ppi.overall_plddt")
    ipae_s = _num_series(g, "oracle_ppi.min_ipae_coi")
    ex["n_pae_ok"] = int(pae_s.lt(crit["pae_lt"]).sum())
    ex["n_plddt_ok"] = int(pld_s.gt(crit["plddt_gt"]).sum())
    ex["n_ipae_ok"] = int(ipae_s.le(crit["ipae_le"]).sum())
    ex["n_all3"] = int(g["af3dual_pass"].eq(1.0).sum())
    ex["raw_pass_per_gpu_hour"] = {}
    ex["clusters_per_gpu_hour"] = {}
    for tag in TAGS:
        p = g[TAG_PASS_COL[tag]]
        npass = int(p.eq(1.0).sum())
        ncl = int(g.loc[p.eq(1.0), "cluster_id"].dropna().nunique())
        ex["raw_pass_per_gpu_hour"][tag] = round(npass / gpu, 3) if gpu > 0 else None
        ex["clusters_per_gpu_hour"][tag] = round(ncl / gpu, 4) if gpu > 0 else None
    return ex


def write_markdown(ctx: dict, path: Path) -> None:
    df: pd.DataFrame = ctx["df"]
    modes: list[str] = ctx["modes"]
    arm_pairs: list[tuple[str, str]] = ctx["arm_pairs"]
    arm_meta: dict = ctx["arm_meta"]
    mode_meta: dict = ctx["mode_meta"]
    mode_rows: list[dict] = ctx["mode_rows"]
    arm_rows: list[dict] = ctx["arm_rows"]
    batch_rows: list[dict] = ctx["batch_rows"]
    top_rows: list[dict] = ctx["top_rows"]
    mode_extra: dict = ctx["mode_extra"]
    arm_extra: dict = ctx["arm_extra"]
    crit: dict = ctx["crit"]
    crit_info: dict = ctx["crit_info"]
    fs: dict = ctx["fs"]
    fs_exec: str = ctx["fs_exec"]
    fs_ver: str | None = ctx["fs_ver"]
    cluster_stats: dict = ctx["cluster_stats"]
    checks: dict = ctx["checks"]
    decision_tag: str | None = ctx["decision_tag"]
    tms: list[float] = ctx["tms"]
    primary_tm: float = ctx["primary_tm"]
    primary_lab: str = ctx["primary_lab"]
    raw_plan: dict = ctx["raw_plan"]
    versions: dict = ctx["versions"]
    chain_stats: dict = ctx["chain_stats"]
    expected_total: int = ctx["expected_total"]
    mode_expected: dict = ctx["mode_expected"]
    gpu_total: float = ctx["gpu_total"]
    gpu_all: dict = ctx["gpu_all"]

    mode_by = {r["mode"]: r for r in mode_rows}
    arm_by_key = {arm_key(r["mode"], r["arm"]): r for r in arm_rows}
    arm_order_keys = [arm_key(m, a) for m, a in arm_pairs]
    per_arm = checks["per_arm"]
    per_mode = checks["per_mode"]

    def _batch_info(m: str, a: str) -> tuple[int, str]:
        gb = df[df["mode"].eq(m) & df["arm"].eq(a)]
        batches = list(pd.unique(gb["batch"].astype(str)))
        reps = sorted({int(v) for v in gb.groupby("batch").size().tolist()}) if batches else []
        return len(batches), "/".join(str(x) for x in reps)

    def _layout_desc() -> str:
        parts = []
        for m in modes:
            arms_m = [a for (mm, a) in arm_pairs if mm == m]
            parts.append(f"{m}: " + ("、".join(f"`{a}`" for a in arms_m) if arms_m else "（无 arm）"))
        return "；".join(parts)

    arm_desc_parts = []
    for ak, (m, a) in zip(arm_order_keys, arm_pairs, strict=True):
        n_b, reps = _batch_info(m, a)
        arm_desc_parts.append(
            f"{ak}（{arm_meta[(m, a)]['expected_designs']} 设计 = {n_b} 个 seed 任务 × {reps} reps）")
    L: list[str] = []
    A = L.append

    A("# 阶段 5（p6000）跨 mode / arm 对比：P12（ADI-98218_seed_10086） vs P123（h-NbBCII10）")
    A("")
    A("> **账本边界声明**：p6000 不在旧 `0_campaign_ledger` 体系内。本报告由 "
      "`scripts/mode_compare.py` 从阶段 5 的新评估输出生成，**不读取、不写入**账本 SQLite / config，"
      "也不生成任何账本注册 payload（`framework_registration_proposal` 不适用于 p6000）。")
    A("")
    A(f"生成时间：{pd.Timestamp.now().isoformat(timespec='seconds')}　|　"
      f"plan：`{eval_paths.relative(Path(raw_plan.get('_path', str(eval_paths.DEFAULT_PLAN))))}`"
      f"（{raw_plan.get('version', '?')}）　|　"
      f"设计池：{len(df)} 条（" + " + ".join(f"{m} {int(df['mode'].eq(m).sum())}" for m in modes)
      + f"；{len(arm_pairs)} 个 arm）"
      f"　|　统一聚类：TM {', '.join(f'{t:g}' for t in tms)}（primary {primary_tm:g}）"
      f"　|　FoldSeek {fs_ver or '?'}")
    A("")
    A("**布局（mode → arm）**：每个 mode 含若干候选 arm（候选组），各 arm 独立评估、独立 manifest/指标表；"
      "本报告跨 mode 汇总（`scope=mode`），同时给出 arm 级候选组明细（`scope=arm`）与 seed 任务明细（`scope=batch`）。"
      "arm 行只作明细（`verdict=informational`）；保留/淘汰判定只在 mode 层做（见 4.6）。")
    A("")

    # ---------------- 1. 判据 ----------------
    A("## 1. 判据口径")
    A("")
    A(f"AF3 双阈值 v1（`{crit_info.get('id') or 'cd3vhh-af3dual-v1'}`，"
      f"`config/criteria_af3dual_v1.json`，immutable={crit_info.get('immutable')}）：")
    A("")
    crit_rows = [
        {"tier": "高质量带 high_quality",
         "def": f"`overall_pae < {crit['hq_pae_lt']:g}` 且 `overall_plddt > {crit['hq_plddt_gt']:g}`",
         "use": "参考带；单独报告，不等同于 baseline pass（pass 仍需 min_ipae_coi 门槛）"},
        {"tier": "基准合格线 baseline_pass（**passer**）",
         "def": (f"`overall_pae < {crit['pae_lt']:g}` 且 `overall_plddt > {crit['plddt_gt']:g}` "
                 f"且 `min_ipae_coi <= {crit['ipae_le']:g}`"),
         "use": "主判据；mode 对比与 verdict 的决策判据（存在通过者时优先 af3dual）"},
        {"tier": "灰色区间 gray_zone_reserve",
         "def": (f"三项指标齐全、未达 baseline_pass，且 `{crit['gray_lo']:g} <= overall_pae "
                 f"< {crit['gray_hi']:g}`"),
         "use": "备用池；不计入 passer，也不计入 fail"},
        {"tier": "fail", "def": "未落入以上任何一档", "use": "失败"},
        {"tier": "missing", "def": "任一必需指标（pAE / pLDDT / min_ipae_coi）缺失",
         "use": "独立三态；不当 0、不当 fail"},
    ]
    A(md_table(crit_rows, ["tier", "def", "use"], ["档位", "定义", "计数用途"]))
    A("")
    A("> 重叠说明：`high_quality` 是 pAE/pLDDT 的参考带（可与 passer 重叠；若 `min_ipae_coi` 缺失，"
      "该设计 `high_quality=1` 但 `af3dual_tier=missing`、`af3dual_pass` 仍为 missing）。"
      "`gray_zone_reserve` 是与 passer 不重叠的备用池（pAE 落在 [4,5) 且已通过 baseline 的设计归 passer）。"
      "`af3dual_tier` 的优先级：missing > high_quality_passer > baseline_passer > gray_zone_reserve > fail。")
    A("")
    A("`pLDDT` 在本项目为 **0-100 尺度**（`oracle_ppi.overall_plddt`），文献口径的 `pLDDT > 0.9` "
      f"因此实现为 `> {crit['plddt_gt']:g}`。阈值来源："
      f"`{crit_info.get('path')}`（sha256 `{(crit_info.get('sha256') or '')[:12]}…`）；"
      "收紧/放宽须新建 v2，不得原地改 v1。所有 arm 共用同一 `criteria_af3dual_v1` 阈值。")
    A("")
    pc_blocks: dict[str, dict] = {}
    for (m, a) in arm_pairs:
        pc_blocks[arm_key(m, a)] = (arm_meta[(m, a)].get("pass_criteria") or {})
    with_pc = [k for k, v in pc_blocks.items() if v.get("antibody") or v.get("ppi")]
    A("并行判据（不互相替代，并列报告；判定直接取指标表的 pass 列，用 `all_metrics_present == 1` 门控）：")
    A("")
    if with_pc:
        first = pc_blocks[with_pc[0]]
        same = all(pc_blocks[k].get("antibody") == first.get("antibody")
                   and pc_blocks[k].get("ppi") == first.get("ppi") for k in with_pc)
        if same and len(with_pc) == len(arm_pairs):
            A(f"* `antibody.pass == 1`（`cd3vhh-antibody-v1`，各 arm 阈值一致）："
              f"{fmt_pass_criteria(first.get('antibody') or {})}")
            A(f"* `ppi.pass == 1`（RFD4 ppi 判据，各 arm 阈值一致）："
              f"{fmt_pass_criteria(first.get('ppi') or {})}")
        else:
            for k in with_pc:
                A(f"* `{k}`：antibody = {fmt_pass_criteria(pc_blocks[k].get('antibody') or {})}；"
                  f"ppi = {fmt_pass_criteria(pc_blocks[k].get('ppi') or {})}")
            if len(with_pc) < len(arm_pairs):
                A(f"* 其余 arm 未从 resolved_evaluate.yaml 解析到阈值："
                  f"{[k for k in pc_blocks if k not in with_pc]}（见 JSON companion_criteria）")
    else:
        A(f"* `antibody.pass == 1`：{fmt_pass_criteria({})}")
        A(f"* `ppi.pass == 1`：{fmt_pass_criteria({})}")
    A("* `interface`（本报告合并口径）：`antibody.pass == 1` **且** `ppi.pass == 1`")
    A("* 门控：`all_metrics_present != 1` 或 pass 列缺失 ⇒ 该判据记 `missing`（decided pass rate 的分母只含已计算设计）")
    A("")
    A("三态约定：`pass`（1）、`fail`（0）、`missing`（空）。`n_attempts` 为设计分母；"
      "`pass_rate_*` 分母为 `n_attempts`（expected），`pass_rate_decided_*` 分母为该判据已计算设计数。"
      "mode 行 = 该 mode 全部 arm 合并；arm 行 = 该候选 arm；batch 行 = 该 arm 内某 seed 任务。")
    A("")

    # ---------------- 2. 数据覆盖与审计 ----------------
    A("## 2. 数据覆盖与审计")
    A("")
    A("### 2.1 按 mode 汇总（全部 arm 合并）")
    A("")
    cov_modes = []
    for m in modes:
        mm = mode_meta[m]
        r = mode_by[m]
        cov_modes.append({
            "mode": m, "framework": mm["framework"], "arms": mm["n_arms"],
            "expected": mm["expected_designs"], "manifest": mm["n_manifest_rows"],
            "metrics_rows": mm["n_metrics_rows"], "matched": mm["attach"]["n_matched"],
            "unmatched": mm["attach"]["n_unmatched_metrics"],
            "scored": r["n_scored"], "missing": r["n_missing"],
            "source": mm["metrics_source"],
            "chain_expected": mm["chain_stats"]["n_chain_expected"],
            "chain_available": mm["chain_stats"]["n_chain_available"],
            "gpu_hours": mm["gpu_hours_eval"],
            "status_files": len(mm["gpu"]["files"]),
        })
    A(md_table(
        cov_modes,
        ["mode", "framework", "arms", "expected", "manifest", "metrics_rows", "matched", "unmatched",
         "scored", "missing", "source", "chain_expected", "chain_available", "gpu_hours", "status_files"],
        ["mode", "framework", "arms", "expected", "manifest", "metrics rows", "matched", "unmatched",
         "scored", "missing", "metrics source", "chains expected", "chains available",
         "GPU-h (eval)", "run_status files"],
        {"arms": "int", "expected": "int", "manifest": "int", "metrics_rows": "int", "matched": "int",
         "unmatched": "int", "scored": "int", "missing": "int",
         "chain_expected": "int", "chain_available": "int", "gpu_hours": "3", "status_files": "int"},
    ))
    A("")
    A("### 2.2 按 arm（候选组）明细")
    A("")
    cov_arms = []
    for (m, a) in arm_pairs:
        am = arm_meta[(m, a)]
        ar = arm_by_key[arm_key(m, a)]
        cov_arms.append({
            "mode": m, "framework": am["framework"], "arm": a,
            "expected": am["expected_designs"], "manifest": am["n_manifest_rows"],
            "metrics_rows": am["n_metrics_rows"], "matched": am["attach"]["n_matched"],
            "unmatched": am["attach"]["n_unmatched_metrics"],
            "scored": ar["n_scored"], "missing": ar["n_missing"],
            "source": am["metrics_source"],
            "chain_expected": am["chain_stats"]["n_chain_expected"],
            "chain_available": am["chain_stats"]["n_chain_available"],
            "gpu_hours": am["gpu_hours_eval"],
            "status_files": len(am["gpu"]["files"]),
        })
    A(md_table(
        cov_arms,
        ["mode", "framework", "arm", "expected", "manifest", "metrics_rows", "matched", "unmatched",
         "scored", "missing", "source", "chain_expected", "chain_available", "gpu_hours", "status_files"],
        ["mode", "framework", "arm", "expected", "manifest", "metrics rows", "matched", "unmatched",
         "scored", "missing", "metrics source", "chains expected", "chains available",
         "GPU-h (eval)", "run_status files"],
        {"expected": "int", "manifest": "int", "metrics_rows": "int", "matched": "int",
         "unmatched": "int", "scored": "int", "missing": "int",
         "chain_expected": "int", "chain_available": "int", "gpu_hours": "3", "status_files": "int"},
    ))
    A("")
    A("审计 checks（完整版见 `mode_comparison.json` 的 `checks`）：")
    A("")
    A(f"* `n_designs_equals_expected` = **{_fmt(checks['n_designs_equals_expected'], 'bool')}**"
      f"（n_designs={checks['n_designs']}，expected_total={expected_total} = 各 arm expected 之和）")
    A(f"* `design_ids_unique` = **{_fmt(checks['design_ids_unique'], 'bool')}**；"
      f"arms={checks['arms_count']}（{', '.join(checks['arm_order'])}）")
    A("* 各 mode 设计数："
      + "；".join(f"{m}: manifest={per_mode[m]['manifest_rows']} / expected={per_mode[m]['expected_designs']}"
                  f"（arms {per_mode[m]['arms_expected_sum']}）→ "
                  f"{'OK' if per_mode[m]['manifest_matches_expected'] else 'MISMATCH'}"
                  for m in modes))
    A("* 各 arm 设计数："
      + "；".join(f"{ak}: manifest={per_arm[ak]['manifest_rows']} / expected={per_arm[ak]['expected_designs']}"
                  f" → {'OK' if per_arm[ak]['manifest_matches_expected'] else 'MISMATCH'}"
                  for ak in arm_order_keys))
    A(f"* `arms_expected_sum_equals_mode_expected_total` = "
      f"**{_fmt(checks['arms_expected_sum_equals_mode_expected_total'], 'bool')}**")
    A("* missing（AF3 指标缺失，三态中的 missing）："
      + "；".join(f"{m} {per_mode[m]['n_missing']}/{per_mode[m]['n_attempts']}" for m in modes)
      + f"（合计 {checks['missing_total']}）；按 arm："
      + "；".join(f"{ak} {per_arm[ak]['n_missing']}/{per_arm[ak]['n_attempts']}" for ak in arm_order_keys))
    A(f"* 指标行全部匹配 manifest：**{_fmt(checks['metrics_all_rows_matched'], 'bool')}**"
      f"（unmatched：" + "；".join(f"{ak}={per_arm[ak]['n_unmatched_metrics']}" for ak in arm_order_keys) + "）")
    A(f"* 主阈值 TM{tm_disp(primary_lab)}（label {primary_lab}）聚类："
      f"**{_fmt(checks['cluster_primary_ok'], 'bool')}**；"
      f"各阈值状态：" + "；".join(f"TM{tm_disp(lab)}={st['status']}" for lab, st in
                                  sorted(cluster_stats.items(), key=lambda kv: int(kv[0])))
      + f"；池内链数 {checks['n_pool_chains']}；簇覆盖完整 **{_fmt(checks['cluster_coverage_complete'], 'bool')}**")
    A(f"* chain 池：expected={chain_stats['n_chain_expected']}，available={chain_stats['n_chain_available']}，"
      f"无 chain_path {chain_stats['n_no_chain_path']}，文件缺失 {chain_stats['n_chain_file_missing']}，"
      f"入池 {checks['n_pool_chains']}")
    A(f"* GPU-h 完整（各 mode > 0）：**{_fmt(checks['gpu_hours_complete'], 'bool')}**；"
      f"按 arm 完整：**{_fmt(all(checks['gpu_hours_complete_by_arm'].values()), 'bool')}**；"
      + "；".join(f"{m} {mode_meta[m]['gpu_hours_eval']} GPU-h" for m in modes)
      + "（按 arm：" + "；".join(f"{ak} {arm_meta[(m, a)]['gpu_hours_eval']}"
                                 for ak, (m, a) in zip(arm_order_keys, arm_pairs, strict=True)) + "）")
    warn_lines = list(dict.fromkeys(w for m in modes for w in mode_meta[m]["gpu"]["warnings"]))
    if warn_lines:
        A(f"* GPU-h 告警：" + "；".join(f"`{w}`" for w in warn_lines))
    if checks.get("unused_status_files"):
        A(f"* 未归属任何 arm 的 status 文件（已忽略）：{checks['unused_status_files']}")
    if checks.get("manifest_arm_mismatch_by_arm"):
        mm_bad = {k: v for k, v in checks["manifest_arm_mismatch_by_arm"].items() if v}
        if mm_bad:
            A(f"* manifest `arm` 列与目录不一致的行数：{mm_bad}")
    A(f"* 判据配置已读取：**{_fmt(checks['criteria_config_present'], 'bool')}**；"
      f"`ledger_touched` = **{_fmt(checks['ledger_touched'], 'bool')}**（本脚本无 SQLite/ledger 代码路径）")
    A("")

    # ---------------- 3. 主对比表 ----------------
    A("## 3. 主对比表（mode / framework / arm）")
    A("")
    A("> 每个 mode 只有 1 个 framework（P12 → ADI-98218_seed_10086，P123 → h-NbBCII10），"
      "因此 `scope=framework` 与 `scope=mode` 数值相同；跨 mode 对比即跨 framework 对比。"
      "P123 的两个候选 arm 合并后才构成 P123 的 mode 级数字。")
    A("")
    main_cols = [
        "mode", "framework", "n_attempts", "n_scored", "n_missing",
        "n_pass_af3dual", "pass_rate_af3dual", "pass_rate_decided_af3dual",
        "n_pass_antibody", "n_pass_ppi", "n_pass_interface",
        "n_passer_clusters_af3dual", "n_stable_passer_clusters_af3dual",
        "n_passer_clusters_interface", "n_stable_passer_clusters_interface",
        "n_clusters_all", "cluster_diversity", "gpu_hours_eval",
        "clusters_per_gpu_hour_af3dual", "clusters_per_gpu_hour_interface", "verdict",
    ]
    main_heads = [
        "mode", "framework", "attempts", "scored", "missing",
        "pass af3dual", "rate (exp)", "rate (dec)",
        "pass antibody", "pass ppi", "pass interface",
        "clusters af3dual", "stable af3dual",
        "clusters interface", "stable interface",
        "distinct clusters", "cluster diversity", "GPU-h (eval)",
        "clusters/GPU-h af3dual", "clusters/GPU-h interface", "verdict",
    ]
    A(md_table(mode_rows, main_cols, main_heads, {
        "n_attempts": "int", "n_scored": "int", "n_missing": "int",
        "n_pass_af3dual": "int", "n_pass_antibody": "int", "n_pass_ppi": "int",
        "n_pass_interface": "int",
        "pass_rate_af3dual": "pct2", "pass_rate_decided_af3dual": "pct2",
        "n_passer_clusters_af3dual": "int", "n_stable_passer_clusters_af3dual": "int",
        "n_passer_clusters_interface": "int", "n_stable_passer_clusters_interface": "int",
        "n_clusters_all": "int", "cluster_diversity": "3", "gpu_hours_eval": "3",
        "clusters_per_gpu_hour_af3dual": "4", "clusters_per_gpu_hour_interface": "4",
    }))
    A("")
    A("### 3.1 各 arm（候选组）对比表")
    A("")
    arm_cols = [
        "mode", "arm", "n_attempts", "n_scored", "n_missing",
        "n_pass_af3dual", "pass_rate_af3dual", "pass_rate_decided_af3dual",
        "n_pass_antibody", "n_pass_ppi", "n_pass_interface",
        "n_passer_clusters_af3dual", "n_stable_passer_clusters_af3dual",
        "n_passer_clusters_interface", "n_stable_passer_clusters_interface",
        "n_clusters_all", "gpu_hours_eval", "clusters_per_gpu_hour_af3dual",
        "clusters_per_gpu_hour_interface", "verdict",
    ]
    arm_heads = [
        "mode", "arm", "attempts", "scored", "missing",
        "pass af3dual", "rate (exp)", "rate (dec)",
        "pass antibody", "pass ppi", "pass interface",
        "clusters af3dual", "stable af3dual",
        "clusters interface", "stable interface",
        "distinct clusters", "GPU-h (eval)", "clusters/GPU-h af3dual",
        "clusters/GPU-h interface", "verdict",
    ]
    A(md_table(arm_rows, arm_cols, arm_heads, {
        "n_attempts": "int", "n_scored": "int", "n_missing": "int",
        "n_pass_af3dual": "int", "n_pass_antibody": "int", "n_pass_ppi": "int",
        "n_pass_interface": "int",
        "pass_rate_af3dual": "pct2", "pass_rate_decided_af3dual": "pct2",
        "n_passer_clusters_af3dual": "int", "n_stable_passer_clusters_af3dual": "int",
        "n_passer_clusters_interface": "int", "n_stable_passer_clusters_interface": "int",
        "n_clusters_all": "int", "gpu_hours_eval": "3",
        "clusters_per_gpu_hour_af3dual": "4", "clusters_per_gpu_hour_interface": "4",
    }))
    A("")
    A("各判据拆解（长表；`n_scored` 为对应判据已计算设计数；含 mode 行与 arm 行）：")
    A("")
    long_rows = []
    for r in mode_rows:
        m = r["mode"]
        ex = mode_extra[m]
        for tag in TAGS:
            n_dec = (r["n_scored"] if tag == "af3dual"
                     else r["n_scored_antibody"] if tag == "antibody"
                     else r["n_scored_ppi"] if tag == "ppi"
                     else ex["n_scored_interface"])
            long_rows.append({
                "scope": "mode", "mode": m, "arm": "ALL", "criterion": tag,
                "n_attempts": r["n_attempts"], "n_scored": n_dec,
                "n_pass": r[f"n_pass_{tag}"], "pass_rate": r[f"pass_rate_{tag}"],
                "pass_rate_decided": r[f"pass_rate_decided_{tag}"],
                "n_passer_clusters": r[f"n_passer_clusters_{tag}"],
                "n_stable": r[f"n_stable_passer_clusters_{tag}"],
                "max_passer_cluster_size": r[f"max_passer_cluster_size_{tag}"],
                "clusters_per_gpu_hour": r[f"clusters_per_gpu_hour_{tag}"],
            })
    for r in arm_rows:
        ak = arm_key(r["mode"], r["arm"])
        ex = arm_extra[ak]
        for tag in TAGS:
            n_dec = (r["n_scored"] if tag == "af3dual"
                     else r["n_scored_antibody"] if tag == "antibody"
                     else r["n_scored_ppi"] if tag == "ppi"
                     else ex["n_scored_interface"])
            long_rows.append({
                "scope": "arm", "mode": r["mode"], "arm": r["arm"], "criterion": tag,
                "n_attempts": r["n_attempts"], "n_scored": n_dec,
                "n_pass": r[f"n_pass_{tag}"], "pass_rate": r[f"pass_rate_{tag}"],
                "pass_rate_decided": r[f"pass_rate_decided_{tag}"],
                "n_passer_clusters": r[f"n_passer_clusters_{tag}"],
                "n_stable": r[f"n_stable_passer_clusters_{tag}"],
                "max_passer_cluster_size": r[f"max_passer_cluster_size_{tag}"],
                "clusters_per_gpu_hour": r[f"clusters_per_gpu_hour_{tag}"],
            })
    A(md_table(long_rows,
               ["scope", "mode", "arm", "criterion", "n_attempts", "n_scored", "n_pass",
                "pass_rate", "pass_rate_decided", "n_passer_clusters", "n_stable",
                "max_passer_cluster_size", "clusters_per_gpu_hour"],
               ["scope", "mode", "arm", "criterion", "attempts", "scored", "pass",
                "rate (exp)", "rate (dec)", "passer clusters", "stable families",
                "max passer cluster", "clusters/GPU-h"],
               {"n_attempts": "int", "n_scored": "int", "n_pass": "int",
                "pass_rate": "pct2", "pass_rate_decided": "pct2",
                "n_passer_clusters": "int", "n_stable": "int",
                "max_passer_cluster_size": "int", "clusters_per_gpu_hour": "4"}))
    A("")

    # ---------------- 4. 直接回答 ----------------
    A("## 4. 直接回答")
    A("")
    A("### 4.1 哪个 mode 的通过者更多 / 更多样？")
    A("")
    if not checks["cluster_primary_ok"]:
        A(f"* **主阈值 TM{tm_disp(primary_lab)} 聚类失败**，无法比较通过簇/家族多样性；"
          "仅能报告 raw 通过数，verdict 全部为 `hold_clustering_failed`。")
        A("")
    for tag in TAGS:
        parts = []
        for r in mode_rows:
            parts.append(f"{r['mode']}: {r[f'n_pass_{tag}']} 通过"
                         f" / {r[f'n_passer_clusters_{tag}']} 簇"
                         f" / {r[f'n_stable_passer_clusters_{tag}']} 稳定家族"
                         f"（最大簇 {r[f'max_passer_cluster_size_{tag}']}）")
        raw_vals = {r["mode"]: r[f"n_pass_{tag}"] for r in mode_rows}
        stable_vals = {r["mode"]: r[f"n_stable_passer_clusters_{tag}"] for r in mode_rows}
        raw_max = max(raw_vals.values())
        raw_txt = ("持平" if len({v for v in raw_vals.values()}) == 1
                   else "、".join(m for m, v in raw_vals.items() if v == raw_max))
        stable_max = max(stable_vals.values())
        stable_txt = ("持平" if len({v for v in stable_vals.values()}) == 1
                      else "、".join(m for m, v in stable_vals.items() if v == stable_max))
        A(f"* **{TAG_LABELS[tag]}**：`{'；'.join(parts)}` → raw 通过数更多：**{raw_txt}**；"
          f"稳定家族（≥3 设计）更多：**{stable_txt}**。")
    A("")
    if not checks["cluster_primary_ok"]:
        A("* **结论**：主阈值聚类失败，无法判定谁更多样；修复聚类后重跑。")
    elif decision_tag is None:
        A("* **结论**：两 mode 在 `af3dual` / `antibody` / `ppi` 三个原始判据下均 **0 通过**，"
          "当前没有可比较的通过者，也无从判断谁更多样；`verdict` 全部为 `hold_no_passers`。"
          "见 4.5 的 AF3 dual v1 分辨力分析。")
    else:
        A(f"* **结论（决策判据 = `{decision_tag}`，按 af3dual → interface → antibody → ppi 顺序取首个有通过者的判据）**：")
        for r in mode_rows:
            A(f"  * {r['mode']}（{mode_meta[r['mode']]['n_arms']} 个 arm 合并）："
              f"{r[f'n_pass_{decision_tag}']} 通过 / "
              f"{r[f'n_passer_clusters_{decision_tag}']} 个通过簇 / "
              f"{r[f'n_stable_passer_clusters_{decision_tag}']} 个稳定家族（≥3 设计），"
              f"簇内最大通过数 {r[f'max_passer_cluster_size_{decision_tag}']}；verdict=`{r['verdict']}`。")
        higher = [r["mode"] for r in mode_rows
                  if r[f"n_passer_clusters_{decision_tag}"] == max(x[f"n_passer_clusters_{decision_tag}"] for x in mode_rows)]
        if len(higher) == len(mode_rows):
            A(f"  * 两 mode 的通过簇数持平（均为 "
              f"{mode_rows[0][f'n_passer_clusters_{decision_tag}']}），但稳定家族数/最大簇/raw 通过数"
              f"仍有差异（见上）；verdict 判定依据见 4.6，单位算力见 4.3。")
        else:
            A(f"  * 通过簇数更多的 mode：**{', '.join(higher)}**。")
    A("")

    A("### 4.2 各候选 arm 对比（mode 内候选组）")
    A("")
    A("> arm 是 mode 内的候选组（" + _layout_desc() + "），各 arm 独立评估；本 plan 各 arm："
      + "；".join(arm_desc_parts) + "。arm 行只作明细（`verdict=informational`），mode 级判定在 4.6。")
    A("")
    for tag in TAGS:
        parts = [f"{arm_key(ar['mode'], ar['arm'])}: {ar[f'n_pass_{tag}']} 通过"
                 f" / {ar[f'n_passer_clusters_{tag}']} 簇 / {ar[f'n_stable_passer_clusters_{tag}']} 稳定家族"
                 f"（最大簇 {ar[f'max_passer_cluster_size_{tag}']}）" for ar in arm_rows]
        A(f"* **{TAG_LABELS[tag]}**：`{'；'.join(parts)}`。")
        for m in modes:
            ms = [ar for ar in arm_rows if ar["mode"] == m]
            if len(ms) <= 1:
                continue
            raw_v = {arm_key(m, ar["arm"]): ar[f"n_pass_{tag}"] for ar in ms}
            st_v = {arm_key(m, ar["arm"]): ar[f"n_stable_passer_clusters_{tag}"] for ar in ms}
            best_raw = [k for k, v in raw_v.items() if v == max(raw_v.values())]
            best_st = [k for k, v in st_v.items() if v == max(st_v.values())]
            raw_txt = "持平" if len(best_raw) == len(raw_v) else "、".join(best_raw)
            st_txt = "持平" if len(best_st) == len(st_v) else "、".join(best_st)
            A(f"  * {m} 内 arm 对比：raw 通过数更多：**{raw_txt}**；稳定家族更多：**{st_txt}**。")
    A("")
    A("* **各 arm AF3 missing**："
      + "；".join(f"{arm_key(ar['mode'], ar['arm'])} {ar['n_missing']}/{ar['n_attempts']}"
                  f"（scored {ar['n_scored']}）" for ar in arm_rows) + "。")
    A("* 注意：同一 mode 的多个 arm 是该 mode 同一 framework 下的候选组（不同 seed 任务集合），"
      "不是独立 mode；它们合并为该 mode 的 mode 级数字后再与另一 mode 比较。")
    A("")

    A("### 4.3 单位算力（eval GPU-h）产出：哪个 mode / arm 更高效？")
    A("")
    if not checks["gpu_hours_complete"]:
        A("* GPU-h 不完整（至少一个 mode 的 run_status 日志缺失或为 0），以下单位算力项有空值；"
          "请补跑/确认 `_logs/run_status_<MODE>_<ARM>_job*.tsv` 后重算。")
        A("")
    eff_rows = []
    for r in mode_rows:
        m = r["mode"]
        for tag in TAGS:
            ex = mode_extra[m]
            eff_rows.append({
                "scope": "mode", "mode": m, "arm": "ALL", "criterion": tag,
                "n_pass": r[f"n_pass_{tag}"],
                "gpu_hours_eval": r["gpu_hours_eval"],
                "raw_pass_per_gpu_hour": ex["raw_pass_per_gpu_hour"].get(tag),
                "passer_clusters": r[f"n_passer_clusters_{tag}"],
                "clusters_per_gpu_hour": r[f"clusters_per_gpu_hour_{tag}"],
            })
    for r in arm_rows:
        ak = arm_key(r["mode"], r["arm"])
        for tag in TAGS:
            ex = arm_extra[ak]
            eff_rows.append({
                "scope": "arm", "mode": r["mode"], "arm": r["arm"], "criterion": tag,
                "n_pass": r[f"n_pass_{tag}"],
                "gpu_hours_eval": r["gpu_hours_eval"],
                "raw_pass_per_gpu_hour": ex["raw_pass_per_gpu_hour"].get(tag),
                "passer_clusters": r[f"n_passer_clusters_{tag}"],
                "clusters_per_gpu_hour": r[f"clusters_per_gpu_hour_{tag}"],
            })
    A(md_table(eff_rows,
               ["scope", "mode", "arm", "criterion", "n_pass", "gpu_hours_eval",
                "raw_pass_per_gpu_hour", "passer_clusters", "clusters_per_gpu_hour"],
               ["scope", "mode", "arm", "criterion", "pass", "GPU-h (eval)", "raw pass / GPU-h",
                "passer clusters", "clusters / GPU-h"],
               {"n_pass": "int", "gpu_hours_eval": "3", "raw_pass_per_gpu_hour": "3",
                "passer_clusters": "int", "clusters_per_gpu_hour": "4"}))
    A("")
    for tag in TAGS:
        vals = {r["mode"]: (r[f"n_pass_{tag}"], r[f"n_passer_clusters_{tag}"],
                            mode_extra[r["mode"]]["raw_pass_per_gpu_hour"].get(tag),
                            mode_extra[r["mode"]]["clusters_per_gpu_hour"].get(tag))
                for r in mode_rows}
        if any(v[2] is None for v in vals.values()):
            A(f"* mode 级 {tag}：GPU-h 缺失，无法比较单位算力产出。")
        else:
            parts = [f"{m}: {v[0]} 通过/{v[2]:.3f} 通过·GPU-h⁻¹、{v[1]} 簇/{v[3]:.4f} 簇·GPU-h⁻¹"
                     for m, v in vals.items()]
            best_raw = max(vals, key=lambda m: (vals[m][2], vals[m][3]))
            A(f"* mode 级 {tag}：{'；'.join(parts)} → 单位算力更高：**{best_raw}**。")
    A("")
    for tag in TAGS:
        vals = {arm_key(r["mode"], r["arm"]): (r[f"n_pass_{tag}"], r[f"n_passer_clusters_{tag}"],
                                               arm_extra[arm_key(r["mode"], r["arm"])]["raw_pass_per_gpu_hour"].get(tag),
                                               r[f"clusters_per_gpu_hour_{tag}"])
                for r in arm_rows}
        if any(v[2] is None for v in vals.values()):
            A(f"* arm 级 {tag}：GPU-h 缺失，无法比较单位算力产出。")
            continue
        parts = [f"{k}: {v[0]} 通过/{v[2]:.3f} 通过·GPU-h⁻¹、{v[1]} 簇/{v[3]:.4f} 簇·GPU-h⁻¹"
                 for k, v in vals.items()]
        best_raw = max(vals, key=lambda k: (vals[k][2], vals[k][3]))
        A(f"* arm 级 {tag}：{'；'.join(parts)} → 单位算力更高：**{best_raw}**。")
    A("")
    A("> 口径：`gpu_hours_eval` 仅为事后 AF3 评估耗时（新状态文件 "
      "`_logs/run_status_<MODE>_<ARM>_job*.tsv` 的 `elapsed_seconds` 之和，按 arm 求和再按 mode 求和，1 卡 × 秒），"
      "不含 `4_expend_generate_p6000` 生成算力。各 mode 设计数："
      + "；".join(f"{m} {mode_meta[m]['expected_designs']}" for m in modes)
      + "；各 arm 设计数："
      + "；".join(f"{ak} {arm_meta[(m, a)]['expected_designs']}"
                  for ak, (m, a) in zip(arm_order_keys, arm_pairs, strict=True))
      + "。因此 `clusters/GPU-h` 与 raw pass/GPU-h 是比绝对数更公平的效率口径；"
      "arm 间因各 1000 设计且 GPU-h 独立计量而可直接比较。")
    A("")

    A(f"### 4.4 每个 mode 与每个 arm 的最佳簇（TM{tm_disp(ctx['deep_lab'])} 子簇）")
    A("")
    if top_rows:
        best_rows = [r for r in top_rows if r.get("is_best") == 1]
        show_cols = ["scope", "mode", "arm", "criterion", "cluster_id", "n_designs_in_cluster",
                     "n_pass_af3dual", "n_pass_antibody", "n_pass_ppi", "n_pass_interface",
                     "best_design", "best_min_ipae_coi", "best_overall_pae",
                     f"n_tm{ctx['deep_lab']}_subclusters_passers",
                     f"tm{ctx['deep_lab']}_subclusters_passers"]
        show_heads = ["scope", "mode", "arm", "criterion", "best cluster", "cluster members",
                      "pass af3dual", "pass antibody", "pass ppi", "pass interface",
                      "best design", "best ipae", "best pAE",
                      f"TM{tm_disp(ctx['deep_lab'])} subclusters (passers)",
                      f"TM{tm_disp(ctx['deep_lab'])} subcluster ids (passers)"]
        A(md_table(best_rows, show_cols, show_heads, {
            "cluster_id": "int", "n_designs_in_cluster": "int", "n_pass_af3dual": "int",
            "n_pass_antibody": "int", "n_pass_ppi": "int", "n_pass_interface": "int",
            "best_min_ipae_coi": "3", "best_overall_pae": "3",
            f"n_tm{ctx['deep_lab']}_subclusters_passers": "int",
        }))
        A("")
        A(f"完整排序（每个 mode 与每个 arm 前 {ctx['top_max_per_mode']} 个通过簇）见 `mode_top_clusters.tsv`；"
          f"`scope=mode` 行是该 mode 合并全部 arm 后的簇；`scope=arm` 行是候选 arm 的簇；`is_best=1` 即对应组的最佳簇。"
          f"最深阈值 TM{tm_disp(ctx['deep_lab'])} 的子簇用于在单一家族内拆出多个局部优化起点（阶段 4 交接）。")
    else:
        A("（无可用 cluster，无法给出 top cluster；见 checks.cluster_primary_ok）")
    A("")

    A("### 4.5 AF3 双阈值 v1 的分辨力与失败模式")
    A("")
    n_af3_total = sum(r["n_pass_af3dual"] for r in mode_rows)
    if n_af3_total == 0:
        A(f"* 两 mode 的 AF3 dual v1 原始通过数合计为 **0**："
          f"`pAE < {crit['pae_lt']:g}` 且 `pLDDT > {crit['plddt_gt']:g}` 且 "
          f"`min_ipae_coi <= {crit['ipae_le']:g}` 在本轮数据上零通过，"
          "**v1 口径当前无分辨力**，不能单独用它区分 P12 / P123 或 arm。"
          "决策判据会自动回退到 interface/antibody/ppi（若存在通过者）。")
    else:
        A(f"* 两 mode 的 AF3 dual v1 原始通过数合计为 **{n_af3_total}**："
          + "；".join(f"{r['mode']} {r['n_pass_af3dual']}" for r in mode_rows) + "；按 arm："
          + "；".join(f"{arm_key(r['mode'], r['arm'])} {r['n_pass_af3dual']}" for r in arm_rows) + "。")
    A("")
    for m in modes:
        ex = mode_extra[m]
        pae_s = ex.get("pae")
        pld_s = ex.get("plddt")
        ipae_s = ex.get("ipae")
        if pae_s and pld_s and ipae_s:
            A(f"* **{m}**（合并）：`overall_pae` 中位 {pae_s['median']:.2f} A（min {pae_s['min']:.2f} / "
              f"max {pae_s['max']:.2f}），`overall_plddt` 中位 {pld_s['median']:.2f}（max {pld_s['max']:.2f}），"
              f"`min_ipae_coi` 中位 {ipae_s['median']:.2f} A（min {ipae_s['min']:.2f}）；"
              f"单项通过：pAE<{crit['pae_lt']:g} {ex['n_pae_ok']}、"
              f"pLDDT>{crit['plddt_gt']:g} {ex['n_plddt_ok']}、"
              f"ipae<={crit['ipae_le']:g} {ex['n_ipae_ok']}，三项同时 {ex['n_all3']}。")
        else:
            A(f"* **{m}**：AF3 指标大量缺失，无法给出分布（见 checks 的 missing）。")
    for (m, a) in arm_pairs:
        ex = arm_extra[arm_key(m, a)]
        pae_s = ex.get("pae")
        pld_s = ex.get("plddt")
        ipae_s = ex.get("ipae")
        if pae_s and pld_s and ipae_s:
            A(f"* **{arm_key(m, a)}**：pAE 中位 {pae_s['median']:.2f} A（min {pae_s['min']:.2f}），"
              f"pLDDT 中位 {pld_s['median']:.2f}（max {pld_s['max']:.2f}），"
              f"min_ipae_coi 中位 {ipae_s['median']:.2f} A；"
              f"三项同时通过 {ex['n_all3']}（pAE<{crit['pae_lt']:g} {ex['n_pae_ok']}、"
              f"pLDDT>{crit['plddt_gt']:g} {ex['n_plddt_ok']}、ipae<={crit['ipae_le']:g} {ex['n_ipae_ok']}）。")
    A("")

    A("### 4.6 每个 mode 的判定（arm 行不作判定）")
    A("")
    A("判定规则（两 mode 专用；完整规则常量见 JSON `verdict_rule`）：")
    A("")
    A("1. `n_attempts < 10` → `hold_underpowered`（统计功效不足，不得据此淘汰）。")
    A("2. 主阈值聚类失败 → `hold_clustering_failed`。")
    A("3. 决策判据 tag 依次取 `af3dual` → `interface` → `antibody` → `ppi` 中第一个在任一 mode 有通过者的；"
      "若全部为 0 → `hold_no_passers`（无通过者可比）。")
    A("4. 若没有任何 mode 形成 stable family（决策判据下 TM 主阈值簇内通过设计 ≥ 3）→ `hold_no_stable_family`。")
    A("5. 否则：决策判据下没有 stable family（而另一 mode 有）→ `eliminate`；"
      "`passing clusters / attempt < 最佳 mode 的 1/3` → `eliminate`；其余 → `keep`。")
    A("")
    verdict_rows = []
    for r in mode_rows:
        verdict_rows.append({
            "mode": r["mode"], "arms": mode_meta[r["mode"]]["n_arms"],
            "n_attempts": r["n_attempts"],
            "decision_tag": decision_tag or "—",
            "n_pass_decision": r[f"n_pass_{decision_tag}"] if decision_tag else 0,
            "stable_decision": r[f"n_stable_passer_clusters_{decision_tag}"] if decision_tag else 0,
            "clusters_per_attempt_decision": r[f"clusters_per_attempt_{decision_tag}"] if decision_tag else None,
            "clusters_per_gpu_hour_decision": r[f"clusters_per_gpu_hour_{decision_tag}"] if decision_tag else None,
            "verdict": r["verdict"], "verdict_reasons": r["verdict_reasons"],
        })
    A(md_table(verdict_rows,
               ["mode", "arms", "n_attempts", "decision_tag", "n_pass_decision", "stable_decision",
                "clusters_per_attempt_decision", "clusters_per_gpu_hour_decision",
                "verdict", "verdict_reasons"],
               ["mode", "arms", "attempts", "decision tag", "pass (decision)", "stable families",
                "clusters/attempt", "clusters/GPU-h", "verdict", "reasons"],
               {"arms": "int", "n_attempts": "int", "n_pass_decision": "int", "stable_decision": "int",
                "clusters_per_attempt_decision": "4", "clusters_per_gpu_hour_decision": "4"}))
    A("")
    A("> `verdict` 是两 mode 之间的相对判定（mode 行 = 全部 arm 合并），不是对绝对质量的背书；"
      "`hold_*` 表示数据不足以做淘汰/保留决策，应补数据或人工复核，而不是“通过”。"
      "arm 行与 batch 行的 `verdict` 固定为 `informational`；P123 两个候选 arm 的优劣见 4.2 / 4.3，"
      "由阶段 4 决策时参考，不改变 mode 级判定。")
    A("")

    # ---------------- 5. 逐批明细 ----------------
    A("## 5. 分 seed 任务明细（scope=batch，含 arm）")
    A("")
    batch_cols = ["mode", "arm", "batch", "seed", "n_attempts", "n_scored", "n_missing",
                  "n_pass_af3dual", "n_pass_antibody", "n_pass_ppi", "n_pass_interface",
                  "n_passer_clusters_af3dual", "n_passer_clusters_interface",
                  "max_passer_cluster_size_interface", "clusters_per_gpu_hour_interface",
                  "gpu_hours_eval"]
    A(md_table(batch_rows, batch_cols,
               ["mode", "arm", "batch", "seed", "attempts", "scored", "missing",
                "pass af3dual", "pass antibody", "pass ppi", "pass interface",
                "clusters af3dual", "clusters interface", "max interface cluster",
                "clusters/GPU-h interface", "GPU-h (eval)"],
               {"n_attempts": "int", "n_scored": "int", "n_missing": "int",
                "n_pass_af3dual": "int", "n_pass_antibody": "int", "n_pass_ppi": "int",
                "n_pass_interface": "int", "n_passer_clusters_af3dual": "int",
                "n_passer_clusters_interface": "int", "max_passer_cluster_size_interface": "int",
                "clusters_per_gpu_hour_interface": "4", "gpu_hours_eval": "3"}))
    A("")
    batch_note_parts: list[str] = []
    for (m, a) in arm_pairs:
        gb = df[df["mode"].eq(m) & df["arm"].eq(a)]
        batches = list(pd.unique(gb["batch"].astype(str)))
        if batches:
            sizes = sorted({int(v) for v in gb.groupby("batch").size().tolist()})
            size_txt = "/".join(str(x) for x in sizes)
            rng = batches[0] if len(batches) == 1 else f"{batches[0]}..{batches[-1]}"
            batch_note_parts.append(
                f"{arm_key(m, a)} 为 {len(batches)} 个 seed 任务（{rng}，各 {size_txt} reps）")
        else:
            batch_note_parts.append(f"{arm_key(m, a)} 无 batch 行")
    A("> batch 行 GPU-h 按 `arm 总 GPU-h × (batch 设计数 / arm 设计数)` 线性分摊；"
      + "；".join(batch_note_parts) + "。batch 行只作明细，`verdict=informational`。")
    A("")

    # ---------------- 6. 方法与限制 ----------------
    A("## 6. 方法、口径与限制")
    A("")
    A(f"* **聚类**：`rfproteina.inference_utils.foldseek.cluster_structures(pool, tm_threshold=TM, "
      f"alignment_type={int(fs.get('alignment_type', 1))}, threads={int(fs.get('threads', 32))}, "
      f"timeout={int(float(fs.get('timeout_seconds', 3600)))}s)`，对全池 {checks['n_pool_chains']} 条 "
      f"designed chain（`chain_of_interest={raw_plan.get('chain_of_interest', 'H_1')}`，单域 VHH，不含 CD3 靶链；"
      f"来自 {len(arm_pairs)} 个 arm）**一次全池聚类**；阈值：{', '.join(f'{t:g}' for t in tms)}"
      f"（primary {primary_tm:g}）。簇号全局唯一，跨 mode / 跨 arm 直接可比；"
      "按 mode 或按 arm 分别聚类会人为制造“每家 1 簇”的假多样性。")
    A("* **工具版本**："
      f"foldseek `{fs_ver or '?'}`（plan pin `{fs.get('version_pin', '?')}`，"
      f"{'一致' if fs_ver and fs.get('version_pin') and fs_ver == str(fs.get('version_pin')) else '不一致/未确认'}），"
      f"exec `{fs_exec}`；rfproteina `{versions.get('rfproteina') or '?'}`；"
      f"python `{versions.get('python')}`；pandas `{versions.get('pandas')}`；numpy `{versions.get('numpy')}`。")
    A("* **GPU-h 口径**：仅统计事后 AF3 评估：`_logs/run_status_<MODE>_<ARM>_job*.tsv`（header 含 "
      "`mode`/`arm`/`elapsed_seconds`）的 `elapsed_seconds` 之和，先按 arm 求和、再按 mode 求和（每分片独占 1 卡）；"
      f"本报告合计 {gpu_total:.3f} GPU-h（按 mode：" + "；".join(f"{m} {mode_meta[m]['gpu_hours_eval']}" for m in modes)
      + "；按 arm：" + "；".join(f"{ak} {arm_meta[(m, a)]['gpu_hours_eval']}"
                                for ak, (m, a) in zip(arm_order_keys, arm_pairs, strict=True)) + "）。"
      "兼容旧命名 `run_status_<MODE>_job*.tsv`（仅单 arm mode 可归属）与带 mode/arm 列的 `run_status_job*.tsv`；"
      "无法归属的多 arm 旧日志会被忽略并告警（不猜测、不跨 arm 分摊）。不含生成算力，也不含旧服务器成本。")
    A("* **设计分母**：各 arm manifest 行数之和（"
      + "；".join(f"{m} {mode_meta[m]['expected_designs']}（" 
                  + " + ".join(f"{arm_meta[(m, a)]['expected_designs']}×{a}" for mm, a in arm_pairs if mm == m)
                  + "）" for m in modes)
      + f"，合计 {expected_total}），`n_designs_equals_expected="
      f"{_fmt(checks['n_designs_equals_expected'], 'bool')}`。指标表行缺失的设计按 `missing` 计入分母，"
      "不当作 fail，也不进入 chain 池/聚类。`design_id` 含 arm，跨 arm 唯一（`design_ids_unique`）。")
    A("* **指标来源**：每个 arm 优先 "
      "`evaluation/<mode>/<framework>/<arm>/evaluation_metrics/per_example_metrics.csv`，"
      "缺失时回退 `reports/<mode>/<framework>/<arm>/per_design_wide.csv`；"
      "实际来源见 2.2 表 `metrics source` 与 JSON `arms.<mode>/<arm>.metrics_csv`。")
    A("* **chain 池**："
      f"`{eval_paths.relative(eval_paths.mode_chain_pool(raw_plan))}`"
      f"（`<design_id>_chain.cif`，优先软链到 `designed_chain_path`，失败回退复制；"
      "design_id 含 mode+arm，跨 arm 不重名）。簇号缓存位于 `mode_chains/cluster_maps/`。")
    A("* **与单 arm / 单 mode 聚类的区别**：`per_example_metrics.csv` / `per_design_wide.csv` 里可能已有"
      "各 arm 单独聚类写出的 `foldseek_cluster_id`；那是按 arm 各自聚类的结果，**不可跨 arm / 跨 mode 比较**。"
      "本报告 `mode_designs.tsv` 的 `cluster_id` / `cluster_id_tm*` 与所有摘要统计均来自跨 arm 统一池聚类。")
    A("* **arm 语义**：arm 是 mode 内的候选组（本 plan：" + _layout_desc() + "；同 mode 各 arm 对应不同 seed 任务集合），"
      "不是独立 framework，也不是独立 mode。mode 级通过/多样性/效率均先把同 mode 各 arm 合并再计算；"
      "arm 级数字仅作候选组对比与阶段 4 选点参考（`verdict=informational`）。")
    A("* **判据不可变**：`cd3vhh-af3dual-v1` 已冻结；若要收紧/放宽（如 pAE<4 严格版），须新建 v2，"
      "并保留 v1 的历史判定。")
    seed_by_mode = {m: int(df.loc[df["mode"].eq(m), "batch"].nunique()) for m in modes}
    A("* **样本独立性**：各 arm 的 seed 任务数为 " + "；".join(arm_desc_parts) + "；同一 seed 任务内的 rep "
      "是同一 seed 的重复采样，彼此非完全独立。各 mode 的 seed 任务数："
      + "；".join(f"{m} {seed_by_mode[m]} 个（{mode_meta[m]['n_arms']} 个 arm）" for m in modes)
      + "；`stable family`（≥3 设计）只说明簇内重复出现，不等价于统计独立重复。")
    A("* **账本**：p6000 在旧 `0_campaign_ledger` 体系之外；本报告未读取/写入账本，"
      "也不产出 `framework_registration_proposal`。若需入库，属于后续协调者决策，不在本阶段范围。")
    A("")
    A("产物清单：`mode_comparison.csv`、`mode_comparison.md`、`mode_comparison.json`、"
      "`mode_designs.tsv`、`mode_passers.tsv`、`mode_top_clusters.tsv`（均在 "
      f"`{eval_paths.relative(ctx['out_dir'])}`）。")
    A("")
    path.write_text("\n".join(L) + "\n", encoding="utf-8")
    print(f"OK  mode_comparison={path}")


# ---------------------------------------------------------------------------
# 预检（--check）
# ---------------------------------------------------------------------------
def run_check(arm_pairs: list[tuple[str, str]], modes: list[str], mode_meta: dict,
              arm_meta: dict, chain_stats: dict, expected_total: int) -> bool:
    """全部 arm 的输入预检（manifest / 指标表 / chain 可读性 / 设计数 / design_id 唯一性）。"""
    print("\n=== --check 预检（全部 arm） ===")
    ok = True
    total = 0
    for (m, a) in arm_pairs:
        am = arm_meta[(m, a)]
        exp = am["expected_designs"]
        man_n = am["n_manifest_rows"]
        att = am["attach"]
        cs = am.get("chain_stats") or {}
        ak = arm_key(m, a)
        print(f"[mode={m} arm={a or '-'}] framework={am['framework']}")
        print(f"    expected_designs={exp}  manifest_rows={man_n}  "
              f"{'OK' if man_n == exp else 'MISMATCH'}")
        print(f"    metrics={am['metrics_source']} rows={am['n_metrics_rows']}  "
              f"matched={att['n_matched']} unmatched={att['n_unmatched_metrics']} "
              f"dup={att['n_duplicate_metrics']}")
        print(f"    matched {att['n_matched']}/{man_n}; "
              f"designs without metrics={att['n_designs_without_metrics']}")
        print(f"    chains: expected={cs.get('n_chain_expected', '?')} "
              f"available={cs.get('n_chain_available', '?')} "
              f"unavailable={cs.get('n_chain_unavailable', '?')}")
        print(f"    gpu_hours={am['gpu_hours_eval']}  status_files={am['gpu']['files']}")
        if am.get("manifest_arm_mismatch_rows"):
            print(f"    WARN manifest arm 列不一致行数={am['manifest_arm_mismatch_rows']}")
        if man_n != exp:
            ok = False
        if att["n_unmatched_metrics"] > 0 or att["n_matched"] == 0:
            ok = False
        total += int(man_n)
    for m in modes:
        mm = mode_meta[m]
        if mm["arms_expected_sum"] != mm["expected_designs"]:
            print(f"[mode={m}] arms expected 之和 {mm['arms_expected_sum']} != mode expected "
                  f"{mm['expected_designs']}  MISMATCH")
            ok = False
        if mm["n_manifest_rows"] != mm["expected_designs"]:
            ok = False
            print(f"[mode={m}] manifest 合计 {mm['n_manifest_rows']} != expected {mm['expected_designs']}  MISMATCH")
    if total != expected_total:
        ok = False
    if chain_stats["n_chain_file_missing"] or chain_stats["n_no_chain_path"]:
        ok = False
    print(f"n_designs(manifest)={total} expected_total={expected_total} "
          f"{'OK' if total == expected_total else 'MISMATCH'}")
    if chain_stats["n_failures_total"]:
        print(f"chain failures={chain_stats['n_failures_total']} "
              f"(examples: {[f for f in chain_stats['failures'][:3]]})")
    print("CHECK " + ("PASS" if ok else "FAILED"))
    return ok


# ---------------------------------------------------------------------------
# 主流程
# ---------------------------------------------------------------------------
def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--plan", type=Path, default=DEFAULT_PLAN,
                    help=f"eval plan JSON（默认 {eval_paths.relative(DEFAULT_PLAN)}）；自动遍历 plan 里的全部 mode×arm")
    ap.add_argument("--tm", default=None,
                    help="逗号分隔 TM 阈值；默认取 plan.foldseek 的 primary+sensitivity+exploratory")
    ap.add_argument("--out-dir", type=Path, default=None,
                    help="输出目录；默认 eval_paths.mode_report_root(plan) = reports/modes")
    ap.add_argument("--reuse-chains", action="store_true",
                    help="复用已有 chain 池（缺的补建、清理不属于当前设计集的陈旧条目），"
                         "并在池指纹匹配时复用簇号缓存（全部 arm）")
    ap.add_argument("--reuse-clusters", action="store_true",
                    help="只复用 mode_chains/cluster_maps/ 下指纹匹配的簇号缓存，仍校验/补建 chain 池")
    ap.add_argument("--check", action="store_true",
                    help="只做全部 arm 的输入预检（manifest/指标表/chain 可读性/设计数/design_id 唯一性），"
                         "不聚类、不写报告")
    return ap.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    plan_path = args.plan
    if not plan_path.is_file():
        die(f"缺少 plan：{plan_path}")
    try:
        raw_plan = json.loads(plan_path.read_text(encoding="utf-8"))
    except json.JSONDecodeError as exc:
        die(f"plan JSON 解析失败：{plan_path}：{exc}")
    raw_plan["_path"] = str(plan_path.resolve())

    arm_pairs = plan_arms(raw_plan)
    if not arm_pairs:
        die(f"plan 未定义任何 mode/arm：{plan_path}")
    modes = plan_modes(raw_plan)
    mode_expected, arm_expected = expected_maps(raw_plan, arm_pairs)
    expected_total = int(sum(mode_expected.values()))
    arm_expected_total = int(sum(arm_expected.values()))
    if arm_expected_total != expected_total:
        warn(f"各 arm expected 之和 {arm_expected_total} != 各 mode expected 之和 {expected_total}"
             f"（继续生成报告，checks 会标 false）")
    fs = raw_plan.get("foldseek") or {}
    tms = resolve_tms(raw_plan, args.tm)
    primary_tm = float(fs.get("primary_tm_threshold", tms[0]))
    if primary_tm not in tms:
        warn(f"plan primary_tm_threshold={primary_tm} 不在 --tm 列表 {tms} 中；改用 {tms[0]} 为主阈值")
        primary_tm = tms[0]
    primary_lab = tm_label(primary_tm)
    tm_labels = [tm_label(t) for t in tms]
    crit, crit_info = load_criteria_config(raw_plan)

    # ---- GPU-hours：按 arm 求和，再按 mode 求和 ----
    log_root = eval_paths.log_root(raw_plan)
    gpu_all = collect_gpu_hours(log_root, arm_pairs, modes)
    gpu_total = float(gpu_all["total"])

    # ---- 逐 arm 读入 manifest + 指标 + 分类 ----
    dfs: list[pd.DataFrame] = []
    arm_meta: dict[tuple[str, str], dict] = {}
    mode_meta: dict[str, dict] = {
        m: {"mode": m, "framework": "", "expected_designs": int(mode_expected.get(m, 0)),
            "n_arms": 0, "arms": {}, "arms_expected_sum": 0, "n_manifest_rows": 0,
            "n_metrics_rows": 0,
            "attach": {"n_matched": 0, "n_unmatched_metrics": 0, "n_duplicate_metrics": 0,
                       "n_designs_without_metrics": 0},
            "metrics_source": "", "metrics_csv": [],
            "gpu": {"gpu_hours": 0.0, "gpu_seconds": 0.0, "files": [], "warnings": [],
                    "nonzero_exit_jobs": []},
            "gpu_hours_eval": float(gpu_all["by_mode"].get(m, 0.0)),
            "chain_stats": {"n_designs": 0, "n_chain_expected": 0, "n_chain_available": 0,
                            "n_chain_unavailable": 0}}
        for m in modes
    }
    for (m, a) in arm_pairs:
        plan_a = eval_paths.load_plan(plan_path, mode=m, arm=(a or None))
        fw = str(plan_a["framework"])
        ak = arm_key(m, a)
        expected_a = int(arm_expected.get((m, a), plan_a.get("expected_designs", 0)))
        manifest, manifest_path = read_manifest(plan_a, m, a)
        if len(manifest) != expected_a:
            warn(f"{ak} manifest 行数 {len(manifest)} != expected_designs {expected_a}"
                 f"（继续生成报告，checks 会标 false）")
        metrics_path, metrics_kind = resolve_metrics_csv(plan_a, m, a)
        metrics = load_metrics_csv(metrics_path, metrics_kind, label=ak)
        df_a, attach_stats = attach_metrics(manifest, metrics, m, metrics_path, a)
        df_a["mode"] = m
        df_a["framework"] = fw
        df_a["arm"] = a
        df_a["metrics_source"] = metrics_kind
        arm_gpu = gpu_all["by_arm"].get(ak, {})
        arm_meta[(m, a)] = {
            "mode": m,
            "arm": a,
            "framework": fw,
            "expected_designs": expected_a,
            "n_manifest_rows": int(len(manifest)),
            "manifest": str(manifest_path),
            "manifest_sha256": sha256_file(manifest_path),
            "metrics_csv": str(metrics_path),
            "metrics_source": metrics_kind,
            "metrics_sha256": sha256_file(metrics_path),
            "n_metrics_rows": int(attach_stats["n_metrics_rows"]),
            "attach": attach_stats,
            "manifest_arm_mismatch_rows": int(manifest.attrs.get("arm_mismatch_rows", 0) or 0),
            "pass_criteria": read_pass_criteria(plan_a, m, a),
            "gpu": {k: arm_gpu.get(k, [] if k in ("files", "warnings", "nonzero_exit_jobs") else 0)
                    for k in ("gpu_hours", "gpu_seconds", "files", "n_jobs",
                              "nonzero_exit_jobs", "warnings")},
            "gpu_hours_eval": float(arm_gpu.get("gpu_hours", 0.0)),
            "chain_stats": None,
        }
        dfs.append(df_a)

    df = pd.concat(dfs, ignore_index=True)
    mode_order = {m: i for i, m in enumerate(modes)}
    arm_order = {arm_key(m, a): i for i, (m, a) in enumerate(arm_pairs)}
    df["_mode_order"] = df["mode"].map(mode_order)
    df["_arm_order"] = [
        arm_order[arm_key(mm, aa)]
        for mm, aa in zip(df["mode"].astype(str), df["arm"].astype(str), strict=False)]
    df["_grep"] = pd.to_numeric(df["global_rep"], errors="coerce")
    df = df.sort_values(["_mode_order", "_arm_order", "_grep"], kind="stable").reset_index(drop=True)

    # design_id 必须跨 arm 唯一（否则 chain 池会冲突）
    dup_ids = sorted(set(df.loc[df["design_id"].duplicated(keep=False), "design_id"].astype(str)))
    if dup_ids:
        die(f"design_id 重复（{len(dup_ids)} 个，跨 arm 冲突？例：{dup_ids[:5]}）；"
            f"无法建立唯一 chain 池。检查各 arm manifest 的 design_id 是否含 arm。")

    # GPU-h 按 arm 内设计数线性分摊到行（arm 行合计 = arm 实测 GPU-h；mode 行合计 = mode 实测 GPU-h）
    df["gpu_hours_alloc"] = 0.0
    for (m, a) in arm_pairs:
        mask = df["mode"].eq(m) & df["arm"].eq(a)
        n_arm = int(mask.sum())
        gh = float(arm_meta[(m, a)]["gpu_hours_eval"])
        if n_arm > 0 and gh > 0:
            df.loc[mask, "gpu_hours_alloc"] = gh / n_arm

    # 汇总 mode_meta
    for m in modes:
        sub_pairs = [(mm, a) for (mm, a) in arm_pairs if mm == m]
        arms_dict = {a: arm_meta[(m, a)] for _, a in sub_pairs}
        mode_meta[m]["framework"] = next(
            (arm_meta[(m, a)]["framework"] for _, a in sub_pairs if arm_meta[(m, a)]["framework"]), "")
        mode_meta[m]["n_arms"] = len(sub_pairs)
        mode_meta[m]["arms"] = arms_dict
        mode_meta[m]["arms_expected_sum"] = int(sum(arm_meta[(m, a)]["expected_designs"] for _, a in sub_pairs))
        mode_meta[m]["n_manifest_rows"] = int(sum(arm_meta[(m, a)]["n_manifest_rows"] for _, a in sub_pairs))
        mode_meta[m]["n_metrics_rows"] = int(sum(arm_meta[(m, a)]["n_metrics_rows"] for _, a in sub_pairs))
        mode_meta[m]["attach"] = {
            "n_matched": int(sum(arm_meta[(m, a)]["attach"]["n_matched"] for _, a in sub_pairs)),
            "n_unmatched_metrics": int(sum(arm_meta[(m, a)]["attach"]["n_unmatched_metrics"] for _, a in sub_pairs)),
            "n_duplicate_metrics": int(sum(arm_meta[(m, a)]["attach"]["n_duplicate_metrics"] for _, a in sub_pairs)),
            "n_designs_without_metrics": int(sum(arm_meta[(m, a)]["attach"]["n_designs_without_metrics"]
                                                  for _, a in sub_pairs)),
            "match_key_counts": {},
        }
        mk: Counter = Counter()
        for _, a in sub_pairs:
            mk.update(arm_meta[(m, a)]["attach"].get("match_key_counts") or {})
        mode_meta[m]["attach"]["match_key_counts"] = dict(mk)
        mode_meta[m]["metrics_source"] = ",".join(sorted(
            {arm_meta[(m, a)]["metrics_source"] for _, a in sub_pairs}))
        mode_meta[m]["metrics_csv"] = [arm_meta[(m, a)]["metrics_csv"] for _, a in sub_pairs]
        gfiles: list[str] = []
        gwarn: list[str] = []
        gnon: list = []
        for _, a in sub_pairs:
            gm = arm_meta[(m, a)]["gpu"]
            for f in gm.get("files") or []:
                if f not in gfiles:
                    gfiles.append(f)
            for w in gm.get("warnings") or []:
                if w not in gwarn:
                    gwarn.append(w)
            gnon.extend(gm.get("nonzero_exit_jobs") or [])
        mode_meta[m]["gpu"] = {
            "gpu_hours": float(gpu_all["by_mode"].get(m, 0.0)),
            "gpu_seconds": float(gpu_all["gpu_seconds_by_mode"].get(m, 0.0)),
            "files": gfiles, "warnings": gwarn, "nonzero_exit_jobs": gnon,
            "arms": {a: arm_meta[(m, a)]["gpu"] for _, a in sub_pairs},
        }
        mode_meta[m]["gpu_hours_eval"] = float(gpu_all["by_mode"].get(m, 0.0))

    # 分类 + chain 源盘点
    df = classify(df, crit)
    wanted, chain_stats = collect_chain_sources(df)
    wanted_ids = {name[: -len("_chain.cif")] for name in wanted}
    for (m, a) in arm_pairs:
        gm = df[df["mode"].eq(m) & df["arm"].eq(a)]
        exp_ids = {_s(d) for d in gm.loc[gm["has_metrics"].eq(1), "design_id"]}
        arm_meta[(m, a)]["chain_stats"] = {
            "n_designs": int(len(gm)),
            "n_chain_expected": int(len(exp_ids)),
            "n_chain_available": int(len(exp_ids & wanted_ids)),
            "n_chain_unavailable": int(len(exp_ids - wanted_ids)),
        }
    for m in modes:
        subs = [arm_meta[(m, a)]["chain_stats"] for (mm, a) in arm_pairs if mm == m]
        mode_meta[m]["chain_stats"] = {
            k: int(sum(s[k] for s in subs))
            for k in ("n_designs", "n_chain_expected", "n_chain_available", "n_chain_unavailable")
        }

    if args.check:
        ok = run_check(arm_pairs, modes, mode_meta, arm_meta, chain_stats, expected_total)
        return 0 if ok else 1

    out_dir = Path(args.out_dir) if args.out_dir else eval_paths.mode_report_root(raw_plan)
    if not out_dir.is_absolute():
        out_dir = (Path.cwd() / out_dir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    pool = eval_paths.mode_chain_pool(raw_plan)

    if not wanted:
        die("chain 池为空：没有任何可读的 designed_chain_path，无法聚类。"
            "检查各 arm 的评估输出是否完整（per_example_metrics.csv / per_design_wide.csv）。")

    # ---- 统一 chain 池 + 全池一次聚类 ----
    pool_stats = build_chain_pool(wanted, pool, args.reuse_chains)
    entries = pool_entries(pool)
    pool_ids = {did for did, _, _ in entries}
    if not pool_ids:
        die(f"chain 池仍为空：{pool}")
    fp = pool_fingerprint(entries)
    cache_dir = pool.parent / "cluster_maps"
    reuse_clusters = bool(args.reuse_chains or args.reuse_clusters)
    cmaps, cluster_stats, fs_exec, fs_ver = run_clustering(
        pool, tms, fs, reuse_clusters, fp, cache_dir, pool_ids)
    primary_ok = cluster_stats.get(primary_lab, {}).get("status") == "ok"

    # ---- 挂簇号 ----
    df["cluster_id"] = pd.Series([pd.NA] * len(df), dtype="Int64")
    for lab in tm_labels:
        col = f"cluster_id_tm{lab}"
        if lab in cmaps:
            df[col] = pd.to_numeric(df["design_id"].map(cmaps[lab]), errors="coerce").astype("Int64")
        else:
            df[col] = pd.Series([pd.NA] * len(df), dtype="Int64")
    if primary_lab in cmaps:
        df["cluster_id"] = df[f"cluster_id_tm{primary_lab}"]
    sizes = df["cluster_id"].dropna().value_counts()
    if len(sizes):
        df["cluster_size"] = pd.to_numeric(df["cluster_id"].map(sizes), errors="coerce").astype("Int64")
    else:
        df["cluster_size"] = pd.Series([pd.NA] * len(df), dtype="Int64")
    df = add_passer_tags(df)

    # ---- 汇总行：mode / framework / arm / batch ----
    mode_rows: list[dict] = []
    for m in modes:
        g = df[df["mode"].eq(m)]
        fw_vals = sorted({v for v in g["framework"].astype(str) if v})
        fw = ",".join(fw_vals) if fw_vals else str(mode_meta[m]["framework"])
        rec = {"scope": "mode", "mode": m, "framework": fw, "arm": "ALL", "batch": "", "seed": ""}
        mode_rows.append(summarize_one(g, rec))
    fw_rows: list[dict] = []
    for m in modes:
        g = df[df["mode"].eq(m)]
        fw_vals = sorted({v for v in g["framework"].astype(str) if v}) or [str(mode_meta[m]["framework"])]
        for fw in fw_vals:
            gf = g[g["framework"].astype(str).eq(fw)]
            rec = {"scope": "framework", "mode": m, "framework": fw, "arm": "ALL",
                   "batch": "", "seed": ""}
            fw_rows.append(summarize_one(gf, rec))
    arm_rows: list[dict] = []
    for (m, a) in arm_pairs:
        g = df[df["mode"].eq(m) & df["arm"].eq(a)]
        fw_vals = sorted({v for v in g["framework"].astype(str) if v})
        fw = ",".join(fw_vals) if fw_vals else str(arm_meta[(m, a)]["framework"])
        rec = {"scope": "arm", "mode": m, "framework": fw, "arm": a, "batch": "", "seed": ""}
        arm_rows.append(summarize_one(g, rec))
    batch_rows: list[dict] = []
    for (m, a) in arm_pairs:
        g = df[df["mode"].eq(m) & df["arm"].eq(a)]
        fw_default = str(arm_meta[(m, a)]["framework"])
        for batch in pd.unique(g["batch"].astype(str)):
            gb = g[g["batch"].astype(str).eq(str(batch))]
            seed_val = _s(gb["seed"].iloc[0]) if len(gb) else ""
            rec = {"scope": "batch", "mode": m, "framework": fw_default, "arm": a,
                   "batch": str(batch), "seed": seed_val}
            batch_rows.append(summarize_one(gb, rec))
    rows = mode_rows + fw_rows + arm_rows + batch_rows
    rows, decision_tag = assign_verdicts(rows, primary_ok)

    # ---- 附加统计（md 直接回答）----
    mode_extra = {m: compute_extra(df[df["mode"].eq(m)], float(mode_meta[m]["gpu_hours_eval"]), crit)
                  for m in modes}
    arm_extra = {
        arm_key(m, a): compute_extra(df[df["mode"].eq(m) & df["arm"].eq(a)],
                                     float(arm_meta[(m, a)]["gpu_hours_eval"]), crit)
        for (m, a) in arm_pairs}

    # ---- top clusters：每个 mode + 每个 arm ----
    top_rows: list[dict] = []
    best_by_mode: dict[str, dict] = {}
    best_by_arm: dict[str, dict] = {}
    for m in modes:
        rws = build_top_clusters(df[df["mode"].eq(m)], m, "ALL", "mode",
                                 decision_tag, cmaps, primary_lab)
        top_rows.extend(rws)
        if rws:
            best_by_mode[m] = rws[0]
    for (m, a) in arm_pairs:
        rws = build_top_clusters(df[df["mode"].eq(m) & df["arm"].eq(a)], m, a, "arm",
                                 decision_tag, cmaps, primary_lab)
        top_rows.extend(rws)
        if rws:
            best_by_arm[arm_key(m, a)] = rws[0]
    top_max_per_mode = 20

    # ---- checks ----
    arm_order_keys = [arm_key(m, a) for m, a in arm_pairs]
    mode_counts = {m: int(df["mode"].eq(m).sum()) for m in modes}
    arm_counts = {ak: int((df["mode"].eq(m) & df["arm"].eq(a)).sum())
                  for ak, (m, a) in zip(arm_order_keys, arm_pairs, strict=True)}
    missing_by_mode = {m: int((df["mode"].eq(m) & ~df["af3dual_status"].eq("computed")).sum())
                       for m in modes}
    missing_by_arm = {ak: int((df["mode"].eq(m) & df["arm"].eq(a)
                               & ~df["af3dual_status"].eq("computed")).sum())
                      for ak, (m, a) in zip(arm_order_keys, arm_pairs, strict=True)}

    per_arm_checks: dict[str, dict] = {}
    for ak, (m, a) in zip(arm_order_keys, arm_pairs, strict=True):
        am = arm_meta[(m, a)]
        g = df[df["mode"].eq(m) & df["arm"].eq(a)]
        per_arm_checks[ak] = {
            "mode": m, "arm": a, "framework": am["framework"],
            "expected_designs": am["expected_designs"],
            "manifest_rows": am["n_manifest_rows"],
            "manifest_matches_expected": bool(am["n_manifest_rows"] == am["expected_designs"]),
            "n_attempts": arm_counts[ak],
            "n_scored": int(g["af3dual_status"].eq("computed").sum()),
            "n_missing": missing_by_arm[ak],
            "n_scored_antibody": int(g["antibody_status"].eq("computed").sum()),
            "n_scored_ppi": int(g["ppi_status"].eq("computed").sum()),
            "n_scored_interface": int(g["interface_status"].eq("computed").sum()),
            "metrics_source": am["metrics_source"],
            "metrics_csv": am["metrics_csv"],
            "n_metrics_rows": am["n_metrics_rows"],
            "n_matched_metrics": am["attach"]["n_matched"],
            "n_unmatched_metrics": am["attach"]["n_unmatched_metrics"],
            "n_duplicate_metrics": am["attach"]["n_duplicate_metrics"],
            "manifest_arm_mismatch_rows": am["manifest_arm_mismatch_rows"],
            "chain_expected": am["chain_stats"]["n_chain_expected"],
            "chain_available": am["chain_stats"]["n_chain_available"],
            "gpu_hours_eval": am["gpu_hours_eval"],
            "gpu_hours_status_files": am["gpu"]["files"],
            "gpu_hours_warnings": am["gpu"]["warnings"],
            "manifest_sha256": am["manifest_sha256"],
            "metrics_sha256": am["metrics_sha256"],
        }

    per_mode_checks: dict[str, dict] = {}
    for m in modes:
        mm = mode_meta[m]
        g = df[df["mode"].eq(m)]
        arm_names_m = [a for (mm2, a) in arm_pairs if mm2 == m]
        per_mode_checks[m] = {
            "expected_designs": mm["expected_designs"],
            "n_arms": mm["n_arms"],
            "arms": arm_names_m,
            "arms_expected_sum": mm["arms_expected_sum"],
            "arms_expected_sum_matches_mode_expected": bool(
                mm["arms_expected_sum"] == mm["expected_designs"]),
            "manifest_rows": mm["n_manifest_rows"],
            "manifest_matches_expected": bool(mm["n_manifest_rows"] == mm["expected_designs"]),
            "n_attempts": mode_counts[m],
            "n_scored": int(g["af3dual_status"].eq("computed").sum()),
            "n_missing": missing_by_mode[m],
            "n_scored_antibody": int(g["antibody_status"].eq("computed").sum()),
            "n_scored_ppi": int(g["ppi_status"].eq("computed").sum()),
            "n_scored_interface": int(g["interface_status"].eq("computed").sum()),
            "metrics_source": mm["metrics_source"],
            "metrics_csv_by_arm": {a: arm_meta[(m, a)]["metrics_csv"] for a in arm_names_m},
            "n_metrics_rows": mm["n_metrics_rows"],
            "n_matched_metrics": mm["attach"]["n_matched"],
            "n_unmatched_metrics": mm["attach"]["n_unmatched_metrics"],
            "n_duplicate_metrics": mm["attach"]["n_duplicate_metrics"],
            "chain_expected": mm["chain_stats"]["n_chain_expected"],
            "chain_available": mm["chain_stats"]["n_chain_available"],
            "gpu_hours_eval": mm["gpu_hours_eval"],
            "gpu_hours_status_files": mm["gpu"]["files"],
            "gpu_hours_warnings": mm["gpu"]["warnings"],
            "arm_manifest_sha256": {a: arm_meta[(m, a)]["manifest_sha256"] for a in arm_names_m},
            "arm_metrics_sha256": {a: arm_meta[(m, a)]["metrics_sha256"] for a in arm_names_m},
        }

    if primary_ok:
        clustered_ids = set(cmaps[primary_lab].keys())
        n_unclustered = int((df["design_id"].isin(pool_ids) & df["cluster_id"].isna()).sum())
        cluster_coverage_complete = (n_unclustered == 0 and len(clustered_ids) == len(pool_ids))
    else:
        n_unclustered = len(pool_ids)
        cluster_coverage_complete = False

    checks = {
        "n_designs": int(len(df)),
        "expected_total": int(expected_total),
        "arm_expected_total": int(arm_expected_total),
        "n_designs_equals_expected": bool(len(df) == expected_total),
        "arms_expected_sum_equals_mode_expected_total": bool(arm_expected_total == expected_total),
        "arms_count": int(len(arm_pairs)),
        "arm_order": arm_order_keys,
        "design_ids_unique": True,  # 重复已在上游 die
        "per_mode": per_mode_checks,
        "per_arm": per_arm_checks,
        "missing_total": int(sum(missing_by_mode.values())),
        "metrics_all_rows_matched": bool(all(pm["n_unmatched_metrics"] == 0
                                             for pm in per_arm_checks.values())),
        "chain_pool": {
            "pool": str(pool),
            "n_wanted": int(len(wanted)),
            "n_pool_entries": int(len(pool_ids)),
            "pool_fingerprint": fp,
            "build": pool_stats,
            "chain_source_stats": {
                "n_no_metrics": chain_stats["n_no_metrics"],
                "n_chain_expected": chain_stats["n_chain_expected"],
                "n_chain_available": chain_stats["n_chain_available"],
                "n_no_chain_path": chain_stats["n_no_chain_path"],
                "n_chain_file_missing": chain_stats["n_chain_file_missing"],
                "n_failures_total": chain_stats["n_failures_total"],
                "failures": chain_stats["failures"],
            },
        },
        "cluster_primary_label": primary_lab,
        "cluster_primary_ok": bool(primary_ok),
        "cluster_thresholds": {lab: {"status": st["status"], "tm": st["tm"],
                                     "n_chains": st["n_chains"], "n_clusters": st["n_clusters"],
                                     "reused": st.get("reused", False), "error": st.get("error"),
                                     "wall_seconds": st.get("wall_seconds")}
                               for lab, st in sorted(cluster_stats.items(), key=lambda kv: int(kv[0]))},
        "n_pool_chains": int(len(pool_ids)),
        "cluster_coverage_complete": bool(cluster_coverage_complete),
        "n_unclustered_pool_designs": int(n_unclustered),
        "gpu_hours_complete": bool(all(mode_meta[m]["gpu_hours_eval"] > 0 for m in modes)),
        "gpu_hours_complete_by_arm": {ak: bool(arm_meta[(m, a)]["gpu_hours_eval"] > 0)
                                      for ak, (m, a) in zip(arm_order_keys, arm_pairs, strict=True)},
        "used_status_files": gpu_all["used_files"],
        "unused_status_files": gpu_all["unused_files"],
        "status_files": gpu_all["status_files"],
        "manifest_arm_mismatch_by_arm": {ak: arm_meta[(m, a)]["manifest_arm_mismatch_rows"]
                                         for ak, (m, a) in zip(arm_order_keys, arm_pairs, strict=True)},
        "criteria_config_present": bool(crit_info["present"]),
        "criteria_thresholds": crit,
        "criteria_warnings": crit_info["warnings"],
        "ledger_touched": False,
        "no_old_ledger_dependency": True,
    }

    # ---- 产物 ----
    comparison_path = out_dir / "mode_comparison.csv"
    table = write_comparison(rows, comparison_path)
    write_designs(df, out_dir / "mode_designs.tsv", tm_labels)
    write_passers(df, out_dir / "mode_passers.tsv", tm_labels)
    top_df = pd.DataFrame(top_rows)
    deep_lab_ctx = max(cmaps.keys(), key=lambda k: int(k)) if cmaps else primary_lab
    _write_tsv(top_df, top_cluster_columns(deep_lab_ctx),
               out_dir / "mode_top_clusters.tsv", "mode_top_clusters")

    # 版本信息
    versions: dict = {
        "python": platform.python_version(),
        "pandas": pd.__version__,
        "numpy": np.__version__,
        "rfproteina": None,
        "foldseek": fs_ver,
        "foldseek_exec": fs_exec,
        "foldseek_version_pin": fs.get("version_pin"),
        "foldseek_version_matches_pin": bool(fs_ver and fs.get("version_pin")
                                             and fs_ver == str(fs.get("version_pin"))),
    }
    try:
        import importlib.metadata as _md
        for _dist in ("rfd4-proteina", "rfproteina", "rfd4_proteina"):
            try:
                versions["rfproteina"] = _md.version(_dist)
                break
            except Exception:  # noqa: PERF203
                continue
    except Exception:  # noqa: BLE001
        pass

    verdict_rule = {
        "scope": "mode (and framework mirror); arm rows and batch rows informational "
                 "(decision rule applies at mode scope only; P123 arms are merged into P123)",
        "decision_tag_order": ["af3dual", "interface", "antibody", "ppi"],
        "rules": [
            "n_attempts < 10 -> hold_underpowered",
            "primary TM clustering failed -> hold_clustering_failed",
            "no passers under af3dual/antibody/ppi in any mode -> hold_no_passers",
            "no mode forms a stable family (passing cluster >=3 designs under decision tag) -> hold_no_stable_family",
            "mode has no stable family under decision tag while another mode has one -> eliminate",
            "passing clusters / attempt < best mode / 3 -> eliminate",
            "otherwise -> keep",
            "arm and batch rows -> informational",
        ],
    }

    # arm 元数据（JSON）：去掉冗余 passes，保留 provenance
    arms_json: dict[str, dict] = {}
    for (m, a) in arm_pairs:
        am = arm_meta[(m, a)]
        arms_json[arm_key(m, a)] = {
            "mode": m, "arm": a, "framework": am["framework"],
            "expected_designs": am["expected_designs"],
            "n_manifest_rows": am["n_manifest_rows"],
            "manifest": am["manifest"], "manifest_sha256": am["manifest_sha256"],
            "metrics_csv": am["metrics_csv"], "metrics_source": am["metrics_source"],
            "metrics_sha256": am["metrics_sha256"],
            "n_metrics_rows": am["n_metrics_rows"], "attach": am["attach"],
            "manifest_arm_mismatch_rows": am["manifest_arm_mismatch_rows"],
            "pass_criteria": am["pass_criteria"],
            "gpu": am["gpu"], "gpu_hours_eval": am["gpu_hours_eval"],
            "chain_stats": am["chain_stats"],
        }
    modes_json: dict[str, dict] = {}
    for m in modes:
        mm = mode_meta[m]
        modes_json[m] = {
            "mode": m, "framework": mm["framework"],
            "expected_designs": mm["expected_designs"],
            "n_arms": mm["n_arms"], "arms": [a for (mm2, a) in arm_pairs if mm2 == m],
            "arms_expected_sum": mm["arms_expected_sum"],
            "n_manifest_rows": mm["n_manifest_rows"],
            "n_metrics_rows": mm["n_metrics_rows"],
            "attach": mm["attach"],
            "metrics_source": mm["metrics_source"],
            "metrics_csv": mm["metrics_csv"],
            "gpu": mm["gpu"], "gpu_hours_eval": mm["gpu_hours_eval"],
            "chain_stats": mm["chain_stats"],
        }

    summary = {
        "generated_at": pd.Timestamp.now().isoformat(timespec="seconds"),
        "script": "scripts/mode_compare.py",
        "plan": {"path": str(plan_path.resolve()), "version": raw_plan.get("version"),
                 "stage": raw_plan.get("stage"), "sha256": sha256_file(plan_path)},
        "ledger": {
            "note": "p6000 在旧 0_campaign_ledger 之外；本报告不读取/写入账本 SQLite 或 config，"
                    "不生成 framework_registration_proposal。",
            "ledger_touched": False,
            "framework_registration_proposal": None,
        },
        "criteria": {
            "criteria_set_id": crit_info.get("id") or "cd3vhh-af3dual-v1",
            "path": crit_info.get("path"),
            "sha256": crit_info.get("sha256"),
            "source": crit_info.get("source"),
            "immutable": crit_info.get("immutable"),
            "thresholds": crit,
            "tier_definitions": {
                "high_quality": f"oracle_ppi.overall_pae < {crit['hq_pae_lt']:g} AND "
                                f"oracle_ppi.overall_plddt > {crit['hq_plddt_gt']:g} "
                                f"(reference band on pAE/pLDDT; may overlap passers; "
                                f"af3dual_pass still requires min_ipae_coi)",
                "baseline_pass": f"oracle_ppi.overall_pae < {crit['pae_lt']:g} AND "
                                 f"oracle_ppi.overall_plddt > {crit['plddt_gt']:g} AND "
                                 f"oracle_ppi.min_ipae_coi <= {crit['ipae_le']:g}",
                "gray_zone_reserve": f"all 3 required metrics present AND NOT baseline_pass AND "
                                     f"{crit['gray_lo']:g} <= oracle_ppi.overall_pae < {crit['gray_hi']:g} "
                                     f"(reserve pool, disjoint from passers)",
                "tier_precedence": "missing > high_quality_passer > baseline_passer > "
                                   "gray_zone_reserve > fail",
                "missing": "任一必需指标缺失（三态，不当 0/失败）",
            },
            "plddt_scale": "0-100 (oracle_ppi.overall_plddt); literature >0.9 == >90.0",
        },
        "companion_criteria": {
            "antibody": {
                "pass_col": "antibody.pass", "gate_col": "antibody.all_metrics_present",
                "definition": "antibody.pass == 1 with antibody.all_metrics_present == 1",
                "thresholds_from_resolved_yaml": {
                    arm_key(m, a): (arm_meta[(m, a)].get("pass_criteria") or {}).get("antibody")
                    for (m, a) in arm_pairs},
            },
            "ppi": {
                "pass_col": "ppi.pass", "gate_col": "ppi.all_metrics_present",
                "definition": "ppi.pass == 1 with ppi.all_metrics_present == 1",
                "thresholds_from_resolved_yaml": {
                    arm_key(m, a): (arm_meta[(m, a)].get("pass_criteria") or {}).get("ppi")
                    for (m, a) in arm_pairs},
            },
            "interface": {
                "definition": "antibody.pass == 1 AND ppi.pass == 1 (both computed)",
                "three_state": "missing if either antibody or ppi is missing",
            },
        },
        "foldseek": {
            "exec": fs.get("exec"), "exec_used": fs_exec, "version": fs_ver,
            "version_pin": fs.get("version_pin"),
            "alignment_type": int(fs.get("alignment_type", 1)),
            "cov_mode": int(fs.get("cov_mode", 0)),
            "threads": int(fs.get("threads", 32)),
            "timeout_seconds": float(fs.get("timeout_seconds", 3600)),
            "tm_thresholds": tms,
            "primary_tm_threshold": primary_tm,
            "primary_label": primary_lab,
            "pool": str(pool),
            "cluster_maps_dir": str(cache_dir),
            "one_global_clustering_across_all_modes": True,
            "one_global_clustering_across_all_arms_modes": True,
        },
        "modes_order": modes,
        "arm_order": arm_order_keys,
        "arms": arms_json,
        "modes": modes_json,
        "n_designs": int(len(df)),
        "expected_total": int(expected_total),
        "arm_expected_total": int(arm_expected_total),
        "mode_expected": {m: int(mode_expected.get(m, 0)) for m in modes},
        "mode_counts": mode_counts,
        "arm_counts": arm_counts,
        "missing_by_mode": missing_by_mode,
        "missing_by_arm": missing_by_arm,
        "gpu_hours": {
            "method": gpu_all["method"],
            "by_mode": gpu_all["by_mode"],
            "by_arm": gpu_all["by_arm"],
            "total": gpu_total,
            "gpu_seconds_by_mode": gpu_all["gpu_seconds_by_mode"],
            "gpu_seconds_by_arm": gpu_all["gpu_seconds_by_arm"],
            "per_design_alloc": "gpu_hours_alloc = arm_gpu_hours / n_attempts_in_arm; "
                                "row gpu_hours_eval = sum(gpu_hours_alloc) in that row",
            "status_files": {ak: arm_meta[(m, a)]["gpu"]["files"]
                             for ak, (m, a) in zip(arm_order_keys, arm_pairs, strict=True)},
            "used_files": gpu_all["used_files"],
            "unused_files": gpu_all["unused_files"],
            "warnings": gpu_all["warnings"],
        },
        "chain_pool": checks["chain_pool"],
        "cluster_stats": cluster_stats,
        "decision_tag": decision_tag,
        "verdict_rule": verdict_rule,
        "rows": rows,
        "best_cluster_per_mode": best_by_mode,
        "best_cluster_per_arm": best_by_arm,
        "top_clusters": top_rows,
        "checks": checks,
        "caveats": [
            "p6000 在旧 0_campaign_ledger 体系之外：本报告不读/写账本，不生成 framework_registration_proposal。",
            "布局为 mode → arm（候选组）：P12 1 arm（seed_44_rep0，1000 设计）；P123 2 arms"
            "（seed_43_rep0 + seed_45_rep4，各 1000，共 2000）。arm 独立评估、独立 manifest/指标表；"
            "mode 级数字先合并同 mode 各 arm，再与另一 mode 比较。",
            "GPU-h 仅统计事后 AF3 评估（_logs/run_status_<MODE>_<ARM>_job*.tsv 的 elapsed_seconds 之和，"
            "先按 arm 再按 mode 求和）；不含 4_expend_generate_p6000 生成算力；clusters/GPU-h 为评估口径。",
            "每个 mode 只有一个 framework（P12→ADI-98218_seed_10086，P123→h-NbBCII10），"
            "因此 (mode, framework) 行与 mode 行数值相同。",
            "P123 的两个 arm 是同一 framework 下的两个候选组（不同 seed 任务集合），不是独立 framework/mode；"
            "arm 行 verdict=informational，仅作候选组对比与阶段 4 选点参考。",
            "P12 为 5 个 seed 任务×200 reps（1000 设计），P123 为 2 arms×5 个 seed 任务×200 reps（2000 设计）；"
            "同一 seed 任务内 reps 非完全独立，跨 mode / 跨 arm 分母不同。",
            "聚类在全池 designed chain（H_1，不含 CD3 靶链，跨全部 arm）上一次性执行；簇号全局可比，"
            "按 mode 或按 arm 分别聚类会制造假多样性。",
            "指标表自带的 per-arm foldseek_cluster_id（如有）未被使用；本报告 cluster_id / cluster_id_tm* "
            "全部来自跨 arm 统一池聚类（mode_designs.tsv 中给出）。",
            "stable family 定义为 TM 主阈值簇内通过设计 >= 3；按各判据分别统计。",
            "missing 为独立三态：缺失指标既不算 pass 也不算 fail；raw pass rate 分母为 n_attempts，"
            "decided pass rate 分母为该判据已计算设计数。",
            "pLDDT 为 0-100 尺度；阈值来自冻结的 config/criteria_af3dual_v1.json。",
            "各 arm manifest 为设计分母（arm manifest 行数 = arm expected；各 mode expected = 各 arm 之和，"
            "合计 3000）；缺失指标/缺失 chain 的设计不进入 chain 池与聚类；design_id 含 arm，跨 arm 唯一。",
            "GPU-h 缺失（日志不存在或无法归属）时对应 arm 回退 0 并告警，clusters/GPU-h 记为空；"
            "多 arm mode 的旧 mode 级 status 文件无法归属到 arm 时被忽略并告警。",
            "arm 行 GPU-h = 该 arm 实测总 GPU-h；batch 行按 arm 内设计数线性分摊；"
            "mode 行 = 各 arm 之和。",
        ],
        "versions": versions,
    }

    json_path = out_dir / "mode_comparison.json"
    json_path.write_text(json.dumps(to_jsonable(summary), ensure_ascii=False, indent=2) + "\n",
                         encoding="utf-8")
    print(f"OK  mode_comparison={json_path}")

    # ---- markdown ----
    ctx = {
        "df": df, "modes": modes, "arm_pairs": arm_pairs,
        "arm_meta": arm_meta, "mode_meta": mode_meta,
        "mode_rows": mode_rows, "fw_rows": fw_rows, "arm_rows": arm_rows, "batch_rows": batch_rows,
        "top_rows": top_rows, "best_by_mode": best_by_mode, "best_by_arm": best_by_arm,
        "mode_extra": mode_extra, "arm_extra": arm_extra,
        "crit": crit, "crit_info": crit_info, "fs": fs, "fs_exec": fs_exec, "fs_ver": fs_ver,
        "cluster_stats": cluster_stats, "checks": checks, "decision_tag": decision_tag,
        "tms": tms, "primary_tm": primary_tm, "primary_lab": primary_lab,
        "raw_plan": raw_plan, "versions": versions, "chain_stats": chain_stats,
        "expected_total": expected_total, "mode_expected": mode_expected,
        "gpu_total": gpu_total, "gpu_all": gpu_all, "out_dir": out_dir,
        "deep_lab": deep_lab_ctx, "top_max_per_mode": top_max_per_mode,
    }
    write_markdown(ctx, out_dir / "mode_comparison.md")

    # ---- stdout 摘要 ----
    print(f"\n=== 摘要：n_designs={len(df)}（expected {expected_total}，{len(arm_pairs)} arms），"
          f"decision_tag={decision_tag}，"
          f"verdict={[r['verdict'] for r in mode_rows]} ===")
    show = table[table["scope"] == "mode"][[
        "mode", "arm", "n_attempts", "n_scored", "n_missing", "n_pass_af3dual",
        "n_pass_antibody", "n_pass_ppi", "n_pass_interface",
        "n_passer_clusters_af3dual", "n_passer_clusters_interface",
        "gpu_hours_eval", "verdict"]]
    print(show.to_string(index=False))
    show_arm = table[table["scope"] == "arm"][[
        "mode", "arm", "n_attempts", "n_scored", "n_missing", "n_pass_af3dual",
        "n_pass_antibody", "n_pass_ppi", "n_pass_interface",
        "n_passer_clusters_af3dual", "gpu_hours_eval", "verdict"]]
    print(show_arm.to_string(index=False))
    print("checks: " + json.dumps(to_jsonable({
        k: checks[k] for k in ("n_designs_equals_expected", "design_ids_unique", "arms_count",
                               "missing_total", "metrics_all_rows_matched", "cluster_primary_ok",
                               "cluster_coverage_complete", "gpu_hours_complete",
                               "gpu_hours_complete_by_arm", "n_pool_chains", "ledger_touched")
    }), ensure_ascii=False))
    if not primary_ok:
        print(f"ERROR: 主阈值 TM{tm_disp(primary_lab)} 聚类失败；报告已写出但不含完整簇信息。",
              file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
