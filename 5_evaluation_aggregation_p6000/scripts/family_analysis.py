#!/usr/bin/env python3
"""家族级结果解读（p6000，多 mode / 多 arm）：把设计级主表折叠为 foldseek 家族，产出阶段 4 父本池与决策记录。

两类对象的判据（冻结口径，改动须新建版本；与旧 5_evaluation_aggregation 统计定义一致）：

* **第二类「稳定家族」（High Confidence，核心信号）** 同时满足：
  1. TM=0.5 主阈值下簇成员 >= 3；
  2. 簇内 ``antibody.pass == 1`` 的成员 >= 3（passer 判据 ``cd3vhh-antibody-v1``：
     ``min_ipae_coi<=2.0`` 且 ``refolded_target_aligned_binder_rmsd<=2.0``）；
  3. 这些 passer 在 TM=0.7 或 0.8 下仍聚成 >=3 成员的子簇（相似性有裕度）。
  这类家族是阶段 4 局部优化（partial diffusion）的首选父本来源。

* **第一类「孤立神迹」（Low Confidence）** 同时满足：
  1. TM=0.5 下所在簇成员恰好 1；
  2. 至少一个指标达到 top 1% 或 mean±2σ（``min_ipae_coi`` 越低越好，
     ``overall_plddt`` / ``ptm_coi`` 越高越好）。
  只记录、只建议人工结构审查；**不作为** mode/framework/arm 级决策依据，**不作为**阶段 4 首选父本。

框架/mode 层 go/no-go 只依据稳定家族的数量与质量；孤立神迹不计入。p6000 的跨 mode
对比由 ``mode_compare.py`` 写入 ``reports/modes/mode_comparison.csv``，本脚本只做**可选、
只读**的展示（文件缺失或列变化时跳过，不崩溃），家族级结论仍由 ``top_families.tsv`` 驱动。

p6000 适配点（相对旧脚本）：

* ``ROOT`` 由 ``__file__`` 派生；默认 plan 为 ``config/eval_plan_p6000.json``。
* 支持 ``--plan`` / ``--mode``（P12 / P123） / ``--arm``（如 seed_44_rep0、seed_43_rep0、
  seed_45_rep4）；通过 ``eval_paths.load_plan(plan, mode=mode, arm=arm)`` 解析活动 plan
  （plan v2 为 mode→arm 层级，每个 arm 是独立评估单元，产物在
  ``<mode>/<framework>/<arm>/`` 子目录，**不合并不同候选**）。
  省略 ``--mode`` 且 plan 含多个 mode 时依次处理全部 (mode, arm)；只给 ``--mode``
  而不给 ``--arm`` 时依次处理该 mode 的全部 arm；只给 ``--arm`` 不给 ``--mode`` 会明确报错。
* 输入：``metrics_dir(plan)/per_example_metrics.csv``、
  ``report_root(plan)/foldseek_clusters_tm{50,70,80,95}.tsv``、``farm_manifest(plan)``。
  manifest 字段（``arm``、``batch=seed_<S>``、``global_rep`` 0..N-1、``design_id``、
  ``link_name``）作为身份/批次事实源：evaluate 生成的 example_id 形如
  ``<link_stem>_<8hex>``，按 manifest 前缀还原 batch/design_id/global_rep。
  manifest 的 ``arm`` 必须与活动 plan 的 arm 一致；若 manifest 混入多个 arm，只保留
  当前 arm 行（不跨 arm 混算）。
* p6000 指标协议使用 ``all_inline_metrics``，**不含** ``cdr_torsion_naturalness.*``；
  ``H1/H2/H3_length`` 等辅助列缺失时按空处理（不致命），核心判据列仍为硬要求。
* GPU 实耗读 ``log_root(plan)/run_status_<MODE>_<ARM>_job<i>.tsv``（列：
  mode,arm,job,gpu,started,finished,exit_code,rows,elapsed_seconds,log），按 mode+arm
  过滤（legacy 无 arm 的 ``run_status_<MODE>_job*.tsv`` 仍兼容）；
  **缺失时回退为 0 并告警**，``--check`` 仍可运行。每个 job 的 elapsed 按 job CSV 内
  batch 行数比例均摊到 batch；job CSV 缺失时按已评分 batch 分布回退。
* 跨 mode 判定读 ``reports/modes/mode_comparison.csv``（可选，自动识别列；只取
  ``scope=mode`` 行 = 跨 arm 聚合，忽略新增的 ``scope=arm`` 行与 ``arm`` 列）；缺失则跳过。

产出（全部在 ``report_root(plan) = reports/<mode>/<framework>[/<arm>]/`` 下）：

* ``top_families.tsv``       稳定家族 = 阶段 4 候选父本池
* ``singleton_outliers.tsv`` 孤立神迹清单（含结构审查字段；空集时仅表头）
* ``family_summary.json``    各 TM 档家族统计、GPU 分摊与判定
* 回写 ``pass_rate_summary.json``  （新增/刷新 families 段；不触碰通过率三态/双分母）
* 回写 ``per_batch_summary.csv``   （稳定家族贡献 + GPU 效率；job 时间按行数均摊）
* 回写 ``unique_v2_proposal.json`` （recommendation 段，带 version；不改账本）
* 回写 ``evaluation_report.md``    （§Top Families 与 §决策记录，标记块幂等）

注意：``recommendation.decision`` 在 p6000 改为阶段 4 父本可用性
（``stage4_parent_pool_available`` / ``hold_no_stable_family``）；旧的 ``keep_scale_arm``
依赖 0_campaign_ledger 的 scale arm，p6000 不在旧账本体系内，故不复用该值。

用法::

    python scripts/family_analysis.py --plan config/eval_plan_p6000.json --mode P12 --arm seed_44_rep0
    python scripts/family_analysis.py --plan config/eval_plan_p6000.json --mode P123 --check  # 两个 arm 依次校验
    bash scripts/run_evaluate.sh families --mode P123 --arm seed_45_rep4
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
import sys
from collections import Counter, defaultdict
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_PLAN = ROOT / "config" / "eval_plan_p6000.json"

sys.path.insert(0, str(Path(__file__).resolve().parent))
import eval_paths  # noqa: E402

# 冻结 TM 网格（与旧 5_evaluation_aggregation 一致；plan 若改动须新建分析版本）
TM_LEVELS = {50: "tm0.5", 70: "tm0.7", 80: "tm0.8", 95: "tm0.95"}
PRIMARY, EXPLORATORY = 50, 95
SENSITIVITY = (70, 80)
MIN_FAMILY_PASSERS = 3
OUTLIER_Q = 0.01

# 判据/统计硬依赖的指标列（p6000 基线必须有）
REQUIRED_RAW = {
    "oracle_ppi.min_ipae_coi": "ipae",
    "oracle_ppi.ptm_coi": "ptm_coi",
    "oracle_ppi.overall_plddt": "plddt",
    "refolded_target_aligned_binder_rmsd.rmsd": "rmsd",
    "antibody.pass": "ab_pass",
}
# 辅助列：p6000 的 all_inline_metrics 不含 cdr_torsion_naturalness.*，缺失不致命
OPTIONAL_RAW = {
    "refolded_target_backbone_aligned_binder_rmsd.rmsd": "rmsd_bb",
    "ppi.pass": "ppi_pass",
    "contact_molecular_surface.contact_ms_binder": "cms_binder",
    "antibody_contacts.cdr_contact_count": "cdr_contacts",
    "cdr_torsion_naturalness.H1_length": "h1_len",
    "cdr_torsion_naturalness.H2_length": "h2_len",
    "cdr_torsion_naturalness.H3_length": "h3_len",
}
RAW_COLS = {**REQUIRED_RAW, **OPTIONAL_RAW}
NUMERIC_COLS = (
    "ipae", "ptm_coi", "plddt", "rmsd", "rmsd_bb", "ab_pass", "ppi_pass",
    "cms_binder", "cdr_contacts", "h1_len", "h2_len", "h3_len",
)

_HEX8_RE = re.compile(r"_[0-9a-fA-F]{8}$")
_SEED_REP_RE = re.compile(r"_s(\d+)_rep(\d+)(?:_|$)")
_SEED_IN_EID_RE = re.compile(r"_s(\d+)_rep\d+_generated")

BEGIN = "<!-- FAMILY_ANALYSIS:BEGIN -->"
END = "<!-- FAMILY_ANALYSIS:END -->"


def die(msg: str) -> "NoReturn":
    print(f"ERROR: {msg}", file=sys.stderr)
    raise SystemExit(1)


def warn(msg: str) -> None:
    print(f"WARN: {msg}", file=sys.stderr)


def now() -> str:
    return datetime.now().isoformat(timespec="seconds")


def _clean(value) -> str:
    if value is None or value is pd.NA or value is pd.NaT:
        return ""
    try:
        if pd.isna(value):
            return ""
    except (TypeError, ValueError):
        pass
    return str(value).strip()


def _num(value, ndigits: int):
    """转 float 并四舍五入；None/NaN/inf 返回 None（保证 JSON 合法、TSV 留空）。"""
    try:
        v = float(value)
    except (TypeError, ValueError):
        return None
    if math.isnan(v) or math.isinf(v):
        return None
    return round(v, ndigits)


def _fmt(value, spec: str = ".3f") -> str:
    try:
        v = float(value)
    except (TypeError, ValueError):
        return "—"
    if math.isnan(v) or math.isinf(v):
        return "—"
    return format(v, spec)


def _cell(value) -> str:
    if value is None or value is pd.NA or value is pd.NaT:
        return "—"
    try:
        if pd.isna(value):
            return "—"
    except (TypeError, ValueError):
        pass
    return str(value)


def _as_float(value, default=None):
    try:
        v = float(value)
    except (TypeError, ValueError):
        return default
    if math.isnan(v) or math.isinf(v):
        return default
    return v


def _as_int(value, default: int = 0) -> int:
    v = _as_float(value, None)
    return default if v is None else int(v)


def _json_safe(obj):
    """递归转成严格 JSON 可序列化对象（NaN/inf → None，numpy → Python 原生）。"""
    if obj is None or obj is pd.NA or obj is pd.NaT:
        return None
    if isinstance(obj, dict):
        return {str(k): _json_safe(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple, set)):
        return [_json_safe(v) for v in obj]
    if isinstance(obj, Path):
        return str(obj)
    if isinstance(obj, (bool, np.bool_)):
        return bool(obj)
    if isinstance(obj, (int, np.integer)):
        return int(obj)
    if isinstance(obj, (float, np.floating)):
        v = float(obj)
        return None if (math.isnan(v) or math.isinf(v)) else v
    return obj


def _dump_json(path: Path, payload) -> None:
    path.write_text(
        json.dumps(_json_safe(payload), ensure_ascii=False, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
    )


def _load_json_dict(path: Path, what: str) -> dict:
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except Exception as exc:  # noqa: BLE001
        die(f"无法解析 {what} {path}：{exc}")
    if not isinstance(data, dict):
        die(f"{what} {path} 顶层不是 JSON 对象")
    return data


# ---------------------------------------------------------------------------
# manifest 索引：example_id → batch / design_id / global_rep
# ---------------------------------------------------------------------------


class ManifestIndex:
    """把 evaluate 生成的 example_id 还原为 manifest 行。

    evaluate.py 用 ``example_id = f"{stem}_{hash_sequence(identity, 8)}"``；农场软链名为
    ``<link_name>``，故 example_id 形如 ``<link_stem>_<8hex>``。另留存 design_id /
    (seed, rep) 两条回退路径，避免对哈希格式的硬依赖。
    """

    def __init__(self, rows: list[dict[str, str]]):
        self.rows = rows
        self.by_stem: dict[str, dict] = {}
        self.by_design_id: dict[str, dict] = {}
        self.by_seed_rep: dict[tuple[str, str], dict] = {}
        self.by_seed: dict[str, dict] = {}
        self.modes: set[str] = set()
        self.arms: set[str] = set()
        self.batch_totals: dict[str, int] = {}
        for row in rows:
            mode = _clean(row.get("mode"))
            if mode:
                self.modes.add(mode)
            arm = _clean(row.get("arm"))
            if arm:
                self.arms.add(arm)
            batch = _clean(row.get("batch"))
            if batch:
                self.batch_totals[batch] = self.batch_totals.get(batch, 0) + 1
            link = _clean(row.get("link_name"))
            stem = link[:-4] if link.endswith(".cif") else link
            if stem:
                self.by_stem[stem] = row
            did = _clean(row.get("design_id"))
            if did:
                self.by_design_id[did] = row
            seed, rep = _clean(row.get("seed")), _clean(row.get("rep"))
            if seed and rep:
                self.by_seed_rep[(seed, rep)] = row
            if seed and seed not in self.by_seed:
                self.by_seed[seed] = row

    def resolve(self, example_id) -> dict | None:
        eid = _clean(example_id)
        if not eid:
            return None
        if eid in self.by_stem:
            return self.by_stem[eid]
        m = _HEX8_RE.search(eid)
        if m:
            row = self.by_stem.get(eid[: m.start()])
            if row is not None:
                return row
        if eid in self.by_design_id:
            return self.by_design_id[eid]
        m = _SEED_REP_RE.search(eid)
        if m:
            row = self.by_seed_rep.get((m.group(1), m.group(2)))
            if row is not None:
                return row
            row = self.by_seed.get(m.group(1))
            if row is not None:
                return row
        for stem, cand in self.by_stem.items():
            if eid == stem or eid.startswith(stem + "_"):
                return cand
        return None

    def metadata_for(self, example_ids) -> tuple[pd.DataFrame, int]:
        rows: list[dict] = []
        unresolved = 0
        for eid in example_ids:
            row = self.resolve(eid)
            if row is None:
                unresolved += 1
                rows.append({"example_id": str(eid), "batch": None,
                             "design_id": None, "global_rep": None})
                continue
            rows.append({
                "example_id": str(eid),
                "batch": _clean(row.get("batch")) or None,
                "design_id": _clean(row.get("design_id")) or None,
                "global_rep": _clean(row.get("global_rep")) or None,
            })
        return pd.DataFrame(rows, columns=["example_id", "batch", "design_id", "global_rep"]), unresolved


def load_manifest_index(plan: dict) -> ManifestIndex | None:
    path = eval_paths.farm_manifest(plan)
    if not path.is_file():
        warn(f"未找到 manifest：{eval_paths.relative(path)}；"
             "batch/design_id/global_rep 将仅从聚类表读取（若聚类表也无则报错）")
        return None
    rows = eval_paths.read_tsv(path)
    plan_arm = _arm_label(plan)
    arms = {_clean(r.get("arm")) for r in rows if _clean(r.get("arm"))}
    if arms:
        if not plan_arm:
            die(f"manifest 含 arm 列 {sorted(arms)}，但活动 plan 未指定 arm；"
                f"请用 --mode/--arm 选择单个 arm（farm_manifest={eval_paths.relative(path)}）")
        if plan_arm not in arms:
            die(f"manifest arm={sorted(arms)} 与活动 plan arm={plan_arm} 不一致："
                f"{eval_paths.relative(path)}")
        filtered = [r for r in rows if _clean(r.get("arm")) == plan_arm]
        if len(filtered) != len(rows):
            warn(f"manifest 含多个 arm {sorted(arms)}；只保留 arm={plan_arm} 的 "
                 f"{len(filtered)}/{len(rows)} 行（避免跨 arm 混算）")
        rows = filtered
    return ManifestIndex(rows)


# ---------------------------------------------------------------------------
# 读入
# ---------------------------------------------------------------------------


def load_metrics(plan: dict, mode: str) -> tuple[pd.DataFrame, list[str]]:
    path = eval_paths.metrics_dir(plan) / "per_example_metrics.csv"
    if not path.is_file():
        die(f"缺少设计级主表：{path}（{_scope_ctx(plan)}；先跑 aggregate）")
    try:
        head = pd.read_csv(path, nrows=0)
    except Exception as exc:  # noqa: BLE001
        die(f"无法读取设计级主表 {path}：{exc}")
    missing_required = [c for c in ("example_id", *REQUIRED_RAW) if c not in head.columns]
    if missing_required:
        die(f"{path} 缺必需列：{missing_required}（{_scope_ctx(plan)}；检查 metrics_tags/协议）")
    missing_optional = [c for c in OPTIONAL_RAW if c not in head.columns]
    usecols = ["example_id", *REQUIRED_RAW, *[c for c in OPTIONAL_RAW if c in head.columns]]
    df = pd.read_csv(path, usecols=usecols, low_memory=False)
    df = df.rename(columns=RAW_COLS)
    for short in OPTIONAL_RAW.values():
        if short not in df.columns:
            df[short] = float("nan")
    if len(df) == 0:
        die(f"{path} 为空（0 行；{_scope_ctx(plan)}；先跑 aggregate）")
    if df["example_id"].isna().any():
        die(f"{path} 存在空 example_id（{int(df['example_id'].isna().sum())} 行）")
    df["example_id"] = df["example_id"].astype(str)
    if df["example_id"].duplicated().any():
        dup = df.loc[df["example_id"].duplicated(), "example_id"].head(3).tolist()
        die(f"{path} 的 example_id 不唯一（例：{dup}）")
    for col in NUMERIC_COLS:
        df[col] = pd.to_numeric(df[col], errors="coerce")
    return df, missing_optional


def load_clusters(plan: dict, tm: int) -> pd.DataFrame:
    path = eval_paths.report_root(plan) / f"foldseek_clusters_tm{tm}.tsv"
    if not path.is_file():
        die(f"缺少聚类表：{path}（先跑 report --tm-sensitivity）")
    # 旧/新 post_eval 均在表头前写一行 "# uniqueness_version=..." 注释；容忍无注释版本
    skiprows = 0
    try:
        with path.open(encoding="utf-8-sig", errors="replace") as fh:
            for line in fh:
                first = line.strip()
                if first:
                    skiprows = 1 if first.startswith("#") else 0
                    break
    except OSError as exc:
        die(f"无法读取聚类表 {path}：{exc}")
    try:
        df = pd.read_csv(path, sep=r"\s+", skiprows=skiprows, low_memory=False,
                         encoding="utf-8-sig")
    except Exception as exc:  # noqa: BLE001
        die(f"无法解析聚类表 {path}：{exc}")
    for col in ("example_id", "foldseek_cluster_id"):
        if col not in df.columns:
            die(f"{path} 缺列 {col}（实际列：{list(df.columns)[:12]}）")
    if df["example_id"].isna().any():
        die(f"{path} 存在空 example_id")
    df["example_id"] = df["example_id"].astype(str)
    if df["example_id"].duplicated().any():
        die(f"{path} 的 example_id 不唯一")
    df["foldseek_cluster_id"] = pd.to_numeric(df["foldseek_cluster_id"], errors="coerce")
    if df["foldseek_cluster_id"].isna().any():
        die(f"{path} 存在空 foldseek_cluster_id（{int(df['foldseek_cluster_id'].isna().sum())} 行）")
    return df


def build_views(plan: dict, mode: str,
                manifest_index: ManifestIndex | None = None) -> tuple[dict[int, pd.DataFrame], dict]:
    """合并 metrics × 各 TM 聚类 × manifest 元数据。

    manifest 是 batch/design_id/global_rep 的事实源；聚类表若自带同名列仅作回退，
    不一致时以 manifest 为准并告警（保证 batch 与 per_batch_summary.csv 对齐）。
    """
    arm = _arm_label(plan)
    ctx = _scope_ctx(plan)
    info: dict = {
        "mode": mode,
        "arm": arm,
        "manifest": eval_paths.relative(eval_paths.farm_manifest(plan)),
        "manifest_used": manifest_index is not None,
        "manifest_unresolved": 0,
        "metadata_mismatches": {},
        "missing_optional_metrics": [],
        "scored_designs": 0,
        "expected_designs": int(plan.get("expected_designs", 0) or 0),
    }
    metrics, missing_optional = load_metrics(plan, mode)
    info["missing_optional_metrics"] = missing_optional
    info["scored_designs"] = int(len(metrics))
    if missing_optional:
        warn(f"metrics 缺少可选辅助列 {missing_optional}；对应字段按空处理"
             "（p6000 的 all_inline_metrics 不含 cdr_torsion_naturalness.*）")
    if manifest_index is not None and manifest_index.modes and mode not in manifest_index.modes:
        die(f"manifest mode={sorted(manifest_index.modes)} 与 --mode {mode} 不一致："
            f"{eval_paths.farm_manifest(plan)}")
    if manifest_index is not None and manifest_index.arms:
        if arm and arm not in manifest_index.arms:
            die(f"manifest arm={sorted(manifest_index.arms)} 与活动 plan arm={arm} 不一致："
                f"{eval_paths.farm_manifest(plan)}")
        if not arm:
            die(f"manifest 含 arm 列 {sorted(manifest_index.arms)}，但活动 plan 未指定 arm："
                f"{eval_paths.farm_manifest(plan)}")
    expected = info["expected_designs"]
    if expected and len(metrics) != expected:
        warn(f"{ctx}：主表 {len(metrics)} 行 != expected_designs {expected}"
             f"（缺 {expected - len(metrics)} 个设计；按已评分设计做家族统计）")

    meta = None
    if manifest_index is not None:
        meta, unresolved = manifest_index.metadata_for(metrics["example_id"])
        info["manifest_unresolved"] = int(unresolved)
        if unresolved:
            warn(f"manifest 未能解析 {unresolved}/{len(metrics)} 个 example_id；"
                 "这些行回退到聚类表元数据")

    views: dict[int, pd.DataFrame] = {}
    for tm in TM_LEVELS:
        clusters = load_clusters(plan, tm)
        carry = [c for c in ("design_id", "global_rep", "batch", "is_representative")
                 if c in clusters.columns]
        sub = clusters[["example_id", "foldseek_cluster_id", *carry]].copy()
        sub = sub.rename(columns={
            "design_id": "cluster_design_id",
            "global_rep": "cluster_global_rep",
            "batch": "cluster_batch",
        })
        df = metrics.merge(sub, on="example_id", how="left", validate="one_to_one")
        if df["foldseek_cluster_id"].isna().any():
            die(f"{ctx} TM={tm} 聚类表未覆盖全部设计（缺 {int(df['foldseek_cluster_id'].isna().sum())} 个）")
        if meta is not None:
            df = df.merge(meta, on="example_id", how="left", validate="one_to_one")
        else:
            df["batch"] = None
            df["design_id"] = None
            df["global_rep"] = None

        fallback_map = {
            "design_id": "cluster_design_id",
            "global_rep": "cluster_global_rep",
            "batch": "cluster_batch",
        }
        for target, ccol in fallback_map.items():
            cur = df[target] if target in df.columns else pd.Series([None] * len(df), index=df.index)
            fallback = (df[ccol] if ccol in df.columns
                        else pd.Series([None] * len(df), index=df.index))
            both = cur.notna() & fallback.notna()
            if both.any():
                if target == "global_rep":
                    mismatch = both & (
                        pd.to_numeric(cur, errors="coerce") != pd.to_numeric(fallback, errors="coerce"))
                else:
                    mismatch = both & (cur.astype(str) != fallback.astype(str))
                n_mis = int(mismatch.sum())
            else:
                n_mis = 0
            if tm == PRIMARY:
                info["metadata_mismatches"][target] = n_mis
            if target == "global_rep":
                df[target] = cur.where(cur.notna(), fallback)
            else:
                df[target] = cur.astype("object").where(cur.notna(), fallback.astype("object"))
        for ccol in ("cluster_design_id", "cluster_global_rep", "cluster_batch"):
            if ccol in df.columns:
                df = df.drop(columns=[ccol])

        missing_meta = {t: int(df[t].isna().sum()) for t in ("design_id", "batch", "global_rep")
                        if t not in df.columns or df[t].isna().any()}
        if missing_meta:
            die(f"无法从 manifest/聚类表确定 {missing_meta}（{ctx} TM={tm}；"
                "请确认 farm_manifest(plan) 与聚类表含 design_id/batch/global_rep）")
        df["design_id"] = df["design_id"].astype(str)
        df["batch"] = df["batch"].astype(str)
        df["global_rep"] = pd.to_numeric(df["global_rep"], errors="coerce")
        if df["global_rep"].isna().any():
            die(f"无法从 manifest/聚类表确定 global_rep（缺 {int(df['global_rep'].isna().sum())} 行）")
        df["global_rep"] = df["global_rep"].astype(int)
        views[tm] = df

    for target, n_mis in info["metadata_mismatches"].items():
        if n_mis:
            warn(f"聚类表与 manifest 的 {target} 有 {n_mis} 行不一致；以 manifest 为准")
    return views, info


# ---------------------------------------------------------------------------
# 家族统计
# ---------------------------------------------------------------------------


def _std(series: pd.Series):
    if len(series) == 0:
        return None
    if len(series) == 1:
        return 0.0
    return float(series.std(ddof=0))


def pick_representative(group: pd.DataFrame) -> pd.Series:
    """unique_v2 representative_rule：最低 ipae → 最低 rmsd → 最小 global_rep。

    注意：foldseek 自带的 ``is_representative`` 是聚类工具的选择（可能选中
    fail 设计），与父本选择规则不同；此处始终按冻结规则选，保证代表是家族中
    指标最优的候选父本。
    """
    return group.sort_values(["ipae", "rmsd", "global_rep"]).iloc[0]


def family_rows(df: pd.DataFrame, tm: int) -> list[dict]:
    rows = []
    for cid, g in df.groupby("foldseek_cluster_id", sort=True):
        passers = g[g["ab_pass"].eq(1.0)]
        rep = pick_representative(g)
        rows.append({
            "tm": TM_LEVELS[tm],
            "cluster_id": int(cid),
            "n_members": int(len(g)),
            "n_passers": int(len(passers)),
            "passer_rate": round(len(passers) / len(g), 4) if len(g) else None,
            "representative_design_id": str(rep["design_id"]),
            "rep_global_rep": int(rep["global_rep"]),
            "rep_batch": str(rep["batch"]),
            "rep_min_ipae_coi": _num(rep["ipae"], 3),
            "rep_ptm_coi": _num(rep["ptm_coi"], 3),
            "rep_overall_plddt": _num(rep["plddt"], 2),
            "passer_min_ipae_mean": _num(passers["ipae"].mean(), 3) if len(passers) else None,
            "passer_min_ipae_std": _num(_std(passers["ipae"]), 3) if len(passers) else None,
            "passer_rmsd_mean": _num(passers["rmsd"].mean(), 3) if len(passers) else None,
            "passer_rmsd_std": _num(_std(passers["rmsd"]), 3) if len(passers) else None,
        })
    return rows


def stable_families(views: dict[int, pd.DataFrame]) -> list[dict]:
    """TM=0.5 主簇中 passer>=3 且在 TM0.7/0.8 仍保留 >=3 成员子簇的家族。"""
    base = {r["cluster_id"]: r for r in family_rows(views[PRIMARY], PRIMARY)}
    base_df = views[PRIMARY]
    cmaps = {tm: dict(zip(views[tm]["example_id"], views[tm]["foldseek_cluster_id"]))
             for tm in (PRIMARY, *SENSITIVITY, EXPLORATORY)}
    out: list[dict] = []
    for cid, rec in base.items():
        passer_ids = base_df.loc[
            base_df["foldseek_cluster_id"].eq(cid) & base_df["ab_pass"].eq(1.0), "example_id"]
        if rec["n_members"] < MIN_FAMILY_PASSERS or len(passer_ids) < MIN_FAMILY_PASSERS:
            continue
        shared: dict[int, tuple[int, list[int]]] = {}
        for tm in (*SENSITIVITY, EXPLORATORY):
            counts = pd.Series([cmaps[tm][i] for i in passer_ids]).value_counts()
            shared[tm] = (int(counts.max()), sorted(int(x) for x in counts.index))
        if max(shared[70][0], shared[80][0]) < MIN_FAMILY_PASSERS:
            continue
        rec = dict(rec)
        rec.update({
            "tm0.7_max_shared": shared[70][0],
            "tm0.8_max_shared": shared[80][0],
            "tm0.95_max_shared": shared[EXPLORATORY][0],
            "tm0.95_subclusters": "|".join(str(x) for x in shared[EXPLORATORY][1]),
            "stable": True,
            "role": "stage4_partial_diffusion_parent_pool",
        })
        out.append(rec)
    out.sort(key=lambda r: (-r["n_passers"], r["passer_min_ipae_std"] or 0.0))
    for rank, rec in enumerate(out, 1):
        rec["rank"] = rank
    return out


def score_thresholds(df: pd.DataFrame) -> dict[str, float]:
    return {
        "ipae_p01": float(df["ipae"].quantile(OUTLIER_Q)),
        "ipae_mean_minus_2sd": float(df["ipae"].mean() - 2 * df["ipae"].std(ddof=0)),
        "plddt_p99": float(df["plddt"].quantile(1 - OUTLIER_Q)),
        "plddt_mean_plus_2sd": float(df["plddt"].mean() + 2 * df["plddt"].std(ddof=0)),
        "ptm_p99": float(df["ptm_coi"].quantile(1 - OUTLIER_Q)),
        "ptm_mean_plus_2sd": float(df["ptm_coi"].mean() + 2 * df["ptm_coi"].std(ddof=0)),
    }


def _outlier_sort_key(value):
    try:
        v = float(value)
    except (TypeError, ValueError):
        return (float("inf"), 1)
    if math.isnan(v) or math.isinf(v):
        return (float("inf"), 1)
    return (v, 0)


def singleton_outliers(views: dict[int, pd.DataFrame]) -> tuple[list[dict], dict[str, float]]:
    """TM=0.5 单例簇 + 指标 top 1%（或 mean±2σ）的孤立神迹。"""
    df = views[PRIMARY]
    q = score_thresholds(df)
    sizes = df.groupby("foldseek_cluster_id")["example_id"].transform("count")
    singles = df[sizes.eq(1)]
    h3_median = float(df["h3_len"].median()) if df["h3_len"].notna().any() else None
    rows: list[dict] = []
    for _, row in singles.iterrows():
        hits = []
        if row["ipae"] <= q["ipae_p01"] or row["ipae"] <= q["ipae_mean_minus_2sd"]:
            hits.append("min_ipae_coi")
        if row["plddt"] >= q["plddt_p99"] or row["plddt"] >= q["plddt_mean_plus_2sd"]:
            hits.append("overall_plddt")
        if row["ptm_coi"] >= q["ptm_p99"] or row["ptm_coi"] >= q["ptm_mean_plus_2sd"]:
            hits.append("ptm_coi")
        if not hits:
            continue
        rows.append({
            "design_id": str(row["design_id"]),
            "example_id": str(row["example_id"]),
            "batch": str(row["batch"]),
            "cluster_id": int(row["foldseek_cluster_id"]),
            "min_ipae_coi": _num(row["ipae"], 3),
            "ptm_coi": _num(row["ptm_coi"], 3),
            "overall_plddt": _num(row["plddt"], 2),
            "aligned_binder_rmsd": _num(row["rmsd"], 3),
            "backbone_rmsd": _num(row["rmsd_bb"], 3),
            "antibody_pass": int(row["ab_pass"]) if pd.notna(row["ab_pass"]) else None,
            "high_score_metrics": "|".join(hits),
            "cdr_contact_count": int(row["cdr_contacts"]) if pd.notna(row["cdr_contacts"]) else None,
            "contact_ms_binder": _num(row["cms_binder"], 3),
            "H3_length": int(row["h3_len"]) if pd.notna(row["h3_len"]) else None,
            "H3_length_median": _num(h3_median, 1),
            "status": "LOW_CONFIDENCE_SINGLETON",
            "action": "manual_structure_review_only; 不作框架/参数决策依据，也不作阶段 4 首选父本",
        })
    rows.sort(key=lambda r: _outlier_sort_key(r["min_ipae_coi"]))
    return rows, q


def tm_summary(views: dict[int, pd.DataFrame]) -> dict[str, dict]:
    out: dict[str, dict] = {}
    for tm, label in TM_LEVELS.items():
        df = views[tm]
        sizes = df.groupby("foldseek_cluster_id").size()
        passers = df[df["ab_pass"].eq(1.0)].groupby("foldseek_cluster_id").size()
        out[label] = {
            "n_clusters": int(df["foldseek_cluster_id"].nunique()),
            "cluster_sizes": {str(int(k)): int(v) for k, v in sizes.items()},
            "n_singleton_clusters": int((sizes == 1).sum()),
            "passer_cluster_sizes": {str(int(k)): int(v) for k, v in passers.items()},
            "max_passer_family_size": int(passers.max()) if len(passers) else 0,
            "passer_family_size_median": float(passers.median()) if len(passers) else 0.0,
        }
    return out


# ---------------------------------------------------------------------------
# GPU 分摊（run_status_<MODE>_<ARM>_job*.tsv；legacy 无 arm 时 run_status_<MODE>_job*.tsv）
# ---------------------------------------------------------------------------


def _parse_iso(value):
    s = _clean(value)
    if not s:
        return None
    if s.endswith("Z"):
        s = s[:-1] + "+00:00"
    try:
        return datetime.fromisoformat(s)
    except ValueError:
        return None


def _elapsed_seconds(rec: dict):
    """优先 elapsed_seconds；缺失时用 started/finished 推算（不改变旧口径）。"""
    seconds = _as_float(rec.get("elapsed_seconds"), None)
    if seconds is not None:
        return seconds
    started, finished = _parse_iso(rec.get("started")), _parse_iso(rec.get("finished"))
    if started is not None and finished is not None:
        delta = (finished - started).total_seconds()
        return delta if delta >= 0 else None
    return None


def _job_csv(metrics_dir: Path, job: str) -> Path | None:
    name = f"per_example_metrics_job{job}.csv"
    for cand in (metrics_dir / "individual_job_results" / name, metrics_dir / name):
        if cand.is_file():
            return cand
    return None


def _job_log_index(log_root: Path, tag: str) -> dict[int, tuple[Path, float]]:
    """``job<i>_<TAG>_<YYYYmmdd_HHMMSS>.log`` → (路径, 文件名时间戳 epoch)，每 job 取最新。"""
    out: dict[int, tuple[Path, float]] = {}
    if not log_root.is_dir():
        return out
    pat = re.compile(rf"^job(\d+)_{re.escape(tag)}_(\d{{8}}_\d{{6}})\.log$")
    for p in sorted(log_root.glob(f"job*_{tag}_*.log")):
        m = pat.match(p.name)
        if not m:
            continue
        try:
            ts = datetime.strptime(m.group(2), "%Y%m%d_%H%M%S").timestamp()
        except ValueError:
            continue
        out[int(m.group(1))] = (p, ts)
    return out


def _log_elapsed_seconds(path: Path, file_ts: float) -> float:
    """job 日志回退：elapsed = 日志 mtime − 文件名时间戳（与 post_eval.compute_usage 同口径）。"""
    try:
        return max(0.0, path.stat().st_mtime - file_ts)
    except OSError:
        return 0.0


def _count_job_rows(metrics_dir: Path, job: str) -> int | None:
    """数 job 分片表行数（日志回退时用于 batch 行数占比）；缺失/空返回 None。"""
    path = _job_csv(metrics_dir, job)
    if path is None or path.stat().st_size == 0:
        return None
    try:
        with path.open(newline="", encoding="utf-8") as fh:
            return max(0, sum(1 for _ in csv.DictReader(fh)))
    except Exception:  # noqa: BLE001
        return None


def load_status_records(plan: dict, mode: str) -> tuple[list[dict], list[Path], list[str]]:
    """读取 ``_logs/run_status_<MODE>_<ARM>_job*.tsv``，按 mode+arm 过滤。

    缺失 job 时回退 ``job<i>_<MODE>_<ARM>_<TS>.log`` 时间戳估算（文件名时间戳→mtime）；
    两者皆无时返回空并告警（GPU-h=0，``--check`` 仍可运行）。
    同 mode 其它 arm 的 status/log 绝不混入（避免跨 arm 重复计数）。
    """
    warnings: list[str] = []
    log_root = eval_paths.log_root(plan)
    metrics_dir = eval_paths.metrics_dir(plan)
    arm = _arm_label(plan)
    status_tag = _status_tag(plan)
    files: list[Path] = []
    if log_root.is_dir():
        # arm 存在时必须带 arm，避免把同 mode 其它候选的 GPU-h 混入本 arm
        files = sorted(log_root.glob(f"run_status_{status_tag}_job*.tsv"))

    # job 日志索引（arm 级命名；单 arm mode 容忍 mode-only 旧命名）
    log_index = _job_log_index(log_root, status_tag)
    log_source = "job_logs"
    if not log_index and arm and len(plan.get("arms") or []) <= 1:
        legacy_idx = _job_log_index(log_root, mode)
        if legacy_idx:
            log_index = legacy_idx
            log_source = "legacy_job_logs"
            warnings.append(f"未找到带 arm 的 job 日志（job*_{status_tag}_*.log）；"
                            f"回退 job*_{mode}_*.log（mode 仅 1 个 arm，无歧义）")
    if not files and not log_index:
        warnings.append(
            f"未找到 run_status_{status_tag}_job*.tsv 或 job 日志 job*_{status_tag}_*.log"
            f"（log_root={eval_paths.relative(log_root)}）；GPU-h 记为 0")
        for w in warnings:
            warn(w)
        return [], [], warnings
    if not files and log_index:
        warnings.append(
            f"未找到 run_status_{status_tag}_job*.tsv；回退 {log_source}"
            f"（elapsed = 日志 mtime − 文件名时间戳）")

    records: list[dict] = []
    seen_jobs: set[str] = set()
    for path in files:
        try:
            with path.open(newline="", encoding="utf-8-sig") as fh:
                rows = list(csv.DictReader(fh, delimiter="\t"))
        except Exception as exc:  # noqa: BLE001
            warnings.append(f"无法读取状态文件 {path.name}：{exc}；跳过")
            continue
        if not rows:
            warnings.append(f"{path.name} 为空；跳过")
            continue
        for rec in rows:
            if not rec:
                continue
            rmode = _clean(rec.get("mode"))
            rarm = _clean(rec.get("arm"))
            if rmode and rmode != mode:
                continue
            if arm:
                # 新表头带 arm：必须等于当前 arm；旧表头无 arm 时用文件名兜底
                if rarm:
                    if rarm != arm:
                        continue
                elif f"_{mode}_{arm}_" not in path.name:
                    continue
            else:
                # legacy 无 arm plan：带 arm 的记录不接受，防止跨 arm 混算
                if rarm:
                    continue
                if not rmode and f"_{mode}_" not in path.name:
                    continue
            job_raw = _clean(rec.get("job"))
            try:
                job = str(int(float(job_raw)))
            except (TypeError, ValueError):
                job = job_raw
            job_idx = int(job) if job.isdigit() else None
            rows_n = _as_int(rec.get("rows"), 0)
            exit_code = _as_int(rec.get("exit_code"), 0)
            seconds = _elapsed_seconds(rec)
            elapsed_source = "status"
            if seconds is None and job_idx is not None and job_idx in log_index:
                p, ts = log_index[job_idx]
                seconds = _log_elapsed_seconds(p, ts)
                elapsed_source = "log_mtime"
                warnings.append(f"job{job} 的 status 缺 elapsed_seconds；按 {log_source} 估算 {seconds:.0f}s")
            if seconds is None:
                warnings.append(
                    f"{path.name} 的 job{job} 缺 elapsed_seconds（且无法由 started/finished 推算）；跳过")
                continue
            records.append({
                "job": job,
                "arm": rarm,
                "gpu": _clean(rec.get("gpu")),
                "rows": rows_n,
                "exit_code": exit_code,
                "elapsed_seconds": float(seconds),
                "log": _clean(rec.get("log")),
                "status_file": path.name,
                "elapsed_source": elapsed_source,
            })
            seen_jobs.add(job)

    # 缺失 job 回退 job 日志（status 尚未写出 / 某分片未完成）
    for job_idx, (p, ts) in sorted(log_index.items()):
        job = str(job_idx)
        if job in seen_jobs:
            continue
        sec = _log_elapsed_seconds(p, ts)
        rows_n = _count_job_rows(metrics_dir, job)
        records.append({
            "job": job,
            "arm": arm,
            "gpu": None,
            "rows": rows_n if rows_n is not None else 0,
            "exit_code": None,
            "elapsed_seconds": float(sec),
            "log": str(p),
            "status_file": p.name,
            "elapsed_source": "log_mtime",
        })
        warnings.append(f"job{job} 缺 run_status；按 {log_source} 时间戳估算 {sec:.0f}s")
        seen_jobs.add(job)

    if not records:
        warnings.append(
            f"run_status_{status_tag}_job*.tsv / job 日志存在但无可解析记录；GPU-h 记为 0")
    for w in warnings:
        warn(w)
    return records, files, warnings


def batch_gpu_alloc(plan: dict, mode: str, manifest_index: ManifestIndex | None = None,
                    example_batch: dict[str, str] | None = None,
                    batch_totals: dict[str, int] | None = None) -> dict:
    """把每个 job 的 elapsed GPU-h 按 job 内 batch 行数比例分摊到 batch。

    旧版假设 4 分片按 rep 交错、从 example_id 正则抽 rep 再映射 batch；p6000 的
    example_id 带 8 位哈希、rep 在 seed 内重复，且每个 arm 独立评估，因此改为：
      1) 读 run_status_<MODE>_<ARM>_job*.tsv（只取当前 mode+arm）的 elapsed_seconds；
      2) 用该 job 的 per_example_metrics_job<N>.csv 行 → manifest/聚类表解析 batch；
      3) job CSV 缺失时，按已评分 batch 分布（或 manifest 分布）回退均摊；
      4) 状态文件缺失的 job 回退 job 日志时间戳估算（arm 级命名），两者皆无则回退为 0
         并告警（--check 仍可运行）。
    """
    arm = _arm_label(plan)
    records, files, warnings = load_status_records(plan, mode)
    metrics_dir = eval_paths.metrics_dir(plan)
    alloc: dict[str, float] = defaultdict(float)
    total = 0.0
    unallocated = 0.0
    fallback_used = False
    gpus = list(plan.get("gpus") or [])
    njobs = int(plan.get("gen_njobs") or len(gpus) or 0)

    # 回退用的 batch 行数分布（优先已评分设计；再 manifest；再 plan sources）
    fallback_counts: Counter = Counter()
    if batch_totals:
        fallback_counts.update({str(k): int(v) for k, v in batch_totals.items() if int(v) > 0})
    elif manifest_index is not None and manifest_index.batch_totals:
        fallback_counts.update(manifest_index.batch_totals)
    else:
        for source in plan.get("sources") or []:
            b = _clean(source.get("batch"))
            if b:
                fallback_counts[b] += 1

    def resolve_batch(example_id) -> str | None:
        eid = _clean(example_id)
        if not eid:
            return None
        if manifest_index is not None:
            row = manifest_index.resolve(eid)
            if row is not None:
                batch = _clean(row.get("batch"))
                if batch:
                    return batch
        if example_batch:
            hit = example_batch.get(eid)
            if hit is not None:
                return str(hit)
            m = _HEX8_RE.search(eid)
            if m:
                hit = example_batch.get(eid[: m.start()])
                if hit is not None:
                    return str(hit)
        # 直接由 example_id 的 __s<seed>_rep<rep>_generated 推断 batch=seed_<seed>
        # （旧版按 rep 交错分片不再成立；此回退不依赖 manifest，见 report 的提示）
        m = _SEED_IN_EID_RE.search(eid)
        if m:
            cand = f"seed_{m.group(1)}"
            if cand in fallback_counts:
                return cand
        return None

    warned_before_jobs = len(warnings)
    job_entries: list[dict] = []
    for rec in sorted(records, key=lambda r: (len(r["job"]), r["job"])):
        job = rec["job"]
        seconds = rec["elapsed_seconds"]
        rows_n = rec["rows"]
        raw_exit = rec.get("exit_code")
        exit_code = _as_int(raw_exit, 0)
        entry = {
            "job": job,
            "arm": rec["arm"],
            "gpu": rec["gpu"],
            "rows": rows_n,
            "exit_code": exit_code,
            "elapsed_seconds": round(seconds, 3),
            "elapsed_source": rec.get("elapsed_source", "status"),
            "status_file": rec["status_file"],
            "alloc_source": "skipped",
            "batch_rows": {},
        }
        if raw_exit is not None and exit_code != 0:
            warnings.append(f"job{job} exit_code={exit_code}（仍按实耗计入 GPU-h）")
        if seconds <= 0:
            entry["reason"] = "elapsed_seconds<=0"
            job_entries.append(entry)
            continue
        if rows_n <= 0:
            if not (rec.get("elapsed_source") == "log_mtime" and fallback_counts):
                entry["reason"] = "rows<=0（无法按行数分摊）"
                unallocated += seconds / 3600.0
                job_entries.append(entry)
                continue
            warnings.append(f"job{job} 为 job 日志回退且无行数统计；按 batch 总体分布回退均摊 {seconds:.0f}s")

        counts: Counter | None = None
        source = None
        job_csv = _job_csv(metrics_dir, job)
        if job_csv is not None:
            try:
                ids = pd.read_csv(job_csv, usecols=["example_id"], low_memory=False)["example_id"]
                ids = ids.astype(str).tolist()
            except Exception as exc:  # noqa: BLE001
                warnings.append(f"无法读取 job{job} 分片表 {job_csv.name}：{exc}；改按 batch 分布回退")
                ids = []
            if ids:
                resolved = Counter()
                unresolved = 0
                for eid in ids:
                    batch = resolve_batch(eid)
                    if batch is None:
                        unresolved += 1
                    else:
                        resolved[batch] += 1
                if unresolved:
                    warnings.append(
                        f"job{job} 有 {unresolved}/{len(ids)} 行无法映射到 batch（已按可解析行归一化）")
                if resolved:
                    counts = resolved
                    source = "job_csv"
        if not counts:
            if fallback_counts:
                counts = Counter(fallback_counts)
                source = "batch_distribution_fallback"
                fallback_used = True
                warnings.append(f"job{job} 缺可用分片表；按 batch 总体分布回退均摊 {seconds:.0f}s")
            else:
                entry["reason"] = "无分片表且无 batch 分布可回退"
                unallocated += seconds / 3600.0
                job_entries.append(entry)
                continue

        denom = sum(counts.values())
        for batch, n in counts.items():
            alloc[str(batch)] += seconds / 3600.0 * float(n) / float(denom)
        total += seconds / 3600.0
        entry["alloc_source"] = source
        entry["batch_rows"] = {str(k): int(v) for k, v in counts.items()}
        job_entries.append(entry)

    found_jobs = {e["job"] for e in job_entries}
    missing_jobs = [str(i) for i in range(njobs) if str(i) not in found_jobs]
    if missing_jobs:
        warnings.append(f"缺少 job 状态：{missing_jobs}（可能评估未完成；GPU-h 仅统计已有状态）")
    # load_status_records 已即时打印自身告警；这里补打分摊阶段的告警，避免遗漏
    for w in warnings[warned_before_jobs:]:
        warn(w)

    info = {
        "mode": mode,
        "arm": arm,
        "status_tag": _status_tag(plan),
        "gpu_hours_total": round(total, 4),
        "gpu_hours_per_batch_est": {k: round(v, 4) for k, v in alloc.items()},
        "expected_jobs": njobs,
        "gpus": gpus,
        "status_files": [p.name for p in files],
        "log_fallback_jobs": sorted(
            {r["job"] for r in records if r.get("elapsed_source") == "log_mtime"},
            key=lambda j: (len(j), j)),
        "jobs": job_entries,
        "missing_jobs": missing_jobs,
        "unallocated_gpu_hours": round(unallocated, 4),
        "fallback_used": bool(fallback_used),
        "manifest_used": manifest_index is not None,
        "warnings": warnings,
    }
    return info


def write_per_batch(plan: dict, mode: str, views: dict[int, pd.DataFrame],
                    families: list[dict], alloc_info: dict) -> tuple[Path, list[dict], bool]:
    """回写 per_batch_summary.csv：稳定家族贡献 + GPU 效率（按 job 内行数均摊）。"""
    path = eval_paths.report_root(plan) / "per_batch_summary.csv"
    alloc = alloc_info.get("gpu_hours_per_batch_est") or {}
    base = views[PRIMARY]
    created = False
    if path.is_file():
        try:
            df = pd.read_csv(path)
        except Exception as exc:  # noqa: BLE001
            die(f"无法读取 {path}：{exc}")
    else:
        warn(f"未找到 {path}；由已评分设计的 batch 分布生成最小 per_batch_summary")
        created = True
        counts = base.groupby("batch").size()
        df = pd.DataFrame({
            "batch": [str(b) for b in counts.index],
            "n": [int(v) for v in counts.values],
        })
    if "batch" not in df.columns:
        die(f"{path} 缺 batch 列（列：{list(df.columns)[:12]}）")
    if "n" not in df.columns:
        df["n"] = None
    for col in ("stable_family_passers", "stable_families_contributed", "gpu_hours_est"):
        if col not in df.columns:
            df[col] = 0
    if "antibody_pass_per_gpu_hour" not in df.columns:
        df["antibody_pass_per_gpu_hour"] = None
    if "ppi_pass_per_gpu_hour" not in df.columns:
        df["ppi_pass_per_gpu_hour"] = None

    family_passers: dict[int, set[str]] = {}
    if families:
        for rec in families:
            cid = rec["cluster_id"]
            ids = base.loc[
                base["foldseek_cluster_id"].eq(cid) & base["ab_pass"].eq(1.0), "example_id"]
            family_passers[cid] = set(ids.astype(str))
    batch_of = dict(zip(base["example_id"].astype(str), base["batch"].astype(str)))

    rows = []
    for _, row in df.iterrows():
        rec = row.to_dict()
        batch = _clean(rec.get("batch"))
        members, fams = 0, set()
        for cid, ids in family_passers.items():
            hit = sum(1 for i in ids if batch_of.get(i) == batch)
            members += hit
            if hit:
                fams.add(cid)
        rec["stable_family_passers"] = members
        rec["stable_families_contributed"] = len(fams)
        hours = float(alloc.get(batch, 0.0))
        rec["gpu_hours_est"] = round(hours, 4)
        ab = _as_int(rec.get("antibody_pass"), 0) if "antibody_pass" in df.columns else 0
        ppi = _as_int(rec.get("ppi_pass"), 0) if "ppi_pass" in df.columns else 0
        rec["antibody_pass_per_gpu_hour"] = round(ab / hours, 3) if hours > 0 else None
        rec["ppi_pass_per_gpu_hour"] = round(ppi / hours, 3) if hours > 0 else None
        rows.append(rec)
    # 输入 per_batch_summary 为空（仅表头）时也要保留表头与派生列，不写空文件
    out = pd.DataFrame(rows, columns=list(df.columns))
    out.to_csv(path, index=False)
    return path, rows, created


# ---------------------------------------------------------------------------
# 跨 mode 对比（可选，只读 reports/modes/mode_comparison.csv）
# ---------------------------------------------------------------------------

# 逻辑列 → 候选实际列名（按优先级；mode_compare.py 契约见其 docstring）
_MC_COLUMNS = {
    "mode": ("mode", "framework_id", "group"),
    "framework": ("framework", "framework_id"),
    "verdict": ("verdict", "decision"),
    "n_attempts": ("n_attempts",),
    "pass_rate_antibody": ("pass_rate_antibody", "pass_rate_interface", "pass_rate_af3dual"),
    "pass_rate_interface": ("pass_rate_interface", "pass_rate_antibody"),
    "n_stable_antibody": (
        "n_stable_passer_clusters_antibody", "n_stable_passer_clusters_interface",
        "n_stable_passer_clusters_af3dual", "stable_family_count",
    ),
    "n_clusters_all": ("n_clusters_all",),
    "gpu_hours_eval": ("gpu_hours_eval", "gpu_hours_total"),
    "verdict_reasons": ("verdict_reasons", "verdict_reason"),
}
_MC_LABELS = {
    "mode": "mode",
    "framework": "framework",
    "verdict": "verdict",
    "n_attempts": "n",
    "pass_rate_antibody": "pass_rate_antibody",
    "pass_rate_interface": "pass_rate_interface",
    # mode_compare 的 n_stable_passer_clusters_* = TM 主阈值簇内通过设计 >=3（不要求 TM0.7/0.8），
    # 与本节 Top Families 的冻结稳定家族判据不同，故用中性标签并在脚注说明口径差异。
    "n_stable_antibody": "通过簇≥3(antibody)",
    "n_clusters_all": "n_clusters_all",
    "gpu_hours_eval": "GPU-h",
    "verdict_reasons": "verdict_reasons",
}
_MC_RATE_KEYS = {"pass_rate_antibody", "pass_rate_interface", "pass_rate_af3dual",
                 "pass_rate_decided_antibody", "cluster_diversity"}


def load_mode_comparison(plan: dict) -> tuple[list[dict] | None, Path]:
    path = eval_paths.mode_report_root(plan) / "mode_comparison.csv"
    if not path.is_file():
        return None, path
    try:
        df = pd.read_csv(path)
    except Exception as exc:  # noqa: BLE001
        warn(f"无法读取跨 mode 对比 {accept_path(path)}：{exc}；跳过跨 mode 段落")
        return None, path
    if df.empty:
        return None, path
    if "scope" in df.columns:
        scope = df["scope"].astype(str).str.strip()
        sel = df[scope.eq("mode")]
        if sel.empty:
            sel = df[scope.eq("framework")]
        if sel.empty:
            sel = df
        df = sel
    records = df.to_dict("records")
    return (records if records else None), path


def accept_path(path: Path) -> str:
    try:
        return eval_paths.relative(path)
    except Exception:  # noqa: BLE001
        return str(path)


def _has_value(value) -> bool:
    if value is None or value is pd.NA or value is pd.NaT:
        return False
    try:
        if pd.isna(value):
            return False
    except (TypeError, ValueError):
        pass
    return _clean(value) != ""


def _mc_value(records: list[dict], key: str):
    cols = _MC_COLUMNS[key]
    for rec in records:
        for col in cols:
            if col in rec and _has_value(rec[col]):
                return col
    return None


def render_mode_comparison(records: list[dict], current_mode: str,
                           path: Path) -> list[str]:
    chosen: list[tuple[str, str]] = []
    for key in _MC_COLUMNS:
        col = _mc_value(records, key)
        if col is not None:
            chosen.append((key, col))
    if not chosen:
        return [f"> `{accept_path(path)}` 存在但无可识别的列；跳过跨 mode 对比。"]
    headers = [_MC_LABELS[k] for k, _ in chosen]
    rows: list[list] = []
    for rec in records:
        row = []
        for key, col in chosen:
            val = rec.get(col)
            if key == "mode":
                m = _cell(val)
                row.append(f"**{m}**（当前）" if m == str(current_mode) else m)
            elif key in _MC_RATE_KEYS:
                row.append(_fmt(val, ".4f"))
            elif key == "gpu_hours_eval":
                row.append(_fmt(val, ".3f"))
            elif key == "verdict_reasons":
                s = _cell(val)
                row.append(s if len(s) <= 180 else s[:177] + "...")
            else:
                row.append(_cell(val))
        rows.append(row)
    return [md_table(headers, rows)]


# ---------------------------------------------------------------------------
# 报告与 JSON 回写
# ---------------------------------------------------------------------------


def md_table(headers: list[str], rows: list[list]) -> str:
    """Markdown 表格；单元格内的 ``|`` 必须转义，否则 ``tm0.95_subclusters``（如 ``0|102``）会撕裂列。"""
    def _esc(value) -> str:
        return _cell(value).replace("|", "\\|")

    lines = ["| " + " | ".join(_esc(h) for h in headers) + " |",
             "|" + "|".join("---" for _ in headers) + "|"]
    for row in rows:
        lines.append("| " + " | ".join(_esc(c) for c in row) + " |")
    return "\n".join(lines)


def _mode_label(plan: dict) -> str:
    return str(plan.get("mode") or plan.get("group") or "")


def _arm_label(plan: dict) -> str:
    return str(plan.get("arm") or "")


def _scope_ctx(plan: dict) -> str:
    """日志/报错用短标签：``mode=P12 arm=seed_44_rep0``（无 arm 时只写 mode）。"""
    mode, arm = _mode_label(plan), _arm_label(plan)
    return f"mode={mode}" + (f" arm={arm}" if arm else "")


def _scope_label(plan: dict) -> str:
    """报告/Markdown 用标签：``mode `P12` / arm `seed_44_rep0` ``。"""
    mode, arm = _mode_label(plan), _arm_label(plan)
    return f"mode `{mode}`" + (f" / arm `{arm}`" if arm else "")


def _status_tag(plan: dict) -> str:
    """GPU 状态文件 tag：``<MODE>_<ARM>``（legacy 无 arm 时 ``<MODE>``）。"""
    mode, arm = _mode_label(plan), _arm_label(plan)
    return f"{mode}_{arm}" if arm else mode


def _frozen_tm_grid_warnings(plan: dict) -> list[str]:
    fs = plan.get("foldseek") or {}
    msgs: list[str] = []
    primary = fs.get("primary_tm_threshold")
    if primary is not None and abs(float(primary) - 0.5) > 1e-9:
        msgs.append(f"plan primary_tm_threshold={primary} != 冻结主阈值 0.5")
    sens = fs.get("sensitivity_tm_thresholds")
    if sens is not None and sorted(float(x) for x in sens) != [0.7, 0.8]:
        msgs.append(f"plan sensitivity_tm_thresholds={sens} != 冻结 [0.7, 0.8]")
    expl = fs.get("exploratory_tm_thresholds")
    if expl:
        if sorted(float(x) for x in expl) != [0.95]:
            msgs.append(f"plan exploratory_tm_thresholds={expl} != 冻结 [0.95]")
    return msgs


def render_block(plan: dict, families: list[dict], outliers: list[dict],
                 tm_stats: dict[str, dict], q: dict[str, float],
                 alloc_info: dict, meta_info: dict) -> str:
    rel = eval_paths.relative
    root = eval_paths.report_root(plan)
    mode = _mode_label(plan)
    arm = _arm_label(plan)
    scope_txt = _scope_label(plan)
    status_tag = _status_tag(plan)
    framework = str(plan.get("framework", ""))
    expected = plan.get("expected_designs")
    scored = meta_info.get("scored_designs")
    h3_available = "cdr_torsion_naturalness.H3_length" not in (
        meta_info.get("missing_optional_metrics") or [])
    lines = [
        "## Top Families（阶段 4 候选父本池）",
        "",
        f"> {scope_txt}（framework=`{framework}`，预期 {expected} 个设计，已评分 {scored} 个）；"
        "主阈值 TM=0.5，敏感性 TM=0.7/0.8，探索 TM=0.95。",
        "> 判据：TM=0.5 主簇内 `antibody.pass==1` 成员 ≥ 3，且在 TM=0.7 或 0.8 下仍保留 "
        "≥3 成员子簇（相似性有裕度）。**家族级 go/no-go 只看本表数量与质量，孤立神迹不计入。**",
        f"> 机读版：`{rel(root / 'top_families.tsv')}`；汇总：`{rel(root / 'family_summary.json')}`。",
        "",
    ]
    if families:
        headers = ["rank", "TM", "cluster", "成员数", "passer 数", "passer 率",
                   "代表设计", "代表 min_ipae_coi", "passer min_ipae_coi mean±std",
                   "passer rmsd mean±std", "TM0.7 同簇", "TM0.8 同簇", "TM0.95 子簇"]
        rows = []
        for rec in families:
            rows.append([
                rec["rank"], rec["tm"], rec["cluster_id"], rec["n_members"],
                rec["n_passers"], rec["passer_rate"],
                f"`{rec['representative_design_id']}` (rep{rec['rep_global_rep']}, {rec['rep_batch']})",
                rec["rep_min_ipae_coi"],
                f"{_cell(rec['passer_min_ipae_mean'])}±{_cell(rec['passer_min_ipae_std'])}",
                f"{_cell(rec['passer_rmsd_mean'])}±{_cell(rec['passer_rmsd_std'])}",
                rec["tm0.7_max_shared"], rec["tm0.8_max_shared"], rec["tm0.95_subclusters"],
            ])
        lines.append(md_table(headers, rows))
        lines.append("")
        main = families[0]
        lines.append(
            f"**结论（{scope_txt}）**：当前盘面有 **{len(families)} 个**稳定通过家族（核心信号）；"
            f"rank 1 的 cluster {main['cluster_id']} 含 {main['n_members']} 个设计、"
            f"{main['n_passers']} 个 antibody passer，passer 的 `min_ipae_coi` "
            f"{_cell(main['passer_min_ipae_mean'])}±{_cell(main['passer_min_ipae_std'])}，"
            f"在 TM0.7/0.8 下仍保留 {max(main['tm0.7_max_shared'], main['tm0.8_max_shared'])} "
            f"个同簇成员。阶段 4 局部优化应优先从该家族的代表设计与高一致性成员起跳。"
        )
        lines.append("")
    else:
        lines.append(
            f"**结论（{scope_txt}）**：当前盘面 **0 个**稳定通过家族——尚无满足「passer≥3 且跨阈值保留」"
            "的可重复家族，阶段 4 不宜据此起跳。")
        lines.append("")

    lines.append("### 孤立神迹（Low Confidence，不作决策依据）")
    lines.append("")
    if outliers:
        headers = ["design_id", "batch", "cluster", "min_ipae_coi", "ptm_coi", "overall_plddt"]
        if h3_available:
            headers += ["H3 长度", "H3 中位"]
        headers += ["CDR 接触数", "status"]
        rows = []
        for rec in outliers:
            row = [f"`{rec['design_id']}`", rec["batch"], rec["cluster_id"], rec["min_ipae_coi"],
                   rec["ptm_coi"], rec["overall_plddt"]]
            if h3_available:
                row += [rec["H3_length"], rec["H3_length_median"]]
            row += [rec["cdr_contact_count"], rec["status"]]
            rows.append(row)
        lines.append(md_table(headers, rows))
        lines.append("")
        lines.append(f"> 共 {len(outliers)} 个孤立神迹：仅建议人工结构审查（PyMOL/ChimeraX），"
                     "**不得**作为框架/mode/arm 级或参数级决策的主要依据，也不作阶段 4 首选父本。")
        if not h3_available:
            lines.append("> 注：本机 metrics 未启用 `cdr_torsion_naturalness.*`（无 H3 长度）；"
                         "H3 相关列留空，不影响孤立神迹判据（ipae/plddt/ptm）。")
    else:
        n_sing = int((tm_stats.get("tm0.5") or {}).get("n_singleton_clusters", 0))
        if n_sing == 0:
            lines.append(
                "本轮 TM=0.5 下无单例簇 ⇒ **0 个孤立神迹**。"
                f"即使存在 min_ipae_coi ≤ p01（{_fmt(q.get('ipae_p01'))}）的设计，"
                "它们也都在非单例簇（稳定家族或成员簇）中，信号来自可重复家族而非偶然孤立个体。")
        else:
            lines.append(
                f"本轮 TM=0.5 下有 {n_sing} 个单例簇，但均未达到 top 1% 或 mean±2σ"
                f"（min_ipae_coi p01={_fmt(q.get('ipae_p01'))}、plddt p99={_fmt(q.get('plddt_p99'))}、"
                f"ptm_coi p99={_fmt(q.get('ptm_p99'))}）⇒ **0 个孤立神迹**。")
    lines.append("")

    lines.append("## 决策记录")
    lines.append("")
    mc_records, mc_path = load_mode_comparison(plan)
    if mc_records:
        lines.append("### 跨 mode 对比（补充证据，不替代家族级结论）")
        lines.append("")
        lines += render_mode_comparison(mc_records, mode, mc_path)
        lines.append("")
        lines.append(f"> 数据源：`{accept_path(mc_path)}`（`mode_compare.py` / `run_evaluate.sh modes` 生成；"
                     "本表只取 `scope=mode` 行 = 跨 arm 聚合，逐 arm 明细见同文件 `scope=arm` 行（若存在））。"
                     "跨 mode 判定为补充证据；**家族级结论仍以 `top_families.tsv` 的稳定家族为准，"
                     "孤立神迹不计入决策。**")
        lines.append("")
        lines.append("> 口径差异：本表 `通过簇≥3(...)` 即 `mode_compare.py` 的 "
                     "`n_stable_passer_clusters_*`（TM 主阈值簇内通过设计 ≥3）；"
                     "Top Families 的冻结“稳定家族”另要求这些 passer 在 TM0.7/0.8 下仍保留 "
                     "≥3 成员子簇，两者数量不可直接等同。")
        lines.append("")
    else:
        lines.append("### 跨 mode 对比（未运行，跳过）")
        lines.append("")
        if mc_path.is_file():
            lines.append(f"> `{accept_path(mc_path)}` 存在但无可用 mode 行；本节跳过。"
                         "**家族级结论以 `top_families.tsv` 的稳定家族为准，孤立神迹不计入。**")
        else:
            lines.append(f"> 未找到 `{accept_path(mc_path)}`（由 `mode_compare.py` / "
                         "`run_evaluate.sh modes` 生成）；本节跳过。**家族级结论以 "
                         "`top_families.tsv` 的稳定家族为准，孤立神迹不计入。**")
        lines.append("")

    rows = []
    if mc_records:
        parts = []
        for rec in mc_records:
            col_m = _mc_value(mc_records, "mode")
            col_v = _mc_value(mc_records, "verdict")
            m = _cell(rec.get(col_m)) if col_m else "?"
            v = _cell(rec.get(col_v)) if col_v else "?"
            mark = "（当前）" if m == mode else ""
            parts.append(f"`{m}`{mark} → {v}")
        rows.append(["跨 mode 判定", "；".join(parts),
                     f"来自 `{accept_path(mc_path)}`；只作补充证据，不替代家族级结论"])
    if families:
        main = families[0]
        rows.append(["保留（家族级）",
                     f"当前 {scope_txt}：稳定家族 {len(families)} 个；rank 1 = cluster "
                     f"{main['cluster_id']}（{main['n_members']} 成员 / {main['n_passers']} passer）",
                     "存在 TM=0.5 主簇 ≥3 成员且 ≥3 antibody passer，且 TM0.7/0.8 仍保留 ≥3 成员子簇；"
                     "依据 `top_families.tsv`"])
    else:
        rows.append(["保留（家族级）", f"当前 {scope_txt}：0 个稳定家族",
                     "无满足判据的家族，阶段 4 不宜据此起跳；依据 `top_families.tsv`"])
    rows.append(["阶段 4 父本",
                 (f"`{rel(root / 'top_families.tsv')}` rank 1 家族的代表 + 成员"
                  if families else "无稳定家族：暂不起跳"),
                 "成员数最多、passer 指标一致性最好（簇内 std 最小）"])
    rows.append(["孤立神迹", f"{len(outliers)} 个；不作决策依据",
                 "仅人工结构审查；不计入任何 keep/eliminate 判定"])
    rows.append(["账本", "未写入；p6000 不在旧 0_campaign_ledger 体系内；只交 artifact 由协调者注册",
                 "本目录不修改 0_campaign_ledger 的 JSON/SQLite"])
    lines.append(md_table(["项", "结论", "依据"], rows))
    lines.append("")

    gpus = alloc_info.get("gpus") or []
    njobs = alloc_info.get("expected_jobs") or len(alloc_info.get("jobs") or [])
    total = alloc_info.get("gpu_hours_total", 0.0)
    status_files = alloc_info.get("status_files") or []
    log_jobs = alloc_info.get("log_fallback_jobs") or []
    log_rel = eval_paths.relative(eval_paths.log_root(plan))
    if total > 0:
        if status_files:
            src = f"`{log_rel}/run_status_{status_tag}_job*.tsv`"
            if log_jobs:
                src += f" + 缺失 job {log_jobs} 的 job 日志时间戳估算"
        else:
            src = (f"`{log_rel}/job<i>_{status_tag}_<TS>.log` 的 job 日志时间戳估算"
                   f"（未找到 run_status_{status_tag}_job*.tsv）")
        gpu_text = (
            f"> GPU 效率：{scope_txt} 评估实耗 {total} GPU-h"
            f"（{len(gpus) or '—'} 张 GPU × {njobs or '—'} 个分片，来源 {src}；"
            "per-batch 数值按 job 内 batch 行数比例均摊，见 `per_batch_summary.csv` 的 `gpu_hours_est`）。"
        )
    else:
        gpu_text = (
            f"> GPU 效率：未找到可用的 `{log_rel}/run_status_{status_tag}_job*.tsv` "
            f"或 `job<i>_{status_tag}_<TS>.log`，GPU-h 按 0 处理；`per_batch_summary.csv` 的 "
            "`gpu_hours_est` 为 0（评估完成后重跑本脚本即可回填）。"
        )
    unalloc = alloc_info.get("unallocated_gpu_hours") or 0.0
    if unalloc > 0:
        gpu_text += f" 另有 {unalloc} GPU-h 无法归属到 batch（rows=0 或分片表缺失）。"
    lines.append(gpu_text + " 单序列模式（无 MSA）下绝对置信度低于 pilot 管线，排序与相对比较仍有效。")
    return "\n".join(lines)


def update_report(plan: dict, block: str) -> Path:
    path = eval_paths.report_root(plan) / "evaluation_report.md"
    payload = f"{BEGIN}\n{block}\n{END}"
    if not path.is_file():
        warn(f"未找到 {path}（先跑 report）；将创建仅含家族分析块的最小报告")
        path.parent.mkdir(parents=True, exist_ok=True)
        text = (f"# 阶段 5：事后评估与聚合报告（{_scope_ctx(plan)}）\n\n{payload}\n")
        path.write_text(text, encoding="utf-8")
        return path
    text = path.read_text(encoding="utf-8")
    if BEGIN in text and END in text:
        pre = text.split(BEGIN, 1)[0]
        post = text.split(END, 1)[1]
        text = f"{pre}{payload}{post}"
    else:
        if BEGIN in text or END in text:
            warn(f"{path} 的 FAMILY_ANALYSIS 标记块不完整；追加新块")
        anchor = "\n## 口径与限制"
        if anchor in text:
            text = text.replace(anchor, f"\n{payload}\n{anchor}", 1)
        elif text.startswith("## 口径与限制"):
            text = f"{payload}\n\n{text}"
        else:
            text = text.rstrip("\n") + "\n\n" + payload + "\n"
    path.write_text(text, encoding="utf-8")
    return path


def update_pass_rate_summary(plan: dict, families: list[dict], outliers: list[dict],
                             tm_stats: dict[str, dict], q: dict[str, float]) -> Path:
    path = eval_paths.report_root(plan) / "pass_rate_summary.json"
    created = False
    if path.is_file():
        summary = _load_json_dict(path, "pass_rate_summary")
    else:
        warn(f"未找到 {path}（先跑 report）；将创建仅含 families 段的最小 pass_rate_summary")
        created = True
        summary = {}
    root = eval_paths.report_root(plan)
    mode = _mode_label(plan)
    arm = _arm_label(plan)
    summary["families"] = {
        "updated_at": now(),
        "mode": mode,
        "arm": arm,
        "framework": str(plan.get("framework", "")),
        "definitions": {
            "stable_family": ("TM=0.5 主簇成员>=3 且簇内 antibody.pass==1 成员>=3，"
                              "且在 TM=0.7 或 0.8 下仍聚成 >=3 成员子簇"),
            "singleton_outlier": ("TM=0.5 单例簇且 min_ipae_coi<=p01 或 <=mean-2sd，"
                                  "或 plddt/ptm_coi>=p99 或 >=mean+2sd；仅记录不作决策依据"),
        },
        "stable_family_count": len(families),
        "singleton_outlier_count": len(outliers),
        "top_family": families[0] if families else None,
        "tm_levels": tm_stats,
        "score_thresholds": {k: _num(v, 4) for k, v in q.items()},
        "artifact": {
            "top_families": str(eval_paths.relative(root / "top_families.tsv")),
            "singleton_outliers": str(eval_paths.relative(root / "singleton_outliers.tsv")),
            "family_summary": str(eval_paths.relative(root / "family_summary.json")),
        },
    }
    if created:
        summary["families"]["created_without_post_eval"] = True
    _dump_json(path, summary)
    return path


def update_proposal(plan: dict, families: list[dict], outliers: list[dict],
                    tm_stats: dict[str, dict]) -> Path:
    path = eval_paths.report_root(plan) / "unique_v2_proposal.json"
    created = False
    if path.is_file():
        proposal = _load_json_dict(path, "unique_v2_proposal")
    else:
        warn(f"未找到 {path}（先跑 report）；将创建仅含 recommendation 段的最小提案")
        created = True
        proposal = {}
    root = eval_paths.report_root(plan)
    mode = _mode_label(plan)
    arm = _arm_label(plan)
    framework = str(plan.get("framework", ""))
    main = families[0] if families else None
    total_passers = sum((tm_stats.get("tm0.5") or {}).get("passer_cluster_sizes", {}).values())

    rationale: list[str] = []
    if main:
        rationale.append(
            f"{total_passers} 个 antibody passer 中 {main['n_passers']} 个落在同一 TM=0.5 家族"
            f"（cluster {main['cluster_id']}），该家族在 TM0.7/0.8 下仍保留 >=3 成员子簇")
    else:
        rationale.append(
            "没有满足条件的稳定通过家族（TM=0.5 主簇 >=3 antibody passer，且 TM0.7/0.8 仍保留 >=3 成员子簇）")
    if outliers:
        rationale.append(
            f"{len(outliers)} 个孤立神迹仅建议人工结构审查，不计入框架/mode/arm 或参数决策，"
            "也不作阶段 4 首选父本")
    else:
        rationale.append("无孤立神迹：TM=0.5 单例簇中无达到 top 1% / mean±2σ 的设计，信号来自可重复家族")
    rationale.append("家族级结论只依据稳定家族数量与质量；孤立神迹不计入")

    proposal["recommendation"] = {
        "version": "unique_v2_recommendation_v1",
        "generated_at": now(),
        "mode": mode,
        "arm": arm,
        "framework": framework,
        "criteria_set_id": plan.get("criteria_set_id", "cd3vhh-antibody-v1"),
        "unique_set_id": plan.get("unique_set_id", "unique_v2_PROVISIONAL"),
        "basis": (f"mode={mode}" + (f" arm={arm}" if arm else "")
                  + f"（framework={framework}）；TM=0.5 主阈值家族 + TM0.7/0.8 "
                  "敏感性检查（见 family_summary.json）"),
        "stable_family_count": len(families),
        "singleton_outlier_count": len(outliers),
        "top_family": None if main is None else {
            "cluster_id": main["cluster_id"],
            "n_members": main["n_members"],
            "n_passers": main["n_passers"],
            "passer_min_ipae_mean": main["passer_min_ipae_mean"],
            "passer_min_ipae_std": main["passer_min_ipae_std"],
            "representative_design_id": main["representative_design_id"],
            "tm0.95_subclusters": main["tm0.95_subclusters"],
        },
        # p6000：旧 keep_scale_arm 依赖账本 scale arm，本机不存在；改为阶段 4 父本可用性判定
        "decision": "stage4_parent_pool_available" if main else "hold_no_stable_family",
        "rationale": rationale,
        "stage4_parent_pool": str(eval_paths.relative(root / "top_families.tsv")),
        "not_decision_basis": ["singleton_outliers（孤立神迹，仅人工结构审查）"],
        "prohibitions": [
            "不得原地修改 unique_v1.json；本文件仅为提案",
            "未冻结前不得声称 unique passers 或结构唯一数",
            "阈值/工具版本变更须新增版本，不得原地改",
        ],
    }
    if created:
        proposal.setdefault("id", "unique_v2")
        proposal.setdefault("status", "PROPOSED_NOT_FROZEN")
        proposal.setdefault("parent", "unique_v1")
        proposal["recommendation"]["created_without_post_eval"] = True
    _dump_json(path, proposal)
    return path


def write_artifacts(plan: dict, plan_path: Path, views: dict[int, pd.DataFrame],
                    families: list[dict], outliers: list[dict], tm_stats: dict[str, dict],
                    q: dict[str, float], alloc_info: dict, meta_info: dict) -> dict[str, Path]:
    root = eval_paths.report_root(plan)
    root.mkdir(parents=True, exist_ok=True)
    mode = _mode_label(plan)
    arm = _arm_label(plan)
    status_tag = _status_tag(plan)

    fam_path = root / "top_families.tsv"
    fam_cols = ["rank", "tm", "cluster_id", "n_members", "n_passers", "passer_rate",
                "representative_design_id", "rep_global_rep", "rep_batch",
                "rep_min_ipae_coi", "rep_ptm_coi", "rep_overall_plddt",
                "passer_min_ipae_mean", "passer_min_ipae_std",
                "passer_rmsd_mean", "passer_rmsd_std",
                "tm0.7_max_shared", "tm0.8_max_shared", "tm0.95_max_shared",
                "tm0.95_subclusters", "stable", "role"]
    pd.DataFrame(families, columns=fam_cols).to_csv(fam_path, sep="\t", index=False)

    out_path = root / "singleton_outliers.tsv"
    out_cols = ["design_id", "example_id", "batch", "cluster_id", "min_ipae_coi",
                "ptm_coi", "overall_plddt", "aligned_binder_rmsd", "backbone_rmsd",
                "antibody_pass", "high_score_metrics", "cdr_contact_count",
                "contact_ms_binder", "H3_length", "H3_length_median", "status", "action"]
    pd.DataFrame(outliers, columns=out_cols).to_csv(out_path, sep="\t", index=False)

    batch_path, batch_rows, batch_created = write_per_batch(plan, mode, views, families, alloc_info)

    expected = meta_info.get("expected_designs") or 0
    scored = meta_info.get("scored_designs") or 0
    status_files = alloc_info.get("status_files", [])
    log_jobs = alloc_info.get("log_fallback_jobs", [])
    log_rel = eval_paths.relative(eval_paths.log_root(plan))
    if status_files:
        source_used = f"{log_rel}/run_status_{status_tag}_job*.tsv"
        if log_jobs:
            source_used += f" + job_logs_fallback({','.join(log_jobs)})"
    elif alloc_info.get("gpu_hours_total", 0) > 0 or log_jobs:
        source_used = f"{log_rel}/job<i>_{status_tag}_<TS>.log (elapsed = mtime - filename_ts)"
    else:
        source_used = f"{log_rel}/run_status_{status_tag}_job*.tsv (missing; gpu_hours=0)"
    summary = {
        "generated_at": now(),
        "plan": str(eval_paths.relative(plan_path)),
        "mode": mode,
        "arm": arm,
        "group": str(plan.get("group", mode)),
        "framework": str(plan.get("framework", "")),
        "expected_designs": expected,
        "scored_designs": scored,
        "missing_designs": int(expected - scored) if expected else None,
        "criteria_set_id": plan.get("criteria_set_id"),
        "unique_set_id": plan.get("unique_set_id"),
        "primary_tm": 0.5,
        "sensitivity_tm": [0.7, 0.8],
        "exploratory_tm": [0.95],
        "stable_family_count": len(families),
        "singleton_outlier_count": len(outliers),
        "score_thresholds": {k: _num(v, 4) for k, v in q.items()},
        "tm_levels": tm_stats,
        "stable_families": families,
        "singleton_outliers": outliers,
        "gpu_hours_total": alloc_info.get("gpu_hours_total", 0.0),
        "gpu_hours_per_batch_est": alloc_info.get("gpu_hours_per_batch_est", {}),
        "gpu_allocation": {
            "source": source_used,
            "mode": mode,
            "arm": arm,
            "status_tag": status_tag,
            "status_files": status_files,
            "log_fallback_jobs": log_jobs,
            "expected_jobs": alloc_info.get("expected_jobs", 0),
            "gpus": alloc_info.get("gpus", []),
            "missing_jobs": alloc_info.get("missing_jobs", []),
            "unallocated_gpu_hours": alloc_info.get("unallocated_gpu_hours", 0.0),
            "fallback_used": alloc_info.get("fallback_used", False),
            "jobs": alloc_info.get("jobs", []),
            "warnings": alloc_info.get("warnings", []),
        },
        "per_batch_summary_created": bool(batch_created),
        "metrics": {
            "missing_optional_metrics": meta_info.get("missing_optional_metrics", []),
            "manifest": meta_info.get("manifest"),
            "manifest_used": meta_info.get("manifest_used", False),
            "manifest_unresolved": meta_info.get("manifest_unresolved", 0),
            "metadata_mismatches": meta_info.get("metadata_mismatches", {}),
        },
        "interpretation": [
            "第二类（稳定家族）是框架/mode/arm 决策与阶段 4 父本选择的唯一依据",
            "第一类（孤立神迹）只建议人工结构审查，不计入任何 keep/eliminate 判定",
            "跨 mode 对比（若存在 reports/modes/mode_comparison.csv）仅作补充证据",
            "聚类为描述性簇号（unique_v2_PROVISIONAL），不声称结构唯一",
        ],
    }
    _dump_json(root / "family_summary.json", summary)

    block = render_block(plan, families, outliers, tm_stats, q, alloc_info, meta_info)
    paths = {
        "top_families": fam_path,
        "singleton_outliers": out_path,
        "family_summary": root / "family_summary.json",
        "per_batch_summary": batch_path,
        "pass_rate_summary": update_pass_rate_summary(plan, families, outliers, tm_stats, q),
        "unique_v2_proposal": update_proposal(plan, families, outliers, tm_stats),
        "evaluation_report": update_report(plan, block),
    }
    return paths


# ---------------------------------------------------------------------------
# 入口
# ---------------------------------------------------------------------------


def run_one(plan: dict, plan_path: Path, check: bool) -> None:
    mode = _mode_label(plan)
    arm = _arm_label(plan)
    if not mode:
        die("plan 缺 group/mode，无法确定模式名")
    print(f"[mode] {mode}" + (f" arm={arm}" if arm else "")
          + f" framework={plan.get('framework')} "
          f"expected={plan.get('expected_designs')} plan={eval_paths.relative(plan_path)}")
    for msg in _frozen_tm_grid_warnings(plan):
        warn(msg + "；family_analysis 冻结 TM 网格为 0.5/0.7/0.8/0.95（改动须新建分析版本）")

    manifest_index = load_manifest_index(plan)
    views, meta_info = build_views(plan, mode, manifest_index)
    tm_stats = tm_summary(views)
    families = stable_families(views)
    outliers, q = singleton_outliers(views)

    base = views[PRIMARY]
    example_batch = dict(zip(base["example_id"].astype(str), base["batch"].astype(str)))
    batch_totals = {str(k): int(v) for k, v in base["batch"].value_counts().items()}
    alloc_info = batch_gpu_alloc(plan, mode, manifest_index=manifest_index,
                                 example_batch=example_batch, batch_totals=batch_totals)

    for label, stats in tm_stats.items():
        print(f"[tm] {label} 簇={stats['n_clusters']} 单例簇={stats['n_singleton_clusters']} "
              f"passer 簇={stats['passer_cluster_sizes']}")
    print(f"[stable] {len(families)} 个稳定家族")
    for rec in families:
        print(f"  rank{rec['rank']} cluster={rec['cluster_id']} members={rec['n_members']} "
              f"passers={rec['n_passers']} ipae={rec['passer_min_ipae_mean']}"
              f"±{rec['passer_min_ipae_std']} "
              f"tm0.7_shared={rec['tm0.7_max_shared']} tm0.8_shared={rec['tm0.8_max_shared']}")
    print(f"[outliers] {len(outliers)} 个孤立神迹")
    print(f"[thresholds] " + " ".join(f"{k}={_fmt(v, '.3f')}" for k, v in q.items()))
    print(f"[gpu] total={alloc_info['gpu_hours_total']} GPU-h "
          f"jobs={len(alloc_info['jobs'])}/{alloc_info['expected_jobs']} "
          f"missing_jobs={alloc_info['missing_jobs']} "
          f"unallocated={alloc_info['unallocated_gpu_hours']} "
          f"status_files={len(alloc_info['status_files'])}")

    if check:
        print(f"[check] {_scope_ctx(plan)} 只读校验通过，未写任何文件")
        return

    paths = write_artifacts(plan, plan_path, views, families, outliers, tm_stats, q,
                            alloc_info, meta_info)
    for name, path in paths.items():
        print(f"WROTE {name}: {accept_path(path)}")


def resolve_targets(raw: dict, mode: str | None,
                    arm: str | None) -> list[tuple[str | None, str | None]]:
    """把 --mode/--arm 展开成待处理的 (mode, arm) 列表。

    * 都不给：plan 含多个 mode/arm 时遍历全部 (mode, arm)；
    * 只给 --mode：遍历该 mode 的全部 arm（单 arm mode 即该 arm）；
    * 同时给：只处理该组合；
    * 只给 --arm：明确报错（跨 mode 的 arm 名不保证唯一）。
    """
    if not raw.get("modes"):
        if arm:
            die("该 plan 为旧单 mode 结构（无 arm 层级），不接受 --arm")
        return [(mode, None)]
    pairs = eval_paths.list_arms(raw)
    if not pairs:
        die("plan 未定义任何 mode/arm")
    modes = eval_paths.mode_names(raw)
    if arm and not mode:
        die(f"指定了 --arm={arm} 但未指定 --mode；可选 mode：{modes}")
    if mode:
        if mode not in modes:
            die(f"未知 mode={mode}；可选：{modes}")
        mode_arms = [a for m, a in pairs if m == mode]
        if arm:
            if arm not in mode_arms:
                die(f"未知 arm={arm}（mode={mode}）；可选：{mode_arms}")
            return [(mode, arm)]
        return [(mode, a) for a in mode_arms]
    return pairs


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--plan", type=Path, default=DEFAULT_PLAN,
                        help="eval plan JSON（默认 config/eval_plan_p6000.json）")
    parser.add_argument("--mode", default=None,
                        help="P12 / P123 / all；省略或 all 则遍历 plan 的全部 (mode, arm)")
    parser.add_argument("--arm", default=None,
                        help="候选 arm（如 seed_44_rep0 / seed_43_rep0 / seed_45_rep4）；"
                             "省略或 all 则遍历该 mode 的全部 arm；给 --arm 时必须同时给 --mode")
    parser.add_argument("--check", action="store_true", help="只读校验并打印判定，不写任何文件")
    args = parser.parse_args()

    mode_arg = None if args.mode in (None, "", "all") else args.mode
    arm_arg = None if args.arm in (None, "", "all") else args.arm
    raw = eval_paths.load_plan(args.plan, mode=None, arm=None)
    targets = resolve_targets(raw, mode_arg, arm_arg)

    failures: list[str] = []
    for m, a in targets:
        label = f"mode={m}" + (f" arm={a}" if a else "")
        try:
            plan = eval_paths.load_plan(args.plan, mode=m, arm=(a or None))
            if plan.get("mode") is None and plan.get("modes"):
                die("plan 有多个 mode，请用 --mode 指定（P12 / P123）")
            run_one(plan, args.plan, args.check)
        except SystemExit as exc:
            # 多 arm/mode 遍历：一个 arm 缺数据不阻断其余 arm（单目标仍原样抛出）
            if len(targets) == 1:
                raise
            code = exc.code if isinstance(exc.code, int) else 1
            print(f"ERROR: [{label}] 处理失败（exit {code}）；继续其余 arm/mode", file=sys.stderr)
            failures.append(label)
    if failures:
        print(f"ERROR: 以下 arm/mode 处理失败：{failures}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
