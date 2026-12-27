#!/usr/bin/env python3
"""阶段 5（p6000）后处理：审计、宽表、分层汇总、FoldSeek 多阈值复算、账本 artifact。

三个互不依赖的入口（可单独调用）：
    --audit <per_example_metrics.csv>   门禁检查（行数/唯一性/关键列/oracle 产物/聚类列）
    --clusters-tsv <csv> --tm 0.5       导出 design 粒度聚类表
    --report <csv> ...                  全量报表（宽表、分层汇总、TM 0.7/0.8/0.95、proposal、provenance）

p6000 相对旧 ``5_evaluation_aggregation`` 的适配：
  * ``ROOT`` 由 ``__file__`` 派生；plan 为 ``config/eval_plan_p6000.json``（多 mode：P12 / P123）。
  * plan v2 按 **mode → arm（候选组）** 组织：P12 有 ``seed_44_rep0``；P123 有
    ``seed_43_rep0`` 与 ``seed_45_rep4``。活动单元由 ``--plan`` + ``--mode`` + ``--arm``
    经 ``eval_paths.load_plan(path, mode=..., arm=...)`` 展开；多 mode plan 缺 ``--mode``、
    多 arm mode 缺 ``--arm`` 直接清晰报错。
  * 每个 arm 是独立评估单元（1000 设计、8 分片），路径落在
    ``inputs|evaluation|clusters|reports/<mode>/<framework>/<arm>/``，不合并不同候选。
  * 指标基线为 ``metrics/inline_metrics=all_inline_metrics``：**无 ``cdr_torsion_naturalness.*`` 列**；
    不硬编码设计数 / GPU 数 / 旧 batch 名 / msa_dir。
  * 输入 manifest 由 ``build_inputs.py`` 写入
    ``inputs/<mode>/<framework>/<arm>/_manifest.tsv``（含 ``arm`` 列，``design_id`` 含 arm，
    ``global_rep`` 在每个 arm 内为 0..999）；``designed_structure_path`` 通过 realpath 或
    link_name 关联回 manifest。
  * GPU 实耗从 ``_logs/run_status_<MODE>_<ARM>_job<i>.tsv``（表头含 mode 与 arm）按当前
    mode+arm 汇总；缺失时回退到 job 日志 ``job<i>_<MODE>_<ARM>_<TS>.log`` 时间戳估算，
    并对旧命名（mode-only / armless）做单 arm 无歧义回退。

口径约定（沿用旧阶段，与 0_campaign_ledger 契约一致）：
  * 通过率必须三态：pass / fail / missing，同时给 pass/(pass+fail) 与 pass/expected 两个分母；
  * missing 不当 0、不当失败；
  * 结构聚类只是“描述性簇数”，命名为 unique_v2_PROVISIONAL，不写 unique_v1 的产物、不声称结构唯一。
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import re
import subprocess
import sys
from datetime import datetime
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import eval_paths  # noqa: E402

# p6000：ROOT 一律由脚本位置派生，禁止硬编码服务器绝对路径。
ROOT = Path(__file__).resolve().parents[1]
DEFAULT_PLAN = ROOT / "config" / "eval_plan_p6000.json"

# p6000 指标基线（metrics/inline_metrics=all_inline_metrics）：
#   - 7 个关键指标全部存在；
#   - antigen/ppi 判据列存在；
#   - 不引用 cdr_torsion_naturalness.*（CDR torsion 参考数据未安装）。
KEY_METRICS = [
    "oracle_ppi.overall_plddt",
    "oracle_ppi.ptm_coi",
    "oracle_ppi.min_ipae_coi",
    "refolded_backbone_rmsd.rmsd",
    "refolded_target_aligned_binder_rmsd.rmsd",
    "refolded_target_backbone_aligned_binder_rmsd.rmsd",
    "refolded_apo_holo_rmsd.apo.rmsd",
]
PATH_COLUMNS = [
    "oracle_ppi.refolded_structure_path",
    "oracle_ppi.confidence_json_path",
    "oracle_apo.apo.refolded_structure_path",
    "oracle_apo.apo.confidence_json_path",
]
CRITERIA = {
    "antibody": ("antibody.pass", "antibody.all_metrics_present",
                 "min_ipae_coi<=2.0 AND refolded_target_aligned_binder_rmsd<=2.0"),
    "ppi": ("ppi.pass", "ppi.all_metrics_present",
            "ptm_coi>=80 AND min_ipae_coi<=1.5 AND refolded_target_backbone_aligned_binder_rmsd<=2.5"),
}
REQUIRED_COLUMNS = ["example_id", "designed_structure_path", "task", "dataset_name",
                    "chain_of_interest", "output_base_dir"] + KEY_METRICS + \
                   [c[0] for c in CRITERIA.values()] + [c[1] for c in CRITERIA.values()]

CLUSTER_DERIVED = ("foldseek_cluster_id", "cluster_diversity")

# manifest（build_inputs.py）列契约
MANIFEST_REQUIRED = ("batch", "global_rep", "design_id", "cif_path", "link_path", "link_name")
# attach 到 design 级表的 manifest 字段：旧契约字段始终存在；其余有则附加。
MANIFEST_CORE_ATTACH = ("batch", "global_rep", "design_id", "example_id_gen",
                        "sequence_sha256", "vhh_length")
MANIFEST_EXTRA_ATTACH = ("mode", "framework", "arm", "seed", "rep", "candidate_slug",
                         "link_name")


def die(msg: str) -> "NoReturn":
    print(f"ERROR: {msg}", file=sys.stderr)
    raise SystemExit(1)


def now() -> str:
    return pd.Timestamp.now().isoformat(timespec="seconds")


def mode_label(plan: dict) -> str:
    return str(plan.get("mode") or plan.get("group") or "")


def arm_label(plan: dict) -> str:
    return str(plan.get("arm") or "")


def tag_label(plan: dict) -> str:
    """日志/status 文件名里的 ``<MODE>_<ARM>``（无 arm 时退化为 mode）。"""
    mode = mode_label(plan)
    arm = arm_label(plan)
    return f"{mode}_{arm}" if arm else mode


def _build_inputs_hint(plan: dict) -> str:
    mode = mode_label(plan)
    arm = arm_label(plan)
    hint = f"scripts/build_inputs.py --plan <plan> --mode {mode}"
    return hint + (f" --arm {arm}" if arm else "")


def sha256_of(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256_or_none(path: Path | str | None) -> str | None:
    if path is None:
        return None
    p = Path(path)
    if not p.is_file():
        return None
    try:
        return sha256_of(p)
    except OSError as exc:
        print(f"WARN: 无法计算 sha256（{p}）：{exc}", file=sys.stderr)
        return None


def _realpath(value) -> str:
    s = str(value)
    if not s or s.lower() == "nan":
        return ""
    return str(Path(os.path.realpath(s)))


def _to_float(value) -> float | None:
    if value is None:
        return None
    s = str(value).strip()
    if not s:
        return None
    try:
        return float(s)
    except ValueError:
        return None


def _to_int(value) -> int | None:
    f = _to_float(value)
    return int(f) if f is not None else None


def load_csv(path: Path) -> pd.DataFrame:
    if not path.is_file() or path.stat().st_size == 0:
        die(f"CSV 不存在或为空：{path}")
    try:
        return pd.read_csv(path, low_memory=False)
    except Exception as exc:  # noqa: BLE001
        die(f"CSV 解析失败：{path}：{exc}")


# --------------------------------------------------------------------------- #
# plan / manifest
# --------------------------------------------------------------------------- #
def load_active_plan(plan_path: Path | str | None = None, mode: str | None = None,
                     arm: str | None = None) -> dict:
    """读取并展开活动 mode/arm；多 mode 缺 --mode、多 arm 缺 --arm 或未知时清晰报错。"""
    path = Path(plan_path) if plan_path else DEFAULT_PLAN
    active = eval_paths.load_plan(path, mode=mode, arm=arm)
    if active.get("mode") is None and active.get("modes"):
        names = eval_paths.mode_names(active)
        die(f"plan 定义了多个 mode（{', '.join(names)}），请用 --mode 指定（{path}）")
    if mode is not None and not active.get("modes"):
        got = str(active.get("mode") or active.get("group") or "")
        if got and got != str(mode):
            die(f"未知 mode={mode}；单 mode plan 的 mode={got}（{path}）")
    if arm is not None and not active.get("modes"):
        die(f"该 plan 无 arm 层级，不接受 --arm={arm}（{path}）")
    if mode is not None and arm is None and active.get("modes"):
        arms = active.get("arms") or []
        if active.get("arm") is None and len(arms) > 1:
            names = [str(a.get("arm") or a.get("candidate_dir") or a.get("candidate_slug"))
                     for a in arms]
            die(f"mode={mode} 有多个 arm（{', '.join(names)}），请用 --arm 指定（{path}）")
    active = dict(active)
    active["_plan_path"] = str(path.resolve())
    return active


def load_plan(path: Path | None = None, mode: str | None = None,
              arm: str | None = None) -> dict:
    """兼容旧函数名：返回活动 plan。"""
    return load_active_plan(path or DEFAULT_PLAN, mode, arm)


def load_manifest(plan: dict, required: bool = True) -> pd.DataFrame | None:
    path = eval_paths.farm_manifest(plan)
    if not path.is_file():
        msg = f"缺少输入 manifest：{path}（先跑 {_build_inputs_hint(plan)}）"
        if required:
            die(msg)
        print(f"WARN: {msg}", file=sys.stderr)
        return None
    try:
        manifest = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    except Exception as exc:  # noqa: BLE001
        msg = f"manifest 解析失败：{path}：{exc}"
        if required:
            die(msg)
        print(f"WARN: {msg}", file=sys.stderr)
        return None
    missing = [c for c in MANIFEST_REQUIRED if c not in manifest.columns]
    if missing:
        msg = f"{path} 缺列：{missing}"
        if required:
            die(msg)
        print(f"WARN: {msg}", file=sys.stderr)
        return None
    return manifest


def _manifest_lookup(manifest: pd.DataFrame) -> tuple[dict[str, int], dict[str, int]]:
    """realpath(cif_path/link_path) → manifest 行号；link_name → 行号（后备）。"""
    by_path: dict[str, int] = {}
    by_name: dict[str, int] = {}
    for idx, row in manifest.iterrows():
        for key in ("cif_path", "link_path"):
            val = row.get(key)
            if isinstance(val, str) and val:
                by_path.setdefault(_realpath(val), int(idx))
        name = row.get("link_name")
        if isinstance(name, str) and name:
            by_name.setdefault(name, int(idx))
    return by_path, by_name


def match_manifest(paths: pd.Series, manifest: pd.DataFrame) -> pd.Series:
    """把 designed_structure_path 映射到 manifest 行号（-1 = 无法关联）。

    先按 realpath（软链解析到 canonical CIF）匹配 cif_path/link_path，再按 basename
    匹配 link_name。p6000 的输入农场软链与 manifest 同时满足两条路径，任一可用。
    """
    by_path, by_name = _manifest_lookup(manifest)
    found: list[int] = []
    for raw in paths:
        idx = -1
        if isinstance(raw, str) and raw and raw.lower() != "nan":
            idx = by_path.get(_realpath(raw), -1)
            if idx < 0:
                idx = by_name.get(os.path.basename(raw), -1)
        found.append(idx)
    return pd.Series(found, index=paths.index, dtype="int64")


def manifest_stem(link_name: str) -> str:
    """manifest link_name → example_id stem：去 ``.cif`` 与 ``_generated``。"""
    s = str(link_name)
    if s.endswith(".cif"):
        s = s[:-4]
    if s.endswith("_generated"):
        s = s[: -len("_generated")]
    return s


def example_id_stem(example_id: str) -> str:
    """example_id（``<link stem>_<hash8>``）→ link stem。"""
    s = str(example_id)
    if "_generated_" in s:
        return s.rsplit("_generated_", 1)[0]
    return s


def attach_manifest(df: pd.DataFrame, plan: dict | None = None,
                    required: bool = True) -> pd.DataFrame:
    """把 manifest 元数据按 designed_structure_path 关联到 design 级表。"""
    plan = plan or load_plan(None)
    if "designed_structure_path" not in df.columns:
        if {"design_id", "batch", "global_rep"}.issubset(df.columns):
            print("WARN: CSV 无 designed_structure_path，沿用已有 design_id/batch/global_rep",
                  file=sys.stderr)
            return df.copy()
        die("CSV 缺少 designed_structure_path，无法与 manifest 关联")

    manifest = load_manifest(plan, required=required)
    joined = df.copy()
    if manifest is None:
        if {"design_id", "batch", "global_rep"}.issubset(df.columns):
            joined["canonical_cif_path"] = df["designed_structure_path"].astype(str).map(_realpath)
            return joined
        die(f"缺少输入 manifest：{eval_paths.farm_manifest(plan)}"
            f"（先跑 {_build_inputs_hint(plan)}）")

    idxs = match_manifest(df["designed_structure_path"], manifest)
    idx_list = idxs.tolist()
    attach_cols = list(MANIFEST_CORE_ATTACH) + [c for c in MANIFEST_EXTRA_ATTACH
                                                if c in manifest.columns]
    for col in attach_cols:
        if col in manifest.columns:
            joined[col] = [manifest.at[i, col] if i >= 0 else pd.NA for i in idx_list]
        else:
            joined[col] = pd.NA
    # 旧 manifest 缺 mode/framework/arm 列时，按活动 plan 填充（不静默错位）
    for col, fallback in (("mode", mode_label(plan)),
                          ("framework", str(plan.get("framework") or "")),
                          ("arm", arm_label(plan))):
        if col not in manifest.columns and fallback:
            joined[col] = [fallback if i >= 0 else pd.NA for i in idx_list]
    if "arm" in manifest.columns and arm_label(plan):
        mism = int(manifest["arm"].astype(str).ne(arm_label(plan)).sum())
        if mism:
            print(f"WARN: manifest 有 {mism} 行 arm != 活动 arm={arm_label(plan)}"
                  f"（{eval_paths.farm_manifest(plan)}）", file=sys.stderr)
    n_missing = int(idxs.lt(0).sum())
    if n_missing:
        print(f"WARN: {n_missing} 行无法与 {eval_paths.farm_manifest(plan)} 关联（design_id 为空）",
              file=sys.stderr)
    joined["canonical_cif_path"] = df["designed_structure_path"].astype(str).map(_realpath)
    return joined


# --------------------------------------------------------------------------- #
# 审计
# --------------------------------------------------------------------------- #
def audit(csv_path: Path, expected: int, require_cluster: bool,
          expected_columns_out: Path | None, json_out: Path | None,
          plan: dict) -> int:
    df = load_csv(csv_path)
    mode = mode_label(plan)
    arm = arm_label(plan)
    framework = plan.get("framework")
    coi = str(plan.get("chain_of_interest", "H_1"))
    plan_expected = int(plan["expected_designs"])
    fails: list[str] = []
    warns: list[str] = []

    def need(cond: bool, msg: str) -> None:
        (print(f"  OK   {msg}") if cond else (fails.append(msg), print(f"  FAIL {msg}")))

    print(f"[audit] mode={mode} arm={arm or '-'} framework={framework} csv={csv_path}")
    if expected != plan_expected:
        print(f"  INFO 本次期望行数来自 --expected={expected}（plan expected_designs={plan_expected}）")
    need(len(df) == expected, f"行数 {len(df)} == {expected}")
    need(bool(df["example_id"].is_unique) if "example_id" in df.columns else False,
         "example_id 唯一")

    missing_cols = [c for c in REQUIRED_COLUMNS if c not in df.columns]
    need(not missing_cols, f"必需列齐全（缺 {missing_cols}）" if missing_cols else "必需列齐全")

    if "chain_of_interest" in df.columns:
        bad = int(df["chain_of_interest"].astype(str).ne(coi).sum())
        need(bad == 0, f"chain_of_interest 全为 {coi}（异常 {bad} 行）")

    if "designed_structure_path" in df.columns:
        uniq = df["designed_structure_path"].astype(str).map(_realpath)
        need(bool(uniq.is_unique),
             f"designed_structure_path 解析后唯一（重复 {len(uniq) - uniq.nunique()}）")

    for col in KEY_METRICS:
        if col not in df.columns:
            continue
        rate = pd.to_numeric(df[col], errors="coerce").notna().mean()
        need(rate >= 0.999, f"{col} 非空率 {rate:.1%}")

    for name, (pass_col, present_col, _) in CRITERIA.items():
        if present_col in df.columns:
            present = pd.to_numeric(df[present_col], errors="coerce").fillna(0).eq(1).mean()
            need(present >= 0.999, f"{name}.all_metrics_present==1 比例 {present:.1%}")
        if pass_col in df.columns:
            print(f"  INFO {pass_col} 通过 "
                  f"{int(pd.to_numeric(df[pass_col], errors='coerce').fillna(0).eq(1).sum())}/{len(df)}")

    if PATH_COLUMNS and PATH_COLUMNS[0] in df.columns:
        for col in PATH_COLUMNS:
            if col not in df.columns:
                fails.append(f"缺少 oracle 产物列 {col}")
                continue
            absent = [p for p in df[col].astype(str) if not Path(p).is_file()]
            need(not absent, f"{col} 指向的文件全部存在（缺 {len(absent)}）")
            if absent:
                warns.append(f"{col} 首个缺失示例：{absent[0]}")

    if require_cluster:
        need("foldseek_cluster_id" in df.columns, "存在 foldseek_cluster_id 列")
        if "foldseek_cluster_id" in df.columns:
            nn = df["foldseek_cluster_id"].notna().mean()
            need(nn >= 0.999, f"foldseek_cluster_id 非空率 {nn:.1%}")
            n_cluster = int(df["foldseek_cluster_id"].nunique(dropna=True))
            # 真正的失败模式是“整列 NaN”（foldseek 静默降级）；簇数少不是失败。
            # 单一家族（n_cluster == 1）合法，但必须在报告里明写。
            need(n_cluster >= 1, f"簇数 {n_cluster} >= 1")
            need(n_cluster <= len(df), f"簇数 {n_cluster} <= 设计数 {len(df)}")
            if n_cluster == 1:
                msg = "簇数 = 1：全部设计在该 TM 下属单一结构家族（非 foldseek 失败，需在报告中明示）"
                warns.append(msg)
                print(f"  WARN {msg}")
            else:
                print(f"  INFO foldseek 簇数 = {n_cluster}（{n_cluster / len(df):.1%} 的设计各自成簇）")
        if "output_base_dir" in df.columns and len(df):
            vals = df["output_base_dir"].dropna()
            if len(vals):
                base = Path(str(vals.iloc[0]))
                need((base / "foldseek_input_chains").is_dir(),
                     f"foldseek_input_chains 存在：{base / 'foldseek_input_chains'}")
            else:
                warns.append("output_base_dir 全为空，跳过 foldseek_input_chains 检查")
                print(f"  WARN {warns[-1]}")

    if expected_columns_out is not None:
        expected_columns_out.parent.mkdir(parents=True, exist_ok=True)
        expected_columns_out.write_text("\n".join(map(str, df.columns)) + "\n", encoding="utf-8")
        print(f"  INFO 列基线（{len(df.columns)} 列）→ {expected_columns_out}")

    payload = {
        "csv": str(csv_path),
        "mode": mode,
        "arm": arm,
        "framework": framework,
        "rows": int(len(df)),
        "expected": int(expected),
        "plan_expected": plan_expected,
        "columns": int(len(df.columns)),
        "pass": not fails,
        "fails": fails,
        "warnings": warns,
        "nonnull_rate": {c: round(float(pd.to_numeric(df[c], errors="coerce").notna().mean()), 4)
                         for c in KEY_METRICS if c in df.columns},
        "clusters": int(df["foldseek_cluster_id"].nunique(dropna=True))
        if "foldseek_cluster_id" in df.columns else None,
        "single_family": bool("foldseek_cluster_id" in df.columns
                              and df["foldseek_cluster_id"].nunique(dropna=True) == 1),
    }
    if json_out is not None:
        json_out.parent.mkdir(parents=True, exist_ok=True)
        json_out.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n",
                            encoding="utf-8")
        print(f"  INFO 审计结果 → {json_out}")

    if fails:
        print("AUDIT FAILED")
        return 1
    print("AUDIT PASS")
    return 0


# --------------------------------------------------------------------------- #
# 聚类表
# --------------------------------------------------------------------------- #
def pick_representatives(df: pd.DataFrame) -> dict[int, str]:
    """簇代表：min_ipae_coi 最小 → refolded_target_aligned_binder_rmsd 最小 → global_rep 最小。"""
    reps: dict[int, str] = {}
    sort_cols = [c for c in ("oracle_ppi.min_ipae_coi",
                             "refolded_target_aligned_binder_rmsd.rmsd") if c in df.columns]
    for cid, group in df.groupby("foldseek_cluster_id"):
        sub = group.copy()
        if sort_cols:
            sub = sub.sort_values(sort_cols, na_position="last")
        if "global_rep" in sub.columns:
            sub["global_rep_num"] = pd.to_numeric(sub["global_rep"], errors="coerce")
            sub = sub.sort_values("global_rep_num", kind="stable")
        reps[int(cid)] = str(sub["design_id"].iloc[0])
    return reps


def tm_label(tm: float) -> str:
    """0.5 -> '50'，0.7 -> '70'（产物名统一用 foldseek_clusters_tm{50,70,80,95}.tsv）。"""
    return f"{int(round(float(tm) * 100))}"


def clusters_tsv(df: pd.DataFrame, tm: float, out: Path, plan: dict | None = None) -> None:
    plan = plan or load_plan(None)
    if "foldseek_cluster_id" not in df.columns:
        die(f"CSV 缺少 foldseek_cluster_id 列，无法导出聚类表（先跑 aggregate --cluster_with_foldseek）")
    need_attach = not {"design_id", "global_rep", "batch"}.issubset(df.columns)
    if need_attach:
        joined = attach_manifest(df, plan)
    else:
        joined = df.copy()
    n_nan = int(joined["foldseek_cluster_id"].isna().sum())
    if n_nan:
        print(f"WARN: {n_nan} 行 foldseek_cluster_id 为空（写表时保留空簇号）", file=sys.stderr)
    reps = pick_representatives(joined)
    joined["is_representative"] = [
        int(pd.notna(cid) and reps.get(int(cid), "") == str(did))
        for cid, did in zip(joined["foldseek_cluster_id"], joined["design_id"], strict=True)
    ]
    cols = ["design_id", "global_rep", "example_id", "batch", "sequence_sha256",
            "foldseek_cluster_id", "is_representative", "oracle_ppi.min_ipae_coi",
            "refolded_target_aligned_binder_rmsd.rmsd", "antibody.pass", "ppi.pass"]
    cols = [c for c in cols if c in joined.columns]
    out.parent.mkdir(parents=True, exist_ok=True)
    uvs = plan.get("unique_set_id", "unique_v2_PROVISIONAL")
    alignment_type = plan.get("foldseek", {}).get("alignment_type", 1)
    with out.open("w", encoding="utf-8", newline="") as fh:
        fh.write(f"# uniqueness_version={uvs}\ttm_threshold={tm}\t"
                 f"alignment_type={alignment_type}\n")
        joined[cols].to_csv(fh, sep="\t", index=False)
    print(f"OK  clusters_tsv={out}  clusters={joined['foldseek_cluster_id'].nunique(dropna=True)}")


# --------------------------------------------------------------------------- #
# 缺失设计
# --------------------------------------------------------------------------- #
def main_or_jobs_df(metrics_dir: Path) -> pd.DataFrame | None:
    """优先主表；聚合前退化为分片表的临时拼接（不落盘）。"""
    main = metrics_dir / "per_example_metrics.csv"
    if main.is_file() and main.stat().st_size > 0:
        try:
            return pd.read_csv(main, low_memory=False)
        except Exception as exc:  # noqa: BLE001
            print(f"WARN: 主表读取失败（{main}）：{exc}，回退分片表", file=sys.stderr)
    if not metrics_dir.is_dir():
        return None
    parts = sorted({*metrics_dir.glob("per_example_metrics_job*.csv"),
                    *(metrics_dir / "individual_job_results").glob("per_example_metrics_job*.csv")})
    parts = [p for p in parts if p.stat().st_size > 0]
    if not parts:
        return None
    frames = []
    for p in parts:
        try:
            frames.append(pd.read_csv(p, low_memory=False))
        except Exception as exc:  # noqa: BLE001
            print(f"WARN: 分片表读取失败（{p}）：{exc}", file=sys.stderr)
    if not frames:
        return None
    merged = pd.concat(frames, ignore_index=True)
    if "example_id" in merged.columns:
        merged = merged.drop_duplicates("example_id", keep="last")
    return merged


def write_missing(metrics_dir: Path, out: Path, plan: dict,
                  source_csv: Path | None = None,
                  df: pd.DataFrame | None = None) -> int:
    """manifest 左连接：哪些设计没被评出（missing 不当 0、不当失败）。

    返回缺失数；manifest 缺失时返回 -1（已 warn，不崩）。没有任何指标文件时按
    “0 个已评分”处理（全部设计列为 missing），而不是崩溃（status 早跑时常见）。
    """
    expected = int(plan["expected_designs"])
    manifest = load_manifest(plan, required=False)
    if df is None:
        df = main_or_jobs_df(metrics_dir)
        if df is None and source_csv is not None and source_csv.is_file():
            df = load_csv(source_csv)
    if manifest is None:
        print(f"WARN: 缺少 manifest，无法计算 missing_designs（跳过写 {out}）", file=sys.stderr)
        return -1
    n_matched = 0
    if df is None:
        print(f"WARN: 既无主表也无分片表：{metrics_dir}；按 0 个已评分处理", file=sys.stderr)
        covered: set[int] = set()
        n_scored = 0
    else:
        if "designed_structure_path" not in df.columns:
            die("CSV 缺少 designed_structure_path，无法与 manifest 关联")
        idxs = match_manifest(df["designed_structure_path"], manifest)
        covered = {int(i) for i in idxs.tolist() if i >= 0}
        n_matched = sum(1 for i in idxs.tolist() if i >= 0)
        n_scored = len(df)
    absent = manifest.loc[~manifest.index.isin(covered)].copy()
    absent.insert(0, "status", "missing")
    out.parent.mkdir(parents=True, exist_ok=True)
    cols = [c for c in ("status", "mode", "framework", "arm", "batch", "seed", "rep", "global_rep",
                        "design_id", "example_id_gen", "link_name", "cif_path", "link_path")
            if c in absent.columns]
    absent[cols].to_csv(out, sep="\t", index=False)
    print(f"OK  missing_designs={out}  missing={len(absent)}/{expected}  "
          f"scored={n_scored}  matched={n_matched}")
    if len(absent) != expected - n_scored:
        print(f"WARN: manifest 未覆盖 {len(absent)} 行，与 expected-scored={expected - n_scored} "
              "不一致（已评分行可能未关联到 manifest，或 manifest 行数≠expected）",
              file=sys.stderr)
    return int(len(absent))


def recluster(df: pd.DataFrame, tm: float, threads: int, timeout: float) -> pd.DataFrame:
    from rfproteina.inference_utils.foldseek import (
        add_diversity_summary_metrics,
        add_foldseek_diversity_to_per_example_df,
    )

    base = df.drop(columns=[c for c in df.columns
                            if c in CLUSTER_DERIVED or c.endswith(".clustered_pass_rate")])
    clustered = add_foldseek_diversity_to_per_example_df(
        base, tm_threshold=tm, threads=threads, timeout=timeout)
    return add_diversity_summary_metrics(clustered)


# --------------------------------------------------------------------------- #
# GPU 实耗（p6000 v2：run_status_<MODE>_<ARM>_job<i>.tsv，按 mode+arm 独立汇总）
# --------------------------------------------------------------------------- #
def _parse_iso(value: str | None) -> datetime | None:
    if not value:
        return None
    try:
        return datetime.fromisoformat(str(value).strip().replace("Z", "+00:00"))
    except ValueError:
        return None


def _read_status_tsv(path: Path) -> list[dict]:
    try:
        with path.open(newline="", encoding="utf-8") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            return [dict(r) for r in reader if any((v or "").strip() for v in r.values())]
    except Exception as exc:  # noqa: BLE001
        print(f"WARN: 读取 status 失败（{path}）：{exc}", file=sys.stderr)
        return []


def _job_log_index(log_root: Path, tag: str) -> dict[int, tuple[Path, float]]:
    """job<i>_<TAG>_<YYYYmmdd_HHMMSS>.log → (路径, 文件名时间戳 epoch)，每 job 取最新。"""
    out: dict[int, tuple[Path, float]] = {}
    pat = re.compile(rf"^job(\d+)_{re.escape(tag)}_(\d{{8}}_\d{{6}})\.log$")
    for p in sorted(log_root.glob(f"job*_{tag}_*.log")):
        m = pat.match(p.name)
        if not m:
            continue
        try:
            ts = datetime.strptime(m.group(2), "%Y%m%d_%H%M%S").timestamp()
        except ValueError:
            continue
        # 文件名含时间戳；按时间升序遍历，后者覆盖前者 → 每 job 取最新一次运行
        out[int(m.group(1))] = (p, ts)
    return out


def _count_metric_rows(metrics_dir: Path | None, job: int) -> int | None:
    if metrics_dir is None:
        return None
    name = f"per_example_metrics_job{job}.csv"
    for base in (metrics_dir, metrics_dir / "individual_job_results"):
        p = base / name
        if p.is_file() and p.stat().st_size > 0:
            try:
                with p.open(newline="", encoding="utf-8") as fh:
                    return max(0, sum(1 for _ in csv.DictReader(fh)))
            except Exception:  # noqa: BLE001
                return None
    return None


def _normalize_status_rec(rec: dict, fallback_mode: str,
                          fallback_arm: str = "") -> dict:
    job = _to_int(rec.get("job"))
    elapsed = _to_float(rec.get("elapsed_seconds"))
    started, finished = rec.get("started"), rec.get("finished")
    if elapsed is None or elapsed <= 0:
        t0, t1 = _parse_iso(started), _parse_iso(finished)
        if t0 is not None and t1 is not None:
            elapsed = max(0.0, (t1 - t0).total_seconds())
    return {
        "mode": str(rec.get("mode") or fallback_mode),
        "arm": str(rec.get("arm") or fallback_arm or ""),
        "job": job if job is not None else rec.get("job"),
        "gpu": rec.get("gpu"),
        "started": started,
        "finished": finished,
        "exit_code": _to_int(rec.get("exit_code")),
        "rows": _to_int(rec.get("rows")),
        "elapsed_seconds": round(float(elapsed), 1) if elapsed is not None else 0.0,
        "log": rec.get("log"),
        "elapsed_source": "status",
    }


def compute_usage(plan: dict, metrics_dir: Path | None = None) -> dict:
    """按当前 mode+arm 汇总 GPU 实耗（每个 arm 独立核算，绝不混入其它 arm）。

    首选 ``_logs/run_status_<MODE>_<ARM>_job<i>.tsv``（表头：mode arm job gpu started
    finished exit_code rows elapsed_seconds log）；按 mode 与 arm 双过滤。无 arm 文件时
    对单 arm mode 回退 mode-only 命名 ``run_status_<MODE>_job*.tsv``；无 mode/arm 的旧
    服务器命名 ``run_status_job*.tsv`` 仅当 plan 只有一个 mode 且该 mode 只有一个 arm 时
    回退。缺失 job 用 ``job<i>_<MODE>_<ARM>_<TS>.log`` 的文件名时间戳→mtime 估算，单 arm
    mode 同样容忍 mode-only 旧日志命名。
    """
    log_root = eval_paths.log_root(plan)
    mode = mode_label(plan)
    arm = arm_label(plan)
    tag = tag_label(plan)
    njobs = int(plan.get("gen_njobs", 0) or 0)
    modes_count = (len(eval_paths.mode_names(plan))
                   if (plan.get("modes") or plan.get("modes_order")) else 1)
    arms_in_mode = plan.get("arms") or []
    single_arm_mode = len(arms_in_mode) <= 1
    records: list[dict] = []
    status_files: list[Path] = []
    used_sources: list[str] = []

    def _add_status_files(files: list[Path], source: str) -> None:
        nonlocal status_files
        status_files = files
        used_sources.append(source)
        for p in files:
            for r in _read_status_tsv(p):
                rec = _normalize_status_rec(r, mode, arm)
                # 同时按 mode 与 arm 过滤：其它 arm / 其它 mode 的记录绝不混入
                if rec["mode"] != mode:
                    continue
                if arm and rec["arm"] != arm:
                    continue
                records.append(rec)

    exact = sorted(log_root.glob(f"run_status_{tag}_job*.tsv"))
    if exact:
        _add_status_files(exact, "run_status")
    elif arm:
        mode_only = sorted(log_root.glob(f"run_status_{mode}_job*.tsv"))
        if mode_only and single_arm_mode:
            print(f"WARN: 未找到 run_status_{tag}_job*.tsv；回退旧命名 "
                  f"run_status_{mode}_job*.tsv（mode 仅 1 个 arm，无歧义）", file=sys.stderr)
            _add_status_files(mode_only, "legacy_run_status_mode_only")
        elif mode_only:
            print(f"WARN: 仅发现 mode 级 run_status_{mode}_job*.tsv，但 mode={mode} 有 "
                  f"{len(arms_in_mode)} 个 arm；无法归属到 arm={arm}，跳过", file=sys.stderr)
    if not records and not status_files:
        legacy_files = sorted(log_root.glob("run_status_job*.tsv"))
        if legacy_files and modes_count == 1 and single_arm_mode:
            print("WARN: 未找到带 mode/arm 的 run_status；回退旧服务器命名 "
                  "run_status_job*.tsv（单 mode 单 arm，无歧义）", file=sys.stderr)
            _add_status_files(legacy_files, "legacy_run_status_old")
        elif legacy_files:
            print(f"WARN: 仅发现旧布局 run_status_job*.tsv（无 mode/arm），plan 有 "
                  f"{modes_count} 个 mode / 当前 mode {len(arms_in_mode) or 1} 个 arm，"
                  "跳过以免跨 arm 重复计数", file=sys.stderr)

    # 去重（同一 mode+arm+job 取 finished 最新的一条），并按 job 排序
    def _job_key(rec: dict):
        j = rec.get("job")
        return (0, int(j), "") if isinstance(j, (int, float)) or str(j).isdigit() else (1, 0, str(j))

    dedup: dict[tuple[str, str, str], dict] = {}
    for rec in records:
        key = (str(rec.get("mode")), str(rec.get("arm")), str(rec.get("job")))
        prev = dedup.get(key)
        if prev is None or str(rec.get("finished") or "") >= str(prev.get("finished") or ""):
            dedup[key] = rec
    records = sorted(dedup.values(), key=_job_key)

    # job 日志回退：优先 arm 级命名 job<i>_<MODE>_<ARM>_<TS>.log；单 arm mode 容忍 mode-only
    log_index = _job_log_index(log_root, tag)
    log_source = "job_logs"
    if not log_index and arm and single_arm_mode:
        legacy_idx = _job_log_index(log_root, mode)
        if legacy_idx:
            print(f"WARN: 未找到带 arm 的 job 日志（job*_{tag}_*.log）；回退旧命名 "
                  f"job*_{mode}_*.log（mode 仅 1 个 arm，无歧义）", file=sys.stderr)
            log_index = legacy_idx
            log_source = "legacy_job_logs"

    def _add_log_source() -> None:
        if log_source not in used_sources:
            used_sources.append(log_source)

    have = {str(r.get("job")) for r in records}
    for rec in records:
        if float(rec.get("elapsed_seconds") or 0.0) <= 0:
            idx = _to_int(rec.get("job"))
            if idx is not None and idx in log_index:
                p, ts = log_index[idx]
                try:
                    sec = max(0.0, p.stat().st_mtime - ts)
                except OSError:
                    sec = 0.0
                rec["elapsed_seconds"] = round(sec, 1)
                rec["elapsed_source"] = "log_mtime"
                _add_log_source()
    for job, (p, ts) in sorted(log_index.items()):
        if str(job) in have:
            continue
        try:
            sec = max(0.0, p.stat().st_mtime - ts)
        except OSError:
            sec = 0.0
        rows = _count_metric_rows(metrics_dir, job)
        records.append({
            "mode": mode, "arm": arm, "job": job, "gpu": None, "started": None,
            "finished": None, "exit_code": None, "rows": rows,
            "elapsed_seconds": round(sec, 1), "log": str(p),
            "elapsed_source": "log_mtime",
        })
        _add_log_source()
    records = sorted(records, key=_job_key)

    if records:
        source = "+".join(used_sources) if used_sources else "none"
    else:
        source = "none"
        print(f"WARN: 未找到 mode={mode} arm={arm or '-'} 的 run_status 或 job 日志"
              f"（{log_root}）", file=sys.stderr)

    per_job: list[dict] = []
    total = 0.0
    for rec in records:
        sec = float(rec.get("elapsed_seconds") or 0.0)
        total += sec
        per_job.append({
            "job": rec.get("job"),
            "arm": rec.get("arm"),
            "gpu": rec.get("gpu"),
            "rows": rec.get("rows"),
            "exit_code": rec.get("exit_code"),
            "elapsed_seconds": round(sec, 1),
            "gpu_hours": round(sec / 3600.0, 3),
            "started": rec.get("started"),
            "finished": rec.get("finished"),
            "log": rec.get("log"),
            "elapsed_source": rec.get("elapsed_source"),
        })
    return {
        "mode": mode,
        "arm": arm,
        "tag": tag,
        "scope": f"mode={mode}" + (f" arm={arm}" if arm else ""),
        "source": source,
        "status_files": [str(p) for p in status_files],
        "per_job": per_job,
        "gpu_seconds_total": round(total, 1),
        "gpu_hours_total": round(total / 3600.0, 3),
        "n_jobs_expected": njobs,
        "n_jobs_found": len(per_job),
    }


# --------------------------------------------------------------------------- #
# 命令清单 / provenance 辅助
# --------------------------------------------------------------------------- #
def overrides_dict(plan: dict) -> dict[str, str]:
    out: dict[str, str] = {}
    for item in plan.get("shared_overrides", []):
        s = str(item).lstrip("~")
        if "=" in s:
            k, v = s.split("=", 1)
            out[k.strip()] = v.strip()
    for k, v in (plan.get("shared_flags") or {}).items():
        out.setdefault(str(k), str(v))
    return out


def _foldseek_version(exec_path: str | None) -> str | None:
    if not exec_path:
        return None
    p = Path(exec_path)
    if not p.is_file():
        print(f"WARN: foldseek 可执行文件不存在：{exec_path}", file=sys.stderr)
        return None
    try:
        res = subprocess.run([str(p), "version"], capture_output=True, text=True, timeout=30)
        text = (res.stdout or res.stderr or "").strip()
        return text.splitlines()[0].strip() if text else None
    except Exception as exc:  # noqa: BLE001
        print(f"WARN: 无法读取 foldseek 版本（{exec_path}）：{exc}", file=sys.stderr)
        return None


def command_manifest(plan: dict, report_root: Path | None = None,
                     cluster_root: Path | None = None,
                     metrics_dir: Path | None = None,
                     tm_sens: list[float] | None = None) -> dict:
    """把可逐字节复现的 p6000 命令原文落进 provenance。

    p6000 与旧版的差异：无 msa_dir；overrides/flags 来自 plan 的 shared_overrides /
    shared_flags；8 分片（gen_njobs）各自绑定 GPU；oracle 为 AF3（af3_ppi + af3_apo）；
    plan v2 下命令作用域为单个 mode+arm（路径 ``<mode>/<framework>/<arm>/``），
    build_inputs/post_eval 命令显式带 ``--arm``。
    """
    paths = eval_paths.resolved(plan, plan.get("_plan_path"), plan.get("mode"))
    mode = mode_label(plan)
    arm = arm_label(plan)
    tag = tag_label(plan)
    arm_arg = f" --arm {arm}" if arm else ""
    plan_path = str(plan.get("_plan_path") or eval_paths.DEFAULT_PLAN)
    fs = plan["foldseek"]
    gpus = [int(g) for g in plan["gpus"]]
    njobs = int(plan["gen_njobs"])
    rr = str(report_root) if report_root is not None else paths["REPORT_ROOT"]
    cr = str(cluster_root) if cluster_root is not None else paths["CLUSTER_ROOT"]
    md = str(metrics_dir) if metrics_dir is not None else paths["METRICS_DIR"]
    oracle = overrides_dict(plan).get("metrics/refolding_oracles", "af3")

    common = [f"inputs={paths['FARM']}",
              f"out_dir={paths['OUT']}",
              f"metrics_tags='{plan['metrics_tags']}'"]
    common += [f"'{o}'" if str(o).startswith("~") else str(o) for o in plan["shared_overrides"]]
    common += [f"{k}={v}" for k, v in plan["shared_flags"].items()]
    common_s = " ".join(common)

    shard_cmds: dict[str, str] = {}
    for i in range(njobs):
        gpu = gpus[i] if i < len(gpus) else "?"
        shard_cmds[str(i)] = (
            f"CUDA_VISIBLE_DEVICES={gpu} CUDA_DEVICE_ORDER=PCI_BUS_ID rfd4-evaluate "
            f"{common_s} job_id={i} gen_njobs={njobs} hydra.run.dir={paths['OUT']}/hydra/job{i}"
        )

    tm_primary = float(fs["primary_tm_threshold"])
    tm_sens_eff = [float(t) for t in (tm_sens if tm_sens is not None else
                                      (*fs.get("sensitivity_tm_thresholds", []),
                                       *fs.get("exploratory_tm_thresholds", [])))]
    sens_arg = ",".join(f"{t:g}" for t in tm_sens_eff)
    sens_display = sens_arg if sens_arg else "''"
    return {
        "scope": {"mode": mode, "arm": arm, "framework": str(plan.get("framework") or ""),
                  "tag": tag},
        "prep": (f"python scripts/build_inputs.py --plan {plan_path} --mode {mode}{arm_arg}"),
        "check_resolve_cmd": (f"rfd4-evaluate {common_s} --cfg job --resolve "
                              f"> {rr}/resolved_evaluate.yaml"),
        "evaluate_shard": (f"CUDA_VISIBLE_DEVICES=<gpu> CUDA_DEVICE_ORDER=PCI_BUS_ID "
                           f"rfd4-evaluate {common_s} job_id=<0..{njobs - 1}> gen_njobs={njobs} "
                           f"hydra.run.dir={paths['OUT']}/hydra/job<N>"),
        "evaluate_shards": shard_cmds,
        "shard_gpu_map": {str(i): gpus[i] for i in range(min(njobs, len(gpus)))},
        "aggregate_2_1": (f"python -m rfproteina.inference_utils.aggregate_metrics {md} "
                          f"--cleanup_chains=False --foldseek_threads={fs['threads']} "
                          f"--sequence_probability_workers={fs['threads']}"),
        "cluster_2_2": (f"python -m rfproteina.inference_utils.aggregate_metrics {md} "
                        "--cluster_with_foldseek --cleanup=False --cleanup_chains=False "
                        f"--foldseek_threads={fs['threads']}"),
        "recluster_python_api": ("add_foldseek_diversity_to_per_example_df(df, tm_threshold=<"
                                 + "|".join(f"{t:g}" for t in tm_sens_eff)
                                 + f">, threads={fs['threads']}, "
                                 f"timeout={fs.get('timeout_seconds')})"),
        "post_eval_audit": (f"python scripts/post_eval.py --plan {plan_path} --mode {mode}"
                            f"{arm_arg} "
                            f"--audit {md}/per_example_metrics.csv --expected "
                            f"{plan['expected_designs']} --require-cluster "
                            f"--json-out {rr}/completeness_2_2.json"),
        "post_eval_clusters_tsv": (f"python scripts/post_eval.py --plan {plan_path} --mode {mode}"
                                   f"{arm_arg} "
                                   f"--clusters-tsv {md}/per_example_metrics.csv "
                                   f"--tm {tm_primary:g} "
                                   f"--out {cr}/tm{tm_primary:g}/clusters_tm{tm_label(tm_primary)}.tsv"),
        "post_eval_report": (f"python scripts/post_eval.py --plan {plan_path} --mode {mode}"
                             f"{arm_arg} "
                             f"--report {md}/per_example_metrics.csv --tm-sensitivity "
                             f"{sens_display} "
                             f"--cluster-root {cr} --report-root {rr}"),
        "family_analysis": (f"python scripts/family_analysis.py --plan {plan_path} --mode {mode}"
                            f"{arm_arg}"),
        "pairwise_tm_probe": (f"{fs['exec']} easy-search samples samples out.m8 tmp "
                              f"--alignment-type {fs.get('alignment_type', 1)} -e 1000 "
                              f"--max-seqs 500 --threads {fs['threads']} "
                              "--format-output query,target,alntmscore,fident,alnlen"),
        "oracle": {
            "refolding_oracles": oracle,
            "oracle_names": [f"{oracle}_ppi", f"{oracle}_apo"],
            "env_file": "scripts/env_eval.sh",
        },
    }


def write_failing(df: pd.DataFrame, report_root: Path) -> dict:
    """失败设计清单（pass==0 的判定，不含 missing）。"""
    mask = pd.Series(False, index=df.index)
    for _name, (pass_col, _present, _d) in CRITERIA.items():
        if pass_col in df.columns:
            mask |= pd.to_numeric(df[pass_col], errors="coerce").eq(0.0)
    sub = df[mask].copy()
    cols = [c for c in ("design_id", "batch", "global_rep", "example_id", "foldseek_cluster_id",
                        "oracle_ppi.ptm_coi", "oracle_ppi.min_ipae_coi",
                        "refolded_target_aligned_binder_rmsd.rmsd",
                        "refolded_target_backbone_aligned_binder_rmsd.rmsd",
                        "refolded_apo_holo_rmsd.apo.rmsd", "antibody.pass", "ppi.pass")
            if c in sub.columns]
    report_root.mkdir(parents=True, exist_ok=True)
    out = report_root / "failing_designs.tsv"
    sub[cols].to_csv(out, sep="\t", index=False)
    print(f"OK  failing_designs={out}  failing={len(sub)}")
    return {"n_failing": int(len(sub)), "file": str(out),
            "definition": "任一判据 pass==0（missing 不计入）"}


def three_state(df: pd.DataFrame, pass_col: str, expected: int) -> dict:
    if pass_col not in df.columns:
        return {"pass": 0, "fail": 0, "missing": int(expected), "rate_of_decided": None,
                "rate_of_expected": 0.0}
    values = pd.to_numeric(df[pass_col], errors="coerce")
    n_pass = int(values.fillna(-1).eq(1.0).sum())
    n_fail = int(values.fillna(-1).eq(0.0).sum())
    n_missing = int(expected - n_pass - n_fail)
    decided = n_pass + n_fail
    return {
        "pass": n_pass,
        "fail": n_fail,
        "missing": n_missing,
        "rate_of_decided": round(n_pass / decided, 4) if decided else None,
        "rate_of_expected": round(n_pass / expected, 4) if expected else None,
    }


def _pairwise_bullets(pairwise: dict | None) -> list[str]:
    if not pairwise:
        return []
    tm_ev = pairwise.get("alntmscore") or {}
    below = pairwise.get("pairs_below_tm") or {}
    n_pairs = pairwise.get("unique_pairs")
    parts: list[str] = []
    if tm_ev:
        parts.append(f"成对 `alntmscore` 最小 **{tm_ev.get('min')}**、中位 "
                     f"**{tm_ev.get('median')}**、p95 **{tm_ev.get('p95')}**")
    if below:
        keys = sorted(below, key=lambda x: float(x))
        parts.append("低于各阈值的对数（TM:对数）= "
                     + "、".join(f"{k}:{below[k]}" for k in keys))
    head = ("- 独立复核（`foldseek easy-search` all-vs-all，"
            f"{n_pairs} 个无序对）" if n_pairs is not None
            else "- 独立复核（`foldseek easy-search` all-vs-all）")
    return [head + ("：" + "；".join(parts) if parts else "") + "。"]


def _file_artifacts(report_root: Path, names: list[str]) -> dict:
    out: dict[str, dict] = {}
    for name in names:
        p = report_root / name
        out[name] = {"path": str(p), "exists": p.is_file()}
    return out


# --------------------------------------------------------------------------- #
# 报表
# --------------------------------------------------------------------------- #
def report(csv_path: Path, tm_sens: list[float], cluster_root: Path,
           report_root: Path, plan: dict) -> int:
    df = attach_manifest(load_csv(csv_path), plan)
    expected = int(plan["expected_designs"])
    mode = mode_label(plan)
    arm = arm_label(plan)
    tag = tag_label(plan)
    group = str(plan.get("group") or mode)
    framework = str(plan.get("framework") or "")
    coi = str(plan.get("chain_of_interest", "H_1"))
    threads = int(plan["foldseek"]["threads"])
    timeout = float(plan["foldseek"].get("timeout_seconds", 3600))
    tm_primary = float(plan["foldseek"]["primary_tm_threshold"])
    plan_thresholds = [float(x) for x in plan["foldseek"]["sensitivity_tm_thresholds"]]
    exploratory_thresholds = [float(x) for x in
                              plan["foldseek"].get("exploratory_tm_thresholds", [])]
    overrides = overrides_dict(plan)
    oracle = overrides.get("metrics/refolding_oracles", "af3")
    budget = plan.get("budget") or {}
    gpus = [int(g) for g in plan.get("gpus", [])]
    gen_njobs = int(plan.get("gen_njobs", 0) or 0)
    plan_path = str(plan.get("_plan_path") or DEFAULT_PLAN)
    cdr_cols = [c for c in df.columns if c.startswith("cdr_torsion_naturalness.")]

    report_root.mkdir(parents=True, exist_ok=True)
    rel = eval_paths.relative(report_root)
    pairwise_path = report_root / "foldseek_pairwise_tm.json"
    pairwise = None
    if pairwise_path.is_file():
        try:
            pairwise = json.loads(pairwise_path.read_text(encoding="utf-8"))
        except Exception as exc:  # noqa: BLE001
            print(f"WARN: {pairwise_path} 解析失败，忽略 pairwise 证据：{exc}", file=sys.stderr)
    else:
        print(f"INFO: 未发现可选文件 {pairwise_path}（pairwise 证据留空）")

    # --- 1. 宽表 -------------------------------------------------------------
    wide = report_root / "per_design_wide.csv"
    df.to_csv(wide, index=False)
    print(f"OK  per_design_wide={wide}  rows={len(df)}")

    # --- 1b. 缺失设计清单（missing 不当 0、不当失败） ---------------------------
    if "designed_structure_path" in df.columns:
        missing_n = write_missing(csv_path.parent, report_root / "missing_designs.tsv", plan,
                                  source_csv=csv_path, df=df)
    else:
        print("WARN: 主表缺 designed_structure_path，跳过 missing_designs.tsv",
              file=sys.stderr)
        missing_n = -1
    failing = write_failing(df, report_root)
    usage = compute_usage(plan, metrics_dir=eval_paths.metrics_dir(plan))

    # manifest 关联核对（用于 completeness；缺失时降级为 warn）
    manifest = load_manifest(plan, required=False)
    n_manifest = len(manifest) if manifest is not None else None
    n_matched = None
    n_unmatched = None
    n_manifest_missing = None
    manifest_set_equal = None
    stem_mismatch = None
    gr_unique = gr_contiguous = did_unique = None
    manifest_arm_column_present = None
    manifest_arm_all_matches = None
    manifest_mode_all_matches = None
    manifest_framework_all_matches = None
    manifest_arm_values = None
    observed_ids: set[str] = set()
    if "example_id" in df.columns:
        observed_ids = set(df["example_id"].astype(str).map(example_id_stem))
    if manifest is not None:
        manifest_ids = set(manifest["link_name"].astype(str).map(manifest_stem))
        manifest_set_equal = bool(manifest_ids == observed_ids)
        if "designed_structure_path" in df.columns:
            idxs = match_manifest(df["designed_structure_path"], manifest)
            covered = {int(i) for i in idxs.tolist() if i >= 0}
            n_matched = int(idxs.ge(0).sum())
            n_unmatched = int(idxs.lt(0).sum())
            n_manifest_missing = int(len(manifest) - len(covered))
            stem_mismatch = 0
            if "example_id" in df.columns:
                for eid, idx in zip(df["example_id"].astype(str), idxs.tolist()):
                    if idx >= 0 and example_id_stem(eid) != manifest_stem(
                            str(manifest.at[idx, "link_name"])):
                        stem_mismatch += 1
        gr = pd.to_numeric(manifest["global_rep"], errors="coerce")
        gr_unique = bool(gr.notna().all() and gr.is_unique)
        gr_contiguous = bool(gr_unique and sorted(gr.astype(int).tolist())
                             == list(range(len(manifest))))
        did_unique = bool(manifest["design_id"].is_unique)
        manifest_arm_column_present = bool("arm" in manifest.columns)
        for col, expected_val in (("mode", mode), ("framework", framework), ("arm", arm)):
            vals = manifest[col].astype(str) if col in manifest.columns else None
            matches = (bool(vals.eq(expected_val).all())
                       if vals is not None and expected_val else None)
            if col == "mode":
                manifest_mode_all_matches = matches
            elif col == "framework":
                manifest_framework_all_matches = matches
            else:
                manifest_arm_all_matches = matches
                if vals is not None:
                    manifest_arm_values = sorted(vals.unique().tolist())

    # --- 2. 通过率（三态，双分母） -------------------------------------------
    summary = {
        "generated_at": now(),
        "mode": mode,
        "arm": arm,
        "tag": tag,
        "framework": framework,
        "group": group,
        "plan": plan_path,
        "plan_version": plan.get("version"),
        "csv": str(csv_path),
        "criteria_set_id": plan["criteria_set_id"],
        "unique_set_id": plan["unique_set_id"],
        "expected_designs": expected,
        "scored_designs": int(len(df)),
        "missing_designs": int(expected - len(df)),
        "manifest_missing_designs": n_manifest_missing,
        "scored_unmatched_manifest": n_unmatched,
        "protocol": {
            "metrics_tags": plan["metrics_tags"],
            "refolding_oracle": oracle,
            "msa": "none (single-sequence)",
            "pre_oracle_filters": ("disabled" if any(
                str(o).startswith("~metrics/pre_oracle_filters")
                for o in plan["shared_overrides"]) else "per plan"),
            "inline_metrics": overrides.get("metrics/inline_metrics"),
            "cdr_torsion_columns_present": bool(cdr_cols),
            "shared_overrides": plan["shared_overrides"],
            "shared_flags": plan["shared_flags"],
            "note": ("与 3_small_generate_eval_p6000 / 4_expend_generate_p6000 同协议；"
                     "绝对置信度口径低于注入 MSA 的 pilot 管线"),
        },
        "criteria": {},
        "clusters": {},
        "pairwise_tm_evidence": pairwise,
        "failing_designs": failing,
        "compute_usage": usage,
    }
    for name, (pass_col, present_col, definition) in CRITERIA.items():
        entry = three_state(df, pass_col, expected)
        entry["definition"] = definition
        if present_col in df.columns:
            entry["all_metrics_present_rate"] = round(
                float(pd.to_numeric(df[present_col], errors="coerce").fillna(0).eq(1).mean()), 4)
        summary["criteria"][name] = entry

    # --- 3. 分层汇总（batch 维度，batch=seed_<S>） ----------------------------
    rows: list[dict] = []
    crit_names = list(CRITERIA.keys())
    if "batch" in df.columns:
        for batch, group_df in df.groupby("batch", dropna=False):
            entry: dict = {"batch": str(batch), "n": int(len(group_df))}
            for name, (pass_col, _present, _d) in CRITERIA.items():
                if pass_col in group_df.columns:
                    p = pd.to_numeric(group_df[pass_col], errors="coerce")
                    n_pass = int(p.eq(1.0).sum())
                    n_missing = int(p.isna().sum())
                else:
                    n_pass, n_missing = 0, len(group_df)
                n_fail = len(group_df) - n_pass - n_missing
                decided = n_pass + n_fail
                entry[f"{name}_pass"] = n_pass
                entry[f"{name}_fail"] = n_fail
                entry[f"{name}_missing"] = n_missing
                entry[f"{name}_pass_rate"] = round(n_pass / len(group_df), 4) if len(group_df) else None
                entry[f"{name}_pass_rate_decided"] = round(n_pass / decided, 4) if decided else None
            entry["distinct_clusters"] = int(group_df["foldseek_cluster_id"].nunique(dropna=True)) \
                if "foldseek_cluster_id" in group_df.columns else None
            rows.append(entry)
    per_batch_cols = ["batch", "n"] + [
        f"{name}_{suffix}" for name in crit_names
        for suffix in ("pass", "fail", "missing", "pass_rate", "pass_rate_decided")
    ] + ["distinct_clusters"]
    if rows:
        batch_df = pd.DataFrame(rows).sort_values("batch")
    else:
        batch_df = pd.DataFrame(columns=per_batch_cols)
        print("WARN: 无可用 batch 分组（manifest 未关联或缺少 batch 列）；per_batch_summary 仅表头",
              file=sys.stderr)
    batch_df.to_csv(report_root / "per_batch_summary.csv", index=False)
    print(f"OK  per_batch_summary={report_root / 'per_batch_summary.csv'}")

    # --- 4. 聚类：TM 主阈值 + 敏感性阈值 -------------------------------------
    n_primary: int | None = None
    primary_key = f"tm{tm_primary}"
    if "foldseek_cluster_id" in df.columns and df["foldseek_cluster_id"].notna().any():
        clusters_tsv(df, tm_primary,
                     report_root / f"foldseek_clusters_tm{tm_label(tm_primary)}.tsv", plan)
        sub = df[df["foldseek_cluster_id"].notna()]
        n_clusters_tm = int(sub["foldseek_cluster_id"].nunique())
        n_primary = n_clusters_tm
        entry = {
            "tm_threshold": tm_primary,
            "exploratory": False,
            "n_clusters": n_clusters_tm,
            "cluster_diversity": round(float(n_clusters_tm) / len(df), 4) if len(df) else None,
        }
        for name, (pass_col, _p, _d) in CRITERIA.items():
            if pass_col in sub.columns:
                passing = sub[pd.to_numeric(sub[pass_col], errors="coerce").eq(1.0)]
                n_pass_clusters = int(passing["foldseek_cluster_id"].nunique())
                entry[f"{name}_passing_clusters"] = n_pass_clusters
                # CLI 口径（per_task_metrics.csv 同源）：通过簇数 / 设计数
                entry[f"{name}_clustered_pass_rate"] = round(n_pass_clusters / len(sub), 4)
                # 家族级口径：通过簇数 / 总簇数（簇数=1 时恒为 1.0，仅作诊断）
                entry[f"{name}_passing_cluster_fraction"] = round(
                    n_pass_clusters / n_clusters_tm, 4)
                entry[f"{name}_passes"] = int(len(passing))
        summary["clusters"][primary_key] = entry
    else:
        print("WARN: 主表无 foldseek_cluster_id，跳过主阈值聚类汇总", file=sys.stderr)

    for tm in tm_sens:
        print(f"[report] 复算 TM={tm:g} …")
        try:
            reclustered = recluster(df, tm, threads, timeout)
        except Exception as exc:  # noqa: BLE001 - 单一阈值失败不能拖垮整份报表
            print(f"WARN: TM={tm:g} 复算失败：{exc}", file=sys.stderr)
            continue
        out_dir = cluster_root / f"tm{tm:g}"
        out_dir.mkdir(parents=True, exist_ok=True)
        reclustered.to_csv(out_dir / f"per_example_metrics_tm{tm:g}.csv", index=False)
        clusters_tsv(reclustered, tm, out_dir / f"clusters_tm{tm_label(tm)}.tsv", plan)
        clusters_tsv(reclustered, tm,
                     report_root / f"foldseek_clusters_tm{tm_label(tm)}.tsv", plan)
        sub = reclustered[reclustered["foldseek_cluster_id"].notna()]
        n_clusters_tm = int(sub["foldseek_cluster_id"].nunique())
        entry = {"tm_threshold": tm, "n_clusters": n_clusters_tm,
                 "exploratory": tm not in {tm_primary, *plan_thresholds},
                 "cluster_diversity": round(float(n_clusters_tm) / len(reclustered), 4)
                 if len(reclustered) else None}
        for name, (pass_col, _p, _d) in CRITERIA.items():
            if pass_col in sub.columns and len(sub):
                passing = sub[pd.to_numeric(sub[pass_col], errors="coerce").eq(1.0)]
                n_pass_clusters = int(passing["foldseek_cluster_id"].nunique())
                entry[f"{name}_passing_clusters"] = n_pass_clusters
                entry[f"{name}_clustered_pass_rate"] = round(n_pass_clusters / len(sub), 4)
                entry[f"{name}_passing_cluster_fraction"] = round(
                    n_pass_clusters / n_clusters_tm, 4)
                entry[f"{name}_passes"] = int(len(passing))
        summary["clusters"][f"tm{tm:g}"] = entry

    (report_root / "pass_rate_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"OK  pass_rate_summary={report_root / 'pass_rate_summary.json'}")

    # --- 5. unique_v2 提案（不改账本） ---------------------------------------
    n_primary = summary["clusters"].get(primary_key, {}).get("n_clusters", n_primary)
    tm_all = sorted({tm_primary, *plan_thresholds, *exploratory_thresholds})
    tm_labels = sorted({tm_label(t) for t in tm_all}, key=float)
    fs_version = plan["foldseek"].get("version_pin")
    proposal = {
        "id": "unique_v2",
        "status": "PROPOSED_NOT_FROZEN",
        "parent": "unique_v1",
        "proposed_at": now(),
        "mode": mode,
        "arm": arm,
        "framework": framework,
        "supersedes_gap": (f"unique_v1 未包含结构聚类层；本提案以 FoldSeek {fs_version} "
                           "补充 L2 结构簇层（描述性簇号，不声称结构唯一）"),
        "level": {
            "name": "L2_structure_cluster",
            "method": "foldseek easy-cluster",
            "tool_version": fs_version,
            "exec": plan["foldseek"]["exec"],
            "alignment_type": plan["foldseek"]["alignment_type"],
            "cov_mode": plan["foldseek"]["cov_mode"],
            "tmscore_threshold_primary": plan["foldseek"]["primary_tm_threshold"],
            "tmscore_thresholds_sensitivity": plan["foldseek"]["sensitivity_tm_thresholds"],
            "tmscore_thresholds_exploratory": exploratory_thresholds,
            "tmscore_thresholds_all": tm_all,
            "observed_clusters_at_primary": n_primary,
            "observed_single_family": n_primary == 1,
            "scope": f"designed chain only (chain_of_interest={coi}, VHH)；不含 CD3 靶链",
            "designs": int(len(df)),
        },
        "representative_rule": ("簇内最低 oracle_ppi.min_ipae_coi → 最低 "
                                "refolded_target_aligned_binder_rmsd.rmsd → 最小 global_rep"),
        "artifact_contract": (f"{rel}/foldseek_clusters_tm{{{','.join(tm_labels)}}}.tsv"
                              "（design_id, global_rep, example_id, batch, sequence_sha256, "
                              "foldseek_cluster_id, is_representative, 关键指标, 判决）"),
        "prohibitions": [
            "不得原地修改 unique_v1.json；本文件仅为提案",
            "未冻结前不得声称 unique passers 或结构唯一数",
            "阈值/工具版本变更须新增版本，不得原地改",
            "跨 mode 的结构关系须由 scripts/mode_compare.py 的统一链池单独计算，不得直接比较本 mode 簇号",
        ],
    }
    (report_root / "unique_v2_proposal.json").write_text(
        json.dumps(proposal, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"OK  unique_v2_proposal={report_root / 'unique_v2_proposal.json'}")

    # --- 6. provenance -------------------------------------------------------
    resolved = report_root / "resolved_evaluate.yaml"
    fs = plan["foldseek"]
    fs_exec = str(fs.get("exec", ""))
    fs_real = Path(os.path.realpath(fs_exec)) if fs_exec else None
    fs_version_actual = _foldseek_version(fs_exec)
    smoke_timing = None
    smoke_path = report_root / "smoke_timing.json"
    if smoke_path.is_file():
        try:
            smoke_timing = json.loads(smoke_path.read_text(encoding="utf-8"))
        except Exception as exc:  # noqa: BLE001
            print(f"WARN: {smoke_path} 解析失败，忽略 smoke_timing：{exc}", file=sys.stderr)
    cap = budget.get("gpu_hours_cap")
    usage_pct = (round(100.0 * usage["gpu_hours_total"] / float(cap), 2)
                 if cap not in (None, "") else None)
    commands = command_manifest(plan, report_root=report_root, cluster_root=cluster_root,
                                metrics_dir=eval_paths.metrics_dir(plan), tm_sens=tm_sens)
    provenance = {
        "generated_at": now(),
        "stage": plan.get("stage"),
        "plan": plan_path,
        "plan_sha256": sha256_or_none(Path(plan_path)),
        "mode": mode,
        "arm": arm,
        "tag": tag,
        "framework": framework,
        "group": group,
        "expected_designs": expected,
        "scope": f"mode={mode} / arm={arm or '-'} / framework={framework}",
        "resolved_config_sha256": sha256_or_none(resolved),
        "inputs_manifest": str(eval_paths.farm_manifest(plan)),
        "inputs_manifest_sha256": sha256_or_none(eval_paths.farm_manifest(plan)),
        "inputs_manifest_rows": n_manifest,
        "inputs_manifest_arm": {"column_present": manifest_arm_column_present,
                                "values": manifest_arm_values,
                                "matches_expected": manifest_arm_all_matches},
        "metrics_tags": plan["metrics_tags"],
        "shared_overrides": plan["shared_overrides"],
        "shared_flags": plan["shared_flags"],
        "gen_njobs": gen_njobs,
        "gpus": gpus,
        "metrics_dir": str(eval_paths.metrics_dir(plan)),
        "cluster_root": str(cluster_root),
        "report_root": str(report_root),
        "foldseek": {
            "exec": fs_exec,
            "version": fs_version_actual,
            "version_pin": fs.get("version_pin"),
            "version_matches_pin": bool(fs_version_actual and fs.get("version_pin")
                                        and str(fs.get("version_pin")) in fs_version_actual),
            "sha256": sha256_of(fs_real) if fs_real is not None and fs_real.is_file() else None,
            "threads": threads,
            "alignment_type": fs.get("alignment_type"),
            "cov_mode": fs.get("cov_mode"),
            "primary_tm_threshold": tm_primary,
            "tm_thresholds": tm_all,
            "sensitivity_tm_thresholds": plan_thresholds,
            "exploratory_tm_thresholds": exploratory_thresholds,
            "timeout_seconds": fs.get("timeout_seconds"),
        },
        "af3": {
            "oracle": oracle,
            "oracles": [f"{oracle}_ppi", f"{oracle}_apo"],
            "image": os.environ.get("AF3_IMAGE"),
            "model_dir": os.environ.get("AF3_MODEL_DIR"),
            "jax_cache": os.environ.get("AF3_JAX_CACHE_DIR"),
            "env_file": "scripts/env_eval.sh",
        },
        "metric_baseline": {
            "inline_metrics": overrides.get("metrics/inline_metrics"),
            "cdr_torsion_naturalness_columns_present": bool(cdr_cols),
            "cdr_torsion_naturalness_columns": cdr_cols,
            "note": ("all_inline_metrics：本机未安装 CDR torsion 参考数据，"
                     "无 cdr_torsion_naturalness.* 列" if overrides.get("metrics/inline_metrics")
                     == "all_inline_metrics" else None),
        },
        "rows": int(len(df)),
        "main_table": str(csv_path),
        "main_table_sha256": sha256_or_none(csv_path),
        "commands": commands,
        "compute": {**usage,
                    "gpu_hours_cap": cap,
                    "gpu_hours_used_pct": usage_pct,
                    "gpus": gpus,
                    "gen_njobs": gen_njobs,
                    "budget": budget,
                    "smoke": smoke_timing},
        "clusters": {"n_at_primary": n_primary, "single_family": n_primary == 1,
                     "by_threshold": {k: v["n_clusters"] for k, v in summary["clusters"].items()}},
        "pairwise_tm_evidence": (str(pairwise_path) if pairwise is not None else None),
    }
    (report_root / "provenance.json").write_text(
        json.dumps(provenance, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"OK  provenance={report_root / 'provenance.json'}")

    # --- 7. Markdown 报告 ----------------------------------------------------
    mode_names = (eval_paths.mode_names(plan)
                  if (plan.get("modes") or plan.get("modes_order")) else [mode])
    all_pairs = (eval_paths.list_arms(plan)
                 if (plan.get("modes") or plan.get("modes_order")) else [])
    pair_labels = [f"{m}/{a}" if a else m for m, a in all_pairs]
    covered_scope = f"mode=`{mode}`" + (f" / arm=`{arm}`" if arm else "")
    title_scope = (f"mode={mode} / arm={arm} / framework={framework}" if arm
                   else f"mode={mode} / framework={framework}")
    thresholds_text = "/".join(f"{t:g}" for t in sorted({tm_primary, *plan_thresholds}))
    lines = [f"# 阶段 5：事后评估与聚合报告（{title_scope}）", ""]
    lines += [
        f"- 模式：`{mode}`" + (f"；arm：`{arm}`" if arm else "")
        + f"；框架：`{framework}`；判据集：`{plan['criteria_set_id']}`；"
        f"唯一性：`{plan['unique_set_id']}`（提案，未冻结）",
        f"- 预期设计 {expected}，实际评出 {len(df)}，缺失 {int(expected - len(df))}",
        f"- 协议：AF3（`{oracle}_ppi` + `{oracle}_apo`）、单序列（无 MSA）、pre_oracle_filters 关闭",
        f"- 计算：`gen_njobs={gen_njobs}` 个分片，GPU 列表 `{gpus}`（共 {len(gpus)} 张）"
        + (f"；本报告仅覆盖 {covered_scope}，全计划 {len(mode_names)} 个 mode、"
           f"{len(pair_labels)} 个 arm（{', '.join(pair_labels)}），各 arm 顺序执行"
           if len(pair_labels) > 1 else f"；本报告仅覆盖 {covered_scope}"),
        f"- 主表：`{csv_path}`",
    ]
    mode_reports = eval_paths.mode_report_root(plan)
    if (mode_reports / "mode_comparison.md").is_file():
        lines.append(f"- 跨 mode 对比（可选）：`{eval_paths.relative(mode_reports)}/"
                     "mode_comparison.{csv,md,json}`")
    lines.append("")

    lines += ["## 通过率（三态，双分母）", "",
              "| 判据 | 通过 | 未通过 | 缺失 | pass/(pass+fail) | pass/预期 |",
              "|---|---|---|---|---|---|"]
    for name, entry in summary["criteria"].items():
        lines.append(f"| {name} | {entry['pass']} | {entry['fail']} | {entry['missing']} "
                     f"| {entry['rate_of_decided']} | {entry['rate_of_expected']} |")
    lines += ["", "> 缺失指标既不算通过也不算失败；两个分母都给出，避免分母漂移。", ""]

    lines += ["## FoldSeek 结构聚类（designed chain = "
              f"{coi}，不含靶链）", ""]
    cluster_header = ["TM", "簇数", "cluster_diversity"] + [
        x for name in crit_names for x in
        (f"{name} 通过", f"{name} 通过簇", f"{name} 通过簇/n", f"{name} 通过簇/总簇")
    ]
    lines += ["| " + " | ".join(cluster_header) + " |",
              "|---" * len(cluster_header) + "|"]
    for _key, entry in summary["clusters"].items():
        tm_tag = " （探索档）" if entry.get("exploratory") else ""
        cols = [f"{entry['tm_threshold']:g}{tm_tag}", str(entry["n_clusters"]),
                str(entry.get("cluster_diversity", "-"))]
        for name in crit_names:
            cols += [str(entry.get(f"{name}_passes", "-")),
                     str(entry.get(f"{name}_passing_clusters", "-")),
                     str(entry.get(f"{name}_clustered_pass_rate", "-")),
                     str(entry.get(f"{name}_passing_cluster_fraction", "-"))]
        lines.append("| " + " | ".join(cols) + " |")
    lines += ["", "> `通过簇/n` = CLI 口径的 `clustered_pass_rate`（=`per_task_metrics.csv` 同名列）；"
                  "`通过簇/总簇` 是家族级小数。簇数 = 1 时后者恒为 1.0、前者退化为 "
                  f"pass/{len(df)}，两者都**不得**读作“家族级通过率 100%”；结构唯一性尚未冻结"
                  f"（`{rel}/unique_v2_proposal.json`）。", ""]

    # --- 结构家族判定（单一簇时最关键的结论） ---------------------------------
    lines += ["### 结构家族判定", ""]
    if n_primary == 1:
        lines.append(f"- 官方默认 **TM={tm_primary:g}** 下，{len(df)} 个设计只给出 **1 个簇**："
                     "本轮设计在结构上属**同一家族**。")
        lines.extend(_pairwise_bullets(pairwise))
        lines.append(f"- 因此 {thresholds_text} **均无可分辨差异**；这**不是** foldseek 失败"
                     "（`foldseek_cluster_id` 非空率 100%，簇数上限检查通过）。根因是 "
                     f"{len(df)} 个设计共享同一套 VHH 框架（`{framework}`），差异集中在 CDR，"
                     "故整体 TM 偏高。")
        tail = (f"，家族细分看探索档 `tm{exploratory_thresholds[-1]:g}`。"
                if exploratory_thresholds else "。")
        lines.append(f"- 由此，TM={tm_primary:g} 时家族级小数 `通过簇/总簇` 必然为 1.0"
                     "（单一家族只要含一个通过设计就是 1），CLI 的 `clustered_pass_rate` = "
                     f"1/{len(df)} = {1.0 / len(df):.4f}；两者都**不得**读作“家族级通过率 100%”，"
                     "结论以设计级三态为准" + tail)
    elif n_primary is None:
        lines.append("- 主表无 `foldseek_cluster_id`，聚类未完成（先跑 `run_evaluate.sh cluster`）。")
        lines.extend(_pairwise_bullets(pairwise))
    else:
        entry = summary["clusters"].get(primary_key, {})
        lines.append(f"- TM={tm_primary:g} 下簇数 {n_primary}"
                     f"（cluster_diversity={entry.get('cluster_diversity')}），聚类具有分辨力；"
                     f"结构唯一性尚未冻结（`{rel}/unique_v2_proposal.json`）。")
        lines.extend(_pairwise_bullets(pairwise))
    lines.append("")

    lines += ["## 分层（batch）", ""]
    batch_header = ["batch", "n"] + [
        x for name in crit_names for x in
        (f"{name} pass", "fail", "missing", "pass/(pass+fail)", "pass/n")
    ] + ["不同簇数"]
    lines += ["| " + " | ".join(batch_header) + " |",
              "|---" * len(batch_header) + "|"]
    for rec in sorted(rows, key=lambda r: str(r["batch"])):
        cols = [str(rec["batch"]), str(rec["n"])]
        for name in crit_names:
            cols += [str(rec.get(f"{name}_pass", "-")), str(rec.get(f"{name}_fail", "-")),
                     str(rec.get(f"{name}_missing", "-")),
                     str(rec.get(f"{name}_pass_rate_decided", "-")),
                     str(rec.get(f"{name}_pass_rate", "-"))]
        cols.append(str(rec.get("distinct_clusters", "-")))
        lines.append("| " + " | ".join(cols) + " |")
    if not rows:
        lines.append("| - | - |" + " - |" * (len(batch_header) - 2))
    lines += ["", "`pass/(pass+fail)` 为排除缺失后的分母；`pass/n` 为按预期分母。机读版："
              f"`{rel}/per_batch_summary.csv`。", ""]

    # --- 失败设计清单 -------------------------------------------------------
    lines += ["## 失败设计", "",
              f"任一判据 `pass==0` 的设计共 **{failing['n_failing']}** 个（missing 不计入），"
              f"逐条清单：`{rel}/failing_designs.tsv`。", ""]
    if "oracle_ppi.min_ipae_coi" in df.columns and len(df):
        worst = df.assign(_ipae=pd.to_numeric(df["oracle_ppi.min_ipae_coi"], errors="coerce")) \
                  .nlargest(5, "_ipae")
        lines += ["最差 5 例（`min_ipae_coi` 最大，即界面预测最不一致）：", "",
                  "| design_id | batch | min_ipae_coi | antibody.pass | ppi.pass |",
                  "|---|---|---|---|---|"]
        for _, r in worst.iterrows():
            lines.append(f"| {r.get('design_id', '-')} | {r.get('batch', '-')} | "
                         f"{round(float(r['_ipae']), 3)} | {r.get('antibody.pass', '-')} | "
                         f"{r.get('ppi.pass', '-')} |")
        lines.append("")

    # --- 预算实耗 -----------------------------------------------------------
    cap_txt = (f"（上限 `gpu_hours_cap = {cap}`，占比 {usage_pct:.1f}%）"
               if cap not in (None, "") and usage_pct is not None
               else "（plan 未设置 gpu_hours_cap）")
    usage_scope_line = (f"- 模式：`{mode}`" + (f"；arm：`{arm}`" if arm else "")
                        + f"；分片：`gen_njobs={gen_njobs}`；GPU 编号：{gpus}"
                        f"（共 {len(gpus)} 张，使用 {min(gen_njobs, len(gpus))} 张）")
    lines += ["## 预算实耗", "",
              f"- 累计 GPU 时间：**{usage['gpu_hours_total']} GPU-h**{cap_txt}",
              usage_scope_line,
              f"- 实耗来源：`{usage.get('source')}`"
              + (f"（status 文件 {len(usage.get('status_files', []))} 个）"
                 if usage.get("status_files") else ""),
              "", "| job | GPU | 设计数 | 退出码 | 墙钟 (s) | GPU-h |",
              "|---|---|---|---|---|---|"]
    for rec in usage["per_job"]:
        gpu_txt = "-" if rec.get("gpu") in (None, "") else str(rec.get("gpu"))
        rows_txt = "-" if rec.get("rows") is None else str(rec.get("rows"))
        exit_txt = "-" if rec.get("exit_code") is None else str(rec.get("exit_code"))
        lines.append(f"| {rec.get('job', '-')} | {gpu_txt} | {rows_txt} | {exit_txt} | "
                     f"{float(rec.get('elapsed_seconds') or 0):.0f} | "
                     f"{rec.get('gpu_hours', '-')} |")
    if usage["per_job"]:
        lines.append(f"| **合计** | - | **"
                     f"{sum(int(r.get('rows') or 0) for r in usage['per_job'])}** | - | "
                     f"**{usage['gpu_seconds_total']:.0f}** | **{usage['gpu_hours_total']}** |")
    else:
        lines.append("| - | - | - | - | - | （无 run_status 记录） |")
    lines.append("")

    inline_note = ""
    if overrides.get("metrics/inline_metrics") == "all_inline_metrics":
        inline_note = (f" 本机采用 `all_inline_metrics`，**无 `cdr_torsion_naturalness.*` 列**"
                       "（CDR torsion 参考数据未安装）。")
    lines += ["## 口径与限制", "",
              "1. 单序列重折叠（不注入 MSA），与生成阶段策略一致；绝对置信度低于注入 MSA 的 "
              "pilot 管线，排序与相对比较不受影响。",
              "2. 聚类作用域是 designed chain（VHH），靶链 CD3 未参与聚类。",
              "3. 账本未写入：本目录只产出可注册 artifact，由协调者冻结并注册。",
              "4. 指标基线由 plan 的 `shared_overrides` 决定："
              f"`{'`、`'.join(str(o) for o in plan['shared_overrides'])}`。{inline_note}",
              f"5. 本报告仅覆盖 {covered_scope}（framework=`{framework}`）；跨 mode/arm 对比由 "
              "`scripts/mode_compare.py` 单独产出（统一链池），不依赖本文件。",
              "6. 每个候选 arm 是独立评估单元（不合并不同候选）：本目录仅含本 arm 设计；"
              "跨 arm / 跨 mode 的结构关系不得直接比较本 arm 簇号。", ""]
    report_md = report_root / "evaluation_report.md"
    report_md.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"OK  evaluation_report={report_md}")

    # --- 8. completeness.json（验收快照，最后写以便记录 artifact 存在性） ------
    chains_present = None
    if "output_base_dir" in df.columns and len(df):
        vals = df["output_base_dir"].dropna()
        if len(vals):
            chains_present = (Path(str(vals.iloc[0])) / "foldseek_input_chains").is_dir()
    gates = {
        "rows_equals_expected": bool(len(df) == expected),
        "manifest_set_equal": manifest_set_equal,
        "n_manifest": n_manifest,
        "manifest_rows_equals_expected": (bool(n_manifest == expected)
                                          if n_manifest is not None else None),
        "manifest_missing_designs": n_manifest_missing,
        "missing_designs_file_rows": (missing_n if missing_n >= 0 else None),
        "scored_rows_matched_to_manifest": n_matched,
        "scored_rows_unmatched": n_unmatched,
        "all_scored_rows_matched": (bool(n_unmatched == 0) if n_unmatched is not None else None),
        "example_id_stems_match_manifest": (bool(stem_mismatch == 0)
                                            if stem_mismatch is not None else None),
        "manifest_global_rep_unique": gr_unique,
        "manifest_global_rep_0_to_n_minus_1": gr_contiguous,
        "manifest_design_id_unique": did_unique,
        "manifest_arm_column_present": manifest_arm_column_present,
        "manifest_arm_all_matches": manifest_arm_all_matches,
        "manifest_mode_all_matches": manifest_mode_all_matches,
        "manifest_framework_all_matches": manifest_framework_all_matches,
        "example_id_unique": (bool(df["example_id"].is_unique)
                              if "example_id" in df.columns else None),
        "chain_of_interest_expected": coi,
        "chain_of_interest_all_H_1": (
            bool(df["chain_of_interest"].astype(str).eq("H_1").all())
            if "chain_of_interest" in df.columns else None),
        "chain_of_interest_all_matches": (
            bool(df["chain_of_interest"].astype(str).eq(coi).all())
            if "chain_of_interest" in df.columns else None),
        "key_metrics_nonnull_rate": {
            c: round(float(pd.to_numeric(df[c], errors="coerce").notna().mean()), 4)
            for c in KEY_METRICS if c in df.columns},
        "all_metrics_present_rate": {
            name: round(float(pd.to_numeric(df[present], errors="coerce")
                              .fillna(0).eq(1).mean()), 4)
            for name, (_p, present, _d) in CRITERIA.items() if present in df.columns},
        "foldseek_cluster_id_nonnull": (round(float(df["foldseek_cluster_id"].notna().mean()), 4)
                                        if "foldseek_cluster_id" in df.columns else None),
        "clusters_at_primary": n_primary,
        "single_family": (n_primary == 1) if n_primary is not None else None,
        "foldseek_input_chains_present": chains_present,
    }
    cluster_artifacts = [f"foldseek_clusters_tm{tm_label(t)}.tsv"
                         for t in sorted({float(k[2:]) for k in summary["clusters"]})]
    artifact_names = ["per_design_wide.csv"] + \
        (["missing_designs.tsv"] if missing_n >= 0 else []) + \
        ["failing_designs.tsv", "per_batch_summary.csv", "pass_rate_summary.json"] + \
        cluster_artifacts + \
        ["unique_v2_proposal.json", "provenance.json", "evaluation_report.md"]
    artifacts = _file_artifacts(report_root, artifact_names)
    if (report_root / "expected_columns.txt").is_file():
        artifacts["expected_columns.txt"] = {
            "path": str(report_root / "expected_columns.txt"), "exists": True}
    if pairwise_path.is_file():
        artifacts["foldseek_pairwise_tm.json"] = {"path": str(pairwise_path), "exists": True}
    artifacts["completeness.json"] = {"path": str(report_root / "completeness.json"),
                                      "exists": True}

    completeness = {
        "generated_at": summary["generated_at"],
        "mode": mode,
        "arm": arm,
        "tag": tag,
        "framework": framework,
        "main_table": str(csv_path),
        "expected_designs": expected,
        "scored_designs": int(len(df)),
        "missing_designs": int(expected - len(df)),
        "manifest_missing_designs": n_manifest_missing,
        "missing_file": (str(report_root / "missing_designs.tsv")
                         if missing_n >= 0 else None),
        "columns": int(len(df.columns)),
        "gates": gates,
        "criteria": summary["criteria"],
        "clusters": {k: {"n_clusters": v["n_clusters"],
                         "exploratory": v.get("exploratory", False),
                         "clustered_pass_rate": {n2: v.get(f"{n2}_clustered_pass_rate")
                                                 for n2 in CRITERIA},
                         "passing_cluster_fraction": {n2: v.get(f"{n2}_passing_cluster_fraction")
                                                      for n2 in CRITERIA}}
                     for k, v in summary["clusters"].items()},
        "failing_designs": failing,
        "compute_usage": usage,
        "artifacts": artifacts,
    }
    (report_root / "completeness.json").write_text(
        json.dumps(completeness, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"OK  completeness={report_root / 'completeness.json'}")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--plan", type=Path, default=DEFAULT_PLAN,
                        help="eval plan（默认 %(default)s）")
    parser.add_argument("--mode", default=None,
                        help="P12 / P123；多 mode plan 必填（单 mode plan 可省略）")
    parser.add_argument("--arm", default=None,
                        help="候选 arm（P12: seed_44_rep0；P123: seed_43_rep0 / seed_45_rep4）；"
                             "多 arm mode 必填")
    parser.add_argument("--audit", type=Path, help="待审计的 per_example_metrics.csv")
    parser.add_argument("--expected", type=int, default=None,
                        help="预期行数（默认取 plan expected_designs）")
    parser.add_argument("--require-cluster", action="store_true",
                        help="要求 foldseek_cluster_id 完整")
    parser.add_argument("--expected-columns-out", type=Path,
                        help="把列基线写到该文件")
    parser.add_argument("--json-out", type=Path, help="审计结果 JSON")
    parser.add_argument("--clusters-tsv", type=Path, help="从该 CSV 导出 design 粒度聚类表")
    parser.add_argument("--tm", type=float, default=None,
                        help="--clusters-tsv 的 TM 阈值（默认取 plan primary_tm_threshold）")
    parser.add_argument("--out", type=Path, help="--clusters-tsv 的输出路径")
    parser.add_argument("--report", type=Path, help="生成全量报表的 CSV")
    parser.add_argument("--missing-out", type=Path,
                        help="manifest 左连接，把未评出的设计写到该 TSV（与 --metrics-dir 配合）")
    parser.add_argument("--metrics-dir", type=Path, default=None,
                        help="--missing-out 的指标目录（默认由 plan 派生）")
    parser.add_argument("--tm-sensitivity", default=None,
                        help="逗号分隔，如 0.7,0.8；省略时默认取 plan sensitivity+exploratory")
    parser.add_argument("--cluster-root", type=Path, default=None,
                        help="聚类输出根（默认由 plan 派生）")
    parser.add_argument("--report-root", type=Path, default=None,
                        help="报告输出目录（默认由 plan 派生）")
    args = parser.parse_args()

    plan = load_active_plan(args.plan, args.mode, args.arm)
    mode = mode_label(plan)
    metrics_dir = args.metrics_dir or eval_paths.metrics_dir(plan)
    cluster_root = args.cluster_root or eval_paths.cluster_root(plan)
    report_root = args.report_root or eval_paths.report_root(plan)
    expected = args.expected if args.expected is not None else int(plan["expected_designs"])

    if args.audit:
        return audit(args.audit, expected, args.require_cluster,
                     args.expected_columns_out, args.json_out, plan)
    if args.clusters_tsv:
        if not args.out:
            die("--clusters-tsv 需要 --out")
        tm = args.tm if args.tm is not None else float(plan["foldseek"]["primary_tm_threshold"])
        clusters_tsv(load_csv(args.clusters_tsv), tm, args.out, plan)
        return 0
    if args.report:
        if args.tm_sensitivity is None:
            tm_sens = [float(t) for t in (*plan["foldseek"]["sensitivity_tm_thresholds"],
                                          *plan["foldseek"].get("exploratory_tm_thresholds", []))]
        else:
            tm_sens = [float(x) for x in args.tm_sensitivity.split(",") if x.strip()]
        return report(args.report, tm_sens, cluster_root, report_root, plan)
    if args.missing_out:
        n = write_missing(metrics_dir, args.missing_out, plan)
        return 0 if n == 0 else 2
    parser.print_help()
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
