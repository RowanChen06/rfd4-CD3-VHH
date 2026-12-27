#!/usr/bin/env python3
"""汇总 p6000 阶段 5 所有 arm 与跨模式对比结果，生成 reports/RESULTS_SUMMARY.{md,json}。

只读 artifact，可随时运行；缺失的 arm 会标记为 pending，不报错。
用法：
    python scripts/collect_results.py
    python scripts/collect_results.py --out reports/RESULTS_SUMMARY.md
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import eval_paths  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_PLAN = ROOT / "config" / "eval_plan_p6000.json"


def _json(path: Path) -> dict | None:
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except Exception:
        return None


def collect_arm(raw: dict, plan_path: Path, mode: str, arm: str) -> dict:
    plan = eval_paths.load_plan(plan_path, mode=mode, arm=arm)
    report_root = eval_paths.report_root(plan)
    out: dict = {
        "mode": mode, "framework": plan["framework"], "arm": arm,
        "report_root": str(report_root),
        "status": "pending",
    }
    comp = _json(report_root / "completeness.json")
    prs = _json(report_root / "pass_rate_summary.json")
    prov = _json(report_root / "provenance.json")
    fam = _json(report_root / "family_summary.json")
    if comp is None and prs is None:
        return out
    out["status"] = "done"
    if comp is not None:
        g = comp.get("gates", {})
        out.update({
            "expected": comp.get("expected_designs"),
            "scored": comp.get("scored_designs"),
            "missing": comp.get("missing_designs"),
            "columns": comp.get("columns"),
            "example_id_unique": g.get("example_id_unique"),
            "manifest_set_equal": g.get("manifest_set_equal"),
            "key_metrics_nonnull_rate": g.get("key_metrics_nonnull_rate"),
            "all_metrics_present_rate": g.get("all_metrics_present_rate"),
            "clusters_at_primary": g.get("clusters_at_primary"),
            "single_family": g.get("single_family"),
            "foldseek_cluster_id_nonnull": g.get("foldseek_cluster_id_nonnull"),
        })
    if prs is not None:
        out["criteria"] = {
            k: {kk: v.get(kk) for kk in ("pass", "fail", "missing",
                                         "rate_of_decided", "rate_of_expected")}
            for k, v in prs.get("criteria", {}).items()
        }
        out["clusters"] = {
            k: {kk: v.get(kk) for kk in ("n_clusters", "antibody_passes", "ppi_passes",
                                         "antibody_passing_clusters", "ppi_passing_clusters")}
            for k, v in prs.get("clusters", {}).items()
        }
        fam_sec = prs.get("families") or {}
        out["families"] = {k: fam_sec.get(k) for k in (
            "stable_family_count", "singleton_outlier_count", "top_families", "singleton_outliers")}
    if fam is not None:
        out["family_summary"] = {
            "stable_family_count": fam.get("stable_family_count"),
            "singleton_outlier_count": fam.get("singleton_outlier_count"),
            "gpu_hours_per_batch_est": fam.get("gpu_hours_per_batch_est"),
        }
    if prov is not None:
        c = prov.get("compute", {})
        out["compute"] = {k: c.get(k) for k in (
            "gpu_hours_total", "gpu_hours_cap", "gpus", "gen_njobs", "source", "scope")}
        out["af3"] = prov.get("af3")
        out["foldseek"] = prov.get("foldseek")
        out["plan_sha256"] = prov.get("plan_sha256")
    # top families table
    top = report_root / "top_families.tsv"
    if top.is_file():
        with top.open(newline="", encoding="utf-8") as fh:
            out["top_families_rows"] = list(csv.DictReader(fh, delimiter="\t"))
    return out


def collect_modes(raw: dict, plan_path: Path) -> dict:
    mroot = eval_paths.mode_report_root(raw)
    csv_path = mroot / "mode_comparison.csv"
    if not csv_path.is_file():
        return {"status": "pending"}
    with csv_path.open(newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    j = _json(mroot / "mode_comparison.json") or {}
    return {
        "status": "done",
        "csv": str(csv_path),
        "md": str(mroot / "mode_comparison.md"),
        "rows": rows,
        "verdicts": {r["mode"]: r.get("verdict") for r in rows if r.get("scope") == "mode"},
        "arm_verdicts": {r["arm"]: r.get("verdict") for r in rows if r.get("scope") == "arm"},
        "checks": j.get("checks"),
        "gpu_hours": j.get("gpu_hours"),
        "n_designs": j.get("n_designs"),
        "missing_by_mode": j.get("missing_by_mode"),
    }


def fmt_rate(v) -> str:
    try:
        return f"{float(v) * 100:.2f}%"
    except (TypeError, ValueError):
        return "-"


def render_md(result: dict) -> str:
    L: list[str] = ["# p6000 阶段 5 结果汇总", ""]
    L.append("> 由 `scripts/collect_results.py` 从 artifact 自动生成；只读统计，不重算指标。")
    L.append("")
    L.append("## 各候选 arm")
    L.append("")
    L.append("| mode | framework | arm | 状态 | scored/expected | missing | 列数 | antibody pass | ppi pass | TM0.5/0.95 簇数 | 稳定家族 | 记录 GPU-h |")
    L.append("|---|---|---|---|---|---|---|---|---|---|---|---|")
    for a in result["arms"]:
        if a["status"] != "done":
            L.append(f"| {a['mode']} | {a['framework']} | `{a['arm']}` | pending | - | - | - | - | - | - | - | - |")
            continue
        crit = a.get("criteria", {})
        cl = a.get("clusters", {})
        ab = crit.get("antibody", {})
        pp = crit.get("ppi", {})
        n05 = cl.get("tm0.5", {}).get("n_clusters")
        n95 = cl.get("tm0.95", {}).get("n_clusters")
        fams = (a.get("families") or {}).get("stable_family_count")
        gpu = (a.get("compute") or {}).get("gpu_hours_total")
        L.append(
            f"| {a['mode']} | {a['framework']} | `{a['arm']}` | done | "
            f"{a.get('scored')}/{a.get('expected')} | {a.get('missing')} | {a.get('columns')} | "
            f"{ab.get('pass')} ({fmt_rate(ab.get('rate_of_expected'))}) | "
            f"{pp.get('pass')} ({fmt_rate(pp.get('rate_of_expected'))}) | "
            f"{n05}/{n95} | {fams} | {gpu} |"
        )
    L.append("")
    L.append("### 关键列非空率 / 门禁")
    L.append("")
    for a in result["arms"]:
        if a["status"] != "done":
            continue
        gates_ok = all([
            a.get("rows_ok", True) if "rows_ok" in a else (a.get("scored") == a.get("expected")),
            bool(a.get("example_id_unique")), bool(a.get("manifest_set_equal")),
            all(v == 1.0 for v in (a.get("key_metrics_nonnull_rate") or {}).values()),
            all(v == 1.0 for v in (a.get("all_metrics_present_rate") or {}).values()),
        ])
        L.append(f"- `{a['mode']}/{a['arm']}`：门禁 {'PASS' if gates_ok else 'CHECK'}；"
                 f"key nonnull={a.get('key_metrics_nonnull_rate')}；"
                 f"all_metrics_present={a.get('all_metrics_present_rate')}；"
                 f"foldseek_cluster_id_nonnull={a.get('foldseek_cluster_id_nonnull')}")
    L.append("")
    L.append("### 稳定家族（top_families.tsv 摘要）")
    L.append("")
    for a in result["arms"]:
        if a["status"] != "done":
            continue
        rows = a.get("top_families_rows") or []
        if not rows:
            L.append(f"- `{a['mode']}/{a['arm']}`：无稳定家族（top_families 为空）")
            continue
        L.append(f"- `{a['mode']}/{a['arm']}`：")
        for r in rows[:5]:
            L.append(
                f"  - rank {r.get('rank')} (TM={r.get('tm')}) cluster {r.get('cluster_id')}："
                f"members={r.get('n_members')}, passers={r.get('n_passers')}, "
                f"rep=`{r.get('representative_design_id')}`, "
                f"passer min_ipae={r.get('passer_min_ipae_mean')}±{r.get('passer_min_ipae_std')}, "
                f"rmsd={r.get('passer_rmsd_mean')}±{r.get('passer_rmsd_std')}"
            )
    L.append("")
    mc = result["modes"]
    L.append("## 跨模式/候选对比（reports/modes）")
    L.append("")
    if mc.get("status") != "done":
        L.append("- 尚未生成（待 3 个 arm 全部完成后运行 `run_evaluate.sh modes`）")
    else:
        L.append(f"- 文件：`{mc['csv']}`；`{mc['md']}`")
        L.append(f"- 设计总数：{mc.get('n_designs')}；缺失：{mc.get('missing_by_mode')}")
        L.append(f"- mode 判定：{mc.get('verdicts')}")
        L.append(f"- arm 判定：{mc.get('arm_verdicts')}")
        L.append("")
        L.append("| scope | mode | framework | arm | n_attempts | n_missing | gpu_hours_eval | af3dual pass | antibody pass | ppi pass | interface pass | clusters(TM.5) | stable(antibody) | verdict |")
        L.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
        for r in mc.get("rows", []):
            L.append(
                f"| {r.get('scope')} | {r.get('mode')} | {r.get('framework')} | {r.get('arm')} | "
                f"{r.get('n_attempts')} | {r.get('n_missing')} | {r.get('gpu_hours_eval')} | "
                f"{r.get('n_pass_af3dual')} | {r.get('n_pass_antibody')} | {r.get('n_pass_ppi')} | "
                f"{r.get('n_pass_interface')} | {r.get('n_clusters_all')} | "
                f"{r.get('n_stable_passer_clusters_antibody')} | {r.get('verdict')} |"
            )
    L.append("")
    return "\n".join(L) + "\n"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--plan", type=Path, default=DEFAULT_PLAN)
    ap.add_argument("--out", type=Path, default=None)
    args = ap.parse_args()
    raw = json.loads(args.plan.read_text(encoding="utf-8"))
    arms = []
    for m, a in eval_paths.list_arms(raw):
        arms.append(collect_arm(raw, args.plan, m, a))
    modes = collect_modes(raw, args.plan)
    result = {"plan": str(args.plan), "arms": arms, "modes": modes}
    out_md = args.out or (ROOT / "reports" / "RESULTS_SUMMARY.md")
    out_json = out_md.with_suffix(".json")
    out_md.parent.mkdir(parents=True, exist_ok=True)
    out_md.write_text(render_md(result), encoding="utf-8")
    out_json.write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"WROTE {out_md}")
    print(f"WROTE {out_json}")
    for a in arms:
        print(f"  {a['mode']}/{a['arm']}: {a['status']}")
    print(f"  modes: {modes['status']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
