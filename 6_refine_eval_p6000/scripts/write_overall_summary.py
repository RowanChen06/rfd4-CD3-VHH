#!/usr/bin/env python3
"""跨 arm 汇总：把每个自动发现的 ``<mode>/<framework>/<arm>`` 的阶段6结果汇总到
``6_refine_eval_p6000/reports/REFINE_RESULTS_SUMMARY_ALL.{md,json}``。

只读各 arm 已生成的 artifact（``compare_summary.json`` / ``offspring_vs_parent.csv`` /
``refined_keepers.tsv`` / ``parents.tsv`` / ``eval_audit.json``），不触发任何 GPU 任务。
不同 arm 的评估与判据仍然各自独立；本汇总仅用于横向浏览与检查。

动态臂：默认遍历自动发现的全部 arm；尚未完成（缺 compare_summary.json）的 arm 会
打印 WARN 并跳过；全部未完成时以非零退出。
每个 arm 按自己的 ``compare_summary.parent_filter`` 还原父本集，因此可同时汇总全量
arm 与只跑过部分父本的 arm；当前环境带了与某 arm 记录不一致的 ``CD3_REFINE_PARENTS``
时会报错。

用法：
    python3 scripts/write_overall_summary.py
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import refine_paths as rp


def _read_elapsed_hours(log_root: Path, patterns: list[str],
                        allowed: set[str] | None = None) -> float:
    total = 0.0
    seen: set[Path] = set()
    for pattern in patterns:
        for path in sorted(log_root.glob(pattern)):
            if path in seen:
                continue
            if allowed is not None and path.name not in allowed:
                continue
            seen.add(path)
            for row in rp.read_tsv(path, delimiter="\t"):
                total += rp.as_float(row.get("elapsed_seconds"), 0.0)
    return round(total / 3600.0, 3)


def _fmt(value, digits: int = 3) -> str:
    if value is None or value == "":
        return "—"
    try:
        return f"{float(value):.{digits}f}"
    except (TypeError, ValueError):
        return str(value)


def _eval_njobs(plan: dict, log_root: Path) -> int:
    state = log_root / "eval_gen_njobs.txt"
    if state.is_file():
        text = state.read_text(encoding="utf-8", errors="ignore").strip()
        if text.isdigit() and int(text) > 0:
            return int(text)
    return int(plan["evaluate"].get("gen_njobs", 1))


def collect_arm(plan: dict) -> dict | None:
    pp = rp.paths(plan, "prod")
    report = pp["REPORT"]
    summary_path = report / "compare_summary.json"
    if not summary_path.is_file():
        return None
    summary = rp.read_json(summary_path)
    keepers_path = report / "refined_keepers.tsv"
    keepers = rp.read_tsv(keepers_path, delimiter="\t") if keepers_path.is_file() else []
    parents = rp.summary_parent_rows(plan, summary, "prod")
    audit_path = report / plan["audit"]["json_out"]
    audit = rp.read_json(audit_path) if audit_path.is_file() else None
    gen_allowed = {f"{r['design_id']}__{f['tag']}.tsv"
                   for r in parents for f in rp.fractions(plan)}
    eval_allowed = {f"run_status_job{i}.tsv"
                    for i in range(_eval_njobs(plan, pp["LOG_ROOT"]))}
    gen_hours = _read_elapsed_hours(pp["LOG_ROOT"], ["run_status/*.tsv"], gen_allowed)
    eval_hours = _read_elapsed_hours(pp["LOG_ROOT"], ["run_status_job*.tsv"], eval_allowed)
    return {
        "arm": {"mode": plan["mode"], "framework": plan["framework"], "arm": plan["arm"],
                "arm_key": plan["arm_key"], "dataset_name": plan["dataset_name"]},
        "plan_sha256": rp.sha256_of(plan.get("_plan_path") or rp.plan_path_of()),
        "parent_filter": summary.get("parent_filter"),
        "n_parents": int(summary.get("n_parents", len(parents))),
        "n_children": int(summary["n_children"]),
        "keep_count": int(summary["keep_count"]),
        "keep_rate": float(summary["keep_rate"]),
        "keep_rate_of_decided": float(summary["keep_rate_of_decided"]),
        "criteria": summary["criteria"],
        "criteria_ids": summary["criteria_ids"],
        "by_fraction": summary["by_fraction"],
        "pass_flip_structurally_impossible": bool(summary.get("pass_flip_structurally_impossible")),
        "parents": [
            {k: r.get(k, "") for k in ("rank", "parent_id", "design_id", "global_rep",
                                       "base_min_ipae_coi", "base_rmsd", "base_ptm_coi",
                                       "base_antibody_pass", "base_ppi_pass")}
            for r in parents
        ],
        "top_keepers": [
            {k: r.get(k, "") for k in ("rank", "child_example_id", "parent_id", "ftag",
                                       "n_reasons", "keep_reasons", "d_ipae", "d_rmsd",
                                       "d_ptm")}
            for r in keepers[:5]
        ],
        "gen_gpu_hours": gen_hours,
        "eval_gpu_hours": eval_hours,
        "total_gpu_hours": round(gen_hours + eval_hours, 3),
        "audit": ({"pass": audit.get("pass"), "rows": audit.get("rows"),
                   "expected": audit.get("expected"), "columns": audit.get("columns"),
                   "fails": audit.get("fails", [])} if audit else None),
        "paths": {
            "report": rp.relative(report),
            "compare_summary": rp.relative(summary_path),
            "offspring_vs_parent": rp.relative(report / "offspring_vs_parent.csv"),
            "refined_keepers": rp.relative(keepers_path) if keepers_path.is_file() else "",
            "summary": rp.relative(report / "summary.md"),
        },
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--plan", type=Path, default=rp.DEFAULT_PLAN)
    parser.add_argument("--mode", default=None)
    parser.add_argument("--framework", default=None)
    parser.add_argument("--arm", default=None)
    args = parser.parse_args()

    plans = rp.iter_selected(args.plan, args.mode, args.framework, args.arm)
    results: list[dict] = []
    skipped: list[str] = []
    for plan in plans:
        item = collect_arm(plan)
        if item is None:
            skipped.append(plan["arm_key"])
            print(f"WARN: {plan['arm_key']} 尚未完成 compare（缺 reports/compare_summary.json），跳过",
                  file=sys.stderr)
            continue
        results.append(item)
    if not results:
        rp.die("没有任何已完成 compare 的 arm，无法生成跨 arm 汇总")

    rule_ids: list[str] = []
    for item in results:
        for rid in item.get("criteria_ids") or []:
            if rid not in rule_ids:
                rule_ids.append(rid)
    if not rule_ids:
        rule_ids = sorted({rid for item in results for rid in item["criteria"]})
    totals = {
        "arms": len(results),
        "arms_skipped": skipped,
        "n_parents": sum(r["n_parents"] for r in results),
        "n_children": sum(r["n_children"] for r in results),
        "keep_count": sum(r["keep_count"] for r in results),
        "gen_gpu_hours": round(sum(r["gen_gpu_hours"] for r in results), 3),
        "eval_gpu_hours": round(sum(r["eval_gpu_hours"] for r in results), 3),
        "total_gpu_hours": round(sum(r["total_gpu_hours"] for r in results), 3),
        "criteria": {rid: sum(int(r["criteria"].get(rid, 0)) for r in results)
                     for rid in rule_ids},
    }
    totals["keep_rate"] = round(totals["keep_count"] / max(1, totals["n_children"]), 4)

    payload = {
        "version": "refine_all_summary_v1",
        "plan": {"path": rp.relative(plan_path := (Path(args.plan) if args.plan else rp.DEFAULT_PLAN)),
                 "version": rp.raw_plan(args.plan)["version"],
                 "sha256": rp.sha256_of(plan_path)},
        "arms": results,
        "totals": totals,
    }
    top_reports = rp.REFINE_ROOT / "reports"
    top_reports.mkdir(parents=True, exist_ok=True)
    md_out = top_reports / "REFINE_RESULTS_SUMMARY_ALL.md"
    json_out = top_reports / "REFINE_RESULTS_SUMMARY_ALL.json"
    rp.write_json(json_out, payload)

    lines: list[str] = []
    add = lines.append
    add("# 阶段 6（p6000）跨 arm 结果总览")
    add("")
    add(f"> plan：`{rp.relative(plan_path)}`（{payload['plan']['version']}，"
        f"sha256=`{payload['plan']['sha256'][:16]}…`） · 已完成 arm：{len(results)}"
        + (f" · 未完成/跳过：{', '.join(skipped)}" if skipped else ""))
    add("")
    add("本文件只做横向浏览；不同 `mode/framework/arm` 的生成、评估与判据**各自独立**，"
        "不合并分母、不做跨 arm 的统计推断。")
    add("")
    add("## 1. 跨 arm 总表")
    add("")
    add("| mode | framework | arm | 父本 | 子代 | 保留 | 保留率 | "
        + " | ".join(f"`{rid}`" for rid in rule_ids)
        + " | GPU-h |")
    add("|---|---|---|---:|---:|---:|---:|" + "---:|" * len(rule_ids) + "---:|")
    for r in results:
        a = r["arm"]
        add(f"| `{a['mode']}` | `{a['framework']}` | `{a['arm']}` | {r['n_parents']} | "
            f"{r['n_children']} | {r['keep_count']} | {r['keep_rate']:.2%} | "
            + " | ".join(str(int(r["criteria"].get(rid, 0))) for rid in rule_ids)
            + f" | {r['total_gpu_hours']} |")
    add(f"| **合计** | — | — | {totals['n_parents']} | {totals['n_children']} | "
        f"{totals['keep_count']} | {totals['keep_rate']:.2%} | "
        + " | ".join(str(totals["criteria"][rid]) for rid in rule_ids)
        + f" | {totals['total_gpu_hours']} |")
    add("")
    add(f"GPU 小时合计：生成 {totals['gen_gpu_hours']} + 评估 {totals['eval_gpu_hours']} = "
        f"{totals['total_gpu_hours']}（记录值，来自各 arm `_logs/run_status*.tsv`）。")
    add("")
    add("## 2. 逐 arm 摘要")
    add("")
    for r in results:
        a = r["arm"]
        add(f"### {a['mode']} / {a['framework']} / {a['arm']}")
        add("")
        add(f"- 子代 {r['n_children']}（父本 {r['n_parents']}），保留 {r['keep_count']} "
            f"（{r['keep_rate']:.2%}，判定分母 {r['keep_rate_of_decided']:.2%}）")
        pf = r.get("parent_filter") if isinstance(r.get("parent_filter"), dict) else {}
        if pf.get("tokens"):
            add(f"- 父本过滤：`--parents {','.join(pf['tokens'])}`"
                f"（{r['n_parents']}/{pf.get('n_parents_in_pool', '?')} 个父本）")
        if r["audit"]:
            add(f"- 评估审计：pass=`{r['audit']['pass']}`，行数 {r['audit']['rows']}/"
                f"{r['audit']['expected']}，列数 {r['audit']['columns']}")
        add(f"- 产物：`{r['paths']['report']}/`（`summary.md`、`offspring_vs_parent.csv`、"
            f"`refined_keepers.tsv`、`compare_summary.json`）")
        add("")
        add("| 档位 | fraction | 步数 | 子代 | 保留 | 保留率 | median d_ipae | median d_rmsd | median d_ptm |")
        add("|---|---|---:|---:|---:|---:|---:|---:|---:|")
        for tag, stat in r["by_fraction"].items():
            add(f"| `{tag}` | {stat['fraction']} | {stat['steps']} | {stat['n']} | "
                f"{stat['keep']} | {stat['keep_rate']:.2%} | "
                f"{_fmt(stat['median_d_ipae'], 4)} | {_fmt(stat['median_d_rmsd'], 4)} | "
                f"{_fmt(stat['median_d_ptm'], 4)} |")
        add("")
        if r["top_keepers"]:
            add("| rank | child_example_id | parent_id | 档位 | n_reasons | keep_reasons | d_ipae | d_rmsd | d_ptm |")
            add("|---:|---|---|---|---:|---|---:|---:|---:|")
            for k in r["top_keepers"]:
                add(f"| {k['rank']} | `{k['child_example_id']}` | `{k['parent_id']}` | "
                    f"`{k['ftag']}` | {k['n_reasons']} | `{k['keep_reasons']}` | "
                    f"{_fmt(k['d_ipae'], 4)} | {_fmt(k['d_rmsd'], 4)} | {_fmt(k['d_ptm'], 4)} |")
        else:
            add("无 keeper。")
        add("")
        add("父本：")
        add("")
        add("| parent_id | design_id | global_rep | ipae | rmsd | ptm | antibody.pass | ppi.pass |")
        add("|---|---|---:|---:|---:|---:|---:|---:|")
        for p in r["parents"]:
            add(f"| `{p['parent_id']}` | `{p['design_id']}` | {p['global_rep']} | "
                f"{p['base_min_ipae_coi']} | {p['base_rmsd']} | {p['base_ptm_coi']} | "
                f"{p['base_antibody_pass']} | {p['base_ppi_pass']} |")
        add("")

    add("## 3. 口径提醒")
    add("")
    add("- 每个 arm 的父本选择、生成、AF3 评估、保留判据均由 `config/refine_plan_p6000.json` 统一规定；"
        "`mode`/`framework`/`arm` 为自动发现，新增目录无需改脚本。")
    add("- 跨 arm 合计仅作工作量与命中数浏览，不应当作合并后的通过率或家族级结论。")
    add("- 每个 arm 的详细口径、provenance 与复现命令见各自 `reports/summary.md`。")
    add("")

    md_out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"OK arms={len(results)} skipped={len(skipped)} → {rp.relative(md_out)}")
    print(f"   {rp.relative(json_out)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
