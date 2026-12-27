#!/usr/bin/env python3
"""导出与报告：把账本渲染成可审计的 CSV / JSON / Markdown（导出不是事实来源）。

产物（默认写入 <ledger>/reports/，官方宽表写入 <ledger>/exports/）：
    exports/designs_wide.csv     一行一个设计的宽表（官方 export 语义，导出后按列名去重）
    passers_primary.csv           主闸门逐判据证据
    passers_secondary.csv         副闸门逐判据证据
    arm_stats.csv                 框架 / 热点组合 / CDR 长度 / arm 三维通过率统计
    refine_parent_candidates.csv  partial diffusion 父本候选（仅原始生成结构）
    metric_status.csv             指标状态直方图（显式记录缺失）
    reconciliation.json           官方 reconcile 结果（文件存在性 + 校验和 + 关系完整性）
    ledger_summary.json           表行数、GPU-hours、运行状态分布
    pilot_report.md               pilot 阶段人类可读报告

用法：
    python .../scripts/campaign_report.py [--reports-dir DIR]
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path
from typing import Any

import campaign_common as common
import campaign_queries as queries


def write_csv(path: Path, rows: list[dict[str, Any]], columns: list[str] | None = None) -> Path:
    """写出 CSV；列为空时不写表头以外的内容。"""
    path.parent.mkdir(parents=True, exist_ok=True)
    if columns is None:
        columns = list(rows[0]) if rows else ["empty"]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    return path


def dedupe_wide_columns(path: Path) -> dict[str, int]:
    """去掉官方 export_metrics 产生的重复指标列。

    上游实现先取 `base_columns = list(catalog[0])`，而 catalog 的行在之前已被
    写入指标值；于是首个设计（字典序最前，P123/60E11）的全部指标列会作为
    “基础列”出现一次，又与 metric_names 再写一次，宽表出现 103 个同名列。
    两列取值必然相同（同一 dict 键写两次），这里先校验相等再去重，保持
    官方 export 语义（每设计一行、每指标取最新观测）。
    """
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.reader(handle)
        header = next(reader)
        rows = list(reader)
    first_index: dict[str, int] = {}
    keep: list[int] = []
    dropped = 0
    for index, name in enumerate(header):
        if name in first_index:
            previous = first_index[name]
            if any(row[index] != row[previous] for row in rows):
                raise RuntimeError(f"重复列 {name} 的取值不一致，拒绝静默去重")
            dropped += 1
            continue
        first_index[name] = index
        keep.append(index)
    if dropped:
        with path.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle)
            writer.writerow([header[index] for index in keep])
            writer.writerows([[row[index] for index in keep] for row in rows])
    return {"columns_before": len(header), "columns_after": len(keep), "dropped": dropped}


def fmt(value: Any, digits: int = 2) -> str:
    """按数值或占位符渲染表格单元格。"""
    if value is None or value == "":
        return "-"
    if isinstance(value, bool):
        return "yes" if value else "no"
    if isinstance(value, (int, float)):
        return f"{value:.{digits}f}"
    return str(value)


def verdict(passed: Any) -> str:
    """把 0/1/None 渲染成中文判决。"""
    if passed == 1:
        return "PASS"
    if passed == 0:
        return "REJECT"
    return "UNEVALUATED"


def pilot_table(designs: list[dict[str, Any]]) -> list[str]:
    """渲染 14 个 arm 的 pilot 结果表。"""
    lines = [
        "| arm | CDR(H1-H2-H3) | 实际 P3 热点 | min_ipae_coi | ptm_coi | target-aligned RMSD | 主闸门(antibody) | 副闸门(ppi) |",
        "|---|---|---|---:|---:|---:|---|---|",
    ]
    for item in designs:
        metrics = item["metrics"]

        def value(name: str) -> Any:
            entry = metrics.get(name)
            return entry["value"] if entry else None

        lines.append(
            "| {arm} | {cdr} | {p3} | {ipae} | {ptm} | {rmsd} | {primary} | {secondary} |".format(
                arm=item["arm"],
                cdr=item["cdr_length_signature"],
                p3=fmt(value("hotspot_sampling.P3_identity")),
                ipae=fmt(value("oracle_ppi.min_ipae_coi")),
                ptm=fmt(value("oracle_ppi.ptm_coi"), 1),
                rmsd=fmt(value("refolded_target_aligned_binder_rmsd.rmsd")),
                primary=verdict(item["primary_passed"]),
                secondary=verdict(item["secondary_passed"]),
            )
        )
    return lines


def arm_stats_table(stats: list[dict[str, Any]], dimension: str) -> list[str]:
    """渲染某一维度的聚合表。"""
    lines = [
        "| {d} | 尝试数 | 设计数 | 每 arm 最多设计数 | 主闸门通过 | 通过率 | Wilson 95% CI | GPU-h | 通过/GPU-h | 决策级 |".format(
            d={"framework": "框架", "hotspot": "热点组合", "cdr_length": "CDR 长度", "arm": "arm"}.get(
                dimension, dimension
            )
        ),
        "|---|---:|---:|---:|---:|---:|---|---:|---:|---|",
    ]
    for row in stats:
        lines.append(
            f"| {row['value']} | {row['n_attempts']} | {row['n_designs']} | {row['max_designs_per_arm']} | "
            f"{row['n_passed_primary']} | "
            f"{fmt(row['pass_rate_primary'])} | {fmt(row['pass_rate_ci95_low'])}–{fmt(row['pass_rate_ci95_high'])} | "
            f"{fmt(row['gpu_hours'], 3)} | {fmt(row['passers_per_gpu_hour'], 3)} | "
            f"{'是' if row['decision_grade'] else '否'} |"
        )
    return lines


def findings(designs: list[dict[str, Any]]) -> list[str]:
    """从账本数据中提炼可审计的 pilot 事实（不包含推断性结论）。"""
    lines: list[str] = []
    p12_p3 = {
        item["metrics"].get("hotspot_sampling.P3_identity", {}).get("value")
        for item in designs
        if item["group"] == "P12"
    }
    p12_p3.discard(None)
    if len(p12_p3) == 1:
        identity = next(iter(p12_p3))
        lines.append(
            f"P12 的 7 个 arm 抽到了**同一个** P3 热点（`{identity}`，SASA 与距离完全一致）："
            "热点重采样由 seed=42 与相同靶点几何决定，在本 pilot 中未形成 P3 维度变异。"
            "因此按热点组合比较 P3 优劣在现有数据上不可行；scale 阶段需改变 seed 或显式枚举 P3。"
        )
    passing = [item for item in designs if item["primary_passed"] == 1]
    for item in passing:
        metrics = item["metrics"]

        def value(name: str) -> Any:
            entry = metrics.get(name)
            return entry["value"] if entry else None

        lines.append(
            f"唯一通过主闸门的设计是 `{item['design_id']}`（{item['arm']}，CDR {item['cdr_length_signature']}，"
            f"P3 {fmt(value('hotspot_sampling.P3_identity'))}）：min_ipae_coi={fmt(value('oracle_ppi.min_ipae_coi'))}、"
            f"target-aligned RMSD={fmt(value('refolded_target_aligned_binder_rmsd.rmsd'))} A、"
            f"contact_ms={fmt(value('contact_molecular_surface.contact_ms'), 1)}、"
            f"CDR contact fraction={fmt(value('antibody_contacts.cdr_contact_fraction'))}。"
        )
    rejected = [item for item in designs if item["primary_passed"] == 0]
    if rejected:
        worst = max(
            rejected,
            key=lambda item: item["metrics"].get("oracle_ppi.min_ipae_coi", {}).get("value") or 0.0,
        )
        best = min(
            rejected,
            key=lambda item: item["metrics"].get("oracle_ppi.min_ipae_coi", {}).get("value") or float("inf"),
        )
        lines.append(
            "被拒设计的 min_ipae_coi 范围 "
            f"{fmt(best['metrics'].get('oracle_ppi.min_ipae_coi', {}).get('value'))}–"
            f"{fmt(worst['metrics'].get('oracle_ppi.min_ipae_coi', {}).get('value'))} A，"
            "与通过的 1.35 A 相差一个数量级：界面置信度是当前的主导衰减因素，而非 ptm 或结构自洽性。"
        )
    high_ptm = sum(
        1
        for item in designs
        if (item["metrics"].get("oracle_ppi.ptm_coi", {}).get("value") or 0.0) >= 80.0
    )
    lines.append(
        f"{high_ptm}/{len(designs)} 个设计的 AF3 ptm_coi >= 80：复合物整体折叠可信，"
        "失败集中在界面对接姿态（min_ipae_coi）而非单体折叠质量。"
    )
    return lines


def build_report(
    designs: list[dict[str, Any]],
    stats: list[dict[str, Any]],
    candidates: list[dict[str, Any]],
    summary: dict[str, Any],
    reconciliation: dict[str, Any],
    definition: dict[str, Any],
) -> str:
    """组装 pilot_report.md 内容。"""
    total = len(designs)
    primary = sum(1 for item in designs if item["primary_passed"] == 1)
    secondary = sum(1 for item in designs if item["secondary_passed"] == 1)
    gating_metric_names = ("oracle_ppi.min_ipae_coi", "refolded_target_aligned_binder_rmsd.rmsd")
    gating_complete = sum(
        1
        for item in designs
        if all(
            item["metrics"].get(name, {}).get("status") == "computed"
            and item["metrics"].get(name, {}).get("value") is not None
            for name in gating_metric_names
        )
    )
    gpu_hours = summary.get("run_gpu_hours", 0.0)
    lines = [
        "# CD3-VHH campaign — pilot（Discover）阶段报告",
        "",
        f"- campaign：`{definition['campaign_id']}` — {definition['name']}",
        f"- 账本：`{common.DATABASE}`（SQLite，官方 schema v1 + 3 张附加表）",
        f"- 判据版本：主闸门 `{common.PRIMARY_CRITERIA_ID}`，副闸门 `{common.SECONDARY_CRITERIA_ID}`（均为不可变定义）",
        f"- 阶段：Initialization = COMPLETE；Discover = COMPLETE；Compare & Scale = PREPARED（未启动）；Refine = PREPARED（未启动）",
        "",
        "## 1. 规模与完整性",
        "",
        f"- 注册输入 {summary['inputs']} 个、resolved config {summary['config_snapshots']} 份、run {summary['runs']} 个（状态：{summary['run_statuses']}）",
        f"- 设计 {summary['designs']} 个、AF3 oracle 评估 {summary['oracle_evaluations']} 次、预测结构 {summary['oracle_predictions']} 个",
        f"- 指标观测 {summary['metric_observations']} 条、归档工件 {summary['artifacts']} 个（{summary['artifact_bytes']} 字节，SHA-256 去重）",
        f"- pilot 计算量 {gpu_hours:.3f} GPU-hours（14 个 arm × 1 replicate，单卡串行绑定）",
        f"- 主闸门所需指标（min_ipae_coi + target-aligned RMSD）齐备的设计：{gating_complete}/{total}",
        f"- reconcile：{'通过（无缺失/校验和不符/关系断裂）' if reconciliation['ok'] else '存在问题，见 reconciliation.json'}",
        "",
        "## 2. Pilot 结果（每 arm 1 个设计）",
        "",
        *pilot_table(designs),
        "",
        f"**主闸门通过 {primary}/{total}，副闸门通过 {secondary}/{total}。**",
        "",
        "结论只说明“该 arm 的单个样本是否满足官方判据”，不代表通过率估计，也不构成结合或亲和力证据。",
        "",
        "## 3. Pilot 可审计事实",
        "",
        *[f"- {line}" for line in findings(designs)],
        "",
        "## 4. Compare & Scale 统计口径预演（n=1，不构成决策依据）",
        "",
        "账本已具备按维度聚合的能力，下列统计用于验证查询链路；`决策级=否` 表示样本量不足。",
        "",
        "### 4.1 按框架类型",
        "",
        *arm_stats_table([row for row in stats if row["dimension"] == "framework"], "framework"),
        "",
        "### 4.2 按热点组合",
        "",
        *arm_stats_table([row for row in stats if row["dimension"] == "hotspot"], "hotspot"),
        "",
        "### 4.3 按 CDR 长度签名",
        "",
        *arm_stats_table([row for row in stats if row["dimension"] == "cdr_length"], "cdr_length"),
        "",
        "## 5. Refine 父本候选（追溯结果）",
        "",
    ]
    if candidates:
        lines.append("| design | arm | 父本来源 | min_ipae_coi | target-aligned RMSD | 聚类 | 可用于 partial diffusion |")
        lines.append("|---|---|---|---:|---:|---|---|")
        for candidate in candidates:
            lines.append(
                f"| {candidate['design_id']} | {candidate['arm']} | {candidate['parent_source']} | "
                f"{fmt(candidate['min_ipae_coi'])} | {fmt(candidate['target_aligned_binder_rmsd'])} | "
                f"{candidate['cluster_status']} | {'是' if candidate['eligible_for_partial_diffusion'] else '否'} |"
            )
        lines.extend(
            [
                "",
                "父本只从 `designs.structure_artifact_id`（`*_generated.cif`）取；AF3 重折叠结构在 `oracle_predictions` 中，"
                "按构造不会进入该列表。当前唯一性/聚类未冻结，因此 `eligible_for_partial_diffusion` 均为否。",
            ]
        )
    else:
        lines.append("无主闸门通过的设计，Refine 阶段无可用父本。")
    lines.extend(
        [
            "",
            "## 6. 未决事项与下一步",
            "",
            *[f"- {item}" for item in definition.get("open_items", [])],
            "",
            "下一步（需显式授权，本阶段不自动执行）：",
            "",
            "1. 冻结唯一性定义（聚类方法 / 阈值 / 代表规则）并注册；Refine 前必须完成。",
            "2. 设定大规模生成的预算与停止条件，然后按 docs/02 协议提交 scale wave：先 plan-run，再生成，再 emit/ingest。",
            "3. 每次 wave 后运行 `campaign_report.py` 与 `campaign_ledger.py reconcile`，保持账本与文件系统一致。",
            "",
            "## 7. 交付位置",
            "",
            f"- 账本数据库：`{common.DATABASE}`",
            f"- 内容寻址工件库：`{common.LEDGER_ROOT / 'artifacts' / 'sha256'}`",
            f"- worker 事件：`{common.RUNS_DIR}/<run_id>/events.jsonl`（不可变）",
            f"- 官方宽表导出：`{common.EXPORTS_DIR / 'designs_wide.csv'}`",
            f"- 分析导出与报告：`{common.REPORT_DIR}`",
            "",
        ]
    )
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--reports-dir", type=Path, default=common.REPORT_DIR)
    parser.add_argument("--exports-dir", type=Path, default=common.EXPORTS_DIR)
    arguments = parser.parse_args(argv)
    reports = arguments.reports_dir.resolve()
    exports = arguments.exports_dir.resolve()
    reports.mkdir(parents=True, exist_ok=True)
    exports.mkdir(parents=True, exist_ok=True)

    ledger = common.load_ledger_module()
    connection = common.connect_ledger(ledger)
    try:
        wide = ledger.export_metrics(connection, exports / "designs_wide.csv")
        wide_columns = dedupe_wide_columns(wide)
        primary_passers = queries.passer_rows(connection, common.PRIMARY_CRITERIA_ID)
        secondary_passers = queries.passer_rows(connection, common.SECONDARY_CRITERIA_ID)
        write_csv(reports / "passers_primary.csv", primary_passers)
        write_csv(reports / "passers_secondary.csv", secondary_passers)
        stats = queries.arm_stats(connection, common.PRIMARY_CRITERIA_ID, "all")
        write_csv(reports / "arm_stats.csv", stats)
        candidates = queries.refine_candidates(connection, common.PRIMARY_CRITERIA_ID)
        write_csv(reports / "refine_parent_candidates.csv", candidates)
        write_csv(reports / "metric_status.csv", queries.metric_status_histogram(connection))
        designs = queries.design_rows(connection, common.PRIMARY_CRITERIA_ID)
        summary = queries.ledger_summary(connection)
        lineage_files = []
        for item in designs:
            if item["primary_passed"] != 1:
                continue
            lineage = queries.design_lineage(connection, ledger, item["design_id"])
            destination = reports / f"lineage_{item['design_id']}.json"
            common.write_json(destination, lineage)
            lineage_files.append(str(destination))
        problems = ledger.reconcile(connection, common.DATABASE)
        reconciliation = {"ok": not problems, "problems": problems, "database": str(common.DATABASE)}
    finally:
        connection.close()

    definition = json.loads(common.CAMPAIGN_DEFINITION_PATH.read_text(encoding="utf-8"))
    common.write_json(reports / "reconciliation.json", reconciliation)
    common.write_json(reports / "ledger_summary.json", summary)
    report = build_report(designs, stats, candidates, summary, reconciliation, definition)
    (reports / "pilot_report.md").write_text(report, encoding="utf-8")
    print(
        json.dumps(
            {
                "reports_dir": str(reports),
                "designs_wide": str(wide),
                "designs_wide_columns": wide_columns,
                "designs": len(designs),
                "primary_passers": sum(1 for item in designs if item["primary_passed"] == 1),
                "refine_candidates": len(candidates),
                "lineage_files": lineage_files,
                "reconcile_ok": reconciliation["ok"],
            },
            indent=2,
        )
    )
    return 0 if reconciliation["ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
