#!/usr/bin/env python3
"""账本追溯查询 CLI：Compare & Scale 的统计入口与 Refine 的父本筛选入口。

示例：
    python campaign_query.py summary
    python campaign_query.py arm-stats --dimension framework
    python campaign_query.py arm-stats --dimension hotspot --format csv
    python campaign_query.py passers --criteria cd3vhh-antibody-v1
    python campaign_query.py refine-parents            # 仅原始生成结构，排除 refold 衍生
    python campaign_query.py design design_P12_ADI-98218_rep01

输出仅为视图；任何结论必须能回到账本记录与归档工件的 SHA-256。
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


def render(rows: list[dict[str, Any]], output_format: str) -> str:
    """把行数据渲染成 table / csv / json。"""
    if output_format == "json":
        return json.dumps(rows, indent=2, ensure_ascii=False, default=str)
    if output_format == "csv":
        if not rows:
            return ""
        writer = csv.DictWriter(sys.stdout, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
        return ""
    if not rows:
        return "(无记录)"
    columns = list(rows[0])
    widths = {column: len(str(column)) for column in columns}
    for row in rows:
        for column in columns:
            widths[column] = max(widths[column], len(str(row.get(column, ""))))
    header = "  ".join(str(column).ljust(widths[column]) for column in columns)
    separator = "  ".join("-" * widths[column] for column in columns)
    lines = [header, separator]
    for row in rows:
        lines.append("  ".join(str(row.get(column, "")).ljust(widths[column]) for column in columns))
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command_name", required=True)

    command = commands.add_parser("summary", help="账本规模与完整性概览")
    command.add_argument("--format", default="json", choices=("json", "table"))

    command = commands.add_parser("arm-stats", help="按维度聚合尝试数与通过率")
    command.add_argument(
        "--dimension", default="all", choices=("all", "framework", "hotspot", "cdr_length", "arm")
    )
    command.add_argument("--criteria", default=common.PRIMARY_CRITERIA_ID)
    command.add_argument("--format", default="table", choices=("table", "csv", "json"))
    command.add_argument("--output", type=Path)

    command = commands.add_parser("passers", help="逐判据的通过/拒绝证据")
    command.add_argument("--criteria", default=common.PRIMARY_CRITERIA_ID)
    command.add_argument("--format", default="table", choices=("table", "csv", "json"))
    command.add_argument("--output", type=Path)

    command = commands.add_parser("refine-parents", help="partial diffusion 父本候选（排除 refold 衍生）")
    command.add_argument("--criteria", default=common.PRIMARY_CRITERIA_ID)
    command.add_argument("--require-cluster", action="store_true", help="只保留已分配聚类的父本")
    command.add_argument("--format", default="table", choices=("table", "csv", "json"))
    command.add_argument("--output", type=Path)

    command = commands.add_parser("design", help="单个设计的完整谱系")
    command.add_argument("design_id")

    arguments = parser.parse_args(argv)
    ledger = common.load_ledger_module()
    connection = common.connect_ledger(ledger)
    try:
        if arguments.command_name == "summary":
            payload: Any = queries.ledger_summary(connection)
            if arguments.format == "json":
                print(json.dumps(payload, indent=2, ensure_ascii=False))
            else:
                print(render([{"table": key, "rows": value} for key, value in payload.items()], "table"))
        elif arguments.command_name == "design":
            payload = queries.design_lineage(connection, ledger, arguments.design_id)
            print(json.dumps(payload, indent=2, ensure_ascii=False, sort_keys=True, default=str))
        else:
            if arguments.command_name == "arm-stats":
                rows = queries.arm_stats(connection, arguments.criteria, arguments.dimension)
            elif arguments.command_name == "passers":
                rows = queries.passer_rows(connection, arguments.criteria)
            else:
                rows = queries.refine_candidates(connection, arguments.criteria)
                if arguments.require_cluster:
                    rows = [row for row in rows if row["cluster_id"]]
            if arguments.output:
                arguments.output.parent.mkdir(parents=True, exist_ok=True)
                if arguments.format == "json":
                    arguments.output.write_text(
                        json.dumps(rows, indent=2, ensure_ascii=False, default=str) + "\n", encoding="utf-8"
                    )
                else:
                    with arguments.output.open("w", newline="", encoding="utf-8") as handle:
                        writer = csv.DictWriter(handle, fieldnames=list(rows[0]) if rows else ["empty"])
                        writer.writeheader()
                        writer.writerows(rows)
                print(json.dumps({"output": str(arguments.output), "rows": len(rows)}, indent=2))
            else:
                print(render(rows, arguments.format))
    finally:
        connection.close()
    return 0


if __name__ == "__main__":
    sys.exit(main())
