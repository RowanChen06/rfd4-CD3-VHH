#!/usr/bin/env python3
"""阶段 3（Scale）：把单个 scale 批次的规范布局产物转成不可变账本事件。

与阶段 2 的 campaign_emit_events.py 的区别：
    * 不依赖 per_example_metrics.csv（scale 批次以 `~metrics` 关闭内联指标）；
    * 设计身份来自批次产物 design_index.tsv（example_id/global_rep/seed/链/哈希）；
    * 每批固定 100 设计 + 100 条 P3 热点抽样观测 + 1 条 run_status = 201 事件；
    * 只登记“生成阶段”事实，不产生 oracle 事件、不触发 AF3、不调用 evaluate-passers。

事件契约（官方 schema v1）：
    design       每个全局 rep 一条；cif_path 指向 canonical 目录内的 CIF；
    metrics      evaluator = cd3-hotspot-sampling-v1，值来自 hotspot_sampling.jsonl；
    run_status   status/started_at/finished_at/gpu_hours（wall x 并发卡数）。

用法：
    source /home/usr001/CD3-VHH/1_environment/env.sh
    python .../campaign_emit_scale_events.py --run-id run_scale_P12_ADI-98218_b01 \\
        --out-dir .../4_expend_generate/scale/batch01/P12/ADI-98218 --check
    （去掉 --check 即写出 <ledger>/runs/<run_id>/events.jsonl，写入后不可变）
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
from pathlib import Path
from typing import Any

import campaign_common as common
import campaign_emit_events as pilot_events

DESIGN_ID_TEMPLATE = "design_{group}_{framework}_rep{rep:03d}"


def read_design_index(out: Path, num_replicates: int, rep_offset: int) -> list[dict[str, Any]]:
    """读取 design_index.tsv 并强制覆盖全部全局 rep（校验哈希与唯一性）。"""
    path = out / "design_index.tsv"
    if not path.is_file():
        raise common.LedgerError(f"缺少 design_index.tsv: {path}")
    rows = list(csv.DictReader(path.open(newline="", encoding="utf-8"), delimiter="\t"))
    expected = list(range(rep_offset, rep_offset + num_replicates))
    if len(rows) != num_replicates:
        raise common.LedgerError(f"design_index 行数 {len(rows)}，期望 {num_replicates}")
    seen: dict[int, dict[str, Any]] = {}
    for row in rows:
        rep = int(row["global_rep"])
        if rep in seen:
            raise common.LedgerError(f"design_index 存在重复 global_rep: {rep}")
        cif = out / row["cif_relpath"]
        if not cif.is_file() or cif.stat().st_size == 0:
            raise common.LedgerError(f"design_index 指向的 CIF 缺失/为空: {cif}")
        digest = hashlib.sha256(cif.read_bytes()).hexdigest()
        if digest != row["sha256"]:
            raise common.LedgerError(f"CIF 哈希与 design_index 不一致: {cif}")
        if cif.stat().st_size != int(row["bytes"]):
            raise common.LedgerError(f"CIF 字节数与 design_index 不一致: {cif}")
        row["cif_path"] = str(cif)
        seen[rep] = row
    if sorted(seen) != expected:
        raise common.LedgerError(
            f"design_index 未唯一覆盖 rep{expected[0]}..rep{expected[-1]}"
        )
    return [seen[rep] for rep in expected]


def read_hotspot_records(out: Path, group: str, num_replicates: int, rep_offset: int) -> dict[str, dict[str, Any]]:
    """读取 P12 合并后的热点审计；按 example_id 建索引并校验覆盖。"""
    if group != "P12":
        return {}
    path = out / "hotspot_sampling.jsonl"
    if not path.is_file():
        raise common.LedgerError(f"P12 缺少热点审计: {path}")
    records: dict[str, dict[str, Any]] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        record = json.loads(line)
        example_id = str(record.get("example_id", ""))
        if example_id in records:
            raise common.LedgerError(f"热点审计 example_id 重复: {example_id}")
        records[example_id] = record
    if len(records) != num_replicates:
        raise common.LedgerError(f"热点审计 {len(records)} 条，期望 {num_replicates}")
    return records


def batch_events(run_id: str, out: Path, group: str, framework: str,
                 num_replicates: int, rep_offset: int) -> list[dict[str, Any]]:
    """构造单批次全部事件（顺序固定：design -> hotspot metrics -> run_status）。"""
    info = common.read_run_info(out / "run_info.txt")
    status = common.read_status(out / "run_status.tsv")
    exit_code = status.get("exit_code", "")
    if exit_code != "0":
        raise common.LedgerError(f"批次未成功退出（exit_code={exit_code!r}），拒绝摄入账本")
    if int(status.get("generated_cifs", "0") or 0) != num_replicates:
        raise common.LedgerError(
            f"run_status 记录 CIF {status.get('generated_cifs')} 个，期望 {num_replicates}"
        )
    if info.get("metrics_mode") != "none":
        raise common.LedgerError(f"expected metrics_mode=none，实际 {info.get('metrics_mode')!r}")
    for key, value in (("num_replicates", num_replicates), ("rep_offset", rep_offset)):
        if key in info and int(info[key]) != value:
            raise common.LedgerError(f"run_info {key}={info[key]}，期望 {value}")

    jobs = int(info.get("merged_from_jobs", "1") or 1)
    elapsed = float(status.get("elapsed_seconds", "0") or 0)
    started_at = status.get("started")
    finished_at = status.get("finished")
    observed_at = finished_at or started_at

    index = read_design_index(out, num_replicates, rep_offset)
    hotspots = read_hotspot_records(out, group, num_replicates, rep_offset)

    events: list[dict[str, Any]] = []
    for row in index:
        rep = int(row["global_rep"])
        design_id = DESIGN_ID_TEMPLATE.format(group=group, framework=framework, rep=rep)
        if row.get("design_id") and row["design_id"] != design_id:
            raise common.LedgerError(
                f"design_index design_id 与约定不符: {row['design_id']} != {design_id}"
            )
        events.append(
            {
                "event_id": f"{design_id}:design",
                "type": "design",
                "design_id": design_id,
                "run_id": run_id,
                "cif_path": row["cif_path"],
                "chain_of_interest": row.get("chain_of_interest") or info.get("chain_of_interest", ""),
                "example_id": row["example_id"],
                "seed": int(row["seed"]),
                "sample_index": rep,
                "status": "completed",
            }
        )

    for row in index:
        rep = int(row["global_rep"])
        design_id = DESIGN_ID_TEMPLATE.format(group=group, framework=framework, rep=rep)
        record = hotspots.get(row["example_id"]) if group == "P12" else None
        if group == "P12" and record is None:
            raise common.LedgerError(f"热点审计缺少 {row['example_id']}")
        events.append(
            {
                "event_id": f"{design_id}:metrics:hotspot_sampling",
                "type": "metrics",
                "design_id": design_id,
                "evaluator": pilot_events.EVALUATOR_HOTSPOT,
                "observed_at": observed_at,
                "values": pilot_events.hotspot_values(group, record),
            }
        )

    events.append(
        {
            "event_id": f"{run_id}:status",
            "type": "run_status",
            "run_id": run_id,
            "status": "completed",
            "started_at": started_at,
            "finished_at": finished_at,
            "gpu_hours": round(elapsed * jobs / 3600.0, 4),
        }
    )

    event_ids = [event["event_id"] for event in events]
    if len(event_ids) != len(set(event_ids)):
        raise common.LedgerError("批次事件 event_id 出现重复")
    return events


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--run-id", required=True, help="例如 run_scale_P12_ADI-98218_b01")
    parser.add_argument("--out-dir", required=True, type=Path, help="批次 canonical 产物目录")
    parser.add_argument("--num-replicates", type=int, default=100)
    parser.add_argument("--rep-offset", type=int, default=0)
    parser.add_argument("--check", action="store_true", help="只校验并统计，不写事件文件")
    arguments = parser.parse_args(argv)

    out = arguments.out_dir.resolve()
    info = common.read_run_info(out / "run_info.txt")
    group, framework = info.get("group", ""), info.get("framework", "")
    if not group or not framework:
        raise common.LedgerError(f"run_info.txt 缺少 group/framework: {out}")

    events = batch_events(
        arguments.run_id, out, group, framework, arguments.num_replicates, arguments.rep_offset
    )
    metric_values = sum(len(event["values"]) for event in events if event["type"] == "metrics")
    summary: dict[str, Any] = {
        "run_id": arguments.run_id,
        "out_dir": str(out),
        "group": group,
        "framework": framework,
        "rep_offset": arguments.rep_offset,
        "num_replicates": arguments.num_replicates,
        "events": len(events),
        "design_events": sum(event["type"] == "design" for event in events),
        "metrics_events": sum(event["type"] == "metrics" for event in events),
        "metric_values": metric_values,
        "run_status_events": sum(event["type"] == "run_status" for event in events),
    }
    if not arguments.check:
        destination = common.RUNS_DIR / arguments.run_id / "events.jsonl"
        summary["file"] = str(destination)
        summary["write_state"] = common.write_jsonl(destination, events)
    print(json.dumps(summary, indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
