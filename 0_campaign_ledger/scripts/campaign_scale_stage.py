#!/usr/bin/env python3
"""阶段 3（Scale）：批次级账本编排（prepare -> 生成 -> ingest）。

批次定义来自 0_campaign_ledger/config/scale_plan.json（5 批 x 100 rep）：
    * prepare：登记 resolved config 与 planned run，并把 decision/scale plan 挂到 run；
      必须在提交生成之前执行（官方契约：register-config -> plan-run -> 提交）；
    * ingest：校验 canonical 产物与 prepare 记录一致，写/读 201 个事件，
      单事务摄入后立即 reconcile，挂 run 原始交付物，产出 reports/scale_<batch>.json。

禁止事项：不调用 evaluate-passers（评估阶段才可执行）；不修改事件文件；不改官方表。

用法：
    source /home/usr001/CD3-VHH/1_environment/env.sh
    python .../campaign_scale_stage.py prepare --batch b01 [--check]
    python .../campaign_scale_stage.py ingest  --batch b01
    python .../campaign_scale_stage.py status
"""

from __future__ import annotations

import argparse
import csv
import json
import shlex
import sys
from pathlib import Path
from typing import Any

import campaign_common as common
import campaign_emit_scale_events as emitter

PLAN_PATH = common.CONFIG_DIR / "scale_plan.json"
DECISIONS_PATH = common.LEDGER_ROOT / "decisions" / "decisions.jsonl"


def load_plan() -> dict[str, Any]:
    if not PLAN_PATH.is_file():
        raise common.LedgerError(f"缺少批次计划: {PLAN_PATH}")
    return json.loads(PLAN_PATH.read_text(encoding="utf-8"))


def find_batch(plan: dict[str, Any], batch_id: str) -> dict[str, Any]:
    for batch in plan["batches"]:
        if batch["id"] == batch_id:
            return batch
    raise common.LedgerError(f"未知批次: {batch_id}（可选 {[b['id'] for b in plan['batches']]}）")


def plan_row(batch: dict[str, Any]) -> dict[str, str]:
    """从 <batch.root>/plan.tsv 取 job0 的精确命令（--check --plan-out 产物）。"""
    path = Path(batch["root"]) / "plan.tsv"
    if not path.is_file():
        raise common.LedgerError(f"缺少 plan.tsv（先跑 run_expand_generate.sh --check --plan-out）: {path}")
    with path.open(newline="", encoding="utf-8") as handle:
        rows = [row for row in csv.DictReader(handle, delimiter="\t") if row["job"] == "0"]
    if len(rows) != 1:
        raise common.LedgerError(f"plan.tsv 中 job0 行数为 {len(rows)}，期望 1")
    row = rows[0]
    if Path(row["out_dir"]).resolve() != Path(batch["out_dir"]).resolve():
        raise common.LedgerError(f"plan.tsv out_dir 与批次计划不一致: {row['out_dir']} != {batch['out_dir']}")
    return row


def names(plan: dict[str, Any], batch: dict[str, Any]) -> tuple[str, str, str]:
    group, framework = plan["group"], plan["framework"]
    token = common._token(framework)
    run_id = batch["run_id"]
    config_id = f"config_{group}_{token}_{batch['id']}"
    return token, run_id, config_id


def ensure_run_artifact(ledger: Any, connection: Any, run_id: str, path: Path, name: str, kind: str) -> str:
    present = connection.execute(
        "SELECT artifact_id FROM run_artifacts WHERE run_id = ? AND name = ?", (run_id, name)
    ).fetchone()
    if present:
        return str(present["artifact_id"])
    artifact_id = ledger.archive_artifact(connection, common.DATABASE, path, kind)
    connection.execute(
        "INSERT INTO run_artifacts VALUES (?, ?, ?, ?, ?)",
        (run_id, name, kind, artifact_id, ledger._now()),
    )
    return artifact_id


def command_prepare(plan: dict[str, Any], batch: dict[str, Any], check: bool) -> int:
    group, framework = plan["group"], plan["framework"]
    token, run_id, config_id = names(plan, batch)
    row = plan_row(batch)
    resolved = Path(batch["root"]) / "config" / f"{group}_{framework}_job0.yaml"
    if not resolved.is_file():
        raise common.LedgerError(f"缺少 resolved config: {resolved}")
    tokens = shlex.split(row["command"])
    if not tokens or tokens[0] != "rfd4-generate":
        raise common.LedgerError(f"plan.tsv 命令非 rfd4-generate: {row['command'][:120]}")
    overrides = tokens[1:]

    summary: dict[str, Any] = {
        "batch": batch["id"],
        "run_id": run_id,
        "config_id": config_id,
        "seed": batch["seed"],
        "rep_offset": batch["rep_offset"],
        "out_dir": str(Path(batch["out_dir"]).resolve()),
        "resolved_config": str(resolved),
        "command": row["command"],
        "overrides": len(overrides),
        "check": check,
    }

    ledger = common.load_ledger_module()
    connection = common.connect_ledger(ledger)
    try:
        existing = connection.execute(
            "SELECT id, config_hash FROM config_snapshots WHERE id = ?", (config_id,)
        ).fetchone()
        if existing:
            summary["config_state"] = "existing"
        elif check:
            summary["config_state"] = "would_register"
        else:
            with connection:
                registered = ledger.register_config(
                    connection,
                    common.DATABASE,
                    f"{group}/{framework}@{batch['id']}",
                    resolved,
                    config_id=config_id,
                    source_config=None,
                    overrides=overrides,
                )
            summary["config_state"] = f"registered:{registered}"

        run = connection.execute("SELECT id, command FROM runs WHERE id = ?", (run_id,)).fetchone()
        if run:
            if shlex.split(run["command"]) != tokens:
                raise common.LedgerError(f"已存在 run {run_id} 但命令与本次 plan 不一致")
            summary["run_state"] = "existing"
        elif check:
            summary["run_state"] = "would_plan"
        else:
            with connection:
                registered_run = ledger.plan_run(
                    connection,
                    input_id=plan["input_id"],
                    config_id=config_id,
                    phase=common.PHASE_SCALE,
                    command=row["command"],
                    out_dir=str(Path(batch["out_dir"]).resolve()),
                    run_id=run_id,
                    parent_run_id=plan["parent_run_id"],
                    cluster="local",
                    gres=f"gpu:{plan['njobs']} physical_gpus={plan['gpus']}",
                    runtime=None,
                )
            summary["run_state"] = f"planned:{registered_run}"

        if not check:
            with connection:
                ensure_run_artifact(
                    ledger, connection, run_id, DECISIONS_PATH, "decision_record", "decision_record"
                )
                ensure_run_artifact(
                    ledger, connection, run_id, PLAN_PATH, "scale_plan", "campaign_plan"
                )
                ensure_run_artifact(
                    ledger, connection, run_id, Path(batch["root"]) / "plan.tsv", "plan_commands", "plan_commands"
                )
                ensure_run_artifact(
                    ledger, connection, run_id, resolved, "resolved_config", "resolved_config"
                )
        summary["ok"] = True
    finally:
        connection.close()
    print(json.dumps(summary, indent=2, ensure_ascii=False))
    return 0


def command_ingest(plan: dict[str, Any], batch: dict[str, Any]) -> int:
    group, framework = plan["group"], plan["framework"]
    _token, run_id, _config_id = names(plan, batch)
    out = Path(batch["out_dir"]).resolve()
    row = plan_row(batch)
    info = common.read_run_info(out / "run_info.txt")
    planned = shlex.split(row["command"])
    actual = shlex.split(info.get("command_job0", ""))
    if planned != actual:
        raise common.LedgerError("run_info 的 command_job0 与 plan.tsv 不一致，拒绝摄入")
    if int(info.get("seed", "-1")) != int(batch["seed"]):
        raise common.LedgerError(f"run_info seed={info.get('seed')}，期望 {batch['seed']}")
    if int(info.get("rep_offset", "-1")) != int(batch["rep_offset"]):
        raise common.LedgerError(f"run_info rep_offset={info.get('rep_offset')}，期望 {batch['rep_offset']}")
    if int(info.get("merged_from_jobs", "0") or 0) != int(plan["njobs"]):
        raise common.LedgerError(f"run_info merged_from_jobs 与计划 njobs={plan['njobs']} 不一致")

    events = emitter.batch_events(
        run_id, out, group, framework, plan["num_replicates_per_batch"], batch["rep_offset"]
    )
    event_file = common.RUNS_DIR / run_id / "events.jsonl"
    write_state = common.write_jsonl(event_file, events)

    ledger = common.load_ledger_module()
    connection = common.connect_ledger(ledger)
    try:
        run = connection.execute("SELECT id, status FROM runs WHERE id = ?", (run_id,)).fetchone()
        if run is None:
            raise common.LedgerError(f"账本中没有 {run_id}，先执行 prepare")
        with connection:
            counts = ledger.ingest_events(connection, common.DATABASE, event_file)
        problems = ledger.reconcile(connection, common.DATABASE)
        artifacts = {}
        with connection:
            artifacts["run_info"] = ensure_run_artifact(
                ledger, connection, run_id, out / "run_info.txt", "run_info", "run_info"
            )
            artifacts["run_status"] = ensure_run_artifact(
                ledger, connection, run_id, out / "run_status.tsv", "run_status", "run_status"
            )
            artifacts["design_index"] = ensure_run_artifact(
                ledger, connection, run_id, out / "design_index.tsv", "design_index", "design_index"
            )
            artifacts["generate_log"] = ensure_run_artifact(
                ledger, connection, run_id, out / "generate.log", "generate_log", "run_log"
            )
            if group == "P12":
                artifacts["hotspot_audit"] = ensure_run_artifact(
                    ledger, connection, run_id, out / "hotspot_sampling.jsonl",
                    "hotspot_sampling", "hotspot_sampling",
                )
            for extra in ("sample_manifest.tsv", "verify_output.tsv"):
                candidate = out / extra
                if candidate.is_file():
                    artifacts[extra] = ensure_run_artifact(
                        ledger, connection, run_id, candidate, extra, "run_report"
                    )
            verify_report = Path(batch["root"]) / "verify_report.tsv"
            if verify_report.is_file():
                artifacts["verify_report"] = ensure_run_artifact(
                    ledger, connection, run_id, verify_report, "verify_report", "run_report"
                )
        status = connection.execute("SELECT status FROM runs WHERE id = ?", (run_id,)).fetchone()
        designs = connection.execute(
            "SELECT COUNT(*) AS n FROM designs WHERE run_id = ?", (run_id,)
        ).fetchone()["n"]
        metrics = connection.execute(
            """
            SELECT COUNT(*) AS n FROM metric_observations m
            JOIN designs d ON d.id = m.design_id WHERE d.run_id = ?
            """,
            (run_id,),
        ).fetchone()["n"]
        summary: dict[str, Any] = {
            "batch": batch["id"],
            "run_id": run_id,
            "event_file": str(event_file),
            "write_state": write_state,
            "events": len(events),
            "ingest": counts,
            "run_status": status["status"],
            "designs_in_ledger": designs,
            "metric_observations": metrics,
            "artifacts": artifacts,
            "reconcile_ok": not problems,
            "problems": problems,
        }
        report = common.REPORT_DIR / f"scale_{batch['id']}.json"
        common.write_json(report, summary)
        summary["report"] = str(report)
    finally:
        connection.close()
    print(json.dumps(summary, indent=2, ensure_ascii=False))
    return 0 if not problems else 1


def command_status(plan: dict[str, Any]) -> int:
    ledger = common.load_ledger_module()
    connection = common.connect_ledger(ledger)
    try:
        rows = []
        for batch in plan["batches"]:
            _token, run_id, config_id = names(plan, batch)
            run = connection.execute("SELECT status FROM runs WHERE id = ?", (run_id,)).fetchone()
            designs = connection.execute(
                "SELECT COUNT(*) AS n FROM designs WHERE run_id = ?", (run_id,)
            ).fetchone()["n"]
            rows.append(
                {
                    "batch": batch["id"],
                    "run_id": run_id,
                    "seed": batch["seed"],
                    "rep_offset": batch["rep_offset"],
                    "config_registered": connection.execute(
                        "SELECT 1 FROM config_snapshots WHERE id = ?", (config_id,)
                    ).fetchone()
                    is not None,
                    "run_status": run["status"] if run else None,
                    "designs": designs,
                }
            )
        print(json.dumps({"batches": rows}, indent=2, ensure_ascii=False))
    finally:
        connection.close()
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command_name", required=True)
    prepare = commands.add_parser("prepare", help="register-config + plan-run（生成前）")
    prepare.add_argument("--batch", required=True)
    prepare.add_argument("--check", action="store_true")
    ingest = commands.add_parser("ingest", help="emit + ingest + reconcile（生成后）")
    ingest.add_argument("--batch", required=True)
    commands.add_parser("status", help="查看 5 批账本状态")
    arguments = parser.parse_args(argv)

    plan = load_plan()
    if arguments.command_name == "status":
        return command_status(plan)
    batch = find_batch(plan, arguments.batch)
    if arguments.command_name == "prepare":
        return command_prepare(plan, batch, arguments.check)
    return command_ingest(plan, batch)


if __name__ == "__main__":
    sys.exit(main())
