#!/usr/bin/env python3
"""阶段 2（Discover）：把 pilot 产物生成不可变 worker 事件（JSONL）。

职责边界：
    * 本脚本只“读产物、写事件文件”，不写 SQLite（并发安全，符合官方协调者模型）；
    * 事件文件路径固定为 <ledger>/runs/<run_id>/events.jsonl，写入后不可变：
      内容相同则保留，内容不同则拒绝覆盖（修正必须追加新 event_id 或新建 run）；
    * 每个设计产生 1 个 design 事件、2 个 oracle_evaluation、2 个 oracle_prediction、
      3 组 metrics（设计级 / AF3-ppi 级 / AF3-apo 级）、P3 热点抽样记录与 1 个 run_status。

指标归属规则（与官方“指标必须指向产生它的设计或预测”一致）：
    oracle_ppi.*                                -> AF3 ppi 预测
    refolded_backbone_rmsd / *_target_aligned_*  -> AF3 ppi 预测
    ppi.pass / antibody.pass 等原生判据标志      -> AF3 ppi 预测（RFD4 原生复算，供交叉核对）
    oracle_apo.apo.* / refolded_apo_holo_rmsd    -> AF3 apo 预测
    其余物理/几何/序列/CDR 指标                  -> 设计本身（prediction_id 为空）
    generation.* 列是生成配置而非观测指标，已在 resolved config 快照中，不重复登记。

用法：
    source /home/usr001/CD3-VHH/1_environment/env.sh
    python .../scripts/campaign_emit_events.py --check          # 只统计，不落盘
    python .../scripts/campaign_emit_events.py                  # 为 14 个 arm 写事件
    python .../scripts/campaign_emit_events.py --arm P12/60E11  # 单个 arm
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any

import campaign_common as common

MODEL_PPI = "af3.bin (native AF3; template_query = CRD-masked C_INTCRD)"
MODEL_APO = "af3.bin (native AF3; ApoOnlyTransform)"
EVALUATOR_DESIGN = "rfd4-inline-metrics-0.0.3"
EVALUATOR_PPI = "af3-refold-ppi-0.0.3"
EVALUATOR_APO = "af3-refold-apo-0.0.3"
EVALUATOR_NATIVE_PASS = "rfd4-pass-criteria-0.0.3"
EVALUATOR_HOTSPOT = "cd3-hotspot-sampling-v1"


def metric_buckets(row: dict[str, str]) -> tuple[dict[str, Any], dict[str, Any], dict[str, Any], dict[str, Any]]:
    """按归属把 CSV 列拆成 设计/ppi 预测/apo 预测/原生判据 四组。"""
    design: dict[str, Any] = {}
    ppi: dict[str, Any] = {}
    apo: dict[str, Any] = {}
    native: dict[str, Any] = {}
    for column, raw in row.items():
        if not common.is_metric_column(column):
            continue
        payload = common.metric_value(raw)
        if column.startswith("oracle_ppi."):
            ppi[column] = payload
        elif column.startswith("oracle_apo."):
            apo[column] = payload
        elif column in common.REFOLD_APO_METRICS:
            apo[column] = payload
        elif column in common.REFOLD_PPI_METRICS:
            ppi[column] = payload
        elif column in common.NATIVE_PASS_METRICS:
            native[column] = payload
        else:
            design[column] = payload
    return design, ppi, apo, native


def fixed_p3_identity(group: str) -> str | None:
    """从组级校验报告读取固定 P3 热点原子 identity（P123 策略的事实来源）。"""
    report = common.INPUT_ROOT / group / "validation_report.json"
    if not report.is_file():
        return None
    spec = json.loads(report.read_text(encoding="utf-8")).get("spec", {})
    atoms = spec.get("hotspot_atoms_auth", {}).get("P3") or []
    if not atoms:
        return None
    chain, res_id, residue, atom = atoms[0]
    return f"{chain}:{res_id}:{residue}:{atom}"


def hotspot_values(group: str, hotspot: dict[str, Any] | None) -> dict[str, Any]:
    """把 P12 的 P3 抽样记录（或 P123 的固定 P3 定义）转成设计级观测值。"""
    if hotspot is None:
        identity = fixed_p3_identity(group)
        return {
            "hotspot_sampling.mode": {"value": "fixed_P123"},
            "hotspot_sampling.P3_resampled": {"value": 0.0},
            "hotspot_sampling.P3_identity": {"value": identity} if identity else {"value": None},
        }
    p3 = hotspot["sampled_P3_hotspot"]
    distances = hotspot.get("distance_to_P1_P2_A") or [None, None]
    return {
        "hotspot_sampling.mode": {"value": "resampled_P3"},
        "hotspot_sampling.P3_resampled": {"value": 1.0},
        "hotspot_sampling.P3_auth_res_id": {"value": float(p3["auth_res_id"])},
        "hotspot_sampling.P3_identity": {
            "value": f"{p3['chain']}:{p3['auth_res_id']}:{p3['residue']}:{p3['atom']}"
        },
        "hotspot_sampling.P3_atom_sasa_A2": {"value": float(hotspot["P3_atom_sasa_A2"])},
        "hotspot_sampling.P3_distance_to_P1_A": {
            "value": float(distances[0]) if distances[0] is not None else None
        },
        "hotspot_sampling.P3_distance_to_P2_A": {
            "value": float(distances[1]) if distances[1] is not None else None
        },
        "hotspot_sampling.fixed_hotspots": {
            "value": ",".join(
                f"{atom['chain']}{atom['auth_res_id']}:{atom['residue']}:{atom['atom']}"
                for atom in hotspot.get("fixed_hotspots", [])
            )
        },
    }


def arm_events(arm: dict[str, Any], group: str, framework: str) -> list[dict[str, Any]]:
    """构造单个 arm 的全部事件（顺序固定，event_id 稳定）。"""
    paths = {name: Path(value) for name, value in arm["paths"].items()}
    row = common.read_metrics_row(paths["metrics_csv"])
    run_info = common.read_run_info(paths["run_info"])
    status = common.read_status(paths["run_status"])
    exit_code = status.get("exit_code", "")
    elapsed = float(status.get("elapsed_seconds", "0") or 0)
    started_at = status.get("started") or status.get("started_at")
    finished_at = status.get("finished") or status.get("finished_at")
    seed = int(float(row["seed"]))
    design = arm["design_id"]
    run = arm["run_id"]
    events: list[dict[str, Any]] = []

    events.append(
        {
            "event_id": f"{design}:design",
            "type": "design",
            "design_id": design,
            "run_id": run,
            "cif_path": str(paths["generated_cif"]),
            "chain_of_interest": row["chain_of_interest"],
            "example_id": row["example_id"],
            "seed": seed,
            "sample_index": 0,
            "status": "completed" if exit_code == "0" else "failed",
        }
    )

    oracles = (
        (common.ROLE_ON_TARGET, "oracle_ppi.refolded_structure_path", "oracle_ppi.confidence_json_path", MODEL_PPI),
        (common.ROLE_APO, "oracle_apo.apo.refolded_structure_path", "oracle_apo.apo.confidence_json_path", MODEL_APO),
    )
    for role, cif_column, confidence_column, model in oracles:
        evaluation = arm["evaluations"][role]
        prediction = arm["predictions"][role]
        events.append(
            {
                "event_id": f"{evaluation}:evaluation",
                "type": "oracle_evaluation",
                "evaluation_id": evaluation,
                "design_id": design,
                "backend": "af3",
                "role": role,
                "model": model,
                "status": "completed",
            }
        )
        events.append(
            {
                "event_id": f"{prediction}:prediction",
                "type": "oracle_prediction",
                "prediction_id": prediction,
                "evaluation_id": evaluation,
                "cif_path": row[cif_column],
                "confidence_path": row[confidence_column],
                "seed": seed,
                "sample_index": 0,
                "rank": 1,
                "status": "completed",
            }
        )

    design_values, ppi_values, apo_values, native_values = metric_buckets(row)
    event_payloads = (
        (f"{design}:metrics:design", EVALUATOR_DESIGN, None, design_values),
        (f"{design}:metrics:af3_ppi", EVALUATOR_PPI, arm["predictions"][common.ROLE_ON_TARGET], ppi_values),
        (f"{design}:metrics:af3_apo", EVALUATOR_APO, arm["predictions"][common.ROLE_APO], apo_values),
        (f"{design}:metrics:native_pass", EVALUATOR_NATIVE_PASS, arm["predictions"][common.ROLE_ON_TARGET], native_values),
    )
    for event_id, evaluator, prediction, values in event_payloads:
        if not values:
            continue
        payload: dict[str, Any] = {
            "event_id": event_id,
            "type": "metrics",
            "design_id": design,
            "evaluator": evaluator,
            "observed_at": finished_at,
            "values": values,
        }
        if prediction:
            payload["prediction_id"] = prediction
        events.append(payload)

    events.append(
        {
            "event_id": f"{design}:metrics:hotspot_sampling",
            "type": "metrics",
            "design_id": design,
            "evaluator": EVALUATOR_HOTSPOT,
            "observed_at": finished_at,
            "values": hotspot_values(group, common.read_hotspot_sampling(paths["hotspot_sampling"])),
        }
    )

    events.append(
        {
            "event_id": f"{run}:status",
            "type": "run_status",
            "run_id": run,
            "status": "completed" if exit_code == "0" else "failed",
            "started_at": started_at,
            "finished_at": finished_at,
            "gpu_hours": round(elapsed / 3600.0, 4),
        }
    )
    return events


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--arm", action="append", default=[], help="只处理指定 arm，例如 P12/60E11")
    parser.add_argument("--check", action="store_true", help="只统计事件数量，不写文件")
    arguments = parser.parse_args(argv)

    registry = common.load_registry()
    selected = set(arguments.arm) or {common.arm_key(*arm) for arm in common.all_arms()}
    unknown = selected - set(registry["arms"])
    if unknown:
        common.eprint(f"未知 arm: {sorted(unknown)}")
        return 2

    summary: dict[str, Any] = {"arms": {}, "totals": {"events": 0, "metric_values": 0}}
    for key, arm in registry["arms"].items():
        if key not in selected:
            continue
        group, framework = key.split("/", 1)
        events = arm_events(arm, group, framework)
        metric_values = sum(len(event["values"]) for event in events if event["type"] == "metrics")
        if not arguments.check:
            destination = common.RUNS_DIR / arm["run_id"] / "events.jsonl"
            state = common.write_jsonl(destination, events)
            summary["arms"][key] = {"events": len(events), "metric_values": metric_values, "file": str(destination), "state": state}
        else:
            summary["arms"][key] = {"events": len(events), "metric_values": metric_values}
        summary["totals"]["events"] += len(events)
        summary["totals"]["metric_values"] += metric_values

    print(json.dumps(summary, indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
