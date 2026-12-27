#!/usr/bin/env python3
"""阶段 1：初始化 CD3-VHH campaign 账本并登记输入、配置与运行。

执行顺序（幂等，可重复运行；已存在的记录跳过，绝不覆盖）：

    1. 创建 campaign 根目录并初始化 campaign.sqlite（官方 schema v1）
    2. 登记项目级文档：design spec、annotated-CIF 脚本、launcher、官方判据 YAML、
       流程文档、环境入口、campaign 定义与两份判据 JSON
    3. 登记 14 个 annotated CIF 输入（P12/P123 x 7 框架）+ 输入属性
    4. 登记 14 份 resolved config（_logs/config/*.yaml）与精确 CLI 覆盖项
    5. 登记 14 个 planned run（含本地 GPU 绑定）与运行级原始交付物
    6. 写出 config/registry.json（稳定 ID 映射，供事件发射与查询复用）

用法：
    source /home/usr001/CD3-VHH/1_environment/env.sh
    python /home/usr001/CD3-VHH/0_campaign_ledger/scripts/campaign_init.py --check
    python /home/usr001/CD3-VHH/0_campaign_ledger/scripts/campaign_init.py
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any

import campaign_common as common


def documents() -> list[tuple[str, Path, str, str]]:
    """返回 (name, path, kind, note) 项目级文档清单。"""
    project = common.PROJECT_ROOT
    return [
        (
            "campaign_definition",
            common.CAMPAIGN_DEFINITION_PATH,
            "campaign_definition",
            "campaign 目标、闸门、阶段状态与开放事项",
        ),
        (
            "criteria_antibody_v1",
            common.CONFIG_DIR / "criteria_antibody_v1.json",
            "criteria_definition",
            "主闸门：官方 antibody 判据 v1（不可变）",
        ),
        (
            "criteria_ppi_v1",
            common.CONFIG_DIR / "criteria_ppi_v1.json",
            "criteria_definition",
            "副闸门：官方 ppi 判据 v1（不可变）",
        ),
        (
            "official_pass_criteria_yaml",
            common.OFFICIAL_CRITERIA_YAML,
            "rfd4_config",
            "RFD4-Proteina v0.0.3 官方 pass_criteria 定义（判据权威来源）",
        ),
        (
            "project_design_spec",
            project / "CD3_VHH_8_inputs" / "design_spec.json",
            "project_config",
            "项目设计规格；注意仅覆盖 4 个框架，7 框架输入见 prepare_inputs.py",
        ),
        (
            "annotated_cif_prepare_script",
            project / "2_annotated-cif" / "prepare_inputs.py",
            "project_script",
            "7 框架 annotated CIF 作者脚本（输入谱系的直接来源）",
        ),
        (
            "annotated_cif_prepare_summary",
            project / "2_annotated-cif" / "inputs" / "prepare_summary.json",
            "project_report",
            "输入准备日志（含跳过/覆盖记录）",
        ),
        (
            "validation_report_P12",
            project / "2_annotated-cif" / "inputs" / "P12" / "validation_report.json",
            "validation_report",
            "P12 输入组校验报告",
        ),
        (
            "validation_report_P123",
            project / "2_annotated-cif" / "inputs" / "P123" / "validation_report.json",
            "validation_report",
            "P123 输入组校验报告",
        ),
        (
            "pilot_launcher",
            project / "3_small_generate_eval" / "run_small_generate_eval.sh",
            "project_script",
            "pilot 生成+AF3 评分的唯一入口脚本（含 14 arm 构造与 GPU 绑定）",
        ),
        (
            "pilot_summarizer",
            project / "3_small_generate_eval" / "summarize_metrics.py",
            "project_script",
            "pilot 指标汇总脚本（生成 summary_metrics.csv）",
        ),
        (
            "pipeline_document",
            project / "CD3-VHH_RFD4-Proteina设计与筛选流程.md",
            "project_document",
            "项目流程权威文档（§6 官方 antibody 判据、§7 扩大、§8 partial diffusion）",
        ),
        (
            "environment_entry",
            project / "1_environment" / "env.sh",
            "project_script",
            "环境入口（venv / AF3 权重 / GPU 白名单）",
        ),
    ]


def preflight() -> list[str]:
    """检查 14 个 arm 所需的输入、配置与运行产物是否齐备。"""
    problems = []
    for group, framework in common.all_arms():
        paths = common.arm_paths(group, framework)
        for key in ("input_cif", "input_sidecar", "resolved_config", "run_info", "run_status", "metrics_csv"):
            if not paths[key].is_file():
                problems.append(f"{common.arm_key(group, framework)}: 缺少 {key} -> {paths[key]}")
        if group == "P12" and not paths["hotspot_sampling"].is_file():
            problems.append(f"{common.arm_key(group, framework)}: P12 缺少 hotspot_sampling.jsonl")
    if not common.OFFICIAL_CRITERIA_YAML.is_file():
        problems.append(f"缺少官方判据 YAML: {common.OFFICIAL_CRITERIA_YAML}")
    return problems


def register_documents(ledger: Any, connection: Any, campaign_id: str) -> dict[str, str]:
    """登记项目级文档（按名称去重）。"""
    registered: dict[str, str] = {}
    for name, path, kind, note in documents():
        existing = connection.execute(
            "SELECT id, artifact_id FROM campaign_documents WHERE campaign_id = ? AND name = ?",
            (campaign_id, name),
        ).fetchone()
        if existing:
            registered[name] = existing["artifact_id"]
            continue
        artifact_id = ledger.archive_artifact(connection, common.DATABASE, path, kind)
        document_id = f"doc_{name}"
        connection.execute(
            "INSERT INTO campaign_documents VALUES (?, ?, ?, ?, ?, ?, ?)",
            (document_id, campaign_id, name, kind, artifact_id, note, ledger._now()),
        )
        registered[name] = artifact_id
    return registered


def register_inputs(ledger: Any, connection: Any, campaign_id: str) -> dict[str, str]:
    """登记 14 个 annotated CIF 输入及其属性。"""
    registered: dict[str, str] = {}
    for group, framework in common.all_arms():
        paths = common.arm_paths(group, framework)
        key = common.arm_key(group, framework)
        sidecar = json.loads(paths["input_sidecar"].read_text(encoding="utf-8"))
        cdr_lengths = sidecar.get("default_cdr_lengths", [])
        strategy = (
            "P1(E56)+P2(E79) 固定，P3 在 E100-105 内逐候选重采样"
            if group == "P12"
            else "P1(E56)+P2(E79)+P3(E101) 全部固定，不做热点重采样"
        )
        intent = (
            f"{group} 组 / {framework} 框架：固定 CD3δ/ε 表位 {strategy}；"
            f"CDR sentinel 长度 {cdr_lengths}，框架序列与内部坐标保持模板。"
        )
        existing = connection.execute(
            "SELECT id FROM inputs WHERE campaign_id = ? AND name = ?", (campaign_id, key)
        ).fetchone()
        if existing:
            registered[key] = existing["id"]
        else:
            registered[key] = ledger.register_input(
                connection,
                common.DATABASE,
                key,
                paths["input_cif"],
                input_id=common.input_id(group, framework),
                parent_input_id=None,
                intent=intent,
            )
        attributes = {
            "group": group,
            "framework": framework,
            "hotspot_strategy": strategy,
            "hotspot_atom_count": str(sidecar.get("hotspot_atoms", "")),
            "cdr_sentinel_lengths": json.dumps(cdr_lengths),
            "annotated_cif_sha256": sidecar.get("resource_sha256", ""),
            "source_structure_path": sidecar.get("source", {}).get("path", ""),
            "source_structure_sha256": sidecar.get("source", {}).get("sha256", ""),
            "reference_alignment_ca_rmsd_A": str(sidecar.get("reference_alignment_ca_rmsd_A", "")),
            "rfd4_proteina_version": sidecar.get("versions", {}).get("rfd4-proteina", ""),
            "atomworks_version": sidecar.get("versions", {}).get("atomworks", ""),
            "validation_status": "passed"
            if sidecar.get("pre_save_validation") == "passed"
            and sidecar.get("post_reload_validation") == "passed"
            else "unverified",
        }
        for attribute, value in attributes.items():
            connection.execute(
                "INSERT OR REPLACE INTO input_attributes VALUES (?, ?, ?)",
                (registered[key], attribute, value),
            )
    return registered


def register_configs(ledger: Any, connection: Any, campaign_id: str) -> dict[str, str]:
    """登记 14 份 resolved config 与 CLI 覆盖项。"""
    registered: dict[str, str] = {}
    for group, framework in common.all_arms():
        paths = common.arm_paths(group, framework)
        key = common.arm_key(group, framework)
        existing = connection.execute(
            "SELECT id FROM config_snapshots WHERE campaign_id = ? AND name = ?", (campaign_id, key)
        ).fetchone()
        if existing:
            registered[key] = existing["id"]
            continue
        run_info = common.read_run_info(paths["run_info"])
        overrides = common.command_overrides(run_info["command"])
        registered[key] = ledger.register_config(
            connection,
            common.DATABASE,
            key,
            paths["resolved_config"],
            config_id=common.config_id(group, framework),
            source_config=None,
            overrides=overrides,
        )
    return registered


def register_runs(ledger: Any, connection: Any) -> dict[str, str]:
    """登记 14 个 planned run 及其原始交付物。"""
    registered: dict[str, str] = {}
    for group, framework in common.all_arms():
        paths = common.arm_paths(group, framework)
        key = common.arm_key(group, framework)
        run_identifier = common.run_id(group, framework)
        existing = connection.execute("SELECT id FROM runs WHERE id = ?", (run_identifier,)).fetchone()
        if existing:
            registered[key] = existing["id"]
        else:
            run_info = common.read_run_info(paths["run_info"])
            status = common.read_status(paths["run_status"])
            elapsed = float(status.get("elapsed_seconds", "0") or 0)
            physical_gpu = run_info.get("physical_gpu", "")
            registered[key] = ledger.plan_run(
                connection,
                input_id=common.input_id(group, framework),
                config_id=common.config_id(group, framework),
                phase=common.PHASE_PILOT,
                command=run_info["command"],
                out_dir=str(paths["run_dir"]),
                run_id=run_identifier,
                cluster="local",
                gres=f"gpu:1 physical_gpu={physical_gpu}".strip(),
                runtime=f"{elapsed:g}s" if elapsed else None,
            )
        artifacts = {
            "run_info": ("run_info.txt", "run_info"),
            "run_status": ("run_status.tsv", "run_status"),
            "metrics_csv": ("per_example_metrics.csv", "metrics_csv"),
            "aggregated_csv": ("aggregated_metrics.csv", "aggregated_metrics_csv"),
            "generate_log": ("generate.log", "run_log"),
            "hotspot_sampling": ("hotspot_sampling.jsonl", "hotspot_sampling"),
        }
        for key_name, (artifact_name, kind) in artifacts.items():
            path = paths[key_name]
            if not path.is_file():
                continue
            present = connection.execute(
                "SELECT 1 FROM run_artifacts WHERE run_id = ? AND name = ?", (run_identifier, artifact_name)
            ).fetchone()
            if present:
                continue
            artifact_id = ledger.archive_artifact(connection, common.DATABASE, path, kind)
            connection.execute(
                "INSERT INTO run_artifacts VALUES (?, ?, ?, ?, ?)",
                (run_identifier, artifact_name, kind, artifact_id, ledger._now()),
            )
    return registered


def build_registry(campaign_id: str, document_ids: dict[str, str]) -> dict[str, Any]:
    """组装 ID 映射与路径索引。"""
    arms: dict[str, Any] = {}
    for group, framework in common.all_arms():
        paths = common.arm_paths(group, framework)
        arms[common.arm_key(group, framework)] = {
            "input_id": common.input_id(group, framework),
            "config_id": common.config_id(group, framework),
            "run_id": common.run_id(group, framework),
            "design_id": common.design_id(group, framework),
            "evaluations": {
                common.ROLE_ON_TARGET: common.evaluation_id(group, framework, common.ROLE_ON_TARGET),
                common.ROLE_APO: common.evaluation_id(group, framework, common.ROLE_APO),
            },
            "predictions": {
                common.ROLE_ON_TARGET: common.prediction_id(group, framework, common.ROLE_ON_TARGET),
                common.ROLE_APO: common.prediction_id(group, framework, common.ROLE_APO),
            },
            "paths": {name: str(path) for name, path in paths.items()},
        }
    return {
        "campaign_id": campaign_id,
        "database": str(common.DATABASE),
        "criteria": {
            "primary": common.PRIMARY_CRITERIA_ID,
            "secondary": common.SECONDARY_CRITERIA_ID,
        },
        "documents": document_ids,
        "arms": arms,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--check", action="store_true", help="只做产物预检，不写账本")
    arguments = parser.parse_args(argv)

    problems = preflight()
    if problems:
        for problem in problems:
            common.eprint(f"PREFLIGHT FAIL: {problem}")
        return 1
    if arguments.check:
        print(json.dumps({"ok": True, "arms": len(common.all_arms())}, indent=2))
        return 0

    ledger = common.load_ledger_module()
    definition = json.loads(common.CAMPAIGN_DEFINITION_PATH.read_text(encoding="utf-8"))
    sidecar = json.loads(
        (common.INPUT_ROOT / "P12" / "60E11" / "CD3__60E11__P12.json").read_text(encoding="utf-8")
    )
    versions = sidecar.get("versions", {})

    if common.DATABASE.is_file():
        connection = ledger.connect(common.DATABASE)
        status = "reused"
    else:
        common.LEDGER_ROOT.mkdir(parents=True, exist_ok=True)
        ledger.initialize(
            common.LEDGER_ROOT,
            definition["name"],
            definition["objective"],
            campaign_id=definition["campaign_id"],
            rfproteina_revision=versions.get("rfd4-proteina"),
            atomworks_revision=versions.get("atomworks"),
        )
        connection = ledger.connect(common.DATABASE)
        status = "initialized"
    common.ensure_extensions(connection)

    try:
        campaign_id = ledger._campaign_id(connection)
        with connection:
            document_ids = register_documents(ledger, connection, campaign_id)
            input_ids = register_inputs(ledger, connection, campaign_id)
            config_ids = register_configs(ledger, connection, campaign_id)
            run_ids = register_runs(ledger, connection)
    finally:
        connection.close()

    registry = build_registry(campaign_id, document_ids)
    registry["generated_by"] = "campaign_init.py"
    registry["ledger_status"] = status
    common.write_json(common.REGISTRY_PATH, registry)
    print(
        json.dumps(
            {
                "status": status,
                "database": str(common.DATABASE),
                "registry": str(common.REGISTRY_PATH),
                "documents": len(document_ids),
                "inputs": len(input_ids),
                "configs": len(config_ids),
                "runs": len(run_ids),
            },
            indent=2,
            ensure_ascii=False,
        )
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
