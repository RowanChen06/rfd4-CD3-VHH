#!/usr/bin/env python3
"""账本查询层：把 SQLite 变成 Compare & Scale / Refine 的决策依据。

只读：所有函数只做 SELECT，不写账本、不推断缺失值。
三个层次：
    design_rows          一行一个设计（含 arm、判据结果、关键指标、热点组合、CDR 长度）
    arm_stats            按维度（框架 / 热点组合 / CDR 长度签名）聚合的尝试数、通过率、
                        通过率的 Wilson 95% 区间与 GPU-hours
    refine_candidates    可直接作为 partial diffusion 父本的原始生成结构
                        （只取 designs.structure_artifact_id，即 *_generated.cif；
                         绝不含 AF3 重折叠产生的衍生结构）

决策口径提醒：n_designs < min_attempts 时该 arm 只能算“观测”，不足以做算力分配决策，
输出中 decision_grade 恒为 false，报告不得据此宣称通过率。
"""

from __future__ import annotations

import math
import sqlite3
from typing import Any

# 报告与 arm 统计使用的关键指标（其余指标仍完整保存在账本中，按需查询）。
KEY_METRICS = (
    "oracle_ppi.min_ipae_coi",
    "oracle_ppi.ptm_coi",
    "oracle_ppi.plddt_coi",
    "oracle_ppi.overall_plddt",
    "refolded_target_aligned_binder_rmsd.rmsd",
    "refolded_backbone_rmsd.rmsd",
    "refolded_target_backbone_aligned_binder_rmsd.rmsd",
    "contact_molecular_surface.contact_ms",
    "antibody_contacts.cdr_contact_fraction",
    "antibody_contacts.cdr_contact_count",
    "hotspot_obedience.hotspot_obedience",
    "sequence_adherence.n_violations",
    "clash_metrics.frac_atoms_clashing_1p5A",
    "cdr_torsion_naturalness.H1_length",
    "cdr_torsion_naturalness.H2_length",
    "cdr_torsion_naturalness.H3_length",
)

HOTSPOT_METRICS = (
    "hotspot_sampling.mode",
    "hotspot_sampling.P3_identity",
    "hotspot_sampling.P3_auth_res_id",
    "hotspot_sampling.P3_atom_sasa_A2",
    "hotspot_sampling.P3_distance_to_P1_A",
    "hotspot_sampling.P3_distance_to_P2_A",
    "hotspot_sampling.fixed_hotspots",
)

MIN_ATTEMPTS_FOR_DECISION = 3
MIN_REPLICATES_PER_ARM = 3


def wilson_interval(successes: int, trials: int, z: float = 1.96) -> tuple[float, float]:
    """二项比例的 Wilson score 95% 区间；trials=0 时返回 (0, 1)。"""
    if trials <= 0:
        return (0.0, 1.0)
    phat = successes / trials
    denominator = 1 + z * z / trials
    centre = (phat + z * z / (2 * trials)) / denominator
    margin = z * math.sqrt(phat * (1 - phat) / trials + z * z / (4 * trials * trials)) / denominator
    return (max(0.0, centre - margin), min(1.0, centre + margin))


def assert_criteria(connection: sqlite3.Connection, criteria_id: str) -> None:
    """确认判据集存在，避免静默返回空结果。"""
    row = connection.execute("SELECT 1 FROM criteria_sets WHERE id = ?", (criteria_id,)).fetchone()
    if row is None:
        raise ValueError(f"账本中没有判据集 {criteria_id}（先运行 ingest 阶段注册 criteria）")


def _latest_metric_values(connection: sqlite3.Connection, names: tuple[str, ...]) -> dict[str, dict[str, Any]]:
    """取每个设计每个指标的最新观测值（值 + 状态）。"""
    placeholders = ",".join("?" for _ in names)
    rows = connection.execute(
        f"""
        SELECT m.design_id, m.name, m.value_real, m.value_text, m.status
        FROM metric_observations m
        JOIN (
            SELECT design_id, name, MAX(COALESCE(observed_at, '') || id) AS newest
            FROM metric_observations
            WHERE name IN ({placeholders})
            GROUP BY design_id, name
        ) latest
          ON latest.design_id = m.design_id
         AND latest.name = m.name
         AND latest.newest = COALESCE(m.observed_at, '') || m.id
        """,
        names,
    ).fetchall()
    values: dict[str, dict[str, Any]] = {}
    for row in rows:
        value = row["value_real"] if row["value_real"] is not None else row["value_text"]
        values.setdefault(row["design_id"], {})[row["name"]] = {
            "value": value,
            "status": row["status"],
        }
    return values


def design_rows(connection: sqlite3.Connection, criteria_id: str) -> list[dict[str, Any]]:
    """返回一行一个设计的完整决策视图（含两级判据结果）。"""
    assert_criteria(connection, criteria_id)
    rows = connection.execute(
        """
        SELECT
            d.id AS design_id,
            d.run_id,
            d.example_id,
            d.chain_of_interest,
            d.parent_design_id,
            d.status AS design_status,
            d.structure_artifact_id,
            da.relative_path AS generated_cif_path,
            r.phase,
            r.status AS run_status,
            r.gpu_hours,
            i.id AS input_id,
            i.name AS arm,
            ia.relative_path AS input_cif_path,
            c.id AS config_id,
            ca.relative_path AS resolved_config_path,
            p.passed AS primary_passed,
            s.passed AS secondary_passed
        FROM designs d
        JOIN runs r ON r.id = d.run_id
        JOIN inputs i ON i.id = r.input_id
        JOIN artifacts ia ON ia.id = i.annotated_cif_artifact_id
        JOIN config_snapshots c ON c.id = r.config_id
        JOIN artifacts ca ON ca.id = c.resolved_config_artifact_id
        JOIN artifacts da ON da.id = d.structure_artifact_id
        LEFT JOIN passer_evaluations p ON p.design_id = d.id AND p.criteria_set_id = ?
        LEFT JOIN passer_evaluations s ON s.design_id = d.id AND s.criteria_set_id = ?
        ORDER BY i.name
        """,
        (criteria_id, _secondary_id(connection, criteria_id)),
    ).fetchall()
    metrics = _latest_metric_values(connection, KEY_METRICS + HOTSPOT_METRICS)
    attributes = _input_attributes(connection)
    designs = []
    for row in rows:
        item = dict(row)
        item["metrics"] = metrics.get(item["design_id"], {})
        item["input_attributes"] = attributes.get(item["input_id"], {})
        item["group"] = item["arm"].split("/")[0]
        item["framework"] = item["arm"].split("/", 1)[1]
        item["cdr_length_signature"] = _cdr_signature(item["metrics"])
        designs.append(item)
    return designs


def _cdr_signature(metrics: dict[str, Any]) -> str:
    """把 H1/H2/H3 设计长度拼成签名，例如 7-10-8；缺失记 ?。"""
    parts = []
    for name in (
        "cdr_torsion_naturalness.H1_length",
        "cdr_torsion_naturalness.H2_length",
        "cdr_torsion_naturalness.H3_length",
    ):
        entry = metrics.get(name)
        value = entry["value"] if entry else None
        parts.append(str(int(value)) if isinstance(value, (int, float)) else "?")
    return "-".join(parts)


def _input_attributes(connection: sqlite3.Connection) -> dict[str, dict[str, str]]:
    rows = connection.execute("SELECT input_id, key, value FROM input_attributes").fetchall()
    attributes: dict[str, dict[str, str]] = {}
    for row in rows:
        attributes.setdefault(row["input_id"], {})[row["key"]] = row["value"]
    return attributes


def _secondary_id(connection: sqlite3.Connection, criteria_id: str) -> str:
    """返回用于对照的另一判据集 ID（主/副互换）。"""
    from campaign_common import PRIMARY_CRITERIA_ID, SECONDARY_CRITERIA_ID

    if criteria_id == PRIMARY_CRITERIA_ID:
        other = SECONDARY_CRITERIA_ID
    elif criteria_id == SECONDARY_CRITERIA_ID:
        other = PRIMARY_CRITERIA_ID
    else:
        other = criteria_id
    row = connection.execute("SELECT 1 FROM criteria_sets WHERE id = ?", (other,)).fetchone()
    return other if row else criteria_id


def _aggregate(designs: list[dict[str, Any]], dimension: str, label: str) -> dict[str, Any]:
    """对一组设计计算尝试数、通过率、Wilson 区间与关键指标中位数。"""
    n = len(designs)
    primary = sum(1 for item in designs if item["primary_passed"] == 1)
    secondary = sum(1 for item in designs if item["secondary_passed"] == 1)
    lower, upper = wilson_interval(primary, n)
    gpu_hours = sum(float(item["gpu_hours"] or 0.0) for item in designs)
    per_arm: dict[str, int] = {}
    for item in designs:
        per_arm[item["arm"]] = per_arm.get(item["arm"], 0) + 1
    max_per_arm = max(per_arm.values()) if per_arm else 0

    def median_of(metric: str) -> float | None:
        values = [
            item["metrics"][metric]["value"]
            for item in designs
            if metric in item["metrics"] and isinstance(item["metrics"][metric]["value"], (int, float))
        ]
        if not values:
            return None
        values.sort()
        middle = len(values) // 2
        if len(values) % 2:
            return round(float(values[middle]), 4)
        return round(float((values[middle - 1] + values[middle]) / 2), 4)

    return {
        "dimension": dimension,
        "value": label,
        "n_attempts": len({item["run_id"] for item in designs}),
        "n_designs": n,
        "max_designs_per_arm": max_per_arm,
        "n_passed_primary": primary,
        "pass_rate_primary": round(primary / n, 4) if n else None,
        "pass_rate_ci95_low": round(lower, 4),
        "pass_rate_ci95_high": round(upper, 4),
        "n_passed_secondary": secondary,
        "gpu_hours": round(gpu_hours, 4),
        "passers_per_gpu_hour": round(primary / gpu_hours, 4) if gpu_hours else None,
        "median_min_ipae_coi": median_of("oracle_ppi.min_ipae_coi"),
        "median_ptm_coi": median_of("oracle_ppi.ptm_coi"),
        "median_target_aligned_binder_rmsd": median_of("refolded_target_aligned_binder_rmsd.rmsd"),
        "median_contact_ms": median_of("contact_molecular_surface.contact_ms"),
        "decision_grade": n >= MIN_ATTEMPTS_FOR_DECISION and max_per_arm >= MIN_REPLICATES_PER_ARM,
    }


def arm_stats(connection: sqlite3.Connection, criteria_id: str, dimension: str = "all") -> list[dict[str, Any]]:
    """按维度聚合通过率统计。

    dimension 取值：
        framework        框架类型（7 个）
        hotspot          热点组合（P12 = P1/P2 + 采样 P3；P123 = P1/P2/P3 固定）
        cdr_length       CDR 长度签名（H1-H2-H3）
        arm              单个输入（P12/60E11 这种）
        all              以上全部（默认）
    """
    designs = design_rows(connection, criteria_id)
    requested = {"framework", "hotspot", "cdr_length", "arm"} if dimension == "all" else {dimension}
    stats: list[dict[str, Any]] = []
    if "arm" in requested:
        for arm in sorted({item["arm"] for item in designs}):
            stats.append(_aggregate([item for item in designs if item["arm"] == arm], "arm", arm))
    if "framework" in requested:
        for framework in sorted({item["framework"] for item in designs}):
            stats.append(
                _aggregate([item for item in designs if item["framework"] == framework], "framework", framework)
            )
    if "hotspot" in requested:
        for group in sorted({item["group"] for item in designs}):
            stats.append(
                _aggregate([item for item in designs if item["group"] == group], "hotspot", group)
            )
    if "cdr_length" in requested:
        for signature in sorted({item["cdr_length_signature"] for item in designs}):
            stats.append(
                _aggregate(
                    [item for item in designs if item["cdr_length_signature"] == signature],
                    "cdr_length",
                    signature,
                )
            )
    return stats


def passer_rows(connection: sqlite3.Connection, criteria_id: str) -> list[dict[str, Any]]:
    """返回逐设计的判据证据（实际值、阈值、缺失状态）。"""
    assert_criteria(connection, criteria_id)
    rows = connection.execute(
        """
        SELECT
            pe.id AS passer_evaluation_id,
            d.id AS design_id,
            i.name AS arm,
            pe.passed,
            pe.status AS passer_status,
            pe.evaluated_at,
            c.position,
            c.label,
            c.metric_name,
            c.comparison,
            c.threshold,
            c.missing_policy,
            cr.actual_value,
            cr.status AS result_status,
            cr.passed AS criterion_passed
        FROM passer_evaluations pe
        JOIN designs d ON d.id = pe.design_id
        JOIN runs r ON r.id = d.run_id
        JOIN inputs i ON i.id = r.input_id
        JOIN criterion_results cr ON cr.passer_evaluation_id = pe.id
        JOIN criteria c ON c.id = cr.criterion_id
        WHERE pe.criteria_set_id = ?
        ORDER BY i.name, c.position
        """,
        (criteria_id,),
    ).fetchall()
    return [dict(row) for row in rows]


def refine_candidates(connection: sqlite3.Connection, criteria_id: str) -> list[dict[str, Any]]:
    """筛选可作为 partial diffusion 父本的设计。

    唯一来源是 designs 表（生成产物 *_generated.cif）。AF3 重折叠结构只存在于
    oracle_predictions 表，按构造不会进入本查询；同时显式输出结构来源与
    重折叠证据，便于审计“父本不是 refold 衍生结构”。
    """
    designs = design_rows(connection, criteria_id)
    candidates = []
    for item in designs:
        if item["primary_passed"] != 1:
            continue
        refold = connection.execute(
            """
            SELECT op.id AS prediction_id, oe.role, oa.relative_path AS refolded_cif_path
            FROM oracle_predictions op
            JOIN oracle_evaluations oe ON oe.id = op.evaluation_id
            JOIN artifacts oa ON oa.id = op.structure_artifact_id
            WHERE oe.design_id = ?
            ORDER BY oe.role
            """,
            (item["design_id"],),
        ).fetchall()
        candidates.append(
            {
                "design_id": item["design_id"],
                "arm": item["arm"],
                "run_id": item["run_id"],
                "input_id": item["input_id"],
                "config_id": item["config_id"],
                "parent_design_id": item["parent_design_id"],
                "parent_source": "generated_cif",
                "generated_cif_path": item["generated_cif_path"],
                "generated_cif_original_path": connection.execute(
                    "SELECT original_path FROM artifacts WHERE id = ?", (item["structure_artifact_id"],)
                ).fetchone()[0],
                "refold_derivatives": "; ".join(
                    f"{row['role']}:{row['refolded_cif_path']}" for row in refold
                ),
                "min_ipae_coi": item["metrics"].get("oracle_ppi.min_ipae_coi", {}).get("value"),
                "target_aligned_binder_rmsd": item["metrics"].get(
                    "refolded_target_aligned_binder_rmsd.rmsd", {}
                ).get("value"),
                "ptm_coi": item["metrics"].get("oracle_ppi.ptm_coi", {}).get("value"),
                "contact_ms": item["metrics"].get("contact_molecular_surface.contact_ms", {}).get("value"),
                "cdr_contact_fraction": item["metrics"].get(
                    "antibody_contacts.cdr_contact_fraction", {}
                ).get("value"),
                "hotspot_p3": item["metrics"].get("hotspot_sampling.P3_identity", {}).get("value"),
                "cdr_length_signature": item["cdr_length_signature"],
                "cluster_id": None,
                "cluster_status": "UNASSIGNED",
                "eligible_for_partial_diffusion": False,
                "blocking_reason": "唯一性/聚类未冻结；需先注册 uniqueness 版本并完成聚类",
            }
        )
    return candidates


def design_lineage(connection: sqlite3.Connection, ledger_module: Any, design_id: str) -> dict[str, Any]:
    """单个设计的完整谱系：官方 show_design + 可落地的归档工件路径。

    审计目标：从设计一路回到 annotated CIF、resolved config、生成结构、
    oracle 预测与置信度 JSON，每一步都附 SHA-256 与账本内相对路径。
    """
    payload = ledger_module.show_design(connection, design_id)
    catalog = payload["design"]
    artifacts = {
        "input_cif": catalog["input_cif_path"],
        "resolved_config": catalog["resolved_config_path"],
        "generated_cif": catalog["design_cif_path"],
    }
    rows = connection.execute(
        """
        SELECT oe.role, oe.backend, oe.model, op.id AS prediction_id,
               sa.relative_path AS prediction_cif, sa.sha256 AS prediction_sha256,
               ca.relative_path AS confidence_json, ca.sha256 AS confidence_sha256
        FROM oracle_evaluations oe
        JOIN oracle_predictions op ON op.evaluation_id = oe.id
        JOIN artifacts sa ON sa.id = op.structure_artifact_id
        LEFT JOIN artifacts ca ON ca.id = op.confidence_artifact_id
        WHERE oe.design_id = ?
        ORDER BY oe.role, op.id
        """,
        (design_id,),
    ).fetchall()
    payload["artifacts"] = artifacts
    payload["oracle_predictions"] = [dict(row) for row in rows]
    payload["parent_design_id"] = catalog["parent_design_id"]
    return payload


def ledger_summary(connection: sqlite3.Connection) -> dict[str, Any]:
    """账本规模与完整性概览（导出、报告与交接使用）。"""
    counts: dict[str, Any] = {}
    for table in (
        "campaigns",
        "inputs",
        "config_snapshots",
        "runs",
        "designs",
        "oracle_evaluations",
        "oracle_predictions",
        "metric_observations",
        "criteria_sets",
        "criteria",
        "passer_evaluations",
        "criterion_results",
        "imported_events",
        "artifacts",
    ):
        counts[table] = connection.execute(f"SELECT COUNT(*) FROM {table}").fetchone()[0]
    for table in ("campaign_documents", "run_artifacts", "input_attributes"):
        row = connection.execute(
            "SELECT 1 FROM sqlite_master WHERE type='table' AND name=?", (table,)
        ).fetchone()
        counts[table] = connection.execute(f"SELECT COUNT(*) FROM {table}").fetchone()[0] if row else None
    counts["run_gpu_hours"] = round(
        connection.execute("SELECT COALESCE(SUM(gpu_hours), 0) FROM runs").fetchone()[0], 4
    )
    counts["run_statuses"] = {
        row["status"]: row["n"] for row in connection.execute("SELECT status, COUNT(*) AS n FROM runs GROUP BY status")
    }
    counts["artifact_bytes"] = connection.execute("SELECT COALESCE(SUM(size_bytes), 0) FROM artifacts").fetchone()[0]
    return counts


def metric_status_histogram(connection: sqlite3.Connection) -> list[dict[str, Any]]:
    """各指标观测状态分布：用于显式声明缺失而非把缺失当失败或成功。"""
    rows = connection.execute(
        """
        SELECT name, status, COUNT(*) AS n
        FROM metric_observations
        GROUP BY name, status
        ORDER BY name, status
        """
    ).fetchall()
    return [dict(row) for row in rows]
