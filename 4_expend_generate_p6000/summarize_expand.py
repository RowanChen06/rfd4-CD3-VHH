#!/usr/bin/env python3
"""汇总 4_expend_generate_p6000 的扩大生成 + AF3 指标并做初筛。

p6000 环境下的替代脚本：原 4_expend_generate/summarize_scale.py 依赖旧服务器的
0_campaign_ledger/config/scale_plan.json、campaign.sqlite 与 5×100 批次布局；
本脚本直接读取 p6000 的 canonical 产物（每个 (group,framework) 一个目录）：

    <root>/<P12|P123>/<framework>/inference_metrics/per_example_metrics.csv
    <root>/<P12|P123>/<framework>/run_info.txt
    <root>/<P12|P123>/<framework>/run_status.tsv

候选清单与 run_expand_generate.sh 相同：3_small_generate_eval_p6000/pass_candidates.json
中的 ..._generated.cif 按 (group,framework) 去重后映射回 2_annotated-cif/inputs。

输出：
  <root>/summary_expand_metrics.csv   关键指标（每个 design 1 行，含 gate/decision）
  <root>/summary_expand_full.csv      全部指标列（每个 design 1 行）
  <root>/summary_expand.json          任务级汇总、判据统计、问题列表
  <root>/pass_candidates_expand.json  通过初筛的生成候选 CIF 路径（供后续阶段使用）

判定口径与 3_small_generate_eval_p6000/select_pass_candidates.py 一致：
  antibody: oracle_ppi.min_ipae_coi <= 2.0 且
            refolded_target_aligned_binder_rmsd.rmsd <= 2.0
  ppi:      oracle_ppi.ptm_coi >= 80 且
            oracle_ppi.min_ipae_coi <= 1.5 且
            refolded_target_backbone_aligned_binder_rmsd.rmsd <= 2.5
  两层门控：antibody.all_metrics_present == ppi.all_metrics_present == 1。

用法：
  python3 summarize_expand.py                 # 汇总并输出 pass_candidates_expand.json
  python3 summarize_expand.py --gate antibody
  python3 summarize_expand.py --allow-partial # --only 只跑部分任务时使用
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from datetime import datetime
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from verify_expand_outputs import discover_candidates, is_one  # noqa: E402

DEFAULT_ROOT = Path(__file__).resolve().parent
DEFAULT_INPUT_ROOT = DEFAULT_ROOT.parent / "2_annotated-cif" / "inputs"
DEFAULT_CANDIDATES = DEFAULT_ROOT.parent / "3_small_generate_eval_p6000" / "pass_candidates.json"

GATE_COLUMNS = ("antibody.all_metrics_present", "ppi.all_metrics_present")
REQUIRED_AF3 = (
    "oracle_ppi.overall_plddt",
    "oracle_ppi.ptm_coi",
    "oracle_ppi.min_ipae_coi",
    "refolded_backbone_rmsd.rmsd",
    "refolded_target_aligned_binder_rmsd.rmsd",
    "refolded_target_backbone_aligned_binder_rmsd.rmsd",
    "oracle_apo.apo.overall_plddt",
    "oracle_apo.apo.ptm_coi",
    "refolded_apo_holo_rmsd.apo.rmsd",
)
KEY = (
    "oracle_ppi.overall_plddt",
    "oracle_ppi.overall_ptm",
    "oracle_ppi.plddt_coi",
    "oracle_ppi.ptm_coi",
    "oracle_ppi.min_ipae_coi",
    "oracle_ppi.ipae_coi",
    "oracle_ppi.iptm_coi",
    "refolded_backbone_rmsd.rmsd",
    "refolded_target_aligned_binder_rmsd.rmsd",
    "refolded_target_backbone_aligned_binder_rmsd.rmsd",
    "refolded_apo_holo_rmsd.apo.rmsd",
    "oracle_apo.apo.overall_plddt",
    "oracle_apo.apo.ptm_coi",
    "hotspot_obedience.hotspot_obedience",
    "sequence_adherence.n_violations",
    "contact_molecular_surface.contact_ms",
    "antibody_contacts.cdr_contact_count",
    "antibody_contacts.cdr_contact_fraction",
    "ppi.pass",
    "ppi.all_metrics_present",
    "antibody.pass",
    "antibody.all_metrics_present",
)
KEY_COLUMNS = (
    "group",
    "framework",
    "candidate",
    "task_seed",
    "seed",
    "example_id",
    "designed_structure_path",
    "decision",
) + KEY
CRITERIA = {
    "antibody": {
        "column": "antibody.pass",
        "checks": (
            ("oracle_ppi.min_ipae_coi", "max", 2.0),
            ("refolded_target_aligned_binder_rmsd.rmsd", "max", 2.0),
        ),
    },
    "ppi": {
        "column": "ppi.pass",
        "checks": (
            ("oracle_ppi.ptm_coi", "min", 80.0),
            ("oracle_ppi.min_ipae_coi", "max", 1.5),
            ("refolded_target_backbone_aligned_binder_rmsd.rmsd", "max", 2.5),
        ),
    },
}


def to_float(value) -> float | None:
    if value in (None, ""):
        return None
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return None if math.isnan(number) else number


def check_ok(row: dict, metric: str, op: str, threshold: float) -> bool:
    actual = to_float(row.get(metric))
    if actual is None:
        return False
    return actual <= threshold if op == "max" else actual >= threshold


def criterion_passed(row: dict, spec: dict) -> tuple[bool, bool | None, bool]:
    """返回 (是否通过, 官方 pass 列值, 按阈值重算值)。"""
    recomputed = all(check_ok(row, metric, op, threshold) for metric, op, threshold in spec["checks"])
    official = to_float(row.get(spec["column"]))
    passed = bool(official) if official is not None else recomputed
    return passed, None if official is None else bool(official), recomputed


def decide(gate_ok: bool, antibody_ok: bool, ppi_ok: bool, policy: str) -> str:
    if not gate_ok:
        return "exclude"
    if policy == "both":
        if antibody_ok and ppi_ok:
            return "pass"
        return "review" if (antibody_ok or ppi_ok) else "exclude"
    if policy == "antibody":
        if antibody_ok:
            return "pass"
        return "review" if ppi_ok else "exclude"
    if ppi_ok:
        return "pass"
    return "review" if antibody_ok else "exclude"


def read_status(path: Path) -> dict[str, str]:
    status: dict[str, str] = {}
    if not path.is_file():
        return status
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if "\t" in line:
            key, value = line.split("\t", 1)
            status[key] = value
    return status


def read_run_info(path: Path) -> dict[str, str]:
    info: dict[str, str] = {}
    if not path.is_file():
        return info
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if "=" in line:
            key, value = line.split("=", 1)
            info[key] = value
    return info


def write_csv(path: Path, columns: list[str], rows: list[dict]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def main() -> int:
    parser = argparse.ArgumentParser(description="汇总扩大生成 + AF3 指标并初筛")
    parser.add_argument("--root", type=Path, default=DEFAULT_ROOT, help="输出根目录（默认脚本所在目录）")
    parser.add_argument("--candidates", type=Path, default=DEFAULT_CANDIDATES, help="pass_candidates.json")
    parser.add_argument("--input-root", type=Path, default=DEFAULT_INPUT_ROOT, help="2_annotated-cif/inputs")
    parser.add_argument("--gate", choices=("both", "antibody", "ppi"), default="both")
    parser.add_argument(
        "--pass-out",
        type=Path,
        default=None,
        help="初筛输出 JSON（默认 <root>/pass_candidates_expand.json）",
    )
    parser.add_argument(
        "--allow-partial",
        action="store_true",
        help="允许候选清单中的部分任务尚未产出（用于 --only 冒烟）",
    )
    parser.add_argument(
        "--per-candidate",
        action="store_true",
        help="按生成候选拆任务，读取 <root>/<group>/<framework>/<seedX_repY>/",
    )
    parser.add_argument(
        "--seeds-per-candidate",
        type=int,
        default=0,
        help="读取每个候选的 N 个 seed 任务目录",
    )
    parser.add_argument("--seed-start", type=int, default=42, help="seed 模式下首个候选的起始 seed")
    args = parser.parse_args()

    root = args.root.resolve()
    input_root = args.input_root.resolve()
    candidates = args.candidates.resolve()
    pass_out = (args.pass_out or (root / "pass_candidates_expand.json")).resolve()

    tasks = discover_candidates(
        candidates,
        input_root,
        root,
        None,
        None,
        per_candidate=args.per_candidate,
        seeds_per_candidate=args.seeds_per_candidate,
        seed_start=args.seed_start,
    )
    problems: list[str] = []
    skipped: list[str] = []
    task_summaries: list[dict] = []
    metric_rows: list[dict] = []
    full_rows: list[dict] = []
    passed_paths: set[str] = set()
    totals = {"rows": 0, "gate_pass": 0, "antibody_pass": 0, "ppi_pass": 0,
              "pass": 0, "review": 0, "exclude": 0}

    for task in tasks:
        out: Path = task["out"]
        label = f"{task['group']}/{task['framework']}"
        if args.seeds_per_candidate > 0:
            label = f"{label}/{out.parent.name}/{out.name}"
        elif args.per_candidate:
            label = f"{label}/{out.name}"
        info = read_run_info(out / "run_info.txt")
        status = read_status(out / "run_status.tsv")
        expected = int(info.get("num_replicates", "0") or 0)
        csv_path = out / "inference_metrics" / "per_example_metrics.csv"
        if not out.is_dir():
            if args.allow_partial:
                skipped.append(label)
                print(f"[SKIP] {label}: 任务目录不存在 {out}")
            else:
                message = f"{label}: 任务目录不存在 {out}"
                problems.append(message)
                print(f"[ERROR] {message}")
            continue
        if not csv_path.is_file():
            message = f"{label}: 缺少 {csv_path}"
            problems.append(message)
            print(f"[ERROR] {message}")
            continue
        with csv_path.open(newline="", encoding="utf-8") as handle:
            reader = csv.DictReader(handle)
            fieldnames = reader.fieldnames or []
            rows = list(reader)
        missing_cols = [name for name in REQUIRED_AF3 if name not in fieldnames]
        if missing_cols:
            problems.append(f"{label}: CSV 缺少 AF3 列 {missing_cols}")
        if expected and len(rows) != expected:
            problems.append(f"{label}: CSV {len(rows)} 行，期望 {expected}")
        summary = {
            "group": task["group"],
            "framework": task["framework"],
            "out": str(out),
            "candidate_slug": info.get("candidate_slug", ""),
            "seed": info.get("seed", ""),
            "source_candidates": info.get("source_candidates", ""),
            "expected": expected or len(rows),
            "rows": len(rows),
            "gate_pass": 0,
            "antibody_pass": 0,
            "ppi_pass": 0,
            "pass": 0,
            "review": 0,
            "exclude": 0,
            "exit_code": status.get("exit_code", ""),
            "metrics_csv": str(csv_path),
        }
        for row in rows:
            gate_ok = all(is_one(row.get(column)) for column in GATE_COLUMNS)
            antibody_ok, antibody_official, antibody_recomputed = criterion_passed(
                row, CRITERIA["antibody"]
            )
            ppi_ok, ppi_official, ppi_recomputed = criterion_passed(row, CRITERIA["ppi"])
            for name, official, recomputed in (
                ("antibody.pass", antibody_official, antibody_recomputed),
                ("ppi.pass", ppi_official, ppi_recomputed),
            ):
                if official is not None and official != recomputed:
                    print(f"  [WARN] {label}: {name} 与按当前阈值重算值不一致，以官方列为准")
            decision = decide(gate_ok, antibody_ok, ppi_ok, args.gate)
            design = {
                "group": task["group"],
                "framework": task["framework"],
                "candidate": (
                    out.parent.name
                    if args.seeds_per_candidate > 0
                    else (out.name if args.per_candidate else "")
                ),
                "task_seed": info.get("seed", ""),
                "decision": decision,
            }
            design.update(row)
            metric_rows.append({key: design.get(key, "") for key in KEY_COLUMNS})
            full_rows.append(design)
            totals["rows"] += 1
            summary["gate_pass"] += int(gate_ok)
            summary["antibody_pass"] += int(antibody_ok)
            summary["ppi_pass"] += int(ppi_ok)
            summary[decision] += 1
            if decision == "pass":
                generated = (row.get("designed_structure_path") or "").strip()
                if not generated or not Path(generated).is_file():
                    example_id = str(row.get("example_id", ""))
                    generated = str(
                        out / "inference_samples" / example_id / f"{example_id}_generated.cif"
                    )
                if Path(generated).is_file():
                    passed_paths.add(str(Path(generated).resolve()))
                else:
                    problems.append(f"{label}/{row.get('example_id')}: 无法定位生成 CIF")
        totals["gate_pass"] += summary["gate_pass"]
        totals["antibody_pass"] += summary["antibody_pass"]
        totals["ppi_pass"] += summary["ppi_pass"]
        totals["pass"] += summary["pass"]
        totals["review"] += summary["review"]
        totals["exclude"] += summary["exclude"]
        task_summaries.append(summary)

    columns: list[str] = list(KEY_COLUMNS)
    seen = set(columns)
    for row in full_rows:
        for key in row:
            if key not in seen:
                seen.add(key)
                columns.append(key)
    write_csv(root / "summary_expand_metrics.csv", list(KEY_COLUMNS), metric_rows)
    write_csv(root / "summary_expand_full.csv", columns, full_rows)

    payload = {"inputs": sorted(passed_paths)}
    pass_out.parent.mkdir(parents=True, exist_ok=True)
    pass_out.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

    summary_json = {
        "generated_at": datetime.now().astimezone().isoformat(timespec="seconds"),
        "root": str(root),
        "candidates": str(candidates),
        "gate": args.gate,
        "criteria": {
            name: {"checks": list(spec["checks"]), "column": spec["column"]}
            for name, spec in CRITERIA.items()
        },
        "totals": totals,
        "tasks": task_summaries,
        "skipped_tasks": skipped,
        "problems": problems,
    }
    (root / "summary_expand.json").write_text(
        json.dumps(summary_json, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )

    print(f"[gate={args.gate}] 任务 {len(task_summaries)} 个 / 设计 {totals['rows']} 个")
    print(
        f"  gate_pass={totals['gate_pass']} antibody_pass={totals['antibody_pass']} "
        f"ppi_pass={totals['ppi_pass']}"
    )
    print(f"  pass={totals['pass']} review={totals['review']} exclude={totals['exclude']}")
    print(f"  summary: {root / 'summary_expand.json'}")
    print(f"  pass candidates: {pass_out} ({len(passed_paths)} 个)")
    for problem in problems:
        print(f"  [PROBLEM] {problem}")
    if problems and not args.allow_partial:
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
