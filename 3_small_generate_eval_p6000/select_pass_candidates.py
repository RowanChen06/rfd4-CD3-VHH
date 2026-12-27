#!/usr/bin/env python3
"""从 3_small_generate_eval_p6000 的 per_example_metrics.csv 中筛出通过初筛的候选。

目录按 "<root>/<P12|P123>/<framework>/seed_<seed>/" 组织：每个 seed 目录是 1 个任务
（默认 5 个 seed（43 44 45 46 47）x 7 个 replicate = 每框架每组 35 个候选）。

判定口径与 RFD4-Proteina v0.0.3 内置 PassCriterionMetric 完全一致，阈值来源：
  configs/metrics/pass_criteria/all_pass_criteria.yaml  -> antibody / ppi 两条
  以及 CD3-VHH_RFD4-Proteina设计与筛选流程.md 第 6 节（antibody 判据）

三层判定：
  1) 门控：ppi.all_metrics_present == 1 且 antibody.all_metrics_present == 1，
     否则说明 AF3 oracle 未真正执行，pass=0 是假阴性，不可采信；
  2) 判据：antibody / ppi 两套阈值逐项检查，同时与 CSV 里的 pass 列交叉校验；
  3) 口径：--gate both|antibody|ppi 决定"扩大生产"的入选标准（默认 both，最严）。

输出一个精简 JSON（pass_candidates.json），只列出通过初筛的生成候选：
  {
    "inputs": [
      "/abs/.../3_small_generate_eval_p6000/P123/h-NbBCII10/seed_45/inference_samples/.../CD3__h-NbBCII10__P123_rep4_generated.cif"
    ]
  }
  inputs 为通过当前 --gate 口径的生成候选在 3_small_generate_eval_p6000 内的
  generated CIF 绝对路径（取自 CSV 的 designed_structure_path 或 inference_samples 布局），
  去重后按字典序排序。未通过候选只输出命令行统计，不写入 JSON。

用法：
  python3 select_pass_candidates.py
  python3 select_pass_candidates.py --gate antibody
  python3 select_pass_candidates.py --root /path/to/3_small_generate_eval_p6000 --out x.json
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path

DEFAULT_ROOT = Path(__file__).resolve().parent
DEFAULT_OUT = "pass_candidates.json"
BATCHES = ("P12", "P123")

# 与 all_pass_criteria.yaml 保持一致（column 为 RFD4 写出的官方 pass 列）
CRITERIA = {
    "antibody": {
        "column": "antibody.pass",
        "required_tags_any": ["antibody"],
        "source": "all_pass_criteria.yaml:antibody + 流程文档第 6 节",
        "checks": [
            {"metric": "oracle_ppi.min_ipae_coi", "op": "max", "threshold": 2.0},
            {"metric": "refolded_target_aligned_binder_rmsd.rmsd", "op": "max", "threshold": 2.0},
        ],
    },
    "ppi": {
        "column": "ppi.pass",
        "required_tags_any": ["ppi_refolding"],
        "source": "all_pass_criteria.yaml:ppi",
        "checks": [
            {"metric": "oracle_ppi.ptm_coi", "op": "min", "threshold": 80.0},
            {"metric": "oracle_ppi.min_ipae_coi", "op": "max", "threshold": 1.5},
            {"metric": "refolded_target_backbone_aligned_binder_rmsd.rmsd", "op": "max", "threshold": 2.5},
        ],
    },
}

GATE_CHECKS = (
    ("ppi.all_metrics_present", 1.0),
    ("antibody.all_metrics_present", 1.0),
)


def to_float(value):
    """把 CSV 单元格转成 float；空值/非数值/NaN 返回 None。"""
    if value is None or value == "":
        return None
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return None if math.isnan(number) else number


def run_check(metric: str, actual, op: str, threshold: float) -> dict:
    """执行单条阈值检查，margin>0 表示有余量，<0 表示超标程度。"""
    if actual is None:
        return {
            "metric": metric, "actual": None, "op": op, "threshold": threshold,
            "ok": False, "margin": None, "note": "指标缺失或非数值",
        }
    if op == "max":
        ok, margin = actual <= threshold, threshold - actual
    elif op == "max_exclusive":
        ok, margin = actual < threshold, threshold - actual
    elif op == "min":
        ok, margin = actual >= threshold, actual - threshold
    else:
        raise ValueError(f"未知比较方式: {op}")
    return {
        "metric": metric, "actual": round(actual, 4), "op": op,
        "threshold": threshold, "ok": ok, "margin": round(margin, 4),
    }


def read_rows(csv_path: Path) -> tuple[list[dict], list[str]]:
    """读取任务 CSV 的全部候选行（大规模 N>1 时会有多行）。"""
    problems: list[str] = []
    try:
        with csv_path.open(newline="", encoding="utf-8") as handle:
            rows = [row for row in csv.DictReader(handle) if any((v or "").strip() for v in row.values())]
    except OSError as exc:
        return [], [f"{csv_path}: 读取失败 {exc}"]
    if not rows:
        problems.append(f"{csv_path}: 没有数据行")
    return rows, problems


def resolve_generated_cif(task_dir: Path, row: dict, example_id: str) -> str | None:
    """定位某个生成候选在 3_small_generate_eval_p6000 内的 generated CIF。"""
    generated = (row.get("designed_structure_path") or "").strip()
    generated_path = Path(generated) if generated else None
    if generated_path is None or not generated_path.is_file():
        generated_path = task_dir / "inference_samples" / example_id / f"{example_id}_generated.cif"
    return str(generated_path.resolve()) if generated_path.is_file() else None


def evaluate_criterion(row: dict, spec: dict) -> tuple[dict, list[str]]:
    """逐项检查一套判据，并与官方 pass 列交叉校验。"""
    warnings: list[str] = []
    checks = [run_check(**check, actual=to_float(row.get(check["metric"]))) for check in spec["checks"]]
    recomputed = all(item["ok"] for item in checks)
    column = spec.get("column")
    column_value = to_float(row.get(column)) if column else None
    if column and column_value is None:
        warnings.append(f"缺少官方判定列 {column}，使用脚本重算值")
    elif column is not None and bool(column_value) != recomputed:
        warnings.append(f"{column}={column_value:g} 与按当前阈值重算的 {int(recomputed)} 不一致，请核对阈值版本")
    passed = bool(column_value) if column_value is not None else recomputed
    return {
        "passed": passed,
        "official_column": column,
        "official_value": column_value,
        "recomputed_pass": recomputed,
        "checks": checks,
        "source": spec["source"],
    }, warnings


def evaluate_gate(row: dict) -> dict:
    checks = []
    for column, expected in GATE_CHECKS:
        actual = to_float(row.get(column))
        checks.append({
            "metric": column, "actual": actual, "expected": expected,
            "ok": actual is not None and actual == expected,
            "note": None if actual is not None else "列缺失",
        })
    return {"passed": all(item["ok"] for item in checks), "checks": checks}


def decide(gate_ok: bool, antibody_ok: bool, ppi_ok: bool, policy: str) -> tuple[str, str, str]:
    """返回 (decision, basis, reason)。decision: pass / review / exclude。"""
    if not gate_ok:
        return "exclude", "gate_failed", "oracle 指标不完整（all_metrics_present != 1），pass 列不可采信"
    if policy == "both":
        if antibody_ok and ppi_ok:
            return "pass", "antibody+ppi", "antibody 与 ppi 双判据均通过"
        if antibody_ok or ppi_ok:
            return "review", "partial", "仅单套判据通过，另一套未过，需人工确认"
        return "exclude", "neither", "两套判据均未通过"
    if policy == "antibody":
        if antibody_ok:
            return "pass", "antibody", "antibody 判据通过（流程文档口径）"
        return ("review" if ppi_ok else "exclude"), ("ppi_only" if ppi_ok else "antibody_failed"), \
            ("仅 ppi 通过，antibody 判据未过" if ppi_ok else "antibody 判据未通过")
    if ppi_ok:
        return "pass", "ppi", "ppi 判据通过"
    return ("review" if antibody_ok else "exclude"), ("antibody_only" if antibody_ok else "ppi_failed"), \
        ("仅 antibody 通过，ppi 判据未过" if antibody_ok else "ppi 判据未通过")


def main() -> int:
    parser = argparse.ArgumentParser(description="筛选通过 RFD4 初筛判据的候选，输出 JSON")
    parser.add_argument("--root", type=Path, default=DEFAULT_ROOT,
                        help="3_small_generate_eval_p6000 根目录（动态遍历 P12/P123 下全部框架与 seed）")
    parser.add_argument("--out", default=DEFAULT_OUT, help="输出 JSON 路径（相对 root 或绝对路径）")
    parser.add_argument("--gate", choices=("both", "antibody", "ppi"), default="both",
                        help="扩大生产的入选口径，默认 both（最严）")
    args = parser.parse_args()

    root = args.root.resolve()
    out_path = Path(args.out)
    if not out_path.is_absolute():
        out_path = root / out_path
    if not root.is_dir():
        print(f"[ERROR] 根目录不存在: {root}")
        return 2

    problems: list[str] = []
    tasks = []  # (batch, framework, seed_label, task_dir, csv_path)
    for batch in BATCHES:
        batch_dir = root / batch
        if not batch_dir.is_dir():
            problems.append(f"{batch}: 分区目录缺失")
            continue
        for framework_dir in sorted(p for p in batch_dir.iterdir() if p.is_dir() and not p.name.startswith("_")):
            framework = framework_dir.name
            seed_dirs = sorted(p for p in framework_dir.iterdir()
                               if p.is_dir() and p.name.startswith("seed_"))
            if not seed_dirs:
                problems.append(f"{batch}/{framework}: 未找到 seed_* 子目录")
                continue
            for seed_dir in seed_dirs:
                csv_path = seed_dir / "inference_metrics" / "per_example_metrics.csv"
                if not csv_path.is_file():
                    problems.append(f"{batch}/{framework}/{seed_dir.name}: "
                                    f"缺少 {csv_path.relative_to(root)}")
                    continue
                tasks.append((batch, framework, seed_dir.name, seed_dir, csv_path))

    n_candidates = 0
    passed_paths: set[str] = set()
    count_review = 0
    count_exclude = 0
    for batch, framework, seed_label, task_dir, csv_path in tasks:
        label = f"{batch}/{framework}/{seed_label}"
        rows, row_problems = read_rows(csv_path)
        problems.extend(row_problems)
        for row in rows:
            n_candidates += 1
            gate = evaluate_gate(row)
            criteria, warnings = {}, []
            for name, spec in CRITERIA.items():
                detail, crit_warnings = evaluate_criterion(row, spec)
                criteria[name] = detail
                warnings.extend(crit_warnings)
            decision = decide(
                gate["passed"], criteria["antibody"]["passed"], criteria["ppi"]["passed"], args.gate)[0]
            for warning in warnings:
                print(f"  [WARN] {label}: {warning}")
            if decision == "review":
                count_review += 1
            elif decision == "exclude":
                count_exclude += 1
            else:
                example_id = (row.get("example_id") or f"CD3__{framework}__{batch}").strip()
                generated_cif = resolve_generated_cif(task_dir, row, example_id)
                if generated_cif is None:
                    problems.append(f"{label}/{example_id}: 无法定位生成 CIF")
                else:
                    passed_paths.add(generated_cif)

    inputs = sorted(passed_paths)
    payload = {"inputs": inputs}
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

    print(f"[gate={args.gate}] 任务 {len(tasks)} 个 / 候选 {n_candidates} 个")
    print(f"  pass={len(inputs)}  review={count_review}  exclude={count_exclude}")
    for path in inputs:
        print(f"  [PASS] {path}")
    print(f"写出 {out_path}")
    if problems:
        print(f"问题 {len(problems)} 项：")
        for problem in problems:
            print("  -", problem)
    return 0 if not problems else 1


if __name__ == "__main__":
    raise SystemExit(main())
