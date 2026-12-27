#!/usr/bin/env python3
"""阶段 6（p6000）子代评估审计：行数 / 列基线 / AF3 产物路径 / 关键指标非空率。

替代旧版对阶段5 ``post_eval.py --audit`` 的外部依赖：本脚本完全由当前活动 arm
的 ``refine_plan_p6000.json`` 驱动，不读取阶段5的 plan，因此以后新增
``<mode>/<framework>/<arm>`` 时只要按约定产出 stage5 文件即可自动遍历，不会因
阶段5 plan 未同步而卡住。

检查项（逐 arm，作用于 ``eval_output/evaluation_metrics/per_example_metrics.csv``）：
  1. 行数 == 预期子代数（prod = 父本数×档位数×replicates；smoke = smoke.replicates）；
  2. ``example_id`` 唯一；``designed_structure_path`` 去重后唯一且文件存在；
  3. 必需列齐全：plan.audit.required_columns + key_metrics + path_columns +
     all_metrics_present_columns + keep_criteria/delta_columns 用到的全部列；
  4. ``chain_of_interest`` 全为 plan.audit.chain_of_interest（H_1）；
  5. key_metrics 非空率 >= ``audit.nonnull_min_rate``；
  6. all_metrics_present 列 == 1 的比例 >= ``audit.nonnull_min_rate``；
  7. AF3 产物路径列（af3_ppi / af3_apo 的 refolded.cif 与 confidences.json）全部存在；
  8. 写出完整列清单（expected_columns_children.txt）与审计 JSON（eval_audit.json）。

用法：
    python3 scripts/audit_children.py --mode P12 --framework ADI-98218_seed_10086 \
        --arm seed_44_rep0 --csv <per_example_metrics.csv> --expected 288
    python3 scripts/audit_children.py --mode ... --arm ... --scope smoke
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import refine_paths as rp


def _is_missing(value) -> bool:
    text = str(value if value is not None else "").strip().lower()
    return text in ("", "nan", "none", "null", "na")


def _realpath(value: str) -> str:
    try:
        return str(Path(str(value)).expanduser().resolve())
    except OSError:
        return str(value)


def run(plan: dict, scope: str, csv_path: Path, expected: int,
        out_json: Path, out_columns: Path) -> int:
    audit = plan["audit"]
    rows = rp.read_tsv(csv_path, delimiter=",")
    fails: list[str] = []
    warnings: list[str] = []

    def need(cond: bool, msg: str) -> None:
        if cond:
            print(f"  OK   {msg}")
        else:
            fails.append(msg)
            print(f"  FAIL {msg}")

    print(f"[audit] {plan['arm_key']} scope={scope} csv={csv_path}")
    if len(rows) != expected:
        print(f"  INFO 期望行数来自 --expected/plan={expected}")
    need(len(rows) == expected, f"行数 {len(rows)} == {expected}")

    columns = list(rows[0].keys()) if rows else []
    needed = list(audit["required_columns"]) + list(audit["key_metrics"]) + \
        list(audit["path_columns"]) + list(audit["all_metrics_present_columns"])
    for rule in plan["keep_criteria"]["rules"]:
        needed.append(rule["column"])
        if rule.get("parent_column"):
            needed.append(rule["parent_column"])
    for col in plan["keep_criteria"]["delta_columns"].values():
        needed.append(col)
    # 去重保序
    needed = list(dict.fromkeys(needed))
    missing_cols = [c for c in needed if c not in columns]
    need(not missing_cols, "必需列齐全" if not missing_cols else f"必需列齐全（缺 {missing_cols}）")

    if "example_id" in columns:
        eids = [str(r.get("example_id", "")) for r in rows]
        need(len(set(eids)) == len(eids), f"example_id 唯一（{len(set(eids))}/{len(eids)}）")

    if "designed_structure_path" in columns:
        paths = [str(r.get("designed_structure_path", "")) for r in rows]
        real = [_realpath(p) for p in paths]
        need(len(set(real)) == len(real),
             f"designed_structure_path 解析后唯一（重复 {len(real) - len(set(real))}）")
        absent = [p for p in paths if _is_missing(p) or not Path(p).is_file()]
        need(not absent, f"designed_structure_path 指向的文件全部存在（缺 {len(absent)}）")
        if absent:
            warnings.append(f"designed_structure_path 首个缺失示例：{absent[0]}")

    coi = str(audit.get("chain_of_interest", "H_1"))
    if "chain_of_interest" in columns:
        bad = [str(r.get("chain_of_interest", "")) for r in rows
               if str(r.get("chain_of_interest", "")) != coi]
        need(not bad, f"chain_of_interest 全为 {coi}（异常 {len(bad)} 行）")

    min_rate = float(audit.get("nonnull_min_rate", 0.999))
    nonnull_rate: dict[str, float] = {}
    for col in audit["key_metrics"]:
        if col not in columns:
            continue
        present = sum(1 for r in rows if not _is_missing(r.get(col)))
        rate = present / max(1, len(rows))
        nonnull_rate[col] = round(rate, 6)
        need(rate >= min_rate, f"{col} 非空率 {rate:.1%}（>= {min_rate:.1%}）")

    present_stats: dict[str, dict] = {}
    for col in audit["all_metrics_present_columns"]:
        if col not in columns:
            continue
        vals = [0 if _is_missing(r.get(col)) else int(rp.as_float(r.get(col), 0.0)) for r in rows]
        ok_n = sum(1 for v in vals if v == 1)
        rate = ok_n / max(1, len(rows))
        present_stats[col] = {"ok": ok_n, "total": len(rows), "rate": round(rate, 6)}
        need(rate >= min_rate, f"{col} == 1 比例 {ok_n}/{len(rows)} ({rate:.1%})")

    path_stats: dict[str, dict] = {}
    for col in audit["path_columns"]:
        if col not in columns:
            continue
        absent = [str(r.get(col, "")) for r in rows
                  if _is_missing(r.get(col)) or not Path(str(r.get(col, ""))).is_file()]
        path_stats[col] = {"n": len(rows), "missing": len(absent),
                           "first_missing": absent[:3]}
        need(not absent, f"{col} 指向的 AF3 产物全部存在（缺 {len(absent)}）")
        if absent:
            warnings.append(f"{col} 首个缺失示例：{absent[0]}")

    for name, col in (("antibody", "antibody.pass"), ("ppi", "ppi.pass")):
        if col in columns:
            n_pass = sum(1 for r in rows
                         if not _is_missing(r.get(col)) and rp.as_float(r.get(col)) == 1.0)
            print(f"  INFO {col} 通过 {n_pass}/{len(rows)}")

    pass_flag = not fails
    payload = {
        "version": "eval_audit_v2",
        "plan": {"path": plan.get("_plan_path") or str(rp.plan_path_of()),
                 "version": plan["version"]},
        "arm": {"mode": plan["mode"], "framework": plan["framework"], "arm": plan["arm"],
                "arm_key": plan["arm_key"]},
        "scope": scope,
        "csv": str(csv_path),
        "rows": len(rows),
        "expected": expected,
        "columns": len(columns),
        "column_names": columns,
        "pass": pass_flag,
        "fails": fails,
        "warnings": warnings,
        "nonnull_rate": nonnull_rate,
        "all_metrics_present": present_stats,
        "path_columns": path_stats,
        "chain_of_interest": coi,
        "keep_criteria_id": plan["keep_criteria"]["id"],
    }
    rp.write_json(out_json, payload)
    out_columns.parent.mkdir(parents=True, exist_ok=True)
    out_columns.write_text("\n".join(columns) + "\n", encoding="utf-8")
    print(f"  INFO 列基线（{len(columns)} 列）→ {rp.relative(out_columns)}")
    print(f"  INFO 审计 JSON → {rp.relative(out_json)}")
    if not pass_flag:
        for f in fails:
            print(f"  FAIL {f}", file=sys.stderr)
        rp.die(f"{plan['arm_key']}: 评估审计失败（{len(fails)} 项）")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--plan", type=Path, default=rp.DEFAULT_PLAN)
    parser.add_argument("--mode", default=None)
    parser.add_argument("--framework", default=None)
    parser.add_argument("--arm", default=None)
    parser.add_argument("--scope", choices=("prod", "smoke"), default="prod")
    parser.add_argument("--csv", type=Path, default=None,
                        help="待审计的 per_example_metrics.csv（默认取当前 arm 的 METRICS）")
    parser.add_argument("--expected", type=int, default=None,
                        help="预期行数（默认按 plan 计算）")
    parser.add_argument("--json-out", type=Path, default=None)
    parser.add_argument("--columns-out", type=Path, default=None)
    args = parser.parse_args()

    plans = rp.iter_selected(args.plan, args.mode, args.framework, args.arm)
    if len(plans) > 1 and (args.csv is not None or args.json_out is not None
                           or args.columns_out is not None or args.expected is not None):
        rp.die("多 arm 审计时不能同时指定 --csv/--expected/--json-out/--columns-out；"
               "请用 --mode/--framework/--arm 精确到单个 arm")
    rc = 0
    for plan in plans:
        pp = rp.paths(plan, args.scope)
        csv_path = args.csv or (pp["METRICS"] / "per_example_metrics.csv")
        if not csv_path.is_file():
            rp.die(f"缺少待审计 CSV：{csv_path}")
        expected = (args.expected if args.expected is not None
                    else rp.expected_children(plan, args.scope))
        out_json = args.json_out or (pp["REPORT"] / plan["audit"]["json_out"])
        out_columns = args.columns_out or (pp["REPORT"] / plan["audit"]["expected_columns_out"])
        rc = run(plan, args.scope, csv_path, expected, out_json, out_columns)
    return rc


if __name__ == "__main__":
    raise SystemExit(main())
