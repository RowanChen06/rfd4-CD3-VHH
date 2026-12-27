#!/usr/bin/env python3
"""步骤 10：父子对比 + 保留判据（``keep = any(6)``）。

唯一映射是 ``eval_inputs/<dataset>/_manifest.tsv``：
``child_example_id ↔ design_id/ftag/replicate``。评估 CSV 的
``designed_structure_path`` 末段就是 ``<child_example_id>_generated.cif``，
据此 join，**不**用 ``rep017 vs rep17`` 之类的字符串猜测，也不解析 hash 后缀。

判据与 delta 全部来自 ``plan.keep_criteria``（6 条 OR）：
    ipae        子代 < 父本
    rmsd        子代 < 父本
    pass_flip   子代=1 且 父本=0
    hbond       子代 > 父本
    saltbridge  子代 > 父本
    pistack     子代 > 父本
delta 符号统一为 ``子代 - 父本``：ipae/rmsd 越负越好，ptm/plddt/交互计数越正越好。

动态臂：默认遍历自动发现的全部 arm，可用 ``--mode/--framework/--arm`` 过滤。
父本过滤：环境变量 ``CD3_REFINE_PARENTS`` 非空时只对比所选父本，并在
``compare_summary.json`` 记录 ``parent_filter``（tokens / parent_ids / 父本池大小）。

产出（每个 arm 的 reports/ 下）：
    offspring_vs_parent.csv   逐条比较
    refined_keepers.tsv       仅 keep==1，按 n_reasons↓ / d_ipae↑ / d_rmsd↑
    compare_summary.json      按档位/父本/判据的计数 + 输入 sha256

用法：
    python3 scripts/compare_offspring.py
    python3 scripts/compare_offspring.py --scope smoke
    python3 scripts/compare_offspring.py --mode P12 --framework ADI-98218_seed_10086 --arm seed_44_rep0
"""

from __future__ import annotations

import argparse
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import refine_paths as rp

BASE_COLUMNS = ["mode", "framework", "arm",
                "parent_id", "design_id", "ftag", "fraction", "replicate",
                "child_example_id", "child_cif_path"]

# 判据/排序用到的父本基线（parents.tsv 列名 → 评估 CSV 列名）
PARENT_TO_METRIC = {
    "base_min_ipae_coi": "oracle_ppi.min_ipae_coi",
    "base_rmsd": "refolded_target_aligned_binder_rmsd.rmsd",
    "base_ptm_coi": "oracle_ppi.ptm_coi",
    "base_plddt": "oracle_ppi.plddt_coi",
    "base_antibody_pass": "antibody.pass",
    "base_hbond": "interchain_interactions.hbond_atom_pair_count_coi",
    "base_saltbridge": "interchain_interactions.saltbridge_residue_pair_count_coi",
    "base_pistack": "interchain_interactions.pistack_residue_pair_count_coi",
}
PARENT_TO_METRIC_REVERSE = {v: k for k, v in PARENT_TO_METRIC.items()}
# 输出用的简短名（判据 id ↔ 指标 ↔ 输出前缀）
SHORT = {
    "oracle_ppi.min_ipae_coi": ("ipae", "min_ipae_coi"),
    "refolded_target_aligned_binder_rmsd.rmsd": ("rmsd", "rmsd"),
    "oracle_ppi.ptm_coi": ("ptm", "ptm_coi"),
    "oracle_ppi.plddt_coi": ("plddt", "plddt"),
    "antibody.pass": ("pass", "antibody_pass"),
    "interchain_interactions.hbond_atom_pair_count_coi": ("hbond", "hbond"),
    "interchain_interactions.saltbridge_residue_pair_count_coi": ("saltbridge", "saltbridge"),
    "interchain_interactions.pistack_residue_pair_count_coi": ("pistack", "pistack"),
}


def _key_from_path(path: str) -> str:
    name = Path(str(path)).name
    suffix = "_generated.cif"
    return name[: -len(suffix)] if name.endswith(suffix) else Path(name).stem


def _eval_rows(metrics_csv: Path) -> dict[str, dict]:
    if not metrics_csv.is_file():
        rp.die(f"缺少评估结果：{metrics_csv}（先跑 aggregate）")
    rows = rp.read_tsv(metrics_csv, delimiter=",")
    by_key: dict[str, dict] = {}
    for row in rows:
        key = _key_from_path(row.get("designed_structure_path", ""))
        if not key:
            key = str(row.get("example_id", "")).rsplit("_", 1)[0]
        if key in by_key:
            rp.die(f"评估 CSV 存在重复 designed_structure_path：{key}")
        by_key[key] = row
    return by_key


def _num(row: dict, column: str) -> float:
    return rp.as_float(row.get(column))


def _fmt(value: float, digits: int = 6) -> str:
    return "" if value != value else f"{value:.{digits}f}"


def _median(values: list[float]) -> float | None:
    clean = sorted(v for v in values if v == v)
    if not clean:
        return None
    mid = len(clean) // 2
    if len(clean) % 2:
        return round(clean[mid], 6)
    return round((clean[mid - 1] + clean[mid]) / 2, 6)


def process(plan: dict, scope: str) -> None:
    pp = rp.paths(plan, scope)
    all_parents = rp.read_tsv(pp["PARENTS_TSV"], delimiter="\t")
    if scope == "smoke":
        parents_in_scope = [rp.smoke_parent_row(plan)]
    else:
        parents_in_scope = rp.active_parent_rows(plan, "prod")
    parent_by_design = {r["design_id"]: r for r in all_parents}
    manifest_path = pp["EVAL_FARM"] / "_manifest.tsv"
    manifest = rp.read_tsv(manifest_path, delimiter="\t")
    metrics_csv = pp["METRICS"] / "per_example_metrics.csv"
    eval_by_key = _eval_rows(metrics_csv)

    rules = plan["keep_criteria"]["rules"]
    rule_ids = [r["id"] for r in rules]
    delta_spec = plan["keep_criteria"]["delta_columns"]

    rows: list[dict] = []
    missing: list[str] = []
    for m in manifest:
        eid = m["child_example_id"]
        ev = eval_by_key.get(eid)
        parent = parent_by_design.get(m["parent_design_id"] or m["design_id"])
        if parent is None:
            rp.die(f"{eid}: 找不到父本 {m['parent_design_id']!r}")
        if ev is None:
            missing.append(eid)
            continue

        out: dict = {
            "mode": m.get("mode", plan["mode"]),
            "framework": m.get("framework", plan["framework"]),
            "arm": m.get("arm", plan["arm"]),
            "parent_id": parent["parent_id"],
            "design_id": m["design_id"],
            "ftag": m["ftag"],
            "fraction": m["fraction"],
            "replicate": m["replicate"],
            "child_example_id": eid,
            "child_cif_path": m["child_cif_path"],
        }
        n_missing_metrics = 0
        for parent_col, metric in PARENT_TO_METRIC.items():
            short = SHORT[metric][1]
            pv = _num(parent, parent_col)
            ov = _num(ev, metric)
            if ov != ov:
                n_missing_metrics += 1
            out[f"parent_{short}"] = _fmt(pv)
            out[f"off_{short}"] = _fmt(ov)
            out[f"d_{SHORT[metric][0]}"] = _fmt(ov - pv)
        out["n_missing_metrics"] = str(n_missing_metrics)

        keep_flags: list[bool] = []
        for rule in rules:
            metric = rule["column"]
            ov = _num(ev, metric)
            if rule["op"] == "eq" and rule.get("parent_column"):
                # pass_flip：子代==1 且父本==0
                pv = _num(parent, PARENT_TO_METRIC_REVERSE[rule["parent_column"]])
                ok = (ov == float(rule["value"])) and (pv == float(rule["parent_value"]))
            else:
                pv = _num(parent, PARENT_TO_METRIC_REVERSE[metric])
                ok = False
                if ov == ov and pv == pv:
                    if rule["op"] == "lt":
                        ok = ov < pv
                    elif rule["op"] == "gt":
                        ok = ov > pv
                    elif rule["op"] == "eq":
                        ok = ov == float(rule["value"])
            out[f"keep_{rule['id']}"] = "1" if ok else "0"
            keep_flags.append(ok)

        keep = any(keep_flags)
        reasons = [rid for rid, ok in zip(rule_ids, keep_flags) if ok]
        out["keep"] = "1" if keep else "0"
        out["n_reasons"] = str(len(reasons))
        out["keep_reasons"] = ";".join(reasons)
        rows.append(out)

    if missing:
        rp.die(f"{len(missing)} 个子代在评估 CSV 中缺失，例如 {missing[:5]}")

    # ---- 断言 -------------------------------------------------------------
    expected = len(manifest)
    if len(rows) != expected:
        rp.die(f"对比行数 {len(rows)} != manifest {expected}")
    bad_parent = [r["child_example_id"] for r in rows if not r["parent_id"]]
    if bad_parent:
        rp.die(f"{len(bad_parent)} 行 parent_id 为空/NaN，例如 {bad_parent[:5]}")
    per_parent = Counter(r["design_id"] for r in rows)
    per_ftag = Counter(r["ftag"] for r in rows)
    if scope == "prod":
        n_ftag = len(rp.fractions(plan))
        n_parent = len(parents_in_scope)
        reps = int(plan["sweep"]["replicates"])
        expect_tags = {f["tag"] for f in rp.fractions(plan)}
    else:
        n_ftag = 1
        n_parent = 1
        reps = int(plan["smoke"]["replicates"])
        expect_tags = {plan["smoke"]["ftag"]}
    for design, count in per_parent.items():
        if count != n_ftag * reps:
            rp.die(f"父本 {design} 行数 {count} != {n_ftag}×{reps}")
    for tag, count in per_ftag.items():
        if count != n_parent * reps:
            rp.die(f"档位 {tag} 行数 {count} != {n_parent}×{reps}")
    if set(per_ftag) != expect_tags:
        rp.die(f"档位集合不符：{sorted(per_ftag)}（预期 {sorted(expect_tags)}）")

    # keep == any(6) 自洽（独立重算）
    for r in rows:
        flags = [r[f"keep_{rid}"] == "1" for rid in rule_ids]
        if (r["keep"] == "1") != any(flags) or int(r["n_reasons"]) != sum(flags):
            rp.die(f"{r['child_example_id']}: keep/n_reasons 与 6 条判据不自洽")

    # ---- 输出 -------------------------------------------------------------
    columns = list(BASE_COLUMNS)
    for _, metric in PARENT_TO_METRIC.items():
        short = SHORT[metric][1]
        columns += [f"parent_{short}", f"off_{short}"]
    columns += list(delta_spec.keys())
    columns += [f"keep_{rid}" for rid in rule_ids]
    columns += ["keep", "n_reasons", "keep_reasons", "n_missing_metrics"]

    report = pp["REPORT"]
    report.mkdir(parents=True, exist_ok=True)
    cmp_csv = report / "offspring_vs_parent.csv"
    rp.write_csv(cmp_csv, rows, columns)

    keepers = [r for r in rows if r["keep"] == "1"]
    keepers.sort(key=lambda r: (-int(r["n_reasons"]),
                                rp.as_float(r["d_ipae"], 1e9),
                                rp.as_float(r["d_rmsd"], 1e9)))
    keeper_columns = ["rank"] + columns
    keeper_rows = []
    for idx, r in enumerate(keepers, start=1):
        keeper_rows.append({"rank": str(idx), **r})
    keep_tsv = report / "refined_keepers.tsv"
    rp.write_tsv(keep_tsv, keeper_rows, keeper_columns)

    by_fraction = {}
    for frac in rp.fractions(plan):
        tag = frac["tag"]
        subset = [r for r in rows if r["ftag"] == tag]
        by_fraction[tag] = {
            "fraction": frac["value"],
            "steps": round(float(frac["value"]) * int(plan["sweep"]["nsteps"])),
            "n": len(subset),
            "keep": sum(1 for r in subset if r["keep"] == "1"),
            "keep_rate": round(sum(1 for r in subset if r["keep"] == "1") / max(1, len(subset)), 4),
            "criteria": {rid: sum(1 for r in subset if r[f"keep_{rid}"] == "1")
                         for rid in rule_ids},
            "median_d_ipae": _median([rp.as_float(r["d_ipae"]) for r in subset]),
            "median_d_rmsd": _median([rp.as_float(r["d_rmsd"]) for r in subset]),
            "median_d_ptm": _median([rp.as_float(r["d_ptm"]) for r in subset]),
        }
    by_parent = {}
    for row in parents_in_scope:
        subset = [r for r in rows if r["design_id"] == row["design_id"]]
        by_parent[row["parent_id"]] = {
            "mode": row.get("mode", plan["mode"]),
            "framework": row.get("framework", plan["framework"]),
            "arm": row.get("arm", plan["arm"]),
            "design_id": row["design_id"],
            "n": len(subset),
            "keep": sum(1 for r in subset if r["keep"] == "1"),
            "n_any_metric_missing": sum(1 for r in subset if int(r["n_missing_metrics"]) > 0),
            "criteria": {rid: sum(1 for r in subset if r[f"keep_{rid}"] == "1")
                         for rid in rule_ids},
        }
    parent_all_antibody_pass = all(
        rp.as_bool01(r["base_antibody_pass"]) == 1 for r in parents_in_scope)
    summary = {
        "version": "compare_summary_v2",
        "scope": scope,
        "arm": {"mode": plan["mode"], "framework": plan["framework"], "arm": plan["arm"],
                "arm_key": plan["arm_key"]},
        "plan": {"path": plan.get("_plan_path") or str(rp.plan_path_of()),
                 "version": plan["version"],
                 "keep_criteria_id": plan["keep_criteria"]["id"]},
        "parent_filter": {
            "tokens": rp.parent_filter_tokens(),
            "parent_ids": [r["parent_id"] for r in parents_in_scope],
            "n_parents_in_pool": len(all_parents),
        },
        "n_parents": len(parents_in_scope),
        "n_children": len(rows),
        "keep_count": len(keepers),
        "drop_count": len(rows) - len(keepers),
        "keep_rate": round(len(keepers) / max(1, len(rows)), 4),
        "keep_rate_of_decided": round(len(keepers) / max(1, len(keepers) + (len(rows) - len(keepers))), 4),
        "parent_all_pass": parent_all_antibody_pass,
        "pass_flip_structurally_impossible": parent_all_antibody_pass,
        "criteria": {rid: sum(1 for r in rows if r[f"keep_{rid}"] == "1") for rid in rule_ids},
        "criteria_ids": rule_ids,
        "relation": plan["keep_criteria"]["relation"],
        "n_rows_with_missing_metrics": sum(1 for r in rows if int(r["n_missing_metrics"]) > 0),
        "by_fraction": by_fraction,
        "by_parent": by_parent,
        "inputs": {
            "manifest": {"path": str(manifest_path), "sha256": rp.sha256_of(manifest_path)},
            "metrics_csv": {"path": str(metrics_csv), "sha256": rp.sha256_of(metrics_csv)},
            "parents_tsv": {"path": str(pp["PARENTS_TSV"]),
                            "sha256": rp.sha256_of(pp["PARENTS_TSV"])},
        },
        "outputs": {"offspring_vs_parent": str(cmp_csv), "refined_keepers": str(keep_tsv)},
    }
    rp.write_json(report / "compare_summary.json", summary)

    print(f"OK {plan['arm_key']} children={len(rows)} keep={len(keepers)} "
          f"drop={len(rows) - len(keepers)} keep_rate={summary['keep_rate']:.4f}")
    print(f"   {rp.relative(cmp_csv)}")
    print(f"   {rp.relative(keep_tsv)}")
    print(f"   {rp.relative(report / 'compare_summary.json')}")
    for rid in rule_ids:
        print(f"   criterion {rid:>11}: {summary['criteria'][rid]:>4}")
    for tag, stat in by_fraction.items():
        print(f"   {tag} ({stat['steps']} 步) n={stat['n']} keep={stat['keep']} "
              f"median d_ipae={stat['median_d_ipae']} d_rmsd={stat['median_d_rmsd']}")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--plan", type=Path, default=rp.DEFAULT_PLAN)
    parser.add_argument("--mode", default=None)
    parser.add_argument("--framework", default=None)
    parser.add_argument("--arm", default=None)
    parser.add_argument("--scope", choices=("prod", "smoke"), default="prod")
    args = parser.parse_args()

    for plan in rp.iter_selected(args.plan, args.mode, args.framework, args.arm):
        process(plan, args.scope)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
