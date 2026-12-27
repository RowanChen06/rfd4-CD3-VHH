#!/usr/bin/env python3
"""步骤 1：按 plan 的父本规则从 stage5 结果选出父本 → 每个 arm 的 ``parents.tsv``。

动态臂：不写死 mode/framework/arm；默认遍历 ``refine_paths.py`` 自动发现的全部
arm，可用 ``--mode/--framework/--arm`` 过滤。

规则（全部来自 ``config/refine_plan_p6000.json``，脚本不内联门槛）：
  1. 硬条件 ``parent_selection.require``：当前为 ``antibody.pass == 1``；
  2. 首选 ``parent_selection.prefer``：``is_representative == 1``；
  3. 若 1∩2 为空，按 ``fallback=all_passers`` 降级为全部 require 通过者，
     落盘 ``selection_tier=fallback_all_passers`` 与 ``fallback_reason``；
  4. 按 ``order`` 排序（ipae↑ → rmsd↑ → ptm↓，末位 design_id 兜底）；
  5. ``k_mode=up_to``：每个 arm 最多取 ``k`` 个，不足时取全部（须 ``>= min_k``）。

关联一律走 ``design_id``：**禁止**用 example_id 或零填充的 rep 字符串拼接。
每个父本都要通过 CIF 一致性校验：``cif_path`` 存在、sha256 与 manifest 一致、
路径在 ``/inference_samples/`` 下、文件名以 ``_generated.cif`` 结尾且不含
``_af3_``/``refolded``（杜绝把 AF3 refold 当父本）。

用法：
    python3 scripts/select_parents.py            # 遍历全部发现 arm，写 parents.tsv
    python3 scripts/select_parents.py --check    # 字段级幂等比对，不写文件
    python3 scripts/select_parents.py --mode P12 --framework ADI-98218_seed_10086 --arm seed_44_rep0
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import refine_paths as rp

PARENT_COLUMNS = [
    "rank", "parent_id", "mode", "framework", "arm",
    "design_id", "global_rep", "batch", "selection_tier",
    "stage5_example_id", "cif_path", "cif_sha256", "vhh_length",
    "base_min_ipae_coi", "base_rmsd", "base_ptm_coi", "base_plddt",
    "base_antibody_pass", "base_ppi_pass",
    "base_hbond", "base_saltbridge", "base_pistack",
]


def _validate_cif(row: dict, manifest_row: dict) -> list[str]:
    problems: list[str] = []
    cif = Path(manifest_row["cif_path"])
    if not cif.is_file():
        problems.append(f"{row['design_id']}: cif_path 不存在 {cif}")
        return problems
    if "/inference_samples/" not in str(cif):
        problems.append(f"{row['design_id']}: 路径不在 /inference_samples/ 下 {cif}")
    name = cif.name
    if not name.endswith("_generated.cif"):
        problems.append(f"{row['design_id']}: 文件名不以 _generated.cif 结尾 {name}")
    for banned in ("_af3_", "refolded", "_job"):
        if banned in name:
            problems.append(f"{row['design_id']}: 疑似非 canonical 产物（含 {banned}）{name}")
    actual = rp.sha256_of(cif)
    expected = (manifest_row.get("cif_sha256") or "").strip()
    if not expected:
        problems.append(f"{row['design_id']}: manifest 缺 cif_sha256")
    elif actual != expected:
        problems.append(f"{row['design_id']}: sha256 不符 实际={actual} manifest={expected}")
    return problems


def build(plan: dict) -> tuple[list[dict], dict]:
    wide_p = rp.input_path(plan, "wide_csv")
    manifest_p = rp.input_path(plan, "farm_manifest")
    cluster_p = rp.input_path(plan, "cluster_tsv")
    if wide_p is None or not wide_p.is_file():
        rp.die(f"缺少宽表：{wide_p}")
    if manifest_p is None or not manifest_p.is_file():
        rp.die(f"缺少 manifest：{manifest_p}")
    wide_rows = rp.read_tsv(wide_p)
    manifest_rows = rp.read_tsv(manifest_p, delimiter="\t")
    cluster_rows = rp.read_tsv(cluster_p) if (cluster_p and cluster_p.is_file()) else []
    if not wide_rows:
        rp.die("per_design_wide.csv 为空")

    missing_cols = [c for c in rp.WIDE_REQUIRED_COLUMNS if c not in wide_rows[0]]
    if missing_cols:
        rp.die(f"per_design_wide.csv 缺少列：{missing_cols}")
    manifest_by_design = {r["design_id"]: r for r in manifest_rows}
    cluster_by_design = {r["design_id"]: r for r in cluster_rows}
    wide_cols = set(wide_rows[0]) if wide_rows else set()
    cluster_cols = set(cluster_rows[0]) if cluster_rows else set()
    sel_rules = plan.get("parent_selection") or {}
    for rule in sel_rules.get("require") or []:
        if rule["column"] not in wide_cols:
            rp.die(f"{plan['arm_key']}: parent_selection.require 的列 {rule['column']} 不在 wide_csv 中")
    if cluster_rows:
        for rule in sel_rules.get("prefer") or []:
            if rule["column"] not in cluster_cols:
                rp.die(f"{plan['arm_key']}: parent_selection.prefer 的列 {rule['column']} 不在 cluster_tsv 中")
    spec_preview = rp.selection_spec(plan)
    for column, _ in spec_preview["order"]:
        if column not in wide_cols:
            rp.die(f"{plan['arm_key']}: parent_selection.order 的列 {column} 不在 wide_csv 中")

    res = rp.select_candidates(plan, wide_rows, cluster_by_design)
    spec = res["spec"]
    if not res["required_passers"] and spec["on_empty"] == "error":
        rp.die(f"{plan['arm_key']}: require 通过者为 0，无法选父本")
    if not res["chosen"]:
        rp.die(f"{plan['arm_key']}: 未选出任何父本（candidates={len(res['candidates'])}）")
    rp.validate_parent_count(len(res["chosen"]), plan, plan["arm_key"])
    if not cluster_rows:
        print(f"NOTE: {plan['arm_key']} 缺 cluster_tsv 或为空，is_representative prefer 不可用",
              file=sys.stderr)
    if res["tier"] != "preferred":
        print(f"NOTE: {plan['arm_key']} require∩prefer 为空 → tier={res['tier']}，"
              f"候选 {len(res['candidates'])} 个", file=sys.stderr)

    rows: list[dict] = []
    problems: list[str] = []
    for idx, wide in enumerate(res["chosen"], start=1):
        design_id = wide["design_id"]
        manifest_row = manifest_by_design.get(design_id)
        if manifest_row is None:
            rp.die(f"{design_id} 不在 farm_manifest 中，无法取得 canonical CIF")
        problems += _validate_cif(wide, manifest_row)
        cluster_row = cluster_by_design.get(design_id, {})
        parent_id = spec["parent_id_pattern"] % int(rp.as_float(wide["global_rep"]))
        rows.append({
            "rank": idx,
            "parent_id": parent_id,
            "mode": plan["mode"],
            "framework": plan["framework"],
            "arm": plan["arm"],
            "design_id": design_id,
            "global_rep": str(int(rp.as_float(wide["global_rep"]))),
            "batch": manifest_row.get("batch", ""),
            "selection_tier": res["tier"],
            "stage5_example_id": cluster_row.get("example_id", ""),
            "cif_path": manifest_row["cif_path"],
            "cif_sha256": manifest_row["cif_sha256"],
            "vhh_length": manifest_row.get("vhh_length", ""),
            "base_min_ipae_coi": wide["oracle_ppi.min_ipae_coi"],
            "base_rmsd": wide["refolded_target_aligned_binder_rmsd.rmsd"],
            "base_ptm_coi": wide["oracle_ppi.ptm_coi"],
            "base_plddt": wide["oracle_ppi.plddt_coi"],
            "base_antibody_pass": str(rp.as_bool01(wide["antibody.pass"])),
            "base_ppi_pass": str(rp.as_bool01(wide["ppi.pass"])),
            "base_hbond": wide["interchain_interactions.hbond_atom_pair_count_coi"],
            "base_saltbridge": wide["interchain_interactions.saltbridge_residue_pair_count_coi"],
            "base_pistack": wide["interchain_interactions.pistack_residue_pair_count_coi"],
        })

    if problems:
        for p in problems:
            print(f"  FAIL {p}", file=sys.stderr)
        rp.die(f"{plan['arm_key']}: {len(problems)} 个父本未通过 CIF 校验")

    parent_ids = [r["parent_id"] for r in rows]
    if len(set(parent_ids)) != len(parent_ids):
        rp.die(f"{plan['arm_key']}: parent_id 重复：{parent_ids}")

    plan_path = plan.get("_plan_path") or str(rp.plan_path_of())
    fallback_reason = "cluster_unavailable" if not cluster_rows else res["fallback_reason"]
    if not cluster_rows:
        note = (f"cluster_tsv 缺失或为空，prefer 不可用；按 fallback={spec['fallback']} 取全部 "
                f"{spec['require'][0]['column']} 通过者；k_mode={spec['k_mode']} "
                f"最多 {spec['k']} 个，本次选出 {len(rows)} 个")
    elif res["tier"] != "preferred":
        note = (f"require∩prefer 为空，按 fallback={spec['fallback']} 取全部 "
                f"{spec['require'][0]['column']} 通过者；k_mode={spec['k_mode']} "
                f"最多 {spec['k']} 个，本次选出 {len(rows)} 个")
    else:
        note = (f"以 require∩prefer 为首选集合，k_mode={spec['k_mode']} 最多 {spec['k']} 个，"
                f"本次选出 {len(rows)} 个")
    report = {
        "plan": {"version": plan["version"], "status": plan["status"], "path": plan_path},
        "arm": {"mode": plan["mode"], "framework": plan["framework"], "arm": plan["arm"],
                "arm_key": plan["arm_key"], "dataset_name": plan["dataset_name"]},
        "selection_tier": res["tier"],
        "fallback_reason": fallback_reason,
        "tier_counts": {
            "required_passers": len(res["required_passers"]),
            "preferred_passers": len(res["preferred_passers"]),
            "candidates": len(res["candidates"]),
            "selected": len(rows),
        },
        "k": spec["k"],
        "k_mode": spec["k_mode"],
        "min_k": spec["min_k"],
        "require": spec["require"],
        "prefer": spec["prefer"],
        "order": spec["order_specs"],
        "dropped": [
            {"design_id": r["design_id"],
             "global_rep": str(int(rp.as_float(r["global_rep"]))),
             "reason": "rank_beyond_k",
             "oracle_ppi.min_ipae_coi": r["oracle_ppi.min_ipae_coi"]}
            for r in res["dropped"]
        ],
        "note": note,
        "inputs": {
            "cluster_tsv": ({"path": str(cluster_p), "rows": len(cluster_rows),
                             "sha256": rp.sha256_of(cluster_p)}
                            if cluster_p and cluster_p.is_file() else None),
            "wide_csv": {"path": str(wide_p), "rows": len(wide_rows),
                         "sha256": rp.sha256_of(wide_p)},
            "farm_manifest": {"path": str(manifest_p), "rows": len(manifest_rows),
                              "sha256": rp.sha256_of(manifest_p)},
        },
        "parents": [
            {k: r[k] for k in ("rank", "parent_id", "mode", "framework", "arm",
                               "design_id", "global_rep", "batch",
                               "base_min_ipae_coi", "base_rmsd", "base_ptm_coi",
                               "cif_sha256")}
            for r in rows
        ],
    }
    return rows, report


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--plan", type=Path, default=rp.DEFAULT_PLAN)
    parser.add_argument("--mode", default=None)
    parser.add_argument("--framework", default=None)
    parser.add_argument("--arm", default=None)
    parser.add_argument("--check", action="store_true", help="字段级幂等比对，不写文件")
    parser.add_argument("--allow-tier-change", action="store_true",
                        help="允许 selection_tier 与既有 parents.tsv 不同")
    args = parser.parse_args()

    plans = rp.iter_selected(args.plan, args.mode, args.framework, args.arm)
    for plan in plans:
        pp = rp.paths(plan, "prod")
        parents_tsv = pp["PARENTS_TSV"]
        sel_json = pp["REPORT"] / "parent_selection.json"
        rows, report = build(plan)

        if args.check:
            if not parents_tsv.is_file():
                rp.die(f"--check 需要既有 {parents_tsv}（先运行 select_parents.py）")
            existing = rp.read_tsv(parents_tsv, delimiter="\t")
            if len(existing) != len(rows):
                rp.die(f"{parents_tsv} 行数 {len(existing)} != 重算 {len(rows)}")
            diffs: list[str] = []
            for old, new in zip(existing, rows):
                for col in PARENT_COLUMNS:
                    if str(old.get(col, "")) != str(new.get(col, "")):
                        diffs.append(f"rank={new['rank']} {col}: {old.get(col)!r} != {new.get(col)!r}")
            if diffs:
                for d in diffs[:20]:
                    print(f"  DIFF {d}", file=sys.stderr)
                rp.die(f"{parents_tsv} 与重算结果有 {len(diffs)} 处差异")
            old_tier = existing[0].get("selection_tier", "")
            if old_tier != report["selection_tier"] and not args.allow_tier_change:
                rp.die(f"selection_tier 变化 {old_tier} → {report['selection_tier']}；"
                       f"确认后用 --allow-tier-change 重跑")
            if sel_json.is_file():
                old = rp.read_json(sel_json)
                if old.get("selection_tier") != report["selection_tier"] and not args.allow_tier_change:
                    rp.die(f"{sel_json} 的 selection_tier 与重算不一致")
            print(f"CHECK OK {plan['arm_key']} parents={len(rows)} tier={report['selection_tier']}")
            continue

        rp.write_tsv(parents_tsv, rows, PARENT_COLUMNS)
        rp.write_json(sel_json, report)
        print(f"OK {plan['arm_key']} → {rp.relative(parents_tsv)}"
              f"（{len(rows)} 行，tier={report['selection_tier']}，k={report['k']}({report['k_mode']})）")
        print(f"   {rp.relative(sel_json)}")
        for row in rows:
            print(f"   {row['parent_id']} rank={row['rank']:>2} {row['design_id']} "
                  f"ipae={row['base_min_ipae_coi']} rmsd={row['base_rmsd']} ptm={row['base_ptm_coi']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
