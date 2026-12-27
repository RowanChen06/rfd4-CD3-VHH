#!/usr/bin/env python3
"""在 seq_identity_audit 的序列基础上做区域级分析：

- 用 0_campaign_ledger 里同一套锚点算法定位 CDR1/CDR2/CDR3
- 把每个子代的差异位点归类到 CDR/FR
- 检查子代序列是否与"别的父本"相同（跨父本撞序列）
- 统计同一父本内部子代序列重复情况
"""
from __future__ import annotations

import collections
import csv
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "reports" / "seq_identity_audit"


def cdr_bounds(sequence: str) -> dict[str, tuple[int, int]]:
    """移植自 0_campaign_ledger 的 _number_cdrs_anchor（1-based 闭区间）。"""
    n = len(sequence)
    pos = [i for i in range(19, min(28, n)) if sequence[i] == "C"]
    if not pos:
        pos = [i for i in range(min(35, n)) if sequence[i] == "C"]
    c23 = pos[0]
    w = [i for i in range(c23 + 10, min(c23 + 25, n)) if sequence[i] == "W"]
    w41 = w[0]
    cdr1 = (c23 + 4, w41 - 3)
    cdr2 = (w41 + 15, w41 + 24)
    wg = sequence.rfind("WG")
    c104 = sequence.rfind("C", 0, wg)
    cdr3 = (c104 + 1, wg - 1)
    return {"CDR1": cdr1, "CDR2": cdr2, "CDR3": cdr3}


def region_of(pos: int, bounds: dict[str, tuple[int, int]]) -> str:
    for name, (lo, hi) in bounds.items():
        if lo <= pos <= hi:
            return name
    if pos < bounds["CDR1"][0]:
        return "FR1"
    if pos < bounds["CDR2"][0]:
        return "FR2"
    if pos < bounds["CDR3"][0]:
        return "FR3"
    return "FR4"


def load_sequences() -> tuple[dict, dict]:
    parents, children = {}, {}
    with open(OUT / "sequences.tsv", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["role"] == "parent":
                parents[row["parent_id"]] = {"design_id": row["id"], "seq": row["seq"]}
            else:
                children[row["id"]] = {
                    "parent_id": row["parent_id"], "ftag": row["ftag"],
                    "rep": int(row["rep"]), "seq": row["seq"],
                }
    return parents, children


def main() -> int:
    parents, children = load_sequences()

    # ---- CDR 定位（以亲本序列为准） ----
    cdr_table = {}
    for pid, p in parents.items():
        b = cdr_bounds(p["seq"])
        cdr_table[pid] = {k: {"range": f"{v[0]}-{v[1]}",
                              "seq": p["seq"][v[0] - 1:v[1]]} for k, v in b.items()}

    # ---- 差异位点 -> 区域 ----
    region_counter = collections.Counter()
    pos_region = {}
    region_children = collections.Counter()
    pos_by_parent = collections.defaultdict(collections.Counter)
    for cid, c in children.items():
        p = parents[c["parent_id"]]
        b = cdr_bounds(p["seq"])
        diffs = [(i + 1, x, y) for i, (x, y) in enumerate(zip(p["seq"], c["seq"])) if x != y]
        if not diffs:
            region_children["IDENTICAL"] += 1
            continue
        regions = set()
        for pos, r, s in diffs:
            reg = region_of(pos, b)
            region_counter[reg] += 1
            pos_region.setdefault(pos, reg)
            pos_by_parent[c["parent_id"]][pos] += 1
            regions.add(reg)
        key = "+".join(sorted(regions))
        region_children[key] += 1

    # ---- 跨父本撞序列 ----
    parent_seq_index = collections.defaultdict(list)
    for pid, p in parents.items():
        parent_seq_index[p["seq"]].append(pid)

    cross_hits = []
    child_seq_index = collections.defaultdict(list)
    for cid, c in children.items():
        child_seq_index[c["seq"]].append(cid)
        owners = parent_seq_index.get(c["seq"], [])
        others = [o for o in owners if o != c["parent_id"]]
        if others:
            cross_hits.append({"child": cid, "parent_id": c["parent_id"], "equals_parents": owners})

    # ---- 子代序列重复 ----
    dup_groups = {s: ids for s, ids in child_seq_index.items() if len(ids) > 1}
    dup_cross_parent = {s: ids for s, ids in dup_groups.items()
                        if len({children[i]["parent_id"] for i in ids}) > 1}

    # ---- 父本两两距离矩阵 ----
    pids = list(parents)
    mat = {a: {b: 0 for b in pids} for a in pids}
    detail = {}
    for i, a in enumerate(pids):
        for b in pids[i + 1:]:
            d = [(k + 1, x, y) for k, (x, y) in enumerate(zip(parents[a]["seq"], parents[b]["seq"]))
                 if x != y]
            mat[a][b] = mat[b][a] = len(d)
            detail[(a, b)] = d

    result = {
        "cdr_table": cdr_table,
        "mutation_region_counts": dict(region_counter),
        "children_by_touched_regions": dict(region_children),
        "mutation_positions": {str(k): {"region": pos_region[k],
                                        "count": sum(pos_by_parent[p][k] for p in pos_by_parent)}
                               for k in sorted(pos_region)},
        "mutation_positions_per_parent": {p: dict(sorted(v.items())) for p, v in pos_by_parent.items()},
        "children_identical_to_other_parent": cross_hits,
        "duplicate_child_sequences": sorted(
            ({"seq": s, "n": len(ids), "children": ids} for s, ids in dup_groups.items()),
            key=lambda d: -d["n"]),
        "duplicate_cross_parent": sorted(
            ({"seq": s, "n": len(ids), "children": ids} for s, ids in dup_cross_parent.items()),
            key=lambda d: -d["n"]),
        "parent_distance_matrix": mat,
        "parent_pair_detail": {f"{a}|{b}": "".join(f"{r}{p}{s};" for p, r, s in d)
                               for (a, b), d in detail.items()},
    }
    (OUT / "region_analysis.json").write_text(json.dumps(result, ensure_ascii=False, indent=2),
                                              encoding="utf-8")

    print("CDR 区间（1-based，以各父本序列为准）:")
    for pid, t in cdr_table.items():
        print(" ", pid, {k: (v["range"], v["seq"]) for k, v in t.items()})
    print("\n差异位点所属区域:", dict(region_counter))
    print("子代触及区域组合:", dict(region_children))
    print("\n差异位点:", {p: pos_region[p] for p in sorted(pos_region)})
    print("\n与其它父本序列相同的子代数:", len(cross_hits))
    for h in cross_hits[:20]:
        print("  ", h)
    print("\n子代重复序列组数:", len(dup_groups), " 跨父本重复组数:", len(dup_cross_parent))
    for g in result["duplicate_child_sequences"][:15]:
        print("  n=%d %s ... %s" % (g["n"], g["children"][0], g["children"][-1]))
    print("\n父本距离矩阵(差异残基数):")
    print("      " + " ".join(f"{p:>5}" for p in pids))
    for a in pids:
        print(f"{a:>5} " + " ".join(f"{mat[a][b]:>5}" for b in pids))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
