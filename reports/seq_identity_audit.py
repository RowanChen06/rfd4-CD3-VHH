#!/usr/bin/env python3
"""提取父本/子代的 VHH（chain H）序列并做同一性比对。

输出:
  reports/seq_identity_audit/sequences.tsv     所有实体序列
  reports/seq_identity_audit/parent_pairs.tsv  12x12 父本两两差异
  reports/seq_identity_audit/child_vs_parent.tsv 432 子代 vs 父本
  reports/seq_identity_audit/summary.json
"""
from __future__ import annotations

import csv
import json
import re
from itertools import combinations
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LINUX_PREFIX = "/home/usr001/CD3-VHH/"


# --------------------------------------------------------------------------- #
# CIF 解析：只取 entity_poly 循环里的链 ID 与序列
# --------------------------------------------------------------------------- #
def _tokenize_cif_loop(lines, start):
    """解析从 start（loop_ 之后首个 tag 行）开始的一个 loop，返回 (tags, rows)。"""
    tags = []
    i = start
    while i < len(lines) and lines[i].startswith("_"):
        tags.append(lines[i].strip())
        i += 1
    rows, row, i = [], [], i
    while i < len(lines):
        line = lines[i]
        stripped = line.strip()
        if stripped == "#" or stripped.startswith("loop_") or stripped.startswith("_") \
                or stripped.startswith("data_"):
            break
        if line.startswith(";"):
            # 分号起始的多行文本字段：直到下一个单独一行的 ';'
            buf = [line[1:].rstrip("\n")]
            i += 1
            while i < len(lines) and not lines[i].startswith(";"):
                buf.append(lines[i].rstrip("\n"))
                i += 1
            i += 1  # 跳过结束分号
            row.append("".join(buf))
        else:
            parts = stripped.split()
            if not parts:
                i += 1
                continue
            row.extend(parts)
            i += 1
        if len(row) >= len(tags):
            rows.append(row[: len(tags)])
            row = []
    if row:
        rows.append(row)
    return tags, rows


def cif_chain_sequences(path: Path) -> dict[str, str]:
    """返回 {chain_id: one_letter_sequence}"""
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines(keepends=True)
    out: dict[str, str] = {}
    for idx, line in enumerate(lines):
        if line.strip() != "loop_":
            continue
        tags, rows = _tokenize_cif_loop(lines, idx + 1)
        if not tags or "_entity_poly.pdbx_seq_one_letter_code_can" not in tags:
            continue
        if "_entity_poly.pdbx_strand_id" not in tags:
            continue
        i_seq = tags.index("_entity_poly.pdbx_seq_one_letter_code_can")
        i_strand = tags.index("_entity_poly.pdbx_strand_id")
        for row in rows:
            chain = row[i_strand].strip().strip('"').strip("'")
            seq = re.sub(r"\s+", "", row[i_seq]).upper()
            if chain and seq:
                out[chain] = seq
        break
    return out


def vhh_seq(path: Path, chain: str = "H") -> str:
    seqs = cif_chain_sequences(path)
    if chain not in seqs:
        raise KeyError(f"{path}: 未找到 chain {chain}，实际链={sorted(seqs)}")
    return seqs[chain]


# --------------------------------------------------------------------------- #
# 序列比较（长度相同则逐位比较；不同则做全局比对）
# --------------------------------------------------------------------------- #
def mutations(a: str, b: str) -> list[tuple[int, str, str]]:
    """返回 [(pos1based, ref_aa, alt_aa)]；长度不同时用简单全局比对。"""
    if len(a) == len(b):
        return [(i + 1, x, y) for i, (x, y) in enumerate(zip(a, b)) if x != y]
    # Needleman-Wunsch (match=1, mismatch=-1, gap=-2)
    n, m = len(a), len(b)
    score = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        score[i][0] = -2 * i
    for j in range(1, m + 1):
        score[0][j] = -2 * j
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            s = 1 if a[i - 1] == b[j - 1] else -1
            score[i][j] = max(score[i - 1][j - 1] + s,
                              score[i - 1][j] - 2,
                              score[i][j - 1] - 2)
    i, j, events = n, m, []
    while i > 0 and j > 0:
        s = 1 if a[i - 1] == b[j - 1] else -1
        if score[i][j] == score[i - 1][j - 1] + s:
            if a[i - 1] != b[j - 1]:
                events.append((i, a[i - 1], b[j - 1]))
            i, j = i - 1, j - 1
        elif score[i][j] == score[i - 1][j] - 2:
            events.append((i, a[i - 1], "-"))
            i -= 1
        else:
            events.append((i, "-", b[j - 1]))
            j -= 1
    while i > 0:
        events.append((i, a[i - 1], "-"))
        i -= 1
    while j > 0:
        events.append((i + 1, "-", b[j - 1]))
        j -= 1
    return list(reversed(events))


def identity(a: str, b: str) -> float:
    muts = mutations(a, b)
    return 1.0 - len(muts) / max(len(a), len(b))


def mut_string(muts: list[tuple[int, str, str]]) -> str:
    return ";".join(f"{r}{p}{s}" for p, r, s in muts)


def to_local(p: str) -> Path:
    p = p.strip()
    if p.startswith(LINUX_PREFIX):
        return ROOT / p[len(LINUX_PREFIX):]
    return Path(p)


def main() -> int:
    outdir = ROOT / "reports" / "seq_identity_audit"
    outdir.mkdir(parents=True, exist_ok=True)

    # ---- 父本 ----
    parents = []
    with open(ROOT / "6_refine_eval" / "parents.tsv", newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            cif = to_local(row["cif_path"])
            parents.append({
                "parent_id": row["parent_id"],
                "design_id": row["design_id"],
                "batch": row["batch"],
                "vhh_length": int(row["vhh_length"]),
                "cif": cif,
                "seq": vhh_seq(cif),
            })

    # ---- 子代 ----
    children = []
    pat = re.compile(r"^(?P<design_id>design_.+?)__(?P<ftag>f\d{3})_rep(?P<k>\d+)$")
    for cif in (ROOT / "6_refine_eval" / "refine_output").glob(
            "design_*/f0*/inference_samples/*/*_generated.cif"):
        m = pat.match(cif.parent.name)
        if not m:
            continue
        children.append({
            "design_id": m.group("design_id"),
            "ftag": m.group("ftag"),
            "rep": int(m.group("k")),
            "cif": cif,
            "seq": vhh_seq(cif),
        })
    children.sort(key=lambda c: (c["design_id"], c["ftag"], c["rep"]))

    # ---- 全部序列落盘 ----
    with open(outdir / "sequences.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["role", "id", "parent_id", "ftag", "rep", "length", "seq"])
        for p in parents:
            w.writerow(["parent", p["design_id"], p["parent_id"], "", "", len(p["seq"]), p["seq"]])
        for c in children:
            pid = next((p["parent_id"] for p in parents if p["design_id"] == c["design_id"]), "")
            w.writerow(["child", f"{c['design_id']}__{c['ftag']}_rep{c['rep']}", pid,
                        c["ftag"], c["rep"], len(c["seq"]), c["seq"]])

    # ---- 父本两两 ----
    with open(outdir / "parent_pairs.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["parent_a", "parent_b", "same_seq", "n_diff", "identity",
                    "len_a", "len_b", "diff_detail"])
        for a, b in combinations(parents, 2):
            muts = mutations(a["seq"], b["seq"])
            w.writerow([a["parent_id"], b["parent_id"], int(not muts), len(muts),
                        f"{identity(a['seq'], b['seq']):.4f}", len(a["seq"]), len(b["seq"]),
                        mut_string(muts)])

    # ---- 子代 vs 父本 ----
    pmap = {p["design_id"]: p for p in parents}
    per_child = []
    for c in children:
        p = pmap[c["design_id"]]
        muts = mutations(p["seq"], c["seq"])
        rec = {
            "parent_id": p["parent_id"],
            "design_id": c["design_id"],
            "ftag": c["ftag"],
            "rep": c["rep"],
            "child_id": f"{c['design_id']}__{c['ftag']}_rep{c['rep']}",
            "parent_len": len(p["seq"]),
            "child_len": len(c["seq"]),
            "same_seq": not muts,
            "n_diff": len(muts),
            "identity": identity(p["seq"], c["seq"]),
            "diff_detail": mut_string(muts),
        }
        per_child.append(rec)

    with open(outdir / "child_vs_parent.tsv", "w", newline="", encoding="utf-8") as fh:
        cols = ["parent_id", "design_id", "ftag", "rep", "child_id", "parent_len", "child_len",
                "same_seq", "n_diff", "identity", "diff_detail"]
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        for rec in per_child:
            w.writerow({k: (f"{rec[k]:.4f}" if k == "identity" else rec[k]) for k in cols})

    # ---- 汇总 ----
    same_pairs = [(a["parent_id"], b["parent_id"]) for a, b in combinations(parents, 2)
                  if not mutations(a["seq"], b["seq"])]

    def group_by_seq(items, key):
        groups: dict[str, list[str]] = {}
        for it in items:
            groups.setdefault(it["seq"], []).append(it[key])
        return sorted(groups.values(), key=len, reverse=True)

    parent_groups = group_by_seq(parents, "parent_id")
    child_groups = group_by_seq(children, "design_id")

    by_parent = {}
    for p in parents:
        rows = [r for r in per_child if r["parent_id"] == p["parent_id"]]
        identical = [r for r in rows if r["same_seq"]]
        changed = [r for r in rows if not r["same_seq"]]
        by_parent[p["parent_id"]] = {
            "design_id": p["design_id"],
            "n_children": len(rows),
            "n_identical": len(identical),
            "n_changed": len(changed),
            "identical_children": sorted(f"{r['ftag']}_rep{r['rep']}" for r in identical),
            "n_diff_distribution": _dist([r["n_diff"] for r in changed]),
            "min_identity": min((r["identity"] for r in changed), default=1.0),
            "max_diff": max((r["n_diff"] for r in changed), default=0),
            "changed_detail": sorted(
                ({"child": f"{r['ftag']}_rep{r['rep']}", "n_diff": r["n_diff"],
                  "identity": round(r["identity"], 4), "diff": r["diff_detail"]}
                 for r in changed),
                key=lambda d: (d["n_diff"], d["child"])),
        }

    summary = {
        "n_parents": len(parents),
        "n_children": len(children),
        "parent_lengths": sorted({len(p["seq"]) for p in parents}),
        "child_lengths": sorted({len(c["seq"]) for c in children}),
        "parent_sequence_groups": parent_groups,
        "identical_parent_pairs": same_pairs,
        "unique_parent_sequences": len(parent_groups),
        "child_sequence_groups": {
            "n_unique_vhh_sequences": len(child_groups),
            "sizes": sorted((len(g) for g in child_groups), reverse=True),
            "largest_group": child_groups[0] if child_groups else [],
        },
        "children_vs_parent": {
            "n_identical": sum(1 for r in per_child if r["same_seq"]),
            "n_changed": sum(1 for r in per_child if not r["same_seq"]),
            "identical_rate": round(sum(1 for r in per_child if r["same_seq"]) / len(per_child), 4),
            "n_diff_distribution": _dist([r["n_diff"] for r in per_child]),
            "per_parent": by_parent,
        },
        "parents": [{"parent_id": p["parent_id"], "design_id": p["design_id"],
                     "batch": p["batch"], "length": len(p["seq"]), "seq": p["seq"]}
                    for p in parents],
    }
    (outdir / "summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2),
                                        encoding="utf-8")

    # ---- 控制台简报 ----
    print(f"父本 {len(parents)} 个，长度 {summary['parent_lengths']}；"
          f"子代 {len(children)} 个，长度 {summary['child_lengths']}")
    print(f"父本唯一序列数：{len(parent_groups)}；完全相同的父本对：{same_pairs}")
    for g in parent_groups:
        if len(g) > 1:
            print("  同序列父本组：", g)
    cv = summary["children_vs_parent"]
    print(f"子代 vs 父本：相同 {cv['n_identical']} / 不同 {cv['n_changed']} "
          f"（相同率 {cv['identical_rate']:.1%}）")
    print("差异位点数分布：", cv["n_diff_distribution"])
    print("\nper-parent:")
    for pid, d in by_parent.items():
        print(f"  {pid} ({d['design_id']}): 相同 {d['n_identical']}/{d['n_children']}，"
              f"不同 {d['n_changed']}，最大差异 {d['max_diff']}，最低同一性 {d['min_identity']:.3f}")
    return 0


def _dist(nums):
    out = {}
    for n in nums:
        out[n] = out.get(n, 0) + 1
    return dict(sorted(out.items()))


if __name__ == "__main__":
    raise SystemExit(main())
