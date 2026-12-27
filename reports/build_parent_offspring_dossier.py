#!/usr/bin/env python3
"""生成父本/子代筛选与序列同一性台账（markdown）。

输入（均为已校验产物）:
  6_refine_eval/parents.tsv                      12 个父本及其 CIF 路径
  6_refine_eval/reports/offspring_vs_parent.csv   432 个子代的 keep 判定
  reports/seq_identity_audit/child_vs_parent.tsv  子代 vs 父本的逐位差异
  reports/seq_identity_audit/sequences.tsv        全部实体序列
  reports/seq_identity_audit/region_analysis.json CDR 归属 / 父本两两差异

输出:
  reports/parent_offspring_screening_dossier.md
"""
from __future__ import annotations

import csv
import json
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "reports" / "parent_offspring_screening_dossier.md"
LINUX_PREFIX = "/home/usr001/CD3-VHH/"


def rel(path: str) -> str:
    return path[len(LINUX_PREFIX):] if path.startswith(LINUX_PREFIX) else path


def load_parents():
    rows = list(csv.DictReader(open(ROOT / "6_refine_eval/parents.tsv", encoding="utf-8"), delimiter="\t"))
    for r in rows:
        r["rank"] = int(r["rank"])
    return sorted(rows, key=lambda r: r["rank"])


def load_keep():
    keep = {}
    for r in csv.DictReader(open(ROOT / "6_refine_eval/reports/offspring_vs_parent.csv", encoding="utf-8")):
        keep[r["child_example_id"]] = r
    return keep


def load_child_diff():
    rows = list(csv.DictReader(open(ROOT / "reports/seq_identity_audit/child_vs_parent.tsv", encoding="utf-8"), delimiter="\t"))
    return {r["child_id"]: r for r in rows}


def load_sequences():
    seqs = {}
    for line in open(ROOT / "reports/seq_identity_audit/sequences.tsv", encoding="utf-8"):
        f = line.rstrip("\n").split("\t")
        if f[0] == "role":
            continue
        key = f[2] if f[0] == "parent" else f[1]
        seqs[key] = {"role": f[0], "parent_id": f[2], "ftag": f[3], "rep": f[4], "length": int(f[5]), "seq": f[6]}
    return seqs


def fmt_diff(detail: str) -> str:
    parts = [p for p in detail.split(";") if p]
    return ", ".join(parts) if parts else "—"


def short(cid: str) -> str:
    """design_P12_ADI-98218_rep151__f015_rep0 -> f015_rep0"""
    return cid.split("__", 1)[1]


def main() -> None:
    parents = load_parents()
    keep_rows = load_keep()
    child_diff = load_child_diff()
    seqs = load_sequences()
    region = json.load(open(ROOT / "reports/seq_identity_audit/region_analysis.json", encoding="utf-8"))
    cdr = region["cdr_table"]
    dist = region["parent_distance_matrix"]
    pair_detail = region["parent_pair_detail"]

    parent_ids = [p["parent_id"] for p in parents]
    # ---- 序列分组（同序列父本合并，按 rank 先后编号） ---- #
    groups, seen = [], {}
    for pid in parent_ids:
        s = seqs[pid]["seq"]
        if s in seen:
            groups[seen[s]]["members"].append(pid)
        else:
            seen[s] = len(groups)
            groups.append({"label": f"G{len(groups) + 1}", "members": [pid]})
    group_of = {pid: g["label"] for g in groups for pid in g["members"]}
    members_of = {g["label"]: g["members"] for g in groups}

    # ---- 子代按父本归集 ---- #
    children_of = defaultdict(list)
    for cid, r in keep_rows.items():
        children_of[r["parent_id"]].append(cid)
    for pid in children_of:
        children_of[pid].sort(key=lambda c: (keep_rows[c]["ftag"], int(keep_rows[c]["replicate"])))

    kept = {cid for cid, r in keep_rows.items() if r["keep"] == "1"}
    n_kept = len(kept)
    kept_same = sum(1 for cid in kept if child_diff[cid]["same_seq"] == "True")

    L: list[str] = []
    w = L.append

    w("# CD3-VHH 父本 / 子代筛选与序列同一性台账")
    w("")
    w("**范围**：12 个父本（阶段 5 `cd3vhh-antibody-v1` 通过者）× 各 36 个子代 = 432 个子代；子代筛选结论取自阶段 6 的 keep 判定。")
    w(f"**一句话结论**：12 个父本只有 **{len(groups)} 种序列**（" + "、".join(
        "≡".join(g["members"]) for g in groups if len(g["members"]) > 1) + "）；432 个子代中 **{} 个通过筛选**，其中 **{} 个序列与父本完全相同、{} 个有变化**，变化全部位于 CDR。".format(n_kept, kept_same, n_kept - kept_same))
    w("")
    w("## 〇、口径与数据来源")
    w("")
    w("| 项 | 说明 |")
    w("|---|---|")
    w("| 路径基准 | 全文路径均相对于 `CD3-VHH/`（即 `d:/OO/H200/CD3-VHH/`）|")
    w("| 父本清单与路径 | `6_refine_eval/parents.tsv` 的 `cif_path` 列 |")
    w("| 子代路径 | `6_refine_eval/reports/offspring_vs_parent.csv` 的 `child_cif_path` 列 |")
    w("| 序列提取 | CIF `_entity_poly` 中的 **chain H**（重设计 VHH 链），全长 118 aa；12 个父本序列的 sha256 与 `5_evaluation_aggregation/inputs/P12/ADI-98218/_manifest.tsv` 的 `sequence_sha256` 12/12 一致 |")
    w("| 序列比对 | 逐位比较，允许不等长对齐；实测 432 个子代与父本等长，无插入缺失 |")
    w("| 筛选口径 | `offspring_vs_parent.csv` 的 `keep = 1`，即阈值判定 `keep_ipae / keep_rmsd / keep_pass_flip / keep_hbond / keep_saltbridge / keep_pistack` 全部通过 |")
    w("| CDR 划分 | 与 `0_campaign_ledger` 同一套锚点算法（CDR1 25–32、CDR2 50–59、CDR3 95–106，1-based）|")
    w("| 明细数据 | `reports/seq_identity_audit/`：`sequences.tsv`、`child_vs_parent.tsv`、`parent_pairs.tsv`、`region_analysis.json` |")
    w("")
    w("目录：")
    w("")
    w("- [一、12 个父本及其相对路径](#一12-个父本及其相对路径)")
    w("- [二、父本之间的序列关系](#二父本之间的序列关系)：2.1 相同分组 / 2.2 差异矩阵 / 2.3 CDR 组成 / 2.4 逐对差异明细")
    w("- [三、逐父本子代台账](#三逐父本子代台账)：12 个小节，每节含全部 36 个子代路径 + 筛选结果 + 三张序列清单")
    w("- [四、跨父本的“同分子”情形](#四跨父本的同分子情形)")
    w("- [五、汇总数字](#五汇总数字)")
    w("- [附录 A：10 种父本序列](#附录-a10-种父本序列chain-h118-aa) / [附录 B：复现方式](#附录-b复现方式)")
    w("")

    # ---------------- 一、父本清单 ---------------- #
    w("## 一、12 个父本及其相对路径")
    w("")
    w("| # | 父本 | design_id | rep | batch | 长度 | 序列组 | 通过筛选子代 | 相对路径 |")
    w("|---:|---|---|---:|---|---:|---|---:|---|")
    for p in parents:
        pid = p["parent_id"]
        nk = sum(1 for c in children_of[pid] if c in kept)
        w(f"| {p['rank']} | **{pid}** | `{p['design_id']}` | {p['global_rep']} | {p['batch']} | {p['vhh_length']} | {group_of[pid]} | {nk}/36 | `{rel(p['cif_path'])}` |")
    w("")
    w("同一父本的 36 个子代都放在固定目录下，命名规律为：")
    w("")
    w("```")
    w("6_refine_eval/refine_output/<design_id>/<f015|f025|f035>/inference_samples/<子代ID>/<子代ID>_generated.cif")
    w("子代ID = <design_id>__<ftag>_rep<0-11>")
    w("```")
    w("")

    # ---------------- 二、父本序列关系 ---------------- #
    w("## 二、父本之间的序列关系")
    w("")
    w("### 2.1 相同序列分组")
    w("")
    w("| 序列组 | 成员 | 说明 |")
    w("|---|---|---|")
    for g in groups:
        desc = "**序列完全相同**（118/118）" if len(g["members"]) > 1 else "独立序列，与其余父本均不同"
        w(f"| {g['label']} | {' / '.join('`' + m + '`' for m in g['members'])} | {desc} |")
    w("")
    n_pairs = len(list(combinations(parent_ids, 2)))
    same_pairs = sum(1 for a, b in combinations(parent_ids, 2) if dist[a][b] == 0)
    diff_vals = [dist[a][b] for a, b in combinations(parent_ids, 2) if dist[a][b] > 0]
    w(f"{n_pairs} 个父本对中 **{same_pairs} 对完全相同、{n_pairs - same_pairs} 对不同**；不同者差异 {min(diff_vals)}–{max(diff_vals)} 个残基。差异位点只涉及 11 个位置："
      "**28、31（CDR1）、56（CDR2）、98–105（CDR3）**，框架区在所有父本间零差异。")
    w("")
    w("### 2.2 两两差异矩阵（数值 = 差异残基数，0 = 序列相同）")
    w("")
    w("| |" + "|".join(f" {p} " for p in parent_ids) + "|")
    w("|---|" + "|".join("---:" for _ in parent_ids) + "|")
    for a in parent_ids:
        w(f"| **{a}** |" + "|".join(f" {dist[a][b]} " for b in parent_ids) + "|")
    w("")
    w("### 2.3 每个父本的 CDR 组成（框架区 118 aa 中其余部分完全相同）")
    w("")
    w("| 父本 | 序列组 | CDR1 (25–32) | CDR2 (50–59) | CDR3 (95–106) |")
    w("|---|---|---|---|---|")
    for pid in parent_ids:
        c = cdr[pid]
        w(f"| `{pid}` | {group_of[pid]} | `{c['CDR1']['seq']}` | `{c['CDR2']['seq']}` | `{c['CDR3']['seq']}` |")
    w("")
    w("### 2.4 不同父本对的逐位差异明细")
    w("")
    w("| 父本对 | 差异数 | 差异（父本A→父本B） |")
    w("|---|---:|---|")
    for a, b in combinations(parent_ids, 2):
        if dist[a][b] == 0:
            continue
        w(f"| {a} vs {b} | {dist[a][b]} | `{fmt_diff(pair_detail[f'{a}|{b}'])}` |")
    w("")

    # ---------------- 三、逐父本台账 ---------------- #
    w("## 三、逐父本子代台账")
    w("")
    w("每节包含：父本信息 → 全部 36 个子代的路径 / 筛选 / 序列状态 → 通过筛选子代的三种清单（与父本相同、与父本不同、彼此相同）；前两张清单均附 118 aa 完整序列。表中“差异”列的写法如 `S103V, S105D`，表示相对父本在 103 位由 S 变为 V、105 位由 S 变为 D。")
    w("")
    for p in parents:
        pid = p["parent_id"]
        kids = children_of[pid]
        kept_kids = [c for c in kids if c in kept]
        n_kept_p = len(kept_kids)
        same_p = [c for c in kept_kids if child_diff[c]["same_seq"] == "True"]
        diff_p = [c for c in kept_kids if child_diff[c]["same_seq"] != "True"]
        by_seq = defaultdict(list)
        for c in kept_kids:
            by_seq[seqs[c]["seq"]].append(c)
        dup_groups = sorted([g for g in by_seq.values() if len(g) > 1], key=lambda g: -len(g))

        w(f"### {p['rank']}. 父本 `{pid}`（{group_of[pid]}，{p['design_id']}，rep{p['global_rep']}，{p['batch']}）")
        w("")
        w(f"- 父本序列路径：`{rel(p['cif_path'])}`")
        w(f"- 父本序列：{p['vhh_length']} aa，sha256 `{p['cif_sha256'][:16]}…`；CDR1 `{cdr[pid]['CDR1']['seq']}` / CDR2 `{cdr[pid]['CDR2']['seq']}` / CDR3 `{cdr[pid]['CDR3']['seq']}`")
        mates = [m for m in members_of[group_of[pid]] if m != pid]
        if mates:
            w(f"- 同序列父本：{' / '.join('`' + m + '`' for m in mates)}（父本序列完全相同）")
        w(f"- 子代根目录：`6_refine_eval/refine_output/{p['design_id']}/`")
        w(f"- 通过筛选：**{n_kept_p}/36**（其中与父本序列相同 {len(same_p)} 个、有变化 {len(diff_p)} 个；通过者含 {len(by_seq)} 种唯一序列）")
        w("")
        w("| 子代 | 筛选 | vs 父本 | 差异 | 相对路径 |")
        w("|---|---|---|---|---|")
        for c in kids:
            r = child_diff[c]
            mark = "✅ 通过" if c in kept else "❌ 未通过"
            if r["same_seq"] == "True":
                state, diff = "相同", "—"
            else:
                state, diff = "变化", f"`{fmt_diff(r['diff_detail'])}`"
            w(f"| `{short(c)}` | {mark} | {state} | {diff} | `{rel(keep_rows[c]['child_cif_path'])}` |")
        w("")
        w("**通过筛选的子代中，与父本序列相同的：**")
        w("")
        if same_p:
            w(", ".join(f"`{short(c)}`" for c in same_p) + f"（共 {len(same_p)} 个，序列完全相同，即父本序列：）")
            w("")
            w("```")
            w(seqs[pid]["seq"])
            w("```")
        else:
            w("无。")
        w("")
        w("**通过筛选的子代中，与父本序列不同的：**")
        w("")
        if diff_p:
            w("| 子代 | 差异 | 子代序列 | 同一性 |")
            w("|---|---|---|---:|")
            for c in diff_p:
                r = child_diff[c]
                w(f"| `{short(c)}` | `{fmt_diff(r['diff_detail'])}` | `{seqs[c]['seq']}` | {float(r['identity']) * 100:.1f}% |")
        else:
            w("无。")
        w("")
        w("**通过筛选的子代之间，序列彼此相同的分组：**")
        w("")
        if dup_groups:
            for i, g in enumerate(dup_groups, 1):
                members = sorted(g, key=lambda c: (keep_rows[c]["ftag"], int(keep_rows[c]["replicate"])))
                w(f"- 组 {i}（{len(g)} 个，{'= 父本序列' if seqs[g[0]]['seq'] == seqs[pid]['seq'] else '不同于父本'}）：" + ", ".join(f"`{short(c)}`" for c in members))
        else:
            w("无 —— 该父本通过筛选的子代序列两两不同。")
        # 通过子代撞到其他父本序列的情况
        foreign = []
        for c in kept_kids:
            seq = seqs[c]["seq"]
            others = [q for q in parent_ids if seqs[q]["seq"] == seq and group_of[q] != group_of[pid]]
            if others:
                foreign.append((c, others))
        if foreign:
            w("**通过筛选的子代中，序列恰好等于其他父本序列的：**")
            w("")
            for c, others in foreign:
                w(f"- `{short(c)}`：{fmt_diff(child_diff[c]['diff_detail'])} 后与 {' / '.join('`' + o + '`' for o in others)} 的**父本序列完全相同**（已不属于本谱系）")
            w("")
        # 未通过但序列重复的情况给一句提示
        unkept = [c for c in kids if c not in kept]
        unkept_same = [c for c in unkept if child_diff[c]["same_seq"] == "True"]
        w("")
        if unkept:
            w(f"> 未通过的 {len(unkept)} 个子代中，{len(unkept_same)} 个序列与父本相同（序列没变但结构指标未达标，说明失败来自折叠/评估波动而非序列设计）。")
        else:
            w("> 该父本 36 个子代 **全部通过筛选**。")
        w("")

    # ---------------- 四、跨父本相同序列 ---------------- #
    w("## 四、跨父本的“同分子”情形")
    w("")
    dup_by_seq = defaultdict(list)
    for cid in kept:
        dup_by_seq[seqs[cid]["seq"]].append(cid)
    cross = []
    for seq, members in dup_by_seq.items():
        owners = {keep_rows[c]["parent_id"] for c in members}
        if len(owners) > 1:
            cross.append((seq, members, sorted(owners)))
    w(f"在 {n_kept} 个通过筛选的子代中，跨父本出现相同序列的共 **{len(cross)} 组**（子代名前缀为它所属的父本）：")
    w("")
    w("| # | 涉及父本 | 子代 | 判定 |")
    w("|---:|---|---|---|")

    def classify(seq, owners):
        owner_groups = {group_of[p] for p in owners}
        same_as_parent = sorted({p for p in parent_ids if seqs[p]["seq"] == seq})
        if len(owner_groups) == 1:
            members = members_of[next(iter(owner_groups))]
            pair = "≡".join(members)
            if same_as_parent:
                return f"父本序列未变（{pair} 本身同序列）"
            return f"同父本序列的两个谱系产生同一突变体（{pair}）"
        if same_as_parent:
            return "子代 = 父本序列（" + "/".join(same_as_parent) + "）"
        return "**不同父本独立产生同一分子**"

    n_indep = 0
    for i, (seq, members, owners) in enumerate(sorted(cross, key=lambda x: (x[2], -len(x[1]))), 1):
        label = classify(seq, owners)
        if label.startswith("**"):
            n_indep += 1
        w(f"| {i} | {' / '.join(owners)} | " + ", ".join(f"`{keep_rows[c]['parent_id']}:{short(c)}`" for c in sorted(members, key=lambda c: (keep_rows[c]["parent_id"], keep_rows[c]["ftag"], int(keep_rows[c]["replicate"])))) + f" | {label} |")
    w("")
    w(f"其中真正需要去重合并的——**不同父本（且不等于任何父本序列）各自产生完全相同的分子——共 {n_indep} 组**，即上表加粗行；其余重复均由 p151≡p481、p365≡p194 这两对同序列父本导致，性质上属于同一谱系内部重复。")
    w("")
    w("另外还检查了**单个通过子代**的序列是否恰好等于另一个父本的父本序列（这类分子应按“已存在于父本库”处理）：")
    w("")
    hits = []
    for cid in sorted(kept, key=lambda x: (keep_rows[x]["parent_id"], keep_rows[x]["ftag"], int(keep_rows[x]["replicate"]))):
        pid = keep_rows[cid]["parent_id"]
        seq = seqs[cid]["seq"]
        others = [q for q in parent_ids if seqs[q]["seq"] == seq and group_of[q] != group_of[pid]]
        if others:
            hits.append((cid, pid, others))
    if hits:
        w("| 子代 | 所属父本 | 等于哪些父本的序列 | 差异 |")
        w("|---|---|---|---|")
        for cid, pid, others in hits:
            w(f"| `{pid}:{short(cid)}` | {pid} | {' / '.join(others)}（{group_of[others[0]]}） | `{fmt_diff(child_diff[cid]['diff_detail'])}` |")
    else:
        w(f"**无**——{n_kept} 个通过子代中没有任何一个的序列等于其他父本组的父本序列（撞上本父本序列的那些已在上面统计）。")
    w("")

    # ---------------- 五、汇总 ---------------- #
    w("## 五、汇总数字")
    w("")
    per_parent_kept = {pid: sum(1 for c in children_of[pid] if c in kept) for pid in parent_ids}
    w("| 指标 | 数值 |")
    w("|---|---|")
    w("| 父本数 | 12（10 种唯一序列）|")
    w("| 子代数 | 432（36/父本）|")
    w(f"| 通过筛选子代 | {n_kept}/432（{n_kept / 432 * 100:.1f}%）|")
    w(f"| 通过且序列与父本相同 | {kept_same}/{n_kept}（{kept_same / n_kept * 100:.1f}%）|")
    w(f"| 通过且序列有变化 | {n_kept - kept_same}/{n_kept}（{(n_kept - kept_same) / n_kept * 100:.1f}%）|")
    w(f"| 通过子代的唯一序列数 | {len(dup_by_seq)} |")
    w("")
    w("按父本拆分：")
    w("")
    w("| 父本 | 序列组 | 通过筛选 | 通过中 = 父本序列 | 通过中 ≠ 父本序列 | 通过中唯一序列 |")
    w("|---|---|---:|---:|---:|---:|")
    for pid in parent_ids:
        kk = [c for c in children_of[pid] if c in kept]
        s_ = sum(1 for c in kk if child_diff[c]["same_seq"] == "True")
        u_ = len({seqs[c]["seq"] for c in kk})
        w(f"| `{pid}` | {group_of[pid]} | {len(kk)}/36 | {s_} | {len(kk) - s_} | {u_} |")
    w("")
    # ---------------- 附录 ---------------- #
    w("## 附录 A：10 种父本序列（chain H，118 aa）")
    w("")
    w("```")
    for g in groups:
        rep = g["members"][0]
        w(f"> {g['label']} ({'/'.join(g['members'])})")
        w(seqs[rep]["seq"])
        w("")
    w("```")
    w("")
    w("## 附录 B：复现方式")
    w("")
    w("```bash")
    w("python reports/seq_identity_audit.py      # 抽取 CIF chain H 序列 + 比对")
    w("python reports/seq_identity_regions.py    # CDR 归属 / 跨父本撞序列")
    w("python reports/build_parent_offspring_dossier.py  # 生成本文档")
    w("```")
    w("")

    OUT.write_text("\n".join(L), encoding="utf-8")
    print("wrote", OUT, len(L), "lines")


if __name__ == "__main__":
    main()
