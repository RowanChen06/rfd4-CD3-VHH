#!/usr/bin/env python3
"""阶段 6 子代 vs 父本：框架区主链漂移审计。

问题：partial diffusion 精修（f015/f025/f035）到底有没有动 framework？
做法：父本与子代 CIF 都带 RFD4 注解列
  - token[21] = annotation_src-coordinate-conditioned-region_1_atom
      框架残基 = "H<idx>"（来自输入坐标）；CDR = "."（sentinel，无输入坐标）
  - token[19] = condition_sequence_1_residue（框架为残基名，CDR 为 <M>）
用框架残基的 CA 做 Kabsch 叠合，统计：
  - framework_rmsd：叠合后框架 CA 残差（框架自己动了多少）
  - cdr_rmsd：同一叠合下 CDR CA 残差（CDR 相对框架动了多少）
  - max_framework_ca_displacement：叠合前框架 CA 的最大位移
输出：reports/framework_drift_audit/{summary.json,per_child.tsv,report.md}
"""
from __future__ import annotations

import json
import re
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
PARENTS_TSV = ROOT / "6_refine_eval" / "parents.tsv"
OFFSPRING_ROOT = ROOT / "6_refine_eval" / "refine_output"
OUT = ROOT / "_report_work" / "framework_drift"  # reports/ 目录禁止新建子目录


def localize(p: str) -> Path:
    return Path(p.replace("/home/usr001/CD3-VHH/", str(ROOT).replace("\\", "/") + "/"))


def parse_cif(path: Path):
    """返回 [(chain, resseq, xyz, is_framework, cseq)]，只取 CA。

    列位置按 CIF 头解析：父本与子代的 _atom_site 列不完全一致
    （子代多一列 _atom_site.id），不能用固定 token 下标。
    """
    lines = path.read_text(errors="replace").splitlines()
    names = [ln.split(".")[1].strip() for ln in lines if ln.startswith("_atom_site.")]
    ci = {n: i for i, n in enumerate(names)}

    def need(*alts):
        for a in alts:
            if a in ci:
                return ci[a]
        raise KeyError(f"{path.name}: none of {alts}")

    i_atom = need("label_atom_id")
    i_chain = need("auth_asym_id", "label_asym_id")
    i_seq = need("auth_seq_id", "label_seq_id")
    i_src = need("annotation_src-coordinate-conditioned-region_1_atom")
    i_cseq = need("condition_sequence_1_residue")
    # 坐标列在所有注释列之后：Cartn_x 位置用名字找，找不到就取倒数第 5/4/3 列
    i_x = ci.get("Cartn_x", len(names) - 5)
    i_y, i_z = i_x + 1, i_x + 2

    atoms = []
    for line in lines:
        if not line.startswith("ATOM"):
            continue
        t = line.split()
        if len(t) != len(names) or t[i_atom] != "CA":
            continue
        think = t[i_chain]
        try:
            resseq = int(t[i_seq])
        except ValueError:
            continue
        xyz = (float(t[i_x]), float(t[i_y]), float(t[i_z]))
        src = t[i_src]
        atoms.append((think, resseq, xyz, src not in (".", "?", ""), t[i_cseq]))
    return atoms


def kabsch(P: np.ndarray, Q: np.ndarray):
    """把 P 叠到 Q 上，返回 R, t（P@R + t ≈ Q）。"""
    Pc, Qc = P.mean(0), Q.mean(0)
    H = (P - Pc).T @ (Q - Qc)
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1.0, 1.0, d])
    R = Vt.T @ D @ U.T
    return R, Qc - Pc @ R


def measure(parent: Path, child: Path):
    pa = parse_cif(parent)
    ca = parse_cif(child)
    p = {(c, r): x for c, r, x, fw, _ in pa if c == "H"}
    pfw = {(c, r) for c, r, _, fw, _ in pa if c == "H" and fw}
    c = {(ch, r): x for ch, r, x, fw, _ in ca if ch == "H"}
    cfw = {(ch, r) for ch, r, _, fw, _ in ca if ch == "H" and fw}

    common = sorted(set(p) & set(c))
    fw_keys = [k for k in common if k in pfw and k in cfw]
    cdr_keys = [k for k in common if k not in pfw and k not in cfw]
    if len(fw_keys) < 3:
        return None

    P = np.array([p[k] for k in fw_keys])
    Q = np.array([c[k] for k in fw_keys])
    R, t = kabsch(P, Q)
    fw_res = np.linalg.norm(P @ R + t - Q, axis=1)
    fw_inplace = np.linalg.norm(P - Q, axis=1)

    cdr_res = np.array([])
    if cdr_keys:
        Pc = np.array([p[k] for k in cdr_keys])
        Qc = np.array([c[k] for k in cdr_keys])
        cdr_res = np.linalg.norm(Pc @ R + t - Qc, axis=1)

    return {
        "n_framework": len(fw_keys),
        "n_cdr": len(cdr_keys),
        "framework_rmsd": float(np.sqrt((fw_res ** 2).mean())),
        "cdr_rmsd_fw_fit": float(np.sqrt((cdr_res ** 2).mean())) if cdr_res.size else None,
        "max_framework_ca_displacement": float(fw_inplace.max()),
        "n_framework_over_0p5A": int((fw_inplace > 0.5).sum()),
        "n_framework_over_1p0A": int((fw_inplace > 1.0).sum()),
    }


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    header = PARENTS_TSV.read_text(encoding="utf-8").splitlines()[0].split("\t")
    idx = {h: i for i, h in enumerate(header)}
    for line in PARENTS_TSV.read_text(encoding="utf-8").splitlines()[1:]:
        t = line.split("\t")
        if len(t) <= idx["cif_path"]:
            continue
        pid, did = t[idx["parent_id"]], t[idx["design_id"]]
        pcif = localize(t[idx["cif_path"]])
        for ftag in ("f015", "f025", "f035"):
            for d in sorted((OFFSPRING_ROOT / did / ftag).glob("inference_samples/*")):
                cifs = list(d.glob("*_generated.cif"))
                if not cifs:
                    continue
                m = measure(pcif, cifs[0])
                if m is None:
                    continue
                rows.append({"parent_id": pid, "design_id": did, "ftag": ftag,
                             "child": cifs[0].name.replace("_generated.cif", ""), **m})

    if not rows:
        raise SystemExit("no rows measured")

    with (OUT / "per_child.tsv").open("w", encoding="utf-8", newline="") as fh:
        cols = list(rows[0].keys())
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[k]) for k in cols) + "\n")

    def agg(sub):
        fw = np.array([r["framework_rmsd"] for r in sub])
        cdr = np.array([r["cdr_rmsd_fw_fit"] for r in sub if r["cdr_rmsd_fw_fit"] is not None])
        mx = np.array([r["max_framework_ca_displacement"] for r in sub])
        return {
            "n": len(sub),
            "framework_rmsd_median": float(np.median(fw)),
            "framework_rmsd_p95": float(np.percentile(fw, 95)),
            "framework_rmsd_max": float(fw.max()),
            "cdr_rmsd_median": float(np.median(cdr)) if cdr.size else None,
            "cdr_rmsd_max": float(cdr.max()) if cdr.size else None,
            "max_fw_ca_disp_median": float(np.median(mx)),
            "max_fw_ca_disp_max": float(mx.max()),
            "n_children_any_fw_ca_over_0p5A": int(sum(1 for r in sub
                                                        if r["n_framework_over_0p5A"] > 0)),
            "n_children_any_fw_ca_over_1p0A": int(sum(1 for r in sub
                                                      if r["n_framework_over_1p0A"] > 0)),
        }

    summary = {
        "note": "framework = annotation_src-coordinate-conditioned-region != '.' 的残基；"
                "frame RMSD 用 Kabsch 叠合后残差；in-place 位移为未叠合坐标差",
        "overall": agg(rows),
        "by_fraction": {ft: agg([r for r in rows if r["ftag"] == ft]) for ft in ("f015", "f025", "f035")},
        "by_parent": {pid: agg([r for r in rows if r["parent_id"] == pid])
                      for pid in sorted({r["parent_id"] for r in rows})},
    }
    (OUT / "summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary["overall"], indent=2))
    print(json.dumps(summary["by_fraction"], indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
