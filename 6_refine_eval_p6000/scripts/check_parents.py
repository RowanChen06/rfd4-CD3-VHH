#!/usr/bin/env python3
"""步骤 2 / 冒烟门禁：父本 CIF 注解校验（G0）与子代结构门禁（G1）。

运行前置（重要）：必须用 RFD4 conda 环境并先激活本阶段环境，因为要 import
``atomworks``/``rfproteina``：

    source 6_refine_eval_p6000/scripts/env_refine.sh
    python scripts/check_parents.py                      # G0 → <arm>/parents_qc.json
    python scripts/check_parents.py --smoke-gates        # G1 → <arm>/smoke/reports/smoke_gates.json

动态臂：默认遍历 ``refine_paths.py`` 自动发现的全部 arm，可用
``--mode/--framework/--arm`` 过滤。

G0 对每个父本逐一断言（任一失败即停，**不自动改写父本 CIF**）：
  1. ``parse(config=ANNOTATED_CIF)`` 成功；
  2. 保留 ``condition_coordinate_1_atom`` / ``condition_sequence_1_residue`` /
     ``condition_index_1_residue`` 三类条件注解；
  3. 链集合等于 ``parent_qc.chains``（当前 D/E/H）；
  4. binder 链残基数 == ``vhh_length``（逐父本，不写死 118）；
  5. ``<M>`` 掩码只在 binder 链上，残基数在 ``parent_qc.mask_residues_min..max``
     之间且段数 == ``parent_qc.mask_segments``（当前 3 段）；
  6. 靶标链 D/E 的坐标条件覆盖率 >= ``target_coord_condition_min``，
     binder 链坐标条件覆盖率 <= ``binder_coord_condition_max``；
  7. ``annotation_expsegmin/max`` 全为 ``parent_qc.expseg_expected``（-1）。

G1 结构门禁（gate 1–4；gate 5/6 由 run_refine.sh 在评估/对比后补写）：
  1. 预期数量的 ``*_generated.cif``，每目录恰 1 个；0 个 ``.zst``/``_input.cif``/``_job*``；
  2. 每个可解析、链集合 == parent_qc.chains、binder 残基数 == 父本、``<M>``
     残基数/段数 == 父本（且段数 == parent_qc.mask_segments）；
  3. 靶标链的 CA RMSD < target_ca_rmsd_max（不叠加，直接比原子坐标）；
  4. 子代 binder 的 CA RMSD vs 父本 ∈ (min, max) Å，且两两 binder CA RMSD > pairwise_min。
"""

from __future__ import annotations

import argparse
import glob
import itertools
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import refine_paths as rp

REQUIRED_CATEGORIES = (
    "condition_coordinate_1_atom",
    "condition_sequence_1_residue",
    "condition_index_1_residue",
)


def _load_parser():
    try:
        import numpy as np
        from atomworks.io.parser import parse
        from rfproteina.utils.parse_presets import ANNOTATED_CIF
    except ModuleNotFoundError as exc:  # pragma: no cover - 环境前置
        rp.die(f"缺少 RFD4 依赖（{exc}）：请先 source 6_refine_eval_p6000/scripts/env_refine.sh")
    return np, parse, ANNOTATED_CIF


def _qc_cfg(plan: dict) -> dict:
    qc = plan.get("parent_qc") or {}
    chains = tuple(str(c) for c in qc.get("chains", ["D", "E", "H"]))
    targets = tuple(str(c) for c in qc.get("target_chains", ["D", "E"]))
    binder = str(qc.get("binder_chain", "H"))
    if binder not in chains:
        rp.die(f"parent_qc.binder_chain={binder} 不在 chains={chains}")
    for c in targets:
        if c not in chains:
            rp.die(f"parent_qc.target_chains 的 {c} 不在 chains={chains}")
    return {
        "chains": chains,
        "targets": targets,
        "binder": binder,
        "mask_min": int(qc.get("mask_residues_min", 20)),
        "mask_max": int(qc.get("mask_residues_max", 60)),
        "mask_segments": int(qc.get("mask_segments", 3)),
        "target_coord_min": float(qc.get("target_coord_condition_min", 0.99)),
        "binder_coord_max": float(qc.get("binder_coord_condition_max", 0.0)),
        "expseg_expected": int(qc.get("expseg_expected", -1)),
        "raw": qc,
    }


def _residue_index(np, aa, chain: str):
    mask = np.asarray(aa.chain_id) == chain
    return np.unique(np.asarray(aa.res_id)[mask])


def _mask_segments(np, aa):
    """``<M>`` 掩码残基的 (链, 数量, 段数)。"""
    seq = np.asarray(aa.condition_sequence_1_residue)
    chain = np.asarray(aa.chain_id)
    resid = np.asarray(aa.res_id)
    mask = seq == "<M>"
    per_chain: dict[str, dict] = {}
    for c in sorted(set(chain[mask].tolist())) if mask.any() else []:
        uniq = np.unique(resid[mask & (chain == c)])
        segments = int(1 + (np.diff(uniq) > 1).sum()) if len(uniq) else 0
        per_chain[str(c)] = {"n_residues": int(len(uniq)), "n_segments": segments,
                             "first": int(uniq.min()), "last": int(uniq.max())}
    return per_chain


def _coord_condition_ratio(np, aa, chain: str) -> float:
    """该链上"带坐标条件"的原子占比（condition_coordinate 非 NaN 比例）。"""
    cc = np.asarray(aa.condition_coordinate_1_atom, dtype=float)
    present = ~np.isnan(cc).any(axis=1) if cc.ndim == 2 else ~np.isnan(cc)
    mask = np.asarray(aa.chain_id) == chain
    if not mask.any():
        return 0.0
    return float(present[mask].mean())


def _ca_coords(np, aa, chains: tuple[str, ...]):
    atom = np.asarray(aa.atom_name)
    chain = np.asarray(aa.chain_id)
    mask = (atom == "CA") & np.isin(chain, list(chains))
    return np.asarray(aa.coord)[mask], chain[mask], np.asarray(aa.res_id)[mask]


def _rmsd(np, a, b) -> float:
    if a.shape != b.shape:
        rp.die(f"RMSD 形状不一致 {a.shape} vs {b.shape}")
    return float(np.sqrt(((a - b) ** 2).sum(axis=1).mean()))


def _kabsch_rmsd(np, a, b) -> float:
    """叠加后的 RMSD（仅用于报告，不用于门禁）。"""
    ac = a - a.mean(axis=0)
    bc = b - b.mean(axis=0)
    u, _, vt = np.linalg.svd(ac.T @ bc)
    d = np.sign(np.linalg.det(u @ vt))
    rot = u @ np.diag([1.0, 1.0, d]) @ vt
    return float(np.sqrt((((ac @ rot) - bc) ** 2).sum(axis=1).mean()))


# --------------------------------------------------------------------------- #
# G0
# --------------------------------------------------------------------------- #
def cmd_parents(plan: dict, out: Path) -> int:
    np, parse, cfg = _load_parser()
    qc = _qc_cfg(plan)
    pp = rp.paths(plan, "prod")
    parents_tsv = pp["PARENTS_TSV"]
    rows = rp.read_tsv(parents_tsv, delimiter="\t")
    rp.validate_parent_count(len(rows), plan, str(parents_tsv))
    results: list[dict] = []
    failures: list[str] = []

    for row in rows:
        design_id = row["design_id"]
        cif = Path(row["cif_path"])
        entry: dict = {"rank": int(row["rank"]), "parent_id": row["parent_id"],
                       "design_id": design_id, "cif_path": str(cif), "fails": []}

        def bad(msg: str) -> None:
            entry["fails"].append(msg)

        if not cif.is_file():
            bad(f"cif 不存在 {cif}")
            results.append(entry)
            failures += [f"{design_id}: {m}" for m in entry["fails"]]
            continue
        actual_sha = rp.sha256_of(cif)
        if actual_sha != row["cif_sha256"]:
            bad(f"sha256 不符 实际={actual_sha} parents.tsv={row['cif_sha256']}")
        entry["cif_sha256"] = actual_sha

        try:
            aa = parse(str(cif), config=cfg)["assemblies"]["1"][0]
        except Exception as exc:  # noqa: BLE001 - 解析失败必须被记录而不是崩溃
            bad(f"parse(ANNOTATED_CIF) 失败：{type(exc).__name__}: {exc}")
            results.append(entry)
            failures += [f"{design_id}: {m}" for m in entry["fails"]]
            continue

        entry["n_atoms"] = int(len(aa))
        entry["chains"] = sorted(set(np.asarray(aa.chain_id).tolist()))
        cats = set(aa.get_annotation_categories())
        entry["has_condition_categories"] = {c: (c in cats) for c in REQUIRED_CATEGORIES}
        for cat in REQUIRED_CATEGORIES:
            if cat not in cats:
                bad(f"缺条件注解列 {cat}")

        if sorted(entry["chains"]) != sorted(qc["chains"]):
            bad(f"链集合 {entry['chains']} != {list(qc['chains'])}")

        resid_counts = {c: int(len(_residue_index(np, aa, c))) for c in qc["chains"]}
        entry["residue_counts"] = resid_counts
        vhh_len = int(float(row["vhh_length"]))
        binder_len = resid_counts.get(qc["binder"], 0)
        if binder_len != vhh_len:
            bad(f"{qc['binder']} 链残基数 {binder_len} != vhh_length {vhh_len}")

        seg = _mask_segments(np, aa)
        entry["mask_segments"] = seg
        off_chains = sorted(c for c in seg if c != qc["binder"])
        if off_chains:
            bad(f"<M> 掩码出现在非 {qc['binder']} 链：{off_chains}")
        bmask = seg.get(qc["binder"])
        if bmask is None:
            bad(f"<M> 掩码不在 {qc['binder']} 链上")
        else:
            if not qc["mask_min"] <= bmask["n_residues"] <= qc["mask_max"]:
                bad(f"<M> 残基数 {bmask['n_residues']} 不在 {qc['mask_min']}–{qc['mask_max']}")
            if bmask["n_segments"] != qc["mask_segments"]:
                bad(f"<M> 段数 {bmask['n_segments']} != {qc['mask_segments']}")

        coord_ratio = {c: round(_coord_condition_ratio(np, aa, c), 6) for c in qc["chains"]}
        entry["coord_condition_ratio"] = coord_ratio
        for c in qc["targets"]:
            if coord_ratio.get(c, 0.0) < qc["target_coord_min"]:
                bad(f"{c} 链坐标条件覆盖率 {coord_ratio.get(c)} < {qc['target_coord_min']}（靶标未固定）")
        if coord_ratio.get(qc["binder"], 0.0) > qc["binder_coord_max"]:
            bad(f"{qc['binder']} 链坐标条件覆盖率 {coord_ratio.get(qc['binder'])} "
                f"!= {qc['binder_coord_max']}（binder 不应被坐标条件锁死）")

        expmin = np.asarray(aa.annotation_expsegmin_1_residue)
        expmax = np.asarray(aa.annotation_expsegmax_1_residue)
        entry["expseg_minmax"] = {"min_unique": sorted(set(expmin.tolist()))[:5],
                                  "max_unique": sorted(set(expmax.tolist()))[:5]}
        if not (expmin == qc["expseg_expected"]).all() or not (expmax == qc["expseg_expected"]).all():
            bad(f"annotation_expsegmin/max 非全 {qc['expseg_expected']}（存在待膨胀段）")

        entry["status"] = "PASS" if not entry["fails"] else "FAIL"
        results.append(entry)
        failures += [f"{design_id}: {m}" for m in entry["fails"]]

    payload = {
        "version": "parents_qc_v2",
        "plan": {"path": plan.get("_plan_path") or str(rp.plan_path_of()),
                 "version": plan["version"]},
        "arm": {"mode": plan["mode"], "framework": plan["framework"], "arm": plan["arm"],
                "arm_key": plan["arm_key"]},
        "parent_qc": {k: qc[k] for k in ("chains", "targets", "binder", "mask_min", "mask_max",
                                         "mask_segments", "target_coord_min",
                                         "binder_coord_max", "expseg_expected")},
        "parents_tsv": str(parents_tsv),
        "parents_tsv_sha256": rp.sha256_of(parents_tsv) if parents_tsv.is_file() else "",
        "n_parents": len(results),
        "criteria": {
            "parse": "parse(config=ANNOTATED_CIF) 成功",
            "condition_categories": list(REQUIRED_CATEGORIES),
            "chains": f"== {list(qc['chains'])}",
            "binder_residues": f"== vhh_length（逐父本；binder={qc['binder']}）",
            "mask_segments": f"<M> 只在 {qc['binder']}，{qc['mask_min']}–{qc['mask_max']} 残基、"
                             f"恰 {qc['mask_segments']} 段",
            "coord_condition": f"靶标 {list(qc['targets'])} 覆盖率 ≥{qc['target_coord_min']} 且 "
                               f"{qc['binder']} 覆盖率 ≤{qc['binder_coord_max']}",
            "expseg": f"annotation_expsegmin/max 全 {qc['expseg_expected']}",
        },
        "status": "PASS" if not failures else "FAIL",
        "failures": failures,
        "parents": results,
    }
    rp.write_json(out, payload)
    if failures:
        for f in failures:
            print(f"  FAIL {f}", file=sys.stderr)
        rp.die(f"{plan['arm_key']}: G0 父本校验失败（{len(failures)} 项），详见 {rp.relative(out)}")
    print(f"G0 PASS {plan['arm_key']} parents={len(results)} → {rp.relative(out)}")
    for r in results:
        b = qc["binder"]
        print(f"  {r['parent_id']:>5} {r['design_id']} atoms={r['n_atoms']} "
              f"{b}={r['residue_counts'][b]} mask={r['mask_segments'][b]['n_residues']}"
              f"/{r['mask_segments'][b]['n_segments']}seg "
              f"coord({'/'.join(qc['chains'])})="
              + "/".join(f"{r['coord_condition_ratio'][c]:.2f}" for c in qc["chains"]))
    return 0


# --------------------------------------------------------------------------- #
# G1
# --------------------------------------------------------------------------- #
def cmd_smoke_gates(plan: dict, out: Path) -> int:
    np, parse, cfg = _load_parser()
    qc = _qc_cfg(plan)
    smoke = plan["smoke"]
    gates_spec = smoke["gates"]
    pp = rp.paths(plan, "smoke")
    parent_row = rp.smoke_parent_row(plan)
    parent_design_id = parent_row["design_id"]
    parent_cif = Path(parent_row["cif_path"])
    if not parent_cif.is_file():
        rp.die(f"冒烟父本 CIF 未找到：{parent_cif}")

    parent_aa = parse(str(parent_cif), config=cfg)["assemblies"]["1"][0]
    parent_h_len = int(len(_residue_index(np, parent_aa, qc["binder"])))
    parent_mask = _mask_segments(np, parent_aa).get(qc["binder"], {})
    p_target, _, _ = _ca_coords(np, parent_aa, qc["targets"])
    p_h, _, _ = _ca_coords(np, parent_aa, (qc["binder"],))

    sample_root = pp["REFINE_OUT"] / parent_design_id / smoke["ftag"] / "inference_samples"
    children = sorted(glob.glob(str(sample_root / "*" / "*_generated.cif")))
    gates: dict[str, dict] = {}
    # 只把 <eid> 形态的子目录算作子代目录；inference_samples/ 下还会有
    # foldseek_input_chains/ 这类生成侧自带的旁产物目录（不属于本次断言范围）。
    dirs = sorted(p for p in sample_root.glob("*")
                  if p.is_dir() and rp.parse_child_example_id(p.name) is not None) \
        if sample_root.is_dir() else []
    all_files = sorted(str(p) for p in sample_root.rglob("*") if p.is_file()) \
        if sample_root.is_dir() else []
    zst = [s for s in all_files if s.endswith(".zst")]
    inputs_cif = [s for s in all_files if Path(s).name.endswith("_input.cif")]
    job = [s for s in all_files if "_job" in Path(s).name]
    chain_cif = [s for s in all_files if Path(s).name.endswith("_chain.cif")]

    # gate 1：产物计数与命名
    per_dir_ok = all(len(list(d.glob("*_generated.cif"))) == 1 for d in dirs)
    n_expected = int(smoke["replicates"])
    gate1_ok = (len(children) == n_expected and len(dirs) == n_expected and per_dir_ok
                and not zst and not inputs_cif and not job)
    gates["gate1_artifact_names"] = {
        "ok": gate1_ok, "n_children": len(children), "n_dirs": len(dirs),
        "expected": n_expected, "each_dir_exactly_one": per_dir_ok,
        "n_zst": len(zst), "n_input_cif": len(inputs_cif), "n_job": len(job),
        "n_chain_cif_sideproduct": len(chain_cif),
        "forbidden": (zst + inputs_cif + job)[:10],
    }

    parsed: dict[str, object] = {}
    parse_fails: list[str] = []
    for path in children:
        try:
            parsed[path] = parse(path, config=cfg)["assemblies"]["1"][0]
        except Exception as exc:  # noqa: BLE001
            parse_fails.append(f"{Path(path).name}: {type(exc).__name__}: {exc}")
    gates["gate2_parse_chains"] = {"ok": not parse_fails, "failures": parse_fails,
                                   "n_parsed": len(parsed)}
    if not parse_fails and children:
        detail = []
        for path, aa in parsed.items():
            chains = sorted(set(np.asarray(aa.chain_id).tolist()))
            h_len = int(len(_residue_index(np, aa, qc["binder"])))
            seg = _mask_segments(np, aa).get(qc["binder"], {})
            ok = (chains == sorted(qc["chains"])
                  and h_len == parent_h_len
                  and seg.get("n_residues") == parent_mask.get("n_residues")
                  and seg.get("n_segments") == parent_mask.get("n_segments")
                  and seg.get("n_segments") == qc["mask_segments"])
            detail.append({"cif": Path(path).name, "chains": chains,
                           "binder_residues": h_len,
                           "binder_mask_residues": seg.get("n_residues"),
                           "mask_segments": seg.get("n_segments"), "ok": ok})
        gates["gate2_parse_chains"].update({"detail": detail,
                                           "ok": all(d["ok"] for d in detail),
                                           "expected_binder_residues": parent_h_len,
                                           "expected_mask_residues": parent_mask.get("n_residues"),
                                           "expected_mask_segments": parent_mask.get("n_segments")})

    target_rmsd: list[dict] = []
    h_rmsd: list[dict] = []
    h_coords: dict[str, object] = {}
    for path, aa in parsed.items():
        c_target, _, _ = _ca_coords(np, aa, qc["targets"])
        c_h, _, _ = _ca_coords(np, aa, (qc["binder"],))
        if c_target.shape != p_target.shape or c_h.shape != p_h.shape:
            target_rmsd.append({"cif": Path(path).name, "error": "CA 数不一致",
                                "child": [int(c_target.shape[0]), int(c_h.shape[0])],
                                "parent": [int(p_target.shape[0]), int(p_h.shape[0])]})
            continue
        h_coords[Path(path).name] = c_h
        target_rmsd.append({"cif": Path(path).name,
                            "rmsd": round(_rmsd(np, c_target, p_target), 4)})
        h_rmsd.append({"cif": Path(path).name,
                       "rmsd": round(_rmsd(np, c_h, p_h), 4),
                       "rmsd_superposed": round(_kabsch_rmsd(np, c_h, p_h), 4)})

    t_max = float(gates_spec["target_ca_rmsd_max"])
    target_ok = bool(target_rmsd) and all(
        "rmsd" in d and d["rmsd"] < t_max for d in target_rmsd)
    gates["gate3_target_ca_rmsd"] = {"ok": target_ok, "max": t_max, "detail": target_rmsd}

    lo = float(gates_spec["parent_child_h_ca_rmsd_min"])
    hi = float(gates_spec["parent_child_h_ca_rmsd_max"])
    pmin = float(gates_spec["pairwise_h_ca_rmsd_min"])
    h_ok = bool(h_rmsd) and all(lo < d["rmsd"] < hi for d in h_rmsd if "rmsd" in d)
    pairwise = []
    names = sorted(h_coords)
    for a, b in itertools.combinations(names, 2):
        ca, cb = h_coords[a], h_coords[b]
        if ca.shape == cb.shape:
            pairwise.append({"pair": [a, b], "rmsd": round(_rmsd(np, ca, cb), 4)})
    pair_ok = bool(pairwise) and all(d["rmsd"] > pmin for d in pairwise)
    gates["gate4_replicate_independence"] = {
        "ok": h_ok and pair_ok, "range": [lo, hi], "pairwise_min": pmin,
        "parent_child": h_rmsd, "pairwise": pairwise,
        "parent_child_ok": h_ok, "pairwise_ok": pair_ok,
    }

    all_ok = all(g["ok"] for g in gates.values())
    payload = {
        "version": "smoke_gates_v2",
        "plan": {"path": plan.get("_plan_path") or str(rp.plan_path_of()),
                 "version": plan["version"]},
        "arm": {"mode": plan["mode"], "framework": plan["framework"], "arm": plan["arm"],
                "arm_key": plan["arm_key"]},
        "parent_design_id": parent_design_id,
        "parent_cif": str(parent_cif),
        "parent_binder_residues": parent_h_len,
        "parent_mask": parent_mask,
        "ftag": smoke["ftag"],
        "expected_children": n_expected,
        "status": "PASS" if all_ok else "FAIL",
        "gates": gates,
    }
    rp.write_json(out, payload)
    for name, gate in gates.items():
        print(f"  {'OK  ' if gate['ok'] else 'FAIL'} {name}")
    if not all_ok:
        rp.die(f"{plan['arm_key']}: G1 结构门禁失败，详见 {rp.relative(out)}")
    print(f"G1 结构门禁 PASS {plan['arm_key']} → {rp.relative(out)}")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--plan", type=Path, default=rp.DEFAULT_PLAN)
    parser.add_argument("--mode", default=None)
    parser.add_argument("--framework", default=None)
    parser.add_argument("--arm", default=None)
    parser.add_argument("--out", type=Path, default=None)
    parser.add_argument("--smoke-gates", action="store_true",
                        help="跑 G1 结构门禁（需要先有冒烟生成产物）")
    args = parser.parse_args()

    plans = rp.iter_selected(args.plan, args.mode, args.framework, args.arm)
    if args.out is not None and len(plans) > 1:
        rp.die("--out 只能与单个 arm 一起使用")
    for plan in plans:
        pp = rp.paths(plan, "prod")
        if args.smoke_gates:
            out = args.out or (rp.paths(plan, "smoke")["REPORT"] / "smoke_gates.json")
            cmd_smoke_gates(plan, out)
        else:
            out = args.out or pp["PARENTS_QC"]
            cmd_parents(plan, out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
