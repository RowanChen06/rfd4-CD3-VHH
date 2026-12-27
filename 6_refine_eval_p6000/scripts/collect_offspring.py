#!/usr/bin/env python3
"""步骤 8：把每个 arm 的生成产物收敛成**扁平农场** + ``_manifest.tsv``。

为什么必须扁平：``evaluate.py`` 用 ``iter_structure_files(inputs_dir)`` 递归
``**/*``，且 ``example_id = <stem>_<hash(相对路径,8)>``。若直接把
``refine_output/`` 交给评估，``_chain.cif``、``_input.cif`` 和嵌套目录都会被
当成额外设计。因此这里只挑 ``*_generated.cif``，按 ``<child_example_id>
_generated.cif`` 平铺进 ``eval_inputs/<dataset_name>/``，并落一份一一对应的
manifest 作为后续 compare 的唯一映射。

目录名解析：``refine_output/<design_id>/<ftag>/inference_samples/
<design_id>__<ftag>_rep<k>/<design_id>__<ftag>_rep<k>_generated.cif``
（``rep`` 编号**不补零**）。

动态臂：默认遍历自动发现的全部 arm，可用 ``--mode/--framework/--arm`` 过滤。
父本过滤：环境变量 ``CD3_REFINE_PARENTS`` 非空时只收集所选父本的子代，其它父本
已生成的产物被忽略；为空时保持全量严格模式。

用法：
    python3 scripts/collect_offspring.py                 # 建/修农场 + manifest（全部 arm）
    python3 scripts/collect_offspring.py --check         # 幂等校验，不写文件
    python3 scripts/collect_offspring.py --scope smoke   # 冒烟子树
"""

from __future__ import annotations

import argparse
import glob
import os
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import refine_paths as rp

MANIFEST_COLUMNS = [
    "mode", "framework", "arm",
    "design_id", "parent_id", "ftag", "fraction", "replicate",
    "child_example_id", "child_cif_path", "bytes", "sha256",
    "parent_design_id", "parents_sha256",
]


def expected_matrix(plan: dict, parents: list[dict], scope: str) -> list[dict]:
    """预期子代矩阵：prod 为 父本×档位×reps；smoke 为 1 父本 × 1 档 × smoke.replicates。"""
    by_design = {r["design_id"]: r for r in parents}
    frac_by_tag = {f["tag"]: f for f in rp.fractions(plan)}
    if scope == "prod":
        pairs = [(r["design_id"], f["tag"]) for r in parents for f in rp.fractions(plan)]
        reps = int(plan["sweep"]["replicates"])
    else:
        smoke = plan["smoke"]
        row = rp.smoke_parent_row(plan)
        pairs = [(row["design_id"], smoke["ftag"])]
        reps = int(smoke["replicates"])
    matrix: list[dict] = []
    for design_id, ftag in pairs:
        if design_id not in by_design:
            rp.die(f"{design_id} 不在 parents.tsv")
        for k in range(reps):
            matrix.append({
                "mode": plan["mode"],
                "framework": plan["framework"],
                "arm": plan["arm"],
                "design_id": design_id,
                "parent_id": by_design[design_id]["parent_id"],
                "parent_design_id": design_id,
                "ftag": ftag,
                "fraction": str(frac_by_tag[ftag]["value"]),
                "replicate": k,
                "child_example_id": rp.child_example_id(design_id, ftag, k),
                "parents_sha256": by_design[design_id]["cif_sha256"],
            })
    return matrix


def scan(pp: dict, allowed_design_ids: set[str] | None = None
         ) -> tuple[dict[str, Path], list[str]]:
    """返回 {child_example_id: cif_path} 与噪声清单。

    ``allowed_design_ids`` 非空时，只扫描本次选中的父本目录；其它父本已生成的
    子代被静默忽略（供 --parents 子集运行使用），不改变全量运行时的严格性。
    """
    found: dict[str, Path] = {}
    noise: list[str] = []
    pattern = str(pp["REFINE_OUT"] / "*" / "*" / "inference_samples" / "*" / "*_generated.cif")
    for path in sorted(glob.glob(pattern)):
        p = Path(path)
        eid = p.parent.name
        design_dir = p.parents[3].name if len(p.parents) > 3 else ""
        if allowed_design_ids is not None and design_dir not in allowed_design_ids:
            continue
        if p.name != f"{eid}_generated.cif":
            noise.append(f"文件名与目录名不符：{p}")
            continue
        parsed = rp.parse_child_example_id(eid)
        if parsed is None:
            noise.append(f"目录名不符合 <design_id>__<ftag>_rep<k>：{eid}")
            continue
        # 父本目录必须与 eid 解析出的 design_id / ftag 一致
        # p.parents: [0]=<eid> [1]=inference_samples [2]=<ftag> [3]=<design_id>
        ftag_dir = p.parents[2].name
        if (design_dir, ftag_dir) != (parsed["design_id"], parsed["ftag"]):
            noise.append(f"目录层级与 eid 不一致：{p} → {design_dir}/{ftag_dir}")
            continue
        if eid in found:
            noise.append(f"child_example_id 重复：{eid}（{found[eid]} 与 {p}）")
            continue
        found[eid] = p
    return found, noise


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--plan", type=Path, default=rp.DEFAULT_PLAN)
    parser.add_argument("--mode", default=None)
    parser.add_argument("--framework", default=None)
    parser.add_argument("--arm", default=None)
    parser.add_argument("--scope", choices=("prod", "smoke"), default="prod")
    parser.add_argument("--check", action="store_true", help="只校验，不写文件")
    args = parser.parse_args()

    plans = rp.iter_selected(args.plan, args.mode, args.framework, args.arm)
    for plan in plans:
        pp = rp.paths(plan, args.scope)
        tokens = rp.parent_filter_tokens()
        if args.scope == "prod":
            parents = rp.active_parent_rows(plan, "prod")
            allowed = {r["design_id"] for r in parents} if tokens else None
        else:
            parents = rp.read_tsv(pp["PARENTS_TSV"], delimiter="\t")
            allowed = None
        matrix = expected_matrix(plan, parents, args.scope)
        found, noise = scan(pp, allowed)

        expected_ids = [m["child_example_id"] for m in matrix]
        if len(set(expected_ids)) != len(expected_ids):
            rp.die(f"{plan['arm_key']}: 预期 child_example_id 不唯一")
        missing = [e for e in expected_ids if e not in found]
        extra = sorted(set(found) - set(expected_ids))
        problems: list[str] = list(noise)
        if missing:
            problems.append(f"缺 {len(missing)} 个子代，例如 {missing[:5]}")
        if extra:
            problems.append(f"多出 {len(extra)} 个非预期子代，例如 {extra[:5]}")

        farm = pp["EVAL_FARM"]
        if not args.check:
            farm.mkdir(parents=True, exist_ok=True)
        expected_link_names = {f"{m['child_example_id']}_generated.cif" for m in matrix}
        if farm.is_dir():
            for p in sorted(farm.iterdir()):
                if p.name in expected_link_names or p.name == "_manifest.tsv":
                    continue
                if p.is_symlink():
                    if args.check:
                        problems.append(f"农场存在非本轮软链：{p.name}")
                    else:
                        p.unlink()
                else:
                    problems.append(f"农场存在非本轮文件：{p.name}")
        rows: list[dict] = []
        if not missing and not extra:
            for meta in matrix:
                eid = meta["child_example_id"]
                src = found[eid]
                link = farm / f"{eid}_generated.cif"
                size = src.stat().st_size
                if size <= 0:
                    problems.append(f"{eid}: 产物 size=0")
                    continue
                if link.is_symlink():
                    current = os.readlink(link)
                    if Path(current) != src:
                        if Path(current).exists():
                            problems.append(f"{eid}: 农场软链已指向其它活文件 {current}")
                            continue
                        if not args.check:
                            link.unlink()
                            link.symlink_to(src)
                        else:
                            problems.append(f"{eid}: 农场软链失效需重建 {current}")
                            continue
                elif link.exists():
                    problems.append(f"{eid}: 农场同名实体文件已存在（非软链）{link}")
                    continue
                elif not args.check:
                    link.symlink_to(src)
                rows.append({
                    **{k: meta[k] for k in ("mode", "framework", "arm", "design_id",
                                            "parent_id", "ftag", "fraction", "replicate",
                                            "child_example_id", "parent_design_id",
                                            "parents_sha256")},
                    "child_cif_path": str(src),
                    "bytes": str(size),
                    "sha256": rp.sha256_of(src),
                })

        # 农场硬断言：只允许 *_generated.cif 软链 + _manifest.tsv
        entries = [p for p in farm.iterdir() if p.name != "_manifest.tsv"] if farm.is_dir() else []
        subdirs = [p.name for p in entries if p.is_dir()]
        if subdirs:
            problems.append(f"农场内出现子目录：{subdirs[:5]}")
        bad_names = [p.name for p in entries
                     if p.is_file() and not p.name.endswith("_generated.cif")]
        if bad_names:
            problems.append(f"农场内出现非 *_generated.cif：{bad_names[:5]}")
        for p in entries:
            if p.is_symlink() and not p.exists():
                problems.append(f"农场软链失效：{p.name}")
        n_links = len([p for p in entries if p.name.endswith("_generated.cif")])
        if n_links != len(matrix):
            problems.append(f"农场 *_generated.cif 计数 {n_links} != 预期 {len(matrix)}")
        if len(rows) != len(matrix):
            problems.append(f"manifest 待写行数 {len(rows)} != 预期 {len(matrix)}")

        if problems:
            for p in problems[:30]:
                print(f"  FAIL {p}", file=sys.stderr)
            rp.die(f"{plan['arm_key']}: {len(problems)} 项未通过（scope={args.scope}）")

        manifest = farm / "_manifest.tsv"
        if args.check:
            old = rp.read_tsv(manifest, delimiter="\t") if manifest.is_file() else []
            if len(old) != len(rows):
                rp.die(f"{manifest} 行数 {len(old)} != 重算 {len(rows)}")
            diffs = [(o.get("child_example_id"), c) for o, c in zip(old, rows)
                     if any(str(o.get(k, "")) != str(c[k]) for k in MANIFEST_COLUMNS)]
            if diffs:
                rp.die(f"{manifest} 与重算有 {len(diffs)} 处差异，例如 {diffs[0]}")
            print(f"CHECK OK {plan['arm_key']} children={len(rows)} farm={rp.relative(farm)}")
            continue

        rp.write_tsv(manifest, rows, MANIFEST_COLUMNS)
        total_bytes = sum(int(r["bytes"]) for r in rows)
        print(f"OK {plan['arm_key']} children={len(rows)} farm={rp.relative(farm)}")
        if tokens:
            n_active = len({m["design_id"] for m in matrix})
            print(f"   父本过滤：{','.join(tokens)}；本次仅处理 {n_active} 个父本")
        print(f"   manifest={rp.relative(manifest)} 源总字节={total_bytes / 2**20:.1f} MiB")
        n_frac = len(rp.fractions(plan)) if args.scope == "prod" else 1
        print(f"   每档 {len(rows) // n_frac if n_frac else len(rows)} 条")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
