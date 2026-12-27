#!/usr/bin/env python3
"""步骤 3：把每个 arm 的父本 canonical CIF 按三档复制成软链。

布局（每个 arm 独立，位于 ``<mode>/<framework>/<arm>/`` 下）：
    refine_inputs/<ftag>/<design_id>__<ftag>.cif -> <parents.tsv 的 cif_path>

动态臂：默认遍历 ``refine_paths.py`` 自动发现的全部 arm，可用
``--mode/--framework/--arm`` 过滤。

为什么按档位分目录：一档一次 Hydra 调用只能接受一个
``partial_trajectory_fraction_steps``，因此每个 (父本, 档位) 必须是独立任务、
独立 ``out_dir``；软链名带 ``__<ftag>`` 保证输入文件 stem 在 arm 内全局唯一，
生成的子代 id 才能被 ``<design_id>__<ftag>_rep<k>`` 正则无歧义解析。

用法：
    python3 scripts/build_refine_inputs.py            # 建/修软链（全部 arm）
    python3 scripts/build_refine_inputs.py --check    # 幂等校验，不写文件
"""

from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import refine_paths as rp


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--plan", type=Path, default=rp.DEFAULT_PLAN)
    parser.add_argument("--mode", default=None)
    parser.add_argument("--framework", default=None)
    parser.add_argument("--arm", default=None)
    parser.add_argument("--check", action="store_true", help="只校验，不建链")
    args = parser.parse_args()

    plans = rp.iter_selected(args.plan, args.mode, args.framework, args.arm)
    for plan in plans:
        pp = rp.paths(plan, "prod")
        parents = rp.read_tsv(pp["PARENTS_TSV"], delimiter="\t")
        rp.validate_parent_count(len(parents), plan, str(pp["PARENTS_TSV"]))
        spec = rp.selection_spec(plan)
        if spec["k_mode"] == "exact" and len(parents) != spec["k"]:
            rp.die(f"{plan['arm_key']}: parents.tsv 行数 {len(parents)} != k={spec['k']}")

        tasks = rp.build_tasks(plan, parents, "prod")
        stems = [Path(t["input_cif"]).stem for t in tasks]
        if len(set(stems)) != len(stems):
            dup = sorted({s for s in stems if stems.count(s) > 1})
            rp.die(f"{plan['arm_key']}: 输入 stem 不唯一：{dup}")

        created, kept, problems = 0, 0, []
        expected_names: dict[str, set[str]] = {f["tag"]: set() for f in rp.fractions(plan)}
        for task in tasks:
            expected_names[task["ftag"]].add(
                rp.refine_input_path(pp, task["design_id"], task["ftag"]).name)
        # 清理上一轮父本集合遗留的软链（仅非 --check 时删除；--check 只报告）
        for frac in rp.fractions(plan):
            d = pp["REFINE_INPUTS"] / frac["tag"]
            if not d.is_dir():
                continue
            for p in sorted(d.iterdir()):
                if p.name in expected_names[frac["tag"]]:
                    continue
                if p.is_symlink():
                    if args.check:
                        problems.append(f"{frac['tag']}: 存在非本轮软链 {p.name}")
                    else:
                        p.unlink()
                else:
                    problems.append(f"{frac['tag']}: 存在非本轮实体文件 {p.name}")
        for task in tasks:
            design_id, ftag = task["design_id"], task["ftag"]
            row = next(p for p in parents if p["design_id"] == design_id)
            target = Path(row["cif_path"])
            link = rp.refine_input_path(pp, design_id, ftag)
            if not args.check:
                link.parent.mkdir(parents=True, exist_ok=True)

            if not target.is_file():
                problems.append(f"{design_id}: 目标 CIF 不存在 {target}")
                continue
            for banned in ("_job", "_shards"):
                if banned in str(target):
                    problems.append(f"{design_id}: 目标路径含禁止片段 {banned}：{target}")

            if link.is_symlink():
                current = os.readlink(link)
                if Path(current) == target:
                    kept += 1
                    continue
                if Path(current).exists():
                    problems.append(f"{design_id}/{ftag}: 软链已指向其它活文件 {current}")
                    continue
                if args.check:
                    problems.append(f"{design_id}/{ftag}: 软链失效需重建 {current}")
                    continue
                link.unlink()
            elif link.exists():
                problems.append(f"{design_id}/{ftag}: 同名实体文件已存在（非软链）{link}")
                continue

            if not args.check:
                link.symlink_to(target)
                created += 1

        # 目录级断言：每个 ftag 恰好 len(parents) 条，且没有多余实体/目录
        for frac in rp.fractions(plan):
            d = pp["REFINE_INPUTS"] / frac["tag"]
            if not d.is_dir():
                problems.append(f"缺少档位目录 {d}")
                continue
            entries = list(d.iterdir())
            links = [p for p in entries if p.is_symlink()]
            others = [p for p in entries if not p.is_symlink()]
            if len(links) != len(parents):
                problems.append(f"{frac['tag']}: 软链 {len(links)} != {len(parents)}")
            if others:
                problems.append(f"{frac['tag']}: 存在非软链条目 {[p.name for p in others][:5]}")

        if problems:
            for p in problems:
                print(f"  FAIL {p}", file=sys.stderr)
            rp.die(f"{plan['arm_key']}: {len(problems)} 项未通过")
        if args.check:
            print(f"CHECK OK {plan['arm_key']} tasks={len(tasks)} 每档 {len(parents)} 条，全部指向 canonical CIF")
        else:
            print(f"OK {plan['arm_key']} tasks={len(tasks)} created={created} kept={kept}")
            print(f"   {rp.relative(pp['REFINE_INPUTS'])}/<ftag>/<design_id>__<ftag>.cif")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
