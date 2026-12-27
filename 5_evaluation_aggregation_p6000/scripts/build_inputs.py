#!/usr/bin/env python3
"""阶段 5（p6000）输入农场：把 4_expend_generate_p6000 的 canonical 生成结构做成扁平软链。

为什么需要农场：
  * ``rfd4-evaluate`` 的 ``inputs=`` 会递归扫描目录内全部结构文件；把 4_expend 根
    或 ``inference_samples`` 根直接指进去会重复计数 / 混入 af3 refolded 与 apo 产物。
  * 同一 mode 下不同 seed 任务的 example_id 相同（``CD3__<framework>__<group>_repN``），
    直接扁平化会重名。因此本脚本为每个设计生成唯一软链名：
        CD3__<framework>__<mode>__s<seed>_rep<rep>_generated.cif
    它派生唯一 example_id，并用 manifest 的 batch/seed/rep/design_id 还原生成溯源。
  * FoldSeek 聚类分组键是 ``(output_base_dir, dataset_name, task)``，且
    ``dataset_name = inputs_dir.name``；同一 mode 共用一个叶子目录名才能得到一次
    全局聚类（与旧 5_evaluation 基线一致）。

用法：
    python scripts/build_inputs.py --mode P12 --arm seed_44_rep0          # 建/校验该 arm 农场（含序列元数据）
    python scripts/build_inputs.py --mode P123 --arm seed_43_rep0
    python scripts/build_inputs.py --mode P123 --arm seed_45_rep4
    python scripts/build_inputs.py --mode P12 --arm seed_44_rep0 --check  # 只校验，不创建
    python scripts/build_inputs.py --mode P12 --arm seed_44_rep0 --no-sequence
    python scripts/build_inputs.py --mode P12 --arm seed_44_rep0 --sequence-workers 16

每个候选 arm 落在各自子文件夹 ``inputs/<mode>/<framework>/<arm>/``；不合并不同候选。
"""

from __future__ import annotations

import argparse
import hashlib
import os
import re
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import eval_paths  # noqa: E402

MANIFEST_COLUMNS = [
    "mode",
    "framework",
    "arm",
    "batch",
    "seed",
    "candidate_slug",
    "global_rep",
    "rep",
    "design_id",
    "source_example_id",
    "example_id_gen",
    "cif_path",
    "bytes",
    "cif_sha256",
    "vhh_length",
    "sequence_sha256",
    "link_name",
    "link_path",
]

_REP_RE = re.compile(r"_rep(\d+)$")


def die(msg: str) -> "NoReturn":
    print(f"ERROR: {msg}", file=sys.stderr)
    raise SystemExit(1)


def sha256_of(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _seq_worker(args: tuple[str, str]) -> tuple[str, int, str, str] | None:
    """解析单个生成 CIF 的 designed chain（H）序列 → (example_id, length, sha256, sequence)。"""
    example_id, cif_str = args
    try:
        from biotite.structure.io.pdbx import CIFFile, get_structure
        from biotite.structure.info import one_letter_code

        cif = CIFFile.read(cif_str)
        st = get_structure(cif, model=1, altloc="first")
        h = st[st.chain_id == "H"]
        if len(h) == 0:
            return example_id, 0, "", ""
        seen: list[str] = []
        prev = object()
        for rid, rn in zip(h.res_id.tolist(), h.res_name.tolist()):
            if rid != prev:
                seen.append(str(rn))
                prev = rid
        seq = "".join(one_letter_code(rn) for rn in seen)
        return (example_id, len(seq), hashlib.sha256(seq.encode()).hexdigest(), seq)
    except Exception:  # noqa: BLE001 - 元数据缺失不应拖垮建农场
        return None


def compute_sequences(pairs: list[tuple[str, str]], workers: int) -> dict[str, tuple[int, str, str]]:
    """并行提取 (vhh_length, sequence_sha256, sequence)，缺依赖时返回空。"""
    try:
        import biotite  # noqa: F401
    except Exception:  # noqa: BLE001
        print("WARN: biotite 不可用，跳过 vhh_length/sequence_sha256（留空）", file=sys.stderr)
        return {}
    out: dict[str, tuple[int, str, str]] = {}
    workers = max(1, min(int(workers), len(pairs) or 1))
    if workers == 1:
        results = [_seq_worker(p) for p in pairs]
    else:
        with ProcessPoolExecutor(max_workers=workers) as ex:
            results = list(ex.map(_seq_worker, pairs, chunksize=16))
    n_fail = 0
    for res in results:
        if res is None:
            n_fail += 1
            continue
        eid, length, digest, seq = res
        if not seq:
            n_fail += 1
            continue
        out[eid] = (length, digest, seq)
    if n_fail:
        print(f"WARN: {n_fail}/{len(pairs)} 个 CIF 序列提取失败（对应列留空）", file=sys.stderr)
    return out


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--plan", type=Path, default=eval_paths.DEFAULT_PLAN)
    parser.add_argument("--mode", default=None, help="P12 / P123")
    parser.add_argument("--arm", default=None, help="候选 arm（P12: seed_44_rep0；P123: seed_43_rep0 / seed_45_rep4）")
    parser.add_argument("--check", action="store_true", help="只校验，不创建软链")
    parser.add_argument("--no-sequence", action="store_true", help="跳过 vhh_length/sequence_sha256")
    parser.add_argument("--sequence-workers", type=int, default=16, help="序列提取并行进程数")
    args = parser.parse_args()

    plan = eval_paths.load_plan(args.plan, mode=args.mode, arm=args.arm)
    if plan.get("mode") is None and plan.get("modes"):
        die("plan 有多个 mode，请用 --mode 指定（P12 / P123）")
    mode = str(plan.get("mode", plan.get("group")))
    arm = str(plan.get("arm") or "")
    framework = plan["framework"]
    group = plan["group"]
    expected = int(plan["expected_designs"])
    farm = eval_paths.farm(plan)
    farm_manifest = eval_paths.farm_manifest(plan)

    # --- 1. 校验源任务并构造行（按 seed 升序、rep 升序） ---------------------
    eval_paths.check_one(plan)
    sources = sorted(plan["sources"], key=lambda s: int(s.get("seed", 0)))
    raw: list[tuple[dict, int, Path]] = []
    for source in sources:
        start = int(source.get("rep_start", 0))
        end = int(source.get("rep_end", -1))
        for rep in range(start, end + 1):
            raw.append((source, rep, eval_paths.source_cif_path(plan, source, rep)))

    rows: list[dict] = []
    seen_names: set[str] = set()
    seen_design_ids: set[str] = set()
    for global_rep, (source, rep, cif_path) in enumerate(raw):
        seed = str(source["seed"])
        eid = eval_paths.source_example_id(plan, rep)
        if not cif_path.is_file():
            die(f"源 CIF 不存在：{cif_path}")
        if cif_path.name != f"{eid}_generated.cif":
            die(f"源 CIF 名 {cif_path.name} 与派生 example_id {eid} 不一致")
        link_name = f"CD3__{framework}__{group}__s{seed}_rep{rep}_generated.cif"
        design_id = f"design_{group}_{framework}_{arm + '_' if arm else ''}s{seed}_rep{rep:03d}"
        if link_name in seen_names:
            die(f"软链名重复：{link_name}")
        if design_id in seen_design_ids:
            die(f"design_id 重复：{design_id}")
        seen_names.add(link_name)
        seen_design_ids.add(design_id)
        size = cif_path.stat().st_size
        digest = sha256_of(cif_path)
        rows.append({
            "mode": mode,
            "framework": framework,
            "arm": arm,
            "batch": str(source["batch"]),
            "seed": seed,
            "candidate_slug": str(source.get("candidate_slug", "")),
            "global_rep": str(global_rep),
            "rep": str(rep),
            "design_id": design_id,
            "source_example_id": eid,
            "example_id_gen": eid,
            "cif_path": str(cif_path),
            "bytes": str(size),
            "cif_sha256": digest,
            "vhh_length": "",
            "sequence_sha256": "",
            "link_name": link_name,
            "link_path": str(farm / link_name),
        })

    if len(rows) != expected:
        die(f"汇总行数 {len(rows)} != expected_designs {expected}")
    if sorted(int(r["global_rep"]) for r in rows) != list(range(expected)):
        die("global_rep 不是连续 0..{}".format(expected - 1))

    # --- 1b. 与 4_expend 自带的 sample_manifest.tsv 交叉校验 sha256/字节数 ----
    for source in sources:
        bdir = eval_paths.batch_dir(plan, source)
        sm_path = bdir / "sample_manifest.tsv"
        if not sm_path.is_file():
            continue
        expected_sha = {}
        with sm_path.open(newline="", encoding="utf-8") as fh:
            import csv as _csv
            for r in _csv.DictReader(fh, delimiter="\t"):
                expected_sha[r["example_id"]] = (r.get("sha256", ""), r.get("bytes", ""))
        for row in rows:
            if row["seed"] != str(source["seed"]):
                continue
            eid = row["source_example_id"]
            if eid in expected_sha:
                sha, nbytes = expected_sha[eid]
                if sha and sha != row["cif_sha256"]:
                    die(f"{row['cif_path']} sha256 与 sample_manifest 不一致（{eid}）")
                if nbytes and nbytes != row["bytes"]:
                    die(f"{row['cif_path']} 字节数与 sample_manifest 不一致（{eid}）")

    # --- 2. 序列元数据（可并行；失败不致命） ---------------------------------
    if not args.no_sequence:
        pairs = [(r["design_id"], r["cif_path"]) for r in rows]
        seqs = compute_sequences(pairs, args.sequence_workers)
        for row in rows:
            hit = seqs.get(row["design_id"])
            if hit:
                row["vhh_length"] = str(hit[0])
                row["sequence_sha256"] = hit[1]

    # --- 3. 建/校验软链 -------------------------------------------------------
    created = skipped = retargeted = 0
    for row in rows:
        cif_path = Path(row["cif_path"])
        link = farm / row["link_name"]
        wanted = Path(os.path.realpath(cif_path))
        if link.is_symlink():
            target = Path(os.path.realpath(link))
            if target != wanted:
                if target.exists():
                    die(f"{link} 已指向其它目标（{target}），拒绝覆盖")
                if args.check:
                    die(f"--check 失败：{link} 指向已失效目标 {target}；请先不带 --check 运行以重建软链")
                link.unlink()
                os.symlink(cif_path, link)
                retargeted += 1
            else:
                skipped += 1
        elif link.exists():
            die(f"{link} 是普通文件而非软链，拒绝覆盖")
        else:
            if args.check:
                die(f"--check 失败：缺少软链 {link}")
            farm.mkdir(parents=True, exist_ok=True)
            os.symlink(cif_path, link)
            created += 1
        if not wanted.is_file():
            die(f"软链不可解析：{link}")

    # --- 4. 硬断言 ------------------------------------------------------------
    on_disk = sorted(p.name for p in farm.iterdir() if p.suffix == ".cif") if farm.is_dir() else []
    if len(on_disk) != expected:
        die(f"农场内 CIF 计数 {len(on_disk)} != {expected}（farm={farm}）")
    if len(set(on_disk)) != len(on_disk):
        die("农场内存在同名 CIF")
    extra = set(on_disk) - seen_names
    if extra:
        die(f"农场内混入非本 mode 的 CIF：{sorted(extra)[:3]}")

    # --- 5. 写 manifest ------------------------------------------------------
    if not args.check:
        farm_manifest.parent.mkdir(parents=True, exist_ok=True)
        with farm_manifest.open("w", encoding="utf-8", newline="") as fh:
            fh.write("\t".join(MANIFEST_COLUMNS) + "\n")
            for row in rows:
                fh.write("\t".join(str(row.get(c, "")) for c in MANIFEST_COLUMNS) + "\n")

    n_seq = sum(1 for r in rows if r["sequence_sha256"])
    print(f"OK  mode={mode} arm={arm or '-'} designs={len(rows)}  created_links={created}  retargeted_links={retargeted}  existing_links={skipped}")
    print(f"    framework={framework}  arm={arm or '-'}  farm={farm}")
    print(f"    manifest={farm_manifest}  sequence_meta={n_seq}/{len(rows)}")
    print("    seed 分布=" + str({b: sum(1 for r in rows if r["batch"] == b)
                              for b in sorted({r["batch"] for r in rows})}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
