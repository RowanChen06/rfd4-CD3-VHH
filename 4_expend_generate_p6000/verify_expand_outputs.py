#!/usr/bin/env python3
"""CD3-VHH 扩大生成验收器（p6000 / 8 卡）与分片规范化工具。

候选清单支持两种写法：
  * 3_small_generate_eval_p6000 的 ..._generated.cif（通过初筛的生成候选），按
    (group,framework) 去重后映射回 2_annotated-cif/inputs 下的框架 annotated 输入；
  * 直接给出 <INPUT_ROOT>/<P12|P123>/<framework>/CD3__<framework>__<group>.cif。

默认验收（p6000）：
  - inference_samples/ 目录集合精确等于 <base>_rep{offset}..rep{offset+N-1}
  - 每个目录存在同名 <example_id>_generated.cif，非空、头部合法、可被 gemmi 完整解析
  - af3 模式：per_example_metrics.csv 恰好 N 行、ID 覆盖完整，含 AF3 refolding 指标列，
    antibody/ppi 的 all_metrics_present 全为 1，且每个 rep 的 AF3 refolded CIF /
    confidence JSON 齐全
  - design 模式：含 hotspot_obedience.hotspot_obedience，不允许 oracle_* / refolded 列
  - hotspot_sampling.jsonl（P12）唯一 example_id 覆盖全部 rep（重复行只告警），
    采样热点合法且固定热点为 E56 OE2 / E79 OE1
  - run_status.tsv 最后一次 exit_code=0；generate.log 无 Traceback/OOM 且含
    "Generation complete"
  - sample_manifest.tsv 恰好 N 行
  - verify_report.tsv 列：group framework expected generated missing extra empty
    bad_cif csv_rows audit_unique exit_code status

--canonicalize：
  将 8 卡官方分片（gen_njobs=8 / job_id=0..7，rep{0..24}_job{0..7}）合并为上述
  canonical 布局：整个 rep 目录（含 AF3 refolded CIF/confidence JSON）重命名为全局
  rep0..199，CIF 内 data_ 与 _entry.id 同步重写，CSV 中的路径同步改写；
  合并 per_example_metrics_job*.csv / hotspot_sampling_job*.jsonl / generate_job*.log；
  分片原始件归档到 <out>/_shards/，并重写 run_info.txt / run_status.tsv。

用法：
  python3 verify_expand_outputs.py --root <4_expend_generate_p6000> \
      --candidates <3_small_generate_eval_p6000/pass_candidates.json> --num-replicates 200
  # 指定输入根目录 / 批次目录：
  python3 verify_expand_outputs.py --root <out> --input-root <2_annotated-cif/inputs> \
      --candidates <pass_candidates.json> --num-replicates 200 --batch-name batch01_seed42
  python3 verify_expand_outputs.py ... --canonicalize
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import re
import shutil
import sys
from datetime import datetime
from pathlib import Path

try:
    import gemmi
except Exception:  # noqa: BLE001
    gemmi = None

FIXED_HOTSPOTS = {("E", 56, "GLU", "OE2"), ("E", 79, "GLU", "OE1")}
FATAL_PATTERNS = ("Traceback (most recent call last)", "CUDA out of memory", "torch.OutOfMemoryError")
SHARD_DIR_RE = re.compile(r"^(?P<base>.+)_rep(?P<rep>\d+)_job(?P<job>\d+)$")
SINGLE_SHARD_RE = re.compile(r"^(?P<base>.+)_job(?P<job>\d+)$")
AF3_REQUIRED_COLUMNS = (
    "oracle_ppi.overall_plddt",
    "oracle_ppi.ptm_coi",
    "oracle_ppi.min_ipae_coi",
    "refolded_backbone_rmsd.rmsd",
    "refolded_target_aligned_binder_rmsd.rmsd",
    "refolded_target_backbone_aligned_binder_rmsd.rmsd",
    "oracle_apo.apo.overall_plddt",
    "oracle_apo.apo.ptm_coi",
    "refolded_apo_holo_rmsd.apo.rmsd",
)
AF3_GATE_COLUMNS = ("antibody.all_metrics_present", "ppi.all_metrics_present")
AF3_ARTIFACT_SUFFIXES = (
    "_af3_ppi_refolded.cif",
    "_af3_ppi_confidences.json",
    "_apo_af3_apo_refolded.cif",
    "_apo_af3_apo_confidences.json",
)
REPORT_COLUMNS = [
    "group",
    "framework",
    "task",
    "expected",
    "generated",
    "missing",
    "extra",
    "empty",
    "bad_cif",
    "csv_rows",
    "audit_unique",
    "exit_code",
    "status",
]


def read_run_info(out: Path) -> dict[str, str]:
    """读取 run_info.txt 的 key=value（缺失时返回空字典）。"""
    info: dict[str, str] = {}
    path = out / "run_info.txt"
    if not path.is_file():
        return info
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if "=" in line:
            key, value = line.split("=", 1)
            info[key] = value
    return info


def read_status(out: Path) -> dict[str, str]:
    status: dict[str, str] = {}
    path = out / "run_status.tsv"
    if not path.is_file():
        return status
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if "\t" in line:
            key, value = line.split("\t", 1)
            status[key] = value
    return status


def _finite(value) -> bool:
    if value in (None, ""):
        return False
    try:
        return math.isfinite(float(value))
    except (TypeError, ValueError):
        return False


def is_finite(value) -> bool:
    return _finite(value)


def is_one(value) -> bool:
    return _finite(value) and abs(float(value) - 1.0) < 1e-9


def replicate_shares(total: int, njobs: int) -> list[int]:
    """与 generate.split_replicates_by_job 一致：余数优先分配给低 job id。"""
    base, remainder = divmod(total, njobs)
    return [base + int(j < remainder) for j in range(njobs)]


def shard_job(name: str) -> int | None:
    """从分片目录名解析 job（兼容 _repK_jobJ 与单 replicate 的 _jobJ 两种写法）。"""
    match = SHARD_DIR_RE.fullmatch(name) or SINGLE_SHARD_RE.fullmatch(name)
    return int(match.group("job")) if match else None


def shard_local_rep(name: str) -> int:
    match = SHARD_DIR_RE.fullmatch(name)
    return int(match.group("rep")) if match else 0


def candidate_slug(candidate: Path) -> str:
    """与 run_expand_generate.sh 一致的生成候选短标签：seed_<S>_rep<k>。"""
    seed = ""
    for part in reversed(candidate.parts[:-1]):
        if part.startswith("seed_"):
            seed = part
            break
    stem = candidate.name
    if stem.endswith("_generated.cif"):
        stem = stem[: -len("_generated.cif")]
    rep = re.search(r"_rep(\d+)$", stem)
    rep_label = f"rep{rep.group(1)}" if rep else stem
    return f"seed_{seed[len('seed_'):]}_{rep_label}" if seed else rep_label


def discover_candidates(
    pass_json: Path,
    input_root: Path,
    root: Path,
    only: str | None,
    batch_name: str | None = None,
    per_candidate: bool = False,
    seeds_per_candidate: int = 0,
    seed_start: int = 0,
) -> list[dict]:
    if seeds_per_candidate > 0:
        per_candidate = True
    data = json.loads(pass_json.read_text(encoding="utf-8"))
    inputs = data.get("inputs")
    if not isinstance(inputs, list) or not inputs:
        raise SystemExit("ERROR: 候选清单 'inputs' 必须是非空列表")
    annotated = re.compile(re.escape(str(input_root)) + r"/(P12|P123)/([^/]+)/CD3__\2__\1\.cif")
    generated = re.compile(
        r"/(P12|P123)/([^/]+)/(?:seed_[^/]+/)?inference_samples/[^/]+/[^/]+_generated\.cif$"
    )
    tasks: dict[tuple, dict] = {}
    order: list[tuple] = []
    for raw in inputs:
        path = Path(os.path.abspath(os.path.expanduser(str(raw))))
        match = annotated.fullmatch(str(path))
        if match:
            group, framework = match.group(1), match.group(2)
            input_path = path
            generated_candidate = False
        else:
            match = generated.search(str(path))
            if not match:
                raise SystemExit(
                    "ERROR: 候选路径不符合规范（既非 annotated 输入，也非 3_small "
                    f"..._generated.cif）: {path}"
                )
            group, framework = match.group(1), match.group(2)
            input_path = input_root / group / framework / f"CD3__{framework}__{group}.cif"
            generated_candidate = True
        if not input_path.is_file() or input_path.stat().st_size == 0:
            raise SystemExit(f"ERROR: 框架 annotated 输入缺失或为空: {input_path}")
        key = (group, framework, str(path)) if (per_candidate and generated_candidate) else (group, framework)
        if key not in tasks:
            out = root / group / framework
            task_label = candidate_slug(path) if (per_candidate and generated_candidate) else framework
            if per_candidate and generated_candidate:
                out = out / candidate_slug(path)
            if batch_name:
                out = out / batch_name
                task_label = f"{task_label}/{batch_name}"
            tasks[key] = {
                "input": input_path,
                "group": group,
                "framework": framework,
                "out": out,
                "task_label": task_label,
                "sources": [],
            }
            order.append(key)
        tasks[key]["sources"].append(path)
    if seeds_per_candidate > 0:
        result = []
        for cidx, key in enumerate(order):
            for step in range(seeds_per_candidate):
                seed = seed_start + cidx * seeds_per_candidate + step
                task = dict(tasks[key])
                task["out"] = tasks[key]["out"] / f"seed_{seed}"
                task["task_label"] = f"{tasks[key]['task_label']}/seed_{seed}"
                task["seed"] = seed
                result.append(task)
    else:
        result = [tasks[key] for key in order]
    if only:
        result = [t for t in result if f"{t['group']}/{t['framework']}" == only]
    if not result:
        raise SystemExit("ERROR: 没有可验收的候选")
    return result


def check_hotspot_audit(path: Path, expected: set[str]) -> tuple[bool, int, int, set[str], str]:
    if not path.is_file():
        return False, 0, 0, set(), "audit:missing"
    lines = 0
    bad = 0
    ids: set[str] = set()
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        lines += 1
        try:
            record = json.loads(line)
        except json.JSONDecodeError:
            bad += 1
            continue
        ids.add(str(record.get("example_id", "")))
        fixed = {
            (h.get("chain"), int(h.get("auth_res_id", -1)), h.get("residue"), h.get("atom"))
            for h in record.get("fixed_hotspots", [])
        }
        sampled = record.get("sampled_P3_hotspot") or {}
        distances = record.get("distance_to_P1_P2_A") or []
        try:
            sampled_res = int(sampled.get("auth_res_id", -1))
            sasa = float(record.get("P3_atom_sasa_A2", 0.0))
            dist_ok = len(distances) == 2 and all(float(d) >= 5.0 - 1e-6 for d in distances)
        except (TypeError, ValueError):
            bad += 1
            continue
        ok = (
            fixed == FIXED_HOTSPOTS
            and sampled.get("chain") == "E"
            and 100 <= sampled_res <= 105
            and sasa >= 1.0 - 1e-6
            and dist_ok
        )
        if not ok:
            bad += 1
    missing = expected - ids
    reason = "" if not missing else f"audit_missing_ids={len(missing)}"
    return (bad == 0 and not missing and bool(ids)), lines, bad, ids, reason


def inspect_cif(cif: Path, min_bytes: int) -> str | None:
    """返回失败原因；None 表示通过。"""
    try:
        size = cif.stat().st_size
    except OSError as exc:
        return f"stat:{exc}"
    if size == 0:
        return "empty"
    if size < min_bytes:
        return f"small:{size}"
    try:
        with cif.open("rb") as handle:
            head = handle.read(65536).decode("latin-1", errors="replace")
    except OSError as exc:
        return f"read:{exc}"
    if not re.search(r"(?m)^\s*data_", head) or "_atom_site." not in head:
        return "header"
    if gemmi is not None:
        try:
            block = gemmi.cif.read(str(cif)).sole_block()
            if not block or not block.name:
                return "gemmi_empty_block"
        except Exception as exc:  # noqa: BLE001
            return f"gemmi:{exc}"
    return None


def write_manifest(out: Path, expected_ids: list[str], generated_dir: Path) -> int:
    rows = 0
    manifest = out / "sample_manifest.tsv"
    with manifest.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["example_id", "cif_path", "bytes", "sha256"])
        for example_id in expected_ids:
            cif = generated_dir / example_id / f"{example_id}_generated.cif"
            if not cif.is_file():
                continue
            digest = hashlib.sha256(cif.read_bytes()).hexdigest()
            writer.writerow([example_id, str(cif.relative_to(out)), cif.stat().st_size, digest])
            rows += 1
    return rows


def _write_lines(path: Path, pairs: list[tuple[str, str]]) -> None:
    tmp = path.with_name(f".{path.name}.tmp")
    with tmp.open("w", encoding="utf-8") as handle:
        for key, value in pairs:
            handle.write(f"{key}={value}\n")
    os.replace(tmp, path)


def _write_status(path: Path, pairs: list[tuple[str, str]]) -> None:
    tmp = path.with_name(f".{path.name}.tmp")
    with tmp.open("w", encoding="utf-8") as handle:
        for key, value in pairs:
            handle.write(f"{key}\t{value}\n")
    os.replace(tmp, path)


def write_design_index(out: Path, info: dict[str, str]) -> int:
    """从 _shards/id_map.tsv 生成设计索引（身份/种子/链/哈希），供账本摄入。"""
    id_map = out / "_shards" / "id_map.tsv"
    if not id_map.is_file():
        return 0
    seeds = [int(value) for value in info.get("job_seeds", "").split() if value.strip().isdigit()]
    chain = info.get("chain_of_interest", "")
    rows = 0
    with id_map.open(newline="", encoding="utf-8") as source, (out / "design_index.tsv").open(
        "w", newline="", encoding="utf-8"
    ) as target:
        reader = csv.DictReader(source, delimiter="\t")
        writer = csv.writer(target, delimiter="\t")
        writer.writerow(
            ["example_id", "design_id", "global_rep", "job", "seed", "chain_of_interest",
             "cif_relpath", "bytes", "sha256"]
        )
        for row in reader:
            new_id = row["new_id"]
            job = int(row["job"])
            global_rep = int(row["global_rep"])
            cif = out / "inference_samples" / new_id / f"{new_id}_generated.cif"
            if not cif.is_file():
                continue
            seed = seeds[job] if job < len(seeds) else ""
            slug = info.get("candidate_slug", "")
            design_id = (
                f"design_{info.get('group', '')}_{info.get('framework', '')}"
                + (f"_{slug}" if slug else "")
                + f"_rep{global_rep:03d}"
            )
            writer.writerow(
                [
                    new_id,
                    design_id,
                    global_rep,
                    job,
                    seed,
                    chain,
                    str(cif.relative_to(out)),
                    cif.stat().st_size,
                    hashlib.sha256(cif.read_bytes()).hexdigest(),
                ]
            )
            rows += 1
    return rows


def canonicalize_task(
    task: dict,
    num_replicates: int,
    rep_offset: int = 0,
    metrics_mode: str = "design",
    chain_of_interest: str = "",
) -> str:
    """把 8 卡分片目录合并为全局 rep 布局（保留分片原始件与 AF3 产物）。"""
    out: Path = task["out"]
    base = f"CD3__{task['framework']}__{task['group']}"
    info = read_run_info(out)
    samples = out / "inference_samples"
    shards_root = out / "_shards"

    if not out.is_dir() or not samples.is_dir():
        raise SystemExit(f"ERROR: 输出目录或 inference_samples 不存在: {out}")

    shard_dirs = [
        p
        for p in samples.iterdir()
        if p.is_dir()
        and p.name.startswith(base + "_")
        and (SHARD_DIR_RE.fullmatch(p.name) or SINGLE_SHARD_RE.fullmatch(p.name))
    ]
    canonical_ids = [f"{base}_rep{i}" for i in range(rep_offset, rep_offset + num_replicates)]
    if not shard_dirs:
        if all((samples / i / f"{i}_generated.cif").is_file() for i in canonical_ids):
            if not (out / "design_index.tsv").is_file():
                write_design_index(out, info)
            return f"SKIP {task['group']}/{task['framework']}: 已是全局 rep 布局"
        raise SystemExit(
            f"ERROR: {out} 既无分片目录也无完整 rep{rep_offset}.."
            f"rep{rep_offset + num_replicates - 1}，无法规范化"
        )

    try:
        njobs = int(info.get("njobs", "0"))
    except ValueError:
        njobs = 0
    jobs_seen = sorted({job for p in shard_dirs if (job := shard_job(p.name)) is not None})
    if njobs <= 1:
        njobs = max(jobs_seen) + 1
    if jobs_seen != list(range(njobs)):
        raise SystemExit(f"ERROR: 分片 job 编号不连续: {jobs_seen}")

    shares = replicate_shares(num_replicates, njobs)
    offsets = [sum(shares[:j]) for j in range(njobs)]
    entries = []  # (old_id, new_id, job, src)
    missing: list[str] = []
    for j in range(njobs):
        local_ids = (
            [f"{base}_job{j}"]
            if shares[j] == 1
            else [f"{base}_rep{k}_job{j}" for k in range(shares[j])]
        )
        for k, old_id in enumerate(local_ids):
            new_id = f"{base}_rep{rep_offset + offsets[j] + k}"
            src = samples / old_id / f"{old_id}_generated.cif"
            if not src.is_file() or src.stat().st_size == 0:
                missing.append(old_id)
            entries.append((old_id, new_id, j, src))
    expected_shards = {e[0] for e in entries}
    actual_shards = {p.name for p in shard_dirs}
    if missing:
        raise SystemExit(f"ERROR: 分片产物缺失/为空 {len(missing)} 个，例如 {missing[:3]}")
    if actual_shards != expected_shards:
        extra = sorted(actual_shards - expected_shards)
        raise SystemExit(f"ERROR: inference_samples 含非预期分片目录: {extra[:5]}")

    shards_root.mkdir(parents=True, exist_ok=True)
    stage = shards_root / "canonical_samples.staging"
    if stage.exists():
        shutil.rmtree(stage)
    stage.mkdir(parents=True)
    for old_id, new_id, _j, src in entries:
        dst_dir = stage / new_id
        # 整个 rep 目录一起搬（generated CIF + AF3 refolded CIF/confidence JSON）。
        shutil.copytree(src.parent, dst_dir)
        old_bytes, new_bytes = old_id.encode(), new_id.encode()
        for path in sorted(dst_dir.rglob("*")):
            if not path.is_file():
                continue
            if path.name.startswith(old_id):
                path.rename(path.with_name(new_id + path.name[len(old_id):]))
        for path in sorted(dst_dir.rglob("*")):
            if not path.is_file() or path.suffix not in (".cif", ".json"):
                continue
            data = path.read_bytes()
            if old_bytes in data:
                path.write_bytes(data.replace(old_bytes, new_bytes))
        if not (dst_dir / f"{new_id}_generated.cif").is_file():
            raise SystemExit(f"ERROR: 规范化后缺少 generated CIF: {dst_dir}")

    # 合并 per-example 指标 CSV（design 模式必需；none 模式可选，保持列顺序与数值）
    metrics_dir = out / "inference_metrics"
    csv_paths = [metrics_dir / f"per_example_metrics_job{j}.csv" for j in range(njobs)]
    csv_present = [path.is_file() for path in csv_paths]
    header_ref: list[str] | None = None
    merged_rows: list[tuple[int, dict]] = []
    tmp_csv: Path | None = None
    if any(csv_present):
        if not all(csv_present):
            missing = [path.name for path, present in zip(csv_paths, csv_present) if not present]
            raise SystemExit(f"ERROR: 分片指标 CSV 部分缺失: {missing}")
        for j, share in enumerate(shares):
            csv_path = csv_paths[j]
            with csv_path.open(newline="", encoding="utf-8") as handle:
                reader = csv.DictReader(handle)
                header = reader.fieldnames or []
                rows = list(reader)
            if header_ref is None:
                header_ref = header
            elif header != header_ref:
                raise SystemExit(f"ERROR: 分片 CSV 列不一致: {csv_path}")
            if len(rows) != share:
                raise SystemExit(f"ERROR: {csv_path.name} 行数 {len(rows)}，期望 {share}")
            for row in rows:
                old_id = str(row.get("example_id", ""))
                match = re.fullmatch(re.escape(base) + r"(?:_rep(\d+))?_job(\d+)", old_id)
                if not match or int(match.group(2)) != j:
                    raise SystemExit(f"ERROR: 非预期 example_id: {old_id}")
                k = int(match.group(1) or 0)
                if k >= share:
                    raise SystemExit(f"ERROR: example_id 本地编号越界: {old_id}")
                g = rep_offset + offsets[j] + k
                new_id = f"{base}_rep{g}"
                # 同一行里所有含旧 example_id 的路径（designed / refolded / confidence）同步改写。
                for key, value in row.items():
                    if isinstance(value, str) and old_id in value:
                        row[key] = value.replace(old_id, new_id)
                row["example_id"] = new_id
                if "designed_structure_path" in row:
                    row["designed_structure_path"] = str(samples / new_id / f"{new_id}_generated.cif")
                merged_rows.append((g, row))
        merged_rows.sort(key=lambda item: item[0])
        expected_range = list(range(rep_offset, rep_offset + num_replicates))
        if [g for g, _ in merged_rows] != expected_range:
            raise SystemExit(
                f"ERROR: 合并后 example_id 未覆盖 rep{rep_offset}..rep{rep_offset + num_replicates - 1}"
            )
        tmp_csv = metrics_dir / ".per_example_metrics.csv.tmp"
        with tmp_csv.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=header_ref or [])
            writer.writeheader()
            for _g, row in merged_rows:
                writer.writerow(row)
    elif metrics_mode in ("design", "af3"):
        raise SystemExit(f"ERROR: 缺少分片指标 CSV: {metrics_dir}/per_example_metrics_job*.csv")

    # 合并 P12 热点审计（审计 ID 为 dataset 级 repK，无 _jobN）
    tmp_audit: Path | None = None
    if task["group"] == "P12":
        audit_records: list[tuple[int, dict]] = []
        for j, share in enumerate(shares):
            audit_path = out / f"hotspot_sampling_job{j}.jsonl"
            if not audit_path.is_file():
                raise SystemExit(f"ERROR: 缺少分片审计: {audit_path}")
            for line in audit_path.read_text(encoding="utf-8").splitlines():
                if not line.strip():
                    continue
                record = json.loads(line)
                match = re.fullmatch(
                    re.escape(base) + r"(?:_rep(\d+))?", str(record.get("example_id", ""))
                )
                if not match:
                    raise SystemExit(f"ERROR: 审计 example_id 非预期: {record.get('example_id')}")
                k = int(match.group(1) or 0)
                if k >= share:
                    raise SystemExit(f"ERROR: 审计本地编号越界: {record.get('example_id')}")
                global_rep = rep_offset + offsets[j] + k
                record["example_id"] = f"{base}_rep{global_rep}"
                audit_records.append((global_rep, record))
        audit_records.sort(key=lambda item: item[0])
        expected_range = list(range(rep_offset, rep_offset + num_replicates))
        if [g for g, _ in audit_records] != expected_range:
            raise SystemExit(
                f"ERROR: 合并后审计未唯一覆盖 rep{rep_offset}..rep{rep_offset + num_replicates - 1}"
            )
        tmp_audit = out / ".hotspot_sampling.jsonl.tmp"
        with tmp_audit.open("w", encoding="utf-8") as handle:
            for _g, record in audit_records:
                handle.write(json.dumps(record, ensure_ascii=False) + "\n")

    # 合并日志并校验每个分片均正常结束
    log_parts: list[str] = []
    for j in range(njobs):
        log_path = out / f"generate_job{j}.log"
        if not log_path.is_file():
            raise SystemExit(f"ERROR: 缺少分片日志: {log_path}")
        text = log_path.read_text(encoding="utf-8", errors="replace")
        if "Generation complete" not in text:
            raise SystemExit(f"ERROR: {log_path.name} 缺少 'Generation complete'")
        for pattern in FATAL_PATTERNS:
            if pattern in text:
                raise SystemExit(f"ERROR: {log_path.name} 含致命错误: {pattern}")
        if not text.endswith("\n"):
            text += "\n"
        log_parts.append(f"===== shard job{j} =====\n{text}")
    tmp_log = out / ".generate.log.tmp"
    tmp_log.write_text("".join(log_parts), encoding="utf-8")

    # Hydra 配置保留 job0（各 job 仅 job_id/hydra.run.dir 不同）
    tmp_hydra = shards_root / "canonical_hydra.staging"
    if tmp_hydra.exists():
        shutil.rmtree(tmp_hydra)
    hydra_src = out / "hydra_job0"
    if hydra_src.is_dir():
        shutil.copytree(hydra_src, tmp_hydra)

    # 原子换入 Spec 布局
    archived_samples = shards_root / "inference_samples.shards"
    if archived_samples.exists():
        raise SystemExit(f"ERROR: 已存在归档分片目录，拒绝覆盖: {archived_samples}")
    samples.rename(archived_samples)
    stage.rename(samples)
    if tmp_csv is not None:
        os.replace(tmp_csv, metrics_dir / "per_example_metrics.csv")
    if tmp_audit is not None:
        os.replace(tmp_audit, out / "hotspot_sampling.jsonl")
    os.replace(tmp_log, out / "generate.log")
    if tmp_hydra.exists():
        target = out / "hydra"
        if target.exists():
            shutil.rmtree(target)
        tmp_hydra.rename(target)

    # 归档分片原始件 + ID 映射
    id_map_path = shards_root / "id_map.tsv"
    with id_map_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["old_id", "new_id", "job", "local_rep", "global_rep"])
        for old_id, new_id, j in [(e[0], e[1], e[2]) for e in entries]:
            local = shard_local_rep(old_id)
            global_rep = int(new_id.rsplit("_rep", 1)[1])
            writer.writerow([old_id, new_id, j, local, global_rep])
    for j in range(njobs):
        dest = shards_root / f"job{j}"
        dest.mkdir(exist_ok=True)
        for name in (
            f"generate_job{j}.log",
            f"generate_job{j}.pid",
            f"hotspot_sampling_job{j}.jsonl",
            f"hydra_job{j}",
        ):
            src = out / name
            if src.exists():
                shutil.move(str(src), str(dest / name))
        for name in (f"per_example_metrics_job{j}.csv", f"aggregated_metrics_job{j}.csv"):
            src = metrics_dir / name
            if src.exists():
                shutil.move(str(src), str(dest / name))

    # 重写 run_info / run_status 为 Spec 单 job 口径（保留分片命令与退出码）
    status = read_status(out)
    started = status.get("started", datetime.now().astimezone().isoformat(timespec="seconds"))
    finished = status.get("finished", started)
    elapsed = status.get("elapsed_seconds", "")
    shard_codes = status.get("job_exit_codes", "")
    shutil.copy2(out / "run_info.txt", shards_root / "run_info.shards.txt")
    shutil.copy2(out / "run_status.tsv", shards_root / "run_status.shards.tsv")

    info_pairs: list[tuple[str, str]] = [
        ("group", task["group"]),
        ("framework", task["framework"]),
        ("candidate_slug", info.get("candidate_slug", "")),
        ("input", info.get("input", str(task["input"]))),
        ("input_sha256", info.get("input_sha256", "")),
        ("num_replicates", str(num_replicates)),
        ("batch_size", info.get("batch_size", "")),
        ("seed", info.get("seed", "")),
        ("rep_offset", str(rep_offset)),
        ("chain_of_interest", chain_of_interest or info.get("chain_of_interest", "")),
        ("njobs", "1"),
        ("physical_gpus", info.get("physical_gpus", "")),
        ("job_seeds", info.get("job_seeds", "")),
        ("layout", "canonical"),
        ("merged_from_jobs", str(njobs)),
        ("canonicalized_at", datetime.now().astimezone().isoformat(timespec="seconds")),
        ("metrics_mode", info.get("metrics_mode", metrics_mode)),
        ("metrics_tags", info.get("metrics_tags", "")),
        ("source_candidates", info.get("source_candidates", "")),
        ("ckpt_bundle", info.get("ckpt_bundle", "")),
        ("sampler_sha256", info.get("sampler_sha256", "")),
    ]
    for j in range(njobs):
        if f"command_job{j}" in info:
            info_pairs.append((f"command_job{j}", info[f"command_job{j}"]))
    _write_lines(out / "run_info.txt", info_pairs)

    metrics_csv = metrics_dir / "per_example_metrics.csv"
    metrics_desc = str(metrics_csv) if tmp_csv is not None else ""
    audit_desc = str(out / "hotspot_sampling.jsonl") if task["group"] == "P12" else ""
    _write_status(
        out / "run_status.tsv",
        [
            ("started", started),
            ("finished", finished),
            ("exit_code", "0"),
            ("elapsed_seconds", elapsed),
            ("generated_cifs", str(num_replicates)),
            ("metrics_csv", metrics_desc),
            ("hotspot_audit", audit_desc),
            ("physical_gpus", info.get("physical_gpus", "")),
            ("njobs", "1"),
            ("merged_from_jobs", str(njobs)),
            ("shard_exit_codes", shard_codes),
        ],
    )
        
    write_design_index(out, read_run_info(out))
    return (
        f"MERGED {task['group']}/{task['framework']}: {njobs} 分片 -> "
        f"rep{rep_offset}..{rep_offset + num_replicates - 1}"
    )


def check_task(task: dict, num_replicates: int, min_bytes: int, rep_offset: int = 0,
               metrics_mode: str = "design") -> dict:
    out: Path = task["out"]
    base = f"CD3__{task['framework']}__{task['group']}"
    expected_ids = [f"{base}_rep{i}" for i in range(rep_offset, rep_offset + num_replicates)]
    expected = set(expected_ids)
    samples_dir = out / "inference_samples"
    notes: list[str] = []

    sample_dirs: set[str] = set()
    extra_entries = 0
    if samples_dir.is_dir():
        for entry in samples_dir.iterdir():
            if entry.is_dir():
                sample_dirs.add(entry.name)
            else:
                extra_entries += 1
    missing_dirs = expected - sample_dirs
    extra_dirs = sample_dirs - expected

    generated = 0
    empty = 0
    bad_cif = 0
    bad_examples: list[str] = []
    for example_id in expected_ids:
        cif = samples_dir / example_id / f"{example_id}_generated.cif"
        if not cif.is_file():
            if len(bad_examples) < 8:
                bad_examples.append(f"missing:{example_id}")
            continue
        reason = inspect_cif(cif, min_bytes)
        if reason is None:
            generated += 1
            continue
        if reason == "empty":
            empty += 1
        else:
            bad_cif += 1
        if len(bad_examples) < 8:
            bad_examples.append(f"{reason}:{example_id}")

    extra_generated = 0
    if samples_dir.is_dir():
        for cif in samples_dir.glob("*/*_generated.cif"):
            stem = cif.name[: -len("_generated.cif")]
            if stem not in expected:
                extra_generated += 1

    csv_path = out / "inference_metrics" / "per_example_metrics.csv"
    csv_rows = 0
    csv_ids: set[str] = set()
    csv_ok = False
    csv_missing_cols: list[str] = []
    af3_cols: list[str] = []
    af3_gate_fail_rows = 0
    af3_value_missing_rows = 0
    if csv_path.is_file():
        with csv_path.open(newline="", encoding="utf-8") as handle:
            reader = csv.DictReader(handle)
            fieldnames = reader.fieldnames or []
            rows = list(reader)
        csv_rows = len(rows)
        csv_ids = {str(row.get("example_id", "")) for row in rows}
        if metrics_mode in ("design", "af3") and "hotspot_obedience.hotspot_obedience" not in fieldnames:
            csv_missing_cols.append("hotspot_obedience.hotspot_obedience")
        af3_cols = [
            name for name in fieldnames if name and (name.startswith("oracle_") or "refolded" in name)
        ]
        if metrics_mode == "af3":
            csv_missing_cols.extend(c for c in AF3_REQUIRED_COLUMNS if c not in fieldnames)
            for row in rows:
                if not all(is_one(row.get(column)) for column in AF3_GATE_COLUMNS):
                    af3_gate_fail_rows += 1
                if not all(is_finite(row.get(column)) for column in AF3_REQUIRED_COLUMNS):
                    af3_value_missing_rows += 1
            csv_ok = (
                csv_rows == num_replicates
                and csv_ids == expected
                and not csv_missing_cols
                and af3_gate_fail_rows == 0
                and af3_value_missing_rows == 0
            )
        elif metrics_mode == "design":
            csv_ok = (
                csv_rows == num_replicates
                and csv_ids == expected
                and not csv_missing_cols
                and not af3_cols
            )
        else:
            csv_ok = csv_rows == num_replicates and csv_ids == expected and not af3_cols
    elif metrics_mode in ("design", "af3"):
        csv_missing_cols.append("<csv missing>")
    else:
        # ~metrics：CSV 可缺失；若仍产出 identity/seed/generation 行则只校验 ID 与无 AF3 列
        csv_ok = True
        notes.append("metrics_off_no_csv")

    audit_ok = True
    audit_lines = 0
    audit_bad = 0
    audit_unique = 0
    if task["group"] == "P12":
        audit_ok, audit_lines, audit_bad, audit_ids, audit_reason = check_hotspot_audit(
            out / "hotspot_sampling.jsonl", expected
        )
        audit_unique = len(audit_ids)
        if audit_reason:
            notes.append(audit_reason)
        extra_ids = audit_ids - expected
        if extra_ids:
            audit_ok = False
            notes.append(f"audit_extra_ids={len(extra_ids)}")
        duplicates = audit_lines - len(audit_ids)
        if duplicates > 0:
            notes.append(f"audit_duplicates={duplicates}")

    status = read_status(out)
    exit_code = status.get("exit_code", "")

    log_path = out / "generate.log"
    log_text = log_path.read_text(encoding="utf-8", errors="replace") if log_path.is_file() else ""
    fatal_found = [pattern for pattern in FATAL_PATTERNS if pattern in log_text]
    has_complete = "Generation complete" in log_text

    af3_artifacts = 0
    if out.is_dir():
        shards_dir = out / "_shards"
        for path in out.rglob("*"):
            if not path.is_file() or shards_dir in path.parents:
                continue
            if "refolded" in path.name or "_af3_" in path.name or "_apo_af3_" in path.name:
                af3_artifacts += 1
    af3_artifact_missing = 0
    if metrics_mode == "af3" and samples_dir.is_dir():
        for example_id in expected_ids:
            for suffix in AF3_ARTIFACT_SUFFIXES:
                artifact = samples_dir / example_id / f"{example_id}{suffix}"
                if not artifact.is_file() or artifact.stat().st_size == 0:
                    af3_artifact_missing += 1

    manifest_rows = write_manifest(out, expected_ids, samples_dir) if out.is_dir() else 0

    ok = (
        generated == num_replicates
        and not missing_dirs
        and empty == 0
        and bad_cif == 0
        and not extra_dirs
        and extra_generated == 0
        and extra_entries == 0
        and csv_ok
        and audit_ok
        and exit_code == "0"
        and not fatal_found
        and has_complete
        and (af3_artifact_missing == 0 if metrics_mode == "af3" else af3_artifacts == 0)
        and manifest_rows == num_replicates
    )

    if missing_dirs:
        notes.append(f"missing_dirs={len(missing_dirs)}")
    if extra_dirs:
        notes.append(f"extra_dirs={len(extra_dirs)}")
    if extra_generated:
        notes.append(f"extra_generated={extra_generated}")
    if bad_examples:
        notes.append("examples=" + ",".join(bad_examples))
    if csv_missing_cols:
        notes.append("csv_missing=" + ",".join(csv_missing_cols))
    if af3_cols:
        notes.append(f"af3_columns={len(af3_cols)}")
    if af3_gate_fail_rows:
        notes.append(f"af3_gate_failed_rows={af3_gate_fail_rows}")
    if af3_value_missing_rows:
        notes.append(f"af3_value_missing_rows={af3_value_missing_rows}")
    if af3_artifact_missing:
        notes.append(f"af3_artifact_missing={af3_artifact_missing}")
    if metrics_mode == "af3" and af3_artifacts:
        notes.append(f"af3_artifacts={af3_artifacts}")
    if fatal_found:
        notes.append("fatal=" + ",".join(fatal_found))
    if not has_complete:
        notes.append("log_missing_complete")
    if metrics_mode != "af3" and af3_artifacts:
        notes.append(f"refold_artifacts={af3_artifacts}")
    if gemmi is None:
        notes.append("gemmi_unavailable")

    return {
        "group": task["group"],
        "framework": task["framework"],
        "task": task.get("task_label", out.name),
        "expected": num_replicates,
        "generated": generated,
        "missing": len(missing_dirs),
        "extra": len(extra_dirs) + extra_generated + extra_entries,
        "empty": empty,
        "bad_cif": bad_cif,
        "csv_rows": csv_rows,
        "audit_unique": audit_unique,
        "exit_code": exit_code,
        "status": "OK" if ok else "FAIL",
        "notes": "; ".join(notes),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="CD3-VHH 扩大生成验收器（p6000 / 多卡）")
    parser.add_argument("--root", type=Path, required=True, help="4_expend_generate_p6000 输出根目录")
    parser.add_argument("--candidates", type=Path, required=True, help="pass_candidates.json")
    parser.add_argument(
        "--input-root",
        type=Path,
        default=Path(__file__).resolve().parent.parent / "2_annotated-cif" / "inputs",
        help="2_annotated-cif/inputs 根目录（默认按脚本位置推导）",
    )
    parser.add_argument("--num-replicates", type=int, default=200)
    parser.add_argument("--rep-offset", type=int, default=0, help="本批全局 rep 起始（默认 0）")
    parser.add_argument("--metrics-mode", choices=("af3", "design", "none"), default="af3")
    parser.add_argument("--chain-of-interest", default="", help="写入 run_info/design_index 的链标识")
    parser.add_argument("--min-cif-bytes", type=int, default=100_000)
    parser.add_argument("--only", default=None, help="只处理 <P12|P123>/<framework>")
    parser.add_argument("--out", type=Path, default=None, help="只处理指定输出目录（精确匹配）")
    parser.add_argument(
        "--per-candidate",
        action="store_true",
        help="按生成候选拆任务，输出到 <root>/<group>/<framework>/<seedX_repY>/",
    )
    parser.add_argument(
        "--seeds-per-candidate",
        type=int,
        default=0,
        help="每个候选拆成 N 个 seed 任务，输出 <candidate>/seed_<S>/（需 --per-candidate）",
    )
    parser.add_argument("--seed-start", type=int, default=42, help="seed 模式下首个候选的起始 seed")
    parser.add_argument(
        "--batch-name",
        default=None,
        help="新布局批次目录名（batchNN_seedS）；给出时输出为 root/<group>/<framework>/<batch-name>",
    )
    parser.add_argument("--report", type=Path, default=None, help="verify_report.tsv 输出路径")
    parser.add_argument(
        "--canonicalize",
        action="store_true",
        help="把 8 卡分片产物合并为 canonical 的 rep0..N-1 布局（不执行验收）",
    )
    args = parser.parse_args()

    root = args.root.resolve()
    input_root = args.input_root.resolve()
    tasks = discover_candidates(
        args.candidates.resolve(),
        input_root,
        root,
        args.only,
        args.batch_name,
        per_candidate=args.per_candidate,
        seeds_per_candidate=args.seeds_per_candidate,
        seed_start=args.seed_start,
    )
    if args.out is not None:
        selected = args.out.resolve()
        tasks = [task for task in tasks if task["out"].resolve() == selected]
        if not tasks:
            raise SystemExit(f"ERROR: --out {selected} 未匹配任何候选任务")

    if args.canonicalize:
        failed = 0
        for task in tasks:
            try:
                message = canonicalize_task(
                    task,
                    args.num_replicates,
                    rep_offset=args.rep_offset,
                    metrics_mode=args.metrics_mode,
                    chain_of_interest=args.chain_of_interest,
                )
                print(message)
            except SystemExit as exc:
                print(str(exc), file=sys.stderr)
                failed += 1
        return 1 if failed else 0

    rows = [
        check_task(task, args.num_replicates, args.min_cif_bytes, args.rep_offset, args.metrics_mode)
        for task in tasks
    ]

    if args.report is not None:
        report = args.report
    elif args.batch_name and len(tasks) == 1:
        report = tasks[0]["out"] / "verify_report.tsv"
    else:
        report = root / "verify_report.tsv"
    report.parent.mkdir(parents=True, exist_ok=True)
    with report.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=REPORT_COLUMNS, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)

    failed = 0
    for row in rows:
        flag = "OK  " if row["status"] == "OK" else "FAIL"
        label = f"{row['group']}/{row['framework']}"
        if row["task"] != row["framework"]:
            label = f"{label}/{row['task']}"
        print(
            f"[{flag}] {label}: "
            f"generated={row['generated']}/{row['expected']} missing={row['missing']} "
            f"extra={row['extra']} empty={row['empty']} bad_cif={row['bad_cif']} "
            f"csv_rows={row['csv_rows']} audit_unique={row['audit_unique']} "
            f"exit_code={row['exit_code']}"
        )
        if row["notes"]:
            print(f"       notes: {row['notes']}")
        if row["status"] != "OK":
            failed += 1
    print(f"报告: {report}")
    if failed:
        print(f"FAILED: {failed}/{len(rows)} 个候选未通过验收", file=sys.stderr)
        return 1
    print(f"PASS: {len(rows)} 个候选全部通过验收")
    return 0


if __name__ == "__main__":
    sys.exit(main())
