#!/usr/bin/env python3
"""阶段 6（p6000）路径与计划解析：``config/refine_plan_p6000.json`` 是唯一事实源。

**动态分层**：不写死 P12 / P123 / framework / arm。每次运行从
``5_evaluation_aggregation_p6000`` 的目录树自动发现全部
``<mode>/<framework>/<arm>``：

* 发现依据（任一即纳入候选）：
  - ``reports/<mode>/<framework>/<arm>/per_design_wide.csv``
  - ``reports/<mode>/<framework>/<arm>/foldseek_clusters_tm50.tsv``
  - ``inputs/<mode>/<framework>/<arm>/_manifest.tsv``
* 完整可运行 arm 需要同时具备 ``per_design_wide.csv`` 与 ``_manifest.tsv``；
  ``foldseek_clusters_tm50.tsv`` 缺失时仅记录 warning 并自动降级为全部
  ``require`` 通过者（prefer 不可用）。
* 新增 mode / framework / arm 只要按三级目录放入 stage5 产物，本阶段无需改配置
  或脚本即可自动遍历。

父本规则、三档 fraction、生成/评估 Hydra 覆盖、6 条保留判据、审计列基线全部从
plan 读取；bash 驱动 ``run_refine.sh`` 通过 ``--shell`` 拿路径与数组，脚本内不拼
Hydra 参数。

运行期父本过滤：环境变量 ``CD3_REFINE_PARENTS``（runner 用 ``--parents``）可从
``parents.tsv`` 的已选父本池中只取一个子集；``--list-arms`` / ``--tasks`` /
``--shell`` 与下游 collect/compare/report/overall 均按该目标集计算。为空表示全量。

常用入口：
    python3 scripts/refine_paths.py --list-arms          # mode<TAB>framework<TAB>arm
    python3 scripts/refine_paths.py --check              # 零 GPU 校验全部发现 arm
    python3 scripts/refine_paths.py --mode P12 --check   # 只校验某 mode
    python3 scripts/refine_paths.py --mode P12 --framework ADI-98218_seed_10086 \
        --arm seed_44_rep0 --json
    eval "$(python3 scripts/refine_paths.py --mode ... --framework ... --arm ... --shell)"
"""

from __future__ import annotations

import argparse
import csv
import fnmatch
import hashlib
import io
import json
import os
import re
import shlex
import sys
from pathlib import Path

REFINE_ROOT = Path(__file__).resolve().parents[1]
CD3_ROOT = REFINE_ROOT.parent
DEFAULT_PLAN = REFINE_ROOT / "config" / "refine_plan_p6000.json"
PARENT_FILTER_ENV = "CD3_REFINE_PARENTS"

REQUIRED_PLAN_KEYS = (
    "version", "status", "discovery", "parent_selection", "parent_qc",
    "sweep", "generate", "evaluate", "audit", "keep_criteria", "paths",
    "smoke", "budget",
)
REQUIRED_DISCOVERY_KEYS = (
    "stage5_root", "reports_root", "inputs_root", "wide_csv",
    "farm_manifest", "dataset_name_template",
)

WIDE_REQUIRED_COLUMNS = (
    "design_id", "global_rep", "oracle_ppi.min_ipae_coi",
    "refolded_target_aligned_binder_rmsd.rmsd", "oracle_ppi.ptm_coi",
    "oracle_ppi.plddt_coi", "antibody.pass", "ppi.pass",
    "interchain_interactions.hbond_atom_pair_count_coi",
    "interchain_interactions.saltbridge_residue_pair_count_coi",
    "interchain_interactions.pistack_residue_pair_count_coi",
)
MANIFEST_REQUIRED_COLUMNS = (
    "design_id", "cif_path", "cif_sha256", "vhh_length", "batch",
)
CLUSTER_REQUIRED_COLUMNS = ("design_id", "example_id", "is_representative")

# 子代目录名：<design_id>__<ftag>_rep<k>（rep 编号不补零）
CHILD_EID_RE = re.compile(r"^(?P<design_id>design_.+?)__(?P<ftag>f\d{3})_rep(?P<k>\d+)$")

_RAW_CACHE: dict[tuple[str, int, int], dict] = {}
_DISCOVERY_CACHE: dict[tuple[str, int, int], tuple[list[dict], list[dict]]] = {}


def die(msg: str) -> "NoReturn":
    print(f"ERROR: {msg}", file=sys.stderr)
    raise SystemExit(1)


# --------------------------------------------------------------------------- #
# plan / discovery
# --------------------------------------------------------------------------- #
def _plan_key(path: Path) -> tuple[str, int, int]:
    st = path.stat()
    return (str(path.resolve()), st.st_mtime_ns, st.st_size)


def raw_plan(path: Path | str | None = None) -> dict:
    plan_path = Path(path) if path else DEFAULT_PLAN
    if not plan_path.is_file():
        die(f"缺少配置：{plan_path}")
    key = _plan_key(plan_path)
    if key in _RAW_CACHE:
        return _RAW_CACHE[key]
    try:
        raw = json.loads(plan_path.read_text(encoding="utf-8"))
    except json.JSONDecodeError as exc:
        die(f"{plan_path} JSON 解析失败：{exc}")
    missing = [k for k in REQUIRED_PLAN_KEYS if k not in raw]
    if missing:
        die(f"{plan_path} 缺少字段：{missing}")
    if raw.get("status") != "FROZEN":
        die(f"{plan_path} 的 status={raw.get('status')}，必须是 FROZEN")
    _RAW_CACHE[key] = raw
    return raw


def plan_path_of(path: Path | str | None = None) -> Path:
    return (Path(path) if path else DEFAULT_PLAN).resolve()


def _deep_merge(base: dict, override: dict) -> dict:
    out = dict(base)
    for key, value in (override or {}).items():
        if key.startswith("_"):
            continue
        if isinstance(value, dict) and isinstance(out.get(key), dict):
            out[key] = _deep_merge(out[key], value)
        else:
            out[key] = value
    return out


def _format_dataset_name(raw: dict, mode: str, framework: str, arm: str) -> str:
    template = str((raw.get("discovery") or {}).get("dataset_name_template") or "")
    if not template:
        die("discovery.dataset_name_template 为空")
    try:
        name = template.format(mode=mode, framework=framework, arm=arm)
    except KeyError as exc:
        die(f"dataset_name_template 含未知占位符：{exc}")
    name = re.sub(r"[^A-Za-z0-9_.-]+", "_", name).strip("._")
    if not name:
        die(f"dataset_name_template 对 {mode}/{framework}/{arm} 生成空名")
    return name


def _discover_cached(path: Path | None = None,
                     allow_empty: bool = False) -> tuple[list[dict], list[dict]]:
    plan_path = (Path(path) if path else DEFAULT_PLAN)
    key = _plan_key(plan_path)
    if key in _DISCOVERY_CACHE:
        arms, incomplete = _DISCOVERY_CACHE[key]
        if not arms and not allow_empty:
            detail = "; ".join(
                f"{x['mode']}/{x['framework']}/{x['arm']} 缺 {','.join(x['missing'])}"
                for x in incomplete[:5]) or "未发现任何三级目录"
            die(f"未发现可运行的 stage5 arm：{detail}")
        return [dict(x) for x in arms], [dict(x) for x in incomplete]

    raw = raw_plan(plan_path)
    disc = raw["discovery"]
    missing_disc = [k for k in REQUIRED_DISCOVERY_KEYS if k not in disc]
    if missing_disc:
        die(f"{plan_path} discovery 缺少字段：{missing_disc}")

    stage5 = _resolve(CD3_ROOT, disc["stage5_root"])
    reports_root = stage5 / disc.get("reports_root", "reports")
    inputs_root = stage5 / disc.get("inputs_root", "inputs")
    wide_name = disc.get("wide_csv", "per_design_wide.csv")
    cluster_name = disc.get("cluster_tsv", "foldseek_clusters_tm50.tsv")
    manifest_name = disc.get("farm_manifest", "_manifest.tsv")

    if not reports_root.is_dir():
        die(f"stage5 reports 根不存在：{reports_root}")
    if not inputs_root.is_dir():
        die(f"stage5 inputs 根不存在：{inputs_root}")

    candidates: set[tuple[str, str, str]] = set()
    for pattern in (
        f"*/*/*/{wide_name}",
        f"*/*/*/{cluster_name}",
    ):
        for found in reports_root.glob(pattern):
            rel = found.relative_to(reports_root)
            if len(rel.parts) == 4:
                candidates.add((rel.parts[0], rel.parts[1], rel.parts[2]))
    for found in inputs_root.glob(f"*/*/*/{manifest_name}"):
        rel = found.relative_to(inputs_root)
        if len(rel.parts) == 4:
            candidates.add((rel.parts[0], rel.parts[1], rel.parts[2]))

    arms: list[dict] = []
    incomplete: list[dict] = []
    seen_names: dict[str, str] = {}
    for mode, framework, arm in sorted(candidates):
        rep_dir = reports_root / mode / framework / arm
        inp_dir = inputs_root / mode / framework / arm
        wide = rep_dir / wide_name
        cluster = rep_dir / cluster_name
        manifest = inp_dir / manifest_name
        missing: list[str] = []
        if not wide.is_file():
            missing.append(f"reports/{mode}/{framework}/{arm}/{wide_name}")
        if not manifest.is_file():
            missing.append(f"inputs/{mode}/{framework}/{arm}/{manifest_name}")
        if missing:
            incomplete.append({
                "mode": mode, "framework": framework, "arm": arm,
                "missing": missing,
            })
            continue
        warnings: list[str] = []
        if not cluster.is_file():
            warnings.append(f"缺 cluster_tsv：{cluster}（prefer 规则不可用，将降级为全部 require 通过者）")
            cluster = None
        dataset = _format_dataset_name(raw, mode, framework, arm)
        if dataset in seen_names:
            die(f"dataset_name 冲突：{dataset}（{seen_names[dataset]} 与 {mode}/{framework}/{arm}）")
        seen_names[dataset] = f"{mode}/{framework}/{arm}"
        arms.append({
            "mode": mode,
            "framework": framework,
            "arm": arm,
            "arm_key": f"{mode}/{framework}/{arm}",
            "dataset_name": dataset,
            "stage5_root": stage5,
            "reports_root": reports_root,
            "inputs_root": inputs_root,
            "wide_csv": wide,
            "cluster_tsv": cluster,
            "farm_manifest": manifest,
            "warnings": warnings,
        })

    _DISCOVERY_CACHE[key] = (arms, incomplete)
    if not arms and not allow_empty:
        detail = "; ".join(f"{x['mode']}/{x['framework']}/{x['arm']} 缺 {x['missing']}"
                           for x in incomplete[:5]) or "未发现任何三级目录"
        die(f"未发现可运行的 stage5 arm（{reports_root}）：{detail}")
    return [dict(x) for x in arms], [dict(x) for x in incomplete]


def list_arms_full(path: Path | str | None = None, allow_empty: bool = False) -> list[dict]:
    arms, _ = _discover_cached(Path(path) if path else None, allow_empty=allow_empty)
    return arms


def list_arms(path: Path | str | None = None, allow_empty: bool = False) -> list[tuple[str, str, str]]:
    return [(a["mode"], a["framework"], a["arm"])
            for a in list_arms_full(path, allow_empty=allow_empty)]


def list_incomplete(path: Path | str | None = None, allow_empty: bool = True) -> list[dict]:
    _, incomplete = _discover_cached(Path(path) if path else None, allow_empty=True)
    return incomplete


def _arm_overrides(raw: dict, mode: str, framework: str, arm: str) -> dict:
    overrides = raw.get("overrides") or {}
    key = f"{mode}/{framework}/{arm}"
    merged: dict = {}
    for pattern, payload in overrides.items():
        if str(pattern).startswith("_") or not isinstance(payload, dict):
            continue
        if pattern == key or fnmatch.fnmatch(key, str(pattern)):
            merged = _deep_merge(merged, payload)
    return merged


def _active_plan(raw: dict, entry: dict, plan_path: Path | None = None) -> dict:
    mode, framework, arm = entry["mode"], entry["framework"], entry["arm"]
    active = {k: v for k, v in raw.items() if k != "overrides"}
    active.update({
        "mode": mode,
        "group": mode,
        "framework": framework,
        "arm": arm,
        "arm_key": entry["arm_key"],
        "dataset_name": entry["dataset_name"],
        "inputs": {
            "stage5_root": str(entry["stage5_root"]),
            "cluster_tsv": str(entry["cluster_tsv"]) if entry.get("cluster_tsv") else "",
            "wide_csv": str(entry["wide_csv"]),
            "farm_manifest": str(entry["farm_manifest"]),
        },
        "discovery_warnings": list(entry.get("warnings") or []),
        "overrides_applied": _arm_overrides(raw, mode, framework, arm),
        "_plan_path": str((plan_path or DEFAULT_PLAN).resolve()),
    })
    active = _deep_merge(active, active["overrides_applied"])
    return active


def _select_entries(path: Path | str | None = None, mode: str | None = None,
                    framework: str | None = None, arm: str | None = None) -> list[dict]:
    arms, incomplete = _discover_cached(Path(path) if path else None)

    def wanted(value: str | None, actual: str) -> bool:
        return value in (None, "", "all") or str(value) == actual

    selected = [a for a in arms
                if wanted(mode, a["mode"])
                and wanted(framework, a["framework"])
                and wanted(arm, a["arm"])]
    if not selected:
        avail = ", ".join(a["arm_key"] for a in arms)
        inc = "; ".join(f"{x['mode']}/{x['framework']}/{x['arm']}" for x in incomplete[:5])
        die(f"没有匹配的 arm（mode={mode or 'all'} framework={framework or 'all'} "
            f"arm={arm or 'all'}）；可用：{avail}"
            + (f"；不完整：{inc}" if inc else ""))
    return selected


def load_plan(path: Path | str | None = None, mode: str | None = None,
              framework: str | None = None, arm: str | None = None) -> dict:
    """返回单个活动 arm 的 plan（把 mode/framework/arm 与 inputs 提升到顶层）。"""
    raw = raw_plan(path)
    selected = _select_entries(path, mode, framework, arm)
    selected = _apply_parent_filter(selected, raw, path)
    if len(selected) > 1:
        keys = ", ".join(x["arm_key"] for x in selected)
        die(f"匹配到多个 arm（{keys}）；请用 --mode/--framework/--arm 精确指定")
    return _active_plan(raw, selected[0], Path(path) if path else None)


def iter_selected(path: Path | str | None = None, mode: str | None = None,
                  framework: str | None = None,
                  arm: str | None = None) -> list[dict]:
    """按发现顺序返回全部匹配 arm 的活动 plan（用于批量遍历）。"""
    raw = raw_plan(path)
    entries = _select_entries(path, mode, framework, arm)
    entries = _apply_parent_filter(entries, raw, path)
    return [_active_plan(raw, entry, Path(path) if path else None)
            for entry in entries]


# --------------------------------------------------------------------------- #
# 路径
# --------------------------------------------------------------------------- #
def _resolve(base: Path, value: str | Path) -> Path:
    p = Path(value)
    return p if p.is_absolute() else (base / p)


def input_path(plan: dict, key: str) -> Path | None:
    inputs = plan.get("inputs") or {}
    if key not in inputs:
        die(f"plan.inputs 缺少 {key}")
    value = str(inputs[key] or "").strip()
    if not value:
        return None
    return _resolve(CD3_ROOT, value)


def paths(plan: dict, scope: str = "prod") -> dict[str, Path]:
    """scope=prod 指向交付目录；scope=smoke 指向同构冒烟子树。"""
    if scope not in ("prod", "smoke"):
        die(f"scope 只能是 prod|smoke，收到 {scope!r}")
    p = plan.get("paths") or {}
    group = str(plan.get("group") or plan.get("mode") or "")
    framework = str(plan.get("framework") or "")
    arm = str(plan.get("arm") or "")
    if not group or not framework:
        die("活动 plan 缺少 group/framework，无法派生目录")
    parts = [group, framework] + ([arm] if arm else [])
    arm_root = REFINE_ROOT.joinpath(*parts)
    base = arm_root if scope == "prod" else arm_root / p.get("smoke_root", "smoke")
    dataset = plan["dataset_name"]
    eval_out = base / p.get("eval_output", "eval_output")
    return {
        "REFINE_ROOT": REFINE_ROOT,
        "CD3_ROOT": CD3_ROOT,
        "SCOPE": scope,
        "PLAN": Path(plan.get("_plan_path") or plan_path_of()),
        "ARM_ROOT": arm_root,
        "MODE": group,
        "FRAMEWORK": framework,
        "ARM": arm,
        "DATASET": dataset,
        "REFINE_INPUTS": base / p.get("refine_inputs", "refine_inputs"),
        "REFINE_OUT": base / p.get("refine_output", "refine_output"),
        "EVAL_FARM": base / p.get("eval_inputs", "eval_inputs") / dataset,
        "OUT": eval_out,
        "METRICS": eval_out / "evaluation_metrics",
        "SAMPLES": eval_out / "evaluation_samples",
        "REPORT": base / p.get("reports", "reports"),
        "LOG_ROOT": base / p.get("log_root", "_logs"),
        "SMOKE_ROOT": arm_root / p.get("smoke_root", "smoke"),
        "PARENTS_TSV": arm_root / "parents.tsv",
        "PARENTS_QC": arm_root / "parents_qc.json",
        "TOP_REPORTS": REFINE_ROOT / "reports",
    }


def resolve_ckpt_bundle(plan: dict) -> Path:
    """生成侧模型 bundle：优先 CD3_HF_CKPT_PATH，其次 ${RFD4_PROJECT_ROOT}/checkpoint。"""
    gen = plan.get("generate") or {}
    env_name = str(gen.get("ckpt_bundle_env") or "CD3_HF_CKPT_PATH")
    override = os.environ.get(env_name, "").strip()
    if override:
        return Path(override)
    value = str(gen.get("ckpt_bundle") or "checkpoint").strip()
    p = Path(value)
    if p.is_absolute():
        return p
    root = (os.environ.get("RFD4_PROJECT_ROOT", "").strip()
            or str(gen.get("project_root_default") or "/data1/lxg/RFD4-Proteina"))
    return Path(root) / p


def relative(path: Path | str) -> str:
    """返回相对 6_refine_eval_p6000 的路径，供报告文字引用。"""
    p = Path(path)
    try:
        return str(p.resolve().relative_to(REFINE_ROOT))
    except ValueError:
        return str(p)


# --------------------------------------------------------------------------- #
# 任务清单
# --------------------------------------------------------------------------- #
def fractions(plan: dict) -> list[dict]:
    fracs = plan["sweep"]["fractions"]
    if not fracs:
        die("plan.sweep.fractions 为空")
    tags = [f["tag"] for f in fracs]
    if len(set(tags)) != len(tags):
        die(f"fractions 的 tag 重复：{tags}")
    return fracs


def seed_for(plan: dict, parent_rank: int, frac_index: int) -> int:
    """seed = seed_base + 10*parent_rank + frac_index（plan.sweep.seed_rule）。"""
    return int(plan["sweep"]["seed_base"]) + 10 * int(parent_rank) + int(frac_index)


def refine_input_name(design_id: str, ftag: str) -> str:
    return f"{design_id}__{ftag}.cif"


def refine_input_path(pp: dict, design_id: str, ftag: str) -> Path:
    return pp["REFINE_INPUTS"] / ftag / refine_input_name(design_id, ftag)


def task_out_dir(pp: dict, design_id: str, ftag: str) -> Path:
    return pp["REFINE_OUT"] / design_id / ftag


def child_example_id(design_id: str, ftag: str, replicate: int) -> str:
    return f"{design_id}__{ftag}_rep{int(replicate)}"


def parse_child_example_id(name: str) -> dict | None:
    m = CHILD_EID_RE.match(name)
    if not m:
        return None
    return {"design_id": m.group("design_id"), "ftag": m.group("ftag"),
            "replicate": int(m.group("k"))}


def build_tasks(plan: dict, parent_rows: list[dict], scope: str = "prod") -> list[dict]:
    """笛卡尔积：父本 × 档位。父本 rank 从 1 起（与 parent_id p%03d 一致）。"""
    pp = paths(plan, scope)
    tasks: list[dict] = []
    for row in parent_rows:
        rank = int(row["rank"])
        for idx, frac in enumerate(fractions(plan)):
            design_id = row["design_id"]
            ftag = frac["tag"]
            out_dir = task_out_dir(pp, design_id, ftag)
            tasks.append({
                "parent_rank": rank,
                "parent_id": row["parent_id"],
                "design_id": design_id,
                "ftag": ftag,
                "fraction": float(frac["value"]),
                "frac_index": idx,
                "seed": seed_for(plan, rank, idx),
                "input_cif": str(refine_input_path(pp, design_id, ftag)),
                "out_dir": str(out_dir),
                "replicates": int(plan["sweep"]["replicates"]),
                "batch_size": int(plan["sweep"]["batch_size"]),
            })
    return tasks


def smoke_parent_row(plan: dict) -> dict:
    pp = paths(plan, "prod")
    parents = read_tsv(pp["PARENTS_TSV"], delimiter="\t")
    tokens = parent_filter_tokens()
    pool = match_parent_rows(parents, tokens) if tokens else parents
    if tokens and not pool:
        die(f"{plan['arm_key']}: --parents 未匹配任何父本；可用：{_parent_choices(parents)}")
    smoke = plan["smoke"]
    target_id = str(smoke.get("parent_design_id") or "").strip()
    if target_id:
        row = next((r for r in pool if r["design_id"] == target_id), None)
        if row is None:
            hint = "（不在本次 --parents 选中的父本中）" if tokens else ""
            die(f"smoke.parent_design_id={target_id} 不在 {pp['PARENTS_TSV']}{hint}")
        return row
    if tokens:
        # 有 --parents 过滤时，对所选父本中 rank 最小者做冒烟（默认即原来 rank=1）。
        return sorted(pool, key=lambda r: int(r["rank"]))[0]
    rank = smoke.get("parent_rank")
    if rank is None:
        die("smoke 需要 parent_design_id 或 parent_rank")
    row = next((r for r in parents if int(r["rank"]) == int(rank)), None)
    if row is None:
        die(f"smoke.parent_rank={rank} 不在 {pp['PARENTS_TSV']}")
    return row


def tasks_for_scope(plan: dict, scope: str) -> list[dict]:
    """(父本 × 档位) 任务清单；smoke 只返回 plan.smoke 指定的那一个。"""
    if scope == "prod":
        return build_tasks(plan, active_parent_rows(plan, "prod"), "prod")
    smoke = plan["smoke"]
    row = smoke_parent_row(plan)
    tasks = [t for t in build_tasks(plan, [row], "smoke") if t["ftag"] == smoke["ftag"]]
    if not tasks:
        die(f"smoke.ftag={smoke['ftag']} 不在 plan.sweep.fractions")
    task = tasks[0]
    task["replicates"] = int(smoke["replicates"])
    task["batch_size"] = int(smoke["batch_size"])
    return [task]


# --------------------------------------------------------------------------- #
# 父本选择（与 select_parents.py 共用）
# --------------------------------------------------------------------------- #
def selection_spec(plan: dict) -> dict:
    sel = plan.get("parent_selection") or {}
    require = sel.get("require") or []
    if not require:
        die("parent_selection.require 为空：硬条件不能缺省")
    for rule in list(require) + list(sel.get("prefer") or []):
        if not rule.get("column"):
            die(f"parent_selection 规则缺少 column：{rule!r}")
        if rule.get("op") not in ("eq", "ge", "le", "gt", "lt"):
            die(f"parent_selection 规则 op 非法（{rule.get('op')!r}）：{rule!r}")
        try:
            float(rule["value"])
        except (KeyError, TypeError, ValueError):
            die(f"parent_selection 规则 value 非数值：{rule!r}")
    on_empty = sel.get("on_empty", "error")
    if on_empty not in ("error", "warn"):
        die(f"parent_selection.on_empty 只能是 error|warn，收到 {on_empty!r}")
    k = int(sel.get("k", 0) or 0)
    k_mode = str(sel.get("k_mode", "exact"))
    if k_mode not in ("exact", "up_to", "all_up_to", "all"):
        die(f"parent_selection.k_mode 只能是 exact|up_to|all，收到 {k_mode!r}")
    if k_mode in ("exact", "up_to", "all_up_to") and k <= 0:
        die(f"parent_selection.k={k} 必须 > 0（k_mode={k_mode}）")
    min_k = int(sel.get("min_k", k if k_mode == "exact" else 1))
    if min_k <= 0:
        die(f"parent_selection.min_k={min_k} 必须 > 0")
    return {
        "require": require,
        "prefer": sel.get("prefer") or [],
        "fallback": sel.get("fallback", "all_passers"),
        "fallback_reason": sel.get("fallback_reason", "prefer_intersection_empty"),
        "k": k,
        "k_mode": k_mode,
        "min_k": min_k,
        "order": _order_key(sel.get("order") or []),
        "order_specs": sel.get("order") or [],
        "on_empty": on_empty,
        "parent_id_pattern": sel.get("parent_id_pattern", "p%03d"),
    }


def _passes(row: dict, rules: list[dict]) -> bool:
    for rule in rules:
        want = float(rule["value"])
        got = as_float(row.get(rule["column"]))
        if rule["op"] == "eq" and got != want:
            return False
        if rule["op"] == "ge" and not got >= want:
            return False
        if rule["op"] == "le" and not got <= want:
            return False
        if rule["op"] == "gt" and not got > want:
            return False
        if rule["op"] == "lt" and not got < want:
            return False
    return True


def _order_key(order_specs: list[str]) -> list[tuple[str, bool]]:
    """'col asc' → (col, reverse=False)；'col desc' → (col, reverse=True)。"""
    parsed: list[tuple[str, bool]] = []
    for spec in order_specs:
        parts = str(spec).rsplit(" ", 1)
        if len(parts) != 2 or parts[1] not in ("asc", "desc"):
            die(f"parent_selection.order 项格式应为 '<column> asc|desc'：{spec!r}")
        parsed.append((parts[0], parts[1] == "desc"))
    return parsed


def _sort_rows(rows: list[dict], order: list[tuple[str, bool]]) -> list[dict]:
    ordered = sorted(rows, key=lambda r: r["design_id"])
    for column, reverse in reversed(order):
        ordered.sort(key=lambda r: as_float(r.get(column)), reverse=reverse)
    return ordered


def select_candidates(plan: dict, wide_rows: list[dict],
                      cluster_by_design: dict[str, dict]) -> dict:
    """按 plan 规则计算候选与最终父本；不写文件、不校验 CIF。"""
    spec = selection_spec(plan)
    require = spec["require"]
    prefer = spec["prefer"]
    required_passers = [r for r in wide_rows if _passes(r, require)]
    preferred_passers = [
        r for r in required_passers
        if all(as_bool01(cluster_by_design.get(r["design_id"], {}).get(rule["column"]))
               == int(float(rule["value"])) for rule in prefer)
    ]
    if preferred_passers:
        tier = "preferred"
        candidates = preferred_passers
        fallback_reason = ""
    else:
        tier = f"fallback_{spec['fallback']}"
        candidates = required_passers
        fallback_reason = spec["fallback_reason"]

    ordered = _sort_rows(candidates, spec["order"])
    k = spec["k"]
    if spec["k_mode"] == "exact":
        chosen = ordered[:k]
    elif spec["k_mode"] in ("up_to", "all_up_to"):
        chosen = ordered[:k] if k > 0 else ordered
    else:  # all
        chosen = ordered
    dropped = ordered[len(chosen):]
    return {
        "spec": spec,
        "required_passers": required_passers,
        "preferred_passers": preferred_passers,
        "candidates": candidates,
        "ordered": ordered,
        "chosen": chosen,
        "dropped": dropped,
        "tier": tier,
        "fallback_reason": fallback_reason,
    }


# --------------------------------------------------------------------------- #
# 运行期父本过滤（--parents / CD3_REFINE_PARENTS）
# --------------------------------------------------------------------------- #
def normalize_parent_tokens(raw) -> list[str]:
    """把终端/环境变量里的父本标识规范化为去重列表；``all``/``*`` 表示不过滤。"""
    if raw is None:
        items: list[str] = []
    elif isinstance(raw, str):
        items = re.split(r"[,\s]+", raw.strip())
    else:
        items = []
        for value in raw:
            items.extend(re.split(r"[,\s]+", str(value).strip()))
    tokens = [t for t in (x.strip() for x in items) if t]
    if any(t.lower() in ("all", "*") for t in tokens):
        if len(tokens) > 1:
            die("--parents all 不能与具体父本标识混用")
        return []
    return list(dict.fromkeys(tokens))


def parent_filter_tokens() -> list[str]:
    """当前运行生效的父本过滤标识；空列表表示不过滤（全量父本池）。"""
    return normalize_parent_tokens(os.environ.get(PARENT_FILTER_ENV, ""))


def parent_filter_active() -> bool:
    return bool(parent_filter_tokens())


def _parent_row_keys(row: dict) -> set[str]:
    keys: set[str] = set()
    for col in ("parent_id", "design_id", "global_rep", "stage5_example_id"):
        value = str(row.get(col, "")).strip()
        if not value:
            continue
        keys.add(value.lower())
        if col == "global_rep":
            try:
                keys.add(str(int(float(value))).lower())
            except ValueError:
                pass
    return keys


def _match_parent_row(row: dict, tokens: list[str]) -> bool:
    keys = _parent_row_keys(row)
    rank = str(row.get("rank", "")).strip()
    for token in tokens:
        low = token.strip().lower()
        if low in keys:
            return True
        for prefix in ("rank:", "rank="):
            if low.startswith(prefix):
                want = low[len(prefix):].strip()
                if want.isdigit() and rank:
                    try:
                        if int(rank) == int(want):
                            return True
                    except ValueError:
                        pass
    return False


def match_parent_rows(rows: list[dict], tokens: list[str]) -> list[dict]:
    """按 parent_id / design_id / global_rep / stage5_example_id / rank:N 匹配父本。"""
    if not tokens:
        return list(rows)
    return [row for row in rows if _match_parent_row(row, tokens)]


def _parent_choices(rows: list[dict], limit: int = 40) -> str:
    choices = [
        f"{r.get('parent_id', '?')}={r.get('design_id', '?')}"
        for r in rows
    ]
    if len(choices) > limit:
        choices = choices[:limit] + [f"…(+{len(choices) - limit})"]
    return ", ".join(choices) if choices else "(无)"


def _parent_rows_from_chosen(chosen: list[dict], pattern: str) -> list[dict]:
    rows: list[dict] = []
    for idx, wide in enumerate(chosen, start=1):
        rep = int(as_float(wide["global_rep"]))
        rows.append({
            "rank": str(idx),
            "parent_id": pattern % rep,
            "design_id": wide["design_id"],
            "global_rep": str(rep),
            "stage5_example_id": "",
        })
    return rows


def _estimated_parent_rows(plan: dict) -> list[dict]:
    """parents.tsv 尚未生成时，按宽表/规则估算可用于匹配的父本标识。"""
    wide_p = input_path(plan, "wide_csv")
    if wide_p is None or not wide_p.is_file():
        return []
    cluster_p = input_path(plan, "cluster_tsv")
    cluster_rows = read_tsv(cluster_p) if (cluster_p and cluster_p.is_file()) else []
    cluster_by_design = {r["design_id"]: r for r in cluster_rows}
    res = select_candidates(plan, read_tsv(wide_p), cluster_by_design)
    return _parent_rows_from_chosen(res["chosen"], res["spec"]["parent_id_pattern"])


def _parent_rows_for_entry(entry: dict, raw: dict,
                           plan_path: Path | str | None = None) -> tuple[list[dict], str]:
    tsv = REFINE_ROOT / entry["mode"] / entry["framework"] / entry["arm"] / "parents.tsv"
    if tsv.is_file():
        return read_tsv(tsv, delimiter="\t"), relative(tsv)
    plan = _active_plan(raw, entry, Path(plan_path) if plan_path else None)
    return _estimated_parent_rows(plan), "estimated_from_wide_csv"


def _parent_matches(entries: list[dict], raw: dict,
                    plan_path: Path | str | None = None) -> dict[str, dict] | None:
    """返回 ``{arm_key: {entry, rows, source}}``；无过滤时返回 None。"""
    tokens = parent_filter_tokens()
    if not tokens:
        return None
    details: dict[str, dict] = {}
    available: list[tuple[str, dict]] = []
    for entry in entries:
        rows, source = _parent_rows_for_entry(entry, raw, plan_path)
        for row in rows:
            available.append((entry["arm_key"], row))
        chosen = match_parent_rows(rows, tokens)
        if chosen:
            details[entry["arm_key"]] = {
                "entry": entry, "rows": chosen, "source": source,
            }
    unmatched = [tok for tok in tokens
                 if not any(_match_parent_row(row, [tok]) for _, row in available)]
    if unmatched:
        die("--parents 未匹配到父本：" + ", ".join(unmatched)
            + f"；当前范围内可用父本：{_parent_choices([row for _, row in available])}")
    if not details:
        die("--parents 未选中任何父本（检查 arm 过滤与父本标识）")
    return details


def _apply_parent_filter(entries: list[dict], raw: dict,
                         plan_path: Path | str | None = None) -> list[dict]:
    details = _parent_matches(entries, raw, plan_path)
    if details is None:
        return entries
    return [entry for entry in entries if entry["arm_key"] in details]


def active_parent_rows(plan: dict, scope: str = "prod") -> list[dict]:
    """本次运行实际要处理的父本行（全量父本池按 --parents 过滤）。"""
    pp = paths(plan, scope)
    rows = read_tsv(pp["PARENTS_TSV"], delimiter="\t")
    validate_parent_count(len(rows), plan, str(pp["PARENTS_TSV"]))
    tokens = parent_filter_tokens()
    if not tokens:
        return rows
    chosen = match_parent_rows(rows, tokens)
    if not chosen:
        die(f"{plan['arm_key']}: --parents 未匹配任何父本；可用：{_parent_choices(rows)}")
    return chosen


def summary_parent_rows(plan: dict, summary: dict, scope: str = "prod") -> list[dict]:
    """按 compare_summary 记录的父本集还原父本行，并与当前运行过滤核对。

    这样 ``report`` / ``overall`` 反映的是 compare 实际跑过的父本集；若当前又传了
    不一致的 ``--parents``，直接报错而不是把子集结果标成全量。
    """
    pp = paths(plan, scope)
    pool = read_tsv(pp["PARENTS_TSV"], delimiter="\t")
    current = parent_filter_tokens()
    current_rows = match_parent_rows(pool, current) if current else []
    current_ids = {str(r.get("parent_id", "")) for r in current_rows}
    recorded = summary.get("parent_filter") if isinstance(summary, dict) else None
    if isinstance(recorded, dict):
        recorded_tokens = normalize_parent_tokens(recorded.get("tokens") or [])
        ids = recorded.get("parent_ids")
        if ids is not None:
            wanted = {str(x) for x in ids}
            if current and current_ids != wanted:
                die(f"{plan['arm_key']}: compare_summary 记录的父本集 {sorted(wanted)} 与当前 "
                    f"--parents 选中的父本集 {sorted(current_ids)} 不一致；"
                    "请用相同 --parents 重跑 compare/report，或不带 --parents 运行")
            selected = [r for r in pool if str(r.get("parent_id", "")) in wanted]
            missing = sorted(wanted - {str(r.get("parent_id", "")) for r in selected})
            if missing:
                die(f"{plan['arm_key']}: compare_summary 的 parent_ids 不在 parents.tsv：{missing}")
        elif recorded_tokens:
            if current and set(current) != set(recorded_tokens):
                die(f"{plan['arm_key']}: compare_summary 记录的父本过滤 "
                    f"{recorded_tokens or '(全量)'} 与当前 --parents {current} 不一致；"
                    "请用相同 --parents 重跑 compare/report，或不带 --parents 运行")
            selected = match_parent_rows(pool, recorded_tokens)
            if not selected:
                die(f"{plan['arm_key']}: compare_summary 记录的父本过滤未匹配任何父本；"
                    f"可用：{_parent_choices(pool)}")
        else:
            if current:
                die(f"{plan['arm_key']}: compare_summary 是全量父本结果，但当前传了 "
                    f"--parents {current}；请用相同过滤重跑 compare，或不带 --parents 运行")
            selected = pool
    elif current:
        selected = match_parent_rows(pool, current)
        if not selected:
            die(f"{plan['arm_key']}: --parents 未匹配任何父本；可用：{_parent_choices(pool)}")
    else:
        selected = pool
    expected_n = summary.get("n_parents")
    if expected_n is not None and len(selected) != int(expected_n):
        die(f"{plan['arm_key']}: compare_summary.n_parents={expected_n}，但按父本过滤还原出 "
            f"{len(selected)} 个父本；请用与 compare 相同的 --parents 重跑 report，"
            "或先重跑 compare")
    return selected


def validate_parent_count(n: int, plan: dict, context: str = "") -> None:
    spec = selection_spec(plan)
    where = f"（{context}）" if context else ""
    if spec["k_mode"] == "exact":
        if n != spec["k"]:
            die(f"父本数 {n} != k={spec['k']}{where}")
        return
    if spec["k_mode"] in ("up_to", "all_up_to") and n > spec["k"]:
        die(f"父本数 {n} > k={spec['k']}{where}")
    if n < spec["min_k"]:
        die(f"父本数 {n} < min_k={spec['min_k']}{where}")


def expected_parent_count(plan: dict) -> int:
    """当前 arm 的父本数：优先 parents.tsv；否则按 stage5 宽表重算。"""
    pp = paths(plan, "prod")
    parents_tsv = pp["PARENTS_TSV"]
    if parents_tsv.is_file():
        return len(active_parent_rows(plan, "prod"))
    wide_p = input_path(plan, "wide_csv")
    if wide_p is None or not wide_p.is_file():
        die(f"缺少宽表：{wide_p}（无法估算父本数）")
    cluster_p = input_path(plan, "cluster_tsv")
    cluster_rows = read_tsv(cluster_p) if (cluster_p and cluster_p.is_file()) else []
    cluster_by_design = {r["design_id"]: r for r in cluster_rows}
    res = select_candidates(plan, read_tsv(wide_p), cluster_by_design)
    if not res["required_passers"] and selection_spec(plan)["on_empty"] == "error":
        die(f"{plan['mode']}/{plan['framework']}/{plan['arm']}: require 通过者为 0")
    validate_parent_count(len(res["chosen"]), plan, "按宽表估算")
    tokens = parent_filter_tokens()
    if not tokens:
        return len(res["chosen"])
    rows = _parent_rows_from_chosen(res["chosen"], res["spec"]["parent_id_pattern"])
    chosen = match_parent_rows(rows, tokens)
    if not chosen:
        die(f"{plan['arm_key']}: --parents 未匹配任何父本；可用：{_parent_choices(rows)}")
    return len(chosen)


def expected_children(plan: dict, scope: str = "prod") -> int:
    if scope == "smoke":
        return int(plan["smoke"]["replicates"])
    return expected_parent_count(plan) * len(fractions(plan)) * int(plan["sweep"]["replicates"])


def expected_replicates(plan: dict) -> int:
    return int(plan["sweep"]["replicates"])


# --------------------------------------------------------------------------- #
# IO helpers
# --------------------------------------------------------------------------- #
def read_tsv(path: Path | str, delimiter: str | None = None) -> list[dict[str, str]]:
    """读 TSV/CSV，跳过以 ``#`` 起始的注释行（阶段5 聚类 TSV 首行即注释）。

    ``delimiter`` 缺省时按表头自动识别（含制表符则为 TSV，否则 CSV）。
    """
    p = Path(path)
    if not p.is_file():
        die(f"缺少表格：{p}")
    text = p.read_text(encoding="utf-8")
    lines = [ln for ln in text.splitlines() if ln.strip() and not ln.lstrip().startswith("#")]
    if not lines:
        die(f"{p} 去掉注释后为空")
    if delimiter is None:
        delimiter = "\t" if "\t" in lines[0] else ","
    reader = csv.DictReader(io.StringIO("\n".join(lines) + "\n"), delimiter=delimiter)
    if not reader.fieldnames:
        die(f"{p} 无表头")
    return [dict(row) for row in reader]


def write_tsv(path: Path | str, rows: list[dict], columns: list[str]) -> None:
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    with p.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=columns, delimiter="\t",
                                extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({c: row.get(c, "") for c in columns})


def write_csv(path: Path | str, rows: list[dict], columns: list[str]) -> None:
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    with p.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=columns, extrasaction="ignore",
                                lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({c: row.get(c, "") for c in columns})


def read_csv(path: Path | str) -> list[dict[str, str]]:
    p = Path(path)
    if not p.is_file():
        die(f"缺少 CSV：{p}")
    with p.open(newline="", encoding="utf-8") as fh:
        return [dict(row) for row in csv.DictReader(fh)]


def write_json(path: Path | str, payload: dict) -> None:
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def read_json(path: Path | str) -> dict:
    p = Path(path)
    if not p.is_file():
        die(f"缺少 JSON：{p}")
    return json.loads(p.read_text(encoding="utf-8"))


def sha256_of(path: Path | str) -> str:
    h = hashlib.sha256()
    with Path(path).open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def as_bool01(value) -> int:
    """把 1/1.0/true/yes/pass 归一为 1，其余（含空/NaN）为 0。"""
    if value is None:
        return 0
    if isinstance(value, bool):
        return int(value)
    text = str(value).strip().lower()
    return 1 if text in ("1", "1.0", "true", "yes", "y", "pass", "passed") else 0


def as_float(value, default: float = float("nan")) -> float:
    try:
        text = str(value).strip()
        if text == "" or text.lower() in ("nan", "none", "null", "na"):
            return default
        return float(text)
    except (TypeError, ValueError):
        return default


# --------------------------------------------------------------------------- #
# check
# --------------------------------------------------------------------------- #
def check(plan: dict) -> list[str]:
    notes: list[str] = []

    # 1) 输入文件与元数据一致性
    wide_p = input_path(plan, "wide_csv")
    manifest_p = input_path(plan, "farm_manifest")
    cluster_p = input_path(plan, "cluster_tsv")
    if wide_p is None or not wide_p.is_file():
        die(f"plan.inputs.wide_csv 不存在：{wide_p}")
    if manifest_p is None or not manifest_p.is_file():
        die(f"plan.inputs.farm_manifest 不存在：{manifest_p}")
    if cluster_p is not None and cluster_p.is_file():
        notes.append(f"inputs.cluster_tsv 文件存在 {cluster_p}")
    else:
        notes.append("inputs.cluster_tsv 缺失：prefer 规则不可用，将降级为全部 require 通过者")
        cluster_p = None
    notes.append(f"inputs.wide_csv OK {wide_p}")
    notes.append(f"inputs.farm_manifest OK {manifest_p}")

    wide_rows = read_tsv(wide_p)
    manifest_rows = read_tsv(manifest_p, delimiter="\t")
    cluster_rows = read_tsv(cluster_p) if cluster_p else []
    if cluster_p and not cluster_rows:
        notes.append("WARN inputs.cluster_tsv 为空（仅表头）：prefer 规则不可用，将降级为全部 require 通过者")
    if not wide_rows:
        die("per_design_wide.csv 为空")
    if not manifest_rows:
        die("_manifest.tsv 为空")
    missing_cols = [c for c in WIDE_REQUIRED_COLUMNS if c not in wide_rows[0]]
    if missing_cols:
        die(f"per_design_wide.csv 缺少列：{missing_cols}")
    missing_m = [c for c in MANIFEST_REQUIRED_COLUMNS if c not in manifest_rows[0]]
    if missing_m:
        die(f"_manifest.tsv 缺少列：{missing_m}")
    if cluster_rows:
        missing_c = [c for c in CLUSTER_REQUIRED_COLUMNS if c not in cluster_rows[0]]
        if missing_c:
            die(f"foldseek_clusters_tm50.tsv 缺少列：{missing_c}")

    if len(wide_rows) != len(manifest_rows):
        die(f"宽表行数 {len(wide_rows)} != manifest 行数 {len(manifest_rows)}")
    if cluster_rows and len(cluster_rows) != len(wide_rows):
        die(f"cluster 行数 {len(cluster_rows)} != 宽表行数 {len(wide_rows)}")
    notes.append(f"rows: wide={len(wide_rows)} manifest={len(manifest_rows)} "
                 f"cluster={len(cluster_rows)}")

    for col, want in (("mode", plan.get("mode")), ("framework", plan.get("framework")),
                      ("arm", plan.get("arm"))):
        if col in wide_rows[0]:
            bad = sorted({str(r.get(col, "")) for r in wide_rows if str(r.get(col, "")) != str(want)})
            if bad:
                die(f"宽表 {col} 与当前 arm 不一致：期望 {want}，实际出现 {bad[:5]}")
    for col, want in (("mode", plan.get("mode")), ("framework", plan.get("framework")),
                      ("arm", plan.get("arm"))):
        if col in manifest_rows[0]:
            bad = sorted({str(r.get(col, "")) for r in manifest_rows if str(r.get(col, "")) != str(want)})
            if bad:
                die(f"manifest {col} 与当前 arm 不一致：期望 {want}，实际出现 {bad[:5]}")

    missing_cif = [r.get("cif_path", "") for r in manifest_rows
                   if not Path(str(r.get("cif_path", ""))).is_file()]
    if missing_cif:
        die(f"manifest 中 {len(missing_cif)} 个 cif_path 不存在，例如 {missing_cif[:3]}")
    notes.append("manifest cif_path 全部存在")

    # 2) 父本筛选
    cluster_by_design = {r["design_id"]: r for r in cluster_rows}
    wide_cols = set(wide_rows[0])
    cluster_cols = set(cluster_rows[0]) if cluster_rows else set()
    res = select_candidates(plan, wide_rows, cluster_by_design)
    spec = res["spec"]
    for rule in spec["require"]:
        if rule["column"] not in wide_cols:
            die(f"parent_selection.require 的列 {rule['column']} 不在 wide_csv 中")
    for rule in spec["prefer"]:
        if cluster_rows and rule["column"] not in cluster_cols:
            die(f"parent_selection.prefer 的列 {rule['column']} 不在 cluster_tsv 中")
    for column, _ in spec["order"]:
        if column not in wide_cols:
            die(f"parent_selection.order 的列 {column} 不在 wide_csv 中")
    if not res["required_passers"] and spec["on_empty"] == "error":
        die("require 通过者为 0，无法选父本（parent_selection.on_empty=error）")
    if len(res["chosen"]) < spec["min_k"]:
        die(f"候选父本 {len(res['chosen'])} 个 < min_k={spec['min_k']}，无法选满父本")
    if spec["k_mode"] == "exact" and len(res["ordered"]) < spec["k"]:
        die(f"候选父本 {len(res['ordered'])} 个 < k={spec['k']}（k_mode=exact）")
    validate_parent_count(len(res["chosen"]), plan, "按宽表重算")
    notes.append(
        f"parent_selection: require_pass={len(res['required_passers'])} "
        f"preferred={len(res['preferred_passers'])} tier={res['tier']} "
        f"selected={len(res['chosen'])} k={spec['k']}({spec['k_mode']}) min_k={spec['min_k']}"
    )

    # 3) parents.tsv 与重算一致（若已生成）
    pp = paths(plan, "prod")
    if pp["PARENTS_TSV"].is_file():
        existing = read_tsv(pp["PARENTS_TSV"], delimiter="\t")
        validate_parent_count(len(existing), plan, str(pp["PARENTS_TSV"]))
        got_ids = [r["design_id"] for r in existing]
        want_ids = [r["design_id"] for r in res["chosen"]]
        if got_ids != want_ids:
            die(f"{pp['PARENTS_TSV']} 与按宽表重算的父本不一致（先重跑 select_parents.py）")
        notes.append(f"parents.tsv 与重算一致（{len(existing)} 行）")
    else:
        notes.append("parents.tsv 尚未生成（prep 时由 select_parents.py 写入）")

    # 4) 三档与规模
    fracs = fractions(plan)
    nsteps = int(plan["sweep"]["nsteps"])
    for frac in fracs:
        steps = round(float(frac["value"]) * nsteps)
        if steps <= 0:
            die(f"fraction={frac['value']} 在 nsteps={nsteps} 下折合 {steps} 步，非法")
        notes.append(f"sweep {frac['tag']}={frac['value']} → {steps}/{nsteps} 步")
    n_children = len(res["chosen"]) * len(fracs) * int(plan["sweep"]["replicates"])
    notes.append(f"expected children = {n_children} "
                 f"({len(res['chosen'])} 父本 × {len(fracs)} 档 × {plan['sweep']['replicates']} 复制品)")

    # 5) 生成侧禁止项
    gen = plan["generate"]
    gen_args = gen.get("fixed_args") or []
    joined = " ".join(gen_args)
    for banned in ("gen_njobs", "job_id", "delete_failing_pre_oracle=true"):
        if banned in joined:
            die(f"generate.fixed_args 含禁止项 {banned}")
    for required in ("delete_failing_pre_oracle=false", "compress_outputs=false",
                     "sampling_transforms=null", "save_chain_of_interest=true"):
        if required not in joined:
            die(f"generate.fixed_args 缺少必需项 {required}")
    if not str(gen.get("ckpt_bundle") or "").strip():
        die("generate.ckpt_bundle 为空：生成侧必须显式传本地 hf_ckpt_path")
    ckpt = resolve_ckpt_bundle(plan)
    for name in ("config.json", "model.safetensors"):
        if not (ckpt / name).is_file():
            die(f"生成模型 bundle 不完整或不可读：{ckpt / name}（检查 generate.ckpt_bundle / CD3_HF_CKPT_PATH）")
    notes.append(f"generate.hf_ckpt_path OK {ckpt}")

    # 6) 评估侧口径
    ev = plan["evaluate"]
    for required in ("delete_failing_pre_oracle", "compress_outputs"):
        if required not in ev["shared_flags"]:
            die(f"evaluate.shared_flags 缺少 {required}")
    if ev["shared_flags"]["delete_failing_pre_oracle"] != "false":
        die("evaluate.shared_flags.delete_failing_pre_oracle 必须是 false")
    if ev["shared_flags"]["compress_outputs"] != "false":
        die("evaluate.shared_flags.compress_outputs 必须是 false")
    if "msa_dir" in ev["shared_flags"]:
        die("evaluate.shared_flags 不应包含 msa_dir（p6000 RFD4 evaluate.yaml 无该键）")
    if any("msa_dir" in str(x) for x in ev["shared_overrides"]):
        die("evaluate.shared_overrides 不应包含 msa_dir")
    if "~metrics/pre_oracle_filters" not in ev["shared_overrides"]:
        die("evaluate.shared_overrides 必须包含 ~metrics/pre_oracle_filters")
    if "metrics/inline_metrics=all_inline_metrics" not in ev["shared_overrides"]:
        die("evaluate.shared_overrides 必须包含 metrics/inline_metrics=all_inline_metrics")
    if any("cdr_torsion" in str(x) for x in ev["shared_overrides"]):
        die("evaluate.shared_overrides 不得使用 cdr torsion（p6000 未安装参考数据）")
    if len(ev["shared_overrides"]) != 4:
        die(f"evaluate.shared_overrides 应为 4 项，实为 {len(ev['shared_overrides'])}")
    tags = [t.strip() for t in str(ev["metrics_tags"]).strip().strip("[]").split(",") if t.strip()]
    if len(tags) != 9:
        die(f"evaluate.metrics_tags 解析出 {len(tags)} 个标签（期望 9）：{tags}")
    for must in ("design", "antibody", "ppi_refolding", "apo_refolding"):
        if must not in tags:
            die(f"evaluate.metrics_tags 缺少 {must}")
    for bad in ("unconditional_refolding", "motif_scaffold_refolding", "sm_binder_refolding",
                "ame_refolding", "disco_refolding", "dna_refolding", "developability"):
        if bad in tags:
            die(f"evaluate.metrics_tags 不应包含 {bad}")
    gpus = [int(g) for g in plan["sweep"]["gpus"]]
    if not gpus or len(set(gpus)) != len(gpus):
        die(f"sweep.gpus 非法（为空或重复）：{gpus}")
    n_jobs = int(ev.get("gen_njobs", 1))
    if n_jobs < 1 or n_jobs > len(gpus):
        die(f"evaluate.gen_njobs={n_jobs} 不在 1..{len(gpus)}（sweep.gpus）")
    agg = ev.get("aggregate_args") or {}
    for key in ("cleanup_chains", "foldseek_threads", "sequence_probability_workers"):
        if key not in agg:
            die(f"evaluate.aggregate_args 缺少 {key}")
    notes.append(f"evaluate: tags={len(tags)} njobs={n_jobs} gpus={gpus} "
                 f"overrides={ev['shared_overrides']}")

    # 7) 审计配置
    audit = plan["audit"]
    for key in ("required_columns", "key_metrics", "path_columns",
                "all_metrics_present_columns", "expected_columns_out", "json_out"):
        if key not in audit:
            die(f"plan.audit 缺少 {key}")
    notes.append(f"audit: required={len(audit['required_columns'])} key_metrics={len(audit['key_metrics'])} "
                 f"path_columns={len(audit['path_columns'])}")

    # 8) 保留判据自洽 + 宽表列存在性
    kc = plan["keep_criteria"]
    rules = kc["rules"]
    ids = [r["id"] for r in rules]
    if ids != ["ipae", "rmsd", "pass_flip", "hbond", "saltbridge", "pistack"]:
        die(f"keep_criteria.rules 的顺序/命名与规格不符：{ids}")
    if kc["relation"] != "OR":
        die("keep_criteria.relation 必须是 OR")
    for rule in rules:
        if rule["column"] not in wide_cols:
            die(f"keep_criteria.{rule['id']} 的列 {rule['column']} 不在 wide_csv 中")
    for key, col in kc["delta_columns"].items():
        if col not in wide_cols:
            die(f"delta_columns.{key} 的列 {col} 不在 wide_csv 中")

    # 9) smoke / parent_qc / budget
    smoke = plan["smoke"]
    for key in ("ftag", "replicates", "batch_size", "gates"):
        if key not in smoke:
            die(f"smoke 缺少 {key}")
    if smoke["ftag"] not in [f["tag"] for f in fracs]:
        die(f"smoke.ftag={smoke['ftag']} 不在 fractions")
    if not smoke.get("parent_design_id") and smoke.get("parent_rank") is None:
        die("smoke 需要 parent_design_id 或 parent_rank")
    qc = plan["parent_qc"]
    for key in ("chains", "target_chains", "binder_chain", "mask_residues_min",
                "mask_residues_max", "mask_segments"):
        if key not in qc:
            die(f"parent_qc 缺少 {key}")
    if int(qc["mask_residues_min"]) > int(qc["mask_residues_max"]):
        die("parent_qc.mask_residues_min > mask_residues_max")
    budget = plan["budget"]
    if float(budget["total_gpu_hours_cap"]) < float(budget["alarm_at"]):
        die("budget.alarm_at 不能高于 total_gpu_hours_cap")
    notes.append(f"budget cap={budget['total_gpu_hours_cap']} alarm={budget['alarm_at']} "
                 f"min_free_gib={budget['min_free_gib']}")

    for warning in plan.get("discovery_warnings") or []:
        notes.append(f"WARN {warning}")
    tokens = parent_filter_tokens()
    if tokens:
        notes.append(f"运行期父本过滤 (--parents)：{','.join(tokens)}"
                     "（本次仅生成/评估所选父本；父本池与预检仍为全量）")
    return notes


# --------------------------------------------------------------------------- #
# CLI
# --------------------------------------------------------------------------- #
def shell_values(plan: dict, scope: str) -> dict[str, str]:
    pp = paths(plan, scope)
    values = {k: str(v) for k, v in pp.items()}
    fracs = fractions(plan)
    smoke = plan["smoke"]
    if pp["PARENTS_TSV"].is_file():
        smoke_parent = smoke_parent_row(plan)["design_id"]
    else:
        smoke_parent = f"rank={smoke.get('parent_rank')}"
    values.update({
        "MODE": str(plan.get("mode", plan.get("group", ""))),
        "FRAMEWORK": str(plan["framework"]),
        "ARM": str(plan.get("arm", "")),
        "ARM_KEY": str(plan.get("arm_key", "")),
        "GROUP": str(plan.get("group", "")),
        "DATASET": str(plan["dataset_name"]),
        "STAGE5_ROOT": str((plan.get("inputs") or {}).get("stage5_root", "")),
        "TAGS": str(plan["evaluate"]["metrics_tags"]),
        "NJOBS": str(plan["evaluate"]["gen_njobs"]),
        "PARENT_FILTER": ",".join(parent_filter_tokens()),
        "PARENT_FILTER_ACTIVE": "1" if parent_filter_active() else "0",
        "EXPECTED_PARENTS": str(expected_parent_count(plan)),
        "EXPECTED": str(expected_children(plan, "prod")),
        "REPLICATES": str(expected_replicates(plan)),
        "NSTEPS": str(plan["sweep"]["nsteps"]),
        "GPUS": ",".join(str(g) for g in plan["sweep"]["gpus"]),
        "GEN_CONCURRENCY": str(plan["generate"]["concurrency"]),
        "GEN_STAGGER": str(plan["generate"]["stagger_seconds"]),
        "CKPT_BUNDLE": str(resolve_ckpt_bundle(plan)),
        "EVAL_STAGGER": str(plan["evaluate"]["stagger_seconds"]),
        "MIN_FREE_GIB": str(plan["budget"]["min_free_gib"]),
        "ALARM_AT": str(plan["budget"]["alarm_at"]),
        "TOTAL_CAP": str(plan["budget"]["total_gpu_hours_cap"]),
        "GEN_CAP": str(plan["budget"]["gen_gpu_hours_cap"]),
        "EVAL_CAP": str(plan["budget"]["eval_gpu_hours_cap"]),
        "SMOKE_PARENT": smoke_parent,
        "SMOKE_PARENT_RANK": str(smoke.get("parent_rank", "")),
        "SMOKE_FTAG": str(smoke["ftag"]),
        "SMOKE_REPLICATES": str(smoke["replicates"]),
        "SMOKE_BATCH": str(smoke["batch_size"]),
        "SMOKE_GPU": str(smoke.get("gpu", 0)),
        "AUDIT_JSON": str(pp["REPORT"] / plan["audit"]["json_out"]),
        "AUDIT_COLUMNS": str(pp["REPORT"] / plan["audit"]["expected_columns_out"]),
        "N_FRACTIONS": str(len(fracs)),
    })
    return values


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--plan", type=Path, default=DEFAULT_PLAN)
    parser.add_argument("--mode", default=None, help="mode 过滤；省略/all 表示全部")
    parser.add_argument("--framework", default=None, help="framework 过滤；省略/all 表示全部")
    parser.add_argument("--arm", default=None, help="arm 过滤；省略/all 表示全部")
    parser.add_argument("--scope", choices=("prod", "smoke"), default="prod")
    parser.add_argument("--list-arms", action="store_true",
                        help="打印 mode<TAB>framework<TAB>arm")
    parser.add_argument("--list-arm-parents", action="store_true",
                        help="打印 mode<TAB>framework<TAB>arm<TAB>parent_ids（供多 arm 展开按 arm 传递 --parents）")
    parser.add_argument("--list-incomplete", action="store_true",
                        help="打印缺文件的候选 arm 与缺失项")
    parser.add_argument("--check", action="store_true", help="校验 plan 与输入文件（零 GPU）")
    parser.add_argument("--strict-discovery", action="store_true",
                        help="--check 时把不完整 arm 视为失败")
    parser.add_argument("--json", action="store_true", help="打印 JSON 路径视图")
    parser.add_argument("--shell", action="store_true", help="打印可 eval 的 shell 变量")
    parser.add_argument("--tasks", action="store_true",
                        help="打印 TSV 任务行：design_id ftag fraction seed input_cif out_dir replicates batch_size")
    args = parser.parse_args()

    raw = raw_plan(args.plan)
    arms_all, incomplete = _discover_cached(args.plan, allow_empty=True)

    if args.list_incomplete:
        for x in incomplete:
            if args.mode not in (None, "", "all") and x["mode"] != args.mode:
                continue
            if args.framework not in (None, "", "all") and x["framework"] != args.framework:
                continue
            if args.arm not in (None, "", "all") and x["arm"] != args.arm:
                continue
            print(f"{x['mode']}\t{x['framework']}\t{x['arm']}\t{','.join(x['missing'])}")
        return 0
    if args.list_arms or args.list_arm_parents:
        entries = []
        for a in arms_all:
            if args.mode not in (None, "", "all") and a["mode"] != args.mode:
                continue
            if args.framework not in (None, "", "all") and a["framework"] != args.framework:
                continue
            if args.arm not in (None, "", "all") and a["arm"] != args.arm:
                continue
            entries.append(a)
        tokens = parent_filter_tokens()
        details = None
        if entries and tokens:
            details = _parent_matches(entries, raw, args.plan)
            entries = [a for a in entries if a["arm_key"] in details]
            for a in entries:
                d = details[a["arm_key"]]
                print(f"[parents] {a['arm_key']}: {len(d['rows'])} 个 → "
                      + ", ".join(r["parent_id"] for r in d["rows"]), file=sys.stderr)
        for a in entries:
            if args.list_arm_parents:
                ids = ""
                if details is not None:
                    ids = ",".join(r["parent_id"] for r in details[a["arm_key"]]["rows"])
                print(f"{a['mode']}\t{a['framework']}\t{a['arm']}\t{ids}")
            else:
                print(f"{a['mode']}\t{a['framework']}\t{a['arm']}")
        return 0

    if args.check:
        selected = iter_selected(args.plan, args.mode, args.framework, args.arm)
        print(f"[check] plan={plan_path_of(args.plan)}")
        for x in incomplete:
            if args.mode not in (None, "", "all") and x["mode"] != args.mode:
                continue
            if args.framework not in (None, "", "all") and x["framework"] != args.framework:
                continue
            if args.arm not in (None, "", "all") and x["arm"] != args.arm:
                continue
            msg = (f"不完整候选 arm {x['mode']}/{x['framework']}/{x['arm']}："
                   f"缺 {', '.join(x['missing'])}")
            if args.strict_discovery:
                die(msg)
            print(f"  WARN {msg}")
        for plan in selected:
            print(f"[check] {plan.get('arm_key')} dataset={plan['dataset_name']}")
            for note in check(plan):
                print(f"  OK   {note}")
            pp = paths(plan, args.scope)
            print(f"  OK   scope={args.scope} refine_inputs={relative(pp['REFINE_INPUTS'])} "
                  f"refine_output={relative(pp['REFINE_OUT'])} farm={relative(pp['EVAL_FARM'])}")
        print(f"CHECK OK arms={len(selected)}")
        return 0

    if args.json or args.shell or args.tasks:
        selected = iter_selected(args.plan, args.mode, args.framework, args.arm)
        if len(selected) != 1:
            die("--json/--shell/--tasks 需要且只能指定一个 arm（用 --mode/--framework/--arm 精确指定）")
        plan = selected[0]
        pp = paths(plan, args.scope)
        if args.json:
            payload = {
                "paths": {k: str(v) for k, v in pp.items()},
                "mode": plan["mode"],
                "framework": plan["framework"],
                "arm": plan["arm"],
                "dataset_name": plan["dataset_name"],
                "fractions": fractions(plan),
                "parent_filter": parent_filter_tokens(),
                "expected_parents": expected_parent_count(plan),
                "expected_children": expected_children(plan, "prod"),
                "seed_base": plan["sweep"]["seed_base"],
                "keep_rule_ids": [r["id"] for r in plan["keep_criteria"]["rules"]],
                "arms": [a["arm_key"] for a in arms_all],
                "incomplete_arms": [f"{x['mode']}/{x['framework']}/{x['arm']}" for x in incomplete],
            }
            print(json.dumps(payload, ensure_ascii=False, indent=2))
            return 0
        if args.tasks:
            for task in tasks_for_scope(plan, args.scope):
                print("\t".join(str(task[k]) for k in (
                    "design_id", "ftag", "fraction", "seed", "input_cif", "out_dir",
                    "replicates", "batch_size")))
            return 0
        if args.shell:
            values = shell_values(plan, args.scope)
            for key, value in values.items():
                print(f"{key}={shlex.quote(str(value))}")
            gen_overrides = list(plan["generate"]["fixed_args"]) + [
                f"hf_ckpt_path={values['CKPT_BUNDLE']}"]
            print("GEN_OVERRIDES=(" + " ".join(
                shlex.quote(x) for x in gen_overrides) + ")")
            print("EVAL_OVERRIDES=(" + " ".join(
                shlex.quote(o) for o in plan["evaluate"]["shared_overrides"]) + ")")
            print("EVAL_FLAGS=(" + " ".join(
                shlex.quote(f"{k}={v}") for k, v in plan["evaluate"]["shared_flags"].items()) + ")")
            print("AGG_ARGS=(" + " ".join(
                shlex.quote(f"--{k}={v}")
                for k, v in plan["evaluate"]["aggregate_args"].items()) + ")")
            return 0

    parser.print_help()
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
